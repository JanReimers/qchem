//! \file Common/FPTrap.C
//! \brief The NaN TRAP: in a tree built with QCHEM_FPTRAP (the RelChecked tree), making a NaN kills the process at the
//! instruction that made it, with a backtrace.

//! \brief qchem.FPTrap: in the RelChecked tree, making a NaN stops the process at the instruction that made it.
//! \ingroup qcCommon
//!
//! \anchor FPTrap_usage
//! \par Usage
//! \code
//! import qchem.FPTrap;
//! int main(int argc, char** argv)
//! {
//!     qchem::InstallFPTrap("rundeck");   // once, before any OpenMP region; a no-op (it says so) outside QCHEM_FPTRAP
//!     ...
//! }
//! // Around a third-party call that makes and cleans NaNs on purpose, with the reason:
//! {
//!     qchem::FPTrapSuspended quiet("<the library> makes 0/0 at an empty point and masks it itself");
//!     ThirdPartyKernel(...);
//! }
//! \endcode
//!
//! \par Design
//! User, 2026-12-20: "I used assert(!isnan(matrix)); routinely.  Typically at the lowest levels, trying and catch it at or near the
//! source.  Is there a way to have any and all nans to just throw?  Unlike +/-inf, nan seems to be a non useful concept for this sort
//! of work."  The hardware answers that question for free: unmask the IEEE INVALID exception (FE_INVALID) and every operation that
//! MAKES a NaN (0/0, inf-inf, 0*inf, sqrt(-1), a libm domain error) raises SIGFPE at its own instruction.  Arithmetic on a NaN that
//! already exists does not raise, so the trap fires at the SOURCE, which is exactly what the asserts were reaching for.  A deliberate
//! NaN SENTINEL mostly passes: clang (at its default -ffp-exception-behavior=ignore) compiles `x < tol` to x86's QUIET compare (ucomisd),
//! but MINSD / MAXSD (what std::min / std::max often become) and CMPLTPD-style vector compares DO raise INVALID on a NaN operand, so a
//! sentinel fed to a max or a vectorized compare traps.  That is wanted: a sentinel belongs in std::optional.
//! FE_DIVBYZERO and FE_OVERFLOW stay masked: an infinity is a legitimate value (a bound, an empty max, an asymptote).
//!
//! The pieces:
//!  - InstallFPTrap(who), called ONCE by a main (the gtest mains, rundeck) before any OpenMP region.  A WRITE-ONCE process setting (the
//!    CLAUDE.md accepted-static pattern): a second call throws, library code never calls it.  Threads made later inherit the mask
//!    (pthread_create copies the FP environment), and libomp copies the master's MXCSR into its workers at every parallel region
//!    (KMP_INHERIT_FP_CONTROL, on by default), so an OpenMP worker traps too.  OpenBLAS's own pool, made when the library loads, before
//!    main, does NOT: a NaN made inside a threaded OpenBLAS kernel is not caught (third-party code, no loss to us).
//!  - The SIGFPE handler prints the faulting instruction and a backtrace (`[FP trap]` lines; scripts/fptrap-symbolize turns them into
//!    file:line), then aborts.  It never throws: a throw out of a signal handler is undefined.
//!  - FPTrapSuspended, a scoped guard around a third-party call that makes and cleans NaNs internally.  Each use states its reason
//!    (like scripts/tsan.supp), and grepping for it lists every exemption.
//! The tree keeps its normal codegen (-ffp-exception-behavior=maytrap is refused by Enzyme; root CMakeLists, QCHEM_FPTRAP), so the optimizer
//! MAY compute a lane it then discards (a vectorized select computing both arms): a trap under a guard that excludes the NaN is a CODEGEN
//! false positive, told apart by reading the guard at the site.
//! In any other tree InstallFPTrap does nothing and says so; the guard is free.  The recipe: doc/Records/FPTrap.md.
export module qchem.FPTrap;
import std;

// Not exported (module review of qcCommon, the export audit): no importer asks; InstallFPTrap's banner says it.
namespace qchem
{
//! Was this tree built with the NaN trap (QCHEM_FPTRAP)?
bool FPTrapConfigured();
}

export namespace qchem
{
//! \brief Arm the NaN trap for this PROCESS: unmask FE_INVALID on the calling thread (threads made later, and libomp's workers, inherit
//! it) and install the SIGFPE handler.  Call it once, from main, before any OpenMP region; \a who names the program in the banner.
//! Returns false (and arms nothing) in a tree built without QCHEM_FPTRAP.  A second call throws std::logic_error.
bool InstallFPTrap(const char* who);
//! Is FE_INVALID unmasked on the calling thread right now?
bool FPTrapArmed();

//! \brief The NaN trap SUSPENDED on this thread for this scope, around a third-party call that makes and cleans NaNs internally.
//! \a why is required: name the call and why its NaNs are its own business (e.g. "libxc's PBE tail makes 0/0 below its density
//! threshold and zeroes it").  On exit the INVALID flag the call raised is cleared and the previous mask restored.  It covers the
//! calling thread, and the OpenMP workers of a parallel region opened INSIDE the scope (libomp copies the mask at the fork); a pool the
//! callee made itself keeps its own mask.  Never wrap our own code: a NaN we make is a defect to fix at its source.
//!
//! \ref FPTrap_usage "Sample"
class FPTrapSuspended
{
public:
    explicit FPTrapSuspended(const char* why);
    ~FPTrapSuspended();
    FPTrapSuspended(const FPTrapSuspended&)=delete;
    FPTrapSuspended& operator=(const FPTrapSuspended&)=delete;
private:
    int itsSavedMask;   //!< the fegetexcept() mask on entry
};

} // namespace qchem
