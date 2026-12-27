// File: Common/FPTrap.C  The NaN TRAP: in a tree built with QCHEM_FPTRAP (the RelChecked tree), making a NaN kills the process at the
// instruction that made it, with a backtrace.  The recipe: doc/Records/FPTrap.md.
//
// HISTORY.  User, 2026-12-20: "I used assert(!isnan(matrix)); routinely.  Typically at the lowest levels, trying and catch it at or near the
// source.  Is there a way to have any and all nans to just throw?  Unlike +/-inf, nan seems to be a non useful concept for this sort of
// work."
//
// NOTES FOR WHOEVER MAINTAINS IT.
//  - clang (at its default -ffp-exception-behavior=ignore) compiles `x < tol` to x86's QUIET compare (ucomisd), so a NaN sentinel mostly
//    passes; MINSD / MAXSD (what std::min / std::max often become) and CMPLTPD-style vector compares DO raise INVALID on a NaN operand.
//  - Threads made later inherit the mask (pthread_create copies the FP environment), and libomp copies the master's MXCSR into its workers
//    at every parallel region (KMP_INHERIT_FP_CONTROL, on by default).  OpenBLAS's own pool, made when the library loads, before main, does
//    not: a NaN made inside a threaded OpenBLAS kernel is not caught.
//  - The handler aborts and never throws: a throw out of a signal handler is undefined.  InstallFPTrap is a WRITE-ONCE process setting (the
//    CLAUDE.md accepted-static pattern).
//  - The tree keeps its normal codegen (-ffp-exception-behavior=maytrap is refused by Enzyme; root CMakeLists, QCHEM_FPTRAP), so the
//    optimizer MAY compute a lane it then discards (a vectorized select computing both arms): a trap under a guard that excludes the NaN is
//    a CODEGEN false positive, told apart by reading the guard at the site.

//! \brief qchem.FPTrap: in a tree built with QCHEM_FPTRAP, making a NaN stops the program at the instruction that made it.
//! \ingroup qcCommon
//!
//! \anchor FPTrap_usage
//! \par Usage
//! \include Common/examples/FPTrap.C
//!
//! \par What it catches
//! Every operation that MAKES a NaN: 0/0, inf-inf, 0*inf, sqrt(-1), a math function outside its domain.  Arithmetic on a NaN that already
//! exists does not trigger it, so the program stops at the source.  Infinities are allowed: one can be a legitimate value, such as a bound.
//! A NaN used as a "not set" marker is caught when it reaches a \c max or a vectorized comparison; use \c std::optional for that.
//!
//! \par What it prints
//! Lines marked `[FP trap]`: the instruction and a backtrace.  scripts/fptrap-symbolize turns them into file and line numbers.  In a tree
//! built without QCHEM_FPTRAP, \c InstallFPTrap does nothing and says so.
//!
//! \par OpenMP
//! OpenMP threads inherit the trap, so install it before the first parallel region.  A NaN made inside OpenBLAS's own threads is not caught.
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
