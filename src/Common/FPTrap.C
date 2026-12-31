// File: Common/FPTrap.C  The NaN TRAP: making a NaN kills the process at the instruction that made it, with a backtrace.  The recipe:
// doc/Records/FPTrap.md.
//
// HISTORY.  User, 2026-12-20: "I used assert(!isnan(matrix)); routinely.  Typically at the lowest levels, trying and catch it at or near the
// source.  Is there a way to have any and all nans to just throw?  Unlike +/-inf, nan seems to be a non useful concept for this sort of
// work."  User, 2026-12-30: "we desire 0 nans anywhere, they are like poison", so since then EVERY build and EVERY program has it; until
// then only the RelChecked tree did (QCHEM_FPTRAP, retired).
//
// NOTES FOR WHOEVER MAINTAINS IT.
//  - The arming and the SIGFPE handler are FPTrapArm/FPTrapArm.C, an object the root CMakeLists links into every executable: it runs
//    before main and before the shared libraries' constructors.  This module holds what a program may ask or say.
//  - clang (at its default -ffp-exception-behavior=ignore) compiles `x < tol` to x86's QUIET compare (ucomisd), so a NaN sentinel mostly
//    passes; MINSD / MAXSD (what std::min / std::max often become) and CMPLTPD-style vector compares DO raise INVALID on a NaN operand.
//  - Threads inherit the mask (pthread_create copies the FP environment), and libomp copies the master's MXCSR into its workers at every
//    parallel region (KMP_INHERIT_FP_CONTROL, on by default).  OpenBLAS's pool is made after the arming, so it has it too.
//  - A program's handler aborts and never throws: a throw out of a signal handler is undefined.
//  - The tree keeps its normal codegen (-ffp-exception-behavior=maytrap is refused by Enzyme; doc/Records/FPTrap.md), so the optimizer MAY
//    compute a lane it then discards (a vectorized select computing both arms): a trap under a guard that excludes the NaN is a CODEGEN
//    false positive, told apart by reading the guard at the site.

//! \brief qchem.FPTrap: making a NaN stops the program at the instruction that made it, in every build and every program.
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
//! Lines marked `[FP trap]`: the instruction, the run in progress, the last state the process saved, and a backtrace.
//! scripts/fptrap-symbolize turns the backtrace into file and line numbers.
//!
//! \par Where it is armed
//! In every executable of the project, before main, with nothing to call.  Threads inherit it, OpenMP's and OpenBLAS's included.  The Python
//! module is not an executable: there each run opens a \c FPTrapRecording, which records the first NaN instead of ending the session.
export module qchem.FPTrap;
import std;

export namespace qchem
{
//! Is the trap armed on the calling thread right now?  True in every program of the project; false in a Python session outside a run.
bool FPTrapArmed();

//! \name What the crash message says
//! The trap's message names the run in progress and the last state the process saved, so a killed run says where to restart from.
//! \c qchem::report and \c Calculation::SaveState call these; a program has no need to.  Text longer than 1000 bytes is cut.
//!@{
void NoteRunForCrash  (std::string_view run);    //!< the innermost report run in progress; "" = none
void NoteStateForCrash(std::string_view path);   //!< the state just saved; the message says in which run
//!@}

//! What a trap recorded: the first one of a \c FPTrapRecording.
struct FPTrapHit
{
    std::string what;   //!< in words: a NaN was made, a number did not fit an integer, or a comparison met a NaN
    std::string run;    //!< the innermost report run in progress ("" = none)
    std::string log;    //!< the trap's `[FP trap]` lines, backtrace included, as a program prints them (for scripts/fptrap-symbolize)
};

//! \brief The NaN trap for a run inside a process that must SURVIVE it: a Python session that loaded qchem_py.
//!
//! A program dies at the first NaN.  A host process holds other work, so here the trap RECORDS: the handler stores the instruction and the
//! backtrace of the FIRST invalid operation, masks the trap on that thread and lets it go on.  The run is then worthless, and its driver
//! must end it at the next opportunity:
//!  - \c FPTrapRecorded() is asked after each iteration, and \c Calculation::SaveState refuses once it is true, so no state of a poisoned
//!    run is ever written;
//!  - \c Hit() says what happened, once the run has unwound.
//!
//! It arms the calling thread and the OpenMP workers of the regions it opens.  A pool another library made earlier (OpenBLAS's, created when
//! the module was loaded) is NOT covered.  Python code called back from the run must be suspended (\c FPTrapSuspended): its NaNs are its own.
//! One recording at a time per process: a second one THROWS (a signal handler is process-wide).
class FPTrapRecording
{
public:
    FPTrapRecording();
    ~FPTrapRecording();   //!< the previous handler and this thread's previous mask are restored
    FPTrapRecording(const FPTrapRecording&)=delete;
    FPTrapRecording& operator=(const FPTrapRecording&)=delete;
    std::optional<FPTrapHit> Hit() const;
    struct Record;
private:
    std::unique_ptr<Record> itsRecord;
};

//! Has the open \c FPTrapRecording caught an invalid operation?  False when none is open: a program would be dead.
bool FPTrapRecorded();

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
