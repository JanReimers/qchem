// File: Imp/FPTrap.C  The NaN trap: is it armed, the crash note, the scoped suspension (see qchem.FPTrap; the arming is FPTrapArm/FPTrapArm.C).
module;
#include <fenv.h>       // feenableexcept / fedisableexcept / fegetexcept (GNU extensions)
module qchem.FPTrap;
import std;

namespace qchem
{

namespace {
//! \brief A short text the SIGFPE handler can read at any moment: two buffers, the finished one published through an atomic index.
//! MUTABLE STATICS below, justified (CLAUDE.md): what this PROCESS was doing when it died.  A signal handler takes no argument, so only
//! process-wide memory can reach it.  Nothing but the handler reads them and no number depends on them.  Written by the run's own thread
//! (qchem::report refuses any other); a writer never touches the published buffer, and each buffer's last byte stays 0.
//!
//! SEVERAL RUNS IN ONE PROCESS.  Runs nest like a stack and never overlap (qchem::report): Begin notes the inner run, End notes the outer
//! one again, or none.  So the message names the innermost run open at the crash.  The state is the last one the PROCESS saved, which may
//! belong to an earlier or an inner run, so its note carries the run that saved it.
struct CrashNote
{
    std::array<std::array<char,1001>,2> text{};
    std::atomic<int>                    shown{0};
    void Set(std::string_view s)
    {
        const int next=1-shown.load(std::memory_order_relaxed);
        const std::size_t n=std::min(s.size(), text[next].size()-1);
        std::copy_n(s.data(), n, text[next].data());
        text[next][n]=0;
        shown.store(next, std::memory_order_release);
    }
    const char* Get() const {return text[shown.load(std::memory_order_acquire)].data();}
};
constinit CrashNote theRun;
constinit CrashNote theState;
} // namespace

void NoteRunForCrash  (std::string_view run)  {theRun.Set(run);}
void NoteStateForCrash(std::string_view path)
{
    const std::string_view run=theRun.Get();
    theState.Set(run.empty() ? std::string(path) : std::string(path)+"  (saved in run "+std::string(run)+")");
}

bool FPTrapArmed() {return (::fegetexcept() & FE_INVALID)!=0;}

FPTrapSuspended::FPTrapSuspended(const char* why)
    : itsSavedMask(::fegetexcept())
{
    if (!why || !*why) throw std::logic_error("FPTrapSuspended needs a reason: name the third-party call and why its NaNs are its own");
    ::fedisableexcept(FE_INVALID);
}

FPTrapSuspended::~FPTrapSuspended()
{
    ::feclearexcept(FE_INVALID);   // the callee's NaNs stay its own: an unmasked flag left raised would trap at the next FP op
    if (itsSavedMask & FE_INVALID) ::feenableexcept(FE_INVALID);
}

} // namespace qchem

// Read by the handler in FPTrapArm.C, through weak references.
extern "C" const char* qchem_crash_note_run();
extern "C" const char* qchem_crash_note_state();
extern "C" const char* qchem_crash_note_run()   {return qchem::theRun.Get();}
extern "C" const char* qchem_crash_note_state() {return qchem::theState.Get();}
