// File: Imp/FPTrap.C  The NaN trap: is it armed, the crash note, the recording for a host process, the scoped suspension (see qchem.FPTrap; the arming is FPTrapArm/FPTrapArm.C).
module;
#include <cerrno>
#include <cstdlib>      // free (backtrace_symbols's result)
#include <execinfo.h>   // backtrace, backtrace_symbols
#include <fenv.h>       // feenableexcept / fedisableexcept / fegetexcept (GNU extensions)
#include <signal.h>
#include <ucontext.h>   // the interrupted thread's MXCSR
module qchem.FPTrap;
import std;

extern "C" const char* qchem_fptrap_kind(int code, const unsigned char* at);   // FPTrapArm/FPTrapKind.C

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

// --- the recording -------------------------------------------------------------------------------------------------------------------
struct FPTrapRecording::Record
{
    std::atomic<bool>     claimed{false};   //!< the first trap takes it
    std::atomic<bool>     written{false};   //!< the fields below are complete
    std::array<void*,64>  frames{};
    int                   nFrames=0;
    void*                 at=nullptr;       //!< the instruction
    const char*           what="";
    std::array<char,1001> run{};
    struct sigaction      previous{};
    int                   previousMask=0;
};

namespace {
//! MUTABLE STATIC, justified (CLAUDE.md): the open recording, for the SIGFPE handler, which takes no argument of ours.  Per process is right
//! because a signal's handler is.  Set by the constructor and cleared by the destructor of the one recording that may be open.
constinit std::atomic<FPTrapRecording::Record*> theRecording{nullptr};

//! Only async-signal-safe calls: atomics, plain copies, and backtrace, whose unwinder the constructor has loaded.
void RecordAndGoOn(int, siginfo_t* si, void* context)
{
    const int savedErrno=errno;
    FPTrapRecording::Record* const r=theRecording.load();
    if (!r || si->si_code!=FPE_FLTINV)
    {
        // Not ours (an integer division by zero, say): the previous handler gets it, for the instruction runs again on return.
        if (r) ::sigaction(SIGFPE, &r->previous, nullptr); else ::signal(SIGFPE, SIG_DFL);
        errno=savedErrno;
        return;
    }
    if (!r->claimed.exchange(true))
    {
        r->at  =si->si_addr;
        r->what=qchem_fptrap_kind(si->si_code, static_cast<const unsigned char*>(si->si_addr));
        const char* run=theRun.Get();
        for (std::size_t i=0; i+1<r->run.size() && run[i]; i++) r->run[i]=run[i];
        r->nFrames=::backtrace(r->frames.data(), int(r->frames.size()));
        r->written.store(true);
    }
    // Mask INVALID in the interrupted thread's own state: on return the instruction runs again, makes its NaN, and the thread goes on.
    auto* fp=static_cast<ucontext_t*>(context)->uc_mcontext.fpregs;
    constexpr unsigned invalidFlag=0x1, invalidMaskSSE=0x80, invalidMaskX87=0x1;
    fp->mxcsr=(fp->mxcsr | invalidMaskSSE) & ~invalidFlag;
    fp->cwd  =fp->cwd | invalidMaskX87;
    fp->swd  =fp->swd & ~invalidFlag;
    errno=savedErrno;
}
} // namespace

FPTrapRecording::FPTrapRecording()
    : itsRecord(std::make_unique<Record>())
{
    void* warm[2];
    ::backtrace(warm, 2);                       // its first call loads the unwinder, which a signal handler may not do
    Record* none=nullptr;
    if (!theRecording.compare_exchange_strong(none, itsRecord.get()))
        throw std::logic_error("FPTrapRecording: another run of this process is recording NaN traps; one at a time");
    struct sigaction sa{};
    sa.sa_sigaction=RecordAndGoOn;
    sa.sa_flags=SA_SIGINFO;
    ::sigemptyset(&sa.sa_mask);
    ::sigaction(SIGFPE, &sa, &itsRecord->previous);
    itsRecord->previousMask=::fegetexcept();
    ::feclearexcept(FE_INVALID);
    ::feenableexcept(FE_INVALID);
}

FPTrapRecording::~FPTrapRecording()
{
    ::feclearexcept(FE_INVALID);
    if (!(itsRecord->previousMask & FE_INVALID)) ::fedisableexcept(FE_INVALID);
    else                                         ::feenableexcept (FE_INVALID);   // a trap masked it
    ::sigaction(SIGFPE, &itsRecord->previous, nullptr);
    theRecording.store(nullptr);
}

std::optional<FPTrapHit> FPTrapRecording::Hit() const
{
    const Record& r=*itsRecord;
    if (!r.written.load()) return std::nullopt;
    FPTrapHit h{.what=r.what, .run=r.run.data(), .log={}};
    const auto line=[&h](std::string_view s) {h.log+="[FP trap] "; h.log+=s; h.log+='\n';};
    const auto named=[](void* const* at, int n)    // `<object>(+<offset>) [<address>]` per address, as the program's handler prints them
    {
        std::vector<std::string> names;
        if (char** s=::backtrace_symbols(at, n)) {names.assign(s, s+n); std::free(s);}
        return names;
    };
    line("SIGFPE, "+h.what);
    for (const auto& s : named(&r.at, 1)) line("site "+s);
    if (!h.run.empty()) line("in run "+h.run);
    for (const auto& s : named(r.frames.data(), r.nFrames)) line("frame "+s);
    line("end");
    return h;
}

bool FPTrapRecorded()
{
    const auto* r=theRecording.load();
    return r && r->claimed.load();
}

// --- the suspension ------------------------------------------------------------------------------------------------------------------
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
