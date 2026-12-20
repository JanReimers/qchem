// File: Imp/FPTrap.C  The NaN trap: arm FE_INVALID, the SIGFPE handler, the scoped suspension (see qchem.FPTrap).
module;
#include <execinfo.h>   // backtrace, backtrace_symbols_fd (glibc; async-signal-safe once warmed, see Warm below)
#include <fenv.h>       // feenableexcept / fedisableexcept / fegetexcept (GNU extensions)
#include <signal.h>
#include <unistd.h>     // write
#include <cstdlib>      // abort
module qchem.FPTrap;
import std;

namespace qchem
{

namespace {
// WHETHER THIS PROCESS HAS ARMED THE TRAP (CLAUDE.md, mutable statics: a WRITE-ONCE process setting).  Set once by a main, before any
// test or run starts; a second InstallFPTrap throws and library code never calls it.  Atomic, so the guard needs no lock.
std::atomic<bool> g_installed{false};

#ifdef QCHEM_FPTRAP
constexpr bool configured=true;
#else
constexpr bool configured=false;
#endif

// --- the handler: only async-signal-safe calls (write, backtrace after warming, sigaction, abort) ---
void Put(const char* s) {std::size_t n=0; while (s[n]) n++; [[maybe_unused]] auto r=::write(2, s, n);}
void PutHex(std::uintptr_t v)
{
    char buf[2+16+1]; buf[0]='0'; buf[1]='x';
    for (int i=0; i<16; i++) buf[2+i]="0123456789abcdef"[(v>>(4*(15-i)))&0xF];
    buf[18]=0;
    Put(buf);
}
const char* Kind(int code)
{
    switch (code)
    {
        case FPE_FLTINV: return "FE_INVALID: an operation made a NaN (0/0, inf-inf, 0*inf, sqrt(-1), a libm domain error), or an ordered "
                                "comparison (<, <=, >, >=) met one (a NaN sentinel?)";
        case FPE_FLTDIV: return "FE_DIVBYZERO";
        case FPE_FLTOVF: return "FE_OVERFLOW";
        case FPE_INTDIV: return "integer divide by zero";
        default:         return "floating-point exception";
    }
}
void OnSIGFPE(int, siginfo_t* si, void*)
{
    Put("\n[FP trap] SIGFPE, "); Put(Kind(si->si_code)); Put("\n[FP trap] at instruction "); PutHex(reinterpret_cast<std::uintptr_t>(si->si_addr));
    Put("\n[FP trap] backtrace (scripts/fptrap-symbolize <log> turns these frames into function and file:line):\n");
    void* frames[64];
    const int n=::backtrace(frames, 64);
    // backtrace_symbols_fd prints one frame per line, `<object>(<symbol>+<offset>) [<address>]` (or `(+<offset>)` for an unexported
    // symbol, which is every symbol of a static libqchem): the <object>(+<offset>) pair is what addr2line needs.
    for (int i=0; i<n; i++) {Put("[FP trap] frame "); ::backtrace_symbols_fd(frames+i, 1, 2);}
    Put("[FP trap] end\n");
    struct sigaction dfl{}; dfl.sa_handler=SIG_DFL; ::sigaction(SIGABRT, &dfl, nullptr);
    std::abort();   // never throw out of a signal handler; abort leaves a core for gdb
}
} // namespace

bool FPTrapConfigured() {return configured;}

bool InstallFPTrap(const char* who)
{
    if (g_installed.exchange(true)) throw std::logic_error(std::string("InstallFPTrap(")+who+"): the NaN trap is a write-once process setting, "
                                                           "armed once by main; a second call (or a call from library code) is a defect");
    if constexpr (!configured) return false;
    // Warm backtrace OUTSIDE the handler: its first call loads the unwinder (libgcc_s), which is not async-signal-safe.
    void* warm[2]; ::backtrace(warm, 2);
    struct sigaction sa{};
    sa.sa_sigaction=OnSIGFPE;
    sa.sa_flags=SA_SIGINFO;
    ::sigemptyset(&sa.sa_mask);
    ::sigaction(SIGFPE, &sa, nullptr);
    ::feclearexcept(FE_ALL_EXCEPT);
    ::feenableexcept(FE_INVALID);   // FE_DIVBYZERO / FE_OVERFLOW stay masked: an infinity is a legitimate value
    std::cerr << "[FP trap] " << who << ": FE_INVALID is armed (QCHEM_FPTRAP): making a NaN aborts with a backtrace" << std::endl;
    return true;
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
