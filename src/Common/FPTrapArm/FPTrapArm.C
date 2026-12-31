// File: Common/FPTrapArm/FPTrapArm.C  ARMS THE NaN TRAP in every executable, before main and before any shared library's constructor runs.
// The recipe: doc/Records/FPTrap.md.
//
// User, 2026-12-30: "we desire 0 nans anywhere, they are like poison ... simply crash loudly at the first creation of a nan", and "All we
// need to do verify that the trap is always and everywhere active."
//
// WHY AN OBJECT FILE AND NOT A CALL IN main.  A call is forgotten: until 2026-12-30 gpwprobe, valgen, gth2upf, scfrun, the benches and
// every sample ran without the trap.  The root CMakeLists links this object into every executable it finds in the project (the walk that
// also stops configure on an executable no sweep builds), so a new program has the trap without a line of code.
//
// WHY .preinit_array.  The dynamic linker runs an executable's .preinit_array BEFORE the constructors of the shared libraries it loads.
// A thread copies its creator's FP environment, and OpenBLAS makes its pool in its own constructor: armed from main, those threads were
// never covered; armed here, they are (UTCommon FPTrap.AnOpenBLASWorkerTraps).  A shared object may not have a .preinit_array (the linker
// refuses it), so the Python module qchem_py is NOT armed by this file.
//
// THE PRELOADED FORM (QCHEM_FPTRAP_PRELOAD, pybind/: libqcFPTrapPreload.so).  The GUI runs each calculation in a Python process of its own,
// where the trap may be fatal as in a program.  python is not our executable, so this file is built as a library the GUI puts in that
// process's LD_PRELOAD: armed by its constructor, before Python loads numpy (hence OpenBLAS's threads) and qchem_py.
//
// NO qchem IMPORT: some samples link qcMath alone.  The crash note is read through a WEAK symbol, absent in a program without qcCommon.
#include <execinfo.h>   // backtrace, backtrace_symbols_fd (glibc; async-signal-safe once warmed, see WarmBacktrace)
#include <fenv.h>       // feenableexcept (a GNU extension)
#include <signal.h>
#include <stdint.h>
#include <stdlib.h>
#include <unistd.h>

extern "C" const char* qchem_fptrap_kind(int code, const unsigned char* at);   // FPTrapKind.C, beside this file: what happened, in words
#ifdef QCHEM_FPTRAP_PRELOAD
//! The notes live in qchem_py, loaded long after this library and never visible to it, so the module hands them over at its import.
//! MUTABLE STATICS, justified: a signal handler takes no argument of ours; written once, by that import; null before it.
static const char* (*volatile qchem_crash_note_run)  ()=nullptr;
static const char* (*volatile qchem_crash_note_state)()=nullptr;
extern "C" __attribute__((visibility("default"))) void qchem_fptrap_preload_notes(const char* (*run)(), const char* (*state)())
{
    qchem_crash_note_run=run; qchem_crash_note_state=state;
}
#else
extern "C" __attribute__((weak)) const char* qchem_crash_note_run();     // Common/Imp/FPTrap.C: the report run in progress ("" = none)
extern "C" __attribute__((weak)) const char* qchem_crash_note_state();   // the last state this process saved ("" = none)
#endif

namespace {

// --- the handler: only async-signal-safe calls (write, backtrace after warming, sigaction, abort) ---
void Put(const char* s) {size_t n=0; while (s[n]) n++; [[maybe_unused]] auto r=::write(2, s, n);}
void PutHex(uintptr_t v)
{
    char buf[2+16+1]; buf[0]='0'; buf[1]='x';
    for (int i=0; i<16; i++) buf[2+i]="0123456789abcdef"[(v>>(4*(15-i)))&0xF];
    buf[18]=0;
    Put(buf);
}
//! Set once, by WarmBacktrace, before main and before any thread of ours: may the handler ask for a backtrace?  Per process is right (one
//! unwinder per process); a sig_atomic_t because a signal handler reads it.
volatile sig_atomic_t unwinderReady=0;

void OnSIGFPE(int, siginfo_t* si, void*)   // the signature sigaction demands
{
    Put("\n[FP trap] SIGFPE, "); Put(qchem_fptrap_kind(si->si_code, static_cast<const unsigned char*>(si->si_addr)));
    Put("\n[FP trap] at instruction "); PutHex(reinterpret_cast<uintptr_t>(si->si_addr));
    // The instruction's own object and offset: no unwinder needed, so it is there however early the trap comes.
    Put("\n[FP trap] site "); ::backtrace_symbols_fd(&si->si_addr, 1, 2);
    const char* run  =qchem_crash_note_run   ? qchem_crash_note_run()   : "";
    const char* state=qchem_crash_note_state ? qchem_crash_note_state() : "";
    if (*run)   {Put("[FP trap] in run "); Put(run); Put("\n");}
    if (*state) {Put("[FP trap] the last state this process saved: "); Put(state); Put("\n[FP trap] restart from it with state.restartFrom\n");}
    else        Put("[FP trap] this process saved no state\n");
    struct sigaction dfl{}; dfl.sa_handler=SIG_DFL;
    ::sigaction(SIGALRM, &dfl, nullptr);
    ::alarm(30);                           // if the unwinder waits for a lock the interrupted code holds: everything above is printed
    void* frames[64];                      // the type backtrace() fills
    int n=0;
    if (unwinderReady)
    {
        Put("[FP trap] backtrace (scripts/fptrap-symbolize <log> turns these frames into function and file:line):\n");
        n=::backtrace(frames, 64);
    }
    // A library's constructor trapped: backtrace would load the unwinder now, in a process still loading, and crashes there (every program,
    // cloud run of 2026-12-30).
    else Put("[FP trap] no backtrace: the program was still loading its libraries\n");
    // One frame per line, `<object>(<symbol>+<offset>) [<address>]` (or `(+<offset>)` for an unexported symbol, which is every symbol of a
    // static libqchem): the <object>(+<offset>) pair is what fptrap-symbolize needs.
    for (int i=0; i<n; i++) {Put("[FP trap] frame "); ::backtrace_symbols_fd(frames+i, 1, 2);}
    Put("[FP trap] end\n");
    ::sigaction(SIGABRT, &dfl, nullptr);
    ::abort();                             // never throw out of a signal handler; abort leaves a core for gdb
}

#ifdef QCHEM_FPTRAP_PRELOAD
__attribute__((constructor(101)))
#endif
void Arm(int, char**, char**)
{
    struct sigaction sa{};
    sa.sa_sigaction=OnSIGFPE;
    sa.sa_flags=SA_SIGINFO;
    ::sigemptyset(&sa.sa_mask);
    ::sigaction(SIGFPE, &sa, nullptr);
    ::feclearexcept(FE_ALL_EXCEPT);
    ::feenableexcept(FE_INVALID);          // FE_DIVBYZERO / FE_OVERFLOW stay masked: an infinity is a legitimate value
}
#ifndef QCHEM_FPTRAP_PRELOAD
__attribute__((section(".preinit_array"), used)) void (*const armBeforeEverything)(int, char**, char**)=Arm;
#endif

// backtrace's first call loads the unwinder (libgcc_s), which is not async-signal-safe: done here, in an ordinary constructor, because the
// dynamic linker is not ready for a dlopen while .preinit_array runs.
__attribute__((constructor)) void WarmBacktrace() {void* warm[2]; ::backtrace(warm, 2); unwinderReady=1;}

} // namespace
