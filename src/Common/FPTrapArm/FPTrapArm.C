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
// NO qchem IMPORT: some samples link qcMath alone.  The crash note is read through a WEAK symbol, absent in a program without qcCommon.
#include <execinfo.h>   // backtrace, backtrace_symbols_fd (glibc; async-signal-safe once warmed, see WarmBacktrace)
#include <fenv.h>       // feenableexcept (a GNU extension)
#include <signal.h>
#include <stdint.h>
#include <stdlib.h>
#include <unistd.h>

extern "C" __attribute__((weak)) const char* qchem_crash_note_run();     // Common/Imp/FPTrap.C: the report run in progress ("" = none)
extern "C" __attribute__((weak)) const char* qchem_crash_note_state();   // the last state this process saved ("" = none)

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
//! What the instruction at \a p does when it raises FE_INVALID.  x86's INVALID has three causes: a NaN made, a comparison that met one, and a
//! conversion of an infinite or out-of-range number to an integer, which makes no NaN.  The opcode tells them apart.
enum class Raised {ANaN, AComparison, AnIntegerConversion};
Raised WhatRaised(const unsigned char* p)
{
    int prefix=0;                                             // 0 none, 1 = 66, 2 = F3, 3 = F2 (VEX's and EVEX's own numbering)
    unsigned op=0;
    if      (p[0]==0xC5)                     {prefix=p[1]&3; op=p[2];}
    else if (p[0]==0xC4 && (p[1]&0x1F)==1)   {prefix=p[2]&3; op=p[3];}
    else if (p[0]==0x62 && (p[1]&0x07)==1)   {prefix=p[2]&3; op=p[4];}
    else
    {
        for (;; p++)
            if      (*p==0x66) {if (!prefix) prefix=1;}
            else if (*p==0xF3) prefix=2;
            else if (*p==0xF2) prefix=3;
            else break;
        if ((*p&0xF0)==0x40) p++;                             // REX
        if (*p!=0x0F) return Raised::ANaN;
        op=p[1];
    }
    switch (op)
    {
        case 0x2C: case 0x2D:            return Raised::AnIntegerConversion;                            // cvt(t)sd2si, cvt(t)ss2si
        case 0x5B: if (prefix==1 || prefix==2) return Raised::AnIntegerConversion; break;               // cvt(t)ps2dq
        case 0xE6: if (prefix==1 || prefix==3) return Raised::AnIntegerConversion; break;               // cvt(t)pd2dq
        case 0x78: case 0x79:            return Raised::AnIntegerConversion;                            // AVX-512 to unsigned or 64 bits
        case 0x7A: case 0x7B: if (prefix==1) return Raised::AnIntegerConversion; break;                 // AVX-512 cvt(t)p*2qq
        case 0x2F: case 0xC2: case 0x5D: case 0x5F: return Raised::AComparison;                         // comis, cmp, min, max
        default: break;
    }
    return Raised::ANaN;
}
const char* Kind(int code, const unsigned char* at)
{
    switch (code)
    {
        case FPE_FLTINV:
            switch (WhatRaised(at))
            {
                case Raised::AnIntegerConversion: return "FE_INVALID: an infinite or out-of-range number was converted to an integer (no NaN was made)";
                case Raised::AComparison:         return "FE_INVALID: a comparison, min or max met a NaN that already existed (a marker? a value read from a file?)";
                case Raised::ANaN:                break;
            }
            return "FE_INVALID: an operation made a NaN (0/0, inf-inf, 0*inf, sqrt(-1), a libm domain error)";
        case FPE_FLTDIV: return "FE_DIVBYZERO";
        case FPE_FLTOVF: return "FE_OVERFLOW";
        case FPE_INTDIV: return "integer divide by zero";
        default:         return "floating-point exception";
    }
}
//! Set once, by WarmBacktrace, before main and before any thread of ours: may the handler ask for a backtrace?  Per process is right (one
//! unwinder per process); a sig_atomic_t because a signal handler reads it.
volatile sig_atomic_t unwinderReady=0;

void OnSIGFPE(int, siginfo_t* si, void*)   // the signature sigaction demands
{
    Put("\n[FP trap] SIGFPE, "); Put(Kind(si->si_code, static_cast<const unsigned char*>(si->si_addr)));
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
__attribute__((section(".preinit_array"), used)) void (*const armBeforeEverything)(int, char**, char**)=Arm;

// backtrace's first call loads the unwinder (libgcc_s), which is not async-signal-safe: done here, in an ordinary constructor, because the
// dynamic linker is not ready for a dlopen while .preinit_array runs.
__attribute__((constructor)) void WarmBacktrace() {void* warm[2]; ::backtrace(warm, 2); unwinderReady=1;}

} // namespace
