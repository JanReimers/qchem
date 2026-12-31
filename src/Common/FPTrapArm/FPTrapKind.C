// File: Common/FPTrapArm/FPTrapKind.C  What a SIGFPE at an instruction means, in words: read by both handlers of the NaN trap
// (doc/Records/FPTrap.md), the one that ends a program (FPTrapArm.C) and the one that records for a host process (Imp/FPTrap.C).
//
// Compiled twice, into the object every executable links and into qcCommon: a program that holds the first never takes the second from
// the archive, because this file defines nothing else.  Async-signal-safe: it reads the instruction's bytes and returns a literal.
#include <signal.h>

extern "C" const char* qchem_fptrap_kind(int code, const unsigned char* at);

namespace {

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
} // namespace

extern "C" const char* qchem_fptrap_kind(int code, const unsigned char* at)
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
