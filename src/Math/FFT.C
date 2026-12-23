// File: Math/FFT.C  Complex FFT for the plane-wave transforms: radix-2 Cooley-Tukey (power-of-two N,
//! \file Math/FFT.C
//! \brief Complex FFT for the plane-wave transforms: radix-2 Cooley-Tukey (power-of-two N, the historical engine, kept BIT-IDENTICAL) +
//! PocketFFT (submodules/pocketfft, header-only BSD-3 -- the engine NumPy/SciPy ship) for ARBITRARY N.
//! \ingroup qcMath
// the historical engine, kept BIT-IDENTICAL) + PocketFFT (submodules/pocketfft, header-only BSD-3 --
// the engine NumPy/SciPy ship) for ARBITRARY N.
//
// WHY two engines (doc/GPWPlan.md, mixed-radix increment 2026-07-22): the pow2 raster padding costs GPW
// dearly -- at NaF's Ecut=160 the alias-free raster is 128^3 where CP2K's mixed-radix engine runs 36^3
// (45x the points, multiplying through every N^3-scaled cost: pair boxes, stream caches, sweeps).  A
// finer menu of admissible N (5-smooth numbers 2^a 3^b 5^c) needs an arbitrary-N FFT; PocketFFT also
// positions the future FFT-rate-limited workloads (PW + ultrasoft PPs).  The pow2 path DISPATCHES to the
// original radix-2 so every existing grid result stays bit-identical until the AutoGrid policy flip
// (a separate, anchor-re-pinning increment) deliberately changes N.
//
// Conventions: the transforms are UNNORMALISED.  FFT1D/FFT3D with
//   sign=-1  compute  X_k = sum_j x_j e^{-2*pi*i*j.k/N}   (forward),
//   sign=+1  compute  x_j = sum_k X_k e^{+2*pi*i*j.k/N}   (inverse, caller divides by prod(N)).
// PocketFFT's c2c uses the same sign/normalisation convention (FORWARD=-1, no scaling at fct=1).
export module qchem.FFT;
import std.compat;   // std as a module; std.compat because the code uses ::size_t, ::abs
import qchem.Types;   // cvec_t, ivec3_t

export namespace qchem::FFT
{

//! True if \a n is a power of two (and non-zero).
inline bool IsPow2(size_t n) {return n!=0 && (n & (n-1))==0;}

//! Smallest power of two >= \a n (>=1).
inline size_t NextPow2(size_t n)
{
    size_t p=1;
    while (p<n) p<<=1;
    return p;
}

//! Smallest 5-SMOOTH number (\f$2^a3^b5^c\f$) >= \a n (>=1) -- the mixed-radix FFT grid menu (PocketFFT
//! handles any N, but 5-smooth sizes keep the transform in its fast radix kernels; CP2K restricts its
//! grids the same way).  The AutoGrid policy flip replaces \c NextPow2 with this (36 instead of 64,
//! 45 instead of 128 per axis -- the raster-volume lever).
inline size_t Next5Smooth(size_t n)
{
    if (n<=1) return 1;
    size_t best=NextPow2(n);                       // a valid 5-smooth bound to beat
    for (size_t p5=1; p5<best; p5*=5)
        for (size_t p35=p5; p35<best; p35*=3)
        {
            size_t s=p35;
            while (s<n) s<<=1;                     // s = p35 * 2^a >= n
            if (s<best) best=s;
        }
    return best;
}

//! In-place radix-2 Cooley-Tukey FFT of \a a (size MUST be a power of two).  \a sign = -1 forward,
//! +1 inverse; unnormalised (see the file header).  The HISTORICAL engine -- kept verbatim so every
//! pow2-grid result in the suite stays bit-identical; arbitrary-N callers go through FFT3D's dispatch.
void FFT1D(cvec_t& a, int sign);

//! 3-D FFT of a grid stored row-major as a flat vector (index = (i0*n1 + i1)*n2 + i2).  \a sign /
//! normalisation as FFT1D.  DISPATCH: all-pow2 \a n runs the historical per-axis radix-2 (bit-identical
//! to every committed grid anchor); any other \a n runs PocketFFT's mixed-radix c2c (any N, all three
//! axes in one call).
cvec_t FFT3D(cvec_t data, const ivec3_t& n, int sign);

} //namespace
