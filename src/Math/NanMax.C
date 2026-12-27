// File: NanMax.C  A max (and a min) that keeps a NaN (CleanCode D-NAN-SWALLOW-GATE, D-NAN-SWALLOW-PROD).
//
// It bit once: VWN's atom kernel went NaN in the far tail and ResponseKernel.Ne_LDA_* printed max|analytic-FD| 0 and passed.  It lives in
// qcMath, not qcCommon (CleanCode D-NANMAX-HOME, user 2026-12-21): it is numerics, not run-time machinery.

//! \brief qchem.NanMax: the larger (or smaller) of two numbers, where a NaN always wins.
//! \ingroup qcMath
//!
//! A test often keeps the largest error it has seen: `diff = std::max(diff, error);`.  If one error is NaN, that line throws it away, because every
//! comparison with a NaN is false: the test reports a small error and passes.  With \c NanMax the result becomes NaN, stays NaN, and fails every
//! later `diff < tolerance`.  Use it wherever a largest or smallest value decides something.
//!
//! \anchor NanMax_usage
//! \par Usage
//! \include Math/examples/NanMax.C
export module qchem.NanMax;
import std;

export namespace qchem
{

//! The larger of \a m and \a x, or NaN if either is NaN.  For integers this is \c std::max.
template <class T> constexpr T NanMax(T m, T x)
{
    if constexpr (std::is_floating_point_v<T>)
    {
        // The max never SEES a NaN: the optimizer makes this branchless, computing the max (MAXSD) before the select, and MAXSD on a NaN
        // operand trips the NaN trap (doc/Records/FPTrap.md site 7).  Same value for every non-NaN pair.
        const bool eitherNaN=std::isnan(m) || std::isnan(x);
        const T r=std::max(std::isnan(m) ? T(0) : m, std::isnan(x) ? T(0) : x);
        return eitherNaN ? std::numeric_limits<T>::quiet_NaN() : r;
    }
    else return std::max(m, x);
}

//! The smaller of \a m and \a x, or NaN if either is NaN: for a running smallest gap, eigenvalue or energy.  For integers this is \c std::min.
template <class T> constexpr T NanMin(T m, T x)
{
    if constexpr (std::is_floating_point_v<T>)
        if (std::isnan(m) || std::isnan(x)) return std::numeric_limits<T>::quiet_NaN();
    return std::min(m, x);
}

} // namespace qchem
