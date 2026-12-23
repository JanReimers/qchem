// File: NanMax.C  A max (and a min) that PROPAGATES a NaN, for every max-error gate (CleanCode D-NAN-SWALLOW-GATE, lane A 2026-12-20;
//! \file Math/NanMax.C
//! \brief A max (and a min) that PROPAGATES a NaN, for every max-error gate (CleanCode D-NAN-SWALLOW-GATE, lane A 2026-12-20; production
//! gates D-NAN-SWALLOW-PROD).
//! \ingroup qcMath
// production gates D-NAN-SWALLOW-PROD).
//
// std::max(m, x) is (m < x) ? x : m, and every comparison with a NaN is false, so std::max(m, NaN) returns m: a gate written
// `diff = std::max(diff, std::abs(a-b))` DROPS a NaN element, and a NaN quantity reads as a perfect 0 that passes EXPECT_LT(diff, tol).
// It bit once: VWN's atom kernel went NaN in the far tail and ResponseKernel.Ne_LDA_* printed max|analytic-FD| 0 and passed.  Write
// `diff = NanMax(diff, std::abs(a-b))` instead: a NaN on either side gives NaN, which then fails any EXPECT_LT / EXPECT_NEAR.
// Header-only (a template, no Imp/): any test exe reaches it through qcMath with no heavy import.  It lives in qcMath, not qcCommon
// (CleanCode D-NANMAX-HOME, user 2026-12-21): it is numerics, not run-time machinery.
export module qchem.NanMax;
import std;

export namespace qchem
{

//! max(m, x), except that a NaN on either side gives NaN (std::max(m, NaN) returns m).  Integral types behave as std::max.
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

//! min(m, x), except that a NaN on either side gives NaN (std::min(m, NaN) returns m): a running SMALLEST gap / eigenvalue / trial energy
//! (CleanCode D-NAN-SWALLOW-PROD).  Integral types behave as std::min.
template <class T> constexpr T NanMin(T m, T x)
{
    if constexpr (std::is_floating_point_v<T>)
        if (std::isnan(m) || std::isnan(x)) return std::numeric_limits<T>::quiet_NaN();
    return std::min(m, x);
}

} // namespace qchem
