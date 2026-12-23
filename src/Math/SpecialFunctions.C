// File: Math/SpecialFunctions.C  Special functions (spherical Bessel, Legendre) returning rvec_t.
//! \file Math/SpecialFunctions.C
//! \brief Special functions (spherical Bessel, Legendre) returning rvec_t.
//! \ingroup qcMath
//
// These live in their own module rather than qchem.Math because they return rvec_t: qchem.Math is
// below qchem.Types in the module DAG (qchem.Vector3D re-imports qchem.Math, qchem.Types imports
// qchem.Vector3D), so Math cannot depend on rvec_t without a cycle.  qchem.SpecialFunctions sits
// above Types and so returns rvec_t directly -- callers avoid std::vector<->rvec_t conversions.
module;

export module qchem.SpecialFunctions;
import std.compat;   // std as a module; std.compat because the code uses ::size_t, ::abs
import qchem.Types;   // rvec_t

export namespace qchem::SpecialFunctions
{
    //! Spherical Bessel functions \f$j_0(x)\dots j_{lmax}(x)\f$ via the stable downward (Miller) recurrence.  \f$j_l(0)=\delta_{l0}\f$.
    //! Three details, each earned by a wrong value against the reference table (src/Math/tests/SpecialFunctions.C, 2026-11-24):
    //!   - NORMALISE on whichever of \f$j_0=\sin x/x\f$, \f$j_1\f$ is larger in magnitude: they have no common zero.  Normalising on
    //!     \f$j_0\f$ alone gave every \f$j_{l\ge1}\f$ 40-90% wrong at \f$x=n\pi\f$.  \f$j_0\f$ itself is then set from its closed form (the
    //!     recurrence gets it by cancellation near its zeros).
    //!   - START at \f$\max(lmax,x)+20+4\sqrt{x}\f$: the recurrence must begin well above \f$x\f$, where it is stable.  The old
    //!     \f$lmax+15+x\f$ left \f$j_2(50)\f$ wrong by 4e-10 (relative) when lmax=3.
    //!   - RESCALE as the trial values grow (\f$\prod (2l+1)/x\f$ overflows a double for tiny \f$x\f$ and large lmax).
    //! Throws std::invalid_argument for \a lmax < 0.
    rvec_t SphericalBessel(int lmax, double x);

    //! Spherical Bessel \f$j_1(x)\f$ as a scalar (avoids a vector allocation).  The closed form \f$\sin x/x^2-\cos x/x\f$ subtracts two
    //! terms of size \f$1/x\f$ to leave \f$\approx x/3\f$, losing \f$\log_{10}(3/x^2)\f$ digits, so below \f$|x|=0.5\f$ the power series
    //! \f$j_1(x)=\sum_k (-x^2/2)^k\,x/(k!\,(2k+3)!!)\f$ is summed instead (qcMath review M5).
    double SphericalBessel1(double x);

    //! Derivatives \f$j_0'(x)\dots j_{lmax}'(x)\f$ from a precomputed \a j array (\f$j_0\dots j_{lmax}\f$ at the same \a x):
    //! \f$j_0'=-j_1\f$ and \f$j_l'=j_{l-1}-\tfrac{l+1}{x}j_l\f$ for \f$l\ge1\f$.  (The \f$l=0\f$ case used to be
    //! \f$\cos x/x-j_0/x\f$, two \f$1/x\f$ terms cancelling to \f$-x/3\f$: 6 digits left at \f$x=10^{-5}\f$, inf at 0.)  At \f$x=0\f$
    //! the limits \f$j_1'(0)=1/3\f$, \f$j_{l\ne1}'(0)=0\f$.  Throws std::invalid_argument for \a lmax < 0 or a \a j shorter than lmax+1.
    rvec_t SphericalBesselPrime(int lmax, double x, const rvec_t& j);

    //! Legendre polynomials \f$P_0(x)\dots P_{lmax}(x)\f$ via the (stable) upward recurrence.  Throws std::invalid_argument for \a lmax < 0.
    rvec_t LegendreP(int lmax, double x);
}
