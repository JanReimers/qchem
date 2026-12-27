// File: Math/SpecialFunctions.C  Spherical Bessel functions and Legendre polynomials.
//
// Three details of SphericalBessel, each earned by a wrong value against the reference table (src/Math/tests/SpecialFunctions.C, 2026-11-24):
//   - NORMALISE on whichever of j_0 = sin x/x, j_1 is larger in magnitude: they have no common zero.  Normalising on j_0 alone gave every
//     j_{l>=1} 40-90% wrong at x = n pi.  j_0 itself is then set from its closed form (the recurrence gets it by cancellation near its zeros).
//   - START at max(lmax,x)+20+4 sqrt(x): the recurrence must begin well above x, where it is stable.  The old lmax+15+x left j_2(50) wrong
//     by 4e-10 (relative) when lmax=3.
//   - RESCALE as the trial values grow (prod (2l+1)/x overflows a double for tiny x and large lmax).
// SphericalBessel1 and SphericalBesselPrime: the closed forms they replaced lost digits at small x (qcMath review M5).

//! \brief qchem.SpecialFunctions: spherical Bessel functions \f$j_l(x)\f$ and Legendre polynomials \f$P_l(x)\f$.
//! \ingroup qcMath
//!
//! Both appear when a plane wave is expanded about an atom:
//! \f[ e^{i\mathbf{q}\cdot\mathbf{r}}=\sum_{l=0}^\infty i^l\,(2l+1)\,j_l(qr)\,P_l(\hat{\mathbf{q}}\cdot\hat{\mathbf{r}}). \f]
//! The functions return all orders from 0 to \a lmax at once, because the recurrences they use produce them all.  They keep full precision for every \f$x\ge0\f$,
//! at and near zero included, where the textbook formulas subtract nearly equal numbers.
//!
//! \anchor SpecialFunctions_usage
//! \par Usage
//! \include Math/examples/SpecialFunctions.C
export module qchem.SpecialFunctions;
import std.compat;
import qchem.Types;   // rvec_t

//! Spherical Bessel functions and Legendre polynomials: see \ref SpecialFunctions_usage "qchem.SpecialFunctions".
export namespace qchem::SpecialFunctions
{
    //! \f$j_0(x)\dots j_{lmax}(x)\f$, by the recurrence \f$j_{l-1}=\frac{2l+1}{x}j_l-j_{l+1}\f$ run downwards from an order where \f$j_l\f$ is negligible.
    //! Throws \c std::invalid_argument for \f$lmax<0\f$.
    rvec_t SphericalBessel(int lmax, double x);

    //! \f$j_1(x)=\dfrac{\sin x}{x^2}-\dfrac{\cos x}{x}\f$ alone.  Below \f$|x|=0.5\f$, where the two terms nearly cancel, it is summed from its power
    //! series \f$\sum_k\dfrac{(-x^2/2)^k\,x}{k!\,(2k+3)!!}\f$.
    double SphericalBessel1(double x);

    //! The derivatives \f$j_0'(x)\dots j_{lmax}'(x)\f$, where \a j holds \f$j_0(x)\dots j_{lmax}(x)\f$ from `SphericalBessel`:
    //! \f[ j_0'=-j_1,\qquad j_l'=j_{l-1}-\frac{l+1}{x}\,j_l\quad(l\ge1). \f]
    //! Throws \c std::invalid_argument for \f$lmax<0\f$, or when \a j is too short.
    rvec_t SphericalBesselPrime(int lmax, double x, const rvec_t& j);

    //! \f$P_0(x)\dots P_{lmax}(x)\f$, by \f$(l+1)P_{l+1}=(2l+1)\,x\,P_l-l\,P_{l-1}\f$.  Throws \c std::invalid_argument for \f$lmax<0\f$.
    rvec_t LegendreP(int lmax, double x);
}
