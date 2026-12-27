// File: Math/Rk_Gaussian.C  Slater integrals R^k between radial Gaussian densities.
//
// Two consumers in two libraries: the radial atom's RkEngine (qcRadial_BS, a table per exponent pair for the HF loops) and the
// atom-centred set's bare one-centre integrals (qcBasisSet, ACBN0 over a pseudo-atomic manifold).  qcRadial_BS links qcBasisSet, so
// the kernel sits below both, here in the math leaf (CleanCode D-RK-ONCE).  It replaced a second route in the atom-centred set, the closed
// form through the incomplete beta function, whose alternating sum lost up to 2^(b-1) in relative accuracy as beta/(alpha+beta) -> 1.

//! \brief qchem.Math.Rk_Gaussian: Slater integrals \f$R^k\f$ between radial Gaussian densities.
//! \ingroup qcMath
//!
//! The Coulomb repulsion between two charge densities on the same centre splits into angular factors and radial integrals, one for each multipole \f$k\f$:
//! \f[ R^k=\int_0^\infty\!\!dr\int_0^\infty\!\!ds\;\rho_1(r)\,\frac{r_<^k}{r_>^{k+1}}\,\rho_2(s),\qquad r_<=\min(r,s),\quad r_>=\max(r,s). \f]
//! They are called Slater integrals, or Slater-Condon parameters, whatever the functions are.  Here each density is a power times a Gaussian,
//! \f[ \rho_i(r)=r^{n_i}e^{-\beta_ir^2}, \f]
//! and \f$n_i\f$ includes the \f$r^2\f$ of the volume element: the product of two radial functions \f$r^{l_a}e^{-ar^2}\f$ and \f$r^{l_b}e^{-br^2}\f$ is a density with
//! \f$n=l_a+l_b+2\f$ and \f$\beta=a+b\f$.  \ref Rk_Slater_usage "qchem.Math.Rk_Slater" is the same for Slater functions.
//!
//! \par How it is computed
//! The double integral is cut along \f$r=s\f$ into two halves.  In the half where the variable \f$s\f$ of the density \f$s^{n_{in}}e^{-\beta s^2}\f$ is below the variable \f$r\f$ of
//! \f$r^{n_{out}}e^{-\alpha r^2}\f$, write \f$b=(n_{out}-k)/2\f$ and \f$m=(n_{in}+k)/2\f$:
//! \f[ H_b(m)=\int_0^\infty\!\!dr\,r^{2b-1}e^{-\alpha r^2}\int_0^r\!\!ds\,s^{2m}e^{-\beta s^2}
//!            =\frac{\Gamma(m+\frac12)}{4}\left(-\frac{\partial}{\partial\alpha}\right)^{\!b-1}\frac{1}{\alpha\,(\alpha+\beta)^{m+1/2}}. \f]
//! Each derivative brings down a factor \f$r^2\f$.  For \f$b=1\f$ swap the two integrals: the one over \f$r\f$, from \f$s\f$ to \f$\infty\f$, is
//! \f$e^{-\alpha s^2}/2\alpha\f$, and the one over \f$s\f$ is a \f$\Gamma\f$ function.  With \f$\nu=m+\frac12\f$ the derivatives \f$D_n\f$ of
//! \f$D_0=1/[\alpha(\alpha+\beta)^\nu]\f$ follow from the lower ones,
//! \f[ D_n=\sum_{j<n}\binom{n-1}{j}D_j\,(n-1-j)!\left[\frac{\nu}{(\alpha+\beta)^{n-j}}+\frac{1}{\alpha^{n-j}}\right]. \f]
//! Every term is positive, so no digits are lost, whatever the two exponents.
//!
//! \anchor Rk_Gaussian_usage
//! \par Usage
//! \include Math/examples/Rk_Gaussian.C
export module qchem.Math.Rk_Gaussian;
import std.compat;
import qchem.Types;   // rvec_t

export namespace qchem::Math
{

//! \f$R^k\f$ between \f$r^{n_1}e^{-\beta_1r^2}\f$ and \f$r^{n_2}e^{-\beta_2r^2}\f$: both halves.  Throws as \c Rk_GaussianHalf does.
double Rk_Gaussian(int n1, double beta1, int n2, double beta2, int k);

//! The half of \f$R^k\f$ with the density \f$s^{n_{in}}e^{-\beta s^2}\f$ inside \f$r^{n_{out}}e^{-\alpha r^2}\f$.  Throws \c std::invalid_argument unless
//! \f$n_{out}-k\f$ is even and at least 2, \f$n_{in}+k\f$ is even and not negative, and the exponents are positive.
double Rk_GaussianHalf(int nOut, double alpha, int nIn, double beta, int k);

//! \f$H_1(m)\dots H_{bMax}(m)\f$, in elements 0 to bMax-1: every power of the outer density for the cost of the highest one, for a caller that
//! fills a table.
rvec_t Rk_GaussianHalves(double alpha, double beta, int m, int bMax);

} // namespace qchem::Math
