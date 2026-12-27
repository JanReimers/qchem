// File: Math/Rk_Slater.C  Slater integrals R^k between radial Slater densities.
//
// The recursion was inline in the radial atom's RkEngine until 2026-12-27; it is the Gaussian one with another nu, so both now call
// qchem.Math.Internal.RkDerivatives.

//! \brief qchem.Math.Rk_Slater: Slater integrals \f$R^k\f$ between radial Slater densities.
//! \ingroup qcMath
//!
//! The integral of \ref Rk_Gaussian_usage "qchem.Math.Rk_Gaussian",
//! \f[ R^k=\int_0^\infty\!\!dr\int_0^\infty\!\!ds\;\rho_1(r)\,\frac{r_<^k}{r_>^{k+1}}\,\rho_2(s), \f]
//! for densities that are a power times a simple exponential,
//! \f[ \rho_i(r)=r^{n_i}e^{-\beta_ir}. \f]
//! Again \f$n_i\f$ includes the \f$r^2\f$ of the volume element: the product of two radial functions \f$r^{n_a-1}e^{-ar}\f$ and \f$r^{n_b-1}e^{-br}\f$ has \f$n=n_a+n_b\f$ and \f$\beta=a+b\f$.
//!
//! \par How it is computed
//! As for Gaussians, in two halves.  With \f$p=n_{out}-k-1\f$ and \f$q=n_{in}+k\f$,
//! \f[ H_p(q)=\int_0^\infty\!\!dr\,r^{p}e^{-\alpha r}\int_0^r\!\!ds\,s^{q}e^{-\beta s}
//!            =q!\left(-\frac{\partial}{\partial\alpha}\right)^{\!p}\frac{1}{\alpha\,(\alpha+\beta)^{q+1}}, \f]
//! and the derivatives come from the same recursion, with \f$\nu=q+1\f$.  Each derivative brings down only one factor \f$r\f$, so here \f$n\f$ and \f$k\f$ need
//! not be both even or both odd.
//!
//! \anchor Rk_Slater_usage
//! \par Usage
//! \include Math/examples/Rk_Slater.C
export module qchem.Math.Rk_Slater;
import std.compat;
import qchem.Types;   // rvec_t

export namespace qchem::Math
{

//! \f$R^k\f$ between \f$r^{n_1}e^{-\beta_1r}\f$ and \f$r^{n_2}e^{-\beta_2r}\f$: both halves.  Throws as \c Rk_SlaterHalf does.
double Rk_Slater(int n1, double beta1, int n2, double beta2, int k);

//! The half of \f$R^k\f$ with the density \f$s^{n_{in}}e^{-\beta s}\f$ inside \f$r^{n_{out}}e^{-\alpha r}\f$.  Throws \c std::invalid_argument unless
//! \f$n_{out}-k\ge1\f$, \f$n_{in}+k\ge0\f$ and the exponents are positive.
double Rk_SlaterHalf(int nOut, double alpha, int nIn, double beta, int k);

//! \f$H_0(q)\dots H_{pMax}(q)\f$, in elements 0 to pMax: every power of the outer density for the cost of the highest one, for a caller that
//! fills a table.
rvec_t Rk_SlaterHalves(double alpha, double beta, int q, int pMax);

} // namespace qchem::Math
