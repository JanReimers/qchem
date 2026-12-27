// File: Math/Rk_Gaussian.C  Slater integrals R^k between radial Gaussian densities.
//
// Two consumers in two libraries: the radial atom's RkEngine (qcRadial_BS, a table per exponent pair for the HF loops) and the
// atom-centred set's bare one-centre integrals (qcBasisSet, ACBN0 over a pseudo-atomic manifold).  qcRadial_BS links qcBasisSet, so
// the kernel sits below both, here in the math leaf.  It replaced a second route in the atom-centred set, the closed form through the
// incomplete beta function, whose alternating sum lost up to 2^(b-1) in relative accuracy as beta/(alpha+beta) -> 1.

//! \brief qchem.Math.Rk_Gaussian: Slater integrals \f$R^k\f$ between radial Gaussian densities.
//! \ingroup qcMath
export module qchem.Math.Rk_Gaussian;
import std.compat;
import qchem.Types;   // rvec_t

export namespace qchem::Math
{

double Rk_Gaussian(int n1, double beta1, int n2, double beta2, int k);
double Rk_GaussianHalf(int nOut, double alpha, int nIn, double beta, int k);
rvec_t Rk_GaussianHalves(double alpha, double beta, int m, int bMax);

} // namespace qchem::Math
