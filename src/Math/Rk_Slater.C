// File: Math/Rk_Slater.C  Slater integrals R^k between radial Slater densities.

//! \brief qchem.Math.Rk_Slater: Slater integrals \f$R^k\f$ between radial Slater densities.
//! \ingroup qcMath
export module qchem.Math.Rk_Slater;
import std.compat;
import qchem.Types;   // rvec_t

export namespace qchem::Math
{

double Rk_Slater(int n1, double beta1, int n2, double beta2, int k);
double Rk_SlaterHalf(int nOut, double alpha, int nIn, double beta, int k);
rvec_t Rk_SlaterHalves(double alpha, double beta, int q, int pMax);

} // namespace qchem::Math
