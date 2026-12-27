// File: Math/Imp/Rk_Slater.C  Slater integrals between radial Slater densities (the derivation is at the declaration).
module qchem.Math.Rk_Slater;
import std.compat;
import qchem.Math.Internal.RkDerivatives;

namespace qchem::Math
{

rvec_t Rk_SlaterHalves(double alpha, double beta, int q, int pMax)
{
    if (pMax<0 || q<0 || !(alpha>0.0) || !(beta>0.0))
        throw std::invalid_argument("Math::Rk_SlaterHalves: needs pMax >= 0, q >= 0 and positive exponents (pMax="+std::to_string(pMax)
                                    +", q="+std::to_string(q)+")");
    const double nu=q+1;
    double fact=1.0;                                   // q!
    for (int j=2;j<=q;j++) fact*=double(j);
    return RkDerivatives(fact/(alpha*std::pow(alpha+beta,nu)), alpha, beta, nu, size_t(pMax+1));
}

double Rk_SlaterHalf(int nOut, double alpha, int nIn, double beta, int k)
{
    if (nOut-k<1 || nIn+k<0)
        throw std::invalid_argument("Math::Rk_SlaterHalf: needs nOut-k >= 1 and nIn+k >= 0 (nOut="+std::to_string(nOut)+", nIn="
                                    +std::to_string(nIn)+", k="+std::to_string(k)+")");
    const int p=nOut-k-1;
    return Rk_SlaterHalves(alpha, beta, nIn+k, p)[size_t(p)];
}

double Rk_Slater(int n1, double beta1, int n2, double beta2, int k)
{
    return Rk_SlaterHalf(n1,beta1,n2,beta2,k)+Rk_SlaterHalf(n2,beta2,n1,beta1,k);
}

} // namespace qchem::Math
