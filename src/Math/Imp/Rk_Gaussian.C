// File: Math/Imp/Rk_Gaussian.C  Slater integrals between radial Gaussian densities (the derivation is at the declaration).
module qchem.Math.Rk_Gaussian;
import std.compat;
import qchem.Math.Internal.RkDerivatives;

namespace qchem::Math
{

rvec_t Rk_GaussianHalves(double alpha, double beta, int m, int bMax)
{
    if (bMax<1 || m<0 || !(alpha>0.0) || !(beta>0.0))
        throw std::invalid_argument("Math::Rk_GaussianHalves: needs bMax >= 1, m >= 0 and positive exponents (bMax="+std::to_string(bMax)
                                    +", m="+std::to_string(m)+")");
    const double nu=m+0.5;
    double dfact=1.0;                                  // (2m-1)!!
    for (int j=2*m-1;j>1;j-=2) dfact*=double(j);
    const double gamma4=std::ldexp(std::sqrt(std::numbers::pi)*dfact, -(m+2));   // Gamma(m+1/2)/4 = sqrt(pi) (2m-1)!! / 2^(m+2)
    return RkDerivatives(gamma4/(alpha*std::pow(alpha+beta,nu)), alpha, beta, nu, size_t(bMax));
}

double Rk_GaussianHalf(int nOut, double alpha, int nIn, double beta, int k)
{
    if ((nOut-k)%2 || (nIn+k)%2 || nOut-k<2 || nIn+k<0)
        throw std::invalid_argument("Math::Rk_GaussianHalf: the outer power and k must share parity with nOut-k >= 2, and nIn+k even >= 0 (nOut="
                                    +std::to_string(nOut)+", nIn="+std::to_string(nIn)+", k="+std::to_string(k)+")");
    const int b=(nOut-k)/2;
    return Rk_GaussianHalves(alpha, beta, (nIn+k)/2, b)[size_t(b-1)];
}

double Rk_Gaussian(int n1, double beta1, int n2, double beta2, int k)
{
    return Rk_GaussianHalf(n1,beta1,n2,beta2,k)+Rk_GaussianHalf(n2,beta2,n1,beta1,k);
}

} // namespace qchem::Math
