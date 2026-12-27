// File: Math/Imp/RkDerivatives.C  The derivative recursion under Rk_Gaussian and Rk_Slater (the derivation is at the declaration).
module qchem.Math.Internal.RkDerivatives;
import std.compat;

namespace qchem::Math
{

rvec_t RkDerivatives(double D0, double alpha, double beta, double nu, size_t N)
{
    const double E=alpha+beta;
    rvec_t h(N);                                       // h_i = (-d/dalpha)^i h
    double fact=1.0;                                   // i!
    for (size_t i=0;i<N;i++)
    {
        if (i>0) fact*=double(i);
        h[i]=fact*(nu/std::pow(E,double(i+1))+1/std::pow(alpha,double(i+1)));
    }
    rvec_t D(N, 0.0);
    if (N>0) D[0]=D0;
    std::vector<double> binom{1.0};                    // row n-1 of Pascal's triangle
    for (size_t n=1;n<N;n++)
    {
        for (size_t j=0;j<n;j++) D[n]+=binom[j]*D[j]*h[n-1-j];
        std::vector<double> next(n+1, 1.0);            // row n, for the next n
        for (size_t j=1;j<n;j++) next[j]=binom[j-1]+binom[j];
        binom=std::move(next);
    }
    return D;
}

} // namespace qchem::Math
