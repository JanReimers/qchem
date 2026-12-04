// File: Math/Imp/GaussianSlater.C  The Gaussian Slater kernel (the derivation is at the declaration).
module qchem.Math.GaussianSlater;
import std.compat;

namespace qchem::Math
{

rvec_t SlaterHalves(double alpha, double beta, int m, int bMax)
{
    if (bMax<1 || m<0 || !(alpha>0.0) || !(beta>0.0))
        throw std::invalid_argument("Math::SlaterHalves: needs bMax >= 1, m >= 0 and positive exponents (bMax="+std::to_string(bMax)
                                    +", m="+std::to_string(m)+")");
    const double E=alpha+beta, mh=m+0.5;
    const size_t N=size_t(bMax);                       // D_0 .. D_{bMax-1}
    rvec_t h(N);                                       // h_i = (-d/dalpha)^i h
    double fact=1.0;                                   // i!
    for (size_t i=0;i<N;i++)
    {
        if (i>0) fact*=double(i);
        h[i]=fact*(mh/std::pow(E,double(i+1))+1/std::pow(alpha,double(i+1)));
    }
    double dfact=1.0;                                  // (2m-1)!!
    for (int j=2*m-1;j>1;j-=2) dfact*=double(j);
    const double gamma4=std::ldexp(std::sqrt(std::numbers::pi)*dfact, -(m+2));   // Gamma(m+1/2)/4 = sqrt(pi) (2m-1)!! / 2^(m+2)
    rvec_t D(N, 0.0);
    D[0]=gamma4/(alpha*std::pow(E,mh));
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

double SlaterHalf(int Pout, double alpha, int Pin, double beta, int k)
{
    if ((Pout-k)%2 || (Pin+k)%2 || Pout-k<2 || Pin+k<0)
        throw std::invalid_argument("Math::SlaterHalf: the outer power and k must share parity with Pout-k >= 2, and Pin+k even >= 0 (Pout="
                                    +std::to_string(Pout)+", Pin="+std::to_string(Pin)+", k="+std::to_string(k)+")");
    const int b=(Pout-k)/2;
    return SlaterHalves(alpha, beta, (Pin+k)/2, b)[size_t(b-1)];
}

double SlaterRk(int P1, double beta1, int P2, double beta2, int k)
{
    return SlaterHalf(P1,beta1,P2,beta2,k)+SlaterHalf(P2,beta2,P1,beta1,k);
}

} // namespace qchem::Math
