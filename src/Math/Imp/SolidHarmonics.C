// File: Math/Imp/SolidHarmonics.C  Real spherical harmonics and their Cartesian forms: the bodies (qcMath review M6).
module qchem.Math.SolidHarmonics;
import std.compat;

namespace qchem::Math
{

double RealYlm(int l, int m, double x, double y, double z)
{
    using std::sqrt;
    const double pi=Pi;
    switch (l)
    {
    case 0: return 0.5/sqrt(pi);                                            // Y_00
    case 1:
        switch (m)
        {
        case -1: return sqrt(0.75/pi)*y;
        case  0: return sqrt(0.75/pi)*z;
        case  1: return sqrt(0.75/pi)*x;
        }
        break;
    case 2:
        switch (m)
        {
        case -2: return sqrt(15.0/(4*pi))*x*y;
        case -1: return sqrt(15.0/(4*pi))*y*z;
        case  0: return sqrt( 5.0/(16*pi))*(3*z*z-1.0);                     // x^2+y^2+z^2=1
        case  1: return sqrt(15.0/(4*pi))*x*z;
        case  2: return sqrt(15.0/(16*pi))*(x*x-y*y);
        }
        break;
    case 3:
        switch (m)
        {
        case -3: return sqrt( 35.0/(32*pi))*y*(3*x*x-y*y);
        case -2: return sqrt(105.0/(4 *pi))*x*y*z;
        case -1: return sqrt( 21.0/(32*pi))*y*(5*z*z-1.0);
        case  0: return sqrt(  7.0/(16*pi))*z*(5*z*z-3.0);
        case  1: return sqrt( 21.0/(32*pi))*x*(5*z*z-1.0);
        case  2: return sqrt(105.0/(16*pi))*z*(x*x-y*y);
        case  3: return sqrt( 35.0/(32*pi))*x*(x*x-3*y*y);
        }
        break;
    }
    throw std::runtime_error("RealYlm: unsupported (l,m)");
}

std::vector<CartTerm> YlmCartesian(int l, int m)
{
    std::vector<CartTerm> terms=SphericalLMultiplet(l)[size_t(l+m)];
    auto poly=[&terms](double x, double y, double z)
    {
        double s=0.0;
        for (const auto& t : terms)
            s += t.c * std::pow(x,t.p.n) * std::pow(y,t.p.l) * std::pow(z,t.p.m);
        return s;
    };
    auto fix=[&](double x, double y, double z)                     // RealYlm(unit)*r^l / raw(x,y,z)
    {
        double r=std::sqrt(x*x+y*y+z*z);
        return RealYlm(l,m, x/r,y/r,z/r) * std::pow(r,l) / poly(x,y,z);
    };
    const double N=fix(0.3,0.5,0.7);                               // generic direction (no raw zeros, l<=3)
    if (std::fabs(fix(0.9,-0.2,0.4)-N)>1e-10*std::fabs(N)+1e-14)
        throw std::runtime_error("YlmCartesian: raw solid harmonic is not proportional to RealYlm (convention drift)");
    for (auto& t : terms) t.c*=std::fabs(N);
    return terms;
}

std::vector<CartTerm> MultiplyR2(std::vector<CartTerm> terms, int n)
{
    for (int k=0;k<n;k++)
    {
        std::map<Monomial,double> acc;
        for (const auto& t : terms)
            for (int ax=0; ax<3; ax++)
            {
                Monomial p=t.p; p[ax]+=2;
                acc[p]+=t.c;
            }
        terms.clear();
        for (const auto& [p,c] : acc) terms.push_back({p,c});
    }
    return terms;
}

} //namespace
