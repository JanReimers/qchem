// File: Math/Imp/SpecialFunctions.C  Spherical Bessel and Legendre bodies (moved out of the interface, qcMath review M5).
module qchem.SpecialFunctions;
import std.compat;

namespace qchem::SpecialFunctions
{
namespace
{
void RequireLMax(int lmax, const char* who)
{
    if (lmax<0) throw std::invalid_argument(std::string(who)+": lmax="+std::to_string(lmax)+" < 0");
}
}

rvec_t SphericalBessel(int lmax, double x)
{
    RequireLMax(lmax, "SpecialFunctions::SphericalBessel");
    rvec_t j(lmax+1, 0.0);
    if (std::fabs(x)<1e-12) { j[0]=1.0; return j; }
    const int top=std::max(lmax,static_cast<int>(std::fabs(x)))+20+static_cast<int>(4.0*std::sqrt(std::fabs(x)));
    rvec_t t(top+2, 0.0);
    t[top]=1e-30;
    for (int l=top; l>=1; --l)
    {
        t[l-1]=(2*l+1)/x*t[l]-t[l+1];
        if (std::fabs(t[l-1])>1e250)
            for (int k=l-1; k<=top; ++k) t[k]*=1e-250;
    }
    const double j0=std::sin(x)/x, j1=std::sin(x)/(x*x)-std::cos(x)/x;
    const double scale = std::fabs(j0)>=std::fabs(j1) ? j0/t[0] : j1/t[1];
    for (int l=0; l<=lmax; ++l) j[l]=t[l]*scale;
    j[0]=j0;
    return j;
}

double SphericalBessel1(double x)
{
    // Series below 0.5: term ratio -x^2/(2(k+1)(2k+5)) <= 0.025, so 8 terms reach 1e-17 relative.  Above, the closed form loses
    // at most log10(3/x^2) < 1.1 digits.
    if (std::fabs(x)<0.5)
    {
        const double y=-0.5*x*x;
        double term=x/3.0, sum=term;
        for (int k=1; k<=8; ++k) { term*=y/(k*(2*k+3)); sum+=term; }
        return sum;
    }
    return std::sin(x)/(x*x) - std::cos(x)/x;
}

rvec_t SphericalBesselPrime(int lmax, double x, const rvec_t& j)
{
    RequireLMax(lmax, "SpecialFunctions::SphericalBesselPrime");
    if (j.size()<size_t(lmax+1))
        throw std::invalid_argument("SpecialFunctions::SphericalBesselPrime: j holds "+std::to_string(j.size())+" values, lmax="
                                    +std::to_string(lmax)+" needs "+std::to_string(lmax+1));
    rvec_t jp(lmax+1, 0.0);
    if (std::fabs(x)<1e-12)                     // the x->0 limits: j_l ~ x^l/(2l+1)!!, so only j_1' = 1/3 survives
    {
        if (lmax>=1) jp[1]=1.0/3.0;
        return jp;
    }
    jp[0]= lmax>=1 ? -j[1] : -SphericalBessel1(x);   // j_0' = -j_1: no cancellation
    for (int l=1; l<=lmax; ++l) jp[l]=j[l-1] - (l+1)/x*j[l];
    return jp;
}

rvec_t LegendreP(int lmax, double x)
{
    RequireLMax(lmax, "SpecialFunctions::LegendreP");
    rvec_t P(lmax+1, 0.0);
    P[0]=1.0; if (lmax>=1) P[1]=x;
    for (int l=1; l<lmax; ++l) P[l+1]=((2*l+1)*x*P[l]-l*P[l-1])/(l+1);
    return P;
}
}
