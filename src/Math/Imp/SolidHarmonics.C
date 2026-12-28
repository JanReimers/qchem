// File: Math/Imp/SolidHarmonics.C  Real spherical harmonics and their Cartesian forms: the bodies (qcMath review M6).
module qchem.Math.SolidHarmonics;
import std.compat;
import qchem.Constants;   // Pi

namespace qchem::Math
{

HarmonicC2S GenerateSolidHarmonics(int l)
{
    if (l<0) throw std::invalid_argument("GenerateSolidHarmonics: l="+std::to_string(l)+" < 0");
    auto fact=[](int n){ double f=1.0; for (int i=2;i<=n;i++) f*=i; return f; };
    auto binom=[&](int n,int k){ return fact(n)/(fact(k)*fact(n-k)); };
    HarmonicC2S out;
    for (int m=-l;m<=l;m++)
    {
        const int am=m<0 ? -m : m;
        std::map<Monomial,double> poly;
        // (x+iy)^am = sum_j C(am,j) x^(am-j) (iy)^j: Re keeps j even, Im keeps j odd, sign i^j.
        for (int j=0;j<=am;j++)
        {
            if ((m<0) != (j%2==1)) continue;                     // cos(m>=0) <- even j; sin(m<0) <- odd j
            const double pre=binom(am,j)*(((m<0 ? (j-1)/2 : j/2)%2) ? -1.0 : 1.0);
            for (int k=0;2*k<=l-am;k++)
            {
                const double a=((k%2) ? -1.0 : 1.0)*fact(2*l-2*k)/(fact(k)*fact(l-k)*fact(l-am-2*k));
                // r^(2k) = (x^2+y^2+z^2)^k = sum_{p+q+s=k} k!/(p!q!s!) x^2p y^2q z^2s
                for (int pp=0;pp<=k;pp++)
                    for (int qq=0;pp+qq<=k;qq++)
                    {
                        const int ss=k-pp-qq;
                        const double mult=fact(k)/(fact(pp)*fact(qq)*fact(ss));
                        poly[Monomial{am-j+2*pp, j+2*qq, l-am-2*k+2*ss}] += pre*a*mult;
                    }
            }
        }
        double cmax=0.0;
        for (const auto& [mono,c] : poly) cmax=std::max(cmax, c<0 ? -c : c);
        std::vector<CartTerm> h;
        for (const auto& [mono,c] : poly) if ((c<0 ? -c : c) > 1e-12*cmax) h.push_back({mono,c/cmax});
        out.push_back(std::move(h));
    }
    return out;
}

HarmonicC2S SphericalLMultiplet(int l)
{
    using M = Monomial;   // M{a,b,c} == monomial x^a y^b z^c
    switch (l)
    {
    case 0: return {
        { {M{0,0,0}, 1.0} },                                              // s
    };
    case 1: return {
        { {M{0,1,0}, 1.0} },                                             // m=-1  y
        { {M{0,0,1}, 1.0} },                                             // m= 0  z
        { {M{1,0,0}, 1.0} },                                             // m=+1  x
    };
    case 2: return {
        { {M{1,1,0}, 1.0} },                                            // m=-2  xy
        { {M{0,1,1}, 1.0} },                                            // m=-1  yz
        { {M{0,0,2}, 1.0}, {M{2,0,0},-0.5}, {M{0,2,0},-0.5} },          // m= 0  z^2 - (x^2+y^2)/2
        { {M{1,0,1}, 1.0} },                                            // m=+1  xz
        { {M{2,0,0}, 1.0}, {M{0,2,0},-1.0} },                           // m=+2  x^2 - y^2
    };
    case 3: return {
        { {M{2,1,0}, 3.0}, {M{0,3,0},-1.0} },                          // m=-3  3x^2 y - y^3
        { {M{1,1,1}, 1.0} },                                           // m=-2  xyz
        { {M{0,1,2}, 4.0}, {M{2,1,0},-1.0}, {M{0,3,0},-1.0} },         // m=-1  y(4z^2 - x^2 - y^2)
        { {M{0,0,3}, 2.0}, {M{2,0,1},-3.0}, {M{0,2,1},-3.0} },         // m= 0  z(2z^2 - 3x^2 - 3y^2)
        { {M{1,0,2}, 4.0}, {M{3,0,0},-1.0}, {M{1,2,0},-1.0} },         // m=+1  x(4z^2 - x^2 - y^2)
        { {M{2,0,1}, 1.0}, {M{0,2,1},-1.0} },                          // m=+2  z(x^2 - y^2)
        { {M{3,0,0}, 1.0}, {M{1,2,0},-3.0} },                          // m=+3  x(x^2 - 3y^2)
    };
    default:
        return GenerateSolidHarmonics(l);
    }
}

double RealYlm(int l, int m, const rvec3_t& unit)
{
    const auto& [x, y, z]=unit;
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
    if (l<0 || l>3 || std::abs(m)>l) throw std::runtime_error("YlmCartesian: unsupported (l,m)=("+std::to_string(l)+","+std::to_string(m)+")");
    std::vector<CartTerm> terms=SphericalLMultiplet(l)[size_t(l+m)];
    auto poly=[&terms](const rvec3_t& d)
    {
        double s=0.0;
        for (const auto& t : terms)
            s += t.c * std::pow(d.x,t.p.n) * std::pow(d.y,t.p.l) * std::pow(d.z,t.p.m);
        return s;
    };
    auto fix=[&](const rvec3_t& d)                                 // RealYlm(unit)*r^l / raw(d)
    {
        const double r=norm(d);
        return RealYlm(l, m, d/r)*std::pow(r,l)/poly(d);
    };
    const double N=fix({0.3,0.5,0.7});                               // generic direction (no raw zeros, l<=3)
    if (std::fabs(fix({0.9,-0.2,0.4})-N)>1e-10*std::fabs(N)+1e-14)
        throw std::runtime_error("YlmCartesian: raw solid harmonic is not proportional to RealYlm (convention drift)");
    for (auto& t : terms) t.c*=std::fabs(N);
    return terms;
}

std::vector<CartTerm> MultiplyR2(std::vector<CartTerm> terms, int n)
{
    if (n<0) throw std::invalid_argument("MultiplyR2: n="+std::to_string(n)+" < 0");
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
