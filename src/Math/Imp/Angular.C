// File: Math/Imp/Angular.C  The solid-harmonic generators: bodies moved out of the interface (qcMath review M6).
module;
#include <cassert>
module qchem.Math.Angular;
import std.compat;

namespace qchem::Math
{

HarmonicC2S GenerateSolidHarmonics(int l)
{
    assert(l>=0);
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

} //namespace qchem::Math
