// File: src/Math/tests/SolidHarmonics.C  qchem.Math.SolidHarmonics: values, expansions and their relations.
#include "gtest/gtest.h"
import std.compat;
import qchem.Math.SolidHarmonics;
import qchem.Constants;   // Pi
import qchem.IntPow;
import qchem.Types;
using namespace qchem;
using Math::CartTerm;
using Math::Monomial;

namespace
{
double Value(const std::vector<CartTerm>& h, const rvec3_t& r)
{
    double s=0.0;
    for (const auto& [p,c] : h) s+=c*intpow(r.x,p.n)*intpow(r.y,p.l)*intpow(r.z,p.m);
    return s;
}
double Coefficient(const std::vector<CartTerm>& h, const Monomial& p)
{
    for (const auto& t : h) if (t.p==p) return t.c;
    return 0.0;
}
//! The integral over the unit sphere of x^a y^b z^c: 0 for an odd power, else 4 pi (a-1)!!(b-1)!!(c-1)!!/(a+b+c+1)!!.
double SphereIntegral(const Monomial& p)
{
    if (p.n%2 || p.l%2 || p.m%2) return 0.0;
    auto oddFactorial=[](int n) {double f=1.0; for (int i=n; i>1; i-=2) f*=i; return f;};   // n!! for odd n
    return FourPi*oddFactorial(p.n-1)*oddFactorial(p.l-1)*oddFactorial(p.m-1)/oddFactorial(p.n+p.l+p.m+1);
}
double Inner(const std::vector<CartTerm>& a, const std::vector<CartTerm>& b)
{
    double s=0.0;
    for (const auto& s1 : a) for (const auto& s2 : b) s+=s1.c*s2.c*SphereIntegral({s1.p.n+s2.p.n, s1.p.l+s2.p.l, s1.p.m+s2.p.m});
    return s;
}
}

// Every pair of harmonics up to l=3, integrated exactly over the sphere: the expansions are orthogonal and normalised.
// The gate: YlmCartesian takes its norm from one direction, (0.3,0.5,0.7), where the worst polynomial (l=3, m=0) is 0.98-1.02 = -0.04, so
// roundoff grows by (0.98+1.02)/0.04 = 50; the norm enters squared, and 2*50*eps = 2.2e-14.
TEST(SolidHarmonics, TheNormalisedExpansionsAreOrthonormalOnTheSphere)
{
    for (int l=0; l<=3; l++) for (int m=-l; m<=l; m++)
        for (int k=0; k<=3; k++) for (int n=-k; n<=k; n++)
            EXPECT_NEAR(Inner(Math::YlmCartesian(l,m), Math::YlmCartesian(k,n)), l==k && m==n ? 1.0 : 0.0, 5e-14)
                << "(" << l << "," << m << ") with (" << k << "," << n << ")";
}

// The two routes to one number, signs included: the closed form in a direction, and the expansion at a point r times that direction.
TEST(SolidHarmonics, TheExpansionIsRToTheLTimesTheValue)
{
    for (const rvec3_t& r : {rvec3_t(0.4,-0.3,1.2), rvec3_t(-1.1,0.7,-0.2)})
        for (int l=0; l<=3; l++) for (int m=-l; m<=l; m++)
        {
            const double y=intpow(norm(r),l)*Math::RealYlm(l, m, r/norm(r));
            EXPECT_NEAR(Value(Math::YlmCartesian(l,m), r), y, 5e-14*std::max(1.0,std::abs(y))) << "l=" << l << " m=" << m;
        }
}

// Moved from UTGaussian_BS (M_Spherical.generated_harmonics_match_tables_and_are_harmonic).
TEST(SolidHarmonics, TheGeneratedSetMatchesTheTablesUpToAPositiveFactor)
{
    for (int l=0; l<=3; l++)
    {
        const auto tab=Math::SphericalLMultiplet(l), gen=Math::GenerateSolidHarmonics(l);
        ASSERT_EQ(gen.size(), tab.size());
        for (size_t m=0; m<tab.size(); m++)
        {
            ASSERT_EQ(gen[m].size(), tab[m].size()) << "l=" << l << " m-index " << m;
            const double scale=Coefficient(gen[m], tab[m][0].p)/tab[m][0].c;
            EXPECT_GT(scale, 0.0) << "l=" << l << " m-index " << m << ": sign flipped against the table";
            for (const auto& t : tab[m]) EXPECT_NEAR(Coefficient(gen[m], t.p), scale*t.c, 1e-12) << "l=" << l << " m-index " << m;
        }
    }
}

// From the same old test: the Laplacian of every generated polynomial is zero, term by term.
TEST(SolidHarmonics, TheGeneratedSetIsHarmonic)
{
    for (int l=0; l<=6; l++)
    {
        const auto gen=Math::GenerateSolidHarmonics(l);
        ASSERT_EQ(gen.size(), size_t(2*l+1));
        size_t terms=0;
        for (const auto& h : gen)
        {
            std::map<Monomial,double> laplacian;
            for (const auto& t : h)
                for (int ax=0; ax<3; ax++)
                    if (t.p[ax]>=2) {Monomial q=t.p; q[ax]-=2; laplacian[q]+=t.c*t.p[ax]*(t.p[ax]-1);}
            terms+=laplacian.size();
            for (const auto& [q,c] : laplacian) EXPECT_NEAR(c, 0.0, 1e-10) << "l=" << l << " at " << std::format("x{}y{}z{}", q.n, q.l, q.m);
        }
        EXPECT_EQ(terms>0, l>=2) << "l=" << l << ": there was something to cancel";
    }
}

TEST(SolidHarmonics, MultiplyR2MultipliesByR2AndMergesEqualMonomials)
{
    const rvec3_t r(0.4,-0.3,1.2);
    const auto d0=Math::YlmCartesian(2,0);
    for (int n=0; n<=3; n++)
        EXPECT_NEAR(Value(Math::MultiplyR2(d0,n), r), intpow(r*r,n)*Value(d0,r), 1e-13) << "n=" << n;
    EXPECT_EQ(Math::MultiplyR2({CartTerm{Monomial{0,0,0},1.0}}, 2).size(), 6u);   // x^4 y^4 z^4 x^2y^2 x^2z^2 y^2z^2
}

TEST(SolidHarmonics, AMonomialIsIndexedByAxis)
{
    Monomial p{1,2,3};
    EXPECT_EQ(p[0], 1); EXPECT_EQ(p[1], 2); EXPECT_EQ(p[2], 3);
    p[1]=7;
    EXPECT_EQ(p, (Monomial{1,7,3}));
}

TEST(SolidHarmonics, AnImpossibleIndexThrows)
{
    const rvec3_t z(0,0,1);
    EXPECT_THROW(Math::RealYlm(4,0,z), std::runtime_error);
    EXPECT_THROW(Math::RealYlm(2,3,z), std::runtime_error);
    EXPECT_THROW(Math::YlmCartesian(2,3), std::runtime_error);    // once read past the end of the table
    EXPECT_THROW(Math::YlmCartesian(2,-3), std::runtime_error);
    EXPECT_THROW(Math::GenerateSolidHarmonics(-1), std::invalid_argument);
    EXPECT_THROW(Math::SphericalLMultiplet(-1), std::invalid_argument);
    EXPECT_THROW(Math::MultiplyR2({}, -1), std::invalid_argument);
}
