// File: Symmetry/tests/AngularCouplingUT.C  The angular factors asked of two labels: whole and listed levels, and what is refused.
#include <gtest/gtest.h>
#include <cmath>
#include <vector>
import qchem.Symmetry.Atom.AngularCoupling;
import qchem.Symmetry.Atom.Spherical;
import qchem.Symmetry.Factory;
import qchem.Constants;
import qchem.FaceMissing;
import qchem.Blaze;

using namespace qchem;
using Symmetry::Atom::DirectCoupling;
using Symmetry::Atom::ExchangeCoupling;
using Symmetry::YFactory;
using Symmetry::ΩFactory;

namespace
{
ivec_t All(int l) {ivec_t m(2*l+1); for (int i=0;i<2*l+1;i++) m[i]=i-l; return m;}
rvec_t AllJ(int κ) {const double j=Symmetry::Atom::SphericalSpinor::j(κ); rvec_t m(size_t(2*j+1)); for (size_t i=0;i<m.size();i++) m[i]=i-j; return m;}
double Apart(const rvec11_t& a, const rvec11_t& b) {double d=0; for (size_t k=0;k<a.size();k++) d=std::max(d, std::fabs(a[k]-b[k])); return d/Fourπ2;}
}

//! By hand: the squares of the 3j symbols (l k l'; 0 0 0).
TEST(AngularCoupling, WholeLevelsAgainstTheKnownNumbers)
{
    const struct {int a, b, k; double want;} cases[]={{0,0,0,1}, {0,1,1,1.0/3}, {1,1,0,1.0/3}, {1,1,2,2.0/15}, {0,2,2,1.0/5}, {1,2,1,2.0/15}, {1,2,3,3.0/35}, {2,2,0,1.0/5}, {2,2,2,2.0/35}, {2,2,4,2.0/35}};
    for (const auto& c : cases) EXPECT_NEAR(ExchangeCoupling(*YFactory(c.a), *YFactory(c.b))[c.k]/Fourπ2, c.want, 1e-14) << c.a << c.b << c.k;
    for (int a=0;a<=4;a++) for (int b=0;b<=4;b++)
    {
        const rvec11_t J=DirectCoupling(*YFactory(a), *YFactory(b));
        EXPECT_EQ(J[0], Fourπ2);
        for (size_t k=1;k<J.size();k++) EXPECT_EQ(J[k], 0.0);
    }
    // With spin-orbit coupling 2 (j k j'; 1/2 0 -1/2)^2: p 1/2 is as round as s, and p 3/2 is not.
    const auto s=ΩFactory(-1), p12=ΩFactory(1), p32=ΩFactory(-2);
    EXPECT_NEAR(ExchangeCoupling(*p12, *p12)[0]/Fourπ2, 1.0, 1e-14);
    EXPECT_NEAR(ExchangeCoupling(*p12, *p12)[2]/Fourπ2, 0.0, 1e-14);
    EXPECT_NEAR(ExchangeCoupling(*p32, *p32)[0]/Fourπ2, 0.5, 1e-14);
    EXPECT_NEAR(ExchangeCoupling(*p32, *p32)[2]/Fourπ2, 0.1, 1e-14);
    EXPECT_NEAR(ExchangeCoupling(*s, *p12)[1]/Fourπ2, 1.0/3, 1e-14);
    EXPECT_NEAR(ExchangeCoupling(*s, *p32)[1]/Fourπ2, 1.0/3, 1e-14);
}

//! A level whose every m_l is listed is the whole level, and the mean over the lists of one state each is the same again.
TEST(AngularCoupling, TheListedStatesAverageToTheWholeLevel)
{
    for (int a=0;a<=4;a++) for (int b=0;b<=4;b++)
    {
        const auto wholeA=YFactory(a), wholeB=YFactory(b);
        EXPECT_EQ(Apart(DirectCoupling  (*YFactory(a, All(a)), *YFactory(b, All(b))), DirectCoupling  (*wholeA, *wholeB)), 0.0);
        EXPECT_EQ(Apart(ExchangeCoupling(*YFactory(a, All(a)), *YFactory(b, All(b))), ExchangeCoupling(*wholeA, *wholeB)), 0.0);
        rvec11_t J(0.0), K(0.0);
        for (const int ma : All(a)) for (const int mb : All(b))
        {
            J+=DirectCoupling  (*YFactory(a, ivec_t{ma}), *YFactory(b, ivec_t{mb}));
            K+=ExchangeCoupling(*YFactory(a, ivec_t{ma}), *YFactory(b, ivec_t{mb}));
        }
        const double n=(2*a+1)*(2*b+1);
        EXPECT_LT(Apart(rvec11_t(J/n), DirectCoupling  (*wholeA, *wholeB)), 1e-13) << a << b;
        EXPECT_LT(Apart(rvec11_t(K/n), ExchangeCoupling(*wholeA, *wholeB)), 1e-13) << a << b;
        EXPECT_EQ(Apart(DirectCoupling(*wholeA, *YFactory(b, ivec_t{0})), DirectCoupling(*wholeA, *wholeB)), 0.0) << "a whole level sees a sphere";
    }
    for (const int κa : {-1,1,-2,2,-3}) for (const int κb : {-1,1,-2,2,-3})
    {
        EXPECT_LT(Apart(DirectCoupling(*ΩFactory(κa, AllJ(κa)), *ΩFactory(κb, AllJ(κb))), DirectCoupling(*ΩFactory(κa), *ΩFactory(κb))), 1e-13);
        rvec11_t J(0.0);
        for (const double ma : AllJ(κa)) for (const double mb : AllJ(κb)) J+=DirectCoupling(*ΩFactory(κa, rvec_t{ma}), *ΩFactory(κb, rvec_t{mb}));
        J/=double(AllJ(κa).size()*AllJ(κb).size());
        EXPECT_LT(Apart(J, DirectCoupling(*ΩFactory(κa), *ΩFactory(κb))), 1e-13) << κa << κb;
    }
}

//! Part of a level: p_x and p_y as m = 1, -1 against p_z, and a level with itself in both orders.
TEST(AngularCoupling, PartOfALevel)
{
    const auto pi=YFactory(1, ivec_t{-1,1}), sigma=YFactory(1, ivec_t{0});
    const rvec11_t J=DirectCoupling(*pi, *sigma), K=ExchangeCoupling(*pi, *sigma);
    EXPECT_NEAR(J[0]/Fourπ2,  1.0,    1e-14);
    EXPECT_NEAR(J[2]/Fourπ2, -2.0/25, 1e-14);   // the quadrupoles of a ring, -1/5, and of a dumbbell, 2/5
    EXPECT_NEAR(K[0]/Fourπ2,  0.0,    1e-14);
    EXPECT_NEAR(K[2]/Fourπ2,  3.0/25, 1e-14);
    EXPECT_EQ(Apart(J, DirectCoupling  (*sigma, *pi)), 0.0);
    EXPECT_LT(Apart(K, ExchangeCoupling(*sigma, *pi)), 1e-15);
    const auto plus=YFactory(1, ivec_t{1}), minus=YFactory(1, ivec_t{-1});
    EXPECT_NEAR(ExchangeCoupling(*plus, *plus )[2]/Fourπ2, 1.0/25, 1e-14) << "the sign of m counts";
    EXPECT_NEAR(ExchangeCoupling(*plus, *minus)[2]/Fourπ2, 6.0/25, 1e-14);
    EXPECT_NEAR(ExchangeCoupling(*plus, *plus )[0]/Fourπ2, 1.0,    1e-14);
    EXPECT_NEAR(ExchangeCoupling(*plus, *minus)[0]/Fourπ2, 0.0,    1e-14);
    EXPECT_LT(Apart(ExchangeCoupling(*ΩFactory(-1, AllJ(-1)), *ΩFactory(-1, AllJ(-1))), ExchangeCoupling(*ΩFactory(-1), *ΩFactory(-1))), 1e-14) << "s levels";
}

TEST(AngularCoupling, WhatHasNoFactorsIsRefused)
{
    const auto p=YFactory(1), p12=ΩFactory(1);
    EXPECT_THROW((void)DirectCoupling  (*p, *p12), FaceMissing) << "one label with spin-orbit coupling and one without";
    EXPECT_THROW((void)DirectCoupling  (*p12, *p), FaceMissing);
    EXPECT_THROW((void)ExchangeCoupling(*p, *p12), FaceMissing);
    EXPECT_THROW((void)ExchangeCoupling(*p12, *p), FaceMissing);
    EXPECT_THROW((void)DirectCoupling  (*p, *Symmetry::UnitFactory()), FaceMissing);
    const auto h=YFactory(5);
    EXPECT_THROW(Symmetry::Atom::RequireCoupling(*h), std::out_of_range);
    EXPECT_THROW((void)DirectCoupling  (*p, *h), std::out_of_range);
    EXPECT_THROW((void)ExchangeCoupling(*h, *p), std::out_of_range);
    EXPECT_NO_THROW(Symmetry::Atom::RequireCoupling(*YFactory(4)));
}
