// File: Math/tests/Projections.C  qchem::Projections' MaxAbs norm: the largest |c|, and a NaN element gives NaN in every realization
// (D-NAN-SWALLOW-PROD).  qcMath review finding 3: its three hand-written NaN-safe maxes became qchem::NanMax.
#include "gtest/gtest.h"
import qchem.Projections;
import qchem.Blaze;
import qchem.FPTrap;   // a NaN input is the subject of the second test, so the trap stands aside there
import std;

using namespace qchem;

TEST(Projections, MaxAbsIsTheLargestMagnitudeInEachRealization)
{
    EXPECT_EQ(Projections(rvec_t{0.5,-2.0,1.0}).MaxAbs(), 2.0);
    ΔG_Map g; g[ivec3_t(0,0,0)]=dcmplx(3.0,4.0); g[ivec3_t(1,0,0)]=dcmplx(-1.0,0.0);
    EXPECT_EQ(Projections(g).MaxAbs(), 5.0);
    EXPECT_EQ(MaxAbs(g), 5.0);
    EXPECT_EQ(Projections().MaxAbs(), 0.0) << "the empty record";
}

TEST(Projections, MaxAbsKeepsANaNElement)
{
    const FPTrapSuspended nanIsTheSubject("a NaN element is this test's input");
    const double nan=std::numeric_limits<double>::quiet_NaN();
    EXPECT_TRUE(std::isnan(Projections(rvec_t{1.0,nan,0.5}).MaxAbs()));
    ΔG_Map g; g[ivec3_t(0,0,0)]=dcmplx(1.0,0.0); g[ivec3_t(0,1,0)]=dcmplx(nan,0.0);
    EXPECT_TRUE(std::isnan(Projections(g).MaxAbs()));
}

namespace
{
const ivec3_t k0(0,0,0), k1(1,0,0), k2(0,-1,2);
ΔG_Map Map(std::initializer_list<std::pair<const ivec3_t,dcmplx>> l) {return ΔG_Map(l);}
LevelFields Levels(std::vector<rvec_t> rho, std::vector<rvec_t> rung) {LevelFields l; l.rho=std::move(rho); l.rung=std::move(rung); return l;}
Projections operator+(Projections a, const Projections& b) {return a+=b;}
Projections operator-(Projections a, const Projections& b) {return a-=b;}
Projections operator*(double s, Projections a) {return a*=s;}
}

// The arithmetic, in each form, with powers of two so that every result is exact.
TEST(Projections, SumsDifferencesAndMultiplesOfVectors)
{
    const Projections a(rvec_t{1.0,-2.0,4.0}), b(rvec_t{0.5,8.0,-1.0});
    EXPECT_EQ((a+b).Vector(), (rvec_t{1.5,6.0,3.0}));
    EXPECT_EQ((a-b).Vector(), (rvec_t{0.5,-10.0,5.0}));
    EXPECT_EQ((-2.0*a).Vector(), (rvec_t{-2.0,4.0,-8.0}));
}

TEST(Projections, SumsDifferencesAndMultiplesOfFourierCoefficients)
{
    const ΔG_Map a=Map({{k0,{1,2}},{k1,{4,0}}}), b=Map({{k1,{0,8}},{k2,{-1,1}}});   // a key in one only counts as zero in the other
    const ΔG_Map sum=Map({{k0,{1,2}},{k1,{4,8}},{k2,{-1,1}}}), diff=Map({{k0,{1,2}},{k1,{4,-8}},{k2,{1,-1}}}), twice=Map({{k0,{2,4}},{k1,{8,0}}});
    EXPECT_EQ((Projections(a)+Projections(b)).GMap(), sum);
    EXPECT_EQ((Projections(a)-Projections(b)).GMap(), diff);
    EXPECT_EQ((2.0*Projections(a)).GMap(), twice);
    EXPECT_EQ(LinearCombination(std::vector<ΔG_Map>{a,b}, rvec_t{1.0,-1.0}), diff);
}

TEST(Projections, SumsDifferencesAndMultiplesOfLevelsActOnBothLists)
{
    const Projections a(Levels({{1.0,2.0},{4.0}}, {{8.0}})), b(Levels({{0.5,-2.0},{1.0}}, {{-16.0}}));
    auto is=[](const Projections& p, const std::vector<rvec_t>& rho, const std::vector<rvec_t>& rung)
    {return p.Levels().rho==rho && p.Levels().rung==rung;};
    EXPECT_TRUE(is(a+b, {{1.5,0.0},{5.0}}, {{-8.0}}));
    EXPECT_TRUE(is(a-b, {{0.5,4.0},{3.0}}, {{24.0}}));
    EXPECT_TRUE(is(2.0*a, {{2.0,4.0},{8.0}}, {{16.0}}));
    EXPECT_EQ(a.MaxAbs(), 8.0) << "the largest value is in the second list";
    EXPECT_EQ(b.MaxAbs(), 16.0);
}

TEST(Projections, TheEmptyRecordIsZero)
{
    const Projections a(rvec_t{1.0,-2.0});
    EXPECT_EQ((a+Projections()).Vector(), a.Vector());
    EXPECT_EQ((Projections()+a).Vector(), a.Vector());
    EXPECT_EQ((Projections()-a).Vector(), (rvec_t{-1.0,2.0}));
}

TEST(Projections, WhatCannotBeAddedOrReadThrows)
{
    const Projections v(rvec_t{1.0,2.0}), g(Map({{k0,{1,0}}})), l(Levels({{1.0,2.0}},{}));
    EXPECT_THROW(v+g, std::logic_error);
    EXPECT_THROW(g+l, std::logic_error);
    EXPECT_THROW(v+Projections(rvec_t{1.0}),         std::logic_error);
    EXPECT_THROW(v+Projections(rvec_t{1.0,2.0,3.0}), std::logic_error);
    EXPECT_THROW(l+Projections(Levels({{1.0}},{})),          std::logic_error);
    EXPECT_THROW(l+Projections(Levels({{1.0,2.0,3.0}},{})),  std::logic_error);
    EXPECT_THROW(l+Projections(Levels({{1.0,2.0},{1.0}},{})), std::logic_error);
    EXPECT_THROW((void)v.GMap(), std::logic_error);
    EXPECT_THROW((void)g.Vector(), std::logic_error);
    EXPECT_THROW((void)l.Levels().Ball(), std::logic_error) << "nothing says how to finish these levels";
}

TEST(Projections, WaveVectorsThatDifferInAnyOneComponentAreDifferentKeys)
{
    ΔG_Map g;
    for (const ivec3_t k : {ivec3_t(0,0,0),ivec3_t(1,0,0),ivec3_t(0,1,0),ivec3_t(0,0,1)}) g[k]+=1.0;
    EXPECT_EQ(g.size(), 4u);
}
