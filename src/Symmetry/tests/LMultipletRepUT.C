// File: Symmetry/tests/LMultipletRepUT.C  What a list of functions of one l must be, the harmonics made of it, and its names.
#include "gtest/gtest.h"
import std.compat;
import qchem.Symmetry.Molecule.LMultipletRep;
import qchem.Types;
using namespace qchem;
using namespace qchem::Symmetry::Molecule;
using Math::Monomial;
using Math::HarmonicC2S;

namespace
{
std::vector<Monomial> AllOfDegree(int l)
{
    std::vector<Monomial> all;
    for (int c=0;c<=l;c++) for (int b=0;b+c<=l;b++) all.push_back({l-b-c,b,c});
    return all;
}
double Value(const std::vector<Math::CartTerm>& f, const rvec3_t& r)
{
    double s=0;
    for (const auto& [p,c] : f) s+=c*std::pow(r.x,p.n)*std::pow(r.y,p.l)*std::pow(r.z,p.m);
    return s;
}
//! The reason why a list is refused; empty when it is not.
template <class List> std::string Refusal(const List& functions)
{
    try
    {
        if constexpr (std::is_same_v<List,HarmonicC2S>) SphericalRepFactory(functions); else CartesianRepFactory(functions);
    }
    catch (const std::invalid_argument& e) {return e.what();}
    return "";
}
testing::AssertionResult Says(const std::string& text, const std::string& what)
{
    return text.contains(what) ? testing::AssertionSuccess() : testing::AssertionFailure() << "'"<<text<<"' does not say '"<<what<<"'";
}
}

TEST(LMultipletRep, AListOfMonomialsThatARotationLeavesIsRefusedByName)
{
    for (int l=0;l<=4;l++) EXPECT_EQ(Refusal(AllOfDegree(l)), "");
    EXPECT_TRUE(Says(Refusal(std::vector<Monomial>{{2,0,0},{0,2,0},{0,0,2},{1,1,0},{1,0,1}}), "lacks yz"));
    EXPECT_TRUE(Says(Refusal(std::vector<Monomial>{{0,0,1}}), "lacks x, y"));
    EXPECT_TRUE(Says(Refusal(std::vector<Monomial>{{1,0,0},{0,1,0},{0,0,2}}), "x and zz have different degrees"));
    EXPECT_TRUE(Says(Refusal(std::vector<Monomial>{{1,0,0},{0,1,0},{1,0,0}}), "x is there twice"));
    EXPECT_TRUE(Says(Refusal(std::vector<Monomial>{{2,-1,0}}), "negative"));
    EXPECT_TRUE(Says(Refusal(std::vector<Monomial>{}), "empty"));
}

TEST(LMultipletRep, AListThatIsNotTheHarmonicsIsRefusedByName)
{
    for (int l=0;l<=5;l++) EXPECT_EQ(Refusal(Math::SphericalLMultiplet(l)), "");
    const HarmonicC2S d=Math::SphericalLMultiplet(2);
    HarmonicC2S q=d;
    q.pop_back();                                      EXPECT_TRUE(Says(Refusal(q), "there are 5 harmonics of l=2, and the list has 4"));
    q=d; q[4]=q[0];                                    EXPECT_TRUE(Says(Refusal(q), "function 4 is a sum of the ones before it, or repeats one"));
    q=d; q[3]={{{1,1,0},1.0},{{0,1,1},-2.0}};          EXPECT_TRUE(Says(Refusal(q), "function 3 is a sum"));
    q=d; q[1]={{{0,0,1},1.0}};                         EXPECT_TRUE(Says(Refusal(q), "have different degrees"));
    q=d; q[2]={{{0,0,2},1.0}};                         EXPECT_TRUE(Says(Refusal(q), "they do not make z2")) << "z^2 alone holds x^2+y^2+z^2, which is no d function";
    q=d; q[2].clear();                                 EXPECT_TRUE(Says(Refusal(q), "function 2 has no terms"));
    EXPECT_TRUE(Says(Refusal(HarmonicC2S{}), "empty"));
    EXPECT_THROW(SphericalRepFactory(-1), std::invalid_argument);
}

//! The coefficients themselves, whatever the order of the list: a basis that normalises them must not see a rounding.
TEST(LMultipletRep, TheHarmonicsOfMonomialsHaveTheExactCoefficients)
{
    for (int l=0;l<=5;l++)
    {
        std::vector<Monomial> list=AllOfDegree(l);
        for (int order=0;order<2;order++, std::ranges::reverse(list))
        {
            const rmat_t      H=CartesianRepFactory(list)->Harmonics();
            const HarmonicC2S Y=Math::SphericalLMultiplet(l);
            ASSERT_EQ(H.rows(), list.size());
            ASSERT_EQ(H.columns(), Y.size());
            for (size_t a=0;a<list.size();a++) for (size_t m=0;m<Y.size();m++)
            {
                double c=0;
                for (const auto& t : Y[m]) if (t.p==list[a]) c=t.c;
                EXPECT_EQ(H(a,m), c) << "l=" << l;
            }
        }
    }
}

TEST(LMultipletRep, TheHarmonicsOfASphericalSetComeBackInTheirOwnOrder)
{
    const std::vector<rvec3_t> points={{0.3,-0.7,1.1},{-0.9,0.2,0.4},{1.3,0.8,-0.6}};
    for (int l=0;l<=4;l++)
    {
        const HarmonicC2S Y=Math::SphericalLMultiplet(l);
        const rmat_t same=SphericalRepFactory(l)->Harmonics();
        for (size_t a=0;a<Y.size();a++) for (size_t m=0;m<Y.size();m++) EXPECT_NEAR(same(a,m), a==m ? 1.0 : 0.0, 1e-14) << "l=" << l;

        HarmonicC2S other=Y;                                   // backwards, every second one with the other sign, each with a factor
        std::ranges::reverse(other);
        for (size_t a=0;a<other.size();a++) for (auto& t : other[a]) t.c*=(a%2 ? -1.0 : 1.0)*(0.5+double(a));
        const rmat_t H=SphericalRepFactory(other)->Harmonics();
        for (const rvec3_t& r : points) for (size_t m=0;m<Y.size();m++)
        {
            double made=0;
            for (size_t a=0;a<other.size();a++) made+=H(a,m)*Value(other[a],r);
            EXPECT_NEAR(made, Value(Y[m],r), 1e-12) << "l=" << l << " harmonic " << m;
        }
    }
}

TEST(LMultipletRep, NamesSayWhatTheFunctionsAre)
{
    using Names=std::vector<std::string>;
    EXPECT_EQ(CartesianRepFactory({{0,0,0}})->Names(), Names{"s"});
    EXPECT_EQ(CartesianRepFactory({{0,0,1},{1,0,0},{0,1,0}})->Names(), (Names{"z","x","y"}));
    EXPECT_EQ(CartesianRepFactory({{0,2,0},{2,0,0},{0,0,2},{1,1,0},{0,1,1},{1,0,1}})->Names(), (Names{"yy","xx","zz","xy","yz","xz"}));
    EXPECT_EQ(SphericalRepFactory(0)->Names(), Names{"s"});
    EXPECT_EQ(SphericalRepFactory(1)->Names(), (Names{"y","z","x"}));
    EXPECT_EQ(SphericalRepFactory(2)->Names(), (Names{"xy","yz","z2","xz","x2-y2"}));
    EXPECT_EQ(SphericalRepFactory(3)->Names(), (Names{"y(3x2-y2)","xyz","yz2","z3","xz2","z(x2-y2)","x(x2-3y2)"}));
    EXPECT_EQ(SphericalRepFactory(4)->Names(), (Names{"m_l=-4","m_l=-3","m_l=-2","m_l=-1","m_l=0","m_l=1","m_l=2","m_l=3","m_l=4"}));

    const HarmonicC2S d=Math::SphericalLMultiplet(2);
    HarmonicC2S q={d[4],d[2],d[0],d[3],d[1]};                  // another order, two signs, a factor
    for (auto& t : q[0]) t.c*=-1;
    for (auto& t : q[2]) t.c*=-1;
    for (auto& t : q[1]) t.c*=2;
    EXPECT_EQ(SphericalRepFactory(q)->Names(), (Names{"-(x2-y2)","z2","-xy","xz","yz"}));
    q[3].push_back({{0,1,1},2.0});                             // xz + 2 yz
    EXPECT_EQ(SphericalRepFactory(q)->Names()[3], "2 (yz) + 1 (xz)");
}
