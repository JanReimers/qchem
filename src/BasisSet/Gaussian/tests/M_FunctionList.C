// File: BasisSet/Gaussian/tests/M_FunctionList.C  The neutral function list both families hand to an integral engine (IntegralEngineDesign.md, step 1).
// - The list alone gives the block's functions: evaluated from its numbers, it is the block's own value at every point.
// - Its groups are the runs an engine may share primitives over: one ExponentSet, one radial l, one monomial list, one transform.
// - A shifted list has the moved centres and shares everything else.
#include "gtest/gtest.h"
#include <cmath>
#include <memory>
#include <random>
#include <ranges>
#include <stdexcept>
#include <vector>
import qchem.StructureData;
import qchem.BasisSet.Gaussian.MnD_Engine;
import qchem.BasisSet.Gaussian.FunctionList;
import qchem.BasisSet.Gaussian.PG_Cart;
import qchem.BasisSet.Gaussian.Point.PG_Spherical;
import qchem.BasisSet.Gaussian.Point.BasisFiles;
import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94;
import qchem.Blaze;
import qchem.NanMax;
import qchem.Structure;
import qchem.Types;
using qchem::BasisSet::Gaussian::MakeMnD_Engine;
using namespace qchem;
using BasisSet::Gaussian::FunctionList;
using BasisSet::Gaussian::LMultiplet;
typedef BasisSet::Gaussian::PG_Cart     ::Orbital_IBS Cartesian;
typedef BasisSet::Gaussian::PG_Spherical::Orbital_IBS Spherical;

namespace
{
template <class IBS> std::unique_ptr<IBS> Water(const char* file)
{
    const Molecule w=StructureData::GetMolecule("H2O");
    BasisSet::Gaussian::Gaussian94Reader reader(BasisSet::Gaussian::BasisFile(file));
    return std::make_unique<IBS>(std::make_shared<BasisSet::BasisCache>(), MakeMnD_Engine(), &reader, &w);
}
//! dzvp: segmented.  MOLOPT: every contraction of an atom on one list.  A2_coul: one radial carries several l (as an SP contraction does).
const char* const theFiles[]={"dzvp.bsd", "dzvp_molopt_gth.bsd", "A2_coul.bsd"};

double Entry(const LMultiplet& m, size_t f, size_t c) {return m.IsIdentity() ? (f==c ? 1.0 : 0.0) : m.S[f*m.monomials.size()+c];}
rvec_t Values(const FunctionList& list, const rvec3_t& r)
{
    rvec_t v(list.size(), 0.0);
    for (size_t k=0;k<list.LMultiplets().size();k++)
    {
        const LMultiplet& m=list.LMultiplets()[k];
        const rvec3_t d=r-list.Centre(k);
        double radial=0.0;
        for (const auto& [a, c] : std::views::zip(list.Exponents(k), m.coefficients)) radial+=c*std::exp(-a*(d*d));
        for (size_t f=0;f<m.size();f++)
            for (size_t c=0;c<m.monomials.size();c++)
            {
                const auto& p=m.monomials[c];
                v[m.begin+f]+=list.Norms()[m.begin+f]*Entry(m,f,c)*std::pow(d.x,p.n)*std::pow(d.y,p.l)*std::pow(d.z,p.m)*radial;
            }
    }
    return v;
}
std::vector<rvec3_t> Points()
{
    std::mt19937 rng(5); std::uniform_real_distribution<double> u(-3.0,3.0);
    std::vector<rvec3_t> p;
    for (int i=0;i<40;i++) {const double x=u(rng), y=u(rng), z=u(rng); p.push_back({x,y,z});}
    return p;
}

template <class IBS> void TheListIsTheBlock(const char* file)
{
    SCOPED_TRACE(file);
    const auto b=Water<IBS>(file);
    const FunctionList& list=b->Functions();
    ASSERT_EQ(list.size(), b->GetNumFunctions());
    double worst=0.0;
    for (const rvec3_t& r : Points())
    {
        const rvec_t mine=Values(list,r), theirs=(*b)(r);
        for (const auto& [x, y] : std::views::zip(mine, theirs)) worst=NanMax(worst, std::fabs(x-y));
    }
    EXPECT_LE(worst, 1e-9);   // the Cartesian block screens a function to zero below 1e-10

    const auto& ms=list.LMultiplets();
    ASSERT_EQ(list.Sets().NumContractions(), ms.size());
    size_t next=0;
    for (const auto& [g0, g1] : list.Sets().LContractionGroups())
    {
        EXPECT_EQ(g0, next); next=g1;
        for (size_t k=g0;k<g1;k++)
        {
            EXPECT_EQ(list.Sets().SetOf(k), list.Sets().SetOf(g0));
            EXPECT_EQ(ms[k].radialL,   ms[g0].radialL);
            EXPECT_EQ(ms[k].monomials, ms[g0].monomials);
            EXPECT_EQ(ms[k].S,         ms[g0].S);
        }
    }
    EXPECT_EQ(next, ms.size());
}
FunctionList::Input OneP()
{
    rvec_t a(2), c(2), n(3);
    a[0]=1.5; a[1]=0.3; c[0]=0.4; c[1]=0.7; n[0]=n[1]=n[2]=1.0;
    return {rvec3_t(0.1,0.2,0.3), a, c, 1, {{1,0,0},{0,1,0},{0,0,1}}, {}, n};
}
}

TEST(FunctionList, TheNumbersGiveTheCartesianBlocksFunctions) {for (const char* f : theFiles) TheListIsTheBlock<Cartesian>(f);}
TEST(FunctionList, TheNumbersGiveTheSphericalBlocksFunctions) {for (const char* f : theFiles) TheListIsTheBlock<Spherical>(f);}

// A dense unit matrix would cost an engine time and could move bits, so a Cartesian transform is marked; a d harmonic is a sum and is not.
TEST(FunctionList, OnlyAnIdentityTransformIsMarkedSo)
{
    const auto c=Water<Cartesian>("dzvp.bsd"); const auto s=Water<Spherical>("dzvp.bsd");
    for (const auto& m : c->Functions().LMultiplets()) EXPECT_TRUE(m.IsIdentity()) << "at function " << m.begin;
    size_t nd=0;
    for (const auto& m : s->Functions().LMultiplets())
        if (m.MaxDegree()>=2) {nd++; EXPECT_FALSE(m.IsIdentity()) << "at function " << m.begin; EXPECT_EQ(m.S.size(), m.size()*m.monomials.size());}
    EXPECT_GT(nd, 0u) << "no d function: the case shows nothing";
    FunctionList::Input unit=OneP();
    unit.S={1,0,0, 0,1,0, 0,0,1};
    EXPECT_TRUE(FunctionList({unit}).LMultiplets()[0].IsIdentity());
    unit.S={0,1,0, 1,0,0, 0,0,1};
    EXPECT_FALSE(FunctionList({unit}).LMultiplets()[0].IsIdentity());
}

// Two contractions on one exponent list may share primitives only when they are the same functions of it.
TEST(FunctionList, AGroupHasOneTransformAndOneRadialL)
{
    FunctionList::Input p=OneP(), other=OneP(), high=OneP();
    other.S={0,1,0, 1,0,0, 0,0,1};
    high.radialL=2;
    const FunctionList list({p,p,other,high});
    EXPECT_EQ(list.Sets().NumSets(), 1u);
    const std::vector<std::pair<size_t,size_t>> expected={{0,2},{2,3},{3,4}};
    EXPECT_EQ(list.Sets().LContractionGroups(), expected);
}

TEST(FunctionList, AShiftedListMovesTheCentresAndSharesTheRest)
{
    const auto b=Water<Spherical>("dzvp_molopt_gth.bsd");
    const FunctionList& home=b->Functions();
    const rvec3_t R(1.25,-2.5,0.75);
    const FunctionList image=home.Shifted(R), back=image.Shifted(-1.0*R);
    EXPECT_TRUE (image.SameFunctions(home));
    EXPECT_FALSE(image.SameFunctions(FunctionList()));
    EXPECT_EQ(&image.Sets(), &home.Sets());
    EXPECT_EQ(&image.LMultiplets(), &home.LMultiplets());
    EXPECT_EQ(&image.Norms(), &home.Norms());
    for (size_t k=0;k<home.LMultiplets().size();k++)
    {
        const rvec3_t d=image.Centre(k)-home.Centre(k)-R, e=back.Centre(k)-home.Centre(k);
        EXPECT_LE(std::sqrt(d*d), 1e-14); EXPECT_LE(std::sqrt(e*e), 1e-14);
    }
    double worst=0.0;
    for (const rvec3_t& r : Points())
    {
        const rvec_t moved=Values(image, r+R), still=(*b)(r);
        for (const auto& [x, y] : std::views::zip(moved, still)) worst=NanMax(worst, std::fabs(x-y));
    }
    EXPECT_LE(worst, 1e-9);
}

TEST(FunctionList, AnInputWhoseSizesDisagreeThrows)
{
    EXPECT_NO_THROW(FunctionList({OneP()}));
    auto refused=[](auto change) {FunctionList::Input x=OneP(); change(x); EXPECT_THROW(FunctionList({x}), std::invalid_argument);};
    refused([](auto& x) {x.coefficients=rvec_t(1,1.0);});
    refused([](auto& x) {x.monomials.pop_back();});       // three functions of two monomials, and no transform
    refused([](auto& x) {x.S={1.0,0.0};});
    refused([](auto& x) {x.norms=rvec_t();});
    refused([](auto& x) {x.radialL=0;});                  // p functions on a radial that says l = 0
}
