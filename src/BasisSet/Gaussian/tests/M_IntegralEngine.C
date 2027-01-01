// File: BasisSet/Gaussian/tests/M_IntegralEngine.C  The integral engine faces, on both engines (IntegralEngineDesign.md, steps 2 to 4).
// - libcint's integrals are ours, element by element, for every group it has and to the highest l both reach; so are its derivatives.
// - A block's matrices are those of the handles it was given, for either kind of functions.
// - Any mix of Cartesian and spherical lists gives the same integrals: transforming a Cartesian result by hand is the reference.
// - Centres come from the list, so a shifted copy is integrated where it sits.
// - A group of integrals a basis set was not given is refused by name, and one basis set may take its groups from several engines.
#include "gtest/gtest.h"
#include <array>
#include <cmath>
#include <map>
#include <memory>
#include <numeric>
#include <random>
#include <ranges>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>
import qchem.StructureData;
import qchem.BasisSet.Gaussian.MnD_Engine;
import qchem.BasisSet.Gaussian.LibCint_Engine;
import qchem.BasisSet.Gaussian.PG_Cart;
import qchem.BasisSet.Gaussian.Point.PG_Spherical;
import qchem.BasisSet.Gaussian.Point.BasisFiles;
import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94;
import qchem.BasisSet.Orbital_1E_IBS;
import qchem.BasisSet.BareCoulombSource;
import qchem.BasisSet.Gaussian.Internal.UniqueQuartets;
import qchem.BasisSet.Internal.ERI4;
import qchem.BasisSet.Internal.Orbital_ERI4_IBS;
import qchem.BasisSet.PairWeights;
import qchem.BasisSet.Orbital_DFT_IBS;
import qchem.BasisSet.Internal.ThreeCentreSource;   // BlockTables
import qchem.Blaze;
import qchem.Math.SolidHarmonics;
import qchem.NanMax;
import qchem.Parallel;
import qchem.Structure;
import qchem.Types;
using namespace qchem;
using namespace qchem::BasisSet::Gaussian;

namespace
{

struct Contraction { rvec3_t R; rvec_t a, c; int l; };
//! s, p, d, f on three centres off any axis; the two p on the first share their exponents, so they are one group.
std::vector<Contraction> Orbitals()
{
    return {{{0.1,-0.2,0.3}, {1.9,0.6}, {0.5,0.8}, 0}, {{0.1,-0.2,0.3}, {1.3,0.4}, {0.3,0.9}, 1}, {{0.1,-0.2,0.3}, {1.3,0.4}, {0.7,-0.2}, 1},
            {{1.1, 0.7,-0.9}, {0.8}, {1.0}, 2}, {{-0.6,1.4,0.5}, {0.9}, {1.0}, 3}};
}
std::vector<Contraction> Fit() {return {{{0.1,-0.2,0.3}, {2.1}, {1.0}, 0}, {{1.1,0.7,-0.9}, {1.2,0.5}, {0.4,0.6}, 2}, {{-0.6,1.4,0.5}, {0.7}, {1.0}, 3}};}

std::vector<Math::Monomial> Monomials(int l)
{
    std::vector<Math::Monomial> m;
    for (int z=0;z<=l;z++) for (int y=0;y<=l-z;y++) m.push_back({l-y-z,y,z});
    return m;
}
FunctionList Cartesian(const std::vector<Contraction>& cs)
{
    std::vector<FunctionList::Input> in;
    for (const auto& c : cs) {const auto m=Monomials(c.l); in.push_back({c.R, c.a, c.c, c.l, m, {}, rvec_t(m.size(),1.0)});}
    return FunctionList(in);
}
//! The harmonics of the same contractions, and \a T with chi_harmonic = Σ T chi_monomial.
FunctionList Harmonic(const std::vector<Contraction>& cs, rmat_t& T)
{
    std::vector<FunctionList::Input> in;
    T=rmat_t(0,0);
    size_t nh=0, nm=0;
    for (const auto& c : cs) {nh+=size_t(2*c.l+1); nm+=Monomials(c.l).size();}
    T=rmat_t(nh,nm,0.0);
    size_t h0=0, m0=0;
    for (const auto& c : cs)
    {
        const auto m=Monomials(c.l);
        const auto harmonics=Math::SphericalLMultiplet(c.l);
        std::vector<double> S(harmonics.size()*m.size(), 0.0);
        rvec_t norms(harmonics.size());
        for (size_t h=0;h<harmonics.size();h++)
        {
            norms[h]=0.5+0.1*double(h);   // not 1, and not equal: a norm on the wrong function shows
            for (const auto& t : harmonics[h]) for (size_t k=0;k<m.size();k++) if (m[k]==t.p) S[h*m.size()+k]+=t.c;
            for (size_t k=0;k<m.size();k++) T(h0+h,m0+k)=norms[h]*S[h*m.size()+k];
        }
        in.push_back({c.R, c.a, c.c, c.l, m, S, norms});
        h0+=harmonics.size(); m0+=m.size();
    }
    return FunctionList(in);
}
double Worst(const rmat_t& A, const rmat_t& B)
{
    EXPECT_EQ(A.rows(), B.rows()); EXPECT_EQ(A.columns(), B.columns());
    double worst=0.0;
    for (size_t i=0;i<A.rows();i++) for (size_t j=0;j<A.columns();j++) worst=NanMax(worst, std::fabs(A(i,j)-B(i,j)));
    return worst;
}
double Largest(const rmat_t& A) {return Worst(A, rmat_t(A.rows(),A.columns(),0.0));}

using ThreeC=PairProjection<double> (ThreeCentreIntegrals::*)(const FunctionList&, const PairTable&, const FunctionList&) const;
constexpr ThreeC theThreeCs[]={&ThreeCentreIntegrals::Overlap3C, &ThreeCentreIntegrals::Coulomb3C};

//! The tests both engines pass, each with its own integrals as the reference.
class EitherEngine : public ::testing::TestWithParam<const char*>
{
protected:
    const IntegralHandles handles = GetParam()==std::string("libcint") ? MakeLibCint_Engine() : MakeMnD_Engine();
    const OneElectronIntegrals& one  =*handles.oneElectron;
    const TwoCentreIntegrals&   two  =*handles.twoCentre;
    const ThreeCentreIntegrals& three=*handles.threeCentre;
    const FourCentreIntegrals&  four =*handles.fourCentre;
    const PseudopotentialIntegrals& pseudo=*handles.pseudopotential;
};
INSTANTIATE_TEST_SUITE_P(IntegralEngine, EitherEngine, ::testing::Values("mnd","libcint"), [](const auto& p) {return std::string(p.param);});
}

TEST_P(EitherEngine, OneElectronMatricesOfHarmonicsAreTheTransformedCartesianOnes)
{
    rmat_t T;
    const FunctionList c=Cartesian(Orbitals()), h=Harmonic(Orbitals(),T);
    const Molecule w=StructureData::GetMolecule("H2O");
    auto check=[&](const rsmat_t& C, const rsmat_t& H, const char* what)
    {
        const rmat_t want=T*rmat_t(C)*blazem::trans(T);
        EXPECT_LE(Worst(rmat_t(H), want), 1e-13*Largest(want)) << what;
    };
    check(one.Overlap(c,MakePairTable()),    one.Overlap(h,MakePairTable()),    "overlap");
    check(one.Kinetic(c,MakePairTable()),    one.Kinetic(h,MakePairTable()),    "kinetic");
    check(one.Nuclear(c,MakePairTable(),&w), one.Nuclear(h,MakePairTable(),&w), "nuclear");
}

TEST_P(EitherEngine, EveryMixOfCartesianAndHarmonicListsAgrees)
{
    rmat_t T, U;
    const FunctionList c=Cartesian(Orbitals()), h=Harmonic(Orbitals(),T), fc=Cartesian(Fit()), fh=Harmonic(Fit(),U);
    const rmat_t M=two.Coulomb2C(fc, c);
    const double m=1e-13*Largest(M);
    EXPECT_LE(Worst(two.Coulomb2C(fh, c), U*M),                 m*10);
    EXPECT_LE(Worst(two.Coulomb2C(fc, h), M*blazem::trans(T)),   m*10);
    EXPECT_LE(Worst(two.Coulomb2C(fh, h), U*M*blazem::trans(T)), m*10);
    EXPECT_LE(Worst(rmat_t(two.Coulomb2C(fh)), U*rmat_t(two.Coulomb2C(fc))*blazem::trans(U)), m*10);
    EXPECT_LE(Worst(rmat_t(two.Coulomb2C(fc)), two.Coulomb2C(fc,fc)), m);

    for (const ThreeC integral : theThreeCs)
    {
        const auto cc=(three.*integral)(c,MakePairTable(),fc), hc=(three.*integral)(h,MakePairTable(),fc), ch=(three.*integral)(c,MakePairTable(),fh), hh=(three.*integral)(h,MakePairTable(),fh);
        ASSERT_EQ(cc.dense.size(), fc.size()); ASSERT_EQ(hc.dense.size(), fc.size());
        ASSERT_EQ(ch.dense.size(), fh.size()); ASSERT_EQ(hh.dense.size(), fh.size());
        double big=0.0;
        for (const auto& t : cc.dense) big=NanMax(big, Largest(rmat_t(t)));
        for (size_t k=0;k<fc.size();k++) EXPECT_LE(Worst(rmat_t(hc.dense[k]), T*rmat_t(cc.dense[k])*blazem::trans(T)), 1e-12*big) << "fit function " << k;
        for (size_t k=0;k<fh.size();k++)
        {
            rmat_t sum(c.size(),c.size(),0.0);
            for (size_t x=0;x<fc.size();x++) sum+=U(k,x)*rmat_t(cc.dense[x]);
            EXPECT_LE(Worst(rmat_t(ch.dense[k]), sum), 1e-12*big) << "fit function " << k;
            EXPECT_LE(Worst(rmat_t(hh.dense[k]), T*sum*blazem::trans(T)), 1e-12*big) << "fit function " << k;
        }
    }
}

// An SP contraction is one Cartesian entry with monomials of two degrees.  The transforming kernels take one degree at a time.
TEST_P(EitherEngine, AnSPContractionBesideHarmonicsIsItsTwoParts)
{
    const rvec3_t R(0.2,0.1,-0.4);
    const rvec_t a{1.4,0.3}, k{0.6,0.5};
    const FunctionList sp ({{R, a, k, 1, {{0,0,0},{1,0,0},{0,1,0},{0,0,1}}, {}, rvec_t(4,1.0)}});
    const FunctionList two({{R, a, k, 1, {{0,0,0}}, {}, rvec_t(1,1.0)}, {R, a, k, 1, {{1,0,0},{0,1,0},{0,0,1}}, {}, rvec_t(3,1.0)}});
    rmat_t U;
    const FunctionList fit=Harmonic(Fit(),U);
    for (const ThreeC integral : theThreeCs)
    {
        const auto x=(three.*integral)(sp,MakePairTable(),fit), y=(three.*integral)(two,MakePairTable(),fit);
        for (size_t f=0;f<fit.size();f++) EXPECT_LE(Worst(rmat_t(x.dense[f]), rmat_t(y.dense[f])), 1e-13) << "fit function " << f;
    }
}

TEST_P(EitherEngine, AShiftedListIsIntegratedWhereItSits)
{
    const rvec3_t R(0.9,-1.7,2.3);
    auto moved=[&R](std::vector<Contraction> cs) {for (auto& c : cs) c.R=c.R+R; return cs;};
    rmat_t U, V;
    const FunctionList c=Cartesian(Orbitals()), f=Harmonic(Fit(),U), g=Harmonic(moved(Fit()),V);
    const rmat_t unmoved=two.Coulomb2C(c,f), want=two.Coulomb2C(c,g);
    EXPECT_LE(Worst(two.Coulomb2C(c,f.Shifted(R)), want), 1e-12*Largest(want));
    EXPECT_GT(Worst(unmoved, want), 0.1*Largest(want)) << "the shift changes nothing: the case shows nothing";
    const auto x=three.Coulomb3C(c.Shifted(R),MakePairTable(),f), y=three.Coulomb3C(Cartesian(moved(Orbitals())),MakePairTable(),f);
    for (size_t k=0;k<f.size();k++) EXPECT_LE(Worst(rmat_t(x.dense[k]), rmat_t(y.dense[k])), 1e-12) << "fit function " << k;
}

TEST_P(EitherEngine, ThreeCentreTablesHaveTheSameBitsAtAnyThreadCount)
{
    rmat_t T, U;
    const FunctionList h=Harmonic(Orbitals(),T), f=Harmonic(Fit(),U);
    for (const ThreeC integral : theThreeCs)
    {
        const auto serial=(three.*integral)(h,MakePairTable(),f);
        const ScopedWorkerThreads workers(4);
        const auto threaded=(three.*integral)(h,MakePairTable(),f);
        for (size_t k=0;k<f.size();k++) EXPECT_EQ(Worst(rmat_t(serial.dense[k]), rmat_t(threaded.dense[k])), 0.0) << "fit function " << k;
    }
}

TEST_P(EitherEngine, ABlocksMatricesAreItsEngines)
{
    const Molecule w=StructureData::GetMolecule("H2O");
    auto check=[&](const BasisSet::Orbital_1E_IBS<double>& block)
    {
        const auto& f=dynamic_cast<const GaussianBlock&>(block);
        EXPECT_EQ(Worst(rmat_t(block.MakeOverlap()),    rmat_t(one.Overlap(f.Functions(),MakePairTable()))),    0.0);
        EXPECT_EQ(Worst(rmat_t(block.MakeKinetic()),    rmat_t(one.Kinetic(f.Functions(),MakePairTable()))),    0.0);
        EXPECT_EQ(Worst(rmat_t(block.MakeNuclear(&w)),  rmat_t(one.Nuclear(f.Functions(),MakePairTable(),&w))), 0.0);
        const auto& hf=dynamic_cast<const BasisSet::Orbital_ERI4_IBS<double>&>(block);
        const auto  q=four.Quartets(f.Functions(),MakePairTable());
        EXPECT_EQ(fnorm(hf.Direct(hf),   q->Direct()),   0.0);
        EXPECT_EQ(fnorm(hf.Exchange(hf), q->Exchange()), 0.0);
    };
    Gaussian94Reader a(BasisFile("dzvp.bsd")), b(BasisFile("dzvp.bsd"));
    check(PG_Cart     ::Orbital_IBS(std::make_shared<BasisSet::BasisCache>(), handles, &a, &w));
    check(PG_Spherical::Orbital_IBS(std::make_shared<BasisSet::BasisCache>(), handles, &b, &w));
}

// Every integral of the reference comes from the per-element kernel over ONE Cartesian list, transformed by hand; the tables come from the group blocks.
TEST_P(EitherEngine, FourCentreTablesOfAnyMixAreTheTransformedElements)
{
    const std::vector<Contraction> orbitals=Orbitals(), A(orbitals.begin(), orbitals.begin()+4), B=[&]{auto b=Fit(); b.pop_back(); return b;}();
    std::vector<Contraction> both=A;
    both.insert(both.end(), B.begin(), B.end());
    rmat_t TA, TB;
    const FunctionList cA=Cartesian(A), cB=Cartesian(B), hA=Harmonic(A,TA), hB=Harmonic(B,TB);
    std::vector<size_t> all(cA.size()+cB.size());
    std::iota(all.begin(), all.end(), size_t(0));
    const auto elements=four.Coulomb4C(Cartesian(both), MakePairTable(), all);
    auto unit=[](size_t n) {rmat_t I(n,n,0.0); for (size_t i=0;i<n;i++) I(i,i)=1.0; return I;};

    struct Mix {const FunctionList &a, &b; rmat_t Ta, Tb;};
    for (const Mix& x : {Mix{cA,cB,unit(cA.size()),unit(cB.size())}, Mix{hA,cB,TA,unit(cB.size())}, Mix{cA,hB,unit(cA.size()),TB}, Mix{hA,hB,TA,TB}})
    {
        const size_t na=x.a.size(), nb=x.b.size();
        rmat_t T(all.size(), na+nb, 0.0);
        for (size_t i=0;i<na;i++) for (size_t k=0;k<cA.size();k++) T(k,i)=x.Ta(i,k);
        for (size_t i=0;i<nb;i++) for (size_t k=0;k<cB.size();k++) T(cA.size()+k,na+i)=x.Tb(i,k);
        const auto want=elements.Transform(T);
        double big=0.0;
        for (double v : want.Data()) big=NanMax(big, std::fabs(v));

        const ERI4 J=four.Direct(x.a, x.b, MakePairTable()), K=four.Exchange(x.a, x.b, MakePairTable());
        double worstJ=0.0, worstK=0.0, worstQ=0.0, worstC=0.0;
        for (size_t i=0;i<na;i++) for (size_t j=i;j<na;j++) for (size_t k=0;k<nb;k++) for (size_t l=k;l<nb;l++)
        {
            worstJ=NanMax(worstJ, std::fabs(J(i,j)(k,l)-want(i,j,na+k,na+l)));
            worstK=NanMax(worstK, std::fabs(K(i,j)(k,l)-0.5*(want(i,na+k,j,na+l)+want(i,na+l,j,na+k))));
        }
        EXPECT_LE(worstJ, 1e-13*big);
        EXPECT_LE(worstK, 1e-13*big);

        const auto Q=four.Quartets(x.a, MakePairTable());
        const std::vector<size_t> columns{na-1, 0, 4};
        const auto C=four.Coulomb4C(x.a, MakePairTable(), columns);
        for (size_t i=0;i<na;i++) for (size_t j=0;j<na;j++) for (size_t k=0;k<na;k++) for (size_t l=0;l<na;l++)
            worstQ=NanMax(worstQ, std::fabs((*Q)(i,j,k,l)-want(i,j,k,l)));
        for (size_t i=0;i<3;i++) for (size_t j=0;j<3;j++) for (size_t k=0;k<3;k++) for (size_t l=0;l<3;l++)
            worstC=NanMax(worstC, std::fabs(C(i,j,k,l)-want(columns[i],columns[j],columns[k],columns[l])));
        EXPECT_LE(worstQ, 1e-13*big);
        EXPECT_LE(worstC, 1e-13*big);
        EXPECT_LE(fnorm(Q->Direct(),   four.Direct (x.a, x.a, MakePairTable())), 1e-12*big);
        EXPECT_LE(fnorm(Q->Exchange(), four.Exchange(x.a, x.a, MakePairTable())), 1e-12*big);
    }
}

TEST_P(EitherEngine, FourCentreTablesHaveTheSameBitsAtAnyThreadCount)
{
    rmat_t T, U;
    const FunctionList a=Harmonic(Orbitals(),T), b=Harmonic(Fit(),U);
    auto tables=[&] {return std::array{four.Direct(a,b,MakePairTable()), four.Exchange(a,b,MakePairTable()), four.Quartets(a,MakePairTable())->Direct()};};
    const auto serial=tables();
    const ScopedWorkerThreads workers(4);
    const auto threaded=tables();
    for (size_t k=0;k<serial.size();k++) EXPECT_EQ(fnorm(serial[k], threaded[k]), 0.0) << "table " << k;
}

TEST_P(EitherEngine, AFieldsGaussiansAreIntegratedWithoutANorm)
{
    rmat_t T;
    const FunctionList c=Cartesian(Orbitals()), h=Harmonic(Orbitals(),T);
    const rvec3_t R(0.3,0.4,-0.1), S(-0.8,0.2,0.6);
    // The same functions as a fit of norm 1: what the 3-centre and 2-centre faces say of them is the reference.
    const FunctionList s ({{R, {0.7}, {1.0}, 0, {{0,0,0}}, {}, rvec_t(1,1.0)}, {S, {1.3}, {1.0}, 0, {{0,0,0}}, {}, rvec_t(1,1.0)}});
    const FunctionList xy({{R, {0.7}, {1.0}, 2, {{1,1,0}}, {}, rvec_t(1,1.0)}, {S, {1.3}, {1.0}, 2, {{1,1,0}}, {}, rvec_t(1,1.0)}});
    const std::vector<CentredCharge>      charges{{R,0.7,2.0}, {S,1.3,-0.5}};
    const std::vector<Math::CartGaussian> field{{R,0.7,{{{1,1,0},2.0}}}, {S,1.3,{{{1,1,0},-0.5}}}};
    for (const FunctionList* a : {&c, &h})
    {
        const auto q=three.Coulomb3C(*a,MakePairTable(),s), v=three.Overlap3C(*a,MakePairTable(),xy);
        const rmat_t wantQ=2.0*rmat_t(q.dense[0])-0.5*rmat_t(q.dense[1]), wantV=2.0*rmat_t(v.dense[0])-0.5*rmat_t(v.dense[1]);
        EXPECT_LE(Worst(rmat_t(pseudo.GaussianCharges(*a,charges)), wantQ), 1e-13*Largest(wantQ));
        EXPECT_LE(Worst(rmat_t(pseudo.GaussianField  (*a,field)),   wantV), 1e-13*Largest(wantV));
    }
    const rmat_t B=pseudo.OverlapWith(c,field), want=T*B;
    ASSERT_EQ(B.columns(), field.size());
    EXPECT_GT(Largest(B), 0.0);
    EXPECT_LE(Worst(pseudo.OverlapWith(h,field), want), 1e-13*Largest(want));
}

TEST(IntegralEngine, PointChargesOutliveTheListAndAreTheNuclearMatrix)
{
    const Molecule w=StructureData::GetMolecule("H2O");
    rvec3vec_t at(w.GetNumAtoms());
    rvec_t     z(w.GetNumAtoms());
    for (size_t A=0;A<at.size();A++) {at[A]=w.Sites()[A].R; z[A]=-double(w.Sites()[A].Z);}
    const auto made=[&at]
    {
        const MnD_Engine e;
        return e.PointCoulomb(Cartesian(Orbitals()), MakePairTable(), at);
    }();
    const rmat_t want(MnD_Engine().Nuclear(Cartesian(Orbitals()), MakePairTable(), &w));
    EXPECT_LE(Worst(rmat_t(made.applyRawAdjoint(z)), want), 1e-13*Largest(want));
}

TEST(IntegralEngine, WhatOurEngineCannotDoWithHarmonicsItSays)
{
    const MnD_Engine e;
    rmat_t T;
    const Molecule w=StructureData::GetMolecule("H2O");
    const FunctionList c=Cartesian(Orbitals()), h=Harmonic(Orbitals(),T);
    EXPECT_TRUE (e.CanDifferentiate(c)); EXPECT_TRUE (e.CanPointCoulomb(c));
    EXPECT_FALSE(e.CanDifferentiate(h)); EXPECT_FALSE(e.CanPointCoulomb(h));
    const rsmat_t D(h.size());
    EXPECT_THROW(e.OverlapPullback(h, BasisSet::DensePairWeights<double>(D), &w), std::invalid_argument);
    EXPECT_THROW(e.DirectPullback(h, h, D, D, &w),            std::invalid_argument);
    EXPECT_THROW(e.PointCoulomb(h, MakePairTable(), rvec3vec_t()), std::invalid_argument);
}

// Two engines that do one group each, with our own numbers.
struct OneElectronOnly : public virtual OneElectronIntegrals
{
    virtual std::string Name() const override {return "one-electron only";}
    virtual size_t MaxPrimitives() const override {return 3;}
    virtual rsmat_t Overlap(const FunctionList& a, const PairTable& p) const override {return MnD_Engine().Overlap(a,p);}
    virtual rsmat_t Kinetic(const FunctionList& a, const PairTable& p) const override {return MnD_Engine().Kinetic(a,p);}
    virtual rsmat_t Nuclear(const FunctionList& a, const PairTable& p, const Structure* s) const override {return MnD_Engine().Nuclear(a,p,s);}
};
struct ThreeCentreOnly : public virtual ThreeCentreIntegrals
{
    virtual std::string Name() const override {return "three-centre only";}
    virtual size_t MaxPrimitives() const override {return 5;}
    virtual PairProjection<double> Overlap3C(const FunctionList& a, const PairTable& p, const FunctionList& f) const override {return MnD_Engine().Overlap3C(a,p,f);}
    virtual PairProjection<double> Coulomb3C(const FunctionList& a, const PairTable& p, const FunctionList& f) const override
    {
        ++calls;
        return MnD_Engine().Coulomb3C(a,p,f);
    }
    virtual int MaxL() const override {return 3;}
    mutable int calls=0;
};

TEST(IntegralEngine, AMissingGroupIsRefusedByName)
{
    const IntegralHandles h=HandlesOf(std::make_shared<const OneElectronOnly>());
    EXPECT_EQ(h.Engines(), (std::map<IntegralGroup,std::string>{{IntegralGroup::OneElectron,"one-electron only"}}));
    EXPECT_THROW(h.MaxCoulombFitL(), std::logic_error);
    const Molecule w=StructureData::GetMolecule("H2O");
    Gaussian94Reader r(BasisFile("dzvp.bsd"));
    PG_Cart::BasisSet set(h, &r, &w);
    try
    {
        const std::unique_ptr<BasisSet::rFIT_CD_ABS> fit(set.CreateCDFitBasisSet(&w, {.fitFile="A1_coul"}));
        dynamic_cast<const BasisSet::FIT_CD_NonOrtho&>(*fit).Repulsion();
        ADD_FAILURE() << "a Coulomb fit on an engine that has no Coulomb integrals";
    }
    catch (const std::logic_error& m)
    {
        EXPECT_NE(std::string(m.what()).find("no two-centre Coulomb integrals"), std::string::npos) << m.what();
    }
}

TEST(IntegralEngine, ABasisSetMayTakeItsGroupsFromSeveralEngines)
{
    const auto three=std::make_shared<const ThreeCentreOnly>();
    const IntegralHandles one=MakeMnD_Engine();
    IntegralHandles mixed=one;
    mixed.threeCentre=three;
    EXPECT_EQ(mixed.Engines().at(IntegralGroup::ThreeCentre), "three-centre only");
    EXPECT_EQ(mixed.Engines().at(IntegralGroup::TwoCentre),   one.Engines().at(IntegralGroup::TwoCentre));
    EXPECT_EQ(mixed.MaxCoulombFitL(), 3) << "the lower limit of the two that a fit function meets";

    const Molecule w=StructureData::GetMolecule("H2O");
    auto check=[&]<class Set>(std::type_identity<Set>)
    {
        auto table=[&w](const IntegralHandles& h)
        {
            Gaussian94Reader r(BasisFile("dzvp.bsd"));
            const Set set(h, &r, &w);
            const std::unique_ptr<BasisSet::rFIT_CD_ABS> fit(set.CreateCDFitBasisSet(&w, {.fitFile="A1_coul"}));
            std::vector<rmat_t> t;
            for (auto b : set.template Iterate<BasisSet::BlockTables<double>>())
                for (const auto& m : b->ShareRepulsion3C(*fit)->dense) t.push_back(rmat_t(m));
            return t;
        };
        const int before=three->calls;
        const auto want=table(one), have=table(mixed);
        EXPECT_GT(three->calls, before) << "the table came from another engine than the stated one";
        ASSERT_EQ(have.size(), want.size());
        for (size_t k=0;k<want.size();k++) EXPECT_EQ(Worst(have[k], want[k]), 0.0) << "fit function " << k;
    };
    check(std::type_identity<PG_Cart     ::BasisSet>());
    check(std::type_identity<PG_Spherical::BasisSet>());
}

// Engine against engine.  Nothing is transformed here: an order, a sign or a norm that is not the list's shows as it is.
namespace
{
const rvec3_t theA(0.1,-0.2,0.3), theB(0.7,1.1,-0.9), theC(-0.6,0.4,0.5);
//! Every l up to \a top on each centre, one exponent each.
std::vector<Contraction> Through(int top, double a, std::initializer_list<rvec3_t> centres)
{
    std::vector<Contraction> cs;
    for (const rvec3_t& R : centres) for (int l=0;l<=top;l++) cs.push_back({R, {a+0.05*l}, {1.0}, l});
    return cs;
}
using ListOf=FunctionList (*)(const std::vector<Contraction>&);
FunctionList HarmonicList(const std::vector<Contraction>& cs) {rmat_t T; return Harmonic(cs,T);}
//! Harmonics in another order and with a sign: still libcint's functions, at other places.
FunctionList ReorderedList(const std::vector<Contraction>& cs)
{
    const FunctionList h=HarmonicList(cs);
    std::vector<FunctionList::Input> in;
    for (const auto& [c, m] : std::views::zip(cs, h.LMultiplets()))
    {
        const size_t nm=m.monomials.size(), n=m.size();
        std::vector<double> S(n*nm);
        auto old=[&](size_t i, size_t k) {return m.S.empty() ? (i==k ? 1.0 : 0.0) : m.S[i*nm+k];};   // empty = the identity (an s function)
        for (size_t i=0;i<n;i++) for (size_t k=0;k<nm;k++) S[i*nm+k]=(i%2 ? -1.0 : 1.0)*old(n-1-i,k);
        in.push_back({c.R, c.a, c.c, c.l, m.monomials, S, rvec_t(n,1.0)});
    }
    return FunctionList(in);
}
//! Combinations that are no harmonics (here with the r² parts): libcint has them only through its Cartesian integrals.
FunctionList CombinedList(const std::vector<Contraction>& cs)
{
    std::vector<FunctionList::Input> in;
    std::mt19937 rng(5);
    std::uniform_real_distribution<double> u(-1.0,1.0);
    for (const auto& c : cs)
    {
        const auto m=Monomials(c.l);
        std::vector<double> S(3*m.size());
        for (double& x : S) x=u(rng);
        in.push_back({c.R, c.a, c.c, c.l, m, S, {1.0,0.3,2.0}});
    }
    return FunctionList(in);
}
struct NamedList {const char* name; ListOf make;};
constexpr NamedList theLists[]={{"Cartesian",Cartesian}, {"harmonics",HarmonicList}, {"harmonics reordered",ReorderedList}, {"combinations",CombinedList}};

void ExpectSame(const rmat_t& libcint, const rmat_t& ours, const std::string& what)
{
    EXPECT_GT(Largest(ours), 1e-3) << what << ": nothing to compare";
    EXPECT_LE(Worst(libcint, ours), 1e-12*Largest(ours)) << what;
}
void ExpectSame(const PairProjection<double>& libcint, const PairProjection<double>& ours, const std::string& what)
{
    ASSERT_EQ(libcint.dense.size(), ours.dense.size()) << what;
    double worst=0.0, big=0.0;
    for (const auto& [x, y] : std::views::zip(libcint.dense, ours.dense)) {worst=NanMax(worst, Worst(rmat_t(x),rmat_t(y))); big=NanMax(big, Largest(rmat_t(y)));}
    EXPECT_GT(big, 1e-3) << what << ": nothing to compare";
    EXPECT_LE(worst, 1e-12*big) << what;
}
void ExpectSame(const ERI4& libcint, const ERI4& ours, size_t na, size_t nb, const std::string& what)
{
    double worst=0.0, big=0.0;
    for (size_t i=0;i<na;i++) for (size_t j=i;j<na;j++) for (size_t k=0;k<nb;k++) for (size_t l=k;l<nb;l++)
    {
        worst=NanMax(worst, std::fabs(libcint(i,j)(k,l)-ours(i,j)(k,l)));
        big  =NanMax(big,   std::fabs(ours(i,j)(k,l)));
    }
    EXPECT_GT(big, 1e-3) << what << ": nothing to compare";
    EXPECT_LE(worst, 1e-12*big) << what;
}
//! Every group of integrals over the orbitals \a a and the fit \a f.
void ExpectSameIntegrals(const FunctionList& a, const FunctionList& f, const std::string& what)
{
    const Molecule w=StructureData::GetMolecule("H2O");
    const IntegralHandles x=MakeLibCint_Engine(), y=MakeMnD_Engine();
    const PairTable p=MakePairTable();
    ExpectSame(rmat_t(x.oneElectron->Overlap(a,p)),    rmat_t(y.oneElectron->Overlap(a,p)),    what+": overlap");
    ExpectSame(rmat_t(x.oneElectron->Kinetic(a,p)),    rmat_t(y.oneElectron->Kinetic(a,p)),    what+": kinetic");
    ExpectSame(rmat_t(x.oneElectron->Nuclear(a,p,&w)), rmat_t(y.oneElectron->Nuclear(a,p,&w)), what+": nuclear");
    ExpectSame(rmat_t(x.twoCentre->Coulomb2C(f)),      rmat_t(y.twoCentre->Coulomb2C(f)),      what+": (f|f)");
    ExpectSame(x.twoCentre->Coulomb2C(f,a),            y.twoCentre->Coulomb2C(f,a),            what+": (f|a)");
    ExpectSame(x.threeCentre->Overlap3C(a,p,f),        y.threeCentre->Overlap3C(a,p,f),        what+": <aaf>");
    ExpectSame(x.threeCentre->Coulomb3C(a,p,f),        y.threeCentre->Coulomb3C(a,p,f),        what+": (aa|f)");
    ExpectSame(x.fourCentre->Direct  (a,f,p),          y.fourCentre->Direct  (a,f,p), a.size(), f.size(), what+": (aa|ff)");
    ExpectSame(x.fourCentre->Exchange(a,f,p),          y.fourCentre->Exchange(a,f,p), a.size(), f.size(), what+": (af|af)");
    const auto qx=x.fourCentre->Quartets(a,p), qy=y.fourCentre->Quartets(a,p);
    ExpectSame(qx->Direct(),   qy->Direct(),   a.size(), a.size(), what+": (aa|aa), direct");
    ExpectSame(qx->Exchange(), qy->Exchange(), a.size(), a.size(), what+": (aa|aa), exchange");
}
} //anonymous namespace

TEST(IntegralEngine, LibcintsIntegralsAreOursForEveryKindOfFunction)
{
    for (const auto& orbitals : theLists) for (const auto& fit : theLists)
        ExpectSameIntegrals(orbitals.make(Orbitals()), fit.make(Fit()), std::string(orbitals.name)+" beside "+fit.name);
}

// The functions of a real basis: DZVP's own norms, contractions and order (a spherical p is y, z, x).
TEST(IntegralEngine, LibcintsIntegralsAreOursOverABasisSetsBlocks)
{
    const Molecule w=StructureData::GetMolecule("H2O");
    Gaussian94Reader a(BasisFile("dzvp.bsd")), b(BasisFile("dzvp.bsd"));
    const PG_Cart     ::Orbital_IBS cartesian(std::make_shared<BasisSet::BasisCache>(), MakeMnD_Engine(), &a, &w);
    const PG_Spherical::Orbital_IBS spherical(std::make_shared<BasisSet::BasisCache>(), MakeMnD_Engine(), &b, &w);
    ExpectSameIntegrals(cartesian.Functions(), cartesian.Functions(), "DZVP Cartesian");
    ExpectSameIntegrals(spherical.Functions(), spherical.Functions(), "DZVP spherical");
    ExpectSameIntegrals(spherical.Functions(), cartesian.Functions(), "DZVP spherical, a Cartesian fit");
}

// The highest l both engines reach: 6 with one or two functions, a fit function of 6 beside two of 4, and 4 in a four-centre integral.
TEST(IntegralEngine, LibcintsIntegralsAreOursToTheHighestL)
{
    const Molecule w=StructureData::GetMolecule("H2O");
    const IntegralHandles x=MakeLibCint_Engine(), y=MakeMnD_Engine();
    const PairTable p=MakePairTable();
    ASSERT_EQ(x.MaxCoulombFitL(), 6); ASSERT_EQ(y.MaxCoulombFitL(), 6);
    for (const auto& [name, make] : theLists)
    {
        const std::string what(name);
        const FunctionList o=make(Through(6,0.9,{theA,theB})), f=make({{theC,{0.8},{1.0},6}}), a=make({{theA,{0.7},{1.0},4},{theB,{0.9},{1.0},4}}), b=make({{theB,{0.9},{1.0},4}}), c=make({{theC,{0.8},{1.0},4}});
        ExpectSame(rmat_t(x.oneElectron->Overlap(o,p)),    rmat_t(y.oneElectron->Overlap(o,p)),    what+": overlap, l 6");
        ExpectSame(rmat_t(x.twoCentre->Coulomb2C(o)),      rmat_t(y.twoCentre->Coulomb2C(o)),      what+": (f|f), l 6");
        ExpectSame(x.threeCentre->Overlap3C(a,p,f),        y.threeCentre->Overlap3C(a,p,f),        what+": <aaf>, l 4 4 6");
        ExpectSame(x.threeCentre->Coulomb3C(a,p,f),        y.threeCentre->Coulomb3C(a,p,f),        what+": (aa|f), l 4 4 6");
        ExpectSame(rmat_t(x.oneElectron->Kinetic(o,p)),    rmat_t(y.oneElectron->Kinetic(o,p)),    what+": kinetic, l 6");
        ExpectSame(rmat_t(x.oneElectron->Nuclear(o,p,&w)), rmat_t(y.oneElectron->Nuclear(o,p,&w)), what+": nuclear, l 6");
        ExpectSame(x.fourCentre->Direct  (b,c,p),          y.fourCentre->Direct  (b,c,p), b.size(), c.size(), what+": (bb|cc), l 4");
        ExpectSame(x.fourCentre->Exchange(b,c,p),          y.fourCentre->Exchange(b,c,p), b.size(), c.size(), what+": (bc|bc), l 4");
    }
}

// More contractions of one l on one exponent list than libcint takes at once (64), an SP contraction, and a list shifted from where its groups were made.
TEST(IntegralEngine, LibcintsIntegralsAreOursForLongGroupsSPContractionsAndShiftedLists)
{
    std::mt19937 rng(9);
    std::uniform_real_distribution<double> u(-1.0,1.0);
    std::vector<Contraction> many;
    for (int k=0;k<70;k++) many.push_back({theA, {2.0,0.8,0.3}, {u(rng),u(rng),u(rng)}, 1});
    many.push_back({theB, {0.7}, {1.0}, 2});
    const IntegralHandles x=MakeLibCint_Engine(), y=MakeMnD_Engine();
    const PairTable p=MakePairTable();
    const FunctionList longGroup=HarmonicList(many), fit=HarmonicList(Fit());
    ExpectSame(rmat_t(x.oneElectron->Overlap(longGroup,p)), rmat_t(y.oneElectron->Overlap(longGroup,p)), "70 contractions: overlap");
    ExpectSame(x.threeCentre->Coulomb3C(longGroup,p,fit),   y.threeCentre->Coulomb3C(longGroup,p,fit),   "70 contractions: (aa|f)");
    ExpectSame(x.fourCentre->Direct(fit,longGroup,p),       y.fourCentre->Direct(fit,longGroup,p), fit.size(), longGroup.size(), "70 contractions: (ff|aa)");

    const std::vector<Math::Monomial> spMonomials{{0,0,0},{1,0,0},{0,1,0},{0,0,1}};
    const FunctionList sp({{theA, {1.4,0.3}, {0.6,0.5}, 1, spMonomials, {}, {1.0,2.0,0.5,1.5}}, {theA, {1.4,0.3}, {0.2,-0.5}, 1, spMonomials, {}, rvec_t(4,1.0)},
                           {theB, {0.9}, {1.0}, 1, spMonomials, {}, rvec_t(4,1.0)}});
    ExpectSameIntegrals(sp, fit, "SP contractions");
    ExpectSameIntegrals(fit, sp, "SP contractions as the fit");
    ExpectSameIntegrals(HarmonicList(Orbitals()).Shifted({0.9,-0.7,0.3}), Cartesian(Fit()).Shifted({-0.2,0.5,0.1}), "shifted lists");
}

// What a pseudopotential hands over: r² to r⁶ times a Gaussian, harmonics times r², several of them on one centre and exponent, polynomials of mixed degree,
// and more charges on one centre than libcint takes primitives.
TEST(IntegralEngine, LibcintsPseudopotentialIntegralsAreOurs)
{
    using Math::CartGaussian;
    const IntegralHandles x=MakeLibCint_Engine(), y=MakeMnD_Engine();
    std::mt19937 rng(3);
    std::uniform_real_distribution<double> u(-1.0,1.0);
    std::vector<CartGaussian>  field;
    std::vector<CentredCharge> charges;
    for (const rvec3_t& R : {theA,theC}) for (int n=0;n<4;n++) field.push_back({R, 1.1, Math::MultiplyR2({{{0,0,0},u(rng)}}, n)});
    std::vector<CartGaussian> projectors;
    for (const rvec3_t& R : {theB,theC}) for (int l=0;l<=3;l++) for (int n=0;n<2;n++) for (int m=-l;m<=l;m++)
        projectors.push_back({R, 0.8+0.1*l, Math::MultiplyR2(Math::YlmCartesian(l,m), n)});
    const CartGaussian mixedDegrees{theB, 0.7, {{{0,0,0},0.4}, {{1,0,0},-0.3}, {{2,0,1},0.9}, {{1,0,0},0.5}}};
    field.push_back(mixedDegrees);
    projectors.push_back(mixedDegrees);
    for (int k=0;k<70;k++) charges.push_back({theA, 0.3+0.05*k, u(rng)});
    charges.push_back({theC, 2.0, -1.5});

    auto check=[&](const FunctionList& a, const std::string& what)
    {
        ExpectSame(rmat_t(x.pseudopotential->GaussianField  (a,field)),   rmat_t(y.pseudopotential->GaussianField  (a,field)),   what+": field");
        ExpectSame(rmat_t(x.pseudopotential->GaussianCharges(a,charges)), rmat_t(y.pseudopotential->GaussianCharges(a,charges)), what+": charges");
        ExpectSame(x.pseudopotential->OverlapWith(a,projectors), y.pseudopotential->OverlapWith(a,projectors), what+": projectors");
    };
    for (const auto& [name, make] : theLists)
    {
        check(make(Orbitals()), name);
        check(make(Orbitals()).Shifted({0.9,-0.7,0.3}), std::string(name)+", shifted");
        check(make(Through(4,0.9,{theA,theB})), std::string(name)+", l to 4");
    }
    const FunctionList a=Cartesian(Orbitals());
    EXPECT_EQ(Largest(rmat_t(x.pseudopotential->GaussianField(a,{}))),   0.0) << "no Gaussian, no field";
    EXPECT_EQ(Largest(rmat_t(x.pseudopotential->GaussianCharges(a,{}))), 0.0);
    const ScopedWorkerThreads four(4);
    const rmat_t threaded=x.pseudopotential->OverlapWith(a,projectors);
    const ScopedWorkerThreads single(1);
    EXPECT_EQ(Worst(threaded, x.pseudopotential->OverlapWith(a,projectors)), 0.0) << "the same bits at any thread count";
}

// The derivatives.  Ours are of Cartesian lists only, so for every other list the reference is ours over the monomials, the weights carried over:
// with chi = T phi, a weight D of the chi is T^t D T of the phi.
namespace
{
Molecule ThreeAtoms() {Molecule m; m.Insert(Site{.Z=8,.R=theA}); m.Insert(Site{.Z=3,.R=theB}); m.Insert(Site{.Z=1,.R=theC}); return m;}
//! Two p that share their exponents, and a d; the fit has an f.  Each has a function on every centre.
std::vector<Contraction> OrbitalsOnAtoms() {return {{theA, {1.9,0.6}, {0.5,0.8}, 0}, {theA, {1.3,0.4}, {0.3,0.9}, 1}, {theA, {1.3,0.4}, {0.7,-0.2}, 1}, {theB, {0.8}, {1.0}, 2}, {theC, {0.9}, {1.0}, 1}};}
std::vector<Contraction> FitOnAtoms()      {return {{theA, {2.1}, {1.0}, 0}, {theB, {1.2,0.5}, {0.4,0.6}, 2}, {theC, {0.7}, {1.0}, 3}};}

//! The Cartesian list of norm 1 under \a a's functions, and \a T with chi_a = Σ T chi_monomial.
FunctionList MonomialsUnder(const FunctionList& a, rmat_t& T)
{
    std::vector<FunctionList::Input> in;
    size_t nm=0;
    for (const auto& [c, m] : std::views::enumerate(a.LMultiplets()))
    {
        in.push_back({a.Centre(size_t(c)), a.Exponents(size_t(c)), m.coefficients, m.radialL, m.monomials, {}, rvec_t(m.monomials.size(),1.0)});
        nm+=m.monomials.size();
    }
    T=rmat_t(a.size(), nm, 0.0);
    size_t k0=0;
    for (const auto& m : a.LMultiplets())
    {
        const size_t n=m.monomials.size();
        for (size_t i=0;i<m.size();i++) for (size_t k=0;k<n;k++) T(m.begin+i,k0+k)=a.Norms()[m.begin+i]*(m.IsIdentity() ? (i==k ? 1.0 : 0.0) : m.S[i*n+k]);
        k0+=n;
    }
    return FunctionList(in);
}
rsmat_t RandomSymmetric(size_t n, unsigned seed)
{
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> u(-1.0,1.0);
    rsmat_t D(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)=u(rng);
    return D;
}
rsmat_t Carried(const rmat_t& T, const rsmat_t& D)
{
    const rmat_t M=blazem::trans(T)*rmat_t(D)*T;
    rsmat_t C(M.rows());
    for (size_t i=0;i<M.rows();i++) for (size_t j=i;j<M.rows();j++) C(i,j)=0.5*(M(i,j)+M(j,i));
    return C;
}
struct NamedForce {std::string name; rvec3vec_t F;};
//! What a list's derivatives are weighted with: its orbitals' density and another, its fit's density and coefficients, and the weights of its overlaps with projectors.
struct Weights {rsmat_t orbital, second, fit; rvec_t c; rmat_t projector;};
struct Field {std::vector<Math::CartGaussian> gaussians; std::vector<CentredCharge> charges; std::vector<size_t> gaussianOn, chargeOn;};
Field FieldOnAtoms()
{
    Field f;
    std::mt19937 rng(3);
    std::uniform_real_distribution<double> u(-1.0,1.0);
    for (const auto& [at, R] : std::views::enumerate(std::array{theA,theB,theC}))
    {
        for (int l=0;l<=2;l++) for (int m=-l;m<=l;m++) {f.gaussians.push_back({R, 0.8+0.1*l, Math::MultiplyR2(Math::YlmCartesian(l,m), 1)}); f.gaussianOn.push_back(size_t(at));}
        f.gaussians.push_back({R, 0.7, {{{0,0,0},0.4}, {{1,0,0},-0.3}, {{2,0,1},0.9}, {{1,0,0},0.5}}}); f.gaussianOn.push_back(size_t(at));
        for (int k=0;k<40;k++) {f.charges.push_back({R, 0.3+0.05*k, u(rng)}); f.chargeOn.push_back(size_t(at));}
    }
    return f;
}
Weights RandomWeights(size_t na, size_t nf, size_t numProjectors)
{
    std::mt19937 rng(8);
    std::uniform_real_distribution<double> u(-1.0,1.0);
    Weights w{RandomSymmetric(na,1), RandomSymmetric(na,4), RandomSymmetric(nf,2), rvec_t(nf), rmat_t(na,numProjectors)};
    for (size_t k=0;k<nf;k++) w.c[k]=u(rng);
    for (size_t i=0;i<na;i++) for (size_t k=0;k<numProjectors;k++) w.projector(i,k)=u(rng);
    return w;
}
//! Every derivative over the orbitals \a a and the fit \a f.
std::vector<NamedForce> Derivatives(const IntegralHandles& h, const FunctionList& a, const FunctionList& f, const Weights& w, const Field& v, const Structure& sites)
{
    const BasisSet::DensePairWeights<double> D(w.orbital);
    return {{"overlap",   h.oneElectronGradients->OverlapPullback(a,D,&sites)},
            {"kinetic",   h.oneElectronGradients->KineticPullback(a,D,&sites)},
            {"nuclear",   h.oneElectronGradients->NuclearPullback(a,D,&sites)},
            {"(f|f)",     h.twoCentreGradients->Coulomb2CPullback(f,w.fit,&sites)},
            {"(aa|f)",    h.threeCentreGradients->Coulomb3CPullback(a,f,rmat_t(w.orbital),w.c,&sites)},
            {"(aa|ff)",   h.fourCentreGradients->DirectPullback  (a,f,w.orbital,w.fit,&sites)},
            {"(af|af)",   h.fourCentreGradients->ExchangePullback(a,f,w.orbital,w.fit,&sites)},
            {"(aa|aa), direct",   h.fourCentreGradients->DirectPullback  (a,a,w.orbital,w.second,&sites)},
            {"(aa|aa), exchange", h.fourCentreGradients->ExchangePullback(a,a,w.orbital,w.second,&sites)},
            {"(aa|aa), one density, direct",   h.fourCentreGradients->DirectPullback  (a,a,w.orbital,w.orbital,&sites)},
            {"(aa|aa), one density, exchange", h.fourCentreGradients->ExchangePullback(a,a,w.orbital,w.orbital,&sites)},
            {"field",      h.pseudopotentialGradients->GaussianFieldPullback  (a,v.gaussians,v.gaussianOn,rmat_t(w.orbital),&sites)},
            {"charges",    h.pseudopotentialGradients->GaussianChargesPullback(a,v.charges,  v.chargeOn,  rmat_t(w.orbital),&sites)},
            {"projectors", h.pseudopotentialGradients->OverlapWithPullback    (a,v.gaussians,v.gaussianOn,w.projector,&sites)}};
}
void ExpectSame(const std::vector<NamedForce>& libcint, const std::vector<NamedForce>& ours, const std::string& what)
{
    for (const auto& [x, y] : std::views::zip(libcint, ours))
    {
        double worst=0.0, big=0.0;
        ASSERT_EQ(x.F.size(), y.F.size()) << what << ": " << x.name;
        for (size_t A=0;A<y.F.size();A++) {worst=NanMax(worst, norm(x.F[A]-y.F[A])); big=NanMax(big, norm(y.F[A]));}
        EXPECT_GT(big, 1e-2) << what << ": " << x.name << ": nothing to compare";
        EXPECT_LE(worst, 1e-11*big) << what << ": " << x.name;
    }
}
void ExpectSameDerivatives(const FunctionList& a, const FunctionList& f, const Structure& sites, const Field& v, const std::string& what)
{
    rmat_t T, U;
    const FunctionList ca=MonomialsUnder(a,T), cf=MonomialsUnder(f,U);
    const Weights      w=RandomWeights(a.size(), f.size(), v.gaussians.size());
    const Weights      carried{Carried(T,w.orbital), Carried(T,w.second), Carried(U,w.fit), rvec_t(blazem::trans(U)*w.c), rmat_t(blazem::trans(T)*w.projector)};
    ExpectSame(Derivatives(MakeLibCint_Engine(),a,f,w,v,sites), Derivatives(MakeMnD_Engine(),ca,cf,carried,v,sites), what);
}
} //anonymous namespace

TEST(IntegralEngine, LibcintsDerivativesAreOursForEveryKindOfFunction)
{
    for (size_t k=0;k<std::size(theLists);k++)
    {
        const NamedList &orbitals=theLists[k], &fit=theLists[(k+1)%std::size(theLists)];
        ExpectSameDerivatives(orbitals.make(OrbitalsOnAtoms()), fit.make(FitOnAtoms()), ThreeAtoms(), FieldOnAtoms(), std::string(orbitals.name)+" beside "+fit.name);
    }
}

// The functions of a real basis, and beside them a fit's.
TEST(IntegralEngine, LibcintsDerivativesAreOursOverABasisSetsBlocks)
{
    Molecule w=ThreeAtoms();
    Gaussian94Reader a(BasisFile("dzvp.bsd")), b(BasisFile("dzvp.bsd"));
    const PG_Cart     ::Orbital_IBS cartesian(std::make_shared<BasisSet::BasisCache>(), MakeMnD_Engine(), &a, &w);
    const PG_Spherical::Orbital_IBS spherical(std::make_shared<BasisSet::BasisCache>(), MakeMnD_Engine(), &b, &w);
    ExpectSameDerivatives(cartesian.Functions(), HarmonicList(FitOnAtoms()), w, FieldOnAtoms(), "DZVP Cartesian");
    ExpectSameDerivatives(spherical.Functions(), Cartesian   (FitOnAtoms()), w, FieldOnAtoms(), "DZVP spherical");
}

// A fit function of l 6 beside two of 2, and l 4 in every other place.
TEST(IntegralEngine, LibcintsDerivativesAreOursToHighL)
{
    for (const NamedList& list : {theLists[0],theLists[1]}) 
        ExpectSameDerivatives(list.make({{theA,{0.9},{1.0},2}, {theB,{0.7},{1.0},2}}), list.make({{theB,{1.1},{1.0},0}, {theC,{0.8},{1.0},6}}), ThreeAtoms(), FieldOnAtoms(), std::string(list.name)+", l 2 2 6");
    ExpectSameDerivatives(HarmonicList({{theA,{0.9},{1.0},4}, {theB,{0.7},{1.0},1}}), HarmonicList({{theB,{1.1},{1.0},0}, {theC,{0.8},{1.0},4}}), ThreeAtoms(), FieldOnAtoms(), "l 4");
}

TEST(IntegralEngine, LibcintsDerivativesHaveTheSameBitsAtAnyThreadCount)
{
    const Molecule     sites=ThreeAtoms();
    const Field        v=FieldOnAtoms();
    const FunctionList a=HarmonicList(OrbitalsOnAtoms()), f=HarmonicList(FitOnAtoms());
    const Weights      w=RandomWeights(a.size(), f.size(), v.gaussians.size());
    auto derivatives=[&](int threads) {const ScopedWorkerThreads workers(threads); return Derivatives(MakeLibCint_Engine(),a,f,w,v,sites);};
    for (const auto& [x, y] : std::views::zip(derivatives(1), derivatives(4)))
        for (size_t A=0;A<x.F.size();A++) EXPECT_EQ(norm(x.F[A]-y.F[A]), 0.0) << x.name << ", atom " << A;
}

TEST(IntegralEngine, LibcintsDerivativesRefuseWhatDoesNotFit)
{
    const LibCint_Engine e;
    const Molecule       sites=ThreeAtoms();
    const Field          v=FieldOnAtoms();
    const FunctionList   a=Cartesian(OrbitalsOnAtoms()), stray=Cartesian({{{5.0,5.0,5.0},{1.0},{1.0},0}});
    const size_t         n=a.size();
    const rsmat_t        D(n), tooLarge(n+1);
    using W=BasisSet::DensePairWeights<double>;
    EXPECT_THROW(e.OverlapPullback(a,W(D),nullptr),      std::invalid_argument);
    EXPECT_THROW(e.NuclearPullback(a,W(D),nullptr),      std::invalid_argument);
    EXPECT_THROW(e.KineticPullback(a,W(tooLarge),&sites),std::invalid_argument);
    EXPECT_THROW(e.NuclearPullback(a,W(tooLarge),&sites),std::invalid_argument);
    EXPECT_THROW(e.OverlapPullback(stray,W(rsmat_t(1)),&sites), std::logic_error) << "a function on no site";
    EXPECT_THROW(e.Coulomb2CPullback(a,tooLarge,&sites), std::invalid_argument);
    EXPECT_THROW(e.Coulomb3CPullback(a,a,rmat_t(D),rvec_t(n+1,0.0),&sites), std::invalid_argument);
    EXPECT_THROW(e.DirectPullback  (a,a,D,tooLarge,&sites), std::invalid_argument);
    EXPECT_THROW(e.ExchangePullback(a,a,tooLarge,D,&sites), std::invalid_argument);
    EXPECT_THROW(e.GaussianFieldPullback  (a,v.gaussians,{0},rmat_t(D),&sites), std::invalid_argument) << "one site for many Gaussians";
    EXPECT_THROW(e.GaussianChargesPullback(a,{{theA,1.0,1.0}},{1},rmat_t(D),&sites), std::logic_error) << "a charge that is not where it is said to be";
    EXPECT_THROW(e.OverlapWithPullback(a,v.gaussians,v.gaussianOn,rmat_t(n,1,0.0),&sites), std::invalid_argument);
}

TEST(IntegralEngine, LibcintRefusesWhatItCannotTake)
{
    const LibCint_Engine e;
    const PairTable p=MakePairTable();
    EXPECT_THROW(e.Overlap(FunctionList({{theA, {1.0}, {1.0}, 1, {{0,0,0},{1,0,0}}, {1.0,0.5}, {1.0}}}), p), std::invalid_argument) << "one function, s and p";
    EXPECT_THROW(e.Overlap(FunctionList({{theA, rvec_t(65,1.0), rvec_t(65,1.0), 0, {{0,0,0}}, {}, {1.0}}}), p), std::invalid_argument) << "65 primitives";
    EXPECT_THROW(e.Overlap(FunctionList({{theA, {1.0}, {1.0}, 16, {{16,0,0}}, {}, {1.0}}}), p), std::invalid_argument) << "l=16";
    EXPECT_THROW(e.Nuclear(Cartesian(Fit()), p, nullptr), std::invalid_argument);
    EXPECT_THROW(e.GaussianField(Cartesian(Fit()), {{theA, 1.0, {{{16,0,0},1.0}}}}), std::invalid_argument) << "a field of degree 16";
    EXPECT_EQ(MakeLibCint_Engine().Engines(), (std::map<IntegralGroup,std::string>{{IntegralGroup::OneElectron,"libcint"}, {IntegralGroup::TwoCentre,"libcint"},
                                               {IntegralGroup::ThreeCentre,"libcint"}, {IntegralGroup::FourCentre,"libcint"}, {IntegralGroup::Pseudopotential,"libcint"},
                                               {IntegralGroup::OneElectronGradients,"libcint"}, {IntegralGroup::TwoCentreGradients,"libcint"}, {IntegralGroup::ThreeCentreGradients,"libcint"},
                                               {IntegralGroup::FourCentreGradients,"libcint"}, {IntegralGroup::PseudopotentialGradients,"libcint"}}));
}
