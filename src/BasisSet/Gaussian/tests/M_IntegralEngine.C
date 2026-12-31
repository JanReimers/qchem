// File: BasisSet/Gaussian/tests/M_IntegralEngine.C  The integral engine faces, on our own engine (IntegralEngineDesign.md, steps 2 and 3).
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
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>
import qchem.StructureData;
import qchem.BasisSet.Gaussian.MnD_Engine;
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
}

TEST(IntegralEngine, OneElectronMatricesOfHarmonicsAreTheTransformedCartesianOnes)
{
    const MnD_Engine e;
    rmat_t T;
    const FunctionList c=Cartesian(Orbitals()), h=Harmonic(Orbitals(),T);
    const Molecule w=StructureData::GetMolecule("H2O");
    auto check=[&](const rsmat_t& C, const rsmat_t& H, const char* what)
    {
        const rmat_t want=T*rmat_t(C)*blazem::trans(T);
        EXPECT_LE(Worst(rmat_t(H), want), 1e-13*Largest(want)) << what;
    };
    check(e.Overlap(c,MakePairTable()),    e.Overlap(h,MakePairTable()),    "overlap");
    check(e.Kinetic(c,MakePairTable()),    e.Kinetic(h,MakePairTable()),    "kinetic");
    check(e.Nuclear(c,MakePairTable(),&w), e.Nuclear(h,MakePairTable(),&w), "nuclear");
}

TEST(IntegralEngine, EveryMixOfCartesianAndHarmonicListsAgrees)
{
    const MnD_Engine e;
    rmat_t T, U;
    const FunctionList c=Cartesian(Orbitals()), h=Harmonic(Orbitals(),T), fc=Cartesian(Fit()), fh=Harmonic(Fit(),U);
    const rmat_t M=e.Coulomb2C(fc, c);
    const double m=1e-13*Largest(M);
    EXPECT_LE(Worst(e.Coulomb2C(fh, c), U*M),                 m*10);
    EXPECT_LE(Worst(e.Coulomb2C(fc, h), M*blazem::trans(T)),   m*10);
    EXPECT_LE(Worst(e.Coulomb2C(fh, h), U*M*blazem::trans(T)), m*10);
    EXPECT_LE(Worst(rmat_t(e.Coulomb2C(fh)), U*rmat_t(e.Coulomb2C(fc))*blazem::trans(U)), m*10);
    EXPECT_LE(Worst(rmat_t(e.Coulomb2C(fc)), e.Coulomb2C(fc,fc)), m);

    for (const ThreeC three : theThreeCs)
    {
        const auto cc=(e.*three)(c,MakePairTable(),fc), hc=(e.*three)(h,MakePairTable(),fc), ch=(e.*three)(c,MakePairTable(),fh), hh=(e.*three)(h,MakePairTable(),fh);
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
TEST(IntegralEngine, AnSPContractionBesideHarmonicsIsItsTwoParts)
{
    const MnD_Engine e;
    const rvec3_t R(0.2,0.1,-0.4);
    const rvec_t a{1.4,0.3}, k{0.6,0.5};
    const FunctionList sp ({{R, a, k, 1, {{0,0,0},{1,0,0},{0,1,0},{0,0,1}}, {}, rvec_t(4,1.0)}});
    const FunctionList two({{R, a, k, 1, {{0,0,0}}, {}, rvec_t(1,1.0)}, {R, a, k, 1, {{1,0,0},{0,1,0},{0,0,1}}, {}, rvec_t(3,1.0)}});
    rmat_t U;
    const FunctionList fit=Harmonic(Fit(),U);
    for (const ThreeC three : theThreeCs)
    {
        const auto x=(e.*three)(sp,MakePairTable(),fit), y=(e.*three)(two,MakePairTable(),fit);
        for (size_t f=0;f<fit.size();f++) EXPECT_LE(Worst(rmat_t(x.dense[f]), rmat_t(y.dense[f])), 1e-13) << "fit function " << f;
    }
}

TEST(IntegralEngine, AShiftedListIsIntegratedWhereItSits)
{
    const MnD_Engine e;
    const rvec3_t R(0.9,-1.7,2.3);
    auto moved=[&R](std::vector<Contraction> cs) {for (auto& c : cs) c.R=c.R+R; return cs;};
    rmat_t U, V;
    const FunctionList c=Cartesian(Orbitals()), f=Harmonic(Fit(),U), g=Harmonic(moved(Fit()),V);
    const rmat_t unmoved=e.Coulomb2C(c,f), want=e.Coulomb2C(c,g);
    EXPECT_LE(Worst(e.Coulomb2C(c,f.Shifted(R)), want), 1e-12*Largest(want));
    EXPECT_GT(Worst(unmoved, want), 0.1*Largest(want)) << "the shift changes nothing: the case shows nothing";
    const auto x=e.Coulomb3C(c.Shifted(R),MakePairTable(),f), y=e.Coulomb3C(Cartesian(moved(Orbitals())),MakePairTable(),f);
    for (size_t k=0;k<f.size();k++) EXPECT_LE(Worst(rmat_t(x.dense[k]), rmat_t(y.dense[k])), 1e-12) << "fit function " << k;
}

TEST(IntegralEngine, ThreeCentreTablesHaveTheSameBitsAtAnyThreadCount)
{
    const MnD_Engine e;
    rmat_t T, U;
    const FunctionList h=Harmonic(Orbitals(),T), f=Harmonic(Fit(),U);
    for (const ThreeC three : theThreeCs)
    {
        const auto one=(e.*three)(h,MakePairTable(),f);
        const ScopedWorkerThreads workers(4);
        const auto four=(e.*three)(h,MakePairTable(),f);
        for (size_t k=0;k<f.size();k++) EXPECT_EQ(Worst(rmat_t(one.dense[k]), rmat_t(four.dense[k])), 0.0) << "fit function " << k;
    }
}

TEST(IntegralEngine, ABlocksMatricesAreItsEngines)
{
    const Molecule w=StructureData::GetMolecule("H2O");
    auto check=[&w](const BasisSet::Orbital_1E_IBS<double>& block)
    {
        const auto& f=dynamic_cast<const GaussianBlock&>(block);
        const MnD_Engine e;
        EXPECT_EQ(Worst(rmat_t(block.MakeOverlap()),    rmat_t(e.Overlap(f.Functions(),MakePairTable()))),    0.0);
        EXPECT_EQ(Worst(rmat_t(block.MakeKinetic()),    rmat_t(e.Kinetic(f.Functions(),MakePairTable()))),    0.0);
        EXPECT_EQ(Worst(rmat_t(block.MakeNuclear(&w)),  rmat_t(e.Nuclear(f.Functions(),MakePairTable(),&w))), 0.0);
        const auto& hf=dynamic_cast<const BasisSet::Orbital_ERI4_IBS<double>&>(block);
        const auto  q=e.Quartets(f.Functions(),MakePairTable());
        EXPECT_EQ(fnorm(hf.Direct(hf),   q->Direct()),   0.0);
        EXPECT_EQ(fnorm(hf.Exchange(hf), q->Exchange()), 0.0);
    };
    Gaussian94Reader a(BasisFile("dzvp.bsd")), b(BasisFile("dzvp.bsd"));
    check(PG_Cart     ::Orbital_IBS(std::make_shared<BasisSet::BasisCache>(), MakeMnD_Engine(), &a, &w));
    check(PG_Spherical::Orbital_IBS(std::make_shared<BasisSet::BasisCache>(), MakeMnD_Engine(), &b, &w));
}

// Every integral of the reference comes from the per-element kernel over ONE Cartesian list, transformed by hand; the tables come from the group blocks.
TEST(IntegralEngine, FourCentreTablesOfAnyMixAreTheTransformedElements)
{
    const MnD_Engine e;
    const std::vector<Contraction> orbitals=Orbitals(), A(orbitals.begin(), orbitals.begin()+4), B=[&]{auto b=Fit(); b.pop_back(); return b;}();
    std::vector<Contraction> both=A;
    both.insert(both.end(), B.begin(), B.end());
    rmat_t TA, TB;
    const FunctionList cA=Cartesian(A), cB=Cartesian(B), hA=Harmonic(A,TA), hB=Harmonic(B,TB);
    std::vector<size_t> all(cA.size()+cB.size());
    std::iota(all.begin(), all.end(), size_t(0));
    const auto elements=e.Coulomb4C(Cartesian(both), MakePairTable(), all);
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

        const ERI4 J=e.Direct(x.a, x.b, MakePairTable()), K=e.Exchange(x.a, x.b, MakePairTable());
        double worstJ=0.0, worstK=0.0, worstQ=0.0, worstC=0.0;
        for (size_t i=0;i<na;i++) for (size_t j=i;j<na;j++) for (size_t k=0;k<nb;k++) for (size_t l=k;l<nb;l++)
        {
            worstJ=NanMax(worstJ, std::fabs(J(i,j)(k,l)-want(i,j,na+k,na+l)));
            worstK=NanMax(worstK, std::fabs(K(i,j)(k,l)-0.5*(want(i,na+k,j,na+l)+want(i,na+l,j,na+k))));
        }
        EXPECT_LE(worstJ, 1e-13*big);
        EXPECT_LE(worstK, 1e-13*big);

        const auto Q=e.Quartets(x.a, MakePairTable());
        const std::vector<size_t> columns{na-1, 0, 4};
        const auto C=e.Coulomb4C(x.a, MakePairTable(), columns);
        for (size_t i=0;i<na;i++) for (size_t j=0;j<na;j++) for (size_t k=0;k<na;k++) for (size_t l=0;l<na;l++)
            worstQ=NanMax(worstQ, std::fabs((*Q)(i,j,k,l)-want(i,j,k,l)));
        for (size_t i=0;i<3;i++) for (size_t j=0;j<3;j++) for (size_t k=0;k<3;k++) for (size_t l=0;l<3;l++)
            worstC=NanMax(worstC, std::fabs(C(i,j,k,l)-want(columns[i],columns[j],columns[k],columns[l])));
        EXPECT_LE(worstQ, 1e-13*big);
        EXPECT_LE(worstC, 1e-13*big);
        EXPECT_LE(fnorm(Q->Direct(),   e.Direct  (x.a, x.a, MakePairTable())), 1e-12*big);
        EXPECT_LE(fnorm(Q->Exchange(), e.Exchange(x.a, x.a, MakePairTable())), 1e-12*big);
    }
}

TEST(IntegralEngine, FourCentreTablesHaveTheSameBitsAtAnyThreadCount)
{
    const MnD_Engine e;
    rmat_t T, U;
    const FunctionList a=Harmonic(Orbitals(),T), b=Harmonic(Fit(),U);
    auto tables=[&] {return std::array{e.Direct(a,b,MakePairTable()), e.Exchange(a,b,MakePairTable()), e.Quartets(a,MakePairTable())->Direct()};};
    const auto one=tables();
    const ScopedWorkerThreads workers(4);
    const auto four=tables();
    for (size_t k=0;k<one.size();k++) EXPECT_EQ(fnorm(one[k], four[k]), 0.0) << "table " << k;
}

TEST(IntegralEngine, AFieldsGaussiansAreIntegratedWithoutANorm)
{
    const MnD_Engine e;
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
        const auto q=e.Coulomb3C(*a,MakePairTable(),s), v=e.Overlap3C(*a,MakePairTable(),xy);
        const rmat_t wantQ=2.0*rmat_t(q.dense[0])-0.5*rmat_t(q.dense[1]), wantV=2.0*rmat_t(v.dense[0])-0.5*rmat_t(v.dense[1]);
        EXPECT_LE(Worst(rmat_t(e.GaussianCharges(*a,charges)), wantQ), 1e-13*Largest(wantQ));
        EXPECT_LE(Worst(rmat_t(e.GaussianField  (*a,field)),   wantV), 1e-13*Largest(wantV));
    }
    const rmat_t B=e.OverlapWith(c,field), want=T*B;
    ASSERT_EQ(B.columns(), field.size());
    EXPECT_GT(Largest(B), 0.0);
    EXPECT_LE(Worst(e.OverlapWith(h,field), want), 1e-13*Largest(want));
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
    virtual rsmat_t Overlap(const FunctionList& a, const PairTable& p) const override {return MnD_Engine().Overlap(a,p);}
    virtual rsmat_t Kinetic(const FunctionList& a, const PairTable& p) const override {return MnD_Engine().Kinetic(a,p);}
    virtual rsmat_t Nuclear(const FunctionList& a, const PairTable& p, const Structure* s) const override {return MnD_Engine().Nuclear(a,p,s);}
};
struct ThreeCentreOnly : public virtual ThreeCentreIntegrals
{
    virtual std::string Name() const override {return "three-centre only";}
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
        const std::unique_ptr<BasisSet::rFIT_CD_ABS> fit(set.CreateCDFitBasisSet(&w, {}));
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
            const std::unique_ptr<BasisSet::rFIT_CD_ABS> fit(set.CreateCDFitBasisSet(&w, {}));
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
