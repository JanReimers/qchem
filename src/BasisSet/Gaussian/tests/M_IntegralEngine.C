// File: BasisSet/Gaussian/tests/M_IntegralEngine.C  The integral engine faces, on our own engine (IntegralEngineDesign.md, step 2).
// - A block's matrices are its engine's, for either kind of functions.
// - Any mix of Cartesian and spherical lists gives the same integrals: transforming a Cartesian result by hand is the reference.
// - Centres come from the list, so a shifted copy is integrated where it sits.
// - A face an engine lacks is refused by name.
#include "gtest/gtest.h"
#include <cmath>
#include <memory>
#include <string>
#include <vector>
import qchem.StructureData;
import qchem.BasisSet.Gaussian.MnD_Engine;
import qchem.BasisSet.Gaussian.PG_Cart;
import qchem.BasisSet.Gaussian.Point.PG_Spherical;
import qchem.BasisSet.Gaussian.Point.BasisFiles;
import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94;
import qchem.BasisSet.Orbital_1E_IBS;
import qchem.BasisSet.Orbital_DFT_IBS;
import qchem.Blaze;
import qchem.FaceMissing;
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

using ThreeC=PairProjection<double> (CoulombFitIntegrals::*)(const FunctionList&, const PairTable&, const FunctionList&) const;
constexpr ThreeC theThreeCs[]={&CoulombFitIntegrals::Overlap3C, &CoulombFitIntegrals::Coulomb3C};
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
        const auto& f=dynamic_cast<const EngineBlock&>(block);
        const MnD_Engine e;
        EXPECT_EQ(Worst(rmat_t(block.MakeOverlap()),    rmat_t(e.Overlap(f.Functions(),MakePairTable()))),    0.0);
        EXPECT_EQ(Worst(rmat_t(block.MakeKinetic()),    rmat_t(e.Kinetic(f.Functions(),MakePairTable()))),    0.0);
        EXPECT_EQ(Worst(rmat_t(block.MakeNuclear(&w)),  rmat_t(e.Nuclear(f.Functions(),MakePairTable(),&w))), 0.0);
    };
    Gaussian94Reader a(BasisFile("dzvp.bsd")), b(BasisFile("dzvp.bsd"));
    check(PG_Cart     ::Orbital_IBS(std::make_shared<BasisSet::BasisCache>(), MakeMnD_Engine(), &a, &w));
    check(PG_Spherical::Orbital_IBS(std::make_shared<BasisSet::BasisCache>(), MakeMnD_Engine(), &b, &w));
}

TEST(IntegralEngine, AMissingFaceIsRefusedByName)
{
    struct OverlapOnly : public virtual OneElectronIntegrals
    {
        virtual std::string Name() const override {return "overlap only";}
        virtual rsmat_t Overlap(const FunctionList& a, const PairTable& p) const override {return MnD_Engine().Overlap(a,p);}
        virtual rsmat_t Kinetic(const FunctionList& a, const PairTable& p) const override {return MnD_Engine().Kinetic(a,p);}
        virtual rsmat_t Nuclear(const FunctionList& a, const PairTable& p, const Structure* s) const override {return MnD_Engine().Nuclear(a,p,s);}
    };
    const Molecule w=StructureData::GetMolecule("H2O");
    Gaussian94Reader r(BasisFile("dzvp.bsd"));
    PG_Cart::BasisSet set(std::make_shared<const OverlapOnly>(), &r, &w);
    try
    {
        const std::unique_ptr<BasisSet::rFIT_CD_ABS> fit(set.CreateCDFitBasisSet(&w, {}));
        dynamic_cast<const BasisSet::FIT_CD_NonOrtho&>(*fit).Repulsion();
        ADD_FAILURE() << "a Coulomb fit on an engine that has no Coulomb integrals";
    }
    catch (const FaceMissing& m)
    {
        EXPECT_NE(std::string(m.what()).find("CoulombFitIntegrals"), std::string::npos) << m.what();
        EXPECT_NE(std::string(m.what()).find("OverlapOnly"),         std::string::npos) << m.what();
    }
}
