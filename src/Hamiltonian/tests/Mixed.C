// File: src/Hamiltonian/tests/Mixed.C  THE LINEAR MIXER TERM (V-HAM-COMPOSE step 3, lane S 2026-11-26): sum_i w_i T_i over any terms.
//
// The gates the design note states (§3(c)): 1*T + 0*T' reproduces T BIT-IDENTICALLY (E and every block), and a*T + (1-a)*T = T at fixed D
// to roundoff.  On REAL terms: the PBE GGA term on water DZVP (GGA_Term.C's rig), two independent instances so nothing is shared.  Plus the
// plumbing that a real term cannot show cheaply: the family (an HF child makes the mixer whole-system), the one-mesh rule, the pin-28
// certificate surviving the scaling, and a child without a force being NAMED.
#include <cmath>
#include <cstdio>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <gtest/gtest.h>
import qchem.Hamiltonian.Internal.Mixed;             // the term under test (tests may cheat-import internals)
import qchem.Hamiltonian.Internal.Vxc_DFT_GGA;
import qchem.Hamiltonian.Internal.GGAFunctional;
import qchem.Hamiltonian.Internal.Libxc_GGA;
import qchem.Hamiltonian.Internal.Term;              // DensityMatrixRequirement
import qchem.Hamiltonian.Internal.GeometryGradient;  // tGeometryGradient_HT
import qchem.Hamiltonian;
import qchem.Hamiltonian.Types;
import qchem.Energy;
import qchem.ChargeDensity;
import qchem.ChargeDensity.DensitySampler;
import qchem.ChargeDensity.Factory;
import qchem.BasisSet;
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.Tests.PW_Fields;                        // OneBlockBS: a one-block whole basis for the refresh
import qchem.Mesh;
import qchem.Structure;
import qchem.Symmetry.Irrep;
import qchem.Types;
import qchem.Blaze;
import qchem.Structure.MeshFactory;
import qchem.Hamiltonian.Internal.Terms;              // Vxc_HF: a child with a response face
import qchem.ChargeDensity.TransitionDensity;         // the q = 0 transition density the response reads
import qchem.Symmetry.SelectionRule;                  // Invariant
import qchem.Blocked_CD;                              // the whole-system density an HF child reads
import qchem.Hamiltonian.Internal.Hamiltonian;        // rHamiltonianImp: a Hamiltonian built from a stub term (the kernel's refusal)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
using namespace qchem;
using namespace qchem::Hamiltonian;

namespace
{
Molecule H2O()
{
    Molecule m;
    m.Insert(Site{8, rvec3_t( 0.000, 0.000, 0.000)});
    m.Insert(Site{1, rvec3_t( 1.430, 1.107, 0.000)});
    m.Insert(Site{1, rvec3_t(-1.430, 1.107, 0.000)});
    return m;
}
hmat_t<double> SomePSD_D(size_t n, double phase)
{
    hmat_t<double> D(n);
    for (size_t i=0; i<n; i++) for (size_t j=0; j<=i; j++)
    {
        double s=0.0;
        for (size_t m=0; m<5; m++) s+=std::sin(phase+1.1*i+0.7*m)*std::sin(phase+1.1*j+0.7*m);
        D(i,j)=2.0*s/double(n);
    }
    return D;
}

//! A whole-system term with a FIXED matrix M and energy E = 1/2 Tr(D M) under the name "Eee": the HF family's plumbing, no ERIs.
class StubHF : public virtual rDynamic_HF_HT
{
public:
    explicit StubHF(hmat_t<double> M) : itsM(std::move(M)) {}
    virtual ReadOnly<hmat_t<double>> GetMatrix(const robs_t*, const Spin&, DensityID, const rbs_t* whole) const override
    {
        if (!whole) throw std::logic_error("StubHF: no whole basis");
        return ReadOnly<hmat_t<double>>(hmat_t<double>(itsM));
    }
    virtual void RefreshForDensity(const rbs_t*, const ρ*) const override {++refreshes;}
    virtual void GetEnergy(EnergyBreakdown& e, const rDM_CD*) const override {e.Add("Eee", 1.25, EnergyRole::Potential, 2.5);}
    virtual std::ostream& Write(std::ostream& os) const override {return os << "StubHF";}
    virtual TermRoles     Role() const override {return TermRole::Hartree;}   // it writes Eee
    virtual std::string_view Name() const override {return "StubHF";}   //!< my canonical name (CLAUDE.md term naming)
    mutable int refreshes=0;
private:
    hmat_t<double> itsM;
};

struct Rig
{
    Molecule                                         mol=H2O();
    std::unique_ptr<BasisSet::Real_BS>               bs;
    const BasisSet::Orbital_1E_IBS<double>*          block=nullptr;
    std::shared_ptr<const BasisSet::rFIT_SF_ABS>     fb;
    std::shared_ptr<const ChargeDensity::tDensityGradientSampler<double>> sampler;
    std::shared_ptr<const CompositeGGAFunctional>    pbe;
    Rig()
    {
        bs.reset(BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::DZVP, &mol,
                                             BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
        block=dynamic_cast<const BasisSet::Orbital_1E_IBS<double>*>((*bs)[0]);
        const qcMesh::MeshParams mp{.radial=qcMesh::RadialKind::MHL, .nRadial=40, .mhl_m=3, .mhl_alpha=2.0,
                                    .angular=qcMesh::AngularKind::Lebedev, .angularDegree=17, .beckeOrder=2};
        BasisSet::FitQuadrature quad=MakeMeshMaker(mol)->Make(mp, qcMesh::NoSymmetry());
        fb.reset(bs->CreateVxcFitBasisSet(&mol, BasisSet::VxcFit::Delta, {.quad=&quad}));
        sampler=ChargeDensity::MakeDensityGradientSampler(fb, quad);
        pbe=std::make_shared<const CompositeGGAFunctional>(std::vector<std::shared_ptr<const GGAFunctional>>{
            std::make_shared<const Libxc_GGA>(101), std::make_shared<const Libxc_GGA>(130)});   // GGA_X_PBE + GGA_C_PBE
    }
    rTerm GGA() const {return rTerm::Of(new tVxc_DFT_GGA<double>(pbe, sampler, SpinGroup::UnPolarized));}
    std::unique_ptr<ChargeDensity::tDM_CD<double>> Density(const hmat_t<double>& D) const
    {
        return std::unique_ptr<ChargeDensity::tDM_CD<double>>(ChargeDensity::IrrepCD_Factory<double>(D, block, bs->GetOverlap().Of<double>()[SpatialIrrep(block->GetSymt())], bs->GetIrreps(Spin::None)[0], qchem::ChargeDensity::RhoRoute::PivotedCholesky));
    }
    //! A dynamic term's energy and its potential + energy blocks at \a cd, through the faces the Hamiltonian reads.
    struct Out { EnergyBreakdown e; hmat_t<double> V, E; };
    Out Evaluate(const tDynamic_HT<double>& t, const ChargeDensity::tDM_CD<double>* cd) const
    {
        qchem::tests::pw::OneBlockBS<double> one(block);
        t.RefreshForDensity(cd);
        t.BuildBlocks(&one, cd);
        Out o;
        t.GetEnergy(o.e, cd);
        o.V=t.GetMatrix (block, Spin::None, DensityID(cd)).Ref();
        o.E=t.GetEMatrix(block, Spin::None, DensityID(cd)).Ref();
        return o;
    }
};
double MaxAbsDiff(const hmat_t<double>& a, const hmat_t<double>& b)
{
    double d=0.0;
    for (size_t i=0; i<a.rows(); i++) for (size_t j=0; j<a.columns(); j++) d=qchem::NanMax(d, std::fabs(a(i,j)-b(i,j)));
    return d;
}
} //anon

// 1*T + 0*T' = T, BIT FOR BIT: 1.0*x is x, and adding 0.0*y (y finite) is adding +0 -- so nothing in the mixer may reorder or round.
TEST(Mixed, OneTimesATermPlusZeroTimesAnotherIsTheTermBitForBit)
{
    Rig rig;
    const auto cd=rig.Density(SomePSD_D(rig.block->GetNumFunctions(), 0.3));
    rTerm plain=rig.GGA();
    std::vector<tWeightedTerm<double>> parts;
    parts.push_back({1.0, rig.GGA()});
    parts.push_back({0.0, rig.GGA()});
    rTerm mixed=Mix(std::move(parts));
    ASSERT_TRUE(mixed.dynamic) << "two dynamic children make a dynamic mixer";
    const auto a=rig.Evaluate(*plain.dynamic, cd.get()), b=rig.Evaluate(*mixed.dynamic, cd.get());
    EXPECT_EQ(a.e["Exc"], b.e["Exc"]);
    EXPECT_EQ(MaxAbsDiff(a.V, b.V), 0.0) << "the potential block";
    EXPECT_EQ(MaxAbsDiff(a.E, b.E), 0.0) << "the energy block";
    EXPECT_EQ(a.e.charge.xcRhoCertified, b.e.charge.xcRhoCertified) << "the pin-28 certificate survives the scaling";
    EXPECT_TRUE(b.e.charge.xcBuilt);
}

// a*T + (1-a)*T = T at fixed D, to roundoff (the weights sum to one; the two children are independent instances).
TEST(Mixed, AWeightedSumOfATermWithItselfIsTheTerm)
{
    Rig rig;
    const auto cd=rig.Density(SomePSD_D(rig.block->GetNumFunctions(), 0.9));
    rTerm plain=rig.GGA();
    const double a=0.3;
    std::vector<tWeightedTerm<double>> parts;
    parts.push_back({a,     rig.GGA()});
    parts.push_back({1.0-a, rig.GGA()});
    rTerm mixed=Mix(std::move(parts));
    const auto x=rig.Evaluate(*plain.dynamic, cd.get()), y=rig.Evaluate(*mixed.dynamic, cd.get());
    std::printf("  [mixer] E_xc %.14f vs %.14f, max|dV| %.2e, max|dE| %.2e\n", x.e["Exc"], y.e["Exc"], MaxAbsDiff(x.V,y.V), MaxAbsDiff(x.E,y.E));
    EXPECT_NEAR(y.e["Exc"], x.e["Exc"], 1e-14*std::fabs(x.e["Exc"]));
    EXPECT_LT(MaxAbsDiff(x.V, y.V), 1e-14);
    EXPECT_LT(MaxAbsDiff(x.E, y.E), 1e-14);
    std::ostringstream os; os << *mixed.dynamic;
    EXPECT_NE(os.str().find("Linear mix of 2 terms"), std::string::npos) << os.str();
}

// THE FAMILY: an HF child makes the mixer whole-system; its block is the weighted sum (the dynamic child's block + w * the HF matrix);
// its energy entries are the children's, scaled; each child is refreshed once per refresh.
TEST(Mixed, AnHFChildMakesTheMixerWholeSystemAndItsBlockIsTheWeightedSum)
{
    Rig rig;
    const size_t n=rig.block->GetNumFunctions();
    const auto cd=rig.Density(SomePSD_D(n, 0.5));
    hmat_t<double> M=SomePSD_D(n, 2.1);
    auto* stub=new StubHF(M);
    rTerm plain=rig.GGA();
    std::vector<tWeightedTerm<double>> parts;
    parts.push_back({1.0, rig.GGA()});
    parts.push_back({0.25, rTerm::Of(stub)});
    rTerm mixed=Mix(std::move(parts));
    ASSERT_TRUE(mixed.hf) << "an HF child makes the mixer whole-system";
    ASSERT_FALSE(mixed.dynamic);
    EXPECT_EQ(mixed.hf->Role(), (TermRoles{TermRole::Hartree, TermRole::Exchange, TermRole::Correlation}))
        << "a mixer plays the union of its children's roles (PBE: {Exchange, Correlation}; the stub: Hartree), got " << ToString(mixed.hf->Role());
    const auto ref=rig.Evaluate(*plain.dynamic, cd.get());
    qchem::tests::pw::OneBlockBS<double> one(rig.block);
    mixed.hf->RefreshForDensity(&one, cd.get());
    EXPECT_EQ(stub->refreshes, 1);
    const hmat_t<double> H=mixed.hf->GetMatrix(rig.block, Spin::None, DensityID(cd.get()), &one).Ref();
    hmat_t<double> want=ref.V; want+=0.25*M;
    EXPECT_LT(MaxAbsDiff(H, want), 1e-15);
    EnergyBreakdown e;
    mixed.hf->GetEnergy(e, cd.get());
    EXPECT_EQ(e["Eee"], 0.25*1.25);
    EXPECT_EQ(e["Exc"], ref.e["Exc"]);
    const auto* r=dynamic_cast<const DensityMatrixRequirement*>(mixed.hf.get());
    ASSERT_TRUE(r);
    EXPECT_TRUE(r->RequiresDensityMatrix()) << "an HF child that does not answer needs D (tHamiltonianImp::Add(HF)'s default)";
    EXPECT_THROW((void)mixed.hf->GetMatrix(rig.block, Spin::None, DensityID(rig.Density(SomePSD_D(n,0.7)).get()), &one), std::logic_error)
        << "a block read for a density the mixer was not refreshed for";
}

// A child with no force face is NAMED by MissingdE_dR (never a silent zero); refusals at construction.
TEST(Mixed, AChildWithoutAForceIsNamedAndBadMixesAreRefused)
{
    Rig rig;
    std::vector<tWeightedTerm<double>> parts;
    parts.push_back({1.0, rig.GGA()});
    parts.push_back({0.5, rTerm::Of(new StubHF(SomePSD_D(rig.block->GetNumFunctions(), 1.0)))});
    rTerm mixed=Mix(std::move(parts));
    const auto* g=dynamic_cast<const tGeometryGradient_HT<double>*>(mixed.hf.get());
    ASSERT_TRUE(g);
    const std::string why=g->MissingdE_dR(rig.bs.get(), &rig.mol);
    EXPECT_FALSE(why.empty());
    std::printf("  [mixer] MissingdE_dR: %s\n", why.c_str());

    EXPECT_THROW(Mix(std::vector<tWeightedTerm<double>>{}), std::invalid_argument);
    std::vector<tWeightedTerm<double>> nan;
    nan.push_back({std::nan(""), rig.GGA()});
    EXPECT_THROW(Mix(std::move(nan)), std::invalid_argument);
    std::vector<tWeightedTerm<double>> twoMeshes;
    rTerm a=rig.GGA(), b=rig.GGA();
    a.mesh=rig.sampler; b.mesh=rig.sampler;
    twoMeshes.push_back({1.0, std::move(a)});
    twoMeshes.push_back({1.0, std::move(b)});
    EXPECT_THROW(Mix(std::move(twoMeshes)), std::logic_error) << "one Hamiltonian, one mesh";
}

// THE MIXER'S RESPONSE (lane A 2026-12-19): dF/dD of sum_i w_i F_i is sum_i w_i dF_i/dD, EXACTLY.  Gated three ways on a hybrid's exact-exchange
// child (0.25 K, PBE0's): (1) the mixer's response is 0.25 times the child's, bit for bit (0 + 0.25 x is exact); (2) it equals the central
// difference of the mixer's OWN Fock along δD (K is linear in D, so the difference is exact to roundoff); (3) a child with no response face (a
// stub) is NAMED when the mixer is linearised -- never a silent zero.
TEST(Mixed, AHybridsResponseIsItsChildrensWeightedSumAndTheDerivativeOfItsFock)
{
    Rig rig;
    const size_t n=rig.block->GetNumFunctions();
    const Irrep ir=rig.bs->GetIrreps(Spin::None)[0];
    const auto D0=rig.Density(SomePSD_D(n, 0.5));
    const hmat_t<double> dD=SomePSD_D(n, 1.9);
    const ReadOnly<hmat_t<double>> S=rig.bs->GetOverlap().Of<double>()[SpatialIrrep(rig.block->GetSymt())];
    auto delta=ChargeDensity::AO_TransitionDensity_Factory<double>({{ir, ir, rig.block, rig.block, mat_t<double>(dD), S}},
                                                                   std::make_shared<Symmetry::Invariant>());
    std::vector<tWeightedTerm<double>> parts;
    parts.push_back({0.25, rTerm::Of(new Vxc_HF)});
    rTerm mixed=Mix(std::move(parts));
    ASSERT_TRUE(mixed.hf);
    const auto* mr=dynamic_cast<const tResponse_HT<double>*>(mixed.hf.get());
    ASSERT_TRUE(mr) << "a mixer of linearisable children answers the response face";
    Vxc_HF plain;
    const mat_t<double> A=mr->Linearise(rig.bs.get(), D0.get())->ForDelta(*delta)->GetMatrix(rig.block, rig.block, Spin::None);
    const mat_t<double> K=plain.Linearise(rig.bs.get(), D0.get())->ForDelta(*delta)->GetMatrix(rig.block, rig.block, Spin::None);
    double exact=0.0, scale=0.0;
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) {exact=qchem::NanMax(exact, std::fabs(A(i,j)-0.25*K(i,j))); scale=qchem::NanMax(scale, std::fabs(A(i,j)));}
    EXPECT_GT(scale, 1e-3) << "not a comparison of two zeros";
    EXPECT_EQ(exact, 0.0) << "the mixer's response is 0.25 times its child's, bit for bit";

    const double h=1e-3;
    auto F=[&](double t)
    {
        hmat_t<double> D=SomePSD_D(n, 0.5);
        for (size_t i=0;i<n;i++) for (size_t j=0;j<=i;j++) D(i,j)+=t*dD(i,j);
        ChargeDensity::rBlocked_CD cd0;   // the whole-system density an HF child builds its D from
        cd0.Insert(rig.Density(D), ir);
        const auto* cd=&cd0;
        mixed.hf->RefreshForDensity(rig.bs.get(), cd);
        return hmat_t<double>(mixed.hf->GetMatrix(rig.block, Spin::None, DensityID(cd), rig.bs.get()).Ref());
    };
    const hmat_t<double> Fp=F(+h), Fm=F(-h);
    double fd=0.0;
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) fd=qchem::NanMax(fd, std::fabs(A(i,j)-(Fp(i,j)-Fm(i,j))/(2*h)));
    EXPECT_LT(fd/scale, 1e-9) << "the mixer's response vs the central difference of its own Fock";

    std::vector<tWeightedTerm<double>> withStub;
    withStub.push_back({1.0, rTerm::Of(new StubHF(hmat_t<double>(n)))});   // a child with no response face
    withStub.push_back({0.25, rTerm::Of(new Vxc_HF)});
    rTerm hybrid=Mix(std::move(withStub));
    const auto* hr=dynamic_cast<const tResponse_HT<double>*>(hybrid.hf.get());
    ASSERT_TRUE(hr);
    // The mixer HAS the face and still refuses: MissingδF_δD says so first, naming the child (user ruling 2026-12-20, MissingδF_δD:
    // the face alone is not the answer, as the XC term on a strategy that samples no transition density taught).
    EXPECT_NE(hr->MissingδF_δD().find("StubHF"), std::string::npos) << hr->MissingδF_δD();
    {
        rHamiltonianImp H(SpinGroup::UnPolarized);
        H.Add(static_cast<rDynamic_HF_HT*>(hybrid.hf.release()));
        const TermGaps gaps=H.MissingδF_δD();
        ASSERT_EQ(gaps.size(), 1u) << "the mixer, which has the face, is the one gap";
        EXPECT_NE(gaps[0].why.find("StubHF"), std::string::npos) << gaps[0].why;
    }
    hybrid=Mix([&]{std::vector<tWeightedTerm<double>> v; v.push_back({1.0, rTerm::Of(new StubHF(hmat_t<double>(n)))}); v.push_back({0.25, rTerm::Of(new Vxc_HF)}); return v;}());
    hr=dynamic_cast<const tResponse_HT<double>*>(hybrid.hf.get());
    ASSERT_TRUE(hr);
    try
    {
        (void)hr->Linearise(rig.bs.get(), D0.get());
        FAIL() << "a child with no response face: the mixer must name it";
    }
    catch (const std::logic_error& e)
    {
        EXPECT_NE(std::string(e.what()).find("cannot be linearised"), std::string::npos) << e.what();
        std::printf("  [mixer] Linearise: %s\n", e.what());
    }
}

//! A density-dependent term with no response capability makes MakeResponseKernel THROW, naming it (ruling Q2) -- never a kernel that
//! silently drops a term.  A stub (no tResponse_HT) is the only case left: every molecular SCF term answers the face since the fitted
//! Hartree and the XC terms did (lane A 2026-12-19); it was the molecular LDA Hamiltonian in UTResponse until then.
TEST(Mixed, AHamiltonianWithATermThatCannotBeLinearisedRefusesItsKernelByName)
{
    Rig rig;
    rHamiltonianImp H(SpinGroup::UnPolarized);
    H.Add(static_cast<rDynamic_HF_HT*>(new StubHF(hmat_t<double>(rig.bs->GetNumFunctions()))));
    // ASKED FIRST (user ruling 2026-12-20, "Yes, add MissingδF_δD()"): the same walk names the term, its roles for a caller to decide
    // on and its own words for the report.
    const TermGaps gaps=H.MissingδF_δD();
    ASSERT_EQ(gaps.size(), 1u) << "exactly the stub cannot be linearised";
    EXPECT_EQ(gaps[0].roles, TermRoles(TermRole::Hartree)) << "the stub's own Role(): " << ToString(gaps[0].roles);
    EXPECT_EQ(Roles(gaps), TermRoles(TermRole::Hartree));
    EXPECT_NE(gaps[0].why.find("StubHF"), std::string::npos) << gaps[0].why;
    try
    {
        (void)H.MakeResponseKernel(rig.bs.get(), nullptr);
        FAIL() << "a term with no response face: MakeResponseKernel must throw";
    }
    catch (const std::logic_error& e)
    {
        const std::string what=e.what();
        EXPECT_NE(what.find("cannot be linearised"), std::string::npos) << what;
        EXPECT_NE(what.find("StubHF"), std::string::npos) << "the refusal must NAME the term: " << what;
    }
}
