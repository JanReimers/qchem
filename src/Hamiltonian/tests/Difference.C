// File: src/Hamiltonian/tests/Difference.C  ΔH = H₁[D] − H₂[D] (CleanCode D-TERMS-OMIT-HF step 3b; user rulings 2026-12-20): the pairing by
// role, the refusals, the readings, ΔH − ΔH, and a real Hamiltonian's sample against its own summed answers.
//
// Hand-built samples carry the algebra (a sample is a value: a test may build one); a molecular Hamiltonian (the PBE GGA term on water
// DZVP plus a whole-system stub) checks MakeTermValues: its blocks sum to MakeMatrix and its energies to GetTotalEnergy, HF term included.
#include <cmath>
#include <limits>
#include <memory>
#include <gtest/gtest.h>
import qchem.Hamiltonian.Difference;
import qchem.Hamiltonian;
import qchem.Hamiltonian.Internal.Hamiltonian;     // rHamiltonianImp: a Hamiltonian built from chosen terms (tests may import internals)
import qchem.Hamiltonian.Internal.Vxc_DFT_GGA;
import qchem.Hamiltonian.Internal.GGAFunctional;
import qchem.Hamiltonian.Internal.Libxc_GGA;
import qchem.Hamiltonian.Types;
import qchem.Energy;
import qchem.ChargeDensity;
import qchem.ChargeDensity.DensitySampler;
import qchem.ChargeDensity.Factory;
import qchem.BasisSet;
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.Tests.PW_Fields;                       // OneBlockBS: a one-block whole basis for the refresh
import qchem.Mesh;
import qchem.Structure;
import qchem.Structure.MeshFactory;
import qchem.Symmetry.Irrep;
import qchem.Types;
import qchem.Blaze;
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
using namespace qchem;
using namespace qchem::Hamiltonian;

namespace
{
using TV=TermValues<double>;
hmat_t<double> Block(size_t n, double seed)
{
    hmat_t<double> h(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) h(i,j)=std::sin(seed+0.7*i+1.3*j);
    return h;
}
//! A sample of terms with roles \a roles, energies seed + t, blocks Block(n, seed + t) on two channels (spin None, blocks 0 and 1).
TV Sample(const std::vector<TermRoles>& roles, double seed, size_t n=3)
{
    std::vector<TV::Term> terms;
    for (size_t t=0;t<roles.size();t++)
        terms.push_back({roles[t], "term "+ToString(roles[t]), "E"+std::to_string(t), seed+double(t), {Block(n, seed+t), Block(n+1, seed+t+0.5)}});
    return TV({{Spin::None,0},{Spin::None,1}}, std::move(terms));
}
double MaxAbs(const hmat_t<double>& a)
{
    double m=0.0;
    for (size_t i=0;i<a.rows();i++) for (size_t j=i;j<a.columns();j++) m=NanMax(m, std::fabs(a(i,j)));
    return m;
}
} //anon

TEST(ΔH, ASampleMinusItselfIsExactlyZero)
{
    const TV a=Sample({TermRole::Kinetic, TermRole::Hartree, {TermRole::Exchange, TermRole::Correlation}}, 0.3);
    const auto d=a-a;
    ASSERT_TRUE(d.IsOk()) << d.Error().details;
    EXPECT_EQ(d->GetNumTerms(), 3u);
    EXPECT_EQ(d->MakeTotalΔE(), 0.0);
    for (const auto& t : d->MakeΔE())    EXPECT_EQ(t.ΔE, 0.0)     << t.label;
    for (const auto& t : d->MakeMaxAbs()) EXPECT_EQ(t.maxAbs, 0.0) << t.label;
}

TEST(ΔH, TermsPairByRoleNotByPosition)
{
    // b lists the same terms in another order; two terms share a role set (the two local-PP halves) and pair in their own order.
    const TV a=Sample({TermRole::Kinetic, TermRole::ElectronNuclear, TermRole::ElectronNuclear, TermRole::Hartree}, 0.0);
    std::vector<TV::Term> bt;
    bt.push_back({TermRole::Hartree,         "J",   "Eee", 10.0, {Block(3, 3.0), Block(4, 3.5)}});
    bt.push_back({TermRole::ElectronNuclear, "PP0", "Een", 11.0, {Block(3, 1.0), Block(4, 1.5)}});
    bt.push_back({TermRole::Kinetic,         "T",   "Ek",  12.0, {Block(3, 0.0), Block(4, 0.5)}});
    bt.push_back({TermRole::ElectronNuclear, "PP1", "Een", 13.0, {Block(3, 2.0), Block(4, 2.5)}});
    const auto d=a-TV({{Spin::None,0},{Spin::None,1}}, std::move(bt));
    ASSERT_TRUE(d.IsOk()) << d.Error().details;
    const auto dE=d->MakeΔE();
    ASSERT_EQ(dE.size(), 4u);
    EXPECT_EQ(dE[0].ΔE, 0.0-12.0) << "Kinetic with Kinetic";
    EXPECT_EQ(dE[1].ΔE, 1.0-11.0) << "the first ElectronNuclear with the first";
    EXPECT_EQ(dE[2].ΔE, 2.0-13.0) << "the second with the second";
    EXPECT_EQ(dE[3].ΔE, 3.0-10.0) << "Hartree with Hartree";
    for (const auto& t : d->MakeMaxAbs()) EXPECT_EQ(t.maxAbs, 0.0) << t.label << ": the blocks were built to pair";
    EXPECT_EQ(dE[0].E, 0.0) << "E is the first operand's own energy";
}

TEST(ΔH, AnUnpairedTermOrAnotherLayoutIsARefusalNamingIt)
{
    const TV a=Sample({TermRole::Kinetic, TermRole::Hartree, TermRole::Exchange}, 0.0);
    const TV b=Sample({TermRole::Kinetic, TermRole::Hartree, {TermRole::Exchange, TermRole::Correlation}}, 0.0);
    const auto d=a-b;
    ASSERT_FALSE(d.IsOk());
    EXPECT_NE(d.Error().details.find("{Exchange}"),              std::string::npos) << d.Error().details;
    EXPECT_NE(d.Error().details.find("{Exchange, Correlation}"), std::string::npos) << d.Error().details;
    const auto other=a-Sample({TermRole::Kinetic, TermRole::Hartree, TermRole::Exchange}, 0.0, 4);
    ASSERT_FALSE(other.IsOk()) << "another block size is not one index space";
    EXPECT_NE(other.Error().details.find("not one index space"), std::string::npos) << other.Error().details;
}

TEST(ΔH, TheDifferenceOfTwoDifferencesFromOneSampleIsTheDirectDifference)
{
    const std::vector<TermRoles> roles{TermRole::Kinetic, TermRole::Hartree, TermRole::Exchange};
    const TV A=Sample(roles, 0.0), B=Sample(roles, 0.4), C=Sample(roles, 1.1);
    const auto AB=A-B, AC=A-C, CB=C-B;
    ASSERT_TRUE(AB.IsOk() && AC.IsOk() && CB.IsOk());
    const auto d=*AB-*AC;   // (A − B) − (A − C) = C − B
    ASSERT_TRUE(d.IsOk()) << d.Error().details;
    const auto want=CB->MakeΔE(), got=d->MakeΔE();
    ASSERT_EQ(got.size(), want.size());
    for (size_t t=0;t<got.size();t++)
    {
        EXPECT_NEAR(got[t].ΔE, want[t].ΔE, 1e-15) << t;
        EXPECT_NEAR(got[t].E,  want[t].E,  1e-15) << t << ": E is the new first operand's (C's) own energy";
    }
    const auto mGot=d->MakeMaxAbs(), mWant=CB->MakeMaxAbs();
    for (size_t t=0;t<got.size();t++) EXPECT_NEAR(mGot[t].maxAbs, mWant[t].maxAbs, 1e-15) << t;
    const auto BA=B-A;
    ASSERT_TRUE(BA.IsOk());
    const auto refused=*AB-*BA;
    ASSERT_FALSE(refused.IsOk()) << "two differences with different first operands";
    EXPECT_NE(refused.Error().details.find("first operand"), std::string::npos) << refused.Error().details;
    const auto restricted=AB->Restricted(TermRole::Hartree)-*AC;
    EXPECT_FALSE(restricted.IsOk()) << "one first operand, but other terms";
}

TEST(ΔH, RestrictedAndWithoutChooseTermsByRole)
{
    const TV A=Sample({TermRole::Kinetic, TermRole::Hartree, {TermRole::Exchange, TermRole::Correlation}}, 0.0);
    const TV B=Sample({TermRole::Kinetic, TermRole::Hartree, {TermRole::Exchange, TermRole::Correlation}}, 0.25);
    const auto d=A-B;
    ASSERT_TRUE(d.IsOk());
    const auto j=d->Restricted(TermRole::Hartree);
    ASSERT_EQ(j.GetNumTerms(), 1u);
    EXPECT_EQ(j.MakeΔE()[0].roles, TermRoles(TermRole::Hartree));
    const auto noJ=d->Without(TermRole::Hartree);
    ASSERT_EQ(noJ.GetNumTerms(), 2u);
    EXPECT_NEAR(j.MakeTotalΔE()+noJ.MakeTotalΔE(), d->MakeTotalΔE(), 1e-15);
    EXPECT_EQ(d->Restricted(TermRole::Correlation).GetNumTerms(), 1u) << "a term playing several roles is found by each";
}

TEST(ΔH, ANaNInABlockIsTheLargestElement)
{
    std::vector<TV::Term> at{{TermRole::Hartree, "J", "Eee", 0.0, {Block(3,0.0), Block(4,0.5)}}};
    std::vector<TV::Term> bt{{TermRole::Hartree, "J", "Eee", 0.0, {Block(3,0.0), Block(4,0.5)}}};
    at[0].blocks[1](2,3)=std::numeric_limits<double>::quiet_NaN();
    const auto d=TV({{Spin::None,0},{Spin::None,1}}, std::move(at))-TV({{Spin::None,0},{Spin::None,1}}, std::move(bt));
    ASSERT_TRUE(d.IsOk());
    const auto m=d->MakeMaxAbs()[0];
    EXPECT_TRUE(std::isnan(m.maxAbs)) << "a max that drops a NaN hides a broken term";
    EXPECT_EQ(m.block, 1u); EXPECT_EQ(m.i, 2u); EXPECT_EQ(m.j, 3u);
}

// ---- a real Hamiltonian's sample -------------------------------------------------------------------------------------------------------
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
//! A whole-system term with a fixed matrix and E = 1.25 under "Eee": the HF family's plumbing without ERIs.
class StubJ : public virtual rDynamic_HF_HT
{
public:
    explicit StubJ(hmat_t<double> M) : itsM(std::move(M)) {}
    virtual ReadOnly<hmat_t<double>> GetMatrix(const robs_t*, const Spin&, DensityID, const rbs_t* whole) const override
    {
        if (!whole) throw std::logic_error("StubJ: no whole basis");
        return ReadOnly<hmat_t<double>>(hmat_t<double>(itsM));
    }
    virtual void RefreshForDensity(const rbs_t*, const ρ*) const override {}
    virtual void GetEnergy(EnergyBreakdown& e, const rDM_CD*) const override {e.Add("Eee", 1.25, EnergyRole::Potential, 2.5);}
    virtual std::ostream& Write(std::ostream& os) const override {return os << "StubJ";}
    virtual TermRoles     Role() const override {return TermRole::Hartree;}
private:
    hmat_t<double> itsM;
};
struct WaterRig
{
    Molecule                                         mol=H2O();
    std::unique_ptr<BasisSet::Real_BS>               bs;
    const BasisSet::Orbital_1E_IBS<double>*          block=nullptr;
    std::shared_ptr<const ChargeDensity::tDensityGradientSampler<double>> sampler;
    std::shared_ptr<const CompositeGGAFunctional>    pbe;
    std::shared_ptr<const BasisSet::rFIT_SF_ABS>     fb;
    WaterRig()
    {
        bs.reset(BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::DZVP, &mol,
                                             BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
        block=dynamic_cast<const BasisSet::Orbital_1E_IBS<double>*>((*bs)[0]);
        const qcMesh::MeshParams mp{.radial=qcMesh::RadialKind::MHL, .nRadial=40, .mhl_m=3, .mhl_alpha=2.0,
                                    .angular=qcMesh::AngularKind::Lebedev, .angularDegree=17, .beckeOrder=2};
        BasisSet::FitQuadrature quad=MakeMeshMaker(mol)->Make(mp, qcMesh::NoSymmetry());
        fb.reset(bs->CreateVxcFitBasisSet(&mol, BasisSet::VxcFit::Delta, &quad));
        sampler=ChargeDensity::MakeDensityGradientSampler(fb, quad);
        pbe=std::make_shared<const CompositeGGAFunctional>(std::vector<std::shared_ptr<const GGAFunctional>>{
            std::make_shared<const Libxc_GGA>(101), std::make_shared<const Libxc_GGA>(130)});   // GGA_X_PBE + GGA_C_PBE
    }
    //! The PBE XC term, plus (\a withJ) the whole-system stub with matrix \a J.
    std::unique_ptr<rHamiltonianImp> Ham(bool withJ, const hmat_t<double>& J=hmat_t<double>()) const
    {
        auto H=std::make_unique<rHamiltonianImp>(SpinGroup::UnPolarized);
        H->Add(static_cast<rDynamic_HT*>(new tVxc_DFT_GGA<double>(pbe, sampler, SpinGroup::UnPolarized)));
        if (withJ) H->Add(static_cast<rDynamic_HF_HT*>(new StubJ(J)));
        return H;
    }
    std::unique_ptr<ChargeDensity::tDM_CD<double>> Density() const
    {
        const size_t n=block->GetNumFunctions();
        hmat_t<double> D(n);
        for (size_t i=0;i<n;i++) for (size_t j=0;j<=i;j++)
        {
            double s=0.0;
            for (size_t m=0;m<5;m++) s+=std::sin(0.5+1.1*i+0.7*m)*std::sin(0.5+1.1*j+0.7*m);
            D(i,j)=2.0*s/double(n);
        }
        return std::unique_ptr<ChargeDensity::tDM_CD<double>>(ChargeDensity::IrrepCD_Factory<double>(D, block, bs->GetOverlap().Of<double>()[SpatialIrrep(block->GetSymt())], bs->GetIrreps(Spin::None)[0], qchem::ChargeDensity::RhoRoute::PivotedCholesky));
    }
};
} //anon

TEST(ΔH, AHamiltoniansSampleHoldsEveryTermsOwnEnergyAndBlockHFTermIncluded)
{
    WaterRig rig;
    const auto cd=rig.Density();
    const size_t n=rig.block->GetNumFunctions();
    qchem::tests::pw::OneBlockBS<double> one(rig.block);
    const hmat_t<double> J=Block(n, 0.9), zero=blazem::zeroH<double>(n);
    const auto H=rig.Ham(true, J);
    const rHamiltonianAt at=H->RefreshFor(&one, cd.get());
    const TV s=at.MakeTermValues();
    // The roles and energies: PBE's XC term plays its functional's roles, and the terms' energies sum to the total.
    const auto self=s-s;
    ASSERT_TRUE(self.IsOk()) << self.Error().details;
    ASSERT_EQ(self->GetNumTerms(), 2u) << "the XC term and the whole-system term";
    const auto dE=self->MakeΔE();
    EXPECT_EQ(dE[0].roles, (TermRoles{TermRole::Exchange, TermRole::Correlation}));
    EXPECT_EQ(dE[1].roles, TermRoles(TermRole::Hartree));
    double sumE=0.0;
    for (const auto& t : dE) sumE+=t.E;
    EXPECT_NEAR(sumE, at.GetTotalEnergy().GetTotalEnergy(), 1e-12) << "the terms' energies sum to the total";
    // The blocks: against the same recipe with a ZERO whole-system matrix, the XC term differs by nothing and the HF term by exactly J,
    // so the sample holds the HF term's own block (read through the whole basis the refresh latched).
    const auto d=s-rig.Ham(true, zero)->RefreshFor(&one, cd.get()).MakeTermValues();
    ASSERT_TRUE(d.IsOk()) << d.Error().details;
    const auto m=d->MakeMaxAbs();
    EXPECT_LT(m[0].maxAbs, 1e-13) << "the XC term: one recipe, one D";
    EXPECT_EQ(m[1].maxAbs, MaxAbs(J)) << "the HF term's block is its own";
    EXPECT_EQ(d->MakeΔE()[1].ΔE, 0.0) << "the stub's energy does not read its matrix";
    // A Hamiltonian without the whole-system term does not pair, and the refusal names the term.
    const auto refused=s-rig.Ham(false)->RefreshFor(&one, cd.get()).MakeTermValues();
    ASSERT_FALSE(refused.IsOk());
    EXPECT_NE(refused.Error().details.find("StubJ"), std::string::npos) << refused.Error().details;
    // And the hub's Fock is the sum of the terms the sample holds: F(XC + J) − F(XC) = J.
    hmat_t<double> diff=at.MakeMatrix(rig.block, Spin::None);
    diff-=rig.Ham(false)->RefreshFor(&one, cd.get()).MakeMatrix(rig.block, Spin::None);
    diff-=J;
    EXPECT_LT(MaxAbs(diff), 1e-13);
}
