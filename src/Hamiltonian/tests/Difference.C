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
    virtual std::string_view Name() const override {return "StubJ";}   //!< my canonical name (CLAUDE.md term naming)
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
        fb.reset(bs->CreateVxcFitBasisSet(&mol, BasisSet::VxcFit::Delta, {.quad=&quad}));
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

namespace
{
//! An S = 1 frame (Cholesky on the identity: V = 1, so the frame reads ΔH as it is) and a symmetric "density" for a fold test.
std::unique_ptr<LASolver<double>> UnitFrame(size_t n)
{
    std::unique_ptr<LASolver<double>> f(LASolver<double>::Factory(qchem::Cholesky, 0.0));
    hmat_t<double> S(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) S(i,j) = i==j ? 1.0 : 0.0;
    f->SetBasisOverlap(S);
    return f;
}
mat_t<double> Dens(size_t n, double seed)
{
    mat_t<double> D(n,n);
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) D(i,j)=std::cos(seed+0.4*(i+j));
    return D;
}
} //anon

TEST(ΔH, TheFoldReadsEachChannelAsTheAuditsDid)
{
    // In an S = 1 frame the fold's readings are plain matrix sums: compare them with those sums term by term (CleanCode D-TERMS-OMIT-HF
    // step 3c: MakeFold replaces the facades' FoldΔH).
    const auto d=Sample({TermRole::Kinetic, TermRole::Hartree}, 0.2)-Sample({TermRole::Hartree, TermRole::Kinetic}, 1.1);
    ASSERT_TRUE(d.IsOk()) << d.Error().details;
    const auto f0=UnitFrame(3), f1=UnitFrame(4);
    std::vector<ΔH<double>::ChannelContext> ctx(2);
    ctx[0].D=Dens(3, 0.1); ctx[0].weight=0.25; ctx[0].frame=f0.get();
    ctx[1].D=Dens(4, 0.9); ctx[1].weight=0.75; ctx[1].frame=f1.get();
    for (auto& c : ctx) { hmat_t<double> h(c.D.rows()); for (size_t i=0;i<h.rows();i++) for (size_t j=i;j<h.rows();j++) h(i,j)=c.D(i,j); c.Dframe=h; }
    const auto F=d->MakeFold(ctx);
    const auto M=d->MakeMaxAbs();
    ASSERT_EQ(F.terms.size(), M.size());
    // The blocks a − b, rebuilt here from the Sample recipe: term t of a has seed 0.2 + t; its role partner in b sits at the other index.
    const std::vector<double> seedA{0.2, 1.2}, seedB{2.1, 1.1};   // b = {Hartree (1.1), Kinetic (2.1)}: Kinetic's partner is b's term 1
    std::vector<hmat_t<double>> sum(2);
    for (size_t t=0;t<2;t++)
    {
        EXPECT_EQ(F.terms[t].maxAbs, M[t].maxAbs) << "the fold's largest element is MakeMaxAbs'";
        EXPECT_EQ(F.terms[t].block, M[t].block);
        ASSERT_EQ(F.terms[t].trDdH.size(), 2u) << "one trace per channel";
        double sNorm=0.0, fd=0.0;
        for (size_t c=0;c<2;c++)
        {
            const size_t n=3+c;
            const hmat_t<double> dh=Block(n, seedA[t]+0.5*c)-Block(n, seedB[t]+0.5*c);
            double tr=0.0;
            for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) tr+=ctx[c].D(i,j)*dh(j,i);
            EXPECT_NEAR(F.terms[t].trDdH[c], ctx[c].weight*tr, 1e-14*n*n);
            double f2=0.0; for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) f2+=dh(i,j)*dh(i,j);
            sNorm=std::max(sNorm, std::sqrt(f2));
            const mat_t<double> G(dh*(*ctx[c].Dframe)-(*ctx[c].Dframe)*dh);
            double g2=0.0; for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) g2+=G(i,j)*G(i,j);
            fd=std::max(fd, std::sqrt(g2));
            ASSERT_EQ(F.terms[t].fdΔByChannel.size(), 2u) << "one commutator per channel";
            EXPECT_NEAR(F.terms[t].fdΔByChannel[c], std::sqrt(g2), 1e-13) << "each channel's own reading, for a policy's weighting";
            if (t==0) sum[c]=dh; else sum[c]+=dh;
        }
        EXPECT_NEAR(F.terms[t].sNorm, sNorm, 1e-13) << "S = 1: the frame norm is the Frobenius norm";
        EXPECT_NEAR(F.terms[t].fdΔ,   fd,    1e-13);
    }
    double fdTotal=0.0;
    for (size_t c=0;c<2;c++)
    {
        const mat_t<double> G(sum[c]*(*ctx[c].Dframe)-(*ctx[c].Dframe)*sum[c]);
        double g2=0.0; for (size_t i=0;i<G.rows();i++) for (size_t j=0;j<G.columns();j++) g2+=G(i,j)*G(i,j);
        fdTotal=std::max(fdTotal, std::sqrt(g2));
        ASSERT_EQ(F.fdTotalByChannel.size(), 2u);
        EXPECT_NEAR(F.fdTotalByChannel[c], std::sqrt(g2), 1e-13);
    }
    EXPECT_NEAR(F.fdTotal, fdTotal, 1e-13);
}

TEST(ΔH, TheFoldRefusesAMismatchedContextAndANaN)
{
    const auto d=Sample({TermRole::Kinetic}, 0.2)-Sample({TermRole::Kinetic}, 0.7);
    ASSERT_TRUE(d.IsOk());
    const auto f0=UnitFrame(3), f1=UnitFrame(4);
    std::vector<ΔH<double>::ChannelContext> one(1);
    EXPECT_THROW(d->MakeFold(one), std::logic_error) << "one context per channel";
    std::vector<ΔH<double>::ChannelContext> ctx(2);
    ctx[0].D=Dens(4, 0.1); ctx[0].frame=f0.get();   // the wrong size for channel 0's 3-block
    ctx[1].D=Dens(4, 0.9); ctx[1].frame=f1.get();
    EXPECT_THROW(d->MakeFold(ctx), std::logic_error);
    ctx[0].D=Dens(3, 0.1);
    std::vector<TV::Term> nanTerm{{TermRole::Kinetic, "T", "Ek", 0.0, {Block(3, 0.2), Block(4, 0.7)}}};
    nanTerm[0].blocks[1](1,2)=std::numeric_limits<double>::quiet_NaN();
    const auto dn=TV({{Spin::None,0},{Spin::None,1}}, std::move(nanTerm))-Sample({TermRole::Kinetic}, 0.7);
    ASSERT_TRUE(dn.IsOk());
    EXPECT_THROW(dn->MakeFold(ctx), std::runtime_error) << "a NaN element is said, never read as 'identical'";
}

TEST(ΔH, AlongReadsEachTermOnEachDirectionAndBoundsItByTheSpectralNorm)
{
    const auto d=Sample({TermRole::Kinetic, TermRole::Hartree}, 0.4)-Sample({TermRole::Kinetic, TermRole::Hartree}, 1.7);
    ASSERT_TRUE(d.IsOk());
    // Channel 0: the unit vectors e0, e2 (so a reading is a diagonal element); channel 1: skipped.
    mat_t<double> U(3,2, 0.0); U(0,0)=1.0; U(2,1)=1.0;
    const auto A=d->MakeAlong({U, mat_t<double>(4,0)});
    ASSERT_EQ(A.size(), 2u);
    ASSERT_EQ(A[0].byTerm.size(), 2u);
    EXPECT_TRUE(A[1].byTerm.empty()) << "an empty direction set skips its channel";
    hmat_t<double> total(3);
    for (size_t i=0;i<3;i++) for (size_t j=i;j<3;j++) total(i,j)=0.0;
    for (size_t t=0;t<2;t++)
    {
        const hmat_t<double> dh=Block(3, 0.4+t)-Block(3, 1.7+t);
        total+=dh;
        EXPECT_NEAR(A[0].byTerm[0][t], dh(0,0), 1e-15);
        EXPECT_NEAR(A[0].byTerm[1][t], dh(2,2), 1e-15);
    }
    rvec_t e; mat_t<double> V; hmat_t<double> h=total; blazem::eigen(h, e, V);
    double norm2=0.0; for (size_t i=0;i<e.size();i++) norm2=std::max(norm2, std::fabs(e[i]));
    EXPECT_NEAR(A[0].spectralNorm, norm2, 1e-14);
    for (size_t k=0;k<2;k++) EXPECT_LE(std::fabs(A[0].byTerm[k][0]+A[0].byTerm[k][1]), norm2*(1.0+1e-14)) << "Weyl: no unit direction reads more";
    EXPECT_THROW(d->MakeAlong({U}), std::logic_error) << "one direction set per channel";
}

TEST(ΔH, EachReadingCarriesTheMagnitudeTheSumsMovedAsItsRoundoffScale)
{
    // Term 0 differs by one element and in energy; term 1 is bit-equal on both sides (a value no sum moved): scale 0.
    std::vector<TV::Term> at, bt;
    at.push_back({TermRole::Correlation, "xc", "Exc", -3.0, {Block(3, 0.1), Block(4, 0.2)}});
    at.push_back({TermRole::Kinetic,     "T",  "Ek",   5.0, {Block(3, 0.3), Block(4, 0.4)}});
    bt=at;
    bt[0].E=-3.5; bt[0].blocks[1](0,3)=7.0;   // |7| is the largest magnitude among the moved elements
    const auto d=TV({{Spin::None,0},{Spin::None,1}}, std::move(at))-TV({{Spin::None,0},{Spin::None,1}}, std::move(bt));
    ASSERT_TRUE(d.IsOk());
    const auto e=d->MakeΔE(); const auto m=d->MakeMaxAbs();
    EXPECT_EQ(e[0].scale, 3.5);  EXPECT_EQ(m[0].scale, 7.0);
    EXPECT_EQ(e[1].scale, 0.0);  EXPECT_EQ(m[1].scale, 0.0) << "a bit-equal term is no sum's roundoff";
    EXPECT_EQ(d->Without(TermRole::Correlation).MakeMaxAbs().at(0).scale, 0.0) << "Without keeps each term's own scale";
}

// THE ENERGY-ONLY SAMPLE (user ruling 2026-12-21, option C): TermEnergyValues / ΔE pair as TermValues / ΔH do, read the same energies, and
// have no block face at all -- a client that sampled energies cannot ask for a block, and the compiler says so.
namespace
{
template <class D> concept HasBlockFace = requires(const D& d) { d.MakeMaxAbs(); };
static_assert( HasBlockFace<ΔH<double>>, "ΔH reads blocks");
static_assert(!HasBlockFace<ΔE>,         "ΔE has no block face: an energy-only sample built none");

TermEnergyValues Energies(const std::vector<TermRoles>& roles, double seed)
{
    std::vector<TermEnergyValues::Term> terms;
    for (size_t t=0;t<roles.size();t++) terms.push_back({roles[t], "term "+ToString(roles[t]), "E"+std::to_string(t), seed+double(t)});
    return TermEnergyValues(std::move(terms));
}
} //anon

TEST(ΔE, EnergiesPairByRoleRefuseAnUnpairedTermAndFilterByRole)
{
    const TermEnergyValues a=Energies({TermRole::Kinetic, TermRole::ElectronNuclear, TermRole::ElectronNuclear, TermRole::Hartree}, 0.0);
    // b: the same roles in another order, the two ElectronNuclear terms in their own order.
    std::vector<TermEnergyValues::Term> bt{{TermRole::Hartree, "J", "Eee", 10.0}, {TermRole::ElectronNuclear, "PP0", "Een", 11.0},
                                           {TermRole::Kinetic, "T", "Ek", 12.0}, {TermRole::ElectronNuclear, "PP1", "Een", 13.0}};
    const auto d=a-TermEnergyValues(std::move(bt));
    ASSERT_TRUE(d.IsOk()) << d.Error().details;
    const auto e=d->MakeΔE();
    ASSERT_EQ(e.size(), 4u);
    EXPECT_EQ(e[0].ΔE, 0.0-12.0); EXPECT_EQ(e[1].ΔE, 1.0-11.0); EXPECT_EQ(e[2].ΔE, 2.0-13.0); EXPECT_EQ(e[3].ΔE, 3.0-10.0);
    EXPECT_EQ(e[2].E, 2.0) << "E is the first operand's";
    EXPECT_EQ(e[3].scale, 10.0) << "the larger |E| of the two sides";
    EXPECT_EQ(d->MakeTotalΔE(), e[0].ΔE+e[1].ΔE+e[2].ΔE+e[3].ΔE);
    EXPECT_EQ(d->Restricted(TermRole::Hartree).GetNumTerms(), 1u);
    EXPECT_EQ(d->Restricted(TermRole::Hartree).MakeTotalΔE(), 3.0-10.0);
    EXPECT_EQ(d->Without(TermRole::ElectronNuclear).GetNumTerms(), 2u);
    const auto self=a-a;
    ASSERT_TRUE(self.IsOk());
    for (const auto& t : self->MakeΔE()) { EXPECT_EQ(t.ΔE, 0.0); EXPECT_EQ(t.scale, 0.0) << "bit-equal: no sum moved"; }
    const auto refused=a-Energies({TermRole::Kinetic, TermRole::Hartree}, 0.0);
    ASSERT_FALSE(refused.IsOk());
    EXPECT_NE(refused.Error().details.find("ElectronNuclear"), std::string::npos) << refused.Error().details;
    EXPECT_THROW(TermEnergyValues({{TermRoles{}, "nobody", "", 1.0}}), std::logic_error) << "a term with no role";
}

TEST(ΔE, AHamiltoniansEnergySampleReadsTheSameEnergiesAsItsFullSampleAndNeedsNoCompositeBasis)
{
    WaterRig rig;
    const auto cd=rig.Density();
    const size_t n=rig.block->GetNumFunctions();
    qchem::tests::pw::OneBlockBS<double> one(rig.block);
    const hmat_t<double> J=Block(n, 0.9), zero=blazem::zeroH<double>(n);
    const auto H=rig.Ham(true, J), H0=rig.Ham(true, zero);
    // The full samples' ΔH and the energy samples' ΔE agree term for term, bit for bit (one energy walk).
    const auto dh=H->RefreshFor(&one, cd.get()).MakeTermValues()-H0->RefreshFor(&one, cd.get()).MakeTermValues();
    const auto de=H->RefreshFor(&one, cd.get()).MakeTermEnergyValues()-H0->RefreshFor(&one, cd.get()).MakeTermEnergyValues();
    ASSERT_TRUE(dh.IsOk()) << dh.Error().details;
    ASSERT_TRUE(de.IsOk()) << de.Error().details;
    const auto a=dh->MakeΔE(), b=de->MakeΔE();
    ASSERT_EQ(a.size(), b.size());
    for (size_t t=0;t<a.size();t++)
    {
        EXPECT_EQ(a[t].roles, b[t].roles);
        EXPECT_EQ(a[t].label, b[t].label);
        EXPECT_EQ(a[t].E, b[t].E) << a[t].label;
        EXPECT_EQ(a[t].ΔE, b[t].ΔE) << a[t].label;
    }
    // No composite basis: the energy sample needs none (MakeTermValues refuses), and its energies sum to the total.
    const auto Hxc=rig.Ham(false);
    const rHamiltonianAt at=Hxc->RefreshFor(nullptr, cd.get());
    EXPECT_THROW(at.MakeTermValues(), std::logic_error);
    const auto self=at.MakeTermEnergyValues()-at.MakeTermEnergyValues();
    ASSERT_TRUE(self.IsOk()) << self.Error().details;
    ASSERT_EQ(self->GetNumTerms(), 1u);
    EXPECT_NEAR(self->MakeΔE()[0].E, at.GetTotalEnergy().GetTotalEnergy(), 1e-12);
}
