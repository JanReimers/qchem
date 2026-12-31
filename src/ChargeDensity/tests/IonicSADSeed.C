// File: src/ChargeDensity/tests/IonicSADSeed.C  IonicSAD targets are per SITE (OpenWork §3, 2026-10-26).
//
// A mixed-valence cell keeps each atom's own charge state.  The instrument is an Mn3O4-like box (3 Mn + 4 O, no
// symmetry needed): 8 electrons leave three equivalent-capacity Mn, so the tie-break gives Mn3+ Mn3+ Mn2+ -- two
// charge states of ONE element.  The per-species map this replaced kept only the LAST Mn's target (Mn2+ for all
// three: a seed 2 electrons heavy).
#include "gtest/gtest.h"
#include <memory>
#include <vector>
#include <numeric>
#include <algorithm>
#include <complex>
#include <cmath>
#include <string>

import qchem.ChargeDensity.Seed;            // IonicSADTargets, MagneticDecoration
import qchem.ChargeDensity.SeedCD;          // SeedCD, PolarizedSeedCD
import qchem.ChargeDensity.AtomicDensity;   // HasAtomicSpinPair, GetAtomicDensity
import qchem.ChargeDensity.NumericCD;       // NumericCD (the hand-gradient audit; the SAD seed's own grid)
import qchem.Fitting.CoulombOperator;       // MakeDunlapDensityFitter / MakeDeltaDensityFitter (the seed's Coulomb projections)
import qchem.BasisSet.CoulombDeltaFit_IBS;  // the δ Coulomb fit basis
import qchem.Mesh.CoulombOperator;          // MakeDirectSumCoulomb
import qchem.Symmetry.Factory;   // UnitFactory: the label of no symmetry
import qchem.ScalarFunction;
import qchem.BasisSet.Lattice.BasisSet;     // BasisSet::Lattice::Factory(PW)
import qchem.Lattice_3D;
import qchem.UnitCell;
import qchem.Mesh;
import qchem.MeshFactory;        // StructureMeshMaker (the SAD seed's mesh, built over its molecule)
import qchem.Types;
import qchem.Structure;                     // Molecule, Site (the SAD seed's charge gate)
import qchem.Symmetry.Spin;                 // Spin::Up / Down (a channel seed, the SeedSpins gate)
import qchem.ElectronConfiguration.Molecule;  // Molecule_EC
import qchem.BasisSet.Gaussian.Point.Factory; // Gaussian::Factory (the block the seed is built against)
import qchem.Parallel;                      // ScopedWorkerThreads
import qchem.VectorFunction;                // a fit basis as functions of position
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)

using namespace qchem;
using namespace qchem::ChargeDensity;

namespace
{
const rvec3_t kMn[3]={{0.1,0.1,0.1},{0.45,0.15,0.2},{0.2,0.5,0.6}};
const rvec3_t kO [4]={{0.3,0.3,0.1},{0.6,0.4,0.3},{0.1,0.7,0.35},{0.7,0.75,0.8}};

std::shared_ptr<UnitCell> Cell(bool mn[3], bool withO)
{
    auto c=std::make_shared<UnitCell>(12.0);
    for (int i=0;i<3;i++) if (mn[i]) c->AddAtom(25, kMn[i]);
    if (withO) for (const auto& r : kO) c->AddAtom(8, r);
    return c;
}

struct Box   // the cell + the cheapest PW block for a seed's density-fit basis
{
    std::shared_ptr<UnitCell> cell;
    Lattice_3D lat;
    std::shared_ptr<const Structure> st;
    std::unique_ptr<BasisSet::Complex_BS> bs;
    std::shared_ptr<const BasisSet::cFIT_CD_ABS> fitCD;
    explicit Box(std::shared_ptr<UnitCell> c) : cell(c), lat(*c, ivec3_t(1,1,1)), st(lat.GetStructure())
        , bs(BasisSet::Lattice::Factory(BasisSet::Lattice::Type::PW, lat, /*Ecut*/2.0, std::make_shared<qcMesh::RasterGridRegistry>()))
        , fitCD(qchem::BasisSet::RequireDFT(&*bs, "test").CreateCDFitBasisSet(st.get(), {})) {}
};

// The seeds' PP variant: the library holds Mn q7 AND q15, so an unkeyed neutral-Mn lookup is ambiguous (it throws).
const SeedKey kMnQ7("LDA", {{25,7}});
//! The molecular SAD seed's own quadrature: the molecular entry rung (80 / 29).
const qcMesh::MeshParams kSeedMesh{.radial=qcMesh::RadialKind::MHL, .nRadial=80, .mhl_m=3, .mhl_alpha=2.0,
                                   .angular=qcMesh::AngularKind::Lebedev, .angularDegree=29, .beckeOrder=2};
int NeutralNval(int Z) { return (int)std::lround(GetAtomicDensity(Z,"LDA","atomic_valence_densities.json",-1,kMnQ7.Q(Z)).Charge()); }
}

TEST(IonicSADSeed, TargetsArePerSiteAndConserveTheCellCharge)
{
    bool all[3]={true,true,true};
    Box box(Cell(all,true));
    const std::vector<int> t=IonicSADTargets(box.st.get(), kMnQ7);
    ASSERT_EQ(t.size(), 7u) << "one target per atom, in atom order";
    const int nMn=NeutralNval(25), nO=NeutralNval(8);
    EXPECT_EQ(std::accumulate(t.begin(),t.end(),0), 3*nMn+4*nO) << "the formal charges conserve charge, site by site";
    for (int i=3;i<7;i++) EXPECT_EQ(t[i], 8) << "O2-";
    std::vector<int> mn(t.begin(), t.begin()+3); std::sort(mn.begin(), mn.end());
    EXPECT_EQ(mn, (std::vector<int>{nMn-3, nMn-3, nMn-2})) << "Mn3+ Mn3+ Mn2+: two charge states of one element";
}

// A STATED charge order (SeedKey::siteCharges, from SolidCalcOptions::siteCharges) replaces the tie-break: the derived order puts
// the box's Mn2+ on the LAST equivalent-capacity Mn (atom index decides); stating it on the FIRST moves it there, and the
// decoration follows the targets it is handed.
TEST(IonicSADSeed, AStatedChargeOrderReplacesTheTieBreak)
{
    bool all[3]={true,true,true};
    Box box(Cell(all,true));
    const int nMn=NeutralNval(25);
    const std::vector<int> derived=IonicSADTargets(box.st.get(), kMnQ7);
    SeedKey key=kMnQ7; key.siteCharges={2,3,3,-2,-2,-2,-2};
    const std::vector<int> t=IonicSADTargets(box.st.get(), key);
    EXPECT_EQ(t, (std::vector<int>{nMn-2, nMn-3, nMn-3, 8, 8, 8, 8})) << "each site takes its STATED charge";
    EXPECT_NE(t, derived) << "the derived order put Mn2+ elsewhere -- else this test states nothing";
    EXPECT_EQ(std::accumulate(t.begin(),t.end(),0), std::accumulate(derived.begin(),derived.end(),0)) << "the same cell charge";
}

TEST(IonicSADSeed, TheDecorationReadsEachSitesOwnTarget)
{
    bool all[3]={true,true,true};
    Box box(Cell(all,true));
    const std::vector<int> t=IonicSADTargets(box.st.get(), kMnQ7);
    const std::vector<int> s=MagneticDecoration(box.st.get(), kMnQ7, t);
    ASSERT_EQ(s.size(), t.size());
    const int Z[7]={25,25,25,8,8,8,8};
    for (size_t i=0;i<t.size();i++)
        EXPECT_EQ(std::abs(s[i]), (t[i]>0 && HasAtomicSpinPair(Z[i],"LDA","atomic_valence_densities.json",t[i])) ? 1 : 0) << "site " << i;
}

// ONE SOURCE FOR THE MAGNETIC ORDERING (OpenWork §3 "One magnetic ordering has TWO sources of truth", 2026-11-12): a STATED
// siteSpins (SeedKey::siteSpins) is the seed's ordering.  On a cell WITHOUT atom spins it must seed exactly what the same cell
// WITH the matching atom flips seeds -- channel by channel, to roundoff -- where it once seeded every site +m (and the imposed
// AFM group then projected the moment to zero).  A stated 0 is a site without a moment: its two channels are alike.
TEST(SeedSpins, AStatedOrderingOnASpinlessCellSeedsWhatTheStructuresFlipsSeed)
{
    ASSERT_TRUE(HasAtomicSpinPair(25,"LDA","atomic_valence_densities.json",NeutralNval(25),7)) << "else no site carries a moment";
    auto build=[](bool flips)
    {
        auto c=std::make_shared<UnitCell>(12.0);
        for (int i=0;i<3;i++) c->AddAtom(25, kMn[i], flips && i==1);   // Mn1 on the -m sublattice
        for (const auto& r : kO) c->AddAtom(8, r);
        return c;
    };
    Box flipped(build(true)), spinless(build(false));
    // Neutral O (2p4) carries a Hund pair too, so the structure's default seeds it +m: the stated twin says +1 there.
    SeedKey stated=kMnQ7; stated.siteSpins={+1,-1,+1,+1,+1,+1,+1};
    SeedKey none=kMnQ7;   none.siteSpins={0,0,0,0,0,0,0};
    auto rhoOf=[&](const Box& b, const SeedKey& k, Spin ch)
    {
        SeedCD seed(b.fitCD, b.lat.GetUnitCell(), k, {}, ch);
        return dynamic_cast<const BasisSet::AnalyticFourier&>(seed).FourierComponents();
    };
    auto maxDiff=[](const auto& a, const auto& b, double& scale)
    {
        double d=0; scale=0;
        for (const auto& [dm,v] : a)
        {
            const auto it=b.find(dm);
            d=qchem::NanMax(d, std::abs(v-(it==b.end() ? dcmplx(0) : it->second))); scale=qchem::NanMax(scale, std::abs(v));
        }
        return d;
    };
    for (Spin ch : {Spin::Up, Spin::Down})
    {
        double scale=0;
        EXPECT_LT(maxDiff(rhoOf(spinless,stated,ch), rhoOf(flipped,kMnQ7,ch), scale), 1e-12*scale)
            << "the stated ordering on a spinless cell seeds the flipped cell's channel";
        EXPECT_GT(maxDiff(rhoOf(spinless,kMnQ7,ch), rhoOf(flipped,kMnQ7,ch), scale), 1e-3*scale)
            << "unstated, the spinless cell seeds a DIFFERENT (all +m) ordering -- else this test states nothing";
    }
    double scale=0;
    EXPECT_LT(maxDiff(rhoOf(spinless,none,Spin::Up), rhoOf(spinless,none,Spin::Down), scale), 1e-12*scale)
        << "a stated 0 on every site: no moment anywhere, up == down";
}

// The seed carries each site's own charge, and its G-space assembly (one sweep per charge-state rank) equals the
// SUM of two seeds each holding one charge state: the per-rank sub-cells neither drop nor double an atom.
TEST(IonicSADSeed, AMixedValenceSeedIsTheSumOfItsChargeStates)
{
    bool all[3]={true,true,true};
    Box box(Cell(all,true));
    const std::vector<int> t=IonicSADTargets(box.st.get(), kMnQ7);
    for (bool polarized : {false,true})
    {
        std::unique_ptr<ρ> full;
        if (polarized) full=std::make_unique<PolarizedSeedCD>(box.fitCD, box.lat.GetUnitCell(), kMnQ7, t);
        else           full=std::make_unique<SeedCD>(box.fitCD, box.lat.GetUnitCell(), kMnQ7, t);
        // The library radials integrate to their charge state only to ~1e-2 (the diffuse O2- entry: measured 45.016
        // for 45); the per-species map was 2 e heavy, so 0.05 still separates the two by 40x.
        EXPECT_NEAR(full->GetTotalCharge(), std::accumulate(t.begin(),t.end(),0), 0.05)
            << "the seed integrates to the sum of the SITE targets (per species: 2 e heavy)";

        // Split by Mn charge state: part A = the Mn at t[0]'s state + all O, part B = the other Mn.
        bool inA[3], inB[3]; std::vector<int> tA, tB;
        for (int i=0;i<3;i++) { inA[i]=(t[i]==t[0]); inB[i]=!inA[i]; }
        for (int i=0;i<3;i++) if (inA[i]) tA.push_back(t[i]);
        for (int i=3;i<7;i++) tA.push_back(t[i]);
        for (int i=0;i<3;i++) if (inB[i]) tB.push_back(t[i]);
        ASSERT_FALSE(tB.empty());
        auto cA=Cell(inA,true), cB=Cell(inB,false);
        auto seed=[&](const UnitCell* c, const std::vector<int>& tt)->std::unique_ptr<ρ>
        {
            if (polarized) return std::make_unique<PolarizedSeedCD>(box.fitCD, *c, kMnQ7, tt);
            return std::make_unique<SeedCD>(box.fitCD, *c, kMnQ7, tt);
        };
        auto sA=seed(cA.get(), tA), sB=seed(cB.get(), tB);
        EXPECT_NEAR(full->GetTotalCharge(), sA->GetTotalCharge()+sB->GetTotalCharge(), 1e-10);

        auto* fF=dynamic_cast<const BasisSet::AnalyticFourier*>(full.get());   // a seed's own Fourier components
        auto* fA=dynamic_cast<const BasisSet::AnalyticFourier*>(sA.get());
        auto* fB=dynamic_cast<const BasisSet::AnalyticFourier*>(sB.get());
        ASSERT_TRUE(fF && fA && fB);
        auto rF=fF->FourierComponents(), rA=fA->FourierComponents(), rB=fB->FourierComponents();
        ASSERT_GT(rF.size(), 1u);
        double maxErr=0, maxRho=0;
        for (const auto& [dm,v] : rF)
        {
            dcmplx sum=0; if (auto it=rA.find(dm); it!=rA.end()) sum+=it->second; if (auto it=rB.find(dm); it!=rB.end()) sum+=it->second;
            maxErr=qchem::NanMax(maxErr, std::abs(v-sum)); maxRho=qchem::NanMax(maxRho, std::abs(v));
        }
        EXPECT_LT(maxErr, 1e-12*maxRho) << (polarized ? "polarized" : "total") << " seed: rho~(G) = rho~_A(G) + rho~_B(G)";
    }
}

// THE HAND-GRADIENT AUDIT (lane B 2026-11-09): the seed densities' Gradient(r) against the central difference of their own values.  Each
// is a SUM of RecentredAtomicDensity gradients (over sites and, for a seed, cell images, each scaled), and RecentredAtomicDensity's own
// gradient is itself a central difference (h = 1e-4) of its radial table -- so this gates the sums (an image, a scale or a sign dropped),
// with a tolerance set by the two steps' disagreement: h²/6 |ρ‴| at h = 1e-4 is ≲ 1e-8 |ρ‴|, and |ρ‴| stays ≲ 1e2 |ρ′| off the nuclei
// probed here, so 1e-5 (relative above 1).  The largest derivative probed must be 0.01 or more.  NumericCD (the molecular seed) on two
// atoms; SeedCD and PolarizedSeedCD on the mixed-valence MnO cell, at points near a site and across the cell boundary.
TEST(SeedHandGradient, EachSeedDensitysGradientIsTheFiniteDifferenceOfItsValues)
{
    auto check=[](const DifferentiableFunction<double>& f, const std::vector<rvec3_t>& pts, const std::string& who)
    {
        const double h=1e-5;
        double largest=0.0;
        for (const rvec3_t& r : pts)
        {
            const rvec3_t g=f.Gradient(r);
            for (int k=0;k<3;k++)
            {
                rvec3_t p=r, m=r; (k==0 ? p.x : k==1 ? p.y : p.z)+=h; (k==0 ? m.x : k==1 ? m.y : m.z)-=h;
                const double fd=(f(p)-f(m))/(2*h), an=(k==0 ? g.x : k==1 ? g.y : g.z);
                EXPECT_NEAR(an, fd, 1e-5*std::max(1.0,std::fabs(fd))) << who << ": axis " << k << " at " << r;
                largest=qchem::NanMax(largest, std::fabs(fd));
            }
        }
        EXPECT_GT(largest, 0.01) << who << ": the derivatives probed are not trivially small";
    };
    {
        auto O=std::make_shared<const RadialDensity>(GetAtomicDensity(8, "LDA"));
        NumericCD cd(16.0, std::make_shared<const qcMesh::Mesh>(rvec3vec_t{rvec3_t(0,0,0)}, rvec_t(1,1.0)));   // its quadrature is not used here
        cd.Insert(std::make_shared<RecentredAtomicDensity>(O, rvec3_t(0,0,0)));
        cd.Insert(std::make_shared<RecentredAtomicDensity>(O, rvec3_t(0,0,2.3)));
        check(cd, {rvec3_t(0.31,0.22,-0.4), rvec3_t(-0.5,0.7,1.2), rvec3_t(0.9,-0.6,2.8)}, "NumericCD");
    }
    bool all[3]={true,true,true};
    Box box(Cell(all,true));
    const std::vector<int> t=IonicSADTargets(box.st.get(), kMnQ7);
    const SeedCD seed(box.fitCD, box.lat.GetUnitCell(), kMnQ7, t);
    const PolarizedSeedCD pseed(box.fitCD, box.lat.GetUnitCell(), kMnQ7, t);
    const double a=12.0;
    const std::vector<rvec3_t> pts{a*kMn[0]+rvec3_t(0.35,-0.28,0.21), a*kO[1]+rvec3_t(-0.4,0.3,0.25), rvec3_t(0.15,11.9,0.3)};
    check(seed,  pts, "SeedCD");
    check(pseed, pts, "PolarizedSeedCD");
}

// THE SAD SEED UNDER THE FIXED-N DUNLAP FIT (lane B 2026-11-09; the user's ruling 2026-11-08 constrains the Dunlap fit to the FIXED electron
// count N, which Vee_FitDunlap takes from st->GetNumElectrons()).  The molecular SAD seed is a NumericCD, and before the ruling the fit was
// constrained to the density's own GetTotalCharge().  The seed's GetTotalCharge() IS st->GetNumElectrons() (MakeSeedDensity passes it, and a
// NumericCD is not a tMixableDensity, so no mixer ever rescales it), so the seed iteration's constraint is the SAME double under both rules:
// the ruling cannot move a first iteration.  Gated on an ANION, where the neutral-atom superposition integrates to ΣZ = 9 and N = 10: the
// constraint is N, not the field's own integral -- as it was before the ruling.
TEST(SADSeed, ItsChargeIsTheElectronCountTheDunlapFitIsConstrainedTo)
{
    Molecule oh;
    oh.Insert(Site{8, rvec3_t(0,0,0), /*netCharge*/-1.0});
    oh.Insert(Site{1, rvec3_t(0,0,1.83)});
    ASSERT_EQ(oh.GetNumElectrons(), 10.0);
    const std::unique_ptr<BasisSet::Real_BS> bs(BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::DZVP, &oh,
                                                BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    const Molecule_EC ec(10);
    const std::unique_ptr<ρ> seed(MakeSeedDensity(SeedStrategy::SAD, bs.get(), &oh, &ec, kSeedMesh,
                                                                       StructureMeshMaker<Molecule>(std::make_shared<const Molecule>(oh)), SeedKey{},
                                                                       DensityMaker(RhoRoute::PivotedCholesky)));
    ASSERT_TRUE(seed);
    EXPECT_EQ(seed->GetTotalCharge(), oh.GetNumElectrons());   // bit-equal: the same double the Dunlap term holds
}

// THE SPIN-RESOLVED MOLECULAR SAD SEED (OpenWork §2 "Molecular spin-resolved SAD seed", lane B 2026-11-16).  A polarized run's seed plants each
// site's library Hund pair (Na: 3s^1, moment 1), scaled by ONE factor so its net moment is the configuration's nUp - nDown; the total is the
// spin-agnostic seed's.  Na3: three sites plant 3, so a quartet keeps the pairs as they are and a doublet scales every magnetization by 1/3.
// Na2: a singlet scales a ferromagnetic plant to 0, i.e. the spin-agnostic seed, as before; with one site FLIPPED the plant is already 0
// (the broken-symmetry pattern), and it is kept.  An unpolarized run never sees a channel.
TEST(SADSeed, APolarizedRunPlantsItsHundPairsAtItsStatedMoment)
{
    const auto molecule=[](int n, bool flipLast)
    {
        Molecule m;
        const std::vector<rvec3_t> at=n==3 ? std::vector<rvec3_t>{rvec3_t(6.0,0,0), rvec3_t(-3.0,5.196,0), rvec3_t(-3.0,-5.196,0)}
                                           : std::vector<rvec3_t>{rvec3_t(6.0,0,0), rvec3_t(-6.0,0,0)};
        for (int i=0;i<n;i++) m.Insert(Site{11, at[i], 0.0, flipLast && i==n-1});
        return m;
    };
    const auto seedOf=[](const Molecule& m, int nUp, int nDn, bool polarized)
    {
        const std::unique_ptr<BasisSet::Real_BS> bs(BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::DZVP, &m,
                                                    BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
        const Molecule_EC ec(nUp, nDn);
        return std::unique_ptr<ρ>(MakeSeedDensity(SeedStrategy::SAD, bs.get(), &m, &ec, kSeedMesh,
                                                                       StructureMeshMaker<Molecule>(std::make_shared<const Molecule>(m)), SeedKey{},
                                                                       DensityMaker(RhoRoute::PivotedCholesky), polarized));
    };
    ASSERT_TRUE(HasAtomicSpinPair(11, "LDA", "atomic_densities.json"));
    const auto [maj, min]=GetAtomicSpinPair(11, "LDA", "atomic_densities.json");
    const double m1=maj.Charge()-min.Charge();   // one Na's planted moment (~1)

    const Molecule na3=molecule(3, false);
    const auto plain=seedOf(na3, 17, 16, false);
    EXPECT_EQ(ChannelOf(plain.get(), Spin::Up), nullptr) << "an unpolarized run's seed resolves no spin";
    const std::vector<rvec3_t> pts{rvec3_t(6.0,0,0)+rvec3_t(0.3,-0.2,0.1), rvec3_t(6.0,0,0)+rvec3_t(1.5,0.4,-0.7), rvec3_t(0.2,0.1,0.4)};
    for (auto [nUp, nDn] : {std::pair{18,15}, std::pair{17,16}})   // quartet (f = 1), doublet (f = 1/3)
    {
        const auto seed=seedOf(na3, nUp, nDn, true);
        const auto* up=ChannelOf(seed.get(), Spin::Up);
        const auto* dn=ChannelOf(seed.get(), Spin::Down);
        ASSERT_TRUE(up && dn) << nUp << "/" << nDn << ": the polarized seed answers both channels";
        EXPECT_NEAR(up->GetTotalCharge(), 0.5*(33+(nUp-nDn)), 1e-12) << "the up channel holds (N + 2S)/2";
        EXPECT_NEAR(dn->GetTotalCharge(), 0.5*(33-(nUp-nDn)), 1e-12);
        EXPECT_EQ(seed->GetTotalCharge(), 33.0);
        const double f=(nUp-nDn)/(3*m1);
        for (const rvec3_t& r : pts)
        {
            EXPECT_NEAR((*seed)(r), (*plain)(r), 1e-9*(*plain)(r)) << "the total is the spin-agnostic seed's";
            EXPECT_GE((*dn)(r), 0.0);
        }
        // At a site, far from the others, the magnetization is the site's own pair scaled by f.
        const rvec3_t r=pts[0];   // 0.3, -0.2, 0.1 from the site at (6, 0, 0)
        const double dist=std::sqrt(0.3*0.3+0.2*0.2+0.1*0.1);
        const double mSite=maj(dist)-min(dist);
        EXPECT_NEAR((*up)(r)-(*dn)(r), f*mSite, 2e-3*std::abs(f*mSite)) << nUp << "/" << nDn;
    }

    const Molecule na2=molecule(2, false), na2afm=molecule(2, true);
    EXPECT_EQ(ChannelOf(seedOf(na2, 11, 11, true).get(), Spin::Up), nullptr)
        << "a ferromagnetic plant scaled to a stated moment 0 is the spin-agnostic seed";
    const auto afm=seedOf(na2afm, 11, 11, true);
    const auto* up=ChannelOf(afm.get(), Spin::Up);
    const auto* dn=ChannelOf(afm.get(), Spin::Down);
    ASSERT_TRUE(up && dn) << "a flipped site plants 0 already: the broken-symmetry pattern is kept";
    const rvec3_t a(6.0,0,0), b(-6.0,0,0), d(0.3,0.2,-0.1);
    EXPECT_GT((*up)(a+d)-(*dn)(a+d), 0.0) << "the unflipped site is up-majority";
    EXPECT_NEAR((*up)(b-d)-(*dn)(b-d), -((*up)(a+d)-(*dn)(a+d)), 1e-9) << "the flipped site is its mirror (inversion: b - d)";
}

// AN EMPTY CHANNEL IS A DENSITY (D-SEED-EMPTY-CHANNEL, 2026-11-23).  A one-electron doublet (H here; Na q1 in GPW_NaBox.Γ_Imp_M2_eqFinite's
// molecular twin) plants its whole pair in the up channel: the minority channel's COUNT is exactly 0 (the fit's charge constraint), its
// shape only the pair's normalization residue, and the total is the spin-agnostic seed's.  It aborted on NumericCD's assert(totalCharge>0) in every asserts-live build from 2026-11-16 to 2026-11-23.
TEST(SADSeed, AOneElectronDoubletSeedsAnEmptyMinorityChannel)
{
    Molecule h; h.Insert(Site{1, rvec3_t(0,0,0)});
    ASSERT_TRUE(HasAtomicSpinPair(1, "LDA", "atomic_densities.json"));
    const std::unique_ptr<BasisSet::Real_BS> bs(BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::DZVP, &h,
                                                BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    const auto seedOf=[&](bool polarized)
    {
        const Molecule_EC ec(1, 0);
        return std::unique_ptr<ρ>(MakeSeedDensity(SeedStrategy::SAD, bs.get(), &h, &ec, kSeedMesh,
                                                                       StructureMeshMaker<Molecule>(std::make_shared<const Molecule>(h)), SeedKey{},
                                                                       DensityMaker(RhoRoute::PivotedCholesky), polarized));
    };
    const auto plain=seedOf(false);
    const auto seed=seedOf(true);
    const auto* up=ChannelOf(seed.get(), Spin::Up);
    const auto* dn=ChannelOf(seed.get(), Spin::Down);
    ASSERT_TRUE(up && dn) << "the polarized seed answers both channels, the empty one included";
    EXPECT_EQ(up->GetTotalCharge(), 1.0) << "the up channel holds the electron";
    EXPECT_EQ(dn->GetTotalCharge(), 0.0) << "the minority channel is EXACTLY empty: the stated moment, not f*planted to an ulp";
    EXPECT_EQ(seed->GetTotalCharge(), 1.0);
    for (const rvec3_t& r : {rvec3_t(0.3,-0.2,0.1), rvec3_t(1.5,0.4,-0.7)})
    {
        // Its SHAPE is the pair's normalization residue: the library's pair integrates to m1 = 1.00035 on its own grid, so f = 1/m1 and
        // the minority shape is (1-f)/2 maj, about 2e-4 of the up channel; the fit constrains it to the stated count, 0.
        EXPECT_GE((*dn)(r), 0.0);
        EXPECT_LT((*dn)(r), 1e-3*(*up)(r)) << "the minority shape is only the pair's normalization residue";
        EXPECT_NEAR((*seed)(r), (*plain)(r), 1e-12*(*plain)(r)) << "the total is the spin-agnostic seed's";
    }
}

// A COULOMB FIT HAS NO INTEGRATION GRID (user 2026-11-11, doc/Pins.md); THE SAD SEED BRINGS ITS OWN, AND IT IS GONE ONCE THE SEED HAS
// PROJECTED ("we might need a grid just to get started from SAD ... But the grid should then disappear as soon as iterations start").
// The seed gives its Coulomb integrals with the A1_coul functions on the quadrature it owns, and nothing the fitter or the fit basis holds keeps the grid: with the seed destroyed
// (SCFIterator::Initialize owns it for the first Fock only), the last reference is gone.  A field that cannot integrate itself is
// refused, not sampled on borrowed points.
TEST(SADSeed, ItsGridIsItsOwnAndGoneOnceItHasProjected)
{
    Molecule h2o;
    h2o.Insert(Site{8, rvec3_t(0,0,0)});
    h2o.Insert(Site{1, rvec3_t(0, 1.43, 1.11)});
    h2o.Insert(Site{1, rvec3_t(0,-1.43, 1.11)});
    const std::unique_ptr<BasisSet::Real_BS> bs(BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::DZVP, &h2o,
                                                BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    // Two Coulomb fits on opposite sides of the face: the analytic Gaussian (Dunlap), which asks the seed to integrate itself, and
    // the δ basis with the direct-sum operator, whose own points ARE its functions, so it asks the seed only for values there.
    const std::shared_ptr<const BasisSet::rFIT_CD_ABS> fb(qchem::BasisSet::RequireDFT(&*bs, "test").CreateCDFitBasisSet(&h2o, {.fitFile="A1_coul"}));
    BasisSet::FitQuadrature quad=MakeMeshMaker(h2o)->Make(kSeedMesh, qcMesh::NoSymmetry());
    const std::shared_ptr<const BasisSet::rFIT_SF_ABS> delta(qchem::BasisSet::RequireDFT(&*bs, "test").CreateVxcFitBasisSet(&h2o, BasisSet::VxcFit::Delta, {.quad=&quad}));
    const auto cdelta=std::make_shared<const BasisSet::CoulombDeltaFit_IBS>(std::make_shared<BasisSet::BasisCache>(), BasisSet::RequireDiagonalMetric(delta, "the test"), qcMesh::MakeDirectSumCoulomb(*quad.GetMesh()), Symmetry::UnitFactory());
    const auto dunlap=Fitting::MakeDunlapDensityFitter(qchem::BasisSet::RequireDFT(&*bs, "test"), fb);
    const auto grid  =Fitting::MakeDeltaDensityFitter(qchem::BasisSet::RequireDFT(&*bs, "test"), cdelta, quad);
    for (const BasisSet::PairProjector<double>* fitter : {static_cast<const BasisSet::PairProjector<double>*>(dunlap.get()),
                                                          static_cast<const BasisSet::PairProjector<double>*>(grid.get())})
    {
        std::weak_ptr<const qcMesh::Mesh> own;
        rvec_t p;
        {
            auto mesh=std::make_shared<const qcMesh::Mesh>(MakeMesh(h2o, kSeedMesh));
            own=mesh;
            NumericCD seed(h2o.GetNumElectrons(), std::move(mesh));
            h2o.ForEachSite([&seed](int Z, const rvec3_t& R, bool)
                {seed.Insert(std::make_shared<const RecentredAtomicDensity>(std::make_shared<const RadialDensity>(GetAtomicDensity(Z)), R));});
            p=seed.Project(*fitter).Vector();
            EXPECT_FALSE(own.expired()) << "the seed holds its grid while it lives";
        }
        EXPECT_TRUE(own.expired()) << "a fitter or a fit basis kept the seed's grid past its projection";
        ASSERT_EQ(p.size(), fitter->NumCoefficients());
        double largest=0.0; for (size_t a=0; a<p.size(); a++) largest=qchem::NanMax(largest, std::fabs(p[a]));
        EXPECT_GT(largest, 0.0) << "the seed's projections are not trivially zero";
    }
    struct NoQuadrature : DifferentiableFunction<double>   // a field that is only a function on space and brings no points
    {
        double  operator()(const rvec3_t&) const override {return 1.0;}
        rvec3_t Gradient  (const rvec3_t&) const override {return rvec3_t(0,0,0);}   // the constant's own gradient
    } bare;
    EXPECT_THROW((void)dunlap->ProjectField(bare), std::logic_error) << "a Gaussian Coulomb fit has no grid to sample a field on";
}

// THE SEED IS FITTED IN THE COULOMB METRIC (lane H 2026-12-30): its projections are the integrals <f|1/r12|rho> themselves, so the fit's
// energy E_H[fit] = 1/2 p G^-1 p is the seed's own E_H = 1/2 int rho V.  The band is the mesh's noise: from 80/29 to 200/59 both fit sets stay
// within 0.6 mHa of 45 Ha, with no trend, so the mesh is too coarse to show which set is the better one.
TEST(SADSeed, ItsCoulombFitHasItsOwnHartreeEnergy)
{
    Molecule h2o;
    h2o.Insert(Site{8, rvec3_t(0,0,0)});
    h2o.Insert(Site{1, rvec3_t(0, 1.43, 1.11)});
    h2o.Insert(Site{1, rvec3_t(0,-1.43, 1.11)});
    const std::unique_ptr<BasisSet::Real_BS> bs(BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::DZVP, &h2o,
                                                BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    const auto mesh=std::make_shared<const qcMesh::Mesh>(MakeMesh(h2o, kSeedMesh));
    NumericCD seed(h2o.GetNumElectrons(), mesh);
    std::vector<std::shared_ptr<const RecentredAtomicDensity>> atoms;
    h2o.ForEachSite([&](int Z, const rvec3_t& R, bool)
        {atoms.push_back(std::make_shared<const RecentredAtomicDensity>(std::make_shared<const RadialDensity>(GetAtomicDensity(Z)), R)); seed.Insert(atoms.back());});
    // The seed's own E_H = 1/2 sum_AB int rho_A V_B: A = B on a fine radial grid (the tabulated core has a kink at every node, which the
    // molecular mesh resolves only to a few mHa), A != B on the mesh.
    double exact=0.0;
    for (const auto& a : atoms)
    {
        const int n=200000; const double lo=1e-7, hi=a->Rmax(), h=std::log(hi/lo)/n;
        for (int i=0; i<=n; i++)
        {
            const double x=lo*std::exp(i*h); const rvec3_t r=a->Center()+rvec3_t(0,0,x);
            exact+=0.5*(i==0 || i==n ? 0.5 : 1.0)*h*4*M_PI*x*x*x*(*a)(r)*a->Potential(r);
        }
        for (const auto& b : atoms) if (b!=a)
            for (size_t k=0; k<mesh->size(); k++) exact+=0.5*mesh->Weights()[k]*(*a)(mesh->Points()[k])*b->Potential(mesh->Points()[k]);
    }
    const auto miss=[&](const BasisSet::FitRecipe_CD& recipe)
    {
        const std::shared_ptr<const BasisSet::rFIT_CD_ABS> fb(qchem::BasisSet::RequireDFT(&*bs, "test").CreateCDFitBasisSet(&h2o, recipe));
        const rvec_t p=seed.Project(*Fitting::MakeDunlapDensityFitter(qchem::BasisSet::RequireDFT(&*bs, "test"), fb)).Vector(), c=dynamic_cast<const BasisSet::FIT_CD_NonOrtho&>(*fb).SolveRepulsion(p);
        double E=0.0; for (size_t a=0; a<p.size(); a++) E+=0.5*p[a]*c[a];
        return exact-E;
    };
    EXPECT_NEAR(miss({.fitFile="A1_coul"}), 0.0, 1e-3) << "A1";
    EXPECT_NEAR(miss({.generated=BasisSet::AtomicCholeskyRecipe{.tau=1e-6, .lMax=4, .addedL=1}}), 0.0, 1e-3) << "the generated set";
}

// CoulombWith adds blocks of points that run concurrently.  The reference is the plain sum, one point after another.
TEST(SADSeed, ItsCoulombIntegralsAreThePlainSumAtAnyThreadCount)
{
    Molecule h2o;
    h2o.Insert(Site{8, rvec3_t(0,0,0)});
    h2o.Insert(Site{1, rvec3_t(0, 1.43, 1.11)});
    h2o.Insert(Site{1, rvec3_t(0,-1.43, 1.11)});
    const std::unique_ptr<BasisSet::Real_BS> bs(BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::DZVP, &h2o,
                                                BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    const std::unique_ptr<const BasisSet::rFIT_CD_ABS> fit(qchem::BasisSet::RequireDFT(&*bs, "test").CreateCDFitBasisSet(&h2o,
                                                           {.generated=BasisSet::AtomicCholeskyRecipe{.tau=1e-5}}));
    const auto& f=dynamic_cast<const VectorFunction<double>&>(*fit);
    const auto mesh=std::make_shared<const qcMesh::Mesh>(MakeMesh(h2o, kSeedMesh));
    NumericCD seed(h2o.GetNumElectrons(), mesh);
    std::vector<std::shared_ptr<const RecentredAtomicDensity>> atoms;
    h2o.ForEachSite([&](int Z, const rvec3_t& R, bool)
        {atoms.push_back(std::make_shared<const RecentredAtomicDensity>(std::make_shared<const RadialDensity>(GetAtomicDensity(Z)), R)); seed.Insert(atoms.back());});
    seed.ReScale(0.9);

    rvec_t plain(f.GetVectorSize(), 0.0), size(f.GetVectorSize(), 0.0);   // the sum, and the sum of its terms' magnitudes
    for (size_t k=0; k<mesh->size(); k++)
    {
        double V=0.0;
        for (const auto& a : atoms) V+=a->Potential(mesh->Points()[k]);
        const rvec_t v=f(mesh->Points()[k]);
        for (size_t i=0; i<v.size(); i++)
        {
            const double term=v[i]*0.9*V*mesh->Weights()[k];
            plain[i]+=term; size[i]+=std::fabs(term);
        }
    }
    const auto at=[&](int threads) {ScopedWorkerThreads scope(threads); return seed.CoulombWith(f);};
    const rvec_t one=at(1), four=at(4);
    ASSERT_EQ(one.size(), plain.size());
    double worst=0.0;
    for (size_t i=0; i<plain.size(); i++)
    {
        EXPECT_EQ(one[i], four[i]) << "function " << i << " depends on the thread count";
        if (size[i]>0.0) worst=qchem::NanMax(worst, std::fabs(one[i]-plain[i])/size[i]);
    }
    EXPECT_LE(worst, 1e-12) << "relative to the sum of the terms' magnitudes";
}
