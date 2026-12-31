// File: M_WholeBasisMatrices.C  The whole-basis S, T (cached) and V (counted) on tBasisSet (user rulings Q1/Q2/Q5, 2026-12-13).
//
// Lane B's BasisSet design note, stage 1.  Q1: "cache tBLockedMatrix once at BasisSet level"; Q3: "the basis functions don't change with
// spin"; Q5: the spin-free matrices are keyed by the SPATIAL symmetry as a type; Q2: MakeNuclear is not cached ("The Ven term caches it"),
// and "make sure that basisSet.MakeNuclear does not accidentally get called many time because of the some glitch in the client code".
#include "gtest/gtest.h"
#include <cmath>
#include <memory>
#include <random>
#include <string>
#include <vector>

import qchem.BasisSet.Gaussian.MnD_Engine;
import qchem.BasisSet.Gaussian.PG_Cart.Symmetry;               // ExtractAoLMultiplets, StructureToSymPoints
import qchem.BasisSet.Gaussian.PG_Cart;                       // Orbital_IBS: the raw block a SALC basis adapts
import qchem.BasisSet.Gaussian.Point.SymmetryAdaptedBasisSet;
import qchem.BasisSet.Internal.BasisSetImp;                   // NuclearBuilds (tests may cheat)
import qchem.BasisSet;
import qchem.BasisSet.Orbital_1E_IBS;
import qchem.Symmetry.Molecule.SALC;                            // BuildAbelianGroup, BuildSALCs
import qchem.Structure;
import qchem.Reporting;
import qchem.StateSink.Memory;                                  // the self-description gates (StateSinkDesign step 4)
import qchem.BasisSet.AoLMultipletSource;
import qchem.Symmetry.Irrep;
import qchem.Types;
import qchem.Blaze;
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
using qchem::BasisSet::Gaussian::MakeMnD_Engine;
using namespace qchem;
using namespace qchem::BasisSet::Gaussian::PG_Cart;

namespace
{
Molecule Water(double dy=0.0)
{
    Molecule m;
    m.Insert(Site{8, rvec3_t(0, 0,      0.117)});
    m.Insert(Site{1, rvec3_t(0, 0.757, -0.467)});
    m.Insert(Site{1, rvec3_t(0,-0.757, -0.467+dy)});
    return m;
}
double MaxAbsDiff(const rmat_t& a, const rmat_t& b)
{
    double d=0.0;
    for (size_t i=0;i<a.rows();++i) for (size_t j=0;j<a.columns();++j) d=qchem::NanMax(d, std::fabs(a(i,j)-b(i,j)));
    return d;
}
rsmat_t RandomSymmetric(size_t n, unsigned seed)
{
    std::mt19937 g(seed); std::uniform_real_distribution<double> u(-1.0,1.0);
    rmat_t X(n,n);
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) X(i,j)=u(g);
    return blazem::declsym(0.5*(X+blazem::trans(X)));
}
//! A water SALC basis in C2v: four blocks, each its own spatial symmetry (the multi-block case S, T and V must key by symmetry).
struct WaterSALC
{
    Molecule mol=Water();
    Orbital_IBS raw{std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), rvec_t{1.0, 0.25}, 1, &mol};   // s + p LMultiplets
    std::unique_ptr<::qchem::BasisSet::Gaussian::SymmetryAdaptedBasisSet> bs;
    WaterSALC()
    {
        auto pts=StructureToSymPoints(mol);
        auto g  =Symmetry::Molecule::BuildAbelianGroup(pts, 1e-4);
        auto salc=Symmetry::Molecule::BuildSALCs(ExtractAoLMultiplets(raw), g, Symmetry::Molecule::Centroid(pts), 1e-4);
        bs=std::make_unique<::qchem::BasisSet::Gaussian::SymmetryAdaptedBasisSet>(&raw, ReadOnly<rsmat_t>(raw.MakeOverlap()), ReadOnly<rsmat_t>(raw.MakeKinetic()), salc);
    }
};
} // anon

// S AND T: one block per spatial symmetry, each equal to the block's own Make (user ruling Q1: the block builds, the basis caches), all
// in the real map; asked twice, the same cached object.
TEST(WholeBasisMatrices, OverlapAndKineticHoldEachBlocksMatrixKeyedByItsSpatialSymmetry)
{
    WaterSALC w;
    const ::qchem::BasisSet::Real_BS& bs=*w.bs;
    ASSERT_GT(bs.GetNumIBS(), 1u) << "the gate needs several blocks";
    const SpatialBlockedMatrix& S=bs.GetOverlap();
    const SpatialBlockedMatrix& T=bs.GetKinetic();
    EXPECT_EQ(&S, &bs.GetOverlap()) << "GetOverlap is the CACHED accessor: one object";
    EXPECT_EQ(&T, &bs.GetKinetic());
    EXPECT_EQ(S.size(), bs.GetNumIBS());
    EXPECT_EQ(T.size(), bs.GetNumIBS());
    EXPECT_TRUE(S.Of<dcmplx>().empty()) << "a molecule's blocks are all real";
    for (auto ibs : bs.Iterate())
    {
        const SpatialIrrep g(ibs->GetSymt());
        ASSERT_TRUE(S.Has(g)) << g.Label();
        EXPECT_EQ(S.Of<double>()[g].Ref(), ibs->MakeOverlap()) << g.Label() << ": S is the block's MakeOverlap";
        EXPECT_EQ(T.Of<double>()[g].Ref(), ibs->MakeKinetic()) << g.Label() << ": T is the block's MakeKinetic";
    }
}

// V: built per block (equal to each block's own MakeNuclear), and COUNTED per structure value -- the guard against a client that asks
// twice.  A second call for the same structure is a REPEAT (counted, and tallied in the run's health record); another structure is not.
TEST(WholeBasisMatrices, MakeNuclearIsEachBlocksOwnAndEveryCallIsCountedPerStructure)
{
    WaterSALC w;
    const auto& imp=dynamic_cast<const ::qchem::BasisSet::BasisSetImp<double>&>(*w.bs);   // a cheat: the count
    const Molecule moved=Water(0.05);
    EXPECT_EQ(imp.NuclearBuilds(w.mol), 0u);

    const std::string run="whole-basis nuclear guard";
    {
        report::Run r(run);
        const SpatialBlockedMatrix V=w.bs->MakeNuclear(w.mol);
        for (auto ibs : w.bs->Iterate())
            EXPECT_EQ(MaxAbsDiff(V.Of<double>()[SpatialIrrep(ibs->GetSymt())].Ref(), ibs->MakeNuclear(&w.mol)), 0.0)
                << ibs->GetSymmetry().GetLabel() << ": the whole-basis V is each block's own, bit for bit";
        EXPECT_EQ(imp.NuclearBuilds(w.mol), 1u);
        (void)w.bs->MakeNuclear(moved);
        EXPECT_EQ(imp.NuclearBuilds(w.mol), 1u) << "another structure is its own entry";
        EXPECT_EQ(imp.NuclearBuilds(moved), 1u);
        (void)w.bs->MakeNuclear(w.mol);   // THE GLITCH: the same structure asked again
        EXPECT_EQ(imp.NuclearBuilds(w.mol), 2u);
    }
    const auto& G=report::GlobalReport();
    const report::json* last=nullptr;
    for (auto it=G.begin(); it!=G.end(); ++it) if (it.key().rfind(run+"@",0)==0) last=&it.value();
    ASSERT_TRUE(last && last->contains("basisHealth")) << "the guard writes the run's health record";
    EXPECT_EQ((*last)["basisHealth"].value("makeNuclearCalls", 0.0), 3.0);
    EXPECT_EQ((*last)["basisHealth"].value("makeNuclearRepeats", 0.0), 1.0) << "exactly one repeat: the glitch";
}

// THE MIXED TRACE (Q3/Q5): a polarized D's Up and Down blocks each meet the SAME spin-free S block; it equals the hand sum.  A D that does
// not cover the basis, and a polarized D against an unpolarized (Irrep-keyed) matrix, THROW.
TEST(WholeBasisMatrices, APolarizedDensityMeetsOneSpinFreeOverlapBlockPerSpatialSymmetry)
{
    WaterSALC w;
    const SpatialBlockedMatrix& S=w.bs->GetOverlap();
    BlockedMatrix D, Dpartial, F;
    double hand=0.0;
    unsigned seed=1;
    bool first=true;
    for (auto ibs : w.bs->Iterate())
    {
        const size_t n=ibs->GetNumFunctions();
        const rmat_t Sb=ibs->MakeOverlap();
        for (Spin s : {Spin::Up, Spin::Down})
        {
            const rsmat_t X=RandomSymmetric(n, seed++);
            D.Of<double>()[ibs->GetIrrep(s)]=hmat_t<double>(X);
            if (!first) Dpartial.Of<double>()[ibs->GetIrrep(s)]=hmat_t<double>(X);
            for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) hand+=X(i,j)*Sb(j,i);
        }
        F.Of<double>()[ibs->GetIrrep(Spin::None)]=hmat_t<double>(RandomSymmetric(n, seed++));
        first=false;
    }
    EXPECT_NEAR(Tr(D, S), hand, 1e-13*std::fabs(hand)+1e-14) << "Σ_{s,Γ} Tr(D_{s,Γ} S_Γ)";
    EXPECT_THROW((void)Tr(Dpartial, S), std::logic_error) << "a D that does not cover the basis";
    EXPECT_THROW((void)Tr(D, F), std::logic_error) << "a polarized D against an unpolarized matrix still throws (exact Irrep keys)";
}

// ForEachBlock visits every block once, in order, at its constructed scalar (a molecule: every block real, via the T-typed face).
TEST(WholeBasisMatrices, ForEachBlockVisitsEveryBlockOnceInOrder)
{
    WaterSALC w;
    const ::qchem::BasisSet::Real_BS& bs=*w.bs;
    std::vector<size_t> sizes;
    for (auto ibs : bs.Iterate()) sizes.push_back(ibs->GetNumFunctions());
    std::vector<size_t> seen;
    bs.ForEachBlock([&](size_t i, const auto* b)
    {
        seen.push_back(i);
        ASSERT_LT(i, sizes.size());
        EXPECT_EQ(b->GetNumFunctions(), sizes[i]);
    });
    ASSERT_EQ(seen.size(), bs.GetNumIBS());
    for (size_t i=0;i<seen.size();++i) EXPECT_EQ(seen[i], i);
}

// A BLOCK DESCRIBES ITSELF (BasisSet::SaveBlock, doc/StateSinkDesign.md step 4): each C2v block its own label and size, weight 1 and
// real, with no dataset at all -- a finite system has no k, and no integral is ever written.  An irrep of another molecule's group
// that this basis does not hold THROWS and writes nothing.
TEST(BasisSaveBlock, EachSALCBlockWritesItsOwnLabelAndSizeAndNoIntegral)
{
    WaterSALC w;
    const ::qchem::BasisSet::Real_BS& bs=*w.bs;
    const auto irreps=bs.GetIrreps(Spin::Down);
    ASSERT_GT(irreps.size(), 1u);
    MemoryStateSink sink;
    size_t total=0;
    for (size_t b=0;b<irreps.size();b++)
    {
        bs.SaveBlock(irreps[b], *sink.Open(std::to_string(b)));
        const auto g=MemoryStateSource(sink).Open(std::to_string(b));
        EXPECT_TRUE(g->Children().empty()) << "a description, no integral";
        EXPECT_EQ(g->AttrNames(), (std::vector<std::string>{"irrep", "ms", "n", "real", "weight"}));
        EXPECT_EQ(g->AttrString("irrep"), irreps[b].sym->GetLabel());
        EXPECT_EQ(g->AttrInt("ms"),   int(Spin(Spin::Down)));
        EXPECT_EQ(g->AttrInt("real"), 1);
        EXPECT_EQ(g->AttrReal("weight"), 1.0);
        EXPECT_EQ(g->AttrInt("n"), std::int64_t(bs[b]->GetNumFunctions()));
        total+=size_t(g->AttrInt("n"));
    }
    EXPECT_EQ(total, w.raw.GetNumFunctions()) << "the blocks share out the raw functions";
    const auto none=sink.Open("none");
    EXPECT_THROW(bs.SaveBlock(w.raw.GetIrrep(Spin::Down), *none), std::logic_error) << "the raw block's label is no C2v irrep";
    EXPECT_TRUE(MemoryStateSource(sink).Open("none")->AttrNames().empty());
}

// THE LMULTIPLETS AS A SAVED STATE DESCRIBES THEM: one entry per LMultiplet, three centre coordinates each, every primitive in turn.
TEST(BasisSaveBlock, TheLMultipletsWriteThemselvesFlatAndInOrder)
{
    WaterSALC w;
    const auto lms=w.raw.GetAoLMultiplets();
    ASSERT_GT(lms.size(), 1u);
    MemoryStateSink sink;
    static_cast<const ::qchem::BasisSet::AoLMultipletSource&>(w.raw).SaveLMultiplets(sink);
    const MemoryStateSource g(sink);
    const rvec_t L=g.ReadRealVector("shellL"), nc=g.ReadRealVector("shellComponents"), np=g.ReadRealVector("shellPrimitives"),
                 R=g.ReadRealVector("shellCenters"), e=g.ReadRealVector("exponents"), c=g.ReadRealVector("coefficients");
    ASSERT_EQ(L.size(), lms.size());
    ASSERT_EQ(R.size(), 3*lms.size());
    size_t p=0, pc=0;
    for (size_t i=0;i<lms.size();i++)
    {
        EXPECT_EQ(L[i],  double(lms[i].rep->L()));
        EXPECT_EQ(nc[i], double(lms[i].nComponents()));
        EXPECT_EQ(np[i], double(lms[i].exponents.size()));
        EXPECT_EQ(R[3*i], lms[i].center.x); EXPECT_EQ(R[3*i+1], lms[i].center.y); EXPECT_EQ(R[3*i+2], lms[i].center.z);
        for (double x : lms[i].exponents)    EXPECT_EQ(e[p++],  x);
        for (double x : lms[i].coefficients) EXPECT_EQ(c[pc++], x);
    }
    EXPECT_EQ(p, e.size());
    EXPECT_EQ(pc, c.size());
}
