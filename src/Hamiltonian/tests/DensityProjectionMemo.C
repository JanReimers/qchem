// File: Hamiltonian/tests/DensityProjectionMemo.C  A density keeps its own projections (lane G option A, user ruling 2026-12-05).
//
// tBlocked_CD::Project answers a projector with a ContentKey from the density's own memo after the first projection, so the residual,
// the mixer and the energy, which all ask the current iteration's density, project its D's once (this replaced the GPW evaluator's
// CollocMemo / FoldMemo).  The gates: a cached answer is bit-identical to a fresh one; concurrent asks from many threads over a k-blocked
// density (a Bloch block and a real TRIM block) all get that answer and the memo stays consistent; a mutation (ReScale) empties it; a
// copy starts empty; a projector without a key is never cached.  And the STAGE (option A step 2, controller ruling 2026-12-06): GPW's ρ̃ and
// raw raster are two finishes of one level collocation, which the density projects ONCE for both (counted), each finish bit-identical to the
// direct route; a Projections record THROWS when read as another realization than the one it holds.
#include "gtest/gtest.h"
#include <atomic>
#include <cmath>
#include <complex>
#include <memory>
#include <thread>
#include <vector>

import qchem.Tests.PW_Fields;   // LooseBlocks: the orbital set of hand-built blocks
import qchem.Tests.GPW_TestBlock;   // a bare GPW block WITH the ladder its fits come from (S4c step 3: a block holds none)
using qchem::tests::gpw::GpwTestBlock;
using qchem::tests::gpw::tGpwTestBlock;
import qchem.Structure;
import qchem.UnitCell;
import qchem.BasisSet;
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.BasisSet.Gaussian.Lattice.GPW_IBS;    // tGPW_IBS<T>
import qchem.BasisSet.Gaussian.Lattice.LatticeScreener;   // MakeLatticeScreener (the rig's D-blind screen)
import qchem.BasisSet.Gaussian.Lattice.RasterLadder;      // MakeRasterLadder (the rig's one ladder)
import qchem.BasisSet.Gaussian.Lattice.GpwRasterFit;      // MakeGpwVxcFit: the point's fit (a block holds no ladder, S4c step 3)
import qchem.BasisSet.DeltaFit_IBS;
import qchem.Fitting.FunctionFitter;               // MakeDeltaScalarFitter (a PairProjector<dcmplx> on the δ basis)
import qchem.Symmetry.Factory;                     // BlochFactory
import qchem.ChargeDensity;
import qchem.ChargeDensity.Imp.IrrepCD;            // PeriodicIrrepCD
import qchem.Blocked_CD;                          // tBlocked_CD<dcmplx>
import qchem.Mesh;
import qchem.Mesh.XCPolicy;                        // BeckeXCParams
import qchem.Types;
import qchem.Reporting;                            // report::Run, the memo's peak bytes
import qchem.Blaze;                                 // 2.0*ref
import qchem.Structure.MeshFactory;                // MakeMeshMaker
import qchem.BasisSet.GSpaceDensityProjector;      // ρ̃ (the stage gate)
import qchem.BasisSet.RasterDensityProjector;      // the raw raster (the stage gate)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
using namespace qchem;

namespace
{
template <class U> U Entry(size_t i, size_t m)
{
    const double a=std::sin(1.0+0.7*double(i)+1.3*double(m))/(1.0+0.1*double(i));
    if constexpr (std::is_same_v<U,dcmplx>) return dcmplx(a, std::cos(0.4+0.9*double(i)-0.6*double(m))*0.5);
    else                                    return a;
}
//! A deterministic Hermitian PSD D = L L^dagger (rank 3).
template <class U> hmat_t<U> SomeD(size_t n)
{
    hmat_t<U> D(n);
    for (size_t i=0; i<n; i++) for (size_t j=i; j<n; j++)
    {
        U s{};
        for (size_t m=0; m<3; m++)
            if constexpr (std::is_same_v<U,dcmplx>) s+=Entry<U>(i,m)*std::conj(Entry<U>(j,m));
            else                                    s+=Entry<U>(i,m)*Entry<U>(j,m);
        D(i,j)=s;
    }
    return D;
}

//! A real projector seen through a COUNTER: every face forwards to \a inner, and each forward it vends is counted, so the test sees how
//! often the density really projected.  \a keyed decides whether it offers a ContentKey, \a id which one (two ids: two memo entries).
class CountingProjector : public virtual BasisSet::PairProjector<dcmplx>
{
public:
    CountingProjector(const BasisSet::PairProjector<dcmplx>& inner, bool keyed, uint64_t id=1) : itsInner(inner), itsKeyed(keyed), itsId(id) {}
    const qcMesh::MatrixForward<double>& Forward(const BasisSet::Orbital_1E_IBS<double>& o) const override {++forwards; return itsInner.Forward(o);}
    const qcMesh::MatrixForward<dcmplx>& Forward(const BasisSet::Orbital_1E_IBS<dcmplx>& o) const override {++forwards; return itsInner.Forward(o);}
    Projections ProjectField(const DifferentiableFunction<double>& f) const override {return itsInner.ProjectField(f);}
    size_t NumCoefficients() const override {return itsInner.NumCoefficients();}
    Projections Zero() const override {return itsInner.Zero();}
    void StarAverage(Projections& p, const Symmetry::StarGroup& g) const override {itsInner.StarAverage(p, g);}
    Projections ForwardBlocks(const std::vector<BasisSet::FoldBlockRef>& blocks, const std::vector<BasisSet::FoldBlockD>& Ds) const override
        {++forwards; return itsInner.ForwardBlocks(blocks, Ds);}
    std::optional<BasisSet::ProjectionKey> ContentKey() const override
        {return itsKeyed ? std::optional<BasisSet::ProjectionKey>(BasisSet::ProjectionKey{"counting test", itsId}) : std::nullopt;}
    mutable std::atomic<int> forwards{0};
private:
    const BasisSet::PairProjector<dcmplx>& itsInner;
    bool itsKeyed;
    uint64_t itsId;
};

struct Rig
{
    UnitCell cell;
    std::shared_ptr<const BasisSet::Real_BS> mol;
    std::unique_ptr<tGpwTestBlock<dcmplx>> cx;   // Bloch, k = (1/3, 0, 0)
    std::unique_ptr<tGpwTestBlock<double>> re;   // real TRIM, Gamma
    BasisSet::FitQuadrature quad;
    std::shared_ptr<const BasisSet::FIT_SF_ABS<dcmplx>> fb;
    std::unique_ptr<Fitting::DeltaScalarFit<dcmplx>> fitter;
    Rig() : cell(8.0)
    {
        cell.AddAtom(14, {0.5,0.5,0.5});
        namespace M = qchem::BasisSet::Gaussian;
        mol.reset(M::Factory(M::BasisSetData::SIPP, &cell, M::Engine::MnD, M::Angular::Cartesian));
        cx=std::make_unique<tGpwTestBlock<dcmplx>>(std::make_shared<BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(3,1,1), ivec3_t(1,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), 20.0);
        re=std::make_unique<tGpwTestBlock<double>>(std::make_shared<BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(2,2,2), ivec3_t(0,0,0), mol, cx->RasterLadder());   // the twin's ladder: one point, as a whole set's fits share
        quad=MakeMeshMaker(cell)->Make(qcMesh::BeckeXCParams(30, -1.0, 11), qcMesh::NoSymmetry());
        fb=std::make_shared<const BasisSet::DeltaFit_IBS<dcmplx>>(std::make_shared<BasisSet::BasisCache>(), quad,
                                                                  Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0)));
        fitter=Fitting::MakeDeltaScalarFitter(qchem::tests::pw::LooseBlocks<dcmplx>(cx.get(), re.get()), fb);
    }
    //! A k-blocked density: the Bloch block and the real TRIM block, one composite.
    std::unique_ptr<ChargeDensity::tBlocked_CD<dcmplx>> Density() const
    {
        using namespace qchem::ChargeDensity;
        auto cd=std::make_unique<tBlocked_CD<dcmplx>>();
        cd->Insert(std::unique_ptr<tDM_CD<dcmplx>>(new PeriodicIrrepCD<dcmplx>(SomeD<dcmplx>(cx->GetNumFunctions()), cx.get(), ReadOnly<hmat_t<dcmplx>>(cx->MakeOverlap()), cx->GetIrrep(Spin::None))), cx->GetIrrep(Spin::None));
        cd->Insert(std::unique_ptr<tDM_CD<double>>(new PeriodicIrrepCD<double>(SomeD<double>(re->GetNumFunctions()), re.get(), ReadOnly<hmat_t<double>>(re->MakeOverlap()), re->GetIrrep(Spin::None))), re->GetIrrep(Spin::None));
        return cd;
    }
};

double MaxDiff(const rvec_t& a, const rvec_t& b)
{
    if (a.size()!=b.size()) return INFINITY;
    double w=0.0;
    for (size_t i=0;i<a.size();i++) w=qchem::NanMax(w, std::fabs(a[i]-b[i]));
    return w;
}
} // namespace

TEST(DensityProjectionMemo, AKeyedProjectionIsProjectedOnceAndServedBitIdenticalAcrossThreads)
{
    const Rig rig;
    const auto cd=rig.Density();
    const CountingProjector plain(*rig.fitter, false), keyed(*rig.fitter, true);

    const rvec_t ref=cd->Project(plain).Vector();
    ASSERT_GT(ref.size(), 0u);
    const int perProjection=plain.forwards.load();
    ASSERT_GT(perProjection, 0) << "the density must reach the projector's forwards";
    (void)cd->Project(plain);
    EXPECT_EQ(plain.forwards.load(), 2*perProjection) << "a projector without a ContentKey is never cached";

    // Many threads ask the same density at once: every answer is the fresh one, bit for bit.
    const int nThreads=8;
    std::vector<rvec_t> got(nThreads);
    {
        std::vector<std::thread> ts;
        for (int t=0;t<nThreads;t++) ts.emplace_back([&,t]{got[t]=cd->Project(keyed).Vector();});
        for (auto& t : ts) t.join();
    }
    for (int t=0;t<nThreads;t++) EXPECT_EQ(MaxDiff(got[t], ref), 0.0) << "thread " << t;
    const int afterThreads=keyed.forwards.load();
    EXPECT_GE(afterThreads, perProjection);
    EXPECT_LE(afterThreads, nThreads*perProjection) << "each thread projects at most once";
    // ... and once filed, a later ask is a pure read.
    EXPECT_EQ(MaxDiff(cd->Project(keyed).Vector(), ref), 0.0);
    EXPECT_EQ(keyed.forwards.load(), afterThreads) << "the kept answer is served without projecting again";

    // A mutation is a new density state: the memo empties and the new answer is the new D's.
    cd->ReScale(2.0);
    const rvec_t twice=cd->Project(keyed).Vector();
    EXPECT_EQ(keyed.forwards.load(), afterThreads+perProjection) << "a mutated density projects again";
    const rvec_t want=2.0*ref;
    EXPECT_LE(MaxDiff(twice, want), 1e-12*std::max(1.0, MaxDiff(want, rvec_t(want.size(), 0.0))));

    // A copy is its own density state: it starts with an empty memo.
    const auto copy=cd->MakeCopy();
    const int beforeCopy=keyed.forwards.load();
    (void)dynamic_cast<const ChargeDensity::cDM_CD&>(*copy).Project(keyed);
    EXPECT_EQ(keyed.forwards.load(), beforeCopy+perProjection) << "a copy does not inherit its source's memo";
}

// RAM ACCOUNTING (CleanCode D-CACHE-BYTES-MATRIXFREE, controller ruling 2026-12-15 option B): the memo files its PEAK held bytes at
// store time, under `cachePeak` (beside `cache`) in the scope open then; a pure read files nothing new, and a run's peak is the largest the memo held.
TEST(DensityProjectionMemo, TheMemoFilesThePeakBytesItHoldsAtStoreTime)
{
    const Rig rig;
    const auto cd=rig.Density();
    const CountingProjector keyed(*rig.fitter, true), other(*rig.fitter, true, 2);
    report::ClearGlobal();
    double one=0.0;
    {
        const report::Run run("memo peak");
        const Projections p=cd->Project(keyed);
        one=p.HeldBytes();
        ASSERT_GT(one, 0.0);
        (void)cd->Project(keyed);                            // a hit: nothing new kept
        (void)cd->Project(other);                            // a second key: the memo holds two answers, the PEAK
        cd->ReScale(2.0);                                    // a new density state: the memo empties ...
        (void)cd->Project(keyed);                            // ... and holds one answer again, the LAST value filed
    }
    const report::json& r=report::GlobalReport();
    double peak=-1.0;
    for (auto it=r.begin(); it!=r.end(); ++it)
        if (it.key().rfind("memo peak",0)==0) peak=it.value().at("cachePeak").at("densityProjectionBytes").get<double>();
    EXPECT_EQ(peak, 2.0*one) << "the peak is the two answers held together: not the last value filed (one), nor the sum of the stores (4x)";
    report::ClearGlobal();
}

namespace
{
//! A projector seen through a COUNTER that forwards every face, its stage and finish included; \a stage replaces the inner projector's
//! own stage (so two finishing projectors can share one counted stage).
class Counting : public virtual BasisSet::PairProjector<dcmplx>
{
public:
    Counting(const BasisSet::PairProjector<dcmplx>& inner, const BasisSet::PairProjector<dcmplx>* stage) : itsInner(inner), itsStage(stage) {}
    const qcMesh::MatrixForward<double>& Forward(const BasisSet::Orbital_1E_IBS<double>& o) const override {++forwards; return itsInner.Forward(o);}
    const qcMesh::MatrixForward<dcmplx>& Forward(const BasisSet::Orbital_1E_IBS<dcmplx>& o) const override {++forwards; return itsInner.Forward(o);}
    Projections ProjectField(const DifferentiableFunction<double>& f) const override {return itsInner.ProjectField(f);}
    bool CanProjectField() const override {return itsInner.CanProjectField();}
    size_t NumCoefficients() const override {return itsInner.NumCoefficients();}
    Projections Zero() const override {return itsInner.Zero();}
    void StarAverage(Projections& p, const Symmetry::StarGroup& g) const override {itsInner.StarAverage(p, g);}
    Projections ForwardBlocks(const std::vector<BasisSet::FoldBlockRef>& blocks, const std::vector<BasisSet::FoldBlockD>& Ds) const override
        {++forwards; return itsInner.ForwardBlocks(blocks, Ds);}
    std::optional<BasisSet::ProjectionKey> ContentKey() const override {return itsInner.ContentKey();}
    const BasisSet::PairProjector<dcmplx>* Stage(const std::vector<BasisSet::FoldBlockRef>& b) const override
        {return itsInner.Stage(b) ? itsStage : nullptr;}
    Projections Finish(const Projections& staged) const override {return itsInner.Finish(staged);}
    mutable std::atomic<int> forwards{0};
private:
    const BasisSet::PairProjector<dcmplx>& itsInner;
    const BasisSet::PairProjector<dcmplx>* itsStage;
};

struct TwoBlockRig
{
    UnitCell cell;
    std::shared_ptr<const Structure> st;
    std::shared_ptr<const BasisSet::Real_BS> mol;
    std::shared_ptr<const qchem::BasisSet::Gaussian::GpwRasterLadder> ladder;   // the point's ladder: the fits carry it (S4c step 3)
    std::unique_ptr<qchem::BasisSet::Gaussian::tGPW_IBS<dcmplx>> cx;   // a Bloch block at k = (1/3, 0, 0): one basis set holds one block per irrep
    std::unique_ptr<qchem::BasisSet::Gaussian::tGPW_IBS<double>> re;   // a real TRIM block at Gamma
    TwoBlockRig() : cell(8.0)
    {
        cell.AddAtom(14, {0.5,0.5,0.5});
        st=cell.Clone();
        namespace M = qchem::BasisSet::Gaussian;
        mol.reset(M::Factory(M::BasisSetData::SIPP, &cell, M::Engine::MnD, M::Angular::Cartesian));
        // ONE ladder for the fits, as the whole set makes them (the blocks hold none since S4c step 3), and a D-BLIND collocation
        // screen: the stage collocates the two blocks' FOLDED density, and a D-aware screen decides on that sum where the direct route decides
        // per block, so the two would differ at the screen's floor (measured 1e-8 of rho-tilde's max, 2026-12-24) and not only by roundoff.
        // This rig gates the memo's mechanics, so it keeps the finish linear.
        ladder=M::MakeRasterLadder(cell, *mol, {.densityEcut=20.0}, std::make_shared<qcMesh::RasterGridRegistry>());
        const auto screen=M::MakeLatticeScreener(false, M::DensityEps({}));
        const auto gamma=Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0));
        cx=std::make_unique<M::tGPW_IBS<dcmplx>>(std::make_shared<BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), Symmetry::BlochFactory(ivec3_t(3,1,1), ivec3_t(1,0,0)), mol, M::GpwFallbackRaster{}, screen, nullptr);
        re=std::make_unique<M::tGPW_IBS<double>>(std::make_shared<BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), gamma, mol, M::GpwFallbackRaster{}, screen, nullptr);
    }
};
} // namespace

TEST(DensityProjectionMemo, RhoTildeAndTheRawRasterFinishOneLevelCollocation)
{
    using namespace qchem::ChargeDensity;
    const TwoBlockRig rig;
    // TWO fit-basis objects over ONE grid, as in production (the ρ̃ fitter and the XC raster each make their own; Si Γ: instances 7
    // and 8).  The stage is keyed by the grid's content, so the two finishes still share one collocation.
    std::shared_ptr<const BasisSet::cFIT_SF_ABS> sf (qchem::BasisSet::Gaussian::MakeGpwVxcFit(rig.ladder, {}, "the test"));
    std::shared_ptr<const BasisSet::cFIT_SF_ABS> sf2(qchem::BasisSet::Gaussian::MakeGpwVxcFit(rig.ladder, {}, "the test"));
    ASSERT_NE(sf->Instance().Serial(), sf2->Instance().Serial()) << "the rig must hold two instances, or it cannot catch an instance key";
    const qchem::tests::pw::LooseBlocks<dcmplx> orbitals(rig.cx.get(), rig.re.get());
    const auto rhoP=BasisSet::MakeGSpaceDensityProjector(orbitals, sf);
    const auto rawP=BasisSet::MakeRasterDensityProjector(orbitals, sf2);
    const hmat_t<dcmplx> Dc=SomeD<dcmplx>(rig.cx->GetNumFunctions());
    const hmat_t<double> Dr=SomeD<double>(rig.re->GetNumFunctions());

    // The direct answers: each block's own closures, summed (the record's += is the sum over blocks).
    const auto tables=orbitals.Overlap3C(sf);
    const auto& gc=tables.Table<dcmplx>(*rig.cx);
    const auto& gr=tables.Table<dcmplx>(*rig.re);
    ASSERT_TRUE(gc.applyLevels && gr.applyLevels) << "a GPW block collocates on a ladder";
    Projections wantRho(gc.apply(Dc));   wantRho+=Projections(gr.apply(Dr));
    Projections wantRaw(gc.applyRaw(Dc)); wantRaw+=Projections(gr.applyRaw(Dr));

    auto density=[&]
    {
        auto cd=std::make_unique<tBlocked_CD<dcmplx>>();
        cd->Insert(std::unique_ptr<tDM_CD<dcmplx>>(new PeriodicIrrepCD<dcmplx>(Dc, rig.cx.get(), ReadOnly<hmat_t<dcmplx>>(rig.cx->MakeOverlap()), rig.cx->GetIrrep(Spin::None))), rig.cx->GetIrrep(Spin::None));
        cd->Insert(std::unique_ptr<tDM_CD<double>>(new PeriodicIrrepCD<double>(Dr, rig.re.get(), ReadOnly<hmat_t<double>>(rig.re->MakeOverlap()), rig.re->GetIrrep(Spin::None))), rig.re->GetIrrep(Spin::None));
        return cd;
    };
    const std::vector<BasisSet::FoldBlockRef> refs{{nullptr, rig.cx.get()}, {rig.re.get(), nullptr}};
    const BasisSet::PairProjector<dcmplx>* innerStage=rhoP->Stage(refs);
    ASSERT_NE(innerStage, nullptr) << "rho-tilde on GPW blocks names the level collocation as its stage";
    ASSERT_NE(rawP->Stage(refs), nullptr) << "...and so does the raw raster";
    EXPECT_EQ(innerStage->ContentKey(), rawP->Stage(refs)->ContentKey()) << "the two stages are one projection (equal keys)";

    // How many forwards ONE projection of the stage vends (a fresh density).
    Counting stage(*innerStage, nullptr);
    {
        const auto fresh=density();
        (void)fresh->Project(stage);
    }
    const int perProjection=stage.forwards.load();
    ASSERT_GT(perProjection, 0);

    // ρ̃ then the raw raster on ONE density: the stage is projected once, and each finish is the direct answer bit for bit.
    const Counting rho(*rhoP, &stage), raw(*rawP, &stage);
    const auto cd=density();
    const ΔG_Map gotRho=cd->Project(rho).GMap();
    const rvec_t gotRaw=cd->Project(raw).Vector();
    EXPECT_EQ(stage.forwards.load(), 2*perProjection) << "one level collocation for both finishes (the first count was the fresh density's)";
    EXPECT_EQ(rho.forwards.load(), 0) << "rho-tilde never projects directly when it has a stage";
    EXPECT_EQ(raw.forwards.load(), 0) << "...nor does the raw raster";
    // The stage sums the two blocks' levels BEFORE the (linear) finish, the direct route after it: equal to roundoff.  (With one ladder the
    // stage really sums them; the rig's D-blind screen keeps that a reordering only.)
    const double scaleRho=wantRho.MaxAbs(), scaleRaw=wantRaw.MaxAbs();
    const ΔG_Map& w=wantRho.GMap();
    ASSERT_EQ(gotRho.size(), w.size());
    for (const auto& [dm,v] : w) { auto it=gotRho.find(dm); ASSERT_NE(it, gotRho.end()); EXPECT_LE(std::abs(it->second-v), 1e-13*scaleRho); }
    const rvec_t& wr=wantRaw.Vector();
    EXPECT_LE(MaxDiff(gotRaw, wr), 1e-13*scaleRaw);
    // The production projectors (no counter) give the same answers through the density's memo.
    EXPECT_EQ(MaxDiff(density()->Project(*rawP).Vector(), gotRaw), 0.0);

    // ONE block (the k-fold's case: one collocation of the summed density): the finish of the kept levels IS the direct answer, bit for bit.
    tBlocked_CD<dcmplx> one;
    one.Insert(std::unique_ptr<tDM_CD<dcmplx>>(new PeriodicIrrepCD<dcmplx>(Dc, rig.cx.get(), ReadOnly<hmat_t<dcmplx>>(rig.cx->MakeOverlap()), rig.cx->GetIrrep(Spin::None))), rig.cx->GetIrrep(Spin::None));
    const ΔG_Map oneRho=one.Project(*rhoP).GMap(), direct=gc.apply(Dc);
    ASSERT_EQ(oneRho.size(), direct.size());
    for (const auto& [dm,v] : direct) { auto it=oneRho.find(dm); ASSERT_NE(it, oneRho.end()); EXPECT_EQ(it->second, v); }
    EXPECT_EQ(MaxDiff(one.Project(*rawP).Vector(), gc.applyRaw(Dc)), 0.0);
}

TEST(DensityProjectionMemo, ARecordReadAsAnotherRealizationThrows)
{
    const Projections levels(LevelFields{});
    EXPECT_THROW((void)levels.GMap(),   std::logic_error);
    EXPECT_THROW((void)levels.Vector(), std::logic_error);
    EXPECT_THROW((void)levels.Levels().Ball(), std::logic_error) << "an empty collocation has no ladder to finish on";
    const Projections g(ΔG_Map{});
    EXPECT_THROW((void)g.Levels(), std::logic_error);
    EXPECT_TRUE(Projections().IsEmpty());
}
