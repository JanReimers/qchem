// File: Calculation/tests/PhiTablesPolicy.C  The δ fit's XC orbital tables as a setup policy (lane S 2026-11-19; user via the controller,
// the FINAL SHAPE): auto takes the LOWER PEAK unless the other is faster by more than kPhiSpeedGainThreshold AND fits within
// kPhiPeakHeadroom; a stated value wins, a peculiar stated value warns naming auto's pick; nothing fits => REFUSED ON RESOURCES.
#include <gtest/gtest.h>
#include <stdexcept>
#include <string>
import qchem.PhiTablesPolicy;
import qchem.AuditFootprint;   // MemoryBudget, AvailableMemory
using namespace qchem;
using qchem::BasisSet::PhiFootprint;
using qchem::BasisSet::PhiRealization;

namespace
{
constexpr double GB=1073741824.0;
//! A footprint with \a dense and \a images GB (no transients), \a nComplex complex blocks.
PhiFootprint Foot(double dense, double images, size_t nComplex=8, size_t nReal=0)
{
    PhiFootprint f;
    f.points=1000; f.complexBlocks=nComplex; f.realBlocks=nReal; f.imageSources=1; f.maxFunctions=10;
    f.imagesAvailable=true; f.denseBytes=dense*GB; f.imagesBytes=images*GB; f.sampleStride=1;
    return f;
}
//! A room of \a ram bytes (none held by the run), with \a swap bytes of swap beyond it.
ResourceRoom RoomOf(double ram, double swap=0.0)
{
    ResourceRoom r;
    r.limit={ram, "test"}; r.live={ram, "test"}; r.swap={swap, "test"};
    return r;
}
}

TEST(PhiTablesPolicy, AutoTakesTheLowerPeak)
{
    // Many k-blocks: images lower.  Few: dense lower; the calibrated images gain must beat the threshold AND fit to win.
    EXPECT_EQ(policy::Decide(policy::XCOrbitalTables::Auto, Foot(2.7, 0.4), 9*GB).realization, PhiRealization::Images);
    const auto real=policy::Decide(policy::XCOrbitalTables::Auto, Foot(0.2, 0.4, 0, 1), 9*GB);   // real blocks: no speed gain claimed
    EXPECT_EQ(real.realization, PhiRealization::Dense) << real.why;
    EXPECT_FALSE(real.warn);
}

TEST(PhiTablesPolicy, AutoTakesTheHigherPeakOnlyWhenFasterBeyondTheThresholdAndItFits)
{
    // Images (0.4 GB) above dense (0.3 GB) on 8 complex blocks: inside the calibration's regime, so its speed gain counts.
    const bool calibratedFaster = 1.0/policy::kPhiImagesWallRatio-1.0 > policy::kPhiSpeedGainThreshold;
    const size_t nk=policy::kPhiImagesWallRatioMinComplexBlocks;
    const auto roomy=policy::Decide(policy::XCOrbitalTables::Auto, Foot(0.3, 0.4, nk), 9*GB);
    EXPECT_EQ(roomy.realization, calibratedFaster ? PhiRealization::Images : PhiRealization::Dense) << roomy.why;
    // The same, with too little budget for the higher peak within the headroom: the lower peak wins whatever the speed.
    const auto tight=policy::Decide(policy::XCOrbitalTables::Auto, Foot(0.3, 0.4, nk), 0.6*GB);   // headroom 0.3 GB < the 0.4 GB images peak
    EXPECT_EQ(tight.realization, PhiRealization::Dense) << tight.why;
}

TEST(PhiTablesPolicy, NoSpeedClaimOutsideTheCalibrationsRegime)
{
    // A single complex Γ block (the MnO2 case, controller 2026-11-19): the record shares nothing across k and no run at nk = 1 was measured,
    // so the wall ratio is not claimed and the LOWER peak wins however much budget there is.
    const auto one=policy::Decide(policy::XCOrbitalTables::Auto, Foot(0.65, 2.0, 1), 64*GB);
    EXPECT_EQ(one.realization, PhiRealization::Dense) << one.why;
    EXPECT_FALSE(policy::ImagesWallClaimed(Foot(0.65, 2.0, 1)));
    EXPECT_FALSE(policy::ImagesWallClaimed(Foot(0.65, 2.0, policy::kPhiImagesWallRatioMinComplexBlocks-1)));
    EXPECT_TRUE (policy::ImagesWallClaimed(Foot(0.65, 2.0, policy::kPhiImagesWallRatioMinComplexBlocks)));
    EXPECT_FALSE(policy::ImagesWallClaimed(Foot(0.65, 2.0, policy::kPhiImagesWallRatioMinComplexBlocks, 1))) << "real blocks: unmeasured";
}

TEST(PhiTablesPolicy, TheChoiceReadsTheBudgetNotTheFreeMemory)
{
    // Same input, same budget, different free memory: the same choice (a live-headroom choice moved an anchor, 2026-11-19).  The free
    // memory decides only whether the chosen realization can run at all.
    const size_t nk=policy::kPhiImagesWallRatioMinComplexBlocks;
    const auto a=policy::Decide(policy::XCOrbitalTables::Auto, Foot(0.3, 0.4, nk), 9*GB, 8*GB);
    const auto b=policy::Decide(policy::XCOrbitalTables::Auto, Foot(0.3, 0.4, nk), 9*GB, 0.5*GB);
    EXPECT_EQ(a.realization, b.realization);
    EXPECT_FALSE(a.refuse);
    EXPECT_FALSE(b.refuse) << "0.5 GB free holds either peak (0.3 / 0.4 GB)";
    const auto c=policy::Decide(policy::XCOrbitalTables::Auto, Foot(0.3, 0.4, nk), 9*GB, 0.1*GB);
    EXPECT_EQ(c.realization, a.realization) << "still the budget's choice";
    EXPECT_TRUE(c.refuse) << "0.1 GB free cannot hold it: refused on resources";
}

TEST(PhiTablesPolicy, AStatedValueWinsAndAPeculiarOneWarns)
{
    const auto d=policy::Decide(policy::XCOrbitalTables::Dense, Foot(2.7, 0.4), 9*GB);
    EXPECT_EQ(d.realization, PhiRealization::Dense);
    EXPECT_FALSE(d.warn) << "2.7 GB of 9 is within the headroom";
    const auto dTight=policy::Decide(policy::XCOrbitalTables::Dense, Foot(2.7, 0.4), 4*GB);
    EXPECT_EQ(dTight.realization, PhiRealization::Dense) << "a stated value is never overridden";
    EXPECT_TRUE(dTight.warn);
    EXPECT_NE(dTight.why.find("auto would pick images"), std::string::npos) << dTight.why;
    const auto i=policy::Decide(policy::XCOrbitalTables::Images, Foot(0.3, 0.4, 1), 9*GB);   // one block: images LARGER than dense
    EXPECT_EQ(i.realization, PhiRealization::Images);
    EXPECT_TRUE(i.warn) << "images larger than the dense tables";
    EXPECT_NE(i.why.find("auto would pick"), std::string::npos) << i.why;
}

TEST(PhiTablesPolicy, WithoutImagesDenseIsTheOnlyRealization)
{
    PhiFootprint f=Foot(1.0, 0.0);
    f.imagesAvailable=false;
    const auto r=policy::Decide(policy::XCOrbitalTables::Images, f, 9*GB);
    EXPECT_EQ(r.realization, PhiRealization::Dense);
    EXPECT_TRUE(r.warn) << "a stated images with no images warns";
}

TEST(PhiTablesPolicy, NothingFitsIsRefusedOnResources)
{
    EXPECT_TRUE(policy::Decide(policy::XCOrbitalTables::Auto, Foot(20.0, 5.0), 4*GB).refuse);
    EXPECT_THROW(policy::XCOrbitalTablesPolicy(policy::XCOrbitalTables::Auto, Foot(20.0, 5.0), MemoryBudget{4*GB, "test"}, RoomOf(4*GB)),
                 std::runtime_error);
    EXPECT_EQ(policy::XCOrbitalTablesPolicy(policy::XCOrbitalTables::Auto, Foot(2.7, 0.4), MemoryBudget{9*GB, "test"}, RoomOf(9*GB)),
              PhiRealization::Images);
}

// THE SWAP CEILING (user ruling 2026-12-12; CoO2 on the 30 GB box with 16 GB of swap was refused at "8.02 GB available"): tables that do not
// fit in RAM but fit in RAM + swap are BUILT, with a WARN naming the swap; only beyond RAM + swap is it refused.  The CHOICE stays on RAM.
TEST(PhiTablesPolicy, TablesThatFitOnlyInSwapAreBuiltAndThoseBeyondItAreRefused)
{
    EXPECT_NO_THROW(policy::XCOrbitalTablesPolicy(policy::XCOrbitalTables::Dense, Foot(20.0, 5.0), MemoryBudget{16*GB, "test"}, RoomOf(16*GB, 16*GB)))
        << "20 GB of tables on 16 GB of RAM + 16 GB of swap: built, on the swap";
    EXPECT_THROW(policy::XCOrbitalTablesPolicy(policy::XCOrbitalTables::Dense, Foot(40.0, 5.0), MemoryBudget{16*GB, "test"}, RoomOf(16*GB, 16*GB)),
                 std::runtime_error) << "beyond RAM + swap: refused";
    EXPECT_FALSE(policy::Decide(policy::XCOrbitalTables::Auto, Foot(20.0, 5.0), 16*GB, 32*GB).refuse);
    EXPECT_EQ(policy::Decide(policy::XCOrbitalTables::Auto, Foot(20.0, 5.0), 16*GB, 32*GB).realization, PhiRealization::Images)
        << "the CHOICE reads RAM: the dense tables that would run on the swap are not picked";
}

// THE XC POINTS RETENTION RULE on THE ONE LEDGER (OpenWork row 287, controller 2026-12-16): auto keeps a reference's points across pilot
// rounds while the run -- every point set it holds counted in its own bytes -- sits inside its RAM room, so a cache never lives on the swap;
// a stated value wins either way.  (Was: within 50% of a separate memory budget, which the admissions never read.)
TEST(PhiTablesPolicy, AReferencesPointsAreKeptWhileTheRunSitsInsideItsRAMRoom)
{
    using namespace qchem::policy;
    constexpr double G=1.0e9;
    ResourceRoom box; box.limit={29.63*G, "test"}; box.live={16.44*G, "test"}; box.swap={16.0*GB, "test"};
    box.ownBytes=13.19*G;   // LiCoO2 U0's day-23 run with 7.84 GB retained: inside its 29.63 GB RAM
    EXPECT_TRUE (DecideXCPointsRetention(XCPointsRetention::Auto, box)) << "inside the RAM room: kept (released later only if a reference needs it)";
    box.ownBytes=31.0*G;    // already beyond RAM: on the swap
    EXPECT_FALSE(DecideXCPointsRetention(XCPointsRetention::Auto, box)) << "beyond the RAM room: a cache is not held on the swap";
    EXPECT_TRUE (DecideXCPointsRetention(XCPointsRetention::Keep, box))    << "a stated keep wins";
    box.ownBytes=1.0*G;
    EXPECT_FALSE(DecideXCPointsRetention(XCPointsRetention::Rebuild, box)) << "a stated rebuild wins";
}

// A GGA's tables (lane S 2026-12-01, OpenWork §4 "GGA XC-mesh cost" item 3): Φ and its three ∂Φ take ONE realization and every byte of
// the footprint counts 4x.  The case that motivated it, lane H's Li bcc PBE k666: one atom, 216 complex k-blocks, 5.07 GB of DENSE GGA
// tables, refused on resources; on the images the same tables are one record per direction for the one lattice basis.
TEST(PhiTablesPolicy, AGGAWeighsPhiAndItsGradientAndTakesTheImagesAtADenseKMesh)
{
    const PhiFootprint f=Foot(5.07/4.0, 0.02, 216);          // the dense Φ alone: 1.27 GB; the image record: 20 MB
    const PhiFootprint g=policy::WithGradientTables(f);
    EXPECT_DOUBLE_EQ(g.denseBytes, 4.0*f.denseBytes);
    EXPECT_DOUBLE_EQ(g.imagesBytes, 4.0*f.imagesBytes);
    const auto dec=policy::Decide(policy::XCOrbitalTables::Auto, g, 9*GB, 2*GB);   // 2 GB free: dense (5.07 GB) could not be held
    EXPECT_EQ(dec.realization, PhiRealization::Images) << dec.why;
    EXPECT_FALSE(dec.refuse) << dec.why;
    const auto dense=policy::Decide(policy::XCOrbitalTables::Dense, g, 9*GB, 2*GB);
    EXPECT_TRUE(dense.refuse) << "stated dense at 5.07 GB with 2 GB free must be refused on resources";
}

// THE KEPT STORE (lane S 2026-12-12, CoO2 k444): tables the run's store already holds are reused, not built, so the refusal and the swap
// warning read only the NEW bytes.  18.48 GB of tables already held on a box with 8 GB of room is admitted with nothing new; the choice
// still compares the full peaks.
TEST(PhiTablesPolicy, TablesTheStoreAlreadyHoldsAreNotJudgedAsNew)
{
    PhiFootprint f=Foot(18.48, 30.0);
    EXPECT_TRUE(policy::Decide(policy::XCOrbitalTables::Dense, f, 16*GB, 8*GB).refuse) << "18.48 GB of new tables do not fit in 8 GB";
    f.denseHeldBytes=f.denseBytes;
    EXPECT_FALSE(policy::Decide(policy::XCOrbitalTables::Dense, f, 16*GB, 8*GB).refuse) << "held: nothing new to fit";
    EXPECT_NO_THROW(policy::XCOrbitalTablesPolicy(policy::XCOrbitalTables::Dense, f, MemoryBudget{16*GB, "test"}, RoomOf(8*GB)));
}

// RELEASE ON DEMAND, replayed on LiCoO2 U0's day-23 box (controller 2026-12-12): RAM room 16.44 GB, 16 GiB of swap, 7.84 GB of retained
// point sets.  L77 (estimate 19.70 GB) would swap 3.26 GB: release, and it fits in RAM (the run's own falls by the 7.84 GB freed).  L89
// (26.23 GB) still swaps after the release, but less.  Nothing retained, or a reference that fits in RAM: nothing released.
TEST(PhiTablesPolicy, RetainedPointSetsAreReleasedOnlyBeforeAReferenceThatWouldSwap)
{
    constexpr double G=1.0e9;
    ResourceRoom box; box.limit={29.63*G, "test"}; box.ownBytes=13.19*G; box.live={16.44*G, "test"}; box.swap={16.0*GB, "test"};
    EXPECT_TRUE(policy::ReleaseRetainedForReference(19.70*G, box, 7.84*G));
    ResourceRoom released=box; released.ownBytes-=7.84*G;
    EXPECT_FALSE(ExpectSwap(19.70*G, released).Swaps()) << "L77 fits in RAM once the retained sets are released";
    EXPECT_TRUE(policy::ReleaseRetainedForReference(26.23*G, box, 7.84*G));
    EXPECT_LT(ExpectSwap(26.23*G, released).bytes, ExpectSwap(26.23*G, box).bytes) << "L89 still swaps, less";
    EXPECT_FALSE(policy::ReleaseRetainedForReference(19.70*G, box, 0.0)) << "nothing retained, nothing to release";
    EXPECT_FALSE(policy::ReleaseRetainedForReference(10.0*G, box, 7.84*G)) << "a reference that fits in RAM keeps the cache";
}
