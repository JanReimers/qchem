// File: src/Calculation/tests/QuotientLadderPolicy.C  The quotient range audit's setup ladder (qchem.QuotientLadderPolicy, lane H 2026-12-23):
// rebuild a rung finer or refuse, on the measured beta-MnO2 dense-d sequences, and the "To fix this" each refusal names.  These are the short
// gates for what three _Long MnO2 runs used to carry end to end (GPW_MnO2 ..._RefusesAnAliasedVlongAtSetup_Long, ..._StatedRasterIs..._Long,
// ..._LadderStopsWhenARungStopsHelping_Long): the l-aware routing (land150) seats V_long finer at any stated tolerance, so those decks no longer
// alias and the rule had no live gate (OpenWork §3A, the land150 tier escape).
#include "gtest/gtest.h"
import qchem.QuotientLadderPolicy;
import std.compat;

using namespace qchem::policy;

namespace
{
constexpr double kCap=14.17;   // beta-MnO2 dense-d: the conditioning cap the ladder stops at (ln(1/lambda_min), lambda_min 7.0e-7)

QuotientLadderInputs RunChosen(double excess, double xHad, std::optional<double> previous=std::nullopt)
{
    return {.excess=excess, .onARaster=true, .runChoseRasters=true, .xHad=xHad, .xCap=kCap, .previousExcess=previous};
}
QuotientLadderFixContext VlongContext(double xHad)
{
    return {.key="solid.tolerances.vlocRasterX", .xHad=xHad, .xCap=kCap, .lambdaMin=7.04e-7, .vlocEps=1e-3, .pairRoutingEps=1e-2};
}
bool Has(const std::string& s, const std::string& what) { return s.find(what)!=std::string::npos; }
}

// The run chose the raster and the first audit finds V_long outside (lane H 2026-11-27: x 4.0, excess 2.9e-5): one rung finer, x 6.0.
TEST(QuotientLadder, ARunChosenRasterIsRebuiltOneRungFiner)
{
    const QuotientLadderVerdict v=JudgeQuotientLadder(RunChosen(2.9e-5, 4.0));
    EXPECT_EQ(v.action, QuotientLadderAction::Rebuild) << NameOf(v.action);
    EXPECT_DOUBLE_EQ(v.xNew, 4.0+kQuotientRasterRung);
    EXPECT_THROW((void)QuotientLadderFix(v, VlongContext(4.0)), std::logic_error) << "a rebuild has no fix to name";
}

// A rung never overshoots the cap: from x 13 the next is the cap itself, and at the cap the ladder refuses.
TEST(QuotientLadder, TheRungIsCappedAndAtTheCapTheLadderRefuses)
{
    const QuotientLadderVerdict up=JudgeQuotientLadder(RunChosen(1e-6, 13.0));
    ASSERT_EQ(up.action, QuotientLadderAction::Rebuild);
    EXPECT_DOUBLE_EQ(up.xNew, kCap);

    const QuotientLadderVerdict at=JudgeQuotientLadder(RunChosen(1e-6, kCap, 1e-5));   // still helping (10x), but no raster left to raise
    ASSERT_EQ(at.action, QuotientLadderAction::RefuseAtCap) << NameOf(at.action);
    const std::string fix=QuotientLadderFix(at, VlongContext(kCap));
    EXPECT_TRUE(Has(fix, "solid.tolerances.vlocEps")) << fix;
    EXPECT_TRUE(Has(fix, "solid.tolerances.pairRoutingEps")) << fix;
    EXPECT_FALSE(Has(fix, "did not halve")) << "at the cap the rung did help: " << fix;
}

// THE STALL, on the two measured sequences.  A rung that helps (2.9e-5 -> 6.1e-7, 48x) earns the next; one that stops (lane H 2026-11-27,
// 6.1e-7 -> 5.9e-7; lane A 2026-12-11, 6.26e-7 -> 6.33e-7) is refused naming the routing tolerances, not the raster.
TEST(QuotientLadder, ARungThatDoesNotHalveTheExcessStopsTheLadder)
{
    EXPECT_EQ(JudgeQuotientLadder(RunChosen(6.1e-7, 6.0, 2.9e-5)).action, QuotientLadderAction::Rebuild);
    for (const auto& [prev, now] : {std::pair{6.1e-7, 5.9e-7}, std::pair{6.26e-7, 6.33e-7}})
    {
        const QuotientLadderVerdict v=JudgeQuotientLadder(RunChosen(now, 6.0, prev));
        ASSERT_EQ(v.action, QuotientLadderAction::RefuseStalled) << prev << " -> " << now << ": " << NameOf(v.action);
        const std::string fix=QuotientLadderFix(v, VlongContext(6.0));
        EXPECT_TRUE(Has(fix, "did not halve the excess")) << fix;
        EXPECT_TRUE(Has(fix, "solid.tolerances.vlocEps, here 0.001")) << fix;
        EXPECT_TRUE(Has(fix, "solid.tolerances.pairRoutingEps, here 0.01")) << fix;
    }
    // The boundary is the named calibration: exactly half earns the next rung, a hair over it stalls.
    EXPECT_EQ(JudgeQuotientLadder(RunChosen(kQuotientLadderStall*1e-6, 6.0, 1e-6)).action, QuotientLadderAction::Rebuild);
    EXPECT_EQ(JudgeQuotientLadder(RunChosen(kQuotientLadderStall*1e-6*(1.0+1e-9), 6.0, 1e-6)).action, QuotientLadderAction::RefuseStalled);
}

// A STATED raster is the deck's choice: never rebuilt, refused naming the key to raise (lane A 2026-12-11: stated x 4, excess 6.26e-7).
// It is refused even on the first audit and even far under the cap: the stated check comes before the ladder's.
TEST(QuotientLadder, AStatedRasterIsRefusedNamingTheKeyToRaise)
{
    QuotientLadderInputs in=RunChosen(6.26e-7, 4.0);
    in.runChoseRasters=false;
    const QuotientLadderVerdict v=JudgeQuotientLadder(in);
    ASSERT_EQ(v.action, QuotientLadderAction::RefuseStated) << NameOf(v.action);
    const std::string fix=QuotientLadderFix(v, VlongContext(4.0));
    EXPECT_TRUE(Has(fix, "raise solid.tolerances.vlocRasterX")) << fix;
    EXPECT_TRUE(Has(fix, "stated x 4")) << fix;
    EXPECT_TRUE(Has(fix, "state an accuracy target")) << fix;
}

// A term no raster assembles (RasterRole None: Kinetic, V_short, the nonlocal PP) cannot be cured by a finer raster: refused, trim named.
TEST(QuotientLadder, ATermOnNoRasterIsRefusedNamingTheTrim)
{
    QuotientLadderInputs in=RunChosen(1e-5, 4.0);
    in.onARaster=false;
    const QuotientLadderVerdict v=JudgeQuotientLadder(in);
    ASSERT_EQ(v.action, QuotientLadderAction::RefuseNoRaster) << NameOf(v.action);
    const std::string fix=QuotientLadderFix(v, {});
    EXPECT_TRUE(Has(fix, "basis.autoTrim")) << fix;
    EXPECT_FALSE(Has(fix, "raise")) << "no raster to raise: " << fix;
}
