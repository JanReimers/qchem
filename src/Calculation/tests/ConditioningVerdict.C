// File: Calculation/tests/ConditioningVerdict.C  POLICY ConditioningVerdict (qchem.ConditioningVerdictPolicy) on the MEASURED readings it was
// calibrated from (lane S 2026-12-17, ConditioningMeasure.* on lane-s-condmeasure): the prediction, the quiet cases, the refusals.
#include <gtest/gtest.h>
#include <cmath>
#include <string>
import qchem.ConditioningVerdictPolicy;
import qchem.Policy;
import qchem.Reporting;

using namespace qchem;
using namespace qchem::policy;

namespace
{
ConditioningInputs Inputs(double aliasShift, double x, double frontier, bool smeared=false)
{
    ConditioningInputs in;
    in.alias.maxShift=aliasShift; in.alias.lambda=7e-7; in.alias.weyl=4e2;
    in.xRun=x; in.frontier=frontier; in.smeared=smeared; in.target=6e-5; in.lambdaMin=7e-7;
    return in;
}
}

// beta-MnO2 dense-d (its deck smears at kT 1e-3, so the frontier is the width): at x 14 the alias pair reads 2.0e-3 against 2.5e-4; the floor
// slope (0.7) predicts x 16.95.  The sweep's own decay from x 14 (c 0.77 to x 22) puts the shift there at 2.1e-4: it meets 2.5e-4.
TEST(ConditioningVerdict, DenseDPredictsARasterThatMeetsTheFrontier)
{
    report::Run run("ConditioningVerdict dense-d");
    const ConditioningDecision d=JudgeConditioning(Inputs(1.97e-3, 14.0, 1e-3, true));
    EXPECT_GE(d.xRaster, 16.5);
    EXPECT_LE(d.xRaster, kConditioningXCap);
    EXPECT_LT(1.97e-3*std::exp(-0.77*(d.xRaster-14.0)), 1e-3/kConditioningStabilityMargin) << "the measured decay meets the frontier there";
    EXPECT_FALSE(d.ballUp);
    // With the sweep's two pairs (x 9: 6.3e-2, x 14: 1.97e-3; slope 0.69, under the floor: the plateau step), still in range.
    ConditioningInputs two=Inputs(1.97e-3, 14.0, 1e-3, true); two.before=std::pair{9.0, 6.3e-2};
    const double x2=JudgeConditioning(two).xRaster;
    EXPECT_GE(x2, 16.5);
    EXPECT_LE(x2, kConditioningXCap);
}

// From the plateau (x 4: 0.136) the floor slope predicts a raster past the plateau, never one inside it.
TEST(ConditioningVerdict, FromThePlateauThePredictionLeavesIt)
{
    report::Run run("ConditioningVerdict plateau");
    const double x=PredictConditioningRaster(0.136, 4.0, 2.5e-4, std::nullopt);
    EXPECT_GT(x, 9.0) << "the measured plateau ends near x 9";
    EXPECT_GE(PredictConditioningRaster(6.3e-2, 9.0, 2.5e-4, std::pair{4.0, 0.136}), 9.0+kConditioningPlateauStep) << "a sub-floor slope: the plateau step";
    EXPECT_EQ(PredictConditioningRaster(1e-5, 20.0, 2.5e-4, std::nullopt), 0.0) << "a reading under the limit demands nothing";
}

// NaF (gap 0.23) from x 8 up and LiCoO2 DZVP (gap 0.132) from x 5 up are QUIET: no raise, no ball (measured 2.4e-2 / 2.0e-2 and below).
TEST(ConditioningVerdict, NaFAndLiCoO2DZVPAreQuietFromAModestRaster)
{
    report::Run run("ConditioningVerdict quiet");
    for (auto [shift, x, gap] : {std::tuple{2.36e-2, 8.0, 0.2305}, std::tuple{2.11e-4, 8.0, 0.2305}, std::tuple{1.98e-2, 5.0, 0.1318}, std::tuple{4.85e-5, 10.0, 0.1318}})
    {
        ConditioningInputs in=Inputs(shift, x, gap); in.target=1e-4;
        const ConditioningDecision d=JudgeConditioning(in);
        EXPECT_EQ(d.xRaster, 0.0) << "x " << x << " shift " << shift;
        EXPECT_FALSE(d.ballUp);
    }
    // ... and their starting rasters are NOT quiet: NaF x 0 reads 0.27 against 0.23, LiCoO2 DZVP x 0 0.108 against 0.132.
    EXPECT_GT(JudgeConditioning(Inputs(0.27, 0.0, 0.2305)).xRaster, 0.0);
    EXPECT_GT(JudgeConditioning(Inputs(0.108, 0.0, 0.1318)).xRaster, 0.0);
}

// A STATED raster that breaches is REFUSED by name, with the key to raise; so is a breach at the cap (the basis, not the raster).
TEST(ConditioningVerdict, AStatedCoarseRasterAndTheCapAreRefusedByName)
{
    report::Run run("ConditioningVerdict refusals");
    ConditioningInputs stated=Inputs(0.136, 4.0, 1e-3, true); stated.rasterStated=true;
    try { (void)JudgeConditioning(stated); ADD_FAILURE() << "a stated coarse raster on dense-d is refused"; }
    catch (const policy::Refused& e)
    {
        const std::string w=e.what();
        EXPECT_EQ(e.Name(), "ConditioningVerdict") << w;
        EXPECT_NE(w.find("rasterX"), std::string::npos) << "names the key: " << w;
        EXPECT_NE(w.find("To fix this, please"), std::string::npos) << w;
    }
    ConditioningInputs cap=Inputs(5e-3, kConditioningXCap, 1e-3, true);
    try { (void)JudgeConditioning(cap); ADD_FAILURE() << "a breach at the cap is the basis's"; }
    catch (const policy::Refused& e)
    {
        const std::string w=e.what();
        EXPECT_NE(w.find("trim"), std::string::npos) << "names the trim: " << w;
        EXPECT_NE(w.find("1e-6"), std::string::npos) << "cites the [basis trim] floor: " << w;
    }
    // A STATED ball that breaches is honoured and warned (the ball's own stated-miss rule), never raised.
    ConditioningInputs ball=Inputs(1e-6, 14.0, 1e-3, true); ball.ball.maxShift=1e-2; ball.ballStated=true;
    EXPECT_FALSE(JudgeConditioning(ball).ballUp);
}

// With no frontier to hold (a hole, or a metal at kT 0) stability is not judged; accuracy still is.
TEST(ConditioningVerdict, NoFrontierJudgesAccuracyOnly)
{
    report::Run run("ConditioningVerdict no frontier");
    ConditioningInputs in=Inputs(0.5, 4.0, 0.0);
    EXPECT_EQ(JudgeConditioning(in).xRaster, 0.0) << "no gap: the shift alone decides nothing";
    in.alias.occShift=1e-3;   // over the target 6e-5
    EXPECT_GT(JudgeConditioning(in).xRaster, 4.0) << "the accuracy miss raises one rung";
}
