// File: Calculation/tests/PPBasisCorePolicy.C  Policy PPBasisCoreMismatch: the statistic alpha_max x r_loc^2 off a basis file and the GTH
// table, and its threshold kPPCoreExponentRatio against the measurement record at its declaration.
#include <gtest/gtest.h>
#include <string>
#include <vector>
import qchem.PPBasisCorePolicy;

using namespace qchem;

//! The case that swapped a 14 GB box: Si DZVP (all-electron) under Si q4.  alpha_max is the file's steepest Si primitive, r_loc the GTH
//! table's (LDA Si q4: 0.44), and the ratio is far over the threshold.  The matched valence basis reads O(1).
TEST(PPBasisCorePolicy, AnAllElectronBasisReadsFarAboveTheThresholdAndAMatchedOneFarBelow)
{
    const auto ae=policy::MeasurePPCoreRatios("dzvp.bsd", {{"Si",4}}, "LDA");
    ASSERT_EQ(ae.size(), 1u);
    EXPECT_EQ(ae[0].element, "Si");
    EXPECT_NEAR(ae[0].alphaMax, 17269.0, 1.0) << "DZVP Si's steepest primitive";
    EXPECT_NEAR(ae[0].rLoc, 0.44, 0.01) << "GTH-LDA Si q4";
    EXPECT_GT(ae[0].Ratio(), 1.0e3);
    EXPECT_GT(ae[0].Ratio(), policy::kPPCoreExponentRatio);
    const auto pv=policy::MeasurePPCoreRatios("sipp.bsd", {{"Si",4}}, "LDA");
    ASSERT_EQ(pv.size(), 1u);
    EXPECT_LT(pv[0].Ratio(), 1.0);
    EXPECT_LT(pv[0].Ratio(), policy::kPPCoreExponentRatio);
}

//! A PP that removes no core (Li q3, H q1) pairs correctly with an all-electron basis: not measured, so never warned on.
TEST(PPBasisCorePolicy, APPThatRemovesNoCoreIsNotMeasured)
{
    EXPECT_TRUE(policy::MeasurePPCoreRatios("dzvp.bsd", {{"Li",3}, {"H",1}}, "LDA").empty());
    EXPECT_EQ(policy::MeasurePPCoreRatios("dzvp.bsd", {{"Li",3}, {"O",6}}, "LDA").size(), 1u) << "O q6 removes the 1s core";
}

//! The threshold sits in the measured gap (the record at its declaration): the highest matched valence file reads 10.1 (Cu q11,
//! valence_lowq_tm) and the lowest all-electron one 285 (Ne q8, dzvp).  Both ends re-measured here, so a moved file shows up.
TEST(PPBasisCorePolicy, TheThresholdSitsInTheMeasuredGap)
{
    const auto cu=policy::MeasurePPCoreRatios("valence_lowq_tm.bsd", {{"Cu",11}}, "LDA");
    ASSERT_EQ(cu.size(), 1u);
    EXPECT_NEAR(cu[0].Ratio(), 10.1, 0.1);
    const auto ne=policy::MeasurePPCoreRatios("dzvp.bsd", {{"Ne",8}}, "LDA");
    ASSERT_EQ(ne.size(), 1u);
    EXPECT_NEAR(ne[0].Ratio(), 285.0, 1.0);
    EXPECT_LT(cu[0].Ratio()*4.0, policy::kPPCoreExponentRatio) << "about 5x clear of the matched side";
    EXPECT_GT(ne[0].Ratio()/4.0, policy::kPPCoreExponentRatio) << "about 5x clear of the all-electron side";
}

//! A species the file lacks is skipped (coverage is BasisCoverage's refusal); SteepestExponents names each species it finds.
TEST(PPBasisCorePolicy, AMissingSpeciesIsSkippedAndSteepestExponentsNamesEachFound)
{
    EXPECT_TRUE(policy::MeasurePPCoreRatios("sipp.bsd", {{"Xe",8}}, "LDA").empty());
    const auto s=policy::SteepestExponents("dzvp.bsd", {{"Si",4}, {"O",6}});
    ASSERT_EQ(s.size(), 2u);
    EXPECT_EQ(s[0].first, "Si");
    EXPECT_NEAR(s[0].second, 17269.0, 1.0);
    EXPECT_EQ(s[1].first, "O");
    EXPECT_GT(s[1].second, 1.0e3);
}
