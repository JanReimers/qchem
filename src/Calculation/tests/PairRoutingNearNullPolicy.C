// File: src/Calculation/tests/PairRoutingNearNullPolicy.C  The pair routing against the near-null directions (qchem.PairRoutingNearNullPolicy,
// lane S 2026-12-18): the rigorous bound, the ladder check at both tolerances on the measured LiCoO2 DZVP ladder, and the stated route.
#include "gtest/gtest.h"
import qchem.PairRoutingNearNullPolicy;
import std.compat;

using namespace qchem::policy;

namespace
{
//! The ladder's coarsening law (RasterLadder PlanLevels): L0, then L0/4^k while the level holds the most diffuse pair product p, i.e. while
//! ecut >= 2 p ln(1/eps).  L0 20.78 Ha and p 0.06522 bohr^-2 are LiCoO2 DZVP's round 0 (lane S's routing sweep, 2026-12-18).
std::vector<double> DZVPLevels(double eps, int* calls=nullptr)
{
    if (calls) ++*calls;
    const double floor=2.0*0.06522*std::log(1.0/eps);
    std::vector<double> e{20.78};
    for (double x=20.78/4.0; x>=floor; x/=4.0) e.push_back(x);
    return e;
}
PairRoutingNearNullInputs DZVP(double eps)
{
    return {.route=PairRoute::Derived, .epsRun=eps, .lambdaMin=1.238e-4, .pairMin=0.06522};
}
} // anon

TEST(PairRoutingNearNull, TheBoundHoldsTheAmplifiedErrorUnderAQuarterGap)
{
    EXPECT_DOUBLE_EQ(NearNullRoutingEps(1.238e-4, 0.1, 16.0), 1.238e-4*0.025/16.0);
    EXPECT_THROW(NearNullRoutingEps(0.0, 0.1, 16.0), std::invalid_argument);
    EXPECT_THROW(NearNullRoutingEps(1e-4, 0.0, 16.0), std::invalid_argument);
}

TEST(PairRoutingNearNull, TheDerivedDZVPRouteWouldDropTheCoarseLevelThatSeatsTheNearNullPairs)
{
    // The sweep's ladder at the derived 1.99e-4 keeps 1.299 Ha (the quotient read -3.75 Ha); at the bound (~1.9e-7) that level is gone.
    const PairRoutingNearNullVerdict v=JudgePairRoutingNearNull(DZVP(1.99e-4), [](double e){return DZVPLevels(e);});
    ASSERT_TRUE(v.judged);
    EXPECT_LT(v.epsRef, 1.99e-4);
    EXPECT_DOUBLE_EQ(v.epsRef, v.bound);
    EXPECT_TRUE(v.wouldSwitch);
    ASSERT_EQ(v.onlyRun.size(), 1u);
    EXPECT_NEAR(v.onlyRun[0], 20.78/16.0, 1e-9);
    EXPECT_TRUE(v.onlyRef.empty());
}

TEST(PairRoutingNearNull, ARouteThatAlreadyDropsTheCoarseLevelKeepsItsTolerance)
{
    // 3e-5: the measured quotient was already flat (-1.604 Ha to 1e-9): the plans agree, so the run keeps its tolerance.
    const PairRoutingNearNullVerdict v=JudgePairRoutingNearNull(DZVP(3e-5), [](double e){return DZVPLevels(e);});
    ASSERT_TRUE(v.judged);
    EXPECT_FALSE(v.wouldSwitch);
    EXPECT_EQ(v.levelsRun, v.levelsRef);
}

TEST(PairRoutingNearNull, ATinyLambdaAloneDoesNotSwitch)
{
    // Li k444's class: lambda_min 1.5e-9 puts the bound far under eps, but a pair too sharp for any coarse level leaves both plans at L0.
    PairRoutingNearNullInputs in{.route=PairRoute::Calibration, .epsRun=1e-7, .lambdaMin=1.5e-9, .pairMin=5.0};
    const PairRoutingNearNullVerdict v=JudgePairRoutingNearNull(in, [](double eps)
    {
        std::vector<double> e{20.78};
        for (double x=20.78/4.0; x>=2.0*5.0*std::log(1.0/eps); x/=4.0) e.push_back(x);
        return e;
    });
    ASSERT_TRUE(v.judged);
    EXPECT_LT(v.epsRef, 1e-10);
    EXPECT_FALSE(v.wouldSwitch);
}

TEST(PairRoutingNearNull, AToleranceUnderTheBoundIsCheckedAgainstItself)
{
    PairRoutingNearNullInputs in=DZVP(1e-12);
    int calls=0;
    const PairRoutingNearNullVerdict v=JudgePairRoutingNearNull(in, [&](double e){return DZVPLevels(e, &calls);});
    EXPECT_DOUBLE_EQ(v.epsRef, 1e-12);
    EXPECT_FALSE(v.wouldSwitch);
    EXPECT_EQ(calls, 1);   // one plan: the reference IS the run's tolerance
}

TEST(PairRoutingNearNull, AStatedToleranceIsNotJudged)
{
    PairRoutingNearNullInputs in=DZVP(1.99e-4);
    in.route=PairRoute::Stated;
    int calls=0;
    const PairRoutingNearNullVerdict v=JudgePairRoutingNearNull(in, [&](double e){return DZVPLevels(e, &calls);});
    EXPECT_FALSE(v.judged);
    EXPECT_FALSE(v.wouldSwitch);
    EXPECT_EQ(calls, 0);
    PairRoutingNearNullInputs k=DZVP(1.99e-4);
    k.notJudged="stated levels";
    EXPECT_FALSE(JudgePairRoutingNearNull(k, [&](double e){return DZVPLevels(e, &calls);}).judged);
    EXPECT_EQ(calls, 0);
}

TEST(PairRoutingNearNull, OnlyADerivedRouteOverABasisRecipeSwitches)
{
    // The controller's ruling (2026-12-18): the report-only sweep found no calibration-route case that would switch, so the switch is
    // derived-only; the calibration route's row says what it would do.  A pre-built basis cannot be remade at eps_ref.
    PairRoutingNearNullInputs in=DZVP(1.99e-4);
    EXPECT_EQ(ActionFor(in, true),  PairRoutingAction::Switch);
    EXPECT_EQ(ActionFor(in, false), PairRoutingAction::PreBuilt);
    in.route=PairRoute::Calibration;
    EXPECT_EQ(ActionFor(in, true),  PairRoutingAction::NotApplied);
    in.route=PairRoute::Stated;
    EXPECT_EQ(ActionFor(in, true),  PairRoutingAction::NotApplied);
}
