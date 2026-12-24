// File: src/Calculation/tests/PairRoutingNearNullPolicy.C  The pair routing against the near-null directions (qchem.PairRoutingNearNullPolicy,
// lane S 2026-12-18): the rigorous bound, the pair check at both tolerances on the measured LiCoO2 DZVP ladder (per pair since lane H
// 2026-12-22), the Li bcc case the old plan check missed, and the stated route.
#include "gtest/gtest.h"
import qchem.PairRoutingNearNullPolicy;
import qchem.BasisSet.Gaussian.Lattice.GPWTolerances;   // SpectralReach: the router's reach, the facade's reachAt
import std.compat;

using namespace qchem::policy;

namespace
{
//! The ladder's coarsening law (RasterLadder PlanLevels): L0, then L0/4^k while the level holds the most diffuse pair product p, i.e. while
//! ecut >= 2 p ln(1/eps).  L0 20.78 Ha and p 0.06522 bohr^-2 are LiCoO2 DZVP's round 0 (lane S's routing sweep, 2026-12-18).
RoutingPlan DZVPLevels(double eps, int* calls=nullptr)
{
    if (calls) ++*calls;
    const double floor=2.0*0.06522*std::log(1.0/eps);
    std::vector<double> e{20.78};
    for (double x=20.78/4.0; x>=floor; x/=4.0) e.push_back(x);
    return {e, 0.0};   // the Becke-XC ladder (HartreeOnly): no field floor
}
PairRoutingNearNullInputs DZVP(double eps)
{
    return {.route=PairRoute::Derived, .epsRun=eps, .lambdaMin=1.238e-4, .pairMin=0.06522, .pairs={{0.06522, 0}, {40.0, 4}}};
}
//! The facade's reach: the router's own bound.
double Reach(const PrimitivePairClass& c, double eps) {return qchem::BasisSet::Gaussian::SpectralReach(c.p, c.L, eps);}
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
    const PairRoutingNearNullVerdict v=JudgePairRoutingNearNull(DZVP(1.99e-4), [](double e){return DZVPLevels(e);}, Reach);
    ASSERT_TRUE(v.judged);
    EXPECT_LT(v.epsRef, 1.99e-4);
    EXPECT_DOUBLE_EQ(v.epsRef, v.bound);
    EXPECT_TRUE(v.wouldSwitch);
    EXPECT_EQ(v.nPairs, 2u);
    EXPECT_EQ(v.nMoved, 1u) << "the diffuse pair leaves the 1.299 Ha level; the sharp one stays on L0";
    EXPECT_DOUBLE_EQ(v.worst.p, 0.06522);
    EXPECT_NEAR(v.worstRun, 20.78/16.0, 1e-9);
    EXPECT_NEAR(v.worstRef, 20.78/4.0, 1e-9);
    ASSERT_EQ(v.onlyRun.size(), 1u);
    EXPECT_NEAR(v.onlyRun[0], 20.78/16.0, 1e-9);
    EXPECT_TRUE(v.onlyRef.empty());
}

TEST(PairRoutingNearNull, ARouteThatAlreadyDropsTheCoarseLevelKeepsItsTolerance)
{
    // 3e-5: the measured quotient was already flat (-1.604 Ha to 1e-9): the plans agree, so the run keeps its tolerance.
    const PairRoutingNearNullVerdict v=JudgePairRoutingNearNull(DZVP(3e-5), [](double e){return DZVPLevels(e);}, Reach);
    ASSERT_TRUE(v.judged);
    EXPECT_FALSE(v.wouldSwitch);
    EXPECT_EQ(v.levelsRun, v.levelsRef);
    EXPECT_EQ(v.nMoved, 0u);
}

TEST(PairRoutingNearNull, APairThatChangesLevelInsideAnUnchangedPlanSwitches)
{
    // Li bcc TZV2P + d0.0725 + f0.127 (OpenWork §3A, 2026-12-22): the ladder is {14.26, 3.565} Ha at eps_run AND at eps_ref, so the old plan
    // check kept eps_run, while a d-class pair (p 0.10, L 2: reach 2.83 Ha at 2.72e-5, past 3.565 at the bound ~3.8e-9) changes level.
    PairRoutingNearNullInputs in{.route=PairRoute::Derived, .epsRun=2.72e-5, .lambdaMin=2.45e-6, .pairMin=0.0764,
                                 .pairs={{0.0764, 0}, {0.10, 2}, {0.1652, 3}}};
    const PairRoutingNearNullVerdict v=JudgePairRoutingNearNull(in, [](double){return RoutingPlan{{14.26, 3.565}, 0.0};}, Reach);
    ASSERT_TRUE(v.judged);
    EXPECT_TRUE(v.onlyRun.empty() && v.onlyRef.empty()) << "the plans agree: the old check would keep eps_run";
    EXPECT_TRUE(v.wouldSwitch);
    EXPECT_EQ(v.nMoved, 1u);
    EXPECT_DOUBLE_EQ(v.worst.p, 0.10);
    EXPECT_EQ(v.worst.L, 2);
    EXPECT_DOUBLE_EQ(v.worstRun, 3.565);
    EXPECT_DOUBLE_EQ(v.worstRef, 14.26);
}

TEST(PairRoutingNearNull, TheRoutedLevelIsTheCoarsestAtOrAboveTheReachElseTheFinest)
{
    const std::vector<double> e{20.0, 5.0, 1.25};
    EXPECT_EQ(RoutedLevel(1.0, e), 1.25);
    EXPECT_EQ(RoutedLevel(1.25, e), 1.25);
    EXPECT_EQ(RoutedLevel(4.0, e), 5.0);
    EXPECT_EQ(RoutedLevel(30.0, e), 20.0);
    EXPECT_THROW(RoutedLevel(1.0, {}), std::invalid_argument);
}

TEST(PairRoutingNearNull, ATinyLambdaAloneDoesNotSwitch)
{
    // Li k444's class: lambda_min 1.5e-9 puts the bound far under eps, but a pair too sharp for any coarse level leaves both plans at L0.
    PairRoutingNearNullInputs in{.route=PairRoute::Calibration, .epsRun=1e-7, .lambdaMin=1.5e-9, .pairMin=5.0, .pairs={{5.0, 0}, {9.0, 2}}};
    const PairRoutingNearNullVerdict v=JudgePairRoutingNearNull(in, [](double eps)
    {
        std::vector<double> e{20.78};
        for (double x=20.78/4.0; x>=2.0*5.0*std::log(1.0/eps); x/=4.0) e.push_back(x);
        return RoutingPlan{e, 0.0};
    }, Reach);
    ASSERT_TRUE(v.judged);
    EXPECT_LT(v.epsRef, 1e-10);
    EXPECT_FALSE(v.wouldSwitch);
}

TEST(PairRoutingNearNull, AToleranceUnderTheBoundIsCheckedAgainstItself)
{
    PairRoutingNearNullInputs in=DZVP(1e-12);
    int calls=0;
    const PairRoutingNearNullVerdict v=JudgePairRoutingNearNull(in, [&](double e){return DZVPLevels(e, &calls);}, Reach);
    EXPECT_DOUBLE_EQ(v.epsRef, 1e-12);
    EXPECT_FALSE(v.wouldSwitch);
    EXPECT_EQ(calls, 1);   // one plan: the reference IS the run's tolerance
}

TEST(PairRoutingNearNull, AStatedToleranceIsNotJudged)
{
    PairRoutingNearNullInputs in=DZVP(1.99e-4);
    in.route=PairRoute::Stated;
    int calls=0;
    const PairRoutingNearNullVerdict v=JudgePairRoutingNearNull(in, [&](double e){return DZVPLevels(e, &calls);}, Reach);
    EXPECT_FALSE(v.judged);
    EXPECT_FALSE(v.wouldSwitch);
    EXPECT_EQ(calls, 0);
    PairRoutingNearNullInputs k=DZVP(1.99e-4);
    k.notJudged="stated levels";
    EXPECT_FALSE(JudgePairRoutingNearNull(k, [&](double e){return DZVPLevels(e, &calls);}, Reach).judged);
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

TEST(PairRoutingNearNull, TheRastersFieldFloorSeatsEveryPairWhereTheRouterDoes)
{
    // V_xc on the raster (HartreeXC) seats no pair below RoutingFieldFloor = s ecut_ref beta / (2 alpha_max) = 2/3 ecut_ref, so the
    // diffuse pair that leaves a coarse level in the DZVP plan sits on the reference at both tolerances: no pair moves, the run keeps
    // its tolerance (the router's own rule, which the policy's model omitted until 2026-12-23).
    const double floor=qchem::BasisSet::Gaussian::RoutingFieldFloor(20.78, 2.0/3.0*36.0, 36.0, 2.0);
    EXPECT_DOUBLE_EQ(floor, 20.78*2.0/3.0);
    auto floored=[floor](double e){ RoutingPlan p=DZVPLevels(e); p.floor=floor; return p; };
    const PairRoutingNearNullVerdict v=JudgePairRoutingNearNull(DZVP(1.99e-4), floored, Reach);
    ASSERT_TRUE(v.judged);
    EXPECT_FALSE(v.onlyRun.empty()) << "the plans still differ: the floor, not the plan, keeps the pair on the reference";
    EXPECT_EQ(v.nMoved, 0u);
    EXPECT_FALSE(v.wouldSwitch);
    EXPECT_DOUBLE_EQ(v.floorRun, floor);
    // The same plan without the floor (the Becke-XC ladder) still switches.
    EXPECT_TRUE(JudgePairRoutingNearNull(DZVP(1.99e-4), [](double e){return DZVPLevels(e);}, Reach).wouldSwitch);
}

TEST(PairRoutingNearNull, TheFieldFloorIsZeroForASmoothField)
{
    using namespace qchem::BasisSet::Gaussian;
    EXPECT_EQ(RoutingFieldFloor(20.0, 0.0, 36.0, 2.0), 0.0);
    EXPECT_DOUBLE_EQ(RoutingFieldBeta(-1.0, 2.0/3.0, 36.0), 24.0) << "HartreeXC: the core sharpness of V_xc";
    EXPECT_DOUBLE_EQ(RoutingFieldBeta(0.0, 2.0/3.0, 36.0), 0.0)   << "HartreeOnly: a smooth field, no floor";
    EXPECT_THROW(RoutingFieldFloor(20.0, 1.0, 0.0, 2.0), std::invalid_argument);
}
