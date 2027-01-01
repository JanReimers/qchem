// File: Calculation/tests/BeckeMeshClimb.C  The one-round Becke climb (qchem.BeckeMeshClimb: qchem.Climb's Becke client; ported from
// src/Mesh/tests/BeckeClimbTests.C with V-PILOT-CLIMB step 2) on a synthetic error model: a pure function, no Hamiltonian.
//
// The model: a rung's V_xc error is an angular part a(L) plus a radial part r(nR), each falling geometrically along its axis, so the rung
// difference on one axis is exactly that axis's error minus the next rung's -- and the geometric tail estimate is EXACT.  The climb must
// then stop at the cheapest rung that meets the target on both axes, never earlier.
#include "gtest/gtest.h"
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>
#include <utility>
import qchem.BeckeMeshClimb;
import qchem.Reporting;   // report::json: the step record's audit key
import qchem.Policy;      // policy::Rows: the QuadratureMeshErrorSum row
import qchem.Mesh.Recipe;   // MeshParams and the mesh kinds (V-MESH-FACTORY step 5: qchem.Mesh no longer re-exports it)

using namespace qchem;
using qcMesh::MeshParams;

namespace
{
const int kDeg[]={29,35,41,47,53,65,77,89};
const int kRad[]={40,60,80,100,120,140};
int AngIndex(int L) {for (int i=0;i<8;++i) if (kDeg[i]==L) return i; ADD_FAILURE()<<"degree "<<L<<" is not a ladder rung"; return 0;}
int RadIndex(int n) {for (int i=0;i<6;++i) if (kRad[i]==n) return i; ADD_FAILURE()<<"count "<<n<<" is not a ladder rung"; return 0;}

//! The synthetic surface: error(L, nR) = A f^iL + B g^iR (both parts positive, so a difference is the parts' difference).
struct Model
{
    double A, f, B, g;
    double Ang(int L) const {return A*std::pow(f, AngIndex(L));}
    double Rad(int n) const {return B*std::pow(g, RadIndex(n));}
    double Error(const MeshParams& m) const {return Ang(m.angularDegree)+Rad(m.nRadial);}
    //! max|ΔH| between two rungs: |error(a) - error(b)|, and the climb asks only for one-axis neighbours
    double Distance(const MeshParams& a, const MeshParams& b) const {return std::fabs(Error(a)-Error(b));}
};

MeshParams Rung(int nR, int L)
{
    MeshParams m=qcMesh::BeckeXCParams();   // the production recipe (a Becke cellKind is recipe-stated)
    m.nRadial=nR;
    m.angularDegree=L;
    m.angular=qcMesh::AngularKind::Lebedev;
    return m;
}

//! The climb on a distance that answers a bare double or a ClimbDifference (no refusal).
template <class F>
BeckeMeshClimb ClimbOn(const MeshParams& start, double target, const qcMesh::BeckeLadderCalibration& cal, F&& f, int maxRaises,
                       const BeckeAngularRuleQuery& ruleOn={}, const BeckeMeshClimb* before=nullptr)
{
    const BeckeMeshDistance d=[&](const MeshParams& a, const MeshParams& b){return Outcome<ClimbDifference, ClimbRefusal>::Ok(ClimbDifference(f(a,b)));};
    // THE LOOK-PAST MACHINERY with the early bound OFF: these tests are about the chain, the roundoff, rule (A) and the carry, which still
    // run whenever the bound fails; the bound's own gates (production setting) are the EarlyBound tests below.
    return ClimbBeckeMesh(start, target, cal, d, maxRaises, ruleOn, before, {}, 0, ClimbRules::EarlyBound::Off);
}
using End=ClimbResult::End;

//! The climb's first step on \a axis (the radial axis is read first: the sum rule judges the angular one on what it leaves).
template <class C>
auto& First(C& climb, const std::string& axis)
{
    for (auto& s : climb.result.steps) if (s.axisName==axis) return s;
    throw std::logic_error("no "+axis+" step");
}
}

TEST(BeckeMeshClimb, TheTailEstimateIsTheGeometricTailAndFallsBackToTheDifference)
{
    EXPECT_DOUBLE_EQ(ClimbTailEstimate(1e-5, std::nullopt), 1e-5) << "first measurement on an axis: no ratio yet";
    EXPECT_NEAR(ClimbTailEstimate(1e-5, 4e-5), 1e-5/(1.0-0.25), 1e-20) << "r = 1/4: the tail is d/(1 - r)";
    EXPECT_DOUBLE_EQ(ClimbTailEstimate(4e-5, 1e-5), 4e-5) << "r >= 1 (not converging): the difference itself";
    EXPECT_GT(ClimbTailEstimate(2.9e-5, 3.0e-5), 1e-4) << "r near 1 forces a raise, never an early stop";
}

TEST(BeckeMeshClimb, ItStopsWhereBothAxesEstimatesMeetTheTarget)
{
    const qcMesh::BeckeLadderCalibration cal;
    const Model m{.A=3e-4, .f=0.4, .B=2e-4, .g=0.2};
    const double target=1e-5;
    const auto R=ClimbOn(Rung(40,29), target, cal, [&](const MeshParams& a, const MeshParams& b){return m.Distance(a,b);}, 0);
    ASSERT_EQ(R.result.end, End::Settled) << R.result.why;
    ASSERT_GE(R.result.steps.size(), 2u);
    for (size_t k=R.result.steps.size()-2;k<R.result.steps.size();++k)
    {
        EXPECT_FALSE(R.result.steps[k].over) << R.result.steps[k].axisName;
        EXPECT_TRUE(R.Mesh(R.result.steps[k].rung).nRadial==R.Stop().nRadial && R.Mesh(R.result.steps[k].rung).angularDegree==R.Stop().angularDegree) << "the last round audits the stop";
    }
    // What the rule GUARANTEES on a geometric surface: each axis's own error within target/(1 - r) -- the estimate is the exact tail when it has a
    // ratio, and the bare difference (an under-read by 1 - r) when it has none (see the next test).
    EXPECT_LE(m.Ang(R.Stop().angularDegree), target/(1.0-m.f));
    EXPECT_LE(m.Rad(R.Stop().nRadial), target/(1.0-m.g));
    EXPECT_EQ(R.result.raises, AngIndex(R.Stop().angularDegree)+RadIndex(R.Stop().nRadial)) << "every raise is one rung on one axis";
    EXPECT_EQ(R.result.steps.size(), size_t(2*(R.result.raises+1))) << "two audits per rung visited, each axis against its rung above";
    for (const auto& s : R.result.steps) EXPECT_EQ(s.over, s.tailEstimate>s.allowance);
    ASSERT_TRUE(R.result.errorSum);
    EXPECT_LE(*R.result.errorSum, target) << "the two errors together (Judge::Sum)";
}

//! THE SUM RULE IS THE BECKE CLIMB'S DEFAULT, and it files itself: both errors planted under the target, their sum over it.  The policy row
//! names the two errors, the sum, the target and the axis raised; a climb that settles on the sum without a raise files nothing.
TEST(BeckeMeshClimb, TheSumOfTheTwoErrorsIsJudgedAndTheRaiseIsFiledUnderPolicy)
{
    const qcMesh::BeckeLadderCalibration cal;
    const Model m{.A=8e-6, .f=0.01, .B=6e-6, .g=0.01};   // the angular error is the larger
    const auto dist=[&](const MeshParams& a, const MeshParams& b)
        {return a.nRadial==b.nRadial ? std::fabs(m.Ang(a.angularDegree)-m.Ang(b.angularDegree)) : std::fabs(m.Rad(a.nRadial)-m.Rad(b.nRadial));};
    const auto name=[](const MeshParams& p){return std::to_string(p.nRadial)+"/"+std::to_string(p.angularDegree);};
    const auto rows=[&](double target, bool stated)
    {
        report::Begin("sum rule");
        const BeckeMeshClimb R=ClimbOn(Rung(40,29), target, cal, dist, 0);
        R.ReportErrorSum(target, stated, name);
        auto r=policy::Rows(report::CurrentRunReport(), "QuadratureMeshErrorSum");
        report::End();
        return std::pair(name(R.Stop()), r);
    };
    const auto [stop, filed]=rows(1e-5, false);
    EXPECT_EQ(stop, "40/35");
    ASSERT_EQ(filed.size(), 1u);
    EXPECT_NE(filed[0].dump().find("the angular axis is raised from 40/29"), std::string::npos) << filed[0].dump();
    EXPECT_TRUE(rows(2e-5, false).second.empty()) << "the sum meets the target: nothing to decide";
    const auto asStated=rows(1e-5, true).second;
    ASSERT_EQ(asStated.size(), 1u);
    EXPECT_NE(asStated[0].dump().find("never raised"), std::string::npos) << asStated[0].dump();
}

TEST(BeckeMeshClimb, TheAngularAxisLooksOneRungPastAFirstMeasurementTheRadialStillUnderReads)
{
    // An axis's FIRST measurement has no ratio, so its bare difference d = error x (1 - r) UNDER-reads a geometric tail.  The angular axis
    // (rule families switch along it) now measures the ratio one rung past and settles only on d/(1 - r) (lane S 2026-12-03, the NaF PBE
    // tier escape); the radial axis keeps the single difference (one family, smooth), so its under-read is still bounded by 1/(1 - r).
    const qcMesh::BeckeLadderCalibration cal;
    const double target=1e-5;
    {   // angular: the start's error is 1.5x the target, d reads 0.9x -- the look-ahead sees r = 0.4 and raises
        const Model m{.A=1.5e-5, .f=0.4, .B=1e-12, .g=0.1};
        const auto R=ClimbOn(Rung(80,29), target, cal, [&](const MeshParams& a, const MeshParams& b){return m.Distance(a,b);}, 0);
        EXPECT_EQ(R.result.end, End::Settled) << R.result.why;
        EXPECT_EQ(R.result.raises, 1) << "one angular raise";
        EXPECT_LE(m.Error(R.Stop()), target) << "the angular tail is read whole";
        ASSERT_FALSE(R.result.steps.empty());
        EXPECT_EQ(First(R, "angular").axisName, "angular");
        EXPECT_TRUE(First(R, "angular").beyond.has_value()) << "the first angular measurement looked one rung past";
        EXPECT_TRUE(First(R, "angular").over);
    }
    {   // radial: the same shape on the radial axis still stops (the known, bounded under-read)
        const Model m{.A=1e-12, .f=0.1, .B=1.5e-5, .g=0.4};
        const auto R=ClimbOn(Rung(40,29), target, cal, [&](const MeshParams& a, const MeshParams& b){return m.Distance(a,b);}, 0);
        EXPECT_EQ(R.result.end, End::Settled);
        EXPECT_EQ(R.result.raises, 0);
        EXPECT_GT(m.Rad(R.Stop().nRadial), target) << "the known radial under-read";
        EXPECT_LE(m.Rad(R.Stop().nRadial), target/(1.0-m.g));
    }
}

//! THE NaF PBE TIER ESCAPE (lane S 2026-12-03), on a synthetic surface: the angular error is a PLATEAU then a JUMP -- L47 and L53 agree (the
//! difference reads under the target), but L53 is far from L65.  The old rule settled at L47, 31 uHa short on the real run.  The climb must
//! look past the plateau and settle no lower than the rung the error needs.
TEST(BeckeMeshClimb, APlateauThenAJumpDoesNotSettleOnThePlateau)
{
    const qcMesh::BeckeLadderCalibration cal;
    const double target=2e-5;
    // error by degree: 47 and 53 share a plateau 3.1e-5 / 1.65e-5 above the converged value; 65 and above converge geometrically
    const std::map<int,double> ang={{29,4e-4},{35,2e-4},{41,9e-5},{47,3.1e-5},{53,1.65e-5},{65,1.5e-6},{77,3e-7},{89,6e-8}};
    auto err=[&](const MeshParams& m){return ang.at(m.angularDegree)+1e-9*std::pow(0.1, RadIndex(m.nRadial));};
    const auto R=ClimbOn(Rung(100,47), target, cal, [&](const MeshParams& a, const MeshParams& b){return std::fabs(err(a)-err(b));}, 0);
    ASSERT_FALSE(R.result.steps.empty());
    EXPECT_LT(First(R, "angular").delivered, target) << "the trap: L47 against L53 reads under the target";
    EXPECT_GT(R.Stop().angularDegree, 47) << "the climb does not settle on the plateau's first rung";
    EXPECT_EQ(R.result.end, End::Settled) << R.result.why;
    EXPECT_LE(err(R.Stop()), target) << "where it settles meets the target (the old rule settled at L47: 3.1e-5)";
    EXPECT_GT(err(Rung(100,47)), target);
}

//! THE CHAIN ESTIMATE telescopes the measured differences and closes at the FIRST converging ratio; k = 1 is the look-ahead estimate.
TEST(BeckeMeshClimb, TheChainEstimateSumsTheMeasuredPartAndClosesAtTheFirstConvergingRatio)
{
    EXPECT_DOUBLE_EQ(ClimbChainEstimate({4e-6, 1e-6}), ClimbLookAheadEstimate(4e-6, 1e-6)) << "k = 1 is BeckeLookAheadEstimate";
    EXPECT_NEAR(ClimbChainEstimate({1e-6, 2e-6, 5e-7}), 1e-6+2e-6/(1.0-0.25), 1e-20) << "d1 + d2/(1 - d3/d2)";
    EXPECT_TRUE(std::isinf(ClimbChainEstimate({1e-6, 2e-6}))) << "no converging ratio: the chain is open";
    EXPECT_TRUE(std::isinf(ClimbChainEstimate({1e-6, 2e-6, 3e-6})));
    // exact on a geometric tail entered late: e_i = 8e-6 r^i for i >= 1, with a family-switch bump at the first difference
    const double r=0.3, e1=8e-6, e0=e1+1e-6;
    EXPECT_NEAR(ClimbChainEstimate({e0-e1, e1*(1-r), e1*r*(1-r)}), e0, 1e-18);
}

//! THE NaF LDA TIER ESCAPE (lane A 2026-12-08, OpenWork §3A; GPW_NaF.Γ_Imp_EnergyRunSizesItsBeckeMeshFromEps_Long).  Its entry rung L29 reads
//! 1.847e-6 against L35 (Lebedev) and L35 reads 2.538e-6 against L41 (Gauss-Legendre): r = 1.375 across the rule-family switch, so the
//! look-ahead's estimate was +inf and an entry rung TEN TIMES under the 2e-5 target was raised to L35.  The measured part, 4.4e-6, meets the
//! target, so the climb looks one more rung past: from L41 on the tail converges and L29 settles.
TEST(BeckeMeshClimb, ARatioAboveOneAcrossARuleFamilySwitchLooksFurtherWhileTheMeasuredPartMeetsTheTarget)
{
    const qcMesh::BeckeLadderCalibration cal;
    const double target=2e-5;
    // error by degree above the converged value: L35 -> L41 crosses a family, then a geometric tail with r 0.3
    const double e41=2.0e-6;
    const std::map<int,double> ang={{29,e41+2.538e-6+1.847e-6},{35,e41+2.538e-6},{41,e41},{47,e41*0.3},{53,e41*0.09},{65,e41*0.027},{77,e41*0.0081},{89,e41*0.00243}};
    auto err=[&](const MeshParams& m){return ang.at(m.angularDegree)+1e-9*std::pow(0.1, RadIndex(m.nRadial));};
    std::map<std::pair<int,int>, int> calls;
    const auto R=ClimbOn(Rung(40,29), target, cal, [&](const MeshParams& a, const MeshParams& b)
    {
        ++calls[{a.nRadial*1000+a.angularDegree, b.nRadial*1000+b.angularDegree}];
        return std::fabs(err(a)-err(b));
    }, 0);
    ASSERT_EQ(R.result.end, End::Settled) << R.result.why;
    EXPECT_EQ(R.Stop().angularDegree, 29) << "the entry rung, 10x under the target, is kept";
    ASSERT_FALSE(R.result.steps.empty());
    const auto& s=First(R, "angular");
    ASSERT_EQ(s.axisName, "angular");
    EXPECT_GT(s.ratio, 1.0) << "the family switch: r = d2/d1 >= 1";
    ASSERT_EQ(s.further.size(), 1u) << "one more rung past, L41 -> L47";
    EXPECT_EQ(R.Mesh(s.further[0].rung).angularDegree, 47);
    // The chain closes on d3/d2 and so takes the jump d2 as the head of the geometric tail: an OVER-read here (7.5e-6 against the true
    // 6.4e-6), the safe side, and still a third of the target.
    EXPECT_GE(s.tailEstimate, err(Rung(40,29))) << "the chain estimate does not under-read this tail";
    EXPECT_LE(s.tailEstimate, target);
    for (const auto& [k, n] : calls) EXPECT_EQ(n, 1) << "each pair is measured once";
}

//! The chain looks further only while the measured part meets the target, and only where a rung further exists.  With no rung past the
//! look (a site without the rule) and the measured sum still under the target, the chain is OPEN and the axis ENDS at its rung, unaudited:
//! a raise could not certify either (controller ruling (A), 2026-12-11; until then it raised, and the raised rung ended unaudited too).
TEST(BeckeMeshClimb, AnOpenChainWithNoRungFurtherEndsUnauditedWithoutARaise)
{
    const qcMesh::BeckeLadderCalibration cal;
    const double target=2e-5;
    const std::map<int,double> ang={{29,6e-6},{35,4.5e-6},{41,2e-6},{47,6e-7},{53,1.8e-7},{65,5e-8},{77,1.5e-8},{89,4e-9}};
    auto err=[&](const MeshParams& m){return ang.at(m.angularDegree)+1e-9*std::pow(0.1, RadIndex(m.nRadial));};
    auto dist=[&](const MeshParams& a, const MeshParams& b){return std::fabs(err(a)-err(b));};
    const BeckeAngularRuleQuery stopsAt41=[](int degree)
    {
        using O=Outcome<int, qcMesh::AngularRuleMissing>;
        return degree>41 ? O::Fail({degree, 0, "no rule past 41 on this site"}) : O::Ok(degree);
    };
    const auto R=ClimbOn(Rung(40,29), target, cal, dist, 0, stopsAt41);
    ASSERT_FALSE(R.result.steps.empty());
    const auto& s=First(R, "angular");
    EXPECT_TRUE(s.further.empty()) << "L47 cannot be built: nothing further measured";
    EXPECT_TRUE(s.openAtEnd);
    EXPECT_FALSE(s.over);
    EXPECT_NEAR(s.measuredSum, 1.5e-6+2.5e-6, 1e-15);
    EXPECT_EQ(R.result.raises, 0) << "a raise to L35 would read the same open chain to the same missing rule";
    EXPECT_EQ(R.result.end, End::AxisEnd) << "unaudited, never Settled";
    ASSERT_TRUE(R.missingRule.has_value());
    EXPECT_EQ(R.missingRule->degree, 47);
    EXPECT_EQ(R.Stop().angularDegree, 29);
    // the same ladder with every rule: the chain closes and L29 settles
    const auto all=ClimbOn(Rung(40,29), target, cal, dist, 0);
    EXPECT_EQ(all.result.end, End::Settled) << all.result.why;
    EXPECT_EQ(all.Stop().angularDegree, 29);
}

//! THE LADDER'S END (LiCoO2 PBE k222, lane S 2026-12-11): angular |dE_xc| 1.84e-7 (L53/L65), 1.85e-7 (L65/L77), 2.28e-7 (L77/L89) against
//! a 4e-5 target -- no ratio converges, the sum is 6.0e-7, and there is no rung past L89.  The climb raised L53 -> L77 on it, the L77 run
//! ended unaudited anyway, and its GGA tables needed 9.8 GB.  Now L53 ends unaudited with its measured sum, no raise.  A plateau whose sum
//! is OVER the target still raises (NaF PBE, the test above).
TEST(BeckeMeshClimb, AnOpenChainAtTheLaddersEndUnderTheTargetStaysAtItsRung)
{
    const qcMesh::BeckeLadderCalibration cal;
    const std::map<std::pair<int,int>,double> angular={{{53,65},1.84e-7},{{65,77},1.85e-7},{{77,89},2.28e-7}};
    auto dist=[&](const MeshParams& a, const MeshParams& b)
    {
        if (a.angularDegree!=b.angularDegree) return angular.at({a.angularDegree,b.angularDegree});
        return 1.7e-7*std::pow(0.5, RadIndex(a.nRadial)-3);   // the radial axis, as measured at nR 100: meets on its own
    };
    const auto R=ClimbOn(Rung(100,53), 4e-5, cal, dist, 0);
    EXPECT_EQ(R.result.raises, 0);
    EXPECT_EQ(R.Stop().angularDegree, 53);
    EXPECT_EQ(R.result.end, End::AxisEnd) << "unaudited, said so";
    EXPECT_NE(R.result.why.find("the ladder's end"), std::string::npos) << R.result.why;
    EXPECT_FALSE(R.missingRule.has_value());
    ASSERT_FALSE(R.result.steps.empty());
    const auto& s=First(R, "angular");
    ASSERT_EQ(s.axisName, "angular");
    EXPECT_TRUE(s.openAtEnd);
    EXPECT_EQ(s.further.size(), 1u) << "L77 -> L89 measured, then nothing past L89";
    EXPECT_NEAR(s.measuredSum, 1.84e-7+1.85e-7+2.28e-7, 1e-18);
    // the same readings with a 1e-7 target: the sum is OVER it, so the axis is raised as before
    const auto tight=ClimbOn(Rung(100,53), 1e-7, cal, dist, 0);
    EXPECT_GT(tight.result.raises, 0);
}

//! A SPHERICAL ATOM (lane S 2026-12-03): every angular difference is roundoff, and two noise numbers form any ratio (boron read r =
//! 1.4..3.2 on 6e-14..1.3e-13, and the look-ahead raised it L29 -> L53 to the pilot's round cap).  A look-past difference at its roundoff
//! saw no change: the axis settles at its first rung, estimate d1 + d2.  A real jump above the roundoff still raises (the NaF test above).
TEST(BeckeMeshClimb, ALookPastAtRoundoffSeesNoChangeAndSettles)
{
    const qcMesh::BeckeLadderCalibration cal;
    const double roundoff=3e-13;
    // angular: noise that GROWS with the degree (r > 1) but stays under the roundoff; radial: converged far under the target
    auto dist=[&](const MeshParams& a, const MeshParams& b) -> ClimbDifference
    {
        if (a.angularDegree!=b.angularDegree) return {1e-15*(a.angularDegree+b.angularDegree), roundoff};
        return {1e-10*std::pow(0.5, RadIndex(a.nRadial)), roundoff};
    };
    const auto R=ClimbOn(Rung(80,29), 1e-5, cal, dist, 0);
    EXPECT_EQ(R.result.end, End::Settled) << R.result.why;
    EXPECT_EQ(R.result.raises, 0) << "nothing above roundoff, nothing to raise";
    ASSERT_FALSE(R.result.steps.empty());
    ASSERT_TRUE(First(R, "angular").beyond.has_value()) << "the first angular difference still looks one rung past";
    EXPECT_GT(First(R, "angular").ratio, 1.0) << "the noise ratio the old rule read as a divergent tail";
    EXPECT_TRUE(First(R, "angular").beyondAtRoundoff);
    EXPECT_DOUBLE_EQ(First(R, "angular").tailEstimate, First(R, "angular").delivered+First(R, "angular").beyondDelivered);
    // the same differences with no roundoff stated: the ratio is believed and no tail converges.  The chain runs to the ladder's end with its
    // sum far under the target, so the axis ends UNAUDITED there (ruling (A)): the roundoff is what lets it SETTLE instead
    const auto unstated=ClimbOn(Rung(80,29), 1e-5, cal, [&](const MeshParams& a, const MeshParams& b){return dist(a,b).delivered;}, 0);
    EXPECT_EQ(unstated.result.end, End::AxisEnd);
    EXPECT_EQ(unstated.result.raises, 0);
}

//! The roundoff of a mesh sum grows as sqrt(N) u |scale| (statistical), and an upper bound on N only raises it.
TEST(BeckeMeshClimb, MeshSumRoundoffGrowsAsTheRootOfThePointCount)
{
    const double u=std::numeric_limits<double>::epsilon();
    EXPECT_DOUBLE_EQ(SumRoundoff(1e4, 2.0), 100*u*2.0);
    EXPECT_DOUBLE_EQ(SumRoundoff(4e4, -2.0), 2*SumRoundoff(1e4, 2.0));
    EXPECT_DOUBLE_EQ(SumRoundoff(0.0, 1.0), u) << "an empty sum is floored at one term";
}

//! A SITE WITHOUT THE RULE: the angular rung a site cannot build (the builder's AngularRuleMissing, MnO's 12-op site past 53) ends the
//! angular axis UNAUDITED -- AxisEnd, never Settled -- whether the audit or the look-ahead needed it; the radial axis still climbs.
TEST(BeckeMeshClimb, AnUnbuildableAngularRungEndsTheAxisUnaudited)
{
    const qcMesh::BeckeLadderCalibration cal;
    const Model m{.A=1e-6, .f=0.4, .B=2e-4, .g=0.2};
    auto dist=[&](const MeshParams& a, const MeshParams& b)
    {
        EXPECT_TRUE(a.angularDegree<=53 && b.angularDegree<=53) << "a rung the site cannot build is never measured";
        return m.Distance(a,b);
    };
    const BeckeAngularRuleQuery ruleOn=[](int degree)
    {
        using O=Outcome<int, qcMesh::AngularRuleMissing>;
        return degree>53 ? O::Fail({degree, 0, "no rule past 53 on this site"}) : O::Ok(degree);
    };
    {   // the look-ahead needs L65: unaudited
        const auto R=ClimbOn(Rung(40,47), 1e-5, cal, dist, 0, ruleOn);
        EXPECT_EQ(R.result.end, End::AxisEnd);
        EXPECT_NE(R.result.why.find("angular"), std::string::npos) << R.result.why;
        ASSERT_TRUE(R.missingRule.has_value());
        EXPECT_EQ(R.missingRule->degree, 65) << "the degree the site lacks is named: " << R.result.why;
        EXPECT_GT(R.Stop().nRadial, 40) << "the radial axis climbed regardless";
    }
    {   // the audit itself needs L65
        const auto R=ClimbOn(Rung(40,53), 1e-5, cal, dist, 0, ruleOn);
        EXPECT_EQ(R.result.end, End::AxisEnd);
        EXPECT_EQ(R.Stop().angularDegree, 53);
        ASSERT_TRUE(R.missingRule.has_value());
    }
}

TEST(BeckeMeshClimb, OneAxisAloneWouldStopEarlyBothAxesDoNot)
{
    // The per-axis caveat (doc/Records/SeedTestReport.md addendum, LiF nR 30): the angular part is converged, the radial part is not.  The
    // angular difference reads tiny; only the radial audit sees the error.
    const qcMesh::BeckeLadderCalibration cal;
    const Model m{.A=1e-9, .f=0.5, .B=2e-3, .g=0.1};
    const auto R=ClimbOn(Rung(40,53), 1e-5, cal, [&](const MeshParams& a, const MeshParams& b){return m.Distance(a,b);}, 0);
    ASSERT_EQ(R.result.end, End::Settled);
    ASSERT_GE(R.result.steps.size(), 2u);
    EXPECT_EQ(First(R, "angular").axisName, "angular");
    EXPECT_FALSE(First(R, "angular").over) << "the angular audit alone would accept the starting rung";
    EXPECT_TRUE(First(R, "radial").over) << "the radial audit refuses it";
    EXPECT_GT(R.Stop().nRadial, 40);
    EXPECT_LE(m.Error(R.Stop()), 1e-5);
}

TEST(BeckeMeshClimb, AfterTheOtherAxisMovesARatioNearOneRaisesAConvergedAxis)
{
    // The pilot's rule, kept as it is: an axis's ratio is taken against its last measurement at ANY other rung.  When the OTHER axis moved,
    // this axis's difference is unchanged up to noise, so r ~ 1 and d/(1 - r) explodes: a converged axis is raised.  A SAFE-side cost (extra
    // rungs), never an early stop.  The obvious repair -- a ratio only between same-axis neighbours, the calibrated factor otherwise --
    // FAILS on banked data (NaF eps 1e-4: stops at (40, 29), 1.16 eps; its low-L angular tail falls at r ~ 0.74, not the calibrated 0.4),
    // so it is not made here (doc/Records/SeedTestReport.md addendum; OpenWork, the seed row).
    const qcMesh::BeckeLadderCalibration cal;
    const double target=1e-5;
    const Model m{.A=1e-9, .f=0.5, .B=2e-3, .g=0.1};
    double noise=1.0;   // the angular differences at successive radial rungs, each a hair smaller (rounding, in a real run)
    const auto R=ClimbOn(Rung(40,53), target, cal, [&](const MeshParams& a, const MeshParams& b)
    {
        const double d=m.Distance(a,b);
        if (a.nRadial==b.nRadial) { noise*=1.0-1e-9; return d*noise; }
        return d;
    }, 0);
    // With a difference that keeps shrinking by a hair, every re-measure reads r ~ 1, so the artefact walks the converged axis to its TOP:
    // the climb ends unsettled at degree 89 (honestly reported, never an early stop) -- the cost hazard the OpenWork row names.
    EXPECT_EQ(R.result.end, End::AxisEnd);
    EXPECT_EQ(R.Stop().angularDegree, 89) << "the converged angular axis climbed to its end";
    EXPECT_LE(m.Error(R.Stop()), target) << "the stop is safe";
}

TEST(BeckeMeshClimb, AConfirmingRoundRaisesAtMostOnceAndSaysSo)
{
    const qcMesh::BeckeLadderCalibration cal;
    const Model m{.A=3e-4, .f=0.4, .B=2e-4, .g=0.2};
    auto dist=[&](const MeshParams& a, const MeshParams& b){return m.Distance(a,b);};
    const auto settled=ClimbOn(Rung(40,29), 1e-5, cal, dist, 0);
    const auto confirm=ClimbOn(settled.Stop(), 1e-5, cal, dist, 1);
    EXPECT_EQ(confirm.result.end, End::Settled) << "the settled rung confirms at the same D";
    EXPECT_EQ(confirm.result.raises, 0);
    EXPECT_EQ(confirm.result.steps.size(), 2u) << "one audit per axis, no more";
    // At a D where the settled rung is over (the confirming audit DISAGREES), the round raises once and stops, unaudited -- never loops.
    const auto disagree=ClimbOn(Rung(40,29), 1e-5, cal, dist, 1);
    EXPECT_EQ(disagree.result.end, End::RaiseCap);
    EXPECT_EQ(disagree.result.raises, 1);
    EXPECT_EQ(disagree.result.steps.size(), 2u);
    EXPECT_TRUE(disagree.Stop().nRadial>40 || disagree.Stop().angularDegree>29) << "the raise is one rung on one axis";
}

TEST(BeckeMeshClimb, AnAxisAtItsEndIsUnauditedTheOtherStillClimbs)
{
    const qcMesh::BeckeLadderCalibration cal;
    const Model m{.A=1e-9, .f=0.5, .B=2e-4, .g=0.2};
    std::map<std::pair<int,int>, int> calls;
    const auto R=ClimbOn(Rung(40,89), 1e-5, cal, [&](const MeshParams& a, const MeshParams& b)
    {
        ++calls[{a.nRadial*1000+a.angularDegree, b.nRadial*1000+b.angularDegree}];
        return m.Distance(a,b);
    }, 0);
    EXPECT_EQ(R.result.end, End::AxisEnd) << "degree 89 is the angular axis's top";
    EXPECT_NE(R.result.why.find("angular"), std::string::npos) << R.result.why;
    EXPECT_GT(R.Stop().nRadial, 40) << "the radial axis climbed regardless";
    EXPECT_LE(m.Rad(R.Stop().nRadial), 1e-5);
    for (const auto& s : R.result.steps) EXPECT_EQ(s.axisName, "radial");
    for (const auto& [k, n] : calls) EXPECT_EQ(n, 1) << "each pair is measured once";
}

TEST(BeckeMeshClimb, AStateOfNoRungsLeftOnEitherAxisIsReportedNotLooped)
{
    const qcMesh::BeckeLadderCalibration cal;
    const Model m{.A=1e-3, .f=0.99, .B=1e-3, .g=0.99};   // never meets 1e-9 on this ladder
    const auto R=ClimbOn(Rung(40,29), 1e-9, cal, [&](const MeshParams& a, const MeshParams& b){return m.Distance(a,b);}, 0);
    EXPECT_EQ(R.result.end, End::AxisEnd);
    EXPECT_EQ(R.Stop().angularDegree, 89);
    EXPECT_LE(R.result.raises, 7+5);
}

TEST(BeckeMeshClimb, ABadArgumentThrows)
{
    const qcMesh::BeckeLadderCalibration cal;
    auto zero=[](const MeshParams&, const MeshParams&){return 0.0;};
    EXPECT_THROW(ClimbOn(Rung(40,29), 1e-5, cal, zero, -1), std::invalid_argument);
    EXPECT_THROW(ClimbOn(Rung(40,29), 0.0,  cal, zero, 0),  std::invalid_argument);
}

//! A CONFIRMING ROUND CARRIES THE RATIO (lane S 2026-12-04; the MnO shape: GPW_MnO.Γ_Becke_U_LMult_Shub_Pol_Smear_CP2K_Long).  Round 0 settles
//! L47 on a ratio (L41 -> L47 over, L47 -> L53 under it).  The confirming round, at a D one re-convergence away, measures L47 -> L53 again
//! with no difference below it this round; the site has no rule past 53, so without the carried ratio the axis ends UNAUDITED (AxisEnd).
//! With round 0's steps it re-forms the ratio against round 0's L41 -> L47 and settles, measuring nothing past 53.
TEST(BeckeMeshClimb, AConfirmingRoundCarriesTheRatioRoundZeroMeasuredOnTheSamePair)
{
    const qcMesh::BeckeLadderCalibration cal;
    const double target=1e-5;
    const Model round0{.A=0.02, .f=0.07, .B=1e-12, .g=0.2};
    const Model moved {.A=0.021, .f=0.07, .B=1e-12, .g=0.2};   // the re-converged D: the differences moved by 5%
    const BeckeAngularRuleQuery ruleOn=[](int degree)
    {
        using O=Outcome<int, qcMesh::AngularRuleMissing>;
        return degree>53 ? O::Fail({degree, 0, "no rule past 53 on this site"}) : O::Ok(degree);
    };
    auto distOf=[](const Model& m)
    {
        return [&m](const MeshParams& a, const MeshParams& b)
        {
            EXPECT_TRUE(a.angularDegree<=53 && b.angularDegree<=53) << "a rung the site cannot build is never measured";
            return ClimbDifference(m.Distance(a,b));
        };
    };
    const auto R0=ClimbOn(Rung(40,41), target, cal, distOf(round0), 0, ruleOn);
    ASSERT_EQ(R0.result.end, End::Settled) << R0.result.why;
    ASSERT_EQ(R0.Stop().angularDegree, 47);
    const auto bare=ClimbOn(R0.Stop(), target, cal, distOf(moved), 1, ruleOn);
    EXPECT_EQ(bare.result.end, End::AxisEnd) << "without the carry: no ratio, no rung past 53";
    const auto R1=ClimbOn(R0.Stop(), target, cal, distOf(moved), 1, ruleOn, &R0);
    ASSERT_EQ(R1.result.end, End::Settled) << R1.result.why;
    EXPECT_EQ(R1.result.raises, 0);
    ASSERT_FALSE(R1.result.steps.empty());
    const auto& s=First(R1, "angular");
    ASSERT_EQ(s.axisName, "angular");
    EXPECT_TRUE(s.carried);
    EXPECT_FALSE(s.beyond.has_value()) << "the carried difference is the one below, not a look past";
    const double dBelow0=round0.Distance(Rung(40,41), Rung(40,47)), d1=moved.Distance(Rung(40,47), Rung(40,53));
    EXPECT_DOUBLE_EQ(s.below, dBelow0) << "round 0's difference below, kept";
    EXPECT_DOUBLE_EQ(s.ratio, d1/dBelow0) << "the ratio re-formed with THIS round's d1";
    EXPECT_DOUBLE_EQ(s.tailEstimate, ClimbTailEstimate(d1, dBelow0));
    EXPECT_LE(moved.Error(R1.Stop()), target) << "the stop is safe";
}

//! The carried ratio stands only while the new d1 keeps it converging: a d1 that LEFT it (re-formed r >= 1) is no ratio, so the axis looks
//! one rung past as a first measurement does.  A carried look past is reused, never re-measured (OpenWork §4 lever (c): NaF's L77 reference).
TEST(BeckeMeshClimb, ACarriedRatioTheNewDifferenceLeftIsNotUsedACarriedLookPastIsNotRemeasured)
{
    const qcMesh::BeckeLadderCalibration cal;
    const double target=1e-5;
    const Model m{.A=1e-3, .f=0.07, .B=1e-12, .g=0.2};   // L41 -> L47 4.6e-6 under the target: the first measurement looks past
    std::map<std::pair<int,int>, int> calls;
    auto dist=[&](const MeshParams& a, const MeshParams& b)
    {
        if (a.nRadial==b.nRadial) ++calls[{a.angularDegree, b.angularDegree}];
        return ClimbDifference(m.Distance(a,b));
    };
    const auto R0=ClimbOn(Rung(40,41), target, cal, dist, 0);
    ASSERT_EQ(R0.result.end, End::Settled) << R0.result.why;
    ASSERT_EQ(R0.Stop().angularDegree, 41);
    ASSERT_TRUE(First(R0, "angular").beyond.has_value()) << "round 0 looked past";
    calls.clear();
    const auto R1=ClimbOn(R0.Stop(), target, cal, dist, 1, {}, &R0);
    ASSERT_EQ(R1.result.end, End::Settled) << R1.result.why;
    EXPECT_TRUE(First(R1, "angular").carried);
    EXPECT_EQ(calls[std::make_pair(47,53)], 0) << "the look-past pair is carried, not measured again";
    EXPECT_EQ(calls[std::make_pair(41,47)], 1);
    // A carried difference the new d1 has left: a carried difference below that is SMALLER than d1 (r >= 1) forms no ratio.
    BeckeMeshClimb left=R0;
    First(left, "angular").beyond.reset(); First(left, "angular").below=1e-7;
    calls.clear();
    const auto R2=ClimbOn(R0.Stop(), target, cal, dist, 1, {}, &left);
    EXPECT_FALSE(First(R2, "angular").carried) << "r = d1/below >= 1: the carry is refused";
    EXPECT_TRUE(First(R2, "angular").beyond.has_value()) << "so the axis looks past, measured";
    EXPECT_EQ(calls[std::make_pair(47,53)], 1);
}

//! A REFERENCE THE MACHINE CANNOT AFFORD (controller ruling 2026-12-12, the LiCoO2 cloud run on a 30 GB box): the d2 look past needs L77,
//! whose reference's ESTIMATE (19.7 GB) is over the fixed room (16.6 GB).  A certificate is not worth swapping for, so L77 is a MISSING rung:
//! the chain d1 alone is under the target, so rule (A) ends the angular axis OPEN at L53 -- WARN AND RUN, no raise, L77 never measured.  A
//! d1 OVER the target still raises (a tight target).
TEST(BeckeMeshClimb, ALookPastWhoseReferenceTheMachineCannotAffordEndsTheChainOpen)
{
    const qcMesh::BeckeLadderCalibration cal;
    const std::map<std::pair<int,int>,double> angular={{{53,65},1.84e-7},{{65,77},1.85e-7},{{77,89},2.28e-7}};
    std::set<int> measured;
    auto dist=[&](const MeshParams& a, const MeshParams& b)
    {
        if (a.angularDegree!=b.angularDegree) { measured.insert(b.angularDegree); return angular.at({a.angularDegree,b.angularDegree}); }
        return 1.7e-7*std::pow(0.5, RadIndex(a.nRadial)-3);
    };
    const BeckeRungAffordable affordable=[](const MeshParams& m) -> std::optional<std::string>
    {
        if (m.angularDegree>=77) return std::string("skipped: estimate 19.7 GB > room 16.6 GB; band 15.4-29.6 GB");
        return std::nullopt;
    };
    const BeckeMeshDistance d=[&](const MeshParams& a, const MeshParams& b){return Outcome<ClimbDifference, ClimbRefusal>::Ok(ClimbDifference(dist(a,b)));};
    const BeckeMeshClimb R=ClimbBeckeMesh(Rung(100,53), 4e-5, cal, d, 0, {}, nullptr, affordable, 0, ClimbRules::EarlyBound::Off);
    EXPECT_EQ(R.result.end, End::AxisEnd) << "unaudited, said so: " << R.result.why;
    EXPECT_EQ(R.result.raises, 0);
    EXPECT_EQ(R.Stop().angularDegree, 53);
    ASSERT_FALSE(R.result.steps.empty());
    const auto& s=First(R, "angular");
    ASSERT_EQ(s.axisName, "angular");
    EXPECT_TRUE(s.openAtEnd) << "rule (A) at its shortest: the chain is d1 alone";
    EXPECT_DOUBLE_EQ(s.measuredSum, 1.84e-7);
    EXPECT_FALSE(s.beyond.has_value());
    EXPECT_EQ(measured.count(77), 0u) << "the unaffordable reference is never built";
    ASSERT_TRUE(R.unaffordable.has_value());
    EXPECT_NE(R.unaffordable->find("estimate 19.7 GB > room 16.6 GB"), std::string::npos);
    EXPECT_NE(R.result.why.find("does not fit"), std::string::npos) << R.result.why;
    EXPECT_FALSE(R.missingRule.has_value()) << "not a missing invariant rule";
    // d1 over a tight target: the axis is raised as before (the raise admits the run separately)
    const BeckeMeshClimb tight=ClimbBeckeMesh(Rung(100,53), 1e-7, cal, d, 0, {}, nullptr, affordable, 0, ClimbRules::EarlyBound::Off);
    EXPECT_GT(tight.result.raises, 0);
}

//! AN OPEN CHAIN IS CARRIED (controller 2026-12-12; LiCoO2 U0 on the day-23 box rebuilt L77 and L89 in every confirming round, ~320 s
//! each, to re-find a chain open at the ladder's end).  Round 0 finds L53's chain open at L89; the confirming round, at a D one
//! re-convergence away, measures only d1 (L53 vs L65), carries d2 and d3, and ends OPEN again with no look-past reference built -- the
//! WARN names the round that measured the chain.  A d1 that pushes the carried sum OVER the target looks past as before.
TEST(BeckeMeshClimb, AConfirmingRoundCarriesAnOpenChainAndBuildsNoLookPastReference)
{
    const qcMesh::BeckeLadderCalibration cal;
    auto distOf=[](double d1, std::set<int>* built)
    {
        return BeckeMeshDistance([=](const MeshParams& a, const MeshParams& b)
        {
            const std::map<std::pair<int,int>,double> angular={{{53,65},d1},{{65,77},1.85e-7},{{77,89},2.28e-7}};
            if (built) {built->insert(a.angularDegree); built->insert(b.angularDegree);}
            const double d = a.angularDegree!=b.angularDegree ? angular.at({a.angularDegree,b.angularDegree}) : 1.7e-7*std::pow(0.5, RadIndex(a.nRadial)-3);
            return Outcome<ClimbDifference, ClimbRefusal>::Ok(ClimbDifference(d));
        });
    };
    const BeckeMeshClimb R0=ClimbBeckeMesh(Rung(100,53), 4e-5, cal, distOf(1.84e-7, nullptr), 0, {}, nullptr, {}, 0, ClimbRules::EarlyBound::Off);
    ASSERT_EQ(R0.result.end, End::AxisEnd);
    ASSERT_TRUE(First(R0, "angular").openAtEnd);
    std::set<int> built;
    const BeckeMeshClimb R1=ClimbBeckeMesh(Rung(100,53), 4e-5, cal, distOf(1.848e-7, &built), 1, {}, &R0, {}, 1, ClimbRules::EarlyBound::Off);
    EXPECT_EQ(R1.result.end, End::AxisEnd);
    EXPECT_EQ(R1.result.raises, 0);
    ASSERT_FALSE(R1.result.steps.empty());
    const auto& s=First(R1, "angular");
    EXPECT_TRUE(s.carried);
    EXPECT_TRUE(s.openAtEnd);
    EXPECT_EQ(s.openFrom, 0);
    EXPECT_DOUBLE_EQ(s.measuredSum, 1.848e-7+1.85e-7+2.28e-7);
    EXPECT_EQ(built.count(77), 0u) << "no look-past reference is built in the confirming round";
    EXPECT_EQ(built.count(89), 0u);
    EXPECT_NE(R1.result.why.find("open chain carried from round 0"), std::string::npos) << R1.result.why;
    // d1 over the target with the carried sum: not carried, the axis is judged as a first measurement (over: raised once at a cap of 1)
    const BeckeMeshClimb over=ClimbBeckeMesh(Rung(100,53), 1e-7, cal, distOf(1.5e-7, nullptr), 1, {}, &R0, {}, 1, ClimbRules::EarlyBound::Off);
    EXPECT_FALSE(First(over, "angular").carried);
    EXPECT_EQ(over.result.end, End::RaiseCap);
}


//==================================================================================================================================
//  THE EARLY BOUND (user ruling 2026-12-13, "Allow it (Recommended)"; the production setting, kBeckeEarlyBound)
//==================================================================================================================================
namespace
{
BeckeMeshDistance FromTable(const std::map<int,double>& ang, std::set<int>* built=nullptr)
{
    return [=](const MeshParams& a, const MeshParams& b)
    {
        if (built) {built->insert(a.angularDegree); built->insert(b.angularDegree);}
        auto e=[&](const MeshParams& m){return ang.at(m.angularDegree)+1e-12*std::pow(0.1, RadIndex(m.nRadial));};
        return Outcome<ClimbDifference, ClimbRefusal>::Ok(ClimbDifference(std::fabs(e(a)-e(b))));
    };
}
}

//! LiCoO2-SHAPED: d1 (L53 vs L65) 1.84e-7 against a 4e-5 target, 2 rungs left (L77, L89): the bound 3 x 1.84e-7 = 5.5e-7 stays 70x under,
//! so the axis stops at L65 -- no L77, no L89 built -- and the bound is named on the step.
TEST(BeckeMeshClimb, EarlyBoundALiCoO2ShapedChainStopsAtL65WithNoLookPastBuilt)
{
    const qcMesh::BeckeLadderCalibration cal;
    const std::map<int,double> ang={{29,1e-3},{35,5e-4},{41,2e-4},{47,1e-4},{53,6.0e-7},{65,4.16e-7},{77,2.31e-7},{89,3e-9}};
    std::set<int> built;
    const BeckeMeshClimb R=ClimbBeckeMesh(Rung(100,53), 4e-5, cal, FromTable(ang, &built), 0);
    EXPECT_EQ(R.result.raises, 0);
    EXPECT_EQ(R.Stop().angularDegree, 53);
    EXPECT_EQ(built.count(77), 0u) << "no L77 reference";
    EXPECT_EQ(built.count(89), 0u) << "no L89 reference";
    ASSERT_FALSE(R.result.steps.empty());
    const auto& s=First(R, "angular");
    ASSERT_EQ(s.axisName, "angular");
    EXPECT_EQ(s.rungsLeft, 2);
    EXPECT_NEAR(s.earlyBound, 3.0*1.84e-7, 1e-12);
    EXPECT_FALSE(s.beyond.has_value());
    EXPECT_EQ(R.result.end, End::Settled) << "settled by the bound (user ruling 2026-12-13): " << R.result.why;
    EXPECT_EQ(ClimbStepRecord(s, {})["audit"], "earlyBound") << "the report tells a bound's verdict apart";
}

//! A SETTLED-BY-BOUND step and a SETTLED-BY-RATIO step read differently in the report (controller 2026-12-13): "audit" names how the rung
//! was judged.  The ratio case: the look past finds a converging ratio before the bound could hold (d1 too large for it).
TEST(BeckeMeshClimb, EarlyBoundASettledByBoundStepReadsApartFromASettledByRatioOne)
{
    const qcMesh::BeckeLadderCalibration cal;
    const std::map<int,double> bound={{29,1e-3},{35,5e-4},{41,2e-4},{47,1e-4},{53,6.0e-7},{65,4.16e-7},{77,2.31e-7},{89,3e-9}};
    const std::map<int,double> ratio={{29,1e-3},{35,5e-4},{41,2e-4},{47,1e-4},{53,1.2e-5},{65,2e-6},{77,4e-7},{89,8e-8}};   // d1 1e-5, 2 left: 3e-5 > 2e-5
    const BeckeMeshClimb B=ClimbBeckeMesh(Rung(100,53), 4e-5, cal, FromTable(bound), 0);
    const BeckeMeshClimb Rr=ClimbBeckeMesh(Rung(100,53), 2e-5, cal, FromTable(ratio), 0);
    ASSERT_EQ(B.result.end, End::Settled);
    ASSERT_EQ(Rr.result.end, End::Settled) << Rr.result.why;
    EXPECT_EQ(ClimbStepRecord(First(B, "angular"), {})["audit"], "earlyBound");
    EXPECT_EQ(ClimbStepRecord(First(Rr, "angular"), {})["audit"], "lookPast") << "settled on a measured ratio";
    EXPECT_FALSE(ClimbStepRecord(First(Rr, "angular"), {}).contains("earlyBound"));
}

//! NaF PBE-SHAPED (the plateau then jump, lane S 2026-12-03): L47 vs L53 reads 1.45e-5 under the 2e-5 target, but 1.45e-5 + 3 rungs x
//! 1.45e-5 is far over it, so the bound does NOT fire: the axis looks past as before and does not settle on the plateau.
TEST(BeckeMeshClimb, EarlyBoundANaFPlateauStillLooksPast)
{
    const qcMesh::BeckeLadderCalibration cal;
    const std::map<int,double> ang={{29,4e-4},{35,2e-4},{41,9e-5},{47,3.1e-5},{53,1.65e-5},{65,1.5e-6},{77,3e-7},{89,6e-8}};
    std::set<int> built;
    const BeckeMeshClimb R=ClimbBeckeMesh(Rung(100,47), 2e-5, cal, FromTable(ang, &built), 0);
    ASSERT_FALSE(R.result.steps.empty());
    EXPECT_DOUBLE_EQ(First(R, "angular").earlyBound, 0.0) << "the bound does not hold";
    EXPECT_TRUE(First(R, "angular").beyond.has_value()) << "it looked past";
    EXPECT_GT(R.Stop().angularDegree, 47) << "not settled on the plateau";
    EXPECT_LE(ang.at(R.Stop().angularDegree), 2e-5) << "where it stops meets the target, measured against L65";
    EXPECT_EQ(R.result.end, End::Settled) << R.result.why;
}

//! A GROWING difference fails the bound: d1 4.6e-6 (L41 vs L47) with 4 rungs left (L53..L89) reads 4.6e-6 + 4 x 4.6e-6 = 2.3e-5 over a
//! 2e-5 target, so it looks past -- and the look past sees the growth (d2 1.0e-5).
TEST(BeckeMeshClimb, EarlyBoundAGrowingDifferenceFailsTheBound)
{
    const qcMesh::BeckeLadderCalibration cal;
    const std::map<int,double> ang={{29,1e-3},{35,5e-4},{41,3.06e-5},{47,2.6e-5},{53,1.6e-5},{65,2e-6},{77,2e-7},{89,2e-8}};
    const BeckeMeshClimb R=ClimbBeckeMesh(Rung(100,41), 2e-5, cal, FromTable(ang), 0);
    ASSERT_FALSE(R.result.steps.empty());
    EXPECT_DOUBLE_EQ(First(R, "angular").earlyBound, 0.0);
    EXPECT_TRUE(First(R, "angular").beyond.has_value()) << "the growth (d2 1.0e-5 > d1 4.6e-6) is measured, not assumed away";
}
