// File: BeckeClimbTests.C  The one-round Becke climb (qchem.Mesh.BeckeClimb) on a synthetic error model: a pure function, no Hamiltonian.
//
// The model: a rung's V_xc error is an angular part a(L) plus a radial part r(nR), each falling geometrically along its axis, so the rung
// difference on one axis is exactly that axis's error minus the next rung's -- and the geometric tail estimate is EXACT.  The climb must
// then stop at the cheapest rung that meets the target on both axes, never earlier.
#include "gtest/gtest.h"
#include <cmath>
#include <map>
#include <stdexcept>
#include <utility>
import qchem.Mesh.BeckeClimb;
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
}

TEST(BeckeClimb, TheTailEstimateIsTheGeometricTailAndFallsBackToTheDifference)
{
    EXPECT_DOUBLE_EQ(qcMesh::BeckeTailEstimate(1e-5, std::nullopt), 1e-5) << "first measurement on an axis: no ratio yet";
    EXPECT_NEAR(qcMesh::BeckeTailEstimate(1e-5, 4e-5), 1e-5/(1.0-0.25), 1e-20) << "r = 1/4: the tail is d/(1 - r)";
    EXPECT_DOUBLE_EQ(qcMesh::BeckeTailEstimate(4e-5, 1e-5), 4e-5) << "r >= 1 (not converging): the difference itself";
    EXPECT_GT(qcMesh::BeckeTailEstimate(2.9e-5, 3.0e-5), 1e-4) << "r near 1 forces a raise, never an early stop";
}

TEST(BeckeClimb, ItStopsWhereBothAxesEstimatesMeetTheTarget)
{
    const qcMesh::BeckeLadderCalibration cal;
    const Model m{.A=3e-4, .f=0.4, .B=2e-4, .g=0.2};
    const double target=1e-5;
    const auto R=qcMesh::ClimbBeckeLadder(Rung(40,29), target, cal, [&](const MeshParams& a, const MeshParams& b){return m.Distance(a,b);}, 0);
    ASSERT_EQ(R.end, qcMesh::BeckeClimbResult::End::Settled) << R.why;
    ASSERT_GE(R.steps.size(), 2u);
    for (size_t k=R.steps.size()-2;k<R.steps.size();++k)
    {
        EXPECT_FALSE(R.steps[k].over) << R.steps[k].axis;
        EXPECT_TRUE(R.steps[k].rung.nRadial==R.mesh.nRadial && R.steps[k].rung.angularDegree==R.mesh.angularDegree) << "the last round audits the stop";
    }
    // What the rule GUARANTEES on a geometric surface: each axis's own error within target/(1 - r) -- the estimate is the exact tail when it has a
    // ratio, and the bare difference (an under-read by 1 - r) when it has none (see the next test).
    EXPECT_LE(m.Ang(R.mesh.angularDegree), target/(1.0-m.f));
    EXPECT_LE(m.Rad(R.mesh.nRadial), target/(1.0-m.g));
    EXPECT_EQ(R.raises, AngIndex(R.mesh.angularDegree)+RadIndex(R.mesh.nRadial)) << "every raise is one rung on one axis";
    EXPECT_EQ(R.steps.size(), size_t(2*(R.raises+1))) << "two audits per rung visited, each axis against its rung above";
    for (const auto& s : R.steps) EXPECT_EQ(s.over, s.tailEstimate>target);
}

TEST(BeckeClimb, TheAngularAxisLooksOneRungPastAFirstMeasurementTheRadialStillUnderReads)
{
    // An axis's FIRST measurement has no ratio, so its bare difference d = error x (1 - r) UNDER-reads a geometric tail.  The angular axis
    // (rule families switch along it) now measures the ratio one rung past and settles only on d/(1 - r) (lane S 2026-12-03, the NaF PBE
    // tier escape); the radial axis keeps the single difference (one family, smooth), so its under-read is still bounded by 1/(1 - r).
    const qcMesh::BeckeLadderCalibration cal;
    const double target=1e-5;
    {   // angular: the start's error is 1.5x the target, d reads 0.9x -- the look-ahead sees r = 0.4 and raises
        const Model m{.A=1.5e-5, .f=0.4, .B=1e-12, .g=0.1};
        const auto R=qcMesh::ClimbBeckeLadder(Rung(80,29), target, cal, [&](const MeshParams& a, const MeshParams& b){return m.Distance(a,b);}, 0);
        EXPECT_EQ(R.end, qcMesh::BeckeClimbResult::End::Settled) << R.why;
        EXPECT_EQ(R.raises, 1) << "one angular raise";
        EXPECT_LE(m.Error(R.mesh), target) << "the angular tail is read whole";
        ASSERT_FALSE(R.steps.empty());
        EXPECT_EQ(R.steps[0].axis, "angular");
        EXPECT_TRUE(R.steps[0].beyond.has_value()) << "the first angular measurement looked one rung past";
        EXPECT_TRUE(R.steps[0].over);
    }
    {   // radial: the same shape on the radial axis still stops (the known, bounded under-read)
        const Model m{.A=1e-12, .f=0.1, .B=1.5e-5, .g=0.4};
        const auto R=qcMesh::ClimbBeckeLadder(Rung(40,29), target, cal, [&](const MeshParams& a, const MeshParams& b){return m.Distance(a,b);}, 0);
        EXPECT_EQ(R.end, qcMesh::BeckeClimbResult::End::Settled);
        EXPECT_EQ(R.raises, 0);
        EXPECT_GT(m.Rad(R.mesh.nRadial), target) << "the known radial under-read";
        EXPECT_LE(m.Rad(R.mesh.nRadial), target/(1.0-m.g));
    }
}

//! THE NaF PBE TIER ESCAPE (lane S 2026-12-03), on a synthetic surface: the angular error is a PLATEAU then a JUMP -- L47 and L53 agree (the
//! difference reads under the target), but L53 is far from L65.  The old rule settled at L47, 31 uHa short on the real run.  The climb must
//! look past the plateau and settle no lower than the rung the error needs.
TEST(BeckeClimb, APlateauThenAJumpDoesNotSettleOnThePlateau)
{
    const qcMesh::BeckeLadderCalibration cal;
    const double target=2e-5;
    // error by degree: 47 and 53 share a plateau 3.1e-5 / 1.65e-5 above the converged value; 65 and above converge geometrically
    const std::map<int,double> ang={{29,4e-4},{35,2e-4},{41,9e-5},{47,3.1e-5},{53,1.65e-5},{65,1.5e-6},{77,3e-7},{89,6e-8}};
    auto err=[&](const MeshParams& m){return ang.at(m.angularDegree)+1e-9*std::pow(0.1, RadIndex(m.nRadial));};
    const auto R=qcMesh::ClimbBeckeLadder(Rung(100,47), target, cal, [&](const MeshParams& a, const MeshParams& b){return std::fabs(err(a)-err(b));}, 0);
    ASSERT_FALSE(R.steps.empty());
    EXPECT_LT(R.steps[0].delivered, target) << "the trap: L47 against L53 reads under the target";
    EXPECT_GT(R.mesh.angularDegree, 47) << "the climb does not settle on the plateau's first rung";
    EXPECT_EQ(R.end, qcMesh::BeckeClimbResult::End::Settled) << R.why;
    EXPECT_LE(err(R.mesh), target) << "where it settles meets the target (the old rule settled at L47: 3.1e-5)";
    EXPECT_GT(err(Rung(100,47)), target);
}

//! THE CHAIN ESTIMATE telescopes the measured differences and closes at the FIRST converging ratio; k = 1 is the look-ahead estimate.
TEST(BeckeClimb, TheChainEstimateSumsTheMeasuredPartAndClosesAtTheFirstConvergingRatio)
{
    EXPECT_DOUBLE_EQ(qcMesh::BeckeChainEstimate({4e-6, 1e-6}), qcMesh::BeckeLookAheadEstimate(4e-6, 1e-6)) << "k = 1 is BeckeLookAheadEstimate";
    EXPECT_NEAR(qcMesh::BeckeChainEstimate({1e-6, 2e-6, 5e-7}), 1e-6+2e-6/(1.0-0.25), 1e-20) << "d1 + d2/(1 - d3/d2)";
    EXPECT_TRUE(std::isinf(qcMesh::BeckeChainEstimate({1e-6, 2e-6}))) << "no converging ratio: the chain is open";
    EXPECT_TRUE(std::isinf(qcMesh::BeckeChainEstimate({1e-6, 2e-6, 3e-6})));
    // exact on a geometric tail entered late: e_i = 8e-6 r^i for i >= 1, with a family-switch bump at the first difference
    const double r=0.3, e1=8e-6, e0=e1+1e-6;
    EXPECT_NEAR(qcMesh::BeckeChainEstimate({e0-e1, e1*(1-r), e1*r*(1-r)}), e0, 1e-18);
}

//! THE NaF LDA TIER ESCAPE (lane A 2026-12-08, OpenWork §3A; GPW_NaF.Γ_Imp_EnergyRunSizesItsBeckeMeshFromEps_Long).  Its entry rung L29 reads
//! 1.847e-6 against L35 (Lebedev) and L35 reads 2.538e-6 against L41 (Gauss-Legendre): r = 1.375 across the rule-family switch, so the
//! look-ahead's estimate was +inf and an entry rung TEN TIMES under the 2e-5 target was raised to L35.  The measured part, 4.4e-6, meets the
//! target, so the climb looks one more rung past: from L41 on the tail converges and L29 settles.
TEST(BeckeClimb, ARatioAboveOneAcrossARuleFamilySwitchLooksFurtherWhileTheMeasuredPartMeetsTheTarget)
{
    const qcMesh::BeckeLadderCalibration cal;
    const double target=2e-5;
    // error by degree above the converged value: L35 -> L41 crosses a family, then a geometric tail with r 0.3
    const double e41=2.0e-6;
    const std::map<int,double> ang={{29,e41+2.538e-6+1.847e-6},{35,e41+2.538e-6},{41,e41},{47,e41*0.3},{53,e41*0.09},{65,e41*0.027},{77,e41*0.0081},{89,e41*0.00243}};
    auto err=[&](const MeshParams& m){return ang.at(m.angularDegree)+1e-9*std::pow(0.1, RadIndex(m.nRadial));};
    std::map<std::pair<int,int>, int> calls;
    const auto R=qcMesh::ClimbBeckeLadder(Rung(40,29), target, cal, [&](const MeshParams& a, const MeshParams& b)
    {
        ++calls[{a.nRadial*1000+a.angularDegree, b.nRadial*1000+b.angularDegree}];
        return std::fabs(err(a)-err(b));
    }, 0);
    ASSERT_EQ(R.end, qcMesh::BeckeClimbResult::End::Settled) << R.why;
    EXPECT_EQ(R.mesh.angularDegree, 29) << "the entry rung, 10x under the target, is kept";
    ASSERT_FALSE(R.steps.empty());
    const auto& s=R.steps.front();
    ASSERT_EQ(s.axis, "angular");
    EXPECT_GT(s.ratio, 1.0) << "the family switch: r = d2/d1 >= 1";
    ASSERT_EQ(s.further.size(), 1u) << "one more rung past, L41 -> L47";
    EXPECT_EQ(s.further[0].rung.angularDegree, 47);
    // The chain closes on d3/d2 and so takes the jump d2 as the head of the geometric tail: an OVER-read here (7.5e-6 against the true
    // 6.4e-6), the safe side, and still a third of the target.
    EXPECT_GE(s.tailEstimate, err(Rung(40,29))) << "the chain estimate does not under-read this tail";
    EXPECT_LE(s.tailEstimate, target);
    for (const auto& [k, n] : calls) EXPECT_EQ(n, 1) << "each pair is measured once";
}

//! The chain looks further only while the measured part meets the target, and only where a rung further exists.  With no rung past the
//! look (a site without the rule) and the measured sum still under the target, the chain is OPEN and the axis ENDS at its rung, unaudited:
//! a raise could not certify either (controller ruling (A), 2026-12-11; until then it raised, and the raised rung ended unaudited too).
TEST(BeckeClimb, AnOpenChainWithNoRungFurtherEndsUnauditedWithoutARaise)
{
    const qcMesh::BeckeLadderCalibration cal;
    const double target=2e-5;
    const std::map<int,double> ang={{29,6e-6},{35,4.5e-6},{41,2e-6},{47,6e-7},{53,1.8e-7},{65,5e-8},{77,1.5e-8},{89,4e-9}};
    auto err=[&](const MeshParams& m){return ang.at(m.angularDegree)+1e-9*std::pow(0.1, RadIndex(m.nRadial));};
    auto dist=[&](const MeshParams& a, const MeshParams& b){return std::fabs(err(a)-err(b));};
    const qcMesh::BeckeAngularRuleQuery stopsAt41=[](int degree)
    {
        using O=Outcome<int, qcMesh::AngularRuleMissing>;
        return degree>41 ? O::Fail({degree, 0, "no rule past 41 on this site"}) : O::Ok(degree);
    };
    const auto R=qcMesh::ClimbBeckeLadder(Rung(40,29), target, cal, dist, 0, stopsAt41);
    ASSERT_FALSE(R.steps.empty());
    const auto& s=R.steps.front();
    EXPECT_TRUE(s.further.empty()) << "L47 cannot be built: nothing further measured";
    EXPECT_TRUE(s.openAtEnd);
    EXPECT_FALSE(s.over);
    EXPECT_NEAR(s.measuredSum, 1.5e-6+2.5e-6, 1e-15);
    EXPECT_EQ(R.raises, 0) << "a raise to L35 would read the same open chain to the same missing rule";
    EXPECT_EQ(R.end, qcMesh::BeckeClimbResult::End::AxisEnd) << "unaudited, never Settled";
    ASSERT_TRUE(R.missingRule.has_value());
    EXPECT_EQ(R.missingRule->degree, 47);
    EXPECT_EQ(R.mesh.angularDegree, 29);
    // the same ladder with every rule: the chain closes and L29 settles
    const auto all=qcMesh::ClimbBeckeLadder(Rung(40,29), target, cal, dist, 0);
    EXPECT_EQ(all.end, qcMesh::BeckeClimbResult::End::Settled) << all.why;
    EXPECT_EQ(all.mesh.angularDegree, 29);
}

//! THE LADDER'S END (LiCoO2 PBE k222, lane S 2026-12-11): angular |dE_xc| 1.84e-7 (L53/L65), 1.85e-7 (L65/L77), 2.28e-7 (L77/L89) against
//! a 4e-5 target -- no ratio converges, the sum is 6.0e-7, and there is no rung past L89.  The climb raised L53 -> L77 on it, the L77 run
//! ended unaudited anyway, and its GGA tables needed 9.8 GB.  Now L53 ends unaudited with its measured sum, no raise.  A plateau whose sum
//! is OVER the target still raises (NaF PBE, the test above).
TEST(BeckeClimb, AnOpenChainAtTheLaddersEndUnderTheTargetStaysAtItsRung)
{
    const qcMesh::BeckeLadderCalibration cal;
    const std::map<std::pair<int,int>,double> angular={{{53,65},1.84e-7},{{65,77},1.85e-7},{{77,89},2.28e-7}};
    auto dist=[&](const MeshParams& a, const MeshParams& b)
    {
        if (a.angularDegree!=b.angularDegree) return angular.at({a.angularDegree,b.angularDegree});
        return 1.7e-7*std::pow(0.5, RadIndex(a.nRadial)-3);   // the radial axis, as measured at nR 100: meets on its own
    };
    const auto R=qcMesh::ClimbBeckeLadder(Rung(100,53), 4e-5, cal, dist, 0);
    EXPECT_EQ(R.raises, 0);
    EXPECT_EQ(R.mesh.angularDegree, 53);
    EXPECT_EQ(R.end, qcMesh::BeckeClimbResult::End::AxisEnd) << "unaudited, said so";
    EXPECT_NE(R.why.find("the ladder's end"), std::string::npos) << R.why;
    EXPECT_FALSE(R.missingRule.has_value());
    ASSERT_FALSE(R.steps.empty());
    const auto& s=R.steps.front();
    ASSERT_EQ(s.axis, "angular");
    EXPECT_TRUE(s.openAtEnd);
    EXPECT_EQ(s.further.size(), 1u) << "L77 -> L89 measured, then nothing past L89";
    EXPECT_NEAR(s.measuredSum, 1.84e-7+1.85e-7+2.28e-7, 1e-18);
    // the same readings with a 1e-7 target: the sum is OVER it, so the axis is raised as before
    const auto tight=qcMesh::ClimbBeckeLadder(Rung(100,53), 1e-7, cal, dist, 0);
    EXPECT_GT(tight.raises, 0);
}

//! A SPHERICAL ATOM (lane S 2026-12-03): every angular difference is roundoff, and two noise numbers form any ratio (boron read r =
//! 1.4..3.2 on 6e-14..1.3e-13, and the look-ahead raised it L29 -> L53 to the pilot's round cap).  A look-past difference at its roundoff
//! saw no change: the axis settles at its first rung, estimate d1 + d2.  A real jump above the roundoff still raises (the NaF test above).
TEST(BeckeClimb, ALookPastAtRoundoffSeesNoChangeAndSettles)
{
    const qcMesh::BeckeLadderCalibration cal;
    const double roundoff=3e-13;
    // angular: noise that GROWS with the degree (r > 1) but stays under the roundoff; radial: converged far under the target
    auto dist=[&](const MeshParams& a, const MeshParams& b) -> qcMesh::BeckeRungDifference
    {
        if (a.angularDegree!=b.angularDegree) return {1e-15*(a.angularDegree+b.angularDegree), roundoff};
        return {1e-10*std::pow(0.5, RadIndex(a.nRadial)), roundoff};
    };
    const auto R=qcMesh::ClimbBeckeLadder(Rung(80,29), 1e-5, cal, dist, 0);
    EXPECT_EQ(R.end, qcMesh::BeckeClimbResult::End::Settled) << R.why;
    EXPECT_EQ(R.raises, 0) << "nothing above roundoff, nothing to raise";
    ASSERT_FALSE(R.steps.empty());
    ASSERT_TRUE(R.steps[0].beyond.has_value()) << "the first angular difference still looks one rung past";
    EXPECT_GT(R.steps[0].ratio, 1.0) << "the noise ratio the old rule read as a divergent tail";
    EXPECT_TRUE(R.steps[0].beyondAtRoundoff);
    EXPECT_DOUBLE_EQ(R.steps[0].tailEstimate, R.steps[0].delivered+R.steps[0].beyondDelivered);
    // the same differences with no roundoff stated: the ratio is believed and no tail converges.  The chain runs to the ladder's end with its
    // sum far under the target, so the axis ends UNAUDITED there (ruling (A)): the roundoff is what lets it SETTLE instead
    const auto unstated=qcMesh::ClimbBeckeLadder(Rung(80,29), 1e-5, cal, [&](const MeshParams& a, const MeshParams& b){return dist(a,b).delivered;}, 0);
    EXPECT_EQ(unstated.end, qcMesh::BeckeClimbResult::End::AxisEnd);
    EXPECT_EQ(unstated.raises, 0);
}

//! The roundoff of a mesh sum grows as sqrt(N) u |scale| (statistical), and an upper bound on N only raises it.
TEST(BeckeClimb, MeshSumRoundoffGrowsAsTheRootOfThePointCount)
{
    const double u=std::numeric_limits<double>::epsilon();
    EXPECT_DOUBLE_EQ(qcMesh::MeshSumRoundoff(1e4, 2.0), 100*u*2.0);
    EXPECT_DOUBLE_EQ(qcMesh::MeshSumRoundoff(4e4, -2.0), 2*qcMesh::MeshSumRoundoff(1e4, 2.0));
    EXPECT_DOUBLE_EQ(qcMesh::MeshSumRoundoff(0.0, 1.0), u) << "an empty sum is floored at one term";
}

//! A SITE WITHOUT THE RULE: the angular rung a site cannot build (the builder's AngularRuleMissing, MnO's 12-op site past 53) ends the
//! angular axis UNAUDITED -- AxisEnd, never Settled -- whether the audit or the look-ahead needed it; the radial axis still climbs.
TEST(BeckeClimb, AnUnbuildableAngularRungEndsTheAxisUnaudited)
{
    const qcMesh::BeckeLadderCalibration cal;
    const Model m{.A=1e-6, .f=0.4, .B=2e-4, .g=0.2};
    auto dist=[&](const MeshParams& a, const MeshParams& b)
    {
        EXPECT_TRUE(a.angularDegree<=53 && b.angularDegree<=53) << "a rung the site cannot build is never measured";
        return m.Distance(a,b);
    };
    const qcMesh::BeckeAngularRuleQuery ruleOn=[](int degree)
    {
        using O=Outcome<int, qcMesh::AngularRuleMissing>;
        return degree>53 ? O::Fail({degree, 0, "no rule past 53 on this site"}) : O::Ok(degree);
    };
    {   // the look-ahead needs L65: unaudited
        const auto R=qcMesh::ClimbBeckeLadder(Rung(40,47), 1e-5, cal, dist, 0, ruleOn);
        EXPECT_EQ(R.end, qcMesh::BeckeClimbResult::End::AxisEnd);
        EXPECT_NE(R.why.find("angular"), std::string::npos) << R.why;
        ASSERT_TRUE(R.missingRule.has_value());
        EXPECT_EQ(R.missingRule->degree, 65) << "the degree the site lacks is named: " << R.why;
        EXPECT_GT(R.mesh.nRadial, 40) << "the radial axis climbed regardless";
    }
    {   // the audit itself needs L65
        const auto R=qcMesh::ClimbBeckeLadder(Rung(40,53), 1e-5, cal, dist, 0, ruleOn);
        EXPECT_EQ(R.end, qcMesh::BeckeClimbResult::End::AxisEnd);
        EXPECT_EQ(R.mesh.angularDegree, 53);
        ASSERT_TRUE(R.missingRule.has_value());
    }
}

TEST(BeckeClimb, OneAxisAloneWouldStopEarlyBothAxesDoNot)
{
    // The per-axis caveat (doc/Records/SeedTestReport.md addendum, LiF nR 30): the angular part is converged, the radial part is not.  The
    // angular difference reads tiny; only the radial audit sees the error.
    const qcMesh::BeckeLadderCalibration cal;
    const Model m{.A=1e-9, .f=0.5, .B=2e-3, .g=0.1};
    const auto R=qcMesh::ClimbBeckeLadder(Rung(40,53), 1e-5, cal, [&](const MeshParams& a, const MeshParams& b){return m.Distance(a,b);}, 0);
    ASSERT_EQ(R.end, qcMesh::BeckeClimbResult::End::Settled);
    ASSERT_GE(R.steps.size(), 2u);
    EXPECT_EQ(R.steps[0].axis, "angular");
    EXPECT_FALSE(R.steps[0].over) << "the angular audit alone would accept the starting rung";
    EXPECT_TRUE(R.steps[1].over) << "the radial audit refuses it";
    EXPECT_GT(R.mesh.nRadial, 40);
    EXPECT_LE(m.Error(R.mesh), 1e-5);
}

TEST(BeckeClimb, AfterTheOtherAxisMovesARatioNearOneRaisesAConvergedAxis)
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
    const auto R=qcMesh::ClimbBeckeLadder(Rung(40,53), target, cal, [&](const MeshParams& a, const MeshParams& b)
    {
        const double d=m.Distance(a,b);
        if (a.nRadial==b.nRadial) { noise*=1.0-1e-9; return d*noise; }
        return d;
    }, 0);
    // With a difference that keeps shrinking by a hair, every re-measure reads r ~ 1, so the artefact walks the converged axis to its TOP:
    // the climb ends unsettled at degree 89 (honestly reported, never an early stop) -- the cost hazard the OpenWork row names.
    EXPECT_EQ(R.end, qcMesh::BeckeClimbResult::End::AxisEnd);
    EXPECT_EQ(R.mesh.angularDegree, 89) << "the converged angular axis climbed to its end";
    EXPECT_LE(m.Error(R.mesh), target) << "the stop is safe";
}

TEST(BeckeClimb, AConfirmingRoundRaisesAtMostOnceAndSaysSo)
{
    const qcMesh::BeckeLadderCalibration cal;
    const Model m{.A=3e-4, .f=0.4, .B=2e-4, .g=0.2};
    auto dist=[&](const MeshParams& a, const MeshParams& b){return m.Distance(a,b);};
    const auto settled=qcMesh::ClimbBeckeLadder(Rung(40,29), 1e-5, cal, dist, 0);
    const auto confirm=qcMesh::ClimbBeckeLadder(settled.mesh, 1e-5, cal, dist, 1);
    EXPECT_EQ(confirm.end, qcMesh::BeckeClimbResult::End::Settled) << "the settled rung confirms at the same D";
    EXPECT_EQ(confirm.raises, 0);
    EXPECT_EQ(confirm.steps.size(), 2u) << "one audit per axis, no more";
    // At a D where the settled rung is over (the confirming audit DISAGREES), the round raises once and stops, unaudited -- never loops.
    const auto disagree=qcMesh::ClimbBeckeLadder(Rung(40,29), 1e-5, cal, dist, 1);
    EXPECT_EQ(disagree.end, qcMesh::BeckeClimbResult::End::RaiseCap);
    EXPECT_EQ(disagree.raises, 1);
    EXPECT_EQ(disagree.steps.size(), 2u);
    EXPECT_TRUE(disagree.mesh.nRadial>40 || disagree.mesh.angularDegree>29) << "the raise is one rung on one axis";
}

TEST(BeckeClimb, AnAxisAtItsEndIsUnauditedTheOtherStillClimbs)
{
    const qcMesh::BeckeLadderCalibration cal;
    const Model m{.A=1e-9, .f=0.5, .B=2e-4, .g=0.2};
    std::map<std::pair<int,int>, int> calls;
    const auto R=qcMesh::ClimbBeckeLadder(Rung(40,89), 1e-5, cal, [&](const MeshParams& a, const MeshParams& b)
    {
        ++calls[{a.nRadial*1000+a.angularDegree, b.nRadial*1000+b.angularDegree}];
        return m.Distance(a,b);
    }, 0);
    EXPECT_EQ(R.end, qcMesh::BeckeClimbResult::End::AxisEnd) << "degree 89 is the angular axis's top";
    EXPECT_NE(R.why.find("angular"), std::string::npos) << R.why;
    EXPECT_GT(R.mesh.nRadial, 40) << "the radial axis climbed regardless";
    EXPECT_LE(m.Rad(R.mesh.nRadial), 1e-5);
    for (const auto& s : R.steps) EXPECT_EQ(s.axis, "radial");
    for (const auto& [k, n] : calls) EXPECT_EQ(n, 1) << "each pair is measured once";
}

TEST(BeckeClimb, AStateOfNoRungsLeftOnEitherAxisIsReportedNotLooped)
{
    const qcMesh::BeckeLadderCalibration cal;
    const Model m{.A=1e-3, .f=0.99, .B=1e-3, .g=0.99};   // never meets 1e-9 on this ladder
    const auto R=qcMesh::ClimbBeckeLadder(Rung(40,29), 1e-9, cal, [&](const MeshParams& a, const MeshParams& b){return m.Distance(a,b);}, 0);
    EXPECT_EQ(R.end, qcMesh::BeckeClimbResult::End::AxisEnd);
    EXPECT_EQ(R.mesh.angularDegree, 89);
    EXPECT_LE(R.raises, 7+5);
}

TEST(BeckeClimb, ABadArgumentThrows)
{
    const qcMesh::BeckeLadderCalibration cal;
    auto zero=[](const MeshParams&, const MeshParams&){return 0.0;};
    EXPECT_THROW(qcMesh::ClimbBeckeLadder(Rung(40,29), 1e-5, cal, zero, -1), std::invalid_argument);
    EXPECT_THROW(qcMesh::ClimbBeckeLadder(Rung(40,29), 0.0,  cal, zero, 0),  std::invalid_argument);
}

//! A CONFIRMING ROUND CARRIES THE RATIO (lane S 2026-12-04; the MnO shape: GPW_MnO.Γ_Becke_U_LMult_Shub_Pol_Smear_CP2K_Long).  Round 0 settles
//! L47 on a ratio (L41 -> L47 over, L47 -> L53 under it).  The confirming round, at a D one re-convergence away, measures L47 -> L53 again
//! with no difference below it this round; the site has no rule past 53, so without the carried ratio the axis ends UNAUDITED (AxisEnd).
//! With round 0's steps it re-forms the ratio against round 0's L41 -> L47 and settles, measuring nothing past 53.
TEST(BeckeClimb, AConfirmingRoundCarriesTheRatioRoundZeroMeasuredOnTheSamePair)
{
    const qcMesh::BeckeLadderCalibration cal;
    const double target=1e-5;
    const Model round0{.A=0.02, .f=0.07, .B=1e-12, .g=0.2};
    const Model moved {.A=0.021, .f=0.07, .B=1e-12, .g=0.2};   // the re-converged D: the differences moved by 5%
    const qcMesh::BeckeAngularRuleQuery ruleOn=[](int degree)
    {
        using O=Outcome<int, qcMesh::AngularRuleMissing>;
        return degree>53 ? O::Fail({degree, 0, "no rule past 53 on this site"}) : O::Ok(degree);
    };
    auto distOf=[](const Model& m)
    {
        return [&m](const MeshParams& a, const MeshParams& b)
        {
            EXPECT_TRUE(a.angularDegree<=53 && b.angularDegree<=53) << "a rung the site cannot build is never measured";
            return qcMesh::BeckeRungDifference(m.Distance(a,b));
        };
    };
    const auto R0=qcMesh::ClimbBeckeLadder(Rung(40,41), target, cal, distOf(round0), 0, ruleOn);
    ASSERT_EQ(R0.end, qcMesh::BeckeClimbResult::End::Settled) << R0.why;
    ASSERT_EQ(R0.mesh.angularDegree, 47);
    const auto bare=qcMesh::ClimbBeckeLadder(R0.mesh, target, cal, distOf(moved), 1, ruleOn);
    EXPECT_EQ(bare.end, qcMesh::BeckeClimbResult::End::AxisEnd) << "without the carry: no ratio, no rung past 53";
    const auto R1=qcMesh::ClimbBeckeLadder(R0.mesh, target, cal, distOf(moved), 1, ruleOn, R0.steps);
    ASSERT_EQ(R1.end, qcMesh::BeckeClimbResult::End::Settled) << R1.why;
    EXPECT_EQ(R1.raises, 0);
    ASSERT_FALSE(R1.steps.empty());
    const auto& s=R1.steps.front();
    ASSERT_EQ(s.axis, "angular");
    EXPECT_TRUE(s.carried);
    EXPECT_FALSE(s.beyond.has_value()) << "the carried difference is the one below, not a look past";
    const double dBelow0=round0.Distance(Rung(40,41), Rung(40,47)), d1=moved.Distance(Rung(40,47), Rung(40,53));
    EXPECT_DOUBLE_EQ(s.below, dBelow0) << "round 0's difference below, kept";
    EXPECT_DOUBLE_EQ(s.ratio, d1/dBelow0) << "the ratio re-formed with THIS round's d1";
    EXPECT_DOUBLE_EQ(s.tailEstimate, qcMesh::BeckeTailEstimate(d1, dBelow0));
    EXPECT_LE(moved.Error(R1.mesh), target) << "the stop is safe";
}

//! The carried ratio stands only while the new d1 keeps it converging: a d1 that LEFT it (re-formed r >= 1) is no ratio, so the axis looks
//! one rung past as a first measurement does.  A carried look past is reused, never re-measured (OpenWork §4 lever (c): NaF's L77 reference).
TEST(BeckeClimb, ACarriedRatioTheNewDifferenceLeftIsNotUsedACarriedLookPastIsNotRemeasured)
{
    const qcMesh::BeckeLadderCalibration cal;
    const double target=1e-5;
    const Model m{.A=1e-3, .f=0.07, .B=1e-12, .g=0.2};   // L41 -> L47 4.6e-6 under the target: the first measurement looks past
    std::map<std::pair<int,int>, int> calls;
    auto dist=[&](const MeshParams& a, const MeshParams& b)
    {
        if (a.nRadial==b.nRadial) ++calls[{a.angularDegree, b.angularDegree}];
        return qcMesh::BeckeRungDifference(m.Distance(a,b));
    };
    const auto R0=qcMesh::ClimbBeckeLadder(Rung(40,41), target, cal, dist, 0);
    ASSERT_EQ(R0.end, qcMesh::BeckeClimbResult::End::Settled) << R0.why;
    ASSERT_EQ(R0.mesh.angularDegree, 41);
    ASSERT_TRUE(R0.steps.front().beyond.has_value()) << "round 0 looked past";
    calls.clear();
    const auto R1=qcMesh::ClimbBeckeLadder(R0.mesh, target, cal, dist, 1, {}, R0.steps);
    ASSERT_EQ(R1.end, qcMesh::BeckeClimbResult::End::Settled) << R1.why;
    EXPECT_TRUE(R1.steps.front().carried);
    EXPECT_EQ(calls[std::make_pair(47,53)], 0) << "the look-past pair is carried, not measured again";
    EXPECT_EQ(calls[std::make_pair(41,47)], 1);
    // A carried difference the new d1 has left: a carried difference below that is SMALLER than d1 (r >= 1) forms no ratio.
    std::vector<qcMesh::BeckeClimbStep> left=R0.steps;
    left.front().beyond.reset(); left.front().below=1e-7;
    calls.clear();
    const auto R2=qcMesh::ClimbBeckeLadder(R0.mesh, target, cal, dist, 1, {}, left);
    EXPECT_FALSE(R2.steps.front().carried) << "r = d1/below >= 1: the carry is refused";
    EXPECT_TRUE(R2.steps.front().beyond.has_value()) << "so the axis looks past, measured";
    EXPECT_EQ(calls[std::make_pair(47,53)], 1);
}
