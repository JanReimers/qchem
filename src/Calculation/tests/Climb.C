// File: Calculation/tests/Climb.C  The one climb engine's SHARED rules (qchem.Climb, V-PILOT-CLIMB), on synthetic one- and two-axis ladders.
// The engine's parity with the loops it replaces (ClimbBeckeLadder, BallClimb::Climb) is UTCalculation's ClimbParity; here are the rules
// those loops each lacked: the empty-pair skip and throw, the per-axis stop, a stated axis, a refused reference on a ladder, the raise
// admission, and the open end on a SingleDifference ladder's top.
#include <gtest/gtest.h>
#include <cmath>
#include <functional>
#include <map>
#include <string>
#include <vector>
import qchem.Climb;
import qchem.Reporting;   // report::json: the step record

using namespace qchem;

namespace
{
//! A ladder client: axis k's rungs are 0..top[k]; a point's error is the sum of each axis's err(k, rung); the distance between two points
//! is |error(a) - error(b)|, summed axis by axis.  Hooks: identity (default: the point), a refusal predicate, a run-admission predicate.
class LadderClient : public ClimbClient
{
public:
    std::vector<ClimbAxis> axes;
    std::vector<int> top;
    std::function<double(size_t, double)> err;
    std::function<std::string(const ClimbPoint&)> identity;
    std::function<bool(const ClimbPoint&, const ClimbPoint&)> refuse;
    std::function<bool(const ClimbPoint&)> runTooBig;
    std::map<std::pair<ClimbPoint, ClimbPoint>, int> calls;

    const std::vector<ClimbAxis>& Axes() const override {return axes;}
    Outcome<ClimbPoint, ClimbRungMissing> Above(const ClimbPoint& at, size_t a) override
    {
        if (at[a]>=top[a]) return Outcome<ClimbPoint, ClimbRungMissing>::Fail({});
        ClimbPoint p=at; p[a]+=1.0;
        return Outcome<ClimbPoint, ClimbRungMissing>::Ok(p);
    }
    std::string Identity(const ClimbPoint& p) const override {return identity ? identity(p) : Name(p);}
    std::string Name(const ClimbPoint& p) const override
    {
        std::string s;
        for (double x : p) s+=(s.empty() ? "" : "/")+std::to_string(int(x));
        return s;
    }
    double Error(const ClimbPoint& p) const {double e=0.0; for (size_t a=0;a<p.size();++a) e+=err(a, p[a]); return e;}
    Outcome<ClimbDifference, ClimbRefusal> Distance(const ClimbPoint& a, const ClimbPoint& b) override
    {
        ++calls[{a, b}];
        if (refuse && refuse(a, b)) return Outcome<ClimbDifference, ClimbRefusal>::Fail({"too big"});
        double d=0.0;   // axis by axis, so an axis that did not move reads the same difference to the last bit
        for (size_t k=0;k<a.size();++k) d+=err(k, a[k])-err(k, b[k]);
        return Outcome<ClimbDifference, ClimbRefusal>::Ok(std::fabs(d));
    }
    std::optional<ClimbRefusal> AdmitRun(const ClimbPoint& to) override
    {
        if (runTooBig && runTooBig(to)) return ClimbRefusal{"the run does not fit at "+Name(to)};
        return std::nullopt;
    }
};

LadderClient OneAxis(ClimbTailModel model, int top, std::function<double(double)> e, bool stated=false)
{
    LadderClient c;
    c.axes={{"x", model, stated}};
    c.top={top};
    c.err=[e](size_t, double r){return e(r);};
    return c;
}
}

TEST(Climb, TheGeometricModelsAreTheBeckeLoopsOwn)
{
    EXPECT_DOUBLE_EQ(ClimbTailEstimate(1e-5, std::nullopt), 1e-5);
    EXPECT_NEAR(ClimbTailEstimate(1e-5, 4e-5), 1e-5/0.75, 1e-20);
    EXPECT_DOUBLE_EQ(ClimbTailEstimate(4e-5, 1e-5), 4e-5);
    // A rung that saw NO change (OH-, cloud run of 2026-12-30): the optimizer divided by the difference below before asking whether there is
    // one, and the discarded 0/0 stopped the run.  The trap is this check: a 0/0 here aborts the test.
    volatile double zero=0.0;
    std::optional<double> none(zero); none.reset();   // unset, and the bytes behind it are 0
    EXPECT_EQ(ClimbTailEstimate(zero, none), 0.0);
    EXPECT_EQ(ClimbTailEstimate(zero, std::optional<double>(zero)), 0.0);
    EXPECT_TRUE(std::isinf(ClimbLookAheadEstimate(zero, zero)));
    EXPECT_TRUE(std::isinf(ClimbChainEstimate({zero, zero, zero})));
    EXPECT_DOUBLE_EQ(ClimbChainEstimate({4e-6, 1e-6}), ClimbLookAheadEstimate(4e-6, 1e-6));
    EXPECT_TRUE(std::isinf(ClimbChainEstimate({1e-6, 2e-6, 3e-6})));
    const double A=7.0, b=2.5;
    auto annulus=[&](double c1, double c2){return RateReading{c1, c2, A*(std::exp(-b*c1)-std::exp(-b*c2))};};
    const auto m=FitRateTail(annulus(2,4), annulus(4,8));
    ASSERT_TRUE(m);
    EXPECT_NEAR(m->b, b, 1e-9*b);
    EXPECT_NEAR(m->A, A, 1e-8*A);
    EXPECT_FALSE(FitRateTail(annulus(2,4), {4, 8, annulus(4,8).d, true})) << "no rate through a reading at roundoff";
}

TEST(Climb, ItRaisesTheAxisFurthestOverUntilBothMeetAtOnePoint)
{
    LadderClient c;
    c.axes={{"a", ClimbTailModel::SingleDifference}, {"b", ClimbTailModel::SingleDifference}};
    c.top={10, 10};
    c.err=[](size_t a, double r){return (a==0 ? 3e-4 : 2e-4)*std::pow(a==0 ? 0.4 : 0.2, r);};
    const ClimbResult R=Climb(c, {0, 0}, {.target=1e-5});
    ASSERT_EQ(R.end, ClimbResult::End::Settled) << R.why;
    EXPECT_EQ(R.raises, int(R.point[0]+R.point[1]));
    EXPECT_LE(c.err(0, R.point[0]), 1e-5/0.6);
    EXPECT_LE(c.err(1, R.point[1]), 1e-5/0.8);
    for (const auto& [k, n] : c.calls) EXPECT_EQ(n, 1) << "each pair once";
}

//! THE SUM RULE (Judge::Sum): each axis is planted UNDER the target and their sum over it.  Judged alone they settle with the point off by 1.4
//! targets; together, the axis with the larger error is raised once, and what is left meets the target.
TEST(Climb, TwoAxesUnderTheTargetWhoseSumIsOverItRaiseTheLargerOne)
{
    for (const bool chain : {false, true})
    {
        LadderClient c;
        c.axes={{"a", chain ? ClimbTailModel::ChainLookPast : ClimbTailModel::SingleDifference}, {"b", ClimbTailModel::SingleDifference}};
        c.top={10, 10};
        c.err=[](size_t a, double r){return (a==0 ? 6e-6 : 8e-6)*std::pow(0.01, r);};
        const double target=1e-5;
        const ClimbResult alone=Climb(c, {0, 0}, {.target=target});
        ASSERT_EQ(alone.end, ClimbResult::End::Settled) << alone.why;
        EXPECT_EQ(alone.raises, 0);
        EXPECT_GT(c.Error(alone.point), target) << "the defect: settled, and off by more than the target";
        EXPECT_TRUE(alone.sumOver.empty());

        const ClimbResult R=Climb(c, {0, 0}, {.target=target, .judge=ClimbRules::Judge::Sum});
        ASSERT_EQ(R.end, ClimbResult::End::Settled) << R.why;
        EXPECT_EQ(R.point, (ClimbPoint{0, 1})) << "b carries the larger error";
        EXPECT_LE(c.Error(R.point), target);
        ASSERT_EQ(R.sumOver.size(), 1u);
        EXPECT_EQ(R.sumOver[0].axis, 1u);
        EXPECT_TRUE(R.sumOver[0].raised);
        EXPECT_GT(ClimbErrorSum(R.sumOver[0].estimates), target);
        ASSERT_TRUE(R.errorSum);
        EXPECT_LE(*R.errorSum, target);
        for (const auto& s : R.steps) if (s.axis==0) EXPECT_DOUBLE_EQ(s.allowance, target-s.spent) << "a is judged on what b leaves";
    }
}

//! Judge::Sum with a STATED axis: the larger error is the stated axis's, so the other one is raised; with every axis stated nothing is.
TEST(Climb, TheSumRuleNeverRaisesAStatedAxis)
{
    LadderClient c;
    c.axes={{"a", ClimbTailModel::SingleDifference}, {"b", ClimbTailModel::SingleDifference, true}};
    c.top={10, 10};
    c.err=[](size_t a, double r){return (a==0 ? 6e-6 : 8e-6)*std::pow(0.01, r);};
    const ClimbResult R=Climb(c, {0, 0}, {.target=1e-5, .judge=ClimbRules::Judge::Sum});
    EXPECT_EQ(R.end, ClimbResult::End::Settled) << R.why;
    EXPECT_EQ(R.point, (ClimbPoint{1, 0}));
    c.axes[0].stated=true;
    const ClimbResult S=Climb(c, {0, 0}, {.target=1e-5, .judge=ClimbRules::Judge::Sum});
    EXPECT_EQ(S.end, ClimbResult::End::StatedOver);
    EXPECT_EQ(S.raises, 0);
    ASSERT_EQ(S.sumOver.size(), 1u);
    EXPECT_FALSE(S.sumOver[0].raised);
}

//! THE ATOM'S STOP: each axis climbs alone with the others held, one after the other; a stated axis is measured and never raised, and the
//! next axis still climbs; a confirming round's cap is PER AXIS.
TEST(Climb, PerAxisClimbsEachAxisAloneAndAStatedAxisIsAuditedOnly)
{
    LadderClient c;
    c.axes={{"xcRadial", ClimbTailModel::SingleDifference}, {"hartreeRadial", ClimbTailModel::SingleDifference, true},
            {"coulombFitRung", ClimbTailModel::SingleDifference}};
    c.top={8, 8, 8};
    c.err=[](size_t a, double r){return (a==0 ? 1e-3 : a==1 ? 1e-4 : 5e-5)*std::pow(0.3, r);};
    const ClimbResult R=Climb(c, {0, 0, 0}, {.target=1e-6, .stop=ClimbRules::Stop::PerAxis});
    ASSERT_EQ(R.axisEnd.size(), 3u);
    EXPECT_EQ(R.axisEnd[0], ClimbResult::End::Settled);
    EXPECT_EQ(R.axisEnd[1], ClimbResult::End::StatedOver) << "the stated Hartree grid misses eps: audited, never raised";
    EXPECT_EQ(R.axisEnd[2], ClimbResult::End::Settled);
    EXPECT_EQ(R.end, ClimbResult::End::StatedOver);
    EXPECT_EQ(R.point[1], 0.0);
    EXPECT_GT(R.point[0], 0.0);
    EXPECT_GT(R.point[2], 0.0) << "the axis after the stated one still climbs";
    for (const auto& s : R.steps) if (s.axis==0) EXPECT_TRUE(s.rung[1]==0 && s.rung[2]==0) << "each axis climbs with the later ones held";
    // a confirming round: at most one raise on EACH axis
    const ClimbResult C=Climb(c, {0, 0, 0}, {.target=1e-6, .stop=ClimbRules::Stop::PerAxis, .maxRaises=1});
    EXPECT_EQ(C.axisEnd[0], ClimbResult::End::RaiseCap);
    EXPECT_EQ(C.axisEnd[2], ClimbResult::End::RaiseCap);
    EXPECT_EQ(C.raises, 2);
    EXPECT_EQ(C.end, ClimbResult::End::RaiseCap);
}

//! A ladder's top on a SingleDifference axis (the atom's AtomGridLadderTop) ends the axis UNAUDITED, never raised: rule 1, the same End as
//! Becke's open chain.
TEST(Climb, ALadderTopEndsTheAxisUnaudited)
{
    LadderClient c=OneAxis(ClimbTailModel::SingleDifference, 2, [](double r){return 1e-3*std::pow(0.5, r);});
    const ClimbResult R=Climb(c, {0}, {.target=1e-9});
    EXPECT_EQ(R.end, ClimbResult::End::AxisEnd);
    EXPECT_EQ(R.point[0], 2.0);
    EXPECT_NE(R.why.find("no rung above"), std::string::npos) << R.why;
}

//! RULE (A) on a ChainLookPast axis: no ratio converges, the measured sum is under the target, and there is no rung past -- the axis ends
//! where it is, unaudited, with its measured sum (the LiCoO2 readings).  The same readings over a tight target raise.
TEST(Climb, AnOpenChainAtTheLaddersEndUnderTheTargetStaysAtItsRung)
{
    const std::vector<double> d={1.84e-7, 1.85e-7, 2.28e-7};   // L53/L65, L65/L77, L77/L89
    LadderClient c=OneAxis(ClimbTailModel::ChainLookPast, 3, [&](double r){double e=0.0; for (int k=int(r);k<3;++k) e+=d[k]; return e;});
    const ClimbResult R=Climb(c, {0}, {.target=4e-5});
    EXPECT_EQ(R.end, ClimbResult::End::AxisEnd);
    EXPECT_EQ(R.raises, 0);
    ASSERT_EQ(R.steps.size(), 1u);
    EXPECT_TRUE(R.steps[0].openAtEnd);
    EXPECT_NEAR(R.steps[0].measuredSum, d[0]+d[1]+d[2], 1e-20);
    EXPECT_NE(R.why.find("the ladder's end"), std::string::npos) << R.why;
    EXPECT_GT(Climb(c, {0}, {.target=1e-7}).raises, 0) << "a sum over the target raises";
}

//! RULE 2: a rung reaching the SAME grid as the one below (a site-adapted substitution maps two degrees to one rule) is skipped, and the
//! skip is recorded on the step that walked past it; the pair is never measured.
TEST(Climb, ALadderRungWithTheSameIdentityIsSkippedAndRecorded)
{
    LadderClient c=OneAxis(ClimbTailModel::SingleDifference, 4, [](double r){return 1e-4*std::pow(0.1, r>=2 ? r-1 : std::min(r, 1.0));});
    c.identity=[](const ClimbPoint& p){return std::to_string(p[0]==2.0 ? 1 : int(p[0]));};   // rung 2 builds rung 1's grid
    const ClimbResult R=Climb(c, {1}, {.target=1e-3});
    ASSERT_FALSE(R.steps.empty());
    ASSERT_EQ(R.steps[0].skips.size(), 1u);
    EXPECT_EQ(R.steps[0].skips[0].rung, ClimbPoint{2});
    EXPECT_NE(R.steps[0].skips[0].why.find("same identity as 1"), std::string::npos) << R.steps[0].skips[0].why;
    EXPECT_EQ(R.steps[0].reference, ClimbPoint{3}) << "measured against the next rung with a new grid";
    EXPECT_EQ(c.calls.count({ClimbPoint{1}, ClimbPoint{2}}), 0u) << "the empty pair is never measured";
}

//! RULE 2, the other half: a reading whose two ends share an identity ANYWAY (a MeasuredRate axis's reference, the client's choice)
//! throws -- an empty certificate is never a reading (the ball's RequireDistinct, ruling 2026-12-11).
TEST(Climb, AReadingWhoseEndsShareAnIdentityThrows)
{
    LadderClient c=OneAxis(ClimbTailModel::MeasuredRate, 100, [](double r){return std::exp(-r);});
    c.identity=[](const ClimbPoint&){return std::string("one grid");};
    EXPECT_THROW(Climb(c, {2}, {.target=1e-6, .rateMargin=1.25, .rateMinStep=1.2}), std::logic_error);
}

//! A NaN DISTANCE THROWS (D-NAN-SWALLOW-PROD): it compares false against every target, so the axis read SETTLED on a term that went NaN.
TEST(Climb, ANaNDistanceThrowsNeverSettles)
{
    LadderClient c=OneAxis(ClimbTailModel::SingleDifference, 8, [](double r){return r>=2.0 ? std::numeric_limits<double>::quiet_NaN() : 1e-3*std::pow(0.3, r);});
    try {(void)Climb(c, {0}, {.target=1e-7}); ADD_FAILURE() << "a NaN distance was accepted";}
    catch (const std::runtime_error& e) {EXPECT_NE(std::string(e.what()).find("NaN"), std::string::npos) << e.what();}
}

//! RULE 5 on a ladder: a refused reference stops the climb NOT SETTLED at the last point measured (no model to predict past it).
TEST(Climb, ARefusedReferenceOnALadderStopsAtTheLastPointMeasured)
{
    LadderClient c=OneAxis(ClimbTailModel::SingleDifference, 8, [](double r){return 1e-3*std::pow(0.3, r);});
    c.refuse=[](const ClimbPoint&, const ClimbPoint& b){return b[0]>=3.0;};
    const ClimbResult R=Climb(c, {0}, {.target=1e-7});
    EXPECT_EQ(R.end, ClimbResult::End::Refused);
    EXPECT_EQ(R.point[0], 2.0);
    ASSERT_TRUE(R.refusal);
    EXPECT_EQ(R.refusal->reason, "too big");
}

//! RULE 4: the point a climb hands back is admitted first; a run that does not fit there is REFUSED ON RESOURCES (RefusedRun), the point
//! kept so the policy can name it.  A climb that raised nothing admits nothing.
TEST(Climb, ARaisedPointTheRunCannotHoldIsRefusedOnResources)
{
    LadderClient c=OneAxis(ClimbTailModel::SingleDifference, 8, [](double r){return 1e-3*std::pow(0.3, r);});
    c.runTooBig=[](const ClimbPoint& p){return p[0]>=3.0;};
    const ClimbResult R=Climb(c, {0}, {.target=1e-6});
    EXPECT_EQ(R.end, ClimbResult::End::RefusedRun);
    EXPECT_GE(R.point[0], 3.0);
    ASSERT_TRUE(R.refusal);
    const ClimbResult none=Climb(c, {0}, {.target=1.0});
    EXPECT_EQ(none.end, ClimbResult::End::Settled) << "nothing raised, nothing to admit";
}

TEST(Climb, ABadArgumentThrows)
{
    LadderClient c=OneAxis(ClimbTailModel::SingleDifference, 4, [](double){return 0.0;});
    EXPECT_THROW(Climb(c, {0}, {.target=0.0}), std::invalid_argument);
    EXPECT_THROW(Climb(c, {0}, {.target=1e-5, .maxRaises=-1}), std::invalid_argument);
    EXPECT_THROW(Climb(c, {0, 0}, {.target=1e-5}), std::invalid_argument) << "a point per axis";
    LadderClient r=OneAxis(ClimbTailModel::MeasuredRate, 4, [](double){return 0.0;});
    EXPECT_THROW(Climb(r, {1}, {.target=1e-5, .rateMargin=2.5, .rateMinStep=1.2}), std::invalid_argument) << "never past one doubling";
    EXPECT_THROW(Climb(c, {0}, {.target=1e-5, .stop=ClimbRules::Stop::PerAxis, .judge=ClimbRules::Judge::Sum}), std::invalid_argument) << "a sum is one point's";
    EXPECT_THROW(Climb(r, {1}, {.target=1e-5, .judge=ClimbRules::Judge::Sum, .rateMargin=1.5, .rateMinStep=1.2}), std::invalid_argument);
}

//! THE ONE STEP SCHEMA (V-PILOT-CLIMB step 5): every pilot adds ClimbStepRecord under "climb" -- the same keys whatever the model, the rate
//! and its roundoff only on a MeasuredRate axis, the skipped rungs spelled by the client.
TEST(Climb, EveryStepRecordCarriesTheSameKeys)
{
    LadderClient c=OneAxis(ClimbTailModel::SingleDifference, 4, [](double r){return 1e-4*std::pow(0.1, r>=2 ? r-1 : std::min(r, 1.0));});
    c.identity=[](const ClimbPoint& p){return std::to_string(p[0]==2.0 ? 1 : int(p[0]));};
    const ClimbResult R=Climb(c, {1}, {.target=1e-3});
    ASSERT_FALSE(R.steps.empty());
    const auto j=ClimbStepRecord(R.steps[0], [&](const ClimbPoint& p){return c.Name(p);});
    for (const char* k : {"model", "allowance", "spent", "roundoff", "openAtEnd", "measuredSum", "carried", "ratio", "below", "seeded", "skips"})
        EXPECT_TRUE(j.contains(k)) << k;
    EXPECT_EQ(j["model"], "SingleDifference");
    EXPECT_FALSE(j.contains("rate")) << "the rate is a MeasuredRate axis's";
    ASSERT_EQ(j["skips"].size(), 1u);
    EXPECT_EQ(j["skips"][0]["rung"], "2");
    EXPECT_EQ(NameOf(R.end), "Settled");
}
