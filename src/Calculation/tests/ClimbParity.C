// File: Calculation/tests/ClimbParity.C  V-PILOT-CLIMB step 1: the ONE climb engine (qchem.Climb) against the two loops it replaces,
// qcMesh::ClimbBeckeLadder and BallClimb::Climb, on the same distances.  Every reading, estimate and end must be EQUAL (bit for bit), on
// each scenario of the two loops' own unit tests and on a few thousand random ladders (plateaus, jumps, roundoff, missing rules, caps,
// carried ratios, refusals).  These clients are the shape steps 2 and 4 build in the policy layer; this file goes when the old loops do.
#include <gtest/gtest.h>
#include <cmath>
#include <iomanip>
#include <map>
#include <random>
#include <set>
#include <sstream>
import qchem.Climb;
import qchem.Mesh.BeckeClimb;
import qchem.Mesh.Recipe;
import qchem.RasterPilotBall;

using namespace qchem;
using qcMesh::MeshParams;

namespace
{
//==================================================================================================================================
//  BECKE: a client over ClimbBeckeLadder's own ladders and distance
//==================================================================================================================================
double AngularCode(const MeshParams& m) {return m.angularDegree*16.0+double(int(m.angular));}

class BeckeTestClient : public ClimbClient
{
public:
    BeckeTestClient(const MeshParams& start, const qcMesh::BeckeLadderCalibration& cal, qcMesh::BeckeRungDistance distance,
                    qcMesh::BeckeAngularRuleQuery ruleOn)
        : itsCal(cal), itsDistance(std::move(distance)), itsRuleOn(std::move(ruleOn)) {Register(start);}
    ClimbPoint Register(const MeshParams& m) {ClimbPoint p{AngularCode(m), double(m.nRadial)}; itsMeshes.emplace(p, m); return p;}
    const MeshParams& Mesh(const ClimbPoint& p) const {return itsMeshes.at(p);}

    const std::vector<ClimbAxis>& Axes() const override {return itsAxes;}
    Outcome<ClimbPoint, ClimbRungMissing> Above(const ClimbPoint& at, size_t axis) override
    {
        using O=Outcome<ClimbPoint, ClimbRungMissing>;
        const std::optional<MeshParams> up = axis==0 ? qcMesh::BeckeAngularRungAbove(Mesh(at), itsCal) : qcMesh::BeckeRadialRungAbove(Mesh(at));
        if (!up) return O::Fail({});
        const ClimbPoint p=Register(*up);
        if (axis==0 && itsRuleOn)
            if (auto r=itsRuleOn(up->angularDegree); !r)
                return O::Fail({false, "degree "+std::to_string(r.Error().degree)+" has no invariant rule on site "+std::to_string(r.Error().site), p});
        return O::Ok(p);
    }
    std::string Identity(const ClimbPoint& p) const override {return Name(p);}
    std::string Name(const ClimbPoint& p) const override
    {
        const MeshParams& m=Mesh(p);
        return std::to_string(m.nRadial)+"/"+std::to_string(m.angularDegree)+"/"+std::to_string(int(m.angular));
    }
    Outcome<ClimbDifference, ClimbRefusal> Distance(const ClimbPoint& a, const ClimbPoint& b) override
    {
        const qcMesh::BeckeRungDifference d=itsDistance(Mesh(a), Mesh(b));
        return Outcome<ClimbDifference, ClimbRefusal>::Ok(ClimbDifference(d.delivered, d.roundoff));
    }
private:
    const qcMesh::BeckeLadderCalibration& itsCal;
    qcMesh::BeckeRungDistance             itsDistance;
    qcMesh::BeckeAngularRuleQuery         itsRuleOn;
    std::map<ClimbPoint, MeshParams>      itsMeshes;   // every point the client handed out (keyed by value)
    std::vector<ClimbAxis> itsAxes{{"angular", ClimbTailModel::ChainLookPast, false}, {"radial", ClimbTailModel::SingleDifference, false}};
};

ClimbResult::End Map(qcMesh::BeckeClimbResult::End e)
{
    switch (e)
    {
        case qcMesh::BeckeClimbResult::End::Settled:  return ClimbResult::End::Settled;
        case qcMesh::BeckeClimbResult::End::AxisEnd:  return ClimbResult::End::AxisEnd;
        case qcMesh::BeckeClimbResult::End::RaiseCap: return ClimbResult::End::RaiseCap;
    }
    return ClimbResult::End::Refused;
}

bool Same(const ClimbPoint& p, const MeshParams& m) {return p==ClimbPoint{AngularCode(m), double(m.nRadial)};}

//! Both climbs on one ladder, compared field by field; returns both so a test can chain a confirming round.
struct BeckeBoth {qcMesh::BeckeClimbResult old; ClimbResult now;};
BeckeBoth ExpectSameAsBecke(const std::string& tag, const MeshParams& start, double target, const qcMesh::BeckeLadderCalibration& cal,
                            const qcMesh::BeckeRungDistance& dist, int maxRaises, const qcMesh::BeckeAngularRuleQuery& ruleOn={},
                            const std::vector<qcMesh::BeckeClimbStep>& carriedOld={}, const std::vector<ClimbStep>& carriedNow={})
{
    BeckeBoth b{qcMesh::ClimbBeckeLadder(start, target, cal, dist, maxRaises, ruleOn, carriedOld), {}};
    BeckeTestClient client(start, cal, dist, ruleOn);
    b.now=Climb(client, client.Register(start), ClimbRules{.target=target, .maxRaises=maxRaises}, carriedNow);
    const auto& o=b.old; const auto& n=b.now;
    SCOPED_TRACE(tag);
    EXPECT_EQ(Map(o.end), n.end) << "old: " << o.why << "\nnew: " << n.why;
    EXPECT_TRUE(Same(n.point, o.mesh));
    EXPECT_EQ(o.raises, n.raises);
    EXPECT_EQ(o.missingRule.has_value(), n.missingAt.has_value());
    if (o.missingRule && n.missingAt) EXPECT_EQ(o.missingRule->degree, int(n.missingAt->second[0]/16.0));
    EXPECT_EQ(o.why.empty(), n.why.empty());
    if (!o.why.empty())
        // Rule (A) at its shortest (2026-12-12, LiCoO2 cloud day): a first look past with no rung past it now reads OPEN AT END with the
        // measured sum d1, where the old loop said only "cannot look past"; the end and every number are unchanged.
        for (const char* phrase : {"the ladder's end", "no invariant rule", "has no rung above"})
            EXPECT_EQ(o.why.find(phrase)==std::string::npos, n.why.find(phrase)==std::string::npos) << phrase << "\nold: " << o.why << "\nnew: " << n.why;
    EXPECT_EQ(o.steps.size(), n.steps.size());
    for (size_t k=0;k<std::min(o.steps.size(), n.steps.size());++k)
    {
        const auto& s=o.steps[k]; const auto& t=n.steps[k];
        SCOPED_TRACE("step "+std::to_string(k));
        EXPECT_EQ(s.axis, t.axisName);
        EXPECT_TRUE(Same(t.rung, s.rung));
        EXPECT_TRUE(Same(t.reference, s.reference));
        EXPECT_EQ(s.delivered, t.delivered);
        EXPECT_EQ(s.tailEstimate, t.tailEstimate);
        EXPECT_EQ(s.over, t.over);
        EXPECT_EQ(s.beyond.has_value(), t.beyond.has_value());
        if (s.beyond && t.beyond) EXPECT_TRUE(Same(*t.beyond, *s.beyond));
        EXPECT_EQ(s.beyondDelivered, t.beyondDelivered);
        EXPECT_EQ(s.beyondAtRoundoff, t.beyondAtRoundoff);
        EXPECT_EQ(s.further.size(), t.further.size());
        for (size_t j=0;j<std::min(s.further.size(), t.further.size());++j)
        {
            EXPECT_TRUE(Same(t.further[j].rung, s.further[j].rung));
            EXPECT_EQ(s.further[j].delivered, t.further[j].delivered);
            EXPECT_EQ(s.further[j].atRoundoff, t.further[j].atRoundoff);
        }
        const bool shortestOpen = !s.openAtEnd && t.openAtEnd && !s.beyond && !t.beyond && !s.over;   // the old loop's "cannot look past" step
        if (shortestOpen) EXPECT_EQ(t.measuredSum, t.delivered) << "the chain is d1 alone";
        else { EXPECT_EQ(s.openAtEnd, t.openAtEnd); EXPECT_EQ(s.measuredSum, t.measuredSum); }
        EXPECT_EQ(s.ratio, t.ratio);
        EXPECT_EQ(s.below, t.below);
        EXPECT_EQ(s.carried, t.carried);
        EXPECT_TRUE(t.skips.empty()) << "a Becke ladder has no coincident rung";
    }
    return b;
}

const int kDeg[]={29,35,41,47,53,65,77,89};
const int kRad[]={40,60,80,100,120,140};
int RadIndex(int n) {for (int i=0;i<6;++i) if (kRad[i]==n) return i; return 0;}
MeshParams Rung(int nR, int L)
{
    MeshParams m=qcMesh::BeckeXCParams();
    m.nRadial=nR;
    m.angularDegree=L;
    m.angular=qcMesh::AngularKind::Lebedev;
    return m;
}
qcMesh::BeckeAngularRuleQuery RuleUpTo(int top)
{
    return [top](int degree)
    {
        using O=Outcome<int, qcMesh::AngularRuleMissing>;
        return degree>top ? O::Fail({degree, 0, "no rule past "+std::to_string(top)+" on this site"}) : O::Ok(degree);
    };
}

//==================================================================================================================================
//  THE BALL: a client over BallClimb's reader, the same reference rule the solid's pilot uses
//==================================================================================================================================
//! A synthetic ball: the Hartree tail T(e) at effective ball e, a reference refused past \c limit.  Both climbs read their OWN copy.
struct BallWorld
{
    double A=1.0, b=3.0, wobble=0.0, limit=1e9;
    std::set<double> built;
    double T(double e) const {return A*std::exp(-b*e)*(1.0+wobble*std::sin(7.0*e));}
    double AboveOf(double e) const
    {
        double eAbove=0.0;
        for (double r : built) if (r>e*(1.0+BallClimb::kCoincident) && (eAbove==0.0 || r<eAbove)) eAbove=r;
        return eAbove==0.0 ? 2.0*e : eAbove;
    }
    std::optional<double> Read(double e, double eAbove)
    {
        if (eAbove>limit) return std::nullopt;
        built.insert(eAbove); built.insert(e);
        return std::fabs(T(e)-T(eAbove));
    }
};

class BallTestClient : public ClimbClient
{
public:
    BallTestClient(BallWorld w, double scale) : itsWorld(std::move(w)), itsRoundoff(BallClimb::kRoundoff*std::max(scale, 1.0)) {}
    const std::vector<ClimbAxis>& Axes() const override {return itsAxes;}
    Outcome<ClimbPoint, ClimbRungMissing> Above(const ClimbPoint& at, size_t) override
    {
        return Outcome<ClimbPoint, ClimbRungMissing>::Ok({itsWorld.AboveOf(at[0])});
    }
    std::string Identity(const ClimbPoint& p) const override {std::ostringstream os; os<<std::setprecision(17)<<p[0]; return os.str();}
    std::string Name(const ClimbPoint& p) const override {return Identity(p);}
    Outcome<ClimbDifference, ClimbRefusal> Distance(const ClimbPoint& a, const ClimbPoint& b) override
    {
        const auto d=itsWorld.Read(a[0], b[0]);
        if (!d) return Outcome<ClimbDifference, ClimbRefusal>::Fail({"past the limit"});
        return Outcome<ClimbDifference, ClimbRefusal>::Ok(ClimbDifference(*d, itsRoundoff));
    }
private:
    BallWorld itsWorld;
    double    itsRoundoff;
    std::vector<ClimbAxis> itsAxes{{"ball", ClimbTailModel::MeasuredRate, false}};
};

ClimbResult ExpectSameAsBall(const std::string& tag, const BallWorld& world, double c0, double firstEstimate, double target, double scale)
{
    SCOPED_TRACE(tag);
    BallWorld w0=world;
    w0.built={c0, 2.0*c0};
    const BallReading first{c0, 2.0*c0, std::fabs(w0.T(c0)-w0.T(2.0*c0))};
    BallWorld wOld=w0;
    const BallClimb::Reader read=[&](double e) -> std::optional<BallReading>
    {
        const double eAbove=wOld.AboveOf(e);
        const auto d=wOld.Read(e, eAbove);
        if (!d) return std::nullopt;
        return BallReading{e, eAbove, *d};
    };
    const BallClimb::Result o=BallClimb::Climb(first, firstEstimate, read, target, scale);
    BallTestClient client(w0, scale);
    const ClimbRules rules{.target=target, .maxRaises=BallClimb::kMaxProbes+1, .rateMargin=BallClimb::kMargin, .rateMinStep=BallClimb::kMinStep,
                           .rateQuantum=0.25};
    const ClimbResult n=Climb(client, {c0}, rules, {}, ClimbSeed{0, {2.0*c0}, ClimbDifference(first.d, BallClimb::kRoundoff*std::max(scale, 1.0)), firstEstimate});
    EXPECT_EQ(o.next, n.point[0]);
    EXPECT_EQ(o.settled, n.end==ClimbResult::End::Settled);
    EXPECT_EQ(o.refused, n.end==ClimbResult::End::Refused);
    if (!o.settled && !o.refused) EXPECT_EQ(n.end, ClimbResult::End::RaiseCap) << "out of probes";
    EXPECT_EQ(o.model.has_value(), n.model.has_value());
    if (o.model && n.model) { EXPECT_EQ(o.model->A, n.model->A); EXPECT_EQ(o.model->b, n.model->b); }
    EXPECT_EQ(o.predictedTail, n.predictedTail);
    EXPECT_EQ(o.lastOver, n.lastOver);
    EXPECT_EQ(o.lastOverMiss, n.lastOverMiss);
    EXPECT_EQ(o.why, n.why);
    EXPECT_FALSE(n.steps.empty());
    if (n.steps.empty()) return n;
    EXPECT_TRUE(n.steps[0].seeded);
    EXPECT_EQ(o.probes.size()+1, n.steps.size());
    for (size_t k=0;k<std::min(o.probes.size(), n.steps.size()-1);++k)
    {
        const auto& p=o.probes[k]; const auto& s=n.steps[k+1];
        SCOPED_TRACE("probe "+std::to_string(k));
        EXPECT_EQ(p.reading.c1, s.rung[0]);
        EXPECT_EQ(p.reading.c2, s.reference[0]);
        EXPECT_EQ(p.reading.d, s.delivered);
        EXPECT_EQ(p.tailEstimate, s.tailEstimate);
        EXPECT_EQ(p.roundoff, s.atRoundoff);
        EXPECT_EQ(p.rate, s.rate);
        EXPECT_EQ(p.meets, !s.over);
        EXPECT_EQ(p.why, s.why);
    }
    return n;
}
} // namespace

//==================================================================================================================================
//  BECKE: the scenarios of BeckeClimbTests.C, then random ladders
//==================================================================================================================================

TEST(ClimbParity, TheBeckeLoopsOwnScenariosClimbTheSame)
{
    const qcMesh::BeckeLadderCalibration cal;
    auto model=[](double A, double f, double B, double g)
    {
        return qcMesh::BeckeRungDistance([=](const MeshParams& a, const MeshParams& b)
        {
            auto e=[&](const MeshParams& m)
            {
                int ia=0; for (int i=0;i<8;++i) if (kDeg[i]==m.angularDegree) ia=i;
                return A*std::pow(f, ia)+B*std::pow(g, RadIndex(m.nRadial));
            };
            return qcMesh::BeckeRungDifference(std::fabs(e(a)-e(b)));
        });
    };
    auto table=[](std::map<int,double> ang, double rad=1e-9)
    {
        return qcMesh::BeckeRungDistance([=](const MeshParams& a, const MeshParams& b)
        {
            auto e=[&](const MeshParams& m){return ang.at(m.angularDegree)+rad*std::pow(0.1, RadIndex(m.nRadial));};
            return qcMesh::BeckeRungDifference(std::fabs(e(a)-e(b)));
        });
    };
    ExpectSameAsBecke("both axes", Rung(40,29), 1e-5, cal, model(3e-4,0.4,2e-4,0.2), 0);
    ExpectSameAsBecke("angular look past", Rung(80,29), 1e-5, cal, model(1.5e-5,0.4,1e-12,0.1), 0);
    ExpectSameAsBecke("radial under-read", Rung(40,29), 1e-5, cal, model(1e-12,0.1,1.5e-5,0.4), 0);
    ExpectSameAsBecke("plateau then jump", Rung(100,47), 2e-5, cal,
                      table({{29,4e-4},{35,2e-4},{41,9e-5},{47,3.1e-5},{53,1.65e-5},{65,1.5e-6},{77,3e-7},{89,6e-8}}), 0);
    const double e41=2.0e-6;
    ExpectSameAsBecke("family switch chain", Rung(40,29), 2e-5, cal,
                      table({{29,e41+2.538e-6+1.847e-6},{35,e41+2.538e-6},{41,e41},{47,e41*0.3},{53,e41*0.09},{65,e41*0.027},{77,e41*0.0081},{89,e41*0.00243}}), 0);
    const auto open=table({{29,6e-6},{35,4.5e-6},{41,2e-6},{47,6e-7},{53,1.8e-7},{65,5e-8},{77,1.5e-8},{89,4e-9}});
    ExpectSameAsBecke("open chain, missing rule", Rung(40,29), 2e-5, cal, open, 0, RuleUpTo(41));
    ExpectSameAsBecke("open chain closes with every rule", Rung(40,29), 2e-5, cal, open, 0);
    const std::map<std::pair<int,int>,double> licoo2={{{53,65},1.84e-7},{{65,77},1.85e-7},{{77,89},2.28e-7}};
    const qcMesh::BeckeRungDistance li=[&](const MeshParams& a, const MeshParams& b)
    {
        if (a.angularDegree!=b.angularDegree) return qcMesh::BeckeRungDifference(licoo2.at({a.angularDegree,b.angularDegree}));
        return qcMesh::BeckeRungDifference(1.7e-7*std::pow(0.5, RadIndex(a.nRadial)-3));
    };
    ExpectSameAsBecke("LiCoO2 at the ladder's end", Rung(100,53), 4e-5, cal, li, 0);
    ExpectSameAsBecke("LiCoO2 over a tight target", Rung(100,53), 1e-7, cal, li, 0);
    const qcMesh::BeckeRungDistance noise=[](const MeshParams& a, const MeshParams& b)
    {
        if (a.angularDegree!=b.angularDegree) return qcMesh::BeckeRungDifference(1e-15*(a.angularDegree+b.angularDegree), 3e-13);
        return qcMesh::BeckeRungDifference(1e-10*std::pow(0.5, RadIndex(a.nRadial)), 3e-13);
    };
    ExpectSameAsBecke("spherical atom, roundoff", Rung(80,29), 1e-5, cal, noise, 0);
    ExpectSameAsBecke("unbuildable look past", Rung(40,47), 1e-5, cal, model(1e-6,0.4,2e-4,0.2), 0, RuleUpTo(53));
    ExpectSameAsBecke("unbuildable audit", Rung(40,53), 1e-5, cal, model(1e-6,0.4,2e-4,0.2), 0, RuleUpTo(53));
    ExpectSameAsBecke("one axis alone", Rung(40,53), 1e-5, cal, model(1e-9,0.5,2e-3,0.1), 0);
    ExpectSameAsBecke("angular at its top", Rung(40,89), 1e-5, cal, model(1e-9,0.5,2e-4,0.2), 0);
    ExpectSameAsBecke("never meets", Rung(40,29), 1e-9, cal, model(1e-3,0.99,1e-3,0.99), 0);
    ExpectSameAsBecke("confirming round disagrees", Rung(40,29), 1e-5, cal, model(3e-4,0.4,2e-4,0.2), 1);
    // A confirming round carries round 0's ratio (the MnO shape), and a carried look past (the NaF shape)
    const auto r0=ExpectSameAsBecke("MnO round 0", Rung(40,41), 1e-5, cal, model(0.02,0.07,1e-12,0.2), 0, RuleUpTo(53));
    ExpectSameAsBecke("MnO confirming, carried", r0.old.mesh, 1e-5, cal, model(0.021,0.07,1e-12,0.2), 1, RuleUpTo(53), r0.old.steps, r0.now.steps);
    const auto n0=ExpectSameAsBecke("NaF round 0", Rung(40,41), 1e-5, cal, model(1e-3,0.07,1e-12,0.2), 0);
    ExpectSameAsBecke("NaF confirming, carried look past", n0.old.mesh, 1e-5, cal, model(1e-3,0.07,1e-12,0.2), 1, {}, n0.old.steps, n0.now.steps);
}

//! Random ladders: an angular error that wanders (geometric stretches, plateaus, jumps up), a geometric radial error, a random roundoff,
//! target, start, cap and rule cut-off; then a confirming round at a moved D carrying round 0's steps.
TEST(ClimbParity, RandomBeckeLaddersClimbTheSame)
{
    const qcMesh::BeckeLadderCalibration cal;
    std::mt19937_64 rng(20261212);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    std::map<std::string,int> seen;   // the fuzz must reach every branch it claims to compare
    auto tally=[&](const ClimbResult& n)
    {
        ++seen["end "+std::to_string(int(n.end))];
        if (n.missingAt) ++seen["missing rule"];
        for (const auto& t : n.steps)
        {
            if (t.openAtEnd) ++seen["open at end"];
            if (t.carried) ++seen["carried"];
            if (!t.further.empty()) ++seen["further"];
            if (t.beyondAtRoundoff) ++seen["look past at roundoff"];
        }
    };
    for (int trial=0; trial<3000; ++trial)
    {
        std::map<int,double> ang;
        double e=std::pow(10.0, -2.0-4.0*u(rng));
        for (int L : kDeg) { ang[L]=e; const double pick=u(rng); e *= pick<0.15 ? 0.97+0.06*u(rng) : pick<0.25 ? 1.0+0.4*u(rng) : 0.05+0.7*u(rng); }
        const double B=std::pow(10.0, -3.0-6.0*u(rng)), g=0.05+0.6*u(rng);
        const double roundoff = u(rng)<0.3 ? std::pow(10.0, -14.0+5.0*u(rng)) : 0.0;
        const double target=std::pow(10.0, -9.0+6.0*u(rng));
        const MeshParams start=Rung(kRad[int(u(rng)*4)], kDeg[int(u(rng)*8)]);
        const qcMesh::BeckeAngularRuleQuery ruleOn = u(rng)<0.3 ? RuleUpTo(kDeg[3+int(u(rng)*5)]) : qcMesh::BeckeAngularRuleQuery{};
        auto distOf=[&](double scale)
        {
            return qcMesh::BeckeRungDistance([=](const MeshParams& a, const MeshParams& b)
            {
                auto err=[&](const MeshParams& m){return scale*ang.at(m.angularDegree)+B*std::pow(g, RadIndex(m.nRadial));};
                return qcMesh::BeckeRungDifference(std::fabs(err(a)-err(b)), roundoff);
            });
        };
        const int cap = u(rng)<0.25 ? 1 : 0;
        const auto r0=ExpectSameAsBecke("trial "+std::to_string(trial)+" round 0", start, target, cal, distOf(1.0), cap, ruleOn);
        const auto r1=ExpectSameAsBecke("trial "+std::to_string(trial)+" round 1", r0.old.mesh, target, cal, distOf(1.0+0.1*(u(rng)-0.5)), 1, ruleOn,
                                        r0.old.steps, r0.now.steps);
        tally(r0.now); tally(r1.now);
        if (::testing::Test::HasFailure()) break;   // one diverging trial is enough to read
    }
    for (const char* k : {"end 0", "end 1", "end 2", "missing rule", "open at end", "carried", "further", "look past at roundoff"})
        EXPECT_GT(seen[k], 0) << "the random Becke ladders never reached: " << k;
}

//==================================================================================================================================
//  THE BALL: the scenarios of RasterPilotBall.C's climbs, then random tails
//==================================================================================================================================

TEST(ClimbParity, TheBallLoopsScenariosClimbTheSame)
{
    // LiCoO2-like (b 3.45), the O2 box (b 1.63), a refusal at the first probe and after a rate, a wobbling (non-monotone) tail
    ExpectSameAsBall("LiCoO2", {.A=3.678e-1/(std::exp(-6.9)-std::exp(-13.8)), .b=3.45}, 2.0, 3.678e-1, 4e-5, 1e2);
    ExpectSameAsBall("O2 box", {.A=40.0, .b=1.63}, 2.0, 4.2e-1, 1e-5, 1e2);
    ExpectSameAsBall("refused at once", {.A=40.0, .b=1.63, .limit=5.0}, 2.0, 4.2e-1, 1e-5, 1e2);
    ExpectSameAsBall("refused after a rate", {.A=40.0, .b=1.63, .limit=11.0}, 2.0, 4.2e-1, 1e-8, 1e2);
    ExpectSameAsBall("wobbling", {.A=40.0, .b=1.63, .wobble=0.6}, 2.0, 4.2e-1, 1e-6, 1e2);
    ExpectSameAsBall("roundoff", {.A=1e-9, .b=9.0}, 2.0, 1e-3, 1e-12, 1e2);
}

TEST(ClimbParity, RandomBallTailsClimbTheSame)
{
    std::mt19937_64 rng(1205);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    std::map<std::string,int> seen;
    for (int trial=0; trial<3000; ++trial)
    {
        const BallWorld w{.A=std::pow(10.0, -2.0+4.0*u(rng)), .b=0.5+4.0*u(rng), .wobble = u(rng)<0.4 ? 0.9*u(rng) : 0.0,
                          .limit = u(rng)<0.3 ? 3.0+20.0*u(rng) : 1e9};
        const double c0=1.0+3.0*u(rng);
        const double target=std::pow(10.0, -10.0+7.0*u(rng));
        const double first=std::fabs(w.T(c0)-w.T(2.0*c0));
        const ClimbResult n=ExpectSameAsBall("trial "+std::to_string(trial), w, c0, std::max(first*(1.0+3.0*u(rng)), 26.0*target), target,
                                             std::pow(10.0, 4.0*u(rng)));
        ++seen["end "+std::to_string(int(n.end))];
        if (n.model) ++seen["model"];
        for (const auto& t : n.steps) if (t.atRoundoff && !t.seeded) ++seen["roundoff"];
        if (::testing::Test::HasFailure()) break;
    }
    for (const char* k : {"end 0", "end 2", "end 4", "model", "roundoff"}) EXPECT_GT(seen[k], 0) << "the random ball tails never reached: " << k;
}
