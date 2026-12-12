// File: Calculation/tests/RasterPilotBall.C  The density ball's climb rule (qchem.RasterPilotBall), replayed on the ball readings real
// pilots measured (Hartree, against twice the ball, at a converged D):
//   LiCoO2 PBE+U k222 (lane H, live run, target 4e-5): C 2 -> 3.678e-1, C 4 -> 3.716e-4;
//   the O2 box (lane B short sweep 2026-12-04): C 2 -> 4.207e-1, C 4 -> 1.691e-2 (the slowest drop seen, 25x);
//   Mn2 B2 AFM PBE: C 2 -> 1.071e-4, C 4 -> 2.137e-7.
#include <gtest/gtest.h>
#include <cmath>
import qchem.RasterPilotBall;

using qchem::BallClimb;
using qchem::BallReading;

namespace
{
constexpr double kHartree=1e2;   // the Hartree term's magnitude on these cells (roundoff scale)
}

// The model recovers the rate it was built from: two doubling shells of T(C) = A e^{-bC}.
TEST(BallClimb, TheTailModelRecoversAKnownRate)
{
    const double A=7.0, b=2.5;
    auto annulus=[&](double c1, double c2){return BallReading{c1, c2, A*(std::exp(-b*c1)-std::exp(-b*c2))};};
    const auto m=qchem::FitBallTail(annulus(2,4), annulus(4,8), kHartree);
    ASSERT_TRUE(m);
    EXPECT_NEAR(m->b, b, 1e-9*b);
    EXPECT_NEAR(m->A, A, 1e-8*A);
    // ... and from a non-doubling probe inside the last shell (B2's second reading)
    const auto m2=qchem::FitBallTail(annulus(4,8), annulus(5.75,8), kHartree);
    ASSERT_TRUE(m2);
    EXPECT_NEAR(m2->b, b, 1e-8*b);
}

// LiCoO2's measured rate is 3.45 per unit C, the O2 box's 1.63: the rate is the SYSTEM's, which is why B2 measures it on the run.
TEST(BallClimb, TheMeasuredRatesSpanASystemDependentRange)
{
    const auto li=qchem::FitBallTail({2,4,3.678e-1}, {4,8,3.716e-4}, kHartree);
    const auto o2=qchem::FitBallTail({2,4,4.207e-1}, {4,8,1.691e-2}, kHartree);
    ASSERT_TRUE(li); ASSERT_TRUE(o2);
    EXPECT_NEAR(li->b, 3.45, 0.01);
    EXPECT_NEAR(o2->b, 1.626, 0.005);
}

// B1's gate: LiCoO2's round-0 miss (9200x its target) climbs; Mn2's (5x) doubles and re-converges as before, so a run one doubling cures
// builds no extra reference.
TEST(BallClimb, OnlyAMissOneDoublingCannotCureClimbs)
{
    EXPECT_TRUE (BallClimb::Climbs(3.678e-1, 4e-5));
    EXPECT_TRUE (BallClimb::Climbs(4.207e-1, 2e-5));
    EXPECT_FALSE(BallClimb::Climbs(1.071e-4, 2e-5));
    EXPECT_FALSE(BallClimb::Climbs(BallClimb::kClimbOver*4e-5, 4e-5));
}

// The first probe has one reading, so no rate: it doubles (the reference above it is then built at 2x that).
TEST(BallClimb, WithOneReadingTheProbeDoubles)
{
    const auto p=BallClimb::Next({{2,4,3.678e-1}}, 2.0, 4e-5, kHartree);
    EXPECT_FALSE(p.model);
    EXPECT_DOUBLE_EQ(p.c, 4.0);
}

// LiCoO2 at round 0's D, after the doubling probe: the rate predicts the ball meets at C ~4.65; with the margin the probe is C 6 (a quarter
// step up from 5.81), not the 8 the pilot doubled to -- and never past one doubling of the measured need.
TEST(BallClimb, TwoReadingsProbeThePredictedBallNotTwiceIt)
{
    const auto p=BallClimb::Next({{2,4,3.678e-1},{4,8,3.716e-4}}, 4.0, 4e-5, kHartree);
    ASSERT_TRUE(p.model);
    EXPECT_NEAR(p.need, 4.65, 0.02);
    EXPECT_GT(p.c, 4.0);
    EXPECT_LT(p.c, 8.0);
    EXPECT_LE(p.c, 2.0*p.need+0.25);
    EXPECT_DOUBLE_EQ(p.c, 6.0);
    // ... and that ball's own tail, as the model reads it, meets the target
    EXPECT_LT(p.model->Tail(p.c), 4e-5);
}

// The O2 box decays slowly: the predicted need lies past twice the last ball over, so the probe stops at one doubling (the cap).
TEST(BallClimb, ASlowRateIsCappedAtOneDoubling)
{
    const auto p=BallClimb::Next({{2,4,4.207e-1},{4,8,1.691e-2}}, 4.0, 1e-7, kHartree);
    ASSERT_TRUE(p.model);
    EXPECT_GT(p.need, 8.0);
    EXPECT_DOUBLE_EQ(p.c, 8.0);
}

// A reading at roundoff steers nothing: Li bcc's C 8 vs 16 read exactly 0, r004's 1.4e-14 -- no rate is fitted through either.
TEST(BallClimb, AReadingAtRoundoffFitsNoRate)
{
    EXPECT_FALSE(qchem::FitBallTail({4,8,9.11e-4}, {8,16,1.4e-14}, kHartree));
    EXPECT_FALSE(qchem::FitBallTail({4,8,6.36e-4}, {8,16,0.0}, kHartree));
    const auto p=BallClimb::Next({{4,8,9.11e-4},{8,16,1.4e-14}}, 4.0, 4e-5, kHartree);
    EXPECT_FALSE(p.model);
}

// The tail estimate from one shell and a rate: the geometric tail over the doubling rungs, in the model's form.
TEST(BallClimb, TheTailEstimateCompletesTheAnnulus)
{
    const double A=3.0, b=1.0;
    const BallReading r{4, 8, A*(std::exp(-4*b)-std::exp(-8*b))};
    EXPECT_NEAR(qchem::BallTailEstimate(r, b), A*std::exp(-4*b), 1e-14);
    EXPECT_DOUBLE_EQ(qchem::BallTailEstimate(r, 0.0), r.d);
}

namespace
{
//! A fake reference builder over T(C) = A e^{-bC}: LiCoO2 U = 0's round-0 shell (C 2 -> 4: 4.056e-1, ~/Code/qchem6-runs/LiCoO2/
//! pbe_U0_k222_mainb6feda59.log line 738) and its C 4 -> 8 shell (9.681e-5, line 1377), rate 4.17.  It REFUSES (as the audit RSS policy
//! does when a reference does not fit) from the \a refuseFrom'th read on.
struct FakeBallReferences
{
    double A=0.0, b=4.17;
    int    refuseFrom=1000, reads=0;
    FakeBallReferences(int refuse) : refuseFrom(refuse) { A=4.056e-1/(std::exp(-2*b)-std::exp(-4*b)); }
    double T(double c) const {return A*std::exp(-b*c);}
    qchem::BallClimb::Reader Reader()
    {
        return [this](double c) -> std::optional<BallReading>
        {
            if (++reads>=refuseFrom) return std::nullopt;
            return BallReading{c, 2.0*c, T(c)-T(2.0*c)};
        };
    }
    BallReading First() const {return {2, 4, T(2)-T(4)};}
};
constexpr double kLiCoO2Target=4e-5;   // eps 1e-5 x 4 atoms
}

// The climb with every reference admitted: C 4 reads OVER (the U = 0 run's 9.7e-5 miss), the measured rate predicts C 5.5, which meets --
// one re-convergence where the live run spent two (C 4, then 8).
TEST(BallClimb, TheClimbSettlesWhereTheRatePredicts)
{
    FakeBallReferences fake(1000);
    const auto C=BallClimb::Climb(fake.First(), fake.First().d, fake.Reader(), kLiCoO2Target, kHartree);
    EXPECT_TRUE(C.settled);
    EXPECT_FALSE(C.refused);
    EXPECT_DOUBLE_EQ(C.next, 5.5);
    ASSERT_EQ(C.probes.size(), 2u);
    EXPECT_FALSE(C.probes[0].meets);
    EXPECT_TRUE (C.probes[1].meets);
}

// A REFUSAL on the second probe (controller ruling 2026-12-05): the run does not stay at C 4, which missed; it re-converges at the rate's
// proposal, UNCERTIFIED, with the predicted tail and the miss it replaced -- what the PilotBallClimb row reports.
TEST(BallClimb, ARefusedProbeFallsBackToTheRatesProposalUncertified)
{
    FakeBallReferences fake(2);
    const auto C=BallClimb::Climb(fake.First(), fake.First().d, fake.Reader(), kLiCoO2Target, kHartree);
    EXPECT_TRUE (C.refused);
    EXPECT_FALSE(C.settled);
    EXPECT_DOUBLE_EQ(C.next, 5.5);
    ASSERT_TRUE(C.model);
    EXPECT_NEAR(C.model->b, fake.b, 1e-6*fake.b);
    EXPECT_NEAR(C.predictedTail, fake.T(5.5), 1e-6*fake.T(5.5));
    EXPECT_LT(C.predictedTail, kLiCoO2Target);
    EXPECT_DOUBLE_EQ(C.lastOver, 4.0);
    EXPECT_NEAR(C.lastOverMiss, fake.T(4.0), 1e-6*fake.T(4.0));
    EXPECT_GT(C.lastOverMiss, kLiCoO2Target);
    EXPECT_EQ(C.probes.size(), 1u);
}

// Refused on the FIRST probe there is no rate yet: the fallback is the doubling (what the pilot did before the climb), still UNCERTIFIED.
TEST(BallClimb, ARefusedFirstProbeDoubles)
{
    FakeBallReferences fake(1);
    const auto C=BallClimb::Climb(fake.First(), fake.First().d, fake.Reader(), kLiCoO2Target, kHartree);
    EXPECT_TRUE(C.refused);
    EXPECT_FALSE(C.model);
    EXPECT_DOUBLE_EQ(C.next, 4.0);
    EXPECT_DOUBLE_EQ(C.lastOver, 2.0);
    EXPECT_TRUE(C.probes.empty());
}

// AN EMPTY CERTIFICATE IS NEVER A READING (controller ruling 2026-12-11, A): two balls reaching the SAME finest density cutoff (Li bcc's
// cutoffFactor 8 and 16 both reach 16 under the ladder's completion level) have no G shell between them.  LiCoO2 r007 read 8.5 vs 17 as
// exactly 0 and certified 8.5.  The climb now refuses such a pair, from the round or from a probe.
TEST(BallClimb, APairReachingOneGSetIsRefused)
{
    EXPECT_THROW(BallClimb::RequireDistinct({16.0, 16.0, 0.0}), std::logic_error);
    EXPECT_THROW(BallClimb::RequireDistinct({17.0, 17.0*(1.0+0.1*BallClimb::kCoincident), 0.0}), std::logic_error);
    EXPECT_THROW(BallClimb::RequireDistinct({32.0, 16.0, 1e-3}), std::logic_error) << "out of order";
    EXPECT_NO_THROW(BallClimb::RequireDistinct({16.0, 32.0, 3.6e-8}));
    EXPECT_THROW((void)BallClimb::Climb({16.0, 16.0, 0.0}, 0.0, [](double){return std::optional<BallReading>();}, 1e-5, kHartree), std::logic_error)
        << "the round's own pair";
    const BallClimb::Reader coincident=[](double c){return std::optional<BallReading>(BallReading{c, c, 0.0});};
    EXPECT_THROW((void)BallClimb::Climb({4.0, 8.0, 1e-1}, 1e-1, coincident, 1e-5, kHartree), std::logic_error) << "a probe's pair";
}
