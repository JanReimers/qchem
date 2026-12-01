// File: Calculation/tests/XCRoutePolicy.C  Selector A's switch rule (qchem.XCRoutePolicy).
#include "gtest/gtest.h"
#include <string>

import qchem.XCRoutePolicy;

using qchem::policy::JudgeUniformXC;
using qchem::policy::UniformXCVerdict;

TEST(XCRoutePolicy, ATermMeetingEpsNeverSwitches)
{
    EXPECT_FALSE(JudgeUniformXC(false, true,  true,  1e-6, 2e-6).Switch()) << "met: no knob's verdict matters";
    EXPECT_FALSE(JudgeUniformXC(false, false, false, 1e-6, 2e-6).Switch());
}

TEST(XCRoutePolicy, OverWithAKnobLeftKeepsUniform)
{
    // round 0 on every measured case, and a wrong-arm or ball-only round: over, the demand still has a knob, the pilot goes on
    EXPECT_EQ(JudgeUniformXC(true, false, false, 7.5e-4, 2e-5).verdict, UniformXCVerdict::Keep);
}

TEST(XCRoutePolicy, AStalledDemandSwitchesAndSaysWhy)
{
    const auto j=JudgeUniformXC(true, true, false, 6.9e-6, 2e-6);
    ASSERT_EQ(j.verdict, UniformXCVerdict::Stalled);
    EXPECT_NE(j.why.find("6.900e-06"), std::string::npos) << j.why;
    EXPECT_NE(j.why.find("raising L0"), std::string::npos) << j.why;
}

TEST(XCRoutePolicy, ThePilotsEndOverEpsSwitches)
{
    // NaF 1e-5 on main 6002b2492: the raster XC fell every round (2.6e-5 at round 3) but ended over 2e-5 at the cap on uniform
    const auto j=JudgeUniformXC(true, false, true, 2.561e-5, 2e-5);
    ASSERT_EQ(j.verdict, UniformXCVerdict::EndsOver);
    EXPECT_NE(j.why.find("NOT SETTLED"), std::string::npos) << j.why;
}
