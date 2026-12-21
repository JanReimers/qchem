// File: Common/tests/FPTrap.C  The NaN TRAP is live in a QCHEM_FPTRAP tree (RelChecked): making a NaN aborts with a backtrace.
//
// The CANARY for qchem.FPTrap (user 2026-12-20, "Is there a way to have any and all nans to just throw?").  UTCommon's main arms the trap
// (InstallFPTrap); these cases check what it catches and what it leaves alone:
//  - 0/0 dies by SIGABRT, after the handler's `[FP trap]` lines (the kind, the frames, the end marker);
//  - quiet operations live: std::isnan, ==, !=, arithmetic on an existing NaN, and the infinities (FE_DIVBYZERO / FE_OVERFLOW stay masked).
//    A scalar `<` on a NaN is not asserted either way: clang's default codegen makes it the quiet ucomisd, but that is codegen, not a rule;
//  - FPTrapSuspended lets a 0/0 through for its scope, then re-arms with the INVALID flag cleared.
// A tree without the trap (Release) skips the trap cases: there a NaN is silent, which is the point.
#include <gtest/gtest.h>
#include <cmath>
#include <csignal>
#include <fenv.h>
#include <limits>
#include <stdexcept>
import qchem.FPTrap;

namespace
{
volatile double zero=0.0, one=1.0, big=1e308;   // volatile: runtime values the compiler cannot fold
volatile double quietNaN=std::numeric_limits<double>::quiet_NaN();

volatile double sink;                            // the 0/0 is STORED, or the optimizer drops an unused division (no side effect in its model)
double ZeroOverZero()          {sink=zero/zero; return sink;}
} // namespace

TEST(FPTrap, ASecondInstallThrows)
{
    // main armed (or, in a tree without the trap, registered) the process once; library code calling it again is a defect.
    EXPECT_THROW(qchem::InstallFPTrap("FPTrap.ASecondInstallThrows"), std::logic_error);
}

TEST(FPTrap, MakingANaNAbortsWithABacktrace)
{
    if (!qchem::FPTrapArmed()) GTEST_SKIP() << "the NaN trap is not armed in this tree (only QCHEM_FPTRAP / RelChecked arms it)";
    GTEST_FLAG_SET(death_test_style, "threadsafe");
    EXPECT_EXIT(ZeroOverZero(), testing::KilledBySignal(SIGABRT), "SIGFPE, FE_INVALID.*\\[FP trap\\] frame.*\\[FP trap\\] end");
}

TEST(FPTrap, QuietOperationsAndInfinitiesDoNotTrap)
{
    if (!qchem::FPTrapArmed()) GTEST_SKIP() << "the NaN trap is not armed in this tree (only QCHEM_FPTRAP / RelChecked arms it)";
    const double n=quietNaN;
    EXPECT_TRUE(std::isnan(n));
    EXPECT_FALSE(n==n);
    EXPECT_TRUE(n!=n);
    EXPECT_TRUE(std::isnan(n+one));     // arithmetic on an existing quiet NaN does not raise INVALID
    EXPECT_TRUE(std::isinf(one/zero));  // FE_DIVBYZERO stays masked
    EXPECT_TRUE(std::isinf(big*big));   // FE_OVERFLOW stays masked
    EXPECT_TRUE(qchem::FPTrapArmed());
}

TEST(FPTrap, SuspendedLetsANaNThroughThenRearms)
{
    if (!qchem::FPTrapArmed()) GTEST_SKIP() << "the NaN trap is not armed in this tree (only QCHEM_FPTRAP / RelChecked arms it)";
    {
        qchem::FPTrapSuspended s("the canary: a deliberate 0/0 inside the suspension");
        EXPECT_FALSE(qchem::FPTrapArmed());
        EXPECT_TRUE(std::isnan(ZeroOverZero()));
    }
    EXPECT_TRUE(qchem::FPTrapArmed());
    EXPECT_EQ(fetestexcept(FE_INVALID), 0) << "the suspension must clear the INVALID flag its callee raised";
    EXPECT_THROW(qchem::FPTrapSuspended(""), std::logic_error);
}
