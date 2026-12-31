// File: Common/tests/FPTrap.C  The NaN TRAP is live: making a NaN aborts with a backtrace, on every thread.
//
// The CANARY for qchem.FPTrap, in EVERY tree and with no skips (user 2026-12-30: "All we need to do verify that the trap is always and
// everywhere active").  That every PROGRAM is armed is scripts/audit-fptrap's job (ctest FPTrapAudit); these cases check what it catches:
//  - 0/0 dies by SIGABRT after the handler's `[FP trap]` lines, on the main thread, an OpenMP worker and an OpenBLAS worker;
//  - quiet operations live: std::isnan, ==, !=, arithmetic on an existing NaN, and the infinities (FE_DIVBYZERO / FE_OVERFLOW stay masked).
//    A scalar `<` on a NaN is not asserted either way: clang's default codegen makes it the quiet ucomisd, but that is codegen, not a rule;
//  - the message names the run in progress and the last saved state;
//  - FPTrapRecording (a Python session's run) records the first NaN, from any OpenMP worker too, and the process goes on;
//  - FPTrapSuspended lets a 0/0 through for its scope, then re-arms with the INVALID flag cleared.
#include <gtest/gtest.h>
#include <algorithm>
#include <cblas.h>    // openblas_set_num_threads, an OpenBLAS extension
#include <cmath>
#include <csignal>
#include <cstdlib>
#include <fenv.h>
#include <limits>
#include <omp.h>
#include <stdexcept>
#include <string>
#include <vector>
import qchem.FPTrap;
import qchem.Reporting;

namespace
{
volatile double zero=0.0, one=1.0, big=1e308;   // volatile: runtime values the compiler cannot fold
volatile double quietNaN=std::numeric_limits<double>::quiet_NaN();

volatile double sink;                            // the 0/0 is STORED, or the optimizer drops an unused division (no side effect in its model)
double ZeroOverZero()          {sink=zero/zero; return sink;}

volatile long longSink;
long   ToInteger(double x)     {longSink=static_cast<long>(x); return longSink;}

// The bodies the death tests run in their own process.  Exit 86: the NaN was made and nothing happened; 87: there was no worker to make it.
[[noreturn]] void MakeANaNOnAnOpenMPWorker()
{
    int team=0;
    #pragma omp parallel num_threads(2)
    {
        #pragma omp single
        team=omp_get_num_threads();
        if (omp_get_thread_num()==1) ZeroOverZero();
    }
    std::_Exit(team==2 ? 86 : 87);
}

[[noreturn]] void MakeANaNOnAnOpenBLASWorker()
{
    // inf*0 in every element, with the trap suspended on THIS thread: only a worker of OpenBLAS's own pool can die of it.
    const int n=512;
    std::vector<double> A(n*n, 1.0), B(n*n, 1.0), C(n*n);
    const auto multiply=[&]{cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, A.data(), n, B.data(), n, 0.0, C.data(), n);};
    openblas_set_num_threads(4);
    multiply();                                                          // the pool is up, made while the trap was armed
    std::fill(A.begin(), A.end(), std::numeric_limits<double>::infinity());
    std::fill(B.begin(), B.end(), 0.0);
    const qchem::FPTrapSuspended onlyHere("the workers' trap is this check's subject, so the calling thread stands aside");
    multiply();
    std::_Exit(86);
}

[[noreturn]] void MakeANaNInARun()
{
    qchem::report::Begin("canary-outer");
    {
        const qchem::report::Run nested("canary-nested");
        qchem::NoteStateForCrash("/somewhere/canary.h5");
    }
    ZeroOverZero();
    std::_Exit(86);
}
} // namespace

TEST(FPTrap, MakingANaNAbortsWithABacktrace)
{
    ASSERT_TRUE(qchem::FPTrapArmed());
    GTEST_FLAG_SET(death_test_style, "threadsafe");
    EXPECT_EXIT(ZeroOverZero(), testing::KilledBySignal(SIGABRT), "SIGFPE, FE_INVALID: an operation made a NaN.*\\[FP trap\\] frame.*\\[FP trap\\] end");
}

TEST(FPTrap, AnOutOfRangeIntegerConversionTrapsAndIsNotCalledANaN)
{
    // The same hardware exception, and as much a defect; but no NaN is involved, so the message must not send anyone looking for one.
    GTEST_FLAG_SET(death_test_style, "threadsafe");
    EXPECT_EXIT(ToInteger(big),      testing::KilledBySignal(SIGABRT), "converted to an integer \\(no NaN was made\\)");
    EXPECT_EXIT(ToInteger(one/zero), testing::KilledBySignal(SIGABRT), "converted to an integer \\(no NaN was made\\)");
}

TEST(FPTrap, AnOpenMPWorkerTraps)
{
    GTEST_FLAG_SET(death_test_style, "threadsafe");
    EXPECT_EXIT(MakeANaNOnAnOpenMPWorker(), testing::KilledBySignal(SIGABRT), "SIGFPE, FE_INVALID");
}

TEST(FPTrap, AnOpenBLASWorkerTraps)
{
    GTEST_FLAG_SET(death_test_style, "threadsafe");
    EXPECT_EXIT(MakeANaNOnAnOpenBLASWorker(), testing::KilledBySignal(SIGABRT), "SIGFPE, FE_INVALID");
}

TEST(FPTrap, TheMessageNamesTheRunAndTheLastSavedState)
{
    GTEST_FLAG_SET(death_test_style, "threadsafe");
    EXPECT_EXIT(MakeANaNInARun(), testing::KilledBySignal(SIGABRT), "in run canary-outer.*last state this process saved: /somewhere/canary.h5  \\(saved in run canary-nested");
    EXPECT_EXIT(ZeroOverZero(), testing::KilledBySignal(SIGABRT), "this process saved no state");
}

TEST(FPTrap, QuietOperationsAndInfinitiesDoNotTrap)
{
    ASSERT_TRUE(qchem::FPTrapArmed());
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
    ASSERT_TRUE(qchem::FPTrapArmed());
    {
        qchem::FPTrapSuspended s("the canary: a deliberate 0/0 inside the suspension");
        EXPECT_FALSE(qchem::FPTrapArmed());
        EXPECT_TRUE(std::isnan(ZeroOverZero()));
    }
    EXPECT_TRUE(qchem::FPTrapArmed());
    EXPECT_EQ(fetestexcept(FE_INVALID), 0) << "the suspension must clear the INVALID flag its callee raised";
    EXPECT_THROW(qchem::FPTrapSuspended(""), std::logic_error);
}

TEST(FPTrap, ARecordingKeepsTheFirstTrapAndGoesOn)
{
    ASSERT_TRUE(qchem::FPTrapArmed());
    EXPECT_FALSE(qchem::FPTrapRecorded());
    {
        const qchem::report::Run run("canary-recorded");
        qchem::FPTrapRecording recording;
        EXPECT_FALSE(recording.Hit());
        EXPECT_THROW(qchem::FPTrapRecording(), std::logic_error) << "one recording at a time";
        EXPECT_FALSE(qchem::FPTrapRecorded()) << "the refused one must leave the open one in place";
        EXPECT_TRUE(std::isnan(ZeroOverZero()));                 // the thread goes on, with the NaN
        EXPECT_TRUE(qchem::FPTrapRecorded());
        ToInteger(big);                                          // a later one does not replace the first
        const auto hit=recording.Hit();
        ASSERT_TRUE(hit);
        EXPECT_NE(hit->what.find("made a NaN"), std::string::npos) << hit->what;
        EXPECT_TRUE(hit->run.starts_with("canary-recorded@")) << hit->run;
        for (const char* part : {"[FP trap] SIGFPE, FE_INVALID", "[FP trap] site ", "[FP trap] frame ", "[FP trap] end"})
            EXPECT_NE(hit->log.find(part), std::string::npos) << part << " is missing in\n" << hit->log;
    }
    EXPECT_FALSE(qchem::FPTrapRecorded());
    EXPECT_TRUE(qchem::FPTrapArmed()) << "the program's own trap is back";
    GTEST_FLAG_SET(death_test_style, "threadsafe");
    EXPECT_EXIT(ZeroOverZero(), testing::KilledBySignal(SIGABRT), "SIGFPE, FE_INVALID");
}

TEST(FPTrap, ARecordingCoversTheOpenMPWorkers)
{
    qchem::FPTrapRecording recording;
    int team=0;
    #pragma omp parallel num_threads(2)
    {
        #pragma omp single
        team=omp_get_num_threads();
        if (omp_get_thread_num()==1) ZeroOverZero();
    }
    ASSERT_EQ(team, 2);
    ASSERT_TRUE(recording.Hit());
    EXPECT_NE(recording.Hit()->what.find("made a NaN"), std::string::npos);
}
