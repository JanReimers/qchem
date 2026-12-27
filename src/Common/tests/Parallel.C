// File: Common/tests/Parallel.C  qchem.Parallel: how many threads each loop gets, and what an outer loop promises.
#include "gtest/gtest.h"
#include <atomic>
#include <memory>
#include <stdexcept>
#include <vector>
import qchem.Parallel;

using namespace qchem;

TEST(Parallel, AThreadCountIsReadOrRefused)
{
    constexpr int dflt=3, all=12;
    for (const char* unset : {static_cast<const char*>(nullptr), ""}) EXPECT_EQ(ParseThreadCount(unset,dflt,all), dflt) << "not set: the default";
    EXPECT_EQ(ParseThreadCount("5",dflt,all), 5);
    EXPECT_EQ(ParseThreadCount("0",dflt,all), all) << "0: every core";
    for (const char* bad : {"-2","four","4x"}) EXPECT_EQ(ParseThreadCount(bad,dflt,all), 1) << bad;
}

TEST(Parallel, AScopeSetsTheCountsAndRestoresWhatItFound)
{
    const ThreadCounts before=CurrentThreads();
    {
        const ScopedWorkerThreads outer(4,2);
        EXPECT_EQ(CurrentThreads(), (ThreadCounts{4,2}));
        EXPECT_EQ(BlasThreads(), 2);
        {
            const ScopedWorkerThreads inner(3,1);
            EXPECT_EQ(CurrentThreads(), (ThreadCounts{3,1}));
        }
        EXPECT_EQ(CurrentThreads(), (ThreadCounts{4,2})) << "the outer scope's counts, not the process's";
        EXPECT_EQ(BlasThreads(), 2);
        {
            const ScopedWorkerThreads same(0,0);
            EXPECT_EQ(CurrentThreads(), (ThreadCounts{4,2})) << "0 leaves a count alone";
        }
    }
    EXPECT_EQ(CurrentThreads(), before);
}

TEST(Parallel, ARunSetsItsCountsOnlyInsideAScope)
{
    const ThreadCounts before=CurrentThreads();
    EXPECT_THROW(SetRunThreads({2,2}), std::logic_error);
    {
        const ScopedWorkerThreads run(before);
        SetRunThreads({5,2});
        EXPECT_EQ(CurrentThreads(), (ThreadCounts{5,2}));
        SetRunThreads({0,0});
        EXPECT_EQ(CurrentThreads(), (ThreadCounts{5,2})) << "0 leaves a count alone";
    }
    EXPECT_EQ(CurrentThreads(), before);
    EXPECT_THROW(SetRunThreads({2,2}), std::logic_error) << "the scope has closed";
}

TEST(Parallel, AnOuterLoopRunsEveryItemOnce)
{
    for (int threads : {1,4})
    {
        const ScopedWorkerThreads scope(threads);
        for (size_t n : {size_t(0),size_t(1),size_t(3),size_t(4),size_t(100)})
        {
            std::vector<std::atomic<int>> runs(n);
            OuterFor(n, [&](size_t i){runs[i]++;});
            for (size_t i=0; i<n; i++) EXPECT_EQ(runs[i].load(), 1) << "item " << i << " of " << n << " at " << threads << " threads";
        }
    }
}

// Either the outer loop or the loops inside it get the threads, never both.
TEST(Parallel, LoopsInsideAConcurrentOuterLoopAreSerial)
{
    const ScopedWorkerThreads scope(4);
    EXPECT_EQ(InnerThreads(), 4);
    std::atomic<int> threaded{0}, outside{0}, innerItems{0};
    OuterFor(8, [&](size_t)
    {
        if (InnerThreads()!=1)   threaded++;
        if (!InParallelRegion()) outside++;
        OuterFor(8, [&](size_t){if (InnerThreads()!=1) threaded++; innerItems++;});
        if (InnerThreads()!=1)   threaded++;                       // the inner loop's end does not end the outer one
    });
    EXPECT_EQ(threaded.load(), 0);
    EXPECT_EQ(outside.load(), 0);
    EXPECT_EQ(innerItems.load(), 64);
    EXPECT_EQ(InnerThreads(), 4) << "after the loop the threads are free again";
    EXPECT_FALSE(InParallelRegion());
}

// An outer loop with fewer items than threads is left serial, so that the loops inside it can use them all.
TEST(Parallel, ANarrowOuterLoopLeavesTheThreadsToTheLoopsInside)
{
    const ScopedWorkerThreads scope(4);
    int inner=0;
    OuterFor(3, [&](size_t){inner+=InnerThreads();});
    EXPECT_EQ(inner, 3*4);
}

TEST(Parallel, AnExceptionLeavesAnOuterLoop)
{
    for (int threads : {1,4})
    {
        const ScopedWorkerThreads scope(threads);
        EXPECT_THROW(OuterFor(16, [](size_t i){if (i==5) throw std::runtime_error("item 5");}), std::runtime_error) << threads << " threads";
        EXPECT_EQ(InnerThreads(), threads) << "and the loop is closed";
    }
}
