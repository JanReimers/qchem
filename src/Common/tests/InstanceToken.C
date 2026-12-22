// File: Common/tests/InstanceToken.C  An object's instance identity (doc/IntegralCacheOwnershipPlan.md §3b): a serial never reused, a copy
// is a new instance, assignment keeps the object's own identity, and the weak handle expires with the object.  Module review of qcCommon
// (face coverage): the face had no unit test.
#include "gtest/gtest.h"
#include <cstdint>
#include <optional>
#include <set>
#include <thread>
#include <vector>
import qchem.InstanceToken;

using namespace qchem;

TEST(InstanceToken, EachInstanceHasItsOwnSerialAndLaterOnesAreLarger)
{
    const InstanceToken a, b;
    EXPECT_NE(a.Serial(), b.Serial());
    EXPECT_LT(a.Serial(), b.Serial()) << "a monotonic counter: a later instance has a larger serial";
}

TEST(InstanceToken, ACopyIsANewInstanceAndAssignmentKeepsTheOwnIdentity)
{
    const InstanceToken a;
    const InstanceToken copy(a);
    EXPECT_NE(copy.Serial(), a.Serial()) << "a copy mints its own serial";
    InstanceToken c;
    const uint64_t own=c.Serial();
    c=a;
    EXPECT_EQ(c.Serial(), own) << "assignment keeps the object's own identity";
}

TEST(InstanceToken, TheWeakHandleExpiresExactlyWhenTheObjectDies)
{
    std::weak_ptr<const uint64_t> handle;
    uint64_t serial=0;
    {
        std::optional<InstanceToken> t(std::in_place);
        handle=t->Alive();
        serial=t->Serial();
        EXPECT_FALSE(handle.expired());
        EXPECT_EQ(*handle.lock(), serial) << "the handle watches the serial it was taken beside";
        t.reset();
        EXPECT_TRUE(handle.expired()) << "the object is gone: a cache can tell its entries can never be hit again";
    }
    const InstanceToken later;
    EXPECT_GT(later.Serial(), serial) << "a dead instance's serial is never reused";
}

TEST(InstanceToken, SerialsMintedOnSeveralThreadsAreAllDistinct)
{
    constexpr int nThreads=4, perThread=2000;
    std::vector<std::vector<uint64_t>> serials(nThreads);
    std::vector<std::thread> threads;
    for (int t=0;t<nThreads;t++)
        threads.emplace_back([&serials,t]{ for (int i=0;i<perThread;i++) serials[t].push_back(InstanceToken().Serial()); });
    for (auto& th : threads) th.join();
    std::set<uint64_t> all;
    for (const auto& v : serials) all.insert(v.begin(), v.end());
    EXPECT_EQ(all.size(), size_t(nThreads*perThread)) << "the atomic counter hands every instance its own serial";
}
