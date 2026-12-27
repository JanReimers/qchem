// File: Common/tests/SlotMap.C  The keyed cache's three promises (doc/IntegralCacheOwnershipPlan.md S1): a threaded fill is the
// serial one, a fill that asks another slot does not deadlock, and a density-dependent (Refresh) slot is never filled lazily.
#include "gtest/gtest.h"
#include <atomic>
#include <memory>
#include <stdexcept>
#include <string>
#include <thread>
#include <tuple>
#include <type_traits>
#include <vector>
import qchem.InstanceToken;
import qchem.SlotMap;

using namespace qchem;

namespace
{
using OnceMap   =SlotMap<int,std::vector<double>,SlotDiscipline::FillOnce>;
using RefreshMap=SlotMap<int,std::vector<double>,SlotDiscipline::Refresh>;
std::vector<double> Build(int k) {std::vector<double> v(100+k); for (size_t i=0;i<v.size();++i) v[i]=k*1000.0+i; return v;}
}

// A Refresh map has no lazy fill AT ALL: the type says so, so the misuse is a compile error, not a run-time check.
template <class M> concept HasLazyFill=requires(const M& m) {m.GetOrFill(0, []{return std::vector<double>{};});};
template <class M> concept HasRefresh =requires(const M& m) {m.BeginRefresh();};
static_assert( HasLazyFill<OnceMap>    && !HasRefresh<OnceMap>);
static_assert(!HasLazyFill<RefreshMap> &&  HasRefresh<RefreshMap>);

// What a map accepts is in its type (user 2026-12-27, "Yes, add them"): each misuse below compiled before.
template <class K> concept CanKeyAMap  =requires {typename SlotMap<K,int,SlotDiscipline::FillOnce>;};
template <class V> concept CanBeHeld   =requires {typename SlotMap<int,V,SlotDiscipline::FillOnce>;};
template <class M, class F> concept TakesBuild  =requires(const M& m, F f) {m.GetOrFill(0,f);};
template <class M, class F> concept TakesMeasure=requires(const M& m, F f) {m.Bytes(f);};
struct OrderedOnly {int i; friend bool operator<(const OrderedOnly& a, const OrderedOnly& b) {return a.i<b.i;}};   // as Irrep is
struct Unordered {int i;};
struct Declared;                                                                                                   // never defined here
static_assert( CanKeyAMap<OrderedOnly> && CanKeyAMap<std::string> && CanKeyAMap<std::tuple<int,size_t>>);
static_assert(!CanKeyAMap<Unordered>);
static_assert(!CanKeyAMap<const double*>);     // an address is reused after its object dies
static_assert(!CanKeyAMap<double>);            // NaN matches every key
static_assert( CanBeHeld<Declared> && !CanBeHeld<int&> && !CanBeHeld<const int>);
static_assert( TakesBuild<OnceMap,std::vector<double>(*)()> && !TakesBuild<OnceMap,int(*)()>);   // int -> vector<double>: n zeros, silently
static_assert( TakesMeasure<OnceMap,size_t(*)(const std::vector<double>&)> && !TakesMeasure<OnceMap,size_t(*)()>);
using MoveOnlyMap=SlotMap<int,std::unique_ptr<int>,SlotDiscipline::FillOnce>;
static_assert( std::is_copy_constructible_v<OnceMap>      &&  std::is_copy_assignable_v<OnceMap>);
static_assert(!std::is_copy_constructible_v<MoveOnlyMap>  && !std::is_copy_assignable_v<MoveOnlyMap>);
static_assert(!std::is_copy_constructible_v<InstanceSlotMap<std::unique_ptr<int>>>);

TEST(SlotMap, AThreadedFillIsTheSerialOneAndEachSlotIsBuiltOnce)
{
    constexpr int nKeys=16, nThreads=8, nRounds=50;
    OnceMap serial, threaded;
    for (int k=0;k<nKeys;++k) serial.GetOrFill(k, [k]{return Build(k);});

    std::atomic<int> builds{0};
    std::vector<std::thread> pool;
    for (int t=0;t<nThreads;++t)
        pool.emplace_back([&,t]
        {
            for (int r=0;r<nRounds;++r)
            {
                const int k=(t+r)%nKeys;   // every thread asks every key, many times, in a different order
                threaded.GetOrFill(k, [&,k]{builds++; return Build(k);});
            }
        });
    for (auto& th : pool) th.join();

    EXPECT_EQ(builds.load(), nKeys) << "each slot is built ONCE however many threads ask it";
    for (int k=0;k<nKeys;++k)
    {
        ASSERT_NE(threaded.Read(k), nullptr);
        EXPECT_EQ(*threaded.Read(k), *serial.Read(k)) << "key " << k;
    }
    EXPECT_EQ(threaded.Filled(), size_t(nKeys));
    EXPECT_EQ(threaded.Bytes([](const std::vector<double>& v){return v.size()*sizeof(double);}),
              serial  .Bytes([](const std::vector<double>& v){return v.size()*sizeof(double);}));
}

TEST(SlotMap, AFillThatAsksAnotherSlotDoesNotDeadlock)
{
    OnceMap m;
    // slot 2 is built from slot 1, which is built from slot 0: three nested fills of one map
    const auto& v2=m.GetOrFill(2, [&]
    {
        const auto& v1=m.GetOrFill(1, [&]{auto v=m.GetOrFill(0, []{return Build(0);}); v.push_back(1); return v;});
        auto v=v1; v.push_back(2); return v;
    });
    EXPECT_EQ(v2.size(), Build(0).size()+2);
    EXPECT_EQ(m.Filled(), 3u);
}

TEST(SlotMap, AFillThatThrowsLeavesTheSlotUnfilledAndTheNextAskRetries)
{
    OnceMap m;
    EXPECT_THROW(m.GetOrFill(7, []()->std::vector<double>{throw std::runtime_error("no");}), std::runtime_error);
    EXPECT_EQ(m.Read(7), nullptr);
    EXPECT_EQ(m.GetOrFill(7, []{return Build(7);}), Build(7));
}

TEST(SlotMap, ARefreshSlotIsFilledOnlyInsideItsRefreshAndTheReadIsPure)
{
    RefreshMap m;
    EXPECT_EQ(m.Read(1), nullptr) << "a read never builds";
    {
        auto r=m.BeginRefresh();
        EXPECT_THROW((void)m.BeginRefresh(), std::logic_error) << "one refresh at a time";
        int builds=0;
        r.Fill(1, [&]{builds++; return Build(1);});
        r.Fill(1, [&]{builds++; return Build(99);});   // a second key folded onto the same slot: built once
        EXPECT_EQ(builds, 1);
    }
    ASSERT_NE(m.Read(1), nullptr);
    EXPECT_EQ(*m.Read(1), Build(1));
    {
        auto r=m.BeginRefresh();                        // the next density: the old blocks are gone
        EXPECT_EQ(m.Read(1), nullptr);
        r.Fill(2, []{return Build(2);});
    }
    EXPECT_EQ(m.Read(1), nullptr);
    EXPECT_EQ(m.Filled(), 1u);
}

TEST(SlotMap, ACopyHoldsTheFilledValues)
{
    OnceMap m;
    m.GetOrFill(3, []{return Build(3);});
    const OnceMap c(m);
    ASSERT_NE(c.Read(3), nullptr);
    EXPECT_EQ(*c.Read(3), Build(3));
    int builds=0;
    c.GetOrFill(3, [&]{builds++; return Build(3);});
    EXPECT_EQ(builds, 0) << "the copy's slot is already filled";
}

TEST(SlotMap, AOnceSlotIsBuiltOnceAndReadsPurely)
{
    OnceSlot<std::vector<double>> s;
    EXPECT_EQ(s.Read(), nullptr) << "a read never builds";
    int builds=0;
    const auto& a=s.GetOrFill([&]{builds++; return Build(4);});
    const auto& b=s.GetOrFill([&]{builds++; return Build(5);});
    EXPECT_EQ(builds, 1);
    EXPECT_EQ(&a, &b) << "the same object every time (a reference a caller holds stays valid)";
    EXPECT_EQ(a, Build(4));
}

TEST(SlotMap, AssigningAMapReplacesWhatItHeld)
{
    OnceMap a, b;
    a.GetOrFill(1, []{return Build(1);});
    b.GetOrFill(1, []{return Build(5);});
    b.GetOrFill(2, []{return Build(2);});
    a=b;
    EXPECT_EQ(*a.Read(1), Build(5));
    EXPECT_EQ(*a.Read(2), Build(2));
    OnceMap c;
    c.GetOrFill(3, []{return Build(3);});
    a=c;
    EXPECT_EQ(a.Read(1), nullptr) << "a key the new map lacks is gone";
    EXPECT_EQ(a.Filled(), 1u);
    const OnceMap& self=a;
    a=self;
    ASSERT_NE(a.Read(3), nullptr) << "assigning a map to itself keeps it";
}

TEST(SlotMap, OnlyFilledSlotsCount)
{
    OnceMap m;
    EXPECT_THROW(m.GetOrFill(7, []()->std::vector<double>{throw std::runtime_error("no");}), std::runtime_error);
    EXPECT_EQ(m.Filled(), 0u) << "a fill that threw left no value";
    m.GetOrFill(1, []{return Build(1);});
    m.GetOrFill(2, []{return Build(2);});
    EXPECT_EQ(m.Bytes([](const std::vector<double>& v){return v.size();}), Build(1).size()+Build(2).size());
}

TEST(SlotMap, EraseIfDropsTheKeysNamedAndCountsThem)
{
    OnceMap m;
    for (int k=0;k<5;k++) m.GetOrFill(k, [k]{return Build(k);});
    EXPECT_EQ(m.EraseIf([](int k){return k%2==1;}), 2u);
    for (int k=0;k<5;k++) EXPECT_EQ(m.Read(k)!=nullptr, k%2==0) << "key " << k;
}

// One value for each partner object, dropped when the partner dies.
TEST(InstanceSlotMap, EachPartnerHasItsOwnValueUntilItDies)
{
    InstanceSlotMap<int> m;
    const InstanceToken a;
    auto b=std::make_unique<InstanceToken>();
    EXPECT_EQ(m.GetOrFill(a,  []{return 1;}), 1);
    EXPECT_EQ(m.GetOrFill(*b, []{return 2;}), 2);
    EXPECT_EQ(m.GetOrFill(a,  []{return 9;}), 1) << "filled once";
    EXPECT_EQ(m.EvictDead(), 0u) << "both partners live";
    EXPECT_EQ(m.Filled(), 2u);

    const InstanceSlotMap<int> copy(m);
    b.reset();
    EXPECT_EQ(m.EvictDead(), 1u);
    EXPECT_EQ(m.Filled(), 1u);
    EXPECT_EQ(m.GetOrFill(a, []{return 9;}), 1) << "the living partner's value stays";
    EXPECT_EQ(copy.Filled(), 2u);
    const InstanceToken c;
    copy.GetOrFill(c, []{return 3;});
    EXPECT_EQ(copy.Filled(), 2u) << "a fill drops the dead partner's value first, in a copy as well";
}
