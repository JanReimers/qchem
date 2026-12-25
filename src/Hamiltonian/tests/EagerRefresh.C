// File: Hamiltonian/tests/EagerRefresh.C  The eager refresh phase, pinned as a contract.
//
// A term's density-dependent state is built at the refresh, never by the block that asks first (user ruling 2026-11-07, V1.41 option C).
// THIS FILE TESTS THE PLUMBING, which is the part that can silently rot: that the Hamiltonian folds the call over every DYNAMIC term
// exactly once, that a STATIC term is never asked (it has no density-dependent state), that every term answers (both hooks are pure),
// and that a term which was not refreshed REFUSES a block instead of building one.
//
// ⚠ WHY A SPY AND NOT A REAL RUN.  The production terms warm real caches whose freshness is only
// observable through a full GPW SCF; asserting "the second call was a cache hit" there needs an
// integration test and a timing argument.  The fold itself is pure plumbing over the term lists, and
// plumbing is exactly what a unit test can pin exactly -- CALL COUNTS, not timings.  (User rule: the dev
// loop is unit, integration is acceptance only.)
#include "gtest/gtest.h"
#include <memory>
#include <iostream>

import qchem.Hamiltonian;
import qchem.Hamiltonian.Internal.Hamiltonian;   // tHamiltonianImp -- the term-list fold under test
import qchem.Hamiltonian.Internal.Term;          // tDynamic_HT_Imp -- the block cache under test
import qchem.Hamiltonian.Types;
import qchem.ChargeDensity;
import qchem.Energy;
import qchem.Types;

using namespace qchem;
using namespace qchem::Hamiltonian;

namespace {

//! A dynamic term that records how often the phase asked it to warm.  Everything else is the cheapest
//! legal answer -- this test is about the fold, not about physics.
class SpyDynamic : public virtual rDynamic_HT
{
public:
    mutable int refreshes=0;
    mutable int matrices=0;
    mutable int slotPreps=0;
    virtual ReadOnly<rsmat_t> GetMatrix(const robs_t*, const Spin&, DensityID) const override
    { ++matrices; return ReadOnly<rsmat_t>(rsmat_t(itsM)); }
    virtual void RefreshForDensity(const ρ*) const override {++refreshes;}
    virtual void BuildBlocks(const rbs_t*, const ρ*) const override {++slotPreps;}
    virtual void GetEnergy(EnergyBreakdown&, const rDM_CD*) const override {}
    virtual std::ostream& Write(std::ostream& os) const override {return os;}
    virtual TermRoles     Role() const override {return TermRole::External;}   // a spy plays no physical role
    virtual std::string_view Name() const override {return "SpyDynamic";}   //!< my canonical name (CLAUDE.md term naming)
private:
    rsmat_t itsM;
};

//! A dynamic term over the production block cache (\c tDynamic_HT_Imp), counting the blocks it builds.
class CachedDynamic : private tDynamic_HT_Imp<double>, public virtual rDynamic_HT
{
public:
    mutable int builds=0;
    virtual void RefreshForDensity(const ρ*) const override {}
    virtual void GetEnergy(EnergyBreakdown&, const rDM_CD*) const override {}
    virtual std::ostream& Write(std::ostream& os) const override {return os;}
    virtual TermRoles     Role() const override {return TermRole::External;}
    virtual std::string_view Name() const override {return "CachedDynamic";}
private:
    virtual rsmat_t MakeMatrix(const robs_t*, const Spin&, DensityID) const override {++builds; return rsmat_t();}
};

//! A dynamic term whose honest answer to BOTH phases is "nothing to do".
//!
//! ⛔ IT USED TO BE "a term that does NOT override the hook", and that class no longer exists: both hooks
//! are PURE since 2026-09-10 (user).  The defaulted no-op was hiding three terms that DID need the phase --
//! two refitting lazily inside the block loop, one a forwarding term whose children the fold never reached.
//! ⇒ A term with genuinely nothing to do now says so explicitly, which is the only way the ones that DO
//! have something to do stay visible.
class SilentDynamic : public virtual rDynamic_HT
{
public:
    virtual ReadOnly<rsmat_t> GetMatrix(const robs_t*, const Spin&, DensityID) const override
    { return ReadOnly<rsmat_t>(rsmat_t(itsM)); }
    virtual void RefreshForDensity(const ρ*) const override {}   // no memo: nothing to warm
    virtual void BuildBlocks(const rbs_t*, const ρ*) const override {}                 // no cache: no slots
    virtual void GetEnergy(EnergyBreakdown&, const rDM_CD*) const override {}
    virtual std::ostream& Write(std::ostream& os) const override {return os;}
    virtual TermRoles     Role() const override {return TermRole::External;}   // a spy plays no physical role
    virtual std::string_view Name() const override {return "SilentDynamic";}   //!< my canonical name (CLAUDE.md term naming)
private:
    rsmat_t itsM;
};

//! A static term.  It has no density and therefore nothing to warm; the phase must never reach it.
class SpyStatic : public virtual rStatic_HT
{
public:
    mutable int touched=0;
    mutable int slotPreps=0;
    virtual ReadOnly<rsmat_t> GetMatrix(const robs_t*, const Spin&) const override {++touched; return ReadOnly<rsmat_t>(rsmat_t(itsM));}
    virtual void BuildBlocks(const rbs_t*, const ρ*) const override {++slotPreps;}
    virtual void GetEnergy(EnergyBreakdown&, const rDM_CD*) const override {}
    virtual std::ostream& Write(std::ostream& os) const override {return os;}
    virtual TermRoles     Role() const override {return TermRole::External;}   // a spy plays no physical role
    virtual std::string_view Name() const override {return "SpyStatic";}   //!< my canonical name (CLAUDE.md term naming)
private:
    rsmat_t itsM;
};

} // anon

//---------------------------------------------------------------------------------------------------
TEST(EagerRefresh, TheHamiltonianFoldsTheRefreshOverEveryDynamicTermExactlyOnce)
{
    tHamiltonianImp<double> H(SpinGroup::UnPolarized);
    auto* a=new SpyDynamic;  auto* b=new SpyDynamic;  auto* st=new SpyStatic;
    H.Add(a); H.Add(b); H.Add(new SilentDynamic); H.Add(st);

    // A null density is the "nothing to refresh" case and must be a quiet no-op, not a crash: the SCF
    // reaches this phase on paths where the density is not yet built.
    H.RefreshForDensity(nullptr, nullptr);
    EXPECT_EQ(a->refreshes, 0);
    EXPECT_EQ(b->refreshes, 0);

    const ρ* cd=reinterpret_cast<const ρ*>(0x1);   // never dereferenced: the
    H.RefreshForDensity(nullptr, cd);                                                 // spies ignore it
    EXPECT_EQ(a->refreshes, 1) << "the phase must reach every dynamic term";
    EXPECT_EQ(b->refreshes, 1) << "the phase must reach every dynamic term";
    EXPECT_EQ(st->touched,  0) << "a STATIC term is density-independent -- the phase must not touch it";

    // Once per call, not once per block: the whole point is that N blocks cost ONE warm.
    H.RefreshForDensity(nullptr, cd);
    EXPECT_EQ(a->refreshes, 2);
    EXPECT_EQ(a->matrices,  0) << "the refresh phase must not assemble any matrix";
}

//---------------------------------------------------------------------------------------------------
// A term whose answer to both hooks is "nothing to do" (it must write that answer: the hooks are pure) is addable and callable.
TEST(EagerRefresh, ATermThatDoesNotOverrideTheHookIsUndisturbed)
{
    tHamiltonianImp<double> H(SpinGroup::UnPolarized);
    H.Add(new SilentDynamic);
    EXPECT_NO_THROW(H.RefreshForDensity(nullptr, reinterpret_cast<const ρ*>(0x1)));
}

//---------------------------------------------------------------------------------------------------
// THE CONTRACT OF A BLOCK QUERY (V1.41 option C): a pure read.  A term that was not refreshed throws; it does not build the block.
// (This was AssemblyWithoutAPriorRefreshIsLegal until 2026-12-25: it stated the opposite, the lazy fill's contract, and asked only a spy
// that answers anything, so it stayed green after the production terms began to throw.)
TEST(EagerRefresh, ATermThatWasNotRefreshedRefusesABlock)
{
    const CachedDynamic t;
    const robs_t* bs=reinterpret_cast<const robs_t*>(0x1);   // never dereferenced: the density check comes first
    EXPECT_THROW((void)static_cast<const rDynamic_HT&>(t).GetMatrix(bs, Spin::Up, DensityID(static_cast<const ρ*>(nullptr))), std::logic_error);
    EXPECT_EQ(t.builds, 0) << "the block query must not build the block";
}

//---------------------------------------------------------------------------------------
//  THE SECOND FOLD: the refresh also has every term build its blocks (BuildBlocks).
//
//  Same reasoning as the file header: this is PLUMBING, so pin CALL COUNTS.  What is observable, and is what
//  rots, is whether the fold reaches every term with the block list.
TEST(EagerRefresh, ThePhasePreparesSlotsOnEveryTermIncludingStatics)
{
    tHamiltonianImp<double> H(SpinGroup::UnPolarized);
    auto* d1=new SpyDynamic; auto* d2=new SpyDynamic; auto* st=new SpyStatic;
    H.Add(d1); H.Add(d2); H.Add(new SilentDynamic); H.Add(st);

    // ⚠ THE SLOT DUTY IS NOT GATED ON A DENSITY, and the density duty is: slots depend on the BLOCK LIST,
    // rho does not exist yet on the paths that reach here with a null density.
    H.RefreshForDensity(nullptr, nullptr);
    EXPECT_EQ(d1->slotPreps, 1);
    EXPECT_EQ(d2->slotPreps, 1);
    EXPECT_EQ(st->slotPreps, 1) << "a STATIC term has slots too -- its cache is never cleared, so it is "
                                   "iteration ONE that would otherwise insert from inside the block loop";
    EXPECT_EQ(d1->refreshes, 0) << "no density => nothing to warm";
    EXPECT_EQ(st->touched,   0) << "and a static term is still never asked to refresh FOR A DENSITY";

    const ρ* cd=reinterpret_cast<const ρ*>(0x1);   // never dereferenced
    H.RefreshForDensity(nullptr, cd);
    EXPECT_EQ(d1->slotPreps, 2) << "the slot duty runs EVERY iteration: last iteration's blocks are stale";
    EXPECT_EQ(d1->refreshes, 1);

    // A term that overrides neither hook must be undisturbed by both -- the SilentDynamic above would have
    // thrown or crashed if the fold assumed an override.
    SUCCEED();
}
