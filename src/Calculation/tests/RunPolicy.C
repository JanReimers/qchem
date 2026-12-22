// File: Calculation/tests/RunPolicy.C  The CP2K-deviation policy (doc/OpenWork.md N5).
//
// What is worth gating here is the RESOLUTION RULE, not the individual defaults: the defaults are
// recorded facts that will change as routes come and go, while the rule -- explicit knob beats the
// umbrella, and a run that is not actually at parity says so -- is the thing that makes the switch
// trustworthy.  A silently-overruled knob would turn CP2K_COMPAT into a trap, which is exactly the
// failure a one-switch design invites.
#include <gtest/gtest.h>
#include <string>
#include <thread>

import qchem.RunPolicy;

using namespace qchem;

// D-ENV step 6b: the policy is the typed \c RunPolicySpec (the deck's `policy` block); no environment variable sets it any more.  Since
// D-MUTABLE-STATICS-RUNPOLICY (2026-11-24) there is no process-wide policy either: each test resolves its spec into a local value, as a
// run's setup does.

// The DEFAULT run is NOT at parity, and it is able to say which routes make it so.  This is the whole
// point of the item: the low-rank rho route has been on by default since 07d13bf6 and no timing row
// since has said so, because nothing could.
TEST(RunPolicy, DefaultRunDeviatesAndNamesTheRoutes)
{
    const RunPolicy p{RunPolicySpec{}};
    EXPECT_FALSE(p.CP2KCompat());
    EXPECT_FALSE(p.AtParity()) << "the default build runs accelerations CP2K does not -- if this ever "
                                  "passes, either a route was retired or one stopped being declared";
    EXPECT_TRUE (p.DMLowRank());
    EXPECT_TRUE (p.StreamFold());
    EXPECT_TRUE (p.MixRhoM()) << "N3 promoted 2026-09-20: (rho,m) is the default; (up,dn) is CP2K's";
    EXPECT_FALSE(p.XCFromDM());
    EXPECT_TRUE (p.SymmetryImposition()) << "by default the caller's imposeSymmetry is obeyed";
    // The collocation box tolerance: flat eps (CP2K's rule) by default since 2026-12-18, eps/|c_ij| only when stated: the D-aware box
    // makes rho[D] non-linear in D, so the fitted Hartree's H was not dE/dD.  It selects a LatticeScreener object, not a branch.
    EXPECT_FALSE(p.DAwareScreen());
    // DFT+U on the Löwdin block's eigenvalues (Dudarev) by default; CP2K's form is its diagonal populations.
    EXPECT_TRUE (p.HubbardEigen());
    // The collocation task list: qchem's product-prefactor screen by default; CP2K's per-primitive radii under the umbrella.
    EXPECT_TRUE (p.PrefactorTaskList());
    EXPECT_EQ(p.Deviations().size(), 9u) << "a new accelerator is not finished until it is in this list";
    EXPECT_NE(p.Banner().find("DEVIATING"), std::string::npos);
}

// THE UMBRELLA: one switch turns every route off, and the policy then reports parity.
TEST(RunPolicy, CP2KCompatTurnsEveryRouteOff)
{
    RunPolicySpec spec; spec.cp2kCompat=true;
    const RunPolicy p(spec);
    EXPECT_TRUE (p.CP2KCompat());
    EXPECT_TRUE (p.AtParity());
    EXPECT_FALSE(p.DMLowRank());
    EXPECT_FALSE(p.StreamFold());
    // THE ONE THAT OVERRULES THE CALLER: CP2K does no symmetry work at all, and every banked recipe asks
    // for an imposition -- so the veto has to come from the switch, not from editing each recipe.
    EXPECT_FALSE(p.SymmetryImposition());
    // CP2K screens the collocation on geometry alone (task_list_methods.F: the radius takes no density
    // argument), so parity means the geometry-only screener.  This tree had been taking the deviation
    // SILENTLY until 2026-09-04, which is the reason it is on the table at all.
    EXPECT_FALSE(p.DAwareScreen());
    // CP2K's +U keeps only the diagonal of the Löwdin block (dft_plus_u.F) -- no eigen-decomposition.
    EXPECT_FALSE(p.HubbardEigen());
    // CP2K's collocation task list (task_list_methods.F: per-primitive radii, geometry-only cubes), lane S 2026-12-08.
    EXPECT_FALSE(p.PrefactorTaskList());
    for (const Deviation& dev : p.Deviations()) EXPECT_FALSE(dev.Deviates()) << dev.knob;
    EXPECT_NE(p.Banner().find("AT PARITY"), std::string::npos);
}

// THE OVERRIDE RULE, and the reason it matters: "parity everywhere except this one" is a legitimate
// experiment, so an explicitly-named knob outranks the umbrella -- and the run must still declare that
// it is NOT at parity, or the switch quietly lies about what was measured.
TEST(RunPolicy, AnExplicitKnobOutranksTheUmbrellaAndSaysSo)
{
    RunPolicySpec spec; spec.cp2kCompat=true; spec.streamFold=true;
    const RunPolicy p(spec);
    EXPECT_TRUE (p.CP2KCompat());
    EXPECT_TRUE (p.StreamFold())  << "an explicitly-stated knob must not be silently overruled";
    EXPECT_FALSE(p.DMLowRank())   << "...while the umbrella still governs the knobs nobody named";
    EXPECT_FALSE(p.AtParity())    << "asking for compat and then contradicting it is NOT parity";
    EXPECT_NE(p.Banner().find("(stated)"), std::string::npos);
}

// A route stated FALSE is stated.  Distinguishing "off" from "not mentioned" (an unset optional) is what makes the override rule
// expressible at all -- without it, cp2kCompat could not tell a deliberate off from a default off.
TEST(RunPolicy, StatedFalseCountsAsStated)
{
    RunPolicySpec spec; spec.streamFold=false;
    const RunPolicy p(spec);
    EXPECT_FALSE(p.StreamFold());
    bool found=false;
    for (const Deviation& d : p.Deviations())
        if (std::string(d.knob)=="policy.streamFold") {found=true; EXPECT_TRUE(d.stated); EXPECT_FALSE(d.Deviates());}
    EXPECT_TRUE(found);
    EXPECT_EQ(p.Spec(), spec) << "the policy remembers what was STATED (the record's `policy` block)";
}

// THE QE UMBRELLA (user ruling 2026-12-22, doc/Records/QECompatInventory.md): a route with a pw.x setting takes QE's value, a route with
// none (a CP2K-only exact-math acceleration) keeps the qchem default, and a stated route still wins.
TEST(RunPolicy, QECompatTakesQEsValueWhereQEHasOneAndTheQchemDefaultElsewhere)
{
    RunPolicySpec spec; spec.qeCompat=true;
    const RunPolicy p(spec), plain;
    EXPECT_TRUE (p.QECompat());
    EXPECT_FALSE(p.CP2KCompat());
    EXPECT_FALSE(p.BeckeXC())            << "pw.x integrates V_xc on its uniform FFT grid";
    EXPECT_TRUE (p.HubbardEigen())       << "QE's simplified Dudarev form is rotationally invariant";
    EXPECT_TRUE (p.SymmetryImposition()) << "pw.x uses symmetry: the caller's choice stands";
    for (const Deviation& d : p.Deviations())
    {
        EXPECT_FALSE(d.stated) << d.knob;
        const bool qchemDefault=[&]{ for (const Deviation& q : plain.Deviations()) if (std::string(q.knob)==d.knob) return q.value; return !d.value; }();
        if (d.qeValue) EXPECT_EQ(d.value, *d.qeValue) << d.knob << ": QE has a setting, so the umbrella takes it";
        else           EXPECT_EQ(d.value, qchemDefault) << d.knob << ": no pw.x setting, so the qchem default";
    }
    EXPECT_NE(p.Banner().find("policy.qeCompat=1"), std::string::npos);

    RunPolicySpec stated=spec; stated.beckeXC=true;
    EXPECT_TRUE(RunPolicy(stated).BeckeXC()) << "a stated route wins over qeCompat, as over cp2kCompat";
}

// Both umbrellas cannot hold: the deck refuses the pair by name, and a spec built in code that asks for both is a broken invariant.
TEST(RunPolicy, CP2KCompatAndQECompatTogetherThrow)
{
    RunPolicySpec spec; spec.cp2kCompat=true; spec.qeCompat=true;
    EXPECT_THROW(RunPolicy{spec}, std::invalid_argument);
}

// ---- D-THREADS: the ONE thread-count rule (qchem.Parallel) ----
#include "gtest/gtest.h"
import qchem.Parallel;
TEST(Parallel, ParseThreadCountIsTheOneRule)
{
    EXPECT_EQ(qchem::ParseThreadCount(nullptr, 1, 8), 1) << "unset => the default (serial)";
    EXPECT_EQ(qchem::ParseThreadCount("",      1, 8), 1) << "empty => the default";
    EXPECT_EQ(qchem::ParseThreadCount("6",     1, 8), 6);
    EXPECT_EQ(qchem::ParseThreadCount("1",     4, 8), 1) << "an explicit 1 means serial, whatever the default";
    EXPECT_EQ(qchem::ParseThreadCount("0",     1, 8), 8) << "0 means AUTO (= physical cores), in every region";
    EXPECT_EQ(qchem::ParseThreadCount("-3",    4, 8), 1);
    EXPECT_EQ(qchem::ParseThreadCount("abc",   4, 8), 1);
    EXPECT_EQ(qchem::ParseThreadCount("4x",    4, 8), 1) << "trailing garbage is not a number";
}
//! F3 (module review of qcCommon): a run's thread change lives inside the run's scope, so it cannot outlive the run.
TEST(Parallel, SetRunThreadsRefusesOutsideAScopeAndTheScopeRestores)
{
    const int before=qchem::WorkerThreads();
    EXPECT_THROW(qchem::SetRunThreads({before+1, 0}), std::logic_error) << "no ScopedWorkerThreads open: an unscoped change would leak";
    EXPECT_EQ(qchem::WorkerThreads(), before) << "a refused change changes nothing";
    {
        const qchem::ScopedWorkerThreads run(0, 0);   // 0/0: the process's own counts, as a deck run with no `threads` opens it
        EXPECT_EQ(qchem::WorkerThreads(), before);
        qchem::SetRunThreads({before+2, 0});
        EXPECT_EQ(qchem::WorkerThreads(), before+2) << "inside the run's scope the change applies";
    }
    EXPECT_EQ(qchem::WorkerThreads(), before) << "the run's scope put the count back when it closed";
    EXPECT_THROW(qchem::SetRunThreads({before+1, 0}), std::logic_error) << "the closed scope no longer counts as open";
}
TEST(Parallel, PhysicalCoresIsPositiveAndNoMoreThanTheHardwareThreads)
{
    EXPECT_GE(qchem::PhysicalCores(), 1);
    EXPECT_LE(unsigned(qchem::PhysicalCores()), std::thread::hardware_concurrency() ? std::thread::hardware_concurrency() : 1u);
}
TEST(Parallel, ThreadSummaryNamesTheKnobs)
{
    const std::string s=qchem::ThreadSummary();
    EXPECT_NE(s.find("OpenMP regions="), std::string::npos);
    EXPECT_NE(s.find("BLAS="),           std::string::npos);
}
