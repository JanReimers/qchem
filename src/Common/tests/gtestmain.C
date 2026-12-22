// gtestmain.C  Main entry point for the library unit-test exes (every UT exe except the three that run an SCF).
//
// Generic duties only: the NaN trap.  The exes that run an SCF (UTSCFIterator, UTCalculation, UTResponse) use
// src/SCFIterator/tests/gtestmainSCF.C, which also turns an SCF cap hit into a test failure; a library unit test runs no SCF, so its
// main does not know qchem.SCFCap exists (CleanCode D-COMMON-RUN-SPECIFIC, user 2026-12-21).

#include "gtest/gtest.h"
import qchem.FPTrap;   // the NaN trap: armed once, here, in a QCHEM_FPTRAP tree
import qchem.Testing.Scratch;   // the per-test scratch directories: the stale ones swept once, here (CleanCode D-TEST-TMP-LEAK)

// There is no process-wide integrals cache (doc/IntegralCacheOwnershipPlan.md S6): nothing to set up here.

int main(int argc, char **argv)
{
    testing::InitGoogleTest(&argc, argv);
    qchem::testsupport::SweepStaleScratch();   // what crashed or killed runs left under the scratch root (older than a day)
    // THE NaN TRAP (QCHEM_FPTRAP, the RelChecked tree; doc/Records/FPTrap.md): armed here, ONCE, before any test or OpenMP region, so
    // making a NaN anywhere aborts the test with a backtrace.  A no-op in any other tree.
    qchem::InstallFPTrap(argv[0]);
    return RUN_ALL_TESTS();
}
