// gtestmain.C Main entry point for all unit tests.

#include "gtest/gtest.h"
import qchem.FPTrap;   // the NaN trap: armed once, here, in a QCHEM_FPTRAP tree
import qchem.Testing.Scratch;   // the per-test scratch directories: the stale ones swept once, here (CleanCode D-TEST-TMP-LEAK)

// There is no process-wide integrals cache (doc/IntegralCacheOwnershipPlan.md S6): every cache has an owner, so nothing to set up here.

int main(int argc, char **argv)
{
     testing::InitGoogleTest(&argc, argv);
     qchem::testsupport::SweepStaleScratch();   // what crashed or killed runs left under the scratch root (older than a day)
    // THE NaN TRAP (QCHEM_FPTRAP, the RelChecked tree; doc/Records/FPTrap.md): armed here, ONCE, before any test or OpenMP region, so
    // making a NaN anywhere aborts the test with a backtrace.  A no-op in any other tree.
    qchem::InstallFPTrap(argv[0]);
     return RUN_ALL_TESTS();
}


