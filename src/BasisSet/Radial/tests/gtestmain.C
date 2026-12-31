// gtestmain.C Main entry point for all unit tests.

#include "gtest/gtest.h"
import qchem.Testing.Scratch;   // the per-test scratch directories: the stale ones swept once, here (CleanCode D-TEST-TMP-LEAK)

// There is no process-wide integrals cache (doc/IntegralCacheOwnershipPlan.md S6): every cache has an owner, so nothing to set up here.

int main(int argc, char **argv)
{
     testing::InitGoogleTest(&argc, argv);
     qchem::testsupport::SweepStaleScratch();   // what crashed or killed runs left under the scratch root (older than a day)
     return RUN_ALL_TESTS();
}


