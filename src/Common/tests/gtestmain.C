// gtestmain.C Main entry point for all unit tests.

#include "gtest/gtest.h"
import qchem.SCFCap;     // an SCF that ends at its iteration cap FAILS the running test (user ruling 2026-10-29)
import qchem.FPTrap;   // the NaN trap: armed once, here, in a QCHEM_FPTRAP tree
#include <string>

// There is no process-wide integrals cache (doc/IntegralCacheOwnershipPlan.md S6): nothing to set up here.

int main(int argc, char **argv)
{
     testing::InitGoogleTest(&argc, argv);
    // THE NaN TRAP (QCHEM_FPTRAP, the RelChecked tree; doc/Records/FPTrap.md): armed here, ONCE, before any test or OpenMP region, so
    // making a NaN anywhere aborts the test with a backtrace.  A no-op in any other tree.
    qchem::InstallFPTrap(argv[0]);
    // EVERY SCF TEST FAILS IF AN SCF IN IT HITS NMaxIter UNCONVERGED (user 2026-10-29).  The SCF runs on the test's own
    // thread, so ADD_FAILURE lands in the running test.  A deliberately bounded loop says so with qchem::BoundedSCF.
    qchem::SetSCFCapHook([](const std::string& what){ ADD_FAILURE() << what; });
     return RUN_ALL_TESTS();
}


