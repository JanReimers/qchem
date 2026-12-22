// gtestmainSCF.C  Main entry point for the unit-test exes that RUN AN SCF: UTSCFIterator, UTCalculation, UTResponse.
//
// It adds one duty to the plain unit-test main (src/Common/tests/gtestmain.C): an SCF that hits NMaxIter unconverged fails the
// running test (qchem.SCFCap).  Only these three exes link qchem, which holds the SCF that reports a cap hit, so only they can meet
// one; the library unit tests below them use the plain main and never see qchem.SCFCap (CleanCode D-COMMON-RUN-SPECIFIC, user
// 2026-12-21: a unit test that reaches for SCF duties "is essentially trying to do a integration test of some sort").  ITMain has
// its own main (IntegrationTests/gtestmain.C), with run control besides.

#include "gtest/gtest.h"
import qchem.SCFCap;   // an SCF that ends at its iteration cap FAILS the running test (user ruling 2026-10-29)
import qchem.FPTrap;   // the NaN trap: armed once, here, in a QCHEM_FPTRAP tree
import qchem.Testing.Scratch;   // the per-test scratch directories: the stale ones swept once, here (CleanCode D-TEST-TMP-LEAK)
#include <string>

int main(int argc, char **argv)
{
    testing::InitGoogleTest(&argc, argv);
    qchem::testsupport::SweepStaleScratch();   // what crashed or killed runs left under the scratch root (older than a day)
    // THE NaN TRAP (QCHEM_FPTRAP, the RelChecked tree; doc/Records/FPTrap.md): armed here, ONCE, before any test or OpenMP region, so
    // making a NaN anywhere aborts the test with a backtrace.  A no-op in any other tree.
    qchem::InstallFPTrap(argv[0]);
    // EVERY SCF TEST FAILS IF AN SCF IN IT HITS NMaxIter UNCONVERGED (user 2026-10-29).  The SCF runs on the test's own
    // thread, so ADD_FAILURE lands in the running test.  A deliberately bounded loop says so with qchem::BoundedSCF.
    qchem::SetSCFCapHook([](const std::string& what){ ADD_FAILURE() << what; });
    return RUN_ALL_TESTS();
}
