# Tests for the SCFIterator.  These drive a real (small) SCF through AtomCalculation -- the iterator
# cannot be constructed without a basis/Hamiltonian/accelerator -- but what they ASSERT is the iterator's
# own behaviour (the trace column set), so they belong here rather than in IntegrationTests.
# Linking `qchem` is not a layering inversion: SCFIterator and Calculation are both part of that ONE
# aggregate library, so this exe pulls in no library that sits above the code under test.

add_executable(UTSCFIterator gtestmainSCF.C   # the SCF-aware main: a cap hit fails the test
    SCFCap.C   # qchem.SCFCap: the convergence panel's IterationBudget / AuditSCF (moved up from qcCommon, D-COMMON-RUN-SPECIFIC)
    SCFTrace.C
    TaylorEnergy.C
    SigmaToZero.C
)

target_compile_definitions(UTSCFIterator PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET UTSCFIterator PROPERTY CXX_STANDARD 23)

target_include_directories(UTSCFIterator PRIVATE
    ${QCHEM_GTEST_INCLUDE}
)
target_include_directories(UTSCFIterator SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)

target_link_libraries(UTSCFIterator PRIVATE qchem lapack qcTesting gtest)

qchem_discover_tests(UTSCFIterator)

# THE CONSOLE UNDER THE POSIX LOCALE (lane G 2026-12-01): the golden traces again, with LC_ALL=C.  Unstated, tabulate measured a cell's
# width in the environment's locale, and under C the eigenvalue tables' Greek / arrow headers sized one way and printed another: the
# padding underflowed and the run printed spaces without end (6 GB).  The tables now measure width from the code points alone (cmake/tabulate-override, no locale read);
# this entry keeps a user's (or a container's) locale from changing the console's bytes.  The TIMEOUT turns a runaway into a failure.
add_test(NAME SCFTrace.GoldenTracesUnderThePOSIXLocale
         COMMAND UTSCFIterator --gtest_filter=SCFTrace.*ConsoleIsTheGoldenTrace)
set_tests_properties(SCFTrace.GoldenTracesUnderThePOSIXLocale PROPERTIES ENVIRONMENT "LC_ALL=C;LANG=C" TIMEOUT 300)
