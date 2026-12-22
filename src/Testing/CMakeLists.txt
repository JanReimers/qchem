# qcTesting: support code for the test executables only (never linked into the library or an app).
# Today: the per-test scratch directory every test that writes a file uses (CleanCode D-TEST-TMP-LEAK, lane H 2026-12-22).
add_library(qcTesting)
target_sources(qcTesting PRIVATE Imp/Scratch.C)
target_sources(qcTesting PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES
    Scratch.C   # qchem.Testing.Scratch: ScratchDir (RAII, kept on failure) and SweepStaleScratch (the mains)
    )
set_property(TARGET qcTesting PROPERTY CXX_STANDARD 23)
target_include_directories(qcTesting PRIVATE ${QCHEM_GTEST_INCLUDE})
target_link_libraries(qcTesting PRIVATE gtest)
