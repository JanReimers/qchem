

# THE GPW HARNESS (doc/TestSuitePlan.md phase 2): the recipe vocabulary + instruments the GPW integration
# tests and CLIapps/gpwprobe share.  Its own library so both compile one copy; no gtest in it.
add_library(qcGPW_Harness)
target_sources(qcGPW_Harness PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES GPW/Harness.C)
target_compile_definitions(qcGPW_Harness PUBLIC ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET qcGPW_Harness PROPERTY CXX_STANDARD 23)
target_include_directories(qcGPW_Harness PRIVATE
    ${QCHEM_JSON_INCLUDE}
    ${QCHEM_LIBXC_BUILD}
)
target_include_directories(qcGPW_Harness SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_link_libraries(qcGPW_Harness PUBLIC qcUmbrella qchem qcMath qcCommon)

# THE PLANE-WAVE SCF HARNESS (qchem.Tests.PW_Harness): the prototype loop + the framework driver PW runs on
# until the facade grows a basis-family axis.  Over qcPW_TestFields (src/BasisSet/Lattice/tests).
add_library(qcPW_Harness)
target_sources(qcPW_Harness PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES PW/Harness.C)
target_compile_definitions(qcPW_Harness PUBLIC ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET qcPW_Harness PROPERTY CXX_STANDARD 23)
target_include_directories(qcPW_Harness PRIVATE
    ${QCHEM_JSON_INCLUDE}
    ${QCHEM_LIBXC_BUILD}
)
target_include_directories(qcPW_Harness SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_link_libraries(qcPW_Harness PUBLIC qcPW_TestFields qcUmbrella qchem qcMath qcCommon)

add_executable(ITMain gtestmain.C
    # THE PW SCF GRID (its unit-level tests left for src/ in phase 5)
    PW/Model.C PW/Si.C PW/NaF.C PW/CsI.C PW/Boxes.C
    A_HF_U.C A_HF_P.C A_HF_dfPin.C A_DHF.C A_DFT.C A_DFT_U.C A_PP.C L_PP.C M_HF_U.C M_DFT.C M_GGA.C M_Sym.C
    # THE GPW SCF GRID (doc/TestSuitePlan.md §4): directory per basis family, file per material, ONE exe.
    GPW/Si.C GPW/Al.C GPW/Na.C GPW/NaF.C GPW/LiF.C GPW/Li.C GPW/MnO.C GPW/MnO2.C GPW/NiO.C GPW/TiO2.C GPW/AlN.C GPW/Boxes.C GPW/H2OBox.C
    M_Calculation.C
    M_Response.C
    M_Umbrella.C
    RunControlFrontEnd.C   # the run-control front end ITMain installs: the control-file grammar, the file channel, the sticky stop (user 2026-11-25)
    )
# The QchemTester/TestAtom/TestDiracAtom/TestMolecule scaffold is RETIRED: every molecular test drives
# qchem::Calculation and every atom/Dirac/PP test (and scfrun) drives qchem::AtomCalculation.  The shared
# RelativeError / RelativeHF/DFT/DHFError oracle helpers live in qchem.PeriodicTable (R2.20) -- the
# per-target TestUtils module file set is gone.

#-Wno-unknown-pragmas
# -Wno-cpp  Suppress warning messages emitted by #warning directives.

target_compile_definitions(ITMain PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
target_compile_definitions(ITMain PRIVATE ${BasisDataPath})
# ITMain's own modules: THE CONVERGENCE PANEL's deck runner (doc/SCFRobustnessPlan.md §4; it needs BASISSET_DATA_PATH), FixedD (the
# short tier's fixed-D probe, tier escapes), and the molecule / atom harnesses (qchem.Tests.MoleculeHarness / AtomHarness: every helper
# of the flat M_* / A_* test files, so a test can move between files; they use gtest, so they live in ITMain, not a harness library).
target_sources(ITMain PRIVATE FILE_SET panel_modules TYPE CXX_MODULES FILES GPW/Panel.C GPW/FixedD.C Molecule/Harness.C Atom/Harness.C)
set_property(TARGET ITMain PROPERTY CXX_STANDARD 23)

target_include_directories(ITMain PRIVATE
    ${PROJECT_SOURCE_DIR}/src   # forward.H: the unit-test friends (GPW/MnO.C's band gate reads the run's own basis at the converged D)
    ${QCHEM_BSPLINE_INCLUDE}
    ${QCHEM_JSON_INCLUDE}
    ${QCHEM_TABULATE_INCLUDE}
    ${QCHEM_GTEST_INCLUDE}
    ${QCHEM_LIBXC_BUILD}
)
target_include_directories(ITMain SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_link_libraries(ITMain PRIVATE qcFrontEnd qcGPW_Harness qcPW_Harness qcUmbrella qchem qcMath qcCommon xc blas gtest)



# add_executable(DiracHydrogen DiracHydrogen.C)
# target_include_directories(DiracHydrogen SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
# target_link_libraries(DiracHydrogen PUBLIC qchem lapack blas)
# set_property(TARGET DiracHydrogen PROPERTY CXX_STANDARD 23)

# setup testing
include(GoogleTest)
# qchem_discover_tests (root CMakeLists.txt): text-listing discovery + FAIL on "no tests were run" -- the
# 2026-09-20 Γ lesson.
qchem_discover_tests(ITMain)
