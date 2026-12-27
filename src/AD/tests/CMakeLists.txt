# Tests for qcAD (the facade-level XC checks, which need a converged run, are in src/Calculation/tests/ForceFacade.C)
add_executable(UTAD ../../Common/tests/gtestmain.C
    BeckeAD.C
    Jet.C   # qchem.AD.Jet: the chain rule by arithmetic
    XCKernelAD.C
)
target_compile_definitions(UTAD PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET UTAD PROPERTY CXX_STANDARD 23)
target_include_directories(UTAD PRIVATE
    ${QCHEM_GTEST_INCLUDE}
)
target_include_directories(UTAD SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_link_libraries(UTAD PRIVATE qcAD qcMesh qcCommon qcTesting gtest)   # qcCommon: the shared gtestmain.C imports qchem.FPTrap
qchem_discover_tests(UTAD)
