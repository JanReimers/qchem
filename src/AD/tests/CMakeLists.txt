# Tests for qcAD
add_executable(UTAD ../../Common/tests/gtestmain.C
    Enzyme.C   # qchem.AD.Enzyme: each template against a finite difference or by hand
    Jet.C   # qchem.AD.Jet: the chain rule by arithmetic
)
target_compile_definitions(UTAD PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET UTAD PROPERTY CXX_STANDARD 23)
target_include_directories(UTAD PRIVATE
    ${QCHEM_GTEST_INCLUDE}
)
target_include_directories(UTAD SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_link_libraries(UTAD PRIVATE qcAD qcCommon qcTesting gtest)   # qcCommon: the shared gtestmain.C imports qchem.FPTrap
qchem_enzyme_sources(UTAD Enzyme.C)
qchem_discover_tests(UTAD)
