# Tests for qcAutoDiff
add_executable(UTAutoDiff ../../Common/tests/gtestmain.C
    Enzyme.C   # qchem.AutoDiff.Enzyme: each template against a finite difference or by hand
    Jet.C   # qchem.AutoDiff.Jet: the chain rule by arithmetic
)
target_compile_definitions(UTAutoDiff PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET UTAutoDiff PROPERTY CXX_STANDARD 23)
target_include_directories(UTAutoDiff PRIVATE
    ${QCHEM_GTEST_INCLUDE}
)
target_include_directories(UTAutoDiff SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_link_libraries(UTAutoDiff PRIVATE qcAutoDiff qcCommon qcTesting gtest)   # qcCommon: the shared gtestmain.C imports qchem.FPTrap
qchem_enzyme_sources(UTAutoDiff Enzyme.C)
qchem_discover_tests(UTAutoDiff)
