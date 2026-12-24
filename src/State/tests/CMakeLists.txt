# Tests for qcState: the HDF5 carrier, and the StateSink faces through both drivers.
add_executable(UTState ../../Common/tests/gtestmain.C
    HDF5.C        # the saved-SCF-state carrier (CK-1), moved from UTCommon with the module
    StateSink.C   # the faces: a round trip through each driver, the on-disk layout, the refusals
)
target_compile_definitions(UTState PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET UTState PROPERTY CXX_STANDARD 23)
target_include_directories(UTState PRIVATE ${QCHEM_GTEST_INCLUDE})
target_include_directories(UTState SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_link_libraries(UTState PRIVATE qcState qcTesting gtest)
qchem_discover_tests(UTState)
