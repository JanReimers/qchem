# Tests for qcMesh

add_executable(UTMesh ../../Common/tests/gtestmain.C
    MeshPrimitives.C
    XCPolicyTests.C
    BeckeClimbTests.C
    BeckePartitionTests.C
    FoldedMeshUT.C
    IntegratorUT.C
)

target_compile_definitions(UTMesh PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET UTMesh PROPERTY CXX_STANDARD 23)

target_include_directories(UTMesh PRIVATE
    ${QCHEM_GTEST_INCLUDE}
)
target_include_directories(UTMesh SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)

target_link_libraries(UTMesh PRIVATE qcMesh qcTesting gtest)

qchem_discover_tests(UTMesh)
