# Tests for qcMeshFactory

add_executable(UTMeshFactory ../../Common/tests/gtestmain.C
    MolecularMeshTests.C
    SymmetrizeMeshUT.C
    BeckeMeshUT.C
    PointSetUT.C   # the point set chooses how a Fourier series is sampled on it (the rho-tilde sampler)
    SitePartitionUT.C   # the structure's site partition at any point: the uniform raster's site moments (2026-11-28)
    ImposedMeshUT.C     # a cell's mesh under the groups of its imposition, and of its snapped cell
)

target_compile_definitions(UTMeshFactory PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET UTMeshFactory PROPERTY CXX_STANDARD 23)

target_include_directories(UTMeshFactory PRIVATE
    ${QCHEM_JSON_INCLUDE}
    ${QCHEM_GTEST_INCLUDE}
)

target_link_libraries(UTMeshFactory PRIVATE qcMeshFactory qcTesting gtest)

qchem_discover_tests(UTMeshFactory)
