# Tests for qcLASolver

add_executable(UTLASolver ../../Common/tests/gtestmain.C
    LASolver.C
    OverlapConditioning.C
    Krylov.C
    Blocked.C   # Blocked_LASolver + BlockedEigen: per-block bits, both spins on one spatial solver, thread-count invariance (rulings Q1-Q4 2026-12-14)
)

target_compile_definitions(UTLASolver PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET UTLASolver PROPERTY CXX_STANDARD 23)

target_include_directories(UTLASolver PRIVATE
    ${QCHEM_GTEST_INCLUDE}
)

target_link_libraries(UTLASolver PRIVATE qcLASolver lapack gtest)

qchem_discover_tests(UTLASolver)
