# Tests for qcLASolver

add_executable(UTLASolver ../../Common/tests/gtestmain.C
    LASolver.C
    OverlapConditioning.C
    Krylov.C
    Davidson.C   # the matrix-free lowest-eigenpair solver (MinimumCheckPlan M1)
    NearNullSubspace.C   # the nnW column's weight: an orbital's share of its S-norm in the near-null directions (lane S 2026-12-19)
    Blocked.C   # Blocked_LASolver + BlockedEigen: per-block bits, both spins on one spatial solver, thread-count invariance (rulings Q1-Q4 2026-12-14)
)

target_compile_definitions(UTLASolver PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET UTLASolver PROPERTY CXX_STANDARD 23)

target_include_directories(UTLASolver PRIVATE
    ${QCHEM_GTEST_INCLUDE}
)

target_link_libraries(UTLASolver PRIVATE qcLASolver lapack qcTesting gtest)

qchem_discover_tests(UTLASolver)
