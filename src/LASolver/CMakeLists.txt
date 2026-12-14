add_library(qcLASolver)
target_sources(qcLASolver PRIVATE
    Internal/Imp/LASolverLapack.C
    Imp/Factory.C
    Imp/OverlapSpectrum.C
    Imp/Blocked.C
    )
target_sources(qcLASolver PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES
    LASolver.C
    OverlapSpectrum.C
    OverlapConditioning.C
    BlockedSpectrum.C         # each block's overlap spectrum, keyed by spatial symmetry (moved from qcBasisSet: user ruling Q3 2026-12-14)
    Blocked.C                 # Blocked_LASolver + BlockedEigen: one solver per spatial block (user rulings Q1-Q4 2026-12-14)
    Krylov.C
    Internal/LASolverLapack.C
)
set_property(TARGET qcLASolver PROPERTY CXX_STANDARD 23)
target_include_directories(qcLASolver SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_compile_definitions(qcLASolver PUBLIC ${CXX_COMMON_COMPILE_DEFINITIONS})
target_link_libraries(qcLASolver PUBLIC qcMath qcCommon qcSymmetry)   # qcSymmetry: SpatialIrrep, Irrep, BlockedMatrix (no cycle: it links only qcMath, qcCommon)

add_subdirectory(tests)
