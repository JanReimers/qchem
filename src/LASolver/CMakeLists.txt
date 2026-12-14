add_library(qcLASolver)
target_sources(qcLASolver PRIVATE
    Internal/Imp/LASolverLapack.C
    Imp/Factory.C
    Imp/OverlapSpectrum.C
    )
target_sources(qcLASolver PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES
    LASolver.C
    OverlapSpectrum.C
    OverlapConditioning.C
    Krylov.C
    Internal/LASolverLapack.C
)
set_property(TARGET qcLASolver PROPERTY CXX_STANDARD 23)
target_include_directories(qcLASolver SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_compile_definitions(qcLASolver PUBLIC ${CXX_COMMON_COMPILE_DEFINITIONS})
target_link_libraries(qcLASolver PUBLIC qcMath qcCommon)

add_subdirectory(tests)
