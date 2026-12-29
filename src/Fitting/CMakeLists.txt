add_library(qcFitting) 
target_sources(qcFitting PRIVATE
    Imp/FunctionFitter.C  Imp/CoulombOperator.C  Imp/ExactHartree.C
    Internal/Imp/ConstrainedFF.C  Internal/Imp/FunctionFitterImp.C  Internal/Imp/IntegralConstrainedFF.C
    Internal/Imp/DeltaDensityFitter.C  Internal/Imp/DeltaProjectionDensityFitter.C)
target_sources(qcFitting PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES
    FunctionFitter.C
    CoulombOperator.C
    ExactHartree.C                        # the exact Hartree energy of a D, the measure of a Coulomb fit's error (lane H 2026-12-29)
    FitOperations.C
    Internal/FunctionFitterImp.C
    Internal/OrthoNormalFunctionFitter.C
    Internal/DeltaFunctionFitter.C
    Internal/DeltaDensityFitter.C
    Internal/DeltaProjectionDensityFitter.C
    Internal/GSpaceDensityFitter.C
    Types.C
)
set_property(TARGET qcFitting PROPERTY CXX_STANDARD 23)
target_include_directories(qcFitting SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_link_libraries(qcFitting PUBLIC qcBasisSet qcSymmetry qcStructure qcMesh qcMath qcCommon)
target_compile_definitions(qcFitting PUBLIC ${CXX_COMMON_COMPILE_DEFINITIONS})
add_subdirectory(examples)
