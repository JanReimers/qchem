add_library(qcWaveFunction) 
target_sources(qcWaveFunction PRIVATE Imp/Factory.C Imp/EigenRows.C   Internal/Imp/CompositeWF.C  Internal/Imp/IrrepWF.C )
target_sources(qcWaveFunction PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES
    WaveFunction.C
    SCFWaveFunction.C
    Factory.C
    EigenRows.C
    Types.C
    Internal/CompositeWF.C  
    Internal/IrrepWF.C   
)
target_include_directories(qcWaveFunction PRIVATE 
    ${QCHEM_TABULATE_INCLUDE}
    )
target_include_directories(qcWaveFunction SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
set_property(TARGET qcWaveFunction PROPERTY CXX_STANDARD 23)
target_link_libraries(qcWaveFunction PUBLIC qcSCFAccelerator qcOrbitals qcHamiltonian qcChargeDensity qcFitting qcBasisSet qcSymmetry qcStructure qcMath qcCommon)
target_compile_definitions(qcWaveFunction PUBLIC ${CXX_COMMON_COMPILE_DEFINITIONS})

add_subdirectory(tests)
