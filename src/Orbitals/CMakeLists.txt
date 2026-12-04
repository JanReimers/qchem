add_library(qcOrbitals) 
target_sources(qcOrbitals PRIVATE Internal/Imp/Orbital.C  Internal/Imp/TOrbital.C  Internal/Imp/TOrbitals.C Imp/Factory.C Imp/EnergyLevel.C Imp/Orbitals.C)
target_sources(qcOrbitals PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES 
    Orbitals.C 
    Factory.C
    EnergyLevel.C
    Types.C
    Internal/TOrbital.C  
    Internal/TOrbitals.C
)
set_property(TARGET qcOrbitals PROPERTY CXX_STANDARD 23)
target_include_directories(qcOrbitals SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
# qcElConfig: TOrbitals implements the OrbitalView DIP face the OccupationPolicy consumes (V1.11 inc 3).
target_link_libraries(qcOrbitals PUBLIC qcChargeDensity qcBasisSet qcSymmetry qcStructure qcMath qcCommon qcElConfig)
target_compile_definitions(qcOrbitals PUBLIC ${CXX_COMMON_COMPILE_DEFINITIONS})
