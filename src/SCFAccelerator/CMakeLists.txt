add_library(qcSCFAccelerator) 
target_sources(qcSCFAccelerator PRIVATE Imp/SCFAccelerator.C Internal/Imp/SCFAcceleratorDIIS.C  Internal/Imp/SCFAcceleratorNull.C Internal/Imp/GDMDirection.C Internal/Imp/SCFAcceleratorGDM.C Internal/Imp/SCFAcceleratorLadder.C Imp/Factory.C Imp/FDFloor.C Imp/HandOff.C Imp/GDMHistoryState.C)
target_sources(qcSCFAccelerator PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES
    SCFAccelerator.C
    HandOff.C                             # the SCF hand-off line (R1.3): the accelerators and the density mixers report through it
    FDFloor.C
    GDMHistoryState.C                     # the GDM history saves itself through the StateSink faces (state format 2.1)
    Factory.C
    Internal/SCFAcceleratorDIIS.C
    Internal/SCFAcceleratorNull.C
    Internal/GDMDirection.C
    Internal/SCFAcceleratorGDM.C
    Internal/SCFAcceleratorLadder.C
)

target_include_directories(qcSCFAccelerator PRIVATE 
    ${QCHEM_JSON_INCLUDE}
    )
 
set_property(TARGET qcSCFAccelerator PROPERTY CXX_STANDARD 23)
target_include_directories(qcSCFAccelerator SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_compile_definitions(qcSCFAccelerator PUBLIC ${CXX_COMMON_COMPILE_DEFINITIONS})
target_link_libraries(qcSCFAccelerator PUBLIC qcState qcLASolver qcSymmetry qcStructure qcMath qcCommon) 
add_subdirectory(tests)
