# Tests for qcSCFAccelerator

add_executable(UTSCFAccelerator ../../Common/tests/gtestmain.C
    SCFAccelerator.C
    GDMDirection.C
    FDFloor.C
    GDMHistoryState.C   # the GDM history: a StateSink round trip (state format 2.1)
    HandOff.C
)

target_compile_definitions(UTSCFAccelerator PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET UTSCFAccelerator PROPERTY CXX_STANDARD 23)

target_include_directories(UTSCFAccelerator PRIVATE
    ${QCHEM_GTEST_INCLUDE}
)
target_include_directories(UTSCFAccelerator SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)

target_link_libraries(UTSCFAccelerator PRIVATE qcSCFAccelerator lapack qcTesting gtest)

qchem_discover_tests(UTSCFAccelerator)
