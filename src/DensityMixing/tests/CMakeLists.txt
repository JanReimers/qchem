# Tests for qcDensityMixing (moved from UTChargeDensity with the mixers, 2026-12-22)

add_executable(UTDensityMixing ../../Common/tests/gtestmain.C
   KerkerMix.C
   JointPulay.C
   MixerParity.C          # D9: the pre-D9 mixers vs GSpaceMixer, bit for bit
)

target_compile_definitions(UTDensityMixing PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET UTDensityMixing PROPERTY CXX_STANDARD 23)

target_include_directories(UTDensityMixing PRIVATE
    ${QCHEM_GTEST_INCLUDE}
    ${QCHEM_JSON_INCLUDE}
)
target_include_directories(UTDensityMixing SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)

# qcLattice_BS supplies the plane-wave blocks the mixers are exercised on; lapack/blas resolve the linear-algebra symbols pulled in transitively.
target_link_libraries(UTDensityMixing PRIVATE qcDensityMixing qcLattice_BS lapack blas qcTesting gtest)

qchem_discover_tests(UTDensityMixing)
