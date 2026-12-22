# Tests for qcChargeDensity

add_executable(UTChargeDensity ../../Common/tests/gtestmain.C
   Version.C
   DensityMatrixDistance.C
   IonicCharges.C
   IonicSADSeed.C
   KerkerMix.C
   JointPulay.C
   MixerParity.C          # D9: the pre-D9 mixers vs GSpaceMixer, bit for bit
   AtomicDensity.C
   SinglesSampler.C
   BlockInstanceKeys.C
   DeltaProjectionHartree.C   # the δ-projection Hartree fitter at fixed D: V = dE/dD (both legs), Tr(DV)=2E (lane S 2026-11-25)
   DensityFitAxes.C           # V-FIT-AXES step 1: the Gaussian Coulomb fit constrained or not; robust = plain unconstrained, V = dE/dD
)

# The library-wide seed gate reads the seed files and NIST's atomic tables directly (src/Common/Data/nistL{D,S}A.json).
target_compile_definitions(UTChargeDensity PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS} ${ChargeDensityDataPath} ${CommonDataPath})
set_property(TARGET UTChargeDensity PROPERTY CXX_STANDARD 23)

target_include_directories(UTChargeDensity PRIVATE
    ${QCHEM_GTEST_INCLUDE}
    ${QCHEM_JSON_INCLUDE}
)
target_include_directories(UTChargeDensity SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)

# qcLattice_BS supplies the plane-wave block (SeedCD); qcChargeDensity the density types.
# lapack/blas resolve the linear-algebra symbols qcBasisSet/qcLASolver pull in transitively.
target_link_libraries(UTChargeDensity PRIVATE qcChargeDensity qcLattice_BS lapack blas qcTesting gtest)

qchem_discover_tests(UTChargeDensity)
