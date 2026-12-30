# Tests for qcLattice_BS (true plane-wave / APW / LAPW UNIT tests -- no SCF stack).
#
# This app links ONLY qcLattice_BS and its down-DAG closure (qcBasisSet, qcStructure, qcSymmetry,
# qcLASolver, qcMesh, qcCommon).  It is deliberately NOT allowed to link anything higher in the DAG
# (Hamiltonian / ChargeDensity / Orbitals / WaveFunction / SCFIterator) -- so the linker structurally
# guarantees these stay true unit tests.  The self-consistent (SCF) integration tests that DO need the
# upper stack live in IntegrationTests/{GPW,PW}/ instead; the two GPW XC finite-difference probes that need
# the XC functional objects live in src/Hamiltonian/tests/GPW_XC_FD.C for the same reason.

# THE PLANE-WAVE TEST FIXTURES (qchem.Tests.PW_Fields): direct-grid oracles + PWFixture, Hamiltonian-free.  A
# library so the PW term tests (UTHamiltonian) and the PW SCF grid (IntegrationTests/PW) share one copy.
add_library(qcPW_TestFields)
target_sources(qcPW_TestFields PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES
    PW_Fields.C
    GPW_TestBlock.C   # a bare GPW block WITH the ladder its fits come from (GridOwnershipDesign S4c step 3: a block holds none)
)
target_compile_definitions(qcPW_TestFields PUBLIC ${CXX_COMMON_COMPILE_DEFINITIONS})
set_property(TARGET qcPW_TestFields PROPERTY CXX_STANDARD 23)
target_include_directories(qcPW_TestFields PRIVATE  ${QCHEM_JSON_INCLUDE})
target_include_directories(qcPW_TestFields SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_link_libraries(qcPW_TestFields PUBLIC qcLattice_BS qcPseudopotential qcFitting)

add_executable(UTLattice_BS ../../Radial/tests/gtestmain.C
    PlaneWaveUT.C
    BandStructureUT.C
    APW_UT.C
    LAPW_UT.C
    GTH_UT.C
    GMapUT.C
    ScreenedIntegratorUT.C
    RealComplexUT.C
    GPW_UT.C            # the GPW basis/evaluator unit tests (moved from IntegrationTests 2026-09-15, TE phase 5)
    GPW_ForceUT.C       # the GPW Hartree force at fixed D through the tensors' pullback (GeometryOptimizationPlan §13.2)
    SaveBlockUT.C       # BasisSet::SaveBlock on Bloch blocks: weight and k (StateSinkDesign step 4)
    VetStageTrimUT.C    # the pin-22 vet-stage basis trim (2026-09-27)
    RasterLadderUT.C    # the ONE raster ladder vs the blocks' own, level for level (V-BS-RASTER step 1)
    GPWImpositionUT.C   # a handed-in CrystalImposition: used as is, a mismatch refused (V-BS-SYMMETRY S1)
    TRIMRepresentationUT.C   # a real TRIM block off Γ: the complex block's answer or a refusal naming k (V-BS-SYMMETRY S3)
    ShubnikovPairUT.C   # the Shubnikov pair projection on the Γ block (2026-10-29)
    PlaneWave_FieldsUT.C  # the PW basis / FFT / Poisson unit tests (idem)
    SharedPhiUT.C       # the shared δ-fit Φ: one image record per lattice basis, phased per block (lane S 2026-11-19)
    BlockedPairProjectionUT.C  # a set's <ab|f> tables: refusals, folded = per block, the adjoint identity (V-DFT-BASISSET stage B)
    ImageTailUT.C       # the image-tail screen: its bound, a bound basis meets tau at every k (lane S 2026-12-14)
    HandGradientUT.C    # the hand-gradient audit: every lattice family's Gradient(r) vs the FD of its values (2026-11-09)
)

target_compile_definitions(UTLattice_BS PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})  # GTH data path now baked into qcPseudopotential
set_property(TARGET UTLattice_BS PROPERTY CXX_STANDARD 23)

target_include_directories(UTLattice_BS PRIVATE
    ${QCHEM_JSON_INCLUDE}
    ${QCHEM_GTEST_INCLUDE}
)
target_include_directories(UTLattice_BS SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)

target_link_libraries(UTLattice_BS PRIVATE qcPW_TestFields qcLattice_BS qcPseudopotential qcFitting lapack qcTesting gtest)   # the tests use the GTH models directly; qcFitting = OrthogonalFit (GPW_UT's per-representation fit gates), a leaf

qchem_discover_tests(UTLattice_BS)
