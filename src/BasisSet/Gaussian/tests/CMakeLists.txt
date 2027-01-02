# Tests for qcGaussian_BS

add_executable(UTGaussian_BS ../../Radial/tests/gtestmain.C
   M_PGSymmetry.C
   M_BasisCache.C           # the parent-made cache: a dead fit's 3C tables freed, a new fit at its address misses (S3a, §3b)
   M_CacheKeys.C            # the Gaussian basis cache keys are exact: geometries an ulp apart key apart (2026-11-12)
   M_WholeBasisMatrices.C   # the whole-basis S, T (cached), V (counted per structure) and the mixed Tr(D,S) (rulings Q1/Q2/Q5 2026-12-13)
   M_SALCRepresentation.C   # a molecular SALC block end to end: Identity exact against the raw block's Dense rep (V-BS-SYMMETRY S3)
   M_PG_BoxWalk.C
   M_TransitionCollocation.C   # the (k+q, k) transition collocation + adjoint (LinearResponsePlan B1, R3 step 2)
   M_KetGradient.C       # the 2-centre S / <p^2> ket-centre derivative (Enzyme) vs the FD of the cached kernels, every shell pair through d
   M_LatticePullback.C   # the lattice-sum overlap/kinetic pullbacks and virials vs their finite differences (CellHalf_Design §5)
   M_CollocationPullback.C   # the GPW gather's pullback (jet walk) vs its finite difference (GeometryOptimizationPlan §13.2)
   M_ERI4Blocks.C            # the shell-blocked ERI4 (FourCBlock) is the per-element FourC, bit for bit (OpenWork §4)
   M_ThreeCBlocks.C          # the group-blocked Dunlap <ab|c> tensors are the per-element kernels, bit for bit (OpenWork §4)
   M_ThreeCParity.C          # the 3-centre Coulomb's fit side skips the parity-zero Hermite terms: exact, scalar and derivative (stage C)
   M_LatticeScreener.C
   M_ImageWalk.C             # the one enumeration of lattice images vs a count over a cube, on oblique cells
   M_LatticeSums.C           # the Bloch matrices on the engine interface: block by block, any call size, any engine
   M_PG_MeshIntegrals.C
   M_Gaussian94Import.C   # an Exchange gaussian94 basis translated, built, and its unrepresentables refused (BSE row, 2026-11-10)
   M_Gaussian94Reader.C   # a missing element THROWS naming element + file (was a garbage-byte parse, 2026-10-21)
   M_PG_Oracle.C
   M_Evaluator.C
   M_BoysTable.C        # the Boys F_j table THROWS beyond jmax 16 at construction (was assert-only, 2026-11-09)
   M_Spherical.C
   M_GridResolution.C   # the grid builders' question (GridResolution + BasisSet::MakeResolution; V-BS-RASTER, 2026-11-02)
   M_PP_ClosedForm.C    # the closed-form molecular PP integrals against a fine mesh
   M_BareCoulomb.C      # the BareCoulombSource face vs the d-shell Slater averages (ACBN0, +U increment 3; 2026-09-21)
   M_IntegralEngine.C        # the engine faces on our own engine: every mix of Cartesian and spherical lists, a shifted copy (IntegralEngineDesign step 2)
   M_FunctionList.C          # the function list a block hands to an integral engine: values, groups, a shifted copy (IntegralEngineDesign step 1)
   M_FunctionLabels.C        # the names the basis report gives the functions
   M_LibCint.C
   M_AtomicCholeskyFit.C     # the generated Coulomb fit set vs scripts/generated_fitbasis.py: sets, fixed-D errors, nesting, refusals; the blocked metric build
   M_GeometryDerivatives.C   # the derivative methods on the integral faces: PointJets, the PG_Cart pullbacks, the refusals (§13.2)
   M_HartreeExpansion.C      # the exact Hartree energy from Hermite Gaussians = the four-centre J, its left-out bound, SALC (lane H 2026-12-29)
   M_PointCoulomb.C          # the point-charge Coulomb integrals (ij|δ_g): the nuclear matrix at charges, forward = adjointᵀ, SALC (lane S 2026-11-25)
   DenseIntegratorUT.C
)

target_compile_definitions(UTGaussian_BS PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS})
target_compile_definitions(UTGaussian_BS PRIVATE ${BasisDataPath})
target_compile_definitions(UTGaussian_BS PRIVATE ORACLE_DATA_PATH="${PROJECT_SOURCE_DIR}/tools/oracle")
set_property(TARGET UTGaussian_BS PROPERTY CXX_STANDARD 23)

target_include_directories(UTGaussian_BS PRIVATE
    ${PROJECT_SOURCE_DIR}/src   # forward.H (CentreJetsTests)
    ${QCHEM_JSON_INCLUDE}
    ${QCHEM_BSPLINE_INCLUDE}
    ${QCHEM_GTEST_INCLUDE}
    # ${QCHEM_TABULATE_INCLUDE}
)
target_include_directories(UTGaussian_BS SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)

target_link_libraries(UTGaussian_BS PRIVATE qcGaussian_BS lapack qcTesting gtest)

qchem_discover_tests(UTGaussian_BS)
