add_library(qcBasisSet) 
target_sources(qcBasisSet PRIVATE 
  Imp/BasisSet.C
  Imp/FoldReport.C                      # EmitFold: every fold site announces itself in one format (the Reporting split R6)
  Imp/Fit_Types.C
  Imp/Fit_IBS.C                         # the scalar fit faces' metric dispatch and RequireDiagonalMetric (R1.0)
  Imp/Conditioning.C
  Imp/BareCoulombSource.C
  Imp/AtomCentredSet.C
  Imp/AoLMultipletSource.C              # a block's LMultiplets describe themselves into a saved state
  Imp/FunctionLabels.C
  Imp/PointImages.C
  Imp/IrrepFold.C
  Imp/PairWeights.C
  Imp/CoulombMetricSolver.C
  Internal/Imp/Fit_IBS.C
  Internal/Imp/BasisSetImp.C            # the whole-basis S, T (cached) and V (counted) (rulings Q1/Q2/Q5 2026-12-13)
  Internal/Imp/BasisSet_DFTImp.C        # the Vxc fit's representation choice, and the delta fit over a set's blocks
  Imp/DeltaFit_IBS.C
  Internal/Imp/SymmetryAdapted_IBS.C
  Internal/Imp/Orbital_DHF_IBS.C
  Internal/Imp/Orbital_ERI4_IBS.C
  Internal/Imp/CacheSlot.C
  Internal/Imp/CachedIntegrals.C
  Internal/Imp/Cache4.C
  Internal/Imp/Cache2.C
  Internal/Imp/Cache3.C
  Internal/Imp/PrimitiveStore.C
  Imp/PairProjection.C
  Imp/GSpaceDensityProjector.C
  Imp/RasterDensityProjector.C
  Imp/PairProjector.C
  Internal/Imp/FoldedForward.C
  Internal/Imp/LevelCollocationProjector.C
  Internal/Imp/PairWeightTable.C
  Internal/Imp/ERI4.C
  Internal/Imp/ERI4T.C

)
target_sources(qcBasisSet PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES FILES 
    FoldReport.C
    DBCacheClient.C                       # the integral cache's KEY CONTRACT (V1.20d; the mechanism stays Internal)
    Orbital_PP_IBS.C                      # the species-field INTEGRAL SERVICE + its ARGUMENT vocabulary (V1.2; absorbed SpeciesField.C 2026-09-15)
    KFoldable.C                           # a k-block that shares its real-space walk with its lattice basis's other k (lane A 2026-11-22)
    IrrepFoldRecord.C                     # the irrep fold RECORD (IrrepFold, IrrepFoldTransform): carried by a PairProjection (V-ONE-FOLD, lane B 2026-12-19)
    PairWeights.C                         # the density's bulk face to a pair walk + the sealed D lend (V-BLOCK-DENSITY-SEAL, user 2026-12-19)
    IrrepFold.C                           # irrep blocks of one parent folding into one real-space pass, + the FoldPlan (D-KFOLDABLE-CAST, lane B 2026-12-04)
    HartreeExpansion.C                    # a block's density in functions with a cheap exact self-repulsion (lane H 2026-12-29)
    PointCoulomb.C                        # a block's point-charge Coulomb integrals (ij|δ_g) (the δ-projection Hartree; lane S 2026-11-25)
  BasisSet.C
  CoulombMetricSolver.C                 # the Coulomb fit's solve G c = p (Cholesky, or a truncated metric's kept modes), never an inverse
  Conditioning.C                        # the basis conditioning report, one phase on every facade (pin 7)
  GridResolution.C                      # 'how fine and how far must a grid over me reach' -- the grid builders' query (V-BS-RASTER; 2026-11-02)
  AoLMultipletSource.C                  # 'I am built from atom-centred shells' (+U manifolds, SALC induction; 2026-09-19)
  FunctionLabels.C                      # 'name my functions': the opt-in label face of the basis-usage heat map (user 2026-12-03, option A)
  PointImages.C                         # the k-independent lattice images of a Bloch basis on a point set (shared Φ; 2026-11-19)
  OrbitalImageSource.C                  # 'the image of my Bloch orbitals under a crystal op' (KAxisPlan P4, D5/CK-3a; 2026-10-27)
  AtomCentredSet.C                      # an atom-centred function set + 'my overlap with it' (+U projectors, HubbardProjectorPlan D1/D2)
  BareCoulombSource.C                   # 'bare (m1m2|m3m4) over a function subset' -- the ACBN0 face (+U increment 3; 2026-09-21)
  IrrepBasisSet.C
  CentreJets.C                          # :CentreJets, a partition of qchem.BasisSet.IrrepBasisSet: the slab of function jets (§13.2; 2026-11-08)
  Orbital_1E_IBS.C
  ImplicitAngular_IBS.C
  G_FieldEvaluator.C
  G_RasterStarField.C                   # a raster field the density group star-averages (V-SYM-SEQUESTER-OPS; 2026-11-09)
  G_RasterSpectralDerivative.C          # a raster differentiates a field on its voxels (GGA on the uniform XC grid; lane S 2026-12-09)
  Orbital_HF_IBS.C
  Orbital_DFT_IBS.C
  Transition_DFT_IBS.C                  # the (k+q, k) transition-density faces (LinearResponsePlan B2)
  Orbital_DHF_IBS.C
    Lattice_IBS.C                         # the G=T SPEC tier: isLattice_{1E,DFT}_Evaluator + the Lattice::*_IBS<E,T> mixins (TaxonomyPlan 1a0)
  Fit_Types.C
  Fit_IBS.C
  Internal/Fit_IBS.C
  Internal/PairWeightTable.C            # a walk's whole weight table (= D for a block that is its own parent): family-internal
  DeltaFit_IBS.C
  GradOverlap3C.C                       # a point fit basis's gradient 3-centre overlap (GGA stage 2; 2026-11-21)
  PointCoulombIntegrals.C               # the δ fitter's face onto a point set's Coulomb integrals (V-RUNOPTIONS-BLAST (c))
  CoulombDeltaFit_IBS.C
  GSpaceDensityProjector.C              # the ρ̃ projector FACTORY (returns the PairProjector<dcmplx> face)
  Internal/GSpaceDensityProjector.C     # ...its class (only the factory names it)
  RasterDensityProjector.C              # the raw rho_DM projector on a fit raster (R1.0n/o, 2026-11-19)
  Internal/SymmetryAdapted_IBS.C
  Internal/BasisSetImp.C
  Internal/BasisSet_DFTImp.C            # what every BasisSet_DFT shares (V-DFT-BASISSET stage A)
  Internal/IrrepBasisSetImp.C
  Internal/OneBlockSet.C                # a fit basis serves one set of orbital blocks (V-DFT-BASISSET stage B)
  Internal/CacheSlot.C                  # a block's slot in its parent's cache + the cached overlap (D-BASISCACHE-FANIN, 2026-11-18)
  Internal/CachedIntegrals.C            # the cached kinetic and 3-centre accessors through it
  BasisCache.C                          # the parent-made cache of a basis's own tables (IntegralCacheOwnershipPlan S3a)
  Internal/Orbital_DHF_IBS.C
  Internal/Orbital_ERI4_IBS.C
  Internal/Cache4.C
  Internal/Cache2.C
  Internal/Cache3.C
  Internal/PrimitiveStore.C             # one owner's Ω / RNLM / H3 caches (IntegralCacheOwnershipPlan S5)
  PairProjection.C
  PairProjector.C
  Internal/FoldedForward.C              # the k-fold multi-block forward the folding projectors share (lane A 2026-11-22)
  Internal/LevelCollocationProjector.C  # the level-collocation STAGE the ρ̃ and raw projectors finish from (lane G 2026-12-06)
  GMap.C
  Internal/ERI4.C
  Internal/ERI4T.C
  Internal/IntegralEnums.C
  )
target_include_directories(qcBasisSet PRIVATE ${PROJECT_SOURCE_DIR}/src)
set_property(TARGET qcBasisSet PROPERTY CXX_STANDARD 23)
target_include_directories(qcBasisSet SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)
target_link_libraries(qcBasisSet PUBLIC qcElConfig qcStructure qcMesh qcLASolver qcState qcAutoDiff)   # qcAutoDiff: NoGradient, the derivative faces' refusal
target_compile_definitions(qcBasisSet PUBLIC ${CXX_COMMON_COMPILE_DEFINITIONS})
add_subdirectory(Radial)      # the O(3) engine (was Atom/; TaxonomyPlan step 2)
add_subdirectory(PlaneWave)   # the plane-wave engine: a leaf over the core (TaxonomyPlan 1a)
add_subdirectory(Gaussian)    # the Gaussian engine: Point/ (G=P) + Lattice/ (G=T) tiers (TaxonomyPlan step 2)
add_subdirectory(Lattice)     # the T CONTAINER tier over both engines (was Lattice_3D/; TaxonomyPlan step 2)
add_subdirectory(examples)
