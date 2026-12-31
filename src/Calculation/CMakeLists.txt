# The SCF facades: qchem::Calculation (the abstract base), qchem::MoleculeCalculation (the molecular front door),
# qchem::AtomCalculation, qchem::SolidCalculation.  Part of the top-level `qchem`
# aggregate library (it leans on the basis/Hamiltonian/accelerator/iterator pieces already linked
# there).  The Imp #includes nlohmann/json for the two json factories, so the json include lands here.
target_sources(qchem PRIVATE Imp/MoleculeCalculation.C Imp/Calculation.C
    Imp/AtomCalculation.C Imp/SolidCalculation.C Imp/SolidSetup.C Imp/MoleculeSetup.C Imp/AtomSetup.C Imp/ValenceBasisGen.C Imp/Materials.C Imp/SolidState.C Imp/SCFState.C Imp/StateDensity.C Imp/SolidGeometryModel.C Imp/MoleculeGeometryModel.C Imp/BOSurface.C Imp/StateView.C Imp/BandFields.C Imp/DeckJson.C Imp/DeckResolve.C Imp/DeckFiles.C Imp/DeckFactory.C Imp/DeckRun.C Internal/Imp/DeckHelpers.C Internal/Imp/DeckAdmission.C Internal/Imp/DeckRelax.C Imp/PseudoAtomOrbital.C Imp/AuditFootprint.C Imp/SetupDecisions.C Imp/SCFRecipe.C Imp/BasisMenu.C Imp/RasterPilotXC.C Imp/RasterPilotBall.C Imp/BeckeMeshClimb.C Imp/XCRoutePolicy.C Imp/Policy.C Imp/ConditioningVerdictPolicy.C Imp/PPBasisCorePolicy.C Imp/BasisKindPolicy.C Imp/BasisTrimPolicy.C Imp/KindDefaultsPolicy.C Imp/DispersionPolicy.C Imp/PartitionPolicy.C Imp/StatedOccupationPolicy.C Imp/GDMEnergyFloorPolicy.C Imp/GDMHistoryPolicy.C Imp/MinimumCheckPolicy.C Imp/PairRoutingNearNullPolicy.C Imp/QuotientLadderPolicy.C Imp/SamplerTightening.C Imp/GeneratedFitPolicy.C Imp/IntegralEnginePolicy.C
    Imp/NearNullTracePolicy.C Imp/OrthoDropFloorPolicy.C Imp/BasisUsageHistory.C Imp/GeometryOptimizer.C Imp/WyckoffMap.C
    Imp/RunControl.C Imp/Climb.C Imp/Environment.C Imp/RunPolicy.C)
# qchem.Materials reads the `pp` (pseudopotential set name) field of src/Structure/Data/materials.json at run time; the set is qchem.Pseudopotential.Set's.
# The structure fields are qcStructure's (qchem.StructureData).
target_compile_definitions(qchem PRIVATE ${StructureDataPath})
# all_my_modules' base dir was set by the first contributor (src/SCFIterator); register this
# directory as an additional base so the file set will accept MoleculeCalculation.C from here.
target_sources(qchem PUBLIC FILE_SET all_my_modules TYPE CXX_MODULES
    BASE_DIRS ${CMAKE_CURRENT_SOURCE_DIR}
    FILES
    Calculation.C
    Accuracy.C                            # the ONE accuracy target eps and its named default: POLICY (moved up from qcCommon, qcCommon review step 3, 2026-12-22)
    RunPolicy.C                           # the run's CP2K / QE deviation policy: POLICY, so the policy layer's (moved up from qcCommon, qcCommon review step 3, 2026-12-22)
    Environment.C                         # the retired environment variables, reported at each run's entry (moved up from qcCommon, qcCommon review 2026-12-22)
    RunControl.C                          # commands to a running calculation: stop, save-and-stop, checkpoint, threads
    Climb.C                               # the ONE climb engine: a pilot's grid ladders to eps at a fixed D (V-PILOT-CLIMB)
    MoleculeCalculation.C
    AtomCalculation.C
    SolidCalculation.C
    SolidSetup.C
    MoleculeSetup.C
    PotentialEnergySurface.C
    GeometryModel.C                       # the model of a surface: R -> the point (V-PES-ISP step 2)
    SolidGeometryModel.C
    MoleculeGeometryModel.C
    BOSurface.C                           # the Born-Oppenheimer driver over a model (V-PES-ISP step 3.5)
    GeometryOptimizer.C
    SCFState.C
    StateDensity.C                        # DensityOnBlocks: the density on a run's blocks, every kind (V-FACADE-HOIST (1))
    StateView.C
    BandFields.C                          # a crystal's orbitals in a 3D view: |psi|^2, signed psi, the band density (lane G 2026-12-09)
    WyckoffMap.C
    SolidState.C
    ValenceBasisGen.C
    PseudoAtomOrbital.C
    Materials.C
    Deck.C
    Internal/Deck.C                       # qchem.Deck.Internal: what the deck's Imp units share; imported by them only (D-DECK-SRP)
    SCFFailure.C
    SetupRefusal.C
    Setup.C                               # the common run setup (V-FACADE-PARITY P1)
    AtomSetup.C                           # the radial atom's run setup (V-FACADE-PARITY P1, R3)
    SCFRecipeReport.C
    SCFRecipe.C
    DegenerateFill.C
    Policy.C
    GridAudit.C
    RasterPilotXC.C                       # the raster pilot's uniform-XC demand: the L0 and rho arms (lane A 2026-11-25)
    BeckeMeshClimb.C                      # the Becke XC mesh's climb at a fixed D: qchem.Climb's Becke client (V-PILOT-CLIMB step 2)
    RasterPilotBall.C                     # the raster pilot's density-ball climb at a fixed D: B1 + B2 (lane B 2026-12-04)
    BasisCoverage.C
    KindDefaultsPolicy.C                  # an unstated option takes its KIND's default, named in one KindDefaults row (lane A 2026-12-03)
    BasisKindPolicy.C                     # a run judges the KIND its basis file states: REFUSE a fit file, pp-valence without a PP (lane A 2026-12-02)
    BasisTrimPolicy.C                     # a trim may not empty a channel its atom occupies: REFUSE (lane S 2026-12-27)
    PPBasisCorePolicy.C                   # a PP meeting a basis that describes the core it removed: WARN (lane B 2026-12-01)
    GDMHistoryPolicy.C                    # a restore's GDM keeps or drops the saved L-BFGS history (lane A 2026-12-23)
    GDMEnergyFloorPolicy.C                # a GDM line search at the energy's noise floor switches to [F,D] acceptance (lane B 2026-12-02)
    MinimumCheckPolicy.C                  # is the converged state a minimum? the orbital Hessian's lowest eigenvalue (lane A 2026-12-20, MinimumCheckPlan M3)
    PairRoutingNearNullPolicy.C           # the pair routing against the near-null overlap directions; switches a derived route (lane S 2026-12-18)
    QuotientLadderPolicy.C                # the quotient range audit's setup ladder: rebuild a rung finer or refuse, and the fix (lane H 2026-12-23)
    SamplerTightening.C                   # the rho-tilde sampler's audited error: one SCF's record, the run's one tightening (lane S 2026-12-27)
    NearNullTracePolicy.C                 # the near-null level of the SCF trace's nnW column (lane S 2026-12-19)
    OrthoDropFloorPolicy.C                # the overlap eigenvalue floor lambda_min the frames drop under, per block (lane S 2026-12-19)
    BasisUsageHistory.C                   # the run report's scf.basisUsage: usage + its per-iteration history, under a ~1 MB cap (lane B 2026-12-02)
    BasisMenu.C                           # which orbital bases a structure admits: the front ends' menu (lane G 2026-11-21)
    XCRhoPolicy.C
    DispersionPolicy.C                    # the dispersion model's parameters per functional, its refusals (OpenWork §2 D3 row, lane A 2026-12-02)
    PartitionPolicy.C                     # the site partition's refusals: radii, Laqua on a geometry run (lane B 2026-12-08)
    StatedOccupationPolicy.C              # a stated per-irrep fill: its refusals and its row, every kind (lane S 2026-12-17)
    ConditioningVerdictPolicy.C           # the raster and ball against the basis's near-null overlap directions (lane S 2026-12-17)
    XCRoutePolicy.C                       # selector A: when the raster pilot leaves the uniform XC route for the Becke mesh (lane B 2026-11-26)
    SeedPolicy.C
    RunOptions.C                          # THE one options tree (V-FACADE-PARITY P0b-2)
    SetupDecisions.C                      # the structure-neutral setup decisions (V-FACADE-SETUP)
    AuditFootprint.C
    XCRungPolicy.C                        # the uniform XC feed's view of the completion rung: B or C, a cost choice (lane A 2026-11-26)
    PhiTablesPolicy.C                     # the δ fit's XC orbital tables: dense or shared images, a memory-vs-speed choice (lane S 2026-11-19)
    ERI4MemoryPolicy.C                    # the ERI4 RAM cap as a setup policy (IntegralCacheOwnershipPlan S6, ruling 6)
    GeneratedFitPolicy.C                  # a generated Coulomb fit set's starting settings from epsilon, and its RAM (lane H 2026-12-29)
    IntegralEnginePolicy.C                # which engine computes each group of integrals a molecule uses; a missing one refused (lane H 2026-12-31)
    CoulombRoutePolicy.C                  # the molecular Hartree route's cost heuristic + its calibration (policy CoulombRoute, lane S 2026-11-27)
)
target_include_directories(qchem PRIVATE
    ${PROJECT_SOURCE_DIR}/src                       # forward.H (the unit-test friend declarations)
    ${QCHEM_JSON_INCLUDE}
)

add_subdirectory(tests)
add_subdirectory(examples)
