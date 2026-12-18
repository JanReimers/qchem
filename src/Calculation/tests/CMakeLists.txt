# Tests for the qchem::Calculation facades

add_executable(UTCalculation ../../Common/tests/gtestmain.C
    RunDiagnostics.C
    Dispersion.C        # the D3 policy table vs the library, the deck key, a solid run's Edisp/force/stress (lane A 2026-12-02)
    Deck.C              # the input deck's data layer: typed options <-> JSON, --set, numbered revisions (D-ENV step 6)
    Materials.C
    ValenceBasisGen.C   # the valence-basis generator (from IntegrationTests 2026-09-15, TE phase 5)
    SolidState.C        # saved periodic SCF states: save / exact resume / warm start / refusal (CK-1)
    StatedSymmetry.C    # a stated subgroup and per-irrep fill: every kind's refusals, the deck round trip (lane S 2026-12-17)
    ConditioningVerdict.C # the conditioning verdict on its measured readings: prediction, quiet cases, refusals (lane S 2026-12-17)
    MoleculeSetup.C     # the molecular run setup: spin promotion, valence count, refusals (step 7)
    CoulombRoutePolicy.C # the molecular Coulomb-route heuristic's pick at its deciding corners (lane S 2026-11-27)
    AtomSetup.C         # the radial atom's run setup: the accelerator by name, the seed and its key (V-FACADE-PARITY P1)
    GGARoute.C          # GGA stage 1: the GGA models, their libxc ids, and every route's refusal until it samples the gradient (2026-11-20)
    SetupDecisions.C    # the structure-neutral setup decisions, one rule for every structure (V-FACADE-SETUP)
    CalculationFacade.C # the front-end face: the ctor observer, levels, the spin density (lane G)
    CrystalOrbitals.C   # a converged crystal draws a level and a band: every occupied band is rho, one level is |psi|^2 weighted (lane G 2026-12-09)
    Bands.C             # e_n(k) along a path at the converged density: the mesh's own k reproduce the run to roundoff, +U included (lane G 2026-12-11)
    AtomOrbitals.C      # an atom's orbitals in 3-D: phi(|r|) Y_lm per (level, m), orthonormal, summing to the run's rho (lane G 2026-12-11)
    SpglibCrossCheck.C  # our SpaceGroup::DetectWithin counts spglib's operations on every shipped material (user ruling 2026-12-11)
    MoleculeSession.C   # the molecular potential energy surface: reference == single point, carried step == fresh (step 8)
    MolecularRelaxation.C # REAL relaxations: the optimizer over a MoleculeSession, HF/DZVP, against PySCF minima (OpenWork §2)
    SolidRelaxation.C   # REAL relaxations: the optimizer over a SolidSession on plane waves, back to the symmetric site (OpenWork §2)
    SolidSetup.C        # the periodic run setup: the frozen basis recipe, provenance without a deck (step 6)
    SolidSession.C      # the solid potential energy surface: reference == single point, carried step == fresh (step 8)
    DegenerateFill.C    # the degenerate-level fill policy beside GDM: the teaching `choose` row, the `warn` row (D-DEGEN-FILL follow-up)
    PhiTablesPolicy.C   # the δ fit's XC orbital tables: dense or shared images (lane S 2026-11-19)
    XCRungPolicy.C      # the uniform XC feed's rung route: B or C, the structural cost rule and Auto (lane A 2026-11-26)
    XCRoutePolicy.C     # selector A's switch rule: a stall of the uniform XC term, or its end over eps (lane B 2026-11-26)
    ERI4MemoryPolicy.C  # the ERI4 RAM cap at setup (IntegralCacheOwnershipPlan S6, ruling 6)
    AuditFootprint.C    # the audit RSS policy: the byte count, the calibration against its record, the refusal doors (OpenWork (e))
    SetupRegrid.C       # SolidSetup::Regridded: the one door for a running calculation's grid edits (lane A 2026-12-02)
    KindDefaultsPolicy.C # each kind names every default it fills, in one KindDefaults row (lane A 2026-12-03)
    BasisKindPolicy.C   # a run judges the KIND its basis file states: refuse a fit file, pp-valence without a PP or another q (lane A 2026-12-02)
    PPBasisCorePolicy.C # a PP meeting a basis that describes the core it removed: the statistic and its threshold (lane B 2026-12-01)
    ForceFacade.C       # W and the per-term finite difference at fixed D, gated on Ven / kinetic by libcint (GeometryOptimizationPlan §6)
    WyckoffMap.C        # the level-1 solid map (free Wyckoff parameters) on periodic model surfaces (GeometryOptimizationPlan §1)
    GeometryOptimizer.C # the geometry optimizer on analytic model surfaces only (doc/GeometryOptimizationPlan.md §1, ruling §12.3)
    XCQuadratureShare.C # a same-mesh fixed-D reference reuses the run's XC quadrature (hub option B stage 1, 2026-11-30)
    MeshAudit.C         # the molecular XC-mesh audit at a fixed D (GeometryOptimizationPlan §14.3)
    CacheKeyExactness.C # two geometries 3e-6 bohr apart, either order, one process: each its fresh energy (2026-11-12)
    GeometryCache.C     # a geometry iteration builds a new Calculation; no cache outlives its geometry (cache-ownership S2b)
    NuclearBuildHealth.C   # a run builds its nuclear matrix once per (basis, structure): molecule, atom, solid (user ruling Q2 2026-12-13)
    PPFittedFunctional.C # PADE as a stated functional; the PP / functional match policy (user ruling 2026-11-12)
    RasterPilotXC.C     # the raster pilot's uniform-XC demand: the L0 and rho arms, replayed on MnO's rounds (lane A 2026-11-25)
    BeckeMeshClimb.C   # the Becke climb (qchem.BeckeMeshClimb) on a synthetic error model (ported from src/Mesh/tests/BeckeClimbTests.C)
    ClimbParity.C   # V-PILOT-CLIMB step 1: qchem.Climb against ClimbBeckeLadder and BallClimb::Climb, bit for bit (goes with the old loops)
    RasterPilotBall.C   # the raster pilot's density-ball climb rule, replayed on LiCoO2 / O2 / Mn2 / Li readings (lane B 2026-12-04)
    StageMixer.C        # policy StageMixer: what Auto and the explicit mixers resolve to, and what is refused (OOD-SOLID G5, moved from UTSCFIterator)
    SCFRecipe.C         # the SCF recipe policy: Auto == the pre-B5 policy cell for cell, the named regimes, the deck key (B5)
    BasisMenu.C         # the orbital-basis menu a structure offers (qchem.BasisMenu, lane G 2026-11-21)
    RunPolicyLeak.C     # a run's density route is its own, not the last solid's (D-MUTABLE-STATICS-RUNPOLICY; knownRed until group E)
    FacadeMatrix.C      # the facade PARITY MATRIX: {atom, molecule, solid} x every capability, expected failures named (V-FACADE-MATRIX)
)

target_compile_definitions(UTCalculation PRIVATE ${CXX_COMMON_COMPILE_DEFINITIONS} DECKS_DIR="${PROJECT_SOURCE_DIR}/decks")
set_property(TARGET UTCalculation PROPERTY CXX_STANDARD 23)

target_include_directories(UTCalculation PRIVATE
    ${PROJECT_SOURCE_DIR}/src
    ${QCHEM_JSON_INCLUDE}
    ${QCHEM_GTEST_INCLUDE}
)
target_include_directories(UTCalculation SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})   # third-party headers: Blaze's own warnings stay out of our log (D-BLAZE-NOT-SYSTEM)

target_link_libraries(UTCalculation PRIVATE qchem qcAD gtest)

qchem_discover_tests(UTCalculation)
