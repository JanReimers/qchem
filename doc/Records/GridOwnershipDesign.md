# Grid ownership: a basis owns no integration grid (design note, lane S, 2026-12-21)

**Status: RULED 2026-12-21 (§10: the user's answers verbatim; Q4 decided by the controller and lane S).  S1 BUILT 2026-12-21** (land138,
§8); S2 DEFERRED 2026-12-22 (row V-PAIRLOOP-TOL-HOME, §6); S3 BUILT 2026-12-22 as the V_loc long store (§8); S3b BUILT 2026-12-22 (the r-grid object in qcMesh, user "11 C, go with qcMesh"; §8); S4, S5 follow, one stage per landing.  It replaces the decorator plan in the side-session note
`lane-s-pilot-orbital-basis-design.md` (2026-12-20).  That plan asked the user to choose (a) a 50-override forwarding decorator or
(b) a change to `Orbital_DFT_IBS`'s inheritance.  §4 below shows neither is needed.  The OOD-SOLID row is **V-GRID-HOME**.

The user's starting points:
- "Maybe that "ruling": "gets an already-built orbital basis as a constructor argument" is simply the wrong code pattern for fixing this."
- "In general we struggle to find a home for grids (including rasters).  I think they have been bounced around a couple of times."

The direction is the controller's.  The user accepted it "modulo the caveats I just made"; caveats (a)-(c) are answered in §1-§3.
Code read on origin/main 53f5a2c77.  Numbers are the LiCoO₂ PBE+U k222 DZVP census
(`~/Code/qchem6-runs/LiCoO2/lane-s-threads/run1_H9G/` and `lane-s-timing/`).

## 0. The proposal in six lines

1. **A basis owns no integration grid.**  A basis of either kind, orbital or fit, is a set of functions with three faces:
   - values and gradients at r;
   - integral tables over its own functions;
   - symmetry exchange.

   It never builds, chooses or holds a grid OBJECT (a raster or raster ladder, a Becke/Lebedev mesh, a radial mesh, an FFT r-grid and its
   plans).  It may ANSWER what grid its functions require, as a value.  A fit may be built FROM a grid it is handed.  The rule has no
   plane-wave exception (§1, the user's correction of 2026-12-21).
2. **Grids belong to the run's numerical recipe**, one set per geometry point.  They live in the policy layer: `{Solid,Molecule,Atom}Calculation`
   and their registries.  They are built there, handed down, and matched by CONTENT.  `XCPointsFor` and `MolecularXCShare` already work
   this way for the XC points.
3. **The GPW block splits in two:**
   - The **orbital functions**, built once per geometry.  The caches that read no grid live here: S, T, local-PP short, KB, +U B and O,
     bare Coulomb.
   - The **collocation engine**: ladder, screener, GPW tolerances, stream fold, V_loc long levels.  The engine is reached through the
     EXISTING 3-centre faces, from a fit basis built on a raster the policy layer handed it (§4).

   `DensityGrid()` is `GPW_Evaluator`'s accessor, not a hub face, and it goes.
4. **One fit-recipe argument.**  `CreateCDFitBasisSet` and `CreateVxcFitBasisSet` each take one `FitRecipe`, replacing Vxc's loose
   `quad` / `fitCutoffFactor`.  Each family reads only what it needs (§5).
5. **The pair-loop tolerances move to the engine.**  These are the ones `GaussianBasisRecipe::Make` binds into the molecular Gaussian
   basis today.  After the move, one molecular basis serves every reference at a geometry (§6).
6. **DONE already**: the +U projector set and the periodic A1 set are built once per point and handed to every Hamiltonian
   (53fbbc190, 2026-12-20, `HubbardSetFor` / `A1SetFor` in `SolidCalculation.C`).

## 1. Where function and point coincide: caveat (a)

> (a) "yes and the delta fit basis is in the same situation.  For both of these the concept of basis function and grid point merge causing
> code design confusion."

There are two cases.

| set | one function per | what an index means | its sampling grid (a different object) |
|---|---|---|---|
| plane-wave fit: the G-ball (`PlaneWaveFit_IBS`) | G vector: e^{iG·r} | a G vector | the FFT raster that represents the ball exactly (Nyquist cover) |
| δ fit (`DeltaFit_IBS`) | quadrature point: w_g δ(r − r_g) | a point and its weight | none: the δ fit IS its points |

**The name: a point-indexed function set.**  This is a function set whose functions are labelled by points: in reciprocal space for the
ball, in real space for the δ fit.  The confusion comes from treating the label set as if it were an integration grid.  It is not one.
Nothing integrates ON the G-ball.  The δ fit's points are the functions themselves; they are not where some other set gets integrated.

Two consequences:
- `CreateCDFitBasisSet`'s doc ("100% ANALYTIC, no grid", `Orbital_DFT_IBS.C:54`) is right about GPW once the ball is read as a function
  set.  The GPW Coulomb fit is a plane-wave set.  The raster it is sampled on is built from that set's answer (the registry's object, S3); it is not a grid the set is integrated on.
- **The plane-wave basis owns its G-ball, not its r-grid** (user, correcting the first reading of Q2: "the r grid is defined from the G
  ball, but that does not mean that the r grid should live in the basis set.").  The PW basis may ANSWER what exact r-grid its ball
  determines.  That answer is a VALUE: the alias-free FFT dims from its largest G component, padded to the 5-smooth menu (today's
  `AutoGrid` / `FFTGrid` logic).  The r-grid OBJECT, with its points, weights and FFT plans, lives in the per-point grid registry.  It is
  built there from that answer and matched by content, like every other grid.  So the rule is uniform:
  - a basis owns no grid object;
  - it may answer what grid its functions require;
  - a fit may be built FROM a grid it is handed.

  WHAT THE CODE DOES TODAY (lane S 2026-12-21):
  - **The PW orbital basis already holds only the answer.**  `PlaneWave_IBS` derives from the grid-free `PW_Evaluator`, whose grid state is
    three dims as values: `itsStatedN`, `itsAutoGrid`, `itsFFTGrid` (`PlaneWave/Evaluators/Evaluator.C:167-172`).  `AutoGrid()` reads the
    largest integer component of its own G set (alias-free N > 2·(2·maxComp)) and `FFTGridOfAuto` rounds up to the 5-smooth menu
    (`Evaluators/Imp/Evaluator.C`).  No ε is involved.
  - **The grid OBJECT lives in the FIT.**  `PW_Grid_Evaluator` (`Evaluators/Evaluator.C:194-275`) builds a `PeriodicGridEvaluator(recip,
    Volume(), FFTGrid())` in each of its four constructors (:207-216).  That object holds the mesh, the points, the FFT and the Poisson,
    spectral-filter and spectral-derivative transforms.  `PlaneWaveFit_IBS` IS-A `PW_Grid_Evaluator`, so every PW fit, and every GPW ladder
    level, builds its own r-grid object.  The comment there says it is "shareable across k", and today nothing shares it.
  - **The fits' balls** are exact covers: the CD fit's 4·Ecut covers the orbital pair products (|G₁−G₂| ≤ 2 G_max).
  - **Stated rasters** (`NyquistRaster`, `StatedRaster`, `CubeRaster`) are passed only by `GpwRasterLadder`
    (`Gaussian/Lattice/Imp/RasterLadder.C:180-293`): the GPW engine's levels, which move to the `CollocationRecipe` (§4).  No PW basis
    picks a grid by tolerance.
  - FLAG, a nit for S1: the Vxc fit's ball is Ecut × max(4, `fitCutoffFactor`) (`PlaneWave/Imp/PlaneWave_IBS.C:473-482`).  A stated factor
    below 4 is silently raised to the exact cover.  That is the right number, but a silent substitution (CLAUDE.md).  Under `FitRecipe` it is
    either refused or reported as a policy row.  RESOLVED at S1 (2026-12-21): not a substitution.  The factor is the functional's
    `GridCutoffFactor` (set by the Hamiltonian, `Hamiltonians.C:94`; no deck key reaches it), a densification above the wavefunction ball,
    and the 4× floor is pin 28's invariant.  Kept, with that reason at the factory.

  THE MOVE is stage S3b (§8): the registry builds the `PeriodicGridEvaluator` from the ball's answer, and the PW fit is built FROM it.

## 2. A fit built FROM a grid it is handed: caveat (b)

> (b) "yes except again the delta fit basis is going to need grid, which gets re-interpreted as a weighted list of basis functions."

**The rule:**
- A fit basis may be CONSTRUCTED FROM a point set it is handed, reading it as its own function set: the δ fit reads points and weights as
  w_g δ(r − r_g), and a raster fit reads a raster as its G-ball.
- A fit basis never BUILDS, CHOOSES or RESIZES a grid.  "The basis owns a grid" is ruled out.  "A fit is made from a grid the policy
  layer made" is allowed.

This is already the δ fit's constructor:
- `DeltaFit_IBS(cache, FitQuadrature q, sym, …)` (`DeltaFit_IBS.C:151-169`) holds the quadrature it was given (`itsQuad`, :371).
- The quadrature arrives from the caller (V-BS-SYMMETRY S2, 06e00e533; the doc at `BasisSet.C:450-453`).

The PW raster fit needs the same constructor shape (§4).

**Who creates the grid.**  The policy layer, per geometry point, through the point's `MeshMaker` and symmetry source.  The solid's
registry is `SolidCalculation::Imp::XCPointsFor` (`Imp/SolidCalculation.C:315`, with the retention policy).  The molecule's is
`MolecularXCShare` (3d7e3ae5d), and the atom's is its radial mesh in `AtomCalculation`.  Rasters join them (§4).

**Identity: content to decide, instance to key.**  This is the user's 2026-12-20 concern, "we don't [want] to cache an <ij|f> table and
waste it by creating a new f (with a new ID)".  Two identities are at work today:
- **Is this the same grid?** A VALUE comparison.  `XCQuadratureDiffers` compares geometry, recipe, ops and averaging, with no key and no
  pointer.  `GpwRasterLadder` is checked against its inputs the same way (`Lattice/Imp/BasisSet.C:170-174`).
- **Which ⟨ab|c⟩ table belongs to f?** The fit's INSTANCE.  `BasisCache::Get` keys on (op, block index, `fit.Serial()`) and evicts dead
  partners (`BasisCache.C:8-18, 85-96`).  The δ fit's own O3 / Φ tables are keyed by the orbital block's instance token
  (`DeltaFit_IBS.C:352-370`).

So a table survives exactly as long as the SAME fit OBJECT is handed around.  Equal content is not enough: two equal δ fits are two cache
misses.  Today the solid registry shares the points and the Φ tables (the `PhiTableStore`), but each Hamiltonian builds its own δ fit
object (`BasisSet/Imp/BasisSet.C:57-87, 103-153`).  So its O3 tables die with each reference.

**The design: the registry entry holds the built fit, not only its points.**
- One fit object per (point set, fit kind) per geometry point.
- The registry decides "same" by content and hands the same instance, so the serial key is stable.

The molecular side already does this: `MolecularXCShare` shares "the run's XC mesh and δ fit" (3d7e3ae5d).  I recommend keeping the
instance key over a content key in `BasisCache`.  A content key would let two equal objects share a table, but it puts a hash of a large
object on a hot path, and it hides who built f twice.  The build-count tally proposal (OpenWork §4, lane B 2026-12-13) catches that
second kind of bug.

## 3. The pilot: caveat (c)

> (c) "GPW is the odd one out because it builds its raster ladder inside the basis."  We have the pilot concept for this, no?

**Yes, confirmed in the code.**  The pilot is the POLICY that chooses the raster recipe.  The defect is that its choice is carried out by
rebuilding the basis, because the ladder sits inside the basis:
- `SolidCalculation::RunRasterPilot` (`Imp/SolidCalculation.C:3063`) sets the target from ε and the client.  Each round compares the run
  against references through `CompareAtFixedD(by, fixedD, rasters, shift, name, mesh, ballScale)` (:3221-3223).  The inputs are a
  `GPWTolerances` (the rasters) and a ball scale: a RECIPE.
- `CompareAtFixedD` (:4214) turns that recipe into a fresh `GPWParams`, then `ResolveGpwPoint` (a new ladder), then
  `bsRef.reset(L3::GPWFactory(latRef, molRef, makerRef, p))`.  That is a whole new orbital basis, so a new +U B, O, local-PP and the
  rest (`setup` buckets ×72 in the census).
- A round whose raster rises calls `BuildPoint` again (:1324, :2027), which rebuilds the run's own basis.
- Where a reference moves a pair-loop tolerance (`referencePairLoopDiffers`), it also REMAKES the molecular basis
  (`recipeRef.Make`).  The tolerances are bound into it (§6).

What already moved the right way for the XC side: the reference's XC points come from the run's registry (`ptsRef = XCPointsFor(…)`), and
so do its Φ tables when `mol` is shared.

**Under the split**, the pilot's recipe flows to a RASTER registry beside `xcPoints`: one `GpwRasterLadder` per distinct content, built on
a miss.
- The reference's fit is built from that ladder (§4), against the run's own orbital basis.
- A raised round swaps the run's ladder entry; it does not call `BuildPoint`.
- The pilot keeps every decision it makes today.  It just stops paying for an orbital basis per decision.

## 4. The collocation engine, reached through the faces we have

**The finding that retires the decorator.**  `tGPW_IBS::MakeRepulsion3C(c)` / `MakeOverlap3C(c)` (`Gaussian/Lattice/Imp/GPW_IBS.C:274-287`)
already build the tensor on the FIT's grid, not on the block's own:
`RequireFace<PlaneWave::PW_Grid_Evaluator>(c, …)`, then `GPW_Evaluator::Repulsion3CTensor(grid)`.  The comment says why: "return the
requested table rather than overriding the caller's fit-grid choice with the block's own".

And the response route already caches a ladder per FIT CONTENT on the orbital block: `itsTransitionLadders`, keyed by the fit's
content-ID string (`GPW_Evaluator.C:388-393`, "keyed by its content ID, never a pointer").  So the ground-state engine can take the
transition route's shape:

```
policy layer (per point):  raster registry --(content)--> GpwRasterLadder + screener + GPW tolerances + stream fold
                           = a CollocationRecipe (one object, immutable)
fit creation:              orbital->CreateCDFitBasisSet(st, FitRecipe{.raster = recipe})  ->  a raster fit, constructed FROM the recipe
                           (a PlaneWaveFit_IBS on the recipe's top level, which also carries the recipe: RequireFace<CollocationRecipeSource>)
term:                      orbital->Repulsion3C(fit)  ->  tGPW_IBS reads fit's recipe  ->  engine cached on the orbital block, keyed by recipe CONTENT
```

What this buys:
- **No hub inheritance change and no decorator.**  `Orbital_DFT_IBS` still derives from `Orbital_1E_IBS`.  The Hamiltonian still walks
  the run's blocks.  The DFT terms still ask `Repulsion3C` / `Overlap3C`, and the raw-XC feed still asks `RasterPairCollocation` (a face
  on the block, now answered per fit).
- **The orbital block becomes one per geometry point**, and every grid-free cache on it lives once: S, T, local-PP short, KB, +U B and O,
  the ACBN0 bare Coulomb, images, representations.
- **The engine is per recipe content**, cached on the orbital block like `itsTransitionLadders`.  Its lifetime follows the registry
  (retired with the recipe; the engine-held bytes are counted the way `XCPointsRetention` counts Φ tables).
- **V_loc long is per ladder content.**  `GPW_Evaluator::MakeLongPPAssembly` reads `itsLadder->MakeVlocLongLevels(beta, lnE)`
  (`Imp/GPW_Evaluator.C:1333-1341`) and returns it by value; nothing is stored.  The local-PP LONG term is handed the run's
  `CollocationRecipe` by its factory (as the XC term is handed `xcQuadrature`).  The orbital block caches the assembled matrix keyed by
  (recipe content, β).  The census deck has 7 distinct ladders among 18 bases (side note §4): **LONG 72 → 28 builds**.

The face-level cost is one abstract face on the raster fit, `CollocationRecipeSource` (abstract to abstract, like `PW_Grid_Evaluator`
today), and the `FitRecipe` argument (§5).  The engine's internals (the scatter, the gather, the screener walk) keep their code and lose
their owner: `GPW_Evaluator`'s members `itsLadder`, `itsScreener`, `itsFold`, `itsTol`, `itsRelFieldSharp` and `itsFFT_R_G_Grids`
(`GPW_Evaluator.C:309-362`) move into the engine object.

**DECIDED (Q4; the user: "You and lane S can decide"; the controller and lane S, 2026-12-21): the raster fit CARRIES the recipe it was
built from, and `Repulsion3C(c)` / `Overlap3C(c)` keep their signatures in every family.**  Reasons:
- The recipe is part of that fit's identity, as the δ fit's quadrature is part of its identity.
- The pairing is made once, at fit creation, by the policy layer (pin 2).
- The change stays inside one family (GPW).  A `Repulsion3C(c, recipe)` argument would be a tier-1 signature change on every family, and
  it would hand every client a pairing to keep consistent.

## 5. The fit recipe argument

```
struct FitRecipe            // what a fit basis is built from; each family reads only its part
{
    double eps = 0;                                          // the fit's own tolerance (G2: a Gaussian aux fit sized from ε)
    double cutoffFactor = 1;                                 // a G-set fit's cover multiplier (CP2K REL_CUTOFF), was fitCutoffFactor
    std::shared_ptr<const FitQuadrature>     quad;           // the quadrature a δ / A1 / radial fit is made from (was quad)
    std::shared_ptr<const CollocationRecipe> raster;         // the raster a GPW fit is made from (new)
    PhiTableInputs phiTables;                                // the δ fit's table store and realization (was the whole-set arg)
};
```

| family | CD fit reads | Vxc fit reads | today |
|---|---|---|---|
| PG_Cart (`PG_Cart/Imp/IrrepBasisSet.C:290-309`) | nothing (A1_coul from the .bsd; a placeholder until G2) → `eps` under G2 | `quad` (A1_exch on its mesh; throws if null) | Vxc reads `quad`, ignores `fitCutoffFactor` |
| PG_Spherical (`Point/PG_Spherical/Imp/IrrepBasisSet.C:110-128`) | as PG_Cart | as PG_Cart | the same |
| PlaneWave (`PlaneWave/Imp/PlaneWave_IBS.C:464-482`) | its own Ecut ×4 (exact cover, no tolerance) | Ecut × max(4, `cutoffFactor`) | the same, `fitCutoffFactor` loose |
| GPW (`Gaussian/Lattice/Imp/GPW_IBS.C:89-116`) | `raster` (was the block's `DensityGrid()`) | `raster` (asserts `cutoffFactor` ≤ 1 today, an assert to turn into a refusal) | reads its own ladder |
| Radial (atom, `Radial/BasisSet.C:129-135, 215-218`) | as today | `quad` (the radial mesh) | not inventoried in detail |
| SALC (`Internal/Imp/SymmetryAdapted_IBS.C:93-94`) | forwards | forwards | forwards; holds no grid or tolerance |
| whole set, δ (`BasisSet/Imp/BasisSet.C:57-87, 103-153`) | n/a | builds `DeltaFit_IBS` from `quad`, `phiTables` | the same, args loose |

AS BUILT at S1 (2026-12-21): the record holds only the members a family reads today, `quad`, `cutoffFactor` and `phiTables`; `eps` arrives
with G2 and `raster` with S3, each in the stage that first reads it.  `quad` stays a NON-OWNING pointer, as the loose argument was: the
recipe is read during the factory call, and a fit that keeps its quadrature copies it (`DeltaFit_IBS` holds its own `FitQuadrature`).  The
Coulomb fits take the recipe and read no member yet.  Callers write a braced initializer (`{.quad=&q}`, `{}` for a Coulomb fit).

A family handed a part it cannot use REFUSES.  A GPW fit with no `raster` throws, as a Gaussian Vxc fit with no `quad` does today (CLAUDE.md:
an assert is dead in Release).

## 6. The pair-loop tolerances leave the molecular basis

`GaussianBasisRecipe::Make` (`Calculation/Imp/SolidSetup.C:1402-1425`) builds the molecular basis and then binds the run's pair-loop
tolerances into it:
- `bind->BindTolerances(tolerances)` (:1419) stores screenEps, fieldSharp, relCutoff, densityEps, relCutoffSafety and pairRoutingEps
  in `NR_Evaluator::itsPGTol` (`PG_Cart_MnD/Evaluator.C:5244`).  It refuses a change once collocation work exists (:113-124).
- `bind->BindImageScreen(box, imageTailEps)` (:1421) stores τ in `PGData::itsScreenTau` and builds the per-function reaches
  (`PGData.C:131-161`).
- `GPW_Evaluator`'s constructor re-checks all of them against the run's `itsTol` (`Imp/GPW_Evaluator.C:146-159`).

They are why a fixed-D reference that tightens one REMAKES the molecular basis (`referencePairLoopDiffers`, `Imp/SolidCalculation.C` in
`CompareAtFixedD`).  NOT all of them are collocation tolerances (lane S scope check, 2026-12-22, on main b28577434):
- `screenEps` is the ORBITAL side's 1E screen: the magnitude screen of the analytic lattice sums S, T, V_local, the 3-centre and
  local-Gaussian sums (`kScreenEps()` in the MnD evaluator; its report line reads "analytic 1E/V_local").
- τ (`imageTailEps`) screens the orbitals' values AT POINTS (`PGData::itsReach`: the δ-fit Φ / ∇Φ tables, the point pullbacks, and
  `GPW_Evaluator`'s image list through `ImageScreenReach`).  The 1E lattice sums do not read it, and neither do the pair loops.
- Only densityEps, pairRoutingEps, relCutoff, relCutoffSafety, fieldSharp and cp2kTaskList feed the pair loops.

**The move**:
- The engine holds the `GPWTolerances` and passes them into the pair loops it drives.  `CollocateDensityFolded` and the gather take a
  tolerance view argument, not `itsPGTol`.
- `ToleranceBinding` (on `PG_Cart` and its `BasisSet`, `PG_Cart/BasisSet.C:95, 193-194, 293`) is deleted.
- The `SphericalView_IBS` forwarders of `Tolerances()` / `ImageScreenReach` (`SphericalLatticeView.C:306, 378`) go with it.

**DEFERRED (controller, 2026-12-22): OOD-SOLID-Cleanup row V-PAIRLOOP-TOL-HOME.**  The pre-stage check found:
- No production reference remakes `mol`.  The pilot, Becke-climb and conditioning references copy the run's pair-loop tolerances and move
  only raster x's.  Only the opt-in `ToleranceAudit` (`gpwprobe routing-audit`) and the egg-box (moved atoms: a remake anyway) remake it,
  so the stage's census tally was already 0.
- The move is a tolerance argument on ~30 non-hub faces of `qchem.BasisSet.Gaussian.Lattice.LatticeSum1E`, with the MnD evaluator's
  tolerance-dependent caches keyed by tolerance content: a design gain only.
- S3 and S4 do not need it.  `ToleranceAudit` rides the egg-box's remake path, wired when S3 or S4 touches `CompareAtFixedD`.
- When it is done, screenEps stays with the 1E side and τ with the point-value side; only the pair-loop tolerances above move.

## 7. Hub declarations that change

| hub (tier 1) | change | stage |
|---|---|---|
| `Orbital_DFT_IBS` (`Orbital_DFT_IBS.C:58, 63`) | `CreateCDFitBasisSet(const Structure*, const FitRecipe&)`, `CreateVxcFitBasisSet(const Structure*, const FitRecipe&)` | S1 |
| `qchem.BasisSet` (`BasisSet.C:436, 464-466`) | the whole-set twins: `CreateCDFitBasisSet(st, const FitRecipe&)`, `CreateVxcFitBasisSet(st, VxcFit, const FitRecipe&)` (folds `quad`, `fitCutoffFactor`, `phiTables`) | S1 |
| `Orbital_1E_IBS` | none | |
| `G_FieldEvaluator` | none: its raster transforms (`RasterSize`, `Sample`, `RhoOnGrid`, …, `G_FieldEvaluator.C:96-121`) stay faces of the PW FIT, which delegates them to the r-grid object it was handed (S3b), as it delegates to the one it builds today | |
| `Fitting.FunctionFitter` | none | |
| `Hamiltonian` | none: the term factories gain a `CollocationRecipe` input beside `xcQuadrature`, and those are not hub faces | |

New, outside the hubs: `FitRecipe` and `CollocationRecipe` (in `qchem.BasisSet.Fit_Types` / the GPW lattice library), and the
`CollocationRecipeSource` face on the raster fit.  The snapshot (`scripts/hub-interfaces.snapshot` :34-35, :60-61) is regenerated in S1's
commit, citing the user's ruling.

## 8. Staged order and gates

Every stage lands with **0 movers** on the short tier and anchordiff at 1e-10 (none of them changes a formula).  Each landing also needs
panel|periodic, because S3 and S4 change a grid's home.

| stage | what | gate | census tally (LiCoO₂ k222 DZVP, 18 bases) |
|---|---|---|---|
| S0 | +U set and A1 set once per point | DONE 53fbbc190 | +U set builds 18 → 1 |
| S1 | `FitRecipe` on the two hub faces and the whole set; every caller passes one; GPW's `cutoffFactor` assert → refusal | 0 movers; HubInterfaceAudit regenerated with the ruling | none (mechanical).  BUILT 2026-12-21, `lane-s-gridS1` |
| S2 | the pair-loop tolerances leave `GaussianBasisRecipe::Make` (§6) | **S2 deferred, row V-PAIRLOOP-TOL-HOME** (controller 2026-12-22): no production reference remakes `mol`; the stages run S3 → S3b → S4 → S5 | `mol` remakes: already 0 in the census |
| S3 | the raster registry, `CollocationRecipe`, the raster fit made from it, the engine on the orbital block keyed by recipe content; V_loc long by (recipe, β) | 0 movers; LONG builds = distinct ladders | **LONG 72 → 28**.  BUILT 2026-12-22 (lane-s-gridS3) AS THE LONG STORE ONLY, see "S3 as built" below |
| S3b | the PW r-grid OBJECT leaves the PW classes: the registry builds one `PeriodicGridEvaluator` per (cell, dims) content from the ball's ANSWER (`FFTGrid()` stays as a value, renamed to say it answers, e.g. `RequiredRaster()`), and `PW_Grid_Evaluator` / `PlaneWaveFit_IBS` take it in their constructors (a fit built FROM a grid it is handed); `FitRecipe.raster` generalises to carry it for the PW family; the GPW ladder levels get theirs from the same registry. TOUCHES: `PlaneWave/Evaluators/Evaluator.C` (4 ctors), `PlaneWaveFit_IBS.C`, `PlaneWave/Imp/PlaneWave_IBS.C` (the two fit factories), `RasterLadder.C`; the PW integration tests that build a `PW_Grid_Evaluator` or `PlaneWaveFit_IBS` directly (`IntegrationTests/PW/{Model,NaF,Boxes,CsI}.C`) and the unit tests (`src/BasisSet/Lattice/tests/{PW_Fields,PlaneWave_FieldsUT,GPW_UT,RasterLadderUT}.C`, `src/Hamiltonian/tests/{PW_Terms,GGA_Raster}.C`) | 0 movers (same dims, same transforms); r-grid objects built = distinct (cell, dims) | PW route: one r-grid object per distinct ball instead of one per fit and per ladder level.  BUILT 2026-12-22 (lane-s-gridS3b), see "S3b as built" below |
| S4 | (PLAN below: **S4a** the raster recipe in qcMesh + a stated FFT raster, the one hub change; **S4b** the orbital basis per point) one orbital basis per point: `BuildPoint` splits into "orbital basis per point" and "collocation per recipe"; `CompareAtFixedD` and raised rounds stop calling `GPWFactory`; the KB point store (`SeparablePPStore`, row 288) is deleted, because KB is a lazy `Get` on the one orbital block | 0 movers; a short-tier twin of the census tallies (a small +U cell with a 2-round pilot) | **B 72 → 4, O 72 → 1 (or 4), KB 16 → 4**, S/T/local-PP short once per block |
| S5 | the registry entry holds the built fit (δ and raster) per point set, so its ⟨ab|c⟩ / O3 tables survive across references (§2) | 0 movers; O3 builds per point set = blocks | δ-fit O3 builds per reference → per point set |

**S3 as built (lane S, 2026-12-22): the V_loc long point store; the registry, `CollocationRecipe` and the raster fit move to S4.**
The design's engine lives "on the orbital block", but until S4 every reference and raised round builds a NEW orbital block, so an engine
or a LONG cache there is never shared: S3 as specified would deliver none of its tally.  What S3 delivers instead:
- `LocalPPLongStore` (`Gaussian/Lattice/LocalPPLongStore.C`), the shape of row 288's `SeparablePPStore`: one per geometry point, made by
  `BuildPoint`, handed (`GPWParams::longStore`) to the run's basis, its raised rounds, and every reference that keeps the run's molecular
  basis at the run's geometry; never to the egg-box or a remade molecular basis.
- The key is the V_long ASSEMBLY'S CONTENT (`GPW_Evaluator::LocalPPLongContent`: each level's raster, cutoff and G count, β, ln(1/ε),
  the relative field sharpness, the screener's type and floor, the fold group, k and the sites) under the block's label and the molecular
  basis's serial.  So two bases on different density balls whose V_long levels coincide share one matrix: the census's 7 assemblies.
- Gates: `GPW_Force.AStoredLocalPPLongMatrixIsSharedByContentAndIsTheOneABlockBuilds` (bit-identical to a block without a store; a twin
  hits, another ball misses) and the short census twin `GPW_Si.Γ_PilotGathersEachLocalPPLongAssemblyOnce` (ledger gathers = store
  builds, asks > builds; Si Γ: asked 4, built 3).  `PilotCost` reports `vlocLongBuilds` / `vlocLongAsks`.
- `ToleranceAudit` at other pair-loop tolerances already takes the egg-box's remake path (`eggBox || referencePairLoopDiffers` in
  `CompareAtFixedD`), so it gets no store.
- S4 splits the orbital block from the collocation per recipe: the raster registry, `CollocationRecipe`, `FitRecipe.raster` and the
  `CollocationRecipeSource` face arrive there, where the shared orbital block can hold the engine; the KB and LONG stores then fold into
  that block (KB a lazy `Get`, LONG keyed by recipe content).

**S3b as built (lane S, 2026-12-22): the r-grid object lives in qcMesh, and the point's registry reaches every fit.**
- THE HOME (user ruling 2026-12-22, "11 C, go with qcMesh"): `PlaneWave::PeriodicGridEvaluator` became `qcMesh::RasterGrid`
  (`src/Mesh/RasterGrid.C`), beside `qcMesh::Mesh`, with `qcMesh::RasterGridRegistry` (one object per (B, Ω, N) content; `Builds()` /
  `Asks()`).  qcStructure links qcMesh, so the cell arrives as plain numbers (A, B, Ω): G = B m and r = A f are the products the cell's
  own `ToCartesian` forms, so no point or G moved.  The grid ANNOUNCEMENT needs the cell's report formatting, so it moved to the owning
  fit (`PW_Grid_Evaluator::AnnounceGrid`).  The lazy mesh build is now under a `once_flag` (the object is shared by threads and fits).
- NOT A GLOBAL: the facade makes one registry per geometry point (`SolidCalculation::Imp::rasterGrids`, reset with the point) and hands
  it down by `shared_ptr`; nothing in it is static.
- `PW_Grid_Evaluator(ball, grid)` is built FROM the r-grid object (it throws on a null one, or one on another cell or raster);
  `PW_Grid_Evaluator(ball, registry)` asks the registry for the ball's answer (`FFTGrid()`, name kept: controller 2026-12-22).
  `PlaneWaveFit_IBS` takes the grid evaluator, so it holds the shared object too.
- THE CARRIAGE.  GPW: `GPWParams::rasterGrids` to the ladder (`MakeRasterLadder` and the bare `tGPW_IBS` constructors DEMAND one).
  Plane waves: `FitRecipe::rasterGrids` (non-owning, like `quad`); a plane-wave block's fit factories refuse a null one.  The plane-wave
  whole set (`PW_BasisSet`, from `Lattice::Factory`, which now demands the registry) stamps its point's registry into every recipe it
  forwards, so the Hamiltonian's fits, the seed's and the mixer's need no new argument.  That write-in is NOT a null-then-build
  fallback (controller 2026-12-22): it creates nothing; it writes the pointer the basis was CONSTRUCTED with (the facade's, refused if
  null), a recipe stating another registry is refused, and the bare block factories refuse a null one.  The one line in the library that
  constructs a registry is the facade's per point (`SolidCalculation`).  No caller gets a private registry in silence:
  a test that is its own point makes one and says so.
- Gates: `RasterLadder.LaddersOnOneRegistryShareTheRGridObjectOfEachRaster` (builds = distinct rasters; a second ladder builds none and
  holds the same objects; another ball builds only its new rasters; a registry changes no raster; no registry is refused) and the short
  census twin `GPW_Si.Γ_PilotBuildsEachRasterGridOnce` (Si Γ pilot: asked 43, built 3).  `PilotCost` reports `rasterGridBuilds` /
  `rasterGridAsks`.
- ONE EXCEPTION TO "DEMAND": a GPW ladder with NO density tier (densityEcut 0: the analytic vet trim, `VetStageTrim` /
  `ContractionConditioning`, the A1 block) builds no raster, so it may carry a null registry; `Grids()` throws if such a ladder is ever
  asked for one.  Every other null-then-build default the S3b work met (the GPW_BasisSet ladder, imposition, screener, kbStore/longStore)
  is OOD-SOLID V-NULL-THEN-BUILD, not fixed here.
- LANDING SWEEP (merged with land140, 1d842435a): short 2663/2663, panel|periodic 33/33, RelChecked built; anchordiff against the land140
  logs 0 movers of 2629 (short) and 31 (panel).  The hub snapshot was regenerated for the one new `FitRecipe` member (`rasterGrids`).

**S4 PLAN (lane S, 2026-12-22; for the controller to take to the user BEFORE code: it changes one protected-hub declaration).**
Two landings, smallest-hub-surface first, because lane H's qeCompat step (b) waits on the first:

*S4a: the raster recipe in qcMesh, with an optional STATED FFT raster.*
- NEW in qcMesh (`qchem.Mesh.RasterGrid`, beside `RasterGrid` / `RasterGridRegistry`), plain numbers only (qcMesh cannot see a basis):
  `struct RasterRecipe { RasterGridRegistry* grids=nullptr; double cover=1.0; std::optional<ivec3_t> statedFFT; };`
  - `grids` = today's `FitRecipe::rasterGrids`; `cover` = today's `FitRecipe::cutoffFactor` (a G-set fit's cover multiplier, CP2K
    REL_CUTOFF); `statedFFT` = lane H's stated divisions (N1, N2, N3), unstated = today's sizing.
  - **HUB: `FitRecipe` (qchem.BasisSet.Fit_Types, re-exported by `qchem.BasisSet`, snapshot :890-904) loses `cutoffFactor` and
    `rasterGrids` and gains `qcMesh::RasterRecipe raster`.**  The one protected-hub change in S4.  The `Orbital_DFT_IBS` and whole-set
    factory SIGNATURES do not change (they already take a `FitRecipe`).  Snapshot regenerated in the commit citing the ruling.
  - Not a fallback anywhere: `grids` stays REQUIRED where a raster is built (S3b's refusals carry over unchanged).
  - **RULED (user 2026-12-22, "OK go with the two types."): `FitRecipe` SPLITS by family**, in the same hub-snapshot commit (citing
    this ruling, "3. Yes" and "11 C"):
    - `FitRecipe_CD { qcMesh::RasterRecipe raster; }` for `CreateCDFitBasisSet`, and `FitRecipe_Vxc { quad, raster, phiTables }` for
      `CreateVxcFitBasisSet`, on `Orbital_DFT_IBS` and the whole-set twins (`qchem.BasisSet`).  A CD caller can no longer pass a `quad`
      that is ignored.
    - One instance per fit, built where the fit is requested.  The user rejected one shared instance: a run makes several Vxc-family
      fits on different quadratures (the XC δ on `Quadrature()`, the Hartree-route δ on `XCQuadrature()`).
    - Each family REFUSES, with a To-fix, a recipe lacking what it needs: a δ fit without `quad`, a plane-wave fit without a registry.
    - SHAPE (user 2026-12-22, "Agree"): two INDEPENDENT aggregates, each holding its own `qcMesh::RasterRecipe raster`, with NO
      inheritance.  A private base would break the designated-initializer call sites; a public one would let a Vxc recipe slice into
      the CD factory.
- THE STATED RASTER (lane H's note `laneH-qecompat-b-statedraster-NOTE.md`):
  - The plane-wave block's two fit factories (`PlaneWave_IBS.C` ~466-482) build their `PW_Grid_Evaluator` on `StatedRaster{N}` from the
    registry (`grids->Get(A, B, Ω, N)`) when `statedFFT` is set, on today's alias-free 4m+1 otherwise.
  - The check moves PER AXIS: `AutoGridOfExtent`'s stated branch tests N_i ≥ 2·m_i + 1 with `SphereExtent` answering per-axis extents
    (`PlaneWave/Evaluators/Imp/Evaluator.C:69, 107`), not the isotropic 2·max(m) + 1, so a non-cubic cell's pw.x grid is not refused;
    and N_i must be 2-3-5-smooth.  A grid that fails is refused with the axis and the reason (a throw in the factory; the setup's
    `PlaneWaveGrid` policy refuses it first, as an Outcome, from the deck).
  - GPW refuses a stated raster: its density raster is the LADDER's answer (stated through densityEcut / the ε pilot), so a stated FFT
    on the GPW block's fit factories is a refusal naming `basis.fftGrid` as plane-wave only.
  - The deck side (`basis.fftGrid`, the `policy.qeCompat` resolution to pw.x's rule with `fft_fact`, the fingerprint string) is lane H's
    step (b) on top of S4a; S4a supplies the face and the per-axis check, with a unit gate (a non-cubic cell's stated grid that holds
    the ball per axis but not isotropically is accepted; one short on an axis is refused naming it).
- Gate: 0 movers (unstated = today's dims); `HubInterfaceAudit` regenerated.

**S4a as built (lane S, 2026-12-22, `lane-s-gridS4a`, code 149acd1bd, merged with land143 0bf0bd8c9).**
- `qcMesh::RasterRecipe {grids, cover, statedFFT}` in `qchem.Mesh.RasterGrid`; `FitRecipe` split into `FitRecipe_CD {raster}` and
  `FitRecipe_Vxc {quad, raster, phiTables}`, independent aggregates; call sites `.cutoffFactor=A, .rasterGrids=&B` became
  `.raster={.grids=&B, .cover=A}`.  Hub snapshot diff = the two structs and the four factory signatures.
- The PW fit factories build `PW_Evaluator(..., StatedRaster{N})` on the registry when `statedFFT` is set; `AutoGridOfExtent` checks per
  axis (N_i >= 2m_i+1, 5-smooth), refusing with the axis named and the ball's own raster in the message.  GPW refuses any stated raster
  (`RefuseStatedRaster`, naming `basis.fftGrid` as plane-wave only).  Null-`quad` refusals now carry a To-fix.
- Gates: `PlaneWaveTests.StatedFFTRasterIsCheckedPerAxis` (5x5x10 cell: 12x12x24 / 12x12x25 accepted, z / x short and a non-5-smooth y
  refused by axis), `GPW.FitFactoriesRefuseAStatedFFTRaster`.
- LANDING SWEEP (merged tree): short 2721/2721, panel|periodic 33/33, RelChecked built.  anchordiff vs land143 short: 0 movers of 2687;
  panel vs the S3b panel log: 0 movers of 31; vs the density-mixing cloud panel log: one iteration count (TiO2 k222 Kerker Pulay
  41 -> 42, dE 0), absent against S3b, so not S4a's.

**S4b RE-STAGED (user 2026-12-23, "Core split first (Recommended)"; lane S's code read on b32cfce0c).**  The ladder is read in ~25
places of `GPW_Evaluator`, not only by the 3-centre fit calls: V_loc long and its pullback / virial, `PPMeshParams`, `FoldDomain`, the
cache key `IDFragment`, the block's own fit factories, and `DensityGrid()` / `Levels()` that ~15 unit tests read.  Carrying the ladder on
the fit in one step would also move the PP faces, the fit factories and the cache keys.  So it lands in two steps:
- **S4b (now): `GPW_OrbitalCore` + a thin per-ladder block.**  One core per k-block per geometry point holds the molecular basis, cell, k,
  images and tolerances, and caches ONLY tables over its own functions: S, T, nuclear, local-PP short, KB.  Nothing is keyed by an external
  object (a table whose inputs differ from the cached one's is built, not served), and the lock is a member, never a static.  `tGPW_IBS`
  keeps its ladder, wraps (core, ladder, screener, fold) and forwards its ladder-free tables to the core.  The GPW whole set becomes a
  per-recipe view, and a reference, a raised round or the band path builds new thin blocks over the point's cores.  `SeparablePPStore` is
  deleted (KB lives on the core).  Census target unchanged: B 72 → 4 cores, O and KB once per core, 0 movers.  No hub change.
- **THE END STATE (S4c, or inside S6): the ladder moves onto the fit**, as the plan below describes.  The thin block then dissolves and
  the core IS the per-point orbital basis; `DensityGrid()` goes.  Not dropped, only re-staged.

**S4b AS BUILT (lane S, 6c2a5afc4 on b32cfce0c, 2026-12-23).**  `GPW_OrbitalCore` (module `qchem.BasisSet.Gaussian.Lattice.GPW_OrbitalCore`)
holds (molecular basis, cell, k, home-only) and builds S and T once (`call_once`), nuclear / local-PP short / KB per content key (the
sites' Z and positions, the closed-Gaussian numbers, V̄), each slot behind a member mutex; the KB analytic code moved over verbatim.
`GPW_OrbitalCores` is the point's set (`Identity` = the molecular basis's serial + cell + k + mode), carried in `GPWParams::cores` and in
`SolidCalculation::Imp::cores` (reset with `mol`, handed to CompareAtFixedD's references over the run's molecular basis and to the band
path).  `GPW_Evaluator` takes the core (or makes its own) and REFUSES one that does not serve its functions; S / T / nuclear / short / KB
forward to it.  The non-Gaussian fallbacks (the grid sweep for short, the KB mesh quadrature) read the ladder and stay on the block,
uncached.  The ledger buckets keep their names.  `PilotCost` reports `orbitalCoreBuilds` / `orbitalCoreAsks` / `kbBuilds`.  Gates:
`GPW_Force.ABlockOverTheRunsMolecularBasisReadsTheRunsTablesFromThePointsCore` (two balls, one core, S / KB / short bit-identical to an
own core's), `GPW_Force.AnOrbitalCoreServesOnlyItsOwnFunctions`, `GPW_Si.Γ_PilotBuildsEachOrbitalCoreOnce` (Si Γ: 1 core for 4 asks, KB
and short once each in the ledger).  Sweep: short 2739/2739, 0 movers vs land151; panel|periodic 33/33.

**S4c PLAN: the ladder onto the fit (lane S, 2026-12-24, read on origin/main 1d3661395 = land155; design only, no wide edits until the
controller has read it).**

*Every ladder read in the block today* (`Imp/GPW_Evaluator.C`, 22 sites; `GPW_IBS.C`, 2 factories), by what it feeds:
| what | sites | needs from the ladder | where it goes |
|---|---|---|---|
| 3-centre maps `Repulsion3CTensor(grid)` / `Overlap3CTensor(grid)` | `:268`, `:296` | `MakeLevels(fitGrid)` (ladderFactor, tolerances) | the FIT's ladder (cross-cast, below); the hub calls already take the fit |
| XC feed / level collocator | `:770` `:792` `:822` `:858` `:872`, `:182` | `tol.xcRungFeed`, `RelFieldSharp()` | the fit's ladder, read where the levels are made |
| response transition ladders `Ladder(key, grid)` | `:913-914` | `MakeLevels(grid)`, feed | the fit's ladder (the grid already comes from the fit) |
| V_loc long `MakeLongPPAssembly` + pullback / virial | `:1315-1317`, `:1367` | `PPSharpness()`, `MakeVlocLongLevels(β, lnε)` | the fit's ladder, handed in by the term (below: the one cross-library change) |
| mesh fallbacks `PPMeshParams` (KB quadrature, short-range sweep for a NON-Gaussian PP) | `:1194` | `CutoffFactor()`, the density Ecut | decision D2 below |
| the fold domain `FoldDomain()` | `:246` | `Instance().Serial()` | drops the ladder half (below) |
| the cache key `IDFragment()` | `:1881`, + `dEcut` | `LadderFactor()`, density Ecut | drops the raster parts; fit-dependent values key by the fit |
| the block's fit factories `CreateCDFitBasisSet` / `CreateVxcFitBasisSet` | `GPW_IBS.C:101-133` | `DensityGrid()` | the whole set's (the view's) override |
| the ctor's tolerance check, `itsFFT_R_G_Grids`, `DensityGrid()`, `Levels()` | `:123-125`, `:219`, 16 uses | the density grid | gone; the asserts that the grid exists move to the fit |

*THE MOVE, in four 0-mover steps* (each its own commit and landing sweep, short + panel|periodic):
1. **The fit carries the ladder.**  `GpwRasterFit` (Gaussian lattice library: a `PlaneWaveFit_IBS` on the registry's r-grid for the ladder's
   density grid) also implements a new data-free NON-hub face `CollocationRecipeSource { const GpwRasterLadder& Collocation() const; }`.
   `GPW_BasisSet` holds the point's ladder and OVERRIDES the whole-set `CreateCDFitBasisSet` / `CreateVxcFitBasisSet` (existing `tBasisSet`
   virtuals, as `PW_BasisSet` already does; today they forward to the first block) to make `GpwRasterFit`s.  The block's 3-centre, XC and
   transition builders cross-cast the fit they are handed to `CollocationRecipeSource` (abstract to abstract; a fit without it is refused
   by `RequireFace` with context) and read the ladder from it.  The block still holds its own ladder in this step and THROWS if the fit's
   differs, so step 1 proves every path already receives the right fit.
2. **V_loc long takes the fit.**  `Orbital_PP_IBS::MakeSpeciesFieldMatrix(cl, f, FieldRange::Long)` and its pullback / virial (NOT a hub;
   callers `Ven_PP_Long` and the PP force / virial terms in `PWTerms_PP*.C`) gain the run's CD fit: the long range of a species field is
   by construction the part sampled on the density raster, so the raster is an argument, like the 3-centre calls.  The PP terms are
   built by the Hamiltonian factory, which already holds the CD fit for Hartree.  The `FieldRange::Short` and projector faces keep their
   signatures (their tables are the core's).  `LocalPPLongStore` keys by assembly content as today; the `Ven_PP_Long` matrix cache must
   key by the fit too (it is per block today, and a shared block over two ladders would otherwise read one V_long for both: the
   2026-10-31 grid-audit bug).
3. **The block drops the ladder.**  Delete `itsLadder`, `itsFFT_R_G_Grids`, `DensityGrid()`, `Levels()`, the ctor's ladder argument and
   tolerance check.  `FoldDomain()` returns `{orbital serial, 0}`: a `GSpaceDensityFitter` folds only projections against its own fit,
   so the ladder half never separated anything (to verify in the step: `GSpaceDensityFitter.C:230`).  `IDFragment()` drops `dEcut`,
   `ladder=` and the raster part of `tol=` (the pair-loop tolerances stay: a block at other tolerances is another block).  The block's own
   `CreateCDFitBasisSet` / `CreateVxcFitBasisSet` (pure virtuals of the `Orbital_DFT_IBS` hub) throw, naming the whole set as the place a
   GPW fit is made: no production caller reaches them once step 1's override exists (D1, ruled: stage 1).  The ~20 test reads of a block's
   `DensityGrid()` / `Levels()` (GPW_UT 11, GPW_ForceUT 3, GPW_XC_FD 4, DensityProjectionMemo 2) move to the ladder or the fit.
4. **The view, and the block IS the core.**  The ladder-free block is (core tables, screener, stream fold, images, Bloch phase): all
   per-point, none per-raster.  So `GPW_OrbitalCore` merges into `tGPW_IBS` (its tables become the block's lazy `Get`s, the CLAUDE.md
   rule for pure functions of fixed inputs), and `GPW_OrbitalCores` becomes THE POINT'S BLOCKS (one per k-block, the same content key).
   `GPW_BasisSet(blocks, ladder)` is a cheap per-recipe view over the shared `shared_ptr` blocks.  `BuildPoint` splits into "the point's
   blocks" (once per geometry point) and "a view per recipe"; `CompareAtFixedD`, the raised rounds and the band path build views, never
   blocks.  `GPWParams::cores` goes.  Census: B 72 → 4 blocks; S, T, KB, short once per block; every block-keyed cache (DBCache, the HF
   caches) is shared across the pilot.  The egg-box and a tolerance audit at other pair-loop tolerances still remake blocks (other
   functions or other screens).

*Hub faces.*  NO tier-1 hub declaration changes: the 3-centre calls already take the fit, the whole-set fit factories are existing
`tBasisSet` virtuals (overridden, not added), and `CollocationRecipeSource` is a new non-hub face.  The one cross-library signature
change is the non-hub `Orbital_PP_IBS` long-range face (step 2).

*(D1) RULED 2026-12-24: stage 1, the sets keep forwarding.*  The question: once step 3 takes the ladder off the GPW block, the block
still implements the hub pure virtuals `Orbital_DFT_IBS::CreateCDFitBasisSet` / `CreateVxcFitBasisSet`, and can only throw.  A first
answer that day, "Whole set only" (the factories move off the block face onto the set), was withdrawn the same day.  The user re-examined it
("For all those new classes: PG_Cart::BasisSet etc ... Why is this so much better then just function forwarding to the first IBS
instance?") and then ruled, verbatim:
> (1) "What happens when we decide to the 3 index integral functions (Overlap3C and Repulsion3C) onto the basis set tree (now returning a
> 3 index version of BlockedMatrix)? I think then suddenly we DFT_BasisSet again. Create{CD,Vxc}FitBasisSet can then live there ... *but*
> it also looks like they can (mostly) still just function foward those calls to the first IBS instance. If it helps GPW_BasisSet can
> override Create{CD,Vxc}FitBasisSet and do the work, leaving the rest to forward."
> (2) "Yes I agree we don't want to scope creep. But it means we can do the DFT_BasisSet right now in anticipation that it will become
> justified once step 2 is implemented. SO go ahead with step 1. And if incorporating (partial) DFT_BasisSet (with only
> Create{CD,Vxc}FitBasisSet) into step 1 is useful you can do that as well."  (Re-sent without typos; "step 1" and "step 2" are the two
> stages of the controller's proposal, not S4c's steps.)

So:
- **Stage 1 (REQUIRED, taken).**  The sets keep forwarding to the first block, and `GPW_BasisSet` overrides the set-level factories
  (step 1, as built).  Once step 3 takes the ladder away, the GPW block's two factories throw and name the whole set as the place a GPW fit is
  made.  No hub change.
- **The partial `DFT_BasisSet<T>` face (OPTIONAL, NOT taken).**  The face would hold only the two factories:
  - they would come off `Orbital_DFT_IBS` and `tBasisSet`;
  - a `DFT_BasisSetImp<Block>` would forward to the first block through its concrete type;
  - the SALC set would forward to its raw set;
  - the 1E/HF, RKB and libcint sets would not inherit it;
  - the cast from `tBasisSet` would happen once, in the setup factory.

  Lane S skipped it: 41 caller files reach the factories through a `tBasisSet`.  That is six production paths (the Hamiltonian term
  factories, the mixer factory, the seed, SolidCalculation, readonlybench) and about 35 test files, each needing the new face threaded
  through or a cast.  That is the "many clients" case where the controller's brief said to skip it.  The face's one gain, removing the GPW
  block's throw, does not pay for that.
- **Later (an OpenWork row, not S4c).**  `Overlap3C` / `Repulsion3C` on the set tree, returning a 3-index blocked object.  That is when a
  `DFT_BasisSet` face earns its place, and the two factories move onto it then: `doc/OOD-SOLID-Cleanup.md` V-DFT-BASISSET.

*(D2) The non-Gaussian mesh fallbacks* (`PPMeshParams`: the KB mesh quadrature and the short-range sweep, taken only by a PP with no closed
Gaussian form) size their mesh as max(density Ecut, the rigorous floor `RequiredUniformCutoff(α_max, α_PP)·CutoffFactor`).  Without a
ladder the block knows the floor but not the density Ecut.  Options: (a) size from the floor alone and move them into the core's cache
(they become per point, as the Gaussian tables are; a mover on non-Gaussian-PP cases only, judged against ε, pin 10); (b) pass the fit
to the short and projector faces too, only for the fallback (spreads step 2's change to two more faces).  Recommend (a); the step-3 commit
lists which tests take the fallback and what moved.

*Risks to check in the steps.*  Every cache keyed by BLOCK identity that holds a ladder-dependent value: today the block ID carried the
raster, so such a cache was safe; after step 3 it must key by the fit as well.  Known: the V_long term cache (step 2), the transition
ladders (keyed by a string the caller builds: check it names the grid), the XC feed (built per projection, per fit: safe).  The census
twin `GPW_Si.Γ_PilotBuildsEachOrbitalCoreOnce` becomes "builds each block once"; a +U twin for KB.

*S4c steps 1+2 as built (lane S, 2026-12-24, commit 453912c59).*
- **Step 1.**  `GpwRasterFit` / `CollocationRecipeSource` live in `GpwRasterFit.C` (+ `Imp/`), with `MakeGpwDensityFit` / `MakeGpwVxcFit`
  and the refusal of a stated raster that is not the point's.  `GPW_BasisSet` holds the ladder and overrides the two whole-set fit factories
  (Delta / Auxiliary still go to the base), so Seed, DensityMixer, SolidCalculation and the Hamiltonian all get a fit that names its
  ladder.  The block's tensors and transitions call `RequireOwnLadder`, which throws when the fit's ladder is not the block's.
- **Step 2.**  `Orbital_PP_IBS::MakeSpeciesFieldMatrix` / `…Pullback` / `…Virial` take a `const IrrepBasisSet_IDs* raster` after the
  `FieldRange`:
  - The Short and Full calls pass nullptr, and so do the PG point and PlaneWave implementers, which ignore it.
  - On the GPW block, a Long call without a raster throws.
  - `Ven_PP_Long` holds the Coulomb fit, so its cache belongs to (term, fit).
  - `BuildTerms` makes the Hartree term first and hands its fit to `MakePWPPTerms`.
  - `MakeLongPPAssembly` checks the fit's density grid and tolerances against the block's.
- **The gate.**  `GPW_Force.OneBlockAskedOnTwoRastersGivesEachRastersLocalPPLong` (UTLattice_BS) builds one block and two ladders
  (6 and 12 Ha) on one registry.  It checks three things:
  - the two V_long matrices differ;
  - each is bitwise the one built from its own raster;
  - a missing raster throws.
- **Test twins.**  A pair of blocks compared in a test now shares ONE ladder (a new `tGPW_IBS` ctor takes the ladder), because
  `RequireOwnLadder` refuses a fit from the twin's separate ladder.
- **Finding (test-only).**  On a shared ladder, `DensityProjectionMemo`'s Γ rig failed at about 1e-8 relative, not at roundoff.  The
  cause: the LevelFields stage collocates the FOLDED density with ONE D-aware screen, and the per-block direct route screens each block's
  D, so the two differ at the screen floor.  Production blocks already shared a ladder, so no production number moves.  The rig now uses
  a D-blind screen and keeps its 1e-13 bounds.
- **Gates run** (the box's glibc moved 2.43-2ubuntu2.8 -> 2.9 at 06:37 on 2026-12-24, mid-campaign).
  - Short (before 06:37): 2745/2745 pass; anchordiff against land155 shows 0 movers at 1e-10.
  - The 11 long V_long-force gates (after 06:37, on binaries built before it): 11/11 pass.
  - Panel|periodic (after 06:37, tree rebuilt on the new glibc): 33/33 pass.  Against the cloud panel baseline (pre-glibc, another box,
    `lane-h-lroute-b1c88df6d`) four move: `GPW_NaF.Γ_Imp_eqExactResume_Panel` and `…eqColdStart_Panel` +1.9e-7 Ha, 38 -> 37 iterations;
    `GPW_Si.Γ_U_LMult_Ladder_LinearResponseUIsAFixedPoint_Panel` 19 -> 21 iterations; one MnO2 panel case +1e-10 Ha.  Not attributed:
    the baseline differs from this run in box (`-march=native`), glibc and branch, while the short tier on this code moved nothing.
    ATTRIBUTED (controller, 2026-12-24): against same-box panels without S4c this log moves 0 of 31 (lane A gdmhistory2 on main
    2433b1f3e, after the glibc upgrade; lane B step 1 s1m, before it; gdmdefault3, 23 Dec) and 1 of 31 against lane B step 2 s2m (the
    MnO2 refused-first-iterate case at 1e-10 Ha, lane B's own mover).  The four come from the cloud baseline, not from S4c.  Step 3's
    panel is judged against a same-box log.
    Logs: `~/Code/qchem6-runs/sweeps/LastTest.{short.laneS-S4c,panel.laneS-S4c}.log`.

*S4c step 3 as built (lane S, 2026-12-24, branch lane-s-gridS4c3 on steps 1+2).*
- **The block holds no ladder.**  `itsLadder`, `itsFFT_R_G_Grids`, `DensityGrid()`, `Levels()`, `RasterLadder()` and the no-argument
  `Repulsion3CTensor()` / `Overlap3CTensor()` are gone from `GPW_Evaluator`; so is the ctor's ladder and its tolerance check.  Every
  collocation reads the ladder the fit carries (`CollocationOf(c)`), and `RequireCompatibleLadder` (tolerance equality) replaces
  `RequireOwnLadder`.  The rules a level closure needs (`relFieldSharp`, `xcRungFeed`) ride on `RasterLevels`.
- **The one raster a block owns** is `GpwFallbackRaster` (RasterLadder module: registry, cutoffFactor, ladderFactor, rasterFields), for a
  pseudopotential with no closed-Gaussian form.  The short-range sweep builds a lazy fallback ladder at the AUTO floor (`densityEcut<0`);
  the KB mesh is sized by the alias bound (next item).  Both are per point and never move with a run's stated density cutoff.
- **D2 (c), the KB mesh (controller ruling 2026-12-24).**  `UniformMeshPairCutoff(p, L, eps) = SpectralReach(p, L, eps)/16` (GPWTolerances,
  derivation at the declaration: `UniformDivisions` puts the first alias at |G| >= 4 sqrt(2E), so t = G^2/4p >= 8E/p), at p = alpha_max +
  alpha_beta, L = l_chi + l_beta, eps = `PairRoutingEps` (the eps the same spectral bound carries for every density pair).  No calibration.
  `RequiredUniformCutoff` (C alpha_max + alpha_beta, no eps) alone missed the analytic KB by 1.4e-7 on the Si gate; measured at floor x
  {1, 1.5, 2, 3, 4}: Si 1.4e-7 / 4.4e-10 / 4.2e-10 / 4.3e-10 / 4.2e-10, Mn d 2.1e-8 / 3.4e-10 / 3.3e-10 / 3.4e-10 / 3.4e-10 (a ~4e-10
  plateau, the two routes' screening floor).  The alias bound picks Si 12.1 Ha (L 2), Mn 116.9 Ha (L 4): 4.2e-10 and 3.4e-10.  The
  d-channel gate tightened 1e-6 -> 1e-8.  L omits a projector's own r^2 powers: `SpeciesProjectorSet_R` does not say them, and only a
  projector with no closed-Gaussian form reaches this mesh.  No production PP takes the path (every GTH projector is analytic).
- **Not an `isLattice_DFT_Evaluator` any more**: with no raster there are no fit-free 3-centre tensors, so `tGPW_IBS` lists
  `CachedFit3C<T,dcmplx>` and `Orbital_DFT_IBS<T,dcmplx>` directly instead of the `Lattice::Orbital_DFT_IBS` mixin (the hub's declarations
  are untouched; the mixin's two pullback stubs move onto the block).
- **The block's `CreateCDFitBasisSet` / `CreateVxcFitBasisSet` throw** (D1, stage 1), naming `GPW_BasisSet` / `MakeGpwDensityFit`.
  A Full-range species field needs a raster fit too (it holds the long range); PP_Local, which passes none, is molecular.
- **Keys.**  `FoldDomain()` is `{orbital serial, 0}`: `FoldedForward` groups projections against ONE fit, so the ladder half separated
  nothing.  The transition-ladder cache key is the tag + the fit's BasisSetID + the fit ladder's instance serial.  `IDFragment()` drops
  `dEcut` and `ladder=`; it keeps the whole `tol=` (conservative: the raster / pair-loop split waits for step 4).
- **Tests.**  `qchem.Tests.GPW_TestBlock` (with the PW test fixtures) is a bare block WITH its point's ladder, answering the old
  conveniences (density grid, levels, no-argument tensors, fits over the ladder); production-ctor tests pass `GpwFallbackRaster{}` and take
  their fits from a ladder.  `GPW_Si.Γ_TranslationInvariant` passes its raster fit for the Full range (same traces).
- **Gates.**  Short, final tree: 2745/2745, 0 movers of 2712 at 1e-10 against the steps 1+2 sweep (both after the 06:37 glibc
  upgrade; `~/Code/qchem6-runs/sweeps/LastTest.short.laneS-S4c3b.log`).  UTLattice_BS 170/170, UTHamiltonian 160/160,
  UTDensityMixing 25/25, UTGaussian_BS 225/225; RelChecked allTests builds.  Panel|periodic on tip 4acd47b68: 33/33 pass,
  0 movers of 31 at 1e-10 against the steps 1+2 panel on this box and glibc (`LastTest.panel.laneS-S4c3.log` vs `…laneS-S4c.log`).
  HubInterfaceAudit passes, snapshot unchanged.

*S4c step 4 as built (lane S, 2026-12-24, branch lane-s-gridS4c4 on step 3).*  No protected-hub change.
- **The point's blocks.**  `GPW_PointBlocks` (in `qchem.BasisSet.Lattice.BasisSet`, beside `GPWParams`) holds every GPW block of a
  geometry point, built on the first ask and keyed by the CONTENT of what makes it: the scalar, the molecular block's serial, the cell,
  k and its weight, the TRIM fact, the image mode, the stream fold's order, the density group's size, the screener's kind, the pair-loop
  tolerances and the fallback raster's rules.  The point's policy objects a block also holds (the mesh maker, the r-grid registry, the
  V_loc long store, the density group itself) are the point's by the caller's contract and are the first asker's.  Every block is built
  with ONE `BasisCache`, which a set over them adopts (`BasisSetImp::AdoptBlockCache`).  `GPWParams::cores` became `GPWParams::blocks`,
  and `SolidCalculation` holds `blocks` where it held `cores` (reset with the molecular basis; handed to raised rounds, CompareAtFixedD's
  references over the run's molecular basis and the band path).
- **A view is a `GPW_BasisSet` over `p.blocks`.**  It resolves its own imposition, ladder and stream fold, adopts the point's cache, and
  inserts the shared blocks.  So "BuildPoint splits into the point's blocks and a view per recipe" needed no new function: the facade
  already makes the point's set once per point, and every basis built with it is a view.  A basis given no set builds its own blocks
  (the unit tests, the vet-stage pre-flights).
- **Shared children.**  `BasisSetImp`'s child slot holds `shared_ptr` (was `unique_ptr`), with `Insert(ibs_child_t)` for a shared block.
  Internal, not a hub.
- **The block owns its tables.**  `GPW_OrbitalCore` stays a class, now a block member (`unique_ptr`), built in the block's ctor;
  `Serves`, `Identity`, `GPW_OrbitalCores` and the ctor's `core` argument are gone.  A separate class rather than ~300 more lines in
  `GPW_Evaluator`: one owner either way, and no check that a core serves the block.
- **The tol= split.**  `GPWTolerances::PairLoopPart()` is the tolerances with every raster field at its default (`vlocEps` and its
  report pieces, `rungGateC`, `relFieldSharp`, `mgridEcuts`, `levelCube`, `rasterX` / `vlocRasterX` / `xcRasterX`, `xcRungFeed`).  The
  block holds and keys by that part, so recipes at other raster tolerances share a block.  The fit-ladder checks compare pair-loop
  parts; V_long's routing tolerance is read from the fit's ladder.  The one raster fact a block face still answered, the raw XC feed,
  moved to the set: `RasterPairCollocation` (the block's capability) keeps no method, and a new data-free face `RasterXCFeed` (non-hub,
  `qchem.BasisSet.RasterDensityProjector`) is implemented by `GPW_BasisSet` from its ladder; the mixer asks the set.
  The non-Gaussian-PP fallback ladder (D2 (a)) is built from the block's part too, so a stated raster tolerance no longer reaches it.
  It says so (controller 2026-12-24): its first build prints `[fallback raster]` and writes `fallbackRaster` (L0, levels, the bound's
  p, L and eps, the pair-loop tolerances, `rasterTolerances: defaults` and the settings it does not apply) under the caller's report scope,
  when the caller is the run's thread.
- **The fallback sized by bounds** (controller review 2026-12-24).  The step-3 floor ladder (C alpha_max, densityEcut -1) missed a
  non-Gaussian short field by rel 0.18 (Si GTH short with its Gaussian face hidden).  `FallbackLevels` now sizes its reference level by
  `SpectralReach(2 alpha_max, 2 l_chi, PairRoutingEps)` and `MakeLocalPPShortFallback` routes each primitive pair by `StaticFieldRoute` at
  the field's stated `SpeciesRadialField::SharpnessQ` (new, non-hub; a field that does not state it is refused with the fix): 1.3e-10, gated
  at 1e-8 (`GPW.ANonGaussianShortFieldIsIntegratedToEpsAndReportsItsRaster`).  `GpwFallbackRaster` keeps only the r-grid registry, so the
  run-level factors (cutoffFactor, ladderFactor, rasterFields) left the block, its bare ctor and its key: an AUTO ball's "density ball x 2"
  reference doubles cutoffFactor, and that split the point's blocks.  The census gate now runs both balls (stated 20 Ha: 4 asks, 1 block;
  AUTO: 3 rounds, 9 asks, 1 block; KB 1 each).  The key names the imposed group and the stream fold by their CONTENT (`StarGroup::KeyFragment`,
  the fold's source ops and k), not their order.
- **Gates.**  `GPW_Force.EveryBasisAtThePointIsAViewOverThePointsBlocks` replaces the two S4b core gates: five sets at one point (the
  run, a reference on another ball, other raster tolerances, the home-only mode, no point's set) give 2 blocks for 4 asks; the shared
  block builds KB once, S and short once, matches an own block's tables bit for bit, and answers each view's own raster for V_long; the
  feed is the set's.  The census twin is `GPW_Si.Γ_PilotBuildsEachBlockOnce` (was `…OrbitalCoreOnce`): rounds 1, 4 asks, 1 block, KB 1
  (ledger 1), short 1.  `PilotCost` reports `blockBuilds` / `blockAsks` (were `orbitalCoreBuilds` / `orbitalCoreAsks`).
- **Side effects to know.**  A pilot reference's fits now die before the point's cache, so the BasisCache sweep prints
  `[basis cache] evicted N 3-centre table(s) of M dead partner(s)` once per reference round (Si Γ: twice).  The BasisCache comment that a
  non-zero count "is itself news" is out of date; it changes with the next edit of that interface (a comment-only edit rebuilds most of
  the tree).  The transition ladders a block caches per fit (linear response only) now live as long as the point.
- **Gates run** (code 306c37432).  Short: 2744/2744, 0 movers of 2709 at 1e-10 against step 3's short sweep, same box and glibc
  (`~/Code/qchem6-runs/sweeps/LastTest.short.laneS-S4c4.log`); HubInterfaceAudit passes, snapshot unchanged.  UTLattice_BS 170/170,
  UTHamiltonian 160/160, UTDensityMixing 25/25, UTGaussian_BS 225/225; RelChecked allTests builds.  Panel|periodic on 306c37432: 33/33, 0 movers of 31 against
  step 3's same-box panel (`LastTest.panel.laneS-S4c4.log`).  Merged with main at land160 (a55db70b1, no conflict markers): short
  2767/2767, 0 movers of 2732 against `LastTest.short.land160.log` (`LastTest.short.laneS-S4c4m.log`).  After the review fixes (the fallback by bounds,
  content keys): short 2768/2768, 0 movers of 2732 against land160 (`LastTest.short.laneS-S4c4f.log`); RelChecked allTests builds.  No
  panel: no production path moved (every GTH is closed Gaussian; the key change only merges blocks that were equal).

*S4b: one orbital basis per point; the collocation per recipe.*  No protected-hub change.
- THE CRUX: today a GPW Bloch block's `GPW_Evaluator` holds the ladder from its constructor (`Imp/GPW_Evaluator.C:105-211`: density
  grid, field sharpness, the XC feeds, V_long's levels), so a reference at another raster needs a NEW orbital block, and with it new
  S, T, KB, local-PP sums (the census's B 72, O 72, KB 16).  But the block meets the collocation only through calls that already take
  the FIT: `Repulsion3C(fit)` / `Overlap3C(fit)` (Orbital_DFT_IBS hub, unchanged) build the pair projection against the fit handed in,
  and `itsLadder->MakeLevels(grid)` is already per fit grid.
- THE MOVE:
  - The block takes NO ladder.  The ladder rides on the FIT: a GPW raster fit (`GpwRasterFit`, in the Gaussian lattice library:
    `PlaneWaveFit_IBS` on the registry's r-grid object for the ladder's density grid) also implements a new data-free face
    `CollocationRecipeSource` (`const GpwRasterLadder& Collocation() const`).  The block cross-casts the fit it is handed to that face
    (abstract to abstract, the house rule) and builds its pair projection / XC feed / levels from that ladder, cached per ladder
    content on the block (pure function of fixed inputs: the lazy `Get` rule allows it).
  - The GPW WHOLE SET becomes a cheap per-recipe VIEW: `GPW_BasisSet(blocks, ladder)` holds the point's shared Bloch blocks
    (`shared_ptr`) and ONE ladder; its fit factories make `GpwRasterFit`s from that ladder.  A reference or a raised round builds a new
    view over the SAME blocks with its own ladder, never a new block.  So every cache keyed by block identity (DBCache, the HF caches,
    S / T / KB / local-PP short) is shared across the pilot's references.  `CompareAtFixedD` (`SolidCalculation.C:4249`), the raised
    rounds and the band path (`:5582`) call the view builder, not `GPWFactory`.
  - V_long (`Orbital_PP_IBS::MakeSpeciesFieldMatrix(cl, f, FieldRange::Long)`, NOT a hub) needs the ladder too: it gains the CD fit
    (or the ladder) as an argument; the PP terms already hold the fit.  `LocalPPLongStore` then keys inside the block by ladder content
    (or stays as is until S5).
  - The KB point store (`SeparablePPStore`, row 288) is DELETED: KB is a lazy `Get` on the one block.
  - `BuildPoint` (`SolidCalculation.C:864-945`) splits into "the point's blocks" (once per geometry point) and "a view per recipe".
- THE DENSITY-LESS TIER: a view with a densityEcut-0 ladder (the vet trim, the A1 block) makes no raster fit; asked for one it throws
  (S3b's exception carries over).
- Gate: 0 movers; the short census twin extends `GPW_Si.Γ_PilotBuildsEachRasterGridOnce` to blocks (block builds per point = the
  k-blocks, whatever the reference count) and a +U twin for KB; census tally B 72 → 4, O 72 → 1 (or 4), KB 16 → 4.

*What this plan does NOT do (decisions for the controller / user):*
- `CollocationRecipe` (the ladder's inputs: densityEcut, the auto floor C·α_max, ladderFactor, rasterFields, the pair-loop
  tolerances, the PP sharpness) does NOT move to qcMesh: every one of them is Gaussian-collocation knowledge, and qcMesh sits below
  qcBasisSet in the library DAG.  "11 C" put the raster GRID and its registry in qcMesh (done in S3b) and S4a adds the raster RECIPE
  there; the ladder stays the GPW lattice library's, carried by the fit.  If the user reads "11 C" as covering the ladder too, it
  needs the GPW tolerances and the routing enum moved down first; I recommend against it.
  **RULED (user 2026-12-22): "Keep it Gaussian for now, add the OOD row."**  The row is OOD-SOLID V-LOCAL-COLLOCATION-SEAM.  Inside
  S4b, where it costs little, the ladder's level assignment, cube radius and screener are written in terms of three named per-pair
  quantities (centre, spatial reach at ε, spectral reach at ε), with the Gaussian formulas in one place; what costs more goes in the row.
- The ladder never becomes a `FitRecipe` member: a GPW whole set is a view over ONE recipe, so the hub recipe needs no Gaussian handle.
- S2 (V-PAIRLOOP-TOL-HOME) stays deferred; S4b needs no tolerance argument on the pair loops (same tolerances, other rasters).

*S6 (controller sequencing 2026-12-22): the local-basis collocation seam (OOD-SOLID V-LOCAL-COLLOCATION-SEAM), its own stage after S4b
with its own 0-mover gate.*  Inside S4b only the free part: no new raw-exponent reads.  Design inputs for S6's plan:
- The face answers reach as a FUNCTION of ε (spatial and spectral), plus the pair-with-field combination for V_loc long's top level.
  This also fits a B-spline's algebraic spectral tail.
- The moved ladder outputs qcMesh raster specs (`RasterGrid`s from the registry), and the plane-wave fit is built in its own library
  (qcBasisSet sits below qcPlaneWave_BS).
- The hub shape: a NON-hub qcBasisSet module, reached by an abstract-to-abstract cross-cast from a block.  The controller brings it to
  the user with S6's plan, since the user may prefer it reachable from `BasisSet` (that would be a hub change).

**S6 PLAN (lane S, 2026-12-23; design only, no code until S4b lands; Q1-Q3 RULED 2026-12-23, below).**

*What is Gaussian today, measured on origin/main 58026f6c9.*  Three places, each with a different cure:
- THE LADDER (`Gaussian/Lattice/RasterLadder.C` + `Imp/`, ~920 lines).  It reads one basis answer, `MakeResolution(1e-10)` (already a
  qcBasisSet face, `GridResolution`), then turns it back into α_max / α_min with `ExponentAtCutoff`.  Every rule after that is written
  in exponents: ~40 sites.  They fall into three kinds:
  - (R) RIGOROUS Gaussian shape: the pair caps (the inverse of `SpectralReach`, linear in p), the V_loc long harmonic top level
    2Lpβ/(p+β), the sphere/cube tail e^{-G²/4p_h}, the raster's alias exponent G²/2α_max, the audit rows.
  - (C) CALIBRATIONS measured in α units: the auto floor C·α_max, the rung gate `RungGateEcut(s, C, α_max)`, the field floor
    s·e_ref·β/2α_max with β = fieldSharp·α_max or relFieldSharp·α_max.
  - (P) PRINT/REPORT: `alphaMax` / `alphaMin` keys in `grids` and the `[GPW basis]` console line.
- THE PER-PAIR KERNEL (`Evaluators/PG_Cart_MnD/Evaluator.C`).  It has three pieces:
  - The level routing: `LevelForExponent`, `StaticLevelForExponent`, `RouteLevel`, `PrimitivePairLevel`, ~100 lines.  Each piece is
    "compute the pair's required cutoff" followed by "the coarsest level holding it".
  - The box: `MakeBoxGeomFor` takes a radius from `CP2K_ExpRadius`, then `MakeBoxGeomRadius` lays the box on the raster.
  - The separable exp kernel.
  Only the required cutoff, the radius and the kernel are Gaussian.  The level selection and the box-on-raster step are not.
- THE SCREENER (`LatticeScreener.C`).  It is already family-free in shape.  Its one Gaussian word is `pf`, the product-theorem
  prefactor exponent μR², which is ln(1/peak amplitude) of the pair at that offset.
- THE POLICY LAYER reads `ExponentAtCutoff` four times: `SolidSetup.C:57, 720` and `SolidCalculation.C:988, 2968`.

*THE FACE: `qchem.BasisSet.LocalCollocation`, a new non-hub qcBasisSet module.*  It answers about a basis's EXTREME pair products (the
sharpest, the most diffuse), each as a FUNCTION of ε, because the ladder needs reach at several ε, not three numbers at one ε:
```
enum class PairEnd { Sharpest, MostDiffuse };
class LocalPairSpectrum                       // reached like GridResolution (see Q1)
{
    virtual double SpectralReach(PairEnd, double eps) const = 0;               // ½G² beyond which the pair's spectrum < eps of its peak
    virtual double ReachAgainstField(PairEnd, double beta, double eps) const=0; // the same for pair × a Gaussian field of exponent beta
    virtual double SpectralTail(PairEnd, double beta, double G) const = 0;      // the relative tail beyond |G| (beta 0: no field)
    virtual double SpatialReach(PairEnd, double eps) const = 0;                 // r beyond which the pair is < eps of its peak
};
```
- The Gaussian implementation lives in qcGaussian and calls the ONE home of each formula: lane H's `SpectralReach(p, L, eps)`, the
  harmonic rule, the e^{-G²/4p} tail.  The per-pair kernel calls the same functions, so the ladder and the routing cannot drift.
- `Resolution` stays as it is (`cutoff` = `SpectralReach(Sharpest, ε)`, and so on), so its other clients do not move.
  - The extreme-pair answers are the s-pair (L = 0) reach, as `Resolution` is today, so the (C) re-expressions below are exact.
    Whether the ladder's floor should read the sharpest pair's TOP-degree reach (lane H's l-prefactor) is a model question for
    after S6, measured, not folded in.
- The field's β stays the GTH pseudopotential's number (`LocalPPSharpness`, ruled).  The face takes β as an argument and never asks a PP.
- A B-spline family implements these four from its algebraic tail and touches neither the face nor its consumers (OCP, the ruling).

*THE CONSUMERS MOVE, written only against the face.*  Two obstacles: qcBasisSet is BELOW qcPlaneWave_BS, and the (C) rules are in α units.
- THE PLAN / BUILD SPLIT.  The ladder already separates its plan (`PlanL0`, `PlanLevels`, `PredictSizes`, `Decisions`, the audits, the
  `grids` report) from the build (`BuildLevel`, which THROWS if a built level disagrees with its plan).
  - `RasterLadderPlan` (qcBasisSet) holds the plan: numbers only, from the face, the cell and the tolerances.
  - `RasterLadder` (qcPlaneWave_BS) builds the `PW_Grid_Evaluator` levels from a plan through the registry.
  - The plan needs the divisions a raster radius gives, `PlaneWave::PredictFFTGrid`.  That moves to qcMesh beside `RasterGrid`, with the
    sphere's extreme-index predicate `BuildGs` shares (Q3).
  - The "Gpw" prefix goes: the ladder is a localized-basis ladder.
- THE (C) RULES RE-EXPRESSED, exactly for a Gaussian (0 movers up to roundoff, doc/Pins.md pin 10):
  - The floor: C·α_max = `SpectralReach(Sharpest, e^{-C/4})`, since 4α_max·ln(1/ε) = C·α_max at ε = e^{-C/4}.  It becomes "the
    sharpest pair's reach at a calibrated ε", and the calibration stays a named constant (CLAUDE.md, rigorous vs empirical).
  - The rung gate: the same substitution.
  - The field floor: s·e_ref·β/2α_max with β = fieldSharp·α_max is s·e_ref·fieldSharp/2, so α_max CANCELS.  The relFieldSharp
    (HartreeOnly) β is the same fraction.
  - The ladder keeps no α member.
- THE KERNEL keeps its Gaussian parts and calls two pieces moved down as plain functions:
  - `CoarsestLevelHolding(required, ecut_L)` (qcMesh), the loop now copied in `LevelForExponent` and `StaticLevelForExponent`.
  - `RasterBox(centre, radius, cell, N)` (qcMesh), today's `MakeBoxGeomRadius`.
  Per primitive pair, the kernel computes its required cutoff with the same `SpectralReach` and its radius with `CP2K_ExpRadius`.  No
  virtual call enters the hot loop.
- THE SCREENER moves to qcBasisSet unchanged.  `pf` is renamed `lnAttenuation` (doc: "ln(1/peak) of the pair at this offset; a
  Gaussian answers μR²").
- THE POLICY LAYER asks the face, not `ExponentAtCutoff`.  `ExponentAtCutoff` then has callers only inside qcGaussian, or none.

*STAGES, each with a 0-mover gate (short + panel|periodic: they touch routing and grid sizing).*
- S6a, pure moves: `CoarsestLevelHolding`, `RasterBox`, `PredictFFTGrid` → qcMesh; the screener → qcBasisSet.  Gate: 0 movers
  bit-for-bit (same arithmetic).
- S6b, the face and its Gaussian implementation; the four policy readers switch.  Unit gates:
  - the Gaussian answers equal the old α formulas to an ulp-sized tolerance;
  - a fake non-Gaussian implementation (an algebraic tail) drives the face in a unit test, so nothing above it assumes e^{-G²}.
- S6c, the plan / build split and the (C) rules re-expressed.  Gate: `PredictSizes` identical, divisions for divisions, on the census
  decks (LiCoO₂ k222 DZVP, MnO, NaF, Si), and 0 movers above roundoff.
- S6d, the reports (Q2).
- Cost estimate: S6a half a day, S6b one day, S6c two days (most of it the ~40 α sites and their report rows).  No new physics.

*RULED (user 2026-12-23, relayed by the controller; each the recommended option):*
- Q1 "Separate face (Recommended)": `LocalPairSpectrum` is a new NON-hub qcBasisSet module, reached by an abstract-to-abstract
  cross-cast.  No tier-1 hub change.
- Q2 "Keep + add reach (Recommended)": the Gaussian implementation keeps writing `alphaMax` / `alphaMin`, and the basis-neutral
  reach keys in Ha go beside them.
- Q3 "Move to qcMesh (Recommended)": `PredictFFTGrid` and its sphere predicate move down to qcMesh.

*QUESTIONS for the user (through the controller), as put; answered above.*
- Q1, where the face hangs.  The design input says a NON-hub module reached by an abstract-to-abstract cross-cast from a block,
  like `GridResolution` today.  But `MakeResolution` is already on the `BasisSet` hub (`BasisSet.C:395`), reduced over blocks there.
  The alternative is to grow that hub method into `MakeLocalPairSpectrum()` returning a value-type reducer: a hub change.
  - Recommend: the cross-cast face, with the whole-basis reduction in a qcBasisSet free function over the blocks.  No hub change.
- Q2, the report keys `alphaMax` / `alphaMin` (`grids`, policy rows, the `[GPW basis]` console line).
  - Recommend: keep them, written by the Gaussian implementation into the caller's scope (the face gains
    `virtual void ReportShape() const`), and add the family-free `reachSharpest` / `reachDiffuse` in Ha beside them.  The GUI reads
    `grids`, so dropping a key is a binding-side change.
- Q3, `PredictFFTGrid` and the sphere predicate move from qcPlaneWave_BS to qcMesh.  `BuildGs` then calls qcMesh's predicate (one home).
  - Recommend: yes.  The alternative, the plan living in qcPlaneWave_BS, would put a localized-basis concept in the plane-wave library.

*Not in S6.*
- The separable kernel itself stays Gaussian: a B-spline family brings its own box walk.  The face makes the ladder, the routing rule,
  the screener and the audits family-free, not the kernel.
- S2 (V-PAIRLOOP-TOL-HOME) stays deferred.

**What it buys, honestly.**  Before land130's threading, the census tallies were worth about 340 s of a 1674 s run (side note).
After it, B is 26 s and LONG 23 s of a 490 s run, so the wall saving at 12 threads is about **40 s**.  The larger gains are:
- RAM: 18 orbital bases and their caches alive across a pilot round become one.
- No molecular-basis remakes.
- One place where every grid lives, so the next grid has an obvious home.

## 9. History: where grids have lived, and why each home did not stick

| when | home | commits | why it moved again |
|---|---|---|---|
| 2025-06 | the old mesh code, made into its own library `qcMesh` | 17a4e2094, 316e0909b | "structural" problems (array-of-structs data, interface-segregation violations, an integrator as a class): `doc/OldPlans/qcMesh1Design.md` |
| 2026-06-25 | each **fit basis** builds its own mesh (`Fit_IBS::SetMesh`) | c89dfaba3 (qcMesh1 310a70555) | every fit built a private mesh: the molecular A1 fit built a second mesh at the same recipe (`Records/MeshFactoryPlan.md` §4.2) |
| 2026-07-04 | the **Structure** virtual `CreateIntegrationMesh(mp)`, "a property of the GEOMETRY, not the basis" | e23bbb920, f0a759d68 | the recipe type rode three tier-1 hubs, and `qchem.Mesh` reached 507 of 830 TUs, so a recipe edit rebuilt nearly everything (MeshFactoryPlan §0, §6) |
| 2026-07-08 | the GPW density raster inside **`GPW_Evaluator`** (`DensityGrid()`), one ladder per k-block | cc123b3b6 | a k222 run "holds eight identical ladders", and three audits downcast to the concrete class to read it (`Records/CleanupHistory3.md:468`) |
| 2026-08-07 | Becke-vs-uniform chosen in the **cell** (`CreateIntegrationMesh(mp, ops)`), not in GPW_IBS | 599f8eee1 (R2.17) | "a BASIS deciding how a STRUCTURE builds its own mesh"; the SymOp type stayed crystal-specific |
| 2026-08-22 → 09-10 | the sampling engine: `XC_Quadrature` → `DensitySampler`, moved to qcChargeDensity | b5d5d363d, 42ff52371, c7272a229, bd11b9037 | landed by the library DAG ("settled the parked question before taste got a vote"); `LatchRoute` remains, the pairing "enforced ACROSS an ownership boundary" (`Records/CleanupHistory2.md:1372`) |
| 2026-11-03 | the ladder becomes **one per geometry point**, built in setup and handed to every block | 2e8ca42e3 (V-BS-RASTER 1a), b97128bb2 | it stuck, but the blocks still HOLD it: the fit grids come from `DensityGrid()` (D-GPWPAIR), and a new ladder still means a new basis (§3) |
| 2026-11-03 | the XC quadrature leaves the basis into `CrystalImposition`'s `XCMeshSource` + `MakeXCQuadrature` | 06e00e533 (V-BS-SYMMETRY S2) | lasted 19 days: `MakeXCQuadrature` was itself a hub signature and worked by cross-casting (MeshFactoryPlan §0.4, §4.1) |
| 2026-11-22 | **the factory**: `StructureMeshMaker<S>` / `MeshMaker`, a maker per geometry point; `CreateIntegrationMesh` leaves Structure | 35cd53fbf, 600d6e33b, 70fc2d4cb | STUCK (a recipe edit 507 → 214 TUs).  Ruling: "A MAKER BELONGS TO A GEOMETRY POINT, NOT TO THE SETUP" |
| 2026-12-01 | the solid's **registry of built point sets** `XCPointsFor` + retention policy, in the policy layer | 15b51f225, 7338761f6 (hub option B) | STUCK |
| 2026-12-11 | the molecular twin `MolecularXCShare` | 3d7e3ae5d | STUCK (TeF6 mesh builds 5 → 3) |

**The pattern.**
- Each time, a grid went to whoever needed it first: the fit basis, the geometry, the k-block, the crystal imposition.  Each turned out to
  be a CONSUMER.  Three kinds of evidence forced each move: duplicate builds (the A1 mesh twice, eight identical ladders, Φ held twice,
  the mesh built five times); casts to reach a grid someone else owned privately; and the rebuild blast of a recipe type riding hub
  imports.
- Until V-MESH-FACTORY, the recipe (policy) and the built object (data) were bundled together.  After that split, the XC points settled
  on "the geometry point's registry, matched by content, handed in", and that home has held for three weeks and two facades.
- **This note gives the raster the same home.**  The raster is the last grid still owned by a consumer: the GPW block, through the ladder
  it holds.

Not found: a record of a grid moved by the molecular mesh PILOT (its duplicate builds came from `CheckCoulombFit`, lane S 2026-12-11), and
`doc/OldPlans/qcMeshUpgradePlan.md` (cited by qcMesh1Design.md, not in the tree).

## 10. The user's answers (2026-12-21, relayed by the controller, verbatim) and what they rule

- **Q1** (the rule of §0.1 with §2's allowance): "1. Yes the sounds good."  RULED: a basis never builds, chooses or holds an integration
  grid; a fit may be CONSTRUCTED FROM a grid the policy layer hands it.
- **Q2** (the PW basis and its FFT raster): "2. I don't know, PlaneWave basis *is* a G ball.  That G ball happens to double as a raster.
  But it also defines the corresponding r grid."  The first reading (the PW basis keeps its r-grid as part of what it is) was CORRECTED by
  the user the same day: "the r grid is defined from the G ball, but that does not mean that the r grid should live in the basis set."
  RULED (controller's corrected reading): the PW basis owns its G-ball and may ANSWER what exact r-grid the ball determines, as a value.
  The r-grid OBJECT (points, FFT plans) lives in the per-point grid registry, built from that answer and matched by content.  There is no
  PW exception to the rule.  Code check and move: §1 and stage S3b.
- **Q3** (one `FitRecipe` on `Orbital_DFT_IBS`'s two fit factories and their `qchem.BasisSet` twins): "3. Yes".  APPROVED hub change.  S1's
  commit, and its `scripts/hub-interfaces.snapshot` regeneration, cite "3. Yes" (user, 2026-12-21).
- **Q4** (the raster fit carries its `CollocationRecipe` vs a recipe argument on the 3-centre faces): "4. You and lane S can decide".
  DECIDED: the fit carries it (§4).
- **Q5** (one point-level grid registry for the solid's `XCPointsFor`, the molecule's `MolecularXCShare` and the raster registry): "5.
  Sure.  DO you mean a static compile time class/Type registry, or a run time object registry."  ANSWER: a **RUN-TIME OBJECT registry**.
  It is one per geometry point, owned by the Calculation's point (the `Imp` of `{Solid,Molecule,Atom}Calculation`) in the policy layer.
  It holds BUILT grids and the fits made from them, matched by CONTENT (as `XCQuadratureDiffers` matches today), and it is retired with
  the point.  It is NOT a static or compile-time type registry: a process-wide one would be a mutable static (CLAUDE.md "a mutable static
  needs a careful justification"), which leaks between runs in one process (a geometry series, a test binary, the GUI session) and races
  under threads.  It is a separate OOD row once S3 lands.
