> Verbatim archive of CleanupCandidates v2 as of 2026-10-01 (RECORD, no open work).  Live successors: `doc/OOD-SOLID-Cleanup.md` and `doc/CleanCode.md`.  Row ids cited as `H3 <id>`; the v1 worklist is `CleanupHistory2.md`.

# Cleanup Candidates — the SOLID/OOD debt worklist (v2, rebuilt 2026-09-19)

**What this file is.**  The OOD debt in the abstract interfaces — faces that lie, casts that should be
types, axes that got fused — with the user's charter at the top and one short row per OPEN item below.
Tooling/build/hygiene debt is `doc/OpenWork.md` §3, not here; features are its §2.

**Where the history went.**  The v1 worklist (2026-08 → 2026-09-16, 3257 lines, ~70 closed rows) is
`doc/Records/CleanupHistory2.md` **verbatim** — every row below cites it by id (`H2 R1.0`), and every
closed row's full argument is there.  The earlier harvest (2026-08-07 → 09-15) is `doc/Records/CleanupHistory.md`.
Three conventions that were living here moved to `CLAUDE.md` Design (Get/Make; say why when loosening
encapsulation; name a capability query for what the client consumes).

**Rules.**  (1) A ✅ goes to `doc/Records/CleanupHistory2.md` the day it is written, with a one-line stub
here — or simply deleted from here, since the verbatim record already carries the row.  (2) Check the tree
before believing a row: on 2026-09-19 three "open" rows (D11, V2.1, the `Vxc_QuadraturePol` dead code) were
already closed by V1.37 and the occupation-policy work.  (3) A durable ruling becomes a `doc/Pins.md` pin;
the argument stays in the history.

Legend: ✅ done · ⛔ refuted/withdrawn · 🔶 design ruled, not built · ⏸ deliberately deferred · unmarked = open.

---

## High-level goals (user)

- I am mostly concerned about abstract interfaces.  These are what the client code for any module
  is supposed to see.  This project is an attempt (probably never been done before) to capture one
  set of high-level interfaces that support SCF electronic structure calculations for any
  structure: atoms, molecules and 3D lattices (also 1D polymers, 2D graphene), using any basis
  set.  In other words 95% of the high-level abstract interfaces (charge density, Hamiltonian,
  orbitals, wavefunction, SCF iterator, accelerators) should be structure neutral and basis-set
  neutral.  Even the basis set interfaces (qcBasisSet) are (were) structure neutral.
- I have so far identified 4 libraries that have a structure-neutral face with specific structure
  specializations:
  1. qcStructure: Structure has derived classes for Atom, Molecule, UnitCell.  Lattice_3D and
     ReciprocalLattice have no inheritance relation with Structure.
  2. qcSymmetry: separate folders for Atom/Molecule/Lattice_3D symmetry types.  Spin degrees of
     freedom are orthogonal to spatial symmetry ... but that only works for non-relativistic irreps.
  3. ElectronConfigurations: we need separate classes for non-aufbau (specific # of electrons per
     irrep) filling.  We also have separate classes for Atom, Molecule and Crystal aufbau filling
     ... can these be combined into one general aufbau filler?
  4. qcBasisSet -> qcAtom_BS, qcMolecule_BS, qcLattice_3D_BS
- With the introduction of lattice calculations some structure-specific classes have been creeping
  into the qcChargeDensity and qcHamiltonian libraries.  Also possibly into qcWaveFunction and
  qcOrbitals.  If we can find ways of getting these refactored back to more generic status, that
  would be a big win.

## SOLID principles

1. SRP: Single Responsibility Principle
   - This principle is more about concrete classes than it is about interfaces.
   - We have a group of classes called Evaluators that do the low-level work of evaluating all
     required integrals, op(r)/grad(r) and a couple of other minor things, for a particular basis
     function type.  These have multiple responsibilities but they are mostly built up through a
     network of mixins in order to achieve the end result.  The objective with the Evaluators is to
     have a well-defined list of functions you need to implement in order to have the framework
     just work for an SCF calculation.  So we are not trying to satisfy SOLID at this level of code.
   - Mixins are a very powerful technique for building up a final concrete class.  We can apply the
     SRP to the mixin components, but obviously it does not make sense for the final class.  It is
     by definition multi-responsibility.
2. OCP: Open Closed Principle
   - We are still in the R&D stages for this project so abstract interfaces will be modified.  We
     just need a good reason to do so.
   - For example if we extend a structure-neutral interface in order to get some Lattice_3D feature
     working, we need to ask the question: what does this change mean for atoms and molecules?
3. LSP: Liskov Substitution Principle
   - Virtual functions that default to some sort of "not implemented" behaviour violate the LSP.
4. ISP: Interface Segregation Principle
   - There is always an urge to add getters and setters.  For setters, always ask: is this
     something I can set at construction time?  For getters always ask: what are we going to do
     with the getter data?  Why not ask the owning class to do that task instead (maintain
     encapsulation).
   - I do not claim that all the abstract interfaces in qchem are truly segregated.  A good example
     is the irrep basis set interfaces.  They do three things:
     a. Deliver integral tables (interface mixin from multiple).
     b. Evaluate op(r) and grad(r) (interface mixin from VectorFunction<T>).
     c. Expose the irrep symmetry, as an abstract interface pointer.
   - a & b are built up from many mixin interfaces.  ISP?  I think so.
   - Any time our abstract interfaces get augmented, those new functions should be part of an
     existing responsibility, not introducing a new one.
5. DIP: Dependency Inversion Principle
   - This is possibly the most powerful concept, and often enables adherence to the previous 4
     principles.
   - This applies equally well for C++ classes, C++ modules (DAG enforced by compiler) and
     libraries (DAG enforced by linker).
   - Example: lib A depends on lib B.  B needs a way to send info to A.  Create an abstract
     interface AI (ha ha) in B; classes in A derive from B::AI; when instances of the A classes are
     passed to B (as an AI*), B can then call back into A.
   - src/ChargeDensity/ChargeDensity.C tStatic_CC, tDynamic_CC are a working example that the
     Hamiltonian library classes derive from and pass back into the ChargeDensity library.
   - As well as being a dependency inversion, this probably has a "Gang of Four" pattern name.
     (Claude: the closest GoF name is **Observer** — a callback interface owned by the lower layer;
     in modern terms simply a "callback interface".)

### A heuristic that earned its keep (2026-08-07 session)

**When a candidate "special case" turns out to be SIMPLER than the general case, it is not a special case
-- it is the general case with terms set to zero.  When it needs machinery the general case does not have,
it is real.**

Four times in one session the apparent asymmetry was an artifact of naming or placement, not physics:
- `InsertStandardTerms` -- the axis was never double/dcmplx; `Ham_PP` is `<double>` and was already on the
  other side.  The generalization extended FURTHER than the code assumed (R2.8).
- `Symmetry::SymOp` -- already generic; only its ADDRESS was crystal-specific (R2.17.3).
- `PW_Hartree` -- not "a Hartree term that also does electron-ion", just two terms wearing one name (R2.14).
- a site-adapted mesh for an ATOM -- looked like a degenerate case wanting a stub; is the EASIEST genuine
  case (one orbit, τ=0, A=I, no torus), so the implementation is three lines and correct (R2.17.3).

The control case, so this does not decay into "everything generalizes": **`PW_XC`'s seed exception is
REAL.**  A matrix-free density has no D, so ρ_DM=φᵀDφ does not exist -- no amount of zeroing produces it,
and it needed actual machinery (the route latch, R2.16).  That is what a true special case looks like.

Practical use: when an item asks "does this extend to all structure types?", write out what the candidate
exception would COST.  Cheaper than the general case ⇒ fold it in.  More expensive ⇒ it is genuinely
different, and the capability belongs on the types that have it (the `tSpinResolved_CD` idiom), NOT on the
base with a stub.

There are 6 other principles related to package cohesion and coupling.  My experience is that the
first 5 are the most commonly misunderstood and misapplied.

---

# Worklist (status-organized, 2026-08-05)

Legend:
- **READY** — claim verified against the tree; fix direction clear; executable without a design
  session.  (Correctness-adjacent items front-loaded.)
- **VERIFY** — needs a design discussion, a measurement, or a repro before acting.
- **DECIDED-ELSEWHERE** — the governing decision/record lives in another doc or pin; engage it
  there rather than relitigating here.
- **DONE** — kept for the record.

Per-item status markers (added 2026-08-06), so status is visible where you READ the item rather than
only in the LANDED section below:
- **✅ DONE `<sha>`** — landed and green on branch `solid-cleanup`.
- **⏳** — written and building, but not yet fully verified.
- **🔶** — the DESIGN is settled (usually by a user ruling) but no code has been written yet.
- unmarked — untouched.

---

## R — READY (correctness-adjacent first, then hygiene)

| id | what is open | next concrete action · record |
|---|---|---|
| **R1.0r** | **ρ is star-averaged under a BIGGER group than the k-mesh has.**  `DetectPointOps` hands the density the full crystal group while `FoldGrid` (KP-0, pin 13) folds only under the mesh-invariant ops; on an anisotropic mesh (Si 2×1×1: 2 ops vs 48) the SCF fixed point is not the one the sampling defines.  Not a count bug (a star-average is norm-preserving) — a JUDGEMENT: VASP/QE symmetrize under the INTERSECTION group | needs a ruling; cheap once decided — expose `FoldGrid`'s mesh-symmetry test as a `MeshSymmetryOps(N, shift, ops)` filter and intersect in `DetectPointOps`.  Γ-only and isotropic meshes unaffected · H2 R1.0r |
| **R1.0 (metric axis)** | **`FIT_SF_Ortho<T>` — separate the metric axis into faces, BOTH sides together** (specced 2026-08-23, not built; was OpenWork item 6).  `OverlapDiagonal()` sits on the metric-NEUTRAL face so `Fit_IBS` invents an answer in the wrong normalisation.  ⚠ ACCEPTANCE: must NOT become `if (dynamic_cast<FIT_SF_NonOrtho*>)…` — a type switch wearing a cast is worse than the bool.  Measured: all eight `isOrtho()` sites are asserts, zero live branches; narrowing a PARAMETER type is the sanctioned substitute; the fitter Factory's representation branch is NOT a metric branch and stays | move `OverlapDiagonal()` to `FIT_SF_Ortho<T>` (δ, PW derive it), `Fit_IBS` loses it outright, `OrthogonalFit(const FIT_SF_Ortho<T>&)`; mirror `FIT_CD_ABS::isOrtho()` in the same increment; no orthonormal marker face · H2 R1.0 "NEXT INCREMENT, SPECCED" |
| **R1.0 (step 2)** | ⏸ **Make atomic `op(r)` HONEST** (real Y_lm combinations) and retire `ImplicitAngular_IBS` — explicitly SCOPED OUT by the user (2026-08-22): step (1) removed the consumers, so the fake sits behind a face nobody calls | only if something needs it; settle first what `op(r)` returns per (i, m) given the spherical solver keeps m-degeneracy in the occupations · H2 R1.0 |
| **R1.0q** | ★★ **Standing target: every `Dynamic_HT` term on the `MatrixForward<T>`/`MatrixAdjoint<T>` pair** (user 2026-09-09).  Static terms are explicitly OUT (no D to push, no field to pull) — the same partition `RefreshForDensity` folds over.  ✅ **FIRST TERM DONE 2026-09-19 (`6f71e1a6`) — `FittedVee`, the molecular Coulomb-metric density fit, and it PROVES R1.0p by construction**: `DenseProjector3Integrator<T>` realises both halves over the basis's analytic \f$\langle ab|c\rangle\f$ tensor with no grid anywhere; `ConstrainedFF` is "actor 2" (one integrator per block, forward vended through the new `Fitting::DensityProjector` — the Coulomb-metric mirror of `ScalarProjector` — adjoint used in `Repulsion`); the J⁻¹ solve moved from the projection to the fitter; `FiniteIrrepCD::GetRepulsion3C` no longer touches `.dense`.  Bit-identical (every M_DFT iteration line), 4 unit gates, 885/885 | **NEXT:** `FittedVxc` (molecular XC) — harder, and INSTRUCTIVE: its forward is ρ at the fit basis's mesh points (a `DenseMatrixIntegrator` over the `Fit_IBS` mesh), the nonlinear functional sits between, the adjoint is the Gaussian overlap fit + `Overlap3C`.  ⚠ It hits `IrrepCD_Core<T>::ProjectOnto`'s hard-coded `Orbital_DFT_IBS<T,dcmplx>` and `ScalarProjector`'s `dcmplx`-only overloads: the TFit axis is fused into the density's projection route — V1.35's fusion one library down, and the reason V1.35 is a two-library campaign.  Do it after V1.34's ruling lands (below), not before.  Then `Vee_Hartree` + the quadrature XC terms (already on the sampler/projector; mostly naming), ✅ **+U BORN on it 2026-09-20 (`6aa8170d`)**: `LowdinProjector<TBlock>` is the pair, the density projects through `ScalarProjector`, the term keeps the adjoint · H2 R1.0q, R1.0p |
| **R1.0b** | **Shared-radial (SP/"L"-shell) support in the Gaussian94 reader** — the user's structural cure for the Cartesian-d s-contaminant rank deficiency (CP2K encodes it natively; MOLOPT shares one exponent set across s, p, d) | ⏸ BLOCKED on the flagged `PG_Cart::IrrepBasisSet` bug (the reader MERGES same-exponent shells across l — hence valgen's "keep exponents disjoint" rule).  Measure, don't assume: sharing exponents buys compactness, whether it buys conditioning is an experiment (`GPW_SCF.MnAtomInBoxDChannel`) · H2 R1.0b |
| **R1.0f** | The GUI will want \f$v_{xc}(r)\f$ and \f$\rho_{DM}-\rho_{fit}\f$; nothing in the tree evaluates a fitted field any more and the δ route cannot.  \f$v_{xc}\f$ is NOT a fit-basis question (evaluate ρ anywhere, apply the functional); for δ the residual is identically zero — the honest δ diagnostic is \f$\rho_{DM}\f$ vs the band-limited \f$\tilde\rho\f$ Hartree integrates | GUI-side, on demand; it must not come back disguised as `op(r)`; a δ expansion at arbitrary r is an INTERPOLATION problem and is owed a name that says so · H2 R1.0f |
| **§K + I.1** (from FittingCleanupPlan) | **§K** fit-{G} densification (`ProjectedScalar_G` sub-bullet overtaken; the densification itself remains) — UNBLOCKED, deferred by user ruling as anchor-moving (sprint S row A3).  **I.1 residual**: `GetEpsXc()=0.75*GetVxc()` base default (`ExchangeFunctional.C`) is exact for Dirac exchange only — a silent-wrong inherited default the day a GGA forgets to override | §K in the sprint window; I.1 with whatever touches the functionals first (GGA, OpenWork §2) · H2 header L60–75 |
| **BM(1)** | **`MeshParams::cellKind=Becke` alone gives a DEGREE-5 mesh** (struct defaults 30/1/5 vs `BeckeXCParams` 40/2/29) — cost a bogus 40 mHa "symmetry bug" (2026-09-07).  ⚠ `GPW_BECKE_L/NR/ALPHA` are consulted only for arguments `<0` | (c) make `cellKind` unsettable on its own so asking for Becke means asking for the recipe — the compile-time answer; (a)/(b) are the cheaper fallbacks · H2 "cellKind=Becke" |
| **R2.14** (remainder) | The two XC-term renames waited on V2.1: `Delta_XC → DeltaFittedVxc`, `PW_XC → PWFittedVxc` ("FittedVxc + WHICH fit basis"; PW is the binding requirement — the `G_FieldEvaluator` quadrature axis — not `isOrtho`) | ✅ OVERTAKEN by V1.37 (one term per operator; neither class exists).  Check the surviving names read as "FittedVxc + fit basis" and close · H2 R2.14 |
| **R2.18** (remainder) | ⏸ Encapsulation of the `Make*` family (public vs protected) — user: *"no strong policy … maybe the right policy will emerge as we refactor"* | deliberately open; the CLAUDE.md rule "say WHY at the declaration when loosening" is how the evidence accrues · H2 R2.18 |
| **R2.21** (remainder) | A `route` ctor argument to FORCE the ball route for an A/B (today `GPW_XCROUTE` only reports); needs a capability question on the neutral `Band_FT_IBS` face | when someone wants the A/B · H2 R2.21 |
| **R2.23** | The atomic Rk cache sizes by incremental `LMax` discovery + evict-on-register (`Cache4::Register`, `Rk::isSupported`); ERI4Rework §6's declare-ceiling / demand-grow fix never started | demand-grow (preferred): the basis declares its worst-case `sym_t` at registration, `Rk` grows monotonically, eviction deleted; atomic layer only; bit-identical; RAM is the only measurable · H2 R2.23 |
| **R2.24** | `qcSymmetry`'s directories are named for the SYSTEM (`Atom/Molecule/Lattice_3D`), not the GROUP (`O3/Point/Lattice`) they mirror (pin 14) | mechanical rename, one commit, when nothing is in flight in `src/Symmetry/` · H2 R2.24 |
| **`Vcorr_QuadraturePol` name** | `Vxc_QuadraturePol` is gone (V1.37); the survivor `Vcorr_QuadraturePol` (`PWTerms.C`, `Hamiltonians.C`) is no longer "the correlation half of a pair" — it is the spin-native XC term | rename (`Vxc_SpinNative` or whatever V1.37's family reads as); three files · H2 "Vxc_QuadraturePol is dead code" |
| **`MinVirial`** | ✅ CLOSED in passing 2026-09-19: the default is `1e30` "DEFAULT OFF" (`SCFParams.C:21`) — the 1e-13 comment/default clash V1.27 recorded is gone | — |

## V — VERIFY: design questions that need a ruling or a measurement

| id | what is open | next concrete action · record |
|---|---|---|
| **V1.35** ★★ | **`Dynamic`/`Static` and the BLOCK SCALAR are orthogonal axes and the term hierarchy has FUSED them**: `Dynamic_HT_RealBlock` is the mixed corner (block `double`, run `dcmplx`) given its own name, so every cross-axis capability is declared twice (R1.0h's two slot hooks).  Cure = the tree's own answer, a two-parameter template `tDynamic_HT<TBlock,TRun>` (as `Orbital_DFT_IBS<U,TFit>`), the `*_RealBlock` faces disappear — a diamond done correctly (CLAUDE.md).  ⛔ It is a TWO-LIBRARY campaign: the same fusion sits in `ChargeDensity::Dynamic_CC_RealBlock` and every density that implements it | **BEFORE IT, in order (ruled 2026-09-19):** (1) **R1.0q's first molecular term** — a term whose matrix comes off a block-scalar projector has a scalar-generic `MakeMatrix`, so its `MakeMatrixR` degenerates into a copy and V1.35 becomes a mechanical collapse; (2) **V1.34's ruling, shape 3** — V1.35 makes real blocks first-class instantiations, so `FitContraction<double,dcmplx>` must exist or V1.35 lands on a `bad_cast`; (3) ✅ **+U written SCALAR-GENERIC from day one — DONE 2026-09-20 (`6aa8170d`)**: `Hubbard_U` is one `template<class TBlock> MakeMatrixT` body, `MakeMatrix`/`MakeMatrixR` one line each, `LowdinProjector<TBlock>` the pair; its `PrepareSlots` is the two-base example the design note below describes.  THEN plan V1.35; do not start it as an increment.  Fingerprint and finish line: the **31 `*R`-suffixed methods** (`GetMatrixR`, `MakeMatrixR`…) across 12 files — they exist only because the corners are types; done = the suffixes are gone.  Design first: a term inheriting both instantiations writes one explicit `PrepareSlots` calling both bases (a compile error until it declares its two caches — a feature) · H2 V1.35, V1.35a |
| **V1.34** 🔶 | **The fitter's contraction face is templated but half-realised**: `FitContraction<U,TFit>` exists for two scalars, is realised for `<dcmplx,dcmplx>` only, and fails as a `bad_cast` mid-SCF in Release.  A face that lies | **RULED 2026-09-19: shape (3), compile-time** — a fitter exposes exactly the instantiations it defines, so a caller needing another one does not LINK; no askable-capability bool, no runtime cast.  V1.35 then makes `<double,dcmplx>` a real instantiation rather than a corner to discover.  Design note from R1.0q's first term: `ConstrainedFF` now carries a `static_assert(T==double)` naming its lineage — the same idea one step earlier · H2 V1.34 |
| **V1.27** (remainder) 🔶 | **`MolecularSCFIterator`/`SolidSCFIterator` are named for the STRUCTURE and discriminate on PP-ness + grid-ness** (user: all four {Molecular,Solid}×{PP,non-PP} will be needed; mixins).  The virial axis collapsed to a derived bool (`IsVirialValid()`, landed); what remains is the column set = a TRACE POLICY chosen from what the run IS (pseudised? variational? gapless?), not from the iterator's type; `MolecularSCFIterator` is an EMPTY subclass | a small `TraceColumns` value the facade supplies; sequence with whatever next touches the iterators (the MD `tSCFIterator` type in OpenWork §2 is a natural moment) · H2 V1.27 |
| **V1.24** (i)+(iii) | **GDM**: (i) `FDMax` reads as a step size but is the ENGAGEMENT gate on ‖[F′,D′]‖ — rename (`EngageBelowFD`) and consider an intensive norm; (iii) SOFT-DIRECTION preconditioning — the 1/(ε_a−ε_i) diagonal Hessian blows up along near-degenerate diffuse modes, and the landed precondition check only makes GDM DECLINE on a wrong occupation.  (ii) the fallback commit is ✅ | with the OT build (OpenWork §2 row OT) — same minimiser family, same seams · H2 V1.24 |
| **V1.22** | **Becke partition drop decisions are per-point and bit-sensitive**, so the site-adapted caller post-filters orbit-incomplete points; the free builder once kept a point whose AFM translation partner was tail-dropped.  Per-REPRESENTATIVE drop rule (angular dir × radial shell, applied to the whole orbit) removes the second fold pass + the filter — and is up to ~23× on the partition cost (98816 points, 4290 orbits) | sprint S row A2 (anchor-moving) · H2 V1.22 |
| **V1.1b** 🔶 | `Eee = 2·EeeFit − EeeFitFit` is DUNLAP-SPECIFIC (robust only under a COULOMB-metric fit); the overlap-metric seed path (`NumericCD`) is kept off the energy expression only by an accident of typing (`tDM_CD*` parameters).  ⚠ GPW's fit is NOT exact (Gaussian products have infinite bandwidth) — it is safe because it never uses the Dunlap form, not because ρ̃=ρ | name the invariant where it lives (the fitter/energy pair) and fold "which metric ⇒ which energy expression" into the metric face (R1.0 metric axis).  Awaiting the user's re-read of the paper · H2 V1.1b |
| **V1.3** (remainder) | the QUADRATURE-TERM face — `FittedEpsXc`/`FittedVxc` simplification (the second list of the original item) | ✅ likely OVERTAKEN by V1.37 (no `FittedEpsXc`/`itsEpsFitter` in the tree); verify the molecular term samples ρ once for both \f$v_{xc}\f$ and \f$\epsilon_{xc}\f$ (the R1.0 ruling) and close · H2 V1.3 |
| **V1.19** (remainder) | ⏸ the seed's flip-group sub-cell duplication — removing it needs a per-SITE form-factor overload on the basis face, which the pseudo-wall pin (CLAUDE.md, Pins 9) weighs against; the seed's ONE remaining concrete-`Atom` consumer | deliberate; revisit only if a second consumer wants per-site form factors · H2 V1.19 |
| **V1.29** (remainder) | the Hessian-based magnetic-ORDER DISCOVERY loop (Davidson on the stability matrix per non-symmetric irrep block) — unbuilt, not needed for MnO whose order is imposed | = the SSB-descent feature (OpenWork §2); on a material whose order is unknown · H2 V1.29 |
| **V1.38** ⏸ | The Point spec in the core + one thin IBS class per (G, engine) — the molecular tier's evaluator-injection sequel; 2–4 sessions, bit-identical.  STASHED by agreement | triggers: a second Gaussian engine needing the lattice role; the NAO family; a fourth hand-written `PG_*::Orbital_IBS`; or the `LatticeSum1E` ISP split landing (which goes FIRST) · H2 V1.38 |
| **V1.40** | **`Hamiltonian::ManifoldSymmetry` is three-quarters group theory living in qcHamiltonian** (user, 2026-09-21, on reading `Hubbard.C`).  What it does with no Hubbard concept in sight: decompose a finite orthogonal matrix rep into irreps by CLUSTERING (character vectors, no table — the molecular tables are abelian-only, and this gives 3-D/2-D irreps for free), build isotypic projectors (scale from Tr A²/Tr A, complex-type-safe), BRANCH a subgroup's irreps against a parent's (\f$\dim=\mathrm{Tr}\,P_kP_p\f$), name a vector by dominant isotypic weight, and rotate a degenerate eigen-cluster onto the projectors.  Only three things are Hubbard's: the word "U slot", `WriteSlots(U, Uirrep)`, and `DudarevInEigenbasis` (already a free function).  `Rep(AoShells, ops)` is qcSymmetry's too — it is `BuildOperationRep` for one site with no permutation.  Two clients are already waiting in qcSymmetry: the site-adapted meshes (non-abelian site irreps) and the I4 lattice SALC over the spherical view (a rep → irreps decomposition is exactly what it lacks).  ⚠ **The one real obstacle: qcSymmetry is LAPACK-free by design** (`SphericalRep.C`, links only qcMath+qcCommon) and the clustering needs a symmetric eigensolver (`blazem::eigen`) | **Not now — let the +U work finish and settle first (increments 3–4 will exercise it).**  Then: split `ManifoldSymmetry` into `Symmetry::IsotypicDecomposition` (rep → irreps, projectors, branching, labelling; the qcSymmetry half) and a thin Hubbard `SlotTable` over it (slot order, U per slot, the printed table); **LAPACK question RULED 2026-09-21 (user): "fair game for any library that needs it … a totally harmless dependency"** — qcSymmetry takes `blazem::eigen` directly; no injection, and the `SphericalRep.C` "LAPACK-free" remark is a note about the past, not a constraint.  Gates move with it (`UTHamiltonian ManifoldSymmetry.*` → `UTSymmetry`); the MnO slot table `{7,14,14}` and the O_h characters are the bit-for-bit finish line · H2 V1.40 |
| **V1.39** | **The SUM OF MATRICES could be the MATRIX OF THE SUM**: terms sharing a quadrature hand back finished matrices and each pays its own gather; a term could contribute its FIELD to a shared quadrature that gathers once.  Expressing that without destroying the term seam is the work | not urgent; live when a third grid-shared term (GGA's gradient terms; NOT +U, a matrix-space term) arrives.  Do not paper over it with a cache · H2 V1.39 |
| **V4.1 / V4.2** (watch triggers) | `CollocMemo` dual duty (replay memo + adjoint D-screen, different lifetimes) — split at a THIRD consumer.  `SolveSPD`/NNLS module-private in `SymmetrizeMesh.C` — promote to qcMath at a SECOND consumer (Blaze has no NNLS) | act when the trigger appears · H2 V4 |

## D — decided elsewhere / structural debt awaiting its campaign

| id | what is open | next concrete action · record |
|---|---|---|
| **D-BASIS-PP** | ⛔ **Nothing checks the BASIS against the PSEUDOPOTENTIAL.**  A run declares its PP variant via `SolidCalcOptions::species` (`{"Li",3}`) but a `.bsd` block is keyed by ELEMENT alone, so a q3 run can silently be handed the q1 block — a basis validated for a one-electron valence describing three, with no diagnostic anywhere.  Latent today only because every element in `valence_lowq_*` happens to be the variant its runs use | found 2026-09-23 while minting the Li bases (`doc/HubbardUPlan.md` §5a.2).  The `.bsd` headers are already rich; add a machine-readable per-element provenance line (invisible to a Gaussian94 reader) and have the factory assert each block's q against the declared valence, THROWing on a mismatch.  Sibling of D-SEED1; goes live the moment `valence_semicore.bsd` exists |
| **D-SEED1** | **The atomic seed library is keyed by (Z, functional) but must distinguish (Z, functional, **q**)** — `FindAtomicEntry` with `Nval<0` returns the FIRST matching entry, and `IonicSADTargets` calls it that way to read the neutral valence count.  So "which entry is the neutral one" is decided by FILE ORDER and stated nowhere: it is correct today only because every ion happens to be appended after its neutral.  ⛔ Li makes it genuinely ambiguous — q1 neutral is 1 electron, q3 neutral is 3, both are "neutral Li" — so the q1-vs-q3 discriminator (`doc/HubbardUPlan.md`) cannot A/B the seed until this is keyed properly | found 2026-09-23 while minting the Li basis.  Either key the lookup on the PP variant the caller already knows (`SolidCalcOptions::species` carries q), or make an ambiguous match THROW rather than pick — `throw` is a marker.  A silent first-match on a physics input is how a wrong number gets banked |
| **D9** | **The ρ̃ mixer FUSES the preconditioner with the extrapolator** (`PulayMixer` owns both the Kerker filter and the history; `PolarizedDensityMixer` is a `tDensityMixer` rather than a filter stage).  End state = `residual → per-channel preconditioner → ONE joint extrapolator` — the VASP/QE/CP2K architecture, and the shape N3 (charge vs spin channels) and the non-collinear 2×2 spin density need | ★ lands WITH N3 / +U (OpenWork §1 step 5.2); makes Broyden a drop-in beside Pulay.  Re-measure run 11's (ρ,m) verdict when it lands (it was refuted at `PulayDepth=0`, i.e. with no extrapolator to shape) · H2 D9 |
| **D12** | **`GPW_Evaluator::Eval` truncates by RADIUS, not by MAGNITUDE** — one global `itsMaxReach` from the most diffuse exponent + a geometric `BuildImages` bound that has already been patched once (oblique MnO cell).  A **pin 1 violation** in an evaluator whose analytic lattice sums already screen per pair on magnitude and REPORT the reach | screen each (function, image) term on its own magnitude, per pair like the analytic path; the radius becomes a reported consequence.  Refuted as the MnO sublattice cause — this is the design debt on its own · H2 D12 |
| **D13** | **Single-species `HGH_LocalPotential`/`HGH_SeparablePotential` silently IGNORE their `int Z`** — the foot-gun that manufactured the retracted "V_long sharp-field defect" (a Mn q7 field integrated at the O site).  Production is safe (`MultiSpecies_*` routers); hand-written probes are not | compile-time-over-runtime: drop `Z` from the single-species concrete API and let ONLY `MultiSpecies_*` model the Z-dispatching face (or store `itsZ` and throw on mismatch) · H2 D13 |
| **D10** | **`DisplayEigen` builds rows and renders in ONE pass, so nothing is assertable** — three real bugs found by reading logs (dropped doubly-empty levels; `setprecision(0)` on 0.996; an absent channel's ε filled from the other, which manufactured MnO's spin-up "hole").  Deeper: rows are paired by `(n, sym)` but `n` indexes a DEGENERATE GROUP that differs between channels once ε↑≠ε↓ | extract the row build as a pure function of the two `EnergyLevels`, pair by energy/character; then each bug is a unit test · H2 D10 |
| **D4** | **The basis carries the run's SYMMETRY POLICY** (`GetReciprocalPointOps`/`GetDetectedReciprocalOps` on `tBasisSet`, `SetSymmetryOps` on the GPW evaluator, `imposeSymmetry` per factory) — 9 sites | collapses to consumers reading ONE `SymmetryPolicy` context when `SymmetryUpgradePlan.md` §3's object is plumbed; the per-factory bool dies · H2 D4 |
| **D3** | `FIT_SF_ABS::SymmetrizeRaster` — a symmetry op on a fit-basis face (SRP); 3 sites | removable once a τ-acting DIRECT-raster fold variant of `FoldGrid` exists: precompute, ctor-inject into `tComposite_CD`, delete the virtual · H2 D3 |
| **D5** | Becke `MeshParams` ergonomics under `imposeSymmetry`: `mp.angular` silently REPLACED by the site-adapted rule; an unachievable L for a low-symmetry site is a bare assert | with the `SymmetryPolicy`/facade pass: auto-resolve, warn on scheme override, a real error on exhaustion (the degree-typed half landed as R2.15) · H2 D5 |
| **D2** | "Why is a `FourierCD` different from a `tChargeDensity`?" — governed by pin 6 (no "Fourier" in abstract faces).  `FourierDensity` is a cross-cast MIXIN; the seeds (`NumericCD`/`SeedCD`/`PolarizedSeedCD`) are a third leg beside `DM_CD`/`FittedCD` | decide with the metric face (R1.0) and V1.1b — the seeds' overlap-metric fit is the same boundary · H2 D2 |
| **D11** | ✅ CLOSED 2026-09-19 (verified): the occupation policy is passed at CONSTRUCTION and the seed fill runs on its explicit default state (`SCFIterator.C:222`) — the ordering defect is gone | — |
| **V2.1** | ✅ OVERTAKEN by V1.37 (one spin-native XC term per operator; `Delta_XC*` gone).  Its DURABLE part is a ruling for the non-collinear future: **represent spin as SU(2)/matrix, not SO(3)/direction** — real diagonals + ONE complex off-diagonal (4 real DOF = (n, m)); the collinear tier is the diagonal case; symmetry acts as \f$U\rho U^\dagger\f$ and COMPOSES; do not let a `Spin` label leak into an XC functional's contract as a permanent parameter | ruling kept here until non-collinear work starts, then a pin · H2 V2.1 |

## Rulings that live in this file's history and are cited from code

`R1.0` (a fit basis provides the integrals to do the fit, and integrals over ITSELF, nothing else; house
names `Overlap`/`Charge`/`Repulsion`; a value table has no business in an interface; nobody holds both
halves of a forward/adjoint pair — build one object, hand each client its half), `R1.0h` (the per-iteration
scope object DECLINED), `R1.0j` (the density↔operator seam is not "XC" and not "quadrature"; `LatchRoute` is
not redundant; the exch/corr one-collocation sharing is worth 4.8 s/iteration on NaF — never push ρ back
into the terms), `R2.5b` (`throw` is a marker), `V1.20` (`.Internal.` = the FAMILY boundary), `V1.37`
(Pol/UnPol are imposed subgroups).  Read them in `doc/Records/CleanupHistory2.md` by id.

## 2026-10-02 — D-BANNER, D-LOWRANK closed
- **D-BANNER ✅**: the solid banner (`SolidCalculation.C` EmitSCFBanner) already named Kerker + Pulay; the remaining defect was the JSON report's `scf.standard.mixer` tag in `Calculation.C` (`Pul` hid Kerker).  Now `Lin`/`Ker`/`Lin+Pul`/`Ker+Pul`.  M_Calculation 12/12.
- **D-LOWRANK ✅**: `IrrepCD.C` low-rank-D doc now qualifies the "rank same from tol 1e-6 to 1e-12" claim as kT=0 only.  (Making pivoted-Cholesky failure loud was already pin 21 territory; not re-opened.)
- **D-LOWRANK (loud half) ✅**: `LowRankFactor` (`IrrepCD.C`) now prints `[DM factor] WARNING` (first 5 per run) when D fails the PSD/trace guard; the exact full-rank route was already the fallback.  D-BANNER's "linear fallback prints no mixer line" was already stale (solid banner says LINEAR D-mixing).  Full `ctest -j8`: 982/983, only the known D-FLAKE timing test (`M_PG_BoxWalk.WhereTheContractionSpendsItsTime`) failed.
- **D-FLAKE ✅**: `M_PG_BoxWalk.WhereTheContractionSpendsItsTime` failed the sweep at 27% vs a 25% bound (quiet box ~16%).  Fix = the no-cry-wolf recipe, written into the test: ratio of back-to-back timings, THREAD CPU time (not wall), MIN of trials (noise is one-sided), retry the failing row with 15 trials before failing.  12 concurrent copies pass, no retry fired.
- **`Vcorr_QuadraturePol` name ✅ (stale row)**: the class is already `Vxc_Quadrature` (V1.37 merged the family); only a stale comment in `Hamiltonians.C` still named the old pair — fixed.
- **D-SKCOND ✅**: a facade run with no report open now prints one `[basis cond]` line (worst min-eig S, worst cond(S), owning k-blocks) via `PrintGpwConditioning`; with a report open the per-irrep rows (`basis.perIrrep`) already carried it.  Full ctest -j8 983/983.
- **D-CUBE0 ✅**: instead of a recurring `GPW_CONTRACT_CUBE=0` sweep, `NR_Evaluator::ContractCubeOverride()` (test hook) + `M_TransitionCollocation.WalkAndContractionRoutesAgree` run the production CollocateDensity/IntegratePotential on both routes in one process (agree to ~1e-14, gate 1e-10).  The env sweep also passed 983/983 on 2026-10-02.
- **D-MAKEWATER ✅**: the five integration tests (M_DFT, M_Sym, M_Response, M_Calculation, M_HF_U) now use `Materials::GetMolecule("H2O")`.  The two BasisSet unit tests keep their own geometry (Å, different).
- **D-STRUCTDATA step 1 ✅ (2026-10-02)**: new `qchem.StructureData` module in qcStructure (`GetMolecule`/`GetCell`/`KindOf`/`CellNames`/`MoleculeNames`/`AtomInBox`/`DimerInBox`; concrete return types, kind mismatch throws); data files moved to `src/Structure/Data/` (macro `STRUCTURE_DATA_PATH`); `Materials` (Calculation) now wraps it and adds only the valence counts; `Materials::GetMolecule` removed, 5 integration tests + the two BasisSet unit tests (`M_LibCint`, `M_MEvaluator`, now on the shared bohr water) use it; 4 new `UTStructure` tests.  ctest 988/988.  Step 2 (PP data → own file, + D-SEED1, D-BASIS-PP) stays in the tracker.
- **D-LONG ✅ (2026-10-02)**: budget 60 s CPU (user).  `qchem_discover_tests` (root CMakeLists) discovers a test whose name ENDS in `_Long` in a second pass labelled `long`: sweep = `ctest -j8 -LE long` (987/987), long tier = `ctest -j3 -L long` (3/3, 377 s wall): `GPW_MnO.Γ_Shub_Pol_Smear_Anchor_Long` and `Γ_U_Shub_Pol_Smear_CP2K_Long` (were DISABLED_, now run), `ResponsePolarizability.GPW_Si_k211_U2_FrozenChi_eqFiniteDifferenceLRT_Long` (191 s under -j8).  `scripts/testgrid` treats `_Long` as a suffix.  Pre-existing testgrid violations (+U seed tokens ACBN0/Atomic3p, not axis tokens) are unrelated and still open.
- **D-NAFGRID ✅ (2026-10-02)**: ported to the facade: `GPW_NaF.Γ_Imp_eqColdStart` (coarse Ecut=40 alias-free -> `SolidCalculation::Restart` onto the auto fine grid lands E=-24.43040 == the cold fine run to 1e-4; 12 iterations vs the cold run's 21; coarse stage -24.43245, 17 iters) and `GPW_NaF.Γ_Imp_eqExactResume` (same-grid restart: E reproduced to 6e-9; first iterate bounded at 1e-3 -- it is 1.3e-4 off, an OpenWork §3 row).  ~33 s total (not `_Long`).  The raw-iterator `DISABLED_Γ_GridContinuation` is deleted.
- **D-SEED1 ⛔→partly ✅ (2026-10-02)**: the NEUTRAL ambiguity already threw (9f926e37, 2026-09-23); an EXPLICIT `Nval` was still first-match-wins (Li q3's +2 ion and q1's neutral both hold 1 electron) -- it now throws too, with a fixture-library unit test (`AtomicDensity.AmbiguousPseudopotentialVariantThrowsInsteadOfPickingTheFirst`).  Remainder (key the request on q) is in D-STRUCTDATA step 2.
- **D10 (build/render split) ✅ (2026-10-02)**: `PolarizedEigenRows`/`UnpolarizedEigenRows`/`OccupationCell` in new module `qchem.WaveFunction.EigenRows` (qcWaveFunction); `tCompositeWF::DisplayEigen*` only draws; `EnergyLevel` gained a value ctor for tests; new exe `UTWaveFunction` (7 tests, in the `allTests` DEPENDS list).  Rendered tables verified unchanged (NaF unpolarized byte-identical; polarized water shape unchanged).  Pairing-by-energy stays open in CleanCode.
- **D-TESTER ✅ stale (2026-10-02, user)**: `QchemTester` is long gone (only "migrated off" comments remain) and the symmetry-naming cleanup is done.  The one live fragment, `MolecularSym_EC` (a stop-gap per-irrep occupation EC for the first symmetric-HF test), was DEAD CODE -- no module imports `qchem.ElectronConfiguration.MolecularSym` -- so it was deleted rather than renamed to `FixedIrrepOcc_EC`.  D-RUNDATA renamed D-CLOUD (archive account is the only remainder).
- **D-THREADS (partly ✅, 2026-10-02)**: single reader of `GPW_OMP_THREADS` in qchem.Parallel + truthful `ThreadSummary()` on the banner + 2 unit tests; ctest 999/999.  Rename to QCHEM_OPENMP_THREADS, `=0` => physical cores (proposed), the omp audit and the `ps -L` check remain in CleanCode.
- **D-THREADS rename + unification ✅ (2026-10-02)**: `QCHEM_OPENMP_THREADS` (0 = physical cores; unset = serial everywhere, Becke build included; `GPW_OMP_THREADS` alias); ctest 1000/1000, 150 s (was 136 s).  BLAS fold-in, omp audit, ps -L check remain in CleanCode.
- **D-THREADS ✅ closed (2026-10-03)**: omp audit (12 regions, all via WorkerThreads), measured CPU/wall for default / OMP auto / BLAS=4 on NaF, BLAS+LAPACK confirmed OpenBLAS-pthread; BLAS deliberately NOT folded into the one knob (nesting), banner warns on BLAS>1 with OpenMP>1.  Long-term remainder = V-CALCNET.
- **D5 ✅ (2026-10-21, anchor-moving batch)**: under `imposeSymmetry` the Becke angular request is resolved and SAID -- a stated
  scheme (Lebedev / GaussLegendre) replaced by the site-adapted invariant rule now prints a one-time `[Becke grid] ⚠` warning
  (it was silent); an unset degree (<= 0) takes the calibrated 29 (`BeckeXCParams`); `MakeInvariantAngularMesh`'s seed-pool
  exhaustion is a `runtime_error` naming the way out (it was a bare `assert`, compiled out in Release, which returned an EMPTY
  mesh).  Gate `UTStructure InvariantAngularMesh.ExhaustedSeedPoolThrows` (every seed direction on the avoid list).  Sweep vs
  batch item 1: 1052/1052, nothing moved.
- **V1.22 ✅ (2026-10-21, anchor-moving batch)**: `MakePeriodicBeckeMesh(..., angPerAtom, repOf)` partitions ONE atom per orbit
  and gives every member the representative's keep decision and weight point for point (a member's angular set is the
  representative's rotated by the orbit op, index for index, and the Becke partition is invariant under that space-group op).
  The imposed mesh is orbit-consistent BY CONSTRUCTION, so the post-filter (a second full orbit fold over the pre-filter points,
  dropping orbit-incomplete "eps-borderline" points) is gone, and the partition cost drops by ~|orbit| (`BeckeMesh` /
  `InvariantAngularMesh.SupercellBeckeGridIsThePrimitiveGridReplicated` 34.9 s → 2.7 s under load).  MEASURED vs batch D5:
  1052/1052 + long 4/4; `GPW_O2Box.Γ_Imp_M3_eqFinite` −7.2e-5 Ha -- the old filter dropped 456 points there, NOT eps-borderline
  ones (the box-vs-finite gap went 0.02618 → 0.02611 Ha, i.e. toward the finite molecule); every other move ≤ 1e-7 Ha (MnO
  `_Long` anchors 5e-8; `GPW_Na2Box...OrderLostThrows` 165 → 159 iterations).  The FREE builder still decides per point (no
  orbit information there): the AFM translation-partner asymmetry noted in the item stands for unimposed runs.
- **D12 ✅ (2026-10-21, anchor-moving batch; pin 1)**: `GPW_Evaluator`'s pointwise `Eval`/`EvalGradient` charged ONE reach
  (the basis' most diffuse exponent) to every function, over an image list from a cell-shape formula already patched once
  (`max(2·reach+2·maxEdge, reach+2·cellRad)`, the oblique-MnO under-enumeration).  Now each orbital CENTRE carries its own
  ε reach sqrt(−ln 1e-10/α_min(centre)) (from `AoShellSource`), an image enters iff some centre's reach covers r−R
  (`ImageReaches`), and the list is exactly what that test can accept for r in the cell, |R| ≤ cellRad + max_A(|A−ctr| +
  reach_A) -- the triangle inequality, no shape formula.  The mesh-quadrature KB fallback (non-Gaussian projector models)
  used the ORBITAL list for PROJECTOR images; it now enumerates |R| ≤ rad + r_β + |τ_a − ctr| itself.  (`EvalMany`, the
  1E sums and the analytic KB already ran the seam's per-pair ε series; untouched.)  MEASURED vs V1.22: 1052/1052 + long 4/4,
  NOTHING moved at 1e-10 Ha; per-test time summed 1913 → 1025 s (median 0.55× on tests > 2 s: fewer images).
- **D-FERMI-DEFAULT ✅ (2026-10-21, anchor-moving batch; user ruling 2026-10-05)**: `SolidCalcOptions::globalFermi` (default false =
  per-k μ) became `perKFermiLevels` (default false = ONE μ across the k-mesh for a smeared run; kT = 0 keeps every block's
  prescribed integer count either way).  The deck key `globalFermi` is RETIRED with a pointed error (never re-read with the
  opposite default); the q-mesh-response pre-flight now refuses `perKFermiLevels` with smearing; `Reference::Gap`'s message names
  the new key; the SrVO3 campaign deck and the Al/Na tests lost their now-default `globalFermi: true`.  FOUND by the flip: under a
  pooled (global-μ) partition `Crystal_EC::GetN` is the reservoir TOTAL, but the kT = 0 per-block fill and the accelerator's
  per-block occupied count asked it too -- so an IMPOSED (IBZ, star > 1) global-μ run at kT = 0 under-filled every multi-star
  block (GPW_Si.k222{,s}_Imp_CP2K / k222_Becke_Imp_eqFree −0.55 Ha).  Fix: `ElectronConfiguration::PrescribedBlockN` (default
  `GetN`; Crystal_EC: star × per-cell count in either mode), used by those two per-block paths.  MEASURED vs D12: 1052/1052 +
  long 4/4; moved: the two smeared Si k222 SolidState tests −2.26 mHa (one μ lowers kT 0.02 Si), and iteration counts only on the
  Al/Na global-μ anchors (energies unchanged) -- no banked smeared anchor ran per-k μ on a multi-k mesh, so nothing to re-judge.
- **D-MINDRHO ✅ (2026-10-22, anchor-moving batch; user chose "option A")**: the density convergence gate is ONE intensive
  measure, `SCFParams::MinΔρPerElectron` = ∫|ρ_out − ρ_in| d³r / N -- the fraction of the electrons the step would still
  move -- computed ONCE in the SCF iterator on the run's own real-space quadrature: `tHamiltonian::RealSpaceL1Distance` (the
  XC term's cached sampler, per spin channel for a polarized run; ~1 % of an SCF by the ledger, NaF 0.14 s of 13.3 s), else a
  mesh built once from a copy of the structure (HF / 1-electron; zero-weight nodes skipped -- the atom mesh's r = 0 node is
  0/0 for a u(r)/r B-spline basis -- any other non-finite sample throws).  LIKE FOR LIKE: a field mixer (Kerker/Pulay,
  polarized composite) hands over BOTH its fields presented alike (`tDensityMixer::ResidualDensities`, no N4 correction);
  comparing its Fock presentation with the raw ρ[D] measured the G-ball truncation (2 % of the electrons on Si), not the
  distance to the fixed point.  The mixer's own number and the linear re-damp's are no longer the gate; `Measure::MaxΔD`
  (CP2K's EPS_SCF) stays as the explicit parity option.  `MinΔρ` / deck `minDeltaRho` / measure `MixerResidual` RETIRED (the
  deck refuses the old key: never re-read with a new meaning).  CALIBRATION (all 361 SCF runs of the suite, both measures
  logged): median new/old 0.7 for linear mixing (305 runs) -- ~faithful -- but 49-121x for pure Kerker/Pulay: those runs had
  "converged" with ~2 % of the electrons still moving.  So the RE-PIN kept the NUMBERS and changed the meaning.  MEASURED vs
  D-FERMI: 1052/1052 + long 4/4 after two fixes; the Kerker Si anchors (`GPW_Si.Γ_Becke_Imp_Kerker{,_CuspDeficit}_CP2K`,
  `Γ{,_U}_Imp_Pol_Kerker_eqUnpol`) now converge for real, 5 → 19 / 10 → 38 iterations, energies −4.4e-5 Ha (how far the old
  stop was from the fixed point); linear runs mostly save an iteration (µHa moves).  RE-JUDGED: `GPW_Al.Γ_Imp_Stalls` claimed
  integer aufbau "cannot converge" the degenerate 3p -- an artifact of the D-based measure (D rotates inside the manifold).
  An imposed run star-averages the field, which is stationary: it converges (11 iterations, −1.9212152, 6.5e-5 below the
  annealed anchor's internal energy) -- now `GPW_Al.Γ_Imp_Converges`.  ⚠ pybind/qchem_bridge.cpp builds SCFParams
  POSITIONALLY ({maxiter, 1e-4, ...}): it compiles, but its 1e-4 now means 1e-4 electrons per electron -- FLAGGED for the
  binding owner, not edited.
  FeS₂ FD rerun (the user's check, 2026-10-22): χ_FD −3.98893 vs χ_LR −3.98723 (+0.04 %, was −1.3 %), CP2K FD −3.98992 -- the gap is
  closed; credit between this gate and the carried-density refill not separated.

## C0 tracker sweep (2026-10-29): closed rows moved verbatim from `doc/CleanCode.md`

| id | what | record |
|---|---|---|
| **D-THREADS** ✅ (2026-10-02/03) | ONE knob `QCHEM_OPENMP_THREADS` (old `GPW_OMP_THREADS` = deprecated alias) with ONE rule for every region (unset ⇒ 1, `0` ⇒ physical cores, N ⇒ N); all reads in `qchem.Parallel`, effective state on the banner.  AUDIT done: all 12 `#pragma omp parallel` regions take `num_threads` from `WorkerThreads()` (directly or via `PairThreads()`); no `omp_set_num_threads`/`std::thread`.  VERIFIED (NaF `Γ_Imp_Anchor`): default CPU 106% (serial; the 16 OS threads are OpenBLAS's idle pool); `QCHEM_OPENMP_THREADS=0` (8) wall 19.5→9.3 s, CPU 245%; `QCHEM_BLAS_THREADS=4` CPU 178% with NO wall gain.  BLAS and LAPACK are both OpenBLAS-pthread (`liblapack.so.3`/`libblas.so.3` resolve into `openblas-pthread/`; no reference LAPACK).  RULED: BLAS is NOT folded into the one knob -- it stays `QCHEM_BLAS_THREADS` (default 1), because N BLAS threads inside each of N OpenMP threads is the measured net-loss nesting; the banner WARNS if both are >1.  Only the long-term item remains: carry the count in a run-options value rather than a process-wide env read — that is `OOD-SOLID-Cleanup.md` V-CALCNET | none · `src/Common/Parallel.C` |
| ✅ D-MINDRHO | DONE 2026-10-22 (anchor batch, option A): ONE gate, `MinΔρPerElectron` = ∫|ρ_out−ρ_in|/N on the run's quadrature (deck `minDeltaRhoPerElectron`; `MinΔρ` / `minDeltaRho` retired).  FeS₂'s FD-vs-LR 1.3 % gap CLOSED under it (+0.04 %; `Records/HubbardUHistory.md` A7 cross-code gate) | `Records/CleanupHistory3.md` |
| ✅ D5 | DONE 2026-10-21 (anchor batch): imposed Becke warns on the scheme override, resolves an unset degree to 29, and an exhausted seed pool THROWS; moved nothing | `Records/CleanupHistory3.md` |
| ✅ V1.22 | DONE 2026-10-21 (anchor batch): one Becke partition per ATOM ORBIT, copied to members point for point; post-filter fold deleted.  O2Box −7.2e-5 Ha (456 points no longer dropped), the rest ≤ 1e-7 | `Records/CleanupHistory3.md` |
| ✅ D12 | DONE 2026-10-21 (anchor batch): per-centre ε reach + triangle-inequality image list (no cell-shape formula); the mesh-KB fallback enumerates its projector's own support; nothing moved at 1e-10, per-test time −45 % | `Records/CleanupHistory3.md` |
| ✅ D-FERMI-DEFAULT | DONE 2026-10-21 (anchor batch): `SolidCalcOptions::perKFermiLevels` (default false = ONE μ across k; `globalFermi` retired, the deck refuses it); `ElectronConfiguration::PrescribedBlockN` fixes the kT = 0 per-block fill of an IBZ (star > 1) block under a pooled partition | `Records/CleanupHistory3.md` |

## C4 (2026-10-30): rows closed or narrowed by the V-CALCNET migration steps 1–5 (lane-b; landed on main as e9955ebf, 20873b21)

Option D of `doc/CalcNetworkReview.md` (user ruling Q1): `qcPseudopotential` reads `src/Pseudopotential/Data/pseudopotentials.json`
into a `PseudopotentialSet` value; the run setup chooses ONE set; the Hamiltonian factory, the seed (`SeedKey`: functional + q per Z),
the Deck basis check (`CheckPPProvenance` against the `.bsd` `PP-PROVENANCE` line), the sharpness gather and the state fingerprint
(`pp.set` REFUSE) are handed it.  Gates: serial short 0 moved of 1124 vs main-87493dd9, long 0 of 8.

| id | what | record |
|---|---|---|
| ✅ D-BASIS-PP | DONE 2026-10-30 (C4 step 4): `.bsd` preamble line `PP-PROVENANCE El=q ...` (before the first lone `!`, invisible to the Gaussian94 reader); `CheckPPProvenance` THROWS naming file, element and both q; valgen writes it; the Deck checks the resolved set; the 7 shipped `valence_lowq*.bsd` are tagged (Cr/Co/Cu/K untagged = accepted).  UT `PPProvenance.AQ3RunOnAQ1BlockThrowsNamingBoth` | `doc/CalcNetworkReview.md` |
| ✅ D-STRUCTDATA step 2 | DONE 2026-10-29/30 (C4 steps 1–3): `pseudopotentials.json` (element × PP family), `Material::species` from `PseudopotentialSet::Species`, `species` dropped from `materials.json` (one parse); the D-SEED1 remainder (seed keyed by q, UT `AtomicDensity.TheQKeyPicksTheVariantsOwnEntry`) and D-BASIS-PP folded in; the "too high?" question answered by the review (option D) | `doc/CalcNetworkReview.md` |

The rows as they stood:

| **D-BASIS-PP** ⛔ | Nothing checks the BASIS against the PSEUDOPOTENTIAL: `.bsd` blocks keyed by element only, so q3 run can get the q1 block silently | Machine-readable per-element provenance line in `.bsd` headers; factory asserts q vs declared valence, THROWs on mismatch.  Goes live with `valence_semicore.bsd` · `doc/HubbardUPlan.md` §5a.2 |
| **D-STRUCTDATA** step 2 | `materials.json` still MIXES structure with pseudopotential detail: `species` (valence counts) is read by `src/Calculation/Imp/Materials.C` from `src/Structure/Data/materials.json` (INTERIM; the file is parsed on both sides).  **RULED 2026-10-02 (user)**: PP/recipe data is a property of (element, pseudopotential), NOT of the material (q7 vs q15 Mn is the same crystal) ⇒ its OWN `pseudopotentials.json`, read at the Calculation level; materials name a PP set (`"pp": ...`), basis-block provenance lives there too; `Material::Nelec()` = structure + PP table; `Material` stays at Calculation level (ruling 2026-09-15); ⚠ reading the PP file at the Calculation level MAY be too high (it could belong to the Hamiltonian PP terms or `BasisSet::Orbital_PP`) -- user 2026-10-02: not litigated now, see `OOD-SOLID-Cleanup.md` V-CALCNET; keep nlohmann out of module interfaces | (2026-10-29: OpenWork's "Seed library keyed by `q`" row is folded in here; its ~9-site plumbing scope is in `Records/OpenWork_History5.md` §"C0 tracker sweep".)  Create `pseudopotentials.json` (keyed by element × PP family), feed `SolidCalcOptions::species` from it, drop `species` from materials.json (then the double parse is gone), and FOLD IN the REMAINDER of D-SEED1 (the seed lookup currently THROWS on an ambiguous (Z,functional,Nelec); it should take the PP variant `q` as a KEY so a q3 run can ASK for the q3 seed) and D-BASIS-PP (factory checks q vs declared basis provenance, THROWs on mismatch) · `src/Calculation/Imp/Materials.C`, `doc/HubbardUPlan.md` §5a.2 · step 1 record: H3 |

Narrowed (the remainder stays in the live file) -- the rows as they stood:

| **D-STATE-SCHEMA** (found 2026-10-25) | the saved SCF state (`qchem-solid-state 1`, `src/Calculation/Imp/SolidState.C`) cannot GROW without retiring every existing file: a new REFUSE-class fingerprint entry is a mismatch against any file that lacks it (`Differences`: "absent" == "different"), a new payload field the reader needs throws (strict past the format check, by design), and the format test is exact string equality (no minor version).  Only a new WARM entry is additive today.  Nothing fails silently -- every case refuses or throws -- but the first additive change (the frozen +U occupation matrix the header already says LR/polarons will need) would kill `~/Code/qchem6-runs/*/states/` | when that first field arrives, not before: optional payload reads (`Has` first; a documented "absent = files before X" default, said in the restart log); a LEGACY-DEFAULT table for refuse entries (absent in the file -> compare against the entry's pre-introduction value: refuse if this run differs, accept if it agrees); format major.minor (major refuses, minor reads with defaults).  Gate: a UT that writes a file WITHOUT the new field and restores it · `src/Calculation/Imp/SolidState.C` |

And from `doc/OOD-SOLID-Cleanup.md` (V-CALCNET narrowed to steps 6–8):

| **V-CALCNET** | The `{Atom,Molecule,Solid}Calculation` class network is an EMERGING phenomenon, not a designed one.  Open placement questions it raises: where PP data (valence counts, basis provenance, seed variant) is read -- the Calculation level (current plan for `pseudopotentials.json`, `doc/CleanCode.md` D-STRUCTDATA step 2) may be too HIGH; it may be an implementation detail of the Hamiltonian PP terms or of `BasisSet::Orbital_PP` (user, 2026-10-02) | **DEFERRED by user**: do a full design review of the whole Calculation network AFTER the major `doc/OpenWork.md` §2 features land; do not litigate piecemeal.  Until then D-STRUCTDATA step 2 may proceed at the Calculation level knowing it can move |

## C4 lane B, after landing (2026-10-30): D-BASIS-REGISTRY and D-STATE-SCHEMA closed

| ✅ D-BASIS-REGISTRY | DONE 2026-10-30 (lane B, 48a2a577): a basis is NAMED by its file stem -- `BasisNames()` / `BasisFileOfName()` (`qchem.BasisSet.Gaussian.Point.BasisFiles`) discover every `.bsd` in the data directory, so `valence_lowq_tm` and any new file work by name (json `basis`, the deck's `basis.data`, any case) with NO registration; an unknown name throws listing the names there.  The four hand registrations became one: `theStems` (enum -> stem); `theFiles`, `theBasisNames` and the deck's `kBasisData` are deleted.  DEVIATION from the row: the `BasisSetData` enum is KEPT, as the compile-time-checked handle the ~100 code call sites use (compile time over run time) -- only code that names a file directly needs one.  The run record's provenance carries `basisFile` + `basisChecksum` (FNV-1a of the contents).  UTs `BasisNames.ABasisIsAFileStemAndEveryHandleNamesOneThatIsThere`, `Deck.TheBasisIsAFileStemAndAnUnknownOneIsRefusedListingTheNames` | `src/BasisSet/Gaussian/Point/` |
| ✅ D-STATE-SCHEMA | DONE 2026-10-30 (lane B, ce6b1f94): format `qchem-solid-state 1.1`; the reader takes any `1.x` (a minor version only ADDS optional fields, read with `HasAttr` first) and refuses another major.  The first payload field is `densityChange` (the saved residual), absent in 1.0 = "not recorded", said in the restart log.  Gate `SolidState.AFormat10StateStillRestores`: a 1.0 file (built by copying a 1.1 one without the field) reads, says so, and resumes exactly | `src/Calculation/Imp/SolidState.C` |

The rows as they stood:

| **D-BASIS-REGISTRY** (user 2026-10-05) | A basis data file is registered FOUR times by hand: the `BasisSetData` enum (`src/BasisSet/Gaussian/Point/Factory.C`), `theFiles` + `theBasisNames` (`Imp/Factory.C`), and `kBasisData` (`src/Calculation/Imp/Deck.C`), so a new `.bsd` costs an enum value, three map lines and a rebuild of `qcGaussian_BS`/`qchem`, and a name typo is a compile-time-invisible mismatch.  STOPGAP LANDED 2026-10-05: deck key `basis.file` (path to any `.bsd`; `--set basis.file=...` on the rundeck command line; `FactoryFromFile`; recorded in the resolved deck) -- it does NOT retire the registry, and the record stores the PATH, not a checksum of the file's contents | Replace the enum with the file STEM discovered from `BasisSetData/` (a name = the stem, one source of truth; the deck and `Factory(json)` resolve it, an unknown name lists the directory); record the file's checksum in `provenance`; then `valence_lowq_tm.bsd` (committed 2026-10-05, not registered; its Ni/Li blocks clash by ELEMENT key with `valence_lowq_va.bsd` -- see D-BASIS-PP) becomes usable by name · `doc/OpenWork.md` §3 row 'valgen is optimistic about diffuse functions' |
| **D-STATE-SCHEMA** (found 2026-10-25; REFUSE half done 2026-10-30) | the saved SCF state (`qchem-solid-state 1`) still cannot grow a PAYLOAD field: one the reader needs throws (strict past the format check), and the format test is exact string equality (no minor version).  The fingerprint half is DONE (C4 step 5, H3 §"C4"): `Migrated` in `src/Calculation/Imp/SolidState.C` reclassifies or legacy-defaults entries of an older file before comparison (new REFUSE `pp.set` absent ⇒ compared as agreeing) | when the first payload field arrives (the frozen +U occupation matrix), not before: optional payload reads (`Has` first; "absent = files before X" said in the restart log); format major.minor.  Gate: a UT that writes a file WITHOUT the new field and restores it · `src/Calculation/Imp/SolidState.C` |

## B3 (lane A, 2026-10-30, `doc/SCFRobustnessPlan.md` step B3) -- rows closed verbatim

| **V1.24** (i) | GDM: `FDMax` is the ENGAGEMENT gate on ‖[F′,D′]‖, not a step size — rename (`EngageBelowFD`) (the (iii) soft-direction preconditioning is in the ANCHOR-MOVING BATCH below) | With the OT build (OpenWork §2) · H2 V1.24 |
| **D-DIIS-FDMIN** (found 2026-10-29) | `DIISParams::FDMin` is documented "DIIS STOPS once [F,D] < FDMin" but is READ NOWHERE (`SCFAcceleratorDIIS` never consults it); every DIIS constructor still passes a value | delete the field and its constructor slot (or wire it, if a run is shown to need DIIS to hand back to plain diagonalization) · `src/SCFAccelerator/SCFAccelerator.C` DIISParams |

**Verdict (2026-10-30, `6240130e`):** `DIISParams::FDMin` deleted (never read; convergence is the SCF's gate); `FDMax` renamed
`EngageBelowFD` on both `DIISParams` and `GDMParams`, every positional initialiser made designated.  No behaviour change.

## D-ENV-TOL — DONE 2026-10-31 (lane B, option A, `fea23e1a`)

`GaussianSharpness::ApplyTolerances` (const; every `GPW_Evaluator` re-set the pair-loop tolerances on the CALLER's basis
through a const face) is gone.  The face keeps a const `Tolerances()` query; the builder's capability is a separate
non-const `ToleranceBinding::BindTolerances`, implemented by the MnD Cartesian basis SET (it binds each block) and its
`Orbital_IBS` blocks, NOT by the spherical lattice view (bind before wrapping).  `GaussianBasisRecipe` carries
`tolerances` -- set by `SolidSetup::Resolve` from `SolidCalcOptions::tolerances`, the one source, and frozen with the
trim so a geometry step's basis computes at the same setting -- and `Make` binds them on the basis it has just built.
`GPW_Evaluator` now THROWS (`std::invalid_argument`) when the basis's tolerances differ from the run's: a pre-built
(default) basis under a run that asks for others is refused, not silently re-tuned.  The guard against re-binding
after collocation work stays.  Only decks set non-default tolerances, and decks build through the recipe, so no
number moves.  UTs: `GPWTolerances.BindTolerances*` (UTGaussian_BS), `SolidSetup.ARecipeBindsTheRunsGPWTolerancesAndAPreBuiltBasisCannotTakeOthers`.

Row as it stood:

| **D-ENV-TOL** (born 2026-10-03, D-ENV step 5 follow-up) | `NR_Evaluator::ApplyTolerances` MUTATES the caller-built molecular basis through a const face (option B built without cloning the virtual-diamond IBS stack); one basis can serve only ONE tolerance setting -- a runtime GUARD throws if the values change after collocation work was built (`GPWTolerances.ApplyTolerancesThrowsIfChangedAfterCollocationWork`).  **Structural fix**: bind the tolerances where the molecular basis is built (option A, `Factory(..., tol)`), OR give each `GPW_Evaluator` a cheap VIEW of the basis carrying its own tolerances and sharing the geometry-only data (shells, reaches) -- removes the shared mutable state.  Do it when a convergence study needs two screens on one basis, or with the deck (step 6) | read `doc/Records/EnvKnobInventory.md` §8 ("Step 5 (ii)") |

## V-FACADE-MATRIX — DONE 2026-11-02 (lane S, `6099d7f7`)

`src/Calculation/tests/FacadeMatrix.C` (UTCalculation): ONE value-parameterised test over {atom (O, Gaussian LDA), molecule (H2O
dzvp GTH-LDA), solid (Si Γ SIPP_SR)} x {Prepare files basis.perIrrep + every grids.* entry before any SCF; a converge files
scf.standard; every accelerator knob -- the Ladder's switchAt included -- reaches the accelerator (observed as the run report's
`accelerator` section, which nothing files yet); save/restart is an exact resume; a deck naming the structure builds and its json
reloads to the same deck}.  15 cells, none missing; a cell that cannot hold is an EXPECTED FAILURE naming its row and asserted to
FAIL, so the day the row's work lands it goes red and must be flipped (the panel's WILL_FAIL rule, carried to a unit test).  At
landing: 7 hold; 8 expected -- V-FACADE-PARITY (Solid Prepare, Solid scf header: the solid facade opens no report run of its own,
only `deck::Run` does), V-FACADE-OPTS (the three accelerator cells; the atom and molecule decks), V-FACADE-STATE (atom and
molecule save/restart).  Test-only; ~18 s CPU, < 50 MB a cell.

Row as it stood:

| **V-FACADE-MATRIX** | No test asserts that a facade capability exists for every structure kind, so drift is found by a user, not a sweep | ONE parameterised UT over {atom, molecule, solid}: Prepare files basis.perIrrep + every grids.* before Converge; the scf.standard section; every accelerator option reaches the accelerator (Ladder switchat included); save/restart round-trip; deck round-trip.  A cell that cannot hold yet is an explicit expected-failure naming its row, never a missing cell |

## V-REPORT-WRITEONLY — DONE 2026-11-02 (lane S, `56393bb5`)

Both library readers now ask the OWNER instead of reading the run report back.  (1) The fixed-D grid audit
(`SolidCalculation::CompareAtFixedD`) takes each side's raster verdicts from `BasisSet::Lattice::GpwRasterVerdicts(bs)` ->
`GPW_Evaluator::DeliveredRasterVerdicts()` (the density row recomputed by the same pure `GridAudit` the emitter uses; V_loc long's row
kept where its delivered x already was, keyed by the cache ID, so a cache-hit basis answers with the row of the raster that built its
matrix).  (2) The evaluator's print-once latch is gone: the k-independent V_long row every k-block reaches is identical, and
`report::EmitAt`'s own run-scoped dedup files and renders it once; `EmitAt` now RETURNS whether it wrote, so the UNDER console line
prints exactly when the row is news.  Evidence: `GPW_Si.Γ_GridAuditSeparatesTheRasterTerms` + `Γ_EggBoxLeavesTheAnalyticTermsInvariant`
console (every report section rendered) diffed before/after: identical but for timings and ONE addition -- the egg-box REFERENCE's
`auditVlocLong` verdict, missing before because its V_long matrix was a cache hit (nothing emitted into the fence), same alias as its
density row, no bound/eta/decision moves.  Outside an open run the audit's RUN-side verdicts were empty before (bounds read x = 0 on the
console table); the report is not written there, so the report is unchanged.  UT: `Deck.AK222RunFilesEachRasterVerdictOnceAndTheAuditAsksTheBasisForIt`.
Left as is, for a ruling: three `report::InSection("basis")` gates (LASolverLapack, CompositeWF, Exponential_Evaluator) read the CURSOR
(am I inside a basis context?), not report content; `CLIapps/valgen` reads `GlobalReport()` as a client.

Row as it stood:

| **V-REPORT-WRITEONLY** (found by lane S, 2026-11-02) | Library code READS the run report back to make decisions, so behaviour depends on whether (and which) run is open: `SolidCalculation.C:1582` takes the post-SCF grid-audit verdicts out of `CurrentRunReport()["grids"]`, and `GPW_Evaluator.C:255` uses the report as a print-once latch (the raster verdict is reached once per k-block evaluator, so the report de-duplicates it).  This is what blocks V-FACADE-PARITY's run bracket: if the solid Converge opened its own nested run like the molecule's, those readers would find no grids and verdicts would change | the report is WRITE-ONLY for library code (clients -- GUI, tests, CLI renderers -- read it).  Ask the OWNER instead: the raster/audit object answers its verdict; the raster verdict is reported ONCE by the single object that owns the raster (the k-block repeat is a wrong-owner symptom, CLAUDE.md 'suspect the LOOP, not the key').  Then the bracket is free: the facade's template-method policy owns its runs (Prepare = '<ID> build', Converge = the SCF run), nested inside whatever run the driver has open |

## Closed rows moved out of OOD-SOLID-Cleanup.md, 2026-11-06 (they had stayed in the live file past the same-day rule)

| ~~V-FACADE-RESULT-LINE~~ ✅ LANDED 2026-11-04 (lane S, 04ffa87a): `Calculation::ReportResult` on all three facades | `QueueCampaignPlan.md` §10 | |
| ~~V-FACADE-ACCURACY~~ ✅ LANDED 2026-11-03 (lane S, 6fa69b0d): one ε for atom / molecule / solid (`qchem.Accuracy`; `Consumes()` on the base; atom/molecule report "consumed by: none yet"; deck top-level `accuracy`; atom preset `basisPool`).  REMAINDER: atom/molecule terms consume ε as the ε inventory's FIXED rows are fixed | `QueueCampaignPlan.md` §10 | |
| ~~V-STRUCTURE-ISP~~ ✅ LANDED 2026-11-04 (lane S, F3 9b203f56, F1 0115243f, F2 1f0cba1e; measurement `Records/StructureUses.md`): Atom / Molecule / UnitCell are site sets with by-value `Site` storage; each concrete site set answers for its own boundary (IonIonEnergy, G0Background, HasTranslationSymmetry); cell geometry on `CellGeometry`, images in the lattice layer; Structure is audited.  REMAINDER: `HasTranslationSymmetry` becomes the imposed group's question; V-STRUCTURE-CELL-PROBE | `QueueCampaignPlan.md` §10 | |
| **V-STRUCTURE-CELL-PROBE** | ✅ landed `7ad9580a`, option C; `Records/CleanupHistory.md`. |

## OOD row audit, 2026-11-06 (lane S): rows as they stood before it, verbatim

Each row checked against the tree at `9a00f2bb`.  A closed or shortened row's full text is here, under its id.

### V-SYM-TRIM-PHASE

DONE: the file-local twin is gone; `GPW_Evaluator.C` imports `qchem.Symmetry.Lattice_3D.BlochOperationRep`.

| **V-SYM-TRIM-PHASE** (lane S, 2026-11-03) | `BlochPhase` -- the exact ±1 parity form a TRIM block's functions are built with -- now lives in qcSymmetry (`Symmetry/Lattice_3D/BlochOperationRep.C`, exported) so the op rep reaches it (V-BS-SYMMETRY S3); `GPW_Evaluator.C:52` still holds its file-local twin because that file is in lane A's keep-out | after lane A: delete the twin, `import qchem.Symmetry.Lattice_3D.BlochOperationRep` in `GPW_Evaluator.C` (same body, same `Pi`: 0 moves) |

### D3

DONE: `SymmetrizeRaster` left the fit face (2026-08-24; the voxel permutation lives on `G_RasterTransform`).  Only comments still say the name.

| **D3** | `FIT_SF_ABS::SymmetrizeRaster` — symmetry op on a fit-basis face (SRP; 3 sites) | Needs a τ-acting direct-raster `FoldGrid` variant; ctor-inject into `tComposite_CD`, delete the virtual · H2 D3 |

### V-BS-SYMMETRY

DONE: S0-S3 all in the tree (`ResolveImposition`, `MakeXCQuadrature`, `tBasisSet::GetImposition`, `Symmetry::ProjectSpinPair`); `CreateXCQuadrature`, `GetReciprocalPointOps`, `GetDetectedReciprocalOps` gone.  `GetImposition` being provisional stays in V-INTERFACE-TIERS (5).

| **V-BS-SYMMETRY** (user + controller, 2026-11-02; after V-BS-RASTER) | The run's symmetry IMPOSITION POLICY is resolved inside the basis factory: `DetectPointOps` (`BasisSet/Lattice/Imp/BasisSet.C:179`, 'the one place a run decides what it imposes') turns `imposeSymmetry` / `siteSpins` / `freeMeshInvariant` into the fold, density, Shubnikov and mesh-invariance op sets.  DETECTION is not the basis's (`Lattice_3D::GetSpaceGroup` / `ShubnikovOps` since 2026-08-01), and the basis does not own the cell (it was handed a `Lattice_3D`).  Because the basis holds the decided ops, three non-jobs landed on `tBasisSet`: `GetReciprocalPointOps` / `GetDetectedReciprocalOps` (forwarding), `CreateXCQuadrature` (passes its ops to `Cell().CreateIntegrationMesh`; the CELL builds the mesh), and `ProjectSpinPair` (implemented twice, PW and GPW, Γ-only, the group average of the (D↑,D↓) pair).  STALE COMMENTS that still say the basis computes/owns the symmetry (they misled the controller, 2026-11-02): `BasisSet.C:406-408`, `:414-415`, `CompositeWF.C:359` | a symmetry-imposition object resolved by the facade/setup from `Lattice_3D` + the options, injected where each piece is consumed: the basis (k fold to the IBZ, SALCs: a real job-1 input), the composite density (star-average), the XC quadrature (handed to the cell's mesh builder by the Hamiltonian/fit factory, not the basis), the composite WF (pair projection).  The one genuinely basis question in `ProjectSpinPair` -- 'how does op g act on my AOs' -- stays on the irrep block (it already answers it for Bloch ops: `BuildBlochOperationRep`, `GPW_IBS.C:54`); the projector moves to the imposition object.  Leaves `tBasisSet` with the user's two jobs.  DESIGN APPROVED (controller + user, 2026-11-03; notes in lane S's side-session folder): S0 `GetDetectedReciprocalOps` had ZERO callers -- deleted; stale comments fixed.  S1 `qchem.Lattice_3D.Imposition`: `CrystalImposition` + `ResolveImposition` (DetectPointOps moved verbatim beside detection; `GPWParams::imposition` optional, a mismatch refused; PW stops resolving Shubnikov itself) -- committed on lane-s-symmetry a7918317, READY (not yet on main).  S2 (after lane A: `IntegrationTests/GPW/MnO.C:366`): `MakeXCQuadrature` free builder, the δ fit takes its quadrature IN.  S3 (ruling B): `tBasisSet::GetImposition()` -> `Symmetry::SymmetryImposition` (CrystalImposition realizes it; a molecule's point group later); `IrrepBasisSet<T>` derives `Symmetry::Representation<T>` (`Image` = M†OM for matrix elements, `AdjointImage` = MXM† for densities, adjoint under Tr), realized by Dense (GPW, raw molecular AO), Monomial (PW) or Identity-on-a-stabiliser (SALC 1-D irreps, atom l blocks, fits at {E}); the spin-pair projector moves to qcSymmetry.  S3 committed on lane-s-symmetry (ad3ecba1 + 017cac03, READY pending): every IBS IS a `Symmetry::Representation<T>` (pure on `IrrepBasisSet<T>`; GPW Dense via `Lattice::ToScalar` of its own-function M -- real TRIM blocks automatic; PW Monomial; molecular AO Dense; SALC / atom Identity on their stabiliser; fits, APW/LAPW, the spherical view Identity at {E}); `tBasisSet::GetImposition()`; `GetReciprocalPointOps` / `ProjectSpinPair` gone.  LEFT: S2 (after lane A) |

### V-CALCNET

RETIRED as a pointer: nothing was open here.  The remainders are OpenWork "PES / run-setup remainders", and that row names `doc/CalcNetworkReview.md` §7.

| **V-CALCNET** | REVIEW DONE 2026-10-29 (`doc/CalcNetworkReview.md`, rulings Q1–Q6); migration steps 1–5 LANDED 2026-10-30 (H3 §"C4"); steps 6–8 (setups, recipe, `PotentialEnergySurface` + both sessions) built on lane B 2026-10-30.  OPEN: the remainders in OpenWork §3 "PES / run-setup remainders"; step 9 (forces seam) is lane A/C3 | work the OpenWork row; retire the review to `doc/Records/` when it is empty · `doc/CalcNetworkReview.md` §7 |

### V1.41

Shortened: stage 1 detail, the cure and the evidence.

| **V1.41** ★★ | **The Hamiltonian carries density-derived STATE, keyed implicitly to "the density I saw last"** (user 2026-10-27: *"having the Hamiltonian carry state was a bad design idea of mine"*).  V_H, the XC ρ/fit, Hubbard occupations and the per-irrep matrix caches live INSIDE the terms, so every use is a protocol: refresh, then GetMatrix, with a version stamp in between (made explicit 2026-10-27, `doc/KAxisPlan.md` P2 -- GetMatrix now throws on an unstamped density).  It caused: first-use refits and self-resetting caches (no concurrent block loop), energies/tests having to know to refresh, and two densities (a line-search trial, the mixer's in/out pair) evicting each other's caches.  CURE (agreed direction): the Hamiltonian STATELESS; `H.At(cd)` returns an IMMUTABLE value holding everything density-derived (V_H, v_xc, W, the per-block matrices); the SCF owns it; Fock blocks AND energies come from the same value; thread-safe by immutability; lifetime = the density's.  Precedent in-tree: `MakeResponseKernel(D0)` already returns exactly such a value for the linearised Hamiltonian.  EVIDENCE (user's observation, 2026-10-27): after the stamp contract the `cd` argument of `GetMatrix(bs, s, cd)` carries NO information the term lacks -- the cache layer only checks it against the stamp, and the concretes use it as a KEY into memos the refresh built (Hartree `CoulombField(cd)`, Hubbard `EnsureOccupations(cd)`, XC `ChannelRasters(cd)`); XC still recomputes v_xc(ρ) per BLOCK (k-independent work) and writes `itsFockSource` per block.  In the value design the block query is `(bs, spin)` and v↑/v↓ are built once.  RULED (user 2026-10-27): the block path takes the density's ID, not the density -- a strong `DensityID` (wraps `Version()`, constructible only from a density) so a term's block code CANNOT compute from ρ, only look up what the refresh built (the stamp check becomes a type-level fact).  The refresh and the energy contraction keep the full density.  Done as part of stage 1/2, not standalone: the adapter value holds the ID, and the term-level migration interface is `MakeMatrix(bs, s, DensityID)` -- each migrated term's memo accessors (`CoulombField`, the sampler rasters, Hubbard occupations) become lookup-by-ID, and one that cannot is still computing in the loop | **STAGE 1 LANDED 2026-10-28**: `tHamiltonianAt<T>` (made by `tHamiltonian::At(bs, cd)`, which runs the refresh) with the block query `GetMatrix(bs, spin)` (+ the real-TRIM overload) and `GetTotalEnergy()`, identity a strong `DensityID`; `tHamiltonian::GetMatrix` is now const.  Migrated: `tCompositeWF` (both Fock loops, `AssembleFock`), `tIrrepWF::CalculateH` (one template over the run scalar, replacing the Ham_RealBlock overload), the three `tSCFIterator` energy calls; term-level tests keep the old entry points.  Serial sweep 0 moved (vs q9 less the 3 `e280baec` moves).  The SCF Fock loop is THREADED on it (doc/KAxisPlan.md P2: per basis block, first block alone, the WF's first assembly serial -- the integral cache DB Cache2/3/4 is not thread-safe) with four state fixes: the XC field-fit pool (`SinglesDensitySampler::FitFor`, one fitter per v), the lattice `IntegrateMemo` LRU as locked shared_ptr entries published only when complete, locks on the Hubbard projector lazy / XC `itsFockSource` / the KB per-l bank.  NEXT: stage 2 below.  STAGED: (1) the value type as an ADAPTER over today's refreshed+stamped caches (its identity IS the stamp) -- callers migrate, behaviour unchanged; (2) move each term's density-derived state into the value, one term at a time; (3) delete the caches, stamps and `newCD` from the terms.  Name per the client rule (the client consumes the Fock/energy AT a density).  Interacts with V1.35 (the `*_RealBlock` caches) -- plan them together · `doc/KAxisPlan.md` P2 |

### R1.0r

Partly done: the spatial branch landed under another name than the row proposed.

| **R1.0r** | ρ star-averaged under a BIGGER group than the k-mesh has (`DetectPointOps` full crystal group vs `FoldGrid` mesh-invariant ops; Si 2×1×1: 2 vs 48 ops).  VASP/QE use the INTERSECTION | **RULED 2026-10-29 (user): the INTERSECTION** (crystal ∩ mesh ops, as VASP/QE; a density symmetrized beyond its sampling is not variational, so its forces are not dE/dR); lane A chunk C2.  Then expose `MeshSymmetryOps(N, shift, ops)` and intersect in `DetectPointOps` · H2 R1.0r |

### V-FACADE-STATE

Shortened: the name clash is resolved (`MoleculeCalculation`), and the user quote is here.

| **V-FACADE-STATE** | save / restart / exact resume exist for solids only (`SolidState`, `SolidCalculation::Restart`); a molecular run cannot be saved and resumed | move the state contract to the shared pipeline (a molecule's state is a D per block like a solid's); falls out of V-FACADE-PARITY's Restart stage.  USER (to lane G, 2026-11-02): *"save state should not be a solid thing, it should be one generic call ... for atoms, molecules and solids; if each structure type needs to save extra info there is still a good OOD way of handling this."*  USER RULING on the shape (via lane G, 2026-11-02): *"We want something like the abstract base Calculation to have SaveState virtual function. Generic steps common to all structure types (atom,mol,solid) can be specified in at the Calculation, extra structure specific data can saved at the concrete class level."*  So: the abstract base's virtual SaveState (and its restore) writes what every kind shares -- the iterator's wave-function blocks (D/C/ε/f per Irrep), the run summary, the basis, the file framing -- and each concrete facade overrides, calls the base, and adds its own (fingerprint entries; a solid's +U occupations, kT).  ⚠ NAME CLASH, user's call: `qchem::Calculation` is today the CONCRETE molecular facade (rename it, e.g. `MoleculeCalculation`, or name the base otherwise) -- the same base V-FACADE-PARITY's template method lives in.  The GUI's Result.state_file / Continue are already generic |

### V-FACADE-PARITY

Shortened: the found-in-one-day list and the rulings already executed (the rename).

| **V-FACADE-PARITY** ★★ (user 2026-11-02: *"if the OOD/SOLID decoupling was really working there should be almost nothing that works for solids and not for molecules, or the other way around"*) | The three facades (`Calculation`, `AtomCalculation`, `SolidCalculation`) each orchestrate setup → build → converge in their OWN code, so a capability lands on one and not the others.  Found in ONE day of GUI use (2026-11-02): the build-only step (solids had `deck::Build`; molecules got `Prepare` only in 3a4ad7bf); the Hamiltonian built inside the `basis` report scope (molecular facade only); accelerator knobs (`AcceleratorOptions` reaches 4 of the accelerator's fields, `SolidAcceleratorOptions` a different set, the deck none); the molecular Ladder's tail switch defaulted OFF (`switchat=0`, never set by `Calculation`); MOM reachable by two different routes.  The one asymmetry that IS legitimately structure-specific is geometry (mesh construction, lattice sums) -- and even there the mesh REPORT drifted (UnitCell filed itself, Molecule did not) | SHAPE (user 2026-11-02): TEMPLATE METHOD -- the abstract base (`Calculation`) implements the high-level POLICY as a sequence of virtual calls; each step is pure virtual or has a default in the base that only one concrete class overrides.  One structure-neutral run pipeline (setup → Prepare → Converge → Restart) that the three facades share, structure-specific code only where the GEOMETRY differs; the rows below are its parts; THE MATRIX IS BUILT (V-FACADE-MATRIX ✅ 2026-11-02, H3): `UTCalculation` `Facades/FacadeMatrix.Cell/<Kind>_<Capability>`, 15 cells, each expected failure naming its row -- a step here FLIPS cells (`ExpectedFailure` in `src/Calculation/tests/FacadeMatrix.C`); today Solid Prepare + Solid scf header are this row's.  USER RULINGS (2026-11-02, via the controller): (1) NAME -- *"yes a"*: the concrete molecular facade is renamed `MoleculeCalculation`, the abstract template-method base takes the name `Calculation`; `pybind/` is lane G's, so the rename lands WITH lane G's matching bridge change (lane S lists the sites).  (3) WHO OPENS THE RUNS -- *"Yes D"*: FACADES NEVER `Begin` A RUN; they write (Sections, cursor-relative Sets) into whatever run their CALLER opened -- the caller-sets-context rule one level up -- and with no run open every write is a no-op, generically in `report::`.  DRIVERS own the runs (deck::Run, the GPW harness, the CLIs, the GUI bridge, tests); the GUI bridge keeps the "<ID> build" / "<ID>" run names (qviz/gridinfo.py keys off the " build" suffix).  (2) The `InSection("basis")` cursor gates are PARKED until this row lands; what remains is reported then · OpenWork rows of 2026-11-02 |

### V-XC-ONE-TERM

Shortened: the campaign log.  13 of 27 re-counted from the table in `VxcProductSpace.C`: still right.  `Structure::isFinite` is now `HasTranslationSymmetry`.  `VxcFit::Multipole` is not yet a column of the table.

| **V-XC-ONE-TERM** (user 2026-10-31: "Is there a good reason why molecular and solid Vxc terms need to be distinct?" -- no) | molecular `FittedVxc` (`rDynamic_HT`, A1 Gaussian fit of v AND ε through `FunctionFitter`, ρ via `ScalarFunction`) and periodic `Vxc_Quadrature` (`cDynamic_HT`, `DensitySampler`: δ/Becke, δ/uniform, PW raster) are two terms for one formula -- the very argument that merged `DeltaFittedVxc`+`PWFittedVxc` into `Vxc_Quadrature`.  What separates them is the real/complex weld (T) and a REPRESENTATION choice, not molecule vs solid; molecules lack f_xc response, site moments, the real-space Δρ distance and the pin-28 audit only because they use the other term; the separately fitted ε also breaks H = dE/dD | ONE term with the representation in the `DensitySampler` strategy, and a NEUTRAL name (user 2026-11-03: in DFT v_xc is ALWAYS a fit and ALWAYS integrated on a grid, so `Fitted` and `Quadrature` each name what every variant does; the split is inaccurate naming AND an unnecessary solid/molecule distinction): **`Vxc_DFT<T>`** (user 2026-11-03), with the fit basis and the grid as its strategies; and the exact-exchange term `Vxc` (`Terms.C:242`) is renamed **`Vxc_HF`** (HF vs DFT is the formula's difference; a hybrid is both terms with coefficients); molecules on δ/Becke.  AFTER the δ-on-the-real-path chunk (its PySCF verdict gives the accuracy/cost numbers; the A1 fit STAYS as a strategy, ruled by the user 2026-10-31, `doc/Pins.md` pin 30).  Gate: a parameterized UT over {solid, molecule, atom} × {δ, A1 Gaussian, PW} × {Becke, uniform, raster}; every cell ASSEMBLES through the one term, is REFUSED for symmetry incompatibility at the factory (fit basis cannot represent the structure's symmetry, e.g. a spherical atom fit on a molecule/solid -- stated, naming both symmetries), or is an EXPECTED FAILURE naming its OOD defect row -- only that last list changes, and only shrinks.  **Pin-30 gaps that THROW today** (`logic_error`, f8e5848d, `src/BasisSet/Imp/BasisSet.C`): `VxcFit::PlaneWave` on a molecule/atom (the real path has no PW fit) and `VxcFit::Auxiliary` on a cell (the periodic path has no A1 Gaussian fit) -- each starts as an EXPECTED-FAILURE cell of the UT naming this row, and the throw is replaced by an assembly or a stated refusal (an Outcome), never left as a throw.  **THE GATE EXISTS (c0530f68, 2026-10-31): `UTHamiltonian VxcProductSpace`**, 18 cells {solid, molecule, atom} × {δ, A1, PW} × {Becke, uniform} (controller ruling: the raster is a uniform mesh sized from ε, and the sampler is chosen by capability -- gated separately by `SinglesAndPairSamplersAgreeOnOneUniformMesh`, 3e-13 on ∫ρ^{4/3} once resolved).  Refusal principle: a representation may not impose a symmetry the structure lacks.  AT TARGET 3: solid δ×Becke, δ×uniform, PW×uniform.  OPEN 15: solid A1 ×2 + PW×Becke (I3) throw; molecule/atom δ, A1 × Becke build `FittedVxc` (the term to retire); molecule/atom × uniform accept a cell mesh they cannot carry (the molecular mesh ignores `cellKind`, whose default is `Uniform` -- the refusal needs a molecular default of Auto/Becke first); molecule/atom × PW throw where an Outcome refusal belongs.  **MOLECULE/ATOM δ ON THE ONE TERM (35c75cf4 + 71bf3160, 2026-10-31): 5 of 27 at target** -- `tVxc_Quadrature<T>` over `tDensitySampler<T>` (the periodic `Vxc_Quadrature` / `DensitySampler` keep the real-TRIM and response faces); Ham_DFT / Ham_PP choose by the fit's CAPABILITY (orthogonal = a quadrature; A1 keeps `FittedVxc` until it is a sampler strategy); `Fitting::FieldProjector` split off `ScalarProjector` so the real δ fitter projects ρ pointwise (the periodic one keeps the D route).  The molecular Δρ measure now runs on the run's own XC mesh (D-MINDRHO); the atom gates it exposed as stopping mid-crawl (Z·1e-3) were tightened to 1e-6, where the old and new measures give the same energies to 5.7e-13.  OPEN next: the A1 fit as a sampler strategy (molecule/atom A1 × Becke), the radial point set, the refusals as Outcomes.  **27 cells since 726dff31**: the atom's RADIAL-ONLY point set is the third column (user: δ on the radial grid, 4πr² dr; the atom's A1 = the orbital basis at 2/3 exponents), and every target is DERIVED from pin 30 (admissible iff H_fit ≤ G and H_points ≤ G; `TheTableIsWellFormed` asserts it).  The 9 radial cells are X (no `MeshParams` states a radial-only set).  69bf7492: `MeshParams.cellKind` defaults to Auto and the atom-centred builder refuses a stated Uniform -- the 4 molecule/atom × uniform cells went from silent to a throw.  Found by the table and fixed in the same commit: a stated `Auxiliary` on a solid silently became the PW route, and PW×Becke was an assert (Release took the raster) **THE REFUSALS ARE OUTCOMES (lane B, 2026-11-02): 13 of 27 at target** -- `Hamiltonian::AdmitVxc(structure, fit, mesh)` returns `Outcome<AdmittedVxc, string>`, refusing a plane-wave fit or a uniform cell mesh on a FINITE structure (`Structure::isFinite`: H_R = T, G has no translations; the reason names both); every DFT factory consults it and throws `invalid_argument` with the same reason when handed a refused cell (a `logic_error` now marks only an ADMITTED cell no code realizes).  The 8 molecule/atom × {uniform, PW} cells moved to R.  OPEN: solid A1 ×2 and PW×Becke (I3) throw; molecule/atom A1 × Becke build `FittedVxc`; the 9 radial cells need a radial-only point set (a `MeshParams` that states it, and the atom path's δ on it). · lane B · `src/Hamiltonian/Internal/{Terms,PWTerms}.C`, `src/ChargeDensity/DensitySampler.C`  **Required (user 2026-11-05): every combination XC {δ, Gaussian} × ρ {δ, Gaussian} on every structure type**; δ stays the default.  Today `VxcFit::Auxiliary` on a cell throws (an open gap, pin 30), and the ρ axis is not yet a stated choice; a fitted ρ into XC departs from pin 28, so it is an explicit option, never a default. |

### V-INTERFACE-TIERS

Shortened: the metrics argument, the measured table, the landed steps (1)-(3).

| **V-INTERFACE-TIERS** (user 2026-11-03: protect the interfaces the physics tree depends on; any addition or change needs a design discussion first, so they are not gradually polluted) | Premise (user): clean SOLID interfaces mostly force good design downstream.  Caveat: they do not stop a sprawling implementation behind a clean face (`SolidCalculation.C`).  Tiers by MEASURED fan-in (Martin's stable-dependencies / stable-abstractions principles), not by library.  First grep pass (files importing outside the module's own library / libraries; UPPER BOUNDS): `Structure` 106/8, `Symmetry.Irrep` 38/9, `Mesh` 37/7, `BasisSet.Orbital_DFT_IBS` 35/6, `ChargeDensity` 27/5, `BasisSet` 21/6, `Fitting.FunctionFitter` 18/3.  So `Structure`, `Symmetry.Irrep` and `Mesh` are tier-1 alongside the BasisSet faces.  Pollution enters by THREE routes: new members on the face; RE-EXPORTS (`qchem.BasisSet` re-exports Structure, Symmetry, ElectronConfiguration, Matrix3D, SpaceGroup: `BasisSet.C:348-358`, the last being V-BS-SYMMETRY's leak); and SIDE DOORS (free functions that dynamic_cast to a concrete class, e.g. `EmitGpwGrids`; reading the run report around a missing face).  The design-discussion path must stay cheap, or freezing the faces pushes work into side doors | **Martin's package metrics (user: incorporate them):** per module, Ca (afferent: who depends on it), Ce (efferent: what it depends on), instability I = Ce/(Ca+Ce), abstractness A = abstract classes / all classes, distance from the main sequence D = |A + I − 1|.  Principles: SDP (depend in the direction of stability), SAP (a stable module must be abstract), ADP (no cycles; the compiler and linker already enforce it), CCP and CRP (do not force a user to depend on what it does not use).  High Ca with low A is Martin's ZONE OF PAIN (rigid and concrete: a likely suspect is `qchem.Structure`); the D column ranks the work.  **Re-export rule, from CRP + include-what-you-use:** a module re-exports another ONLY when that module's types appear in its OWN exported signatures (a user cannot call it without them); never as a convenience umbrella; consumers import what they use directly (the existing no-`.Internal.`-re-export rule stays).  A re-export that is legitimate under this rule but carries a misplaced job is an interface defect, not a re-export defect (`SpaceGroup` from `qchem.BasisSet`: V-BS-SYMMETRY).  **Counting A (user 2026-11-03):** a class is abstract when it has at least one PURE virtual (Martin: a template-method interface, pure hooks + a virtual policy over them, is A = 1, the ideal).  VALUE structs (data aggregates: no virtual members, at most defaulted operators and trivial helpers -- params, tolerances, results) are a different kind of thing and are EXCLUDED from A's denominator rather than moved out of their modules: keeping a relevant struct in the same file is the user's preference; a struct that truly belongs elsewhere moves on its own merits.  Match pure virtuals as `virtual … = 0` (a bare `= 0;` also matches a data-member initializer), or read abstractness from clang's AST.  **Casts (CLAUDE.md Design):** a dynamic_cast to a bigger, mostly abstract interface is fine; one to a concrete class signals a design flaw, so count those per module as a side-door column.  (1) a COMPILE-CHECKED fan-in table: remove each `import`, rebuild that TU, keep the removal if it compiles (stale imports pruned; a grep heuristic false-positives on re-exports, e.g. `MoleculeCalculation.C` really uses `Real_BS`); count re-exports as interface surface; per module: importing files, libraries, Ca, Ce, I, A, D, concrete casts, re-exports with their justification (signature or not).  (2) the user picks the tier-1 list (and tier 2) from the table.  **RULED 2026-11-03 (user, from lane S's compile-checked table on 86eb4895, 267 modules):** TIER 1 = (a) the ABSTRACT HUBS, on Martin's main sequence and to be PROTECTED: `qchem.BasisSet` (Ca 58, A 1.0, D 0.19), `BasisSet.Orbital_DFT_IBS` (53, 1.0, 0.13), `BasisSet.Orbital_1E_IBS` (43, 0.67, 0.27), `BasisSet.G_FieldEvaluator` (27, 1.0, 0.13), `ChargeDensity` (32, 0.65, 0.20), `LASolver` (36, 1.0, 0.05), `Hamiltonian` (21, 0.64, 0.06), `WaveFunction` (18, 1.0, 0.28), `Fitting.FunctionFitter` (22, 0.85, 0.16), `Symmetry.Representation` (new); (b) the VOLATILE CONCRETE HUBS in Martin's zone of pain, to be FIXED toward abstraction: `Structure` (120, D 0.60), `Lattice_3D` (46, 0.88, a long Get* surface), `UnitCell` (42, 0.78), `Symmetry.Irrep` (50, 0.93), `BasisSet.Gaussian.Point.Factory` (32, 0.80).  The STABLE FOUNDATIONS (`Types`, `Blaze`, `Matrix3D`, `Vector3D`, `Symmetry.Spin`, and -- moved here by the user 2026-11-03, "fairly straightforward and stable" -- `Mesh` (60, 0.98) and `Energy` (22, 0.96); D 0.94-0.99) are noted, not frozen: concrete and depended on, but non-volatile (Martin's own exemption).  Imports: the STALE removals are done, in implementation units and then in interface units (lane S, swept; 78743353 for the interfaces); the 1200 REDUNDANT direct imports STAY (the re-export rule), and the no-sig re-exports they duplicate are shrunk outside the hubs (lane S, c0cb59d2); 6 on tier-1 hubs await a ruling (list in the record).  (3) ✅ LANDED 2026-11-03 (lane S, e8bc3a2c): ctest `HubInterfaceAudit` (`scripts/audit-hub-interfaces`, snapshot `scripts/hub-interfaces.snapshot`) over list (a); was: a ctest audit, like `audit-internal-reexports`: each tier-1 module's exported declarations AND re-exports against a checked-in snapshot; any change fails until the snapshot is updated in a commit citing the design ruling.  (4) pair it with the dynamic_cast-to-concrete survey (CLAUDE.md Design TODO) for the side doors.  (5) **Every `Get` on a tier-1 face is scrutinised** (user 2026-11-03, Tell-Don't-Ask / Law of Demeter): for `B* A::GetB()` ask why A holds B, why clients need to see B, what they do with it, and why A cannot do that operation for them.  The table gets a column listing each face's Get accessors with those four answers; one that has no good answer is a row.  First case: `tBasisSet::GetImposition()` (V-BS-SYMMETRY S3) -- PROVISIONAL, open to relocation: its clients (the spin-pair projection, the CD star average) could receive the imposition by constructor injection from the facade that resolved it, rather than reading it back off the basis · `src/*/` interface units, `scripts/` |

### V-BS-RASTER

Shortened: step 1 landed; design text kept in the record.

| **V-BS-RASTER** ★ (user + controller, 2026-11-02) | A basis set has TWO jobs (user): serve its irrep blocks, and create the CD / XC fit bases.  The GPW raster ladder is neither, yet every k-block owns one: `GPW_IBS` IS-A `GPW_Evaluator` (`GPW_IBS.C:33`), whose ctor builds the density grid (`GPW_Evaluator.C:418`) and `EnsureLevels` its own multigrid ladder (`:952`) -- from k-INDEPENDENT inputs (cell, the molecular basis's exponent range, densityEcut, ladder factor, `GPWTolerances`).  A k222 run holds eight identical ladders.  Symptoms: 'the first block speaks for all' in `EmitGpwGrids` / `GpwRasterExponents` / `GpwRasterVerdicts`, each a free function that DOWNCASTS `Complex_BS` to the concrete `BasisSetImp` to find an evaluator (CLAUDE.md: never cast an abstract base to a concrete impl); the per-k verdict de-dup that read the report (V-REPORT-WRITEONLY); the V_loc-long cache-hit gap patched with a static ID->x map (`theVlocLongX`); and the CD fit basis taking a block's private `DensityGrid()` (`GPW_IBS.C:79`) | ONE raster-ladder object (`GpwRasterLadder` or similar) built by the composition root (`SolidSetup`) from those inputs, injected (`shared_ptr`) into every `GPW_IBS` and into the fit-basis factories (the grid comes IN, as `MeshParams` already do on the molecular side).  It reports its own `grids` section when built (caller opens the scope).  The facade HOLDS it, so the audits ask it directly: the three downcasting free functions go.  Also the natural home for multigrid (per-primitive levels) if the density-ball work needs it.  THE LADDER'S BASIS INPUT is a basis-agnostic RESOLUTION query (user, 2026-11-02: 'how sharp is your sharpest function and how diffuse your most diffuse -- what grid builders need to know'), replacing `GaussianSharpness` (`LatticeSum1E.C:90`, exponents only): each block answers, and `tBasisSet` reduces over blocks, something like `Resolution(eps) -> {cutoff Ha, radius bohr}` -- the cutoff ½G² beyond which the basis's DENSITY (pair products, so the basis owns the factor 2, not every caller) has Fourier amplitude < eps, and the radius beyond which its most diffuse function is < eps.  Energy units = the grid's own language (a PW basis answers its Ecut); a tail at a tolerance, not an expectation value (pin 1).  Consumers: the ladder (fine level + depth), the auto densityEcut (today the fixed ratio `cutoffFactor*alpha_max`, 330 μHa short on H2O MOLOPT -- lane A's density-ball work), and the molecular radial mesh extent (today the fixed `MeshParams::logStop=50`).  `RelCutoffSafety` is the ladder's, not the basis's: it moves to the ladder.  Gate: report diff on one GPW Γ and one k222 test shows grids unchanged (one section, not per k); 0 anchor moves.  DESIGN APPROVED (controller, 2026-11-02): the query is `MakeResolution(eps) -> {cutoff, coarseCutoff, radius}` (a by-value compute, so Make; the third field because the ladder's DEPTH needs the diffuse end in G, which a radius cannot give without assuming Gaussians); eps is RELATIVE to each tail's peak; the s-formula's l>0 margin (2eL/l)^{l/2} is documented and pinned.  TWO STEPS: (1) the ladder object, BIT-IDENTICAL (its basis input stays the exponent range: the ln/exp round trip through cutoff(eps) would move the floor at the ulp level), 0 moves; (2) the ladder and the auto floor consume `MakeResolution`, judged by a sweep, paired with lane A.  OWNERSHIP: built per GEOMETRY POINT (`SolidCalculation::BuildPoint` -- the cell moves in a SolidSession), by ONE free builder `MakeRasterLadder(lat, mol, params)` that the facade and `GPWFactory` both call; `GPWParams` keeps densityEcut/cutoffFactor/ladderFactor and gains an optional `shared_ptr<const GpwRasterLadder>` (set: used; unset: the factory builds one with the same builder).  The evaluator's Gstars field beside the ladder's rows is interim (V-BS-SYMMETRY moves it).  LANDED: `GridResolution` + the Gaussian answer + `tBasisSet::MakeResolution` (lane-s 70576b72, unconsumed).  Step 1's body waits on lane A (GPW_Evaluator.C, SolidCalculation.C, SolidSetup are in its keep-out) |
### D4

Corrected in place by the audit; the row as it stood.

| **D4** | Basis carries the run's SYMMETRY POLICY (`GetDetectedReciprocalOps` on `tBasisSet`, `SetSymmetryOps` on GPW evaluator, `imposeSymmetry` per factory; 9 sites) | Collapses to one `SymmetryPolicy` context when `Records/SymmetryUpgradePlan.md` §3 is plumbed · H2 D4 |

### BM(1)

Corrected in place by the audit; the row as it stood.

| **BM(1)** | `MeshParams::cellKind=Becke` alone gives a DEGREE-5 mesh (defaults 30/1/5 vs `BeckeXCParams` 40/2/29); cost a bogus 40 mHa "symmetry bug" | Make `cellKind` unsettable alone so asking for Becke means the recipe (compile-time) · H2 "cellKind=Becke" |

### D9

Corrected in place by the audit; the row as it stood.

| **D9** (PROGRESS 2026-10-30, B3 R1.4 `02de08b2`: `KerkerPreconditioner` split out; Broyden + the run-11 re-measure remain) | ρ̃ mixer FUSES preconditioner with extrapolator (`PulayMixer` owns Kerker + history; `PolarizedDensityMixer` is a `tDensityMixer`).  End state: residual → per-channel preconditioner → ONE joint extrapolator | Lands WITH N3 / +U; Broyden drop-in; re-measure run 11's (ρ,m) verdict · H2 D9 |

### V1.34

Corrected in place by the audit; the row as it stood.

| **V1.34** 🔶 | `FitContraction<U,TFit>` templated but realised for `<dcmplx,dcmplx>` only; other instantiations fail as a `bad_cast` mid-SCF | RULED shape (3), compile-time: a fitter exposes exactly the instantiations it defines, a caller needing another does not LINK; no capability bool, no cast.  `ConstrainedFF` has the `static_assert(T==double)` precedent · H2 V1.34 |

### D2

Corrected in place by the audit; the row as it stood.

| **D2** | Why is `FourierCD` different from `tChargeDensity`? (pin 6); seeds are a third leg beside `DM_CD`/`FittedCD` | Decide with R1.0 metric face and V1.1b · H2 D2 |

### D-GPWPAIR

Corrected in place by the audit; the row as it stood.

| **D-GPWPAIR** | the GPW (orbital family × fit family) pairing is FROZEN in the engine (`GPW_Evaluator` owns its PW density-fit grid; pin 2: pairings are POLICY at the factory) | becomes a defect the day a second fit family wants the same orbital engine |

**§I.1, D13, BM(1) ✅ (2026-11-06, lane S, sprint step 1, 0 moves).**  §I.1: scalar `GetEpsXc` is pure, and the ¾ exchange virial lives in `SlaterExchange`, the one functional it is exact for (`0f9703db`).  D13: `HGH_LocalPotential` and `HGH_SeparablePotential` are built for one `Z` and throw for any other, a compare beside an exp or erf; the row's other option, dropping `Z`, would take them off the `LocalPotential` face the tests hold (`7c49db6d`, `b1cbd28b`).  It caught two tests: one passing Z=9 to a model with no species, one sweeping Li models over a Si cell on purpose, which now builds them for Z=14.  BM(1): `MeshParams::cellKind` is a `CellKind`, whose implicit constructor is `consteval` and refuses `Becke`, so `MeshParams{.cellKind=Becke}` does not compile; `BeckeXCParams()` is the recipe, and `CellKind::RecipeStated` says one is already there, or the value is known only at run time (`94ad2e07`).

Original rows:

| **BM(1)** | A bare `MeshParams{.cellKind=Becke}` still gives a DEGREE-5 mesh (struct defaults 30/1/5 vs `BeckeXCParams` 40/2/29); cost a bogus 40 mHa "symmetry bug".  The facade path is cured (`SolidCalcOptions::xcMesh` starts from `XCMeshDefault()`); only direct `MeshParams` users can still reach it | Make `cellKind` unsettable alone so asking for Becke means the recipe (compile-time) · H2 "cellKind=Becke" |
| **§I.1** | `GetEpsXc()=0.75*GetVxc()` base default (`ExchangeFunctional.C`) exact for Dirac only — silent-wrong inherited default (LSP) | With whatever touches the functionals first (GGA) · H2 header L60–75 |
| **D13** | Single-species `HGH_LocalPotential`/`HGH_SeparablePotential` silently IGNORE `int Z` (foot-gun behind the retracted "V_long defect") | Drop `Z` from single-species API; only `MultiSpecies_*` models the Z-dispatching face (or store+throw) · H2 D13 |

**V1.34 ✅ (2026-11-06, lane S, sprint step 2, 0 moves).**  Shape (3) realised: a fitter declares its contractions by type.  `ScalarFit<T>` and `DeltaScalarFit<T>` in `FunctionFitter.C`, `Factory<T>` and `MakeDeltaScalarFitter<T>` return them, and `DensitySampler` holds them typed.  The run-time cross-casts are gone from `FittedVxc`, `DensitySampler_Singles` and `DensitySampler_Pair`: a missing instantiation is now a compile error, with the one named refusal kept in `Pair`.  `7694da915`; hub snapshot regenerated in the same commit, on the surface the controller approved.

Original row:

| **V1.34** 🔶 | `FitContraction<U,TFit>` is realised per fitter for `<dcmplx,dcmplx>`, `<double,dcmplx>` (`DeltaScalarFitter<dcmplx>`) and `<double,double>` (`DeltaScalarFitter<double>`), reached by a run-time cross-cast (`RealContraction`, `FittedVxc.C:25`), so an instantiation a fitter lacks still fails as a `bad_cast` mid-SCF | RULED shape (3), compile-time: a fitter exposes exactly the instantiations it defines, a caller needing another does not LINK; no capability bool, no cast.  `ConstrainedFF` has the `static_assert(T==double)` precedent · H2 V1.34 |

**V1.1b ✅ (2026-11-06, lane S, sprint step 3b).**  `FittedVee` is two terms.  `Vee_DFT_Dunlap` keeps `FittedCD`, `ConstrainedFF` and 2·EeeFit − EeeFitFit, and says at `GetEnergy`'s declaration that the density-matrix argument is what keeps a seed out.  `Vee_DFT` holds a `Fitting::GridDensityFit`, a new face beside the hub in `qchem.Fitting.CoulombOperator`, and asks its `CoulombOperator` for the energy: δ gives ½q·v, multipole Tr(DV) − ½⟨ρ̃|ρ̃⟩.  The term passes Tr(DV) in: q·v is NOT that on multipole, since each site's channels hold only its own potential, and building it that way put water 23.5 Ha off.  `itsGridCharge` and its sentinel are gone, and `FittedCD_Factory`'s fitter overload with them.  Neither constructor takes a complex fit, so Dunlap is refused on solids by type.  Merging `Vee_Hartree` into `Vee_DFT` waits for V1.35 / V1.41 (note `lane-s-v11b-two-hartree-terms.md`, table of gaps), so that rename does too.  `ea0a2f2e`.

Original row:

| **V1.1b** 🔶 | `Eee = 2·EeeFit − EeeFitFit` is Dunlap/Coulomb-metric-specific; overlap-metric seed path kept off it only by accident of typing | **RULED (user 2026-11-06):** the Dunlap fit gets named: two Hartree terms (`FittedVee`, or `Vee_DFT`), Dunlap and normal, each creating its own fitter and calling its own 3-centre integrals; structure neutral if G = 0 allows.  Design note first · `doc/HamiltonianSprintPlan.md`, `Records/HartreeFitConsistency.md`, H2 V1.1b |

**R1.0q ✅ FOR NOW (2026-11-07, lane S, sprint step 3; user ruling relayed by the controller).**  Closed on the restated target, one object vends both halves of a term's contraction, so a density's forward and a term's adjoint cannot disagree.  `FittedVee` (6f71e1a6), `Hubbard_U` (6aa8170d) and `FittedVxc`'s adjoint (62c07bd9) are on the `MatrixForward`/`MatrixAdjoint` pair; `tVxc_Quadrature` is on it through its sampler.  `Vee_Hartree` and `OrthoNormalFunctionFitter` stay on `Contract`/`ContractAdjoint` over ONE `Repulsion3C` tensor, which meets the invariant but not the pair's type (V_H(G) is complex and Δm-keyed; the pair returns a real `rvec_t`).  The user: "Yes for now but this is a more general problem of return types. I think there is a solution".  ⚠ The general RETURN-TYPE question is OPEN WITH THE USER: no new type and no G-keyed pair type is to be designed until the user brings that solution.

Original row:

| **R1.0q** ★ | Standing target, restated (lane S 2026-11-06): one object vends both halves of every term's contraction, so a density's forward and a term's adjoint cannot disagree.  Done: `FittedVee` (6f71e1a6), `Hubbard_U` (6aa8170d), `FittedVxc`'s adjoint (62c07bd9; it has no forward, v(ρ(r)) is pointwise nonlinear); `tVxc_Quadrature` is on the pair through its sampler | **Open, one question:** `Vee_Hartree` and `OrthoNormalFunctionFitter` meet the invariant through `Contract`/`ContractAdjoint` on ONE `Repulsion3C` tensor, but not the `MatrixForward` type: V_H(G) is complex and Δm-keyed, the pair returns a real `rvec_t`.  Recommend leaving them and closing this row; a G-keyed pair type is new surface on a tier-1 hub with two clients · H2 R1.0q, R1.0p |

### V-BS-RASTER step 2 (lane A, 2026-11-07)

Landed as `725d9fb91` (the ladder takes the basis's `Resolution`; `relCutoffSafety` moves off `GaussianSharpness` and the MnD evaluator's `kRelSafety` into `GPWTolerances`, with `kRelCutoffSafety` = 2 and its Si SR Γ measurement at the declaration; the grids report files `pairRule` beside `rungGate`; the routing beta reads the run's `fieldSharp`, not a literal 2/3) and `74bb92f75` (a stated value reached the ladder but not the basis, built before `Decide`, and the evaluator refused the run: the recipe binds it now, with tests).  Gate: `GPW_Si.Γ_CP2K` and `GPW_Si.k222_CP2K` grids reports identical to the pre-change sweep (only timestamps differ); landing sweep 1318/1318 short and 13/13 long, anchordiff against main-bc15bfd5 at 1e-10: 0 of 1319 and 0 of 14 moved, so the predicted ulp-level round trip moved nothing.  A deck stating `relCutoffSafety` 3 puts the rung at 3x the reference (Si, 60 Ha at 20); `vet-decks` passes all 65 decks and refuses 0.  Deferred (c), the molecular `logStop` from `Resolution.radius`: OpenWork row with its trigger (the first stated Log/Linear mesh).

Row as it stood: | **V-BS-RASTER** ★ (user + controller, 2026-11-02) | Step 1 is landed: one `GpwRasterLadder` per geometry point (`MakeRasterLadder`), injected; the downcasting audits are gone.  OPEN: (a) the ladder and the auto densityEcut still read exponents (`GaussianSharpness`); `tBasisSet::MakeResolution` exists and nothing consumes it; (b) `RelCutoffSafety` still answers on the evaluator side, ruled to move to the ladder; (c) a solid's `grids` report is the ladder's flat bag, not one entry per grid (FacadeMatrix Solid Prepare cell); (d) the evaluator's Gstars field beside the ladder's rows is interim | Step 2: the ladder and the auto floor consume `MakeResolution(eps) -> {cutoff, coarseCutoff, radius}`, judged by a sweep, paired with lane A; also the molecular radial extent (`logStop`).  Gate: report diff on one GPW Γ and one k222 test · H3 "V-BS-RASTER", `src/BasisSet/Gaussian/Lattice/RasterLadder.C` |

### R1.0r ✅ (lane A, 2026-11-07)

Landed as `dabf2d6a4`.  The imposed group is the detected group INTERSECTED with the ops that map the k mesh onto itself, on BOTH branches of
`ResolveImposition`: the spatial one (`ecc9fe23`) and now the magnetic one, which used to return before the filter and keep the full Shubnikov set.
A Shubnikov set CAN exceed the mesh (MnO AFM-II keeps 8 of 24 on 2x2x1 and on a (0.5,0,0) shift), so it is applied, not argued away.  When ops
drop, the run says so (`[symmetry] the k mesh ... keeps K of the D <group> ops`) and writes `policy.symmetry.kMeshIntersection`.  Unit test
`Imposition.AShubnikovImpositionIsRestrictedToTheMeshToo`.  Sweep lane-a-r10r: short 1320/1320, long 13/13, panel at 4 threads 24/25 (TiO2 k222
over budget, as on every main baseline; the 5 panel-red cases failed for their known reasons); 0 anchor moves vs main-ae36ba40.  No current
magnetic test sits on a dropping mesh; the meshes that drop are spatial (Na k222s, Si k211, Si k222s), filtered since ecc9fe23 and now reported.

Original row:

| **R1.0r** | ρ star-averaged under a BIGGER group than the k-mesh has.  Landed for the spatial group (`ecc9fe23`: `MapsMeshOntoItself` erases the ops from `recipDensity` / `directDensity`, `Imposition.C:71`).  The MAGNETIC branch of `ResolveImposition` returns before that filter, so a Shubnikov run keeps its full set | **RULED 2026-10-29 (user): the INTERSECTION** (a density symmetrized beyond its sampling is not variational, so its forces are not dE/dR).  Apply it on the magnetic branch, or state why a Shubnikov set cannot exceed the mesh · H2 R1.0r |

### V1.41 + V1.35 + V-NOCACHE-DEAD ✅ (2026-11-07, lane S, sprint step 4, 0 moves)

**V1.41 (option C, user 2026-11-06).**  Each term holds ONE current state, built by its refresh; a block query is a pure read,
checked by the `DensityID` it is handed (`DensityID` now lives in `qchem.ChargeDensity`).  Stage 2, one term at a time:
`Vee_Hartree` (`b2da6000`, the field is `RefreshedField(id)`, which throws on a density the refresh did not see),
`tVxc_Quadrature` (`f1dc5c08`, a `Refreshed` record of v^σ, the Fock source and the group residual), `Hubbard_U`
(`db7097ed`, the keep-n branches gone: a density with no density matrix behind it has n = 0 unless frozen, proved over 16 Γ_U
tests at 4 threads), the HF terms (`7f825d12`, a `RefreshForDensity` on `tDynamic_HF_HT<T>`), the molecular fitted terms
(`3e073721`, `Vee_DFT`/`Vee_DFT_Dunlap` read the refresh's fit; `FittedVxc`'s ε fit moves into `GetEnergy`).  Stage 3:
the duplicate `size_t` serials are DensityIDs (`fe069235`); `HT_SlotOwner::PrepareSlots` became
`HT_BlockOwner::BuildBlocks(bs, cd)` (`56e22fca`, user: "keep the name honest"), which the fold calls after every term's
`RefreshForDensity`: a dynamic term rebuilds every block for its `BlockSpins()` there, an energy refresh (bs = null) builds
nothing, and static blocks still fill on first read (they never change).  `InvalidateCache` is gone; a Hubbard U/α write
resets the term's own stamps.

**V1.35.**  The mixed corner is not a type: the block face is `tDynamic_CC<T>::GetMatrix(bs, s, DensityID)` and a real TRIM
block goes through the ordinary `tDynamic_CC<double>`/`tStatic_CC<double>` faces (`aecb2863`: `Dynamic_HT_RealBlock`,
`Dynamic_CC_RealBlock` deleted, `RealBlockEnergy_CD::DM_ContractE` takes a `tDynamic_CC<double>`; `4e6695d3`:
`Static_HT_RealBlock` deleted, the static `*R` twins are `MakeMatrix` overloads, a CRTP `Static_HT_RealBlock_Of<D>` routes
the real block of `Kinetic<T>`/`IonIon<T>` to one `template<class U> MakeBlock`).  No `*R` method is left.  No `TRun`
parameter was needed: once the block signature names no run scalar, the two-parameter template has nothing to carry.

**V-NOCACHE-DEAD.**  `tDynamic_HT_Imp_NoCache<T>` deleted with V1.35 (`aecb2863`).

**Pin 32.**  No fitted term changed its H form: `Vee_Hartree` (GPW) is Oᵀ K O, `Vee_DFT_Dunlap` Cᵀ G⁻¹ C, `Vee_DFT` Oᵀ K O,
the quadrature XC Oᵀ f′(O D); step 4 moved WHERE their state is built, not what it is.

**Gates.**  Short 1341/1341 vs main-95927d22 and long 13/13 vs main-2bdb1256, 0 moves at 1e-10; panel|periodic at 4 threads
24/25, 0 moves (TiO₂ k222 Kerker_Pulay over budget, as on every main baseline); the 5 panel-red cases failed for their known
reasons (NMaxIter cap; Si m = 0.19), no throw.  RelChecked clean; vet-decks 65/65.

**Timing** (`MnO_AFM2_free`, 4 threads, quiet box; `~/Code/qchem6-runs/MnO/lanes-h4-*`).  Before = main 09eb3caa (frozen
rundeck), 4:01.8 wall; Etot -61.30311314 Ha in every run.  The first after-run (a3a95ffb) caught a regression: the
energy pass (`scf: total energy`, x25) went 1.18 -> 3.58 s because `tVxc_Quadrature`'s refresh built v^sigma on the whole mesh
for the energy-only refresh too; fixed in `3a3a657c` (v^sigma and the f_xc seed built in its `BuildBlocks`, the Fock refresh
only).  After the fix, step 4's own buckets: energy pass 1.18 -> 1.12 s, Fock build (assembly + eager refresh) 1.03 -> 0.96 s,
i.e. neutral; wall 3:41.0, the rest of the gap being main's setup levers (short-PP, 1E sums, mesh) and run-to-run noise (the
identical pair scatter/gather moved 9% between the two after-runs).

Original rows:

| **V1.41** ★★ | **The Hamiltonian carries density-derived STATE, keyed implicitly to "the density I saw last"** (user 2026-10-27).  V_H, the XC ρ/fit, Hubbard occupations and per-irrep matrix caches live inside the terms.  Stage 1 is landed: `tHamiltonianAt<T>`, identity a strong `DensityID`, the Fock loop threaded on it.  Still in the terms: `Vee_Hartree::CoulombField(cd)`, `Hubbard_U::EnsureOccupations(cd)`, `tVxc_Quadrature::ChannelRasters(cd)` and `itsFockSource`, which recompute or look up per block.  RULED (user 2026-10-27): the block path takes the density's ID, not the density, so block code cannot compute from ρ; the term-level interface is `MakeMatrix(bs, s, DensityID)` | Stage 2: move each term's density-derived state into the value, one term at a time.  Stage 3: delete the caches, stamps and `newCD` from the terms.  Plan with V1.35 (the `*_RealBlock` caches) · `doc/KAxisPlan.md` P2, H3 "V1.41" |
| **V1.35** ★★ | `Dynamic`/`Static` and the BLOCK SCALAR are orthogonal axes, fused: `Dynamic_HT_RealBlock` is the mixed corner (block double, run dcmplx), so cross-axis capabilities are declared twice.  Cure: two-parameter `tDynamic_HT<TBlock,TRun>`; `*_RealBlock` faces vanish.  TWO-library campaign (`Dynamic_CC_RealBlock` too) | Prereqs: R1.0q first term ✅, +U scalar-generic ✅, **V1.34 ruling (shape 3) still to be realised**.  THEN plan V1.35 (not an increment).  Finish line: the `*R`-suffixed methods gone (today `MakeMatrixR` at 18 sites, `GetEMatrixR` at 3; `GetMatrixR` is already gone, and the comment at `Hamiltonian.C:67` still says 31).  A term inheriting both instantiations writes one explicit `PrepareSlots` · H2 V1.35, V1.35a |
| **V-NOCACHE-DEAD** | `tDynamic_HT_Imp_NoCache<T>` has no user, only its definition and aliases (`HamiltonianTerm.C:179`, `:329`; lane S 2026-11-06) | Delete with V1.35, which rewrites that file |

### V-FACADE-STATE ✅ (lane A, 2026-11-09)

| **V-FACADE-STATE** | save / restart / exact resume existed for solids only (`SolidState`, `SolidCalculation::Restart`); a molecular run could not be saved and resumed.  `UTCalculation` FacadeMatrix `SaveRestartRoundTrips` held this as an expected failure for atom and molecule | USER RULING on the shape (via lane G, 2026-11-02): the abstract `Calculation` has a virtual SaveState (and its restore) writing what every kind shares: the iterator's wave-function blocks (D/C/ε/f per Irrep), the run summary, the basis, the file framing.  Each concrete facade overrides, calls the base, and adds its own.  **DONE**: `qchem.SCFState` (the shared half), `Calculation::SaveState` / `JudgeState` / `RestartedFrom` public, the protected `RecordState` template method (the design's "protected SaveState(StateRecord&)", renamed so it does not hide the public one), `JudgeRestart`; the solid migrated onto it (format `qchem-state 2.0`, 1.x still read); molecule and atom `Restart` / `PrepareRestart`; both FacadeMatrix cells green.  Record: `OpenWork_History5.md` "A molecule's wavefunction cannot be saved or restarted" |

### V-FACADE-SETUP ✅ (lane S, 2026-11-16)

Landed on main as fcc7304e (lane commit 5d249e3f6), 0 movers.  New module `qchem.SetupDecisions` (`src/Calculation/SetupDecisions.C`):
`ResolveSpinChannels` (the multiplicity -> nUp/nDown rule and its refusals, one wording for every kind), `ResolveRunSeed`,
`AcceleratorTypeByName`, `DIISEngageGate`, `RequireVxcAdmitted`; `MoleculeSetup` and `SolidSetup` call it, the atom calls `DIISEngageGate`.
Deliberately left: whether a multiplicity makes the run POLARIZED stays per facade (molecule > 1, solid >= 1: V-FACADE-OPTS); the atom has
no setup yet and its unknown accelerator name still falls to DIIS (V-FACADE-PARITY decision 2, `side-session-notes` scope note).

Original row:

| **V-FACADE-SETUP** | `MoleculeSetup` and `SolidSetup` each re-derive the same decisions -- spin bookkeeping (`CalcOptions` multiplicity parity check vs `SolidSetup`'s `SpinChannelCounts`), seed choice, accelerator assembly -- so a fix to one (the multiplicity-1 odd-count refusal, f59c7f65) must be checked by hand against the other | the structure-neutral decisions in ONE place both setups call; structure-specific setup only for geometry (k-mesh, cell, symmetry detection) |

### D4 ✅ (lane S, 2026-11-16)

`GPW_Evaluator::SetSymmetryOps` is gone: the imposed crystal ops are the evaluator's ctor argument `symOps`, with NO default (a
forgotten one is a compile error, never a silently free evaluator; the `GPW_IBS` factory ctor states `{}` for a free run).  0 movers.

Original row:

| **D4** | Most of this went with V-BS-SYMMETRY (the policy is `ResolveImposition`, `tBasisSet` only records it).  LEFT: `SetSymmetryOps` on `GPW_Evaluator` (`GPW_Evaluator.C:201`, called from the `GPW_IBS` ctor), a setter where a ctor argument belongs | Pass the ops through the evaluator's ctor · H2 D4 |

### D-BASISCACHE-FANIN ✅ (lane B, 2026-11-18)

Landed on main as 2f73d49b (lane commits 27ae3f477 code + hub snapshot, a34e33f03 docs; together with the stale-import
removal 10020ace2), 0 movers: short 1740/1740, long 19/19, Release and RelChecked green.  The cached Gets (`Overlap`,
`Kinetic`, `Overlap3C`, `Repulsion3C`, `RestMass`) are pure virtual on their faces; `Cache()` / `CacheIndex()` live on the
internal data-free `qchem.BasisSet.Internal.CacheSlot` (`IrrepBasisSetImp` its one implementer, plus `SharesCacheWith`,
which ERI4's `RequireSameParent` now asks); the mixins `CachedOverlap<T>`, `CachedKinetic<T>`, `CachedFit3C<T,TFit>` and
`CachedRestMass<T>` implement them, each `protected virtual CacheSlot` before its public face, listed in the family mixins
that supply the matching `Make*`.  Blast: BasisCache 382 -> 180 TUs (predicted ~169: the mixin modules carry the families'
own edges), ERI4 400 -> 195, Cache4 411 -> 211, PrimitiveStore 407 -> 215, Cache2 415 -> 217.  Record:
`doc/Records/BuildBlast.md` §"D-BASISCACHE-FANIN".

Original row:

| **D-BASISCACHE-FANIN** (user 2026-11-18, option (a): "Yes I agree I also lean toward 2.  IrrepBasisSetImp has historically been (almost) everything except integrals.  Good plan.") | `IrrepBasisSet_IDs` declares `Cache()` / `CacheIndex()`, so a face 381 TUs import carries `qchem.BasisSet.BasisCache` and with it ERI4 / Cache4 / PrimitiveStore / Cache2 (~400 TUs each) | **BUILT on lane-b-cache 2026-11-18** (BasisCache 382 -> 180, ERI4 / Cache4 / PrimitiveStore / Cache2 ~400 -> ~200; details `doc/Records/BuildBlast.md` §"D-BASISCACHE-FANIN"); the ✅ moves to H3 when it lands.  The design: The cached Gets (Overlap, Kinetic, Overlap3C, Repulsion3C, RestMass) go pure virtual on their faces.  Cache() / CacheIndex() move to a new internal data-free `CacheSlot` (IrrepBasisSetImp its one implementer).  Internal mixins `CachedOverlap<T>` / `CachedKinetic<T>` / `CachedFit3C<T,TFit>` / `CachedRestMass<T>` (each `protected virtual CacheSlot` BEFORE `public virtual <face>`, the cross-cast trap) implement them, listed in the family mixins that supply the matching Make*.  ERI4 `RequireSameParent` becomes a CacheSlot query.  Regenerate the hub snapshot citing the ruling; 0 movers.  Payoff: BasisCache 382 -> ~169, ERI4 / Cache4 / PrimitiveStore / Cache2 ~400 -> ~200 (`scripts/import-blast`) · `doc/Records/BuildBlast.md` §"Item 3 (2)" |

## Tracker sweep 2026-11-19 (lane A, from the controller's audit): OOD-SOLID-Cleanup + CleanCode rows closed or cut, verbatim

### V-FACADE-PARITY ✅ (closed 2026-11-19, tracker sweep, from `OOD-SOLID-Cleanup.md`; P0-P5 + step 6 landed 2026-11-17..19: 948d82334, 68411ea59, ec56dd366, 6a8583b52, 6169fbc03, 53905a85b)

Original row:

| **V-FACADE-PARITY** ★★ (user 2026-11-02: *"if the OOD/SOLID decoupling was really working there should be almost nothing that works for solids and not for molecules, or the other way around"*) | The three facades (`AtomCalculation`, `MoleculeCalculation`, `SolidCalculation`) each orchestrate setup → build → converge in their OWN code, so a capability lands on one and not the others.  The abstract `Calculation` exists but is still nearly empty (`Consumes`, `ReportResult`): no step has moved up.  Geometry is the one legitimate asymmetry | SHAPE (user 2026-11-02): TEMPLATE METHOD: `Calculation` implements the policy as a sequence of virtual calls, each step pure virtual or defaulted, one structure-neutral pipeline setup → Prepare → Converge → Restart.  Each step flips cells of `UTCalculation` `Facades/FacadeMatrix.Cell/<Kind>_<Capability>` (`ExpectedFailure` in `src/Calculation/tests/FacadeMatrix.C`; today Solid Prepare is V-BS-RASTER's, the atom and molecule Deck cells V-FACADE-OPTS's; the Save cells went green with V-FACADE-STATE, 2026-11-09).  RULED: drivers own the runs and a facade only writes into the one its caller opened.  The `InSection("basis")` cursor gates are PARKED until this row lands · H3 "V-FACADE-PARITY" |

### V-FACADE-OPTS ✅ (closed 2026-11-19, tracker sweep, from `OOD-SOLID-Cleanup.md`; one `RunOptions` tree (`RunOptions.C`), one `AcceleratorOptions` (39d90d7ee))

Original row:

| **V-FACADE-OPTS** | Five option structs for one concept: `CalcOptions` / `AtomCalcOptions` / `SolidCalcOptions` (`MoleculeSetup.C:39`, `AtomCalculation.C:47`, `SolidSetup.C:60`) and `AcceleratorOptions` / `SolidAcceleratorOptions`; the deck reads only the solid ones (`Deck.C:57`: "a molecule -> a molecular run, not yet supported by the deck") | one options tree, structure-neutral at the top with a geometry-specific sub-block; the deck reads it for molecules too (molecular decks); the GUI/binding then has ONE route per knob.  DONE so far: every accelerator knob on both structs (lane A, 5221e1dc); every accelerator files what it was BUILT with (`accelerators` rows, Ladder `rungs`; lane S f899a9b4) -- the matrix's atom + molecule knob cells hold.  LEFT: one options tree; molecular/atom decks (two expected-failure cells).  Absorb in the tree: `CalcOptions::basisFile` (a .bsd path instead of the shipped file `basis` names; lane G's BSE round, 2026-11-10), the molecular twin of `GaussianBasisRecipe::file`, as ONE basis-file knob for both |

### D2 ✅ (closed 2026-11-19, tracker sweep, from `OOD-SOLID-Cleanup.md`; cfd67b6dc retired the `FourierDensity` face: every client asks `tChargeDensity::Project`)

Original row:

| **D2** | Why is `FourierDensity` (was `FourierCD`) different from `tChargeDensity`? (`doc/Pins.md`, "formerly pin 6"); seeds are a third leg beside `DM_CD`/`FittedCD` | **TARGET (user 2026-11-07): `FourierDensity` becomes a `tChargeDensity`; Fourier is an implementation detail.**  `GetFourierDensity(fit)` is "ρ's coefficients in this fit basis", which is the V-ONE-OF-N coefficient record, so the separate face and `FourierDensityBase<T>`'s conditional base go.  Closes inside V-ONE-OF-N; lane S's note shows the `ChargeDensity` hub surface first · H2 D2 |

### V-ONE-OF-N ✅ (closed 2026-11-19, tracker sweep, from `OOD-SOLID-Cleanup.md`; items (1)-(4) landed: 10c3d93ed, ab2d2fbd3, 78f32bd3f, c86984fad, e9545a277, cfd67b6dc; the house shape is CLAUDE.md "One result, several realizations")

Original row:

| **V-ONE-OF-N** (user 2026-11-07: the general return-type problem) | one operation whose result takes one of several realizations, chosen by the producer: `Projector3<T>` holds dense ⟨ab|c⟩, PW columns + kernel, and matrix-free closures, exactly one group populated (the name is stale: it is a 3-, 2- or 1-index object).  It recurs: `R1.0q` closed FOR NOW because `MatrixForward::Forward` returns `rvec_t` and V_H(G) is a `ΔG_Map`; `FittedVee`/`FittedVxc` coefficients as values (Gaussian `rvec_t`, δ on points, PW in G); `BasisSet::Overlap` for a sparse PW orbital basis (dense, diagonal, or identity); `V-BLOCKED-MATRIX`'s two maps, one empty | user's chosen shape: a record with every realization, one populated, over inheritance + casts or `std::variant` (no canonical pattern name; nearest: a discriminated union whose tag is implied by which member is non-empty, Stroustrup's "fat interface" on the data side).  Risk is a client reading the wrong member, kept safe by the sweep.  For the design note: (1) clients go through dispatching functions (`Contract`, `ContractAdjoint`), never the members, so the populated group is a private detail; `IrrepCD` reads `dense` directly today; (2) a mismatch THROWS, not asserts (CLAUDE.md: an assert is dead in Release), so `Contract`'s `assert(g.dense.empty())` becomes a throw; (3) an identity or diagonal realization is a member too, so `Overlap` of an orthonormal PW basis is O(1) and a client asking for a dense matrix gets one built; (4) a name for the coefficient record, then `MatrixForward` returns it and `Vee_Hartree` joins the pair (reopens `R1.0q`).  Not a sprint step-4 blocker: `GetMatrix`'s real/complex split is the template `T`, not a realization · `src/BasisSet/Projector3.C`, `src/Fitting/` |

### V-XC-ONE-TERM ✅ (closed 2026-11-19, tracker sweep, from `OOD-SOLID-Cleanup.md`; `tVxc_DFT<T>` landed (758f5c404), the ρ axis retired (2a992c0da); the row read "OPEN: none")

Original row:

| **V-XC-ONE-TERM** (user 2026-10-31: "Is there a good reason why molecular and solid Vxc terms need to be distinct?" -- no) | **THE ρ AXIS IS RETIRED (user 2026-11-15, pin 28): `xc.rho fit` on an inexact fit is refused at setup, the projecting samplers are deleted (`OverlapProjectedDensitySampler`, the periodic A1 projection, the PW ball at Becke points over GPW), and pin 28 is enforced FAIL CLOSED: an XC energy enters only through `EnergyBreakdown::AddXC` with a certificate = the density's `HasNoFitComponent()` (true only in `IrrepCD_Core<T>`) AND the sampler's pointwise source, or a named exception route (cusp/shadow/`fit=mix`, `DMsrc`, CP2K parity); a sampler gate measures every certificate against pointwise ρ[D].  The Pρ anchors below are history.**  ONE XC term class template remains, **`tVxc_DFT<T>`** (renamed lane S 2026-11-15; aliases `rVxc_DFT`/`cVxc_DFT`); its old periodic subclass `Vxc_Quadrature` is folded in, the real TRIM block and the ALDA response now a `<dcmplx>`-only mixin `Vxc_DFT_BlochFaces`; `FittedVxc` is RETIRED (lane S, 2026-11-15: the molecular / atom A1 ρ[D] and multipole cells run `tVxc_Quadrature<double>` over the fitted-potential sampler, E the exact XC of ρ[D], v fitted for H; its ε fit for E is gone, so the A1 ρ[D] anchors moved 1.2-4.8 mHa onto the exact-XC value: water −2.1 μHa from PySCF, O₂ +7.5 μHa and F₂ PP +93 μHa above our δ cell).  `UTHamiltonian VxcProductSpace` is the gate.  Its 39-cell table reached target at step 6 and was RETIRED with its ratchet (lane S, 2026-11-15, user ruling Q3): now the admission rule alone (27 values, `AdmitVxc` = the rule over the whole space, case (b)), one H = dE/dD FD gate per strategy × grid kind (three new δ-singles gates at Becke, uniform and radial points), the pin-28 certificate gate, and six productions.  Step 3 landed: `XCρ {Exact, Fit}` rides `XCRoute` through the molecular/atom factories; A1 × Pρ runs the ONE term through `OverlapProjectedDensitySampler` (E = Σ w e(Pρ), H = dE/dD to 2.5e-9 by FD); A1 × ρ[D] (the Gaussian × δ cell, `FittedVxc`) runs WITH a pin-32 warn and GDM/Ladder refused by name (`qchem.XCRhoPolicy`).  Pin-10 re-judgement of the new anchors against an independent PySCF Pρ route (`scripts/pyscf_prho_oracle.py`, first-order in the projection): water LDA DZVP −75.8990131 vs −75.8977494 (1.3 mHa below), F₂ PP −48.2067928 vs −48.2066617 (0.13 mHa below) -- below because ours is the SCF minimum of the Pρ functional.  Step 5 landed: the radial-only point set is STATED (`qcMesh::AngularKind::None`, one direction at 4π; the atom's default, its old spelling Lebedev at degree 0 read as None on the atom), `Structure::HasFullRotationSymmetry()` (true on the Atom: its open shell is spherically averaged) feeds pin 30, so `AdmitVxc` refuses it on a molecule or a solid (H_R = O(3)); the 9 radial cells and the atom A1 × radial × Pρ cell (with its solid / molecule refusals) reach target; and the atom SCF's δ fit reads the blocks' RADIAL face (R1.0 step 2 ruling, user 2026-11-14), never their 3-D `op(r)`.  I3 landed (step 4): the plane-wave ball at Becke points, `FitAtPointsDensitySampler`, a decorator over the raster strategy's exact forward/adjoint pair (the ball's series synthesized at the points, its exact adjoint projected back: H = dE/dD, FD 7e-14 on PW orbitals, 1e-10 abs on a GPW block); the solid door now carries the ρ axis (`XCRoute`), so over GPW orbitals PW × Becke runs at Pρ and refuses ρ[D] by name (user ruling 2026-11-14, option (ii): that is the δ cell), and PW × raster refuses Pρ as before.  Step 6 landed (lane S, 2026-11-15): the periodic A1 fit -- the A1_exch set on the cell's sites, lattice-summed at Γ as a REAL Γ GPW block the facade builds (the Hamiltonian library does not link the Gaussian factories; the complex lineage's fit factory cannot return a real fit without a hub change) and the sampler holds; analytic lattice-summed S, its near-singular modes dropped and reported; point values streamed.  Pρ = `FitAtPointsDensitySampler` over `GaussianFitSpace` with the whole pair on the XC points (the δ basis there; R = Φ_X S⁻¹ Φ_Xᵀ w, self-adjoint in w: H = dE/dD, FD ~1e-12 rel on Becke and uniform; the metric gap ‖S − Φᵀ w Φ‖/‖S‖ reported -- 1.8e-5 on a production Becke mesh; a first cut integrated ⟨f_a|ρ⟩ on the GPW raster, which cannot resolve A1's tight functions: min Pρ −1.7 on F2); pin-10 twin F2 in a 16-bohr box: A1 − δ −5.03 mHa vs the molecule's −4.90, min Pρ −0.4386 vs the molecule's −0.4391 (the A1 Pρ MODEL on a PP valence density, OpenWork row); ρ[D] = `FittedPotentialDensitySampler` (the one term, v fitted -- the shape `FittedVxc` retires into), GDM/Ladder refused by name, Auto picks DIIS (a reported row); A1 is admitted over PW orbitals too (δ serves any family); a cost policy prints the streamed range beside the memory available.  OPEN: none in the table; multipole × Pρ throws (OpenWork row) | ONE term, RULED name **`Vxc_DFT<T>`** (user 2026-11-03; today only the report key says that), the fit basis and the grid its strategies; the exact-exchange `Vxc` is **`Vxc_HF`** and the HF Coulomb `Vee` **`Vee_HF`** (lane S, 2026-11-15).  The A1 fit stays as a strategy (pin 30).  Solid ρ axis (lane S 554a65d4 + 4a972a43, 2026-11-10): the deck `xc` object (`xc.rho`; `vxcFit` → `xc.fit`, the flat key refused by name); `xc.rho exact` is honoured on every solid cell (PW orbitals: the ≥ 4 Ecut ball holds every pair; GPW: the raster collocates ρ[D]); `xc.rho fit` is reported exact on δ and on the PW ball over PW orbitals, and REFUSED by name on the GPW ball (no ball holds a Gaussian pair product, so Pρ is unrealized there).  `tVxc_DFT<T>` LANDED (lane S 2026-11-15; user: "the t prefix is fine").  The shrink LANDED with admission stage 1 (lane S 2026-11-15): `qcMesh::ImposedSymmetry` (two flags, ⊆ as implication) beside `MeshParams`, `ImposedBy` for every fit and point set, `GroupOf(Structure)`, and `AdmitVxc` = H_fit ⊆ G and H_points ⊆ G plus case (b).  Admission stage 2 LANDED (lane S 2026-11-15, user ruling Q2): `Structure::Admits(ImposedSymmetry)` replaced `HasTranslationSymmetry` / `HasFullRotationSymmetry`; `FIT_SF_ABS::Imposes()` (pure, every fit class) and `DensitySamplerBase::Imposes()` (the whole realization: on a solid the A1 cell is a δ basis inside a Gaussian fit space); both Vxc builders throw `logic_error` when the built sampler differs from the pre-flight `ImposedBy`.  (**Superseded 2026-11-15**: the user's 2026-11-05 "every combination XC {δ, Gaussian} × ρ {δ, Gaussian}" -- the ρ axis is retired, pin 28) · H3 "V-XC-ONE-TERM", `src/Hamiltonian/Internal/{Terms,PWTerms}.C`, `src/ChargeDensity/DensitySampler.C` |

### R1.0 (step 2) (stubbed 2026-11-19, tracker sweep, from `OOD-SOLID-Cleanup.md`; the same item as the `doc/OpenWork.md` §2 row, which is kept)

Original row:

| **R1.0 (step 2)** ⏸ | Atomic `op(r)` is fake.  RULED 2026-11-14 (user): the radial half is DONE (V-XC-ONE-TERM step 5, lane S: the atom SCF's δ fit reads the radial face `ImplicitAngular_IBS`, which STAYS as the honest radial face); the fake 3-D face is REPLACED, not dropped, by an honest display-only `op(r)` (real Y_lm, 2l+1 values per radial function, honest gradient) | the OpenWork §2 row **"Atomic orbitals in the GUI's 3D view: an honest atomic op(r)"** · H2 R1.0 |

### V-SYM-SEQUESTER-OPS piece 1 ✅ (stubbed 2026-11-19, tracker sweep, from `OOD-SOLID-Cleanup.md`; d75fed558)

The text cut from the live row:

  **First piece (scheduled, user 2026-11-08):** `doc/OpenWork.md` §3 row "The raster star-average's ops live on the fit BASIS": the k-composite holds the GROUP and asks `group.StarAverage(field, rep)` for the raster ρ and for ρ̃ (V-ONE-OF-N D2's `PairProjector::StarAverage`), with lane S after V-ONE-OF-N 3c.  ✅ LANDED 2026-11-09 (d75fed558 + the seed fix): `Symmetry::StarGroup` + `StarField`, ρ̃ and raster both asked through the group; what still travels is `doc/OpenWork.md` §3 "Star-average remainders" (directDensity to the GPW folds, `FoldedMesh::Symmetrize`).

### D-CALC-DOUBLE-SCF ✅ (closed 2026-11-19, tracker sweep, from `CleanCode.md`; 6169fbc03, V-FACADE-PARITY P5: no converging constructors)

Original row:

| **D-CALC-DOUBLE-SCF** (found 2026-10-29; the constructor overload LANDED the same day, `M_DFT` O₂ and `A_PG_DFT` migrated) | `qchem::Calculation`'s constructor converges on DEFAULT `SCFParams` (so `Energy()` is ready on return); a caller with its own recipe then calls `Converge(par)` and pays a SECOND full SCF -- `Si2_PP_U`, the box tests' finite references, most molecular tests | REMAINDER: migrate the other construct-then-`Converge(par)` callers onto `Calculation(st, opts, scf, acc)` · `src/Calculation/Imp/Calculation.C` ctor |

### D-BOUNDED-ANCHOR ✅ (closed 2026-11-19, tracker sweep, from `CleanCode.md`; fd28aec53; 6169fbc03 / c93602541)

Original row:

| **D-BOUNDED-ANCHOR** (user 2026-11-17: "looking at the energy or energy shifts after 2 iterations is meaningless") | `scripts/anchordiff` reads the last printed `Etot` of EVERY test, so a `BoundedSCF` test (a deliberately capped SCF that is not its subject, e.g. the 2-iteration `DegenerateFillPolicy` boron/Si cases) shows up as an energy mover whenever its seed changes (lane B's spin-SAD table, -2e-5 Ha: noise in a mover table) | **(1) DONE on lane-b fd28aec53 (2026-11-17):** `BoundedSCF` prints a marker (`[bounded SCF] <why>`) and `anchordiff` drops that test's energy and iteration count, listing it as "bounded, not compared"; (2) where the bounded SCF exists only to reach a pre-iteration policy row, call `Calculation::Prepare` instead and run no SCF -- **DONE where it applies on lane-s 6169fbc03 (2026-11-18, P5):** `GPW_Si.Γ_Imp_Schema` and `Γ_RunsReal` are Prepare-only; the four `DegenerateFillPolicy` cases STAY bounded, because `ResolveDegenerateLevelFill` files its row at the start of each converge stage (it reads that stage's settings, which `Converge(SCFEdit)` may change), not at Prepare.  The scope also prints `[bounded SCF end]` (2026-11-17), and `anchordiff` skips only the lines between the markers: a test keeps the anchor of its converged arms (4 of the 23 bounded short-sweep tests, e.g. `GPW_Si.Γ_eqCplx` arm (2)), and only one with nothing left outside, or a marker-free baseline, is "bounded, not compared" |

### D-SOLID-ACCEL-NAME ✅ (closed 2026-11-19, tracker sweep, from `CleanCode.md`; 390e64b0b, V-FACADE-PARITY P2: the accelerator type has one home, `RunOptions::accelerator`; `Setup::accelerator` documents "a solid may leave it Auto")

Original row:

| **D-SOLID-ACCEL-NAME** (lane S, 2026-11-18, audit B2) | The solid's `Setup::accelerator` names a type that may not be the one that runs: its `Auto` is resolved PER STAGE (`ChooseAccelerator`, `MakeAccelerator`), so `SolidCalculation` reads `opts.accelerator` / `opts.recipe` (`Imp/SolidCalculation.C` ctor, `Prepare`, `PrepareRestart`) and the resolved member goes unread.  On the atom and the molecule `Setup::accelerator` IS what runs | make the solid's `Setup::accelerator` say `Auto` ("resolved per stage") plainly, with that sentence at the declaration, so it never names an accelerator that does not run · `src/Calculation/Setup.C`, `Imp/SolidSetup.C` |

### D-BASISCACHE-FANIN narrative (cut from D-BUILD-BLAST 2026-11-19, tracker sweep, from `CleanCode.md`; the row's own ✅ is above)

**The BasisSet `.Internal.` fan-in: RULED 2026-11-18, option (a), row D-BASISCACHE-FANIN:** `IrrepBasisSet_IDs` declares `virtual const BasisCache& Cache() const=0`, which forces `import qchem.BasisSet.BasisCache` into a face 381 TUs import; cutting that edge would take ERI4/Cache4/PrimitiveStore/Cache2 from ~400-415 to ~200, but the face-level cached accessors (Overlap, Kinetic, the 3-centre pair, RestMass) read `Cache()` through the face, so the fix changes the base of tier-1 hubs; inventory and options (a)-(c): `doc/Records/BuildBlast.md`.

### R1.0n/o ✅ (closed 2026-11-20, lane S, from `OOD-SOLID-Cleanup.md`; dd12bd4f7 step 1, 68296eef7 step 2)

| [G1] **R1.0n/o** | basis-side nullable vendor: `GetRhoOnGrid` signals "none" by empty vector | **RULED (user 2026-11-07): the question itself is wrong.**  "ρ on the fit basis's grid" assumes every fit basis has a grid: a Gaussian fit has none.  For a δ or PW fit the basis IS a point set, which is NOT the integration mesh that non-linear integrals (Vxc projections) force on us; never conflate the two.  So the clients (`DensitySampler_Pair`, `DensityMixer`, `FieldMixer`, `PolarizedDensityMixer`) ask for ρ's coefficients in the fit basis (the V-ONE-OF-N record), and a client that needs ρ at integration points asks for that on the mesh (ρ[D], pin 28).  Closes inside V-ONE-OF-N · H2 R1.0n/o |

**How it closed.**  A density's raw ρ_DM on a plane-wave fit's raster is ⟨δ_g|ρ⟩, so it is asked through the one projection face: `density.Project(*BasisSet::MakeRasterDensityProjector(fit)).Vector()`.  The projector's per-block forward is the block's `applyRaw`, it owns the composite's real-space star-average, and an empty vector means "no D" (a seed), which the sampler meets with the ball route as before.  Step 1 moved the ρ̃ mixers; step 2 moved `DensitySampler_Pair`, rewrote `CanMixInGSpace` to ask the basis (every block a periodic `Orbital_DFT_IBS`) and the seed, and deleted `qchem.ChargeDensity.RasterDensity`, `IrrepCD_Fourier`, `Composite_Fourier` and every `GetRhoOnGrid` forwarder (hub re-export trimmed, user 2026-11-05).  Sweep: 0 energy movers at 1e-10, but 13 iteration-count movers plus 1 on the panel.  These were NOT roundoff of summation order (the first READY said so, wrongly; controller audit 2026-11-20): the raw forward inherited `MatrixForward::FactorPays()`'s default `true`, so `FactoredRho::Project` fed it a pstrf-rebuilt LLᴴ instead of D.  Fixed in 320b86a55 (`RawRasterForward::FactorPays()` = false); traces then byte-identical to main, and the landing sweep on main 38e239f7b gave 0 movers on short, long and panel (the 14 'movers' of the first READY included one serial-vs-4-thread baseline mismatch).  The trap is CleanCode D-FACTORPAYS-DEFAULT.

### D-MUTABLE-STATICS (partly closed 2026-11-23, lane B 78e621788, from `CleanCode.md`; the remainder stays in the row)

The row as opened (controller 2026-11-22):

| D-MUTABLE-STATICS (user 2026-11-22: *"a static bool use of static variables requires careful justification"*; CLAUDE.md Memory & ownership) | About 15 mutable statics in `src` (rough grep, controller 2026-11-22). JUSTIFY (write the reason + thread safety): `ChargeDensity.C` theClock, `Common/InstanceToken.C` theSerial (atomic IDs); `StructureData.C` dbs/cache, `ChargeDensity/Imp/AtomicDensity.C` cache, `Calculation/Imp/PseudoAtomOrbital.C` cache (pure-function caches). REMOVE / MOVE INTO THEIR OWNER: warn-once `Structure/Imp/MeshFactory.C:504` warned (OpenWork §3 row, a library substitution) and `ChargeDensity/Internal/Imp/IrrepCD.C:400` nWarned; previous-iteration diagnostics `WaveFunction/Internal/Imp/IrrepWF.C:69` prev/prevN and `IrrepCD.C:309` prevU; the MnD test overrides `PG_Cart_MnD/Evaluator.C:1634,1635,2114` (side channels around the evaluator face); `Symmetry/Atom/Internal/Imp/SphericalQNs.C:46` start. CONSTEXPR (trivial; old pre-C++11 style): `PG_Cart_MnD/Internal/Imp/Hermite2.C:70` eps, `BasisSet/Internal/Imp/ERI4.C:57` eps. | first a precise audit (the grep above is crude); then one commit per group, 0 movers |

**How it closed.**  A precise audit (grep for function-local `static`, `static` class data, namespace-scope and `thread_local` mutables, each hit read in context) found 34 sites in 24 groups.  Against the CLAUDE.md rule (acceptable: an atomic monotonic ID, a cache of a pure function of fixed inputs; not acceptable: warn-once flags, tuning knobs, test overrides, previous-iteration state; a constant is constexpr):
- CONSTEXPR: Hermite2 eps, ERI4 eps, SphericalQNs start (the row had it as REMOVE: it is never written), the Polarization SPDF table.
- REMOVED: `SCFIterator::ReportBandGap()` and `DensitySampler::ReportGridCharge()` (process-wide toggles nothing set; the second print is now the Diagnostics id `grid_charge`); `Env(name, legacy)` (a warn-once alias with no production caller); IrrepWF's dump_h `prev`/`prevN` (also WRONG at several k: it diffed against the last block of the same size; now the block's own previous F); the MnD Exp/Sphere/ContractCube test overrides, replaced by a per-basis `CollocationRoute` bound through the existing `ToleranceBinding` door (`BindRoute`, throws once collocation work is cached).
- FIXED beyond the row: `GaussianRF Ω::theNMLs` raced on first use (lazy `size()==0` fill) -> `GetNMLs(L)` over a static const lambda-built table; mutexes on the StructureData (dbs, Library: now returned by value), AtomicDensity and PseudoAtomOrbital caches.
- JUSTIFIED at the declaration: the atomic IDs, PointSampling's cache, the thread_local scratch, Parallel's nesting depth, SCFCap, HDF5 Silence, Diagnostics Mu/FromEnv, WarnRetiredEnvironment's once_flag (controller ruling: two entry points, a per-process environment), the run report's globals.
- To the user (controller 2026-11-23): `Diagnostics::Scoped` and `RunPolicy::thePolicy` (its own row, D-MUTABLE-STATICS-RUNPOLICY).  Other lanes' files: MeshFactory `warned` (lane H), IrrepCD `prevU`/`nWarned` (lane A).
- **Remainder (b), IrrepCD, closed 2026-11-23 (lane B f800a7093).**  `prevU` (the `[DM subspace]` census's previous eigenvectors, a static map keyed by irrep) now lives on the block with the serial it was taken at: the static outlived a run and a second projection of one serial compared D with itself.  `nWarned` (a process-wide cap of 5 not-PSD warnings, silent for the rest of a test binary or geometry series) became a per-block episode flag: `LowRankFactor` returns `FactorOutcome {Factored, Declined, NotPSD}` and FactoredRho warns once when its block leaves the PSD cone, re-arming when it factors again.  Gate `RealComplexTerms.TheNotPSDCanaryWarnsOncePerBlockNotOncePerProcess` (7 warnings; the old cap gives 5).  Print-only, 0 movers.
- **Remainder (c), `Diagnostics::Scoped`, closed 2026-11-23 by ruling.**  User: "keep it yes I agree.  For something like Diagnostics which is not part of production code, we can probably be far less disciplined than we are for the production code that needs to generate correct numbers to many decimal places."  The justification sits at `Overrides()` in `src/Common/Imp/Diagnostics.C`: test-only, a diagnostic cannot change a number, guarded by `Mu()`, restored on scope exit.  The matching CLAUDE.md clause is the controller's edit.

### D-MUTABLE-STATICS-RUNPOLICY ✅ (closed 2026-11-24, lane B, from `CleanCode.md`; awaiting landing with lane-b-runpolicy)

The row as it stood at the retire step:

| D-MUTABLE-STATICS-RUNPOLICY (split from D-MUTABLE-STATICS, controller 2026-11-23; the user ruled: carry the policy on the run) | DONE on lane-b-runpolicy, awaiting landing (2026-11-23): groups A-D (a1312926b..bc46114be) and E-a / E-b (18d936e64, ce1da4308) -- no production code reads `theRunPolicy()`; each run's setup holds its `RunPolicy` and hands each reader its slice (GPWParams, KerkerParams via the solid iterator, HubbardManifold::eigenForm, XCRoute::xcSource, the DensityMaker).  E-c DONE on the lane 2026-11-24 (fe2826687, b7aa9de87): measured, and the user ruled NO kT RULE ("yes I am convinced."): the per-block pay test on the achieved rank decides, written as rigorous r/n × the named margin, with the rank reported as health.  REMAINDER: the RETIRE step (`thePolicy()` / `SetRunPolicy` / `ScopedRunPolicy`, the RunPolicy unit test's process-policy cases, `IntegrationTests/GPW/Boxes.C:650`'s guard) | retire the process-wide policy (not yet tasked) · `doc/Records/RunPolicyOnTheRun.md` |

**How it closed.**  The retire step (2026-11-24) deleted the process-wide policy: `thePolicy()` (the function-local static), `theRunPolicy()`,
`SetRunPolicy` and `ScopedRunPolicy`.  No production code had read it since group E; the last writers were `SolidSetup::Resolve`'s two
installs, the last readers the `RunPolicy` unit tests (now on a local value) and `GPW_Na2Box`'s Becke-veto skip (removed: the test states
its own options).  `RunPolicyLeak` stays as the gate.  0 new mutable statics.  Record: `doc/Records/RunPolicyOnTheRun.md` §3 step 5.


**DECK-PATHS ✅ (2026-11-28, `785444ffc`; row closed 2026-12-01 by lane G).**  The 11 campaign decks that named
`/home/janr/Code/qchem6/BasisSetData/...` or a per-user states directory state the shipped basis and their saved states by bare names: a
relative `basis.file` resolves beside the deck, then from the repo root; a bare `state.save` / `state.restartFrom` name is
`<outDir>/states/<name>.h5`.  `LoadDeck` refuses an absolute `basis.file` / `state.save` / `state.restartFrom` into the repo or any checkout's
`BasisSetData/`, naming the portable spelling.  Checked 2026-12-01 on main fcadaca8a: no shipped deck holds `/home/janr`, and
`Deck.KeysStartingWithAnUnderscoreAreCommentsAndShippedDecksLoad` / `Deck.EveryShippedDeckVets` pass.  The row had stayed open after the fix.

Original row: | **11 shipped decks hard-code `/home/janr/...` paths** (lane G 2026-11-27, found by the toolchain container) | On any box but janr2, `Deck.KeysStartingWithAnUnderscoreAreCommentsAndShippedDecksLoad` and `Deck.EveryShippedDeckVets` fail.  5 × `basis.file` under `/home/janr/Code/qchem6/BasisSetData/` (files the repo ships) and 11 × `state.restartFrom` under `/home/janr/Code/qchem6-runs/<Material>/states/`.  Decks: `decks/campaigns/CrossCode/{fes2_Fe3d_G,srvo3_V3d_G,tio2_Ti3d_G,tio2_Ti3d_G_ortho}`, `decks/campaigns/NiO/{nio_complex_restart,nio_free_frozen_chi_fd_v2,nio_free_frozen_chi_rescaled,nio_free_frozen_chi_wfix,nio_q0_frozen_chi_fd,nio_q0_step3_newroute}`, `decks/campaigns/TiO2/tio2_k222_q222_littleGroupGate` | basis files: repo-relative (resolved against the repo's `BasisSetData`); states: a run-data root the deck names symbolically (e.g. `${runs}/…`, resolved from one setting), or vendor the state into `decks/states/`; then the two Deck tests pass in the container · lane G, `laneG-queue.md` |

**CONSOLE-LOCALE ✅ (2026-12-01, lane G).**  Not the report renderer (it counts bytes, which no locale changes) but the two eigenvalue tables
in `src/WaveFunction/Internal/Imp/CompositeWF.C`: they turn on tabulate's multibyte width, which measures each cell with `wcswidth` under
`std::locale(cell.locale())`, and the locale was unstated -- `""`, the environment's.  Under `LC_ALL=C` the Greek / arrow headers (`ϵ↑ (au)`,
`Occ/Degen ↑`) measured one width when the columns were sized and another when they were printed; the centre padding underflowed and the
table printed spaces without end (`SCFTrace.MolecularConsoleIsTheGoldenTrace` grew to 6 GB in 10 min before it was killed: a hang, not the
byte mismatch the row described).  Fix: the tables state `C.UTF-8` (`kTableLocale`, built into glibc >= 2.35).  The golden traces pass
under `en_US.UTF-8`, `C.UTF-8`, `C` and `POSIX`, bytes unchanged; ctest `SCFTrace.GoldenTracesUnderThePOSIXLocale` runs them with
`LC_ALL=C` and a 300 s timeout.  The renderer's byte counting and tabulate's global-locale swap went to a new row.

Original row: | **Console bytes depend on the locale** (lane G 2026-11-27, container run) | Under the POSIX locale `tabulate` sizes a column by the locale's character width, so the console differs from a UTF-8 locale and `SCFTrace.MolecularConsoleIsByteIdentical` fails; the container now sets `LANG=C.UTF-8`.  A user's terminal (or a GUI back end on another box) can therefore get a misaligned report | make the console renderer's width independent of the locale (count code points, or force UTF-8 width), then the byte test passes under `LANG=C` · `src/Common/Reporting.C` console renderer |

**CONSOLE-WIDTH ✅ (2026-12-01, lane G; the byte-count half of the console-tables row).**  The report renderer's tables
(`src/Common/Imp/Reporting.C` renderKeyValue / renderTable) left tabulate's multibyte width off, so a UTF-8 key counted as its bytes: in
the `gates` table `ΔE/E` and `Δρ` printed one and two columns short.  They now measure display width under the stated locale, which moved
to ONE place, `kConsoleWidthLocale` in qchem.Strings (the eigenvalue tables' `kTableLocale` went there too).  The golden traces did not
move (they capture the SCF trace and the eigenvalue tables, not the report renderer): no re-bank.  Evidence, `rundeck
decks/Si_diamond_inline.json` on main 5b35a93d5 against the lane: every console line that differs, differs in whitespace only (the run's
pid and the wall-time ledger aside); the gates rows `| ΔE/E | -` / `| Δρ  | 0.0001` became `| ΔE/E  | -` / `| Δρ    | 0.0001`, aligned
under `| [F,D] |`, and lines of the policy key/value tables holding `§` or `≥` lost one column of trailing padding.  The global-locale
swap stays as the row's remainder.

Original row: | **Console tables: the report renderer counts BYTES, and tabulate's width probe sets the GLOBAL locale** (lane G 2026-12-01, found closing CONSOLE-LOCALE) | (1) `src/Common/Imp/Reporting.C`'s tables leave tabulate's multibyte width off, so a UTF-8 key (`ΔE/E`, `Δρ` in the `gates` table) is counted as its bytes and its row prints one or two columns short -- locale-independent, but misaligned.  (2) With multibyte on, tabulate's `get_wcswidth` swaps `std::locale::global` around every cell it measures: process-global, so a table printed while another thread formats (a GUI back end, a threaded report) can race it | (1) give the renderer's tables the eigenvalue tables' stated `C.UTF-8` width (it moves the golden traces' bytes: re-bank them in the same change); (2) measure width ourselves (UTF-8 code points, or wcwidth per code point under a locale object, never the global one) and hand tabulate pre-padded cells, or patch the pinned tabulate · lane G |

**DEPS-SHARED ✅ (row closed 2026-12-01 by lane G; the work: deps steps 1-3, `doc/SharedDependenciesPlan.md`, gitlinks retired
c96badb62).**  Checked on a fresh tree (`qchem-lane-g-tablewidth`, configured from main 5b35a93d5): every pin resolves to the shared
prefix's source (`dependency <name>: the shared prefix's source (~/Code/deps/src/<name>-<commit>)`, all eight), and libxc / libcint link
the prefix's BUILDS (`the shared prefix's builds (clang-23.1.4, release)`), so no tree rebuilds them; the tree's own `_deps` is 11 MB
(googletest's build and the pybind-only nanobind).  The row's design item (2), the toolchain image, is its own row ("A toolchain
container for rented boxes").  The leftovers -- untracked submodule clones in two lanes' trees, three stale lane-G worktrees, superseded
pins in the prefix -- went to a new row.

Original row: | **Dependencies are vendored per worktree: 620 MB of submodules and a fresh libxc build in every tree** (user 2026-11-08, on adding Enzyme) | 8 submodules (blaze and libxc are the user's forks; libxc and libcint are `add_subdirectory`'d, so each of the trees rebuilds them, 45-206 MB each).  **PRIORITY RISES WITH EACH NEW TREE** (user 2026-11-10: "Each time we add repo tree we should upgrade the priority of the submodule sharing work item"): 7 trees on 2026-11-08, **9 on 2026-11-10** (+ `qchem-lane-s-3a`, + `qchem-nightly` for the three cron jobs, which builds BOTH a Release and a RelChecked tree); Enzyme would be a 9th, and it is an LLVM plugin tied to one exact LLVM, i.e. a TOOLCHAIN part like clang, not a source dependency.  **Ruled (user 2026-11-08): Enzyme is toolchain** (OPTIONAL then; REQUIRED from 2026-11-09, see the §3 Enzyme row) -- built without it, an AD-derived gradient REFUSES (`NoGradient`); no hand-coded fallback derivative is kept beside the AD one.  Outsiders get it from the image, a package matching their LLVM, or a source build (ours: `~/Code/Enzyme/build/Enzyme`, built 2026-11-08 against /opt LLVM 21.1.6, needs an lld shim for libxml2.so.2) | design first: (1) one shared install prefix per (dependency pin, compiler, flags), found by `find_package`, with `FetchContent` at the same pins as the outsider fallback, retiring the submodules; (2) the toolchain (LLVM 21 + Enzyme + libomp + libxml2 for lld) and that prefix in a container image / devcontainer for outsiders and CI; Spack as the HPC-native alternative. Check before choosing: NATIVE flags across trees, the forks' patch flow, and C++-module BMIs (never shareable across flags).  **DESIGN NOTE written (lane G 2026-11-10), awaiting the user's and the controller's review: `doc/SharedDependenciesPlan.md`** · `doc/SharedDependenciesPlan.md` |

**FOLD-HELPER ✅ (2026-12-01, lane G).**  `ExpectAnOrbitConsistentFold` (`src/Structure/tests/MolecularMeshTests.C`) judged the orbit
weights by |Δw|/w at 1e-10, which a correct mesh fails where the Becke partition P ~ 1e-26 amplifies roundoff, so it had been left off
`SF6OnARaisedMeshPassesItsOrbitWeightCheck`.  The maker already enforces the invariant with the right measure (`MakeMesh(Molecule, ops)`
throws past |ΔP| = |Δw| P / w = 1e-10, normalized by max(1, r / R_min); ad206b559), and the helper holds no partitions to recompute it.  So
the helper's weight half went (one check, in the maker, in every build) and its projector half -- the star-average is idempotent, 1e-14 --
now also runs on the raised SF₆ mesh (1.0M points).  MolecularPointGroupMesh 8/8.

Original row: | **`ExpectAnOrbitConsistentFold` (MolecularMeshTests) checks weight spread RELATIVELY, un-normalized** (lane H 2026-11-24) | The maker's check judges the Becke partition's ABSOLUTE spread (ad206b559) because |Δw|/w fails where P ~ 1e-26 amplifies roundoff; the test helper still uses a 1e-10 relative bound, so it fails on SF₆'s raised mesh and was dropped from that test | Make the helper call the same partition-spread measure as `MakeMesh(Molecule, ops)`, or delete it and rely on the maker's check · `src/Structure/tests/MolecularMeshTests.C` |

**DHF-SAD-ASSERT ✅ (2026-12-02, lane B, branch lane-b-pilotpreflight).**  A DHF run with a stated SAD / IonicSAD seed reached
`assert(!IsRelativistic())` in `tSCFIterator`'s matrix-free bootstrap: the bootstrap builds a NON-relativistic LDA sibling, which a Dirac
(large + small component) basis does not have.  In Release the assert was dead, so the run went on into a meaningless D0.  Now:
- **policy DiracSeed** (`RefuseMatrixFreeSeedUnderDirac`, qchem.SetupDecisions): the atom and molecule setups call it on their resolved
  seed and REFUSE DHF + SAD/IonicSAD with an Outcome, naming the fix ("state seed CoreGuess (the default for DHF) or Uniform");
- the iterator's guard is a `throw std::logic_error` (a door that skipped the setups is a broken invariant), live in Release;
- DE1 (one-electron Dirac) reads no density, so its seed is not judged; non-relativistic HF still bootstraps SAD through its LDA sibling.
Gate: `UTCalculation AtomSetup.ADiracRunSeededFromASuperpositionIsRefusedNamingTheSeedToState` (both matrix-free seeds refused, the
three matrix-backed ones admitted, DE1 and HF with SAD admitted).  The cross-basis restart row (OpenWork §2) would later give DHF a
projected-spinor seed.

Original row: | [G9] **D-DHF-SAD-ASSERT** (controller 2026-11-25) | `src/SCFIterator/Imp/SCFIterator.C` ~L217 `assert(!IsRelativistic() && "DHF cannot seed from a matrix-free (SAD) density...")` guards a USER-REACHABLE deck combination (DHF + SAD seed): dead in Release, so it becomes a silent substitution (CLAUDE.md Style, asserts) | refuse at setup with an Outcome: "DHF cannot start from SAD ... -- To fix this, please state seed CoreGuess"; the cross-basis restart row (OpenWork §2) would later give DHF a projected-spinor seed |

## LOG2DECK ✅ (retired 2026-12-02, lane G)

User ruling 2026-12-02, relayed by the controller: *"If you don't need them then yes"*.  The D-ENV-RERUN campaign it served is over:
its 28 drafts are banked in `decks/campaigns/` (each `_doc` still names the script as their provenance, which is history and stays),
and the script no longer wrote a deck rundeck accepts (it stated the retired `scf.minDeltaRho`).  Deleted `scripts/log2deck.py`;
`doc/InputDeck.md` §4/§5 and the OOD V-FACADE-PARITY remainder list say it is retired.  No test referred to it.

Original row: | **log2deck writes a deck rundeck refuses** (lane S, 2026-11-18, found while retiring schema 1) | `scripts/log2deck.py` writes schema 2 now, but its drafts still state `scf.minDeltaRho`, retired earlier for `scf.minDeltaRhoPerElectron` (a different measure, so not a rename), so every draft fails `--check` at `scf` | Decide what an old log's Δρ threshold means per mixer and write that key, or retire the script if the D-ENV-RERUN campaign is over · `scripts/log2deck.py` |

## DEPS-LEFTOVERS ✅ lane G's parts (2026-12-02, lane G)

User ruling 2026-12-02 (same words).  (2) The stale lane-G worktrees: `qchem-lane-g-blz` and `qchem-lane-g-std` held unmerged work,
uncommitted edits included, so each got an ARCHIVE SNAPSHOT commit and a tag before removal: `archive/lane-g-blaze-owner` (82cbd9e49,
3 commits not on main) and `archive/lane-g-import-std` (9176b9eb8, 3 commits), local tags in `~/Code/qchem6` (lane G does not push
qchem).  Their pre-step-3 submodules made `git worktree remove` refuse, so the directories were deleted and `git worktree prune` run;
the two branches deleted.  ~8.7 GB freed.  `qchem-lane-g` is NOT stale and stays: it is the GUI's build home (qchem-GUI's
`QCHEM_BUILD` default, `qviz/backends/solid2.py`; rundeck + qchem_py built 2026-12-01).  (3) `scripts/deps-install --prune`: deletes,
after a y/N question, a prefix source or build that nothing on this box uses -- a commit no git worktree's pin table names (every
repository under ~/Code), or a C build under a compiler key no build tree compiles with.  Run 2026-12-02: deleted the `clang-21.1.6`
libxc and libcint builds (52 MB; janr1 checked by ssh, none of its trees used them).  KEPT `src/blaze-7478a70b`: the row called it
superseded, but `~/Code/qchem1` is on an older main whose pin it is, and its Release tree reads it; the next --prune after qchem1 moves
to a newer main drops it.  Remainder (1), lanes B and S's `submodules/`, stays in CleanCode.

Original row: | **Leftovers of the per-tree dependencies** (lane G 2026-12-01, closing DEPS-SHARED) | (1) untracked `submodules/` clones, 620 MB each, in `qchem-lane-b` and `qchem-lane-s` (their lanes' trees; the user ruled 2026-12-01 "Yes, delete the old submodules folders"); (2) three stale lane-G worktrees whose branches predate step 3 and still TRACK the gitlinks (`qchem-lane-g` df5da617c, `-blz` 0ed525bb1, `-std` 8bf3dc785; 620 MB each); (3) the prefix keeps superseded pins: `src/blaze-7478a70b` (174 MB, the pre-c90b4a29 blaze) and the `clang-21.1.6` C builds (52 MB, the retired toolchain); nothing prunes a prefix | (1) lanes B and S delete theirs; (2) lane G removes its three worktrees once nothing of theirs is unmerged (each: `git branch --merged main`, else an archive tag); (3) `scripts/deps-install --prune`: drop a source or build whose pin is not in `QCHEM_PINS` (asks first) · lane G |

**FACTORPAYS-DEFAULT ✅ (2026-12-02, lane B, branch lane-b-factorpays).**  `qcMesh::MatrixForward::FactorPays()` now defaults to FALSE:
a forward contracts D exactly unless it has a NATIVE thin-factor kernel.  The one native forward, `ScreenedMatrixIntegrator` (the pair
collocation), says `bool(applyRawFactored)`.  The two explicit `false` overrides, `RawRasterForward` and `GSpacePairProjectionIntegrator`,
are now just the default and were removed.

THE CENSUS, corrected.  The row named 2 default-true forwards with no native path.  There were 4, and only one was live:
- `DensePairProjectionIntegrator` (the molecular Coulomb fit) and `DeltaProjectionDensityFitter` (the molecular delta fit): NOT live.
  - Molecules do build `FactoredRho<FiniteIrrepCD>` (Setup's default route), but `FactoredRho` overrides only the periodic
    `Project(PairProjector<dcmplx>)`.
  - The molecular face, `Project(PairProjector<double>)`, is `FiniteIrrepCD`'s own and contracts D directly.
- `DenseMatrixIntegrator` (the unscreened reference): no FactoredRho reaches it in production.
- Hubbard's `LowdinProjector`: LIVE.  Every GPW +U block declined the fold (`JoinFold` says no when FactorPays) and took
  `FactoredRho::Project`'s rebuilt LL^dagger.

THE MEASUREMENT (pin 10's question: did the default ever truncate a number?).
- Method: a temporary probe in `FactoredRho::JoinFold` / `Project` (never committed).  For each block whose forward now declines the
  factored route, it compared the old route's answer with the exact contraction.
- Runs: GPW_Si Γ +U (three tests) and GPW_MnO2 Γ Becke +U at fixed D, 631 block projections.
- Every LowdinProjector block (Si n=24, MnO2 n=296) factored and paid.  max |n_old - n_exact| = 4.0e-15 against |n| <= 0.98: roundoff
  (pivoted Cholesky's default tolerance drops only a tail at n*eps*max D_ii), never a truncation.  So it is no correctness row, and
  there is nothing to re-judge.
- Short sweep 2032/2032: 0 movers of 2007 at 1e-10 vs `lane-b-pilotpreflight_short`.  The +U panel/periodic cases: 7/7, 0 movers vs `lane-b-rasterrefuse_panel4t`.
- The +U occupations now ride the fold, as the G-space pair's do.

Original row: | **D-FACTORPAYS-DEFAULT** (lane S + controller, 2026-11-20, from the R1.0n/o audit) | `qcMesh::MatrixForward::FactorPays()` defaults to TRUE (`src/Mesh/Integrator.C:141`), so a new forward with no native factored path silently gets `FactoredRho`'s route: pivoted Cholesky of D (LAPACK pstrf, default tolerance, which truncates), then the base's factored `Forward(L)` rebuilds LLᴴ and contracts THAT.  Earned by R1.0n/o step 1: the raw-raster forward forgot the override and moved 14 SCF iteration counts (energies inside 1e-10), fixed by `RawRasterForward::FactorPays()=false`.  Census (2026-11-20, 5 forwards): native factored path = the pair collocation (`PairProjection.C:269`); says false = the G-space pair (`:413`) and the raw raster; DEFAULT TRUE WITHOUT A NATIVE PATH = `DensePairProjectionIntegrator` (`PairProjection.C:350`) and Hubbard's `LowdinProjector` (`Hamiltonian/Internal/Hubbard.C:75`) -- check whether a `FactoredRho` block reaches either (a +U GPW run would make the Lowdin one a live instance, and its fix a mover) | (1) flip the default to FALSE (exact unless a forward with a native thin-factor kernel opts in), or make it pure virtual so every forward states it; (2) re-judge any movers from the two default-true forwards above · `src/Mesh/Integrator.C`, `src/ChargeDensity/Internal/Imp/IrrepCD.C` (FactoredRho::Project) |

## RUNQ-SIGPIPE ✅ (2026-12-02, lane G)

`~/Code/qchem6-runs/cloud/runq.sh` (run data, not in the repo; the pre-fix script is kept beside it as `runq.v7.sh`).
* THE PIPE: the per-tier peak-RSS line `awk … LastTest.<tier>.log | sort -rn | head -5 > peakrss_<tier>.txt`, under
  `set -euo pipefail`.  `head` exits after 5 lines while `sort` is still writing (it writes in chunks), `sort` dies of SIGPIPE,
  pipefail makes the line 141 and errexit kills the driver.  Day 7's short log had 825 PEAK RSS rows; `peakrss_short.txt` holds
  its 5 lines and the panel's was never started, so it died at the short tier's line, after every fetch.  Now `awk 'NR<=5'`, which
  reads its whole input; the two other `… | head -1` lines (small inputs) likewise.  boxguard.sh / selftest-*.sh set neither
  pipefail nor -e.
* THE TRAP: after setup the driver's exit only dropped the lease (the box guards itself), and errexit stayed on inside the trap.
  Now the trap runs with errexit off; a driver exiting with the QUEUE EMPTY (no unhandled line) and the box IDLE (no job container,
  no ninja/ctest/IT*/UT*) deletes the box FIRST, then writes the summary, reporting a summary failure instead of stopping on it.  A
  running job or a still-queued line keeps the old rule (the box guard decides; an interrupted driver never kills a job).
* Found on the way: a TERM landing during a job is handled when the job's command returns, with its `> job.console` redirection
  still in force, so the trap's lines went into the job's console.  The trap now writes to the console kept as fd 7.
* `--stub` scenarios (sandbox with a stub ctest writing 3000 PEAK RSS rows, clock ×60): the OLD script exits 141 with day 7's
  console ending and no delete (the stub guard deletes at the boundary); the NEW one: normal queue rc 0, peakrss file right; TERM
  with the queue empty and boxes.tsv read-only (summary fails) → "DELETING the box: the driver exited (rc 130) with the queue empty
  and the box idle", then "!!! the summary step failed (rc 1)"; TERM during a job → the trap waits for the job, then deletes the
  now-idle box, its lines on the console; TERM with a second job still queued → no delete, the guard deletes at the boundary.

Original row: | **runq's driver died on SIGPIPE (exit 141) and left a finished box up** (controller 2026-12-02, cloud day 7; owner lane G) | `runq.sh --go` run in the background with stdout/stderr to a console file exited 141 at t=0h41m, after fetching every result of job land-a-stage3 (short + panel logs complete) but before the summary and the delete: the console ends 'exit: cleaning up', 'box not seen gone'.  The box's own idle guard would have deleted it within the hour; the controller deleted it by hand.  Some pipe inside the driver (a `| head` or a closed reader) killed it | find the pipe (exit 141 = SIGPIPE), make the driver's own pipes tolerate an early reader exit, and make the exit trap delete the box when the queue is empty even if the summary step fails · `~/Code/qchem6-runs/cloud/runq.sh`, `runq-day7-20261202.console` |

**EMITAT-BOOL ✅ (2026-12-02, lane B, branch lane-b-emitat).**
- `report::EmitAt` now returns `void`: no caller read the bool since V-BS-RASTER step 1.
- Its run-scoped dedup STAYS.  The callers left are the SCF loop's late addenda, which re-announce on every fill or Fock build and
  rely on it not to re-render.  They are CleanCode D-EMITAT-LOOP, a run-sequence design question.
- Two of the five remaining root-anchored calls are now cursor-relative.  Their paths are unchanged, so no reader moves:
  - `grids.latticeSums` (PG_Cart_MnD `EmitLatticeSumReport`): `report::Set` one level into the `grids` Section that both callers of
    `EmitGpwGrids` open (the run's point, and an audit reference's).
  - the grid audit / egg-box record (`SolidCalculation`'s comparison): `report::Set` inside its own `gridAudit` / `eggBox` scope at
    the CALLER's cursor (a postSCF action or a pilot round, both at the run root today), as the reference Hamiltonian's meshes
    already were.
- Gate: `UTCalculation SolidSession.TheLatticeSumsAndAGridAuditFileAtTheirPathsFromTheCallersCursor`.  Before it, no test read
  either path.

Original row: | [G5] **D-EMITAT-BOOL** (lane S, 2026-11-03) | `report::EmitAt`'s dedup and `bool` return existed for the per-block grids writes; after V-BS-RASTER step 1 the ladder reports once per point and NO caller reads the bool | make it `void` (and drop the dedup if nothing else needs it) -- a qcCommon-wide rebuild, so batch it with the next Reporting change; part of retiring root-anchored Emit (memory: report nesting = run sequence) · `src/Common/Reporting.C` |

## D-STRAY-COUT-BASISCACHE ✅ (2026-12-02, lane G)

The row as it stood:

| [G5] **D-STRAY-COUT-BASISCACHE** (lane G, 2026-11-19) | `src/BasisSet/BasisCache.C:117` prints `Insert Cache4_Client RadialType=SL` to stdout on every radial-atom run (seen by lane G's GUI atom binding): a debug print outside the run report.  Delete it, or if the fact matters, `report::Set` it under the caller's scope (CLAUDE.md run-report rule). |

Done: deleted.  `BasisCache::Register4` printed the radial family each time an atom basis registered its first block of that family (`SL` on every radial-atom run, seen in the GUI's console).  Nothing read the line and the fact is not a result, so it is gone rather than moved into the run report.  The eviction line beside it (`[basis cache] evicted ...`) stays: it is the console echo of facts the report also files.

## `CoulombRoute` reaches the molecule facade only ✅ (2026-12-03, lane A: found DONE on main)

The row as it stood:

| [G1] **`CoulombRoute` reaches the molecule facade only** (lane S 2026-11-06) | `AtomCalculation`, the deck (`rundeck`) and the solid path do not expose it, so a δ Hartree run needs C++ today | add deck keys and `AtomCalculation` plumbing; a user-reachable bad combination is refused with an Outcome.  The solid δ route is its own design: a periodic mesh has no finite Coulomb sum · `src/Calculation/MoleculeSetup.C`, `doc/InputDeck.md` |

Found done when lane A took the row (main 6c066ca66), by other work:
- **The deck reads and writes `coulomb`** (`src/Calculation/Imp/Deck.C`: route, fit, auxBasis, solver, metric, constraint; V-FIT-AXES), so a δ
  Hartree run no longer needs C++.
- **The atom takes it**: `AtomCalculation::ResolveGrids` resolves `opts.coulomb` (Auto -> Fit, Multipole by default, δ and Auxiliary on its
  own fit-rung ladder), and `AtomOptions` refuses a stated `coulomb.auxBasis` by name (policy ForeignOption).
- **The solid refuses any stated route** (`SolidOptions`, ForeignOption: "a periodic run's Hartree route is its density ball").  The solid δ
  route stays the design question the row named (a periodic mesh has no finite Coulomb sum); it is not a defect, so it gets no row here.



## EMITAT-LOOP ✅ (2026-12-02, lane B, branch lane-b-emitloop; CleanCode D-EMITAT-LOOP)

Ruling (user 2026-12-02, via the controller): *"(b) with basis.usage kept outside the rows? seems the cleanest."*  Spec extension (user,
lane G agreeing): *"This data would be excellent for making a popout heat map in GUI ... this should stay in the json so the GUI can get
at it."*

Done:
- **`report::EmitAt` is deleted**, with its run-scoped dedup and its unit tests.  Its last three callers, the SCF loop's late addenda,
  are gone.  `EmitSection` stays for its two single-provider uses (`rasterPilot`, valgen); `EmitFold` keeps its own dedup.
- **The iteration ROW carries the per-iteration facts** (`SCFIterator::IterationRow`):
  - `usage`: new, the wave function's `MakeBasisUsage`, asked once per row;
  - `eb.charge.siteMoments`: already there;
  - `eb.charge.xcRho`: already there; the row's "XC ρ" cell.
  So `EmitSiteMoments` and the sampler's run-long route sequence (`itsRoutes`, `scf.xcRhoRoutes`) are deleted.
- **The record keeps the last row's**, filed by the facade where its SCF ends: `ReportResult` writes `result.siteMoments`
  ({partition, units, mu, net}) and `result.xcRho` beside `result.gates`.  The json found no iteration array to hang the rows on, so
  this is the existing `gates` pattern.
- **`basis.usage`** is the last row's usage at full precision, rows {irrep, index, pop} (the old format; valgen and the tests sum
  it).  It is written cursor-relative from a `basis` scope the facade opens (`tCalculation::ReportBasisUsage`), not on every fill:
  the old announce ran on every fill, line-search trials included.
- **A crystal's k-blocks are summed per spin**, Σ_k w_k P_k,i, to one block labelled `Σk` (+ spin) the size of the cell's basis.
  An IBZ block's occupations already carry its star.  Before, there was one block per k.
- **`basis.usageHistory`** = {irreps, every, iterations, pop[row][block][function]}, rounded to 1e-4.  Policy `BasisUsageHistory`
  (`src/Calculation/BasisUsageHistory.C`, the policy layer) caps it near 1 MB:
  - an estimate of 8 bytes of json per value;
  - above the cap the stride doubles, keeping every n-th row from the first plus the last;
  - it reports itself as a policy row when it fires.
  The history is per SCF; a schedule's later stage files its own.
- **Path changes** (lane G told in the READY): `scf.siteMoments` → `result.siteMoments`; `scf.xcRhoRoutes` (a sequence) →
  `result.xcRho` (the last iterate's label: DM, cusp, DMsrc, shadow, fit=, fitted); `basis.usage` unchanged in place and format,
  but k-summed for a crystal; `basis.usageHistory` new.
- **Tests**:
  - `CalculationFacade.EveryRowCarriesItsBasisUsageAndTheResultFilesTheLast`, `ACrystalsBasisUsageSumsItsKBlocksToTheCellsBasis`
    (Si k222: one `Σk` block summing to 8) and `TheBasisUsageHistoryKeepsEveryNthRowPlusTheLastPastItsCap`;
  - `Reporting.RowsSetInAScopeAreRecordedNotRendered`;
  - `GPW_Si` Kerker gates read `result.xcRho`;
  - the Pin28Throws control asserts the message names `XC ρ 'fitted'`;
  - `GPW_MnOBox` panel case reads `result.siteMoments`.
- Remainder: spec item 3, the label table → CleanCode D-USAGE-LABELS (a face ruling first).
- Sweeps: short 2068/2068 green; `scripts/anchordiff` 0 movers of 2014 compared vs lane-b-3d2 (a report-only change). Landed on lane-b-emitloop as 92a4e71f4.

Original row:

| [G5] **D-EMITAT-LOOP** (lane B 2026-12-02, the remainder of D-EMITAT-BOOL) | The last three root-anchored `EmitAt` calls are the SCF loop's LATE ADDENDA, written from inside the loop where NO scope is open (Converge opens `scf` only around `ReportSCFRecipe`; the iterations run at the run root): `scf.siteMoments` (`SCFIterator.C` EmitSiteMoments, per iteration), `scf.xcRhoRoutes` (`DensitySampler_Singles.C` NoteRoute, per Fock build), `basis.usage` (`CompositeWF.C` AnnounceBasisUsage, every fill; the GUI reads it, `qviz/agent/tools.py`).  Each re-announces and relies on EmitAt's run-scoped dedup not to re-render.  Converting them is a RUN-SEQUENCE design question, not a mechanical edit: (a) the loop opens an `scf` scope for its whole span (its console then renders at close, and these land under `scf.*` as today -- but `basis.usage` would move to `scf.usage`, a GUI path change), or (b) each lands as a per-iteration field on the iteration row (the observer's row), the record keeping the LAST.  `EmitSection` is left in two single-provider uses (`rasterPilot`, which the GUI reads at the root; valgen's CLI sections) | **RULED (user 2026-12-02, via the controller: *"(b) with basis.usage kept outside the rows? seems the cleanest."*)**: scf.siteMoments and scf.xcRhoRoutes become fields of the iteration ROW; basis.usage stays ONE block outside the rows (the committed, last fill), written cursor-relative from a scope its caller opens where the committed fill lives (V1.14: the WF announces its own populations), no EmitAt; then EmitAt and its dedup are deleted and lane G is told the new path.  **SPEC EXTENSION (user 2026-12-02, via the controller, lane G agreeing: *"... This data would be excellent for making a popout heat map in GUI. It would let the user see holes and hopping etc. ... this should stay in the json so the GUI can get at it."*)**: (1) the committed basis.usage block stays outside the rows at FULL precision (tests sum it); (2) each iteration ROW also carries a per-iteration usage -- one number array per irrep and per spin, a multi-k solid k-weighted and summed over the irrep's k-blocks to basis-function size (nothing per k, nothing per site), values rounded to ~1e-4, json only (console at Verbose at most); (3) a LABEL table filed ONCE per run (e.g. basis.functions) beside the committed block: per irrep, in array order, site or orbit, element, l, shell/exponent (Bloch sums by their atomic function, SALCs by their orbit); (4) a ~1 MB cap for the item, above it every n-th iteration plus the last through a self-reporting policy (n, why) -- MnO ~200 KB fits.  The READY gives lane G the paths (its live heat map reads the observer row callback).  Lane B, queued after the GDM energy-floor work · `src/Common/Reporting.C`, H3 §"EMITAT-BOOL" |
## D-UNNAMED-BOOL-COMBO ✅ (2026-12-03, lane G)

The row as it stood:

| [G9] **D-UNNAMED-BOOL-COMBO** (user 2026-11-24, CLAUDE.md Style "Name a compound boolean") | `dft || !opts.pp->empty()` appears 6× in `src/Calculation/Imp/MoleculeSetup.C` (Coulomb-fit, seed, DIIS gate, gradient-consumer refusal ...).  It reads as if a PP run could be HF, which misled the controller into "HF+PP uses a fitted J" (HF+PP is refused earlier by PseudopotentialIsLDA) | One named bool computed once (e.g. `runsADensityModel`); first check whether `Hamiltonian::IsDFT` misses PADE -- if so fix IsDFT and the combo collapses to it.  Any lane passing through MoleculeSetup |

Done, by the row's second option: the combo collapsed instead of taking a name.  `Hamiltonian::IsDFT` already returns true for PADE
(`src/Hamiltonian/Imp/Factory.C`), so it was not the gap.  The gap was only in the READING: `MoleculeSetup::Resolve` refuses a
pseudopotential with any model but LDA or PADE (policy PseudopotentialIsLDA) before the first use, so past it `!opts.pp->empty()`
implies `dft` and `dft || !opts.pp->empty()` IS `dft`.  Rewritten: the six `dft || !opts.pp->empty()` and the two
`!dft && opts.pp->empty()` in `MoleculeSetup.C` (seed, XC-mesh policy rows, HF seed mesh, Vxc/Coulomb admission, Coulomb fit,
gradient-consumer refusal, DIIS gate, `MeshSymmetryAt`), and the same pair in `MoleculeCalculation.C` (`isDFT` of the
degenerate-level rule, `HasXCMesh`), each with a comment citing the refusal.  Every MoleculeSetup is made by `Resolve` or copied from
one with only its mesh changed, so the invariant holds wherever these are read.  Behaviour unchanged by construction; short sweep and
anchordiff in the landing note.  (The atom's `AtomSetup.C` already NAMES its combo, `densityFock = pseudopotential || xc || IsDFT`; left as is.)

## V-SPACEGROUP-TOL-KEY ✅ (closed 2026-11-21 by b0b5f857a; found DONE and harvested 2026-12-03, lane B)

`Lattice_3D::GetSpaceGroup(tol)` caches per EXACT tolerance (`itsSpaceGroups[tol]`, the row's first option, CLAUDE.md exact-key rule);
`ShubnikovOps` / `SiteRotations` go through it.  Gate `CacheKeys.ASpaceGroupIsCachedPerTolerance`.  The tracker row had stayed open after
the fix.  The original row (verbatim):

| [G3] **V-SPACEGROUP-TOL-KEY** (lane H, 2026-11-20; a DEFECT, not a cleanup: controller ruling) | `Lattice_3D::GetSpaceGroup(tol)` caches the space group detected at the FIRST tolerance it is asked with and silently returns it for every later `tol`, and `ShubnikovOps(spins, tol)` / `SiteRotations(…, tol)` go through it: a cache with a hidden key.  Latent today (every production caller passes the default 1e-4: `SolidSetup.C:528-530`, `Imposition.C:32,70`, `SolidCalculation.C:599`), wrong the day one caller states another tolerance | key the cache by `tol` (an exact key, CLAUDE.md cache-key rule), or make the tolerance part of the lattice's own state (set once at construction, no `tol` argument) -- the second is the Group-face rule "the ISSUER carries the tolerance" · `src/Structure/Lattice_3D/Imp/Lattice_3D.C:51` |

## V-SCREENER-ON-BASIS ✅ (2026-12-03, lane B, branch lane-b-screener, dd589c50d)

**The defect:** `GPW_Evaluator` built its `LatticeScreener` -- D-aware eps/|c_ij|, or CP2K's flat geometry-only eps -- from a `bool`
threaded down through `GPWParams` and `tGPW_IBS`: a density-dependent strategy chosen inside a basis/evaluator, outside the basis's faces.

**The fix** (the DensityMaker pattern: the setup builds the concrete object, the library takes the abstract one):
- `MakeLatticeScreener(dAware, floor)` in `qchem.BasisSet.Gaussian.Lattice.LatticeScreener` (+ its new Imp) is the one builder.
- The solid setup builds it from its `RunPolicy` (`policy.dAwareScreen`) at the point's `densityEps` and hands it in as
  `GPWParams::screener`.  `GPWParams::dAwareScreen` is gone.  Unset (a bare factory call): the qchem default, D-aware.  ONE screener per
  point, shared by every k-block (stateless, immutable).
- `tGPW_IBS`'s main ctor and `GPW_Evaluator` DEMAND it (no default).  The evaluator THROWS on a null screener and on one whose
  `Floor()` is not the block's `densityEps` (the box task list is enumerated there; a screener elsewhere would want boxes never built).
  The bare test ctors take the default, as they build their own ladder.
- Gate: `GPW.AnInjectedScreenerMustBeGivenAndSitAtTheBlocksFloor`.  Short 2072/2072, 0 movers of 2047 (the cp2kCompat runs take the
  geometry-only screener through the new path, bit for bit); Release + RelChecked rc 0, 0 warnings.  No hub module touched.

The original row (verbatim):

| [G3] **V-SCREENER-ON-BASIS** (lane B 2026-11-24; not fixed) | The D-aware screener choice lives on `GPW_IBS` / `GPW_Evaluator`: a density-dependent strategy on a basis/evaluator | Move the choice to the setup (a concrete screener injected at construction, the DensityMaker pattern); the basis keeps only its own integral tolerance (face 2) · laneB-READY-runpolicy.md |
## D-PW-HARTREE-N ✅ (2026-12-03, lane G: found DONE on main)

The row as it stood:

| **D-PW-HARTREE-N** | `Ham_PW_DFT` builds its `Vee_Fit<dcmplx>` with `numElectrons` 0.0 ("this builder does not hold N"), so a periodic run has no Hartree charge diagnostic; since lane B 2026-11-19 (READY 1, the PP alignment's fixed N) every `Ham_PW_DFT` constructor and the solid `Hamiltonian::Factory` take the run's resolved Nelec | Pass that same N to the `Vee_Fit` (`Imp/Hamiltonians.C` BuildTerms), then read the new charge diagnostic line on a GPW and a PW run before landing (it adds a printed/report field, so a console-byte test may move) · `OpenWork_History5.md` "GPW PP and raster-XC forces" |

Found done when lane G took the row (main bc81d5b92): eb9fab6b3 (2026-11-22, "D-PW-HARTREE-N: Ham_PW_DFT's Vee_Fit gets the cell's N, so a
periodic run reports its Hartree charge error") passes `numElectrons` to the `Vee_Fit<dcmplx>` in `Ham_PW_DFT::BuildTerms`
(`src/Hamiltonian/Internal/Imp/Hamiltonians.C`), with the comment naming the row; the row was not closed then.

## Toolchain container ✅ (2026-12-03, lane G)

The row as it stood:

| **A toolchain container for rented boxes** (lane G; user 2026-11-27, "Yes, log it as a lane G item.") | the user is trying burst compute: Hetzner Cloud is set up (hcloud context `solid2`, prepaid; each server creation needs the user's chat yes for size + hours, and the run script deletes the server at its end and at a hard deadline).  AWS was abandoned at sign-up.  A rented box needs the whole toolchain, which takes the better part of a day to rebuild by hand | a Dockerfile, x86-64 only: the pinned LLVM/clang 23.1.4, Enzyme at its pinned commit built against it, CMake 4.2, libc++ / libomp, OpenBLAS + LAPACK, HDF5, Python, optionally CP2K / QE / ABINIT (NEVER VASP, licensed).  NO qchem binaries in it: Release is `-O3 -march=native` (CPU-specific; FMA moves last digits), so the container clones and builds on the host, and each box keeps its OWN anchor baselines (like janr1).  The same image serves Hetzner, any x86-64 host, and the GUI's second back end over ssh.  Test on this box first · after lane G's libc++ and TSan land |

Delivered: `~/Code/qchem6-runs/container` (`stage.sh`, `ctx/Dockerfile`, `ctx/LICENSES.txt`, `push-ghcr.sh` with its licence, public-content and
in-image-configure gates) builds `ghcr.io/janreimers/qchem-toolchain:llvm23.1.4-enzyme-cdd0d1c2` (public, user ruling 2026-11-28 "Yes, public"):
clang/LLVM 23.1.4 + libc++/libomp, Enzyme cdd0d1c2, CMake, OpenBLAS/LAPACK, HDF5, Python, no qchem binaries (each box builds `-march=native`
and keeps its own baselines).  The cloud `runq.sh` pins it by digest and the cloud queues run on it.  2026-12-03 added simple-dftd3
v1.7.0 + libgfortran5 (LGPL-3.0-or-later; pushed as sha256:9606a83b…, the runq re-pin with the D3 row).  NOT in it, by choice: the oracle codes
(CP2K / QE / ABINIT were "optionally"; none has been needed on a rented box yet: a row of its own if one is).  The GUI's ssh back end is GUI
work, not this row.

## D-CONTRACTED-SHELL ✅ (2026-12-03, lane G)

The row as it stood:

| **D-CONTRACTED-SHELL** (found 2026-10-25) | No Gaussian family can build a CONTRACTED shell from code: `PG_Cart::Orbital_IBS` takes a basis-file `Reader` (contracted) or `(exponents, L)` (PRIMITIVE shells only).  So a client holding a radial as (exponents, coefficients, l, centre) -- a pseudo-atomic +U projector -- cannot ask the molecular engine for its integrals except over every primitive (a 16-exponent d radial: 96 Cartesian functions, ~10^7 ERIs), which is why increment 4 wrote its own one-centre path instead of reusing the engine as HubbardProjectorPlan D6 asked | a programmatic contracted-shell constructor (from an `AoShell`-like record: centre, l, exponents, coefficients), or a `Reader` that serves in-memory shells; then the one-centre `BareCoulomb` can be gated (or replaced) by the engine over the CONTRACTED shell -- 6 functions, not 96 · `src/BasisSet/Gaussian/PG_Cart/BasisSet.C` |

Done (branch lane-g-contracted):
- **`PG_Cart::ContractedShell{centre, l, exponents, coefficients}`** (`src/BasisSet/Gaussian/PG_Cart/BasisSet.C`), with an
  `IrrepBasisSet` / `Orbital_IBS` constructor over a list of them: one Block per shell with its (l+1)(l+2)/2 Cartesian components, through
  the same `GaussianRF` + `MakePolarizations` + `PGData::Init` path a basis file's shell takes.  A constructor on the concrete family, so no
  hub face changed (controller 2026-12-03).
- **Coefficients are on the RAW primitives** r^l e^(-alpha r^2), the convention of the `Math::Gaussian{c,0,alpha}` radial a +U projector
  holds; the constructor divides out the x^l primitive norm `GaussianRF`'s contracted constructor folds in (derivation at the body).
  A bad shell (negative l, no exponents, a coefficient count that is not the exponent count, a non-positive exponent) throws
  `std::invalid_argument`.
- **The gate**: `BareCoulomb.TheAtomCentredSetMatchesTheEngineOverTheContractedShellItself` builds the engine over one 3-primitive,
  sign-mixed contracted d shell (6 functions, 5 in the spherical view) and matches `GaussianAtomCentredSet::BareCoulomb` to 1e-12, with no
  per-primitive shells and no hand transform; `AContractedShellWithMismatchedCoefficientsIsRefused` gates the refusals.
- **Not replaced**: the set keeps its closed-form one-centre path (cheap, and the Hubbard route's caller); the engine is now its oracle.
  Re-routing Hubbard.C onto the engine would be a policy/cost choice, not this row.

## D-VEC3-PERCENT ✅ (2026-12-03, lane G)

The row as it stood:

| D-VEC3-PERCENT (lane H 2026-11-23) | `src/Math/vector3d.C` documents `a % b` as "the vector cross product" (line 20), but `operator%` is ELEMENT-WISE modulo (`a.x%b.x`, line 122), and `Cross(a,b)` is the cross product.  A reader who trusts the doc gets a compile error on doubles (it bit M_Calculation.WaterLDA_eqRotated) or a silent wrong result on integers | Fix the doc line, or delete `operator%` if nothing uses the modulo form (grep the callers first) · `src/Math/vector3d.C` |

Done: `Vector3D`'s `operator%` (element-wise modulo) is DELETED, the row's second option: nothing called it, as a build of allTests,
rundeck and qchem_py without it shows (a caller would now be a compile error, not a silent wrong result).  The class doc's `%` line
now names `Cross(a, b)` and says why there is no `%`.

## D3-CLOUD-SKIP ✅ (2026-12-03, lane G)

The row as it stood:

| **The D3 tests FAIL, not skip, where simple-dftd3 is absent; the cloud toolchain image lacks it** (controller 2026-12-03) | Day-10 cloud box (queue 20261203-030737, both jobs): 6 `Dispersion.*` cases in UTHamiltonian fail with "not built: the D3 dispersion correction needs simple-dftd3 ... please run scripts/deps-install" (`Dispersion.C:125`), since configure there says `simple-dftd3: OFF -- not in the shared prefix /opt/qchem-deps`.  Two halves: (1) a test of an OPTIONAL dependency should `GTEST_SKIP` with that reason when the build lacks it, and keep the refusal-by-name case (TheDeckKey...) asserting the refusal; (2) add simple-dftd3 to the ghcr toolchain image so the cloud box tests D3 at all.  Every cloud short tier reads rc=8 until then.  REMAINDER: (1) DONE lane G 36cbdfe67 2026-12-03 (5 gates GTEST_SKIP with the refusal text, the refusal-by-name cases still assert); (2) the image is built (simple-dftd3 v1.7.0, smoke E(CoO2) = -0.0147405295 Ha) and awaits the user's yes to push to the public ghcr.io, then the runq QDIGEST re-pin. | lane G |

Done:
- **(1) 36cbdfe67** (lane-g-d3skip, landed 2026-12-03): the five D3 gates in `src/Hamiltonian/tests/Dispersion.C` and
  `src/Calculation/tests/Dispersion.C` `GTEST_SKIP` with the refusal text when the build has no simple-dftd3; the refusal-by-name case
  (`TheDeckKeyRoundTripsAndWhatCannotRunIsRefusedByName`) still asserts, reading the "scripts/deps-install" refusal when the library is
  absent.  Proven both ways: D3 on 7/7 pass; a no-D3 tree 2 pass + 5 skip.
- **(2) the toolchain image** gains simple-dftd3 v1.7.0 (pin 84cb7cdd, with mctc-lib and toml-f) built by gfortran 15.2.0, plus the
  libgfortran5 runtime; licence label and `LICENSES.txt` add LGPL-3.0-or-later (s-dftd3), Apache-2.0 (mctc-lib), Apache-2.0 OR MIT (toml-f).
  `stage.sh` reads the pins from main's `cmake/Dependencies.cmake` (its old regex skipped hyphenated names) and `push-ghcr.sh` gates on the
  in-image configure line `simple-dftd3: v… smoke PBE D3(BJ)` (E(CoO2) = -0.0147405295 Ha).  In the image the D3 set runs 8/8 with
  Dftd3Smoke.  Pushed with the user's yes (2026-12-03) as `sha256:9606a83b5fc5f6f95d5973701e23f6d57c1b3a46be95eb6b216a80324f3cef63`
  (anonymous pull checked); the runq QDIGEST re-pinned 2026-12-03 by the controller (backup `runq.sh.bak-20261203-qdigest`), after the
  day-11 box finished.  The next cloud box is the first on it: its D3 tests should RUN, not skip.


## V-SYMOPS-ON-BASIS ✅ (2026-12-03, lane B, branch lane-b-symops)

**The defect:** the T3 route-(b) stream fold was RUN STATE ARMED ONTO THE SHARED MOLECULAR BASIS.  The lattice factory `const_cast` the
shared basis and cross-cast it to `StreamFoldable` to call `SetStreamSymmetryOps`; the MnD evaluator stored the fold as
`mutable std::unique_ptr<StreamFold>` and every later collocation read it implicitly; `StreamFoldOrder()` fed the GPW `IDFragment`.  Face 3
(symmetry exchange) was checked first: the ops are not the basis's symmetry, they are one block's imposition.  The hidden state had
already caused one wrong-cache bug (an A/B gate's second arm replayed the first arm's closures until the fold order entered the key).

**The fix** (the screener pattern):
- `StreamFold` (the (pair, offset) orbit record) moved onto the `LatticeSum1E` face; `StreamFoldable::MakeStreamFold(ops, cell, k)` is a
  PURE const builder returning `shared_ptr<const StreamFold>`.  `SetStreamSymmetryOps` / `StreamFoldOrder` are gone.  The declaration
  says why the client holds the fold (it is the block's, not the shared basis's; building is the cost; the holder's identity keys it).
- `CollocateDensity` / `CollocateDensityFolded` / `IntegratePotential` take `const StreamFold* fold` (null = free; static sweeps ignore it).
- The factory builds the fold for an imposed Γ-only run (the same `[stream fold]` line, the same place) and hands it to the Γ block;
  `GPW_Evaluator` holds it, captures it in its closures, passes it per call, keys `IDFragment` on it.  No `const_cast`.
- Kept: the `[fold]` announce as a once-per-basis diagnostic flag (console order unchanged).
- Gates: `StreamFoldGate` passes the fold explicitly and asserts the build is PURE (a free collocation after it is bit-identical to the
  one before); short 2072/2072, 0 movers of 2048; RelChecked 0 warnings; the four `StreamFoldReducedMatchesFull` gates and both
  folded-vs-unfolded SCF twins pass.  Panel/periodic: the controller's cloud box against main 3ee7051ae.

The original row (verbatim):

| [G3] **V-SYMOPS-ON-BASIS** (lane B 2026-11-24, RunPolicy review; not fixed) | `SetStreamSymmetryOps` sits on the molecular basis: run state set onto a basis, outside its three faces (values at r, integral tables, symmetry exchange; user 2026-11-23) | Find whose choice the ops are (the setup / the mesh maker) and hand them to that object at construction; check against face 3 first, it may be legitimate symmetry exchange · lane B note laneB-READY-runpolicy.md |

## D-USAGE-LABELS ✅ (2026-12-03, lane B, branch lane-b-labels; the heat-map spec's item 3)

**The ruling** (user, 2026-12-03, verbatim): "Heat-map labels: Yes a) ... heat map is probably pointless for PW or delta."  Option A of
`lane-b-usage-labels-DESIGN.md`: an OPT-IN capability face beside the hubs, hubs untouched.

**Built:**
- `qchem.BasisSet.FunctionLabels`: `FunctionLabel` {centres (Cartesian; one for an AO or a Bloch sum, the orbit for a SALC), l (-1 mixed),
  component ("x", "xy", a spherical shell's "Y<i>"), exponents, radial (a B-spline's "B-spline i/N")} and `FunctionLabels_IBS::MakeFunctionLabels`
  (EMPTY = this block cannot name its functions after all).  `LabelsFromAoShells` + the `AoShellLabels` mixin (the `AoShellRepresentation`
  pattern): every block that already answers `GetAoShells` names its functions from its shells.
- Implementers: the molecular Gaussian blocks (`EOrbital_1E_IBS`: PG_Cart, PG_Spherical, libcint-Cartesian), the GPW Bloch blocks, the
  radial HF and 1E blocks (Slater / Gaussian: the exponent; B-spline: the spline index), the SALC decorator (from the raw block's labels:
  the orbit's centres; l / component / exponents when every touched AO agrees).  libcint-SPHERICAL returns EMPTY, for the reason its
  `GetAoShells` throws (its component order is not ours).  Plane-wave and δ-fit blocks do not implement it (the ruling).
- `tSCFWaveFunction::MakeBasisLabels` (one per SPATIAL block, a crystal's "Σk" once), forwarded by `tSCFIterator::MakeBasisLabels`;
  `tCalculation::ReportBasisUsage(labels)` files `basis.functions` {spatial label: rows {index, sites, elements, l, component?, exponents?,
  radial?} | "none"}, mapping each centre onto the run's own sites.
- Lane G's defect folded in: `basis.usage` labels carried the console's padding blank ("No Symmetry ").  `Irrep::Label()` is the REPORT
  form (never padded; the spin arrow only with a spin); `Irrep::Write` keeps the blank for the console's column alignment (golden traces).
- Gates: `RadialFactory.EveryRadialBlockNamesItsFunctions`; facade tests on H2O (free and SALC-blocked: an H SALC's label is the orbit
  of both H), Ne (radial), Si k222 (the Σk block); each usage block's spatial label has its functions entry, one row per function, every
  centre on a site.  The first combined sweep caught the libcint-spherical throw (`DZVP_H2O.LibCint_Sph_HF_eqMnD`); fixed as above.

The original row (verbatim):

| [G5] **D-USAGE-LABELS** (lane B 2026-12-02, the remainder of D-EMITAT-LOOP: the heat-map spec's item 3) | The GUI's heat map needs a LABEL table filed once per run beside `basis.usage` (per irrep, in array order: site or orbit, element, l, shell/exponent; a Bloch sum by its atomic function, a SALC by its orbit).  No basis family can name its function i today, so every family needs a new query, and its natural home (`IrrepBasisSet`) is the base of two tier-1 hubs: a DESIGN DISCUSSION first.  Options (A) an opt-in `FunctionLabels_IBS` face reached by an abstract cross-cast, index-only rows where a family has none (lane B's pick); (B) a pure virtual on `IrrepBasisSet` (8 families in one landing); (C) per-family report rows gain a function-index range | rule (A)/(B)/(C), then build it where the basis section files itself (`basis.functions`, keyed by the spatial irrep; a crystal's one list keyed `Σk`) · `src/BasisSet/IrrepBasisSet.C`, `src/Calculation/BasisUsageHistory.C` |

## V-JSON-AT-THE-EDGE ✅ (the four library factories; lane B, 2026-12-03; the controller's order 2, 3, 1)

User, 2026-11-25: *"I am wondering if it makes sense to fully isolate (SOLID::DIP) our code from the particular json library we are using."*
The deck format no longer reaches a library factory; each takes typed options the library owns, and the deck-to-options translation sits in
the policy layer.
- Slice 2 (911dfbde8): `BasisSet::Radial::Factory(const Spec&, EC | Z)`: a one-of-N record (EvenTempered / ExponentList / per-l lists /
  Knots), refused on none, two, or one its family cannot take.
- Slice 3 (11aae4d41): the Gaussian name door deleted (it duplicated `FactoryFromFile(BasisFileOfName(stem), ...)`); a deleted template
  overload makes a leftover `Factory(json, cl)` a COMPILE error -- json converts implicitly to any enum, and two ResponseKernel tests had
  silently bound to the `BasisSetData` overload and thrown at run time.
- Slice 1 (25cd485de): the accelerator json door deleted, with its fallback literals (lane A's G4 row, closed with it); the atom's
  escape hatch is read by `qchem::ApplyAcceleratorKnobs` in the setup, refusing "EMax" and any key the door used to ignore.  0 movers:
  the atom always stated every knob, so the fallbacks never fired for it.
Remainder (a row): `qchem.PeriodicTable`'s interface still imports `qchem.Json` for its record constructors.

The original rows (verbatim):

| [G3] **V-JSON-AT-THE-EDGE** (user 2026-11-25: *"I am wondering if it makes sense to fully isolate (SOLID::DIP) our code from the particular json library we are using."*; on the basis factories: *"Your first examples were me trying figure out how to have one function signature serve a variety of basis set types (each with different parameters).  Maybe I should have just done some simple like std::map<string,std::variant<string,int,double>> .  The point is: those basis factories are open for refactoring if that helps."*) | 67 files name nlohmann; 10 module INTERFACES expose it.  Deck format leaks into libraries: `BasisSet::Gaussian::Factory(const nlohmann::json&, const Structure*)`, `BasisSet::Radial::Factory(const nlohmann::json&, …)` ×2, `SCFAccelerator::Factory(Type, const nlohmann::json&)` (its own comment: "stringly-typed by history"; a typed solid twin exists).  NOT defects: the report (json IS its data model, read by GUI/binding; `report::Set` already hides it from callers) and data-file readers (PeriodicTable's DHF table, PP readers, Gaussian94/BSE) -- a format reader may know its format, kept in `Imp/`.  Full isolation (our own json value type) is REJECTED: nlohmann is stable, a wrapper is pure tax. | Library factories take TYPED options the library owns; the deck→options translation moves to the policy layer (`Calculation`/`Deck`).  For the basis factories (one signature, many basis types, different parameters) weigh: a per-type options record (one-of-N, V-ONE-OF-N), vs a small owned key→`std::variant<string,int,double>` bag; prefer typed where the factory dispatch allows.  Payoff twice: library interfaces stop importing the ~28 MB json BMI.  Sequence AFTER lane G's qchem.Json owner (option C) + Deck non-template seam.  **LANE B, 2026-12-03 (controller order 2, 3, 1):** slice 2 DONE (911dfbde8: `Radial::Factory(const Spec&, EC | Z)`, a one-of-N typed record, 0 movers); slice 3 DONE (the Gaussian json door deleted: it duplicated `FactoryFromFile(BasisFileOfName(name), cl, Engine, Angular)`; a deleted template overload makes a leftover json call a COMPILE error, since json converts implicitly to the `BasisSetData` enum); slice 1 (SCFAccelerator) after lane A's lane-a-ood3 lands, absorbing its G4 row (the json door's Ladder fallbacks trust 0.1 / NProj 4 vs the typed 0.5 / 8: a value change, so an anchor re-judge and a panel) |

| [G4] **The accelerator json door's Ladder fallbacks differ from the typed recipe** (lane A 2026-12-03, controller ruling on G4 item 3) | `SCFAccelerators::Factory(Type, json)` (`src/SCFAccelerator/Imp/Factory.C`, the untyped door the atom's accelerator-sweep escape hatch and `MoleculeSetup` json tests use) fills an UNSTATED key from its own literals: Ladder `NProj` 4, `SVTol` 5e-9, GDM-rung `Trust` 0.1, `switchat` 0, signal `Error`; standalone GDM `Trust` 0.1, gate 1e10.  The typed door holds none since item 3 (the solid's recipe is `SolidAcceleratorDefaults`: Nproj 8, rung trust 0.5, EnergyChange), so the same chain named through the two doors runs two recipes, and the json door's are a policy in a library.  Left unchanged in item 3's landing (changing them moves every json-door run). | retire the json door (its one production client, the atom's escape hatch, states its knobs through `AcceleratorOptions` instead), or align its fallbacks with the kind's policy recipe and judge the movers · `src/SCFAccelerator/Imp/Factory.C`, `src/Calculation/Imp/AtomCalculation.C` |
## D-BLAZE-PERCENT ✅ (2026-12-03, lane G)

The row as it stood:

| D-BLAZE-PERCENT (user 2026-12-03, LOW priority: *"yes please, but not high priority"*) | Blaze gives `operator%` two meanings by operand: the Schur (Hadamard, element-wise) product for matrices, and the CROSS PRODUCT for vectors (`DVecDVecCrossExpr.h`; Blaze's Tutorial offers `v1 % v2` as infix for `cross`).  `src/Math/Blaze.C` (lines 169, 197) and `BlazeCore.C` (126) re-export `blaze::operator%`, so `a % b` on two `rvec_t` compiles as a cross product (and throws or misbehaves off size 3), while a reader may expect element-wise.  Our own `Vector3D::operator%` (element-wise modulo documented as cross) is gone (lane G e7a44a198, D-VEC3-PERCENT) | Add a check to the CleanCode scan: `Cross`/`cross` is the ONLY cross-product spelling in our code, so `%` between two vectors is flagged (matrix `%` = Schur stays allowed); grep today's vector `%` callers first.  AND take the VECTOR re-export out (user 2026-12-03: *"yes take the vector re-export out, it smells bad!"*): a using-declaration cannot pick overloads, so drop `using blaze::operator%` and export a matrix-only forwarder (or a named Schur), then prove with a compile probe that `rvec_t % rvec_t` no longer compiles in an importer (Blaze's own ADL may still find it: check) · `src/Math/Blaze.C`, `BlazeCore.C` |

User rulings 2026-12-03: *"yes take the vector re-export out, it smells bad!"*, then *"Lets just use named Schur(A, B) in our code.  But in
the comments briefly state what that is.  I used the word "direct" for decades because I had never the term Shur or Hademard."*

Done (branch lane-g-blazepct):
- **No `%` reaches an importer.**  The three `using blaze::operator%` (`src/Math/Blaze.C` global and `qchem` blocks, `BlazeCore.C`) are
  gone.  Blaze's own ADL does NOT find it from an importer: its definitions sit in qchem.Blaze.Core's global module fragment, visible only
  through using-declarations, so with those removed `%` compiles for neither vectors nor matrices.  No workaround was needed.
- **`qchem::Schur(A, B)`** in `BlazeCore.C` (the one module that sees Blaze's headers), re-exported into the global namespace by
  qchem.Blaze beside the operators.  Constrained to two Blaze matrices (`blaze::IsMatrix_v`); returns Blaze's expression, so a
  `sum(Schur(D, trans(S)))` fuses exactly as `sum(D % trans(S))` did.  Its Doxygen names all three: Schur, Hadamard, "direct".
- **Callers**: 14 matrix sites in 7 files (IrrepCD.C 7, DiracIntegral.C test 2, ERI4.C 2, PairProjection.C, SCFAcceleratorDIIS.C,
  SCFAcceleratorGDM.C), all of them `sum(A % B)` = Tr-type contractions; **0 vector callers** (found by a `-k 0` build of allTests,
  rundeck and qchem_py without the re-exports, then a second pass with the fix).
- **The probe**: compile-time `static_assert`s on requires-expressions in `src/Common/tests/Blaze.C`: no `%` on `rvec_t`, `rvec3_t`,
  `rmat_t`, `rsmat_t`; `Schur` on real, symmetric and complex Hermitian matrices, not on vectors.  Flipping one fails the build (checked),
  so a returning re-export breaks the build, not a test run.  `TEST(Schur, IsTheElementWiseProduct)` checks the values.
- **The scan**: `scripts/audit-cross-product` (ctest `CrossProductAudit`): `Cross` / `cross` is the only cross-product spelling; it fails
  on an `operator%` defined on our types, a re-export of `blaze::operator%`, or a `CrossProduct`-style second name.  Checked on a planted
  file (3 hits, rc 1).  The tree today: 22 `Cross(` uses, nothing else.

## FINGERPRINT-REPRESENTATION ✅ (2026-12-03, lane A, branches lane-a-ood4 + lane-a-ood5)

**The rulings.**  `spinGroup`: user 2026-12-03, "are we trying automate this?  I think this requires user intervention." (and, on the
design, "is it possible to make this code structure neutral?").  The other three: the controller, 2026-12-03, as a direct application of
the user's `blocks.real` ruling ("contains no information one way or the other about whether this is a warm start"), on lane A's
proposal (side-session-notes `laneA_row103_remainder_PROPOSAL.md`).

**Built:**
- `spinGroup` (lane-a-ood4; c6c8fa63e, 27da1732d): NO automatic widening.  An unpolarized state restores into a polarized run only under
  a STATED `spins` seed: policy SpinWiden, `Calculation::WidenSavedSpin`, one function for every kind.  D/2 each way; each stated site's
  own block (its functions' rows and columns, found through `FunctionLabels_IBS`) is split by the seed library's Hund polarization zeta,
  |s zeta| <= 1 or refused; the policy row files each site's spin, zeta and starting moment Tr_A[(D_up - D_down) S].  Unstated, imposed
  (SALC blocks have no site rows) or unlabelled (plane waves) is refused in the house form; narrowing is refused.  Molecules and atoms
  accept `spins` for this only (a cold run refuses it, policy SpinsUnconsumed).  Gates `DZVP_H2.HF_Pol_Saved_WidenedBreaksTheStretchedBond`
  (RHF save and widened BS-UHF restore both = PySCF to 1e-8), `GPW_Mn2Box.Γ_Becke_Pol_Smear_Saved_WidenedKeepsEachOrder_Long` (both
  orders converge, keep their arrangement and |m|, and rank as the cold starts; MEASURED: each lands in a HIGHER local minimum than its
  cold seed, AFM +15 mHa, FM +4.7 mHa, so the claim is the order, not the energy).
- A RECORDED fingerprint class (lane-a-ood5): `StateFingerprint::recordNum` / `recordStr`, written to `fingerprint/record`, read when
  present, never compared.  `ReadState` moves an older file's entries into the classes they belong to now.
- `accuracy.eps` (the solid's `gpw.accuracyEps` too) is RECORDED: the `grids.*` / `gpw.*` entries judge what it sizes;
  `SizedBySavedState` (all three kinds) reads it.  Gate `CalculationFacade.AnAccuracyTargetIsRecordedNotComparedTheMeshesJudgeIt`.
- `basis.name` and `basis.fileChecksum` are RECORDED when the shells are reported (the shell keys ARE the basis), REFUSE when they are
  not.  Gate `CalculationFacade.AStatedBasisFileIsItsContentsAndASavedStateRefusesAChangedBasisByItsShells` (a comment edit and the
  shipped name load exactly; a moved exponent refuses by `basis.exponents`).
- `basis.engine` became `basis.componentConvention`, still REFUSE: "pg-cartesian" under either engine (libcint's Cartesian components are
  permuted into PG order), "pg-spherical" or "libcint-spherical".  Gate `DZVP_H2O.LibCint_HF_Saved_AnMnDStateResumesExactly` (an MnD
  state resumes under libcint, first iterate = the saved energy to 1e-9).  The spherical crossing is refused by the key, but no
  libcint-spherical state can be written yet (its `GetAoShells` throws, S3b).

The original row (verbatim):

| [G4] **Fingerprint entries that classify REPRESENTATION, not physics** (lane H, 2026-11-18; from the user's blocks.real ruling: a real<->complex change "contains no information one way or the other about whether this is a warm start") | `blocks.real` is gone (the type is a representation step on load: widen exact, narrow only at Im D = 0 to round-off).  Candidates left, read from the fingerprint table: `spinGroup` is REFUSE, but an unpolarized state is a polarized one at ζ = 0 (widening exact; narrowing only at m = 0) -- the user's "UnPol is the special case" bias says it should load, not refuse; `basis.engine` is REFUSE but names which code evaluates the same integrals (numerics, judged by the energy, not the state); `accuracy.eps` is WARM but is a target whose effect the `grids.*` entries already judge; `basis.name` may be a label beside `basis.fileChecksum` | **spinGroup RULED and DONE on lane-a-ood4** (user 2026-12-03: "are we trying automate this?  I think this requires user intervention."; structure neutral on the user's ask): NO automatic widening.  An unpolarized state restores into a polarized run only under a STATED `spins` seed (policy SpinWiden, `Calculation::WidenSavedSpin`, one function for every kind): rho/2 each way, each stated site's own block split by the library's Hund polarization, its starting moments filed; unstated, imposed, or siteless (PW) is refused in the house form; narrowing is refused.  Molecules and atoms accept `spins` for this only (a cold run refuses it, SpinsUnconsumed).  Gates `DZVP_H2.HF_Pol_Saved_WidenedBreaksTheStretchedBond`, `GPW_Mn2Box.Γ_Becke_Pol_Smear_Saved_WidenedKeepsEachOrder_Long` (converges, keeps the order, ranks as cold; it lands in a higher local minimum than the cold start, 4.7-15 mHa, measured).  Imposed restore and the molecular cold seed are OpenWork §2 rows.  REMAINDER: rule the other three entries · `src/Calculation/Imp/SCFState.C` (the fingerprint table), `src/Calculation/Imp/SolidState.C` |
## V-JSON-AT-THE-EDGE ✅ (the four library factories; lane B, 2026-12-03; the controller's order 2, 3, 1)

User, 2026-11-25: *"I am wondering if it makes sense to fully isolate (SOLID::DIP) our code from the particular json library we are using."*
The deck format no longer reaches a library factory; each takes typed options the library owns, and the deck-to-options translation sits in
the policy layer.
- Slice 2 (911dfbde8): `BasisSet::Radial::Factory(const Spec&, EC | Z)`: a one-of-N record (EvenTempered / ExponentList / per-l lists /
  Knots), refused on none, two, or one its family cannot take.
- Slice 3 (11aae4d41): the Gaussian name door deleted (it duplicated `FactoryFromFile(BasisFileOfName(stem), ...)`); a deleted template
  overload makes a leftover `Factory(json, cl)` a COMPILE error -- json converts implicitly to any enum, and two ResponseKernel tests had
  silently bound to the `BasisSetData` overload and thrown at run time.
- Slice 1 (25cd485de): the accelerator json door deleted, with its fallback literals (lane A's G4 row, closed with it); the atom's
  escape hatch is read by `qchem::ApplyAcceleratorKnobs` in the setup, refusing "EMax" and any key the door used to ignore.  0 movers:
  the atom always stated every knob, so the fallbacks never fired for it.
Remainder (a row): `qchem.PeriodicTable`'s interface still imports `qchem.Json` for its record constructors.

The original rows (verbatim):

| [G3] **V-JSON-AT-THE-EDGE** (user 2026-11-25: *"I am wondering if it makes sense to fully isolate (SOLID::DIP) our code from the particular json library we are using."*; on the basis factories: *"Your first examples were me trying figure out how to have one function signature serve a variety of basis set types (each with different parameters).  Maybe I should have just done some simple like std::map<string,std::variant<string,int,double>> .  The point is: those basis factories are open for refactoring if that helps."*) | 67 files name nlohmann; 10 module INTERFACES expose it.  Deck format leaks into libraries: `BasisSet::Gaussian::Factory(const nlohmann::json&, const Structure*)`, `BasisSet::Radial::Factory(const nlohmann::json&, …)` ×2, `SCFAccelerator::Factory(Type, const nlohmann::json&)` (its own comment: "stringly-typed by history"; a typed solid twin exists).  NOT defects: the report (json IS its data model, read by GUI/binding; `report::Set` already hides it from callers) and data-file readers (PeriodicTable's DHF table, PP readers, Gaussian94/BSE) -- a format reader may know its format, kept in `Imp/`.  Full isolation (our own json value type) is REJECTED: nlohmann is stable, a wrapper is pure tax. | Library factories take TYPED options the library owns; the deck→options translation moves to the policy layer (`Calculation`/`Deck`).  For the basis factories (one signature, many basis types, different parameters) weigh: a per-type options record (one-of-N, V-ONE-OF-N), vs a small owned key→`std::variant<string,int,double>` bag; prefer typed where the factory dispatch allows.  Payoff twice: library interfaces stop importing the ~28 MB json BMI.  Sequence AFTER lane G's qchem.Json owner (option C) + Deck non-template seam.  **LANE B, 2026-12-03 (controller order 2, 3, 1):** slice 2 DONE (911dfbde8: `Radial::Factory(const Spec&, EC | Z)`, a one-of-N typed record, 0 movers); slice 3 DONE (the Gaussian json door deleted: it duplicated `FactoryFromFile(BasisFileOfName(name), cl, Engine, Angular)`; a deleted template overload makes a leftover json call a COMPILE error, since json converts implicitly to the `BasisSetData` enum); slice 1 (SCFAccelerator) after lane A's lane-a-ood3 lands, absorbing its G4 row (the json door's Ladder fallbacks trust 0.1 / NProj 4 vs the typed 0.5 / 8: a value change, so an anchor re-judge and a panel) |

| [G4] **The accelerator json door's Ladder fallbacks differ from the typed recipe** (lane A 2026-12-03, controller ruling on G4 item 3) | `SCFAccelerators::Factory(Type, json)` (`src/SCFAccelerator/Imp/Factory.C`, the untyped door the atom's accelerator-sweep escape hatch and `MoleculeSetup` json tests use) fills an UNSTATED key from its own literals: Ladder `NProj` 4, `SVTol` 5e-9, GDM-rung `Trust` 0.1, `switchat` 0, signal `Error`; standalone GDM `Trust` 0.1, gate 1e10.  The typed door holds none since item 3 (the solid's recipe is `SolidAcceleratorDefaults`: Nproj 8, rung trust 0.5, EnergyChange), so the same chain named through the two doors runs two recipes, and the json door's are a policy in a library.  Left unchanged in item 3's landing (changing them moves every json-door run). | retire the json door (its one production client, the atom's escape hatch, states its knobs through `AcceleratorOptions` instead), or align its fallbacks with the kind's policy recipe and judge the movers · `src/SCFAccelerator/Imp/Factory.C`, `src/Calculation/Imp/AtomCalculation.C` |

## V-JSON-AT-THE-EDGE remainder ✅ (2026-12-03, lane B): PeriodicTable's interface json

The Saito record constructors moved into the Imp as file-local readers; the interface no longer imports `qchem.Json`.  With the
constructors gone the records became aggregates, and a leftover `ElementRecordSaito(json)` compiled through C++20 parenthesized aggregate
init (json converts implicitly to the first field's number) and threw at run time -- a deleted template constructor makes it a compile
error.  Short 2082/2082, 0 movers.

The row (verbatim):

| [G3] **V-JSON-AT-THE-EDGE: the remainder** (✅ the four library factories, lane B 2026-12-03 → H3 §"V-JSON-AT-THE-EDGE") | `qchem.PeriodicTable`'s INTERFACE still imports `qchem.Json`: its record constructors `OrbitalRecordSaito(nlohmann::json&)` / `ElementRecordSaito(nlohmann::json&)` are declared there, so every importer of the periodic table pays the json BMI.  A data-file reader may know its format (the row's own exemption), but its parse belongs in `Imp/` | move the two json constructors behind the interface (parse in the Imp, construct the records from typed fields), so the interface stops importing `qchem.Json` · `src/Common/PeriodicTable.C` |

## D-ZEROSPIN-DUP ✅ (2026-12-03, lane G)

The row as it stood:

| [G4] **D-ZEROSPIN-DUP** (lane S, 2026-11-18) | `src/Calculation/Imp/StateView.C:30` keeps its own `ZeroSpin` field; V-FACADE-PARITY P2 exported `qchem::ZeroField` (`qchem.Calculation`) for exactly this | replace it with `ZeroField` the next time `StateView.C` is touched |

Done: `src/Calculation/Imp/StateView.C` no longer defines its own `ZeroSpin`; an unpolarized saved state's m(r) is a
`qchem::ZeroField` (exported by qchem.Calculation, which qchem.StateView already imports, so no new dependency).  Same field, one
definition.


## D-BLAZE-NOT-SYSTEM ✅ (2026-12-03, lane G)

- The `-I` came from 41 CMakeLists that listed `${QCHEM_BLAZE_DIR}` in a PRIVATE include block with our own paths.
- Each now says `target_include_directories(<tgt> SYSTEM PRIVATE ${QCHEM_BLAZE_DIR})`, with the reason on the line.  That covers src, IntegrationTests and CLIapps.
- Checked on the compile database: 1542 C++ commands pass Blaze with `-isystem`, and none with `-I`.  The one plain `-I` left is the Fortran `gauleg.f`, which never reads Blaze (harmless).
- Result: the Release and RelChecked builds (allTests + rundeck) print 0 warnings; the 3 `pstrf.h:161` sign-compare lines are gone.
- Short sweep 2095/2095; anchordiff against main-417bc8b5 shows 0 movers of 1977.
- The original row: find where the plain `-I` comes from, make it SYSTEM, 0 movers expected.
## D-REPORT-TREE-REVIEW, lane B's items ✅ (2026-12-03, lane B; B7 2026-12-04; the row stays open for D4, D6)

Lane G's first read of the whole tree (Ne atom, water, Si through qchem_py) gave each oddity an owner.  Lane B's, in landing order:
- **2417b3a8b (A1, A2, C2 placement, D5).**  No run-root `result` (user: "If the true top level has nothing say ... the json report simply has
  no top level output"): ReportResult files `scf.result` in the scope of whatever ran it -- the run's SCF, a `stages[i]` row, a
  `gridPilot.reconvergences[i]` row, a `geometryPoints[i]` row -- one schema everywhere.  The solid raster pilot's rebuild and
  re-convergence nest under its own scope, its summary cursor-relative (the root-anchored `EmitSection` and its t0-less timeline entry
  went with it).  `folds` is cursor-relative, so each quadrature's fold row files under the builder that made it.
- **848ba22fc (B2-B5, landed 8e1f86b87).**  The molecule's seed files at the run's level, as the solid's; a fit basis's elements file inside its
  own `fitbasis` row (the row opens before the build); one pilot name, `gridPilot` with `sizes`; `scf.standard` carries
  model/pol/nElectrons in every facade.  B6 needed no change (two accelerators built at two times; A1 nests the second).
- **98fc81239 (item 2/8's two findings, controller decisions (a), (b)).**  An SCF's basis usage files one level in,
  `scf.basisUsage.{usage, usageHistory}`; the label table describes the basis, so `basis.functions` files once, in the build's `basis`.
  The solid's `energyPerIteration` / `energyTaylorGap` file under `scf`.
- **02da54972 (item 1 + B1).**  `report::SubRun(name, by, about)` replaces seven hand-rolled Begin/End fences (pilots, audits, the forces
  probe): a reference run files `reference: {by, parent, at, ...}` at its own root, so a reader picks it by that scope, never by its ID
  string; its Hamiltonian builds inside its own `hamiltonian` (the solid's filed under `gridAudit` / `eggBox`).

Reader rules handed to lane G: pick a run by the scopes it holds (a build run holds basis/hamiltonian/seedDensity, an scf run holds
scf, a reference run holds reference); the XC mesh's points are `hamiltonian.nonlinearMesh.points` or the fold row under the
Hamiltonian; the Hartree route's mesh is "Hartree mesh".  Each landing's short sweep: 0 movers.

## The GUI's state save files inside its SCF run ✅ (2026-12-04, lane G; controller's row)

- qchem_py's `save_state` opened its own report run, "<ID> state save", so the GUI's records had a run holding only `stateSave`, while rundeck's save files inside its SCF run.
- Now `run_scf(..., save_to=path)` saves inside the same `report::Run` bracket as the SCF (`qcb_converge` takes `saveTo`); `save_state` / `qcb_save_state` are gone.
- One shape for both drivers: `stateSave` sits beside `scf` in the run.  The GUI's run picker no longer needs a save-run skip rule (qchem-GUI, gated in `Solid2EndToEnd`: no " state save" run, `stateSave` in the SCF run).
- pybind only; no ctest target links it.
- **6718dd0f5 (B7, 2026-12-04).**  Policies in three places (root `policy`, `scf.policy`, `hamiltonian.policy`) is the design: a
  policy files its row where it fired, so nesting is the run sequence (ruled 2026-11-07, "a reader collects every policy array in the
  run's tree").  What was missing was the reader: 19 tests each hand-rolled the same tree walk.  `policy::Rows(run, name)` is that walk,
  beside the writer in `qchem.Policy`; every copy calls it.  A GUI reader (Python) follows the same rule: collect every `policy` array.
  0 movers (tests and a read-only reader).

## V-FOLDPHASE ✅ (closed 2026-12-04, lane B, from `OOD-SOLID-Cleanup.md`; flagged borderline in the RunPolicy review, 2026-11-24)

The row as filed: "`FoldPhase` placement flagged borderline in the RunPolicy review | Lane B to state the client and the alternative;
decide or drop".  DECIDED: keep, no change.
- **The client.**  `GPW_Evaluator::LatticeFoldTerms`, the LEAD block of a k-fold (`PointSetPullback{,GGA}Folded`: the forces and the
  stress walk real space once for every k-block of one lattice basis).  The functions, their gradients and pair products are
  k-independent; only each block's coefficient D e^{-ik.R_n} differs, so the lead needs, per lattice translation n, every OTHER block's
  phase.  It cannot ask block b to do its share: that is the per-block walk the fold exists to avoid.  So `FoldPhase(n)` is the
  operation the client consumes (how my coefficient varies over cells), named for it, not an internal handed out; it sits on the
  data-free capability face `BasisSet::KFoldable` (user ruling 2026-11-22), reached abstract -> abstract.
- **The alternatives, and why not.**  (a) Expose k itself: names the cause, and the lead would rebuild the phase in its own convention
  (the face's comment pins "the convention my own collocation and gather use").  (b) Carry the phase in `KFoldTerm`, as the forward does
  in `PairProjection::foldPhase`: the caller (DensitySampler) would still have to get it from the block.  The two homes (the forward's
  record field, the derivative's face) follow what each client holds -- the forward's terms carry a `PairProjection*`, the
  derivative's a block -- so they are one fact read by two routes, not a duplicate to merge.
- The review's two other candidates are gone since: `SetStreamSymmetryOps` no longer exists, and the collocation screener is built by
  the run's setup and injected (`GPW_Evaluator.C:91`, policy.dAwareScreen).


## D-RK-ONCE ✅ (2026-12-04, lane B, 8f8cabda5)

The row as it stood:

| **D-RK-ONCE** (found 2026-10-25) | Slater integrals R^k of Gaussian radial densities now exist TWICE: `RkEngine` (`src/BasisSet/Radial/Evaluators/Gaussian/Internal/Rk.C`, recursive derivative tables, the atomic HF loops; only the Direct R_k(la,la,lc,lc) and Exchange R_k(la,lb,la,lb) patterns, n = 0) and the closed form inside `GaussianAtomCentredSet::BareCoulomb` (`src/BasisSet/Imp/AtomCentredSet.C` `SlaterHalf`: general (la lb;lc ld), r^{2n} terms, an incomplete beta with integer b), written for HubbardProjectorPlan increment 4 without noticing the first.  The second could not simply call the first: `qcRadial_BS` links `qcBasisSet` (a cycle) and the module is `.Internal.` | ONE general Gaussian R^k kernel BELOW both libraries (qcMath, or a public qcBasisSet module), both consumers on it; first gate the two against each other on the Direct/Exchange patterns they share (a UT may import the Internal module), then retire whichever is redundant -- keep `RkEngine`'s TABLES if they win on the HF loop's cost, as a cache over the shared kernel · `src/BasisSet/Imp/AtomCentredSet.C`, `src/BasisSet/Radial/Evaluators/Gaussian/Internal/Rk.C` |

Controller's two conditions (2026-12-04): the shared kernel must not sit on the `qchem.BasisSet` hub's exported face; and gate the two
existing implementations against each other BEFORE unifying, reporting any disagreement with numbers before choosing a survivor.

**The gate** (verbatim copies of both old routes, `side-session-notes/.../laneB-D-RK-ONCE-gate.cpp`): 484 exponent pairs at LMax 4,
53,240 Direct and Exchange entries.  Relative difference: median 3.4e-16, 99th percentile 3.4e-14, max 1.30e-13.  The worst entry
(Direct l=(4,4), k=0, eab=0.0578, ecd=6.854) against a 60-digit Python `decimal` reference 1.22897798971898610e+04: RkEngine's
recursion 3.0e-16 off, the closed form 1.3e-13.  No correctness finding: the closed form is an incomplete beta with an ALTERNATING sum
that cancels as x = β/(α+β) → 1 at high b, so the recursion survives.

**The design.**  The s<r half H_b(m) = ∫dr r^{2b-1} e^{-αr²} ∫_0^r ds s^{2m} e^{-βs²} is Γ(m+½)/4 · (-∂_α)^{b-1}[α^{-1}(α+β)^{-(m+½)}];
the Leibniz rule gives D_n = Σ_{j<n} C(n-1,j) D_j h_{n-1-j} with h_i = i!((m+½)(α+β)^{-i-1} + α^{-i-1}), every term positive.
- `qchem.Math.GaussianSlater` (qcMath, below both qcBasisSet and qcRadial_BS, so no link cycle and no `.Internal.` import):
  `SlaterHalves(α, β, m, bMax)` (the column H_1..H_bMax), `SlaterHalf` and `SlaterRk` (both halves), refusing a bad parity or range.
- `RkEngine` fills its Iab/Icd tables from `SlaterHalves` (the HF loop's cache, kept); the `Pi12/8` factor and `fk` are gone.
- `GaussianAtomCentredSet::BareCoulomb` calls `SlaterRk`; its `SlaterHalf` / `SlaterPrimitive` are deleted.

Tests: UTCommon `GaussianSlater` (8 rows against the 60-digit table, tolerance 2(b+3)²ε, where the old closed form was up to 2.6e-12
off; the column identity; symmetry and parity refusal); UTBasisSet_Radial `GaussianRk` (RkEngine's direct and exchange entries =
`SlaterRk` at 8ε).  Short sweep: anchordiff vs lane-b-policyrows gives 6 atom movers, |ΔE| ≤ 1.02e-10 Ha (U and Xe converge in 1-2
fewer iterations).


## D-RUNQ-FETCH-RETRY ✅ (2026-12-04, lane G; `~/Code/qchem6-runs/cloud/runq.sh`, outside the repo; backup `runq.sh.bak-20261204-fetchretry`)

**The defect.**  Day 12 (console `qchem6-runs/cloud/runq-day12-20261204.console`): land-s-plain3's FINAL results fetch (rsync over ssh)
hit ONE `ssh: connect to host … port 22: Connection timed out` at 14:16:35 and was never retried.  Its LastTest.panel.log and the panel
timings were lost, although the box lived until 14:30.  The 10-minute background SYNCER had left a partial set (short.out, panel.out,
a timings.txt without `panel_rc`), so the job's summary read `panel:` (empty).

**The fix** (user ruling 2026-12-04: retry only when a try FAILED, and leave exactly one full set).
- A try counts as complete when rsync exits 0 AND the job's `timings.txt` ends in selftest-job.sh's `done` stamp (or the box guard
  wrote HUNG).  rsync's exit code alone would pass the SYNCER's older timings.txt; so would a files-exist check.
- 3 tries, 15 s and 30 s apart, into the same result dir.  rsync -a is idempotent, each file landing by rename, so one set remains.
  Every failed try is logged with its rc.
- A job still incomplete goes on FETCH_PENDING.  When the queue empties, BEFORE `lease_off`, it gets one more try with the lease still
  held, so the box guard cannot delete first.  The console then says RECOVERED (noting the job's summary line came from the
  incomplete set) or GAVE UP.
- Test hook, `--stub` only: `$STUB/FETCH_FAILS` holding N fails the next N fetches with rc 255.

**Proof** (stub, scale 60, a real podman job): 2 injected failures → "complete on try 3"; 3 injected failures → "INCOMPLETE after 3
tries", then "RECOVERED at the idle check" before the guard deleted the box.  `--smoke` runs no job, so it cannot cover the fetch.
## D-TIMING-GATE ✅ (closed 2026-12-04, lane G, lane-g-timinggate; the SymmetrizeMesh half by lane A, 07a92c233)

The row as it stood:

| [G9] **D-TIMING-GATE** (found 2026-10-04) | `M_PG_BoxWalk.SeparableContractionGate` (`src/BasisSet/Gaussian/tests/M_PG_BoxWalk.C`, `EXPECT_GT(worstRatio, 1.0)`) asserts a WALL-CLOCK ratio (contraction not slower than the box walk) and failed ONCE under `ctest -j8` load (passed alone, and 5x under ctest -R, and on the re-run of the full sweep).  A timing assertion in a unit test is a flaky gate by construction: either measure the work done (task/flop counts) or move the speed claim to a benchmark; keep the accuracy half of the test.  **Second instance (lane S 2026-12-01, controller: a wall-clock gate must be load-proof, or measure CPU or instruction counts):** `InvariantAngularMesh.C3vSiteAtTheGGADegreeBuildsInSeconds` (`src/Structure/tests/SymmetrizeMeshUT.C:384`, `seconds < 20.0`) read 24.27 s in a GGA short run at load average 15-20 and passed in the same set's rerun; its siblings :427 (60 s) and :453 (30 s) are the same shape.  FIX: lane A, after xcquad: all three time the calling thread's CPU (`CLOCK_THREAD_CPUTIME_ID`, load-proof, a hang still burns it), bounds generous but far below the 2h20 hang, both wall and CPU printed | `grep -n worstRatio src/BasisSet/Gaussian/tests/M_PG_BoxWalk.C` |

**Closed.**  `src/BasisSet/Gaussian/tests/M_PG_BoxWalk.C` gets one file clock, `ThreadCpuMs()` (CLOCK_THREAD_CPUTIME_ID), and its three
remaining wall-clock speed ASSERTIONS use it: SeparableContractionGate (now the min of 3 trials), OffsetEnumerationIsNotTheCost and
WhatTheGeometryHoistWouldBuy's `best` (WhereTheContractionSpendsItsTime already used thread CPU and now shares the clock).  Wall is still
printed beside CPU where the tables showed it.  SkewSeparableContractionGate asserts nothing on time and keeps its wall printout.
**Load proof:** 32 concurrent copies of the three tests on the 16-thread janr2: 32/32 pass, the walk/contract CPU ratio stays 2.9-3.1x
while the wall inflates up to 7x.
**A false contract found on the way (D-FALSE-CONTRACT):** the gate's comment said "asserted on the worst of the three L>0 cases" but the
min ran over all four, s x s included.  s x s was the binding case (1.8x Release) and read 0.97x in the bounds-checked RelChecked build, so the
gate was RED there.  Now the min runs over L>0 only, as the comment says: 15/15 pass in Release and RelChecked.

## D-REPORT-TREE-REVIEW ✅ (closed 2026-12-04; lane G's last items D4, D4b, D6 on lane-g-reporttree; lane B's items in the section above)

The row as it stood:

| [G5] **D-REPORT-TREE-REVIEW** (user 2026-11-04) | the run report's JSON tree has grown section by section; nobody has read it whole |  **FIRST PASS DONE (lane G 2026-12-03, Ne atom / water / Si through qchem_py at main 6b5d99f83; evidence: side-session-notes `laneG-report-tree-review.md`), owner per item (controller 2026-12-03).  LANE B's ITEMS DONE except the shared D4 / D6 → H3 §"D-REPORT-TREE-REVIEW, lane B's items":** [B] A1 the solid raster pilot's re-convergence rebuilds basis/grids/hamiltonian/scf/result at the run ROOT, overwriting the first SCF's `result` (iterations 5 = reconvergeIterations) (DONE 2417b3a8b: no run-root `result`; every SCF files `scf.result` in its own scope); [B] A2 molecule `folds` "XC mesh" carries the SEED mesh's numbers (ops 0 beside `pointGroupOps` 4) (DONE 2417b3a8b); [B] B1 pilot/audit reference runs have no `hamiltonian` level in any facade (DONE 02da54972, with item 1: `report::SubRun`, each reference run files `reference: {by, parent, at}`); [B] B2 the seed under `basis` (molecule) vs at root (solid) (DONE 848ba22fc); [B] B3 a fit basis's `elements` beside its `fitbasis` row, not in it (DONE 848ba22fc); [B] B4 `atomPilot` / `xcMeshPilot` / `rasterPilot` for one role (DONE 848ba22fc: `gridPilot` + `sizes`); [B] B5 `scf.standard` has model/pol/nElectrons in the atom only (DONE 848ba22fc); [B] B6 `accelerators` filed twice in the solid (no change: two builds at two times, A1 nests the second); [B] item 2/8 basis usage in both runs (DONE 98fc81239: `scf.basisUsage`, `basis.functions` once in the build; the solid's `energyPerIteration` / `energyTaylorGap` under `scf`); [B] B7 policies in three places (DONE 6718dd0f5: by design, nesting = run sequence; the missing piece was the READER, now one `policy::Rows(run, name)` beside the writer, replacing 19 hand-rolled test walks); [G] C1 `timing` keys embed `[xN, s/call]` (DONE lane G 5645e2a82: keyed by name, {seconds, calls, perCall}); [G] C2 `folds` / `gridAudit` keyed by display strings with data (DONE lane G 5645e2a82: rows; [B] then places `folds` cursor-relative, ending its two writers; DONE 2417b3a8b); [G] C3 run IDs embed geometry + timestamp (GUI splits them; note only); [G] D1 empty "state save" runs (DONE lane G: `SaveState` files `stateSave` {path, label, converged, withOrbitals} one level in); [G] D2 `symmetry: {}` (DONE lane G: `ResolveImposition` always files `imposed` none/spatial/Shubnikov + its op count); [G] D3 `nonlinearMesh.siteMoments` is a prose sentence (DONE lane G: {source: xcMesh | sitePartition, what}); [G/B] D4 `Hartree` vs `Vxc_DFT` section naming, a trailing space in a rasterPilot term label; [B] D5 a timeline entry without `t0` (the raster pilot's root-anchored `EmitSection`: inside lane B's A1, controller 2026-12-03; DONE 2417b3a8b); [G/B] D6 cache records in four places; [-] D7 not a defect (lane B): `folds.ops` = the ops the DENSITY is averaged over, `pointGroupOps` = the ops the MESH is invariant under. go over the whole json tree of one atom, one molecule and one solid run looking for apparent oddities: a key nested under the wrong owner, a root-anchored `EmitAt` that breaks run order (`boxTasks`, `latticeSums`), one key two writers overwrite.  Known so far (lane B, 6a0b913f): `fitbasis` rows reach the JSON but never the console (`Scope` skips arrays of objects, `Row` renders nothing), and a grid audit's reference Hamiltonian files straight under `gridAudit` / `eggBox` with no `hamiltonian` level (DONE 02da54972, B1).  Rule: nesting = run sequence, so an odd spot is a sequencing or ownership question.  Log each oddity and fix in batches, in lockstep with the GUI's reads · `src/Common/Reporting.C`, the facades, `qviz/gridinfo.py` |

**The last three items.**
- **D4, term section names (user rulings 2026-12-04: "a ... I really like Vee/Ven/Vxc/Vex/Vnn/Vc with DFT/HF (and other) qualifiers, system",
  then "a, use Vee_Exact / Vee_Fit / Vee_Fit_Dunlap").**  The qualifier names what distinguishes the FORMULA: for Vee the method, for Vxc the
  theory, for Ven the potential.  The Coulomb term's report section, "Hartree" on every route, is now the term's rule name: `Vee_Exact` (the
  molecule's exact four-centre J), `Vee_Fit` (the δ, multipole, analytic and periodic G-space fits), `Vee_Fit_Dunlap` (the Gaussian Dunlap
  fit).  Every term section files `operator` ("Vee", "Vxc"), set in ONE place (`BuildTermFit`, and the exact-J scope), so a reader finds "the
  Coulomb term" by its operator and never branches on the route.  The solid pilot's term rows follow: `Vee_Fit`, `Ven_PP_Long` (was
  "V_long"), and `Vxc_DFT` with an `l0` field (was the prose "XC on L0 (MEASURED)"), each with `operator`; the pilot's grid-knob rows ("XC
  Becke mesh", "XC Becke climb", "density ball") name no term and keep their labels.  Report keys are not deck keys, so no alias: the C++
  tests (CalculationFacade, FacadeMatrix: now by operator) and the GUI (qchem-GUI `gridinfo.term_section`, which still reads a saved
  workspace's pre-D4 "Hartree") moved in lockstep.  REMAINING, not D4: the CLASS renames (Vee_HF -> Vee_Exact, Vee_Fit's two sources,
  Vee_FitDunlap -> Vee_Fit_Dunlap), recorded in doc/HamiltonianSprintPlan.md's term-name table.
- **D4b.**  The pilot's `besideTerm` label kept the space before its cut '(' detail; trimmed.
- **D6, cache records in four places: by design (controller 2026-12-04).**  `report::Accumulate` is cursor-relative, so a table's tally lands
  where it was first filled: the basis build, the seed at the build root, the SCF iterations at the run root, a pilot's re-convergence.
  That is the run sequence (like B7's policies).  The missing piece was a reader: qchem-GUI 55ab4ef `qviz/cacheinfo.py` totals them (the
  Basis tab and the agent's get_basis show the line).  Seen on the way: Si's `repulsion3C` files one entry with 0 bytes (a realization the
  tally cannot size); the reader names such kinds rather than hiding them.


## D-POINTSET-CAST ✅ (2026-12-04, lane B, 780443b6a)

The row as it stood:

| [G1] **D-POINTSET-CAST** (controller 2026-11-19, READY 4) | `DensitySampler_Singles` discovers `BasisSet::PointSetPullback<T>` by a cross-cast between abstract faces (justified at the site, refusing by name through `MeshDerivativeGap`, base order checked in `GPW_IBS`); the controller prefers injection | Inject the capability at the factory that builds the sampler; rides V-NONLINEAR-MESH, which moves the sampler's construction anyway · `src/ChargeDensity/Internal/Imp/DensitySampler_Singles.C`, `Records/OpenWork_History5.md` READY 4 |

User rulings 2026-12-04 (through the controller): "(a) Evaluatable_IBS"; then "1 a, 2 a." and "a, CentreForward / CentreAdjoint.  Displacement
makes me think of finite difference."  The design note is `side-session-notes/.../laneB-D-POINTSET-CAST-design.md`.

**What forced the casts.**  Only the concrete IBS (GPW_IBS, PG_Cart, the SALC block) was a `PointSetPullback`.  Every hand-over after it is a
`tobs_t<U>*` (= `Orbital_1E_IBS<U>`) through hub types: the BasisSet container, Irrep_WF / IrrepCD, `BlockDensity` in qchem.ChargeDensity,
the sampler's `SampledBlock`.  So a client recovered the face by a cast: 6 in the XC sampler, 2 in the δ density fitter, 4 in the SALC
forwarders.  The cause was the face sitting OUTSIDE the hand-over type, not its being a separate face.

**Rejected.**  A typed field in `BlockDensity` / `SampledBlock` (IrrepCD holds only `tobs_t`, so the cast moves, not goes, unless three hubs
change up the chain); a block→face map at the Hamiltonian factory (pointer keys); keeping the cast.

**The design (the MatrixForward / MatrixAdjoint pattern: two faces of one object, never a third face that is both).**
- `CentreForward<T>`: `Forward(pts, owner, st, CentreJets<T>&)` (was `Evaluatable_IBS::JetsOn`) and the protected `FillJets` writer door.
  `CanGiveJets` is deleted: it had no production caller (only M_GeometryDerivatives), and `Forward` refuses by name.
- `CentreAdjoint<T>`: `CanAdjoint` / `Adjoint(pts, c, D, st)` (was `Can/MakePointSetPullback`), `CanAdjointGGA` / `AdjointGGA`,
  `AdjointFolded`, `AdjointGGAFolded`; `Result {gradient, moment, perPoint}`, perPoint being the derivative with respect to the points, the
  centres held.  The defaults refuse with a reason; the face is data-free, so the client holding the block names it.
- `Evaluatable_IBS<T>` derives both, virtually, so every orbital block IS both and a client binds `const CentreAdjoint<U>&` by an implicit
  upcast.  `PointJets<T>` → `CentreJets<T>` (the `:CentreJets` partition); `qchem.BasisSet.PointSetPullback` is retired.
- GPW_IBS's `CanAdjoint` is now `CanOneElectronPullback()`: false exactly in the home-only mode, where its `Adjoint` refuses (the old face
  answered true there).
- HubInterfaceAudit stayed green with the snapshot unchanged: `Evaluatable_IBS` lives in qchem.BasisSet.IrrepBasisSet, which is not a
  snapshotted file; `Orbital_1E_IBS` inherits the widening, which the rulings approve.

Gate: `RadialFactory.ARadialBlockRefusesACentreAdjointWithAReason` (the radial families answer Can false and refuse: the branch the null cast
had, which no test reached).  Short sweep 2117/2117, anchordiff vs main's land-g-reporttree sweep 0 movers; Release and RelChecked 0
warnings.  It touches the XC force path, so a cloud panel at landing (controller).  Remainder: the k-fold's KFoldable cast, row
D-KFOLDABLE-CAST.

## D-BODIES-TU-LOCAL ✅ (closed 2026-12-04, lane G)

The row as it stood:

| [G9] **D-BODIES-TU-LOCAL** (lane H 2026-11-23, the clang 23 exposure grep of V-MESH-FACTORY step 5; controller: one row under the bodies-to-Imp rule) | Four module INTERFACE units hold non-inline function bodies that reach TU-local helpers.  This is not ill-formed: clang 23's -WTU-local-entity-exposure fired only on `qchem.SymmetrizeMesh`, whose exported INLINE bodies called static helpers, and those bodies moved to `Lattice_3D/Imp/SymmetrizeMesh.C` (aedca3550).  These four are the same shape one `inline` away, and every edit to a body rebuilds every importer: `src/Mesh/XCPolicy.C` and `src/Mesh/BeckeClimb.C` (static helpers), `src/Calculation/GeometryOptimizer.C` and `src/Calculation/WyckoffMap.C` (anonymous namespaces) | REMAINDER: `src/Mesh/XCPolicy.C` only, after lane S's lane-s-xcinv and lane-s-xcinv-plain land (controller 2026-12-03); BeckeClimb, GeometryOptimizer and WyckoffMap DONE lane G 2026-12-03 (one commit each, verbatim moves to their `Imp/` TU).  Move each body and its helpers to the module's `Imp/` TU (CLAUDE.md: "Function bodies belong in Imp/XXX.C"), one commit per module.  0 movers expected; `scripts/import-blast --diff` gives each one's saved rebuild · lane H step 5 READY (side-session-notes) |

**Closed.**  The last of the four, `src/Mesh/XCPolicy.C` (lane S's plain-mesh branch landed as 7dd0efcc7): its 289 lines of non-exported
bodies -- the Becke recipe and ladder (`BeckeXCParams`, the rung functions over the static degree/radial tables), the cost model, the
Uniform-vs-Becke selector `ResolveXCMesh` and its static helpers -- moved verbatim to the new `src/Mesh/Imp/XCPolicy.C`, with the
`<cassert>` global fragment (all five asserts are in the bodies).  The interface now holds declarations, templates and constexpr only.

## D-KFOLDABLE-CAST ✅ (2026-12-04, lane B, 2106e7c24)

The row as it stood:

| [G1] **D-KFOLDABLE-CAST** (lane B 2026-12-04, split from D-POINTSET-CAST) | the XC sampler's k-fold finds a block's fold domain by `dynamic_cast<const BasisSet::KFoldable*>(bs)` (`DensitySampler_Singles.C` `FoldedBlocksT` and its GGA twin, 4 sites; `Vee_Fit_Forces.C` FitBlocks may share the shape): the same pattern D-POINTSET-CAST removed, a block capability outside the type every hand-over carries | design note first: the precedent is a face `Evaluatable_IBS` derives (fold domain + phase, default "does not fold"), a widening of `Orbital_1E_IBS` that needs a hub ruling · `src/ChargeDensity/Internal/Imp/DensitySampler_Singles.C`, `src/BasisSet/KFoldable.C` |

User ruling 2026-12-04 (through the controller): "(a) F, the lattice-only face (recommended);" with the question "If we think k folding as
really irrep folding, does the concept of irrep folding apply to molecules?  COnnection with SALC?"  The controller's GO: build F in the
NEUTRAL shape, Bloch realization only.  The design note (options K1-K4, F, F', and §5 on the irrep-fold generalization) is
`side-session-notes/.../laneB-D-KFOLDABLE-CAST-design.md`.

**The answer to the question.**  Yes: every centre adjoint is linear in D, so the irrep blocks of ONE parent basis share one real-space pass
whenever their densities fold to one parent density.  Bloch: D(R_n) = Σ_k D_k e^{-ik·R_n} (what the k-fold already did).  SALC:
D_AO = Σ_Γ O_Γ D_Γ O_Γᵀ (what `WholeSystemFock_IBS` already does for HF, and what the SALC block's `FoldUp` does one block at a time).

**Rejected.**  K1 (`CentreAdjoint` derives `KFoldable`): a lattice question on every orbital block, seen by every molecular client of the
face, the weaker ISP fit.  K2 (a third face on `Evaluatable_IBS`): the same reach.  K3 (the domain in `SampledBlock` / `BlockDensity`): the
D-POINTSET-CAST "B" reason, three hubs up the chain.  F' (move only the domain to the plan): leaves `CentreAdjoint` its two lattice members.
K4: keep the casts.

**The design (F, neutral names).**
- `qchem.BasisSet.IrrepFold` (new, not a snapshotted hub): `IrrepFold` = `FoldDomain()` + `FoldTransform()`.  The transform is a one-of-N
  record (`IrrepFoldTransform`, V-ONE-OF-N): the BLOCH realization wraps the block's `KFoldable` phases; its typed accessor `Bloch()` throws
  on a mismatch; the SALC arm is the open row D-IRREPFOLD-SALC.
- `IrrepFoldAdjoint<T>` : `IrrepFold` carries `AdjointFolded` / `AdjointGGAFolded` over `IrrepFoldTerm {member, D}`.  They LEFT
  `CentreAdjoint`, which keeps only the per-block `Adjoint` / `AdjointGGA`: no molecular face carries a lattice member.
- `FoldPlan`: built by the factory (`Ham_PW_DFT::BuildTerms`, `FoldPlanOf`, the one cross-cast, where the factory convention allows it),
  keyed by the block's `Instance()` serial (not a pointer), handed through `MakeDensitySampler` / `MakeDensityGradientSampler` /
  `MakeAuxiliaryFitSampler`.  Empty = every block goes alone (molecular runs).  A NON-empty plan THROWS for a block it does not know, so
  the design note's risk (a stale plan silently un-folding) cannot happen quietly.
- `GPW_IBS` implements `IrrepFoldAdjoint<T>` and converts the terms to `KFoldTerm` for `GPW_Evaluator::PointSetPullbackFolded`;
  `KFoldTerm` / `LatticeFoldTerms` are untouched (lane G's file).
- HubInterfaceAudit green, snapshot unchanged.

Gate: `RealComplexTerms.TheBeckeXcPullbackFoldsTheKBlocksOfOneLatticeBasisToThePerBlockSum` now builds its plan explicitly; folded vs per-block sum 8.69e-15 (F), 2.35e-13 (V), so
the fold is active, not silently alone.  `RadialFactory.ARadialBlockRefusesACentreAdjointWithAReason` checks a radial block is not an
`IrrepFold`.  Short sweep 2117/2117, anchordiff vs lane-b-pointset 0 movers of 2093; Release and RelChecked 0 warnings.  It touches the XC
force path, so a cloud panel at landing (controller).  Remainders, filed as DEBT of this structure-neutral fix (user: "it is temporary
technical debt, not a new feature"): D-IRREPFOLD-SALC, D-IRREPFOLD-FORWARD.

## D-IRREPFOLD-SALC ✅ (2026-12-05, lane B, ed5065614)

The row, verbatim:

| [G1] **D-IRREPFOLD-SALC** (lane B 2026-12-04; DEBT left by the structure-neutral D-KFOLDABLE-CAST fix, user 2026-12-04: *"it is temporary technical debt, not a new feature"*) | the neutral `BasisSet::IrrepFold` face exists (qchem.BasisSet.IrrepFold: `FoldDomain` + the one-of-N `IrrepFoldTransform`, `IrrepFoldAdjoint<T>`, the factory-handed `FoldPlan`), but only its BLOCH realization is built.  A symmetry-blocked molecule does not use it: `SymmetryAdapted_IBS::Adjoint` / `AdjointGGA` forward to `itsRaw` on `FoldUp(D)` = O_Γ D_Γ O_Γᵀ ONE BLOCK AT A TIME, so the XC force/virial's orbital side (and the δ fitter's repulsion pullback) runs g full raw passes for g irreps where one pass of D_AO = Σ_Γ O_Γ D_Γ O_Γᵀ gives the same sum (the adjoint is linear in D).  Pass count g: 4 for C2v water, 8 for D2h; NOT measured yet, and FORCE-only (once per geometry step) | the SALC realization: `IrrepFoldTransform`'s SALC arm (O_Γ), `SymmetryAdapted_IBS` implements `IrrepFoldAdjoint<double>` (Σ_Γ FoldUp, one raw `Adjoint`), a `FoldPlan` from the MOLECULAR DFT Hamiltonian factory, the δ fitter through the same plan; gate: folded == per-block sum (as `RealComplexTerms.TheBeckeXcPullbackFoldsTheKBlocksOfOneLatticeBasisToThePerBlockSum`); MEASURE the force call on water (C2v) and a D2h molecule before and after, and record the g× here · `src/BasisSet/IrrepFold.C`, `src/BasisSet/Internal/SymmetryAdapted_IBS.C`, H3 §"D-KFOLDABLE-CAST" |

**What landed.**  The SALC arm of the irrep fold, on the face D-KFOLDABLE-CAST built for it:
- `IrrepFoldTransform::SALC(O_Γ)` (the one-of-N record's second realization; the typed accessor `SALC()` throws on a mismatch, as `Bloch()` does).
- `SymmetryAdapted_IBS` implements `IrrepFoldAdjoint<double>`: its fold domain is its raw basis (`{raw Instance serial, 0}`: no grid ladder),
  and `AdjointFolded` / `AdjointGGAFolded` fold every member's D up into ONE AO density, `D_AO = Σ_Γ O_Γ D_Γ O_Γᵀ`, then call the raw
  basis's `Adjoint` / `AdjointGGA` ONCE.  A member's D arrives widened onto the complex face (the sampler's convention); a non-zero
  imaginary part THROWS.
- `FoldPlanOf(const rbs_t*)` in the molecular term factory (`TermFactories.C`, the one abstract-to-abstract cross-cast) hands the plan to:
  - the XC samplers (`MakeDensitySampler` / `MakeDensityGradientSampler` on a real δ basis gained the `folds` argument; the singles sampler's
    existing `FoldedEntriesT` groups the blocks, unchanged);
  - the δ Hartree fitter: `MakeDeltaDensityFitter(..., folds)`.  `FirstOrderDensityFit<double>` gained the whole-density face
    `MakeRepulsionPullbackBlocks` (per-block default, the `<dcmplx>` face's twin), and `DeltaDensityFitter` overrides it.  Its leg 2 (ρ at
    the moving points) groups every block of one domain, BOTH spins (the Hartree field is spin-free), and walks the raw basis once.
    `Vee_Fit<double>::PullbackBlocks` now asks that face instead of the tStatic_PC per-block default.

**Measured** (the row asked for it; serial, `QCHEM_OPENMP_THREADS=1`, min of 3 repetitions, LDA + δ Hartree, DZVP, the per-term
`AddForces` at the converged D; a busy box, `memsafe -T` was held by another timed job, so blocked vs free in ONE process is the comparison):

| run | XC force | δ Hartree force | all term forces |
|---|---|---|---|
| SF6 free (1 block, 731960 points) | 10.6 s | 17.3 s | 49.8 s |
| SF6 blocked D2h (8 irreps), before | 67.8 s | 88.2 s | 191.0 s |
| SF6 blocked D2h, after | 10.7 s | 17.4 s | 60.4 s |
| water free (89404 points) | 0.144 s | 0.361 s | 1.77 s |
| water blocked C2v (4 irreps, 24308 points: the folded mesh), before | 0.083 s | 0.302 s | 1.13 s |
| water blocked C2v, after | 0.040 s | 0.248 s | 0.95 s |

So the g× was real: 6.3× on the D2h XC force and 5.1× on its δ Hartree force, now gone (blocked == free to within 1%).  Water's blocked run
was never g× slower than its free run, because the imposed mesh folds to one point per orbit; the fold still halves its XC force.  The 10 s SF6
blocked-vs-free remainder is the 1E pullbacks (kinetic, nuclear: per block through `FoldUp`, 7× of a small bucket) and SCF-side setup, not
filed: once per geometry step, and a fold of the 1E faces needs a whole-density face on each.

**Gates.**  `GeometryDerivatives.SALCBlocksFoldTheirPointSetPullbackIntoOneRawPass` (C2v water's four blocks, random D_Γ): folded vs the
per-block sum 2.2e-15 (LDA, of 3.0) and 2.8e-14 (GGA, of 89), gradient, per-point and moment; the record's accessors and the non-real-D refusal.
End to end, `HamiltonianForces.ASymmetryBlockedRunsForceIsTheUnblockedRunsForce` still holds blocked == free at 1e-6 through the folded paths
(δ XC on Becke, δ Hartree).  Remainder: D-IRREPFOLD-FORWARD (the per-iteration forward twin), unchanged.

## D-IRREPFOLD-FORWARD ✅ (2026-12-05, lane B, 9f0ad370e)

**The row, verbatim (OOD-SOLID-Cleanup.md):**

| [G1] **D-IRREPFOLD-FORWARD** (lane B 2026-12-04; DEBT left by the structure-neutral D-KFOLDABLE-CAST fix, same ruling) | the bigger molecular lever of the same fold, on the FORWARD side and once per SCF ITERATION: a symmetry-blocked molecule's δ quadrature and its PointCoulomb projection run the raw basis per irrep block (the SALC header: "k irreps pay k raw passes (a whole-system pass, built once and sliced, is the later lever)"), while HF already folds (`WholeSystemFock_IBS`, V1.31: one AO density, one AO Fock, sliced).  ESTIMATE, not measured: the per-iteration XC collocation and δ-Hartree projection of a g-irrep molecule cost up to g× their whole-system pass, so ~4× on that bucket for C2v and ~8× for D2h, scaled by the bucket's share of the iteration | design note first: the forward twin of the irrep fold (fold the irrep D into the parent once, collocate / project once, slice the matrix back per irrep), on the same `IrrepFold` face and `FoldPlan`, beside `WholeSystemFock_IBS`; measure the bucket's share on water and a D2h molecule first · `src/BasisSet/Internal/SymmetryAdapted_IBS.C`, `src/ChargeDensity/Internal/Imp/DensitySampler_Singles.C` |

**The premise, measured and refuted.**  Serial (QCHEM_OPENMP_THREADS=1), DZVP, each case converged blocked and free in one process, from each
run's own timing ledger (design note `side-session-notes/…/laneB-irrepfold-forward-DESIGN.md`):

| run | SCF s/iter free | SCF s/iter blocked | H_xc + ρ sampling, free | same, blocked |
|---|---|---|---|---|
| H2O LDA δ-Hartree (C2v, 4 blocks) | 0.94 | 0.29 | 2.04 s | 0.27 s |
| SF6 LDA δ-Hartree (D2h, 8 blocks) | 14.7 | 1.73 | 91.8 s | 6.4 s |
| SF6 PBE default route (D2h, 8 blocks) | 8.14 | 5.19 | 30.5 s | 2.7 s |

The per-iteration forward is far CHEAPER blocked.  The imposed mesh folds to one point per orbit (g× fewer points), and the per-block tables
are n_Γ wide (Σ_Γ npts·n_Γ² < npts·N²).  The δ Hartree goes through `DeltaDensityFitter` on the same singles tables, not through the
analytic (ij|δ) route (`SymmetryAdapted_IBS::MakePointCoulomb`, one raw pass per block in both directions), which the molecular term factory
never picks; that route stays unfolded, unreachable today.

**The debt that did exist: the SETUP tables.**  `DeltaFit_IBS::Table` / `GradTable` asked each SALC block for its values at a point chunk,
and the block had only the POINTWISE op (Oᵀχ(r)), so each of the g blocks evaluated the whole raw basis at every point.  On SF6 the folded
mesh's Φ / ∇Φ tables therefore cost a free run's (PBE: 25.7 s blocked vs 22.4 s free, 29% of the blocked wall).

**What landed.**
- `IrrepFoldForward<T>` (qchem.BasisSet.IrrepFold, beside `IrrepFoldAdjoint<T>`; not a hub): `ParentPointValues` / `ParentPointGradients`
  (the parent basis at a point chunk) and `FromParent` (a block's rows, P·O_Γ).  `SymmetryAdapted_IBS` implements it, and gains the
  point-SET op and `Gradients` (raw batched evaluation, then O_Γ), so a block alone also stops looping pointwise.
- `DeltaFit_IBS::UseFolds` (the factory's fold step, the SALC twin of lane S's k roster): blocks whose fold face names a shared domain are
  listed together.  The first table ask of any member fills them all, the raw basis once per point chunk, threaded over chunks (each chunk
  writes its own rows, so identical at any thread count).  The tables are shared with the per-block caches, never held twice.
- `tBasisSet<double>::CreateVxcFitBasisSet` (Delta) hands the roster its blocks and a `FoldOf` closure, the abstract-to-abstract cross-cast
  living in the factory as the periodic path's `imageSourceOf` does.

**Measured after** (same probe, serial; the box was ~15% more loaded, the unchanged free runs slowed by the same amount):

| SF6 D2h | tables before | tables after | free run's tables |
|---|---|---|---|
| PBE (Φ + ∇Φ) | 25.7 s | 5.25 s | 23.0 s |
| LDA δ (Φ) | 18.4 s | 4.66 s | 23.4 s |

SF6 PBE blocked wall 88.6 → 73.8 s despite the load.  Energies unchanged at the printed 12 digits.

**Gates.**  `GeometryDerivatives.SALCBlocksFillTheirPhiTablesFromOneRawPass`, water C2v and SF6 D2h: (1) the face against the per-point
route at every quadrature point, Φ and the three ∇Φ tables, ≤ 1e-14 of the table's largest entry, and a parent of the wrong width throws; (2) the
factory's (folded) δ basis against a hand-built unfolded one on the same quadrature: every block's forward ρ(r_g), adjoint H, and gradient
forward / adjoint to roundoff.  Short sweep 2135/2135, RelChecked clean, 0 warnings.  anchordiff against the SALC-fold baseline: the O2 pilot
pair from the ball merge (dE 0, 35 -> 25 iterations) and `HamiltonianForces.ASymmetryBlockedRunsForceIsTheUnblockedRunsForce` at -1e-10 Ha,
214 -> 215 iterations: the fold's re-ordered sum, roundoff (its blocked = free force identity still holds).

**Side finding** (not this row; controller: added to the OpenWork reference-reuse row): the molecular production run rebuilds δ bases, and so
Φ tables, on meshes its pilot already built (H2O LDA: 89404, 107466 and 128276 points, each twice).


## D-IRREPFOLD-1E (measured 2026-12-06, lane B; OPEN, parked: the row stays in OOD-SOLID-Cleanup)

The argument behind the open row; the design note `laneB-irrepfold-1e-DESIGN.md` (controller notes folder) is the same content.

**The 2026-12-05 figure timed setup.**  The row was filed from SF6 D2h term forces of 60.4 s blocked vs 49.8 s free, but that harness timed the
whole `TermForcesAt`: `BuildGraph` (basis, fit bases, Φ tables), the density refresh, AND the terms.  Re-measured on lane-b-1e (the SALC and
forward folds in), serial, SF6 LDA δ DZVP, each phase timed.  The box was ~1.45× more loaded than on 12-05 (Hartree 17.3 → 25 s), so read the
ratios.

| phase (s) | free (2 reps) | blocked (2 reps) |
|---|---|---|
| BuildGraph | 16.2 / 16.1 | 18.0 / 17.4 |
| RefreshForDensity | 15.0 / 14.5 | 13.9 / 13.3 |
| all term forces | 42.0 / 41.2 | 46.3 / 43.8 |
| of which kinetic | 0.21 / 0.18 | 1.37 / 1.24 |
| of which nuclear | 0.60 / 0.50 | 3.56 / 3.27 |
| of which δ Hartree | 26.0 / 25.1 | 26.4 / 24.3 |
| of which XC | 15.3 / 15.4 | 14.9 / 14.9 |
| Pulay Σ Tr(W ∂S) | 0.18 / 0.18 | 1.33 / 1.29 |

The 1E legs (kinetic + nuclear + Pulay W) are 0.93 s free and 6.0 s blocked, 6.5×: about 3.5 s on an unloaded box, about 7% of a blocked SF6
force evaluation, and 0 on an unblocked run.  Hartree and XC match free within noise.  BuildGraph's +1.5 s blocked is a separate cost (OpenWork §4).

**Cause.**  Every static term's force is `D->DM_Pullback(term)` → `tComposite_CD::DM_Pullback` → the term's `PullbackBlocks(joined)`, whose
default (`tStatic_PC<T>::PullbackBlocks`, qchem.ChargeDensity) sums block by block; `SymmetryAdapted_IBS::Make*Pullback` answers each block
with `itsRaw->Make*Pullback(O_Γ D_Γ O_Γᵀ)`.  The pullback is linear in D, so Σ_Γ P_raw(O_Γ D_Γ O_Γᵀ) = P_raw(Σ_Γ O_Γ D_Γ O_Γᵀ): one raw pass per
spin is exact (a re-ordered sum).

**Options.**
- (A) A factory-handed plan, no hub touched: an `IrrepFoldDensity` face in qchem.BasisSet.IrrepFold (`Parent()`, `AddToParent(Dp, D)` = O D Oᵀ,
  SymmetryAdapted_IBS only) and a `FoldedStaticPullback` mixin overriding `PullbackBlocks` (group the planned blocks by fold domain and spin,
  sum into the parent's D, call the term's own `Pullback` once).  Kinetic, Ven, PP_Local, PP_NonLocal and the Pulay client take the plan in
  their constructors, from `MolecularTermContext`: about 10 sites.  Controller (2026-12-06): not worth ~7%.
- (B) The fold in the density layer: `BlockDensity` carries its block's fold face (set by the leaf irrep CD, as `FiniteIrrepCD::WholeSystemFock()`
  does for HF), and the default `PullbackBlocks` folds, so every static term gets it.  A tier-1 hub change; the controller took it to the user
  as a ruling question, the user's own design question pointing there ("why not ask the ChargeDensity to do that for you?").
- (C) Park: the controller's choice on 2026-12-06 pending (B)'s ruling.

**Gate when built.**  A blocked molecule's per-term forces folded vs block by block to roundoff (water C2v: kinetic, nuclear, W; a PP molecule:
PP_Local, PP_NonLocal; unpolarized and polarized), then the short sweep, anchordiff and RelChecked.

## V-FOLD-NEUTRAL ✅ (closed 2026-12-06, tracker harvest by lane B)

The row was stale.  It still read "the molecular fold is BUILT but NOT ENGAGED", but every part of its ask has landed:
- the neutral face, home and name, with V-MESH-FACTORY (2026-11-23, `qcMesh::SymmetrySource`; `XCMeshSource` / `MakeXCMesh` / `MakeXCQuadrature`
  deleted);
- the molecular realization, step 2 (251a2c988: `MolecularPointGroupSource`, the oriented mesh on every run);
- the engagement, lane H's per-orbit consumer (9a7da63a1, e65f2514d, 765aa19f2, 52ccafb07 "engage the molecular mesh fold on imposed δ-fit DFT
  runs", closed in b97b4c5f4; its OpenWork row and timings are in `OpenWork_History5.md`).

Seen in the tree on 2026-12-05 (D-IRREPFOLD-FORWARD measurements): an imposed H₂O C2v LDA δ run samples 24308 points against the free run's
89404, and an imposed SF₆ D2h run's XC costs 1.73 s/iteration against 14.7 s free.  Remainder: OpenWork §3C "Three molecular mesh-orientation
limits of V-FOLD-NEUTRAL".

The row's text, verbatim:

| [G3] **V-FOLD-NEUTRAL** (user 2026-11-06: the fold should be structure neutral) | `qcMesh::FoldedMesh` is neutral (index bookkeeping, no geometry), but its only source is crystal-side: `XCMeshSource` is declared in `Structure/Lattice_3D/Imposition.C` and `CrystalImposition` is its one realization, so a molecule with a point group builds an unfolded mesh (`MakeXCQuadrature`, `BasisSet/Imp/BasisSet.C`, falls back to no fold when there is no source; `CrystalImposition` is confirmed as the only realization).  Symmetry on the XC mesh, and on any Hartree route over it, is therefore a solid-only feature by accident of where the interface lives | `XCMeshSource` moves out of `Lattice_3D`, and a point-group imposition realizes it, so molecule and solid get the same fold through the same face.  The name goes too (user 2026-11-06: it is not an XC mesh, it is the mesh for any non-linear integral): `XCMeshSource` / `MakeXCMesh` take V-NONLINEAR-MESH's name when they move, so the neutral home and the neutral name land together.  Sequence with V-SYM-ONE-SYMOP (two SymOp types; `SymmetryImposition` names `Lattice_3D` types).  Motivated by the (ij\|δ) Hartree cost row in `doc/OpenWork.md`.  2026-11-22 (user: *"Regarding CrystalImposition, we should also folding/imposing for molecules"*): V-MESH-FACTORY step 3c's `QuadratureMaker` (`qchem.Mesh.Maker`, injected into the Hamiltonian factories, `CrystalImposition` its solid realization, a plain wrapper for molecules) is the neutral face this row asks for; the molecular point-group imposition then realizes it with no library change.  Payoff: the molecular δ Coulomb default is mesh-bound (SF₆ 76 s, TeF₆ 102 s vs A fits 9-46 s, lane S 2026-11-22), and both are Oh (48 ops).  **2026-11-23 (lane H): the neutral face, home and name LANDED with V-MESH-FACTORY** (`qcMesh::SymmetrySource`; `XCMeshSource` / `MakeXCMesh` / `MakeXCQuadrature` deleted in step 4b), so what is left is the molecular REALIZATION.  Design note to the controller and the user: side-session-notes `lane-h-V-FOLD-NEUTRAL-design.md`.  It proposes the H-invariant mesh (the abelian SALC subgroup: the one shared Lebedev set rotated into H's frame, Lebedev being Oh-invariant), the Euclidean fold, and a per-point molecular source; `MeshFoldNotBuilt` retires.  RULED (user 2026-11-23, "I agree wit your recommendations for D{1,2,3}"): D1 H now, D2 free runs get the oriented mesh too, D3 C1 stays in the lab frame.  **Step 1 (the molecular hooks + UTs, 0 movers) LANDED (lane-h-fold-neutral e89394f98).  Step 2 `9fb57e3e7` + `716754718` (MolecularPointGroupSource, the per-point MeshSymmetry policy, `MeshFoldNotBuilt` retired, the maker polishes the detected ops against the atoms, gate `M_Calculation.WaterLDA_eqRotated` at 1e-8, measured ~1e-11) awaits its anchor batch.**  Every symmetric molecular DFT/PP run gets the ORIENTED mesh; the molecular fold is BUILT but NOT ENGAGED, on imposed runs too.  A folded mesh has no geometry gradient (no forces, so no geometry optimization) and cannot rotate a GGA's density gradient, and an imposed SALC run's ρ is already H-invariant to roundoff.  So engaging it waits for the per-orbit consumer that would pay for it.  A stated rotated angular rule (`angRot`) keeps the lab frame, with a row.  The fold itself buys exactness, not speed.  Follow-ups are OpenWork §3 rows: the per-orbit consumer, full-G invariance, and three orientation limits · `src/Structure/Lattice_3D/Imposition.C`, `src/Symmetry/Imposition.C`, `src/Mesh/FoldedMesh.C` |

## V-AUTO-XC-SELECTOR-IN-LIBRARY ✅ (2026-12-06, lane B, 1c6693c0f)

The row, verbatim:

| [G3] **V-AUTO-XC-SELECTOR-IN-LIBRARY** (lane B 2026-11-25) | `qcMesh::ResolveXCMesh`'s Auto point-count selector is a POLICY inside a library (CLAUDE.md, Framework vs efficiency), and point count predicts neither wall nor RAM | Move it to the policy layer with selector A (user 2026-11-25, *"uniform first for LDA energy runs"*) · lane B, `laneB-DESIGN-selector-A.md` §2 |

**What moved.**  `qcMesh::ResolveXCMesh` (three overloads) and `kUniformMargin` left the library module `qchem.Mesh.XCPolicy` for the policy
module `qchem.XCRoutePolicy` (src/Calculation), as `qchem::policy::ResolveXCMesh(asked, sharpness, allowBecke=true)`, beside selector A's
`JudgeUniformXC`.  Its two production callers were already in the policy layer: `SolidSetup`'s resolve (now `policy::ResolveXCMesh`) and the
deck's resolve-time check (now `qcMesh::RequireNoRecipeUnderAuto`, the Auto-recipe rule, exported from the library because it is a fact about
a recipe).  The library keeps what the choice is made FROM: the Becke recipe and ladder, the uniform sizing, both point counts, the radial
statistic and its floor.

**Its console lines became policy rows** (CLAUDE.md: every policy reports itself): `SolidXCMeshVetoed` (choose: the CP2K veto's sized uniform
mesh), `SolidXCMeshUniformCoarse`, `SolidXCMeshUniformDearer`, `SolidXCMeshBeckeDenser` (warn and run on a stated mesh), `SolidXCMeshRadial`
(warn: a Becke mesh below the radial floor).  The Auto verdict's own lines ("[XC grid choice] Auto: ...") are gone: the setup's
`SolidXCRoute` row already reports that verdict with both point counts.  No golden trace carried them.

**Behaviour.**  Unchanged: the veto still sizes its mesh before the Auto-recipe rule, and an unknown sharpness still takes the Becke recipe
under Auto and the stated mesh otherwise.  The selector's unit tests moved with it (`src/Calculation/tests/XCRoutePolicy.C`,
`XCMeshSelector.*`, plus a test of the veto); the library keeps a test of `RequireNoRecipeUnderAuto`.

**Gates.**  allTests built twice (the second says no work to do), 0 qchem warnings; short sweep 2138/2138; RelChecked `allTests` clean, 0 warnings.  anchordiff against `lane-b-fwd_short.log`: one mover, `ValenceBasisGen.Fluorine_q7_StandaloneGDMWaitsUnderTheRelaxCapAndReachesTheLadder` at −3.9e-9 Ha with equal iterations (40).  It is an atom on the standalone-GDM path, which lane A's 0ea29990f (merged in 4afde884d) changed; the selector runs only from `SolidSetup`, so the move is not this change's.  No mesh moved: every solid anchor stayed within 1e-10.
## D-GATHERMEMO ✅ (lane G 2026-12-05, lane-g-gathermemo; part of D-COLLOCMEMO-DENSITY-STATE)

`GPW_Evaluator::GatherMemo` was an exact (V_L, screen) → h replay of the GPW integrate-back (2026-08-28, when 53% of the gathers
repeated a field).  The 2026-12-05 census found it close to dead weight:
- MnO k222 pol (k-folded): 0 hits in 312.  It held field-sized state (part of the 59 MB "gather memos" in D-CACHE-BYTES-MATRIXFREE's
  MnO measurement) for nothing.
- Si Γ: 20 of its 22 hits were `tSCFIterator::TaylorEnergy` (the first-order energy E_T) calling `At(itsBS, D_in)`.  That reran
  every term's BuildBlocks at the density this step's Fock had JUST built them for (BuildBlocks always rebuilds), a second
  integrate-back per step that the memo hid.
- MnO Γ pol: 9 hits.  6 are after the two grid audits and 3 at the reconvergence restart's first refresh, each a re-refresh at a
  density already refreshed.

Fix: TaylorEnergy READS the Hamiltonian at D_in with no refresh, through a new hub face `tHamiltonian::Read(wholeBasis, cd)`
(user ruling 2026-12-05: "I agree: Add a read-only view to tHamiltonian"), so the step's Fock blocks, stamped with D_in, are
read, not rebuilt; a stamp mismatch throws.  (A first try, `At(nullptr, D_in)`, broke 84 HF tests: the view then carried a null
composite basis, which the HF term's read refuses by contract.)  The memo, its two closure captures and the `gatherMemoBytes` filing were deleted.
The MnO Γ re-refreshes now cost their gathers in the open (measured in the READY); their callers are a follow-up, not hidden.

## One magnetic ordering ✅ (closed 2026-12-06, tracker harvest by lane B)

The row was STALE: its fix landed on 2026-11-12 as 8a46a068b ("The seed reads a stated siteSpins: one source for the magnetic ordering").
`SolidSetup::Resolve` passes the stated `spins` (deck `solid.siteSpins`) into the seed key (`ResolveRunSeed`, qchem.SetupDecisions), and
`Seed.C` takes `key.siteSpins` over the structure's flip bits, so the structure's atom spins are only the default when no ordering is stated.
A stated ordering whose flips differ from the structure's files policy row `SeedSpins` (verdict choose).  The row's gate (an inline cell
without atom spins seeds the stated AFM ordering) is three tests, all green in lane B's 2026-12-06 short sweep (lane-b-selector_short.log):
`SeedSpins.AStatedOrderingOnASpinlessCellSeedsWhatTheStructuresFlipsSeed` (channel by channel to 1e-12),
`GPW_MnO.Γ_Shub_Pol_SeedReadsTheStatedOrdering` (through the imposed engine; the unstated control is erased) and
`SolidSetup.AStatedMagneticOrderingIsTheSeedsAndOverridesTheStructuresSpins`.

The row, verbatim:

· **One magnetic ordering has TWO sources of truth: the IonicSAD seed reads the STRUCTURE's atom `spin`, the imposition and stated ordering read `solid.siteSpins`** (lane G 2026-11-12, the user's actual "m_site 0.00000 at iteration 1"; owner lane B, with the Kerker row above).  A deck stating siteSpins [1,-1,0,0] on an inline cell WITHOUT atom spins seeds NON-magnetic, silently.  NiO AFM-II VA, autoTrim 1e-6, imposed, 1 iteration: inline without atom spin, no seed moment, iteration-1 m_site +0.000000; by name (NiO_AFM2) or inline WITH atom spin, seed mu ±3.372, m_site +2.480.  (The user's NiO_AFM2_JR2 lives in 'mine', so the GUI sent it inline; the GUI now carries the atom spins, qchem-GUI c7eb045, but a hand deck still hits it.)  FIX (one source): a stated `siteSpins` IS the run's ordering and the seed reads it; the structure's spins are only the default when siteSpins is absent; a stated siteSpins that differs from the structure's spins is printed as an override.  Gate: the inline-no-spin deck seeds ±3.372.  (NOT the Kerker row's cause: all three Kerker A/B decks name the shipped NiO_AFM2, so every arm carried atom spins; kerkerG0 is the only variable, checked 2026-11-12.)

## V-MIXER-GBALL ✅ (2026-12-06, lane B, ab4fb85f1)

**Who owns the mixer's ρ̃(G): the DENSITY fit.**  Design note `side-session-notes/.../laneB-V-MIXER-GBALL-DESIGN.md`, option (A),
controller-approved (no hub change, so the controller's call).
- On both lineages the density fit (`Orbital_DFT_IBS::CreateCDFitBasisSet`, the Hartree term's ball) is the SAME `PlaneWaveFit_IBS`
  the mixer used to borrow from the whole-set Vxc-fit factory.  On GPW both are `DensityGrid()`; on PW orbitals both are 4·Ecut, since
  the mixer passed fitCutoffFactor 1.  They differ only in the report role.
- Kerker's 4π/G² is that fit's Poisson kernel, and ρ̃ is its own coefficients, so the density fit is the owner R1.5 proposed.
- No mixer ever fitted anything with the borrowed basis.  Each one consumed a ρ̃ projector, the raw-raster projector, the raster's
  `G_SpectralFilter` and the reciprocal lattice.

**What moved.**
- `ComposePeriodic` (`ChargeDensity/Imp/DensityMixer.C`) builds the density fit once under its `densityMixer` report scope.  It
  gathers the fit's faces into a `DensityGSpace` record {rho, raster, filter, recip} (`Internal/FieldMixer.C`, non-hub) and hands it
  to every leaf and to `PolarizedDensityMixer`.
- `KerkerPreconditioner` and `PolarizedDensityMixer` hold the record.  Each had held the Vxc fit and built its OWN ρ̃ projector (three
  per polarized run, now one), and the preconditioner cross-cast its fit to `G_SpectralFilter` on every `RasterEvaluator()` call.
- The CD-to-SF association has one home, `BasisSet::ProjectionFaceOf(densityFit)` (qchem.BasisSet.GSpaceDensityProjector).  It is
  shared with the Hartree fitter's factory `MakeGSpaceDensityFitter`, which made the same cross-cast inline.
- The report under `densityMixer` reads `densityFit` instead of `vxcFitGrid`: the row's symptom.  The controller told lane G
  (the GUI reads the key).
- Test: `KerkerMix.TheMixersGSpaceIsTheDensityFits`.  The presented channels at iteration 0 are the seed's channels projected on the
  density fit, and on PW orbitals the density fit and the old Vxc-fit borrow give the same ρ̃ bit for bit.
- The `MnBox` fixture reads ρ̃ through the density fit's face.

**Gates.**  allTests built twice (second build "no work to do"), 0 warnings in Release and RelChecked (`ninja -C build/RelChecked -k 0 allTests`).  Short sweep 2140/2140; `scripts/anchordiff` against the pre-change lane-B short log: 0 of 2114 moved at 1e-10 (the only new test is `KerkerMix.TheMixersGSpaceIsTheDensityFits`).  Panel+periodic (`ctest -L "panel|periodic"`, it touches the mixers): 26/29 passed.  The 3 reds, `GPW_Si.k333_RelaxesToCP2KsCell_Long`, `GPW_NaF.k222_RelaxesToCP2KsCell_Long` and `GPW_MnO.k222_Becke_Shub_Pol_Smear_CP2K_Long`, are all REFUSED ON RESOURCES by the grid audit's RAM check (it needs 5-10 GB and had 3-4 GB of room under the sweep's 6.4 GB memsafe cap at -j4).  Each test's SCF converged and printed its energies first.  The same kind of refusal is in earlier lane-B panel logs, so it is the box's RAM, not this change.  Log: `~/Code/qchem6-runs/anchors/lane-b-gball_panel.log`.

**Left.**  `AnalyticFourier::FourierComponents` and `RasterValuedField::RasterValues` still take a `const cFIT_SF_ABS&` that every
implementer ignores: CleanCode D-DEAD-FIELD-BASIS-ARG.  Considered and not done: (B) inject Hartree's very instance into both the
Hamiltonian and the SCF iterator (one `PlaneWaveFit_IBS` instead of two; RAM/setup only); (C) a G-space face on the density (a hub
change, and a DM-backed density owns no G set).

The row, verbatim:

| [G1][G6] **V-MIXER-GBALL** (found 2026-10-05; C1 → **C2**, controller ruling 2026-10-30: chosen with C2's density ball; the seam is `KerkerPreconditioner`'s G-space argument, B3 R1.4) | The Kerker/Pulay DENSITY MIXER gets its ρ̃(G) raster by calling the whole-set **Vxc-fit factory** (`ComposePeriodic`, `src/ChargeDensity/Imp/DensityMixer.C`: `basis->CreateVxcFitBasisSet(...)`), which is why a Becke-XC run prints `grids ▸ vxcFitGrid kind Uniform`.  User: *"The Vxc fitting framework is not a public service for providing {G} balls.  Its only jobs are 1) fit Vxc(ρ(r)) with some basis 2) provide an H_ij matrix <i|FittedVxc|j> over an orbital basis.  There is no guarantee that a Vxc fit even has a {G} ball, and if it does it might not be the right ball for ρ̃(G)."*  ISP/SRP: a client borrowing a face for a capability the face does not promise | decide WHICH object owns the mixer's G-space: proposal = the DENSITY's own G-space representation (Kerker's metric is Hartree's 4π/G², which lives with the Coulomb/CD fit ball), asked through a face named for what the mixer consumes; then the mixer stops importing the Vxc fit |

## X-a ✅ (2026-12-06, lane B, 86a15a07c): the multipole leaves the FIT_SF family

**Why.**  Born from R1.0's naming question (user: "There must be something wrong here, that it like saying the integer is odd but
divisible by 2...").  `MultipoleFit_IBS` was a Becke–Dickson analysis/synthesis pair, a quasi-interpolant rather than a fit onto
span{f}.  Its `Overlap(f)` returned ⟨dual|f⟩ and its `OverlapDiagonal` was a divisor, not a self-overlap.  Its one client was the δ
Hartree fitter, and its XC half had already left the family on 2026-11-15 (lane S's `MultipoleFitSpace`).  User go: "1 yes good
analysis from lane B."  Assessment: the shared notes' `laneB-multipole-service-NOTE.md`.

**What moved.**
- `qcMesh::MultipoleCoulomb` is now a point operator on the δ fit: Kq = Synthesize∘Solve∘Moments, plus today's two-leg energy
  Tr(DV) − ½⟨ρ̃|ρ̃⟩ from the same moments and shell weights.
- The Hartree factory hands it to `CoulombDeltaFit_IBS` on the full δ, like the other point routes.
- `MultipoleFit_IBS.C` is deleted.
- `DeltaDensityFitter` drops its `itsCharge` ≠ `itsW` special case.
- No hub lines.
- R1.0's `OverlapDiagonal` doc ("the diagonal of the self-overlap") is now true for every implementer.

**What the measurement changed.**
- The approved design took the δ operator's K̄ = ½(K+Kᵀ) as the potential, on the prediction that this would make the Fock dE/dD.
- Measured, that prediction was false: K̄q is the gradient of ½qᵀKq, not of the two-leg energy qᵀKq − ½S(q).
- So X-a-1 keeps Kq.  The numbers are today's to summation order.
- Controller ruling: "X-a-1 is approved as you describe it, and X-a-2 should be filed as its own OpenWork row."

**Gates.**
- **Unit** (user: "the required, more efficient, more specific *unit* test"):
  `HamiltonianForces.EachTermsHAgainstItsEnergysDGradient_DeltaAndMultipole`.  Water LDA dzvp, worst of 3 random dD, scaled by ‖H‖‖dD‖.
  - δ Hartree 1.6e-12, δ XC 5.7e-12 (the controls).
  - Multipole Hartree: Kq 6.9e-8 against K̄q 1.4e-7, gated Kq < K̄q and Kq < 1e-7.
  - Multipole XC: 4.7e-7, gated < 6e-7.
  - On the both-multipole setup, the whole H's departure equals the Hartree's plus the XC's along each direction (no term missed).
- **Integration** ("the optional 'let's be sure'"): known red `M_DFT.WaterLDA_Multipole_GDM_ReachesTightFD` (QCHEM_NIGHTLY).
  - Standalone GDM on both multipole terms settles E to 1e-14 by iteration 13, then floors [F,D] at 2e-6..1.3e-5.
  - Asserted: cap 30, [F,D] 9.75e-6 inside [1e-7, 1e-4], E inside the oracle band.
  - Attribution: each term alone floors at the final (100, 29) mesh (Hartree 5e-6..2e-5, Vxc 4e-6..1.8e-5) but converges on the
    pilot's (80, 29) mesh.  Together they floor there.  The no-term-missed check shows this is GDM's dynamics on two departures, not
    a term gate 1 missed.
- **Numbers.**
  - `M_DFT.WaterLDA_MultipoleCoulomb` −75.8773072276 (anchor −75.8773072275).
  - Short sweep 2141/2141.  `scripts/anchordiff` against the pre-change lane-B short log: 1 mover of 2116 at 1e-10,
    `A_DFT_heavy.MultipoleHartreeLandsAboveNIST/SL_Xe` −1.000e-10 Ha, iterations unchanged.  That is 1.4e-14 relative, the channels
    scaled in a new order: roundoff.
  - `_eqLCut_Long` passes.  allTests ×2 and RelChecked, 0 warnings.

**Rows it filed (OpenWork §3B).**
- "The multipole Hartree's Fock is not dE/dD (X-a-2)": the exact ∂E/∂q, and the force it makes buildable.
- "The multipole Vxc's H is not dE/dD, and nothing warns or refuses GDM on it": `XCRhoPolicy` covers the A1 cell only.


## R1.0 ✅ (2026-12-06, lane B, 01d043b1e + snapshot 0829569eb): the metric axis

**The row, verbatim (OOD-SOLID-Cleanup.md, before closing).**

| [G1] **R1.0 (metric axis)** | `OverlapDiagonal()` sits on the metric-NEUTRAL face so `Fit_IBS` invents an answer in the wrong normalisation.  ⚠ Must NOT become `dynamic_cast<FIT_SF_NonOrtho*>`; the `isOrtho()` sites now branch as well as assert: `Fitting::Factory`, `MolecularVxcTerm`, `DensitySampler.C:48`, `DeltaDensityFitter` | Move `OverlapDiagonal()` to new `FIT_SF_Ortho<T>` (δ and PW derive; `MultipoleFit_IBS` LEFT the family 2026-12-06 as a Coulomb operator on the δ fit, X-a, H3 §"X-a", so `OverlapDiagonal` = "the diagonal of the self-overlap" is true for every implementer; name ruled 2026-08-23, go 2026-12-06), `Fit_IBS` loses it, `OrthogonalFit(const FIT_SF_Ortho<T>&)`; mirror `FIT_CD_ABS::isOrtho()` same increment.  Interim (lane B 2026-11-11): `Fit_IBS::OverlapDiagonal` now THROWS; with the norm analytic, its old value would have become the all-ones "corrected" answer this row forbids · H2 R1.0 "NEXT INCREMENT, SPECCED" |

**Ruling.**  User 2026-08-23 (H2 R1.0 "NEXT INCREMENT, SPECCED").  Go 2026-12-06, after X-a took the multipole dual pair out of the family, so `OverlapDiagonal`'s doc ("the diagonal of the self-overlap") is true for every implementer.  Design note: the shared notes' `laneB-R1.0-metric-axis-DESIGN.md`; the snapshot diff is exactly its §2.

**What moved.**
- `FIT_SF_ABS<T>` loses `isOrtho()` and `OverlapDiagonal()` and gains `AcceptMetric(FitMetricVisitor<T>&)`.
  - The two metric faces define it `final`: `FIT_SF_Ortho<T>` calls `Diagonal`, `FIT_SF_NonOrtho` calls `Solve`.  No leaf does.
  - `FitMetricVisitor<double>` has both cases.  `<dcmplx>` has `Diagonal` only, since no complex solve face exists.
- `FIT_CD_ABS` loses `isOrtho()` and is memberless.
- `RequireDiagonalMetric(b, who)` is the one named admission: an aliasing shared_ptr, or a `logic_error` naming the consumer and the basis.
- The two CHOOSING sites dispatch by visitor, with no type test: `Fitting::Factory` and the molecular Vxc term factory.
- The REQUIRING sites take the Ortho face by type: `DeltaScalarFitter`, `OrthoNormalScalarFitter`, `OrthogonalFit`, `GSpaceDensityProjector`, `DeltaDensityFitter`, `DeltaProjectionDensityFitter` and `CoulombDeltaFit_IBS`.  Their factories admit.
- The sampler factories admit in place of their `isOrtho` throws.  Their signatures are kept: they are admission points, and keeping them spared about 25 call sites.
- The three `assert(isOrtho)` are gone.  `Fit_IBS`'s throwing `OverlapDiagonal` is deleted, not corrected.
- The Dunlap and G-space CD factories ask for the face they need, by name.

**Gates.**  Pure refactor.
- allTests ×2 (no work to do), 0 warnings.  RelChecked: 0 warnings.  HubInterfaceAudit is green after `--update`.
- Short sweep 2141/2141.  `scripts/anchordiff` against the X-a short log: 0 moved of 2116 at 1e-10.
- No panel: no SCF, mixer, grid or routing rule changed.
- Tests changed:
  - `M_Gaussian94Reader`: a Gaussian fit dispatches to `Solve`, and the admission refuses it by name;
  - `GPW_UT`: the PW diagonal through the admission;
  - `VxcProductSpace`: the A1 refusal is the admission's `logic_error`;
  - three `CoulombDeltaFit_IBS` test builds.
## D-COLLOCMEMO-DENSITY-STATE ✅ (lane G 2026-12-06, lane-g-optionA)

**Rulings.**  User 2026-12-05 (option A): DM densities cache their projections, keyed by (block Versions, projector ContentKey); the
evaluator-held memos, the depth knob's static and its getenv go.  Controller 2026-12-06 (option 2, Stage/Finish; option 3, one closure
vending both outputs, rejected): GPW ρ̃ and the raw XC raster are two linear finishes of ONE per-level collocation, and the density
caches that collocation once.

**What changed.**
- `tComposite_CD::ProjectionMemo` (a mutex, the blocks' Versions, entries keyed by `ProjectionKey`) holds every keyed projection of an
  immutable density.  `CollocMemo`, `FoldMemo`, the rung memos, `CollocMemo::Depth()`'s static and `GPW_COLLOC_MEMO` are deleted
  (`scripts/audit-getenv`, `doc/InputDeck.md` updated).
- `PairProjector<dcmplx>::Stage(blocks)` / `Finish(staged)` (not tier-1 hubs; Doxygen states the invariant
  `Project(p) == p.Finish(Project(*p.Stage(blocks)))`).  `Stage` takes the blocks: a plane-wave orbital block projects ρ̃ through
  columns and has no ladder, so only GPW blocks name a stage.
- `Projections` gains its third realization, `Levels` (`LevelFields`: the per-level rasters, rung B's masked collocation onto NX, and the
  `LevelFinish` that turns them into the ball or the raster); `Levels()` throws on a mismatch, like `Vector()` / `GMap()`.  No client
  above the producers branches on the realization.
- The stage is its own projector (`Internal_Levels::LevelCollocationProjector`), keyed by the GRID's content (`BasisSetID`), not the
  fit-basis instance: the ρ̃ fitter and the raster each hold their own `PlaneWaveFit_IBS` over one grid (Si Γ: instances 7 and 8), and
  an instance key gave each finish a private stage (Si 43 → 78 collocations, found by printing the keys).
- `GPW_Evaluator`: `MakeLevelCollocator` / `MakeFoldedLevelCollocator` build the stage (rung B's collocation is part of it, so it is
  cached once); `MakeLevelFinish` holds the ball (FFT + G-combine) and raster (spectral transfer) finishes.  The four old collocators
  are gone.

**Measured** (rundeck, `QCHEM_OPENMP_THREADS=4`; E and iteration counts bit-identical to the memo baseline in every run).  The
`collocate density` timer counts the rung collocations too (`XC rung pairs onto L0 (B)`, about 0.1 ms each), so both columns are split:

| run | memo (before) | option A alone | Stage/Finish |
|---|---|---|---|
| Si diamond Γ, 10 it | 43 = 22 ρ + 21 rung | 63 | 47 = 24 ρ + 23 rung |
| MnO AFM-II Γ pol, 5 it | 127 = 85 ρ + 42 rung | 249 | 156 = 91 ρ + 65 rung |

MnO peak RSS 592 → 581 MB.  The rung count rises because every stage now carries it (before, only the raster asked for it); each costs
~0.1 ms.  The residual density collocations (Si +2, MnO +6) are densities the depth-4 memo matched by D VALUE across distinct density
objects; a key on the density's own Version cannot see them, by design.

**Gates.**  `UTHamiltonian` `DensityProjectionMemo.*`: a cached answer is bit-identical to a fresh one; a threaded k-block ask; ρ̃ and
the raster over TWO fit-basis instances of one grid share ONE stage projection (counted through a decorator), each finish equal to the
direct closures (bit for bit for one block, 1e-13 across two blocks, where the stage sums levels before the linear finish); a record read
as another realization throws.  Sweep, anchordiff and RelChecked in the READY.

**A gate the old memo was holding up.**  `ResponseKernel.GPW_Si_k311_FockIsBitIdenticalAcrossThreads_{Raster_Pol,Becke_Pol,Becke_UnPol}`
failed at rounding level (≤1.3e-15 relative) in the first sweep.  Not a race: the gate varied the outer block-loop width AND, through its
thread scope, the inner thread count of the first block, which makes the density's projections, and the threaded GPW scatter is
deterministic at a fixed thread count but not thread-count invariant (one accumulator per thread, `PG_Cart_MnD/Evaluator.C`).  The
evaluator's D-value `CollocMemo` carried the threaded pass's ρ into the serial pass, so the gate never saw the second variable.  Now
the first block runs at the same inner count in both passes and only the outer loop varies; the gate still compares with `==` and
passes at the default and at `QCHEM_OPENMP_THREADS=4`.  (Stage bypassed by a probe: same failure, so option A's memo deletion, not
the stage, exposed it.)

**The census: who rebuilt a density with an unchanged D ✅** (lane G 2026-12-06, lane-g-census; controller: "census which callers
rebuild, and make them reuse the density object").  Method: a temporary print at every `tComposite_CD::Project` miss of the collocation's
fingerprint, plus a gdb backtrace at each miss (rundeck, Si diamond Γ and MnO AFM-II Γ pol on main 235651fdc).  The SCF loop rebuilds
nothing: each iteration collocates its Fock density once and its D_out once.  EVERY repeated fingerprint (Si 2, MnO 7 counting the spin
channels' stages) came from one site, the run side of `SolidCalculation::CompareAtFixedD`.  Each comparison restored the fixed D on the run's
basis as a NEW density (`RestoreDensity(FixedD(), …)`) and refreshed the run's Hamiltonian at it, so a pilot round's two references and
every climb rung collocated the same D again; the Vee fit and the XC samplers of the total and both spin channels each asked.  The old D-value memo had
matched those by value.  Fix: `FixedDPoint` (the fixed D and its density on the run's basis, restored ONCE): `CalibrateRasters` makes one
per round and hands it to both references and every climb, and releases it before the round's re-convergence rebuilds the basis; each
postSCF audit (`GridAudit`, `XCMeshAudit`, `ToleranceAudit`, `EggBox`) makes its own.  The run side of a comparison is then one density
object, and a second refresh at it reads what the density keeps.  Not a D-value key (the 2026-12-05 ruling).  Measured, E, iterations and
every grid-audit table bit-identical:

| run | ρ collocations: old memo / Version key / FixedDPoint | rung collocations |
|---|---|---|
| Si diamond Γ, 10 it | 22 / 24 / 22 | 23 → 22 |
| MnO AFM-II Γ pol, 15 + 5 it | 85 / 91 / 85 | 65 → 62 |

MnO's gathers stay at 93: the audits' term matrices are real work per comparison (the separate `At` → `Read` follow-up above).

The row, verbatim:

| [G9] **D-COLLOCMEMO-DENSITY-STATE** (lane G 2026-12-04; controller: split from D-CACHE-BYTES-MATRIXFREE so it is not lost) | **CollocMemo holds density state inside a framework-cached PairProjection.**  `GPW_Evaluator::MakeCollocator` captures the evaluator's shared `CollocMemo` (`src/BasisSet/Gaussian/Lattice/GPW_Evaluator.C:397`: the last D, its screen, the per-level rho rasters, and `past` entries up to `Depth()`) into closures that live in the framework-cached `PairProjection<dcmplx>` (the Coulomb and overlap 3-centre tables, filled once by `BasisCache`).  The user's rule (2026-11-07, CLAUDE.md "Lazy caching only for what never changes"): density-dependent state may NOT live in a lazily cached object, EVEN WHEN CORRECT -- it is a hidden write, depends on call order ("the density I saw last"), races under threads, and grows special cases.  This memo is correct (it replays only on an exact D match), which is why it survived; the rule still applies  **PROGRESS (lane G 2026-12-04, lane-g-memodepth):** the depth knob stays an environment RESOURCE (user ruling: "(a) Keep, report it"; the 2026-10-03/04 env ruling): a justification at `CollocMemo::Depth()`'s static, and each GPW block files `cache.memoDepth` as it is built; the memos' bytes are counted (D-CACHE-BYTES-MATRIXFREE).  Found: `CollocMemo::Dscr`, the union D-screen, is DEAD since 2026-09-04 (the gather passes `screenD=nullptr`; the integrator still captures the memo and never uses it), so no memo state changes a number any more.  Design note for the rest: side-session-notes `laneG-gpw-memos-design-note.md` (A: the replay on the immutable density, a hub ruling; B: one collocation at RefreshForDensity; C: justify), with a census per caller first  **(i) DONE (lane G 2026-12-04, lane-g-dscr):** Dscr, its widening, the stale screen comments and the integrator's unused memo capture deleted; 0 movers.  **(ii) CENSUS DONE (lane G 2026-12-05; tables in the design note):** stage-by-stage hit/miss counts on Si Γ, MnO AFM-II Γ pol and MnO k222 pol.  Every hit is the CURRENT iteration's density re-asked by a second consumer: the residual collocates D_out (the misses), then the Kerker/Pulay mixer (MnO Γ 80 hits / 0 misses; k222 72/0) and the energy (MnO Γ 46/14; k222 48/12) ask again.  The refresh holds none of the ρ hits (the Kerker-mixed ρ reaches it as fit coefficients), so B covers nothing measured.  The memos save ~290 s of a ~420 s MnO Γ run.  **(iii) VERDICT:** A (ρ̃ cached on the immutable density, a ChargeDensity hub change) is with the user via the controller; until then C, a census note at `CollocMemo`/`FoldMemo`.  **GatherMemo DELETED** (lane-g-gathermemo; history H3 §"D-GATHERMEMO"; E_T reads through the new `tHamiltonian::Read`, user ruling 2026-12-05).  Measured (MnO AFM-II Γ pol, 2026-12-06): gathers 84 → 93, about +21 s at 2.4 s/call; peak RSS 656 → 592 MB; same E and iterations.  **FOLLOW-UP:** the 9 now-open gathers are re-refreshes at an already-refreshed density (6 after the two grid audits, 3 at the reconvergence restart's first refresh): those callers should `Read` the Hamiltonian rather than `At` it. | Move it to the density refresh (`RefreshForDensity`: the term that consumes the collocation builds rho once per density and the closures read it, checked by `DensityID`), or write the justification at the memo's declaration and bring it to the user (what the replay saves, measured; why the refresh cannot carry it).  Measure the replay's hit rate and saved time first (the `scf: rho memo replay` timing bucket counts hits).  Two more in the same pass: the memos are not CollocMemo alone -- `FoldMemo`, `GatherMemo` and the rung memos hold density/field state the same way (MnO k222: 88.6 MB between them, D-CACHE-BYTES-MATRIXFREE); and their depth comes from `CollocMemo::Depth()`, a function-local static reading `getenv("GPW_COLLOC_MEMO")` (default 4): a tuning knob through a static and an env side channel, both on CLAUDE.md's not-acceptable list · `src/BasisSet/Gaussian/Lattice/GPW_Evaluator.C`, `Imp/GPW_Evaluator.C` MakeCollocator |

## CLEAN-CONTAINER ✅ (lane G 2026-12-06, lane-g-container a741ae996 + c14753694)

The CleanCode row closed here, verbatim:

· **Configure and build in a clean container, given only the compiler path** (LOW priority, not scheduled; user 2026-11-23, verbatim: *"far in future we should probably test the config and build inside some docker images."*; lane G's clang-23 flag audit).  The goal (user, the same day): *"external users who try and build, just need to provide a compiler path ... and our cmake files handle the rest."*  On this box a fresh clang-23 tree now configures from `-DCMAKE_CXX_COMPILER=` alone (C/Fortran beside it, Release default, full BMIs, PIC with pybind, libomp RPATH + load check, Enzyme `build-llvm<major>`), but a container would expose what configure still takes from THIS box.  The assumptions found, the first things a stock image will hit: (1) cmake ≥ 3.31.6 (Ubuntu 24.04 ships 3.28); (2) Enzyme must be PREBUILT against the same LLVM and is searched under `~/Code/Enzyme-<pin>` (build recipe `doc/Records/EnzymeSpike.md`; nothing builds it for you); (3) the deps prefix defaults to `~/Code/deps` and its absence falls back to FetchContent by git, so the network is needed; (4) BLAS is apt's OpenBLAS (`/usr/lib/x86_64-linux-gnu/libopenblas.so`); (5) Fortran is enabled, so flang must exist beside clang++: true of the LLVM tarballs, but a distro clang names it `clang++-21` beside `clang-21` / `flang-new-21`, which the CC/FC derivation does not match (it falls back to the system cc); (6) clang 21 only: OpenMP comes from apt's libomp-dev (`/usr/lib/llvm-21` include path), since the /opt 21 tarball has no `omp.h`; (7) pybind needs the Python development headers (nanobind's `Development.Module`); (8) the clang-only refusal's example names `/opt/LLVM-21.1.6`.  NEXT: a Dockerfile on stock Ubuntu (plus maybe one other distro) that installs a compiler and runs the one-line configure + `allTests`; each failure is either derived in CMake or refused with a "-- To fix this, please …" message · record: this row, and the clang-23 READY (lane G, 2026-11-23).

**How it was run.**  `container/Dockerfile.stock` is ubuntu:26.04 with build-essential, git, ca-certificates, cmake (4.2) and ninja-build,
and NO compiler: the LLVM 23.1.4 release tree and the prebuilt Enzyme (cdd0d1c2, `build-llvm23`) are bind-mounted read-only.
`container/selftest.sh` clones the commit inside the container, configures, builds `allTests` with `-j4` under a 6 GB podman cap, and runs
`ctest -j4 -LE long`.  `--build-arg EXTRA_PKGS=` added one package at a time, so each run found the NEXT thing configure took from the box.

| run | box | what happened | fix |
|---|---|---|---|
| stock-1 | compiler only | Enzyme refused with its own message (not found); libxc/libcint/... FETCHED by git; simple-dftd3 OFF with a status line | expected: Enzyme is prebuilt (`doc/Records/EnzymeSpike.md`) and stated |
| stock-2 | + Enzyme mounted | raw `find_path` error for HDF5 (`REQUIRED`) | `src/Common/CMakeLists.txt`: refusal naming libhdf5-dev and the two `-D` overrides |
| stock-3 | + libhdf5-dev | raw FindBLAS error from inside Blaze_Import | root CMakeLists: OpenBLAS + LAPACK refusal (libopenblas-dev liblapack-dev, or `-DQCHEM_OPENBLAS_LIBRARY=`) |
| stock-4 | + OpenBLAS/LAPACK, no `-G` | Unix Makefiles: raw "modules not supported by this generator" at generate time | root CMakeLists: generator refusal ("configure a FRESH tree with -G Ninja") |
| stock-5 | `-G Ninja` | configure 715 s, 2386 build steps in 1441 s, short tier 2143: 4 FAILED, the source audits (HubInterfaceAudit, SettingsDocAudit, GetenvAudit, CrossProductAudit): `python3: command not found` | root CMakeLists: python3 refusal |
| stock-6 | + python3 (c14753694) | configure 460 s, build 1004 s, short tier **2143/2143 passed** in 1558 s; skipped only the 2 Hardening cases (as on the host) and the 5 Dispersion cases (D3 OFF, skipped with the reason) | none |

Each refusal was then probed NEGATIVELY on its own image (make generator, no BLAS, no HDF5, no python3): each prints its "-- To fix this,
please ..." message.  The four knownRed short cases (Na₂ spin seed, MnO GDM, Si one-spin α, FacadeStages restored stage) ran and passed
on their asserted known failures (56 s).

**Numbers.**  stock-5 against the host's same-code short log at 1e-10: 10 of 2118 moved, energies ≤ 2.7e-9 Ha (GPW_Si U_PseudoAtomic, the
HamiltonianForces U FD cases, the Xe atoms, WaterLDA_MultipoleCoulomb), one iteration count 71 → 68
(`HamiltonianForces.EachTermsHAgainstItsEnergysDGradient_DeltaAndMultipole`).  Likely the FetchContent-built libxc/libcint against the
host's deps prefix (unverified); roundoff, far under ε.

**The eight assumptions, as found.**  (1) cmake: 26.04 ships 4.2, fine (24.04's 3.28 remains too old, and says so).  (2) Enzyme: refused
by name when absent; stated with the two `-D` paths.  (3) deps prefix absent → FetchContent by git worked; the network is needed.
(4) BLAS/LAPACK: now refused.  (5) Fortran: the LLVM tarball carries flang beside clang++, fine; a distro `clang++-NN` NOT tested.
(6) OpenMP under clang 21: not exercised (clang 23 tarball carries libomp).  (7) pybind: not tested (OFF by default).  (8) not reached.
New, not in the list: HDF5 serial, the Ninja generator, python3 for the audits, `LANG=C.UTF-8` for the SCFTrace goldens (set in the image;
a POSIX locale fails those goldens; logged in `container/README.md`).

## V1.40 ✅ (lane G 2026-12-07, lane-g-container 589c1eefb)

The row, verbatim:

> | [G3] **V1.40** | `Hamiltonian::ManifoldSymmetry` is 3/4 group theory living in qcHamiltonian (irrep clustering, isotypic projectors, branching, labelling); `Rep(AoShells, ops)` is qcSymmetry's too | After +U settles: split into `Symmetry::IsotypicDecomposition` (qcSymmetry; may link `blazem::eigen` — ruled harmless) + thin Hubbard `SlotTable`; gates move `UTHamiltonian ManifoldSymmetry.*` → `UTSymmetry`; MnO slot table `{7,14,14}` + O_h characters are the finish line · H2 V1.40 |

**Done.**
- `qchem.Symmetry.IsotypicDecomposition` (qcSymmetry, `src/Symmetry/IsotypicDecomposition.C` + `Imp/`): the clustering
  (irreps from a generic symmetric matrix averaged over the group), the isotypic projectors (scale from Tr A²/Tr A),
  the BRANCHING of a subgroup's irreps against a parent's (dim = Tr P_k P′_p, a throw when not an integer), and the
  labelling (dominant weight, degenerate clusters rotated onto the projectors).  Moved verbatim; the names are
  generalised (slot → branch, grey → parent, `Labelling::slot` → `branch`).  qcSymmetry now calls `blazem::eigen`.
- `Symmetry::Molecule::BuildOnSiteRep(shells, ops)` beside `BuildOperationRep`: it is NOT a special case of it.
  `BuildOperationRep` finds a shell's image as the FIRST same-type shell at the image centre, which maps every one of
  several same-type shells on one site (MnO's seven d shells) onto the first.  The on-site rep is block-diagonal with
  no image search.  Its missing-norm check is now a throw (was an assert).
- Hubbard: `using SlotTable = Symmetry::IsotypicDecomposition; using Slot = SlotTable::Branch;` and a free
  `WriteSlots(os, table, U, Uirrep)`.  The row's "thin SlotTable" became an alias, not a class: every SlotTable
  member would have forwarded, and the slot order IS the branch order.
- No tier-1 hub declaration changed (HubbardChannels' `HubbardSlots` untouched).

**Gates.**  UTSymmetry `IsotypicDecomposition.*` (6): the four ManifoldSymmetry gates (the Oh labelling half split
from the Dudarev test) + `SevenDShellsOnAnAFM2MnSiteBranch_7_14_14_WithTheOhCharacters` (the finish line: 35
functions, D3d (12) < Oh (48), branches {7,14,14}, parent characters on C4, C3, i, C2 = 7 × textbook, each branch
projector idempotent with trace = dim) + `RefusesAGroupThatIsNotASubgroupOfItsParent` (D3d[111] vs D3d[11-1]).
UTHamiltonian keeps `SlotTable.AnOhSymmetricOccupationGetsATwoSlotUirrepEnergyAndPotentialByHand`.  RelChecked: both
exes green.

**Sweep.**  Short tier 2147/2147 (2144 − 4 moved + 7), skips the 2 Hardening; anchordiff vs lane-g-seed_short: 0 moved
of 2116.  The bit-for-bit check on the slot tables: every `[+U]` line of the sweep (682: the slot tables, graded and
ungraded, and the per-iteration "by slot" occupations, purity and E_U), timestamps stripped, is identical to the
previous sweep's.  Log: `~/Code/qchem6-runs/anchors/lane-g-v140_short.log`.

## V-SYM-ONE-SYMOP ✅ (lane G 2026-12-07, lane-g-container e79e8d5aa + 15a7eecc5)
The row as it stood:
| [G3] **V-SYM-ONE-SYMOP** (controller, 2026-11-03) | Two operation types for one idea: `Symmetry::Molecule::SymOp` (named point-group ops, `PointGroup.C:31`) and `Symmetry::SymOp` {W, τ, σ} (`SymOp.C:56`, space groups and Shubnikov); V-BS-SYMMETRY S3 needs an adapter between them to give the raw molecular AO block its Dense representation | one SymOp type for point and space groups (a point group is the τ=0, A=1 case `SymOp.C` already documents); the molecular builders keep their named constructors as factories of it |

**Done.**  `Symmetry::SymOp` {W, τ, σ} is the one operation type.  The molecular named constructors became factories
of it, `Symmetry::Molecule::Op::{E, Inversion, Cn, Sigma, Sn}`, returning {W|0} about the centroid the caller holds;
`IsSymmetryOf(op, pts, origin, tol)` and `FiniteGroup(pointOps, origin, tol, name)` take that origin and REFUSE τ≠0.
`Molecule::SymOp` is deleted: its Label / Kind / Order / Axis had no reader outside one unit test.  Callers moved:
`AbelianGroup::ops`, `SALC`, `MoleculeSetup`'s mesh ops (`.Matrix()` → `.W`), six unit-test files.
`qchem.Symmetry.Group` no longer imports the molecular point-group module.  The blast was 15 files, not the ~82 a
grep for "SymOp" suggests (most of those already used the structure-neutral type).  No hub declaration changed
(`HubInterfaceAudit` clean); pybind uses only `DetectPointGroup`, unchanged.

**Two commits, mechanical.**  Step 1 added the factories beside the old type, gated BIT FOR BIT against it
(`PointGroup.ThePointOpFactoriesBuildTheNamedOperationsBitForBit`, exact equality for every factory); step 2 moved
the callers and deleted the old type, and the gate became
`PointGroup.ThePointOpFactoriesBuildTranslationFreeOpsAndRefuseATranslatedOne`.  The operation ORDER is unchanged
(AbelianGroup still builds one op per character-table tag).

**Sweep.**  Short tier 2158/2158, skips the 2 Hardening; RelChecked `allTests` builds and UTSymmetry passes there.
anchordiff vs lane-g-readonly_short: 4 moved of 2129, all from the merged base 7a127a50c, none a molecule:
`HamiltonianForces.OneSitesMultipoleHartreeHIsItsEnergysDGradient` (lane B's multipole step 2 edited it),
`SolidState.ASizedStateResumesOnItsOwnDensityBall`, `GPW_Si.Γ_U_Ladder_LinearResponseUIsAFixedPoint_Panel`,
`Dispersion.ASolidRunAddsEdispToItsEnergyForceAndStressAndNothingElse` (lane A's exact-resume seed row and GDM floor
path).  The golden traces (`SCFTrace.GoldenTracesUnderThePOSIXLocale`, `SolidConsoleIsTheGoldenTrace`,
`AnElectronMovingBetweenIrrepsFlagsCfg`) pass byte for byte.  Log: `~/Code/qchem6-runs/anchors/lane-g-symop_short.log`.

## D10 (pairing remainder) ✅ (lane G 2026-12-07, lane-g-container 439c2a44c)
The row as it stood:
| **D10 (pairing remainder)** | The row BUILD is now a pure function (`src/WaveFunction/EigenRows.C`, 7 unit tests in `src/WaveFunction/tests/EigenRowsUT.C` -- the three past bugs: hole dropped, smeared 0.996 → "1/1", absent channel filled from the other).  OPEN: polarized rows are still PAIRED by `(n, sym)` but `n` indexes a DEGENERATE GROUP whose grouping differs between spin channels once ϵ↑≠ϵ↓.  Visible today in any polarized molecular run (e.g. `M_DFT` polarized water): spin-up level `7No Symmetry` prints beside `--` for spin-down while spin-down level `6No Symmetry` prints alone with `--` for up | **LOW PRIORITY (user 2026-10-02).**  Pair by energy/character instead.  User's concept: TWO tolerances -- `sym_tol` (levels this close are one DEGENERATE group; today's `mergeTol`, 1e-4) and `ex_tol = sym_tol * ex_tol_factor` (levels in the two spin channels this close are the SAME level, exchange-split), with `ex_tol_factor` the one exposed knob.  ⚠ `ex_tol` is LOOSER than `sym_tol`, not tighter (an exchange splitting is far larger than a symmetry splitting: up to several eV on MnO d-levels, so the factor must be ≳1e4, and a splitting larger than `ex_tol` still mis-pairs); fall back to matching by ORDER IN ENERGY within a symmetry label after merging degenerate groups, which has no tolerance to get wrong.  Add the failing case as a `PolarizedEigenRows` unit test first · `EigenRows.C` (the "KNOWN LIMIT" comment), H2 D10 |

**Done.**  Polarized rows pair a level with the level of the other channel that has the same symmetry label AND
degeneracy and the same rank in energy among those.  The row's own fallback (rank within a symmetry label after
merging degenerate groups) was not enough: the first variant tried (pair by degeneracy-weighted STATE COUNT within a
label) still mispaired the O₂ triplet golden, because the exchange splitting puts σ_g above π_u for spin up and below
it for spin down, and under "No Symmetry" one label holds both.  Degeneracy is the character the two channels share
even when the imposed group is smaller than the true one, so it separates them.  LIMIT (in the code comment): a
degeneracy only one channel has prints "--" opposite, and a crossing within one (label, degeneracy) class still
pairs by rank.  `PolarizedEigenRows(up, dn)` lost its `combined` argument.

**A second bug the golden exposed.**  The old rows read each channel's level through the (n,sym) map, which
`EnergyLevels::merge` never updates, so 2-fold π levels printed 1/1.  The rows now read the merged level (2/2).  The
map defect itself is a new CleanCode row.

**Golden.**  `SCFTrace` kMolecularGolden's level table, 4 rows → 3 (controller OK 2026-12-07; before/after in the
commit message).  The solid golden is the unpolarized table, byte-identical.  Gates:
`EigenRows.PolarizedRowsPairLevelsOfTheSameDegeneracyAcrossAnExchangeReordering` (the O₂ case),
`EigenRows.ADegenerateGroupTheOtherChannelSplitsPrintsAlone`.

## V-SCALARFUNCTION-GRADIENT ✅ (lane A 2026-12-09, lane-a-floorlinear 37c9b8b59)

The row, verbatim:

> | **V-SCALARFUNCTION-GRADIENT** (user 2026-12-09, asked "what's wrong with ScalarFunction<T>?" when the raster GGA put ∇ρ behind the separate `tDensityGradientSampler` face; "Yes, log it") | `ScalarFunction<T>` (`src/Math/ScalarFunction.C`) makes `Gradient(r)` PURE VIRTUAL, so every value-only field must override it, and several do so by THROWING: `PeriodicIrrepCD` (IrrepCD.C:669), `FourierMixCD` (FourierMixCD.C:102), `SampledField`, `VlocField`, `BetaYlmField`.  An interface that some implementers cannot honour is an ISP/LSP defect: a client calling `Gradient` on a ScalarFunction cannot know whether it will throw, so gradient consumers route around it (the GGA uses `tDensityGradientSampler` instead).  Proposed: split a VALUE face from a GRADIENT face; only fields that can differentiate implement the second, and a consumer that needs ∇ asks for that face (an abstract→abstract cast or a constructor demand), so a missing gradient is a setup refusal, not a run-time throw. | Touches the ChargeDensity HUB (tier-1, needs a design discussion with the user first) and ~78 overrides.  Next: a lane surveys the overrides (implements / throws / never called), lists the gradient consumers, and brings the hub diff to the user. |

**The ruling** (user 2026-12-09, on the survey `doc/Records/ScalarFunctionGradientSurvey.md`): (1) "H1: densities all differentiate";
(2) the name "DifferentiableFunction<T>"; (3) "Change the hub signature (ii)"; (4) the never-called honest implementations: "Keep them".

**Done.**
- `qchem.ScalarFunction`: `ScalarFunction<T>` is the VALUE face (value, batch value, `SampleOn`); `DifferentiableFunction<T> : virtual
  ScalarFunction<T>` adds `Gradient`.  A consumer that needs ∇f demands the second, so a field without a gradient is a compile error.
- Hub (snapshot regenerated in 37c9b8b59): `tChargeDensity<T>` and `tSpinDensity<T>` derive `DifferentiableFunction<double>`.
  `PairProjector<double|dcmplx>::ProjectField` takes `const DifferentiableFunction<double>&` (its only caller is
  `tChargeDensity::Project`), so `DeltaGradientProjector` reads the field's gradient with no cast and no throw.
- WRITTEN, both formerly throwing: `PeriodicIrrepCD::Gradient` = Re[∇φᵀ D φ* + φᵀ D ∇φ*] over the block basis's own gradient;
  `FourierMixCD::Gradient` = Σ iG c e^{iG·r}.
- DELETED: the throwing `Gradient` of `SampledField`, `VlocField`, both `BetaYlmField`s; `scfrun`'s silent-zero `ValenceDensity`
  gradient; 25 never-called test zero stubs; `SizedField`'s forwarder.
- KEPT on the gradient face (honest, some never called): `TOrbital`, `GaussianRF`, the ortho fitter's field, the seed sums,
  `ZeroField`, the three coordinate fields, `StateView`'s two fields.  `MoleculeCalculation::Density` / `HOMO` / `Orbital` and
  `Level::phi` return it (the GUI's `qcb_gradient`; lane G flagged by the controller).
- NOT moved: the `WaveFunction` hub's `GetSpinDensity` (value face; no ruling), so `ForceFacade`'s hand-gradient audit casts it
  (abstract → abstract, a test).  A row if a production consumer of ∇m appears.

**Gates.**  UTChargeDensity `KerkerMix.AFourierDensitysGradientIsTheFiniteDifferenceOfItsValues` (triclinic cell, asymmetric ball,
rescaled) and `KerkerMix.APeriodicBlockDensitysGradientIsTheFiniteDifferenceOfItsValues` (PW Bloch block, full Hermitian D): central
difference h 1e-5, 1e-6 relative, the largest derivative probed ≥ 0.01.  The existing `HandGradient.*` and `SeedHandGradient.*` audits
stay green.  RelChecked allTests rc 0.

**Sweep.**  Short tier 2234/2234 (skips the 2 Hardening); `anchordiff --tol 1e-10` vs `LastTest.short.land55.log`: 0 moved of 2208.
Log `~/Code/qchem6-runs/sweeps/LastTest.short.lane-a-sfgrad.log`.

## V-RHO-UNTEMPLATE ✅ (lane A 2026-12-10, lane-a-rho-untemplate 3fa80affb)

The row as it stood:

> | **V-RHO-UNTEMPLATE** (user 2026-12-10, on the T-split of the charge-density base: *"Historical artifact, got it"*; the name: *"How about ChargeDensity::ρ"*) | Lane A 739218490 moved every member of `tChargeDensity<T>` (none used T) to the non-template `ChargeDensity::ρ : public virtual DifferentiableFunction<double>`, and left `template <class T> class tChargeDensity : public virtual ρ {}` EMPTY during the move: ~200 uses in ~50 files still name it, and a few signatures carry T only through it (`tSpinResolved_CD<T>::GetChannel`, `ChannelOf` / `SpinIrrepsOf` / `DM_ChannelOf`, `tDM_Sourced_CD<T>::XCCorrection`, `tLineageTracked<T>`, the `rChargeDensity` / `cChargeDensity` aliases and the Hamiltonian umbrella's re-exports).  An empty template that only tags T is the artifact the ruling retires | Retire it SITE BY SITE, mechanical, no number moves: a use that never needs T names `ρ`; a signature whose T is real stays on `tMixableDensity<T>` / `tDM_CD<T>` (Axpy/Dot never mix real and complex); `tLineageTracked` becomes non-template.  Delete `tChargeDensity<T>` and its aliases when the last use goes (ask the controller before the deletion).  Hub snapshot commits cite the ruling · `src/ChargeDensity/ChargeDensity.C`, `grep -rn "tChargeDensity<\|[rc]ChargeDensity\b"` |

**What landed.**  Mechanical, site by site in 80 files; three tier-1 hubs (ChargeDensity, Hamiltonian, WaveFunction.SCF), the
snapshot regenerated under the user's approval of the hub diff (2026-12-10, via the controller: "Approve, Ham_RealBlock (Recommended)").
- `tChargeDensity<T>` and `rChargeDensity` / `cChargeDensity` deleted: a use that never needed T names `ρ`.
- `tLineageTracked<T>` -> `LineageTracked : virtual ρ`; `tMixableDensity<T> : virtual ρ`.
- `tSpinResolved_CD<T>` -> `SpinResolved_CD` (`GetChannel` returns `const ρ*`), aliases deleted.  Its only T was the channel's type, and
  as a template `ChannelOf<double>` asked of a complex density returned a SILENT null.  `ChannelOf` / `SpinIrrepsOf` are plain functions;
  `DM_ChannelOf<T>(const ρ*, s)` keeps T (the matrix face the caller will contract), now stated at each call.
- `tDM_Sourced_CD<T>::XCCorrection` returns `shared_ptr<const ρ>`; `ExactSourceOf<T>` states T at its callers.
- Every Hamiltonian / SCF wavefunction density parameter is `const ρ*`.
- THE ONE NON-MECHANICAL CHANGE: the real-TRIM-block twin `MakeTermMatrices(const tobs_t<double>*, Spin, density<dcmplx>)` sat on
  `tHamiltonian<T>`, told apart from the native overload only by the density's T; with ρ the two would share a signature for T = double,
  where the twin only ever threw.  It moved to `Ham_RealBlock` beside its `MakeMatrix` twin (body verbatim in `HamiltonianImp_RealBlock`);
  `SolidCalculation`'s GridAudit reaches it by an upcast (`RealBlockOf`).  The run-time throw is now a compile error.

**Silent-change audit.**  No `dynamic_cast` to a `tChargeDensity<X>` existed; overload pairs on the r/c density became compile errors
(only the twin above).  The one silent trap: `PW_Terms` / `RealComplexTerms`' `RefreshTerm` chose its scalar with
`is_base_of<tChargeDensity<dcmplx>, CD>`, which mechanically becomes `is_base_of<ρ>` (always true).  It now asks `tMixableDensity<dcmplx>`
with a `static_assert` that the density has a T-typed face.  pybind: no use of any renamed name.

**Sweep.**  Short tier 2267/2267; `anchordiff --tol 1e-10` vs `LastTest.short.land60.log`: 0 moved of 2243.  RelChecked allTests rc 0.
0 warnings.  Log `~/Code/qchem6-runs/sweeps/LastTest.short.lane-a-untemplate.log`.

## Tracker sweep 2026-12-11 (lane B, controller's call): closed rows moved out of the live files
The ✅ stubs that had stayed in `doc/OOD-SOLID-Cleanup.md` and `doc/CleanCode.md` past their close day, moved VERBATIM (most already have
their full section above; a stub is the pointer), and the rows found STALE against main 9bf511a0f by lane B's sprint-candidate read
(side-session-notes `laneB-cleanup-sprint-candidates.md`), each with its evidence.

### From `doc/OOD-SOLID-Cleanup.md`, closed stubs

| ✅ **R1.0 (metric axis)** | CLOSED 2026-12-06 (lane B, 01d043b1e + snapshot 0829569eb): `OverlapDiagonal` lives on `FIT_SF_Ortho<T>` (δ, PW, Coulomb δ derive); `isOrtho()` is gone from both fit faces, replaced by `AcceptMetric(FitMetricVisitor<T>&)` (defined `final` by the two metric faces); the two choosing sites dispatch by visitor, the requiring sites take the Ortho face by type through `RequireDiagonalMetric`; pure refactor, 0 movers → H3 §"R1.0 ✅" | |
| **V1.27** ✅ (lane A 2026-12-04, lane-a-ood13 d6861bb37; short sweep 2116/2116, 0 movers vs land-a-ood12; cloud panel at landing) | DONE: the trace's optional columns are a `TraceColumns` value (`rasterColumns`: ρ_lost/N, XC ρ, samp/τ; `gapAlways`: the permanent gap) the FACADE states (`SetTraceColumns`, display wiring beside `SetObserver`); the solid facade states both from what a cell IS (a raster, periodic), a molecule / atom states nothing.  `SolidSCFIterator` keeps only periodic BEHAVIOUR (mixers, the first-iterate refusal and floor: never a layout choice, controller 2026-12-04); the empty `MolecularSCFIterator` is deleted.  Golden traces byte-identical.  (The virial was already the Hamiltonian's `IsVirialValid`.) | move to H2 when it lands · H2 V1.27 |
| ✅ **V1.40** | CLOSED 2026-12-07 (lane G, 589c1eefb; short sweep 2147/2147, 0 movers, the 682 printed `[+U]` lines identical): the group theory is `Symmetry::IsotypicDecomposition` (qcSymmetry) + `Symmetry::Molecule::BuildOnSiteRep`; Hubbard keeps `SlotTable` (= the decomposition) + `WriteSlots`; MnO {7,14,14} + O_h characters gated in UTSymmetry → H3 §"V1.40 ✅" | the waiting clients (site-adapted meshes, the I4 lattice SALC) take it when they come |
| ✅ **D2** | CLOSED 2026-11-19 (tracker sweep; cfd67b6dc retired the `FourierDensity` face: every client asks `tChargeDensity::Project`) → H3 §"D2 ✅ (closed 2026-11-19" | — |
| ✅ **R1.0n/o** | CLOSED 2026-11-20 (lane S: dd12bd4f7 + 68296eef7; every client asks `density.Project(MakeRasterDensityProjector(fit))`, `RasterDensity`/`GetRhoOnGrid` deleted) → H3 §"R1.0n/o ✅ (closed 2026-11-20" | the seed's raster (OpenWork G1 row) stays open |
| ✅ **D-POINTSET-CAST** | CLOSED 2026-12-04 (lane B, 780443b6a; user rulings "(a) Evaluatable_IBS", "1a" split, "2a" delete CanGiveJets): a block's centre derivatives are two faces `Evaluatable_IBS` derives, `CentreForward` (jets) and `CentreAdjoint` (the point-set pullback); the 12 cross-casts are gone → H3 §"D-POINTSET-CAST" | the k-fold's KFoldable cast: its own row below |
| ✅ **D-KFOLDABLE-CAST** | CLOSED 2026-12-04 (lane B, 2106e7c24; user ruling "(a) F, the lattice-only face", built in the neutral shape their SALC question pointed to): the fold is a face of the basis, `BasisSet::IrrepFold` / `IrrepFoldAdjoint<T>` (qchem.BasisSet.IrrepFold), handed to the singles samplers as a factory-built `FoldPlan` keyed by Instance serial; the 4 KFoldable casts are gone, `CentreAdjoint` lost its two lattice members → H3 §"D-KFOLDABLE-CAST" | the SALC realization and the forward twin: D-IRREPFOLD-SALC, D-IRREPFOLD-FORWARD below |
| ✅ **D-IRREPFOLD-SALC** | CLOSED 2026-12-05 (lane B, ed5065614): the SALC arm of `IrrepFoldTransform`; `SymmetryAdapted_IBS` is an `IrrepFoldAdjoint<double>` (Σ_Γ O_Γ D_Γ O_Γᵀ, one raw pass); the molecular term factory hands a `FoldPlan` to the XC samplers and the δ Hartree fitter (`FirstOrderDensityFit<double>::MakeRepulsionPullbackBlocks`).  MEASURED on SF6 D2h: XC force 67.8 → 10.7 s, δ Hartree 88.2 → 17.4 s (the free run's 10.6 / 17.3 s) → H3 §"D-IRREPFOLD-SALC" | the forward twin: D-IRREPFOLD-FORWARD below |
| ✅ **D-IRREPFOLD-FORWARD** | CLOSED 2026-12-05 (lane B, 9f0ad370e; controller GO on the design note): the per-ITERATION premise REFUTED (SF6 D2h blocked is 8.5× CHEAPER per iteration than free: the folded mesh outweighs the per-block passes); the forward debt that existed was the SETUP Φ / ∇Φ table build, each SALC block evaluating the whole raw basis at every point.  `IrrepFoldForward<double>` (qchem.BasisSet.IrrepFold) + a fold roster in `DeltaFit_IBS` fed by the factory's `FoldOf` closure: one raw evaluation per point chunk for every block.  MEASURED serial SF6 D2h: tables 25.7 → 5.25 s (PBE), 18.4 → 4.66 s (LDA δ) → H3 §"D-IRREPFOLD-FORWARD" | — |
| ✅ **V-MIXER-GBALL** | CLOSED 2026-12-06 (lane B, ab4fb85f1): the ρ̃ mixers read the DENSITY fit (`CreateCDFitBasisSet`, the Hartree ball), gathered once into a non-hub `DensityGSpace` record {rho, raster, filter, recip}; no mixer holds a fit basis or imports the Vxc fit; bit-identical (one ball on GPW and PW) → H3 §"V-MIXER-GBALL ✅" | the dead `const cFIT_SF_ABS&` on the two field faces: CleanCode D-DEAD-FIELD-BASIS-ARG |
| ✅ **V-XC-ONE-TERM** | CLOSED 2026-11-19 (tracker sweep; `tVxc_DFT<T>` landed (758f5c404), the ρ axis retired (2a992c0da); the row read "OPEN: none") → H3 §"V-XC-ONE-TERM ✅ (closed 2026-11-19" | the residual is V-NONLINEAR-MESH (below) |
| ✅ **V-FACADE-PARITY** | CLOSED 2026-11-19 (tracker sweep; P0-P5 + step 6 landed 2026-11-17..19: 948d82334, 68411ea59, ec56dd366, 6a8583b52, 6169fbc03, 53905a85b) → H3 §"V-FACADE-PARITY ✅ (closed 2026-11-19" | remainders are `doc/OpenWork.md` §2 rows "Per-kind defaults", "log2deck" (retired 2026-12-02), "Atom options", "The common `Setup`", "Deck: Run / Vet / View", "Setup-changing schedule stage", "Per-stage accelerator", "Setup edits … `SetupEdit`" |
| ✅ **V-FACADE-OPTS** | CLOSED 2026-11-19 (tracker sweep; one `RunOptions` tree (`RunOptions.C`), one `AcceleratorOptions` (39d90d7ee)) → H3 §"V-FACADE-OPTS ✅ (closed 2026-11-19" | the molecular deck Run = `doc/OpenWork.md` row "Deck: Run / Vet / View for a molecule or an atom" |
| ✅ **V-SYM-ONE-SYMOP** | DONE (lane G 2026-12-07, e79e8d5aa + 15a7eecc5): one `Symmetry::SymOp`; the named point ops are `Molecule::Op::` factories · CleanupHistory3 §V-SYM-ONE-SYMOP |
| ✅ **V-FOLD-NEUTRAL** | CLOSED 2026-12-06 (tracker harvest, lane B; the row was stale): the neutral face, home and name landed with V-MESH-FACTORY (`qcMesh::SymmetrySource`), the molecular realization with step 2 (251a2c988), and lane H's per-orbit consumer engaged the fold on imposed δ-fit DFT runs (52ccafb07, closed b97b4c5f4) → H3 §"V-FOLD-NEUTRAL ✅" | the three orientation limits stay an OpenWork §3C row |
| ✅ **V-ONE-OF-N** | CLOSED 2026-11-19 (tracker sweep; items (1)-(4) landed: 10c3d93ed, ab2d2fbd3, 78f32bd3f, c86984fad, e9545a277, cfd67b6dc; the house shape is CLAUDE.md "One result, several realizations") → H3 §"V-ONE-OF-N ✅ (closed 2026-11-19" | R1.0n/o (above) stays open |
| ✅ **V-FOLDPHASE** | CLOSED 2026-12-04 (lane B: kept as is, the client and the alternatives stated) → H3 §"V-FOLDPHASE ✅" | — |
| ✅ **V-AUTO-XC-SELECTOR-IN-LIBRARY** | CLOSED 2026-12-06 (lane B, 1c6693c0f): the point-count selector (`ResolveXCMesh`, `kUniformMargin`) moved to the policy layer as `qchem::policy::ResolveXCMesh` (qchem.XCRoutePolicy, beside selector A); its console lines are policy rows; the library keeps the calibrations and `RequireNoRecipeUnderAuto` → H3 §"V-AUTO-XC-SELECTOR-IN-LIBRARY ✅" | point counts still do not predict wall or RAM: the cost predictor is the OpenWork §4 row |
| ✅ **V-SCALARFUNCTION-GRADIENT** | CLOSED 2026-12-09 (lane A, 37c9b8b59; short sweep 2234/2234, 0 movers vs land55; RelChecked green): `DifferentiableFunction<T>` beside the value face `ScalarFunction<T>`; every density differentiates (`PeriodicIrrepCD`, `FourierMixCD` written, FD-gated), `PairProjector::ProjectField` takes the gradient face, the 6 throws + 1 silent 0 + 25 stubs deleted · H3 §"V-SCALARFUNCTION-GRADIENT" | |
| ✅ **V-RHO-UNTEMPLATE** | CLOSED 2026-12-10 (lane A, 3fa80affb; short sweep 2267/2267, 0 movers vs land60; RelChecked green): `tChargeDensity<T>` and its aliases deleted, every density face names `ChargeDensity::ρ`; `SpinResolved_CD` / `LineageTracked` non-template; the real-block `MakeTermMatrices` twin moved to `Ham_RealBlock` (user 2026-12-10, "Approve, Ham_RealBlock") · H3 §"V-RHO-UNTEMPLATE" | |
· ✅ **One magnetic ordering has ONE source** (STALE, harvested 2026-12-06 by lane B): landed 2026-11-12 as 8a46a068b, a stated `siteSpins` is the seed's ordering and an override files policy `SeedSpins` → H3 §"One magnetic ordering ✅"

### From `doc/OOD-SOLID-Cleanup.md`, closed as stale (full rows)

| [G2] **V-NONLINEAR-MESH** (user 2026-11-04: plan on it) | **LANDED ON lane-s-nlmesh 2026-11-20 (790b5e7fb + hub snapshot b8d0e241f), awaiting the landing sweep.** RULED (user 2026-11-20, "Yes, all seven"): 1(a) the Hamiltonian holds the sampler + ρ at its points as its nonlinear integration mesh (`tHamiltonianImp::HoldNonlinearMesh`), the XC term a client by `shared_ptr`; `DeltaRho` / `SiteMoments` asked of the mesh, `RealSpaceResidual` deleted, and `tDynamic_HT::SiteMoments` deleted from the qchem.Hamiltonian hub on its own ruling (user 2026-11-20 "OK delete", shown the exact audit diff; `tHamiltonian::SiteMoments` keeps its signature); 2(a) `ppQuadrature` stays out, listed as `nextClient` under the mesh's report scope; 3(a) `hamiltonian.xcQuadrature` → `nonlinearMesh`, a clean cut (lane G's GUI readers in the same window); 4 after lane B's forces and R1.0n/o. Design note: side-session-notes `lane-s-V-NONLINEAR-MESH-design.md`.  REMAINDER: the ε audit stated once for the mesh (the Becke-ladder row), and V-FOLD-NEUTRAL's `XCMeshSource` / `MakeXCMesh` taking this name.  ORIGINAL ROW: the XC term owns the only real-space quadrature a Hamiltonian has, so every other nonlinear integrand borrows it through that term.  It is really a NON-LINEAR INTEGRATION MESH: the one place to integrate anything that has no closed form in the basis.  Today's clients: v_xc / E_xc and \|Δρ\| (`DeltaRho`); integrated site moments and future nonlinear functionals of ρ are the same kind | **The dividing line (user + controller 2026-11-06) is polynomial vs non-polynomial in D, not linear vs non-linear:** E_H is quadratic in ρ yet has a closed form, (ij\|kl); E_xc, \|Δρ\| and partitioned site moments have none.  **A mesh has two distinct roles (user 2026-11-06):** (1) the INTEGRATOR of a projection whose integrand has no closed form: ⟨v_xc\|f_a⟩ needs it for any fit basis, ⟨ρ\|f_a⟩ never does; (2) the SUPPORT of a δ fit basis, where the points are the basis.  δ Vxc has both roles on one set of points, which hides the difference; δ ρ has only (2), so it is not a client of this mesh, and the best δ-ρ point set is independent of the best mesh for ⟨v_xc\|f_a⟩ (user): each is sized on its own.  `CoulombRoute.nRadial` separates the radial count only so far; the angular rule still follows the run's mesh.  The name `NonlinearIntegrationMesh` stands on role (1).  Give the concept a name and an owner: a `NonlinearIntegrationMesh` the HAMILTONIAN holds (built only when some term needs one: an HF run still has none -- user: one of HF's very nice features is how few things there are to decide before pressing run, and nothing here may degrade that), handed to `Vxc_DFT` as one client among several, sized and audited against ε once for all its clients (the ε row's energy-run Becke audit, the Becke-ladder row).  Report key `hamiltonian.nonlinearMesh`, replacing `xcQuadrature`, in construction order.  Sequence with V-XC-ONE-TERM: that condition is MET (2026-11-19: `tVxc_DFT<T>` landed, 758f5c404; V-XC-ONE-TERM closed).  Design note to the user first: the Hamiltonian is a tier-1 hub · `src/Hamiltonian/`, `src/Mesh/` |

*Evidence:* LANDED on main (9b5ecd893, the land of 3b4e8112); the row still read "awaiting the landing sweep".  Its REMAINDER stays as a one-line row.

| [G3] **V-HAM-COMPOSE** (user 2026-11-25: *"Why not create new hybrid Hamiltonian types: Vee_HF/Vxc_DFT and Vee_DFT/Vxc_HF?"*; *"What we want to avoid  is lots of if statements inside those Hamiltonian constructors.  Ideally they are a succinct set of easily readable Add(new XXX) calls.   I see the import list for src/Hamiltonian/Internal/Imp/Hamiltonians.C is enormous!!  So maybe we have already migrated away from simple ham constructors."*; *"So for the mixed bybrid, you can make a generic linear mixer term that mixes *any* two H terms."*; *"some cases will need special handling."*) | `Hamiltonians.C` 829 lines, 26 imports, 45 ifs: `Ham_HF` is five Adds (the model); `Ham_DFT`'s Add arguments came from inline mini-factories (`MolecularHartreeTerm` ~100 lines of route branching / XCMeshShare / fold / report): the concrete wiring had drifted into the constructors | (1) term factories per axis (Coulomb route, XC route), XCMeshShare their shared context, a pure move, bit-identical; (2) constructors = Add lists; Ham_HF/Ham_DFT presets, the hybrid corners (exact-J DFT, RI-J HF) are route choices named by their literature names in the policy row; RequiresDensityMatrix from the terms; Ham_PP too; (3) a Composite term Σ w_i T_i (weights fixed at construction; E/Fock/forces weighted sums; any-child RequiresDensityMatrix, all-child IsVirialValid; children report in own scopes) -- DFT+DFT on one mesh stays `CompositeExFunctional` (one gather), range-separated hybrids need a new erfc term.  Molecular real first; PW/DHF later.  No hub change (lane S check).  STATUS 2026-11-27: (1)+(2) on lane-s-ijdelta at 76536bd2f (landing queued); (3) BUILT on the same branch as `Mix` (`Internal/Mixed.C`), with its first client the molecular LDA hybrid (`xc.exactExchange`, OpenWork §2 "Hybrid functionals: the remainder") · lane S |

*Evidence:* Steps (1)-(3) LANDED: `Hamiltonians.C` 829 -> 458 lines, `Internal/Mixed.C` exists (main 9bf511a0f).  The PW/DHF remainder stays as its own row.

### From `doc/CleanCode.md`, closed stubs

| ✅ D-VEC3-PERCENT | DONE lane G 2026-12-03: `operator%` deleted (no caller: allTests, rundeck and qchem_py build without it), the doc line names `Cross` → H3 §"D-VEC3-PERCENT" |
| ✅ D-BLAZE-PERCENT | DONE lane G 2026-12-03: no `%` re-exported; matrices use `Schur(A, B)` (14 callers, 0 vector callers); compile-time probes + ctest `CrossProductAudit` → H3 §"D-BLAZE-PERCENT" |
| ✅ D-MUTABLE-STATICS-RUNPOLICY | DONE on lane-b-runpolicy 2026-11-24 (groups A-E, E-c, the retire step), awaiting landing → H3 §"D-MUTABLE-STATICS-RUNPOLICY" |
| ✅ D-BASIS-PP | DONE 2026-10-30 (C4 step 4) → H3 §"C4" |
| ✅ D-BASIS-REGISTRY | DONE 2026-10-30 (lane B) → H3 §"C4 lane B, after landing" |
| [G9] **D-BODIES-TU-LOCAL** ✅ (closed 2026-12-04, lane G) | all four interfaces' TU-local bodies moved to their `Imp/` TU | `doc/Records/CleanupHistory3.md` D-BODIES-TU-LOCAL |
| ✅ **D-UNNAMED-BOOL-COMBO** | DONE by lane G 2026-12-03: the combo COLLAPSED to `dft` (`IsDFT` already holds PADE; PseudopotentialIsLDA refuses every PP model but LDA/PADE before any use), 8 sites in MoleculeSetup + 2 in MoleculeCalculation → H3 §"D-UNNAMED-BOOL-COMBO" |
| ✅ D-DHF-SAD-ASSERT | DONE 2026-12-02 on lane-b-pilotpreflight (policy DiracSeed at both setups; the iterator throws) → H3 §"DHF-SAD-ASSERT" |
| ✅ D-BASISCACHE-FANIN | DONE 2026-11-18 (lane B, landed on main as 2f73d49b: BasisCache 382 -> 180, ERI4 / Cache4 / PrimitiveStore / Cache2 ~400 -> ~200) → H3 §"D-BASISCACHE-FANIN" |
| ✅ **D-BOUNDED-ANCHOR** | CLOSED 2026-11-19 (tracker sweep; fd28aec53; 6169fbc03 / c93602541) → H3 §"D-BOUNDED-ANCHOR ✅ (closed 2026-11-19" | — |
| ✅ **D-PW-HARTREE-N** | found DONE on main by eb9fab6b3 (2026-11-22): `Ham_PW_DFT::BuildTerms` hands the cell's N to its `Vee_Fit<dcmplx>` → H3 §"D-PW-HARTREE-N" |
| ✅ **D10 (pairing remainder)** | DONE (lane G 2026-12-07, 439c2a44c): polarized rows pair by rank within (symmetry label, degeneracy) · CleanupHistory3 §D10 |
| ✅ V1.24 (i) | DONE 2026-10-30 (lane A, B3 `6240130e`: `EngageBelowFD`) → H3 §"B3" |
| ✅ **D-CALC-DOUBLE-SCF** | CLOSED 2026-11-19 (tracker sweep; 6169fbc03, V-FACADE-PARITY P5: no converging constructors) → H3 §"D-CALC-DOUBLE-SCF ✅ (closed 2026-11-19" | — |
| ✅ D-DIIS-FDMIN | DONE 2026-10-30 (lane A, B3 `6240130e`: the field is deleted) → H3 §"B3" |
| ✅ D-ENV-TOL | DONE 2026-10-31 (lane B, option A `fea23e1a`: the recipe binds, the GPW evaluator checks) → H3 §"D-ENV-TOL" |
| **D-POINTPROBE** | ✅ closed `03cd76c0`; `Records/CleanupHistory.md`. |
| [G9] **D-TIMING-GATE** ✅ (closed 2026-12-04, lane G; lane A's SymmetrizeMesh half 07a92c233) | every wall-clock speed assertion now times the thread's CPU | `doc/Records/CleanupHistory3.md` D-TIMING-GATE |
| ✅ D-STRUCTDATA step 2 | DONE 2026-10-30 (C4 steps 1–3) → H3 §"C4" |
| ✅ D-STATE-SCHEMA | DONE 2026-10-30 (lane B, format 1.1) → H3 §"C4 lane B, after landing" |
| ✅ D-RK-ONCE | DONE lane B 2026-12-04 (8f8cabda5): one kernel, `Math::SlaterHalves` / `SlaterRk` (new non-hub module `qchem.Math.GaussianSlater`); `RkEngine` keeps its tables as a cache over it, `BareCoulomb` calls `SlaterRk`; the pre-unification gate found no disagreement (max 1.3e-13, the closed form's cancellation) → H3 §"D-RK-ONCE" |
| ✅ **D-CONTRACTED-SHELL** | DONE lane G 2026-12-03: `PG_Cart::ContractedShell` + an `Orbital_IBS` constructor over it; the one-centre `BareCoulomb` gated against the engine over the contracted shell (`M_BareCoulomb.C`) → H3 §"D-CONTRACTED-SHELL" |
| [G9] **D-COLLOCMEMO-DENSITY-STATE** ✅ (lane G 2026-12-06, lane-g-optionA) | Closed: the density keeps its projections (option A, user 2026-12-05) and GPW ρ̃/raster share one level stage (Stage/Finish, controller 2026-12-06); CollocMemo, FoldMemo, the rung memos, `Depth()`'s static and `GPW_COLLOC_MEMO` deleted.  Remainder: the D-value matches a Version key cannot make (MnO Γ +6 density collocations), see H3 §"D-COLLOCMEMO-DENSITY-STATE" | H3 |
| **D-FOLDED-FUDGE** | ✅ closed `8edeb9e8`; `Records/CleanupHistory.md`. |
| ✅ **D-ZEROSPIN-DUP** | DONE lane G 2026-12-03: StateView's `ZeroSpin` deleted, it uses `qchem::ZeroField` → H3 §"D-ZEROSPIN-DUP" |
| ✅ **D-SOLID-ACCEL-NAME** | CLOSED 2026-11-19 (tracker sweep; 390e64b0b, V-FACADE-PARITY P2: the accelerator type has one home, `RunOptions::accelerator`; `Setup::accelerator` documents "a solid may leave it Auto") → H3 §"D-SOLID-ACCEL-NAME ✅ (closed 2026-11-19" | — |
| ✅ D-EMITAT-BOOL | DONE 2026-12-02 on lane-b-emitat (void; grids.latticeSums and the gridAudit/eggBox record cursor-relative) → H3 §"EMITAT-BOOL" |
| ✅ D-EMITAT-LOOP | DONE 2026-12-02 on lane-b-emitloop: EmitAt and its dedup deleted; the row carries usage, site moments and XC ρ; `result.siteMoments`, `result.xcRho`, `basis.usage`, `basis.usageHistory` (policy BasisUsageHistory, ~1 MB cap; since 98fc81239 `scf.result.*` and `scf.basisUsage.{usage, usageHistory}`) → H3 §"EMITAT-LOOP"; spec item 3 → D-USAGE-LABELS |
| ✅ D-USAGE-LABELS | DONE 2026-12-03 on lane-b-labels (user ruling "Heat-map labels: Yes a)"): the opt-in `FunctionLabels_IBS` face; `basis.functions` filed beside `basis.usage` (since 98fc81239 once, in the build's `basis`; usage at `scf.basisUsage`); usage labels never padded (`Irrep::Label`) → H3 §"D-USAGE-LABELS" | — |
| [G5] **D-REPORT-TREE-REVIEW** ✅ (closed 2026-12-04, lane G + lane B) | every item of the first whole-tree read is done or ruled by design | `doc/Records/CleanupHistory3.md` D-REPORT-TREE-REVIEW |
| **D-TEST-NAME-BYTES** | ✅ closed `8edeb9e8`; `Records/CleanupHistory.md`. |
| ✅ **D-STRAY-COUT-BASISCACHE** | DONE by lane G 2026-12-02: the `Insert Cache4_Client RadialType=` debug print is deleted (the fact did not matter: nothing read it) → H3 §"D-STRAY-COUT-BASISCACHE" |
| ✅ D-FACTORPAYS-DEFAULT | DONE 2026-12-02 on lane-b-factorpays (default FALSE; the screened pair opts in on its native kernel; measured: never truncated beyond roundoff) → H3 §"FACTORPAYS-DEFAULT" |
| ✅ `ExpectAnOrbitConsistentFold` checks weight spread relatively | DONE by lane G 2026-12-01: the helper defers orbit weights to the maker's |ΔP| check and keeps the projector check; back on the raised SF₆ mesh → H3 §"FOLD-HELPER" |
| ✅ 11 shipped decks hard-code `/home/janr/...` paths | DONE by 785444ffc (2026-11-28): no absolute paths in the shipped decks, `LoadDeck` refuses one into the repo → H3 §"DECK-PATHS" |
| ✅ Console bytes depend on the locale | DONE by lane G 2026-12-01: the eigenvalue tables state their width locale; a ctest entry runs the golden traces under LC_ALL=C → H3 §"CONSOLE-LOCALE" |
| ✅ log2deck writes a deck rundeck refuses | RETIRED by lane G 2026-12-02 (user: "If you don't need them then yes"): `scripts/log2deck.py` deleted; its 28 banked campaign drafts keep their `_doc` provenance → H3 §"LOG2DECK" | none |
| ✅ **A toolchain container for rented boxes** | DONE lane G 2026-11-28..12-03: ghcr.io/janreimers/qchem-toolchain (public), pinned in the cloud `runq.sh` → H3 §"Toolchain container" |
| ✅ runq's driver died on SIGPIPE (exit 141) and left a finished box up | DONE by lane G 2026-12-02: the pipe was `sort -rn \| head -5` (per-tier peak RSS) under pipefail; the exit trap now deletes an idle box with an empty queue first, even if the summary fails → H3 §"RUNQ-SIGPIPE" | none |
| ✅ Dependencies are vendored per worktree | DONE: deps steps 1-3 (the shared prefix `~/Code/deps`, the pin table `cmake/Dependencies.cmake`, gitlinks retired c96badb62); checked 2026-12-01 → H3 §"DEPS-SHARED" |
| ✅ **The D3 tests FAIL, not skip, where simple-dftd3 is absent; the cloud toolchain image lacks it** | DONE lane G 2026-12-03: (1) 36cbdfe67 skips with the reason; (2) the image carries simple-dftd3 (ghcr sha256:9606a83b…), runq re-pinned by the controller → H3 §"D3-CLOUD-SKIP" |
· ✅ **Configure and build in a clean container, given only the compiler path** DONE lane G 2026-12-06 (lane-g-container): a stock Ubuntu 26.04 box (`container/Dockerfile.stock`) builds `allTests` and passes the short tier 2143/2143 from `-G Ninja`, the compiler and the Enzyme paths; four missing packages are now refused with a To-fix message → H3 §"CLEAN-CONTAINER".  REMAINDER (untested, LOW): a distro clang (`clang++-NN`, assumption 5), `-DQCHEM_PYBIND=ON` (7), a second distro.

### From `doc/CleanCode.md`, closed as stale (full rows)

| [G9] **D-STALE-DOFITUNCONSTRAINED** (controller 2026-11-25) | `src/Fitting/Imp/FunctionFitter.C:18` cites `ConstrainedFF::DoFitUnconstrained`, which no longer exists (`ConstrainedFF::DoFit` solves then always constrains) | Fix the comment with V-FIT-AXES · lane S |

*Evidence:* STALE: `DoFitUnconstrained` appears nowhere in src (main 9bf511a0f).

| **D-ENV** (DESIGN AGREED 2026-10-03, not started) | ~45 distinct `GPW_*`/`QCHEM_*` `getenv` knobs in `src/`; options are read in leaves from the environment, so a run is not reproducible from a file.  **Tiers (user: "great plan and categories")**: (1) CALCULATION CHOICES (basis family PW/GPW/LAPW, PP vs all-electron, functional, +U, orbital-resolved U) → typed documented fields on `SolidCalcOptions`/`CalcOptions`, never env; (2) NUMERICAL-METHOD POLICY (screening eps, cutoffs, mixer/accelerator, XC route) → typed with `Auto` defaults, grouped sub-structs (`Grids`/`Screening`/`Convergence`/`Advanced`); (3) RESOURCES (threads, memory, verbosity; never change numbers) → env/process-level is fine (`QCHEM_OPENMP_THREADS`, `QCHEM_BLAS_THREADS` already); (4) DIAGNOSTICS/A-B HATCHES (traces, dumps, experiment switches) → out of the public API, one documented place, ideally in `gpwprobe`.  **Delivery (user: "the facade hands each object the slice it needs at construction")**: resolve ONCE at the facade (explicit phase, pin 11) into an immutable value; constructor-inject each object's slice (as `MeshParams`/`SCFParams` already are); cross-cutting numerical policy rides `theRunPolicy()` (set only by the facade at run start, read-only after, shown on the banner AND in the fingerprint); NO one-big-global read at will (hidden coupling, kills test isolation -- cf. the function-local statics that made `ContractCubeOverride`/`ParseThreadCount` necessary).  **The piece that makes it work: an OPTION REGISTRY** (name, type, default, tier, one-line doc, env alias) generating the docs table, the banner, typo validation (unknown `QCHEM_*` var warns), the GUI pick-list (precedent: Materials), AND the input deck (next).  **REPRODUCIBILITY = an INPUT DECK** (user: CP2K/ABINIT/QE "same version + same input deck = same answer"): today there is none -- `gpwprobe <cmd>` takes its ~60 settings as `MNO_*`/`NIO_*` ENVIRONMENT variables (a deck by shell state; the `.cmd` files saved beside some logs are the habit), the run report records the OUTCOME (effective scf/grid settings, no code version, not loadable), and the CK-1 state fingerprint is a resume-compatibility check, not a deck.  Deck = one serialized `RunSpec` (JSON): tiers 1+2 + a header (git hash + dirty flag; checksums of the basis/materials/seed data files); every run writes its RESOLVED deck (defaults filled, env overrides flagged) beside its output (`<app>-runs/<Material>/<name>.json`, D-RUNDATA; deposit in D-CLOUD); ONE loader for `gpwprobe --deck`/`scfrun`/GUI/pybind(flag the binding owner); a result re-runs from its embedded deck and WARNS on a version/data-checksum mismatch.  Tier 3/4 are NOT in the deck but ARE recorded in the output header (bit-identical reproduction needs the same binary + the same thread/BLAS counts; across machines/compilers only to the last digits).  Enforcement: a script+ctest like `audit-internal-reexports` that fails on a new `getenv("` under `src/` outside the registry/resource reader | **Step 1 DONE 2026-10-03: `doc/Records/EnvKnobInventory.md`** (41 `getenv` names + 9 `RunPolicy` + the harness/probe env-decks, tiered, with 5 decisions for the USER in its §5) -- **USER DECIDED 2026-10-03 (record §6)**: the 6 tolerances → typed `Screening`/`Grids` fields NOW; `GPW_MGRID_ECUTS`/`GPW_RELCUTOFF` → typed `Grids` fields too (CP2K/QE/VASP/ABINIT parity runs stay routine); GPW prefix off every non-GPW-specific name (aliases); `QCHEM_SITE_MOMENTS` → the run report; one `qchem.Diagnostics` module (a deliberate read-only global that only gates OUTPUT); **(**a settings REFERENCE PAGE now exists**: `src/Common/Settings.dox` renders as the Doxygen page "Environment settings reference" (every knob, tier, default, moves-numbers?, what it does) and `scripts/audit-settings-doc` (ctest `SettingsDocAudit`) fails if the code reads a name missing from it; step 5's registry should GENERATE the page instead of it being hand-written) (step 5a DONE 2026-10-03: `MeshParams::beckeEps` typed -- the rest of step 5: USER DECIDED B (record §8: `GPW_Evaluator` re-derives its pair-loop evaluator with the tolerances); was blocked on ONE DECISION about the `PG_Cart_MnD` pair-loop tolerances (`GPW_SCREEN_EPS`, `GPW_FIELDSHARP`, `GPW_RELCUTOFF`): they live inside the molecular basis the CALLER builds, before any solid option exists; record §8 gives options A/B/C and recommends B) (work order steps 1+2+3+4 DONE 2026-10-03 -- site moments are a standard result line, the non-GPW names are `QCHEM_*` with deprecated aliases; remaining: the typed `Screening`/`Grids` fields (step 5) and the deck (step 6). Steps 1+2: the three env twins + the spin-blind valve removed; `qchem.Diagnostics` built, 22 diagnostics migrated -- see record §7; next: site moments → report, the QCHEM_ renames, the typed `Screening`/`Grids` fields, the deck)**; **Step 2**: registry + the lint + move the tier-1/2 knobs to typed fields; **Step 6 (the deck) is now DESCRIBED in `doc/Records/EnvKnobInventory.md` §9 incl. the ENV RETIREMENT plan: no env override of any T1/T2 value once the deck exists (`--set` replaces it, a retired var WARNS and is ignored, a lint fails new `getenv`)**; **Step 3**: the deck (save/load/embed) -- couples with V-CALCNET (where the options structs live) and D-STRUCTDATA step 2 (PP set in the deck) · criterion pin 12 |

*Evidence:* STALE: the deck system carried tiers 1/2 (memory/record "D-ENV COMPLETE"); the 17 `getenv` calls left in src (non-test) are tier 3/4 only: threads (`Common/Imp/Parallel.C`, the banner's OMP_NUM_THREADS / KMP_BLOCKTIME), `QCHEM_DIAGNOSTICS` (`Common/Imp/Diagnostics.C`), the retired-name list (`Common/Imp/Environment.C`).

| D-PRIM-SERIAL-COMMENTS (lane S 2026-12-07, found reading the 3-centre keys for the local-PP SHORT kernel) | Two comments still describe the pre-S5 CONTENT-interned ids: `Ω::itsIndex` (`PG_Cart_MnD/GaussianRF.C`, "content-based registry id (the RNLM cache keys on it)") is `PrimitiveStore::NextSerial()` (`Imp/GaussianRF.C` Ω ctor), and the `GaussianRF` copy ctor's "an equal copy interns to the SAME registry index -- and therefore shares cache entries" is false: every `PrimGaussian` ctor draws a fresh serial, so a copy shares nothing | reword both to say serial (no code change; a comment edit in a module interface recompiles its importers, so ride the next change to that file) · the OOD row V-PRIM-IDENTITY |

*Evidence:* STALE: neither comment ("registry id", "interns to the SAME") is left under `src/BasisSet/Gaussian/Evaluators/PG_Cart_MnD/` (main 9bf511a0f).

| **Leftovers of the per-tree dependencies: lanes B and S `submodules/`** (lane G 2026-12-01; REMAINDER, the lane-G parts ✅ 2026-12-02 → H3 §"DEPS-LEFTOVERS") | untracked `submodules/` clones, 620 MB each, in `qchem-lane-b` and `qchem-lane-s` (their lanes' trees; the user ruled 2026-12-01 "Yes, delete the old submodules folders") | lanes B and S delete theirs (the user's to schedule) · this row |

*Evidence:* STALE: `~/Code/qchem-lane-b/submodules` and `~/Code/qchem-lane-s/submodules` are both gone (checked 2026-12-11).


| [G9] **The short tier is NOT green at `QCHEM_OPENMP_THREADS=4`** (lane A, 2026-10-29) | the sweep baselines (`main-a3f4b50f`) run SERIAL; the lane-A 28fe4a31 sweep at 4 threads failed `Deck.ARunFromADeckEqualsTheSameRunBuiltByHand_Si_Gamma` (EXPECT_EQ, 4e-8 apart; passes serial, re-run by hand), `RealComplexTerms.SeedDensityTrioMatches_FccDiamond` (1e-18 complex parts; passes alone at 4 threads — load-dependent), `SolidState.RealnessCrossesBothWays`, `ResponsePolarizability.GPW_Si_SpinResolvedAlpha_ShiftsOneChannel` (72→86 iters), `GPW_NaF.Γ_Imp_eqExactResume_Panel` (5 iters vs budget 3); and 57 anchors moved vs serial (max 2.8e-6 `GPW_SiBox.Γ_Uni_Imp_eqUnfolded`, 54→42 iters) | decide: is a threaded reduction ORDER allowed to move a fixed point (then those tests compare to a tolerance and the panel budgets are per thread count), or must the sum be thread-count-invariant (then find the reduction); until then a compared sweep states the baseline's thread setting.  **SHARPENED 2026-10-30 (controller, lane B's 4-thread panel on main 18ab4db5): the failure is NONDETERMINISTIC AT A FIXED THREAD COUNT, not only thread-count dependent** -- `GPW_NaF.Γ_Imp_eqExactResume_Panel` 5 iterations vs budget 3 (first iterate 1.3e-4 off cold) and `GPW_O2Box.Γ_Imp_M3_Pulay_Anchor_Panel` 7.1e-7 off against its 2e-8 tolerance, while BOTH passed in lane A's 4-thread panel (`lane-a-b2all_panel4t`) and pass serial.  So the requirement is RUN-TO-RUN REPRODUCIBILITY (forces and a relaxation need it), not just thread-count invariance: find the reduction whose order depends on scheduling (dynamic OpenMP schedules, atomic/critical accumulations) and make it order-fixed.  **FOUND + FIXED 2026-10-30 (lane A, B3 sweep):** the only order-dependent sums were the two collocation scatters (`PG_Cart_MnD` `CollocateDensity` and the transition collocation: `schedule(dynamic)` into per-thread grids, folded under `omp critical` in arrival order); every other OpenMP region writes disjoint slots or reduces in item order, and there is no `reduction(` clause in `src/`.  Now fixed round-robin shares + an index-order fold: NaF exact resume 5/5 and O2Box 3/3 identical Etot sequences at 4 threads.  **REMAINING:** thread-COUNT invariance (a different n is a different partition: a fixed accumulator count independent of n would give it, at the cost of moving the serial bits once), and the NaF resume below.  Logs: `~/Code/qchem6-runs/anchors/lane-a-28fe4a31_short.{out,log}`  **2026-12-08 (lane H): the Si Γ deck twin cited here was NOT a reduction** -- each of its two runs repeats its own bits at every thread count; they ran different GEOMETRIES (the deck snaps the cell onto its group, a pre-built basis keeps the stated atoms, 2e-15 bohr apart).  Its input claim is now `Deck.TheDeckAndTheByHandRouteResolveTheSameInputsBitForBit_Si_Gamma` (no SCF); the SCF twin is gone. |

*Evidence (lane B 2026-12-12, run through `heavy` at `QCHEM_OPENMP_THREADS=4`, the console confirming "OpenMP regions=4"; build lane-b-molacc0 5a693a073 on main 9bf511a0f):* the short tier is GREEN at 4 threads, 2306/2306 (1404 s wall).  `anchordiff --tol 1e-10` against the SERIAL sweep of the same code (`LastTest.short2.log`, 3bd7aa676, which differs only in a message string): 5 of 2282 move.  Energies: `GPW_NaF.Γ_Becke_Imp_eqUni` +1e-10, `GPW_Mn2Box.Γ_Becke_PBE_Shub_Pol_Smear_eqFree` -1e-10.  Iteration counts by one: `HamiltonianForces.EachTermsHAgainstItsEnergysDGradient_DeltaAndMultipole` 69 -> 68, `SolidSession.SessionSizesItsRastersOnMatrixElements` 40 -> 39, `SolidState.GDMResumeReadsTheRowEnergyItsLineSearchJustBuilt` 25 -> 26, each inside its own gate.  Every test the row named (the Deck EXPECT_EQ, `RealComplexTerms.SeedDensityTrioMatches_FccDiamond`, `SolidState.RealnessCrossesBothWays`, the response polarizability, the NaF exact-resume budget) passes.  Logs: `~/Code/qchem6-runs/laneB-molacc0/short_t4.out`, `LastTest.short_t4.log`, `t4_vs_serial.anchordiff`.  The 2026-11-28 thread-count ruling and the cloud's threaded tiers carry the check from here.

## Lane B quick wins 2026-12-12 (sprint list #14 + #15, controller's call; short sweep 2307/2307, 0 of 2280 moved; RelChecked green)

| [G9] **D-DEAD-FIELD-BASIS-ARG** (lane B 2026-12-06, from V-MIXER-GBALL; controller: file it) | `AnalyticFourier::FourierComponents(const cFIT_SF_ABS& onBasis)` (`src/BasisSet/PairProjector.C:106`) and `RasterValuedField::RasterValues(const cFIT_SF_ABS& raster)` (`src/BasisSet/RasterDensityProjector.C:42`) take the asking basis, and EVERY implementer ignores it: `SeedCD`, `FourierMixCD` (their own maps), `PolarizedSeedCD` and the polarized mixer's view (forward it unused).  The two projectors pass `*itsSF`.  It is the last trace of R1.5's "the obstacle is the TYPE" (the field read through a Vxc fit), and a parameter that reads as "on THIS basis's {G}" while the projector in fact trusts the field's own keys | drop the parameter from both faces and their 4 implementers + 2 projectors (non-hub: qchem.BasisSet.PairProjector / RasterDensityProjector).  First decide whether a field must ever restrict itself to the asker's ball (it never does today) · `src/BasisSet/PairProjector.C`, `src/BasisSet/RasterDensityProjector.C`, `src/ChargeDensity/SeedCD.C`, `src/ChargeDensity/FourierMixCD.C` |

*DONE lane B 2026-12-12 (8eff6e5e3): the parameter is gone from both faces, the 4 implementers, the 2 projectors and the tests; decided first: no field restricts itself to the asker's ball.  The raster projector now throws on a non-empty RasterValues whose length is not its raster's.*

| **`EnergyLevels` keeps two maps that disagree after a merge** (lane G 2026-12-07, found closing D10) | `EnergyLevels::merge(els, tol)` folds a degenerate partner into the ENERGY multimap (`host->second.merge`) but not into the (n,sym) map `itsQNLevels`, which keeps the unmerged first member: `find` / `FindOrNull` then answer a 2-fold level as occ 1 / degen 1.  The polarized level table read that map until D10 and printed π levels as 1/1.  No production reader is left (`FindOrNull` was the table's; `find` has none outside tests) | make the merge update both maps (or drop `itsQNLevels` and the two lookups if nothing needs them); a unit test merging two degenerate levels and looking one up · `src/Orbitals/Imp/EnergyLevel.C` |

*DONE lane B 2026-12-12 (c4c405e7c): the tolerance merge refreshes every (n,sym) entry of the host and files the partner's QNs on the merged level.  Gate UTWaveFunction EnergyLevels.AToleranceMergeLeavesEveryMembersLookupOnTheMergedLevel FAILED on the old code (host 1/1, partner absent), passes now.*

| **`CloseKeepUnderStabilizer` has no production caller** (lane S 2026-12-11) | lane B's closure of a representative site's keep set (qchem.SymmetrizeMesh, 2026-12-08) was replaced in both Becke builds by one partition per stabilizer orbit (`StabilizerOrbitReps`, d6df6d94b), which makes the keep set orbit-consistent by construction; only its two SymmetrizeMeshUT gates call it now | delete it and fold its two gates' claims (the threshold straddle, the 5e7-bohr direction match) onto `StabilizerOrbitReps`, or keep it as a documented utility · lane B's call |

*DONE lane B 2026-12-12 (8eff6e5e3): deleted; its two SymmetrizeMeshUT gates now pin StabilizerOrbitReps (the C4 straddle template's orbits; a rotated GL77 set under D2h, whole orbits), its rationale folded into StabilizerOrbitReps' doc.*


## Lane B 2026-12-12: the angular-rule substitution moves to the policy layer (sprint list #7, controller's call)

| [G2] **A stated angular rule under imposed symmetry is REPLACED in the library, and the policy files no `policy` row** (retitled 2026-12-11: its warn-once static is gone, defect (3) below) (controller 2026-11-22, the side-channel scan on V-MESH-FACTORY step 2; code from 0aece9cab, moved verbatim to `src/Structure/Imp/MeshFactory.C:504`) | The site-adapted Becke builder cannot honour a stated Lebedev / GaussLegendre scheme under an imposed group, so it substitutes the invariant rule of the same degree and prints a warning guarded by a function-local `static bool warned`. Three defects (lane B 2026-12-03, tree check: (3) FIXED by c85c12f51, the build now says it at EVERY build; (1) and (2) open, lane S's XC-mesh charter): (1) a POLICY (substitute and warn) lives in a library, not the policy layer; (2) it writes no `policy` row, so the run report doesn't list it; (3) the mutable static makes every LATER run in the process (a geometry series, a test binary, the GUI's session) substitute SILENTLY, the CLAUDE.md side-channel rule. | the solid setup decides it (it knows the stated scheme and the imposition): refuse with an Outcome, or substitute and report a policy row on EVERY run; the library builder takes only what it can honour (degree + invariance) and throws on a scheme it cannot · `src/Structure/Imp/MeshFactory.C:498-515`, `src/Calculation/Imp/SolidSetup.C` |

*DONE lane B 2026-12-12 (5ffe26834): defects (1) and (2) closed ((3) was c85c12f51).  `qchem::ResolveInvariantAngularRule` (SolidSetup) files policy row InvariantAngularRule on every run that builds an invariant Becke mesh -- the scheme replaced, the degree, the cause (imposed symmetry or symmetric numerics), WARN when the recipe was stated -- and resolves an unset degree there; called by Resolve and the two later switches to Becke (geometry factory, raster pilot).  The builder reads the degree only, prints nothing, and throws on an unresolved degree.  The row's other half ("throws on a scheme it cannot") is not taken: MeshParams has no spelling for "site-adapted", and adding an AngularKind for it would have to survive every place a rung recipe is rebuilt (BeckeXCParams / BeckeRungAt / BeckeEntryRung, the pilot's climbs, the restart's adopted rung), so the builder reads no scheme instead.  Gates: SolidSetup.AnInvariantBeckeMeshNamesTheAngularRuleItReplacesAndWhy, BeckeMesh.TheSiteAdaptedBuilderRefusesAnUnresolvedAngularDegree.  Short sweep 2309/2309, 0 of 2283 moved; RelChecked green.*

## Lane B 2026-12-12: the MnD geometry caches are worker-safe (sprint list #9, controller's call)

| **The MnD geometry caches (`findΩ` / `findRNLM` / `findH3`, Cache2/3) are thread-safe ONLY by the serial-phase rule** (retitled 2026-12-11: RNLM's scratch is FIXED, `thread_local`; the caches are the remainder) (lane H, 2026-11-11) | FOUND: `RNLM`'s recursion scratch (`Triangle3D theRjs[17]` + its init latch) was function-STATIC, shared by every caller; RNLMs built concurrently came out wrong (~2100 of 4000 at 4 workers).  AUDIT -- no production path builds one in a parallel region, so NO ANCHOR WAS AFFECTED: every RNLM is built in `PG_Cart_MnD/Imp/GaussianRF.C` (ERI4, the Dunlap 3C, nuclear attraction, `Ω::SelfRNLM`), and all of those run in a SERIAL phase (the cold first Fock assembly, `CompositeWF::AssembleFock`; a `RefreshForDensity`); the concurrent bodies (warm Fock blocks, the response `GetMatrix`, `TransitionDensity`'s pairs, the GPW pair loops / pullbacks / virials, `SeedCD`, `DeltaFit_IBS`) read those or collocate on PW grids.  Molecular DFT/HF at `QCHEM_OPENMP_THREADS=4` = serial to every printed digit (water LDA, polarized LDA, O₂ HF, aux fit).  FIXED: the scratch is `thread_local` (as `Fj` already was), gated by `M_BoysTable.RNLMsBuiltConcurrentlyAreTheSerialOnes` (red on the static scratch, green on the fix).  STILL OPEN: the geometry caches behind `findΩ` / `findRNLM` / `findH3` (Cache2/3) are NOT thread-safe, and the serial-phase rule is their only guard.  **The ERI4 group-quartet fill and the Dunlap 3C group fill are now THREADED and worker-safe (lane H, 2026-11-12, 3c18237f4):** every Ω they need is looked up serially into a `PrimitivePairTable` before the region, the RNLM is a worker scratch, Overlap3C builds its Hermite3; they thread only while the Ω cache is unbounded (`GroupBlockThreads()`), bit-identical serial vs 4 workers, TSan+Archer clean.  **So is the cross-block (symmetry-blocked) Direct/Exchange (lane H, 2026-11-16, 6fa855932):** both Ω tables built serially (`MakeGroupPairΩ`), tasks (ga≤gb) for J and (ga≤gc) for K so each task keeps the serial summation order, gated by `M_ERI4Blocks.TheThreadedCrossBlockFillIsTheSerialOne` (H2O2 dzvp and OH DZVP-MOLOPT, 0 of 354025 / 36100 entries differ at 4 workers; Release J+K 1.37→0.65 s, 7.2→3.6 s), TSan+Archer clean.  **Nuclear attraction stays serial BY MEASUREMENT:** a (C,H,H)×6 chain builds it in 0.10 s (dzvp, N 114) / 2.4 s (DZVP-MOLOPT, N 144) against 39 s / 4141 s for ONE Direct, once per geometry -- 0.3% / 0.06%; it agrees with libcint to 10 digits (whose build is 11-19× faster, a lever only if a geometry loop ever makes it count) | still serial, so still under the rule: `Ω::SelfRNLM` (lazy, `mutable`), and the per-element `FourC` references (test-only).  Threading either = the same recipe (serial Ω table, worker scratch, a serial-vs-threaded bit gate); close the row when the Cache2/3 are made worker-safe or the rule is pinned · `GaussianRF.C` header, `CompositeWF.C` AssembleFock comment |

*DONE lane B 2026-12-12 (2c198e472): the caches are worker-safe, so the serial-phase rule is no longer their guard.  The rule did not hold in production anyway: the per-irrep threaded Fock assembly reaches ONE parent's `PrimitiveStore` from every worker.  `Cache2` was already locked (2026-12-07).  `Cache3` (`findH3`) now takes a shared lock to look up and builds with no lock; a unique-lock `try_emplace` keeps one entry per key and discards a racing loser.  `Ω::SelfRNLM` is built once and published by compare-exchange on an atomic pointer.  `PrimitiveStore::Use` is deleted: it was an assert-only one-thread guard whose contract was false.  Each mutable member is justified at its declaration.  The gate is `M_BasisCache.TheStoresLookupsFromManyThreadsAreTheSerialOnes`: every 2-, 3- and 4-centre kernel over radials that share exponents and centres, on one store at 4 workers (three repeats) against a serial store, checked bit for bit and entry for entry.  It was RED on the old code in 3 of 3 runs (`Cache3` lost 1-6 of 19683 inserts) and is green on the fix.  The short tier is 2310/2310 serial with 0 of 2285 moved.  At 4 threads it is also 2310/2310, and its 5 movers against serial are the same, with the same deltas, as before the change.  The serial Ω tables the threaded ERI4 / Dunlap fills build (`MakeGroupPairΩ`) stay: they are a performance choice now, not a guard.  Log: `~/Code/qchem6-runs/laneB-mndcache/`.*

*Could the unlocked Cache3 have put a WRONG number into a landed result?  (controller's question, 2026-12-12)*
- **What the gate saw.**  9 threaded repeats on the old code: 0 values wrong, 1-6 inserts lost per repeat.  A thread whose node fell out of the map still returned its own correct build, and the lost node leaked.  A concurrent insert into an unlocked `std::map` is undefined behaviour, though: a racing rebalance can also corrupt the tree.  That means a crash, a hang (as bcc Li's corrupted map did in `DeltaScalarFitter`, 2026-11-02), or a lookup answering with another key's node: a wrong value.  The gate never caught that, but it cannot rule it out.
- **What production saw.**  Every landing sweep and nightly runs serial (`QCHEM_OPENMP_THREADS` unset), so no anchor was exposed.  The weekly TSan run (4 threads, Archer) found the Cache2 race on 2026-12-02: the per-block `AssembleFock` loop built a static term (`Ven` -> `findΩ`) concurrently.  On 2026-12-09, with Cache2 locked and Cache3 still unlocked, it found 0 races in 2234 tests.  So no suite path reaches `findH3` or `Ω::SelfRNLM` from two threads.
- **The class that could have been exposed.**  A THREADED molecular MnD run (`QCHEM_OPENMP_THREADS` > 1) whose 3-centre overlap tensor (`Overlap3C` -> `findH3`) or fit metric (`Repulsion2C` -> `SelfRNLM`) is first built inside the threaded block loop.  Such a build would be a geometry lazy born after the wave function's serial cold pass, the way `Ven` was.  The suite has no such case.*

## Lane B 2026-12-12: V-CACHED-TABLE-RETURN batches 1-3 (lane G, landed 2026-12-07; moved here by the controller's call)

| row | design | DONE |
|---|---|---|
| **V-CACHED-TABLE-RETURN** (user 2026-12-04: *"This has been an chronic problem for me since 1988!!  What we really need is either 1) return (by value) some sort of read only (full speed, no virtual op(i,j)) view of the matrix, or 2) return a \"const Matrix<T>\" using modern move semantics."*; rejected: `shared_ptr<Matrix>` in client code) | Cached accessors (`Fit_IBS::Repulsion()`, `Orbital_1E_IBS::Kinetic()`, the Hamiltonian terms' `GetMatrix`, ...) return `const rmat_t&` into the provider's cache, so a caller holding the reference past the provider's life dangles; `[[clang::lifetimebound]]` (D-WARNINGS 2, landed off-hub; hubs case by case) only catches the temporary case.  **Options, controller's notes:** (1) **A read-only VIEW returned by value.**  Full-speed inline `op(i,j)`, no virtual.  Blaze offers non-owning views (`CustomMatrix<const T,…>` over existing storage, `submatrix`), C++23 `std::mdspan` too, all usable in Blaze expressions via CustomMatrix.  BUT a non-owning view has exactly today's lifetime problem (it dangles if the cache dies), so alone it only moves the trap.  The variant that solves it: an **OWNING read-only view** -- a small value type that holds the storage alive (a private `shared_ptr<const Storage>`, never seen by clients) and exposes a `CustomMatrix`-style dense view: `v(i,j)` at full speed, usable in Blaze expressions, copy = one refcount increment, lifetime safe by construction, immutable so no copy-on-write check ever.  Cost: one atomic increment per Get; a Blaze adaptor type (or a `view()` member returning the CustomMatrix for expression use); hub return types change (a hub ruling).  (2) **`const Matrix<T>` by value with move semantics.**  Move only helps a PRVALUE (a freshly built result: that is `MakeXxx`, and it already works); returning a CACHED member by value must COPY (moving out empties the cache), so for a hot integral table this is a full deep copy per call.  Also `const T` as a return type blocks the caller's move (a known anti-pattern), so it would be plain `T`.  Fits small tables and Make; not a fix for the cache.  (3) Blaze itself has no shared/COW storage (DynamicMatrix copies deep; only moves are cheap), so no 'trust the library' route exists today.  **THE REAL REQUIREMENT (user 2026-12-04):** *"Where we ran into a problem the other day is making a direct methods version of DB_Cache which does not cache ... so what does it return for the Getter? ... We need one return type for caching and non caching implementations of DB_Cache."*  So the return type belongs to the INTERFACE and must serve both realizations: `const T&` works only for a caching one (a non-caching one would have to park its result in a hidden mutable member: a hidden write, not thread-safe, the lazy-state rule broken); plain `T` works for both but makes the caching one deep-copy per call; the OWNING read-only view works for both at full cost-appropriateness -- the caching realization hands out a view that SHARES its stored table (one refcount), the non-caching one builds a fresh table and hands out a view that is its SOLE owner (no copy at all, the storage moves in).  It is the same one-of-N idea as V-ONE-OF-N: one result type, the producer chooses how it is backed.  **Lean: (1) owning read-only view** -- it is the one option that is full speed, value-semantic and lifetime-safe at once; prototype it on ONE hub accessor (e.g. `Fit_IBS::Repulsion()`) with a micro-benchmark of the hot loop vs `const&`, and Blaze-expression interop, before any hub-wide change | **PROTOTYPE BUILT (lane G 2026-12-07, e7a5aee5a; no hub change):** `qchem.Math.ReadOnly` (`ReadOnly<M>`: private `shared_ptr<const M>`, inline `r(i,j)`, `view()` = a Blaze Submatrix of a const ALIGNED CustomMatrix, `Matrix()` for the typed adaptor), UTCommon `ReadOnly.*` (6), `readonlybench`.  Serial i7-10700 on the real `Fit_IBS::Repulsion()` (1/4/12 DZVP waters, n 42/168/504, wrapped once) + synthetic n 800/2000: element loop parity (0.99–1.02), gemv/gemm parity from n 168 (0.91–1.03), one Get 28 → 43 ns vs 0.75 µs–3.2 ms for a deep copy, a Get per ELEMENT 3.3–4.1×.  Blaze traps found: `CustomMatrix<const T>` unusable (padded writes its padding; unpadded fails x^T·A), `reset()` zeroes elements.  **NEXT: the user's design ruling on the hub return type**, with the proposed `Fit_IBS::Repulsion()` diff (5 files, not applied) the controller holds; until then Get keeps returning `const&` + lifetimebound  **Remainder (controller 2026-12-07):** `HF_HT::GetMatrix` copies its block into the `ReadOnly` -- `DM_ContractBlocks` takes `hmat_t` by map, so sharing needs that hub face; no ruling now (one block copy per HF iteration is cheap) · this row |

*DONE lane G 2026-12-07, under the user's hub ruling of that day ("I will let you and and lane G decide how to roll this out. I would think something in between a and b might make sense."), one hub family per batch, each with its own snapshot update:*
- *8a322e957, batch 1, the fit tables: `FIT_CD_NonOrtho::Repulsion()`, `Repulsion(b)`, `InvRepulsion()` and `FIT_SF_NonOrtho::InvOverlap()` return `ReadOnly<M>`; Fit_IBS keeps each table as `shared_ptr<const M>` and hands out a share.*
- *79b8af26b, batch 2, the 1E tables: `IrrepBasisSet::Overlap()` and `Orbital_1E_IBS::Kinetic()` return `ReadOnly<hmat_t<T>>`; BasisCache stores `shared_ptr<const hmat_t<T>>`.*
- *9fbfe0747, batch 3, the Hamiltonian terms' cached `GetMatrix` / `GetEMatrix` return `ReadOnly<hmat_t<T>>`; the term caches are `SlotMap<Irrep, shared_ptr<const hmat_t>>`; the fitted Vee terms' mutable `itsEMat` members are gone.*
- *c74eccf16 / c35964a4d (the user's MakeMatrix ruling): the uncached Fock assembly is `MakeMatrix`, by value.*
- *027c41950: `ReadOnly`'s CustomMatrix `view()` deleted (never faster than `Ref()`); `Matrix()` renamed `Ref()` (user naming).*

*REMAINDER, left in the live row: the HF term's block COPY (`DM_ContractBlocks` takes the map by value), joint with V-BLOCKED-MATRIX.*

## Lane B 2026-12-12: V-BLOCKED-MATRIX step A (the class + the carries; shape ruled by the user 2026-12-12)

The user's ruling on lane B's design note (`side-session-notes/.../lane-b-blocked-matrix-cached-table-DESIGN.md`): "Approve the shape"
(Q1 hub face takes the type, Q2 ReadOnly blocks, Q3 carries first and not the accelerators, Q5 matrix only) and "Orthonormal frame" (Q4).
Step A landed on lane-b-blocked as 27867d7c2 (on top of the position-restore fix 7759f9a29):

- ✅ `qchem.Symmetry.BlockedMatrix` (`src/Symmetry/BlockedMatrix.C`): `tBlockedMatrix<T>`, Irrep (spin included) -> `ReadOnly<hmat_t<T>>`;
  a missing or repeated irrep throws; no operation writes a block (`Replace`, `+ - scalar*` rebind); `Tr(A,B)`, the norms, `MaxAbs`;
  a shape mismatch throws.  `BlockedMatrix` = both scalars, an irrep in exactly one map (enforced through a base reference too, by a
  protected virtual hook), `Of<T>()`, `AllReal()`.  UTSymmetry `BlockedMatrix.*` (7 tests).
- ✅ `CheckedBlockedDensity` (SCFState): the checked saved D times the run block's weight, as the block's working type, keyed by irrep.
  It replaced four hand copies of the real-part loop and the solid's parallel `Dr`/`Dc` vectors.
- ✅ Molecule `Carry::D`, `BlockDensities`, `MakeEnergyWeightedDensity` (public); atom `itsRestored`/`itsGraphStart`; solid
  `RestoreDensity` (its Shubnikov pair twin is found as the same sym at Spin::Down, was position b+N).  ForceFacade's FD gates use the
  class's Tr / norm / linear operators.
- Checks: short sweep 2332/2332, anchordiff 0 of 2301 moved; RelChecked builds and the new gates pass there.
- Left for step B: the hub face, the HF term's shares and its position-ordered `X` accumulate.

## Lane B 2026-12-12: V-BLOCKED-MATRIX step B (the hub face; closes V-CACHED-TABLE-RETURN)

Ruled by the user 2026-12-12 ("Approve the shape (Recommended)": Q1 the hub face takes the type, Q2 ReadOnly blocks assembled by a builder).
Landed on lane-b-blocked as e03e572a4, with the hub snapshot in the same commit:

- ✅ `ChargeDensity::DM_ContractBlocks(const tBlockedMatrix<T>&)` (was `std::map<Irrep,hmat_t<T>>`); implementers IrrepCD_Core and
  tComposite_CD; callers Vee_HF, Vxc_HF, Ven_PP_NonLocal's per-l diagnostic.
- ✅ `tHF_System_CD::AccumulateDirectAll / AccumulateExchangeAll(tBlockedMatrixBuilder<T>&)` (was a position-ordered vector, "same order
  as obs"): each density block scatters into its own SPATIAL irrep's block.  The user confirmed this face is inside the ruling (2026-12-12:
  "Yes, item 3 is inside the ruling."): the HF accumulate taking the builder IS Q2's "builder for assembly".  New `tBlockedMatrixBuilder<T>` (Insert, writable [], *=,
  Freeze() && into ReadOnly storage with no copy).
- ✅ The HF term's J/K blocks are a frozen `tBlockedMatrix<double>`; `GetMatrix` returns a SHARE (was a copy).  That was
  V-CACHED-TABLE-RETURN's last remainder, so that row closes; `FIT_SF_NonOrtho::Norm()` stays `const rvec_t&` by design.
- Movers: none.  Short sweep 2333/2333, anchordiff 0 of 2308 at 1e-10.

The closed V-CACHED-TABLE-RETURN row, verbatim:

| **V-CACHED-TABLE-RETURN** (user 2026-12-04: *"This has been an chronic problem for me since 1988!!  What we really need is either 1) return (by value) some sort of read only (full speed, no virtual op(i,j)) view of the matrix, or 2) return a \"const Matrix<T>\" using modern move semantics."*; rejected: `shared_ptr<Matrix>` in client code) | REMAINDER (batches 1-3 DONE 2026-12-07, verbatim in `doc/Records/CleanupHistory3.md` §"V-CACHED-TABLE-RETURN batches 1-3"): the HF term's `Dynamic_HF_HT_Imp::GetMatrix` (`src/Hamiltonian/Internal/Imp/HF_HT.C:18-27`) returns a COPY of its block, not a share.  Its J/K blocks sit BY VALUE in the `std::map<Irrep,rsmat_t>` the energy pass hands to the tier-1 face `ChargeDensity::DM_ContractBlocks(const std::map<Irrep,hmat_t<T>>&)` (`src/ChargeDensity/ChargeDensity.C:462`), so a share needs that face changed.  The copy is O(n²) beside the O(n⁴) build: a SHAPE defect, not a cost.  `FIT_SF_NonOrtho::Norm()` stays `const rvec_t&` by design (a small vector) | Joint with V-BLOCKED-MATRIX (its design note's Q1, lane B 2026-12-12): `DM_ContractBlocks` takes a `tBlockedMatrix<T>` of `ReadOnly` blocks, HF stores its blocks as shares and `GetMatrix` hands one out.  **Q1 RULED yes (user 2026-12-12, "Approve the shape")**: this closes with V-BLOCKED-MATRIX step B · `src/Hamiltonian/Internal/Imp/HF_HT.C`, `src/ChargeDensity/ChargeDensity.C` |

## Lane B 2026-12-12: V-BLOCKED-MATRIX step B2 (the user's operator[] / range refinement, and the family/mesh guard)

Lane B dee4afd11.  The user (2026-12-12, approved as step B2): *"replace Insert and Replace with ReadOnly<block_t>& operator[](const
Irrep&) // const and non const versions.  Also would it help to have an iterator for looping over blocks?  What about c++ ranges,
could this whole thing be a range?"*
- The non-const `operator[]` answers a `BlockSlot` proxy, never a raw reference: assigning inserts an absent irrep (any square
  size) or rebinds a present one (same size only).  Non-square, a size change, or an irrep held in the other scalar's map THROWS.
  The const `operator[]` stays a share that throws if absent.  `Insert` and `Replace` are gone; the callers are migrated.
- The size check stays in the blocked matrix, not in `ReadOnly<T>` (controller's answer, agreed): `ReadOnly` has ~87 general uses
  that legitimately rebind to new sizes, and "square" and "one map" are blocked-matrix invariants.
- It is a `std::ranges::range` of (Irrep, ReadOnly block) pairs.  `views::keys` is `Irreps()`, `views::values` backs the norms
  and `*=`, and `views::zip` replaces the hand-written parallel loops in `SameShape`, `Tr` and `+=`/`-=`.  libc++'s `zip` and
  `enumerate` work under our `import std` module build; the canary is `StdViews.ZipEnumerateKeysValuesWorkUnderTheModuleBuild`.
  The user asked for the check (2026-12-12): *"Have lane B check enumerate under modules too.  We should start using these more as
  we add code."*
- THE FAMILY/MESH GUARD (user 2026-12-12: *"Add the family/mesh guard to lane B's B2"*; CleanCode D-IRREP-INDEX-COLLIDE):
  - It adds a new pure virtual `Symmetry::IndexSpace()`, with the controller's OK (`qchem.Symmetry` is not tier-1).
  - The spaces are per index SCHEME: "PointGroup", "Unit", "Spherical" (Yl + Ylm), "SphericalSpinor" (Ωκ + Ωκmj), and
    "Bloch N=(..) shift=(..)".
  - The first sweep caught a per-concrete split, which made 23 atom tests red: an open-shell atom mixes Yl and Ylm by design, and
    Ylm's index starts after every Yl index.
  - The matrix and the builder record the first block's space, and a write, read or `Has` of another space throws.
- Short sweep 2336/2336; anchordiff vs step B: 0 of 2307 moved.  RelChecked allTests rc 0.  Hub audit: no diff.

## Stale row closed 2026-12-13: RealComplexTerms virial nondeterminism (lane B)

The row was ALREADY FIXED by 2c58f3f57 (2026-12-08, "GPW jet walks: sum the force and virial in shell-pair order, the same bits at any thread
count"): `IntegratePotentialPullbackFolded` / `IntegratePotentialVirialFolded` folded per-thread partials under `omp critical` in ARRIVAL order;
each shell pair now fills its own slot, summed in shell-pair order after the loop.  That commit also added a 1-vs-4-worker bit-for-bit gate
to this same test.  Lane B re-checked on main dcf89be53's code: the test passes at 1, 2 and 4 threads, and 5 repeats at 2 and 3 threads give 0
failures.  The row (verbatim):

· **`RealComplexTerms.ARealTRIMGPWBlockGivesTheOneElectronAndPPForcesAndVirialsAndNamesTheRest` fails at any thread count ≥ 2** (lane B, site-partition landing (b), 2026-11-28; the same defect was filed twice before, lane B 2026-11-25 and 2026-11-27, merged here by the controller 2026-12-01; seen again by lane G's cdbatch short sweep 2026-12-01; also on main 6241269c7's binary, so not the landing).  Line 854 `EXPECT_DOUBLE_EQ(σ, Vc/Ω)` compares `Stress` (which calls `MakeVirial` AGAIN) with a first `MakeVirial`: at `QCHEM_OPENMP_THREADS=2..4` two identical calls differ by ~8 ULP (1.7e-17 on 1.6e-3), so the virial's threaded reduction is not order-fixed.  It is RUN-TO-RUN NONDETERMINISM at a FIXED thread count, not only a thread-count dependence: five runs at 2 threads printed five different sets of values (and the two calls inside one run already differ).  Serial runs are reproducible, which is why serial sweeps never see it.  Breaks the user's ruling "Our tests should tolerate changes in thread count".  Next: either make the virial reduction order-fixed (per-thread partials summed in thread order, as the site shares do) so the equality holds, or gate it at a relative 1e-14 with the reason; the first is better if other force/virial gates ever compare two calls.

## Lebedev rung row closed 2026-12-13 (lane B)

**Already answered: the "gap" was an artifact of an UNROTATED grid.**  The row came from lane B's radial-rule report
(`doc/Records/RadialRuleReport.md` §4, 2026-11-07).  That scan ran on a measurement patch (`~/Code/qchem6-runs/RadialRule/solid_scan.patch`)
with no `angRot`, so every Lebedev rule sat ALIGNED to LiF's cubic axes.  An aligned octahedral rule aliases a cubic site's own harmonics: LiF L 47
aligned reads 1.0e-4 and rotated 7.0e-6.  That is why aligned Lebedev 53 read 3.0e-5 and looked short of the target.

Lane A had already measured the ROTATED rules on 2026-11-05 (`doc/Records/OpenWork_History5.md` §"The Becke mesh's error, axis by axis", runs
`~/Code/qchem6-runs/{MnO,LiF}/lanea_*`).  Those are what production uses: `XCPolicy.C` calibration `angRot = 0.5`.  At nR 100, order 3, ε = 1e-5:

| rotated Lebedev | MnO max\|ΔH\| (angRot 0.5 / 1.1) | LiF |
|---|---|---|
| L 41 | 1.7e-5 / -- | -- |
| L 47 | 8.1e-6 / 1.3e-5 | 7.0e-6 |
| L 53 | 6.0e-6 / 5.8e-6 | 4.6e-6 |
| L 59 | 5.4e-6 / 4.1e-6 | 8.7e-6 |
| L 65 | 2.4e-6 / 1.9e-6 | -- |

The ladder's geometry gate settles LiF on 100 / Lebedev 53 rotated (angular, L 53 against L 65: 3.4e-6).  So LiF needs no rung between 53 and 65,
and 59 buys nothing over 53.  The only rung below 53 that could matter is 47 rotated: 21% fewer points on LiF (100k against 127k).  But it misses
the target on MnO at the other measured angle (1.3e-5), so with one fixed rotation it is not a safe entry rung.  It is not pursued: the ladder's
entry rung is a calibration (`XCPolicy.C`, `solid.beckeLadder`), and changing it would need new data across structures, not this row.

The row (verbatim):

| [G2] **The Lebedev table skips the rung LiF needs** (lane B 2026-11-07, radial-rule batch) | degrees 41 and 47 are built as 53 (974 directions), 59 as 65 (1454), so a ladder asking for them gets a repeat.  On LiF max\|ΔH\| is Lebedev 53 3.0e-5, 65 5.6e-6, and **GL 47 (1152 directions) 5.8e-6**, the H of Lebedev 65 with 21% fewer directions.  The GL ladder is not monotone (41: 1.8e-5, 47: 5.8e-6, 53: 1.05e-5) | add the missing Lebedev orders (41, 47, 59) and re-walk LiF's L ladder; then choose Lebedev or GL per rung from data · `src/Mesh/`, `doc/Records/RadialRuleReport.md` §4 |
## V-HAM-COMPOSE ✅ (lane G 2026-12-12, lane-g-pwcompose b5416db6c)

The row as it stood:

> | [G3] **V-HAM-COMPOSE** (user 2026-11-25: *"Why not create new hybrid Hamiltonian types: Vee_HF/Vxc_DFT and Vee_DFT/Vxc_HF?"*; *"What we want to avoid  is lots of if statements inside those Hamiltonian constructors.  Ideally they are a succinct set of easily readable Add(new XXX) calls.   I see the import list for src/Hamiltonian/Internal/Imp/Hamiltonians.C is enormous!!  So maybe we have already migrated away from simple ham constructors."*; *"So for the mixed bybrid, you can make a generic linear mixer term that mixes *any* two H terms."*; *"some cases will need special handling."*) | `Hamiltonians.C` 829 lines, 26 imports, 45 ifs: `Ham_HF` is five Adds (the model); `Ham_DFT`'s Add arguments came from inline mini-factories (`MolecularHartreeTerm` ~100 lines of route branching / XCMeshShare / fold / report): the concrete wiring had drifted into the constructors | (1) term factories per axis (Coulomb route, XC route), XCMeshShare their shared context, a pure move, bit-identical; (2) constructors = Add lists; Ham_HF/Ham_DFT presets, the hybrid corners (exact-J DFT, RI-J HF) are route choices named by their literature names in the policy row; RequiresDensityMatrix from the terms; Ham_PP too; (3) a Composite term Σ w_i T_i (weights fixed at construction; E/Fock/forces weighted sums; any-child RequiresDensityMatrix, all-child IsVirialValid; children report in own scopes) -- DFT+DFT on one mesh stays `CompositeExFunctional` (one gather), range-separated hybrids need a new erfc term.  Molecular real first; PW/DHF later.  No hub change (lane S check).  STATUS 2026-11-27: (1)+(2) on lane-s-ijdelta at 76536bd2f (landing queued); (3) BUILT on the same branch as `Mix` (`Internal/Mixed.C`), with its first client the molecular LDA hybrid (`xc.exactExchange`, OpenWork §2 "Hybrid functionals: the remainder") · lane S |

**What landed (the PW / DHF remainder).**  The molecular pieces (1)-(3) landed with lane S (76536bd2f and its landing).  The plane-wave
constructor still resolved its XC route inline (~200 lines in `Ham_PW_DFT::BuildTerms`: fit resolution, quadrature build or hand-in,
the A1 / plane-wave rho-axis refusals, LDA vs GGA sampler).  That wiring moved UNCHANGED to the new
`qchem.Hamiltonian.Internal.PWTermFactories` (twin of the molecular `TermFactories`), with a `PWTermContext` (structure, basis, Nelec,
mesh maker, symmetry, XC mesh recipe; references only, it builds nothing):
- `MakePWPPTerms(ctx, loc, nl)`: `Ven_PP_Short` + `Ven_PP_Long` + (given nl) `Ven_PP_NonLocal` -- where PAW's on-site and D_ij terms join;
- `MakePWCoulombTerm(ctx, slot)`: `Vee_Fit` on the run's one plane-wave Coulomb fit;
- `MakePWXCTerm(ctx, XCChoice, route, ...)`: the XC term with its nonlinear mesh in the `cTerm` record (a hybrid throws: no periodic exact exchange);
- `MakePWIonIonTerm(ctx, loc)`: the Zion Ewald sum.
`BuildTerms` is now `Add(new Kinetic)`, the four factory Adds and the `Hubbard_U` Add, in the old term order.  `Ham_DHF` / `Ham_DHF_1E`
were already pure Add lists: nothing to do there.  No hub change (all files under `Hamiltonian/Internal`); pybind untouched.
One visible change: the report SEQUENCE.  The Hartree fit basis is now built after the PP term ctors, inside the
"setup: hamiltonian term ctors" bucket (it used to be built before that bucket opened); the golden console traces are unchanged.

**Sweep.**  Short tier 2319/2319; `anchordiff --tol 1e-10` vs lane G's eri4sph short log: 0 moved of 2295.  RelChecked allTests rc 0.
Log `~/Code/qchem6-runs/anchors/lane-g-pwcompose_short.log`.

## V-NO-SHELL ✅ (lane G 2026-12-12, lane-g-pwcompose f394ca9cc)

The row as it stood:

> | **V-NO-SHELL** (user 2026-12-07, after asking what "shell" means in "routing works per shell, not per primitive": *"Today the one word 'shell' covers both.' right that is why I had to ask for a definition.  SO the highest priority is to get two (or three?) clear and distinct names ... If 'shell' means 2 or more different things in other codes and the literature ... then maybe we refuse to use that term at all!"*; names RULED the same day: *"yes those are exactly what I was looking for.  They are very clear to me."*) | "Shell" means at least four things (libcint: one contraction of one l on one site, all m; Pople/Gaussian "SP shell" = CP2K "set": an exponent set shared across l; atomic physics: an n shell; "closed/open shell": a spin state), and our code uses it for several at once.  The cost: the GPW collocation routed by SHELL pair (its sharpest primitives) where the grid unit is the PRIMITIVE pair, so every contracted MOLOPT pair landed on the finest level (LiCoO₂: 291,132 cubes on 60³, 18× the points; lane S 2026-12-07, fixed separately). **THE FIVE NAMES (ruled):** `Primitive` (one Gaussian r^l e^{−αr²}: grids, screening); `PrimitivePair` (product of two, p = α+β: grid level routing and collocation); `ExponentSet` (one α_k list shared by several contractions on a site: grid batching, basis files); `Contraction` (one radial function Σ c_k e^{−α_k r²}: basis files, an integral evaluator's internal batching); `LMultiplet` (the 2l+1 / Cartesian functions of one l and one radial function on one site: symmetry, angular algebra).  **A SIXTH (user 2026-12-07, *"I like 'NLManifold' it is very specific."*):** `NLManifold` (the orbitals of one (n,l) on one site, an occupation manifold: atomic configurations, Hubbard sites, shell occupations / subshell capacities).  **SEVENTH and EIGHTH (user 2026-12-07, *"Yes those names are fine."*):** `RadialSphere` (the mesh points at one radius about a site: Mesh `OnShell`, RasterPilotBall `LnShell`) and `CoordinationSphere` (the neighbours of a site at one distance: Lattice `GetDistances(NumShells)`, `SiteEnvironmentRotations`).  "Shell" is REFUSED in identifiers; "closed-/open-shell" may stay in prose only (code says `Unpolarized` / `Polarized`). | Rename campaign, mechanical, ONE concept per commit (readers, libcint glue `ShellDesc`, `ShellTrim`, symmetry `AoShell`, the lattice basis, PG_Cart `ContractedShell`, tests; ~100 files, some on the BasisSet hub: snapshot commits cite this ruling); a lint (ctest) that fails on a new identifier containing "Shell"; new code uses the five names now.  Owner lane G after the ReadOnly batches · this row |

**What landed.**  The identifiers went first (lane G 2026-12-07/08, V-NO-SHELL 5/n..15/n, `BasisShells` -> `BasisContractions`,
`GeneralContractions` -> `LContractionGroups`, `RelL` -> `RelativisticLPair`), with `scripts/audit-no-shell` as ctest `NoShellAudit`
(identifiers only, comments and strings exempt, no other exemption).  Lane S then did the PG_LibCint prose (97f859653).  f394ca9cc did
the remaining PROSE, ~1100 lines in 226 files, each "shell" read in context and named for its concept:
- LMultiplet: the AO layouts, LMultiplet pairs / quartets in the evaluators and the symmetry reps;
- Contraction: basis-file entries, the conditioning what-if (`ContractionConditioning`), core "shells" of a .bsd;
- ExponentSet: valgen's and the Gaussian94 importer's shared-exponent sets;
- NLManifold: atomic configurations ("subshell" too), Hubbard physics ("shell-averaged U" -> "manifold-averaged U");
- RadialSphere / CoordinationSphere / "image layer": the mesh radii, neighbour distances, the lattice-sum layers.
"ATOM SHELL CONVENTION" (the BlochQN degeneracy rule) reads "ATOM NLMANIFOLD CONVENTION" in all five places.  Stale code names in prose
were fixed on the way (`Shells()`, `scatterShell`, `Dshell()`, `MakeShellConditioning`, `AddShells`).  A token check confirmed no code
changed outside comments and string literals; messages that a test matches moved with the test (ForceFacade's "site-LMultiplet").
KEPT on purpose: closed-/open-shell states, the Unix shell, quoted libcint / Gaussian94 vocabulary ("SP shell", "shell header"), quoted
OpenWork row titles, the D-CONTRACTED-SHELL tag, and the data names in the remainder.

**Remainder (in the stub).**  Names that are DATA, so a rename needs an alias or a re-bank: the saved-state fingerprint keys `basis.shell*`
(the vendored states in `decks/states/` carry them), the report keys `shellPairs` / `shells` and the `"shell what-if"` run id, `valgen --shell`.

**Sweep.**  Short tier 2319/2319; `anchordiff --tol 1e-10` vs the pwcompose short log: 0 moved of 2295.  RelChecked allTests rc 0.
Log `~/Code/qchem6-runs/anchors/lane-g-noshell_short.log`.

## D9 ✅ (lane G 2026-12-12, lane-g-pwcompose 4672cb2e0 + 6baacd2f6)

The row as it stood:

> | [G6] **D9** (`KerkerPreconditioner` is split out, B3 R1.4 `02de08b2`) | ρ̃ mixer still pairs preconditioner with extrapolator inside one class (`PulayMixer` holds a `KerkerPreconditioner` and the history; `PolarizedDensityMixer` is a `tDensityMixer`).  End state: residual → per-channel preconditioner → ONE joint extrapolator | Lands WITH N3 / +U; Broyden drop-in; re-measure run 11's (ρ,m) verdict · H2 D9 |

**What landed.**  `ChargeDensity/Internal/GSpaceMixer` is THE ρ̃ mixer: one channel (unpolarized) or two (`ChannelBasis`
(ρ↑,ρ↓) / (ρ,m)), each a `KerkerPreconditioner` and the running field it owns, and ONE `FieldExtrapolator` over all of them.
- One step: per-channel residual → the extrapolator (one B summed over channels, one c) → each channel's filter on the pair it
  was handed → the presentation (`FourierMixCD`, or `PolarizedMixCD` over the channels / the rebuilt (ρ±m)/2 pair).
- Realizations: `NoExtrapolation` (= Kerker; G0 = 0 plain linear), `PulayExtrapolation(depth, start, nChannels)`.  A Broyden
  is a third realization; PAW's compensation charge would be another channel with its own filter.
- Gone: `KerkerMixer`, `PulayMixer`, `PolarizedDensityMixer`, `tFieldMixer`, `tFieldExtrapolator`, `StagedResidual`, `MixJointly`
  and the leaf casts (`History()`).  The files moved by `git mv` (KerkerMixer.C → FieldExtrapolators.C, PulayMixer.C →
  GSpaceMixer.C, PolarizedDensityMixer.C → PolarizedMixCD.C, which keeps the presentation and gains `ChannelBasis::Single`).
- N4 (pin 28) is formed by the mixer for every recipe as ρ̃_mix − ρ̃_out(latest), which is exactly `KerkerStep`'s old per-G form,
  so `KerkerStep` lost its cusp argument.
No hub change (`tDensityMixer` untouched).

**Gate.**  `MixerParity` (UTChargeDensity) keeps the pre-D9 mixers verbatim in a test-only namespace and drives both on one
trajectory (G-set growth, priming, depth pruning, the raw shadow on/off/on via a fake spectral filter, a mid-run re-seat, the
hand-off), comparing fields, raster, residual, presented density, N4 correction, α_eff, hand-off and tag EXACTLY, in all three
bases × three recipes × N4 on/off.  Mutation check: forming N4 against the extrapolated out* fails it.  It may be retired with
the controller's OK once D9 has soaked.

**Sweep.**  Short tier 2319/2319; `anchordiff --tol 1e-10` vs the noshell short log: 0 moved of 2294.  RelChecked allTests rc 0;
0 warnings.  Log `~/Code/qchem6-runs/anchors/lane-g-d9_short.log`.  The landing runs `-L "panel|periodic"` (it touches the mixers).

## Two [G4] rows closed 2026-12-15 (lane A; both DONE on main since 2026-12-03/04, never moved out)

Verified on main 1ef139204: `deck` refuses `atom.pseudopotential` / `atom.valence` / `atom.accelerator` by name (`Imp/Deck.C`); `{Molecule,Atom}Setup::AdmitAccelerator` is asked by `Resolve` and every schedule stage, FacadeMatrix `StagesStateTheirAccelerator` gates it on every kind.  The rows, verbatim:

| [G4] **Atom options: the pseudo-atom and the accelerator escape hatch join the shared keys** (lane S, 2026-11-17, from V-FACADE-PARITY P0b-2) | `RunOptions::Atom` keeps the atom's own spellings unchanged: `pseudopotential` (a bool) + `valence` where the molecule and the solid state the top-level `pp` set + `species`, and a json `accelerator` escape hatch beside the typed `AcceleratorOptions` block every other kind uses.  P0b-2 refuses the top-level `pp` / `species` for an atom rather than reading them | **DONE on lane-a-ood9** (lane A 2026-12-03; controller ruling (a)-(c) 2026-12-03): (1) THE PSEUDO-ATOM is the top-level `pp` set (+ `species` for its q), as every kind's PPs are; `atom.pseudopotential` / `atom.valence` are RETIRED (removed from `RunOptions::Atom`, refused by name in the deck reader).  The radial atom realizes an LDA set only (`kAtomPseudoAtomFunctional`): another set, an unknown one, `species` without `pp` or naming another element are REFUSED (policy `AtomPseudopotential`), never substituted.  **`charge` is the ion's REAL net charge** (q - electrons), as for a molecule and a solid; until now a pseudo-atom spelled Z minus its valence electrons.  The setup re-expresses its structure as the VALENCE ion (the molecule's `TypedPointBuilder` rule: the core Z - q joins the net charge), so every term sees what it saw before.  Safety: the meaning changes only for a pseudo-atom, and every old pseudo-atom input necessarily states a retired key: the deck refuses it by name (qchem_py goes through `deck::FromJson`), a C++ caller no longer compiles; `scfrun --q` already meant the real charge; gth2upf, ValenceBasisGen, PseudoAtomOrbital and every test now state `pp` + `species` with the real charge.  The saved-state fingerprint carries no charge (`electrons.Nelec`, `pp.valence`, `structure.Z` / positions: unchanged), the GUI's atom writer is all-electron only.  `AtomOptions` names `pp` in its KindDefaults row (all-electron).  (2) THE ACCELERATOR HATCH `atom.accelerator` is RETIRED (refused by name in the deck reader, removed from `RunOptions::Atom`; `ApplyAcceleratorKnobs` deleted): an atom's knobs are the typed `acceleratorOptions` every kind reads, which the deck already handed it; `scfrun` builds the typed block from its flags.  Decks touched: none (no repo deck states the retired keys).  Short sweep 2099/2099 on main 8efd6c5fe, 0 moved of 2073 (anchordiff vs LastTest.short.land-a-ood8, the landing sweep of that main); RelChecked allTests rc 0; 0 qchem warnings.  Gates `AtomSetup.ThePseudoAtomKeysTheSeedLibraryAtItsValence`, `AtomSetup.APseudoAtomTheRadialAtomCannotRealizeIsRefusedByName`, `Deck.*` (the retired keys refused) · `src/Calculation/{RunOptions.C, Imp/AtomSetup.C, Imp/Deck.C}`, `CLIapps/scfrun.C` |

| [G4][G7] **Per-stage accelerator on a molecule or an atom** (lane S, 2026-11-18, from V-FACADE-PARITY P4) | A molecule's or an atom's schedule runs every stage on the accelerator and recipe its SETUP admitted, because the admission's refusals (`MolecularAcceleratorType`: Null refused; `RefuseGradientConsumers` at xc.rho exact) ran on those.  A stage naming another is REFUSED (policy `StageAccelerator`), never run on an unvetted type.  The solid already changes accelerator per stage (anneal on DIIS, finish on GDM) | **DONE on lane-a-ood10** (lane A 2026-12-04, 14d529492 + 957e0657c; short sweep on main af96abb44 2104/2104, 0 movers vs land-b-policyrows): ONE admission door per kind, `MoleculeSetup::AdmitAccelerator` / `AtomSetup::AdmitAccelerator` (Null refused, policy `AcceleratorType`; a gradient consumer on a route whose H is not dE/dD refused, pin 32), asked by `Resolve` and by every schedule stage (`EnterStage`; `Auto` = the setup's).  The graph is built on the stage's type (`itsAccelType`), and a first stage on another type than `Prepare` built on rebuilds from the SAME start: the seed, or the restored state, now kept until the graph iterates (`itsGraphStart`), so a restart stays an exact resume.  The recipe check stays (`AdmitStageRecipe`, policy `StageRecipe`; policy `StageAccelerator` is gone).  Gate: FacadeMatrix `StagesStateTheirAccelerator` on every kind (DIIS -> GDM builds exactly those; a first-stage Ladder replaces Prepare's DIIS graph and lands within 1e-6; a restored first stage on the Ladder is an exact resume; a Null stage is refused as a value).  Found on the way, two OpenWork rows: GDM from a molecule's SAD seed builds a broken first iterate (3D, not this change), and the solid's restored first stage on another accelerator re-seeds (3H, its own known-red test in `QCHEM_KNOWNRED_SHORT`) · `src/Calculation/Imp/{Molecule,Atom}Calculation.C`, `Imp/{Molecule,Atom}Setup.C` |

## D-WARNINGS, D-BUILD-BLAST, anchordiff-every-run ✅ (lane G 2026-12-15, lane-g-next; debt burn-down)

Three build / tooling rows closed together.  Their full row text, verbatim:

| [G9] **D-WARNINGS** (user 2026-10-25) | **The build enables NO warning flags** -- no `-Wall`/`-Wextra` anywhere in the CMake tree, so we get clang's defaults only.  Found by a dangling reference that cost a debugging round (PW-3 unit test, 2026-10-25): `const UnitCell& Bc = lat.Reciprocal().GetCell();` -- `Lattice_3D::Reciprocal()` returns BY VALUE, `ReciprocalLattice::GetCell()` returns a reference into it, the temporary dies at the semicolon.  Even `-Wall` does not catch that shape: clang flags it (`-Wdangling`, on by default) only when the accessor is `[[clang::lifetimebound]]`, and no reference-returning `Get...()` here carries it -- and CLAUDE.md makes "`Get` returns a REFERENCE" the house convention, so the shape is everywhere | **STEPS (1) AND THE FLAG SET DONE (lane G 2026-12-03, lane-g-warnings; user rulings: the proposed set, and -Woverloaded-virtual "(i) silence it with a comment and fix the 6 outliers"): the root CMakeLists adds `-Wall -Wextra -Wno-missing-designated-field-initializers -Wno-missing-field-initializers -Wno-unused-parameter -Wno-overloaded-virtual` (no -Werror; the reasons at the flag line); the cleanup left 0 warnings in qchem code in Release AND RelChecked (2 third-party: Blaze `pstrf.h`, nanobind `nb_attr.h`); -Wsign-compare caught a REAL bug on its first run (the B-spline l > 3 boundary-drop loop wrapped to SIZE_MAX and aborted; fixed so g shells work, gated).  STEP (2) FIRST PASS DONE (lane G 2026-12-04, lane-g-lifetime): `[[clang::lifetimebound]]` on the 94 INLINE accessors outside the hubs whose body returns a member of `*this` (`{return itsX;}` / `{return *itsX;}`; ReciprocalLattice::GetCell among them).  The build found NO existing dangling temporary (0 warnings); a planted `lat.Reciprocal().GetCell()` now warns `-Wdangling`.  STEP (2b) DONE (lane G 2026-12-04, lane-g-lifetime2): the ~174 Imp-bodied reference-returning declarations each read against its body; 51 return into `*this` (a member, a member's element, or a cache this object owns: GaussianRF GetH1, the Fit_IBS Repulsion/InvOverlap/InvRepulsion/Norm, GPW_Evaluator::Ladder, Mesh::Points, the Atom/Molecule/SolidCalculation accessors, the DensitySampler Rho/FieldProjection/FunctionIntegrals, tIrrepWF FillOrbitals, ...) and carry the attribute; the rest return a static table, an argument or an external object and must NOT (named exclusions: GPW_Evaluator::ImageSource returns the external orbital's `Instance()`, both ProofSpinDensity can return the static `TheZeroField()`).  0 warnings Release and RelChecked, no dangling temporary found.  STEP (2c) DONE (lane G 2026-12-04; user rulings, case by case: "A yes, B yes, C yes, D agree", E "leave GetSite and Sites() as they are" with a comment; and "amend the rule so small value types return by value"): lifetimebound on the Fit_IBS cached tables, Orbital_1E_IBS::Kinetic and the Hamiltonian/contract-client GetMatrix/GetEMatrix faces; tHamiltonianAt::ID() by value; Representation's private caches left; the non-const Structure::GetSite carries the user's note (only MoveSites and AddNetCharges use it; removable).  The small-value amendment (lane-g-byvalue): 15 accessors of CellGeometry, Matrix3D, SymOp, rvec3_t, ivec3_t and MeshParams return by value.  The cached LARGE tables' real fix is OOD-SOLID V-CACHED-TABLE-RETURN.  REMAINDER: step (3) -Werror if the user asks.  ** **STEP (1) DONE (lane G 2026-12-03, throwaway clang 23 `-Wall -Wextra` tree, deleted; full table: side-session-notes `laneG-warnings-count.md`):** 1335 warning lines = ≈180 unique sites (a module interface's warning repeats per importing TU); third-party only 2 (Blaze is already a system header). Proposed set: `-Wall -Wextra -Wno-missing-designated-field-initializers -Wno-missing-field-initializers -Wno-unused-parameter` (the first two fight the house `{.why=…}` designated-init idiom: 113 of the 180 sites), leaving ≈60 src + ≈25 test sites: dead code / sign-compare / range-loop copies / 2 harmless reorder-ctor (one mechanical commit) and 14 `-Woverloaded-virtual` sites, mostly Hamiltonian terms' `<dcmplx>` overrides hiding a sibling overload (a lookup trap for a caller holding the DERIVED type, not a dispatch bug; `using Base::X;`, hub-audit checked).  NDEBUG note: assert-only members (`PrimitiveStore::Use`) read as unused in Release.  The user picks the set; (1) a throwaway `-Wall -Wextra` build in a scratch build dir to COUNT warnings by category before choosing the set (expect noise from blaze/gtest headers: those go behind `SYSTEM` includes, not `-Wno-`); (2) `[[clang::lifetimebound]]` on every member accessor that returns a reference into `*this` (`GetCell`, the cached `GetXxx()` family) -- one mechanical commit, then the build itself finds the other temporaries; (3) only then consider `-Werror` for the qchem TUs · `CMakeLists.txt` (CMAKE_CXX_FLAGS_<CONFIG>), `src/Structure/Lattice_3D/ReciprocalLattice.C` |

| [G9] **D-BUILD-BLAST** (user 2026-11-17: "our builds should not be that big because we are working hard at stabilizing interfaces ... Often [large builds] will be caused by stale imports rather than OOD design flaws") | No instrument flags a surprisingly large rebuild.  The import graph is already on disk: CMake's module scan writes one `*.ddi` (P1689 json: provides / requires) per TU, 833 TUs and 367 modules in build/Release.  A first pass over them (controller, 2026-11-17) gives each interface's BLAST RADIUS (the TUs a change to it rebuilds, transitively through importing interfaces).  The leaf utilities sit at ~88% (Types, Vector3D, Constants: expected).  Suspicious: `qchem.FFT` 510 TUs (61%) because `qchem.Mesh` imports `qchem.PointSampling`, which imports `qchem.NUFFT` -> FFT (does a mesh face need an FFT?); `qchem.BasisSet.Internal.{Cache2,Cache3,Cache4,ERI4,PrimitiveStore}` ~400-413 TUs each (an `.Internal.` module reaching half the tree means it is imported by a widely imported INTERFACE, the re-export rule's concern) | (1) `scripts/import-blast`: per module, direct + transitive importers from the `.ddi` files; `--diff A..B` predicts a commit's rebuild from the interface units it touches; `--top N`.  (2) Each landing records `ninja -n` edge counts beside its sweep (controller's script), so a big rebuild is visible next to the commit that caused it.  (3) Stale imports: for each `import X;` in a TU, check whether any name X exports appears in the TU (heuristic, nightly; a removal still needs the RelChecked build, CLAUDE.md's assert-only-import trap).  (4) FUNCTION BODIES IN INTERFACE UNITS (user 2026-11-17: "agents tend to put function definitions in the main module declaration file.  This is very convenient while the code is stabilizing.  But it triggers unnecessary recompiles.  Eventually those function defs should moved to a corresponding Imp/XXX.C TU"): editing a body in an interface rewrites its BMI and rebuilds every importer.  Rank by blast x non-template bodies (controller heuristic, 2026-11-17; templates and constexpr must stay): Structure 466 x 20, PositionJet 382 x 19, Mesh 504 x 10, OccupationPolicy 99 x 44, ChargeDensity 224 x 17, Hamiltonian 156 x 24, PairProjection 406 x 9, Iterators 279 x 13, SlotMap 382 x 8, Outcome 428 x 7.  Move bodies once an interface has settled; for a tier-1 hub (ChargeDensity, Hamiltonian, Symmetry.Representation) moving a body changes no exported declaration, but check `HubInterfaceAudit` stays green.  Then work the list: FFT under Mesh first, then the BasisSet `.Internal.` fan-in, then (4) by rank.  **Lane B 2026-11-18:** (1) `scripts/import-blast` built (lane-b 3a0c629d2): `--diff` predicted the main merge feb17ccc6 at 313 TU compiles and ninja compiled the same 313 (it replaces a `ninja -n` count, which a CMake re-run blinds); (3) `scripts/stale-imports` built: 87 suspects, 86 confirmed by the compiler (`--verify`), none removed yet (RelChecked first).  The FFT suspect = `src/Math/PointSampling.C` carries its NUFFT/raster samplers in the interface unit: moving that tail to `Imp/` (approved, item 4) cuts FFT 514 -> 5.  **The BasisSet `.Internal.` fan-in:** ✅ D-BASISCACHE-FANIN (its row below; H3).  **Lane B 2026-11-18, later:** the PointSampling tail moved (f04412464): FFT 490 -> 6, NUFFT 488 -> 2, predicted 488 compiles = 488 built.  Item (4) in its allowed scope (ceebb8f28): Structure and Mesh bodies moved to `Imp/` (Mesh's per-point accessors and the Enzyme leaf `BeckeCutoff` stay inline BY DESIGN: no LTO); Outcome, Iterators, SlotMap, PositionJet and PairProjection are class templates, so there was nothing to move.  0 anchor movers.  **Landed on main as 2f73d49b (2026-11-18, 0 movers):** 77 stale imports removed (10020ace2, each confirmed by the compiler, RelChecked green) and D-BASISCACHE-FANIN (row above, ✅).  **Lane H 3054a8ccd (2026-11-20):** the 9 deferred stale imports plus 3 new ones removed (compiler-confirmed, RelChecked green, 0 movers); `stale-imports` now flags only A_Pool.C's needed Blaze.  (4) for OccupationPolicy / ChargeDensity / Hamiltonian DONE (lane G 2026-12-04, lane-g-bodies): OccupationPolicy's non-template bodies (OccupationState's ledger one-liners, the occupancy rules' Apply/kT/LevelWidth/RequiresResolvedGap and ctors, MOMRanking::CaptureIfDue beside its explicitly instantiated Apply) moved to `Imp/OccupationPolicy.C`, 0 movers.  ChargeDensity and Hamiltonian need nothing: their interface bodies are templates (stay by the rule) or empty virtual dtors and one-line Lineage/DensityID members; `NextDensityVersion` stays `inline` (its function-local atomic is the one counter, and the hub snapshot records the `inline`).  The row's (1)-(4) are all done  **Lane B 2026-12-12 (sprint list #5, controller go):** MEASURED on main's last 60 days (first-parent), cost = blast x edits to the interface unit: ~314k interface-driven compiles, ~5k/day; top Mesh 11.4k, Structure 10.2k, UnitCell 7.5k, Hamiltonian.Factory 6.6k, DensitySampler 6.2k, GPW_Evaluator 5.8k, Reporting 5.7k.  BODIES ARE NOT THE LEVER: classifying each edit's changed lines, only GPW_IBS (15 of 36 edits) and Mesh (3 of 22) had body-only edits; every other top interface's edits change declarations, and Structure / Mesh / UnitCell's are deliberate redesigns (V-STRUCTURE-ISP, Group face, V-MESH-FACTORY) and tree-wide sweeps.  THE LEVER IS FAN-IN, cut on two edges: P2 (064202e51) `CellImages` in its own module, so Lattice.BasisSet stops re-exporting the concrete GPW_IBS (GPW_IBS 132 -> 20, GPW_Evaluator 134 -> 22, LatticeSum1E 173 -> 63); P1 (dfcf228fb) `qchem.Hamiltonian.Model` (the model vocabulary and its admission rules) and `qchem.Hamiltonian.XCQuadrature` (the hand-in records MoleculeCalculation holds) split out of Factory (Factory 154 -> 37, DensitySampler 182 -> 74, Mesh.Maker 219 -> 183, Pseudopotential.Set 159 -> 117); ~20k fewer compiles per 60 days at today's edit rates, 0 anchor movers.  `ninja -n` (and ninja's [x/N]) is a CEILING with modules: it cannot load a dyndep file it would regenerate.  qchem.SCFState's "941 steps" was one; touched and built for real it is 90 compiles + 13 links in 219 s at -j4 (`ninja -n` said 213), and import-blast --diff predicted the Cache3 comment edit's 255 compiles exactly.  So item (2) should record COMPILES from `import-blast --diff`, not `ninja -n` steps.  WORKING NOTE (a trial compile of an interface unit): the compile command from the compdb writes the REAL depfile (-MF) and, through the modmap's -fmodule-output, the REAL BMI, which clang deletes on an error (lane B 2026-12-12 lost Factory's BMI that way: a 133-compile repair).  Copy the modmap and redirect -MF and -fmodule-output into scratch, or make the trial on the branch |

| [G9] **`scripts/anchordiff` compares only a test's LAST energy** (REMAINDER, lane B, 2026-11-04; the iteration blind spot closed in `042e06d3`) | a multi-run test (a session, a solid with stages) reports its last printed energy, so an earlier run's energy can move unseen; its iteration moves do show.  Measured once by hand: 481 runs on `73e92020` | compare every run's final row, if a batch ever needs it; check first that the added lines are not noise · `scripts/anchordiff` |

**D-WARNINGS: closed.**  Steps (1), (2), (2b), (2c) landed 2026-12-03/04 (above).  Every landing since builds with 0 warnings in
Release AND RelChecked (`land88.summary`: `Release rc=0 warnings: 0`, `RelChecked rc=0 warnings: 0`), and the landing summary
already prints that count, so a new warning is seen the day it lands.  The row's step (3), `-Werror`, was always "if the user
asks": it goes to the controller as a question for the user, not a tracker row.

**D-BUILD-BLAST: closed.**  (1) `scripts/import-blast`, (3) `scripts/stale-imports`, (4) bodies out of the ranked interfaces,
and the 2026-12-12 fan-in cuts all landed (above).  Item (2) is the controller's landing summary, outside the repo; it should
record `scripts/import-blast -C build/Release --diff <before>..<after>`'s PREDICTED line (COMPILES, not `ninja -n` steps, per lane
B's 2026-12-12 note).  Checked on land87: `f563b28a1..e9c84c4f3: ... PREDICTED: 9 TU compiles of 1019`.  Handed to the controller.

**anchordiff: every run.**  `scripts/anchordiff` now keeps EVERY printed `Etot` (and, for a test that prints none, each SCF run's
final trace row, a run ending where the trace's iteration number stops rising) and compares them run by run.  The reported dE
is the largest move over the runs, and a changed run COUNT is a mover.  202 short-tier tests print more than one energy (up to
39; land88).  Noise check, old script vs new on banked short logs:

| pair | old movers | new movers | same tests? |
|---|---|---|---|
| land87 → land88 | 0 | 0 | yes |
| land80 → land85 | 5 | 5 | yes; 2 dE grow (relax step −1.200e-05 → −1.206e-05, SolidSession +1.51e-06 → +2.11e-06) |
| land70 → land88 | 5 | 5 | yes; same 2 |
| land60 → land70 | 180 | 180 | yes; `Molecule_RunControlStopsAndSaves` 0 → −0.26 Ha (its stopped run, 14 → 10 iterations, already a mover) |

So no new noise: the same tests move, and an earlier run's larger move is now the one reported.
## [G4] Deck: Run / Vet / View for a molecule or an atom ✅ (closed 2026-12-15, lane A; controller ruling (a) the same day)

Of its REMAINDER: the `coulomb` route IS a shared deck key (checked on main 66957e43c: `Imp/Deck.C` reads `coulomb.route` / `fit` / `auxBasis` / `solver` for any kind, an atom refusing `auxBasis` and a solid any of it, policy ForeignOption) -- stale; folding `deck::Build` into `deck::Prepare` changes the GUI binding's door (`pybind/qchem_py.cpp`, `pybind/qcb_api.h` bind `deck::Build`), so it moved to OpenWork §3H as lane G's row.  The row, verbatim:

| [G4] **Deck: Run / Vet / View for a molecule or an atom** (lane S, 2026-11-17, from V-FACADE-PARITY P0c) | P0c taught the deck to READ, WRITE and PREPARE a molecule (`molecules.json`) and an atom (a one-atom entry): `deck::KindOf`, `deck::Prepare`.  Still cell-only: `deck::Run` (so `rundeck` and the revision record), `Vet` (`--check`), `View`, `MakeBasisShells`, which all go through the solid's `Resolve` and refuse a molecule naming this row.  Also not yet deck keys: the molecule's `coulomb` route (`CoulombRoute`), and the accelerator TYPE for a molecule or an atom (the deck's `accelerator` / stage `accelerator` are the solid's enum; the molecule names its type in `AcceleratorOptions::type`, the atom in its json hatch), so a molecule or atom deck runs its kind's default accelerator with the stated knobs | **DONE on lane-a-ood11** (lane A 2026-12-04, 5704b96c1; short sweep on main 191735698 2113/2113, 0 movers vs land-batch-1204c; framework review: the shared notes' laneA-ood11-deck-run-review.md -- the framework held, no hub change; the deck function was the monolith): `deck::Run` keeps ONE kind-neutral skeleton (record, revision, state names, schedule, run control, verdict) and switches on `KindOf` at its top: the cell's prepare and postSCF unchanged; a molecule's or an atom's `Admit` + `Prepare` / `PrepareRestart`, a refusal filed in the record, `results` with the verdict and energy, the molecule's basis file + checksum in the provenance.  `View` takes every kind; `Vet` refuses what Run would; `MakeBasisShells` refuses a molecule or an atom by name (a cell's analysis).  A postSCF action on a molecule or atom is refused PER ACTION before anything is claimed, "not yet" or "a cell's" (OpenWork "Molecule and atom postSCF actions in the deck").  Gates: `UTCalculation Deck.AMolecule*` / `Deck.AnAtomDeck*` (deck == facade bit for bit; a DIIS -> GDM schedule saved, a stem restart at the answer, its View exact; refusals leave no record).  **(a) DONE on lane-a-ood12** (lane A 2026-12-04, a7ea69d62; short sweep 2114/2114, 0 movers of its own: the one mover vs land-g-hub-s-ratio, MeshPilot, is main's Becke ratio and reads 0 after the merge): every kind's run summary (`results.run`, rundeck's `RUN` line: setup / SCF walls, iterations, peak RSS; a molecule's mesh, pilot rounds, E_ee), a molecule's postSCF `coulombAudit` (default reference Exact), q2probe RETIRED (its one mode `q2probe <deck> [--audit]` = `rundeck <deck>` + `coulombAudit`; lane S confirmed no user).  REMAINDER: the `coulomb` route as a shared deck key; `Build` (the GUI's solid door) folding into `Prepare` · `src/Calculation/Imp/Deck.C` |


## Console tables: tabulate's global locale ✅ (lane G 2026-12-15, lane-g-tabulate 08e754348)

The row, verbatim:

| **Console tables: tabulate's width probe sets the GLOBAL locale** (lane G 2026-12-01; REMAINDER of the console-tables row, whose byte-count half is ✅ → H3 §"CONSOLE-WIDTH") | every console table now measures DISPLAY width under the stated `kConsoleWidthLocale` (qchem.Strings), and tabulate's `get_wcswidth` does it by swapping `std::locale::global` around every cell: process-global, so a table printed while another thread formats text (a GUI back end, a threaded report) can race it.  glibc has no `wcswidth_l`, so no contained fix exists inside tabulate's API | patch the pinned tabulate (cmake/Dependencies.cmake) to measure with a code-point width function and no global locale, or render our tables ourselves · lane G, when sequenced.  ALSO A COST (lane S 2026-12-05, the molecular cost census, bucket `report: console table render`): a locale built per cell (302 `newlocale` in one H₂O HF run) is **0.7 s, 86-90% of a sub-second H₂O HF or B atom run**, and ~2 s (2-11%) of the CH₄, H₂O LDA and SF₆ runs.  It dominates every fast molecular test.  COST CUT (lane S 2026-12-11, `MeasureDisplayWidth`): the probe now runs on the UTF-8 cells only (NaF's bucket 1.61 -> 0.35 s); the global swap, and so the race, remains on those cells |

**Fix (the row's first option, as a contained override rather than a fork).**  `cmake/tabulate-override/tabulate/utf8.hpp` replaces
tabulate's one width header: the same `get_sequence_length`, measured from the UTF-8 code points alone (0 for a combining mark or a
zero-width format character, 2 for East Asian wide / fullwidth and emoji, 1 otherwise; invalid UTF-8 or a control character takes
tabulate's own fallback, as wcswidth's -1 did).  No locale is read or set, so a table has no process-global side effect and its bytes
cannot depend on the environment.  `QCHEM_TABULATE_INCLUDE` lists the override BEFORE tabulate's include dir, so tabulate's own
`#include <tabulate/utf8.hpp>` resolves to it; `cmake/Dependencies.cmake` STOPS configure if the tabulate pin moves, until the
override is re-read against the new pin.  `kConsoleWidthLocale` is gone; `MeasureDisplayWidth` keeps its ASCII shortcut; the cost
census bucket is now `report: console table render (tabulate)`.  A fork (JanReimers/tabulate, like blaze and libxc) would carry the
same file; it is not needed while the override is one header.

**Gates.**  UTCommon `ConsoleWidth.DisplayWidthCountsColumnsNotBytes` (Greek, sub/superscripts, arrows, a combining accent, CJK,
invalid and truncated UTF-8, a control character) and `ConsoleWidth.ATableIsAlignedUnderThePOSIXLocaleAndLeavesTheLocaleAlone`;
`SCFTrace.GoldenTracesUnderThePOSIXLocale` and the golden traces still pin the console bytes.  Release and RelChecked: 0 warnings.

**D-WARNINGS step 3 (-Werror) done (lane G 2026-12-15, lane-g-werror; user 2026-12-15: "yes that is fine.  I suspect that if we
simply disagree with a certain warning, we can just disable it.").**  The root CMakeLists adds `-Werror` (C++ only) to the directory
options for exactly `src/`, `IntegrationTests/` and `CLIapps/`, then removes it: googletest / libxc / libcint (added earlier), the
header-only pins (system headers) and `pybind/` (nanobind's sources, added later) never see it -- checked in the generated commands
(UTCommon, rundeck, ITMain carry it; gtest-all and qchem_py's TUs do not).  A warning we disagree with is turned off BY NAME in THE
WARNING SET (the one place, with its reason), never a source pragma.  `-DQCHEM_WERROR=OFF` is the escape for a user on a compiler
whose new warnings we have not seen.  Proof: a full Release and RelChecked rebuild under it (READY 6).


## Stale row closed 2026-12-15: D-XCROUTES-GROWTH (lane G, the CleanCode burn-down)

The row, verbatim:

| [G1] **D-XCROUTES-GROWTH** (found 2026-10-05; console half DONE 2026-10-23/24) | `scf ▸ xcRhoRoutes` re-rendered its whole growing route list on every Fock build.  DONE: the console shows it only at `Detail::Verbose` (`d3a87097`), and the per-iteration answer is now the trace column **`XC ρ`** (pin 28 audit, 2026-10-24: DM / cusp / DMsrc / shadow / fitted, `fitted!` after iteration 1 = a violation; `ChargeBreakdown::xcRho` from the XC term's latest V_xc build via `DensitySampler::RhoSource()`).  REMAINDER: the json still appends the sequence on every route CHANGE (unbounded on a long Kerker run) | record the routes as a SET with run-length counts (the two `GPW_Si.Γ_Becke_Imp_Kerker{,_FitXC}_CP2K`-family gates only need "which routes were exercised"); or retire it for the per-iteration `xcRho` in the json trace · `src/ChargeDensity/Internal/Imp/DensitySampler_Singles.C` |

**Already done by 92a4e71f4** (D-EMITAT-LOOP (b), lane B): the run-long `scf.xcRhoRoutes` sequence was deleted with EmitAt; the
iteration row carries each iterate's `xcRho` label and the facade files the last one.  `CalculationFacade` asserts the sequence is gone
(`EXPECT_FALSE(FindKey(*filed, "xcRhoRoutes"))`), and `DensitySampler::NoteRoute`'s comment records the change.  The row's remainder
(an unbounded json sequence) no longer exists.  No code change.


## Row closed 2026-12-15: ninja and the umbrella module's importer (lane G, the CleanCode burn-down)

The row, verbatim:

· [G9] **ninja does not rebuild an importer of the umbrella module `qchem` when a module it re-exports changes** (lane B 2026-11-08).  `MoleculeCalculation` grew members; `allTests` rebuilt `qchem.pcm` (src/Umbrella) but not `IntegrationTests/M_Umbrella.C.o`, its only importer (object 00:05, umbrella BMI 00:24), so `M_Umbrella.FrontDoorViaUmbrella` built the facade on the stack at the OLD size and SEGFAULTED in the sweep.  Touching the file fixed it.  A layout change through the umbrella is a silent stale object: the test then reads as a code crash.  Next action: check the dyndep / `.ddi` entries of an umbrella importer against `qcUmbrella`'s BMI (`reference_ninja_dyndep_recovery` memory has the ladder); until fixed, touch `IntegrationTests/M_Umbrella.C` after an exported class's layout changes.

**Not reproducible on today's toolchain, and the mechanism is verified.**  Probe (lane-g-ninja tree, reverted): an exported constant
added to `qchem.PeriodicTable` (re-exported by the umbrella `qchem`), then `ninja -d explain IntegrationTests/.../M_Umbrella.C.o`.  ninja
rebuilt PeriodicTable's BMI, its importers up the chain, the umbrella (`qchem.pcm` "is dirty") and then `M_Umbrella.C.o`; the umbrella BMI's
md5 CHANGED (afa140a7… -> 93c68c93…).  With FULL BMIs (`-fno-modules-reduced-bmi`, the clang 23 switch of 2026-11-24, after this row's
2026-11-08 sighting) a module's BMI records its dependencies' signatures, so an umbrella of only `export import` lines is rewritten when a
re-exported module changes, and its importer's dyndep input (the umbrella BMI; CMake lists only DIRECT imports there, `restat = 1`) is newer.
The row's precondition, a byte-identical umbrella BMI, does not arise now.

**A narrower hazard found on the way (kept here; a CLAUDE.md line proposed to the controller):** after an interface unit FAILS to compile,
clang deletes its BMI, and a later `ninja <one object>` downstream of it (here `M_Umbrella.C.o`, or the umbrella's `qchem.pcm`) answers
"no work to do" while the BMI is missing and the source still broken.  An EXECUTABLE target sees it (`ninja -n IntegrationTests/ITMain`,
`UTCommon`, `allTests` all re-run the failed compile).  So after a failed build, rebuild an executable or `allTests`, never a single object.


## D-MUTABLE-STATICS ✅ (lane G 2026-12-15, the CleanCode burn-down; closed on a re-scan)

The row, verbatim:

| D-MUTABLE-STATICS (user 2026-11-22: *"a static bool use of static variables requires careful justification"*; CLAUDE.md Memory & ownership) | REMAINDER after lane B 78e621788 (the audit's 34 sites: constexpr / removed / justified / four caches guarded, H3 §"D-MUTABLE-STATICS"): (a) `Structure/Imp/MeshFactory.C` `static bool warned` (warn-once, lane H's file); (b) ✅ IrrepCD `prevU` / `nWarned` (lane B f800a7093, H3); (c) ✅ `Diagnostics::Scoped` KEPT by the user's ruling 2026-11-23 (diagnostics never change a number), justified at `Overrides()`; (d) RunPolicy: its own row below | (a) after lane H's step 4/5 lands: move it into its owner (a warn-once rides the run report's policy scope, or warns per owner object as IrrepCD's canary now does), 0 movers · H3 §"D-MUTABLE-STATICS" |

**Every remainder had already closed.**  (a) MeshFactory's warn-once `static bool warned` was deleted by c85c12f51 (2026-11-29, the
site-adapted NNLS work); (b) and (c) were ✅ on the row; (d) D-MUTABLE-STATICS-RUNPOLICY closed with the retire step (H3 above).

**Re-scan of src/ and CLIapps/ (non-test TUs), every `static` / `static thread_local` object that is not const/constexpr:**
- caches of pure functions of fixed inputs, each mutex-guarded and justified at the declaration: PointSampling's bound cache,
  PseudoAtomOrbital's pseudo-atom cache, AtomicDensity's data-file cache, StructureData's two data-file caches (one keyed by mtime);
- monotonic ID counters: `NextDensityVersion`'s `theClock`, `InstanceToken`'s `theSerial`;
- `Environment`'s `std::once_flag`, Diagnostics' table (`Diagnostics::Scoped` kept by the user's 2026-11-23 ruling);
- PG_Cart_MnD's `static thread_local` per-thread SCRATCH (wrap index tables, a MomentCube), each rewritten before every use and
  commented as such: no state survives a call and no thread shares it, so none of the listed hazards (leak between runs, race,
  routing around an interface) applies.  Not on CLAUDE.md's acceptable list by name; a candidate line for it if the controller wants one.
No warn-once flags, knobs, test overrides or previous-iteration state remain.  No code change.

## G4 common Setup ✅ (lane A seams 2026-12-03; remainder lane A's patch, compiled in lane B 2026-12-15, 5f53d9ff7)

The row as it stood:

> | [G4] **The common `Setup`: what P1 left to each kind** (lane S, 2026-11-17, from V-FACADE-PARITY P1) | P1 put the shared decisions on ONE base (`qchem.Setup`: opts resolved in place, acc + accParams, accelerator, pp, structure, Ne / nUp / nDown, seedKey, xcMesh, imposed, spins) and gave the atom its `AtomSetup`.  Three seams stay per kind: (1) the ATOM's configuration is still built and judged by `AtomCalculation` (policy AtomConfiguration throws from Prepare, not from `AtomSetup::Admit`, and the atom's `nUp` / `nDown` stay 0 on its setup); (2) the atom's pseudo-atom is the `atom` block's GTH-LDA at `valence`, not a `PseudopotentialSet` in `Setup::pp`; (3) the accelerator TYPE has two homes: the solid's top-level `RunOptions::accelerator` (enum, `Auto` per stage) and the molecule's / atom's `AcceleratorOptions::type` (a name) -- P1 made each kind REFUSE the other's (the solid now refuses a stated block type it used to ignore).  Also: the solid writes its resolved count to both `opts.Nelec` and `Setup::Ne` | **(1) DONE on lane-a-ood6** (lane A 2026-12-03): the configuration policy (AtomConfiguration) moved verbatim from `AtomCalculation`'s constructor into `AtomSetup::Resolve`; the setup holds it (`AtomSetup::ec`, `shared_ptr<const ElectronConfiguration>`, borrowed by the calculation), so `Admit` returns a configuration that cannot run as a `SetupRefusal` before any calculation is built, and `nUp` / `nDown` are its spin channels (0 for a j-coupled Dirac one).  Short sweep 2087/2087 on main 723419afe, 0 moved of 2063 (anchordiff vs LastTest.short.land-batch-1203b).  Gates `AtomConfiguration.*`.  **(2) DONE on lane-a-ood7** (lane A 2026-12-03): a pseudo-atom's `Setup::pp` is `kAtomPseudoAtomSet` ("gth-lda-valence") with its element at the stated valence; the seed key, the PP / functional match (the set overload of `PPFunctionalChecks`), the pseudo-atom's Hamiltonian and the fingerprint's `pp.valence` read it.  The atom block's `pseudopotential` + `valence` keys stay (the "Atom options" row retires them).  Short sweep 2087/2087, 0 moved of 2063 (anchordiff vs the seam (1) sweep).  Gate `AtomSetup.ThePseudoAtomKeysTheSeedLibraryAtItsValence`.  **(3) DONE on lane-a-ood8** (lane A 2026-12-03): the TYPE's one home, `RunOptions::accelerator` (the deck's top-level `accelerator`), was already every kind's since V-FACADE-PARITY P2 (390e64b0b, 2026-11-18); the one second home left was the atom block's json escape hatch, whose `type` key (and its `directmin` alias) is now RETIRED, refused by name (policy `AcceleratorType`, the message naming the new home; `directmin` = `accelerator` GDM with the knob `EngageBelowFD` 1e10, the same two gates).  Callers moved: `ValenceBasisGen` (its `accelerator` name through `AcceleratorTypeByName`), `scfrun --accel` (directmin mapped as above).  Decks touched: none (no repo deck, and not the GUI's writer, states `atom.accelerator.type`).  Short sweep 2095/2095 on main 41779c269, 0 moved of 2070 (anchordiff vs LastTest.short.land-g-warnings); 0 qchem warnings under -Wall -Wextra; RelChecked allTests rc 0 on the branch before that merge.  Gate `AtomSetup.TheAcceleratorTypeHasOneHomeAndTheHatchNoLongerNamesOne`.  REMAINDER: the solid writes its resolved count to both `opts.Nelec` and `Setup::Ne` (SolidSetup: lane S's); the hatch's KNOB keys and the pseudo-atom bool are the "Atom options" row · `src/Calculation/Setup.C`, `AtomSetup.C` |

**What closed it.**  The remainder, "the solid writes its resolved count to both `opts.Nelec` and `Setup::Ne`", is gone: lane A's
`laneA-g4-setup-Ne.patch` (shared notes), applied and compiled in lane B's V-CALC-IMP step C.  `SolidSetup::Resolve` writes the
resolved count only to `Setup::Ne` (a stated `opts.Nelec` other than the derived count is still refused); `opts.Nelec` stays as
stated, 0 = derive.  `SolidCalculation` reads `setup->Ne` at its three Factory calls and `EmitRunBanner` takes `Ne` as a parameter.
Visible effect: a direct facade caller's setup record shows `options.Nelec` 0 when it stated none, while `electrons.Ne` carries
the count.  The deck fills `spec.opts.Nelec` itself, unaffected.  Gate: `UTCalculation SolidSetup.*` (the two EXPECTs read `Ne`).

**Sweep.**  Short tier 2431/2431; `anchordiff --tol 1e-10` vs the step C sweep (`~/Code/qchem6-runs/laneB-blocked/LastTest.short.stepC.log`):
0 moved of 2407.  RelChecked allTests: 0 errors, 0 warnings.

## R1.0b closed as SUPERSEDED (lane G 2026-12-15; controller ruling, the user may reopen)

The row, verbatim:

| **R1.0b** | Shared-radial (SP/L-shell) support in Gaussian94 reader (cure for Cartesian-d s-contaminant) | UNBLOCKED (the same-exponent shell-merge bug fixed e7cd6cab, 2026-10-26; marked in H2 by 5366b7d84); NEXT = the measurement via `GPW_SCF.MnAtomInBoxDChannel` · H2 R1.0b |

**The feature landed; the experiment lost its reason.**  The reader keeps every l of a shared exponent (e7cd6cab, 2026-10-26) and valgen
emits shared windows (`--shell 0,1:N:emin:emax`, lane H bf2e2904f, 2026-11-11).  What remained was a measurement: does sharing radials
improve the conditioning of a CARTESIAN Mn basis in a box?  Its motive was the Cartesian-d s-contaminant r²e^(−αr²), and both of the
row's cures have since come in from other directions: spherical GPW (`MakeSphericalLatticeView`; the MnO +U CP2K gates run spherical)
has no s-contaminant at all, and `basis.autoTrim` handles what conditioning trouble a Cartesian basis still has.  The instrument
(`GPW_SCF.MnAtomInBoxDChannel`) was deleted in the 2026-09-15 split.
If the Cartesian number is ever wanted: about 1-2 h (a valgen disjoint-vs-shared Mn window pair, a Cartesian Mn_box16 deck, the
`[basis trim]` λmin / cond readout).

## Snapshots leave the runs folder ✅ (lane G 2026-12-15, the CleanCode burn-down; the code half)

The row, verbatim:

| **Source and build trees do not belong in the runs folder** (user 2026-11-06) | `~/Code/qchem6-runs/snap/` (9.1 GB of build snapshots) and `import-probe/` (3.4 GB) sit beside run data, so D-RUNDATA's one home for run data also holds trees, and the nightly mirror has to exclude them by name | after the reboot, with no sweep running: give snapshots their own root outside `*-runs` (`scripts/snaprun` and whatever else names the path), delete or move `import-probe`, drop the two excludes from `mirror-pull`, and have `scripts/rundir --audit` flag a source tree in a runs folder · `scripts/`, `~/Code/qchem6-runs/mirror-pull` |

**What changed.**  `scripts/snaprun` takes its hard-link snapshots in `~/Code/snapshots`, beside the source trees, and checks that
root is on the build tree's filesystem (`cp -al` cannot hard-link across one).  `scripts/rundir --audit` gains a check (d): a source or
build tree (a `.git`, `CMakeCache.txt` or `CMakeLists.txt`, 4 levels deep) inside any `*-runs` folder is listed as `TREE <size> <dir>`,
outermost directory only, and fails the audit (proven on a planted tree, then clean once it was removed).

**What the 2026-11-06 numbers had become.**  The 9.1 GB under `snap/` were live snapshots of the day: snaprun deletes its own on exit,
so by 2026-12-15 `snap/` held only six lane S sweep logs (2026-12-01/02, 2.9 MB), moved to `~/Code/trash/2026-12-15/qchem6-runs-snap/`
(`~/Code/trash/LOG.tsv`), and the directory was removed.  `import-probe/` (656 KB) now holds only the 2026-11-03 import-probe RESULTS
(tsv / md), run data, so it stays; its `snap/` is gone.  The audit's one TREE on the box is lane B's `lane-b-scratch-20261105/modtoy`.
REMAINDER (the `mirror-pull` excludes, modtoy) stays in `doc/CleanCode.md`.
**Follow-up (controller ruling 2026-12-15).**  Check (a) WHITELISTS the scheduled jobs at the top of qchem6-runs, which the crontab
names by path (relchecked-daily, mirror-stage, panel-weekly, tsan-weekly; janr1's mirror-pull; the `heavy` slot runner; their outputs
mirror.console / mirror.log / tsan-weekly.console / archive.log).  31 files moved to `~/Code/trash/2026-12-15/qchem6-runs-top/` (35 MB,
`LOG.tsv`): the lane B / H build and sweep logs of 2026-11-15..19, seven cron-script / crontab `.bak` copies, and `long-daily` (retired:
not in the crontab since the long tier moved to `scripts/nightly`).  KEPT: `tsan-weekly.bak-2026-12-07`, the one backup of an
unversioned script that `OpenWork_History5.md` cites.
**Second follow-up (controller ruling 2026-12-15).**  The 13 run outputs at the top of the runs folders moved into their `<Material>/`
folders (D-RUNDATA): `qchem6-runs/{AlN,NaF ×2,Si ×2,TiO2}/` the six `GPW_*_Long.out` cell / relax runs, `Si/becke_gate_{coarse,timing}.out`
(the Si free-Becke force gate), `MnO2/` and `MnO/` the two `fixedD_*_seedrow.log`, `O2/O2Box_foldfix.log`, `Ar/Ar_probe_fdlm.log`, and
`qe-runs/LiCoO2/chainE.log` (lane H's LiCoO₂ voltage chain; `chainE.sh` stays at the top as a helper).  No repo file cited any of
them by path (grep of doc/, scripts/, src/, IntegrationTests/, CLAUDE.md).  Check (a) also whitelists a folder's `README.md` and
`tsan-weekly.bak-2026-12-07` (kept: the one backup OpenWork_History5 cites).  The audit now lists only the three QE `tmp/` scratch dirs.

## V-RUNOPTIONS-BLAST ✅ (lane A 2026-12-16, the OOD burn-down)

The row, verbatim:

| [G3] **V-RUNOPTIONS-BLAST** (controller 2026-12-13, from the user's rule *"a huge rebuild on EXTENSION signals a misplaced dependency"*; lane B measured it during BasisSet stage 3) | Adding one member template to `qchem.BasisSet.BasisCache` (`ReportedFill`, 38cb3ee97) rebuilds **215 of 997** compiled objects (`touch` + `ninja allTests rundeck`: 91 BasisSet, 37 ITMain, 33 Calculation, 26 umbrella, 11 Hamiltonian, 6 ChargeDensity, 4 CLIapps, 3 Fitting).  It is an extension and a template, so moving a body to `Imp/` does not help: the IMPORTERS are the defect.  Two chains: (1) **`qchem.RunOptions` → `qchem.BasisSet.Lattice.BasisSet` → `qchem.BasisSet.PlaneWave.PlaneWave_IBS` → `BasisCache`**, all `export import`.  RunOptions wants only `CellImages`, `GPWTolerances`, `GridAccuracy` (its own comment), and Lattice.BasisSet calls the per-k `PlaneWave_IBS` "an implementation detail" yet re-exports it "(+ the Orbital_PP_IBS service it implements)".  So every Calculation / Setup / Deck / StateView importer sees the concrete PW block and the cache.  (2) The concrete fit families `CoulombDeltaFit_IBS` / `DeltaFit_IBS` re-export `BasisCache` (a block's constructor takes its parent's cache), and `qchem.Fitting.Internal.DeltaDensityFitter` plus Hamiltonian / ChargeDensity TUs import those concrete families.  Also 16 concrete-family interfaces `export import` BasisCache for the constructor argument alone. | **(a) DONE (lane A 2026-12-16)**: RunOptions imports `GPWTolerances` (which carries `GridAccuracy` through `qchem.Accuracy`) and `CellImages` directly; no importer needed a new import.  Re-measured with the same touch: **216 -> 171** (Calculation 33 -> 25, ITMain 37 -> 22, umbrella 26 -> 7, CLIapps 4 -> 2; BasisSet 92, Hamiltonian 11, ChargeDensity 6, Fitting 3 unchanged -- they are (b) and (c)'s).  REMAINDER: (b) `Lattice.BasisSet` stops re-exporting `PlaneWave_IBS` (the client wanting `Orbital_PP_IBS` imports that face); (c) a forward-declared `BasisCache` handle in the families' constructor signatures, so the full class leaves their interfaces.  Re-measure with the same touch; done when an extension of BasisCache stays inside src/BasisSet. · this row |

**How it closed.**  Measured each time with the row's own touch (`touch src/BasisSet/BasisCache.C; ninja allTests rundeck`, objects compiled):

| step | commit | objects | Calculation | ITMain | umbrella | Fitting |
|---|---|---|---|---|---|---|
| before | -- | 216 | 33 | 37 | 26 | 3 |
| (a) RunOptions imports GPWTolerances + CellImages directly | 4557bf02d | 171 | 25 | 22 | 7 | 3 |
| (b)+(c) | b53feddc9 | 120 | 1 | 13 | 2 | 1 |

(b) as written (drop the `PlaneWave_IBS` re-export) saved nothing on its own: a NON-exported import still rebuilds every importer's
BMI, so the cut that mattered was `Lattice.BasisSet`'s own `import qchem.BasisSet.Internal.BasisSetImp`, needed only because the
concrete `PW_BasisSet` / `GPW_BasisSet` were declared in the interface.  They moved into `Imp/BasisSet.C` behind `Factory` /
`GPWFactory` (every client already held the abstract `Complex_BS`).  (c) as written (a forward-declared `BasisCache` handle) is not
available under C++ modules: a class cannot be forward-declared from another module.  The cut instead: the data-free face
`PointCoulombIntegrals` got its own module (`qchem.BasisSet.PointCoulombIntegrals`), which `CoulombDeltaFit_IBS` re-exports, and the δ
density fitter imports the face alone.  What still rebuilds outside src/BasisSet is concrete wiring by design (`TermFactories`,
`Fitting/Imp/CoulombOperator`, the Solid/Molecule Calculation Imp units, `gpwprobe`) and tests (13 ITMain TUs through the PW / GPW
test harnesses, which import internals on purpose; Hamiltonian / ChargeDensity unit tests).  The 89 objects inside src/BasisSet (the
16 concrete families take the cache in their constructors) are the library's own business.  Release + RelChecked clean, short
2441/2441.
## G4 per-kind defaults ✅ (lane A 2026-12-15, the [G4] burn-down)

The row, verbatim:

| [G4] **Per-kind defaults: harmonize where the physics allows** (controller, 2026-11-17, from V-FACADE-PARITY P0) | V-FACADE-OPTS P0 makes ONE options tree (`RunOptions`), but the defaults that differ by structure kind are left UNSTATED in it and each kind's `Resolve` fills its own, filing a `policy` row: model (atom/molecule HF, solid LDA); pp (atom/molecule all-electron, solid `gth-lda-valence`); ortho (atom/molecule Auto, solid Cholesky); the XC mesh (molecule Lebedev climbed from 80/29, atom radial-only climbed from 50, solid `XCMeshDefault`); DIIS depth (atom/molecule 4, solid 8); the Ladder's GDM trust (atom/molecule 0.1, solid 0.5).  This is exactly the structure-neutral debt V-FACADE-PARITY exists to pay down ⊕ (user 2026-11-25: *"hopefully all the per-kind defaults are easy to locate in code, one place for each structure type."*) Audit (controller): `{Atom,Molecule,Solid}Options` ARE the one place for model/pp/xcMesh/ortho, but (1) only `MoleculeOptions` files a policy row (`DefaultModel`); Atom/Solid fill silently; (2) the seed default lives outside them (atom CoreGuess `AtomSetup.C:80`; the molecule's Auto seed rule `MoleculeSetup.C:331`, not used by atoms); (3) accelerator/mixer defaults are scattered, some in LIBRARIES: GDM Trust 0.1 at `SetupDecisions.C:64` AND `SCFAccelerator/Imp/Factory.C:45`; mixer depth 8 `ChargeDensity/DensityMixer.C:165`; `theAutoMixing` `SCFIterator/SCFParams.C:190`; `theKerkerPulayRecipe` `Calculation/SCFRecipe.C`.  Target: each kind's Options function is the ONE place for every per-kind default, each filing its policy row; a library keeps a fallback only as a named constant the policy layer passes in. | **Item (1) DONE on lane-a-ood2** (lane A 2026-12-03): policy `KindDefaults` (`qchem.KindDefaultsPolicy`): `AtomOptions`, `MoleculeOptions` and `SolidOptions` each file ONE row naming every key they fill (model, pp, xcMesh, ortho), its value and why the kind differs; none when all is stated.  The molecule's `DefaultModel` row folds into it.  The solid's literals became `kSolidDefaultModel` / `kSolidDefaultPP` / `kSolidDefaultOrtho` (and the atom's `kAtomDefaultOrtho`), which the deck writer now reads instead of its own copies.  The xcMesh entry REPORTS the current default only: its logic is lane S's (QuadratureMeshInvariance).  Gate: `UTCalculation KindDefaultsPolicy.*`.  **Item (3) DONE on lane-a-ood3** (lane A 2026-12-03, controller ruling: option 1): `SCFAccelerators::AcceleratorParams` is NEUTRAL (every knob `std::optional`, `Factory` refuses an unstated knob the chain needs, by name); the GPW production recipe moved verbatim from its member initializers to `qchem::SolidAcceleratorDefaults()` (SetupDecisions, beside `MolecularAcceleratorDefaults`, whose literals are now named), which SolidSetup and the deck writer pass; the facades hand `ResolveMixing` the policy's `AutoMixingRecipe()` by name (`theAutoMixing` stays only as a direct library driver's fallback); `PulayParams` lost its never-read 8 / 3 defaults and its factory refuses depth < 1.  Gate: `UTSCFAccelerator SCFAcceleratorFactory.*`.  **Item (2) DONE on lane-a-ood4** (lane A 2026-12-03): the atom's seed default (the core guess) moved from `AtomSetup::Resolve` into `AtomOptions` as `kAtomDefaultSeed`, named in its `KindDefaults` row, and the deck writer reads it (an atom record now writes `CoreGuess`, not `Default`: the same run).  The molecule and the solid have NO per-kind seed default: both setups call the structure-neutral Auto rule (`qchem.SeedPolicy`, `ResolveRunSeed`, policy AutoSeed), which reads the structure and so cannot sit in an Options function; the audit's `MoleculeSetup.C:331` pointer was that rule's old home.  0 movers.  Gate: `UTCalculation KindDefaultsPolicy.*`.  REMAINDER: none of the audit's three items; the harmonization below.  **Harmonization, round 1 (lane A 2026-12-15, 79412f4c1; mover tables laneA-g4-*-movers.md in the shared notes):** DIIS depth 8 for every kind (user ruling 2026-12-15; measured neutral, no energy mover); the Ladder's GDM rung trust 0.5 for every kind (0 movers; where it binds, a rung entered at the seed, a wash; gate `DZVP_H2O.HF_Ladder_ARungEnteredAtTheSeedStepsInsideItsTrustToTheDIISAnswer`); KEPT, measured: the molecule's absolute SV prune 0 (the solid's 1e-9 costs +41% iterations), said at `kMolecularDIISSVTol`.  **Round 2 (lane A 2026-12-15, 95b156201): the WHYS.**  model / pp / xcMesh already said why at each default and in each kind's KindDefaults row (the atom model's now at its constant too: Saito's HF oracle; xcMesh is lane S's, report-only).  ortho MEASURED (atom + molecule on Cholesky, short tier): 0 molecule movers; one atom mover, `A_DFT_precise` Ne/Ar 0.1-0.6 μHa lower where Auto drops near-null modes of Slater ET24 (min eig 8.3e-12): an unvetted basis keeps the solver's guard, while the solid refuses a singular S at setup, which Auto would hide; KEPT, said at `kAtomDefaultOrtho` / `kSolidDefaultOrtho` / the new `kMoleculeDefaultOrtho`.  **Round 3 (lane A 2026-12-15): the ENGAGE GATES.**  The atom's DIIS gate takes the molecule's density-Fock rule (user ruling 2026-12-15, "low priority, so go with 0 like molecules (A)"): a DFT atom engages DIIS from iteration 0, an HF atom keeps Z^2*0.08/32.  MEASURED (short tier, `laneA-g4-atom-dft-gate-movers.md`): iterations 3131 -> 2282 (-27%), 79 down / 3 up (worst: ValenceBasisGen F +5, an unbound 2p on a limit-cycling linear mixer), no atom energy past 3e-10, solid +U <= 5.5e-8 through in-test pseudo-atoms (panel run by the controller); the Xe pilot re-convergence budget 8 -> 9.  Said at `DIISEngageGate` as DISCOVERED BEST PRACTICE scoped to core-guess-seeded atoms (the literature's wait for [F,D] < ~0.1 did not pay here).  GDM keeps the Z-scaled gate on atom and molecule (lane B's 2026-12-07 measurement).  The solid's fixed 0.1 / 1.0 KEPT, unmeasured, its why at the constant (77f447c2a): the Z-scaled rule reads the cell's TOTAL charge (a 2x supercell quadruples Z^2); a structure-neutral form needs an intensive scale (Z^2 per atom or per valence electron) calibrated on both kinds.  REMAINDER: `MoleculeCalculation::FramesOrtho` still writes the literal `Auto` (lane B's file; the one-line patch `laneA-g4-molecule-ortho.patch` reads the constant).  Close with it · `src/Calculation/{Atom,Molecule,Solid}Setup.C`, `doc/OOD-SOLID-Cleanup.md` V-FACADE-PARITY |

**How it closed.**  Round 1 (land91): DIIS depth 8 and the Ladder's GDM rung trust 0.5 for every kind; the molecule's SV prune 0 kept,
measured.  Round 2 (land91/92): the whys at each default; ortho measured and kept (Auto for atom/molecule, Cholesky for the solid).
Round 3 (land95, 66d135a55): a DFT atom engages DIIS from iteration 0 as a molecule does (user ruling 2026-12-15; -27% atom iterations,
panel 31/31); the solid's fixed engage gates kept, why at the constant; the HF/DFT split in the DIIS start recorded at `DIISEngageGate` as
a historical fluke (user 2026-12-15: atom convergence is low priority, the topic is finished).  The remainder, `FramesOrtho` reading
`kMoleculeDefaultOrtho`, landed with lane B (land94).  Mover tables: `laneA-g4-*-movers.md` in the controller's shared notes.

## Two G9 test-tier rows ✅ (lane G 2026-12-16, the G9 burn-down on main d3cef458a)

**A pilot's re-convergence budget is thread-sensitive.**  The gate it named was restated with headroom by lane B on 2026-11-10: `EXPECT_LE(pes.Current()->PilotCost().reconvergeIterations, 16u)`, with "9 serial / 13 at 4 threads" in its message.  Since then lane A's absolute pair routing (2026-11-24) cut the PES pilot's re-convergence to a few iterations.  RE-MEASURED on d3cef458a, `UTCalculation --gtest_filter=SolidSession.SessionSizesItsRastersOnMatrixElements`: at `QCHEM_OPENMP_THREADS=1` the energy pilot costs 2 audit rounds and 4 re-convergence iterations and the PES pilot 3 rounds and 4 iterations; at 4 threads the counts are IDENTICAL (31.3 s serial, 9.8 s at 4 threads).  So the budget is 4x over what either thread count uses.  The row's second step, running the unit tier at 4 threads to find other edge cases, is now done on every landing: the cloud box's threaded tiers against a serial run are the detector (CLAUDE.md "Tests tolerate any thread count").  The verbatim row:

· [G9] **A pilot's re-convergence budget is thread-sensitive** (lane B 2026-11-07).  `SolidSession.SessionSizesItsRastersOnMatrixElements` asserts `reconvergeIterations <= 30` on the PES run; serial it reads 28 (the energy run 41 of 45), at `QCHEM_OPENMP_THREADS=4` it reads 31 and FAILS.  The Becke climb is not the cause: serial counts match the baseline.  Likely mechanism, not yet measured: a threaded reduction's last bits move a re-convergence across its gate by an iteration.  Next action: decide whether a pilot budget is gated at all (the TiO2 panel row above: a budget gates the SCF recipe, not the raster audit) or gets headroom measured at 1 and 4 threads; then run the unit tier once at 4 threads to find the other edge cases.

**The SHORT test tier carries tests far over the 60 s `_Long` budget.**  Its steps (1)-(3) are done, by lane B (five tests cheapened in src/Calculation/tests, three moved to `_Long`) and lane G (solo timings, `GPW_Si.k222_Uni_U_Imp_Pol_Smear_eqFree_Long` moved).  Step (4), re-measured from the per-test times in the short logs: lane G's 2026-12-15 13:14 sweep (`anchors/lane-g-grammar2_short.log`, janr2, -j4) had 23 tests over 60 s summing 8362 s of test time; land97's (`sweeps/LastTest.short.land97.log`, 2443/2443) has 3 over 60 s and sums 4750 s (1190 s wall).  The two logs may come from different boxes, so the ratio is indicative, not a measurement; the over-60 count does not depend on the box this way.  The three left: `ResponseLittleGroup.GPW_Si_k222_q211_Becke_ReducedEqualsFull` 141 s and `ResponsePolarizability.GPW_Si_dManifold_SlotChannelsSpanTheManifold` 96 s (their own row, "Cheapen the two response carriers", the response owner's call) and `GPW_MnO.k222_Uni_Shub_Pol_Smear_Saved_FixedDHoldsItsAnchor` 60.8 s (a fixed-D vendored-state test at the line).  `Deck.TheRelaxAction…` is 59 s, the ruled short carrier of the two relax `_Long` gates.  The verbatim row:

· [G9] **The SHORT test tier carries tests far over the 60 s `_Long` budget** (user 2026-11-19, "Yes, log it"; controller measurement).  The short sweep (`-LE long`, 1750 tests) is the lanes' edit-and-test loop; landings run short + long regardless, so re-tiering saves no landing time but shortens every lane iteration.  Measured on the b414d40a landing (-j4, `~/Code/qchem6-runs/anchors/merge-s-staravg_short.out`): 24 min wall, 5743 s summed; the 20 slowest = 57% of test time, the 50 slowest = 72%; `MolecularRelaxation.HFPeroxideUnwindsItsTorsionToPySCFsMinimum` alone 720 s sets a 12-min floor.  About a dozen exceed 60 s (e.g. `GPW_O2Box.Γ_Becke_Imp_M3_Pulay_PilotSizesTheRaster` 391 s, `GPW_NaF.Γ_Becke_Imp_eqUni` 200 s, `ResponseLittleGroup.GPW_Si_k222_q211_Becke_ReducedEqualsFull` 185 s).  Next action: (1) time each candidate SOLO (the -j4 times are contention-inflated, some tests thread); (2) rename those over budget with the `_Long` suffix (a fast `_Panel` case over budget, e.g. the two NaF resume gates at ~170 s, becomes `_Panel_Long`, which takes it out of the regular sweep); (3) a test that is slow only because of its setup may be cheapened instead (a smaller mesh, a vendored state) rather than moved; (4) re-run short and confirm the total count is unchanged and its wall time dropped (~10 min expected).  Trade-off accepted by the 60 s rule: a lane sees a moved test fail at READY/landing, not mid-development.  **PROGRESS (lane B, 2026-12-03; user ruling "Yes agree with one condition: That the distinction actually matters in practice" -- it does: the short tier runs on every lane READY and landing, long only nightly):** moved `MolecularRelaxation.HFPeroxideUnwindsItsTorsionToPySCFsMinimum_Long`, `GPW_Al.k222_Smear_GlobalMu_Anchor_Long`, `GPW_Al.k222_Imp_Smear_GlobalMu_eqFree_Long`; the last keeps a short twin, `GPW_Al.k222_Uni_Imp_Smear_GlobalMu_eqFree` (the same k222 fold claim on one stated grid, imposed vs free directly at 1e-6).  The rest of the list stays open.  **SOLO TIMINGS (lane G 2026-12-15, -j1 under heavy, the 23 short tests over 60 s at -j4 in lane-g-grammar2's sweep; at -j4 they summed 8362 s of a 2112 s wall):** 9 stay over 60 s alone -- HamiltonianForces.EachTermsHAgainstItsEnergysDGradient_DeltaAndMultipole 183 s, ResponseLittleGroup.GPW_Si_k222_q211_Becke_ReducedEqualsFull 159, HamiltonianForces.ASymmetryBlockedRunsForceIsTheUnblockedRunsForce 113, ResponsePolarizability.GPW_Si_dManifold_SlotChannelsSpanTheManifold 109, MolecularRelaxation.HFWaterReachesPySCFsMinimum 102, HamiltonianForces.OnAGPWBasisTheUForceAndVirialAtFixedDAreItsEnergysFiniteDifference_Pol 90, GPW_Si.k222_Uni_U_Imp_Pol_Smear_eqFree 74, Deck.TheRelaxActionStepsADisplacedAtomTowardItsSiteAndACappedRelaxLeavesItsDeck 72, GPW_MnO.k222_Uni_Shub_Pol_Smear_Saved_FixedDHoldsItsAnchor 61; the other 14 are 31-58 s alone (contention, not cost).  MOVED: `GPW_Si.k222_Uni_U_Imp_Pol_Smear_eqFree_Long` (its unpolarized twin keeps the fold claim short).  LEFT, with why: ResponseLittleGroup q211 Becke is the DESIGNED short carrier of two periodic-tier `_Long` twins (root CMakeLists) and dManifold has no twin (k211 is its floor: at Γ the E channel carries no weight) -- each wants cheapening (a vendored converged state, the fixed-D policy) rather than a move; MnO k222 Saved at 61 s is a fixed-D vendored-state test at the line; the five in src/Calculation/tests (HamiltonianForces x3, MolecularRelaxation, Deck) are lane B's files.  **LANE B's FIVE (2026-12-15, solo serial seconds before -> after, each claim kept):** `HamiltonianForces.EachTermsHAgainstItsEnergysDGradient_DeltaAndMultipole` 212 -> 16 (the identities hold at any D on any mesh: the any-D gate and a STATED (50, 17) mesh, the climbed mesh's pilot was the cost; the multipole Vxc's measured ceiling is a property of the climbed mesh, so it moved to its own `_Long`, `TheMultipoleVxcsHDepartsFromItsEnergysDGradientByItsMeasuredCeiling_Long`, on the same random draw, 4.667e-7); `ASymmetryBlockedRunsForceIsTheUnblockedRunsForce` 123 -> 25 (the LDA cases share a stated small mesh, the two HF cases run on stretched H2, the polarized one a TRIPLET where water's UHF singlet had up == down); `OnAGPWBasisTheUForceAndVirialAtFixedDAreItsEnergysFiniteDifference_Pol` 99 -> 46, renamed `OnAGPWBasisTheUForceAtFixedDIsItsEnergysFiniteDifference_Pol` (force only: its claim is the spin split, which moves the force and the virial alike; the unpolarized twin gates the virial); `MolecularRelaxation.HFWaterReachesPySCFsMinimum` 67 -> ~34 (BFGS-RFO, Auto's pick, stays short; L-BFGS is `HFWaterReachesPySCFsMinimumByLBFGS_Long`).  LEFT: `Deck.TheRelaxActionStepsADisplacedAtomTowardItsSiteAndACappedRelaxLeavesItsDeck` 65 s, the ruled short carrier (controller 2026-12-02) of the two relax `_Long` gates; its cost is the claim (point 0's converged k222 run, one step, the resume).

## The `_Long` cheapest-resolution row ✅ (lane G 2026-12-16, the G9 burn-down on main d3cef458a)

The row's mechanism (vendored states, the `Saved` token, the periodic tier) landed 2026-10-30 (lane A).  Its REMAINING list named three tests; each is now accounted for:
- **`GPW_MnO.Γ_Shub_Pol_Smear_eqSAD_Long`** (was `…_IonicSAD_eqSAD_Long`, 639 s).  The defect it was written for (2026-10-23: the per-species IonicSAD target dropped the seed's moment, iterate-1 m 0.30, the order dead by iteration 30) is gated SHORT at the seed: `IonicSADSeed.TargetsArePerSiteAndConserveTheCellCharge` and `.TheDecorationReadsEachSitesOwnTarget` (per-site targets and decoration, src/ChargeDensity/tests), and `GPW_MnO.Γ_Shub_Pol_SeedDecoration`, which pushes MnO's own ionic seed ({5,5,8,8}, Mn2+ d5 pairs) through the imposed Shubnikov engine and fails unless the staggering survives at full scale (max |m| > 0.1).  What is left in the long test is the BASIN claim (the ionic seed reaches SAD's AFM-II state to 1e-10), which only a full SCF can make (CLAUDE.md "full SCF is kept for what only an SCF can claim (convergence, basin, budget, restart)"); its ~150 s setup is the §4 "An imposed MnO setup" performance row, not test hygiene.  It stays in the nightly long tier.
- **`GPW_Si.k211_Uni_U_LMult_Cplx_ChiRealSpaceEqSupercell_Long`** (328 s): already at its floor (SIPP_SR, Ecut 20, the smallest supercell that has an image); the q != 0 kernel it proves is carried short by `ResponseLittleGroup.GPW_Si_k222_q211_Becke_ReducedEqualsFull`.
- **`FrozenChi_eqFiniteDifferenceLRT_Long`** (51 s): now `ResponsePolarizability.GPW_Si_k211_U2_FrozenChi_eqFiniteDifferenceLRT_Long`, with the short Γ twin `GPW_Si_U2_FrozenChi_eqFiniteDifferenceLRT` (47 s in land97's short tier); only the BZ-weight claim (w_k = 1/2) needs k211.
The short tier's own over-budget list closed the same day (H3 "Two G9 test-tier rows").  The verbatim row:

| [G9] **Every `_Long` test re-proves its CLAIM at the cheapest resolution that can fail it** (user 2026-10-30) | the routine long tier is ~60 min CPU serial (MnO +U CP2K 1347 s, MnO anchor 637 s, IonicSAD twin 680 s, little-group q222 370 s / Uniform 200 s, χ real-space = supercell 296 s); the panel is hours.  Most claims do not need the expensive part: an IDENTITY (reduced = full, χ(R) = supercell) holds at any basis/cutoff -- run it at the smallest that still exercises every operator; an ENERGY anchor tests the Hamiltonian, not the SCF -- evaluate it at a VENDORED converged D (one Fock build + an exact-resume ≤ 3 iterations, the NaF eqExactResume pattern; panel #19 needs the same vendored-state mechanism); a seed-equivalence claim (IonicSAD = SAD) can compare the two runs' iterate-1 decorations plus a short run on a smaller cell.  Panel convergence cases are the exception: the slow pathology IS the claim -- shrink only where the failure reproduces | per test: write its claim, name the short twin that fails when the claim does (break the operator, watch the twin go red), then retire or keep the long one as a periodic check.  **DONE 2026-10-30 (lane A):** the vendored-state mechanism (`decks/states/`, `qchem::panel::VendoredState`/`RefreshPath`/`PrintRefresh`, the `Saved` seed token, a relative `.h5` `restartFrom` in a panel deck); MnO +U CP2K → `Γ_Becke_U_LMult_Shub_Pol_Smear_Saved_CP2K_Long` (334 s vs 1310 s serial, 1 iteration per arm; red under the Dudarev form: E_U 0.064, budget 9/3, first iterate off); panel #19 built on it; the cold CP2K gate and the two little-group q222 / Uniform gates moved to the `periodic` tier (labels `long;periodic`, run with the panel; the q211 Becke short twin carries the claim -- response cost is per q per solve, a 2x2x1 mesh or a looser Krylov tol barely helps).  **REMAINING:** `IonicSAD_eqSAD_Long` (639 s; a seed-decoration twin still pays ~150 s of setup, see §4 "An imposed MnO setup"), `ChiRealSpaceEqSupercell_Long` (328 s, already SIPP_SR / Ecut 20 / the smallest supercell), `FrozenChi_eqFiniteDifferenceLRT_Long` (51 s) · `IntegrationTests/GPW/MnO.C`, `IntegrationTests/GPW/Si.C`, `src/Response/tests/Kernel.C` |

## D-IRREP-INDEX-COLLIDE ✅ (lane H 2026-12-16, the G3 burn-down; lane-h-irrepkey 32377af26)

Rulings (user 2026-12-16): "Yes.  A lot rests on those keys."; "Yes, go with the defaulted <=> struct key.  OK built into c++, even
better."  Through the controller, no first-seen intern table (a process-wide static whose order depends on which thread saw a family
first) and no double in the key (a partial order).

Verdict:
- `Symmetry::Space()` answers an `IndexSpaceKey` {Family, point-group id, Bloch N, Bloch shift} under a defaulted `<=>`: a
  `std::strong_ordering`, unique by construction.  `IndexSpace()` is now only its printable name.
- `Symmetry::Compare` orders by (SequenceIndex, Space()); `Irrep` by (index, spin, space).  `SymMap`, `SpatialIrrep` and the
  configuration set use it.  The space is compared LAST and lazily: index first keeps the hot path one virtual call, and within one
  space the order is exactly the old one, so nothing moves.
- Molecular irreps carry their abelian group (`SALCs::group`; `PointGroupId` over the 8 abelian groups).
- The Bloch shift is an `ExactShift` ordered by `std::strong_order`.  It is not twice the shift as an integer, because a general-k
  probe states 0.249.  -0 becomes +0; NaN and inf throw at construction.
- The step-B2 guard retires.

Timing (in-process A/B, loaded box):
- map<Irrep> find: 69-82 ns, against the old 108-131.
- SymMap find: 47-66, against 35-58 ns.
- Key copies at other addresses: 147-178 ns.

Gates: IrrepKey.EqualIndicesInTwoSpacesAreTwoKeys, BlockedMatrix.IrrepsOfTwoFamiliesOrMeshesAreTwoKeys.  Short 2449/2449; RelChecked
UTSymmetry 138/138.

The row as filed:

| [G3] **D-IRREP-INDEX-COLLIDE** (user 2026-12-12: *"Maybe a new CleanCode item would be to resolve 'Indices from different families can collide'.  I am hoping to make more and more code structure neutral, and this could bite ... and take a long time to debug and figure out."*) | `Irrep::operator<` (so every `std::map<Irrep,…>`, `SlotMap<Irrep,…>`, `SymMap` key, `tBlockedMatrix`) compares `SequenceIndex` alone (`sym->SequenceIndex()*ms_max + spin`).  Indices from different symmetry FAMILIES collide (a point-group irrep 1, `UnitQN`'s 1, an atom's l = 1), and a `BlochQN`'s index depends on its mesh N (and ignores its shift), so one map holding two families or two meshes silently merges two different irreps into one key.  Also within one family: `Molecule::Irrep` does not know its point group, so C2v and D2h irreps share indices.  No run mixes them today (a run's blocks share one family); the risk is structure-neutral code to come.  STOPGAP: V-BLOCKED-MATRIX step B2's family/mesh guard in `tBlockedMatrix` and its builder, on the new pure-virtual `Symmetry::IndexSpace()` (the family's name plus every parameter the index depends on: "PointGroup", "Unit", "Spherical" (Yl + Ylm, one index scheme), "SphericalSpinor" (Ωκ + Ωκmj), "Bloch N=(..) shift=(..)"; controller OK 2026-12-12, qchem.Symmetry is not tier-1) | THE REAL FIX (the user's design call): `Irrep`'s comparison becomes a `<=>` over (`IndexSpace()`, `SequenceIndex()`, spin), and `SymmetryOrder` likewise, everywhere `Irrep` / `sym_t` is a key.  `IndexSpace()` is the natural key; close the "PointGroup" gap first by giving `Molecule::Irrep` its group's name.  Then the B2 guard retires · `src/Symmetry/Irrep.C`, `src/Symmetry/Symmetry.C` |
## V-MESH-FACTORY ✅ (lane H 2026-12-16, the G3 burn-down: a STALE row, re-checked against the tree)

The row still read "1 the no-`ppNonLocal` gate and the `qchem.Mesh.Recipe` split (in flight)", but every §8 step of the plan is on main:
- Step 1: `src/Mesh/Recipe.C` (`qchem.Mesh.Recipe`) and the gate `CalculationFacade.AGTHPseudopotentialOnGPWBuildsNoPPNonLocalMesh`.
- Step 2: `qchem.Structure.MeshFactory` with `MakeMesh(const UnitCell&/Molecule&/Atom&, ...)` (`src/Structure/Imp/MeshFactory.C`).
- Step 3: the library self-builders.
- Step 4: the §5 hub diffs, landed 82c8fe9df.  No hub names `MeshParams`, a structure-built mesh call or `MakeXCQuadrature`:
  `scripts/hub-interfaces.snapshot` holds none, and `MakeXCQuadrature` lives in the Hamiltonian factory layer.
- Step 5: 5a b59addbf8 (`Molecule(const Structure&)` explicit), 5b 70fc2d4cb (a recipe edit reaches 214 TUs, not 507), recorded 022289508.

§7's remaining hub mesh entities, the fits' `FitQuadrature` and `qchem.Mesh.Integrator`, STAY by the user's ruling 2026-11-21 ("a and b were
exactly the right places for grid stuff").  No remainder.  `doc/MeshFactoryPlan.md` retires to `doc/Records/MeshFactoryPlan.md`.

The row as filed:

| [G3] **V-MESH-FACTORY** (controller + user 2026-11-21; an Open/Closed DEFECT: *"I am not that concerned about compile time ... I am just using big compile time when we extend (OCP), as a hint there design flaw hiding somewhere"*) | The mesh RECIPE (`qcMesh::MeshParams` with `RadialKind`, `AngularKind`, `CellKind`, the Becke knobs) shares `qchem.Mesh` with the BUILT `Mesh` and sits in four tier-1 hub signatures: `Structure::CreateIntegrationMesh` (×3), `BasisSet::CreateVxcFitBasisSet`, `Orbital_DFT_IBS::CreateVxcFitBasisSet` and `BasisSet` `MakeXCQuadrature`.  So extending a scheme family (DE2 radial, SSF / modified-Becke partitions) modifies hubs: `qchem.Mesh` reaches 507 of 830 TUs, a split-out recipe module about 96 (lane H, import graph).  TARGET (user: *"In your factory pattern it would run the other way"*): (a) the recipe leaves `qchem.Mesh`; (b) a mesh factory, one overload per concrete structure kind (`MakeMesh(const UnitCell&, mp[, ops])`, Molecule, Atom), the builders moved verbatim into qcStructure; (c) library code receives a built `Mesh` (or asks a recipe query, then is injected).  The enums stay enums in the factory interface (the user's segregated-factory preference).  "The structure owns the strategy" keeps its point: no library switches on a recipe kind.  `relCutoff` leaves the mesh recipe (it is CP2K's fit-grid multiplier); the molecular A1 fit's duplicate mesh build goes. | **PLAN APPROVED (USER RULING 2026-11-21, "Please proceed with the plan"): `doc/MeshFactoryPlan.md`**, executed by lane H.  §4.4 RULED (ii) (user: *"I think interfaces like Orbital_1E_IBS should not have mesh related entities in them"*): the concrete `tGPW_IBS` ctor demands a `MeshMaker`; no 1E/PP face gains a mesh argument.  §7's remaining hub mesh entities, (a) the fits' `FitQuadrature` in `CreateVxcFitBasisSet` and (b) FunctionFitter's `qchem.Mesh.Integrator`, STAY: the user, 2026-11-21, *"a and b were exactly the right places for grid stuff"*.  Steps (§8), each a pure relocation at 0 movers (1e-10), short + long + RelChecked: 1 the no-`ppNonLocal` gate and the `qchem.Mesh.Recipe` split (in flight); 2 the structure mesh factory; 3 the library self-builders; 4 the §5 hub diffs (snapshot commit cites the ruling); 5 drop the transitional re-exports and re-measure · DE2 is NOT sequenced behind it (user: *"we soldier on with a big build, and refactor later"*) |

## V-PAIRPROJECTOR-HOME ✅ (lane H 2026-12-16; closed as a NON-ISSUE for the WHERE question)

The user's ruling 2026-12-16: "I agree PairProjector: (1) keep it in qcBasisSet and close the row as a non-issue."

The dependency argument (lane H's note `lane-h-pairprojector-home-NOTE.md`):
- `PairProjector` is implemented in four libraries: qcBasisSet (the raster, G-space and level-collocation projectors), qcFitting (five
  fitters), qcChargeDensity (DensitySampler) and qcHamiltonian (Hubbard).
- Its one consumer, the density, is in qcChargeDensity, which links qcFitting and qcBasisSet.
- A face lives at or below its LOWEST implementer.  In qcChargeDensity, qcBasisSet and qcFitting would have to import the density: a link cycle.

Correction to the row's premise: D DOES cross into the projector side.  Since lane A's k-fold (2026-11-22),
`MultiBlockForward::Forward(const vector<FoldBlockD>&)` takes const references to the density's D blocks for one call.  That borrow is now
its own row, V-PAIRPROJECTOR-D-BORROW, whose fold-saving measurement is on it (7-34x).

The row as filed:

| [G3] **V-PAIRPROJECTOR-HOME** (user 2026-11-22, a QUESTION to look into, not a known defect: *"Since IrrepCD is passing D into PairProjector, I consider these classes as tightly coupled, which is fine.  But then I want to know where PairProjector lives?  If it is outside qcChargeDensity then we should have design discussion."*; later: *"It might be a non-issue"*) | `PairProjector` is `qchem.BasisSet.PairProjector` (`src/BasisSet/PairProjector.C`), in the BasisSet library, outside ChargeDensity. Born of the user's one-of-N ruling 2026-11-08 (`doc/Records/VOneOfN_D2Design.md` §2): it replaced `Fitting::ScalarProjector`/`DensityProjector` so the density hub names no Fitting type. Implementers: Fitting's fitters, Hubbard_U, BasisSet's GPW/δ views; consumer: ChargeDensity (composite + irrep blocks); passed in by the Hamiltonian terms (`cd->Project(p)`). Today the projector does NOT receive D: it vends a per-block forward, and the density applies it to its own D. The fold-k work (lane A, user ruling (A) 2026-11-22) keeps that direction: `ForwardBlocks` VENDS a multi-block forward, and D stays in ChargeDensity. | a design discussion when this row comes up in the queue; not blocking anything · `src/BasisSet/PairProjector.C`, `src/ChargeDensity/Imp/CompositeCD.C:240` |

## D-ANCHORDIFF-RUN-PAIRING ✅ (lane G 2026-12-17, lane-g-anchordiff-final; filed and closed the same day at the controller's request)

`scripts/anchordiff` compared a multi-run test (a session, a staged solid, a grid pilot's rounds) run i against run i, and reported
the largest move.  A change that adds a run, such as one more pilot round or a stage, shifts that pairing, so the test's ANSWER was
compared with an intermediate round of the other log.  Lane S's verdict panel (cloud 20261217-214126) against land81 showed
`GPW_MnO2.Γ_U_Shub_Pol_Smear_Kerker_Pulay_ConvergesThroughARefusedFirstIterate_Panel_Long` at +1.363e-4 (runs 6 -> 7).  Its true
move, final against final, is +9.212e-6.

Fix: when the run counts differ, dE is the last Etot against the last, and the line reads `runs a -> b, final-vs-final dE`.  Equal
counts keep the per-run pairing, so an earlier run cannot move unseen behind the last.  The same panel pair then shows two other
tests' true final moves that the pairing had misstated: `GPW_Al.Γ_Imp_Anneal_Anchor_Panel` +7.417e-6 (paired: +3.2e-6) and
`GPW_Na2Box.Γ_Becke_Shub_Pol_OrderLostThrows_Panel` -6.716e-6 (paired: 0).

Gate: the land81 panel log against lane S's verdict panel log; four short and long sweep pairs (land97 vs lane-s-boundary and vs
lane-s-restorecapB, land81 vs land97 short and long) change no line except the run-count-changed ones.

The row as filed:

| [G9] **D-ANCHORDIFF-RUN-PAIRING** (controller 2026-12-17, from lane S's verdict panel) | anchordiff pairs printed Etot lines by INDEX; when a change adds a run (one more pilot round) a test's final energy is paired with an intermediate round and shows a spurious dE (MnO2 RefusedFirstIterate +1.363e-4 vs land81; true final-vs-final +9.2 µHa) | when the run counts differ, compare the LAST Etot of each log and say so; keep the index pairing when the counts match |
## D-DECK-SRP ✅ (lane A 2026-12-17, lane-a-decksrp; plan in the notes folder, laneA-deck-srp-PLAN.md; user ruling (2) on the shared helpers)

`src/Calculation/Imp/Deck.C` (3191 lines, five jobs) is now one unit of `module qchem.Deck` per job, each moved verbatim:
- `DeckJson.C`: the schema, plus `ToJson(SolidSetup)`.
- `DeckResolve.C`: a structure becomes a Material.
- `DeckFiles.C`: --set, revisions, LoadDeck.
- `DeckFactory.C`: the public Vet, Setup, Prepare, Build, View and the Contraction what-if.
- `DeckRun.C`: Run.

What the jobs share is the module `qchem.Deck.Internal`.  Its interface `Internal/Deck.C` holds declarations, the two name tables and
the constants; the only bodies there are the two templates.  Its bodies live in `Internal/Imp/`:
- `DeckHelpers.C`: the refusal, eV, postSCF names, q-meshes, gates and the basis block.
- `DeckAdmission.C`: the factories' and Run's shared steps (AdmitSetup, SetupOf, PrepareOf, AdoptOf, ForBuild, SplitsAtResponse).
- `DeckRelax.C`: relax and displace.

Only the deck's Imp units import Internal; qchem.Deck's interface never does.  So a helper edit recompiles the Imp units and no importer.

The first cut used an internal module PARTITION, `qchem.Deck:Shared`.  The user ruled (2) instead, 2026-12-17: "Yes I think (2) is the
right way to go. ... my pattern is all non-inline definitions stay out of the module interface file."  The branch was rewritten
before landing, so no partition reaches main.  Why the shared job STEPS are Internal and not only the small helpers: a function two modules share must be declared
and defined in ONE module (attachment).  No helper needed a non-exported Deck name.  Each unit imports only what it uses: imports were
dropped one at a time under RelChecked, 278 lines in all.

Measured (CPU seconds for one compile, one at a time, at load ~9): the old `Deck.C` took 26.9 s (20.0 s at load ~3).  The new units:

| Unit | CPU s |
|---|---|
| DeckJson | 12.6 |
| DeckRun | 9.7 |
| DeckRelax | 4.9 |
| DeckFiles | 4.1 |
| DeckFactory | 3.7 |
| DeckResolve | 2.4 |
| DeckAdmission | 2.1 |
| DeckHelpers | 1.9 |
| Internal/Deck | 0.2 |

An edit to one job recompiles 2-13 s instead of 27 s.

Checks:
- `rundeck --check` and `--resolved` on all 82 decks in `decks/`: output identical before and after.
- SERIAL short sweep 2487/2487.
- anchordiff against lane B's serial `statedensity` sweep of the base: 0 movers of 2458.
- RelChecked `allTests` builds.
- A FRESH build directory builds `rundeck` and `UTCalculation` with 0 warnings.

The row as filed:

| [G4] **D-DECK-SRP: `Imp/Deck.C` is one 3125-line TU with five jobs** (lane A 2026-12-16, controller: file it, split later) | `src/Calculation/Imp/Deck.C` mixes the deck's JSON reading and writing (~1400 lines: SCF, accelerator, mesh, run options, postSCF, basis), the materials and inline-structure resolve, path and revision I/O (`LoadDeck`, `WriteRevision`, `ResolveBasisFile`), `Vet`, the relax / displace drivers (`RunRelax`, `Displace`) and `Run` / `Prepare` / `View`.  Any edit recompiles all of it, and a reader hunting the run sequence wades through the I/O.  Split into TUs of the one module: `Imp/DeckJson.C` (FromJson / ToJson), `Imp/DeckRun.C` (Resolve, Vet, Run, Prepare, View, the setup admission), `Imp/DeckRelax.C` (relax, displace); mechanical, 0 movers | when nothing else is in flight in Deck.C · this row |

## DECK-BUILD-FOLD ✅ (lane G 2026-12-19, lane-g-prepare; OpenWork [G4] "`deck::Build` folds into `deck::Prepare`")

- `deck::Build` is GONE: `deck::Prepare` is the one factory door, any kind, stopping before the SCF (its doc now carries Build's: no
  revision claimed, `state.restartFrom` a path, a refused setup or restart THROWS).  The solid case calls `PrepareOf(spec, nullptr)`.
- Observers attach through the neutral `Calculation::OnIteration` after `Prepare` (the binding already attached per Converge; the two tests that
  passed an observer to Build now call `OnIteration`).
- A caller that needs the KIND's own operations (the bridge's bands, band path, level fields; a test's `GridAudit`, `Result`) asks
  `deck::PrepareAs<C>(spec)`: `Prepare` plus ONE checked cast (`RequireFace`, a `FaceMissing` naming the structure on a deck of another kind),
  in the factory module (CLAUDE.md: factories concentrate the concrete associations), never a `dynamic_cast` per caller.  ⚠ It is a cast from
  the generic `Calculation` to the concrete `SolidCalculation`: the alternative was the same cast in ~10 callers, or keeping a second door.
- Moved: `pybind/qchem_bridge.cpp` (plus docs in `qchem_py.cpp`, `qcb_api.h`), `src/Calculation/tests/{Deck,FacadeMatrix,ForceFacade}.C`,
  `IntegrationTests/GPW/{FixedD,MnO,MnO2,NiO}.C`, `CLIapps/gpwprobe.C`; comment and message wording in the Deck implementation files
  ("Prepare takes a path").  qchem-GUI's comments and its one reason string ("deck::Prepare stops at the SCF") follow.
- New gate: `Deck.PrepareAsAnswersTheKindsFacadeAndRefusesAnotherKindByName`; `Deck.BuildStopsBeforeTheSCFAndRunIsBuildPlusConverge` renamed
  `Deck.PrepareStopsBeforeTheSCFAndRunIsPreparePlusConverge`.

The row as filed:

| [G4] **`deck::Build` folds into `deck::Prepare`: one factory shape** (lane A 2026-12-15, the remainder of OOD "Deck: Run / Vet / View", closed; owner lane G, which owns pybind) | `Prepare` (any kind, `unique_ptr<Calculation>`) and `Build` (the solid, `unique_ptr<SolidCalculation>` + a `SolidCalculation::Observer`) are one path already (`Build` = `PrepareOf`), but two doors.  `Build` stays because the binding names it (`qchem_py.cpp`, `qcb_api.h`: the GUI's periodic run) | lane G: move the binding onto `Prepare` with the neutral `Calculation::OnIteration` observer, then retire `Build` (its tests: `Deck.C`, `ForceFacade.C`, `FacadeMatrix.C`, gpwprobe, `GPW/MnO2.C`) · `src/Calculation/Deck.C` |

## ✅ R2.23 -- the atomic Rk cache grows on demand; evict-on-register deleted (closed 2026-12-19, lane H; lane-h-rkgrow 3ec4f85ec)

Each `Cache4` entry records the Level it was built at; the radial caches (Gaussian, Slater, BSpline) state the Level an entry needs now
(`grouper.LMax` over its four exponents / splines), and `loop_4` rebuilds an entry only when its level is below that.  Deleted:
`Cache4::Register`'s sweep, `Cacheable4::isSupported` / `Rk::isSupported` (and its Imp unit), the `Rk::LMax` virtual.  The fix is the row's
"demand-grow", taken lazily per entry rather than by a basis declaring its worst-case `sym_t`: no sweep, no hub face, LMax stays in the
radial layer (Level is a generic size_t in Cache4).  Evidence: UTRadial_BS 121/121; the S5a census identical to main (SL Z92 15475
inserts, SG Z54 99714: an atom registers every channel before its first integral, so nothing regrows today); short tier 2515/2515, 0 of
2486 moved vs land121.  `Cache2::Register` keeps its own isSupported sweep (its only clients return false, never evict): not this row.

The live row, verbatim:

| **R2.23** | Atomic Rk cache sizes by incremental `LMax` discovery + evict-on-register (`Cache4::Register`, `Rk::isSupported`) | Demand-grow: basis declares worst-case `sym_t` at registration, `Rk` grows monotonically, eviction deleted; bit-identical · H2 R2.23 |

## ✅ V-RESPONSE-STATE (closed 2026-12-19, lane H; the work landed 2026-12-13 as land71 + land72)

**Verdict (re-checked against main a9be82e2a).**  All three states the row named are gone from the terms:
- `Vee_Hartree::itsDeltaField` now lives in `VeeResponse` (`Hamiltonian/Internal/Imp/Vee_Fit.C`), an immutable `TermResponse` built once per δ by `VeeLinearisation::ForDelta`; its `GetMatrix` is a pure read.
- `Dynamic_HF_HT_Imp::itsResponseJKs` is deleted (a grep finds no trace).
- `tVxc_DFT<dcmplx>::itsBloch` keeps only the shared sampler pointer (the periodic face of `itsSampler`, set in the constructor); f_xc and δv moved into `LDALinearisation` / its response.  The member was still declared `mutable` though nothing writes it after construction; lane-h-respstate drops the `mutable`.
Stage 1 (land71, 863f47ae5): a response read before its refresh throws (Vee_Response, HF), and HF reads its slot with `.at()`.  Stage 2 (land72, 763186445 + hub snapshot 25a822284, user ruling 2026-12-12 "Approve stage 2"): `tResponse_HT::Linearise(wholeBasis, D0)` returns a `TermLinearisation` the kernel holds, and `ForDelta(δ)` an immutable `TermResponse`; any number of δ may be in flight (gate `ResponseKernel.TwoDeltasInFlightEqualTheSerialPair`).  Both landings: 0 movers in short, long and the day-23 cloud tiers.  Shape note: side-session notes `lane-h-V-RESPONSE-STATE-shape.md`.

The live row, verbatim:

| [G8] **V-RESPONSE-STATE** | The response faces repeat V1.41's disease: `Vee_Hartree::itsDeltaField`, `tVxc_DFT<dcmplx>::itsBloch` (f_xc, δv) and `Dynamic_HF_HT_Imp::itsResponseJKs` are term state keyed on the last δ's serial (lane S 2026-11-06, the V1.41 note).  V1.41's row does not cover them | Decide with V1.41 stage 3 whether `tResponse_HT` takes the same shape; `lane-s-v141-stages-2-3.md` |
## ✅ D-CACHE-BYTES-MATRIXFREE -- the matrix-free 3-centre tables state what their closures hold (closed 2026-12-20, lane G; lane-g-heldbytes 4d64c07c1)

Part (2), the last open piece (the memo half closed 2026-12-15 as `cachePeak.densityProjectionBytes`).  `GPW_Evaluator::Overlap3CTensor` and
`Repulsion3CTensor` built a PRIVATE copy of the fit grid's coarse raster levels in each closure: every `Make*` called
`itsLadder->MakeLevels(grid)` itself, so ten copies per Overlap3C and five per Repulsion3C, all alive as long as the cached projection,
none in any tally (repulsion3C filed 0 B).  Now each producer builds the ladder once, the ten `Make*` take that `const RasterLevels&` and
share its levels, and the record carries `PairProjection::heldBytes`, the producer's own statement of what its closures hold (each coarse
level's evaluator and {G} list, plus the per-level N / ecut lists).  Level 0 is the caller's fit grid and is counted by its owner.
`BasisCache`'s `BytesOf(PairProjection)` adds `heldBytes` to the dense and column bytes.  overlap3C's column headers stay counted: they are
real storage (one `Column` per G), not a stand-in for the closures as the row once supposed.

Evidence: no number moves (the shared levels are the same deterministic `MakeLevels` result, read only): the Si deck's Etot is
-7.115059977 Ha before and after, and the short tier is 2558/2558 with 0 of 2527 moved vs land128.  Si's tally: repulsion3C 0 -> 39.9 KB,
overlap3C 91.1 -> 170.9 KB.  Peak RSS of `GPW_MnO.k222_Uni_Shub_Pol_Smear_Saved_FixedDHoldsItsAnchor` 236 -> 199 MB and its wall 67 -> 32 s,
but the baseline binary was one main older (d605fc82f vs 7d80f6907), so neither is attributed to this change alone.  RelChecked 0
warnings.  Gate: UTLattice_BS `GPW.ThreeCentreTensorsStateTheirSharedLadderOnce` (both tensors state exactly the block ladder's coarse
levels, once).

The live row, verbatim:

| [G9] **D-CACHE-BYTES-MATRIXFREE** (lane G 2026-12-04, seen by the GUI cache reader on Si; controller: "a tally that reports 0 bytes for real storage misleads the RAM accounting") | A GPW block's 3-centre tables are MATRIX-FREE `PairProjection<dcmplx>` realizations, and the cache tally (`BasisCache::Reported` -> `BytesOf(PairProjection)`, `src/BasisSet/BasisCache.C:154`) counts only `dense` and the plane-wave `columns`.  So Si's `repulsion3C` files 1 entry with **0 bytes** (`Repulsion3CTensor`: closures only, `GPW_Evaluator.C` ~272), and `overlap3C`'s 4520 B are column HEADERS with empty `pairs` (`Overlap3CTensor` pushes `{dm,{}}` per G), not the storage.  It is a realization BytesOf CANNOT size, not a missing case: the closures capture real, unowned-by-the-record storage -- each closure's ladder levels (`itsLadder->MakeLevels(grid)`: the level grids, captured per closure) and the SHARED `CollocMemo` (`GPW_Evaluator.C:397`: the last D, its screen and the per-level rho rasters, plus `past` entries up to `Depth()`), which is density-sized and invisible to every RAM figure (the cache tally, and so the GUI's and any footprint reading of it)  **MEMOS COUNTED (lane G 2026-12-04, lane-g-memodepth):** each GPW replay memo files the CHANGE of the bytes it holds after every Store under the report's `cache` (`densityMemoBytes` / `foldMemoBytes`, and `gatherMemoBytes` until GatherMemo's deletion on 2026-12-05; counted once at the owning memo), so a run totals what they hold; gate `CalculationFacade.AGPWSolidsReplayMemosFileTheBytesTheyHold`; the GUI's cache line shows them.  REMAINING: the closures' ladder levels (unmeasured), and a `heldBytes` on the matrix-free realization itself (overlap3C's header bytes)  **(lane G 2026-12-06)** the GPW memos are DELETED (D-COLLOCMEMO-DENSITY-STATE ✅), so `densityMemoBytes` / `foldMemoBytes` are no longer filed; their state now lives in each density's `ProjectionMemo` (tComposite_CD: per projector ContentKey, the ρ̃ map, the raster, and the GPW level stage -- every ladder level's raster plus rung B's), which NO tally counts yet: it dies with the density, so it is transient, but it is the largest uncounted density-sized state left.  Next: the density files what its memo holds under `cache` as it stores (counted once, at the owner)  **MEMO PEAK FILED (lane G 2026-12-15, lane-g-cachepeak; controller ruling option B):** the memo is transient, so it is a PEAK, not a total: `tBlocked_CD::Project` files what its memo holds after each store with the new `report::Max` as `cachePeak.densityProjectionBytes`, in the scope open at store time (nothing at destruction, no side channel), measured by the new dispatching `Projections::HeldBytes()` (vector values; ΔG_Map nodes with libc++'s 32-byte tree header; a ladder stage's level and rung rasters).  Its own object beside `cache`, because readers TOTAL `cache` over places and a peak must be read as the MAX.  Gates: UTCommon `Reporting.MaxKeepsThePeakFiledInItsScope`, UTHamiltonian `DensityProjectionMemo.TheMemoFilesThePeakBytesItHoldsAtStoreTime`.  REMAINING: only (2), a `heldBytes` on the matrix-free realization (the closures' ladder levels; overlap3C's header bytes) | (1) MEASURED (lane G 2026-12-04, scratch instrumentation, not committed; max held bytes per memo object, summed): Si diamond deck (rundeck, 10 iterations): colloc memos 1.63 MB (4) + gather memos 1.23 MB (3) = **2.9 MB of a 54.6 MB peak RSS (5%)**; GPW_MnO.k222_Uni_Shub_Pol_Smear_Saved_FixedDHoldsItsAnchor (short tier): gather memos 59.2 MB (8) + fold memos 29.4 MB (2) = **88.6 MB of a 435 MB peak (20%)**, none of it in any tally.  So it matters on a real solid.  NOT measured: how many ladder levels the cached closures keep alive -- MnO makes 329 `MakeLevels` calls of 5 new levels / 25,505 G vectors each (~0.6 MB of G lists per call), Si 90 calls of 2 levels / 3424 Gs; each closure builds its own; (2) the fix: the producer, which knows what it captured, states it -- a `heldBytes` value on the realization (one-of-N rule: the record carries it, the dispatcher reads it), counting SHARED storage (the memo, levels shared across the Coulomb and overlap closures) ONCE, at the owner, not per closure; overlap3C's header bytes then drop out.  (The memo's density state is its own row, D-COLLOCMEMO-DENSITY-STATE, below.) · `src/BasisSet/BasisCache.C`, `src/BasisSet/Gaussian/Lattice/Imp/GPW_Evaluator.C` |

## ✅ D-NAN-SWALLOW-GATE -- every test's max-error gate propagates a NaN (closed 2026-12-20, lane A; lane-a-nanswallow in land128, lane-a-nancalc d0f162f17, lane-a-nangauss 4c8427ad6)

`qchem.NanMax` (`src/Common/NanMax.C`): a max that returns NaN when either side is NaN, so `EXPECT_LT(diff, tol)` FAILS on a NaN quantity
instead of passing on the previous max.  Swept mechanically (`std::max(m, std::abs|fabs|norm(...))` -> `qchem::NanMax(...)`, tolerances
unchanged) in three batches as the branches in those files landed: the bulk in land128 (nanswallow), `src/Calculation/tests` (23 sites in 7
files, land132; ForceFacade.C by lane B in land131), and the last batch (BasisSet/Gaussian tests, GPW_UT.C, SinglesSampler.C, the M2 Expm
loop: 195 sites in 19 files).  No gate went red: no NaN was hiding in a passing test.  Checked in the same pass: Blaze's `max(abs(v))` is not
NaN-safe either (scalar max `a<b ? b : a`); its one test site, DiracHydrogen.C's residual gate, now loops through NanMax.  The PRODUCTION
side of the same pattern is the new row D-NAN-SWALLOW-PROD (`doc/Records/NanSwallowProdSurvey.md`).

The live row, verbatim:

| [G9] **D-NAN-SWALLOW-GATE** (lane A 2026-12-20, found on the Ne LDA atom kernel gate; controller: "if other gates can pass on NaN, add a CleanCode row"; **helper + sweep DONE on lane-a-nanswallow** except the 25 DEFERRED files: `src/BasisSet/Gaussian/tests` (15), `src/Calculation/tests` (8), `GPW_UT.C`, `SinglesSampler.C` -- lane S / B / G branches in them; run `nansweep` there when they land) | A max-error gate written `diff = std::max(diff, std::abs(a-b))` DROPS a NaN element: `std::max(d, NaN)` returns d, so a NaN quantity reads as a perfect 0 and the `EXPECT_LT(diff, tol)` passes.  It bit once: dropping VWN's 1e-12 kernel cutoff made the atom kernel NaN in the tail and `ResponseKernel.Ne_LDA_*` printed `max|analytic-FD| 0` and PASSED (fixed in `src/Response/tests/Kernel.C` by a NaN-propagating `NanMax`, 1b26822e7).  The pattern is everywhere: 319 sites in 77 test files (`grep -nE "=\s*std::max\(\s*\w+\s*,\s*std::(f?abs|norm)\("`; most in GPW_UT 36, ForceFacade 30, M_GeometryDerivatives 21, M_PG_BoxWalk 19, M_TransitionCollocation 17, M_LatticePullback 13, SinglesSampler 10).  Not every site is a gate, and not every operand can be NaN. | One shared NaN-propagating `MaxAbs`/`NanMax` in a test-support module (beside `qchem.SCFCap` in `src/Common`, which both test mains already import), then ONE mechanical sweep of the 77 files by one lane when nothing touches them, the gates' tolerances unchanged.  Unverified: whether Blaze's `max(abs(A-B))` propagates NaN (check it in the same pass).  Cheap interim habit for new gates: `NanMax`, or `ASSERT_TRUE(std::isfinite(diff))` before the `EXPECT_LT` |


## D-NAN-SWALLOW-PROD -- CLOSED 2026-12-21 (lane S; land133 + land134)

The high-risk groups landed in land133 (stage-lane-s-nanprod 2fa0a0870), the rest in land134 (stage-lane-s-nanrest 2ecf7a023): every max / min the survey `doc/Records/NanSwallowProdSurvey.md` kept now goes through `qchem::NanMax` / `NanMin`, so a NaN iterate fails its gate instead of passing it.

The live row, verbatim:

| [G9] **D-NAN-SWALLOW-PROD** (lane A 2026-12-20; controller: "The same pattern in PRODUCTION code matters more than in tests"; the test-side row D-NAN-SWALLOW-GATE is CLOSED, `doc/Records/CleanupHistory3.md`) | A max taken as `m = std::max(m, std::abs(x))` (or Blaze's `max(abs(v))`, `max_element`, `std::max({..})`, `if (d>m) m=d`, a `std::min` of a smallest gap) DROPS a NaN, so a gate `m < tol` PASSES on a NaN iterate.  The survey (`doc/Records/NanSwallowProdSurvey.md`, file:line and the risk per site): 268 hits in `src/` outside tests, 91 kept in 50 groups.  Most severe: the SCF Δρ gate under `Measure::MaxΔD` (`IrrepCD.C:660` `GetMaxChangeFrom`, `Blocked_CD.C:590`: a NaN D reads as converged); the outer +U loop (`SolidCalculation.C:4584`: a NaN U estimate sets converged); the D3 settle test (`Dispersion.C:60-61`); the geometry stop rule (`Minimize.C:13`, saved only by the Rms check); every grid / mesh pilot distance (`AtomCalculation.C:868`, `MoleculeCalculation.C:960-970`, `SolidCalculation.C:3268-3540`: a NaN term reads as distance 0, the climb stops) and the grid audit (`GridAudit.C:69`, `SolidCalculation.C:2615`: an all-NaN ΔH skipped as identical).  Then the accelerators (DIIS error scale `SCFAcceleratorDIIS.C:136`; the GDM line search's running `std::min`, `SCFIterator.C:1309-1539`), the response solver's scale guard (`Solver.C:76, 102`: a NaN δD returns zero), the conditioning / λ_min readings (`Conditioning.C:81`, `NearNullSubspace.C:74-75`, `OrthoDropFloorPolicy.C:74`), refusals that accept a NaN (`SCFState.C:721`, `LASolverLapack.C:207`, the response audits), and the density-aware screen (`PG_Cart_MnD/Evaluator.C:3270`: a NaN |D| screens the term out, hiding the NaN). | NOT fixed (controller sequences it).  Route each gate's max through `qchem::NanMax` (move it from test-support to a production home, `src/Common`) or check `isfinite` before the gate; one gate per commit for the stop gates (a NaN must now FAIL the stage, with a named reason, never read as converged).  First: a follow-up grep for `if (d>m) m=d` and `std::max({` (the survey did not search them on their own) |


## D-UMBRELLA-RETIRE -- CLOSED 2026-12-21 (lane G, lane-g-runcontrolos)

What landed:
- `src/Umbrella/` (qcUmbrella, `export module qchem;`) and its one importer `IntegrationTests/M_Umbrella.C`
  (`DZVP_H2O.HF_ConvergesThroughTheUmbrellaImport`, a compile check plus an HF SCF) are deleted;
- qcUmbrella is dropped from the qcGPW_Harness, qcPW_Harness and ITMain links and from `src/CMakeLists.txt`;
- the stale pointer comment in `IntegrationTests/Molecule/Harness.C` is gone.

pybind/ never referenced it, and nothing else said `import qchem;`.  ctest -N: 2699 → 2698, short 2615 → 2614, exactly the one case.
`doc/diagrams/library_dag.svg` was regenerated (28 libraries).

The live row, verbatim:

| **D-UMBRELLA-RETIRE** (user 2026-12-21, on doc/diagrams/library_dag.svg: "qcFrontEnd and qcUmbrella both look superfluous.  Or they need better names"; ruled the same day: "Yes I agree with you") | `qcUmbrella` (`src/Umbrella/Umbrella.C`, `export module qchem;`, the one-import consumer front door) has ONE importer, `IntegrationTests/M_Umbrella.C` (a compile check); pybind/ and the GUI do not use it, and qcGPW_Harness / qcPW_Harness link it without importing it. | Retire it: delete `src/Umbrella/` and `M_Umbrella.C`, drop qcUmbrella from both harnesses' links and the root CMake, regenerate `doc/diagrams/library_dag.svg`.  A single front-door import, if pybind ever wants one, belongs in pybind/ (binding-owned).  Build-only, no number can move.  Owner: lane G. |

## D-FRONTEND-NAME -- CLOSED 2026-12-21 (lane G, lane-g-runcontrolos)

What landed:
- library qcFrontEnd → **qcRunControlOS**;
- module `qchem.FrontEnd.RunControl` → **`qchem.RunControlOS`**;
- file `CLIapps/FrontEnd/RunControlFrontEnd.C` → `CLIapps/RunControlOS/RunControlOS.C`;
- ITMain's `IntegrationTests/RunControlFrontEnd.C` → `IntegrationTests/RunControlOS.C`;
- importers `gtestmain.C` and `rundeck.C` updated.

Beyond the row's list, since "FrontEnd names none of it", the class and its namespace went too:
`qchem::frontend::FrontEndRunControl` → `qchem::RunControlOS`, and `qchem::frontend::ParseControlLine` → `qchem::ParseControlLine`
(no clash).  So the gtest suite is now `RunControlOS.*` (3 cases, the same count).  qcRunControlOS still links only qcCommon and
re-exports the abstract `qchem.RunControl` face.

Same branch, a user ruling the same day ("Yes to both"): qcAD stops linking qcCommon.  Its TUs import `qchem.Types` (qcMath) and its own
modules only.  UTAD now links qcCommon directly, because the shared `Common/tests/gtestmain.C` imports `qchem.FPTrap` / `qchem.SCFCap`.
The other qcAD consumers (qcBasisSet, UTCalculation) take qcCommon through their other libraries.

The live row, verbatim:

| **D-FRONTEND-NAME** (user 2026-12-21, same message; ruled: "qcRunControlOS is a good name for me") | `qcFrontEnd` (`CLIapps/FrontEnd/RunControlFrontEnd.C`, module `qchem.FrontEnd.RunControl`) is the OS side of run control (signals, the pid-keyed control directory, the heartbeat) shared by rundeck and ITMain, kept out of libqchem behind the abstract `qchem.RunControl` face.  The job is sound; "FrontEnd" names none of it. | Rename the library `qcRunControlOS` and the module `qchem.RunControlOS` (file to match; ITMain's `IntegrationTests/RunControlFrontEnd.C` and `gtestmain.C`, `rundeck.C`), regenerate `doc/diagrams/library_dag.svg`.  Build-only.  Owner: lane G. |

## D-TEST-TMP-LEAK -- CLOSED 2026-12-22 (lane H, lane-h-tmpleak)

What landed:
- a new test-support library, qcTesting (`src/Testing`), module `qchem.Testing.Scratch`: `qchem::testsupport::ScratchDir`, an RAII
  directory `<temp_directory_path()>/qchem-test-scratch/<Suite.Name>[.tag].<pid>.<serial>`.  Its destructor removes it unless the
  running test (or, outside a test body, its suite) failed; then it is kept and printed as `[scratch kept] <path>`.  `File(leaf)` gives
  the string paths the state, deck and basis APIs take.  `SweepStaleScratch()`, called by the four gtest mains, removes what crashed
  or killed runs left under the root (older than a day).  The namespace is `testsupport`, not `testing`: in a file that says
  `using namespace qchem`, gtest's `testing::` would be ambiguous.
- every test exe links qcTesting; UTCommon's `ScratchDir.*` cases check the naming, the removal and the sweep's age cut.
- every writer is converted (about 30 test files):
  - the per-file `TempPath` / `StatePath` / `TmpDir` helpers are gone, and each test declares its own ScratchDir;
  - suite-level caches (SolidState's SavedState, CrystalOrbitals' Si runs, NaF's restart fixture) hold theirs in a `shared_ptr`,
    removed at process exit;
  - the RAII helpers (Gaussian94 ScratchFile, StructureData TempLibrary, AuditFootprint MockTree, the panel deck runner) own one as
    a member.
- not converted, on purpose: the cold gates' `RefreshPath` (a vendored-state refresh that a human copies; long and panel tiers), and
  RunControlOS's default save path (written only on a stop).

Gate: a short sweep with `TMPDIR`/`TEST_TMPDIR` on a fresh directory (so other lanes' concurrent sweeps on the shared /tmp could not
blur it) ran 2639/2639.  Afterwards the scratch root was empty and no `.h5` was anywhere.  What remained were 4 content-hashed
`qchem-inline-bases/*.bsd`: the library's deck inline-basis cache, a bounded set, not a test leak.  Anchordiff vs land138: 0 movers of
2605.  RelChecked allTests builds.

The live row, verbatim:

| **D-TEST-TMP-LEAK** (controller 2026-12-22, from two sweep reds) | Tests write HDF5 states to `/tmp` under PID-suffixed names (`ck1_si_m0_r.<pid>.h5`, `crystal_orbitals_*`, `naf_restart_*`, `<pid>_facade_matrix_h2o.h5.tmp`, ...) and never remove them.  `/tmp` is a 7.5 GB tmpfs (RAM): by 2026-12-22 it held 12,463 such files, 3.3 GB, and the land139 short sweep lost 8 save/restart tests and lane S's S3 sweep one (`HDF5 (...): cannot create the file`).  Controller deleted the >6 h-old ones (back to 27 %). | One RAII scratch directory per test (e.g. `qchem::testing::ScratchDir`, under `$TMPDIR` or the build tree, removed in its dtor, kept and printed on failure), used by every test that writes a state; a ctest fixture or the gtest mains sweep leftovers older than a day.  Test-only, build-only. |
## D-NANMAX-HOME -- ✅ CLOSED 2026-12-22 (land139, lane B module review qcCommon E1, 8d2a07d05)

| **D-NANMAX-HOME** (user 2026-12-21, on the library DAG: "Possibly becuse there are some math items showing in qcCommon: FPTrap.C, NanMax.C ?"; ruled "Yes to both, log the NanMax row") | `qchem.NanMax` (`src/Common/NanMax.C`: the NaN-propagating max / min every max-error gate uses) is pure numerics in qcCommon, so a library wanting NaN-safe maxima on Blaze objects must link qcCommon for it.  Importers today: 13 libraries plus IntegrationTests.  FPTrap stays (it sets the process FP environment: run-time machinery, not numerics). | Move it to qcMath (module name may stay `qchem.NanMax`); re-point the importers' links where qcCommon was only there for it; regenerate `doc/diagrams/library_dag.svg`.  Build-only. |

Verdict: `qchem.NanMax` moved to qcMath (module name kept); its tests moved to the new UTMath; no library link changed (every importer already linked qcMath).

## V-RUNPOLICY-IN-LIBRARIES -- ✅ CLOSED 2026-12-22 (lane B, lane-b-qccommon: 22a765553 RunPolicy, f883ec5df Accuracy)

| **V-RUNPOLICY-IN-LIBRARIES: libraries import the policy module** (user 2026-12-21, same ruling) | `qchem.RunPolicy` ("THE ONE PLACE A RUN'S DEVIATIONS FROM CP2K ARE DECIDED AND NAMED") lives in qcCommon and is imported by library code: qcChargeDensity (`DensitySampler.C`, `Internal/DensitySampler.C`, `Internal/Imp/DensitySampler_Singles.C`) and qcHamiltonian (`Types.C`), besides Calculation.  CLAUDE.md: "Policies live only in the policy layer ... never inside a library."  The D-MUTABLE-STATICS-RUNPOLICY work already turned the process-wide reads into typed values handed in, so what remains is the TYPE's home: a library should see a plain typed option (e.g. the Hubbard eigen form, the mixed-ρ flag) defined with the library, and the policy layer maps RunPolicy onto it. | Survey each library import: what the library reads, and the typed option it should own instead.  RunPolicy then moves up to the policy layer (the qchem library) and leaves qcCommon.  Bring the option types to the user if any touches a tier-1 hub.  **RULED 2026-12-22** (user, lane B's session, "yes those sound like good sensible moves to me"; "Yes, add it" for Accuracy): RunPolicy up to the qchem library, `XCSourceRoute` to qcChargeDensity; `qchem.Accuracy` up beside `RunOptions`, with `GridAccuracy` taking eps as a number instead of inheriting `AccuracyTarget` and the 1e-5 default moving to `RunOptions::accuracy`; a library that takes eps takes it as a REQUIRED argument (no default; "no target" only explicit, and refused with a To-fix where a target is needed).  Lane B, on the small qcCommon branch after `c_light`, from a main holding lane-h-libasis.  Record: `doc/Records/ModuleReview_qcCommon.md`, Step 3 rulings. |

Verdict: `qchem.RunPolicy` moved up to the qchem library (src/Calculation); the one piece libraries read, `XCSourceRoute`, is now
`qchem.XCSourceRoute` in qcChargeDensity, and `Hamiltonian/Types.C` re-exports only it (hub snapshot: one line).  `qchem.Accuracy`
moved up beside `RunOptions`, its 1e-5 default the named `kDefaultAccuracyEps`; `GridAccuracy` no longer inherits `AccuracyTarget`:
it splits into `GridCalibration` (the empirical calibrations, `RunOptions::solid.accuracyCalibration`) and `GridAccuracy(eps, calibration)`
with eps required (`NoTarget` explicit), combined in ONE policy function (`SolidSetup`'s `GridAccuracyOf`).  No library imports either
module now.  No deck key changed.  Record: `doc/Records/ModuleReview_qcCommon.md`, rows Q3 and Q4.

## V-STATE-SELF-SAVE -- ✅ CLOSED for the state file 2026-12-25 (lane B, StateSink steps 1-5); the in-memory snapshot stays live

The live row, verbatim:

| [G3] **V-STATE-SELF-SAVE** (user 2026-12-14, on lane B's blocked-WF note Q8: *"save restore is not a solid specific thing at all.  It should be structure neutral.  If you want save the charge density then don't try pry the D/W out of the CD, do Chargednsity->SaveMe(some HF5 file handle)."* and *"geometry-step this is a structure neutral process."*; logged here at the user's word: *"I think it is actually an OOD_SOLID item."*) | **SCFState pries D out of the orbitals; the objects should save themselves.**  Save is already one shared module (`qchem.SCFState`, HDF5 only in `Imp/SCFState.C`), but `BlockD` (Imp/SCFState.C:260) down-casts each block's orbitals to `TOrbitals<U>` and rebuilds D = Σ f c c† (and W) itself, never asking the density.  RESTORE has a shared core (ReadState → CompareFingerprints → CheckedBlockedDensity) but three near-copy entries (AtomCalculation.C:557-624, MoleculeCalculation.C:1247-1313, SolidState RestoreDensity).  The GEOMETRY CARRY has a shared path (CarryToMovedAtoms / LowdinCarry on a SavedState, the solid's only one) and a molecule-private second one (MakeCarry → `BlockDensities`, MoleculeCalculation.C:458, the same Σ f c c† with its own cast): duplication, not physics.  Truly structure-specific: the solid's k-blocks (BZ weight, the k extra), the cell/GPW fingerprint entries, the Shubnikov spin-pair restore.  W is smuggled to forces as a ChargeDensity (`Hamiltonian::Forces(const tDM_CD<T>* W)`, Hamiltonian.C:409/504).  **Real vs complex is NOT a structure property** (user 2026-12-14: *"we should code as if structure and {double,dcmplx} are orthogonal concepts"*): no path may assume solid = dcmplx, molecule/atom = double.  **RE-CONFIRMED 2026-12-23** (controller, user-approved "yes, fold in the scalar fix and add the row"): `WriteState` (Imp/SCFState.C ~line 320) still forms D itself from the orbitals' coefficients and occupations (`D[a*n+b] += f*c[a]*conj(c[b])`), which also departs from "D never leaves the density's own contraction engine" (the IrrepCD ruling of 2026-12-19, V-BLOCK-DENSITY-SEAL): the density should hand its D to the state writer, or write itself.  LOG ONLY.  **GENERALIZED 2026-12-23** (user: *"something like void ρ::Save(ostream& or file& or something generic like that) const;  The same should apply for other classes that need to save internal/encapsulated data."*; on the abstract sink: *"StateSink& is our abs. interface?  If yes that is perfect."*): the design note **doc/StateSinkDesign.md** (faces, drivers, who saves what, the hub faces, restore, scalar per block, placement, file layout) is the plan this row waits on. | Design (lane B's sketch, for discussion before code): each object writes its own part one level in, as the run report does -- the facade the fingerprint + summary, the WF its orbital blocks (C, ε, f per irrep), the CD its D blocks (it holds them; no cast), the basis S; restore mirrors it; the carry is a CD→CD hand-off `CarryOnto(new basis)` with old/new S from the basis.  Needs a qchem-owned file-group face (e.g. `qchem.StateFile` over HDF5, no H5:: type leaks) and hub faces on ChargeDensity (write, read/factory, carry) and WaveFunction (write, read): DESIGN DISCUSSION first.  RULED 2026-12-14: `GetChargeDensity()` → `MakeChargeDensity()` (a misnamed Make); `WaveFunction::MakeEnergyWeightedDensity()` → BlockedMatrix, distinct from D and from any charge density (*"it is distinct from D or charge densities"*), and `Hamiltonian::Forces` takes W as that matrix (*"yes that is fine"*); `MakeDensityMatrices()` dropped (the CD holds D).  Lands with lane B's blocked-WF stage c3 or after it · lane B note lane-b-blocked-lasolver-wf-cd-DESIGN.md + this row |

Verdict (`doc/StateSinkDesign.md` §8 has each step's evidence):
- step 1 70a20ffb2, step 2 1cf6f352e, step 3 35ebafb1e (land161), step 4 86a7c2401 (land163), the structure 9d27883ab, step 5 e8b549917.
- every object writes its own part through the abstract `StateSink` (library qcState): the density its D, the wave function and its orbitals
  C / ε / f, the basis its block description, the structure its sites, cell and k divisions.  `WriteState`'s cast and its Σ f c c† are gone.
- each saved matrix keeps the scalar its block had (`SavedMatrix`, one of real or complex): no path assumes solid = dcmplx.
- one restore for every kind (`tCalculation<T>::RestoreStart`, `RestoredDensity<T>`); the atom's, the molecule's and the solid's copies are gone.
- the geometry step moves its live density (`tDM_CD::MoveOnto`); forces take W as a `BlockedMatrix`.
- left live: `SnapshotState`'s own Σ f c c† (the row that stays in `doc/OOD-SOLID-Cleanup.md`).

## D-DOXYGEN-WARNINGS -- ✅ CLOSED 2026-12-25 (lane B, a8efd3e8a)

The live row, verbatim:

| [G9] **D-DOXYGEN-WARNINGS** (user 2026-12-24, from `dox.out`) | Doxygen 1.15 prints 2 errors and 135 warnings.  The 2 errors (light and dark formula runs) are ONE formula: `\f$[\,\a lower,\a upper\,]\f$` at `src/Hamiltonian/Internal/HamiltonianTerm.C:261`; inside math `\a` reaches LaTeX as its accent command ("Please use \mathaccent"), so no formula image is made.  texlive-full is installed (2026-07-22): nothing to install.  The warnings, largest groups: template arguments written bare in prose (`<double>` 10, `<dcmplx>` 7, `<Operator>` 3: read as HTML tags; put them in backticks), undocumented parameters (Gaussian / Lattice basis classes, 12), `\f` without `$` (5), recursive or unresolvable `\copydoc` (12, `PairProjector<double>` among them), unresolved `\ref` (~10). | FORMULAS ARE MATHJAX since 2026-12-24 (user: "Please switch to MathJax, good find."): no LaTeX run, no `form_*.png`; `doxygen Doxyfile` takes 12 s with 0 errors, and a bad formula shows red on its page (find one with MathJax's `tex2mml`: `mathcolor="red"`).  The pages draw offline: MathJax 3.2.2 is bundled in `third_party/mathjax` (user 2026-12-24: "Yes, go ahead and bundle the SVG version."; its README lists the commands that would need a file not bundled, e.g. `\boldsymbol`).  The one bad formula is FIXED on lane S's branch (90d45d717, "[\a lower, \a upper]" out of math mode) and reaches main with its landing; the warning sweep is comment-only in interface units, so it rides a landing that already rebuilds most of the tree (R7's `Symmetry::Label()`), never one of its own.  Done = `doxygen` with 0 errors and the warning count down to the deliberate ones, listed here. |

Verdict: `doxygen Doxyfile` prints 0 errors and 9 warnings (134 before; 80 source files, comments only outside qcCommon's periodic table).
The 9 left are deliberate, all in `Imp/` files, where Doxygen's parser cannot match a definition to its declaration and nothing is lost
from the pages (the declaration carries the text):
- `PG_Spherical_MnD/Imp/Evaluator.C:89,225`: a trailing return type naming a nested type (`auto X::f() const -> GroupPairΩ`);
- `LASolver/Imp/Factory.C:49-52`: explicit instantiations of two free templates;
- `SCFIterator/Imp/SCFIterator.C:223,227,2377`: constructor definitions, with template-dependent parameter types.
Two rules learned: a function's parameters are documented EITHER by `\param` lines OR by inline `//!<`, never both (Doxygen keeps only the
inline ones and warns about the rest); a template argument or a `<placeholder>` in prose goes in backticks, since `\c <X>` is still read as HTML.

## D-DOXYGEN-CLASS-SAMPLES -- ✅ CLOSED 2026-12-25 (lane B, a8efd3e8a)

The live row, verbatim:

| [G9] **D-DOXYGEN-CLASS-SAMPLES** (user 2026-12-25: "Actually what I was missing is code samples for some classes: Iterators and SlotMap (and possibly others)") | Every qcCommon module has its `\code` sample, but in the MODULE's doc block, so Doxygen shows it on the module page only: no class page in `src/Common/*.C` has one (checked in the sources, and on the SlotMap family's built page).  `Iterators.C`'s four classes have no `//!` text at all, so their class pages are empty. | RULED by the user the same day: "maybe modules is the better place for code samples (typically more 'stuff' available to demo in a module).  IN most cases maybe just link to module demos from the class section?"  So the samples STAY in the module block, each under an `\anchor <module>_usage`, and every class a client uses directly gets one line, `\ref <module>_usage "Sample"`; a class gets a sample of its own only where the module's does not show it (check `OnceSlot`, `InstanceSlotMap`, `LazyLock`).  Tried with doxygen 1.15 on SlotMap: the anchor links to the sample on the module page; `\ref qchem.SlotMap` does NOT (it resolves to the CLASS qchem::SlotMap).  Turn the `Iterators.C` comments into `//!`.  Comments only, but in interfaces every library imports: do it WITH the Streamable removal and D-DOXYGEN-WARNINGS, one rebuild · owner lane B · `src/Common` |

Verdict: every qcCommon and qcState module has an `\anchor <Module>_usage` at its sample, and each class a client uses directly links to it
(`\ref <Module>_usage "Sample"`, 37 class pages).  Eight classes the module's sample does not show have a short one of their own, taken from a
real call site: `OnceSlot`, `InstanceSlotMap`, `LazyLock`, `SubRun`, `ConsoleScope`, `Row`, `Scope`, and `Phase`.  `Iterators.C`'s four classes
have descriptions.  Found on the way: `TimingWindow`'s description sat on `TimingGroup` (the struct had been inserted between the two); moved back.

## D-PERIODICTABLE-NAMES -- ✅ CLOSED 2026-12-25 (lane B, a8efd3e8a)

The live row, verbatim:

| [G9] **D-PERIODICTABLE-NAMES** (user 2026-12-25, the second qcCommon review: "rename PeriodicTableSaito->PeriodicTable"; "OrbitalRecordSaito and ElementRecordSaito are internal, they don't need to be mentioned in the doxygen output"; "None of the member functions ... are showing up in the docs") | The class is exported as `PeriodicTableSaito`, though its data comes from six sources.  Its two record structs are exported, though only its private member, its Imp and two printers use them.  The member functions ARE in the docs, on the CLASS page; the module page, where a reader lands, lists only the class name (the same trap as D-DOXYGEN-CLASS-SAMPLES), and the class has no brief. | Rename the class (users outside `src/Common`: two atom-configuration tests, one comment in `src/Mesh/BeckePartition.C`; clients use `thePeriodicTable()`); stop exporting the two structs, their `operator<<` with them, and hide them from Doxygen; give the class a brief and `GetSymbol`, `GetNumUnpairedElectrons`, `GetMaxL` a line each; link the module page to the class's member list, as every one-class module page should.  WITH the Streamable removal, one rebuild · owner lane B · `src/Common/PeriodicTable.C` |

Verdict: the class is `qchem::PeriodicTable`; the two record structs are no longer exported and do not appear in the docs; their two printers had
no caller and are deleted.  The class has a brief, every member a line, and the module page links to the member list.  The GUI's
`viz-demo/doc/NanobindBindingPlan.md:47` still names the old class: flagged to its owner, not edited.

## D-DOXYGEN-FILES-TWICE -- ✅ CLOSED 2026-12-25 (lane B, a8efd3e8a)

The live row, verbatim:

| [G9] **D-DOXYGEN-FILES-TWICE** (user 2026-12-25: "I am navigating from group__qcCommon.html and not being careful about which list (Modules or FIles) I am navigating from.") | A library's page lists every module twice, under Modules and again under Files: each interface file holds one module, and both its `\file` block and its module block say `\ingroup`.  The file pages carry no sample and no class list a reader wants. | Drop the `\ingroup` line from the `\file` blocks and keep the module's, so a library page lists Modules only.  Tried on qcCommon in a scratch copy (doxygen 1.15): the Files section is gone and all 17 modules stay.  First move any text only the `\file` block has (e.g. `SlotMap.C`'s two disciplines and threading) into the module block.  Every library, comments only: WITH the Streamable removal, one rebuild · owner lane B · `src/*/` interface units |

Verdict, with a correction: "every library" was wrong.  Only qcCommon (17 units) and qcState (4) have a doc block for the MODULE; the other 437
units have only the `\file` block, so dropping its tag would have emptied their library pages.  In the 21, the text only the file block had moved
into the module block under "Design", and the file block lost its `\ingroup`: the qcCommon and qcState pages list Modules only.
`scripts/library-groups` (ctest LibraryGroupAudit) now asks for exactly one tag per unit: in the module's doc block when it has one, else in the
`\file` block; so a library whose modules get doc blocks later moves over the same way.

## V-TERM-NAME-FROM-WRITE -- ✅ CLOSED 2026-12-25 (lane B; the residual landed with StateSink step 3, land161)

The live row, verbatim:

| [G4] **V-TERM-NAME-FROM-WRITE: a Hamiltonian term is NAMED by printing it** (user 2026-12-22, lane B's session, "Yes, record it", from the qcCommon review's Streamable question) | `CollectResponse` (`src/Hamiltonian/Internal/Imp/HamiltonianImp.C`) and `Mixed.C`'s missing-response list stream a term through `Streamable::Write` into a string to name it in a refusal: a debug dump used as a label, so a reworded `Write` changes a user-facing message and the name is whatever the term chose to print.  The client wants the term's NAME (`<Operator>_<Theory>[_<Variant>]`, CLAUDE.md naming).  Streamable itself is RETIRED as the Reporting split's last step (user 2026-12-22, "I think it has mostly been eclipsed by the Report concept" ... "Yes, retire it as the last step"): after this row and R5, each face drops the base (face list to the user first; three are tier-1 hubs). | **RESIDUAL (2026-12-24)**: `CollectResponse` and `MissingδF_δD` use `Name()` now, but `Mixed.C:91` `NameOf(t)` still names a child by streaming it (its refusals :135-166 and its child listing :219): five calls become `t.Name()`, no hub change; lane B rides it in StateSink step 3's landing (no sweep of its own).  **RULED 2026-12-22** (user, "Yes for both"): a pure `Name()` on the three Hamiltonian term faces, the canonical `<Operator>_<Theory>[_<Variant>]` name; the snapshot commit cites the ruling.  (Was: design note with V-MIXER-HOME's, to the user first (a query on the Hamiltonian term face, tier-1 hub): a `Name()` returning the term's canonical name, its callers moved off `Write`.  Record: `doc/Records/ModuleReview_qcCommon.md`, Step 3 rulings (Streamable).) |

Verdict: `Mixed.C`'s `NameOf` is gone and its refusals and child listing ask `t.Name()`.

## V-HAMILTONIAN-TERM-BASE -- ✅ CLOSED 2026-12-25 (lane B, 1dcdd7b36)

The live row, verbatim:

| [G4] **V-HAMILTONIAN-TERM-BASE: the three term families share no base but `Streamable`** (user 2026-12-24, lane B's session: "This sounds like a design flaw, they should all derive from something like HamiltonianTerm.") | `tStatic_HT`, `tDynamic_HT` and `tDynamic_HF_HT` (`src/Hamiltonian/Hamiltonian.C`) each declare the same five members with the same signatures (`GetEnergy`, `IsVirialValid`, `PreservesReal`, `Role`, `Name`), and their only common base is `Streamable`.  So `TermView` (`src/Hamiltonian/Internal/HamiltonianImp.C`) rebuilds a common base by hand: three typed pointers, a `Family` tag, and a `const Streamable*` that every capability cross-cast starts from (`As<Face>()`, and the force / virial `RequireFace<tGeometryGradient_HT>` / `tStrainGradient_HT` in `HamiltonianForces.C`).  A debug printer is doing a base class's job, and it blocks R7 (retire Streamable). | a data-free virtual base `tHamiltonianTerm<T>` carrying those five members, which all three families derive from; `TermView` keeps the family pointers for the block faces (they differ), its `itsAny` becomes `const tHamiltonianTerm<T>*`, `Role` / `Name` / `GetEnergy` forward without the family switch, and the cross-casts start from it.  Streamable stays a sibling base until R7.  The Hamiltonian is a tier-1 hub: the diff (the new face and the five hoisted declarations) goes to the user before landing; the snapshot commit cites the ruling.  TIMING: opens R7 after StateSink step 5 (user 2026-12-24 left it to lane B, "You decide"; StateSink steps 3-4 are hub changes in flight and nothing is blocked by the current shape).  NOTE: no cast goes BETWEEN the three families (checked 2026-12-24); every cast is term → capability face (`tGeometryGradient_HT`, `tStrainGradient_HT`, `tResponse_HT`, `tHT_RangeAuditor`), abstract to abstract.  The defect is only where the casts START: a `Streamable*`, and `Mixed.C`'s children.  **PREPARED 2026-12-25 (lane B), NOT applied: it waits for the user.**  The diff, the hub snapshot change included, is `laneB-HamiltonianTerm-hub.patch` with its why in `laneB-HamiltonianTerm-hub.md` (the controller session's shared notes folder).  SIX members, not five: `IsRelativistic` is common to the three families too.  +28/-80 lines in 3 files; built and qcHamiltonian's 160 unit tests passed on the draft, the rest of the tree not built with it. |

Verdict: applied as the user approved it (2026-12-25, "Looks good, yes please fix the comment."): `tHamiltonianTerm<T>`, data-free, with
`GetEnergy`, `IsRelativistic`, `IsVirialValid`, `PreservesReal`, `Role`, `Name`; `tStatic_HT`, `tDynamic_HT` and `tDynamic_HF_HT` derive from it, and
`Streamable` sits on that one line until R7.  `TermView` holds the base; `Mixed.C` walks its children once, as terms.
The comment the user asked for is `tDynamic_HT::RefreshForDensity`'s: it still said the memos fill lazily.  It now says what V1.41 option C made true
(state and blocks are built at the refresh, the block query reads and throws on another density), as do the same claim's copies in `HamiltonianImp.C`,
`HamiltonianTerm.C`, `Terms.C`, `Vee_Fit.C` and `Blocked_WF.C`.  The unit test of the old contract, `EagerRefresh.AssemblyWithoutAPriorRefreshIsLegal`,
asked a spy that answers anything, so it stayed green after the production terms began to throw; `ATermThatWasNotRefreshedRefusesABlock` replaces it,
on the production block cache.  Reading every term for this found the energy pass's fallback fills: row V-ENERGY-LAZY-FIT.

## Reporting R7: `qchem.Streamable` retired -- ✅ CLOSED 2026-12-25 (lane B, bfb27ebde and bf6949fd9)

The live row of `doc/ReportingSplitDesign.md`, verbatim:

| R7 | **retire `qchem.Streamable`** (user 2026-12-22: "eclipsed by the Report concept" ... "Yes, retire it as the last step") | the `Write`/`operator<<` face ~20 abstract faces derive from (~82 overrides) | **OPEN since 2026-12-25** (StateSink step 5 is on main, land164).  Its first step, the common base of the Hamiltonian terms, LANDED 2026-12-25 (1dcdd7b36, `doc/Records/CleanupHistory3.md` §"V-HAMILTONIAN-TERM-BASE"): `Streamable` is one line on `tHamiltonianTerm<T>`.  User 2026-12-25: "I think the plan is to eliminate Streamable and add a Name() function."  THE FACE LIST IS WRITTEN (2026-12-25, section "R7: the face list" below) and waits for the user; no face drops the base before that.  CORRECTION to the `Symmetry::Label()` step below: it changes no hub (`qchem.Symmetry` is not in the hub snapshot; the hub is `qchem.Symmetry.Representation`, which does not use it), and `Symmetry::GetLabel()` already exists, non-virtual, printing through `Write`: make it the virtual.  Was: PARKED until StateSink step 5 lands (user 2026-12-24, "After saved-state", answering "When should we retire Streamable?"; the other choice was starting the preparation now): no prep steps before then either (the term base with `Name()`, `Symmetry::Label()`, the `Mixed.C:91` site); they open R7 once step 5 is on main, and a `Label()` that touches the `Symmetry.Representation` hub goes to the user as a diff first.  Then: after OOD V-TERM-NAME-FROM-WRITE (a term's `Name()` replaces print-to-name) and R5 (no production `Write(std::cout)` left): each face drops the base, its implementers drop `Write`; the face list goes to the user first (Hamiltonian, BasisSet, IrrepBasisSet are tier-1 hubs); the list names, for each `Write` some run prints today (basis tables, Hamiltonian term lists, the banner), the report key already carrying the same facts, or "lost" -- anything only `Write` shows moves into the report (caller sets the scope, callee `Set`s) before its `Write` goes, since "0 movers" covers numbers, not what a user reads (controller 2026-12-22); the hub snapshot commit cites "Yes, retire it as the last step" | every implementer stops maintaining a debug printer; an object shows itself through the report, one channel |

Verdict: applied as the user approved it (2026-12-25, "Yes, add both"); what was built, and what was left out, is that note's section "R7: the face list".

## V-FITTER-WRITE: `FunctionFitter::Write` removed -- ✅ CLOSED 2026-12-26 (lane B, 75d3b5de4)

The live row, verbatim:

| [G4] **V-FITTER-WRITE: `FunctionFitter::Write` has no caller** (lane B 2026-12-25, from Reporting R7) | The fitting hub still declares `Write(std::ostream&)`, the one printing member R7 left: it is a tier-1 hub and was not among the five named to the user.  Nothing calls it (libraries, tests, CLIs).  NEXT: ask the user to drop it from the hub and its implementers (`src/Fitting/`), one snapshot commit.  It never derived from `Streamable`, so nothing waits on it | `doc/ReportingSplitDesign.md` "R7: the face list" |

Verdict: removed as the user ruled (2026-12-26, "Yes, remove it", to "should lane B also remove the unused `Write` function from the `FunctionFitter` hub").
Gone are the declaration on `FunctionFitter_Scalar` and its three overrides (`FitImpBase`, `OrthoNormalScalarFitter`, `DeltaScalarFitter`).  There was no
caller: the build of every library, test and CLI is the check.  No import went stale and no test was removed.

## V-MIXER-HOME: SCF mixing leaves the density library -- ✅ CLOSED 2026-12-22 (lane B, a973d8935)

The live row, verbatim (its stub was written late, 2026-12-26, at the qcCommon review status check):

| [G6] **V-MIXER-HOME: SCF mixing lives in the density library** (user 2026-12-21, agreeing with the controller's reading on CleanCode D-COMMON-RUN-SPECIFIC: "I agree with your analysis of HandOff and RunPolicy.  Please add those to OOD_SOLID.md.") | `qchem.HandOff` (`HandOffRequest`, the SCF hand-off line R1.3) sits in qcCommon only because its two consumers are unrelated libraries: qcSCFAccelerator and qcChargeDensity's MIXERS (`DensityMixer`, `FourierMixCD`, `Internal/{FieldMixer,GSpaceMixer,LinearMixer,PolarizedMixCD}`).  A mixer is SCF iteration machinery (it extrapolates between iterates and takes a hand-off); the density library's job is ρ[D] and its contractions (IrrepCD as a D contraction engine).  The misplaced import is the symptom; the mixers' home is the defect. | **RULED 2026-12-22** (user, "Yes for both"; the name qcDensityMixing at the user's suggestion): the mixer cluster moves as one into a new library **qcDensityMixing** (above qcChargeDensity and qcSCFAccelerator) and `qchem.HandOff` moves into qcSCFAccelerator; no hub change.  **BUILT 2026-12-22** (lane B, lane-b-density-mixing a973d8935; awaiting its cloud short + panel|periodic sweeps): qcDensityMixing (`src/DensityMixing`, `qchem.DensityMixing.*`, UTDensityMixing 25), `qchem.HandOff` in qcSCFAccelerator.  Record: `doc/DensityMixingHomeDesign.md`.  (Was: design note first, then bring it to the user: can the mixers move beside the accelerators (qcSCFAccelerator, or an SCF-mixing library above qcChargeDensity) so HandOff lives with its only clients and leaves qcCommon?  List what each mixer needs from the density (it must not need D itself: IrrepCD never hands D out) and the hub faces touched (ChargeDensity is tier 1).) |

Verdict: on main since a1146f3a4 (2026-12-22); the mixer move's cloud panel had 0 movers of 31.

## D-COMMON-RUN-SPECIFIC: run-specific modules in qcCommon -- ✅ CLOSED 2026-12-26 (lanes G and B)

The live row, verbatim:

| **D-COMMON-RUN-SPECIFIC** (user 2026-12-21: "Other items that look out of place in qcCommon: Accuracy.C, Climb.C, Handoff.C, RunControl.C, SCFCap.C    In general if SCF/Run/Calculation shows up anywhere in the file, my instincts tell it is too specific to be a common item.") | Controller survey 2026-12-21 (importers outside tests): **Climb** (`qchem.Climb`, the pilot grid-ladder engine) -- Calculation only; **RunControl** (stop / save / checkpoint / threads to a running calculation) -- Calculation + CLIapps' OS side; **SCFCap** (cap hits reported, a test main fails them) -- Calculation, SCFIterator and the test mains.  These three belong in the `qchem` library (Calculation / SCFIterator), not qcCommon.  **HandOff** (`HandOffRequest`, the SCF hand-off line R1.3) -- qcChargeDensity's mixers and qcSCFAccelerator: it sits low only because the MIXERS live in qcChargeDensity; the deeper question is whether SCF mixing belongs in the density library at all.  **RunPolicy** (the named CP2K deviations) -- Calculation, qcChargeDensity, qcHamiltonian: by the user's rule and CLAUDE.md "policies live only in the policy layer", the libraries should receive typed values, not import the policy module.  **Accuracy** (`AccuracyTarget` ε, `ClientConsumes`) -- qcBasisSet + Calculation; it is low ON PURPOSE (its header: the term libraries consume ε and cannot import the facades) and holds no SCF state, so it is the one candidate that may stay; judge it with the rest. | Step 1 (mechanical): move Climb, RunControl, SCFCap up into the qchem library.  **STEP 1 DONE (lane G 2026-12-21, lane-g-commonrun):** SCFCap → src/SCFIterator, Climb + RunControl → src/Calculation, tests with them (UTSCFIterator, UTCalculation); the plain `Common/tests/gtestmain.C` (NaN trap only) serves 16 library UT exes, `SCFIterator/tests/gtestmainSCF.C` (+ the cap hook) the three that link qchem (UTSCFIterator, UTCalculation, UTResponse); qcRunControlOS links qchem for the RunControl face.  Step 2 is now two OOD-SOLID rows (user 2026-12-21): HandOff → V-MIXER-HOME, RunPolicy → V-RUNPOLICY-IN-LIBRARIES.  Step 1's test-main snag (user 2026-12-21: "UTMath is reaching outside it's purview"): split the shared Common/tests/gtestmain.C into a plain unit main and an SCF-aware main, not SCFCap itself.  Then re-read every qcCommon module against the user's rule (PeriodicTable, Parallel, Reporting are the next to look at) and regenerate the DAG. |

Verdict: all five modules the user named have left, and RunPolicy with them.  Climb, RunControl and SCFCap (lane G, step 1), Accuracy (f883ec5df) and
RunPolicy (22a765553) are in the qchem library; HandOff is in qcSCFAccelerator (V-MIXER-HOME, a973d8935).  The closing re-read of the 16 modules left (lane B,
2026-12-26, a grep for SCF and Calculation): the words appear in comments and usage samples only.  Timing's setup / SCF grouping comes from the window's
opener in the policy layer (739d723c4).  Closing it was lane B's proposal, accepted by the controller.

## V-ENERGY-LAZY-FIT: the energy pass can still build density state on demand -- ✅ CLOSED 2026-12-27 (lane B, 3e5946032)

The live row, verbatim:

| [G4] **V-ENERGY-LAZY-FIT: the energy pass can still build density state on demand** (lane B 2026-12-25, reading every term for the refresh comment the user asked to have fixed) | V1.41 option C (user 2026-11-07) builds density-dependent state at the refresh, never lazily.  Every BLOCK query obeys: it reads, and throws on another density.  The ENERGY query does not: `Vee_FitDunlap::GetEnergy` and `Vee_Fit::GetEnergy` (`Internal/Imp/Vee_Fit.C`) refit when `newCD(cd)`, `Hubbard_U::GetEnergy` (`Internal/Imp/Hubbard.C`) calls `EnsureOccupations(cd)`, and the XC terms ask the sampler's `Rho` / `RhoPol`, which samples when its stored density is another one.  No run reaches these fills: `tHamiltonianImp::GetTotalEnergy` refreshes for `cd` first (`RefreshForDensity(nullptr, cd)`), so each finds its state built.  Only a caller that asks a term directly does (`Hamiltonian/tests/PW_Terms.C`, `GGA_Term.C`, `GGA_Raster.C`, `Mixed.C`).  So no number is wrong; a skipped refresh would go unnoticed, and the fill is a hidden write. | Make each `GetEnergy` check as `GetMatrix` does (`RequireFitFor(DensityID(cd))` and its likes) and THROW, and let the term tests refresh first.  Hubbard needs care: its occupations wait for the first `BuildBlocks`, since the Löwdin pairs do not exist before it.  The sampler's memo may stay a memo if the terms check.  0 movers expected.  Record: this row. |

Verdict: `GetEnergy` of `Vee_FitDunlap`, `Vee_Fit` and `Hubbard_U`, and the XC samplers' `Rho` / `RhoPol` / `GradRhoPol`, are pure reads of what
`RefreshForDensity` built, and throw `std::logic_error` for any other density, as the block query did already.  The sampler's memo did not stay a memo:
`tDensitySampler::RefreshForDensity` is the only call that samples.  The callers that relied on the on-demand build refresh first now
(`tVxc_DFT::Linearise`, `tVxc_DFT_GGA::Linearise`, `tHamiltonianImp::SiteMoments` and `DeltaRho`, `SolidCalculation::AuditXCSampler`, and the term tests).
One behaviour changed: `Hubbard_U` refreshed with a density that has no occupation source (a seed) gives E_U = 0; it kept the previous density's E_U
before.  No swept run shows it.
Gates: `EnergyIsARead.*` (one per term), `SinglesGradientSampler.TheReadsRefuseWhatNoRefreshSampled`, `SinglesSampler.ASamplingThatThrowsLeavesNothingToRead`.
0 movers, on the branch merged with main 55acbc9ec: short tier 2832/2832 (2774 compared with land169's), panel|periodic 33/33 at 4 threads (31 compared with
that main's weekly panel).

## V-DFT-BASISSET: the 3-index integrals move onto the basis-SET tree -- ✅ CLOSED 2026-12-30 (lane S)

· [G1] **V-DFT-BASISSET: the 3-index integrals move onto the basis-SET tree, on a `BasisSet_DFT` face only the DFT-capable sets inherit** (user 2026-12-24; shape and stages ruled 2026-12-29: *"I prefer BasisSet_DFT ... I think we want a BlockedProjector3 class that mirrors BlockedMatrix"*).  Stage A (the two fit factories on the face; off `Orbital_DFT_IBS` and `tBasisSet`) is built.  Stage B (user 2026-12-30: *"Approve."*) is built: `BasisSet_DFT::Overlap3C` / `Repulsion3C` / `GradOverlap3C` return a `BlockedPairProjection`, every client reads it, and the calls are off `Orbital_DFT_IBS`.  NEXT, stage C, only if a measurement asks for it: whether one pass over all blocks pays is not measured (stage C) · `doc/DFT_BasisSetDesign.md` §5-7

Verdict: stages A and B are built as the row says.  Stage C is not built: measured, nothing is computed again for each orbital block.  The candidate is 4.8% of a
Si k222 run and 5.1% of a NiO k222 run, and it is already done once per mesh for all k-blocks; on SF6 with imposed symmetry the transform to the blocks is 0.4%.
Record: `doc/Records/ThreeCentreFitCost.md` §6.  What did make the generated fit's integrals slow is in the same record: the fit functions' order (land191) and the
fit-side sum's parity-zero terms (its §5).
## V-MESH-FACTORY-HOME: the mesh factory lives in the structure library -- ✅ CLOSED but for M4 (lane B, M1 to M3)

The live row, verbatim:

| [G3] **V-MESH-FACTORY-HOME: the mesh factory lives in the structure library** (user 2026-12-30, on SymmetryRelatedPoints: *"Something *still* smells wrong here.  For example \"The mesh factory isn't in the mesh library.\" !!!"*) | About 2100 lines of quadrature sit in qcStructure (`Imp/MeshFactory.C` 1528, `Lattice_3D/Imp/SymmetrizeMesh.C` 565), kept "beside the geometry they read" (`Records/MeshFactoryPlan.md`).  They read little: the lattice matrix with its two coordinate conversions, the sites (Z, position), the cell volume.  They are why qcStructure links qcMesh, so geometry sits above quadrature; the only other mesh import there is `Imposition.C`, for `SymmetrySource`, which step 3b of `SymmetryClientsPlan.md` replaces | **target RULED** (user 2026-12-30: *"Yes, give lane B the four-library arrangement as the target."*): qcSymmetry and qcMesh depend on neither each other nor qcStructure; qcStructure depends on qcSymmetry only; the mesh factory is a small library of its own above all three, folds the mesh once per distinct little group and returns plain meshes. Averaging acts on a block's D and Fock matrix, never on a mesh.  Lane B works out two leftover Mesh -> Symmetry uses (the group a point set forces, `Mesh.C` / `Recipe.C`; `SiteMultipoles.C`) in its group-theory write-up.  Not ruled: removing `FoldedMesh` (a `Fit_Types` hub change).  No code before the user has reviewed the write-up |

Verdict: `src/MeshFactory` (qcMeshFactory) holds the maker's face, the factory and the invariant angular rules, above qcStructure, qcMesh and qcSymmetry.
qcStructure links qcSymmetry only.  The averaging of multipoles went to qcSymmetry (M1), a mesh is asked for with a record of two groups in place of
`SymmetrySource` (M2), and the files moved and were split by subject (M3).  The arrow qcMesh → qcSymmetry is the live row's remainder (M4).

## A SOLID WITH AN ATOM A LITTLE OFF ITS SYMMETRIC PLACE STOPPED AT SETUP -- ✅ CLOSED 2026-12-31 (lane B, edbe6abfa)

The live row (OpenWork 3C), verbatim:

| [G3] **A +U run stops at setup when one atom is a few 1e-4 bohr off a symmetric place** (lane B, 2026-12-30, found while writing the `SpaceGroup` design) | MnO AFM-II, U = 4 eV on both Mn 3d, the first Mn moved by 3e-4 bohr, default settings: `IsotypicDecomposition: Tr(P_k P'_p) is not an integer -- the group is not a subgroup of the parent`.  The same with 1e-5 bohr and `snapToSymmetry` false; 5e-5, 1e-4 and 2e-4 passed there, and so does the exact cell.  The first site passes (group of 1 op, parent of 1), the second stops.  The cell's group is C1 there, and one operation is a subgroup of any group, so the PARENT list is no group: `Lattice_3D::SiteEnvironmentRotations` accepts operations one at a time within a tolerance, the fault that `UnitCell`'s halving of the tolerance mends for the space group.  The cause is read from the code, not traced.  No wrong number: it throws | print the second site's parent list and check that it is closed; then find it as `UnitCell` finds the space group, halving the tolerance until it is a group; gate: this cell at the seven displacements · `doc/SymmetryClientsPlan.md`, design 3 |

Traced.  It was wider than the row says: a run WITHOUT +U and with default settings stopped too (`SnapToSpaceGroup: the detection and the snap disagree`), in 14 of 144 decks of MnO
with one atom 3e-5 to 1e-4 bohr off.  One fault in four places: operations are accepted one at a time within a tolerance, and near a symmetric place such a list need not be a group.
- `UnitCell`'s detection halved its tolerance until the operations closed, but took a translation that is nearly the lattice's for one of the lattice's; the atoms do not.  It asks `StructureSymmetry::Detect` too now.
- `Lattice_3D::ShubnikovOps` made a search of its own, without halving.  It picks from the closed space group now.
- `SiteEnvironmentRotations` had no group check (at 3e-4 bohr the second Mn got 46 of 48 operations, 88 products missing), and wanted each rotation orthogonal to 1e-6 although it was built
  from atoms further off than that (at 1e-5 bohr the first Mn got 2 operations; its own group has 12).  It halves now, makes the group exact, and falls back to the site's own.

What a user sees: the +U levels of a displaced site can have other names and another number, and the run says so (policy `HubbardParentGroup`).  With one U per manifold the energy does not
notice: at one saved D, E_U(d) - E_U(0) = 3.15e-3 d^2 Ha at 3e-4 and 1e-2 bohr.  With a U per LEVEL (`Uirrep`, `alphaSlot`) a changed number of levels is refused by name.

## D-NAN-ZERO: no NaN anywhere, and a run stops at the first one -- ✅ CLOSED 2026-12-31 (lane G; land192, land194, land196)

The live row (CleanCode), verbatim:

| [G9] **D-NAN-ZERO** (user 2026-12-30: *"we desire 0 nans anywhere, they are like poison"*; every run must *"simply crash loudly at the first creation of a nan"*, and *"All we need to do verify that the trap is always and everywhere active"*) | The NaN trap (`qchem.FPTrap`, `Records/FPTrap.md`) is armed only in RelChecked: Release sweeps, `rundeck` in Release and `scripts/plant-errors` run without it, and `gpwprobe`, `valgen`, `gth2upf`, `scfrun`, the benches and the samples never call it.  About 40 places in `src` store a NaN for "not measured" | lane G: (1) armed in every tree and every program, an audit and canaries that prove it, after a clean Release census of the short, long, panel and periodic tiers; (2) the NaN markers become `std::optional`, and readers refuse a NaN by name  **The GUI** (user 2026-12-30: *"What ever you and lane G think is best.  GUI app needs to show a modal popup explaining what happened, and where in the code if possible."*): controller's choice, each calculation in its own process with the trap on; until that exists, a Python exception after the iteration.  Both show the popup: what happened, function / file / line, the run and iteration, the last saved state. |

What landed; the record is `doc/Records/FPTrap.md`.
- **The trap is always on** (land192, 2915cd4ea): linked into every executable, armed before `main`; the `QCHEM_FPTRAP` option is retired, and audits prove it.
- **The GUI** (land194, bde26002c; qchem-GUI 5fc37aa): each calculation runs in a process of its own with the fatal trap preloaded, and a popup says what happened, where in the
  code, in which run and iteration, and names the last saved state.  A NaN in a plain Python session ends the run with an exception.
- **No NaN marker** (land196, 6912c4d3c; qchem-GUI 0e1900d): "not measured" is an empty `std::optional` (`None` in Python).  Basis files, crystal files, saved states, stated
  numbers and Python arguments refuse a NaN by name (`qchem.ParseNumber`, `HDF5::Group`, `check_number`).  An unreadable coefficient in a `.bsd` file is refused; it was read as 0.
  No shipped file has one (8103 rows checked).

Checked on main 3765f23bc: Pybind 3/3, GUI suite 337 OK (3 skipped).  The landing sweep of land196: 3272 short, 33 panel and periodic, no mover, no trap.  The long tier had not run
on it when this was written.

`NanMax` / `NanMin` stay: a NaN that is already there (uninitialized memory) is not always caught by a comparison.  The compiled cases are in `FPTrap.md`.

## D-TERMS-OMIT-HF (closed 2027-01-01, controller: steps 3 and 4 are on main: `qchem.Hamiltonian.Difference`, `TermRole`, and the hub keeps `MakeTermValues` / `MakeTermEnergyValues` only)

| [G7] **D-TERMS-OMIT-HF** (lane A 2026-12-19, cost two wrong leads in the [F,D]-floor hunt; HUB) | `Hamiltonian::MakeTermMatrices` / `MakeTermEnergies` silently LEFT OUT the whole-system HF terms (`itsHF_HTs`): a caller summing "the terms" of an HF Hamiltonian got a ONE-ELECTRON Fock with no warning, and the four per-term lists (energies, matrices, forces, virials) did not line up at the HF tail.  **USER 2026-12-20: no interim rename; a design note first** ("It sounds to me like what we really need is a way for clients to iterate of Ham. terms?" ... "Yes the stepping stone sounds like a good plan.  This has me wondering if a ΔH class would be generally useful").  Note: lane B, `side-session-notes/.../lane-b-hamiltonian-term-walk-DESIGN.md` (revisions 2-3).  **Steps 1-2 DONE (lane B 2026-12-20, branch lane-b-termwalk, controller-approved, no hub declaration change):** (1) one INTERNAL walk, `tHamiltonianImp::ForEachTerm` over a `TermView` (static, dynamic, then HF; one label routine instead of three), every per-term and summed loop in the library on it; (2) the HF terms JOIN `MakeTermEnergies` / `MakeTermMatrices` (the Hamiltonian latches the whole basis at its refresh), so the four lists line up term for term and the tests' HF-tail workarounds are gone.  That closes the original defect. | **OPEN, steps 3-4 (the note's revision 3):** (3) a **ΔH** class in its own module (`qchem.Hamiltonian.Difference`), not deriving from the hub: `TermValues` (a Hamiltonian's terms frozen at D, opaque) and ΔH (their difference: per-term ΔE, max\|ΔH\|, the fold with each block's D / frame / saved S, `ΔH − ΔH`, `Restricted(role)`), pairing terms by role with an Outcome on a mismatch; the mesh audits, pilots and climbs move onto it, and `FoldΔH` / `TermΔH` leave Calculation.  ONE hub method, `tHamiltonianAt::MakeTermValues()`, which a design discussion must approve.  (4) the five `MakeTerm*` methods and three structs leave the hub.  Waiting on the user's Q1 (a term's role: an enum filled at `Add`, or a `Role()` on the term faces). |
