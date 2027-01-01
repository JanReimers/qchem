# Module review plan: a bottom-up code review of every qc* library

LIVE PLAN (born 2026-12-21; lane B keeps the checklist, the controller keeps landings, trackers, ordering and hub rulings).
The user's words: *"I would like to start doing code reviews starting at the bottom of DAG and working upwards."*  The user talks to
the reviewing lane directly during a review.  One RECORD per library, `doc/Records/ModuleReview_<lib>.md`, holds the evidence; this
file holds only the checklist and the order.  It retires to `doc/OldPlans/` when the last row is done.

## The steps (columns of the checklist)

The user's eight, verbatim, then the controller's additions (accepted by the user 2026-12-21).

1. **DAG** -- *"Review an DAG dependencies, are they all justified"* (`doc/diagrams/library_dag.svg`, the link DAG's transitive reduction).
2. **Place** -- *"Review the internal classes/modules, are they in the right place?"*
3. **OOD** -- *"Address/fix all open items in OOD_SOLID.md for this project module"* (`doc/OOD-SOLID-Cleanup.md`).
4. **Clean** -- *"Address/fix all open items in CleanCode.md for this project module"*.
5. **Work** -- *"Review open work items for this project module"* (`doc/OpenWork.md`).
6. **Face** -- *"Review the primary external interfaces (clean, focused, brief human readable inline docs, proper latex formulas in doxygen output)."*
7. **SOLID** -- *"Have an agent look for OOD::SOLID violations in the internal code"* (an independent read: the agent gets the code, not our conclusions).
8. **Martin** -- *"Update the Robert Martin abstract/dependency diagram, how far are the classes from the main sequence."*  Run as a
   BASELINE first (8a) and again at the end (8b): A vs I per class (`scripts/class-chart`; the modules' fan-in: `scripts/importprobe` +
   `scripts/importtable`, `doc/Records/InterfaceFanIn.md`).  At the bottom of the DAG (stable, concrete utility code, in Martin's "zone of pain" by design)
   also report VOLATILITY: git churn per module over ~60 days × its importer count (the rebuild blast).  And INTERFACE STABILITY: the
   exported declarations diffed per module between commits (`scripts/audit-hub-interfaces` generalised), each change ADDED / CHANGED /
   REMOVED, weighted by importers; per library the breaking changes per month, the added:breaking ratio, and the interface-unit edits
   with NO declaration change (comment- or body-only: rebuild blast with no API change).
- **Exp** -- the export audit: who imports each exported symbol; unused exports go; no `.Internal.` re-exports.
- **Imp** -- *"move function bodies out module interfaces into separate TUs in ./Imp folders."* (user 2026-12-21; CLAUDE.md "Function
  bodies belong in Imp/XXX.C"; CleanCode D-BUILD-BLAST).  Templates and `constexpr` stay.  Count the bodies moved; show 8's
  "interface edits with no declaration change" before and after.
- **Rules** -- the house-rule scan: mutable statics, `getenv`, `void*`, pointer keys, `dynamic_cast` to a concrete class, asserts on
  user-reachable paths, NaN-dropping maxima, root-anchored report writes.
- **Tests** -- the library's UT exe tests ITS OWN modules (user 2026-12-21: *"UTMath is reaching outside it's purview"*), its faces are
  covered, no vacuous test (CleanCode D-VACUOUS-TEST), inside its time budget.
- **Mut** -- planted errors (mutation testing; user 2026-12-27, relayed by the controller: *"Robert Martin also recommends Mutation testing."*, and *"Good idea.  Yes, make it
  a standard step in the reviews."*).  Coverage says a line ran; this says a test would notice if the line were wrong.
  - **What to plant**: one small error at a time, where a wrong answer is a wrong number: a sign, a factor, an index or a loop bound, a `<` for a `<=`, a dropped term, a
    dropped guard.  At least one in every formula, branch and refusal of that kind; messages, report text and forwarders get none.  The code sets the count, there is no target.
  - **What must catch it**: the library's OWN short tests, nothing above it.  Caught means a test fails (or crashes; an error that does not compile is not counted).
  - **A miss** gets a short test, or a written reason.  An error that cannot change a result (an equivalent mutant) is listed apart, with why; it is not a miss.
  - **Where**: a scratch worktree under `~/Code` with its own build of that one UT exe, removed afterwards.  A mutation is never committed.
  - **When**: after Tests, so it measures the finished tests, and after Exp and Imp, so nothing is planted in code about to go.
  - **The record** gives a table: the module, the error, and the test that caught it, or the miss and its answer.
  - **What pays** (lane H's 19 errors on the fast tier, `doc/Records/FastTierMeasurement.md` §5, and lane B's 271): STRUCTURAL errors, a dropped term, a skipped step, an item left
    out, are the ones tests miss.  One scale factor per library is enough.  Ask of each formula's test whether a WRONG formula could give the same number there (an exact line search
    makes Polak-Ribiere and Fletcher-Reeves agree).  Read why each test went red: a catch by accident is a miss waiting to happen.
- **Threads** -- its OpenMP regions checked against the weekly TSan summary (`~/Code/qchem6-runs/tsan-weekly.d/`).
- **Docs** -- the Doxygen pages (user 2026-12-26):
  1. *"Focus on modules rather than files."*  The overview is a `//!` block directly above `export module X;`, which Doxygen 1.15 puts on
     the module's own page (checked), in place of a `\file` block.  Today 458 of the 460 interface units carry `\file`.
  2. *"For each module provide one (or more if needed) compileable (self contained) code sample demonstrating how to use that module."*
     Read as the 359 modules without `.Internal.` in their name.
  3. *"Remove history and insider memos"* from what Doxygen captures, e.g. *"(V-SCALARFUNCTION-GRADIENT, user ruling 2026-12-09: ...)"*.
     *"Useful history and insider memos are fine in non-doxygen comments"*: they move to a `//` comment beside the `//!` one.  At the start
     about 2000 of the 23600 `//!` lines in interface units carry a date, a ruling, a lane or a tracker id (a grep, so approximate).

  4. The adjoint of a matrix is written with a dagger, \f$H=H^\dagger\f$, \f$S=\Phi^\dagger W\Phi\f$, and the conjugate of a number or a function with a star, \f$f^*(r)\f$ (user
     2026-12-28: *"I am used to the dagger notation"*).  No bar for either: a bar is an average or an extrapolated quantity.
  5. A function's comment stands alone (user 2026-12-28, on *"see above"*: *"there is nothing above"*).  Doxygen shows it on the namespace's page too, away from the module's text: say the
     thing, or give a \ref to it.

  Keeping the samples from going stale (lane B's scheme; user 2026-12-26: *"Adopt it"*).  qcCommon, the first library through this step,
  built the machinery; the next library only writes samples.
  - A sample is a complete program, `src/<dir>/examples/<name>.C`, never text typed into a comment.  The module's `//!` block shows it whole
    with `\include <dir>/examples/<name>.C`; a member's block shows a part with `\snippet <file> <marker>`, a region between two
    `//! [marker]` lines.  So a page always shows a file that compiled.  (Doxygen's `EXAMPLE_PATH` is `src`; it links the names in the
    sample to their pages, so check that no local name, such as `E` or `Matrix`, links to something unrelated.)
  - `qchem_add_examples(<library> <name>...)` in `src/<dir>/examples/CMakeLists.txt` builds each one under `-Werror` in `allTests` and runs it
    in the short tier as `Example.<library>.<name>`.  An API change therefore breaks the build of the lane that makes it.
  - A sample checks its own result and returns non-zero when it is wrong, because a sample that compiles can still show wrong use.
  - A sample imports only public modules: no `.Internal.`, no test fixture.  A module that cannot be shown that way is a Face finding.
  - The ctest `DocSampleAudit` (`scripts/audit-doc-samples`) fails on: a public module with no sample, a `\snippet` whose file or marker is
    missing, a sample that is not built, a hand-typed `\code` or a `\file` block, and a date, ruling, lane or tracker id in a `//!` line.  The
    modules not done yet are listed in `scripts/doc-samples.todo` (340 of 355 at the start); a review deletes its lines, and none is ever added.

  Doxygen's own warnings (user 2026-12-27: they wait for their library's review, *"fine as long as you are able spot any new warnings"*): the ctest
  `DoxygenWarnings` fails on a new one.  The known ones are in `scripts/doxygen-warnings.todo` (9 at the start); a review fixes its library's.

  The library's own page (`src/<dir>/<lib>.dox`) shows two pictures at the end of the review (user 2026-12-27: *"We should put those diagrams on the qcCommon
  group page"*): the module graph, `\dotfile <lib>.dot` from `scripts/module-graph . <lib>`, which the ctest `ModuleGraphsCurrent` keeps true to the import lines;
  and the Martin plot of the present state, `\image html <lib>_main_sequence.svg`, redrawn by hand with `scripts/class-chart` (the
  comparison with the start is history, and stays in the record).

Suggested order inside a library: 8a → 1 → 2 → 7 → 3/4/5 → Exp/Imp/Rules/Tests → Mut → Threads → 6 → Docs → 8b.

**Sweeps** (controller, 2026-12-21): a change that cannot move a number (moves, renames, links, docs, exports, bodies to Imp/) lands on
the SHORT tier plus RelChecked and anchordiff at 0 movers.  Long or panel only when a change touches an SCF path, a grid or a routing
rule, and READY says so.  User: *"Hopefully most of the changes at the lower levels can be confirmed with fast normal sweeps (no Long
and Panel sweeps)."*  A tier-1 hub change still goes to the user as a ruling, through the controller.

## The order: the link DAG's layers, bottom up

Layer = the longest link path down to a library with no qc* dependency (CMake `target_link_libraries`, 2026-12-21).  Within a layer
any order; a library is reviewed only after everything it links.

**Lane B goes ahead, the user reads behind** (user 2026-12-28, "Go ahead", to these terms):

- The user's comments come first: the step in hand is finished, then the comments, then anything new.  A comment that applies to every library is written into the steps above,
  used from then on, and taken back over the libraries already done.
- A tier-1 hub still changes only on a ruling.  The question goes to the user early, and lane B works on something else meanwhile.
- **Catch-up stop before qcBasisSet** (layer 4): lane B does not start it until the user has read qcMath through qcStructure.  A late change to that library's faces costs most.
- To read, if time is short: the library's group page and its public interfaces.  After qcMath, qcSymmetry first.

| layer | libraries |
|---|---|
| 0 | qcCommon, qcMath |
| 1 | qcAutoDiff, qcOptimize, qcSymmetry |
| 2 | qcElConfig, qcLASolver, qcMesh, qcStructure |
| 3 | qcMeshFactory |
| 4 | qcBasisSet, qcSCFAccelerator |
| 5 | qcFitting, qcPlaneWave_BS, qcPseudopotential, qcRadial_BS |
| 6 | qcChargeDensity, qcGaussian_BS |
| 7 | qcFactory, qcLattice_BS, qcOrbitals |
| 8 | qcHamiltonian (qcPW_TestFields: test support) |
| 9 | qcWaveFunction |
| 10 | qcResponse |
| 11 | qchem (Calculation + SCFIterator) |

## The checklist

`·` = not started, `→` = in progress, `✓` = done (the record says what changed), `–` = nothing applies.  **Jan** = the user has read it: `·` not yet, `→` reading, `✓` read and
every comment answered.

| library | 8a | 1 DAG | 2 Place | 7 SOLID | 3 OOD | 4 Clean | 5 Work | Exp | Imp | Rules | Tests | Mut | Threads | 6 Face | Docs | 8b | Jan | record |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| qcCommon | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ModuleReview_qcCommon.md |
| qcMath | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | → | ModuleReview_qcMath.md |
| qcAutoDiff | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | → | ModuleReview_qcAD.md |
| qcOptimize | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | → | ModuleReview_qcOptimize.md |
| qcSymmetry | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | → | ModuleReview_qcSymmetry.md; **OPEN** (user 2027-01-01: *"we are just getting started with refactoring"*).  OOD reopened 2026-12-29; its first rounds are on main (land205).  Under way: hiding the symmetry operations, `SymmetryClientsPlan.md`.  Next: the `Irrep` class, which the user wants to rethink |
| qcElConfig | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | |
| qcLASolver | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | |
| qcMesh | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | |
| qcStructure | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | |
| qcMeshFactory | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | |
| qcBasisSet | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | |
| qcSCFAccelerator | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | |
| qcFitting | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | |
| qcPlaneWave_BS | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | |
| qcPseudopotential | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | |
| qcRadial_BS | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | |
| qcChargeDensity | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | |
| qcGaussian_BS | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | |
| qcFactory | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | |
| qcLattice_BS | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | |
| qcOrbitals | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | |
| qcHamiltonian | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | |
| qcWaveFunction | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | |
| qcResponse | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | |
| qchem | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | · | |

## qcCommon: what is already known at the start

- Coordinate with lane G's CleanCode D-COMMON-RUN-SPECIFIC step 1 (Climb, RunControl, SCFCap move up; the test main splits): lane B
  edits none of those files while it is open.  Also on this library: D-NANMAX-HOME, OOD-SOLID V-MIXER-HOME and V-RUNPOLICY-IN-LIBRARIES.
- **Tests** (first look): `src/Common/tests` holds qcMath's tests too (BlasProducts, Blaze, FFT, GaussianSlater (now Rk_Gaussian), NUFFT, PositionJet (now qcAutoDiff's Jet),
  ReadOnly, SpecialFunctions): UTCommon reaches outside its purview, as UTMath does.
- **DAG** (first look): qcCommon links no qc* library; it links OpenBLAS (`PinBlasToOneThread`, qchem.Parallel) and HDF5 privately.
  Fourteen libraries link it directly.

## Notes banked for later rows

- **qcResponse, Tests** (lane G via the controller, 2026-12-21): UTResponse's CMake header says "no SCF in the loop", but `Kernel.C`
  converges H₂O and GPW Si runs, so it is closer to an integration test.  Likely fix (CLAUDE.md "Prefer fixed-D tests on saved
  converged states"): restore a vendored D from `decks/states/` instead of converging one.
- **qcRadial_BS, Tests** (lane B, 2026-12-21): `src/BasisSet/Radial/tests` carries its own copy of `gtestmain.C`, which UTLattice_BS and
  UTGaussian_BS use too; every other plain unit exe uses `src/Common/tests/gtestmain.C`.  One main, or say why not.
- **qcSymmetry, DAG** (lane B, 2026-12-27, qcCommon 8b): a change to `qchem.Outcome` recompiles 734 of 1175 files, 664 of them because `qchem.Symmetry.Group`'s interface
  imports it.  Can that import move to an `Imp/` unit or to a narrower module?  (`scripts/import-blast --module qchem.Outcome`)
- **qcBasisSet, Face: the user's redesign comes first** (user 2026-12-28: *"I intend to suggest substantial changes when we get to qcBasisSet.  I *think* the current public
  interface is far larger than it needs to be."*).  Lane B cuts nothing from it beforehand.  What it brings to the catch-up stop is a table: each public member of the library's
  faces, who calls it (which libraries, tests only, nobody), and what the caller does with the answer.
- **qcBasisSet, DAG** (the same): `qchem.InstanceToken` has 8 importing files and recompiles 530, 517 of them through `qchem.BasisSet.IrrepBasisSet`.
- **qcMesh** (lane B, 2026-12-27, from the independent read of qcAutoDiff's clients; each checked in `src/Mesh/BeckePartition.C`):
  - Rules: a partition built with a size table never checks that it is asked about as many sites as the table holds.  A table for 2 atoms asked about 3 reads another pair's
    shift, or past the end.  The factory calls take both from one structure, so nothing reaches it today; check once at the entry and throw.  `WeightGradient` reads `R[owner]`
    unchecked too, while the periodic version checks.
  - Exp: `BeckePartitionShares` and `PeriodicBeckeShares` have no caller, and five more wrappers only tests; the note "until the mesh recipe states a partition" is out of date.
  - Imp: the partition classes, the differentiated functions and the factories are bodies in the interface unit.
  - Face: `CellPartition` has ten pure virtuals, and a molecule's client uses three of them.
- **qcMeshFactory, Place** (user, 2026-12-28: "over a thousand lines of mesh building should not actually be in a factory function, it belongs somewhere else"): done in M3 (2026-12-30): a library of its own, its
  builds split by subject.  Left for its review: `Internal/Imp/PeriodicBeckeMesh.C` still has one function of 210 lines, and `Imp/SitePartition.C` holds a class template and its orbit rule.
- **qcHamiltonian** (the same): `SlaterExchange.C` writes the Slater energy twice, `SlaterEps` with `cbrt` and `SlaterE` with `pow` (each for its own underflow reason), so the
  "written once" in its comments is not so; only the finite-difference test ties them.  The VWN kernel at a negative channel is an OpenWork §3 row.
- **qcBasisSet, Work** (the same): `CentreJets` (`Jet`, `Density`, `AddDensityPullback`) has only the test `M_GeometryDerivatives` as a client, though its comments speak of
  "what the force calls".  It is also the only library client of `qchem.AutoDiff.Jet`.  Wire it to the δ XC force, or say who will.
- **qchem, Rules** (lane B, 2026-12-28, qcOptimize F14; not established): a curvature carried into a resumed relax is checked for its size only.  `WyckoffMap` and `CellWyckoffMap` take their
  axes from eigenvectors; where eigenvalues are equal those may turn from one run to the next, and the carried matrix would then stand in the wrong axes.  A poor start, not a wrong minimum.
- **THE CHART HAS ONE DOT PER CLASS** (user, 2026-12-28: "I was thinking of a chart with one dot per class"; "Replace it"): 8a and 8b draw it with `scripts/class-chart . build/Release <lib>`, whose head
  says what counts (the running code only; no value structs, no vocabulary) and how A is measured (the share of the virtual functions still open: "we are implementing something at this level
  so A should <1").  At each review the library's own classes are gone through for the VOCABULARY list in that script.  `importtable` stays for the modules' fan-in and re-exports.
- **qcCommon, stability** (lane B, 2026-12-27): run `scripts/interface-stability . src/Common 2026-12-28` about the end of February 2027 and compare with the 8 breaking changes a month
  of `doc/Records/ModuleReview_qcCommon.md` 8a.
