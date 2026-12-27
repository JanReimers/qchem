# Module review: qcCommon

RECORD of the qcCommon row of `doc/ModuleReviewPlan.md` (lane B, started 2026-12-21 on main 7f281d605, land137).  Evidence and
decisions only; open work lives in the trackers (`doc/OpenWork.md`, `doc/OOD-SOLID-Cleanup.md`, `doc/CleanCode.md`).

## The library at the start

qcCommon (`src/Common`) links no qc* library.  It links OpenBLAS privately (`PinBlasToOneThread`, qchem.Parallel) and the serial
HDF5 C library (qchem.HDF5).  After land137 (lane G's D-COMMON-RUN-SPECIFIC step 1 moved Climb, RunControl and SCFCap up into the
qchem library and split the test main) it holds 20 modules:

| module | interface lines | Imp/ | what it is |
|---|---|---|---|
| qchem.Reporting | 425 | yes | the run report (JSON, cursor scopes) |
| qchem.Parallel | 225 | yes | thread counts, the BLAS pin |
| qchem.SlotMap | 210 | -- | the owner-held keyed cache (templates) |
| qchem.RunPolicy | 198 | yes | the named CP2K deviations (OOD V-RUNPOLICY-IN-LIBRARIES) |
| qchem.PeriodicTable | 138 | yes | element data, Saito records |
| qchem.Iterators | 103 | -- | index iterators (templates) |
| qchem.HDF5 | 97 | yes | the saved-state carrier |
| qchem.Outcome | 76 | -- | a call that can legitimately fail |
| qchem.FaceMissing | 71 | yes | `RequireFace`, the checked cross-cast |
| qchem.Diagnostics | 59 | yes | `Diagnostics::Scoped` |
| qchem.FPTrap | 59 | yes | the NaN trap the mains arm |
| qchem.InstanceToken | 42 | -- | an object's instance identity |
| qchem.NanMax | 38 | -- | the NaN-propagating max (MOVED to qcMath, E1) |
| qchem.Json | 33 | -- | the one owner of nlohmann/json |
| qchem.stl_io | 32 | -- | `operator<<` for std containers |
| qchem.Accuracy | 28 | -- | the ε target and what the client consumes |
| qchem.Strings | 26 | yes | display labels, the table width probe |
| qchem.HandOff | 25 | -- | the SCF hand-off request (OOD V-MIXER-HOME) |
| qchem.Environment | 20 | yes | the retired environment variables, reported |
| qchem.Streamable | 19 | -- | the `Write(ostream&)` face |

## Step 8a: the baseline

### Martin's metrics

![qcCommon main sequence](../diagrams/ModuleReview_qcCommon_8a_main_sequence.svg)

From `scripts/importstatic` + `scripts/importtable` on the E1-E3 tree (1075 TUs).  importstatic is the UNPROBED table: every import
line counts, so a stale import is still a dependency.  Ca and "files" are upper bounds; the compile-checked `scripts/importprobe` run
(`doc/Records/InterfaceFanIn.md`) costs hours and is kept for step 8b if the bounds matter.

| module | importer files | other libs | Ca | Ce | I | A | D |
|---|---|---|---|---|---|---|---|
| Reporting | 169 | 32 | 155 | 2 | 0.01 | 0.00 | 0.99 |
| Parallel | 59 | 19 | 56 | 0 | 0.00 | -- | -- |
| FaceMissing | 53 | 17 | 46 | 0 | 0.00 | 0.00 | 1.00 |
| PeriodicTable | 47 | 17 | 47 | 2 | 0.04 | 0.00 | 0.96 |
| Outcome | 38 | 15 | 38 | 0 | 0.00 | -- | -- |
| Json | 30 | 8 | 20 | 0 | 0.00 | -- | -- |
| Streamable | 24 | 9 | 21 | 0 | 0.00 | 1.00 | 0.00 |
| Diagnostics | 24 | 12 | 22 | 0 | 0.00 | -- | -- |
| SlotMap | 17 | 5 | 17 | 1 | 0.06 | 0.00 | 0.94 |
| RunPolicy | 12 | 6 | 11 | 0 | 0.00 | 0.00 | 1.00 |
| Accuracy | 7 | 3 | 7 | 0 | 0.00 | -- | -- |
| Strings | 6 | 4 | 6 | 0 | 0.00 | -- | -- |
| FPTrap | 6 | 6 | 6 | 0 | 0.00 | -- | -- |
| InstanceToken | 5 | 2 | 5 | 0 | 0.00 | 0.00 | 1.00 |
| stl_io | 3 | 3 | 3 | 0 | 0.00 | -- | -- |
| Environment | 3 | 3 | 3 | 0 | 0.00 | -- | -- |
| HDF5 | 3 | 3 | 3 | 1 | 0.25 | 0.00 | 0.75 |
| HandOff | 3 | 2 | 3 | 0 | 0.00 | -- | -- |
| Iterators | 2 | 2 | 2 | 1 | 0.33 | 0.00 | 0.67 |

(-- = no non-value class, so A and D are undefined.)

Reading: as the user expected ("I suspect the Martin fan analysis will not be very applicable to qcCommon and qcMath"), nearly every
module sits at I ≈ 0 and A = 0, the zone of pain: concrete and depended on by everyone.  For a utility library that is the design, not
a defect.  What matters at this level is how often those concrete faces CHANGE, which the next two measures show.  Streamable (a pure
interface, A = 1, I = 0) is the one module on the main sequence.

### Volatility and interface stability

![qcCommon rebuild blast](../diagrams/ModuleReview_qcCommon_8a_volatility.svg)

From `scripts/interface-stability . src/Common 2026-10-22`: every first-parent landing on origin/main from 2026-10-23 to 2026-12-21
(about two months) that touched an interface unit, with each unit's exported surface rendered before and after by
`scripts/audit-hub-interfaces`' renderer (comments dropped, inline bodies replaced by `;`).

Over the modules that stay in qcCommon: **67 interface landings, 19 only added declarations, 16 changed or removed one, and 32 (48%)
changed NO exported declaration**: a comment, a body or a non-exported edit that still rebuilt every importer.

- **Breaking changes per month: about 8**; 11 of the 16 are in two modules: Reporting (7) and RunPolicy (4).
- **Added : breaking = 19 : 16**.  The library grows about as often as it breaks.
- **Rebuild blast** (landings × importer files): Reporting 20 × 169 = 3380 leads by 7×; Parallel 472, PeriodicTable 282, RunPolicy
  120, SlotMap 102, everything else ≤ 38.
- **The body-to-Imp/ target**, ranked by the no-declaration edits weighted by importers: Reporting 5 × 169, Parallel 5 × 59,
  PeriodicTable 3 × 47, RunPolicy 5 × 12.  Reporting's churn is mostly real declaration change (15 of 20), so moving its bodies out
  addresses only a quarter of its blast; Parallel's is mostly bodies (5 of 8).

## Edits

| step | change | commit |
|---|---|---|
| E1 (D-NANMAX-HOME) | qchem.NanMax moves to qcMath; no library link changes (every importer also uses other qcCommon modules) | 8d2a07d05 |
| E2 (Tests) | new UTMath takes qcMath's nine tests out of UTCommon; UTCommon links qcCommon only; `ctest -N -LE long` 2637 unchanged | 8d2a07d05 |
| E3 (Rules) | qchem.Strings' five mutable exported arrays become `constexpr`; the unused mutable `κ_names` pointer is deleted | 4e8223439 |
| E4 | this record and the step-8 tooling (`scripts/interface-stability`, `scripts/importstatic`, `doc/diagrams/module_review_plots.py`) | 95d9f4c4a |
| F1 (step 7 #3) | PeriodicTable throws on a bad Z, Z=0 and a missing data file; `nobleGasZ` constexpr; Iterators' unused `<cassert>`; Settings.dox's dead `\ref` | 86326bbb7 |
| F2 (step 7 #9) | `Outcome::TakeValue` returns `T`, not `T&&` | 6a2a89b52 |
| G1 (export audit) | un-export Parallel's `InOuterLoop`, `OuterLoopScope`, `OuterThreads`, `FixBlasThreads`, `StopOmpThreadsBusyWaiting` and FPTrap's `FPTrapConfigured`; `PhysicalCores` stays exported for its unit test | 82909c2a3 |
| G2 (face coverage) | UTCommon tests for Environment (3) and InstanceToken (4) | 1ce8472f5 |
| S6 (step 6) | doxygen for Outcome, FaceMissing, SlotMap, InstanceToken, FPTrap, Diagnostics, Parallel: five plain-comment module headers become `\file`/`\brief`, undocumented faces get a line, history wording becomes present tense; doxygen 0 warnings over the seven (Accuracy waits for step 3; Reporting, Strings, PeriodicTable, Environment, HDF5, HandOff, RunPolicy wait for their rulings) | 624d5d880 |
| F3 (step 7 #4) | Parallel's thread overrides module-private, justified at the declaration as a process resource's setting written only in a RAII scope (controller ruling 2026-12-21, a new accepted category); `SetRunThreads` throws outside a `ScopedWorkerThreads`; ITMain opens a process-long 0/0 scope | 20565d705 |
| P1 (placement) | qchem.Environment up into the qchem library (src/Calculation); UTBasisSet's GPWTolerances test keeps its own claim, the report checks join Environment's tests in UTCalculation | cbe5fd239 |
| P2 (placement) | the oracle printers leave PeriodicTable for qchem.Oracle in a small qcOracle library (CLIapps/Oracle) linked by scfrun and ITMain; PeriodicTable drops its Reporting import | b6d53bf81 |
| P3 (placement) | the physics labels to qcSymmetry as checked `LLabel` / `JLabel` / `Superscript` (qchem.Symmetry.Labels) and `SpinLabel(Spin)`; the level colours to Blocked_WF; Strings declares `tabulate::Table` instead of including tabulate | d5ccbb51c |
| Q1 (step 7 #3) | `PeriodicTable` into `qchem::` | 3d4999106 |
| Q2 (step 7 #9) | HDF5's error printer off only inside our calls (`QuietErrors`, an RAII save/restore of `H5Eget_auto2`, at all 24 Group/File entry points; the process-wide `H5Eset_auto2` static is gone); Parallel's load-time `setenv` says at its site why it is acceptable (it sets no number, the runtimes read it once, it never overwrites, it runs before any thread) | 3444d3419 |
| Q3 (step 3, V-RUNPOLICY-IN-LIBRARIES) | `qchem.RunPolicy` up to the qchem library (src/Calculation); `XCSourceRoute`, the one piece a library reads, becomes `qchem.XCSourceRoute` in qcChargeDensity; `Hamiltonian/Types.C` re-exports only that | 22a765553 |
| Q4 (step 3, Accuracy) | `GridAccuracy` splits: `GridCalibration` (the named empirical calibrations) and `GridAccuracy(eps, calibration)` with eps REQUIRED (`NoTarget` explicit); `qchem.Accuracy` up beside `RunOptions`, its default the named `kDefaultAccuracyEps`; `RunOptions::solid.grid` → `solid.accuracyCalibration`, combined with `accuracy` in ONE policy function (`GridAccuracyOf`); qcGaussian_BS drops the import (no deck key changed) | f883ec5df |
| T1 (loose ends, 2026-12-23; user: "Tidy-ups first, then R4") | the export audit's last two names go: `PeriodicTable::GetDHFOrbitals` and `DHFOrbitalRecord` (no client anywhere; the data file keeps the orbital eigenvalues); the bodies left in interfaces with edit history move to `Imp/`: PeriodicTable's 10 accessors and `get`, Parallel's `InOuterLoop`, `OuterLoopScope`, `OuterThreads`, `InnerThreads` (the depth counter becomes Imp-private); `HDF5::ReadInt` says it is a test seam; doxygen `\file`/`\brief` for Streamable, stl_io, Json, Iterators, Strings and PeriodicTable (`stream.C`'s header named the wrong file) | d68dd8acb |
| L1 (Clean, 2026-12-26; user: "Yes, delete it") | `qchem.stl_io` deleted: no importer left anywhere | 16f0b79cc |
| D1 (Docs, 2026-12-26; user: "Adopt it") | 16 compiled and run sample programs in `src/Common/examples` replace the hand-typed `\code` blocks of the 15 modules, their members and the run-report page; the overview of each module sits on its module page (no `\file` block); project history moved from `//!` to `//` comments; `qchem_add_examples`, `scripts/audit-doc-samples` with its shrinking list, ctest `DocSampleAudit`.  Writing the samples found one Face defect: `MeasureDisplayWidth` was in the global namespace, now `qchem::` | 430c5392a |
| C1 (concepts; user 2026-12-27 "Yes, add them", "Yes, include them") | SlotMap: `SlotKey`, `SlotValue`, `SlotBuilder`, `SlotMeasure`; Iterators: `Indexed`, `IndexedFaces`.  No use in the project needed a change.  New UTCommon tests/Iterators.C | ee0760928 |

## Placement questions put to the user (2026-12-21, through the controller)

- **qchem.Environment** (imported by Calculation and CLIapps only; it reports retired environment variables at each run's entry):
  "Run" machinery by the user's rule, a candidate to move up into the qchem library.
- **qchem.HDF5** (Calculation is its only client): moving it up takes the serial-HDF5 link out of the bottom of the DAG; against
  that, it is generic I/O.
- Kept by the controller's ruling: InstanceToken, Iterators.  To step 3: Accuracy (with V-RUNPOLICY-IN-LIBRARIES), HandOff
  (V-MIXER-HOME), RunPolicy (V-RUNPOLICY-IN-LIBRARIES).

## Rulings (user, 2026-12-22, through the controller)

- **Environment** moves up into the qchem library: "yes".
- **HDF5** stays in qcCommon: "qcCommon".
- **The oracle printers** (`RelativeError`, `RelativeHFError`, `RelativeDFTError`, `RelativeDHFError`): "move them to the test harness
  plus a command-line helper".  PeriodicTable then drops its Reporting import.
- **Strings' physics labels** (`SPDFG`, `j2s`, `spins`, `superscripts`, `l_colors`): "yes move them to qcSymmetry".
- **The thread-count mutable static** (F3's category): "yes fine"; recorded in CLAUDE.md (02f40c84c).
- **The Reporting split** (doc/ReportingSplitDesign.md): the user said "you decide"; the controller took R1-R3+R6, R4 (units with the
  value) and R5 (one console sink), landing in the design's order R1 → R2 → R3 → R6, then R4, then R5, each its own landing.
- Order of work (controller): the placement moves (Environment, the oracle printers, Strings' labels, and qcMath's Smearing), then
  qcMath's `c_light`, then the Reporting split.

## Step 3 rulings (user, 2026-12-22, in lane B's session)

- **The step-7 plan**: "Yes, in that order" (the status column; a small qcCommon branch after `c_light`; the `setenv` justification; a
  step-3 proposal before the Reporting split).  `stl_io`'s global `operator<<`: "I agree just leave it for now".  The HDF5 error scope and
  Parallel's load-time `setenv` are lane B's to judge (the user: "I don't understand them well enough").
- **RunPolicy** (V-RUNPOLICY-IN-LIBRARIES): "yes those sound like good sensible moves to me".  `RunPolicy`, `RunPolicySpec`, `Deviation`
  and the banner move up to the qchem library; `XCSourceRoute` (the only library residue, 3 fields) moves to qcChargeDensity beside the
  sampler that consumes it.  The user's diagnosis, confirmed: it sat in qcCommon for a DAG reason that a design flaw higher up created --
  the process-wide `theRunPolicy()` global that library factories read -- and that flaw was removed 2026-11-24
  (D-MUTABLE-STATICS-RUNPOLICY).  Sequencing (controller): start from a main that holds lane H's lane-h-libasis (`policy.qeCompat`).
- **HandOff** (V-MIXER-HOME): the same pattern; its header says it sits in qcCommon because qcSCFAccelerator and qcChargeDensity both
  report through it.  The flaw higher up is the mixers' home (SCF iteration machinery inside the density library).  A design note comes
  to the user before any code (ChargeDensity is a tier-1 hub).
- **Accuracy**: "Yes, add it".  The user's two objections: the `eps = 1.0e-5` default in a qcCommon type is a user knob's default
  hidden in a library ("that default value smells off"), and "why just that one type of basis function needs it!?".  Finding: every
  facade consumes eps in the POLICY layer (the atom pilot sizes an atom's meshes for any basis, Slater included; the molecule pilot sizes
  the Becke mesh; the solid sizes the GPW rasters, V_loc routing, image tails and the Becke mesh); a pure-PW cutoff is a basis choice
  (pin 31's exemption).  qcGaussian_BS is the only LIBRARY importer, and only because `GridAccuracy` INHERITS `AccuracyTarget`; its
  GPW raster calibration (Gaussian pair-spectrum alias tails) is Gaussian-specific and stays, but needs eps only as a number.  The
  module header's "it lives this LOW because the term libraries consume it" is the RunPolicy excuse again.  The move: `GridAccuracy`
  takes eps as a plain double (no inheritance), so qcGaussian_BS drops the import; `qchem.Accuracy` (`AccuracyTarget`,
  `ClientConsumes`) moves up beside `RunOptions`; 1e-5 becomes a named default at `RunOptions::accuracy` with its justification.  Where a
  library takes eps there is NO default (controller 2026-12-22, after the user's remark on silent fallbacks, "too clever by half"): eps
  is a required constructor argument, so a forgotten eps fails to compile instead of quietly meaning "no target".  Where "no target"
  (stated grids, accuracy 0) is genuinely needed it is EXPLICIT (a named constant or its own factory), and every consumer that needs a
  target refuses it with a To-fix.  Libraries then see a per-term tolerance in Ha, as qcMesh's
  `SamplingAccuracy` already does.  Rides the small qcCommon branch with RunPolicy.
- **Streamable**: "Yes, record it" (user asked who its clients are and whether it is still useful).  `qchem.Streamable` (file
  `src/Common/stream.C`) is a data-free face: `Write(std::ostream&)` plus `operator<<`.  About 20 abstract faces derive from it --
  the tier-1 hubs Hamiltonian (four faces), BasisSet and IrrepBasisSet; Orbitals, Structure, KMesh, ReciprocalLattice, Symmetry,
  Irrep; the radial and Gaussian evaluators; the XC functionals -- so ~82 `Write` overrides exist, some test stubs `return os;`.
  Readers (by grep): tests and debugging (`cout << *bs`, gtest messages, `[fd_measures] <irrep>`), which is its purpose and stays; a
  few console lines straight to `std::cout` (step-7 #5's class, R5); and ONE production misuse: the Hamiltonian `Write`s a term into a
  string to NAME it in a response-gap refusal (`HamiltonianImp.C` `CollectResponse`, `Mixed.C`'s missing-response list), a debug dump
  used as a label (CLAUDE.md: name the query for what the client consumes).  First verdict (keep it as the debug printer) REVISED by
  the user: "I think it has mostly been eclipsed by the Report concept", then "Yes, retire it as the last step".  RETIRE Streamable as
  the Reporting split's final step, after R5: (1) the term-name query replaces the print-to-name use (V-TERM-NAME-FROM-WRITE); (2) R5
  moves the production `Write(std::cout)` lines into report scopes; (3) then each face drops the base and its implementers drop
  `Write`, delete-only, no numbers move; a test that wants to see an object reads the report or prints the facts it needs.  The face
  list (three are tier-1 hubs: Hamiltonian, BasisSet, IrrepBasisSet) goes to the user before step 3.  The term-name query (`Name()`, the
  `Vee_HF`-style names) is a hub face: it goes to the user with the HandOff design note (OOD V-TERM-NAME-FROM-WRITE).  Minor: the file
  is `stream.C`, its header says `Common/Stream.C`, the module is `qchem.Streamable`.

## Step 1: the dependencies (2026-12-21)

- **No qc\* library.**  qcCommon is a leaf of the link DAG, as it should be.
- **Third-party, each owned by one module:** OpenBLAS (PRIVATE, `Imp/Parallel.C`: the BLAS thread pin), serial HDF5 (PRIVATE,
  `Imp/HDF5.C`; its placement is with the user), nlohmann/json (`qchem.Json`, the one owner), tabulate (`Imp/Strings.C`,
  `Imp/Reporting.C`).  ONE LEAK: `qchem.Strings`' interface includes tabulate in its global module fragment and exports
  `MeasureDisplayWidth(tabulate::Table&)` and `l_colors` of `tabulate::Color`, so every importer carries tabulate through the BMI.
- **Inside the library** the module graph is acyclic: Reporting → Json; Imp/Reporting → Strings; SlotMap → InstanceToken;
  Iterators → FaceMissing; HDF5 → Outcome; PeriodicTable → Reporting.  The last is the one odd edge: a data table imports the run
  report only for `FormatGuard`, inside the inline test-oracle printers `RelativeError` & co. (see step 2).
- **Fan-in the link DAG does not show:** qcBasisSet (58 TUs), qchem/Calculation (66), qcSCFIterator (3) and qcElConfig (2) import
  qcCommon modules while reaching the library only through other libraries' PUBLIC links.  Every library that links qcCommon directly
  does import it.  Whether a library should link what it imports is a question for those libraries' own rows (step 1 there).

## Step 2: placement (2026-12-21)

Stays (generic machinery, broad clients): Reporting, Parallel, Outcome, FaceMissing, Json, Streamable, Diagnostics, stl_io, FPTrap,
SlotMap, InstanceToken and Iterators (controller ruling), PeriodicTable's data.  With the user: Environment, HDF5.  To step 3:
Accuracy, HandOff (V-MIXER-HOME), RunPolicy (V-RUNPOLICY-IN-LIBRARIES).  New candidates:

- **PeriodicTable's oracle helpers** (`RelativeError`, `RelativeHFError`, `RelativeDFTError`, `RelativeDHFError`: inline, printing
  to `std::cout`).  Their clients are IntegrationTests (8 files) and CLIapps/scfrun; they are test/report code beside a data table,
  and they are the only reason PeriodicTable imports Reporting.
- **Strings' physics labels** (`SPDFG`, `j2s`, `spins`, `superscripts`, `l_colors`).  Their clients are qcSymmetry's quantum-number
  writers (SphericalQNs, Irrep), WaveFunction's level tables and an ElConfig test.  `spins[]` is indexed by `static_cast<int>(Spin)`
  with `Spin {Down, None, Up}` defined in qcSymmetry: nothing ties the two together at compile time.  A `Label(Spin)` beside `Spin`,
  and the l/j labels beside the spherical quantum numbers, would leave `qchem.Strings` as the generic width probe.

## Step 7: the independent SOLID read (2026-12-21)

A read-only agent was given the code and the house rules, not this review's conclusions.  Its findings, each checked against the tree
(CONFIRMED = read in the code; PLAUSIBLE = consistent with the code, not demonstrated):

| # | finding | verdict | status (2026-12-22; user: "Yes, in that order") |
|---|---|---|---|
| 1 | **Reporting does seven jobs** (sink/cursor, tabulate renderer, field-format hints, the timing ledger, peak RSS, the symmetry `EmitFold`, `FormatGuard`); some is SCF vocabulary in the leaf (`HintFor` names `kerkerG0`, `smearingkT`, `minFD`; `LedgerTable` splits on "setup:"/"scf:"); about 10 importers use only `FormatGuard`.  The rebuild blast of 8a follows from it. | CONFIRMED | PLANNED: the Reporting split (doc/ReportingSplitDesign.md), R1 → R2 → R3 → R6, then R4, then R5, each its own landing (controller 2026-12-22) |
| 2 | **RunPolicy is policy inside a library**; libraries need only `XCSourceRoute`, but `Hamiltonian/Types.C` re-exports the whole module. | CONFIRMED; = OOD V-RUNPOLICY-IN-LIBRARIES | DONE: Q3 22a765553 (libraries import only `qchem.XCSourceRoute`; RunPolicy in the qchem library) |
| 3 | **PeriodicTable guards a run-time index with asserts only**: `get(Z)` asserts its bounds, `GetZ` returns 0 for an unknown symbol, so in Release `GetSymbol(GetZ("Xx"))` reads `elements[-1]`; three data-file opens are `assert(file)`; `nobleGasZ` is a mutable namespace-scope set; the class sits in the global namespace. | CONFIRMED | DONE: F1 86326bbb7 (throws on a bad Z, Z=0, a missing file; `nobleGasZ` constexpr); Q1 3d4999106 (the class into `qchem::`) |
| 4 | **Parallel exports two mutable globals** (`detail::g_workerOverride`, `g_blasOverride`, `inline int`, non-atomic) that carry a run's thread counts; any importer can write them. | CONFIRMED | DONE: F3 20565d705 (module-private, written only in a RAII scope; category ruled by the user 2026-12-22) |
| 5 | **Writers that bypass the pluggable console sink** and print to `std::cout`: `EmitFold`, `TimingWindow::Report`, `PrintHandOff`, `RelativeError`. | CONFIRMED (by reading) | `RelativeError` moved to qcOracle (P2, b6d53bf81; still std::cout, tests and scfrun only).  `EmitFold`, `TimingWindow::Report`, `PrintHandOff`: R5 (one console sink) |
| 6 | **`Accumulate`/`Max` lock only against each other**: a Scope opened on the main thread inside an `OuterFor` item races a worker's accumulate and moves its cursor. | PLAUSIBLE (threads step; check the TSan summary) | MEASURED, no live race (the Threads section: TSan 0, 0 writers in a parallel region).  Its two follow-ups (the wrong-lock comment, refusing a write inside a region) ride the Reporting split |
| 7 | HandOff is SCF vocabulary; `Imp/Environment.C` hard-codes deck keys. | CONFIRMED; already with the rows / the user | HandOff: moved to qcSCFAccelerator with the mixers' move to qcDensityMixing (V-MIXER-HOME, a973d8935, on main).  Environment's deck keys: CLOSED by P1 cbe5fd239 (Environment now in the qchem library, beside the deck) |
| 8 | `spins[]` indexed by a higher library's enum; tabulate leaks through Strings. | CONFIRMED (steps 1, 2 above) | DONE: P3 d5ccbb51c (`SpinLabel(Spin)` beside `Spin`; tabulate out of Strings' BMI) |
| 9 | Small: `Outcome::TakeValue()` returns `T&&` (dangles on a temporary); `Settings.dox` cites the deleted `qchem::Env`; `Iterators.C` includes an unused `<cassert>`; process-wide `H5Eset_auto2`; a load-time `setenv` in Parallel; `stl_io` puts a generic `operator<<` in the global namespace. | CONFIRMED | DONE: F2 6a2a89b52 (`TakeValue`), F1 (`Settings.dox`, Iterators), Q2 3444d3419 (`H5Eset_auto2` scoped to our calls; the `setenv` justified at its site).  KEPT: `stl_io`'s global `operator<<` (moving it risks lookup for no gain) |

Clean by its read: Outcome (bar 9), FaceMissing, InstanceToken, SlotMap, FPTrap, Json, Streamable, Accuracy, HDF5's interface,
Iterators, Diagnostics' interface.  C-API `void*` (FaceMissing's free deleter, FPTrap's handler, HDF5 callbacks) is forced at the
boundary.

## Export audit, bodies in interfaces, face coverage (2026-12-21)

**Exported names with no production client outside qcCommon** (a name grep over src/, IntegrationTests/, CLIapps/, pybind/; private
members and names used only by an exported template or inline in the same interface are excluded):

| module | exported, no production client | reading |
|---|---|---|
| Parallel | `PhysicalCores`, `ParseThreadCount` (tests), `FixBlasThreads` (Imp only); `InOuterLoop`, `OuterLoopScope`, `OuterThreads` (only `OuterFor` / `InnerThreads` in the interface) | un-export or move under `detail`; the template still reaches module-linkage helpers |
| Reporting | `NowIso`, `RunElapsed`, `AddTime`, `RenderJson` (tests only); `FormatHint`, `HintFor` (nobody) | = ReportingSplitDesign R3/R4 |
| PeriodicTable | `GetEnergyDHF`, `GetDHFOrbitals`, `DHFOrbitalRecord` (nobody, beside the DHF `RelativeError` printer); `GetEnergyHF`/`DFT`, `GetMaxL` (tests) | rides the oracle-printer question to the user |
| RunPolicy | `Deviates`, `AtParity` (tests); `XCDMMixOverride`, `XCDMBoost` (one deck test) | step 3 (V-RUNPOLICY-IN-LIBRARIES) |
| Diagnostics | `Registry`, `ParseList` (tests) | test seams; keep, say so at the declaration |
| HDF5 | `ReadInt` (tests) | test seam |
| FPTrap | `FPTrapConfigured` (nobody), `FPTrapArmed` (tests) | un-export `FPTrapConfigured` |

**Non-template function bodies in interface units** (CLAUDE.md: bodies belong in `Imp/`; a body edit rewrites the BMI): RunPolicy 14
(waits on step 3), PeriodicTable 10 accessors (one-liners; move with F1's follow-up if the printers leave), Parallel 4
(`InOuterLoop`, `InnerThreads`, the two RAII bodies; `WorkerThreads` and `ParseThreadCount` already moved in F3), Outcome 5, SlotMap 4,
FaceMissing 4 and Iterators 4 (templates' or trivial accessors), Reporting 5 (`Run`, `SubRun`, `FormatGuard`: RAII one-liners), five
more with one or two.  Only RunPolicy, PeriodicTable and Parallel carry enough edit history to matter (8a's blast table).

**Faces with no UTCommon test**: Accuracy, Environment (the retired-variable check has logic), HandOff, InstanceToken (`Alive`,
`Serial`), Iterators, stl_io, Streamable, Json (a re-export).  Environment and InstanceToken are the two worth a test here; HandOff
moves with V-MIXER-HOME.

## Threads (2026-12-22)

**Step 7 finding 6 (the `Accumulate`/`Max` vs cursor-writer race): not reached by any current path.**  `Accumulate` and `Max` take
`g_accumulateMutex`, but the cursor writers (`Set`, `Section`, `Row`, `Scope`, `Log`, `EmitFold`, `Begin`/`End`/`SubRun`) take no lock:
the contract (Imp/Reporting.C, at `g_stack`) is that parallel bodies never write sections.  An unlocked write inside a parallel region
would race a worker's tally, and would also misfile it, at whatever cursor the run's thread had open.  The evidence that nothing does:
- the weekly TSan run 2026-12-16 (e1611047, 4 threads, 2461 tests): 0 races;
- a stricter diagnostic (lane B, a temporary patch, reverted, never committed): every unlocked writer aborted when `omp_in_parallel()`,
  and `Accumulate`/`Max` logged when they ran in a region.  Over the short tier at `QCHEM_OPENMP_THREADS=4` (2645 tests, all passed):
  **0 writers and 0 tallies inside a parallel region**.  A positive control (a `Set` and an `Accumulate` inside `OuterFor(8)` at 4
  threads) aborted and logged as designed, so the zero is real.  (Diagnostic tree: its timings and numbers are not anchors.)

So no tally runs on a worker today; the lock guards a path the code may take later (the header's "a k-block fill" is a possibility, not
a measured call).  Two follow-ups for the Reporting split (doc/ReportingSplitDesign.md), not done here because they edit the interface:
the header says `Accumulate` "takes the same lock as the timing ledger" -- it is a separate mutex (`g_accumulateMutex`, not
`g_timesMutex`); and the cursor writers could refuse a call from inside an active parallel region (one `omp_in_parallel()` per write, not
a hot path) so that a later violation is loud in every build rather than found only by the weekly TSan run.

The rest of qcCommon's thread surface, read: SlotMap (mutex; its threaded-fill test), the timing ledger (`g_timesMutex`), `Phase` (a
per-thread stack), InstanceToken (atomic; G2's four-thread test), Parallel's overrides (F3: scope-only writes outside regions),
`Diagnostics::Scoped` (calling thread, outside regions), FPTrap (process mask set in main before any region).  Nothing else to change.

## Mut: planted errors (2026-12-27)

The step was added after this library's review (user, 2026-12-27: *"Good idea.  Yes, make it a standard step in the reviews."*).  `scripts/plant-errors` plants one error at a
time in a scratch worktree and runs UTCommon.  120 errors: 117 caught in the end, 3 equivalent (they change no result).

113 of them were tried on the tests as they stood: 49 caught, **64 missed**.  The other 7 were reworded or added later and ran only against the new tests.

| module | planted | missed at first | new tests |
|---|---|---|---|
| Parallel | 23 | 18 | `tests/Parallel.C`, new: this module had no test of its own here |
| Timing | 18 | 9 | a bucket's own time without its children's, processor time, order, peak memory, the open windows |
| SlotMap | 15 | 12 | assignment, `EraseIf`, `Filled`, `Bytes`; all of `InstanceSlotMap`, which had no test |
| PeriodicTable | 13 | 11 | textbook values in every column, the ends of each table, the refusals |
| Reporting, Reporting.Render | 31 | 8 | a table's units, dashes and rules, the raw blocks, the detail a console scope restores, tallies in rows |
| Iterators | 6 | 3 | both ranges element by element, the postfix step |
| Diagnostics | 5 | 3 | nested scopes, `off`, empty items |
| FaceMissing, InstanceToken, Outcome, Strings | 9 | 0 | |

The equivalent three: `OuterFor`'s dynamic schedule made static (only the speed changes); `SlotMap::Read` leaving an empty slot behind (no reader counts it); `Begin` not clearing a
cursor it has just moved away.

No planted error was a real one: the pass found no defect in the library, only what its tests did not say.  Two lessons for the next lists.  A test of threaded code must hold its
items long enough for a second thread to arrive, or one thread does all the work and the test proves nothing.  A bound stated loosely ("less than 100000 MB") does not test the unit.

Not planted: RunPolicy, FPTrap, Json, stl_io, Accuracy (names, switches and re-exports), and HDF5, which now lives in qcState.

## Step 8b: the end of the review (2026-12-27, on ee0760928)

The user's last look at the faces: *"Interfaces are fine, go ahead with the dependency diagram."*

### Who imports whom

![qcCommon dependencies](../diagrams/ModuleReview_qcCommon_8b_dependencies.svg)

Fifteen modules (20 at the start), 12 arrows, no other qc* library.  `scripts/importprobe` on qcCommon's own files confirms ten of the arrows with the
compiler: without that import the file does not compile.  The other two it cannot judge: Iterators -> FaceMissing is needed only when the template is used,
and Reporting.Render -> Reporting is a re-export.  Five arrows are in an interface (solid); the other seven are in `Imp/` units only.

The library's Doxygen page shows the same graph without the counts, generated and checked (`scripts/module-graph`, ctest `ModuleGraphsCurrent`).

FaceMissing and InstanceToken stay modules of their own, though each has an arrow from one small module only (asked by the user, 2026-12-27).  RequireFace is used on about 150 lines
outside qcCommon.  InstanceToken belongs to the OBJECT a cache is keyed by (IrrepBasisSet, RasterLadder), SlotMap to the cache's owner; merged, an edit to SlotMap would
recompile 530 files, not 363.

Two loops, both closed only through `Imp/` units, so C++ allows them and no rebuild runs around them:
- Reporting <-> Reporting.Render: a section that completes is rendered on the console, and the renderer reads the report's types;
- Reporting.Render <-> Timing: the renderer charges its own time to a bucket, and the timing table prints through the renderer.
They are inside one library, one job split in three interfaces (doc/ReportingSplitDesign.md), so they stay.

### Martin's metrics

![qcCommon main sequence, start and end](../diagrams/ModuleReview_qcCommon_8b_main_sequence.svg)

Made as at 8a (`scripts/importstatic` + `scripts/importtable`, every import line counted).

| module | importer files | Ca | Ce | I | A | D | a change recompiles |
|---|---|---|---|---|---|---|---|
| Reporting | 141 (169) | 132 | 3 | 0.02 | 0.00 | 0.98 | 358 |
| Parallel | 64 (59) | 61 | 0 | 0.00 | -- | -- | 258 |
| FaceMissing | 56 (53) | 49 | 0 | 0.00 | 0.00 | 1.00 | 466 |
| Timing | 46 (new) | 42 | 2 | 0.05 | 0.00 | 0.95 | 242 |
| PeriodicTable | 44 (47) | 44 | 1 | 0.02 | 0.00 | 0.98 | 140 |
| Outcome | 41 (38) | 41 | 0 | 0.00 | -- | -- | 734 |
| Json | 34 (30) | 23 | 0 | 0.00 | -- | -- | 386 |
| FormatGuard | 32 (new) | 32 | 0 | 0.00 | 0.00 | 1.00 | 37 |
| Diagnostics | 26 (24) | 24 | 0 | 0.00 | -- | -- | 64 |
| SlotMap | 18 (17) | 18 | 1 | 0.05 | 0.00 | 0.95 | 363 |
| FPTrap | 9 (6) | 9 | 0 | 0.00 | -- | -- | 29 |
| InstanceToken | 8 (5) | 8 | 0 | 0.00 | 0.00 | 1.00 | 530 |
| Reporting.Render | 5 (new) | 5 | 4 | 0.44 | -- | -- | 6 |
| Iterators | 4 (2) | 4 | 1 | 0.20 | 0.00 | 0.80 | 430 |
| Strings | 4 (6) | 4 | 0 | 0.00 | -- | -- | 5 |

(In brackets: importer files at 8a.  "A change recompiles" is `scripts/import-blast`: every file reached through any chain of imports, of 1175.
-- = no A: no non-value class found.  The tool misses `class [[nodiscard]] Outcome`; it is concrete, so it would sit at A = 0 with the rest.)

Reading: how far are the classes from the main sequence?  As far as they can be, D = 0.8 to 1.  The mean went from
0.81 to 0.96, mostly because Streamable, the only abstract module (D = 0), was deleted.  That is the design of a utility library: concrete, and used by everyone.  What the review could change is what a concrete
module costs the others, and there it moved: Reporting's importers went from 169 to 141, since its timing ledger, format guard and renderer are modules of their own.

**The importer count hides the reach.**  InstanceToken has 8 importing files and recompiles 530, through `IrrepBasisSet`; Outcome has 41 and recompiles 734, 664 of them through
`qchem.Symmetry.Group`.  8a's blast table multiplied by direct importers, so it understated these two.  The place to shorten the chain is the library that carries
it, so both are banked in `doc/ModuleReviewPlan.md` for the qcSymmetry and qcBasisSet rows.

### Interface stability

No volatility plot: since 8a the edits ARE the review.  For the record, `scripts/interface-stability` from 2026-12-21 to this commit counts 73 interface landings on the 15 modules:
3 only added declarations, 17 changed or removed one, 53 changed none (mostly documentation).  Whether the faces now stay still shows only over ordinary work: re-measure from
about the end of February 2027 and compare with 8a's 8 breaking changes a month.
