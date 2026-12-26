# Reporting split: a design note (module review of qcCommon, step 7 finding 1 and finding 5)

DESIGN NOTE for a user ruling (lane B, 2026-12-21).  No code is changed by it.  Evidence: `doc/Records/ModuleReview_qcCommon.md`
(step 8a: the rebuild blast; step 7: the independent SOLID read).  If the ruling is "go", this note becomes the plan and moves to
`doc/Records/` when the last step lands.

## The problem, measured

`qchem.Reporting` (`src/Common/Reporting.C`, 425 lines; `Imp/Reporting.C`, 982 lines) is imported by **166 files outside qcCommon**,
more than any other qc module but `qchem.Types` and `qchem.Blaze`.  Over two months **20 landings touched its interface**; each one
rebuilt all 166 (20 × 169 importer files = 3380, 7× the next qcCommon module).

It does seven jobs:

| job | interface | importers using it (heuristic grep of 166) | interface landings in 60 days that touched it |
|---|---|---|---|
| A. the run bracket: `Begin`/`End`/`Run`/`SubRun`, `GlobalReport`, `NestedRuns`, `Depth`, `RunElapsed`, `NowIso` | :41-124 | ~74 | 6 |
| B. the cursor writers: `Set`, `Section`, `Row`, `Scope`, `Accumulate`, `Max`, `InSection`, `Log` | :256-380 | ~65 | 9 |
| C. console config + renderer: `SetConsole`/`ClearConsole`, `RenderConsole`, `RenderJson`, `Detail`, `FormatHint`, `HintFor` | :126-142, :382-402 | ~6 | 4 |
| D. the timing ledger: `AddTime`, `Timed`, `Phase`, `TimingWindow` | :144-247 | ~43 | 7 |
| E. `PeakRSS_MB` | :291-298 | 1 | 0 |
| F. `EmitFold`, the symmetry-fold announcement | :300-319 | 3 (all in qcBasisSet) | 2 |
| G. `FormatGuard`, a stream-format RAII guard | :404-423 | ~33 | 1 |

Some importers use almost nothing of it: **15 use only `FormatGuard`**, about **19 only the `report::json` type** (or nothing we could
detect), and **15 only the timing ledger**; 51 use nothing beyond timing and the guard.  Three landings in the window were
timing-only and two renderer-only, yet each rebuilt every reporting client.

Two smaller defects ride on the same code:

- **SCF vocabulary in the leaf (OCP).**  `HintFor` (Imp :660-678) is a table of field names and units: `kerkerG0`, `smearingkT`,
  `minFD`, `momSmearPenalty`, `densityEcut` ... ("grows with each migrated section"): every new reported quantity edits qcCommon.
  `TimingWindow`'s table splits its totals on the bucket prefixes `setup:` / `scf:` and computes SCF s/iteration (Imp :804-852).
- **Console writers that bypass the sink (finding 5).**  `SetConsole`/`ClearConsole` make the console pluggable (the GUI detaches
  it), but four writers print to `std::cout` regardless: `EmitFold` (Imp :540-558, "unconditionally"), `TimingWindow::Report`
  (Imp :977, "ALWAYS: a facade run driven from a test or a session has no console attached"), `PrintHandOff` (`HandOff.C:23`) and
  PeriodicTable's `RelativeError`.  A GUI that detaches the console still gets them on stdout, and the hand-off line never reaches the
  json.

## Proposal

Split by what a client NEEDS, keeping the name of the face most clients use, so the bulk of the importers change nothing.

| step | new home | takes | importer edits | what it buys |
|---|---|---|---|---|
| R1 ✅ | **`qchem.FormatGuard`** (qcCommon, no imports) | G | ~33 files gain `import qchem.FormatGuard;`; the ~15 guard-only ones drop `qchem.Reporting` | the guard's users leave the 425-line BMI.  **DONE** 2026-12-22, lane-b-reporting 1d8dd53fd: 35 users, 20 drop Reporting; the class is now `qchem::FormatGuard` |
| R2 ✅ | **`qchem.Timing`** (qcCommon, imports Reporting for `TimingWindow::Report`'s cursor write) | D, E | ~43 files import it; ~15 timing-only drop Reporting | a timing edit rebuilds ~43, not ~166 (7 of 20 landings were timing).  **DONE** 2026-12-22, lane-b-reporting 77d29c47e: 42 users, 20 drop Reporting; the interface imports no Reporting (only its Imp does), names unchanged in `qchem::report` |
| R3 ✅ | renderer **out of the interface** | C's `RenderConsole`/`RenderJson`/`FormatHint`/`HintFor` stay exported only for the ~6 that call them, in a `qchem.Reporting.Render` module; `SetConsole`/`ClearConsole`/`Detail` stay in Reporting | ~6 | a renderer edit (4 of 20 landings) rebuilds ~6.  **DONE** 2026-12-22, lane-b-reporting c1279f223: the module is `qchem.Reporting.Render`; 4 units import it (Reporting's and Timing's Imps, valgen, the Reporting tests) |
| R4 ✅ | **units travel with the data** | `HintFor`'s field table | each writer of a listed field (about 20 keys) | qcCommon stops naming SCF fields; the GUI gets the units too.  **DONE** 2026-12-23, lane-b-solid-iterate 4c67e12e2 (option 1, user ruling 2026-12-23 "Carried with value (Recommended)"): `report::Unit`, `Set(key, v, Unit)`, `AddUnit`, `WithUnits`; the `"@units"` sidecar; `FormatHint`/`HintFor` deleted.  One console fix: the snap's lattice angle alpha printed "a.u." (the table read every "alpha" as an exponent), now deg; lengths bohr.  The timing table's groups landed as 739d723c4: the window's opener names them (`report::TimingGroup`; the policy layer's `policy::RunTimingGroups()`), so the ledger names no SCF phase |
| R5 ✅ | **one console sink** | the four `std::cout` writers | the 4 sites | a detached console is silent; a hand-off is filed.  **DONE** 2026-12-23, lane-b-solid-iterate d206ddeb2 (as built: below R5's section; `ClearConsole` returns to std::cout, silence is `SilenceConsole`; the `handoffs` row deferred) |
| R6 ✅ | **`EmitFold` to its owner** | F | 3 sites in qcBasisSet | a fold edit rebuilds qcBasisSet only.  **DONE** 2026-12-22, lane-b-reporting e7b9cdf5d: `qchem.BasisSet.FoldReport` (`qchem::BasisSet::EmitFold`); its two reads of the sink's internals became two GENERIC report faces, `UpsertRow` (a keyed row at the cursor, deduplicated) and `ClockStamp` |
| R7 ✅ | **`qchem.Streamable` retired** (user 2026-12-22: "Yes, retire it as the last step"; 2026-12-25: "Yes, add both") | the `Write`/`operator<<` face 18 abstract faces derived from (79 `Write`s) | -- | an object shows itself through the run report, one channel.  **DONE** 2026-12-25, lane-b-solid-iterate bfb27ebde (labels, the faces, the hubs) and bf6949fd9 (`hamiltonian.terms`, the `structure` section); as built: section "R7: the face list".  The row as it stood: `doc/Records/CleanupHistory3.md` §"Reporting R7" |

After R1-R3 and R6 (all DONE 2026-12-22) the face `qchem.Reporting` is A + B + the console switch: the run bracket and the cursor writers, which is what
"the run report" means in CLAUDE.md, and what ~110 clients use.

### R4: how a unit reaches the renderer (the one real design choice)

**RULED 2026-12-23: option 1** (user, "Carried with value (Recommended)"); landed as 4c67e12e2.  What it found on the way: a
`Scope` renders only the members it changed and skipped objects, so it dropped the sidecar too (now carried for the members it
renders); and a value filed through a typed record rather than json (the ladder's `Decision::facts`) carries its units in the
record (`Decision::units`), applied where the record becomes json.

1. **Carried with the value (recommended).**  `report::Set(key, value, Unit{"Ha", 6})` writes the value and a sidecar
   `"@units": {key: {unit, precision, fixed}}` in the same node; `RenderConsole` reads the sidecar; `HintFor` keeps only the generic
   fallback.  The json carries its own units, so the GUI and HDF5 readers get them for free.  Cost: the about 20 writing sites name
   their unit (they know it; today the leaf guesses it from the key).
2. A registry each library fills at load.  Rejected: a process-wide mutable table filled by static initialisers is exactly what the
   mutable-statics rule forbids, and its order is unspecified.
3. Leave the table where it is.  Zero cost now; every new quantity keeps editing the bottom of the DAG.

The `setup:` / `scf:` split in the timing table is the same question for the ledger: the policy layer opens the run's
`TimingWindow`, so it can hand the window its total groups (`{"setup:", "SETUP TOTAL"}, {"scf:", "SCF TOTAL"}`) and the
per-iteration denominator.  The ledger then names no SCF phase.  **DONE** 739d723c4: `TimingWindow(label, driver, groups)` with
`report::TimingGroup {prefix, total, perIteration}`; the four run windows pass `policy::RunTimingGroups()`; a window with no groups
prints its buckets alone (the test-only windows).  Every `[timing]` table in the short tier prints the same totals as before.

### R5: the console sink

Today the configured console is null (silent) until a driver calls `SetConsole`, which is why `TimingWindow::Report` and `EmitFold`
write to `std::cout` directly: a facade run from a test has no console attached and was silent.  Proposal: the four writers go
through ONE function, `report::Console()`, which answers the configured stream, or `std::cout` when none was ever configured, and
nothing after `ClearConsole()`.  A test or a session keeps printing exactly as now; a GUI that detached the console is silent.  The
hand-off line also files a `handoffs` row at the cursor, so it reaches the json.  (`PrintHandOff` moves with OOD V-MIXER-HOME and
`RelativeError` with the step-2 placement question; R5 applies wherever they land.)

**AS BUILT 2026-12-23** (lane B; user ruling "Yes, one sink (Recommended)", and: *"For "one sink " at some point GUI app will be adding a
console log window.  That new sink will have to be Liskov substitutatble for std::cout."*).  Three console states, documented at
`SetConsole` in `qchem.Reporting`: DEFAULT (sections render nowhere, `Console()` = std::cout), ATTACHED (`SetConsole(os)` or a
`ConsoleScope`: sections and `Console()` on `os`), SILENT (`SilenceConsole()`: nothing prints, the json as ever).  Two departures from
the proposal above, each for the proposal's own invariant ("a test or a session keeps printing exactly as now"), both ACCEPTED by
the user 2026-12-23 ("Accept the split (Recommended)"; the deferred row as described):
- **`ClearConsole()` returns to DEFAULT, not to silence**, and silence is its own call.  The deck runner and the GPW harness clear the
  console at every run's end, so "silent after `ClearConsole()`" would have muted the `[timing]` / `[fold]` / `[handoff]` lines of every
  later run in the same process (a gtest binary run whole, as TestMate does).
- **The `handoffs` json row is NOT filed yet.**  At the hand-off's cursor a new row renders with its enclosing section, so it would add
  console text the golden traces and every deck log would show.  It waits for a json-only key in the renderer, or goes with
  `PrintHandOff` when OOD V-MIXER-HOME moves it.
What landed: `report::Console()`, `SilenceConsole()`, `ConsoleScope` (RAII, restores the previous state); the three always-on writers
(`TimingWindow::Report`, `EmitFold`, `PrintHandOff`, its body now in `SCFAccelerator/Imp/HandOff.C`) compose their whole line or table
and hand it to `Console()` in one write plus a flush (line granularity: a sink never sees half a line; the fold line's precision flags
live on its local stream); `deck::Run` attaches `Console()` through a `ConsoleScope` instead of hard-wiring std::cout and clearing, so a
host's stream survives a deck run, and its own `[stem]` lines go to `Console()`.  (`RelativeError`, the fourth writer, left the library
with qcOracle, b6d53bf81: a test-oracle printer.)  WHICH THREAD writes: the run's own, outside any parallel region; a cursor write
(`Set`, `UpsertRow`, `Section`, `Row`, `Scope`, `Begin`, `End`) or a `Console()` call from inside one THROWS (`qchem::InParallelRegion()`,
new in `qchem.Parallel`: an active OpenMP team or a concurrent `OuterFor` item); `Accumulate` / `Max` stay open to workers under their own
lock (their comment no longer says "the timing ledger's lock").  Gates: `Reporting.TheConsoleIsStdoutUntilAttachedAndSilentOnlyWhenSilenced`,
`Reporting.TheTimingTableGoesToTheAttachedConsoleAndNowhereElse`, `Reporting.AReportWriteFromInsideAParallelRegionIsRefused` (UTCommon),
`HandOff.ALogWindowSinkReceivesWhatStdoutWouldWholeLinesAtATime` (UTSCFAccelerator: a streambuf built as a GUI builds one receives
byte for byte what std::cout does, one whole line per flush).  REMAINDER: 608 other direct `cout` lines in 92 production files still
bypass the sink (OpenWork 3G row "608 direct `std::cout` writes").

## R7: the face list (lane B, 2026-12-25) -- ✅ EXECUTED 2026-12-25

**The ruling** (user 2026-12-25, relayed by the controller; asked "Should lane B remove `Streamable` from all 18 classes, hubs included, and add both
report entries (my recommendation), or do the removal only?"): *"Yes, add both"*.  The table and the two gaps below describe main BEFORE the change.

**As built.**
- `Symmetry::GetLabel()` is the virtual each family implements; `Irrep` and `Orbital_QNs` answer `Label()`.  Every family's text is pinned by
  `SymmetryLabels.*` (UTSymmetry), written against the old printing code first.  The keys that hold a label (state file `irrep`, the orbital-table store, the
  pairing of up and down levels) hold the SPATIAL label, which never had the trailing blank, so none changed.  `Orbital::GetLabel()` lost it: `Level::label`
  reads `1A1`, not `1A1 `, for an unpolarized run.
- `hamiltonian.terms`: `tHamiltonianImp::ReportTerms`, called by every `Add`, inside the caller's `hamiltonian` scope only.  A hybrid's exchange mixer is one
  term, "Mixed".
- `structure`: `qchem.Structure.Report` (`ReportStructure`), one level in to the section `Calculation::ReportRunStructure` opens in the build run, before the basis.
  `netCharge` is the ion the user stated: the core charge a pseudopotential run adds to an atom's or molecule's sites is taken off again.  A cell's
  sites state no charge, so a solid's read 0.
- Left out on purpose: libxc's thresholds and the k weights (not asked for; no row reads them).  `FunctionFitter::Write` was left too, on
  a hub not among the five named to the user; it went on 2026-12-26 (75d3b5de4, user "Yes, remove it").  `stl_io` keeps its container printer (user 2026-12-22, "I agree just leave it for now") and loses
  the one for vectors of pointers; nothing imports it now.

**How it was read.**  In a throwaway copy of main 7faa9da58, `Streamable`'s `operator<<` was marked `[[deprecated]]` and everything built (libraries, tests,
CLIs), so the compiler named every use: 94 sites.  Direct `->Write(os)` calls were searched for.  The report column was read off real runs (Ne
HF, H2O DFT in C2v, Si at k = Γ through `rundeck`) and off the code that files each key.

**The finding.**  Outside the tests, everything printed through `Streamable` is a LABEL (a symmetry, an irrep, an orbital's quantum numbers).
No run prints a basis, a Hamiltonian, a structure, an orbital group, an evaluator or a functional this way: their `Write`s are reached only by
tests, or by another `Write` that nothing calls.  So no run loses any output when they go.

| face (**bold** = tier-1 hub) | classes with a `Write` | what it prints | who prints it today | the same fact in the run report |
|---|---|---|---|---|
| `Symmetry` | 7 | the block's label (`s`, `A1`, `(0,0,0)`) | runs, through `GetLabel()` / `Irrep` and directly | yes, wherever a block is named |
| `Irrep` (and `Orbital_QNs`, derived) | 2 | the label, the spin arrow, the principal number | runs: console lines, refusal messages | yes, through `Irrep::Label()` |
| **`tHamiltonianTerm`** | 21 | one line of prose per term | one unit test | PARTLY: see gap A |
| **`tHamiltonian`** | 1 | all its terms' lines | one unit test | PARTLY: see gap A |
| `ExFunctional` (LDA) | 5 | the functional's name or weights | nobody | the model's name (`scf.standard.model`) |
| `GGAFunctional` | 3 | the name and libxc's thresholds | only the GGA term's `Write` | the model's name; NOT the thresholds |
| **`tBasisSet`** | 1 | its blocks, one after the other | unit tests | yes: `basis.*` |
| **`IrrepBasisSet`** | 21 | family, size, symmetry; some exponents | unit tests | yes: `basis.perIrrep`, `basis.functions` (each function's centre, l, exponents) |
| radial `Evaluator` | 3 | N and the exponent range | only a basis's `Write` | yes: `basis.functions` |
| Gaussian `Evaluator` | 3 | class name and size | nobody | size: `basis.perIrrep` |
| `Block`, `GaussianRF` | 1 + 1 | one contraction's exponents and polarizations | only a basis's `Write` | yes: `basis.functions` |
| `Triangle3D` | 1 | a table of recursion coefficients | nobody | no (a debugging dump) |
| `Orbital` | 2 | label, occupation, energy, coefficients | only an orbital group's `Write` | no; the console's level table and the state file have them |
| `Orbitals` | 1 | the group's orbitals | nobody | as above |
| **`Structure`** | 4 | atoms, charges, positions, cell | unit tests | NO: see gap B |
| `ReciprocalLattice` | 1 | the reciprocal cell | nobody | no; it follows from the cell |
| `KMesh` | 1 | k points and weights | one unit test | the points as block labels; the mesh in the deck record; NOT the weights |

18 faces, 79 `Write`s, five of the faces in the hub snapshot.

**Two gaps in the report itself.**  They exist today and dropping `Streamable` does not make them worse.
- **A: no list of the Hamiltonian's terms.**  `hamiltonian.*` names only the terms with a mesh, a fit or a Coulomb route.  Kinetic, nuclear attraction,
  ion-ion, the pseudopotential terms and exact exchange do not appear.  (A solid that ran the grid audit lists them there.)  Fix: one key,
  `hamiltonian.terms`, each term's `Name()`.
- **B: no structure.**  A deck run's record holds it beside the report (`run.structure`); an atom or molecule driven through the facade has it nowhere.
  Fix: a `structure` section (elements, positions, net charges, the cell when there is one).

**`Name()`** (user 2026-12-25: "I think the plan is to eliminate Streamable and add a Name() function.").  Where a client asks for a name today: Hamiltonian terms
(have `Name()`), basis blocks (have `Name()`), symmetries (`GetLabel()`), irreps (`Label()`), orbitals (`GetLabel()`).  Nobody asks the other faces for one, so
none is proposed for them; a new `Name()` waits for its first reader.

**Proposed steps, after the user's answer.**
1. Labels first.  `Symmetry::GetLabel()` becomes the virtual each symmetry implements; `Orbital_QNs` gets a `Label()`; every `<< symmetry` and `<< irrep`
   asks for the label.  THE TEXT MUST NOT CHANGE: it is also a KEY (the orbital-table store, the pairing of up and down levels, the
   state file's `irrep`), so a test pins each family's text first.  One visible change: `Irrep`'s `Write` puts a blank where an unpolarized block has no
   spin arrow and `Label()` does not, so some console lines and `Orbital::GetLabel()` lose a trailing blank.
2. The 13 faces outside the hubs drop the base and their `Write`s.
3. The five hub faces drop it, one snapshot commit citing the user; `qchem.Streamable` and `stl_io`'s printer for vectors of pointers go.
4. Tests: two assert on `Write` text (`VxcProductSpace`, `Mixed`) and ask term names instead; the others only print, and drop the line.

Same kind, but not through `Streamable`: `FunctionFitter::Write` (**a hub**) and `IrrepCD::Write` have no caller and could go in step 3.  The `Write`s
of the Response results, the U estimators and the basis trim are printed by runs on purpose and stay.

## Risks and checks

- **Golden console traces.**  `SCFTrace.GoldenTracesUnderThePOSIXLocale` / `SolidConsoleIsTheGoldenTrace` compare console text.
  R1, R2, R3 and R6 move code without changing output.  R4 must print the same units and precision as the table did (the golden traces
  check it); R5 must not change what a test sees on stdout.  Each step lands on the short tier + RelChecked + anchordiff at 0 movers,
  plus the golden-trace tests by name.
- **Nothing moves a number**: every step is reporting, timing or formatting.  No long or panel tier.
- **Thread safety is unchanged** by the split.  The `Accumulate`/`Max` lock covers only those two calls (step 7 finding 6, PLAUSIBLE):
  that is the threads step's question, checked against the weekly TSan summary, and independent of this note.
- **Rebuild cost of the split itself**: R1 and R2 each rebuild everything once.

## The asks

1. Split as above (R1-R3, R6), in that order, each its own landing?
2. R4: units carried with the value (option 1)?
3. R5: one console sink, `std::cout` by default, silent after `ClearConsole()`?
