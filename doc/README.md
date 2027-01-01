# `doc/` — the folder IS the tier

The top of `doc/` is the whole live picture; where a file sits says what it is.  Live docs show only
(1) what is left and how to run the instrument, (2) lessons/gotchas.  History is archived in `Records/`.

**Three files, three questions.**  `CLAUDE.md` = *how do I work here*.  `Pins.md` = *what must the code obey*
(rulings earned by a wrong number).  A RECORD = *why is it this way* (evidence, rejected alternatives).
⇒ **A RECORD holds NO open work**: residual backlog goes to `OpenWork.md` (or the cleanup lists if it is
debt), durable rulings to `Pins.md`, conventions to `CLAUDE.md` — the same day — and the file moves DOWN a level.

⚠ **Source comments cite the old flat paths** (`doc/GPWPlan.md`, `doc/SymmetryUpgradePlan.md`, …); they were
not rewritten (a comment-only sweep forces a module rebuild).  Resolve one with `ls doc/*/<File>.md`.  Relative
links INSIDE moved files (`../src/…`) are one level off.

---

## `doc/` — LIVE (read what applies at session start)

| file | what it is |
|---|---|
| **`OpenWork.md`** | ★ **THE tracker (v4; ~100 lines is a TARGET, never a reason not to log a defect; past it = time for a session that works rows off — user 2026-10-22).  READ IT AT SESSION START.**  §1 NEXT · §2 MAJOR FEATURES · §3 ACCURACY / OPEN DEFECTS · §4 PERFORMANCE summary.  One row = next concrete action + the one record to read |
| **`HubbardUPlan.md`** | ★ **UNDER EXECUTION** — DFT+U: status, oracle table, ▶ START HERE next actions, gotchas.  Full history: `Records/HubbardUHistory.md`.  Retires to `Records/` when the U-functional lands |
| **`KAxisPlan.md`** | ★ **DESIGN (2026-10-27), for review** — the per-(k, σ)-block loop: threading it (KP), one q per star (Q9), the little group of q (D5) and the orbital-rotation primitive D_AO they share.  Phases P0–P6; §5 = the user's questions |
| **`GridEpsilonPlan.md`** | ★ **DESIGN (2026-10-30, lane A chunk C2), measurements first** — ONE accuracy target ε, every grid tolerance derived from it (raster N per multigrid level, routing, balls, κ, screens), V_loc long route (a) RULED, §K XC ball + XC-raster audit, R1.0r, R1.5 mixer G-space.  Retires to `Records/` when C2 lands |
| **`GeometryOptimizationPlan.md`** | ★ **DESIGN NOTE (lane B, 2026-11-07; rulings §12), awaiting the user's review of the rewrite** — geometry optimization, molecules first, on ANALYTIC forces: every term with its oracle (per-term FD at fixed D, libcint derivative integrals, PySCF), pin 32 per route, the mapping onto lane S's sprint, a Cartesian BFGS behind a coordinate map, grids fixed per optimization from the two-step audit, the H₂O grid-force evidence for ε.  Retires to `Records/` when the molecular optimizer lands |
| **`OOD-SOLID-Cleanup.md`** + **`CleanCode.md`** | the cleanup worklist (split 2026-10-01): OOD/SOLID debt vs non-SOLID hygiene, open rows only, original R/V/D ids citing `Records/CleanupHistory2.md` / `CleanupHistory3.md`.  `CleanupCandidates.md` is a 6-line redirect stub |
| **`HamiltonianSprintPlan.md`** | ★ **UNDER EXECUTION after the 2026-11-07 reboot** — the H rows of the cleanup, in order, with how each is validated and the design notes the user sees first |
| **`MinimumCheckPlan.md`** | ★ **UNDER EXECUTION (lane A, 2026-12-20, user ruling the same day)** — a converged SCF point is checked to be a MINIMUM (Davidson on the orbital Hessian from the ResponseKernel; an internal saddle stepped, an external one warned), steps M1–M7; design `Records/MinimumCheckDesign.md`.  Retires to `Records/` when M7 lands |
| **`SymmetryClientsPlan.md`** | **LIVE for its open cases (lane B, 2026-12-29; cases 1 to 5 and 9 of 15 built; part of the qcSymmetry review, which is open)** — every client that handles symmetry operations outside qcSymmetry, and which part of its work belongs inside |
| **`IrrepDesign.md`** | ★ **DESIGN (lane B, 2027-01-01), for the user's review** — `Irrep` without spin inside, its numbers by one accessor per family, `AnalyticSeed`, and the angular factors in qcSymmetry; six steps, none built |
| **`SymmetryGroupTheory.md`** | **LIVE, reviewed by the user (2026-12-30)** — the group theory behind the mesh: the imposed and the sorting group and why they should be one, each block's own group, any point group for molecules, the classes, the four libraries, the order of the landings; part F is the design of R3, Hartree-Fock with the whole group |
| **`InputDeck.md`** | ★ **HOW A RUN IS DESCRIBED, RUN, RECORDED AND REPRODUCED** — the JSON input deck + `rundeck` (D-ENV, 2026-10-04).  Rules, schema, the numbered revision record, `--set`, `--check`, the shipped decks, what the retired env knobs became.  **Read before running or varying a solid calculation** |
| **`Pins.md`** | ★ **27 durable invariants** (pin 1: no cut in r space).  Rulings, not preferences; cite as `doc/Pins.md pin N` |
| **`Benchmark.md`** | the standing head-to-head instrument vs CP2K: rules, run commands, the one per-iteration table (§5a), open perf levers (§10).  **COPY the run command; never reconstruct it** |
| **`ModuleToolchainPlan.md`** | `import std;` + modular Blaze fork — banish the preprocessor.  Deferred |
| **`LatticeGasPlan.md`** | Li/Na configuration enumeration.  Specced, not built |
| **`BatteryMaterialsRoadmap.md`** | the north star (Li/Na cathode voltage curves) |
| `README.md` | this index — keep current; a file that changes tier moves folder the same day |

## `doc/Records/` — RECORDS cited by open work (cite; never a queue; nothing here is trimmed)

| `InnovationCandidates.md` | TENTATIVE list of possibly-innovative techniques (user 2026-11-04): factored ρ, periodic Becke grids, global ε error control (the user's pick for most consequential), orbital-resolved self-consistent DFT+U with Gaussians -- each with its known prior-art leads; never a novelty claim |
| file | why it is here |
|---|---|
| **`CalcNetworkReview.md`** | the calculation-network / PES design (V-CALCNET, retired as a row 2026-11-06); cited by OpenWork's geometry level-1 row and the PES remainders (§3, §7).  Moved from the top of `doc/` 2026-11-07 |
| **`IntegralEngineDesign.md`** | the APPROVED design (user 2026-12-30) of the Gaussian integral engine as small abstract faces, with its steps; cited by V-ENGINE-ONCE |
| **`OpenWork_History1…5.md`**, **`CleanupHistory.md`/`2`/`3`**, **`BenchmarkHistory.md`** (incl. Benchmark.md verbatim as of 2026-10-01), **`GPWHistory.md`**, **`SymmetryUpgradeHistory.md`**, **`HubbardUHistory.md`** | the append-only closed record; trackers WRITE to these (History5 = the v3 tracker verbatim; CleanupHistory3 = the v2 worklist verbatim).  ★ A record of what was TRIED AND REJECTED is worth more than a record of what landed |
| **`LinearResponsePlan.md`** | A7 (DONE 2026-10-21): the theory-neutral `ResponseKernel` design (DFPT-U / CPHF / MP2 Z-vector), stages R0–R4 with their oracles and execution records; open items → OpenWork §2/§3 |
| **`CP2KBuild.md`** / **`CP2Kresults.md`** | how the primary oracle is built, and what it says |
| **`SCFStrategyPlan.md`** / **`OTNotes.md`** | convergence-acceleration boundaries; the 2026-07 GDM investigation (prior for row OT) |
| **`ParallelAndOraclePlan.md`** | the road to +U; residuals → row PAR |
| **`GPWPlan1.md`** / **`GPWGrids.md`** | GPW evidence trail; the table of every grid usage |
| **`GridSharpTerms.md`** | which Hamiltonian terms carry a Gaussian/erf feature and what each needs from a grid (ball vs raster, the alias formula, the 2026-10-25 measurements, the grid audit) — companion to `GPWGrids.md` |
| **`SphericalLatticePlan.md`** | 2026-08 MnO accuracy campaign (moment numbers are point probes, pin 4) |
| **`SymmetryUpgradePlan.md`** | executed; §9 is design questions, not a backlog |
| **`BasisSetTaxonomyPlan.md`** | the argument behind pin 14 |
| **`TestSuitePlan.md`** | the SCF suite as a checked product-space grid (grammar now in `CLAUDE.md`) |
| **`RunReportPlan.md`** | the reporting layer's standing design (pin 17) |
| **`IntegralCacheOwnershipPlan.md`** | executed 2026-11-14 (S0-S6): every integral cache has an owner (the basis set's `BasisCache`, a fit's slots, a term's SlotMap, a `PrimitiveStore`); no process-wide cache; each table reports its own bytes as it fills; the ERI4 RAM cap is a setup policy.  The why behind `BasisCache`, `InstanceToken`, `InstanceSlotMap`, `PrimitiveStore` |
| **`MeshFactoryPlan.md`** | executed 2026-11-21..12-06 (V-MESH-FACTORY, lane H; retired here 2026-12-16): the mesh RECIPE out of `qchem.Mesh` and the hubs, one `MakeMesh` per structure kind, libraries receive a built mesh or a `MeshMaker`; §7 records why the fits' `FitQuadrature` and `qchem.Mesh.Integrator` stay on the hubs (user ruling) |
| **`ThreeCentreFitCost.md`** | what the generated Coulomb fit's ⟨ab\|c⟩ costs and where (2026-12-30): the l order, the parity skip, the estimates that dropped two further changes, and why one pass over all orbital blocks saves nothing |
| **`GridSearchCost.md`** | what the Becke grid search costs and where (2026-12-30/31): the split of a mesh build, what each rung of the Si and MnO climbs decided, the batched partition weights with the two versions that missed the limit, and the steps left |
| **`cmakenotes.md`** | build-system notes for the module toolchain |

## `doc/OldPlans/` — RETIRED (32 files; executed and superseded; historical only)

⚠ **Two lessons the retirements taught:** (1) a plan that names a WORKSPACE or BRANCH rots silently — check
`ls ~/Code` and `git branch -a` before believing one.  (2) an index row saying *"only X remains"* is a CLAIM
about the tree — `git log -S<symbol>` before reading the argument.

## Not prose

`diagrams/` (SVG), `logs/`, `scripts/`, `Algebra/`, `GSData/`, `lyx/`, `libcint_ref.pdf`, `Hermite2.ods`.
