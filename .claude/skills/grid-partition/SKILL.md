---
name: grid-partition
description: Choose the site partition (Becke / SSF, plain or size-adjusted) for an atom-centred XC (and molecular delta-Hartree) mesh in a qchem deck, from the measured examples in doc/Records/PartitionTable.md, and check the choice in the run report. Use when writing or reviewing a deck's mesh.partition, when a run's mesh climb is slow or ends unsettled, or when asked which partition suits a structure. A LIVING document: add each new measured example.
---

# Choosing a grid partition (living document)

The user's ruling (2026-12-09): *"we should not try and capture the partitioning decision heuristics in code.  Rather make something
like a skill file that an AI agent can read as context and try and apply for deciding how to partition these grids."*  So the code
keeps ONE default (plain Becke) and every partition is a stated deck choice.  This file is the judgement; the evidence is
`doc/Records/PartitionTable.md` (cite its section when you apply a rule).  Update this file as new examples arrive (last section).

## 1. What a partition is, and how to state one

An atom-centred mesh splits space into one fuzzy cell per atom (a weight w_A(r), summing to 1).  Each atom's radial x angular rule
then integrates its own cell.  The partition decides where the cell boundaries sit and how sharp they are, which decides how many
points reach eps.  `qcMesh::Partition<Cell, Normalisation, Shift>` (`src/Mesh/BeckePartition.C`) has three orthogonal axes:

| axis | values | what it does |
|---|---|---|
| cell | `Becke` (1988, order 2 on molecules, 3 on solids) / `SSF` (Stratmann-Scuseria-Frisch 1996, a = 0.64) | the switching function's shape: SSF is sharper and exactly 0/1 outside \|mu\| < a |
| normalisation | `Plain` / `Laqua` (2018, R_cut 5 bohr) | Laqua drops pairs beyond R_cut: no effect unless some interatomic distance exceeds 5 bohr; refused on a forces/stress run (its kink) |
| shift | `None` / `BraggSlater` (Becke 1988 appendix, chi = R_i/R_j) / `TreutlerAhlrichs` (1995, chi = sqrt(R_i/R_j)) | moves each bond's boundary by the atoms' Bragg-Slater radii (`src/Common/Data/bragg_slater_radii.json`, NEUTRAL-atom radii); a = 1/4(1/chi - chi) clamped to +-1/2 |

Deck (`mesh.partition`), either the object or a paper name:

```json
"mesh": { "partition": { "cell": "Becke", "normalisation": "Plain", "shift": "TreutlerAhlrichs" } }
"mesh": { "partition": "TreutlerAhlrichs" }
```

Paper names: `Becke` (the default: Becke/Plain/None), `BeckeSizeAdjusted` (Becke/Plain/BraggSlater), `TreutlerAhlrichs`
(Becke/Plain/TreutlerAhlrichs), `SSF` (SSF/Plain/None), `ModifiedBecke` (Becke/Laqua/None).  On a solid, keep the mesh kind with it,
`"mesh": {"cellKind": "Becke", "partition": ...}`: the kind alone is still sized by eps (the raster pilot climbs it).  State only the
partition: never pin nRadial / angular with it unless you mean to stop the pilot's climb.  `mesh.beckeOrder` beside an SSF cell is
refused.  A size-adjusted shift needs a Bragg-Slater radius for every element (policy `PartitionRadii` refuses otherwise).

## 2. The measured rules, with their scope

Measured at LDA, eps 1e-5 x atoms, Gamma, one basis per structure.  "Points" = the mesh the pilot settles on (fewer = cheaper per
SCF iteration).  "Floor" = the error left at a fixed generous (140, GL89) mesh.  Source: `doc/Records/PartitionTable.md` (§ cited).

1. **Ionic bonds (LiF, NaF, TeF6 molecules; NaF and MgO cells): plain Becke.**  Both size adjustments RAISE the Coulomb and XC floors
   and need more points or never settle (§2, §3, §5 findings 1-3).  The neutral-atom radii put the cation (Li, Na, Mg) as the
   BIGGER atom, so the boundary moves INTO the anion, the opposite of the ion sizes.  At chi >= 2.9 (Bragg-Slater on these) a is
   clamped and the weight has a flat corner (dnu/dmu = 0) that the grids resolve badly.  On a cell the shift also costs x3-13 per
   point in the periodic image gather (§5 finding 5).  MgO cell: Treutler-Ahlrichs needs 1.9x plain's points and 6x the run time;
   Bragg-Slater (chi 2.5, clamped) did not settle in 2 h, its entry mesh 30 mHa off (§4, §5 finding 4).
2. **Covalent X-H bonds (H2O, CH4 molecules): Treutler-Ahlrichs (or Bragg-Slater on H2O).**  The heavy atom has the bigger radius, so
   the boundary moves toward H, where the bond's density minimum is: the right direction.  H2O: both shifts settle on 70k points
   against plain's 88k (half the run time) and lower the floors 13-75x.  CH4: Treutler-Ahlrichs ties plain; Bragg-Slater (chi 2.0,
   near the clamp) costs 1.8x the points for a 17x lower Coulomb floor (§2, §3, §5 findings 1-3).  Treutler-Ahlrichs is the safe
   pick of the two: it never cost points on an X-H molecule.
3. **Covalent heteronuclear CELL (SiC): plain Becke on wall time, though Bragg-Slater needs the fewest points.**  Bragg-Slater
   settles on 30k points against plain's 83k (0.36x), the covalent pattern again, but each mesh build costs ~x10 per point in the
   periodic gather, so the run is slower (258 s against 211 s).  Treutler-Ahlrichs and SSF tie plain on points and cost x1.2-x5.6 in
   run time (§4).  On a cell, judge a shift by run seconds, never by points alone: at today's gather cost (x3-13 per point) plain Becke
   is the fastest on every heteronuclear cell measured (NaF, MgO, SiC).  If the gather gets cheaper, SiC's 2.7x point saving would
   decide it: re-measure then.
4. **Homonuclear cell (Si diamond): SSF.**  43k points against plain's 109k, 194 s against 261 s (§4).  A homonuclear structure has
   no shift to choose (chi = 1).  On homonuclear MOLECULES (N2) SSF is worse: it never settled (§2).
5. **Direction decides, not steepness.**  LiF with Treutler-Ahlrichs and H2O with Bragg-Slater have the same chi (~1.7) and the same
   boundary slope, and opposite outcomes (§5 finding 3); so do SiC with Bragg-Slater and MgO with Treutler-Ahlrichs (chi 1.57, slope
   0.53: 0.36x against 1.9x plain's points, §5 finding 4).  Before choosing a shift, ask which way the neutral radii move the boundary
   relative to where the bond's density minimum really is.

## 3. When to keep the default

Plain Becke (`{Becke, Plain, None}`, the code's default) has the smallest WORST case on the whole measured set: at most 1.26x the
cheapest variant's points (H2O) and 1.35x SSF's run time (the Si cell), while every alternative has a case where it costs 1.7-2.7x,
never settles, or costs x3-13 per point on a cell (`doc/Records/PartitionTable.md`, verdict).  Keep it when:
- the structure is ionic, mixed, or you cannot tell the bond character;
- it is a periodic cell with a size-adjusted candidate (the gather cost dominates);
- the run computes forces or stress (Laqua is refused there; the shifts are untested for forces);
- the structure is outside the evidence (section 5).
Only move off the default where a rule in section 2 covers the structure, and say which rule in the deck's `_doc`.

## 4. Check the choice in the run report

Read the report, never the console (CLAUDE.md: "A GUI/binding must READ the report").  Since 2026-12-09 the SAVED record carries the
run's whole report: `rundeck` copies it, as the run ends, into `results.report` of `<name>.rNNN.json`, a verbatim copy of what the run
wrote (key order kept), so every path below works on the saved file as on the live report (in process: `qchem::report::GlobalReport()`
after `End()`, under the key `<name>@<startTime>#<seq>` (take the LAST key starting `<name>@`), `CurrentRunReport()` during the
run).  Since 2026-12-10 the report's root also says what run it is: `filed` {name, startTime, seq}.  Paths are relative to `results.report`; the console renders the same tree.

| fact | path under `results.report` | console |
|---|---|---|
| the partition the mesh was built with | `hamiltonian.nonlinearMesh.partition` (a name, e.g. "Becke 1988 cell, order 3, Treutler-Ahlrichs 1995 size adjustment (Bragg-Slater radii)") | `hamiltonian ▸ nonlinearMesh` ` partition ...` |
| the ENTRY mesh's points | `hamiltonian.nonlinearMesh.points` (and `nRadial`, `L`, `angular`, `dropped`): the mesh the run STARTED on, before any pilot climb | ` points N` |
| the SETTLED mesh, molecule | `gridPilot.rounds[n].hamiltonian.nonlinearMesh` `{partition, points, nRadial, L}` (the last round's) | `[Becke grid] ... points=N` per build |
| the SETTLED mesh, solid | `gridPilot.reconvergences[n].hamiltonian.nonlinearMesh.points` (with `xcQuadrature`: "handed in, built by the reference 'Becke climb: Becke (nR=..., L=...)'"); its partition is the stated one (a pilot climbs nRadial and L only; gate `SolidSetup.ACalibratedBeckeRecipeKeepsTheStatedPartition`) | `[XC quadrature] handed in ... (N points)` |
| did the climb reach eps | `gridPilot.settled` (true/false), `gridPilot.mesh` (the settled mesh's name), `gridPilot.auditRounds` | `gridPilot` ` settled true` |
| per-build cost | `timing["setup: becke mesh build"]` (solid) or `timing["setup: molecular XC mesh build (invariant points + the image check)"]` (molecule): `{seconds, calls, perCall, first, restPerCall, min, max, phases}` | `[timing]` ` setup: becke mesh build [xN, first F s, rest R s/call]` |
| the size-adjusted periodic warning | a row `{name: "PartitionPeriodicCost", decided, verdict: "warn", reason}` in a `policy` array (it quotes the measured per-point cost, section 2); every policy row the run met is in some `policy` array: `qchem::policy::Rows(report, "PartitionPeriodicCost")` walks them all | `policy` ` name PartitionPeriodicCost` |
| the stated recipe | `run.mesh.partition` `{cell, normalisation, shift, laquaRCut}` (the record's `run` block, outside `results`) | - |
| walls | `results.run.setupSeconds`, `results.run.scfSeconds` (outside `results.report`) | `RUN ... setup_s= scf_s=` |

What to compare: per-build cost / points gives the per-point price (x1 plain; a shift on a cell costs x3-13).  A run that is
`settled: false` reports the ladder's top, not a measured count.  On a cell compare `results.run.setupSeconds + scfSeconds` (the
console `[wall]` also counts a heavy-slot queue).  Records written before 2026-12-09 have no `results.report`: only the stated
partition and the walls.

The NESTED runs (since 2026-12-10): a pilot's reference runs, an audit's reference (the molecule's `coulombAudit`, the solid's
`gridPilot` comparisons) and a seed's bootstrap file their own reports.  The record carries them in `results.subRuns`, keyed as in
`GlobalReport()` (`<name>@<startTime>#<seq>`), each naming the run it began in at `filed.parent` and who started it at
`reference` {by, parent, at, ...}.  What a reference BUILT is there: its `hamiltonian.nonlinearMesh` and, for a solid pilot's
reference, every field of its console `[Becke grid]` line at its `hamiltonian.nonlinearMesh` (`nRadial`, `L`, `nDirs`, `points`,
`dropped`, `partition`; a Si pilot's 15 builds all matched, 2026-12-10).  Under an imposed group the fold's line files `foldOps`,
`orbits` (and `flipFixedPoints` for a magnetic group) in the same scope, and a replaced angular rule files `angularRequested` /
`angularReplacedBecause`.  Records written before 2026-12-10 have no `subRuns`.

## 5. Where the evidence stops

- LDA only; one basis per structure; one eps (1e-5); Gamma only on cells; free (unimposed) runs.
- Molecules: LiF, NaF, TeF6 (ionic), N2 (homonuclear), H2O, CH4 (X-H covalent).  No covalent bond between two heavy atoms in a
  molecule (CO, a C-C or C-N organic), no metal, no open shell.
- Cells: NaF, MgO (ionic rocksalt), SiC (covalent zincblende), Si (homonuclear diamond).  No metal, no transition-metal oxide, no
  surface or slab, no k-mesh.
- The pilot's ladder tops out at (140, GL89); "unsettled" means it needs more than the ladder offers.
- The TeF6 XC column is relative to the plain-Becke floor (its fine reference ran out of RAM).
- Nothing here is measured for forces, stress or geometry optimisation.
Outside these, keep the default and, if the choice matters, measure (next section) before deciding.

## 6. Adding an example

1. Decks, one per partition, in `~/Code/qchem6-runs/<Structure>/` (`scripts/rundir qchem6 <Structure>`), shaped like the Record's:
   - molecule: `{"structure", "model":"LDA", "accuracy":1e-5, "basis":{"data":...}, "coulomb":{"route":"Fit","fit":"Delta"},
     "mesh":{"partition":{...}}, "postSCF":[{"coulombAudit":{"route":"Exact"}}]}`, plus a floor deck at
     `"mesh":{"nRadial":140,"angular":"GaussLegendre","angularDegree":89,"partition":...}` and a reference at (400, GL101) with
     `"coulomb":{"route":"Exact"}`;
   - cell: `"mesh":{"cellKind":"Becke","partition":{...}}`, accuracy 1e-5, Gamma, `imposeSymmetry:false`, reference plain Becke at
     `{"cellKind":"Becke","nRadial":120,"angular":"GaussLegendre","angularDegree":65}`.
   Run all six Plain-normalisation partitions (Becke/SSF x None/BraggSlater/TreutlerAhlrichs), plus Laqua if some distance exceeds 5
   bohr.  State the structure's lattice constant, basis and pseudopotentials.
2. Run them ONE AT A TIME through `~/Code/qchem6-runs/heavy` under `scripts/snaprun` (RAM); cap a cell's run at ~2 h and report a
   capped run as unsettled with its points and per-build cost.
3. Tabulate: points, settled, E - E_ref (and dE_H for molecules), mesh builds (n, first, rest s/call), run seconds.
4. Add the tables and a finding to `doc/Records/PartitionTable.md`; then add or amend a rule in section 2 here, with its scope and the
   Record section it cites, and widen section 5.  A rule that a new example contradicts is restated, never deleted silently.
