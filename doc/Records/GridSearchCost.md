# The cost of the Becke grid search, and the batched partition weights (RECORD)

Lane S, 2026-12-30/31.  Asked by the controller: where one mesh build spends its time, what is built again from rung to rung, whether the climb
needs all its rungs.  VERDICT: a build is all partition weights, three quarters of them the neighbour search with its bounds.  Evaluating the
factors in batches of 16 takes a build to **x0.65 on Si k222 and x0.74 on plain NiO k222** with every bit of every weight unchanged (section 5).
Open work: doc/OpenWork.md, "The Becke grid search: what is left".

## 1. Where one build spends its time
Serial perf, main's rundeck at 053b88a05, inlined functions resolved, share of the build's cycles.  The box was loaded (~18), so trust
shares and ratios, not seconds.

| part of the build | Si k222 (11 meshes) | NiO k222, plain mesh (1) |
|---|---|---|
| weight products: each kept member against every image | 21.4 % | 25.2 % |
| gather: the four-factor bound of each image | 30.8 % | 22.8 % |
| gather: the one-factor bounds and the stop test | 14.4 % | 13.8 % |
| gather: positions, distances, buffers, the rest | 28.5 % | 32.8 % |
| gather: picking the nearest four | 2.5 % | 2.7 % |
| everything else | 2.4 % | 2.7 % |

- The build is all partition weights.  These two meshes have no symmetry fold and no image check; the angular set does not show.
- Per computed point that is not dropped early: ~1980 images (Si), ~3600 (NiO), of which only ~2.3 are members whose product is needed.
  So the neighbour search with its bounds (76 % / 72 %) costs three times the products it serves.
- An imposed oxide is cheap: symmetry computes 6,400 of NiO's 147,200 template points.  land189's panel, MnO: 13 meshes in
  19-24 s, 5-8 % of the run, PLUS 14-27 s for the site-adapted angular sets, which there cost as much as the weights.
- Share of all runs: last night's long tier 10 % (1649 of 16549 s), land192's short tier 8 %; single runs up to 85 %.

## 2. What is built again from rung to rung
- Whole meshes: none twice on Si and the free MnO.  CORRECTED 2026-12-31: the imposed MnO k222 panel run builds three of its 14 again in the
  confirming round (80/35, 80/41, 100/35; 24 % of its template points), after the first round's references were freed.
- **Site-adapted angular sets ARE built again**: 19 builds for 5 angular degrees in that run.  The memo belongs to the mesh maker, and every reference
  makes its own maker (`SolidCalculation.C`, `makerRef`), as does every pilot round's rebuild, so the memo only ever served the degree probe.  Fixed: section 5b.
- Radial nodes nest: node i of N sits at x = i/N, so nR 80 holds all 40 nodes of nR 40, and 60 shares every second node of 40.  At the
  same angular degree those weights are computed again.  Counting only nodes whose x is the same double: **21 % of Si's points, 15 % of
  MnO's** (climb/reuse.py, from the logged rung lists).  This corrects my first guess that nothing could be kept.
- Between angular degrees no direction is shared, so nothing carries.
- The offsets of the image layers are recomputed for every point, though they depend only on the point's home cell.
- The fold: none on a plain mesh.

## 3. What each rung decided (from the climbs' own records)
- **Si k222** (target 2e-5 Ha, ends at 80/35).  Radial differences decided: nR 40 1.3e-4 over, 60 2.8e-5 over, 80 4.4e-6 meets.  Every angular
  difference was already 4-5e-6; degree 29 was left only because a tail estimate used ratio 0.97.
  The two look-past meshes at degree 47 are 34 % of all points, and the one at nR 60 served a rung the radial axis then rejected.
- **MnO** (three climbs, target 4e-5, ends 80/47 at Gamma, 80/35 at k222).  Here both axes were really over at 40/29 (angular 1.1-1.6e-4,
  radial 2.1-2.3e-4), so the angular raises to 35 were needed.
- So not all 11 are needed on Si.  Settling the radial axis first would cost ~0.6-0.7 of Si's points and ~0.7 of MnO's, IF every
  decision came out the same.  That is arithmetic on two materials, not a measurement: a rule change, so last.

## 4. Changes, with the predictions made before any code

| step | change | build time | numbers move? |
|---|---|---|---|
| **1** | batch the three factor loops, 8 images at a time, multiplying in today's order | **x0.59 Si, x0.63 NiO** | no, bit-identical |
| 2 | reuse the per-point buffers and the layer offsets | up to another x0.75 (a guess: half of the 28 % row) | no |
| 3 | carry weights of repeated radial nodes, in a memo that lives with one geometry | x0.79 Si, x0.85 MnO | no |
| 4 | tabulated Lebedev rules at degrees 41 and 47 (590 and 770 directions, today 882 and 1152) | x0.78 Si | yes, a grid change |
| 5 | radial axis first | ~x0.6-0.7 | yes, a rule change |

- Step 1's factors come from a scratch program with the same formula and the project's compile flags (climb/batch.cpp, alternating order, 4 runs):
  products 0.55, four-factor bound 0.30, one-factor bound 0.28; 1.94 million values compared, 0 differing bits.  It imitates the loops,
  it is not the library, so x0.59 is a prediction.  Expect 0.55-0.65.
- Si k222 as a whole, from my earlier 143 s of 160 s: step 1 -> ~101 s; steps 1 and 3 -> ~84 s.  Imposed oxides gain only a few per cent.
- Steps multiply only roughly.  I did not measure steps 2-5.

## 5. Step 1, the code: the factors in batches of 16
`src/Mesh/BeckePartition.C`, every partition kind.  The products of a kept member, the four-factor bound, the one-factor bound and the stop test
are evaluated 16 images at a time and multiplied in the old order.

Mesh build seconds, serial, against main's land194 binary, order alternating:

| pair | Si k222, 11 meshes | ratio | NiO k222 plain, 1 mesh | ratio | load |
|---|---|---|---|---|---|
| 1 | 170.6 -> 85.3 | 0.50 | 10.45 -> 7.71 | 0.74 | 9-17, uneven: do not quote |
| 2 | 118.7 -> 75.5 | 0.64 | 8.04 -> 6.24 | 0.78 | 4-6 |
| 3 | 121.5 -> 80.1 | 0.66 | 8.17 -> 5.92 | 0.73 | 3-4 |

Whole Si run: 132 -> 89 s and 135 -> 93 s.  Energy (all printed digits) and iteration count unchanged.  Prediction was 0.59 / 0.63.

**Two versions failed the agreed limit (x0.75 on Si) first, and why:**
- Batches of 8: x0.80-0.85.  clang 23 unrolls an 8-lane loop completely before its vectoriser runs, and the square roots and divisions of the two
  main loops stayed scalar.  The scratch program that gave the prediction had simpler loops and did not show it.
- Batches of 16: x0.77.  A second pass that tightens the left-out bounds still called the scalar four-factor form, one image at a time.
- So: after vectorising, read the instructions (objdump) and profile again; a smaller time alone did not say what was left.

**The bits:**
- Unit tests, all 12 partition kinds: every row length 1-50, the early stop on and off, a coincident pair, a point on a nucleus, whole periodic weights.
  The reference asks the same partition one image at a time.
- Main's build against this one, 99,234 values (weights, gathered images, kept members, work counts) on Si, MnO and a triclinic cell: identical.
- Ten planted errors, each fails the test program (two by abort): own image not left out, tail one late, one last bit in one lane, early stop per batch,
  own factor kept, short batch padding, shift indices swapped, on-nucleus bound, polynomial order, stop test without its eps.

## 5b. Step 3, the code: one maker per geometry, and the repeated weights kept
Two commits, both the same bits.  (1) A climb's references and a pilot round's rebuild keep the cell's mesh maker while the geometry is exactly the
same (`KeepMeshMaker`), so its angular-set memo serves the whole climb.  (2) While a pilot will follow, the maker keeps each computed partition
weight, one row of directions per (partition rule, radius), and frees them when the pilot's rounds end (`PartitionWeightMemo`).

One serial run each, user-mode instructions by function (perf, 2e7 per sample; steady on a busy box where seconds are not):

| | main (land195) | one maker | + kept weights |
|---|---|---|---|
| MnO k222 imposed: angular-set builds | 19 | 5 | 5 |
| MnO: instructions in the angular sets, 1e9 | 73 | 28 | 28 |
| MnO: instructions in the partition, 1e9 | 213 | 213 | 140 |
| MnO: whole run, 1e9 | 3913 | 3823 | 3747 |
| MnO: weights computed / reused | 273,760 / 0 | 273,760 / 0 | 178,952 / 94,808 (35 %) |
| Si k222 plain: instructions in the partition, 1e9 | 508 | 507 | 415 |
| Si: whole run, 1e9 | 653 | 653 | 554 |
| Si: weights computed / reused | 943,520 / 0 | 943,520 / 0 | 748,860 / 194,660 (21 %) |

- Energies (all printed digits) and iteration counts equal in all three: MnO -61.3325645127, 21; Si -7.77847985163, 24.
- Kept at most: MnO 1.9 MB, Si 5.9 MB (the run report's `keptWeightsMB`).  The MnO estimate before coding was 1-2 MB.
- The three meshes MnO's confirming round and raise build again now compute no weight at all.
- Angular sets counts only the functions named for them (the NNLS and its set-up); the maker's saving on the whole run is larger, 90e9.

**Wall seconds on a quiet box** (2026-12-31 22:32-22:54, serial, load 1.0-1.4, order alternating; frozen binaries: section 5's code, which landed as
land195, against both commits of this section, which landed in land199; `pair.sh`, `pair.out`, `maker/`):

| | before | after | ratio |
|---|---|---|---|
| Si k222 plain: mesh builds (mean of 3; spread 0.3 / 1.6) | 72.7 | 59.9 | 0.82 |
| Si k222 plain: whole run (spread 0.7 / 1.6) | 84.9 | 72.0 | 0.85 |
| MnO k222 imposed: angular sets (1 pair) | 20.7 | 8.3 | 0.40 |
| MnO k222 imposed: mesh builds | 22.8 | 21.2 | 0.93 |
| MnO k222 imposed: whole run | 423.4 | 413.0 | 0.98 |

- Energies (all printed digits) and iteration counts equal before and after.
- **MnO's mesh builds save less than the instruction counts said (213 -> 140), because the box was quiet**: 11 builds, not 14.  On the busy box the pilot
  released the kept point sets three times to avoid swapping and built those meshes again, and those rebuilds are where its kept weights save most.  So
  on imposed MnO the single maker is the gain when memory is free, and the kept weights are one when it is short.

## 6. The free (plain-mesh) oxide
MnO AFM-II free, Gamma, `decks/MnO_AFM2_free.json` with `mesh {"cellKind":"Becke"}`, serial under perf, target 4e-5 Ha, converged in 19 iterations.

- **14 meshes, 932 s of 1262 s (74 %)**; its Phi tables another 96 s.  The imposed MnO at Gamma spends 23-24 s on 13 meshes (another basis).
  This replaces the ~7 min estimate above.
- Split of a build: products 24 %, four-factor bound 24 %, one-factor bounds 18 %, positions and buffers 28 %, nearest 3 %, rest 2 %.
  Step 1 predicts **x0.59** here too: the run would go from 1262 to ~880 s.  Step 3 would keep 23 % of the points.
- Climb: 40/29 -> 80/47 (radial/angular degree) in 5 raises.

### A. The last radial raise came from the known tail-estimate defect (OpenWork, "tail estimate without a same-axis ratio")
At nR 60 the radial difference to nR 80 is under target, but the rule takes its ratio from the last reading at any other rung.  When only the
angular degree moved, that ratio is near 1 and the estimate explodes.  In all four MnO climbs on record:

| climb | difference 60->80 | rule's estimate | with the ratio from nR 40->60 | differences 60->80 plus 80->100 |
|---|---|---|---|---|
| free | 1.93e-5 | 1.08e-4 OVER | 2.1e-5 | 2.0e-5 |
| imposed, Gamma | 2.16e-5 | 5.3e-5 OVER | 2.4e-5 | 2.2e-5 |
| imposed, Gamma, U 4 eV | 2.33e-5 | 5.6e-5 OVER | 2.6e-5 | 2.4e-5 |
| imposed, k222 | 2.61e-5 | 5.8e-5 OVER | 2.9e-5 | 2.7e-5 |

Each stayed under the 4e-5 target, so nR 60 would have passed.  On the free run that leaves out the last three meshes: x0.61 of the points,
and a final mesh a quarter smaller for every later iteration.  **Not a proposal to flip the rule:** the obvious repair already failed once
(NaF at 1e-4 stops 1.16x over, on the ANGULAR axis; same tracker row).  A radial-only form is the candidate to test.

### B. The ladder's angular rungs are out of order in cost
Degree 47 uses 1152 directions, degree 53 only 974, because 47 is not tabulated here and falls back to Gauss-Legendre.  This run settled on 80/47
with 218,544 points; 80/53 has 185,072 and is one rung better.  Tabulated rules at 41 and 47 (590, 770) give x0.78 of this climb's points;
no new table is needed to drop degree 47 in favour of 53.

### C. What the number-moving steps would save on this run (points, from the logged rungs)
| change | points |
|---|---|
| tabulated 41 and 47 | x0.78 |
| radial ratio from its own axis | x0.61 |
| radial axis first, same final mesh as today | x0.75 |
| radial first, plus the own-axis ratio | x0.49 |
| all three | x0.39 |

These replay today's differences on another rung order; nobody has run the changed climbs.

**Suggested order for the user's decision:** B first (no rule changes, only which directions a degree uses), then A, tested on the banked ladders
(NaF, LiF, Si, MnO), and radial-first last.  Data, all under `~/Code/qchem6-runs/Q2/stageC/`: batchB (section 5), counts (section 5b: counts.sh, meshinstr.py), climb/MnO_free_becke.{log,data}, climb/where_MnO_free.txt, plainox.sh.

## 7. Tabulated Lebedev rules at degrees 41 and 47: DECIDED (user 2026-12-31, "Yes, switch"), built on lane-s-lebedev-41-47
**What changed.**  `LebedevMenu` holds 41 (590 directions) and 47 (770), so a climb on a plain mesh builds them in place of Gauss-Legendre, and a
STATED Lebedev 36-41 / 42-47 builds the rule it asks for (48-52 still build 53).  Checked against two other codes' tables (PySCF, CP2K) and by
`Mesh_AngularDegree.LebedevKillsEveryHarmonicToItsDegreeAndNotTheNext`.  Imposed solids cannot move: `TheAngularSchemeNeverReachesAnImposedMesh`.

**The two climbs that settle elsewhere, against the same model on a stated (140, 65) mesh** (`~/Code/qchem6-runs/Q2/stageC/leb/land/`), Ha:

| run | before | off by | after | off by | reference |
|---|---|---|---|---|---|
| H2O multipole J, LDA | -75.8773072 (100/29) | -9.4e-6 | -75.8772938 (100/35) | +4.0e-6 | -75.8772978 |
| O2 triplet, LSDA | -149.2991576 (120/47) | +5.0e-6 | -149.2991446 (100/35) | +1.80e-5 | -149.2991626 |
| O2 triplet, PBE | -150.2128385 (120/47) | +4.6e-6 | -150.2128260 (100/35) | +1.72e-5 | -150.2128432 |

O2 keeps its 2e-5 target but with little left: 1.3e-5 of it is the coarser radial count (at 120 radial, degrees 47 and 65 agree to 3e-8).  The
two axes' errors add, which is the sum rule's question.  The measurements the decision was taken on follow, as written then.

Lane A's tables (590 and 770 directions; the unit test measures them exact to degree 41 and 47) in place of Gauss-Legendre (882 and 1152).  A
measurement patch, never committed: `~/Code/qchem6-runs/Q2/stageC/leb/measurement.patch`, with decks, logs, `table.py`.

**Accuracy at one converged D**, |dE_xc| in Ha against Lebedev 65 at the same radial count, at rotations 0.5 / 1.1 rad (a SOLID's ladder uses 0.5):

| system | target | Lebedev 41 | GL 41 (today) | Lebedev 47 | GL 47 (today) |
|---|---|---|---|---|---|
| NiO k222, plain mesh | 4e-5 | 3.7e-6 / 1.2e-5 | **5.5e-5** / 2.9e-5 | 1.8e-6 / 1.8e-5 | 4.8e-6 / 1.4e-5 |
| MnO free, Gamma | 4e-5 | 1.6e-6 / 5.7e-6 | 1.9e-5 / 1.6e-5 | 4.9e-7 / 7.8e-6 | 2.9e-6 / 6.1e-6 |
| Si k222 | 2e-5 | 4.0e-6 / 4.7e-7 | 2.4e-7 / 7.2e-6 | 9.2e-7 / 6.9e-7 | 5.6e-7 / 1.2e-6 |
| LiF, Gamma | 2e-5 | 1.3e-7 / 3.9e-7 | 1.4e-6 / 1.3e-6 | 7.1e-8 / 8.0e-7 | 1.7e-7 / 5.4e-7 |
| NaF, Gamma | 2e-5 | 3.1e-7 / 1.7e-7 | 2.2e-7 / 4.5e-7 | 4.7e-8 / 4.3e-7 | 3.4e-8 / 2.4e-7 |

**Molecules climb UNROTATED rules** (`MoleculeCalculation.C`, angRot 0), so theirs are measured unrotated.  (CORRECTED the same day: the first
version of this table had molecules at 0.5 / 1.1 rad, which no molecule run uses.  These runs reproduce the climbs' own differences.)

| molecule, nR | target | Lebedev 41 | GL 41 (today) | Lebedev 47 | GL 47 (today) |
|---|---|---|---|---|---|
| I2, 100 | 2e-5 | 5.7e-8 | **6.3e-5** | 2.4e-7 | **2.1e-5** |
| I2, 120 | 2e-5 | 9.1e-7 | **4.2e-5** | 1.4e-6 | 9.4e-6 |
| C10H22, 100 | 3.2e-5 | 7.4e-6 | **4.0e-5** | 1.8e-6 | 1.3e-5 |
| C5H12, 100 | 1.7e-5 | 2.9e-6 | 1.4e-5 | 6.9e-7 | 4.6e-6 |
| P4, 80 | 4e-5 | 8.6e-6 | 5.5e-6 | 1.1e-6 | 1.6e-6 |
| TeF6, 120 | 7e-5 | 1.4e-7 | 2.6e-6 | 2.5e-7 | 6.2e-7 |
| TiCl4, 100 | 5e-5 | 1.7e-6 | 9.7e-7 | 1.4e-7 | 4.0e-7 |

SF6, WF6, UF6, H2O and CH4: every rule under 1e-6.  Bold: over the target.

**Cost, real runs of the default climb** (both on the kept-weights code):

| | today | tabulated |
|---|---|---|
| MnO free: points over all meshes | 1,719,392 | 976,832 (x0.57) |
| MnO free: settles on | 80/47, 218,544 points | 80/41, 112,128 (x0.51) |
| MnO free: peak RAM | 2364 MB | 1552 MB |
| MnO free: energy | -61.3031456 | -61.3031500 (-4.4e-6) |
| Si k222: points over all meshes | 582,968 | 597,048 (x1.02) |
| Si k222: settles on | 80/35, 42,950 points | 80/41, 58,404 (x1.36) |
| Si k222: energy | -7.7784799 | -7.7784894 (-9.6e-6) |

So the x0.78 of sections 4 and 6 (today's decisions, cheaper meshes) was wrong both ways: the decisions change.

**Which runs change.**  Free solids and MOLECULES that climb past degree 35 or look past it, and any run that STATES Lebedev 36-52 (it gets 53
today).  Not imposed solids: their angular sets are the site's own.  Tests: 9 of 3251 short ones move (7 by under 5e-8 Ha, all stating 41 or 47),
2 of the 14 nightly ones that build such a mesh.  Two climbs settle elsewhere: H2O multipole J +1.34e-5 (now 5.5e-6 from PySCF, was 7.9e-6;
its 1e-6 anchor fails), O2 triplet +1.3e-5 (120/47 -> 100/35, target 2e-5).  One table test (degree 36 resolves to 53) must be restated.
CORRECTION: an earlier count ("6 short and 4 long tests, none settles there") had left out the molecules; 48 banked molecule climbs ended on GL 41 or 47.

## 8. For the user's decision: the radial tail estimate (measured 2026-12-31): do NOT take the own-axis ratio alone
The candidate: at a radial reading, take the ratio from the last reading at another RADIAL count, and today's estimate where there is none.
(The raw difference there would be unsafe: I2 at 80/35 reads 1.7e-5 with at least 1.0e-4 left.)  444 climbs, 212 from run records and the rest from test logs:

- As an estimate it is good: 47 readings, never below 0.98 of the radial error measured further up.
- It stops earlier on 4 systems: free MnO, imposed MnO at Gamma (U 0 and 4 eV) and at k222, TeF6.
- **On imposed MnO it stops too early.**  True error at one D against 100/53, target 4e-5:

| mesh | Gamma | k222 | |
|---|---|---|---|
| 60/35 | **-5.2e-5** | **-5.9e-5** | where the candidate would stop |
| 80/35 | -3.0e-5 | -3.3e-5 | where k222 stops today |
| 80/47 | +2.1e-6 | +3.9e-6 | where Gamma stops today |

  Each axis meets the target there; their errors add (radial about 2.2e-5).
- **The angular error is the real defect; the needless radial raise hides it.**  At nR 60, degree 35 to 47 moves E by 3.2e-5 (Gamma) and 3.7e-5
  (k222), where the climb's angular estimate at 60/35 read 1.7e-5 and 1.6e-5, half of it.  It took its ratio from the difference below (29->35 against
  35->41, a drop of 8-11x), but 41->47 does not drop at all.  Only after the radial raise did the climb look one rung past and see that.
  Of 202 banked climbs whose last angular reading met, 25 rest on such a ratio from below, with no look past.
- Looking one rung past there does not cure it: replayed in section 9.
- Judging the SUM of the two estimates as well would catch all three imposed MnO climbs and TeF6; then only free MnO still gains (last mesh x0.75).
  The same sum test would raise 15 of the 390 climbs that settle today (9 systems), so it costs more than it saves -- but one of the 9, I2, is truly over target (section 9).
- With tabulated rules free MnO already costs x0.57, so little is left for this change.

**Found on the way:** the two axes are judged one at a time, so a settled mesh may deliver up to twice the target.  Section 9 has one that is over.

## 9. The angular look-past, replayed (2026-12-31): it does not cure imposed MnO, and the settled mesh that IS over target is a sum of two axes
The candidate: where an angular estimate would meet through the ratio from the rung BELOW, look one rung past (unless the early bound already holds).
Replayed on 446 climbs (records and test logs) from one D per system, `~/Code/qchem6-runs/Q2/stageC/leb/replay25.py`, `census25.py`, `cost25.py`; three
test climbs by running a throwaway build of the change.  Today's rules:

- **Really over target: none of the 25 on the angular axis alone** (24 measured; Kr2 judged from its own climb, 40x inside).  The estimate from below was
  never below the measured angular error on the 11 that would look past (I2 1.4e-5 read, 9.4e-6 true; TiCl4 2.8e-5, 2.0e-5; C10H22 2.5e-5, 1.3e-5).
- **On BOTH axes together 4 of the 25 are over:** I2 at 120/47 (three records) is 2.4e-5 off 180/65 against 2e-5, angular 9.4e-6 plus radial; each axis
  met alone.  I2 at the tight target, 140/53, is 3.8e-6 against 2e-6: the radial ladder ends there and the run said so (UNAUDITED).
- **Settle elsewhere: none of the 25.**  14 are covered by the early bound at no cost, 11 look past and still meet.  Of the test climbs one moves:
  `MeshPilot.AGeometryRunRaisesAMeshThatMissesEpsOnMatrixElements` 100/35 -> 120/47 (whether 100/35 was over there is not measured); it still passes.
- **Cost:** one or two extra meshes: x1.1 of the climb's points for I2, x1.3 C5H12 and C10H22, x1.4 TiCl4 and UF6.
- **Imposed MnO at 60/35 is NOT reliably caught** (target 4e-5; the radial raise left out):

| | angular estimate today | with the look-past | radial, own axis | both added | true error |
|---|---|---|---|---|---|
| Gamma | 1.7e-5 | 3.5e-5, **meets** | 2.4e-5 | 5.9e-5 | 5.2e-5 |
| k222 | 1.6e-5 | 4.2e-5, over by 4% | 2.9e-5 | 7.1e-5 | 5.9e-5 |

  At k222 the raise would go to 60/41, itself 4.5e-5 off.  With today's radial rule nothing changes: the radial raise is the larger and goes first.
- **What catches both is judging the SUM of the two axes' estimates**: MnO at Gamma and k222, and I2 (1.1e-5 + 1.9e-5).  It flags 15 of the 390
  climbs that settle today (9 systems; I2 over, imposed MnO k222 at 0.83 of target, the others not measured).
- **With the tabulated rules:** I2, C5H12 and C10H22 need no look past (the early bound covers them) and I2 at 120/47 is 1.6e-5 off, inside its target;
  TiCl4 and UF6 still take one mesh; imposed solids do not change (their angular sets are the site's own).

## 10. Reusing the per-point buffers and the image offsets: measured 2026-12-31, not built
User-mode instructions of a whole serial run, from the counts of section 5b (`~/Code/qchem6-runs/Q2/stageC/share2.py`, sampled every 2e7):

| share of the run | Si k222, plain | MnO k222, imposed |
|---|---|---|
| the whole partition build | 76.9% | 3.8% |
| image offsets: the cube loop with its skipped interior | 2.0% | 0.1% |
| image offsets: set-up and `ToCartesian` | 4.8% | 0.2% |
| every allocation and copy in the run, the partition's or not | 2.0% | 1.2% |
| **ceiling, if all of it cost nothing** | **8.9%** | **1.4%** |
| the gather's rescans of every image at each layer (P-set, bounds, stop) | 26.5% | 1.5% |

- The ceiling is not reachable: a stored offset is still loaded, and the distance to the point is per point.  And a point's own cell changes from
  direction to direction near an atom, so the store needs a table per cell and a scratch object through the gather's three callers.
- Not worth its code.  The rescans are three times larger; whether they can be cut with the same bits is not tried.

## 11. The climb judges the SUM of the two axes' estimates (replayed 2026-12-31 under the tabulated rules; user 2027-01-01, "Yes, build it")
**Built** as `ClimbRules::Judge::Sum` (`kBeckeJudge`), the Becke climb's rule; the atom's and the density ball's climbs keep theirs.  The built engine
reproduces all 66 rows of this replay.  A raise made by the sum alone files the policy row `QuadratureMeshErrorSum`.

Before it, each axis had to meet the target alone, so a settled mesh may be off by up to twice the target.  The rule replayed: the radial axis is read first, the
angular axis must fit in what it leaves, and where only the sum is over, the axis with the larger estimate is raised.

**How.**  The real climb engine with a measurement patch (never committed), on tables of E_xc at one converged D per system and every ladder rung: 22
systems, one climb each, no second round.  Error = against the finest mesh of the table (molecules 180/65, plain solids and NaF imposed 140/65, MnO
imposed 120/53).  Files: `~/Code/qchem6-runs/Q2/stageC/leb/` (`Climb.sum.C`, `climbreplay.C`, `sumreplay.py`, `sumhalf.py`, `tab_*.txt`).  Without
the rule the replay stops where the real runs of section 7 did (H2O multipole, O2, free MnO, Si k222).

**At the default target (1e-5 Ha per atom) 18 of 22 settle on the same mesh.**  The rows that move, cost more, or are over target:

| system | today | error / target | sum rule | error / target | climb points | final mesh |
|---|---|---|---|---|---|---|
| Xe2 | 80/29 | **1.26** | 100/29 | 0.35 | x1.67 | x1.25 |
| MnO imposed k222 | 80/35 | 0.84 | 80/41 | 0.39 | x1.15 | x1.36 |
| NaF, Gamma, plain | 40/29 | 0.75 | 60/35 | 0.12 | x3.52 | x2.16 |
| LiF, Gamma, plain | 60/35 | 0.30 | 80/35 | 0.18 | x1.79 | x1.33 |
| NaF imposed | 40/29 | **1.03** | the same | **1.03** | x2.14 | x1 |
| WF6 | 80/29 | 0.23 | the same | 0.23 | x1.53 | x1 |
| O2 triplet | 100/35 | **1.003** | the same | **1.003** | x1 | x1 |

Unmoved at no cost, and inside the target: H2O (three Coulomb routes), CH4, I2, TiCl4, P4, SF6, TeF6, C5H12, Al k222, MnO imposed Gamma, Si k222, MnO
free, NiO k222.

**At three targets, and against the blunt alternative of halving the target per axis** (geometric means over the 22 systems):

| target | over target: today | sum rule | halved | climb points: sum / halved | final mesh: sum / halved |
|---|---|---|---|---|---|
| default | 3 (worst 1.26) | 2 (1.03) | 0 | x1.18 / x1.46 | x1.07 / x1.24 |
| half | 2 (1.13) | 2 (1.13) | 1 (1.11) | x1.08 / x1.20 | x1.06 / x1.14 |
| a tenth | 4 (5.6) | 2 (4.1) | 2 (4.1) | x1.13 / x1.21 | x1.11 / x1.18 |

- **What the rule cannot cure is an estimate that reads low**: in the misses it leaves, the two estimates already add up to less than the target (O2
  1.5e-5 read, 2.0e-5 true; NaF imposed 1.97e-5, 2.05e-5; Al k222 at a tenth 3.5e-7, 4.1e-6), or the radial ladder has ended (I2 at a tenth).
- The cost is in the climb and the audit; the SCF iterations pay only the final-mesh factor.
- Points, not seconds.  Imposed MnO at a tenth asked for one rung outside its table, so its cost there is a lower bound.
- **Not measured:** LiCoO2 k222, UF6, C10H22, the `MeshPilot` geometry test (judged on matrix elements).  The test anchors that moved are at the end of this section.

**Which axis to raise** (user 2027-01-01: "We are really doing a 2D search {Nr,L or Nangular} but the cost function is non trivial: 1) error<epsilon and 2)
minimum N=Nr * Nangular"; and "We don't need a perfect solution here.").  Replayed: raise the axis that removes the most measured error per added ln N,
or the cheaper one where either alone brings the sum under target, at every raise, beside "the larger estimate".  N/Nmin = the settled mesh over the
smallest table mesh that meets the target together with every finer one (geometric mean, standard direction counts; known only in hindsight).

| target | over target: before / larger / per cost | N/Nmin: before / larger / per cost | climb points: larger / per cost |
|---|---|---|---|
| default | 3 / 2 / 1 | 1.14 / 1.22 / 1.21 | x1.18 / x1.20 |
| half | 2 / 2 / 2 | 1.20 / 1.27 / 1.27 | x1.08 / x1.05 |
| a tenth | 4 / 2 / 2 | 1.00 / 1.11 / 1.10 | x1.13 / x1.14 |

A wash, so the simpler rule stands: the larger estimate is raised.  Per cost cures O2 (1.003 x; 140/29 for 100/35, the same size), takes NaF Gamma from 60/35 to 60/29, makes Si k222
larger (100/41), sends imposed MnO k222 to 120/35, outside its table (not counted as over, error not measured), and moves 7 meshes instead of 4.
Files: `raisechoice.py`, `raisechoice.patch.py`, `raisechoice.txt` in the same directory.

**In the test suite** (2027-01-01: short tier, panel and periodic, eight long gates, against land204).  Twelve tests moved, and each is a run whose two
settled estimates added up to more than its target before; no other energy or iteration count changed.  One anchor was missed (water, delta Hartree, LDA) and re-judged.

| system (tests) | mesh before | now | off the reference before | now | target | reference |
|---|---|---|---|---|---|---|
| H2O all-electron, delta Hartree, LDA (7), LDA hybrid (1), PBE (1) | 100/29 | 120/35 | -9.3 uHa (LDA) | +3.5 | 30 | PySCF, exact J and XC |
| MnO k222 imposed (1) | 80/35 | 80/41 | 33.6 uHa | 15.5 | 40 | 120/53 at a fixed D (`tab_MnO_imp_k222.txt`) |
| Si k222 imposed (1) | 80/41 | 100/47 | -2.4 uHa | **-4.7** | 20 | 140/65, a run on the same rasters |
| H2O pseudopotential, a target of 0.3 uHa (1) | 100/35 | 100/41 | moved -0.11 uHa | | 0.3 | not measured |

- **Water's miss was the mesh's, not the fit's**: LDA runs at stated meshes sit -9.3 (100/29), +3.5 (120/35), +2.5 (140/65) and +1.6 uHa (180/65) off PySCF, and exact J
  at 180/65 is 0.01 off.  The run is a near-threshold case: its estimates add up to 32.8 uHa against 30, the replay's table gave 29.6, so the replay called it unmoved.
- **Si got slightly worse**: its two errors partly cancelled at 80/41.  The rule bounds the error, it does not make each answer better; both are far inside the target.
- **Cost seen**: the test that re-converges water 19 times for its force (`OnTheDeltaHartree..._Long`) takes 361 SCF iterations where it took 304, and 604 s alone for
  336 s in the nightly (the box was shared, so the seconds are rough).
- Files: `~/Code/qchem6-runs/Q2/stageC/h2oconv/`; sweep logs `~/Code/qchem6-runs/sweeps/LastTest.{short,long6,panel,rerun}.lane-s-sumrule.log`.
