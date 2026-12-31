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
- Wall times of a confirming pair on a quiet box: not taken yet.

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
