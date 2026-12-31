# What the generated Coulomb fit's three-centre integrals cost, and where (stage C, lane S, 2026-12-30)

A RECORD: measurements and the arithmetic behind them.  Open work is in `doc/OpenWork.md` and `doc/OOD-SOLID-Cleanup.md` (V-DFT-BASISSET).
Runs, decks and scripts: `~/Code/qchem6-runs/Q2/stageC` (`make_fits.py`, `make_e4.py`, `model.py`, `estimate.py`, `ana.py`, `pairs.sh`, `rows.jsonl`,
`rows_e4.jsonl`, `rows_skip.jsonl`, `rows_pairs.jsonl`).

## 1. The question

Stage C of V-DFT-BASISSET was conceived as one pass over all orbital blocks for the 3-index integrals.  Before building it: how much of a run could it save, and what does make the generated
Coulomb fit's integrals ⟨ab|c⟩ expensive (TeF6 with a pseudopotential: 20 s on 4 threads, against 0.3 s with A1)?

Method: user-space cycles and instructions from `perf` inside `MakeRepulsion3C`, one thread, LDA, no imposed symmetry, main's Release `rundeck` at b63c3ef77 for the ε 1e-5 runs and the same
code (bbe47e270) for the rest.  The box was shared, so wall times are not quoted: the instruction counts repeat to 0.3% or better, the cycle counts follow the load.
The kernel is `GaussianRF::Repulsion3CGroupBlock`.  Its parts: **R** the Hermite-Coulomb table of a primitive triple, **V** the sum over the fit function's Hermite terms, **P** the sum over
the orbital pair's Hermite terms, and the rest (accumulation into the contracted integrals, and about 4-7% of cycles in small index functions the profile does not place).

## 2. Change 1, the fit functions placed in order of l: confirmed

On these elements all generated functions of an atom share ONE exponent list, and the kernel shares primitive work only between CONSECUTIVE functions of one l.  The Cholesky's selection order
mixes the l values, so little was shared.  The two orders were given as fit-basis files and run in interleaved pairs.  Predictions were written down before the runs.

| set | fit functions | predicted | instructions | cycles, pair by pair | whole run, instructions |
|---|---|---|---|---|---|
| H2O, ε 1e-5 | 224 | 0.55 | 0.522 | 0.519, 0.500, (0.393) | 0.68 |
| CH4, ε 1e-5 | 335 | 0.63 | 0.624 | 0.623, 0.614, 0.629 | 0.74 |
| TeF6, ε 1e-5 | 895 | 0.40 | 0.324 | 0.328, 0.323, 0.327 | 0.48 |
| H2O, ε 1e-4 set | 155 | 0.51 | 0.460 | 0.449 | 0.67 |
| TeF6, ε 1e-4 set | 568 | 0.42 | 0.324 | 0.286 | 0.53 |

- Energies agree to all 12 printed digits within each pair, with the same iteration counts.
- The bracketed 0.393 came from a pair run under heavy load; its instruction count is the same as the others'.  The ε 1e-4 sets have one pair each.
- The ε 1e-4 sets are lane H's `p1l3` settings (τ 1e-5, l ≤ 3, one added l).  A first try used decks that state no generator settings; that `rundeck` makes the τ 1e-6 set at every ε, so
  those runs repeated the 1e-5 set and are not evidence.
- The decision rule was "within 20% of the prediction".  Four pass; **TeF6 at ε 1e-4 is 23% better than predicted, outside it**.  Section 3 gives the reason for the bias.
- The plan's first "today" column was wrong: it took the order from `tools/oracle/generated_fitbasis.json`, which the script writes sorted.  Corrected before any run.

Landed as land191 (lane H, c927ef2f1: a stable sort of the finished list).

## 3. Where the cycles go: the fit side's Hermite sum

| part of the kernel's cycles | predicted | H2O | CH4 | TeF6 | H2O with A2 | TeF6 with A1 |
|---|---|---|---|---|---|---|
| R | 0.32-0.44 | 0.14 | 0.14 | 0.11 | 0.21 | 0.16 |
| **V** | 0.23-0.24 | **0.61** | **0.61** | **0.57** | 0.45 | 0.41 |
| P | 0.23-0.34 | 0.16 | 0.15 | 0.22 | 0.28 | 0.33 |

(Today's order; the l order leaves the shares nearly unchanged.)

The model had counted only V's non-zero terms.  `Repulsion3CContractR` visits every (n,l,m) up to the fit component's, and by parity a one-centre Hermite coefficient E_t^n vanishes unless n−t is even.
Products visited / needed: s 1/1, p 6/3, d 21/9, f 56/19, g 126/39.  Counted that way, the cycles per operation come out the same on all three molecules and in both orders:
**R 7.4-8.5, V 19.9-20.9, P 13.6-15.3**.  So the corrected model describes the kernel.  The first one put too much weight on the accumulation, which the l order does not reduce, and so
predicted too small a gain where many functions share an l (TeF6).

About 20 cycles per multiply-add is a lot: each term is two function calls that work out an index and check it.

## 4. What the remaining changes would give (ESTIMATES; 4 was then built, 2 and 3 dropped)

Section 3's cycles per operation applied to each variant's operation count, relative to change 1:

| change | H2O | CH4 | TeF6 |
|---|---|---|---|
| 2: contract over the fit's primitives before the pair sum | 0.96 | 0.96 | 1.02 |
| 3: one R table per atom's exponent list, for all l | 0.92 | 0.92 | 0.94 |
| **4 (new): skip the parity-zero terms of V** | **0.54** | **0.54** | **0.57** |
| 2 + 3 + 4 | 0.43 | 0.42 | 0.52 |

- **Change 4 is the one worth building** (section 5).  It is exact.  It skips by INDEX PARITY, never by testing a value: the kernel's comment warns that a value zero by symmetry can have a derivative that is
  not, but these coefficients are zero for every exponent and every position.  With the terms of each component listed once (offset and coefficient), the index work per term goes too; that part
  is not in the estimate.
- **Changes 2 and 3 are DROPPED on these estimates** (controller, 2026-12-30).  2 shortens only P, which is 15-22%, and adds to V.  (The plan's rule "V+P over 40%: propose change 2" fires, but it assumed the model's
  split.)  3 can save at most part of R, 11-14% today.  Once change 4 is in, R is about a quarter of what is left, so 3 can be asked again then.
- The same sum serves the hand-made sets (V is 41-53% of their kernel too), but their integrals are a small part of a run.
- The geometry gradient works one contraction at a time and shares none of this.  Nobody has measured it.
- **Whole exponent sets on the two ORBITAL slots** (asked by lane H for the engine design; an estimate by the same arithmetic, against the kernel with change 4): 0.60 (H2O), 0.59 (CH4),
  0.58 (TeF6), and 0.55, 0.52, 0.55 with the fit slot too.  R and V would run once per primitive triple at the highest pair l.  It needs s, p and d on one exponent list, as MOLOPT has.
  It leaves out the accumulation and memory traffic.  Script: `sets.py`.  Tracker: `doc/OpenWork.md` §4.

## 5. Change 4 as built: the fit side's sum steps by 2

`GaussianRF::Repulsion3CContractR` starts each of its three loops at the fit component's parity and steps by 2.  Nothing else changed: no signature, no table.

**Instructions inside ⟨ab|c⟩, relative to change 1** (one thread; energies agree to all printed digits and iteration counts are the same in every case):

| set | predicted | instructions | cycles at equal load: median (range) | whole run, instructions |
|---|---|---|---|---|
| H2O, generated, tight | 0.54 | 0.577 | 0.54 (0.40-0.72), 5 pairs | 0.79 |
| CH4, generated, tight | 0.54 | 0.566 | 0.55 (0.42-0.59), 5 pairs | 0.76 |
| TeF6, generated, tight | 0.57 | 0.600 | 0.52 (0.45-0.58), 3 pairs | 0.79 |
| H2O, ε 1e-4 set | - | 0.656 | - | 0.86 |
| TeF6, ε 1e-4 set | - | 0.681 | - | 0.87 |
| H2O, A2 | - | 0.739 | - | 0.99 |
| TeF6, A1 | - | 0.798 | - | 0.99 |

- The cycles come from interleaved pairs, main's `rundeck` (053b88a05) against the same main with the skip, on a loaded box (load about 20).  Single pairs scatter widely, but the skip won all 13.
  A first comparison against runs made on a quieter box gave 0.87-0.95 in cycles: that compared two loads, not two kernels.
- The prediction was in cycles; the instructions came out 5-7% above it.
- Changes 1 and 4 together leave 0.30 (H2O), 0.35 (CH4) and 0.20 (TeF6) of the original instructions in ⟨ab|c⟩, and 0.53, 0.56 and 0.38 of the whole run's.
- The gain is smaller for the looser and the hand-made sets: they hold fewer functions of high l, where the skipped share is largest.

**Why the skipped terms are exactly zero.**  A fit function sits on one centre, so every primitive of it is a Hermite expansion about its own centre.  There E_t^n is built only from terms whose
t has the parity of n; the others are never anything but 0.0, whatever the exponent.  A contraction is a sum of such primitives, so it changes nothing.  Gate, over n ≤ 6 and a range of exponents:
9975 coefficients of unlike parity, all exactly 0.0; 3885 of like parity, all > 0.

**A two-centre expansion cannot reach the path.**  The fit side's table is a `Hermite1`, built from an exponent and an l: it takes no position, so it cannot describe two centres.  Its callers are
the three-centre group block (Cartesian and spherical), the elementwise `PrimGaussian::Repulsion3C` and its Enzyme twin.  A two-centre table does break the rule (own test).

**Gates** (`M_ThreeCParity`, fit l 0-6, against full sums written out in the test): the kernel, worst 4.2e-16 of the block's largest entry; the derivative, which shares the loop, worst 3.8e-14
of the terms' size.  The derivative number is identical without the skip, so it is the sums' roundoff.  Planted error, m started at 0 whatever its parity: both fail (1.0 and 0.12), and so do
eight older tests, the libcint comparisons through l = 6 among them.

**Is any shared formula checked only against our own kernels?**  No.  Two of our kernels that call one function cannot see an error in it, so each shared formula of `GaussianRF.C` got a planted
error in turn (a factor 1.001; for the parity step the planted m) and the whole UTGaussian_BS program (261 tests, all passing without a plant) was run on each:

| planted in | tests that fail | an independent one among them |
|---|---|---|
| parity step | 10 | libcint ⟨ab\|c⟩ through l = 6 |
| `PairOverlap` | 27 | libcint 1-electron |
| `PairGrad2` | 10 | libcint 1-electron |
| `PairNuclear` | 5 | libcint 1-electron |
| `PairRepulsion2CFactor` | 6 | libcint (k\|l) through l = 6 |
| `MakeThreeCentreProduct` | 5 | libcint 3-centre overlap |
| `Repulsion3CFactor` | 12 | libcint ⟨ab\|c⟩ through l = 6 |
| `QuartetLambda` | 10 | libcint 4-centre |

This shows each formula is covered, not that every index or branch in it is.

**Other loops.**  The metric (k|l) already steps by 2 in its block route (`Repulsion2CBlock`), so nothing is left there; the elementwise `PairRepulsion2C` and its Enzyme twin still visit every term.
The four-centre kernel uses a different loop over two-centre tables, where the rule does not hold; it already skips zero values.

## 6. Stage C as first conceived: closed, nothing is repeated

One pass over all orbital blocks can only remove work that is done again for each block.  One thread, complete runs:

| run | the shared-pass candidate | share of the run | done once per |
|---|---|---|---|
| Si k222, Becke mesh, cold | orbital tables on the mesh | 7.7 s of 160 s, 4.8% | mesh (the pilot builds 11) |
| NiO AFM-II k222, Becke mesh, from a saved state | the same | 13.5 s of 264 s, **5.1%** | run |
| SF6, imposed symmetry, A2 fit | transform of the raw ⟨ab\|c⟩ to the irrep blocks | 0.4% of cycles (the raw integrals: 5.4%) | block, by nature |

- NiO is just over the plan's 5% line, so the share alone does not close it.  What does: `DeltaFit_IBS::FillAcrossK` / `FillDomain` already evaluates the parent functions ONCE per point chunk and
  takes every k-block's rows from that (D-IRREPFOLD-FORWARD, 2026-12-05).  NiO's 13.5 s is one call for all 8 blocks.
- A molecule builds one raw tensor and its symmetry blocks transform it; the plane-wave fit keeps closures, no tables.
- Si's tables would be about 45% of what is left if the 11 Becke mesh builds (143 s, a known cost: `doc/Benchmark.md`) were free.  They would still be one build per mesh.
