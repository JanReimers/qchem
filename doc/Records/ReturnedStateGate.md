# The returned state can miss its own [F,D] gate: measurement and options

Lane A, 2026-12-27.  DESIGN AND MEASUREMENT ONLY, nothing is built: it changes when every run stops, so it needs the user's decision.
Data, scripts and the throwaway instrument: `~/Code/qchem6-runs/MinimumCheck/lane-a-stopfd` (`instrument2.patch`, `an*.py`).

## 1. The defect

A row's [F,D] is read from the Fock matrix the step STARTS with.  The step then moves the orbitals, and that new state is returned.  Its own [F,D] is never read.
Below, "printed" is the row's value and "actual" is the value at the returned state, by one Fock build at its density (`FDRefreshedAt`, which already exists).
Both are per occupied orbital, the gate's measure.  Check of the instrument: for an unmixed step, "actual" equals what the next row prints, to every digit shown.

## 2. Measured

HF in the radial atoms (B, O, Ne, Ar, Fe); HF and PBE0 in H2O, N2, O2, CH4, LiF (DZVP); HF in Sc, Ti, V, Fe, Co, Ni (DZVP); LDA in displaced Si at Gamma and k211, and Al
k222 at kT 0.01.  DIIS, GDM, Ladder and, where the kind allows it, Null.  Gates 1e-4, 1e-5, 2e-6 (default), 1e-7.  NaF was too slow and is left out.

| last step | stops | miss | actual / printed, median | largest |
|---|---|---|---|---|
| DIIS extrapolated | 106 | 0 | 0.30 | 1.64 |
| DIIS extrapolated, mixed | 4 | 0 | 0.27 | 0.46 |
| GDM step | 155 | 3 | 0.24 | 3.89 |
| plain, unmixed | 12 | 0 | 0.57 | 1.52 |
| plain, mixed | 40 | 14 | 0.57 | 5.20 |
| all | 317 | 17 | | |

- In 291 of 317 stops the returned state is BETTER than the row said.
- Misses by kind: radial atoms 12 of 60, d atoms 3 of 89, solids 2 of 48, molecules 0 of 120.
- At the default gate: Ni Ladder (3.9 times the gate) and B, O, Fe with GDM stated (3.2 to 3.8 times), whose runs end on linear mixing.
- In the test suite's own recipes (109 short tests, 137 stops; the run was cut at 7 minutes): 1 miss, a restart in `DZVP_H2O.DeltaFit_LDA_TheHybridMatchesPySCF`, 1.3 times the gate.

**Two causes.**
1. *Linear mixing: systematic.*  With step a and response J along the slowest mode, the input error shrinks by r = 1 - a(1-J) per iteration.  The printed value measures the
   CHANGE between two outputs, J a (1-J) e; the actual one measures the whole remaining residual, J (1-J) r e.  So actual / printed = r / a.  Fixed step 0.25 with the
   observed r = 0.89 gives 3.6; measured 3.1 to 3.5.  A slow linear tail therefore stops early at any gate.
2. *A GDM step that overshoots the gradient* while lowering E (Ni, Co, Sc): occasional.

**Effect on the answer.**  Energy is second order.  Largest at the default gate: B 7e-10, Fe 2e-9, O 5e-10 Ha.  Ni is the exception, 5.6 μHa: it stopped on a weak
saddle that the wider actual margin then covers.  Forces: no molecule missed and the two Si misses are at 1e-7 (2e-10 Ha/bohr), so a miss's force error at the default gate is
NOT measured.

## 3. The options

| | a. return the measured state | b. measure once, go on if it misses | c. measure once, report |
|---|---|---|---|
| Fock builds, gate met | 0 | 1 | 1 |
| covers | GDM and unmixed steps only: 3 of 17 misses | every step | every step |
| the returned state meets the gate | yes, where it applies | yes | no |
| what is lost | the last step, which improved [F,D] in 291 of 317 stops | iterations, on a miss | nothing |
| Ni Ladder, 2e-6 | the state before the step | reaches the minimum | 5.6 μHa high, and says so |

(a) fails on mixed steps because their printed value pairs F of the mixed density with orbitals of another density: no single state has it.  In energy (a) loses little
(last GDM step: median 1e-11, largest 4e-7 Ha at the loosest gate).

**(b), before and after.**  In the 298 case pairs run both ways, no run that met its gate changed (same iterations, same E).
**Cap hits:** the scan's cap was 120, the default is 100.  Radial B with GDM at 1e-7 goes 91 -> 102, so at the default cap (b) turns it from "converged" into a cap hit.
It is the only such case; O at 1e-7 goes 83 -> 95.

| missed case | iterations | SCF + setup (s) |
|---|---|---|
| Ni Ladder 2e-6 | 21 -> 43, to the minimum | 0.59 -> 0.74 |
| Co GDM 1e-5 | 37 -> 40 | 0.65 -> 0.65 |
| Sc GDM 1e-5 | 30 -> 32 | 0.60 -> 0.81 |
| Si Gamma, Si k211, DIIS 1e-7 | 13 -> 15, 11 -> 13 | 7.9 -> 9.5, 8.2 -> 11.2 (whole run) |
| B, O, Fe GDM 2e-6 (linear mixing) | 64 -> 75, 57 -> 68, 81 -> 93 | 0.09 -> 0.10, 0.21 -> 0.15, 0.65 -> 0.69 |

Cost when the gate is met, one Fock build as a share of the SCF: molecules with DFT 3.5 % median, 8 % largest; solids 5 %, 14 % largest; HF with stored integrals under 1 %.
The box was shared, so times are rough (O's run got "faster").

## 4. Recommendation: (b), with (c)'s line

Stop only when the returned state itself meets the gate, and print it: "[F,D] at stop: X per occupied orbital, measured at the returned state (the last row read Y)".
(c) costs the same whenever the gate is met and leaves a known miss in the answer.  The decision reads the iterate only.

Points for the build:
- One place: where `Iterate` sets `itsConverged`.  An exact resume's first row and an unmeasured row already read the returned state; they must not pay twice.
- The roundoff floor (`FDFloorAt`) must judge the ACTUAL value too, or a run whose printed value is under the gate and actual value is held up by roundoff goes to its cap.
- Not always one extra build.  After an unmixed step that misses, the next iteration needs that Fock anyway.  After a mixed step it does not, and a slow linear tail then pays
  two builds per row (about 11 rows in the B, O, Fe cases).
- Saving left open: the minimum check builds the same Fock.  Handing it over crosses from the iterator to the policy layer, so it is a second step.
- That Fock could also give the returned state its own orbital energies, which is the forces and response row in `doc/OpenWork.md`.
- Risk: slow linear tails near the cap (B above), iteration budgets and anchors of tests that miss today.  Only a landing sweep can count them.
