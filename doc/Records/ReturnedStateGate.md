# The returned state can miss its own [F,D] gate: measurement and options

Lane A, 2026-12-27.  RULED (user 2026-12-27, "Yes to all three"): option (b), and BUILT the same day; section 5 is the record of the build.  Sections before it are the
measurement the ruling was made on.
Data, scripts and the throwaway instrument: `~/Code/qchem6-runs/MinimumCheck/lane-a-stopfd` (`instrument2.patch`, `an*.py`).

## The page for the decision

**The problem.**  An SCF stops when its orbital gradient [F,D] is under the gate (default 2e-6).  That number is read BEFORE the last step, and the state the last step
makes is returned unread.  Usually it is better than the number.  Sometimes it is worse than the gate, and the run still says "converged".

**How often.**  17 of 325 stops, by up to 3.9 times the gate: 14 end on slow linear mixing, 3 on a GDM step.  At the default gate the energy effect is 2e-9 Ha or less, except Ni with the
Ladder: 5.6 μHa too high, because it stopped on a weak saddle.

**The proposal (b).**  When a run is about to stop, read [F,D] once at the state it will return.  Under the gate: stop.  Over it: go on iterating.

**What it costs.**  "Extra build" is the one Fock matrix, timed on its own.  A solid pays it at every grid-check round (two in these NaF runs).

| default gate | iterations, today -> (b) | extra build |
|---|---|---|
| Sc, Ti, V, Fe, Co, Ni; DIIS | 130 -> 130 (six atoms together) | under 1 % of the SCF |
| the same; GDM | 177 -> 177 | under 1 % |
| the same; Ladder | 188 -> 210, all of it Ni (21 -> 43, now at the minimum) | under 1 % |
| NaF Gamma, Pulay mixing | 19 -> 19 | 2.8 s of a 96 s run |
| NaF Gamma, DIIS | 31 -> 31 | 8.5 s of 193 s, and 3.4 s of 108 s in the second run (busy box) |
| NaF Gamma, GDM | 16 -> 16 | 3.5 s of 121 s |
| NaF Gamma, Ladder | 30 -> 30 | 3.3 s of 122 s |
| B, O, Fe atoms, GDM stated, ending on linear mixing | 64 -> 75, 57 -> 68, 81 -> 93 | under 1 % for each build, one per added iteration |

At other gates: d atoms gain 5 iterations in 160 with GDM at 1e-5 and none elsewhere; Si gains 2 at 1e-7.  A run that meets its gate keeps its iterations and its energy exactly.

**If only that last reading misses, at NMaxIter:** the run ends NOT converged.  Tried on Si (gate 1e-7, cap 13): same energy as today, but today says "converged".  What follows is what any
unconverged run gets: a deck run returns an error, a solid skips its grid check, a test fails.  One measured case would meet this at the default cap of 100: atom B with GDM at 1e-7, 91 -> 102.

**What is printed.**  Today's text must change with the rule: with the rule alone, the Si run said "NOT converged ... [F,D] 4.84e-08 < 1.00e-07 (met), Δρ ... (met)".  Proposed:

- stop: `[F,D] at stop: 7.3e-07 per occupied orbital at the returned state (gate 2.0e-06); the last row read 8.6e-07 before its step`
- a miss, one line, then the run goes on: `[F,D] iteration 21: the row reads 1.99e-06, but the state it made has 7.75e-06, over the gate 2.0e-06: going on`
- at the cap: `NOT converged: [F,D] 1.54e-07 at the returned state, over the gate 1.00e-07 (the last row read 4.84e-08); Δρ 4.31e-07 < 1.00e-04 (met)`

The run report's `fdAtStop` becomes the value at the returned state.

**The alternatives.**  (a) Return the state that was read: free, but it cannot cover linear mixing (14 of the 17) and gives up a last step that usually helps.
(c) Read it and only report it: the same cost as (b), and the answer keeps the miss.

**Not measured.**  The force error of a miss at the default gate; larger solids; how many test anchors move (needs a landing sweep).

---

# The evidence

## 1. The defect

A row's [F,D] is read from the Fock matrix the step STARTS with.  The step then moves the orbitals, and that new state is returned.  Its own [F,D] is never read.
Below, "printed" is the row's value and "actual" is the value at the returned state, by one Fock build at its density (`FDRefreshedAt`, which already exists).
Both are per occupied orbital, the gate's measure.  Check of the instrument: for an unmixed step, "actual" equals what the next row prints, to every digit shown.

## 2. Measured

HF in the radial atoms (B, O, Ne, Ar, Fe); HF and PBE0 in H2O, N2, O2, CH4, LiF (DZVP); HF in Sc, Ti, V, Fe, Co, Ni (DZVP); LDA in displaced Si at Gamma and k211, and Al
k222 at kT 0.01.  DIIS, GDM, Ladder and, where the kind allows it, Null.  Gates 1e-4, 1e-5, 2e-6 (default), 1e-7.  Displaced NaF at
Gamma was run at the default gate only and is not in this table: 8 stops, 0 misses, 7 of 8 better than printed.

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
Both of the scan's modes contain the extra build, so these times show only the added iterations.  The box was shared, so they are rough (O's run got "faster").

## 4. Notes for the build of (b)

- One place: where `Iterate` sets `itsConverged`.  An exact resume's first row and an unmeasured row already read the returned state; they must not pay twice.
- The roundoff floor (`FDFloorAt`) must judge the ACTUAL value too, or a run whose printed value is under the gate and actual value is held up by roundoff goes to its cap.
- Not always one extra build.  After an unmixed step that misses, the next iteration needs that Fock anyway.  After a mixed step it does not, and a slow linear tail then pays
  two builds per row (about 11 rows in the B, O, Fe cases).
- Saving left open: the minimum check builds the same Fock.  Handing it over crosses from the iterator to the policy layer, so it is a second step.
- That Fock could also give the returned state its own orbital energies, which is the forces and response row in `doc/OpenWork.md`.
- Risk: slow linear tails near the cap (B above), iteration budgets and anchors of tests that miss today.  Only a landing sweep can count them.

## 5. Built (2026-12-27)

**Where.**  `tSCFIterator::Iterate`, at the one place it sets `itsConverged`: every kind and accelerator.  `ReturnedFD` holds the reading (value, worst block, gate, the
row's own value); `SCFIterator::FDAtReturnedState()` hands it out, and `CalculationImp::IterateGraph` writes it into the facade's last row, so the failure message, `result.gates`, a saved
state's residual and the solid response's noise all speak for the returned state.  No tier-1 hub changed.

**Cost.**  At most one Fock build per stop.  None when the row had already measured its output (an exact resume's first row, a row whose accelerator computed none) or when the line
search's last trial stands there.  A mixed run's final energy now reads this refresh instead of making its own; a miss after a GDM step leaves its Fock to the next step.

**The roundoff floor** judges the returned value too.

**Report keys.**  `fdAtStop`, `fdMaxAtStop` (at the returned state when it was read), `fdAtStopReadAt` (which of the two), `fdLastRow`, and one `fdReturnedMisses` row per miss.

**Gates.**  `ReturnedStateGate.Ni_HF_Ladder_AConvergedStateMeetsItsOwnGate` (red before: 7.75e-6 against 2e-6, by the response's own route) and
`..._AMissOnTheLastIterationIsNotConverged`.

**Movers**, all 687 short tests that end an SCF (1365 stops, 796 of them judged at the returned state) against land176; every test passes:

| test | iterations | row, returned, gate |
|---|---|---|
| `DZVP_H2O.DeltaFit_LDA_TheHybridMatchesPySCF` | 8 -> 10 | 1.95e-6, 2.64e-6, 2e-6 |
| `DZVP_O2.LDA_M3_LiesBelowTheSinglet_Panel` | 23 -> 25 | 1.49e-8, 3.58e-8, 2e-8 |
| `CalculationFacade.AWarmRestoredSharedFillOffGDMsManifoldGoesCold` | 14 -> 15 | 7.14e-7, 4.26e-6, 2e-6 |
| `SL_Kr.WarnsOfItsJKFloorUnderAnUnreachableMinFD` | 22 -> 40, its cap | 2.58e-10, 5.99e-10, 2.94e-10 |
| `SL_Xe.WarnsOfItsJKFloorUnderAnUnreachableMinFD` | 37 -> 40, its cap | 9.19e-10, 1.57e-9, 9.26e-10 |

The largest energy move is 1e-10 Ha.  `GPW_MnO2.Γ_U_Shub_Pol_Smear_Saved_FixedDHoldsItsAnchorAtTheBeckeLimit` (a one-step probe) also says "not converged" now: its row reads 2.59e-7, the
state it makes 1.05e-5.

**FINDING: a gate below the J/K roundoff.**  Kr and Xe on the Slater pool state minFD 1e-11.  The floor that gates is the transform's only (ruling 2026-12-20, (c)); the J/K contraction holds
[F,D] near 5e-10 and 1.5e-9, above it.  Those runs used to stop when one reading dipped under the floor by chance; two readings in a row must dip now.  Both are bounded tests whose claim
is the warning.  A user who states a minFD that low on such a pool gets the warning and a cap hit instead of a chance "converged".

**Not shared: the minimum check's Fock.**  It runs later, from the facade, and nothing tells it that the Hamiltonian still stands at the final density.  Sharing needs a query on the
Hamiltonian ("refreshed at this density?"), a tier-1 hub change, or a flag through every kind's stage code.

## 6. A warm restore on a soft system walks away from its own fixed point (2026-12-28, land178's one panel failure)

land178 did not land: `GPW_MnO2.Γ_U_Shub_Pol_Smear_Kerker_Pulay_Saved_eqExactResume_Panel_Long` ran to its cap of 20.  The gate exposed it; it did not cause it.

**The test's restore is WARM since 2026-12-18, not exact.**  Its r015 state was saved with `policy.dAwareScreen` on, now off.  Two rules exist for a restored start, and only an EXACT
resume gets both: (1) the saved D is the first working density (`SeedRole::ExactResume`); (2) Pulay starts at once (`ExactResumeMixing`).  A warm restore first takes an undamped step,
D_saved -> D0 (the iteration-0 fill), and row 1 then steps D0 -> D1; this deck then primes with five plain Kerker steps.

**Plain Kerker is unstable at this fixed point.**  A step at relax α multiplies the error by 1-α(1-J).  Measured growth of drho per priming step, r015, kT 1e-3:

| α | growth per step | 1-J from it |
|---|---|---|
| 0.45 | -11.1 | 27.0 |
| 0.2 | -4.4 | 27.0 |
| 0.1 | -1.7 | 26.9 |
| 0.05 | -0.34 | 26.9 |

So J is about -26, and priming is stable only below α = 2/27 = 0.074.  An undamped step multiplies the error by 26, which is why D1 is so much worse than D0 ([F,D] 9.64e-6 against 2.38e-7).

**Arms**, all on this branch's gate; rows to converge:

| restored state | as now, start 5 | start 1 | start 0 | saved D as the first working density, start 0 (prototype, not committed) |
|---|---|---|---|---|
| β-MnO₂ r015, α 0.45 | not in 20 | 5 | 4 | 1 |
| MnO k222 uniform | 3 | - | 3 | 3 |
| NiO k222 (minFD 2e-6, drho 3e-5) | 4 | - | - | 3 |

β-MnO₂ at start 5 with α 0.2 / 0.1 / 0.05: 16 / 9 / 3.  With no accelerator or mixer stated (DIIS + linear 0.3): 6.  A truly exact resume (`dAwareScreen` on, as saved): 1.
Every converged β-MnO₂ arm with the screen off ends at E -93.3833576476 (one at ...475).
MnO's drho falls by 7.5x on the first priming step and NiO's by 2.1x: neither is exposed.  `GPW_MnO.Γ_Becke_U_LMult_Shub_Pol_Smear_Saved_CP2K_Long` (1 row at U 0, 2 at U 4 eV),
`..._BandsKeepTheRunsOccupations_Long` (2) and `GPW_Mn2Box.Γ_Becke_Pol_Smear_Saved_WidenedKeepsEachOrder_Long` pass with the gate.

**Not a cure for a changed Hamiltonian.**  r015 restored at U(O p_z) = 1 eV does not converge in 20 rows at start 5, at start 0 or on the prototype (E at row 20: 94, 9 and 45 mHa above the basin): the
known U = 1 eV overshoot.

**Can row 1's input state be returned?**  On a warm restore, yes: row 1's Fock is built from D0 and its [F,D] is [F[D0],D0], one state against its own Fock, 2.38e-7 here.  D0 is the output of a real step
from D_saved, with drho 1.89e-7.  The prototype does exactly this: by making D_saved the working density, row 1 IS the step D_saved -> D0, judged at D0, with no extra rule and no kept orbitals.  On any
later row of a density-mixed run, no: the row pairs the Fock of the mixed density with the previous output's orbitals, and no single state has that reading.  There the check at the output stays the honest one.

**Not measured:** a raster pilot's rounds (also restored stages, with the stated start); the prototype on DIIS + linear, on GDM, or on atoms and molecules.  A restore WIDENED to other spins
(Mn2Box) starts far from its fixed point on purpose and must keep today's start.

Data: `~/Code/qchem6-runs/{MnO2,MnO,NiO}/lanea_restorestart` (decks, logs, `run*.sh`).

## 7. Built: a warm restore on density mixing starts at its saved state (user 2026-12-28, "Yes, build it")

Policy `RestoredStart` (`qchem.SCFRecipe` `ChooseRestoredStart`), filed where the restored graph is built, with its reason; `RestoredPulayStart` (`ChooseRestoredPulay`), where it iterates:

| restore | first working density | Pulay |
|---|---|---|
| exact, any accelerator | the saved D (as before) | from the first step, unless stated |
| warm, density mixing (Null beside Kerker / Pulay), same spins | **the saved D** (was: the first Fock's fill) | from the first step, unless stated |
| warm, widened to polarized or another multiplicity | the first Fock's fill (as before) | as resolved |
| warm on DIIS + linear, GDM or the Ladder; a raster pilot's round; atoms and molecules | as before | as before |

**A stated `pulayStart` wins, with a warning** (user ruling 2026-11-19).  This CHANGES the exact resume too, which overrode it until now.  `SeedRole::ExactResume` is now `AtSavedState`.

**Measured.**  β-MnO₂ r015 (the red panel test, its deck, cap, gate and anchor unchanged): 1 row, [F,D] 2.38e-7, E -93.38335764756; the stated start 5 is kept and never comes into play.  NiO k222 panel restore 7 -> 6 (`scf.recipe` MagneticInsulator, which already primed nothing).
Si Γ, density cutoff 20 -> 30: 6 rows, 7 with a stated start 2.

**Moved atoms take the new start too.**  Their carried D does not hold exactly N electrons, and Kerker's filter is zero at G = 0, so it was measured first (Si Γ, one atom moved; rows, old start -> new; every arm lands on the cold run's E):

| move | electrons carried | Pulay on D (start 5 -> 0) | Kerker+Pulay (start 0 both) |
|---|---|---|---|
| 0.036 bohr | 7.9997 | 11 -> 9 | 8 -> 9 |
| 0.18 bohr | 7.994 | 12 -> 10 | 10 -> 11 |

**One fixed-D anchor re-judged** (pin 10): `GPW_MnO2.Γ_Becke_U_Shub_Pol_Smear_Saved_FixedDHoldsItsAnchor` E1 -93.4359630737 -> -93.4415226722.  No operator moved: [F,D] is read at the same density in both and holds its pin.  A row's E is that of its
OUTPUT density, which is now one undamped step from the saved D, not two.  Routing alone 0.5 nHa from it, both routes 1.22 uHa (18.0 uHa before): `~/Code/qchem6-runs/anchors/lane-a-warmstart`.

**Not measured:** raster-pilot rounds; a warm restore on DIIS + linear or GDM; a changed Hamiltonian is still no cure (§6).
