# What a 5-minute test tier catches (CleanCode D-FAST-TIER, lane H 2026-12-27)

The user, 2026-12-27: *"Unit tests should be <5 minutes (for say -j4).  And perhaps the longer integration tests should only run once per 24h.
The trick is get enough trust in the unit tests to do this."*  This record holds the measurement.  It changes no tier, label or landing rule:
the user decides the cadence from the numbers.

FAST TIER, the working definition: every test at <= 5 s in the recent logs, the source audits, and the canaries of §3.

## 1. Predictions, written before any canary was built or any mutation planted

Known when these were written: the CleanCode row's numbers, land172's short log (2859 tests, 9082 s; 2506 at <= 5 s summing to 1004 s, so
~4.2 min at -j4) and the time ledger of `GPW_MnO.k222_Uni_Shub_Pol_Smear_Saved_FixedDHoldsItsAnchor` in it.

**Cost.**  That test takes 63 s, of which 30 s is 16 density collocations and 16 s is 36 gathers: it drives the SCF loop for one step.  One
evaluation needs one density (2 spin channels) and one Fock build.  Expected: MnO k222 on the raster 8-10 s, so OVER the 5 s target; MnO Gamma
on the raster 3-5 s; any Becke route on a Mn or Ni cell 20-60 s (the partition and the Phi tables), over the target; NaF Gamma <= 5 s.

**Canaries** (what each should see at fixed D; tolerance 1e-8 Ha unless roundoff forbids):

| route | should move under | should NOT move under |
|---|---|---|
| raster, LDA | pair routing, collocation floor, V_long floor, KB, kinetic, FFT, raster choice | Becke partition, mixers, the pilot |
| Becke, LDA | the above and beckeEps, partition, radial / angular rule | mixers, the pilot |
| GGA | the gradient route, and all of the above on its mesh | the same |
| +U | the projector, the occupation block, E_U and V_U | the same |
| k-points | the k weights, folds, phases | a Gamma-only fault |
| restart | what the file stores and how it is matched to blocks | anything the file does not hold |

**Replay of the 15 unseen movers.**  Expected: 8-10 of 15 are changes to the operators at fixed D (routing, screens, meshes, partition), seen by a
canary; the other 5-7 are pilots, stopping rules, restarts or accelerators, which no fixed-D read can see.

**Mutations, fast tier with canaries:**

| class | expected caught | why |
|---|---|---|
| integrals | all | unit oracles compare to closed forms or a second engine at ~1e-10 |
| Fock assembly | all but perhaps one | FD-of-energy gates catch H != dE/dD; a consistent factor in both E and H needs an anchor |
| screens | about half without canaries, nearly all with | a loosened tolerance is still "a valid run"; only a pinned hard state sees 1e-8..1e-6 Ha |
| mixers / accelerators | about half | a slower path converges to the same answer; only a unit test of the formula or an iteration budget sees it |
| k-weights | nearly all | the weight sum and charge are asserted; a compensated change needs the k canary |

If the canaries turn out to add nothing over the existing <= 5 s tests in the screens class, the proposal fails and I will say so.

## 2. Inventory: what already evaluated a vendored D (step 1)

Times are land172's short / long logs, serial.

| test | route | s |
|---|---|---|
| `GPW_MnO2...FixedDHoldsItsAnchorAtTheBeckeLimit` | Becke, +U projectors | 120 |
| `GPW_MnO2...PilotSeesTheBallRasterMissAtFixedD` | Becke against raised rasters | 87 |
| `GPW_MnO.Γ_Shub...FixedDHoldsItsAnchor` | Becke | 77 |
| `GPW_MnO.k222_Uni...FixedDHoldsItsAnchor` | raster, k-points | 63 |
| `GPW_MnO2.Γ_Becke_U...FixedDHoldsItsAnchor` | Becke, +U projectors | 50 |
| `GPW_NiO.k222...FixedDHoldsItsAnchor_Long` | Becke, k-points | ~900 |

They are slow because they go through the SCF: `fixedD::Measure` runs one bounded step of `Converge`, so MnO k222 collocates 16 densities
where one evaluation needs one.  The site partition (site moments, 5.5-19 s) is in every `GetTotalEnergy` too, and no pin reads it.
So none could be reused at <= 5 s as it stood.

## 3. The canaries (step 2): `src/Calculation/tests/FixedDCanary.C`

One point, one `BuildHamiltonian`, one `RefreshForDensity`, no iterator.  Pinned per term: its energy (1e-9 Ha) and three probes
x^T H_t x of its matrix (1e-8); and max|[F,D]|.  The probes replace max|H_ij| against a stored reference: they bound ||dH||_F
statistically with three numbers a term instead of a matrix file.  They are not a proof for one draw: a dH that is orthogonal to
all three x x^T is missed.  Pins are the values on main 4e0754346: they detect a move, they do not certify a number.  One case has an
absolute check: NaF_k333_raster is an exact resume at kT 0, and its terms sum to the producer's SCF energy within 1e-9.

| canary | what only it covers | wall s, 1 thread (range of 2 runs) | RAM MB |
|---|---|---|---|
| NaF_k333_default | the eps-1e-5 setup a user gets | 1.0-1.2 | 72 |
| NaF_k333_raster | complex (non-TRIM) blocks; the restart claim | 1.2-1.3 | 71 |
| NaF_k333_becke_eps | the eps-sized Becke mesh | 1.7-2.0 | 144 |
| NaF_k333_becke_eps_geometry | the same point as a geometry run sizes it (added in step 3) | 1.7-2.1 (2 threads) | not measured |
| MnO_raster | magnetic group, LSDA on the raster | 5.7-5.9 | 165 |
| MnO_raster_U | +U (4 eV on Mn d), spherical | 7.1-8.6 | 169 |
| MnO_becke | Becke, d metal | 7.6-8.9 | 332 |
| MnO_becke_PBE | GGA | 11.4-13.7 | 585 |
| MnO_k222_raster_U | k fold under the magnetic group, +U on it (step 4 replaced MnO_k222_raster by it: the same pins bit for bit plus E_U) | 15.3-16.7 without U; +4.5 with it, side by side on a loaded box | 176 without U |
| MnO2_becke_dD | near-singular basis (lambda_min 6.8e-7), +U projectors at U 0 | 21.4-25.6 | 852 |
| NiO_k222_becke | free k222, Becke | 28.7-34.5 | 958 |

**The 5 s target is met by 3 of 10.**  The rest are one density collocation plus one gather per spin and block on a d metal (MnO k222: 12.7 of
15.3 s), and on Becke the mesh plus the Phi tables (NiO: 9.4 s + 18.7 s).  Nothing repeated is left in them; the claim was not cut.
**The tier target is met**: 101-118 CPU-s together, on ~1004 s of tests at <= 5 s, so ~4.7 min at -j4 computed; **measured 245 s (4.1 min) at -j4** in step 4's baseline (243-420 s later, with other lanes on the box).

- Every pin reproduces to the last bit at 1, 2 and 4 threads in Release and at 4 in RelChecked, so the tolerances have room; another CPU was not tried.
- One new vendored state, `NaF_k333_Uni_SR2.h5` (133 kB, 12 s to remake).  The others are the existing files; a D need not be
  converged for the H it is put into, so the PBE and Becke rows reuse the LDA raster state.
- **TiO2 has no canary**: the smallest saved state is 1.8 MB, and it adds no route that MnO2 (same rutile structure) and MnO_becke_PBE do not have.
- A GGA canary cannot state Kerker mixing: the setup refuses it (policy GGARoute).

## 4. The replay (step 3)

Counted again from the landing summaries and the short logs: 24 landings have a move over 1e-8 Ha, 11 were seen by a test at <= 5 s, 13 were not
(the row said 23 / 8 / 15; the difference is renamed tests, which first counted as unseen).

| unseen landings | what changed | would a canary have moved? |
|---|---|---|
| 132, 139, 140, 157 | the test's own number of runs, no energy | nothing to see |
| 94 | the tests themselves, rewritten on purpose | nothing to see |
| 81, 89 | the image-tail screen of an ENERGY run | yes: `NaF_k333_becke_eps`, confirmed below |
| 84, 97 | the same screen of a GEOMETRY run | only the geometry canary, added for this; confirmed below |
| 66 | the Becke partition per stabilizer orbit, and a pilot's ball climb | the partition yes (by argument, not confirmed); the ball climb no |
| 91, 112 | DIIS depth; the pilot's conditioning verdict | no |
| 153 | GDM's default direction | no |

So of the 13, five had nothing to see, five are operator changes a canary sees (66 in part), and three are the loop itself: 91, 112, 153.
Their moves were a known-red runaway's endpoint (-8.2e-5), grid raises (2.3e-5) and 1.9e-7: no fixed-D read can see any of them.

**Confirmation, with a substitution.**  The task was to build parent and landing.  The canary file needs today's API, so I did not port it to the
old trees: I set the landing's knob back on today's main through the deck, and ran the canary.  This shows that the canary responds to the change, not
that it would have passed on the parent and failed on the landing.

| landing | knob set back | canary | sum dE | largest probe move |
|---|---|---|---|---|
| 89 | eta_tail,E = 1/2 | NaF_k333_becke_eps | +4.3e-7 | 8.7e-5 (Vxc) |
| 81 | image-tail eps 1e-10 | NaF_k333_becke_eps | +3.8e-7 | 9.6e-5 (Vxc) |
| 84 | eta_tail,H = 1.5 | NaF_k333_becke_eps_geometry | -5.7e-9 | 3.6e-6 (Vxc) |
| 97 | eta_tail,H = 1.2 (its older formula at NaF's alpha_min, estimated) | NaF_k333_becke_eps_geometry | -6.8e-9 | 3.1e-6 (Vxc) |
| 119 (already seen) | the density-aware collocation screen on | MnO_k222_raster / MnO_raster / NaF_k333_raster | -3.5e-7 / +1.4e-7 / -3.7e-9 | 1.0e-4 / 3.1e-5 / 1.5e-7 |

All red.  The geometry canary stays bit-identical when only eta_tail,E changes, so it does not replace the energy canary.
The matrix probes move 100 to 1000 x their tolerance where the energy moves 4 to 400 x: the probe is the more sensitive pin.

## 5. The planted errors (step 4)

One at a time, in a scratch worktree, never committed; the fast tier only (2517 tests plus the canaries).  The list and the prediction column were
written before the first one was run.  "existing" = a test that was already at <= 5 s; "canary" = only a canary.

| # | class | the planted error | predicted | result |
|---|---|---|---|---|
| I1 | integrals | one digit of the Boys table, F_0(1.0) off by 1e-7 | existing | existing (16 tests) |
| I2 | integrals | every GTH projector radius x (1 + 1e-6) | canary | existing (21), and all 11 canaries |
| I3 | integrals | the GTH local coefficient C1 x (1 + 1e-6) | canary | existing (15), and all 11 canaries |
| F1 | Fock | hybrid / HF exchange x (1 + 1e-7) in E and H alike | missed | existing (27: PySCF and heavy-atom anchors) |
| F2 | Fock | v_xc x (1 + 1e-6), E untouched | existing | existing (14), and 10 canaries (not PBE: another code path) |
| F3 | Fock | E_U and V_U x (1 + 1e-6) alike | canary | existing (1, by hand), and 1 canary |
| F4 | Fock | the HF Coulomb energy x (1 + 1e-8), H untouched | missed | existing (31: the same anchors as F1, hydrogenic atoms) |
| S1 | screens | the derived collocation floor 30 x looser | canary | existing (1, pins the formula), and 3 canaries |
| S2 | screens | the image-tail screen 30 x looser | canary | existing (2: the bound itself), and 2 canaries |
| S3 | screens | the derived pair-routing eps 30 x looser | canary | existing (1, pins the formula), and the geometry canary |
| S4 | screens | the Becke partition's eps 30 x looser | canary | existing (1, 3.0e-7 against a gate of 1e-7), and 6 canaries |
| M1 | mixers | Kerker's G0^2 x 1.1 | existing | existing (4) |
| M2 | mixers | the Pulay window one entry short | missed | existing (3, bit-parity with a reference mixer) |
| M3 | accelerators | CG's Polak-Ribiere term dropped (Fletcher-Reeves) | missed | **MISSED** |
| M4 | accelerators | L-BFGS's initial Hessian scale halved | missed | existing (3; one is about the scale, two are incidental) |
| M5 | accelerators | the Ladder's hand-off threshold 100 x tighter | missed | existing (4, all incidental) |
| K1 | k-weights | non-symmorphic operations let into the k fold | existing | existing (2) |
| K2 | k-weights | +U's occupation summed over the irreducible k only (a real bug, fixed in 6db29fb86) | existing | **MISSED** |
| K3 | k-weights | the Bloch phase's sign | canary | existing (8), and the 4 k333 canaries |

### What it says

**17 of 19 caught, 2 missed.  Every one of the 17 was caught by a test that was already there; no planted error was caught by a canary alone.**
Nine were seen by canaries as well.

| class | planted | caught | missed |
|---|---|---|---|
| integrals | 3 | 3 | |
| Fock assembly | 4 | 4 | |
| screens | 4 | 4 | |
| mixers / accelerators | 5 | 4 | M3 |
| k-weights | 3 | 2 | K2 |

**By the test I set myself in §1, the canaries fail**: "if they add nothing over the existing tests in the screens class, the proposal fails".  On
planted errors they added nothing, in any class.  I still think they earn their place, and only for the reason §4 measured:

- A planted error leaves the unit test alone, so the test that pins the formula goes red.  A deliberate landing edits the formula AND that test in
  one commit.  The commits behind lands 84, 89 and 97 (27ce3eedc, eac7da5f4, bfade425b) all did, in `SolidSetup.C`, which holds the tests that caught S1 and S3.
- After such a commit the fast tier is green and only a canary moves.  That is 4 confirmed landings (81, 84, 89, 97) of 24, and one by argument (66).
- So a canary is a detector of INTENDED changes to the numbers, not a better bug detector.  A red canary asks "did you mean to move this?".

**My predictions: 5 of 19 right** (I1, F2, M1, M3, K1).  Eight said "only a canary" (I2, I3, F3, S1-S4, K3): the canaries did see all eight, but so did an
older test.  Five said "missed" (F1, F4, M2, M4, M5) and were caught.  K2 said "caught" and was missed.  I underrated the existing tests: the
all-electron anchors of Eu and U multiply a 1e-8 relative error by 1e4 Ha, and hold 1e-8 Ha.

### The two misses, and the gate for each

| miss | why nothing saw it | the gate, now written | shown red |
|---|---|---|---|
| **K2**: +U's occupation summed over the irreducible k only.  A WRONG ENERGY: it was a real bug, 65 mHa on Si k222 | the one test for it, `GPW_Si.k222_Uni_U_Imp_eqFree`, takes 64 s, so it is outside the fast tier; and the +U canary was Gamma-only | `FixedDCanary.MnO_k222_raster_U` | yes: E_U off by -9.3e-4 Ha, its probe by 6.7e-2, every other term unmoved.  `GPW_Si...eqFree` is red too, 65 mHa |
| **M3**: PR-CG's Polak-Ribiere term dropped.  It changes the PATH, not the fixed point; no wrong energy follows, by argument | the only test of the formula uses an exact line search on a quadratic, where <g1, P^-1 g0> = 0 and Polak-Ribiere IS Fletcher-Reeves | `GDMDirection.PolakRibiereCGsSecondDirectionIsTheFormulaByHandAfterAnInexactStep`, < 1 ms | yes: the direction is off by 0.084 against a gate of 1e-13 |

### Neutral errors, listed apart

None of the two misses is neutral, and no planted error changed nothing at all.  Four were caught although their effect is small against the
accuracy asked for (1e-5 Ha):

| # | largest energy move seen at fixed D | reading |
|---|---|---|
| S1 | 7e-9 Ha (NaF, eps 1e-5) | harmless in size on NaF; other cells not measured |
| S3 | 5e-10 Ha (NaF, geometry); no energy-run canary moved | harmless on NaF |
| S4 | 2.0e-6 Ha (MnO) | below 1e-5, but not negligible |
| S2, for contrast | **7.1e-5 Ha (NaF, eps 1e-5)** | NOT neutral: past the target |

So a percentage counts S3 and S2 alike.  M1, M2, M4 and M5 change the path and not the answer (by argument; no converged energy was compared).

### How good the catches are

- M5 was caught only by tests that needed GDM to be engaged for something else (a saddle check, a floor-step count).  The hand-off threshold itself has
  no test that brackets it.  M4 has one real witness, 44 steps against 38.  Change those tests and both errors become misses.
- S4's margin is a factor 3 on one existing test; a 10 x looser partition would be near its gate (not run).
- F1 and F4 rest on anchors at 1e-8 Ha on energies of 1e4 Ha.  Loosening those atoms would open both holes.

### For lane B: what worked, what wasted time

Worked:
- Writing the prediction before the run.  14 of 19 wrong is the most useful number here, and I would not have believed it afterwards.
- One mutation = one string replacement in an `Imp/` file, restored in a `finally`, in a scratch worktree with its own build tree: 1-2 objects to
  rebuild, ~5 min an error with the tier.  A mutation in a module interface would rebuild its importers.
- A baseline run first, and subtracting its red list.  It also found a defect of mine (canary pins named .json broke a deck test).
- STRUCTURAL errors: a dropped term, a skipped completion, an image left out.  Both misses are of this kind.
- Reading WHY each test went red.  That is what separated M4 and M5 from real coverage.
- Asking of each formula test "is there a case where the wrong formula gives the same number?".  M3 is exactly that.

Wasted time:
- Scale factors (1 + 1e-6) on integrals and energies: 6 planted, 6 caught, by 1 to 31 tests each.  One per library is enough.
- Loosening a derived constant whose formula a unit test pins: caught at once, and says nothing about a deliberate change.
- The whole tier for every error.  The library's own tests first, and the whole tier only if they stay green, would have saved most of the 100 min
  of test time.

## 6. The tier as built (user ruling 2026-12-27, "Yes to all three")

What was asked, in the controller's words: "run the fast set on ordinary landings.  Run the full short tests every night, and before any change to the SCF,
grids or defaults", with the stated risk that a mistake could sit on main until the next morning.

- **The tier**: `ctest -LE "slow|long"`.  `cmake/SlowTests.txt` names the 381 short-tier tests that are out of it (median over 5 s in the short logs of
  land140-175); everything else is in by default.  ctest `SlowTestsAudit` fails on a name that matches no test and on a twin that is not fast.
- **Twins**: 15 entries name one, read in the source: the same check on a smaller case, or the same saved state.  366 say "twin not checked".
- **Why a list and not a time cut**: over the short logs of land140-174, 184 of 2811 tests cross 5 s from one log to another (slowest / fastest: 3x, median).
- **Which landings need the full tier**: `scripts/needs-full-tier A..B`, a path list with a reason per line; exit 1 only when the fast tier will do, and
  every doubt or error says full.  A file where only comments changed is skipped; a changed slow test is named, to be run by name beside the tier.
- A `TEST_P` file is full only when a listed slow test belongs to one of its suites (2026-12-27, after the replay below; the replay counts it as full).
- **The nightly** runs the full short tier first, compares it with the previous night by anchordiff, and warns when the fast tier's times add up to over
  5 minutes at -j4.  `scripts/suggest-slow-tests` proposes list edits from 4 or more nights; a person makes them.

**The rule replayed** on 114 landings (land61-176, each against the previous landing's tip on `main`):

| | landings |
|---|---|
| of the 24 that moved an energy over 1e-8 Ha, called full | 24 |
| of 91, 112 and 153, called full | 3 of 3 |
| of all 114, called FAST | **3** (71, 79, 165) |

**So as ruled, the fast tier would have replaced the short tier on 3 landings of 114.**  90 of the 114 change code in `src/Calculation`, mostly the facades
(`SolidCalculation.C`), which hold both the SCF path and the reporting (splitting them would not help: §8).  Two things that would change it, neither done:

| what if | FAST | what it would let through |
|---|---|---|
| each merged branch judged alone (246 merges since 2026-12-10) | 69 of 246 (28%) | not replayed: no sweep was run per branch |
| the facade and state files of Calculation called fast | 15 of 114 | land94, whose tests were rewritten on purpose |
| the same, and test harnesses, `TEST_P` files and CMakeLists too | 23 of 114 | also 139 (nothing to see) and **153, which must be full** |

So loosening the paths buys little and soon loses 153.  Landing the fast-only branches together, apart from the ones that need the full tier, is the larger gain.

## 7. src/Optimize: the fast tier is as good as the full short tier, and both have holes (2026-12-27)

11 errors planted in the geometry optimizer (BFGS-RFO, L-BFGS, the trust radius, the stopping rule), run against its unit tests and every fast relaxation
(59 tests, WyckoffMap / GeometryOptimizer / Molecular- and SolidRelaxation).  **6 caught, 5 missed.**  The 5 were run again with the one slow short-tier
relaxation (`Deck.TheRelaxAction...`, 77 s): **missed again**.  So the full short tier adds nothing here, and the rule says FAST.
The `_Long` relaxations (nightly and periodic tiers) were not run on them.

| planted error | result |
|---|---|
| BFGS without its -Hs Hs^T/s^T H s term; the RFO step halved; L-BFGS without its gamma scale | caught (18, 6, 3 tests) |
| a value rise inside the noise counts as a rise; the step / value half of the stopping rule dropped; a NaN gradient component read as small | caught (8, 2, 1) |
| **the rms gradient threshold dropped from the stopping rule** | MISSED: the one that can stop a run short of the accuracy stated |
| a rejected step's curvature is thrown away (BFGS-RFO) | MISSED: more evaluations, the same minimum (by argument) |
| the trust radius never grows | MISSED: the same |
| a resumed run does not take up its saved trust radius | MISSED: the same |
| L-BFGS's gradient difference is not projected onto the step space | MISSED: the same, on a cost that projects |

## 8. Would splitting the Calculation facades let more branches land fast?  No (2026-12-27)

§6 blamed the facades for holding the SCF path and the reporting in one file.  Measured on the 244 merges since 2026-12-10, by the function each changed
line falls in (a regex on the top-level definitions, so approximate; comment lines skipped, header changes ignored):

| | merges |
|---|---|
| change a facade (`{,Solid,Molecule,Atom}Calculation.C`) | 110 |
| of them, the facade is the ONLY reason for full | 19 |
| of those, only functions that read a run are changed: what a split could free | **3** (5f2586899, 9da894191, e64fe889f) |

So a split would free at most 3 more branches beside §6's 69.  The other 91 are full for another file too, and the other 16 do change the stage,
pilot, build or restart code.  The reason to split `SolidCalculation.C` (5703 lines) is its size and its many jobs, not this tier: OOD row V-SOLID-READERS.
