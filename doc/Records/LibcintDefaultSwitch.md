# libcint as the default engine for molecules: what the switch needs

**STATUS: done, 2027-01-01.  A molecule that states no engine runs on libcint.**  The user, 2027-01-01: "Leave it for now", then, the same day: "default to libCint is fine for now ...
as long as our MnD is well unit tested (I think it already is) and we have few SCF runs also exercising MnD.  Another option is to make MnD the default once a week and do a full sweep."
Sections 1 to 7 are the note written before the switch; section 8 is what was built and found.

Lane H, 2027-01-01, read on main 8a248aadd. No code written, nothing run. "Expected" marks what I concluded by reading only.

## 1. The change itself

One line: `RunOptions::Molecule::engine` (RunOptions.C:383) gets the default `Engine::LibCint`.

Do NOT change the default inside `EngineChoice` (Point/Factory.C:83). Every `Factory(...)` call that names no engine uses it, including the solids' Gaussian Vxc fit
(SolidCalculation.C:1051) and many unit tests. Solids otherwise state our engine themselves, so they stay as they are. Atoms use neither.

Side effects of the one line:
- A deck with a mix but no "default" changes meaning: `{"fourCentre":"LibCint"}` today leaves the rest on ours, afterwards everything is libcint. No deck in the repo does this.
- Text to update: InputDeck.md:66, RunOptions.C:65 and 380, IntegralEngineDesign.md.

## 2. What stays on our engine, and why

| what | why | who needs it |
|---|---|---|
| point-charge Coulomb | not built on libcint | only `coulomb.solver` "Analytic", which is never chosen automatically (20-500 times slower than the default solver) |
| all solids | the lattice sums are built on our engine | every solid run |

Everything else a molecule uses is on libcint: five integral groups and their five gradient groups. libcint also gives gradients of spherical functions, which ours does not. A spherical
DFT force is refused with either engine, because of the exchange-correlation term, not the integrals.

## 3. What a run does when libcint lacks something

- **A missing group:** refused at setup, before any integral, by policy IntegralEngines. It names the group, what needs it, and the fix (`basis.engine` MnD, for all or for that group).
  Nothing switches engine by itself.
  Consequence: a deck that states solver Analytic and no engine runs today and would be refused after the switch.
  **Ruling needed:** keep the refusal (fits "a mix is only what the user states"), or build point charges on libcint first.
- **l too high:** a generated Coulomb fit has the same limit on both engines, l = 6. Orbitals: ours stops at 6, libcint at 15. So the switch loses nothing.
- **More than 64 primitives in one contraction:** libcint's limit; ours has none that I found. It throws a plain exception while the basis is used, not a refusal with a fix. The longest
  contraction my search of the shipped basis files found is 7, so only a user's own file can meet it. It is reachable by a user, so it should become a setup refusal with the switch.

## 4. Tests that pin the default

Expected to fail, five tests:

| test | why | fix |
|---|---|---|
| `DZVP_H2O.HF_Imp_ReportsItsBasisSchema` | expects `engine` "mnd" in the report | expect "libcint" |
| `DZVP_H2O.HF_ReportsItsCacheSchema` | expects our primitive table to have grown; libcint does not use it | state our engine |
| the analytic solver test (M_DFT.C:373) | the refusal of section 3 | state our engine |
| `MoleculeSession.RefusalsAreOutcomesAndAWrongCountThrows` | the same | the same |
| the analytic solver's missing-force test (ForceFacade.C:536) | the same | the same |

Test names: the default is left out of a name, so the `LibCint_` tests lose the token and our engine needs one, here and in `scripts/testgrid`.

Coverage turns round. By a rough text count about 250 tests involve a molecule and 14 name an engine, so nearly all whole molecule runs move to libcint. Our engine's two-, three- and
four-centre integrals would then be checked end to end only by the few tests that compare the engines, because solids use mainly its one-electron and pseudopotential integrals. Worth
adding: our-engine twins for HF, a generated fit, and a force.

The fixed-density canaries are all solids. They guard our engine before and after the switch, and no canary guards libcint.

## 5. Saved states, records and reports

- **Saved states** do not name the engine, by the ruling of 2026-12-03: the density is a matrix over the functions, not over the code. A state from our engine resumes exactly on libcint;
  two tests check it, Cartesian and spherical. The one vendored molecule state, TeF6_LDA_dzvp.h5, needs no refresh (its gates are 1e-7 Ha and wider).
- **Old spherical libcint states** (before 2026-12-03) are refused, as today.
- **Run records** always write the engine, stated or not. So re-running an old record stays on our engine, and re-running its original deck moves to libcint.
- **Reports** name it twice: `basis.engine` and the policy row IntegralEngines. That row's reason should say whether the engine was stated or the default; today it does not.
- I did not look at the GUI's own code. `pybind/` does not mention the engine.

## 6. Largest number change expected

**Measured, converged energy, libcint minus ours:**

| run | change (Ha) |
|---|---|
| H2O, generated fit | 1.4e-13 |
| H2O, generated fit, spherical | 1.9e-13 |
| CH4, generated fit | 2e-15 |
| TeF6, generated fit, pseudopotential | 1.3e-12 |

Same iteration counts in all four. Forces agree to 1e-11 of the largest force.

**Cause:** roundoff. The two codes reach the same integral by different formulas and sum in a different order. I found no cutoff in either molecular path that could do more.

**Expected, not measured:**
- All-electron heavy atoms move most, because the energy is a small difference of large terms. TeF6 all-electron is -7203 Ha: I expect 1e-10 to 1e-9 Ha. So some tests will show up as
  movers at the 1e-10 comparison, far inside their gates.
- A run may stop one iteration earlier or later. Then the energy moves by what the last iteration was worth, which is below the run's own accuracy target but can be well above roundoff.
- A case with two nearby solutions could land in the other one. That is a basin question, tested by nudging our own engine's run by 1e-12.
- The generated fit keeps functions by a threshold, so a last-digit difference could in principle give another set. Both engines gave the same sets for every element and setting tested
  (`BothEnginesMakeTheSameSet`, thresholds 1e-3 to 1e-6).

**The one way to move numbers by more: the Coulomb route policy.** It picks exact J or the mesh solver by predicted cost, and its constants do not know the engine. So the switch alone
changes no route. But its cost of building a four-centre integral is a placeholder (3, marked uncalibrated), and libcint changes the true value. If someone recalibrates it, some
molecules will change route, and their energies by up to about the accuracy target. Keep that a separate step with its own movers.

## 7. Suggested order, if the answer is yes

1. The one line, the texts, the five tests, the renames, the refusal above 64 primitives.
2. Twins that keep our engine covered, and a libcint run among the fixed-density checks.
3. Full short tier, long tier and panel, movers compared with main. The long tier holds the heavy all-electron molecules.
4. Time two cases never timed: an all-electron heavy molecule with exact J (TeF6), and a force run. So far only five small decks were timed; libcint was faster on all five.
5. Separately: recalibrate the route policy; point charges on libcint.

## 8. What was built

- `RunOptions::Molecule::engine` is optional. Unstated, a molecule gets `kMoleculeDefaultEngine` (MoleculeSetup.C), and the KindDefaults row says so. `EngineChoice`'s own default is
  unchanged, so solids and the library's tests stay on our engine.
- The policy row IntegralEngines says "basis.engine stated" or "no basis.engine stated, so the default". So does the refusal.
- Solver Analytic with no engine stated is refused at setup, and the message names the fix. Our engine for the point charges alone is enough.
- A basis with a contraction longer than an engine the run uses can take (64 primitives on libcint) is refused at setup, naming the basis, the limit and the fix.
- A test name leaves libcint out and carries `MnD` for our engine.

**Whole runs on our engine** (each short; the energy is that of the libcint run):

| what | test |
|---|---|
| HF | `DZVP_H2O.MnD_HF_eqLibCint` |
| HF, spherical | `DZVP_H2O.MnD_Sph_HF_eqLibCint` |
| HF in symmetry blocks | `DZVP_H2O.MnD_HF_Imp_eqLibCint`, and spherical `MnD_Sph_HF_Imp_eqLibCint` |
| a hybrid on a fitted Hartree term: two-, three- and four-centre integrals in one run | `DZVP_H2O.RIJ_LDA_TheHybridIsTheMnDRun` (both engines) |
| a pseudopotential with the generated fit, Cartesian and spherical | `MOLOPT_H2O.GeneratedRIJ_LDA_eqMnD`, `MOLOPT_H2O.Sph_GeneratedRIJ_LDA_eqMnD` (both engines) |
| the same in symmetry blocks, a molecule larger than water | `MOLOPT_CH4.GeneratedRIJ_LDA_Imp_eqMnD` (both engines) |
| the HF force | `HamiltonianForces.OnMnDTheHFForceIsTheFiniteDifferenceOfTheReconvergedEnergy` |
| each term's force under a pseudopotential | `HamiltonianForces.OnMnDUnderAPseudopotentialEachTermsForceAtFixedDIsItsEnergysFiniteDifference` |

**Our engine's unit tests that do not rest on libcint.** PySCF takes its integrals from libcint, so a comparison with PySCF does not count here. gbasis is a separate Python code.

| group | checked against | test | reaches |
|---|---|---|---|
| one-electron | gbasis | `M_PG_Oracle.overlap`, `kinetic`, `nuclear` | l = 3 |
| three-centre | gbasis | `M_PG_Oracle.overlap3c`, `repulsion3c` | l = 3 |
| two-centre Coulomb | the three-centre kernel above (new with the switch) | `M_PG_Oracle.repulsion2c_IsTheThreeCentreKernelWithAConstant` | l = 3 |
| four-centre | gbasis | `M_PG_Oracle.eri` | l = 2 |
| pseudopotential | quadrature on a fine mesh | `PP_ClosedForm.CartesianEqualsFineMesh`, `SphericalEqualsFineMesh` | l = 2 |
| point charges | the nuclear matrix | `PointCoulomb.PG_CartsChargesAtPointsAreTheNuclearMatrixAndTheForwardIsTheAdjointsTranspose` | the DZVP basis |
| one-electron gradients | finite differences | `GeometryDerivatives.PG_CartsPullbacksAreTheFiniteDifferenceOfItsOwnMatricesAndTranslationInvariant` | the DZVP basis |
| two- and three-centre gradients | finite differences | `GeometryDerivatives.PG_CartsCoulombFitPullbacksAreTheFiniteDifferenceOfItsOwnIntegralsAndTranslationInvariant` | the DZVP basis and its fit |
| four-centre gradients | finite differences | `GeometryDerivatives.PG_CartsERI4PullbacksAreTheFiniteDifferenceOfItsOwnContractionsAndTranslationInvariant` | the DZVP basis |
| pseudopotential gradients | finite differences | `PP_ClosedForm.CartesianPullbacksAreTheFiniteDifferenceOfItsOwnMatricesAndTranslationInvariant` | l = 2 |

The gradient kernels also have finite-difference tests of their own, pair by pair through l = 2 (`M_KetGradient.C`).

The gbasis numbers check the primitive kernels one element at a time. The fast block kernels are checked against those element by element (`M_ERI4Blocks`, `M_ThreeCBlocks`).

Above the l in the last column, only the comparison with libcint checks the values (`IntegralEngine.LibcintsIntegralsAreOursToTheHighestL`, `LibcintsDerivativesAreOursToHighL`). It is a check
against an independent code all the same, and it runs in every short tier.

**Timings** (2027-01-01, 4 threads, wall seconds; energies agree to every printed digit).  The box was not quiet (lane B was building and testing); the two engines
alternated, two or three runs each, so read the ratios, not the last digits:

| run | part | ours | libcint | iterations, both | energy, both (Ha) |
|---|---|---|---|---|---|
| TeF6, all-electron LDA/dzvp, exact J | whole run | 50-54 | 37 | 9 | -7203.36477993 |
| SF6, HF/dzvp | SCF | 17-19 | 12-13 | 20 | -993.9865166561 |
| SF6, HF/dzvp | force | 262-300 | 8-11 | | |
| CH4, HF/tzvp | SCF | 0.29-0.35 | 0.26-0.29 | 16 | -40.2088730171 |
| CH4, HF/tzvp | force | 2.3-2.5 | 0.2 | | |
| CH4, LDA/dzvp, generated fit | SCF | 1.3-1.5 | 1.2-1.3 | 6 | -40.1052918180 |
| CH4, LDA/dzvp, generated fit | force | 7.4-8.2 | 0.16 | | |

So libcint was faster in every case timed, and for a force by 11 to 50 times.

**Why our force is so much slower: two causes, about equal.** (1) Our gradient code uses one thread: on 1 and on 4 threads CH4 takes the same 2.4 s, while libcint's goes from 0.87 s to 0.2 s.
(2) On one thread ours still takes 6.8 times as long for SF6 (251 s against 37 s) and 2.8 times for CH4. From reading the code, not measured apart: our kernel differentiates each
quartet of primitives by automatic differentiation and sums its function components one by one, where libcint does whole blocks. Neither engine skips small integrals in a gradient.

**A weekly sweep on our engine: a proposal, not built.** Make the default a build setting: `-DQCHEM_MOLECULE_ENGINE=MnD` would set `kMoleculeDefaultEngine` when a separate build directory is
configured. Nothing can change it while a program runs, and every run report names the engine. Cost, from the logs of 2027-01-01 (when our engine was the default): about 20 minutes of test time
for the short molecule tests and 40 for the long ones, on one core, plus the build. A few tests that expect the name "libcint" would have to ask for the default's name instead.

**The movers that change only their iteration count: the Ni atom** (HF, dzvp, triplet; lane H 2027-01-01). The short tier's two Ni tests took more iterations after the switch, at the same
energy. Our own engine does that by itself: with the atom moved to nine positions, its runs took 17 to 43 iterations (`ReturnedStateGate`'s settings) and 19 to 44 (`MinimumCheck`'s), all ending
at -1506.4414434225 Ha. Roundoff changes which of several nearly equal d levels the early steps fill: the energies of the sixth step already spread over 0.04 Ha. libcint gave 25 and 29 at every
position. So the iteration count of a Ni run is no measure of either engine.

**The test suite** (2027-01-01, branch on 28acb826b): short 3343, long 66, panel and periodic 33, no failure. No solid moved.

| tier | compared with | moved by the switch |
|---|---|---|
| short | land206 | eight, all molecules: energies by at most 1.5e-7 Ha (two sites closer than the radial match, whose known scatter is 7e-7); iteration counts of two Ni, one F2 and two O2 tests |
| long | the nightly of 16bc1135, and lane S's logs for the three below | two TeF6 runs, by 1e-10 Ha |
| panel and periodic | 678dbd433 | none |

Three more long tests differ from that nightly: two water forces on the delta Hartree term (+12.8 uHa) and Si k222 (-2.3 uHa). The nightly is older than the Becke search's sum rule (land206), which
moved them: against lane S's logs of that rule, made on our engine, they have not moved.
