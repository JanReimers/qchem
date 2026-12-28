# Module review: qcAutoDiff, called qcAD until 2026-12-28 (lane B, begun 2026-12-27)

The checklist and the meaning of each step: `doc/ModuleReviewPlan.md`.  Three modules: `qchem.AD` (the refusal `NoGradient`), `qchem.AD.Jet`, `qchem.AD.XCKernel`.

## Step 8a: the baseline (at 7ab545c35, before any edit)

![qcAD main sequence, start](../diagrams/ModuleReview_qcAD_8a_main_sequence.svg)

| module | importer files | Ca | Ce | I | A | D | a change recompiles |
|---|---|---|---|---|---|---|---|
| AD | 4 | 4 | 0 | 0.00 | -- | -- | 521 |
| AD.Jet | 3 | 3 | 1 | 0.25 | 0.00 | 0.75 | 522 |
| AD.XCKernel | 3 | 3 | 1 | 0.25 | -- | -- | 4 |

Reading: `AD` and `AD.Jet` have few importers but reach a third of the tree, because `qchem.BasisSet.IrrepBasisSet` re-exports both.  `AD.XCKernel`'s three importers
are all tests.

## Findings

- **F1 (Place): `qchem.AD.XCKernel` is a demonstration that has outlived its use.**  The user's ruling of 2026-11-08 (`doc/GeometryOptimizationPlan.md`, the AD verdict):
  the kernel *"was the DEMONSTRATION only"* and *"retires once the leaves land"*.  They have landed, and nothing outside the tests imports the kernel.  It restates the
  Becke cutoff, the Becke weight, Slater exchange and VWN5 by hand.  What its tests claim, and the library's own test of the same claim:

  | demonstration test | the library's test |
  |---|---|
  | `ADSpike.ItsADForceIsThePerTermFiniteDifferenceAndSumsToZero` (2e-6) | `HamiltonianForces.TheBeckeXCForceAtFixedDIsItsEnergysFiniteDifference` (2e-6, and the sum) |
  | `ADSpike.ItsDGradientIsTheTermsH` | `HamiltonianForces.EachTermsHAgainstItsEnergysDGradient_DeltaAndMultipole` (the delta XC part, 1e-10 relative) |
  | `BeckeAD.*` | `BeckePartition.TheGradientIsTheFiniteDifferenceAndTheOracleWithThePointRidingWithItsOwner` |
  | `ADSpike.TheKernelIsTheDeltaXCTermAtFixedD`, `XCKernelAD.*` | about the kernel itself: nothing left to claim |

- **F2 (Rules): the typed wrapper can be a module after all.**  The same ruling gives qcAD the typed wrapper around Enzyme's entry point, which takes the function as a
  `void*`.  `AD.C` says it cannot be exported, so today 17 call sites in four libraries' files each write `reinterpret_cast<void*>`.  A scratch check (2026-12-27, clang
  23.1.4, the pinned plugin, -O3) exports two such templates from a module and instantiates them in another file that carries the plugin: a gradient agrees with its
  finite difference to 5e-11, and d(x³)/dx at 2 is 12.  Without the plugin the importer does not link, so a forgotten registration cannot give a wrong number.
- **F3 (Imp, Threads)**: the only bodies in `Imp/` and the only two OpenMP regions belong to the kernel of F1.
- **F4 (Docs)**: `qchem.AD` has a `\file` block with insider notes and no sample; its two dates and a ruling move to `//` comments.

## What was done, step by step

- **DAG**: qcAD links qcMath only.  Two libraries now link it directly: qcMesh (new, the Becke weights' gradient) and qcHamiltonian (it came by a chain before).  No cycle.
- **Place** (F1): `qchem.AD.XCKernel` and its tests (`ADSpike` ×3, `BeckeAD` ×2, `XCKernelAD` ×1) are gone; the table above says which library test makes each claim.
- **OOD, Work**: no open row names qcAD itself.  Three rows touch its clients and stay with them: the molecular force's heap use, directions per Enzyme pass, libcint as an oracle.
- **Clean**: none in `doc/CleanCode.md`.
- **Rules** (F2): `qchem.AD.Enzyme`, typed templates over Enzyme's entry points; all 17 call sites in qcMesh, qcHamiltonian and qcGaussian_BS use it, and so do lane A's
  two new ones in VWN (a raw call without the header no longer compiles).  `void*` stands in that one
  module, because the plugin's interface demands it, and every template checks the function's signature first.  127 derivative and force tests print the same 2812 lines
  before and after, timings aside; a GGA force costs 89.1 to 90.2e9 instructions against 89.5e9.
- **Exp**: the templates and `NoGradient` have clients.  `Jet`'s operators beyond `+=` are used by its sample and tests only; they stay, because the class is the algebra the user
  asked for by name (Rall's), and half an algebra is a trap.
- **Imp**: templates and one struct: no body to move.
- **Threads** (F3): no OpenMP region left.
- **Face, Docs** (F4): each module has its page and a compiled sample; the library page has the module graph and the Martin plot.
- **A name left alone**: `qchem.AD` holds only `NoGradient`, so `qchem.AD.NoGradient` would say more.  Three basis-set hubs re-export it, so a rename changes their snapshot and needs a ruling.

## Step 7: the independent read (2026-12-27)

An agent read the library and its five clients, without this review's conclusions.  Each finding was checked in the code.

| # | finding | verdict and answer |
|---|---|---|
| 1 | VWN's kernel at a negative channel is not the slope of its potential | CONFIRMED and measured (3.4e5 against -0.04 at density 1); fixed by lane A the same day (2f6ed09d0, `doc/Records/OpenWork_History5.md`) |
| 2 | a partition does not check its site count | CONFIRMED, unreachable today: the plan's note for qcMesh |
| 3 | the signature check accepted convertible types, and Enzyme converts nothing | CONFIRMED, fixed: exactly `double`, and the context is converted to the pointer the function takes |
| 4 | "no way to a silent wrong number" is false: active data read through the constant context | CONFIRMED, the comment corrected; the page already told users, and asks for a finite-difference test |
| 5 | Slater's energy is written twice | CONFIRMED: the plan's note for qcHamiltonian |
| 6 | `CentreJets`, the only library client of `Jet`, is itself used by tests only | CONFIRMED: the plan's note for qcBasisSet |
| 7, 8, 10 | `BeckePartition.C`: unused wrappers, bodies in the interface, a wide face | CONFIRMED: the plan's note for qcMesh |
| 9 | `Jet::AddWeightedTo` threw after a partial write | CONFIRMED, fixed |

Clean by its read: a jet combined with itself (now tested), the constant contexts of every client, the three-direction lengths.

## Mut: planted errors (2026-12-27)

`scripts/plant-errors` plants one at a time in a scratch worktree and runs UTAD.  32 errors, 0 equivalent: 23 caught by the tests as they stood, 9 missed.  After new tests all
32 are caught (one by a crash).

| module | error | caught by |
|---|---|---|
| Jet | the bound of `AddWeightedTo` (`>` for `>=`); store for add | `ThePullbackAccumulatesAWeightedDifferential`, sharpened |
| Jet | `x/s`, `x-s`, `-x`, `s-x`, one error each | `ArithmeticWithAPlainNumber`, new |
| Enzyme | each of the three lengths of `ForwardInto3` taken from another array | `ForwardInto3GivesThreeDirectionsInOnePass`, sharpened: three different lengths |
| both | 23 others: signs, factors, indices, merge order, seeds, argument order | the tests as they stood |

The independent read then found what no planted error had asked about: the loose signature check and the partial write.  The two steps see different things.

## The short tier (2026-12-27, on 2f8338cfb, against land173)

2960 tests, 5 usual skips, one failure: a new timing test of qcCommon that took a sleeping process to use no processor time (idle pool threads spin; corrected).  Of 2806 compared,
no iteration count moved but the one the new FFT moves (ModuleReview_qcMath.md), and three energies did, all of uranium: `SL_U.LDA_Pol_LandsAboveNIST` by -3e-10 Ha,
`SL_U.RIJ_LDA_Pol_LandsAboveNIST` and `SL_U.RIJ_LDA_Pol_eqMultipoleJ` by -1e-9, on 25658 Ha (4e-14 of it).  Cause: the VWN potential.  One function used to return the
derivative of the spin asked for; now each spin has its own, the compiler drops the other's arithmetic, and the last digits round differently.  Checked on the first two: with
the old function back they give land173's digits exactly.

## Step 8b: the end

![qcAD main sequence, end](../diagrams/ModuleReview_qcAD_8b_main_sequence.svg)

| module | importer files | Ca | Ce | I | A | D |
|---|---|---|---|---|---|---|
| AD | 5 | 3 | 0 | 0.00 | -- | -- |
| AD.Jet | 3 | 3 | 1 | 0.25 | 0.00 | 0.75 |
| AD.Enzyme | 6 | 5 | 0 | 0.00 | -- | -- |

`AD.Jet` has not moved: a concrete value class that is stable, as a class this low should be.  `AD.Enzyme` holds templates only.  A change to it recompiles the few files that take a
derivative and those that import the partitions, not the tree.

## The user's first round (2026-12-28)

| comment | done |
|---|---|
| "Should be renamed: qcAutoDiff.  Same for module and namespace" | the library, `qchem.AutoDiff`, `qchem.AutoDiff.Enzyme`, `qchem.AutoDiff.Jet`, `qchem::AutoDiff`, `src/AutoDiff`, UTAutoDiff.  Three basis-set hubs re-export two of the modules, so their snapshot moved, in these names only |
| why is it not in qcMath | a section on the library's page: it stands on a plugin for one compiler version, which qcMath should not; and its users are few, qcMath's are all |
| a link to Enzyme | on the module's page |
| "files don't really do things"; what does the coder do | split: "What you do", four numbered steps, and "What the file must contain", two conditions.  Nothing is declared |
| the most important line of the example has no comment | it has, with what happens under the hood; the page opens with the same line |
| `Derivative`, `Gradient2`, `ReverseInto` ...: one name? | yes: `Gradient<F>(...)` for one number, several numbers and arrays.  No number is written, because the compiler counts the arguments.  Seven names are three now, see below |
| what are forward and reverse; does reverse take a direction | a section: the two ends of the chain rule.  Reverse takes a vector too, a weight for each OUTPUT.  The jargon is established, so it is explained, but it is in no function's name any more |
| `size_t i`: use n for the length of the Jet | the argument was never the length: it says WHICH variable.  It is called `variable` now, the formula counts from 0 to n-1, and the page says that n is never stated |
| Enzyme for the leaves, Jet for the branches | yes, and the page says so in those words, with one warning: a jet works forward, so for one energy of many atoms it is dearer than going backwards from the trunk, which is what the forces do (`...Pullback`) |
| no comment where the action is in Jet's example; which rule applies where | the rules are a table with names (sum, product, chain) and the operators that apply them; every line of the example names its rule |

**The names.**

| was | is | |
|---|---|---|
| `Derivative<F>(x)`, `Gradient2<F>(a,b)` | `Gradient<F>(x, ...)` | any count of numbers; three are tested |
| `ReverseInto<F>(Active..., c)` | `Gradient<F>(Active..., c)` | adds, as before |
| `Derivative<F>(x, constant)`, `ForwardDerivative`, `ForwardPartial<F,I>` | `Partial<F,I>(x, ...)` | the other arguments are the constants |
| `ForwardInto` | `DirectionalDerivative<F>` | |
| `ForwardInto3` | `DirectionalDerivative<F,3>` | the 3 is a parameter |

Slater's potential is a forward derivative now, and its kernel forward over forward; they were reverse, and forward over reverse.  Enzyme refused one combination on the way, at compile time ("Mismatched
activity"): a forward derivative of the whole `Gradient` of `pow`, whose second component nobody asked for.  `Partial` of `Partial` is the way there, and what the library does.

**Planted errors in the new templates and their two users in the functionals**: 10, all caught (one by a crash).

`doc/Records` and the queue's history keep the old names.
