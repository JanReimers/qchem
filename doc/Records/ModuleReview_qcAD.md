# Module review: qcAD (lane B, begun 2026-12-27)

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

## Plan

1. Remove `qchem.AD.XCKernel` and its tests (F1).
2. Add the typed wrapper as a module, and move the call sites to it one library at a time, each gated by its finite-difference tests (F2).
3. Docs, tests, 8b.
