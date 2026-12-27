# Module review: qcOptimize

RECORD of the qcOptimize row of `doc/ModuleReviewPlan.md` (lane B, started 2026-12-27 on 2cc254242).  Evidence and decisions only; open work lives in the trackers.

## The library

Minimise any cost with any algorithm.  It links qcMath and qcCommon, and no chemistry (user, 2026-11-09).  Design: `doc/Records/VOptimizeDIP_Design.md`.

| module | interface lines | Imp/ lines | what it is | a change recompiles |
|---|---|---|---|---|
| Optimize.Cost | 91 | -- | the cost face, its three capability faces, the typed base | 75 |
| Optimize.Minimize | 172 | 124 | the stepper and stopping-rule faces, the driver, one rule | 74 |
| Optimize.TrustRegion | 45 | 38 | the trust radius and the noise rules | 72 |
| Optimize.BFGS_RFO | 53 | 109 | the dense stepper | 68 |
| Optimize.L_BFGS | 49 | 92 | the limited-memory stepper | 68 |
| Optimize | 11 | -- | the umbrella | 66 |

One client in the tree: `qchem.GeometryOptimizer`, through the umbrella.  Tests: UTOptimize, one file, on model costs, every algorithm test under both steppers.

**Stability** (`scripts/interface-stability`, since its birth on 2026-11-09): 2 breaking and 2 adding interface changes in seven weeks, on six modules.

The import table and the Martin plot of step 8a need a compiler pass over the tree and wait until land174 is on main.

## Step 1: the dependencies

qcOptimize -> qcMath, qcCommon.  No cycle, nothing from above.  Inside the library `TrustRegion` imports `Minimize` for one struct, `Verdict`, so both steppers depend on the
driver, which they never call.  See F5.

## First read (2026-12-27).  READ, NOT RUN: each defect gets a failing test before it is fixed

| # | finding | where |
|---|---|---|
| F1 | **A NaN gradient can end as success under L-BFGS.**  The rule answers Continue; the direction is NaN, so `!(l>0.0)` returns an EMPTY step, which the driver reads as "nothing may move" and returns the point as converged | `Imp/L_BFGS.C` `Propose`; `Imp/Minimize.C` "nothing may move" |
| F2 | **A NaN value is accepted.**  `change>noise` is false for a NaN, so the trial becomes the incumbent; with a small gradient and a short step the rule then stops there, converged | `Imp/TrustRegion.C` `Judge`; `GradientStepValue::Judge` |
| F3 | `TrustOptions` with min > max passes the constructor, and `ResetTo` then calls `std::clamp` with its limits reversed (undefined).  With initial < min < max the first rejected step ends the run.  The text asks for 0 < min and 0 < initial <= max; it should be 0 < min <= initial <= max | `Imp/TrustRegion.C` |
| F4 | The library page says the response solvers drive it.  They do not: the geometry optimizer is the only client | `qcOptimize.dox` |
| F5 | `Optimize.Minimize` holds the faces the steppers implement and the driver that calls them.  The faces (`Stepper`, `Proposal`, `Verdict`, `CurvatureCarrier`) could be a module of their own, below both | placement |
| F6 | Written twice: `Apply` (both steppers), `Sci` (driver, trust radius), and nearly all of the two steppers' incumbent bookkeeping | Clean |
| F7 | A seeded curvature is not used up: the text says "the next run", the code takes it at every later `Start` | `BFGS_RFO` |
| F8 | No name outside the library's own tests uses `Want::gradient = false`, `MissingCapability`, or a refusal by a stepper | Exp |
| F9 | Every interface unit still has a `\file` block in the middle of its plain comment, and no sample | Docs |

F1 and F2 are reachable: `PESCost::EvaluateTyped` hands the surface's energy and gradient over without a finite check.  Whether an SCF can get that far with a NaN is not
established.  The answer belongs in the driver, once for every stepper and every cost: a value or gradient that is not finite is a failed evaluation (`Why::Cost`).

## Step 7: the independent read (2026-12-27)

An agent read the library, its tests, the design note and the clients, without the table above.  It found F1, F2 and F3 by itself, and six more.  "Copy" = also seen in its Python copy of the
steppers and the driver, which gives the step counts written in the tests; lane B then checked each in the code.  Nothing has been run in C++ yet.

| # | finding | verdict |
|---|---|---|
| F2+ | `+inf` is accepted as well when the cost states no noise: the default noise of an infinite value is infinite, and inf > inf is false | CONFIRMED (copy) |
| F10 | **A small trust radius never grows back once the predicted change is below the noise.**  Rule 2 holds the radius there, and the prediction is about gradient x radius, so a small radius keeps itself small.  After `TrustCollapsed` the deck of a relax carries a radius BELOW the minimum; the resumed run lifts it to 1e-6 and stays there: at eps 1e-5 the summed noise is 2e-5 Ha.  By hand on a bowl of curvature 0.1 from 0.3 away: 200 steps and 0.0002 bohr covered, against 1 step from a radius of 0.3 | CONFIRMED (copy, and by hand) |
| F11 | A rejected step can be proposed again unchanged: the cut takes a quarter of the RADIUS, so a step already shorter than that is not cut.  It needs a curvature update that was skipped as well.  Each repeat is a whole SCF.  Cut from the smaller of the radius and the step | CONFIRMED (copy) |
| F12 | The carried curvature is lost when a resumed relax stops at its first point: `Carried()` is empty until `Start`, and `DeckRelax` clears the deck's Hessian before asking.  A run that converges at point 0 writes a deck without it, and reports "model" | CONFIRMED |
| F13 | The noise is counted twice: the geometry client's `energyNoise` is the difference between TWO evaluations, `ValueNoise` bounds ONE, and the driver adds two | CONFIRMED |
| F14 | A carried Hessian is checked for its size only.  The Wyckoff maps take their axes from degenerate eigenvectors, which may turn between runs: a poor start, not a wrong minimum | not established |
| F15 | The driver reports success for an empty step, which the rule did not grant (the root of F1).  `Failure` does not say where the run stood.  `Want` is ignored by the one client | CONFIRMED |

**Its tests would not notice** (changes made in the copy, on four of the cases; to be planted for real in the Mut step): rule 2's hold deleted; the noise of one point in place of the sum; the
halving on a poor ratio deleted; the curvature of rejected steps dropped; the quadratic term dropped from the RFO prediction.  And by reading: the carried-state test never compares step
counts, so dropping the carried radius passes; no test demands `GradientDisagrees`; none covers an indefinite starting Hessian, the RFO's fallback or an empty step space.

**Checked and found right**: the BFGS update and its skip, the RFO eigenproblem, the two-loop recursion, both predicted changes, the projections, the order of budget and convergence, the typed
failure path.

### What waits for a decision: F10

The hold is the approved design's rule 2 (`doc/Records/VOptimizeDIP_Design.md` §4, user 2026-11-09).  Two ways out:

- (a) **Judge by the gradients where the values are lost in noise**: the change along the step from both gradients, (g + g') . s / 2, in place of the value difference.  The radius then grows and shrinks
  at any size.  It cures a frozen radius inside a run too.  It changes the path of real relaxations near convergence.
- (b) **Repair the resume only**: a radius carried from a collapsed run is dropped for the initial one.  Rule 2 stays; a radius that shrank inside a run stays frozen.

F1, F2, F3, F11, F12 and F13 need no ruling: each is a fault against the design as written.

## Questions for later steps

- SCFAccelerator has a second L-BFGS (`GDMDirection.C`, on a curved space, with transported pairs).  Step 4 of V-OPTIMIZE-DIP would bring the two together; it is unassigned.  This
  review does not start it.
- The faces are still "emergent" by the user's word of 2026-11-10 ("it seems early"), until the real relaxations have run.  So a change to them needs no hub ruling, and this review
  does not make them one.
- `ModelHessian` and `ValueNoise` each have one implementer, `PESCost`.
