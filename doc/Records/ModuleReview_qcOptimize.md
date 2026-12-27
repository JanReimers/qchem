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

## Questions for later steps

- SCFAccelerator has a second L-BFGS (`GDMDirection.C`, on a curved space, with transported pairs).  Step 4 of V-OPTIMIZE-DIP would bring the two together; it is unassigned.  This
  review does not start it.
- The faces are still "emergent" by the user's word of 2026-11-10 ("it seems early"), until the real relaxations have run.  So a change to them needs no hub ruling, and this review
  does not make them one.
- `ModelHessian` and `ValueNoise` each have one implementer, `PESCost`.
