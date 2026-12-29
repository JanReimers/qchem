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

### Step 8a: the baseline (2026-12-28, at 450610bff, before the clean-up)

![qcOptimize main sequence, start](../diagrams/ModuleReview_qcOptimize_8a_main_sequence.svg)

From `scripts/importstatic` + `scripts/importtable`: every import line counts.

| module | files | libs | Ca | Ce | I | A | D |
|---|---|---|---|---|---|---|---|
| Optimize | 3 | 2 | 2 | 5 | 0.71 | -- | -- |
| Optimize.BFGS_RFO | 1 | 0 | 1 | 2 | 0.67 | 0.00 | 0.33 |
| Optimize.Cost | 2 | 0 | 2 | 2 | 0.50 | 1.00 | 0.50 |
| Optimize.L_BFGS | 1 | 0 | 1 | 2 | 0.67 | 0.00 | 0.33 |
| Optimize.Minimize | 2 | 0 | 2 | 4 | 0.67 | 1.00 | 0.67 |
| Optimize.TrustRegion | 3 | 0 | 3 | 1 | 0.25 | 0.00 | 0.75 |

The one client imports the umbrella in its INTERFACE, so everything that reaches the geometry optimizer reaches both algorithms: a change to either recompiles 69 files, though one
file makes them.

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
steppers and the driver, which gives the step counts written in the tests; lane B then checked each in the code.  F1 to F3, F10 to F13 have since been shown in C++.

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

**Lane H's planted errors, gated 2026-12-27.**  Lane H planted 11 errors here and 5 passed every short test (`doc/Records/FastTierMeasurement.md` §7).  Each now fails a unit test, and none of the tests
counts steps, so none was left out.  Planted for real in a scratch worktree, with nine near relatives: 14 of 14 caught.

| planted error | caught by | the claim |
|---|---|---|
| the rms threshold dropped from the stopping rule; the same for the largest component | `Minimize.EachGradientThresholdOfTheRuleIsHeldByItself` | a gradient that passes one test and fails the other does not stop the run |
| a rejected step's curvature thrown away, in either stepper | `BothSteppers.AStepTeachesTheModelItsCurvatureAcceptedOrNot` | after a step, accepted or not, the model maps the step onto the gradient change it measured (the secant condition) |
| the gradient difference not projected, in either stepper | the same | the change is taken in the step space of the point reached.  Seen only where that space turns from point to point: in a fixed one the two gradients are projected already and the error changes nothing |
| the radius never grows; and six more in the schedule | `Minimize.TheTrustRadiusFollowsItsSchedule` | the rule's table, one trial at a time, each prediction far above the noise |
| a resumed run does not take up its saved radius | `Minimize.ACarriedCurvatureOutlivesARunThatStopsAtItsStart` | was already caught: this test landed with land177, after lane H's measurement |

Left out on purpose: the radius BELOW the noise, whose rule awaited the ruling.  It has its lines since (F10 below).

**Checked and found right**: the BFGS update and its skip, the RFO eigenproblem, the two-loop recursion, both predicted changes, the projections, the order of budget and convergence, the typed
failure path.

### F10, the radius below the noise: the question, the measurement, the ruling

The hold is the approved design's rule 2 (`doc/Records/VOptimizeDIP_Design.md` §4).  The controller takes the question to the user, with a measurement (2026-12-27).

**Has it happened?**  Not in any saved run, and the saved runs could hardly show it.  All of `~/Code/qchem6-runs` was scanned (1424 logs and 21 JSON files with relaxation rows, 126 distinct
runs): none has even one step below 1e-4 bohr while its largest gradient component is above 4.5e-5.  But the only relaxation ever RESUMED is one test
(`Deck.ACappedRelaxResumedFromItsWrittenDeckIsExactCarriesItsCurvatureAndFinishes_Long`), with one coordinate, stopped by its step budget and not by a collapse.  Two collapses are saved, H2O
and H2O2 in the thread-checker run of 2026-12-02, after rises of 0.21 and 74.5 Ha: wrong energies in that tree, and both pass in the three later weekly runs.

**The candidates**

| | below the noise, the radius | known from |
|---|---|---|
| (a) gradients | is judged by (g + g') . s / 2 in place of the value difference | Hager and Zhang 2005, see below |
| (b) resume only | is held as now; a radius carried from a collapsed run is dropped | -- |
| (c) relaxed ratio | is judged by (change + r noise) / (predicted + r noise), r > 2: the ratio tends to one near 1, so a short step always lets it grow | Sun and Nocedal, arXiv 2201.00973, eq. 7 and Lemma 2 |

**The literature form of (a)**, read in the paper (SIAM J. Optim. 16, 170, §4): the function is replaced by the quadratic that matches its value at 0 and its slopes at 0 and at the step, whose
change is exactly step x (slope at 0 + slope at the step) / 2.  Put into the first Wolfe condition it gives their "approximate Wolfe" condition, (2 delta - 1) phi'(0) >= phi'(step).  The error is of
third order in the step.  They use it only while phi(step) <= phi(0) + epsilon, epsilon an estimate of the error in the value: our rule 1.  Theirs is a line search; using the same quadratic in a
trust-region ratio is our adaptation.  Sun and Nocedal keep the values and do not discuss gradients.

**Why it cannot freeze.**  The ratio's error from the values is noise / (|g| radius): it grows as the radius shrinks.  From the gradients it is (error of g) / |g|, whatever the radius, and the force
threshold already keeps |g| above the force error.

**Beside policy `GDMEnergyFloor`**: the same idea, and the same sentence explains both: "below the energy's noise an energy comparison decides on noise, so the gradient decides instead".  Three
differences.  GDM asks whether the gradient's NORM fell; (a) integrates the slope along the step, which also says how good the model was, as a radius needs.  GDM gives the energy no vote there;
(a) keeps rule 1, so a rise beyond the noise is still rejected.  GDM needs a bound from the gap to know that it is at the floor; here the model's predicted change says so for each step.

**Measured, 2026-12-27.**  The creep is real in the C++ code: on the bowl of curvature 0.1 from 0.3 away, starting at the smallest radius, 200 steps of either stepper end at 0.2998.  Then the four
rules on twelve model problems (bowls, a soft direction, stiff and quartic walls below the noise, Rosenbrock; some with noise planted in the value or in the forces), from three first radii.
Problems converged out of twelve, and evaluations in all, with a budget of 200 steps each:

| stepper | first radius | today | (a) gradients | (b) resume only | (c) relaxed |
|---|---|---|---|---|---|
| BFGS-RFO | 0.3 (the default) | 12, 161 | 12, 161 | 12, 161 | 12, 161 |
| BFGS-RFO | 1e-3 | 12, 366 | 12, 236 | 12, 366 | 12, 238 |
| BFGS-RFO | 1e-6 (carried from a collapse) | **2**, 2102 | 12, 352 | 12, 161 | 12, 352 |
| L-BFGS | 0.3 | 12, 183 | 12, 183 | -- | 12, 183 |
| L-BFGS | 1e-3 | 12, 356 | 12, 226 | -- | 12, 226 |
| L-BFGS | 1e-6 | **2**, 2099 | 12, 344 | -- | 12, 344 |

(L-BFGS carries nothing from one run to the next, so (b) does not concern it, and only rejections inside a run can bring it to a small radius.)

Real relaxations, HF/dzvp, evaluations (each one an SCF and its forces), with a budget of 60 steps for water and 40 for peroxide from 1e-3:

| molecule, eps | stepper | first radius | today | (a) | (b) | (c) |
|---|---|---|---|---|---|---|
| H2O 1e-6 / 1e-5 | BFGS-RFO | 0.3 | 6 / 5 | 6 / 5 | as today | 6 / 5 |
| | | 1e-3 | 8 / 7 | 8 / 7 | 8 / 7 | 8 / 7 |
| | | 1e-6 | **not in 61** / **not in 61** | 18 / 17 | 6 / 5 | 18 / 17 |
| H2O 1e-6 / 1e-5 | L-BFGS | 0.3 | 6 / 5 | 6 / 5 | -- | 6 / 5 |
| | | 1e-3 | 9 / 8 | 9 / 8 | -- | 9 / 8 |
| | | 1e-6 | **not in 61** / **not in 61** | 18 / 17 | -- | 18 / 17 |
| H2O2 1e-6 | BFGS-RFO | 0.3 | 13 | 13 | as today | 13 |
| | | 1e-3 | 20 | 20 | 20 | 20 |
| H2O2 1e-6 | L-BFGS | 0.3 | 14 | 14 | -- | 14 |

From the default radius, and from 1e-3, the final geometry and energy are the same under all rules to every printed digit.  From 1e-6 every run that converged is at the same minimum: at eps 1e-6 the OH
lengths agree within 5e-5 bohr, the angles within 0.004 degrees and the energies within 5e-10 Ha.  Today's rule stops 3.2e-4 Ha above it.

**Reading.**
- No rule changes a run that starts at the default radius, on anything tried.  The change is confined to small radii.
- (a) and (c) take the same number of evaluations everywhere but once (stiff walls below the noise, from 1e-3: 8 against 10).  There (c) grew a radius that (a) had cut: below the noise (c) can only
  let it grow, whatever the model is worth, while (a) still tells a good step from a bad one.  Noisy forces, up to the size of the threshold, cost (a) no evaluation; in four runs its radius
  ended at half of (c)'s, without effect on the count.
- (b) by itself leaves the slow case inside a run (366 against 236), but for a resumed run it is the cheapest by far: (a) needs about twelve more SCFs to double its way back from 1e-6.
- So (a), as the controller leaned; and (b) with it, because a collapsed radius says nothing about the surface.

**(a) and (b) together, run 2026-12-27.**  On every case above the pair takes the better of its two halves: (b)'s count from the radius of a collapse, (a)'s everywhere else.  Model problems, twelve
each: BFGS-RFO 161 / 236 / 161 evaluations from 0.3 / 1e-3 / a collapsed radius, L-BFGS 183 / 226 / 344.  Water: 6 / 8 / 6 at eps 1e-6 and 5 / 7 / 5 at 1e-5.  Peroxide 13 / 20 / 13, where from the
collapsed radius today's rule is not converged after 41, and (a) and (c) take 29.

**What a resumed run gets after a collapse.**  Today the deck carries the curvature matrix with every update the failing steps made, and the collapsed radius.  Those updates are the trouble: the
steps shrink to 1e-6 bohr, so an error of the forces is divided by 1e-6 on its way into the curvature.  Tried by making a run fail (from some point on every energy 0.2 Ha too high, as in the
thread-checker run of 2026-12-02), then resuming it on the healthy surface from its last good point.  Three kinds of failing forces: right; with noise of a third of the force threshold; wrong by 0.05
Ha/bohr.  Converged, and evaluations of the resumed runs in all:

| the resumed run starts with | model problems, 47 collapses | water, 12 | peroxide, 4 |
|---|---|---|---|
| today: carried curvature, collapsed radius | 5 | 0 of the 6 run | 0 of the 2 run |
| (a) alone, carried curvature | 47, 1150 | 6 of the 6 run, 159 | 1 of the 2 run |
| (a) + (b), carried curvature | 47, 510 | 12, 165 | **2**, 102 |
| **(a) + (b), curvature of the last ACCEPTED point** | **47, 311** | **12, 48** | **4, 38** |
| (a) + (b), the model curvature (nothing carried) | 47, 364 | 12, 54 | 4, 40 |

- With right forces the full carried curvature is the best by a step or so (model problems 81 evaluations against 94).  With forces wrong by 0.05 it holds entries up to 5e8, and peroxide does not
  converge in 41 evaluations even with both rules.  Noise of an ordinary size already costs water 10 evaluations in place of 6, or of 3.
- The curvature of the last accepted point keeps what the run learned while it went well and drops what the failing steps wrote.  It is the best in all, and never far from the best in one case
  except the stiff walls (9 against 3, with right forces).

**How a collapse is known, without a number.**  The stepper itself gives the verdict: `TrustRegion::Judge` returns `Collapsed`, and `Minimize` ends the run with `TrustCollapsed`.  So on that verdict the
stepper puts its curvature back to the last accepted point and its radius back to the initial one, and what it hands on is right by construction.  The deck format and the reading side do not change, and
no threshold is compared.  (The carried radius would tell as well: it was below the smallest radius after all 63 collapses, and by the code it can be so at no other time.)  A run stopped by its budget
is not touched: it keeps its curvature and its radius, and rule (a) lets a small radius grow.

If the cause of the collapse is still there, the resumed run collapses again after about ten evaluations, with the same message.  Today it creeps to the end of its budget instead.

The comparison is on the local branch `scratch-radius-rules` (826062897), never to land; its output, `{rules,both,snap}.real.log` and `{rules,both,snap}.model.txt`, is in
`~/Code/qchem6-runs/laneB-blocked/qopt/`.

**Ruled, 2026-12-28.**  Asked by the controller: "Should lane B build both optimizer changes (judge by the forces, and reset when stuck), or only the reset?", the user chose **"Both changes"**.  Built on
the branch `lane-b-radius-rules`:

| what | where |
|---|---|
| below the noise the change comes from the gradients, `Trial::slopeChange` | `TrustRegion::Judge`, one named condition, `predictionIsLostInTheNoise`.  The noise is the cost's own bound, as before, and no new number was needed |
| a collapse puts the model and the radius back | `TrustStepper::Tell`; an algorithm that hands its model on implements `Keep` and `Restore`, which only BFGS-RFO does |
| the report | the trial's row says `judgedBy` value or gradients, and `reset` on the trial that collapsed; a deck's relaxation adds the policy line `RelaxCurvature` |

| the gate | what it holds |
|---|---|
| `Minimize.TheTrustRadiusFollowsItsSchedule`, six new lines | who judges, on either side of the noise |
| `BothSteppers.ASmallRadiusGrowsBackBelowTheValueNoise` | from 1e-6, on values that carry the noise they state: at most 25 steps, where 200 did not do; and the report's `judgedBy` |
| `Minimize.ACollapsedRunHandsOnItsLastGoodModel` | the curvature handed on is, bit for bit, that of the same run stopped at its last accepted point, whatever the failing gradients were; the initial radius; the report's `reset`; and the resumed run |
| `Minimize.ARunThatNeverMovedHandsOnItsSeed` | a collapse before the first accepted step |
| `MolecularRelaxation.HFWaterGoesOnAfterACollapse` | the same with real energies and forces, in the short tier |
| `MolecularRelaxation.HFPeroxideGoesOnAfterACollapse_Long` | the case that failed with the full carried curvature |
| `BothSteppers.BelowTheNoiseBothSlopesJudgeTheStep` | the half and both ends of the step in (g + g') . s / 2 |

**Planted errors, 2026-12-28.**  Fifteen in the new code, twelve caught at once.  The three that no test noticed: the noise taken ten times too large, the half left out of the sum of the slopes, and
the slope at the far end ignored.  The last test above and one more line of the schedule (a change three times the noise) were written for them; planted again, all three are caught.

**No path moved on TiO2, 2026-12-28.**  `GPW_TiO2.k222_RelaxesToCP2KsCell_Long` with the rules (a951c4061), against the nightly of d1d2b4b9b: the same 6 steps and 7 evaluations, every energy the same to
all ten decimals printed, and the same cell (a 8.208760089, c 5.433032785, u 0.3021107578).  The water relaxations were compared before: the same steps and energies too.

### The faults that needed no ruling: fixed 2026-12-27

Each is a fault against the design as written.  Each test was first run against the unfixed code, where it failed for the reason given.

| # | fix | test | on the unfixed code |
|---|---|---|---|
| F1, F2 | the driver, once for every stepper and cost: a value or gradient that is not finite is a failed evaluation (`Why::Cost`) | `BothSteppers.AnEvaluationThatIsNotFiniteIsAFailedEvaluation` | a NaN at the start ended as a minimum |
| F3 | the trust radius demands 0 < min <= initial <= max | `Minimize.TheTrustRadiiAreOrdered` | no throw |
| F11 | a rejected step that taught the model nothing cuts from the shorter of the radius and the step | `BothSteppers.ARejectedStepIsNotEvaluatedAgain` | the same point five times |
| F7, F12 | a seed is `Carried()` until a `Start` takes it, and serves one `Start`; the driver starts the stepper before the rule judges the first point | `Minimize.ACarriedCurvatureOutlivesARunThatStopsAtItsStart` | nothing carried |
| F13 | the geometry client states half its energy noise per point, so the two of a step add up to it | `GeometryOptimizer.TheEnergyNoiseBoundsTheDifferenceOfTwoPoints` | twice the stated noise |

F13 could change a real path, because it accepts fewer rises.  **No path moved**: eleven relaxations were run with the old and the new code (water under both steppers, peroxide, Si on plane waves, Si k333
and NaF k222 with their cells, the deck relaxations), and every printed row is the same, in energy, gradient, step and rejections.  Only the two water runs reject a step, by far more than either
noise, so the set can hardly feel the change.

## Questions for later steps

- SCFAccelerator has a second L-BFGS (`GDMDirection.C`, on a curved space, with transported pairs).  Step 4 of V-OPTIMIZE-DIP would bring the two together; it is unassigned.  This
  review does not start it.
- The faces are still "emergent" by the user's word of 2026-11-10 ("it seems early"), until the real relaxations have run.  So a change to them needs no hub ruling, and this review
  does not make them one.
- `ModelHessian` and `ValueNoise` each have one implementer, `PESCost`.

## The clean-up, step by step (2026-12-28, 6fed89860)

- **Place, DAG** (F5): `qchem.Optimize.Stepper` and `qchem.Optimize.StoppingRule` are modules of their own.  An algorithm depends on the face it implements and no longer on the driver, which
  it never calls.  `RoundoffNoise` stands beside `ValueNoise`, whose default it is.
- **Clean** (F6): `qchem.Optimize.TrustStepper` holds what the two algorithms wrote out twice: where the run stands, the projection, the curvature test, the trust radius.  An algorithm supplies
  `Begin`, `Move` and `Learn`.  If the radius rule changes (F10), it changes there and in `TrustRegion`, once.
- **The umbrella is gone.**  The client's interface imports the driver and the radii; its implementation imports the two algorithms it makes.
- **Exp** (F8): `Want` is gone.  Nothing asked for a value alone, and the one real cost ignored the question.  `Refuse` and `MissingCapability` stay without a user in the library: they are how
  the approved design's next algorithms (Levenberg-Marquardt, Newton) say what they miss, and they cost the present ones one line in the shared base.
- **F15**: an empty proposal is a minimum only if the stopping rule says so, asked again without a step.  Otherwise the run ends with `NothingMoves`.  A `Failure` says where the run stood (`q`): the
  sample for a resumed run could not be written without it.
- **OOD, Work**: V-OPTIMIZE-DIP's open steps are new algorithms and clients, not this library's review.
- **Imp**: only one-line bodies and the template `tCost` are left in the interfaces.
- **Rules**: no mutable static, `getenv`, `void*`, pointer key or cast to a concrete class.  The casts are from `Cost` or `Stepper` to a face, null meaning "does not offer it".
- **Threads**: no OpenMP region and no shared state; one stepper serves one run.
- **Face, Docs** (F4, F9): eight pages, each with a compiled sample; the library page no longer says that the response solvers use it, and has the module graph and the Martin plot.
- **F14** belongs to the maps in qchem's Calculation, not here: a note in `doc/ModuleReviewPlan.md`.

**Seen on the way, left as it is**: when the first model curves DOWN along a step that measures an upward curvature, `BFGS_RFO::Learn` adds the new curvature without taking the old one out, so
the model does not reproduce that step exactly.  Only a cost with an indefinite model Hessian reaches it, and none exists; the run still goes downhill (`Minimize.AModelThatCurvesDownIsLeftDownhill`).

## Planted errors (2026-12-28)

117 errors in all eight modules, after the clean-up.  97 were caught, one made the run endless (also caught), 5 did not compile, and 14 were missed.  With the new tests 11 of the 14
are caught, and so are 5 more errors, planted in the forms that had not compiled.

| missed | answer |
|---|---|
| the largest gradient component without its absolute value | a spike pointing down, in `EachGradientThresholdOfTheRuleIsHeldByItself` |
| no check of the start's length; a budget of no steps ignored at the start; a seed of 2 x 6 taken for a 6-d cost | `RefusalsAndFailuresAreOutcomes`, `ACarriedCurvatureResumesWhereTheStoppedRunLeftOff` |
| the value change with the wrong sign; the step length missing from the history | `ARunThatLandsOnTheMinimumStopsThere` |
| the radius judged by a promise below the noise | a line in `TheTrustRadiusFollowsItsSchedule`: the radius holds.  Since the ruling on F10 the gradients judge there, in six lines |
| the radius, or L-BFGS's memory, kept from the run before | `BothSteppers.ANewRunForgetsTheLast` |
| the model Hessian not made symmetric | `ACostsModelIsMadeSymmetric` |
| the quadratic term of BFGS-RFO's promise doubled | `AnExactModelIsTrustedFurther`: half of the promise neither grows nor shrinks the radius |
| BFGS-RFO's step projected once more | no test: the step is built in the step space, so the second projection only removes roundoff |
| BFGS's guard against a model that curves down along the step | no test: see "Seen on the way" above |
| L-BFGS's fall-back when its direction climbs | no test: `Tell` takes only pairs that keep the model positive, so it cannot be reached |

Also found by planting: the rule's "no step yet" was tested with a value change of zero, which passes for another reason.  The test now gives it a large one.

## Step 8b: the end

![qcOptimize main sequence, before and after](../diagrams/ModuleReview_qcOptimize_8b_main_sequence.svg)
![qcOptimize dependencies, end](../diagrams/ModuleReview_qcOptimize_8b_dependencies.svg)

| module | files | libs | Ca | Ce | I | A | D | a change recompiles |
|---|---|---|---|---|---|---|---|---|
| Optimize.BFGS_RFO | 5 | 5 | 5 | 2 | 0.29 | 0.00 | 0.71 | 6 |
| Optimize.Cost | 3 | 1 | 3 | 2 | 0.40 | 1.00 | 0.40 | 86 |
| Optimize.L_BFGS | 4 | 4 | 4 | 2 | 0.33 | 0.00 | 0.67 | 5 |
| Optimize.Minimize | 6 | 6 | 6 | 5 | 0.45 | -- | -- | 72 |
| Optimize.Stepper | 2 | 0 | 2 | 1 | 0.33 | 1.00 | 0.33 | 83 |
| Optimize.StoppingRule | 2 | 1 | 2 | 3 | 0.60 | 1.00 | 0.60 | 75 |
| Optimize.TrustRegion | 3 | 2 | 3 | 1 | 0.25 | 0.00 | 0.75 | 80 |
| Optimize.TrustStepper | 3 | 1 | 3 | 2 | 0.40 | 1.00 | 0.40 | 12 |

The importer counts include the module's samples.  A change to an algorithm recompiles 6 files where it recompiled 69; a change to a face still reaches everything that reaches the geometry
optimizer, as a face's change must.  The three faces and `TrustStepper` are abstract with few importers, the two algorithms concrete with few: a library with one client sits where it does
because it has one client.

## The user's first round (2026-12-28): the algorithms behind a factory

The user: "The Martin AI (pun intended) chart does not look good."  "I think BFGS_RFO and L_BFGS should go Internal, and get created from behind a factory face.  Using a class enum to select
the type.  It is important that the class enum not appear TrustStepper (or transitively through its base classes).  This will maintian SOLID::OCP."  And of the trust radius: "make an
Internal/TrustStepperImp class that holds the TrustRegion instance ...  Then (I hope) TrustRegion can move internal.  The public facing TrustStepper can then become much more abstract."

| was | is |
|---|---|
| `Optimize.BFGS_RFO`, `Optimize.L_BFGS`, each with its own `Options` | `Optimize.Internal.BFGS_RFO`, `.L_BFGS`; one `StepperOptions` |
| `Optimize.TrustRegion` | `Optimize.Internal.TrustRegion`; `TrustOptions` went to `Optimize.StepperOptions` |
| `Optimize.TrustStepper` | `Optimize.Internal.TrustStepperImp` |
| -- | `Optimize.StepperOptions` (plain data, imports nothing of ours) |
| -- | `Optimize.Factory`: `enum class Algorithm {BFGS_RFO, L_BFGS}`, `Factory(Algorithm, const StepperOptions& = {})` gives a `unique_ptr<Stepper>` |

**The enum stays out of the algorithms.**  Only `Factory.C` declares it, and no module of the library imports `Optimize.Factory` (the import graph on the library page shows no arrow into it).
That is why the options are a module apart: the algorithms read them, and would otherwise have to import the factory.  A new algorithm is a new file, a name and a line in the factory.

**No public `TrustStepper` was left.**  The user expected one, more abstract.  Without the radius, the state and the hooks nothing remains that `Stepper` does not already say, and nothing
outside the library would use it.  `Stepper` is the public face; `CurvatureCarrier` the one capability beside it.
The user agreed: "TrustStepper was always Internal/TrustStepperImp  i.e. just the common Imp part of BFGS_RFO and L_BFGS", and that the library is not to be reshaped further to please the chart.

The geometry optimizer keeps its `Auto` policy (which algorithm for how many coordinates) and passes its options on in one call; the two mappings field by field are gone.

![qcOptimize main sequence, before and after the factory](../diagrams/ModuleReview_qcOptimize_factory_main_sequence.svg)
![qcOptimize dependencies, after the factory](../diagrams/ModuleReview_qcOptimize_factory_dependencies.svg)

Before = a951c4061 (with the radius rules, whose report line gave the trust radius one more dependency), measured by the same scripts; its recompile counts are those of step 8b.

| module | Ca | Ce | I | A | D | D before | a change recompiles | before |
|---|---|---|---|---|---|---|---|---|
| Internal.BFGS_RFO | 2 | 2 | 0.50 | 0.00 | 0.50 | 0.71 | 3 | 6 |
| Internal.L_BFGS | 2 | 2 | 0.50 | 0.00 | 0.50 | 0.67 | 3 | 5 |
| Internal.TrustRegion | 1 | 3 | 0.75 | 0.00 | 0.25 | 0.60 | 9 | 80 |
| Internal.TrustStepperImp | 2 | 3 | 0.60 | 1.00 | 0.60 | 0.50 | 7 | 12 |
| Stepper | 3 | 1 | 0.25 | 1.00 | 0.25 | 0.33 | 84 | 83 |
| Cost | 3 | 2 | 0.40 | 1.00 | 0.40 | 0.40 | 87 | 86 |
| StoppingRule | 2 | 3 | 0.60 | 1.00 | 0.60 | 0.60 | 75 | 75 |
| Minimize | 6 | 5 | 0.45 | -- | -- | -- | 72 | 72 |
| Factory | 7 | 4 | 0.36 | -- | -- | new | 8 | new |
| StepperOptions | 3 | 0 | 0.00 | -- | -- | new | 82 | new |

The mean distance fell from 0.54 to 0.44.  The trust radius and the two algorithms moved towards the line, as the user expected; `TrustStepperImp` moved away, since it lost an importer (the
sample) and a class with any pure virtual counts as wholly abstract.  `StoppingRule` did not move.  No point lies on the line.  A module of one class has A = 0 or 1, so it reaches the line only at
its ends: an abstract one that imports nothing, or a concrete one that nobody imports.  And I is a ratio of counts of 1 to 3 here, where one importer more or less moves a point by 0.1.  The gain that matters is in the last columns: a change to the trust radius
recompiles 9 files where it recompiled 80.

**Samples and tests.**  `examples/Factory.C`, `StepperOptions.C` (was `L_BFGS.C`) and `CurvatureCarrier.C` (was `BFGS_RFO.C`); every sample gets its algorithm from the factory.  The samples of
`TrustRegion` and `TrustStepper` are gone with their pages: the schedule is held by `Minimize.TheTrustRadiusFollowsItsSchedule`, and the sample of an algorithm of one's own became
`Minimize.ANewAlgorithmSuppliesOnlyItsModel`.  New: `BothSteppers.TheFactoryHandsOverEveryOption`.  `Minimize.TheSteppersRefuseOptionsThatMeanNothing` goes through the factory.

**Planted errors, 2026-12-28.**  Fourteen in the factory, the options and the algorithms' constructors: thirteen caught.  Not caught: the default first curvature, 0.5, made 1.0.  Left so: it is a
starting guess that costs an evaluation or two, not a result, and a test of it would only repeat the number.

**The chart without the wiring, 2026-12-28.**  The user: "I am wondering if the afferent coupling to the Factory imp code should not count in this analysis."  Without tests, samples and the factory's
implementation both algorithms have I = 1, A = 0, D = 0: on the line, and off it again as soon as something outside the factory names them.  The pictures above count everything.

**Two errors in the counting, found by the user, 2026-12-28** ("I am wondering if we are somehow incorrectly counting Ca and Ce for this module (or class)", on `StoppingRule` at D = 0.75).
A: an override written without the word `virtual` was not seen, so `GradientStepValue` was taken for a value struct and left out; this changes A in 2 of 463 modules.  Ca and Ce: only imports counted, so
a client that gets a module through a re-export was missed, here the geometry optimizer; it changes Ca in 152 modules.  `scripts/importtable` has both right now.  Every table made before that day has the
errors, the pictures above and those of the qcCommon, qcMath and qcAutoDiff records too.  D before and after, without tests, samples and factory implementations:

| module | before | after | Ca, Ce, A after |
|---|---|---|---|
| `StoppingRule` | 0.75 | 0.10 | 2, 3, 0.50 |
| `Cost` | 0.50 | 0.29 | 5, 2, 1 |
| `Internal.TrustStepperImp` | 0.60 | 0.78 | 2, 7, 1 |
| `Stepper` | 0.25 | 0.25 | 6, 2, 1 |
| `Internal.TrustRegion` | 0.25 | 0.25 | 1, 3, 0 |
| `Internal.BFGS_RFO`, `Internal.L_BFGS` | 0 | 0 | 0, 6 and 0, 4; 0 |

`TrustStepperImp` is the point nearest to the upper right corner now.  Accepted: it is the common part of the two algorithms, both use it, and it is internal.

**One dot per class, 2026-12-28.**  The user: "I was thinking of a chart with one dot per class", and on `TrustStepperImp`: "we are assigning A=1.  But we are implementing something at this level so A
should <1."  `scripts/class-chart` draws it, and the library page shows it in place of the modules' chart.  A is the share of a class's virtual functions that are still open, read from the compiler's
virtual tables, because a first count from the text was wrong for `tCost`, for overloads and for operators.  The users and the uses come from the text; for these thirteen classes they agree with the
compiler's, file by file.

| class | A (open / all) | Ca | Ce | D |
|---|---|---|---|---|
| `TrustRegion` | 0 | 1 | 0 | 1.00 |
| `GradientStepValue` | 0 (0/1) | 1 | 1 | 0.50 |
| `Stepper` | 1 (5/5) | 5 | 1 | 0.17 |
| `TrustStepperImp` | 0.40 (4/10) | 2 | 4 | 0.07 |
| `tCost` | 0.67 (2/3) | 2 | 1 | 0 |
| `BFGS_RFO`, `L_BFGS` | 0 | 0 | 5, 2 | 0 |
| `Cost`, `Projected`, `ModelHessian`, `ValueNoise`, `CurvatureCarrier`, `StoppingRule` | 1 | 2 to 6 | 0 | 0 |

`TrustStepperImp`, the worst point of the modules' chart, is nearly on the line.  `TrustRegion` depends on nothing, which gives any concrete class D = 1.  `GradientStepValue` is named by the geometry
optimizer; more users would raise its D.

**The usual rule behind the factory too, 2026-12-28.**  The user: "`Optimize::GradientStepValue Rule() const;` should be declared as `Optimize::StoppingRule* Rule() const;` ... GradientStepValue should be
created with another factory function that returns `Optimize::StoppingRule*` (or a managed ptr).  And then GradientStepValue also moves Internal."  Done: `Factory(const StoppingThresholds&)` returns a
`std::unique_ptr<StoppingRule>`, and so does `OptimizerOptions::Rule()`.  The thresholds are a struct with names, since five plain numbers in a row are easily swapped; it belongs to the factory's module, and the
rule's class, which reads five numbers, sees neither.  With its last user outside the factory gone, `GradientStepValue` has Ca = 0 and D = 0, on the line beside the two algorithms.  New tests:
`Minimize.TheFactoryHandsOverEveryThreshold`, `GeometryOptimizer.TheRuleHasTheOptionsThresholds`.  Planted errors in the factory and the rule: fourteen, twelve
caught at once; the two missed ones, a threshold of 0 no longer refused, are caught by lines added to the first test.

**What the factory's interface depends on.**  Not on the algorithms: a change inside one recompiles 3 files.  A new algorithm changes the enum, about 8 files.  A new option changes `StepperOptions`, about
82 files, and it holds one already that only `L_BFGS` reads, the memory.  Accepted for two algorithms; to be looked at again when a third brings options of its own.
