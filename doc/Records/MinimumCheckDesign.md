# A converged SCF point is a MINIMUM: design note for the convergence-time check

Lane A, 2026-12-19.  Design note FOR REVIEW: no code, no runs.  It gives the user's scope ruling a concrete shape.  OpenWork 3D row "A converged
GDM / Ladder point is never checked to be a MINIMUM".

## 0. The defect, in one paragraph

At [F,D] ≈ 0 every SCF gate passes a saddle point as readily as a minimum.  `DZVP_H2O.HF_Ladder_ARungEnteredAtTheSeedStepsInsideItsTrustToTheDIISAnswer`:
the Ladder's GDM rung, entered at the seed, reaches a stationary point at −75.2124 Ha ([F,D] 3.5e-5 on main).  Main leaves it only because roundoff grows
along a downhill direction over ~40 iterations, and lands on the DIIS answer, −76.0229 Ha.  A faster line search converges onto the saddle and stops 0.81 Ha
high.  So the test's outcome depends on roundoff, which CLAUDE.md's basin rule says a unit test must not.  The Si integer triplet's rising [F,D] while E falls
is the same signature (OpenWork 3D, "GDM ITERATES UNCHANGED").

## 1. What the check computes

The lowest eigenvalue λ_min of the ORBITAL HESSIAN at the converged orbitals, over the rotations the run's model allows (internal stability: same spin
group, same scalar type, same imposed symmetry).  For a rotation κ (occupied i → virtual a, per block and spin):

    (H κ)_ai = (ε_a − ε_i) κ_ai  +  [ C_a† · K(δD(κ)) · C_i ]_ai ,    δD(κ)_MO = κ n − n κ   (n = occupations)

where K is the response kernel δF = (∂F/∂D) δD.  λ_min < 0 means a saddle: E falls along that rotation.  The first term is the free diagonal
(positive at an aufbau point; it is GDM's preconditioner); only the kernel can make λ_min negative.

**Every ingredient but one exists:**

| piece | where | state |
|---|---|---|
| the kernel K | `tHamiltonian::MakeResponseKernel` (`src/Hamiltonian/Hamiltonian.C`) | every dynamic term, molecule and solid; THROWS naming a term without it |
| MO ↔ AO bridge | `Response::OrbitalFrame` (`ToAO`, `ToMO`) | instantiated for `double` and `dcmplx` |
| the reference (ε, n per block) | `Response::MakeReference` | molecule and crystal (`MoleculeCalculation::StaticPolarizability` builds all three for a molecule today) |
| a matrix-free operator | `qchem.LASolver.Krylov` `LinearOperator<T>` | exists (GMRES uses it) |
| **a lowest-eigenvalue solver** | -- | **missing**: Davidson beside GMRES in `qchem.LASolver.Krylov` |

**Correction to the OpenWork row:** it says a molecular adapter is the gap.  It is not: `MakeReference` / `MakeOrbitalFrame` already serve
`MoleculeCalculation::StaticPolarizability` (stage R1, H₂O α == PySCF to 1e-6).  The ATOM is the kind with no adapter (`AtomCalculation` reaches no
`Response::` code).

**Two blockers on the molecular default (PBE0), one fixed:**
1. PBE0's exact exchange is a one-child `Mixed` term (`MakeXCTerms`, `TermFactories.C`), and `Mixed` forwarded no response face.  FIXED on
   lane-a-mixedresp 2d3ec6891: the mixer's linearisation is Σ w·(each child's), exact, and a child without the face is named.
2. **Still open: the molecular (`double`) XC and fitted-Hartree terms have no analytic response.**  `tVxc_DFT` carries `tResponse_HT<dcmplx>`
   only (the Bloch mixin, R2), the GGA term likewise, and `Vee_Response` is the periodic Hartree's; the molecular LDA polarisability runs on
   the FD kernel (`ResponsePolarizability.LDA_FD_Kernel_vsPySCF`).  So `MakeResponseKernel` on a PBE0 or LDA molecule still THROWS, now naming
   `Vee_Fit<double>` and `Vxc_DFT<double>` instead of the mixer.  The work: the `double` instantiations of the ALDA / GGA kernel on the Becke
   mesh (the Bloch bodies are written once, constrained to `<dcmplx>`) and a molecular fitted-Hartree response (first order: δV_H from the fit
   of δρ).  Until then a molecular HF run is the only one the kernel route can check; the FD-gradient alternative (§4) covers DFT.

## 2. The solve: Davidson on the Hessian, a few kernel applications

- Davidson (Liu's real-symmetric form; Hermitian on a complex block), preconditioned by the diagonal (ε_a − ε_i) that GDM already uses.  The
  start vectors are the few smallest-gap rotations, plus, when the run used GDM, its last search direction.
- STOP on the SIGN, not on a converged eigenvalue: done when the Ritz value's upper bound is above zero (a minimum, by margin) or its residual
  bound puts it below zero (a saddle).  A converged λ is wanted only to step (§4).
- Its tolerance comes from ε: the eigenvalue is a curvature, and the state is converged to [F,D] ≤ MinFD, so |λ| below ~MinFD / |κ| cannot be
  told from zero.  A rigorous-vs-calibrated split per the CLAUDE.md rule: the bound from MinFD, and any empirical factor a named calibration.
- **A free diagnostic of pin 32a**: Davidson builds the projected matrix V†HV.  Its antisymmetric part measures how far K is from a true Hessian
  on the subspace, and is reported beside λ (§5).

## 3. Cost per kind, from known kernel timings

The unit is ONE kernel application ≈ one Fock build of a transition density (`doc/Records/LinearResponsePlan.md` §1: "the cost of the method is
the kernel application: roughly one Fock build of δρ").  A sign-only Davidson needs an estimated **5-15 applications** (the response solves
measured 8-19 applications per GMRES channel to 1e-8; a sign needs less).

| kind | one application | check | against the SCF |
|---|---|---|---|
| molecule (HF today; DFT needs blocker 2) | one J+K build of δD (HF ERI4 blocks: H₂O₂ DZVP HF point 0.63 s, `e37d792bb`) | ~seconds | about 5-15 SCF iterations; small beside a 20-75 iteration SCF.  Default ON is affordable |
| atom | radial blocks; trivial | no adapter yet | the adapter is the cost.  Atom saddles are mostly occupation questions (held by l, m), already policy |
| solid k222 (GPW) | the transition collocation pair loop, 2.2-3.5× a ground-state Fock build (B1); NiO k222 at q ≠ 0 measured ~30 s each | ~2.5-8 min (q = 0, block pairs = blocks) | about 10-50 SCF iterations.  Too dear by default: a screen or opt-in |

So: molecules can run it on every final stage; solids need a policy screen.  An iterate-keyed screen (no run history): run the check when the smallest
diagonal gap min(ε_a − ε_i) is below a named level, or when the converged state has a degenerate or held frontier (the `DegenerateIntegerFill`
pattern), where a saddle is likely.  The level is a calibration with its record, per the heuristic rule.

## 4. On λ < 0: step, or warn?

CLAUDE.md priority 1 gives a clean split:

- **Internal instability** (a downhill rotation the stated model allows): the run has not solved the model it was given.  That is a wrong number,
  so the code should FIX it: step along the eigenvector and continue.
- **External instability** (downhill only if the model is widened: RHF → UHF, real → complex, a lower subgroup): that is a MODEL choice (pin 31), so
  the code WARNS, naming the widened model, and never substitutes.  This is the "broken-symmetry probe" CLAUDE.md names.  It needs the same Davidson
  on a wider δD (spin-flip / spin-polarising, or imaginary); the frame refuses those today, so it is a later scope item.

The step: rotate the orbitals by exp(θ v) with v the eigenvector, θ from a short energy line search (2-3 energy evaluations), then hand the rotated
orbitals back and run the stage again.  That needs ONE new face, on the iterator (not a protected hub): "continue from these orbitals", or
equivalently a stage edit that rotates before the next `ConvergeStage`.  The re-entry is capped (say 2 kicks per stage, a named safety cap like
NMaxIter, reported when it bites).  A cap is not a stage switch keyed on history, but the user should confirm that reading.

Where it sits: in `tCalculation::Converge`, after `ConvergeStage` returns converged and before `LeaveStage`, on the FINAL stage only (an intermediate
stage's answer is carried and re-examined at the end).  That is the policy layer, which already imports `qchem.Response`; the iterator and the Ladder
stay unaware of it.  The Ladder needs no hook: its convergence is the iterator's, and the check follows it.

**Alternative that avoids the kernel**: a Hessian-vector product by finite difference of the orbital gradient, (g(κ + h v) − g(κ)) / h, through
the GDM's own rotation machinery.  It costs one Fock build per product, like the kernel; it needs no response capability (so `Mixed` and any future
term work as is); and it is the derivative of the very gradient the SCF drives to zero.  Its cost is FD noise: h ~ sqrt(the Fock's noise / curvature).
Recommended only if the kernel route stalls on capability gaps.

## 5. How it reports itself

One policy row per checked stage, `policy::Report("MinimumCheck", ...)`, under the run report's `policy` scope:

- **decided**: `checked: minimum` / `checked: SADDLE, stepped` / `checked: SADDLE, warned (external)` / `skipped: screen` (with the screen's reading);
- **readings**: λ_min and its bound, the eigenvector's character (dominant i → a pair, block, irrep, spin), the kernel applications used, the
  asymmetry ‖P(H − H†)P‖ / |λ| (pin 32a), the seconds it cost;
- **why**: the rule (internal → step, external → warn) and the screen level when it skipped.

A stepped saddle also prints a console line ("[minimum check] SADDLE at E=…, λ=…, stepping along i→a") so the trace shows the re-entry in sequence.

## 6. The pin 32a caveat on DFT

K is ∂F/∂D.  It is the energy Hessian only where F = dE/dD: exact for HF.  On DFT it holds where each term's matrix is the exact derivative of its
energy (the GPW raster's spectral GGA route says so; a fitted Hartree, a Becke mesh with a sampled ρ̃, or a cusp-deficit route each need it shown).  A
kernel that is not a Hessian can report a phantom λ < 0, or hide a real one.  Mitigations, in order:

1. the per-term FD gate first (`doc/Pins.md` pin 32a): a term whose H ≠ dE/dD fails it before any check is trusted;
2. the Davidson asymmetry reading (§2): if the antisymmetric part is comparable to |λ|, the verdict is reported as UNRELIABLE and the code warns,
   never steps;
3. HF and the hybrid's exact-exchange part are exact, so molecules on HF are the first, safe scope.

## 7. What the user is asked (with the controller's scope question)

1. Scope: molecules first (cheap; needs Davidson, and for DFT the `double` XC / Hartree response, blocker 2), solids behind a screen, atoms later (needs an adapter)?  Or every
   kind at once?
2. On an internal saddle: step and continue (recommended, priority 1), or warn only?
3. External instabilities (RHF → UHF, real → complex): WARN only, as a later item?
4. The re-entry cap (2 kicks per stage) as a named safety cap: acceptable under the "switch on the iterate, never on history" rule?

Then: the H₂O seed-rung test's claim is restated as "a rung entered at the seed ends at a MINIMUM, the DIIS answer", and the GDM line-search extension
(lane A, reverted on lane-a-gdmspin 6064cdaa9) comes back on top.

## 8. How early can the check stop, and does the L-BFGS history warn? (lane A, 2026-12-27; measurement only, no default moves)

The user, 2026-12-27, on the check being always on: "This makes me think of those (magic to me) algo's that gradually build up info on the Hessian
without ever explicitly calculating it directly.  Is that an option here?  It would at least help us decide if the expensive direct calculation is
warranted."  And on the two measurements below: "Yes, measure it".  Why it matters: `DZVP_H2O.DeltaFit_Analytic_LDA_MatchesPySCF_Long` spends 348 s
of 487 s in 39 Hessian applications, while the verdict needs only the sign of λ_min.

### 8.1 Stated before any run

**Method.**  (1) Per check (internal and external apart): the FULL Hessian, one application per unit vector, gives the true λ_min (a Davidson solve,
however tight, can miss a root and is no reference for this question).  Davidson from the production start vector, recording θ_1 and ‖r_1‖ at every
application, then every looser stop is read off that trace.  The same with other random parts in the start vector, because one lucky start proves
little.  (2) On GDM runs: the raw curvature s·y / s·s of every step, before the positivity guard, against the true λ_min; and the saved steps as
Davidson start vectors.

**Hypothesis.**  H1: a saddle costs the same under any stop (the check already ends at the first negative θ_1).  H2: on a minimum, an absolute
residual of 1e-3 to 1e-2 Ha, or a stop relative to θ_1, saves a third to a half of the applications.  H3: a wrong "minimum" comes from a WEAK saddle
whose soft direction the start vector barely contains; it appears first at the loosest stops, and more often in the external check.  H4: a raw
negative curvature near the answer is a sound warning; its absence clears nothing, and it cannot see a spin- or symmetry-breaking direction.  H5:
the saved steps are poor start vectors (they follow the gradient's descent, not the softest mode).

**States.**  Internal saddles: the H₂O HF seed saddle (-75.2124 Ha), and any other a cheap run finds.  External saddles: H₂ HF at 2.5 and 4.0 bohr,
stretched N₂ and H₂O, O₂ singlet.  Weak ones: H₂ HF just either side of its RHF -> UHF point (~2.3 bohr).  Minima: H₂O HF / PBE0 / PBE, H₂ at 1.4
bohr, N₂, CH₄.  Small gaps: the atoms B, C, O (polarized), stretched LiH.  Imposed symmetry: H₂O HF C2v from the seed, where the known saddle is
hidden from the internal check.

### 8.2 Results: the stop

116 runs on H₂, N₂, H₂O, CH₄, O₂, LiH, HF, F₂, CO, C₂, BeH₂, NH₃ and B / C / O, nearly all HF in DZVP (H₂O PBE0 / PBE / LDA and N₂ LDA for DFT), n = 3 to 350
rotations, 223 production checks.  An offline replay of the Davidson reproduces all 223 production traces (θ to 1e-9, ‖r‖ to
1e-8), so the looser stops below are read off production's own path.  Ten checks sit on a zero mode (|λ_min| < 1e-5) and are counted apart (§8.4).

**Wrong verdicts first.**  At today's stop (‖r‖ ≤ 1e-4 Ha) production was wrong on NONE of the 213 checks whose λ_min has a clear sign.  Every wrong
verdict at a looser stop is a false "minimum" on a saddle; no minimum was ever called a saddle.  Production start vector, spaces of more than 6 rotations:

| stop | internal (39 saddles, 90 minima): wrong / applications saved | external (35 saddles, 29 minima): wrong / applications saved |
|---|---|---|
| **1e-4 Ha (today)** | 0 / - | 0 / - |
| 3e-4 Ha | 0 / 7% | 0 / 10% |
| 1e-3 Ha | 0 / 20% | 0 / 18% |
| 3e-3 Ha | 0 / 31% | **2** / 33% |
| 1e-2 Ha | **2** / 41% | **3** / 49% |
| 3e-2 Ha | **2** / 51% | **6** / 59% |
| 0.01 θ₁ | 0 / 24% | 0 / 21% |
| 0.03 θ₁ | 0 / 33% | **3** / 38% |
| 0.1 θ₁ | 0 / 45% | **4** / 49% |
| 0.5 θ₁ | **2** / 65% | **7** / 68% |

(Savings are over the minima.  A saddle ends at the first negative θ₁ and costs the same under every stop, 1 to 14 applications.)

One start vector per state proves little, so each saddle was also run from random start vectors (the production recipe, other seeds; 300 per saddle, 74 saddles):

| stop | mean wrong | worst state | mean applications on minima |
|---|---|---|---|
| 1e-4 Ha (today) | 0.013% | 0.33% | 12.8 |
| 0.01 θ₁ | 0.11% | 2.7% (F₂ at equilibrium, external, λ = -0.097) | 9.7 |

With 4000 starts on twelve weak saddles the worst are 0.27% (today), 0.9% (3e-4 Ha), 2.3% (1e-3 Ha), 1.3% (0.01 θ₁), 8% (3e-3 Ha) and 25% (0.1 θ₁).

**How it goes wrong.**  The iteration settles on the SECOND root while the start vector holds almost none of the soft mode, usually because the two
differ in symmetry.  Water stretched to 1.38-1.42 × is the clearest: λ = (-0.007, +0.027).  F₂ shows it is not only a weak-saddle problem.  A small residual
says "this is AN eigenvalue", never "this is the lowest"; tightening the stop helps only because roundoff and the random part have time to grow.  H₂O LDA
shows the same on a minimum: θ₁ sits at 0.561 with ‖r‖ down to 5e-4 for three applications, then falls to the true 0.311.  Any stop at 1e-3 or
0.01 θ₁ ends on that false plateau; the verdict is right there by luck of the sign, and the reported λ_min is wrong by 0.25 Ha.

**A better start vector does not buy the difference.**  Starting from the two or three smallest gaps (each with its own random part) looked like the cure on the
states it was chosen on (worst 1.0% / 0.0% at 0.01 θ₁).  On 22 geometries of seven molecules not used before, the protocol fixed first, it did not hold: worst 5.0% / 1.3%
against 2.7% for today's start.  Not recommended.

### 8.3 Results: the GDM history

The raw pairs were checked first: from about the fourth pair on, s·y / s·s agrees with the same step's Rayleigh quotient in the converged Hessian to three
digits.  28 GDM stages: 6 on true saddles, 15 on minima, 7 on zero modes.

- **Absence clears nothing.**  The H₂O seed saddle (λ = -0.443) never shows a negative curvature.  The lowest curvature in its history is +0.74.
- **Presence warns of nothing.**  The first pair is negative on 5 of the 6 saddles, but also on 4 of the 15 minima, with the same size (-3.0 on N₂ at 2.30 bohr, a
  saddle; -3.3 at 2.07, a minimum).  It is not curvature: the four such steps compared have +1.2 to +2.1 in the converged Hessian, and no eigenvalue there is below -0.06.  The likely
  reason is the hand-over (the first gradient belongs to the mixed density GDM took over); that was not traced.  The positivity guard is right to drop it.
- **After the first pair no saddle's history held a single negative value**; one minimum's did (H₂O at 1.8 ×, once, far from the answer).
- **Why it must be so.**  The steps' overlap with the soft mode is 0.000 on all 6 saddles.  A run that reaches a saddle does so because its gradient has no part along
  the soft direction, by symmetry or by spin; a step built from gradients has none either, so the history never looks there.
- **The saved steps are poor start vectors.**  The last or the softest step in place of the unit vector costs up to 9 applications more, and adding the last
  step as a second start vector saves none in any case.

So for the user's question: the history is free and it is sound where it looked, but it cannot tell whether the direct check is worth its cost.

### 8.4 Two defects the runs showed (doc/OpenWork.md §3)

- **The first negative θ₁ is a sound verdict but can be a poor step direction.**  N₂ HF at 2.30 bohr, polarized, stops at θ₁ = -0.0014 with ‖r‖ = 0.12 (true
  λ = -0.058).  Its one trial (t = 0.1) raises E by 4.5 μHa, so the stage takes no step and stays at -108.896458 Ha.  The GDM run of the same molecule got a better direction
  (θ₁ = -0.013) and reached -108.905346 Ha, 8.9 mHa lower.  Resolving the direction to ‖r‖ ≤ 0.3 |θ₁| before the step costs 0 to 8 more applications, only on saddles.
  ✅ BUILT (1621ee1f7, `kSaddleDirectionRatio`): the run now ends at -108.905346 Ha.
- **A zero mode is called a saddle.**  B, C and O (polarized HF, the open p shell free to turn) have λ_min = 0 by symmetry; the check says "saddle" at -6e-7, -9e-10 and
  -5e-10 Ha, because `signMargin` is 0.  The step then finds nothing lower.  The same zero gives "undecided" on O₂ singlet from one start and "saddle" from another.

### 8.5 The hypotheses, judged

H1 holds.  H2 half: 1e-3 Ha and 0.01 θ₁ save about a fifth to a quarter; the hoped third to half comes only with false minima.  H3 holds in part: the weak saddles go first, but F₂ is not weak,
and a polarized run's internal check fails on the same modes as the external one.  H4 half: absence clears nothing, but a negative value is no warning either.  H5 holds.

### 8.6 Recommendation (the user decides)

**RULED 2026-12-27 (user: "Keep it"): the stop stays at 1e-4 Ha.**

**Keep 1e-4 Ha.**  The best looser stop, 0.01 θ₁, saves about a quarter of the applications on a minimum and makes a false "minimum" about nine times as likely (0.11% against 0.013%
of starts), and its λ_min can be a wrong root.  A quarter does not change what the check costs in kind.  What would: the cost of ONE application (§8 measured only their number), and whether the check
runs by default.

Limits: small molecules in one basis, mostly HF; the DFT cases are all minima.  No solid was run.

Data, scripts, driver and the instrument patch: `~/Code/qchem6-runs/MinimumCheck/lane-a-stop` (`run.sh`, `fresh.sh`, `study.py`, `danger.py`, `alt.py`, `confirm.py`, `pairs.py`, `hist.py`).

### 8.7 The zero mode: the margin derived (PROPOSED, lane A 2026-12-27; not built, the verdict's wording is the user's)

**Where a zero mode comes from.**  Turning an open p shell in space leaves E unchanged: E(R(φ)x) = E(x) for every φ and every state x.  In the check's variables
E = E₀ + g·y + yᵀHy, and the turn is a curve y(φ) = φv + ½φ²a.  The φ² terms must cancel:

    vᵀHv + ½ g·a = 0,   so   |λ₀| ≤ ½‖g‖ ‖a‖/‖v‖² .

At the exact stationary point g = 0 and λ₀ = 0.  At a CONVERGED one g is what the SCF left over, and λ₀ is of that size, with either sign.
- ½‖g‖ ≤ ‖[F,D]‖_F / √2 (all blocks together; equality for singly occupied orbitals).
- ‖a‖/‖v‖² is geometry only: the turn's generator over its occupied-virtual part, of order one for an open p shell.

**The margin: m = ‖[F,D]‖_F at the stop.**  No fitted constant: it takes the geometric factor as up to √2.
MEASURED on 68 zero modes (B, C, O, F, singlet O₂, N₂ after its step; gates 1e-2 to 1e-7, GDM and Ladder): |λ₀| ≤ 0.34 m, over five decades of m, both signs.
d and f shells are not measured; their generator is larger (l instead of 1), so the factor is to be re-read on the first one.

**The rule.**
- θ₁ < -m: SADDLE, at once, as today.  The residual does NOT enter here: a Ritz value is an upper bound on λ_min whatever its residual.
- converged (‖r‖ ≤ 1e-4 Ha, unchanged) and θ₁ - ‖r‖ > m: MINIMUM, as today.
- converged and neither: go on to ‖r‖ ≤ m, then FLAT, the new verdict.  Only a state this close to zero pays for the extra applications.

**What it would do**, replayed on the 283 archived checks (223 of §8.2, 60 of the gate sweep):

| true state | count | today | with the margin |
|---|---|---|---|
| minimum | 131 | all minimum | all minimum, the same applications |
| saddle | 82 | all saddle | all saddle, the same applications |
| zero mode | 68 | 31 "saddle", 37 "minimum" or "undecided": the sign of the SCF's leftover | 67 flat, 1 "minimum" (C₂: Davidson missed the root, as today) |

(The other two checks are F at a gate of 1e-2 and 1e-3, zero modes too, |λ₀| = 0.009 m: flat.)  Applications on the zero modes: 727 against 667 today.

**A weak true saddle is not hidden.**  The weakest found, water stretched to 1.37 × (λ = -1.3e-4 Ha), sits at 42 m; the next at 197 m and more.  On the
runs of §8.2 the worst block's [F,D] was 6e-10 to 5e-5.  A saddle weaker than m cannot be told from a zero mode at that convergence by ANY rule; a tighter gate shrinks m, and the verdict says so.
