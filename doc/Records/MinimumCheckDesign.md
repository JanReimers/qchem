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
