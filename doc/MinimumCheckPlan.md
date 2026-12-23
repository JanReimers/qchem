# MinimumCheckPlan: a converged SCF point is checked to be a MINIMUM, and its external instabilities are named

Lane A, born 2026-12-20, UNDER EXECUTION.  The design and its argument are `doc/Records/MinimumCheckDesign.md` (read §1-§6 first); this file is
the steps.  OpenWork 3D row "A converged GDM / Ladder point is never checked to be a MINIMUM" points here.

## 0. The ruling

USER, 2026-12-20, verbatim: *"I agree with both of your recommendations for ruling 2.  THis sounds like a very useful feature. And giving user info
on External saddles is critically important for investigations of unknown structures.  We will need a Davidson eigen solver for other applications
as well."*

- **Scope (A), every kind, in order**: molecules ON by default (HF first, DFT as the kernel allows); solids behind an iterate-keyed screen whose gap
  level is a named calibration; atoms on the response door that now exists.
- **An internal saddle is STEPPED and the stage continues**; 2 kicks per stage is a named SAFETY cap (like NMaxIter), reported when it bites.
- **External saddles** (RHF → UHF, real → complex, a lower subgroup) are the step RIGHT AFTER the internal check, not a later item: the run WARNS and
  names the widened model, never substitutes (`doc/Pins.md` pin 31).
- **Davidson is a GENERAL lowest-eigenpair solver**, not private to the check.
- Stands as written (controller): the design's §4 kernel route with the FD-gradient alternative held in reserve, and pin 32a's rule "an unreliable
  verdict warns, never steps".

USER, 2026-12-20, second ruling, verbatim (the controller asked whether to add (1) λ_min at EVERY stage end, not only the final stage, and (2) an
opt-in per-iteration λ_min column for investigating stuck or crawling runs): *"Yes, add both.  This opt-in would one of the expert type flags."*

- **(1) Every stage end is checked and reported** (M3).  A saddle at an intermediate stage is flagged before the next stage carries it forward.
  PROPOSAL (lane A, the controller's lean): STEP only on the FINAL stage (M4) and WARN on the others -- the next stage re-examines the carried
  state under its own settings, and a kick there would spend a stage's work on a point the next stage may leave anyway.
- **(2) A per-iteration λ_min column is an EXPERT deck option**, never an env var, beside the trace-column toggles (`TraceColumns`, like the
  nearNull / nnW column), OFF by default (M3b).  It reports its cost per iteration in the ledger and warm-starts Davidson from the previous
  iteration's eigenvector.  Off convergence a negative λ_min is normal, so the column carries NO verdict.

## 1. Where the kernels stand after land128 (measured 2026-12-20)

A PBE0 molecule's INTERNAL check has every kernel it needs.  `MakeResponseKernel` on H₂O C1 builds HF_HT (J and K), `Vee_FitDunlap<double>`,
`tVxc_DFT<double>` (the ALDA part), the GGA term (both scalars) and `Mixed`'s Σ w·child.  Kernel vs FD of the Fock (`UTResponse`
`ResponseKernel.H2O_*_AnalyticEqualsFiniteDifference_*`, h = 1e-2), max relative:

| model | UnPol | Pol (↓ / ↑) |
|---|---|---|
| LDA  | 2.2e-12 | 2.3e-12 / 1.6e-12 |
| PBE  | 1.5e-12 | 1.3e-11 / 6.8e-12 |
| PBE0 | 2.0e-12 | 2.3e-11 / 8.7e-12 |

These gates sit at 1e-6, five orders above what they measure: step M2 tightens them to the atom gates' roundoff level (1e-9, the Kernel.C
derivation).  The design note's "blocker 2" (no `double` XC / fitted-Hartree response) is CLOSED.

STILL MISSING, all of it for the EXTERNAL check (step M5):

1. **Spin-polarising δD on an UnPol reference** (RHF → UHF, the triplet channel δD↑ = −δD↓): an UnPol run's terms linearise a spin-summed δD only.
   (A POLARIZED run at ζ = 0 already gives these roots through the internal check: M2 measured PySCF's triplet roots there.  The missing
   piece is the door on an UnPol run, which must not be turned into a Pol run to answer it.)
   HF: J cancels, K acts per spin.  DFT: the spin-resolved f_xc at ζ = 0 (the Pol kernels compute it already; an UnPol term has no door to it).
2. **Imaginary δD on a real block** (real → complex, δD = i·A with A antisymmetric): J and the local XC vanish on it (δρ = 0); only K acts.  The
   `double` terms take a real δD only.
3. **Cross-irrep δD** (a lower subgroup): OpenWork §2 row "Cross-irrep q = 0 linear response", items (1) and (5): transition J/K over cross-irrep
   pairs and the product selection rule.  Item (1) may be a new integral type on a protected BasisSet face: a design discussion with the user first.

None of the three is needed for the internal check, and none touches the `LASolver` hub.

## 2. The steps

Each step is one landing; each lists files, gates, and what it lands.

**M1 Davidson (general).** ✅ BUILT (lane A 2026-12-20, lane-a-mincheck): `SolveDavidson` with a GD+1 restart (Stathopoulos & Saad; a plain thick restart stalled on a 6-vector subspace), `Sign::Negative` rigorous at any step, `Sign::Positive` only once the lowest root has converged (a one-vector subspace at the smallest diagonal passes the inclusion test and proves nothing); `UTLASolver` `Davidson.*` 8/8; HubInterfaceAudit green, unchanged.  Plan as written:  New module `qchem.LASolver.Davidson` (`src/LASolver/Davidson.C`, bodies in `Imp/`), beside `qchem.LASolver.Krylov`: it
takes Krylov's `LinearOperator<T>` and a diagonal preconditioner, and returns the lowest k eigenpairs of a real-symmetric or Hermitian operator,
with residual bounds, an observer (the `KrylovParams` idiom) and a `Stop::Sign` mode (stop once the bound fixes the sign of λ_min).  It fails as an
Outcome (`DavidsonFailure`, with the residual reached).  **Not a hub change**: `qchem.LASolver.Krylov` is not re-exported by the `qchem.LASolver`
hub and is absent from `scripts/hub-interfaces.snapshot`, and the new module is a sibling, so `HubInterfaceAudit` stays green unchanged (checked
at landing; if it is not, the declaration diff goes to the controller first).  Gates (`UTLASolver`): random symmetric indefinite and Hermitian
matrices against the dense eigensolver (λ and the eigenvector to roundoff, the tolerance derived from n·eps·‖A‖), a degenerate lowest pair, the
sign mode stopping early on both sides of zero, a NaN operator failing as an Outcome.  Lands: the solver; no caller yet.

**M2 Orbital Hessian operator.** ✅ BUILT (lane A 2026-12-20): `qchem.Response.OrbitalHessian` (`OrbitalHessian<double>`, a `LinearOperator<double>`:
the energy is a real function of real rotation parameters, so a complex block will be (Re κ, Im κ), built with M6) and
`Reference::OrbitalRotations()` (the pairs, their metric w_b g (f_i − f_a) and gaps).  MEASURED on H₂O/dzvp (`UTResponse` `OrbitalHessian.*`):
HF singlet roots 0.3693164669 / 0.4263282109 / 0.4590934593 = PySCF's A + B to 2e-9 (PySCF's `rhf_internal` prints 4×); the POLARIZED
singlet's lowest roots are PySCF's TRIPLET (RHF → UHF) ones, 0.2894758985 / 0.3213904394 (4e-9, 2e-8; `rhf_external` prints them as is), so
an unrestricted run's internal check already sees the spin-polarising direction; PBE0 0.3297603968 = PySCF to 1.2e-6 relative (the mesh and
fit); the dense H symmetric to ≤ 6e-15 of max|H| (pin 32a on the whole space, HF and PBE0); E″(0) by a 5-point FD of the exact-rotation
energy = 2 yᵀHy to 6e-9 (soft) / 2e-10 (random) on HF and 4e-10 / 3e-10 on PBE0 (F = dE/dD, not only K = ∂F/∂D); the molecular kernel
gates tightened 1e-6 → 1e-9.  Oracle: `scripts/m2_h2o_orbital_hessian.py`.  Plan as written:  `Response::OrbitalHessian<T>` (`src/Response/`): a `LinearOperator<T>` on κ (occupied → virtual per block and
spin), (Hκ)_ai = (ε_a − ε_i) κ_ai + [C_a† K(δD(κ)) C_i], from `Reference`, `OrbitalFrame` and the `ResponseKernel`; its diagonal is the
preconditioner; it reports the projected asymmetry ‖P(H − H†)P‖ / |λ| (design §2, pin 32a).  Gates: (a) λ_min of H₂O HF and PBE0 at the converged
answer equal to PySCF's internal stability eigenvalue (`mf.stability()`, an independent route, pin 10); (b) Hv equal to the FD of the energy's
orbital gradient along v (this checks F = dE/dD per term, pin 32a, not only K = ∂F/∂D); (c) the molecular kernel gates tightened from 1e-6 to 1e-9.
Lands: the operator, a property any caller can use.

**M3 The internal check, WARN only (the instrument).** ✅ BUILT (lane A 2026-12-20, lane-a-m3): `qchem.MinimumCheckPolicy` (`JudgeMinimum` on any
operator, `CheckMinimum` on the orbital Hessian, one `policy` row: minimum = Choose, saddle / unreliable / undecided = Warn, naming the rotations NOT
checked), the `CheckMinimum` hook after EVERY stage end (second ruling (1); Converge's schedule, a single Converge, a molecule's Restart; the row sits in the stage's `stages` row), `RunOptions::minimumCheck` (deck
`minimumCheck`; unstated = molecule ON, atom / solid file "not checked" only when stated true).  A term with no response kernel files "not checked"
(the kernel's throw is caught there; a `MissingResponse` query beside `MissingGradients` would replace the catch, a hub question).  MEASURED: 4-8
Hessian applications, 0.02 s on H₂O PBE0 (1% of its SCF).  Gates: the seed-rung saddle CONVERGED under a 1e-4 [F,D] gate (18 iterations, E
−75.2123728962; at 3e-5 the walk escapes to the DIIS answer in 57) is reported SADDLE, λ_min −0.434, soft rotation 4 → 5 (its LUMO lies below its
HOMO), proven at the first application; H₂O HF / PBE0 report MINIMUM with PySCF's λ_min (1e-6 / 1e-5); `minimumCheck` false files no row; a
Restart is checked once; a two-stage schedule (the saddle-stopping Ladder, then DIIS) files a SADDLE row at stage 0 and a MINIMUM at stage 1; `UTCalculation` `MinimumCheck.*` gives the verdict on model operators (the UNRELIABLE case is a symmetric matrix plus an
antisymmetric part ~ 0.4 |λ_min|).  DEVIATION: no vendored state -- the 18-iteration producer is cheaper than a restore, and main's own trajectory
converges on the saddle once the gate is loose (the vendored state was planned when only the reverted line search converged it).  FINDING for M5:
under imposed C2v the same Ladder converges to the same E as a within-symmetry MINIMUM (λ_min +0.472, 28 rotations), so the saddle's descent
direction mixes irreps: the external check's first gate.  Plan as written:  In `tCalculation::Converge`, after the FINAL stage converges, before `LeaveStage`
(design §4): a policy `MinimumCheck`, molecules ON by default, filing its row under `policy` (design §5: decided / readings / why); an unreliable
verdict (asymmetry comparable to |λ|) warns.  The saddle state from the H₂O seed rung (E = −75.2124 Ha) is VENDORED in `decks/states/`, its cold
producer gated nightly; the check runs on it at a fixed D (the "saved converged states" rule).  Gates: the vendored saddle is reported SADDLE with
its i → a character; H₂O HF / PBE0 at the DIIS answer reported minimum with λ_min = PySCF's; a synthetic non-Hessian kernel reported UNRELIABLE.
Second ruling (1): EVERY stage end is checked (an intermediate saddle warns; only the final stage steps, M4).  Lands: every molecular run reports whether it stopped on a minimum.  Runs AFTER the NaN-sweep Calculation batch, which touches `src/Calculation/tests`.

**M3b The per-iteration λ_min column (expert; second ruling (2)).** ✅ BUILT (lane A, 2026-12-22, lane-a-m3b).  Deck `lambdaMinColumn: true`
(top level, beside `minimumCheck`; `RunOptions::lambdaMinColumn`), a molecule's; an atom and a solid REFUSE it (ForeignOption, naming M7 / M6).
The facade hands the iterator a probe (`SetLambdaMinTrace`, a `TraceColumns` member beside `nearNull`; `SCFIterator` is not a hub); each row
rebuilds the kernel at the iterate's D_out, the iterate's orbital Hessian, and Davidson's lowest root at residual 1e-3 (≤ 20 applications;
past that the last Ritz value prints with '~'), warm-started from the previous row's Ritz vector plus a 0.1 fixed-seed random part (the M5
sector lesson).  A Hamiltonian with a term lacking a kernel files a `LambdaMinColumn` WARN row and runs without the column.  Measured, H₂O
HF dzvp, the seed-rung Ladder at MinFD 1e-5: NEGATIVE on every row of the saddle stage (−0.443 from row 8; at the converged saddle
−0.4428333, below the M3 check's Sign-stop Ritz bound −0.43367), POSITIVE on every row of the stepped stage, 0.369325 at the answer (PySCF
0.3693164687); 41 rows at 2.3 ms each (HF).  PBE0 H₂O: 7 rows at 28 ms, last row within 1e-4 of PySCF's 0.3297608074; the energy
unchanged to 1e-10.  Gates: ITMain `DZVP_H2O.HF_Ladder_TheLambdaMinColumn*`, `DZVP_H2O.TheLambdaMinColumnReadsAPBE0Run`; UTCalculation
`Deck.TheLambdaMinColumnIsAnExpertKeyOffByDefaultThatRoundTrips`, `AtomSetup.TheLambdaMinColumnIsRefused`.  Found on the way: a molecule's
record never wrote a stated `minimumCheck` (a stated false reloaded ON); fixed with the new key.  Not re-measured: the plan's "[F,D] starts
to RISE" picture at the DEFAULT gate (the G7 walk that leaves the saddle by roundoff).  The original spec, for the record:  `TraceColumns::lambdaMin` (deck: the trace-column block beside
`nearNull`), off by default.  Each iteration: the orbital Hessian of the iterate (its orbitals, its D; the kernel rebuilt at D, since the
linearisation point moves), Davidson with `Stop::Converged` at a loose residual, started from the previous iteration's Ritz vector, so a quiet run
costs ~1-2 applications per row.  The column prints λ_min, nothing else: off convergence a negative value is normal (a GDM walk crosses negative
curvature), so no verdict, no policy row.  The ledger bucket "scf: λ_min column" says what it cost.  Gates: on the seed-rung Ladder the column goes
NEGATIVE where [F,D] starts to RISE (OpenWork G7: row ~16 onwards) and positive at the DIIS answer; off, no column and no cost.  ⚠ Touches
`SCFIterator.C`'s trace (the facade states the column; the iterator lays it out), so it is sequenced with lane H's row-381 edit there; and the
iterator must be handed the kernel factory by the facade (no hub change: `SCFIterator` is not protected).

**M4 Step and continue.** ✅ BUILT (lane A, 2026-12-20, lane-a-m4 edf6597d7; the facade half, its GDM line-search half still open).
Measured, H₂O HF dzvp, the seed-rung saddle converged at MinFD 1e-4: λ_min −0.434 along HOMO → LUMO (4 → 5); ONE kick, the line search
doubling from t = 0.1 to the first rise at 3.2 and taking the parabola's vertex t = 2.21 (π/√2 = 2.22, the HOMO ↔ LUMO swap at weight 2),
E −75.2124 → −75.8159 on the line; re-converged in 22 iterations to −76.0229031956 (the 1e-4 gate) and checked a MINIMUM.  No iterator face
was needed: the rotated density re-enters as a WorkingDensity start (`Response::MakeRotatedDensity`, the exact rotation per block, gated
against the M2 route to roundoff).  Steps only on the FINAL stage (the second ruling's proposal); policy rows `MinimumCheckStep` and the 2-kick
cap.  Deviations: no vendored saddle (the 18-iteration producer is the gate); the rung-entered test asserts a final MINIMUM but at its
default gate roundoff still leaves the saddle before the check runs, so it measures the check, not the step.  Unexercised: the cap and the
"no trial lowered E" branch (no case reaches them yet).  REMAINS: the GDM line-search extension (lane-a-gdmspin 6064cdaa9), after lane H's
row-381 part 1 lands in SCFIterator.C.

The step as planned: on an internal saddle: rotate the orbitals by exp(θv), θ from a 2-3 point energy line search, and run the stage again from
the rotated density.  First try: re-enter as a `SeedRole::WorkingDensity` seed (no new face; a restored idempotent D keeps the GDM rung).  If that
loses the orbitals GDM needs, add one iterator face "continue from these orbitals" (SCFIterator is not a protected hub).  The 2-kick cap is a named
safety cap, reported when it bites.  Gates: from the vendored saddle the run reaches −76.0229 Ha with one kick; `DZVP_H2O.HF_Ladder_ARungEntered…`
is RESTATED as "a rung entered at the seed ends at a MINIMUM, the DIIS answer" (the check carries it, not roundoff); the GDM line-search extension
(reverted on lane-a-gdmspin 6064cdaa9) comes back on top, its 18-test iteration savings re-measured.

**M5 External instabilities, WARN.**  (a) on HF ✅ BUILT (lane A 2026-12-21, lane-a-m5): `Response::RotationKind::SpinPolarising` on
`OrbitalHessian` (κ↑ = −κ↓ on an UnPolarized reference, the derivation at the enum) through a new spin-resolved door on `OrbitalFrame`
(`ToAO(up, dn, rule)`, `ToMO(dF, spin)`): it hands the kernel a δD of a Polarized run's SHAPE on the UnPol run's own blocks, so the
kernel's spin loop and the HF term's per-channel exchange (Scale −1 per spin, Coulomb on the zero total) answer it with NO term or hub
change; `policy::CheckExternalSpin` + row `MinimumCheckExternal` (STABLE = choose / UNSTABLE toward "Polarized (UHF / UKS)" = warn, never
substituted), run after an internal MINIMUM on an UnPol molecule.  MEASURED vs PySCF (`scripts/m5_external_stability.py`): H₂O HF triplet
0.2894758985 (4e-9; the dense operator's four lowest to 1e-7, symmetric to roundoff); H₂ dzvp R 1.4 STABLE +0.26889, R 2.5 UNSTABLE (Ritz
−1.04e-2, an upper bound on PySCF's −0.05274: the Sign stop), R 4.0 UNSTABLE (PySCF −0.25887).  DFT (BUILT 2026-12-22, lane A, lane-a-m5a-dft): an UnPol XC term
answers a spin-resolved δ by sampling it per channel against its kernel arrays, which were already the spin-resolved f^{σσ'} at ζ = 0 (every
LDA functional answers GetFxc per channel pair; Libxc_GGA's kernel is always libxc's polarized fxc), so the external row runs for DFT too.
MEASURED vs PySCF's triplet matrix (dense operator, symmetric to 1e-16): H₂O dzvp LDA 0.2628503357 (PySCF 0.2628506665), PBE 0.2566173118
(0.2566183479), PBE0 0.2723077993 (0.2723085136), all ≤ 4e-6 relative, the mesh / fit level of the internal gates; Ne LDA's UnPol external
λ_min equals the Polarized run's internal one to 3e-8 (0.520399722).  REMAINS: (b) needs an ANTI-HERMITIAN real transition density (the real q = 0 path is Hermitian
by construction: `OrbitalFrame::ToAO` throws, `AO_TransitionDensity` builds an hmat_t leaf), giving K only and zero from every projection
face -- ChargeDensity work (an OpenWork §3D row; a face on the protected ChargeDensity hub would be a design discussion with the user first), its WIP diff (option B-shaped, SUPERSEDED by the ruling: see `doc/Records/MinimumCheckRealComplex.md`), oracle H₂O HF 0.3374968605 / PBE0
0.3041191661.  FOUND AND FIXED here: Davidson from the smallest-gap start vector MISSED the triplet's third root (its eigenvector has no
component in that start space under a symmetry the C1 run does not impose; it found roots 1, 2, 4), and the same blind spot could hide
λ_min itself -- a false MINIMUM / STABLE.  A random vector BESIDE the unit vector does not cure it: the unit vector can be an exact
eigenvector, whose zero residual meets the Sign stop at once.  `JudgeMinimum` (M3 and M5 alike) now starts from ONE vector, the
smallest-gap unit vector plus a fixed-seed random part of norm 0.3 (a component in every sector, off every exact eigenvector, the
smallest gap still dominant so M4's soft direction stays resolved: the seed-rung saddle's HOMO → LUMO share stays > 0.9).  Gate:
`UTCalculation` `MinimumCheck.ALowerRootInASectorTheSmallestGapDoesNotReachIsStillFound` (a block-diagonal operator whose negative root
sits in the block the smallest diagonal does not reach: MINIMUM before, SADDLE now).  Plan as written:  The same Davidson on a widened δD, never substituting.  In order:
- (a) RHF → UHF (missing piece 1): the triplet operator; on λ < 0 the row says "a lower energy exists as Polarized (UHF/UKS)".  Gates: stretched H₂
  RHF (unstable past ~2.3 bohr) and N₂ / H₂O at equilibrium (stable), each against PySCF `stability(external=True)`.
- (b) real → complex (missing piece 2): K-only on imaginary δD.  Gates: a known real → complex case against PySCF's complex-RHF stability (the
  case is picked from the literature at the step; a planar ring with a small gap is the usual one).
  - ⏸ **R2-R7 PARKED (user 2026-12-22; restart at R2, ~6-7 days): the design note, the stepped plan, the R2 antisymmetric-exchange
    finding and the per-family estimates are banked in `doc/Records/MinimumCheckRealComplex.md`.**
  - ✅ **R1 BUILT (lane A 2026-12-22, lane-a-m5b; user ruling "A: complex δD", stepped plan R1-R7 in
    `doc/Records/MinimumCheckRealComplex.md` §2)**: STABLE BY CONSTRUCTION where no term sees an imaginary δD.  An imaginary rotation's δD is antisymmetric and
    carries no density (ρ, ∇ρ, τ see only D's symmetric part in a real basis), so with no exact exchange and no +U the real → complex
    Hessian IS the gap diagonal and λ_min = the smallest gap over the rotations.  `CheckAndReportRealBlocks` then files a
    MinimumCheckExternal row toward "complex orbitals": STABLE BY CONSTRUCTION (choose) only for a smallest gap > 0; a gap at or below zero
    (a degenerate frontier, a held or non-aufbau fill) is NOT claimed (warn: the internal check's business).  HF, a hybrid (and +U, a
    solid's) keep the internal row's scope saying real → complex is not checked; R2-R7 build that response.  Molecule and atom only (the
    real-block kinds); a solid's real TRIM blocks are R5's question.  Gates: `UTCalculation`
    `MinimumCheck.ComplexStabilityByConstructionNeedsAPositiveSmallestGap` (the row at gap 0.3 / 0 / −0.01 / none);
    `SL_Ne.LDA_TheMinimumCheckFindsAMinimum` (smallest gap 0.52263 Ha, 2p → 3p, beside the internal λ_min 0.52370: the kernel barely
    moves Ne's soft pair); `DZVP_H2O.PBE_RealToComplexIsStableByConstruction` (0.28517 Ha, within an irrep); `SL_Ne` HF keeps one
    external row and the not-checked scope.  No hub face, no number moves.
- (c) a lower subgroup (missing piece 3): after OpenWork §2's cross-irrep row clears its hub question.  The row names the subgroup and irrep.
Each verdict carries the asymmetry reading, and an unreliable one says so.  Lands: the "broken-symmetry probe" of CLAUDE.md priority 1, for molecules.

**M6 Solids behind a screen.**  The same check on the GPW / PW q = 0 kernel (both block scalars exist).  Screen on the converged iterate only: the
smallest gap min(ε_a − ε_i) below `MinimumCheckGapLevel` (a named calibration with its measurement record, beside `CoulombRoutePolicy`), or a held
degenerate frontier (the `DegenerateIntegerFill` pattern); a skip is reported with the screen's reading.  Smeared runs (kT > 0): the Hessian there is
the free energy's and includes occupation response, so the first scope SKIPS them and says so.  Gates: Si Γ checked minimum; a vendored
held-frontier state checked; the skip row on a wide-gap solid.
- ✅ **BUILT (lane A 2026-12-22, lane-a-m6), WARN only, a STATED check only** (controller ruling 2026-12-22, option (B)).
  - `OrbitalHessian<dcmplx>`: two real parameters per pair (Re κ, Im κ).  Gates (UTResponse, `OrbitalHessian.GPW_Si_{Γ,k311}_ComplexBlocksAreTheEnergysSecondDerivative`):
    symmetric to 4e-16; 2yᵀHy = the 5-point FD of E along the soft direction to 5e-10 (Γ) / 4e-9 (k311), and along a random one to 2e-8 / 2e-7.
  - Setup: a stated `minimumCheck` makes every Bloch block complex (policy `Ansatz`): the response face is complex-only.  An UNSTATED
    solid keeps its real TRIM blocks and is NOT checked; it files `MinimumCheckSolid` saying so and why.  Whether solids default to
    checked is the user's decision; the real-block response sibling is OpenWork row (C).
  - `SolidCalculation::CheckMinimum` checks the q = 0 rotations of each Bloch block.  It is behind `ScreenMinimumCheck`
    (`kMinimumCheckGapLevel` 0.25 Ha, PROVISIONAL), and a held frontier is checked at any gap.  It does not check a smeared stage, a
    stage with a missing kernel, or real blocks it meets; each of those files a not-checked row.
  - Calibration (record at the declaration): Si Γ L = gap − λ = −0.005 Ha, Si k222 −0.003, NaF Γ −0.64.  No measured solid lowers its
    soft pair, so the level checks every case measured.  On Si Γ the check costs about twice the SCF.
  - NOT DONE: the vendored held-frontier gate.  No held-frontier solid state is vendored; the screen's held branch is unit-tested only.
    Re-set the level from the first solid with L > 0.

**M7 Atoms.**  The atom door `AtomCalculation::MakeResponseReference / Frame / Kernel` (lane-a-atomresp, Ne HF / LDA kernel = FD to 1e-9) gives the
within-l internal check now; cross-l rotations are a lower symmetry (M5 (c)'s machinery, the angular atom mesh of the §2 row).  An atom GGA is
refused at setup, so atoms check HF and LDA.  Gates: Ne HF / LDA minimum; a held open shell (B 2p¹) whose stated fill is a saddle reported as one.
- ✅ **BUILT (lane A 2026-12-22, lane-a-m7), ON by default as the molecule's** (controller: "no odd man out across kinds").  The molecule's
  internal + external check and its M4 line search are now ONE pair of policy functions (`CheckAndReportRealBlocks`,
  `SearchAlongSoftDirection`), called by both kinds.  The atom steps off an internal saddle like the molecule (2-kick cap): the rotated
  density is handed to the next stage as a working density (`itsCarried`, the pilot's carry path).
  - A Dirac (four-component) state is a MINIMAX, so it is not checked, and its row says why.
  - Gates (ITMain): `SL_Ne.…` λ 0.76062 and RHF→UHF stable 0.67357; `SL_Ne.LDA_…` λ 0.52370, external not checked (UnPol XC);
    `SL_B.Pol_TheHeldPartialFillIsAMinimumWithinItsBlocks` λ 0.22664; `SLRKB_B.DHF_…` not checked.
  - THE B 2p¹ GATE IS RESTATED: within its l blocks a held open shell is a MINIMUM, because each block fills aufbau and the kernel does not
    beat the 2p → 3p gap.  The choice among p orbitals is a lower-symmetry (cross-m / cross-l) rotation: M5 (c).  So no atom saddle is
    reachable by the within-block check on these cases.  So the atom's STEP path is DRIVEN by a test instead
    (`MinimumCheck.Ne_HF_AtomStepHandsTheRotatedDensityToTheNextStage`, UTResponse).  From one core-guess iteration (|g| 8.0) it hands
    `StepOffSaddle` the measured downhill direction.  The step row shows a lower E, the handed density re-converges to the cold tight
    answer (−128.547070397, same to 1e-9), and the check then reads a minimum.  The user's follow-up (the saddle may show at a 1/3-per-p_m
    fill, an OCCUPATION move) is OpenWork's M8 proposal row.
  - Cost vs the SCF: Ne HF 0.3×, Ne LDA / B 0.07×, Kr HF 0.07×, Xe HF 0.2× (54 Hessian applications).

## 3. Sequencing against other work

- The NaN-sweep's deferred batches (CleanCode D-NAN-SWALLOW-GATE) run when the controller signals each: Calculation after land129, BasisSet/Gaussian
  after lane S's threading branch.  M1 and M2 touch only `src/LASolver` and `src/Response`, so they proceed meanwhile; M3 waits for the Calculation batch.
- If M3 or M4 touches SCFIterator's convergence test, lane B is asked first.
- lane-a-gdmspin (parked on the gdm_trace cloud run) stays parked; its line-search extension re-lands in M4.
