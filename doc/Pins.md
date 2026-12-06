# Durable pins — invariants worth knowing before you touch the code

Each pin is here because ignoring it produced a wrong number, a wrong interface, or a retracted verdict at
least once.  They are the project's current best understanding, not scripture: everything is open to debate,
and if one looks wrong, say so and change it rather than working around it.  Pin numbers are cited from
code, docs and memory, so they are stable; a pin that was folded into another stays as a one-line pointer.

**Three files, three questions.**  `CLAUDE.md`: how do I work here (conventions, build/test, tool paths, the
doc system).  This file: what must the code obey (physics, numerics, design invariants; one short section
each, pointing at the record that earned it).  A RECORD in `doc/`: why is it this way (evidence, rejected
alternatives).

---

## 1. No cut in r space

> "THERE IS NO CUT in r space, Gibbs ringing is like a wrecking ball." (user, 2026-07-16)

A real-space lattice sum is an ε-converged series for a FIXED operator.  Magnitude screening is the only
truncation, and a radius must not appear as a parameter, member or concept in any interface.

- A truncation radius gives a DIFFERENT operator, not "the operator to ε": a sharp cut is a step function
  in r, its transform rings, and the ringing lands on everything downstream.  Measured: an Rcut=2a NaF
  metric lost 2.25 e per mid-slosh loading.
- A radius is never a conditioning crutch; that job belongs to the basis or to rank reduction.
- The G direction does have a cut (Ecut), but a different kind: a projection onto a finite auxiliary
  subspace, which is variational, exponentially controlled and systematically improvable.  What is banned
  is the real-space cut and its Gibbs ringing.
- End state: one knob per direction — ε in r, Ecut in G.

## 2. Densities, Hartree and Vxc are always fits (grid × fit basis)

For software consistency, every DFT route to the charge density, the Hartree term and Vxc goes through the
fitting framework, even when the fit is trivially exact.  Examples: plane-wave orbitals with a plane-wave ρ
(Parseval makes the fit exact), a fit basis with unit metric, or a trivial projection ⟨ab|fit⟩ — all are
still "a fit".  A quadrature grid is a fit whose basis is (finite-element) delta functions, so a Becke mesh
is {Becke mesh} × {delta basis} and the uniform route is {uniform raster} × {plane waves}.  Both fit the
same \f$v_{xc}\f$, which is what makes one scoreboard legitimate.

Interface consequences (formerly pin 6): PW fitting must look identical to molecular fitting at interface
level.  No "Fourier" in an abstract face.  Any fit/aux basis comes from the orbital basis via
`Create{CD,Vxc}FitBasisSet(...)`; the factory is the seam even when it is trivial, so inlining the trivial
G-space fit was rejected.  Do not assume `orbital == fit`.

## 3. Fit quality is grid-convergence of ρ, never \f$\Delta E_{total}\f$

The fit is non-variational, so a total-energy difference does not bound its error and can flatter it.
Score a fit by the convergence of ρ (or of the operator actually diagonalised,
\f$\max|\Delta V_{xc}(i,j)|\f$) against a fine reference in the same family.

## 4. Report an integrated observable, not a point sample of a field

(user, 2026-08-19.)  MnO's \f$m_{stag}\f$ sampled at one point 0.7 bohr along +x is a spin density, not a
moment; it was never derived, and its direction-dependence is the d-occupation confounder.  Use it only as a
collapse detector.  A frozen-density point probe also understates the self-consistent shift on a metal,
because grid error feeds back through the density, the Fermi level and the occupations.

## 5. Spin-polarized is the native formulation

Unpolarized is the \f$\zeta=0\f$ collapse, not the base case.  New terms are written spin-native
(`FittedVxcPol` / `FittedVcorrPol`); this governs GGA, +U and non-collinear work to come.

## 6. (folded into 2)

## 7. Ill-conditioning is a basis problem — read `[basis trim]`

Ill-conditioning is not a solver bug.  "LASolver" symptoms have been basis conditioning every time.
`valgen` readily produces valence bases with diffuse functions; put those in a unit cell at ordinary bond
lengths and S(k) becomes ill-conditioned.  **Always read the `[basis trim]` output and take it seriously.**
Use well-conditioned bases for SCF (accuracy levels Low/Medium/High; the old N3/N5 pools were test-only and
are gone).  This is where the project has lost the most time.  Two related rules:

- **Auto-trimming is a vet-stage, symmetry-equivariant, whole-orbit decision on S** (user, 2026-08-14/15/26,
  formerly pin 22).  (a) It happens before anything downstream is built (grid ladder, collocation task
  lists, KB projections follow the surviving functions).  (b) The rank decision is a property of S, made
  once, not per spin channel.  (c) Drop whole orbits under the (magnetic) space group, never single AOs:
  per-function pivoting breaks symmetry-tied pivots by numerical noise (runs 58–60 dropped O₁'s p(0.18) but
  O₂'s s(0.15)), and a partial orbit is a symmetry-broken basis.  Report the decision as species / shell /
  exponent, not bare indices.  Two things make it harder than it looks, and unit tests should cover both:
  under Cartesian d/f a shell is not pure l (s inside d, p inside f), and the rank depends on lattice
  spacing, so a trim validated on one cell says nothing about a denser one.
- **The ortho-time path has two behaviours: work, or fail with enough information to fix the BASIS** — never
  a silent third that edits the span.  Today `LASolverCholeskyPivoted` drops and prints a bare index
  ("dropped AO index 47") from a layer that knows nothing about shells.  The proposed cure is an exception
  carrying indices and pivots, caught by the layer that owns the basis (`throw` is this tree's marker).
  Open work: the vet-stage trim itself (`doc/OpenWork.md`).  Record: `OpenWork_History4.md` "Continuous — CLEANUP".
- **Pivoted Cholesky where D is PSD; a failing Cholesky is the canary** (user, 2026-08-20, formerly pin 21).
  Factor density matrices by pivoted Cholesky rather than a trimmed eigendecomposition, but only where the
  factor is not inverted (where it is only multiplied, eigen is fine).  D is PSD here only because no mixer
  extrapolates D (`LinearMixer` is convex, Pulay/Broyden act on \f$\tilde\rho\f$) — a property of today's
  mixers, not a theorem; density-space Pulay, α>1 or MP/cold smearing would break it.  So a failing
  Cholesky means D left the cone: make it loud and route to the eigen split.  PSD tests need a relative
  floor, since an eigensolver always returns O(ε·λmax) negatives.

## 8. One scheme for periodic lattice matrices

GPW builds its lattice matrices from complete-Bloch analytic single sums (scheme A, correct as
\f$R_{cut}\to\infty\f$).  The alternative, truncated-Bloch collocation Gram matrices (scheme B, always PSD),
is a different operator.  Mixing them (scheme-B overlap with scheme-A kinetic) gave \f$E_{kin}=-300\f$.  Take
all matrices of one calculation from one scheme.  (Kept as a one-line historical guard; drop it if scheme B
is gone from the tree.)

## 9. Change a basis interface only for a new integral type

Correctness first, then efficiency, then end-user convenience, then developer convenience, then readability.
(Pseudopotential-smoothness and GAPW remarks that lived here were history; GAPW is out of scope.)

## 10. Two kinds of energy pin — say which, and cite the reference

An energy pin in a test is one of two things, and the comment should say which:
1. **Absolute**: compared to an independent oracle.  Give the reference (literature, or an in-house
   CP2K/QE/ABINIT run with its deck).
2. **Relative ("did E move")**: compared to the previous commit's converged value, with no `Converged()` guard.

A relative pin that moves is re-judged against an independent route and never merely refreshed (KP-0 was
re-pinned −7.45137 → −7.45294 only after the band-folding-equivalent Γ supercell agreed;
`doc/Records/TestSuitePlan.md` §2).  Energy anchors can go stale; a failing charge, count or weight sum is
physics and cannot (user, 2026-09-09).

## 11. Caching: static things in the DB cache, per-iteration things in an explicit phase

Caching trades RAM for runtime.  Cache only quantities that are static across SCF iterations (integrals
keyed by geometry and basis), and use the existing framework: `src/BasisSet/Internal/{DB_Cache,Cache2,Cache3,Cache4}.C`.

The one known exception is the \f$H_{ij}\f$ matrices, which the Fock pass builds and the energy pass reuses
(`tDynamic_HT_Imp::itsCache`).  `DB_Cache` is not the home for them: it never evicts and is built for
sharing across runs, while \f$H_{ij}\f$ turns over every iteration, so twenty iterations would leave twenty
generations in it.  Ask what a cache evicts before asking what it keys on.  The intended fix is a
per-iteration scope that owns those matrices and dies with the iteration (`CleanupHistory3.md` R1.0h).
I know of no other exception; if you add one, say why at the declaration.

Underlying lesson (user, 2026-09-08, the `UseChargeDensity` post-mortem): replacing an explicit "here is the
density, prepare yourself" call with automatic per-object freshness guards produced bugs (a memo believing
it was fresh; `itsRho`/`itsXCMix` aliasing that made α=0.25 and α=1.0 bit-identical) and blocked threading
the per-block loop (write-on-first-touch).  When work must happen once per density, iteration or geometry,
give it a named phase rather than hiding it in call order.

## 12. The code computes physics numbers; the user supplies scope (provisional)

A number the physics determines should never be a user dial.  The origin: an early DFT+U asked the user for
U, which would stall a new student for weeks.  The answer is that the code learns to compute U (and J, V)
self-consistently; this is hard, but the know-how accumulates in the code.  What the user still supplies is
SCOPE: (1) which atoms/shells get a correction, (2) which energy window defines the correlated subspace.
That is still a real decision, but a much smaller one.  See pin 23.

Boundary between compiled code and the (planned) GUI agent, as a working proposal rather than a ruling:
- Code owns anything deterministic and reproducible that a test can pin: computing U, mixing parameters,
  convergence decisions.
- The agent/user owns choices that depend on scientific intent.
- For scope choices the code should still *surface the evidence* as structured output (candidate windows
  from a DOS minimum or a projected-character gap, candidate sites by projected d/f weight, each with its
  reason), so the agent and the GUI both consume one API and a recommendation is reproducible.  The code
  recommends; the user confirms.

## 13. A symmetry op acts on grid indices as \f$DUD^{-1}\f$, not as \f$U\f$

A grid point is \f$k=(i+s)/N\f$ componentwise, so an op \f$U\f$ acts on the index lattice by
\f$M=DUD^{-1}\f$ with \f$D=\mathrm{diag}(N)\f$ (\f$i' = M(i+s)-s\f$).  \f$M=U\f$ only on an isotropic mesh,
which is why applying \f$U\f$ to indices works on every \f$n\times n\times n\f$ mesh and silently fails on
\f$2\times1\times1\f$.  A mod-N wrap does not validate a map: reducing a stray image into \f$[0,N)\f$ always
yields some grid point.  Test the OP once: \f$M\f$ must be integral (then it is unimodular, so a
permutation), and \f$(M-I)s\f$ integral for a shifted mesh.  An op failing either is not a symmetry of
that mesh and must be dropped whole.  Cost: IBZ stars overlapped on Si \f$2\times1\times1\f$,
\f$\Sigma w=1.5\f$, 12 electrons in an 8-electron cell (KP-0; `OpenWork_History3.md`).  Still open: the
group that symmetrizes ρ must be intersected with the mesh symmetries (`OOD-SOLID-Cleanup.md` R1.0r).

## 14. Libraries follow the basis FAMILY, modules carry the symmetry GROUP

`BasisSet = ⊕_irreps IrrepBasisSet`, each carrying one irrep label of G, the Hamiltonian's symmetry group.
Three orthogonal axes: **G** (block labels, `qcSymmetry`), **family** (Gaussian, Slater, BSpline, PW, delta;
this is the integral engine), **construction** (subduce or induce; derived).  A library is an engine (its
integrals factorise over the family, so `UnitCell` inside the Gaussian engine is legitimate); a module
carries the G (`…Gaussian.Point.*` vs `…Gaussian.Lattice.*`), enforced by `scripts/audit-basisset-gtags`
(no `.Point.` module imports `qchem.UnitCell` or `qchem.Symmetry.Lattice_3D.*`).  Spin is a factor of G until
a double group dissolves it, so Pol/UnPol is an imposed subgroup (V1.37), not a type.  Cost: the tree was
cut on the wrong axis and V1.33 re-cut it in eleven commits.  Record: `BasisSetTaxonomyPlan.md` §1.

## 15. Smearing needs kT above the frontier splitting; GDM as built is fixed-occupation

(a) kT must exceed the frontier splitting or the occupations slosh instead of converging (NaF: 1e-2
converges, 1e-3 does not).  (b) The GDM minimiser diverges under smearing, because its direction is the
fixed-occupation \f$[F,D]\f$ and not the free-energy gradient.  So smeared runs use the fixed-point stage
(DIIS/Kerker/Pulay) and GDM polishes only at kT=0 until it has a smearing-aware direction.  This is a limit of
our parameterisation, not of the method (CP2K's OT has the same axis scaffolded): do not conflate
hold-the-block with don't-smear.  Records: `GPWPlan1.md` (2026-07-26), `SCFStrategyPlan.md`.

## 16. Match basis spans before comparing to an oracle

MnO with Cartesian d (s-contaminants): FM 40 mHa below AFM.  Same cell with spherical d: AFM 45.5 mHa below
FM.  No code bug, only the span.  The extra s-like functions let the density dodge the l=0 KB projectors,
which the oracle's spherical basis cannot do, and an earlier "8 mHa agreement" with CP2K was compensation
between contaminants and diffuse functions.  So: match both spans exponent-for-exponent before comparing
energies (`valence_lowq_sph` v2 is the CP2K transcription), and don't use a Cartesian-d basis for a d-metal
ordering question.  Record: `SphericalLatticePlan.md` I0–I2.

## 17. A class reports contemporaneously with its own activity

`CurrentReport` is a global sink; each class emits when it does the thing, so console order is execution
order.  An `Emit*()` method on an abstract face, or a reporter that pulls state out of objects afterward,
is the defect (user, 2026-09-11; V1.5 deleted the `Emit*()` faces).  Corollary: a printed trace number is
either physics or a gate the run consumes; printing \f$\alpha_{eff}\f$ implied it was used, so it was
deleted (user, 2026-09-13).  Records: `RunReportPlan.md`, `CleanupHistory3.md` V1.5.

## 18. A separately damped XC feed destroys Kerker's mode selectivity

Four collapsed MnO states (−45.5, −46.3, −56.4, −38.5 vs the converged −61.403) had one cause, a monotone
dose-response in \f$E_{ee}\f$ (13.5 → 29.0 → 35.1): giving \f$V_{xc}\f$ a density damped by a flat
\f$\alpha_{eff}\f$ un-damps the low-G charge mode 2.4× and barely touches the AFM mode.  Kerker's low-G
charge-slosh damping is what holds the AFM basin; the moment collapse follows from the charge runaway and
is not a spin effect.  So the XC feed is never a second, independently damped copy of the density.  The
ρ≥0 goal survives (the DM route gives 0 negative points against 15% for the fitted ρ̃) via the cusp
deficit \f$\rho_{XC}=\tilde\rho_{mix}+(\rho[D]-\tilde\rho_{fit})\f$, with no \f$\alpha_{eff}\f$ to choose (N4,
still to be measured; pin 28 makes it the RULE on a field mixer).  Also: \f$\tilde\rho_{mix}\f$ and \f$\rho[D]\f$ have different fixed points (ρ̃ is a
fit projection; NaF 139 μHa), so "at convergence they agree" is false, and \f$E_{ee}\f$ is a
validated charge-slosh detector (T3).  Record: `OpenWork_History4.md` "ITEM 1 MEASURED" + "N4".

## 19. Never density-screen the gather — \f$h_{ij}\f$ is diagonalised, not traced

Dropping a term because \f$D_{ij}=0\f$ is sound for the energy (\f$\mathrm{Tr}(Dh)\f$ is blind to it) and
wrong for the Fock matrix, which is diagonalised to make the next density.  Zeroing \f$h_{ij}\f$ where the
density vanishes is self-fulfilling: a pair with no density can never acquire any, and with a diagonal SAD
seed that is every off-diagonal element.  CP2K does not D-screen at all (`task_list_methods.F`: one global
`eps_rho_rspace`, geometry only).  Flooring a vanishing weight broke the stream fold's orbit invariance
(0.14 vs 2.4e-8), so the gather's D-screen was removed (2026-09-04); the D-aware tolerance survives only on
the collocation, where the weight really is the scatter weight.  `cij==0` had meant both "structurally
absent" and "zero density"; only the first may be excluded.  Record: History4 "THE k-SCALING GAP" + "ATTEMPT 2".

## 20. Ask what a matrix means before symmetrizing it

The first T3 stream fold orbit-averaged `screenD`, a matrix of \f$|D_{ij}|\f$ magnitudes, not a density
matrix.  Signed averaging cancelled mixed-σ orbits to ~0, the D-aware screen dropped live terms, and the
imposed O₂ triplet collapsed by 2.3 Ha.  A screen is reduced by the orbit MAX (`FoldScreenMax`), a density
by the orbit projection (`FoldProjectedD`); reading the representative's own \f$D_{ij}\f$ samples the orbit,
which equals projecting only if D is already symmetric.  Gate: the dimer-in-a-box cell (single-atom Si
cells miss this bug).  Record: History4 "Step 2 — ARM THE SYMMETRY FOLDS".

## 21, 22. (folded into 7)

## 23. DFT+U lessons (summary; evidence in `doc/Records/HubbardUHistory.md`)

Plan: `doc/HubbardUPlan.md`.  The earlier long texts of pins 23–25 are archived in the history record.

- **+U is orbital-resolved.**  U is a vector over (site, shell, site-group irrep); the term takes a list of
  (site, shell, irrep, U) and no code path may assume the Hubbard atom is the transition metal.  Shell-averaging
  suppresses intrashell screening (FeS₂ U 7.37 → 3.29/2.16 resolved), and the wrong manifold is worse than the
  wrong U: β-MnO₂'s gap opened with a correction on O-p_z, not Mn-d.  Projector = Löwdin OAO on the site block.
- **The manifold and the energy window are inputs, not derivations.**  With entangled bands (NiO Ni-3d/O-2p)
  there is no window-independent "correlated subspace": cRPA and LRT disagree 16× on Sr₂FeO₄ from the window
  alone (Carta et al., arXiv:2505.03698).  The code should recommend a window where a natural one exists
  (pin 12), not hide the choice.  LRT and cRPA belong behind the same estimator face as ACBN0.
- **Labels: two groups, neither the cell's.**  The site group is the declared decoration's Shubnikov
  stabiliser; the parent group that names "e_g < t2g" is the point group of the site's coordination
  environment (`Lattice_3D::SiteEnvironmentRotations`), not the cell's (D_3d on rhombohedral AFM-II MnO,
  which names nothing).  The occupation matrix is never symmetrised: symmetry names its eigenvectors, it
  does not edit them.  Nearly degenerate clusters have ill-conditioned names (Macke's tracking problem).
- **A linear-response U is conditioned on the state it linearises about.**  NiO's hp.x 5.267 eV is
  U_LR(U_in=3 eV) (5.434 at U_in=0); quote U_in beside every response value.  When χ₀ ≈ χ (MnO d⁵, ZnO d¹⁰)
  same-site U is a difference of near-equal small numbers and not an oracle.
- **Two comparisons, never merged.**  Ours ÷ published-ACBN0 (1.8–2.8×) measures projector completeness
  (their minimal PAO keeps ~60% of the norm), not screening.  Only ours ÷ an independent matched-PP oracle
  (hp.x) tests screening; label each oracle row matched-PP or different-PP.  Never build a gate on an
  ACBN0-derived target (retracted 2026-09-23; screened-ACBN0 refuted 2026-09-25).
- **An iteration cap is not a verdict.**  Three wrong conclusions here were a capped run read as "does not
  converge".

## 24, 25. (folded into 23)

## 26. CP2K DFT+U reports `trq` scaled by `fspin`

`dft_plus_u.F` multiplies the reported manifold trace by `fspin` (0.5 for RKS, 1.0 for UKS), so
`E_DFT+U = alpha*trq` read at face value gives χ 2× too small on a closed-shell oracle run; double it (exact
when U_MINUS_J=0).  Earned by the CK-alpha Si cross-check (χ −14.5164 vs ours −14.5117 only after the fix).
Records: `HubbardUPlan.md`, `OpenWork_History5.md` §2.

## 27. A Kerker-type filter `g²/(g²+G0²)` must define its G=0 value

With a leaf's `G0=0` (the undamped m channel of (ρ,m) mixing) it is 0/0 at G=0 and the NaN rides into the
rebuilt channels and v_xc.  Guard: `g2>0 ? … : 1.0` (full mixing, not frozen); gate
`GPW_Si.Γ_Imp_Pol_Kerker_eqUnpol`.  Record: `OpenWork_History5.md` ("(ρ,m) Kerker on an exact SINGLET").

## 28. XC is evaluated from ρ[D], never from a fitted ρ

> "Calculating XC from any 'fitted' ρ has caused massive problems in the past." (user, 2026-10-22)

\f$V_{xc}\f$ and \f$E_{xc}\f$ see the density of the density matrix, \f$\rho[D](r)=\sum_{ij}D_{ij}\chi_i(r)\chi_j^*(r)\f$
evaluated pointwise on the XC quadrature -- never the FIT's representation of it, whatever the fit basis (\f$\tilde\rho_{fit}\f$,
or a mixer's \f$\tilde\rho_{mix}\f$).  A fitted ρ misses whatever its basis cannot hold -- on a plane-wave fit, the core cusp,
with Gibbs ringing (pin 1): 15% of MnO's XC points came out negative (min −0.154) against none on the ρ[D] route -- and it has
a DIFFERENT fixed point: NaF 139 μHa, the O₂ box on O q6 **+7.72 mHa** (−30.70246 vs −30.71018; 2026-10-22).  At kT = 0 the
factored D (low rank, `policy.dmLowRank`) makes ρ[D] cheap -- 130× cheaper per sampling than the matrix-free fitted ρ on MnO.
(Pin 2 is a different statement: it routes every density through the fit INTERFACE; this pin says which ρ XC must see.)
**"Fitted" here means an INEXACT fit** (user, 2026-10-26): ρ always goes through the fit -- that is what keeps the SCF loop
basis-independent -- and a fit can be EXACT (a plane-wave orbital basis whose fit ball holds every pair difference, |G_i−G_j| ≤
2 G_max, i.e. Ecut_fit ≥ 4 Ecut: Parseval; trace `fit=`) or merely land on an orthonormal fit basis.  The pin forbids the INEXACT
one.  ⚠ Found by this pin's crash (2026-10-26): the plane-wave XC fit was built at Ecut × relCutoff = 1× Ecut (the WAVEFUNCTION
ball), so every PW run's XC saw ρ[D] with its G_max..2G_max shell cut off; floored at 4× (as the Hartree fit always was).
β-MnO₂ U = 0, 20 Ha: −87.8140996 → −87.8140395 (+60 μHa), now 33 μHa from QE converged on its XC grid (QE's DEFAULT
36×36×24 grid is itself 107 μHa off its 72³ value -- the old "13 μHa" agreement was two errors cancelling).

**The exceptions (user, 2026-10-22: 1 and 2, both transient; 2026-11-15: 3 and 4):**
1. **The SAD seed** has no D -- one iteration.
2. **A G-dependent (Kerker-type) preconditioner** exists only in the fit's {G} representation, so its step cannot be taken on D.
   During such a step XC sees \f$\rho_{XC}=\tilde\rho_{mix}+(\rho[D]-\tilde\rho_{fit})\f$ (the CUSP DEFICIT, N4): the damped fitted
   part plus what the fit cannot hold, taken from the current D.  At the fixed point \f$\tilde\rho_{mix}=\tilde\rho_{fit}\f$, so it IS
   ρ[D] (O₂ box: −30.71018173, the ρ[D] value to all digits).  Bare \f$\tilde\rho_{mix}\f$ is NOT this exception -- that is the
   +7.72 mHa.  Nor is the raw output ρ[D] alone: it strips the filter's damping from the XC channel (MnO AFM-II collapsed to
   −45.5 Ha vs −61.403; pin 18).  The part outside the fit needs no damping: no mixer acts outside the fit space.

3. **CP2K parity** (user, 2026-11-15: *"We need the CP2K compatibility mode to keep working.  Very important for numeric checks and for testing
   performance head to head.  So if our pins fight against this we need at have CP2K compatibility as an allowed exception."*).  Every route
   `policy.cp2kCompat` sets must keep running under the check below.  Measured 2026-11-15: its routes feed XC through certified sources (the
   raster pair route's ρ[D] under D-mixing, its raw shadow under Kerker/Pulay, exception 2), so no parity route needs an exception TODAY; a
   parity route that ever does becomes a NAMED certified route ("CP2K parity"), printed in the XC ρ column and the run report -- never a silent
   pass, never disabled.
4. **`policy.xcFromDM`** (a declared deck key, off by default and under parity): XC sees a damped mix of ρ[D] through the retained D.  Certified
   only as that named route (`DMsrc` in the XC ρ column).

- A mixer with NO G-dependent filter mixes D itself, history and all -- \f$\rho[\sum_i c_iD_i]=\sum_i c_i\rho[D_i]\f$ pointwise -- so XC
  sees \f$\rho[D_{mix}]\f$ with no correction.  Linear D-mixing and direct minimisation (GDM) comply (O₂ box: linear −30.71018167/173).
  A Pulay history without Kerker (G0 = 0) is in this class too: `PulayDMixer` (2026-10-26) keeps its history on density MATRICES
  (`tMixableDensity::MakeCopy/Axpy/Dot`), so XC sees ρ[D_mix] -- O₂ box −30.7101817 with `XC ρ = DM` every iteration
  (`GPW_O2Box.Γ_Imp_M3_Pulay_Anchor_Panel`).  It is the facade's `Auto` mixer since 2026-10-26.
- The cusp deficit is wired on Kerker and Kerker-preconditioned Pulay, unpolarized and in both spin coordinates, (ρ↑,ρ↓) and
  (ρ,m), and is the DEFAULT (`SCFParams::XCCuspDeficit` = true, 2026-10-22); false is a control, never a recipe.  The raster (pair)
  XC route meets it with its raw shadow (ρ[D] collocated pointwise, mixed on the raster) and refuses the flag on its BALL (fitted)
  fallback.  Free MnO AFM-II holds its order with it (moment 4.453); the flip moved no anchor's verdict (`OpenWork_History5.md`).

**ENFORCED, not audited (user 2026-10-26: "simply crash the run").**  `RequirePin28` (the SCF loop, every iteration, traced or not)
THROWS on the two violations the `XC ρ` column used to only mark: an inexact `fitted` ρ after the first iteration, and the `cusp`
deficit beside a mixer with NO G-dependent filter (pure Pulay: right at the fixed point, wrong in form).  The gate that the crash
works is `GPW_Si.Γ_Becke_Imp_Kerker_FitXC_Pin28Throws` (the old fitted-XC control).  The column now just names the source
(DM, cusp, DMsrc, shadow, fit=, fit=mix); by-eye pairing: `cusp` sits beside `Ker` or `Pul+K` in `ρ_mix`.  Why a crash: this defect class
(fitted ρ / cut G into XC) came back several times while believed gone -- a mark is read by nobody, a throw by everyone.

**FAIL CLOSED (user, 2026-11-15: *"we really need those run time checks to fire, because fitted rho's are constantly creeping back into Vxc.  It
has happened 2 or 3 times now."*).**  Nothing has to remember to set a flag.  An XC energy enters the breakdown only through
`EnergyBreakdown::AddXC`, carrying a certificate whose default is UNCERTIFIED, and `RequirePin28` throws on an uncertified one past the
seed.  The certificate (`ChargeDensity::CertifiesRhoD`) is the AND of two positive answers: the DENSITY's `tChargeDensity::HasNoFitComponent()`
(false by default; `IrrepCD_Core<T>` is the one override that answers true, and `tComposite_CD<T>` forwards and throws if its irreps disagree;
user: *"I am very happy that D is only in one place"*), and the SAMPLER's source (DM or an exact fit).  Otherwise it must be one of the named
routes above.  So a new density or sampler that never answers counts as fitted.  `UTHamiltonian VxcProductSpace.EverySamplersPin28Certificate…`
measures every remaining sampler's ρ against the density's own pointwise ρ[D], so a false certificate fails too.  The ρ axis is retired: `xc.rho fit`
on an inexact fit is refused at setup (`XCRhoProjectedRefused`), and the projecting samplers are deleted.

Records: `OpenWork_History4.md` "ITEM 1 MEASURED" (MnO negatives, the collapse), `OpenWork.md` §3 "Kerker/Pulay as the
DEFAULT mixer" and N4 (the O₂ and MnO arms).

## 29. An image list is centred where the integrand lives, never on the operator's home position

A lattice sum that fixes one function in the home cell (\f$\chi_i\f$) and images the rest must keep every image of an operator
(or of a partner function) that lies within reach of THAT home function -- a sphere about \f$\tau_i\f$, not about the operator's own
\f$\tau_{op}\f$.  The two differ by \f$\tau_{op}-\tau_i\f$, so a list centred on the operator drops, for each \f$\chi_i\f$, the images on the
far side of its neighbours, and drops DIFFERENT ones for translation-equivalent sites.  Measured 2026-10-23: `BuildOpTerms` did this
for the short-range local PP; the two Mn of MnO AFM-II got V_short blocks 2e-3 Ha apart, the VA crystal carried a −61 mHa AFM /
−97 mHa FM error and a −37 mHa spurious FM-favouring bias.  The cheapest guard is the symmetry itself: TRANSLATION-EQUIVALENT SITES
MUST GET IDENTICAL BLOCKS (`GPW.VshortIsTranslationInvariant`, `GPW.LatticeSumsAreTranslationEquivariant`) -- a rigid shift of the
whole crystal does NOT catch it.  The SAME defect, found the same day in the ion-ion Ewald real-space sum (|R| ≤ rcut instead of the
pair distance; −47.24 mHa on the same cell, `StructureTests.EwaldFarApartHomeAtoms`): one-formula-unit test cells, whose atoms sit
close together, cannot see this class -- gate on a cell whose home atoms are far apart.  Together the two were the whole MnO VA
offset against CP2K (now +0.16 mHa).  Record: `OpenWork_History5.md` "MnO accuracy".


## 30. Vxc is a full product space: {solid, molecule, atom} × {any fit basis} × {any integration grid}

**Ruled by the user, 2026-10-31.**  Every combination of system kind, v_xc fit basis (δ on the quadrature points, the
A1 Gaussian auxiliary fit, plane waves on the raster, and any future one) and integration grid (Becke atom-centred,
uniform cell mesh, the {G} raster) must assemble through the SAME XC term and the SAME fit-basis faces, with no type
tests.  **A combination that throws or fails is an OOD DESIGN FLAW, never an unsupported option**: fix the interface
it exposed, don't add a carve-out.  **There are exactly THREE legitimate refusals, each with ONE home** (user, 2026-10-31;
amended 2026-11-15 to name the two later ones):
- **(a) SYMMETRY, H_R ⊄ G**: a representation may not impose a symmetry the calculation lacks.  G is what the calculation
  imposes on ρ (O(3) on the atom path, the point group on a molecule, a space group ⊇ T on a solid); H_R is what the
  representation imposes ({e}, T for plane waves / lattice sums / a cell mesh, O(3) for a radial-only rule or the atom's
  spherical set).  A cell is admissible iff H_fit ⊆ G and H_points ⊆ G.  Home: `Hamiltonian::AdmitVxc`, before anything is
  built, naming both groups.  Each side answers for itself (stage 2, user ruling 2026-11-15 Q2): the structure by
  `Structure::Admits(H)`, every fit class by `FIT_SF_ABS::Imposes()` (pure), and the built realization (the XC sampler,
  fit space included) by `DensitySamplerBase::Imposes()`; the Vxc builders throw a `logic_error` when the built answer
  differs from the pre-flight `Hamiltonian::ImposedBy`, so the table cannot drift from the classes.
- **(b) the periodic-multipole CORRECTNESS LIMIT** (user, 2026-11-06): site multipoles on a periodic structure have a
  conditionally convergent lattice sum, so the answer would depend on the order of summation.  Home: `Hamiltonian::AdmitVxc`.
- **(c) NO ROUTE TO ρ[D]** (pin 28): a cell whose XC would see a fitted ρ.  Home: the pin-28 policy at setup
  (`qchem.XCRhoPolicy`), with the library throwing below it and the SCF failing closed on an uncertified ρ.
Each refusal is stated, not stumbled into.  Anything else, such as a throw deep inside, an assert, a wrong number, or a
refusal for any other reason, is the flaw.  The A1 Gaussian fit is KEPT for this reason even if δ wins on accuracy and cost.
It is a STRATEGY whose job includes keeping the framework honest, so "δ is better, delete A1" is not an available
cleanup.  Earned by: on 2026-10-31 a δ fit on the molecular path threw (`tBasisSet<T>::CreateVxcFitBasisSet`).  The
cause was that `DeltaFit_IBS` was hard-wired to `dcmplx`, and that `Fitting::Factory` used the scalar type as a proxy
for the metric (real ⇒ non-orthogonal, complex ⇒ orthogonal; both wrong).  The molecular A1 route also carried 4–8 mHa
(closed shell) and 35 mHa (polarized O₂) against PySCF exact, which nobody could isolate because no second
representation could run there.  Corollary: the scalar type T, the metric (`isOrtho`), the transform
(`G_RasterTransform`) and the system kind are independent axes.  A factory dispatches on CAPABILITY, never on T or on
what a class IS.  Gate (UTHamiltonian `VxcProductSpace`; it replaced the cell table and its ratchet on 2026-11-15, once every cell had reached its
target): (1) the RULE alone, a pure function over its 27 values (H_fit, H_points ∈ {e, T, O(3)} × the three G), what each
representation imposes, and `AdmitVxc` agreeing with it over the whole space; (2) one H = dE/dD finite-difference gate per
sampling strategy × grid kind (pair raster, PW ball on its raster and at Becke points, δ singles at Becke, uniform and radial
points; the fitted potential is H ≠ dE/dD by design, pin 32), plus the pin-28 certificate gate; (3) about six end-to-end
productions, each building its Hamiltonian and finding the one XC term in it.

**The symmetry rule, stated precisely** (user, 2026-10-31: "a representation may not impose a symmetry the structure
lacks").  Let **G** be the group the CALCULATION imposes on ρ, and hence on v_xc.  It is not the symmetry of the nuclear
frame:
- the atom path (`Atom_EC`, spherical) has G = O(3) about the nucleus;
- the molecular path has G = the imposed point group, C₁ when the run is free;
- the solid path has G = the imposed space group, which always contains the lattice translations T.

Every representation R has an **imposed group H_R**:
- for a fit space V, H_R is the largest group that fixes EVERY element of V (h·f = f for all f ∈ V, h ∈ H_R, i.e. the
  kernel of the action on V);
- for a quadrature rule, H_R is the group whose invariance the rule assumes of its integrand.

Examples:
- l = 0 functions about one centre, or a radial-only ∫ f(r) 4πr² dr: H_R = O(3);
- plane waves, lattice-summed functions, or a periodic uniform mesh: H_R = T;
- atom-centred Gaussians, or δ on a Becke mesh: H_R = {e}.

**R is admissible if and only if H_R ≤ G.**  Every field the calculation can produce is G-invariant, hence
H_R-invariant, so R constrains nothing the calculation has not already fixed.  When H_R ≰ G the factory REFUSES,
naming H_R and G.

Consequences:
- **Less symmetry is fine.**  H_R < G is admissible; restoring G is the calculation's symmetrisation (the R1.0r
  intersection ruling).
- **G belongs to the calculation, not the nuclei.**  One Si nucleus may use a spherical fit or a radial grid on the atom
  path (G = O(3)), but not on the molecular path (G = D₂ₕ or C₁).  There the density may break the spherical symmetry,
  as boron 2p¹ does on 2026-10-31.  A box twin is a solid because the user STATES a cell.
- **The rule is necessary, not sufficient.**  Completeness (a fit missing an l, a grid that is too coarse) is an
  accuracy matter for ε and the audit, never a refusal.
- **The gate's R cells are derived, not listed:** R exactly when H_R ≰ G.

## 31. One accuracy target ε, balanced across every term (user, 2026-11-01; rewritten by the user 2026-11-07)

Many Hamiltonian terms carry errors from NON-MODEL choices:
1. integration grids (uniform or not: the GPW density and potential grids, a Becke/atom-centred mesh, a radial grid);
2. fit basis incompleteness;
3. integral and product screening thresholds;
4. truncated lattice and image sums: the image list, Ewald, the radial-Poisson lmax;
5. SCF convergence itself (an error in the state rather than in a term);
6. k-point sampling of BZ integrals.

5 and 6 sit on the boundary between model and non-model.  The more we count as non-model, the less the user has to think
about, but the more it may cost to meet the error limit.

MODEL choices are exempt from this analysis: the XC functional, the orbital basis, the pseudopotential, smearing kT, and the
structure.

**The measure.**  A term's non-model error is characterised either by its energy error |ΔE| or by its worst matrix
element max|ΔH_ij| (in a normalised basis, so elements are on a common Ha scale).  max|ΔH_ij| is much the tougher
condition, and it must be controlled whenever forces are computed (a geometry optimization, a surface): the energy error
cancels in Tr D ΔH (MnO V_long: 0.26 Ha in H against 5 μHa in E), so a grid sized on the energy is blind to what forces see.

**Balance.**  The control should be balanced across all affected terms: there is no point in a huge grid that gets Vxc
to 1e-7 while another term is still off by 1e-3.  So the run has ONE maximum allowed error, ε, and adjusts its grids and
fit bases until, for every term,
- |ΔE| ≤ ε·N_atoms (N_atoms = the atoms in the unit cell or molecule: nuclei, not basis-function centres), or
- max|ΔH_ij| ≤ ε (the single worst element; no count enters).

**Who picks.**  The run, not the user: a run that requires or produces forces uses max|ΔH_ij|, otherwise |ΔE|.  (Users
may one day have good reasons to ask for the tougher max|ΔH_ij| on an energy run.)  Done right this is a big win: it
removes a huge burden from the user (CLAUDE.md priority 3).

**Two catches.**
1. We need (semi-)quantitative relations between grid / fit-basis parameters and |ΔE|, max|ΔH_ij|.  Some are rigorous
   (for a uniform grid, the fitted alias tail), often augmented by empirically determined factors that hold across a
   wide range of materials (the pilot audit).  The rigorous and empirical parts are named and kept separate in code
   (CLAUDE.md Design), and the empirical parts are expert knobs.  Where no bound exists (the grid that projects XC onto
   its fit basis), the error is reported as MEASURED.
2. Grids and fit bases are decided BEFORE the SCF iterations start.  A density guess at startup matters: SAD, or ρ[D]
   from a previous run.  How well the run is doing is shown in iteration-log column(s); a miss is acted on at the next
   run or SCF boundary, never mid-SCF.

**Current hard rules.**
1. ε is structure neutral: it applies to atoms, molecules and solids alike (today the solid facade only:
   OOD-SOLID-Cleanup V-FACADE-ACCURACY).  User 2026-11-03: *"If ε works for every term then the concept is easy to
   understand.  If it is hit and miss then it becomes far less useful."*
2. A fixed tolerance that ignores ε is a DEFECT, however harmless it measures today.
3. A STATED value is honoured and reported against ε, never silently.

**Current default:** ε = 1e-5 Ha per atom (energy) and 1e-5 Ha per matrix element (H).

**Earned by:** NaF, where the −941 μHa of the ball-only route was the XC grid and the F site's "curvature" was the grid's
egg-box effect (doc/GridEpsilonPlan.md §1); and the density G-ball (the plane-wave cutoff of the fitted density), whose
automatic 2·α_max sat outside ε in every cell, H₂O MOLOPT +330 μHa against CP2K, while the grids beside it were ε-sized
(OpenWork history, 2026-11-03).

## 32. A fitted term's H is the gradient of its own E: the same object on both sides (user, 2026-11-07)

A term that reaches H through a fit must deliver H = ∂E/∂D for the E it reports, because forces, GDM and every
stationarity test read that E.  For a Coulomb-type fit the test is the implied four-index integral: it must be symmetric
under ij ↔ kl, which holds exactly when the SAME object sits on both pairs.
- **Consistent:** Oᵀ K O with K symmetric (a δ or grid fit through a discrete Coulomb operator, GPW's collocate /
  4π/G² / adjoint gather; first order), and Cᵀ G⁻¹ C (Dunlap; second order).
- **Not consistent:** Cᵀ S⁻¹ O, a Coulomb integral on one pair and an overlap on the other: any overlap-metric fit
  with an analytic Coulomb element, the one-sided (ij|δ) form included.  Its H has no energy function, so its SCF
  stops at a point that is not stationary in E.
- **Accuracy of H alone never picks the form.**  The more accurate H can be the inconsistent one; the consistent
  average J^c = ½(J^a + J^b) is the gradient.  An approximate K between two identical O's stays consistent; an exact
  element on one side breaks it.  K's own symmetry (`CoulombOperatorSymmetry`) is part of the gate.
- **The same question for every fitted term:** before a new fit lands (Hartree, a Vxc fit, a projector), write down
  its implied second derivative ∂²E/∂D∂D and check it is symmetric.  A nonlinear term evaluated on ρ[D] at points
  (pin 28) is consistent by construction: H = Oᵀ f′(O D).

Earned by the TeF₆ δ measurement (2026-11-06, `doc/Records/HartreeFitConsistency.md`): the one-sided analytic form J^a
was 15× more accurate in max|ΔJ| than J^b and would have been chosen on accuracy, yet it is the one with no energy.

### 32a. What H ≠ dE/dD breaks: a symptom table (user, 2026-12-06: "available to every agent as they work")

The SCF stops where [F,D] = 0 for the F it builds, and that point is NOT stationary in the E it reports.  Everything that
assumes "the SCF answer is a minimum of E" is then slightly wrong.  **GDM is the best detector, not the only casualty.**  When
one of these symptoms shows up, check H against dE/dD for every term FIRST, before hunting in the optimizer: the FD gate
`HamiltonianForces.EachTermsHAgainstItsEnergysDGradient_DeltaAndMultipole` (ForceFacade.C) is the template, worst of 3 random
dD scaled by ‖H‖‖dD‖, with the δ terms as controls at ~1e-12.

| consequence | order in the H error δF | symptom you will see |
|---|---|---|
| energy at the fixed point | second order (harmless) | none |
| **GDM, and any energy line search, trust region or energy guard** | -- | E settles, [F,D] floors, the SCF hits the cap; the Ladder's GDM rung stalls |
| **forces, stress** | FIRST order: the force formula drops dD/dR because E is assumed stationary | forces ≠ FD of E; a geometry optimizer wanders near convergence; MD drifts in energy |
| **response, Hessian** | the kernel dH/dD is not ∂²E/∂D², and not even symmetric | linear response, Newton steps and CG/Krylov solvers misbehave; a stability or broken-symmetry probe tests the F map, not E |
| **occupations (Janak)** | ε_i ≠ dE/dn_i | the smeared (Fermi–Dirac) free energy is not minimized; MOM / ΔSCF / near-degenerate fills choose on the wrong numbers |
| **error budgets** | the energy error becomes FIRST order in the density error | an ε budget that leans on E's second-order insensitivity (pin 31) under-estimates the error |
| Taylor steering energy E_T | vanishes as ΔD → 0 | only a convergence gate's steering is off |

Not consumers: DIIS, linear mixing, MOM's overlap choice, the [F,D] gate itself.

Where it bit (2026-12-06, X-a, lane B): the multipole Hartree (6.9e-8 scaled) and the multipole Vxc (4.7e-7) each pass FD by eye,
yet together they floor GDM's [F,D] at 2e-6..1e-5 on water LDA while E settles to 1e-14.  Status on those routes then: forces
refused, stress unreachable, molecular response not built, no molecular stability probe; GDM refusal being added (user ruling
2026-12-06); the exact Fock is OpenWork X-a-2.

## 33. A Coulomb fit has no integration grid (user, 2026-11-11)

"The way I think about it any Coulomb fit (to any fit basis set) has no *integration* grid.  SOmetimes the fit basis set looks
like a grid (PW G ball, delta function) but that is a fit basis detail."  A Coulomb fit's coefficients come from analytic
integrals: its metric, its normalisation, and its 3-centre elements.  A fit basis that IS a point set (δ, a PW G-ball) uses its
points because they define the basis, never as a quadrature for something else.
- **A field that must be projected brings its own integral.**  A seed that lives on a grid (SAD) carries the quadrature it was
  built on and integrates itself (`BasisSet::SelfIntegratingField`, the twin of `AnalyticFourier`).  The grid belongs to the seed,
  is filed under the seed's report section, and is gone once iterations start ("the grid should then disappear as soon as
  iterations start").  No fitter or fit basis owns or borrows a mesh to receive it.
- **Not Dunlap-specific**: the rule holds for every Coulomb fit route (Dunlap, δ, multipole, PW).
- **Contrast with pin 28**: a nonlinear term (Vxc) needs an integration mesh for its projection, and that mesh belongs to the Vxc
  fit, never to the Coulomb fit.

Earned by `Fit_IBS`: the Gaussian Coulomb fit owned a private quadrature for its `Norm()`, which drifted 585 ppm between two meshes
(it had to be mesh-keyed in the cache), and for a seed `Overlap(f)`.  So a mesh-free operation silently depended on a grid
(History5, 2026-11-11).

## 34. A cache key is exact: never a printed double (2026-11-12; found by lane A, fixed by lane H)

A key or identity string built from a double uses the round-trip form (`qchem::KeyString`, `%.17g` = max_digits10), never `operator<<`
(6 significant digits) or `std::to_string` (6 FIXED decimals: an exponent below 5e-7 prints "0.000000").  Equal keys must mean
bitwise-equal inputs: a key that rounds is a tolerance, and pin 1 forbids those in identity as in r space.
- A human-readable describer (`Describe`, `Write`, `operator<<`) is never the key.
- Every key writer has an ULP gate: two inputs an ulp apart key apart, and equal inputs key equal.

Earned by the integral cache, which keyed every basis and structure on streamed centres.  Two H₂O₂ geometries 3e-6 bohr apart shared
every integral (2.8e-5 Ha wrong), and a BFGS relaxation revisiting within 1e-6 bohr took a spurious minimum.  The audit also found
keys with no contraction coefficients, and LAPW keys with no k or cell (History5, "A cache key is exact").  Ownership of the cache,
where most keys disappear, was executed 2026-11-14 (every cache owned, none process-wide): `doc/Records/IntegralCacheOwnershipPlan.md`.
