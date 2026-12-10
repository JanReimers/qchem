# Battery Materials — Critical-Path Roadmap

The connective tissue above the individual plans ([[doc/SCFSeedingPlan]],
[[doc/MolecularPseudopotentialPlan]], [[doc/GaussianPlaneWavePlan]]). North-star:
Li/Na cathode voltage curves (LiCoO₂ / LiMn₂O₄ / LiNiO₂) — [[project_battery_voltage_goal]].

**The Li_xCoO₂ plateau** (user 2026-12-05): §"The Li_xCoO₂ plateau: a ladder declared in advance" below, the science goal of the series and a PRIORITY input for features and speed.

**Executing plan:** `doc/Records/BatteryPlan.md` (lane H, 2026-12-01): the material order, the oracle for each, what our code must do, and the obstacles filed as OpenWork rows "(for lane H)".

**Detail decreases outward on purpose.** Near stages are specced; far stages are sketched, because
implementing the near ones will reshape the far ones. The value of the far sketches is *forward
visibility* — §"Forward-design hooks" lets the near-term implementer design better interfaces today
for stages two steps out, without over-specifying them.

## The reframe: two tiers (USPP is the upgrade, not the gate)

You can get a **first voltage curve with the GTH norm-conserving PPs you already have**, provided the
*physics* is adequate for transition-metal oxides. USPP/PAW is the efficiency+accuracy upgrade, not a
prerequisite. So correctness physics (GGA, +U) comes *before* the fancy pseudopotential.

- **Tier 1 — first voltage curve (minimum viable):** solid DFT (GPW) + GGA + spin + DFT+U + forces +
  cluster-expansion/MC, on NC PPs. Expensive (high cutoff) but *correct*.
- **Tier 2 — VASP-class:** USPP/PAW (soft pseudization → affordable) + k-point BZ throughput.

## The pipeline (dependency-ordered; detail decreasing outward)

```
0. IN FLIGHT / PLANNED   qcMath · SCF-seeding(SAD) · Molecular-PPs · GPW
1. PHYSICS ADEQUACY      GGA(∇ρ) · spin-in-solids · DFT+U              ← first voltages possible here
2. EFFICIENT PP          augmentation facet → USPP → (PAW)            ← the "VASP/USPP" target
3. FORCES                Hellmann-Feynman + Pulay (incl. dV_PP/dR)    ← interleaved with 1-2
4. THROUGHPUT            k-point sampling + Tier-A space-group BZ reduction
5. STAT-MECH             cluster expansion → Monte Carlo → V(T,x)     ← the actual deliverable
```

### Stage 0 — basis/Coulomb infrastructure (planned)
SAD seeding (ionic convergence), molecular PPs (the agnostic-interface forcing function), GPW
(Gaussian orbitals + PW Coulomb; the molecule↔solid unifier). See the three plans.

### Stage 1 — physics adequacy (the "right vs runs" stage)
- **GGA (∇ρ):** libxc has the functionals; the work is producing `∇ρ` on the grid and the GGA potential
  (carries a `∇·` term).
- **Spin in solids:** the Pol axis exists; make it work in the periodic/GPW path (magnetic Co/Ni/Mn).
- **DFT+U:** essential for localized 3d (plain LDA/GGA gets voltages badly wrong). A Hamiltonian term
  acting on **atom-centered d-orbital occupations** — reuses the localized-projector machinery (see hooks).

### Stage 2 — efficient pseudopotentials (the named target)
- **Augmentation** is the new concept: `S = 1 + Σ Q|β⟩⟨β|` (overlap stops being trivial) and the density
  gains a compensation charge `ρ = ρ_smooth + ρ_aug`. **USPP** = NC-separable **+ an augmentation facet**;
  **PAW** adds the all-electron reconstruction.
- **Structural break worth knowing:** `S ≠ I` is **not new machinery for the Gaussian/GPW path** —
  Gaussians already solve a generalized eigenproblem every SCF. Only the *pure-PW* path assumed `S = I`.
  So **GPW + USPP is more natural than PW + USPP** — GPW is on the battery path, not a detour.

### Stage 3 — forces
Hellmann-Feynman + Pulay, including `dV_PP/dR`. Needed to relax each Li configuration before it enters
the cluster-expansion training set. Realistically interleaved with Stages 1–2.

### Stage 4 — throughput: k-points + Tier-A space groups
- **k-point BZ sampling** for accurate energetics / small-gap systems.
- **Tier-A space-group reduction** (from the qcSymmetry TODO): use the crystal **point group acting on k
  + time-reversal (k ↔ −k)** to fold the k-mesh to the **irreducible wedge** with weights → far fewer
  k-points per run. This is the throughput multiplier for the many supercell DFT runs the CE training set
  needs. Builds on the molecular point-group/SALC core ([[project_molecular_symmetry_plan]]), extended to
  k-space. (**Tier B** — full `{R|τ}` non-symmorphic space groups, crystal SALCs, density symmetrization —
  is *not* on the battery path; defer as an accuracy/elegance item.)

### Stage 5 — statistical mechanics (the voltage curve)
Cluster expansion: fit a lattice-gas (Ising 0/1) Hamiltonian to the DFT total energies of many Li
configs. Monte Carlo at `(T, μ)` → `V(T, x)`. A separate module downstream of converged TEs + forces.

## Forward-design hooks (the point of writing the far stages now)

**Molecular-PP stage (Stage 0) should design for:**
- **USPP (2):** do NOT bake `S = I` or `ρ = Σ D χχ` into the PP capability or density assembly. USPP is
  NC-separable **+ an augmentation facet** (Q charges → `S` and `ρ`); the ISP/facet structure already
  takes "another facet" cleanly — just don't foreclose it.
- **Shared projectors:** the separable **β-projectors are reused three ways** — NC-separable, USPP, and
  **DFT+U's d-orbital projection** (Stage 1). Keep the projector interface a general atom-centered
  localized projector, not GTH-bound.
- **Forces (3):** keep `dV_PP/dR` computable — mesh-quadrature local → grid derivative; separable →
  `dβ/dR`. Don't strand the derivative path.

**GPW stage (Stage 0) should design for:**
- **GGA (1):** collocation must be able to emit `{ρ, ∇ρ}`, not just `ρ`.
- **USPP (2):** the grid density carries an additive augmentation charge `ρ_grid = ρ_smooth + ρ_aug`.
- **Forces (3):** the collocation adjoint supports position derivatives.

**k-sampling (whenever general-k lands, GPW or PW) should design for:**
- **Tier-A (4):** carry **per-k weights from the start** and make the BZ sum weight-respecting, so
  symmetry reduction folds in without restructuring the k-loop.

## Critical-path summary
First voltage curve is gated by **GGA + spin + DFT+U + forces + CE/MC on NC PPs** — *not* by USPP.
USPP/PAW + Tier-A k-reduction are the Tier-2 upgrades that take it from "works" to "VASP-class
throughput." Molecular-PPs and GPW (Stage 0) are the infrastructure both tiers stand on, which is why
their interfaces should already see USPP, +U, GGA, and forces coming.

## The Li_xCoO₂ plateau: a ladder declared in advance (user 2026-12-05)

**Why this section exists.** The biggest feature of LiCoO₂'s V(x), equivalently the sharpest peak in dx/dV, is the two-phase
plateau at about 3.95 V between x ≈ 0.93 and 0.75.  After about 30 years, no first-principles calculation reproduces it.
Van der Ven et al. 2020 (ref 4) still call the insulator-to-metal transition it masks "an intriguing insulator to metal
electronic transition that remains to be understood".  This section turns that open problem into a plan.  Its second job is
to set PRIORITIES: the features and the speed this needs are listed at the end, each with its OpenWork row.

### What is known
- **Experiment.**
  - Two-phase coexistence for 0.75 < x < 0.93–0.95 (ref 6), on the plateau at about 3.95 V.
  - The two phases have the same symmetry and differ by about 0.7 % in c, with no measurable difference in a (refs 7, 8).
  - x < 0.75 is metallic: the Li NMR line is Knight-shifted (ref 7).
  - x > 0.95 carries LOCALIZED spins: the NMR intensity falls as x drops (ref 7).
  - In the same range, conduction is activated, with 100–300 meV at the dilute end (refs 7, 9).
- **The established calculations** (refs 1–3, LDA/GGA) put the ordered phases x = 5/6 and 4/5 ON the convex hull, so they
  give no plateau.
  - Ref 2 shows a voltage curve only for x ≤ 0.4.
  - Ref 3 does find a plateau, but in O2-stacked LiCoO₂, a different (metastable) structure.
- **The mechanism** (Marianetti, Kotliar & Ceder 2004, ref 5; LDA, VASP, cells up to 8×8×2 = 511 atoms):
  - Each Li vacancy BINDS its hole electrostatically, as P binds its electron in Si:P.  This splits an impurity band off the
    top of the t₂g valence band, about 20 meV wide at 0.78 % vacancies.
  - The bound hole sits mostly on the O p orbitals around the vacancy (the "rehybridization").
  - The dilute phase is a Mott insulator of that impurity band.  The metal (x ≤ 0.75) has t₂g states at E_F, and there the
    vacancy potential is screened.
  - The transition can be FIRST order, unlike in Si:P, because the impurities (the Li vacancies) are mobile and can arrange
    into two phases.
  - **But LDA does not produce it**: the formation energy is "nearly linear in the dilute limit" with no non-convexity
    (their Fig. 4).  LSDA splits the impurity band into a ferromagnetic insulator, but that state is DEGENERATE with the
    non-polarized metal.
  - Their diagnosis: the dilute insulating end is too high in energy.  There are two candidate causes:
    1. correlation splitting the impurity band, which is beyond mean field (they point to cluster DMFT);
    2. LDA under-binding the hole, through its delocalization error.

**The quantity that matters.**  We need E_f(x) = E(Li_xCoO₂) − x·E(LiCoO₂) − (1−x)·E(CoO₂), per formula unit, to be
NON-CONVEX between the dilute end and x ≈ 0.75.  The size of the effect is set by the hole binding times the vacancy fraction,
so a few meV per formula unit.  This is a precision test on the hull at x > 0.93, carried out in BIG cells.
Each E here, and every Li reference, is the run's `Esigma0`, never `Etot`, for any smeared cell (bcc Li, a metallic Li_xCoO₂) (controller 2026-12-10, OpenWork §3E): under smearing `Etot` is the free energy A, biased by −TS/2 (bcc Li at kT 0.01 Ha: 57 meV/atom, QE), the same size as the effect.

### Discipline (the defence against goal seeking and Murphy's demon)
1. **The ladder below and the success criteria are fixed BEFORE the first rung runs.**  Adding a rung later is allowed only
   with a written reason that does not mention whether the plateau appeared.
2. **Every rung runs on EVERY configuration and is recorded, whatever it shows.**  Climbing does not stop because a rung
   "worked".  The result is the TREND across rungs, not the first success.
3. **Each rung reports a continuous distance to success, not a yes/no: the plateau deficit δ (meV per formula unit).**  δ is
   the energy by which the best dilute configuration (x ≥ 0.93) must drop to become a hull vertex whose tangent to the metal
   side excludes 5/6 and 4/5.  δ ≤ 0 means a plateau.
   - A ladder whose δ falls steadily toward or below zero, and stays there as the rungs improve, is evidence.
   - A δ that goes negative at one rung and positive again at the next is Murphy's demon, and is recorded as such.
4. **A rung passes only when ALL of these hold together:**
   - C1: δ ≤ 0 (a plateau at T = 0, or at 300 K once the entropy ladder has run).
   - C2: the plateau ends within ±0.03 of 0.93–0.95 and 0.75.
   - C3: the plateau voltage within 0.1 V of the measured value.
   - C4: the electronic character.
     - The dilute phase has a bound hole: an impurity band split off with a gap, and a moment on the cluster around the vacancy.
     - x = 0.75 is metallic.
     - Optional: the dilute gap compared with the 100–300 meV activation.
   - C5: the c difference between the two phases has the right sign and a size of order 0.7 %.

   A plateau with the wrong electronic character fails.  Each criterion's tolerance is stated here, not after the run.
5. **One numerical setting per rung.**  Every configuration at a rung shares:
   - the PP, basis, grids, k-density and smearing (the [[li-series-one-grid-h-first]] rule);
   - ENERGY, not free energy, for the hull at T = 0 (the withdrawn 3.70 V of 2026-12-02 is why).

   The numerical error must sit well under the meV scale of C1: each run converged to ε, and cell-to-cell consistency checked
   on a pair of equivalent cells of different shape.

### Configurations (the same set at every rung)
- **End members:** x = 1 and x = 0 (O1 CoO₂ when relaxed; record O3 too).
- **Dilute side:** one vacancy in an n×n×2 supercell of the rhombohedral primitive cell (2n² formula units).
  - 3×3×2: 18 f.u., 71 atoms, x = 0.944.
  - 4×4×2: 32 f.u., 127 atoms, x = 0.969.
  - 6×6×2: 72 f.u., 287 atoms, x = 0.986; needed only to confirm the trend.

  Ref 5 found the impurity band most sensitive to vacancy spacing WITHIN the plane, so the in-plane size matters more than
  the out-of-plane one.
- **A two-vacancy 4×4×2 cell (x = 0.9375)** with the vacancies far apart vs nearby, to measure the vacancy–vacancy
  interaction that sets the edge of the dilute phase.
- **Metal side:** the low-energy orderings at x = 5/6, 4/5, 3/4, 2/3 and 1/2, taken from the ref 1 / ref 2 sets, so our
  hull is comparable to theirs.
- **Relaxation:** cell and positions at every rung (C5 needs c), with D3 on and off (OpenWork "A dispersion correction";
  small for x > 0.75 but recorded).

**Amendments before any run (2026-12-05, controller, from lane H's L0 prep; no result existed, so none can have steered them):**
- **A1 Metal-side set.**  Refs 1–2 publish only the x = 1/2 ordering.  Lane H enumerated every distinct ordering with ≤ 6 Li
  sites (Hart–Forcade): 153 cells (1/2: 58, 2/3: 51, 3/4: 12, 4/5: 9, 5/6: 23).
  - x = 3/4, 4/5 and 5/6 decide C1 and C2.  All 44 of them get a DFT screen: fixed geometry, seed (a), at the cheaper relax
    setting of A3.
  - x = 2/3 and 1/2 get a point-charge (Ewald) pre-screen, and the lowest 10 per x then get the DFT screen.
  - What enters the ladder: every ordering within 5 meV/f.u. of the lowest at its x, and at least the lowest 3.
  - **The screen is REPEATED at every rung**, at its cheap setting, and the union of the survivors enters, because +U can
    re-rank orderings (charge order).  A set frozen at L0 would let L0 choose for the other rungs.
- **A2 k-density.**  A convergence test fixes one Δk for every cell, to 0.5 meV/f.u. in E_f, on the hardest (metallic) cell.
  It replaces the inherited 8³ density.
- **A3 Relax cheap, then a static at full settings.**  The relax uses Δk × 2 and EDIFF 1e-5 at 520 eV.  The full static then
  reports its residual forces and stress, and a cell whose residual is over threshold is re-relaxed at full settings.
- **A4 LDA.**  PBE runs on every configuration.  LDA runs on the end members, the 3×3×2 cell and the metal set: the matched
  control for refs 1 and 5, which used LDA.
- **A5 The 6×6×2 cell (287 atoms, 34 GB) leaves L0 on this box.**  It returns only as a trend check, wherever it fits.

- **A6 Cost (lane H's estimate, ±2×): L0 as amended is ~5500 h serial in VASP, and 74 % of that is the 127-atom family.**
  Two changes for the 4×4×2 family only:
  - D3 enters as a static at the non-D3 geometry.  A declared check measures, on the 3×3×2 cell, how far that is from a
    D3 relax.
  - The bAFM seed runs only for the NEAR vacancy pair, because exchange between the far pair is negligible.
- **A7 Phasing.**  L0a (end members, 3×3×2, the metal set) runs first.  L0b (the 4×4×2 family) is COMMITTED to run
  afterwards, WHATEVER L0a shows; only its venue (janr2 or the cloud) is decided later, by cost.

- **A8 Spurious metal magnetism (user yes 2026-12-05).**  The hull uses the lowest-energy solution of each configuration, as usual.
  - **Why the guard is needed.**  A GGA or +U metal side readily turns ferromagnetic, with gains of tens of meV/f.u.  The real
    metal is (as recalled; to be verified) paramagnetic at 300 K, and the related Na_xCoO₂ orders only at about 20 K.
  - **The extra C4 test.**  A rung whose lowest METAL-side solution carries an ordered moment worth more than a few meV/f.u.
    FAILS C4: a lowered metal side pushes toward a plateau, so such a plateau would come from spurious magnetism.
  - **Reporting.**  Every rung reports the NM and the magnetic hull side by side.  The vacancy cells still run polarized,
    because a half-filled impurity band opens a gap in mean field only through spin polarization.
  - **The L0 control.**  It first reproduces refs 1–2 with NM (as they ran), then adds spin.
- **Status (user 2026-12-05): the plan is READY and PARKED.**  "I don't really want to slow down and stop our code development in
  order to get the plateau working."  It guides which features the code needs.  The mini-L0 (x = 1, 5/6, 4/5, 3/4 and CoO₂;
  lane H's cost ~2.4–7.4 days at -np 8) is the first piece to run when it is un-parked.

### SCF protocol at every configuration (two bases of solutions, keep the lower)
- **Seed (a) DELOCALIZED:** the default seed, with the hole in the t₂g band.
- **Seed (b) BOUND HOLE:** a moment and a missing electron placed on the Co/O cluster around the vacancy.
- **For the two-vacancy cell:** ferromagnetic and antiferromagnetic arrangements of the two bound holes.
- **What to report:** keep the LOWER energy and report BOTH, with moments, projected DOS, gap per spin and the hole-density
  difference (ref 5 Fig. 3 is the picture to compare with).

A rung that converges only one basin has not been run.  This is the polarized-first bias of this code ([[CLAUDE.md]]),
applied to exactly the problem it exists for.

### The ladder (cheapest first; all rungs declared now)
| rung | model | why it could bind the hole more | in our code today |
|---|---|---|---|
| L0 | LDA and PBE | control: reproduce refs 1 and 5 (no plateau, near-linear dilute E_f).  Our pipeline must reproduce a KNOWN failure before any rung is believed | built (GPW, PBE) |
| L1 | PBE+U on Co d, U stated (Materials Project 3.32 eV) and U from linear response | the Hubbard correction penalizes fractional d occupation | built (+U, LR U) |
| L2 | PBE+U self-consistent and SITE-dependent (Co³⁺ vs Co⁴⁺ differ) | the U of the hole-bearing Co is not the U of the bulk | OpenWork "Self-consistent Hubbard U (+V)" |
| L3 | + U on O p, and +V (Co–O inter-site) | the bound hole is mostly O p (ref 5), so a d-only U may be the wrong lever | U on O p built; +V not started (OpenWork "DFT+U (+J, +V)") |
| L4 | r²SCAN (meta-GGA) | less delocalization error, with no parameter | NOT BUILT (OpenWork row "Meta-GGA") |
| L5 | hybrid (HSE06, PBE0) | exact exchange cancels the self-interaction that spreads the hole | molecular hybrids built; periodic exact exchange not (OpenWork "Hybrids / periodic exact exchange") |
| L6 | beyond mean field: cluster DMFT on the impurity band (ref 5's suggestion) | correlation splitting of the impurity band, which no static mean field has | out of scope; the stop point if L0–L5 all fail |

How to read the outcomes:
- **Good:** the best n > 0 rungs agree on δ ≤ 0 and pass C1–C5.
- **Informative failure:** L0–L5 all give δ > 0, with δ shrinking up the ladder.  This supports correlation (L6), and the
  shrinking δ estimates how much correlation energy is missing.
- **Murphy's demon:** δ changes sign more than once.  We report it as a model-sensitivity result.

### The entropy ladder (run at the best one or two rungs, after the T = 0 hull)
Each item comes with an order-of-magnitude estimate made BEFORE computing it.  Which phase each term favours decides whether
it can create the plateau or only shape it.
- **S1 configurational:** a cluster expansion plus Monte Carlo (Stage 5).  Mixing entropy NARROWS a two-phase region; it
  cannot create one that the T = 0 hull lacks.  Needed for C2 and C3 at 300 K.
- **S2 electronic, in the metal:** −(π²/6)(kT)²g(E_F).  At g ≈ 1–3 states/eV/f.u. this is about 1–3 meV/f.u. at 300 K.
  Lowering the metal side relative to the dilute insulator pushes TOWARD non-convexity.  The same order as C1's scale, so it
  is not negligible.
- **S1′ (user 2026-12-05, replaces S1 + S3 for the insulating phase): a COUPLED cluster expansion over Li/vacancy, the hole's
  site (Co⁴⁺ or a Co/O cluster), and its spin, with the constraint that holes equal vacancies; then Monte Carlo.**
  - It gives G_ins(x, T) with all three entropies together: Li configuration, the hole's position around its vacancy, and spin.
  - The metal has no Co⁴⁺ labels, so it keeps a Li-only expansion plus the electronic free energy, giving G_met(x, T).
  - The plateau is the common tangent of G_ins and G_met, at any T.
  - **Prior art** (from memory, to verify):
    - Zhou, Maxisch & Ceder PRL 97, 155704 (2006): Li + Fe²⁺/Fe³⁺ in Li_xFePO₄;
    - magnetic cluster expansion: Lavrentiev, Nguyen-Manh & Dudarev, Fe–Cr;
    - Drautz & Fähnle, spin-cluster expansion.

    No coupled Li + charge + spin expansion of the layered cobaltates is known to us.
  - **What it needs:**
    - training on localized DFT solutions with chosen hole sites and spins (the "Seed a BOUND hole" row);
    - classical Ising spins for the S = ½ holes, which give the entropy right and quantum fluctuations wrong (minor when dilute).
  - **What it cannot do:** fix a rung whose insulator sits too high at T = 0.
  - **Scope:** it generalizes to every mixed-valence Li–TMO (Fe²⁺/³⁺, Mn³⁺/⁴⁺), so it is a design target for our own Stage 5
    module.
- **S3 spin and orientational, of the bound holes (superseded by S1′; kept as the estimate):** about kT·ln2 per hole, so ≈ 0.9 meV/f.u. at x = 0.95.  It favours the
  insulator, which also pushes toward a plateau.
- **S4 vibrational:** phonons of the two phases.  The size is unknown; compute it at the 3×3×2 cell first.

This is the user's 2026-12-05 hypothesis made testable: x = 5/6 may stay on the T = 0 hull while S2 and S3 at 300 K remove
it.  The estimates say these terms are the same size as the effect, so they belong on the ladder rather than being dismissed.

### Two tracks: oracles do the science now, our code catches up rung by rung
- **Track O, oracles.**
  - VASP (this box only, licensed): PBE, +U, r²SCAN, HSE.
  - QE: +U+V and self-consistent U via hp.x; usable on the cloud.
  - CP2K: hybrids with ADMM, built for cells of hundreds of atoms; usable on the cloud.

  Track O runs L0–L5 on the 3×3×2 and metal-side cells first, so the scientific question is not held hostage to features.
- **Track Q, our code.** Each rung is gated against Track O on the 3×3×2 cell before ours is believed, then extended to the
  cells the oracles find too costly.

Where our code can lead: exact exchange in a Gaussian basis (L5) at 100–300 atoms is GPW's home ground, not a plane-wave
code's.  The section's speed targets come from there.

### What this asks of the code (priority input; each is an OpenWork row)
1. **Supercell throughput.**
   - The target: PBE+U on the 4×4×2 cell (127 atoms, Γ or 2×2×1) in ≤ 12 h on one cloud box.
   - Today: a 4-atom k222 run is 16+ h serial (2026-12-05).
   - Levers: the GGA table cost (§4 rows), the k-point parallelism [G8], Γ-only real arithmetic, and the cloud.
2. **Bound-hole seeding and multi-basin protocol** (seed (b) above): a deck-level seed that places a hole and a moment on
   named sites.  OpenWork row "Seed a BOUND hole".
3. **Supercell diagnostics:** projected DOS, gap per spin, site moments, hole-density difference.  Same row.
4. **Relaxation in a deck** (forces and stress for PBE+U): BatteryPlan obstacle 3, OpenWork "Real relaxations end to end".
5. **+V and self-consistent, site-dependent U** (L2, L3): existing rows.
6. **Meta-GGA** (L4): new OpenWork row.
7. **Periodic exact exchange, ADMM-class, for 100+ atoms** (L5): existing row; this section is its strongest customer.
8. **Cluster expansion plus Monte Carlo** (S1): start with an external code as an oracle-style tool (CASM, from ref 4's
   group, is open source), and write our own later.  New OpenWork row.

### References
1. A. Van der Ven, M. K. Aydinol, G. Ceder, G. Kresse, J. Hafner, Phys. Rev. B 58, 2975 (1998).
2. A. Van der Ven, M. K. Aydinol, G. Ceder, J. Electrochem. Soc. 145, 2149 (1998).
3. D. Carlier, A. Van der Ven, C. Delmas, G. Ceder, Chem. Mater. 15, 2651 (2003).
4. A. Van der Ven, Z. Deng, S. Banerjee, S. P. Ong, Chem. Rev. 120, 6977 (2020).
5. C. A. Marianetti, G. Kotliar, G. Ceder, Nature Materials 3, 627 (2004) (`~/Code/reprints/Batteries/2004-marianetti.pdf`).
6. J. N. Reimers, J. R. Dahn, J. Electrochem. Soc. 139, 2091 (1992).
7. M. Ménétrier, I. Saadoune, S. Levasseur, C. Delmas, J. Mater. Chem. 9, 1135 (1999).
8. N. Imanishi et al., Solid State Ionics 118, 121 (1999).
9. J. Molenda, A. Stoklosa, T. Bak, Solid State Ionics 36, 53 (1989).
