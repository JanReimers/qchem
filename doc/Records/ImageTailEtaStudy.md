# The image-tail η study (OpenWork 3A (a2)) — RECORD

Lane S, 2026-12-14, on main 50462d9fb.  Asked by the user (2026-12-14): *"we were doing some regeession (1D or 2D) in order to
empirically decide the η across a wide range of materials"*, and, on the land of the provisional η_tail,H: *"Nothing wrong provisional
values until we get a better handle on what X and Y are in η_E(X,Y) and η_H(X,Y)."*  This record answers that question.  It changes NO
default: the proposal in §6 waits for a ruling.

Data, scripts and fits: `~/Code/qchem6-runs/anchors/lane-s-etatail/` (`survey.sh`, `factorial{,2,3}.sh`, `licoo2.sh`, `analyze.py`,
`factorial_fit.py`, `plot.py`, `survey.json`, `factorial.json`; logs `s_*.log`, `fac/*.log`, `licoo2_k222_{conv,seed}.log`).

## 1. What is measured

The image-tail screen binds, per orbital χ, a reach ρ with T(ρ) ≤ τ, where T is the triangle-inequality bound on the images a Bloch sum
DROPS, pointwise, at every k (`PG_Cart_MnD::ImageTailBound`; Γ, all phases equal, is the bound's worst case).  τ = ε/η: the rigorous map
is the identity (`GridAccuracy::RigorousImageTailEps`), the calibration η carries what the bound does not see (the v_xc the error is
integrated against, the density matrix, the weights).  At a FIXED D, `gpwprobe routing-audit DECK i:TAU… --run-eps 0 --set
solid.tolerances.imageTailEps=1e-12` rebuilds the molecular basis at each reference τ and reports, per term:

- r_H = max_ij |ΔH_ij| / τ (the geometry client's measure, intensive)
- r_E = |ΔE| / (τ N_atoms) (the energy client's measure)

η = max over τ ∈ {1e-6, 1e-5, 1e-4, 1e-3} of r.  ΔE here is FIRST ORDER at a fixed D; the land84 calibration of η_tail,E (1/2) was made on
|E(τ) − E(1e-12)| of separate SCF runs, about 2× larger on LiCoO₂ Γ (0.29–0.35 vs 0.10–0.15) -- not the same measure.

**The screen acts on the Becke XC mesh only.**  A run whose XC sits on the uniform raster reads ΔE = ΔH = 0 at every τ (first launch: Si,
Al, MnO).  That route's image and radius truncation is a SEPARATE pair of screens with no η: `densityEps` (the collocation floor, the
(shell pair, offset) task list and each box's radius) and `screenEps` (the analytic 1E lattice sums and the boxes' reach), both a fixed
absolute 1e-10, not derived from ε, not climbed by the pilot.  `ToleranceAudit` can already audit a tighter `densityEps` the same way
(OpenWork 3A (b)).  So the survey runs every deck on the Becke mesh.

## 2. Hypotheses (written before any survey run)

From ΔH_ij = ∫w v_xc (δχ_i χ_j + χ_i δχ_j) + ∫w χ_iχ_j δv_xc with |δχ| ≤ sτ: r_H ~ s |v_xc| ∫|χ_j|, and r_E ~ r_H × the D-weighted,
sign-cancelling share of the diffuse functions.

- H1 (X for both): α_min, through ∫|χ| ∝ α^-3/4.  Predicted slope of log r_H on log α_min: about −3/4.
- H2 (Y for η_E): Γ-only vs a k mesh.  r_H is a max over blocks and our k meshes contain Γ, so it should not move; r_E averages over k and
  should fall on a mesh (Γ/k222 ≥ 2).
- H3 (Y for η_H): the functional, LDA vs GGA: PBE/LDA 1–3× in r_H.
- H4: cell size in diffuse decay lengths (δ√α_min): a big cell loosens the bound, r falls.
- H5 (expected nil): seed vs converged D, d elements beyond their α_min.

## 3. Survey (15 points)

Lane A's eps_route set, all on the Becke mesh, plus LiCoO₂ PBE k222 at a CONVERGED D (the `LiCoO2_R3m.r007` state, E −185.0731818,
restored warm) and LiCoO₂ PBE Γ at the seed D (land84 record).  All LDA except LiCoO₂.  H₂O and O₂ are MOLECULES IN A BOX (12 and 16
bohr), not solids.

| case | N | α_min | Γ only | d | η_H | η_E |
|---|---|---|---|---|---|---|
| H₂O box (molecule) | 3 | 0.022 | 1 | 0 | 0.76 | 0.41 |
| LiF k222 | 2 | 0.030 | 0 | 0 | 0.61 | 0.015 |
| Li bcc k444 (metal) | 1 | 0.030 | 0 | 0 | **1.84** | 0.061 |
| LiCoO₂ k222, converged (PBE) | 4 | 0.033 | 0 | 1 | 0.89 | 0.050 |
| LiCoO₂ Γ, seed (PBE) | 4 | 0.033 | 1 | 1 | 0.94 | 0.153 |
| NiO k222 | 4 | 0.060 | 0 | 1 | 0.50 | 0.022 |
| MnO k222 | 4 | 0.100 | 0 | 1 | 0.21 | 0.015 |
| MnO₂ dD / r015 (Γ) | 6 | 0.100 | 1 | 1 | 0.83 / 0.83 | 0.118 / 0.106 |
| TiO₂ k222 | 6 | 0.100 | 0 | 1 | 0.69 | 0.035 |
| Al k222 (metal) | 1 | 0.100 | 0 | 0 | 0.49 | 0.074 |
| Si k222 | 2 | 0.160 | 0 | 0 | 0.12 | 0.031 |
| Si16 (Γ) | 16 | 0.160 | 1 | 0 | 0.061 | 0.069 |
| NaF k222 | 2 | 0.245 | 0 | 0 | 0.17 | 0.005 |
| O₂ box (molecule) | 2 | 0.391 | 1 | 0 | 0.24 | 0.031 |

Fits (log10 η, coefficient ± SE, n = 15):

| model | η_H | η_E |
|---|---|---|
| α_min | slope **−0.76 ± 0.21**, R² 0.50, rms 0.28 dex | slope −0.56 ± 0.31, R² 0.20 |
| Γ only | +0.01 ± 0.22, R² 0.00 | +0.61 ± 0.19, R² 0.44 |
| d elements | +0.29 ± 0.20, R² 0.14 | +0.10 ± 0.25, R² 0.01 |
| α_min + Γ | Γ +0.05 ± 0.16, R² 0.50 | α −0.65 ± 0.20, **Γ +0.66 ± 0.15** (×4.6), **R² 0.70**, rms 0.25 dex |
| α_min + d | d +0.20 ± 0.15, R² 0.56 | d +0.03 ± 0.24 |
| α_min + cell (H4) | −0.16 ± 0.49 | −0.09 ± 0.60 |

![eta_H vs alpha_min](../diagrams/ImageTailEta_H.svg)
![eta_E vs alpha_min](../diagrams/ImageTailEta_E.svg)

## 4. The 2³ factorial at a fixed D

Factors: k (Γ / k222), functional (LDA + gth-lda / PBE + gth-pbe), D (seed = one iteration / converged), each arm on ONE stated grid set
per material (accuracy 0; Becke XC, Pulay on D, as a periodic GGA requires).  Three materials across α_min: NaF (0.245), Si (0.16), H₂O in a
12 bohr box (0.022; LiF's Li q1 basis block has no gth-pbe partner).  Effects are the high/low ratio averaged over the other factors:

| effect | NaF η_H | NaF η_E | Si η_H | Si η_E | H₂O η_H | H₂O η_E |
|---|---|---|---|---|---|---|
| Γ only | ×1.07 | **×9.8** | ×1.10 | **×6.5** | ×1.09 | **×110** |
| PBE | ×1.00 | ×1.20 | ×0.99 | ×1.01 | ×1.00 | ×0.96 |
| seed | ×0.97 | ×2.4 | ×1.00 | ×1.01 | ×1.09 | ×2.9 |
| largest interaction | ×1.03 | ×0.78–1.26 | ×1.00 | ×1.00 | ×1.01 | Γ×seed ×0.43 |

The seed effect on η_E lives at k222, where η_E is small (NaF 0.005 → 0.024, H₂O 0.0017 → 0.011); at Γ it is ≤ 2× on NaF and ×1.2 on H₂O.
LiCoO₂ k222 (§3) agrees: seed/converged r_H 0.85/0.89, r_E max 0.046/0.050.

A first pass let the pilot size each arm's grids (accuracy default), which put the eight arms of a material on different Becke meshes and
left the seed arms unable to settle a pilot; those NaF/Si logs are kept in `fac/pilot/` and not used.

## 5. Verdict on the hypotheses

- **H1 HOLDS for η_H**: η_tail,H ∝ α_min^(−0.76 ± 0.21), the predicted −3/4.  Half the variance; the rest is material scatter of ×1.9.
- **H2 HOLDS**: the k sampling leaves η_H alone (×1.07–1.10 by design, +0.05 ± 0.16 across materials) and sets η_E (×6.5–110 by design,
  ×4.6 across materials).  With α_min it explains 70% of η_E's variance.
- **H3 FALSIFIED**: PBE vs LDA moves neither η (×0.96–1.20).
- **H4 not supported** (cell size: coefficients within their SE of 0).
- **H5 HOLDS for η_H**; for η_E the seed matters only where η_E is already small (a k mesh).  d elements: a weak +0.2 ± 0.15 on η_H.

**So X and Y: η_tail,H(α_min); η_tail,E(α_min, Γ-only).**  Both are known at setup: α_min from the basis, Γ-only from the k mesh.

Worst points against the provisional defaults: **Li bcc k444 r_H 1.84 > η_tail,H 1.5** (τ = ε/1.5 delivers max|ΔH| 1.2 ε on it); the
largest η_E is H₂O-in-a-box Γ 0.41 (molecule) < 1/2, and among solids LiCoO₂ Γ 0.15.

## 6. The proposal (NOT landed: for a ruling)

Keep the bound; make each calibration a NAMED FORMULA in the setup-known X, fit plus the largest positive residual, times the 1.5 margin
already used:

- η_tail,H(α_min) = 1.5 × 0.143 α_min^−0.763 ≈ 0.21 α_min^−0.76.  At α_min 0.03 (Li, LiF, LiCoO₂): 3.1 (τ half of today's); 0.10 (MnO₂,
  TiO₂, Al): 1.24; 0.16 (Si): 0.87; 0.245 (NaF): 0.63 (τ 2.4× today's).
- η_tail,E(α_min, Γ) = 1.5 × 0.0167 α_min^−0.65 × 4.55^[Γ only].  Γ-only solids: LiCoO₂ 1.05, MnO₂ 0.51, Si16 0.37; k meshes 0.06–0.24 (τ
  2–8× today's 2ε).  The H₂O-box point (a molecule) asks 1.37.

Costs and risks: a smaller τ grows the images tables (+10–13% bytes from 2ε to ε/1.5 on LiCoO₂ / CoO₂, land84); a larger τ shrinks them.
The envelope is set by ONE point each (MnO₂ dD for η_H, Al for η_E), with 15 points; the fit's own scatter (×1.9) is the uncertainty.
The alternative is a constant cover: η_tail,H 1.84 × 1.5 ≈ 2.8 and η_tail,E 0.41 × 1.5 ≈ 0.6 (molecule-driven) or 0.15 × 1.5 ≈ 0.25 (solids).

## 7. The ruling and the SCF-pair check (2026-12-15)

User ruling, relayed by the controller: *land η_tail,H(α_min) = 0.21 α_min^−0.76 now; keep η_tail,E at ½ and first check it with full
SCF-to-SCF pairs on NaF k222 and LiCoO₂ k222, the measure that set ½*.  **η_tail,H LANDED** as `GridAccuracy::EtaTailMatrix(alpha_min)`
(constants `etaTailMatrixCoef` 0.21 / `etaTailMatrixPower` 0.76, this record at the declaration; a stated `imageTailMatrix` > 0 replaces
it).  A geometry run's re-bind (`SolidSetup::ImageTailScreenFor`) reads α_min off the built basis (`MakeResolution(1e-10).coarseCutoff`,
as the setup reads α_max) and its `ImageTailScreen` policy row prints rigorous ε, the formula, α_min, η and τ.

**The SCF pairs** (|E(τ) − E(1e-12)| / (τ N_atoms), each E a CONVERGED SCF on the same grids, beside the fixed-D first-order audit):

| case | τ 1e-6 | 1e-5 | 1e-4 | 1e-3 |
|---|---|---|---|---|
| NaF k222 LDA, SCF pairs (land84, `NaF/lane-s-imagecut/naf_k222_t*.log`) | 0.024 | 0.023 | 0.0009 | 0.0078 |
| NaF k222, fixed D (`naf_k222_dhaudit.log`) | 0.024 | 0.023 | 0.0010 | 0.0077 |
| LiCoO₂ k222 PBE, SCF pairs (`anchors/lane-s-etatail/licoo2_k222_scf_t*.log`, warm from r007, 6 iterations each) | 0.022 | 0.0084 | **0.050** | 0.0005 |
| LiCoO₂ k222, fixed D at r007's D (`licoo2_k222_conv.log`) | 0.022 | 0.0084 | 0.050 | 0.0003 |

At a converged D the two measures AGREE (to < 1% wherever ΔE stands above the SCF noise), as the variational principle says: the SCF
relaxation of D is second order.  The ~2× of §1 was the land84 LiCoO₂ Γ "SCF" points: ONE-iteration runs from the seed D (NMaxIter 1,
[F,D] 4.3), where D_1 itself depends on H(τ) and the energy is not stationary -- not a measure any energy client sees.  So the fixed-D
survey is the right measure for η_tail,E, and the provisional ½ rests on a non-converged point: the converged k222 solids deliver
0.024-0.050, 10-20× under it.

## 8. The η_tail,E ruling, and the landing (2026-12-15)

User, on the four plots of §4 (relayed verbatim by the controller): *"The gamma plot for E looks good. The other 3, H/Gamma and multi k plots
still do not look very convincing. Clearly something other than alpha_min is causing all the scatter."*  The controller's reading: land both
§6 formulas now as PROVISIONAL covers (the user's earlier "Nothing wrong provisional values until we get a better handle on what X and Y
are" still holds), and find the second factor next.

**η_tail,E LANDED** as `GridAccuracy::EtaTailEnergy(alpha_min, gammaOnly)` = 0.025 α_min^−0.65 × 4.55^[Γ only] (constants
`etaTailEnergyCoef` / `etaTailEnergyPower` / `etaTailEnergyGammaFactor`, this record at the declaration: fit 10^−2.31, largest residual
10^0.53 (Al k222), margin 1.5).  A stated `imageTailEnergy` > 0 replaces the formula, which retires the ½ default.  Both declarations
now say which fit convinces (E at Γ) and which are covers over unexplained scatter, and they point to the second-factor row (OpenWork 3A).

**Where α_min is read**: from the basis FILE AS WRITTEN (the recipe with its trim cleared, `ImageTailAlphaMin` in SolidSetup.C), by a
probe build.  The energy screen is resolved BEFORE the run basis exists (the recipe binds it), so a probe is needed there anyway.  Reading
the untrimmed file gives the same α_min before the vet decides the trim (`Resolve`) and after it (`ImageTailScreenFor`).  It is the smaller
α_min, so the tighter screen.  The survey's α_min were read off the run bases, and only trimmed decks can differ.  **Γ only** = one
unshifted k point (`IsGammaOnly`).

What moves: every energy run with an accuracy target.  At ε 1e-5 the energy τ goes from 2ε to ε/η_E: a k mesh at α_min 0.03-0.25 gets τ 4-16ε
(a looser screen, fewer images); a Γ-only cell with diffuse functions (LiCoO₂ Γ 1.04) gets τ ≈ ε (tighter).


## 9. The second factor: hypotheses (written 2026-12-15, BEFORE any new run or fit)

The task (OpenWork 3A, the second-factor row): α_min explains half of η_tail,H's variance and, off Γ, little of η_tail,E's.  Find what else
sets them.  The controller's candidates: α_min·L² (shortest lattice vector, or V^(1/3)); the number of images inside τ; the k-mesh density or
the nearest image under the k-sum; Z_ion / hardness; the raster spacing.

**⚠ Honesty about independence.**  These hypotheses were formed AFTER the §4 survey table was published, so the survey cannot test them
independently: it is a consistency check only.  The test is the factorial in §9.4, whose points are new.

### 9.0 A data correction first (not a hypothesis)

**LiF's α_min is 0.0857, not 0.03.**  The deck autoTrims: the vet stage removed Li l=0 {0.03} (`s_lif.log`, "[basis trim] vet stage:
trimmed Li l=0 {0.03}"), and `analyze.py` took the first `alpha_min=` line, which is printed before the trim.  No other survey deck trims.
The landed formulas still cover the corrected point (η_H 0.21·0.0857^−0.76 = 1.36 ≥ 0.61; η_E 0.025·0.0857^−0.65 = 0.124 ≥ 0.015).  Every
refit below uses 0.0857.  Inputs gathered without fitting: every survey basis's most diffuse function is an s shell (Li 0.03, Mn 0.10,
Ni 0.06, O 0.39, ...), so the angular momentum of the diffuse function has no contrast here and is dropped as a candidate.

### 9.1 Hypotheses for η_tail,E (off Γ)

**H6 (primary): the Born–von Kármán supercell, measured in diffuse decay lengths, replaces the Γ flag.**
- WHY.  A k mesh n₁×n₂×n₃ makes every real-space quantity periodic on the BvK supercell.  A dropped image at R therefore aliases onto
  R mod (BvK lattice), where it meets D(R) at that short vector.  At Γ every image aliases onto R = 0, where D is largest.  So the energy
  error is set by how far the nearest aliased image lies, in decay lengths of the diffuse function, not by "Γ or not".
- REGRESSOR.  x_BvK = d_BvK √α_min, with d_BvK the shortest vector of the BvK supercell (Γ: the cell's own shortest vector).  This is the
  controller's "nearest image under the k-sum", and it subsumes α_min·L².
- PREDICTIONS.
  - log η_E ≈ c + p log α_min + q x_BvK (or q log x_BvK), with q < 0.  It fits better than the Γ flag (R² ≥ 0.80 against 0.70), and the Γ flag
    adds nothing beside it (|coefficient| < 1 SE).
  - **The identity (§9.4 F1)**: Si16 at Γ and Si k222 have the same BvK supercell, so at the same D their ΔE per atom must AGREE.  If they
    do not, H6 is wrong, or the screen treats a supercell and a Bloch sum differently, which would be a defect to chase.  (The survey's
    Si16 and Si points are separately converged decks, not the same D, so they do not decide this.)
  - η_E falls with n at fixed material: NaF k111 > k222 > k333 > k444.
- FALSIFIED if q ≥ 0 or |q| < 2 SE, or if F1 differs beyond the SCF noise of the two D's.

**H6b (secondary): metals alias more than insulators.**
- WHY.  D(R) decays exponentially in an insulator and only algebraically in a metal, so an aliased image at a given x_BvK meets a larger D
  in a metal.
- PREDICTIONS.  At fixed x_BvK, the metals (Al, Li) sit above the H6 fit and the wide-gap insulators (NaF, LiF, MnO, NiO) below it.  In F2,
  Al's η_E falls with n more slowly than NaF's.
- REGRESSOR.  A metal flag (a gap regressor is better if the logs give one).
- FALSIFIED if the metal coefficient is < 2 SE, or if Al's and NaF's slopes in n agree within their scatter.

### 9.2 Hypotheses for η_tail,H

Background.  η_H is a max over blocks, and every k mesh here contains Γ, where all images are coherent.  So the BvK supercell should NOT
set η_H (H2 held: the Γ flag gives +0.05 ± 0.16).  The scatter is in what the coherent tail is integrated against.

**H7 (primary): the XC KERNEL term grows at low density.**
- WHY.  ΔH_ij = ∫ w v_xc (δχ_i χ_j + χ_i δχ_j) + ∫ w χ_i χ_j f_xc δρ.  The first term scales as |v_xc| ~ n^(1/3); the second as
  f_xc ~ n^(−2/3).  Diffuse tails live in low density (interstitial, vacuum), where the kernel term dominates.  This is consistent with the
  largest points (Li bcc metal, n̄ ≈ 0.007; the H₂O box, mostly vacuum).
- REGRESSOR.  log n̄ with n̄ = N_val/V, the mean valence density (a low quantile of ρ on the mesh is better if the run can print it).
- PREDICTIONS.
  - Negative slope in log n̄, near −2/3 if the kernel term dominates, after α_min.
  - **The box arm (§9.4 F3)**: the same H₂O molecule in a 12 and a 16 bohr box (α_min, D and molecule all fixed, more vacuum) gives a
    LARGER η_H in the bigger box.  The slack reading (H4: a bigger cell makes the bound looser) predicts the OPPOSITE, so F3 separates the two.
- FALSIFIED if the slope is > −0.2 or within 2 SE of 0, or if F3's 16 bohr box reads η_H ≤ the 12 bohr box's.

**H8 (alternative to H7): the neighbour cores, i.e. Z_ion / hardness** (controller: lane A found η_H(V_long) tracks Z_ion).
- WHY.  The dropped tail of a diffuse function reaches neighbouring atoms, where v_xc follows their (semi)core density.
- REGRESSOR.  log of the largest Z_ion in the cell; as a check, log α_max (the hardest exponent, a proxy for core density).
- PREDICTION.  A positive slope.
- FALSIFIED if |coefficient| < 2 SE beside α_min.  H7 and H8 predict OPPOSITE signs for a dense transition-metal oxide against a light
  metal, so at most one of them can hold.

### 9.3 Expected nulls, kept as checks

- **H9: the number of images inside τ does not matter beyond α_min.**  N_img ∝ (ln(1/τ)/α_min)^(3/2)/V grows ×2.8 from τ = 1e-3 to 1e-6.
  r_H(τ) and r_E(τ) are already logged per τ, so the within-material check needs no runs.  PREDICTION: r_H varies ≤ ×1.3 across τ at fixed
  material.  FALSIFIED if r_H tracks N_img (a slope ≥ 0.5 in log N_img within materials).
- **H10: the XC mesh (raster spacing) does not matter.**  The audit compares at a fixed mesh, and the dropped tail is smooth on it.  The
  survey's meshes differ: NaF (nR 20, L 24), H₂O (30, 17), LiCoO₂ (50, 23), the rest (40, 29).  PREDICTION: NaF re-audited at (40, 29)
  gives η_H and η_E within ×1.2 of (20, 24).  FALSIFIED beyond ×1.5.

### 9.4 The design

Every arm is a fixed-D `gpwprobe routing-audit DECK i:1e-6 i:1e-5 i:1e-4 i:1e-3 --run-eps 0` with the run at imageTailEps 1e-12, on the
Becke mesh, as in §4.  Each point is a converged state.  All arms are small cells, minutes each, through the heavy slots, and run only
after land89 is in.

| arm | points | isolates | tests |
|---|---|---|---|
| F1 identity | Si k222 and Si16 Γ, same grids per atom, both converged to [F,D] ≤ 1e-8 | BvK supercell fixed, cell vs k sum | H6 (equal η_E), and a possible screen defect |
| F2 BvK scan | NaF and Al at k111 / k222 / k333 / k444 | x_BvK at fixed material; insulator vs metal | H6 (slope q), H6b (slopes differ) |
| F3 box | H₂O in 12 and 16 bohr boxes, Γ | vacuum (n̄) at fixed molecule and α_min | H7 vs the slack reading |
| F4 trim | Li bcc k444 with and without Li s 0.03 (as LiF's vet removes it) | α_min within one material | that α_min is not a proxy for the material |
| F5 mesh | NaF k222 at Becke (20, 24) and (40, 29) | mesh at fixed everything | H10 |

**Decision rule.**  A candidate WINS if all of these hold:
1. added to α_min (for η_E: in place of the Γ flag), it raises R² on the corrected survey plus the new points by ≥ 0.15;
2. its coefficient exceeds 2 SE, with the same sign in every leave-one-out refit;
3. the arm that isolates it moves r in the predicted direction by ≥ ×1.5.

Then both formulas are refit with the winner, each kept as a named calibration with its record at the declaration, and the user's three
unconvincing plots (η_H against α_min, η_H coloured by Γ, η_E on k meshes) are redrawn against it: the collapsed η/α_min^p against the
winner's regressor, beside the residuals.  If no candidate wins, the covers stay and the row records which candidates the data ruled out.

### 9.5 The arms' results, and a POST-HOC candidate pre-registered for confirmation (written 2026-12-15, before F6 runs)

Run data: `~/Code/qchem6-runs/anchors/lane-s-etatail/fac2/` (decks, `run.sh`, `s_*.log`); fits `fit2.py` (all 24 points), `fit3.py` (η_H,
one point per material/basis/cell), `h9.py`.  Every arm converged; LiF at α_min 0.0857 throughout.

| arm | result | verdict |
|---|---|---|
| F1 identity | Si16 Γ and Si k222 share D (Etot/atom equal to 1e-10 Ha) and the mesh per atom, yet ΔE/atom differs ×1.4–2.3 at every τ.  Not a screen defect: the bound is pointwise PER LATTICE SUM, a supercell function sums over 8× fewer images, so its reach is shorter and the two drop different images.  Si16 at τ/2 matches Si k222 at τ within 0.98–1.16; at τ/N_cell = τ/8 it reads 0.30–0.48 (log-log interpolation in τ) | H6's identity cannot hold exactly; the per-primitive-cell renormalisation (controller check (i)) over-corrects ×3 |
| F2 BvK scan | max\|ΔH\| is k-INDEPENDENT (NaF 1.675e-4 at τ = 1e-3 for k111..k444; Al 4.6–5.6e-4).  η_E: NaF k111 0.090, k222 0.0053, k333 0.0055, k444 0.0056 (FLAT past k222); Al k111 0.25, k222 0.074, k333 0.007, k444 0.028 (non-monotone, smeared metal, ΔE sign-changing) | H6 FALSIFIED: η_E does not fall with n past k222; the Γ effect is a STEP (Γ-only against any mesh), not a smooth function of x_BvK.  Controller check (ii): neither N_k nor 1/w_min (both predict ×27 / ×64 at k333 / k444).  H6b: metal coefficient 0.0 ± 0.2, falsified |
| F3 box | H₂O 12 → 16 bohr: η_H 0.759 → 0.597 (×0.79) | H7 FALSIFIED (it predicted a rise); direction of the slack reading |
| F4 trim | Li bcc α_min 0.03 → 0.0857: η_H 1.84 → 0.47 (×3.9), η_E 0.061 → 0.016 | α_min moves η within one material, so it is not a material proxy; Li's high η_H is its α_min |
| F5 mesh | NaF k222 Becke (20, 24) → (40, 29): η_H 0.167 → 0.166; η_E 0.0053 → 0.0026 | H10 holds for η_H.  η_E moves ×0.49, but NaF k222's ΔE is sign-changing at the 1e-7 Ha level (cancellation noise), so this is noise, not a mesh law |
| H9 | within material, slope of log r_H on log N_img: median −0.37 (falsifier ≥ +0.5); the ≤ ×1.3 spread prediction failed for 8/15 (NaF ×2.25, O₂ box ×9.7) | the null holds in direction; the spread prediction was too tight |

Fits (24 points; for η_H the replicas are dropped, see `fit3.py`):
- η_E: the Γ flag stays (ΔR² +0.45, 7.2 SE).  log x_BvK alone passes rules 1–2 (ΔR² +0.19, 3.1 SE) but fails rule 3 (F2 flat), and beside the
  Γ flag it adds nothing (1.3 SE).  log n̄ (H7) 1.0 SE, log Z_max (H8) 0.1 SE.  **No candidate wins for η_E; the landed Γ factor stands.**
- η_H (15 points, one per material/basis/cell): every PRE-REGISTERED candidate fails rule 1 (n̄ +0.01, Z_max +0.01, α_max +0.02, metal +0.05).

**The post-hoc candidate (NOT pre-registered: found in `Orbital_IBS::BindImageScreen` after the arms were in).**  The bound places every
mesh point anywhere within δ, the centred cell's circumradius, and evaluates each image's envelope at |R| − δ.  Its slack should then
grow with δ√α_min, the cell in diffuse decay lengths.  On the 15 points:
log η_H = −0.15 − 0.20 log α_min − 1.04 (±0.34) log(δ√α_min): R² 0.48 → 0.70, max|res| 0.62 → 0.43 dex, sign stable under leave-one-out.
α_min itself drops out (−0.20 ± 0.24): ONE dimensionless number carries η_H.  It reproduces the two arms that changed the cell: Si16/Si
(δ ×2.00, predicted ×0.49, measured ×0.51) and the H₂O box (δ ×1.33, predicted ×0.76, measured ×0.79).  Both were in the fit, so they
are consistency, not confirmation.

⚠ **If it confirms, it is a RIGOROUS-side finding, not a calibration** (controller, 2026-12-15).  η_H ∝ 1/δ says the delivered error does not
grow with the cell while the bound's slack does: the bound, not the physics, carries δ.  The fix it points to is a TIGHTER BOUND (reduce each
point into its own atom's region instead of the whole cell's circumradius), with η_H then re-measured, not a δ term folded into η_H.  The
rigorous/empirical split in `GridAccuracy` moves, and the record must say so.

**F6, pre-registered confirmation (predictions written before the runs).**  Supercells, where δ changes and the material, basis and D do
not (η_H is k-independent, F2, so the k mesh is the BvK-equivalent one for convenience).  Prediction η_H(super)/η_H(prim) = (δ_s/δ_p)^−1.04,
2 SE band from the slope ±0.68:

| point | δ_p → δ_s (bohr) | predicted η_H | ratio (2 SE band) |
|---|---|---|---|
| Si 2×1×1, k(1,2,2) | 8.89 → 12.03 | 0.088 | ×0.73 (0.90..0.59) |
| Si 2×2×1, k(1,1,2) | 8.89 → 14.96 | 0.070 | ×0.58 (0.83..0.41) |
| Al 2×2×2, Γ | 6.63 → 13.26 | 0.226 | ×0.49 (0.78..0.30) |
| NaF 2×2×2, Γ | 7.56 → 15.12 | 0.082 | ×0.49 (0.78..0.30) |

CONFIRMED if all four ratios fall inside their bands and Al and NaF (new materials for this test) both move ≥ ×1.5 (rule 3).  FALSIFIED if
either 2×2×2 reads above ×0.78.

### 9.6 F6 CONFIRMS: η_H is set by the bound's slack, δ√α_min (2026-12-15)

The four pre-registered supercells (§9.5), η_H(super)/η_H(prim), measured against predicted (2 SE band):

| point | predicted | measured | in band |
|---|---|---|---|
| Si 2×1×1 | ×0.73 (0.90..0.59) | ×0.60 (0.072) | yes |
| Si 2×2×1 | ×0.58 (0.83..0.41) | ×0.66 (0.079) | yes |
| Al 2×2×2 | ×0.49 (0.78..0.30) | ×0.58 (0.272 against 0.465) | yes, moves ×1.7 |
| NaF 2×2×2 | ×0.49 (0.78..0.30) | ×0.47 (0.079 against 0.168) | yes, moves ×2.1 |

All four in band, both new materials move ≥ ×1.5: the decision rule's three conditions hold.  Refit on 19 points (one per
material/basis/cell, `fit4.py`): **η_H = 1.54 x_δ^−1.41 (±0.20), x_δ = δ√α_min, R² 0.74** against 0.53 for α_min alone; beside x_δ, α_min adds
nothing (−0.20 ± 0.24).  The largest residual is the O₂ box (+0.52 dex), the only spin-polarised molecule.  The Γ colour no longer separates
(the user's second plot), and the supercells sit on the line with the primitive cells.

η_E (the user's third plot): no candidate wins; F2 shows a STEP between Γ-only and any k mesh (NaF flat k222..k444), so the landed Γ factor is
the right shape.  x_δ beside the Γ flag adds nothing to η_E (1.0 SE).

Plots: `doc/diagrams/ImageTailEta_SecondFactor.svg` (η_H against α_min, before; η_H against x_δ coloured by Γ, after; η_E across k meshes).

**What it means, stated plainly.**  The delivered max|ΔH| per τ falls as the CELL grows in diffuse decay lengths, at fixed material, basis
and D (F6).  Nothing physical shrinks with the cell; the bound's slack grows with it (every point is assumed anywhere within δ of the
centre, each image read at |R| − δ).  So x_δ is the RIGOROUS side's looseness, not a calibration of the physics.  Two ways to use it, a
design choice for the user:
1. TIGHTEN THE BOUND: reduce each mesh point into its own site's region (the Becke mesh is site-centred) so δ becomes a per-site radius,
   then re-measure η_H, which should lose most of its x_δ dependence and scatter.  Rigorous stays rigorous; the calibration shrinks.
2. CALIBRATE ON IT: η_tail,H(x_δ) = 1.54 x_δ^−1.41 with a cover at the max residual (×3.3 → 5.07 x_δ^−1.41).  Cheaper, but it folds a known
   bound slack into the empirical side, which the house rule (CLAUDE.md, rigorous vs empirical) argues against.
The landed covers stay until that choice is made: η_tail,H = 0.21 α_min^−0.76 covers every F2–F6 point (e.g. NaF 2×2×2 0.079 ≤ 0.61).

### 9.7 A against B, measured (2026-12-15; user: "Would it make sense to look at graphs for A and B and then decide?")

Measurement only, no production code.  `boundA.py` re-evaluates the bound for the same points from the banked max|ΔH| (only the denominator
changes): at each run's reaches ρ_f(τ) (set by the landed δ bound) it computes the guarantee a tighter bound gives, τ_A = max over functions f
and mesh sites A of n_f T_A(ρ_f), η_H,A = max_τ max|ΔH|/τ_A.  Reconstruction check: the landed denominator re-computed this way gives η within
3-12% of the banked η_H (the discreteness of the reach).  Three tightenings:
- **A1, δ → the lattice's Wigner-Seitz radius**: the same proof with s reduced into the WS cell instead of the centred parallelepiped.
- **A2, per site, Voronoi region**: a point on site A is within u_A of A, each image read at |A − B − R| − u_A.  Valid only for a STRICT
  partition (the mesh does not have one).
- **A2', per site, today's Becke kept region** (w ≥ 1e-15): u_A ≈ 5.5-7.7 bohr, larger than A2's 3.2-4.4 (the floor keeps points nearly to the
  neighbour).

19 points (as `fit4.py`), `fitAB.py`, figure `doc/diagrams/ImageTailEta_AvsB.svg`:

| | spread max/min | best one-factor fit | R² | cover (max residual) |
|---|---|---|---|---|
| B: landed bound | ×30 | 1.54 x_δ^−1.41 | 0.74 (α_min 0.53) | ×3.3 |
| A1: WS radius | ×28 | 0.072 α_min^−0.84 | 0.52 (x_δ 0.59) | ×3.2 |
| A2: per-site Voronoi | ×18 | 0.135 α_min^−0.71 | 0.47 | ×3.3 |
| A2': per-site Becke kept | ×19 | 0.072 α_min^−0.80 | 0.56 | ×2.6 |

**A does not collapse the scatter.**  Per site, the supercell dependence goes, as §9.6 predicted (Si prim/2×1×1/2×2×1/16: 0.24/0.27/0.34/0.28;
NaF 0.31/0.35; Al 0.87/1.07).  But a material spread of ×18 remains, and it does not follow α_min well (R² 0.47): LiCoO₂ 4.3, NiO 2.4, Li 2.3
against NaF 0.31 and Si 0.24.  So the slack x_δ was measuring is removed, and what is left is a second, material-dependent looseness that this
survey does not explain.  On these points B's x_δ law is the better single-factor description (R² 0.74), with the same ×3.3 cover.

**O₂ in a box (the user: "a trouble maker"), the §9.6 largest residual (+0.52 dex).**  Probes (`fac3/`, same box, audit as the survey):
O₂ UNPOLARISED 0.229 against the triplet's 0.239 (so not spin); F₂ (same basis file, closed shell) 0.228, +0.39 dex; N₂ (VALENCE_LOWQ_ALN) 0.148,
+0.22 dex.  Every compact closed-shell molecule in the 16-bohr box sits above B's line, so the cause is the MOLECULE-IN-BOX regime at large x_δ
(x_δ 7-9, where no crystal point lies: the δ slack there is vacuum, not images), not spin.  Under A the molecules do not move (their sites'
regions reach the box edge: u_A 12.8 against δ 13.9).

**Code cost.**  A1: one line plus a covering-radius routine in `Orbital_IBS::BindImageScreen` (`src/BasisSet/Gaussian/PG_Cart/Imp/
IrrepBasisSet.C`), no face change, proof unchanged.  A2/A2': `ToleranceBinding::BindImageScreen(cell, tau)` (`src/BasisSet/Gaussian/Lattice/
LatticeSum1E.C`, not a tier-1 hub) must also take the sites and their region radii from the mesh, and `PG_Cart_MnD::ImageTailBound` sums over
the shifted lattice |A − B − R|; the reach can stay per function (the max over sites), so the XC table builders are untouched.  A2 also needs a
strict partition (SSF) or a stated weight floor in the bound.  `GPWTolerances` itself only carries τ and is not touched by either.

### 9.8 The ruling, and what landed (2026-12-15)

The user, on the §9.7 figure: *"The A2 graph does not look as good as the B graph (as also indicated R).  I am not why reducing the spread
matters, we have a slop variable to soak up some of that.  I am thinking for now we should treat molecules in big boxes separately."*  So B, in
two regimes; A is not pursued (§9.7 is the record of why).

**η_tail,H(x_δ, regime)**, `GridAccuracy::EtaTailMatrix` (fit × largest positive residual × 1.5 margin, as §6):

| regime | points | fit | R² | × max residual | landed | held flat below |
|---|---|---|---|---|---|---|
| FILLED (crystals) | 16 | 1.905 x_δ^−1.66 (±0.20) | 0.83 | ×2.00 (LiCoO₂) | **5.7 x_δ^−1.66** | x_δ 0.94 (Li bcc) |
| VACUUM (molecules in boxes) | 6 | 1.025 x_δ^−0.76 (±0.13) | 0.90 | ×1.22 (O₂) | **1.88 x_δ^−0.76** | x_δ 1.53 (H₂O 12 bohr) |

Dropping the molecules from the crystal fit takes R² 0.74 → 0.83 and the cover ×3.3 → ×2.0 (the O₂ residual set the old one).  Below the
smallest measured x_δ the law would loosen the screen past anything measured, so it is held flat there; above the largest it keeps tightening.

**The selector** (`ImageTailRegimeOf`, policy ImageTailScreen, reported on its row): the cell's largest empty sphere over its nearest-neighbour
distance (`MeasureCellVoid`: a 24³ fractional scan, images ±2), VACUUM above `kVacuumCellVoidRatio` = 2.5.  Measured on every survey cell:
crystals 0.64 (Li bcc) .. 1.00 (Si supercells), molecules 4.8 (F₂) .. 6.8 (H₂O, 16 bohr).  A misread is one-sided: at large x_δ the filled curve
is the lower, so a vacuum cell read as filled is screened tighter (time, not accuracy); a lone atom in a box (its neighbour is its own image,
ratio 0.87) reads FILLED on purpose.  Unmeasured: a slab with a vacuum gap.

**A geometry client takes max(η_tail,H, η_tail,E)** (`GridAccuracy::ImageTailEta`): it consumes its energy too, so its screen is never
looser than an energy run's.  The max binds on η_tail,E only where the x_δ law has fallen under the Γ-only energy cover (a large cell at Γ: a
bcc Na test cell at a = 20 bohr, 0.37 against 0.54); in the survey the energy cover binds on the three large Γ supercells (Si16, Si 2×2×1, NaF 2×2×2: x_δ ≥ 6, 0.20-0.29 against 0.29-0.37).

**η_tail,E is unchanged** and does not read the regime: the molecules are covered by the Γ branch (H₂O 0.41 / 0.32 against 1.37, F₂ 0.16
against 0.26, the tightest at ×1.6, O₂ 0.031 and N₂ 0.010 against 0.21 / 0.25).

**What B leaves** (OpenWork §3): with the slack removed per site (§9.7 A2) the delivered η still spans ×18 across materials (LiCoO₂ 4.3, NiO
2.4, Li 2.3 against Si 0.24, NaF 0.31), unexplained by α_min.  B soaks it into the cover; its cause is open.
