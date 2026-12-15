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

