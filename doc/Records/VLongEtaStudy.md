# The V_long η study (lane A, OpenWork 3A η campaign) — RECORD

Lane A, 2026-12-14; gpwprobe built 2026-12-12 on lane-a-deckfixes (main at land70 + the held α_max rule edits, which do not touch V_long).  Asked by the user
(2026-12-12): *"Yes, add η_vlong to lane A's campaign"*.  The write-up follows lane S's `ImageTailEtaStudy.md` (controller 2026-12-14).
It changes NO default: §6 is for a ruling.

Data, scripts and fits: `~/Code/qchem6-runs/anchors/lane-a-etavlong/x16/` (`scan2.sh`, `scan2b.sh`, `HYPOTHESES.md`, `analyze.py`,
`analyze.json`, one `<case>.log` per case).  Scan 1 (`../scan.sh`, `../<case>.{A,B}.log`) is kept and NOT used (§1).

## 1. What is measured

`vlocEps` is the routing tolerance of the long-range local PP (`MakeLocalPPLong`'s harmonic rule: each (pair, offset) goes to a level whose
spectral tail, relative to the pair's own contribution, is bounded by vlocEps).  The default derives it as ε / `vlocRoutingEta` with
`vlocRoutingEta` = 10 (`GridAccuracy`, measured 2026-11-02: max 6 per cell energy, MnO; 1.7 per matrix element, Si; × 1.5, rounded).
At a FIXED D, `gpwprobe routing-audit DECK v:EPS… --run-vloc 1e-11` rebuilds V_long at each reference vlocEps and reports, per term:

- r_H = max_ij |ΔH_ij| / vlocEps (the geometry client's measure)
- r_E = |ΔE| / (vlocEps N_atoms) (the energy client's measure, per atom)

η = max over vlocEps ∈ {1e-3 … 1e-9} of the r whose delivered error is ≥ 10× the FLOOR, the run-vs-reference offset read at 1e-9.  A case
with no such point is CENSORED (an upper bound 10 × floor / 1e-3).

**Scan 1 was confounded and is not used.**  With the V_long raster at the ball's own (x 0) vlocEps also sized each reference's raster:
predicted aliases reached 1e-3 … 1.8e-2 (NiO, MnO₂ dD, MnO), exactly the cases that read large η (23, 2.9, 1.5 per atom), and where the
aliases were small |ΔH| was constant across vlocEps (the run and the references sat on different rasters).  Its config B (pair routing
1e-2) was refused at setup on Li, NiO and MnO₂ dD (policy QuotientRange) and swamped V_long elsewhere.  **Scan 2 STATES the V_long raster**
(`accuracy 0`, `vlocRasterX 16`, every reference alias ≤ 1.1e-7, most ≤ 5e-8), holds pair routing at production 1e-7, and runs NaF, Al,
LiF and the O₂ box with `densityEcut` stated at 2 α_max (policy DensityBall refuses an automatic ball under accuracy 0).

⚠ The 2026-11-02 calibration was measured on the pilot's ball audit, i.e. on the ball's own rasters: it may carry the same confound.

## 2. Hypotheses (written before any scan-2 result: `HYPOTHESES.md`)

Ṽ(G) ∝ −Z_ion exp(−G² r_loc²/2)/G² against the pair transform exp(−G²/4p): the dropped tail scales with Z_ion, the pair's G extent
(p ≤ 2 α_max) and the core width r_loc.

- H1 (X for η_H): α_max.  Expected slope > 0.
- H2 (X): PP hardness 1/r_loc² of the hardest species; min(2 α_max, 2/r_loc²) if the product sets the cut.
- H3 (prefactor): Z_ion of the hardest species, expected slope ≈ +1.
- H4 (Y for η_E): Γ-only vs a k mesh (lane S's η_tail,E: ×4.6 at Γ).  Expected r_H unmoved, r_E higher at Γ.
- H5 (expected nil): molecule in a box beyond H4.

## 3. Survey (13 points)

All LDA, gth-lda-valence.  H₂O (12 bohr) and O₂ (16 bohr) are MOLECULES IN A BOX, not solids.  Z_ion and 1/r_loc² are the hardest
species' (Li q1, Na q1, Ti q4, Mn q7, Ni q10; F 7 with r_loc 0.219 is the hardest core in the set).

| case | N | Γ only | α_max | 1/r_loc² | Z_ion | η_H | η_E | floor \|ΔH\| | floor \|ΔE\| |
|---|---|---|---|---|---|---|---|---|---|
| Li bcc k444 (metal) | 1 | 0 | 2 | 1.6 | 1 | 0.23 | 0.013 | 1e-10 | 5e-14 |
| Si k222 | 2 | 0 | 2 | 5.2 | 4 | 0.77 | 0.38 | 7e-10 | 6e-11 |
| Si16 (Γ) | 16 | 1 | 2 | 5.2 | 4 | 0.77 | 0.38 | 7e-10 | 5e-10 |
| Al k222 (metal) | 1 | 0 | 4 | 4.9 | 3 | 1.00 | 0.00076 | 5e-10 | 6e-10 |
| H₂O box (molecule) | 3 | 1 | 12 | 25 | 6 | 0.79 | 0.31 | 5e-10 | 2e-12 |
| O₂ box (molecule) | 2 | 1 | 18 | 16.3 | 6 | 3.57 | 0.068 | **2.3e-5** | 2e-8 |
| TiO₂ k222 | 6 | 0 | 36 | 16.3 | 6 | < 4e-5 (censored) | < 4e-5 (censored) | 4e-9 | 2e-8 |
| MnO k222 | 4 | 0 | 36 | 16.3 | 7 | 0.84 | 0.0022 | 2e-9 | 6e-9 |
| MnO₂ r015 (Γ) | 6 | 1 | 36 | 16.3 | 7 | 0.82 | 0.0028 | 2e-9 | 2e-9 |
| MnO₂ dD (Γ) | 6 | 1 | 36 | 16.3 | 7 | 0.82 | 0.0028 | 9e-9 | 4e-9 |
| NaF k222 | 2 | 0 | 40 | 20.9 | 7 | **4.46** | 0.015 | 5e-9 | 9e-9 |
| LiF k222 | 2 | 0 | 40 | 20.9 | 7 | 4.14 | 0.014 | 6e-9 | 1e-8 |
| NiO k222 | 4 | 0 | 44 | 16.3 | 10 | 2.20 | 0.055 | 4e-10 | 1e-10 |

Fits (log10 η, coefficient ± SE, n = 12, TiO₂ censored out):

| model | η_H | η_E |
|---|---|---|
| α_max | slope +0.41 ± 0.17, R² 0.37, rms 0.29 dex | −0.63 ± 0.48, R² 0.15 |
| 1/r_loc² | +0.71 ± 0.24, R² 0.46, rms 0.27 | −0.09 ± 0.81, R² 0.00 |
| Z_ion | **+0.97 ± 0.34**, R² 0.45, rms 0.27 | +0.04 ± 1.12, R² 0.00 |
| min(2α_max, 2/r_loc²) | +0.58 ± 0.20, R² 0.46 | −0.66 ± 0.64, R² 0.10 |
| Γ only | −0.08 ± 0.23, R² 0.01 | +0.42 ± 0.56, R² 0.05 |
| molecule | +0.17 ± 0.31, R² 0.03 | +1.01 ± 0.69, R² 0.18 |
| α_max + Z_ion | α +0.13 ± 0.28, Z +0.75 ± 0.60, R² 0.46 | α −1.85 ± 0.69, Z +3.29 ± 1.50, R² 0.44 |
| α_max + 1/r_loc² | α +0.07 ± 0.33, h +0.62 ± 0.52, R² 0.46 | α −2.32 ± 0.78, h +3.07 ± 1.22, R² 0.50 |
| Z_ion + Γ | Z +1.05 ± 0.34, Γ −0.20 ± 0.18, R² 0.52 | Z −0.14 ± 1.18, Γ +0.44 ± 0.60, R² 0.06 |

![eta_vlong vs Z_ion](../diagrams/vlong_eta.png)

## 4. Verdict on the hypotheses

- **H3 HOLDS for η_H, but not uniquely**: η_vlong,H ∝ Z_ion^(0.97 ± 0.34), the predicted +1, half the variance.  H1 and H2 explain as much:
  the three are collinear in this set (heavy, hard and high-Z_ion go together), and no two-X fit separates them (each second coefficient
  within ~1 SE of 0).  At one Z_ion the scatter is large: at Z_ion 7, NaF / LiF (F, the hardest core) 4.1–4.5 vs the Mn oxides 0.82–0.84.
- **H4 FALSIFIED for η_vlong**: Γ-only moves neither η (η_H −0.08 ± 0.23, η_E +0.42 ± 0.56; Si k222 vs Si16 Γ identical to 3 digits).
  Unlike η_tail,E there is no k average for V_long's error to cancel in.
- **H5 nil for η_H** (+0.17 ± 0.31); η_E's +1.0 ± 0.7 rests on H₂O alone.
- **η_E has no setup-known X here** (every single-X R² ≤ 0.18; the two-X fits are collinear pairs with opposite large coefficients, not
  credible).  It is small: median 0.015, largest 0.38 (Si), 0.31 (H₂O molecule).

**So X: η_vlong,H(Z_ion) — or equally α_max / 1/r_loc² until a designed run separates them; η_vlong,E: a constant.**

Envelopes (fit + largest positive residual, × 1.5):
- η_vlong,H ≤ 1.01 Z_ion^0.97 (closest margins NaF 0.67, LiF 0.62, O₂ 0.62).  Alternatives: 0.78 (1/r_loc²)^0.71, 1.65 α_max^0.41.
- η_vlong,E ≤ 0.57 per atom.

## 5. Two side findings

- **A run-vs-reference FLOOR that vlocEps does not move.**  Between the run (vlocEps 1e-11) and every reference, |ΔH| keeps a floor
  1e-10 … 9e-9 on the solids — below every default target, so not a defect at ε ≥ 1e-7 — but **2.3e-5 on the O₂ box** at a stated
  raster whose predicted reference alias is 5.4e-8 (400× more than predicted).  Not explained here; candidates: the run's ball at
  vlocEps 1e-11 re-places pairs onto another level (the ball scales with ln(1/vlocEps)), or the alias prediction misses a big-cell
  case.  A geometry run on a molecule in a box at ε ≤ 1e-5 would see it.
- **TiO₂'s V_long truncation is invisible at vlocEps 1e-3** (nothing above its 4e-9 floor): its pairs never reach the tail the rule cuts.

## 6. The proposal (NOT landed: for a ruling)

Keep `vlocRoutingEta` = 10.  Every scan-2 point sits under it: η_H max 4.46 (2.2× margin), η_E per CELL max 0.93 (H₂O), 0.77 (Si) —
far under the 2026-11-02 measurement's 6 (MnO per cell, which scan 2 puts at 0.009 with the raster stated, so that 6 was likely the
raster confound of §1).  A Z_ion law (1.01 Z_ion^0.97) would loosen vlocEps only for light elements (Li ×10, Si ×2.6, Ni ×1.06), and the
ball edge scales with ln(1/vlocEps): ×10 looser at 1e-8 shrinks it 12%, about 18% fewer G, on a light cell only.  Not worth a second formula unless a designed run (same structure, two PP
valences, e.g. Mn q7 / q15, Na q1 / q9) separates Z_ion from hardness.  If the user wants one: η_vlong,H(Z_ion) = 1.01 Z_ion^0.97, with η_E
covered by it (0.57 ≤ η_H everywhere).
