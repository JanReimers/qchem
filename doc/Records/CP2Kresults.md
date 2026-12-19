# CP2K reference results

Independent GPW oracles from **CP2K 2026.1** (serial `ssmp`, built at `~/Code/cp2k`) for the qchem GPW/PW
work. Input decks live in `UnitTests/CP2K/`; run recipe + the qchem↔CP2K parameter map are in that folder's
README and in `doc/OldPlans/GPWPlan.md` TODO 2. All runs: `METHOD GPW`, `LDA_X + LDA_C_VWN` (Slater/Dirac exchange +
VWN5), GTH-PADE PP (== our GTH-LDA), FCC/rocksalt/CsCl cells matching the `GPW_SCF`/`PlaneWaveDFT` tests.
`CUTOFF` is CP2K's density-grid cutoff in **Ry** (= 2× our `densityEcut` in Ha); converged values (Si: flat by
~80 Ry). CP2K has no orbital `Ecut` (Gaussians) and no `Rcut` knob (neighbour lists / `EPS_PGF_ORB`).

## Results

Decks use **`CUTOFF 80` Ry** — the minimal CONVERGED cutoff (the total is flat from 80 Ry: −7.115058 at
80/150/300/600 Ry; 40 Ry gives −7.115107, still ~5e-5 under). 80 Ry is ~4–7× faster than 300 for the same
number, so it's the right choice for a reference oracle.

| system | k-mesh | basis (CP2K) | CUTOFF (Ry) | **Etot (Ha)** | Core-H | Hartree | XC | PP loc | PP nonloc | time | inp |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Si (FCC) | Γ | SIPP_SR | 80 | **−7.11506** | +5.565 | +10.380 | −2.544 | −8.489 | +0.941 | 3.5 s | `si_fcc_gpw.inp` |
| Si (FCC) | 2×2×2 | SIPP_SR | 80 | **−7.86744** | +4.384 | +10.671 | −2.407 | −8.489 | +0.941 | 4.8 s | `si_fcc_gpw_222.inp` |
| NaF (rocksalt) | Γ | VALENCE-LOWQ-SR | 320 | **−27.93128**¹ | +7.247 | +32.135 | −3.740 | — | — | 9m32s | `naf_gpw_sr_diag.inp` |

**Oracle re-validated on the new machine (2026-07-21, conda-forge CP2K 2026.1 — see `UnitTests/CP2K/README.md`
for the new run recipe):** Si Γ **−7.11505788** and NaF **−27.9312751** reproduce the rows above exactly
(NaF grid-charge leak 1.95e-4 e, same class as recorded).  **The NaF deck's actual multigrid (from the
`PW_GRID|` log blocks — the numbers the qchem grid-matched validation must force):**

| level | cutoff (Ha) | N (points/axis) | pair count (`gaussian_gridlevel`) |
|---|---|---|---|
| 1 | 160.0 | 36 | 3973 |
| 2 | 53.33 | 24 | 3149 |
| 3 | 17.78 | 12 | 3532 |
| 4 | 5.926 | 8 | 2342 |

(`REL_CUTOFF 60` Ry = 30 Ha: pair→level rule `needed = (αᵢ+αⱼ)·30` Ha, coarsest level ≥ needed, finest as
fallback — `gaussian_gridlevels.F`; progression factor 3.  Si deck at CUTOFF 80 Ry: levels 40/13.3/4.4/1.5 Ha,
N=24/12/8/4.)  Note CP2K's N=36 at 160 Ha vs our radix-2 FFT's N=128 at the same cutoff — same {G} ball,
45× the raster points on our side (their N is mixed-radix 2²·3²).  CP2K grid-side match knobs in qchem:
`GPW_MGRID_ECUTS` (explicit sub-level cutoffs) + `GPW_RELCUTOFF` (absolute Ha-per-exponent assignment rule).

**GRID-MATCHED qchem runs (2026-07-21; full record `doc/OldPlans/GPWPlan.md` §0e★+§0f, logs `~/Code/naf_gridmatched.log`
et al.): FINAL VERDICT = GPW VALIDATED — sub-mHa agreement on the same basis.**  The first matched run gave
−23.6739 vs the −27.9313 oracle (Δ=4.26 Ha), initially mis-attributed to the collocation method; two probes
decomposed it exactly: **0.76 Ha = a MOM-pinned EXCITED state** (the `AdoptMOMReference` coarse→fine transfer;
pure-aufbau rerun → −24.4317, clean) **+ 3.50 Ha initially attributed to the SR-vs-SR2 BASIS difference —
re-attributed 2026-07-23 to CP2K's SCREENING ARTIFACT (the retraction below): the oracle deck's basis WAS
mismatched (SR vs our SR2), but the SR number itself was corrupt.**  A 480-Ha-ball probe also falsified the
ball/Gibbs hypothesis (0.15 mHa effect).  **Apples-to-apples row (SR2, `naf_gpw_sr2_diag.inp`):**

| system | basis | qchem GPW (matched grids, aufbau) | CP2K | Δ |
|---|---|---|---|---|
| NaF Γ | VALENCE-LOWQ-SR2 | **−24.4316608** (22 iters, Δρ 2e-6) | **−24.4312134** (converged, 16 steps) | **0.45 mHa** |
| NaF Γ (2026-07-22: analytic short + κ rule + 5-smooth rasters) | VALENCE-LOWQ-SR2 | **−24.4314027** (22 iters, fine raster 72³, whole 2-stage run **190 s**) | −24.4312134 (5.8 s) | **0.19 mHa** |
| NaF Γ (2026-07-23: the FULL SR basis, §1 probe) | VALENCE-LOWQ-SR | **−24.4323976** (20 iters, converged, charge 8.0000000000) | **−24.4322935** (`naf_gpw_sr_tight.inp`: EPS_DEFAULT 1e-14 + EPS_PGF_ORB 1e-12 — **converged, 27 steps**) | **0.10 mHa** |

**THE −27.93128 SR "ORACLE" IS RETRACTED — a 3.50 Ha SCREENING-TRUNCATION ARTIFACT (2026-07-23).**
Our resolved-grid full-SR run converged cleanly to −24.4324 (1.0 mHa below SR2 — consistent with the
variational bound and with Na⁺'s ENTIRE valence energy being 0.144 Ha; 4 diffuse cation functions cannot
buy 3.5 Ha).  The decisive experiment: rerunning CP2K-SR with honest screening (EPS_PGF_ORB 1e-5 → 1e-12)
moves its energy −27.93128 → **−24.43229** AND replaces the "eternal density limit cycle" with clean
27-step convergence.  Mechanism: CP2K's neighbour-list screening TRUNCATES the overlap metric (cond 8e3
vs the true 6e6) — the same truncated-metric inconsistency qchem measured corrupting SCF maps at e-scale
(GPWPlan §0b′) and then banished ("THERE IS NO CUT"); on a λ~1e-6 basis the ~1e-5 screening residuals are
amplified ~1/λ into Ha-scale energy corruption and an artificial convergence pathology.  LESSON for all
future CP2K oracle runs on ill-conditioned bases: tighten EPS_DEFAULT/EPS_PGF_ORB and require REAL
(density) convergence — an E-flat limit cycle is not an oracle.

Exc −4.95597 vs −4.95531 (0.7 mHa).  [SUPERSEDED 2026-07-23: an earlier version of this note claimed the
SR↔SR2 3.5 Ha was "real variational physics — both codes agree on both bases"; the full-SR probe + the
tight-screening experiment above DISPROVED it — the true SR↔SR2 difference is **1.0 mHa** and the 3.5 Ha
was CP2K's screening artifact.  The old "both codes agree at ≈−28" datum was our own aliasing-era Ecut=40
numbers coincidentally near CP2K's corrupted value — both artifacts amplified through the same near-null
modes, both now dead.]  CP2K detailed components of the (retracted) default-screening SR rerun: Core-H
+7.2466, Hartree +32.1349, XC −3.7398, core-charge self −63.5730, core-charge overlap +0.0000172.

¹ **NaF (2026-07-15, q1/q7 on OUR transcribed low-q SR basis): the ENERGY is settled, the DENSITY is not.**
Broyden(α=0.2, Kerker β=1.5) + traditional diagonalization: Etot flat at −27.9312754 to ~1e-6 from iteration
~130 on, but the density RMS gradient LIMIT-CYCLES at 0.03–0.12 forever (never reaches EPS_SCF 1e-6;
`IGNORE_CONVERGENCE_FAILURE` used for the clean exit).  **The SAME charge-transfer limit cycle our GPW shows**
— it is the system+basis (overlap cond ≈ 8e3), not either implementation.  OT is WORSE: the earlier OT run
(`naf_gpw_sr.out`) bounced between −25.7 and +253 and never settled E at all.  CP2K core-self −63.573
(its compensating-core split; compare TOTALS).  Grid charge: CP2K loses 2.0e-4 e at 320 Ry (our readout
loses ~1e-3-e-scale on the same system — same class).  **Our GPW must converge to −27.9313 to pass;
our 60-iter capped runs still swing (last E −24.03 is NOT settled) — mixing work needed (CP2K's working
recipe: plain damped Broyden, α=0.2, no DIIS-from-start).**

Charge = 8 for both; both SCF-converged. (Self-energy of the core charge −20.516 and the PP local/nonlocal
totals are k-independent; Core-H/Hartree/XC carry the k-dispersion.) CP2K's GPW electrostatic split differs
from ours (it uses a compensating-core-charge scheme) — compare the **total** and the cleaner sub-terms
(nonlocal-PP, XC).

## qchem comparison
- **Si Γ, SIPP_SR — the tight BASIS-MATCHED gate:** our GPW **−7.11505** vs CP2K **−7.11506** (1e-5), Exc
  −2.544 = −2.544, nonlocal-PP → +0.9406. This validated the bulk fix (see `doc/OldPlans/GPWPlan.md`, "Bulk
  over-binding FIXED").
- **Grid convergence, matched cutoff** (`CUTOFF` Ry = 2× our `densityEcut` Ha; our FFT `N` is `NextPow2`, so
  it jumps 32→64):

  | our grid | nominal | qchem GPW | CP2K (same cutoff) | vs CP2K-converged |
  |---|---|---|---|---|
  | N=32 (dE=20 Ha) | 40 Ry | −7.11467 | −7.115107 | +0.39 mHa |
  | N=64 (dE=30 Ha) | 60 Ry | −7.11505 | (flat, ≈−7.11506) | +0.01 mHa |
  | — | ≥80 Ry | — | **−7.11506** | reference |

  Our point-collocation total converges to CP2K-converged **from above**: N=64 matches to ~1e-5. At the matched
  40 Ry, N=32 sits ~0.4 mHa above CP2K's own 40 Ry (−7.115107) — CP2K itself only moves 5e-5 from 40→80 Ry, so
  that 0.4 mHa is OUR grid, not CP2K convergence: `NextPow2` point-collocation is a touch coarser than CP2K's
  analytic Gaussian-to-grid mapping at equal cutoff, closed by N=64. The fast gate
  (`GPW_SCF.DISABLED_SR_GammaRcut2a_CP2KReference`, N=32, ~45 s) pins −7.11467 with a 2e-3 tolerance that
  absorbs this; the tight match is N=64 (~5× slower).
- **Si 2×2×2 — multi-k GPW VALIDATED (2026-07-10).** Dispersive multi-k GPW now runs (KB Bloch-orbital fix +
  `Rcut = 2a`, SIPP_SR): charge 8, the total drops with k-sampling (Γ −7.11467 → 2×1×1 −7.451 → 2×2×2
  −7.7778 — real dispersion). **Grid-for-grid at the SAME Γ-centred mesh: our −7.7778 vs CP2K −7.77846
  (~0.7 mHa, the N=32 grid gap).** The 90 mHa vs CP2K's DEFAULT −7.86744 is purely the **k-mesh convention**:
  our GPW path is Γ-CENTRED only (`GPW_BasisSet` lrounds `k·N` → integer `ik/N`), while CP2K's
  `MONKHORST-PACK 2 2 2` is the classic SHIFTED grid (k at ±¼, confirmed from its k-point list). Matching the
  shifted grid needs the fractional k threaded through `BlochFactory` (a follow-up); the general-k PHYSICS is
  validated here. Decks: `si_fcc_gpw_222.inp` (shifted, −7.86744) + `si_fcc_gpw_222_gamma.inp` (Γ-centred,
  −7.77846). Test: `GPW_SCF.DISABLED_SR_2x2x2GammaCentred_vs_CP2K`.

  | mesh | convention | qchem GPW | CP2K (80 Ry) |
  |---|---|---|---|
  | 2×2×2 | Γ-centred (0, ½) | −7.7778 | −7.77846 |
  | 2×2×2 | shifted (±¼, CP2K default) | *(needs shifted-k support)* | −7.86744 |

## NaF: UNBLOCKED (2026-07-15) — own-basis transcription; CsI still blocked
NaF now runs (row above): the fix was route (1) below — `VALENCE-LOWQ-BASIS` (our
`valence_lowq{,_sr}.bsd` transcribed) + `BASIS_SET_FILE_NAME`, which carries no q tag so the
q1/q7 kinds pair cleanly.  The historical blocker, kept for CsI (iodine still has no basis anywhere):

Both were requested but **could not be run with CP2K's shipped data** because our qchem PPs use LOW valence q
that CP2K doesn't ship matching bases for:
- **Na q1, Cs q1:** CP2K ships only the semicore basis (`Na/Cs DZVP-MOLOPT-SR-GTH`, optimised for q9) — CP2K
  aborts: *"Basis-set and pseudo-potential were optimized for different valence electron numbers."* No q1
  Gaussian basis is shipped.
- **I (iodine):** no GTH-optimised Gaussian basis shipped at all.
- (F q7 is fine — `F DZVP-GTH-PADE`.)

Two ways forward (either lets NaF/CsI join this table):
1. **Hand-roll SIPP-style low-q valence bases** for Na(q1)/F(q7)/Cs(q1)/I(q7) — a few uncontracted s/p (and d
   for Cs/I) Gaussians, transcribed to CP2K `BASIS_SET` format (as `SIPP-SR-BASIS` was for Si). These would
   also be the qchem GPW bases when the multi-species GPW path is built — so it's shared work.
2. **Re-anchor the qchem NaF/CsI tests to CP2K's standard q** (Na q9, etc.) — but that changes the physics
   (semicore) and the PW anchors.

Recommended: (1), together with extending qchem GPW to multi-species (needs those bases anyway).

## MnO FM/AFM ordering oracles (2026-08-12) — the run-38 reversal is OURS

The plan-doc STILL-OPEN item 1: run 38 (imposed Shubnikov, Γ-only LSDA) measured FM 38 mHa BELOW
AFM-II and blamed Γ-only sampling + LSDA.  CP2K on the SAME cell/basis/functional says otherwise —
**AFM-II is below FM at BOTH samplings**, so the reversal is a qchem defect, and it is AFM-sided
(our FM is ~9 mHa from CP2K, our AFM 56–65 mHa and under-polarized: |m̃(q)|Ω/2 = 3.13 e⁻ vs
Mulliken ±4.65–4.70 here).  Decks: `mno_fm_gpw_sr.inp` (MULTIPLICITY 11, both Mn seeded +5α,
populations floating), `mno_{afm2,fm}_gpw_sr_222g.inp` (Γ-centred 2×2×2, SCHEME GENERAL — matches
our `ivec3_t(2,2,2)`).  CP2K 2026.1, OMP 8, 70–500 s each.

| mesh | E_AFM | E_FM | AFM−FM | moments (Mulliken Mn) |
|---|---|---|---|---|
| Γ | −61.470570 | −61.461700 | **−8.87 mHa** | ±4.654 / +5.561 |
| 2×2×2 Γ-centred | −61.687257 | −61.681952 | **−5.31 mHa** | ±4.699 / +4.836 |

- A `FIXED_MAGNETIC_MOMENT 10.0` FM arm (`mno_fm_gpw_sr_m10.inp`) is identical to the floating one
  to 7 digits — the free FM minimum sits exactly at m=10, so our fixed-reservoir (multiplicity 11)
  FM arm is ensemble-comparable as-is.
- Smearing entropy: AFM ~−0.3 mHa (real gap ≫ kT once the exchange splitting opens), FM −7.7 mHa —
  CP2K's −61.4706 is effectively a determinant-class number; our comparable anchor is the run-39
  kT=0 GDM state −61.40557 (65.0 mHa).
- The Γ-only ordering is a CANCELLATION of large terms — Δ(AFM−FM): Core-H +313.7, Hartree −251.2,
  XC −78.8, entropy +7.4 mHa ⇒ −8.9 mHa — while at 2×2×2 the terms are gentle (+8.0, −17.3, +2.4,
  +1.7).  A per-term Δ against OUR breakdown (convention-free: the shared constants cancel in
  AFM−FM) is the defect-localization instrument; the qchem FM determinant leg is run 41.
- k-convergence: both orderings drop ~217 mHa from Γ to 2×2×2 — the 2-f.u. cell is far from
  k-converged, but the ORDERING is stable.
  ⚠ **NOTE (lane B, 2026-11-13): do NOT read a qchem k-defect from this −217 mHa step.**  These decks run the SR file the way
  CP2K always does, SPHERICAL, which removes the Cartesian-d contaminants that carry the SR Mn block's s span -- a different span
  from qchem's Cartesian SR (qchem refuses SR as spherical for exactly that reason).  On the VA span both codes hold function for
  function, the same-basis k-mesh oracle reads Γ −61.3033252 / k222 −61.3329544 (CP2K) against −61.3030146 / −61.3325317 (qchem,
  the DELIVERED energies after the raster pilot's doubled density ball; the first SCF read −61.3031650 / −61.3326541):
  a Γ→k222 step of −29.63 vs −29.52 mHa (`~/Code/cp2k-runs/MnO/laneB_mno_afm2_gpw_va_222g.inp`; gate
  `GPW_MnO.k222_Shub_Pol_Smear_CP2K_Long`).  The size of a Γ→k222 step on these Gaussian valence bases is a property of the BASIS
  (QE's complete-basis NiO step is ~5x qchem-VA's), measured in OpenWork §3's NiO row.
- **Mn q7 SEXTET atom oracle (2026-08-12, `mn_atom_q7_pol.inp`)**: the CP2K ATOM code does UKS via
  `ELECTRON_CONFIGURATION (6) CORE 4s2 3d5` + `METHOD_TYPE UKS` — E = **−14.674425** (kin 24.7834,
  loc −33.6994, **NL −16.0432**, Coul 13.7232, XC −3.4384; terms sum exactly, no confinement).  This
  is the ensemble-matched reference for our polarized routes (molecular −14.626 / atomic −14.658,
  both variationally above); the long-quoted restricted −14.243986 sits 430 mHa ABOVE the sextet and
  is only the right oracle for restricted runs.  NB the crystal decks' per-KIND atomic-guess blocks
  are NOT clean oracles — they carry a Confinement term (+0.842 for Mn).

### MnO VA FM − AFM-II, cutoff-converged (2026-11-24, lane B) — the oracle of `GPW_MnO.Γ_Uni_Shub_Pol_Smear_CP2K_Long`

The banked VA decks (`mno_afm2_gpw_va.inp`, `mno_fm_gpw_va.inp`: Γ, GTH-PADE LDA, Fermi-Dirac 5e-3 common μ, FM free moment at
MULTIPLICITY 11) with only CUTOFF and EPS_SCF 1e-8 changed (`~/Code/cp2k-runs/MnO/laneB_ordering_{afm,fm}_va_c*.inp`; the AFM at 288 / 576
Ry are lane A's `lanea_ball_mno_va_c{288,576}.inp`), `OMP_NUM_THREADS=4 mpirun -np 1 cp2k.psmp -i <deck>`:

| CUTOFF | AFM-II | FM | FM − AFM |
|---|---|---|---|
| 144 Ry | −61.303353641 | −61.304782594 | −1.42895 mHa |
| 288 Ry | −61.303094578 | −61.304378547 | −1.28397 mHa |
| 576 Ry | −61.303059698 | −61.304350139 | −1.29044 mHa |

The 288 → 576 step of FM − AFM is 6.47 μHa; REL_CUTOFF 60 → 120 moved the 288 Ry AFM by 7.05 μHa (`lanea_ball_mno_va_c288_r120`).  The
EPS_SCF 1e-6 pair of 2026-08-12 (−61.303325178 / −61.304782531) sat 28 μHa high on the AFM.  Mulliken: AFM ±4.633, FM 5.044 per Mn, −0.045
per O.  Electronic entropic energy: AFM −0.965 mHa, FM −7.064 mHa (576 Ry).
qchem, same model with the UNIFORM XC grid (accuracy 1e-6): AFM −61.3030550, FM −61.3043413, FM − AFM −1.28624 mHa (4.2 μHa from 576 Ry).
The pilot ends NOT SETTLED on the uniform XC mesh's "beside the ball" audit: AFM 6.147 μHa, FM 6.213 μHa (equal to 0.07 μHa, so it should
cancel in FM − AFM).
On the Becke mesh: −61.3030150 / −61.3045022, −1.48723 mHa (OpenWork §3 "Becke vs uniform XC").

### NaF Γ, the RASTER GGA against CP2K's XC_DERIV PW (2026-12-09, lane S) — the oracle of `GPW_NaF.Γ_Uni_PBE_CP2K`

NaF_rocksalt (a 8.73), Γ, VALENCE-LOWQ-SR, CP2K's multigrid (REL_CUTOFF 60, NGRIDS 4), XC on the uniform grid, both codes serial.  CP2K inputs
in `~/Code/cp2k-runs/NaF/` (`naf_sr0731_<model>_c<cutoff>_xcpw_tight.inp`, basis `./VALENCE-LOWQ-BASIS-0731`): `&XC_GRID XC_DERIV PW, XC_SMOOTH_RHO NONE` STATED, and
`EPS_DEFAULT 1e-14` + `EPS_PGF_ORB 1e-12`.  ⚠ At `EPS_DEFAULT 1e-12` with the default EPS_PGF_ORB this SR basis gave CP2K **−27.9205** for LDA,
a 3.5 Ha wrong oracle (the same failure as the GPWPlan retraction): always the tight eps here.  Run command (copied):
`cd ~/Code/cp2k-runs/NaF && ~/Code/qchem6-runs/heavy mpirun -np 1 cp2k.psmp -i naf_sr0731_pbe_c800_xcpw_tight.inp > naf_sr0731_pbe_c800_xcpw_tight.out`.
qchem: `rundeck` decks in `~/Code/qchem6-runs/NaF/lane-s-rastergga/` (`policy.cp2kCompat`, `densityEcut` = CUTOFF/2, `relCutoff` 30,
`mgridEcuts` CUTOFF/2 x 1/3, 1/9, 1/27, `xc.mesh.cellKind Uniform`).

| cutoff | model (PPs) | CP2K | qchem | qchem − CP2K |
|---|---|---|---|---|
| 400 Ry | PBE (GTH-PBE) | −24.4536262975 | −24.4536943984 | −68 μHa |
| 400 Ry | LDA (GTH-PBE) | −24.3384671227 | −24.3384678750 | −0.8 μHa |
| 400 Ry | LDA (GTH-PADE) | −24.4317373242 | −24.4317404511 | −3.1 μHa |
| 400 Ry | PADE (GTH-PADE) | −24.4280274955 | −24.4280306253 | −3.1 μHa |
| 800 Ry | PBE (GTH-PBE) | −24.4532301336 | −24.4533255179 | −95 μHa |
| 800 Ry | LDA (GTH-PBE) | −24.3383837325 | −24.3384844721 | −101 μHa |
| 800 Ry | LDA (GTH-PADE) | −24.4316530595 | −24.4318112819 | −158 μHa |
| 1600 Ry | LDA (GTH-PBE) | −24.3383769018¹ | — | — |
| converged | LDA (GTH-PBE) | −24.3383769018 (1600 Ry) | −24.3383989401 (default deck, ε 1e-5, pilot settled at 2e-5) | −22 μHa |

CP2K inputs `naf_sr0731_<model>_c<cutoff>_xcpw_tight.inp` (basis file `VALENCE-LOWQ-BASIS-0731` = `IntegrationTests/CP2K/VALENCE-LOWQ-BASIS` since
830906efd).  ¹ the run converged its SCF in 28 steps and then died before its summary (the box was at 13 of 14 GB, other lanes' QE and LiCoO₂
runs): the last SCF total.

Reading: the GGA's OWN energy, PBE − LDA on one set of PPs, basis and grids, agrees to **5.4 μHa at 800 Ry** (the gate); at 400 Ry it differs
by 67 μHa, the two spectral derivatives' treatment of an unresolved band edge (qchem zeroes the Nyquist bins), which closes as the raster
resolves ρ.  At 400 Ry the LDA rows agree to 1-3 μHa; at 800 Ry both functionals and both PP sets sit ~100 μHa below CP2K, and that is OURS:
CP2K is converged in CUTOFF by 800 Ry (7 μHa to 1600), our own ε-sized run lands 22 μHa from CP2K's converged value, and our cp2kCompat run
at 800 Ry is 86 μHa BELOW our converged one (OpenWork §3 "cp2kCompat at 800 Ry").  The task-list choice moves qchem by < 3 μHa
(prefactorTaskList on: PBE −24.4536968, LDA −24.4317395).

**RESOLVED 2026-12-10 (lane S, lane-s-parityball f6229c4b8): the 800 Ry rows above are the SPHERE's.**  The stated CP2K levels dropped the
completion rung, so F's α 40 pair sat on L0's cutoff sphere (|G| 28.3 against 33.2 needed); CP2K's grids keep the whole raster cube
(`PW_GRID| spherical cutoff: NO`).  cp2kCompat now builds every level as its raster's cube (`PlaneWave::CubeRaster`); the GGA gate's
PBE − LDA agrees to 2.6 μHa (was 5.4):

| CUTOFF | model (PPs) | CP2K | qchem cp2kCompat, cube levels | qchem − CP2K |
|---|---|---|---|---|
| 400 Ry | LDA (GTH-PADE) | −24.4317373242 | −24.4317364897 | +0.8 μHa |
| 800 Ry | LDA (GTH-PADE) | −24.4316530595 | −24.4316582553 | −5.2 μHa |
| 800 Ry | PBE (GTH-PBE) | −24.4532301336 | −24.4532279 | +2.2 μHa |
| 800 Ry | LDA (GTH-PBE) | −24.3383837325 | −24.3383841 | −0.4 μHa |

The other levers measured on the way, none of them it: CP2K at our parity eps (EPS_PGF_ORB 1e-5, EPS_RHO 1e-10) −24.4316469 (+6 μHa);
REL_CUTOFF 240 Ry −24.4316531 (unchanged); ours at relCutoff 30 / 60 / 120 / 400 Ha identical to 1e-9; the sphere at 1600 Ry (it holds
the pair) −24.4316573 (−4 μHa).  The 400 Ry agreement of the sphere was a cancellation (our raster −86 μHa at fixed D, CP2K's 400 Ry
value −84 below its converged one).  Inputs: `~/Code/qchem6-runs/NaF/lane-s-padenaf/cube_c{400,800}.json`,
`~/Code/cp2k-runs/NaF/naf_sr0731_lda_c{400,800}_xcpw_{tight,cp2kdefeps}.inp`, `naf_sr0731_lda_c800_rc240_xcpw_tight.inp`.

#### ⚠ SUPERSEDED 2026-12-09: the first version of this table, on a STALE CP2K basis (the "GTH-PADE NaF offset")
The first table (raster-GGA READY, 723efb8bb) put qchem +467 / +469 μHa above CP2K on GTH-PADE and +25 μHa on GTH-PBE at 400 Ry, and filed the
gap as a PP-set defect.  It was the ORACLE: `VALENCE-LOWQ-BASIS`'s `Na VALENCE-LOWQ-SR` kept the diffuse exponents `valence_lowq_sr.bsd` had
before the user's hand tune 7ae20fc88 (2026-07-31: s 0.0857 → 0.15, p 0.05 → 0.09), so every CP2K NaF SR run since was another model.
Localised in both codes at 400 Ry, LDA, swapping one piece at a time (`~/Code/cp2k-runs/NaF/naf_sr_lda_Na*_c400.inp` +
`NA_HYBRID_POTENTIALS`; ours `~/Code/qchem6-runs/NaF/lane-s-padenaf/`, a temporary local `gth_potentials.json`, restored byte-identical):

| Na PP | F PP | qchem − CP2K (stale basis) |
|---|---|---|
| GTH-PADE | GTH-PBE | +457 μHa |
| GTH-PBE | GTH-PADE | +39 μHa |
| PADE local + PBE nonlocal | GTH-PBE | +486 μHa |
| PBE local + PADE nonlocal | GTH-PBE | −63 μHa |
| PADE r_loc, C1 = 0, PBE nonlocal | GTH-PBE | +575 μHa |
| PBE r_loc, C1 = 0, PBE nonlocal | GTH-PBE | +564 μHa |

The offset followed Na's local part but no single parameter: it grew with the density the Na site holds (C1 = 0 makes Na's well shallowest),
i.e. with what the mismatched diffuse Na functions carry.  The PP parameters themselves match CP2K's `GTH_POTENTIALS` digit for digit, our
E_alphaZ is the analytic Σ α_I N/Ω, and the CP2K task list moves nothing.  On the right basis the PADE rows agree to 3 μHa (table above).
The stale transcription is now a test: `scripts/audit-cp2k-bases` (ctest `CP2KBasisAudit`) holds every vendored CP2K entry to its `.bsd`; it
also found Mn and O SR on their pre-2026-08-06 windows (fixed in the same commit; the MnO SR oracles of 2026-08 ran on those, as their
decks did then).  The 2026-07-23 SR row in the table near the top of this file predates the hand tune, so it was on one model.

## How to run
See `UnitTests/CP2K/README.md`. In short: `source ~/Code/cp2k/tools/toolchain/install/setup`,
`export LD_LIBRARY_PATH=~/Code/cp2k/install/lib:$LD_LIBRARY_PATH`, then
`cp2k.ssmp -i UnitTests/CP2K/si_fcc_gpw.inp -o si.out` from a dir where `./SIPP-SR-BASIS` is visible.

## MnO AFM-II, shell-averaged DFT+U oracle (2026-09-19) — programme step 5.1

Deck `IntegrationTests/CP2K/mno_afm2_gpw_va_plusU.inp` = the banked `mno_afm2_gpw_va.inp` (−61.30332518)
with ONE change: `&DFT_PLUS_U L 2, U_MINUS_J [eV] 4.0` on both Mn kinds, `PLUS_U_METHOD LOWDIN`.  Run
`OMP_NUM_THREADS=1 mpirun -np 1 cp2k.psmp -i mno_afm2_gpw_va_plusU.inp` (log `bench_MnO_AFM2_VA_plusU_cp2k.log`).

| quantity | value |
|---|---|
| Total energy | **−60.685888159562445 Ha** (re-banked 2026-10-31 at EPS_SCF 1e-8, 136 steps -- the deck now carries EPS_SCF 1e-8, MAX_SCF 500; the 1e-6 run below stopped 83 μHa low) |
| DFT+U energy | **0.60950778051938 Ha** |
| SCF steps | 104 at EPS_SCF 1e-6 (converged; 44 without U): −60.68597087953861 / E_U 0.60950923227552 -- SUPERSEDED, a ±15 μHa Broyden oscillation at the stop (`OpenWork_History5.md`, ADDED_MOS row) |
| Mulliken spin moments | Mn ±4.765 (was ±4.65 without U); order AFM-II kept |
| Hartree / XC / core H | 35.44889540 / −14.50555084 / 42.98537883 |

★ **WHAT THE MANIFOLD IS, read off `src/dft_plus_u.F` (not the manual):** for LOWDIN, CP2K builds
\f$q = S^{1/2} P S^{1/2}\f$ and takes the atom's block over **EVERY shell of angular momentum l** — all
`nsb` contractions, an \f$n_{sb}(2l+1)\times n_{sb}(2l+1)\f$ matrix (here 8 d shells ⇒ 40×40 per Mn per
spin); \f$E_U=\tfrac{U}{2}(\mathrm{Tr}\,q-\mathrm{Tr}\,q^2)\f$ and \f$V=U(\tfrac12-q)\f$ back-transformed.
⇒ \f$\sum_i q_{ii}(1-q_{ii})\approx 8.3\f$ across two sites and two spins: on a diffuse 8-zeta d span the
Löwdin POPULATIONS are far from 0/1 (the eigenvalues are not — see the form paragraph below, written a day
later), and 0.61 Ha for U=4 eV is a MECHANISM number, not physics.  qchem's
term reproduces this definition (all l-shells on the site) for parity; a physically meaningful +U needs a
projector that names ONE d manifold — which is pin 23's orbital-resolved / ACBN0 direction, not a knob.

★★ **AND THE FORM (found 2026-09-20, when qchem's first run gave E_U = 0.080 Ha against the 0.610 above):
CP2K keeps ONLY THE DIAGONAL of the Löwdin block.**  `dft_plus_u.F` line ~566: `IF (isgf == jsgf) q_matrix(i, j)
= q_block(isgf, jsgf)` — the 40×40 block is copied as its 40 populations \f$q_{ii}\f$, \f$E_U=\tfrac U2\sum_i
q_{ii}(1-q_{ii})\f$, \f$V_{ii}=U(\tfrac12-q_{ii})\f$, and the off-diagonals are `CPASSERT`ed to be zero.  No
eigen-decomposition, so it is NOT the rotationally-invariant Dudarev functional: it depends on the choice of the
2l+1 real harmonics and on how the 8 contractions share the 5 electrons.  **qchem's Dudarev form on the same
recipe** (VA span, spherical view, imposed Shubnikov, kT=5e-3, U=4 eV on both Mn d, self-consistent, 57 iter):
\f$E(0)=-61.41124112\f$, \f$E(U)=-61.30787782\f$, \f$\Delta E=+0.10336\f$ Ha, \f$E_U=0.08006\f$ Ha; occupation
eigenvalues near-integer (majority site: N=4.80, max λ=0.997; minority: N=0.25, max λ=0.12).  ⇒ the two forms
differ by 7.6× in E_U on this span, and the eigenvalue form is the one with a physical reading.  USER RULING
2026-09-20: the diagonal-population form is a member of `CP2K_COMPAT` (`QCHEM_U_EIGEN=0`, `doc/Benchmark.md`
§2 row 8 — the first physics deviation on that list); the oracle gate `GPW_MnO.DISABLED_Γ_U_Shub_Pol_Smear_CP2K`
runs CP2K's form, and the numbers it banks are below.

| quantity (CP2K's form, `QCHEM_U_EIGEN=0`) | qchem | CP2K |
|---|---|---|
| ΔE = E(U=4 eV) − E(0) | **+0.60019 Ha** (E(0)=−61.4112412, E(U)=−60.81104789; the deck's loop and measure, 22/24 iterations) | +0.61735 Ha |
| E_U | **0.58730 Ha** (max population 0.31 on the majority site: all 40 fractional, as the form implies) | 0.60951 Ha |
| ΔE − E_U (the density's relaxation to V_U) | 0.0129 Ha | 0.0078 Ha |
| SCF steps with U / without | 55 / 43 (Shub anchor recipe, 1e-5 on the G-space residual — NOT the deck's measure, rule 3f) → **24 / 22 on the deck's measure and loop** (max\|ΔD\|<1e-6, Pulay 8, no Fock DIIS, no MOM; same energies to 4e-7 Ha) | 104 / 44 (1e-6 on max\|ΔP\|) |
| the same at `CP2K_COMPAT=1` (free run) | 37 / 33 iterations, E(0) −61.41154311, E(U) −60.81349836, ΔE +0.5980, E_U 0.5849; wall 6m23s / 5m42s, 263 MB | 104 / 44; wall 15m46s / 6m14s, 217 MB |

ΔE agrees to 17 mHa and E_U to 22 mHa on a 0.6 Ha effect, with the two codes' absolute energies 100 mHa apart (§5c of `doc/Benchmark.md`) — gate tolerance 50 mHa on both, PASSED 2026-09-20 (773 s, two arms).  The E_U residual is the same population functional of two densities that differ at the 0.1 Ha level; it is not a defect to chase before the absolute offset is named (OpenWork §4a).

⚠ **The FIRST pass of this gate (same day, 792 s) read ΔE +0.6031 / E_U 0.5798 and PASSED WITH A DEFECT IN THE TERM**: on a polarized Kerker recipe the Fock build sees `PolarizedMixCD`, which carries no D and answers no source face (its channel views do), so the term zeroed the occupations on every Fock build and applied V = U/2·P — a rigid +2 eV shift of the whole d manifold — while the energy pass used the real D_out.  The `[+U]` trace showed it (n=0 on alternate refreshes); the pass was because a rigid shift barely moves the density, so E_U(D_out) ≈ E_U(LDA density) landed within tolerance anyway.  Fix: resolve the DM PER CHANNEL (channel view → `cDM_CD` → else `cDM_Sourced_CD::DMSource()`), and a source-less channel KEEPS its occupations.  The relaxation part ΔE−E_U went 0.0233 → 0.0129 Ha (CP2K 0.0078).  Pinned by `GPW_Si.Γ_U_Imp_Pol_Kerker_eqUnpol` (1 s; fails on the old term at 1e-6, passes on the fixed one).  Lesson: an oracle agreement is not a mechanism check — read the term's own trace.

## Mn–O dimer in a 16-bohr box, kT 0, multiplicity 6 (panel #15) — the 144 Ry figure is GRID-LIMITED (2026-11-13, lane A)

Material `MnO_box16`, VA (Mn VALENCE-LOWQ-VA + O VALENCE-LOWQ-VB: our `valence_lowq_va.bsd`, function for function), GTH-PADE q7/q6,
LDA, OT (DIIS minimizer, FULL_SINGLE_INVERSE), EPS_SCF 1e-6.  Runs in `~/Code/cp2k-runs/MnO_box16/`.

| run | CUTOFF | E (Ha) | Hirshfeld Mn / O spin |
|---|---|---|---|
| `mno_box16_gpw_va_ot` (ATOMIC guess, 79 steps) | 144 Ry (72 Ha) | −30.347899855 | 4.951 / +0.049 |
| `laneA_mno_box16_ot_c1152` (RESTART from the above, 17 steps) | 1152 Ry (576 Ha, = our auto densityEcut) | **−30.348521124** | 4.966 / +0.034 |

⚠ **Do not read the 144 Ry number against ours.**  Our state B (−30.349147, Becke Mn 4.948 / O +0.052) sat 1.25 mHa below it,
which looked like a different state.  It is not: at the matched grid the gap is **−0.63 mHa**, the banked one-Mn code offset (the Mn
atom in this box is −0.71 mHa vs CP2K, `OpenWork_History5.md` "MnO accuracy — name the operator").  The moments agree.  Our other
state A (−30.342192, Mn 5.35 / O −0.35) is NOT a minimum: GDM slides through it into B (`doc/SCFRobustnessPlan.md` B6(a);
notes `laneA-gdm-crawl-measured.md`).  Panel #15's target is B (controller ruling 2026-11-13).

## LiCoO₂ R-3m PBE, U = 0, k222, DZVP, at the voltage deck's cell — the pin-10 route for `LiCoO2_U332_k222_DZVP` (2026-12-18, lane H)

The voltage step's LiCoO₂ DZVP U3.32 k222 energy (−185.0071969, cloud 20261217-214126) was trusted only because it holds when its
grids are raised: a check inside one code.  This is the second route (controller 2026-12-18, user "2. yes, CP2K U=0 pair"): the same
deck at U = 0, against CP2K.  U is left out because CP2K has no k-point +U here, and its projection differs from ours anyway.

- **Matched:** GTH-PBE q17/q3/q6, DZVP-MOLOPT-SR, PBE, spin-restricted, kT 0, Γ-centred 2×2×2 full grid (CP2K `SYMMETRY F`; qchem
  imposes the point group, which does not change the energy), QE's U=3.32 k666 vc-relax cell (O at 0.2394548792).
- **qchem:** `decks/campaigns/Voltage/LiCoO2_U0_k222_DZVP.json`, the U332 deck minus its `hubbard` entry, at its own ε 1e-4 (Becke,
  pilot-sized).  Lane H tree 683be8b01, 4 threads, 14m22s wall, peak 7.4 GB; run in `~/Code/qchem6-runs/LiCoO2/pin10-cp2k-u0/`.
- **CP2K:** `~/Code/cp2k-runs/LiCoO2/pin10/licoo2_U0_k222_qerelax_c{800,1200}.inp`, GPW, EPS_DEFAULT and EPS_PGF_ORB 1e-14, NGRIDS 5,
  EPS_SCF 1e-8, Broyden 0.3, `mpirun -np 1`, OMP 4.

| run | E (Ha) | qchem − CP2K | per atom |
|---|---|---|---|
| CP2K 800 Ry, REL 80 (20 steps, 14m03s, 1.2 GB) | −185.0739510 | −49.3 µHa | −12.3 µHa |
| CP2K 1200 Ry, REL 120 (20 steps, 22m14s, 1.5 GB) (1) | **−185.0739482** | **−52.1 µHa** | **−13.0 µHa** |
| qchem, ε 1e-4 piloted (32 + 3 iterations) | −185.0740003 | | |

- **CP2K is cutoff-converged:** 800 → 1200 Ry moves it by +2.7 µHa (Exc by +1.7 µHa).
- **The gap, −52 µHa (−13 µHa/atom), is inside the deck's ε 1e-4.**  qchem lies below, as at the older r004 cell
  (`doc/Records/LiCoO2Retiming.md`: −20 µHa from the ε 1e-5 piloted run against CP2K tight).  The larger gap here matches the looser ε,
  which points to our grid error, not to a model difference.  It is not a defect at this ε.
- (1) The 1200 Ry run's SCF converged and printed its energy breakdown (Total energy −185.07394821871); the process then died with
  SIGSEGV (rc 139) before the `ENERGY|` line, in post-SCF output.  It was not an OOM: peak RSS 1.5 GB in a 4 GB memsafe scope.  The
  800 Ry run completed normally, and its breakdown Total equals its `ENERGY|` line.
