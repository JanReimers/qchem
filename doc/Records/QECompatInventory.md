# QE compatibility mode: the inventory (lane H, 2026-12-22)

**Why.** User ruling 2026-12-22, relayed by the controller: *"yes please proceed. It is too easy to get far into the comparison campaign and suddenly realize all your data points are not actually comparable, because of some setting you forgot about."*
The model is `policy.cp2kCompat` (`src/Common/RunPolicy.C`).

**What this record is.** Every pw.x (QE 7.6, `~/Code/q-e`) setting that can change a number in a qchem-vs-QE comparison, set against our route for it:
- **EXISTS:** the deck key or RunPolicy route is named.
- **MISSING:** we cannot match QE's value today.
- **N/A:** the setting changes no converged number, or has no counterpart here.

The last column is what `policy.qeCompat` would do with an UNSTATED route. A stated route always wins, as under cp2kCompat.
Our side was surveyed from the tree on 2026-12-22. The file:line citations are in the survey and are not repeated here.

**The finding that shapes everything.** The PW route (`basis.family: "planeWave"`) runs at **Γ only** and refuses **GGA** (`PlaneWaveGammaOnly`, `GGARoute` in `SolidSetup.C`).
- A QE run with a k-mesh, or with PBE, can be matched on PW only after those are built.
- Until then, our side of a k-mesh / PBE comparison is the GPW Gaussian route. There the GAP to QE is basis plus grids, not basis alone.

## A. The basis and the grids

| QE setting | changes | our route | status | qeCompat, unstated |
|---|---|---|---|---|
| PW basis, `ecutwfc` (Ry), per-k sphere \|k+G\|² ≤ ecutwfc | the variational span | `basis.family "planeWave"`, `basis.ecut` in **Ha** (= ecutwfc/2), per-k sphere, strict `<` | EXISTS (the `<` vs `≤` differs only for G exactly on the sphere) | none: the cutoff is always stated |
| PW at a k-mesh | everything for a metal / a real solid | PW is Γ only | **MISSING** (refused today, `PlaneWaveGammaOnly`) | refuse by name |
| `ecutrho` (dual; NC default 4·ecutwfc) | the density / Hartree / local-PP sphere | hard-coded 4·Ecut ball (`PlaneWave_IBS.C`) | EXISTS at dual 4 only; **MISSING** for a stated dual ≠ 4 | dual 4; a QE deck with another dual is refused by name |
| dense FFT grid `nr1..3`: per axis, the smallest FFT-friendly (2,3,5,7,11) grid that holds the ecutrho sphere | where V_xc / E_xc are sampled (QE integrates ⟨i\|V_xc\|j⟩ on THIS uniform grid) | isotropic N³, N = 4m+1 rounded to 5-smooth: about 2x QE's per axis. Not statable on PW (a `StatedRaster` exists internally) | **MISSING** (stated PW FFT grid) | QE's default nr per axis, built by QE's rule |
| XC quadrature kind on a **Gaussian** basis | the quadrature error of ⟨i\|V_xc\|j⟩ | Becke mesh by default; uniform raster under `policy.beckeXC false` | EXISTS (`policy.beckeXC`) | `beckeXC false` (QE's kind: uniform) |
| GGA gradient: FFT (spectral) on the dense grid | σ = \|∇ρ\|² at the points | GPW uniform route: spectral (`G_RasterSpectralDerivative`); Becke: analytic ∇Φ; PW: GGA refused | EXISTS on GPW uniform; **MISSING** on PW (with GGA) | the spectral gradient (follows from `beckeXC false`) |

## B. The Hamiltonian

| QE setting | changes | our route | status | qeCompat, unstated |
|---|---|---|---|---|
| `input_dft` (or the UPF's label): LDA = `sla+pz` (Perdew-Zunger 81) | E_xc | `model "LDA"` = Dirac + **VWN5** (in-house) by default; `xc.ldaCorrelation "PZ81"` = Dirac + libxc `LDA_C_PZ` (BUILT 2026-12-22, step c) | EXISTS | an unstated LDA correlation → PZ81 |
| `input_dft='PBE'` | E_xc | `model "PBE"` = libxc {101, 130}, same parameters as QE's own pbe | EXISTS (GPW); **MISSING** on PW | none (same functional) |
| XC density thresholds (QE: ρ < 1e-10 skipped for LDA; GGA ρ 1e-6 / \|∇ρ\|² 1e-10) | the vacuum / tail contribution; sub-μHa in a dense solid | libxc's own `dens_threshold`; VWN floor 1e-200 | **MISSING** (QE's exact cut) | not matched: below μHa in a dense solid; a vacuum-slab comparison must check it |
| pseudopotential: UPF on a radial mesh, interpolated (`dq` tables), vloc integrals to r ≈ 10 bohr | V_loc(G), β(G) | analytic GTH in G space; `gth2upf` writes the SAME GTH as a UPF on QE's log mesh | EXISTS for GTH (residual measured: Si / NaF Γ LDA total E 1.7e-7 / 1.0e-7 Ha, `HamiltonianStress.OnPlaneWaves{Si,NaF}sStressIsQEs`); a UPF **reader** is MISSING (N/A while every comparison uses our GTH) | none |
| nonlocal part: KB projectors in G space | E_nl | KB projectors in G space (PW); GPW: Gaussian-expanded | EXISTS | none |
| G = 0 terms: Hartree and local dropped, α·Z constant, Ewald (point ions, neutralising background) | the absolute energy | same convention: `E_alphaZ`, `Ewald.C` | EXISTS (the PW gates match to 1e-7 Ha) | none |
| `nlcc` (non-linear core correction) | E_xc with a core density | GTH has none | N/A | none |
| DFT+U `HUBBARD {atomic}` (QE's default projector: non-orthogonalised PP_CHI) | n_mm', E_U | `solid.hubbard[].projector "pseudoAtomic"`, `orthoAtomic false` (default); `gth2upf` writes our pseudo-atom's χ as PP_CHI, so the radial functions match | EXISTS | `orthoAtomic false` |
| `HUBBARD {ortho-atomic}` | Löwdin over all manifolds | `orthoAtomic true`, spectators at U = 0 | EXISTS | none (stated) |
| `HUBBARD {norm-atomic}` | normalised, not orthogonalised | not found | **MISSING** | refuse by name |
| E_U form (simplified Dudarev, U/2 Tr[n(1−n)]: rotationally invariant) | E_U, V_U | `policy.hubbardEigen true` (on the Löwdin block's eigenvalues: the same invariant) | EXISTS | `hubbardEigen true` |
| Hubbard_V / J0 / non-collinear +U | E_U | not found | **MISSING** | refuse by name |
| U per species, eV | the model | `solid.hubbard[]` per site and l, `U_eV` | EXISTS (per site ⊇ per species) | none |
| `vdw_corr='dft-d3'` | E_disp | `dispersion` (D3(BJ), against QE to 1e-8 Ry, `Dispersion.C`) | EXISTS | none |
| `tot_charge` (jellium background) | Nelec, E | `charge` / `Nelec` | EXISTS | none |
| `qcutz` (modified kinetic functional) | E_kin | none | N/A (QE default 0) | refuse a QE deck that sets it |

## C. Occupations, k, spin, symmetry, convergence

| QE setting | changes | our route | status | qeCompat, unstated |
|---|---|---|---|---|
| `smearing` fd / gaussian / mp / mv(cold), `degauss` (Ry) | occupations, −TS | `scf.smearing {kind, width (Ha), order}`; degauss = 2·width | EXISTS (deck-side unit conversion) | none (always stated) |
| the energy QE prints: "!" total energy = F = E − TS | which number is compared | `results.energy` = A = E − TS; `energySigma0` beside it | EXISTS: compare A with "!" | none |
| `nbnd` (default too few bands can truncate a smeared metal's occupations) | occupations | full diagonalisation of the basis: always a superset | N/A on our side (a QE-side check: the top band's occupation ≈ 0) | none |
| `K_POINTS automatic n1 n2 n3 s1 s2 s3` | the BZ sum | `kmesh`, `solid.kShift` (QE's 1 = our 0.5) | EXISTS (GPW); PW Γ only | none (always stated) |
| symmetry (k IBZ + ρ symmetrisation; `nosym`, `noinv`) | roundoff only at convergence | `imposeSymmetry` (cp2kCompat forbids it) | EXISTS | caller's choice, not overruled |
| `nspin`, `starting_magnetization` (per species, fractional) | which basin the SCF finds; the number only through the basin | `spin`, `spins` [+1/−1/0 per site] | EXISTS (per site); a fractional start is **MISSING** (basin selection, not a number) | none |
| `tot_magnetization` (fixed moment) | E at a constrained moment | not found | **MISSING** | refuse by name |
| `conv_thr` (estimated energy error, Ry) | how far each side is from its own fixed point | `scf.minFD`, `scf.minDeltaRhoPerElectron` | N/A: converge both sides tight (QE 1e-12 Ry); no match is needed | none |
| `assume_isolated`, ESM, `noncolin`, `lspinorb`, external fields | the model | none | N/A until a comparison needs one | refuse a QE deck that sets one |

## What qeCompat would CHANGE (the umbrella proper)

Three routes resolve differently from the qchem default:
1. `beckeXC → false` (QE's uniform XC quadrature).
2. `hubbardEigen → true` (already the qchem default; stated for the record).
3. `orthoAtomic → false` (already the default).

The CP2K-only accelerations keep the qchem default under qeCompat. Each is exact math (a fold, a factored ρ, a screen at the same ε) and has no QE setting: `dmLowRank`, `streamFold`, `prefactorTaskList`, `mixRhoM`, `xcFromDM`, `dAwareScreen`.

Two routes had to be BUILT before qeCompat could match QE's default:
1. The **PW dense FFT grid at QE's nr per axis**: HELD (controller 2026-12-22). It needs a STATED raster on the fit recipe, a hub face, and
   is handed to lane S's GridOwnershipDesign S4. The rule as read from QE's source, with the measured grids, is in the shared-notes
   `laneH-qecompat-b-statedraster-NOTE.md`. Until then qeCompat on plane waves is REFUSED by name.
2. The **PZ81 LDA**: BUILT (step c) as the option `xc.ldaCorrelation "PZ81"` (libxc `LDA_C_PZ`, id 9, on libxc's Dirac exchange).
   - The gate is Si shear Γ PW against pw.x `sla+pz`, to 1e-6 Ha: E −14.58258331 Ry, 1.66 mHa below the VWN5 run.
   - It stands on the same footing as the VWN gate (the XC rasters differ until (b)).
   - The record: `~/Code/qe-runs/Si/si_shear_e10_pz.scf.out`.

`cp2kCompat` and `qeCompat` both true is refused: the two reference codes disagree, for example on the XC quadrature kind on GPW and on symmetry.

The refusals by name (MISSING, until built):
- qeCompat on plane waves (the dense FFT grid, step b)
- PW at a k-mesh
- GGA on PW
- a dual ≠ 4
- norm-atomic +U
- Hubbard V / J
- `tot_magnetization`

## Measured on the QE side so far (Li bcc, the basis-offset study)

QE 7.6, `~/Code/qe-runs/Li/basis/`: Li bcc PBE GTH q3 (`gth2upf`), QE's relaxed cell (celldm 6.490294469), k6 Γ-centred, FD degauss 0.005 Ry, conv_thr 1e-12.
- **ecutwfc:** 300 → 400 Ry moves F by 1.0e-5 Ry; 400 → 600 Ry by 1.2e-7 Ry.
- **nr:** at 400 Ry, nr 72 (default) → 96 → 120 leaves F unchanged to 1e-8 Ry.
- **Reading:** QE's own basis and XC-grid error on Li bcc is below 0.1 μHa at 400 Ry and its default grid.
- **The reference:** F = −14.94465287 Ry = −7.47232644 Ha.
