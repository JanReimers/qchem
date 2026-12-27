# What a 5-minute test tier catches (CleanCode D-FAST-TIER, lane H 2026-12-27)

The user, 2026-12-27: *"Unit tests should be <5 minutes (for say -j4).  And perhaps the longer integration tests should only run once per 24h.
The trick is get enough trust in the unit tests to do this."*  This record holds the measurement.  It changes no tier, label or landing rule:
the user decides the cadence from the numbers.

FAST TIER, the working definition: every test at <= 5 s in the recent logs, the source audits, and the canaries of §3.

## 1. Predictions, written before any canary was built or any mutation planted

Known when these were written: the CleanCode row's numbers, land172's short log (2859 tests, 9082 s; 2506 at <= 5 s summing to 1004 s, so
~4.2 min at -j4) and the time ledger of `GPW_MnO.k222_Uni_Shub_Pol_Smear_Saved_FixedDHoldsItsAnchor` in it.

**Cost.**  That test takes 63 s, of which 30 s is 16 density collocations and 16 s is 36 gathers: it drives the SCF loop for one step.  One
evaluation needs one density (2 spin channels) and one Fock build.  Expected: MnO k222 on the raster 8-10 s, so OVER the 5 s target; MnO Gamma
on the raster 3-5 s; any Becke route on a Mn or Ni cell 20-60 s (the partition and the Phi tables), over the target; NaF Gamma <= 5 s.

**Canaries** (what each should see at fixed D; tolerance 1e-8 Ha unless roundoff forbids):

| route | should move under | should NOT move under |
|---|---|---|
| raster, LDA | pair routing, collocation floor, V_long floor, KB, kinetic, FFT, raster choice | Becke partition, mixers, the pilot |
| Becke, LDA | the above and beckeEps, partition, radial / angular rule | mixers, the pilot |
| GGA | the gradient route, and all of the above on its mesh | the same |
| +U | the projector, the occupation block, E_U and V_U | the same |
| k-points | the k weights, folds, phases | a Gamma-only fault |
| restart | what the file stores and how it is matched to blocks | anything the file does not hold |

**Replay of the 15 unseen movers.**  Expected: 8-10 of 15 are changes to the operators at fixed D (routing, screens, meshes, partition), seen by a
canary; the other 5-7 are pilots, stopping rules, restarts or accelerators, which no fixed-D read can see.

**Mutations, fast tier with canaries:**

| class | expected caught | why |
|---|---|---|
| integrals | all | unit oracles compare to closed forms or a second engine at ~1e-10 |
| Fock assembly | all but perhaps one | FD-of-energy gates catch H != dE/dD; a consistent factor in both E and H needs an anchor |
| screens | about half without canaries, nearly all with | a loosened tolerance is still "a valid run"; only a pinned hard state sees 1e-8..1e-6 Ha |
| mixers / accelerators | about half | a slower path converges to the same answer; only a unit test of the formula or an iteration budget sees it |
| k-weights | nearly all | the weight sum and charge are asserted; a compensated change needs the k canary |

If the canaries turn out to add nothing over the existing <= 5 s tests in the screens class, the proposal fails and I will say so.

## 2. Inventory: what already evaluated a vendored D (step 1)

Times are land172's short / long logs, serial.

| test | route | s |
|---|---|---|
| `GPW_MnO2...FixedDHoldsItsAnchorAtTheBeckeLimit` | Becke, +U projectors | 120 |
| `GPW_MnO2...PilotSeesTheBallRasterMissAtFixedD` | Becke against raised rasters | 87 |
| `GPW_MnO.Γ_Shub...FixedDHoldsItsAnchor` | Becke | 77 |
| `GPW_MnO.k222_Uni...FixedDHoldsItsAnchor` | raster, k-points | 63 |
| `GPW_MnO2.Γ_Becke_U...FixedDHoldsItsAnchor` | Becke, +U projectors | 50 |
| `GPW_NiO.k222...FixedDHoldsItsAnchor_Long` | Becke, k-points | ~900 |

They are slow because they go through the SCF: `fixedD::Measure` runs one bounded step of `Converge`, so MnO k222 collocates 16 densities
where one evaluation needs one.  The site partition (site moments, 5.5-19 s) is in every `GetTotalEnergy` too, and no pin reads it.
So none could be reused at <= 5 s as it stood.

## 3. The canaries (step 2): `src/Calculation/tests/FixedDCanary.C`

One point, one `BuildHamiltonian`, one `RefreshForDensity`, no iterator.  Pinned per term: its energy (1e-9 Ha) and three probes
x^T H_t x of its matrix (1e-8); and max|[F,D]|.  The probes replace max|H_ij| against a stored reference: they bound ||dH||_F
statistically with three numbers a term instead of a matrix file.  They are not a proof for one draw: a dH that is orthogonal to
all three x x^T is missed.  Pins are the values on main 4e0754346: they detect a move, they do not certify a number.  One case has an
absolute check: NaF_k333_raster is an exact resume at kT 0, and its terms sum to the producer's SCF energy within 1e-9.

| canary | what only it covers | wall s, 1 thread (range of 2 runs) | RAM MB |
|---|---|---|---|
| NaF_k333_default | the eps-1e-5 setup a user gets | 1.0-1.2 | 72 |
| NaF_k333_raster | complex (non-TRIM) blocks; the restart claim | 1.2-1.3 | 71 |
| NaF_k333_becke_eps | the eps-sized Becke mesh | 1.7-2.0 | 144 |
| MnO_raster | magnetic group, LSDA on the raster | 5.7-5.9 | 165 |
| MnO_raster_U | +U (4 eV on Mn d), spherical | 7.1-8.6 | 169 |
| MnO_becke | Becke, d metal | 7.6-8.9 | 332 |
| MnO_becke_PBE | GGA | 11.4-13.7 | 585 |
| MnO_k222_raster | k fold under the magnetic group | 15.3-16.7 | 176 |
| MnO2_becke_dD | near-singular basis (lambda_min 6.8e-7), +U projectors at U 0 | 21.4-25.6 | 852 |
| NiO_k222_becke | free k222, Becke | 28.7-34.5 | 958 |

**The 5 s target is met by 3 of 10.**  The rest are one density collocation plus one gather per spin and block on a d metal (MnO k222: 12.7 of
15.3 s), and on Becke the mesh plus the Phi tables (NiO: 9.4 s + 18.7 s).  Nothing repeated is left in them; the claim was not cut.
**The tier target is met**: 101-118 CPU-s together, on ~1004 s of tests at <= 5 s, so ~4.7 min at -j4.

- Every pin reproduces to the last bit at 1, 2 and 4 threads in Release and at 4 in RelChecked, so the tolerances have room; another CPU was not tried.
- One new vendored state, `NaF_k333_Uni_SR2.h5` (133 kB, 12 s to remake).  The others are the existing files; a D need not be
  converged for the H it is put into, so the PBE and Becke rows reuse the LDA raster state.
- **TiO2 has no canary**: the smallest saved state is 1.8 MB, and it adds no route that MnO2 (same rutile structure) and MnO_becke_PBE do not have.
- A GGA canary cannot state Kerker mixing: the setup refuses it (policy GGARoute).
