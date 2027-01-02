# OpenWork_History5 — verbatim archive of OpenWork v3 post-§1-shrink as of 2026-10-01 (RECORD, no open work)

> ⚠ **rundeck / gpwprobe timings before 2026-10-31 had THREADED BLAS under them** (fixed c95c1fa4): neither main pinned OpenBLAS, so it ran its default 16-thread pool, busy-waiting beside our OpenMP regions, while the banner printed `BLAS=1`.  `gpwprobe` dates from 2026-09-15, `rundeck` from 2026-10-03.  **Re-measure before quoting any such wall/CPU time as a serial comparison.**  Numbers from ctest / ITMain / the UT exes and from scfrun are UNAFFECTED: those mains always pinned.  The pin now runs when qcCommon loads, for every executable, and the banner's `BLAS=N` reports the count OpenBLAS actually runs.

# Open Work — the live tracker (v3, rebuilt 2026-09-16)

**READ THIS AT SESSION START.**  Four sections, in the order a session should read them: **§1 NEXT** (the one
queued action), **§2 MAJOR FEATURES** (capabilities the code does not have yet, against the battery north-star),
**§3 NON-OOD CLEANUP** (tooling, build, hygiene — the SOLID/OOD debt is `doc/CleanupCandidates.md` v2, not here),
**§4 REMAINING TODO** (measurements, performance and accuracy items that are neither).  Then the parked and
descoped lists.  **If it is not in this file or `CleanupCandidates.md`, it does not need doing.**

**Where the history went.**  The v2 tracker (cut 2026-08-19, 1815 lines) is `doc/Records/OpenWork_History4.md`,
verbatim and in full — every measurement, retraction and refuted attempt is still there, cited below by section
title.  Earlier arcs: `OpenWork_History1.md` (threads A–E, runtime rounds 1–4), `_History2.md` (the Vxc repair +
fit-basis interface arc), `_History3.md` (Stage A 2026-09-08: the instruments, the head-to-head table, KP-0, TE).
The durable ⛔ findings left for `doc/Pins.md` (pins 18–22) rather than staying here as prose.

**The three rules this file lives by.**  (1) A ✅ goes to the current history file the day it is written, with a
one-line stub here.  (2) A row states its NEXT CONCRETE ACTION and the ONE record to read; the argument lives
in the record.  (3) A ⛔ that is durable becomes a pin; one that is in the weeds stays in the history — neither
stays here.

---

## 1. NEXT — the queued programme (agreed 2026-09-09)

Steps 1–4 are CLOSED: (1) KP-0 multi-k (2026-09-09); (2) the cleanup sweep + sprint S (2026-09-15); (3) TE test
suite as a product of axes (2026-09-15); (4) the plan polish (2026-09-16).  Records:
`doc/Records/OpenWork_History3.md`, `_History4.md` §"THE QUEUED PROGRAMME".  **A fresh session starts here:**

### ▶ 5. DFT+U — programme step 5 (`doc/Records/ParallelAndOraclePlan.md` Phase 3)

**Status 2026-10-01.**  Orbital-resolved +U (pin 23) is BUILT and CP2K-gated (increments 1–3); our ACBN0
estimator is refuted as a source of U values (pin 25).  The route is **our own linear response (A7,
`doc/LinearResponsePlan.md`)**; the oracle table (matched-PP hp.x: NiO 5.267, FeS2 7.535, SrVO3 6.25, ...) is
banked.  Open: A7 R3 step 4 (facade q loop + Si supercell gate), C1 32-atom MnO supercell sizing, Gate 2 spinel
sizing, C2 shifted-MP fold defect, Li q3 + basis-vs-PP check.

**Read `doc/HubbardUPlan.md` ▶ START HERE** for the exact next actions, gates and gotchas; the full history is
`doc/Records/HubbardUHistory.md` (including this section as it stood before 2026-10-01).

## 2. MAJOR FEATURES — capabilities the code does not have yet

Ordered by the battery roadmap (`doc/BatteryMaterialsRoadmap.md`: Tier 1 = GPW + GGA + spin + DFT+U + forces +
CE/MC on NC PPs; Tier 2 = USPP/PAW + k-point throughput).  `state` is what exists in the tree today.

| feature | why | state 2026-09-16 | next concrete action · record |
|---|---|---|---|
| **DFT+U** | essential for localised 3d — plain LDA/GGA gets voltages badly wrong | NOT STARTED; oracle validated (CP2K); the term faces (`MatrixForward/Adjoint`) exist | **§1 above** |
| **SCF checkpoint/restart (wavefunction + ρ to disk)** | crash-resume (the Oct 6–20 unattended window), a LIBRARY of converged states per material (user 2026-09-27: *"restart any material from a good state"*), the self-consistent-U outer loop across PROCESSES; AIMD's warm start later | **CK-1 ✅ DONE 2026-09-28** (design + execution record → `doc/Records/OpenWork_History4.md` §"CK-1"): `SolidCalculation::SaveState(path)`; `SolidCalcOptions::saveStateTo` (auto-save after EVERY `Converge` — each anneal stage, each ACBN0 outer step — converged or not; written aside and renamed into place); `SolidCalculation::Restart(path, lat, mol, opts, params)` → `Outcome<unique_ptr<SolidCalculation>, RestartRefusal>`, EXACT RESUME vs WARM START with every difference named.  Format `qchem-solid-state 1`: serial HDF5 through `qchem.HDF5` (src/Common), layout + fingerprint classes in `src/Calculation/SolidState.C`.  Gates: UTCalculation `SolidState.*` (7; Si 2×2×2: exact resume ΔE ≤ 2e-15 in 3 iterations Unpol-real and Pol-complex; grid-continuation warm start's FIRST iterate 2e-10 Ha from the converged answer; real↔complex TRIM blocks both ways; refusals on k-mesh / spin group / missing file), UTCommon `HDF5.*` (3) | **CK-2**: a WaveFunction read from disk (`tWaveFunction` without `tSCFWaveFunction` — anticipated by `SCFWaveFunction.C`'s ISP comment) so χ₀/ACBN0/gaps run on a stored state with NO SCF; every CK-1 file already carries C/ε/f for ALL orbitals.  **CK-3**: warm start onto a DIFFERENT k-mesh via the real-space \f$D(\mathbf R)=\sum_kw_kD_ke^{i\mathbf k\cdot\mathbf R}\f$.  CK-1 residuals, each its own small decision: (a) an exact resume still pays ≥ 3 Fock builds, and a NEAR-converged start CRAWLS — ρ_mix halves to 0.5/0.4 and DIIS resets on 1e-12 noise (the Ecut=30 warm start: 9 iterations from 2e-10 Ha) — an accelerator heuristic, not the restart; CK-2 removes the need for the exact-resume SCF; (b) the +U occupation ECHO (n recomputed from the restored D, checked against a saved copy) was NOT built: n is a function of D and the Hamiltonian recomputes it — build it the first time a state disagrees, or with frozen-occupation mode (where n IS independent state and must be saved); (c) no `Restart` overload for an annealed schedule and no mid-stage checkpoint (every N iterations) — add when a run needs one; (d) `h5py` is absent from the system Python, so the Python-side read is untested (the PySCF venv can take it).  States live OUTSIDE git: `~/Code/qchem6-runs/states/<material>/`.  QE `.save` samples: `IntegrationTests/QE/checkpoints/` |
| **DFT+U+J** (Hund's unlike-spin term) | the fractional-SPIN error — magnetic coupling in open-shell TMOs; +U alone leaves it (Macke outlook) | NOT STARTED; ACBN0 delivers J beside U from the same on-site ERIs (§1 step 3) | same term seam as +U, one more scalar per manifold; land after the +U anchor |
| **DFT+U+V** (intersite Hubbard V) | hybridised / charge-transfer insulators where an on-site term cannot restore the bond | NOT STARTED; Macke §5: orbital-resolved U already does most of what +V was added for, so it is a follow-on not a prerequisite | two-centre occupation numbers on the same projector; decide after the O-p manifold question on MnO is answered |
| **Linear response on REAL TRIM blocks** (found 2026-09-28, A7 R2) | every k of a Γ-only or Γ-centred 2×2×2 mesh is TRIM, so with the default LDA stack those blocks run REAL — i.e. almost every run we do (NiO/MnO/SrVO₃ k222, all the A6 materials).  The response path (R1/R2: `tResponse_HT<T>::GetMatrix(const tobs_t<T>*…)`, `OrbitalFrame<T>`, `TransitionBlock<T>`, `AO_TransitionFock<T>`) serves blocks of the RUN's scalar only, so a complex run with real blocks is REFUSED — loudly (`MakeOrbitalFrame` throws), never a wrong number.  Workaround today: the ground state with `forceComplex` — same physics (the 3c-3 gate pins ON == OFF), but complex arithmetic and memory on every block.  ⚠ R0's χ₀ is NOT affected (its Reference is scalar-agnostic): only the self-consistent χ (and so U₀) needs the workaround | NOT STARTED.  Blocks the U₀-vs-hp.x series only by COST, not correctness | two routes — (a) **real-block siblings now**: a `ResponseRealBlock` face per the `Dynamic_HT_RealBlock` idiom (Hartree/XC/+U each get a `GetMatrixR` over their existing scalar-generic `MakeMatrixT` body, which the δ-state already feeds), `FrameBlock` as a per-block scalar variant (as `cd_child_t`), `TransitionBlock` likewise (the composite already takes `tDM_CD<double>` children), `AO_TransitionFock` storing real blocks upcast; ~a day, but it ADDS to the 31 `*R` methods V1.35 exists to delete; (b) **ride V1.35** (`CleanupCandidates.md`: the two-parameter `tDynamic_HT<TBlock,TRun>`), after which the response face is one template with no sibling.  Recommendation: (a) only if the U₀ series is cost-bound on `forceComplex`; measure one material both ways first · `doc/LinearResponsePlan.md` §5d |
| **A7 R3 deferred: efficiency + clean-ups** (logged 2026-09-29 under the user's numbers → efficiency → clean-up order) | R3 lands the RIGHT NUMBERS first; these wait: (a) q-STAR reduction (one q per star, needs the site map for χ_IJ; ≤2× on NiO); (b) the Becke XC gather, the largest bucket per kernel application (~5 of ~11 s on NiO); (c) block-GMRES / warm start across channels and q; (c′) the transition gather at 3.2× the ground state (two `MomentsToPairs` passes; scatter 2.2×); (d) H5's full split (ACBN0's `Apply` onto `HubbardUTarget`, R4). (e) the raster (uniform-XC) route collocates each pair TWICE per kernel application -- once for the Hartree ball, once for the raw XC feed -- where the ground state's CollocMemo replays the second (R3 step 3); (f) the Becke transition forward/adjoint are two SERIAL, unscreened GEMMs per pair (the ground-state ones are threaded).  Also deferred, with their own rows: the real-pair route ("Linear response on REAL TRIM blocks"), CK-2 ("SCF checkpoint/restart").  (Retiring R2's periodic forwarding is DONE: R3 step 3.) | NOT STARTED — by design, until R3's NiO and supercell numbers are in | pick up after R3 step 5; measure first (the §3d sizing table is the baseline) · `doc/LinearResponsePlan.md` §3d "Deferred ledger" |
| **LRT and cRPA as first-class Hubbard-U estimation strategies** | today ACBN0 (on-site ERIs + a screening functional) is the ONLY in-tree route; hp.x and ABINIT's `ucrpa` are external oracles we run and compare against by hand.  User (2026-09-25, reading `doc/HubbardUPlan.md` §7's Carta et al. arXiv:2505.03698): no problem running every material in these papers and supporting BOTH methods natively | NOT STARTED; the abstract seam already exists (`HubbardProjection`/`HubbardUEstimator`, increment 3 — `ACBN0` is one concrete strategy behind it, doc/Pins.md pin 23's 2026-09-25 addendum) | LRT needs a perturb-and-respond capability (dn/dα on the manifold, doc/HubbardUPlan.md §5's DFPT-adjacent open question) we do not have yet; cRPA needs χ0 in a product basis (screening's own §2 route (d)) — both large, so this is a DIP placeholder not a near-term build.  Land ONE new concrete strategy behind the existing face when either becomes buildable, never a special case |
| **A THIRD independent U oracle: CP2K finite-α LRT (CK-alpha)** | A7's DFPT and QE's `hp.x` are both validated against each other, but a bug shared by two Sternheimer-family implementations wouldn't be caught by either — a THIRD oracle built on the ORIGINAL (pre-DFPT) Cococcioni–de Gironcoli recipe (converge at α=±1e-3 Ha, χ=Δn/Δα from the definition, no solver/kernel at all) is a genuinely independent check, and it's cheap: CP2K already had an unused `alpha` keyword, just wired to the wrong backend | ✅ **PATCH LANDED 2026-09-29**, `~/Code/cp2k` branch `ck-alpha` (commit `b5430fa`): CP2K's `&DFT_PLUS_U ALPHA` keyword existed but was `#if defined(__SIRIUS)`-gated — parsed only for the SIRIUS/pwdft backend, dead for the native Quickstep GPW path everyone (including our own CP2K comparisons) actually uses.  Un-gated the one keyword-read (`qs_kind_types.F`), threaded `alpha` through both GPW projector flavours (`dft_plus_u.F` `lowdin`/`mulliken`: `v_block(isgf,isgf) += alpha`, energy `+= alpha*trq`, and the `IF (u_minus_j==0) CYCLE` guard now also checks alpha so a PURE alpha-probe run at U_in=0 — the case this recipe needs — doesn't skip the atom).  `mulliken_charges` (a separate reporting/forces routine) deliberately left untouched, out of scope for a single-point probe.  Built as `cp2k_ckalpha.ssmp` (renamed via `OUTPUT_NAME`, never touches the pristine `/usr/bin/cp2k.psmp` oracle `doc/Records/CP2KBuild.md` validates every row against; fully static, no `.so` of its own).  **Smoke-tested, not yet numerically validated**: a native-PADE (no libxc) single-Ni deck with `U_MINUS_J=0, ALPHA=0.5 eV` gives a nonzero, iteration-varying DFT+U energy (0.0794→0.0849 Ha across SCF steps) — proof the mechanism fires every iteration, not a one-off; before the patch this would have been exactly 0.0 | ✅ **NUMERICALLY VALIDATED 2026-09-30**: matched Si deck (`IntegrationTests/CP2K/ckalpha/si_ckalpha_a{0,p,m}.inp`, FCC a=10.26 bohr, SIPP-SR/GTH-PADE-q4, Γ only, native `PADE` XC, `PLUS_U_METHOD LOWDIN`, U_MINUS_J=0 + `ALPHA [hartree] ±1.0E-3` on the Si1 p-shell (L=1) only — byte-for-byte the same system as `src/Response/tests/Kernel.C ResponsePolarizability.GPW_Si_Chi_eqFiniteDifferenceCDFT`).  **A UNIT TRAP found and resolved on the way**: CP2K's `dft_plus_u.F` scales its reported `trq` by `fspin` (0.5 for a restricted/RKS run, 1.0 for UKS — `src/dft_plus_u.F:317-319`), so `E_DFT+U = alpha*trq_reported` reads as HALF the true manifold occupation for our closed-shell Si run; read naively, χ comes out 2× too small.  Doubling (`n_true = 2·E_DFT+U/alpha`, exact since U_MINUS_J=0 leaves no other term) gives **n_true(+α) = 2.985484, n_true(−α) = 3.014516** — matching our own gtest's printed `n(+a) 2.98549  n(-a) 3.01451` to 5 significant figures — and **χ_CP2K = −14.5164 Ha⁻¹ vs our χ_FD = χ_LR = −14.5117 Ha⁻¹, a 0.033% relative difference**.  Two independent codes, independent DFT+U implementations (Dudarev/LOWDIN in both, but unrelated code), and — critically — one via a DFPT solver cross-checked against its own finite difference, the other via nothing but the finite difference itself, agree to 3 parts in 10⁴.  **This is the third-oracle validation the row exists for.**  Logs: `IntegrationTests/CP2K/ckalpha/si_ckalpha_a{0,p,m}.out` (not committed — regenerate from the decks; `cp2k_ckalpha.ssmp` and its build tree live outside this repo) | **NEXT**: (1) land a committed gtest or `gpwprobe` arm that automates this cross-check (today it was three manual `cp2k_ckalpha.ssmp` runs + hand arithmetic for the fspin correction) so it can be repeated on NiO/MnO without re-deriving the unit trap; (2) run the SAME recipe at U_in ≠ 0 with V_Hub FROZEN in the ±α runs (LinearResponsePlan.md's matching rules: freeze V_Hub, `doc/LinearResponsePlan.md` L674-692) — CP2K's own +U re-occupies every SCF step, so this needs either a CP2K-side freeze (not built) or accepting the unfrozen-vs-frozen gap measured on our own code (Si 2 eV: −17.65 unfrozen vs −14.42 frozen) as the expected offset; (3) separately, **a real but UNRELATED bug found on the way** (2026-09-29, still open): `-DCP2K_USE_LIBXC=ON` against qchem6's own patched libxc fork (`~/opt/libxc-qchem-patches`) crashes CP2K's `XC_FUNCTIONAL` section builder at startup — `"trying to add a subsection with a name (LDA_C_1D_CSS) that was already used"` (`input_section_types.F:590`).  Every committed CP2K oracle deck in this repo uses libxc-style split functional names (`LDA_X`+`LDA_C_VWN`), so THIS build can't reproduce them verbatim yet (native `PADE` works fine, no libxc needed, and is enough for the alpha probe) — worth its own investigation, separate from CK-alpha |
| **PBE / GGA** (then PBEsol, BLYP) | THE materials workhorse; #1 for the north-star | NOT STARTED; `Hamiltonian::Model` can list `PBE` with a "not wired" throw; collocation emits ρ only, not {ρ, ∇ρ} | build the ∇ρ collocation + the `∇·` term in the potential; prerequisite: retire the `GetEpsXc()=0.75*GetVxc()` base default (exact for Dirac exchange only — silent-wrong the day a GGA forgets to override; `CleanupCandidates.md` I.1 residual).  Spin-native from day one (pin 5) · `doc/OldPlans/FacadeDFTPlan.md` |
| **Hybrid functionals** (PBE0, B3LYP, HSE06) | molecular gold standard / solid band gaps | NOT STARTED; HF exchange exists for atoms/molecules (`Vxc`/`VxcPol` on `tDynamic_HF_HT`), **no HF for solids** (`IrrepCD<dcmplx>::AccumulateDirect` asserts out) | needs periodic exact exchange first — a real track, not an enum; design the canonical-pair scatter so periodic HF inherits it (`doc/OldPlans/ERI4Rework.md` §9) |
| **GW** (G₀W₀ quasiparticle corrections; RPA/ACFDT total energies ride the same χ₀ and W) | PARKED — a SPECTRAL capability (gaps, band alignment, photoemission), which the voltage curve does not ask for; RPA correlation is the total-energy cousin that WOULD matter for energetics.  Asked 2026-09-16 | NOT STARTED; what it needs: the unoccupied manifold (FREE in a Gaussian basis — PW codes pay for hundreds of empty bands), χ₀ in a product basis (= our density-fit basis, the RI basis GW codes use), Σ_x = periodic EXACT EXCHANGE (**missing**, the same prerequisite as hybrids), ε(q,ω) frequency integration + the q→0 head/wings (the genuinely GW-specific part).  O(N⁴) conventional, N³ low-scaling — 1–2 orders above +U on the same cell | stays behind +U, GGA, forces; moves up only if RPA total energies are wanted for energetics.  Oracle exists: CP2K periodic G₀W₀ in GPW (Wilhelm et al., low-scaling).  Dependency chain: periodic exact exchange → hybrids → GW/RPA |
| **LibXC-polarized** | the functional zoo in two spin channels | `Libxc_LDA` is UNPOLARIZED-ONLY by construction (never passes two channels; `Factory` throws for `SpinGroup::Polarized` + `XC::LibXC`) | pass libxc's `XC_POLARIZED` contract through the spin-native `ExFunctional` face; gate against `VWN5PolarizedMatchesLibxc` |
| **Forces** (Hellmann–Feynman + Pulay, incl. dV_PP/dR) | Tier 1; relaxations and phonons — and the PIVOT of every temperature-dependent property: τ(T) for band transport, polaron barriers, Li migration barriers, AIMD, lattice expansion all hang off it | NOT STARTED; roadmap hooks: keep `dV_PP/dR` computable, the collocation adjoint must support position derivatives | design note first (which terms need a gradient face) · `doc/BatteryMaterialsRoadmap.md` stage 3 |
| **Boltzmann transport (CRTA) + Seebeck** — the one transport capability that is nearly free for us | σ_αβ(T,μ) = e²∫dε(−∂f/∂ε)Σ_αβ(ε), Σ = Σ_nk v⊗v τ δ(ε−ε_nk).  In CRTA σ/τ and the τ-INDEPENDENT Seebeck S(T) come out; T enters through the Fermi window and μ(T) | NOT STARTED, but the ingredients exist: ε_nk at ANY k from the real-space lattice sums H(R), S(R) that `LatticeSum1E` enumerates (no Wannier interpolation — the step PW codes pay for); v_nk = i Σ_R R e^{ik·R}⟨ψ\|H(R)−εS(R)\|ψ⟩ is one more contraction; μ(T) = `TakeElectronsFermi` | store H(R)/S(R) (the B_ij(R) memo, row KP), a dense-k eigensolver loop (10⁴–10⁵ k), the velocity contraction, the Fermi-window integral.  Oracle: BoltzTraP2 fed our ε_nk.  ⚠ A real τ(T) = electron–phonon (phonons ⇒ forces; e-ph matrix elements = EPW-class) — behind forces.  Asked 2026-09-16 |
| **Polaron-hopping conductivity** — what LiMn₂O₄ / LiFePO₄ / MnO actually do | small polarons: the carrier localises on one Mn (Mn³⁺/Mn⁴⁺, the Jahn–Teller e_g electron) with its lattice distortion and hops thermally, σ(T) = (σ₀/T) exp(−E_a/kT); band transport is the wrong model | NOT STARTED.  Needs, in order: **+U with occupation CONTROL** to put the carrier on a chosen site (the frozen/constrained-occupation mode already in step 5's day-one interface; orbital resolution matters — the polaron IS the e_g electron) → **forces + relaxation** (the polaron is electron + distortion) → the hopping barrier E_a by NEB between site A and site B, or Marcus/Holstein from the two constrained diabatic states → attempt frequency (a phonon) | after step 5 and forces; the constrained-occupation half is the part we get first.  User 2026-09-16: *"I was not aware of 2"* — worth a note in the +U design that occupation control has TWO clients (LR-cDFT and polarons) |
| **Ionic (Li⁺) conductivity** | σ_ion(T) = n q² D(T)/kT (Nernst–Einstein), D(T) from migration barriers E_m; the occupancy/vacancy side is the lattice-gas / CE / MC stage | NOT STARTED; behind forces (NEB) and the lattice gas.  ★ **USER PIN 2026-09-16: E_m is a SET, not a number** — *"you have to try various routes (that are not identical under symmetry folding).  Each route has its own E_m (and multiplicity) … if two or more E_m are close you need to account for all of them."*  ⇒ enumerate the symmetry-INEQUIVALENT migration paths as ORBITS of (site → neighbour-site) pairs under the space group (our `Fold`/`SymOp` machinery is exactly the enumerator), NEB each representative once, carry each path's multiplicity z_i, and combine as D = (1/6)Σ_i z_i ν_i a_i² exp(−E_{m,i}/kT) when paths are independent — or **kinetic Monte Carlo on the lattice** when they couple (percolation, concentration dependence), which is the same lattice-gas machinery.  Never report one barrier | NEB is a forces client; the path-orbit enumeration is a symmetry client we could build now; AIMD is the brute-force cross-check (all paths at once, but needs high T and thousands of force evaluations) |
| **Molecular dynamics (BOMD / XL-BOMD)** — and AIMD as its consumer | Li diffusion by brute force, finite-T structure, the AIMD cross-check on the NEB path-orbit picture | NOT STARTED.  ★ DESIGN NOTE (user + Claude, 2026-09-16): Car–Parrinello is a PLANE-WAVE-native trick (fictitious electron mass; cheap H·ψ by FFT; 10⁵ coefficients to avoid diagonalising) — in a Gaussian basis H(k) is small and DENSE (118 → ~1000 on a 32-atom cell) and building it dwarfs diagonalising it, which is why CP2K's own GPW engine runs Born–Oppenheimer MD with density/orbital EXTRAPOLATION (ASPC) or extended-Lagrangian BOMD (Niklasson), not CP.  ⇒ what we would add, WITHOUT touching the abstract faces: (1) an MD driver above the SCF (Verlet + thermostat); (2) **a dedicated `tSCFIterator` type** whose SEED is the propagated/extrapolated density and whose loop-face runs a few iterations to a loose tolerance — the four role seams (`SCFStrategyPlan.md` §2) stay as they are; (3) **a warm-started `tLASolver` concrete** (Davidson/LOBPCG seeded with the previous step's eigenvectors, behind the existing `Solve`) — Lanczos per se buys little on dense n≈10³, WARM STARTING is what pays; OT/GDM warm-started from the previous orbitals is the direct-min equivalent (row OT).  ⚠ GPW-specific: the EGG-BOX effect — atoms moving across the fixed uniform fit grid ripple the forces; the atom-centred Becke mesh moves with the atoms and is immune | behind forces; then the iterator type is small.  Oracle: CP2K MD (same engine class) |
| **USPP / PAW** (augmentation facet) | Tier 2 — VASP-class affordability | NOT STARTED, deliberately (the roadmap's reframe: correctness physics first) | do not bake `S=I` or `ρ=ΣDχχ` into new PP or density code; pin 21 records why augmentation breaks "ρ<0 ⇒ D not PSD" |
| **OT — orbital transformation minimiser** | the minimiser CP2K ships; the ONLY way to time a minimiser against theirs; gates lever C | NOT STARTED; the role seams anticipate another direct minimiser (`SCFStrategyPlan.md` §7); GDM as built is fixed-occupation (pin 15) | build OT beside GDM under the accelerator/loop-driver seam, WITH the smearing-aware search direction (OT+smearing is a coupled orbital+occupation minimisation, not forbidden); then time OT-vs-OT and re-open lever C · `doc/Records/SCFStrategyPlan.md` §7, `doc/Records/OTNotes.md` |
| **k-point parallelism** (row KP) | the one parallel axis every other code has (CP2K `PARALLEL_GROUP_SIZE`, confirmed in source; QE `-nk`, VASP `KPAR` believed, not verified) | ✅ the pre-warm exists (`tHamiltonian::RefreshForDensity`, 2026-09-08 — every k-independent memo is warmed before the block loop); ~~one write remains INSIDE the loop (`itsCache` keyed by `Irrep`)~~ **STALE, checked 2026-09-27: R1.0h's `HT_SlotOwner::PrepareSlots` pre-creates those slots before the loop** (`HamiltonianTerm.C`); `itsByL/itsByLSeen` is the opt-in `GPW_NL_PER_L` diagnostic only | shared prologue → read-only parallel k loop → density reduction.  ★ **MEASURED 2026-09-27 — the embarrassment has arrived (A7 R0, NiO AFM-II +U, k 2×2×2 = 16 blocks, `gpwprobe nio`):** `perf` on the SERIAL run: block-loop Fock build (gather) ~44 % of cycles, collocation `Contract` (OUTSIDE the block loop) ~38 %, ~1.2 of 16 cores busy.  **Lever 0 was free: `GPW_OMP_THREADS=12`** (default 1) → ~8.5 cores busy, setup 258 s → 79 s, ~40 s/iteration.  Order proposed: (1) threads ON for every multi-k run (recipe), (2) the cross-k gather memo (§4b "k-scaling gap": 16 blocks over only 2 distinct fields ⇒ the gather is ~8× redundant — work REMOVAL), (3) KP for what remains of the block loop — its ceiling on this box is now the ~2× of idle cores, and it must be designed against the inner pair-loop OMP (pin: nested parallel sections).  Not started · History4 row KP |
| **Space-group irreps as block labels** (T⋊P — the next G row of pin 14) | Tier-A BZ reduction beyond the point-group fold; the IBZ weights are per-k already | the fold under the MESH-symmetry subgroup exists (KP-0); irreps of the little group do not | lands in `qcSymmetry.Lattice_3D` + the `Gaussian.Lattice` container, touching no library boundary · `doc/Records/SymmetryUpgradePlan.md` §9 |
| **SSB descent** — the methodical symmetry route | today MnO's AFM-II is ASSUMED, never derived; the free run is first-class but blind | design in `SymmetryUpgradePlan.md` §3b; exists: `SymmetryDefects`, the ops chokepoint; does NOT exist: `Impose::Subgroup`, subgroup closure, crystal irreps, **CD persistence (nothing at all)** | step 3 cannot be a single free iteration (the symmetric solution is a stationary point; SSB is second-order) — it must measure GROWTH or CURVATURE · `SymmetryUpgradePlan.md` §3b |
| **The second magnetic material** — and the derived order parameter | only the CELL is material-specific (user, 2026-08-25); `m_stag` hardcodes MnO's two Mn sites and a 0.7-bohr offset | `siteSpins` decoration + integrated site moments both live on the run now, so \f$m_{order}=\sum_A\sigma_A\mu_A/\sum_A|\sigma_A|\f$ is derivable for ANY collinear ordering | derive it when the SECOND material arrives (one cell cannot tell material-specific values from MnO's accidents) · History4 "ONLY THE CELL IS MATERIAL-SPECIFIC" |
| **Fermi smearing, finished** | metals and the anneal | Fermi–Dirac per block + `GlobalMu`/`ShFermi` reservoirs exist; kT is a hand knob | (a) principled kT tied to the gap / DOS / a target entropy (pin 15 is the constraint); (b) Gaussian / MP / cold flavours + the ½(E+A) T→0 extrapolation reported beside E, −TS, A — decide per battery need (FD is the true finite-T physics; MP/cold are numerically nicer for a T→0 answer; ⚠ MP/cold give NEGATIVE occupations, pin 21's canary) · `doc/Records/GPWPlan1.md` "Future considerations" |
| **Molecular spin-resolved SAD seed** | the Hund-split tables exist; only the PW `SeedCD` reads them | molecular `NumericCD` still hands a polarized run ρ/2 per channel | channel-aware `NumericCD` assembly + an O₂-triplet gate (Hund-split seed vs ρ/2: same basin, fewer iterations).  Feature wish, not a defect |
| **Diffuse-basis ACTUATOR** / the vet-stage symmetric trim | the detector (`PivotedCholeskyDrops`, `basis.removed` report) landed; nothing ACTS | no `Prune(indices)` exists; ortho-time pivot filtering is the only trim | decide auto-prune (`IrrepBasisSet::Prune` + `BasisSet::Prune`, RKB prunes paired large+small) vs report-only-forever (the 80/20: the user reruns either way).  **Pin 22 governs the shape**: vet-stage, a property of S made once, whole ORBITS never single AOs, reported as a basis not indices; ortho-time filtering becomes the fallback.  Free controlled experiment: `VALENCE_LOWQ_VA` under Cartesian d is rank-deficient by 10 and auto-drops to exactly SR's 122 — a null control; runs 58–60 (O₁ p(0.18) vs O₂ s(0.15)) are the real evidence.  ★ **DECIDED 2026-09-23 (user, pin 22 addendum): AUTO-PRUNE, not report-only** — the vet-stage trim is an automatic trim and stays one; what is refuted is auto-trimming in the SCRIPT (retired) and at ORTHO TIME.  Ortho-time gets two behaviours only — shut up and work, or make noise enough to fix the BASIS — and the cure for its bare-index report is an **exception** carrying indices/pivots, caught where the basis is owned, NOT a decorated `LASolver` return type (user: cleaner than fallible flags).  ⚠ **Needs a slew of unit tests, and two axes they must cover**: (a) under CARTESIAN d/f a shell is not a pure *l* — the *l*−2 contaminants (s in d, p in f) mean a "whole orbit" carries two characters at once; (b) the rank decision depends critically on LATTICE SPACING, so a trim validated on one cell says nothing about a denser one · History4 "Continuous — CLEANUP" |
| **libcint lattice engine** (`PG_LibCint` realises `LatticeSum1E`) | the faster 1E/KB/3C engine for GPW | = the ISP-split `LatticeSum1E` that is V1.38's prerequisite | `CleanupCandidates.md` V1.38 (stashed) |
| **Spherical SALC S3b** — the libcint-spherical extractor | the one empty cell of the molecular grid | S1–S5 done; the in-house spherical SALC ships without it | must match libcint's real-harmonic ORDER and NORMALISATION (a foreign convention); libcint-spherical presents AS a `PGData` with spherical components (a trap).  Genuinely separable · `doc/OldPlans/SphericalSALCPlan.md` |
| **valgen `--auto`** — rule-based valence-window refinement | the next d-metal basis | plan, not built | build when a second d-metal basis is needed · `GPWPlan1.md` "valgen --auto" |
| **The run report for the GUI** | the binding side's consumer | `qchem.Reporting` complete; the wishlist waits on a consumer | `meta` section (cheap, one `EmitSection` in `Converge`); field-metadata registry (code key / terse label / hover text, render-side only); detail-level FILTER; `Renderer` DIP split; `RollingFileSink`; `basis.removed` named by L/α/atom; `schemaVersion`; structure/symmetry/irreps/Hamiltonian sections; HDF5 sidecar; a **"literature units" display toggle** (idea, user 2026-09-24, prompted by ABINIT reporting +U's U/J in eV but PW cutoffs in Ry — every code picks its own convention per QUANTITY, not one global unit system) — per-field unit choice in the metadata registry above, not a second internal unit system · `doc/Records/RunReportPlan.md` |
| **Lattice gas / cluster expansion / MC** | Tier 1's last stage — the actual voltage curve | specced, deliberately not built | `doc/LatticeGasPlan.md` |
| **A second oracle** (QE first; Elk for all-electron; GPAW/SIESTA only as GPW-like timing peers) | a question ONE oracle cannot answer | `~/Code/q-e`, `~/Code/abinit`, VASP all built (CLAUDE.md); nothing run against them yet | ⚠ TRIGGERED ONLY by such a question — today that is §4 row "MnO accuracy" (−99.7 mHa vs CP2K, operator not named).  Also cheap and their regime: CP2K's own 32-atom MnO supercell, to close the `Benchmark.md` §7b caveat (is their 1.09× OMP a never-parallelised route or too few tasks) · `doc/Records/ParallelAndOraclePlan.md` Phase 4 |

---

## 3. NON-OOD CLEANUP — tooling, build, hygiene

(The SOLID/OOD debt list — faces, casts, term architecture — is `doc/CleanupCandidates.md`.  This is the rest.)

| item | what | next concrete action |
|---|---|---|
| **Module toolchain** | `import std;` + a modular Blaze fork — banish the preprocessor; Clang-only modules | `doc/ModuleToolchainPlan.md` (not started); `doc/Records/cmakenotes.md` has the build notes |
| **Env-knob graduation** (GPWPlan1 item 1; N5's remainder) | **~45 `GPW_*` `getenv` knobs remain in `src/`** (`grep -rn 'getenv("' src`); `raster`/`cutoffFactor` are TYPED options the `CP2K_COMPAT` policy does not reach | grade each: verification instrument / ops valve (documented env, keep) vs a setting a user might tune (a typed `SolidCalcOptions` field, or the `CP2K_COMPAT` deviation list).  Pin 12 is the criterion.  ⚠ `GPW_BECKE_L/NR/ALPHA` are consulted ONLY for arguments passed `<0` — they silently do nothing against a caller-supplied degree |
| **`GPW_OMP_THREADS` naming and semantics are confused** (found 2026-09-30, CK-alpha/MnO Mn-3d session: a user-observed "500% CPU" on a run whose own console banner said `GPW_OMP_THREADS=1 (BLAS pinned to 1)`) | Thread control is not a GPW/basis-set setting — the name says otherwise, and it is not even the WHOLE story: `qchem::WorkerThreads()` (`src/Common/Parallel.C`) gates the GPW pair loops, the PW Hartree/XC/PP terms and the response GEMM (all default to 1, honoured), but `src/Structure/Imp/UnitCell.C`'s Becke-mesh construction is a SEPARATE, DELIBERATELY-always-parallel region (bit-identical at any thread count, so the authors let it default to the OpenMP runtime's own team size — this box's 16 — and only CAPS it if `GPW_OMP_THREADS` is set) — which is exactly what fired during the MnO run's setup.  User (2026-09-30): we want ONE flag, `QCHEM_OPENMP_THREADS`, and `=1` must mean 1 EVERYWHERE, including inside BLAS/LAPACK (today's `PinBlasToOneThread` calls `openblas_set_num_threads`, unverified against the reference `liblapack.so.3` this binary also links — a routine that happens to be single-threaded by construction, not by any explicit pin, is a latent trap the next linked LAPACK could break).  **Open: what should `QCHEM_OPENMP_THREADS=0` mean** — decide before renaming, since `GPW_OMP_THREADS`'s unset-vs-explicit-0 distinction does not obviously generalise | rename `GPW_OMP_THREADS` → `QCHEM_OPENMP_THREADS` (one flag, no material/module-scoped variants); audit every `#pragma omp parallel` site (`grep -rn "pragma omp parallel" src`) against it, starting with `UnitCell.C`'s Becke-mesh region; verify the BLAS/LAPACK pin actually holds at `=1` (a quick `ps -L`/thread-count check on a run that does real Cholesky/eigensolve work, not just GEMMs); rule on `=0`'s meaning (candidates: "no cap, OpenMP's own default" [today's unset-GPW_OMP_THREADS behaviour for the Becke region] vs "explicitly serial, same as =1" vs "reject the value") and write it down here once decided |
| **External run-data organization** (found/fixed 2026-09-30: user noticed `IntegrationTests/QE/tmp/` showing dirty in every `git status`, which raised the bigger question) | Four codes (CP2K, QE, ABINIT, our own `qchem6`) each generate decks/logs/checkpoints, and the storage had grown inconsistent: `~/Code/cp2k-runs/` was one flat pile of ~70 files for 6+ materials (plus a 460 MB duplicate `.kp` restart pair); `~/Code/abinit-runs/` mixed loose files with ad hoc subfolders; there was no `~/Code/qe-runs/` sibling at all, so QE output split three ways — committed decks (correct), untracked scratch left inside the repo (the `git status` trigger), and one run (`hp_NiOgO`) dumped under `qchem6-runs` though the compute was QE's; `qchem6-runs/` itself mixed campaign-code folders (`a7_r2`, `a7_r3`), ad hoc names (`gate1`, which turned out to hold TWO materials), and material names as siblings, with only `states/<material>/` following a sound pattern | ✅ **DONE 2026-09-30 (this session): the convention is now `~/Code/{cp2k,qe,abinit,qchem6}-runs/<Material>/<descriptive-name>.{ext}`**, material spelled consistently with `materials.json`/`doc/HubbardUPlan.md`'s table, elemental/PP-validation runs not tied to one material under `_atoms/`, checkpoints under `<Material>/states/`.  Applied: `.gitignore` now covers `IntegrationTests/QE/tmp/` + `*.UPF` (closes the git-dirty trigger); `cp2k-runs`, `abinit-runs`, `qchem6-runs` all reorganized into this shape (pure `mv`, nothing deleted); `qe-runs/` created and `hp_NiOgO` moved into it as `qe-runs/NiO/`; `gate1` split into `LiMn2O4/` and `MnO2/`.  **Still open**: (1) the 460 MB duplicate `mno_afm2_gpw_sr_222g-RESTART.kp`/`.kp.bak-1` pair in `cp2k-runs/MnO/` — a deletion, deliberately NOT done without asking; (2) `qchem6-runs/batch/`'s job-queue infrastructure (`queue/done/lock/logs/work/`) should stay pure orchestration scratch, but today's jobs left their real output sitting in `batch/work/<job>/` rather than "graduating" to `<app>-runs/<material>/` on completion — either do this by hand each time or teach the job scripts (or the driver) to copy the deliverable files to their proper home when a job lands in `done/`; (3) no enforcement — a future session can still drop files in the wrong place, this is a convention not a guard.  **Also raised, unresolved**: the user recalled a web archive for computational-materials-science run data and wondered about using it instead of trusting a local SSD with everything — candidates found (not yet acted on, needs the user's own account, not something to sign up for on their behalf): [NOMAD](https://nomad-lab.eu) (code-agnostic, parses raw input/output from many codes including CP2K/QE/ABINIT, zip-upload) and [Materials Cloud](https://www.materialscloud.org/) (AiiDA/QE-centric, same EPFL/Marzari group behind `hp.x`; Carta et al.'s own KCuF₃/Sr₂FeO₄ inputs already reached us via a `materials_cloud_submission` folder, so there is already a live precedent for using it).  If adopted, it would sit ALONGSIDE this local convention (an archive for finished/citable results, not a replacement for day-to-day scratch), not instead of it |
| **`MinΔρ` compares three different quantities** (the A4 Δρ/N gate) | `LinearMixer::Mix` normalises by charge, `ReDampMix` does not, `KerkerMixer::MixField` takes an ∞-norm over G-coefficients — one threshold, three scales, so `MinΔρ` means something different per recipe and per system size; and Δρ measures the MIXER'S STEP, not the distance to the answer (two mixers floored 8e-7 Ha apart at Δρ values 5× apart) | one intensive gate, Δρ/N, in one place (`doc/Records/SCFStrategyPlan.md` "Δρ convergence gate should be intensive"); anchor-moving ⇒ sprint S (§4).  Related: `DidConverge()` disagreeing with the run's own "DENSITY-DEGENERATE (benign)" fingerprint, and the fingerprint's overconfident "raise NMaxIter" advice |
| **The SCF banner names the wrong mixer** | `Calculation.C:122` prints `Pul` when Pulay depth > 0 and never mentions Kerker, though `MakeGSpaceMixer` composes them (`[Pulay] ENABLED … G0=1` has the truth); a benchmark reader would conclude the preconditioner was swapped out.  With `KerkerG0=0` the fallback to linear D-mixing prints no mixer line at all | one line: print the composition (`Ker+Pul(8)`), and print the fallback |
| **`_Long` test budget + ctest label** | TestSuitePlan ruling 5 proposed 60 s CPU (de-facto ceiling 74 s, `GPW.XCPotentialConsistencyFD`); no `ctest -L long` label exists; the 5-minute MnO AFM-II gate is `DISABLED_` for that reason | set the budget, add the label, promote `GPW_MnO.DISABLED_Γ_Shub_Pol_Smear_Anchor` under it |
| **`GPW_CONTRACT_CUBE=0` can rot** | the reference box walk is an investigation opt-out nothing exercises by default (792/792 both ways on 2026-08-27) | run `GPW_CONTRACT_CUBE=0 ctest -j8` beside the plain sweep at any breakpoint that touches the collocation path |
| **`M_PG_BoxWalk.WhereTheContractionSpendsItsTime` flakes under `-j8`** | it asserts on wall-clock | assert on a ratio of counts, or make it an instrument (`gpwprobe`) |
| **`GPW_NaF.DISABLED_Γ_GridContinuation`** | needs a facade grid-continuation face | small facade addition, then re-enable |
| **The PW basis family has no facade** | `SolidCalculation` is built over a Gaussian basis; the 2 PW SCF drivers live in `IntegrationTests/PW/Harness.C` | grow a basis-family axis on the facade, then retire the harness |
| **`MakeWater()` etc. inline in the molecular tests** | `qchem.Materials` has the 4 molecules; the molecular tests do not read them yet | mechanical, no `src/` consumer, not urgent |
| **Source comments cite the old flat `doc/` paths** | `doc/GPWPlan.md` ×35, `doc/SymmetryUpgradePlan.md` ×59, `doc/RealComplexPlan.md` ×44 … now under `Records/` or `OldPlans/` | user: fine as is (findable by name).  If ever done: one sed, its own commit, when nothing is building |
| **Low-rank D: qualify the code's own claim** | the doc string says *"the rank is the same from tol 1e-6 to 1e-12, so the cut is not a tuning decision"* — a kT=0 statement; at kT=5e-3 the pivot spectrum has a thermal tail at ~7e-6, a 4–5 decade gap, not 12 | qualify, do not delete; make the pivoted-Cholesky failure LOUD and route to the eigen split (pin 21) |
| **Build flags** | ✅ settled: Release `-O2` is a DELIBERATE choice (CMakeLists.txt), `-march=native` the Release default since 2026-09-04 (it licenses FMA contraction — bit-identical anchors are re-checked, not assumed); `QCHEM_ARCH_EXPERIMENT` is the opt-in A/B | nothing |

---

## 4. REMAINING TODO — measurements, performance, accuracy

Each row: what is open · the next concrete action · the record.  Priority is roughly top-down inside each group.

### 4a. Accuracy

| row | what is open | next concrete action · record |
|---|---|---|
| **Shifted-MP fold lowers Si by 1.02 mHa** (found 2026-09-20 by the rule-3f re-take) | `GPW_Si.k222s_Imp_CP2K`: imposed −7.868473429 under EVERY criterion and both XC grids; FREE −7.867452508 = CP2K's −7.867436530 to 16 µHa.  The k=±¼ shifted 2×2×2 MP mesh is the suite's only fractional-k (non-TRIM) sampling, and the point-group fold of it — star weights, the ρ star-average, or the TRIM/complex block split — moves the energy by 1 mHa DOWNWARD.  Charge is 8 in both, so it is not KP-0's weight sum | first PIN which half: (a) `QCHEM_IMPOSE_SYMMETRY=1` with the ρ star-average disarmed vs armed (R1.0r's question — the shifted mesh is invariant under the cubic group, but `DetectPointOps` star-averages ρ under the full 48 whatever the mesh); (b) the folded k-set and weights printed against the unfolded 8 (pin 13's integrality test passes — does the STAR SIZE?); (c) the same A/B on the Γ-centred 2×2×2 (all TRIM), which agrees imposed/free.  A 1 mHa fold error on the fractional-k mesh is a sampling defect that every future k-mesh run inherits; fix before KP-1 · `doc/Benchmark.md` §5a re-take, `feedback_complex_type_vs_value` |
| **NiO VA: the diffuse Ni s decides insulator vs metal** (found 2026-09-27 by A7 R0) | NiO AFM-II U=3 eV, k 2×2×2, `orthofull`: at `orthoTol=1e-4` (pivoted Cholesky keeps pivots to 2e-4) every recipe — free Ladder+MOM, free deck-shaped, Shubnikov-imposed — converges GAPLESS (one empty Γ level below occupied levels elsewhere; E = −106.7348); at `1e-3`, which drops each Ni's FIRST AO (the α = 0.06 s of the VA block `s 7 × {0.06..28}`), it is a 2.18 eV insulator at E = −106.3729, **0.36 Ha HIGHER**.  hp.x on the same deck: insulating, 2.86 eV.  ⚠ HubbardUPlan's NiO ACBN0 rows were taken at 1e-4 (Γ-only, where the Γ ghost has no other k to invert against) ★ **2026-09-27 follow-up: the XC QUADRATURE IS EXONERATED** — at 1e-4, imposed: Becke default −106.7348334, Becke nR 80 / L 35 −106.7334395, uniform 96 Ha −106.7334158, all gapless with the same Γ level (ε ≈ 0.2099); fine Becke = uniform to 24 µHa at under half the points (default Becke sizing 1.4 mHa off — a separate data point for "Size the Becke grid").  ★ **The Γ level IS QE's CBM, 3.4 eV too low**: hp.x's `NiOgO.scf.2` has its conduction minimum at Γ (band 17, 13.33 eV; Γ direct gap 3.5 eV) — the dispersive Ni-4s/O-3s band — ours has a Γ direct gap of ~0.13 eV.  A state BELOW the plane-wave reference cannot be basis incompleteness (Ritz upper bound at fixed H): it is ILL-CONDITIONING × INTEGRAL ERROR — the state lives in S's near-null direction (pivot 2e-4) where ε ≈ c†Hc/c†Sc amplifies tiny H/S errors (pin 7); the 0.36 Ha drop is the same ghost (GPW is not strictly variational).  ⇒ the 1e-3 insulator (2.18 eV vs QE 2.86) is likely the PHYSICAL state ★★ **2026-09-27, the VET-STAGE TRIM landed (`c0b1f4fd`, pin 22) and exposed a SUBSET DIVE.**  The vet removes Ni s {0.06} from both sites (ortho then keeps 126/126 in every block — a consistent basis at last), and **"VA minus Ni s 0.06" DIVES: E = −134.27 (27.5 Ha BELOW the full VA), Een −189.9 vs −159.0**, 23 Ha low already at iteration 1 from the same IonicSAD seed.  A SUBSET must be variationally HIGHER (Ritz).  Excluded by A/B (3 iterations each, identical to 2 mHa): the vet's in-process trial builds / any cache (a STATED trim built once, `NIO_TRIM=28:0:0.06`, reproduces −125.517135479 to all digits); the lattice-sum reach (`GPW_SCREEN_EPS=1e-14`, 339 cells); the V_loc-long G-ball (`GPW_LONG_SWEEP=1`).  eps 1e-14 on the FULL basis moves E ~20 mHa and leaves the Γ ghost.  ⇒ the SAME CLASS as "The 136-function span" (MnO 132-of-136 dove 20.7 Ha): **some term's matrix elements are not SUBSET-INVARIANT** — ⟨φ_i|V|φ_j⟩ between two KEPT functions changes when a third leaves.  The orthoTol 1e-3 "insulator" never met it only because its per-block drops were inconsistent (index 1 = Ni s 0.167 in one block, 0 in another).  Logs `~/Code/qchem6-runs/a7_r0_nio/` ★★★ **RESOLVED 2026-09-28 — it was a PSEUDOPOTENTIAL GHOST STATE in a near-null direction, and the vet trim at orthoTol=1e-3 cures it.**  The −134.27 "dive" console showed an OCCUPIED level at **−36.55 Ha at ONE k, (0,½,½)** (EenNL/Eloc blown), NOT a subset-invariance failure: the trimmed basis at 1e-4 still had min eig S = 3.2e-4 at the same zone-boundary k-family (the worst k is the ZONE BOUNDARY, (½,½,0): 9.8e-7 before any trim — not Γ).  **`NIO_VET=1 NIO_ORTHO_TOL=1e-3` trims RAW SHELLS Ni s {0.06} then Ni d {0.18}** (the Mn d 0.18 of MnO's `va`), min eig S 9.8e-7 → **4.7e-3**, ortho 116/116 in EVERY block: E = **−106.2021** (Ritz-consistent: above the full basis), Eloc/EenNL −85.14/−75.25 (full VA −85.16/−74.49), lowest level −0.42 (the full basis's lone −1.29 Γ level was the same artefact), **INSULATOR 1.30 eV** (QE 2.86), CBM at Γ as in QE, 15+6 iterations.  MnO's history, for the record (the .bsd spans): its trims were O p 0.18 + O s 0.15 (+ Mn d 0.18 in `va`); **NiO's Ni block was NEVER vetted** (`va` Ni = `sph` Ni).  Remaining: the 1.30 vs 2.86 eV gap is now a basis/physics comparison, not a pathology | (0) ~~a SUBSET-INVARIANCE unit gate~~ (superseded: the console named a ghost, not a subset defect); OPEN: why the near-null direction hosts a −36 Ha KB ghost at all — a trimmed basis should be merely worse, not attractive (a unit gate: the KB nonlocal matrix's lowest generalized eigenvalue vs λ_min(S) on the 1e-4-trimmed NiO) — per term (S, T, local PP, KB, Hartree/XC at a FIXED density), the shared-function block of full-basis vs subset matrices must be IDENTICAL; names the guilty term with no SCF, and is the permanent precondition for the vet trim being safe (it is committed but must not be used on NiO VA until this is fixed); (1) DONE: 1e-4 with `GPW_SCREEN_EPS=GPW_DENSITY_EPS=1e-14` (was 1e-10) — if the Γ level rises and E climbs toward −106.37, precision × conditioning is confirmed and the cure is pin 22's vet-stage trim of the VA Ni s, NOT a looser orthoTol; if nothing moves, audit the KB nonlocal PP matrix elements on the diffuse s; (2) name the Γ level's character (s-weight on the α = 0.06 functions); (2) is the 0.36 Ha REAL — re-run the 1e-4 state at a finer density grid (`NIO_ECUT` up) and under `CP2K_COMPAT`; a collocation artefact moves, physics does not; (3) a CP2K single point with the same basis if (2) is ambiguous; (4) if it is the near-dependence dive, the cure is pin 22's vet-stage trim of the VA Ni s, and the Ni block's valgen record gets the note · `doc/LinearResponsePlan.md` §5b, logs `~/Code/qchem6-runs/a7_r0_nio/` |
| ~~**Linear response on an IMPOSED run symmetrizes δρ**~~ ✅ **CLOSED 2026-09-29 by A7 R3 step 3** | the R2 composite route it describes is retired; the pair route has no fold; imposed Γ raster χ == free χ | → `doc/Records/OpenWork_History4.md` §"Linear response on an IMPOSED run" |
| **GDM declines every UNPOLARIZED (folded-doublet) run** (found 2026-09-29; user: *"there must be a way to just make it work for unpol systems"*) | Both engagement checks in `SCFAcceleratorGDM.C` (`UseFD`) assume occupations 0/1: idempotency tests Tr D′ = Tr D′² and block occupancy tests Tr(D′P) = N_occ, but a folded doublet has D′ = 2P (log: `Tr(D')=8 vs Tr(D'^2)=16`).  So GDM, and a `Ladder`'s GDM rung, silently fall back to diagonalising steps on every unpolarized run -- a restart rule "use GDM or DIIS->GDM" would read as satisfied while it is not. | test D′/g (g = the level capacity: 2 folded, 1 per channel -- the Reference's own `g`); then CHECK whether the step itself (gradient ∝ g[F′,P], trust, energy model) needs g too. Gate: a closed-shell unpolarized run converged by GDM == its polarized singlet twin (the Pol == UnPol shape); include a molecular closed shell · `SCFAcceleratorGDM.C` |
| **Print S(k) conditioning on EVERY run** (logged 2026-09-29; user rule proposal: "always check the [basis trim] output for conditioning problems") | `[basis trim]` is printed only by the vet stage (`gpwprobe <P>_VET=1`), so unit tests, the gtest harness and most facade runs never show S(k) -- the Si response test (min eig 0.027, cond 98) had to be measured by hand. | the facade prints one line per k-block at setup: min eig S(k), max, condition number (one eigen-decomposition per block), beside the `[ortho]` pivot line; then the CLAUDE.md rule is checkable on every run · `SolidCalculation` setup |
| **MnO accuracy — name the operator** (was Step 5 / item 4) | the VA (N=118) exact-span table, both codes at full rank, zero span/symmetry/ensemble excuses: qchem AFM −61.40298 / FM −61.44158, CP2K −61.30333 / −61.30478 ⇒ a **−99.7 mHa configuration-BLIND offset** (below a variational reference on an identical span ⇒ an operator or convention, not a basis; suspects: G=0 / alignment conventions, XC quadrature, V_loc bookkeeping) and a **−37 mHa configuration-SELECTIVE, span-independent FM-favouring bias** | ⚠ first PIN the XC ρ source (`GPW_XC_DM_SOURCE`) — individual terms move ~100 mHa with it while the total moves 8 μHa.  Then the CHEAP move: term-by-term against CP2K's energy blocks (Ekin/Eee/Exc/E_loc/E_NL, `Een` split V_loc/V_nl) on the **Mn ATOM** first (seconds; oracle banked at −14.2440 restricted / −14.658 polarized), then the crystal; a configuration-blind offset should show on one atom.  Then `MNO_KMESH=2` (k-convergence moves the ordering more than the physical 6J₁+12J₂ ≈ 4 mHa).  One control: the AFM and FM arms may not be converged under equally safe conditions if Kerker's charge damping is load-bearing (pin 18).  ⚠ re-read every "weak-moment basin" conclusion against the INTEGRATED moment (pin 4) · `doc/Records/SphericalLatticePlan.md`, History4 "Step 5" |
| **N4 — the cusp-deficit XC feed** (pin 18's open half) | \f$\rho_{XC}=\rho_{mix}+(\rho[D]_{exact}-\rho[D]_{BL})\f$ is a DESIGN ARGUMENT, not a result; `SCFParams::XCCuspDeficit` exists, OFF (sprint item A6).  It also carries a bin-1 prize: lever B (one gather per spin) is blocked ONLY by XC needing the raw ρ≥0 feed — routing \f$V_H\f$ through the raw adjoint moves the Hartree block 6e-5 relative (ball vs raw truncate differently), so B is refuted UNTIL N4 lands | two measurements before it is believed: (a) is \f$\rho_{mix}+\Delta_{cusp}\f$ pointwise non-negative (`GPW_RHO_NEGATIVE` census answers it); (b) is \f$\Delta_{cusp}\f$ as iteration-static as the core-electron argument claims.  Gating instrument: the radial spectrum of \f$(\alpha f-1)\tilde\delta\f$ vs |G| per iteration — computable entirely inside the mixer.  Anchor-moving ⇒ sprint S · History4 "N4" |
| **N3 — charge and spin mix in different channels** ✅ **PROMOTED 2026-09-20** | Kerker per spin channel damps the spin channel too, and the spin channel has NO 4π/G² to justify it (cf. VASP `AMIX_MAG`); `QCHEM_MIX_RHO_M=1` selects the (ρ,m) basis with Kerker on ρ and plain linear on m | MEASURED on MnO AFM-II with the deck's loop shape (`gpwprobe mno`, Null accelerator, no MOM, Pulay 8, max\|ΔD\|<1e-6): **(ρ,m) 18 / 21 iterations vs (up,dn) 22 / 24** (U=0 / U=4 eV), energies identical to 1e-10 Ha, m̃(q) 3.13/3.16 e.  Pin 18's "will LOOK like a regression" did not materialise — that warning was written against the two-history recipe.  ⇒ `QCHEM_MIX_RHO_M` qchem default flipped to ON (still a declared deviation, off under `CP2K_COMPAT`).  The G=0 carve-out that keeps the TOTAL moment mixable stays (`FourierMixCD.C:36`) · History4 "N3" |
| **Sprint S — the anchor-moving batch** | A1/A5/A7 landed (A5 moved nothing: a converged run lands on the same number from either seed).  Left: **A2** V1.22 (Becke partition once per orbit representative — also up to ~23× on the largest CPU bucket: 98816 points, 4290 orbits; imposed runs only), **A3** §K (fit-{G} densification, deferred by ruling), **A4** the Δρ/N gate (§3), **A6** `XCCuspDeficit` (N4) | do them in ONE re-bank window so each delta is attributable; V1.22 and §K are `CleanupCandidates.md` rows · History4 "THE ANCHOR-MOVING SPRINT" |
| **The 136-function span** (was Step 6; time-boxed) | why CP2K holds the full diffuse span and we must strip it.  ⛔ the screen-discipline hypothesis is REFUTED (run 64: 132-of-136 at eps 1e-12 still dove to −82.19, 20.7 Ha below CP2K on a SUBSET of its span) | surviving candidates: (1) SVD/eigen-consistent F/S filtering; (2) the symmetry-INEQUIVARIANT AO drop — the vet-stage trim (§2) is the near-prerequisite; (3) project the near-null directions out of F as well as S.  Time-boxed research; do not let it grow into a track.  Re-run with `GPW_MNO_VERBOSE=1` · History4 "Step 6" |
| **Na₂'s polarized singlet will not converge from an AFM seed at α=0.3** | Δρ parks at ~1e-2 and oscillates while E is flat to 1e-9, on DIIS/GDM/Kerker/Pulay/smearing alike; α=0.5 converges in 66; UNPOLARIZED converges in 30 at α=0.3 | "the two-channel run of a ζ=0 system is much harder to converge than its unpolarized twin" is worth explaining or fixing before a magnetic campaign pays for it · History4 "TWO SMALLER LOOSE ENDS" |
| **The ‖V_xc − V_xc_fit‖ fit-quality study** | every Becke-vs-uniform cost number is taken at unknown-equal accuracy, so "Becke is a negative acceleration" is a COST statement, not a verdict | ⏸ parked (user: *"defocusing"*); it collides with the Becke grid-size item below, so whoever does that will be standing next to it |

### 4b. Performance — the standing measurements

The head-to-head instrument is `doc/Benchmark.md` (COPY the run command from §5a).  Where it stands: **per SCF
iteration ahead of CP2K on seven of nine rows**; the like-for-like parity row is **1.13× on the comparable
fixed-point stage, 1.72× for the two-stage probe**, and its whole residual is ONE gather (lever B, behind N4);
lever C (GDM's trial densities) is unjudgeable until OT exists; **peak RAM: solved, we win** (113–132 MB on the
parity routes vs 217); **iteration counts: RE-JUDGED 2026-09-20 under Benchmark rule 3f — on the same measure, threshold and loop shape we take 22 / 24 (imposed) and 33 / 37 (free, parity) against CP2K's 44 / 104**; the old "DOCUMENT, do not chase" verdict compared different convergence measures (History4 "BIN 4").  Threaded (12 cores) we beat CP2K on this class of system
(4.14 s/step vs 5.90; they are 0.82–1.09× their own serial) — no parallel opportunity CP2K exploits is missing
on 4-atom cells; a 100-water box would invert it.

| row | what is open | next concrete action · record |
|---|---|---|
| ✅ **ctest ran NO Γ-named SCF test from 2026-09-15 to 2026-09-20** (found 2026-09-20 when a gate that failed by hand read "Passed 0.02 s" in ctest) | CMake 4.2 discovers through `--gtest_output=json`; googletest escapes non-ASCII BYTES as `\u00XX`; `Γ` (CE 93) came back as `Î` + U+0093 and the filter matched nothing — gtest exit 0, ctest "Passed".  48 tests, five days of green sweeps that never ran them — including the N3-promotion sweep, which is how the (ρ,m) singlet NaN (next row) got through | FIXED the same day: `DISCOVERY_EXTRA_ARGS --gtest_output=` (text-listing discovery; CLAUDE.md Tests).  The Γ spelling STAYS (user ruling 2026-09-15) — the tooling was wrong, not the name.  Habit: an SCF test cannot pass in 0.0x s · CLAUDE.md |
| ✅ **(ρ,m) Kerker on an exact SINGLET produced a NaN Fock matrix** (found 2026-09-20 by the +U polarized Kerker gate — the first Kerker singlet the promoted default met) | `RasterKerker`'s filter `g²/(g²+G0²)` with the m leaf's `G0=0` (linear, undamped) is 0/0 at G=0; the NaN rode the raw-raster shadow into the rebuilt channels and v_xc.  `KerkerStep` (G-space) had the guard; its raster twin did not | FIXED: the same `g2>0 ? … : 1.0` guard; gate `GPW_Si.Γ_Imp_Pol_Kerker_eqUnpol` (a no-U polarized Kerker singlet == the unpolarized run to 1e-6 under the default basis) · `FieldMixer.C` |
| **Linear D-mixing DIVERGES on free Si with no Fock accelerator** (found 2026-09-20 by `scripts/retake5a`) | `GPW_Si.Γ_CP2K` under `CP2K_COMPAT=1 GPW_ACC=null` (plain linear D-mixing, `ProductionGates` α=0.30): descends to −7.11505 by iteration 19, then diverges (E −7.0886 at 60, [F,D] 2e-3 → 0.2).  The adaptive relax raised α 0.30 → 0.45 at iteration 2 and never re-damped.  CP2K's `DIRECT_P_MIXING` at α=0.4 converges the same cell to 1e-7 in 12 steps; our Kerker G0=1 alone takes 54, Kerker + Pulay(8) 13 (E −7.115067447, the anchor).  DIIS on the Fock side had been masking it | two questions: (a) why does the adaptive controller (V1.18) not re-damp on a rising energy — a rising-E, rising-[F,D] trajectory is exactly its trigger; (b) is direct P mixing at fixed α=0.4 stable on our loop (a `GPW_ALPHA` knob + adaptive off)?  Cheap: seconds per run.  Not a physics question; until answered the no-Fock-side route on our side is Kerker + Pulay · `doc/Benchmark.md` rule 3f, `scripts/retake5a` |
| **Re-take Benchmark §5a on CP2K's convergence measure** (rule 3f, 2026-09-20) | every `q iters` / `c steps` / `total ×` cell in §5a compares a 1e-3–1e-5 mixer residual with CP2K's `EPS_SCF` on max\|ΔP\| — two different questions; the s/it columns survive, the counts and totals do not | re-run each §5a row with `Δρmeasure=MaxΔD`, `MinΔρ=EPS_SCF`, `NMaxIter=MAX_SCF` off its deck, the deck-shaped loop (Null accelerator, Pulay 8, no MOM) where the deck mixes Broyden/Pulay, and `CP2K_COMPAT=1`; one sitting, ~1 h serial (Si rows seconds, NaF minutes, MnO ×2 the bulk).  The two MnO rows are DONE (§5 ⁸); the Si Γ example is in rule 3f · `doc/Benchmark.md` rule 3f |
| **Size the Becke grid** (was item 1 / bin 2) | MnO's setup is 184 s = 47% of the default run (CP2K 8.1 s), 136.6 s of it TWO Becke mesh builds — but the RECIPE (nR=40, degree 29) is **over-generous on every system**: 3.5× on Si/Al, ~25× on NaF/Mn (`BeckeLadder`, scored by \f$\max|\Delta V_{xc}(i,j)|\f$ — score the MATRIX, the energy cancels error the operator does not) | ▶ **a POLICY CALL for the user**: at an absolute \f$\max|\Delta V_{xc}|\le\f$ 1e-4 the answer is nR=40, GL-17…21 (2–3× cheaper than production).  ⚠ no default flips on ladder evidence alone — Al is non-monotonic and a frozen ladder understates the self-consistent shift on a metal ⇒ a converged A/B on Al first.  Two items survive whatever the calibration says: (a) why TWO builds for one cell (each anneal stage builds one); (b) the build threads at 8.2× on MnO — NaF's serial fraction is still its setup (likeliest SIZE).  Then the per-element radial scaling, the coarse-end routing calibration, Becke+IBZ (the real-space star-average is untested on this route) · History4 "1. BIN 2" |
| **BM(3) — the stock Lebedev rule is already site-invariant** | Lebedev-29 (302 dirs) is EXACTLY invariant under Si's \f$T_d\f$ site group (0 unmatched of 7248) because Lebedev rules are octahedral orbits; W2b nonetheless builds a site-adapted rule at 886 dirs/atom — a **2.9× sitting unclaimed** | test the STOCK rule for site invariance first and reuse it when it passes (the test must stay EXACT); keep W2b as the fallback; measure on MnO before spending anything — it vanishes as site symmetry drops · History4 row BM |
| **The ρ̃-mixed sampling bucket** (the actual per-iteration XC lever) | `FourierMixCD.C:65` samples \f$\rho(r)=\sum_G\tilde\rho(G)e^{iGr}\f$ by DIRECT SUMMATION at every mesh point, every Kerker/Pulay iteration: 35.0 s / 6 iterations serial against the DM GEMM's 1.70 s.  ⚠ It is NOT the low-rank D bucket (that GEMM is nearly bypassed on ρ̃-mixed recipes — the 7–8× rank win is real but bites only on DM-backed routes) and NOT Φ-sparsity (Φ is 48% dense on MnO; per-atom batching = 1.05×) | attribute the cost INSIDE that bucket before optimising: an FFT to a coarse uniform grid + interpolation to the mesh (O(N log N + npts)) is legitimate only for the cusp-free CORRECTION, not the full ρ; an adaptive G-ball keyed to \f$|\tilde\delta|\f$ is cheap late and exact at convergence.  N4 decides what is sampled · History4 "Vxc MUST BE FED THE DM ρ(r)" |
| **The k-scaling gap** (cross-k gather memo) | Si per-iteration cost rises 6.9× from Γ to 8 k-points; CP2K's rises 1.03× — we start 6.7× ahead and spend it on k.  Cause: the per-offset reductions \f$B_{ij}(n)\f$ are k-INDEPENDENT but `IntegrateMemo` is bypassed whenever a density screen is passed (32 of 51 gathers on Si 2×2×2 are the SAME FIELD).  ⛔ two attempts refuted (History4): withholding the screen perturbs the SEED trajectory; flooring vanishing weights breaks the fold's orbit invariance | the trajectory-exact route: memoize \f$B\f$ over the UNION of active sets and let each block contract only its own; raise `kMaxIntegrateMemos` (4) with it.  Pin 19 already removed the gather's D-screen, which is the other half.  CP2K also folds 8 → 4 by TIME REVERSAL on the shifted mesh — a separate 2× · History4 "THE k-SCALING GAP" |
| **Step 2's remainder — the per-iteration G-space folds** | the {G}-star fold is wired at two STATIC sites; the per-iteration consumers (ρ̃, the Poisson multiply, the V_xc gathers, G_ERI3 columns, seed structure factors) are UNFOLDED: 12–24× on MnO's magnetic group, 48× cubic, unclaimed; **T3.4b** multi-k per-block arming of the pair-stream fold (Γ-only is armed by default) | extend the ball fold to the per-iteration sites (the FFT itself does not fold trivially); T3.4b = union-of-reps stream caches or the star-summed joint scatter.  Space-group collocation reduction route (b) IMPOSES the symmetry — say so · History4 "Step 2", `doc/Records/SymmetryUpgradePlan.md` |
| **\f$B_{ij}(R)\f$ k-independent 1E memo** | "keep k out of the key"; payoff only on multi-k | time with row KP (§2) · `GPWPlan1.md` item 5 |
| **Becke partition, the loop itself** | `-march=native` alone measured 1.13× with the loop still SCALAR; `BeckeImage` is array-of-structs with a data-dependent `P>0` exit that saves only 2.3% of work | vectorise first (chunk the exit, SoA); the `norm()` table (~2 MB gather vs a 15-cycle hardware sqrt) is DOUBTFUL and points the opposite way — re-measure after vectorising, do not assume.  Both are small beside V1.22 · History4 "Becke partition, what is LEFT" |
| **`Eval`/`EvalGradient` still run their own image loop** | the per-point callers (KB quadrature) were not migrated to the `LatticeSum1E` point-set seam because the seam re-derives its offset list per call; so the code's *"ONE remaining explicit image list"* is narrowed, not retired | cache the offsets on the seam side, then migrate; it retires the last place GPW enumerates images itself · History4 "THE Φ BLOCH POINT-SUM SEAM" |
| **Φ-sparsity for LARGE cells** | ⛔ refuted on MnO (48% dense) — the item's own caveat "the win grows with cell size" was the whole story | re-measure with `GPW_PHI_SPARSITY=1` on a battery-scale supercell BEFORE building anything |
| **The singles-vs-pairs census** | the factored density turns pairs into singles (8778 → 118 on MnO) but the comparable count is (i,R) singles vs (i,j,R) pairs at the same ε, weighted by box volume — pairs SCREEN far harder (Gaussian product theorem), which is why CP2K collocates pairs | build the singles-side census over the orbital reach before any singles-route work; the crossover is system-dependent and may favour BOTH routes · History4 "THE FACTORED FORM CHANGES THE OBJECT" |
| **Parity deviation #8** | `CP2K_COMPAT=1` is our best KNOWN parity, not proven; the deviation list grew 4 → 7 every time anyone looked | finding the next one is part of any parity claim; the like-for-like row is a `GPW_MNO_NMAX`-capped probe — step one is an uncapped or equal-cap comparison · `doc/Benchmark.md` §2, §5a |
| **Residual 1.33–1.45× CPU inflation at 12 threads** | load imbalance / memory bandwidth; ~4.1 s left in Phase 1, deliberately not taken | revisit on a 2×2×2 LiMn₂O₄ supercell where the buckets reshuffle — optimising the tail of a development cell is fitting to the wrong system |

---

## Parked — real work, deliberately not queued

- **Lever B** (one gather per spin) — behind N4.  **Lever C** (GDM's trial densities) — behind OT.
- **The GPW (orbital family × fit family) pairing is FROZEN in the engine** (`GPW_Evaluator` owns its PW
  density-fit grid; pin 2 says pairings are POLICY at the factory) — becomes a defect the day a second fit
  family wants the same orbital engine.
- **The basis-side nullable vendor** (retire `GetRhoOnGrid`'s empty-vector signalling) — needs a ruling
  (`CleanupCandidates.md` R1.0n/R1.0o).
- **A `MixingPolicy` derived from (ordering, cell, functional)** — "the user says AFM MnO, not `G0=1.0,
  Pulay=0`"; expert overrides stay behind a named policy so a bad combination becomes a deliberate act
  (N1/T4's shape; the detectors T1–T3 that make it safe are built).

## Deferred & descoped — recorded so they are not re-litigated

- Fold `QchemTester` + the pybind bridge onto the facade — test-harness/binding cleanup, not lib surface.
- Container utils to `src/` (`sample_scalar`/`sample_gradient`, `Structure::BoundingBox`) — binding convenience.
- `SCFParams` ASCII rename — DROPPED; solved by C++20 designated initializers (`34ccf302`).
- `MolecularSym_EC` → `FixedIrrepOcc_EC` rename — belongs with the queued symmetry-naming cleanup.
- The geometry hoist of the box walk (§5 of ScreeningPlan) — REFUTED on measurement (13.2% ceiling vs a 14.5%
  price); the exp recurrence — REJECTED (anisotropic, flips a degenerate basin); column-major Φ fill — a
  net loss; chasing CP2K's OMP — settled by `Benchmark.md` §7.  All in History4; do not re-propose.

## ✅ GDM declined every UNPOLARIZED run (closed 2026-10-01)
Cause: `UseFD`'s idempotency test (Tr D′ = Tr D′²) and block-occupancy test (Tr D′P = nocc) assumed g=1, and `Create`'s `occ` is the reservoir ELECTRON count (`GetN`), used as an orbital count. Fix: g = round(Tr D′²/Tr D′) read off D′ itself (no interface change); idempotent iff g·Tr D′ = Tr D′²; nocc = N/g refreshed each UseFD; block check against g·nocc. The gradient and the diagonal quadratic model both omit the common factor g, so step length is unchanged. Gate: `SCFAcceleratorGDM.AFoldedDoubletEngagesAndStepsLikeItsPolarizedTwin` (orbitals identical to 1e-10) and `M_Calculation.WaterPureGDM` (11 geodesic steps, DIIS anchor). Full ctest 983/983.

## ✅ Shifted-MP fold lowered Si by 1.02 mHa (closed 2026-10-01)
`GPW_Si.k222s_Imp_CP2K`: imposed −7.868473 vs FREE −7.867453. Cause: a shifted MP mesh on fcc is not Oh-invariant; `FoldGrid` skips ops that do not map the mesh onto itself (8 → 2 irreducible via the subgroup), but `DetectPointOps` handed ρ's G-space/raster star-average all 48 ops, so ρ was symmetrized over an Oh-orbit k-set bigger than the one the bands were summed over. Fix: filter `recipDensity`/`directDensity` through `Fold::MapsMeshOntoItself` (BasisSet.C). Result −7.867453736 = FREE to µHa; test tolerance tightened 3e-3 → 1e-4. Diagnostic (a)-(c) were not needed. Γ-centred and TRIM meshes keep all 48 ops (full ctest 983/983).

## ✅ valgen could not mint a fully-stripped ion (closed 2026-10-21)
`--electrons 0` was the "unset" sentinel (`r.electrons > 0 ? r.electrons : Zion`), so Sr²⁺ at q2 silently came back
NEUTRAL (charge 2.0003, found 2026-10-05 minting SrVO₃'s seeds).  Fix: `ValenceBasisRecipe::electrons` defaults to
−1 (= neutral, Zion); 0 is a fully-stripped ion and is REFUSED (`std::invalid_argument` from Generate{ValenceBasis,
SeedDensity,FloorEnergy}; valgen exits 1 with the reason).  Decision on "what is an empty-valence seed entry":
NONE is needed -- `SeedCD`'s species rule seeds `target<=0` as nothing (scale 0) without consulting the library, and
`MagneticDecoration` calls it non-magnetic; there is nothing to validate a basis in either (validate on the
neutral).  The library's Sr entry (Nelec 2, q 2) is the genuine neutral, untouched.  Gate:
`UTCalculation ValenceBasisGen.ElectronsUnsetIsNeutralAndZeroIsRefused`.

## ✅ l=4 (g) shells in a lattice basis (closed 2026-10-21)
TiO₂ + Ti g 1.2 failed three ways (vet "drops that map to no nameable shell"; CholeskyPivoted dropping ALL 18 Ti g;
`Hubbard_U: shells of one l with different component counts`).  ONE cause: `Math::SphericalShell(l)` tabulated
l=0..3 and `assert`ed above -- compiled out in Release, so l=4 returned `{}`.  `BuildCartToSphere` still counted
2l+1 = 9 columns per g shell but filled none (9 all-zero view functions per shell → the Cholesky drops), and the
view's `GetAoShells` built a 0-component `SphericalShellRep` (shifted offsets → unnameable drops, mismatched
counts).  Fix: `Math::GenerateSolidHarmonics(l)` (Rodrigues/Legendre expansion, any l, m=−l..l sin/cos) as the
`default:` of `SphericalShell`; the l≤3 tables are kept byte-identical and the generator reproduces them up to a
positive scale per m.  Gates (UTGaussian_BS): `M_Spherical.{g,h}_orthogonal`,
`generated_harmonics_match_tables_and_are_harmonic` (l≤6), `M_SphericalView.g_matches_native_family` (view ≡ native
spherical family, eigen/pencil/span-projector probes), `g_shell_keeps_nine_unit_components`, and the user's
"first check MnD vs libcint for Cartesian g": `M_LibCint.matrix_1E_matches_scalar_g` (S/T/V, LMax=4) PASSES -- the
MnD g integrals were never the problem.  End-to-end: the CP2K/QE-gated TiO₂ Γ ortho-atomic deck on
`valence_lowq_tm.bsd` + Ti g 1.2 (scratch) now vets clean (min eig S 8.3e-4, nothing trimmed), builds all twelve
+U manifolds, and converges in 35 iterations to −71.135687 Ha (−0.63 mHa vs no g).  The χ₀/U effect of g on b6 is a
REMAINDER, kept on the OpenWork row.

## ✅ LibXC-polarized (closed 2026-10-21)
`Libxc_LDA` was scalar-only and `Factory(XCFunctional)` threw for Polarized + LibXC.  Now the wrapper inits each id
twice (XC_UNPOLARIZED for the scalar face and exact ζ=0 -- byte-identical for every unpolarized run -- and
XC_POLARIZED for the two-channel face); a negative channel is clamped to 0 on its own (libxc's rule).  ⚠ The
per-channel SPLIT of ε matters, not just Σρ_σε^σ: the energy is Σ_σ Tr(D_σ ε^σ_fit), so with libxc's one-ε split for
Dirac exchange polarized N came out 0.146 mHa off the in-house DiracVWN although every pointwise value matched to
1e-9.  An exchange id (`info->kind==XC_EXCHANGE`) therefore uses the exact spin-scaling relation (the base class's
channel-separable face, SlaterExchange's split); correlation ids use libxc's ε for both channels (VWN5's split).
Result: polarized N LibXC SVWN5 vs DiracVWN 4.23 µHa, smaller than the same pair UNPOLARIZED (7.47 µHa, the
implementation floor) and unchanged under a 1000× tighter SCF gate.  Gates: `UTHamiltonian
LDA_XC.LibxcWrapperPolarizedFace` (raw libxc, VWN5 and Slater faces incl. ρ 1e-8 and ζ→1; the only disagreement is
v↓ at EXACTLY ζ=1, ~1e-5, zero-weight), `ITMain A_DFT_U_Consistency.PolarizedLibxcSVWN5MatchesInHouseDiracVWN`.

## ✅ Ladder restart starts on the DIIS+Kerker rung (closed 2026-10-21)
USER DECIDED (2026-10-21): `SolidCalculation::Restart` enters the Ladder at its GDM rung.  Mechanism:
`SolidAcceleratorOptions::ladderStartOnGDM` → `SCFAcceleratorLadder(..., start)` (announced on the console);
`Restart` sets it for ITS stage only and restores the caller's value afterwards, so later stages on the same
calculation start as asked.  A smeared restart cannot engage GDM (D′ not idempotent): the Ladder's existing RETREAT
rule drops to DIIS at the first projection step, loudly.  Gates: `GPW_NaF.Γ_Imp_eqExactResume` and
`Γ_Imp_eqColdStart` now run the PRODUCTION Ladder (their GDM override removed): 2 iterations each (were 9 and 12 on
the DIIS-first Ladder), exact resume dE −4e-10 Ha, first iterates within the 1e-7 / 1e-6 pins;
`UTCalculation SolidState.LadderRestart_Smeared_RetreatsToDIIS` (Si k222, kT 0.02: enters GDM, retreats, lands on
the cold smeared Ladder energy to 1e-6).  `rundeck`'s restart path goes through the same `Restart`.

## ✅ Response: REPORT orbital-resolved channels + inter-site V_IJ (closed 2026-10-21)
V_IJ had already landed (`a18ef3dd`: `QMeshResponse::Interaction`, `SolidCalculation::InterSiteHubbardV`, the `[V]` lines); the
row was stale on that half.  The resolved channels: the response channels can now be the +U term's own U SLOTS (site irrep x
grey parent, `HubbardChannels::SlotProjectors` -- so a resolved U names a slot `Uirrep` can carry) or the occupation
EIGEN-ORBITALS inside each slot (spin- and k-summed n, a multi-dimensional irrep's partners grouped: QE orbital_resolved /
Macke JCTC 20, 4824 (2024)).  A channel is amplitudes Xᵀℓ on an orthonormal basis X of its subspace, so nothing below the
probe changed.  Deck: `hubbardLinearResponse` `"resolve": "manifold"|"slot"|"eigen"`; `perturb` still names manifolds (all
their channels perturbed).  Printed: a `[response] channel` table (label, n, composition on the named projector functions);
U full (hp.x) / 1×1 (1/χ₀_cc − 1/χ_cc: one orbital alone in the q-mesh supercell, what a ±α FD on one orbital measures) /
orbital-diagonal (χ₀, χ off-diagonals between one manifold's channels zeroed, inter-site kept -- Macke's pointwise
inversion); the record carries `U1x1_eV`, `UorbitalDiagonal_eV`, `manifold`, V with labels.  Gate (UTResponse
`ResponsePolarizability.GPW_Si_dManifold_SlotChannelsSpanTheManifold`, Si k211 + one d shell): Td d = E {z2, x2-y2} + T2
{xy, yz, xz}; Σ_cc' χ_cc' over the slots = the manifold's χ (χ₀ and χ); eigen = slot when each irrep occurs once; 1×1 =
orbital-diagonal for one site.  Measured there: U(E) 61 eV at n = 0.003 vs U(T2) 7.4 and the shell-averaged 7.1 eV -- a
near-empty channel's resolved U is not a physical number.  TiO₂ Γ ortho-atomic smoke (scratch, `resolve: eigen`, Ti0 3d):
D₂h d = 2A_g + B1g + B2g + B3g resolves into 5 channels (the two A_g mix xy/z² on the global axes; n 0.25 / 0.63), O p into
z vs (x,y); full U 3.0–7.0 eV, 1×1 −0.6–2.2 eV (a 6-atom Γ cell: no isolation; the oracle needs a supercell/q-mesh).

## ✅ A carried density is re-filled at kT = 0 (closed 2026-10-21, anchor-moving batch item 1)
Cause (`SCFIterator::Initialize`): every seed's iteration-0 Fock-diagonalize-and-fill ran on the occupation policy's DEFAULT
(integer aufbau, kT = 0, no MOM) because the run's own policy is only assembled in `Iterate`; for a CARRIED converged density
(a restart, an anneal / ±α / U-loop stage) iteration 1 started from that kT = 0 re-fill.  Fix: the caller says what a seed IS
(`SCFIterator::SeedRole`, explicit-seed ctor): `Guess` (every strategy seed; unchanged) or `WorkingDensity` (set only by
`SolidCalculation::BuildStage` and `Restart`).  A carried seed is held to the first `Iterate`, and when the run's policy is
not the default (kT > 0 or MOM) its iteration-0 fill is REDONE under that policy -- a restored fixed point refills to itself.
At kT = 0 without MOM the path is bit-identical.  Two dead ends, recorded so they are not retried: (1) "a matrix-backed seed
is a carried one" is FALSE (the Uniform and plane-wave strategy seeds are matrix-backed, in other block layouts -- 11 tests
threw on mismatched composites); (2) making the carried density the working density OUTRIGHT loses a perturbed stage's full
first step: the ±α SCFs limit-cycled once the linear mixer grew relax 0.2 → 1.0.  Also: the ±α / restore stages of
`HubbardFiniteDifferenceChi` take a restart recipe (LINEAR mixing's relax capped at 0.3 -- a Kerker/Pulay α is left alone: the
k211 FD gate's ±α runs converge at 0.45 and not at 0.3; at kT = 0 a Ladder enters at its GDM rung), and
`Restart` enters the GDM rung at kT = 0 ONLY -- a smeared stage restored from an integer state hands GDM an idempotent D′,
which engages and never applies the smearing (Si k222 kT 0.02: 6 mHa off; gate `SolidState.LadderRestart_Smeared_StartsOnDIIS`).
Gate: `SolidState.SmearedExactResume_StartsAtTheSavedState` (Si k222, kT 0.02): without the fix the first iterate is 5e-6 Ha
off the saved state and the run needs > 3 iterations; with it, it starts on the state.  Sweep vs the batch baseline (HEAD
`69a58211`): 1051/1051, ONE test moved -- `GPW_Al.Γ_Imp_Anneal_Anchor` 48 → 28 iterations, energy unchanged to 1e-9; the FD
gate's χ is bit-identical (−14.41588683).
**CORRECTION 2026-10-22 -- the "orbital-diagonal" U is REMOVED** (bug report from the β-MnO₂ oracle session: TiO₂ Γ, b6 basis,
`resolve: eigen`, 22 channels -- every orbital-diagonal U −22 to −846 eV, while 1×1 sat at 1.3–4.3 eV).  Not mis-assembly: numpy on
the logged χ₀/χ reproduces every printed number.  The CONSTRUCTION was ill-posed (it was my reading of Macke's "pointwise", which
zeroes ALL off-diagonals = our 1×1): zeroing a site's inter-orbital off-diagonals while keeping the inter-site ones does not keep a
negative-definite response definite -- the screened χ's same-site off-diagonals are large, and the modified χ had eigenvalues +0.44,
+0.55, so its inverse's diagonal went large and wrong-signed, worst on χ's near-null channels (exactly where the full inversion is
largest).  Output, record field `UorbitalDiagonal_eV` and `QMeshResponse::Interaction/U(group)` are gone; full and 1×1 stay (1×1 on
a q-mesh supercell is the isolated single-orbital number QE's orbital-resolved ±α FD measures).  The Si d gate now asserts the
resolved χ₀ and χ are negative definite.  If inter-site screening in a resolved U is wanted: a PRINCIPAL submatrix (one orbital
type on every site), which keeps definiteness.

## ✅ N4 — the cusp-deficit XC feed, made the DEFAULT (closed 2026-10-22; pin 28)

The row as it stood before closing:

| **N4 — cusp-deficit XC feed** (pin 18; REQUIRED by pin 28, user 2026-10-22) | ρ_XC = ρ̃_mix + (ρ[D] − ρ̃_fit) (ρ̃_fit = the fit's representation of ρ[D], any fit basis) is how a field mixer meets pin 28.  WIRED 2026-10-22 on Kerker AND Pulay, (ρ↑,ρ↓) and (ρ,m) (`PulayMixer`: correction against the LATEST out, not the extrapolated one; (ρ,m): per spin, formed by `PolarizedDensityMixer`; UT `KerkerMix.CuspDeficitIsPerSpinOnThePulayArmInEitherChannelBasis`); the PAIR XC sampler still refuses it.  `SCFParams::XCCuspDeficit` stays OFF.  MEASURED (Pulay + Null): O₂ box −30.70246 → **−30.71018173** (= ρ[D]; 24 → 25 it, both channel bases); Si k222 unchanged (12 it, 10 digits); free MnO AFM-II (`decks/MnO_AFM2_free.json`) 29 → 28 it, −61.41608505 → −61.41613923, order SURVIVED (4.455 → 4.453).  (a) ρ_XC ≥ 0? NOT mid-iteration (O₂ ≤ 13.5 % of points, min −4.5e-4; MnO ≤ 25 %, min −0.038) but → 0 at convergence (MnO 0 points, O₂ 1e-7 e), against the fitted ρ̃'s 20 % / −4.6 e (O₂) and 8.6 % at MnO's convergence.  (b) iteration-static: not measured | NEXT: make `XCCuspDeficit` the DEFAULT (pin 28) -- anchor-moving: sweep, re-judge every moved Kerker/Pulay anchor against its oracle (pin 10; the `_CP2K` Kerker cells compare to CP2K's grid-collocated ρ, so read them first), then the campaign decks.  Then lever B (needs this) · H4 "N4" |

**Closed 2026-10-22 (user: "make XCCuspDeficit the default (pin 28)").**  `SCFParams::XCCuspDeficit` defaults to TRUE; false is the
pre-pin-28 control (`GPW_Si.Γ_Becke_Imp_Kerker_FitXC_CP2K`, the former plain cell; the former `..._CuspDeficit_CP2K` is now the
default-named `Γ_Becke_Imp_Kerker_CP2K` -- grammar token `CuspDeficit` retired, `FitXC` added).  The pair (raster) XC route
needed no correction map: a Kerker/Pulay-mixed density answers RAW with its raster SHADOW -- ρ[D] collocated pointwise and mixed
on the raster -- which is ρ[D] at every quadrature point at the fixed point; that route now accepts the flag and refuses it only on
the BALL (fitted-ρ) fallback.  Hence the sweep moved only singles-route (Becke) Kerker runs.

Sweep vs the 2026-10-22 baseline (`ctest -j4` + `-L long`, `scripts/anchordiff --tol 1e-10`): 1061/1061 + 4/4 pass; 7 movers,
every one re-judged against its oracle, no verdict changed:

| test | before → after (Ha) | oracle | gap to oracle |
|---|---|---|---|
| GPW_Si.Γ_Becke_Imp_Kerker_CP2K | −7.1149381244 → −7.1149381646 | CP2K −7.11505788 | +0.12 mHa (unchanged) |
| GPW_NaF.Γ_Becke_Imp_eqUni | −24.4312534648 → −24.4312534677 | CP2K SR2 −24.4312134 | −0.04 mHa |
| GPW_NaF.Γ_Imp_eqColdStart / Γ_Imp_Anchor | ≤ 1.8e-9 | same | +0.81 mHa |
| GPW_NaF.Γ_Imp_eqExactResume | 0 (39 → 36 it) | — | — |
| GPW_MnO.Γ_Shub_Pol_Smear_Anchor_Long | −61.4145468 → −61.4145709 | CP2K AFM-II −61.470570 | 56.02 → 56.00 mHa; moment 4.4506 → 4.4490 |
| GPW_MnO.Γ_U_Shub_Pol_Smear_CP2K_Long | dE 0.6001933 → 0.6001958; E_U 0.5873195 → 0.5869510 | CP2K dE 0.6173543, E_U 0.6095092 | dE −17.16 mHa (unchanged); E_U 22.19 → 22.56 mHa (gate 0.05) |

The renamed Kerker pair reproduces the old cells to all digits.  Measured before the flip (Pulay + Null): O₂ box −30.70246 →
−30.71018173 (= ρ[D]); free MnO AFM-II −61.41608505 → −61.41613923, order SURVIVED; ρ_XC not pointwise ≥ 0 mid-iteration but → 0
at convergence.

## ✅ MnO accuracy — name the operator (closed 2026-10-23)

The row as it stood when closed (the full hunt, rung by rung):

| **MnO accuracy — name the operator** | VA exact-span: −99.7 mHa configuration-BLIND offset + −37 mHa FM-favouring selective bias vs CP2K.  **RE-MEASURED 2026-10-23 under pin 28** (decks + logs `~/Code/qchem6-runs/MnO/va_pin28_*`, VA spherical, the +U test's CP2K-shaped loop): (1) the Mn ATOM in a 16-bohr box (VA, periodic, `IntegrationTests/CP2K/mn_box16_gpw_va.inp`) agrees with CP2K GPW to **−0.71 mHa** (E_xc +0.10 mHa) -- the blind offset is NOT a one-Mn property; (2) the two codes' MnO arms were NOT the same STATES: with the moment free (common μ) our FM settles at moment 8.24 (CP2K 9.998) and our AFM carries −TS −15.4 mHa (CP2K −1.0) -- the old "selective" number compares different states; (3) FM with the moment FIXED at 10 (multiplicity 11, no shared μ) matches CP2K's state (moment 10.0008, −TS −7.66 vs −7.06 mHa) and E_xc to +14.2 mHa, and the offset stays **−143.9 mHa** (A −61.44864 vs −61.30478) -- so ~−158 mHa sits in kinetic + PP + Hartree; (4) Becke vs uniform XC agree to 0.9 mHa on FM (the Becke tail drop is not it); our moment-8.24 FM is 13.4 mHa BELOW the high-spin one in our code, a state CP2K never reached.  Also seen: Kerker/Pulay + Null did NOT converge the AFM arm on the UNIFORM XC route in 200 iterations **BOXES 2026-10-23** (16-bohr, periodic, same basis/PP, `IntegrationTests/CP2K/{o,mno}_box16_gpw_v*.inp`, materials `O_box16` / `MnO_box16`): the O ATOM (triplet, moment fixed) agrees to **+0.14 mHa** at 144 Ha and −0.99 mHa at 72 Ha (E_xc ≤ 1.1 mHa) once our density cutoff matches CP2K's -- the first +26 mHa was our AUTO 36 Ha (row below); the Mn–O DIMER at the crystal bond length (moment fixed at 5, kT = 0): CP2K OT −30.34790; our only converging recipe (Kerker/Pulay fixed 0.3 + Null) was at −30.3491 when stopped at iteration 107, i.e. within ~1 mHa, while GDM stalls at −30.34225 and linear/DIIS 2-cycles (rows below).  ⇒ the −144 mHa needs the CRYSTAL: Mn, O and one Mn–O pair are each clean.  (CP2K `DETAILED_ENERGY` is an energy-decomposition option, not a term print)   **SUBLATTICES 2026-10-23** (the crystal's cell with one species removed, FM moment fixed, 72 Ha both, materials `MnO_AFM2_Mnsub` / `MnO_AFM2_Osub`, decks `IntegrationTests/CP2K/{mn,o}sub_gpw_v*.inp`): Mn₂ **+0.13 mHa** (E_xc +0.38); O₂ ≈ −2.6…−3.4 mHa (CP2K did not converge in 200 Broyden steps, wandering ±0.4 mHa; ours 23 iterations).  ⇒ every one-species / two-atom rung is within ~3 mHa: the offset appears ONLY with Mn AND O in the periodic cell.  Lead: the crystal's collocation charge leak ρ_lost/N 5.1e-5 (1.3 m e) is ~15–20× the boxes'.  EXONERATED 2026-10-23 (user's suspect): the D-aware collocation screen (`policy.dAwareScreen=false` = CP2K's geometry-only screen) moves the crystal by −0.27 µHa (FM m10) / −0.53 µHa (AFM), leak unchanged.  **GRID LADDER 2026-10-23** (FM moment 10 FIXED in both codes, `~/Code/cp2k-runs/MnO/mno_fm_gpw_va_m10_c{144,288}.out`): offset **−143.86 mHa at 72 Ha, −144.13 mHa at 144 Ha** (CP2K −61.30477589 / −61.30438787, ours −61.44863782 / −61.44851959; E_xc +14.4 / +13.9 mHa) -- grid-CONVERGED in both codes, and our leak 6.22e-5 is identical at both cutoffs (not a resolution effect).  E_alphaZ is consistent across the rungs: α_Mn/Ω and α_O/Ω from the sublattices reproduce the crystal's 3.17254 Ha to 2e-5 (a cross-species slip would be Ha-sized).  ⇒ a converged operator/convention difference that needs BOTH species in the periodic cell   **LATTICE SCAN 2026-10-23** (FM moment 10, 72 Ha, materials `MnO_AFM2_a{9p5,11,13}`, decks `IntegrationTests/CP2K/mno_fm_m10_a*.inp`): offset −143.9 (a 8.40, Mn–O 4.20) · ≈ −40.5 (a 11, ours −61.0389 not fully converged, CP2K −60.99837) · **−30.35 mHa** (a 13, ours −60.82359711 vs −60.79325075, same state: −TS −27.37/−27.25 mHa, Mn 5.15/5.13; E_xc +1.4 mHa); a 9.5 CP2K did not converge (±0.05 Ha).  Neither c + k/Ω nor c + B/d fits (both predict ≈ −61…−73 at 8.40); c + A·e^{−κd} through the three: **κ ≈ 1.7 / bohr, asymptote ≈ −28 mHa** ⇒ TWO components: a SHORT-RANGE one (≈ −116 mHa at the crystal, overlap range) that a single Mn–O pair does NOT show (dimer clean) -- so it needs TWO O on one Mn: a mixed-species THREE-centre term, ⟨χ_O₁|V_Mn|χ_O₂⟩, i.e. the local-PP short-range lattice sum (the separable KB is built from the dimer-tested two-centre overlaps; cf. CleanCode D13, single-species HGH_LocalPotential ignoring its Z) -- and a LONG-RANGE tail ≈ −28 mHa (CP2K Mulliken ±0.27 e charge transfer persists at a 13)   **FOUND + FIXED 2026-10-23 (user: "unit tests directly on the short range part of V would be most efficient")**: Mn q7 has NO short-range local PP, so the live 3-centre short term is O's well between functions on other atoms.  New gates `GPW.DiffuseDVshortMixedSpeciesOracle` (raster oracle from CP2K's GTH parameters; Mn-Mn-on-O / Mn-O / O-O classes all ≤ 1e-5 after the fix) and `GPW.VshortIsTranslationInvariant` showed the two translation-equivalent Mn of MnO AFM-II with V_short blocks **2.0e-3 Ha apart**: `BuildOpTerms` (PG_Cart_MnD) kept each operator image by |R_off| ≤ reach, a sphere about the OPERATOR's home position, while the lattice sum fixes χ_i in the home cell -- so each χ_i lost the O-well images on the far side of its neighbours, differently per site.  Fixed: keep an image iff it is within reach of SOME home basis centre.  Effect on VA (exact span, 72 Ha, both arms now land on CP2K's state by themselves): **AFM −61.35040091 / FM(m10) −61.35183415 → offsets −47.08 / −47.06 mHa (were −108.0 / −143.9); Δ(AFM−FM) +1.43 vs CP2K +1.45 mHa -- the −37 mHa configuration-SELECTIVE bias is GONE**; AFM −TS −0.976 vs −0.977 mHa, E_xc within 1 mHa.  Sweep: SR anchor −61.41455 → −61.35052 (re-judged, MnO.C header), +U CP2K test passes (moved +78 mHa on the summed arms), Si multi-atom −4.5e-5, NaF ~1.6e-7; NaF coarse→fine first iterate 4e-8 → 2.3e-6 (not convergence slop; WHY is open).  Remaining: a configuration-BLIND −47 mHa   **AFTER THE FIX, 2026-10-23**: lattice scan (FM m10, 72 Ha) −47.1 (a 8.40) · ≈ −36.4 (a 11, ours oscillating ±0.1 mHa about −61.0347) · **−37.43 mHa** (a 13, ours −60.83068209) -- the remainder does NOT decay: ≈ −37 mHa FLAT from Mn–O 5.5 to 6.5 bohr (neither overlap- nor Madelung-like) plus ≈ −10 mHa at the crystal spacing.  Ruled out since: a non-magnetic O (moment fixed 0, symmetry imposed: −0.95 mHa, −TS identical −19.0954 mHa -- the expanded cells force O ~non-magnetic); every ONE-ELECTRON lattice sum is equivariant under the Mn1↔Mn2/O1↔O2 translation (`GPW.LatticeSumsAreTranslationEquivariant`: S, T, V_short, KB ≤ 5e-14; V_long 8.7e-7, grid class) | NEXT: the flat ≈ −37 mHa needs BOTH species in a periodic cell at any spacing while every isolated piece in every state is clean -- suspects: the mixed-species electrostatic conventions (point-charge Ewald + erf V_long + E_alphaZ against CP2K's Gaussian core charges, self and overlap energies) and the many-electron terms on the collocated density; a = 16 / 20 points to confirm it is truly constant (CP2K may need OT there); CHARGED ATOMS RULED OUT 2026-10-23 (CP2K `CHARGE` is integer, so ±1 = ~3.7× the crystal's 0.27 e; 16-bohr box, moment fixed, `IntegrationTests/CP2K/{mnp,om}_box16_gpw_v*.inp`): O⁻ −0.91 mHa (neutral O −0.99), Mn⁺ −4.90 mHa of which −4.40 is the charged-cell E_alphaZ convention (row below; cancels in any neutral cell) -- corrected −0.50, as neutral Mn's −0.71.  The offset does not follow the charge; re-run the FM-below-AFM gate (`DISABLED_Γ_Shub_Pol_Smear_Ordering_Long`) and every campaign anchor built on MnO/NiO/oxide energies (they all carried this defect); why NaF's coarse/fine fixed points separated.  Earlier plan: pin `QCHEM_XC_DM_SOURCE` first (DONE: pin 28); then term-by-term vs CP2K blocks on the Mn ATOM (oracle −14.2440 / −14.658), then crystal, then `MNO_KMESH=2`; read weak-moment conclusions against the INTEGRATED moment (pin 4) · `Records/SphericalLatticePlan.md`, H4 "Step 5" |

**Closed by the Ewald fix (2026-10-23).**  An independent Python Ewald (η-independent to 8 digits, rocksalt Madelung 1.747565 exact)
gave −57.2917665 for the MnO AFM-II cell's Zion 7,7,6,6 point ions against our Enn −57.3390044: −47.24 mHa, scaling exactly as 1/a
(Δ·a = −0.3968 at a 8.40 and 13).  `EwaldEnergy` enumerated real-space images |R| ≤ rcut instead of the PAIR distance |τa−τb+R| ≤ rcut;
the O at (¾,¾,¾) sits 21.8 bohr from the Mn at the origin against rcut 21.9 (sublattices, with 14.5 bohr home separations, lost only
0.01 mHa).  Fixed (enumerate to rcut + max home-pair separation, keep r ≤ rcut); gate `StructureTests.EwaldFarApartHomeAtoms`.
VA after both fixes: AFM −61.30316303 / FM(m10) −61.30459627 vs CP2K −61.30332518 / −61.30477589 → +0.16 / +0.18 mHa.  +U test: E(0)
+0.16, E(U) +0.27, dE +0.11, E_U +0.009 mHa.  SR anchor −61.41455 → −61.35052 (V_short) → −61.30328 (Ewald), 0.05 mHa from CP2K VA.
Charged-cell aside (its own row): E_alphaZ uses N_e, CP2K's equivalent ΣZ.

## ✅ A Γ supercell breaks its OWN translation symmetry (closed 2026-10-23)

| **A Γ supercell breaks its OWN translation symmetry (~2e-4)** | free Si 2×1×1 at Γ, uniform XC, converged to Δρ 1e-7: χ₀ of sites 1 and 3 (translation images) differ by 1.7e-4 relative, U by 6.6e-4 eV, while the q-mesh route is translation-symmetric by construction.  It is the FLOOR of the supercell-equivalence gate (5e-4) | find which ground-state ingredient is not translation-covariant (per-site occupations first; then `dAwareScreen off`, the raster's divisions vs 2× the primitive's) · `Records/LinearResponsePlan.md` §3e step 4 |

**Closed:** the V_short operator-image defect (pin 29).  Supercell gate after the fix: χ₀R rel 9.25e-6, χR 1.16e-5; U per site 2.079615 /
2.079605 / 2.079615 / 2.079605 eV (q-mesh 2.079559 / 2.079520).  Tolerances tightened to 5e-5 relative and 3e-4 eV.
Left unconverged and stopped (not needed once the crystal agreed): the linear O–Mn–O and Mn–O–Mn triatomics in a 16-bohr box (materials
`OMnO_box16` / `MnOMn_box16`, CP2K OT decks `IntegrationTests/CP2K/{omno,mnomn}_box16_ot.inp`: CP2K −46.13211978 / −45.03771777).  Ours,
with the V_short fix but before the Ewald fix, Pulay 0.2 + Null at kT = 0: O–Mn–O −46.1333 (Δρ 5e-3) after 99 iterations, Mn–O–Mn
−44.979 (Δρ 5e-3, clearly another state) -- box SCFs with a near-degenerate open d frontier converge badly here (OpenWork §3 GDM row).

## ✅ +U projector independent of the orbital basis (OpenWork §2; closed 2026-10-25) -- the row as it stood

| **+U projector independent of the orbital basis** (user 2026-10-24) | increments 1–3 of `doc/HubbardProjectorPlan.md` LANDED 2026-10-24 (opt-in deck `"projector": "pseudoAtomic"`; the O 2p projector = QE's `PP_CHI` to 1e-8).  **Increment 4 LANDED 2026-10-25** (`b4cfc789`: ACBN0 over the pseudo-atomic set via its own exact one-centre integrals; TiO₂ b6 vs hp.x U(Ti) +4.2 % → +2.3 %, occupations = QE's; NiO cell +11 meV).  NEXT: increment 5 (name `siteShells` on the CP2K-gated manifolds first, then flip the default).  The gate FAILED and refuted its premise: the β-MnO₂ Γ gap does not move with the projector (VA 0.128 → 0.128 eV, VA + O p 0.18 0.237 → 0.234; QE 0.325) — the gap is the ORBITAL basis.  What the projector sets is E_U: VA + O p 0.18 pseudo-atomic 0.02214 Ha vs QE 0.02216 (site-shell 0.01767) | **USER 2026-10-24: keep the flexibility; look elsewhere for the gap.**  Increment 4 is done (above); increment 5 (make it the default, retire `radial`/`atomicRadial`, re-judge +U anchors) is in progress.  The β-MnO₂ gap discrepancy (0.231 vs 0.325 eV on VA + O p 0.18) is NOT the projector, the basis (flat under every addition), convergence or pin 28: at U = 0 every band is QE's to 0.04 eV, and under U only the U'd O-normal band (falls 0.09 eV less) and the Mn d LUMO (falls 0.13 eV more) respond differently — the self-consistent response to U (HubbardUHistory 2026-10-24 "gap residual") **RESOLVED 2026-10-25 by the plane-wave route: on QE's PP and a PW basis the U response is QE's to 1–2 % (Mn spin response +0.0385 vs +0.0391, Mn d band −0.769 vs −0.773 eV), so the Gaussian residuals (+0.023, −0.852) are the GAUSSIAN ORBITAL BASIS** — next: a Mn-d-response-aimed Gaussian basis judged against the PW U − U0 table (HubbardUHistory 2026-10-25 "THE PLANE-WAVE VERDICT") · record `Records/HubbardUHistory.md` 2026-10-24 (pseudo-atomic projector) |

Closed by increment 5 (`095f0bec` + `94ed536f`, both tiers 0 anchors moved vs the pre-flip sweep).  Plan text: `Records/HubbardUHistory.md` "doc/HubbardProjectorPlan.md -- retired 2026-10-25".

## ✅ The magnetic decoration is DERIVED FROM THE SEED (OpenWork §3; +U half closed 2026-10-26) -- the row as it stood

| **The magnetic decoration is DERIVED FROM THE SEED** (2026-10-23) | With `siteSpins` empty, `SolidCalculation` labels each atom magnetic iff the atomic library holds a spin pair at the SEED's per-species target (`MagneticDecoration`, `src/Calculation/Imp/SolidCalculation.C` ~348 and the Hubbard site-group path ~447).  So the seed strategy picks the imposed ordering: MnO AFM-II with `SeedStrategy::SAD` labels neutral O (2p⁴) UP on both sites → decoration Mn↑ Mn↓ O↑ O↑, a FERRIMAGNET → 12 Shubnikov ops instead of 24 → the run lands 0.78 mHa lower with Mn +4.4554/−4.4418, O −0.0068 (IonicSAD: O²⁻ non-magnetic, 24 ops, Mn ±4.4506, O exactly 0).  User ruling: the ordering is chemistry, stated like the Hubbard subspace, never inferred; a seed change must never change the imposed symmetry | make `siteSpins` MANDATORY for a polarized run that imposes or carries a Hubbard manifold (throw in `SolidCalculation`, same check in `deck::Vet` so `scripts/vet-decks` catches decks); retire the auto path.  **36 decks** (polarized + Hubbard, 13 also imposed: NiO, MnO, MnO₂, LiMn₂O₄, FeS₂, TiO₂) state none: judge each (a non-IonicSAD seed may have run on a mislabelled decoration — its recorded number may move), don't copy the derived one.  The SR MnO anchor already states `{+1,-1,0,0}` · `src/Calculation/Imp/SolidCalculation.C` |

**Closed for +U (2026-10-26).**  `RequireStatedMagneticOrdering` (exported beside `SolidCalcOptions`) throws for a polarized run with a
Hubbard manifold and no `siteSpins` (`greyImposition` exempt: it is the stated "no decoration" control), and for a `siteSpins` of the
wrong length or with an entry outside {−1,0,+1}.  The facade calls it first in `BuildBasis` (so `Restart` too); `deck::Resolve` calls it
so `scripts/vet-decks` refuses the deck and `Run` refuses before claiming a revision.  The +U site-group path no longer derives from the
seed (`BuildRun`).  UT `Deck.APolarizedPlusUDeckMustStateItsMagneticOrdering`.

**The 36 decks, judged.**  All 36 ran `seed: IonicSAD`.  What IonicSAD derived, measured per structure on the current code (and what neutral
SAD would have derived -- the defect's other arm):

| structure | decks | IonicSAD derived | SAD would derive | stated now |
|---|---|---|---|---|
| NiO_AFM2 | 22 (13 imposed) | Ni +1 −1, O 0 0 | O +1 +1 (ferrimagnet) | `[1,-1,0,0]` = derived |
| MnO_AFM2 | 4 | Mn +1 −1, O 0 0 | O +1 +1 | `[1,-1,0,0]` = derived |
| MnO2_lambda_spinel | 4 | Mn +1 ×4, O 0 | all +1 | `[1,1,1,1,0×8]` = derived |
| LiMn2O4_spinel | 4 | **all 0** (the per-species Mn target has no library spin pair) | all +1 | `[0,0,1,1,1,1,0×8]` (materials.json's deliberate FM gate-1 order) |
| FeS2_pyrite | 1 | all 0 | all 0 | all 0 (low-spin d⁶) |
| TiO2_rutile | 1 | all 0 | O +1 | all 0 (d⁰) |

No recorded number moves: the stated decoration equals the derived one everywhere except LiMn₂O₄, and those four decks are unimposed, where
the decoration only selects the +U site groups -- the σ=None stabiliser of a uniform (FM) decoration is the grey one, as for all zeros.  The
LiMn₂O₄ result is evidence for §3 "IonicSAD targets are per SPECIES" / "The polarized IonicSAD seed loses its spin".  Code-side callers
updated: `GPW_MnO.Γ_U_Shub_Pol_Smear_CP2K_Long` (`{+1,-1,0,0}`), three `GPW_Si` pol-singlet +U tests and `UTResponse` Kernel (`{0,0}`).

**REMAINDER (kept in the live row):** an imposed polarized run WITHOUT +U still derives its decoration from the seed.

## ✅ IonicSAD targets are per SPECIES, not per SITE (OpenWork §3; closed 2026-10-26) -- the row as it stood

| **IonicSAD targets are per SPECIES, not per SITE** (2026-10-22) | `IonicSADTargets` returns `std::map<Z,int>` and the loop overwrites it atom by atom, so every atom of an element gets the LAST one's target; `MagneticDecoration` and `SeedCD`/`PolarizedSeedCD` consume that map.  Harmless once equivalent atoms get equal charges (the tie-break above), WRONG for inequivalent atoms of one element: a charge-ordered cell (§3's LiMn₂O₄, Mn³⁺/Mn⁴⁺; any mixed-valence cathode) collapses to one Mn charge state.  MEASURED 2026-10-26: on LiMn₂O₄ the per-species Mn target has NO library spin pair, so IonicSAD's derived decoration was ALL ZEROS (Mn non-magnetic; λ-MnO₂ gets Mn +1) -- the spinel's seed spin is suspect too (row "The polarized IonicSAD seed loses its spin") | per-SITE targets (`std::vector<int>` parallel to the structure's atoms) through `IonicSADTargets` → `MagneticDecoration` → the seed ctors; a UT on a two-valence cell.  Before the spinel campaign (HubbardUPlan S5/S6) · `src/ChargeDensity/Imp/{Seed,SeedCD}.C` |

**Closed 2026-10-26.**  `IonicSADTargets` returns `std::vector<int>`, one target per atom (atom-index order), and the targets sum to
the cell's charge.  `MagneticDecoration(st, functional, ionicNvalBySite)` reads each site's own target.  `SeedCD` builds one RADIAL
CLASS per (Z, target, flipped-in-this-channel) and partitions the G assembly into groups: group k holds each species' k-th class,
ranked unflipped first and then by target.  A single-valence cell therefore makes exactly the old calls: one full-structure sweep, or
the unflipped/flipped pair of a channel seed.  UTs `IonicSADSeed.*` (UTChargeDensity) on an Mn₃O₄-like box (Mn³⁺ Mn³⁺ Mn²⁺): the targets
conserve charge site by site; the decoration reads each site's target; and the seed's ρ̃(G), total and polarized, equals the SUM of two
seeds that each hold one charge state (1e-12 relative).  The seed charge matches the site targets only to 0.016 e (45.016 for 45: the
library radials, the diffuse O²⁻ entry); the per-species map was 2 e heavy.

**What moved.**  Full `ctest -LE long` sweep against the 0f353ff5 baseline: `scripts/anchordiff --tol 1e-10` reports **0 of 1087 tests
moved** (energy and iteration count).  An audit of every material in `materials.json` finds only ONE whose per-site targets differ from
the old per-species ones: **LiMn₂O₄_spinel**, Mn 3,3,4,4 (2 Mn⁴⁺ + 2 Mn³⁺) where every Mn used to get 4.  Its 4 decks
(`campaigns/LiMn2O4/*_U{0,2,4}`, `probes/LiMn2O4_spinel_gate1`) now run on a charge-ordered seed, so their banked numbers are stale.
(Al_fcc and CsI_cscl have no library entry and were skipped by the audit.)

**REMAINDER (kept in the live row):** the electronegativity tie-break puts the two Mn charge states on symmetry-equivalent 16d sites by
atom index, so the charge order is CHOSEN rather than derived; state it the way `siteSpins` is stated if the spinel campaign needs a
specific one.

## ✅ Pulay without Kerker mixes D + the default mixer (OpenWork §3; closed 2026-10-26) -- the rows as they stood

| **Pulay without Kerker mixes the FITTED ρ̃; it should mix D** (pin 28, 2026-10-22; corrected 2026-10-24) | `PulayMixer` keeps its history as fitted ρ̃ even at `kerkerG0 = 0`.  ⚠ XC does NOT see the bare fitted ρ there any more: since N4 became the default (2026-10-22) it sees the cusp-deficit ρ, which IS ρ[D] at the fixed point -- measured 2026-10-24 on Si Γ (δ route): pure Pulay and Kerker-Pulay converge to the same −7.1150587901 Ha (on the raster route pure Pulay already mixes the collocated ρ[D], `shadow`).  What is still wrong is the FORM: the cusp deficit is pin 28's excused route only beside a G-dependent filter, and with none the step needs no {G} at all; the trace marks it `cusp*` (the `XC ρ` column).  A trajectory / convergence question, not a converged-number one: no campaign deck uses G0 = 0 (all NiO / SrVO₃ / CrossCode decks run Kerker-Pulay, G0 1.0).  ρ[D] is linear in D (ρ[Σcᵢ Dᵢ] = Σcᵢ ρ[Dᵢ]), so with no filter the whole Pulay history can live on density matrices and XC sees ρ[D_mix] exactly, with no cusp deficit | §3 ORDER step 2, WITH the Kerker/Pulay default pair (row below; one re-bank window).  ✅ its density face LANDED 2026-10-26 (`6833216b`): `tMixableDensity::Axpy` is the one binary mutation, `MixIn` = `ReScale(1-c)` + `Axpy(c)` with exact no-op shortcuts (c = 0 / factor 1); energies within 1e-10 both tiers, three iteration counts moved by 3 (GPW_SiBox ×2, GPW_Al: the old mix was FMA-fused).  NEXT: a D-space Pulay mixer (history of D_in/D_out, residual inner product on the density -- the run's quadrature, as D-MINDRHO's gate) chosen by the factory when G0 = 0; gate: O₂ box at G0 = 0 equals the linear / ρ[D] energy (−30.71018) · `src/ChargeDensity/Internal/PulayMixer.C` |

| **Kerker/Pulay as the DEFAULT mixer** | USER 2026-10-04: *"in general Kerker/Pulay should be the default mixer."*  Today `SCFParams` defaults to linear D-mixing (relax 1.0, no G-space preconditioner) + DIIS; measured the same day, free Si k211 at those defaults ran into its 200-iteration cap while Kerker/Pulay (`pulayDepth 8, pulayStart 5, kerkerG0 1.0, startingRelaxRo 0.45`) converged in 24 (also LinearResponsePlan §3e finding 5: restarts).  But the SAME day free Si at Γ went the other way: linear+DIIS 40 iterations, Kerker/Pulay 68 (pulayStart 3, relax 0.3), 72 (relax 0.2), never at relax 0.45 -- so the default needs its relax/start chosen, not just the switch flipped | PLAN (2026-10-22): an `SCFParams` mixing mode {Auto, Linear, Kerker, Pulay}, default Auto -- the PERIODIC iterator resolves Auto to Kerker/Pulay, molecules to linear (`StartingRelaxRo`'s 1.0 is LINEAR's, so Auto carries its own recipe relax); choose relax/start from a sweep of a few recipes over the GPW anchors with `scripts/anchordiff`.  ⚠ since D-MINDRHO the Kerker gate is HONEST (it used to stop 50–120× early), so Kerker iteration counts measured before 2026-10-22 are not comparable · `src/SCFParams`, `Records/LinearResponsePlan.md` §3e step 4 **MEASURED 2026-10-22 (R0 sweep: `Auto` → Kerker/Pulay 0.45/G0 1/depth 8/start 5, the accelerator UNCHANGED): a regression.**  19 tests fail, test time 1182 → 3025 s: restarts (`SolidState.*`) 8–10 → 80+ iterations, the Response FD SCFs (Si Γ, DIIS) DIVERGE (200 cap, −6.465 vs −7.115 Ha), O₂ box 19 → 60, PW k222 throws (its test builds the iterator WITHOUT the Structure, so no cell / reciprocal lattice -- not a PW limitation; PW Γ ran Pulay): Auto must ask `CanMixInGSpace`.  CAUSE: Pulay on ρ AND DIIS on F extrapolate at once.  Probes (rundeck, same E in every converged arm): Si k222 free linear+DIIS 18 / Pulay+DIIS cap / **Pulay+Null 12**; Si Γ free tight linear+DIIS cap / **Pulay+Null 14**; Al k222 kT 0.01 linear+DIIS 23 / Pulay+DIIS 23 / **Pulay+Null 11** (and the banked MnO free recipe is Pulay+Null).  ⇒ the default is a PAIR (mixer + accelerator), not a mixer flip: Kerker/Pulay wants NO Fock extrapolator on a seeded run; restarts keep the Ladder at its GDM rung (mixer bypassed).  USER 2026-10-22: build the pair.  **P1 sweep (2026-10-22: `SolidCalcOptions::accelerator` = `Auto` -- a seeded stage beside Kerker/Pulay gets `Null`, a carried kT = 0 stage the Ladder on its GDM rung; `Auto` mixing stays LINEAR beside any Fock extrapolator, `SCFAccelerator::ExtrapolatesFock()`): 2 failures (R0: 19), restarts fine, Response FD 2–4× faster (101→28, 111→42, 59→14 iterations), free Si k222 18→12 -- but NOT yet a default**, four blockers: (1) ACCURACY -- XC on the band-limited ρ̃_mix (pin 18): O₂ box +7.72 mHa (−30.70246 vs −30.71018 for linear, either accelerator); XC from ρ[D] (−30.71018173, 28 it) and Kerker + N4 cusp deficit (−30.71018173, did not converge in 120) both remove it exactly, so the cure is N4 on the PULAY arm (today Kerker-only; the (ρ,m) channel basis refuses it too); Si ≤ 6e-6, Mn₂ box 4.7e-5.  (2) ROBUSTNESS -- Si Γ +U 2 eV ground state DIVERGES under Pulay + Null (`ResponsePolarizability.GPW_Si_U2_FrozenChi_eqFiniteDifferenceLRT`, 200 cap, −7.0614); linear + DIIS converged it.  (3) COST -- the ρ̃ path per iteration on a big vacuum box: Mn box 1 → 22 s/iteration (test 10 → 410 s), O₂/Si/Na boxes 2–4×.  (4) the U loop on Ladder@GDM carried stages does not converge U in 12 outer steps (`GPW_Si.Γ_U_Kerker_Pulay_Cplx_LinearResponseUIsAFixedPoint`; DIIS stages did).  **LANDED NEUTRAL 2026-10-22** (`openwork-sweep`): `SCFParams::Mixer` {Auto, Linear, Kerker, Pulay} + `ResolveMixing`, `SCFAccelerators::Type::Auto` (resolves to DIIS today, `SolidCalculation::MakeAccelerator` is the seam), `SCFAccelerator::ExtrapolatesFock()`, `ChargeDensity::CanMixInGSpace`, deck keys `scf.mixer` / `"Auto"` accelerator; every default resolves to linear + DIIS as before.  Blocker (1) is GONE (N4 is the default, 2026-10-22).  NEXT (§3 ORDER step 2, after `seed-tiebreak`, before D-ENV-RERUN): switch `MakeAccelerator` to the P1 pair (+ a carried-stage linear step capped at 0.3), re-sweep against the 2026-10-22 baseline, and work blockers (2)–(4). |

**Closed 2026-10-26.**  (1) `tMixableDensity::Axpy` is the one binary mutation; `MixIn` = `ReScale(1-c)` + `Axpy(c)` with exact
no-op shortcuts (`6833216b`: energies within 1e-10 both tiers; three iteration counts moved by 3 -- the old one-expression mix was
FMA-fused).  (2) `MakeCopy` + `Dot` (block Frobenius) and `PulayDMixer`: history on D_in / D_out copies, B bilinear in (in,out),
the next D formed in place; `Mixing::Pulay` at `KerkerG0` = 0 routes to it.  O₂ box: −30.7101817 (the ρ[D] oracle −30.71018173),
`XC ρ = DM` on every iteration.  (3) PIN 28 IS A CRASH (user: "simply crash the run if cusp* or fitted! appears"): `RequirePin28`
in the SCF loop; the old fitted-XC control is now `GPW_Si.Γ_Becke_Imp_Kerker_FitXC_Pin28Throws`.  (4) THE DEFAULT (user chose D-Pulay
over Kerker/Pulay): `Auto` = Pulay on D beside Null on seeded and carried stages; Ladder@GDM / DIIS only on a RESTORED stage.
The Kerker pair's sweep (2026-10-26, same baseline): 2 failures (Si Γ +U diverged; the U loop false-converged on Ladder@GDM --
OpenWork §3 "GDM false-converges"), vacuum boxes 20 → 708 s.  The D-Pulay sweep: both pass; short tier 554 → 471 s before the PW
fix below, 536 s after (the PW XC grid is 8× the points); long-tier k211 FD 537 → 85 iterations.  Anchors: the Si Γ cluster
−5.6e-6 is a CORRECTION (converged tight, linear+DIIS and Pulay both −7.1150678444); k222 gate slop either side of −7.7784728;
the rest capped / expect-throw tests.  `GPW_Si.Γ_U_ACBN0_OuterLoopFeelsTheNewU`: its "tolU 1e-6 cannot converge in 3" premise was
loose-SCF slop (the +U potential commutes with D on Si's half-filled p) -- tolU 0 now forces maxOuter.  (5) Found by the crash:
the plane-wave XC ball (§3 "Every plane-wave number predates the 4× XC ball"): `G_OrbitalPairBall` (stated by `PlaneWave_IBS`), the
`fit=` source (an EXACT fit, user's definition: ρ always goes through the fit), the three PW unit tests rewritten to the density grid.


### ✅ 2026-10-26 β-MnO₂: finish the U-free α·P test on PW (closed same day; verdict: `Records/HubbardUHistory.md` 2026-10-26 "second half: PW")

| **β-MnO₂: finish the U-free α·P test on PW** (2026-10-26) | the Gaussian half is in (HubbardUHistory 2026-10-26: Δm / Δn per α nearly basis-insensitive, control vs p5 f3), and the Gaussian U spin response climbs monotonically with basis completeness (+0.0229 → +0.0303 vs PW +0.0385, O d the first mover).  The PW α run (`~/Code/qchem6-runs/MnO2/alpha/alpha_pw.json`, 80 Ry, α 0.5 eV on site-0 Mn d) SLOSHED (59 iterations at Δρ 1–6e-2) and was stopped | **ON HOLD for the PW XC-density fix** (user 2026-10-26: PW XC sees ρ truncated to the wavefunction bandwidth, not the full ρ[D] — so the PW U − U0 table, +0.0385, is re-JUDGED after the fix (pin 10), not refreshed).  NO seed could be banked: a PW state cannot be saved yet (row "PW states cannot be saved" below; the U0h rerun `alpha/pw_U0h_save` reproduced −92.6795194 Ha in 31 iterations and saved nothing).  Ready deck `alpha/alpha_pw2.json` (α 0.5 eV, startingRelaxRo 0.2; drop its `restartFrom` until PW save lands).  After the fix: rerun the U0h reference, then α (and the U arm) on the fixed binary, rerun with startingRelaxRo ~0.2 and/or α 0.1–0.2 eV, seeded from the PW U0h state (`state.save` → `restartFrom`); compare Δm(Mn0), Δ\|m\|(Mn1), Δn per unit α against the GPW control / p5 f3 rows — matching ⇒ the U deficit is the basis's RESPONSE, not the U functional.  Also: O d + dense Mn d together on p5 f3 (the remaining 0.008) · `Records/HubbardUHistory.md` 2026-10-26 |

## ✅ Same-exponent shells of different l merged silently (OpenWork §3; orbital half closed 2026-10-26) -- the row as it stood

| **Two shells of DIFFERENT l sharing one exponent on one atom are MERGED -- silently** (bit 2026-10-24) | the known, flagged-not-fixed inverted condition in `PG_Cart/Imp/IrrepBasisSet.C` ~76 (and the duplicate check in `PG_Spherical`/`PG_LibCint`): `GaussianRF::operator==` ignores L, so a same-exponent shell is a "duplicate", the new l is never added, and the higher-Lmax radial REPLACES the old one.  β-MnO₂ scan: VA + O d 1.2 (VA already has O p 1.2) loaded 172 functions instead of 184 (Cartesian +12 not +24) and Etot came out +0.75 Ha ABOVE the smaller basis; O d 2.0 loads 184 correctly.  No error, no warning: any hand-built or scanned .bsd can hit it (CleanCode R1.0b is blocked on the same merge).  The code comment: the naive flip fixes ORBITAL bases but moves the DENSITY-FIT bases (Si₂ size-consistency 0.0026 → 0.024 Ha) | NOW: make it LOUD for orbital bases (throw on a same-exponent different-l pair on one atom, naming both shells) while the fit-basis path is understood; then the real fix (keep each l its own shell; the fit path's non-additivity) with a reader test that counts functions · `src/BasisSet/Gaussian/PG_Cart/Imp/IrrepBasisSet.C` |

**Closed for orbital bases 2026-10-26.**  `ReadShells(Reader&, const Structure&, ShellMerge)` replaces the three verbatim copies of the
reading loop (the libcint copy also erased-then-inserted through an invalidated iterator).  `KeepEachL` (every `Orbital_IBS`): a shell is a
duplicate only when its radial AND l-set match; a same-exponent shell of another l is its own block.  `LegacyMerge` (the default, so every fit
basis): the historical loop verbatim.  UTs `Gaussian94Reader.ReadShellsKeepsEachL…` / `AnOrbitalBasisLoadsEveryShellOfASharedExponent`
(H s + p at one exponent: 4 functions on MnD Cartesian, MnD spherical and libcint -- was 1).  Found live: NiO's step-3 scan v2 (Ni p 0.30 /
0.90 on the TM file, whose Ni d window starts at 0.30) loaded 146 functions for 156; v3 188 for 198.  Sweep: 0 of 1092 moved.  Shipped-file
audit: every shared-exponent pair is in a fit file (A1/A2 coul+exch, cd, x) except `dzvp_test.bsd` Be s/p.


## ✅ xcMesh recipe fields dropped under cellKind Auto (OpenWork §3; closed 2026-10-26) -- the row as it stood

| **`xcMesh` knobs are DROPPED SILENTLY when `cellKind` is Auto** (2026-10-24) | `qcMesh::ResolveXCMesh(mp)` returns `BeckeXCParams()` (nR 40, L 29) whenever `cellKind==Auto` — the default — discarding any `nRadial` / `angularDegree` / radial kind the deck set; a β-MnO₂ mesh-convergence run came back bit-identical before this was noticed | honour the given fields when resolving Auto to Becke (Auto picks the KIND, not the recipe), or throw when a recipe field is set under Auto; a deck test that a set `nRadial` reaches the `[Becke grid]` line · `src/Mesh/XCPolicy.C` ~423 |

**Closed 2026-10-26** by refusal, not by honouring: the recipe fields' defaults (`MeshParams{}`) are not the Becke recipe's, so "honour what
was set" cannot tell a stated field from a default.  `RequireNoRecipeUnderAuto` (`src/Mesh/XCPolicy.C`) throws `std::invalid_argument`
naming every recipe field that differs from `MeshParams{}` under Auto, at the top of both `ResolveXCMesh` overloads; deck `Resolve` calls
it so `rundeck --check` refuses the deck (the run-time throw alone passed `--check`).  Rundeck's echoed records carry every field AT its
default, so they still parse.  UTs `XCPolicy.AGridFieldSetUnderAutoThrowsNamingIt`, `Deck.AnXCMeshRecipeFieldUnderAutoIsRefusedAtResolve`.

## ✅ The cusp-deficit guard refused an exact-fit basis (OpenWork §3; closed 2026-10-26) -- the row as it stood

| **The cusp-deficit guard refuses an EXACT-fit basis** (2026-10-25) | `SCFParams::XCCuspDeficit` (default on) makes `PairDensitySampler` throw at iteration 2 of a plane-wave run ("asks for XC from ρ[D] … this mixed density has no raster shadow") — but on plane waves the BALL ρ IS ρ[D] (the {G} ball holds every G_i − G_j), so the deficit is identically zero.  Workaround: deck `scf.xcCuspDeficit false` | the fit basis answers what the sampler consumes — "is my fitted ρ exactly ρ[D]?" (true for PW, false for GPW) — and the guard asks it; gate: the PW-1 smoke deck converges with the default `SCFParams` · `src/ChargeDensity/Internal/Imp/DensitySampler_Pair.C` |

**Closed 2026-10-26.**  `RequireRawForCusp(cd, isRaw, ballHoldsPairs)` (`DensitySampler_Pair.C`) skips the throw when the fit basis
answers `G_OrbitalPairBall::HoldsEveryOrbitalPair()` -- plane waves since the 4× XC ball (same day) -- because the BALL ρ there IS ρ[D]
and the deficit is identically zero; the XC column reads `fit=`.  Gate: the PW-1 smoke deck (`~/Code/qchem6-runs/MnO2/pw/MnO2_beta_A1AFM.r007.json`)
with `scf.xcCuspDeficit true` (the default) converges.

## Δρ gate "below the quadrature floor" (OpenWork §3, 2026-10-23) -- REFUTED 2026-10-26; the row as it stood

| **A Δρ gate below the quadrature floor can never pass, silently** (2026-10-23) | β-MnO₂ (VA, Γ, GDM stage at kT 0): the energy fell monotonically to −93.0237884 Ha while Δρ (`minDeltaRhoPerElectron`) sat at 2e-5…7e-5 — its minimum, 2.34e-5, is EXACTLY the `ρ_lost/N` column, the run quadrature's own error integrating the charge, constant all run.  The L1 gate is measured on that quadrature, so a `1e-6` gate on this cell only ever waits for `NMaxIter`.  Same family: a deck stage that does not set the [F,D] gates inherits `MinFD 1e-5` / `MinΔFD 1e-7`, which a non-variational GPW GDM stage (‖[F,D]‖ ~5e-4) cannot meet either | confirm the floor (Δρ of a converged state re-sampled: ≥ ρ_lost/N?), then make it LOUD: the iterator (or `deck::Vet` once the mesh is known) warns when a gate sits below ρ_lost/N, and the trace marks a Δρ that has hit it.  Gate such stages on ΔE (the `MinΔE` comment already says so for GPW) · `src/SCFIterator/Imp/SCFIterator.C` ~467 |

**The floor half is refuted (2026-10-26), from the code and the sweep log, no new run.**  The gate (`ResidualPerElectron` →
`Vxc_Quadrature::RealSpaceL1Distance`) is ∫|ρ_a−ρ_b| sampled on ONE quadrature: a constant charge-integration error (ρ_lost) is common
to both densities and cancels, so it is no floor.  Measured on `~/Code/qchem6-runs/anchors/r11_short.log` (every gridded trace row with
ρ_lost/N ≠ 0): GDM 28 of 49 rows below ρ_lost/N, min ratio 2e-4; PulD 126 of 984 and Null 131 of 1235, min ratio 1e-7; DIIS 0 of 30.  The
β-MnO₂ stall (Δρ 2e-5…7e-5, minimum 2.34e-5 = ρ_lost/N) is the GDM crawl the direct-min driver measures as successive-iterate distance.
The REMAINDER (the inherited [F,D] gates a GPW GDM stage cannot meet) stays in the tracker under its own name.


## Inherited [F,D] gates on a GDM stage (OpenWork §3, 2026-10-23) -- REFUTED 2026-10-27; the row as it stood

| **A deck stage that does not set the [F,D] gates inherits `MinFD 1e-5` / `MinΔFD 1e-7`** (2026-10-23; the row's Δρ-floor half REFUTED 2026-10-26) | a non-variational GPW GDM stage (‖[F,D]‖ ~5e-4) cannot meet them, so it only waits for `NMaxIter`.  The Δρ "quadrature floor" was not one: the gate is ∫\|ρ_a−ρ_b\| on ONE quadrature, so a constant charge-integration error cancels, and in the 2026-10-26 sweep log Δρ falls through ρ_lost/N on GDM rows (down to 2e-4 × ρ_lost/N) and on Pulay/Null rows (1e-7 ×); β-MnO₂'s stall at 2.34e-5 was GDM crawling (rows "GDM crawls…", "GDM false-converges…") | warn (iterator, at stage start) when a direct-min stage carries an [F,D] gate it cannot meet, or default a GDM stage's [F,D] gates off and gate it on ΔE · `src/SCFIterator/SCFParams.C` ~31/46 · history `Records/OpenWork_History5.md` |

**Refuted 2026-10-27 (both halves; the Δρ half on 2026-10-26).**  There is no GPW [F,D] floor under GDM: in the `fecad6be` sweep log
(`~/Code/qchem6-runs/anchors/r10r23_short.log`) every NaF GPW GDM stage is still falling ~3×/iteration when its ΔE/Δρ gates stop it
(`Γ_Imp_Anchor` cold fine: 1.39e-2 → 1.88e-3 → 7.76e-4; coarse: 3.6e-2 → 7.9e-3 → 2.5e-3 → 5.3e-4), and the Si GPW restarts
(`SolidState.ExactResume_*`, `WarmStart_OtherGrid_*`) reach 1e-7 … 1e-12.  ⚠ CORRECTED 2026-10-27: those restart numbers say how tightly the SAVED state was converged (the tests gate Δρ 1e-7 / ΔE 1e-10 before saving), not what GDM can reach -- and both are GTH pseudopotential runs, as is NaF.  MEASURED the same day instead (`~/Code/qchem6-runs/NaF/naf_fdprobe_*`, NaF SR2 Γ, GPW + GTH): the Kerker+Pulay state converged to max|dD| 1e-6 / ΔE 1e-11 has ‖[F,D]‖ 2.8e-7; GDM from it, gated on minFD alone, reaches 5e-11 in 58 iterations (wandering 3e-8…9e-8 on the way); GDM from a loose state (ΔE/E 1e-4) reaches 1.4e-6 in 10 iterations -- and is then kicked back by the stale-field fallback (OpenWork row "GDM's mixed FALLBACK step…").  No PP [F,D] floor above 1e-10 on this cell.  `minFD 1e-5` is a few iterations further at that rate
(extrapolated, not run).  The β-MnO₂ stage that ran to `NMaxIter` (`basis_scan/m0_free_twostage_prefix.log` stage 2, open gap 2.3e-2)
decays LINEARLY, ~7 %/iteration -- the crawl of row "GDM crawls…", where the evidence now sits.  And the [F,D] gate is the RIGHT one for a
direct minimiser: row "GDM false-converges…" wants GDM gated on its gradient, not on its own step.  Nothing to change in the defaults.


## ✅ The polarized IonicSAD seed lost its spin (OpenWork §3, 2026-10-23) -- RESOLVED by re-measure 2026-10-27; the row as it stood

| **The polarized IonicSAD seed loses its spin** (2026-10-23) | MnO AFM-II SR Γ, 24-op group, seed-tiebreak's TRUE ionic seed (Mn²⁺ d⁵ ×2 + O²⁻ ×2, 26 e): iterate 1 is −42.20 Ha with Mn moment **0.30** (neutral SAD: −59.85 Ha, 3.93); the moment peaks at 2.86 (iteration 14), dies by iteration 30, and the run ends non-magnetic at −60.97043 Ha, unconverged at iteration 82.  Two Mn²⁺ Hund pairs should give ~5 after one diagonalization.  Two more data points (2026-10-23): the VA +U gate's U=0 arm (`Γ_U_Shub_Pol_Smear_CP2K_Long`, same seed) also starts at 0.30, keeps the order but takes 38 iterations (18 on the old seed; energy unmoved, 3e-10); and the OLD per-species seed (neutral Mn + O²⁻, 30 e for 26) started −52.75 Ha / 1.80, neutral SAD −59.32 / 3.68 — the true ionic seed is the WORST start of the three | check the seed's OWN m(r) before the first Fock build (is the Mn²⁺ pair at target 5 found and its spin channels kept?), then whether O²⁻ (unbound in LDA, the diffuse charge-state entry) wrecks the first iterate.  BEFORE β-MnO₂ (HubbardUPlan S2): the seed-tiebreak fix exists to make IonicSAD seed its AFM · `src/ChargeDensity/Imp/{Seed,SeedCD}.C` |

**Re-measured 2026-10-27 on `3941b9e3`** (decks + logs `~/Code/qchem6-runs/MnO/mno_afm2_shub_seed_{IonicSAD,SAD}*`: `decks/MnO_AFM2_free.json`
with `siteSpins [1,-1,0,0]`, `imposeSymmetry true` → the 24-op Shubnikov group, SR, Γ, Kerker + Pulay 8/5, kT 5e-3):

| seed | seed moment | iterate 1 | converged |
|---|---|---|---|
| IonicSAD (Mn²⁺ ×2 + O²⁻ ×2) | 4.794 | −48.96 Ha, m 1.06 | 15 iterations, −61.3032807795, m 4.459 |
| neutral SAD | 4.781 | −59.54 Ha, m 3.85 | 14 iterations, −61.3032807795, m 4.459 |

The loss is gone.  The 2026-10-23 measurement predates the V_short image fix (pin 29, whose bias favoured FM), the Ewald fix, the per-SITE
IonicSAD targets (`aca82fd4`) and the stated ordering (`0f353ff5`); which of them removed it was not bisected.  The ionic seed's first
iterate is still the worse start (1.06 vs the seed's own 4.79 -- one diagonalization in the Mn²⁺/O²⁻ potential), but the order is back by
iteration 3 and costs one iteration.  Not gated by a new test: it would be a ~10-minute `_Long` twin of `Γ_Shub_Pol_Smear_Anchor_Long`.


## ✅ GDM's mixed fallback used the field mixer's stale density (OpenWork §3; found and fixed 2026-10-27) -- the row as it stood

| **GDM's mixed FALLBACK step builds its Fock from the field mixer's STALE density** (2026-10-27) | when GDM's line search is exhausted (`RejectStep` below `TrustMin` -- at a small gradient the energy decrease drops under the E noise), `DirectMinStep`'s `mixedStep` builds the Fock from `itsMixer->FockDensity(*itsCD)` -- and the Kerker/Pulay mixers IGNORE the argument and return their own running field `itsIn`, which nothing updates while GDM moves D.  So the "stable degradation" jumps back to the density of the mixer's LAST mix (at a restart: the restored state).  Measured, NaF SR2 Γ (GPW + GTH), GDM resumed from a loose state (`~/Code/qchem6-runs/NaF/naf_fdprobe_{L,D}*`): ‖[F,D]‖ 1.4e-1 → 1.4e-6 in 10 iterations, then iteration 14 (XC column `shadow` = the mixer's field) jumps +2.6 mHa to −24.42781, back at the loose start (−24.42979), [F,D] 2e-1; again near 29 and 44 -- three `direct-min MIXED fallback` calls, no console message.  From a TIGHT state (probe C) the same fallbacks are small (the stale field is near the answer) and [F,D] still reaches 5e-11 | re-seat a field mixer on the CURRENT density before the fallback uses it (a `tDensityMixer` face: present the working D as the running field, drop the history; a D-mixer needs nothing), and say so on the console; then decide whether an exhausted line search at a gradient below the E-noise floor should END the stage (converged at the noise floor) rather than step at all · `src/SCFIterator/Imp/SCFIterator.C` `DirectMinStep`, `src/ChargeDensity/Internal/{Kerker,Pulay}Mixer.C` |

**Fixed 2026-10-27.**  `tDensityMixer::Reseat(const cd_t& current)` (no-op default for a D-mixer, whose `FockDensity` IS the working D;
returns whether anything was re-seated) and `tFieldMixer::ReseatField(const GField&)`: `KerkerMixer` takes the current field and
re-presents it; `PulayMixer` also drops its history and restarts priming (residuals measured about densities the run has left would
extrapolate toward a mix of stale states); `PolarizedDensityMixer` re-seats each leaf in its channel basis (one `LeafFieldsOf` helper now
shared with `Mix`) and rebuilds the (ρ,m) channel pair.  `DirectMinStep`'s `mixedStep(why)` re-seats before building the Fock and prints
`[gdm] iteration N: <reason> -> one MIXED fixed-point step from the current D (field mixer re-seated on it, history dropped)` -- always,
not only under `gdm_trace`.  UT `JointPulay.ReseatFieldMakesAFreshMixerAtTheCurrentDensity` (a re-seated Pulay / Kerker steps exactly as
a fresh mixer seeded there).  GATE, `~/Code/qchem6-runs/NaF/naf_fdprobe_D*` (NaF SR2 Γ, GPW + GTH, GDM resumed from the loose state L,
gated on minFD 1e-7 alone): before, ‖[F,D]‖ 1.4e-6 at iteration 10, then kicks at 14 / ~29 / ~44 (+2.6 mHa, back to the loose start),
NOT converged at 60; after, two announced fallbacks (iterations 14, 19) with E flat to 1e-14 relative, CONVERGED at 23 (6.1e-8),
Etot −24.4303949715 = stage A's.  Short sweep: 1099 pass, 0 of 1097 moved (no existing gate falls back mid-GDM).


## ✅ After a stage that ended on a GDM step, the live orbitals and ε were not a valid reference (OpenWork §3; found and fixed 2026-10-27) -- the row as it stood

| **⛔ After a stage that ENDS ON A GDM STEP, the live orbitals and ε are not a valid reference: χ₀ is garbage** (2026-10-27) | NiO k222 (v3 basis, U_in 3), restarted from the converged overnight state (`states/NiO_AFM2.r010.h5`, EXACT RESUME, 1 iteration): χ₀(site 0, q=Γ) = **−0.00703** /Ha with the restart's default Ladder@GDM (−0.00714 on a second run: not even reproducible), **−2.89940** when the stage's last step is a diagonalization (`accelerator Null`) -- the overnight non-restarted run gave −2.89938.  Energy, moments, response gap identical in all three.  Mechanism, in part: GDM's `OrbitalsAt` returns the geodesically ROTATED orbitals with the PREVIOUS Fock's pseudo-canonical energies attached (`itsSeo`/`itsSev`), so the wave function's (C, ε) are not eigenpairs of F[D]; the sum-over-states R0 (and any other consumer of orbitals: gaps, ACBN0's occupied set, band printouts) assumes they are.  UNEXPLAINED: why a near-zero final step costs a factor 400.  The SAVED FILE is not affected (D is rebuilt from the written C at save; a restart reads only D) | (1) explain the factor 400 (compare C†FC with diag ε per block after the GDM step); (2) end every direct-min stage with a PSEUDO-CANONICALIZATION (diagonalize F within the occupied and within the virtual space: D unchanged to the bit, ε become F's) -- or a full diagonalization, the user's call; (3) make the response REFUSE a reference whose blocks are not eigenpairs of F to a stated tolerance (loud, like pin 28's throw); gate: the restart probe's χ₀ == the diagonalizing arm's · decks/logs `~/Code/qchem6-runs/NiO/kaxis/p0_{diag,gdm,t6}*` · `src/SCFAccelerator/Internal/Imp/SCFAcceleratorGDM.C` ~302 |

**The factor 400, explained.**  Audit (`ResponseKernel.GPW_Si_k211_GDMFinishedStage_OrbitalsAreEigenpairs`, per block: C†SC−I, the
occupied-virtual block of C†FC, diag(C†FC)−ε) on Si k211: a diagonalizing stage 1e-10 everywhere; the GDM-finished stage had exact
OCCUPIED ε, a 1e-8 gradient -- and VIRTUAL ε off by up to **2.7 Ha**.  `OrbitalsAt` moved the occupied block along the geodesic, then
COMPLETED the virtuals by an SVD of the projected old virtuals: their singular values are all ~1, so the SVD returned an arbitrary
rotation and reordering of the virtual space, and `e[no+a]=itsSev[a]` labelled each virtual with another one's energy.  Harmless to
GDM (each step re-derives its energies from F); fatal to every consumer of (C, ε): R0's denominators ε_occ−ε_vir came out far too
large, so χ₀ came out too small -- 5.4× on Si (−1.348 vs −7.271), 400× on NiO (−0.00703 vs −2.8994), and not even reproducible.

**Fixed.**  (1) `SCFAcceleratorGDM.C` `OrbitalsAt`: the virtuals ride the same unitary exp(A) as the occupied block,
X_v(θ) = X_v + U(cos θ − 1)U†X_v − Y V sin θ U†X_v, so column a stays pseudo-canonical virtual a and keeps its energy to O(θ):
Si virtual ε error 2.7 Ha → 8e-9, χ₀ −7.2705593 (diagonalizing arm −7.2705592); GDM 31 → 26 iterations (its virtual basis no
longer jumps).  (2) `Response::EigenpairResidual` (max|C†FC − diag ε| over the complex blocks) and `SolidCalculation::
HubbardLinearResponse` REFUSES (Outcome, Why::NotConverged) above **1e-4 Ha** -- χ₀'s relative error ~ residual/gap, so <~1e-3 on a
0.1 Ha gap while a mislabel is refused by >1000×.  Measured residuals: Si 1e-10 (diag) / 8e-9 (GDM); every response test in the
sweep ≤ 3.9e-8; NiO k222 GDM restart **1.03e-5** (its [F,D] noise 2.4e-6) -- an initial 1e-5 bound refused that healthy state.
The end-of-stage PSEUDO-CANONICALIZATION the row proposed was NOT built: with the root cause gone the residual is O(final step),
and the refusal measures it on every response.  Gates: the Si eigenpair test; NiO restart probe
(`~/Code/qchem6-runs/NiO/kaxis/p0_gdm_fixed2.log`) χ₀ −2.8993982 / χ −1.8254405 == the diagonalizing arm (`p0_diag.log`) to the
printed digits.  The SAVED FILE was never affected (D is rebuilt from the written C at save; a restart reads only D).
Sweep: 1102 pass; moved: `GPW_NaF.Γ_Imp_eqColdStart` −8.9e-9 Ha (38 → 37 iterations) and `Γ_Imp_eqExactResume` −2e-10 Ha --
the GDM rung's trajectory, within convergence noise, judged expected.


## A CARRIED density's first iteration fed XC the FITTED ρ (OpenWork §3, 2026-10-28) -- FIXED 2026-10-29; the row as it stood
| **A CARRIED density's first iteration feeds XC the FITTED ρ, so an "EXACT RESUME" does not start at its own fixed point** (2026-10-28) | TiO₂ k222 Kerker+Pulay (Null accel, kT 5 mHa) restart from a state converged at Δρ 1e-6: iteration 1 opens at Δρ 6.2e-4 and E 1.9e-5 Ha off, XC ρ column `fitted`, then `cusp` from iteration 2; the fresh Pulay history at α 1 amplifies it (Δρ to 2e-2) and the resume takes 15 iterations.  The saved D is fine: `SCFIterator`'s `SeedRole::WorkingDensity` path keeps the D-backed density (`itsCarried`), but the mixer's first field has no raster shadow, so `PairSource` returns `Fitted` -- legal under pin 28 only for a seed WITHOUT a D.  Hits every carried density: restarts, anneal stages, ±α, the U loop | seed the mixer FROM the carried D (`tDensityMixer::Reseat`: the D becomes the running field, so iteration 1 samples ρ[D] / cusp); gate: an exact resume's iteration 1 at Δρ ≤ the saved one · `src/SCFIterator/Imp/SCFIterator.C` l.236–246 / 370 |

**Verdict.**  Not a restart-only defect: EVERY field-mixer run's first Fock (and every GDM fallback re-seat) fed XC the fitted ρ
on the singles (Becke) route, because that route reaches ρ[D] only through the field's N4 cusp correction (ρ_mix − ρ_out,
`ExactSourceOf`), which the mixers formed only inside `Mix` -- a field taken straight from a D (the seed field, `ReseatField`, the
(ρ,m) channels' first rebuild) carried none.  A restart showed it worst: the saved fixed point re-opened off itself.  FIX: such a
field is presented WITH its correction, identically zero (`PresentFromD`, `FieldMixer.C`; the polarized (ρ,m) mixer forms it against
the working channels), and the working D is seated as the first field's DM source (`SCFIterator`, after `CreateMixer`).  The
proposed `Reseat` route was not needed.  Gates: UTCalculation `SolidState.ExactResume_{Pulay,KerkerPulay}_Null_StartsAtTheSavedState`
(Si k222 polarized, Becke, Null accelerator): Kerker-Pulay resume `fitted` / Δρ 8.6e-5 / 6 iterations BEFORE, `cusp` / Δρ 7.3e-10 /
2 AFTER; TiO₂ Γ deck iteration 1 `fitted` -> `cusp`.  Sweep 1114/1114; moved 5, all Kerker runs whose iteration 1 changed:
`GPW_NaF.Γ_Becke_Imp_eqUni` +2.9e-8 (12 -> 10 iterations), `GPW_NaF.Γ_Imp_Anchor` +3.7e-9, `GPW_Si.Γ_U_Imp_Pol_Kerker_eqUnpol`
+8e-10, `GPW_NaF.Γ_Imp_eqExactResume` +3e-10, `GPW_Si.Γ_U_Kerker_Pulay_Cplx_LinearResponseUIsAFixedPoint` (67 -> 66) -- the SCF
path, within convergence; banked `~/Code/qchem6-runs/anchors/firstfield_short.log`.

## ✅ An IMPOSED Shubnikov group did not hold the Mn0 ↔ Mn1 spin flip (OpenWork §3, 2026-10-28) -- FIXED 2026-10-29; the row as it stood

| **An IMPOSED Shubnikov group does not hold the Mn0 ↔ Mn1 spin flip: β-MnO₂ sites drift apart under imposition** (2026-10-28) | `~/Code/qchem6-runs/MnO2/uscan/control_U1.log` (A1AFM, 16 ops = 8 spatial + 8 spin-flip imposed, U on O p Γ2 = 1 eV, Pulay+Kerker 0.45, kT 1e-3): the [+U] Mn d occupations are site-equal to 1e-4 for the first iterations, then the two Mn sites' charges differ by up to 0.1 e and moments by 0.43 (+3.65 / −3.40 at iteration 300); U = 0.5, 2 eV and the p5f3_Od basis likewise, and converged U = 0 passes through 1e-4.  An imposed group should hold that to roundoff on every iterate.  Suspect: the G-space mixed density (the m channel, `ρ_mix` feeding XC and Hartree) or the [+U] occupations from D_out are not symmetrised under the spin-flip ops, so a near-soft ferrimagnetic mode grows | find the first iterate with a nonzero site asymmetry and which object (ρ̃ mixed, D_in, D_out, W_U) breaks it first; then rerun the uscan small-U leg · `Records/HubbardUHistory.md` 2026-10-28 |

**Diagnosis and fix (2026-10-29, `3b2a163a`).**  A 60-iteration trace of `uscan/control_U1` on a local build printing the [+U]
occupations to 12 digits (`~/Code/qchem6-runs/MnO2/uscan/leak/trace_U1.log`): at iteration 1 the FLIP-partner residual
(n(Mn0,↑) − n(Mn1,↓), n(O2,↑) − n(O3,↓)) is already 4e-9 while the σ=None partners (O2 ↔ O5, same spin) sit at 1e-11; it then grows
1e-8 (it 10) → 1e-6 (27) → 6e-2 (56), and the σ=None residual follows late (1e-11 → 1e-5) through the unprojected +U occupations.
SEED: the multigrid's coarse levels 15³ and 5³ (odd N) cannot hold τ = (½,½,½), which every Mn0 ↔ Mn1 flip op carries, while all
eight σ=None ops have τ = 0.  AMPLIFIER: by design (`BasisSet/Lattice/Imp/BasisSet.C`, the 2026-08-11 MnO run-37 note) only the XC
engine's (ρ,m) star-average imposed the flip ops; every per-channel consumer (Hartree, the mixer, the +U occupations) got the σ=None
subgroup -- "a PARTIAL projector is legal".  It is not, when the unprojected direction is SCF-unstable: intermediate U on O p_z
softens A1AFM toward the ferrimagnetic state (11.7 mHa below it at U = 0), so the seed grew.  FIX: `tBasisSet::ProjectSpinPair`
-- the GPW basis builds M_g on the Γ block's AOs (BuildOperationRep's shell permutation × angular rep, image centre matched modulo
the lattice) and `tCompositeWF` projects each block's (D↑, D↓) pair, D_s ← |G|⁻¹ Σ_g M_g D_{σ_g(s)} M_gᵀ, before building the
density, so ρ, m, the mixer history and the +U occupations are all imposed at once.  Re-traced: every flip and σ=None residual is
EXACTLY 0 over 60 iterations.  Gates: `UTLattice_BS ShubnikovPair.*` (two Mn bcc AFM, spherical d: the projected pair obeys
ρ↑(r) = ρ↓(r + a(½,½,½)) and a σ=None 4-fold pointwise; idempotent; charge conserved; a free run untouched).  Multi-k magnetic runs
keep the partial projection.  The leak was NOT why U = 0.5–2 eV fail to converge: with it fixed, Kerker+Pulay still cycles at
U = 1 eV (reaches −93.3663 at Δρ 4.5e-4, then a smooth ~10-iteration runaway, 0.1 Ha UP) -- a mixer problem, `HubbardUHistory.md`
2026-10-29.


## An EXACT RESUME of a field-mixer state walked away (β-MnO₂ A1AFM r015, U = 0; reported 2026-10-29) -- FIXED 2026-10-29
Probe `~/Code/qchem6-runs/MnO2/uscan/leak/resume_U0.json` (Kerker/Pulay, Null accel, kT 1e-3, imposed A1AFM): iteration 1 A −93.3798733
(saved −93.3837082), Δρ 9.8e-3, then −93.130 after 3 iterations.  Ruled out: the restore (E[D_saved] = −93.3809516 == the saved run's
E(internal); the 2.76 mHa difference to the saved A is its −TS) and the Shubnikov pair projection (the saved pair is symmetric; projecting
it changes nothing).  TWO causes, both in the restart's first steps: (1) a carried density was never the working density -- the
iteration-0 fill diagonalized F[D_saved] and THAT seeded the mixer, so the first mixed iterate sat two undamped Fock steps from the saved
state (a 6.4e-6 residual -> 1e-2 on this soft magnetic system); (2) the fresh mixer PRIMED with plain Kerker (pulayStart 5) AT the fixed
point and walked 0.29 Ha away before Pulay brought it back (23 iterations).  FIX: `SeedRole::ExactResume` (a restore with no WARM
difference; `SolidCalculation::Restart` passes it): the carried D IS the first working density; and an exact resume engages Pulay from
iteration 1 (`tSCFIterator::Iterate`, announced on the console).  r015: iteration 1 A −93.3837059 (2.3 μHa off), converged in 4
iterations to 1.3e-8.  NOT met, and cannot be: "iteration 1 at Δρ <= the saved state's" -- the saved D is the last OUTPUT density, one
residual from the fixed point, so its first Fock measures J·δ (2.4e-4 here, ~40x the saved 6.4e-6); the energy holds.  The Pulay
history is still not saved (a WARM restart's old residuals extrapolate onto the old fixed point; an exact resume rebuilds it in 2
steps).  Gates: UTCalculation `SolidState.ExactResume_{Pulay,KerkerPulay}_Null_StartsAtTheSavedState` (+ the immediate-Pulay line).
Sweep 1119/1119; moved vs `firstfield_short`: the restart tests (fewer iterations) and four Shubnikov box tests that move identically
on the 06260200 build without this change (the merge's, e.g. `GPW_Na2Box.Γ_Becke_Shub_Pol_OrderLostThrows` 105 -> 2835 iterations).
Banked `~/Code/qchem6-runs/anchors/exactresume_short.log`.  The saved state's own convergence belongs in the restart line: OpenWork row
"A restart's fingerprint is incomplete", item (4).


## [F,D] has no single home (OpenWork §3, 2026-10-28) -- DONE 2026-10-29; the row as it stood
| **[F,D] has no single home: the Null accelerator computes none, and DIIS and GDM each compute their own and COMBINE them differently** (2026-10-28) | (1) `SCFAcceleratorNull::GetError()` returns 0, so `FD < MinFD` always passes and Δρ alone decides convergence on every Kerker/Pulay run (the NiO / SrVO₃ / TiO₂ campaign decks); the trace's threshold cell still prints the default `(1e-05)` when `minFD` is unset, reading as a live criterion.  (2) Two copies of [F′,D′]: `tSCFIrrepAcceleratorDIIS::UseFD` and `tSCFIrrepAcceleratorGDM::UseFD`, same formula -- but the managers combine the irreps differently: DIIS √Σ‖E_k‖², GDM max_k ‖E_k‖.  So `minFD` is a different gate depending on the active rung, the Ladder's column jumps at the DIIS→GDM hand-off, and on N k-blocks DIIS's number is up to √N larger.  One place is EASY (user wanted it, 2026-10-28): every irrep accelerator, Null included, is already handed (F, D′) through `UseFD` | one free function `OrbitalGradient(F′, D′)` in `qchem.SCFAccelerator` used by all three `UseFD`s, and ONE irrep combination on the manager base: **max_k ‖E_k‖** (ruled by the user 2026-10-28: a convergence metric is judged on its WORST irrep, for any metric -- not for k-mesh independence, which a 1/N_k would give √Σ as well; DIIS's √Σ goes); Null keeps its irreps and reports it; then the `----` / `(n/a)` special cases in `SCFIterator.C` (l.779, 917) go away.  SCOPE (user 2026-10-28): one CONSISTENT treatment for every convergence metric, not just [F,D] -- the per-irrep ones ([F,D]; Δρ, today a whole-cell ∫|ρ_out−ρ_in|, measured per block from ΔD) are GATED on the worst irrep; the whole-cell scalars (ΔE/E, ρ_lost/N) have no per-irrep piece and get one normalization/threshold convention instead.  Display: the max; an RMS beside it only if it earns its column (each trace column must earn its width -- an error-entropy column was considered and declined as unreadable for most users).  Expect GDM-run iteration counts to move (the gate changes) -- anchordiff the sweep.  Then the RESPONSE-REFERENCE gate (today `kResponseReferenceMinΔρ` 1e-9 in `Deck.C`, refused for littleGroupK, a `--check` note otherwise; user 2026-10-28) becomes the worst irrep's ‖[F,D]‖ -- the orbital residual the symmetry measurement and R0 actually need, with no quadrature in it · `src/SCFAccelerator/Internal/Imp/SCFAccelerator{DIIS,GDM,Null}.C` |

**Verdict.**  One gradient (`OrbitalGradient` / `GradientNorm` in `qchem.SCFAccelerator`, used by the DIIS, GDM and Null `UseFD`s) and ONE
irrep combination, the WORST irrep (`WorstIrrep`; DIIS's √Σ gone, GDM already max).  The Null accelerator measures and reports its [F,D]
(its blocks register with the manager, as DIIS's do); no Null special case is left in the iterator, and its runs gate on `MinFD` like
any other (user: the real fix, no carve-out).  WHY IT MATTERED: `LinearMixer::Adapt` sets its step from [F,D] -- on a Null run it read 0, so
alpha grew x1.5 at iteration 1 (clamped to 1.0) and never moved again; the "coin-flip" `GPW_Na2Box.Γ_Becke_Shub_Pol_OrderLostThrows` was
an undamped symmetric 2-cycle that roundoff asymmetry used to break and the exact Shubnikov pair projection (3b2a163a) no longer did
(2835 iterations; now 210, single alpha, and every alpha of its old sweep converges in 208-211).  KNOCK-ONS: the atom DIIS engage gate
rescaled Z²·0.1/32 -> Z²·0.08/32 (the [F,D] unit changed; Kr Libxc went chaotic unrescaled); Δ[F,D] RETIRED as a default gate (user:
it is a stagnation measure, 1e-7 silently demanded [F,D] ~ 1e-7 and overrode MinFD); default NMaxIter 20 -> 100.  And the ruling "an SCF
test fails if it hits NMaxIter" (user), enforced at the main level (`qchem.SCFCap` + `BoundedSCF`; CLAUDE.md): 54 offenders found, 46
fixed or honestly bounded, 8 open (the row above).


## Eight SCF tests failed the cap guard (OpenWork §3, 2026-10-29) -- FIXED 2026-10-29; the row as it stood
| **Eight SCF tests fail the cap guard: they never converged** (2026-10-29; the guard `qchem.SCFCap` found 54, the rest fixed or honestly bounded) | `ValenceBasisGen.{Fluorine_q7, FluorineSeedDensityAnionIsDiffuse, AssembleValenceLowqFile}` (ONE F⁻ pseudo-atom SCF: [F,D] stalls at 9e-3, Δρ 3e-4); `OSi_PP_U.MultiSpeciesRouting` ([F,D] 2.1, diverging); `M_DFT.OxygenTripletBelowSinglet` (Δρ ~0.13, open-shell π*²); `P/A_PG_DFT.Energy/Z5` (B, Δρ 0.17, open 2p¹); `ResponsePolarizability.GPW_Si_U2_FrozenChi_eqFiniteDifferenceLRT` (±α SCFs diverge: 140 -> 264 iterations, 3 mHa); `f_U/A_HF_dfPin.SelfPin/BSpline_Z92` (converges 1.4e-8 from a 1e-8 pin its own gates cannot resolve).  All "passed" before by measuring an unconverged iterate | work each to a converged fixed point (the next session step); the U pin: tighten its gates until its energy is a fixed point, then re-judge the pin (pin 10) · this row, `CLAUDE.md` (the cap rule) |

**Verdict, one cause each -- none was the SCF code being wrong, each was a test (or recipe) asking for something its run could not deliver:**
- **U self-pin** (`A_HF_dfPin`): a 1e-8 pin under gates ([F,D] < Z·1e-5) that only resolve ~1e-8.  Recipe -> [F,D] < Z·1e-9, Δρ/N < Z·1e-8:
  every one of the nine cases sits on its fixed point and **every pin stands as written** (worst 4.7e-9, Eu; U 1.6e-9).  No re-pin.
- **OSi +U**: a closed-shell SINGLET for two open-shell atoms (O 2p⁴ ³P, Si 3p² ³P) at R = 20 bohr -> the quintet; 13 iterations.
- **O₂ singlet / B atom**: an integer determinant over an exactly DEGENERATE partly filled level (π*ˣ/π*ʸ; B 2p¹) flips every
  iteration -> smearing kT 1e-4 (equal fractions at any kT for a degenerate level; NIST's spherical atom).  Needed the
  converge-once `Calculation(st, opts, SCFParams, acc)` constructor (CleanCode D-CALC-DOUBLE-SCF, done for these callers): the old
  constructor ran its own SCF on DEFAULT params before the test's recipe could apply.
- **F⁻ pseudo-atom** (3 ValenceBasisGen tests): the pseudo-atom Hamiltonian is FITTED, so [F,D] floors (3e-5) while E is flat to 1e-9;
  the generator now gates its validating SCFs on the ENERGY (ΔE/E 1e-10), and a recipe can name its accelerator -- F⁻ (closed shell,
  2p unbound in the window, ε +0.07) runs GDM, where DIIS jittered 5e-6 Ha forever.
- **Si frozen-χ FD**: the ±α restarts run linear D-mixing on the Null accelerator; with its [F,D] now real, `LinearMixer::Adapt`'s
  ×0.8 / ×1.5-with-a-clamp rule returned to EXACTLY α = 1.0 and the run sat on a period-3 limit cycle.  Two fixes: (1) the user's --
  the shrink/grow ratio is IRRATIONAL (grow ×φ, and a step that would cross the ceiling closes only 1/φ² of the gap, so α never
  repeats); (2) `SCFParams::MaxRelaxRo`, the CEILING of the adaptive step, which the facade's restart recipe caps at 0.3 beside the
  start (CLAUDE.md's restart rule -- capping only the start let it grow back to 1.0).  Deck key `maxRelaxRo`.  Measured and rejected:
  a ceiling at the last retracted α (43 atom/molecule failures); √2 growth with a 1/φ approach (two atoms too slow).
Sweep (cap guard on) 1119/1119; no energy moved by more than 1e-8 except the FD test returning to its pre-change value (264 -> 160
iterations); iteration counts moved on PW_Si/NaF/CsI anchors, GPW_Al anneal and the Na₂ box (the new adaptive step).  Banked
`~/Code/qchem6-runs/anchors/capguard_short.log`.

## C0 tracker sweep (2026-10-29): closed rows moved verbatim from `doc/OpenWork.md`

Each row as it stood on main `5143eda7`.  Open REMAINDERs became new OpenWork rows or are owned elsewhere (see the stub at the end of OpenWork §3).

| row | what | record |
|---|---|---|
| ✅ Response: REPORT orbital-resolved channels + inter-site V_IJ | DONE 2026-10-21: `hubbardLinearResponse` `"resolve": "slot"|"eigen"` (channels = the +U term's U slots / occupation eigen-orbitals inside them, with compositions), U printed full / 1×1; V_IJ was already printed (`a18ef3dd`).  REMAINDER: the β-MnO₂ matched-QE oracle (HubbardUPlan S2); compositions are on GLOBAL axes (no local-octahedron frame); a resolved U is reported, not fed to `hubbardLoop` (`Uirrep`) | `Records/OpenWork_History5.md`, `doc/HubbardUPlan.md` S2/S6 |
| ✅ +U projector independent of the orbital basis | DONE 2026-10-25 (HubbardProjectorPlan increments 1–5; plan retired verbatim to `Records/HubbardUHistory.md`): the pseudo-atomic projector is the DEFAULT, `siteShells` names CP2K's LOWDIN, `radial`/`atomicRadial` retired; TiO₂ vs hp.x U(Ti) +4.2 % → +2.3 %, occupations = QE's.  REMAINDER: CleanCode D-RK-ONCE, D-CONTRACTED-SHELL; the +U campaign re-runs are §3 ORDER step (3) | `Records/OpenWork_History5.md` |
| **PW-3** ✅ 2026-10-25 → `Records/HubbardUHistory.md` "THE PLANE-WAVE VERDICT" | remainder: E_U +2 % vs QE, plausibly our TRUE set overlap O vs QE's represented B†B (opt-in B†B would settle it) | · `src/BasisSet/PlaneWave/Imp/PlaneWave_IBS.C` |
| ✅ LibXC-polarized | DONE 2026-10-21: XC_POLARIZED face (exchange ids by spin scaling); polarized N LibXC ≡ DiracVWN to 4 µHa | see `Records/OpenWork_History5.md` |
| ✅ GDM on UNPOLARIZED runs | DONE 2026-10-01: capacity g read off D′ (Tr D′²/Tr D′), nocc=N/g; gradient/model step need no g (ratio invariant). Still open: DIIS→GDM ladder restart on unpolarized *solids* (GPW) not re-measured | see `Records/OpenWork_History5.md` |
| ✅ MnO accuracy — name the operator | DONE 2026-10-23: the −99.7/−37 mHa VA offsets were TWO image-list defects of one class (pin 29): the short-range local-PP operator images (`BuildOpTerms`, −61/−97 mHa AFM/FM + the whole −37 mHa selective bias) and the Ewald real-space images (`EwaldEnergy`, −47.24 mHa).  VA now **+0.16 / +0.18 mHa** from CP2K (AFM / FM), Δ(AFM−FM) +1.43 vs +1.45, +U dE / E_U +0.11 / +0.009 mHa.  REMAINDER: the expanded a = 13 cell is −6.9 mHa off (CP2K capped at 200 steps there; an artificial ionic-metallic state); every MnO/NiO/oxide CAMPAIGN density, χ₀ and U carried the V_short defect -- re-run them (the Ewald fix shifts total energies only) | `Records/OpenWork_History5.md` |
| ✅ N4 — cusp-deficit XC feed | DONE 2026-10-22: wired on Kerker AND Kerker-preconditioned Pulay, both spin coordinates, and the DEFAULT (`SCFParams::XCCuspDeficit` = true, pin 28); the pair (raster) XC route serves it with its raw shadow and refuses it on the BALL fallback.  Moved anchors re-judged against their oracles, none changed verdict (largest: MnO +U E_U −0.37 mHa, 22.6 mHa from CP2K).  REMAINDER: (b) is the deficit iteration-static -- not measured; lever B (one gather per spin) is now unblocked by it | `Records/OpenWork_History5.md` |
| ✅ Ladder restart starts on the DIIS+Kerker rung | DONE 2026-10-21: `Restart` enters the Ladder at its GDM rung (`ladderStartOnGDM`); NaF exact resume 9→2, coarse→fine 12→2; smeared restarts retreat to DIIS.  REMAINDER: a restart whose density moved more (geometry, U) is unmeasured | `Records/OpenWork_History5.md` |
| ✅ **IonicSAD targets are per SPECIES, not per SITE** — DONE 2026-10-26 | `IonicSADTargets` returns one target per ATOM; `MagneticDecoration` and `SeedCD`/`PolarizedSeedCD` read them site by site (a radial class per (Z, target, flip); the G assembly sweeps one sub-cell per class rank, so a single-valence cell keeps today's calls).  Sweep: **0 of 1087 tests moved** (anchordiff 1e-10, iterations included).  Audit of every library material: ONLY **LiMn₂O₄_spinel** changes (Mn 3,3,4,4 = 2 Mn⁴⁺ + 2 Mn³⁺; was 4 for all, 2 e heavy) — its 4 decks (+U 0/2/4, gate1 probe) re-run on a charge-ordered seed.  REMAINDER: the tie-break puts the two charge states on SYMMETRY-EQUIVALENT 16d sites by atom index — a chosen charge order, not a derived one; state it like `siteSpins` if the spinel campaign needs a specific one | `Records/OpenWork_History5.md` "✅ IonicSAD targets are per SPECIES" · `src/ChargeDensity/Imp/{Seed,SeedCD}.C` |
| ✅ **The magnetic decoration is DERIVED FROM THE SEED** — +U half DONE 2026-10-26 | a polarized run with a Hubbard manifold now THROWS without `siteSpins` (`RequireStatedMagneticOrdering`: facade + `deck::Resolve`, so `scripts/vet-decks` and a revision-less refusal); the seed-derived path for the +U site groups is retired.  The 36 decks state theirs; **no recorded number moves** (all 36 ran IonicSAD, whose derivation was measured per structure; every difference from it is a uniform decoration, whose σ=None site stabiliser is the grey one, on unimposed decks).  REMAINDER: an IMPOSED polarized run WITHOUT +U still derives its decoration from the seed (the MnO SAD ferrimagnet of the original row is that path) — extend the throw to it, judging the integration tests that rely on it | `Records/OpenWork_History5.md` "✅ The magnetic decoration is DERIVED FROM THE SEED" · `src/Calculation/Imp/SolidCalculation.C` |
| ✅ **The polarized IonicSAD seed lost its spin** — RESOLVED by re-measure 2026-10-27 | on today's code the true ionic seed (Mn²⁺ ×2 + O²⁻ ×2, Shubnikov 24-op, SR Γ) keeps AFM-II: seed 4.79, iterate 1 moment 1.06, 15 iterations to −61.3032807795 (neutral SAD: 14, same energy to 1e-10).  History: `Records/OpenWork_History5.md` |
| ✅ **`xcMesh` knobs were DROPPED SILENTLY when `cellKind` is Auto** — DONE 2026-10-26 | Auto picks the KIND and its calibrated recipe, so a recipe field set beside it now THROWS naming the field (`RequireNoRecipeUnderAuto`, both `ResolveXCMesh` overloads; deck `Resolve` runs it, so `--check` refuses the deck).  History: `Records/OpenWork_History5.md` |
| ✅ **Two shells of DIFFERENT l sharing one exponent on one atom are MERGED -- silently** — orbital half DONE 2026-10-26 | `ReadShells` (`Point/Reader.C`), the ONE copy of the reading loop the three readers (PG_Cart, PG_Spherical, PG_LibCint) each carried: `ShellMerge::KeepEachL` for orbital bases (a duplicate = same radial AND same l-set), `LegacyMerge` (bit-identical) for the density-fit bases.  Bit NiO's step-3 basis scan the same day (Ni p 0.30 beside the Ni d window at 0.30: +2 functions, not +12).  0 of 1092 tests moved.  REMAINDER: the fit bases' merge (the inverted condition; Si₂ size-consistency 0.0026 → 0.024 Ha if flipped) -- every shared-exponent pair in the shipped files is in a FIT file (A1/A2/cd/x); `dzvp_test.bsd` Be s/p is the one orbital one | `Records/OpenWork_History5.md` · `src/BasisSet/Gaussian/Point/Reader.C` |
| ✅ A carried density is re-filled at kT = 0 | DONE 2026-10-21 (anchor batch item 1): a carried seed (`SeedRole::WorkingDensity`: Restart, BuildStage) is refilled under the RUN's policy when it is not the default (kT > 0 or MOM); FD stages take a restart recipe (linear relax ≤ 0.3, Ladder at GDM at kT = 0) | `Records/OpenWork_History5.md` |
| ✅ l=4 (g) shells in a lattice basis | DONE 2026-10-21: `SphericalShell(4)` was EMPTY in Release; general solid-harmonic generator, MnD g ≡ libcint; TiO₂ + Ti g now vets, builds +U, converges.  REMAINDER: the χ₀/U effect of Ti g on the b6 basis (b-series bases were scratch; rebuild b6 + Ti g 1.2) to finish TiO₂'s l-convergence | `Records/OpenWork_History5.md`, `Records/HubbardUHistory.md` §"TiO₂ ortho-atomic at Γ" |
| ✅ **After a stage that ended on a GDM step, the live orbitals and ε were not a valid reference** — FIXED 2026-10-27 | GDM's `OrbitalsAt` completed the virtuals by an SVD that scrambled them, then labelled each with another virtual's energy (2.7 Ha off on Si k211): χ₀ 5× (Si) / 400× (NiO) too small after any GDM-finished stage, restarts included.  The virtuals now ride the same geodesic; the response measures the reference's eigenpair residual and REFUSES above 1e-4 Ha.  NiO GDM restart: χ₀ −0.00703 → −2.8993982 (= the diagonalizing arm).  REMAINDER: re-judge any χ/U/gap/ACBN0 number produced straight after a GDM-finished stage before today (the NiO overnight run did not end on GDM).  History: `Records/OpenWork_History5.md` |
| ✅ **GDM's mixed fallback built its Fock from the field mixer's STALE density** — FIXED 2026-10-27 | `tDensityMixer::Reseat` (Kerker, Pulay, the polarized pair: the current D becomes the running field, history dropped); `DirectMinStep`'s fallback re-seats first and says so on the console.  NaF GDM from a loose state: 60 iterations unconverged with three +mHa kicks → 23 iterations to ‖[F,D]‖ 6e-8.  REMAINDER: whether a line search exhausted below the E-noise floor should END the stage instead of stepping (design, user's call) · history `Records/OpenWork_History5.md` |
| ✅ **Pulay without Kerker mixes D** — DONE 2026-10-26 | `PulayDMixer`: the history on density MATRICES (`tMixableDensity::Axpy` + `MakeCopy` + `Dot`), chosen by `Mixing::Pulay` at `KerkerG0` = 0 for any run; V_xc sees ρ[D_mix] -- O₂ box −30.7101817 with `XC ρ = DM` every iteration (`GPW_O2Box.Γ_Imp_M3_Pulay_Anchor`).  Pin 28 is now a THROW (`RequirePin28`), gated by `GPW_Si.Γ_Becke_Imp_Kerker_FitXC_Pin28Throws` | `Records/OpenWork_History5.md` |
| ✅ **The DEFAULT mixer: Pulay on D** (was "Kerker/Pulay as the DEFAULT") — DONE 2026-10-26 | user 2026-10-26: Pulay on D, not Kerker/Pulay (the Kerker pair left Si Γ +U diverging, the U loop unconverged and the vacuum boxes 20–35× slower per iteration).  `Auto`: seeded or CARRIED stage → Null + Pulay on D (α 0.45, depth 8, start 5); RESTORED stage (Restart) → Ladder@GDM at kT = 0 / DIIS smeared, linear capped at 0.3.  Sweep vs 6833216b: short tier 554 → 536 s, every blocker of 2026-10-22 gone, anchors judged (Si Γ cluster −5.6e-6 = a CORRECTION to the tight fixed point −7.1150678444; k222 gate slop either side of −7.7784728).  REMAINDER: molecules' `Auto` stays linear (D-Pulay is available to them by request); Kerker is a stated choice | `Records/OpenWork_History5.md` |
| ✅ A Γ supercell breaks its OWN translation symmetry (~2e-4) | DONE 2026-10-23: it was the V_short operator-image defect (pin 29) -- the Si 2×1×1 image sites now agree to the printed digits (U sites 1/3 2.079605 / 2.079605 eV, were 6.6e-4 apart), χ₀ q-mesh vs supercell 1.6e-4 → 9.3e-6; gate tightened 5e-4 → 5e-5 (U 1e-3 → 3e-4 eV) | `Records/OpenWork_History5.md` |
| ✅ valgen cannot mint a fully-stripped ion | DONE 2026-10-21: unset is −1, 0 is refused loudly (no SeedCD entry needed) | see `Records/OpenWork_History5.md` |
| ✅ **The cusp-deficit guard refused an EXACT-fit basis** — DONE 2026-10-26 | the guard asks the fit basis `G_OrbitalPairBall::HoldsEveryOrbitalPair()` (plane waves at the ≥ 4 Ecut ball); the PW-1 smoke deck converges with the default `SCFParams`.  History: `Records/OpenWork_History5.md` |
| ✅ An IMPOSED Shubnikov group did not hold the Mn0 ↔ Mn1 spin flip -- FIXED 2026-10-29 (`3b2a163a`, history: `doc/Records/OpenWork_History5.md`, end) | -- |
| ✅ [F,D] has no single home -- DONE 2026-10-29 (history: `doc/Records/OpenWork_History5.md`, end) | -- |
| ✅ Eight SCF tests failed the cap guard -- all FIXED 2026-10-29 (history: `doc/Records/OpenWork_History5.md`, end) | -- |
| ✅ A carried density's first iteration fed XC the FITTED ρ -- FIXED 2026-10-29 (history: `doc/Records/OpenWork_History5.md`, end) | -- |

Also moved (relocated, not closed): "Second oracle" is a RULE (CLAUDE.md's oracle table), not a feature row; "Seed library keyed by `q`" is folded into `doc/CleanCode.md` D-STRUCTDATA step 2 -- its scoping text is kept here:

| row | what | record |
|---|---|---|
| **Second oracle** (QE → ABINIT/VASP all built) | TRIGGERED ONLY by a question one oracle cannot answer (today: MnO −99.7 mHa below) | `Records/ParallelAndOraclePlan.md` Phase 4; also CP2K's 32-atom MnO supercell for the §7b OMP caveat |
| **Seed library must be keyed by the PP variant `q`** | every `atomic_*_densities.json` entry already carries `q`; the lookup does not take it, so a q3 run cannot ASK for the q3 seed -- today an ambiguous (Z,functional,Nelec) only THROWS (neutral since 9f926e37, explicit `Nval` since 5ddc6990).  A throw stops a wrong pick; it does not let the caller pick the right one.  Scoped 2026-10-02, NOT started (user: make it an OpenWork item): the seed code sees only a `Structure`, which has no `q`, so it is a plumbing change, ~9 sites: `AtomicDensity` Get/Has × {Density, SpinPair} gain a trailing `int q=-1` (filter entries to that `q`; unique neutral is then `Nelec==q`); `IonicSADTargets`, `MagneticDecoration`, `MakeSeedDensity<T>` (+2 explicit instantiations), `SeedCD`/`PolarizedSeedCD` ctors gain a `qByZ` map (default empty = today's behaviour); the facade (`SolidCalculation.C`, 3 call sites) builds it from `SolidCalcOptions::species`; `SCFIterator.C:151` passes none.  ⚠ a species whose `q` has NO library entry then stops silently using another variant's seed (HasAtomicDensity false → the existing neutral-amplitude fallback or a throw): expect the sweep to flag any test whose `species` q disagrees with the library's | WHO supplies `q` is the same question as `doc/CleanCode.md` D-STRUCTDATA step 2 (`pseudopotentials.json`) and `OOD-SOLID-Cleanup.md` V-CALCNET -- build it so the `qByZ` map is what step 2's PP set hands over, then do the plumbing once; fold D-BASIS-PP in · `src/ChargeDensity/Imp/{AtomicDensity,Seed,SeedCD}.C` |


## ✅ `u_bands` after a GDM stage: the virtuals carried ~0 slot weight (OpenWork §3, 2026-10-24) -- CLOSED 2026-10-29 by re-measure (C1 B0)
| **`u_bands` after a GDM stage: virtual bands carry ~0 weight on every +U slot** (2026-10-24) | `m0_imp_Op018_PA.log` (stage 2 GDM, kT 0): the virtual levels' ENERGIES match the smeared run's (LUMO→+1.92→+4.14 eV) but every virtual's slot weights sum to ≲0.01 (the stage-1 run: LUMO Mn d 0.65 / O p 0.24 / O s 0.08).  Occupied bands are fine.  So after GDM the virtual orbitals' coefficients do not belong to their eigenvalues (stale, or not in the AO frame) -- a diagnostic reading them is wrong, and so would be anything else that reads GDM's virtuals (a response, a band plot) | **FIRST (C0 2026-10-29): very likely the GDM-virtuals defect FIXED in `7fb46357` -- re-run `m0_imp_Op018_PA` stage 2 and close the row if the virtuals now carry slot weight.**  Then: check what GDM leaves in the virtual block's coefficients vs its eigenvalues (`tSCFIrrepAcceleratorGDM`), then make the virtuals canonical at the end of a GDM stage · `src/Calculation/Imp/SolidCalculation.C` `ReportBandSlotWeights` |

**Verdict (2026-10-29, lane A C1 B0): fixed by `7fb46357`** (GDM's virtuals ride the same geodesic as the occupied block, History5
"After a stage that ended on a GDM step").  Re-measured on lane-a (`c7d2a939` binary): `m0_imp_Op018_PA` re-run cold (both stages,
`~/Code/qchem6-runs/MnO2/basis_scan/m0_imp_Op018_PA_b0recheck.{json,log}`, −93.33526355, order SURVIVED, Mn ±3.412), then its GDM stage
alone restarted from that state with `QCHEM_DIAGNOSTICS=u_bands` (`m0_imp_Op018_PA_b0gdm.{json,log}`, 7 GDM iterations, ends on a GDM
step): the LUMO is Mn d Γ0 0.651 / O p Γ0 0.243 / O s 0.084, LUMO+1 Mn d 0.53 / O p 0.46, the next ones 0.86 / 0.88 / 0.75 on Mn d --
the stage-1 (smeared, diagonalizing) characters the row quoted, energies unchanged (LUMO→+1.92→+4.14 eV).  Seen on the way, for the
panel: that GDM restart stage is the linear crawl ([F,D] 1.40e-3 → 6.29e-4 in 6 steps, ~14 %/step) stopped by its ΔE/E gate (OpenWork
"GDM crawls…", the open-gap witness).

## ✅ GDM false-converges on a carried stage whose Hamiltonian CHANGED (OpenWork §3, 2026-10-26) -- CLOSED 2026-10-29 by re-measure (C1 B1)

VERDICT: the C1 B1 panel case #6, `GPW_Si.Γ_U_Ladder_LinearResponseUIsAFixedPoint_Panel` (the row's own setup: the Si +U
linear-response loop under an EXPLICIT `Ladder`), no longer false-converges: the loop runs **outer = 3, CONVERGED, U_SC
1.2399 eV** -- the DIIS route's value -- with the carried stages at 11 and 10 iterations (the cold first stage 79).  The row's
symptom was 12 outer steps NOT converged with U never moving the state.  Consistent with 1e0b2069 (2026-10-29: the default gate
carries [F,D] = MinFD, which is the row's own proposed fix, "gate a GDM stage on its GRADIENT"); NOT bisected.  The case stays on
the panel, GREEN, budget 125 (100 measured); log `~/Code/qchem6-runs/anchors/panel-07af0909-lane-a.log`.

The row as it stood:

| **GDM false-converges on a carried stage whose Hamiltonian CHANGED** (2026-10-26) | D-MINDRHO's Δρ = ∫|ρ_out−ρ_in| measures a DIRECT MINIMISER's own step, not its distance to the fixed point: a U-loop outer stage on Ladder@GDM (`GPW_Si.Γ_U_Kerker_Pulay_Cplx_LinearResponseUIsAFixedPoint` under the Auto pair) starts at [F,D] 4.6e-7 (Si p λ = ½: the new U's potential is small), GDM's preconditioned steps decay ~0.7×/iteration and the Δρ < 1e-7 gate passes in 2–10 iterations with Ekin/Een/Eee/Exc unchanged to 1e-10 -- U never moves the state, the loop runs 12 outer steps NOT converged (DIIS stages: 3 outer, U_SC 1.2399).  MITIGATED 2026-10-26: the `Auto` policy puts GDM only on a RESTORED stage (same Hamiltonian); an EXPLICIT Ladder on a carried stage still has it | gate a GDM stage on its GRADIENT ([F,D]) or on the aufbau density of F[ρ_in] rather than on its step; meanwhile the Auto pair puts GDM only on a true RESTART (same Hamiltonian) · `src/SCFIterator/Imp/SCFIterator.C`, `src/SCFAccelerator/` |

## Closed 2026-10-30 (lane A, B2 R2.5): the imposed no-+U decoration

Verdict: `RequireStatedMagneticOrdering` refuses an imposed polarized run without `siteSpins`; the seed derivation in `SolidCalculation::BuildBasis` is deleted; the 10 short-tier tests that derived now state the same values (`doc/SCFRobustnessPlan.md` "B2 as built").  The row, verbatim:

| **An IMPOSED polarized run WITHOUT +U still derives its magnetic decoration from the seed** (remainder of the closed "The magnetic decoration is DERIVED FROM THE SEED", 2026-10-26) | the +U path throws without `siteSpins`; the no-+U imposed path still derives it (the MnO SAD ferrimagnet of the original row) | extend `RequireStatedMagneticOrdering` to it, judging the integration tests that rely on it · `src/Calculation/Imp/SolidCalculation.C` |

## Closed 2026-10-30 (lane A, B2): the serial long tier timeout

Verdict: user ruling 2026-10-30 -- the routine long tier is `ctest -L long -LE panel` (default timeout); the panel runs on demand and its `_Panel_Long` passes carry TIMEOUT 14400 (root `CMakeLists.txt`).  The row, verbatim:

| **The serial long tier exceeds the ctest timeout** (lane A, 2026-10-30) | `GPW_MnO2.Γ_U_Shub_Pol_Smear_Kerker_Converges_Panel_Long` TIMED OUT at 7200 s serial (4268 s at 4 threads; its U2eV twin passed serial in 6410 s) -- so the serial long baseline the campaign now compares against cannot be green | raise that test's TIMEOUT (or the panel tier's) to ~3 h, or let the long tier run threaded with its own baseline · log `~/Code/qchem6-runs/anchors/lane-a-b2r21_long.out` |

## "A restart's fingerprint is incomplete" (OpenWork §3, 2026-10-29) -- gap (1) DONE 2026-10-30 (C4 step 5); the row as it stood

The functional is recorded from the run's `PseudopotentialSet` and sits in WARM; `pp.set` is REFUSE; atom positions and shell
centres are WARM (a moved atom prints ONE line with its max displacement); a state from before step 5 is migrated on comparison
(`Migrated`, `src/Calculation/Imp/SolidState.C`).  UTs `SolidState.AFunctionalChangeAndAMovedAtomAreWarmAndSayHowFar`,
`AStateFromBeforeStep5StillLoads`.  Gaps (2)–(4) stay open.

| **A restart's fingerprint is incomplete, and its WARM line names keys, not consequences** (user 2026-10-29: grids, fit bases, U, the functional all move the converged ground state -- a restart across them MUST iterate, and should say so) | Today (`qchem.SolidState`, `MakeStateFingerprint`): WARM records +U (site/l/U/α/projector/U per irrep), densityEcut, cutoffFactor, the XC mesh kind+size, multiplicity, ortho kind/tol, kT, block realness; each difference prints `differs: <key>: saved <a>, now <b>`.  GAPS: (1) **the functional is hard-coded `"LDA"`** (`SolidCalculation::Fingerprint`, l.1110) AND sits in REFUSE -- a PBE run records itself as LDA, and an LDA→PBE restart (a normal start) would be refused; it belongs in WARM, recorded truthfully.  (2) NOT recorded: the XC fit basis (`VxcFit`), the raster (BallOnly/AliasFree), the GPW tolerances (screenEps, mgridEcuts, relCutoff), the Becke eps.  (3) the WARM line gives the values but not WHAT they mean: user wants specifics, e.g. "XC fit basis changed (Delta -> PWFit) between the saved state and this run: the ground state moves, expect more iterations to reach the new one".  (4) (user 2026-10-29) the saved state's OWN convergence: the summary keeps the iteration count but not the final Δρ / [F,D] or which mixer converged it -- a state saved at Δρ 6e-6 by a Kerker/Pulay mixer on a soft system (β-MnO₂ A1AFM r015) re-opens one undamped Fock away at Δρ ~40× that, so even an EXACT resume should say "saved at Δρ 6.4e-6 by a mixed run: the first Fock amplifies that residual; expect iterations" | add the missing keys to WARM (functional moved REFUSE→WARM, recorded from the run); give each WARM key a one-line meaning + consequence beside its saved/now values (a table keyed on the fingerprint name, so an unknown key still prints raw); gate: a restart across each new key prints its line and converges · `src/Calculation/Imp/SolidState.C` (MakeStateFingerprint, Differences), `src/Calculation/Imp/SolidCalculation.C` (Fingerprint, the WARM print l.~1167) |

## ✅ "PW states cannot be saved (or restarted)" (OpenWork §3, 2026-10-26) -- FIXED 2026-10-30 (lane B); the row as it stood

`MakeStateFingerprint` records `basis.family` (REFUSE; a state without it migrates as "gaussian" -- no plane-wave state could be
written before) and, for a plane-wave basis, `basis.planeWaveEcut` in place of the AO shells: with the cell and each block's k
and size, already REFUSE, the cutoff fixes the G-set.  The density travels as before, per-block D (`WriteSolidState` /
`RestoreDensity`) -- the row's ρ(G) carrier was NOT built: D is nG² per spin block (334 MB at nG = 4571, β-MnO₂ 80 Ry), so a
large PW state is a large file; ρ(G) stays the lever if that bites.  `BuildPoint` computes the fingerprint whenever
`saveStateTo` is set, so an unsaveable run throws before its SCF (the deck's `state.save` sets it).  A restored `Auto` stage with
`numBands > 0` starts on DIIS (GDM needs every virtual).  Gates (Si Γ, 4 Ha): exact resume in 2 iterations, full and partial
eigensolve; a PW state refused by a Gaussian run on `basis.family`.

| **PW states cannot be saved (or restarted) -- and the deck says so only AFTER the SCF** (2026-10-26) | `state.save` on a `basis.family "planeWave"` deck: `SolidCalculation::SaveState` → `MakeStateFingerprint` throws "the Bloch block does not report its AO shells (AoShellSource)"; the CK-1 net catches it and prints `WARNING: state NOT saved` after the SCF.  β-MnO₂ 80 Ry U0h: 52 min, converged, nothing banked.  So no PW run can seed another (a site-asymmetric α·P from the α = 0 state, a cutoff ladder, the U arm), and `restartFrom` on PW cannot work either | a PW fingerprint (cell, Ecut, the G-set / k, spin) beside the AO one, and save/restore of the PW density (ρ(G) is the natural, size-agnostic carrier — D_ij is nG², 0.3 GB+ per spin at 40 Ha, cf. PW-2); meanwhile make it LOUD UP FRONT: `deck::Vet` / the facade refuse `state.save` on the PW family before the SCF · `src/Calculation/Imp/SolidCalculation.C` (SaveState, Fingerprint), `qchem.SolidState` |

| **A threaded NaF exact resume STALLS GDM at iteration 1, and its mixed fallback feeds XC the FITTED ρ** (lane A, 2026-10-30, found by the reproducibility fix) | `GPW_NaF.Γ_Imp_eqExactResume_Panel` at `QCHEM_OPENMP_THREADS=4`, now deterministic: 5 iterations vs budget 3 every run.  Iteration 1's GDM line search STALLS on the restored (4-thread-converged) state → `[handoff] GDM -> one MIXED fixed-point step (line search STALLED)` → that step's XC ρ column reads `fitted` although the banner says `rho_mix + cusp deficit` → first iterate 1.3e-4 Ha off the saved E (serial: no stall, first iterate at the saved E, ≤ 3 iterations).  Two questions: why does the line search find no descent from a converged state only when threaded (threaded collocation vs serial-order integrate-back no longer exact adjoints at ULP level?), and why does the RE-SEATED presentation route XC to the fit (`PresentFromD` with cusp should carry the zero N4 correction, pin 28; the 2026-10-28 carried-density fix) | print E(t) of iteration 1's line search at 1 vs 4 threads (`QCHEM_DIAGNOSTICS=gdm_trace`), and the XC source of the re-seated `FockDensity` · `src/SCFIterator/Imp/SCFIterator.C` `DirectMinStep`, `src/ChargeDensity/Internal/FieldMixer.C` `PresentFromD` |

**✅ VERDICT 2026-10-30 (lane A, 7a016d0b).** `gdm_trace` at 1 vs 4 threads: the cold runs are identical, and at the restored state ([F,D] 7e-15) BOTH thread counts find E(t) == E(0) TO THE BIT at all 12 backtracks -- there is no descent to find at a fixed point.  The retry then landed on a rounding coin-flip (-3.6e-15 serial = "descent"; 0 at 4 threads = STALLED), so threading only chose the side.  Two defects: (1) the STALL -- strict descent is ill-posed at the fixed point; a t=1 trial whose rise is <= 64 eps |E0| is now taken (`DirectMinStep`); (2) the FITTED ρ -- `HandOff`'s re-seat built a new presentation with no DM provenance, and the fallback's Fock ran before the next Mix seated it, so XC sampled the fit (pin 28); `HandOff` now seats the current D after a re-seat.  (2) was the walk-off on its own: with only (2) the stalled fallback reads `cusp`, stays at the answer and converges in 2.  Both fixes: 2 iterations at 1 and 4 threads.  No sweep test re-seats (grep `re-seated` in the main-2a3852c9 logs: none), so (2) has only this measurement.

**AMENDED 2026-10-30 (8650f2d2): fix (1) REVERTED.**  The rounding-level accept fired long before the fixed point: once |g| ~ 1e-7 the true descent g² ~ 1e-14 is already under 64 eps|E| ~ 1e-13, so GDM took every full step unbacktracked and limit-cycled ([F,D] 2e-7 ↔ 4e-7; the landing sweep caught `ResponseKernel.GPW_Si_k211_GDMFinishedStage` 41 → 220 and `GPW_Si.Γ_U_Ladder_LinearResponseUIsAFixedPoint_Panel` 179 → 400 = cap).  Fix (2), the re-seat seat, stands alone and is sufficient: the fixed-point stall still happens at 4 threads, but the fallback now stays on the answer.  `eqExactResume_Panel` passes at 4t; the four cases are 0 moved vs main-2a3852c9 serially.  Lesson: a "no descent is possible" test must look at the GRADIENT (or predicted descent), not at |ΔE| against the energy's rounding.

## ✅ "valgen cannot add a seed entry diff-friendly" (OpenWork §3, 2026-10-22) -- FIXED 2026-10-30 (lane B, d10d38cc); the row as it stood

`valgen --seed-into <library>` inserts or replaces ONE entry by (Z, q, Nelec, functional) as TEXT (`SpliceSeedEntry`,
`qchem.ValenceBasisGen`): a match is replaced in place, otherwise the entry is appended after the last one, in the file's tab
indentation; every other byte is kept (UT `ValenceBasisGen.SeedIntoChangesTheEntryAndNoOtherByte`, on the shipped 12.7k-line
library).  `GenerateSeedDensity` writes `q`.  Refused: an entry with no `q`, a library holding the identity twice, and replacing
a SPIN-RESOLVED entry with an unpolarized one -- the CLI smoke on Na would have silently dropped the shipped Na entry's
`rho_up`/`rho_dn` (the IonicSAD seed reads them); regenerate with `--spin`.

| **valgen cannot add a seed entry diff-friendly** (2026-10-22, the Mn⁴⁺ seed) | `valgen --seed-out` writes a standalone entry WITHOUT `q` (the PP variant every library entry carries, and the key the row above needs), and nothing inserts it into `atomic_valence_densities.json`: re-serializing the library re-formats all 12.7k lines (a 26k-line diff for one entry), so the Mn⁴⁺ entry went in by a hand-written text splice | `valgen --seed-into <library>`: insert or replace ONE entry by (Z, q, Nelec, functional) as TEXT, keeping the file's tab indentation and number format (diff = the entry only), always writing `q`; a UT that the round trip leaves every other byte unchanged · `CLIapps/valgen.C`, `src/ChargeDensity/Data/` |

## ✅ "A restart's fingerprint is incomplete" gaps (2)-(4) -- DONE 2026-10-30 (lane B, ce6b1f94); the row as it stood

(2) WARM now records the RESOLVED v_xc fit (`xc.fit`), the raster (`grids.raster`), `grids.ladderFactor`, the Becke eps
(`grids.beckeEps`, Becke mesh only) and every GPW tolerance (`gpw.<name>`; Gaussian family only); a state written before them
compares as agreeing (`Migrated`, keyed on the absent `xc.fit`).  (3) every WARM line ends in its meaning and consequence, from a
table keyed on the fingerprint name (prefix match; an unknown key prints raw), e.g. `grids.densityEcut: saved [20], now [30] --
the density grid changed: the converged ground state moves -- expect iterations to reach the new one`.  (4) the summary records
the final Δρ (`densityChange`, format 1.1) and the restart prints it, saying when a density-MIXED run (no [F,D]) saved it.  Found
on the way: `Same()` compared entries below 1 to an ABSOLUTE 1e-10, so screenEps 1e-10 vs 1e-12 read as the same run (now 1e-10
relative, 1e-14 floor).  Gate: `SolidState.ARestartAcrossTheLadderPrintsItsLineAndConverges` (the raster arm costs ~230 s on the
UT cell, so the ladder carries the gate), `TheNumericsKeysAreWarmAndAnOlderStateIsStillExact`.  REMAINDER (new row): the run
POLICY is not recorded.

| **A restart's fingerprint is incomplete, and its WARM line names keys, not consequences** (user 2026-10-29: grids, fit bases, U, the functional all move the converged ground state -- a restart across them MUST iterate, and should say so) | Today (`qchem.SolidState`, `MakeStateFingerprint`): WARM records +U (site/l/U/α/projector/U per irrep), densityEcut, cutoffFactor, the XC mesh kind+size, multiplicity, ortho kind/tol, kT, block realness; each difference prints `differs: <key>: saved <a>, now <b>`.  GAPS: (1) DONE 2026-10-30 (C4 step 5: functional WARM and truthful, `pp.set` REFUSE, positions WARM with max displacement; `Records/OpenWork_History5.md`).  (2) NOT recorded: the XC fit basis (`VxcFit`), the raster (BallOnly/AliasFree), the GPW tolerances (screenEps, mgridEcuts, relCutoff), the Becke eps.  (3) the WARM line gives the values but not WHAT they mean: user wants specifics, e.g. "XC fit basis changed (Delta -> PWFit) between the saved state and this run: the ground state moves, expect more iterations to reach the new one".  (4) (user 2026-10-29) the saved state's OWN convergence: the summary keeps the iteration count but not the final Δρ / [F,D] or which mixer converged it -- a state saved at Δρ 6e-6 by a Kerker/Pulay mixer on a soft system (β-MnO₂ A1AFM r015) re-opens one undamped Fock away at Δρ ~40× that, so even an EXACT resume should say "saved at Δρ 6.4e-6 by a mixed run: the first Fock amplifies that residual; expect iterations" | add the missing keys of (2) to WARM; give each WARM key a one-line meaning + consequence beside its saved/now values (a table keyed on the fingerprint name, so an unknown key still prints raw); gate: a restart across each new key prints its line and converges · `src/Calculation/Imp/SolidState.C` (MakeStateFingerprint, Differences), `src/Calculation/Imp/SolidCalculation.C` (Fingerprint, the WARM print l.~1167) |

## ✅ "A free run's XC mesh follows the group detected at EACH geometry, so a surface jumps" (F, opened and closed 2026-10-30, lane B)

FOUND by the first run of PES gate (c), `GPW_NaF.Γ_PathIsContinuous_Long` (F walked along x, δ = −0.095 … +0.095, h = 0.01 bohr,
Γ, VALENCE_LOWQ_SR2, Becke(20,2,24), free).  Both carries (AO, Löwdin) agreed to ~1e-11, so the SCF was not the cause.  The path:
the 16 points with |δ| ≥ 0.025 sat on a smooth sextic to 2e-9, the two at ±0.005 1.1e-6 Ha ABOVE it; E(δ) − E(−δ) grew exactly
linearly (an odd term of 9.4e-5 Ha/bohr at a site where rocksalt's mirror through F forbids one).  Cold starts (no carry):
δ = 0 sat 2.5e-5 Ha BELOW the curve (1.15e-4 at k222); the default Becke mesh (Lebedev 29) shrank both effects ~20× (step ~1.5e-6,
asymmetry 6e-8…1e-7); the UNIFORM XC mesh was exactly mirror-symmetric (1e-13) and smooth; the AliasFree raster changed nothing
(asymmetry 1.00e-6 vs BallOnly 9.85e-7, the same δ = 0 step).  CAUSE: KAxisPlan ruling 1 (a free run gets symmetric NUMERICS)
built the free run's XC mesh invariant under the space group DETECTED at its geometry -- 48 ops / 16752 points on the site, 8 ops /
17536 (52696 on the default mesh) off it -- so the quadrature switched as F moved, and off the site the 8-op group's site-adapted
angular set is not mirror-symmetric, so ±δ were quadratured on sets that are not mirror images.  None of the C2 rows (uniform-raster
equivariance, BallOnly aliasing, Kerker equivariance, the low-rank D factor, R1.0r) covers it: they are about one geometry.
FIX: `SolidCalcOptions::xcMeshSymmetric` (default true = ruling 1, unchanged for a standalone run; false = the plain atom-centred
mesh, `GPWParams::freeMeshInvariant`), resolved into the setup, so a session and `SolidCalculation(setup)` agree bit for bit;
`SolidSession` THROWS on a free Gaussian setup with it true (no silent override); the fingerprint's `grids.xcMesh` gains " plain"
(states written before keep their string).  The session ops are not knowable in advance for an arbitrary path, so the plain mesh is
the only frozen choice no path can invalidate -- and the cheaper one: 7.6k points against 16.7–17.5k on NaF.  AFTER: mirror 5e-10
over the whole path; the k-th differences fall geometrically (Δ³ 4.5e-7, Δ⁴ 1.0e-7, Δ⁵ 2.0e-8), the signature of a smooth curve.
The gate's jump measure moved from Δ³ (which conflates a jump with the curve's own E'''h³) to Δ⁵ < 1e-7 (a step s shows as up to
10 s); on the OLD code it reads 5.9e-6 (mirror 1.7e-5), so the gate catches this defect ~60× over.  Gates: the path test;
`SolidSession.RefusalsAreOutcomesAndAWrongCountThrows` (the throw).  REMAINDER (own row): the F site is a MAXIMUM at this level.

## PES / run-setup remainders (1)–(3) -- DONE 2026-10-30 (lane B); the items as they stood

(1) gate (c) -- E along a 20-point path has no jump above the SCF tolerance -- and the NaF Γ instance: `GPW_NaF.Γ_PathIsContinuous_Long`
(3.8 min serial, 71 MB), the item above.  (2) the Q3 `BasisConditioning` refusal UT: `SolidSession.AStepOutOfTheTrimWindowIsRefusedAsBasisConditioning`
(9f1889f9; Si Γ at orthoTol 1e-3: min eig S 0.027 at the reference, 4.5e-4 at a quarter-bond squeeze -> refused; a 0.05 bohr step
converges).  (3) the LÖWDIN carry of C, built and measured (3c940a3c, `SolidSession::Carry::Lowdin`): Si Γ 4 carried steps 41 vs 42
iterations (AO), energies equal to 1e-11; NaF Γ 19 carried points 110 vs 96 iterations (AO), energies equal to ~1e-11 -- no lever,
so the default stays AO.

## ✅ "The SCF observer has two homes" (OpenWork §3, 2026-10-30) -- DONE 2026-10-30 (lane B); the row as it stood

`SolidCalcOptions::onIteration` is deleted.  The per-iteration observer is the last argument of both `SolidCalculation`
constructors, of `SolidCalculation::Restart` and of `SolidSession` (before `Carry`), exactly as the molecular
`Calculation(setup, scf, observer)` / `MoleculeSession` take it: an observer is not a resolved decision, so it has no place in
the setup.  Attached before iteration 1 as before (stage 0 of an annealed recipe, a restart's first iterate, every session
point); `OnIteration` still REPLACES it for a later `Converge`.  Callers migrated: 3 `SolidState` UTs, 4 MnO, 1 O₂ box, 2 NaF
restart gates; the deck never serialised it.  No number moves (the observer only reads).

| **The SCF observer has two homes** (controller 2026-10-30, from lane G's molecular hook) | `Calculation` / `MoleculeSession` take the per-iteration observer as a CONSTRUCTOR argument (lane G: an observer is not a resolved decision); the solid side still carries `SolidCalcOptions::onIteration` inside the resolved options | move it to a `SolidCalculation` / `SolidSession` constructor argument, migrate every caller, delete the field (lane B) · `src/Calculation/` |

## ✅ "A restart's fingerprint does not record the run POLICY" — DONE 2026-10-30 (lane B, 21fe6e27)

`Deviation` gains `movesState`: the routes that change the Hamiltonian or its quadrature (dmLowRank, streamFold, xcFromDM,
beckeXC, dAwareScreen, hubbardEigen) are recorded as `policy.<route>` WARM keys from the run's OWN `RunPolicy(o.policy)`;
mixRhoM (mixing channels, identical energies) and imposeSymmetry (a permission; the imposition itself is resolved) are not,
so they cannot turn an exact resume into a warm start.  A flipped route prints "policy.xcFromDM: saved 'off', now 'on' -- a
declared CP2K-deviation route changed the Hamiltonian"; a state saved before the keys existed resumes exactly (`Migrated`).
UT `SolidState.ThePolicyRoutesAreWarmAndAnOlderStateIsStillExact`.  Not covered: the RESOLVED imposition (`setup->imposed`)
is not itself a fingerprint key.

| **A restart's fingerprint does not record the run POLICY** (remainder of "A restart's fingerprint is incomplete", gaps 1–4 DONE 2026-10-30) | the declared CP2K-deviation routes (`SolidCalcOptions::policy`: xcFromDM, beckeXC, dmLowRank, ...) change the Hamiltonian, so they move the converged ground state like a grid does, but `MakeStateFingerprint` records none of them: a restart across a policy change is called an EXACT resume | record the RESOLVED route table WARM (one key per route, `policy.<route>`, so a banner reformat is not a difference) with its consequence line; a state without them compares as agreeing · `src/Calculation/Imp/SolidState.C`, `Records/OpenWork_History5.md` |

## ✅ "Spinel charge order is CHOSEN by atom index" — DONE 2026-10-30 (lane B, 4badf3eb)

`SolidCalcOptions::siteCharges` (deck `solid.siteCharges`), one integer per site like `siteSpins`: empty = derived (the
electronegativity tie-break by atom index, unchanged); Resolve refuses a wrong count, a non-neutral list, or a seed other
than IonicSAD.  It reaches `SeedKey::siteCharges`, so `IonicSADTargets` feeds the seed AND the magnetic decoration from it.
`decks/probes/LiMn2O4_spinel_gate1.json` states the order the tie-break derived ([1,1,4,4,3,3,-2×8]: Mn⁴⁺ on Mn0/Mn1), so no
number moves; λ-MnO₂ has no tie.  UTs `IonicSADSeed.AStatedChargeOrderReplacesTheTieBreak`,
`Deck.AStatedChargeOrderIsOnePerSiteNeutralAndIonicSAD`.

| **Spinel charge order is CHOSEN by atom index** (remainder of the closed "IonicSAD targets are per SPECIES", 2026-10-26) | the tie-break puts LiMn₂O₄'s Mn³⁺/Mn⁴⁺ on symmetry-equivalent 16d sites by atom index -- a chosen charge order, not a derived one | state it in the deck like `siteSpins` when the spinel campaign needs a specific order · `src/ChargeDensity/Imp/Seed.C` |

## ✅ "The molecular facade's default XC mesh (30 radial / Lebedev 5) is 0.5 Ha/atom off" — DONE 2026-10-31 (lane B, 8a8e39b8)

`CalcOptions::mesh` is now MHL 80 / Lebedev 29 (302 directions; m 3, α 2, Becke 2 unchanged).  Scan (single thread),
reference MHL 150 / Lebedev 35, error per atom at 80/29: water LDA 1 μHa, N₂ Xα 3, F₂ GTH q7 27, Si atom 0.1, Si₂ at
R 20 bohr 53 (the slowest case: the far-separated pair).  The 30/5 error was ANGULAR -- water LDA 30/29 is 0.7 mHa from
converged, 80/5 still 65 mHa -- and NOT variational.  Cost: water LDA SCF 0.14 s → 2.8 s (20x); 100/35 would buy ~1 μHa/atom
for 1.75x more.  60/17 measured as good on these four (≤ 18 μHa/atom, 1/3 the cost) but non-monotone at the 50 μHa level
(F₂ 80/23 +74 μHa), so the default is the controller's 80/29.

Every moved anchor, re-judged against PySCF (`scripts/pyscf_molecule_oracle.py`: exact J and XC, the same Cartesian dzvp, 200/590 grid; PySCF HF reproduces our
HF water and O₂ anchors to 1e-8, so basis and geometry are identical):

| anchor | 30/5 (old) | 80/29 (new) | 150/35 | PySCF exact | new − PySCF |
|---|---|---|---|---|---|
| M_Calculation.WaterLDA (+ M_DFT.WaterPolarizedLDA) | −75.932462 | −75.872652 | −75.872648 | −75.877299 | +4.65 mHa |
| M_DFT.Water (+ WaterPolarizedSAD), Xα 0.74 | −76.149301 | −76.100897 | −76.100894 | −76.104768 | +3.87 |
| M_DFT.WaterSpherical, Xα 0.74 | −76.148556 | −76.100121 | −76.100117 | −76.104104 (sph) | +3.98 |
| M_DFT.N2, Xα 0.75197 | −109.217602 (pin −109.21679 at 2e-3 rel) | −109.225960 | −109.225954 | −109.227199 | +1.24 |
| M_DFT.OxygenTripletLDA | −149.256288 | −149.263716 | −149.263710 | −149.299178 (UKS) | **+35.5** ⚠ |
| Si2_PP_U E1 (Si pseudo-atom) | −3.759439 | −3.761718 | −3.761718 | -- | additivity |
| Si2_PP_U E2 (Si₂, R 20) | −7.516293 | −7.523336 | −7.523443 | -- | E2−2E1 2.6 → 0.10 mHa |
| F₂ GTH q7 valence_lowq_vb (lane G, no test) | −49.236805 | −48.192616 | −48.192561 | −48.200545 (CP2K −48.20058) | +8.0 |

The closed-shell rows sit 1-5 mHa ABOVE exact: PySCF's A1_coul J-fit alone moves 2 mHa DOWN, so the fitted Vxc (`A1_exch`)
carries it -- and the F₂ "PP route" row reads the same offset (re-attributed in OpenWork §3).  The O₂ triplet's +35.5 mHa
(+28.3 exchange-only) is a separate defect of the POLARIZED path: new §3 row.  The 30/5 values sat 10-55 mHa BELOW exact.
Test-side consequences: M_DFT.N2/Water drop the 2e-3 RELATIVE tolerance (0.2 Ha) that hid the mesh; M_Calculation.WaterLDA
gains a 6 mHa PySCF oracle line; M_Sym's same-mesh invariance runs keep 30/5 explicitly (107 + 175 s on the default) and drop
the retired Δ[F,D] gate (never met at the converged mesh's 1e-8 [F,D] wobble); OSi_PP_U gets kT 1e-4 (on a converged mesh the
O 2p triple is exactly degenerate and integer aufbau flipped it to the cap -- 30/5's 12 directions had split it); the
UTResponse LDA polarizability gate is 22 s on the new default (+0.6 / +1.4 / +0.7 percent vs PySCF CPKS).  A_PG_DFT (atoms vs
NIST) unchanged in pass/fail.

| **The molecular facade's default XC mesh (30 radial / Lebedev 5) is 0.5 Ha/atom off** (lane G S4, 2026-10-30) | `CalcOptions::mesh` (`src/Calculation/MoleculeSetup.C`: MHL, m 3, α 2.0, Becke 2; doc calls it "the proven molecular values" -- proven on HF only?).  F₂ LDA / GTH q7 / valence_lowq_vb: default −49.236805 vs converged −48.19259 (± 3e-5 from 80/29 up) = 1.044 Ha LOW; all-electron LDA water dzvp: −75.932462 vs −75.872652 = 60 mHa low.  Too LOW = the quadrature error is not variational; HF unaffected | recalibrate the default (80/29 converges both to < 2e-5/atom, measure the cost), gate it with an LDA molecule anchor at a converged mesh; re-judge any molecular DFT anchor banked on 30/5 (pin 10) · lane B · `src/Calculation/MoleculeSetup.C` |

## ✅ "Molecular PP route is 4 mHa/atom off CP2K on F₂" and "Molecular POLARIZED DFT is 35 mHa above PySCF on the O₂ triplet" — VERDICT 2026-10-31 (lane B, the δ-fit gate)

Neither route is defective.  Both numbers are the molecular A1 Gaussian FIT, in two parts: (1) the A1 Vxc fit, (2) the fit
bases' missing D shells (`LegacyMerge`, now OpenWork §3 "The molecular FIT bases drop their D shells").  The instrument was the new
δ Vxc fit basis on the molecular path (`DeltaFit_IBS<double>`, `CalcOptions::vxcFit = Delta`): exact XC on the mesh, so with the
SAME A1_coul Coulomb fit our energy must equal PySCF's density-fit route.  Measured (80/29; δ mesh-converged to < 1 μHa by 300/35;
energies in Ha, PySCF from `scripts/pyscf_molecule_oracle.py`):

| case | A1 (today) | δ (today) | A1, D kept | δ, D kept | PySCF A1_coul J-fit | PySCF exact |
|---|---|---|---|---|---|---|
| H₂O LDA dzvp | −75.872652 | −75.883203 | −75.880837 | −75.879455 | −75.879447 | −75.877299 |
| H₂O Xα 0.74 | −76.100897 | −76.110816 | −76.108315 | −76.106988 | −76.106980 | −76.104768 |
| N₂ Xα 0.75197 | −109.225960 | −109.248504 | −109.221696 | −109.228113 | −109.228107 | −109.227199 |
| F₂ GTH q7 vb | −48.192616 | −48.264376 | −48.197111 | −48.201937 | −48.201880 | −48.200545 (CP2K −48.20058) |
| O₂ LDA triplet | −149.263716 | −149.305761 | −149.301882 | −149.300684 | −149.300675 | −149.299178 |
| O₂ Xα 0.7 triplet | −148.902318 | −148.937147 | −148.933472 | −148.932130 | −148.932120 | −148.930624 |

("D kept" = the fit bases read with `KeepEachL`, an experiment, NOT landed: it breaks the Si pseudo-atom -- see the new row.)
With the D shells kept the δ route is PySCF's to 6-10 μHa (57 μHa on F₂): the molecular PP operators and the polarized machinery
are right.  The O₂ triplet's 35 mHa excess was the A1 per-spin Vxc fit on a d-less fit basis; with D kept, A1 is within 1-6 mHa
of PySCF on every case (the A1 Vxc-fit error proper).  The N₂ per-term check (δ, today): E_xc −13.39074 vs PySCF −13.39001, the
Hartree energy 26 mHa below -- the Coulomb fit, not XC.

COST, δ vs A1 (single thread, SCF wall / iterations; "today" | "D kept"):  H₂O LDA 2.67/13 vs 2.84/13 | 2.36/12 vs 2.80/12;  H₂O Xα
8.30/39 vs 3.32/16 | 2.71/14 vs 3.87/17;  N₂ 1.09/6 vs 1.11/6 | 1.10/6 vs 1.46/6;  F₂ 1.97/8 vs 1.75/8 | 1.97/8 vs 2.13/8;  O₂ LDA
10.0/22 vs 7.9/16 | 13.5/28 vs 14.7/24;  O₂ Xα 10.2/25 vs 19.8/41 | 15.6/29 vs 15.7/25.  Per iteration δ costs the same as A1 or
less on these molecules at 80/29.  The molecular DEFAULT stays A1 (Auto) in this chunk -- the user's call (pin 30 keeps A1 either way).

| **Molecular PP route is 4 mHa/atom off CP2K on F₂** (lane G S4, 2026-10-30; RE-ATTRIBUTED lane B 2026-10-31: probably NOT the PP) | PySCF with the SAME GTH-PADE-q7 + valence_lowq_vb, EXACT J and XC (no fit), gives −48.200545 (lda,vwn): CP2K's −48.20058 to 37 μHa, so the PP data and basis agree across two codes.  Ours −48.19256 (converged mesh) is 8.0 mHa ABOVE -- the same sign and size as all-electron water with NO PP (+4.65 mHa above PySCF exact, +6.8 above PySCF's A1_coul J-fit route): the DGauss A1 fitted-Vxc route (`A1_exch`), which the crystal route (GPW, no A1 fit) does not use.  Closed-shell sizes: water LDA +4.65, water Xα +3.9, N₂ Xα +1.2, F₂ +8.0 mHa | split the molecular E_xc: evaluate E_xc of the converged density ON THE GRID (no Vxc fit) beside the fitted value -- if that closes the 8 mHa the row becomes 'the fitted-Vxc route is 1-4 mHa/atom high', else gate E_loc/E_NL on the isolated F atom as first planned · oracle `scripts/pyscf_molecule_oracle.py` · `~/Code/cp2k-runs/F2/` |

| **Molecular POLARIZED DFT is 35 mHa above PySCF on the O₂ triplet** (lane B, 2026-10-31) | dzvp O₂ (R 2.282 bohr), multiplicity 3, converged mesh: LDA −149.263716 vs PySCF UKS lda,vwn exact −149.299178 (+35.5 mHa; +37.0 vs its A1_coul J-fit); exchange-only Xα 0.7 −148.902318 vs −148.930624 (+28.3) -- so exchange/fit, not VWN.  Our UHF triplet = PySCF to 1e-8 (state, basis, geometry fine); closed-shell water carries only +4 mHa, so ~30 mHa is the POLARIZED path (`FittedVxcPol`, the per-spin fit) | same split as the F₂ row: grid E_xc of the converged spin densities vs the fitted value; then the per-spin Vxc fit against a closed-shell ζ=0 run of the same molecule · oracle `scripts/pyscf_molecule_oracle.py`; `IntegrationTests/M_DFT.C` OxygenTripletLDA carries the ⚠ |

## ✅ "The molecular FIT bases drop their D shells" (D-FIT-MERGE) + the δ Vxc DEFAULT — DONE 2026-10-31 (lane B, f8e5848d)

**User ruling 2026-10-31: "δ default, A1 kept."**  The molecular and atom Vxc default is the δ basis (exact XC quadrature on
the run's own mesh); the fitted auxiliary basis stays selectable as `VxcFit::Auxiliary` (A1 Gaussians on a molecule, the radial
set on an atom) -- pin 30 keeps it as a strategy that holds the framework honest.  The numbers behind the ruling are the δ-vs-A1
table above.  `PseudoAtomOrbital` (the +U projector every +U solid consumes) STATES `Auxiliary`, so no +U anchor moves; the SAD /
IonicSAD seeds use the stored atomic densities and never run an atom SCF; ValenceBasisGen follows the default (an offline accuracy
tool: its UTs pass unchanged).

**D-FIT-MERGE.**  `ReadShells` has one rule for every Gaussian basis: a shared-exponent shell of another l is its own block;
`ShellMerge::LegacyMerge` is deleted.  N₂'s A1_coul now loads 68 functions (it loaded 32), UT
`Gaussian94Reader.TheFitBasesCarryEveryShellOfTheirFile`.  The Si fit metrics are well-conditioned with the D shells (normalised
min eigenvalue 1.2e-4 Coulomb, 2.7e-3 overlap): no conditioning rule was needed.  The "Si₂ size-consistency 0.0026 → 0.024 Ha" that
kept the merge was an ill-posed SCF: Si 3p² at integer occupation has no fixed point -- PySCF agrees with EXACT integrals -- and only
the d-less (spherical) Hartree hid it.  Degenerate open shells (the Si pseudo-atom, the O-Si quintet, the smeared O₂ singlet of
panel case 11) run at **kT 1e-2**, stated at each test: kT 1e-4 / 1e-3 slosh under DIIS, GDM and Ladder alike once the Hartree is
anisotropic (the rule GPW_SiBox already stated for the box).  Si₂ additivity at 20 bohr has no converging recipe (nor in PySCF):
an OpenWork §3 row; its routing check reads Enn on a bounded run.  Panel case 11's iteration budget 33 → 55 (46 measured at
kT 1e-2) -- lane A's panel, flagged.

**THE ANCHORS, judged once (pin 10).**  Independent route: PySCF with the SAME A1_coul Coulomb fit and exact XC
(`scripts/pyscf_molecule_oracle.py`); for the atoms, CP2K's ATOM code.

| gate | before | now | independent route | Δ |
|---|---|---|---|---|
| M_Calculation.WaterLDA (+ M_DFT.WaterPolarizedLDA) | −75.8726517 | −75.8794551 | −75.8794474 | 8 μHa |
| M_DFT.Water (+ WaterPolarizedSAD), Xα 0.74 | −76.1008972 | −76.1069880 | −76.1069799 | 8 μHa |
| M_DFT.WaterSpherical | −76.1001208 | −76.1075981 | −76.1075818 (Cartesian aux) | 16 μHa |
| M_DFT.N2, Xα 0.75197 | −109.2259604 | −109.2281129 | −109.2281074 | 6 μHa |
| M_DFT.OxygenTripletLDA | −149.2637158 | −149.3006843 | −149.3006746 | 10 μHa |
| M_DFT.F2_PP (was the δ gate −48.264376) | -- | −48.2019367 | −48.2018797 (CP2K −48.20058) | 57 μHa |
| M_DFT.WaterLDA_AuxiliaryFit (A1) | -- | −75.8808369 | −75.8794474 | −1.39 mHa |
| M_DFT.OxygenTripletLDA_AuxiliaryFit (A1) | -- | −149.3018824 | −149.3006746 | −1.21 mHa |
| M_DFT.F2_PP_AuxiliaryFit (A1) | -- | −48.1971113 | −48.2018797 | +4.77 mHa |
| Si_PP_U.Medium (Slater atom) | −3.7470781 | −3.7470398 | CP2K ATOM −3.747045 | 5 μHa (was 33) |
| Si_PP_U.Polarized | −3.7733032 | −3.7732782 | -- | |
| O_PP_U.SlaterHigh | −15.7478640 | −15.7478193 | CP2K ATOM −15.748119 | 300 μHa (was 255) |
| Si2_PP_U E1 (Si atom) | −3.7617185 (unsmeared artefact) | A −3.7818599, E −3.743669 (kT 1e-2) | −3.7436684 (smeared) | 1 μHa |
| GPW_O2Box finite twin (δ) | −30.0116800 | −29.9994810 | −29.9994536 (CP2K box −29.998761) | 27 μHa |
| GPW_MnBox finite twin (δ) | −14.6382750 | −14.6365281 | GPW box −14.6380455 / converged −14.63650 | 1.5 / 0.03 mHa |
| GPW_SiBox finite twins | −3.7617 (unsmeared) | internal −3.743669 (kT 1e-2) | -- | |

Also: the LDA FD polarizability (UTResponse) is 0.6 / 0.4 / 0.1 percent from PySCF CPKS (was 0.6 / 1.4 / 0.7); its GMRES tol is 1e-8
(the h = 1e-4 FD noise floor sits just above 1e-9 with the larger fit basis).  Measured in a scratch tree: ITMain molecular / atom /
PP / box set 156/156, UTCalculation 96/96, UTGaussian_BS 85/85, UTResponse LDA/HF 2/2; the solid anchors are the landing sweep's.

| **The molecular FIT bases drop their D shells: the Coulomb fit is 4-62 mHa LOW** (lane B 2026-10-31, the δ-fit gate; promoted from CleanCode D-FIT-MERGE) | `ReadShells(..., ShellMerge::LegacyMerge)` (`src/BasisSet/Gaussian/Point/Reader.C`) never adds a new l to a shared-exponent radial, and every A1 file has `SP` + `D` shells on the SAME exponents: N₂'s A1_coul loads 32 functions, not 68.  MEASURED with the δ Vxc route (exact XC on the mesh) against PySCF with the SAME A1_coul Coulomb fit: LegacyMerge -3.8 (H₂O) / -20 (N₂) / -62 (F₂ q7) mHa; KeepEachL 6-10 μHa (H₂O, N₂, O₂ triplet) and 57 μHa (F₂) -- quadrature level.  BUT KeepEachL breaks the Si pseudo-atom (sipp, A1 and δ alike: 100 iterations unconverged, E -3.7436 vs -3.7617) and Si₂ (E -2.4 / -5.6): the old 'size-consistency' symptom is a Si-specific CD-fit pathology, still unexplained | diagnose the Si fit (conditioning of the A1_coul Si block's Coulomb metric with its d shells; ConstrainedFF) before flipping the fit merge; then re-anchor every molecular DFT test against `scripts/pyscf_molecule_oracle.py` · CleanCode D-FIT-MERGE |

## ✅ "The SCF iteration row has two homes" — DONE 2026-10-31 (lane B)

ONE `IterationRow{iteration, cells, eb}` per iteration, built from the ONE column list (`tSCFIterator::RowColumns`) the
console formats: the invariant frame (Etotal, [F,D], ρ_mix, accel, svMin, cfg, gap, m_site) became `ColumnData` cells beside
the variable ones (their text writers are the old fixed writers' exact output), and `ColumnData` gained the cell's number and
plot scale.  The observer receives `IterationCell{title, tolerance, value (NaN for a "----"), text (padding stripped), scale}`
for every column, in display order; `IterationRow::ValueOf(title)` reads one by name.  Built when the run prints OR observes.
`SCFProgress` is retired with no shim, and its absolute |ΔE| with it (the row is exactly the console's, controller ruling): the
GPW harness computes its own.  Byte-identical console proven by goldens committed BEFORE the refactor
(`SCFTrace.MolecularConsoleIsByteIdentical`, `SCFTrace.SolidConsoleIsByteIdentical`: the trace block plus the tables printed after
it, which inherit the stream state the rows leave) and `SCFTrace.TheObserverReceivesTheConsoleRow` (titles in header order, each
cell text in its console line).  The console HEADER lines are still written by their own writers (unchanged, byte-identical) --
the row's cells carry the same titles.  ⚠ `pybind/qchem_bridge.cpp` still names `SCFProgress` (2 sites): lane G migrates the
bridge (flagged).  The ρ_lost/N "dead column" row is untouched: that column is one list entry, so if it goes, it goes from both.

| **The SCF iteration row has two homes** (lane G, 2026-10-31; for the GUI's live per-column plots, user 2026-10-31) | the console row (`IterationTrace` / `DisplayColumns`, molecular and solid layouts) and the observer's `SCFProgress{iteration, energy, dE, commutator, drho, order, eb}` are separate: the observer lacks Δ[F,D], ρ_lost/N, the XC-ρ flag, virial, ρ_mix, accel, svMin, cfg, gap/HOMO/LUMO and every column's title/tolerance; its `dE` is absolute while the solid console's is ΔE/E; the trace is built only under `Verbose` | ONE `IterationRow{iteration, cells[{title, tol?, value, text, scale}], eb}` built once per iteration when Verbose OR an observer is set; `DisplayColumns` formats it, the observer receives it; `SCFProgress` retired (≈23 consumers incl. pybind, which lane G migrates); the absolute \|ΔE\| is DROPPED (the row is exactly the console's).  Lane B, after `deck::Build`; design in lane G's note `lane-g-iteration-row.md` · `src/SCFIterator/Imp/SCFIterator.C` |

### anchordiff double-counts a solid stage's iterations (X; closed 2026-10-31, lane B)

`scripts/anchordiff` summed every `iters=` a test printed.  A `SolidCalculation` stage prints it TWICE: the result line
(`[label] CONVERGED iters=N ...`) and the per-stage summary (`[label stage k/n] kT=... iters=N A=E-TS=...`).  A test
that gained a stage summary between two sweeps therefore read as a doubled iteration count -- the 8ab42909 panel's only
"move" (a MnO2 resume, 5 -> 10) was this, not the SCF.  Fix: lines matching ` stage \d+/\d+\] ` are not counted (the result
line always prints).  Both logs are parsed by the same rule, so old baselines stay comparable.

## ✅ "CP2K oracle: is `ADDED_MOS` converged on the smeared TMO decks?" (lane G 2026-10-30) -- CLOSED 2026-10-31 (lane H); the row as it stood

| **CP2K oracle: is `ADDED_MOS` converged on the smeared TMO decks?** (lane G 2026-10-30) | the GUI's CP2K translator first sized `ADDED_MOS` at 16 vs the banked MnO AFM-II +U deck's 20 and came out 15 μHa high: too few added MOs truncate the Fermi-Dirac occupations.  Nobody has shown 20 is itself converged | re-run the banked smeared decks (MnO, NiO, β-MnO₂ +U) at 2× `ADDED_MOS`; a move > 1 μHa re-banks per pin 10 · `doc/Records/CP2Kresults.md` |

**Verdict.**  MnO AFM-II GPW VA (kT as banked), `~/Code/cp2k-runs/MnO_AFM2/`:

| deck | EPS_SCF | ADDED_MOS | steps | E (Ha) | E_U (Ha) |
|---|---|---|---|---|---|
| U = 0 | 1e-6 | 20 (banked) | 44 | −61.30332518 | — |
| U = 0 | 1e-6 | 40 | 44 | −61.303325178 | — |
| +U 4 eV | 1e-6 | 16 (GUI, r001) | — | −60.6859558 | — |
| +U 4 eV | 1e-6 | 20 (banked) | 104 | −60.68597088 | 0.60950923 |
| +U 4 eV | 1e-6 | 40 | 103 | −60.68595142 | 0.60950893 |
| +U 4 eV | 1e-8 | 20 | 136 | **−60.68588816** | 0.60950778 |
| +U 4 eV | 1e-8 | 40 | 117 | −60.68588676 | 0.60950785 |

U = 0 does not move at 2× ADDED_MOS.  At EPS_SCF 1e-6 the +U SCF (Broyden) stops on a ±15 μHa step-to-step oscillation, so the 16/20/40 spread does not follow ADDED_MOS; tightened to 1e-8, 20 and 40 agree to 1.4 μHa and both sit **83 μHa above the banked value**.  Re-judged per pin 10 against our own route (`GPW_MnO.Γ_U_Shub_Pol_Smear_CP2K_Long`, dE = 0.6174645): 110 μHa from the banked CP2K shift, 27 μHa from the tight one -- the independent route supports the move, so the +U anchor is re-banked at the 1e-8 ADDED_MOS 20 value (same deck as banked, EPS_SCF only) in `CP2Kresults.md` and `IntegrationTests/GPW/MnO.C` (gate tolerance 0.05 Ha, unchanged).  NiO has no banked CP2K energy; β-MnO₂'s oracle is QE (no CP2K deck) -- nothing else to re-run.  Lesson for the translator: a +U CP2K oracle quoted at μHa needs EPS_SCF ≤ 1e-8.


### Closed 2026-10-31 (lane A): GPW verdict lines repeat every SCF refresh

| **GPW verdict lines repeat every SCF refresh** (lane A, 2026-10-31) | Al fcc k222 smeared (`VALENCE_LOWQ_SR`): the `[grid audit] UNDER: V_loc long` verdict prints ~10× (once per iteration, as a console line + its `·` progress twin); the verdict is a property of the raster, fixed at setup | emit it once at setup (pin: emit contemporaneously with the activity, and the activity is the sizing) · `src/BasisSet/Gaussian/Lattice/Imp/GPW_Evaluator.C` |

**✅ FIXED f3f6ccdc:** `EmitGridAudit` speaks once per run report (the first k-block evaluator; the raster is k-independent): Al fcc k222 8 identical `UNDER: V_loc long` lines → 1.  The same commit has `gridAudit` state the reference raster's verdicts (its fence spans the reference's lazy first evaluation).


### Closed 2026-10-31 (lane A): `A_PG_DFT` asserts the SIGNED relative error

| **`A_PG_DFT` asserts the SIGNED relative error** (lane A, 2026-10-31) | `IntegrationTests/A_DFT.C` `EXPECT_LT(RelativeError(E, ref), tol)`, but `RelativeError` = (E_ref − E)/E_ref is signed and its doc (`src/Common/PeriodicTable.C:96`) says callers assert on `fabs`.  `P/A_PG_DFT.Energy/Z5` (B, Xalpha, dzvp, kT 1e-4) prints **−1.23 %** (−24.644 Ha, 0.30 Ha below its reference) on lane-a and −1.28 % on lane-b, and PASSES: any energy below the reference passes | wrap in `std::fabs`, then judge each `A_PG_DFT` case against a basis-matched reference (dzvp is not the NIST limit: the 1.2 % is either the reference's functional/α or a real defect) · `IntegrationTests/A_DFT.C` |

**✅ FIXED (the commit after 0bd60fa2): a pin-10 RE-JUDGEMENT, not a refresh.**  The defect was wider than the row said: EVERY Slater-Xalpha atom gate (`A_DFT_atom` SG/SL U+P and `A_PG_DFT` U+P, ~30 assertions) compared against NIST's atom table, which is **LSDA** (Dirac + VWN) -- a different functional -- and sat 0.005–12 % BELOW it (H −12.2 %, Li −1.9 %, B −1.3 %), passing ONLY because `EXPECT_LT` took the signed error.  The LSDA cases themselves match NIST to ≤ 600 ppm.  Independent route: PySCF UKS/RKS with E_x scaled by α/(2/3) (`1.5*alpha*SLATER`) at the same per-Z Schwarz α, uncontracted ANO-RCC, non-relativistic (`scripts/pyscf_xalpha_atoms.py`, run data `~/Code/qchem6-runs/Atoms/pyscf_xalpha_unc-ano-rcc.txt`); the reference's own basis error is ~1e-4 Ha at B (vs unc-aug-cc-pVQZ −24.661717 and vs our radial Slater High).  Two STATES at a degenerate open shell (`doc/SCFRobustnessPlan.md` §C1-DEG): the radial code's spherical M_L ensemble (PySCF frac_occ: B −24.653941; ours −24.653999) and the molecular path's pure integer component (PySCF B −24.661837; dzvp −24.656287, +198 ppm above, variational).  After: SG ≤ 121 ppm, SL ≤ 603 ppm, dzvp +135…+381 ppm one-sided; tolerances tightened to ~2.5× the worst.  Sweep 0 moved (assertions only).

## ✅ Benchmark §10 "More threads than asked on a vacuum box" — RESOLVED 2026-10-31 (lane H); the row as it stood

| row | measurement | next action |
|---|---|---|
| **More threads than asked on a vacuum box** (seen 2026-10-23) | `rundeck` on `Mn_box16` (VA, linear + DIIS) with `QCHEM_OPENMP_THREADS=4` showed ~14 threads at 70–80 % CPU in `top -H`; D-THREADS' audit says every `omp parallel` region takes `WorkerThreads()`, so the suspects are a library pool (OpenBLAS / FFT) spinning or doing work with `QCHEM_BLAS_THREADS` unset | sample it (`gdb -p … -ex "thread apply all bt 6"`) during the SCF loop and name the pool; if it is real work, decide whether it belongs under the one knob · `src/Common/Parallel.C` |

**Verdict (2026-10-31, c95c1fa4).**  The pool was **OpenBLAS**.  A perf profile of a β-MnO₂ PW `rundeck` run (6 OpenMP threads asked) showed ~12.5 cores busy inside zheev (`zhemv`/`zgemm`), with ~5% of samples in `exec_blas_async_wait`.  `FixBlasThreads` was called only by scfrun and the gtest mains; `rundeck` (2026-10-03) and `gpwprobe` (2026-09-15) never called it, so OpenBLAS sized its own pool (16 threads) while the banner printed the REQUESTED `BLAS=1`.  Fix: `FixBlasThreads` + `StopOmpThreadsBusyWaiting` now run from a load-time initialiser in `src/Common/Imp/Parallel.C`, the ONE home, and every main's copy was deleted.  The banner prints `openblas_get_num_threads()` with a WARNING if it differs from the request.  Checked: every exe links qcCommon, and rundeck reports `BLAS=1` by default and `BLAS=4` under `QCHEM_BLAS_THREADS=4`.

## ✅ PW-5: Γ Shubnikov imposition on the plane-wave block — DONE 2026-10-31 (lane H); the row as it stood

| row | why | next action |
|---|---|---|
| **PW-5: Γ Shubnikov imposition on the plane-wave block** (lane H, 2026-10-31) | PW refuses `imposed` (`SolidSetup.C`: "the plane-wave family has no symmetry imposition yet"); at U = 1 eV β-MnO₂ A1AFM is a SADDLE free (GPW free from the converged imposed state leaves it in 20 iterations, OpenWork §3 PW row), so the PW side of the GPW-vs-PW spin-response comparison at intermediate U cannot be measured without it | the PW analogue of `tBasisSet::ProjectSpinPair` (pair average of (D↑, D↓) over the magnetic Γ group, σ-flip ops swap the channels) acting on G-vectors; gate = the `ShubnikovPairUT` real-space checks on a PW block, then β-MnO₂ U = 1 eV PW imposed converges A1AFM · `Records/HubbardUHistory.md` (2026-10-31 DECISION) |

**Verdict.**  `PW_BasisSet::ProjectSpinPair` landed (08637da0, on main via 3d49c0c6).  It applies the phased G-permutation e^{-2πi m'·τ}, m' = W⁻ᵀm, per Shubnikov op and swaps the channels under σ-flip.  Its gates: `ShubnikovPairUT` (two PW tests: the flip and the rotation in real space; a projector that conserves charge and leaves a free run alone).  β-MnO₂ PW 40 Ha, U = 1 eV, imposed (r021): CONVERGED A1AFM in 87 iterations, E −92.6627400205, Mn ±3.4869.  The physics result is in `HubbardUHistory.md` (2026-10-31, "The PW U = 1 eV point").  Remainder: its ~30 s serial cost per iteration is the OpenWork §4 bullet.


## ✅ "⛔ GPW `BallOnly` raster + the C = 2 density floor ALIAS tight pairs" -- CLOSED 2026-11-01 by C2 step 3 (lane A, landed on main 14be0052); the row as it stood

Its ruling (2026-10-29: the raster N is SIZED FROM ONE ε, `BallOnly`/`AliasFree` retire as names) is delivered: GPW rasters are demands sized by the pilot audit on what the client consumes (pin 31, `doc/GridEpsilonPlan.md` step 3); 11 anchors re-banked against independent routes.  The REMAINDER -- the auto floor ignores a local-PP field sharper than the basis -- stays in `doc/OpenWork.md` §3.

| **⛔ GPW `BallOnly` raster + the C = 2 density floor ALIAS tight pairs** (2026-10-25; was "local-PP matrix elements wrong for a tight primitive") | β-MnO₂ + one Mn d at α = 76.7 collapsed to −6917 Ha "converged" (Eloc −8764 Ha).  Unit tier (UTLattice_BS `GPW.TightPrimitiveVlongOracle` / `…CollocationOracle`, closed forms at any α): every SIZING rule follows α (density floor, V_loc-long harmonic ball, completion rung at 2·E_fine) — the defect is the real-space SAMPLING: a pair is routed to E_cut ≈ 2p, and on a `BallOnly` raster (Nyquist = ball edge) it aliases at e^{−G_N²/p} = e^{−4}: a tight pair's density 4–16 % off at low G, its V_loc-long diagonal ±1.5–2.7 Ha (non-variational ⇒ the collapse).  `AliasFree` at the same C = 2: ≤ 4e-5 / 3e-4 Ha.  The raster doc's premise ("CP2K's bet, controlled by Ecut") holds only with CP2K's REL_CUTOFF-scale cutoffs, not with C = 2.  Second, latent: the auto floor ignores a local-PP FIELD sharper than the basis (α = 2 alone: 0.03 Ha even alias-free).  **Grid audit landed (d3a487e1): `grids.auditDensity` / `grids.auditVlocLong` + an `[grid audit] UNDER` console line** — the β-MnO₂ baseline reads UNDER on both (alias 1.8e-2 / 7.1e-3).  **It also breaks EQUIVARIANCE** (2026-10-28, TiO₂ k221 converged to Δρ 1e-9, KAxisPlan §4a): the orbital-image residual of the P4₂/mnm ops is 9.96e-7 on BallOnly vs 9.0e-9 AliasFree, and Etot moves 0.54 mHa -- one more argument for the AliasFree default.  **On an ANCHOR material at the mHa scale** (C2 M1, 2026-10-30, `doc/GridEpsilonPlan.md` §5): `decks/bench/NaF_SR2_Gamma_parity` E_AliasFree − E_BallOnly = **−941 μHa** (BallOnly audit UNDER, density alias 1.5e-2 at the p = 80 Na pair; MnO free −23 μHa, alias 9.4e-3; Si Γ/k222/k222s, audit clean, +9/+14/+15 μHa); AliasFree costs 2.2–6.2× wall, so BallOnly stays default and the ε-sized N is the cure -- M2a (2026-10-31): a FIXED-DENSITY quadrature error, ≈ −864 μHa of it the uniform XC raster (Becke XC: BO−AF −77 μHa), so NaF's §5a parity gap vs CP2K is mostly BallOnly's (+0.82 vs AliasFree −0.12 mHa) | **RULED 2026-10-29 (user, `doc/QueueCampaignPlan.md` §7): the raster N is SIZED FROM ONE accuracy target ε (alias ≤ ε per multigrid level), so `BallOnly`/`AliasFree` retire as names; consistent error across terms; lane A chunk C2.**  Earlier framing: **DECISION (user):** default raster `AliasFree` (8× raster points, every GPW anchor moves) vs `BallOnly` with a raster-aware floor (E_cut ≳ 5.5 p_max); the field floor max(2α_max, the PP field's need); a term-specific raster if the audit shows terms need different grids.  Then re-bank the anchors (`scripts/anchordiff`), and make an SCF whose energy falls below any physical bound FAIL · `src/BasisSet/Gaussian/Lattice/Imp/GPW_Evaluator.C` (EnsureLevels, MakeLocalPPLong), `SolidCalcOptions::raster` |

## ✅ "A bare `xcMesh.cellKind Becke` is the struct default" -- CLOSED 2026-11-01 (lane A, with step 3b); the row as it stood

Fix: `qcMesh::XCMeshDefault()` = `BeckeXCParams()` with `cellKind Auto` is `SolidCalcOptions::xcMesh`'s default (one source of the Becke numbers; the deck overlays on it), so stating only the kind runs (40, 2.0, Lebedev 29).  The `MeshParams` struct defaults are UNCHANGED (molecular, projector and fit meshes default-construct one).  `RequireNoRecipeUnderAuto` treats a field equal to either default as not stated (records written before the fix carry the struct values under Auto).  Moved (anchordiff vs main 14be0052, |dE| > 1e-10): no integration anchor; the Si unit tests on a bare stated Becke rose +74 to +79 mHa (the 12-direction rule over-bound): `ResponseKernel` q13 Hermitian / thread-identity, `ResponseLittleGroup.GPW_Si_k222_q211_Becke_ReducedEqualsFull`, `OrbitalImage` free/imposed Becke carry-over, the two `SolidState` field-mixer exact-resume panel cases (reference SCF 7→12 / 9→10 iterations; the resume claims hold) -- all identities, re-judged by their own claims.  The Fock thread-identity gate and `SessionSizesItsRastersOnMatrixElements` now STATE the old (30, 1.0, 5) mesh (the first: a new §3 row; the second: its subject is the rasters, 107 s → 17 s).

| **A bare `xcMesh.cellKind Becke` is the struct default (nR 30, Lebedev degree 5), not the calibrated `BeckeXCParams()` (40, 29)** (2026-11-01, lane A) | deck-reachable: `xcMesh: {cellKind: "Becke"}` with no recipe fields keeps `MeshParams{}` (nRadial 30, angularDegree 5 = the 12-direction rule), and so may the in-tree callers that set only the kind (`grep -rn "cellKind=qcMesh::UnitCellKind::Becke;"`: `SolidSession.C`, `SolidState.C`, `Kernel.C`, `Boxes.C` ×2, the Deck and Structure tests -- check each for recipe fields set after).  Measured: Si Γ max|ΔH_xc| 1.8e-2 per element against (40, 29) -- a silent substitution of a far coarser grid than the one `Auto` would build.  Not fixed in step 3b (it moves those anchors) | resolve a stated Becke whose recipe fields are all at the struct defaults to `BeckeXCParams()` in `ResolveXCMesh` (or make the struct's Becke defaults the calibrated ones), re-judge the moved anchors; the deck writer should then record the resolved recipe · `src/Mesh/XCPolicy.C`, `src/Mesh/Mesh.C` (MeshParams) |

## ✅ β-MnO₂: the U spin deficit (O p → Mn d cross response) — RESOLVED 2026-11-01 (lane H); the row as it stood

| row | why | next action |
|---|---|---|
| **β-MnO₂: the U spin deficit is NOT in the Mn d → Mn d response (charge, spin AND orbital match PW) — probe the O p → Mn d CROSS response** (2026-10-27) | Mn d α (94–105 %), α↑ 0.05 eV (107 %), per-slot α_k 0.05 eV (code `ef056880`, deck `alphaSlot_eV`: every slot, spin, site within the 1e-4 print) — all PW's.  But the deficit's U arm is U = 4.62 eV on the O p Γ2 slot (plane normal), U = 0 on Mn d: the Mn d moment deficit (60–79 %) is the CROSS response O p_z → Mn d moment, which no Mn d probe touches | 2026-10-28 O p_z probe (α −0.1 eV, both spins): the CHARGE cross response is PW's (3–5 %) and converges to it with the basis; the Mn \|m\| response is OPPOSITE in sign to U's, 1.7–1.8× PW's and does NOT move with the basis — so the basis-sensitive part is U's SPIN-dependent part −U(n_σ − n̄).  The leak was fixed (`3b2a163a`), and the 2026-10-29 plain-Kerker ladder (0, 0.5, 1, 2, 4.62 eV) shows the Mn moment is NON-MONOTONIC in U: it DIPS (−0.0076 / −0.0061 at 1 eV, = 3.5 × the α probe, i.e. the spin-averaged channel) and then rises as O p_z fills and its spin polarization reverses (+0.023 / +0.030 at 4.62 eV).  The basis difference grows from 0.0015 to 0.0074.  **PW at U = 1 eV (2026-10-31, PW-5 imposed): Δm_d −0.0035** (predicted −0.005; GPW −0.0075 / −0.0061).  So PW dips too, and the deficit builds up STEADILY across U: 0.0040 + 0.0114 (control, 0→1→4.62 eV), 0.0026 + 0.0055 (p5f3).  It is not the dip carried to large U.  The O p_z moment and the Mn d charge track PW at every U; only the Mn d MOMENT per unit O p_z change is short.  Next: a GPW Mn-basis ladder on Δm_d/ΔO p_z m at U = 1 eV (imposed, about 80 iterations a point); the control U = 2 eV limit-cycle recipe is now optional · `Records/HubbardUHistory.md` 2026-10-25/27/28/29 |

**Verdict.**  The U = 1 eV Mn-basis ladder (main 0fab43d6, AliasFree pinned; `~/Code/qchem6-runs/MnO2/uscan/ladder/`) measured the cross ratio Δm_d / ΔO p_z m: control 0.69, + O d 0.55, + Mn p5 f3 0.62, + both 0.52, + Mn p5 f3 + O d4 f1 0.45, PW 0.30.  It falls monotonically as O polarization is added; every other channel (O p_z moment, Mn d charge, band responses) is already on PW's.  The PW/GPW deficit is orbital-basis incompleteness in the Mn–O bond region, dominated by O polarization (C2v O site: dipole + quadrupole crystal field ⇒ O 2p mixes into d and f); no code path is implicated (user goal 2026-11-01: understand the discrepancy and rule out code bugs).  Full table: `HubbardUHistory.md` 2026-11-01.  Side finding → new §3 row "Dense Mn d midpoints make β-MnO₂ GPW DIVERGE".

## ✅ "rundeck cannot run a displacement path/pair as one SolidSession" -- CLOSED 2026-11-01 (lane B, 7af24457); the row as it stood

| row | why | next action |
|---|---|---|
| **rundeck cannot run a displacement path/pair as one SolidSession, so a user's two-point curvature sizes each point as a standalone Energy and can be silently 40 % wrong** (lane B, 2026-11-01; F: blocks forces/geometry from a deck) | pin 31 sizes a SolidSession on max|ΔH| and freezes the pilot's sizing across points (`SizedSetup`, `src/Calculation/SolidCalculation.C:651`), but only `src/Calculation/tests/SolidSession.C` drives it -- no deck key or postSCF action does.  MnO q7 VA ΔE(0.1 bohr): +1.12e-4 on the auto 40³ raster vs +1.565e-4 at densityEcut 160 (egg-box −3.9e-5 vs +3.7e-6) | a deck form -- `structure.path [displacements]` or a postSCF `displace` action -- that runs the points through ONE SolidSession (H-graded rasters + Becke sizing, frozen across points); gate: the MnO q7 VA pair from a deck matches the hand-sized 160+ Ha value.  The front end of the geometry optimizer will need the same path · `src/Calculation/Imp/Deck.C`, `src/Calculation/SolidCalculation.C` |

**Verdict.**  The postSCF action `displace` (`{"points":[{"atoms":[i,...], "delta":[x,y,z]}, ...]}`, `atoms` empty = every atom, the rigid
twin) re-resolves the deck's setup UNSIZED and runs the reference and each point through ONE `SolidSession`: its points consume
`MatrixElements`, so the pilot starts at the rigorous bound and the rasters + basis recipe are frozen across the points.  Pre-flight
refuses a free GPW run on the symmetric XC mesh, an atom past the structure, a zero delta, no points.  GATE (MnO AFM-II q7 VA, Γ,
the +m Mn +0.1 bohr along x, Becke (60, 2, 48) plain, the AUTO raster, `~/Code/qchem6-runs/MnO/msite/MnO_msite_q7va_fm_displace.*`):
the main run sized as an Energy on 60³; the session sized at the bound, x (19.35, 21.58, 19.35), 125³ / 135³; ΔE **+1.5522e-4**
(15 iterations, carried) vs the hand-sized ladder +1.5655e-4 / +1.5703e-4 / +1.5726e-4 (densityEcut 160 / 240 / 320) and CP2K
+1.5577e-4 (1200 Ry) -- the standalone auto-raster Energy pair gave +1.12e-4.  The rigid twin: **−4.4e-11** (the hand-sized egg-box
at 160 Ha was +3.7e-6).  Cost: SCF 1869 s at 4 threads, peak RSS 2.7 GB (a heavy-slot run).  Si_diamond plumbing check: one atom
+0.05 bohr +4.52e-4, rigid +1.2e-7.  Not reused: the main run's density (the session seeds afresh); a deck that only wants the
points still pays one Energy SCF first -- a `structure.path` form could skip it if that ever matters.


## ✅ Dense Mn d midpoints make β-MnO₂ GPW DIVERGE from iteration 1 (closed 2026-11-01, lane A)

**The row, verbatim:**

| **Dense Mn d midpoints make β-MnO₂ GPW DIVERGE from iteration 1 on main 0fab43d6 (regression)** (lane H, 2026-11-01) | `basis_scan/pol/p5f3_dD.bsd` (Mn p5 f3 + Mn d 0.56 … 24.66, vet off, CholeskyPivoted 1e-7 keeps 296/296, min pivot 4e-6) converged on 2026-10-26 (first iterate −93.10 Ha, AliasFree).  On main 0fab43d6 the FIRST iterate is +4.19e4 Ha at x = 8 (`accuracy` 0, rasterX/vlocRasterX/xcRasterX 8 -- the stated AliasFree) and +845 Ha at the default ε; 300 iterations end at +4.7e3 Ha (`uscan/ladder/p5f3_dD_U0.log`, `probe/dD_default.log`).  The same runs on control / Mn_p5f3 / p5f3_Od / p5f3_Od4f (no dense d) reproduce the old numbers to 1e-7 Ha.  So a Hamiltonian term breaks on a tight d set (the 24.66 Mn d is just above `routingBeta` 24); the ladder table carries the extra 144 Ha rung in both.  Suspect C2 step 3 (ε-sized rasters) or a commit between 2026-10-26 and 0fab43d6; an SCF whose first energy is +4e4 Ha should FAIL loudly (cf. the BallOnly row's "below any physical bound" ask) | bisect with `p5f3_dD_U0.json` at NMaxIter 1 (first Etot −93.10 vs +4e4 is the gate; ~1 min a step) between the 2026-10-26 run's commit and 0fab43d6; then the term-by-term energy split of iteration 1 · `src/BasisSet/Gaussian/Lattice/Imp/GPW_Evaluator.C`, `~/Code/qchem6-runs/MnO2/uscan/ladder/` |

**Verdict: the RASTER, amplified by the overlap's conditioning -- not a Hamiltonian term, not a commit.**  The basis is the same 296 functions
in both runs (not the reader); λ_min(S) = 6.75e-7.  First iterate vs the raster alias exponent x (90³ unless noted; `~/Code/qchem6-runs/MnO2/dDregress/`):
x 8 (64³) +41888 Ha (Eee +38770, Ekin +3440); x 11 −80.75302; x 13 / 16 −80.75311.  The 2026-10-26 run sat on AliasFree, which is x ≈ 16 on
this cell, NOT 8: AliasFree sized G² = 4·p_h·ln(1e6) with p_h = pβ/(p+β), ≈ 13.8p under HartreeXC routing (β = p/3), rounded up by the FFT
menu -- so lane H's "x 8 = the stated AliasFree" deck was half its alias exponent (doc/GridEpsilonPlan.md row 1, corrected).  At the default ε the
first SCF starts on the ball's own rasters (x ≈ 4: Eelec +923 Ha) and the pilot (C2 step 3) only audits after convergence, which never came.

**Fix (lane A):** (1) `SCFIterator` REFUSES a first iterate past its layout's bound (`FirstEnergyRefusal`): a FINITE system's energy above the structure constants, E − Σ{Constant} (rest mass and −TS included), above 0 -- the electrons-at-infinity theorem (the TOTAL can be positive, e.g. compressed H₂); a PERIODIC cell, which has no such limit (Ewald: E_el +1.59 Ha on healthy Si Γ; even E_tot is +0.047 Ha on healthy Na q1), only on a stated SCALE, E_tot above +1 Ha per electron (here +1102 / +22).  The first commit be857a17 used `GetElectronicEnergy` (Kinetic + Potential) for both: 93 short tests refused (every GPW cell, and DHF, whose rest mass that sum leaves out); fixed in the next code commit -- `SCFFailure::Why::UnphysicalEnergy`, both facades, the message names the raster/conditioning cause.  (2) `SolidCalculation::Converge`: a refused GPW run on UNRESOLVED rasters restarts ONCE from the
seed on rasters with e^(−x) ≤ λ_min(S), x = max(ln(1/λ_min), the ball's) -- 14.21 here; a STATED raster is never overridden.  Measured: the
stated-x 8 deck refuses at iteration 1; the default deck refuses, restarts at x 14.21, converges in 24 (Etot −93.4419391947) and the pilot SETTLES
with 0 re-convergences (every raster term meets 6e-5 Ha).  Gates: `GPW_MnO2.Γ_U_Shub_Pol_Smear_Kerker_Pulay_RefusesAnAliasedFirstIterate_Long`,
`…_ConvergesThroughARefusedFirstIterate_Panel_Long` (the basis vendored as `decks/panel/MnO2_p5f3_dD.bsd`).  Lane H's pilot ask (45³ vs 90³): on
this cell the pilot settled on 90³ at x 14.21 after the restart; the unrefused case is the remainder row.  pybind `why_name` lacks the new Why
(flagged to lane G).

## ✅ "The linker does not enforce library dependencies: no `-Wl,-z,defs` on our shared libraries" -- CLOSED 2026-11-01 (lane B); the row as it stood

| row | why | next action |
|---|---|---|
| **The linker does not enforce library dependencies: no `-Wl,-z,defs` on our shared libraries** (user, 2026-11-01; S) | CLAUDE.md says "the linker enforces no cyclic dependencies between libraries"; today only CMake does, and only for DECLARED `target_link_libraries` cycles among shared libraries.  A library that calls into another without declaring it links fine (undefined symbols are allowed in a .so by default) and is caught only, if at all, when an executable links.  C++20 module imports catch most of it, but not all (a non-module symbol, a template instantiated across libraries) | next free lane: add `-Wl,-z,defs` to every project shared library (not submodules), fix each undeclared dependency it reports by DECLARING it (never by allowing undefined), full allTests build + short/long sweep (link flags only: 0 anchor moves expected); then make the CLAUDE.md sentence true as written · root `CMakeLists.txt` |

**Verdict.**  The root `CMakeLists.txt` (end of file) walks the project's own trees -- the root, `src/`, `IntegrationTests/`,
`CLIapps/` -- for `SHARED_LIBRARY` targets and adds `LINKER:-z,defs` to each, so a new library is covered with no list to keep;
submodules and `pybind/` are untouched.  NOTHING was undeclared: all 26 libraries (qchem, the qc* family, qcPW_TestFields and the two
IntegrationTests harnesses) linked clean on the first try, and again on a full clean rebuild after merging main 57912b4a (lane A's
Fold / xcMeshAudit / `GPW/LiF.C` code included); `ldd -r` reports no undefined symbol in any; a throwaway .so calling an undefined
function fails under the same flag (the flag bites).  Sweep: short 1201/1201, long 5/5, 0 anchor moves vs main-1d19aad6 (a link flag
cannot move numbers).  The CLAUDE.md sentence "the linker enforces no cyclic dependencies between libraries" is now true of
undeclared dependencies too; a sanitizer build (its runtime resolves only in the executable) would have to drop the flag.

## ✅ "`multiplicity: 1` on an ODD electron count silently runs a DOUBLET" -- CLOSED 2026-11-01 (lane B); the row as it stood

| row | why | next action |
|---|---|---|
| **`multiplicity: 1` on an ODD electron count silently runs a DOUBLET** (lane H, 2026-11-01) | `src/Calculation/Imp/SolidSetup.C` DECISION 2: `twoS = multiplicity>1 ? multiplicity-1 : nel%2`, so 1 on odd Nelec gives nUp=nel/2+1, nDown=nel/2 and the parity check ("catches a singlet asked of an odd electron count") can never fire.  The `SolidSetup.C` doc says 1 = the EXPLICIT two-channel singlet (nUp=nDn).  Bit bcc Li (1 e/cell, kT 1e-3, per-spin Fermi levels): the run went fully spin-up (moment 1.1, ↓ band empty 0.13 Ha below the ↑ Fermi level, MOM-guard NON-AUFBAU) and printed Etot −0.2196 Ha against the unpolarized −0.2727 -- 53 mHa, reported CONVERGED (`~/Code/qchem6-runs/Li/mu/badspin/`) | decide what 1 means on odd Nelec: REFUSE with the parity message (CLAUDE.md: a user-reachable choice is an Outcome/throw, never a substitution), or (metal) require `spinsShareFermi` so the counts float; add the case to `src/Calculation/tests/Deck.C` beside the siteSpins rows |

**Verdict.**  REFUSED (CLAUDE.md: a user-reachable impossible request is a refusal, never a substitution).  Decision 2 is now one
exported function, `SpinChannelCounts(opts, nel)` (`src/Calculation/SolidSetup.C`): multiplicity 1 is the explicit two-channel singlet,
nUp = nDown, and on an odd count it throws naming the count and the three ways out -- multiplicity 2 (the doublet), 0 (minimal spin),
or `spinsShareFermi` true (one Fermi level sets the channels, so the counts are only the starting split and keep nel%2 there).  The
parity / 2S > N check now reaches multiplicity 1 too.  `deck::Resolve` calls it on the RESOLVED Nelec, so `rundeck --check` refuses
the deck before any SCF.  UT `Deck.MultiplicityOneOnAnOddCountIsRefusedUnlessTheSpinsShareAFermiLevel` (NaF: 8 electrons pass, 7
refused naming "odd Nelec 7", 7 with spinsShareFermi / multiplicity 2 / minimal spin pass, a doublet of 8 and 2S = 9 hit the parity
message).  No shipped deck asked for it (`scripts/vet-decks`: 52 of 56 OK, the 4 failures are the panel-deck basis-path row).



## ✅ THREADED multi-k run HANGS FOREVER: a data race on `DeltaScalarFitter`'s lazy `mutable` caches (closed 2026-11-02, lane A, 0e99a8a4)

**The row, verbatim:**

| **THREADED multi-k run HANGS FOREVER: a data race on `DeltaScalarFitter`'s lazy `mutable` caches** (F; found 2026-11-02) | lane H's `Li_bcc_q1_k8_u` (bcc Li, k8, Becke XC, QCHEM_OPENMP_THREADS=8) printed the header and sat at iteration 1 for 10 h at 200% CPU.  gdb: two threads spinning in `std::map::find` → `_M_lower_bound` on the SAME `IntCache` (`src/Fitting/Internal/DeltaFunctionFitter.C:181` `Integrator`: unlocked find-then-emplace), called from `tCompositeWF::AssembleFock`'s parallel block loop via `tVxc_Quadrature::MakeMatrix` → `DensitySampler_Singles` → `Overlap`/`Contract`.  A concurrent `emplace` corrupted the red-black tree, so lookups never terminate.  AssembleFock's contract ('the serial cold pass warms every cache; later passes do density-derived work only') does not hold for this cache: the Becke-quadrature integrators are first touched in a parallel pass.  Serial sweeps can never see it (every sweep is serial) | fix: guard `Integrator`/`Handle` (and every lazily-filled `mutable` map reachable from AssembleFock) with a mutex, or warm them in the cold pass, and ASSERT the contract (a cache miss in a parallel pass throws); then a 2-thread multi-k Becke UT that would hang/race (run under TSan once); audit the other `mutable SymMap` caches in `src/Fitting` · gdb stacks in the controller session (2026-11-02) |

**Verdict.**  The row's diagnosis held, with one correction to its cure.  The XC sampler builds ONE `DeltaScalarFitter` per field value v
(`tSinglesDensitySampler::FitFor`) and every Bloch block of the parallel Fock pass contracts against it, so the fitter's `Integrator`/`Handle`
maps are FIRST filled inside that pass: no serial cold assembly can warm an object born after it, which also makes the row's "make a
parallel-pass cache miss throw" FALSE here -- that miss is legitimate.  The guard is a lock: `DeltaScalarFitter::Integrator` (Handle is reached
only from it), and the same per-block find/emplace pattern in `ConstrainedFF::Integrator` (the Gaussian fitter) and `DeltaFit_IBS::Table` /
`Tensor` (two locks, tensor then table; Table never takes the tensor's).  Audit of the rest of AssembleFock's reach: the terms' `itsCache` /
`itsRealCache` are pre-created per block by the refresh (each block writes its own node, by design); the pair sampler's `itsAdj`, Hubbard's
projectors and the PP `itsByL` already lock.  AssembleFock's comment now says the warm-up is an optimisation, never the guard.  Gate:
`ResponseKernel.GPW_Si_k311_FockIsBitIdenticalAcrossThreads_Becke_Pol` (threaded pass FIRST, Becke × Pol = two fitters, the hanging
configuration).  TSan (`build/TSan`, the three threaded Fock gates): **0 warnings; with the fitter lock removed, 29** (the same pass and the
`DeltaFit_IBS` closures it reaches).  **THE SILENT HALF (lane H, 2026-11-02).**  Before the lock a threaded run did not only hang: bcc Li q1 k444 (imposed Oh, Becke XC, kT 1 mHa)
at 8 threads CONVERGED to Etot −0.272725 vs −0.252040 serial (−20.7 mHa, almost all E_xc: −0.20183 vs −0.17985; first iterate ρ_lost/N 1.0e-1
vs −2.7e-3), with no warning -- and the Si k311 Fock bit-identity gates passed through it.  On the locked build (rundeck, same deck): 1 / 2 / 8 / 8
threads −0.2520403163 / −0.2520403162 / −0.2520403180 / −0.2520403180, 10 iterations each: the same thread count bit-identical, different
counts within 1.8e-9 (a different collocation partition, row 160's thread-count remainder).  Gated to convergence by
`GPW_Li.k444_Becke_Imp_Smear_ThreadedRunIsReproducibleAndMatchesSerial_Long` (8 = 8 exactly, 8 vs 1 within 1e-8).

## ✅ "A molecule's mesh never reports itself: `MakeMolecularMesh` emits nothing to the run report" -- CLOSED 2026-11-02 (lane B); the row as it stood
| **A molecule's mesh never reports itself: `MakeMolecularMesh` emits nothing to the run report** (S; user 2026-11-02) | lane G found 'a molecule's real mesh size only appears once the run has started/finished'.  Cause: the PERIODIC Becke builder files its own `grids.becke` as it builds (`src/Structure/Imp/UnitCell.C:384`, the pattern we want: each section adds its own info to the CurrentReport as it runs, so it is there BEFORE the SCF), but the molecular/atom builder (`src/Structure/Imp/Molecule.C:39` `MakeMolecularMesh`, reached via `Structure::CreateIntegrationMesh` from Orbital_DFT_IBS/BasisSet/PP_Local/PP_NonLocal) files nothing.  User ruling: no 'one class tells another to report' (EmitReport-style) fix -- the builder reports itself | fix, per the user's design (2026-11-02): THE CALLER SETS THE CONTEXT, THE CALLEE REPORTS ONE LEVEL IN.  Each caller of `CreateIntegrationMesh` (the XC fit quadrature, PP_Local, PP_NonLocal, ...) opens a cursor scope naming ITSELF just before the call; the mesh builder writes its fields with cursor-relative `report::Set` (natom, radial, nRadial, angular, L, beckeOrder, points) and never chooses a key or an ID.  This is the cursor design already in `src/Common/Reporting.C:172`, but it has only a TOP-LEVEL `Section` and an array `Row`: add the missing nested-object scope (RAII, descends into `cursor[key]`).  WHY (user, 2026-11-02): with cursor-relative reporting the console report IS the run sequence -- unexpected nesting shows a peculiar run sequence at once (here: the Hamiltonian built inside the `basis` scope, Calculation.C:157, which root-anchored EmitAt calls had been hiding).  So: move the Hamiltonian build out of the basis scope; root-anchored `EmitAt`/`EmitSection` are the pattern being retired.  Then convert the periodic builder too: `UnitCell.C:384`'s root-anchored `EmitAt("grids","becke")` picks its own key, the same collision waiting to happen; UT: a molecule run's report has `grids.becke` before iteration 1 (an observer reads it at the first row) · lane G's run-spec notes |
**Verdict (lane B, 2026-11-02).**  Built to the user's design (caller sets the context, the callee reports one level in; scopes
purely RELATIVE, no root anchor).  `report::Scope(key)`, the nested-object RAII the cursor lacked: it descends into
`cursor[key]` and on close renders only the non-object members it added or changed, so an outer scope whose inner scopes
rendered stays quiet (UT `Reporting.AScopeDescendsOneLevelAndRendersOnlyWhatItChanged`).  The finding that decided the
shape: `Calculation::Converge` built the Hamiltonian INSIDE `rpt::Section basis`, and its comment said the root-anchored
`EmitAt` calls existed to escape that.  Now the molecule and atom facades build the basis in a silent `Scope("basis")`, the
Hamiltonian in `Scope("grids")`, and the iterator's conditioning rows in the rendering `Section("basis")` (the basis still
renders once, complete); the solid facade wraps its Hamiltonian build in `Scope("grids")`, and the grid audit's reference
Hamiltonian in `Scope("gridAudit" | "eggBox")` so it cannot overwrite the run's.  Every `CreateIntegrationMesh` caller opens a
scope naming itself (`xcQuadrature` in the three quadrature factories and the route's `kind`, `ppLocal`, `ppNonLocal` (also the
GPW KB mesh), `auxiliaryFit`, `residualMesh`, `dipoleProbe`); `MakeMolecularMesh`, `MakePeriodicBeckeMesh` and the uniform
cell mesh write `report::Set` fields and choose no key (`grids.becke` and `grids.unitCellUniform` are gone).  Paths measured on
H₂O LDA / PP at iteration 1: `grids.xcQuadrature`, `grids.auxiliaryFit`; PP: `basis.ppLocal`, `basis.ppNonLocal` (lazy, the
row's remainder).  UTs `MolecularMesh.TheMeshFilesItsFieldsOneLevelIntoTheCallersScope`,
`CalculationFacade.AMoleculesXCMeshIsInTheRunReportByIterationOne`.

## ✅ "CONTRACTED shells make the GPW gather crawl: CH₄ on MOLOPT DZVP spends > 35 min in one V_H gather" -- FIXED 2026-11-02 (lane B, 320affe8); the row as it stood
| **CONTRACTED shells make the GPW gather crawl: CH₄ on MOLOPT DZVP spends > 35 min in one V_H gather** (lane B, 2026-11-01; S, blocks the H/C/N gate) | CH₄ in a 15 bohr box, Γ, DZVP-MOLOPT-GTH (`scripts/cp2k2bsd`, 33 functions, 7 primitives per contraction down to α 0.0217): setup 247 s (V_loc-long audit on 96³), then the first `Vee_Hartree` gather (`ForShellPairBox` inside `IntegratePotential`) ran > 35 min at 4 threads without finishing (killed; gdb stack in the lane-B session).  Our own bases are single-primitive, so the box walk has never seen a 7×7 primitive pair with a 0.02 tail.  `~/Code/qchem6-runs/CH4/` | measure first (one gather, `perf`): per-primitive-pair boxes sized by the most diffuse primitive?  CP2K contracts on the grid per primitive pair with its own radius; compare the task count, then decide (per-primitive boxes, or a contracted pair's box from its own decay) · `src/BasisSet/Gaussian/Evaluators/PG_Cart_MnD/` (`ForShellPairBox`) |
**Verdict (lane B, 2026-11-02).**  Measured by reading, not perf: the separable-contraction kernel DECLINED every contracted
shell (`MakePairPoly` returns live = false when a radial has more than one primitive), so the ground-state collocate and gather
fell back to the reference walk `ForShellPairBox`.  It sizes ONE box from the shell pair's most diffuse primitives (MOLOPT
shares 7 exponents down to 0.0217 across every shell of an element, so every shell pair's box is ~24 bohr in reach and wraps
the 15 bohr cell's images: 16 209 tasks) and evaluates all 7 × 7 primitives at every point.  The transition collocation
(`ForTransitionBoxes`, R3) already summed primitive pairs through the cube kernel, each with its own box.
`ContractPrimitivePairs` / `GatherPrimitivePairs` give the ground state the same route (the shell's level kept, so the
numbers are the walk's to the screening tier).  Gate: `M_TransitionCollocation.WalkAndContractionRoutesAgree` now also runs H₂O
dzvp, walk vs cubes 4e-13 (ρ) / 1.3e-13 (h).  CH₄ DZVP-MOLOPT then converged (pilot 12 iterations, production 11).  The
remaining cost (~80 s/iteration, ~300 s V_loc audit) is the open P row: primitive pairs on their own grid levels.

## ✅ "A molecule has no build-only step: the `Calculator` constructor runs the whole SCF" -- CLOSED 2026-11-02 (lane B); the row as it stood
| **A molecule has no build-only step: the `Calculator` constructor runs the whole SCF** (S; 2026-11-02) | crystals have `deck::Build` (its own report run '<name> build', so grids/basis show BEFORE the SCF); a molecule does not, so a client cannot see the setup without running it.  Consequence found by lane G's report audit: `pybind/qchem_bridge.cpp` `qcb_basis_info` REBUILDS the basis outside any run (facade default options, no SALC blocking, no trim) to get S eigenvalues / nFunctions -- a second, possibly disagreeing, source for what the report's `basis.perIrrep` / `basis.removed` already record | user (2026-11-02): "the GUI needs a trigger to read all setup panels and start the actual work" -- i.e. TWO calls, Build then Run, for molecules as for crystals.  Add a molecular Build (resolve + build basis + Hamiltonian under its own report run, no SCF), the facade's `Converge`/Run then reuses it; the GUI reads every setup panel (basis, grids, PP) from the build run, then starts the SCF; GUI shape (user, 2026-11-02): a BUILD button beside Run -- Build does all the pre-SCF steps and fills the setup panels; Run alone is also fine (it builds if nothing is built, reuses a Build whose spec is unchanged, rebuilds after an edit); lane G then deletes `qcb_basis_info` and reads `basis.perIrrep` from the build run · lane G's audit (2026-11-02) |
**Verdict (lane B, 2026-11-02).**  `Calculation::Prepare(setup, onIteration)` and `AtomCalculation::Prepare(Z, charge, opts, acc,
onIteration)`, the twins of `SolidCalculation::Prepare`.  Both facades' `Converge` was split into `BuildGraph` (the accelerator,
the basis in a silent `Scope("basis")`, the Hamiltonian in `Scope("grids")`, the SCF iterator in the rendering
`Section("basis")`, whose wave-function build files basis.perIrrep / basis.removed) and the iterate.  `Prepare` runs
`BuildGraph` inside its own report run "<structure ID> build", closed before it returns; the FIRST `Converge` reuses the graph
(its own run then holds only the SCF), a later one rebuilds as before; the constructors are unchanged (they build inside the
converge run, as they always did).  Done together with the PP mesh's run sequence (same defect): `Ham_PP` builds ONE PP
quadrature in its own build phase and injects it into `PP_Local` and `PP_NonLocal` (it was built lazily per term per block
inside the SCF iterator's construction, so it filed under `basis.*`), now `grids.ppQuadrature`.  UTs
`CalculationFacade.PrepareFilesTheWholeSetupInItsOwnBuildRunBeforeAnySCF` (H₂O LDA + PP: the filed build run holds
basis.perIrrep and grids.xcQuadrature / ppQuadrature / auxiliaryFit, no scf header, the observer saw no row; Prepare + Converge
equals the constructor bit for bit), `CalculationFacade.AnAtomsPrepareFilesItsSetupBeforeAnySCF`,
`CalculationFacade.APseudopotentialRunsPPQuadratureIsInGridsNotBasis`.  Found on the way: the seed build files `scf.xcRhoRoutes`
(root-anchored, `DensitySampler_Singles.C:209`) into the build run -- listed on the mesh-report remainder row.

## ✗ RETRACTED "ninja does not recompile the importers of a changed module interface (stale objects)" -- 2026-11-02 (lane B, the reporter); the row as it stood
| **ninja does not recompile the importers of a changed module interface (stale objects)** (S, a FALSE-GREEN risk; lane B 2026-11-02) | lane B changed `Calculation`'s exported class layout; the first sweep showed 23 failures that were STALE OBJECTS: A_PP.C / L_PP.C (which would not even compile against the new interface) and the facade tests (segfault on the old layout) were never rebuilt -- the C++20 module dyndep missed them.  Touching the importers fixed it.  The danger is the converse: a stale object can also PASS, so a sweep can be green on code that no longer compiles | reproduce on a toy (change an exported class's layout, check `ninja -n` lists every importer); find whether it is CMake's dyndep scanning (the `.ddi`/`.modmap` of importers) or a clang-scan-deps cache; until fixed, a lane that changes an exported LAYOUT does a clean rebuild of affected targets before its landing sweep · CLAUDE.md 'ninja rebuilds were flaky' |
**Retraction (lane B, 2026-11-02): ninja was right; the BUILD FAILED and the sweep ran anyway.**  The build log of that sweep
(lane B's background job, never read past its tail) opens with `FAILED: IntegrationTests/CMakeFiles/ITMain.dir/A_PP.C.o ...
no matching constructor for initialization of 'Hamiltonian::PP_NonLocal'` (and `L_PP.C`): the importers WERE recompiled -- and
did not compile.  ninja stopped there, so ITMain and the other test exes were never RELINKED, and the sweep, chained after the
build with `;` instead of `&&`, ran the OLD executables against the NEW shared libraries: the "undefined symbol
...PP_NonLocalC1...MeshParams" and the segfaults on `Calculation`'s new layout.  Fixing the two test files and rebuilding is what
cleared it (the touch was incidental).  Checked both ways: a toy (CMake 4.2.3, ninja 1.13.2, clang 21.1.6; a library exporting a
class, an executable importing it; change the layout and the signature, build the library alone then the exe, or both at once)
recompiles and relinks the importer every time; on the real tree, touching `src/Hamiltonian/Internal/Terms.C` makes `ninja -n`
list every one of its importers (A_PP, L_PP, the PW and GPW files).  **The real false-green risk is a sweep over a failed
build**, and it is now refused where every sweep passes: `scripts/snaprun` runs a ctest command only when `ninja -n allTests`
has no work to do (exit 3 otherwise, naming the pending work; tested on a built and a deliberately stale tree).


## ✅ Accelerator knobs unreachable from the facades (closed 2026-11-02, lane A, 536c15f3 + the Ladder-default commit)

**The row, verbatim:**

| **Accelerator knobs unreachable from the facades: the Ladder's DIIS→GDM switch (molecules) and DIIS/ladder keys (crystals)** (S; lane G / user GUI pass, 2026-11-02) | molecules: `Calculation` hands `SCFAccelerators::Factory` only {NProj, EMax, EMin, SVTol}, so the Ladder's ethresh/stall/floor/switchat cannot be set; crystals: the deck has no keys for `SolidAcceleratorOptions` (diis.Nproj, SVTol, EngageBelowFD, ladder*), so the GUI refuses them | one option struct per facade carries the ladder fields (`AcceleratorOptions`, MoleculeSetup.C:97; `SolidAcceleratorOptions` + deck keys, round-trip UT), the facade forwards them; lane G wires the GUI · lane G's note |

**Verdict.**  Molecules: `AcceleratorOptions` gains `trust`, `ladderEThresh`, `ladderStall`, `ladderFloor`, `ladderSwitchAt`, `ladderSignal`;
`ToAcceleratorJson` is the one translation `Calculation` and `AtomCalculation` hand the factory (they passed only NProj/EMax/EMin/SVTol);
`scfrun` maps its flags onto it.  The json door's tail hand-off defaulted OFF (`switchat` 0) and a converging DIIS never stalls, so a molecular
Ladder WAS plain DIIS (lane G: water and ethene LDA/dzvp, GDM never engaged); the default is now |ΔE/E| < 1e-6 (`EnergyChange`, CLAUDE.md's
rule), gated by `SCFTrace.AMolecularLadderHandsOffToGDMBelowTheEnergyTail`.  Crystals: deck key `acceleratorOptions` = `SolidAcceleratorOptions`
(`diis` {nProj, engageBelowFD, svTol, svTolRel}, `gdm` {engageBelowFD, trust, trustBackoff, trustMin, pcFloor, aufbauTol, aufbauMaxRepicks},
`ladder` {gdm {…}, eThresh, stall, floor, switchAt, signal}), forwarded to `SolidSetup::Resolve`, written to every record; `ladderStartOnGDM`
stays the facade's per-stage decision.  UTs: `Deck.AcceleratorOptionsAreDeckKeysAndRoundTrip`, `MoleculeSetup.EveryAcceleratorKnobReachesTheFactoryDoor`.

## ✅ The two AUTO-ball rows -- CLOSED 2026-11-02 (lane A, the density-ball pilot + V_loc long sized from eps); the rows as they stood

| **The AUTO density cutoff under-resolves O q6 in an O-only cell** (2026-10-23) | `densityEcut` auto = 2·α_max of the ORBITAL basis: 36 Ha for an O box (VB O, α_max 18), while the O GTH-PADE-q6 local part is sharper (the log's own `alpha_pp=8.15`).  O atom in a 16-bohr box: 36 Ha is **+27 mHa** above the converged value; 72 Ha −0.99 mHa, 144 Ha +0.14 mHa vs CP2K.  Hidden in every Mn-containing cell (Mn sets α_max = 36 → 72 Ha).  **WORSE ON A SOFT BASIS (lane B 2026-10-31, the landing sweep):** O₂ in a 16-bohr box on sipp O (α_max 2) -- auto = 4 Ha, the grid audit prints UNDER (alias 3.9e-3 vs 1e-6) and the run carries on -- lands **0.711 Ha LOW**, non-variational (−30.71018); 60 Ha −29.998793, 120 / 240 Ha −29.998767 = CP2K −29.998761 to 6 μHa (`~/Code/cp2k-runs/O2/O2_sipp_box16_*`, same basis + PP + box; PySCF −29.998770).  `GPW_O2Box.Γ_Imp_M3_eqFinite` 'matched' it only through the old 30/5 molecular mesh (−30.736); it now states densityEcut 120 with a CP2K oracle line (a54bf84e).  ⚠ panel #4 `GPW_O2Box.Γ_Imp_M3_Pulay_Anchor_Panel` still anchors −30.71018 at auto (forwarded to lane A).  The fix is lane A's C2 (the raster sized from ε, honouring the audit's UNDER) | §3 ORDER step 0 FIRST: read the auto `densityEcut` each campaign cell printed (TiO₂, FeS₂, SrVO₃, NiO, MnO₂, spinels) -- if any is O-limited, this row lands BEFORE the re-runs, else it is independent.  Fix: fold the PP's own sharpness into the auto rule (max of the orbital and PP-projector/local widths), gate: O box at auto within 1 mHa of the 144 Ha value; then re-check every O-only / light-element anchor (O₂ box: `GPW_O2Box.Γ_Imp_M3_eqFinite`) · `~/Code/qchem6-runs/O_box16/` |

| **The auto density floor ignores a local-PP FIELD sharper than the basis** (2026-10-25; the REMAINDER of "⛔ GPW `BallOnly` raster + the C = 2 density floor ALIAS tight pairs", closed 2026-11-01 by C2 step 3 -- `Records/OpenWork_History5.md`) | the raster half is cured: C2 step 3 sizes every raster from ε (pin 31, the pilot audit), `BallOnly`/`AliasFree` retired.  Still open: the auto `densityEcut` floor follows the BASIS (max 2α), not a local-PP field sharper than it -- α = 2 alone is 0.03 Ha off even alias-free; O2Box after the re-bank is still 0.106 Ha above CP2K (−30.1051713 vs −29.998761, box16, 400 Ry), attributed to this | measure the O2Box gap against densityEcut at a fixed sized raster; if it closes, add the PP field's need to the floor (max(2α_max, the PP field's G-tail at ε)) and re-bank · `src/BasisSet/Gaussian/Lattice/Imp/GPW_Evaluator.C`, `IntegrationTests/GPW/Boxes.C` |

**Verdict.**  The density ball (the G-ball the density is collocated into) was never judged: the pilot's `x + 8` reference raised the
rasters at the run's ball, so its truncation sat on both sides and cancelled.  `SolidCalculation::CalibrateRasters` now runs a nested
ladder like the Becke mesh's: the run against twice the ball at the converged D (`CompareAtFixedD(..., ballScale 2)`), the ball doubling
(`cutoffFactor`) while the Hartree term is over pin 31's target, a stated `densityEcut` honoured and reported OVER.  Every other term the
audit reads is judged too (the honest gate, controller ruling): one over target that a bigger ball cannot cure blocks SETTLED.  That
exposed the V_loc long routing floor -- the per-pair harmonic rule's fixed `vlocEps` 1e-5 re-placed over the multigrid levels as the ball
doubled, alternating ±6e-5 Ha on MnO (target 4e-5) -- now sized from the target, `GridAccuracy::VlocEps()` = eps/10 (measured margin:
the delivered term error is 1.0-1.7x vlocEps per element, 1.4-6x per cell energy, at 1e-5 and 1e-7 alike).  Evidence: Si Γ geometry,
V_loc long row 1.4e-5 at vlocEps 1e-5, 3e-8..5e-7 at 1e-7; lane B's stated-ball MnO series 250 → 320 Ha drifted 169 μHa at 1e-5 and
0.75 μHa at 1e-7 (`~/Code/qchem6-runs/MnO/lanea_vloc7_e{250,320}`), so MnO's free deck has the reference −61.303112 (±1 μHa) and its
auto cell lands −61.3031131.  O₂ box16: 106 mHa → 0.11 mHa from CP2K.  Two pre-existing pilot defects fixed beside it: the convergence
tail estimate d/(1−d/d_prev) blew up when a round re-measured an unchanged rung (now only between two different rungs), and
`PilotCost::settled` read true at the round cap.  Cost (MnO free, 4 threads): energy 463 s / 1.0 GB vs 183 s / 796 MB at the old ball,
almost all the bigger ball (the per-SCF cost scales N_G); geometry 1h22m / 3.3 GB (§4 row: the XC-mesh sampler's per-point G-sum is about
half the growth).  Remainders: the O tail row, the Becke-mesh-on-MnO-geometry row, the MnO VA (+39 μHa) and NaF (+0.82 mHa) converged CP2K-gap rows (§3).

**The third row, closed 2026-11-03 at lane A's landing (main's §3 row as it stood, verbatim):**

| **The density G-ball and V_loc-long were never judged against ε: the AUTO `densityEcut` truncates every sharp pair by a fixed 1.8 %, and the fixed `vlocEps` 1e-5 scatters ±80 μHa** (F/V; lane B 2026-11-02) -- **fix in flight, lane A** | `densityEcut` auto = 2·α_max, so the audited ball tail of the tightest pair is e^{−4} = 0.0183 in EVERY cell (MnO prints `ballTail 0.0183156` at 72 Ha exactly as H₂O does at 24 Ha).  The pilot sized the rasters to ε (pin 31) but never the ball: `auditDensity` ran with `judgeBall=false` under the comment "Hartree's 1/G² kernel suppresses the ball tail … by design" (`GPW_Evaluator.C:1160-1163`), refuted here (XC sees the truncated ρ with no 1/G²).  **Molecules** (DZVP-MOLOPT-GTH, 15 bohr Γ, Becke (60, GL 48), vs CP2K 1200 Ry, auto 24 Ha → 100 Ha): H₂O **+330 → +2.5 μHa**, NH₃ +66 → +0.5, CH₄ +11 → −0.4 (CP2K converged: 1600 Ry +1.1 μHa; XC mesh (100, GL 64) 0.1 μHa; a 20 bohr box keeps +336 μHa, so not electrostatics; decks `decks/probes/{H2O,NH3,CH4}_dzvp_molopt.json`, 3628ddcd).  **MnO AFM-II free** (`decks/MnO_AFM2_free.json`, VALENCE_LOWQ_SR; 15 iterations, ±4.4587 every arm): auto 72 / 100 / 160 / 250 / 320 / 400 Ha = −61.30328078 / −61.30319112 / −61.30311021 / −61.30314294 / −61.30331206 / −61.30317248 -- from 250 Ha the ball tail is < 1e-6, yet E scattered ±80 μHa with SCF ΔE 1e-13 and Exc within 16 μHa (Ekin −340 μHa 250 → 320): the V_loc-long routing tolerance (fixed `vlocEps` 1e-5).  Lane A reran 250 / 320 at `vlocEps` 1e-7: −61.3031121 / −61.3031128 (0.75 μHa) ⇒ **reference −61.303112 ± 1 μHa; auto is 169 μHa low** (ball + routing together).  The msite row's q7 VA drift (160 / 240 / 320 Ha) is the same scatter.  Distinct from the O-q6 row above (PP sharpness; its fix would not cover MOLOPT H₂O, where the orbital pairs set α_max) | lane A: every term gated against ε (the ball judged, the pilot sizing `densityEcut`), `vlocEps` derived as ε/10 instead of fixed.  Gates: the three probe decks with `densityEcut` removed within 3 μHa of CP2K; `decks/MnO_AFM2_free.json` at default within ε of −61.303112; re-judge every anchor that moves (pin 10).  Close to history at lane A's landing · logs `~/Code/qchem6-runs/{H2O,NH3,CH4}/*_dzvp_molopt*.log`, `~/Code/qchem6-runs/MnO/ball_MnO_AFM2_free_*.log`, `lanea_vloc7_e*`, CP2K `~/Code/cp2k-runs/{H2O,NH3,CH4}/` |

⚠ **CORRECTION to that row's wording:** "refuted here (XC sees the truncated ρ with no 1/G²)" is WRONG on the mechanism.  XC reads ρ[D]:
under the cusp-deficit default that holds at the fixed point, and the linear D-mixing and GDM routes read it directly.  The ball enters
through the G-space quadratures, Hartree and V_loc long.  The `x + 8` audit missed it because its reference kept the run's own ball, so
the truncation sat on both sides and cancelled.  The false comment (`GPW_Evaluator.C:1160-1163`, and the DensityGridAudit doc comment) is
gone; CleanCode D-FALSE-CONTRACT (1) records it.

**Gates.**  `decks/MnO_AFM2_free.json` at default: −61.30311314, 1.1 μHa from the reference −61.303112 (ε 4e-5): MET.  The probe decks with
`densityEcut` removed (lane A runs `~/Code/qchem6-runs/<m>/lanea_AB_<m>_dzvp_molopt.{json,out}`, ε = 1e-5 default) -- the gate table below.  `vlocEps` is now `GridAccuracy::RigorousVlocEps()` (ε, the per-pair RELATIVE bound of the harmonic routing rule, no S prefactor)
divided by `vlocRoutingEta` (the measured calibration: max 6 per cell, 1.7 per element, × ≥ 1.5 margin, rounded to 10; deck
`solid.accuracyCalibration.vlocRouting`), combined in `VlocEps()` only; a stated `tolerances.vlocEps` wins; the run report prints
rigorous, calibration, result and source (`Deck.AVlocRoutingCalibrationReachesTheEvaluatorAndAStatedVlocEpsWins`).

| probe (DZVP-MOLOPT-GTH, 15 bohr Γ, Becke (60, GL 48)) | auto ball (old) | stated 100 Ha | **lane A auto** | ball settled | ball's own delivered (cf vs 2·cf) | wall / RSS (4 threads) |
|---|---|---|---|---|---|---|
| H₂O vs CP2K −17.1824875 | +330 μHa | +2.5 | **−13.3 μHa** (−17.18250083) | cf 4 (48 Ha) | 1.47e-5 | 1h06 / 0.75 GB |
| NH₃ vs CP2K −11.7016477 | +66 | +0.5 | **−0.75** (−11.70164845) | cf 4 | 1.25e-6 | 2h00 / 0.69 GB |
| CH₄ vs CP2K −8.0351296 | +11 | −0.4 | **−1.2** (−8.035130806) | cf 4 | 8.3e-7 | 2h45 / 0.79 GB |

NH₃ and CH₄ meet the 3 μHa gate; **H₂O does NOT**: it lands 13.3 μHa below CP2K, inside its own target (ε·N = 3e-5) and the size the
ball audit itself predicts (1.47e-5 at cf 4 vs 8; the stated-100 Ha run sits 15.8 μHa above it).  At the default ε the pilot is RIGHT to
stop there: the 3 μHa gate asks for ε ≈ 1e-6 on H₂O.  (Wall: the three ran serially beside a sweep; per-SCF cost at cf 4 is the §4
sampler row.)


## ✅ "No GTH valence basis covers H, C or N: organic molecules cannot take the pseudopotential path" -- CLOSED 2026-11-03 (lane B); the row as it stood

**The row, verbatim:**

| **No GTH valence basis covers H, C or N: organic molecules cannot take the pseudopotential path** (user via lane G, 2026-11-01: benzene + PP is refused) | the sipp* / valence_lowq* sets in BasisSetData cover O, Si, F, Na, Al, Mn, Li, Ni, V, Sr, Ti, Fe, Co, Cr, Cu, K, S only, so SOLID² refuses benzene with PP ticked (correctly: a refusal, not a substitution) | lane B: import MOLOPT DZVP/TZV2P-GTH for H, C, N (and check O against the existing set) into BasisSetData (a CP2K → .bsd converter, the reverse of bsd2cp2k); gate: benzene or CH₄ on the PP path matches CP2K with the same basis + GTH PP.  GUI side (lane G): the refusal names the uncovered elements.  **2026-11-01 (lane B):** `scripts/cp2k2bsd` (88a89bca) and H q1 / C q4 / N q5 in `gth-lda-valence` + their seeds (f21ad3c6) are built; **2026-11-02, GATE PASSED for H and C:** CH₄ in a 15 bohr box, Γ, DZVP-MOLOPT-GTH + GTH-PADE q1/q4, spherical -- CP2K −8.0351296 (1200 Ry; 800 Ry −8.0351292), ours −8.0351407 on a converged Becke XC mesh ((60, GL 48) −8.0351412, (60, GL 64) −8.0351412, (100, GL 48) −8.0351407): 11 μHa absolute, 2 μHa/atom, 8 μHa of it in Exc.  The default Becke (40, site-adapted 29) is 52 μHa short on CH₄ (−8.0350893).  Committed: `BasisSetData/dzvp_molopt_gth.bsd` (H C N O, the gate in its preamble), `decks/probes/CH4_dzvp_molopt.json`.  **N and O GATED 2026-11-02 at a stated densityEcut 100 Ha** (3628ddcd): CH₄ −0.4, NH₃ +0.5, H₂O +2.5 μHa vs CP2K; the old CH₄ 11 μHa and the auto-cutoff gaps were the density ball (§3 row 'The density G-ball and V_loc-long were never judged').  **TZV2P-MOLOPT GATED 2026-11-02** (f4060639, `BasisSetData/tzv2p_molopt_gth.bsd`, same recipe): CH₄ −0.4, NH₃ +0.6, H₂O +2.6 μHa vs CP2K.  **BENZENE GATED 2026-11-03** (af3b9999, 18 bohr box, same recipe): −37.6867871 vs CP2K −37.6867742, −13.0 μHa = 1.1 μHa/atom (Exc −9.4 of it) · `BasisSetData/`, `scripts/bsd2cp2k`, `scripts/cp2k2bsd` |

**Verdict.**  DZVP-MOLOPT-GTH and TZV2P-MOLOPT-GTH for H C N O are in `BasisSetData/` (`scripts/cp2k2bsd`), with H q1 / C q4 / N q5 in
`gth-lda-valence`.  Same-basis gates vs CP2K 1200 Ry (15 bohr Γ, GTH-PADE, spherical, Becke (60, GL 48), stated densityEcut 100 Ha):
DZVP CH₄ −0.4, NH₃ +0.5, H₂O +2.5 μHa; TZV2P CH₄ −0.4, NH₃ +0.6, H₂O +2.6 μHa; benzene (DZVP, 18 bohr) −13.0 μHa = 1.1 μHa/atom.
Probe decks `decks/probes/{CH4,NH3,H2O,C6H6}_dzvp_molopt.json`, `{CH4,NH3,H2O}_tzv2p_molopt.json`.  The auto densityEcut gap
is the open §3 density-ball row (fix in flight, lane A).  Remainder (lane G): the SOLID² refusal names the uncovered elements.

## ✅ "The cfg column flags occupation jumps on CH₄ almost every iteration" -- FIXED 2026-11-03 (lane B, b0b78a74); the row as it stood

**The row, verbatim:**

| **The cfg column flags occupation jumps on CH₄ almost every iteration** (user via lane G, 2026-11-03) | CH₄ run in C2v: t2 → A1 + B1 + B2, exactly degenerate; the `*` (occupation jump) marks most iterations, the user expects none.  Lane G's reading: reordering among degenerate cross-irrep levels flips the per-irrep occupation.  ⚠ VERIFY FIRST: CH₄ is closed-shell a1² t2⁶, so all three t2 partners are FULLY occupied and a swap among them cannot change per-irrep occupations -- if `*` still fires, the detector is comparing something else (level ORDER, or a degenerate VIRTUAL pair).  CONFIRMED 2026-11-03 (lane G, from the user's console orbital dump): the run was neutral, UNPOLARIZED HF, so a spin-polarized run is ruled out | reproduce on the CH₄ probe and print what the detector compares; then either (a) the detector ignores swaps within the degeneracy tolerance (pin to `MergeTol`, see the ε inventory §4), or (b) the aufbau orders degenerate cross-irrep levels stably.  A real occupation change must still be flagged · `src/WaveFunction/` (occupation / aufbau), `src/SCFIterator/Imp/SCFIterator.C` (the cfg cell) |

**Verdict.**  Reproduced with `scfrun --mol CH4 --model HF --sym` (C2v; `--mol CH4` and `--sym` added for it): `*` on most rows.  What
the detector compared: an ENERGY-ORDERED label string, e.g. `(1a₁)²(2a₁)²(3a₁)²(1b₂)²(1b₁)²` → `(1a₁)²(2a₁)²(1b₁)²(3a₁)²(1b₂)²` --
the three full t2 partners (3a₁, 1b₁, 1b₂) reordered on noise, no occupation moved.  Neither reading in the row: it was LEVEL ORDER
among occupied levels.  The O₂ triplet golden's two `*` (iterations 2-3) were the same artefact, an ↑ level crossing a ↓ level.  Fix
(neither (a) nor (b)): the cfg compares the aufbau's own decision, per irrep block (wave-function block order) each orbital's rounded
occupation in block order (`OccupationsByBlock`, `SCFIterator.C`); the merged level table is not used (a MergeTol host is whichever
level came first).  Tests: `SCFTrace.ADegenerateClosedShellAcrossIrrepsNeverFlagsCfg` (CH₄ C2v, no row flags),
`SCFTrace.AnElectronMovingBetweenIrrepsFlagsCfg` (NO doublet: the π* electron moves b₁ ↔ b₂ on iterations 2-3 and still flags).
Notes: no natural run tried flags now (N₂, CO, O₂ triplet / singlet, C₂, B₂ with symmetry; atoms B C O Al Sc V Cr Fe Cu polarized),
and a kT = 0 metal does not hop either: the solid fills every k-block with the same count (Na q1 fcc k333, 1 electron per block).


## ✅ "GDM never engages on a symmetry-blocked molecule whose electrons span several irreps" -- FIXED 2026-11-04 (lane B, da50a531); the row as it stood

**The row, verbatim:**

| **GDM never engages on a symmetry-blocked molecule whose electrons span several irreps** (user, 2026-11-03, CH₄ C2v HF via the GUI) | the ladder hands DIIS → GDM at |ΔE/E| 1.9e-9 and GDM declines in EVERY block: "the occupied density is NOT this minimizer's leading 5 orbitals (Tr(D'P_block)=6)" (a₁), "=2" (b₁, b₂), then retreats to DIIS for the rest of the run.  Cause (read, `SCFAccelerator/Internal/Imp/SCFAcceleratorGDM.C:69,99`): each irrep's GDM gets `occ` = the RESERVOIR's electron count (10, the whole molecule: the aufbau floats electrons across irreps), so `itsNocc = itsNel/g` = 5 in every block, while the a₁ block actually holds 3 doubly-occupied orbitals and b₁/b₂ one each.  The check is right; its expected count is wrong.  ⚠ The message also names the WRONG cause ("a MOM or Fermi-smeared occupation") -- neither is present (CleanCode D-FALSE-CONTRACT candidate).  The hops the user suspected were the cfg-column artefact (fixed 6aa96d65), unrelated | take the block's occupied count from the IDEMPOTENT D' itself (`itsNocc = round(Tr D' / g)` when `idem`), not from the reservoir; keep the leading-block check (it still catches MOM / smearing); correct the message to say which count it expected and from where.  UT: CH₄ C2v HF engages GDM at the hand-off and converges; a MOM run still declines.  Sweep + panel (SCF path) · `src/SCFAccelerator/Internal/Imp/SCFAcceleratorGDM.C` |

**Verdict.**  Three defects, the second and third hidden behind the first:
1. **The block's occupied count** (the row's cause): `itsNocc` came from the Create `occ` = the RESERVOIR count (10 for CH₄).  Now
   `UseFD` reads it off the idempotent D' (`itsNocc = round(Tr D'/g)`, beside the capacity g it already read); the reservoir count
   is no longer used.  The leading-block check stays and still catches a MOM (non-aufbau) pick; its message now says what it
   compared ("Tr(D')/g = N occupied, but Tr(D'P_leading) = x of g·N") and names the non-aufbau pick as the cause, not "MOM or smearing".
2. **An empty (or full) block vetoed the step**: CH₄ C2v has an empty a₂ block, and the composite steps only when EVERY block steps.
   A block with nocc = 0 or nocc = n now steps PASSIVELY (diagonalise F', no rotation), and a composite RejectStep counts only the active blocks.
3. **The held line-search fill used the reservoir count** (latent; reached for the first time once 1 and 2 let GDM engage): the
   trial fill `HeldOccupationPolicy` put PrescribedBlockN (10) in every block, giving E +55.8 Ha and "Matrix sizes do not match".
   The orbitals cannot supply the count because `UpdateOrbitals` rebuilds them unoccupied (reading them gave a dead-gate [F,D] = 0).
   `CompositeWF` now records each block's electron count after every unheld fill (`itsLastBlockN`), and a held fill reuses it.
   A held fill with no record throws.

**Result.**  CH₄ C2v HF (`scfrun --mol CH4 --model HF --sym`): the Ladder hands DIIS → GDM at iteration 8-9, stays on GDM to
convergence with the energy non-increasing, E = −40.194456980543 (DIIS-only −40.194456980544), and no DECLINING line.
Tests: `SCFTrace.AMolecularLadderEngagesGDMOnASymmetryBlockedMolecule` (Ladder vs DIIS on CH₄ C2v: all GDM after the hand-off,
energy monotone, |ΔE| < 1e-8); `SCFAccelerator.TheBlockCountIsReadOffTheDensityNotTheReservoir`,
`.AnEmptyBlockIsPassiveAndDoesNotVetoTheStep`, `.AMomOccupationStillDeclines` (D' on orbitals 0 and 2 still declines).
Sweep: short 1263/1263, long 10/10, anchordiff 0 moved.  Panel+periodic 24/25: the one red is TiO₂ k222 at 62 vs a budget of 49, the
open pilot-budget row (66 on main-4b4a6641).  Its accelerator is Null, so this change is not involved.

**The CLAUDE.md claim "GDM now engages on unpolarized (occ=2) runs too" (2026-10-01) was verified on single-block runs only**:
`WaterPureGDM` (no symmetry, energy only, the hand-off "checked by hand"), the folded-doublet UT (one `Irrep()` block), and B UHF.
Before da50a531, no symmetry-blocked molecule with electrons in more than one irrep had ever run GDM.


## The ρ̃ sampler, step 1 (lane A, landed ac66be2d, 2026-11-04) -- the design note, verbatim

### Lane A — ρ̃ sampler design note (OpenWork §4 step 1), 2026-11-04

lane-a = main 3400d501 merged (clean, no conflicts).  Design only; no code yet.

#### What is actually being sampled (the call path, measured)

Both of the MnO-geometry buckets are the SAME kernel, `FourierMixCD::operator()(const rvec3vec_t&)`, a direct
per-point G-sum (folded half-space, per-axis phase tables, one complex MAC per folded G per point):

| bucket (`lanea_ballcost_geometry.out`) | calls | s/call | total | what is sampled |
|---|---|---|---|---|
| `XC-mesh rho sampling (matrix-free density)` | 122 | 11.6 | 1415 s | the WHOLE mixed ρ̃, both spins (`DensitySampler_Singles.C` matrix-free branch: a mixed density with no exact source) |
| `XC-mesh rho sampling (all iterations)` self | 281 | 2.45 | 689 s | ρ[D] by the Φ GEMM **plus** the N4 cusp-deficit correction ρ̃_mix − ρ̃[D], which `FieldMixer::Present` builds as a `FourierMixCD` over the same ball and `FieldProjection().Project(*corr)` G-sums at every Becke point |

N_r = 31 664 Becke points (after the tail drop), and N_G is the density ball (72 → 160 Ha takes the cost from 1.82 to 6.51 s/call, ∝ N_G).
So cost = N_r · N_G/2 complex MACs per channel, which is O(N_G·N_r).

Side question to settle while I'm in there: **why 122 calls take the matrix-free branch at all**, since the cusp-deficit route should give every mixed
density an exact source.  Candidates: Pulay-extrapolated densities, or the pilot's audit/ladder SCFs.  If it's the Pulay path, its exact source
is missing and that's a pin-28 question (XC reads ρ[D]).  I'll report it as a finding and won't fold it into the sampler change.

#### Route: type-2 NUFFT.  Reusing the levels' collocated ρ is REJECTED

**(b) The levels' collocated ρ: rejected.**
- The multigrid levels collocate ρ[D] (the pair scatter) on RASTER nodes.  What the XC mesh needs is the MIXED field, or its correction,
  at BECKE points, which are off-raster.
- Getting a raster value onto an off-node point is an interpolation.
  - The only exact interpolant of a band-limited raster is the G-sum itself.
  - A local polynomial or Lagrange interpolant has an error that is not band-limited and has no ε-bound: it rings at the cusps, which is pin 1's
    wrecking ball.
- The levels also don't hold ρ_mix: the mixer's field lives in G.  So (b) is either inexact or collapses into (a).

**(a) Type-2 NUFFT: chosen.**
ρ(r) = Σ_dm c(dm) e^{2πi dm·s}, with s = fractional coordinates of r (G = B dm, so G·r = 2π dm·s).  That's a standard 3-D type-2 NUFFT on the
integer lattice dm, for ANY cell (triclinic included), with no Cartesian assumption.  Steps:
1. **Deconvolve:** c'(dm) = c(dm)/φ̂(dm).  O(N_G).
2. **FFT** onto an oversampled grid n_a = σ·(2·m_a+1), σ = 2.  This uses pocketfft through `qchem.FFT` (`src/Math/FFT.C`), with real output because ρ is real.
3. **Interpolate:** each point gathers the w³ grid values nearest it, weighted by the SEPARABLE kernel φ(s_1)φ(s_2)φ(s_3).  The per-point weights are
   3·w numbers and are cached per mesh: the Becke points are fixed for the run, and so is the ball.

Kernel: the "exponential of semicircle" φ(z) = exp(β(√(1−z²) − 1)), β = 2.30·w (FINUFFT's kernel).  The error is ≈ 10^{1−w} relative to ‖c‖₁.
The Gaussian kernel is the fallback: a closed-form bound, but about 2× the width for the same digits.

Pin 1 check:
- Nothing truncates a lattice sum.  The output is the SAME band-limited series as the G-sum, to a stated ε.
- The kernel's compact support is a property of the kernel by construction, not a cut of a field.  Its error is its Fourier alias tail, and that
  is exactly what the bound measures.
- It adds no Gibbs content beyond what the series already has.  The cusp-deficit route already keeps the cusps on ρ[D] (the Φ GEMM) and samples
  only the smooth correction.

#### Dispatch: the point set answers for itself (added 2026-11-04, user requirement)

**A fact first, because it changes what "untouched" can mean.**
- Today the uniform cell mesh has NO inverse-FFT path for a ρ̃-mixed density.
- `DeltaFit_IBS::Overlap(f)` (`src/BasisSet/DeltaFit_IBS.C:144`) calls `f(mesh.Points())` on BOTH meshes, so the uniform XC mesh
  (`UnitCell::CreateIntegrationMesh`, cellKind Uniform: n³ fractional MIDPOINTS) went through the same direct G-sum as Becke.
- The paths that ARE inverse FFTs are the PW fit (`PlaneWaveFit_IBS::Overlap`, G-space) and the raster XC route (`GetRhoOnGrid`).
  Neither calls `FourierMixCD::operator()(points)`, so neither is touched by this change.
- So the uniform mesh GAINS the exact inverse FFT here.  It is not "kept": it did not have one.

**Who holds what.**
The sampler's client is the δ fit basis (`DeltaFit_IBS`, via `FieldProjector::Project` → `OrthogonalFit` → `Overlap(f)`).  It holds a
`FitQuadrature` (= `qcMesh::FoldedMesh`), which holds a `shared_ptr<const qcMesh::Mesh>`.  It does NOT know the mesh kind, and it must not.
The field it is handed is a plain `ScalarFunction<double>`.  So the dispatch needs two halves: the POINT SET makes the sampler, and the
FIELD chooses whether to use one.

**The design (two virtuals, no kind switch anywhere):**
1. **qcMath, a new data-free face `PointSampling`:**
   - `virtual const rvec3vec_t& Points() const = 0;`
   - `virtual std::unique_ptr<FourierSampler> MakeFourierSampler(const FourierBox&) const;`
   The DEFAULT returns the NUFFT sampler on `Points()`.  `FourierBox` = the reciprocal basis B (G = B·dm) and the dm index box.
   `FourierSampler::Sample(terms) → rvec_t` is values on MY points, in MY order.
2. **`qcMesh::Mesh` implements `PointSampling`.**
   - The uniform raster's override cannot be a subclass: `CreateIntegrationMesh` returns `Mesh` BY VALUE, and copies are everywhere,
     so a subclass slices.
   - So the override travels as a SAMPLING STRATEGY OBJECT the BUILDER installs.  `Mesh::MakeFourierSampler` forwards to it, and a
     null strategy means the default (NUFFT).
   - `UnitCell::CreateIntegrationMesh`, the uniform branch, installs `RasterFourierSampling{n, half-voxel offset}`.  That strategy
     returns an inverse-FFT sampler.
   - The inverse FFT is EXACT on the midpoint raster for ANY n: e^{2πi k·(j+½)/n} is n-periodic in k, so each k is accumulated into
     bin (k mod n) with its half-voxel phase.  It is the same series, no approximation, and no σ or w.
   - Becke and every other builder install nothing, so they take the NUFFT default.
3. **The field's half, `ScalarFunction<double>`:** `virtual rvec_t Sample(const PointSampling& ps) const`.  Its default is
   `(*this)(ps.Points())`.  `FourierMixCD` overrides it with `ps.MakeFourierSampler({B, box})->Sample(itsRho)*itsScale`.  So nothing
   ever asks a mesh what kind it is, or asks a field whether it is a Fourier series.
4. **The client:** `DeltaFit_IBS::Overlap(f)` calls `f.Sample(*mesh)` instead of `f(mesh->Points())`.  That is a one-line change, and
   every non-Fourier field takes the default, bit-identical to today.

**Dependency direction:**
- qcMath holds `PointSampling`, `FourierSampler`, the NUFFT and the FFT.
- qcMesh implements the face (qcMesh → qcMath, as today).
- Structure (`UnitCell`) installs the raster strategy (it already builds the mesh).
- BasisSet (`DeltaFit_IBS`) calls the face.
- ChargeDensity (`FourierMixCD`) overrides the field's half.
- Nothing points upward, and `FourierMixCD` names only qcMath faces.

**Design point for the user:** `Mesh.C` documents itself as "a plain value type with no virtuals ... No polymorphism".  This gives it
one abstract face (`PointSampling`) and one held strategy.  The strategy keeps it a value type (copies keep their sampling, nothing
slices), but it does gain a vtable.  The alternative, to put the face on `FoldedMesh` (what `DeltaFit_IBS` holds), only moves the
vtable, because the raster layout still has to be recorded where the points are built.

**Gates (unit tests):**
- NUFFT vs the direct G-sum on a Becke mesh: the `KerkerMix.BatchedSamplerEqualsTheDirectSeries` pattern, moved onto a real
  `MakePeriodicBeckeMesh` point set.
- The uniform raster sampler vs the direct G-sum on `CreateIntegrationMesh`'s uniform mesh, to round-off.  It must also be the FFT
  sampler: a counting stub sampler proves the strategy, not the NUFFT, answered.
- **"The uniform path is untouched (bitwise)" holds for every NON-Fourier field** (default `Sample` = `f(Points())`, bitwise).  For a
  ρ̃-mixed field the uniform mesh changes from the direct sum to an exact FFT, so equality there is to round-off, not bitwise.  A bitwise
  uniform gate for ρ̃ is only possible if the uniform mesh keeps the direct sum.  Say if that is what the user wants.

**Where step 1 stands (honest):**
- I had coded step 1 before this requirement arrived.  The NUFFT now sits INSIDE `FourierMixCD::operator()(points)`, so it serves
  both meshes, and the sweep of that is running now.
- The NUFFT module (`src/Math/NUFFT.C`) and its unit tests carry over unchanged.  Its width rule is verified to deliver its tolerance
  at w = 4..14, after a sizing fix: n is sized from max|k|, not from the box's extent.
- The dispatch is a restructure of where the call is made, so I'll rework it into the design above and resweep before committing.
  The current sweep stays as evidence that the NUFFT delivers 0 moves.

#### Accuracy against ε (pin 31, CLAUDE.md "rigorous ≠ calibration")

- **Rigorous**, in its own function with its derivation in the comment: ‖δρ‖_∞ ≤ E_ES(w,σ) · ‖c‖₁, where E_ES is Barnett's 2021 aliasing bound for
  the ES kernel.  Then the consumed measure:
  - single-point: |ΔE_xc| ≤ ‖δρ‖_∞ · Σ_i w_i |v_xc(r_i)|, which must be ≤ ε per atom;
  - forces/geometry: max|ΔH_ij| ≤ ‖δρ‖_∞ · max_ij Σ_i w_i |f_xc(r_i)| |φ_iφ_j|, which must be ≤ ε per element.
  Both prefactors are integrals the quadrature already answers, so no new face is needed.  From them, invert for the smallest w.
- **Calibrated**, a named η = delivered/bound measured on the first call of a run by a direct G-sum on a point subsample.  It's an audit, and the run
  report prints the rigorous w, η, the w used and the delivered error.  It's exposed as an expert knob, beside `vlocRoutingEta` in `GridAccuracy`
  (`GPWTolerances.C`), and combined with the rigorous value in ONE visible place.
- A STATED width or tolerance is honoured and reported against ε.

#### Landing in two commits, so the move batch is attributable

1. **NUFFT at near-machine accuracy** (w sized for a relative 1e-13).  Expect 0 anchor moves at 1e-10 against the fc106a15 baselines.  Gates:
   - a unit test of the NUFFT against the direct sum (random coefficients and points, triclinic cell, error ≤ bound) in `src/Math/tests`;
   - a unit test of `FourierMixCD` batched vs pointwise in `src/ChargeDensity/tests`;
   - the MnO gate bit-close (≤1e-10) to the G-sum.
   The cost even at this width is about 31 664·13³ ≈ 7e7 MACs.
2. **w sized from ε** (Rigorous + η).  This is the real ε-sizing, and its moves at ~ε are re-judged per pin 10 as a batch, separately from the speedup.

#### Expected cost (MnO, 160 Ha ball, per channel per call)

| | today | NUFFT, w = 13 (step 1) | NUFFT, w ≈ 7 (ε=1e-5, step 2) |
|---|---|---|---|
| per-point work | N_G/2 ≈ 15k MAC | w³ = 2197 | 343 |
| FFT, about 74³ oversampled | — | ~10 ms | ~10 ms |
| estimate | ~3 s | ~0.15 s | ~0.03 s |

That's 20–100× on these two buckets.  The 1415 + 689 s on the geometry run would drop to tens of seconds, which is about half of the per-SCF growth
the density ball cost.  Bit-identical across thread counts: the interpolation is a per-point gather, and the FFT is serial or deterministic.  The
gradient comes for free when a GGA needs it (a type-2 NUFFT with iG weights), so `FourierMixCD::Gradient` stops being a throw then, not now.

#### Files

- NEW `src/Math/NUFFT.C` (`qchem.NUFFT`, beside `qchem.FFT`): `Type2Plan(index box, σ, w)` and `Sample(points as fractional coordinates, coefficients)`.
  Weights are cached per point set.  Also the ES kernel, its φ̂, and the Rigorous bound function.
- NEW `src/Math/tests/NUFFT.C`, added to an existing UT exe (`UTMath`), with no new exe.
- `src/ChargeDensity/Imp/FourierMixCD.C`: the batched `operator()` goes through the plan.  The direct sum stays as the reference (the audit, and
  the pointwise op).
- ~~`FieldMixer.C` hands a plan in~~: not needed.  The plan is cheap to build per call (deconvolution is O(N_G), and the per-point weights
  are 3·w kernel evaluations), so nothing is cached and nothing is threaded through the mixer.
- Dispatch (above): `src/Math` (the `PointSampling` / `FourierSampler` faces), `src/Mesh/Mesh.C` (implements them, holds the strategy),
  `src/Structure/Imp/UnitCell.C` (the uniform branch installs the raster strategy), `src/BasisSet/DeltaFit_IBS.C` (`f.Sample(*mesh)`),
  `src/Math/ScalarFunction.C` (the default `Sample`).
- `src/BasisSet/Gaussian/Lattice/GPWTolerances.C`: the NUFFT width as Rigorous + Calibrated (step 2).
- `src/ChargeDensity/Internal/Imp/DensitySampler_Singles.C`: report keys (w, bound, η, delivered), written cursor-relative.
- Keep-out files: none touched (no pybind/, Pins, or QueueCampaignPlan).

Unless you or the user redirect, I start step 1 on your go.

#### Side finding: the 122 matrix-free calls are NOT a pin-28 defect

They come from the convergence residual, `LoopDriver.C:90`: `ResidualDensities` presents the in/out pair WITHOUT an exact source by
design, and measures Δρ on the Becke quadrature every iteration.  That is 60 iterations × 2 plus the seeds, which makes 122.  XC never sees
these densities, so there is no OpenWork row.  (A 2× lever is to sample in − out once, since the residual is linear, but the NUFFT makes
it moot.)

## ✅ The run record files the fit bases (2026-11-04, lane B, 6a0b913f)

**The row, verbatim:**

| **The run record does not file the FIT BASES** (user via lane G, 2026-11-04, GUI Basis tab) | a molecular DFT run (CH₄ LDA, DZVP) files `basis/{name, nFunctions, perIrrep}` for the orbital basis and `grids/auxiliaryFit` for the fit's mesh, but neither the Hartree ρ fit basis (A1_coul, `BasisSet/Gaussian/PG_Cart/Imp/IrrepBasisSet.C:228`) nor the Vxc fit (δ on the XC mesh by default, or A1_exch) appears anywhere in the record | file them under `basis` as `fits: [{role, name, nFunctions}]` (role "Hartree ρ fit" / "Vxc fit"), written CURSOR-RELATIVE by the code that creates each fit, inside the caller's basis Section (report = run sequence); every facade (atom / molecule / solid: the GPW plane-wave fits too).  The GUI's Basis tab (qchem-GUI 775dfe2) already reads `basis.fits` · `src/BasisSet/` (CreateCDFitBasisSet / CreateVxcFitBasisSet), the facades' basis sections |

**Verdict.**  The row's placement (`basis.fits`) was overruled twice the same day.  First: the Hamiltonian builds the fits, because only it knows whether a run needs one, so the sequence stays and the basis context does not get them.  Then the user found `grids.hamiltonian.fits` odd and ruled the tree: a top-level `hamiltonian`, each mesh filed in construction order just before the term that needs it, and each term filing its own fit basis.

- The three facades' `Scope("grids")` around the Hamiltonian build is `Scope("hamiltonian")`.  A molecule or atom now files no `grids` at all; a solid's `grids` keeps what is built before the Hamiltonian (`ladder`, `densityEcut`, `cutoffFactor`, `vlocEps`, the audit rows, `latticeSums`) and the still root-anchored `boxTasks`.
- `BuildTermFit` (`Hamiltonians.C`) opens `Hartree` / `Vxc_DFT` around the fit build and files `hamiltonian.<term>.fitbasis: [{role, name, nFunctions}]`.  A fit's own mesh or grid lands in the term (`hamiltonian.Hartree.auxiliaryFit`, `.densityFit`, `hamiltonian.Vxc_DFT.vxcFitGrid`), which also ended two auxiliary fits sharing one key under Vxc = Auxiliary.
- `UnitCell::EmitUniformGridReport` is cursor-relative, so `densityFit` / `vxcFitGrid` move with their context.  That exposed two fit bases that are not the Hamiltonian's: the plane-wave seed's and the G-space mixer's, now `seedDensity.densityFit` and `densityMixer.vxcFitGrid`.  On a Becke run the mixer's was the only `grids.vxcFitGrid`, which read as the Hamiltonian's.  The HF SAD bootstrap's sibling Hamiltonian files under `seedHamiltonian`, a path no check has exercised at run time.
- `Name()` on a Gaussian auxiliary fit is its file (`A1_coul`, `A1_exch`); `BasisSetID` is untouched.

Tests: `FacadeMatrix` (every cell: each `hamiltonian` member is a mesh with points or a term with complete `fitbasis` rows), `CalculationFacade.EachAuxiliaryFitFilesInItsOwnTerm`.  Sweep: 1279/0 short, 11/0 long, 0 anchor moves against the branch's previous sweep (`GPW_NaF.Γ_GeometryRunSizesItsBeckeMesh_Long` flickers 33/34 iterations at dE = 0 between main sweeps, independent of this change).  `qviz/gridinfo.py` moves in lockstep on its own branch (lane G).

## ✅ HF needs no mesh (2026-11-04, lane B, 73e92020)

**The row, verbatim:**

| **HF needs no mesh: its Δρ gate should come from D** (user 2026-11-04: "HF should have no mesh!"; found by lane G in the GUI's Grids tab) | D-MINDRHO (2026-10-22) made Δρ the L1 distance per electron on a real-space quadrature; a Hamiltonian with none (HF, 1-electron) falls back to a default-MeshParams mesh built only for the gate (`SCFIterator.C:288-320`; CH₄ 30 radial × L5 = 1,692 points, no ε link) | USER RULING: when the Hamiltonian has no real-space quadrature, the gate is the S-METRIC D norm, √Tr(ΔD S ΔD S) per electron, and NO mesh is built (`residualMesh` goes, with the D-MINDRHO fallback).  Basis-invariant: it equals the Frobenius ΔD norm in an orthonormal basis, the invariant form of the RMS(ΔD) other codes print.  The Δρ columns need NOT be comparable between HF and DFT, so label the column for what it is, and re-judge the HF gate's default value (L2-type, so its numbers differ from L1); HF anchors may stop an iteration earlier or later, re-judged as stopping-tolerance moves.  DFT unchanged · `src/SCFIterator/Imp/SCFIterator.C` (ResidualPerElectron), `src/SCFIterator/SCFParams.C` |

**Verdict.**  Built to a second user ruling the same day (V-INTERFACE-TIERS: `DeltaRho` + `DeltaRhoLabel` replace `RealSpaceL1Distance`).  The first design kept a capability query on the hub; the user rejected it as Ask, not Tell.  `tHamiltonian::DeltaRho(in, out)` answers the per-electron residual and `DeltaRhoLabel()` titles it; the NaN signal and `SCFIterator::ResidualPerElectron` are gone, and the iterator neither branches nor sees a mesh.

- A Hamiltonian holding a real-space quadrature measures the L1 distance on it, titled `Δρ`, unchanged.  One without (HF, the 1-electron and Dirac test models, Vxc=Auxiliary DFT) measures √Tr(ΔD S ΔD S)/N, titled `‖ΔD‖`, and builds no mesh.  The Vxc=Auxiliary case includes the pseudo-atom SCFs behind the +U projectors, so a solid's log can show both titles.
- `tDensityMatrixDistance` (`qchem.ChargeDensity`) is the D-side face, `tRealSpaceResidual` (`Hamiltonian/Internal`) the quadrature side.  Blocks' squares add.
- **The default stays 1e-4, no new knob.**  Near the gate the D norm reads 0.4-2.3× the L1 on HF H₂O, CH₄, N₂, CO, O₂ triplet, Be, B, Ne, Fe; at the first L1 < 1e-4 it reads 3e-6..1.2e-4.  Record at `SCFParams`.

**Measured against main-e54c99e7** (short 1283/0, long 11/0).  Counted from SCF trace rows, because `anchordiff` printed 0 (it could not see these until `042e06d3`).  Stopping-tolerance moves only: 9 tests take one more iteration, none fewer; over 481 runs compared on their last row the largest energy move is 1e-12 Ha, one print digit.

| test (instances) | iterations | energy, Ha |
|---|---|---|
| `A_HF_U` He (BSpline Low, Medium; BSpliner Medium) | 12 → 13 | -2.8616774411 .. -2.8616799918 |
| `A_HF_U` Be (same three) | 13 → 14 | -14.5729965418 .. -14.5730231252 |
| `A_HF_P` Li (BSpline, BSpliner Medium) | 19 → 20 | -7.4327508213, -7.4327509009 |
| `MoleculeSession.ACarriedStep…` water HF, 3 runs | 94 → 95 in all | -76.0229320021 |

No solid and no quadrature DFT run moved.  No panel case is HF.  The `_Panel` cases in the short tier did not move; the `_Panel_Long` cases were not run.  Their solid SCFs keep the quadrature L1, and their only changed gate is the +U pseudo-atom's (Mn and O), which did not move in the long tier (`GPW_MnO2…RefusesAnAliasedFirstIterate_Long`).

**The trap it found.**  `dynamic_cast` from a virtual base to a public virtual face returns null, silently, on libstdc++ when the face is declared BEFORE a non-public non-virtual base sharing that virtual base (reproduced standalone; libc++ is correct).  It made every DFT run print `‖ΔD‖`, and only the solid golden caught it.  The face now sits after the base, with the reason at `PWTerms.C`.  A text scan of the 318 classes in `src` found no other instance; it is a heuristic, not a compiler check, validated against the pre-fix shape.

## ✅ `anchordiff` counts molecular and atom iterations (2026-11-04, lane B, 042e06d3)

It summed `iters=`, which only solids print, so 73e92020's 9 iteration moves read as 0 moved.  It now also compares the SCF trace rows, keeping both counts because they differ: the rows add seed and pseudo-atom SCFs, and the `PW_*` prototypes print no trace.  The summary line gives how many tests carry an energy and an iteration count (283 of 1277 short tests, was 117).

**Did an earlier "0 moved" hide anything?  No.**  Rerun over the 2026-11-04 baselines, tol 1e-10: the six steps of the main chain from main-6fa69b0d to main-e54c99e7, plus nine lane sweeps against their base, 15 short and 13 long comparisons: no test moved on rows alone.  All seven mains give 7141 trace rows over 281 tests, so the count is live on every log and the iteration counts did not change.  What the old tool did flag is unchanged: `GPW_NaF.Γ_GeometryRunSizesItsBeckeMesh_Long` flickering 33/34, and `GPW_NaF.Γ_Becke_Imp_eqUni` (1.8e-9 Ha), `GPW_NaF.Γ_Imp_eqExactResume_Panel` and `GPW_Si.Γ_Becke_Imp_Kerker_CP2K` (1-2e-10 Ha).

## ✅ The ρ̃ sampler, step 2: the NUFFT width sized from ε (2026-11-04, lane A, a183196b)

**What landed.**  The width is the smallest w with η·`Type2::Bound`(w)·‖c‖₁ ≤ τ, combined in `NUFFTSampler::Load`.  τ is set once from the seed, as the minimum over the consumers the run has: XC energy (target/∫|v_xc|), XC matrix (Cauchy-Schwarz on |f_xc|) and the SCF residual (κ_R·gate·N/2∫1).  A run with no target (eps 0) keeps the fixed step-1 width.

**Rulings (user and controller, 2026-11-04).**  Set everything before the iterations and report problems during them: τ never changes inside an SCF.  The `samp/τ` column is the per-Load audit against the direct series, flagged `!` over 1.  The ONE tightening happens at the next Hamiltonian build, tighten-only and once per run, and is reported.  A stage that keeps its Hamiltonian, or a restart into a new object, is report-only.  κ_R = 0.1 is a margin, not a measurement.

**The calibration.**  The first cut, η = 1/30, came from a synthetic series (delivered/bound 1/80..1/47).  The full sweep then read `samp/τ` peaks of 4.4 (Si Γ Becke Kerker), 2.9 (NaF), 2.2 (MnO) and 1.4 (TiO₂ k222), so routine runs went over target and tightened, and Si ended over.  The column saw-tooths: it falls with ‖c‖₁ at fixed w and jumps when w drops a step, and at that jump the sizing is exactly met, so delivered/bound = η × peak = 0.147 at most.  Times a 1.5 margin, rounded up: η = 1/4.  At 1/4 the sweep peaks at 0.81 with no over-target run, so the tightening is exercised only by `SolidState.AnOverTargetSamplerIsFlaggedAndTightenedOnceAtTheNextSCF`.

**Anchors, pin 10** (merged tree against main-0f69df88; logs `lane-a-step2d_*`).  Short, 2 moves, both Becke + ρ̃: `GPW_NaF.Γ_Becke_Imp_eqUni` −1.8e-9 Ha and `GPW_NaF.Γ_Imp_eqExactResume_Panel` +2e-10 Ha, each about 4.4e-6 Ha by bound (`samp/τ` · τ · P_E).  Long: `GPW_NaF.Γ_GeometryRunSizesItsBeckeMesh_Long` 33 → 35 iterations, ΔE 0.  Uniform, PW and molecular paths: 0 moves.  The panel has no same-commit baseline; against the older 4-thread lane-a-ball5 log (pre step 1) 3 tests moved, and the largest, β-MnO₂ Kerker+Pulay −5.3e-7 Ha, is an eps-0 run stopped at its 40-iteration bound with `samp/τ` at `----`, so the width did not size it.

## The Becke ladder's ~3e-5 is not a floor: it is L=47's angular error, and the ladder ends too low (2026-11-05, lane A)

**Question** (controller): the pilot's Becke climb reads about 3e-5 and never settles on MnO and LiF.  Is that a floor, and from what?  It drives the 23 mesh rebuilds of the MnO geometry run.

**Answer.**  Not a floor, on MnO.  At a fixed converged D, the error is all in the angular degree L, and it falls to about 1.3e-6 by L = 65.  The ladder's top rung is (120, GL 53), whose own error is about 1e-5, so the pilot's rung test cannot pass with margin.  LiF has no split yet: the numbers here are MnO only.

**Tolerance and radial split.**  MnO geometry cost deck, `accuracy` 0, one converged D at (100, GL 47), fixed-D `xcMeshAudit`, max|ΔH_ij| of the XC term:

| reference | beckeEps 1e-6 | beckeEps 1e-10 |
|---|---|---|
| (160, 47) radial only | 5.11e-7 | 5.08e-7 |
| (100, 65) angular only | 2.391e-5 | 2.391e-5 |
| (160, 65) both | 2.391e-5 | 2.391e-5 |
| (120, 53) | 2.457e-5 | 2.457e-5 |
| (140, 59) | 3.052e-5 | 3.052e-5 |

So `beckeEps` is ruled out for this quantity (unchanged to 4 digits), and nR = 100 is converged to 5e-7.  That also caps anything non-angular, sampler noise included, at about 5e-7.

**The angular series.**  nR fixed at 100; `Tr(DΔH)` summed over both spin channels; `sNormDH` as defined at `GridAuditTerm`.  The first L = 65 row measures L = 53's error, not L = 65's:

| base | ref | max\|ΔH\| | Tr(DΔH) | sNormDH | max element |
|---|---|---|---|---|---|
| 47 | 53 | 2.46e-5 | -4.7e-6 | 1.05e-4 | Mn d α = 7.92, diagonal, \|D_ij\| 2.1e-5 |
| 47 | 59 | 3.05e-5 | -3.2e-6 | 1.11e-4 | same, on its AFM partner |
| 47 | 65 | 2.39e-5 | -8.2e-7 | 1.05e-4 | same |
| 47 | 77 | 2.33e-5 | -3.2e-7 | 1.12e-4 | same |
| 65 | 53 | 9.98e-6 | -3.9e-6 | 9.4e-5 | Mn d α = 3.72, diagonal, \|D_ij\| 4.0e-4 |
| 65 | 77 | 1.29e-6 | +5.0e-7 | 1.33e-5 | same |
| 65 | 89 | 1.63e-6 | +4.4e-7 | 1.26e-5 | same |
| 65 | 101 | 1.29e-6 | +4.1e-7 | 1.13e-5 | same, on its AFM partner |

Reading:
- Error against the finest references: about 2.3e-5 at L = 47, 1e-5 at L = 53, 1.3e-6 at L = 65; roughly ×0.4 per ΔL = 6, from those three points.  L = 59 is at least 7e-6, inferred from one element's differences with assumed signs.
- Any floor is at or below about 1.3e-6, under the 1e-5 target.
- At base 47 all four audits pick one element up to the AFM mirror, so 2.46 / 3.05 / 2.39 is not a max over different elements.  It is real scatter of about 0.7e-5 on top of a much larger L = 47 error.  An early reading of "slow, irregular convergence" was wrong.
- The D-weighted trace is 5 to 70× below max|ΔH| at L = 47.  The geometry gate stays max|ΔH| ≤ ε per element; `trDdH` and `sNormDH` are report-only (pins 19/20).

**The partition matters.**  beckeOrder 4 at (100, 47) against L = 65 / 77 reads 3.71e-5 (up from 2.39e-5 at order 3), `sNormDH` 3.7e-4 (up from 1.05e-4), and the largest element moves to a diffuse Mn d (α = 0.38, majority spin, |D_ij| 0.13) that the density does see.  ΔE against L = 65 grows from 6e-7 to 6.9e-6 Ha.

**Cause: not established.**  At order 3 every max element is a diagonal Mn d in that Mn's minority spin channel (8 of 8 audits), which suggested v_xc^σ ~ ρ_σ^(1/3) being sharp in angle where ρ_σ is small.  The order 4 result shows a second, partition-driven source, so that is at most part of the story.  A first guess, tight functions on neighbouring atoms, was wrong: both functions sit on one atom.

Runs: `~/Code/qchem6-runs/MnO/lanea_ladderfloor_*`.  Measures: d0e8bcb0.

## The Becke mesh's error, axis by axis: rule alignment, radial floor, partition order (2026-11-05, lane A)

Continues the section above.  MnO AFM-II and LiF, ε = 1e-5 per element, one converged D per table, runs `~/Code/qchem6-runs/{MnO,LiF}/lanea_*`.  Plain meshes (`xcMeshSymmetric:false`), no fold.  Lebedev above degree 35 ran on a measurement patch (`MnO/lanea_lebedev_measure.patch`), not on main.

**Aligned Lebedev carries an extra error that rotation removes.**  MnO's mesh was Gauss-Legendre above 35 because `LebedevMenu` stops at 434 directions, not for a symmetry reason.

| nR 100, order 3 | points | angRot 0 | 0.5 | 1.1 |
|---|---|---|---|---|
| Lebedev 35 | 115k | 4.0e-4 | 8.6e-5 | |
| Lebedev 41 | 157k | | 1.7e-5 | |
| Lebedev 47 | 204k | 6.3e-5 | 8.1e-6 | 1.3e-5 |
| Lebedev 53 | 259k | | 6.0e-6 | 5.8e-6 |
| Lebedev 65 | 386k | 4.7e-6 | 2.4e-6 | 1.9e-6 |
| GL 47 | 303k | 2.4e-5 | 1.9e-5 | |
| LiF Lebedev 47 | 100k | 1.0e-4 | 7.0e-6 | |
| LiF Lebedev 53 | 127k | | 4.6e-6 | |

Two sources: an alignment alias (largest element a diffuse s) and a tight-d angular error (Mn d, α = 7.92 or 3.72, |D_ij| small) that remains and sets the rung.  A 0.05 bohr displaced Mn at Lebedev 53 reads 5.96e-6, unchanged.

**A cubic-harmonic measure ranks the energy error, not max|ΔH|.**  M(θ), the rotated rule's quadrature of unit A1g harmonics above its degree, weighted e^{-0.1(l-L)}, needs no SCF (`MnO/cubicM.py`).  Lebedev 47:

| θ | √M | \|ΔE\| | sNormDH | max\|ΔH\| |
|---|---|---|---|---|
| 0 | 0.097 | 3.6e-5 | 7.9e-4 | 6.3e-5 |
| 1.1 | 0.0245 | 8.0e-6 | 1.6e-4 | 1.3e-5 |
| 0.5 | 0.0167 | 1.4e-6 | 7.8e-5 | 8.1e-6 |
| 0.32 | 0.0113 | 1.2e-6 | 5.2e-5 | 9.5e-6 |
| 0.12 | 0.0097 | 2.7e-7 | 6.3e-5 | 1.1e-5 |

θ = 0.32 and 0.12 were predicted before they were run.  The trace with D is close to site-invariant and a single tight-d element is not, which fits.  A free rotation axis reached the same best M as the fixed axis.

**Radial floor at L = 65** (|nR 100 − reference|):

| ref nR | MnO max | MnO sNormDH | LiF max | LiF sNormDH |
|---|---|---|---|---|
| 40 | 1.1e-4 | 4.3e-3 | 3.9e-4 | 2.9e-3 |
| 60 | 2.8e-5 | 3.8e-4 | 1.1e-5 | 1.8e-4 |
| 80 | 1.9e-6 | 3.9e-5 | 9.3e-6 | 1.9e-5 |
| 120 | 2.3e-7 | 3.6e-6 | 2.2e-7 | 1.8e-6 |

`sNormDH` falls about ×10 per step on both; LiF's max jumps with the worst pair.  In L the two measures are about equally smooth, and `sNormDH` is the more angle-sensitive.

**Partition order.**  `BeckeCutoff` iterates k+1 times, so the code's order 2 is Becke's published three-iteration scheme.  Order 2 at (100, 47) reads 2.42e-5 / 2.36e-5, no gain over order 3, and equivalent sites differ by 6e-7 relative at 40/29.  Order 4's excess is angular, not a floor: GL 65 reads 2.2e-6 on MnO, but rotated Lebedev reads 1.2e-5 (53) and 2.4e-6 (65) on MnO, 2.9e-5 and 1.35e-5 on LiF.

Mesh build, one build each, counts independent of load:

| mesh | order | images/pt | P-set/pt | `BeckeCutoff` calls | build |
|---|---|---|---|---|---|
| 100/65 | 3 | 1020 | 28.9 | 2.97e10 | 146, 148 s |
| 100/65 | 4 | 309 | 4.8 | 1.31e9 | 8.3, 6.0 s |
| 40/29 | 2 | 17270 | 615 | 1.13e11 | 458 s |
| 40/29 | 3 | 1051 | 30.6 | 1.67e9 | 6.9 s |
| 40/29 | 4 | 307 | 4.9 | 7.15e7 | 0.36 s |

The cause is the shell loop's `newPB<eps` stop and `inPSet` test (`src/Structure/Imp/UnitCell.C:243-249`).  No weight is lost: at order 4, `beckeEps` 1e-8 leaves Sum(w) unchanged to 8 digits, and Sum(w) reaches V/4 = 74.088 at 120/89 (74.08803; order 3 74.08800), so its 100/65 deficit (74.08758) is quadrature.

**Symmetric runs.**  `angRot` never reaches `MakeInvariantAngularMesh`.  Imposed MnO at degree 47: 2342 directions, 622416 points, 26554 after a 23.4× fold, 3.8e-6 against its own degree 53.  The rule exists at 53 and fails at 59 for this 12-op site group.

### The ladder's gates (2026-11-05, lane A)

Both gates are full geometry runs from Auto at ε = 1e-5, 4 threads, one displaced atom: `~/Code/qchem6-runs/{MnO,LiF}/lanea_ladder_geometry.{json,out}`.

| | MnO | LiF |
|---|---|---|
| settles on | 100 / Lebedev 53 rotated | the same |
| pilot rounds, re-convergence iterations | 3, 6 | 1, 0 |
| angular, L 53 against L 65 | 5.3e-6 | 3.4e-6 |
| radial, nR 100 against 120 | 3.1e-7 | 1.3e-7 |
| Becke builds in the run | 22 | 9 |
| wall | 4354 s | 1381 s |

The old walk on MnO took 3327 s and 23 builds and never settled: it ended NOT SETTLED on 100 / GL 47.  **The ladder's estimate was wrong: it said about 15 builds and about 2550 s.**  The run is 31% dearer in wall and 34% in CPU than the old walk.  The estimate counted one build per rung, but a pilot round builds the run's mesh, both references and the ball's reference, and a re-convergence builds the mesh again.  Most of the old walk's builds were also far cheaper than the entry rung, at 32k to 185k points against 259k, so mesh build per call went from 31 s to 62 s.  The rounds are now set by the density ball (factor 2, 4, 8), not by XC.  OpenWork carries the row on the repeated builds.

The displaced point moves by 1.8e-6 Ha between the two meshes (E −61.3031147 against −61.3031165), and dE by 4.7e-7.

**Lebedev 59 was measured and left out.**  MnO 5.4e-6 / 4.1e-6 at the two angles beats L 53 only slightly, and LiF at 8.7e-6 is worse than L 53's 4.6e-6, so it buys nothing over 53.  The ladder uses 53, 65, 77 and 89 (GL above the Lebedev menu), and the audit reference for L 53 is L 65.

The first LiF attempt stopped in pre-flight, because its deck stated rasters beside an accuracy target.  With those removed it ran as above.

### The pilot's two references (2026-11-05, lane A)

The row "rebuilds an identical Becke mesh 8 times" named the repeated build.  The loop was the defect, so no cache was added.  A round built four references: raster, angular rung, radial rung, ball.  The raster and ball references built the run's own mesh and compared it with itself, and the two rung references held rasters and ball fixed.  On a Becke mesh only the delta fit is admitted and it samples rho from D, so XC depends on the mesh alone (every Exc row of those two audits read exactly 0 in all 3 MnO rounds), and every other term depends on the rasters and ball alone.  So the raster reference now carries the angular rung and the ball reference the radial one.  Every audit still runs at the final D.  An admitted PlaneWave fit on Becke would break the separation; the comment at the site says so and Si's gate checks the raster half.  The ball half has no test of its own: it rests on the Exc rows above and on the gates' identical output.

| gate | mesh lines in the run | wall | pilot output |
|---|---|---|---|
| MnO geometry | 22 -> 16 (stage 15 -> 9) | 4354 -> 2665 s | identical, run id aside |
| LiF geometry | 9 -> 7 | not comparable (ran beside the panel) | identical |

**The 1689 s is mostly load, not this change.**  The two MnO runs saw different boxes: the identical work before the first geometry audit took 1284 s then, 879 s now, and collocate 8.96 against 6.67 s a call.  Scaling by that 1.35-1.45 puts the change's own saving at about 450-620 s, under the 900 s predicted beforehand.  No A/B on one load was run.  Sweep against main-9ed28468: short 1299/0, long 11/0, 0 moved; `SolidSession.GeometryRunPicksAndSizesTheBeckeMesh_Long` 2113 -> 1573 s, `GPW_NaF.Γ_GeometryRunSizesItsBeckeMesh_Long` 1978 -> 1495 s, same caveat.  Peak RSS unchanged at 3.1 GB, though each reference now holds a raised raster and a finer mesh together.

**Molecular PP terms in closed form ✅ (2026-11-05, lane S, `lane-s-pp-analytic`).**  `PP_Local` and `PP_NonLocal` now ask the block's `Orbital_PP_IBS` (Gaussian short part, erf long part as a 3-centre Coulomb integral against the Gaussian core charge, Gaussian-Y_lm projectors), in Cartesian and spherical, a SALC block forwarding to its raw basis; a Gaussian molecular PP run builds no PP mesh.  The mesh stays for atomic radial blocks.  TeF₆ GTH q6/q7 against the converged -153.4084029984: 80_29 from -6.11e-4 to -2.21e-5, which is the audited XC error (-2.19e-5), and 150_47_gl from -5.7e-6 to -4.0e-7; wall time and RSS unchanged.  Pin 10: `M_DFT.F2_PP` moved +4.2e-5, from 5.7e-5 to 1.5e-5 off PySCF, and `F2_PP_AuxiliaryFit` the same.  `Si2_PP_U.LargeSeparation` -9.6e-2 is a two-iteration bounded iterate of a pair that never converges: its Si atom agrees to 1.4e-11 and the pair's first iterate to 1.1e-5, and iteration 2 amplifies that.  `OSi_PP_U` runs 26 iterations, not 16, and lands 1.4e-5 lower, from a first iterate 2.3e-4 apart.  It did NOT close the spherical NaN row: that run still dies with no PP mesh.

Original row: | **Molecular PP terms are quadrature, solids' are analytic: a structure gap** (user 2026-11-05) | GPW assembles the local PP from the analytic form factor and the KB projections analytically (`GPW_Evaluator`, `ProjectOntoGaussianYlm`); the molecule's `PP_Local` / `PP_NonLocal` integrate both on a Becke mesh (`MolecularPseudopotentialPlan.md` §3, "Path A", which claimed the mesh "nails it").  TeF₆ on GTH-q6: the default mesh is −6.1e-4 Ha off its best value, worse than all-electron; lane B's fixed-density audit will say how much is these terms | if the audit confirms it: take the molecular terms to the same analytic forms (Gaussian short part, erf long part, Gaussian-Y_lm projectors), which removes a grid from ε's inventory.  They are static, so this is accuracy, not run time · `src/Hamiltonian/Internal/Imp/Hamiltonians.C`, `GPW_Evaluator.C` |


## 40/29 on an energy run, and the box's 9× (lane A, 2026-11-06)

**Which runs reach the aligned rule.**  `ResolveImposition` (`Imposition.C`) decides.  An imposed run, and a free run with `xcMeshSymmetric` true (the default), take the site-adapted mesh, never the aligned rule.  A free run with `xcMeshSymmetric` false takes the plain mesh, aligned unless `angRot` is stated: every `SolidSession`, every deck `displace` path (both require it), `IntegrationTests/GPW/LiF.C:27`, `NaF.C:300,345`, `src/Calculation/tests/SolidSession.C`, and the 7 `decks/probes/*_molopt.json`.  The ladder rotates only above degree 35, so its rungs 29 and 35 are aligned.  Si-like systems under Auto, and the Becke veto, run the uniform raster and have no angular rule.  Molecules: plain, aligned, order 2, `mhl_m` 3.

**40/29 at each run's own converged D**, against a GL reference ((100,53) on MnO and NaF, (150,53) on TeF₆), ε = 1e-5:

| run | points | max\|ΔH\| | ΔE | ΔE / ε·N | wall |
|---|---|---|---|---|---|
| MnO plain | 31,664 | 1.062e-3 | −4.857e-4 | 12 | 8:57 |
| MnO rotated 0.5 | 31,840 | 1.118e-4 | +1.618e-4 | 4.0 | 8:31 |
| MnO site-adapted | 97,256 | 2.847e-4 | +3.964e-5 | 1.0 | 23:41 |
| NaF plain | 15,928 | 1.120e-4 | −6.829e-5 | 3.4 | 3:21 |
| NaF rotated 0.5 | 16,016 | 5.981e-5 | −4.482e-5 | 2.2 | 3:14 |
| NaF site-adapted | 41,440 | 6.401e-5 | −5.079e-5 | 2.5 | 5:42 |
| TeF₆ plain | 63,620 | 1.435e-4 | −1.333e-4 | 1.9 | 15:02 |
| TeF₆ rotated 0.5 | 64,152 | 5.404e-5 | −3.910e-5 | 0.56 | 13:35 |
| TeF₆ site-adapted | 202,184 | 7.023e-5 | −5.934e-5 | 0.85 | 34:09 |

ε·N is 4e-5, 2e-5, 7e-5.  Walls ran beside other jobs, so read them as rough.  Rotation is free and beats the plain rule on every row.  Site-adapted costs 2-3× the wall and does not beat rotation on max\|ΔH\| anywhere; its one better ΔE, on MnO, is a single sign-changing number.  Decks: `~/Code/qchem6-runs/{MnO,NaF,TeF6}/energy40/`.

**The 9× is the Becke order.**  The molecule ran order 2 and `mhl_m` 3 (`MoleculeSetup.C`), the box order 3 and `mhl_m` 2 (`BeckeXCParams`).  One change at a time on the box at (80,29), which is the row's question:

| box at (80,29) | points | vs (200,35) max\|ΔH\|, ΔE | vs (150,53 GL) max\|ΔH\|, ΔE |
|---|---|---|---|
| as run: order 3, m 2 | 127,980 | 6.704e-5, −6.744e-5 | 8.754e-5, −8.791e-5 |
| `beckeEps` 1e-10 | 129,432 | 6.704e-5, −6.731e-5 | 8.754e-5, −8.788e-5 |
| Cartesian | 127,980 | 6.658e-5, −6.550e-5 | 8.694e-5, −8.538e-5 |
| `mhl_m` 3 | 115,210 | 6.146e-5, −6.357e-5 | 8.196e-5, −8.417e-5 |
| rotated 0.5 | 128,908 | 1.534e-5, +5.270e-6 | 1.249e-5, +1.033e-6 |
| **order 2** | 134,504 | **7.647e-6**, −1.471e-6 | 9.201e-6, −3.497e-6 |
| order 2, m 3 (the molecule's mesh) | 121,038 | 7.436e-6, −2.052e-5 | 8.991e-6, −2.249e-5 |
| order 2, m 3, rotated | 120,812 | 4.741e-6, −1.945e-5 | 4.763e-6, −1.923e-5 |

The molecule read 7.36e-6, ΔE −2.19e-5, as an XC-only fixed-density audit (the PP matrices never entered, so the analytic PP landing does not change it).  The box on the molecule's mesh reads 7.4e-6, ΔE −2.05e-5: no box effect is left.  The dropped tails were never the cause: at `beckeEps` 1e-10 the box still drops 39,688, because those points carry no weight.  The error needs both the aligned rule and order 3, since rotation or order 2 alone removes most of it; why they combine is not measured.

**Order 2 is not a general cure.**  NaF plain 40/29: 7.63e-5, −5.46e-5 (order 3 1.12e-4, −6.83e-5); rotated 5.79e-5, −3.80e-5.  MnO plain: 8.11e-4 but ΔE −7.13e-4, worse than order 3's −4.86e-4 (first audit only; stopped, as the second audit was not needed).  And the periodic partition pays for it: TeF₆ (80,29) 1,264 s to build against about 58 s, NaF 40/29 1:32:39 of wall against 3:21, because the softer cutoff widens the image series the screen must sum.  `beckeOrder` stays 3.

**The audit's reference carried the same error.**  Every mesh above that is converged gives one number: run minus ΔE against (150,53 GL) is −153.403944 on order 3 plain, order 3 rotated, and order 2.  The aligned (200,35) sits 2.05e-5 off it, the rotated one 4e-6.  `xcRef` copies the run's `angRot`, so a plain run's Lebedev reference is aligned.  This confirms the audit's sign too, on all three materials.

**Box against molecule, closed.**  Box at converged XC −153.4039436; add back V_long −5.2e-5 and Hartree −2.8e-6 from the pilot's audit: −153.4038888.  The exact-J spherical molecule at 200_53_gl reads −153.4038870.  They agree to 1.8e-6, where `TeF6EpsilonReport.md` §6 had 2.5e-5 from the aligned reference.  That molecule number predates the analytic PP and was not rerun.

Original rows, verbatim:

| **Does the energy default carry the aligned-Lebedev error?** (lane A's ladder note, 2026-11-05) | aligned Lebedev is 5× worse than rotated at L=35 on MnO, ΔE 2.4e-4 against ε·N = 4e-5, and 40/29 and 60/35 are aligned Lebedev.  But a free run with the default `xcMeshSymmetric` true uses the site-adapted rule, and rotation only reaches a plain mesh, so the affected runs are not yet known | first list which runs reach the aligned rule, and measure 40/29 itself.  Only then decide on rotating it, perhaps with an M-chosen angle (M ranks \|ΔE\|); that moves anchors, so its own batch under pin 10 · `BeckeXCParams`, `AngularFactory.C` |

| **A box's XC error at a nominal Becke mesh is 9× the molecule's at the same mesh, and the raster pilot does not size that mesh** (lane B, 2026-11-05, from TeF₆ in a 20 bohr cube, GTH-LDA, DZVP-MOLOPT-SR-GTH, ε 1e-5) | The pilot settles every raster term inside ε·N and leaves `XC L0` at 0, so `xcMesh` stays at its default (40,29): against (200,35) that is ΔE −1.13e-4 (1.6× ε·N) and max\|ΔH\| 1.23e-4 (12× ε), a miss only a stated `xcMeshAudit` shows.  At a stated (80,29) the box reads max\|ΔH\| 6.7e-5, worst on Te d; the molecule at (80,29) reads 7.4e-6 against 400_77_gl.  The two are not the same mesh or basis: the box drops 24% of its points as tails (`beckeEps` 1e-6, 127,980 against 168,688) and is spherical, the molecule Cartesian.  Cause unmeasured | rerun the box at (80,29) with `beckeEps` 0 (or far below 1e-6) and Cartesian, one change at a time; then decide whether the pilot should size the XC mesh.  Record: `~/Code/qchem6-runs/TeF6/TeF6_report.md` §6 |

**Multipole's ρ̃ leg and its `lMax` guard ✅ (2026-11-06, lane S, `28eae5f9b`).**  Cause: ρ̃ synthesized onto the mesh lost charge, 30× the mesh's error, unmoved by L and falling 10× with nR.  ρ̃_A is now integrated on its own complete shells with unpartitioned weights (`SiteMultipoles::OwnShellOverlap`), where Y_lm is exactly orthonormal, so ρ̃'s charge is the mesh's and the diagnostic is right by construction.  Water 80/29: +530 → +32 μHa, δ's level; TeF₆ PP 80/29 +540 μHa (δ +542).  The bound is rigorous: 2·lMax ≤ the angular degree, `MultipoleLMaxBound`, refused by `AdmitCoulomb`.  The two loosened oracle tolerances are tightened to 5e-5.  The rows' claim "flat in l" was premature: see the open row on multipole Vxc.

Original rows:

| **Multipole's coarse-rung error is located but not explained, and its charge diagnostic cannot see it** (user question 2026-11-06) | same potential and SCF as δ × Poisson: on TeF₆ PP 80/29 Ekin, Een and Exc agree to every printed digit, and only Eee differs, 347.15030 against 347.14392 (6.4 mHa, before the radial-map fix `b0f1ea7e`), so it is all the energy's ρ̃ leg.  Flat in l (water 8-20 to 0.03 mHa), so not l truncation.  `HartreeChargeError` reads the δ mesh charge, 3.347e-5 on both routes, so a multipole run reports ratio 6.9 while its real error is about 13× that | **Multipole stays a real option, and its Eee must be right (user 2026-11-06: δ being better is not known to be universal).**  Lane S, after its TeF₆ table: measure ρ̃ − ρ at the mesh points (its integral, where it sits, by shell and by site) at fixed D, then nR alone and L alone; fix the cause; report ρ̃'s own charge on the multipole route · `src/BasisSet/MultipoleFit_IBS.C`, `src/Mesh/SiteMultipoles.C` |

| **Multipole `lMax` has no guard against the angular degree** (lane S 2026-11-06) | on `CoulombFit::Multipole`, `lMax` too high for the mesh aliases: water at 80/29 is flat to 0.03 mHa for l = 8-20, then 5 mHa out at l = 24, silently.  The route's own ρ̃ leg needs the shells to resolve it, so a user can reach this | derive the bound from the rule's degree, keep any measured margin a separate named calibration, refuse above it with an Outcome in `AdmitCoulomb` · `src/Hamiltonian/Imp/Factory.C` |

**The aligned rule leaves the default ✅ (2026-11-06, lane A).**  `BeckeXCParams` now rotates a Lebedev rule by 0.5, every ladder rung rotates, and `XCAuditReference` never gives an aligned reference (a run stating `angRot` 0 keeps its rule and is still audited against a rotated one).  It reaches only the plain mesh; site-adapted and imposed runs are bit-identical.  (40,29) stays the energy ballpark with no energy-stage climb, under the "H before E" ruling.

What rotation gives up, measured on the rule against its own C4z image at the converged D (temporary probe, not committed; the aligned control reads 6.7e-16): NaF 40/29 max|ΔH| 9.6e-6, ΔE 3e-12; NaF 60/35 5.5e-6, 3e-10; TeF₆ box 40/29 1.65e-5, 2e-9.  In a NaF session with F at ±0.1 bohr on each axis, the rotated rule splits the axes by 2.0e-7 Ha on a curvature of 2.7e-5, and the ± mirror holds to 2e-9 (aligned 9e-10).  So exact cubic equality is lost at about ε on H at this mesh, under the rule's own error (5.4e-5 TeF₆, 6e-5 NaF).

Anchors, by anchordiff against main-0b0626aa at tol 1e-10, final sweep: 0 of 1317 short tests and 1 of 14 long ones moved (a first sweep moved one short test, below).  `GPW_LiF.Γ_Becke_XCMeshAuditReadsTheCurvatureError_Long` re-judged under pin 10 against GL (80,48): curvature minus the audited mesh error is 1.22e-5 aligned, 1.245e-5 rotated, and Etot minus ΔE agrees to 1e-6; max|ΔH| falls 2.1e-3 to 2.0e-4 and the mesh error on the curvature 1.97e-5 to 6.8e-6.  The gate now pins that difference too.  `SolidSession.SessionSizesItsRastersOnMatrixElements` states a deliberately coarse Lebedev 5, which inherited the rotation (Etot +8e-2 at 12 directions): it now states `angRot` 0 and matches the baseline.  A deck stating a low Lebedev degree inherits the rotation the same way; below 29 the rotated rule is unmeasured.

The health audit is dropped.  One rung up, rotated, on the TeF₆ box is about 60 s, 48 s of it the mesh build: a third of a 3:00 stated-raster run, about 4% of the 23:41 pilot run.  That misses the 5% bar on the run it would cost most, and a stated `xcMeshAudit` already does it.  It read well: (60,35) gave 5.37e-5, −3.66e-5 where (150,53 GL) gave 5.40e-5, −3.91e-5.

Original row: | **The energy default still carries the aligned-Lebedev error on the plain route, and `xcMeshAudit`'s Lebedev references carry it too** (lane A, 2026-11-06) | 40/29 measured on MnO, NaF and the TeF₆ box.  On the plain route rotation costs nothing and cuts max\|ΔH\| 2-9× and \|ΔE\| 1.5-3.4×; site-adapted and imposed runs do not reach the aligned rule.  An audit reference at degree 29-35 copies the run's alignment, so (200,35) was 2e-5 off on TeF₆.  No route meets max\|ΔH\| ≤ ε at 40/29 (5-106×), which under "H before E" is not a defect of the energy default | proposal with the controller: rotate the plain rungs below degree 36, rotate audit references, report one health audit, no energy-stage climb · `XCPolicy.C`, `Deck.C` `xcRef`; record `doc/Records/OpenWork_History5.md`, "40/29 on an energy run" |

## CP2K MnO at matched accuracy: no cutoff meets the H target (lane A, 2026-11-06)

MnO AFM-II, the 118-function VA span, free, kT 5e-3, both codes serial and both stopping at max|ΔP| 1e-8 (rule 3f).  CP2K `mpirun -np 1`, `~/Code/cp2k-runs/MnO/lanea_time_c{576,2304}`, REL_CUTOFF 60, Broyden.  qchem `~/Code/qchem6-runs/MnO/match/`, Kerker/Pulay, `QCHEM_OPENMP_THREADS=1`, 99% CPU.

**CP2K has no matched cutoff for H.**  At one fixed density, max|ΔH_ij| against 3200 Ry reads 1.08e-3 at 1152 Ry, 2.66e-4 at 1600, 4.34e-4 at 1800, 3.71e-4 at 2000, 2.19e-4 at 2304: no decay past 1600, a floor 20 to 40 times ε.  REL_CUTOFF changes nothing.  The worst element is the diagonal of index 89/106, O's last s by my reading, not verified.  Off the diagonal the maximum is 1 to 2e-4.  This is the same floor our uniform XC raster showed on Si, and CP2K's XC is on a uniform raster, but the cause in CP2K is unmeasured.  So the rows below are the energy match and the best H CP2K reaches.

| run | max\|ΔH\| | Etot (Ha) | steps | wall | setup | s/step | peak RSS | load |
|---|---|---|---|---|---|---|---|---|
| CP2K 576 Ry, the energy match | 1.4e-2 ᵃ | −61.30305970 | 116 | 1587 s | 9 s | 13.6 | 0.64 GB | 5–7 |
| CP2K 2304 Ry, the best H | 2.2e-4 | −61.30305343 | 119 | 2749 s | 12 s | 23.0 | 3.9 GB | 2–5 |
| qchem, grids stated | 5.3e-6 | −61.30305473 | 18 | 1523 s | 246 s | 70.9 | 2.8 GB | 1 |
| qchem, the pilot sizes the grids from nothing | 5.3e-6 | −61.30305473 | 18+10+4 ᵇ | 7508 s | | | 3.5 GB | 7 → 1 |

ᵃ Against 2304 Ry, r240, at fixed density.  ᵇ The H pilot's own SCFs; its 7508 s includes the 777 s energy run the deck does first, and 3 audit rounds.  The rest of that run is one displaced point, 1328 s, 17 iterations.

CP2K's energy ladder 144/288/576 Ry gives −61.30332518, −61.30309458, −61.30305970, limit about −61.303054: 576 Ry is 5.7 μHa off it, and 2304 Ry is 1.3 μHa from us.  The qchem H figure is the audit's XC angular term against one rung up; Hartree is 1.1e-7, the density ball 3.4e-7.  The two H columns are measured differently: CP2K's against its own higher cutoff, ours against the pilot's reference.

**Reading.**  With grids known, a qchem H-sized run costs what CP2K's energy match costs, and 0.55 of its best-H run, at an H error 40 times below that floor.  The win is entirely the step count.  Per step CP2K is 3 to 5 times cheaper, and 116 Broyden steps against 18 Pulay steps is a mixer difference I did not try to tune away, so a better CP2K mixer would move this.  A single run that pays for its own sizing costs 2.7 times CP2K's 2304 Ry wall; the pilot pays once for a series that shares a grid set.  qchem's own energy default is not in the table because it does not match: 40/29 here is −61.3028931, 1.6e-4 off, 4 times ε·N, as already measured above (777 s).

Walls are not quiet-box numbers for CP2K.  qchem's 61 s/iteration held from load 7 to 1 in the pilot, and an earlier CP2K 576 run took 2015 s at unknown load against 1587 s here, so read CP2K's walls to about 25%.

**The stated run first came out 5.8 μHa high.**  `accuracy` 0 drops the derived `vlocEps` 1e-6 back to the no-target routing, −61.30304896.  Stating `vlocEps` 1e-6 gives −61.3030547298, the pilot's value to every printed digit, cold from IonicSAD.  So the settled grids are a complete description only with `vlocEps`.

Original row: | **CP2K MnO timing at MATCHED accuracy** (user, 2026-11-03; step 3 of the sequence above) | the §5a parity rows compare CP2K at 288 Ry, whose own cutoff ladder still moves E by 35 μHa (144/288/576 Ry), against our ε-sized grids; raise CP2K's CUTOFF/REL_CUTOFF until its max|ΔH_ij| (or the energy, for an energy run) meets the same 1e-5, and time that, serial, `mpirun -np 1` · `doc/Benchmark.md` §5a, `~/Code/cp2k-runs/MnO/`

## ✅ The pilot prints what restates its grids (lane A, 2026-11-07, 13d4aff4a)

The raster pilot now prints, and files under `rasterPilot.restate`, the deck keys that reproduce the run it settled: `accuracy` 0, `cutoffFactor`, the three raster demands, `vlocEps`, and the Becke mesh's keys, each double written round-trip exact.  Short sweep green, 0 of 1319 moved by anchordiff against main-bc15bfd5 at 1e-10.

Original row: | **A deck restating a pilot's settled grids also needs its `vlocEps`** (lane A, 2026-11-06) | `accuracy` 0 with the settled rasters and mesh, on MnO VA, falls back to the no-target V_long routing and lands 5.8 μHa off the pilot's energy; stating `vlocEps` 1e-6 reproduces it to every printed digit.  The pilot's SETTLED line names the rasters and the mesh but not `vlocEps`: print it there, and check what lane H's Li grid set restates · `doc/Records/OpenWork_History5.md`, "CP2K MnO at matched accuracy"

## ✅ Grid-pilot beta findings (b)-(d) (lane A, 2026-11-07, b1f150ac8)

(b) the sizing line prints ε in %g (`sizing the rasters to 2e-05 Ha`), and GatherSharpness reads α_max off the ladder's own resolution (`ExponentAtCutoff`), so the line and the ladder agree.  (c) a postSCF `gridAudit` / `eggBox` / `xcMeshAudit` sets ok = (measured ≤ the run's target): max|ΔH_ij| ≤ ε on a geometry run, |ΔE| ≤ ε·N on an energy run; the record carries `target` and `measure`; accuracy 0 is not judged and says so.  Recorded ok flips (true → false), every test and deck carrying an audit checked (no deck in `decks/` carries one): only `GPW_LiF.Γ_Becke_XCMeshAuditReadsTheCurvatureError_Long`, both geometries, |ΔE| 7.39e-5 / 6.72e-5 vs 2e-5 Ha; it asserts the audit's numbers, not ok, and stays green.  `GPW_Si.Γ_GridAuditSeparatesTheRasterTerms`, `Γ_EggBoxLeavesTheAnalyticTermsInvariant`, `Γ_GridAuditReusesThePilotsLastRound` and `Deck.AK222RunFilesEachRasterVerdictOnceAndTheAuditAsksTheBasisForIt` meet their targets.  (d) a postSCF `gridAudit` at the pilot's margin (8) reuses the pilot's last round when that round audited the same D (a D generation counter) and was not a Becke angular rung; the reference reads `(the pilot's last round, not re-measured)` on the console and in the report.  Gate `GPW_Si.Γ_GridAuditReusesThePilotsLastRound` (reuse at margin 8, re-measured at 12, the restated deck re-measures cold and agrees to the SCF gate).  Sweep: short 1319/1319, long 13/13, anchordiff vs main-2bdb1256 0 moved in both tiers.

Original row: | **Grid-pilot beta-test findings on Li (lane H, 2026-11-03)** | (a) FIXED 2026-11-05: the record carries the console's verdict; (b) solids print `sizing the rasters to 0.000 Ha` (fixed-format ε: print in %g / scientific); (c) `xcMeshAudit` reports ok=true at 44× ε (bcc q3 Becke 40/29 → 60/35 moves 0.44 mHa; the radial warning predicted it), and the q1 solids auto-chose a 512-point Uniform XC mesh the pilot calls converged while Becke 60/35 differs by 26-35 μHa -- the audit's ok criterion is not ε; (d) COST: bcc q3 aug SCF 590 s vs the pilot ~17,000 s (round-1 audit 11,150 s), and the postSCF gridAudit repeats the pilot's last audit (2,460 s); (e) the q3 atom L28 was OOM-killed (global) in a postSCF audit at 4.3 GB RSS | lane A, with the sampler work (much of (d) is the ρ sampler, OpenWork §4 sequence): (b) is a small fix; (c) joins the ε row's known miss 1 (energy-run Becke audit) and the Becke-ladder-does-not-settle row -- ok must mean ≤ ε; (d) skip the postSCF gridAudit when the pilot's last round audited the same grids at the same D; (e) an RSS budget for the audit's reference basis (memsafe-style refusal, not a kill) · `src/Calculation/Imp/SolidCalculation.C` (raster pilot, postSCF audits) |

## ✅ The short-range local PP, rebuilt per build and per k (lane A, 2026-11-07, 3bdde5b30 + 7611f7610 + 852e8af8a)

Two levers, as the controller sequenced them.  (1) The analytic short-PP block was cached under the basis's full `BasisSetID`, which
carries the rasters, ladder and tolerances, so every rebuilt basis missed; it now keys on what the analytic sum reads (molecular basis,
k, cell, home-only, screenEps; `GPW_Evaluator::LocalPPShortIDFragment`; the grid fallback keeps the full key).  Si k222 with the pilot:
`local-PP SHORT [x8]` (one per k block) against `local-PP LONG [x24]`.  (2) The MnD evaluator builds each 1E operator's R-resolved
series {(n, K_ij(n))} once per (operator, cell, sites[, local operator]) and phases it per k; one fix for overlap, kinetic, nuclear and
the local Gaussian, with the `LatticeSum1E` face unchanged.  The phase sum repeats the per-k arithmetic term for term, so the routes
agree bit for bit (gate `LatticeSeries.TheRResolvedRouteEqualsThePerKRoute_{Si,MnO}`, all four operators at five k).  Measured in one
binary, interleaved, 1 thread pinned, 8 k: Si local Gaussian 3.06 / 0.376 s, S+T+V 0.374 / 0.052 s; MnO valence 20.6 / 2.58 s,
1.50 / 0.21 s: the cost becomes one build.  Cosmetic: the reused postSCF audit names "pilot reference (x + 8) = x(...)" (852e8af8a).
Sweep lane-a-shortpp vs main-95927d22: short 1343/1344 before 852e8af8a (the one failure was that name, fixed and re-run: the
audit/pilot/raster subset 31/31), long 13/13; anchordiff 0 moves in both.  Open: re-measure the q3 aug pilot (the prediction: the
2,610 s bucket falls to about one build per basis, ~6 s x builds).

Row as it stood:

· **The short-range local-PP block is rebuilt on every basis build, and per k** (lane A, 2026-11-07, measured on the bcc Li q3 aug pilot, main 09eb3caa, 4 threads, `~/Code/qchem6-runs/Li/mu/pilot2/Li_bcc_q3_aug_pilot.log`).  `setup: local-PP SHORT (analytic lattice sum)` is the run's largest bucket: 2,610 s over 432 calls, 6 s each, = 6 builds (run setup, the re-convergence rebuild, 4 audit references) × 72 IBZ blocks.  `MakeLocalPPShort` is a pure function of (molecular basis, structure, PP, k phase) and never reads the rasters, and `CompareAtFixedD` hands each reference the run's own basis and PP (only the egg-box remakes it).  Two fixes, in order (controller 2026-11-07): (1) build once and hand the blocks to every rebuild and reference (allowed under the lazy rule: fixed inputs), saving ~5/6 = 2,175 s (36% of that run), expect 0 moves; (2) the real-space lattice sum is k-independent, so sum it once R-resolved and phase it to each k (`LatticeSum1E::MakeLocalGaussian`; check whether S, T and the other 1E lattice sums share the per-k pattern, which would make it one fix for every 1E term), gated by a unit test that the R-resolved route equals the per-k one block by block to roundoff on a small cell with several k; the summation order changes, so name and re-judge every test that moves (pin 10) · `src/BasisSet/Gaussian/Lattice/Imp/GPW_Evaluator.C`, `src/Calculation/Imp/SolidCalculation.C`

## ✅ Grid-pilot beta-test finding (e) on Li: the audit's reference RSS refusal (lane A, 2026-11-08, d54bec926)

The q3 atom L28 run was OOM-killed (globally) in a postSCF audit at 4.3 GB RSS.  Measured (lane A 2026-11-07, a temporary
VmRSS/VmHWM probe around each reference build, malloc_trim at entry; tables in the shared notes `laneA_e_rss_calibration.md`): an
audit reference's cost is per k BLOCK and grid-sized.  On Li q3 aug k12 (72 blocks) the Becke audit alone added 2.0 GB to a
1.3 GB run.  Fix (controller ruling 2026-11-07): `qchem.AuditFootprint` sizes every reference before it is built. It keeps three
named pieces apart: the byte count (Phi tables on the XC mesh plus one raster field per block); the eta/kappa calibration (1.09,
156 B per raster point, from 20 real audits on Li k444/k666/k12 and NaF k222, with the record at its declaration); and the band
(0.78 - 1.50; 0.78 rather than the ruled 0.79 because the record's minimum is 0.788, accepted by the controller).  REFUSE ON RESOURCES when the low
end exceeds the memory available (the nearest cgroup limit minus its usage, else MemAvailable; the row names its source), WARN AND
RUN when only the high end does.  The pilot is checked before the first SCF (no iteration spent).  A mid-pilot refusal stops it NOT SETTLED with its
record kept.  The postSCF audits return `Outcome<GridAuditResult, ResourceRefusal>`.  Policy row `AuditReferenceMemory`.  Expert
deck key `solid.auditFootprint`.  Not calibrated: a polarized run, a PlaneWave Vxc fit, a non-imposed Becke mesh.  The
mid-pilot refusal paths (round > 1, a climb rung) have no deterministic test; the two doors that do (preflight, postSCF) are
`AuditFootprint.*` in UTCalculation.

## ✅ D-DEGEN-FILL: a partly filled degenerate level at kT = 0 (lane A, 2026-11-08, 675bf14b8)

Row opened by lane S (2172f88d7, on its 3b branch): at kT = 0 a merged degenerate level that nothing stated was filled orbital by
orbital in the eigensolver's order, so D depended on roundoff (`PW_NaF.Γ_Anchor` 4 e⁻ into a 3-orbital level as 2+2+0; on lane
S's 3b tree the run never converged).  User rulings 2026-11-08: keep the OccupationPolicy framework -- each option its own
`OccupancyRule`, chosen by a value in `OccupationConfig`, reachable from the deck, the default a facade policy reporting itself as
one `choose` row; HF defaults to the integer fill ("does one of B give the lower symmetry, lower energy? If so then B": Boron
UHF/dzvp shared −24.40769 vs integer −24.525932, the same-spin self-interaction a fractional HF occupation pays); option C (an HF
warning row) dropped ("C will confuse users"); a STATED configuration (MOM, a held fill, Atom_EC per m) wins exactly.

Landed: `IntegerOccupancy` / `SharedDegenerateOccupancy` (`OccupationConfig::degenerate`, width = `SCFParams::MergeTol`); the one
kernel `qchem::Orbitals::ShareDegenerateLevels` for the per-block fill and the ranked molecular reservoir (a level split over
irreps is one level); `SCFParams::DegenerateLevels` = deck key `degenerateLevelFill` (Auto | OrbitalByOrbital | Shared), Auto
decided in `qchem.DegenerateFillReport` (DFT and solids share, HF integer).  Found on the way: GDM's `ComputeStep` took one held
integer step on a non-idempotent D' (now refused, like `Ready`); a declined direct minimiser's adaptive linear fallback is capped at
`DeclinedDirectMinRelax` 0.25; the iterator's constructor fills a fresh seed under the default rule, so a Shared run refills it at
the first Iterate (re-running Init instead pushed the seed Fock into DIIS twice: NaF "converged" at iteration 1).  Two fill-order
traps the landing sweep caught: the reservoir hands orbitals over irrep by irrep (water C2v HF filled 5A1 over 1B1, +3.24 Ha), so
it states its aufbau as a −energy rank; and a rankless fill must keep the STORED order, which for GDM is its leading occupied block
(an energy re-sort moved the MnO dimer off GDM's manifold).

Gates: `PW_NaF.Γ_Anchor` IonicSAD 16 / Uniform 28 iterations, one state (1.2e-9 Ha apart, test tightened to 1e-7);
`GPW_Al.Γ_Imp_Converges` −1.9212152506 in 9 (main −1.9212127589 in 14, the state lane S's 3b reaches); Boron UHF Ladder / PureGDM
on the −24.5259316 anchor; `M_Calculation.BoronLDASharedLevelGDMDeclines` (the GDM interplay).  Sweep (vs lane-a-e): short 1369/1369,
moves Si2_PP_U.LargeSeparation −0.605 (a BoundedSCF 2-iteration iterate; its claim reads Enn), GPW_Al −2.49e-6, GPW_NaF Becke
+1.9e-9 and ExactResume −2e-10 (noise), iterations only on PW_NaF 108→88, GPW_SiBox eqUnfolded 122→75 / eqFinite 74→52; long 13/13,
iterations only NaF Becke-mesh 31→29, LiF XCMeshAudit 42→54; panel at 4 threads vs main-c153c0fb: only the MnO dimer GDM case
moved, restored bit-identical by its deck stating OrbitalByOrbital; TiO₂ k222 59 vs 49 as on main (now on QCHEM_PANEL_RED).
Remainders → OpenWork §3: HF + stated Shared starts from an integer sibling seed; a stated GDM on a solid meets the shared default.

## ✅ A STATED GDM meets the shared degenerate fill: guide the user (lane A, 2026-11-09, caba39d09)

Row opened from D-DEGEN-FILL: the solid default shares a partly filled degenerate level at kT = 0, GDM cannot rotate a
non-idempotent D', so a deck stating `accelerator: GDM` never ran GDM.  User ruling 2026-11-08: "Many users will have no idea
that GDM only works for integers. So we need to guide them."  Landed in `qchem.DegenerateFillReport`, both facades: a STATED GDM
with the fill unstated takes `OrbitalByOrbital`, its `choose` row teaching why and how to get the symmetric state; GDM and
`Shared` both stated file a `warn` row `DegenerateLevelFillUnderGDM` naming the fallback that runs instead, at its relax
(`DescribeDeclinedFallback`).  Unit tests `DegenerateFillPolicy.*` (six, molecule and solid).

Pulay-D fallback cap: NOT capped, measured.  Shared + GDM (declining every step), stated Pulay-D depth 8, alpha 0.45 / 0.3 / 0.25 /
0.2: Si triplet box (`Si_box16`, SIPP_SR) 12 / 11 / 11 / 11 iterations; MnO dimer (`MnO_box16`) 67 / cap 200 / cap 200 / 57.  The
step does not decide a Pulay history's convergence, and a 0.25 ceiling would fail the MnO case.  The linear-fallback cap
(`DeclinedDirectMinRelax` 0.25, CLAUDE.md) stays as it is.  Logs: `~/Code/qchem6-runs/{Si_box16,MnO_box16}/degen_gdm_shared_statedpulayd_a*.log`.

Seen on the way: the MnO dimer under Shared at 0.45 / 0.2 converges to −30.3485166 / −30.3485171 Ha, below CP2K OT −30.34790; the
two capped runs end lower still (−30.34914, not converged): a different state, relevant to the "GDM crawls" row.  The solid banner
prints the unresolved alpha (0.5) while the Auto Pulay-D runs at 0.45 → new OpenWork §3 row.  Sweep vs main-8473b2e0: short
1418/0, long 14/0, 0 moves (panel not run: no iterator change, and its one GDM deck states its fill).

## ✅ The raster star-average's ops live on the fit BASIS (lane S, 2026-11-09, d75fed558 + the seed fix)

The row as it stood in `doc/OpenWork.md` §3:

| **The raster star-average's ops live on the fit BASIS** (lane S, 2026-11-08; restated after the user's ruling that an ID names the basis, never its role) | On GPW the Hartree CD fit basis and the XC fit basis are the SAME basis (same {G} ball, so the same `BasisSetID`, and every cached table is rightly shared), built as two `PlaneWaveFit_IBS` instances that differ in ONE member: `itsDirectOps`, the crystal direct ops, given only to the XC instance (`tGPW_IBS::CreateVxcFitBasisSet` passes `SymmetryOps()`, `CreateCDFitBasisSet` none).  The ops are read only by `G_RasterTransform::Symmetrize`, called from the k-composite's `GetRhoOnGrid` (`CompositeCD.C`) on the raster ρ_DM.  So two instances of one basis behave differently, which an ID-keyed cache cannot see; harmless today only because no cached 3-centre build reads the ops (`MakeOverlap3C` slices to the `PW_Grid_Evaluator`) | Split what the basis KNOWS from what the run CHOOSES (user 2026-11-08): the basis keeps the TRANSFORM RULE, "how do my functions transform under g", as a capability that takes the op as an argument; only the stored ops LIST (which group is in use) leaves the basis, owned by the crystal / k-composite and passed in.  The seam already exists: the tier-1 hub `qchem.Symmetry.Representation` (`Image(g,·)` / `AdjointImage(g,·)`), realized by `DenseRepresentation::MakeRepMatrix(g)` for Gaussian sets (shell rotations × centre permutation) and `MonomialRepresentation::MakeMonomial(g)` for plane waves (`PlaneWave_IBS`: G → W·G with the τ phase, a phased permutation).  The PW FIT basis today is `IdentityRepresentation` (E only, "no matrix-image client of a fit set").  So: give `PlaneWaveFit_IBS` the plane-wave `MakeMonomial(g)` (the same rule `PlaneWave_IBS` uses, shared, not copied); the k-composite averages over ITS ops through that one rule, for the raster ρ (`Symmetrize`, a voxel permutation + glide, is the same action in real space) and for ρ̃ (D2's `PairProjector::StarAverage`); character-table row assignment keeps asking the same face.  Then the two GPW instances are identical and the second can go.  ✅ APPROVED by the user 2026-11-08 ("Yes, that looks very well thought out"); lane S schedules it in or right after V-ONE-OF-N 3c, as its own commit.  **Refined (user 2026-11-08): this is the FIRST PIECE of `doc/OOD-SOLID-Cleanup.md` V-SYM-SEQUESTER-OPS** (op lists stop travelling).  So the k-composite holds the crystal's GROUP (a qcSymmetry object), not a vector of ops, and asks it to star-average: `group.StarAverage(field, rep)`, passing the field and the basis's `Representation` rule; the group iterates its own ops.  D2's `PairProjector::StarAverage(Projections&, const std::vector<ReciprocalOp>&)` changes the same way (it takes the group, or the group calls the projector's rule).  Dependency direction as V-SYM-SEQUESTER-OPS says: qcMesh/qcBasisSet → qcSymmetry, never the converse.  Record: this row |

**Done (user ruling B, 2026-11-09: a group plus a field face; "for the purpose of interface sanity we can think of molecules as k=0 systems").**  `qchem.Symmetry.StarGroup` holds its own structure-neutral `SymOp`s and runs `StarAverage(StarField&)`; the field supplies its image under one op (`StartStar` / `AddImage(g)` / `FinishStar(1/|G|)`).  ρ̃ is a `GMapStarField` (deferred ops, the old m-outer loop); the raster is `BasisSet::G_RasterStarField::MakeStarField` (a new non-hub face, realized by `PlaneWaveFit_IBS`).  One G-index rule, `Symmetry::Lattice_3D::ImageOfGIndex`, serves the ρ̃ image and `PlaneWave_IBS::MakeMonomial`.  The k-composite holds `SymmetryImposition::DensityGroup()`; `recipDensity` is gone.  HUB TRIM (user 2026-11-09, "Delete it"): `G_RasterTransform::Symmetrize` left the G_FieldEvaluator hub; the snapshot was regenerated.  The approved route through `Representation` was replaced by this face, because the hub acts on matrices, and a star-average acts on a one-index field that can reach outside any function list.

**The one move, traced:** the uniform seed's composite (`Seed.C`) held no ops, yet its raster was averaged (the basis carried the ops) and its ρ̃ was not.  With the ops off the basis it lost both; it now holds the run's group, so both are averaged.  Sweep vs main-daaaa917: short 1430/1430, long 15/15 with 0 moves; 13 GPW imposed Γ tests move by at most 7.4e-7 Ha, by ±1-2 iterations (one iteration's ΔE at the gates' convergence; the baseline spreads 1.1e-6 between eqUnfolded's two arms).  Every other piece is bit-identical by construction (UT `PlaneWaveFields.TheRasterAndGMapImagesOfAnOpAgree`).  Remainders: OpenWork §3 "Star-average remainders".


## ✅ E is evaluated on the idempotent D_out (lane S, 2026-11-09, d21377785 + bab40220d + a4afb9989)

The row as it stood in `doc/OpenWork.md` §3:

| **PW ball-route XC is non-variational: ±1e-8 Ha noise floor** (lane S, 2026-11-08) ⛔ | On a cold, all-full plane-wave run the ball-route XC energy is not variational in the density, so the total energy wanders ±1e-8 Ha between runs that differ only by roundoff (measured on the V-ONE-OF-N 3a binary too: pre-existing, not 3b).  Two 1e-8 gates sit on that floor and are NOT loosened (user ruling 2026-11-08): `SolidState.ExactResume_PlaneWave` and `Deck.ASavedStateRestartsAndTheRevisionNamesItsParent`, both listed in `QCHEM_KNOWN_RED` (root CMakeLists.txt, `ctest -L knownRed`).  When either goes red (passes its gate) it comes off the list and this row closes | owner V-XC-ONE-TERM: make the ball-route E_xc the functional the V_xc is the derivative of (one sampling for both), then re-run both gates · record: this row (lane S 3b sweep classification, group B) |

**Re-diagnosed: the XC was never the cause.**  `PW_Terms.TheXCMatrixIsItsEnergysDerivative` (715c81b9f) checks, on a complex PW
block at fixed D, that FD of E equals Re Tr(HΔ) to the FD error: Dirac 7e-10, LDA 1.3e-10, Hartree 3.6e-11.  The ball route IS
variational.  The floor came from WHERE E was evaluated: under D-mixing (`LinearMixer`, `PulayDMixer`) `Mix` overwrote the working
D with the mix, and `tSCFIterator` then called `TotalEnergy(itsCD)` on it.  A mix of D_out's is not idempotent, so E there is FIRST
order in the mixing error: ±1e-8..1e-7 Ha at Δρ ~1e-8.  `Deck.ASavedState...` (a GPW run, not PW) ended at -7.1150678405; its own
restart at [F,D] 7e-15 read -7.1150678654, 2.5e-8 lower.  A field mixer (Kerker/Pulay ρ̃) always kept its own running field, so its
E was already E[D_out].

**Fix (d21377785).**
- `OwnedDIn<T>` (`LinearMixer.C`): a D-mixer keeps the mixed D_in as its own untracked copy and hands it to the next Fock through
  `FockDensity` only for the D_out it mixed (a `Version()` match); otherwise the working density.  At relax == 1 nothing is stored.
- STRUCTURAL GUARD: `tDensityMixer::Mix(const cd_t& working, ...)` -- no mixer can write the SCF's density.  `LinearMixer::Adapt`
  re-mixes its own D_in on a retraction (algebraically the old quarter step), and the iterator no longer recomputes E.
- ASSERT (live in RelChecked): `tSCFIterator::EnergyDensityIsTheOutput()` -- the density E is evaluated on equals this iteration's
  C f C† output (‖ΔD‖ ≤ 1e-10 N).  With in-place mixing restored it fires on `Deck.ASavedState...` (exit 134); silent on the fix.
  It compares densities through the existing `GetChangeFrom`, so the protected `ChargeDensity` hub is unchanged.
- E CONSUMERS all read E_out now, because itsCD is never mixed: the ΔE gates and `SetEnergy` (the Ladder's ΔE/E hand-off), `GetEnergy()`
  (the facades' `Energy()`, `ReportResult`, the saved-state summary), and GDM's start.

**Gates.**  Both knownRed cases PASS and left the list: `Deck.ASavedState...` 9 iterations to -7.1150678654 = its restart (main 15);
`SolidState.ExactResume_PlaneWave` 16 iterations (main 74, a ±1e-7 stall).  `SCFTrace` goldens re-captured (bab40220d): only E and its
derived columns move, [F,D] / Δρ byte-identical; E[D_out] is second order (Si Γ iteration 4: -7.1150545 vs -7.1140720 on the mix).

**Anchor moves** (anchordiff vs `main-08d9536c`, tol 1e-10; controller accepted): short 68 moved, all |ΔE| ≤ 1.7e-8 Ha, all on
D-mixing runs (atoms and molecules at relax < 1 D-mix too); molecular moves ≤ 2e-10 at unchanged iteration counts.  Iteration counts
mostly DROP (ExactResume_PlaneWave 74→16, PartialEigensolve 31→15, ten SolidState gates 15→12, LittleGroup / OrbitalImage 28→12,
LR 163→138).  Long: 6 moved, ≤ 5e-10.  Two cases it EXPOSED (no numerical defect; rows in §3, a4afb9989):
`GPW_Si.Γ_U_Ladder_LinearResponseUIsAFixedPoint_Panel` (the Ladder's ΔE/E hand-off: panel-red) and `A/A_SL_HF_ion.A/60` (a noise-floor
[F,D] gate on cond(S) = 1e15: knownRed, trim first).

**Cost, and the follow-up that removed it (controller ruling 2026-11-09, option B).**  As first landed, a D-mixing run refreshed
the Hamiltonian at BOTH D_out (the energy) and the mixed D_in (the next Fock): one extra COLLOCATION of ρ[D_out] per spin per
iteration and nothing else (serial, the two builds side by side): MnO AFM-II Γ PulD 6.1 → 8.1 s/iteration (+33 %, collocations
28 → 48 over 12 iterations), Si k222 PulD and every Kerker run unchanged (a field mixer's Fock is its own presented field, so it
always collocated D_out alone; the §5a rows and the banked solid recipe are Kerker).  An energy-only evaluation at D_out would not
help (E_H and E_xc need ρ[D_out], which IS the cost); carrying a combined field through the mixer's Axpy needed a projector
identity on a hub face, and recovering the mixer's coefficients inside the collocation memo by least squares was rejected (a
tolerance, a guess at a relation the mixer knew, and the memo's bit-identical replay contract broken).

The ruling: when a D-mixer's NEXT Fock is not D_out, the trace reports the first-order energy
E_T = E[D_in] + Re Tr(F[D_in](D_out − D_in)) (`tSCFIterator::TaylorEnergy`; F[D_in] reaches the density's own static contraction
through a `tStatic_CC` adapter on the Hamiltonian at D_in, so spin, k and real TRIM blocks are the density's own walk), and the
loop refreshes ONCE at its end for the exact E_KS[D_out] (final E, saved state, the RelChecked assert, post-SCF consumers), printing
|E_T − E_KS|.  Where the next Fock IS D_out (a field mixer, a relax-1 passthrough, direct-min) the exact energy is free and stays.
**E_T steers, E_KS judges** (controller, 2026-11-09).  STEER (read E_T on a D-mixing step): the MinΔE gate, the Ladder's |ΔE/E|
hand-off (`SetEnergy`), the virial gate, the trace and the observer, and through the rows the run's factor-scale TREND checks (charge
slosh: Eee against its run minimum; order collapse: the site moment below 1 % of its peak, sustained), which a mixed D_in following
the D_out's carries too.  JUDGE (exact E_KS[D_out], refreshed where it judges): the iteration-1 refusal (`FirstEnergyRefusal`: one
extra refresh per run; E_T is a few Ha off there by construction, O₂ HF 3.4 Ha), the final E, the saved state's summary, the RelChecked
assert.  Neither: the GDM line search (its own E(t=0)) and the linear mixer's `Adapt` (only [F,D]).  E_T is formed in the driver
while both densities are live and ACTIVE (before `installNew` supersedes D_in: the Hamiltonian refuses a superseded density, which
the RelChecked tree caught), and only when the mixer will not pass D_out straight through (`tDensityMixer::PassesOutputThrough`:
a relax-1 linear mixer, every molecular default, keeps the free exact energy and pays nothing).
- GATE `UTSCFIterator TaylorEnergy.*` (diagnostic `energy_taylor` prints E_KS[D_out] beside E_T, changing no number): Si k222 PulD
  slope 2.09 over 8 iterations, gap/‖D_out−D_in‖² 0.032–0.058 while the gap falls 3.8e-3 → 4e-10 Ha; O₂ HF triplet (polarized,
  exact exchange) slope 1.86, ratio 0.05–0.22 over 3.4 Ha → 5e-11 Ha; final |E_T − E_KS| 2.7e-15 / 5.7e-14 Ha.  At Si Γ the step
  direction rotates between iterations (ratio 0.0006–0.056): second order as a BOUND, not a clean line -- why the gate is k222.
- TIMING (MnO PulD, serial): collocations 26 per 12 iterations (28 before), XC samplings 26 (27), 6.5 s/iteration against 6.1.
  The remainder is one XC-matrix quadrature per spin: the adapter re-assembles F[D_in] blocks the wave function already holds
  (OpenWork §4 row).  `E_T` is evaluated BEFORE the residual: the residual samples D_out on the XC mesh, whose sampler caches one
  density, and E[D_in] after it re-sampled D_in (27 → 38).

## ✅ Fixed-size tables indexed by a runtime L: a THROW at the entry, not an assert (lane H, 2026-11-09, 98e91b4bb)

The row, verbatim:

| **Fixed-size tables indexed by a runtime L are guarded by ASSERT only** (F, contract; lane H 2026-11-04, sibling survey of the Hermite3 overrun) | `Boys::AuxillaryFJ::theLookUp[121][23]` (assert `Fj.size() < thejMax+6` is looser than the table: jmax ≤ 16 is the real bound); `Wigner3j` (constexpr LMax 4); `RelWigner3j` (KMax).  All dead in Release (NDEBUG), so an over-L caller reads past the table silently, exactly as Hermite3 did.  `PG_Cart_MnD::kMaxPoly` is SAFE (declines at run time); Hermite1 now throws at construction | Make each a THROW at construction/entry naming L and the bound (Hermite1's pattern), or size it from L (Hermite3's); one UT per table that asks for L = bound+1 · HubbardUHistory.md 2026-11-04 |

Landed (CLAUDE.md "Where to check, and with what": the bound checked ONCE at the entry, thrown, never assert-only):
- **Boys `AuxillaryFJ`** takes jmax at construction and throws `std::out_of_range` for jmax outside [0, 16].  The real bound is the
  table's: the Taylor step reads columns jmax..jmax+6 of `theLookUp[121][23]`, so jmax <= 16 (a `static_assert` pins the width).
  The old `assert(Fj.size()<thejMax+6)` was dead in Release AND looser than the table (it let jmax reach 20, column 26 of 23).
  `RNLM` constructs it first, before indexing its static `theRjs[thejMax-Max]`.  Reachable by Ltotal = La+Lb+Lc+Ld > 16 (four h shells).
- **`Wigner3j`** (constexpr table, LMax 4): `Wigner3j::CheckL(l)` throws, called once from the `NR_Angular` and `RKB_Angular`
  constructors (one per irrep basis), so the per-lookup asserts in the angular loops stay asserts.  Found on the way: `RelWigner3j`'s
  KMax = 5 admits κ = +5, whose l = 5 indexes the integer 3j table past LMax on the RKB path -- the RKB constructor's `CheckL(l(κ))`
  closes it.  A `static_assert` ties LMax to the `Fact` table the Racah core indexes (n = 4 LMax + 2 at worst).
- **`RelWigner3j`** has no table of its own; its κ/k bounds are the `Fact` table's reach (`static_assert`).  `RelWigner3j::Check`
  throws at each lookup (not in a hot loop: only the unit tests call it today).
UTs: `M_BoysTable.RefusesJBeyondTheTable` (and `RNLM(17, ...)` throws), `M_BoysTable.ValuesAtTheBound` (F_j(0) = 1/(2j+1) and
F_j(5) against the defining integral, j <= 16), `RelWigner3jTests.TablesRefuseBeyondTheirBound`.

### ✅ HF with a STATED shared degenerate fill starts from an integer seed (lane A, 2026-11-09)
FIXED in `tSCFIterator::Initialize`: an HF run seeded through its LDA sibling (a matrix-free SAD seed) now sets
`itsFreshSeedFill`, so a stated Shared rule refills the sibling's integer-filled orbitals at the first Iterate, as it
does for any fresh seed.  Gate `M_Calculation.BoronUHFStatedSharedTakesTheSharedState` (Boron UHF/dzvp, SAD seed
STATED): −24.4076937683 (7 iterations) with the fix, −24.5259316138 (8, the integer state) without it, so it
discriminates.  The seed must be stated: HF's default seed is the core guess (MoleculeSetup's AutoSeed row), which
never takes the sibling path, so the first gate drafted on the default seed passed with the fix disabled.
Seen on the way: O₂ singlet HF + Shared from SAD lands on the broken −149.5438874 either way (its π_g splits beyond
MergeTol at that fixed point); from the core guess it reaches the shared −149.2962220 → new §3 row "A stated Shared fill
does not guarantee the symmetric state".

### ✅ A solid run's banner prints the UNRESOLVED mixer alpha (lane A, 2026-11-09)
The diagnosis was WRONG: the banner already received the resolved params.  The cause was a cout precision leaked by an
earlier `setprecision(1)`, which printed the Auto Pulay-D step 0.45 as `alpha=0.5`.  FIXED: `EmitSCFBanner` states its
own format (defaultfloat, precision 6) and restores cout's.  The remaining leak sites → new §3 row "cout precision
leaks between prints".
Sweep for both (vs main-cf1c8366 short/panel, main-08d9536c long): short 1443/0, 0 moved (+1 new gate); long 15/0,
0 moved; panel|periodic at 4 threads 25/25, 0 moved.

### ✅ A molecule's wavefunction cannot be saved or restarted (user 2026-11-09; lane A, V-FACADE-STATE)
DONE as ruled (doc/OOD-SOLID-Cleanup.md V-FACADE-STATE, now in CleanupHistory3).  The shared half is the new module
`qchem.SCFState` (src/Calculation/SCFState.C): the framing, the base fingerprint keys, the comparison, the writer and reader, the
Löwdin carry (generalised from the solid's) and the restore checks.  The abstract `Calculation` gained a public non-virtual
`SaveState(path)` and `JudgeState(path)` (the refusal or the warm list, without restarting: the binding's ask), a public
`RestartedFrom()` (exact / warm lines / displacement / Löwdin-carried / the electrons the restored D holds on the run's basis), the
protected template method `RecordState(StateRecord&, kT)` (the base writes the structure, electron and block keys, each facade
overrides, calls it and adds its own), and `JudgeRestart` (kind check, comparison, carry, the EXACT RESUME / WARM START lines).
`MoleculeCalculation::Restart` / `PrepareRestart` and `AtomCalculation::Restart` / `PrepareRestart` mirror the solid's: an exact
resume seeds `SeedRole::ExactResume` and a Ladder starts on its GDM rung at kT = 0 (a `startOnGDM` key on the json accelerator
door); a molecular setup with an unstated, unsized XC mesh adopts the saved state's mesh when the eps agrees (a `policy` row).
FORMAT: `qchem-state 2.0`, root attr `kind`, per block an `irrep` label and the overlap `S`; the reader still takes the solid's
`qchem-solid-state 1.x` (as kind solid; no S, so a moved-atom restart from one carries verbatim, as it always did), so the
vendored decks/states/ files resume unchanged.
Gates: FacadeMatrix SaveRestartRoundTrips green for Atom (O, LDA) and Molecule (H2O PP LDA, the fresh setup adopting the mesh);
M_Calculation `BoronUHFExactResumeStartsAtTheSavedAnswer` and `WaterLDASymmetryExactResumeStartsAtTheSavedAnswer` (first iterate
within 1e-9 of the saved E, <= 2 iterations); `WaterRestartAtMovedAtomsCarriesTheDensityThroughTheLowdinFrame` (one H moved
0.064 bohr: Tr(D S') = 10 to 1e-12, then the fresh run's energy to 1e-8; DISCRIMINATES: the verbatim carry holds 9.99506);
`ASavedStateIsJudgedByClass` (another basis REFUSED by name, HF -> LDA a named WARM start, a molecule state to an atom refused by
KIND); UTCalculation `SolidState.AVendoredFormat1StateReadsThroughTheSharedReader`.  Found on the way: a by-value
`RestartedFrom()` dangled in a range-for over `->warm` (segfault): it returns a reference.
Follow-ups (OpenWork §2/§3): the binding + GUI (lane G) and the molecular deck keys (V-FACADE-OPTS); the geometry session's
verbatim carry; a SALC basis identified by name, irreps and sizes only.

**✅ The moved-atom carry, MEASURED: the verbatim AO carry stays, for file restarts and geometry sessions alike (lane A,
2026-11-09; was the OpenWork row "A geometry session carries D verbatim: Tr(D S') != N").**  The row's premise was wrong.  The
V-FACADE-STATE landing (035a9900f) carried a moved-atom restart through the Löwdin frame to hold Tr(D S') = N, and the same was
asked of `MoleculeSession`.  Measured on H2O dzvp, one step from the converged reference, first-iterate E1 - E_final (Ha):

| carry | Tr(D S') | LDA O 0.02 | LDA H 0.064 | LDA H 0.137 | HF O 0.02 | HF H 0.064 | HF H 0.137 |
|---|---|---|---|---|---|---|---|
| verbatim AO | 10.006 / 9.995 / 9.995 | 1.3e-5 | 4.6e-6 | 2.0e-5 | 5.8e-7 | 1.7e-6 | 1.6e-5 |
| Löwdin frame, A = S'^-1/2 S^1/2 | 10 | 1.4e-4 | 9.0e-6 | 1.4e-4 | 3.2e-6 | 4.3e-6 | 4.5e-5 |
| natural orbitals re-orthonormalised in S' (= McWeeny of the verbatim D) | 10 | 1.2e-4 | 2.4e-5 | 1.2e-4 | 2.1e-6 | 1.5e-6 | 1.3e-5 |
| projection S'^-1 <new\|old> C, re-orthonormalised (controller's request) | 10 | 1.5e-4 | 1.9e-4 | 7.8e-4 | 6.3e-6 | 5.5e-6 | 3.3e-5 |

Every N-exact carry starts LDA about 10x further from the answer; HF is a near-tie with the natural orbitals.  The fixed-N
Gaussian Coulomb fit does NOT explain it: with the Hartree term on the mesh (`CoulombFit::Delta`) verbatim still wins by the same
factor (1.4e-5 vs 1.2e-4 to 1.6e-4).  The projection, which keeps the density where it WAS in space, is worst: the density
follows its nuclei, and so do the AO coefficients.  Iteration counts were recorded too but are accelerator noise (a DIIS period-2
cycle under LDA; 11 to 85 for the same start quality).  The solid side had found the same earlier (`SolidSession::Carry`, AO
default, 2026-10-30: Si 41 vs 42, NaF 110 vs 96 -- no lever).  Landed: one shared `CarryToMovedAtoms` (qchem.SCFState: D kept as
AO coefficients, the new S attached; the table at its declaration) used by `Calculation::JudgeRestart` and by the session's
step (`MoleculeCalculation::CarryOntoThisBasis`, which also files the step in `RestartedFrom()`); `RestartSummary::lowdinCarried`
is gone, `electrons` stays as a diagnostic; `LowdinCarry` remains as the solid session's `Carry::Lowdin` option.  Gates on the
FIRST ITERATE (within 1e-5 Ha of the converged energy; measured 1.7e-6): UTCalculation
`MoleculeSession.EveryStepsFirstIterateStartsNearItsAnswer` (two steps) and ITMain `M_Calculation.WaterRestartAtMovedAtomsStartsNearItsAnswer`;
with the carry switched off the first iterate is 4.1 Ha out and the session gate fails.  The earlier V-FACADE-STATE entry above
(its Löwdin carry and Tr = N gate) is superseded by this one.

## ✅ GeometryOptimizer rejected a roundoff-level energy rise after the gradient had converged (lane H, 2026-11-09, 07f5e89e5 + 7bbeb3647)

The row as it stood:
| **`GeometryOptimizer` rejects a roundoff-level energy rise after the gradient has converged** (lane H, 2026-11-09, the `WyckoffMap` rutile model) | at max\|g\| 2e-9 the next step's ΔE is below E's roundoff (E −4.53 Ha); a 1-ulp "rise" rejects the step and cuts the trust radius ×¼ ten times until `TrustCollapsed`, on a point whose gradient (8e-16) had already converged.  A real SCF point's energy noise is its convergence tolerance, far above 1 ulp, so any maxStep tighter than the step that noise allows fails the same way | accept a step whose rise is below an energy noise floor (the surface's own ε, or `energyChange`) when the new point meets the force criteria, or test convergence at the trial point before the rise check; a UT: the quadratic bowl at maxStep 1e-7 converges.  For V-OPTIMIZE-DIP (`doc/OOD-SOLID-Cleanup.md`), which owns the algorithm half · `src/Calculation/GeometryOptimizer.C` (Run) |

**Closed by V-OPTIMIZE-DIP §8 steps 1-2** (`doc/Records/VOptimizeDIP_Design.md` §4).  The algorithm moved to qcOptimize's `BFGS_RFO`
with three noise rules:
1. a rise within δ(here) + δ(there) is accepted;
2. the trust ratio is judged only when the predicted change exceeds the noise;
3. every evaluated point is judged by the client's rule.  A REJECTED trial whose gradient meets the rule is the new
   `Why::GradientDisagrees`, never a radius collapse.

δ is the cost's `ValueNoise`, or 16 ε_mach |value| when the cost states none.  The geometry client's `PESCost` states
`OptimizerOptions::energyNoise`, which `FromEps` sets to eps.

Gates:
- `WyckoffMap.RutileHasOneFreeParameterAndTheOptimizerFindsItsMinimum` runs at maxStep 1e-6, without the 1e-4 workaround;
- UTOptimize `Minimize.ARiseWithinTheValueNoiseIsNotARise`: a variational value noise of 1e-6.  Declared, it converges in 23
  steps; the undeclared twin collapses at step 30.


## ✅ cout precision leaks between prints (lane A, 2026-11-10, 64db52231)

The row as filed:

| **cout precision leaks between prints** (lane A, 2026-11-09, from the solid banner) | several prints set `setprecision(1)` (some with `scientific`) and never restore it, so a later print inherits it: the solid banner read `alpha=0.5` for 0.45 (fixed: it now states its own format), and `[lattice sums] ... reach=3e+01` still prints at the leaked precision.  Sites: `SCFIterator.C` :116 :942 :1055, `Response/Imp/LittleGroup.C` :31, `FieldMixer.C`, `SCFAcceleratorDIIS.C`, `SphericalQNs.C` | every print that changes cout's format restores it (a small RAII `FormatGuard` in qchem.Reporting), or prints through an `ostringstream`; the console renderer of the run report already does · the sites above |

**Closed.**  `qchem.Reporting` gained `report::FormatGuard`, an RAII object that saves a stream's flags, precision and fill
and puts them back when its scope ends.  One is opened at the top of every scope that sends a format manipulator to cout,
or to an `ostream&` it was handed, about 35 sites in 27 files.  Prints that saved and restored precision by hand
(`prec0`) also got one, because `prec0` missed the flags and the early returns.

Seen in the sweep:
- `[lattice sums] ... alpha_max=4e+01 ... reach=3e+01` now prints `alpha_max=36 ... reach=30.3485`.
- Two lines had been blessed WITH the leak, and now state their own format:
  - `[energy] final E_KS[D_out]` read `-1.496295470276e+02`, because the trace row's `scientific` leaked onto it.  It now
    prints defaultfloat at 13 significant figures.  The SCFTrace goldens were re-blessed for that line only.
  - `GPW_Mn2Box.Γ_Becke_Shub_Pol_Smear_KeepsOrder`'s own result line read 10 digits only while an earlier print leaked
    `setprecision(10)`.  anchordiff saw a 1.8e-5 "move" that was 6-digit rounding.

A print that relies on cout's ambient format is the same defect from the other side: a value line states its format.

Not done:
- A runtime detector, for example a gtest listener that fails a test which leaves cout's format changed.  It would
  catch a new leak only on paths the tests reach.
- Math's own `operator<<` writers already save and restore by hand, and are below qcCommon, so they keep their own code.

## ✅ The Ladder's |ΔE/E| hand-off fires on a lucky tie, starves on a cycle (lane A, 2026-11-10, 61c7c7a94)

The row as filed:

| **The Ladder's \|ΔE/E\| hand-off fires on a lucky tie, starves on a cycle** (lane S, 2026-11-09, exposed by E[D_out]) | `SCFAcceleratorLadder` hands DIIS → GDM on \|ΔE/E\| < 1e-6 alone.  `GPW_Si.Γ_U_Ladder_LinearResponseUIsAFixedPoint_Panel` (Si +U, linear D-mixing α 1): its [F,D] / Δρ trace is identical before and after E[D_out] through iteration 26.  On main it handed off at 27 because two MIXED-D energies tied to 2e-7 while [F,D] was still 1.3e-2 (a lucky tie), then GDM finished at 78.  On E[D_out] the DIIS limit cycle (period ~20: iterations 7-12 ≈ 27-32) shows its real ±1e-4 swings, the hand-off waits to 55, and GDM's ~50 linear iterations meet the 100 cap.  **On the panel-red list** (`QCHEM_PANEL_RED`, a4afb9989).  ⚠ The 1e-6 hand-off is the USER's own CLAUDE.md rule ("switches to GDM when ΔE/E<1e-6"): changing its criterion goes to the user with lane A's measurement | owner SCF robustness (lane A, after V-FACADE-STATE): gate the hand-off on [F,D] (or require both) and measure on the panel; take the case off `QCHEM_PANEL_RED` when it goes red · record: this row; traces `~/Code/qchem6-runs/anchors/lane-s-dout_short.log` vs `main-08d9536c_short.log` |

**Closed.**  The tail criterion was not the defect.  The STALL trigger, which exists for "DIIS ran out of steam", was gated on
`DIIS::Exhausted()` (B singular or not extrapolating for 3 steps), and a DIIS that extrapolates fine while going nowhere never reaches
it.  User ruling 2026-11-10 ("yes that sounds like a good exit policy"):
- STALL fires when the best [F,D] has not improved by 0.1 % for 5 DIIS steps, with |ΔE/E| > 1e-8 still required, and without `Exhausted()`.
- The best-[F,D] tracker starts at the first REAL error.  It had been seeded from the err = 0 read before any orbitals, so
  `itsNoImprove` counted from iteration 1.  `Exhausted()` masked this; un-gating without the fix (arm S) handed off at iteration 5
  everywhere and broke the SCFTrace golden.
- The CLAUDE.md tail rule (|ΔE/E| < 1e-6) is unchanged.
- `GPW_Si.Γ_U_Ladder_LinearResponseUIsAFixedPoint_Panel` left `QCHEM_PANEL_RED`.
- New UTs: `SCFAcceleratorLadder.ALimitCycleHandsOffAfterStallStepsWithoutABetterError`, `AStalledErrorOnASettledEnergyIsAPlateauNotAStall`,
  `TheErrorBeforeAnyOrbitalsIsNotABest`.

The measurement (main c70781405 plus a probe; logs `~/Code/qchem6-runs/anchors/ladder-handoff/arm_*.log`).  Summed SCF iterations
per test; `!` = the 100 cap.  Arms: E = today (|ΔE/E| < 1e-6); F x = [F,D] < x alone; B x = both; T = E plus the un-gated stall (landed).

| case | E | F 1e-2 | F 1e-3 | B 1e-2 | B 1e-3 | T |
|---|---|---|---|---|---|---|
| Si Γ U Ladder LR (panel-red) | 136 (h66, cap) | 79 (h14) | 100! | 100! | 100! | **90** (h8) |
| NaF Imp eqColdStart | 40 | 45 | 57 | 45 | 57 | 39 |
| NaF Imp eqExactResume | 38 | 44 | 56 | 44 | 56 | 37 |
| NaF Imp Anchor | 21 | 21 | 25 | 21 | 25 | 20 |
| NaF Becke Imp eqUni | 12 | 12 | 19 | 12 | 19 | 12 |
| Boron UHF Ladder GDM | 11 | 11 | 7 | 11 | 7 | 11 |
| SCFTrace blocked molecule | 22 | 23 | 23 | 22 | 22 | 22 |

The other Ladder cases (LiBox, SiBox ×2, SolidSession, FacadeMatrix, the SCFTrace energy tail) were identical in every arm.  On Si the
DIIS rung is in a period-~20 limit cycle with [F,D] between 1.3e-3 and 1e-1, so no threshold on that signal is a reliable trigger:
|ΔE/E| fires on a lucky tie, [F,D] < 1e-2 on a lucky trough, and [F,D] < 1e-3 or "both" never fire.  [F,D] alone also costs NaF 5-17
iterations, because GDM finishes well from [F,D] 1e-2..4e-2.

Landing sweep `lane-a-ladder1`: short 1498/1498, long 15/15, panel|periodic (4 threads) 25/25; RelChecked builds.  Every WILL_FAIL case
failed for its own known reason (the iteration cap on Na2Box, MnO2 ×2, MnOBox and A_SL_HF_ion 60; Si one-spin m ≠ 0; MnO ordering;
TiO2 53 > 49, the same on main).  anchordiff against main c70781405 moves only the four Ladder cases above, by at most 1.5e-9 Ha.

Caveat seen in arm T, not the hand-off's fault, logged beside "An SCF energy can jump with Δρ blind to it": NaF Anchor's cold SCF stopped
8.9e-7 Ha above arm E's stop, on a GDM step with |ΔE/E| 1.9e-10 while [F,D] was 3e-3.  The restart lands both arms on the same energy to 1.5e-9.

## ✅ Three SCF gate rows, landed 2026-11-02 in d0567558a, closed 2026-11-10 (lane A)

The rows as filed:

| **SCF convergence gates have no real "off": 1e30 is a sentinel** (user via lane G, 2026-11-01: "the real fix is to actually have a proper off flag for each rather than some heuristic guess") | `SCFParams` MinFD / MinΔFD / MinΔE / MinVirial / MinΔρPerElectron use 1e30 for off; `IterationRow` carries it as each column's tolerance, so the GUI draws a gate line at 1e30, and `SCFIterator.C:295` / `RequireLiveGates` / the SCFTrace golden headers test `< 1e30` | lane A: each gate becomes `std::optional<double>` (nullopt = off); the column factories (FDCol etc.) pass it straight to `ColumnData::tolerance`, which already prints no threshold and sends none across the bridge; replace every `< 1e30` test; deck/JSON "off" spelled explicitly; re-bless the SCFTrace headers.  GUI needs no change (no GUI-side filtering -- ruled out as a heuristic).  pybind/ may need a flag to lane G if SCFParams is bound · `src/SCFIterator/SCFParams.C`, `src/SCFIterator/Imp/SCFIterator.C` |
| **The molecular SCF iteration row still prints Δ[F,D]; it should carry ΔE/E** (user via lane G, 2026-11-01: "delta [F,D] should be replaced by delta E/E for iteration log and SCF graphs") | Δ[F,D] was retired as a default gate (1e0b2069), but the molecular console layout still prints it; the periodic layout already prints ΔE/E.  The GUI plots whatever cells `IterationRow` carries, so it needs no change | lane A, with the 1e30 off-flag row: replace the Δ[F,D] column with ΔE/E in the molecular layout, re-bless the SCFTrace goldens · `src/SCFIterator/Imp/SCFIterator.C`, `src/SCFIterator/tests/SCFTrace.C` |
| **Linear D-mixing has no floor on α; a stopped SCF must propagate** (user via lane G, 2026-11-01, fighting a benzene SCF: "the max/min mixing factor (alpha)") | `SCFParams` has StartingRelaxRo / MaxRelaxRo (both in the GUI, lane-g 62071c53) but `LinearMixer` multiplies α by 0.8 on every [F,D]-worsening step with no lower bound.  Separately, the GUI Stop button throws a bridge-local exception from the row sink through `Calculation`/`SolidCalculation::Converge`, which today lets it through unchanged | lane A, with the SCF gate rows: `SCFParams::MinRelaxRo` (default 0 = no floor) through `LinearMixerFactory`, clamped where `itsRelax *= 0.8`; deck key `minRelaxRo`; the GUI adds an "α min" row.  Add a UT that an exception thrown from the row sink propagates out of Converge untouched (Converge must never swallow std::exception).  Open question for later: should a user cancel be an Outcome (a legitimate stop) rather than an exception? · `src/ChargeDensity/Internal/LinearMixer.C`, `src/SCFIterator/SCFParams.C` |

**Found done** while picking lane A's next work (2026-11-10): d0567558a ("SCFParams gates become std::optional; ΔE/E on the
molecular console; MinRelaxRo") did all three.
- `Gate = std::optional<double>` with `Meets`, and decks spell an off gate "off".
- ΔE/E is every layout's column.
- `MinRelaxRo` floors `LinearMixer`'s retraction.
- A UT checks that an observer exception leaves both facades' Converge untouched.

The rows were never moved.  One leftover was fixed on closing: `FacadeMatrix.C`'s SolidProbe still assigned `1e30` to three Gates,
which with `std::optional` made them LIVE gates at 1e30 rather than off; they are now `std::nullopt`.
The third row's open question (should a user cancel be an Outcome?) stays in the live tracker as its remainder.

## ✅ SALC state identity: a molecular SALC state identifies its basis by name, irreps and sizes only (lane A, 2026-11-10, 76bf2f986)

The row as filed:

| **A molecular state identifies a SALC basis by name, irreps and sizes only** (lane A, 2026-11-09, from V-FACADE-STATE) | an AO-blocked molecular basis records its shells (REFUSE), but a symmetry-adapted one records the basis name, the block irrep labels and sizes: a `.bsd` edited under the same name with the same block sizes would restart without a refusal | record the UNSYMMETRIZED basis's shells beside the SALC blocks (the SALC builder holds them) · `MoleculeCalculation::RecordState` |

**Closed.**  `BuildBasis` hands back the raw basis that `PG::SymmetryAdapt` adapts (the shared_ptr the adapted basis already
keeps alive).  `MoleculeCalculation` holds it as `itsAoBasis`, and `RecordState` records its shells exactly as an AO run's:
REFUSE `basis.shellL` / `shellComponents` / `shellPrimitives` / `exponents` / `coefficients`, WARM `shellCenters`.  No new
face on any basis class: a SALC block cannot honestly answer `AoShellSource` (its functions are combinations), so the facade,
which built both, holds the pair.

Coordination with lane G's `basis.fileChecksum` (basisFile runs): the shells come from the basis the run BUILT, so a stated
file records that file's shells and the two keys agree.  An edited file is ONE refusal listing both keys (the checksum also
refuses a comment-only edit the shells cannot see: it is the stricter of the two, never the opposite verdict).
A SALC state saved between 2026-11-09 and this commit refuses on the new keys; none is vendored.

Gate: `M_Calculation.ASymmetryBlockedStateIdentifiesItsBasisByItsShells` (H2O dzvp: the SALC and AO states carry equal shell
keys; before the fix the SALC state carried none).  Sweep `lane-a-salcid1`: short 1513/1513, long 15/15, 0 anchor moves.

## ✅ The 1E lattice-sum screen drops KINETIC terms up to 4e-8 at screenEps 1e-10: it screens on the overlap prefactor (lane B, 2026-11-10, 04fc3e043)

The row as it stood:

· **The 1E lattice-sum screen drops KINETIC terms up to 4e-8 at screenEps 1e-10: it screens on the overlap prefactor** (lane B 2026-11-10, found by the libcint-vs-MnD image gate).  `PG_Cart_MnD::NR_Evaluator::ForImageOffsets` keeps an image when the pair's product prefactor exp(−μd²) ≥ screenEps, the same list for S, ⟨p²⟩ and V_local.  The kinetic kernel carries an extra ~μ²d² over the overlap's, so on Si SIPP_SR the dropped ⟨p²⟩ terms reach 4.4e-8 (overlap 1.5e-10) -- an ε-convergence miss (pin 1: the magnitude screen is the only truncation, and it must answer for the quantity summed), and a STEP of that size in the screened energy whenever a term crosses the screen as atoms or the cell move (a central difference at h = 1e-3 reads it as a 2e-5 slope; `M_LatticePullback` gates at screenEps 1e-16 for that reason).  **SIZE AT PRODUCTION screenEps 1e-10** (lane B probe 2026-11-10, Γ, eps 1e-10 vs 1e-16, the `M_LatticePullback` fixtures): max|ΔT_ij| Si SIPP_SR 1.1e-7, H3 dzvp 1.7e-9, **MnO VA 1.9e-6 Ha** (overlap: 4.6e-9 / 1.7e-10 / 4.0e-8); Σ_ij|ΔT_ij| Si 2.5e-6, MnO 2.3e-5, so the kinetic-energy BIAS is bounded by ½Σ|ΔT| per unit |D_ij|: Si 1.3e-6, **MnO 1.1e-5 Ha**, ten times a μHa gate on a d-metal oxide.  A strain scan (s_xx ∈ ±0.02, 101 points, |D_ij| ≤ 0.1) measured bias ≤ 1.4e-7 (MnO) and a largest neighbour-to-neighbour STEP of 6.9e-9 (Si, MnO), i.e. ~7e-8 Ha per unit |D_ij|; a converged density's d-block elements are O(1).  So the bias, not the step, sets the urgency: MnO-class energies are biased at the 1e-6..1e-5 Ha level.  **SEQUENCED (user 2026-11-10, re-sequenced the same day: "sure do the kinetic-screen fix now"): lane B, NOW, ahead of the PP forces (which wait on Enzyme #3753); its READY lists every moved anchor with its pin-10 re-judgement.**  Next action: screen each series on its own kernel's bound (the kinetic prefactor times its polynomial in μd²), measure the energy move on the GPW anchors (pin 10: re-judge, never refresh), and keep one image list per series.

**LANDED (lane B 2026-11-10, 04fc3e043).**  Each 1E series screens on its OWN kernel's rigorous bound.  Per axis, x_A = u − (b/p)D and x_B = u + (a/p)D give |∫x_A^l x_B^m e^{−ax_A²−bx_B²}| ≤ e^{−μD²} I_lm(|D|), where I_lm sums the binomial terms against M_k(p) = Γ((k+1)/2) p^{−(k+1)/2}.  The kinetic kernel uses l·m·I_{l−1,m−1} + 2a·m·I_{l+1,m−1} + 2b·l·I_{l−1,m+1} + 4ab·I_{l+1,m+1}.  Both are contracted with |c_p c_q| ns_i ns_j and maximised over the shell pair's components.  The reach is bisected past r* = sqrt((La+Lb+2)/(2μ_min)) and memoised per (kernel, eps, shell-type pair) (`NR_Evaluator::KernelBound` / `SeriesReach` / `ForSeriesImages`).  S and T each sum their own image list, and the libcint pullback seam walks the energy series' list (pin 1: one screen).  The ⟨χ_i|g⟩ and ⟨g|h⟩ series behind the KB projectors and the atom-centred overlaps (`GaussReach`) take the same bound with g in the χ_j slot.  Fixing S without them broke `GPW.AtomCentredOverlap*` (3.5e-8 > 1e-12) and the NaF exact resume (first iterate 1.04e-7 off), since a restart needs B = S columns exactly.  Gates (`UTGaussian_BS LatticeSeries.*`): |K| ≤ bound out to 1.25 × reach and |K| < eps past it (Si, MnO, water), and the screened series against a screenEps-1e-16 basis to 30ε (18.6ε / 8.4ε measured; 400ε / 19000ε before).  The local-Gaussian and nuclear series keep the pair-prefactor list (their own open row: per-term screening cannot converge the short PP's double sum).

**PIN-10 RE-JUDGEMENT.**  anchordiff against main-cfc1c5b2 moves 113 / 1537 short and 12 / 15 long.  Largest: Al Γ +1.76e-6; MnO −3.5e-7 (Saved_CP2K), −3.05e-7 (IonicSAD), −2.2e-7 (Ordering); LiF +1.39e-7; the Si Γ family +3.8e-8; Si k222/k311 +1.7e-8/+1.3e-8; NaF +1.6e-8; Mn2Box −1e-8.  β-MnO₂'s deliberately aliased first iterate (42 kHa, refused, the claim) moves +500 Ha through its ill-conditioned overlap.  The independent route is the same runs with ONLY the S / T / ⟨χ|g⟩ series at screenEps × 1e-6, every other screen unchanged, on 20 representatives.  Every NEW energy is within 2.9e-9 Ha of it; every OLD one is off by the full move (Al 1.77e-6, MnO 3.0-3.5e-7, LiF 1.4e-7, Si Γ 3.9e-8, NaF 1.9e-8).  So the moves are the removed bias.  Re-banked: `GPW_MnO.Γ_Shub_Pol_Smear_IonicSAD_eqSAD_Long` (−61.3031131432 → −61.3031134482; reference −61.3031134481) and the `SCFTrace` solid golden (−7.115054455314 → −7.115054417; reference −7.115054416154).  The other anchors hold within their stated tolerances.  `SolidSession.SessionSizesItsRastersOnMatrixElements` goes knownRed: its pilot's re-convergence count is 21 against cap 16 (18 on the reference build too, 9 before), round 3 crawling at E flat to 1e-14 with [F,D] contracting 0.81 per step.  That is the "GDM's line search runs below the energy's noise floor" row; its gate is kept.


### ✅ HF's SAD seed Fock mesh broke the molecule's symmetry (lane A, 2026-11-10)
FIXED (seed half of the §3 row "A stated Shared fill does not guarantee the symmetric state"): an HF run seeded from SAD reaches its
first D through one LDA (Xα) Fock, built inside `tSCFIterator::Initialize` on `qcMesh::MeshParams{}` -- 30 radial × the 12-direction
Lebedev rule, an icosahedron with no C4 axis.  The molecular iterator's SeedStrategy constructor now DEMANDS the seed mesh; the
facades pass the run's resolved mesh (MoleculeCalculation: the entry rung (80, 29) unless stated; AtomCalculation: its own), and
policy row `HFSeedFockMesh` reports it.  Gates `M_Calculation.OxygenSingletHFStatedSharedFromBothSeeds{Aligned,OffAxis}`.

Measured (O₂ singlet HF/dzvp, stated Shared, π_g at the first fill; a temporary print, never committed):

| arm | first-fill π_g split | final E |
|---|---|---|
| HF, SAD seed, old sibling mesh | 13.4 mHa (−0.16389 / −0.15045) | −149.5438874 (broken), 8 iterations |
| HF, core seed | 0; ≤1e-8 every iteration | −149.2962220, 10 |
| LDA, SAD seed | 0 | −149.2631697, 6 |
| HF SAD, sibling degree 7 / 11, aligned | 0 | −149.2962220 |
| HF SAD, sibling degree 11, grid rotated 0.37 rad | 0.096 mHa | −149.2962220 |
| HF SAD, sibling degree 29, grid rotated 0.37 rad | 0.002 mHa | −149.2962220 |

Symmetry blocking on or off gave the same numbers.  So the SAD density itself is exact, and the SCF keeps a symmetric start
symmetric although the shared state is a saddle (the broken one is 0.25 Ha below it): the split was made at the seed only.  The
REMAINDER (protecting Shared against a split from any other source) stays in the §3 row as optional hardening.


Landing sweep against main-40df1233 (`anchordiff --tol 1e-10`): short 1540/1540, long 15/15, the asserts-live RelChecked build
green.  One anchor moved: `M_HF_U.WaterSADseed`, 10 → 9 iterations, energy unchanged (the finer seed Fock is a better start).
The three WILL_FAIL cases fail exactly as they do on main.  Panel (`-L "panel|periodic"`, 4 threads): 25/25, no anchor moved,
the panelRed set identical to main's.

## ✅ The molecular DIIS switched itself off near convergence; the tail ran on linear mixing at 0.5 (lane A, 2026-11-11, bfb995513)

The row as it stood (verbatim):

· **The molecular DIIS switches itself OFF near convergence; the tail runs on linear mixing at 0.5** (lane H, 2026-11-11, from the real relaxations).  `AcceleratorOptions::svTol` 5e-9 is an ABSOLUTE floor on svMin(B), and B scales as |[F,D]|², so once [F,D] ≲ 7e-5 `BuildPrunedB` purges the history to one entry and DIIS never re-engages (the `DIISParams::SVTolRel` comment already says the absolute gate "really detects the residual got small"; the solid door turns the RELATIVE prune on, the molecular json door cannot reach it).  MEASURED, HF/DZVP H₂O₂: cold 13 DIIS + 35 linear iterations; a carried geometry step of 2.5e-4 bohr, 30 linear from a first iterate at [F,D] 1e-4.  Floor off (svTol 1e-20): the near-singular history stalls at [F,D] ~4e-8 and hits the cap, so deleting the floor is not the fix.  The Ladder (DIIS→GDM at ΔE/E < 1e-6) halves a relaxation's SCF iterations (Σ 483 → 275).  Next action: a ruling on the molecular default: the relative prune on the molecular door (as the solid), and/or a MoleculeSession step entering the Ladder (the CLAUDE.md restart rule; `SolidCalculation::Restart` enters at the GDM rung); it moves every molecular anchor's iteration count, so it lands with the panel · `doc/GeometryOptimizationPlan.md` §15 item 2, `src/SCFAccelerator/Internal/Imp/SCFAcceleratorDIIS.C`

**Fix** (user ruling 2026-11-11, "Yes, both" and "we have previously encountered problematic interactions between mixers and DIIS"):
the molecular prune is scale-free (`AcceleratorOptions` svTol 0, svTolRel 1e-4, also on the Ladder's DIIS rung), and while the Fock
accelerator extrapolates the linear D mixer makes no downward move (`tAdaptiveMixer::ExtrapolatedStep`: no late cap, no retraction;
Adapt growth-only toward the stated ceiling).  The relative prune ALONE made it worse (H₂O₂ 483 → 791): the stall was the mixer's damping
stacked on DIIS (the late 0.5 cap and the quarter-step retraction), the same fight as SCFStrategyPlan §3 and LinearResponsePlan finding 5.
Relax 1.0 under DIIS was measured and rejected (the atoms O, Ne, Xe, O_PP_U diverged; the D4 restart).

**Measured**: HF relaxations H₂O 353 → 143, H₂O₂ 483 → 187 summed SCF iterations (lane H's Ladder-for-the-whole-run: 275).
Landing sweep against main-b9ad1768 (`anchordiff --tol 1e-10`): short 1560/1560, long 16/16, panel 25/25 at 4 threads (vs
main-202d1cc3_panel4t), RelChecked build green; WILL_FAIL/knownRed sets and reasons identical to main.  No energy moved beyond
roundoff (largest 2.9e-7 on Slater Z92 HF, a heavy-atom roundoff already seen).  Short-tier summed iterations 6701 → 4264
(124 tests better, 15 worse, worst U/A_PG_DFT Ne 26 → 33).  Solids: only Linear-beside-DIIS runs change (GPW_Al anneal 15 → 9 in
its first stage; PW_NaF/PW_Si atom seeds); Kerker/Pulay solid SCFs are untouched (the MnO₂ panel's −44 each is its Mn pseudo-atom
seeds).  Restarts: the NaF eqExactResume/eqColdStart pair and every SolidState ExactResume case unchanged; GPW_Si U Ladder LR total
85 → 43, but its two restart SCFs 10 → 13 and 7 → 12 — their path is identical, they start from the cold run's looser endpoint
(cold 68 → 18 iterations, first iterate [F,D] 2–4× larger), U_SC identical.  SCFTrace molecular golden re-banked 20 → 16.

## ✅ Li GTH-PADE-q3: 0.64 mHa below CP2K QS on the same basis -- the FUNCTIONAL (lane H, 2026-11-11)

The row as it stood:

| **Li GTH-PADE-q3: 0.64 mHa BELOW CP2K QS on the same basis** (F, correctness; lane H 2026-11-03, HubbardUPlan S6; the 9-30 mHa non-variational defect is FIXED 2026-11-04 = a Hermite3 LMAX=3 table overrun by the C3/C4 monomials, HubbardUHistory 2026-11-04) | Li q3 atom, 12 bohr box, VALENCE_LOWQ_VA liq3: ours −7.2857262 vs CP2K QS GPW −7.2850821 (CUTOFF 2000/4000 agree), 0.64 mHa LOW, route-independent (Becke/uniform XC, densityEcut 480, cp2kCompat), box-independent (L20 −7.2857005).  q3-SPECIFIC: q1 on the SAME basis is 97 μHa ABOVE CP2K, q1 on its own basis 38 μHa above.  Now above the CP2K ATOM floor −7.3007906 (by 15 mHa) | SPLIT BY TERM against CP2K's printed breakdown (core Hamiltonian / Hartree / XC, or our terms at CP2K's density).  CLOSING STEP: tighten `GPW_LiBox.Γ_M2_CP2K_Long`'s 1 mHa tolerance, which sits above this OPEN gap, to the q1 level (~0.1 mHa).  Repro `~/Code/qchem6-runs/Li/mu/q3fixed/gpw_L12.json`; oracle `~/Code/cp2k-runs/Li/atom/qs/li_q3_qs_L12.inp` · HubbardUHistory.md 2026-11-04 |

**Verdict: no code defect.**  The CP2K oracle ran `XC_FUNCTIONAL PADE` (the Goedecker-Teter-Hutter Padé LDA); our `Model::LDA` is
Dirac + VWN5.  The term split pointed straight at it: E_xc ours −1.6667908 vs CP2K −1.6662521 (0.54 of the 0.64 mHa), and on q1 the
sign flips (ours −0.1419458 vs −0.1420346), the signature of two LDA parametrisations crossing with density, not of a PP term.

| CP2K QS, Li atom, L = 12 bohr, VALENCE_LOWQ_VA liq3 | Etot (Ha) | ours | Δ (ours − CP2K) |
|---|---|---|---|
| q3, PADE, EPS_DEFAULT 1e-14, CUTOFF 2000/150 (the old oracle) | −7.2850821 | −7.2857262 | −0.64 mHa |
| q3, PADE, EPS_DEFAULT 1e-16, EPS_PGF_ORB/CORE_CHARGE/RHO 1e-30, CUTOFF 3000/300, EPS_SCF 1e-10 | −7.28508206950 | | (oracle settings move it 2e-10) |
| q3, XALPHA 2/3 + VWN5 (= our LDA) | −7.2857130 | −7.2857262 default grids / −7.2857129 Becke 100/35 | −13 μHa / +0.1 μHa |
| q1 on the q3 basis, XALPHA 2/3 + VWN5 | −0.1840584 | −0.1840431 | +15 μHa |

Decks and outputs `~/Code/cp2k-runs/Li/atom/qs/li_q3_qs_L12{,_tight,_vwn5}.{inp,out}`, `li_q1onq3basis_qs_L12_vwn5`; ours
`~/Code/qchem6-runs/Li/mu/q3fixed/gpw_L12*.log`.  Closing step done: `GPW_LiBox.Γ_M2_CP2K_Long` now gates against the VWN5 oracle
at 50 μHa (was PADE at 1 mHa).  Remainder: OpenWork §3 "A GTH-PADE pseudopotential runs under VWN5" (a policy row: the PP names its
functional, so the code can pair or warn).  Every Li q3 number since the Hermite3 fix stands.  The banked CP2K decks (`IntegrationTests/CP2K/*.inp`, 31 with an XC block) all
state `LDA_X` + `LDA_C_VWN`, i.e. our functional; only this hand-written Li deck said `PADE`, so no other CP2K gate carries the mismatch.
Lesson: copy an oracle deck's XC block from `IntegrationTests/CP2K/`, never type it.


## ✅ rundeck --check and the mixer: --check passed what the run refused (lane H, 2026-11-11, fc087e846)

The row as it stood:

| **`rundeck --check` passes a Pulay mixer with no `pulayDepth`, which the run then refuses** (lane H, 2026-11-03) | `--check` and the run-time admission disagree: a deck that vets can still fail at start | run the mixer's admission (the same Outcome the factory returns) inside `--check`; UT: `scf.mixer Pulay` without `pulayDepth` fails `--check` with the run-time message · `src/Calculation/Imp/Deck.C`, the mixer factory |

**Fix.**  `deck::Resolve` (which `--check` and a run both call) now runs the iterator's own admission, `qchem::ResolveMixing`, on every
stage, beside the spin and mesh pre-flights already there, and rethrows as `deck: scf.mixer -- <the run's message>` (or
`schedule.N.scf.mixer`).  It refuses Pulay without `pulayDepth`, Kerker without `kerkerG0`, and a density history beside a STATED Fock
extrapolator (DIIS, Ladder: R1.1).  The one case left to the run: an `Auto` accelerator on a RESTORED stage, where `MakeAccelerator`
may pick DIIS / Ladder from the saved state; `--check` judges `Auto` as the cold-stage Null.  Gate `Deck.AMixerTheRunWouldRefuseIsRefusedAtResolve`;
`Deck.EveryShippedDeckVets` still passes (no shipped deck is newly refused).


## ✅ A PP set resolves every element the GTH database covers; each entry carries its fitted functional (lane H, 2026-11-11, 359d0b497)

The row as it stood:

| **A deck cannot name Te with a PP: `pseudopotentials.json` lacks elements the GTH data has** (lanes A and B, 2026-11-05) | `BasisSetData/GTH_POTENTIALS.txt` has Te (and U), but a solid deck needs an entry in `src/Pseudopotential/Data/pseudopotentials.json`; two lanes have added Te temporarily and restored the file | generate the entries from the GTH data, or have the deck resolve straight from it, for every element the data covers · `src/Pseudopotential/` |

**What was there.**  The GTH data already had ONE source: `src/Pseudopotential/Data/gth_potentials.json` equals a fresh
`doc/scripts/ParseGTH.py BasisSetData/GTH_POTENTIALS.txt` (checked 2026-11-11).  The gap was the SET (`pseudopotentials.json`,
`gth-lda-valence`): an 18-element hand-written map element -> q.  Every one of its 18 entries was the SMALLEST q the database holds
at LDA, i.e. the set's own stated rule written out, so any element missing from the list (Te) was refused although the data had it.

**Fix.**  `PseudopotentialSet::Valence(el)`: an explicit `valence` entry if the set has one (the EXCEPTIONS, an overlay; none today),
else the rule, `GetGTHValences(el, functional).front()`.  `Covers` follows.  The 18-element list is gone from the json; gate
`PseudopotentialSet.TheBankedValencesAreTheRulesValences` pins the 18 values every anchor ran at.  For the pending PADE policy
(controller's requirement): ParseGTH records per entry the functional of the block's PRIMARY name before the PADE -> LDA alias
(`"fitted"`: PADE for all 161 LDA entries, the key itself for PBE / BLYP / ...), read into `GTH_PP::fitted` and asked through
`PseudopotentialSet::FittedFunctional(el)`.  Nothing reads it yet: the warning or pairing waits on the user's ruling.
Gates: `PseudopotentialSet.EveryElementTheDatabaseCoversResolvesToItsSmallestValenceAndCarriesItsFittedFunctional` (over the whole
periodic table, no count pin), `Deck.AnyElementTheGTHDatabaseCoversResolvesOnTheDefaultSet` (an inline Te + F cell resolves to Te q6,
F q7, Nelec 13 on defaults).  Remainder: no SHIPPED orbital basis has Te, so a Te deck still states its basis (the inline-basis row).


## ✅ valgen's usage heat map showed Gaussian exponents DOUBLED -- not reproduced; gated (lane H, 2026-11-11)

The row as it stood:

| **valgen's usage heat map shows Gaussian exponents DOUBLED** (S; found 2026-11-02) | `valgen --element H --shell 0:5:0.08:20` emits a block with 0.08 … 20 but its usage table lists 0.16 … 40 (exactly 2x).  The table joins `basis.exponents`, written by `ExponentialEvaluator::Announce` (`src/BasisSet/Radial/Evaluators/Internal/Imp/Exponential_Evaluator.C:21`), which serializes its INTERNAL `es` -- apparently a 2α convention for Gaussians -- not the user-facing exponent.  Energies look right; the label is wrong, which defeats the heat map's purpose (choose emin/emax) | confirm the internal convention, then have Announce write the user-facing α (the reporting rule: the code that owns the value reports it in user terms); UT: announced exponents == the emitted .bsd block · this row |

**Verdict.**  On today's tree the heat map's exponent column EQUALS the emitted .bsd block: `valgen --element H --shell 0:5:0.08:20`
labels 0.08 ... 20, and `valgen --element O --shell 0:4:0.2:20 --shell 1:4:0.15:15` labels s 0.2 ... 20 and p 0.15 ... 15, as the
block does.  The row's premise does not hold: the radial Gaussian evaluator's `es` IS the user's α (`Overlap` = I(α_i+α_j, 2l), the
exp(-α r²) convention), so `Announce` already writes user terms and no declaration comment is needed.  The fix that removed the 2×
was not identified (no commit since 2026-11-02 touches the Announce path's arithmetic).  ⚠ A STALE `valgen` binary cost a detour: it is
not in `allTests`, so a sweep build does not relink it, and the stale one against a rebuilt libqchem printed no heat map at all;
rebuild `ninja -C build/Release valgen` before judging valgen's output.  No compensation exists in qchem-GUI or pybind/ (the GUI's
exponent display reads the GPW basis shells, a different source).  Gate: `UTRadial_BS BasisSet_Atom.EachShellAnnouncesTheExponentsItWasGiven`
(Gaussian and Slater, every l of Ar: the announced values == the stated exponents).

## ✅ The CLI apps ride every sweep build (lane H, 2026-11-11)

The CLI apps (`scfrun`, `valgen`, `gpwprobe`, `rundeck`, `gth2upf`) were not in `allTests`, so a sweep or nightly build never
relinked them: a stale `rundeck` against a rebuilt libqchem segfaulted (lane G), and a stale `valgen` silently printed no heat map
(lane H, the doubled-exponent row above).  The root `CMakeLists.txt` now has `allApps` (the five apps) and `allTests` depends on it.
Gate, measured: after touching `src/Pseudopotential/PseudopotentialSet.C` (a module interface), `ninja -n allTests` relinks all five.
A new app in `CLIapps/` joins the `allApps` list.  `pybind/`'s target is separate and unchanged.


## ✅ Shared exponents in valgen: the stale "keep them disjoint across l" advice retired (lane H, 2026-11-11, bf2e2904f)

The row as it stood:

| **Stale 'KEEP EXPONENTS DISJOINT ACROSS l' advice: the reader bug it works around was fixed 2026-10-26 (e7cd6cab)** (S; user 2026-11-02) | e7cd6cab made every orbital basis keep every l of a shared exponent (`ReadShells`, `KeepEachL`; UTs count functions on MnD cart/sph and libcint), and lane B's MOLOPT basis (7 exponents shared across s, p, d) now matches CP2K on CH4.  But the rule still stands in `CLIapps/valgen.C:210` (help text), `src/Calculation/ValenceBasisGen.C:32,47` (module interface comments) and `src/Response/tests/Kernel.C:590`, and the unblocked user idea R1.0b (SHARED RADIALS across l, `doc/Records/CleanupHistory2.md:402`) still reads BLOCKED.  User: shared exponents are WANTED -- integrals evaluate in blocks per exponent (more for HF than DFT/PP) | rewrite the advice (valgen help: sharing is fine and preferred; ValenceBasisGen.C comments ride the next real edit of that interface -- a comment-only change forces a rebuild); give valgen a shared-window form (one window, several l, e.g. `--shell 0,1:6:0.1:10`) and emit it as one shell set; then measure whether the Gaussian integral paths actually EXPLOIT shared exponents (the radial ExponentGrouper does; check the PG/GPW evaluators).  Context (user, 2026-11-02): the MnD integral code's best was ~4x libcint's run time, explained then as weaker exponent blocking than libcint's -- shared radials are where that gap would show; a project for another day, not this row's acceptance |

**Done.**  The advice now reads (controller wording): sharing is SUPPORTED, and is what the shell-block integrals can exploit (OpenWork
§4 "Shared-exponent superblocks"); no speed benefit is claimed until that row is measured.  Rewritten in the valgen `--shell` help, the
`ValenceBasisRecipe` interface comments (`src/Calculation/ValenceBasisGen.C`), and two test comments (`src/Response/tests/Kernel.C`,
`src/Calculation/tests/ValenceBasisGen.C`).  valgen's `--shell` takes a SHARED window `l1,l2:N:emin:emax` (every listed l on the same
even-tempered exponents, an SP-style set; a repeated l is refused); `ValenceBasisGen` already emitted per-l shells verbatim, so the block
is S and P lines on one exponent list.  Gate `ValenceBasisGen.ASharedSPWindowValidatesAndReadsBackWithEveryL`: Al q3 on a shared 6-exponent
s+p window converges, its block lists the window for both l, and `FactoryFromFile` reads back 6 + 6×3 Cartesian functions (every l kept).
R1.0b (`Records/CleanupHistory2.md`) marked unblocked.  Not done (the row's "then measure"): whether the PG/GPW evaluators exploit shared
exponents -- that is the §4 superblock row.

### ✅ The Coulomb fit owns no integration grid; the SAD seed owns its own and drops it (lane B, 2026-11-11)
USER RULINGS (verbatim): "The rho fit should be 100% analytic, no grid."  "The way I think about it any Coulomb fit (to any
fit basis set) has no *integration* grid.  SOmetimes the fit basis set looks like a grid (PW G ball, delta function) but that
is a fit basis detail."  "it sounds like we might need a grid just to get started from SAD?  But SAD is on a grid, so we use
that.  But the grid should then disappear as soon as iterations start."  "Also none of this is Dunlap specific."

Before: `Fit_IBS` (the shared base of the Gaussian `A1_coul` and `A1_exch` fits) owned a private quadrature mesh.  `Norm()` was
a mesh integral (mesh-keyed in the cache after a 585 ppm drift between two meshes), `Overlap(f)` projected a field on it, and
`CreateCDFitBasisSet` took a `MeshParams` only to build that mesh.

- **Hub** (protected; ruling above): `CreateCDFitBasisSet(const Structure*)` on `tBasisSet` and `Orbital_DFT_IBS`, the
  `MeshParams` gone.  `scripts/hub-interfaces.snapshot` regenerated, a two-line diff.
- **Norm option A, both fits**: N = 1/√S(a,a) from the analytic overlap (≈1, op(r) is analytically normalised).  The Coulomb fit
  holds no mesh; the Vxc fit keeps its projection mesh (a nonlinear integral needs one, pin 28).  `OverlapDiagonal` throws
  (R1.0: with the norm analytic its old value would be the all-ones "corrected" answer the row forbids).
- **A field that integrates itself**: data-free capability `BasisSet::SelfIntegratingField::OverlapWith(g)`, the twin of
  `AnalyticFourier`.  `NumericCD` (the molecular SAD seed) implements it on a quadrature it OWNS, built by `MakeSeedDensity` from the
  run's XC `MeshParams` and filed under the report's `seedDensity` scope.  `SCFIterator::Initialize` holds the seed transiently, so
  the grid dies after its one projection.  The Dunlap fitter's `ProjectField` cross-casts to the capability and throws otherwise.
- **Route audit** (no fitter or fit basis borrows a mesh for a seed): δ = values × weights at its own points, which ARE the basis;
  multipole = moments of the δ projection on those same points; PW/GPW = `SeedCD::AnalyticFourier` (radial tables on SAD's own
  grid).  The PW raster-sampling fallback is the G-ball's own representation and no production seed reaches it.  The PW CD fit
  is now `4·Ecut` (was `max(4, relCutoff)·Ecut`; `relCutoff` is 1 for every functional).
- **Gates**: `Gaussian94Reader.TheCoulombFitIsAnalyticAndOwnsNoMesh`; `SADSeed.ItsGridIsItsOwnAndGoneOnceItHasProjected` (Dunlap
  AND the δ direct-sum route; a weak_ptr to the seed mesh expires); `MeshAudit.TheDunlapHartreeIsMeshFreeAtAFixedD` (CH₄: a finer
  mesh moves Exc, Eee and H_Hartree by exactly 0); facade report gates (Hartree has no `auxiliaryFit`, `seedDensity` sits outside
  `hamiltonian`).

Measured: converged totals identical to 12 decimals (CH₄, H₂O; meshes 80/29 and 100/35).  Only the SAD first iterate moved
(CH₄ 4.6e-5 Ha, H₂O 5e-6): the old mesh-Norm error, too small to explain lane A's 13 mHa seed split (that was the sibling's
coarse XC mesh, closed above).

**PIN-10 RE-JUDGEMENT** (the `VxcFit::Auxiliary` gates; reference = new code on a (200,59) mesh):

| case | reference | new | old |
|---|---|---|---|
| F₂ PP AuxiliaryFit | −48.1970585462 | −48.1970563871 (+2.2e-6) | −48.1970701902 (−1.16e-5) |
| H₂O LDA AuxiliaryFit | −75.8808321080 | −1.6e-6 | −4.8e-6 |
| O₂ triplet LDA AuxiliaryFit | −149.3018777556 | −6.0e-6 | −4.7e-6 (inside the 4.2e-6 mesh error) |

F₂'s anchor re-banked to the new value.  Landing sweep against main-202d1cc3 (`anchordiff --tol 1e-10`): short 1554 (moves:
the three Auxiliary gates above; ValenceBasisGen.PseudoAtomOrbital +1.6e-8; GPW_Si.Γ_U_PseudoAtomic3p −6.1e-9; iteration-only:
M_Sym water DFT 118→50 / 112→48, OxygenTripletLDA 29→36, its AuxiliaryFit twin 34→29, MeshPilot +1); long 15/15, 0 moved; panel at 4 threads 25/25, the
panelRed set failing for the same reasons as on main (β-MnO₂ Kerker_Pulay −1.6e-6 is its unconverged 40th iterate at the cap);
RelChecked allTests green.


## ✅ A stated linear ceiling beside the Fock DIIS hit the cap: the damped step started from the wrong density (lane A, 2026-11-12, 5ad897099)

Found by lane G (GUI test `test_alpha_max_caps_the_linear_mixing_step`): water LDA dzvp on the molecular facade, linear mixing at a
STATED start 0.2 and ceiling 0.3 beside DIIS, converged on 993e70f2 and hit the 100-iteration cap on fa324a0b, [F,D] spiking to ~1
every few steps.  It is a regression from (a′) bfb995513, which let the damped step run beside every extrapolation (no late cap, no
retraction), so the step's base now mattered on every step.

**Diagnosis.**  F is affine in D, so the DIIS Fock F* = Σ c_k F(D_in,k) = F(D̄) with D̄ = Σ c_k D_in,k, and this step's D_out is the
diagonalisation of F(D̄).  A damped step must therefore be (1−α) D̄ + α D_out.  The code damped from THIS step's own D_in, which pairs
the output of one point (D̄) with the input of another.  The error is largest when the weights are large and of mixed sign, i.e. at a
small svMin: those are exactly the spike rows.  At α = 1 the base drops out, which is why default runs never showed it.  So the premise
in `Records/SCFStrategyPlan.md` §3, that a CONSTANT damping composes with DIIS, holds once the damping is anchored at D̄.  The rejected
alternative, "relax 1.0 under DIIS" (option A), broke the Si Γ restart and the damped-start atoms O, Ne, Xe and O_PP_U.

**Fix.**
- `SCFAccelerator::ExtrapolationWeights()` publishes (Focks ago, c) for this step: DIIS stamps each history entry with its
  `CalculateProjections` count, the Ladder forwards to its active rung, and the other accelerators return none.
- The ITERATOR records the input of every Fock fed to the accelerator (the seed's, a carried state's refill, each step's), forms D̄,
  and hands it to `tAdaptiveMixer::ExtrapolatedStep`.
  - It must be the iterator.  A first version kept the inputs in the mixer and THREW on `GPW_Na.k222s_Imp_Smear_GlobalMu_Anchor` and
    `GPW_MnBox.Γ_M6_Smear_eqFinite`: a carried smeared restart puts the seed's Fock into the DIIS history (its [F,D] is already below
    the engage gate) before any mixer exists.
  - A second version recorded `itsCD` and missed that at α < 1 the Fock is built from the mixer's own mixed density, so it recorded
    the wrong density.
  - Field mixers (Kerker, Pulay) record nothing to copy.
- When D̄ cannot be formed, the step damps from this step's input as before and a `[handoff]` line says why.  That is the case when a
  weighted Fock's input is no density matrix of this run: a matrix-free or core-guess seed, the HF bootstrap's LDA sibling, or a Fock
  from an earlier stage.  It fired 0 times in the sweep.

**Measured.**
- Gate `CalculationFacade.AStatedLinearCeilingBesideTheFockDIISConverges` failed on main (the cap) and now converges in 10 iterations
  (the free run takes 8), with E equal to the free run's to 1e-8.
- The SCFTrace molecular golden was re-banked: rows 5–16 move in the 4th digit, still 16 iterations, E_tot identical.
- Sweep lane-a-dbar2 against main-c8e09cb4:
  - short 1580/0 passed.  75 tests moved; iterations 2189 → 1987 (61 fewer, 12 more), the worst being PW_NaF.Γ_Anchor 70 → 88.
    The largest |ΔE| is 3.4e-7 Ha (Slater_Low A_HF_P Z92, 13 → 14 iterations).
  - long 15/0 passed, 1 moved (MnO2 79 → 65).
  - panel at 4 threads 25/0 passed, 6 moved, all with fewer iterations.  Its 3.5e-5 Ha is the energy of a knownRed run at its
    40-iteration cap, failing for the same reason as on main.
  - RelChecked builds clean, and the WILL_FAIL reasons match main's.
- The 0.3-beside-DIIS cases in the short tier (Al FCC Γ, the Si atom-in-box Ladder and fold A/B) all pass.  The Si LR panel run is at
  α = 1, so the fix leaves it untouched.

## A cache key is exact (closed 2026-11-12, lane H da67bfd27; found by lane A)

The row as it stood (verbatim):

| **`Structure::ID()` keys integral caches at 6 significant digits** (lane H, 2026-11-10; UNVERIFIED) | `SiteID` (`src/Structure/Imp/Atom.C`) prints R at the stream's default precision, and `Structure::ID()` is the structure half of the process-wide cache key (`theCache` in `Orbital_1E_IBS` Nuclear, `GPW_IBS` LocalPP / SeparablePP).  At |R| ~ 10 bohr that resolves ~1e-4 bohr, so two geometries closer than that (a finite-difference step, a converging optimizer) could share another point's cached integrals.  The cell half fixed the CELL half of the GPW and PW keys (`CellGeometry::KeyFragment`, %.17g); the positions half is this row.  Not yet shown to bite: whether the basis half of the key (`BasisSetID`) already pins the centres at full precision decides it | Next: a unit gate that two structures 1e-7 bohr apart give different Nuclear cache keys; if they collide, print R at %.17g in `SiteID` (it moves no number) · `src/Structure/Imp/Atom.C`, `src/BasisSet/Imp/Orbital_1E_IBS.C` |

**What bit.**  The process-wide integral cache (`IntegralsCache_RAM`) keys every entry on `BasisSetID()` strings, plus `Structure::ID()`
for the Nuclear / PP matrices and `MeshParams::ID()` for the mesh-keyed ones, and those strings were built by STREAMING doubles
(`operator<<`, 6 significant digits) or `std::to_string` (6 FIXED decimals).  Lane A: tight SCF on H₂O₂ in a fresh process vs the same
geometry after a run with one O shifted 3e-6 bohr gave a 2.8e-5 Ha difference, and a BFGS relaxation that revisited within 1e-6 bohr
took a spurious minimum and collapsed its trust radius.  Reproduced by the new gate before the fix: E(B|A) − E(B) = 3.12e-5 Ha.

**Audit (every string that feeds a cache or an identity).**
| writer | defect | fix |
|---|---|---|
| `PGData::BasisSetID` (MnD Cartesian; libcint wraps it) | streamed centre (6 digits), streamed radial = exponents only, 6 digits, NO coefficients | `TypeID@KeyString(centre):pol` |
| `SphData::BasisSetID` (MnD spherical) | the same, plus the spherical coefficients streamed | same, coefficients KeyString'd |
| `GaussianRF::TypeID` (SALC grouping, and now the radial half of the PG keys) | `std::to_string`: exponent < 5e-7 read 0.000000 | KeyString |
| `SiteID` / `Structure::ID` (Structure_ID_t: Nuclear, LocalPP*, SeparablePP) | streamed R | KeyString (body only: Structure is a hub) |
| `ExponentialEvaluator::RadialID` (atom BasisSetID) | even-tempered: first and last exponent only, 6 digits | every exponent |
| BSpline `RadialID` | 4 knots, 6 digits | the whole knot vector |
| `GPW_Evaluator::IDFragment` / `LocalPPShortIDFragment` | k, dEcut, ladder to_string; tolerances keyed on `Describe()` (banner, 6 digits) | KeyString; new exact `GPWTolerances::KeyFragment` |
| `PW_Evaluator::IDFragment` | k, Ecut to_string | KeyString |
| `APW_IBS` / `LAPW_IBS::BasisSetID` | NO k and NO cell in the key; Rmt, Elin, Znuc to_string | k + reciprocal cell + KeyString |
| `MeshParams::ID` (Mesh_ID_t) | every double to_string (angRot in radians!) | KeyString |
| `CellGeometry::KeyFragment`, the PG_Cart PP memo (`KeyOf`), primitive interning (Cache2/3) | already exact | -- |
| `DeltaFit_IBS` / `MultipoleFit_IBS::BasisSetID` | no geometry at all | LATENT: per-instance tables, never a global key today |

**Gates.**  Ulp gates per writer (UTStructure `CacheKeys`, UTGaussian_BS `M_CacheKeys` over MnD/libcint × Cartesian/spherical,
UTMesh `MeshParamsID`, UTLattice_BS `GPWTolerancesKey`); UTCalculation `CacheKeyExactness`: H₂O₂ HF/DZVP at two geometries 3e-6 bohr
apart, either order in one process, each equal to its fresh energy (the string-keyed cache cleared between) -- red before, 0.0 after.

**Exposure audit.**  Short + long sweeps against c978cd520: 0 tests moved (energy and iteration count, 1e-10).  The FD gates in the
collision band did NOT collide: `M_GeometryDerivatives`' h = 1e-6 gate differentiates a closed-form φ (no cache), its h = 1e-5 jet gates
evaluate basis functions pointwise (no cache); the integral-matrix FDs (`ForceFacade`, `WyckoffMap` strains, the relaxations) step 1e-5
on coordinates below 10 bohr, which a 6-digit key still separated.  The one test that changed: the `M_GeometryDerivatives` ERI4 cross-pair
FD called `AccumulateDirect` on a pair that was canonical only by the OLD string order ("Contracted" < "Primative"); it now uses the
canonical-pair `AccumulateDirectBoth` / `ExchangeBoth`, which order the pair themselves.  No anchor moved, so no pin-10 re-judge.

**Ownership (CLAUDE.md "when a cache needs an awkward key, suspect the LOOP").**  The per-basis matrices are keyed by a string that
names the whole basis and its geometry, O(N functions) long, compared on every lookup, and they outlive the basis instance that made
them (a relaxation keeps every geometry's ERI4 until the RAM cap).  The cross-instance reuse they buy is small (a session's reference vs
single point; the test suite).  Proposal: the per-basis integral matrices live ON the basis instance (no key at all, the collision class
gone by construction, memory bounded by live bases), while the primitive-level caches (Cache2/3: content-interned, exact keys, real reuse
across one-atom FD steps) stay global.  A BasisSet hub change: put to the user by the controller, not built here.

## ✅ The relaxation tests' SCF gate, and the converged-DIIS tail: the default gate is enough, the Ladder and a stall exit buy nothing (lane A, 2026-11-12)

The question (controller, after the D̄ fix): do the molecular relaxation and force tests need their MinΔρ/N 1e-9, and is there a lever
in the converged DIIS tail (the Ladder, a stall exit)?  Measure only; the probe was never committed.

**Rules, fixed before the run.**  H₂O₂ and H₂O, dzvp on the molecular facade, BFGS under `OptimizerOptions::FromEps(1e-6)` (step
tolerance max|g| = 4.5e-5 Ha/bohr).  Every path point is also converged by a reference SCF (Δρ/N 1e-11, [F,D] 1e-9).  The slack of a
gate is max over the path of |F_gate − F_ref| / 4.5e-5.  A gate is ADEQUATE iff (1) slack ≤ 0.1, (2) no SCF hits its cap, (3) end to
end it reaches the same minimum as the 1e-9 gate to the test's tolerances (r 1e-4 bohr, HOOH 0.5°), and (4) its BFGS step count is
within 1 of the 1e-9 gate's.

**Table** (main 946a2e59a + the probe; log `~/Code/qchem6-runs/H2O2/laneA_tailprobe_exactkeys_20261112.out`).  All gates use [F,D] 1e-5.

| gate | H₂O₂ path: SCF iters (13 pts) | slack | H₂O path: iters (6 pts) | slack | H₂O₂ end to end | verdict |
|---|---|---|---|---|---|---|
| Δρ/N 1e-4 (default) | 103 | 0.032 | 43 | 0.017 | 12 steps, same minimum | ADEQUATE |
| 1e-6 | 105 | 0.019 | 43 | 0.017 | 12, same | adequate |
| 1e-7 | 132 | 0.0025 | 53 | 7e-4 | 12, same | adequate |
| 1e-8 | 159 | 1.6e-4 | 61 | 9e-5 | 12, same | adequate |
| 1e-9 (the tests until now) | 182 | 1.8e-5 | 72 | 2e-6 | 12, same | reference |
| Ladder, 1e-9 | 296 | 0.0017 | 113 | 4.6e-4 | 12, same (293 iters) | adequate, +63 % iterations |

No SCF hit a cap; |ΔE| against the reference is ≤ 2.5e-11 Ha at every gate, and every end-to-end minimum is PySCF's to ≤ 1.6e-11 Ha.

**The 1e-7 failure was not the optimizer.**  On the first run (5ad897099) the 1e-7 gate failed rule 3: its path reached the PySCF
minimum, then climbed 1e-6 Ha over eight steps until the trust radius collapsed.  It was a converged energy that depended on earlier
runs in the process: the integral cache keyed geometries by printed doubles (6 digits), so a revisit within ~5e-6 bohr of an earlier
point got that point's integrals (proof: H₂O₂ at R10 alone vs after R10 with one O shifted 3e-6 bohr, 2.8e-5 Ha apart).  Lane H made
every cache key exact (da67bfd27, "A cache key is exact" above); on that tree the 1e-7 row passes all four rules, and the 1e-9
end-to-end run, which follows four other relaxations in the same process, lands within 1.5e-11 Ha of PySCF, so the 5e-8 path difference
seen after earlier tests is gone too.

**Verdicts.**
- *Loosen the gate*: the default is adequate on both paths with 3 % force slack, so the 1e-9 the tests set was ~3 orders of magnitude more
  than their claim needs.  Moved (lane A, 2026-11-12): the two `MolecularRelaxation` tests (`RelaxationGate()`), and the seven force tests
  whose claim holds at ANY density (`AnyD()` in `ForceFacade.C`: a term's analytic force against the finite difference of its energy at
  frozen D, and the per-term sum identity).  The claims about the RECONVERGED energy or a converged state (`…OfTheReconvergedEnergy`,
  the symmetry-blocked vs free force, Tr(WS) = Σfε) keep `Tight()`: the default gate's force error, ~1.4e-6 Ha/bohr on H₂O₂, is the size
  of their 2e-6 tolerance.  Per-test SCF iterations, tight → default: H₂O relaxation (both algorithms) 143 → 87, H₂O₂ 182 → 103,
  ATermsEnergyAtFixedD 11 → 8, ADSpike AD force 11 → 8, PP fixed-D 12 → 9, Dunlap fixed-D 11 → 8, HF Coulomb/exchange 40 → 31, the two
  E1 tests 1 → 1.  Wall time barely moves (a point's cost is its setup and its ERI4, not its SCF tail), so this is a claim-honesty change
  more than a speed one.
- *The Ladder*: no lever.  It costs 63 % more SCF iterations on these molecules and gives no accuracy that matters.
- *A stall exit*: nothing to catch.  The tail converges steadily (~2.5× per iteration, no plateau), so an exit judged by a fixed rule never
  fires before the gate does.


## An orbital key has no bound on n (closed 2026-11-12, lane H)

The row as it stood (verbatim):

| **The PW stress gates abort under live asserts: `Orbital_QNs.C:26` `n-1<n_max`** (lane H, 2026-11-12; lane H's own tests) | `HamiltonianStress.OnPlaneWaves{Si,NaF}sStressIsQEs` (UTCalculation) abort in a `-DQCHEM_RELCHECKED=ON` tree (lane-h c978cd520 and main's nightly 1bfae076 alike); green in every NDEBUG sweep, so a Release run reads past the invariant silently.  Assert-live from the stress landing on: RelChecked was BUILT there, never RUN | find which `Orbital_QNs::SequenceIndex` is asked for an n past its table on the PW stress path: a real out-of-range n (then an Outcome, or a throw at the table's entry point -- never an assert alone if a user can reach it, CLAUDE.md) or the test's basis; queued after the cache-key fix, before PADE · `src/Symmetry/Imp/Orbital_QNs.C`, `src/Calculation/tests` HamiltonianStress |

**What it was.**  `Orbital_QNs::SequenceIndex` packed the key as `Irrep::SequenceIndex()*300 + (n-1)`, and an assert stood guard on
`n-1 < 300`.  A plane-wave block has as many levels as plane waves (Si and NaF at the stress cutoffs: more than 300 per k-block), and
`tIrrepWF::FillOrbitals` files every level in `EnergyLevels`' `std::map<Orbital_QNs,…>`.  So under live asserts it aborted.  In
Release the assert is dead and (block I, n 300+m) became the SAME key as (block I+1, n m):
- the map silently dropped the second level of each colliding pair;
- `EigenRows`' spin pairing (`FindOrNull`) then read the wrong level into the eigenvalue table.

It touched the display and report path only; no energy reads that map.  It was user-reachable by any PW run at a production
cutoff, and silent in every sweep build.

**Fix.**  The radix is gone.  `Orbital_QNs` orders LEXICOGRAPHICALLY (block key first, then n) through its own `operator<`.  For two
`Orbital_QNs` that operator is an exact match, so it wins over `Irrep`'s.  `SequenceIndex` is `Irrep`'s again, the BLOCK key, which is
what every caller that compares blocks wants (`EnergyLevels::merge`, `TransitionDensity`, `SelectionRule`).  There is no bound left to
check, so the CLAUDE.md "check the table bound once and throw" rule has nothing to guard.

**Gates.**
- UTSymmetry `SymQN.OrbitalQNsOrderIsBlockThenNWithNoBoundOnN`: 12 distinct keys for n up to 5000 in two blocks; block-major order,
  n ascending within a block.
- RelChecked: `HamiltonianStress.OnPlaneWaves*`, 4 of 4 green, where they aborted before.
- Short sweep 1596/0, long 15/0, both 0 moved at 1e-10 against the cache-key state (da67bfd27).


## PADE, and the PP / functional check (closed 2026-11-12, lane H)

The row as it stood (verbatim):

| **A GTH-PADE pseudopotential runs under VWN5, not the PADE LDA it was fitted with** (lane H, 2026-11-11, from the Li q3 row) | every GTH-PADE PP (the default table) is fitted with the Goedecker-Teter-Hutter Padé LDA; our `Model::LDA` is Dirac + VWN5.  The two differ by 0.6 mHa on the Li q3 atom (89 μHa on q1, opposite sign), all of it in E_xc.  Not a code defect (pin 31: a model choice), but the code can SEE the mismatch: the PP names its functional, now as a query (`PseudopotentialSet::FittedFunctional(el)` / `GTH_PP::fitted`, "PADE" for every LDA entry; lane H 359d0b497) that nothing reads yet | **USER RULING 2026-11-12: option (a)** (*"I agree a."*): OFFER PADE (libxc `LDA_XC_TETER93`, id 20, through `XCFunctional`'s libxc id) as a functional a run STATES, deck/facade spelled like the others, the GUI-facing name through the library only; and WARN AND RUN when a PP's `FittedFunctional` differs from the run's functional, naming both, into the run report (`report::Set` under the caller's `policy` scope) and the console.  No automatic switch (a silent substitution); VWN5 stays the default LDA, so no anchor moves.  Gates: PADE vs CP2K `XC_FUNCTIONAL PADE` on Li q3 (−7.2850821, μHa); the warning fires for GTH-PADE + LDA and is silent for GTH-PADE + PADE.  Owner lane H, queued after the forward-ρ gates · `IntegrationTests/GPW/Li.C` oracle block |

**What landed** (user ruling 2026-11-12, option a, and the user's follow-ups the same day).

- **PADE is a model a run STATES.**
  - `Hamiltonian::Model::PADE` is libxc `LDA_XC_TETER93` (id 20), built through `XCFunctional`'s libxc id.
  - Deck spelling: `"model":"PADE"` (molecule) and the new `solid.model` key.  The key is additive: an existing deck without it
    stays LDA (the user's backwards-compatibility convention).
  - `Hamiltonian::Name` / `ModelFromName` give the GUI its name through the library.
  - The solid, molecule and pseudo-atom paths all build it.
  - VWN5 stays the default LDA.  No automatic switch.
- **The comparison is on LIBXC IDS, never names across schemes.**
  - `Hamiltonian::LibxcIDs(XCFunctional)` gives the run's set: Dirac + VWN5 = {1,7}, PADE = {20}.
  - `LibxcIDsOfFitted(cp2kName)` maps every fitted name in the GTH table: PADE, PBE, BLYP, BP, OLYP, PBESOL, HCTH120, HCTH407.
  - An unmapped name THROWS by name, never a silent match.
  - The CP2K name stays the display label.
- **The pre-run query.**
  - `Hamiltonian::PPFunctionalChecks` gives, per element: fitted label, fitted ids, run label, run ids, match yes/no, and the model to
    state to match it.
  - `MoleculeSetup::PPFunctionalChecks()` and `SolidSetup::PPFunctionalChecks()` answer it without running, so the GUI reads it.
    Lane G binds this; it does not re-derive the mapping.
- **The policy** `policy::PPFittedFunctional(checks)` is WARN AND RUN, and says what to do: "state model PADE to match the GTH-PADE
  fit, or use pseudopotentials fitted for <run>", or, when no model matches, "use pseudopotentials fitted for <run>".
  - It writes one row (`report::Set` under the caller's scope, detail per element with label and ids) and one console line.
  - It fires on the molecule (before the `hamiltonian` scope, which holds meshes and terms only), solid and pseudo-atom paths.

**Gates.**
- `GPW_LiBox.Γ_PADE_M2_CP2K_Long`: Li q3 PADE −7.2850697 against CP2K `XC_FUNCTIONAL PADE` −7.2850821, so +12 μHa (gate 50 μHa).
  It files no warn row.
- `GPW_LiBox.Γ_M2_CP2K_Long` (VWN5) files the row once per Hamiltonian build: the solid schedule builds two, so the gate is ≥ 1, not
  a count pin.
- UTCalculation `PPFittedFunctional.*`:
  - the names round-trip;
  - the libxc id sets;
  - an unmapped name is refused;
  - every table name is mapped;
  - the advice wording;
  - a PBE fit warns under PADE;
  - silent on a match;
  - the molecule and solid setups answer the query;
  - the Si pseudo-atom through the facade.
- `audit-pp-choice` and `HubInterfaceAudit` green.  Short and long sweeps against main-c7716e02: 0 moved (see the landing commit).
## ✅ Per-run thread count (lane G, 2026-11-12, b49924e25)

The row, verbatim:
| **Per-run thread count** (user 2026-11-12, GUI feedback 35: "The user should have the ability to select thread count for a run") | `WorkerThreads()` reads `QCHEM_OPENMP_THREADS` ONCE per process (a static), and the BLAS count is pinned when qcCommon loads, so the in-process GUI (qchem_py) cannot choose threads per run; the override hook `ScopedWorkerThreads` is test-only | **lane G**: a run key (`run.threads`) applied as a scope for the run: OpenMP through the existing hook (no longer test-only) AND the BLAS count, both restored on exit.  Gates: one process runs at 1 and at 4 threads and each run report says its count; Etot agrees to 1e-12 (bit identity only where it is gated, the ERI4/3C fills; report any reduction-order difference); an unset key keeps today's behaviour · `src/Common/Parallel.C`, `src/Calculation/Deck.C` |

DONE: `ScopedWorkerThreads` left test-only and scopes BOTH counts -- the OpenMP regions (`WorkerThreads`) and the BLAS pool
(`openblas_set_num_threads`; `BlasThreads` answers the override) -- restoring both on exit; `qchem::ThreadCounts` (0 = the process's
own) is a run's statement of them.  The deck reads `threads` {openmp, blas} (stated-only in the record, a negative count refused;
an old deck reads as before); `deck::Run` holds the scope for the whole run, the bridge per call (build, converge, field);
`qchem_py.Threads(openmp, blas)` is the same scope as a context manager around ANY run, molecule or crystal (structure-neutral).
`ReportSCFRecipe` files `advanced.threads` for every facade.  Gate `UTCalculation`
`Deck.TheRunsThreadsAreScopedReportedAndMoveNoEnergy`: one process, Si Γ at 1 and 4 OpenMP threads (libomp linked), each report files
its counts, both restore; Etot -7.115067799802988 vs -7.115067799802985 (3.6e-15, reduction order; gate 1e-12).  Short sweep
1589/0, 0 moved against main-fd643121.  REMAINDER: the GUI's per-run thread picker (lane G, after this lands on main).

## ✅ `solid.orthoTol` reached a Cholesky solver that ignores it (lane G, 2026-11-12, 1c3410f11)

The row, verbatim:
· **`solid.orthoTol` has two meanings, and the solid default prints a std::cerr warning about it** (user 2026-11-12, GUI feedback 36: "Warning: LASolverCholesky ignores TruncationTolerance (1e-06) ... Is this a concern?").  Harmless to the numbers: the autoTrim floor `orthoTol` is ALSO handed to `LASolver::Factory` (SolidCalculation.C 645/949/953/2250) with the solid default `ortho = Cholesky`, which ignores it and says so on std::cerr, bypassing the run report.  **lane G**: split the two -- the autoTrim floor vs a truncation tolerance for a truncating LASolver, passed only when the stated ortho uses it; remove the cerr line (a genuinely ignored stated tolerance is a report entry).  Gate: the solid default emits no warning; a stated truncating ortho still receives its tolerance · `src/LASolver/Imp/Factory.C`, `src/Calculation/SolidSetup.C`.

DONE: not two meanings after all but ONE floor with two readers -- the vet-stage trim and a TRUNCATING ortho solver (the vet's metric
is that solver's own drop count at the floor).  `SolidCalcOptions::SolverTruncation()` hands it to Eigen / SVD / CholeskyPivoted only;
the LASolver factory's std::cerr lines (Cholesky, Auto) are removed; the run report files `basis.orthoTol` {value, solverTruncates}.
The deck key and its meaning are unchanged.  Gate `Deck.OrthoTolIsTheTrimFloorAndReachesTheSolverOnlyWhenItTruncates`.

## ✅ SCF panel iteration budgets predate the raster pilot (C2 step 3): the pilot's re-convergence is now counted apart (lane A, 2026-11-12, 17ef37e6e)

The row (verbatim, from `doc/OpenWork.md`): `GPW_TiO2.k222_Pol_Smear_Kerker_Pulay_Converges_Panel_Long` ran over its budget of 49
(55 on main-fd643121, 59 on main-c153c0fb) since the energy-consumer raster pilot landed: the SCF converges, then the pilot finds
Hartree under-resolved and re-converges.  A budget gates the SCF RECIPE, not the raster audit.

Fix: `qchem::AuditSCF` (`src/Common/SCFCap.C`) scopes the pilot's re-converge in `SolidCalculation`.  Its iterations go to
`IterationBudget::Audit()`, printed beside the budgeted count and not gated.  `SetupSCF` (atomic seed solves) stays hidden from
budgets entirely.  Pinned by `SCFCap.ABudgetCountsTheRunsIterationsAndPrintsAnAuditsApart` (UTCommon).

Panel (4 threads, `lane-a-tio2budget_panel4t.log`, the new panel baseline): TiO2 reads `38 SCF iterations (budget 49) + 17 audit
re-convergence iterations (not budgeted)` (38 + 17 = main-fd643121's 55), and TiO2 left `QCHEM_PANEL_RED`.  The other cases that run the
pilot now show their audit too: β-MnO2 dense-d 25 (59) + 22, MnO AFM-II imposed 14 (18) + 4, MnO AFM-II free 15 (19) + 4.  Sweep: short
1597/0, long 15/0, panel4t 25/0, RelChecked built; `anchordiff` 0 moved (energy and summed iterations) vs main-2eb32dee short/long and
main-fd643121_panel4t.

## ✅ Structure-neutral seed and Gaussian angular form (lane B, 2026-11-12, bdeabff3e)

The row as it stood (verbatim):

| **Structure-neutral seed and Gaussian angular form** (user 2026-11-12, GUI feedback 31/32: "we should strive to make seeding and spherical/Cartesian options structure neutral"; on landing per-path molecular binding fields meanwhile: "Wait for neutral") | the same choice is held two ways.  ANGULAR: `MoleculeSetup` `CalcOptions.angular` (enum `Angular`) vs `SolidSetup` `GaussianBasisRecipe.spherical` (a bool, the spherical lattice view).  SEED: one `SeedStrategy`, but two Auto rules (molecule `AutoSeed`: SAD for DFT, else the core guess; solid: IonicSAD), and IonicSAD / Uniform are refused for a molecule -- implementation history (V2.2, the periodic valence form factors), not chemistry: `IonicSADTargets` are per-site formal charges, which a molecule has too.  The binding has two front doors (`qcb_request` fields vs the deck), so the GUI offers both choices on crystals only (qchem-GUI 2eb3e92; a molecule that states one is refused) | **lane B**: ONE basis-recipe angular option both setups share; ONE Auto seed rule; IonicSAD for molecules.  The molecular spherical + point-group refusal STAYS until the SALC builder handles spherical shells (`doc/OldPlans/SphericalSALCPlan.md`).  Then lane G wires both binding front doors and drops the GUI's crystals-only guard · `src/Calculation/MoleculeSetup.C`, `src/Calculation/SolidSetup.C`, `src/ChargeDensity/Seed.C` |

**Landed.**
- **One angular option.** `BasisSet::Gaussian::Angular {Cartesian, Spherical}` is used by both setups: `MoleculeSetup`'s private
  enum is gone, and the solid's `GaussianBasisRecipe::angular` replaces `bool spherical`.  The deck key is `basis.angular`; the old
  `basis.spherical` still reads under `// DECK-ALIAS: basis.spherical -> basis.angular (2026-11-12)` and throws only when it disagrees.
- **One Auto seed rule**, `qchem.SeedPolicy::ResolveSeed`, called by both setups; it files a `policy` row `AutoSeed`.  A stated seed is
  honoured; otherwise: no density in the iteration-0 Fock gives the core guess; a species the seed library lacks gives the core guess and
  a WARN (user ruling (a)); charges stated, or a periodic structure, give IonicSAD; otherwise SAD (user ruling (1), "Derived only if
  periodic").
- **IonicSAD for molecules**, on the all-electron library.  Measured against SAD it reaches the same state (within 1e-7) but costs
  iterations: H₂O 8 → 10, LiF 8 → 10, OH⁻ 9 → 10.  That is why isolated structures default to SAD.
- No default changed.  A solid with an uncovered species, which threw, now runs on the core guess with a WARN (`GPW_Al`).

**Correction to the row.**  "The molecular spherical + point-group refusal STAYS" was never true of the code: the SALC builder has
handled the in-house MnD spherical basis since S3a/S4 (`doc/OldPlans/SphericalSALCPlan.md`).  The only refusal is libcint-spherical +
symmetry (`MoleculeCalculation.C`, S3b).  The claim came from a stale comment on `CalcOptions::angular` in `MoleculeSetup.C`, rewritten
2026-11-12.  Nor is there a C++ refusal of a Uniform seed for a molecule.

**Remainder (other rows).**  Lane G wires both binding front doors to `Angular` and `SeedStrategy::Default`.  The pseudopotential seed
library is its own row ("A pseudopotential run seeds from the VALENCE library for its q, on every structure").



## ✅ A Kerker-preconditioned mixer ERASES the seed's magnetization: a reporting split (lane B, 2026-11-12, bd4169fae)

The row as it stood (verbatim):

· **A Kerker-preconditioned mixer ERASES the seed's magnetization** (lane G 2026-11-12, from the user's NiO report "the magnetic moments are wasting away"; owner lane B, after its seed READY).  NiO_AFM2 VALENCE_LOWQ_VA, Γ, siteSpins +-00, imposed Shubnikov, IonicSAD (Ni²⁺ moment 2 exists).  Seed probe (`siteMoments mu` before iteration 1): `scf.kerkerG0 1.0` + Pulay gives seed mu ±4.1e-6 and iteration-1 m_site +0.076 (XC ρ 'cusp', the ρ̃ path); no kerkerG0 (Pulay on D), smeared or not, gives seed mu ±3.372 and iteration-1 m_site +2.48.  So under Kerker the run starts non-magnetic: imposed it stays near 0 ("0.00000 from the first iteration"), free it regrows from noise.  SUSPECT: the Kerker path's seed/history is built from the TOTAL fitted density, not spin-resolved (pin 5: spin-native).  NEXT: unit-gate the seed → ρ̃ handoff on a two-site spin pair (seed m in = m out under Kerker), then fix; the B5 `MagneticInsulator` recipe (K+P) depends on it.  Repro decks: lane G's notes `laneG-nio-kerker-spin/{nio_ker_nosmear.json, nio_smear_only.json}`, 1 iteration each, ~8 min at QCHEM_OPENMP_THREADS=0.  SMALLER, same report: on the untrimmed VA basis (λmin(S) 5.6e-8) the refused first iterate (+2515 Ha, raster pilot restarts on x=16.7) prints site moments of exactly 0.0000 in its summary; the restart is right, the zero line misleads (print "refused" instead of moments).

**The diagnosis: no erasure.  The `m_site` column meant two different densities.**
- A D-mixer's row carries the first-order energy E_T, whose breakdown is E[D_in]'s, and its site moments came with it: the MIXED
  D_in's.  A field mixer (Kerker, Pulay on ρ̃) has no E_T, so its row is E_KS[D_out] and its moments were D_out's.
- On the row's NiO deck both routes produce the SAME iteration-1 D_out: E_KS -96.99726, site moments 0.0761 (the result lines).
  D-Pulay's row read D_in (2.48), Kerker's read D_out (0.076).  The "seed mu" row is that same iteration-1 breakdown, root-anchored
  above the table (and on the refused pilot pass, the broken D_out: 4e-6 vs D_in 3.372).
- Controls (`~/Code/qchem6-runs/NiO/laneB-kerker-*.json`): without kerkerG0 the split vanishes; smearing changes nothing.
- Over 8 iterations (`laneB-k8-{kerker,dpulay}.json`) Kerker+Pulay regrows the moment (0.73, 0.77, 0.70, ... 0.58, E settling at
  -106.281) while D-Pulay oscillates (E_T ±0.4 Ha).  Kerker keeps the magnetization at least as well.
- The suspect (the Kerker history built from the TOTAL density) was wrong: the polarized mixer is per channel, its star-average uses
  the σ=None subgroup (fixed 2026-08-11), and the mixer's field carries D's moment.

**Fixed (bd4169fae).**  The row takes its moments from D_out on every driver (free: the residual just sampled D_out on the XC mesh).
Gate `GPW_Mn2Box.Γ_Becke_Shub_Pol_Smear_RowMomentsAreTheIterates` (Pulay on D and Kerker+Pulay): the last row's moments equal the final
E_KS[D_out] to 1e-10; it fails with the fix removed.  Iteration 1 of that gate now reads m_site 3.884579 on both mixers.

**The smaller item, fixed too.**  A refused first iterate (UnphysicalStop) printed its broken density's site moments (exactly 0.0000 on
NiO's untrimmed basis); the result line now says the iterate was refused and its moments are not measured.

**Remainder (a live row).**  The first diagonalization takes D0's 3.37 e to 0.076 e on every mixer and the moment regrows only to ~0.6:
"NiO AFM-II moment small on VALENCE_LOWQ_VA" in `doc/OpenWork.md` §3.

## ✅ `CheckPPProvenance` resolves a basis named WITHOUT `.bsd` differently from the reader: STALE, one resolution already (lane B, 2026-11-12)

Row verbatim:

| **`CheckPPProvenance` resolves a basis named WITHOUT `.bsd` differently from the reader** (lane B, 2026-10-31) | a SolidSetup UT naming `valence_lowq_sr2_naq9` (no extension) failed the provenance check while the basis itself loaded; with `.bsd` it passes | make the check resolve the name through the reader's own lookup (one resolution, not two) · `src/Calculation/Imp/SolidSetup.C` |

Verdict: not reproducible from the code, so no change was made.
- Both paths take the stated file through the same `BasisSet::Gaussian::BasisFile(name)`:
  - the check: `CheckPPProvenance(file, species)` → `DeclaredPPProvenance(BasisFile(file))`;
  - the build: `FactoryFromFile(file, …)` → `Gaussian94Reader(BasisFile(file))`.
- `GaussianBasisRecipe::Make` (`src/Calculation/Imp/SolidSetup.C`) hands the same `file` to the check, to `RequireBasisCovers`, and to the factory.
- The reader's constructor (a plain `ifstream`, no extension added) is unchanged since cfdd1e04d, the commit that wrote the row.
- So a recipe file named WITHOUT `.bsd` fails to OPEN on both paths. The check runs first, so it is the one that names the missing file.
- A deck never reaches this: a basis NAME goes to `basis.data`, which `BasisFileOfName` turns into `<stem>.bsd`, and a stated `basis.file` that is not shipped is opened and refused by the deck itself ("cannot be read").
- The 2026-10-31 observation was most likely the UT expecting the provenance mismatch and meeting the open failure instead. The basis never loaded without its extension.

### Kerker erasure: REOPENED and re-closed by converged runs (lane B, 2026-11-12)

The user, in the GUI: "Kerker G_0=1.0 causes the magnetic moment wither away to nothing".  That is a multi-iteration observation, so the
controller withdrew the "no erasure" verdict until it was measured to convergence.

The decks:
- The user's GUI deck as lane G regenerated it (`gui-user-run03{6,7}-kerker.json`): Γ only, the 4-atom NiO AFM-II cell, accuracy 1e-3,
  spherical VALENCE_LOWQ_VA trimmed at Ni s 0.06 and d 0.18, siteSpins + − 0 0, accelerator Null, Pulay depth 8 at relax 0.45.
- Each deck was run as `kerkerG0 1.0` + Pulay, and as the SAME deck without `kerkerG0` (Pulay on D), to convergence.  The resolved policy
  row reads `policy.mixRhoM=on*` on every run: ρ carries G0, m is LINEAR (G0 = 0), and there is ONE joint Pulay history.

| variant | mixer | iterations | Etot (Ha) | final site moment |
|---|---|---|---|---|
| Ni s+d trim, free | Kerker+Pulay | 18 | -106.2422879919 | 0.389 e |
| Ni s+d trim, free | Pulay on D | 22 | -106.2422879929 | 0.389 e |
| Ni s+d trim, imposed | Kerker+Pulay | 18 | -106.2422217516 | 0.389 e |
| Ni s+d trim, imposed | Pulay on D | 21 | -106.2422217516 | 0.389 e |
| Ni s trim only, free (= the user's run041) | Kerker+Pulay | 19 | -106.2820424128 | 0.256 e |
| Ni s trim only, free (= the user's run041) | Pulay on D | 29 | -106.2820424127 | 0.256 e |

What the table shows:
- Both mixers reach the same state to 1e-9 Ha on every variant.
- The Pulay-on-D trace decays as well: 0.78 → 0.39 over iterations 6-22.
- Kerker does not erase the moment.  This model's converged moment is small, and a run the user stopped mid-way shows that decay.

The open question (why ~0.3 e against LDA's ~1.2 μB: Γ-only k sampling first, then the basis) is the OpenWork §3 row "NiO AFM-II moment
small on VALENCE_LOWQ_VA, Γ-only".  Outputs: `~/Code/qchem6-runs/NiO/laneB-conv-*.out`.
## ✅ The restored stage's linear cap unified on the CEILING (lane A, 2026-11-13, 71d0f0f93)

The row (verbatim, from `doc/OpenWork.md`): | **NEAR-TERM: unify the restored stage's linear cap on the CEILING (MaxRelaxRo), measured** (M; lane A 2026-11-12, found building B5; controller ruling) | A restored Auto stage on a linear mixer caps only its START at 0.3 (`SolidCalculation::Converge`); the adaptive step can grow back to 1.0, against CLAUDE.md's "a linear fallback relaxes at 0.2-0.3, not 1.0!".  The ±α FD-LRT path already caps START and CEILING (its comment: capping only the start "let the adaptive step grow back to 1.0").  B5 keeps both as they are and prints which one applies | cap MaxRelaxRo too on the restored stage, inside the B5 recipe chooser; land as its own step WITH the panel, listing every moved restart anchor · `doc/SCFRobustnessPlan.md` §3 row 4 |

Fix: `CapRestoredStep` (`src/Calculation/SCFRecipe.C`) caps `MaxRelaxRo` beside `StartingRelaxRo` at `theRestoredLinearStep` (0.3) on a
restored Auto stage whose mixer resolves linear, the same as the ±α FD-LRT stages.  The golden table in `UTCalculation`
`SCFRecipe.AutoAndInsulatorAreTheOldPolicyInEveryCell` now holds the pre-B5 policy plus this one change.

Measured (sweep vs `lane-a-b5_*`): 13 restored stages in 11 tests now print `ceiling 0.3` -- `SolidState.ExactResume_{PlaneWave,
PlaneWave_PartialEigensolve, Pol_Complex, UnPol_Real}`, `SmearedExactResume_StartsAtTheSavedState`, `WarmStart_OtherGrid_StartsAtTheAnswer`,
`RealnessCrossesBothWays` (2), `ASizedStateResumesOnItsOwnDensityBall`, `FacadeMatrix Solid_SaveRestartRoundTrips`,
`GPW_MnBox.Γ_M6_Smear_eqFinite`, `GPW_Na.k222s_Imp_Smear_GlobalMu_Anchor` (2).  **None moved** (energy and iterations at 1e-10): the
adaptive step never grew past 0.3 in any of them, so the cap is a guard the suite does not yet exercise.  Not capped, by design: a
STATED accelerator keeps the caller's step (6 stated-Ladder stages at 0.3/1, 5 at 1/1), and the raster pilot's stated Ladder (10 stages)
-- both print as stated.  Sweep: short 1603/0, long 15/0, panel4t 25/0, RelChecked built.


## ✅ A spherical molecular PP run dies on its first H at radial meshes of 50 points or more: FIXED AT HEAD, CAUSE UNIDENTIFIED (lane B, 2026-11-12)

Row verbatim:

| **A spherical molecular PP run dies on its first H at radial meshes of 50 points or more; Cartesian on the same mesh is fine** (lane B, 2026-11-05, from the TeF₆ PP rung) | TeF₆, LDA, GTH-LDA Te q6 / F q7, DZVP-MOLOPT-SR-GTH.  `spherical` throws an uncaught `Invalid setup of symmetric matrix` at the first diagonalisation for (nR, Lebedev) = (50,17), (50,29), (80,29), (150,29), (200,35), while spherical (30,17), (30,29), (35,17), (40,17) run and Cartesian runs every rung through (300, GL 65).  gdb puts the throw in `make_hermitian` (`LASolverLapack.C:63`) under DIIS `UseFD`; `make_hermitian` symmetrises first, so the message means a NaN in H (inferred, the matrix was not dumped).  The default SAD seed fails the same way on this run, so the seed is not the cause.  A radial count threshold points at a mesh point very near a nucleus meeting a spherical evaluation, unmeasured.  NOT the PP terms: with them in closed form (lane S, 2026-11-05) no PP mesh exists and it still dies at (50,29) and (80,29) | dump H at (50,17) spherical, find the NaN's term and row, then the mesh point; the fix is a guard or a limit at that point.  Record: this row, run logs `~/Code/qchem6-runs/TeF6/TeF6_pp_n*.log` |

Verdict: closed behind a gate; the cause is not identified.  The controller ruled no bisect: it costs hours of build lock for a cure that
has no live instance.

**The reproduction at lane-b HEAD** (a1943d0b2 + main):
- The 2026-11-05 recipe, rebuilt through the facade: TeF6 octahedron (Te-F 1.82 Å), LDA, GTH-LDA Te q6 / F q7, spherical
  DZVP-MOLOPT-SR-GTH, core seed, DIIS, stated mesh.
- EVERY rung that crashed converges, each in 11 iterations:

| (nR, Lebedev) | Etot (Ha) |
|---|---|
| (50,17) | -153.4149661057 |
| (50,29) | -153.4146407623 |
| (80,29) | -153.4141074342 |
| (150,29) | -153.4140890895 |
| (200,35) | -153.4140873524 |

**Looking for the quantity that went NaN, on today's code (it finds none):**
- All 91 spherical orbital functions and 236 A1 Coulomb-fit functions are finite at every XC-mesh point, for nR 30, 40, 50, 80 and 150
  at Lebedev 17.
- They are also finite AT and NEAR each nucleus (r = 0, 1e-300, 1e-160, 1e-12, 1e-6 along x, z and the diagonal).
- The old NUMERICAL Coulomb-fit norm, Σ w f² on the run's mesh, which 6bd09fa3a replaced by the analytic one, is healthy at every nR:
  min 0.75 at nR 30, 0.98 at nR 50, 0.999 at nR 80 and above, never non-positive.

**Why the 2026-11-05 code cannot be examined:** its snapshot (`~/Code/qchem6-runs/snap/laneb-tef6b-20261105-102648`) holds only the
executables, and they link today's `.so` files.  The old trace put the throw in `make_hermitian` under DIIS `UseFD`, so the NaN may have
come from the DIIS extrapolation rather than from a Hamiltonian term.

**Candidate cures in the window, all UNPROVEN:**
- 6bd09fa3a: the Coulomb fit's norm went analytic; it was a quadrature on the run's mesh.
- bfb995513: the molecular DIIS prune became scale-free (svTol 5e-9 absolute → 0, svTolRel 1e-4), and an all-zero history is pruned.
- 5ad897099: a damped step under the Fock DIIS starts from the extrapolated input.
- e1d5f2327: one Gaussian `Angular` for every structure.

**The gate:** `M_DFT.TeF6_PP_Spherical_Converges_Long`, the crash recipe itself at (50,17), 61 s serial.
- It asserts convergence, a did-E-move anchor at 1e-5, and the (200,35) value within 2e-3 (the coarse mesh's own error is 0.9 mHa).
- The Te/F DZVP-MOLOPT-SR-GTH block is shipped as `BasisSetData/dzvp_molopt_sr_gth.bsd`, transcribed by `scripts/cp2k2bsd` from CP2K's
  BASIS_MOLOPT (`PP-PROVENANCE Te=6 F=7`).

## ✅ A pseudopotential run seeds from the VALENCE library for its q, on every structure (lane B, 2026-11-12)

Row verbatim:

| **A pseudopotential run seeds from the VALENCE library for its q, on every structure** (user ruling 2026-11-12, "Separate item later", deferred from lane B's structure-neutral seed) | The Auto seed rule is now one function for both setups (`qchem.SeedPolicy`), but its LIBRARY still splits by facade: a solid reads `atomic_valence_densities.json` at its PP's q (`SeedKey`), a PP molecule reads the ALL-ELECTRON `atomic_densities.json` (core charge included, constrained to the valence count by the fit) | the molecular seed takes a `SeedKey` from its `PseudopotentialSet` and reads the valence library under a PP (coverage from the same library); re-judge F2_PP, F2_PP_AuxiliaryFit*, the H2O+GTH and the other molecular PP tests (energies hold, iterations and first iterates move) · `src/ChargeDensity/Imp/Seed.C`, `src/Calculation/Imp/MoleculeSetup.C` |

**THE RULE, ONE FUNCTION**: `ChargeDensity::SeedLibrary(key, Z)` picks the library per element.
- A Z the key gives a pseudopotential q is the run's pseudo-atom, so it reads `atomic_valence_densities.json` at that q.
- An unkeyed Z (all-electron) reads `atomic_densities.json`.

**WHERE THE KEY COMES FROM**: `SeedKeyOf(pp, structure)`, moved from `SolidSetup.C` into `qchem.SeedPolicy` so both setups share it.
- `MoleculeSetup::seedKey` is set from the run's `PseudopotentialSet`.
- The Auto rule's coverage is the same `SeedLibraryCovers(key, Z)` on both setups.
- The key reaches the molecular `MakeSeedDensity` through the iterator's seed constructor, which now demands it.
- The atom facade passes a stated SAD seed its own GTH pseudo-atom's key.
- Both molecular arms read the run's library: SAD, and IonicSAD (whose site count is the pseudo-atom's under a PP).

**THE TELL**: Si has no all-electron LDA entry, so a Si PP molecule took the core guess with a WARN.  Its q4 valence entry exists, so it now
takes SAD.  Gate: `MoleculeSetup.APseudopotentialRunSeedsFromTheValenceLibraryAtItsQ`.

**RE-JUDGED** (short sweep 1608/1608 and long 16/16; anchordiff against lane-b-3e6bee220 at 1e-10).  EVERY converged energy holds to the
anchor's 1e-10; only iterations and first iterates moved, and only on molecular PP runs:

| test | iterations old → new | first iterate old → new |
|---|---|---|
| M_DFT.F2_PP | 9 → 8 | -42.035752 → -46.321818 (final -48.2019) |
| M_DFT.F2_PP_AuxiliaryFit | 9 → 8 | -42.032875 → -46.316996 |
| M_DFT.F2_PP_AuxiliaryFitProjected | 3 → 3 | -42.114339 → -46.468058 |
| CalculationFacade.APseudopotentialOnAGaussianBasisBuildsNoPPQuadrature (H2O + GTH, dzvp) | 9 → 7 | -13.576376 → -16.927727 (final -17.079) |
| CalculationFacade.PrepareFilesTheWholeSetupInItsCallersBuildRunBeforeAnySCF | 9,9 → 7,7 | the same H2O start |
| Facades/FacadeMatrix.Cell/Molecule_ConvergeFilesTheScfHeader | 9 → 7 | the same H2O start |
| Facades/FacadeMatrix.Cell/Molecule_SaveRestartRoundTrips | 9 → 7 | the same H2O start |
| HamiltonianForces.UnderAPseudopotentialEachTermsForceAtFixedDIsItsEnergysFiniteDifference | 9 → 7 | the same H2O start |
| HamiltonianForces.ASymmetryBlockedRunsForceIsTheUnblockedRunsForce | the PP pair 14,14 → 10,10 (the other 8 runs unchanged) | |
| GPW_O2Box.Γ_Imp_M3_eqFinite (its molecular O2 + GTH reference only) | 9 → 8 | -26.552308 → -29.820040 |
| MeshPilot.AnEnergyRunSettlesWhereItsAuditMeetsEps | 13 → 11 on the PP run | -42.035752 → -46.321818 |
| MeshPilot.AStatedMeshIsKeptAndAMissIsReported | 13 → 11 | the same F2 start |
| MeshPilot.AGeometryRunRaisesAMeshThatMissesEpsOnMatrixElements | 6 → 8 (WORSE: its pilot re-converge) | the same F2 start |
| OSi_PP_U.MultiSpeciesRouting | 15 → 16 (WORSE) | +0.784504 → -10.418336 |
| Si2_PP_U.LargeSeparation | the atom 11 → 11 | -3.720171 → -3.769047 |

On `Si2_PP_U.LargeSeparation`: the -46 mHa anchordiff move is its deliberately BOUNDED 2-iteration dimer iterate (`BoundedSCF`; its comment
warns anchordiff may flag it).  The dimer now starts from SAD instead of the core guess, and its Enn routing claim holds.

Summed over the movers' converged runs: 170 → 146 iterations (11 tests better, 2 worse, 2 unchanged).

## ✅ The default SAD seed stops at Ne: the all-electron library holds every element NIST tabulates (lane B, 2026-11-13)

**The row (verbatim, 2026-11-05):** "The default SAD seed stops at Ne (user 2026-11-06: want SAD data for the whole periodic table, and ions
too): an all-electron DFT molecule with any atom past Z = 10 cannot start on defaults.  `Data/atomic_densities.json` holds LDA densities for
Z = 1-10 only, and `MoleculeSetup::Resolve` picks SAD for every DFT model.  What a user sees (TeF₆, LDA, DZVP): ... `scfrun` dies 1.4 s in on
an uncaught `AtomicDensity: no entry for Z=52` ..."  The crash itself was gone since 3afed2228 (the Auto rule's coverage falls back to the
core guess with a WARN); what remained was the DATA.

**THE CHOICE: a wider table, judged on NIST**, not an atom run at the run's own basis (a table is free at run time, and the NIST tables the
repo already vendors -- `src/Common/Data/nistLDA.json` / `nistLSD.json`, `doc/GSData/NIST-dftdata-tar.gz` -- are an independent oracle for
every neutral Z 1-92).  `scripts/gen-ae-seeds` runs the atom facade (`scfrun --model LDA`, the spherical radial solver) per element:
- **configuration** = NIST's (`dftdata/configurations`); it is the periodic table's Saito configuration for every Z 1-92 (checked, 0
  differ), which is what `Atom_EC` occupies.  The generator reads each run's occupation table back and requires it to equal NIST's;
- **spin**: an open shell runs POLARIZED (the Hund LSD atom; `scfrun --pol P` now reaches the LDA path) and its entry carries the
  up-majority pair `rho_up`/`rho_dn` + `moment` that the IonicSAD seed reads, as the valence library's open shells do; a closed shell runs
  unpolarized (LSD = LDA there);
- **energy** vs NIST LSD (polarized) / LDA (closed) to 1e-5 relative, and CONVERGED.  Two routes per element, Slater High and Gaussian
  High; the passing run nearest NIST is written.  Cu fails on Slater (unconverged, +1.9 Ha) and passes on Gaussian;
- the entry is written by `scfrun --out` itself (it round-trips the existing entries byte for byte), stamped with `config`, `basis`,
  `oracle`, `deltaE`, `Etot`, `converged`.

**THE ANOMALOUS GROUND STATES** (NIST's configuration departs from the Madelung filling; the generator flags them by computing aufbau, not
from a list): Cr, Cu, Nb, Mo, Ru, Rh, Pd, Ag, La, Ce, Gd, Pt, Au, Ac, Th, Pa, U.  Every one ran in NIST's configuration.

**GATES**: `AtomicDensity.EveryElementThroughUraniumHasANeutralAllElectronSeed`, `...EveryAllElectronEntryHoldsItsChargeAndItsSpinPairItsHundMoment`
(charge = Nelec to 1e-3; ρ↑+ρ↓ = ρ; moment = the stated configuration's Hund 2S to 1e-2), `...EveryStampedAllElectronEntryIsNISTsAtomToTenPpm`
(re-reads NIST's tables, independent of the generator); `MoleculeSetup.AnAllElectronMoleculePastNeonSeedsFromSAD` (coverage through U,
Te on dzvp resolves SAD); `M_DFT.H2S_AllElectron_SADSeed_eqCoreGuess` (2.4 s: SAD 7 iterations, core guess 10, the same E -397.9588529013)
and `M_DFT.TeF6_AllElectron_SADSeed_eqCoreGuess_Long` (143 s, 3.3 GB: first SCF SAD 10 iterations, core guess 27, both -7194.6828193234
before the mesh pilot, the same -7194.6827796679 after its re-converge).

**SIZE**: `atomic_densities.json` 95 KB → 2.15 MB (92 entries: 82 new, 68 of them with a spin pair; 400-point log grid, the existing format).

**LEFT AS THEY WERE**: the Z 1-10 entries (unstamped, no spin pairs) -- regenerating them would move every all-electron molecular SAD anchor
for no seed gain today (the molecular SAD reads ρ only).  Remainders, each an OpenWork §3 row: ion entries (an all-electron cation is solved in
its isoelectronic neutral's configuration, so they need a stated configuration first); the valence library's 15 elements; the atom facade's
±2.5 mHa vs NIST past Z ≈ 50.

**RE-JUDGED**: short 1630/1630, anchordiff against main-febe0b1a at 1e-10: **0 of 1625 moved** -- no existing test runs an all-electron DFT
molecule past Ne on the Auto seed (hence the two new SCF gates).

**REFRESHED 2026-11-14 (lane B), after the atom fix landed (main 9a8d5992: the XC mesh and a radial-Poisson Hartree sized from ε).** The old table below the fix carried both ε-blind approximations: 18 entries sat BELOW NIST (Te-Ba, Ho-Os, Po, Th-U; Ho −2.5 mHa, U −2.4), variationally impossible.  Re-run (`scripts/gen-ae-seeds`, Z 11-92; its parser now reads the LAST occupation table, 0fa02ab2e, since the atom pilot re-converges once when it raises a grid): **82/82 written, none below NIST**, worst U +1.81 mHa (basis incompleteness).  16 elements now take Slater, was Gaussian (Cu Gd Tb Dy W Hg Tl Pb At Rn Fr Ra Ac Th Pa U): Slater is the nearer route once its Coulomb fit no longer pulls it down; Cu now converges on Slater (+0.06 mHa, was +2.9 on Gaussian).  Densities move ≤ 2e-6 relative where the route is unchanged, up to 2% where it switches (Cu).  The same library came out byte for byte on main 1179902b3 (after lane H's S4).  Z 1-10 still as they were.  The table is the refreshed run; the 2026-11-13 table it replaces is in git (5b976e74a).

| Z | el | configuration (NIST = run) | spin | basis | E (Ha) | ΔE vs NIST | moment | iters | note |
|---|---|---|---|---|---|---|---|---|---|
| 11 | Na | [Ne] 3s^1 | P | Slater | -161.447615 | +9.70e-06 | 1.0004 | 18 |  |
| 12 | Mg | [Ne] 3s^2 | U | Slater | -199.139391 | +1.47e-05 |  | 18 |  |
| 13 | Al | [Ne] 3s^2 3p^1 | P | Slater | -241.321148 | +7.70e-06 | 1.0004 | 10 |  |
| 14 | Si | [Ne] 3s^2 3p^2 | P | Slater | -288.222929 | +1.60e-05 | 2.0007 | 10 |  |
| 15 | P | [Ne] 3s^2 3p^3 | P | Slater | -340.005773 | +2.13e-05 | 3.0011 | 10 |  |
| 16 | S | [Ne] 3s^2 3p^4 | P | Slater | -396.743924 | +2.35e-05 | 2.0007 | 8 |  |
| 17 | Cl | [Ne] 3s^2 3p^5 | P | Slater | -458.671450 | +1.32e-05 | 1.0004 | 8 |  |
| 18 | Ar | [Ne] 3s^2 3p^6 | U | Slater | -525.946180 | +1.47e-05 |  | 9 |  |
| 19 | K | [Ar] 4s^1 | P | Slater | -598.206013 | +1.93e-05 | 1.0003 | 2 |  |
| 20 | Ca | [Ar] 4s^2 | U | Slater | -675.742257 | +2.65e-05 |  | 2 |  |
| 21 | Sc | [Ar] 3d^1 4s^2 | P | Slater | -758.685224 | +2.44e-05 | 1.0004 | 9 |  |
| 22 | Ti | [Ar] 3d^2 4s^2 | P | Slater | -847.303429 | +3.35e-05 | 2.0007 | 2 |  |
| 23 | V | [Ar] 3d^3 4s^2 | P | Slater | -941.742169 | +3.47e-05 | 3.0011 | 9 |  |
| 24 | Cr | [Ar] 3d^5 4s^1 | P | Slater | -1042.218321 | +2.70e-05 | 6.0021 | 2 | ANOMALOUS (aufbau: 1s^2 2s^2 2p^6 3s^2 3p^6 3d^4 4s^2) |
| 25 | Mn | [Ar] 3d^5 4s^2 | P | Slater | -1148.644075 | +1.80e-05 | 5.0018 | 2 |  |
| 26 | Fe | [Ar] 3d^6 4s^2 | P | Slater | -1261.223263 | +2.80e-05 | 4.0014 | 3 |  |
| 27 | Co | [Ar] 3d^7 4s^2 | P | Slater | -1380.167258 | +4.10e-05 | 3.0011 | 2 |  |
| 28 | Ni | [Ar] 3d^8 4s^2 | P | Slater | -1505.615061 | +4.50e-05 | 2.0007 | 14 |  |
| 29 | Cu | [Ar] 3d^10 4s^1 | P | Slater | -1637.793295 | +6.30e-05 | 1.0004 | 2 | ANOMALOUS (aufbau: 1s^2 2s^2 2p^6 3s^2 3p^6 3d^9 4s^2) |
| 30 | Zn | [Ar] 3d^10 4s^2 | U | Slater | -1776.573780 | +7.00e-05 |  | 3 |  |
| 31 | Ga | [Ar] 3d^10 4s^2 4p^1 | P | Slater | -1921.851851 | +7.30e-05 | 1.0004 | 2 |  |
| 32 | Ge | [Ar] 3d^10 4s^2 4p^2 | P | Slater | -2073.829785 | +7.50e-05 | 2.0007 | 2 |  |
| 33 | As | [Ar] 3d^10 4s^2 4p^3 | P | Slater | -2232.587115 | +3.90e-05 | 3.0011 | 2 |  |
| 34 | Se | [Ar] 3d^10 4s^2 4p^4 | P | Slater | -2398.134893 | +3.70e-05 | 2.0007 | 20 |  |
| 35 | Br | [Ar] 3d^10 4s^2 4p^5 | P | Slater | -2570.626599 | +5.20e-05 | 1.0004 | 2 |  |
| 36 | Kr | [Ar] 3d^10 4s^2 4p^6 | U | Slater | -2750.147882 | +5.80e-05 |  | 2 |  |
| 37 | Rb | [Kr] 5s^1 | P | Slater | -2936.342096 | +6.40e-05 | 1.0003 | 18 |  |
| 38 | Sr | [Kr] 5s^2 | U | Slater | -3129.453084 | +7.70e-05 |  | 2 |  |
| 39 | Y | [Kr] 4d^1 5s^2 | P | Slater | -3329.525046 | +9.60e-05 | 1.0004 | 2 |  |
| 40 | Zr | [Kr] 4d^2 5s^2 | P | Slater | -3536.757108 | +1.19e-04 | 2.0007 | 11 |  |
| 41 | Nb | [Kr] 4d^4 5s^1 | P | Slater | -3751.295472 | +1.46e-04 | 5.0018 | 2 | ANOMALOUS (aufbau: 1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4s^2 4p^6 4d^3 5s^2) |
| 42 | Mo | [Kr] 4d^5 5s^1 | P | Slater | -3973.162510 | +8.50e-05 | 6.0021 | 2 | ANOMALOUS (aufbau: 1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4s^2 4p^6 4d^4 5s^2) |
| 43 | Tc | [Kr] 4d^5 5s^2 | P | Slater | -4202.325518 | +9.30e-05 | 5.0018 | 2 |  |
| 44 | Ru | [Kr] 4d^7 5s^1 | P | Slater | -4439.044501 | +1.06e-04 | 4.0014 | 3 | ANOMALOUS (aufbau: 1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4s^2 4p^6 4d^6 5s^2) |
| 45 | Rh | [Kr] 4d^8 5s^1 | P | Slater | -4683.334808 | +1.17e-04 | 3.0011 | 2 | ANOMALOUS (aufbau: 1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4s^2 4p^6 4d^7 5s^2) |
| 46 | Pd | [Kr] 4d^10 | U | Slater | -4935.368275 | +1.31e-04 |  | 2 | ANOMALOUS (aufbau: 1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4s^2 4p^6 4d^8 5s^2) |
| 47 | Ag | [Kr] 4d^10 5s^1 | P | Slater | -5195.037213 | +1.38e-04 | 1.0004 | 2 | ANOMALOUS (aufbau: 1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4s^2 4p^6 4d^9 5s^2) |
| 48 | Cd | [Kr] 4d^10 5s^2 | U | Slater | -5462.390829 | +1.53e-04 |  | 2 |  |
| 49 | In | [Kr] 4d^10 5s^2 5p^1 | P | Slater | -5737.313632 | +1.77e-04 | 1.0004 | 2 |  |
| 50 | Sn | [Kr] 4d^10 5s^2 5p^2 | P | Slater | -6019.972137 | +2.08e-04 | 2.0007 | 2 |  |
| 51 | Sb | [Kr] 4d^10 5s^2 5p^3 | P | Slater | -6310.419077 | +2.49e-04 | 3.0011 | 2 |  |
| 52 | Te | [Kr] 4d^10 5s^2 5p^4 | P | Slater | -6608.650256 | +2.20e-04 | 2.0007 | 2 |  |
| 53 | I | [Kr] 4d^10 5s^2 5p^5 | P | Slater | -6914.777626 | +2.31e-04 | 1.0004 | 2 |  |
| 54 | Xe | [Kr] 4d^10 5s^2 5p^6 | U | Slater | -7228.855868 | +2.39e-04 |  | 2 |  |
| 55 | Cs | [Xe] 6s^1 | P | Slater | -7550.561628 | +2.38e-04 | 1.0003 | 2 |  |
| 56 | Ba | [Xe] 6s^2 | U | Slater | -7880.111334 | +2.44e-04 |  | 2 |  |
| 57 | La | [Xe] 5d^1 6s^2 | P | Slater | -8217.579034 | +2.64e-04 | 1.0004 | 2 | ANOMALOUS (aufbau: 1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4s^2 4p^6 4d^10 4f^1 5s^2 5p^6 6s^2) |
| 58 | Ce | [Xe] 4f^1 5d^1 6s^2 | P | Slater | -8563.372701 | +2.94e-04 | 2.0007 | 2 | ANOMALOUS (aufbau: 1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4s^2 4p^6 4d^10 4f^2 5s^2 5p^6 6s^2) |
| 59 | Pr | [Xe] 4f^3 6s^2 | P | Slater | -8917.715435 | +3.42e-04 | 3.0011 | 2 |  |
| 60 | Nd | [Xe] 4f^4 6s^2 | P | Slater | -9280.405272 | +3.98e-04 | 4.0014 | 2 |  |
| 61 | Pm | [Xe] 4f^5 6s^2 | P | Slater | -9651.635860 | +4.59e-04 | 5.0018 | 2 |  |
| 62 | Sm | [Xe] 4f^6 6s^2 | P | Slater | -10031.483270 | +4.26e-04 | 6.0021 | 2 |  |
| 63 | Eu | [Xe] 4f^7 6s^2 | P | Slater | -10420.022660 | +4.86e-04 | 7.0025 | 2 |  |
| 64 | Gd | [Xe] 4f^7 5d^1 6s^2 | P | Slater | -10817.015060 | +5.28e-04 | 8.0028 | 2 | ANOMALOUS (aufbau: 1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4s^2 4p^6 4d^10 4f^8 5s^2 5p^6 6s^2) |
| 65 | Tb | [Xe] 4f^9 6s^2 | P | Slater | -11223.107450 | +5.88e-04 | 5.0018 | 2 |  |
| 66 | Dy | [Xe] 4f^10 6s^2 | P | Slater | -11637.977150 | +6.31e-04 | 4.0014 | 2 |  |
| 67 | Ho | [Xe] 4f^11 6s^2 | P | Slater | -12061.831650 | +6.68e-04 | 3.0011 | 2 |  |
| 68 | Er | [Xe] 4f^12 6s^2 | P | Slater | -12494.745450 | +7.02e-04 | 2.0007 | 2 |  |
| 69 | Tm | [Xe] 4f^13 6s^2 | P | Slater | -12936.792810 | +7.39e-04 | 1.0004 | 2 |  |
| 70 | Yb | [Xe] 4f^14 6s^2 | U | Slater | -13388.047830 | +7.64e-04 |  | 2 |  |
| 71 | Lu | [Xe] 4f^14 5d^1 6s^2 | P | Slater | -13848.233990 | +7.77e-04 | 1.0004 | 2 |  |
| 72 | Hf | [Xe] 4f^14 5d^2 6s^2 | P | Slater | -14317.511400 | +8.12e-04 | 2.0007 | 2 |  |
| 73 | Ta | [Xe] 4f^14 5d^3 6s^2 | P | Slater | -14795.926290 | +8.43e-04 | 3.0011 | 2 |  |
| 74 | W | [Xe] 4f^14 5d^4 6s^2 | P | Slater | -15283.526090 | +7.84e-04 | 4.0014 | 2 |  |
| 75 | Re | [Xe] 4f^14 5d^5 6s^2 | P | Slater | -15780.359300 | +8.35e-04 | 5.0018 | 2 |  |
| 76 | Os | [Xe] 4f^14 5d^6 6s^2 | P | Slater | -16286.374610 | +8.82e-04 | 4.0014 | 2 |  |
| 77 | Ir | [Xe] 4f^14 5d^7 6s^2 | P | Slater | -16801.721940 | +9.21e-04 | 3.0011 | 2 |  |
| 78 | Pt | [Xe] 4f^14 5d^9 6s^1 | P | Slater | -17326.589130 | +9.80e-04 | 2.0007 | 2 | ANOMALOUS (aufbau: 1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4s^2 4p^6 4d^10 4f^14 5s^2 5p^6 5d^8 6s^2) |
| 79 | Au | [Xe] 4f^14 5d^10 6s^1 | P | Slater | -17860.795540 | +1.03e-03 | 1.0004 | 2 | ANOMALOUS (aufbau: 1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4s^2 4p^6 4d^10 4f^14 5s^2 5p^6 5d^9 6s^2) |
| 80 | Hg | [Xe] 4f^14 5d^10 6s^2 | U | Slater | -18404.273140 | +1.08e-03 |  | 3 |  |
| 81 | Tl | [Xe] 4f^14 5d^10 6s^2 6p^1 | P | Slater | -18956.960970 | +1.13e-03 | 1.0004 | 2 |  |
| 82 | Pb | [Xe] 4f^14 5d^10 6s^2 6p^2 | P | Slater | -19519.009600 | +1.17e-03 | 2.0007 | 2 |  |
| 83 | Bi | [Xe] 4f^14 5d^10 6s^2 6p^3 | P | Slater | -20090.452700 | +1.24e-03 | 3.0011 | 2 |  |
| 84 | Po | [Xe] 4f^14 5d^10 6s^2 6p^4 | P | Slater | -20671.272540 | +1.31e-03 | 2.0007 | 2 |  |
| 85 | At | [Xe] 4f^14 5d^10 6s^2 6p^5 | P | Slater | -21261.558100 | +1.41e-03 | 1.0004 | 2 |  |
| 86 | Rn | [Xe] 4f^14 5d^10 6s^2 6p^6 | U | Slater | -21861.345370 | +1.50e-03 |  | 2 |  |
| 87 | Fr | [Rn] 7s^1 | P | Slater | -22470.322080 | +1.44e-03 | 1.0003 | 2 |  |
| 88 | Ra | [Rn] 7s^2 | U | Slater | -23088.686550 | +1.53e-03 |  | 2 |  |
| 89 | Ac | [Rn] 6d^1 7s^2 | P | Slater | -23716.499050 | +1.61e-03 | 1.0004 | 2 | ANOMALOUS (aufbau: 1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4s^2 4p^6 4d^10 4f^14 5s^2 5p^6 5d^10 5f^1 6s^2 6p^6 7s^2) |
| 90 | Th | [Rn] 6d^2 7s^2 | P | Slater | -24353.845680 | +1.68e-03 | 2.0007 | 2 | ANOMALOUS (aufbau: 1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4s^2 4p^6 4d^10 4f^14 5s^2 5p^6 5d^10 5f^2 6s^2 6p^6 7s^2) |
| 91 | Pa | [Rn] 5f^2 6d^1 7s^2 | P | Slater | -25001.318490 | +1.75e-03 | 3.0011 | 2 | ANOMALOUS (aufbau: 1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4s^2 4p^6 4d^10 4f^14 5s^2 5p^6 5d^10 5f^3 6s^2 6p^6 7s^2) |
| 92 | U | [Rn] 5f^3 6d^1 7s^2 | P | Slater | -25658.472710 | +1.81e-03 | 4.0014 | 2 | ANOMALOUS (aufbau: 1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4s^2 4p^6 4d^10 4f^14 5s^2 5p^6 5d^10 5f^4 6s^2 6p^6 7s^2) |
**IONS (row 188, lane B 2026-11-15): the library holds the first cations and the oxide decks' higher cations beside each neutral; NO anions.**
The atom takes a STATED configuration (`AtomCalcOptions::configuration`, `scfrun --config`, landed 01d978eb): before it an all-electron ion ran in its
isoelectronic neutral's configuration (Fe⁺ as Mn's 3d⁵4s², 148 mHa off NIST's 3d⁶4s¹).  `scripts/gen-ae-seeds --cations | --ions` runs each ion in its
stated configuration and judges it as the neutrals are (configuration = stated, |ΔE| ≤ 1e-5 relative of the oracle, converged) plus one new judge:
**the ion is BOUND** (its highest occupied eigenvalue < 0).  An entry sits under (Z, Nelec = Z − q) and carries `q = Z` (the all-electron neutral's
electron count), so the reader's "neutral is Nelec == q" rule never mistakes an ion for a second neutral; `scfrun --out` replaces only the same
(Z, functional, Nelec, q).
- **First cations, Z 2-92 (91), judged on NIST's LDA/LSD cation tables** (`dftdata/{LDA,LSD}/cations`, extracted to `src/Common/Data/nist{LDA,LSD}cations.json`
  so the unit gate judges them independently): all 91 written, all on Slater High, ΔE from −0.3 μHa (Li⁺; Be⁺ −0.07 μHa: NIST's 1e-6 rounding) to
  +1.84 mHa (U⁺).  Cu⁺ 3d¹⁰ limit-cycles on the DIIS start ([F,D] stuck at 18) and converges on the DIIS→GDM Ladder (+0.06 mHa); the generator retries
  there and says so.
- **The oxide decks' higher cations (11), judged on a SECOND CODE, PySCF** (controller ruling 2026-11-15: NIST does not tabulate them).  All written,
  0.33-0.66 mHa BELOW PySCF (Sr²⁺ 3.75 mHa, on Gaussian): the unc-ano-rcc basis gap, the same 0.6 mHa PySCF sits above NIST on Fe and Fe⁺.
- **THE PySCF RECIPE** (`scripts/pyscf_ion_oracle.py`, venv `~/Code/pyscf-env`): UKS, `xc = 'lda,vwn'` (Slater + VWN5, NIST's LDA), basis
  `unc-ano-rcc` (uncontracted ANO-RCC), `grids.level = 7`, `conv_tol = 1e-10`, `max_cycle = 300`; `spin = 2S` with Hund high spin per open
  subshell; the occupations are SET per (l, spin) block by overriding `get_occ`: each MO is assigned the l of its largest Mulliken weight, each
  l block is filled from its lowest MO up with the configuration's per-spin count, and an open shell is spread EVENLY over its 2l+1 orbitals
  (the spherical ensemble, the radial atom's state).  Validated on NIST: Fe [Ar] 3d⁶4s² −1261.222703 (+0.59 mHa) and Fe⁺ [Ar] 3d⁶4s¹ −1260.927122
  (+0.62 mHa).  Any ion: `~/Code/pyscf-env/bin/python scripts/pyscf_ion_oracle.py Fe 2 "[Ar] 3d^6"`.
- **NO ANIONS: a free LDA anion is UNBOUND.**  Every anion IonicSAD forms has a POSITIVE highest occupied level: F⁻ 2p +0.041/+0.043 Ha
  (Slater/Gaussian), Cl⁻ 3p +0.0035, O²⁻ 2p +0.056/+0.162, S²⁻ 3p +0.057/+0.158 (LDA's self-interaction).  The density is then whatever the basis's
  most diffuse functions confine: O²⁻ lands 135/57 mHa below PySCF, and F⁻ / Cl⁻ agreed with PySCF to 0.5 mHa only because both bases confine alike.
  So the bound judge refuses all four, and IonicSAD keeps the scaled neutral for an anion.  In a crystal the Madelung field binds them: a
  Watson-sphere anion is an open row.
- **THE LIBRARY**: 92 → 194 entries (`atomic_densities.json` 2.15 → 4.7 MB); every neutral entry byte-identical.
- **MOVERS** (lane-b, short + long + panel4t, against the same code without the library): **0 moved** -- short 0 of 1681 (lane-b-e89f3e1e),
  long 0 of 19, panel4t 0 of 27 against main-a7da749a.  In the panel run `GPW_TiO2.k222_Pol_Smear_Kerker_Pulay_Converges_Panel_Long`
  was REFUSED ON RESOURCES at its pilot audit (row "A panel case's resource check reads a SHARED scope"; it refused again ALONE under
  memsafe -H 6G, 2.38 GB headroom), and ALONE under -H 8G it passes with energy and iterations identical to the baseline (it is a
  pseudopotential run: it never reads this library).  No gate reads an all-electron ION entry in an SCF: the molecular IonicSAD gate is water (O²⁻ has no entry, H⁺
  no electrons), and every IonicSAD solid is a pseudopotential run (the valence library).  The library's own gates are the unit tests:
  `AtomicDensity.EveryAllElectronEntryHoldsItsChargeAndItsSpinPairItsHundMoment` (charge, Hund moment, the reader's spin pair),
  `...EveryStampedAllElectronEntryIsItsOraclesAtomToTenPpm` (NIST neutral / NIST cation / the stamped PySCF value; no anion),
  `...AnAllElectronIonSitsBesideItsNeutral` (the reader's keying).

First cations (`gen-ae-seeds --cations`):

| Z | el | q | configuration (stated = run) | spin | basis | E (Ha) | oracle | ΔE vs oracle | moment | iters | note |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 2 | He | +1 | 1s^1 | P | Slater | -1.941703 | NIST LSD cation | +1.99e-07 | 1.0004 | 6 |  |
| 3 | Li | +1 | 1s^2 | U | Slater | -7.142818 | NIST LDA cation | -3.14e-07 |  | 5 |  |
| 4 | Be | +1 | [He] 2s^1 | P | Slater | -14.115512 | NIST LSD cation | -7.00e-08 | 1.0004 | 6 |  |
| 5 | B | +1 | [He] 2s^2 | U | Slater | -24.038274 | NIST LDA cation | +8.30e-07 |  | 7 |  |
| 6 | C | +1 | [He] 2s^2 2p^1 | P | Slater | -37.037408 | NIST LSD cation | +4.78e-06 | 1.0004 | 7 |  |
| 7 | N | +1 | [He] 2s^2 2p^2 | P | Slater | -53.585396 | NIST LSD cation | +1.06e-05 | 2.0007 | 7 |  |
| 8 | O | +1 | [He] 2s^2 2p^3 | P | Slater | -74.016710 | NIST LSD cation | +1.15e-05 | 3.0011 | 7 |  |
| 9 | F | +1 | [He] 2s^2 2p^4 | P | Slater | -98.450422 | NIST LSD cation | +5.34e-06 | 2.0007 | 7 |  |
| 10 | Ne | +1 | [He] 2s^2 2p^5 | P | Slater | -127.418105 | NIST LSD cation | +8.50e-06 | 1.0004 | 8 |  |
| 11 | Na | +1 | [He] 2s^2 2p^6 | U | Slater | -161.250330 | NIST LDA cation | +1.03e-05 |  | 24 |  |
| 12 | Mg | +1 | [Ne] 3s^1 | P | Slater | -198.855655 | NIST LSD cation | +1.38e-05 | 1.0004 | 8 |  |
| 13 | Al | +1 | [Ne] 3s^2 | U | Slater | -241.100587 | NIST LDA cation | +7.50e-06 |  | 8 |  |
| 14 | Si | +1 | [Ne] 3s^2 3p^1 | P | Slater | -287.918758 | NIST LSD cation | +1.52e-05 | 1.0004 | 7 |  |
| 15 | P | +1 | [Ne] 3s^2 3p^2 | P | Slater | -339.618431 | NIST LSD cation | +2.02e-05 | 2.0007 | 7 |  |
| 16 | S | +1 | [Ne] 3s^2 3p^3 | P | Slater | -396.356516 | NIST LSD cation | +2.36e-05 | 3.0011 | 8 |  |
| 17 | Cl | +1 | [Ne] 3s^2 3p^4 | P | Slater | -458.184547 | NIST LSD cation | +1.51e-05 | 2.0007 | 8 |  |
| 18 | Ar | +1 | [Ne] 3s^2 3p^5 | P | Slater | -525.360423 | NIST LSD cation | +1.63e-05 | 1.0004 | 8 |  |
| 19 | K | +1 | [Ne] 3s^2 3p^6 | U | Slater | -598.039485 | NIST LDA cation | +2.05e-05 |  | 2 |  |
| 20 | Ca | +1 | [Ar] 4s^1 | P | Slater | -675.514007 | NIST LSD cation | +2.85e-05 | 1.0004 | 2 |  |
| 21 | Sc | +1 | [Ar] 3d^1 4s^1 | P | Slater | -758.442618 | NIST LSD cation | +2.40e-05 | 2.0007 | 8 |  |
| 22 | Ti | +1 | [Ar] 3d^2 4s^1 | P | Slater | -847.050677 | NIST LSD cation | +3.48e-05 | 3.0011 | 2 |  |
| 23 | V | +1 | [Ar] 3d^4 | P | Slater | -941.523798 | NIST LSD cation | +3.99e-05 | 4.0014 | 9 |  |
| 24 | Cr | +1 | [Ar] 3d^5 | P | Slater | -1041.944098 | NIST LSD cation | +2.80e-05 | 5.0018 | 2 |  |
| 25 | Mn | +1 | [Ar] 3d^5 4s^1 | P | Slater | -1148.368906 | NIST LSD cation | +1.80e-05 | 6.0021 | 2 |  |
| 26 | Fe | +1 | [Ar] 3d^6 4s^1 | P | Slater | -1260.927718 | NIST LSD cation | +2.80e-05 | 5.0018 | 2 |  |
| 27 | Co | +1 | [Ar] 3d^8 | P | Slater | -1379.896404 | NIST LSD cation | +4.00e-05 | 2.0007 | 2 |  |
| 28 | Ni | +1 | [Ar] 3d^9 | P | Slater | -1505.369995 | NIST LSD cation | +4.50e-05 | 1.0004 | 12 |  |
| 29 | Cu | +1 | [Ar] 3d^10 | U | Slater | -1637.485077 | NIST LDA cation | +6.30e-05 |  | 3 | Slater: DIIS did not converge, the Ladder did |
| 30 | Zn | +1 | [Ar] 3d^10 4s^1 | P | Slater | -1776.217819 | NIST LSD cation | +7.10e-05 | 1.0004 | 2 |  |
| 31 | Ga | +1 | [Ar] 3d^10 4s^2 | U | Slater | -1921.629066 | NIST LDA cation | +7.40e-05 |  | 2 |  |
| 32 | Ge | +1 | [Ar] 3d^10 4s^2 4p^1 | P | Slater | -2073.533262 | NIST LSD cation | +7.50e-05 | 1.0004 | 2 |  |
| 33 | As | +1 | [Ar] 3d^10 4s^2 4p^2 | P | Slater | -2232.220293 | NIST LSD cation | +3.90e-05 | 2.0007 | 2 |  |
| 34 | Se | +1 | [Ar] 3d^10 4s^2 4p^3 | P | Slater | -2397.770090 | NIST LSD cation | +3.70e-05 | 3.0011 | 16 |  |
| 35 | Br | +1 | [Ar] 3d^10 4s^2 4p^4 | P | Slater | -2570.180684 | NIST LSD cation | +5.30e-05 | 2.0007 | 2 |  |
| 36 | Kr | +1 | [Ar] 3d^10 4s^2 4p^5 | P | Slater | -2749.623468 | NIST LSD cation | +6.00e-05 | 1.0004 | 2 |  |
| 37 | Rb | +1 | [Ar] 3d^10 4s^2 4p^6 | U | Slater | -2936.182978 | NIST LDA cation | +6.70e-05 |  | 39 |  |
| 38 | Sr | +1 | [Kr] 5s^1 | P | Slater | -3129.240716 | NIST LSD cation | +8.50e-05 | 1.0003 | 2 |  |
| 39 | Y | +1 | [Kr] 5s^2 | U | Slater | -3329.271439 | NIST LDA cation | +9.40e-05 |  | 2 |  |
| 40 | Zr | +1 | [Kr] 4d^2 5s^1 | P | Slater | -3536.517026 | NIST LSD cation | +1.20e-04 | 3.0011 | 9 |  |
| 41 | Nb | +1 | [Kr] 4d^4 | P | Slater | -3751.036790 | NIST LSD cation | +1.48e-04 | 4.0014 | 2 |  |
| 42 | Mo | +1 | [Kr] 4d^5 | P | Slater | -3972.894175 | NIST LSD cation | +8.70e-05 | 5.0018 | 2 |  |
| 43 | Tc | +1 | [Kr] 4d^5 5s^1 | P | Slater | -4202.066767 | NIST LSD cation | +9.60e-05 | 6.0021 | 2 |  |
| 44 | Ru | +1 | [Kr] 4d^7 | P | Slater | -4438.767265 | NIST LSD cation | +1.10e-04 | 3.0011 | 2 |  |
| 45 | Rh | +1 | [Kr] 4d^8 | P | Slater | -4683.055566 | NIST LSD cation | +1.22e-04 | 2.0007 | 2 |  |
| 46 | Pd | +1 | [Kr] 4d^9 | P | Slater | -4935.023703 | NIST LSD cation | +1.32e-04 | 1.0004 | 2 |  |
| 47 | Ag | +1 | [Kr] 4d^10 | U | Slater | -5194.755582 | NIST LDA cation | +1.43e-04 |  | 2 |  |
| 48 | Cd | +1 | [Kr] 4d^10 5s^1 | P | Slater | -5462.065428 | NIST LSD cation | +1.54e-04 | 1.0004 | 2 |  |
| 49 | In | +1 | [Kr] 4d^10 5s^2 | U | Slater | -5737.101285 | NIST LDA cation | +1.76e-04 |  | 2 |  |
| 50 | Sn | +1 | [Kr] 4d^10 5s^2 5p^1 | P | Slater | -6019.696891 | NIST LSD cation | +2.07e-04 | 1.0004 | 2 |  |
| 51 | Sb | +1 | [Kr] 4d^10 5s^2 5p^2 | P | Slater | -6310.085019 | NIST LSD cation | +2.50e-04 | 2.0007 | 2 |  |
| 52 | Te | +1 | [Kr] 4d^10 5s^2 5p^3 | P | Slater | -6608.317049 | NIST LSD cation | +2.23e-04 | 3.0011 | 2 |  |
| 53 | I | +1 | [Kr] 4d^10 5s^2 5p^4 | P | Slater | -6914.378661 | NIST LSD cation | +2.32e-04 | 2.0007 | 2 |  |
| 54 | Xe | +1 | [Kr] 4d^10 5s^2 5p^5 | P | Slater | -7228.393937 | NIST LSD cation | +2.36e-04 | 1.0004 | 2 |  |
| 55 | Cs | +1 | [Kr] 4d^10 5s^2 5p^6 | U | Slater | -7550.416501 | NIST LDA cation | +2.36e-04 |  | 2 |  |
| 56 | Ba | +1 | [Xe] 6s^1 | P | Slater | -7879.920269 | NIST LSD cation | +2.53e-04 | 1.0003 | 2 |  |
| 57 | La | +1 | [Xe] 5d^2 | P | Slater | -8217.403693 | NIST LSD cation | +2.51e-04 | 2.0007 | 2 |  |
| 58 | Ce | +1 | [Xe] 4f^1 5d^2 | P | Slater | -8563.194515 | NIST LSD cation | +2.83e-04 | 3.0011 | 2 |  |
| 59 | Pr | +1 | [Xe] 4f^3 6s^1 | P | Slater | -8917.518468 | NIST LSD cation | +3.51e-04 | 4.0014 | 2 |  |
| 60 | Nd | +1 | [Xe] 4f^4 6s^1 | P | Slater | -9280.206782 | NIST LSD cation | +4.07e-04 | 5.0018 | 2 |  |
| 61 | Pm | +1 | [Xe] 4f^5 6s^1 | P | Slater | -9651.435909 | NIST LSD cation | +4.67e-04 | 6.0021 | 2 |  |
| 62 | Sm | +1 | [Xe] 4f^6 6s^1 | P | Slater | -10031.281900 | NIST LSD cation | +4.35e-04 | 7.0025 | 2 |  |
| 63 | Eu | +1 | [Xe] 4f^7 6s^1 | P | Slater | -10419.819910 | NIST LSD cation | +4.89e-04 | 8.0028 | 2 |  |
| 64 | Gd | +1 | [Xe] 4f^7 5d^1 6s^1 | P | Slater | -10816.800390 | NIST LSD cation | +5.33e-04 | 9.0032 | 2 |  |
| 65 | Tb | +1 | [Xe] 4f^9 6s^1 | P | Slater | -11222.898660 | NIST LSD cation | +5.89e-04 | 6.0021 | 2 |  |
| 66 | Dy | +1 | [Xe] 4f^10 6s^1 | P | Slater | -11637.765740 | NIST LSD cation | +6.39e-04 | 5.0018 | 2 |  |
| 67 | Ho | +1 | [Xe] 4f^11 6s^1 | P | Slater | -12061.617790 | NIST LSD cation | +6.72e-04 | 4.0014 | 2 |  |
| 68 | Er | +1 | [Xe] 4f^12 6s^1 | P | Slater | -12494.529250 | NIST LSD cation | +7.10e-04 | 3.0011 | 2 |  |
| 69 | Tm | +1 | [Xe] 4f^13 6s^1 | P | Slater | -12936.574370 | NIST LSD cation | +7.42e-04 | 2.0007 | 2 |  |
| 70 | Yb | +1 | [Xe] 4f^14 6s^1 | P | Slater | -13387.827220 | NIST LSD cation | +7.62e-04 | 1.0003 | 2 |  |
| 71 | Lu | +1 | [Xe] 4f^14 6s^2 | U | Slater | -13847.986560 | NIST LDA cation | +7.84e-04 |  | 3 |  |
| 72 | Hf | +1 | [Xe] 4f^14 5d^1 6s^2 | P | Slater | -14317.205550 | NIST LSD cation | +8.06e-04 | 1.0004 | 2 |  |
| 73 | Ta | +1 | [Xe] 4f^14 5d^3 6s^1 | P | Slater | -14795.675430 | NIST LSD cation | +8.43e-04 | 4.0014 | 2 |  |
| 74 | W | +1 | [Xe] 4f^14 5d^4 6s^1 | P | Slater | -15283.270170 | NIST LSD cation | +7.89e-04 | 5.0018 | 2 |  |
| 75 | Re | +1 | [Xe] 4f^14 5d^5 6s^1 | P | Slater | -15780.099280 | NIST LSD cation | +8.34e-04 | 6.0021 | 2 |  |
| 76 | Os | +1 | [Xe] 4f^14 5d^6 6s^1 | P | Slater | -16286.096800 | NIST LSD cation | +8.80e-04 | 5.0018 | 2 |  |
| 77 | Ir | +1 | [Xe] 4f^14 5d^7 6s^1 | P | Slater | -16801.429660 | NIST LSD cation | +9.24e-04 | 4.0014 | 2 |  |
| 78 | Pt | +1 | [Xe] 4f^14 5d^9 | P | Slater | -17326.304190 | NIST LSD cation | +9.88e-04 | 1.0004 | 2 |  |
| 79 | Au | +1 | [Xe] 4f^14 5d^10 | U | Slater | -17860.510400 | NIST LDA cation | +1.04e-03 |  | 3 |  |
| 80 | Hg | +1 | [Xe] 4f^14 5d^10 6s^1 | P | Slater | -18403.948850 | NIST LSD cation | +1.09e-03 | 1.0004 | 2 |  |
| 81 | Tl | +1 | [Xe] 4f^14 5d^10 6s^2 | U | Slater | -18956.752450 | NIST LDA cation | +1.13e-03 |  | 3 |  |
| 82 | Pb | +1 | [Xe] 4f^14 5d^10 6s^2 6p^1 | P | Slater | -19518.742810 | NIST LSD cation | +1.19e-03 | 1.0004 | 2 |  |
| 83 | Bi | +1 | [Xe] 4f^14 5d^10 6s^2 6p^2 | P | Slater | -20090.132150 | NIST LSD cation | +1.24e-03 | 2.0007 | 2 |  |
| 84 | Po | +1 | [Xe] 4f^14 5d^10 6s^2 6p^3 | P | Slater | -20670.953000 | NIST LSD cation | +1.32e-03 | 3.0011 | 2 |  |
| 85 | At | +1 | [Xe] 4f^14 5d^10 6s^2 6p^4 | P | Slater | -21261.179560 | NIST LSD cation | +1.41e-03 | 2.0007 | 2 |  |
| 86 | Rn | +1 | [Xe] 4f^14 5d^10 6s^2 6p^5 | P | Slater | -21860.910860 | NIST LSD cation | +1.51e-03 | 1.0004 | 2 |  |
| 87 | Fr | +1 | [Xe] 4f^14 5d^10 6s^2 6p^6 | U | Slater | -22470.182300 | NIST LDA cation | +1.43e-03 |  | 2 |  |
| 88 | Ra | +1 | [Rn] 7s^1 | P | Slater | -23088.504240 | NIST LSD cation | +1.53e-03 | 1.0003 | 2 |  |
| 89 | Ac | +1 | [Rn] 7s^2 | U | Slater | -23716.242730 | NIST LDA cation | +1.65e-03 |  | 2 |  |
| 90 | Th | +1 | [Rn] 6d^2 7s^1 | P | Slater | -24353.643140 | NIST LSD cation | +1.68e-03 | 3.0010 | 2 |  |
| 91 | Pa | +1 | [Rn] 5f^2 7s^2 | P | Slater | -25001.047370 | NIST LSD cation | +1.79e-03 | 2.0007 | 2 |  |
| 92 | U | +1 | [Rn] 5f^3 7s^2 | P | Slater | -25658.196870 | NIST LSD cation | +1.84e-03 | 3.0011 | 2 |  |

Higher cations and anions (`gen-ae-seeds --ions`):

| Z | el | q | configuration (stated = run) | spin | basis | E (Ha) | oracle | ΔE vs oracle | moment | iters | note |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 25 | Mn | +2 | [Ar] 3d^5 | P | Slater | -1147.768994 | PySCF unc-ano-rcc | -4.69e-04 | 5.0018 | 2 |  |
| 25 | Mn | +3 | [Ar] 3d^4 | P | Slater | -1146.499480 | PySCF unc-ano-rcc | -4.58e-04 | 4.0014 | 2 |  |
| 25 | Mn | +4 | [Ar] 3d^3 | P | Slater | -1144.557183 | PySCF unc-ano-rcc | -4.79e-04 | 3.0011 | 2 |  |
| 26 | Fe | +2 | [Ar] 3d^6 | P | Slater | -1260.307826 | PySCF unc-ano-rcc | -5.27e-04 | 4.0014 | 2 |  |
| 26 | Fe | +3 | [Ar] 3d^5 | P | Slater | -1259.137290 | PySCF unc-ano-rcc | -5.13e-04 | 5.0018 | 2 |  |
| 27 | Co | +2 | [Ar] 3d^7 | P | Slater | -1379.216439 | PySCF unc-ano-rcc | -5.87e-04 | 3.0011 | 2 |  |
| 28 | Ni | +2 | [Ar] 3d^8 | P | Slater | -1504.631978 | PySCF unc-ano-rcc | -6.64e-04 | 2.0007 | 9 |  |
| 22 | Ti | +4 | [Ar] | U | Slater | -843.886014 | PySCF unc-ano-rcc | -3.33e-04 |  | 2 |  |
| 23 | V | +3 | [Ar] 3d^2 | P | Slater | -939.819644 | PySCF unc-ano-rcc | -3.39e-04 | 2.0007 | 8 |  |
| 23 | V | +4 | [Ar] 3d^1 | P | Slater | -938.088753 | PySCF unc-ano-rcc | -3.71e-04 | 1.0004 | 8 |  |
| 38 | Sr | +2 | [Kr] | U | Gaussian | -3128.827056 | PySCF unc-ano-rcc | -3.75e-03 |  | 2 |  |
| 9 | F | -1 | [Ne] | U | -- | -- | PySCF unc-ano-rcc | -- | -- | -- | **NOT WRITTEN**: Slater unbound (highest occupied ε +0.0409 Ha); Gaussian unbound (highest occupied ε +0.0434 Ha)  |
| 8 | O | -2 | [Ne] | U | -- | -- | PySCF unc-ano-rcc | -- | -- | -- | **NOT WRITTEN**: Slater ΔE -1.35e-01, unbound (highest occupied ε +0.0555 Ha); Gaussian ΔE -5.71e-02, unbound (highest occupied ε +0.1616 Ha)  |
| 17 | Cl | -1 | [Ar] | U | -- | -- | PySCF unc-ano-rcc | -- | -- | -- | **NOT WRITTEN**: Slater unbound (highest occupied ε +0.0035 Ha); Gaussian unbound (highest occupied ε +0.0035 Ha)  |
| 16 | S | -2 | [Ar] | U | -- | -- | PySCF unc-ano-rcc | -- | -- | -- | **NOT WRITTEN**: Slater ΔE -7.89e-02, unbound (highest occupied ε +0.0570 Ha); Gaussian ΔE -2.02e-02, unbound (highest occupied ε +0.1584 Ha)  |

**THE VALENCE (PSEUDOPOTENTIAL) SEED LIBRARY (row 189, lane B 2026-11-15): every GTH LDA (element, q) the pseudo-atom solves, judged on CP2K's ATOM code.**
`scripts/gen-valence-seeds` runs the pseudo-atom of the atom facade (`scfrun --model PP --valence q`, Gaussian High pool, LDA = Dirac + VWN5) for each
(element, q) of `gth_potentials.json`, in the configuration `PseudoAtom_EC` derives, polarized (Hund) when a subshell is open, and writes the entry
(stamped q = Zion, `config`, `oracle`, `deltaE`, `Etot`, `converged`) only when it passes: converged with the stated electron count, BOUND
(highest occupied ε < 0), the Hund moment, the sampled charge within 1e-3 relative, and **|E − E_CP2K| ≤ 3 mHa** against CP2K ATOM at the same
GTH-PADE-q, configuration and multiplicity, LDA_X + LDA_C_VWN.  The 27 hand-made valgen entries are KEPT byte-identical (their keys are skipped).
- **CP2K ATOM's DEFAULTS ARE NO ORACLE.**  Its 400-point radial grid sits 1.1 mHa high on Ti q12 (−57.941650 → −57.942743 at GRID_POINTS 3000) and
  its default geometric basis 0.18 mHa high on Zn q12 (60 GTOs per l, factor 1.6 from 0.01: −60.412021 → −60.412201); at the stated settings the two
  codes agree to ~0.1 mHa (up to 0.5 mHa, ours below, on the q ≥ 29 actinides, where CP2K's basis is still converging).  An ATOM run that stops at
  MAX_ITER still prints an energy (Zn q12 read 12.7 Ha off at the default 200 iterations): the generator refuses it.  A configuration with more than
  one open subshell takes `(HS)`, not a number (atom_utils.F asserts it: Cr 3d⁵4s¹).  Our pool lies ~1.1 mHa ABOVE CP2K on Cs q1 / q9 (a diffuse-6s
  basis gap), the only case past 0.5 mHa.
- **TWO DEFECTS IN THE PSEUDO-ATOM'S CONFIGURATION, FIXED.**  (1) `Atom_EC::Shells` (lane B's step-1 helper, 01d978eb) assumed the core Z − q is a
  Madelung prefix, so every pseudo-atom over [Ar]3d¹⁰ / [Kr]4d¹⁰ / [Xe]4f¹⁴ THREW before its SCF: Kr/Xe/Rn q8, Rb q9, Sr q10, Cs q9, Ba q10, the 4d
  semicore q's, every lanthanide and actinide (61 of 161).  The core per l is now the neutral all-electron atom's electrons of that l minus the
  pseudo-atom's neutral valence of that l.  (2) **RULE B (controller ruling 2026-11-15)**: a q SMALLER than the periodic table's valence folds the
  valence's closed f¹⁴, then d¹⁰, subshells into the core while the count exceeds q (I q7 → 5s²5p⁵, W q6 → 5d⁴6s², Au q1 → 6s¹, Hf q12 folds 4f¹⁴ and
  keeps the 5s5p semicore); before it 38 q's were refused ("keeps FEWER electrons"), among them every smallest-q p-block element (Ga–Br, In–I, Tl–At),
  Cu/Ag/Au q1, Zn/Cd/Hg q2 and the 5d metals.  Rule A (the GTH entry's own `n_elec`) was REJECTED: n_elec is the FITTING configuration, not the
  ground state (Tc q7 4d⁶5s¹, Gd q18 4f⁸, Lr 6p¹); the generator notes each such entry.  Rule B changes nothing that ran before (the 44 working
  neutrals are its unchanged branch).  Gates: `StatedConfiguration.APseudoAtomNamesItsShellsOverTheCoreItsPseudopotentialReplaces`,
  `...ASmallQPseudopotentialFoldsTheClosedSubshellsItReplacesIntoItsCore`, and `A_PP.AHeavyCorePseudoAtomIsItsCP2KAtom` (Kr q8, Gd q18, I q7 RUN
  through the facade against CP2K ATOM; no gate ran such an atom before).
- **WRITTEN: 127 neutrals + 3 ions** (Mn³⁺ q7 and Fe⁴⁺ q8, the formal-charge targets of LiMn₂O₄ and FeS₂; I⁻ q7 is BOUND, −1.5 μHa from CP2K, CsI's
  anion).  27 → 157 entries, 0.38 → 3.6 MB.  NOT WRITTEN: S²⁻ q6 (unbound, +0.158 Ha: the scaled neutral stays); 10 open-4f/5f atoms whose SCF does
  not converge in 300 iterations (Tb q19, Dy q20, Er q22, Tm q23, Am q35, Cf q20/q38, Es q21, Fm q40, Md q41); Np/Cm/Bk (6), whose physical shells the
  generator cannot name for CP2K above Z 92 (no NIST configuration; the Madelung filling has no 6d¹).  The nine hand-made open-shell neutrals without
  a spin pair (H, C, N, F, Si, S, Ti, V, Fe q8) are kept as they are: regenerating them is its own mover table (OpenWork row 189).
- **MOVERS (sweep of 2026-11-15 on a0d87be3 + this work):** short 1 of 1693, long 0 of 19, panel 0 of 27 against `main-e57f9392_panel4t`
  (against the older `main-3e3c372c` MnO₂ Kerker_Pulay sits +1.9 μHa, which `main-e57f9392` already holds without this library).  The one short
  mover was a PREMISE, not a number: `SolidSetup.TheAutoSeedIs…` and `GPW_Al.Γ_Imp_UncoveredSpeciesSeedsFromTheCoreGuess` named Al as the species
  the library lacks, and the Auto rule now finds Al q3 and takes IonicSAD (same state, −1.9212136041, 13 iterations either way).  The unit case
  now states the uncovered species through `ResolveSeed`'s own coverage function; the integration case became
  `GPW_Al.Γ_Imp_EverySeedReachesTheSameAufbauState` (Uniform, stated core guess, Auto = IonicSAD; the core guess takes 11).  No gate runs
  LiMn₂O₄ or FeS₂ (campaign decks only), and `PW_CsI.Γ_Anchor` is a plane-wave run that did not move.

Landed as 8af34f41 (main bbb675988, 2026-11-16), the user approving the mover table (`side-session-notes/…/lane-b-valence-library-movers.md`); READY sweep on 8af34f412 against main-da87d5ce: short 1704/0, long 19/0, panel4t 27/0, 0 moved in all three.  Remainders (a)-(c) stay an OpenWork row ("The valence seed library's remainders").

The row as it stood, verbatim:
| **The valence (pseudopotential) seed library covers every GTH (element, q) the pseudo-atom solves: the remainders** (lane B 2026-11-13; library generated 2026-11-15) | **DONE on lane-b (2026-11-15), awaiting the user's OK on the mover table:** `scripts/gen-valence-seeds` wrote 127 neutrals + Mn³⁺ q7, Fe⁴⁺ q8, I⁻ q7 (27 → 157 entries), each judged on CP2K ATOM at the same GTH, configuration and multiplicity (~0.1 mHa; ≤ 3 mHa gate); with it two pseudo-atom configuration defects are fixed (`Atom_EC::Shells` threw on every non-Madelung core; rule B folds closed f¹⁴/d¹⁰ into a small-q core).  LEFT: (a) the nine hand-made open-shell neutrals have NO spin pair (H, C, N, F, Si, S, Ti, V, Fe q8): a polarized run seeds them moment-free; (b) 10 open-4f/5f atoms do not converge in 300 iterations (Tb, Dy, Er, Tm, Am q35, Cf, Es q21, Fm q40, Md q41) and Np/Cm/Bk have no configuration the generator can name for CP2K (Z > 92); (c) ions beyond the shipped structures' formal charges | (a) regenerate them polarized with `gen-valence-seeds` (drop their keys first) and take its own mover table; (b) the open-f atom on the Ladder/GDM or smeared, the Z > 92 shells from the periodic table's configuration; (c) only when a deck asks · `Records/OpenWork_History5.md`, "THE VALENCE (PSEUDOPOTENTIAL) SEED LIBRARY" |

Neutrals (`gen-valence-seeds`; configurations in physical shells over the core the PP replaces):

| el | Z | q | Nelec | configuration [core] | spin | E (Ha) | E CP2K ATOM | ΔE | moment | iters | note |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Ac | 89 | 11 | 11 | 6s^2 6p^6 6d^1 7s^2 [[Xe] 4f14 5d10] | P | -29.545461 | -29.545626 | +1.65e-04 | 1.0004 | 2 |  |
| Ac | 89 | 29 | 29 | 5s^2 5p^6 5d^10 6s^2 6p^6 6d^1 7s^2 [[Kr] 4d10 4f14] | P | -374.897917 | -374.897940 | +2.33e-05 | 1.0004 | 7 |  |
| Ag | 47 | 1 | 1 | 5s^1 [[Kr] 4d10] | P | -0.292236 | -0.292240 | +3.93e-06 | 1.0004 | 6 |  |
| Ag | 47 | 11 | 11 | 4d^10 5s^1 [[Kr]] | P | -36.863659 | -36.863653 | -6.08e-06 | 1.0004 | 12 |  |
| Ag | 47 | 19 | 19 | 4s^2 4p^6 4d^10 5s^1 [[Ar] 3d10] | P | -145.286366 | -145.286309 | -5.66e-05 | 1.0004 | 2 |  |
| Al | 13 | 3 | 3 | 3s^2 3p^1 [[Ne]] | P | -1.949984 | -1.949985 | +1.58e-06 | 1.0004 | 7 |  |
| Am | 95 | 17 | 17 | 5f^7 6s^2 6p^6 7s^2 [[Xe] 4f14 5d10] | P | -82.667412 | -82.667533 | +1.21e-04 | 7.0025 | 2 |  |
| Am | 95 | 35 | 35 | 5s^2 5p^6 5d^10 5f^7 6s^2 6p^6 7s^2 [[Kr] 4d10 4f14] | P | -594.710465 | -- | -- | -- | 300 | **NOT WRITTEN**: unconverged |
| Ar | 18 | 8 | 8 | 3s^2 3p^6 [[Ne]] | U | -21.060030 | -21.060021 | -9.31e-06 |  | 8 |  |
| As | 33 | 5 | 5 | 4s^2 4p^3 [[Ar] 3d10] | P | -6.239870 | -6.239863 | -6.50e-06 | 3.0011 | 7 |  |
| At | 85 | 7 | 7 | 6s^2 6p^5 [[Xe] 4f14 5d10] | P | -11.161903 | -11.161899 | -3.73e-06 | 1.0004 | 6 |  |
| Au | 79 | 1 | 1 | 6s^1 [[Xe] 4f14 5d10] | P | -0.354046 | -0.354047 | +9.43e-07 | 1.0004 | 6 |  |
| Au | 79 | 11 | 11 | 5d^10 6s^1 [[Xe] 4f14] | P | -33.155828 | -33.155816 | -1.20e-05 | 1.0004 | 2 |  |
| Au | 79 | 19 | 19 | 5s^2 5p^6 5d^10 6s^1 [[Kr] 4d10 4f14] | P | -136.444884 | -136.444832 | -5.24e-05 | 1.0004 | 2 |  |
| B | 5 | 3 | 3 | 2s^2 2p^1 [[He]] | P | -2.587046 | -2.587045 | -7.26e-07 | 1.0004 | 7 |  |
| Ba | 56 | 2 | 2 | 6s^2 [[Xe]] | U | -0.558484 | -0.559026 | +5.42e-04 |  | 5 |  |
| Ba | 56 | 10 | 10 | 5s^2 5p^6 6s^2 [[Kr] 4d10] | U | -25.511602 | -25.512116 | +5.15e-04 |  | 2 |  |
| Be | 4 | 2 | 2 | 2s^2 [[He]] | U | -0.991242 | -0.991245 | +3.17e-06 |  | 7 |  |
| Be | 4 | 4 | 4 | 1s^2 2s^2 [none] | U | -14.362445 | -14.362450 | +4.43e-06 |  | 7 |  |
| Bi | 83 | 5 | 5 | 6s^2 6p^3 [[Xe] 4f14 5d10] | P | -5.502055 | -5.502055 | +2.79e-07 | 3.0011 | 7 |  |
| Bk | 97 | 19 | 19 | 1s^2 2s^2 2p^6 3d^1 4f^8 (node labels) | P | -109.413976 | -- | -- | -- | 6 | **NOT WRITTEN**: no CP2K configuration: the core of d (29 e) is not whole shells |
| Bk | 97 | 37 | 37 | 1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4d^1 4f^8 (node labels) | P | -684.124056 | -- | -- | -- | 7 | **NOT WRITTEN**: no CP2K configuration: the core of d (19 e) is not whole shells |
| Br | 35 | 7 | 7 | 4s^2 4p^5 [[Ar] 3d10] | P | -13.409252 | -13.409246 | -6.33e-06 | 1.0004 | 6 |  |
| Ca | 20 | 2 | 2 | 4s^2 [[Ar]] | U | -0.659072 | -0.659213 | +1.41e-04 |  | 6 |  |
| Ca | 20 | 10 | 10 | 3s^2 3p^6 4s^2 [[Ne]] | U | -36.656651 | -36.656783 | +1.33e-04 |  | 7 |  |
| Cd | 48 | 2 | 2 | 5s^2 [[Kr] 4d10] | U | -0.963900 | -0.963904 | +3.83e-06 |  | 6 |  |
| Cd | 48 | 12 | 12 | 4d^10 5s^2 [[Kr]] | U | -46.014870 | -46.014846 | -2.39e-05 |  | 11 |  |
| Ce | 58 | 12 | 12 | 4f^1 5s^2 5p^6 5d^1 6s^2 [[Kr] 4d10] | P | -38.531215 | -38.531416 | +2.01e-04 | 2.0007 | 2 |  |
| Cf | 98 | 20 | 20 | 5f^10 6s^2 6p^6 7s^2 [[Xe] 4f14 5d10] | P | -122.397411 | -- | -- | -- | 300 | **NOT WRITTEN**: unconverged |
| Cf | 98 | 38 | 38 | 5s^2 5p^6 5d^10 5f^10 6s^2 6p^6 7s^2 [[Kr] 4d10 4f14] | P | -645.191815 | -- | -- | -- | 300 | **NOT WRITTEN**: unconverged |
| Cl | 17 | 7 | 7 | 3s^2 3p^5 [[Ne]] | P | -14.911006 | -14.910999 | -7.03e-06 | 1.0004 | 8 |  |
| Cm | 96 | 18 | 18 | 1s^2 2s^2 2p^6 3d^1 4f^7 (node labels) | P | -95.414676 | -- | -- | -- | 2 | **NOT WRITTEN**: no CP2K configuration: the core of d (29 e) is not whole shells |
| Cm | 96 | 36 | 36 | 1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4d^1 4f^7 (node labels) | P | -638.915135 | -- | -- | -- | 7 | **NOT WRITTEN**: no CP2K configuration: the core of d (19 e) is not whole shells |
| Co | 27 | 9 | 9 | 3d^7 4s^2 [[Ar]] | P | -28.018271 | -28.018264 | -6.95e-06 | 3.0011 | 2 |  |
| Co | 27 | 17 | 17 | 3s^2 3p^6 3d^7 4s^2 [[Ne]] | P | -145.164207 | -145.164147 | -5.97e-05 | 3.0011 | 2 |  |
| Cr | 24 | 6 | 6 | 3d^5 4s^1 [[Ar]] | P | -9.869410 | -9.869420 | +1.03e-05 | 6.0021 | 2 |  |
| Cr | 24 | 14 | 14 | 3s^2 3p^6 3d^5 4s^1 [[Ne]] | P | -86.633817 | -86.633794 | -2.30e-05 | 6.0021 | 2 |  |
| Cs | 55 | 1 | 1 | 6s^1 [[Xe]] | P | -0.143719 | -0.144786 | +1.07e-03 | 1.0004 | 6 | our Gaussian pool lies 1.07 mHa above CP2K: a diffuse-tail basis gap |
| Cs | 55 | 9 | 9 | 5s^2 5p^6 6s^1 [[Kr] 4d10] | P | -20.202497 | -20.203614 | +1.12e-03 | 1.0004 | 2 | our Gaussian pool lies 1.12 mHa above CP2K: a diffuse-tail basis gap |
| Cu | 29 | 1 | 1 | 4s^1 [[Ar] 3d10] | P | -0.306865 | -0.306868 | +2.67e-06 | 1.0004 | 5 |  |
| Cu | 29 | 11 | 11 | 3d^10 4s^1 [[Ar]] | P | -47.934187 | -47.934183 | -4.79e-06 | 1.0004 | 23 |  |
| Cu | 29 | 19 | 19 | 3s^2 3p^6 3d^10 4s^1 [[Ne]] | P | -195.749741 | -195.749647 | -9.42e-05 | 1.0004 | 3 | DIIS did not converge, the Ladder did |
| Dy | 66 | 20 | 20 | 4f^10 5s^2 5p^6 6s^2 [[Kr] 4d10] | P | -142.205934 | -- | -- | -- | 300 | **NOT WRITTEN**: unconverged |
| Er | 68 | 22 | 22 | 4f^12 5s^2 5p^6 6s^2 [[Kr] 4d10] | P | -175.323312 | -- | -- | -- | 300 | **NOT WRITTEN**: unconverged |
| Es | 99 | 21 | 21 | 5f^11 6s^2 6p^6 7s^2 [[Xe] 4f14 5d10] | P | -140.651466 | -- | -- | -- | 300 | **NOT WRITTEN**: unconverged |
| Es | 99 | 39 | 39 | 5s^2 5p^6 5d^10 5f^11 6s^2 6p^6 7s^2 [[Kr] 4d10 4f14] | P | -782.565553 | -782.565291 | -2.62e-04 | 3.0011 | 30 |  |
| Eu | 63 | 17 | 17 | 4f^7 5s^2 5p^6 6s^2 [[Kr] 4d10] | P | -93.084745 | -93.084940 | +1.95e-04 | 7.0025 | 2 |  |
| Fe | 26 | 16 | 16 | 3s^2 3p^6 3d^6 4s^2 [[Ne]] | P | -123.318967 | -123.318922 | -4.49e-05 | 4.0014 | 2 |  |
| Fm | 100 | 22 | 22 | 5f^12 6s^2 6p^6 7s^2 [[Xe] 4f14 5d10] | P | -160.017061 | -160.017067 | +5.44e-06 | 2.0007 | 2 |  |
| Fm | 100 | 40 | 40 | 5s^2 5p^6 5d^10 5f^12 6s^2 6p^6 7s^2 [[Kr] 4d10 4f14] | P | -833.883535 | -- | -- | -- | 300 | **NOT WRITTEN**: unconverged |
| Ga | 31 | 3 | 3 | 4s^2 4p^1 [[Ar] 3d10] | P | -2.128716 | -2.128716 | +7.26e-08 | 1.0004 | 6 |  |
| Ga | 31 | 13 | 13 | 3d^10 4s^2 4p^1 [[Ar]] | P | -74.417044 | -74.417010 | -3.36e-05 | 1.0004 | 2 |  |
| Gd | 64 | 18 | 18 | 4f^7 5s^2 5p^6 5d^1 6s^2 [[Kr] 4d10] | P | -108.028837 | -108.028903 | +6.53e-05 | 8.0028 | 2 | the GTH entry was fitted in another configuration (n_elec [4, 6, 0, 8]); this is the periodic table ground state |
| Ge | 32 | 4 | 4 | 4s^2 4p^2 [[Ar] 3d10] | P | -3.829029 | -3.829031 | +1.54e-06 | 2.0007 | 7 |  |
| He | 2 | 2 | 2 | 1s^2 [none] | U | -2.832762 | -2.832761 | -8.57e-07 |  | 7 |  |
| Hf | 72 | 12 | 12 | 5s^2 5p^6 5d^2 6s^2 [[Kr] 4d10 4f14] | P | -49.874822 | -49.874827 | +5.24e-06 | 2.0007 | 2 |  |
| Hg | 80 | 2 | 2 | 6s^2 [[Xe] 4f14 5d10] | U | -1.086292 | -1.086292 | +4.85e-07 |  | 6 |  |
| Hg | 80 | 12 | 12 | 5d^10 6s^2 [[Xe] 4f14] | U | -41.147274 | -41.147259 | -1.52e-05 |  | 10 |  |
| Ho | 67 | 21 | 21 | 4f^11 5s^2 5p^6 6s^2 [[Kr] 4d10] | P | -162.036003 | -162.036049 | +4.59e-05 | 3.0011 | 29 |  |
| I | 53 | 7 | 7 | 5s^2 5p^5 [[Kr] 4d10] | P | -11.479595 | -11.479589 | -5.91e-06 | 1.0004 | 6 |  |
| In | 49 | 3 | 3 | 5s^2 5p^1 [[Kr] 4d10] | P | -1.942861 | -1.942862 | +5.29e-07 | 1.0004 | 5 |  |
| In | 49 | 13 | 13 | 4d^10 5s^2 5p^1 [[Kr]] | P | -56.272041 | -56.272021 | -1.94e-05 | 1.0004 | 2 |  |
| Ir | 77 | 9 | 9 | 5d^7 6s^2 [[Xe] 4f14] | P | -20.031114 | -20.031105 | -9.43e-06 | 3.0011 | 8 |  |
| Ir | 77 | 17 | 17 | 5s^2 5p^6 5d^7 6s^2 [[Kr] 4d10 4f14] | P | -105.921902 | -105.921868 | -3.40e-05 | 3.0011 | 2 |  |
| K | 19 | 1 | 1 | 4s^1 [[Ar]] | P | -0.161314 | -0.161820 | +5.06e-04 | 1.0004 | 6 |  |
| K | 19 | 9 | 9 | 3s^2 3p^6 4s^1 [[Ne]] | P | -28.214797 | -28.215317 | +5.20e-04 | 1.0004 | 2 |  |
| Kr | 36 | 8 | 8 | 4s^2 4p^6 [[Ar] 3d10] | U | -18.436587 | -18.436585 | -1.65e-06 |  | 7 |  |
| La | 57 | 11 | 11 | 5s^2 5p^6 5d^1 6s^2 [[Kr] 4d10] | P | -31.558141 | -31.558367 | +2.27e-04 | 1.0004 | 2 |  |
| Lr | 103 | 25 | 25 | 5f^14 6s^2 6p^6 6d^1 7s^2 [[Xe] 4f14 5d10] | P | -224.051229 | -224.051143 | -8.57e-05 | 1.0004 | 7 | the GTH entry was fitted in another configuration (n_elec [4, 7, 0, 14]); this is the periodic table ground state |
| Lr | 103 | 43 | 43 | 5s^2 5p^6 5d^10 5f^14 6s^2 6p^6 6d^1 7s^2 [[Kr] 4d10 4f14] | P | -1021.870000 | -1021.869493 | -5.07e-04 | 1.0004 | 7 | the GTH entry was fitted in another configuration (n_elec [6, 13, 10, 14]); this is the periodic table ground state |
| Lu | 71 | 25 | 25 | 4f^14 5s^2 5p^6 5d^1 6s^2 [[Kr] 4d10] | P | -262.361718 | -262.361622 | -9.55e-05 | 1.0004 | 7 |  |
| Md | 101 | 23 | 23 | 5f^13 6s^2 6p^6 7s^2 [[Xe] 4f14 5d10] | P | -179.977427 | -179.977414 | -1.30e-05 | 1.0004 | 2 |  |
| Md | 101 | 41 | 41 | 5s^2 5p^6 5d^10 5f^13 6s^2 6p^6 7s^2 [[Kr] 4d10 4f14] | P | -783.106668 | -- | -- | -- | 300 | **NOT WRITTEN**: unconverged |
| Mg | 12 | 2 | 2 | 3s^2 [[Ne]] | U | -0.833007 | -0.833025 | +1.80e-05 |  | 7 |  |
| Mg | 12 | 10 | 10 | 2s^2 2p^6 3s^2 [[He]] | U | -63.099176 | -63.099170 | -5.37e-06 |  | 17 |  |
| Mo | 42 | 6 | 6 | 4d^5 5s^1 [[Kr]] | P | -7.882578 | -7.882587 | +9.58e-06 | 6.0021 | 2 |  |
| Mo | 42 | 14 | 14 | 4s^2 4p^6 4d^5 5s^1 [[Ar] 3d10] | P | -67.991243 | -67.991231 | -1.23e-05 | 6.0021 | 2 |  |
| Nb | 41 | 5 | 5 | 4d^4 5s^1 [[Kr]] | P | -4.982442 | -4.982458 | +1.61e-05 | 5.0018 | 7 |  |
| Nb | 41 | 13 | 13 | 4s^2 4p^6 4d^4 5s^1 [[Ar] 3d10] | P | -56.878336 | -56.878334 | -2.03e-06 | 5.0018 | 2 |  |
| Nd | 60 | 14 | 14 | 4f^4 5s^2 5p^6 6s^2 [[Kr] 4d10] | P | -56.370919 | -56.371209 | +2.90e-04 | 4.0014 | 2 |  |
| Ne | 10 | 8 | 8 | 2s^2 2p^6 [[He]] | U | -34.856672 | -34.856658 | -1.40e-05 |  | 20 |  |
| Ni | 28 | 18 | 18 | 3s^2 3p^6 3d^8 4s^2 [[Ne]] | P | -169.058091 | -169.058015 | -7.53e-05 | 2.0007 | 2 |  |
| No | 102 | 24 | 24 | 5f^14 6s^2 6p^6 7s^2 [[Xe] 4f14 5d10] | U | -201.466136 | -201.466104 | -3.27e-05 |  | 2 |  |
| No | 102 | 42 | 42 | 5s^2 5p^6 5d^10 5f^14 6s^2 6p^6 7s^2 [[Kr] 4d10 4f14] | U | -946.302857 | -946.302467 | -3.90e-04 |  | 7 | DIIS did not converge, the Ladder did |
| Np | 93 | 15 | 15 | 1s^2 2s^2 2p^6 3d^1 4f^4 (node labels) | P | -60.331927 | -- | -- | -- | 2 | **NOT WRITTEN**: no CP2K configuration: the core of d (29 e) is not whole shells |
| Np | 93 | 33 | 33 | 1s^2 2s^2 2p^6 3s^2 3p^6 3d^10 4d^1 4f^4 (node labels) | P | -514.720708 | -- | -- | -- | 7 | **NOT WRITTEN**: no CP2K configuration: the core of d (19 e) is not whole shells |
| Os | 76 | 8 | 8 | 5d^6 6s^2 [[Xe] 4f14] | P | -15.017792 | -15.017794 | +1.67e-06 | 4.0014 | 8 |  |
| Os | 76 | 16 | 16 | 5s^2 5p^6 5d^6 6s^2 [[Kr] 4d10 4f14] | P | -92.194240 | -92.194213 | -2.70e-05 | 4.0014 | 2 |  |
| P | 15 | 5 | 5 | 3s^2 3p^3 [[Ne]] | P | -6.467224 | -6.467223 | -1.55e-06 | 3.0011 | 7 |  |
| Pa | 91 | 13 | 13 | 5f^2 6s^2 6p^6 6d^1 7s^2 [[Xe] 4f14 5d10] | P | -42.792756 | -42.792862 | +1.06e-04 | 3.0011 | 2 |  |
| Pa | 91 | 31 | 31 | 5s^2 5p^6 5d^10 5f^2 6s^2 6p^6 6d^1 7s^2 [[Kr] 4d10 4f14] | P | -441.841826 | -441.841764 | -6.10e-05 | 3.0011 | 7 |  |
| Pb | 82 | 4 | 4 | 6s^2 6p^2 [[Xe] 4f14 5d10] | P | -3.517384 | -3.517386 | +1.13e-06 | 2.0007 | 6 |  |
| Pd | 46 | 10 | 10 | 4d^10 [[Kr]] | U | -28.792221 | -28.792208 | -1.33e-05 |  | 11 |  |
| Pd | 46 | 18 | 18 | 4s^2 4p^6 4d^10 [[Ar] 3d10] | U | -126.836325 | -126.836272 | -5.27e-05 |  | 2 |  |
| Pm | 61 | 15 | 15 | 4f^5 5s^2 5p^6 6s^2 [[Kr] 4d10] | P | -67.205060 | -67.205317 | +2.57e-04 | 5.0018 | 2 |  |
| Po | 84 | 6 | 6 | 6s^2 6p^4 [[Xe] 4f14 5d10] | P | -8.010545 | -8.010542 | -2.90e-06 | 2.0007 | 6 |  |
| Pr | 59 | 13 | 13 | 4f^3 5s^2 5p^6 6s^2 [[Kr] 4d10] | P | -46.854567 | -46.854892 | +3.25e-04 | 3.0011 | 2 |  |
| Pt | 78 | 10 | 10 | 5d^9 6s^1 [[Xe] 4f14] | P | -26.070059 | -26.070050 | -8.84e-06 | 2.0007 | 2 |  |
| Pt | 78 | 18 | 18 | 5s^2 5p^6 5d^9 6s^1 [[Kr] 4d10 4f14] | P | -120.908734 | -120.908691 | -4.29e-05 | 2.0007 | 2 |  |
| Pu | 94 | 16 | 16 | 5f^6 6s^2 6p^6 7s^2 [[Xe] 4f14 5d10] | P | -70.903989 | -70.904127 | +1.38e-04 | 6.0021 | 2 |  |
| Pu | 94 | 34 | 34 | 5s^2 5p^6 5d^10 5f^6 6s^2 6p^6 7s^2 [[Kr] 4d10 4f14] | P | -554.186702 | -554.186636 | -6.63e-05 | 6.0021 | 10 |  |
| Rb | 37 | 1 | 1 | 5s^1 [[Kr]] | P | -0.155168 | -0.155822 | +6.54e-04 | 1.0004 | 6 |  |
| Rb | 37 | 9 | 9 | 4s^2 4p^6 5s^1 [[Ar] 3d10] | P | -24.117698 | -24.118378 | +6.80e-04 | 1.0004 | 2 |  |
| Re | 75 | 7 | 7 | 5d^5 6s^2 [[Xe] 4f14] | P | -10.914678 | -10.914688 | +1.06e-05 | 5.0018 | 8 |  |
| Re | 75 | 15 | 15 | 5s^2 5p^6 5d^5 6s^2 [[Kr] 4d10 4f14] | P | -79.891497 | -79.891483 | -1.40e-05 | 5.0018 | 7 |  |
| Rh | 45 | 9 | 9 | 4d^8 5s^1 [[Kr]] | P | -21.678536 | -21.678532 | -3.47e-06 | 3.0011 | 2 |  |
| Rh | 45 | 17 | 17 | 4s^2 4p^6 4d^8 5s^1 [[Ar] 3d10] | P | -109.920027 | -109.919991 | -3.61e-05 | 3.0011 | 2 |  |
| Rn | 86 | 8 | 8 | 6s^2 6p^6 [[Xe] 4f14 5d10] | U | -15.008982 | -15.008978 | -4.22e-06 |  | 7 |  |
| Ru | 44 | 8 | 8 | 4d^7 5s^1 [[Kr]] | P | -16.116523 | -16.116525 | +1.45e-06 | 4.0014 | 2 |  |
| Ru | 44 | 16 | 16 | 4s^2 4p^6 4d^7 5s^1 [[Ar] 3d10] | P | -94.530683 | -94.530655 | -2.79e-05 | 4.0014 | 2 |  |
| Sb | 51 | 5 | 5 | 5s^2 5p^3 [[Kr] 4d10] | P | -5.487900 | -5.487897 | -3.00e-06 | 3.0011 | 7 |  |
| Sc | 21 | 3 | 3 | 3d^1 4s^2 [[Ar]] | P | -1.623929 | -1.624001 | +7.15e-05 | 1.0004 | 7 |  |
| Sc | 21 | 11 | 11 | 3s^2 3p^6 3d^1 4s^2 [[Ne]] | P | -46.460178 | -46.460227 | +4.91e-05 | 1.0004 | 2 |  |
| Se | 34 | 6 | 6 | 4s^2 4p^4 [[Ar] 3d10] | P | -9.373518 | -9.373513 | -5.65e-06 | 2.0007 | 7 |  |
| Sm | 62 | 16 | 16 | 4f^6 5s^2 5p^6 6s^2 [[Kr] 4d10] | P | -79.458135 | -79.458361 | +2.26e-04 | 6.0021 | 2 |  |
| Sn | 50 | 4 | 4 | 5s^2 5p^2 [[Kr] 4d10] | P | -3.426561 | -3.426562 | +6.37e-07 | 2.0007 | 6 |  |
| Sr | 38 | 10 | 10 | 4s^2 4p^6 5s^2 [[Ar] 3d10] | U | -30.710734 | -30.710968 | +2.34e-04 |  | 2 |  |
| Ta | 73 | 5 | 5 | 5d^3 6s^2 [[Xe] 4f14] | P | -4.797802 | -4.797816 | +1.41e-05 | 3.0011 | 6 |  |
| Ta | 73 | 13 | 13 | 5s^2 5p^6 5d^3 6s^2 [[Kr] 4d10 4f14] | P | -58.654380 | -58.654375 | -4.75e-06 | 3.0011 | 2 |  |
| Tb | 65 | 19 | 19 | 4f^9 5s^2 5p^6 6s^2 [[Kr] 4d10] | P | -124.075100 | -- | -- | -- | 300 | **NOT WRITTEN**: unconverged |
| Tc | 43 | 7 | 7 | 4d^5 5s^2 [[Kr]] | P | -11.585991 | -11.586026 | +3.47e-05 | 5.0018 | 8 | the GTH entry was fitted in another configuration (n_elec [1, 0, 6]); this is the periodic table ground state |
| Tc | 43 | 15 | 15 | 4s^2 4p^6 4d^5 5s^2 [[Ar] 3d10] | P | -80.454553 | -80.454545 | -7.84e-06 | 5.0018 | 2 | the GTH entry was fitted in another configuration (n_elec [3, 6, 6]); this is the periodic table ground state |
| Te | 52 | 6 | 6 | 5s^2 5p^4 [[Kr] 4d10] | P | -8.127204 | -8.127201 | -3.40e-06 | 2.0007 | 6 |  |
| Th | 90 | 12 | 12 | 6s^2 6p^6 6d^2 7s^2 [[Xe] 4f14 5d10] | P | -35.642339 | -35.642412 | +7.25e-05 | 2.0007 | 2 |  |
| Th | 90 | 30 | 30 | 5s^2 5p^6 5d^10 6s^2 6p^6 6d^2 7s^2 [[Kr] 4d10 4f14] | P | -408.621694 | -408.621616 | -7.80e-05 | 2.0007 | 6 |  |
| Ti | 22 | 12 | 12 | 3s^2 3p^6 3d^2 4s^2 [[Ne]] | P | -57.942725 | -57.942757 | +3.20e-05 | 2.0007 | 8 |  |
| Tl | 81 | 3 | 3 | 6s^2 6p^1 [[Xe] 4f14 5d10] | P | -2.063918 | -2.063917 | -1.19e-06 | 1.0004 | 5 |  |
| Tl | 81 | 13 | 13 | 5d^10 6s^2 6p^1 [[Xe] 4f14] | P | -49.903044 | -49.903027 | -1.65e-05 | 1.0004 | 2 |  |
| Tm | 69 | 23 | 23 | 4f^13 5s^2 5p^6 6s^2 [[Kr] 4d10] | P | -206.190146 | -- | -- | -- | 300 | **NOT WRITTEN**: unconverged |
| U | 92 | 14 | 14 | 5f^3 6s^2 6p^6 6d^1 7s^2 [[Xe] 4f14 5d10] | P | -51.085927 | -51.086016 | +8.93e-05 | 4.0014 | 2 |  |
| U | 92 | 32 | 32 | 5s^2 5p^6 5d^10 5f^3 6s^2 6p^6 6d^1 7s^2 [[Kr] 4d10 4f14] | P | -477.381687 | -477.381606 | -8.03e-05 | 4.0014 | 6 |  |
| V | 23 | 13 | 13 | 3s^2 3p^6 3d^3 4s^2 [[Ne]] | P | -71.265571 | -71.265585 | +1.35e-05 | 3.0011 | 23 |  |
| W | 74 | 6 | 6 | 5d^4 6s^2 [[Xe] 4f14] | P | -7.478569 | -7.478581 | +1.20e-05 | 4.0014 | 7 |  |
| W | 74 | 14 | 14 | 5s^2 5p^6 5d^4 6s^2 [[Kr] 4d10 4f14] | P | -68.656328 | -68.656317 | -1.18e-05 | 4.0014 | 7 |  |
| Xe | 54 | 8 | 8 | 5s^2 5p^6 [[Kr] 4d10] | U | -15.606971 | -15.606966 | -5.22e-06 |  | 7 |  |
| Y | 39 | 3 | 3 | 4d^1 5s^2 [[Kr]] | P | -1.427143 | -1.427251 | +1.08e-04 | 1.0004 | 6 |  |
| Y | 39 | 11 | 11 | 4s^2 4p^6 4d^1 5s^2 [[Ar] 3d10] | P | -38.232490 | -38.232572 | +8.27e-05 | 1.0004 | 2 |  |
| Yb | 70 | 24 | 24 | 4f^14 5s^2 5p^6 6s^2 [[Kr] 4d10] | U | -234.045792 | -234.045776 | -1.69e-05 |  | 8 | DIIS did not converge, the Ladder did |
| Zn | 30 | 2 | 2 | 4s^2 [[Ar] 3d10] | U | -1.030504 | -1.030508 | +3.88e-06 |  | 6 |  |
| Zn | 30 | 12 | 12 | 3d^10 4s^2 [[Ar]] | U | -60.412229 | -60.412201 | -2.76e-05 |  | 2 |  |
| Zn | 30 | 20 | 20 | 3s^2 3p^6 3d^10 4s^2 [[Ne]] | U | -225.222748 | -225.222663 | -8.49e-05 |  | 39 | DIIS did not converge, the Ladder did |
| Zr | 40 | 4 | 4 | 4d^2 5s^2 [[Kr]] | P | -2.827818 | -2.827879 | +6.14e-05 | 2.0007 | 6 |  |
| Zr | 40 | 12 | 12 | 4s^2 4p^6 4d^2 5s^2 [[Ar] 3d10] | P | -46.920783 | -46.920821 | +3.79e-05 | 2.0007 | 2 |  |

Ions (`gen-valence-seeds --ions`):

| el | Z | q | Nelec | configuration [core] | spin | E (Ha) | E CP2K ATOM | ΔE | moment | iters | note |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Mn | 25 | 7 | 4 | 3d^4 [[Ar]] | P | -12.508040 | -12.508036 | -3.75e-06 | 4.0014 | 2 |  |
| Fe | 26 | 8 | 4 | 3d^4 [[Ar]] | P | -16.577277 | -16.577277 | -5.31e-08 | 4.0014 | 7 |  |
| S | 16 | 6 | 8 | 3s^2 3p^6 [[Ne]] | U | -10.076416 | -- | -- | -- | 16 | **NOT WRITTEN**: unbound (highest occupied ε +0.1584 Ha) |
| I | 53 | 7 | 8 | 5s^2 5p^6 [[Kr] 4d10] | U | -11.605818 | -11.605816 | -1.53e-06 |  | 8 |  |

## ✅ Fields from a saved state, cheaply, on the structure-neutral face (lane G, landed 2026-11-13, merge 7c6e7597)

The row (verbatim, from `doc/OpenWork.md`):
| **Fields from a saved state, cheaply, on the structure-neutral face** (user 2026-11-12: a reopened run must "come back just the way they left it") | BUILT lane G 2026-11-13 (design accepted by the controller the same day): `qchem::StateView` (`src/Calculation/StateView.C`), built by each facade's `ViewState` (atom, molecule, solid; `deck::View` for a deck) from the basis alone and the saved D, C, eps, f -- no Hamiltonian, grids or SCF; judged by `Calculation::JudgeView` (the restart's refusals plus ANY moved atom, named with its remedy); `ReadState` now reads C, eps, f back.  Gate `FacadeMatrix.Cell/<Kind>_ViewMatchesTheLiveState` (rho, m, levels, orbitals equal the live run's; the refusals are Outcomes; an inline deck's positions round-trip bit-exactly).  Binding `qcb_view_*` / `qchem_py.StateView`; the GUI redraws a reopened run from its state file, says so when it is gone, and keeps each run's view (field, representation, iso, slice, camera) in the workspace | REMAINDER: a complex Bloch orbital is refused by the view (the crystal-orbital row above decides what it plots); move this row to History5 at landing · `src/Calculation/StateView.C`, `pybind/` |

Landed with lane B's k-gates: short 1629/0, long 18/0, 0 moved vs main-febe0b1a (new: 3 FacadeMatrix ViewMatchesTheLiveState cells).

## ✅ Enzyme's silent failures, #3747 and #3748: both FIXED upstream, the pin moved to cdd0d1c2 (lane B, 2026-11-13)

#3748 closed 2026-11-10 by d0cc6f5f (#3754, cache-store alignment); #3747 closed 2026-11-12 by cdd0d1c2 (#3810, "Cache whole allocations per
iteration of their lifetime loop"; NOT the PR #3753 the row had named).  Both filed repros re-run side by side on 871de19f and cdd0d1c2
(`doc/Records/EnzymeSpike.md` §6): on cdd0d1c2 A is exact at every flag set, and B is exact at -O2, -O3 and -march=native (871de19f: A wrong,
B wrong at -O3, segfault at -O2 -march=native).  The pin moved to cdd0d1c2 in ONE move (user ruling 2026-11-10); both per-file
workarounds, `-mprefer-vector-width=128` and `-O2`, are dropped (controller ruling 2026-11-13: they existed only for these defects), so the
Enzyme TUs compile at the tree's `-O3 -march=native`; every Enzyme derivative keeps its FD gate.  Same ruling: the default checkout is
NAMED FOR THE PIN (`~/Code/Enzyme-cdd0d1c2`, built in its own git worktree; `~/Code/Enzyme-main` is left at 871de19f), so a tree still
cached on the old one fails the pin check loudly instead of compiling against a swapped plugin; and the plugin `.so` is an
`OBJECT_DEPENDS` of every Enzyme TU, so a rebuilt plugin recompiles them.

The row as it stood, verbatim:

· **Enzyme's silent failures: FILED upstream, waiting on fixes** (lane B 2026-11-08; filed by the user 2026-11-09 as
  [EnzymeAD/Enzyme#3747](https://github.com/EnzymeAD/Enzyme/issues/3747) (A) and [#3748](https://github.com/EnzymeAD/Enzyme/issues/3748) (B);
  `doc/Records/EnzymeSpike.md` §6).  Two defects, each with a self-contained repro:
  - (A) a wrong reverse-mode gradient, silent, at any `-O`: a loop-local array filled through an inner loop with a data-dependent trip
    count, `enzyme_loopcache_repro.cpp`, 30 lines;
  - (B) a segfault at `-O2 -march=native`, AVX2, `enzyme_flags_repro.cpp`.

  The "tuple wrapper zeroes the gradient" item is RETRACTED (it was A in another shape).  Both defects REPRODUCE unchanged on Enzyme `main`
  871de19f (⊇ v0.0.308, 2026-11-08; record §6).  Next action: when either issue reports a fix (the user gets GitHub's emails), re-run both
  repros on the fixing commit, then move the pin; drop the per-file `-mprefer-vector-width=128` flags only once B is fixed.
## ✅ `SolidSession.SessionSizesItsRastersOnMatrixElements` out of `knownRed`: the GDM line minimum closes it (lane A, 2026-11-13)
The second case of OpenWork §3 "GDM's line search runs below the energy's noise floor" (lane B 2026-11-10, verbatim): *at Δρ/N 1e-7: once
the kinetic screen moved its start (04fc3e043), round 3 of the geometry pilot (cutoffFactor 8 → 16) starts at Δρ 1.0e-6 and crawls 13 GDM
steps with E flat to 1e-14 and [F,D] contracting 0.81 per step: 21 re-convergence iterations against cap 16 (18 on the ε→0 reference
build, 9 before), no stall.  Its gate is kept; it leaves `knownRed` when this row's fix lands.*

With the parabolic line minimum (1c3ec5b81, SCFRobustnessPlan B6(a)) the geometry pilot re-converges in 5 + 3 + 3 = **11** (was 5 + 3 + 13 = 21):
the cap-16 gate passes unchanged.  The same run exposed the energy pilot's cap (line 146, 4) as calibrated on a FALSE convergence: main's
"2 iterations" met Δρ 7.6e-8 while ‖[F,D]‖ was 4.8e-4, E 5.0e-8 Ha above the minimum; it now converges honestly in **8** ([F,D] 9.4e-8,
E −7.240056928901), and the cap is 8 (controller ruling 2026-11-13).  The test passes whole and left `knownRed`.  The false stop itself is
a new OpenWork §3 row, "A Δρ-only stop certifies an unconverged iterate".  The noise-floor row's first case (its user-stated 1e-8 gate) stays open.

## ✅ The GPW (MnD) lattice-sum overlap/kinetic derivatives are Enzyme over MnD; the libcint seam is deleted (lane B, 2026-11-13)

The user's 2026-11-10 ruling ("libCint and our own MnD code should not be entangled (outside oracle unit tests) ... I don't mind a temporary
work around while waiting for the Enzyme fix") is now met for the lattice sums: with the pin on cdd0d1c2 (#3747 fixed),
`qchem.BasisSet.Gaussian.Lattice.LibcintPullbackWorkaround` is deleted, and so is the libcint face it alone used
(`PG_LibCint::ShellPairImageGradient`).  What replaced it:
- `GaussianRF::KetGradient` (Imp/GaussianRF_AD.C): Enzyme reverse mode over a CACHE-FREE twin of the 2-centre kernels, per shell pair and
  weight set, d/dB Σ W_pq K_pq.  Per primitive pair it BUILDS the Gaussian product and the Hermite2 block from the exponents and the two
  centres (the cached path reads them from the global Ω cache, keyed by primitive ids, which AD would see as constants).  The formulas are ONE
  definition each, shared with the cached kernels: `PairOverlap` / `PairGrad2`, inline in the GaussianRF interface; Hermite2's constructor and
  evaluator moved inline into its interface (Enzyme sees only bodies in its TU) and lost a pointless vtable; Polarization's arithmetic and
  GaussProduct's constructor became explicitly inline.
- `NR_Evaluator::LatticeOneElectronPullback` (PG_Cart_MnD): the MnD block owns its S/T pullback, walking the energy series' own image list
  (`ForSeriesImages`) per ordered shell pair; `PG_Cart::Orbital_IBS::MakeLattice{Overlap,Kinetic}Pullback` forward to it.  The site map is
  shared with the gather pullback (`ComponentSites`).
- ONE DEFECT FOUND ON THE WAY, the value branch: the cached ⟨p²⟩ kernel ended `h!=0 ? f*h : 0.0`.  Where the value vanishes by symmetry
  (Si diamond images on an axis through the bra) AD differentiated the branch and read a zero derivative that is not zero: the lattice
  gradients passed and the OFF-DIAGONAL kinetic virial failed by up to 7e-3 (Si) and 2.5e-2 (MnO).  The branch is gone (the prefactor is
  finite, so the value is the same 0 there).  The overlap had no branch and passed throughout.  **This is an AD-THROUGH-A-BRANCH defect in
  our code, NOT an Enzyme defect**: Enzyme differentiated exactly the function it was given, and the derivative of `cond ? f*h : 0` on the
  `0` side is 0 for any AD tool (Polarization::operator()'s comment records the same trap for `intpow`).  A guard on a computed VALUE is
  unsafe in differentiated code; a guard on an INDEX (Hermite2's negative-component early return) is safe.
- Gates: `M_LatticePullback` (FD of the energy path: every atom along every axis, all nine virial components, on uncontracted Si SIPP_SR,
  contracted H3 dzvp and MnO d through the spherical view, at a non-TRIM k) passes; the attribution gate (libcint's value vs MnD's per image)
  stays as an ORACLE test.  New: `KetGradient.IsTheFiniteDifferenceOfTheCachedKernelForEveryShellPairThroughD` (Enzyme's derivative vs the
  FD of the cached kernels, S and ⟨p²⟩, La,Lb ≤ 2, contracted and not, at a generic, an on-axis and an on-plane ket: worst 3.0e-11).
  This is EnzymeAD/Enzyme#3747's fix exercised on the real lattice-sum kernel: Hermite2 is its trigger shape (a loop-local allocation filled
  through inner loops with data-dependent trip counts).

The row as it stood, verbatim:

· **⚠ TEMPORARY: the GPW (MnD) lattice-sum overlap/kinetic derivatives come from libcint; replace with Enzyme over MnD when EnzymeAD/Enzyme#3747 is fixed** (lane B 2026-11-10; user ruling 2026-11-10: *"libCint and our own MnD code should not be entangled (outside oracle unit tests).  We should be able to drop one without affecting the other.  Having said all that I don't mind a temporary work around while waiting for the Enzyme fix."*).  The one seam is `qchem.BasisSet.Gaussian.Lattice.LibcintPullbackWorkaround` (libcint's ip integrals per shell pair and image over MnD's own screened image list, contracted against MnD's energy series); its only callers are `PG_Cart::Orbital_IBS::MakeLattice{Overlap,Kinetic}Pullback`.  Held by `UTGaussian_BS M_LatticePullback` (FD of the MnD energy path; libcint vs MnD image by image).  The fix is underway upstream: EnzymeAD/Enzyme PR #3753 (wsmoses, "Fix rematerialization of allocations with in-loop lifetime.start", "Fixes #3747"; OPEN 2026-11-10).  **User ruling 2026-11-10: WAIT for #3753 to merge upstream (no build of the PR head); then ONE pin move covering #3747 and #3748, both repros run on the new pin first.**  Next action, once #3753 is merged and the pin moves (one move for #3747 and #3748 together; #3748 alone if #3753 stalls more than a few days): write the two bodies as Enzyme reverse mode over the MnD Overlap2C / Grad2 kernels w.r.t. the ket centre, keep both gates, delete the seam module.  Same principle, pre-existing and NOT yet isolated: the MOLECULAR PG_Cart pullbacks (`Gaussian::EOrbital_1E_IBS` / `EOrbital_PP_IBS`, `Point/IrrepBasisSet.C`) and the Dunlap fit pullbacks also take libcint's derivatives against MnD's energy -- the same move, or a seam like this one, once #3747 allows.

### REMAINDER CLOSED: the molecular PG_Cart and Dunlap pullbacks are Enzyme over MnD (lane B, 2026-11-14)

The same move, one family per commit, each behind its own FD gate and a libcint ORACLE gate (libcint stays only there):
- **1E** (S, T, V with the nuclei moving), 040547891.
- **PP**, b314a325c: the projectors over `KetGradient`, the local field (short and long) over `GaussianRF::ThreeCentreGradient`, with
  cache-free twins of Overlap3C and Repulsion3C.
- **Dunlap fit**, 86b34ecfc: 3C (ij|k) is ONE `ThreeCentreGradient(Repulsion)` per FIT SHELL (the shell's components share one radial, so
  Σ_k a_k n_k (ij|k) is one repulsion against Σ_k a_k n_k p_k); the 2C metric (k|l) is a `TwoCentre::Repulsion` kernel in `KetGradient`.
  Gates: 3C 3.4e-8 / metric 1.8e-8 vs FD; vs libcint 6.3e-12 / 3.0e-11.
- **HF ERI4 (J and K)**, 1f2ef96da: `NR_Evaluator::ERI4Pullback` walks the unique shell quartets (J: i≤j, k≤l; K: pair (i,k) ≤ (j,l) by
  (ik|jl) = (jl|ik)) and makes one `GaussianRF::FourCentreGradient` call per quartet, Enzyme over a cache-free twin of Repulsion4C in all four
  centres.  The 4-centre formula is ONE inline body (`PairRepulsion4C`, `QuartetLambda`) shared with the cached kernel, which keeps its
  rounding order (0 anchors moved); the hot `Repulsion4CTab` path is untouched.  Gates: twin vs FD 1.7e-11; J 4.3e-8 / K 3.5e-8 vs FD;
  vs libcint 1.5e-12 / 3.6e-12.  `Point/IrrepBasisSet.C` drops its PG_LibCint import.

The rule each twin obeys (the AD-through-a-branch lesson above): NO zero-value skips on a Hermite or RNLM value (a value zero by symmetry has a
derivative that is not); skips on a constant weight or an index are safe.

The remainder as it stood, verbatim:

· ✅ **The GPW (MnD) lattice-sum S/T derivatives are Enzyme over MnD; the libcint seam is deleted** (lane B 2026-11-13; full text `doc/Records/OpenWork_History5.md`).  REMAINDER: the molecular 1E family (S, T, V with the nuclei moving) is DONE too (lane B 040547891), and so are the PP family (lane B b314a325c: projectors over `KetGradient`, the local field over `GaussianRF::ThreeCentreGradient`, the cache-free twins of Overlap3C and Repulsion3C) and the Dunlap fit pullbacks (lane B 86b34ecfc: 3C (ij|k) one `ThreeCentreGradient(Repulsion)` per fit shell, the 2C metric (k|l) a `TwoCentre::Repulsion` kernel in `KetGradient`).  Still taking libcint's derivatives against MnD's energy: the HF ERI4 pullback only.  Next action: the same move behind its FD gate, a cache-free twin of Repulsion4C, WITHOUT their zero-value skips on Hermite / RNLM values (`Imp/GaussianRF.C` lines with `==0.0) continue` / `!=0`): a value zero by symmetry has a derivative that is not.

## ✅ The atom facade's LDA energy below NIST past Z ≈ 50 (lane B, landed 2026-11-14, merge 9a8d5992)

The row (verbatim, from `doc/OpenWork.md`):
| **The atom facade's spherical LDA energy is ±2.5 mHa off NIST past Z ≈ 50, both signs** (lane B 2026-11-13, measured generating the seed library) | Slater High and Gaussian High (the radial atom solver's richest pools), NIST's configuration, Z 11-92: light atoms within 0.1 mHa of NIST, but Te-Ba, Ho-Os, Po and Th-U land 0.5-2.5 mHa BELOW NIST (variationally impossible for the same configuration: numerics, not physics) and Pr-Nd, Gd-Dy, Fr-Ra up to 2.5 mHa above; at worst 2.4e-7 relative.  Cu does not converge on Slater High (Gaussian does, +2.9 mHa).  Harmless for a seed, but an atom total is someone's reference energy.  **MEASURED 2026-11-13 (lane B), ΔE vs NIST at High:** Kr Slater +0.02 / Gaussian +3.5 mHa; Xe −1.1 / +2.2; Au +0.6 / +2.6; Rn −6.5 / +0.9; U −31 / −2.4 mHa.  So it GROWS with Z and Slater goes far BELOW (a richer basis must not lower a KS energy below its complete-basis value): the deficit is a non-variational piece, the CD fit (the atom's DFT runs a fitted Hartree/Vxc, `CreateCDFitBasisSet`) or the XC radial mesh, not the orbital basis.  BSpline6 refuses DFT ("no block of this basis carries the DFT fit"), so it cannot serve as the basis-limit control **ATTRIBUTED 2026-11-14 (lane B, ladders at SCF gates 1e-6, `scfrun --nradial/--coulomb/--hnradial`): TWO ε-blind approximations, both pulling DOWN.** (1) the XC radial mesh is a FIXED 50 MHL points (`AtomCalcOptions::mesh`): Xe −0.6 / −1.7 mHa, U −1.0 / −6.2 (Slater / Gaussian), flat from 100.  (2) the Dunlap Coulomb fit (the s block's exponents × 2, `Radial/BasisSet.C`; its robust energy is J − ½(Δρ|Δρ) ≤ J): exact on Gaussian, but on Slater Xe −0.77, Au −0.03, Rn −8.9, **U −32 mHa**.  With both converged (XC 200, Hartree by radial Poisson, multipole l = 0, 400-800 points) every atom lands ABOVE NIST: Kr +0.06 / +4.1, Xe +0.24 / +3.9, Au +1.0 / +6.4, Rn +1.5 / +4.9, U +1.8 / +3.8 mHa (basis incompleteness), at no cost (U 0.27 s vs 0.36 s).  Also found: the δ Hartree route on the atom's one-direction rule gives half the energy and never converges (reachable only once the atom facade takes a `coulomb` route). | **FIXED on lane-b 015c8dc09 (2026-11-14), BOTH routes (user: "do both, and have integration tests for both"); landing awaits the user's OK on the mover table** (`side-session-notes/…/lane-b-atom-grids-movers.md`): the XC radial mesh and the radial-Poisson Hartree (the new default) are sized from ε by an atom pilot, the Dunlap route stays as a stated route on an ε-governed fit ladder (`CoulombFitLadder`), δ is refused on the atom.  `A_DFT_heavy`: Xe / U above NIST on both families, the two routes agree to 5 μHa.  NEXT: land, then re-run `gen-ae-seeds` and refresh the OpenWork_History5 table; then this row closes · `src/Calculation/Imp/AtomCalculation.C` |

Landed as 015c8dc09 + 0fa02ab2e (merge 474d48331, main 9a8d5992), the user approving the default flip on the mover table (`side-session-notes/…/lane-b-atom-grids-movers.md`): `AtomCalcOptions::coulomb` (Auto = radial Poisson, Auxiliary = the Dunlap ladder, Delta refused), the XC radial mesh and the Hartree mesh / fit rung sized from ε by the atom pilot (console `[atom pilot]`, report `atomPilot`), `CoulombFitLadder` (Slater: each shell at its own power r^{2l}), the Dunlap metric's truncated inverse reported (`coulombMetricModesDropped`).  Gates `A_DFT_heavy` (Xe, U; Slater, Gaussian): Slater Xe +0.24, U +1.81; Gaussian Xe +3.86, U +3.80 mHa above NIST, the two routes 2.7-5.2 μHa apart.  Short 54 of 1650 moved (every A_DFT_atom mover UP: the old fit hid thin-pool incompleteness by 0.1-0.5 Ha), long 1 (iterations only).  The seed library re-run after it (the generator section above, "REFRESHED 2026-11-14").  Rows it left: standalone GDM's handoff cycle on F⁻ (lane A), the near-singular radial Dunlap metric, the atom's `iters=` after a pilot re-converge.

## ✅ The three settings-layer cleanups (lane B, 2026-11-14)

The rows (verbatim, from `doc/OpenWork.md`):
| **`SolidSetup` refusals are throws, not Outcomes** (lane B, 2026-10-31) | the new electron-count refusal (Nelec ≠ Σq − charge, cfdd1e04) and the earlier setup refusals throw `std::invalid_argument`: a deck is user input, so by the Outcome rule they are LEGITIMATE failures, not broken invariants | give `SolidSetup::Decide` an Outcome door (the PES `SCFFailure` pattern, 96421e74) and move the deck-reachable refusals onto it · `src/Calculation/Imp/SolidSetup.C` |
| **The deck's `basis.spherical` refusal reads `basis.data`, not the file `basis.file` loads** (lane B, 2026-11-01) | `Resolve` refuses spherical + VALENCE_LOWQ_SR on a transition-metal cell by the NAME in `basis.data`; with `basis.file` set, `data` is only a label, so a spherical-safe file (`valence_lowq_sr_mnq15.bsd`) is refused under `data` SR and an SR-span file would pass under any other label (the MnO q15 decks label it VALENCE_LOWQ_VA to get through) | judge the file the run actually reads (`basis.file` when set) -- better, a property the file states (its preamble says spherical-safe or not) than a name match · `src/Calculation/Imp/Deck.C` (`Resolve`) |
| **The grids report prints the AUTO floor under the name `densityEcut`** (lane B, 2026-11-01) | `GPW_Evaluator::EmitGridsReport` writes `densityEcut = cutoffFactor × maxExponent` (MnO q7 VA: 72 Ha) whatever the deck states: a run at `solid.densityEcut` 320 prints "densityEcut 72 Ha" in the grids table while its run line says `densityEcut=320` and the raster is 120³ | report the value the raster was built from, and the floor under its own name (`densityEcutFloor`) if anything consumes it · `src/BasisSet/Gaussian/Lattice/Imp/GPW_Evaluator.C:1112` |

**Setup refusals are values at the user doors.**  `SolidSetup::Admit` and `MoleculeSetup::Admit` return `Outcome<shared_ptr<const Setup>, SetupRefusal>` (`qchem.SetupRefusal`: the policy row's name and the sentence).  Every refusal on the way -- the setups' own option checks (about 20 plain throws, now named `policy::RefuseAs` with their text kept verbatim: SiteSpins, StatedMagneticOrdering, SiteCharges, SpinMultiplicity, CellStrainAllowance, BasisTrim, ElectronCount, AccuracyTarget, NumBands, AcceleratorType) and the factories they call (BasisCoverage, XCRhoPolicy, SCFRecipe, all `policy::Refuse`) -- travels as one typed exception, `policy::Refused` (still a `std::invalid_argument`, so the code doors see what they always saw), and `AdmitBy` turns it into the value at the door; a broken invariant passes through.  `Resolve` stays as the throwing twin, documented as the door for code that states its own options (controller ruling 2026-11-14: a refusal there is a programming error).  Doors: `deck::Run` reports a refusal as its outcome ("REFUSED (policy X): ...") and files it in the record it claimed (`results.refused`); `deck::Build` / `View` / `MakeBasisShells`, whose signatures the GUI binding holds, throw it naming the policy (the deck's convention); `scfrun`'s molecule path prints it and exits 1.  The binding calls `MoleculeSetup::Resolve` directly (`pybind/qchem_bridge.cpp`, twice): flagged to lane G to switch to `Admit` (pybind is theirs).  The atom facade has no setup: its own row.  A found defect: `M_DFT.BadMultiplicityThrows` asked for basis "sto-3g", which is not registered, so it passed on the basis lookup and never reached the multiplicity check; now `M_DFT.BadMultiplicityIsRefused` on dzvp through `Admit`.

**The spherical refusal judges the file.**  `BasisSet::Gaussian::CartesianOnlyElements` reads a preamble line `CARTESIAN-ONLY <elements>` (as `PP-PROVENANCE` is read); `valence_lowq_sr.bsd` declares its Mn (2 s functions, the Cartesian d contaminants doing the mid-s work).  The deck refuses `basis.angular spherical` when the file the run READS -- the inlined text, a stated `basis.file`, or the registered `basis.data` -- names an element of the cell.  Gate `Deck.BasisTrimVetAndStateRoundTripAndAreValidated` (its spherical cases): the SR file under the VA label is refused, the VA file under the SR label admitted; unit `CartesianOnly.ThePreambleNamesTheBlocksAndTheSRFileDeclaresItsMn`.

**The grids report.**  The value + source half had landed in 4303815f6 (2026-11-07, lane G's Si Γ finding: a stated 4 Ha read as the floor); this adds `densityEcutFloor` (C·α_max, the number a stated value is judged against), gated in `GPW_Si.Γ_Imp_Schema`.



## ✅ CLOSED by the ρ axis's retirement: the I3 ball's ε sizing, and the A1 Pρ negativity (lane S, 2026-11-15)

User ruling 2026-11-15 ("Your plan sounds good"): XC sees ρ[D] (pin 28), so `xc.rho: fit` on an inexact fit is refused at setup, and the Pρ cells are deleted
(`OverlapProjectedDensitySampler`, the periodic A1 projection, the plane-wave ball at Becke points over GPW orbitals).  Both rows lost their subject.

**The I3 row's measured reason (Si diamond, Γ, SIPP_SR, GPW, Becke XC mesh, `xc.fit PlaneWave` + `xc.rho fit` vs `xc.fit Delta`, converged SCF each; the ball is the run's density ball):**

| densityEcut | E(ball) − E(δ) Ha | ball charge error e (target 2e-5) | min ρ_P | synthesis s/call |
|---|---|---|---|---|
| 12 | −1.90e-4 | −3.27e-3 | −7.9e-3 | 1.1 |
| 20 | +9.47e-5 | −1.62e-3 | −2.2e-3 | 2.4 |
| 30 | −1.79e-5 | −7.85e-4 | −3.9e-4 | 4.5 |
| 45 | −3.90e-5 | −8.55e-4 | +1.1e-4 | 8.8 |
| 60 | −1.41e-6 | −1.03e-3 | +1.1e-4 | 13.8 |
| 90 | (stopped) | −1.04e-3 | +1.1e-4 | -- |

The charge error PLATEAUS near −1e-3 e from 30 Ha on, 50× the run's target, while the direct synthesis cost grows as N_G: no ball size reaches ε, because the ball
holds the raster's ρ[D] truncated, and a Gaussian pair product is not band-limited.  Logs: `~/Code/qchem6-runs/Si/Si_I3sizing_{ball,delta}_<Ecut>.r001.json` (decks), console
logs in the lane-S session scratchpad.

**The verbatim rows:**

| **The I3 ball at Becke points over GPW orbitals is cut sharply, and nothing sizes it from ε** (controller 2026-11-14, on the I3 READY) | on GPW orbitals the plane-wave Vxc ball at Becke points (`FitAtPointsDensitySampler`, V-XC-ONE-TERM step 4) sees ρ_P = the raster's ρ[D] truncated SHARPLY to the ball: a G-space cut that rings in r (`doc/Pins.md` pin 1), and the Becke points sit at the nuclei where it rings most (2% charge at densityEcut 12 on Si, the gate's print).  The cell reports its health every synthesis (`xcBallAtPoints`: truncation charge error, min ρ_P; WARN past the target or below zero), but its ball is the run's density ball, not sized for this use | size the cell's ball from ε, or replace the sharp cut with a smooth G-space window -- the rigorous bound and its calibration kept SEPARATE (CLAUDE.md), the bound as its own function, the window a named calibration with its measurement record.  Next action: a MEASUREMENT on Si (GPW, Becke): charge error, min ρ_P and E_xc vs densityEcut, sharp vs windowed.  Also route the synthesis through the point set's existing sized NUFFT (`PointSampling::MakeFourierSampler` / `MakeNUFFTSampler`), not the direct N_G × N_points sum · `src/ChargeDensity/Internal/Imp/DensitySampler_BallAtPoints.C` |

| **The A1 Pρ density of a pseudopotential valence density is negative over ~29% of the XC points** (lane S, 2026-11-15, the step-6 pin-10 twin) | XC of Pρ (xc.fit Auxiliary, xc.rho fit) projects ρ[D] onto the A1_exch set in its overlap metric.  On F2 (gth-lda-valence, valence_lowq_vb) the molecular route (`M_DFT.F2_PP_AuxiliaryFitProjected`, `QCHEM_DIAGNOSTICS=rho_negative`) has min Pρ −0.439 with −0.30 e of negative mass on 29% of the points, and the periodic route in a 16-bohr box reproduces it (min −0.4386, charge error −0.21 e): the MODEL, not a code defect.  A1_exch was built to fit all-electron v_xc; a PP valence density has a hole at each core, which an unconstrained L2 fit with tight Gaussians rings around, and XC drops the negative points (GetVxc guards ρ > 0) | decide what the Pρ cell should fit with on PP densities: a charge-constrained fit (∫Pρ = N), a PP-adapted auxiliary set, or a policy WARN that names the set's mismatch when the run's density is a PP valence one.  Next action: measure Pρ's negative mass and E against the δ energy for F2 and Si with a PP-adapted set (e.g. the orbital basis's own products, or a GTH-tailored even-tempered set).  An OPTION to weigh, not a mandate (user 2026-11-15: "we can constrain the fit by total charge", "I am not advocating, just wanted you to be aware"): a charge-constrained Pρ.  The constraint and the metric are ORTHOGONAL axes (constrained/unconstrained × Coulomb-Dunlap/overlap-normal), so if taken it reuses Fitting's metric-agnostic `ConstrainedFF<T>` / `IntegralConstrainedFF` (`src/Fitting/Internal/FunctionFitterImp.C`) in the overlap metric, never a hand-rolled projector; a target of the mesh's own ∫ρ_X keeps the map linear (its transpose the adjoint, H = dE/dD keeps its FD gate).  Likely outcome: chargeError → ~0 while min ρ_P barely moves (the negativity is the SHAPE: a PP core hole in an all-electron set) · `src/ChargeDensity/Internal/Imp/DensitySampler_FitAtPoints.C`, `DensitySampler_OverlapProjected.C` |

## ✅ Symmetry admission by group, not by bools (lane S, stages 1 + 2, 2026-11-15)

**Stage 2 (user ruling 2026-11-15 Q2) closes it.**  `Structure::Admits(qcMesh::ImposedSymmetry)` replaces the two booleans: a molecule
admits {e}, a cell T, the atom O(3), none T x O(3); its readers (the admission, the multipole limits, the two setups' `.periodic` seed
flag, the molecular mesh's radial-only throw, the tests) now ask it.  `BasisSet::FIT_SF_ABS::Imposes()` is pure on the fit face: δ,
multipole, Coulomb-δ and the Gaussian (PG_Cart / PG_Spherical) sets answer {e}, plane waves T, the atom's radial set O(3) at l = 0.
`ChargeDensity::DensitySamplerBase::Imposes()` answers for the WHOLE realization (singles / pair / ball: the fit basis's; the
fitted-potential cells: the fit space's -- the periodic A1 Γ block T, the molecular / atom A1 the fit basis's, the multipole channels {e}),
because on a solid the A1 cell is a δ basis inside a Gaussian fit space and the fit object alone would answer {e} against a pre-flight T.
Both Vxc builders (molecular / atom and periodic) throw `logic_error` when the built sampler differs from `Hamiltonian::ImposedBy(resolved,
st)`, which moved to `qchem.Hamiltonian.Types` so the builders can see it.  Gates: `VxcProductSpace.EachStructureAdmitsExactlyItsOwnGroup`,
`EveryFitClassStatesWhatItImposesAndItIsThePreflightAnswer`, and an atom-A1 production (the O(3) check) beside the existing five.

The row as it stood:

| **Symmetry admission by group, not by bools** (user 2026-11-14, on the I3 refusal: *"This is fine for now.  I am hoping we do a more rigorous group theory approach to this where the structure reports what symmetries the basis must satisfy.   Pin 30 has a start on this: "The symmetry rule, stated precisely"."*) | pin 30 defines G (the group the calculation imposes on ρ: O(3) on the atom path, the imposed point group on a molecule, a space group ⊇ T on a solid) and H_R (the group a representation imposes: the kernel of its action on a fit space, or the invariance a quadrature rule assumes), and admits a cell iff H_R ⊆ G.  The code encodes that test BY HAND: `Structure::HasTranslationSymmetry()`, `Structure::HasFullRotationSymmetry()` (V-XC-ONE-TERM step 5) and the per-cell refusals in `Hamiltonian::AdmitVxc` / `AdmitCoulomb`, and the `VxcProductSpace` test re-derives it with a three-element lattice {e, T, O(3)} | the structure / calculation REPORTS G, every fit space and point set REPORTS H_R, and `AdmitVxc` checks H_R ⊆ G generically -- retiring the two bools and the hand-written refusals.  **Stage 1 DONE (lane S 2026-11-15, user rulings Q1-Q3 on the note `lane-s-xc-admission-note.md`):** `qcMesh::ImposedSymmetry` {translations, fullRotation} with ⊆ as flag implication, `qcMesh::ImposedBy(MeshParams)`, `Hamiltonian::ImposedBy(VxcFit, Structure)` and `GroupOf(Structure)`; `AdmitVxc` is the one check plus the periodic-multipole limit; pin 30 amended to the three refusal kinds.  Next action: **stage 2 (ruled: next, not optional)** -- a pure virtual `ImposedSymmetry Imposes() const` on the Vxc fit face (`Orbital_DFT_IBS:Fit_IBS`) with the factory throwing `logic_error` when the BUILT fit disagrees with the pre-flight `ImposedBy`, and `Structure::Admits(ImposedSymmetry)` replacing the two bools (survey their ~16 readers); hub snapshot commit cites the 2026-11-15 ruling · `doc/Pins.md` pin 30, `src/Hamiltonian/Imp/Factory.C` AdmitVxc, `src/Hamiltonian/tests/VxcProductSpace.C` |
| **LR on REAL TRIM blocks** ✅ 2026-11-17 (lane H, route A, b28a03e79; ⚠ SUPERSEDED 2026-11-18 by "The two-run split" below: route A's siblings, release phase and real-block EigenpairResidual were removed) | response path serves the RUN's scalar only; a complex run with real blocks is REFUSED (loud); workaround `forceComplex` (R0 χ₀ unaffected) | measure one material both ways; build real-block siblings only if cost-bound, else ride V1.35 · `Records/LinearResponsePlan.md` §5d.  **CLOSED by route A:** the ground state runs with real TRIM blocks; `BasisSet::Lattice::GPWResponseBasis` (a factory, from the same shells, overlap-checked to 1e-10) builds complex siblings handed to the response by constructor; `EigenpairResidual` measures a real block through `Ham_RealBlock` and THROWS without that face (the silent skip was a defect); the deck pre-flight no longer demands `forceComplex` (a stated true still forces complex, so the campaign/panel decks are unchanged).  Gates: `UTResponse` `ResponseRealTRIM.GPW_Si_k222_q211_Becke_RealBlocks_eqForceComplex` (χ₀ / χ / W relative 1.9e-11 / 5.8e-12 / 2.0e-11, ε 1e-9 = two SCFs' noise); TiO₂ k222/q222 χ₀, χ, U = forceComplex to every printed digit (U 4.09901 eV).  Remainder: the response-phase peak (8.81 vs 6.89 GB) -- OpenWork row "Route B" |
| **The two-run split: a real ground state hands its state to a complex response run** ✅ 2026-11-18 (lane H, 917b350fd; user ruling via the controller: "decide once based on k and q", priorities (1) the ground-state SCF stays real, (2) minimise time-averaged RAM, (3) one decision per run) | route A built complex siblings MID-RUN beside the real blocks (response-phase peak 8.81 vs 6.89 GB forceComplex), and its release phase was a build-real / add-complex / delete-real sequence the user rejected as fragile | **CLOSED.**  The setup decides the ansatz once (`RunOptions::Solid::responseQMeshes` -> `SolidSetup::realTRIMBlocks`, an `Ansatz` policy row; the four `!forceComplex` sites read it).  `deck::Run` splits a deck whose postSCF plans a linear response: run #1 (no response planned, real TRIM blocks) converges and is saved and DESTROYED; run #2 (the planned responses, every block complex) ADOPTS the state -- `SolidCalculation::Adopt`: PrepareRestart's checks, the iterator built with `SeedRole::Adopted` (nothing built from the seed), the saved C/ε installed, the occupations re-filled under the run's rule and checked against the saved f to 1e-8, then ONE Fock build: the response's reference gate (EigenpairResidual ≤ 1e-4) met in advance and reused.  A failed check falls back to a fresh Restart; `ResponseSplit` / `AdoptState` policy rows.  MEASURED before the ruling (TiO₂ k222, the real state restarted forced-complex): E first iterate and final equal to 12 digits, max|Im D| exactly 0, D to 1.8e-9.  After: TiO₂ GS + q=0 (RSS+swap, loaded box): hand-over 103 s, residual 1.5e-9 Ha, U 4.13205 eV = route A; run #1 peak 4.77 / avg 2.18 GB, run #2 peak 7.20 / avg 4.59 GB.  Gate `GPW_Si.Γ_U_LinearResponseAdoptsTheRealGroundState` (U = forceComplex to 2e-14 eV, run #2 0 SCF iterations, E = run #1's, residual 2.2e-10).  Also: a stated `state.save` path's directory is created by the deck (a missing one only WARNED after the SCF and lost a 26-min TiO₂ run; a direct `SaveState` call still warns -- the facade's own row).  Remainder: route B (OpenWork) |
| **A complex Fock build at a REAL (TRIM) D "differs by ~1e-8"** ✅ 2026-11-18 (lane H; user: "Sum order effects are usually down at the <1e-14 level") | the real -> complex TiO₂ restart opened [F,D] 1.18e-8 and took 9 iterations against a real -> real restart's 3.5e-13 and 3 | **NOT a Fock difference.**  At a fixed D the grid audit (reference forced complex, identical rasters) gives max\|ΔH_ij\| 2.0e-15 for XC and exactly 0 for every other term.  The 1e-8 was the restart CLASS: `blocks.real` was a WARM fingerprint entry, so the type change ran as a warm start (SeedRole::WorkingDensity: one extra undamped step from the saved D, a density-MIXED mixture at Δρ 7e-10, plus 5 Kerker-priming steps); a real -> real restart forced warm (kT x (1+1e-9)) reproduces the trace digit for digit.  FIXED by the user's ruling that the working type is representation, not physics: `blocks.real` is out of the fingerprint (erased from old files on read), a widening loads exact, a narrowing only at Im D = 0 to round-off (1e-12 x max\|D\|, was 1e-8).  TiO₂ real -> complex now EXACT RESUME, 3 iterations, first [F,D] 3.2e-13; gate `SolidState.RealnessCrossesBothWays` asserts exact both ways.  Recipe observation (no defect): on this TiO₂ deck the Kerker α = 1 phase grows a near-converged residual x2.2 per iteration until Pulay engages (the real ground state's own last iterations show it too).  Remainder: other representation-classed fingerprint entries (OpenWork row) |


## Molecular spin-resolved SAD seed (✅ 2026-11-17, lane B, merge f2dc8e54)

Landed with the user's OK on the mover table ("Yes approved."): 18 short movers (iterations only, plus the two 2-iteration `BoundedSCF` DegenerateFillPolicy energies, which are not anchors -- CleanCode D-BOUNDED-ANCHOR -- and WaterLDA_AuxiliaryFit -3e-10), 1 long (the Dunlap force `_Long`, 266 -> 285 summed iterations), panel 0.  Mover table: `side-session-notes/…/lane-b-spinsad-movers.md`.

The row as it stood:

| **Molecular spin-resolved SAD seed** | **DONE on lane-b (2026-11-17), awaiting the user's OK on the mover table** (`side-session-notes/…/lane-b-spinsad-movers.md`): de6f78936 `PolarizedNumericCD` plants each site's Hund spin pair, scaled to the run's stated moment (total density = the plain seed's); afa39d4ea regenerates H, Li, B, C, N, O, F polarized; gates `SADSeed.APolarizedRunPlantsItsHundPairsAtItsStatedMoment`, `M_DFT.OxygenTriplet{PP,LDA}_TheSpinResolvedSeedReachesTheCoreGuessState`.  On landing: move to `Records/OpenWork_History5.md`, leave a stub | the user's OK |

## All-electron cation configurations (✅ 2026-11-17, lane B, merge f2dc8e54)

0 movers.  One deviation from the approved design (controller accepted): past the valence the removal rule continues into the core in hydrogenic order instead of refusing, so the unstated highly charged ions of `A_SL_HF_ion` (Ca¹⁹⁺, Nd⁵⁹⁺, Rn⁸⁵⁺, Fm⁹⁹⁺) keep running.  Design note: `side-session-notes/…/lane-b-cation-configuration-DESIGN.md`.

The row as it stood:

| **All-electron ION seeds: an all-electron cation is solved in its ISOELECTRONIC NEUTRAL's configuration** (lane B 2026-11-13, remainder of the closed seed row; the user asked for "ions too", 2026-11-06) | `AtomCalculation` builds `Atom_EC(Ne)` from the electron count alone, so Fe⁺ (Z 26, 25 e) is solved as Mn's 3d⁵4s², where NIST's Fe⁺ is 3d⁶4s¹ (V⁺ 3d⁴, Co⁺ 3d⁸, ...: `doc/GSData/NIST-dftdata-tar.gz` dftdata/configurations lists every first cation H-U, and its LDA/LSD cation tables are the oracle).  So ion entries need a STATED configuration first.  The molecular IonicSAD reads a charge state when the library has it (`Seed.C`), else the neutral | **STEP 1 LANDED 01d978eb (2026-11-15):** `AtomCalcOptions::configuration` (NIST notation, refused under policy AtomConfiguration when it cannot run), `scfrun --config`; gate `A_DFT_ion`.  **STEP 2 LANDED fc3630e1 (2026-11-15):** the library holds NIST's 91 first cations (all within +1.84 mHa of NIST's cation tables) and the oxide decks' 11 higher cations (judged on PySCF, 0.3-0.7 mHa below it: its basis gap), 92 → 194 entries; NO anions (a free LDA anion is unbound, its own row); short + long + panel 0 moved (no gate reads an all-electron ion entry in an SCF).  Recipe and tables: `Records/OpenWork_History5.md`, "IONS (row 188" · **STEP 3 DONE on lane-b 0268581ef (2026-11-17), awaiting the user's OK with steps 1-2's READY (0 movers):** an UNSTATED all-electron cation takes NIST's first-cation configuration (q = +1, Z ≤ 92; `config` in `nist{LDA,LSD}cations.json`, imported by `scripts/import-nist-configurations`) or `CationByRemoval` (q ≥ +2 or Z > 92: valence beyond the noble-gas core first, then the core, highest n then highest l), Hund's high spin, the branch and multiplicity in the AtomConfiguration policy row; anions, neutrals, PP and Dirac atoms unchanged.  Remainder: an unstated DIRAC cation keeps the isoelectronic neutral (the sibling of the Dirac row below).  On landing: move to the record, leave a stub · `scripts/gen-ae-seeds` |

· **The GPW LONG local PP is rebuilt for every Hamiltonian build** ✅ 2026-11-17 (lane H) (lane H, 2026-11-12, found measuring M2 of `doc/Records/IntegralCacheOwnershipPlan.md`).  The ledger's `setup: local-PP LONG (custom G-ball)` bucket: NaF SR2 Γ (`decks/bench/NaF_SR2_Gamma_parity.json`) 12 × 0.55 s = 6.5 s for 4 GPW basis builds; Li q3 box 6 × 0.89 s = 5.3 s, 10 % of its 52 s setup.  Its cache key carries the grid, and each SCF stage's Hamiltonian plus each grid-audit reference (pilot x + 8, density ball x 2) is a new build.  The SHORT piece, keyed without the grid, is built once.  A RUN-SEQUENCE question, not a caching one: why 12 builds in a 4-stage run, and does an audit reference need the long PP at all | next: list the 12 builds (which stage or audit asked, at which grid), then decide whether an audit reference can reuse its stage's V_long or skip it · `src/Calculation/Imp/SolidCalculation.C` (stages, grid audit), `GPW_Evaluator.C` `MakeLocalPPLong` |  **LISTED 2026-11-17 (lane H; a temporary stderr probe in `MakeLocalPPLong`, reverted; NaF SR2 Γ bench deck, 12 × 1.0 s = 12.2 s of a ~300 s run):** the run is 4 pilot rounds, and each round builds V_long THREE times -- the round's SCF stage, then the grid audit's two references (pilot x + 8, density ball × 2).  V_long ladders (level cutoffs; top FFT grid): round 0 stage 80/20/5/1.25 + 160/255.8 (45³), x + 8 same cutoffs (72³), ball × 2 160/40/10/2.5 + 320 (50³); rounds 1-3 stage 160/40/10/2.5 + 320 (60³, 64³, 72³), x + 8 same (80³, 90³, 90³), ball × 2 320/80/20/5 + 640 (72³ each).  Every build sits on a different raster than its predecessor's (the pilot raises x each round), so no stage can hand its V_long to the next.  DECISION: no reuse.  The two references must build their OWN V_long: the audit's V_long row (delivered 3e-11 .. 4e-8 here) measures exactly the difference a reused matrix would hide, so reuse would blind the gate.  The only legal memo is the lazy-cache rule's: the matrix is a pure function of (structure, shells, k, ladder), keyed by EVERY level's N and cutoff; at most the late-round x + 8 / ball × 2 repeats could hit (top grids match, lower levels unverified), ≤ 3 s of 300 s -- not worth a key.  If V_long setup ever matters, the lever is its per-call cost (1.0 s for 28 functions at Γ), not the call count.
## Retire the schema-1 deck translator (✅ 2026-11-18, lane S)

The row as it stood:

| **Retire the schema-1 deck translator** (controller, 2026-11-17, from V-FACADE-PARITY P0) | P0 moved the structure-neutral options out of `solid` (deck schema 2) and kept ONE transitional reader, `ToSchema2` (`src/Calculation/Imp/Deck.C`), that reads a schema-1 key at its old place with its old meaning, so the GUI's schema-1 writer kept running.  The user ruled the same day that keys may simply move ("removing keys is fine as long as we update all our decks accordingly") | TRIGGER: lane G's schema-2 writer lands (`qviz/backends/solid2_deck.py`, `setup_panel.py`).  Then one commit: an old place is REFUSED naming its new home, the `schema` stamp and the meaning-follows-place layer go, the in-code schema-1 test decks (MnO.C, Li.C, `src/Calculation/tests/Deck.C`) are respelled · `src/Calculation/Imp/Deck.C` |

**Done.**  `ToSchema2` and its meaning-follows-place table are gone.  `RequireSchema2` (`src/Calculation/Imp/Deck.C`) REFUSES a deck stamped
`"schema": 1` and every key at its schema-1 place under `solid` (Nelec, charge, multiplicity, pp, species, model, seed, ortho, orthoTol,
imposeSymmetry, siteSpins -> spins, accelerator, label, saveStateTo, xcMesh -> xc.mesh), naming its home and doc/InputDeck.md §3 (which now
holds the respelling table; a schema-1 `solid.multiplicity >= 1` is respelled with `"spin": "Polarized"`).  `"schema": 2` is still accepted,
absent reads as 2, any other value is refused.  The in-code decks (GPW Li.C, LiF.C, MnO.C, Si.C, `src/Calculation/tests/Deck.C`) and the
`scripts/log2deck.py` writer are respelled; the GUI's writer was already schema 2 (qchem-GUI c38d196).

Landing: short 1735 / long 19, 0 movers vs main-2c09f492; RelChecked RC=0; all 67 tracked repo decks pass `rundeck --check`.  Corpus gate
(banked run-dir records + historical repo deck copies): 214 entries that resolved before now stop, EVERY one refused as schema 1 (67 banked
`.rNNN.json` records in ~/Code/qchem6-runs: NiO 29, Si 13, MnO 4, F2 4, MnO_box16 crawl/otstudy 14, Li 3; and 147 copies of repo decks from
git history), acceptable under the user's 2026-11-17 ruling.  Left over: `log2deck.py` drafts still fail at the retired `scf.minDeltaRho`
(OpenWork row "log2deck writes a deck rundeck refuses").


## ✅ The radial atom's Dunlap fit metric is near-singular (closed, no behaviour change; lane B, 2026-11-17)

Measured locally (an env switch in `EFit_IBS::MakeInvRepulsion`, reverted) on `A_DFT_heavy` SL/SG × Xe/U, A_DFT_atom SG_U/SL_U, `A_DFT_U.Libxc/Z36`, `Cation/*`:

| floor | SL_Xe E−E_NIST | SG_Xe | SL_U | SG_U | note |
|---|---|---|---|---|---|
| eig 1e-12 (kept) | +0.2417 mHa | +3.8667 | +1.8107 | +3.8006 | Poisson − Dunlap −2.7e-6 … −5.2e-6 Ha |
| eig 1e-13 / 1e-14 | +0.240 / +0.233 | +3.8667 | – | +3.8006 | SL_Xe SCF stalls at the cap ([F,D] 3e-4) |
| eig 1e-10 | +0.139 | +3.867 | +0.383 | +3.773 | SL_U route gap 1.4 mHa |
| eig 1e-8 | −19.3 | +3.18 | −567 | −160 | |
| pivoted-Cholesky pruning 1e-8 | −58.4 | +1.03 | −1182 | −80.4 | |
| pivoted-Cholesky pruning 1e-10 … 1e-14 | blow-ups 1e4 … 1e18 Ha | | | | kept block ~40 of 2022 functions, still cond 1e13 |

Dunlap's robust Hartree 2⟨ρ|f⟩ − ⟨f|f⟩ is a lower bound on J: every mode lost lowers E.  No behaviour change; the bracket is recorded at `kMetricRelTol` (e718c4d8e).

The row as it stood:

| **The radial atom's Dunlap fit metric is near-singular, even on its own rung-0 fit** (lane B 2026-11-14) | the s-block-×2 fit's Coulomb metric (k|l) has modes below 1e-12 × its largest: Gaussian High drops 4-9 of 36-46, Slater High 1 of 21-22 (Au, Rn, U); the densified ladder rungs far more (U rung 4: 472 of 510).  The inverse is now an eigen-truncated pseudo-inverse that REPORTS each truncation (`coulombMetricModesDropped`, `coulombMetricFloor`); before 2026-11-14 it was a plain `inv` of the singular metric | decide whether the fit set should be pruned to a well-conditioned one (pivoted Cholesky, pin 21) instead of truncating the inverse; measure the energy either way · `src/BasisSet/Radial/IrrepBasisSet.C` |

## ✅ The atom pilot's re-convergence starts warm: policy AtomPilotWarmStart (lane B, 2026-11-17/18, d4d7be04e on lane-b)
**The question** (the user, via the controller): the pilot's re-convergences start from the previous grid's converged density, so they should be short. Usually that means an accelerator-ladder problem, or ρ mixing that is too aggressive. It was measured per round before anything was proposed.

**Measured** (an experiment switch in `PilotGrids`, since reverted). Each cell is the number of iterations per re-convergence. FD₁ is [F,D] at the carried D. E₁ − E_f is the first iterate against the re-converged energy.

| atom (test) | run's start relax | FD₁ | E₁ − E_f | cold start (DIIS) | GDM / Ladder on GDM | relax ≤ 0.3 | start at 1.0 |
|---|---|---|---|---|---|---|---|
| Xe SL (A_DFT_heavy) | 0.1 | 2.4e-3 | −4.4e-8 | 15 | 28 | 11 | 7 |
| Xe SG | 0.1 | 2.1e-3 | −2.3e-9 | 21 | 9 | 20 | 5 |
| U SL | 0.1 | 2.1e-2 | −3.4e-5 | 10 | 14 | 10 | 7 |
| U SG | 0.1 | 3.0e-3 | −8.2e-10 | 14 | 17 | 17 | 6 |
| Fe⁺ SL / SG | 0.1 | 2.8e-5 / 1.3e-4 | ~3e-10 | 6 / 6 | 7 / 7 (declines: open shell) | 6 / 6 | 4 / 6 |
| V⁺ SG | 0.1 | 7.1e-5 | −2e-10 | 6 | 8 (declines) | 6 | 7 |
| Co⁺ SL / SG | 0.1 | 3.3e-5 / 1.4e-4 | ~3e-10 | 6 / 6 | 7 / 7 (declines) | 6 / 6 | 5 / 7 |
| Kr Slater (A_DFT_U) | 0.5 | 3.4e-5 | −2.7e-10 | 6 | 11 | 6 | 6 |
| Kr Gaussian | 0.5 | 7.2e-4 | +3.3e-10 | 3 | 3 | 3 | 3 |
| Gd q18 PP (A_PP) | 1.0 | 1.8e-4 | +1.7e-10 | 6 | 12 (declines) | 7 | 6 |
| Mn q7 PP (AtomPilot) | 1.0 | 6.0e-5 | +4e-11 | 4 | refused: GDM on the Auxiliary Vxc fit at xc.rho exact (pin 32) | 2 | 4 |

The final energies of every variant agree to within 6e-10 Ha.

**Reading:**
- The carried D is at the answer in ENERGY.
- It is not a resume in [F,D]: a raised grid changes H, so [F,D] starts 3e-5 to 2e-2 against a 1e-6 gate.
- The cost was the cold-start DAMPING, not the accelerator. The mixer restarted at the run's `StartingRelaxRo` (0.1 for A_DFT, a far-from-seed recipe).
- GDM was slower in 7 of 9 closed-shell rounds. It declines every open shell and is refused on the auxiliary-fit PP atom.
- CLAUDE.md's "restarts use GDM" was measured on an EXACT resume (NaF, [F,D] ~4e-8), which is a different case.

**Ruling** (the user, 2026-11-17): "I agree with your proposal. The Claude 'rules' are really just discovered best practices for certain solids. ..."
- A pilot re-convergence starts its linear step at the run's relax ceiling, with the accelerator unchanged.
- It is policy row `AtomPilotWarmStart` (`AtomCalculation::PilotWarmStart`). Its doc comment records where it was measured, as a scoped best practice.

**Gate:** `A_DFT_pilot.SG_Xe_TheReconvergenceStartsAtTheAnswer`. It requires the first iterate within 1e-8, at most 6 iterations, and the policy row filed. Measured: 5 iterations, 2.1e-9.

**Landing sweep** (lane-b, vs the row 3 sweep, tol 1e-10):
- **Short:** 21 of 1702 moved, all piloted atoms (A_DFT_atom, A_DFT_heavy, A_DFT_ion). Iterations only, 851 → 730 summed, |dE| ≤ 6.0e-10.
- **Long:** 0 of 18. **Panel:** 0 of 27.
- **RelChecked:** clean.

## ✅ Nd⁵⁹⁺ [F,D] gate sits on the cond(S) = 1e15 floor (lane B, 2026-11-18)

`A/A_SL_HF_ion.A/60` (gtest `A/A_SL_HF_ion.A/2`): a one-electron ion in a 40-function even-tempered Slater basis, cond(S) = 1.1e15.  The
row's next action was TRIM FIRST.  Measured on all five Z (1, 20, 60, 86, 100), gate unchanged (MinFD = Z·1e-5, NMaxIter 20):

| ortho | Nd⁵⁹⁺ functions kept | [F,D] | E - (-Z²/2) | all five Z |
|---|---|---|---|---|
| plain `Cholesky` (as it was) | 40 | 7e-4 .. 4e-3 every iteration, never under 6e-4 | -1.8e-8 Ha | Z = 60 hits the cap |
| `Auto` (the atom's default: the canonical trim) | 27 (13 modes below its 1e-8 floor, "no clean gap") | 9.6e-6 at iteration 1 | +4.0e-6 Ha (2.2e-9 relative) | all CONVERGE, all FAIL the 4e-12 exactness check (0.9..2.4e-9) |
| `CholeskyPivoted`, default floor | 40 (min kept pivot 1.1e-13) | 1.15e-4 at iteration 1 | 0 to 1e-12 | all PASS |

So the [F,D] floor was not the near-null modes themselves but UNPIVOTED Cholesky's rounding on them: pivoting orders the factor by the
residual diagonal and the same full basis factors stably.  Trimming also meets the gate, but it takes part of the exact span with it,
which is what this test exists to check (its comment: keep the wide basis whole).  So the test states `.ortho=CholeskyPivoted`; no gate
moved and no rescale was needed (the F-scale ruling the row held in reserve was not asked for).  Off `QCHEM_KNOWN_RED`.

Not done here (no row: no defect measured): the solid's default is still plain Cholesky (`SolidOptions`); a solid whose [F,D] stalls
on a cond(S) ~ 1e15 basis should try pivoted Cholesky before suspecting the SCF.

Original row:

| **Nd⁵⁹⁺ [F,D] gate sits on the cond(S) = 1e15 floor** (lane S, 2026-11-09, exposed by E[D_out]) | `A/A_SL_HF_ion.A/60` (gtest `A/A_SL_HF_ion.A/2`, one electron, Slater basis): E is exact (-Z²/2) to 1e-11 from iteration 1, but [F,D] scatters 6e-4..5e-3 every iteration on main and after, on a basis whose `[basis trim]` reports cond(S) = 1.1e15 with 18 AOs that would drop.  The gate MinFD = Z·1e-5 = 6e-4 sits on that floor: main crossed it by luck at iteration 14; E[D_out] rounds the (algebraically identical) retraction differently and it never does within NMaxIter 20.  **On `QCHEM_KNOWN_RED`** (a4afb9989); gate NOT loosened | **TRIM FIRST** (CLAUDE.md: "we have lost a lot of time on this"): run it with `basis.autoTrim` (the atom path's ortho tolerance) and see whether [F,D] then meets Z·1e-5; only if trimming is not enough, rescale the gate to F's Z² scale (a ruling, not a loosening by hand) · record: this row |

## ✅ basis.elements: the shells per element, filed by the reader as it builds (molecules; lane B, 2026-11-18, feb612774)

The GUI's Basis tab ("3s 2p 1d" per element, `qviz/basisinfo.py` `element_rows`) parsed the `.bsd` itself, a second reader of the basis
data.  `ReadShells` (`src/BasisSet/Gaussian/Point/Imp/Reader.C`), the one shell loop the three Gaussian readers share, now files one
`basis.elements` row per element while it reads: `{element, Z, atoms, shells, nFunctions}`.
- `shells` counts the contracted shells as read, after the duplicate drop.  An SP shell counts once as s and once as p.
- `nFunctions` is per atom, under the basis's angular kind: 2l+1 spherical, (l+1)(l+2)/2 Cartesian.
- It is silent unless a "basis" section is open (the caller sets the context).  So a fit basis, built under "hamiltonian", files nothing.

Gates:
- `Gaussian94Reader.AnOrbitalBuildFilesItsShellsPerElement`: Cartesian and spherical, invariants over every row; the rows sum to the basis.
- `M_Calculation.BasisReportSchema`: symmetry-imposed water, through the SALC route; one row per element, the sum is `basis.nFunctions`.

REMAINDER (open row): a solid builds its basis outside a "basis" scope (`SolidSetup`'s `GaussianBasisRecipe::Make`), so it files none.

Original row:

| **The basis report has nFunctions per irrep but no shells per element** (S; 2026-11-02) | the GUI's Basis tab '3s 2p 1d' table reads the `.bsd` file itself -- a second reader of the basis data | the basis builder writes a per-element shells row into the `basis` section as it builds (caller sets context, callee writes one level in; CLAUDE.md 'THE RUN REPORT') · lane G's audit |

## ✅ The exact-resume Pulay policy moved out of the SCF library (lane S, 2026-11-19, c9521438b)

`tSCFIterator::Iterate` set pulayStart to 0 on the first Iterate of an iterator seeded `SeedRole::ExactResume` (beta-MnO2 A1AFM r015:
23 iterations with pulayStart 5, 4 with 0) and printed it as a `[handoff]` line.  A policy inside a library, so it moved to the policy
layer (CLAUDE.md), where it reports itself:
- `tCalculation::ExactResumeMixing(params, resolved)` (the base of every facade) holds the rule, its `[<tag> policy] ExactResumePulay`
  line plus `policy` row, and the first-stage bit.  `SeededIterator(exact)` sets the bit at EVERY iterator construction in each kind, so
  it always describes the iterator the kind holds: a stage 0 rebuilt from the seed, or a conditioning restart, is not a resume.  The
  trigger is the EXACT flag, not `SCFStageKind::Restored` (which also covers a WARM restart and the raster pilot's re-convergence).
- Each kind calls it on ONE line at its Iterate site.  Not one call in `ConvergeStage`: the rule needs the params AS ITERATED and
  RESOLVED; each kind transforms them inside `RunStage` (the solid's recipe knobs and restored step, every kind's degenerate-level fill),
  and only the kind's iterator resolves `Mixing::Auto`.  Applied earlier, Auto's resolution would write start 5 back.
- A stated start is still overridden (bit-identical); the policy row says so.  Whether it should be is an open USER question (OpenWork §3).
- Gate: `SolidState` field-mixer exact resume now looks for the `[policy]` line.

Original row:

| **The exact-resume "pulayStart -> 0" policy lives in the SCF library** (S; lane A 2026-11-12, found building B5) | `src/SCFIterator/Imp/SCFIterator.C` (~408) drops PulayStart to 0 on an exact resume ("priming is for a start far from the fixed point").  A policy, so by CLAUDE.md it belongs in the policy layer (`qchem.SCFRecipe`, B5), where it would print under `[policy]` | move it into the recipe's RESTORED column, bit-identical (0 anchors moved) · `doc/SCFRobustnessPlan.md` R4.1 |
## ✅ Star-average remainders (a), (c), (d) (lane S, 2026-11-18)

From the live row "Star-average remainders"; (b) stays there.  (d) the raster `StarField` averages on any grid the op leaves invariant (`RasterVoxelMap`, integer W·N_a/N_b) and THROWS on any other (no user chooses the grid: a broken invariant, controller ruling; unreachable today, `AutoGrid` is always cubic).  (a) the T1 {G} fold and the grid report ask `CrystalImposition::densityGroup` (`StarGroup::EvaluateOnGStars`, `CountGStars`); `directDensity` is read only by the stream fold, now its own row.  (c) CLOSED AS STALE: `FoldedMesh::Symmetrize` runs a precomputed `Fold`, and its ops never leave `CrystalImposition::MakeXCMesh`  The stream fold's op list got its own row ("The stream fold's ops list"), and the requests `StarGroup` gained are listed in the `Group`-face row as an input to its design review.  Landing: 0 movers (see the READY to the controller; (d) alone: short 1747/0, long 19/0, decks 67/67, RelChecked rc 0).

# Tracker sweep 2026-11-19 (lane A, from the controller's audit): rows closed or shrunk in `doc/OpenWork.md`, verbatim

## ✅ `CalcOptions`'s default basis `"sto-3g"` is not a registered basis (closed 2026-11-19, tracker sweep)

From the live row; with its duplicate "The molecular facade's default basis cannot build" (§3 bullet, below): an unstated basis is refused at Resolve, naming the registered bases (dabf1441e, 2026-11-07; `RunOptions.C` NO DEFAULT)

Original row:

| **`CalcOptions`'s default basis `"sto-3g"` is not a registered basis** (lane B, 2026-10-30) | `qchem::Calculation(st)` with default options throws `Gaussian::Factory: unknown basis "sto-3g"` (valid: dzvp, dzvp2, orb, orb1, sipp, ..., tzvp, valence_*); every test states its basis, so nothing caught it (found writing `MoleculeSession` UTs) | user's call: register an STO-3G file, or default to one that exists (`dzvp`); then a UT that a default-options `Calculation` on H₂O converges · `src/Calculation/MoleculeSetup.C` |

## ✅ The molecular facade's default basis cannot build (closed 2026-11-19, tracker sweep)

From the live row; duplicate of "`CalcOptions`'s default basis `"sto-3g"` is not a registered basis", closed with it (dabf1441e)

Original row:

· **The molecular facade's default basis cannot build** (lane G 2026-11-07).  `CalcOptions::basis` defaults to `"sto-3g"`, and there is no `sto-3g.bsd`: `Gaussian::Factory` throws "unknown basis".  Resolve-only tests pass because they never build a basis.  "No tokens" is supposed to be what a user gets (CLAUDE.md test grammar), so the default must name a basis that exists, or there is no default and the deck must state one (a refuse policy row).  Next action: decide which; a facade unit test that BUILDS with every default.

## ✅ The atom facade has no setup, so no `Admit` door: its refusals throw from the constructor (closed 2026-11-19, tracker sweep)

From the live row; P1 948d82334 built `AtomSetup::Admit`

Original row:

| **The atom facade has no setup, so no `Admit` door: its refusals throw from the constructor** (lane B 2026-11-14, found closing the row above) | `AtomCalculation(Z, charge, opts, params)` decides and converges in its constructor; a refused choice (δ Hartree `AtomHartreeRoute`, a gradient consumer under GDM) throws `policy::Refused` from there, where the solid and molecular facades now return a `SetupRefusal` at `Admit`.  scfrun's atom path and the GUI's atom runs reach it | split an `AtomSetup` (the decisions: grids, Hartree route, accelerator) from the atom facade with the same `Admit` / `Resolve` pair, so the three facades stay at parity · `src/Calculation/Imp/AtomCalculation.C` |

## ✅ After the atom pilot re-converges, the atom's `iters=` line counts only the last SCF (closed 2026-11-19, tracker sweep)

From the live row; landed on main as 00dcde5b0; the molecule twin is the next row, still open

Original row:

| **After the atom pilot re-converges, the atom's `iters=` line counts only the last SCF** (lane B 2026-11-14) | **DONE on lane-b (2026-11-17), 00dcde5b0, awaiting the controller's bank**: `PilotGrids` returns its re-convergence iterations, `Converge` keeps the run's total (`IterationCount()`, the StateSummary, the result row), the report files `pilotIterations` and prints `iters=N (pilot P)`; gate `AtomPilot.TheIterationCountIsTheRunsTotalAndThePilotsShareIsFiled`.  Movers vs main-a87a7cf4: 32 short + 1 long, iterations only, each now equal to its trace-row count | move to history on landing |

## ✅ A cache for basis values on a grid (closed 2026-11-19, tracker sweep)

From the live row; P1+P3 8c20acca0, P2 32874db40, landed as 6a7f1d76 (75bc646e6)

Original row:

| **A cache for basis values on a grid** (user 2026-11-14, on S3c: "Unlike (expensive) integral tables, we don't have a framework for caching anything.op(grid of r's).  Maybe we should?") | **SURVEYED 2026-11-15 (lane H; design note `side-session-notes/.../laneH-BasisOnGrid-survey.md`, controller rulings the same day).**  Only ONE orbital χ table exists: the δ fit's Φ (`DeltaFit_IBS::itsPhi`, keyed by the block's InstanceToken since S3c, reported as `cache.deltaPhiBytes`; 2.87 GB on TiO₂, the §4 screened-Φ row).  Every other holder is a VIEW over it or over another basis table, plus small weight vectors; the GPW raster route stores no χ and re-collocates by design (its 4 GB value cache was deleted).  Ruled: Φ stays on the δ fit (the user's 2026-11-14 wording).  P1 (8 views re-keyed from the block's `sym_t` to its InstanceToken, the latent collision, unreachable in production) + P3 (one shared weight vector per fitter; PW columns counted in `BasisCache::BytesOf`) = lane H READY, gate `UTChargeDensity` `FitterBlockKeys.*` | **P0 RULED (user 2026-11-15, verbatim): "Regarding the grid cache. I am not sure when is the right time. Hopfully we can wait until the grid usage code settles."  So NO general op(grid) caching framework now; trigger to revisit: the grid usage code settles, or a second consumer needs the same (block, grid) values.**  P2 (lane H READY after P1+P3): a molecular δ/multipole Hartree run builds a SECOND δ fit on the identical mesh beside Vxc's (Hamiltonians.C, when `coulomb.nRadial == 0`), so every block's Φ is held twice; the factory shares one quadrature and one δ fit, gated by `deltaPhiBytes` both-terms = Vxc-only and anchordiff 0 moved · lane H |

## ✅ The Hartree and XC δ bases each build their own Φ table (closed 2026-11-19, tracker sweep)

From the live row; duplicate of the basis-on-grid row's P2, landed as 32874db40 (one δ fit per molecular Hamiltonian)

Original row:

| **The Hartree and XC δ bases each build their own Φ table** (lane S 2026-11-06) | on `CoulombFit::Delta` the two terms hold the same mesh and the same orbitals, but each `DeltaFit_IBS` collocates separately: twice the table RAM, twice the build.  Numbers are unaffected | share one collocation between the two terms, in the shape of the exch/corr sharing (`project_densitysampler_rename` in memory; measure first on TeF₆) · `src/Hamiltonian/Internal/Imp/Hamiltonians.C` |

## ✅ The Gaussian94 reader silently lost a file's FIRST element block (closed 2026-11-19, tracker sweep)

From the live row; FIXED by lane G 2026-11-10, 907186d20 / de9afa435

Original row:

| **The Gaussian94 reader silently lost a file's FIRST element block** (lane G 2026-11-10, found by `Deck.EveryShippedDeckVets` on the inlined Mn+O subset of `decks/panel/MnO2_control.bsd`) | `Gaussian94Reader::TopOfFile` stopped at the first "!" TOKEN anywhere, skipped two lines, and `FindAtom` then skipped to the next "****" when what stood there was not a header: a preamble that opens with its own "!" lines cost the file its first block, with no message.  SURVEY (every .bsd in BasisSetData/, decks/, IntegrationTests/): `decks/panel/MnO2_control.bsd` and `MnO2_p5f3_dD.bsd` lost F (their six MnO2_beta panel decks use Mn, O: NO number moved); `BasisSetData/demon_coul.bsd` is an HTML page ("<pre>!", "<p>BASIS=") no element of which could ever be read (unused, but listed by `BasisNames()`); every other file read every block.  **FIXED by lane G (2026-11-10):** the body starts after the BASIS= line (else the historical "!"+title layout), headers are found line by line, and a file with neither is refused by name; gates `Gaussian94Reader.APreambleThatOpensWithBangLinesLosesNoBlock`, `.TheHistoricalBangTitleLayoutStillReads`, `.AFileWithNoLocatableBodyIsRefusedByName`, `.EveryShippedFileReadsEveryBlockItHolds` | demon_coul.bsd (a saved HTML page, not a basis, used by nothing) DELETED on the user's ruling 2026-11-10 ("If we don't need it we can remove it"); `EveryShippedFileReadsEveryBlockItHolds` now covers every BasisNames() file with no exception.  CLOSED · `src/BasisSet/Gaussian/Point/Readers/Imp/Gaussian94.C` |

## ✅ No way to bring a crystal structure into the GUI (closed 2026-11-19, tracker sweep)

From the live row; BUILT by lane G 2026-11-09, 6feedb0e5 `qchem.CrystalFiles` + the GUI import/export and picker; any GUI remainder is lane G's

Original row:

| **No way to bring a crystal structure into the GUI** (user 2026-11-09) | the File menu imports a molecule (.xyz) only; a crystal reaches the GUI only through the agent (`lookup_structure` over the 32 entries of `src/Structure/Data/materials.json`, or a rocksalt / diamond / fcc prototype).  There is no materials picker in Setup and no reader for any crystal file format (CIF, POSCAR, extended xyz) in the library or the GUI | **DESIGN RULED (user 2026-11-09):** `materials.json` is the INTERNAL format; CIF, POSCAR and extended xyz are IMPORTS and EXPORTS only.  (1) A reader is a TRANSLATOR: it emits one `materials.json` entry (Å → bohr; CIF asymmetric unit symmetry-expanded) and `Materials::Inline` builds the cell through the one parser, so an imported structure IS an entry.  The entry schema must stay a superset of what the three formats carry for an ORDERED crystal; what it cannot represent is REFUSED by name, never dropped silently (CIF partial site occupancy / disorder; ADPs are ignored as irrelevant).  (2) The shipped file stays CURATED (its lattice constants anchor tests); imports go to a PER-USER library `~/.solid2/materials.json` (same schema), and a workspace may add its own on top; a user entry may not reuse a shipped name; promoting a material into the shipped file is a deliberate commit.  (3) Every imported entry records provenance (source file, database id / DOI, date) beside `comment`.  (4) CIF's stated space group is kept as provenance and CHECKED against the library's own detection (warn on mismatch); the first version stores `vectors_bohr` (Bravais recognition later); site spins are stated in the GUI after import.  (5) Export writes an entry as POSCAR / CIF / extended xyz for the oracles.  Order: extended xyz + POSCAR readers, CIF reader, per-user library, then the GUI (lane G: File → Import crystal, a picker over shipped + user materials)  **WHO RESOLVES ~ (controller ruling 2026-11-09):** the C++ library reads NO environment (the getenv audit: a user library CAN move a number through a deck that names it): callers pass the user / workspace library PATHS (`StructureData::CellEntries(layers)`, `SaveMaterial(into, ...)`), the GUI resolves `~/.solid2/materials.json` in Python, and a DECK NEVER NAMES a user material -- it inlines the entry with its provenance (a deck naming an unknown structure is refused, saying so); shipped names work as before.  BUILT by lane G (2026-11-09): `qchem.CrystalFiles` (readers + writers, COD/ASE-checked), the explicit-path layers, `qchem_py.materials`, GUI File → Import / Export crystal, Setup's Material picker + Site spins + Save to my materials · `src/Calculation/Materials.C`, `src/Structure/Data/materials.json`, qchem-GUI `app_desktop.py` |

## ✅ A deck inlines a non-shipped basis, with its attribution (closed 2026-11-19, tracker sweep)

From the live row; 64917e42f `basis.inline`

Original row:

| **A deck inlines a non-shipped basis, with its attribution** (RULED by the user 2026-11-10: *"Should decks also carry a downloaded basis inline? that seems like the safe option. It should also carry the attribution. In general the more self contained the decks are the better."*  Also: *"The shipped ones are really just our testing basis sets. They are unlikely to satisfy most user demands."* -- downloaded bases are the main user path) | `CalcOptions::basisFile` / the deck's `basis.file` name a PATH (a GUI download lives under `~/.solid2/bases/`), so a deck naming one is not portable | **BUILT by lane G (2026-11-10):** `basis.inline` (the BasisSetData text, its preamble the attribution); `Resolve` turns a non-shipped `basis.file` into it, keeping only the material's elements (`SubsetBasis`), so the revision record runs without the file; a run builds from a content-addressed cache file.  As ruled: a deck that uses a non-shipped basis INLINES it -- only the elements the deck uses -- with its attribution (the Exchange name + version, the reference / DOI, the download date: the importer's preamble provenance); the checksum fingerprint applies to the inlined text; a deck never depends on a per-user `~/.solid2` lookup to run (the materials precedent) · `src/Calculation/Deck.C` (`basis.file`), `CalcOptions::basisFile` |

## ✅ The multipole Vxc fit has no Pρ cell: `xc.rho fit` with `VxcFit::Multipole` throws `logic_error` ("not realized yet") (closed 2026-11-19, tracker sweep)

From the live row; superseded by pin 28: 2a992c0da retired the ρ axis (`XCRhoPolicy.C`)

Original row:

· **The multipole Vxc fit has no Pρ cell: `xc.rho fit` with `VxcFit::Multipole` throws `logic_error` ("not realized yet")** (lane S 2026-11-10, V-XC-ONE-TERM step 3).  The ρ axis is realized for A1 (`OverlapProjectedDensitySampler`) and δ (exact); the multipole fit's projection is a different metric (its moments).  Next action: realize it as a projected-sampler strategy over the multipole fit's own forward/adjoint, gated by the FD H = dE/dD test `VxcProductSpace.TheA1ProjectedCellsMatrixIsItsEnergysDerivative` extended to it; until then the throw becomes an Outcome refusal by name · `src/Hamiltonian/Internal/Imp/Hamiltonians.C` (`MolecularVxcTerm`), `src/ChargeDensity/Internal/Imp/DensitySampler_OverlapProjected.C`

## ✅ GUI: browse and download a basis from the Basis Set Exchange (closed 2026-11-19, tracker sweep)

From the live row; BUILT by lane G 2026-11-10 (8ca925212); the per-element ECP admission stays live

Original row:

| **GUI: browse and download a basis from the Basis Set Exchange** (user 2026-11-05; future enhancement; heavy atoms wanted anyway) | feasible: the Exchange has a public REST API (`/api/metadata/`, 776 sets, `/api/basis/<name>/format/gaussian94/?elements=...`, `/api/references/...`) and serves one format we nearly read already, since `.bsd` is Gaussian94 layout | one `gaussian94` importer in the lib (element case, the `BASIS=` header) and a GUI picker filtered by the structure's elements, role orbital.  Save the set locally with its version and citations, so a run stays reproducible offline; refuse ECP sets until there is an ECP route; say so when no Coulomb fit set covers an element.  The GUI side is lane G's.  **BUILT by lane G (2026-11-10):** `qchem.BasisSet.Gaussian.Point.Readers.Gaussian94Import` (D exponents, element case, the `!`/BASIS= header, SP shells split exactly; ECP, scaled shells, labels past I refused by name; provenance in the preamble); `CalcOptions::basisFile` (controller ruling: the molecular twin of the solid `file`; the report states path + checksum, a saved state refuses another checksum); GUI Basis ▸ Basis Set Exchange (`qviz.bse`: each download in its own directory, translated by the lib, saved with version and citations under `~/.solid2/bases/`).  REMAINDER: a set with ECPs only for elements the structure lacks (def2-SVP on water) is refused whole -- per-element ECP detection would admit it · `BasisSetData/`, qchem-GUI |

## ✅ Save / restart for the GUI: the binding and the deck keys (closed 2026-11-19, tracker sweep)

From the live row; the binding is BUILT (74cf67efc); the molecular deck keys moved to the row "Deck: Run / Vet / View for a molecule or an atom"

Original row:

| **Save / restart for the GUI: the binding and the deck keys** (lane A, 2026-11-09, from V-FACADE-STATE) | every facade now saves and restarts (`Calculation::SaveState` / `JudgeState` / `RestartedFrom`, `MoleculeCalculation::Restart` / `PrepareRestart`, `AtomCalculation::Restart`), but the binding does not expose them and a molecular deck has no `state.save` / `state.restartFrom` | lane G: bind save, restart and the judgement (`JudgeState` = refusal or warm list, `RestartedFrom` = exact / warm / displacement / electrons) and show them in the GUI; the h5py reader sees format `qchem-state 2.0` with root `kind` and per-block `irrep` + `S`.  The molecular deck keys wait for V-FACADE-OPTS · `src/Calculation/Calculation.C`, `src/Calculation/SCFState.C` |

## ✅ The GUI's Build -> Run trigger for molecules and atoms (remainder of "a molecule has no build-only step", ✅ 2026-11-02 lane B → `Records/OpenWork_History5.md`) (closed 2026-11-19, tracker sweep)

From the live row; the molecule half is BOUND (fae1d72fc); the atom half stays

Original row:

| **The GUI's Build -> Run trigger for molecules and atoms (remainder of "a molecule has no build-only step", ✅ 2026-11-02 lane B → `Records/OpenWork_History5.md`)** (S) | `Calculation::Prepare(setup, observer)` / `AtomCalculation::Prepare(Z, charge, opts, acc, observer)` build the whole graph in their own report run "<ID> build" (basis.perIrrep, grids.xcQuadrature / ppQuadrature / auxiliaryFit) with no SCF; the first `Converge` reuses it | lane G: delete `qcb_basis_info`, read basis.perIrrep from the build run, bind the Build -> Run trigger · `src/Calculation/Calculation.C` |

## ✅ `state.save` into a missing directory silently does not save, and the run reads CONVERGED (closed 2026-11-19, tracker sweep)

From the live row; the DECK case is fixed (917b350fd: `deck::Run` creates the save directory, `Imp/Deck.C`); the library-level `Checkpoint` stays

Original row:

| **`state.save` into a missing directory silently does not save, and the run reads CONVERGED** (lane H, 2026-11-18) | the save only WARNS after the SCF ("state NOT saved ... cannot create the file"); a deck that asked for a state finishes green without it.  Cost one 26-min TiO₂ run | create the directory, or refuse at vet / pre-flight before the SCF starts; a requested save that cannot happen must not read green · `src/Calculation/SCFState.C`, `CLIapps/rundeck` |

## ✅ Enzyme non-optional, then the energy path's hand derivatives move to Enzyme (closed 2026-11-19, tracker sweep)

From the live row; Enzyme REQUIRED (lane B 4c65d826); both hand-derivative families moved; next action "none on the energy path"

Original row:

· **Enzyme non-optional, then the energy path's hand derivatives move to Enzyme** (user ruling 2026-11-08; GeometryOptimizationPlan, the AD
  verdict).  **RULED 2026-11-09 (user, on the audit's 5 of ~30): Enzyme is REQUIRED** -- *"Seems like a small burden for a lot of
  functionality."*  Work in this order: (1) configure FAILS, with a clear message, when the plugin is missing (no OFF build); every tree
  (Release, RelChecked, the lane trees, the GUI's) gets configured with it -- **DONE (lane B 4c65d826)**: root `CMakeLists.txt` finds
  `~/Code/Enzyme-<pin>` by default (now `~/Code/Enzyme-cdd0d1c2`; it was `~/Code/Enzyme-main` at 871de19f until 2026-11-13, a tree left
  frozen there so no plugin is swapped under an old tree), checks the pin and runs a smoke derivative; a tree with an empty plugin cache finds it on
  reconfigure; (2) the hand derivatives below move to in-place AD registrations, one family per commit, each behind its existing FD gate;
  the hand version is deleted.  Every Enzyme derivative keeps its FD gate (EnzymeAD/Enzyme#3747, a SILENT wrong reverse-mode gradient, was
  fixed only at the cdd0d1c2 pin, 2026-11-13; the gates stay, controller ruling).  The principle is one derivative method for all derivatives, Enzyme.
  - **DONE (lane B bafecbbb)**: the basis `Gradient(r)` faces (`PrimGaussian`, `GaussianRF`, `Polarization`; PG_Cart, PG_LibCint,
    PG_Spherical consume it), Enzyme's in `GaussianRF_AD.C`; the FD gates gained a permanent on-axis point.
  - **DONE (lane B 6a95ce87f)**: our LDA functionals' `GetVxc` / `GetFxc` (`SlaterExchange`, `VWN_Correlation`): each states its energy
    density once, v is Enzyme's reverse mode, f forward over it (`Imp/SlaterExchange.C`, `Imp/VWN_Correlation.C`).  A negative channel maps
    to the physical point BEFORE AD; the kernel alone floors the minority at 1e-10 rho (libxc's zeta threshold); Slater is rho^{4/3} and VWN's
    rs constant sits outside the cube root, so the subnormal tail (1e-323 in the H atom) stays finite.  The base `ExFunctional::GetFxc` FD
    default remains for libxc's functionals only.  No hand derivative family is left in the list.

  New force derivatives are Enzyme only.  Both listed families are moved (in-place AD registrations beside their values, one family per
  commit, behind their FD gates, the hand versions deleted); next action: none on the energy path, a new hand derivative found later moves the same way.  Every Enzyme
  derivative keeps its FD gate; #3747's trigger (fixed at the cdd0d1c2 pin) (a callee filling a loop-local array through an inner loop with a data-dependent trip count) is
  common in `Gradient(r)` contraction loops.  **TRIGGER (user 2026-11-08):** if the per-face FD gates of the force work
  (lane B, §13.2) turn up a lot of testing and fixing in these hand gradient functions, that is the signal to make Enzyme non-optional NOW
  and use it consistently everywhere, rather than keep repairing hand derivatives.  The lane that hits it reports the count (gates failed,
  functions fixed) to the controller.
  **AUDIT DONE (lane B 2026-11-09): 5 wrong of ~30 live hand gradients.**  Every family now has an FD gate against its own values:
  - `GeometryDerivatives.EveryPointGaussian…` (PG_Spherical, PG_LibCint, SALC);
  - `RadialHandGradient.*` (Slater, Gaussian, BSpline, BSpline r^l, both Dirac RKB);
  - `HandGradient.EveryLatticeFamilys…` (PW, LAPW, APW, GPW, the spherical view);
  - `SeedHandGradient.*` (NumericCD, SeedCD, PolarizedSeedCD);
  - `HandGradient.TheConvergedStates…` (ρ, m, every MO; free and SALC).

  The 5 wrong:
  - the 2026-11-08 `PrimGaussian` sign;
  - `BSpline::Evaluator_r` (s′ for s/r);
  - the Dirac block's `Gradient`, which added L and S where `operator()` stacks them;
  - both `RKBS_Evaluator`s, which missed f′g.

  All four new ones are in the atom (radial) families, which the ⟨∇φ|∇φ⟩ kinetic gates cannot see.  None was on an energy path.  Six
  silent zero-gradient stubs now throw by name, and `HalfDensity` is exact.  XC `GetVxc`/`GetFxc` were already gated (vs libxc; FD
  kernels).

## ✅ The basis conditioning report is OPT-IN (closed 2026-11-19, tracker sweep)

From the live row; CLOSED 2026-11-04 (lane S, 5de0114f + 10c0468a); the parked ε-verdict remainder stays

Original row:

| ~~The basis conditioning report is OPT-IN~~ ✅ CLOSED 2026-11-04 (lane S, 5de0114f + 10c0468a): every SCF log carries `[basis trim]` on atom, molecule and solid; `basis.conditioning` summary; 1e-6 warning floor; `basis.autoTrim` replaces `basis.vet`.  REMAINDER: the ε verdict is PARKED (the 1/λ_min bound is valid but ~10⁶-10¹⁰ too loose and diverges at completeness; only error that is not a bounded operator amplifies; unmeasured idea) | `QueueCampaignPlan.md` §10 | |

## ✅ A molecular geometry point rebuilt its ERI4 on MnD at ~80 % of the wall (closed 2026-11-19, tracker sweep)

From the live row; lane H 2026-11-11: shell-quartet ERI4 on MnD, HF/DZVP H₂O₂ single point 5.7 → 0.63 s

Original row:

· **A molecular geometry point rebuilt its ERI4 on MnD at ~80 % of the wall** ✅ (lane H, 2026-11-11).  MEASURED, three layers of work that should not have been happening: (1) `FourC` per Cartesian COMPONENT quartet, each redoing the primitive-quartet work (a `findRNLM` std::map lookup, λ, the Hermite expansions: 6⁴ times per primitive quartet on a d quartet); (2) J and K computed separately, 0.75 N⁴ quartets against N⁴/8 unique.  FIX, MnD only (no libcint: the user's ruling, the two engines never entangled outside oracle tests): `GaussianRF::Repulsion4CBlock` / `NR_Evaluator::FourCBlock` take a SHELL quartet (Ω, RNLM, λ once per primitive quartet, the Hermite tables once per primitive pair; bit-identical to `FourC`), the Gaussian IBS walks shell quartets when the evaluator offers it (`isShellBlock_HF_Evaluator`, additive: `BareCoulomb` keeps `FourC`), and a block against itself reads `UniqueQuartets` (8-fold symmetry, built once for J and K, released after both read it).  HF/DZVP H₂O₂: J+K 5.4 s → 0.44 s, the single point 5.7 s → 0.63 s, the 13-point relaxation ~150 s → 32 s (moved to the short tier); J/K = the per-element `FourC` to 1e-14 of the largest integral (H₂O₂ 1.1e-15, TiH contracted d 6.2e-15; `UTGaussian_BS` `M_ERI4Blocks.*`).  Remaining per-point cost: the HF force's ERI4 pullback (lane B's, through the temporary libcint seam) · `doc/GeometryOptimizationPlan.md` §15

## Superseded 2026-11-19 by "Restart recipe by PURPOSE" (controller, user ruling)

| [G7] **A stated pulayStart on an exact resume is overridden** (S; lane S 2026-11-19, a behaviour question for the USER, no change made) | On the FIRST stage of an exact resume, `tCalculation::ExactResumeMixing` sets pulayStart to 0 whenever the resolved mixer keeps a Pulay history -- a start the deck STATED (`SolidState` field-mixer resume: pulayStart 2) is overridden too, as the library did since 2026-10-29.  The policy row now says "(overrides the stated pulayStart N)".  CLAUDE.md "a stated knob wins (a deviation)" points the other way | the user's call: keep the override (an exact resume starts AT the fixed point, so any priming only costs), or let a stated start win and override only Auto's recipe start 5 · `src/Calculation/Imp/Calculation.C` (`ExactResumeMixing`) |

## Rewritten 2026-11-19 (user ruling): "The libcint engine has no geometry pullbacks", the original text

· **The libcint engine has no geometry pullbacks** (lane H, 2026-11-11).  `.engine=LibCint` blocks answer no kinetic or nuclear (nor overlap) pullback, so `MissingGradients` refuses a forces request on them, by name and correctly; but a geometry run cannot use the faster engine, and the ForceFacade gates already call libcint's `KineticGradient` / `NuclearGradient` directly.  Next action: give the libcint block the pullback faces from those (lane B's faces), gated by the per-term FD at fixed D · `doc/GeometryOptimizationPlan.md` §15 item 3

## ✅ The δ fit's Φ table is stored DENSE (closed 2026-11-19, lane S: shared across k)

The row as it stood:

| [G1] **The δ fit's Φ table is stored DENSE: a screened Φ may cut the largest χ-on-a-grid holder** (lane H, 2026-11-15, from the basis-on-grid survey; controller ruling) | `DeltaFit_IBS::itsPhi` holds χ_i(r_g) for every orbital block on every Becke XC point, npts × n_b.  It is the ONLY orbital χ table the code holds (the survey, `side-session-notes/.../laneH-BasisOnGrid-survey.md`): on the TiO₂ little-group deck, 8 k-blocks × 147,600 points × 152 functions × 16 B = **2.87 GB of an 8.06 GB peak RSS**.  A Becke point far from a Bloch function's centres sees ~e^{-α r²}, so much of it may sit below ε.  ⚠ TiO₂'s Φ is complex only because its deck sets `forceComplex` (the row above, "LR on REAL TRIM blocks"): route A of that row (landed b28a03e79) halves the GROUND-STATE table to 1.44 GB real; the response still builds the complex 2.87 GB for its siblings (route-B row).  **MEASURED 2026-11-15 (lane H, no code; a scratch extension of the phi_sparsity diagnostic, reverted), TiO₂ little-group deck, 147,600 points × 152 functions, 8 complex blocks within ±0.5 % of each other (the pattern is |χ|, nearly k-independent; max |χ| = 8.9).  Fraction of |χ_i(r_g)| BELOW threshold: 1e-12 50.6 % · 1e-10 51.8-52.0 % · 1e-8 55.1-55.6 % · 1e-6 60.5-61.6 % · 1e-4 70.6-71.5 % · 1e-3 76-77 % (tight Ti functions vanish ~6 bohr from every image of their atom).  Per POINT BATCH, significant columns n_sig mean / max and significant column SPAN mean (of 152): 256 points: ε 1e-10 91 / 144 / 147, 1e-8 85 / 138 / 147, 1e-6 78 / 131 / 146; 1024 points: 1e-10 94 / 152 / 148, 1e-8 89 / 145 / 147, 1e-6 82 / 143 / 147; SITE batches (6 atoms) 145-150 at any ε.  VERDICT: the span is the full width (every point sees diffuse functions of every atom), so a contiguous column RANGE buys nothing -- a screen needs a per-batch column LIST (gather/scatter; one list serves all k-blocks); SITE batching is useless.  CEILING: ~40 % off the table (256 points, 1e-10: 60 % of dense, 2.87 → ~1.72 GB; element-wise CSR at 48 % nonzero + 4 B index is no better) and ≤ 2.7× on the ρ forward and H_xc GEMMs (Σ npts·n_sig² / npts·n²: 2.66× at 256, 2.43× at 1024, 2.93× at 64), for a gather layer through `Table()` and every Φ consumer.  Not built (controller 2026-11-15)** | REVISIT only when **a TiO₂-class deck still presses RAM after REAL-TRIM** (route A landed; its response-phase peak is the route-B row's question first).  Then: a rigorous dropped-mass bound |Δρ_g| ≤ t·Σ_j|D_ij||χ_j| as its own function, any η a separate named calibration, both printed, a gate against the dense table stated in ε, a mover table · `src/BasisSet/Imp/DeltaFit_IBS.C` (MakePhiAt) |

**Closed by sharing, not screening** (controller ruling 2026-11-19: option C ahead of B; design note `side-session-notes/.../lane-s-phi-memory-design.md`).  The image values χ_i(r_g − R) are k-independent: measured on TiO₂ rutile Γ (147,600 points, 166 Cartesian functions), 2.47 significant images per (g,i) at ε 1e-10 (1.77 at 1e-8, 1.17 at 1e-6), so one sparse record per lattice basis is ~25-30 B per (g,i) against 16 B × nk dense.  Landed:
- `qchem.BasisSet.PointImages` (the record, `BlochImageSource` face on the GPW blocks; the spherical view's transform rides on it).  `Orbital_IBS::BlochPointValues` builds the dense table THROUGH the record, so Φ^k is bit-equal on both realizations by construction (gate `UTLattice_BS SharedPhi.*`: 0 differing entries at two non-TRIM k from one record, a real TRIM block, a row batch, the spherical view; the contractions agree to 1e-13, summation order only).
- `DeltaFit_IBS`: a one-of-N Φ per block (dense \| images + phases), batched contractions on images (the adjoint over a fixed 16-group partition, thread-count independent).
- The choice: `solid.xcOrbitalTables` dense \| images \| auto, the user's ("For some of these the user should be allowed to decide"); `auto` takes the LOWER PEAK unless the other beats `kPhiSpeedGainThreshold` 25 % (judgement) and fits within `kPhiPeakHeadroom` 0.5; `kPhiImagesWallRatio` 0.75 measured (complex blocks).  It reaches the δ fit's factory through `tBasisSet<T>::CreateVxcFitBasisSet(..., const PhiChooser& phiTables={})` (hub change, user ruling 2026-11-19 option (a): "Yes a all the way.  Good call."), carried on `Hamiltonian::XCRoute`.

**Measured, TiO₂ k222 little-group deck (8 complex blocks, 147,600 Becke points, 152 spherical functions), 6 capped iterations, energies equal to 1e-12:**

| | dense 8 thr | images 8 thr | dense 1 thr | images 1 thr |
|---|---|---|---|---|
| H_xc (112 calls) | 109.6 s | 46.8 s | 197.7 s | 114.3 s |
| ρ sampling (25 calls) | 9.3 s | 42.4 s | 97.5 s | 97.3 s |
| Φ setup | 19.0 s | 2.7 s (one record) | 107.6 s | 9.6 s |
| wall | 3:17 | 2:32 | 9:36 | 5:43 |
| peak RSS | 4.08 GB | 1.86 GB | 3.94 GB | 2.01 GB |

The policy's prediction on the same run: dense 2.67 GB, images 0.86 GB average / 1.64 GB peak (estimated from a 1-in-36 sample).  Follow-ups are the three [G1] rows left in the tracker (the images ρ forward, the dense serial zgemm, the dense build through the record).
## ✅ GPW PP and raster-XC forces (lane B, 2026-11-19; READY 1-3, landed with lane-b-xc)
## ✅ GPW PP and raster-XC forces (lane B, 2026-11-19; READY 1-3, landed with lane-b-xc; READY 4, the free Becke mesh, with lane-b-becke)

The three GPW pseudopotential terms and XC on the raster route now give their force and virial at fixed D, so the WHOLE GPW force and
stress on the raster are the derivatives of the re-converged energy.  What was built, beside the existing faces (the user's 2026-11-08
"derivative beside" ruling):
- `LatticeSum1E::MakeLatticeOverlapPullback` (the lattice ⟨χ|g⟩ vector: the KB projections) and `MakeLatticeLocalGaussianPullback` (the
  3-centre MakeLocalGaussian matrix: the short local PP), Enzyme over the MnD kernels on the energy's own image lists and screens.
- `LatticeCollocation::IntegratePotentialPullback / Virial (…, const std::vector<size_t>* pairLevels=nullptr)`: the explicit routing of a
  static-field gather, so the long local PP's custom-ladder gather is walked on its levels; its field side (structure factor, and the strain's
  −δ Ṽ − (2/Ω) G_aG_b f′) one gather per derivative field.
- `PairProjection::applyRawAdjointPullback / Virial`: the raw raster gather's derivatives on the level fields it gathers; the pair sampler
  answers through them (bodies behind the existing faces).
- `CanPullbackSpeciesField / CanVirialSpeciesField` take the `FieldRange`, as their Make twins do.

THE PP G=0 ALIGNMENT AT A FIXED N (controller approval 2026-11-19, applying the user's 2026-11-08 Dunlap fixed-N ruling): `Ven_PP_Short /
Long`'s E_alphaZ multiplied Tr(DS), which moves with a GPW basis; with α_Z = v̄ it cancelled the −v̄S in the GPW block's matrix (fixed-D
energy Tr(DL), matrix L − v̄S: H ≠ dE/dD).  Both take the run's resolved Nelec (SolidSetup's rule; a stated charge lives in RunOptions,
never on the sites, whose formal charges RequireConsistentSiteCharges holds to a zero sum), threaded through `Ham_PW_DFT` and the solid
`Hamiltonian::Factory` as a required `double numElectrons`.

GATES: primitive (M_LatticePullback, 3 fixtures, non-TRIM k: ≤ 5e-12), block (UTLattice_BS GPW_Force: the PP terms and the raw gather,
non-TRIM k, a fixed sizing box), term at fixed D (ForceFacade: Γ virials and k222 forces and virials, every term ≤ 1.2e-6 at a stated 1e-12
1E screen), and WHOLE: `HamiltonianForces.OnAGPWRasterTheSessionsForceAndStressAreTheDerivativesOfItsEnergy_Long` (|F − FD| ≤ 1.8e-7 of
0.045, |V − FD| ≤ 2.3e-6 of 0.49, symmetric).  Remainder: XC on the Becke mesh (READY 4) and on an imposed-symmetry Becke mesh (the
OpenWork forces row).

READY 4, XC ON A FREE BECKE MESH (lane B, 2026-11-19, lane-b-becke; the face and term composition approved by the controller with
conditions (a)-(d)).  E = Σ_g w_q W(R_a+u_g) e(ρ_g) splits in two, each owned where its data lives:
- THE BLOCKS, the weights held: each point rides its owner atom (`qcMesh::Mesh::OwnerOffsets()`, u = the template offset recorded by the
  builder), so the block's `BasisSet::PointSetPullback<T>::MakePointSetPullback(points, c, D, st)` returns the per-atom gradient, the
  moment and the per-point term; the sampler turns moment − Σ perPoint ⊗ u into the virial.  Built on the GPW block by
  `LatticeCollocation::BlochPointPullback` (PG_Cart Orbital_IBS, the spherical view forwarding).
- THE MESH, the quadrature-weight response contracted against e: `DensitySampler::MakeQuadraturePullback(f, st)` → `Mesh::WeightResponse()`,
  installed by the periodic builder (`PeriodicBeckeResponse`, `UnitCell.C`): the periodic partition is ONE function,
  `qcMesh::PeriodicBeckeWeight` (P-set in the sum, every image in the products), used by both the build and its Enzyme gradient
  (`PeriodicBeckeWeightGradient`, leaf `ScreenedBeckeWeightOfPositions`).  The `Vxc` term composes the two (`AddForces`, `AddVirial`) and
  adds its own δ(E − ∫vρ) as on the raster.
Conditions: (a) the sampler cross-casts the block to `PointSetPullback<U>` per call, abstract → abstract, justified at the cast site (one
sampler serves every block, Bloch and real TRIM, so a construction-time capability would be a per-block table); a block without the face
is a named refusal (`CanT` false, `PointSetOf`'s Fail), never a null deref; every base of `tGPW_IBS` is public, so the base-order trap
cannot bite.  (b) The builder restructuring is bit-identical: 0 movers on the 62 Becke-mesh tests (short 1759/0, long 21/0 at 36d279c7 vs lane-b-cba38506); the sweep's 3 movers are the three tests this landing rewrote (the two SolidSession refusal gates now ask an imposed Becke point; `OnAGPWBlockEveryTermWithoutAPullbackNamesItself` gained its imposed-Becke arm).
(c) Owner offsets cost 24 B/point: rutile's production mesh, 147600 points, 3.5 MB.  (d) An IMPOSED-symmetry Becke mesh (the folded,
star-averaged mesh) is refused by name in `MissingGradients()` / `MissingVirials()` (`tSinglesDensitySampler::MeshDerivativeGap`), the
OpenWork forces row's remainder.
GATES: `BeckePartitionTests` (the periodic weight's gradient vs FD, 1.2e-10), `M_LatticePullback` point-set pullback (3 fixtures,
≤ 1e-7·max + 2e-9), and per term at fixed D `HamiltonianForces.OnAFreeBeckeMeshEachTermsForceAndVirialAtFixedDAreItsEnergysFiniteDifference_Long`
(Si, the sheared distorted cell, beckeEps 1e-10; on the default (40, 29) mesh 46 min, every term ≤ 5.1e-7, XC ≤ 5.1e-8; the gate runs on
(20, 11), 8.3 min, every term ≤ 5.2e-7, XC ≤ 1.5e-7 at |F_xc| 0.01-0.036).  The `MissingGradients` names gate covers the uniform, free
Becke and imposed Becke meshes.  COST: one force or virial ≈ 3 mesh builds (profile: Enzyme gradient ~43 %, the weight re-form ~24 %);
OpenWork §4 row "A Becke-mesh XC force costs ~3 mesh builds".


READY 5, RUTILE TiO₂ RELAXES END TO END ON GPW (lane B, 2026-11-20, lane-b-becke; OpenWork §2 "Real relaxations end to end" step 3).
`GPW_TiO2.k222_RelaxesToCP2KsCell_Long`: the cell (a, c) and O 4f u of P4₂/mnm on the whole GPW force and stress, XC on the free Becke
mesh, against CP2K CELL_OPT on the identical model (k222 Γ-centred, eight TRIM points listed; PADE stated, since the solid default is
VWN5 and policy PPFittedFunctional warns; valence_lowq_tm.bsd spherical; GTH q4 Ti / q6 O; `~/Code/cp2k-runs/TiO2/tio2_rutile_k222_cellopt.*`,
a 8.209552, c 5.422002 bohr, u 0.301844, E -71.337813131).  Result: 6 steps, 7 points, 55 min on 4 threads; a 8.208446, c 5.431751,
u 0.301768, E -71.3378274 (14 μHa).
- WHY k222: at Γ alone CP2K's CELL_OPT leaves rutile (a +7.6 %, c -6.7 %, 0.31 Ha down, `tio2_rutile_G_cellopt.out`).
- WHY THE MAP HOLDS THE GROUP: rutile is UNSTABLE at k222 in this model too.  Our first gate ran a FREE session with its own map (the
  identity: a free setup's `KeptOps`), 55 steps, 7.7 h: it reached CP2K's rutile minimum at step ~14 (E -71.3378282) and then slid
  50 mHa down until the cell's stretch passed the 5 % allowance (refused, `CellChange`).  A free CP2K CELL_OPT from rutile + 0.002
  fractional noise (`tio2_rutile_k222_free_cellopt.out`, 162 steps) goes the same way to -71.44335 Ha, monoclinic (α 112.7°).  CP2K's
  KEEP_SYMMETRY run stays rutile only because a symmetric start has symmetric forces.  So the gate pairs the free session (all eight
  k-points, the plain Becke mesh) with a `CellWyckoffMap` over the group detected on the reference (a, c, u): CP2K's own constraint.
- c's 0.18 % IS THE STATED MESH: at CP2K's geometry the (40, 29) Becke mesh gives σzz = -3.9e-5 Ha/bohr³ (~1.1 GPa), the (80, 41) mesh
  (307690 points) -8.4e-7 with σxx 1.7e-6, so CP2K's cell is our minimum on the finer mesh.  The energy's 14 μHa is partly luck of the
  stated mesh: (80, 41) puts CP2K's point 152 μHa above CP2K.  The gate's c tolerance (1.5e-2) is that measured shift; an eps-sized mesh
  would close it, but at eps 1e-5 the mesh is 388440 points and the pilot's audit needs 8-16 GB (OpenWork G2 "Mesh sizing for geometry runs").
- FOUND ON THE WAY: an IMPOSED k222 point (6 irreducible k) gives O forces and a stress that break the rutile mirror by a grid-independent
  1e-2 Ha/bohr (OpenWork §3 "On an IMPOSED k-mesh the session's forces and stress break the group"); a Wyckoff map projects it out.
- COST per relaxation point on (40, 29), 47638 points: a warm energy point 66 s, forces +160 s, stress +150 s (OpenWork §4 rows: the
  Becke force's mesh-build cost, and the doubled weight response of a forces + stress point).  READY 4's "(c) 147600 points" for rutile
  was an estimate; the stated mesh measured 47638 (after the tail drop).
- TIERS: the cold run takes 3320 s alone, past the long tier's 3600 s beside a build, so it moved to the PERIODIC tier (its TIMEOUT
  raised past 3600; 14400 since (b) NaF below).  A relaxation started ON CP2K's cell is no twin: it pays the stated mesh's own c shift in 6 evaluations (3300 s,
  c 5.431955, E -71.3379007).  The twin `GPW_TiO2.k222_CP2KsCellIsStationary_Long` is ONE point: at CP2K's cell the map gradient is
  max|g| 2.0e-3 (the stated mesh's σzz) and E 75 μHa from CP2K's, against max|g| 1.1e-1 at the cold start; the gate holds it under 3e-3.
- THE EASY CASES (controller, relaying the user 2026-11-20: "why not move and test geom. opt. on materials that are less challenging?").
  (a) Si diamond, cell only, k333 (`GPW_Si.k333_RelaxesToCP2KsCell_Long`): CP2K CELL_OPT a 10.242904, E -7.849454525 (`~/Code/cp2k-runs/Si/
  si_k333_cellopt.*`); CP2K's free run from 0.002 noise never went below -7.8492577 (diamond is stable).  Ours on the DEFAULT accuracy:
  3 points, a 10.243201, E -7.8494563 (3e-4 bohr, 1.8 μHa), 33 min, mostly the raster pilot (4 audit rounds; it doubles the density ball
  4 -> 32 Ha and settles Becke (100, 53)).  At accuracy 0 the same run stopped at a 10.2324 (E 0.8 mHa low): the stated ball is the pilot's
  unjudged START, 2 alpha_max = 4 Ha (N = 8), 2.6 mHa off CP2K at its cell.  Probe at CP2K's cell: 20 or 60 Ha rasters agree to 0.4 μHa;
  Becke (40, 29) leaves σ +2.1e-5 Ha/bohr³ (~0.2 % of a), Becke (80, 41) 8 μHa from CP2K and σ -4e-7.  OpenWork §3 row "`accuracy 0` with
  an AUTO density ball takes the pilot's unjudged START".
  (b) NaF rocksalt, q9 (`valence_lowq_sr2_naq9.bsd`), cell only, k222 (`GPW_NaF.k222_RelaxesToCP2KsCell_Long`): CP2K CELL_OPT a 8.519577,
  E -72.0950276 (432 s, 5 points); its free run stays rocksalt.  Ours PILOTED from a 8.73: 4 h (14280 s), the pilot's audit WARNING that its
  reference (2.4 GB) nears what is available (3.52 GB).  The pilot's answer STATED (ball 640 Ha: FFT 90^3, top rung 120^3; Becke (100, 53),
  129872 points) reproduces it without the pilot: 4 steps, 5 points, a 8.519761, E -72.0950084 (1.8e-4 bohr, 19 μHa), 8659 s on 4 threads,
  RSS 3.46 GB.  So the cold gate is in the PERIODIC tier, whose TIMEOUT rose 3600 -> 14400 (the panel's 4 h).  The long-tier twin
  `GPW_NaF.k222_CP2KsCellIsStationary_Long`, one point at CP2K's a: g -1.05e-5 Ha (gate 1e-4), E -72.09500932 (18 μHa), 2328 s, RSS 3.0 GB.
  Per point that is ~1730 s against CP2K's 86 s at 600 Ha on one rank: 20x wall, ~80x cores, unattributed (OpenWork §4 row on the Becke
  force's mesh-build cost: ledger one point).
  (c) wurtzite AlN, first CP2K pass (`~/Code/cp2k-runs/AlN/cellopt/`): on our low-q basis (`valence_lowq_aln.bsd`, uncommitted) the free
  run stays wurtzite but at c/a 1.505, u 0.402 (expt 1.601, 0.382), E -24.2074417.  ⚠ CP2K's `SYMMETRY HEXAGONAL` rewrites a 120° cell to
  γ = 60° and re-reads SCALED (1/3,2/3) sites in it: a 3-coordinated non-wurtzite start that KEEP_SYMMETRY holds (the DZVP-MOLOPT-SR and
  Al-trim basis probes ended there, 3 bonds of 1.80 / 1.71 Å, unusable; re-run free as `*_v2`).  State Cartesian sites or drop the keyword.
  (c) cont. (2026-11-22): CP2K's free run is independent (it started from a perturbed genuine 120° wurtzite, u 0.38) and the minimum is 4-coordinated (Al-N 3 x 1.866 + 1.893 Å, direct Γ gap 3.71 eV); trim_v2 still c/a 1.4955; DZVP-MOLOPT-SR v2 left wurtzite for the 5-coordinated layered phase (u 0.5, c/a 1.18, 17.5 mHa below its start; a BFGS jump at step 10).  CP2K 800 -> 1200 Ry at the minimum: 1.0 μHa.  OURS: `GPW_AlN.k222_CP2KsCellIsStationary_Long` (piloted) E -24.20743513 (6.6 μHa) and map gradient max 1.8e-5 at CP2K's cell (7423 s; the polar map has 4 coordinates: a, c, z_Al, z_N).  The distance from experiment is OpenWork §3 "AlN on the low-q basis".
  (c) DZVP (2026-11-22, CP2K `aln_k222_cellopt_dzvp_v3`, free, BFGS trust radius 0.05 bohr, from the experimental cell): E falls at every one of 43 steps and u climbs smoothly 0.383 → 0.500 to the 5-coordinated layered phase v2 reached (E -24.2933141, a 3.330 Å, c/a 1.18), so v2's step-10 jump crossed no barrier: on DZVP / k222 / LDA wurtzite is not a local minimum along the descent from experiment.  Adding d (both species) moves this model AWAY from wurtzite; the low-q basis (no d) holds it at c/a 1.505.  Next: the DZVP free cell-opt at k444, and Pandey's d-on-Al-only basis.
  (c) BASIS-FREE ORACLE (2026-11-22, controller's suggestion: BSSE vs k mesh): QE pw.x with OUR GTH-PADE PPs (`gth2upf` Al q3 / N q5), ecutwfc 250 Ry (P 0.4 kbar from 300 Ry; szz-sxx settled at 60 Ry), Γ-centred meshes, free vc-relax (`cell_dofree='ibrav'`) from experiment, `~/Code/qe-runs/AlN/aln_vcr_k{2,4}`.  k222: 19 BFGS steps to the LAYERED phase, a 3.3202 Å, c/a 1.1864, u 0.5000 (CP2K DZVP: 3.330, 1.18, 0.5).  k444: 5 steps, WURTZITE a 3.0754 Å, c 4.9159 Å, c/a 1.5984, u 0.3825 (LDA literature 1.60-1.62; expt 3.110 Å, 1.601, 0.382).  Verdict: the k222 mesh makes the layered phase; BSSE is not needed to explain DZVP, and the low-q basis's wurtzite at k222 is a basis-trapped state.
  (d) Si8 one atom displaced, cell fixed: CP2K GEO_OPT (`~/Code/cp2k-runs/Si/si8/`) returns to the perfect sites to 8e-6 bohr in 7 steps, E 90 nHa above its perfect -31.458812329; ours STOPPED by the geometry hold (user 2026-11-22: no relaxations until a point costs <= 2x CP2K) after 2 points in 2156 s.
  TIERS (2026-11-22, cbf2c4ad9): the long sweep timed out on the cold Si gate and the NaF twin beside two others; both moved to PERIODIC, and a stated-grid Si twin (g -3.2e-5, 2.3 μHa, 709 s) carries Si in the long tier.
  (e) MOLECULAR LDA FORCES (9adfc71f6): the molecular δ XC refused only for want of owner offsets / a weight response on the molecular mesh and a point-set pullback on the molecular block (a probe: LDA water's MissingGradients listed ONLY cVxc_DFT).  Both added; gates: mesh response 3e-9, the XC term at fixed D 2e-9, the whole force vs the re-converged FD 2.7e-9, the SALC-blocked run equal to the free one.  Lane S owns the δ Hartree's operator leg on the same two faces.
## ✅ A charged molecule ran NEUTRAL under a pseudopotential (closed 2026-11-21, lane G, 05990e136)

Found wiring the GUI's molecule charge: `MoleculeSetup::PointStructure` called `Structure::SetNetCharges(Z - Zion)`, which REPLACED each site's stated net charge, and the setup counts `Ne` on that point.  A charged molecule with a pseudopotential therefore ran neutral, silently: OH- (O site netCharge -1) with GTH counted 7 valence electrons, not 8, and converged at -16.4651900.  The fix ADDS the core charge: the mutator is now `Structure::AddNetCharges` (`netCharge +=`), its one caller `MoleculeSetup`; a tier-1 hub face change, ruled by the user 2026-11-21: ""Approve the Structure change with the rename to AddNetCharges?" yes that looks good.  A brief discussion is always preferred over finding "workarounds" for hub changes."  Gates, both red on the old code: `MoleculeSetup.AChargedMoleculeKeepsItsChargeUnderAPseudopotential` (Ne = 8) and `M_DFT.Hydroxide_PP_KeepsItsChargeVsPySCF` (LDA, GTH-PADE, CP2K DZVP-MOLOPT-GTH spherical, delta Coulomb at 150/47: -16.5335491647 vs PySCF 2.14 -16.5335495587).  No other `SetNetCharges` caller (solid and atom setups count from `RunOptions::charge` / the atom's own charge).  The oracle run exposed a separate gap: the hard-wired A1 Coulomb fit is 1.9 mHa low on this basis (OpenWork §3 row "The Coulomb-fit default is a hidden policy").

## ✅ The GUI's molecule charge field (closed 2026-11-21, lane G, qchem f0b642bd0 + qchem-GUI 20cfcc4)

The row as filed (its premise corrected: a molecule's charge is its STRUCTURE's, per-site `Site.netCharge`, and `MoleculeSetup` refuses `RunOptions::charge`):

| **The GUI's molecule charge field** (lane G, 2026-11-21) | `structure.charge` (qchem-GUI f542982) is wired for the radial ATOM only (`qcb_start_atom` takes it); the spec REFUSES a charged molecule ("not wired yet").  A molecule's charge is its STRUCTURE's: per-site `Site.netCharge` (`MoleculeSetup` refuses `RunOptions::charge`, "a molecule's charge is its structure's"), and the bridge's molecule start (`qcb_start` / `Calculator(...)`) and `StateView.molecule` take none | lane G (controller 2026-11-21, option (a)): the bridge takes a per-site `netCharge` array mirroring `Site`; the GUI puts the total on one site by default (the most electronegative) and lets the user edit it per site; drop the refusal; gate a cation through Build -> Run and a state reopen · `pybind/qchem_bridge.cpp`, `qchem-GUI qviz/spec.py` |

Done as the controller's option (a), 2026-11-21.
- The bridge takes a per-site `qcb_request.netCharge` array mirroring `Site` (Python `net_charges=` on `Calculator` and `StateView.molecule`).
- The GUI's `Structure` carries the total `charge` and an optional per-site `site_charges`, one per site and summing to the charge. THE DEFAULT RULE puts the whole charge on the most electronegative site (Pauling, the first on a tie); the split shapes only the SAD seed.  The sites table's q column edits the split, and the total and label follow (H2O -> H2O+).  A crystal's charge is still refused, and CP2K refuses a charged structure by name (it writes no `&DFT CHARGE` yet).
- Gate: `tests.test_molecule_charge`.  The H2O+ HF doublet gives -75.6191133 (9 e) through Build -> Run, against neutral -76.0229032, and its state reopens through `StateView` with the same charges.
- Found on the way: the charged-PP neutral defect (closed in 05990e136), and the hard-wired A1 Coulomb fit, 1.9 mHa low on the GTH MOLOPT bases (open §3 row "The Coulomb-fit default is a hidden policy").

## ✅ A basis file states its KIND (closed 2026-11-21, lane G)

The row as filed:

| **A basis file states its KIND (pseudopotential-valence vs all-electron, and the PP set it pairs with)** (lane G, 2026-11-21, from `qchem.BasisMenu`) | `OrbitalBasisOffers` lists a crystal's Gaussian files by coverage only, so the GUI's crystal Basis menu still keeps its OWN periodic list (`qchem-GUI qviz/backends/solid2_deck.py _BASES`).  The library cannot say which files are PP-valence: `PP-PROVENANCE` (valgen's preamble line, `CheckPPProvenance`) is on the generated `valence_lowq*` files only, while `sipp.bsd` / `sipp_sr.bsd` (hand-made GTH valence sets) carry none and read as legacy all-electron.  Record: `side-session-notes laneG-READY-basis-menu.md` | state the kind in every shipped `.bsd` preamble (a `KIND` line, or `PP-PROVENANCE` on sipp / sipp_sr too), expose it through `BasisFiles`, have `BasisOffer` carry it (a crystal on GTH greys an all-electron file with the reason), then delete the GUI's `_BASES` list · `src/BasisSet/Gaussian/Point/`, `src/Calculation/BasisMenu.C` |

Done, 2026-11-21 (controller's assignment: reader / BasisFiles only, no hub).
- Every shipped `.bsd` (28) states ONE preamble line: `KIND fit-coulomb` (A1_coul, A2_coul, cd), `KIND fit-exchange` (A1_exch, A2_exch,
  x), `KIND all-electron` (dzvp, dzvp2, tzvp, orb, orb1, dzvp_test), `KIND pp-valence gth-lda-valence` (sipp, sipp_sr, the MOLOPT
  transcriptions, every valence_lowq*).  sipp / sipp_sr also gained `PP-PROVENANCE Si=4 O=6`.  The writers emit it: valgen's
  `AssembleBasisFile(..., ppSet)` and `scripts/cp2k2bsd [--pp-set NAME]`.
- `qchem.BasisSet.Gaussian.Point.BasisFiles`: `KindOfBasisFile(file) -> {BasisKind, ppSet}`, `KindName`; a malformed line THROWS
  ("-- To fix this, please state ONE preamble line ...").
- `BasisOffer` gains `kind` and `ppSet`; on the crystal route a file is admitted only when it is pp-valence ("dzvp is an all-electron
  basis: a crystal runs on a pseudopotential and needs a pseudopotential-valence basis").  The bridge's offers carry both.
- GUI (qchem-GUI): the crystal Basis box is the library's menu (all-electron files greyed with the reason; plane waves greyed: the
  GUI's crystal deck writes `basis.data` only); `solid2_deck.why_not(spec, qc)` judges the basis by the library's offer.  `_BASES`
  and `periodic_bases` are deleted.
- Gates: `UTGaussian_BS BasisKind.TheKindLineIsReadAndAMalformedOneThrows`, `BasisKind.EveryShippedFileStatesItsKind`;
  `UTCalculation BasisMenu.ACrystalAddsThePlaneWaves` (dzvp greyed, admitted = pp-valence AND covers), `BasisMenu.EveryPPValenceFilesSetShipsAndCoversItsElements`.
- Residual: a RUN does not judge the KIND yet, and the menu lists by enum handle -- open row "The basis KIND is read by the menu only".


## ✅ `Structure::ID()` ends in a trailing space (closed 2026-11-22, lane A, 621627854)

| **`Structure::ID()` ends in a trailing space** (lane S, 2026-11-02) | `src/Structure/Imp/Structure.C:30` appends `' '` after EVERY atom, the last included (a lone Atom's ID has none), so a molecule's report run reads `"<ID>  build"` (two spaces) and every key built on it carries the stray byte.  The ID is also an integrals-cache key axis (`Orbital_1E_IBS.C:22`, `GPW_IBS.C:186-201`), so fixing it changes keys | join with a separator BETWEEN atoms; then check the persistent cache (`DBCacheClient`) for keys that embed it (a one-time miss is harmless), the report run names the GUI keys on (`qviz/gridinfo.py` matches `endswith(" build")`, unaffected) and any test that spells an ID literally · `Structure.C` |

Done: `Structure::ID` joins its sites with ONE space between them, none trailing (`src/Structure/Imp/Structure.C`).  Checked: the integral cache (`DBCacheClient`) is in memory only (no writer to disk), so a changed key costs nothing across runs; the GUI's `qviz/gridinfo.py` matches `endswith(" build")`, unaffected; every test builds its run names from `ID()` itself (none spells one literally); `Atom::ID` never had the byte.  Gate: the sweep (no mover from it).

## ✅ `A_HF_dfPin.SelfPin` parameter names are raw bytes (found DONE 2026-11-22, lane A; fixed in 9d9aa58f4)

| [G9] **`A_HF_dfPin.SelfPin` parameter names are raw bytes** (lane G, 2026-10-30) | gtest prints the 32-byte parameter struct as bytes, padding included, so its 10 instance names differ build to build and `scripts/anchordiff` can never pair them (always "in one log only") | give the parameter a `PrintTo` or a name generator · the `A_HF_dfPin` test file |

Found DONE in the tree: 9d9aa58f4 (D-TEST-NAME-BYTES) gave `PinCase` a `PrintTo` that prints its case name (`IntegrationTests/A_HF_dfPin.C`), so the instance names are stable and `scripts/anchordiff` pairs them.  The row was never closed.

## ✅ After the MOLECULE's grid pilot re-converges, its iters= count only the last SCF (closed 2026-11-22, lane A, 0431ba120)

| **After the MOLECULE's grid pilot re-converges, its `iters=` / `IterationCount()` / StateSummary count only the last SCF** (lane B 2026-11-17, the atom row's twin) | `MoleculeCalculation` rebuilds `itsScf` in `BuildGraph()` per raised mesh, so lines 266, 280, 752 and 1087 of `src/Calculation/Imp/MoleculeCalculation.C` read the last iterator, while `itsPilotCost.reconvergeIterations` already holds the pilot's share | keep the run's total as the atom does (00dcde5b0) · after lane S's parity review of the setups |

Done, the atom's twin (00dcde5b0): `MoleculeCalculation::Converge` keeps the run's total (`itsIterations` = the entry SCF + the pilot's re-convergences), read by `IterationCount()`, `ProofIterations`, the `SCFFailure`, the `StateSummary` and the result row, which files `pilotIterations`.  Energies cannot move; piloted molecules' iteration counts do.  Gate: `MeshPilot.AGeometryRunRaisesAMeshThatMissesEpsOnMatrixElements` asserts `IterationCount()` > the pilot's re-convergence iterations (F2 GTH, raised mesh).  The "after lane S's parity review" condition: V-FACADE-PARITY P0-P4 have landed.

## ✅ `state.save` into a missing directory silently does not save (the library remainder) (closed 2026-11-22, lane A, d0712d769)

| [G4] **`state.save` into a missing directory silently does not save, and the run reads CONVERGED** (lane H, 2026-11-18) | the DECK case is fixed (917b350fd: `deck::Run` creates the save directory).  Still open at the library: `Calculation::Checkpoint` (`Imp/Calculation.C`) catches a failed `SaveState` and only WARNS, so a facade run that asked for a state still reads CONVERGED without it.  Full row in `Records/OpenWork_History5.md` | refuse before the SCF, or fail the run, when a requested save cannot happen; it must not read green · `src/Calculation/Imp/Calculation.C` |

Done: `Calculation::Checkpoint` returns why a save failed, `tCalculation` keeps it, and `Result` answers the new `SCFFailure::Why::StateNotSaved` (details name the path and the writer's reason) until a later save of that run succeeds; the deck prints "converged, STATE NOT SAVED: ...".  So the run fails rather than refusing before the SCF (a full disk can only be seen at the write).  Gate: `CalculationFacade.ARunWhoseStateCannotBeSavedIsNotGreen`.  FLAGGED for the binding owner: `pybind/qchem_bridge.cpp` `why_name()` has no case for `StateNotSaved` (compiles; returns "unknown SCF failure").

## ✅ A capped molecular SCF reports residual 0.00e+00 (found DONE 2026-11-22, lane A; fixed by 27773897f)

· **A capped molecular SCF reports residual 0.00e+00** (lane G survey 2026-11-07).  `MoleculeCalculation::Outcome_` never fills `SCFFailure::residual`, so the failure message states a false number.  Next action: fill it from the iterator's last [F,D]/Δρ as the solid path does; a unit test on a deliberately capped molecule.

Found DONE in the tree: `SCFFailure` no longer has a `residual` field, and `MoleculeCalculation::MakeFailure` appends the last iterate's gates (`IterationRow::GatesText`, 27773897f), so a capped molecule states real numbers.  The row was never closed.

## ✅ AlN on the low-q basis relaxes far from experiment (RESOLVED 2026-11-22, lane B: the k222 mesh, not the basis)

| **AlN on the low-q basis relaxes far from experiment: c/a 1.505, u 0.402 (expt 1.601, 0.382; LDA lit. ~1.60, 0.38)** (lane B 2026-11-22, geometry easy case (c); a MODEL question, not the CP2K-match gate) | CP2K CELL_OPT, k222 PADE, GTH q3/q5 (`~/Code/cp2k-runs/AlN/cellopt/`, gaps in `../gap/`).  On `valence_lowq_aln.bsd` (Al from `valence_lowq_sr`, N from valgen, NO polarization): a 3.130 Å, c/a 1.505, u 0.402, Al-N 3 × 1.866 + 1.893 Å (4-coordinated), direct Γ gap 3.71 eV (LDA lit. ~4.2-4.5, expt 6.0); the FREE run from a perturbed 120° wurtzite (u 0.38) lands on the same minimum, so it is the model, not the input.  Al s 0.10 / p 0.133 dropped: still c/a 1.4955, u 0.401, a 3.036 Å, E 154 mHa higher, gap 6.49 eV (too large: a missing-diffuse artefact) — the diffuse Al does not set c/a.  Open candidates: (i) polarization (d on Al and N): the free DZVP-MOLOPT-SR probe `aln_k222_cellopt_dzvp_v2` (2026-11-22, 31 steps, 2.3 h) LEFT wurtzite for the 5-coordinated layered phase (u = 0.5, Al-N 3 x 1.923 + 2 x 1.967 Å, a 3.330 Å, c/a 1.18), E -24.2933143, 17.5 mHa below its own experimental-cell start (-24.2757901); its BFGS jumped at step 10 (E up 31 mHa), so it may have crossed a barrier.  `_dzvp_v3` (BFGS trust radius 0.05 bohr, same experimental start; 43 steps) says it did NOT: E falls at every step, u climbs smoothly 0.383 → 0.402 → 0.43 → 0.47 → 0.500, and it lands in the SAME layered phase (E -24.2933141, a 3.330 Å, c/a 1.18), so on DZVP / k222 / LDA wurtzite is not even a local minimum along the descent from experiment, while the low-q basis holds it (c/a 1.505).  ⇒ RESOLVED by a basis-free oracle (QE pw.x, the SAME GTH-PADE PPs written by `gth2upf`, ecutwfc 250 Ry converged to 0.4 kbar, free vc-relax from experiment, `~/Code/qe-runs/AlN/`): at k222 (Γ-centred, CP2K's 8 points) wurtzite COLLAPSES to the layered phase (a 3.320 Å, c/a 1.186, u 0.500, as DZVP), at k444 it holds at a 3.075 Å, c/a 1.598, u 0.3825 (the LDA literature).  So the k222 MESH, not the basis, makes the layered phase: DZVP is right for k222, and the low-q basis (no d) holding wurtzite at c/a 1.505 is a basis artefact that happens to trap it.  Our run already WARNS (k mesh COARSE: 1.23/2 = 0.62 bohr⁻¹ > 0.5); k444 meets it. (ii) the k222 mesh is coarse for a 3.1 Å cell; (iii) LDA itself (literature says no); (iv) user 2026-11-22: "we U on Ox, so why not on Al?" — measure U on N 2p (the anion analogue of O 2p) and Al 3p with HubbardLinearResponse (site + l, l = 1), which also checks that our U path is not d-only in practice.  ⚠ CP2K TRAP: `SYMMETRY HEXAGONAL` rewrites a 120° cell to γ = 60° and re-reads SCALED (1/3,2/3) sites in it, a 3-coordinated start that KEEP_SYMMETRY then holds (the v1 DZVP and trim probes ended there: 3 bonds, gaps 1.42 / 4.33 eV); state Cartesian sites or drop the keyword Literature candidates (user 2026-11-22, reprints in `~/Code/reprints`, cited not committed): Cui, Doolittle, Graber, Yoder, phys. stat. sol. (b) 2026 (ABINIT LDA, HGH norm-conserving PPs: wurtzite a, c, c/a, u, elastic and piezo constants -- the closest recipe to ours, and ABINIT is built here, so a re-run separates basis from model); Nwigboji ... Bagayoko (user: "AlN-3 might be the best"; LDA, Gaussian orbitals grown by BZW-EF until the occupied energies stop moving: it does NOT relax (experimental a 3.112, c 4.982 Å, u 0.382), so its value is the PROCEDURE -- add even-tempered s/p/d shells to a GTH valence basis until a, c and u stop moving (their all-electron Al/N sets, exponents to ~1e4, do not fit a PP route); ⚠ converge on c/a and E, not the gap: its 6.28 eV LDA gap is the BZW-EF school's claim, mainstream complete-basis LDA gives ~4.2-4.5 eV); Ahmed & Sharma 2021 (mBJ-GGA, a 3.110, c 4.978 Å, gap 5.6 eV) · RELAXED LDA wurtzite AlN in the literature (`~/Code/reprints/AlN/`): Wright & Nelson PRB 51 7866 (1995, PW-PP) a 3.084 Å, c/a 1.604, u 0.3814; Bernardini, Fiorentini, Vanderbilt PRB 56 R10024 (1997, PW) a 3.077, c/a 1.619, u 0.380; Miwa & Fukumoto PRB 48 7897 (1993, mixed basis) c/a 1.605, u 0.381; Pandey, Zapol, Causà PRB 55 R16009 (1997, CRYSTAL periodic Gaussians, Al 4s3p2d, N 4s3p) a 3.099, c/a 1.61; expt a 3.110, c/a 1.601, u 0.382.  So LDA with d on Al gives c/a 1.60-1.62 and ours without d 1.505: missing d POLARIZATION WAS the lead suspect; the QE k444 result above shows the gap to experiment is the k MESH (c/a 1.598 at k444 with the same PPs), so the remaining question is only the low-q basis's own c/a error at a converged mesh | read the CP2K k444 free cell-opts `~/Code/cp2k-runs/AlN/cellopt/aln_k444_cellopt_{lowq,dzvp}` (launched 2026-11-22, Γ-centred 4x4x4, 36 points by k = -k: DZVP should give QE's 1.598, the low-q gap to it is the basis's own); the k222 TWIN lands as a same-model claim (controller 2026-11-22), and there is NO cold k222 relaxation gate (its target is a basis-trapped state of a poor model): the cold gate goes to k444 on DZVP after the geometry hold, when the per-point cost and the k-fold make 8x the k-points affordable; re-run the Cui et al. recipe in ABINIT (mpirun, --force-mpirun); if polarization fixes c/a, regenerate the low-q basis with a d shell on each species (valgen), else k444, else U · `doc/Records/OpenWork_History5.md` READY 5 (c) |

VERDICT (lane B 2026-11-22): CP2K free CELL_OPT at k444 (Γ-centred 4x4x4, 36 points; from experiment, trust radius 0.05 bohr, KEEP_ANGLES, `~/Code/cp2k-runs/AlN/cellopt/aln_k444_cellopt_{lowq,dzvp}`, about 2.1 h each on one rank) holds wurtzite on BOTH bases, next to QE's basis-free k444 result (a 3.0754 Å, c/a 1.5984, u 0.3825):
- low-q `valence_lowq_aln.bsd` (no d): a 3.0772 Å, c 4.9179 Å, c/a 1.5982, u 0.3838, E -24.2529451 (43 steps);
- DZVP-MOLOPT-SR: a 3.0820 Å, c 4.9324 Å, c/a 1.6004, u 0.3822, E -24.3224853 (24 steps).
So the low-q basis's c/a 1.505 at k222 was the k MESH (the run WARNS k mesh COARSE), not the missing d: at a converged mesh the low-q basis is within 6e-4 Å / 2e-4 in c/a / 1.3e-3 in u of the plane-wave answer, DZVP within 0.2 % in a.  Both sit in the LDA literature band (c/a 1.60-1.62, u 0.380-0.381).  No basis regeneration is needed; the Cui et al. ABINIT re-run is not needed to separate basis from model.  Remainder (OpenWork §3, the AlN k444 row): the cold relaxation gate at k444 after the geometry hold, and the user's U-on-N/Al question.
## ✅ libxc functionals' f_xc is a finite difference (closed 2026-11-22, lane A, 3bb0f13f8)

| [G8] **libxc functionals' f_xc is a finite difference: call `xc_lda_fxc`** (user 2026-11-15, from the DFPT hand-derivative survey) | Our LDA functionals' f_xc is Enzyme's (Slater, VWN; lane B 6a95ce87f), but `Libxc_LDA` inherits the base `ExFunctional::GetFxc` four-point FD of its own `GetVxc` (`src/Hamiltonian/Internal/ExchangeFunctional.C:80`).  Enzyme cannot help (it differentiates only bodies it can see, and libxc is external); libxc provides the analytic kernel.  Next action: override `Libxc_LDA::GetFxc` with `xc_lda_fxc` (spin-native, 3 components ↑↑/↑↓/↓↓ under XC_POLARIZED), gate it against the FD default and against our Enzyme VWN on the same functional ID; then the base FD default has no production user and moves to the test tree (LinearResponsePlan D6's rule).  Matters only for a response run on a libxc functional.  (`FermiOccupancy::ResponseWeight`'s hand f′ = −f(1−f)/kT stays as is: exact for Fermi-Dirac, user 2026-11-15.)  Record: `doc/Records/LinearResponsePlan.md` (H3, §5d).  The user's 2026-11-19 ruling (GGA row) confirms the direction: libxc's own derivatives, each checked by a short FD unit test. |

Done: `Libxc_LDA::GetFxc` (`src/Hamiltonian/Internal/Imp/Libxc_LDA.C`) is libxc's analytic kernel, split as `GetVxc` is: an exchange id is
channel-separable, f^σσ = 2 v_x'(2ρ_σ) from the scalar `xc_lda_fxc` and no cross term; any other id reads the XC_POLARIZED `v2rho2`
(↑↑, ↑↓, ↓↓), at ζ = 0 too (the scalar call gives only (f^↑↑ + f^↑↓)/2).  A clamped (negative) channel and a vanishing density answer 0.
With that, the base class's four-point difference had no production user (Slater and VWN are Enzyme's, the composite sums its parts), so
`ExFunctional::GetFxc` is PURE: a new functional states its kernel, and the finite difference lives in the test tree as each kernel's gate
(LinearResponsePlan D6's rule).  Gates (`UTHamiltonian XCKernel`): `Libxc_FxcIsTheDerivativeAndSymmetric` (ids 1, 7, 12, 20 against a
six-point FD of the wrapper's own v, 1e-6 relative), `Libxc_FxcEqualsTheEnzymeKernelOfTheSameFunctional` (libxc VWN5 = our VWN5 to 1e-7,
libxc Dirac = Slater 2/3 to 1e-12), `Libxc_ZetaZeroCollapseAndClamps`.  libxc is built with FXC (`DISABLE_FXC OFF` in both the tree's and
the shared prefix's cache).  No production run moves: only a response run on a libxc functional reads this kernel.

## ✅ A deck run's report drops its setup's policy rows (closed 2026-11-22, lane A, 296c58092)

| [G5] **A deck run's report drops its setup's policy rows** (lane H, 2026-11-19, found writing the forceComplex retirement's FD gate) | A Γ Si deck (`GPW_Si.Γ_U_FiniteDifferencePlansComplexBlocks`) prints `[policy] every Bloch block COMPLEX ...` (Ansatz) and the coarse-k WARN (KSampling) on the console, but neither row is in `report::GlobalReport()` nor in the deck's revision record: the filed run (`Si_diamond.r001@...`) holds only DegenerateLevelFill, SCFRecipe and hamiltonian/PPFittedFunctional.  Suspected, not yet traced: the setup is resolved outside the run's `report::Begin(stem)` scope (`Imp/Deck.C` has a `"<structure> resolve"` Begin and the run's own), so its rows land in a report that is not filed with the run.  Breaks "every policy reports itself" for every setup-time policy of a deck run (Ansatz, KSampling, XCRhoPolicy, BasisCoverage, ...); `SolidSetup.APlannedResponseBuildsEveryBlockComplexAndSaysWhy` passes only because it opens its own `report::Run`. | resolve the deck's setup INSIDE the run's report scope (the run sequence decides the nesting, never the path), then assert the Ansatz row in the FD gate above · `src/Calculation/Imp/Deck.C` (Begin at ~1564 and ~1602, `SetupOf`) |

Done: the suspicion (the setup resolved outside the run's report scope) was wrong: `deck::Run` resolves the setup inside `report::Begin(stem)`,
and a probe showed the Ansatz row written into `Si_diamond.r001`'s `policy` array at depth 1.  It was ERASED later: `ResolveGpwPoint`
(`src/Calculation/Imp/SolidCalculation.C`) opened `report::Scope("policy")` > `"symmetry"` for the imposition, and `Scope` re-typed the
existing `policy` ARRAY to an empty object; the next `policy::Report`'s `Row` re-typed it back to an array, erasing the symmetry object in
turn.  So EVERY solid run (deck or facade; `SolidSetup.APlannedResponse...` passed only because it opens its own run) lost its setup-time
rows (Ansatz, KSampling, XCRhoPolicy, BasisCoverage, ...) from the report while the console printed them, and the GUI's `policyinfo` never
listed them.  Fix: the imposition reports under `symmetry` at the run level, and `report::Row` / `report::Scope` THROW (`std::logic_error`)
when the key already holds the other type instead of re-typing it silently.  Gates: `GPW_Si.Γ_U_FiniteDifferencePlansComplexBlocks` now
asserts the Ansatz row; `UTCommon Reporting.ARowAndAScopeCannotShareAKey`.

## ✅ `Molecule(const Structure&)` is IMPLICIT, so any abstract structure converts silently to a molecule (closed 2026-11-23, lane H, b59addbf8)

The row as it stood:

| [G3] **`Molecule(const Structure&)` is IMPLICIT, so any abstract structure converts silently to a molecule** (lane H 2026-11-22, V-MESH-FACTORY step 4b) | The first port of `CreateIntegrationMesh` to the by-type `MakeMesh` compiled clean with 16 calls that took an abstract `Structure` and meshed it AS A MOLECULE, a unit cell among them. Step 4b deleted `MakeMesh(const Structure&, ...)` as a guard, but every other by-type overload on `Molecule` has the same hole. | make the constructor `explicit` (a `qchem.Structure` HUB change: needs the user's ruling), then fix whatever stops compiling · `src/Structure/Structure.C` (class Molecule), guard in `src/Structure/MeshFactory.C` |

Done: USER RULING 2026-11-23 ("I agree yes"): the constructor is `explicit` (one word on the `qchem.Structure` hub, snapshot regenerated).
Step 4b's deleted `MakeMesh(const Structure&, ...)` guards were removed in the same commit: an abstract `Structure` now finds no viable
overload, and the error lists the concrete candidates.  The conversion was quietly in use at three test sites (Response `Water()`, twice;
M_Calculation's moved-water restart), each a `Molecule` seen through the abstract face; no library code relied on it.

## ✅ D-RUNPOLICY-LEAK (closed 2026-11-23, lane B, 18d936e64)

| **D-RUNPOLICY-LEAK: a molecule or atom run takes the density route the LAST SOLID installed** (lane B, 2026-11-23, found writing `doc/Records/RunPolicyOnTheRun.md`) | Only `SolidSetup::Resolve` installs a run policy (process-wide `SetRunPolicy`), and the orbitals build every iteration's density through `DefaultRhoRoute()`, which reads it.  So after a `cp2kCompat` solid in the same process (a GUI session, a test binary) a molecule runs the Direct ρ route where its own default is the factored one.  The route is `movesState`.  Gate: `RunPolicyLeak.AMoleculeAfterACP2KCompatSolidKeepsItsOwnDensityRoute`, on the root CMakeLists `QCHEM_KNOWN_RED` list | Group E of the run-policy design note, as the user ruled it (2026-11-23, E2′): each setup builds a `DensityMaker` holding its resolved `RhoRoute` and the orbitals call it; take the gate off the knownRed list when it goes green · `doc/Records/RunPolicyOnTheRun.md` §4 |

Done: group E of `doc/Records/RunPolicyOnTheRun.md` (the user's ruling 2026-11-23, E2'): each setup builds a `ChargeDensity::DensityMaker` holding its resolved `RhoRoute` (a solid's from its policy, reported as policy `DensityRoute`; a molecule's and an atom's the factored default), the facade builds the wave function with it, and `TOrbitalsImp::MakeChargeDensity`, the seed and a restart make their block densities with it.  `DefaultRhoRoute()` and its process-wide read are gone.  Gate `RunPolicyLeak.AMoleculeAfterACP2KCompatSolidKeepsItsOwnDensityRoute` (H2 HF/DZVP before and after a cp2kCompat Si setup: every block factored) went green and left the knownRed list.


## ✅ The density ball's O tail outruns the pilot (closed 2026-11-24, lane A, the absolute pair routing)

| [G2] **The density ball's O tail outruns the pilot: O₂ in a 16-bohr box is NOT SETTLED at cutoffFactor 16** (lane A, 2026-11-02; remainder of the two auto-ball rows closed today) | Hartree against twice the ball at fixed D: 1.5 Ha, 4.7e-3, 2.3e-4, 1.1e-4 at cutoffFactor 2, 4, 8, 16 -- the last ratio ~0.46, not the e^{-G_b²/4p} fall of a Gaussian density; the pilot's four rounds end OVER (2e-5 target) and keep 16.  The energy is 0.11 mHa from CP2K's converged −29.998767 (was 106 mHa before the ball was judged), so the residual is ~1e-4.  `GPW_O2Box.Γ_Imp_M3_Pulay_PilotSizesTheRaster` pins `settled == false` | find what the slow tail is (a non-Gaussian density piece, the PP core in the collocated charge, or the reference's own grid) before raising `kPilotRounds`; when it settles, flip the pin · `src/Calculation/Imp/SolidCalculation.C` (CalibrateRasters, the ball block), `IntegrationTests/GPW/Boxes.C` |

Done: the slow tail was the RELATIVE pair rule (req = s·ecut₀·p/2α_max), whose level choice scaled with the ball's own ecut₀: doubling the ball re-routed the pairs and the audit read the routing change as ball error.  Under the absolute routing (ecut ≥ 2 p ln(1/ε), `PairRoutingEcut`) the O₂ box's ball reads 0.42, 7.2e-3, 9.9e-12 Ha at cutoffFactor 2, 4, 8 (was 1.5, 4.7e-3, 2.3e-4, 1.1e-4 at 2..16): it settles on 8 in 3 rounds, 22 re-convergence iterations (was 4 rounds, not settled, 37).  The Si geometry pilot (`SolidSession.SessionSizesItsRastersOnMatrixElements`) likewise: 8.8e-5 / 5.3e-5 / 2.6e-10 at 2 / 4 / 8.  The stated-grid O₂ panel case now states cutoffFactor 8, x 19.20; E −29.9988878897, 0.121 mHa from CP2K's converged −29.998767 (the auto-densityEcut residual).
## ✅ NiO restore panel anchor moved 1.28 μHa (closed 2026-11-24, lane S: the k-fold 3c973a2b8, re-pinned)

| **NiO restore panel anchor moved 1.28 μHa** (controller 2026-11-24, from lane B's RunPolicy panel): `GPW_NiO.k222_…_Saved_RestoresOnItsOwnHistory_Panel_Long` first iterate −106.351421842746 vs pin −106.351423122 (1.28 μHa), E −106.351425491911 (1.24 μHa); main 2aa2c73e reproduces it to 1e-12 without lane B, 4 threads = serial.  Last green panel main-3b4e8112 (2026-11-20); 19 landings since ran no panel.  Listed in QCHEM_PANEL_RED; gate NOT loosened | lane S bisects 3b4e8112..main (first suspect 9a415ecf7, the δ Coulomb default) and re-judges per `doc/Pins.md` pin 10 against an independent route; then fix or re-pin, and take it off QCHEM_PANEL_RED · log `~/Code/qchem6-runs/anchors/main-2aa2c73e_nio4t.log` |

Done (lane S 2026-11-24).  First-parent bisect of the one case over 3b4e8112..main (4 threads, heavy lock): every landing through
b03c0efc5 gives first iterate −106.351423121668, E −106.351426728199 (the δ Coulomb default 9a415ecf7 among them, cleared); the
first bad commit is **3c973a2b8, the merge of lane A's k-fold (72dca4b7a)**: −106.351421842746 / −106.351425491911, a move of
+1.279 / +1.236 μHa, still 11 iterations, Ni moment 1.376.  Mechanism: the k-fold collocates all k-blocks in one box walk, so the
D-aware collocation screen (densityEps) rules on |Σ_b P^b(R)|, the quantity summed, not block by block -- a screening-tolerance move,
the same kind lane A re-judged on MnO IonicSAD.

Pin 10 independent route: the same deck at HEAD with the screen 100x tighter (`solid.tolerances.densityEps` 1e-12) gives first
iterate −106.351421694882, E −106.3514253456 (11 iterations, AFM-II held).

| | first iterate − tight | E − tight |
|---|---|---|
| new, k-fold at densityEps 1e-10 | 148 nHa | 146 nHa |
| old pin, pre-k-fold | 1.427 μHa | 1.383 μHa |

The new value is ~10x closer to the screen-converged answer: the old pin carried a 1.4 μHa screening error the k-fold removed (MnO
showed the same, 60 vs 506 nHa).  Verdict: a correction, not a regression.  Re-pinned to −106.351421843 / −106.3514254919, gate
±1e-8 kept (a did-it-move anchor inside the default screen's ~150 nHa residual); the test comment's old "independent route" (the cold
run's −106.3514267289, computed at the old screening, so carrying the same bias) is replaced by the tight-screen route.  Off
QCHEM_PANEL_RED.

## MnO ordering at Γ/SR: the row as it stood before the re-scope (2026-11-24, lane B, controller tasking)

The gate it named, `GPW_MnO.Γ_Shub_Pol_Smear_Ordering_Long` (KNOWN RED since 2026-11-09, asserting AFM-II below FM), is re-claimed as
`GPW_MnO.Γ_Uni_Shub_Pol_Smear_CP2K_Long` (FM − AFM-II against CP2K on its own model) and is off `QCHEM_KNOWN_RED`; the live row keeps only the
physics question, deferred.  The row verbatim:

| **MnO ordering at Γ/SR: FM lies BELOW AFM-II** | **LARGELY THE V_short IMAGE BUG (2026-10-23): with the BuildOpTerms fix the gate gives E_AFM −61.35052 / E_FM −61.35215, FM below by 1.63 mHa (was 38.15; the later Ewald fix shifts both arms by the same −47.24 mHa → −61.30328 / −61.30491, difference unchanged) -- matching CP2K on the comparable span (VA: FM below by 1.46); CP2K's 136-function SR has AFM below by 8.87 mHa, so what is left is the span question (row "The 136-function span").**  Previously: KNOWN PROBLEM (user 2026-10-04: "FM lower than AFM is a known problem; we probably need a denser k mesh and/or DFT+U to fix it"). MEASURED 2026-10-04 (deck-run AFM arm = the hand-built anchor to 1e-8; both arms imposed, SR basis, Γ, kT 5e-3, Kerker+Pulay 8): E_AFM-II = −61.414547, E_FM = −61.452697 Ha ⇒ **FM 38.15 mHa LOWER** (site moments Mn +4.73, net +10.0), against CP2K's AFM-II −61.470570.  The old `gpwprobe mno` check "AFM-II is the LSDA ground-state ordering" asserted the opposite; the gate is now `GPW_MnO.Γ_Shub_Pol_Smear_Ordering_Long`, run KNOWN RED (root CMakeLists `QCHEM_KNOWN_RED`, since 2026-11-09; it had rotted while disabled -- siteSpins unstated).  Suspects: a 2-f.u. Γ-only cell cannot carry the superexchange (the AFM-II energy needs k-sampling), and the 56 mHa AFM offset to CP2K (SR/Becke/fit); FM has no CP2K number.  The true-Mn²⁺-seed order LOSS (2026-10-23) is gone on the fixed code (re-measured 2026-10-27: IonicSAD and SAD converge to the same AFM-II state, −61.3032807795). | next: shrink this row to the span remainder; the AFM/FM pair on a denser k mesh (`kmesh:[2,2,2]`) and with DFT+U (a deck each) only if the span row does not explain the CP2K-SR sign; re-enable the gate when the ordering is right; FM arm in CP2K for an oracle · record `doc/Records/EnvKnobInventory.md` §10 |
## ✅ A per-orbit consumer of the molecular mesh fold (closed 2026-11-24, lane H, 9a7da63a1 · e65f2514d · 765aa19f2 · ad206b559 · 52ccafb07)

The row as it stood:

| **A per-orbit consumer of the molecular mesh fold: the cost lever V-FOLD-NEUTRAL did not buy** (lane H 2026-11-23) **SCHEDULED 2026-11-24 to lane H, next** (user, accepting the fold built-not-engaged: "yes, as long as the work required to properly use it is scheduled"; plan lane-h-per-orbit-consumer-plan.md, steps 1-5, δ Vxc fit only, Gaussian/Multipole stay unfolded with a policy row) | The molecular XC mesh is now invariant under H, the D2h-type subgroup (V-FOLD-NEUTRAL step 2, `9fb57e3e7` / `716754718`).  Its orbit fold is BUILT (`FoldOrbits(Molecule)`) but NOT ENGAGED on any run: a folded mesh has no geometry gradient and no GGA gradient rotation, the solid's limits too.  Even engaged, the fold would be consumed in one place only: `DensitySampler` star-averages ρ.  `DeltaFit_IBS` still has one δ per POINT, so no work drops.  Lane S counted the lever: an Oh orbit fold is 34-39× on SF₆/TeF₆ (δ Coulomb), and H = D2h is ≤ 8× | Accumulate Σ_orbits q_o A(rep), then symmetrize the n×n matrix once (or form ρ / v_xc at representatives only).  This needs ρ invariant under the folded group, which holds on a SALC-imposed run.  Engaging the fold (MoleculeSetup MeshSymmetry: `averages` true on an imposed LDA run) also needs the folded mesh's weight derivative (forces), or a policy that forgoes forces on such runs.  Read lane H's design note §6.1 (side-session notes `lane-h-V-FOLD-NEUTRAL-design.md`) and `lane-s-ij-delta-measurement.md` |

Done (plan: side-session notes `lane-h-per-orbit-consumer-plan.md`, steps 1-5):
- **The key fact.** An imposed run works in a SALC basis, so every δ-route XC integrand (ρ, v s_i s_j, |∇ρ|², ∇ρ·∇(s_i s_j)) is
  H-invariant pointwise, and ∫f = Σ_o W_o f(rep_o) exactly.  No ∇ρ rotation is needed; GGA rides the same route.
- **Step 1 (9a7da63a1):** `FoldedMesh`, a representatives-only view (points, orbit weights W_o, owner sites, per-op site action).
- **Step 2 (e65f2514d):** the δ Vxc fit over the representatives.  `FoldAudit.OnePointPerOrbitIsExactOnAnImposedRun_*`: |ΔE| ≤ 8e-13,
  max|ΔH| ≤ 9e-14 on H₂O (LDA, PBE) and CH₄ (LDA); O₂ triplet LSDA and PBE twins are `_Long`; a free run is refused.
- **Step 3 (765aa19f2):** the XC geometry gradient on the representatives: the parent's weight response contracted with |o|e_o, then
  projected onto A1 through the site action (the virial likewise).  `HamiltonianForces.TheFoldedXCForceIsTheUnfoldedOne`: 8e-15 on H₂O
  LDA, 2e-13 on the O₂ triplet.
- **ad206b559:** a V-FOLD-NEUTRAL step-2 defect found here: every SF₆ DFT run (free or imposed) threw, because the orbit-weight check
  measured |Δw|/w and points with a Becke partition P ~ 1e-26 amplify roundoff past 1e-10.  The check now measures the partition's
  absolute spread; gate `MolecularPointGroupMesh.SF6OnARaisedMeshPassesItsOrbitWeightCheck` (1.0M points).
- **Step 4 (52ccafb07):** `MeshSymmetryAt` engages the fold on imposed DFT runs with the δ Vxc fit (Auto or Delta); free runs, HF and the
  Gaussian/Multipole fits stay unfolded, each with its reason in the MeshSymmetry policy row.  Timings: `doc/Benchmark.md` §10.
- Follow-ups logged in `doc/OpenWork.md` §3: the δ-fit Hartree's full δ, the non-δ fits, a quiet-box re-measure, the test helper's
  relative weight check; the full-G mesh row stays open.

## ✅ PulayDMixer's DIIS matrix was the Δρ noise floor (closed 2026-11-25, lane B, 06ac2c175)
The row as it stood:

| **Δρ noise floor ~3e-8 on the NaF plane-wave SCF** (user 2026-11-24) | `HamiltonianStress.OnPlaneWavesNaFsStressIsQEs` plateaued at Δρ 2-4e-8 from iteration 14 (E constant to 1e-14) and met its 1e-8 gate by a lucky sample at iteration 30 (it timed out under contention).  3e-8 is ~1e5 above double roundoff, so a code TOLERANCE sets it.  User: plateaus can break later ("how to distinguish??"), so NO runtime stop heuristic: E is second order in δρ, so E-flatness cannot tell a noise floor from a slow mode.  Test gate set to 1e-7 meanwhile (14 iterations, every σ within 4e-9 of QE) | Lane B when free: (1) find the source by tightening candidate tolerances one at a time (diagonalizer, screening, Pulay conditioning, fit); (2) derive a rigorous floor bound from the settings, kept apart from any calibration, and refuse/warn a gate below it at SETUP (policy layer); (3) optional report-only health column (successive-residual correlation) · ForceFacade.C PWStressParams |

**Verdict (step 1, the source).**  Not a tolerance: no candidate tolerance moved the plateau.  `PulayDMixer` (`src/ChargeDensity/Internal/LinearMixer.C`,
since 1d0ccd9d7) held D_in and D_out and formed B_ij = <R_i,R_j> bilinearly, <out_i,out_j> - <out_i,in_j> - <in_i,out_j> + <in_i,in_j>.  These are four terms of
size ||D||_F^2 (16 on NaF) whose difference is ||R||^2.  B's absolute roundoff, about gamma_m ||D||_F^2 with gamma_m ~ sqrt(m) u (m = 473^2 elements,
u = 1.1e-16), is ~8e-13; 5e-13 was measured, and B_nn came out NEGATIVE.  That swamps ||R||^2 once ||R||_F < ~9e-7.  The DIIS coefficients then turn to
noise and Δρ/N (about 0.1-0.14 ||R||_F here) stalls at 2e-8 .. 8e-7: under a 1e-8 gate the SCF hit its 100-iteration cap.  The fix holds the residual
R = D_out - D_in, formed once.  B's error is then RELATIVE (|dB_ij| <= gamma_m ||R_i|| ||R_j||), the mixed input Sum c D_in + alpha Sum c R is
algebraically the same, and the memory is unchanged.  NaF PW falls geometrically to Δρ 3.9e-13 at iteration 21 with E unchanged (-22.330601985225).
`HamiltonianStress.OnPlaneWavesNaFsStressIsQEs` is back on PWStressParams' 1e-8 gate (15 iterations).  Logs:
~/Code/qchem6-runs/NaF/laneB_drho/{pw_bilinear,pw_explicit,pw_fixed}.log.  Sweep: side-session note laneB-READY-drho-noise-floor.md.

**Steps 2/3 (the setup bound, the health column): CLOSED by the user, 2026-11-25, verbatim: "Yes, neither".**  With the residual held, the floor is
set by forming R itself, ~u ||D||_F (Δρ ~1e-16).  A setup refusal of a gate below it, or a report column watching for it, could never trip.

## ✅ Grid-pilot beta-test findings on Li -- (c)'s remainder (closed 2026-11-25, lane H)

Measured on main f32563c04 (+ lane H's first-iterate floor, which does not touch the XC route), box load ~22.
- `GPW_LiF.Γ_Becke_XCMeshAuditReadsTheCurvatureError_Long` (Li q1, Γ, the mesh STATED as `cellKind Becke` = (nR 40, Lebedev 29)): the
  pilot judges both axes of the energy run's Becke mesh.  Angular L29 vs L35: |dE_xc| 5.1e-6 / 4.8e-6 (meets 2e-5).  RADIAL nR 40 vs 60:
  7.2e-5 / 6.6e-5 (OVER).  The mesh is stated, so it is honoured and the pilot says NOT SETTLED (a WARN, pin 31: a stated choice is
  warned, never substituted).  postSCF xcMeshAudit vs (80, 48 GL): dE_xc -6.7e-5, max|dH_xc| 2.4e-4.  The gate passes (it records ok=false).
- The same dx = 0 deck with `xc.mesh.cellKind Auto` (`~/Code/qchem6-runs/LiF/xcauto/`): round 0 climbs (40, 29) -> (60, 35) in 2 raises
  (radial 60 vs 80: 2.8e-6; angular 35 vs 41 GL: 2.0e-6), round 1 confirms both axes (2.0e-6 / 2.3e-6), SETTLED.
- So the default (an unstated mesh) meets eps; nothing is left for the energy run's angular axis.

Original row: | **Grid-pilot beta-test findings on Li (lane H, 2026-11-03)** | (a)-(d) FIXED (2026-11-05, 2026-11-07 b1f150ac8), (e) FIXED 2026-11-08 (lane A d54bec926); `doc/Records/OpenWork_History5.md`. RE-MEASURED 2026-11-07 (main 09eb3caa, bcc q3 aug, 4 threads, `~/Code/qchem6-runs/Li/mu/pilot2/Li_bcc_q3_aug_pilot.log`): 6,056 s wall against the old 22,010 s (3.6x; the old run's PP predates the Hermite3 fix, so not like for like), peak RSS 4.7 GB, Etot -7.366083108 Ha.  By phase: setup 753 s; SCF 406 s (11 iterations); audit round 1 1,284 s (x+8 reference 742, density ball x2 542); re-convergence at x 5.753 (rebuild 600 s + SCF 708 s, 6 iterations); audit round 2 2,054 s (1,072 + 982); the postSCF gridAudit REUSED the pilot's last round (5 s, was 2,460 s); xcMeshAudit 60/35 245 s.  The audits are 55% of the run, and the largest bucket is the reference bases' short-range local PP lattice sum (2,610 s over 432 calls, 6 s each). Left: (c)'s remainder, the q1 solids' auto-chosen 512-point Uniform XC mesh the pilot calls converged while Becke 60/35 differs by 26-35 μHa (the ε row's known miss 1) -- ok now means ≤ the run's target, so `GPW_LiF.Γ_Becke_XCMeshAuditReadsTheCurvatureError_Long` records ok=false (|dE| 7.4e-5 / 6.7e-5 vs 2e-5: the energy run's Becke angular mesh is not piloted) | (c): pilot the energy run's Becke angular mesh, or record the miss · `src/Calculation/Imp/SolidCalculation.C` |
## ✅ Folded molecular runs: the mesh pilot folds every candidate mesh (closed 2026-11-25, lane H, 6c9fe9d68 · 7f441e356)
The row as it stood:

| **Folded molecular runs: the mesh pilot folds every candidate mesh** (lane H 2026-11-25; the δ-fit Hartree fold's phases A and B landed, 791bfaed5 + f5646d993 + 6c9fe9d68) | The δ-fit Hartree now runs on one point per orbit end to end: phase A fits on the representatives (`FoldedCoulomb`), phase B solves the radial Poisson there too (`RadialPoissonCoulomb::MakeOnRepresentatives`: the representatives' moments and transposed synthesis group-averaged over the fold's `SiteMultipoles::ChannelAction`, the synthesis read at the representatives only; exact to 4e-14).  SF₆ D2h, same loaded box: the Poisson 0.56-0.60 s/call on the representatives vs 8.8-9.9 s on the full mesh (about 15×; 2.2 s on a quiet box).  What remains: the molecular mesh pilot builds and FOLDS every candidate mesh it climbs (14 folds, ~22 s on SF₆), where only the settled mesh is used folded | fold only the mesh the pilot settles on (or fold the candidates lazily), gate = the pilot's choice and the run's energy unchanged, SF₆ setup time · `doc/Benchmark.md` §10 "Molecular mesh fold", side-session notes `lane-h-delta-hartree-fold-design.md` §7 |

- **Phase B (6c9fe9d68):** the δ-fit Hartree's radial Poisson runs on the representatives (`RadialPoissonCoulomb::MakeOnRepresentatives`),
  about 15× per call on SF₆.  Numbers: `doc/Benchmark.md` §10 "Molecular mesh fold".
- **The pilot's folds (7f441e356):** "fold only the settled mesh" was the WRONG fix.  The pilot's reference Hamiltonians are evaluated on the
  folded candidate meshes, and folded evaluation is the cheap one (SF₆ Poisson 0.6 vs 9 s, the rest of a refresh 0.3 vs 3.6 s), so the
  candidates stay folded.  The waste was the fold REPEATING the image search that `MakeMesh(Molecule, ops)`'s invariance check had just
  done (a second `PointIndex`, n × |ops| queries: 29% of building SF₆'s pilot-raised 1.0M-point mesh).  The check now records its matches
  and `FoldByImages` partitions them; the `MeshMaker` hook became `MakeFolded(mp, ops)`.  SF₆ LDA, `FoldTiming` harness, box load 17-19:
  14 folds 0.060 s/call (0.83 s) vs 1.567 s/call (21.9 s) at load ~16 before.  FoldAudit and the folded force unchanged to the digit.
- What remains of a candidate mesh's cost: the build's own Becke partition recompute in the invariance check (29% of build + fold), and
  the XC-mesh Φ tables (x112 calls, 7-18 s on SF₆ depending on load).  Neither is logged as a row: the check also guards member points
  (a wrong edge op), and the Φ tables are per Hamiltonian by design.

## ✅ `REFUSED ON RESOURCES` reads page cache as used memory (closed 2026-11-27, lane B, 0ed6e0df0)

**Ruling (user, 2026-11-27, via the controller; option B, "Fixed limit"):** refuse against the deterministic limit (`QueryMemoryBudget`:
the nearest cgroup memory.high / memory.max, else MemTotal) less this process's own resident non-file memory, and WARN on the live,
cache-fixed figure.  Both go under the run report's `policy` scope.  Rejected: (A), the whole scope live (the verdict depends on which
tests ctest schedules beside the run), and (C), the run's share (limit / processes, depends on -j and refuses a small run beside idle
neighbours).  A neighbour squeeze is memsafe's job (it swaps and throttles); the cost is that a run that cannot fit beside its
neighbours crawls instead of being refused.

**What changed** (`src/Calculation/{AuditFootprint,ERI4MemoryPolicy}.C`, `Imp/AuditFootprint.C`):
- The cache half: `QueryAvailableMemory` reads the scope's `memory.stat` and counts `inactive_file + slab_reclaimable` as reclaimable
  (active_file stays used, MemAvailable's conservative half): live = limit - max(0, current - reclaimable).  Without memory.stat it keeps
  the old figure and its source says "no memory.stat: page cache counted as used".  Every live reader gets this (PhiTables,
  CheckCoulombFit, the A1 cost line); those three still only warn.
- The neighbour half: `ResourceRoom` = { limit, own (RssAnon + RssShmem from /proc/self/status), live }.  `Fixed()` = limit - own,
  clamped at 0; `Warn()` = min(fixed, live).  REFUSE when the band's low end exceeds `Fixed()`; WARN when its high end exceeds `Warn()`.
  The audit reference (pilot, gridAudit, xcMeshAudit) and the ERI4 door use it.  The message and the report print both figures with their
  sources.  Report keys `availableBytes` / `availableSource` became `fixedRoomBytes, limitBytes, limitSource, ownBytes, ownSource,
  liveBytes, liveSource` (no reader in the GUI, pybind, scripts or CLIapps).

**Measured:**
- `GPW_MnO.Γ_Shub_Pol_Smear_IonicSAD_eqSAD_Long` under `memsafe -H 3G` (lane S: refused at 0.66-1.27 GB with "0.00 GB available"): runs,
  no warning, ends at its anchor -61.3031871333 to the digit, peak RSS 1.82 GB.
- `GPW_MnO.k222_Shub_Pol_Smear_CP2K_Long` under `-H 9G` (refused on the last panel at 2.78-5.36 GB with 1.88 GB available): WARNS (the
  reference needs 3.95-7.60 GB; fixed room 6.76 GB = 9.66 less own 2.90; live 6.74 GB, reclaimable 0.00 at that moment), settles on
  (80, L35) and passes, peak RSS 6.29 GB.
- Landing sweep (short + long, QCHEM_OPENMP_THREADS=4): the refusals and warnings are the same as main's sweep (the four deliberate
  PB-scale / stated-zero refusals, one warning), so no run changed route.

Original row:

| **`REFUSED ON RESOURCES` reads page cache as used memory** (controller, 2026-11-27, at the lane H range-check landing 902b1b8c) | `AuditFootprint.C` sizes what a run has as cgroup `memory.high − memory.current` (else MemAvailable).  `memory.current` includes the scope's page cache, which the kernel reclaims on demand, and under `scripts/memsafe ctest -j3` the three tests share ONE scope, so a refusal depends on what the neighbours and the cache hold at that instant.  The panel then refused three runs that fit (`GPW_NaF.k222_RelaxesToCP2KsCell_Long` 0.40 GB 'and 0.00 GB is available', `GPW_Si.k333_RelaxesToCP2KsCell_Long` 2.5-4.9 GB at 0.00, `GPW_TiO2.k222_Pol_Smear_Kerker_Pulay_Converges_Panel_Long` 5.5-10.5 GB at 3.02); the previous panel (88c52967) ran all three.  A refusal must be deterministic for the run, not for the box's moment (priority 1) | count reclaimable memory as available (subtract `memory.stat` file / inactive_file from `memory.current`, as MemAvailable does for the host), and state in the refusal which figure it used; decide with the user whether the budget is the scope's or the run's own share of it · `src/Calculation/Imp/AuditFootprint.C` (lane B, author of the resource refusal d54bec926 / cf9d7cfdb) |

## ✅ A panel case's resource check reads a SHARED scope (closed 2026-11-27, lane B, 0ed6e0df0)

Closed by the same change as "`REFUSED ON RESOURCES` reads page cache as used memory" (above; user ruling 2026-11-27, option B).  Of the
row's three remedies it is the third: the audit's admission reads its OWN process against a deterministic budget.  The REFUSAL compares
the band's low end with the fixed room, `QueryMemoryBudget` (the scope's memory.high / memory.max) less this process's RssAnon + RssShmem.
So a neighbour in the same memsafe scope, at its setup peak or not, no longer decides it, and neither does page cache.  A per-test scope
and a -j1 panel are not needed.

What is left is by design, not a defect:
- The WARNING still reads the live figure (limit less the scope's non-reclaimable usage), so whether a run warns can depend on its
  neighbours.  It only warns; the run goes ahead.
- A run that fits its fixed room but not beside its neighbours now crawls under memsafe (swap, throttle) instead of being refused.  The
  ruling accepts that cost.
- The THIRD occurrence (TiO₂ ALONE under `-H 6G`, 2.38 GB headroom at pilot round 1 against 2.88-5.54 GB) was never a scheduling effect:
  the run's own footprint plus its reference exceed the cap.  Under option B it is still REFUSED (fixed room 6 GB less its own ~3.6 GB,
  below the 2.88 GB low end), which is the right answer.  It passes under -H 8G.

Original row:

| **A panel case's resource check reads a SHARED scope** (controller 2026-11-14, S3a landing) | The audit's admission headroom is `memory.high − memory.current` of the WHOLE memsafe scope, which holds both `ctest -j2` panel cases.  `GPW_TiO2.k222_Pol_Smear_Kerker_Pulay_Converges_Panel_Long` was REFUSED ON RESOURCES at pilot round 1 (2.28 GB available, needs 2.88-5.54) because the MnO2 neighbour was at its setup peak; alone it has 5.2 GB and passes, and S3a costs +30-50 MB (lane H's solo A/B).  So a panel verdict can depend on test scheduling.  SECOND occurrence 2026-11-14 (S4 landing): `GPW_MnO2…ConvergesThroughARefusedFirstIterate_Panel_Long` refused at 0.58 GB headroom, finished NOT SETTLED at −3.5e-4 Ha off; alone it passes with 0 moved.  THIRD 2026-11-15 (lane B, ion seed library): TiO₂ refused in the -j2 panel (2.57 GB) and AGAIN ALONE under `memsafe -H 6G` (2.38 GB headroom at pilot round 1: the run's own footprint is in the same scope), and passed alone under `-H 8G` with energy and iterations identical to main-a7da749a, so -H 6G no longer fits this case even solo | Decide what the panel should measure: a per-test scope (memsafe per ctest test), a panel at -j1, or the audit's admission reading its OWN process (RSS) against a stated budget · this row |

## ✅ The default Becke energy climb refuses TiO₂ k222 on resources (closed 2026-11-28, lane B selector A)

The row's next action was "re-measure the default route after selector A (uniform first should avoid the climb)".  It does.  The panel
case's own deck (`decks/campaigns/TiO2/tio2_k222_q222_littleGroupGate.json`, postSCF dropped, grids UNSTATED, the default accuracy) on main
8b37c715f + selector A, `QCHEM_OPENMP_THREADS=4`, `memsafe -H 9G`: policy SolidXCRoute picks the uniform route (343000 vs 72480 points),
the pilot SETTLES after 2 re-convergences on x(density, V_long, XC L0) = (0, 0, 12.04) at the 6e-5 Ha target, 33 re-convergence
iterations, 720 s wall, peak RSS 1.55 GB.  E = -71.3095335767 against the panel case's stated-Becke point -71.3095597901 (main's
pilotxc panel): 26 μHa, inside the target (pin 10, the two routes judged against each other).  Log:
`~/Code/qchem6-runs/anchors/selA/tio2_A.r2.log`.

Left by design: a run that STATES the Becke kind alone still climbs that mesh and can still be refused on resources; that is the
resource policy doing its job, not this defect.  The panel case keeps its stated grids (its claim is the SCF recipe).

Original row:

· **The default Becke energy climb refuses TiO₂ k222 on resources** (lane B, 2026-11-25; D-BECKE-ENERGY-AUDIT fallout, controller: "that is what a user gets").  `GPW_TiO2.k222_Pol_Smear_Kerker_Pulay_Converges_Panel_Long` at the default accuracy: round 0 climbs the XC mesh (40,L29) → (60,L35) and the density ball cf 2 → 4; round 1's audit reference (x + 8 rasters, Becke (60,L41 GL)) needs 5.58–10.73 GB BESIDE the run (estimate 7.16), judged against memsafe's 8 G memory.high minus the 4.07 GB the run held = 3.93 GB: REFUSED ON RESOURCES, NOT SETTLED, run alone.  Predicted peak ≈ 11.2 GB (band 9.7–14.8): under the box's ~12 G it fits only on the estimate; without a cgroup the budget is MemTotal, so the same run WARNs and proceeds.  The panel case now STATES round 0's grids (its claim is the SCF recipe).  Next action: re-measure the default route after selector A (uniform first should avoid the climb); if it still climbs, size the audit reference (a smaller reference step, or the climb's own round-0 references reused).  Log: `~/Code/qchem6-runs/anchors/lane-b-drho2_GPW_TiO2.k222_Pol_Smear_Kerker_Pulay_Converges_Panel_Long.log`.

## ✅ 2026-11-29 Absolute deck paths (closed by lane S 3f92c2f66, landed on main as 3f92c2f66)

Verdict: the 11 decks name the shipped basis and their states by bare name; a relative basis.file resolves beside the deck, then from the repo root; a bare state.save means <outDir>/states/<name>.h5 (behaviour change: it used to write to the cwd); LoadDeck refuses an absolute basis.file / state.save / state.restartFrom into the repo or any checkout's BasisSetData/ ("-- To fix this, please state ..."); new tests Deck.AnAbsolutePathIntoTheRepoIsRefusedWithItsPortableSpelling and Deck.NoShippedDeckStatesAnAbsolutePath.  Landing sweep: short 1945/1945, long 34/34, 0 movers.  Banked .rNNN records naming /home/janr/Code/qchem6/BasisSetData now refuse to reload (accepted, CLAUDE.md deck-keys rule).

Original row:

| **11 repo decks carry an ABSOLUTE `/home/janr/...` path** (basis.file etc.; first seen on the cloud cpx62, 2026-11-28) | `Deck.EveryShippedDeckVets` and `Deck.KeysStartingWithAnUnderscoreAreCommentsAndShippedDecksLoad` fail on any other machine (`valence_lowq_tm.bsd cannot be read`); `grep -rl /home/janr decks/` lists them (campaigns: TiO2, CrossCode, NiO). | Repo-relative paths (resolved from the repo root or the deck's dir) in every deck and the GUI deck writer, and the vet refuses an absolute path that points into the repo ("-- To fix this, please state ...").  Owner: lane S (controller 2026-11-28). |

### ✅ 2026-11-29 — Six SCF-panel anchors moved by grid landings that ran no panel (landed in 7cc66bd3, lane A)

| **Six SCF-panel anchors moved by grid landings that ran no panel** (controller, 2026-11-26, found at the lane G RunControl landing 88c52967) | Two grid changes landed without the panel, correctly under the landing rule (they touch no SCF-path code): 4cb017f0 (lane A's absolute GPW level routing) and 5e00e761 (lane B's ε-sized Becke mesh for an LDA energy run).  The next panel run showed six reds, all energy anchors and none a convergence failure: `GPW_MnO.Γ_Pol_Smear_Kerker_Pulay_Converges_Panel_Long` −74 μHa (gate 10 μHa; it matches 5e00e761's re-judged MnO eqSAD move, −70 μHa), `GPW_MnO2.Γ_U_Shub_Pol_Smear_Kerker_Converges_Panel_Long` +324 μHa, `…Kerker_Pulay_Saved_eqExactResume_Panel_Long` +322 μHa, `…ConvergesThroughARefusedFirstIterate_Panel_Long` +905 μHa, `GPW_NiO.k222_…_RestoresOnItsOwnHistory_Panel_Long` +384 μHa (gate 1e-8; also its vendored state), and `GPW_TiO2.k222_RelaxesToCP2KsCell_Long` (u +2.6e-4 vs 2e-4, E −163 μHa).  Logs: `~/Code/qchem6-runs/anchors/merge-g-runcontrol_panel4t.log` vs `lane-b-runpolicy_panel.log`.  Process gap CLOSED 2026-11-27: CLAUDE.md's landing sweep now runs the panel for a grid / routing / mesh-sizing change (user 2026-11-26, "Yes, add them").  MnO re-judged by lane B (c01b881f0: −61.3031871331 = Becke climb −70.3 + routing −2.85 μHa, 2e-10 from eqSAD) | ROUTING SHARE RE-JUDGED 2026-11-28 (lane A, 1827ce70d): MnO2 ×3 and NiO each read their pairRoutingEps 1e-12 AND all-pairs-on-the-finest-level energies to ≤ 5 nHa, re-banked (states not refreshed; ~/Code/qchem6-runs/{MnO2,NiO}/lanea_pin10_routing).  TiO2 relax: routing converged at CP2K's cell (E to 1e-8, gradient to 4 digits, ln(1/ε) 23 vs 32, ~/Code/qchem6-runs/TiO2/lanea_routing), so both lines are the stated (40,29) mesh: ON knownRed beside its twin (controller ruling 2026-11-28), owned by the "MESH-limited" row.  Row DONE when it lands |

## ✅ 2026-11-29 A displacement inside the space-group finder's tolerance TH· **A displacement inside the space-group finder's tolerance THROWS on a free solid** (lane B, eps-ruling measurements, 2026-11-29).  MnO AFM-II (free, Becke, `xcMeshSymmetric` false), one Mn moved 1e-4 bohr along x off its site: `SolidCalculation::FrozenTermEnergiesAt` → `BuildRun` → `Hamiltonian::Factory` → `RequireAdmitted` → `AdmitVxc` → `UnitCell::MakeSymmetry(tol)` → `CrystalGroup` → `CrystalRealization` → `LatticeSum` throws `Group: a crystal's pure translation is irrational in its own lattice frame` (`src/Symmetry/Imp/Group.C:200`).  At 1e-3 bohr and at 0.05 bohr it runs.  The tolerant finder admits a NEAR-symmetry whose translation part is not rational, and the realization throws instead of refusing it or snapping.  Every solid point builds through `AdmitVxc`, so a geometry step or a finite-difference force near a symmetric geometry can hit it (the Si FD gates did not: their displaced atom sits off any near-op).  Next: decide whether `MakeSymmetry` should drop ops whose translation fails `Rationalise` (a near-symmetry is not a symmetry of a free run) or `AdmitVxc` should not build a group for a free mesh at all; repro = Mn0 x += 1e-4 on `StructureData::GetCell("MnO_AFM2")`, then `UnitCell::MakeSymmetry` with the admission tolerance · record: `~/Code/qchem6-runs/anchors/epsruling/mno_throw_at_1e-4.log` and the backtrace in this rowS on a free solid (closed 2026-11-29, lane B, 78b9a465c)

Verdict: TWO defects, one mechanism.  (1) UNITS: `UnitCell::MakeSymmetry(tol)` handed `GroupTolerance::length` (bohr) to `SpaceGroup::Detect` as a FRACTIONAL tolerance, about |a| = 10.3× looser than the Group's own Cartesian contract on MnO AFM-II; the finder admitted near-ops the realization then judged in bohr.  (2) CLOSURE: ops accepted one at a time near a symmetric geometry need not close (a product's residual is up to twice one op's), and an irrational near-centring threw in `CrystalRealization::LatticeSum`.  Fix: `SpaceGroup::DetectWithin(A, basis, tolBohr)` compares sites in bohr (|A d| ≤ tol); `Symmetry::DetectedCrystalGroup` returns an Outcome that FAILS on an irrational centring or a coset table that does not close at tol; `MakeSymmetry` halves the detection tolerance until the set is a group (down to the exact tolerance), so it always issues a group and never throws.  No tier-1 hub touched (`Symmetry.Representation` unchanged).  Gate `StructureSymmetry.ANearSymmetricCellIssuesAGroupAndNeverThrows`: MnO AFM-II, Mn0 moved 1e-2 … 1e-8 bohr along x and a generic direction, at tol 1e-4 (admission) and 1e-6: never throws, every coset count divides the parent's 24; d ≤ tol/2 keeps the higher group (12 cosets with the 0.5(a1+a2+a3) centring), d ≥ 10 tol gives a lower closed group (1, 2 or 4 cosets).  Before the fix: a throw at 2e-4 and non-groups of 16-20 cosets.  Remainder: the IMPOSED path (`Lattice_3D::GetSpaceGroup`, fractional `Detect` at a bare 1e-4, and a near-set that does not close THROWS at `RequireClosedGroup` instead of tightening) is a new row.

Original row:

· **A displacement inside the space-group finder's tolerance THROWS on a free solid** (lane B, eps-ruling measurements, 2026-11-29).  MnO AFM-II (free, Becke, `xcMeshSymmetric` false), one Mn moved 1e-4 bohr along x off its site: `SolidCalculation::FrozenTermEnergiesAt` → `BuildRun` → `Hamiltonian::Factory` → `RequireAdmitted` → `AdmitVxc` → `UnitCell::MakeSymmetry(tol)` → `CrystalGroup` → `CrystalRealization` → `LatticeSum` throws `Group: a crystal's pure translation is irrational in its own lattice frame` (`src/Symmetry/Imp/Group.C:200`).  At 1e-3 bohr and at 0.05 bohr it runs.  The tolerant finder admits a NEAR-symmetry whose translation part is not rational, and the realization throws instead of refusing it or snapping.  Every solid point builds through `AdmitVxc`, so a geometry step or a finite-difference force near a symmetric geometry can hit it (the Si FD gates did not: their displaced atom sits off any near-op).  Next: decide whether `MakeSymmetry` should drop ops whose translation fails `Rationalise` (a near-symmetry is not a symmetry of a free run) or `AdmitVxc` should not build a group for a free mesh at all; repro = Mn0 x += 1e-4 on `StructureData::GetCell("MnO_AFM2")`, then `UnitCell::MakeSymmetry` with the admission tolerance · record: `~/Code/qchem6-runs/anchors/epsruling/mno_throw_at_1e-4.log` and the backtrace in this row
### ✅ 2026-11-29 — `SCFTrace.MolecularConsoleIsByteIdentical` fails on another CPU (lane S, 6c64b2eab)

| **`SCFTrace.MolecularConsoleIsByteIdentical` fails on another CPU** (cloud cpx62, AMD Genoa, `-march=native`, 2026-11-28) | A byte-for-byte console gate cannot hold across CPUs (a last digit of a printed number moves).  Results dir `~/Code/qchem6-runs/cloud/20261128-203435`. | Find the differing field; gate the trace's STRUCTURE byte-for-byte and its numbers at their tolerance. |

VERDICT: the test claimed bit-identical digits, which no CPU-independent run can (the cloud cpx62 moved Etotal one unit in its 12th decimal, ΔE/E at 1e-15, svMin at 1e-17).  Its claim is now the LAYOUT and the run SEQUENCE byte for byte and each printed number to its last printed place, numbers under 1e-12 (roundoff of O(10²) Ha sums, below every printed gate) equal; both golden tests are renamed `*ConsoleIsTheGoldenTrace`, the golden text unchanged, and `SCFTrace.TheGoldenComparatorAbsorbsRoundoffAndCatchesAChange` feeds the comparator the cloud's rows (same) and five real changes (each caught).  The locale row (tabulate's width under `LANG=C`) is separate and still open: the comparator masks numbers, not column widths.

### ✅ 2026-11-29 — NaF uniform spends 130-200 s in the ρ̃ IBZ star-average (lane B star-table landing)

VERDICT: the two star averages (the ρ̃ G map, `GMapStarField`, and the raster ρ, `PlaneWaveFit_IBS::RasterStarField`) now read a flat,
cached star table that the GROUP owns, one per (index space, group) (`Symmetry::StarTable`, `StarGroup::StarsOf`); the T1 {G}-star fold
(`EvaluateOnGStars`, V_loc long) and `CountGStars` read the same tables, so `FoldGVectors` is no longer rebuilt per call.  Gate
(`UTSymmetry` `StarTable.*`): the table equals the per-op scatter / gather to roundoff (|G| u max|f| x4) on O_h and on diamond Fd-3m
(24 glide ops, extinct stars included); the energies of the four decks below agree to every printed digit.  Measured on main 99a41ebc5
+ selector A, Γ ε 1e-5, 4 threads, one rundeck at a time (`~/Code/qchem6-runs/anchors/selA/startable/*.st[01].log`; st0 ran beside a
-j4 build, so its walls are compared through r3, run alone):

| per call (s) | before (st0) | after (st1) |
|---|---|---|
| NaF uniform, ρ̃ G map (253 / 235 calls) | 0.099 | 0.00037 |
| NaF uniform, raster ρ (295 / 273 calls; its ledger row is new) | 0.093 | 0.00016 |
| NaF uniform, V_loc long (`EvaluateOnGStars`) | 0.39 | 0.12 |
| MnO uniform, ρ̃ G map scf / mixer | 0.050 / 0.043 | 0.0007 / 0.0006 |
| MnO uniform, raster ρ (148 calls) | 0.037 | 0.0003 |

| wall (s) | r3 (alone) | st1 (alone) | table builds |
|---|---|---|---|
| NaF Γ uniform | 63 | 21 | 60 x 0.080 = 4.8 s |
| NaF Γ Becke | 16 | 9.1 | 17 x 0.040 = 0.7 s |
| MnO Γ uniform | 125 | 83 | 46 x 0.034 = 1.6 s |
| MnO Γ Becke | 426 | 341 | 84 x 0.014 = 1.2 s |
| NaF Γ ε 1e-6 uniform (r2 ran contended) | 975 | 43 | 74 x 0.195 = 14.4 s |
| NaF Γ ε 1e-6 Becke (r2 ran contended) | 337 | 61 | 68 x 0.060 = 4.1 s |

At ε 1e-6 the uniform route now BEATS Becke on NaF (43 against 61 s), energies unchanged (-24.43104246 / -24.43104448).
Does a Becke run pay the raster average?  NaF Becke: no (no raster row).  MnO Becke: yes, 88 calls, 1.55 s before, 0.009 s after.
What is left is the table BUILDS: each pilot round resolves its imposition afresh, so every round's new group rebuilds its 6-7 tables
(an open row).

Original row:

· **NaF uniform spends 130-200 s in the ρ̃ IBZ star-average (`SymmetrizeGMap`)**, 454 calls at ε 1e-6 (lane B 2026-11-25, seen in passing).  RE-MEASURED 2026-11-28 (selector A, 4 threads): 657 of NaF's 975 s at ε 1e-6 (1112 calls, 0.59 s/call at L0 x 36), 42 of 123 s at 1e-5 (253 calls, 0.17 s at x 17): per call it is the same on both routes; uniform calls it 4-8× more (more density builds), so it is the per-build cost behind selector A's NaF loss (the XC route predictor row above, with the star-table lever).  Next: measure alone, then cache or batch; record: `laneB-PROPOSAL-becke-entry-and-selector.md` (shared notes).
### ✅ 2026-11-29 — A GGA solid on a low-order site group HANGS at setup (lane A, `lane-a-nnls`)

| **A GGA solid on a low-order site group HANGS at setup in the site-adapted angular NNLS** (lane H, 2026-11-29, LiCoO₂ battery step 1; note `notes/lane-h-licoo2-gap1.md` on lane H) | LiCoO₂ PBE+U k222, mesh unstated: 2h20 at 100 % of one core, never reached iteration 1; gdb: `SolveNNLS` ← `MakeInvariantAngularMesh(L=53)` ← `MakeMesh` (Becke site-adapted branch, `src/Structure/Lattice_3D/Imp/SymmetrizeMesh.C`). GGA enters at L=53 (`BeckeEntryRung`), and on the D3d / C3v sites (12 / 6 ops) the NNLS pool is ~500+ orbits with the Gram matrix re-formed every step; Si / NaF (Td / Oh) never reach it. Not imposition: `solid.xcMeshSymmetric` defaults true, so a FREE run builds the invariant mesh too, and the warning then says "imposed symmetry" through a warn-once STATIC (a CLAUDE.md mutable-static defect, and wrong wording on a free run). Workaround: `solid.xcMeshSymmetric:false` (lane H's GGA+U probe runs on it). | OWNER lane A (controller 2026-11-29). Gate first: `MakeInvariantAngularMesh(D3d, L=53)` (and C3v) finishes in seconds, a unit test in `UTStructure` SymmetrizeMesh; then an incremental / active-set NNLS (update the factorization, never re-form the Gram); the warning names FREE vs imposed and loses its static; a setup-cost WARN if a pool is still large (policy layer). Si / NaF invariant meshes must come out the same to roundoff · `doc/OldPlans` site-adapted Becke (W2a-c, fac9768ca) |

VERDICT: two layers.  (1) The Lawson-Hanson NNLS re-formed its passive-set Gram matrix, and refactored it, at every step.  It now holds the Cholesky factor of G + δI in passive-set order: rows appended, a dropped column retriangularized by Givens rotations, columns read from a contiguous copy of A.  δ is fixed per solve (1e-14 × nY/nOps × the largest column norm²).  Measured serial: D3d at L=53, 202 s → 2.6 s; C3v at L=53, did not finish in 26 min → 9 s; lane H's LiCoO₂ cell, made exactly trigonal, full mesh at L=53 in 21.6 s.  Si Td / NaF Oh at L=29 keep their supports (886 / 788 directions) and their weights to 1.0e-12 relative (gate 1e-10; the solve's own moment tolerance is 1e-9).  The warning lost its warn-once static: `MakeMesh(cell, mp, ops, MeshInvariance)` names the cause, imposed or FREE symmetric numerics.  No setup-cost WARN: 22 s per mesh build is noise beside the run's other setup (controller 2026-11-29).  (2) Lane H's deck states its lattice to 8 digits, so its ops are orthogonal only to 3.6e-9, and no exact rule exists at any degree: the old code would have thrown too, after hours.  It now fails in seconds, naming the site, the op error and this run's way out.  The default for that case is the open §3 row "A cell symmetric only to its stated digits".

### ✅ 2026-11-30 — Setup-time policy rows are in the run report json but the console does not render them (lane B, 45373acec)

| **Setup-time policy rows are in the run report json but the console does not render them** (lane B 2026-11-24) | A `Choose` row written at setup (e.g. `DensityRoute`, its reason) is filed in the json, but the console renderer drops it, so a rundeck log never shows what the run decided; the densityFactor health is json-only too.  Breaks "every policy reports itself" for a console reader | Find where the renderer skips the setup scope (src/Common/Reporting.C); render every `policy` row; gate: a rundeck console shows the DensityRoute row · laneB-READY-runpolicy.md |

VERDICT: a `report::Row` never rendered by itself; only an enclosing `Section` rendered its rows, and `DensityRoute` is filed at the run root in `SolidSetup::Decide`, inside no Section (the cloud panel log had zero DensityRoute lines), while every policy filed inside a `Scope` reached the json only.  About 14 policies had papered over it with a hand-printed `[policy] ...` cout beside the row.  Fix: `Row` takes `RowConsole` (`WithSection`, the default and the old behaviour, or `OnClose`).  An OnClose row renders on close, headed by its path without the index (`policy`, `hamiltonian ▸ policy`), unless a Section on the cursor will render it (`PathSeg::section`), so it appears once either way; a nested run stays quiet as before.  `policy::Report` files OnClose, and the duplicate couts in SolidSetup, SeedPolicy, XCRungPolicy, PhiTablesPolicy, SCFRecipe, Deck and SolidCalculation are gone (the full-precision snapped cell, which oracle decks copy, stays).  Gate: `Reporting.AnOnCloseRowRendersWhereverItWasFiledAndOnlyOnce` (root, Scope, Section, a default row, a nested run, json unchanged); `rundeck decks/Si_diamond_inline.json` shows each policy once (SymmetrySnap, DensityRoute, AutoSeed, FirstIterateFloor, KSampling, SolidXCRoute, AdmitVxc, RasterRouting, XCRungFeed, hamiltonian ▸ PPFittedFunctional, DegenerateLevelFill, SCFRecipe), Etot -7.115059986 unchanged.  Remainder (the json-only `densityFactor` health counters, not a policy row) stays in OpenWork.

### ✅ 2026-12-01 — tracker regroup: struck-through closed rows moved verbatim out of OpenWork §3

| row | what is open | next action · record |
|---|---|---|
| ~~cout precision leaks between prints~~ ✅ CLOSED 2026-11-10 (lane A, 64db52231): `report::FormatGuard` at every print that formats a shared stream | `Records/OpenWork_History5.md` | -- |
| ~~Accelerator knobs unreachable from the facades~~ ✅ CLOSED 2026-11-02 (lane A, 536c15f3 + the Ladder default): molecular `AcceleratorOptions` carries the GDM/Ladder knobs (tail hand-off ON at \|ΔE/E\| < 1e-6), deck `acceleratorOptions` carries `SolidAcceleratorOptions` | `Records/OpenWork_History5.md` | -- |
| ~~THREADED multi-k run HANGS FOREVER: a data race on `DeltaScalarFitter`'s lazy `mutable` caches~~ ✅ CLOSED 2026-11-02 (lane A, 0e99a8a4): the per-block caches lock (`qchem::LazyLock`); TSan on the threaded Fock gates 0 warnings (29 without the lock); bcc Li k444 8 threads = serial to 1.7e-9 (was -20.7 mHa), gated by `GPW_Li...ThreadedRunIsReproducibleAndMatchesSerial_Long` | `Records/OpenWork_History5.md` | -- |
| ~~The default SAD seed stops at Ne~~ ✅ CLOSED 2026-11-13 (lane B): the all-electron library holds every element NIST tabulates (Z 1-92), Z 11-92 generated by `scripts/gen-ae-seeds` and judged per entry on NIST's configuration and LDA/LSD energy; open shells carry the Hund spin pair | `Records/OpenWork_History5.md` | |
| ~~All-electron ION seeds: an unstated cation took its isoelectronic neutral's configuration~~ | ✅ LANDED 2026-11-17 (lane B, merge f2dc8e54): NIST's first cation for q=+1, Z≤92, else `CationByRemoval` (highest n, then highest l; past the valence, hydrogenic order into the core) | full row in `doc/Records/OpenWork_History5.md` "All-electron cation configurations" |
| ~~The atom facade's spherical LDA energy is ±2.5 mHa off NIST past Z ≈ 50~~ ✅ CLOSED 2026-11-14 (lane B, landed main 9a8d5992; seed library refreshed after it): the XC mesh and a radial-Poisson Hartree are sized from ε, the Dunlap route is an ε-governed ladder; every atom lands above NIST | `Records/OpenWork_History5.md` | |
| ~~GDM false-converges on a carried stage~~ ✅ CLOSED 2026-10-29 | C1 B1 panel #6 (explicit Ladder): outer = 3, U_SC 1.2399 = the DIIS route; consistent with 1e0b2069 ([F,D] in the default gate), not bisected | `Records/OpenWork_History5.md` |
| ~~Fixed-size tables indexed by a runtime L guarded by assert only~~ ✅ CLOSED 2026-11-09 (lane H, 98e91b4bb): Boys `AuxillaryFJ`, `Wigner3j`, `RelWigner3j` throw at their entry | `Records/OpenWork_History5.md` | |
| ~~`GeometryOptimizer` rejects a roundoff-level energy rise after the gradient has converged~~ ✅ CLOSED 2026-11-09 (lane H, 07f5e89e5 + 7bbeb3647): qcOptimize's BFGS-RFO judges a rise against the cost's value noise; the rutile gate runs without its workaround | `Records/OpenWork_History5.md` |
| ~~`multiplicity: 1` on an ODD electron count silently runs a DOUBLET~~ ✅ CLOSED 2026-11-01 (lane B): refused at setup and at deck resolve (`SpinChannelCounts`) unless `spinsShareFermi` | `Records/OpenWork_History5.md` | |
| ~~A free run's XC mesh follows the group detected at EACH geometry, so a surface jumps~~ ✅ CLOSED 2026-10-30 (lane B) | NaF path: mirror 1.7e-5 → 5e-10, Δ⁵ 5.9e-6 → 2.0e-8; `SolidCalcOptions::xcMeshSymmetric=false` (the plain mesh) is what a `SolidSession` requires | `Records/OpenWork_History5.md` |
| ~~`SolidSetup` refusals are throws, not Outcomes~~ ✅ CLOSED 2026-11-14 (lane B): `SolidSetup::Admit` / `MoleculeSetup::Admit` return `Outcome<setup, SetupRefusal>` (the policy that refused, its sentence); `Resolve` is the throwing twin for code that states its own options; the deck and `scfrun` go through `Admit` | `Records/OpenWork_History5.md` | |
| ~~A threaded NaF exact resume STALLS GDM, its fallback feeds XC the FITTED ρ~~ | ✅ CLOSED 2026-10-30 (7a016d0b + 8650f2d2, lane A): the re-seat lost the DM source (fixed); the line-search accept was reverted -- see `doc/Records/OpenWork_History5.md` | -- |
| ~~`A_PG_DFT` asserts the SIGNED relative error~~ | ✅ CLOSED 2026-10-31 (lane A): every Xalpha atom gate re-judged against PySCF Xalpha (pin 10), |error| asserted | `Records/OpenWork_History5.md` |
| ~~GPW verdict lines repeat every SCF refresh~~ | ✅ CLOSED 2026-10-31 (f3f6ccdc, lane A): one verdict per run report | `Records/OpenWork_History5.md` |
| ~~rundeck cannot run a displacement path/pair as one SolidSession~~ ✅ CLOSED 2026-11-01 (lane B, 7af24457): postSCF `displace`; MnO q7 VA pair from a deck +1.5522e-4 vs hand-sized +1.5655e-4…+1.5726e-4, CP2K +1.5577e-4 | `Records/OpenWork_History5.md` | |
| ~~The linker does not enforce library dependencies: no `-Wl,-z,defs` on our shared libraries~~ ✅ CLOSED 2026-11-01 (lane B): every project shared library links with `-z defs` (root `CMakeLists.txt`, walked from the project trees); all 26 linked clean | `Records/OpenWork_History5.md` | |
| ~~The deck's `basis.spherical` refusal reads `basis.data`, not the file `basis.file` loads~~ ✅ CLOSED 2026-11-14 (lane B): a file declares its `CARTESIAN-ONLY` blocks in its preamble (`valence_lowq_sr.bsd`: Mn) and the deck judges the file the run reads | `Records/OpenWork_History5.md` | |
| ~~The grids report prints the AUTO floor under the name `densityEcut`~~ ✅ CLOSED 2026-11-14 (lane B; the value + source half landed 4303815f6, 2026-11-07): `densityEcut` is the ball the ladder runs with its `source`, and the floor rides as `densityEcutFloor` | `Records/OpenWork_History5.md` | |
| ~~Six SCF-panel anchors moved by grid landings that ran no panel~~ | ✅ 2026-11-29, landed in 7cc66bd3 (lane A): all six re-judged, full text in `doc/Records/OpenWork_History5.md` | — |

### ✅ 2026-12-01 — The basis trim's pivoted Cholesky chose which AO to drop by roundoff (lane A, 23b57452f; landed with lane-a-xcquad)

· **The basis trim's pivoted Cholesky chose which of two symmetry-equivalent AOs to drop by roundoff: `GPW_NiO.k222_Pol_Smear_Saved_FixedDHoldsItsAnchor_Long` failed at NiO.C:83** (lane A, 2026-12-01; controller ruling: a tie-stable pivot, not a re-judge).  After the snap (ed77b0353) equivalent AOs tie EXACTLY in S, and LAPACK `pstrf` broke the tie by noise: the dropped AO in a k-block flipped (index 47 vs 0) and the first-iterate [F,D] moved 3.0553e-5 → 3.1100e-5 (gate 1e-3 rel; E1 held to 2e-13).  FIXING on lane-a-xcquad: `PivotedCholeskyTieStable` (`src/LASolver/Internal/LASolverLapack.C`) treats residuals within 64·n·ε·max diag(S) as a tie and keeps the lowest AO index; [F,D] reads 3.055344e-5 again.  Close this row when it lands.

### ✅ 2026-12-01 — +U has no force and no stress (lane H's row; closed by lane A, c5f9632b1)

| **+U has no force and no stress, so no DFT+U solid can relax (for lane H)** (lane H 2026-12-01, BatteryPlan obstacle 3; ties to §2 "Real relaxations end to end") | `Hubbard_U` (`src/Hamiltonian/Internal/Hubbard.C:233`) has neither a `tGeometryGradient_HT` nor a `tStrainGradient_HT` face (`IsVirialValid` false), so `MissingGradients` / `MissingVirials` (`Imp/HamiltonianForces.C:61-65`) name it and a +U session refuses any relax BEFORE the first SCF (by name, not a wrong number).  Every battery cathode is PBE+U, so this blocks BatteryPlan step 3 for every material.  GGA has both faces with fixed-D FD gates (`ForceFacade.C:1445-1459`), so +U is the one missing term.  The derivative: E_U = Σ U/2 Tr[n(1-n)] with n = P D P on the pseudo-atomic projector P centred on the U site, so ∂E_U/∂R = Tr[(∂E_U/∂n)(∂P/∂R D P + P D ∂P/∂R)], i.e. the projector's pullback (the shared β-projector idea in the roadmap); the strain half the same with ∂P/∂ε. | Add both faces to `Hubbard_U` (a term, not a tier-1 hub: the same faces the GGA and PP terms carry), with the fixed-D FD gates on a small +U cell (NiO or MnO q9 at Γ / k222 from a vendored state) for force AND strain; then LiCoO₂'s relax runs.  Owner: lane A (geometry stage) or S; lane H uses it.  Record: `doc/Records/BatteryPlan.md`. |

**Verdict (lane A, 2026-12-01):** at fixed D, E_U moves only through its projector, dE = Σ Tr[W dn] with W = ∂E_U/∂n the refresh's own,
so per block dE = Re Σ conj(G) dT with G = 2 D T W.  On the pseudo-atomic projector T = B = ⟨χ|φ_U⟩ it is the basis's derivative of B:
`AtomCentredOverlapSource::MakeAtomCentredOverlapPullback` / `...Virial` (a derivative face beside `MakeAtomCentredOverlap`, the user's
2026-11-08 pre-approval), realised by GPW through the same lattice overlap pullback as the KB projectors.  Gates (UTCalculation,
`HamiltonianForces.OnAGPWBasisTheUForceAndVirialAtFixedDAreItsEnergysFiniteDifference{,_Pol,_DShell}`; sheared Si, k311 = real Γ +
complex ±1/3 blocks, gate 1e-6): force |diff| ≤ 4.3e-11, virial ≤ 2.1e-8, translation |ΣF| < 1e-8.  The row asked for NiO or MnO from a
vendored state; the d shell is gated instead on the same cheap cell with a stated l = 2 radial (the derivative never reads the radial),
~45 s against NiO's minutes per Hamiltonian.  Remainder (ortho-atomic, site shells): the OpenWork 3I row.
### ✅ 2026-12-01 — The densityFactor health counters are json-only (lane B, 47569b186)

| **The densityFactor health counters are json-only** (lane B 2026-11-24; remainder of the setup-time policy-row fix, ✅ 45373acec, `Records/OpenWork_History5.md`) | `IrrepCD` accumulates `densityFactor` (densities / factored / declined / fallbackNotPSD / fallbackRank / rankSum) into the report, but it is a health counter, not a `policy` row, so no console line shows it | decide whether the run's health summary should print it (a counter, not a row: the OnClose rows do not cover it) · `src/ChargeDensity/Internal/Imp/IrrepCD.C:726` |

VERDICT: `IrrepCD`'s `ReportFactorHealth` accumulates at the run root during the SCF, where no Section renders, and an accumulated counter has no close of its own to render at.  Its close is now the run's: `report::Accumulate` takes `TallyConsole` (`JsonOnly`, the default and the old behaviour, or `AtRunEnd`), and `End()` renders each `AtRunEnd` tally once, in its final count, headed by its path, unless a Section on that path renders it (the accumulated twin of `RowConsole::OnClose`).  `deck::Run` and the GPW integration harness cleared the console BEFORE ending the run, so a run-end render had no console: both end first now.  Gates: `Reporting.AnAtRunEndTallyRendersOnceInItsFinalCount`, `RunPolicyLeak.ABeckeSolidShowsItsDensityFactorHealthOnTheConsoleOnce`.  On a smeared Becke Si k222 deck the run ends with `densityFactor  densities 88  factored 88  rankSum 632  functionSum 2112`, Etot -7.779523097 unchanged.  The route runs only where rho is sampled through the orbital basis (a Becke mesh); a uniform-raster run files nothing, by design (`FactorPays` false).

### ✅ 2026-12-01 — The raster pilot overshoots the Hartree raster on LiCoO₂: ball first (lane H's report; closed by lane B, lane-b-pilotball)

| **The raster pilot's Hartree raster overshoots on LiCoO₂ PBE+U k222** (lane H 2026-12-01, `~/Code/qchem6-runs/LiCoO2/probe_pbeU_plain_k222_6G.log` lines 639-645, 1252-1258, 1819-1825) | Round 0 judged the ball and every raster row from one pair of references: the ball at cutoffFactor 2 missed by 0.407 Ha and the Hartree row (0.373 Ha at x 3.958, C 0.315 Ha) demanded x 17.57; both were applied, and a raster only ratcheted up, so x 17.57 stayed although rounds 1-2 met ε at x 19.54 by 700x / 80x.  The pair scatter was 46% of the run's 112,910 s. | Settle the ball before applying a Hartree raster demand (design `lane-b-pilot-ball-first-DESIGN.md`, controller-approved 2026-12-01). |

**Verdict (lane B, 2026-12-01):** `SolidCalculation::CalibrateRasters`: a Hartree raster reading is trusted iff its ball meets ε.  A round
whose ball doubles DEFERS the Hartree (Eee) raster demand, policy row `PilotHartreeAtWrongBall` (round, ball, its miss, the reading, the
deferred demand); the first round whose ball meets ε applies its own clean demand, `PilotHartreeAtSettledBall` (clean demand, raster
before/after, the deferred demand it replaces).  Every other term is judged as before.  The design's second half (a raise demanded at a
since-changed ball is void and re-derived, possibly lower) was built and DROPPED: with the deferral every raise the pilot applies was read at
a ball that met ε, and on `GPW_Na.k222s_Imp_Smear_GlobalMu_Anchor` it re-derived such a clean raise after the ball doubled for its own miss,
costing one audit round and one iteration for no grid change (the bigger ball's own raster, x 11.1, was finer than either).
Gate: `GPW_O2Box.Γ_Becke_Imp_M3_Pulay_PilotSizesTheRaster` (short, 130 s) shows the LiCoO₂ pattern at round 0 (ball 0.42 Ha off at cf 2,
Hartree demands x 19.2): rounds 0 and 1 defer (x 19.2, 16.85), round 2's settled ball (cf 8) has its own raster at x 19.52, which meets, so
the raster stays the ball's -- the grid the panel case states, Etot −29.9988878896 to the bit, 3 rounds, 22 iterations, as before.  The gate
asserts the rows.  k111 LiCoO₂ reproduces the contamination too but spent >6 h in round 0's reference: not a gate.
**Correction to the design's estimate:** on O2 the round-0 demand was RIGHT (C 0.617 at the wrong ball, 0.548 settled), and on LiCoO₂ the
settled reading (C 2.05e-2) demands x ≈ 14.2, not 9-13: the 9-13 came from round 1's C, read at cf 4 while the ball was still over, and a
small ball UNDER-reads the raster error.  Expected saving ~25% of the raster points, not 2x; measured by lane H's LiCoO₂ gradient point
(the OpenWork 3A row "bank the saving").

### ✅ 2026-12-02 — A density raster too big for the machine is OOM-killed, not REFUSED ON RESOURCES (lane B, lane-b-rasterrefuse)

| **A density raster too big for the machine is OOM-killed, not REFUSED ON RESOURCES** (lane S 2026-12-01, found by a deck error; owner unassigned) | Si diamond PBE with the ALL-ELECTRON `DZVP` basis (αmax 17,269) under `gth-pbe-valence`: BasisCoverage admits it, the Hartree density fit sizes its Uniform raster to 625³ = 244M points (dr 0.0116 bohr), and the run swaps to 20-25 GB and is OOM-killed inside memsafe -H 2G (two runs, `~/Code/qchem6-runs/Si/lane-s-gradimages/dzvp_allelectron/`).  The XC tables policy checks its own RAM; the raster sizing does not.  CLAUDE.md's three outcomes: REFUSE ON RESOURCES when it cannot finish on this machine | (a) the raster's predicted bytes (points × the fields held) join the resource check at setup, REFUSED ON RESOURCES with the count; (b) a WARN when a GTH PP is paired with a basis whose core exponents the PP removed (a model choice: warn, not refuse; pin 31) · `Calculation/Imp/SolidSetup.C` |

VERDICT: two policies and one library fix.
- **RunRasterMemory** (Resource / Warn): the run's own rasters are admitted on the SAME calibrated model the audit references use
  (`AuditFootprint`), judged twice.  (1) In `BuildPoint`, before the raster ladder is built, on the ladder's PREDICTED sizes with no blocks
  yet: a lower bound (every term of the estimate is >= 0), so it only refuses.  (2) Before the Hamiltonian, on the built ladder and the
  run's blocks: refuse or warn.  `Prepare` answers a refusal with a `BuildRefusal`; a geometry run's `AtGeometry` throws it.  The row
  carries every level's divisions and cutoff, alpha_max, and (on an auto ball) the species whose steepest exponent sets the floor; the
  escape names it.
- **PPBasisCoreMismatch** (Warn, pin 31): per PP species that removes a core (Z > q), alpha_max x r_loc^2 off the basis file and the GTH
  table, judged against the named calibration `kPPCoreExponentRatio` = 50 (record at its declaration: matched valence files read at
  most 10.1, all-electron files under a core-removing PP at least 285, Si DZVP 3.3e3).  SolidSetup (once per setup) and MoleculeSetup,
  where it replaces `ValenceBasisUnderPP` (a list of registered all-electron names).
- **The ladder's sizes without its G spheres** (the library fix the policy needed).  Admitting after the ladder build could not prevent
  the spike: on Si DZVP under a PP the ladder ALONE was 33 s and 8.7 GB, because every level's `PW_Grid_Evaluator` enumerated its G
  sphere just to learn `FFTGrid()`, and `SizeReference` built a second ladder to size each audit reference ("sizing must not cost what
  it is guarding" was false for every pilot preflight).  `PlaneWave::PredictFFTGrid` finds the sphere's extreme index exactly, by
  `BuildGs`' own predicate (a per-axis 2-D convex integer search, no list).  `GpwRasterLadder` plans its levels by size first
  (`PlanLevels`), builds from the plan and THROWS if a built level disagrees, and `PredictSizes` returns the plan.  The XC rung feed is
  decided on the predicted rung shape, so the ladder is built once, not built and rebuilt under C.  The Si DZVP refusal now takes 6 ms
  and 40 MB.

Gates: UTCalculation `AuditFootprint.AnAllElectronBasisUnderAPPIsRefusedBeforeItsRasterLadderIsBuilt` (Si DZVP under GTH, a mocked 8 GB
room: BuildRefusal `RunRasterMemory`, < 5 s, level 0 > 400 per axis, alpha_max(Si) > 1e4, PPBasisCoreMismatch warns on Si),
`AMatchedValenceBasisHasNoCoreMismatchAndItsRastersFit` (SIPP_SR: neither row); `PPBasisCorePolicy.*` (the statistic, the measured gap,
no measure when Z <= q).  UTLattice_BS `RasterLadder.*`: the predicted sizes equal every built ladder's (Γ / k222, a wide exponent range,
HartreeOnly, progression 3, mgridEcuts, rung on a multiple), and `ThePredictedFFTGridIsTheBuiltOneOverCellsCutoffsAndRasters` (6 cells
including a sized and a strained one and a triclinic rod, 7 cutoffs, 3 rasters).  The audit door gates now run in a MOCKED room
(`RunOptions.solid.memorySources`, not a deck key) placed between the run's estimate and its references': the shared calibration knob
they used (eta 1e9) now refuses the run itself.

Remainder: the restart and view doors (OpenWork row "carry a RunRasterMemory refusal as an EXCEPTION").

## ✅ basis.elements for a SOLID (lane B, 2026-12-02, branch lane-b-solidbasisrows; the remainder of the 2026-11-18 molecule row)

**The plain path** landed on 2026-11-18 as 89b47a5eb (merged in 624cfbb1e): SolidSetup's plain basis build runs inside
`report::Scope basis("basis")`.  It was never gated, and the row stayed open.

**The vet-trimmed path** (`basis.autoTrim`) filed nothing.
- The reader files rows only inside an open "basis" section (`report::InSection`), and the vet stage builds its trial bases under
  `basisTrim`, which is right, since trials are not the run's basis.
- The run took `r.mol`, the vet's last trial, so no build ever happened inside `basis`.
- The fix: the run's basis is now built from the FROZEN recipe (the trim stated, autoTrim off) inside the `basis` scope.  `r.mol` is
  `make(trim)`, the same recipe, so this is the same basis, and it is exactly what every later geometry point builds.
- The rows describe the TRIMMED basis: the trim is applied as the file is read (`TrimmingReader`, pin 22).

**Gate**: `UTCalculation SolidSetup.BothBasisPathsFileOneElementsRowPerElementUnderBasis` (compressed Na2, which trims).  On both paths:
- exactly one `elements` array in the run, under `basis`, so no trial build files one;
- one row per element with its five keys, Na x2;
- the trimmed row has fewer functions than the plain one.

**Sweep**: short, 0 movers vs `lane-b-factorpays_short`.

**Hand-off**: lane G's GUI crystal Basis tab can retire its `.bsd` parse (`basisinfo.element_rows`; qchem-GUI 381ed1c's comment) for
`basis.elements`.

Original row: | [G5] **The basis report has nFunctions per irrep but no shells per element** (S; 2026-11-02; MOLECULES ✅ 2026-11-18, lane B feb612774, `OpenWork_History5.md` "basis.elements") | REMAINDER: a SOLID files no `basis.elements` rows -- `SolidSetup`'s `GaussianBasisRecipe::Make` builds the Gaussian basis outside any "basis" scope, and the reader writes only inside one | open a `report::Scope basis("basis")` around that build (lane S's file; the rows then land under the solid's `basis` section like a molecule's); then lane G drops `basisinfo.element_rows`' .bsd parse for `basis.elements` · lane G's audit  When it lands, tell lane G: the GUI's crystal Basis tab still reads the `.bsd` (qchem-GUI 381ed1c says so in a comment) and its reader retires then. |


## ✅ GDM energy floor: below sqrt(2 g Delta sigmaE) the line search accepts on the [F,D] decrease (lane B, 2026-12-02, branch lane-b-3d, cb53301bb + dc17a7c91; OpenWork 3D)

**The defect** (two rows merged by the controller, 2026-12-02): near its gate a GDM stage's energy line search decided on noise.
- The line-search energy carries evaluation noise sigmaE ~1e-13 Ha (NaF Gamma: 4.2e-13 Ha = 77 eps|E|).
- No step on the orbital manifold can lower E by more than dE_max = G^2/(2 g Delta) (diagonal orbital Hessian g(e_a - e_i) >= g Delta,
  G^2 = 2 g^2 sum|F_ai|^2).  So below G_floor = sqrt(2 g Delta sigmaE), about 2e-7..6e-7 on the cases measured, `E(t) < E0` is a coin toss.
- What it did there: GDM accepted full steps that GREW [F,D] x1.47 along a stiff mode, backtracked on noise, stalled, and fell back to a
  mixed fixed-point step from the diagonalisation's orbitals, which fed the same mode.  The exit was chance.
- Not the fallback's D-mixer relax: a 0.25 cap gave a bit-identical trace.

**The fix** (controller ruling (c)+(a), principled form):
- Rigorous bound: `GDMEnergyFloorFD(capacity, gap, sigmaE)` = sqrt(2 g Delta sigmaE), its derivation at the declaration (`SCFIterator.C`).
- Calibration: `SCFParams::GDMEnergyNoise` = 80 (sigmaE = c eps|E|), its measurement record at the declaration; 0 disables the switch.
- Combined in ONE place, `SCFIterator::DirectMinStep`: when the HOMO-LUMO gap is open (no metal, no hole) and [F,D] <= the floor, a trial
  step is accepted when [F,D] -- the gate's own measure, `SCFWaveFunction::GradientNormAt(H, cd)`, side-effect free, worst irrep --
  decreases.  E has NO vote there; its drift over those steps is recorded (`EnergyFloorRecord::eDrift`) and reported.  Above the floor
  nothing changed (the parabolic line minimum stays).
- The first build (cb53301bb) kept an E veto (refuse Et > E0 + sigmaE).  The long tier showed it wrong: on Si k222's uniform-XC restored
  stage E(t) - E0 rises LINEARLY in t (+50 sigmaE at t = 1) while [F,D](1) = 0.20 [F,D](0) -- E's slope disagrees with F at ~1e-12 there
  (OpenWork 3B remark) -- so the veto forced t = 1/64 and an 18-step crawl (stage 8 -> 24).  dc17a7c91 drops it.
- The iterator announces the switch with a HandOff line; the facades (Atom/Molecule/Solid) file `policy GDMEnergyFloor`
  (`qchem.GDMEnergyFloorPolicy`) after each stage with the bound, g, Delta, sigmaE, the calibration and the number of steps it judged.
- (b), a DIIS exit from a stall, was NOT needed: (c) alone contracts the mode.

**Measured** (side-session note `lane-b-3d-MEASURED.md`):
- `GPW_NaF.Γ_Imp_EnergyRunSizesItsBeckeMeshFromEps_Long`: 29/7/5/28/6/81 iterations with 25 stalls (279 s) -> 27/5/1/28/5/1 with 2 stalls
  (111-136 s); every Etot identical to 1e-10; two serial runs bit-identical.  Cold stages unchanged.
- The eps 5e-6 deck alone: 28/6/81 -> 28/5/1.
- Lane A's coarse MHL nR 40 NaF: the restored stage 179 iterations (44 stalls) -> 6/1, 0 stalls.
- Si `SolidSession.GeometryRunPicksAndSizesTheBeckeMesh_Long` at the user-stated Δρ/N 1e-8 (scratch edit, not committed): passes,
  0 stalls, re-convergences 3+3+10 = 16 against its cap of 28 (it was 20/24/30/52 across bit-only builds).  Restoring the test's 1e-8
  is the user's call (it was relaxed to 1e-7 on 2026-11-10 for this defect).

**Unit gate**: `UTSCFIterator SCFTrace.GDMEnergyFloorIsWhereTheLargestDecreaseMeetsTheNoise` (at the floor G^2/(2 g Delta) = sigmaE; the NaF
floor in [1e-7, 2e-6]; g = 1 gives G/sqrt(2); a closed gap or sigmaE = 0 gives 0).

**Sweeps**:
- short (janr2): 2041/2041, 1 mover vs `lane-b-emitat_short`: `Deck.TheGradientActionReportsTheConvergedRunsGradientOverTheDetectedGroup`
  15 -> 18 iterations, Etot identical (the floor fires at [F,D] 1.28e-7; the search backtracks to t = 0.5 each step) -- re-judged and
  accepted by the controller; the remainder row (step-length memory) stays in OpenWork.
- cloud day 8 (controller/land-b-3d = cb53301bb on main 8c7687814, i.e. WITH the veto): short 0 movers of 2012; panel 29/29, 1 mover
  `GPW_Si.Γ_U_Ladder_LinearResponseUIsAFixedPoint_Panel` 22 -> 18 iterations, dE 0.  Peak RSS 28.3 GB on the 30 GB box.
- long (janr2, on cb53301bb): 46/48.  The 2 failures are main's nightly knownRed cases (Na2Box SpinSeed, MnOBox M6 GDM): byte-identical
  on base builds without lane-b-3d, their bands stale on main (OpenWork §3D row, a tier escape).  The floor fired in 4 long tests;
  against base a59f02544 (6ec650e07 + one print), same env, after dc17a7c91: Si k222 SwitchesToBecke 37 -> 34, NaF SizesItsBeckeMesh
  156 -> 67, NaF SettlesOnUniform 48 -> 42, LiF XCMeshAudit unchanged; every Etot identical to 1e-10; E drifted at most 5.5e-12 Ha.
  No other long test reaches the floor, so none can move.
- short again (janr2, dc17a7c91): 2041/2041, the same single mover (Deck gradient 15 -> 18, dE 0: here [F,D] itself GROWS at t = 1, a stiff
  mode, so the search takes t = 0.5 each step -- the remainder row).
- cloud day 10 (dc17a7c91 on main with lane A's OOD rows, landed as 6c066ca66): short 0 movers; panel only `GPW_Si.Γ_U_Ladder_LinearResponseUIsAFixedPoint_Panel` 22 -> 18 iterations, ΔE 0 (the same mover cloud day 8 saw on cb53301bb; a floor-firing case, accepted).

Original rows:

| [G7] **A pilot's warm re-convergence loiters on an [F,D] floor above its gate, and its exit is chance** (lane G 2026-12-01, attributing the long-tier iteration movers since main 92a29b598; controller: log it) | `GPW_NaF.Γ_Imp_EnergyRunSizesItsBeckeMeshFromEps_Long`: 6 SCFs (the first, then the pilot's re-convergences), iterations 27/23/11/28/18/62 → 27/21/6/27/6/3 between two builds that differ only at roundoff (the Blaze re-point, the Json owner, import std), Etot identical to 1e-10 in every SCF, the first SCF's trace identical.  After a raster raise the GDM re-convergence sits on a residual plateau of 3e-7..2e-6 against the stated 1e-7 [F,D] gate with E flat to 1e-12, and leaves on a random dip below the gate (62 vs 3 iterations).  Three other long tests moved the same way (Si k222 SwitchesToBecke 37 → 31, NaF SettlesOnUniform 49 → 41, NaF PBE forces 29 → 28; dE 0).  The same shape as 54a8ce781 (a Δρ gate set below the SCF's plateau).  Cost only (E unmoved), but it wastes iterations and makes iteration counts unreproducible. | Measure the achievable [F,D] floor of a warm re-convergence after a raster raise (why is it ABOVE the cold SCF's?), then either gate the re-convergence at that floor with its reason, or find what raises the floor.  Lane B, after its pilot ball-first fix (the same re-convergence path) · lane G's attribution note |

· [G7] **GDM's line search runs below the energy's noise floor when a Δρ gate asks for more than E can see** (controller 2026-11-10, lane S bisect).  GDM descends E, which resolves a density change δ only as δ²·E: at Δρ/N 1e-8 on Si Γ (E 7.1 Ha) that is ~1e-15 Ha, the roundoff floor.  `SolidSession.GeometryRunPicksAndSizesTheBeckeMesh_Long` re-converging from an already-converged D compared energies 0-16 ulps apart, STALLED (7 times), reset its history on each forced mixed step, and the count went 20/24/30/52 across bit-only changes (main already 3 stalls); it ended only on a lucky backtracked step with [F,D] still 2.8e-7.  The TEST is fixed (user ruling: Δρ/N 1e-7 there, cap tightened 35 → 28 at 24 measured, 0 stalls).  What stays open is GDM's own behaviour when a USER states such a gate.  Next action: GDM accepts a step within a noise slack (~64 ulp(E)), or switches acceptance to the [F,D] decrease once E is at its floor, and reports the floor rather than burning iterations; gate on the 1e-8 variant of that test (0 stalls).  Touches GDM: run `-L "panel|periodic"`.  Note: lane S, `~/.config/Claude/side-session-notes/local_109cdf85-cf35-41e9-9234-ea550716526f/lane-s-pilotcost-52-verdict.md`.  **Third case (lane A 2026-11-21, the DE2 row):** NaF Γ LDA on a COARSE Becke radial mesh (MHL nR 40, L53): the raster pilot's restored GDM stage spent 179 of its 200 iterations with E frozen at −24.431070151 and [F,D] wandering 2.4e-7…8.4e-7 against the 1e-7 gate (the quadrature's noise floor in [F,D]); it ended inside the cap by luck.  Every finer mesh, MHL or DE2, took 6-10.  Log `~/Code/qchem6-runs/NaF/de2/NaF_LDA_MHL_nR40.log`.  (Second case `SolidSession.SessionSizesItsRastersOnMatrixElements`: ✅ closed 2026-11-13 by the GDM line minimum, out of `knownRed` → `Records/OpenWork_History5.md`.)

The merged row (2026-12-02):

| [G7] **GDM's energy line search decides on noise below [F,D] ~ sqrt(2 g Delta sigmaE), so a stage near its gate loiters and exits by chance** (MERGED 2026-12-02, controller: the rows "a pilot's warm re-convergence loiters on an [F,D] floor" (lane G 2026-12-01) and "GDM's line search runs below the energy's noise floor" (controller 2026-11-10, lane S) are one defect) | MEASURED (lane B 2026-12-02, side-session note `lane-b-3d-MEASURED.md`): the line-search energy carries sigmaE ~1e-13 Ha of evaluation noise (NaF Gamma, 77 eps|E|), and no step can lower E by more than G^2/(2 g Delta), so below G ~ 2e-7..6e-7 `E(t) < E0` is noise: GDM accepted full steps that GREW [F,D] x1.47 along a stiff mode, backtracked on noise and stalled; NaF's eps 5e-6 warm re-convergence took 81 iterations (21 stalls), lane A's coarse MHL nR 40 179 of 200, Si's 1e-8 geometry run 20/24/30/52 across bit-only builds.  Not the fallback's D-mixer relax (a 0.25 cap gave a bit-identical trace).  BUILDING on `lane-b-3d` (controller ruling (c)+(a)): at or below the floor the line search accepts a trial on the DECREASE of [F,D] (side-effect-free `GradientNormAt`), E held within sigmaE; the rigorous bound `GDMEnergyFloorFD` and the calibration `SCFParams::GDMEnergyNoise` meet in `DirectMinStep` only; policy GDMEnergyFloor files the switch | gates: the 81-iteration SCF, serial reproducibility, no cold-stage regression; short + long + panel|periodic; (b) (a DIIS exit from a stall) only if measured necessary · `lane-b-3d-MEASURED.md`.  **REMARK (controller 2026-12-02, not in lane-b-3d): a line-search step length that REMEMBERS the last accepted t.**  Below the floor the search restarts at t = 1 each iteration; on a stiff mode it backtracks to 0.5 every time and [F,D] contracts only x0.69 per iteration: `Deck.TheGradientActionReportsTheConvergedRunsGradientOverTheDetectedGroup` (restored Si GDM stage) went 15 -> 18 iterations, 7 of them on the [F,D] acceptance, Etot identical (re-judged, accepted).  Next action: start each trial at the last accepted t (or at the secant root of [F,D](t) from the two trials) and measure it on that stage and on NaF's warm stage |

## ✅ knownRed stale bands: both box cases re-judged, their XC mesh STATED (lane B, 2026-12-03, branch lane-b-knownred; OpenWork G7)

**The finding** (lane-b-3d long tier, 2026-12-02): `GPW_Na2Box.Γ_Pol_Null_Linear_SpinSeed_Converges_Panel` read E - E_twin 1.472e-4 against
its band 3.0e-6 ± 1.5e-6, and `GPW_MnOBox.Γ_M6_GDM_Converges_Panel_Long` read drho/N 6.63e-4 against 1.97e-3 ± 1e-3.

**A correction first.** The row said 9c803ee89 still read MnOBox's older value.  That number came from qchem6's ITMain, built 2026-12-01
07:28 and never rebuilt after that tree moved to 9c803ee89: a stale binary.  The ranges below come from banked logs and fresh builds
(a detached worktree, `qchem-lane-b-bisect`, one build per point).

**The bisect** (both cases at every point; serial):

| point | Na2 E - E_twin | MnOBox E / drho/N / Mn |
|---|---|---|
| 3930cbcad (before the 2026-11-29 four-landing merge) | 3.03453e-6 | -30.34160938 / 1.67e-3 / 5.34668 |
| 1525b1de3 (+ lane S gga6) | 3.03453e-6 | same |
| 0e1a32c6a (+ lane A fixedD) | 3.03453e-6 | same |
| f15320c8c = 0a12c03df + doc (+ lane B selector A + star tables) | 1.47203e-4 | moved (bad at 7ea3d619c, main-92a29b59: -30.3422209 / 4.46e-3) |
| 44e123b8b .. HEAD (+ lane A's tie-stable pivot 23b57452f in 417bc8b53) | 1.47203e-4 | -30.34188101 / 6.63e-4 / 5.34598 |

- The pivot: with `PivotedCholeskyTieStable` temporarily calling LAPACK pstrf again, HEAD reads MnOBox -30.3422209 / 4.46e-3 / 5.34565,
  bit for bit the pre-pivot value.  The deck states `ortho CholeskyPivoted`, so the pivot's roundoff reaches the crawl.
- NNLS (69ca0bd25), the snap (ed77b0353) and rastermiss (55b3dde8a) are cleared.  Thread count is ruled out: both cases are bit-identical
  at 1 and 4 threads.

**The mechanism: a route change, not a stale band.**
- Selector A runs an energy run whose pilot measures the XC mesh on the uniform route first.  Both cases left the Becke (40, 29) mesh they
  were measured on (Na2: Becke 60308 points -> uniform 3375; MnOBox: Becke -> a 2.1M-point uniform mesh).
- Na2 compares a CAPPED run with a CONVERGED twin.  The twin's raster pilot raised its XC raster (3375 -> 13824 points, its energy
  -0.3298380 -> -0.3299821); the capped run SKIPS its pilot (no converged D to audit).  So E - E_twin became a cross-grid difference.  On
  the twin's own first grid the offset was 3.1e-6: the known failure, unchanged.  The stated gate had gone cross-grid too.
- MnOBox is a crawl stopped at its cap: its cap state is trajectory-sensitive.  The route change moved it once; the pivot's roundoff then
  moved drho/N 7x on the uniform mesh.

**The re-judge** (pin 10: never a refresh): each case now STATES the mesh its band was measured on, the calibrated Becke (40, 2.0, 29),
audited and never raised.  Na2: `o.xcMesh=qcMesh::BeckeXCParams()` in both runs.  MnOBox: the deck `MnO_box16_GDM.json` states
`xc.mesh {cellKind Becke, nRadial 40, angularDegree 29}` (state B's target -30.34914696 and its CP2K route were measured there).  Results at
1 and 4 threads, identical:
- Na2: E - E_twin 3.03453e-6, drho/N 2.44425e-3: bit-identical to 3930cbcad, inside the unchanged band.
- MnOBox: -30.3416041, Mn 5.34725, drho/N 2.04e-3, [F,D] 3.15e-3: the banked failure (-30.341605123, 5.3473, 1.97e-3, 3.44e-3) to the pivot's
  roundoff, inside the unchanged bands.

**The tier escape.**
- Why no faster tier saw it: both cases are `long;nightly;knownRed` only, and the nightly ended BUILD FAILED 2026-11-30..12-02.  Selector A's
  route moves were judged on every short and panel case its landing ran; these two were in none of them.
- What captures it now: the cases state their mesh, so no routing policy can move them again, and the Na2 gate is a same-grid gate again.
- A lesson for any test that compares two runs: when one arm can stop at its cap, it skips the raster pilot, and an unstated grid then
  differs between the arms.  Such a test states its grid.
- Whether a cheap knownRed case should also ride a landing tier is a user ruling: OpenWork G7, the remainder row.

**The original row** (verbatim):

| [G7] **Two nightly knownRed cases fail their OWN known-failure asserts: their bands went stale on main, unseen while the nightly was down** (lane B 2026-12-02, found by the lane-b-3d long tier; controller: file it, after 3D) | `GPW_Na2Box.Γ_Pol_Null_Linear_SpinSeed_Converges_Panel` (E - E_twin 1.472e-4 vs its band 3.0e-6 ± 1.5e-6, `Boxes.C`) and `GPW_MnOBox.Γ_M6_GDM_Converges_Panel_Long` (drho/N 6.63e-4 vs its band 1.97e-3 ± 1e-3; E -30.34188101, Mn 5.346).  Na2 fails identically on main 9c803ee89; MnOBox reads -30.3422209 / drho/N 4.46e-3 there and -30.34188101 / 6.63e-4 on a59f02544 (6ec650e07 + one print), byte-identical with and without lane-b-3d -- so a landing in 9c803ee89..6ec650e07 moved MnOBox, and Na2's band was stale before 9c803ee89.  A TIER ESCAPE: the cases are `long;nightly;knownRed` only, and every nightly from 2026-11-30 to 12-02 ended BUILD FAILED (the pre-libc++ RelChecked tree), so nothing ran them | bisect 9c803ee89..6ec650e07 for MnOBox (and Na2's earlier move); re-judge each band against its known failure (pin 10: the cap, the offset, the moment -- never a refresh); say which short gate would have seen it, and whether a knownRed case belongs in a tier that runs on landings · lane-b-3d long log `~/Code/qchem6-runs/anchors/lane-b-3d_long.log` |

## ✅ A cheap knownRed case rides the short tier (ruled 2026-12-03; lane B 265e0496b; the remainder of G7 "knownRed stale bands")

User, verbatim: "So I think they should move into the short tier." and, on the controller's proposal, "yes send it".  The three under
~60 s -- `GPW_Na2Box.Γ_Pol_Null_Linear_SpinSeed_Converges_Panel`, `GPW_MnOBox.Γ_M6_GDM_Converges_Panel` (renamed from `_Panel_Long`),
`ResponsePolarizability.GPW_Si_Γ_Pol_OneSpinAlpha_KeepsZeroMoment_Panel` -- are listed in the root CMakeLists `QCHEM_KNOWNRED_SHORT`,
labelled `knownRed` only, so every landing sweep runs them; `ctest -L knownRed` still lists all seven.  Each still asserts its specific
known failure (verified directly: cap 38 / drho/N 2.44e-3 / E - E_twin 3.03e-6; cap 15 on state A, Mn 5.347; the Si-p moment 0.19 e).

The row (verbatim):

| [G7] **A knownRed case rides no landing tier, so a routing change that moves it is first seen by the nightly** (controller 2026-12-02, the REMAINDER of the stale-band row, ✅ main part 2026-12-03 lane B → `Records/OpenWork_History5.md` "knownRed stale bands") | The two box cases went red for three days unseen: selector A (0a12c03df) re-routed both onto the uniform XC mesh, and the only tier that runs them (`long;nightly;knownRed`) was BUILD FAILED 2026-11-30..12-02.  Both now STATE their mesh, so a routing policy can no longer move them, and both run in ~25 s.  The panel tier (`-L "panel|periodic"`) is exactly the one a landing runs when it changes a grid, a routing rule or the SCF path: selector A's landing ran it | USER RULING needed (2026-11-29 moved knownRed out of every other tier): label the cheap knownRed cases (< 60 s) `panel` as well, so a grid/routing/SCF landing runs them; or keep nightly-only and accept a one-night lag · the bisect in History5 |


## ✅ A fixed /tmp name races concurrent sweeps (lane B, 2026-12-04, 243688af3; OpenWork 3J)

Found in lane-b-rk's short sweep: `CalculationFacade.ARunWhoseStateCannotBeSavedIsNotGreen` failed at `exists(path)` after its second
Converge.  Its directory was the fixed `temp_directory_path()/qchem_no_such_dir_StateNotSaved`; another sweep on the box ran the same test,
and its `remove_all` took the file this one had just saved.  It passed alone.

The fix follows the controller's rule (2026-12-04): a test uses a UNIQUE scratch path and removes only what it made.  A grep of every
temp path in `src/*/tests`, `IntegrationTests` and `CLIapps` found eight fixed names, and about 50 others already carried the pid.  ctest
runs each case as its own process, so the pid is unique across concurrent sweeps.
- CalculationFacade: `qchem_no_such_dir_StateNotSaved` and `qchem_UT_basisFile` now carry the pid.
- Deck: `deck_inline_basis` and `deck_basis_file` use the file's own `TmpDir(tag)` (per pid) and remove it at the end.
- Materials: `qchem-ut-calc-materials.json` now carries the pid.
- Gaussian94Reader (3 helpers) and Gaussian94Import (1) wrote fixed names and never removed them.  Each now returns a `ScratchFile`
  (RAII: a per-pid name, removed when the test is done with it, even after an early `FAIL()`).

Short sweep 2105/2105, 0 movers.  Old fixed-name files from earlier sweeps remain in /tmp (nine `qchem_UT_Gaussian94*.bsd`); the new
code neither reads nor writes them.

The row (verbatim):

| **`CalculationFacade.ARunWhoseStateCannotBeSavedIsNotGreen` races concurrent sweeps** (lane B, 2026-12-04, low) | its state directory is a FIXED name under `temp_directory_path()` (`qchem_no_such_dir_StateNotSaved`), shared by every sweep on the box; in lane-b-rk's short sweep another process's `remove_all` took the file the test had just saved (line 527, `exists(path)` false); it passes alone.  Any test with a fixed /tmp name has the same race | make the name per-process (pid, or a gtest `TempDir()` + unique suffix); grep `temp_directory_path` in tests for the rest · this row |

## ✅ The "density ball ×2" audit reference on Li bcc: a MISREAD, the reference was right (lane B, 2026-12-04; OpenWork §3)

The row said: the Li bcc PBE k444 run agrees with CP2K to 3 µHa, yet its audit against the ball ×2 reference reports Hartree ΔE −0.636 mHa,
so the reference looks off.  The run's log (`~/Code/qchem6-runs/Li/li_bcc_pbe_k444.log`), round by round:

| pilot round | ball | E (Ha) | ball ×2 audit, Hartree ΔE |
|---|---|---|---|
| 1 | cutoffFactor 4 | −7.471199000 | −6.360e-4 (OVER: the ball doubles) |
| 2 | cutoffFactor 8 | −7.470563412 | 0.000e+00 (meets: SETTLED) |

- E(cf 8) − E(cf 4) = +6.357e-4 Ha, what the cf-4 run's ×2 reference predicted to 0.3 µHa.
- The 3 µHa CP2K agreement is for the FINAL energy, at cf 8.
- The −0.636 mHa compared the cf-4 run with its cf-8 reference.  That reference was right: the cf-4 run was 0.64 mHa off, and the
  pilot raised it.
- `~/Code/qe-runs/Li/RECORD.md` says the ball settled "2 -> 4"; the log settles at cutoffFactor 8.  That is the misread.
- No code change.

Residual, carried into the ball-policy design (`side-session-notes/.../laneB-ball-policy-DESIGN.md` §5): the cf 8 vs cf 16 reading is
EXACTLY 0.000, and that is NOT yet explained.  It is not a raster clip: L0's FFT box is sized to max(the ball's ecut sphere, the x demand)
(`GpwRasterLadder::PlanL0`), so a bigger ball grows the grid.  Until it is understood, a ball reading at roundoff carries no rate
information, and the ball policy must not fit a decay rate through it.

The row (verbatim):

| **The pilot's "density ball ×2" audit reference disagrees with CP2K on Li bcc** (lane H 2026-12-02) | Li bcc PBE k444, DZVP-MOLOPT-SR: after the raise our E = −7.470563 Ha agrees with CP2K (same basis + PP, 800/1200 Ry) to 3 µHa, yet the audit against its ball×2 reference reports −0.64 mHa (η_E 1.74 over its bound).  If the converged answer matches an independent code to 3 µHa, a 0.64 mHa audit gap says the REFERENCE is off, so the audit can raise a grid for nothing (or certify against the wrong value).  Record: `~/Code/qe-runs/Li/RECORD.md` | Rebuild the ×2 reference on Li k444 and compare its E with CP2K; find which piece of it is not converged (its raster, its fit, its quadrature) · `src/Calculation/Imp/SolidCalculation.C` (pilot audit) |


## X-a-2 ✅ (2026-12-06, lane B, 44dda599c): the multipole Hartree's Fock is its energy's exact gradient

**The row, verbatim (OpenWork §3B, before closing).**

| **The multipole Hartree's Fock is not dE/dD (X-a-2)** (lane B 2026-12-06, measured in X-a; controller: its own row) | The multipole route's operator (`qcMesh::MultipoleCoulomb`, an operator on the δ fit since X-a) answers v = Kq for its two-leg energy E = qᵀKq − ½S(q), S the own-shell ⟨ρ̃|ρ̃⟩.  Neither Kq nor the δ operator's K̄q = ½(K+Kᵀ)q is that energy's gradient (pin 32).  WHY (corrected 2026-12-06, the one-site gate `HamiltonianForces.OneSitesMultipoleHartreeHIsItsEnergysDGradient`; X-a's first reading said cross-site): on ONE site Synthesize at the own nodes is Momentsᵀ, so qᵀKq = QᵀSolveQ = S and E = ½QᵀSolveQ; Kq then misses by the radial solve's own asymmetry ½(Solve − Solveᵀ), which grows with l (Ne one-site molecule 7.0e-8, Ar atom facade at l = 0 4.5e-10), and there K̄q would be exact.  With several sites the cross-site reads add to it, and K̄q is no longer the gradient (water: Kq 6.9e-8, K̄q 1.4e-7).  MEASURED, water LDA dzvp, Tr(J dD) against the central difference of E_H (exact for a quadratic E), worst of 3 random symmetric dD, scaled by ‖J‖_F‖dD‖_F (`HamiltonianForces.EachTermsHAgainstItsEnergysDGradient_DeltaAndMultipole`): **δ with K̄q 1.6e-12; multipole with Kq 6.9e-8; the multipole energy with K̄q 1.4e-7** (single-direction ratios to Tr(J dD) read 2.7e-7 and 2.3e-6 on two draws: a cancelling direction inflates them).  The multipole Vxc (a fitted-potential cell) misses by 4.7e-7 on the same measure.  So the SCF does not minimize the energy it reports, and the route has no force (`DeltaDensityFitter::ForceGap`: two-leg energy). | The operator answers the exact ∂E/∂q = 2K̄q − ½∇_qS(q) and computes E(q) itself, so `UsesTrDV` goes and Tr(DV) is no longer paid.  ∇S needs the adjoint of the own-shell travel; its pieces exist (`SynthesizeAdjoint`, `MomentsAdjoint`, `RadialPoissonSolver::SolveAdjoint`).  Payoff: H = dE/dD to roundoff, and the route's fixed-D force becomes buildable (the δ fitter's three legs plus the second leg's pullback).  Gate: `HamiltonianForces.EachTermsHAgainstItsEnergysDGradient_DeltaAndMultipole` tightens its multipole Hartree case (ceiling 1e-7) to the δ one (1e-10); the converged energy moves at second order in the 2.7e-7 Fock error, judged by pin 10 against `M_DFT.WaterLDA_MultipoleCoulomb`'s oracle. |

**Ruling.**  The user's multipole plan, step 1: "Do the known fix for #2? For the Hartree, yes".  Design accepted by the controller (shared notes `laneB-X-a-2-DESIGN.md`).  Removing trDV ruled: "It's dead once the multipole computes its own E".

**What moved.**
- `qcMesh::MultipoleCoulomb::Potential` = ∂E/∂q of E = qᵀKq − ½S(q), computed as (K+Kᵀ)q − ½ Momentsᵀ[(∂S/∂C)/W + Solveᵀ ∂S/∂V].
- `HartreeEnergy` takes E from q.  Two new `SiteMultipoles` functions, each with its transpose gate:
  - `OwnShellProjection` (∂S/∂C);
  - `OwnShellProjectionAdjoint` (∂S/∂V).
- Tr(DV) is retired with its last reader: the operator, `PointCoulombIntegrals`, `FirstOrderDensityFit` and `Vee_Fit`.

**Gates.**
- H against the finite difference of E, worst of 3 random dD, scaled by ‖H‖‖dD‖:
  - water: 1.5e-12 (was 6.9e-8);
  - Ne as a one-site molecule: 5.5e-13 (was 7.0e-8);
  - Ar via the atom facade: 1.3e-14 (was 4.5e-10);
  - the δ controls: 1.6e-12 / 5.7e-12.
- Short sweep 2142/2142.  The movers, judged by pin 10, all second order in the old 1e-7..1e-10 Fock error:
  - water's multipole −1e-10;
  - Xe ±1e-10;
  - the Z=54 atom −1e-10;
  - four GPW +U identity tests, 0.7..2.7e-9: deterministic, because the +U pseudo-atom's Hartree is the atom default, the multipole.
- `_eqLCut_Long` passes.  RelChecked: 0 warnings.
- The known red is restated to the multipole Vxc alone (that row stays open).

## ✅ seed filing: the run report files the SEED each SCF took (lane G, 2026-12-06, lane-g-container 34014021f; qchem-GUI cdb9eba)

The row, verbatim:

| **The run report never files the SEED a run took** (lane G, 2026-11-26, found while scoping the GUI tests) | for molecules and crystals alike, the report has no record of the starting guess (SAD, spin SAD, a restart and from what, a warm start), so the GUI cannot show it without rebuilding the fact, which the run-report rule forbids | the seeding code `report::Set`s its choice one level into the caller's scope as it seeds (caller sets the context); the GUI reads it · `src/SCFIterator/Imp/SCFIterator.C` seed path, the facades' restart path |

**What landed.**  The caller sets the scope, the seeding code writes one level in.  Each facade files `seed.role` through
`Calculation::FileSeed` as it builds its iterator (Guess / ExactResume / WorkingDensity / Adopted), and after a restore `restoredFrom`
{path, exact, warm, maxDisplacement, electrons} from `RestartedFrom` (a pilot's or stage's carry is not a restore).  The solid facade and
the iterator's two `SeedStrategy` constructors open `seed` around `MakeSeedDensity`, which files the strategy it resolved (`default` when
none was stated), `polarized`, an IonicSAD seed's `formalCharges` and a polarized seed's `siteSpins` (the sign rule both seeds apply:
stated siteSpins, else the structure's flips; a site without a Hund pair is spin-blind).  The seed's grid (`seedDensity`) now nests inside
`seed`.  The atom's `basis` section closes before its iterator is built, as the molecule's does (D-REPORT-TREE-REVIEW B2).
Gate: `CalculationFacade.PrepareFilesTheWholeSetupInItsCallersBuildRunBeforeAnySCF` asserts the molecule's record.  Console, Si IonicSAD:
`seed ▸ role Guess`, then `seed ▸ strategy IonicSAD, polarized false, formalCharges 0, 0`.  GUI: `qviz/seedinfo.py` (the one reader) and a
"Started from" row on the Setup tab; `tests/test_seedinfo.py`.
**Not covered:** a molecule's setup resolves an unstated seed (Auto → SAD) before the seed runs, so the seed cannot say `default` there; that
choice is the setup's policy row, not the seed's.

## xc.mesh fill ✅ (2026-12-07, lane B, 6608d3a72): a stated xc.mesh field fills the rest from its run kind's default

| row | what was open | resolution |
|---|---|---|
| [G1] **A molecule or atom deck that states ONE xc.mesh field ran the SOLID's mesh for the rest** (lane B 2026-12-07, multipole plan step 4) | `deck::FromJson` read `xc.mesh` onto `XCMeshDefault()` (the solid's Becke recipe) for every run kind, so a molecule deck stating only nRadial silently ran beckeOrder 3 (the molecule's is 2, `kMolecularMeshDefault`) and the solid's rotated rule (angRot 0.5).  MeshSymmetry keeps a rotated rule in the lab frame, so an imposed Oh run lost its mesh fold (every step-4 TeF₆ deck printed it).  A silent substitution; the audits it fed compare routes on one mesh, so their verdicts stand | FIX in lane B (controller 2026-12-07): the RunSpec parse seeds the stated mesh from its KIND's default (`MoleculeXCMesh` / `AtomXCMesh` / `SolidXCMesh`) before reading it; gate `Deck.AStatedXCMeshFillsTheRestFromItsKindsDefault`.  The options-only `deck::FromJson(json, RunOptions&)` has no structure and keeps the solid's fill (its callers today: unit tests only) · `doc/Records/MultipoleHartreeTrial.md` step 4 |

## ✅ GDM floor backtrack to t = 0.5: SUPERSEDED by the ‖[F,D]‖² line minimum (lane A, 2026-12-07; re-measured on main 50c047780)

**Verdict.** c9541f5d8 (lane A, the ‖[F,D]‖² line minimum on the floor path, landed with the floorlinear stack) replaced the fixed
start-at-t = 1-then-halve step this row complained about.  Re-measured serial on main 50c047780:
- `Deck.TheGradientActionReportsTheConvergedRunsGradientOverTheDetectedGroup` (restored Si GDM stage): **10 iterations, 2 on the floor
  path** (policy GDMEnergyFloor: "judged its steps on the DECREASE of [F,D] from iteration 9 (2 step(s))"); the row recorded 18, 7 of them
  on the [F,D] acceptance.
- `GPW_NaF.Γ_Imp_EnergyRunSizesItsBeckeMeshFromEps_Long`: stages 26/6/1 and 26/4/1 (the row recorded 27/5/1/28/5/1), the floor judging 2
  steps.  That gate FAILS on main for an unrelated reason (its ε 1e-5 run climbs to Becke L35: the angular tail rule reads r = d2/d1 1.375
  across the Lebedev L29/L35 -> GL L41 rungs as "tail inf"), reported to the controller the same day.

**The row as it stood:**
| [G7] **Below the GDM energy floor the [F,D]-accepted step backtracks to t = 0.5 every iteration** (controller 2026-12-02, the REMAINDER of the merged energy-floor row, ✅ main part 2026-12-02 lane B cb53301bb → `Records/OpenWork_History5.md` "GDM energy floor") | The line search restarts at t = 1 each iteration; on a stiff mode the full step grows [F,D], so it backtracks to 0.5 and [F,D] contracts only x0.69 per iteration: `Deck.TheGradientActionReportsTheConvergedRunsGradientOverTheDetectedGroup` (restored Si GDM stage) went 15 -> 18 iterations, 7 of them on the [F,D] acceptance, Etot identical (re-judged, accepted).  Cost only. | start each trial at the last accepted t (or at the secant root of [F,D](t) from the two trials); measure on that stage and on NaF's warm stage (`GPW_NaF.Γ_Imp_EnergyRunSizesItsBeckeMeshFromEps_Long`, now 27/5/1/28/5/1).  Touches GDM: `-L "panel|periodic"` · History5 "GDM energy floor" |

### ✅ 2026-12-08: a threaded Si Γ run is not bit-reproducible run to run → CLOSED, not a defect (user ruling "Fix the test only")

The 7-ULP difference is threaded roundoff, ten orders below ε.  The four `Deck` deck-vs-by-hand checks now compare to 1e-12 relative (`kSameRunRoundoff`, `src/Calculation/tests/Deck.C`).  The user, the same day: "for this sort of bit identical testing, if you have a good reason for it, then we need to put the extra effort to find a short *unit* test that demos the problem, rather than using brute force full SCF integration tests."

**The row as it stood:**
| **Two identical Si Γ runs at 6 OpenMP threads differ by 7 ULP: a threaded run is not bit-reproducible run to run** (controller 2026-12-08, the day-20 cloud box, first box day at threads=6; every earlier box and every local sweep ran serial, so this never showed) | `Deck.ARunFromADeckEqualsTheSameRunBuiltByHand_Si_Gamma` (SIPP_SR, imposed, densityEcut 20): the deck run gives E = -7.1150614851034035, the same run built by hand -7.1150614851033973 (Δ 6.2e-15 > EXPECT_DOUBLE_EQ's 4 ULP), at the SAME worker count, so it is a schedule-dependent reduction (dynamic scheduling, an atomic or a critical accumulation), not the worker-count order of the row above.  It passed at 1 thread on main-06cb1c05 / land-day20 / land-day20h the same day | reproduce locally at `QCHEM_OPENMP_THREADS=6` in a loop, bisect the threaded regions (`QCHEM_DIAGNOSTICS` per term) to the first one whose output bits vary, make its reduction order-fixed; keep the test's bit claim (it is the right claim) · owner lane H · box log `~/Code/qchem6-runs/cloud/20261208-111136/land-day20b/LastTest.short.log` |

## ✅ GDM from a molecule's SAD seed: two defects let GDM line-search the RAW SEED ORBITALS (lane A, 2026-12-07, lane-a-floorlinear)

**Reproduced on main 50c047780** (gate `DZVP_H2O.LDA_GDM_ConvergesFromItsSADSeed`): H2O LDA gth-lda-valence dzvp, DIIS 11 iterations to
-17.0771396918; GDM refused at iteration 1, E(t=0) +45.7144 Ha (the seed orbitals' own density), +41.97 after its t = 1 step.  DIIS's first
diagonalisation lands at -9.33 from the same seed.

**Defect 1, the engage READING.**  `tIrrepWF` holds a ZERO D' until its first fill, so the seed Fock's `UseFD` read [F',0] = 0 exactly,
and `CanLineSearch` at iteration 1 engaged GDM under ANY gate.  Fix (`SCFAcceleratorGDM`, `itsEnMeasured`): a reading counts only when it
was taken against a density -- orbitals held, or a non-zero D' (a Ladder rung fed DIIS-era densities keeps engaging as before).
REVISED on lane B's review (756a2a5f0): decided at the COMPOSITE, not per block.  Each irrep reports `SawADensity()`; `CanLineSearch`
engages when every block is `Ready()` and at least ONE saw a density, so an empty irrep (CH4 C2v a2, D' = 0 for good) cannot veto the
step.  Gate: SCFTrace's CH4 C2v HF Ladder asserts a geodesic (t_ls) on every row after the hand-off (the per-block rule fails row 10).

**Defect 2, the engage GATE.**  The molecular defaults gave standalone GDM DIIS's gate, and `DIISEngageGate` is 100 on a density Fock
(DIIS engages from iteration 0 there).  So even with defect 1 fixed, iteration 1's diagonalisation committed a full geodesic from the
seed orbitals at [F,D] 23 (same +41.97).  GDM's geodesic is a LOCAL quadratic model; a stated gate of 1.0 converged in 15 iterations, the
Z-scaled 0.25 in 20.  Fix (policy layer, `MolecularAcceleratorDefaults(diisGate, gdmGate)`): a molecule's GDM keeps the Z-scaled gate on
every model, as the atom always did; a stated `gdm.engageBelowFD` still wins.  756a2a5f0 makes the atom's GDM gate its own too (a stated
`diis.engageBelowFD` moves DIIS only; the retired `directmin` alias is `gdm.engageBelowFD` 1e10) and files both gates as the policy row
`AcceleratorEngageGates` (molecule and atom: stated / a density Fock / Z-scaled).  Same 11 movers on the re-sweep.

**Movers (short sweep vs land39, 2165/2165 green): 11, iterations only, every energy unchanged** -- solid GDM stages from a carried
density, which used to engage at iteration 1 on defect 1's fake zero and now take one fixed-point step first: 9 fewer (GDMResumeReads
22 -> 18, SiBox eqUnfolded 64 -> 56, eqFinite 47 -> 43, Al EverySeed 101 -> 92, SessionSizes 42 -> 40, Deck gradient 22 -> 20, SizedState
23 -> 22, PilotsReconvergence 18 -> 17, Dispersion 59 -> 58), 2 one more (FacadeMatrix Solid_Stages, FacadeStages restored first stage
17 -> 18).  `DZVP_C.LDA_M3_GDM_ARepickedStepMeasuresItsE0` lost its re-pick (carbon's 2p crossing sat on the first line search from the
seed), so the gate moved to Si's triplet (`DZVP_Si…`, re-picks on steps 2-5).  The `FacadeMatrix` StagedAccelerators comment that blamed
this defect for its first-stage Ladder is corrected (the Ladder stays the cell's choice).

**The row as it stood:**
| **GDM from a molecule's SAD seed builds a broken first iterate** (lane A, 2026-12-04, found writing the FacadeMatrix per-stage accelerator cell; NOT caused by it: a plain GDM setup fails the same way) | H2O, LDA, `gth-lda-valence`, dzvp, the default SAD seed, `accelerator: GDM` (a setup, or a first schedule stage): the first iterate's energy above the structure constants is +34.99 Ha (Etot 41.97, Ekin 81.32, Eee 44.11), so the run is refused as "the Hamiltonian it was built from is broken".  The same molecule on DIIS, on the Ladder, or on GDM from a converged D (a later stage) converges to -17.0771396918.  A LOUD REFUSAL, not a wrong number: the run ends as a failed Outcome through the first-iterate guard, no energy is returned (measured on this H2O only; other molecules and routes unmeasured, so whether the guard catches every case is open).  The matrix-free SAD seed and GDM's first step disagree: GDM steps from orbitals the seed never built, or its first Fock reads no D | reproduce with `MoleculeCalculation::Prepare(MoleculeSetup::Resolve(H2O, {.model=LDA, .pp="gth-lda-valence", .accelerator=GDM, .molecule={.basis="dzvp"}}))` + `Converge()`; check what D the GDM accelerator's first iterate sees (CoreGuess seed as the control) · `src/Calculation/tests/FacadeMatrix.C` (`StagedAccelerators` uses the Ladder for the first stage because of this) |
## ✅ TSan weekly: 107 value failures with "0 races" were two UBs, three races and a parser that read every race as 0 (lane H, 2026-12-08, lane-h-tsan-ub; OpenWork §3)

**The row as filed (controller, 2026-12-07):**

· **The TSan weekly build fails 107 of 2058 tests on VALUE checks, with 0 races; untracked until 2026-12-07** (controller daily check, user 2026-12-07: *"yes file it for any lane you choose."*).  Run 2026-12-02 (445ded0d, `~/Code/qchem6-runs/tsan-weekly.d/2026-12-02_445ded0d.summary`, QCHEM_OPENMP_THREADS=4, archer): RACES 0; failures are real gtest value mismatches (e.g. `M_PG_Oracle.nuclear` at M_PG_Oracle.C:68), clustered in integral/derivative gates (collocation pullbacks and jets, libcint matches, 3C blocks, geometry derivatives, GPW forces, a few SCF traces).  The same tests pass in Release and RelChecked, so the TSan build computes different numbers: suspect its compile flags (the Enzyme derivative TUs' -O2/vector-width pin, -O1 under TSan, libcint or OpenMP/archer).  NEXT: diff the TSan tree's flags against Release for one failing TU, reproduce one failure under TSan, fix the build (or the code if TSan exposed a real UB); then the next Wednesday run must be green apart from races.  Owner lane H · `~/Code/qchem-tsan`, `qchem6-runs/tsan-weekly`.

**Verdict: not the build flags.**  The TSan tree compiles the same code; it exposed real defects.
- **UB, Triangle3D::Add** (65059097c): the loop compared theT's iterator with THIS store's `end()`.  TSan's allocator packs same-size blocks
  back to back, so theT's buffer could start exactly at this one's end and the sum stayed zero (glibc's chunk headers never allow that).  One
  index over both stores now, and a size mismatch throws.  This was most of the 107 (the integral, derivative and force gates).
- **UB, Deck.C pre-flight** (1f071bcdf): `const SCFParams& fin=spec.Stages().back().scf` dangled (`Stages()` returns its vector by
  value).  A copy now.  UB in Release too.
- **Race, PrimGaussian::GetH1** (9530fb60b, corrected by 2f5da2739): a lazy `new Hermite1` on a mutable pointer, called from the threaded
  3C group-block fill.  Built in the constructor for L <= Hermite1::LMax (3); `GetH1` refuses a larger L by name.  ⚠ 9530fb60b built it for
  every L and broke 26 short-tier tests on g/h primitives; RelChecked and the TSan subset did not see it, the full Release sweep did.
- **Race, Cache2::get** (50cc5ce9f): one PrimitiveStore is shared across irreps by AssembleFock's OuterFor, so the lookup/insert raced.  An
  INTERIM `std::shared_mutex` (shared lookup, exclusive insert with a re-check; controller ruling 2026-12-07); lane S's ExponentSet note
  replaces the keying.
- **Race, GDM diagnostics** (a0a93985f): four `std::cerr <<` chains from threads (interleaved lines, and a race on cerr's format state).  Each
  `[GDM]` line is now ONE `sputn` (`std::osyncstream` is still experimental in libc++).
- **The weekly's parser** (`~/Code/qchem6-runs/tsan-weekly`, NOT versioned; backup `tsan-weekly.bak-2026-12-07`): ctest's LastTest.log
  puts the `Testing:` and `Test:` lines next to each other, with the output after `Test:`, so the body regex always captured nothing and
  every run reported "RACES 0".  Fixed; re-parsed, the 2026-12-02 log has 135 reports in 37 tests (the other 2 of its 137 SUMMARY lines are
  SEGVs).
- **archer's "double lock of a mutex"** (in `ompt_tsan_mutex_acquired`, on archer's own std::mutex): archer's false positive without
  `TSAN_OPTIONS=ignore_noninstrumented_modules=1`, the option archer's own startup message asks for.  A/B on
  `M_CollocationPullback.UnderAConstantFieldThePullbacksSumToTheEggBoxOnly`: without it, 1 report and exit 66; with it, clean.  The weekly
  now sets the option; `scripts/tsan.supp` is unchanged.  qchem's own code stays instrumented, so its races are still reported.
- **MolecularRelaxation's SEGV** (vector3d.C:88 from line 86): a downstream effect of the races; it passes under TSan now.  The test indexed the
  geometry of a FAILED relax (`Relax` returns `{}`); it now asserts the geometry is not empty first.

**Gates (2f5da2739):** Release short 2164/2164; anchordiff vs 65059097c 0 movers of 2140; RelChecked builds; TSan rerun of the 107 (105
still match a test name) at QCHEM_OPENMP_THREADS=4 with archer: 104 pass, 0 race reports.  **Still red:**
`RealComplexTerms.ARealTRIMGPWBlockGivesTheOneElectronAndPPForcesAndVirialsAndNamesTheRest`, an unordered reduction (it changes from run to run at 4
threads and is exact serially) = the 3I row.  The lazy caches TSan has not reported yet (`Ω::SelfRNLM`, `Cache3::get`, the
`PrimitiveStore::Use` single-thread assert) = the 3J row.

## ✅ Unordered force / virial reductions: three arrival-order folds, now summed in item order (lane H, 2026-12-08, lane-h-reduction; OpenWork §3I)

**The row as filed (lane H, 2026-12-08, from the TSan weekly):**

| **A force / virial walk sums in a thread-dependent order: it changes run to run at a FIXED thread count** (lane H, 2026-12-08, from the TSan weekly) | `RealComplexTerms.ARealTRIMGPWBlockGivesTheOneElectronAndPPForcesAndVirialsAndNamesTheRest` at QCHEM_OPENMP_THREADS=4 (TSan tree, archer): \|V_c - V_r\| 1.27e-13 in one run, 8.9e-16 in the next; `Stress` vs `MakeVirial/Ω` misses EXPECT_DOUBLE_EQ by ~4e-15 relative (line 854); serial it is exact.  An unordered reduction = a CODE DEFECT (CLAUDE.md), never a looser gate; the routine sweeps are serial, so only the weekly sees it | find the reduction in the kinetic + PP + Pulay force/virial walk on a GPW block (atomic / critical accumulation, or partials summed in completion order) and order it; the gate stays bit-for-bit · `Records/OpenWork_History5.md` "TSan weekly" |

**Verdict: three arrival-order folds.**  Each walked its work items under `#pragma omp parallel for schedule(dynamic)`, kept per-thread
partials, and summed them under `omp critical`: the summation order was the order threads FINISHED, so the bits changed run to run at a fixed
thread count (a CODE DEFECT by CLAUDE.md, never a looser gate).  The fix keeps one slot per work item whose size depends only on the work, and sums
the slots in item order after the loop, on the serial and threaded paths alike, so the result is the same bits at ANY thread count (stronger than
the round-robin accumulators of the collocation scatter, which are deterministic only at a fixed count).
- **GPW potential pullback (force)** (`PG_Cart_MnD/Evaluator.C` `IntegratePotentialPullbackFolded`, 2c58f3f57): one (G_i, G_j) pair per shell pair,
  added to the shells' sites in shell-pair order (a shell spanning two sites now throws `logic_error`).
- **Its virial** (`IntegratePotentialVirialFolded`, 2c58f3f57): ten doubles per shell pair, summed in shell-pair order.
- **The periodic Becke weight response** (`Structure/Imp/MeshFactory.C` `PeriodicBeckeResponse::Pullback`, 2dc51eb25): the same defect, found by the
  sweep for the pattern; fixed chunks of max(64, n/1024) points, partials summed in chunk order.  The molecular Becke response is serial; the other
  threaded loops in MeshFactory partition their OUTPUT, so they are fine.

**Gates** (each fails on the old code, passes on the new; sweeps are serial, so each sets its own worker count through `ScopedWorkerThreads` and
asserts it took): `RealComplexTerms` ARealTRIMGPWBlockGivesTheOneElectronAndPPForcesAndVirialsAndNamesTheRest now computes F and V at 1 and 4 workers
and compares bit for bit (|F_c-F_r| = |V_c-V_r| = 0 at 1, 2, 4, 8 threads; the test went 8 s -> 19 s);
`LatticeMesh.ThePeriodicBeckeWeightResponseIsTheSameBitsAtAnyWorkerCount` (new, 2 s; red 3 of 3 runs on the old code).

**Sweep** (`~/Code/qchem6-runs/sweeps/lane-h-reduction/`): base 0c6106041 2176/2176, fix 2dc51eb25 2177/2177, anchordiff 0 moved of 2152 at 1e-10;
RelChecked `allTests` builds (rc 0).  Not re-run: the TSan tree (the weekly will show it).

## ✅ quadratureMesh rename (2026-12-08, lane B, 37187fbd4..b869e8270): the run's one mesh recipe is named for what it is

**Ruling.** User 2026-12-07, relayed by the controller: *"yes rename it, quadratureMesh is fine."* and *"I am, suspicious because we do
sometimes also evaluate things like ||rho[D]-rhi_fit||."*  The recipe called `xcMesh` builds every mesh a run makes, not the XC mesh
alone: a molecule's or an atom's XC term, its mesh-borne Hartree (δ / direct sum / analytic / radial Poisson / multipole), its
pseudopotential (molecule PP_Local / PP_NonLocal, the pseudo-atom's KB radial quadrature), the SAD seed and the HF seed's LDA sibling;
on every kind the Δρ convergence measure and the site moments; on a solid the site partition, the raster routing, the pilot, the audits
and the restart fingerprint.  The inventory (file:line, by consumer) is the notes file `laneB-xcMesh-inventory.md` of 2026-12-07.
Renamed everywhere, solid included.  No number moves: every stage is a respelling.

**Stage 1, the C++ identifiers (37187fbd4).**  Old → new:
- `RunOptions::xcMesh` / `Setup::xcMesh` / `RunIdentity::xcMesh` → `quadratureMesh`; `xcMeshKindOnly` → `quadratureMeshKindOnly`;
  `RunOptions::Solid::xcMeshSymmetric` → `quadratureMeshSymmetric`
- `MoleculeXCMesh` / `AtomXCMesh` / `SolidXCMesh` → `MoleculeQuadratureMesh` / `AtomQuadratureMesh` / `SolidQuadratureMesh`
  (`MoleculeXCMesh` KEPT as a forwarding alias: pybind/ calls it, and lib-side work does not edit pybind/ -- flagged for its owner)
- `qcMesh::XCMeshDefault` / `XCMeshSharpness` → `QuadratureMeshDefault` / `QuadratureMeshSharpness`; `policy::ResolveXCMesh` →
  `ResolveQuadratureMesh`; `SolidSetup::InvariantXCMesh` → `InvariantQuadratureMesh`; `SolidCalculation::ResolvedXCMesh` →
  `ResolvedQuadratureMesh`; `MoleculeCalculation::HasXCMesh` → `HasQuadratureMesh`
- `SolidCalculation::XCMeshAudit` and `PostAction::Kind::XCMeshAudit` → `MeshAudit`
- test names: `XCMeshSelector` suite → `QuadratureMeshSelector`; `GPW_LiF.Γ_Becke_XCMeshAuditReadsTheCurvatureError_Long` →
  `Γ_Becke_MeshAuditReadsTheCurvatureError_Long`; the Deck / SolidSetup / Mesh cases spelling XCMesh likewise

**Stage 2, the deck keys (5b9619644; doc 2e701d089).**  The old names keep READING as aliases, to the same run; a deck stating both
spellings is refused; a record writes the new names only:
- `xc.mesh` (and before it `solid.xcMesh`, the retired schema-1 place) → top-level `mesh`
- `solid.xcMeshSymmetric` → `solid.meshSymmetric`
- postSCF `xcMeshAudit` → `meshAudit` (the audit's record `action` too)
- the record's `run.xcMesh` (a molecule's run summary) → `run.mesh`; the pilot's restate line writes `mesh`; the retired `QCHEM_BECKE_*` variables point at
  `mesh.*`
- the 13 repo decks stating `xc.mesh` and the 9 stating `solid.xcMeshSymmetric` respelled; `decks/states/` untouched

**Stage 3, the record and fingerprint keys (f869f3af4).**  A state written before the rename reads its old keys as the new ones
(`RecordOnlyLegacy`, SCFState.C), so it compares as a new file would; the vendored states stay unrefreshed:
- fingerprint `grids.xcMesh` (solid, atom) → `grids.mesh`; `grids.xcMeshRadial` / `grids.xcMeshDegree` (molecule) → `grids.meshRadial` /
  `grids.meshDegree`
- report: gridPilot `sizes` `xcMesh` → `mesh`; `nonlinearMesh.siteMoments.source` → `mesh`; the solid pilot summary and `statedOver.grid`
  → `mesh`; policy KindDefaults' filled-key name `xcMesh` → `mesh` (the deck key it fills); the run banner `mesh=`
- gate `SolidState.AVendoredStatesOldMeshKeyReadsAsTheNewOne` (every file in decks/states/ reads with grids.mesh, none with the old key),
  and end to end the resumed anchors GPW_MnO.Γ_U_Shub_Pol_Smear_Saved_CP2K_Long, GPW_MnO2.Γ_U_Shub_Pol_Smear_Saved_FixedDHoldsItsAnchor_Long,
  GPW_Mn2Box.Γ_Becke_Pol_Smear_Saved_WidenedKeepsEachOrder_Long pass (2026-12-08)

**Stage 4, the policy rows (b869e8270; trackers 00b61ce0f).**  A grep of the `policy` scope finds them under the new names:
- `XCMeshInvariance` → `QuadratureMeshInvariance`
- `SolidXCMeshRadial` / `Vetoed` / `UniformCoarse` / `UniformDearer` / `BeckeDenser` / `Settled` / `NotSettled` → `SolidQuadratureMesh…`
- `MolecularXCMeshClimbs` / `PartlyStated` / `Settled` / `NotSettled` → `MolecularQuadratureMesh…`
- `StatedXCMeshMissesEps` → `StatedQuadratureMeshMissesEps`; `XCMeshAngularUnaudited` → `QuadratureMeshAngularUnaudited`
- the live trackers (OpenWork.md, OOD-SOLID-Cleanup.md) cite the new names; the history files keep the old ones verbatim

**Left as they were:** comments naming retired classes (`XCMeshShare`, `MakeXCMesh`, `XCMeshSource`, `xcMeshPilot`), the histories, and
the XC-specific names that ARE XC's (`MakeXCQuadrature`, `XCQuadratureParams`, `BeckeXCParams`, `XCPolicy.C`).

**Landing sweep** (all four stages and 56cf68332): short 2174/2174; `scripts/anchordiff` against land42's log (its test names mapped through
stage 1's renames) at 1e-10: 0 of 2147 moved, the three new gates in one log only.  Panel and periodic tiers not run; the resumed anchors
above cover the restore path.  A tracker's descriptive text that spells `xc.mesh` or `xcMeshSymmetric` for past work stays: both read.

## ✅ The Becke angular look-ahead raised an entry rung on a rule-family switch (lane A, 2026-12-08, lane-a-floorlinear 92a7d7450)

**Fix: the chain estimate.**  r = d2/d1 >= 1 is "not geometric YET", not "divergent", when the rungs cross a rule family (Lebedev L35 ->
GL L41).  `BeckeChainEstimate` telescopes the measured differences and closes at the first converging ratio, e0 = sum_{i<k} d_i +
d_k/(1 - d_{k+1}/d_k) (k = 1 is the old `BeckeLookAheadEstimate`).  `ClimbBeckeLadder` looks one rung further (`BeckeClimbStep::further`)
only while no ratio has converged AND the measured sum meets the target; a sum over the target (NaF PBE's plateau 1.45e-5 + 1.49e-5) or no
rung further (the ladder's end, a site without the rule) raises as before.  On NaF LDA ε 1e-5: L29/L35 1.847e-6, L35/GL L41 2.538e-6,
GL L41/L47 6.542e-7 -> estimate 5.27e-6 against 2e-5, (40, L29) kept, E -24.4310716159 = `kNaFBeckeE_eps1e5`.  The estimate over-reads
here (it takes the jump d2 as the head of the geometric tail): the safe side.  Lane S's NaF PBE gates (free, imposed) still pass.

**Tier escape (why short missed it):** no short gate had a ratio >= 1 under the target across a family switch; the only case was the
`_Long` NaF eps test, and nobody read the nightly that went red 2026-12-04.  **Short gate now:** UTMesh
`BeckeClimb.ARatioAboveOneAcrossARuleFamilySwitchLooksFurtherWhileTheMeasuredPartMeetsTheTarget` (the NaF numbers),
`TheChainEstimateSumsTheMeasuredPartAndClosesAtTheFirstConvergingRatio`, `AnOpenChainWithNoRungFurtherRaisesAsBefore`.  The NaF test is
off QCHEM_NIGHTLY with its plain gate restored.

**Movers (short sweep 2176/2176):** 6, each a look-further on the same L35 -> GL L41 jump, each one angular rung lower within its ε
(|dE| <= 7.9e-7; iterations equal or fewer): M_DFT H2S SADSeed eqCoreGuess (+7.9e-7, 20 -> 18), LiF IonicSAD (+2.4e-7), OxygenTripletPP
SpinResolvedSeed (+9.3e-8, 47 -> 31), GPW_SiBox Γ_Imp_Smear_eqFinite, OSi_PP_U MultiSpeciesRouting, MeshAudit DunlapHartreeIsMeshFree
(17 -> 9).  Observed, not changed: at ε 5e-6 the NaF (60, L29) rung reads r 0.887 across the same switch, a converging but near-1 ratio
whose estimate (2.4e-5) over-reads and raises; the run settles at (60, GL L41).

**The row as it stood:** | **The Becke angular look-ahead raises an entry rung 10× under target on a rule-family switch: NaF LDA ε 1e-5 climbs L29 -> L35** (lane A 2026-12-07, controller-filed; TIER ESCAPE: red on every nightly since 2026-12-04, unread) | The look-ahead (lane S 50d12d89a, landed 2026-12-04 as 0dc023897 "NaF PBE fix") settles the angular axis only on a converging ratio: r = d2/d1 >= 1 gives tail estimate = inf and a raise.  On `GPW_NaF.Γ_Imp_EnergyRunSizesItsBeckeMeshFromEps_Long` at ε 1e-5 (target 2e-5), pilot round 0: the entry rung (nR 40, L29 Lebedev) reads |dE_xc| **1.847e-6** against L35 Lebedev, then L35 against **GL L41 2.538e-6**, **r = 1.375** -> OVER, raised to (40, L35) (there r = 0.258, meets).  So an entry rung 10× under target is raised because the third rung switches rule FAMILY (Lebedev -> GL): the d2 across a family switch is not the same tail as d1.  The radial axis meets (1.437e-5).  The test asserted the entry rung (measured 2026-11-24, lane B); RED on main 50c047780 (serial, janr2) and on the day-19 cloud box alike; last GREEN nightly 2026-12-03 (f5d9264f, before 50d12d89a), red 12-04 af96abb4 onward.  A cost, not a wrong number (one raise).  The look-ahead exists for exactly this switch (NaF PBE L47/L53 agreed by accident across families, 31 uHa off), so "ignore the switch" is not a fix | design: take d2 within ONE family (the next rung of the same rule, Lebedev L41 if it exists, else the switch is a NEW measurement and r is not formed), or carry the family into the ratio; re-check lane S's NaF PBE case and the SeedTestReport replays.  Answer the tier escape: which short gate captures an angular raise on a family switch.  The test is on QCHEM_NIGHTLY asserting that one raise · owner lane A, after §3D "GDM from a molecule's SAD seed" · `src/Mesh/BeckeClimb.C` (`BeckeLookAheadEstimate`), `src/Mesh/Imp/BeckeClimb.C` ~104 |

## ✅ The cold rutile relaxation set every long tier's wall (lane A, 2026-12-08, lane-a-floorlinear faf5cc8fe)

A case on BOTH QCHEM_NIGHTLY and QCHEM_PERIODIC adds the label `periodicAndNightly`.  Every long tier's `-LE "panel|periodic"` and the
periodic tier's `-L "panel|periodic"` match it as a substring; `scripts/nightly` now excludes only the exact labels (`-LE
"^(panel|periodic)$"`) and keeps it.  Checked with ctest -N: the routine long tier 53 tests (the relax gone, its stationary twin kept), the
periodic selection lists it, the nightly selection 54.  Only GPW_TiO2.k222_RelaxesToCP2KsCell_Long is on both lists today.  The §3E
Uni-twin fix still takes it off QCHEM_NIGHTLY altogether when it lands.

**The row as it stood:** · **The cold rutile relaxation sets every long tier's wall, serial, and idles the cloud box** (user 2026-12-08: "The c;loud box is only 50% utilized for much of this run." / "should I file an OpenWork row to move the cold TiO2 relaxation to the periodic tier?" "Yes"; controller-filed).  On the cpx62 box days 19 and 20 the long tier (`-L long -LE "panel|periodic"`, -j8 x1 thread) ran 2899 s / 2803 s, and that wall IS one test: `GPW_TiO2.k222_RelaxesToCP2KsCell_Long` (the next longest, 1315 s, ends ~25 min earlier, leaving 1 of 16 vCPU busy).  It is on QCHEM_PERIODIC (cold gate, twin `GPW_TiO2.k222_CP2KsCellIsStationary_Long`, "55 min, 4 threads"), but ALSO on QCHEM_NIGHTLY as a known red (the §3E "TiO2 k222 energy vs CP2K is MESH-limited" row), and the CMake rule "a case also on QCHEM_PERIODIC is taken off the periodic tier" relabels it `long;nightly;knownRed`, so every landing long sweep, every box long tier and the nightly run it, at the tier's thread count.  Controller fix already taken: box queues state `threads=1,4,4` from the next box day (runq's own default is x2).  Next action: run the cold relaxation in the PERIODIC tier only: the nightly known-red label set for a QCHEM_PERIODIC case becomes `long;periodic;nightly;knownRed` (or the long-tier filter drops `nightly` where the nightly already covers it), so the landing long tier sees the cheap twin and the panel/periodic pass the cold run; check `scripts/nightly` still runs it; then the long tier's wall falls to ~1300 s.  Owner: lane A (owns the TiO2 known-red row, whose Uni-twin fix takes it off QCHEM_NIGHTLY anyway) · root `CMakeLists.txt` QCHEM_NIGHTLY / QCHEM_PERIODIC, `~/Code/qchem6-runs/cloud/20261208-111136/main-06cb1c05/long.out`


## ✅ GPW collocate/gather vs CP2K: same task list, ~5.6× / ~6.6× FASTER per density; the supercell gate is met (lane S, 2026-12-08, lane-s-cp2kcompat; OpenWork §4)

The user's 2026-12-07 gate (*"we should deal with it before doing anything like Li_xCoO_2 super cells."*) asked for the collocation and
the gather to stand beside CP2K's on equal terms.  Three lane S steps closed it: per-primitive level routing (0becd2eaf: 922 / 1493 s ->
53 / 89 s per density), the ExponentSet set-pair walk (cdcd4eec3, landed as land47: 291,132 -> 18,502 cubes, 53 / 89 -> 4.1 / 4.4 s),
and the cp2kCompat task list (ea692a7fe: policy.prefactorTaskList off builds CP2K's task_list_methods.F list).

CLEAN RE-TIME (2026-12-08 22:34-23:05, box free of sweeps, cpu/wall 1.00; k222 lightly paged), LiCoO₂ U=0 PBE, serial, one SCF
iteration, `~/Code/qchem6-runs/LiCoO2/lane-s-cp2kcompat/{base,cp2k_G,cp2k_k222}.log`:

| arm | grids | cubes / collocation | collocate / density | gather / density |
|---|---|---|---|---|
| qchem list, Γ | 60³ finest (pilot-free, stated) | 18,502 | 4.14 s | 4.43 s |
| cp2kCompat, Γ | CP2K's 72³ / 40³ / 24³ / 15³ (250 Ha, REL 30 Ha) | **13,049** | 4.8-5.3 s | 4.4-4.6 s |
| cp2kCompat, k222 | the same | **13,049** | 4.9 s | 4.4 s (+ 7 memo replays, ms) |
| CP2K, k222 (`licoo2_U0_k222_prod.out`) | 72³ / 40³ / 24³ / 15³ | 13,049.5 (grid_library counter 195,743 / 15) | 27.7 s | 29.9 s |

On the same cubes: collocation ~5.6×, gather ~6.6× faster than CP2K's serial grid library.  The earlier "twin merge" lever was a
misreading: CP2K's symmetric neighbour list stores each distinct atom pair once (our a <= b enumeration already does) and keeps every
image of a self pair; the 18.5k vs 13k gap was CP2K's EPS_PGF_ORB primitive screen.  What cp2kCompat cannot match yet has its own
rows: the raster GGA (§3B, a library hole), the task-list eps deck keys (§3A), the pullback following the CP2K list (§3I).

**The rows as they stood:**
· **GPW collocate/gather speed vs CP2K on the SAME task list: we are now ~5.8× / ~6× FASTER per density (walls from a loaded box; re-time clean before closing)** (user 2026-12-07 gate before any Li_xCoO₂ supercell: *"we should deal with it before doing anything like Li_xCoO_2 super cells."*).  lane S 2026-12-08, `~/Code/qchem6-runs/LiCoO2/lane-s-cp2kcompat/`, serial, one SCF iteration: under cp2kCompat (CP2K's task list, c2ae69467; CP2K's ladder 250/83.3/27.8/9.26 Ha at REL 30 Ha = 72³/40³/24³/15³) we walk **13,049 cubes per collocation, CP2K's counter 13,049.5**; collocation **4.75 s (Γ) / 5.0 s (k222)** per density against CP2K's `grid_collocate_task_list` **27.7 s**, gather **4.6 / 5.0 s** against **29.9 s** (box loaded by a long tier: cpu/wall 0.92-0.98, PAGED).  On qchem's own list and grids (60³ finest): 4.7 / 4.9 s.  The two levers were per-primitive level routing (0becd2eaf) and the set-pair walk (cdcd4eec3, 291,132 → 18,502 cubes).  UNMATCHED under cp2kCompat (listed so no row claims more parity than it has): the GGA XC still needs the Becke mesh (the uniform-grid GGA route is GGA stage 4), so beckeXC is stated on; the force pullback / jets / virial and the static local-PP gathers keep qchem's list; CP2K's cube POINT counts are not reported by CP2K, so only cube counts and walls are compared · NEXT: re-time both arms on a quiet box (or the cloud day), then close this row; a supercell plan may start · `PG_Cart_MnD/Evaluator.C` `CollocateDensityFolded` / `IntegratePotential`, `CP2KTaskListRadii`.
· **LiCoO₂ U=0 against CP2K: one collocation costs 1.9× CP2K's (was 26×), one gather 3.0× (was 48×)** (lane S 2026-12-06/07; record: note `lane-s-cp2k-attribution-PREP.md` §7, runs `~/Code/qchem6-runs/LiCoO2/lane-s-collperf/`).  CAUSE, found by the `collocate_census` diagnostic (0becd2eaf) on one Γ collocation: the grid level was a property of the CONTRACTION pair (`PairLevel` at its most compact primitives), and every DZVP-MOLOPT-SR contraction carries its atom's sharpest exponent (O 10.39, Li 7.13), so all 253 pairs routed to the 60³ rung and the diffuse primitive pairs walked boxes ~20× the cell: **1.29e12 box points per collocation, against 7.1e10 at their own levels**.  FIX 0becd2eaf (user ruling 2026-12-07, "no code path leads to diffuse pairs being cached in the finest grid"): each primitive pair on its own level (`PrimitivePairLevel`) in the collocation, gather, jets and transition twins; gates `M_PrimitiveLevels.*`.  Γ, serial, one SCF iteration (`licoo2_U0_G_census.json`): collocation **922 / 828 → 53.2 / 51.7 s** per density against CP2K's `grid_collocate_task_list` **27.7 s**; gather **1493 / 1445 → 89.2 / 90.8 s** against `grid_integrate_task_list` **29.9 s**.  Etot after the iteration moves −21 µHa (1.2e-7 relative, the routing tolerance); H₂O DZVP-MOLOPT probe re-judged −17.1824862 (was −17.1824850; CP2K −17.1824875).  SUPERSEDED 2026-12-08 by the set-pair walk and the cp2kCompat task list (row above: ~6× faster than CP2K per density on the same 13,049 cubes) · close with the row above · `PG_Cart_MnD/Evaluator.C` `CollocateDensityFolded` / `IntegratePotential`, `doc/Benchmark.md` §5a.
· **LiCoO₂: we walk 15,280 cubes per collocation where CP2K walks ≈ 13,050** (lane S 2026-12-07, `collocate_census` after 0becd2eaf).  The units match: one CP2K task (`task_list_methods.F` `task_list_inner_loop`) is one (atom pair, image, set pair, ipgf, jpgf) cube with lp = la_max(set)+lb_max(set), counted once per cube by `grid_library_counter_add` (195,743 over 15 collocations).  We walk one cube per primitive pair of each CONTRACTION pair (291,132), 18,502 distinct when the contractions of one ExponentSet are merged, 15,280 with the Hermitian twin (a at A, b at B+R) = (b at B, a at A−R) merged as CP2K's symmetric neighbour list does.  By lp (ours / CP2K): 2 Li-Li 4105 / 3283, 3 Li-O 5339 / 3042, 4 O-O+Co-Li 4315 / 3578, 5 Co-O 984 / 1706, 6 Co-Co 489 / 1440.  The screens differ: CP2K keeps a primitive pair when r_a + r_b ≥ d_AB, each r the primitive's own radius at EPS_PGF_ORB 1e-5 WITH its contraction coefficient and l, geometry only; we keep it when αβ/(α+β) d² < ln 1e10 and |D| allows, so we keep more small-coefficient diffuse Li/O pairs and screen more Co pairs on |D|.  Two levers: merge one ExponentSet's contractions into ONE cube (291,132 → 18,502 kernel calls; the exp tables are ~63% of a cube) and the twin (→ 15,280).  **The ExponentSet merge LANDED (lane S 2026-12-08, cdcd4eec3, ExponentSet note step S3)**: the collocation and the KS gather walk one cube per (set pair, image, primitive pair), gate `M_PrimitiveLevels.MoloptWater...` (cubes walked == distinct set-pair cubes); H₂O 12 bohr MOLOPT 33,306 → 3,290 cubes, LiCoO₂ not yet re-measured **RESOLVED 2026-12-08 (c2ae69467)**: cp2kCompat's task list walks 13,049 cubes, CP2K 13,049.5.  The twin merge was a misreading: CP2K's symmetric neighbour list stores each DISTINCT atom pair once (our a ≤ b enumeration already does) and keeps every image of a self pair, so the 15,280 → 13,050 gap was the screen (EPS_PGF_ORB primitive radii), not twins · close with the row above · same files.

## ✅ A size-adjusted partition's periodic image gather: the tight bound landed, and the cost is real (lane B, 2026-12-09; OpenWork §4)

The lever the row named (bound P_b by its product over the few nearest images) landed as a3e0bf80e: the P-set is admitted on exact factors against the 4 nearest gathered images, by the excluded sum, a rigorous bound.  The partition table (`Records/PartitionTable.md` §5) then measured the cost under it on the NaF cell: mesh-build time per point is ×9 plain for Bragg-Slater (2.09 vs 0.23 ms) and ×4 for Treutler-Ahlrichs, so the growth is real, not the loose bound (s decays slowly where dν/dμ = 1 + 2a ≈ 0).  Remainder kept in OpenWork: the `PartitionPeriodicCost` warning still quotes ×27 images.

**The row as it stood:**
· **A size-adjusted partition widens the periodic image gather ×9-27: its admission bound holds ONE factor per image** (lane B 2026-12-08, partition classes).  On a Na/F cell (~6 bohr edges, order 3, eps 1e-6): 732 images per point unshifted, 6,887 Treutler-Ahlrichs, 19,575 Becke's Bragg-Slater (a_NaF clamps at −½); Laqua's normalisation alone changes nothing.  The P-set bound P_b <= s(ν_b,near) uses the pair with the nearest image (exact for its shift), but the unseen-image and tail bounds take the worst |a| over every pair.  Today this is a WARN row (policy PartitionPeriodicCost).  Lever: bound P_b by its product over the few nearest images (still rigorous: every factor <= 1), so the P-set stops where the partition does · `src/Mesh/BeckePartition.C` (GatherBeckeImages)

### ✅ A GGA on the uniform XC raster (closed 2026-12-09, lane S `lane-s-rastergga`)

| **A GGA on the UNIFORM XC raster is refused: a LIBRARY HOLE, not a policy** (lane S 2026-12-08, found by the cp2kCompat matching: cp2kCompat vetoes the Becke mesh, CP2K runs its GGA on the plane-wave grid, and `SolidSetup.C` refuses PBE on a uniform mesh, "GGA stage 4") | the raster XC route's `DensitySampler` gives ρ at the raster points but no ∇ρ, and the raster XC term has no ∂E/∂∇ρ back-transform, so every GGA × uniform-raster combination is a hole in the product space (CLAUDE.md framework-vs-efficiency: the library must work for any combination; which is slow is policy).  Today a cp2kCompat GGA run must STATE policy.beckeXC on, so its XC is not CP2K's | build the raster GGA: ∇ρ on L0 by iGρ(G) (exact on the raster, the plane-wave codes' route), v_xc = ∂f/∂ρ − ∇·(2 ∂f/∂σ ∇ρ) back in G-space (CP2K `xc_vxc_pw_create`); then lift the refusal.  GATES: the existing GGA FD gates on the raster route, and NaF Γ PBE cp2kCompat against CP2K's uniform-grid PBE to µHa · `src/Calculation/Imp/SolidSetup.C` (the GGARoute refusal), `src/ChargeDensity/DensitySampler.C`, `src/Hamiltonian` raster XC term **THEN (user 2026-12-09, "yes I think that will be useful.  Presumably we need 'GGA on the uniform grid is a missing library feature' first."):** a like-for-like LiCoO₂ PBE comparison against CP2K on a cloud-box day: the same deck (k222, CP2K's cutoffs/ladder, cp2kCompat, uniform-grid GGA), both codes serial, whole-run wall plus a setup / per-iteration split at the same iteration count; CP2K's banked run is `~/Code/cp2k-runs/LiCoO2/licoo2_U0_k222_prod` (14 steps, 865 s wall loaded / 397 s user, `init_scf_run` 28 s). Owner: lane S, after L1c. |

CLOSED: R1+R2 (66df51493 on the rebase) and R3 (268279f05).  `BasisSet::G_RasterSpectralDerivative` (the spectral gradient / divergence, Nyquist bins zeroed, exact adjoints), `ChargeDensity::PairGradientSampler` (grad rho = spectral gradient of the collocated rho; the GGA gather = the pair gather of v − ∇·w; force = the LDA pullback at v − ∇·w; stress adds the strained operator −Σ_σ ∫ ∂_aρ_σ w_σ,b), `SolidSetup` GGARoute admits the stated uniform mesh.  Gates: UTHamiltonian `GGARaster.*`, UTCalculation `GGARoute.*`, `HamiltonianForces...Si_k311_Raster_Long` (forces 1e-8, stress 2e-7 vs a Richardson FD), ITMain `GPW_NaF.Γ_Uni_PBE_CP2K` (PBE − LDA vs CP2K 1.7 μHa at 800 Ry; the record in `CP2Kresults.md`).

### ✅ GTH-PADE NaF offset (closed 2026-12-09, lane S `lane-s-padenaf`)

| **GTH-PADE NaF offset: qchem sits ~470 μHa ABOVE CP2K on the GTH-PADE PPs, ~25 μHa on the GTH-PBE PPs** (lane S 2026-12-09, found by the raster-GGA LDA pair) | NaF Γ VALENCE-LOWQ-SR at 400 Ry, tight CP2K eps: LDA +467, PADE +469 μHa on GTH-PADE q1/q7; LDA on GTH-PBE q1/q7 +25 μHa.  The offset follows the PP set, not the functional or the XC route; the 2026-07-23 record had LDA on GTH-PADE at 0.10 mHa | compare our `gth-lda-valence` Na q1 / F q7 parameters with CP2K's `GTH-PADE-q1/q7` entries line by line (rloc, C_i, h_ij, the nonlocal projector count); then a fixed-D Een split between the two codes · `Records/CP2Kresults.md` "the RASTER GGA" |

CLOSED: not a qchem defect, the ORACLE ran another model.  The CP2K transcription `Na VALENCE-LOWQ-SR` (`IntegrationTests/CP2K/VALENCE-LOWQ-BASIS`,
copied into `~/Code/cp2k-runs/NaF/`) kept the diffuse exponents `valence_lowq_sr.bsd` had before the user's hand tune 7ae20fc88 (2026-07-31:
s 0.0857 → 0.15, p 0.05 → 0.09).  The 2026-07-23 record row (0.10 mHa) predates the tune, which is why the gap looked new.
- PP data checked first: our `gth-lda-valence` Na q1 / F q7 = CP2K's `GTH-PADE-q1/q7` digit for digit; our E_alphaZ = the analytic Σ α_I N/Ω
  (−0.40918 PADE, −0.70702 PBE); the CP2K task list moves qchem by 1 μHa.
- Localised by swaps at 400 Ry, LDA, in both codes (the record has the table): the gap followed Na's PP (Na PADE + F PBE +457, Na PBE + F PADE
  +39 μHa), then Na's LOCAL part (+486 vs −63), but no single parameter (C1 = 0: +575 at PADE's r_loc, +564 at PBE's).  It grew with the
  density on Na, i.e. with what the mismatched diffuse Na functions carry.
- On the `.bsd`'s exponents (CP2K `naf_sr0731_*`): LDA/GTH-PADE −24.4317373 vs ours −24.4317405 (−3.1 μHa), PADE/GTH-PADE −3.1 μHa,
  LDA/GTH-PBE −0.8 μHa.
- THE GATE THAT NOW CATCHES IT: `scripts/audit-cp2k-bases` (ctest `CP2KBasisAudit`, short tier, 0.05 s) holds every vendored CP2K basis entry
  to the `.bsd` it is named after (830906efd).  It found Mn SR and O SR on their pre-2026-08-06 windows too: all three now transcribe the
  current `.bsd`, and the two VB decks name the new `Mn VALENCE-LOWQ-VB` (the 7s+8d window they always ran).
- Consumer re-judged: `GPW_NaF.Γ_Uni_PBE_CP2K` takes CP2K's constants on the right basis (9dcc0cf56): PBE − LDA 1.7 → 5.4 μHa, inside 1e-5.
  The Becke PBE gates run SR2, whose entry always matched (unaffected).
- REMAINDER (§3E row "cp2kCompat at 800 Ry"): with the basis right, our cp2kCompat run at 800 Ry sits ~100 μHa below CP2K, and 86 μHa below
  our own ε-converged energy, which agrees with CP2K's converged one to 22 μHa.
### ✅ Two runs of the same name in the same second overwrote each other in the global report (closed 2026-12-10, lane B `lane-b-1e`)

| [G5] **Two runs of the same name in the same second overwrite each other in the global report** (lane G 2026-12-09, found while building crystal orbitals) | `report::End` files `g_global[ctx.key]` (`src/Common/Imp/Reporting.C:187`) with a key of name@startTime at ONE-SECOND resolution, so a second run of the same name started in the same second replaces the first: three GUI band-density queries collapsed into one record.  A run report silently lost is a missing fact, not a cosmetic one | make the key unique (an atomic monotonic run counter, the one acceptable mutable static, or sub-second time plus a counter), keep the human-readable stamp as a field; gate: two same-name runs in one second both survive in `GlobalReport()` · `src/Common/Reporting.C` |

CLOSED: `report::Begin` now keys a run `<name>@<startTime>#<seq>`, where `seq` comes from `g_runSeq`, an atomic monotonic counter per
process (the one acceptable kind of mutable static; its justification is at its declaration in `src/Common/Imp/Reporting.C`).  `seq` is
zero-padded to six digits, so keys that share a stamp also sort in begin order as strings.  The readable stamp stays in the key and is
also filed at the run's own root as `filed` {name, startTime, seq}, so a copy of the document (rundeck's `results.report`) keeps it
without the key.  The counter is never reset: `ClearGlobal` empties the sink, and keys stay unique across clears (the GUI merges
`self._prior | report()` across `clear_report`, so a reused key there would also have replaced a prior record).

Readers checked: every C++ reader of `GlobalReport()` keys matches the prefix `<name>@` and takes the last match (unchanged by the
suffix), except `src/Common/tests/Reporting.C`, whose exact keys now go through a `Filed(name@stamp)` helper.  `pybind/qchem_bridge.cpp`
(`qcb_contractions_query`) takes the newest key by string comparison: still right thanks to the padding, but its comment "a repeat
within one second reuses the key" is now stale -- FLAGGED for the binding owner (pybind/ is not lib-side).  qchem-GUI
`qviz/policyinfo.py` takes the run name with `key.rsplit("@", 1)[0]`: unchanged.  Gate: `Reporting.TwoRunsOfOneNameInOneSecondBothSurvive`
(three `Run("bandDensity")` brackets in a row, plus two `Begin("same", "t9")` with an identical stamp: all five kept, in order).


### ✅ cp2kCompat at 800 Ry (closed 2026-12-10, lane S, lane-s-parityball f6229c4b8)
Row (as it stood):

| **cp2kCompat at 800 Ry sits ~90 μHa BELOW our own converged energy on NaF SR, while each code's converged answer agrees** (lane S 2026-12-09, found closing the GTH-PADE offset) | NaF Γ VALENCE-LOWQ-SR, LDA on GTH-PBE: CP2K (tight eps, XC_DERIV PW) 400 / 800 / 1600 Ry = −24.3384671 / −24.3383837 / −24.3383769 (converged by 800); ours on the default deck (ε 1e-5, pilot settled 2e-5) −24.3383989, 22 μHa from CP2K converged; ours with `policy.cp2kCompat` on CP2K's own multigrid (60³ at 800 Ry, the same levels) −24.3384679 at 400 Ry (CP2K −0.8 μHa) but −24.3384845 at 800 Ry (−101 μHa; PBE −95, GTH-PADE LDA −158).  So parity holds at 400 Ry and breaks at 800: our parity run moves AWAY from the converged value as the grid refines.  Suspect: what cp2kCompat does NOT follow from CUTOFF -- the uniform XC mesh stayed at eCut 90.47 Ha at both cutoffs (CP2K evaluates XC on its finest grid), the V_loc long custom ball (640 Ha) | per-term energies of our two cp2kCompat runs (400, 800 Ry) against CP2K's Core-H / Hartree / XC split, then state the XC mesh at the finest grid and re-run · `Records/CP2Kresults.md` "the RASTER GGA"; logs `~/Code/qchem6-runs/NaF/lane-s-padenaf/` |
Verdict.  Not the XC mesh (parity's XC runs on L0's raster, 60^3 at 800 Ry = CP2K's grid 1; the "eCut 90 Ha" line names a mesh the raster route never builds, filed), not the task list (<1 uHa), not CP2K's eps (EPS_PGF_ORB 1e-5 / EPS_RHO 1e-10 move CP2K 6 uHa), not relCutoff routing (ours 30/60/120/400 Ha and CP2K REL_CUTOFF 60/240 Ry identical), not the parity-off policies (dmLowRank, streamFold, mixRhoM, dAwareScreen, imposeSymmetry: bit-identical).  The default deck with only densityEcut 400 stated agreed with CP2K to 0.02 uHa: it adds an 80^3 completion rung at 800 Ha.  A stated mgridEcuts list drops that rung (RasterLadder PlanLevels' grid-matching override), so F's alpha 40 pair sat on L0's cutoff sphere (|G| 28.3 against 33.2 needed, tail 4.5e-5, ballJudged false; no pilot at eps 0), and CP2K's grid keeps the whole cube ("spherical cutoff: NO").  Parity at 1600 Ry (sphere holds the pair) -4 uHa.  The 400 Ry "parity" was a cancellation: our fixed-D raster error there -86 uHa, CP2K's 400 Ry value -84 below its converged one.  Fix (user 2026-12-10, "When CP2K-compat==true then we have to be compatible"): cube levels under cp2kCompat, imposed symmetry with it refused, policy LevelGSet; UT gate = the level's grid Hartree of a p = 80 Gaussian against its analytic folded prediction to roundoff (sphere -5.43 mHa from the series, cube -37 uHa).  NaF LDA/GTH-PADE: 800 Ry -24.4316583 (CP2K -24.4316531, -5.2 uHa), 400 Ry -24.4317365 (CP2K -24.4317373, +0.8).  The common ~5 uHa at 800/1600 Ry is not the G set (the sphere at 1600 shows it too).  Runs: `~/Code/qchem6-runs/NaF/lane-s-padenaf/` (audit_*, flip_*, rc*, parity_c1600, cube_c*), `~/Code/cp2k-runs/NaF/naf_sr0731_lda_c{400,800}*`.  (Scratch decks deleted 2026-12-10, user OK; numbers above are the record.)

## Linear response under Methfessel-Paxton or cold smearing (closed 2026-12-10, lane H, lane-h-mpmvlr e55a1ad1f)

| **Linear response under Methfessel-Paxton or cold smearing is REFUSED** (lane H 2026-12-10, the remainder of (B)) | The response's intraband q = 0 weight is f′(ε) at each level; `OccupancyRule::ResponseWeight(en, fn, em, fm)` carries occupations only, from which Fermi-Dirac's f′ = −f(1−f)/kT follows but MP's and cold smearing's need ε − μ.  The deck refuses an MP / cold final stage for a response action (names `scf.smearing`), and `SmearedOccupancy::ResponseWeight` throws on the degenerate limit if reached | carry μ (or y) on the response face: `ReferenceBlock` holds the block's μ, `ResponseWeight` takes it, `Smearing::Delta` answers; gate on the Si / Ring response tests at MV · `src/Response/Imp/Reference.C` |

**Closed**: `ReferenceBlock` carries the block's μ (from `Orbitals::GetChemicalPotential`), `OccupancyRule::ResponseWeight` takes it; FD keeps its f-based limit bit for bit, MP / cold evaluate −δ̃((ε−μ)/σ)/σ.  No tier-1 hub touched.  Gates: `ResponseRing.MetalChi0UnderEverySmearingMatchesBruteForceRing` (exact oracle, 1e-7), `ResponsePolarizability.GPW_Si_Smear_Chi_eqFiniteDifferenceCDFT_EveryFlavour_Long` (χ LR vs FD of re-converged ±α: FD 2.3e-6, cold 6.2e-6, MP1 1.1e-5 relative).
### ✅ A raster-route run reports an XC mesh it never builds (closed 2026-12-10, lane S `lane-s-xcmeshreport`)
Row (as it stood):

| **A raster-route run reports an XC mesh it never builds** (lane S 2026-12-10) | With the Becke mesh vetoed (policy.cp2kCompat / beckeXC false) `ResolveQuadratureMesh` sizes a uniform mesh from the basis and files `SolidQuadratureMeshVetoed: the uniform XC mesh (eCut 90.47 Ha)`, and the grids line repeats `mesh=Uniform (eCut=90.4705 Ha)`; on the plane-wave fit the XC runs on L0's raster (`buildsQuadrature` false in `Hamiltonians.C`), so that eCut names nothing the run used.  It sent the 3E hunt after a 90 Ha XC grid first | report the XC quadrature the route USES (L0's raster: its N and x) and say that no uniform mesh is built; the sized mesh belongs to the delta route that builds it · `src/Calculation/Imp/XCRoutePolicy.C`, `src/Hamiltonian/Internal/Imp/Hamiltonians.C` |

Verdict: `policy::UniformXCRouteName` is the one wording (rows and banner); `SolidSetup::xcMeshBuilt` is false on a uniform route with the plane-wave fit, so the banner names the L0 raster and `SizeOnRasters` counts no mesh points (the raster is already in rasterPoints).  Gate: UTCalculation `QuadratureMeshSelector.TheVetoedRouteNamesTheMeshOnlyWhenItIsBuilt`.  The restart key (`RecordState`) keeps the eCut string, so saved states still match.  Remainder: OpenWork 3G "A stated uniform XC eCut on the plane-wave fit is honoured by nothing".

### ✅ The molecular spherical 3-centre integrals per element (closed 2026-12-10, lane S `lane-s-3c-hoist`)
Row (as it stood):

· **The molecular SPHERICAL 3-centre integrals are evaluated per spherical ELEMENT (L2 of lane S's 3C census, 2026-12-09)**.  `M_DFT.TeF6_PP_Spherical_Converges_Long` (DZVP-MOLOPT-SR spherical, LDA; wall 57 s, setup 40 s): 58 % of the run is `PG_Spherical_MnD::RepulsionThreeC` building the run's OWN A1 Dunlap ⟨ab|c⟩ tensor (first built inside `MoleculeCalculation::CheckCoulombFit`, which refreshes the run's Hamiltonian; the check's own extra is only the δ reference -- not a wasted fit), and 31 % the per-element spherical local-PP `Overlap3C`.  The spherical evaluator sums every Cartesian monomial triple per spherical element per call, so each primitive triple is recomputed many times, and ~30 % of self time is store traffic (mutex 17 %, `PrimitiveStore::KeyOf` 5 %, Cache2 3.5 %); it never uses the Cartesian group / set blocks.  Next: route the spherical 3C through the Cartesian group / set blocks plus one c2s transform per block (lane S L2, after L1), TeF₆ setup before / after, elements to roundoff · `PG_Spherical_MnD/Evaluator.C` `ThreeCSum`, `MoleculeCalculation.C` `CheckCoulombFit`.

Verdict.  The row was stale by 2026-12-10: L2 (ddf0431bf, 2026-12-09) had routed the spherical 3C through the Cartesian group / set
blocks with one solid-harmonic transform.  TODAY'S PROFILE (serial, perf 499 Hz, `~/Code/qchem6-runs/TeF6/lane-s-3c/base.perf.data`):
wall 23.1 s; the spherical local-PP Overlap3C 0.7 % (`Overlap3CSetBlock`, was 31 %); no mutex / store / KeyOf traffic.  What remained
was the Dunlap tensor, built ONCE (one contiguous ~10 s block of samples; the pilot's later bursts ~2 s), all of it in the facade's
unbucketed "molecule graph build (residue)" 10.3 s, as McMurchie-Davidson self time: PairRepulsion3C 21.4 %, Hermite1 9.0 %,
Triangle3D 9.0 %, Hermite2 / RNLM / HermiteCoulomb ~4 %.  L3 (284fa0606): `Repulsion3CGroupBlock` redid the c-side contraction
V_c(nlm) = sum Hc R for every (pa, pb); it now runs once per (primitive triple, pc) and the pair side reads it (`Repulsion3CContractR`,
`Repulsion3CFactor`, `PairRepulsion3CDot`; `PairRepulsion3C` is their allocation-free composition, so the per-element kernel and the
Enzyme twin are unchanged).  Same summands, same order: the same bits (UTGaussian_BS `M_ThreeCBlocks` TeF on its basis, and Be-O
dzvp_test with f in a, b and c, 35937 entries, 0 differ).  Measured serially, no perf: 24.5 → 15.9 s; the tensor (bucket "setup:
Dunlap <ab|c> Coulomb-fit tensor (group blocks)") 3.2 s; the residue 11.66 → 0.92 s; Etot -153.4149661057 and every printed term
identical.  TeF6 is no longer 3C-bound: XC-mesh Phi tables 2.6 s, mesh builds 2.0 s, XC quadrature 1.9 s lead.  Remainder: §4 "A
MOLECULE run spends 4.5 % of its samples in the lattice fold's hash lookup".

### ✅ A MOLECULE run spent 4.5 % of its samples in the point index's hash lookup (closed 2026-12-10, lane S `lane-s-foldfind`)
Row (as it stood):

· **A MOLECULE run spends 4.5 % of its samples in the lattice fold's hash lookup** (lane S 2026-12-10, the TeF6 3C profile; controller-filed).  `M_DFT.TeF6_PP_Spherical_Converges_Long` (serial, perf 499 Hz, 23.1 s before L3): `Symmetry::Lattice_3D::PointIndex::Find` 4.55 % self plus ~1 % in its `unordered_map` nodes -- in a molecule, where no lattice exists; probably the XC mesh's invariant-point fold (the octahedral TeF6 mesh is built 5 times: "setup: molecular XC mesh build" x5, 1.98 s).  After L3 (15.9 s) the share is ~6.5 %.  Next: attribute the calls (perf -g with the mesh-build bucket), then a sorted / spatial index or one fold per mesh build · profile `~/Code/qchem6-runs/TeF6/lane-s-3c/base.perf.data`

Verdict.  Attributed with perf -g (TeF6 serial, 499 Hz, 8037 samples): 8.6 % of the run in `PointIndex` (Find 7.2 % self, hash nodes 1.4 %), 94 % of it under `MeshMaker::Make`, i.e. the molecular mesh's invariance check (`MeshFactory.C`, every point under every op: 5 builds, 241k points x 8 ops, ~1.9M queries at ~0.75 us).  Not a fold and not a lattice: the index is the fold's matcher, reused by the mesh.  The cost was the storage: an `unordered_map<Key, vector<long>>`, a node and a heap block per point (each point its own bucket at the mesh's match tolerance), two cache misses per query.  Fix (06eecba5b): the buckets are runs of one array sorted by key and then index (points copied in that order), found through an open-addressing slot table (load <= 1/2, linear probe); the same nearest-within-tol rule and the same lowest-index tie, so every caller gets the same answer.  Measured (box at load 16, so judged by share, not wall): the index 8.6 % -> 2.3 % of samples; the mesh-build bucket 3.33 s of 23.6 s (14 %) -> 0.44 s of 8.7 s (5 %); Etot -153.4149661057 bit-identical.  Gates: the 99 Fold / PointIndex / invariant-mesh tests.  Not done: the periodic `TorusIndex` (Imp/Fold.C) keeps the same `unordered_map` of vectors; it was not in this profile.  Found alongside: the pilot rebuilds the same mesh (new §4 row).  Runs: `~/Code/qchem6-runs/TeF6/lane-s-foldfind/` (base/new perf data and outputs).

## ✅ The raster cap and V_long's static pair levels move onto the absolute pair bound (lane A, 2026-12-11, lane-a-pairrouting fee5338df + 9c4bc67dd)

Row (as it stood):

| **The raster cap and V_long's static pair levels still use the RELATIVE pair rule** (lane A, 2026-11-24; an efficiency lever) | `PairCap` (the ladder's raster sizing) and `StaticFieldPairLevels` keep s·ecut₀·p/2α_max: conservative (over-provisioned rasters, more coarse levels than the absolute routing fills), so no number is wrong.  Under the absolute bound the coarse levels below 2 p_min ln(1/ε) receive no pairs | measure what the absolute bound saves in the raster sizes and the level count (NaF k222, TiO2, MnO), then move both onto `PairRoutingEcut` with a pin-10 check · `RasterLadder.C`, `PG_Cart_MnD/Evaluator.C` |

Verdict.  MEASURED FIRST (`~/Code/qchem6-runs/anchors/lane-a-pairrouting/`): the row's premise ("conservative, so no number is wrong") was half
right.  The CAP and the level count are accuracy-neutral (with the static floor reverted, Si / NaF / beta-MnO2 read the old energies to the
last digit); the STATIC FLOOR was not conservative but LEAN: against the tight independent route (vlocEps + pairRoutingEps 1e-12, on which
old and new code agree to < 1e-9) the old floor left Si k222 738 nHa off, NaF k222 2.26 uHa, beta-MnO2 r015 28.7 uHa, Si Gamma on the
deck defaults 13.8 uHa, MnO k222 uniform 12.9 uHa; the new code reads 17 nHa, 10 nHa, 0.15 uHa, 9 nHa, 3.97 uHa (the last is that deck's
no-target vlocEps 1e-5).  One LOSS: beta-MnO2 dD on x-0 (minimum) rasters at a stated vlocEps 1e-7, 2.2 -> 15.9 uHa (vlocEps 1e-12 alone:
0.68 uHa) -- the floor lifts V_long pairs onto a level whose x-0 raster aliases them; accepted as that deck's raster choice (controller).
What landed: PairCap on the COARSE levels = ecut / (2 ln(1/eps)) (the reference level keeps the relative cap: it carries the uniform XC
feed and every stated x is measured against it); the ladder ends at PairRoutingEcut(2 alpha_min); the static route floors each pair at
PairRoutingEcut(p, pairRoutingEps).  Empty coarse levels go: Si 3 -> 2 levels, NaF 5 -> 3, r015 6 -> 3 (its 18 Ha raster N 32 -> 15);
serial wall Si 12.5 -> 10.9 s, NaF 38.6 -> 35.8 s, r015 224 -> 172 s.  Short tier: 160 movers vs land62, each family judged against the
route (Si +0.82, NaF +2.29, Al +1.94, O2 box -2.27 uHa, MnO uniform FixedD -8.97 uHa ... all toward it).  Instrument: `gpwprobe routing-audit`.
## ✅ The current SCF iterate's density cannot be sampled mid-run (closed 2026-12-10, lane G)

The row as it stood (user GUI pass, 2026-11-02): the user wants a 'grab 3D plot data' button during a run; the observer's IterationRow carries the energy breakdown but no density, and (restated 2026-11-19) since P5 (6169fbc03) every kind runs Setup → Prepare → Converge, so a handle exists mid-run; what is missing is the observer offering the iterate's density Next action then: the observer callback (compute thread, the same safe point as run control) offers the CURRENT iterate's density as a sampleable field; the binding samples it only on request (~2 s per grid); molecules and solids alike.  Design together with the §2 run-control row (same poll point) and the molecular Build row (Build→Run gives the handle) · lane G's note

Verdict.  BUILT 2026-11-10 by lane G and never closed: `MoleculeCalculation::MakeIterateDensity` / `MakeIterateSpinDensity` and the
`SolidCalculation` twins build the latest diagonalisation's rho / m (this iteration's OUTPUT density D_out = C f C†, before mixing), owned,
called from the row observer on the compute thread (gates `CalculationFacade.TheCurrentIteratesDensityIsSampledFromTheObserverAndEndsAsTheConvergedOne`,
`Deck.ACrystalsCurrentIterateIsSampledFromTheObserverAndEndsAsTheConvergedDensity`); the bridge's `qcb_iterate_density` /
`qcb_solid_field(iterate=1)`; the GUI's "⧉ Snapshot ρ" (qchem-GUI 038195e, crystals a3cc696) asks at the next row callback.
The REMAINDER, found 2026-12-10 when lane G began a second (run-control "Snapshot") route to the same thing and dropped it: the radial
atom had no iterate density, so the GUI refused its snapshot.  Closed the same day: `Calculation::MakeIterateDensity` (a
`ChargeDensity::ρ`) / `MakeIterateSpinDensity` (a `DifferentiableFunction<double>`) are PURE VIRTUALS on the base (controller, after the
user's 2026-12-10 "Calculation needs a pure virtual Density().  Then the compiler will police this for us."), `AtomCalculation` gained
its twin, the bridge's `Driven` reads the base face, and the GUI samples an atom live as a molecule.  Gate:
`FacadeMatrix.Cell/<Kind>_IterateDensityIsSampleable` (all three kinds: throws before iteration 1; from the observer at iteration 2,
N electrons and not yet the final rho; m = 0 unpolarized; after the run, the last attempt's density).

### ✅ A molecule's same-mesh references rebuilt the run's XC mesh and its Phi tables (closed 2026-12-11, lane S `lane-s-meshshare`)
Row (as it stood):

· **A molecule's mesh pilot rebuilds the SAME XC mesh and its Phi tables** (lane S 2026-12-10, measuring the row above).  `M_DFT.TeF6_PP_Spherical_Converges_Long`: the (50, 17) mesh, 34730 points, is built 3 times of 5 (setup, pilot, scf), each with its Phi tables ("setup: XC-mesh Phi tables" x5, 1.5-4.5 s on a loaded box, 17-19 % of the run) and its image check.  Next: confirm the three are the same MeshParams on the same geometry, then hand the built mesh (and its Phi tables) from the pilot's rung to the run instead of rebuilding · `src/Calculation` molecular setup, the mesh pilot

Verdict.  The three (50, 17) builds were not the pilot's: the run Hamiltonian built one, and `MoleculeCalculation::CheckCoulombFit` built the other two, at "seed" and at "converged".  Each check made a whole δ-route reference Hamiltonian on the run's own mesh, which rebuilt the mesh, its image check and every block's Phi table.  The pilot's two references, (50, 29) and (60, 17), are on other meshes and rightly build their own.  Fix (3d7e3ae5d): `Hamiltonian::MolecularXCShare`, the molecular twin of the solid's handed-in `XCQuadrature`.  It holds the quadrature and the δ fits on it.  A molecule's Phi tables live inside its δ fit (one per orbital block), so sharing the fit object shares them; the solid's `PhiTableStore` keys on lattice image sources, which a molecular block does not have.  `MolecularTermContext` stores its quadrature and δ fits in the share.  The first Hamiltonian handed the share fills it, and later ones read it.  The factory checks a filled share against its own geometry, recipe, ops and averaging (`RequireBuiltFrom`), and the context checks the orbital basis; any difference throws.  `MoleculeCalculation` makes a fresh share in every `BuildGraph` (so a raised pilot rung or a session step never reads the last mesh's) and hands it to the Coulomb-fit check and to `CoulombAudit`.  Measured, TeF6 serial at load 15 (so judged by build counts, not wall): the mesh x5 -> x3 (0.67 -> 0.33 s), the Phi tables x5 -> x3 (2.37 -> 1.10 s), the seed check 5.26 -> 2.87 s, the converged check 1.59 -> 0.80 s, wall 13.2 -> 8.1 s; J(A1 fit), J(delta) and Etot -153.4149661057 bit-identical.  Gates: `UTHamiltonian` XCQuadratureHandIn.AMolecularShareIsFilledOnceAndHandedIn (the same δ fit object on the second build) and ...AMolecularShareRefusesAnotherGeometryRecipeOrBasis.  What a check still costs is its own δ Hartree (the radial Poisson, ~0.5 s) and the refresh of the reference's other terms, which it does not read.  Runs: `~/Code/qchem6-runs/TeF6/lane-s-foldfind/` (`new_plain.out` before, `share_plain.out` after).
## ✅ Band dispersion for a multi-k crystal (closed 2026-12-11, lane G `lane-g-bands`)

The row as it stood:

| **Band dispersion for a multi-k crystal** (user 2026-11-12: "For multi k will eventually have to band dispersion diagram") | the levels ARE structure-neutral now (lane G: `Calculation::MakeLevels`, one `Level` {e, f, spin, k fractional, weight, label} built by the base from `StateBlocks`, one binding call `levels()` on both doors, gated by `FacadeMatrix.Cell/<Kind>_LevelsAnswerTheState`); the GUI's Levels tab and MO diagram show a crystal's Γ block and say "Γ only, of N k-points" | a band-dispersion plot along a k-path: eigenvalues OFF the SCF mesh need a non-self-consistent band pass on the converged density (a library call), then the GUI plots e(k) per band · `src/Calculation/SolidCalculation.C`, `pybind/` |

Verdict.  `SolidCalculation::MakeBands(BandPath, numBands)` gives e_n(k) along a path at the CONVERGED density, with no SCF (design note
laneG-band-dispersion-signature.md, the controller's approval with three changes, 2026-12-11).
- The route: a second Bloch basis over the path's points, from the run's own resolved GPW recipe (the new `GPWParams::kList` /
  `kListMesh`: an explicit k-list labelled exactly on one integer grid, star 1, never folded).  Then a Hamiltonian over it with the run's
  own settings, XC quadrature and current +U, refreshed at the converged density, and one generalized diagonalisation per k and spin on
  the run's LASolver.  The run's basis, Hamiltonian and SCF state are untouched.
- Edges per spin channel from the converged levels: gapped, VBM / CBM, and E_F (a gapped channel's VBM).  They are joint when
  solid.spinsShareFermi.
- A `BandPath` row under `policy`: points, k-blocks, predicted bytes and flops.  It WARNS past 400 points, never caps.
- Refusals, each by name: not converged; the plane-wave basis (Γ only); a malformed path (fewer than 2 corners, labels not one per
  corner, a corner that is not a fraction with a denominator up to 48 in [-1, 1]); exact exchange.  The exact-exchange refusal is a
  guard: SolidSetup refuses hybrids first.

The gates are identities at fixed D.  A path through the run's own k equals the run's own basis and Hamiltonian at the converged density
(the friend door `RunBasisBandsAtConvergedD`):
- `Bands.MeshPointsAreTheRunsBands_{UnPol,Pol,Pol_U}`: Si k222, 0.0 Ha, bit-identical (+U on site 0's p included);
- `GPW_MnO.Γ_Becke_U_Shub_Pol_Smear_Saved_BandsKeepTheRunsOccupations_Long`: the vendored U = 4 eV AFM-II state, up and down, 6.8e-14 Ha.
  The path Hamiltonian's +U projects the run's D, so its n is the run's converged one; no hub face was needed.

Against the REPORTED levels (the last Fock's, at the D_in the mixer handed it) the gate is 1e-6; measured 3.3e-11 Ha.  Beside these:
e(k) = e(-k) and a star partner, the ticks and arc length, an insulator's edges, and each refusal.

Binding: `qcb_solid_bands` and `SolidRun.bands(corners, labels, points_per_segment, num_bands)`.  The GUI (qchem-GUI): a "Bands" Output
tab, with presets for fcc / bcc / simple cubic / hexagonal (`qviz/bandpaths.py`, Setyawan–Curtarolo points converted with the cell's own
vectors), computed on the serial pool when asked.

Deviations from the approved signature, accepted by the controller 2026-12-11:
- the exact-exchange refusal is unreachable today;
- the roundoff gate is against the run's Hamiltonian at the converged D, not the reported levels;
- the up ≠ down gate is dropped until a cheap FM k-mesh case exists;
- ITMain has `src/` on its include path for `forward.H`.

Remainders: OpenWork §2 "Band paths from the space group" and "Bands: up ≠ down is ungated".


### ✅ `accuracy 0` with an AUTO density ball (closed 2026-12-11, lane B `lane-b-densityball` b48696bca)
Row (as it stood):

| [G2] **`accuracy 0` with an AUTO density ball takes the pilot's unjudged START: on Si SIPP_SR that is 4 Ha (N = 8), 2.6 mHa off CP2K** (lane B 2026-11-20, the Si relaxation gate) | `accuracy.eps = 0` means "stated grids, no pilot", but `densityEcut` < 0 (AUTO) then resolves to the ball's START, `cutoffFactor` × α_max = 2 × 2 = 4 Ha, which the pilot is there to judge (`RunOptions` `cutoffFactor`: "the auto ball's START: the pilot judges it after").  Nothing judges it at accuracy 0, and nothing warns.  MEASURED on Si k333 PADE at CP2K's minimum a 10.242904: E -7.852052 on the 4 Ha start vs -7.849320 at 20 or 60 Ha (both Becke (40, 29)) vs CP2K -7.8494545; the cell relaxation on the start ball stops at a 10.2324 (CP2K 10.2429).  The default pilot doubles the ball to 32 Ha (round 0 delivered 8.4e-3 Ha in Eee) and lands 3e-4 bohr / 1.8 μHa from CP2K.  Rutile's start (72 Ha, α_max 36) happened to be adequate.  A user who writes `accuracy 0` to skip the pilot's cost gets a silently unconverged raster | policy: at accuracy 0 with an AUTO ball either REFUSE (name the key to state: `solid.densityEcut`), or WARN with the ball's Ecut and a delivered estimate from one cheap tail probe; decide which with the user (priority 3: the burden in the code) · `src/Calculation/SolidSetup.C`, `IntegrationTests/GPW/Si.C` (`k333_RelaxesToCP2KsCell_Long`) |

Verdict.  User ruling 2026-12-10, on the option text "Refuse only when neither solid.densityEcut nor solid.cutoffFactor is stated.  A factor
is a stated, transferable choice; the user is not asked to compute an Ecut in Ha per material": "cutoffFactor counts (Recommended)" (it
replaced the same day's "Refuse, name the key (Recommended)" once seven panel decks were found at accuracy 0 on an auto ball).  Policy
`DensityBall` (`SolidOptions`, src/Calculation/Imp/SolidSetup.C) REFUSES a GPW run at accuracy 0 stating neither key, naming both; a stated
factor <= 0 is refused too.  `RunOptions::Solid::cutoffFactor` is now `std::optional` so "stated" is visible; `SolidOptions` fills
`kSolidDefaultCutoffFactor` (2.0; a KindDefaults row when the ball is auto) and every reader takes the resolved value; the deck writes the
key only when stated.  Every deck that ran on the auto start now states cutoffFactor 2.0, the value it resolved to (no number moves): five
panel decks (MnO2_U0_ExactResume, U1_Kerker, U1_KerkerPulay, U2_Kerker, dD_StatedX4), Li x3, the Na2 uniform arm, the MnO site-partition
deck.  The exact restore of MnO2_U0_ExactResume accepts the stated key (its fixed-D twin unchanged, E1 -93.3833860431).  Gate
`SolidSetup.AnUnstatedDensityBallAtAccuracyZeroIsRefusedNamingBothKeys`.  Short 2269/2269, 0 movers vs land62.  Si's 2.6 mHa case stated
neither key, so it is refused, as ruled.

### ✅ The tight Becke P-set admission at eps 1e-6 made a rougher partition (closed 2026-12-11, lane B; landed as land61 eb3c5c154)
Row (as it stood):

| **The tight Becke P-set admission at eps 1e-6 made a rougher partition: fixed-D anchors on periodic Becke meshes moved 1e-7 .. 1.6e-5; the periodic tier went red, short and long stayed green** (lane B, 2026-12-10, found by the cloud box's first periodic run since day-20 at land58 6b516cabf; TIER ESCAPE) | WHAT: `GPW_NiO.k222_Pol_Smear_Saved_FixedDHoldsItsAnchor_Long` (E1 -1.61e-7), its panel twin (same), `GPW_MnO2.Γ_U_Shub_Pol_Smear_Saved_FixedDHoldsItsAnchor_Long` (E1 -4.94e-7, FD1 -0.55%).  BISECT (35 first-parent landings, the NiO gate at 6 threads, bit-identical to the cloud box): land46 a7425f366, its a3e0bf80e (the P-set admitted largest bound first until the bounds left out sum below eps).  CAUSE (isolated on three vendored decks at a fixed D against beckeEps 1e-9, where both admissions agree to <= 1.9e-8): not the tail drop (reverting it moved nothing), not the dropped weight (admitting the point's own centre moved nothing); the admission bounds the dropped denominator ABSOLUTELY, so the weights jump at member switches by up to ~eps / Sum P, and a coarse mesh integrates that rougher partition poorly.  At eps 1e-6: NiO -1.39e-7, beta-MnO2 r015 -5.28e-7, beta-MnO2 dense-d +1.6e-5 (3x outside its run's eps x atoms); the old per-member admission (~70 members per point) under-spent eps (+2.2e-8, -3.5e-8, -1.6e-6).  Admitting MORE at the same series stop made it worse (dense-d +2.4e-5).  FIX (user 2026-12-10, "Tight admission, beckeEps 1e-7"): default `MeshParams::beckeEps` 1e-7 (+4.2e-9, -3.9e-8, -5.6e-7 from eps -> 0; Becke build x1.4-2, +1-2 s at 6 threads); its record states the rigorous bound apart from the measured default; the gates re-pinned against eps -> 0 (pin 10); the O2Box pilot counts back to 4 / 6.  WHY SHORT MISSED IT: (1) the short twin of the NiO / MnO2 fixed-D gates, `GPW_MnO.k222_Uni_..._FixedDHoldsItsAnchor`, is a UNIFORM mesh, so a Becke partition change cannot reach it; (2) the short Becke anchors DID move (cloud anchordiff: NaF Γ_Imp -1.29e-7, Si k222s Becke +9.0e-7, Si Γ Becke -1.1e-7, ~20 more) but gate at 1e-2 (`GPW_NaF.Γ_Imp_Anchor`) or on an identity between two routes on one mesh; (3) the periodic tier had not run since day-20, and land46's own re-judges (H2OBox -1.42e-7, O2Box pilot counts) judged each mover alone, not the partition against eps -> 0 on a hard case.  SHORT GATE NOW: `GPW_MnO2.Γ_Becke_U_Shub_Pol_Smear_Saved_FixedDHoldsItsAnchor` (the vendored dense-d state on the default Becke mesh, E1 pinned 1e-8, FD1 1e-3 relative, ~50 s; +1.6e-5 red on land46's default).  THE FIX'S OWN ESCAPE (land61 held on it): `GPW_H2OBox.Γ_Becke_PrimitivePairsTakeTheirOwnLevel_Long` moved +1.40e-7 in the PLAIN long tier, which the lane's panel\|periodic run did not cover; re-judged against eps -> 0 (1e-9 -17.1821785998; the default 1e-7 -17.1821786030, -3.2e-9; 1e-6 -1.43e-7) and re-pinned.  No new SHORT gate: the default change was already visible in short (the dD gate above, the O2Box counts), so this was one more mover of a change short saw, and the miss is the lane's -- a grid-default change runs the plain long tier too, not only panel\|periodic.  The 1e-8 gate is sized to roundoff for what it is, a did-it-move anchor of a stated recipe (its routing claim rides the census asserts and the short fixed-D twin `M_PrimitiveLevels`); beckeEps is that recipe's one grid knob left to the default. | NEXT: land lane-b-eps (short + panel\|periodic + plain long).  OPEN: a RELATIVE admission (left-out sum < eps x Sum P) would bound each weight in the right currency at any eps; unmeasured.  Logs: `~/Code/qchem6-runs/laneB-bisect/` (steps.txt, judge/), `~/Code/qchem6-runs/laneB-eps/` |

Verdict.  Landed as land61 (the default beckeEps 1e-6 -> 1e-7, user 2026-12-10 "Tight admission, beckeEps 1e-7"; the H2OBox long-tier
re-pin 3f35821ac).  The row's OPEN item, a RELATIVE admission (left-out sum < eps x P_near, P_near the nearest gathered image's exact cell
function), was MEASURED NULL (lane B 2026-12-10, `~/Code/qchem6-runs/laneB-reladmit/`): the same E1 errors to 1-5 % at every eps on NiO,
MnO2 r015 and dense-d, the Becke build 1.2-1.9x slower; not landed (patch kept there).  The eps split (2026-12-11) then named why: the error
is the points the admission and the tail drop DROP, not the kept weights' denominators; its own row is OpenWork §3 "The periodic Becke
partition's eps is an absolute cut on a PARTITION weight".  `~/Code/qchem6-runs/laneB-bisect/` was deleted 2026-12-10 (user: "Bisect
only"); its judge decks are regenerated in `~/Code/qchem6-runs/laneB-reladmit/judge/` (eps -> 0 reproduced to <= 3e-10).
## ✅ Atomic orbitals in the GUI's 3D view: an honest atomic op(r) (closed 2026-12-11, lane G `lane-g-bands`)

The row as it stood:

| **Atomic orbitals in the GUI's 3D view: an honest atomic `op(r)`** (user 2026-11-14: *"I was hoping we see something interesting for atoms like B homo lumo spin demsity in 3D gui panel. Homo lumo would be fed by op(r) as for mol. Solids. Is that still possible."* -- then *"Yes please relay."* on this plan) | an atom block stores one RADIAL χ_i(r) per l (the m count lives in the occupation), and its 3-D face `op(r)` returns χ_i(\|r\|) with the irrep's Y_lm omitted (the R1.0 fake, `src/BasisSet/Radial/IrrepBasisSet.C`).  Since V-XC-ONE-TERM step 5 (lane S, 2026-11-14) the atom SCF no longer asks that face: its δ fit reads the radial face (`Radial::BasisSet_HF::CreateVxcFitBasisSet`).  So the 3-D face is display-only and free to become honest | REPLACE the fake (do not drop it): `op(r)` returns 2l+1 values per radial function, χ_i(r)·Y_lm(r̂) with real Y_lm, plus an honest gradient; DISPLAY ONLY (GUI orbitals per (i, m)), it never feeds D.  Lane G's part: the binding call on the atom facade and the GUI entries.  ⚠ Physics: the spherical atom's 2p¹ spin density is spherical in 3-D too (its open shell is averaged by construction); LOBED spin densities come from the molecular route (one B atom through `MoleculeCalculation`), which the GUI already offers · `doc/OOD-SOLID-Cleanup.md` R1.0 (step 2), `src/BasisSet/Radial/IrrepBasisSet.C` |

Verdict.  The orbital is built in the POLICY LAYER, not the basis.  The row's literal plan was to make the radial block's `op(r)`
return 2l+1 values per function.  That would break the atom's own 3-D rho(r): `IrrepCD_Core::operator()` is phi(r)^T D phi(r) on exactly
that face.  It would also break `Evaluatable_IBS`'s size == GetNumFunctions contract.  The controller agreed (2026-12-11, "the
policy-layer route is the right call").

`AtomCalculation::MakeOrbitalField(level, m)` returns a `DifferentiableFunction<double>` (display only):
- The value is sqrt(4 pi) phi(|r|) Y_lm(r-hat), with the real `Math::RealYlm`.  phi is the level's own orbital, borrowed: an atom orbital
  already evaluates its radial factor alone.  The sqrt(4 pi) is there because `Radial::Norm` normalises 4 pi int chi^2 r^2 dr = 1.
- The analytic gradient is sqrt(4 pi)[grad phi Y + phi grad Y], via the solid harmonic `Math::YlmCartesian` (scaled to RealYlm at
  construction and checked).  At the nucleus a p level's limit is phi'(0) grad S, Richardson-extrapolated.

An open shell's blocks are split by m (O's 2p is 2p{-1}, 2p{0}, 2p{1}; complex-m in the HF's Wigner 3j).  So a level draws only its own
partners (`LevelPartners`).  The display reads a block's m as the REAL harmonic's index (m = 1 x-like, -1 y-like, 0 z-like): the radial
model's density is the sphere's average, so it cannot tell real from complex.

Refusals, by name: NoState; OutOfRange (level, |m| > l, l > 3); NoPartner; Spinor (an RKB atom).

Gates, `UTCalculation AtomOrbitals.*`:
- partners are orthonormal (O, to 2e-5, integrated to 40 bohr: the diffuse p virtuals hold 0.4 % past 20);
- THE DENSITY IDENTITY: rho(r) = sum_levels f <psi_m^2>_sphere(r), to 1e-10, for O unpolarized and B polarized;
- B's 2p is lobed;
- the gradient equals a Richardson central FD at three points and at the nucleus, to 1e-6;
- each refusal.

Binding: `qcb_atom_orbital` / `qcb_level_partners`, and `Calculator.atomic_orbital(index, m)` / `level_partners(index)`.  The GUI
(qchem-GUI) draws an atom level's own partner.  Physics caveat, from the row: the spherical atom's spin density stays spherical; lobed
spin densities come from the molecular route.

The fake radial `op(r)` stays: rho still reads it.  Its removal is R1.0 step 1 (`doc/OOD-SOLID-Cleanup.md`).

## ✅ GUI: browse and download a basis from the Basis Set Exchange -- its ECP remainder (closed 2026-12-11, lane G `lane-g-bands`)

The row as it stood:

| **GUI: browse and download a basis from the Basis Set Exchange** (user 2026-11-05) | BUILT by lane G 2026-11-10 (8ca925212: the Gaussian94 importer, `CalcOptions::basisFile`, the GUI picker); full row in `Records/OpenWork_History5.md` | REMAINDER: per-element ECP admission -- a set with ECPs only for elements the structure lacks (def2-SVP on water) is refused whole · `BasisSetData/`, qchem-GUI |

Verdict.  Admission is now per element.  `ImportGaussian94` reads each ECP section of the Exchange's gaussian94 text strictly (it is
untrusted): `<SYM> 0`, then `<SYM>-ECP <lmax> <ncore>`, then lmax + 1 potentials of (label, count, terms).  It LEAVES OUT the orbital block of
every element that has an ECP: a valence basis without its ECP is a wrong model, since its core electrons have nowhere to go.  The import:
- records those elements in `ImportedBasis::ecpOmitted` and a note;
- writes them on an `ECP-OMITTED <SYM> ...` preamble line, which `EcpOmittedElements` reads;
- fails, naming why, when every element has an ECP or a section is malformed.

The source's own comment lines can no longer state one of our preamble keys (KIND, ECP-OMITTED): they are set off with "# ".  Before this,
"! KIND ..." in a download became a KIND line.

The BasisCoverage refusal reads the line, so a run on a left-out element says WHY it is missing: its source pairs it with an
effective core potential, which the library cannot apply yet.

Gates:
- `Gaussian94Import.AnElementPairedWithAnECPIsLeftOutAndTheRestImports`, `ASetWhoseEveryElementHasAnECPImportsNothing` (malformed sections
  refused by name), `ASourceCommentCannotStateAPreambleKey`;
- `MoleculeSetup.ASetWithECPsForOtherElementsRunsWaterAndRefusesRbByItsECP`: water on a def2-SVP-shaped set is admitted and converges (HF);
  RbH is refused as BasisCoverage, naming the ECP.

GUI (qchem-GUI): the picker offers an ECP set, marked "ECP", instead of hiding it.  `bse.download` no longer refuses it; the sidecar carries
`ecp_omitted`.  After a download the dialog warns when THIS structure lost an element (`bse.missing_after_import`).

Remainder: an ECP route itself.

## ✅ Band paths from the space group (closed 2026-12-11, lane G `lane-g-bands`)

The row as it stood:

| **Band paths from the space group** (lane G 2026-12-11, band dispersion's remainder; controller-approved) | `SolidCalculation::MakeBands` takes stated corners; the GUI offers presets for fcc / bcc / simple cubic / hexagonal (`qviz/bandpaths.py`, Setyawan–Curtarolo points converted with the cell's own vectors) and none for any other cell (MnO's rhombohedral AFM-II, a slab) | derive the path from the detected space group and its Bravais lattice (Setyawan–Curtarolo's full table, or seek-path's), so every cell gets one; the jumps of a standard path (U\|K) need `BandPath` to carry disconnected segments · `qviz/bandpaths.py`, `src/Calculation/SolidCalculation.C` |

Verdict.  Every crystal gets the literature band path: Hinuma, Pizzi, Kumagai, Oba and Tanaka's HPKOT convention (Comp. Mat. Sci. 128, 140
(2017)), under its published labels.  The user ruled on 2026-12-11 ("A: link spglib (Recommended)"), and the design shape is also the user's:
- one abstract face, `CrystalIdentifier` (identify and standardize, plus `NiggliReduce`), returning our value types (`CrystalIdentity`: the
  operations always, the standard setting optional, `whyNoStandard` filled exactly when it is empty);
- spglib's adapter, `Imp/SpglibIdentifier.C`, the only file that includes spglib.h, freeing through unique_ptr;
- ours (DetectWithin) behind the same face;
- the HPKOT tables, seekpath's (MIT, attributed), ported verbatim and keyed on the identity alone.

The map to the run's cell is exact and rational: k = (Q^-1 P)^T k_p.  spglib's rotation and idealization drop out.

`SolidCalculation::MakeStandardBandPath` builds both identifiers with the run's symmetryTol.  Policy IdentifiersAgree: their operation SETS
must agree, or the path is refused by name.  It turns HPKOT's segments into a `BandPath` whose jumps are `breaks`.  `MakeBands` now:
- draws a jump as one tick "U|K" with no arc length across it;
- snaps a corner that is no small fraction (an irrational HPKOT point) to a 2^19 grid, the snap reported;
- labels blocks modulo G.

The spglib build and pin are in `doc/Records/SpglibBuild.md` (QCHEM_SPGLIB_PIN 2.8.0; configure's smoke check: diamond Si is 227).

Gates:
- `BandPathHPKOT.*`:
  - Si cF2 lands on the fcc preset's points;
  - rutile tP1 and hcp Mg hP2, in PERMUTED, non-diagonal input cells;
  - a triclinic cell gets a valid aP path;
  - our identifier has no standard setting, the tables refuse it by name, and the invariant throws.
- `SpglibCrossCheck`: the same operation SET from both identifiers on every shipped material.
- `Bands.SiliconsStandardPathIsHPKOTsWithItsJump`, `Bands.AnOffFractionCornerSnapsAndAnImageIsTheSameBlock`.
- The GUI end to end.

GUI (qchem-GUI): the Bands tab picks the standard path first and keeps the family presets beside it.

Remainder: OpenWork "Our own identifier: name the group and Niggli-reduce".

### ✅ The periodic profile's TorusIndex twin, and what the profile showed instead (closed 2026-12-11, lane S `lane-s-stabpart`)
Asked (controller 2026-12-11): give the periodic `TorusIndex` (Symmetry/Lattice_3D/Imp/Fold.C) the flat `PointIndex`'s storage "if it shows in a periodic profile".  Measured first, serial perf at 499 Hz: `GPW_NaF.Γ_Imp_Anchor` (49 s) and `GPW_MnO2.Γ_Becke_U_Shub_Pol_Smear_Saved_FixedDHoldsItsAnchor` (134 s), profiles in `~/Code/qchem6-runs/MnO/lane-s-torus/`.  `TorusIndex` Find + Scan + `FoldPointsPeriodic` = 1.3 % (NaF) and 0.2 % (MnO2): NOT done.  The profile's three real costs, done in its place (controller: "do (A), then (B), then (C)"):

(A) d6df6d94b.  The periodic Becke partition was computed at EVERY point of a representative site's site-adapted angular set: 63 % of the NaF run ("becke mesh build" x4, 29.5 s of 49 s; four distinct meshes, no rebuild).  V1.22 already partitioned once per ATOM orbit; now also once per STABILIZER orbit of directions (`qchem::StabilizerOrbitReps`, qchem.SymmetrizeMesh), the rest copying the representative's weight and keep decision; the molecular invariant build likewise.  NOT a roundoff refactor: beckeEps's image gather is not site-invariant, so per-point weights break the site symmetry by ~0.3 eps (gate `BeckeMesh.ThePartitionIsComputedOncePerStabilizerOrbitBecauseThePerPointWeightsDifferOnlyByTheScreen`: max|w - w_rep| 7.6e-10 / 7.9e-9 / 2.8e-8 on NaF Na / NaF F / beta-MnO2 Mn at eps 1e-7, 3.3e-11 / 6.0e-11 / 1.4e-11 at 1e-9 -- it follows eps); the copy makes them exactly invariant.  Movers (short sweep vs land62, 1e-10): 15, all imposed Becke runs, <= 3.1e-9 Ha, iterations unchanged; `GPW_MnO2...FixedDHoldsItsAnchor` E1 -1.28e-7 (gate 1e-8), re-judged by pin 10: at beckeEps 1e-9 the same D reads -93.4359562606 (lane B's -93.4359562600 before the change), so the limit did not move and the default sits 6.9e-7 from it (was 5.6e-7), inside eps x atoms = 6e-6; anchor restated with that record.  Serial: NaF 49 s -> 14 s, MnO2 gate 134 s -> 70 s.  `CloseKeepUnderStabilizer` (lane B 2026-12-08) has no production caller now (CleanCode row).

(B) 6baef8c5a.  libm tgamma + pow were 13 % of the MnO2 samples: `AbsMoment` (PG_Cart_MnD Evaluator) inside the lattice overlap's reach bisection, under the Hubbard_U Lowdin projector's `MakeAtomCentredOverlap` / `MakeSetOverlap`.  The |u|^k moments now come from their exact recurrence, once per bound.  Serial: "atom-centred overlap (+U projectors)" 15.95 -> 5.26 s, "atom-centred set overlap" 14.9 -> 4.15 s; E1 bit-identical.

(C) tabulate's width probe (a global locale swap, two `std::locale` constructions per call) ran on every console-table cell: 6.4 % of the NaF samples.  `MeasureDisplayWidth` (qchem.Strings) states the probe per cell, on for the UTF-8 cells only (an ASCII cell's byte count is its width): NaF's "report: console table render" 1.61 -> 0.35 s; golden traces (POSIX locale included) unchanged.  The race on the UTF-8 cells remains (CleanCode row).

Gates: short sweep 2269/2269 (+1, the per-orbit gate), 0 movers from (B) + (C) on top of (A); Release 0 warnings; RelChecked allTests rc 0.

### ✅ accuracy 0 molecule mesh: a STATED mesh died in the mesh pilot (closed 2026-12-11, lane B `lane-b-molacc0`, 78bbd0f49)
The row, verbatim:
| **A molecule deck with accuracy 0 and a STATED mesh dies in the mesh pilot: "ClimbBeckeLadder: the target must be > 0"** (lane B, 2026-12-08, the partition table's reference decks; pre-existing) | `MoleculeCalculation::Converge` runs `PilotMesh` whenever the mesh is not resolved; a stated mesh is "audited, never raised" (the console says so), but with eps = 0 the audit's target is 0 and `qcMesh::ClimbBeckeLadder` throws, after the SCF converged: the run is lost.  A solid at accuracy 0 runs no pilot (the stated-grid convention: "accuracy 0, so no pilot runs again", RestateKeys).  Fix: at eps = 0 the molecule's pilot does not run (a stated mesh at eps 0 is taken as it is), with a policy row saying so; gate: the H2O deck at accuracy 0 with a stated mesh converges.  Workaround today: a small accuracy (1e-7) | `src/Calculation/Imp/MoleculeCalculation.C` (Converge -> PilotMesh) · `src/Mesh/Imp/BeckeClimb.C` |

Verdict: accuracy 0 means on a molecule what it means on a solid -- the grids are stated and no pilot runs.  `MoleculeSetup` files a
`MolecularMeshAtAccuracy0` policy row ("accuracy 0: the stated mesh (nR, L) is taken as is, no pilot") and REFUSES an unstated mesh at
accuracy 0 before any work (the pilot is what sizes an unstated mesh, so it would be judged by nobody; the solid's DensityBall refusal is
the twin).  `MoleculeCalculation::Converge` pilots only when eps > 0; HF (no XC mesh) is untouched.  Gates
`MoleculeSetup.AtAccuracy0AStatedMeshIsTakenAsIsAndAnUnstatedOneIsRefused`, `MeshPilot.AtAccuracy0AStatedMeshRunsWithNoPilot`.
Short sweep 2305/2305 on 9bf511a0f; no molecule anchor moved.

### ✅ restart doors RunRefused: the restart and view doors carried a RunRasterMemory refusal as an EXCEPTION (closed 2026-12-11, lane B `lane-b-molacc0`, 3bd7aa676)
The row, verbatim:
| **The restart and view doors carry a RunRasterMemory refusal as an EXCEPTION, not their Outcome** (lane B 2026-12-02, remainder of the OOM row above) | `BuildPoint` admits the run's rasters before its ladder is built and throws `policy::Refused`; `Prepare` turns it into a `BuildRefusal` and `AtGeometry` throws by contract, but `PrepareRestartAs` (Outcome<…, RestartRefusal>) and the View door let the throw escape, since `RestartRefusal::Why` has no resource case.  Reachable only when a saved run no longer fits the machine it is restored on. | Add `RestartRefusal::Why::Resources` (qchem.SCFState: the molecular and atom facades share it) and catch `policy::Refused` in both doors; a UTCalculation gate restores a saved Si state into a mocked 1-byte room (`RunOptions.solid.memorySources`) · this row |

Verdict: generalised past the row's resource case.  Every `policy::Refused` a door's BUILD can raise escaped the same way (a solid's
PeriodicA1Species and QuotientRange, the molecule and atom graphs' own policies), in all three facades.  `RestartRefusal` gains
`Why::RunRefused` (the state is usable, but a policy refused to build this run from it) and a `policy` field naming the row, as
`BuildRefusal` has; the six doors (Solid PrepareRestartAs + ViewState, Molecule and Atom PrepareRestart + ViewState) are
function-try-blocks returning it.  A caller that falls back to a fresh seed on Unreadable / Mismatch must not on RunRefused (the same
build would be refused).  Gate `AuditFootprint.ASavedStateThatNoLongerFitsIsRefusedAtTheRestartAndViewDoors` (Si Γ saved in the
machine's room, restored and viewed in a 1-byte mocked room).  Short sweep 2306/2306, 0 movers.
## ✅ HF with a pseudopotential on molecules (closed 2026-12-11, lane G `lane-g-hfpp`)

The row as it stood: | **HF with a pseudopotential on molecules** (lane G 2026-11-07, controller ruling: a missing combination, not a policy) | the molecular PP path (`MoleculeCalculation.C` PP Factory) builds the LSDA valence Hamiltonian regardless of the model, so `HF + PP` ran LDA silently (identical energies to 1e-12).  Refused today as `PseudopotentialIsLDA` (lane-g 7b613e323).  Next action: a PP front door that takes the Model (HF exchange on the valence Hamiltonian), then the refusal goes.  Record: the commit message |

**What was built.**  The molecular PP door takes the MODEL (`Hamiltonian::Factory(Model, SpinGroup, st, pp, ...)`, the twin of the
all-electron `Factory(Model, ...)`): HF builds `Ham_PP`'s second constructor, the pseudized one-electron part (kinetic, the Zion ion-ion,
V_loc, the KB projectors; one `AddPseudizedOneElectron` shared with the DFT constructor, in the same term order) with HF's own J (exact, or a
stated Gaussian fit: RI-J HF) and `Vxc_HF`; a DFT model maps to its functional and takes the XC door as before.  `MolecularPPOf` is the one
place both doors look up the per-species local and KB routers.  Policy `PseudopotentialIsLDA` is now `PseudopotentialModel`: it admits LDA,
PADE and HF and refuses any other model by name.  `PPFunctionalChecks(pp, st, Model, xalpha)`: HF matches no GTH fit (no libxc ids), so
`PPFittedFunctional` WARNS and runs (pin 31), its advice "state model PADE".

**The seed (a pre-existing defect fixed on the way).**  Any Hamiltonian that `RequiresDensityMatrix()` (HF, DHF, a density model on the exact
four-centre J) turns a matrix-free SAD seed into D0 through an LDA SIBLING.  The SCF iterator built that sibling itself, ALL-ELECTRON, so
under a pseudopotential the valence electrons sat in the full nuclear field: F2's LDA+PP run (exact J, the route heuristic's pick) started
at -32.7 Ha for a -48.2 answer.  The sibling is now the caller's (`tSCFIterator::seed_sibling_t`): each facade builds it over the run's own
one-electron part (the PP door under a pseudopotential, the pseudo-atom's single-element door), and the iterator no longer imports the
Hamiltonian factory.  Movers, same base (main 8863de172), energies unmoved to 1e-10: `M_DFT.F2_PP` 11 -> 8 iterations,
`M_DFT.OxygenTripletPP_TheSpinResolvedSeedReachesTheCoreGuessState` (its SAD run) 15 -> 14.  And HF+PP's Auto seed is SAD (the seed rule's
"any pseudopotential run"; D-UNNAMED-BOOL-COMBO had collapsed `dft || pp` to `dft` when PP implied DFT): its core guess took the O2 triplet
into an excited UHF state 0.245 Ha high (PySCF's '1e' guess lands on the same state, 'minao' / 'atom' / 'huckel' on the ground state).

**Gates.**  ITMain `LOWQVB_F2.HF_MatchesPySCF`, `LOWQVB_O2.HF_M3_MatchesPySCF`, `MOLOPT_Hydroxide.HF_MatchesPySCF`,
`MOLOPT_H2O.HF_MatchesPySCF` (Cartesian) and `MOLOPT_H2O.Sph_HF_MatchesPySCF_Long` (spherical: the only d shells; long because its
spherical ERI4 build takes ~10 minutes, OpenWork §4): PySCF 2.14 RHF/UHF on the same GTH-PADE entries and basis files, exact J and K
(`scripts/pyscf_hf_pp_oracle.py`, whose LDA row reproduces `M_DFT.F2_PP` to 2.2 uHa), every one to 1e-10 (gate 1e-7).  UTCalculation
`MoleculeSetup.HartreeFockUnderAPseudopotentialTakesItsExactJAndNamesThePPsFit`, `...APseudopotentialRunWithAModelThatHasNoPPRouteIsRefusedByName`,
`PPFittedFunctional.TheModelDoorWarnsHartreeFockAgainstEveryFit`.  `scripts/testgrid` gains the molecular basis tokens MOLOPT
(dzvp_molopt_gth) and LOWQVB (valence_lowq_vb).

Remainder: OpenWork "A pseudo-atom ignores its model: HF + pp runs LDA"; the hybrid / HF-fitted-PP parts stay in "PP + exact exchange".

## ✅ Run control: commands to a running calculation -- its two remainders (closed 2026-12-12, lane G `lane-g-runctl`)

The row as it stood: | **Run control: commands to a running calculation (save-and-stop, stop, checkpoint now, change thread count)** (user, 2026-11-01; re-asked 2026-11-25) | BUILT by lane G (branch `lane-g-runcontrol`, design `laneG-runcontrol-design.md`): `qchem.RunControl` polled at each SCF iteration's end; `tCalculation` owns the meaning (SetThreads → OpenMP + BLAS, checkpoint, save-and-stop → `SCFFailure::StoppedByUser`, sticky); rundeck exits 75; `scripts/runctl` + `~/Code/qchem6-runs/control/<pid>.{control,progress}`; ITMain's write-once process default + SIGTERM at a ctest TIMEOUT (grace 59 s) | REMAINDER: (1) the GUI bridge's Stop button onto the same face (pybind, lane G); (2) an EXPLICIT control does not yet propagate into the factories that build their own calculations (`SolidCalculation::AtGeometry`/`Restart`, the Molecule/Solid sessions): they fall back to the process default, null in production · `src/Calculation/Imp/Calculation.C` (RunControlHook) |

**(2) Factory-built calculations poll their front end's control.**  `SolidCalculation::AtGeometry` takes the session's control and hands it
to the point BEFORE its SCF; `SolidSession` and `MoleculeSession` gain `Control()` (as a calculation's), and a `SolidSession` built from a
converged run takes THAT run's control (`Calculation::GetControl`, protected), so the deck's relax (rundeck's `runctl`) reaches every point,
not only the first.  The deck's displace session and the response split's run #2 are handed the run's control too.  A stopped point fails
its `ConvergeAt` (`PESFailure::scf` = `StoppedByUser`), which ends the relaxation there.  `qchem.Calculation` now re-exports
`qchem.RunControl` (it is `Control`'s parameter).  Gates: UTCalculation `MoleculeSession.ItsRunControlReachesEveryPointItBuilds` (a
save-and-stop posted after point 1 ends point 2 and saves its state) and `SolidSession.TheAdoptedRunsControlReachesTheNextPoint`.

**(1) The GUI's Stop and Save & stop go through the face.**  `qchem.RunControl` gains `QueuedRunControl` (a mutex-guarded queue another
thread posts to, drained at the iteration boundary; UTCommon `QueuedRunControl.ItDrainsWhatAnotherThreadPostedInOrderAndOnce`, 2000 posts
from a second thread, in order, once).  The bridge's handles each hold one, handed to the facade at every converge (a molecule's default
save path = its `save_to`); `qcb_post` / `qcb_solid_post` and Python `Calculator.post` / `SolidRun.post` ('stop' | 'save_and_stop' |
'checkpoint').  qchem-GUI: the back end puts the handle's `post` on `Job.control`; `Run.stop()` posts through it (the old `RunStopped`
raise remains for a back end without it) and `Run.save_and_stop()` is new, with a "Save & stop" button beside Stop.  A stopped run now
ENDS CLEANLY in the code's own words ("stopped by run control (resumable) ... state saved to ...") and keeps its last attempt, where the
old raise unwound the SCF and kept nothing.  GUI tests: `Solid2EndToEnd.test_stop_ends_the_scf_at_the_next_iteration` (updated) and
`...test_save_and_stop_saves_the_state_and_a_rerun_continues_from_it` (the saved state continues to a converged run).

## ✅ A pseudo-atom has no HF route (closed 2026-12-12, lane G `lane-g-atomhfpp`)

The row as it stood: | **A pseudo-atom has no HF route** (lane G 2026-12-11; the silent substitution REFUSED 2026-12-12, controller: priority 1) | `AtomCalculation`'s `PseudoAtomXC` builds Dirac + VWN5 (or PADE, or an `atom.xc` override) whatever the model says, and the atom's default model was HF, so a pseudo-atom ran LDA under the name HF.  NOW (lane-g-hfpp): an unstated model on a pseudo-atom is LDA (KindDefaults says so), and a stated model the route cannot build (HF, Xalpha, GGA, Dirac) is refused, policy `AtomPseudopotentialModel` ("-- To fix this, please state model LDA (or PADE) ..."); gate `UTCalculation AtomSetup.APseudoAtomDefaultsToTheModelItBuildsAndRefusesOneItCannot` | the REAL fix: a radial HF + PP route (the single-element PP door with `Vxc_HF`, as the molecule's `Ham_PP` HF constructor), then admit HF and gate the Si pseudo-atom against PySCF · `src/Calculation/Imp/AtomCalculation.C` PseudoAtomXC, `Imp/AtomSetup.C` |

**What was built.**  `Hamiltonian::Factory(Model, SpinGroup, st, element, valence, ...)`, the single-element twin of the molecular Model
door: HF builds `Ham_PP`'s HF constructor on the GTH element's LDA entry (`HartreeFockOnPP`, now shared by both HF doors: HF's own J,
exact exchange), a DFT model takes the single-element XC door.  The atom facade: `AtomSetup::DensityFock` is an atom.xc override or a DFT
model (a pseudo-atom no longer counts as a density model by being one); `AtomCalculation::itsSizesAMesh` = a density model OR any
pseudo-atom, so an HF pseudo-atom's radial mesh (where its PP terms are quadratured) is resolved and piloted to eps, while the Hartree
route defaults stay a density model's (HF keeps its own exact J); the ERI4 RAM cap covers an HF pseudo-atom; `PPFittedFunctional` reads
the model (HF warns against the LDA fit); the run's functional name says HF.  Policy `AtomPseudopotentialModel` admits LDA, PADE and HF;
an unstated model on a pseudo-atom stays LDA (the KindDefaults row says so), so no banked number moves.

**Gates.**  ITMain `SG_Ne.PseudoAtomHFMatchesPySCF` (q8, 1e-10), `SG_Mg.PseudoAtomHFMatchesPySCF` (q2, 9e-8), `SG_N.M4_PseudoAtomHFMatchesPySCF`
(q5 quartet UHF, 3e-7), all at eps 1e-6, against PySCF 2.14 on the same GTH-PADE entry and the same uncontracted Gaussians
(`scripts/pyscf_hf_pp_atom_oracle.py`; spherical states only, so PySCF's integer state is the radial atom's).  UTCalculation
`AtomSetup.APseudoAtomDefaultsToTheModelItBuildsAndRefusesOneItCannot` admits HF now and still refuses Xalpha and DHF.


### ✅ The spherical ERI4 build cost 10-600× the Cartesian one (closed 2026-12-12, lane G `lane-g-eri4sph`)
Row (as it stood):

· **The spherical ERI4 build costs 10-600× the Cartesian one** (lane G 2026-12-11, found by the HF+PP gates).  Setup, serial, this box: water HF
  dzvp 0.08 s Cartesian vs 1.67 s spherical (J + K tensors); water HF+PP on DZVP-MOLOPT-GTH (7-primitive contractions, each contraction its own
  shell on the same primitives) 640 s spherical (K 406 s, J 234 s, 1.3 GB RSS) against an SCF of 0.76 s; OH- 390 s.  The Cartesian twin is fast.
  So `MOLOPT_H2O.Sph_HF_MatchesPySCF_Long` sits in the long tier.  Next: profile the spherical ERI4 kernel (per spherical element, like the 3C
  path before lane S's L2?) and whether the shared-primitive contractions are recomputed per shell · `MOLOPT_H2O.Sph_HF_MatchesPySCF_Long` [timing]

**The profile** (perf, 90 s of `MOLOPT_H2O.Sph_HF_MatchesPySCF_Long`'s J build, serial): `PairRepulsion4C` 32 %, `findRNLMKeyed` 25 %,
`Triangle3D` 22 %, `Repulsion4C` 3 %, mutex lock / unlock 6 %.  `PG_Spherical_MnD::NR_Evaluator::FourC` summed the Cartesian `Repulsion4C`
over every monomial quartet of every harmonic quartet, so each primitive quartet's RNLM table was looked up and its Hermite sums run once
per (harmonic quartet × monomial quartet), and the shared-primitive contractions (MOLOPT's two s / two p on one set) once per member.  It
never used the Cartesian shell / group blocks: the evaluator was not an `isLMultipletBlock_HF_Evaluator`, so the IBS took its per-element
loops (0.75 N⁴ FourC calls, no unique-quartet symmetry).  The same shape lane S's L2 fixed for the 3-centre integrals.

**The fix.**  The spherical evaluator delivers the 4C blocks (`FourCBlock`, `FourCGroupBlock` in the store / pair-table / cross-block forms,
`MakeGroupPairΩ(eA, eB)`): `GaussianRF::Repulsion4CGroupBlock` once per LContractionGroup quartet over the members' full monomial lists,
then per member quartet the four solid-harmonic contractions (d, c, b, a) and the four norms (`SphQuartet`).  So the IBS takes its
unique-quartet J + K fill (8-fold symmetry once, threaded) for spherical blocks too.

**Results** (serial, this box).  `MOLOPT_H2O.Sph_HF_MatchesPySCF`: wall 640 → 9.1 s (J+K setup 7.7 s, the Cartesian twin's 7.8 s), E
−16.9711752828 unchanged at 1e-10.  OH⁻ spherical 4.5 s, E −16.3122432115 (PySCF's).  Both gates moved to the short tier (`_Long` dropped;
the OH⁻ spherical gate restored).  Not bit-identical to the per-element FourC: the same integrals summed in another order.  Gates
(UTGaussian_BS): `M_ERI4Blocks.TheSphericalBlockedJAndKAreTheElementwiseOnes_{Segmented,GeneralContraction}` (H2O2 dzvp, TiH dzvp, OH
MOLOPT: sampled J and K against the per-element FourC loops, max|Δ| ≤ 3.6e-15 of the largest integral, bound 1e-14) and
`TheSphericalThreadedFillsAreTheSerialOnes` (self and cross-block, 4 workers, bit for bit).


## Closed 2026-12-12 (lane A)

### restartFrom deck-relative

| **A deck-relative `state.restartFrom` path reads "no saved state"** (lane A, 2026-12-12, the ε_route campaign; controller: file it) | `deck::Run` (`src/Calculation/Imp/Deck.C`, the restartFrom block before `WriteRevision`) takes anything with a '/' or an .h5 suffix as a path and tests `fs::exists(r)` as written, so a relative path resolves against the PROCESS cwd, not the deck's directory; `deck::Vet` (the `--check` note) does the same.  A campaign deck in `~/Code/qchem6-runs/anchors/lane-a-epsroute/` naming `../../../<Material>/states/<x>.h5` was refused when rundeck ran from elsewhere (an absolute in-repo path is refused by its own rule, correctly), so the NiO / MnO2 round-2 restart records were never made | decide the rule (resolve a relative path against the deck's directory, as `basis.file` should too, and say so in the refusal), apply it in Run and Vet alike, gate: a deck run from another cwd restores its deck-relative state · `doc/InputDeck.md` (restartFrom), side-session notes `lane-a-epsroute-campaign.md` |

CLOSED by 79a36d153: `deck::LoadDeck` resolves a relative restartFrom PATH from the deck's directory (a bare name stays `<out>/states/<name>.h5`); rundeck's Run and --check both read the loaded payload.

### singular S refusal

| **LiF rocksalt on VALENCE_LOWQ_VA at the default orthoTol ends in a raw exception, not an Outcome** (lane A, 2026-12-12, the ε_route campaign; controller: file it) | a user-reachable deck (basis VALENCE_LOWQ_VA, no `solid.orthoTol`, no `basis.autoTrim`) dies with "Decomposition of non-positive-definite matrix failed": a throw from the Cholesky of S, where the run should REFUSE with a reason naming the conditioning (λ_min, `solid.orthoTol` > 0 with `basis.autoTrim:true`, or the pivoted-Cholesky route) -- priority 3, the burden on the code.  The campaign ran LiF on another basis instead | reproduce from the campaign deck, find where the plain Cholesky is reached without the `PivotedCholeskyDrops` detector's verdict, and turn it into a setup refusal (Outcome) carrying λ_min and the deck keys that cure it; gate: the same deck is refused with that reason · side-session notes `lane-a-epsroute-campaign.md` (LiF) |

CLOSED by 79a36d153: policy BasisConditioning in `SolidCalculation::BuildPoint` (before the seed); the bound is `BasisSet::RoundoffEigenvalueFloor` (n eps lambda_max, rigorous, no calibration).  LiF/VA reads lambda_min -6.558e-11 at Gamma (27 functions) against a floor of 2.16e-13.

## ✅ The XCOrbitalTables refusal of CoO₂ k444 at the pilot rebuild (closed 2026-12-14, lane H, re-judged against land80)

Verdict: CLOSED, and nothing of the refusal is left.
- Both of its causes are fixed on main:
  - ef457ffc9 (lane S): the XC tables policy judges only the bytes a fit would ADD, so the kept store's held 18.48 GB are not counted again.
    Gate: `PhiTablesPolicy.TablesTheStoreAlreadyHoldsAreNotJudgedAsNew`.
  - 302174435 (land80, user ruling 2026-12-12): memory policies refuse only beyond RAM + swap, and WARN AND RUN between the two.
- Eviction was deliberately NOT added.  A new molecular basis comes only with a new geometry, which `QuadratureDifferences` never keeps.
- The rerun of the CoO₂ k444 FM/NM decks is carried by the voltage step (`decks/campaigns/Voltage/CoO2_FM_U332_k444_*`), on hold for the box choice.
- The row's side-note was that the ball-2 entry rung is 0.2 Ha off on CoO₂, so the first SCF is spent on a wrong grid: a TIME cost, not
  accuracy.  It is not carried as a row.  The ball now climbs on qchem.Climb (36d43222f, land80), and this has not been re-measured since.
  The voltage CoO₂ k444 run's ball climb shows whether it remains.

The row as last filed (lane-h-coo2 a1dfabc51, never landed on main):

| row | what is open | next action · record |
|---|---|---|
| **`XCOrbitalTables` double-counts the tables the kept store already holds: a pilot rebuild's REUSED 18.48 GB was judged as NEW** (lane H 2026-12-12, cloud 20261212-184558 job coo2k444; corrected by lane S, the store's owner, against the box records; **owner: lane S**) | CoO₂ O1 PBE+U k444 imposed (13 of 64 k, 542080-point Becke mesh, dense GGA tables 18.48 GB), 8 threads on a 32 GB box (scope 29.6 GB, plus 16 GB swap).  (1) The first SCF converges on the density ball cutoffFactor 2 (FM ~35 min, NM 27 iterations), the run holding 20.66 GB. (2) The audit builds two pilot references beside it (8.8 / 7.1 GB estimates): the 28.2 GB RSS peak.  (3) The audit reads the ball 0.2 Ha off (Hartree ΔE −0.198 Ha, ball 2.9e-2 vs 3e-5); `CalibrateRasters` raises it 2 → 10.5 and rebuilds.  (4) The rebuild keeps the SAME molecular basis and the run's XC points entry ("XC quadrature kept (the run)"); the store keys on the basis instance serial plus the k/irrep label, so the new fit would have REUSED the 18.48 GB and built nothing.  But the `XCOrbitalTables` policy judged the full 18.48 GB as NEW against a live "available" (8.02 GB) whose "used" (21.03 GB) already contained those same tables, and refused: a DOUBLE COUNT, not a leak.  It also ignored the image's 16 GB swap (user 2026-12-12: "I reject this explanaition. We added swap to the vm image a while ago, for precisely this reason.").  (Lane H's first reading, a replaced basis's tables left in the store, was WRONG: the basis is not replaced.)  Side-note: the pilot's ball-2 entry rung is 0.2 Ha off on CoO₂ (O's steep 10.39 exponent), so the first SCF is spent on a wrong grid: time, not accuracy. | Lane S's fix: the policy judges only needed − held (what the store must still build), and every memory policy counts RAM + swap (WARN AND RUN between them).  Lane S also adds eviction for a genuinely NEW basis (a geometry move), where a replaced basis's tables would otherwise linger.  Gate: a ball-only pilot rebuild asks the policy for 0 new table bytes.  Then rerun lane H's CoO₂ k444 FM/NM decks (lane-h-coo2) on a cpx62.  Record: ~/Code/qchem6-runs/cloud/20261212-184558/coo2k444/deck/*/console.log. |


## ✅ The image-tail calibrations' SECOND FACTOR (closed 2026-12-15, lane S; record doc/Records/ImageTailEtaStudy.md §9.5-9.8)

Ruled 2026-12-15: B in two regimes (η_tail,H = 5.7 x_δ^−1.66 filled, 1.88 x_δ^−0.76 vacuum); the remainder is the live row "η_tail,H's MATERIAL looseness".  The row as last filed:

| **The image-tail calibrations' SECOND FACTOR: η_tail,H is set by the bound's slack x_δ = δ√α_min (F6 CONFIRMED); η_tail,E keeps its Γ step** (lane S 2026-12-15; user, on the record's four plots: *"The gamma plot for E looks good. The other 3, H/Gamma and multi k plots still do not look very convincing. Clearly something other than alpha_min is causing all the scatter."*) | Designed experiment DONE (§9): hypotheses first, arms F1–F5, then a post-hoc candidate pre-registered and confirmed by F6 (4 supercells, all in band).  η_H = 1.54 x_δ^−1.41, R² 0.74 (α_min alone 0.53), α_min drops out beside it; δ = the centred cell's circumradius in `Orbital_IBS::BindImageScreen`.  η_E: no winner; the Γ factor is a STEP (NaF flat k222..k444), so the landed shape stands.  Falsified: BvK size (H6), metal (H6b), mean density (H7), Z_ion (H8); mesh (H10) and image count (H9) are nulls.  NEXT (user's call): x_δ is the RIGOROUS bound's slack, so either TIGHTEN THE BOUND (reduce each point into its site's region, δ per site, re-measure η_H) or calibrate η_H on x_δ (folds a known slack into the empirical side).  The landed covers stay meanwhile (they cover every new point) | lane S · `doc/Records/ImageTailEtaStudy.md` §9, plot `doc/diagrams/ImageTailEta_SecondFactor.svg`, run data `~/Code/qchem6-runs/anchors/lane-s-etatail/{fac2/,fit2.py,fit4.py}` |

## ✅ The pair routing's ε derived from the accuracy target: the α_max rule (closed 2026-12-16, lane A, `lane-a-alphamax` f74edfa58)

User ruling 2026-12-12 ("Yes, have lane A code the alpha_max rule"), held until lane S's η_tail landed (land97).  Policy PairRoutingEps in
`SolidSetup` (filed per run): ε_route = ε / η(α_max), the rigorous per-pair map the identity (`GridAccuracy::RigorousPairRoutingEps`), η the
measured ENVELOPE law per client (`kPairRoutingEtaEnergy` 0.072 α_max^0.83 per atom, `kPairRoutingEtaMatrix` 0.45 α_max^1.06 per element;
a geometry client takes max(η_H, η_E)), α_max the basis file's steepest primitive over the run's species.  Expert keys
`solid.accuracyCalibration.pairRoutingE` / `pairRoutingH`; a stated `solid.tolerances.pairRoutingEps` wins; accuracy 0 keeps
`kPairRoutingEps` 1e-7.  `SolidSetup::ForClient(c)` (was lane S's `ImageTailScreenFor`) re-binds BOTH client-split tolerances with one basis
rebuild.  Short sweep against land97: 32 anchors moved, every one a targeted run and inside its target (Si deck defaults −8.1e-7; Si
sessions at ε 1e-5 −1.3..−1.8e-5 per 2-atom cell; the relax gate at ε 1e-3 +7.9e-5); accuracy-0 anchors did not move.  A saved state now
records the routing the run USED (`PairRoutingEps(t)`), so target-free vendored states still restore EXACT.

The row as last filed:

| [G2] **The pair routing's ε is a calibration, not derived from the accuracy target** (lane A, 2026-11-24) | `kPairRoutingEps` = 1e-7 (`GPWTolerances.C`, record there: TiO2 converged at 1e-7, 12 μHa at 1e-4) is fixed; pin 31 wants it from ε, like `GridAccuracy::VlocEps` | USER 2026-12-11: derive it ("one user adjustable knob, ε"): ε_route = ε/η, η_E per ATOM for energy runs, η_H per H element for SCF + forces / response / geometry, accuracy 0 keeps 1e-7; a data campaign over the panel materials looks for a chemical X with η(X) on a line (C++ rule if X is known at setup, a skill table if not).  First measurements (fixed D, Si / NaF / 2 MnO₂ / NiO): η_cell ≤ 1.6, max\|ΔH\|/ε ≤ 20, `gpwprobe routing-audit`, side-session-notes `lane-a-pairrouting-measurements.md` | was: derive it from the target (a per-pair tail × pair count bound, then a measured η as for vlocRoutingEta) and calibrate on real runs · `src/BasisSet/Gaussian/Lattice/GPWTolerances.C`, `PG_Cart_MnD/Evaluator.C` PairLevel |
## ✅ Row 290: the raster pilot's restored stage ran linear step 1.0 uncapped (closed 2026-12-16, lane S, c129bead5)

Verdict: CLOSED by policy RestoredOffDirectMinManifold.
- **The rule (user ruling 2026-12-16, "(A) go with the cold recipe.  Follow the data."):** a restored kT = 0 stage on the Ladder that
  leaves GDM's integer-occupation manifold ends at that iteration boundary and restarts on the cold recipe (Null + Pulay on D).
  - The trigger is the Ladder's retreat off GDM on a shared, partly filled degenerate level, read off the accelerator's fact `RetreatedOffDirectMin`.
  - The controller's constraint was "correct only at the next SCF boundary", so nothing is swapped inside Iterate.
  - The stopped stage files its health (scope `restoredStageStopped`, console line "the restored kT = 0 stage STOPPED at the end of
    iteration N").  Lane G's anchordiff keys on that wording.
  - The new stage files the `choose` row.
- **Measured** (decks and logs: `~/Code/qchem6-runs/LiCoO2/lane-s-restorecap/`):
  - LiCoO2 PBE k222 at the ε 1e-3 pilot's round-1 grids, restored from round 0:
    | run | outcome |
    |---|---|
    | Ladder, uncapped | limit cycle at the 80 cap |
    | the 0.3 restored cap alone | NOT converged at 80 |
    | the 0.25 cap after the retreat | converged, 45 |
    | 0.25 from iteration 1 | converged, 48 |
    | cold recipe from iteration 1 | converged, 47 |
    | the boundary stop | converged, 2 + 41, E −185.384292718 |
  - Short sweep 2444/2444, the stop firing 11 times.  The movers against land97 moved in iterations only (every final energy identical):
    | test | land97 | boundary stop |
    |---|---|---|
    | GPW_SiBox.Γ_Uni_Imp_eqUnfolded | 56 | 40 |
    | GPW_SiBox.Γ_Uni_Imp_eqFinite | 41 | 33 |
    | GPW_Al.Γ_Imp_EverySeedReachesTheSameAufbauState | 92 | 44 |
- **Rejected routes, each measured:**
  - The two step caps (fix (1) the restored 0.3 for the pilot's own Ladder, fix (2) the 0.25 after a retreat).  The cap is necessary but
    not sufficient: on the pilot's own path LiCoO2 sat on a −185.28…−185.35 plateau at 80, and the cap cost SiBox / Al about 2× per
    restored round.  Archived as tag `archive/lane-s-restorecap-retreatcap` (7fc1b66d1).
  - A stage-entry decision from the SAVED D (GDM's own idempotency test on D and S) fired on SiBox / Al.  It could not see LiCoO2: every
    saved occupation in its round-0 state is an integer.
  - A stage-entry decision from the FIRST FILL (the run's Shared rule on Init's orbitals) failed the same way.  LiCoO2's first fill is
    integer too, and so is the Si-box gate's (the occupied p sits 2.5 mHa below an empty degenerate pair).  The shared level appears in
    iteration 2's Fock.  Patch: `~/Code/qchem6-runs/LiCoO2/lane-s-restorecap/option2_firstfill.patch`.
- **Gates:**
  - `GPW_SiBox.Γ_Uni_Pol_RestoredStageThatLeavesGDMsManifoldGoesCold`: an integer saved triplet restored as a polarized singlet stops at
    iteration 2, and the cold stage converges.
  - The Ladder's `RetreatedOffDirectMin` asserts in `SCFAcceleratorLadder.HandOffIsVetoedAndRetreatsOnANonEngageableRung`.
- **Note:** `IterationCount()` / `ProofIterations` count the final stage's iterator, as for an annealed schedule.  The rundeck line reads
  LiCoO2's "iterations=41", while the pilot's re-convergence cost and the panel budgets count both stages.
- **Remainder:** the live 3A row "A restored stage's entry decision from the SAVED FRONTIER GAP" (the user's option 4), and the option-3
  experiment named in it.

The row as last filed:

| [G2][G7] **The raster pilot's restored stage runs linear step 1.0 UNCAPPED: it states its own Ladder, so the restart cap never fires** (lane S 2026-12-13, the XC study's uniform ε 1e-2 divergence and ε 1e-3 limit cycle; controller/user: *"I worry about things like rho mixing factor, accelerators and other convergence parameters causing the problem"*) | **It is the RECIPE, not the grid.**  Local diagnostic at the ε 1e-3 pilot's round-1 grids (cutoffFactor 4, raster x 0 / 12.99 / 8.69, LiCoO₂ PBE k222, restored from the box's round-0 state; decks and logs `~/Code/qchem6-runs/LiCoO2/lane-s-recipe/`): (a) the same restart with the linear relax CAPPED at 0.25 converges, 48 iterations, E −185.384331105; (c) a FRESH kT 0 start (cold-stage policy: Pulay-D 0.45, Null) converges, 27 iterations, the same E; the pilot's own recipe (step 1.0, ceiling 1) limit-cycled on the box (ε 1e-3) and diverged at ε 1e-2, and locally (ctl) cycles E −187.4 ↔ −191.9 at relax 0.77-0.91 to the 80 cap; (b) the same restart on Kerker + Pulay (the MnO recipe: 0.45, depth 8, start 5, G0 1) does NOT converge either, wandering at −185.26…−185.30 (82-120 mHa above the answer) at the 80 cap -- on this restored, shared-degenerate kT 0 D the small LINEAR step is what works, not a density history.  **The rule it bypasses**: a restart's linear step is capped at 0.2-0.3 (CLAUDE.md, `DeclinedDirectMinRelax` 0.25; `theRestoredLinearStep` 0.3).  **Where, two holes**: (1) `SolidCalculation::CalibrateRasters` (`Imp/SolidCalculation.C` ~3578) turns an Auto accelerator into a STATED Ladder, and `CapRestoredStep` (`SCFRecipe.C:188`) caps only an Auto one ("a stated accelerator keeps the caller's step"), so the stage runs SCFParams' 1.0 / 1.0 -- the code even labels it "a restored kT = 0 stage with no step cap"; (2) the iterator's own net (`SCFIterator.C:541`) fires only while the accelerator `WantsLineSearch()`; here the Ladder starts on GDM, finds the restored D' non-idempotent (Tr D' 32 vs Tr D'² 62: a `SharedDegenerateOccupancy` fill) and RETREATS to DIIS at iteration 2, after which nothing caps the linear step behind DIIS. | (1) the pilot passes its Ladder as the POLICY's choice (cap applies), not as the caller's; (2) a Ladder retreat off GDM for an occupation outside its manifold takes the same `DeclinedDirectMinRelax` cap as a standalone GDM decline.  Gate: the ε 1e-3 round-1 restore above converges on the pilot's own path; the ε-ladder row in 3D carries the general claim.  Touches the SCF path: `-L "panel|periodic"` at landing |


## ✅ Rows 287, 288, 428: the pilot's memory ledger, its shared KB matrices, a site-adapted rung's name (closed 2026-12-16, lane S, lane-s-debt)

The user's tech-debt pass ("I would like to catch up on technical debt first").  Short sweep 2452/2452, 0 movers against land101.  RelChecked
builds.  Row 287 changes which references a climb admits, so its landing carries the panel (controller).

- **Row 287 (7df4d5e4e): one memory ledger.**
  - `XCPointsRetention` reads the `ResourceRoom` the admissions read.  A retained point set is a CACHE: it is kept while the run, its held
    sets included, sits inside its RAM room, and is never held on the swap.  It used to be kept while within 50% of a separate memory budget.
  - Release-on-demand moved into `AdmitReference` (policy `XCPointsReleasedForReference`, was `XCPointsReleasedForClimb`).  So every
    reference door frees the retained sets when it would otherwise swap beside them, and judges on the room they leave.
  - Under the user's memory ruling: refuse only beyond RAM + swap, WARN AND RUN between.
  - Gates: `PhiTablesPolicy.AReferencesPointsAreKeptWhileTheRunSitsInsideItsRAMRoom` and
    `.RetainedPointSetsAreReleasedOnlyBeforeAReferenceThatWouldSwap` (LiCoO₂'s day-23 box replayed).
- **Row 288 (effb2c6c4): the shared KB matrices.**
  - `qchem.BasisSet.Gaussian.Lattice.SeparablePPStore`: one per geometry point, keyed by (molecular-basis serial, block label).
  - It is wired `GPWParams::kbStore` → `GPWFactory` → `tGPW_IBS`.  A pilot reference that keeps the run's molecular basis at the run's
    geometry reads the run's KB channels (not the egg-box, not a remade molecular basis).
  - GPW_O2Box pilot: `setup: separable PP (KB)` ×12 → ×2.
  - Gate: `GPW_Force.ABlockOverTheRunsMolecularBasisReadsTheRunsKBMatricesFromTheStore`.  A block on another ball builds nothing and gets
    bit-identical matrices.  The LiCoO₂ wall saving (49 s of 1232 s on the cloud box) was not re-measured.
- **Row 428 (7520fc95b):** `qcMesh::BeckeRungName(m, siteAdapted)` names an invariant mesh "Becke (nR=40, L=35 site-adapted)".  The
  facade asks it with the setup's `InvariantQuadratureMesh()`.  Gate: `XCPolicy.ABeckeRungIsNamedByTheRuleItBuilds`.

The rows as last filed:

| [G2] **XCPointsRetention holds round references that the Becke climb's references then cannot fit beside, and the climb counts them as the run's own** (lane S 2026-12-12, the LiCoO₂ cloud day-23 diagnosis; controller asked why the run read 13.0 GB at the climb against 5.8 GB at the local preflight) | On the 30 GB cpx62 box, LiCoO₂ PBE k222 T1 (box records `~/Code/qchem6-runs/cloud/20261212-184558/licoo2/`, `mem.tsv`): the run itself sat at 4.9-5.3 GB through round 0's SCF (tables built); the retention policy then KEPT the round's references across rounds, 'pilot reference (x + 8) + Becke L65' 5.04 GB ('3.144 GB held + 4.692 GB fits within 50% of the 27.59 GB budget') and 'density ball x 2 + Becke nR120 L53' 3.78 GB ('7.836 GB held + 3.777 GB'), so RssAnon read 13.0 GB when the climb asked for its look-past references, and `AdmitReference` subtracts all of it as the run's own (fixed room 16.6 GB). Threads are not it (T8 13.24 vs T1 12.99 GB); the preflight did not under-read the run (it judges before the tables and the retained references exist). Two policies share the RAM without speaking: retention sizes itself against 50% of the budget, the climb's admission against what is left.  With the retained 7.8 GB released, L77 (estimate 19.7 GB) would have fitted without the swap warning; L89 (26.2 GB) still would not. | Decide the order: a retained reference is a CACHE, so the climb's admission (and `ClimbCertificateUnaffordable`) should count retained references as reclaimable and release them before calling a certificate unaffordable, or retention should leave room for the next round's climb.  Measure on the box (the PBEU deck's round 0) before choosing · `SolidCalculation.C` XCPointsRetention + `AdmitReference`, `lane-s-V-PILOT-CLIMB-shape.md` |
| [G2] **The pilot's reference bases rebuild the separable PP (KB) per reference: 49 s of LiCoO₂ U0's 1232 s (T8)** (lane S 2026-12-13, licoo2-ret2 census; controller lever 3) | `setup: separable PP (KB)` ran 128 times (16 bases × 8 k-blocks) and `setup: local-PP LONG (custom G-ball)` 27 s.  KB is a pure function of (molecular basis, k-block, PP) and independent of the rasters, so the run and every reference over one molecular basis compute the same matrices; V_long depends on the reference's ladder (ball, rasters), so only references with the run's ladder could share it.  Under 4% of the wall, and fewer references once the early-open-end ruling (lever 1, with the user) lands. | a run-level cache of the KB channel matrices keyed by (molecular basis serial, k-block label, PP identity), filled on first use like PhiTableStore and handed to the reference bases (`GPW_Evaluator::MakeSeparablePPByL`; the BasisCache the blocks share, IntegralCacheOwnershipPlan); gate: a reference Hamiltonian builds no KB matrix the run built · `src/BasisSet/Gaussian/Lattice/Imp/GPW_Evaluator.C:1716`, `~/Code/qchem6-runs/cloud/20261212-184558/licoo2-ret2/` |
| [G2] **A site-adapted audit's label names a rule it does not use** (lane A 2026-11-06) | `BeckeName` prints the `MeshParams` fields, so a site-adapted run's reference reads "GL rotated" while the builder takes the degree only and ignores both | name the rule the route builds, from the route and not the params · `SolidCalculation.C` `BeckeName`, `UnitCell.C` `angPerAtom` |

## ✅ 3H restart rows: a solid's restored stage 0 re-seeded; warm-restart GDM arming differed by kind (closed 2026-12-16, lane B, b7f0fb616 + 21e58be37)

**Verdict.**  Both rows are settled by one rule and one ruling.
- **The standing-graph rule** (V-CALC-IMP step E open item (2), b7f0fb616; controller: "Go, no user ruling needed … it REMOVES a mid-SCF change"; the user's rule: settings fixed before iterating, corrected only at the next SCF boundary).  A prepared graph stands for ONE stage: the accelerator asked, the recipe, and the kT its build read (a cold atom/molecule `Prepare` reads none; `PrepareRestart` records the kT it armed at; the solid always reads it).  Stage 0 runs on the graph only if it stands for that stage; otherwise the graph is rebuilt from its START at the stage's settings.  The rule is checked on both doors: a schedule's `EnterStage` and the single-stage `ConvergeStage` (`Converge()`, `Restart`, pilot re-convergences).  A solid whose start was a CARRIED density has nothing to return to: a rebuild request throws.
- **Row 444 (the solid re-seeded)**: the solid's stage-0 rebuild now starts from the RESTORED state, as an exact resume when the restore was exact.  Si Γ (DIIS save, Ladder first stage): 2 iterations, |dE| 6.2e-15 against the saved run (was 8 iterations, a re-seed onto the same energy).  The known red `FacadeStages.ASolidsRestoredFirstStageOnAnotherAcceleratorResumesExactly` went red with "FIXED", left `QCHEM_KNOWNRED_SHORT`, and its plain gate is FacadeMatrix's `Solid_StagesStateTheirAccelerator` cell: the restart lambda is back, and the cell's restart branch asserts `Resumed(...)` (exact resume, |dE| ≤ 1e-8, ≤ 3 iterations: the same check and thresholds the known red held).
- **Row 445 (warm arming)**: the user ruled "(a)" (21e58be37): a molecule's or an atom's same-geometry WARM restore enters the Ladder at its GDM rung at kT 0, as the solid's does; after an atom moved it stays on the first rung; the solid is unchanged.  Its "second way in" (an atom/molecule graph armed at kT 0 running a smeared first stage, which the Ladder's occupation guard retreated at iteration 1) is gone with the standing-graph rule: the atom and the molecule now compare kT.  Gates: new `CalculationFacade.APreparedGraphAtKT0DoesNotStandForASmearedStage` (the graph prepared at kT 0 does not stand for a kT 0.05 stage: a second accelerator is built, no retreat; its kT-0 twin keeps one); `APreparedRestartArmedAtKT0ThenASmearedConvergeLandsOnTheSmearedAnswer` stays green, its retreat clause now an unconditional "no retreat".
- Checks on b7f0fb616: short sweep 2452/2452; anchordiff against the lift merge 9dbf0d3f6: one mover, the solid matrix cell's new restart run (runs 3 → 4, iterations 18 → 20, dE 0); RelChecked allTests rc 0, 0 warnings; UTCalculation asserts-live 603/603.

**Row 444, as it stood:**

| **A solid's restored first stage on another accelerator re-seeds** (lane A, 2026-12-04, the known-red test `FacadeStages.ASolidsRestoredFirstStageOnAnotherAcceleratorResumesExactly`, `QCHEM_KNOWNRED_SHORT`) | `SolidCalculation::EnterStage`: a stage 0 that the standing graph was not built for (here: `PrepareRestart` on a DIIS setup, then a first stage on the Ladder) is rebuilt by `BuildStage(..., itsImp->stageIterated || index>0 ? cd : nullptr)`, so when nothing has iterated the RESTORED density is dropped and the stage starts from the setup's seed: Si Γ lands on the same energy in 8 iterations, not an exact resume (2).  The molecule and the atom keep the restored start for this rebuild (lane-a-ood10) | carry the restored state into the stage-0 rebuild (as an exact resume when the restore was exact), then take `FacadeStages.ASolidsRestoredFirstStageOnAnotherAcceleratorResumesExactly` off `QCHEM_KNOWNRED_SHORT` (it asserts the re-seed band: same E to 1e-6, 5-20 iterations) and give the solid's matrix cell its restart lambda back · `src/Calculation/Imp/SolidCalculation.C` (`EnterStage`, `PrepareRestart`), `src/Calculation/tests/FacadeMatrix.C` |

**Row 445, as it stood:**

| [G4][G7] **A WARM restart starts a Ladder on its GDM rung in a solid, but not in a molecule or an atom** (lane B 2026-12-15, found unifying the atom and molecule start rule, V-CALC-IMP C/D 434831789; controller: a row, a mover table both ways, then a user ruling; no behaviour change until then) | At kT = 0 a restored Ladder starts on its GDM rung.  The SOLID arms it for any restore (`SolidCalculation::PrepareRestartAs`: `ladderStartOnGDM = kT == 0`, exact or WARM).  The ATOM and the MOLECULE arm it for an EXACT resume only (`CalculationImp::ArmStart`: `exact && kT == 0 && Ladder`, one rule since 434831789; it was four copies).  CLAUDE.md: "All same geometry restarts should either use GDM accelerator, or a DIIS->GDM ladder", while the guidelines after a geometry move are "work in progress".  So the solid's WARM arming matches the same-geometry rule.  A warm start is not always a same-geometry one: the judge's WARM covers moved atoms (the Löwdin carry) and a changed WARM-class setting (a grid, the fingerprint's warm keys).  The open question is which kind is wrong for a warm start AFTER A GEOMETRY MOVE, and whether a same-geometry warm start of a molecule or an atom should arm it too.  (A molecular session's moved carry is not a restore: it never arms the rung.)  **A second way in (lane B 2026-12-16, V-CALC-IMP step E; MEASURED, 385e6f615):** the atom's and the molecule's `PrepareRestart` arms the rung at the kT it is given, and the first stage then runs on that prepared graph without comparing kT (the solid's `EnterStage` compares kT and recipe and rebuilds).  REACHABLE through the C++ facade only: `PrepareRestart`'s default params (`{}`, kT 0) under a smeared setup, or a schedule whose stage 0 is smeared; NOT through a deck (it arms at stage 0's own params) or the GUI (it arms and converges on the setup's `opts.scf`).  SAFE, measured on H2O LDA, kT 0.05: the armed start fires, the Ladder's occupation-manifold guard retreats it to DIIS at iteration 1, and both routes land on the cold smeared energy (dE 7e-14; the integer answer is 12.6 mHa away).  Gate `CalculationFacade.APreparedRestartArmedAtKT0ThenASmearedConvergeLandsOnTheSmearedAnswer` (green: there is no failure to assert); the reuse sites say why kT is not compared.  The solid's 6 mHa (2026-10-21, `SolidState.LadderRestart_Smeared_StartsOnDIIS`) may predate that guard: worth a look in the mover tables.  One standing-graph rule for all three kinds belongs to this row's ruling. **MEASURED (lane A 2026-12-16, for the ruling; scratch probe, not committed; LDA, accelerator Ladder, kT 0, default gates, QCHEM_OPENMP_THREADS 4; each state saved converged, then restored on a fresh setup two ways: TODAY (a warm start does not arm the rung) and ARMED (`AcceleratorOptions::ladder.startOnGDM`, what the solid does); WARM made by a changed mesh (same geometry) or a moved atom; logs and probe `~/Code/qchem6-runs/anchors/lane-a-3h/`):** <br>| case | restore | first iterate \|E₁ − E_final\| | [F,D]₁ | iterations today / armed | today | armed | <br>|---|---|---|---|---|---|---| <br>| H2O dzvp | exact (control) | 0 | 3.1e-6 | 1 / 1 | gates met at it 1 | the same | <br>| H2O dzvp | warm, mesh (50,L17) → (70,L23) | 5.4e-9 | 1.3e-4 | 3 / 3 | DIIS at it 2, no GDM | GDM from it 2, engaged | <br>| H2O dzvp | warm, O moved 0.02 bohr | 1.4e-5 | 8.1e-3 | 6 / 6 | DIIS at it 2, Ladder hands to GDM at it 4 ([F,D] 3.0e-3 there) | GDM from it 2, engaged ([F,D] 3.6e-5 at it 4, then a slower tail 1.5e-5, 7.5e-6) | <br>| O2 triplet dzvp | exact (control) | 0 | 2.8e-7 | 1 / 1 | gates met at it 1 | the same | <br>| O2 triplet dzvp | warm, mesh (50,L17) → (70,L23) | < 5e-10 | 2.3e-5 | 3 / 3 | DIIS at it 2, no GDM | GDM from it 2, engaged | <br>| O atom (triplet, Gaussian pool) | warm, radial mesh 60 → 90 | 1e-12 | 3.4e-7 | 1 / 1 | gates met at it 1 | the same | <br>| O atom | warm, radial mesh 30 → 120 | 4.6e-6 | 4.5e-3 | 5 / 4 | DIIS at it 2, GDM from it 4 | GDM from it 2, engaged | <br>| O atom | warm, radial mesh 20 → 120 | 4.7e-5 | 2.7e-2 | 6 / 6 | DIIS at it 2, GDM from it 4 | GDM from it 2, engaged | <br>GDM never DECLINED (every case is integer-occupied at kT 0); the first iterate is the same both ways (it is the restored density's Fock, before any accelerator acts); both routes land on the same final energy (to 1e-10) in every case.  Iterations: equal in 6 cases, one fewer ARMED in one (O atom 30 → 120).  Not measured here: a smeared restore, a geometry STEP inside a session (a session's moved carry is not a restore and never arms), the solid exact-only direction. | MEASURE BOTH WAYS on the restart gates: (1) the atom and the molecule arming at kT 0 for a WARM start too (the solid's rule); (2) the solid arming for an EXACT resume only (the molecule's).  Then split each mover table by same-geometry WARM vs moved-atoms WARM, report iterations and first-iterate energies, and bring the user a ruling (perhaps: arm for exact and same-geometry warm, not after a move).  Touches the SCF path: short + `-L "panel|periodic"` at landing · this row; `Calculation.C` `ArmStart`; `Imp/SolidCalculation.C` `PrepareRestartAs` |
## ✅ `deck::Vet` ran only two of the solid setup's refusals (closed 2026-12-16, lane A, `lane-a-vetadmit` dccf5d3e3)

- **Done:** a solid deck's `Vet` (`rundeck --check`) now admits through `AdmitSetup` -> `SolidSetup::Admit`, the entry `Prepare` uses
  (the ground-state setup alone and the response's beside it when the run splits at a response), instead of the hand-picked
  `RouteSolidGradient` and `RequireVxcAdmitted`.  It counts the basis the setup built, so under `basis.autoTrim` the count is the
  trimmed one (the "trim loop NOT run by --check" note is gone); the summary reads the resolved deck.
- **Gate:** `Deck.VetRefusesEverySolidSetupRefusalThatPrepareDoes`: SolidFunctional, PlaneWaveEcut, PlaneWaveGammaOnly, ElectronCount,
  NumBands, CellStrainAllowance and DensityBall refused by both with the same policy and the same words; SiteSpins, SiteCharges and the
  autoTrim/orthoTol-0 BasisTrim refused first by the deck's own reader, identically in both.
- **Cost (measured, serial):** `Deck.EveryShippedDeckVets` over the 82 shipped decks 1.9 s -> 20.6 s; per deck, the slowest is
  `decks/campaigns/SrVO3/srvo3_k444_chi0.json` at 3.3 s, then the NiO frozen-chi decks at 1.2-1.8 s, most under 1 s.  No shipped deck
  is newly refused.

The row as last filed:

| [G4] **`deck::Vet` skips the setup refusals other than GGARoute** (lane S, 2026-11-20, from GGA stage 1) | `deck::Vet` (`--check`) claims to refuse what the run would, but only `RefuseUnroutedGradient` was wired into it (GGA stage 1, because Vet admitted a PBE deck); the setups' other `Admit` refusals (e.g. SolidFunctional) fire only at Prepare, so `rundeck --check` can print OK for a deck the run then refuses | have Vet run the solid setup's `Admit` (or the same refusal list) instead of a hand-picked call, one test per refusal that Vet and Prepare agree · `src/Calculation/Imp/Deck.C` |
## ✅ +U on a folded k mesh: the occupations, ACBN0 and the [U table] walk (closed 2026-12-16, lane H; lane-h-ufold 392d3032f)

- The occupations themselves were fixed by the magnetic fold (land67): `Hubbard_U::CompleteKSum` averages n over the fold group's images.
- The remainder is now done through ONE completion, `HubbardChannels::CompleteKSum` (controller: "in ONE place").  The term's n, ACBN0's
  four sums and the [U table] walk's occupation matrices all call it.
- `EstimateHubbardU` no longer refuses a folded run.

Gates: GPW_Si.k222_Uni_U_Imp_eqFree and its FM _Long twin.
- Bare ACBN0 U is exact.
- The bare charge is held to the spectra's floor.
- The renormalised U is held to the free run's own equivalent-site spread: N-bar_i is not invariant to the orbital pick inside a degenerate
  multiplet, so the method itself is ambiguous at ~2e-5 Ha on Si.

The linear response on a folded run is refused as an Outcome (`GPW_Si_k222_Imposed_RefusesByName`).  Unfolding it is the open remainder row.

The row as filed:

| [G3] **+U occupations are WRONG on an imposed, folded k mesh** (lane H, 2026-12-11; confirmed on main 91fa344e8) | +U's n is a k-SUM of per-block projections (`tComposite_CD::Project`, a plain weighted sum), and the density's star-average never reaches it, so an imposed k-mesh run sums only the IBZ blocks: Σ_IBZ w_k n_k, not Σ_star = (\|star\|/\|G\|) Σ_g D(g) n_k D(g)ᵀ.  Si diamond k222, +U 2 eV on both Si p (pseudo-atomic), one stated uniform grid, `rundeck` on main: free E −7.71098896, E_U +0.06554, max λ 0.818; imposed E **−7.77595621** (65 mHa low), E_U **−0.00546**, max λ **1.377** (an occupation above 1).  Reachable today by any NONMAGNETIC imposed +U deck at k ≠ Γ (none banked: every imposed +U deck is magnetic, and a magnetic run kept its full mesh, `Imposition.C` "k-fold: Γ-only"); the magnetic k-fold (CoO₂ k444 needs it) would have exposed every imposed NiO k222 deck.  Not reached: Γ (one block), free runs. | Lane H fixes it with the magnetic fold (branch lane-h-magfold): the facade fills each manifold's `kSumImages` (one per fold op), the term averages n over them (`Hubbard_U::CompleteKSum`), gates `GPW_Si.k222_Uni_U_Imp_eqFree` / `_Pol_Smear_eqFree`.  Still open after it: ACBN0 (`FeedOccupiedOrbitals` walks the IBZ blocks; `EstimateHubbardU` REFUSES a folded run until it completes the same sum), the Hubbard linear response and the [U table] manifold walk on a folded ground state (unchecked).

## ✅ CoO₂ FM +U: qchem's k222 → k444 step 19 mHa against QE's 0.9 mHa (closed 2026-12-16, lane H): QE's k222 run was in a METASTABLE spin state

**VERDICT.** No qchem defect: the QE k222 reference was the outlier.  QE's k222 run (FD 0.005 Ry, `tot_magnetization=1`, cold start) settled at
absolute magnetization 1.07 with its up/down Fermi levels 1 eV apart; a wider width (FD 0.02 Ry), k333, k444 and k12 all land at absolute
magnetization 1.48-1.58 with near-equal Fermi levels.  Restarted from the wide-width state at the SAME width (FD 0.005 Ry), QE k222 reads
E(σ→0) −354.90085295 Ry, 18.30 mHa below the metastable −354.86424605.  qchem − QE is then flat in k: k222 +37.13 (FD 0.0025 Ha) and +37.18
(FD 0.01 Ha), k333 +36.96, k444 +37.0 mHa, beside LiCoO₂ k222 +38.2: the DZVP-vs-PW offset.  qchem found the low state at k222 at both widths
(−177.413300 / −177.412519 σ→0) and moved only 0.8 mHa between them.  The k222 → k444 step is ~18.5 mHa in BOTH codes: a 4-IBZ-point metal.
Voltage: QE V(k222) 3.8147 → **3.3166 eV**; qchem DZVP k222 3.3607 eV, now **+44 meV** (was −454 meV).  QE's k222 → converged-k correction is
+347.6 meV (converged V 3.6642 eV, whose k12 CoO₂ was already in the low state).  Lesson for an oracle with a FIXED moment on a coarse-k metal:
read its absolute magnetization and the up/down Fermi split, and check the state at a second width or a restart.  Records
`~/Code/qe-runs/Voltage/k222/RECORD.md` (correction section); qchem runs `~/Code/qchem6-runs/Voltage/coo2-k222-twin/{fd0.01,k333}/`.

The row as it stood:

| **CoO₂ FM +U: qchem's k222 → k444 step is 19 mHa where QE's is 0.9 mHa** (lane H 2026-12-16, voltage box 20261216-222306; a possible wrong number in the imposed magnetic k-fold) | CoO₂ O1 FM PBE+U 3.32, DZVP, imposed (magnetic k-fold), FD 0.0025 Ha, Becke ε 1e-4, at QE's FM relax cell.  qchem E(σ→0): k222 −177.413276265, k444 −177.394223254 (+19.05 mHa); QE: −354.86424605 / −354.86241883 Ry (+0.91 mHa).  qchem − QE per phase: CoO₂ k444 +37.0, CoO₂ k222 **+18.9**, LiCoO₂ k222 +38.2, Li k12 +2.7 mHa.  A DZVP basis offset is nearly k-independent (Li's TZV2P − DZVP moves 0.8 meV k6 → k12), so the k222 CoO₂ run is the outlier, and it alone makes V(k222) 454 meV low against QE.  Same FM state in both runs (site moment 1.25 / 1.20, +U N↑ 4.41 / 4.37, N↓ 3.21 / 3.22, E_U 0.0649 / 0.0665); the 19 mHa sits in Een and Eee. **NOT THE FOLD** (lane H 2026-12-16, local twin on one build, `~/Code/qchem6-runs/Voltage/coo2-k222-twin/`): unimposed k222 −177.413300195 (38 iterations) against imposed −177.413276265, a 24 μHa difference, same state (N↑ 4.4108 / 4.4109, E_U 0.064872 / 0.064870).  The local imposed run reproduces the box's −177.413276265 to 1e-9.  **NOT THE GRIDS**: both settle density ball 2 → 8 and V_long raster x 15.9, and each run's own grid audit at its converged D reads |ΔE| ≤ 2.8e-5 Ha against every reference, three decades under 19 mHa; their Becke rungs differ (k222 nR 80 L35, k444 nR 100 L35) at that 1e-5 class.  **NOT A T·S MISMATCH** (controller's check, from the logs): both codes are compared at σ→0, and the entropy is tiny.  qchem E vs E(σ→0) is −177.413276266 / −177.413276265 at k222 and −177.394223396 / −177.394223254 at k444; QE's −TS is −0.00008196 Ry at k222 (0.04 mHa), and E −354.86241906 vs σ→0 −354.86241883 Ry at k444.  So at most ~0.04 mHa of quantity difference against the 19 mHa gap: CoO₂ FM is nearly gapped in one channel, so TS stays small even at k222.  **Next suspect: the coarse-k METAL** (occupations and FD 0.0025 Ha smearing at k222).  The test: qchem and QE both at k222 with a WIDER smearing (0.01 Ha), plus qchem at k333.  If the k222 gap between the codes closes with the width, it is the occupation treatment on few k; if not, compare the per-k band energies at the Fermi level against QE's k222 output · decks `decks/campaigns/Voltage/CoO2_FM_U332_k{222,444}_DZVP.json`; box records `~/Code/qchem6-runs/cloud/20261216-222306/`; side-session notes `lane-h-voltage-plan.md` §RESULTS |

## ✅ ACBN0's renormalised N-bar and the orbital pick (closed 2026-12-17, lane H; 234f551ad; user rulings 2026-12-17)

**VERDICT.**  The row's premise was wrong.  The free Si k222 run's 2.0e-5 Ha site spread was NOT a pick ambiguity inside degenerate
multiplets: by Schur's lemma N-bar is equal across an irrep multiplet (a symmetric fixture's U moved 1.7e-17 under a rotation inside one),
and option (b), the multiplet average, merged every split multiplet of that run (splits up to 5.1e-6, real gaps >= 2.7e-2) and moved the
spread only 2.01e-5 -> 1.98e-5.  The cause: the per-orbital weight N-bar_i follows the EIGENVECTORS, not D; the atom-centred raster's ~1e-6
site asymmetry mixes occupied orbitals over their gaps, which D never sees and N-bar_i does.  (b) was dropped (user: *"OK let's try a ...
ACBN0 as written is clearly defective for this situation, so (c) should be our last resort."*).  Option (a), the MATRIX form
W_ij = (f_i+f_j)/2 N_ij, is D-only: fixed-D rotation of every occupied orbital leaves it unmoved (the paper's form moves 4-10%); the Si
spread drops to 1.3e-6 (the ground state's own asymmetry, bare charge 9e-7).  But on the oracle (vendored MnO AFM-II Γ U = 4 eV, Mn d):
per-orbital 8.88, matrix 13.43, bare 14.47, published ACBN0 4.67 eV.  The matrix form IS the per-orbital form in N's eigenbasis, where a
filled d shell has weight ~1: the published screening IS the eigenvector dependence, so no D-only form keeps it.  Ruled (user 2026-12-17,
*""ACBN0: I recommend (1)" ok, for me ACBN0 is low priority, as we realized early on the physics behind this approach is not really
correct."*): PerOrbital stays the default, Matrix an option (deck `"occupancy": "matrix"`), the Si fold gates state Matrix and gate to the
ground states' floor.  Remainder: one low-priority OpenWork row.  Record: side-session note `lane-h-acbn0-multiplet-FINDING.md`; option (b)'s
patch `lane-h-acbn0-optionB.patch` beside it.

The row as it stood:

| **ACBN0's renormalised N-bar depends on the orbital pick inside a degenerate multiplet: a MODEL ambiguity, not roundoff** (lane H 2026-12-16, found by the folded-mesh gates, lane-h-ufold 392d3032f; a DESIGN QUESTION for the user) | ACBN0 (paper eq 10a; `Hamiltonian/Internal/Imp/ACBN0.C`) weights each occupied orbital i by its own N-bar_i = sum over the manifold's equivalence set of |T^dagger c_i|^2, then sums f_i N-bar_i ell_i ell_i^dagger.  Inside a degenerate multiplet the orbitals are any unitary mix, so a diagonal per-orbital weight is NOT invariant to the pick.  Measured on Si diamond k222 +U 2 eV p, the FREE run alone: its two equivalent Si sites differ in the renormalised U by 2.0e-5 Ha (NM) and 1.8e-5 (FM, smeared); the bare (unweighted) sums agree to 1e-12.  So the folded gate `GPW_Si.k222_Uni_U_Imp_eqFree` / `_Pol_Smear_eqFree_Long` holds the renormalised U only to twice that spread, and the FM twin sits at 3.5e-5 against its 4.0e-5: a gate absorbing a model ambiguity, which the thread rule forbids (gates absorb roundoff only).  The ambiguity is in every ACBN0 U (free, imposed, any degenerate frontier): at the 1e-5 Ha level here, unmeasured on a d manifold with an open-shell multiplet (MnO, NiO, CoO2). | Options for the user: (a) **the matrix form**: replace the diagonal weight by the matrix N_ij = sum over the equivalence set of <psi_i|P|psi_j> and sum ell f^{1/2} N f^{1/2} ell^dagger.  It is exactly invariant to any rotation among equal-f orbitals, with no degeneracy tolerance, but it is a DIFFERENT model from the paper's even away from degeneracy: it keeps the off-diagonal N_ij between any two occupied orbitals at one k.  So it moves every ACBN0 U, and needs an oracle check against published values (MnO, NiO) before adoption; restricting N to equal-(f, eps) blocks recovers the paper but reintroduces (b)'s tolerance.  (b) **the multiplet average**: group each k's orbitals by |delta eps| < tol and give every member the multiplet's mean N-bar; invariant for a true degeneracy, but the tolerance is a new knob, and a near-degeneracy stays pick-dependent.  (c) **keep the paper's form** (what AFLOW's ACBN0 prints) and declare the ambiguity (lane H's lean: (b) where a degeneracy is exact by symmetry, since it keeps the published model): gates then compare only the bare sums, and the renormalised U is a reported number, never gated to better than its own site spread.  Then: implement the pick, and gate the renormalised U free vs imposed to the ground states' floor (5e-6) · `src/Hamiltonian/Internal/Imp/ACBN0.C` (AccumulateT), the gate in `IntegrationTests/GPW/Si.C` (ExpectFoldedHubbardEqFull) |


## ✅ A queued `runctl stop` was not applied through the grid pilot (closed 2026-12-17, lane A; dccd71f9b)

**VERDICT.**  The row's premise was a misread clock.  The LiCoO₂ stop was queued at 07:25:59 local (the tool timestamp 13:25:59 UTC), t = 454 s,
20 s AFTER the solid SCF's last iteration boundary (t = 433 s), not at 07:23:59 mid-SCF.  So no SCF boundary was missed: the file channel took
the command at the first poll after it (poll 37 = the SCF's 36 non-converged boundaries + the pilot re-convergence's iteration 1, t ≈ 727 s).
The real defect: the grid pilot's audit and rebuild end no SCF iteration, so nothing polls there (~280 s on LiCoO₂).  Reproduced on Si k222
(`decks/Si_diamond_inline.json --set kmesh=[2,2,2]`): mid-SCF, a stop queued at poll 3 applied at poll 5 (iteration 5); queued as the pilot
began, it was NEVER applied (the pilot settled with no re-convergence, rundeck exited 0, the command sat in `<pid>.control` with no `.done`).
Fix: `CalculationImp::PollRunControl`; `RunRasterPilot` polls before each round's audit and before each rebuild; `FrontEndRunControl` logs a
command left at exit as `# NOT APPLIED` and reports a failing exists/rename (heartbeat `controlError`).  A command that arrives during the LAST
audit of a pilot that settles still finds no boundary: it is logged NOT APPLIED (end-to-end re-run on Si).  Gates: `SolidRunControl.*` (2),
`FrontEndRunControl.ACommandLeftAtExitIsLoggedAsNotApplied`.

The row as it stood:

| **A queued `runctl stop` was not applied for ~16 SCF iterations and the ~290 s pilot rebuild after them; no `.control.done` was written until a SIGTERM arrived** (lane A 2026-12-17, the LiCoO₂ profile run; controller: a defect, the quiet-window pause depends on runctl).  rundeck pid 1647051, db9dd93a9, `decks/campaigns/Voltage/LiCoO2_U332_k222_DZVP.json` without `state`, threads 8.  `scripts/runctl 1647051 stop` at 07:23:59 (run t ≈ 330 s) printed "queued"; the solid SCF ran on to iteration 37 and converged at t = 433 s, so about 16 iteration boundaries passed with the file in place.  The grid pilot then rebuilt for about 290 s with no boundaries.  `kill -TERM` at about 07:30:30 brought both in at once: `stop   # applied at poll 37` (`.control.done` 07:30:33) and the signal's save-and-stop, at iteration 1 of the pilot's reconvergence (t ≈ 722 s).  Poll 37 against the SCF's 37 iterations suggests the hook DID poll at every boundary (the hook is wired in `CalculationImp::RunControlHook`, `Calculation.C` 887) but `FrontEndRunControl::Poll` did not take the file until the signal arrived.  Unchecked: whether the earlier polls came from this SCF or from the atom-pilot SCFs, and whether `fs::exists` / `rename` on `~/Code/qchem6-runs/control/<pid>.control` failed quietly (`ec` is never reported). | Reproduce on a short solid deck: queue `stop` mid-SCF and log `itsPolls` plus the `exists` / `rename` error codes at each poll.  Separately, a pilot rebuild has no boundary for minutes, so a stop waits that long by design: say so in runctl's "queued" line, or poll between pilot rounds · this row |

## ✅ The raster pilot's "a deck restates these grids as" line dropped the derived pairRoutingEps and imageTailEps (closed 2026-12-17, lane A; lane-a-restate)

**Found by lane S on dense-d β-MnO₂** (`~/Code/qchem6-runs/MnO2/lane-s-verdict/j_verdictgrids{,_eps}.log`).  The verdict's grids, restated
warm, gave −93.4407389.  With the panel's derived `pairRoutingEps` 7.09474e-6 and `imageTailEps` 1.96811e-5 also stated, the same run gave
−93.4407315, the panel to 5 nHa.  A deck copied from the line therefore missed its own run by 7.4 µHa.

**Cause.**  The restate line (`RestateKeys`, `Imp/SolidCalculation.C`) runs at `accuracy` 0, where nothing is derived.  It carried the grids
and `vlocEps` (the first such gap, lane A 2026-11-06), but not the two tolerances the target derives before the basis is built: the
image-tail screen (`ImageTailScreen`) and the α_max pair routing (`PairRoutingEps`, f74edfa58).  Without a target, those fall back to the
pointwise 1e-10 floor and the `kPairRoutingEps` calibration.

**Fix.**  The line also states `imageTailEps` (0 = the floor) and `pairRoutingEps`, written as the value USED.  Measured on Si Γ SIPP_SR, at
the default accuracy and MaxDeltaD 1e-10:

| Run | Etot (Ha) |
|---|---|
| Piloted | −7.115084244178 |
| Restated, old line | −7.115070948 (13.3 µHa off) |
| Restated, new line | −7.115084244178 (4e-15 off) |

The same check on the Becke route (`mesh.cellKind Becke`, δ fit) also reproduces exactly.  Gate:
`GPW_Si.Γ_ARunRestatedFromItsOwnLineReproducesItsEnergy` (ITMain, ~18 s), which fails on the old line.

**The other derived values, checked.**  Each derivation from the target in the setup and the facade:
- `vlocEps`: on the line since 2026-11-06.
- `rungGateC` and `relCutoffSafety`: calibrations, the same at accuracy 0.
- The XC mesh and the GGA Becke rung: stated by the line's `mesh`.
- Two derived values stay OFF the line, because no deck key can state them:
  - D3's `epsPerAtom`: 0.1·eps, against 1e-7 Ha/atom with no target.  The restated sum is TIGHTER, so it differs by at most the
    original's own 0.1·eps.  This applies only with `dispersion` on.
  - The PW Vxc fit's sampling τ: the ρ̃ sampler's target, against the step-1 fixed width with no target.  This applies only on
    `vxcFit PlaneWave`, which is not a default route.
  - Both need a deck key before a line can state them; open them as a row when a run needs one.


## ✅ The fitted Hartree's kink in dE/dD was the D-aware collocation screen (closed 2026-12-18, lane A; lane-a-veefit)

**Row (lane S, 2026-12-18, the GDM-gate measurement).** Lane S compared every term's Tr(H X) with the Richardson difference of its
energy, along dD, on LiCoO₂ DZVP U332 k222's final state.
- Vee_Fit alone missed, by 1e-5 to 1e-4 Ha per unit dD.
- Its central and one-sided differences disagreed: a kink.
- User (2026-12-18): "Is there some D aware screening going on inside Vee_Fit?"

**The switch.** `DAwareScreener` (src/BasisSet/Gaussian/Lattice/LatticeScreener.C), `policy.dAwareScreen`, the qchem default
since 2026-09-04.
- The GPW collocation of D sizes each (pair, offset) box at max(eps, eps/|c_ij|), with c_ij = fold·Re[D_ij e^{-ikR}], and drops a
  term whose box is below that.
- Box radii are whole grid points, so radii and the kept set jump as |c_ij| moves.  So rho[D] is not linear in D, and E_H jitters
  1e-9 to 1e-8 Ha along a dD.
- The gather runs with `screenD = nullptr` (doc/Pins.md pin 19), so it uses the floor boxes.  H is the gradient of the
  untruncated functional, not of the reported energy.

**Measured, LiCoO₂ DZVP round-0 grids, fixed D, random unit dD** (probe branch `lane-a-veefit-probe` 9052e0e3f, measurement only;
`~/Code/qchem6-runs/LiCoO2/lane-a-veefit/probe{1,2_geomscreen}.log`).

| Screen | central − Tr(HX) at s = 1e-2, 1e-3, 1e-4, 1e-5 | curvature |
|---|---|---|
| D-aware (the old default) | 1.2e-6, -2.5e-5, -8.7e-5, -2.2e-4 | -2.5e-3, 1.5e-3, 0.82, 55 |
| Geometry-only | 1.8e-11, 3.4e-11, then roundoff | 1.824e-4 and 1.822e-4 |

- Kinetic, PP, KB and +U agree to 1e-12 in both.
- The `[DM factor]` not-PSD fallbacks in lane S's log are the Becke XC route's, not the Hartree's.
- The cutoff-factor-2 Hartree truncation (434 mHa, lane S's fixedD0) is a SEPARATE, D-independent truncation.  With the screen
  off, E_H on those grids is an exact quadratic with H as its gradient.

**Fix (A), user 2026-12-18 "1. yes, build A".** `policy.dAwareScreen` now defaults to OFF: `GeometryOnlyScreener`, CP2K's rule, sizes
every box from geometry alone, so collocation and gather share one box set and H = dE/dD to roundoff.  The screen stays as an opt-in,
for its cost.  User, on the cost below (2026-12-18): "yes, keep the screen off by default.  The arguments against are compelling."

| Run (serial, one at a time) | collocation per call, screen on → off | SCF wall, screen on → off |
|---|---|---|
| MnO AFM-II free, 8 iterations | 0.715 → 0.933 s | 79.8 → 92.4 s (+16%) |
| LiCoO₂ DZVP k222, 6 iterations | 2.284 → 2.682 s | 52.7 → 59.2 s (+12%) |

The 2026-09-04 "~10%" was measured when the gather was D-screened too.

**Gate.** `HamiltonianForces.AGPWHartreesEnergyIsAnExactQuadraticInD_k222` (Si k222, 3.8 s): central = Tr(HX) and one curvature at
steps 1e-1 and 1e-2.
- Geometry-only: 9e-15, 4e-14; curvature spread 2.5e-8 relative.
- With the screen stated on, the gate FAILS: central − Tr(HX) is 2e-8, curvature spread 2.7e-4.

**Movers, re-judged by pin 10, never refreshed.**
- Short tier: 181 GPW/solid tests move, 129 of them by 1e-9 to 1e-8.  Si Γ golden traces +2.3 nHa.
- Fixed-D gates (the vendored states keep the producer's `policy.dAwareScreen` stated until the periodic tier refreshes them):

| Gate | E1 move |
|---|---|
| MnO k222 | +3.24e-7 |
| MnO₂ U0 | +1.10e-7 |
| MnO₂ BeckeLimit | +1.14e-7 |
| NiO | +1.22e-7 |
| MnO₂ dense-d | +14.08 µHa |

- Each now sits within 1e-9 of the screening route at the same D (densityEps tightened).  MnO's read -6.4e-7 under the D-aware screen.
- Dense-d's tight route (vlocEps and pairRoutingEps 1e-12) moves by the same +14.1 µHa, so the deck's 15.9 µHa raster gap is
  unchanged.
- Logs: `~/Code/qchem6-runs/anchors/lane-a-veefit/`, `~/Code/qchem6-runs/sweeps/lane-a-veefit.short.anchordiff`.
- Panel + periodic (serial, `ctest -j3 -L "panel|periodic"`, heavy + memsafe; anchordiff against land115): 27 of 30 compared move.

| \|dE\| (Ha) | tests |
|---|---|
| ≥ 1e-6 | 1: MnO₂ ConvergesThroughARefusedFirstIterate_Panel_Long, +1.37e-6, inside its 6e-5 gate, 115 iterations as before |
| 1e-7 to 1e-6 | 7 |
| 1e-8 to 1e-7 | 9 |
| below 1e-8 | 10 |

- One iteration change: TiO₂ k222 Converges_Panel_Long, 43 → 44, inside its budget.
- Three cold and warm owners of the vendored states were re-banked with their fixed-D twins' moves (controller OK, 2026-12-18):
  MnO₂ r015 cold +1.07e-7 (twin +1.10e-7), MnO k222 uniform cold +3.22e-7 (twin +3.24e-7), NiO warm restore +1.22e-7 at its first
  iterate and fixed point (7 iterations).  Gate tolerances unchanged.  The vendored-state refresh cp is left to the periodic tier.
- Log: `~/Code/qchem6-runs/sweeps/LastTest.panel.lane-a-veefit.log`, `lane-a-veefit.panel.anchordiff`.
## ✅ A pilot regrid's `grids` record printed the round-0 ball (closed 2026-12-18, lane B; 8152a6a9b)

Verdict: the defect was in `qchem.Reporting`, not in SetupRegrid.  The JSON record was always right: in the LiCoO₂ TZV2P
cloud run (`~/Code/qchem6-runs/cloud/20261218-155028/tzv2p-deck-rerun/deck/LiCoO2_U332_k222_TZV2P.T16/`) `/results/report/grids`
holds round 0 (cutoffFactor 2, raster x 0) and `/results/report/gridPilot/reconvergences[0]/grids` holds the raised ball
(cutoffFactor 4, x 8.33).  `report::Section`'s destructor rendered `doc[itsName]` at the ROOT, so a `grids` (or `basis`) Section
opened inside the pilot's reconvergence Row reprinted round 0's root block on the console.  Fix: a nested Section walks its own
path and renders that node, headed by the path (`gridPilot ▸ reconvergences ▸ 0 ▸ grids`); a Section inside another Section still
leaves rendering to the outer one.  Gates: new `Reporting.ASectionInsideARowRendersItsOwnNodeNotTheRootsOfItsName`;
`GPW_Na2Box.Γ_Null_Linear_SAD_PilotNestsItsReconvergence` checks each round's `grids.cutoffFactor` against its own LadderDensityBall
policy row.  Short 2503/2503 0 movers vs land117, panel|periodic 32/32 0 movers vs land115.

The row as it stood:

| **A pilot regrid's `grids` record prints the round-0 ball** (lane S 2026-12-18, the TZV2P / DZVP round-1 setup diff; owner lane B, SetupRegrid) | after a verdict raise (density ball cutoffFactor 2 -> 4), the re-converged point's `grids` block still prints `densityEcutFloor` and `cutoffFactor` of round 0 (TZV2P 30.0031 Ha / 2, DZVP 20.78 Ha / 2), while the same round's LadderDensityBall row decides cf 4 and the ladder is built on it (L0 60.01 / 41.56 Ha). The record lags the setup it describes, so a reader of the report (or the restate line) sees grids the run did not use | make `Regridded(edit)` refresh the grids record (or file the edited values) and gate it: after a pilot raise, the report's cutoffFactor equals the LadderDensityBall's. Logs: `~/Code/qchem6-runs/cloud/20261218-155028/tzv2p-deck-rerun/deck/*/console.log` (round 1 from line 984), the 20261217 DZVP console |
## ✅ The derived pair routing admitted a coarse level that seats the near-null pairs (closed 2026-12-18, lane S; d700f5672 + e6adab9f7, land120 a4a0ba384)

**The failure.**  LiCoO₂ PBE+U 3.32 k222 TZV2P (Voltage deck): the derived routing tolerance 1.47e-4 (policy PairRoutingEps, ε / η(α_max))
FAILS its SCF (12m47s on the box); the same deck at a stated 1e-7 converges, E −185.0234425, 63 iterations, 17 min, 17.3 GB.  The DZVP
twin at its derived 1.99e-4 converges (E −185.0071969, 72 iterations, 45 min, 6.0 GB) but 65 μHa from the stated-1e-7 run
(E −185.0072624, 59 iterations, 65 min, 7.1 GB; inside ε·N 4e-4), and its restored [F,D] at round 0's D is 16× worse.

**The cause is a STEP, not a smooth law.**  The ladder's coarse levels depend on the tolerance only through
ecoarse = PairRoutingEcut(2α_min, ε) = 2·(2α_min)·ln(1/ε) (RasterLadder PlanLevels).  A loose ε lets the ladder keep a COARSE level
that seats the most diffuse pair products (2α_min 0.065 bohr⁻²), exactly the pairs that span S's near-null directions, and a
routing error there is amplified 1/λ_min.  Sweep (DZVP round-0 D restored, round-0 grids stated, ONE iteration, run dirs
`~/Code/qchem6-runs/LiCoO2/lane-s-gdmgate/route_*`):

| ε_route | ladder | Hartree near-null quotient R (λ 1.24e-4) | [F,D] at D0 | row-1 E | s / iteration |
|---|---|---|---|---|---|
| 1e-3 | 2 levels, coarsest 1.299 Ha | −3.750 | 3.30e-3 | −185.376399 | 11.0 |
| 1.99e-4 (derived) | 2 levels, coarsest 1.299 Ha | −3.745 | 3.83e-3 | −185.376497 | 11.8 |
| 3e-5 | 1 level, coarsest 5.195 Ha | −1.604 | 8.10e-4 | −185.376093 | 31.5 (one sample) |
| 1e-5 | 1 level | −1.604 | 2.22e-4 | −185.376003 | 12.7 |
| 1e-6 | 1 level | −1.604 | 2.14e-4 | −185.376004 | 15.0 |
| 1e-7 | 1 level | −1.604 | 2.12e-4 | −185.376003 | 10.3 |
| 1e-9 | 1 level | −1.604 | 2.12e-4 | −185.376003 | 17.1 |

Below the step the quotient is flat to four digits; the residual −1.604 is not routing (the grids / Vee_Fit near-null breach, lane A).
Per-iteration cost at fixed grids is flat, so tight routing is cheap; the DZVP wall difference was the pilot's path (four rounds vs three).
A pure λ ratio over-triggers: Li k444 (ε 1e-7, λ_min 1.5e-9, ratio 68) is harmless because no level takes its diffuse pair.  So the rule
reads the ladder STRUCTURE.

**The ruling.**  User 2026-12-18 (via the controller): *"Let's record all the decisions and the numbers that decide things, in
CurrentReport ... then if we get a few examples that need step 3, we can just read the console log and see what happened and why ...
avoid doing extra runs to see what happened."*  Controller: build step 1 (the bound) and step 2 (the ladder at both tolerances), defer
step 3 (a measured Hartree difference); switch DERIVED routes only (the calibration route reports); a stated value wins.

**The fix** (`qchem.PairRoutingNearNullPolicy`, SolidCalculation BuildPoint, `SolidSetup::WithPairRouting`):
1. Bound: eps_ref = min(eps_run, λ_min (gap/4)/|H|).  RIGOROUS formula `NearNullRoutingEps`; CALIBRATIONS `kNearNullGapScale` 0.1 Ha
   (LiCoO₂ gaps 0.094 / 0.098 Ha) and `kNearNullOperatorScale` 16 Ha (the fitted Hartree range ±16.12 Ha).  DZVP 1.9e-7, TZV2P ≈2e-9.
2. Ladder check: `PredictRasterLadderSizes` at both tolerances; same levels → "same ladder, keep"; different → a derived route over a
   basis recipe is rebuilt at eps_ref ("SWITCHED"), a pre-built basis warns, the calibration route warns "would switch, not applied".
   Not judged: relCutoff > 0, stated mgrid levels, λ_min ≤ 0.  Every deciding number is in the row's detail json under `policy`.

**Verdict.**  DZVP deck with the switch: "SWITCHED pairRoutingEps 0.000199 -> 1.93e-07", converged E −185.0072624 (the stated-1e-7
energy to 0.1 μHa) in 58 iterations, 48 min, 7.25 GB.  Landing tiers (post-merge on main 5c5682054): short 2511/2511, 0 of 2475 moved vs
land119; panel + periodic 32/32, 0 of 30 moved; MnO₂ _Long trio stated 0.01, not judged.  No row switches or would switch anywhere
(short: 31 derived + 37 calibration rows; panel: 9 + 12).  7 unit tests in UTCalculation.  Remainders (TZV2P with the switch, the fixed
gap scale, runs with no report, step 3) stay in the live row.

## ✅ The multipole Vxc's H is not dE/dD, and nothing warned or refused GDM on it (closed 2026-12-19, lane B; b5f5c32e2)

Verdict: the user's ruling ("yes, refuse GDM on multipole routes like A1.") was on hold for the multipole plan, which ended with its
verdict 2026-12-08 (the multipole KEPT as an expert route), so it was executed.  `qchem.XCRhoPolicy` now reads ONE predicate,
`IsFittedPotentialCell` (the A1 or the multipole Vxc fit at xc.rho exact): the cell files the `XCRhoFittedPotential` warn row naming
itself, and GDM and the Ladder are refused with `XCRhoFittedPotentialGradient`.  Refusal, not DegenerateLevelFill's warn-and-fallback:
GDM declines a shared level at run time and a right fallback mixer runs, but on a fitted-potential cell nothing declines and GDM
converges silently at the fitted H's fixed point.  The refusal's hint no longer offers the retired variational A1 route.  Gate
`CalculationFacade.TheMultipoleDeltaXCCellWarnsAndRefusesGDM`; `DZVP_H2O.DeltaFit_MultipoleVxc_LDA_GDM_ReachesTightFD_Long` retired (its
claim is what the ruling refuses).  The H departure (4.7e-7) stays, gated by
`HamiltonianForces.TheMultipoleVxcsHDepartsFromItsEnergysDGradientByItsMeasuredCeiling_Long`; an exact-adjoint multipole H remains an
option nobody has asked for.  Short 2516/2516, 0 movers vs land121.

The row as it stood:

| **The multipole Vxc's H is not dE/dD, and nothing warns or refuses GDM on it** (lane B 2026-12-06, measured in X-a's gates) | `VxcFit::Multipole` at xc.rho exact is a FITTED-POTENTIAL cell, as the Gaussian A1 one is: H is the fitted v (`MultipoleFitSpace`, R not self-adjoint in w) and the energy is E_xc[ρ[D]] (pin 28).  MEASURED (`HamiltonianForces.EachTermsHAgainstItsEnergysDGradient_DeltaAndMultipole`, water LDA dzvp, worst of 3 random dD scaled by ‖H‖‖dD‖): **4.7e-7**, against the δ XC's 5.7e-12 and the multipole Hartree's 6.9e-8.  But `XCRhoPolicy` warns (`XCRhoFittedPotential`) and refuses GDM / the Ladder (`RefuseGradientConsumers`) on the A1 cell only, so a multipole Vxc run states no pin-32 departure and GDM runs into it: since X-a-2 (the multipole HARTREE exact, 2026-12-06) it is the route's ONLY departure: with the δ Hartree, standalone GDM nonetheless CONVERGES to [F,D] < 1e-8 (the final stage 6e-9 in 14 iterations, E flat to 1e-14): the plain gate `DZVP_H2O.DeltaFit_MultipoleVxc_LDA_GDM_ReachesTightFD_Long`.  Its "floor at 3.4e-6..1.8e-5" known red (44dda599c to 2026-12-07) was a MIS-MEASUREMENT: built AT 44dda599c the case converges, so the floor was measured on an intermediate tree (lane B 2026-12-07; no commit in 44dda599c..4ce5d986c moves it).  So no GDM failure stands on this route today; the departure (4.7e-7) is what remains. | User ruling: refuse GDM on multipole routes like A1 ("yes, refuse GDM on multipole routes like A1."), ON HOLD for the user's multipole plan (atoms, octahedral molecules, then the keep-or-retire trial); the multipole Hartree no longer needs it (X-a-2), so the refusal's scope is now the multipole Vxc alone.  Or give the multipole fit space an exact-adjoint H.  A GDM run on it now carries the departure silently (it converges, at the fitted H's fixed point, not E's stationary point). |

## ✅ Row 290's boundary stop handed the cold stage a DAMAGED density: LiCoO2 PBE+U 3.32 k222 TZV2P (closed 2026-12-19, lane H; lane S 3d1fa7a57, land120 a4a0ba384)

**Verdict (lane H 2026-12-19, from the log, no new run).**  The row's deciding run happened: LiCoO2_U332_k222_TZV2P on the cloud box
(`~/Code/qchem6-runs/cloud/20261219-132502/tzv2p-switch-on/`, probe merge 18f5d20e1 = land120's routing switch on top of a tree that
contains lane S's restorefix 3d1fa7a57; 16 threads, 15m28s wall, 17.6 GB peak).  The cold stage from IonicSAD converged (E −185.021); each
of the three restored stages measured its first output under the direct minimiser's engage gate 1.0 (9.18e-3, 8.40e-4, 4.47e-5) and kept
its step; no boundary stop fired, no GDM retreat; CONVERGED at −185.0234421 in 54 iterations, 0.37 μHa from the stated-1e-7 run.  So the
damaging start the row diagnosed is gone with (b) plus the routing switch, and remainder (a) ("start the cold stage from the better of the
restored D and the stopped iterate") has no case: not built, per the controller's "Don't add machinery for a case nobody can show yet".
(c) Kerker on the cold recipe for big cells: no data asks for it; not built.  Deck nit done: the five LiCoO2 voltage decks' labels read
"aufbau (kT 0)" instead of "fixed occupations" (lane-h-licoo2-pin10).

The live row, verbatim:

| [G2][G7] **Row 290's boundary stop hands the cold stage a DAMAGED density: LiCoO2 PBE+U 3.32 k222 TZV2P ran its cold stage to the cap and ended non-aufbau by 0.15 Ha** (voltage box 20261216-222306, lane H's deck on lane-h-voltage 5e21b5cc1; diagnosed from the log by lane S, no new run) | NOT THE DECK: it states no occupations ("fixed occupations" is label text only; the run fills by aufbau, `SharedDegenerateOccupancy`, kT 0), and round 0 CONVERGED aufbau: cold stage from IonicSAD, 33 iterations, E -185.021102, [F,D] 2e-6, gap +9.4e-2.  The empty eps 0.590 below an occupied 0.739 is the last iterate of a cold stage that never converged (gap changing sign every few iterations, Δρ 0.2-2.9, E between -185 and -689, Eee peaking at 1103 Ha; rundeck's own verdict is a Hartree runaway).  THE CHAIN, from the console log: (1) round 0 raised the density ball cutoffFactor 2 -> 4 (it missed by 3.9e-3 Ha) and V_long's raster; at the round's D the Hartree H moves by max\|ΔH_ij\| 1.8 Ha ([ΔH,D] 3.44 in the ball-x2 audit), and the restored stage's first iterate reads [F,D] 122 (round 0's SAD start read 18).  (2) The restored stage's iteration 1 takes LINEAR STEP 1.0 (by design: "a restored kT = 0 stage with no step cap"), while GDM is WAITING ([F,D] above its engage threshold).  CLAUDE.md caps a waiting-GDM linear step at 0.2-0.3, but that cap applies only from iteration 2: E -185.02 -> -173.6 -> -227.6.  (3) GDM declines at iteration 3 (Tr D' 32 vs Tr D'^2 62), the Ladder retreats, and the boundary stop fires there.  It hands the cold stage the stopped stage's iterate (E -187.54, Δρ 0.27), NOT the round's converged D.  (4) Pulay on D at 0.45, with no Kerker, charge-sloshes from that density to the 100 cap (1097 s, 15.6 GB), where from SAD it converged in 33.   (b) DONE (lane-s-restorefix 3d1fa7a57, controller's order "(b) first, then (a), hold (c)").  A restored stage measures [F[D_out],D_out] at its FIRST output, before the mix: it prints in the trace and is filed as `restoredFirstOutputFD`.  Above the rung's engage gate, the first step is capped at DeclinedDirectMinRelax, and a restored stage's direct-min BAIL falls back at the cap too.  The row's [F,D] 122 had been read AFTER the full step; [F[D_in],D_in] would need a WaveFunction hub face.  MEASURED: LiCoO2 PBE+U DZVP k222 (local, 7.3 GB): first output 3.57 against the gate 1.0, capped, and the restored stage STAYS on GDM (no retreat, no boundary stop); it converges, the next round reads 7.4e-2 and converges in 10, E -185.007197.  The LiCoO2 PBE gate goes 2 + 41 -> 2 + 39 (E +8e-11). | (a) REMAINDER, held (controller: "Don't add machinery for a case nobody can show yet"): start the boundary stop's cold stage from the better of the restored D and the stopped iterate, by their first-output [F,D].  It is needed only if a stop still fires after a damaging start.  DECIDED BY: LiCoO2 PBE+U k222 TZV2P (15.6 GB peak, cloud only) on lane-s-restorefix, a job beside its panel: if it converges, close this row; if its stop still hands the cold stage a damaged density, build (a).  (c) Kerker on the cold recipe for big cells: held for data.  Deck nit for lane H: drop "fixed occupations" from the label · this row |

## ✅ Lazy mutable caches read from threaded fills: the three left after the TSan fixes (closed 2026-12-19 as STALE, lane H; the fix is lane B's 2c198e472, 2026-12-12)

**Verdict (lane H 2026-12-19, tree read, no code).**  Picked up to work, the row turned out already done: lane B's 2c198e472 ("MnD geometry
caches worker-safe") locked `Cache3::get` (shared-lock hit, build unlocked, unique-lock try_emplace), published `Ω::SelfRNLM` once by
compare-exchange on an atomic pointer (`PG_Cart_MnD/GaussianRF.C` itsSelfRNLM), and deleted `PrimitiveStore::Use` with its false
single-thread assert (the THREADING note in `BasisSet/Internal/PrimitiveStore.C` says what is true now).  Its gate
`M_BasisCache.TheStoresLookupsFromManyThreadsAreTheSerialOnes` was red 3/3 on the old code, green 3/3 on the fix.  The weekly TSan run of
2026-12-16 on e1611047 (contains the fix): 2461/2461, 0 race reports.  The row simply was not closed when the fix landed.

The live row, verbatim:

| **Lazy mutable caches read from threaded fills: three left after the TSan fixes** (lane H, 2026-12-08) | the GetH1 / Cache2 pattern (fixed 9530fb60b+2f5da2739, interim shared_mutex 50cc5ce9f), not yet reported by TSan: `Ω::SelfRNLM` (mutable lazy RNLM); `Cache3::get` (the H3 cache, unlocked); `PrimitiveStore::Use`, whose single-thread assert (dead in Release) contradicts AssembleFock's OuterFor sharing one store across irreps (the sharing that made Cache2 race) | ExponentSet S2 (lane S 2026-12-09, 22d056c80) re-keyed the store by content but did NOT remove the need for the locks: one store is still shared by threaded irreps, so Cache2's shared_mutex stays and the new `PrimitiveStore::KeyOf` intern table carries its own.  Still open: lock `Cache3::get` (or build H3 only in serial prepasses), build `Ω::SelfRNLM` eagerly or under a lock, and make `PrimitiveStore::Use` say what is true (shared by readers) instead of asserting single use; until then the weekly TSan run is the detector · `Records/OpenWork_History5.md` "TSan weekly" |

## ✅ SALC segfault at 0.008 bohr: the basis reader dropped the second site's functions (closed 2026-12-19, lane S, lane-s-salcseg)

THE ROW (opened 2026-12-19, lane S, found building the nnW `n` gate): **The molecular SALC build SEGFAULTS on two H 0.008 bohr apart** (lane S 2026-12-19, found building the nnW `n` gate): `BuildOperationRep` (`src/Symmetry/Molecule/Imp/OperationRep.C`, via `BuildSALCs` ← `PG_Cart::SymmetryAdapt` ← `BuildBasis`) crashes in Release, no message, before the first SCF line.  Repro: H at z = ±0.004 bohr, a basis file with H s 0.4 and 2.0 only, HF, multiplicity 3, `imposeSymmetry`, occupations Ag up 2.  At ±0.025 bohr (s 0.01 / 0.05) and at ±0.7 it runs; `symmetryTol` is 1e-4, far under the separation, so it is not the site-matching tolerance.  A user-reachable input must refuse with a reason, never crash.  NEXT: the same case in `build/RelChecked` (asserts + Blaze bounds) to name the line, then a unit test in the Symmetry library · this row

VERDICT: RelChecked named `OperationRep.C:28`, the asserting overload of `BuildOperationRep` ("no image LMultiplet"); in Release the assert is dead and the null image was dereferenced.  The image was missing because the BASIS was: `ReadContractions` (`Point/Imp/Reader.C`) dropped a "duplicate" Contraction by scanning EVERY site read so far with `GaussianRF::operator==`, which calls centres within 0.01 bohr the same, so the second H's whole basis went (n = 2 functions, both at +0.004).  Without symmetry the run would have gone on silently on half the basis.  FIX: the duplicate scan stays on the current site's entry (its documented intent; the only user of that ==), and the R-overload of `BuildOperationRep` throws `std::logic_error` like its SymOp sibling.  No refusal was added: with the basis whole the case is an ordinary (near-singular) model the conditioning machinery reports.  Gates: `Gaussian94Reader.TwoSitesCloserThanTheRadialMatchEachKeepTheirContractions` (d = 0.008, 1e-6, 0: four Contractions, each on its own site) and `CalculationFacade.TwoSitesCloserThanTheRadialMatchBuildAWholeImposedBasis` (the crashing case converges).  Short 2518/2518, 0 movers.

## ✅ The orthogonalisation's drop: a LIBRARY HEURISTIC → policy OrthoDropFloor (closed 2026-12-19, lane S, lane-s-orthofloor 19375b8c6)

THE ROW (verbatim, as it stood in doc/OpenWork.md §3):

· **The orthogonalisation's drop is a LIBRARY HEURISTIC, not a policy-chosen λ_min** (lane S 2026-12-19, from the nnW `n` gate; user 2026-12-19: "the drop should be controlled by minimum pivot (or eigen value) parameter" and "all of: 10⁻³ ..., 30 ... and absolute floor of 10⁻⁸ should not be hard coded deep inside LASolver.  These are advanced/expert user knobs.") | WHAT: `Ortho::Auto` (`LASolverEigen::Truncate` → `detect_null_gap`, `src/LASolver/Internal/Imp/LASolverLapack.C:21-41`) and the pivoted gap count (`src/LASolver/Imp/Factory.C:33`, the same rule copied) drop per BLOCK at the largest consecutive eigenvalue ratio > `kGapRatio` 30 among λ < `kLowFrac` 1e-3 × λ_max, else below `kEpsFloor` 1e-8; no caller can state any of them, and the drop is reported only on std::cerr, never under policy.  WHERE EACH KIND PICKS TODAY: molecule Auto (`kMoleculeDefaultOrtho`, `MoleculeCalculation::FramesOrtho`) and a stated ortho / orthoTol is REFUSED (ForeignOption, `MoleculeSetup.C:83`); atom Auto by default (`kAtomDefaultOrtho`), a stated ortho accepted; solid Cholesky (drops nothing) plus the vet-stage trim at `orthoTol` (`basis.autoTrim`), and 54 decks state CholeskyPivoted with orthoTol 1e-4 / 1e-3 / 1e-7.  So the molecule is the odd man out.  WHAT DROPS TODAY (short + panel logs): only SL_Ne and SL_Ar (Slater ET24: 5+2+3 modes under 1e-8, min 8.3e-12, the `kAtomDefaultOrtho` record) and `CalculationFacade.AMoleculeWithANearNullOverlapDirectionShowsTheNnWColumn` (one mode by the 30x gap), beside the LASolver unit tests. PLAN (for the user's ruling, no code yet): (1) LASolver takes ONE number, λ_min (the pivot floor for CholeskyPivoted), and applies it; the gap rule leaves the library.  (2) Policy `OrthoDropFloor` (policy layer, all three kinds) reads the basis's cached overlap spectrum (`GetOverlapSpectrum`, the one nnW reads) and returns λ_min: a stated `orthoTol` wins; else the gap heuristic, its three constants named calibrations with their records (30 and 1e-3 unmeasured beyond the atom record; 1e-8 from the Ne/Ar record) and expert deck keys under an advanced scope (e.g. `ortho.gapRatio`, `ortho.lowFraction`, `ortho.floor`).  Its row prints the three, the rule that fired, λ_min and the modes dropped per block.  (3) The molecule accepts a stated orthoTol / ortho like the atom (ForeignOption lifted for them). (4) nnW then reads as "kept directions between λ_min and the 1e-4 trace level".  OPEN FOR THE RULING: one λ_min per RUN, or per BLOCK as today (per block reproduces today bit-for-bit; per run changes a block whose gap sits elsewhere).  HUB: `LASolver` is a protected hub, but `OrthoChoice{ortho, tol}` already carries a floor (Eigen with tol), so (1) needs no new face: retire `Auto` or keep it as "Eigen at the policy's λ_min".  COST: ~1 day with per-block λ_min (0 movers expected: SL_Ne/SL_Ar and the facade gate re-derive the same floors), short + panel|periodic sweep (a routing-like change on the orthogonalisation); per-run λ_min adds a mover audit · this row RULED 2026-12-19 (user): "1. per block 2. redefine Auto.  Where does Pivoted Cholesky fit into the plan?  I think Pivoted Cholesky gives cleaner (less noise) Lowden matrices, then dose eigen decomp."  PIVOTED CHOLESKY, MEASURED (lane S 2026-12-19, probe log `side-session-notes/.../laneS_ortho_probe_2026-12-19.log`; Ne / Ar LDA Slater ET24 eps 1e-7, H₂O HF dzvp + a 1 % near-copy H s): (a) a pivot floor is a Schur-complement residual, not an eigenvalue, and has no fixed relation to one: at the SAME 1e-8 the eigen floor drops Ne 5+2 / Ar 3+1, the pivot floor Ne 4+1 / Ar 3+0 AOs.  So ONE knob: the policy's per-block λ_min fixes the COUNT (n_drop = #λ_k < λ_min), and pivoting picks WHICH AOs (the least independent in its deterministic order), the split `PivotedCholeskyDrops` already makes; no pivot tol is exposed.  (b) at a matched floor Eigen and pivoted Cholesky converge in the same iterations (Ne 14, Ar 18) to the same [F,D] floor (3.45e-7, 3.7e-6); E differs by +0.05 μHa (Ne) / +1.2 μHa (Ar), pivoted higher (a subset of AOs, not the best-conditioned subspace), inside both gates; keeping everything (plain Cholesky) is 0.1 / 0.6 μHa lower and doubles Ne's [F,D] floor (7.3e-7: the cond-1e12 noise).  No noise advantage of pivoting showed in [F,D] on these cases; its gains are structural: real AOs kept, dropped rows exactly 0 (the collocation's D-aware screen skips them), a deterministic tie rule, 54 solid decks already on it.  (c) RECOMMENDED: Auto = plain Cholesky on a block with n_drop = 0, else pivoted Cholesky dropping n_drop AOs.  (d) nnW is read on the full S spectrum; with Eigen the kept directions ARE S's eigenvectors above λ_min, so nnW means "kept directions between λ_min and 1e-4" exactly; with pivoting the kept span is a subset of AOs, not of eigenvectors, so nnW must be read on the KEPT block's own spectrum (S_11, once per basis) to keep that meaning.  ⚠ NEW FINDING: on H₂O + near-copy the 30x gap rule drops 2 modes at λ 6e-6 / 8e-6 and costs 1.1 mHa (−76.022902 vs −76.024008 keeping all; Eigen at 1e-8 and pivoted at 1e-8 keep all), a model substitution by the library at a conditioning (1e5) double precision handles; so the DEFAULT λ_min's rule is itself for the user: a precision floor (1e-8, the Ne/Ar record) or the gap rule.  ⚠ ODD MEN OUT, wider than the molecule: an atom accepts `ortho` but REFUSES `orthoTol` ("the atom's solver takes no truncation floor", `AtomSetup.C:45`) and `AtomCalculation::FramesOrtho` never passes a tol; a molecule refuses both

VERDICT: user rulings 2026-12-19: "1. per block 2. redefine Auto."; "I agree Precision floor 1e-8, keep gap rule as expert option."; on the drop path,
after the count-matched pivoted Cholesky measurement below, "2. (A) Eigen".  LANDED (19375b8c6):
- `qchem.OrthoDropFloorPolicy` (policy layer, every kind): a stated `orthoTol` > 0 wins; else, when the deck states `orthoGapRule {gapRatio, lowFraction,
  floor}` (expert), the gap rule on each block's own spectrum; else `kOrthoPrecisionFloor` = 1e-8 (named calibration, the Ne/Ar and H₂O near-copy record).
  Policy row `OrthoDropFloor`: rule, λ_min, drops, and per block {n, kept, λ_min floor, kept λ_min, S's λ_min}; the kept λ_min is read off the frame
  (`Blocked_LASolver::KeptLambdaMin`, 1/σ² of VᴴV), the check that the floor was honoured.
- `qchem.LASolver` takes the number only: `detect_null_gap` and the Factory's copy are gone, a negative tolerance throws.  `Auto` = plain Cholesky on a
  block with nothing under λ_min, else `Eigen` at λ_min.  Hub face: the gap-rule `PivotedCholeskyDrops(S)` overloads left, `PivotedCholeskyDropsBelow(S,
  λ_min)` (the conditioning report's redundant-AO list at the floor) joined; snapshot regenerated under these rulings.
- nnW reads S restricted to the KEPT span (`NearNullSubspace(frames, level)`), so it means "kept directions between λ_min and the trace level" for any frame.
- Molecules and atoms accept `ortho` and `orthoTol` (both refusals lifted); the deck writer writes them and `orthoGapRule`.
WHY EIGEN, NOT PIVOTED (measured, A_DFT Slater ET24 LDA eps 1e-7, E − E_NIST): Eigen at the floor Ne −0.134 / Ar +1.192 μHa (= the old Auto, bit for bit);
pivoted Cholesky dropping the SAME COUNT Ne −0.078 / Ar +4.32 μHa (FAILS SL_Ar's 3e-6 gate: dropping whole AOs loses variational freedom the canonical
drop keeps); pivoted at a pivot floor 1e-8 Ar +2.42 μHa (and a second, non-eigenvalue scale).  `CholeskyPivoted` stays a STATED choice with its pivot-floor
meaning (the 54 solid decks unchanged).
GATES: `CalculationFacade.ThePrecisionFloorKeepsANearCopyTheGapRuleDropped` (H₂O HF dzvp + a 1 % near-copy H s: the default drops nothing, E = plain
Cholesky to 1e-10; the stated gap rule drops 2 modes at λ 6e-6 / 8e-6 for 1.106 mHa).  The nnW `n` gate (`AHoleLevelHeldInTheNearNullDirectionsFlagsN`)
holds unchanged: its B1u near-null directions sit above 1e-8, are kept, and nnW reads them.
SWEEPS (lane-s-orthofloor, against lane-s-salcseg short / land120 panel, anchordiff --tol 1e-10): short 2519/2519, panel|periodic 32/32.  ONE mover:
`CalculationFacade.AMoleculeWithANearNullOverlapDirectionShowsTheNnWColumn` −1.106e-3 Ha, iterations 32 → 34 (the same near-copy H₂O: the gap rule
dropped its mode, the precision floor keeps it; lower = variationally better; still shows the nnW column).  Panel: 0 movers of 30.
REMAINDER (OpenWork stub): the solid quotient range audit reads only a stated Eigen / SVD as an eigenvalue floor.

## ✅ LiF q3 does not converge on the default mixer: a void pseudopotential, not the mixer (closed 2026-12-19, lane A, lane-a-lifq3)

THE ROW (opened 2026-10-31, lane B): | **LiF q3 (Li 1s in valence) does not converge on the default mixer** (lane B, 2026-10-31) | `~/Code/qchem6-runs/LiF/fsite/LiF_lisite_q3_0`: 44 iterations in 2.7 h (Pulay on D, no Kerker, α 0.45), still oscillating 1e-5..1e-4; CP2K (Broyden α 0.2) converges the same cell | re-run on Kerker + Pulay (the TMO recipe, memory "Kerker/Pulay default") and state the recipe in the q3 decks; if it still stalls it is a panel candidate · `~/Code/qchem6-runs/LiF/fsite/` |

VERDICT: the stall does not reproduce, and the run that showed it is void.  Today's DEFAULT recipe (scf.mixer Auto = Pulay on D, alpha 0.45,
depth 8, start 5; accelerator Auto = Null for the cold stage; the grids sized by policy) converges the same deck (`~/Code/qchem6-runs/LiF/lane-a-lifq3/q3_default.json`:
the 2026-10-31 deck ported to the current schema, structure, basis `valence_lowq_va_liq3.bsd`, IonicSAD seed, free symmetry and gates unchanged; the retired
raster/densityEcut keys dropped) in 13 cold iterations, Etot -31.7071731752 Ha, no non-PSD D warning (the old run printed several).  Restating the old run's hand
Becke(20, 2, 24) XC mesh (`q3_becke.json`) also converges in 13 (Etot -31.6938428 Ha: that coarse mesh costs 13 mHa, a grid choice, not the subject).  So neither the
mixer nor the mesh made it stall.  The old run's energy, -33.19 Ha, is 1.5 Ha below both: the 2026-10-31 run predates lane H's Hermite3 fix (0fb143c0, 2026-11-04;
`doc/Records/HubbardUHistory.md` 2026-11-04), which found the Li q3 C3/C4 local-PP monomials indexing past a fixed LMAX-3 table (max |dV| 0.44 Ha before the fix)
and declared the pre-fix Li q3 runs void.  A Hamiltonian that is not dE/dD of any energy is the CLAUDE.md "SCF that will not settle" symptom, which no mixer cures.
Context, not a gate: CP2K converges the q3 cell (`~/Code/cp2k-runs/LiF/lif_lisite_b_0`, its own DZVP-MOLOPT-SR basis, 2000 Ry) to -31.706325 Ha, 0.85 mHa above
ours across bases, near the 0.63 mHa Li q3 offset recorded on the atom.  POLICY: nothing for setup to learn -- an ionic insulator's cold stage converges on the
Auto recipe, so no Kerker rule is needed for this case.  The guard against a relapse is the Hermite3 fix's own unit gate
`GPW.LocalPPShortAnalyticMatchesGrid_C3C4` (UTLattice_BS); no new SCF test.


### ✅ Basis data from the 2024-09-26 upload: corrupt DGauss entries (CLOSED 2026-12-20, lane G, branch lane-g-bsdaudit)

Found by the NaN trap (doc/Records/FPTrap.md site 9: `Hermite1` made 1/(2·0)·0 on dzvp2.bsd sulfur).  Source: commit 07855b38d
(2024-09-26, "Add files via upload", a GitHub web upload of 13 DGauss files in the old EMSL Gaussian94 export format).  Audit: every
element entry of every `BasisSetData/*.bsd` compared with the Basis Set Exchange copies PySCF ships
(`~/Code/pyscf-env/lib/python3.14/site-packages/pyscf/gto/basis/*.dat`, "EMSL Basis Set Exchange Library 9/26/16"), the MOLOPT files
with CP2K's `~/Code/cp2k/data/BASIS_MOLOPT{,_UZH}`, and `gth_potentials.json` with CP2K's `GTH_POTENTIALS`; `tzvp.bsd` with BSE's
dgauss-tzvp, downloaded with the user's OK from https://www.basissetexchange.org/api/basis/dgauss-tzvp/format/gaussian94/ on
2026-12-21 UTC (BSE v0.12).

CORRECTED from BSE, one commit each:
- `dzvp2.bsd` S (aad7197e6): the P set was a 6-term contraction cut after 4 rows, its last two rows read as exponent/coefficient pairs
  (exponents 0.0 and -0.2794), the P2 (0.889, 0.310) and P1 (0.103) shells lost, D 0.889 instead of 0.65.  Refused at basis build, so
  no run ever used it (the previous row: "ANY run with DZVP2 on a sulfur atom throws").
- `dzvp.bsd` F (c07ef6cc3): P exponent 0.28640386 for 2.8640386 (a misplaced decimal point).  POSITIVE, so it RAN: every DZVP run on
  fluorine since 2024 used a basis missing F's tight p.
- `dzvp.bsd` Ru (c07ef6cc3): S exponent 88363.7 for 188363.7 (a dropped digit).  Ran silently too; no test reads DZVP Ru.
- `orb.bsd`, `orb1.bsd` F (4932ad999, 864b9d122): P/D columns shifted (coefficients read as exponents).  Only the reader census reads them.
LEFT: `dzvp_test.bsd` is a deliberately altered DZVP (Be f functions and decontracted H for `M_ThreeCBlocks`, which reads only Be and O);
it still carries the Ru 88363.7 and a non-BSE F, harmless while nothing reads them (the census records it as TEST-VARIANT).
CLEAN: every other DZVP/DZVP2 entry (to 8 significant digits), the DGauss A1/A2 fitting sets, all MOLOPT entries (last-digit rounding
of cp2k2bsd's 10 decimals only), all 430 GTH potentials (to 1e-9), and tzvp.bsd (all 11 elements equal to BSE).

WHO READ THEM (an instrumented Release short sweep printed every (file, element) the reader opened; the long, panel, nightly and periodic
lists by name):
- `DZVP_LiF.LDA_IonicSADReachesTheSADState` (dzvp F): the one anchor that MOVED.  Its SAD energy -105.167530195 -> -106.660342021 Ha
  (1.49 Ha lower, iterations 17 -> 18).  RE-JUDGED against PySCF RKS lda,vwn, Cartesian, LiF 2.9555 bohr, grid (200, 590), basis text
  from our files (`~/Code/pyscf-runs/LiF/lif_lda_dzvp.py`): old file -105.167530699, BSE file -106.660342540; ours sits 0.5 uHa above
  PySCF with BOTH files (the grid), so the new value is the right one and the old file was the defect.  The test asserts seed
  agreement, not this energy, so it passed before and after.
- `GeometryDerivatives.SALCBlocksFillTheirPhiTablesFromOneRawPass`, `Deck.TheGuisCopiedRefusalsAreTheLibrarysFromADeck` (dzvp F; the
  latter orb/orb1 F too): pass, no anchor moved.
- `DZVP_TeF6.LDA_eqCoreGuess_Long` (dzvp F, long tier; SAD = CoreGuess to 1e-6): passes on the corrected basis (282 s).
- `Gaussian94Reader.EveryShippedFileReadsEveryBlockItHolds` and `...NearEqualExponentListsOnOneSiteBecomeOneSetInEveryBasisFile` read
  every entry; the latter's expected-unreadable set is now empty (c7ceafa9d).
Release short tier on lane-g-bsdaudit: 2579/2579, anchordiff against lane-g-fptrap-fix: 1 moved (the LiF case above).

THE GATE: ctest `BasisDataCensus` (`scripts/basis-census`, reference `scripts/basis-census.reference`, 54d127e46 / 7915102a8) hashes each
of the 852 entries (basis element entries and GTH potentials) against a reference that names its source; `--update` re-verifies every
BSE / CP2K entry against that source and REFUSES one that disagrees.  Run on the pre-fix files it fails exactly the five entries above.

The row it closes, verbatim:
| **`dzvp2.bsd` sulfur is unreadable: two P shells carry exponents 0.0 and −0.2794** (lane S 2026-12-08, found by the ExponentSet census `Gaussian94Reader.NearEqualExponentListsOnOneSiteBecomeOneSetInEveryBasisFile`) | `BasisSetData/dzvp2.bsd` S, lines ~313-318: a `P 2` block reads `0.00000000 1.76493200` / `4.88812770 -0.48011090` and the next `P 1` `-0.27939770 1.00000000` -- columns misaligned in transcription.  `PrimGaussian` refuses a negative exponent, so ANY run with DZVP2 on a sulfur atom throws at basis build (a refusal, not a wrong number).  Every other element entry of the 29 shipped files reads (418 checked) | re-transcribe S from the DGauss DZVP2 source (or the EMSL/BSE copy), then drop the census's expected-unreadable entry (it asserts `{"dzvp2.bsd S"}`, so it goes red when fixed) · `BasisSetData/dzvp2.bsd`, `src/BasisSet/Gaussian/tests/M_Gaussian94Reader.C` |


## ✅ TeF₆ LDA/dzvp misses ε against PySCF -- CLOSED 2026-12-21 as a MISREADING (lane G, lane-g-tef6mesh; controller)

THE MISREADING.  A molecule run prints `[molecule] CONVERGED` twice: first the SCF STAGE, converged on the mesh pilot's STARTING XC
mesh (80, 29), then, after the pilot climbs at that converged density (TeF₆: radial 1.4e-4 over its 7e-5 target at (80, 29), so
(80, 29) -> (120, 29)), the pilot's re-convergence on the mesh it settled, `[energy] final E_KS[D_out]`.  The land133 re-judge
quoted the FIRST line as "ours".  The second is the run's answer (and what scripts/anchordiff reads, the last Etot printed).

FINAL energies, ours after the climb vs PySCF 2.14 RKS lda,vwn, Cartesian, the same .bsd text, exact J, atom grid 400x1202 (300x974
and 200x590 within 8 uHa; converged < 1 uHa):

| | old dzvp (pre-fix F) | corrected dzvp | move |
|---|---|---|---|
| ours (land132 -> land133, final line) | -7194.6728381 | -7203.3647798 | -8.6919417 |
| PySCF 400x1202 | -7194.6728331 | -7203.3647764 | -8.6919433 |
| ours - PySCF | -5.0 uHa | -3.4 uHa | 1.6 uHa |

Both inside eps = 1e-5 Ha: the mesh pilot sized the XC mesh for its target, and no sizing rule is at fault.  The quoted "91 uHa" (and
"45 uHa on the old file", "doubled when the F p shell came back") compared the stage line on the rejected (80, 29) mesh.  The
mesh-convergence ladder the row asked for was not run: there was nothing left for it to find.

WHAT LANDED: `DZVP_TeF6.LDA_Saved_MatchesPySCF_Long` (long tier, 131 s: the exact-J ERI4 build is 75 s of it, and the libcint engine has no DFT face), a fixed-D gate: it restores the vendored converged state
`decks/states/TeF6_LDA_dzvp.h5` exactly (its (120, 29) mesh with it) and pins the first iterate to PySCF within eps and to its anchor.
Its cold owner is `DZVP_TeF6.LDA_eqCoreGuess_Long`, which now saves its SAD run's state and prints the refresh `cp`.  PySCF scripts:
`~/Code/pyscf-runs/TeF6/` (`tef6_lda_dzvp.py`, `tef6_lda_dzvp_grid.py`; outputs `tef6.out`, `tef6_grid.out`).  The print that misled
is CleanCode D-PROVISIONAL-RESULT-LINE.

The row it closes, verbatim:
| **TeF₆ LDA/dzvp misses ε against PySCF: ours is 91 μHa BELOW a grid-converged PySCF** (lane G 2026-12-21, the land133 TeF₆ re-judge; LiF/dzvp meets it at 0.5 μHa) | Same .bsd text, lda,vwn, Cartesian: ours −7203.364867100 vs PySCF −7203.364776 (400×1202, converged < 1 μHa) on the corrected basis; −45 μHa on the old one, so it predates the basis fix and roughly doubled when the tight F p shell came back. The run reports ε = 1e-5 Ha. Below the reference is a quadrature, not a basis, signature. `DZVP_TeF6.LDA_eqCoreGuess_Long` asserts only seed agreement, so nothing gated it | a mesh-convergence ladder on the Te and F sites at a vendored converged D (the fixed-D direction); if the Becke mesh under-resolves the Te core or the tight F p, the ε-sizing rule that picked it is the defect; then pin TeF₆ to PySCF in a short fixed-D gate · PySCF scripts `~/Code/pyscf-runs/TeF6/` |
## ✅ anchordiff compares a CAPPED known red's last iterate as if it were an anchor -- CLOSED 2026-12-21 (lane G, lane-g-anchordiffcap)

**The marker.**  Every facade's result line (`Calculation::ReportResult`) reads `[<label>] NOT converged iters=N ... Etot=` for a run that
did not converge, whatever stopped it: a cap hit (inside an `ExpectedCapHits` scope the test asserts it; outside, the cap hook already
fails the test), a refused first iterate, a deliberately bounded run.  It is not tied to a test name, and every log since
V-FACADE-RESULT-LINE (2026-11-04) has it.  The `[known red] cap hit recorded:` line was not used: a refused first iterate (the controller's
extension, `GPW_MnO2...StatedRasterIsJudgedOnFailure_Long`) never reaches a cap, so it does not print one.

**The rule** (`scripts/anchordiff`):
- the energy on a `NOT converged` result line is dropped;
- a run-control stop (`STOPPED by run control`) keeps its energy, the script's earlier ruling;
- a restored stage the SCF replaced (row 290's boundary stop) is still dropped as a run;
- the test keeps its other runs' energies (its pseudo-atom seeds, earlier stages) and both iteration counts.  A fix that converges a known
  red changes its run count and iterations, so it still shows as a mover;
- a test with no energy left never falls back to its trace rows, whose last row is the same unconverged iterate.

The tests are listed apart: "not converged, energy skipped, other runs compared" or "not converged, energy not compared, iterations
compared".  anchordiff never compared moments, so the row's "keep comparing its moments" amounts to its iteration counts; the cap and
moment asserts stay in the tests themselves.

**Gates (tol 1e-10):**
- day 20 (`cloud/20261208-111136/{main-06cb1c05,land-day20}/LastTest.long.log`): `Kerker_Pulay_Converges_Panel_Long` +2.28e-5 →
  listed; 5 → 4 movers, and the four left are iteration-count changes only (ΔE 0);
- day 35 (`sweeps/LastTest.long.land133.log` vs `cloud/20261221-135403/long-threaded-cbc7ad62a/LastTest.long.log`):
  `Kerker_Pulay_Converges_Panel_Long` −1.66e-5 and `StatedRasterIsJudgedOnFailure_Long` −9.98e-8 (the refused 23012.9 Ha first iterate)
  → listed; 8 → 6 movers.  Of those 6, `DZVP_TeF6.LDA_eqCoreGuess_Long` sits at +1.0e-10 (thread roundoff at the tolerance), and the other
  five are iteration-count changes only;
- `Kerker_ConvergesAtU2eV_Panel_Long`, the U = 2 eV control known red (cap 80), is listed too in both;
- the land130→131, 131→132, 132→133, 133→134 pairs, short / long / panel: identical mover lists, old script vs new.  Five short tests now drop
  an energy: the known reds `GPW_MnOBox.Γ_M6_GDM_Converges_Panel` and `GPW_Na2Box.Γ_Pol_Null_Linear_SpinSeed_Converges_Panel`, the refusal
  `GPW_Li.Γ_Becke_Imp_RefusesAFirstIterateBelowTheFreeAtoms`, the restored-first-step run of
  `GPW_SiBox.Γ_Uni_M3_RestoredAboveTheGDMGateTakesACappedFirstStep` (bounded by design), and the synthetic
  `CalculationFacade.EverySCFResultIsOneSchemaOneLevelIn` (Etot 0).  The panel tier has none.

**The row, verbatim:**

· **anchordiff compares a CAPPED known red's last iterate as if it were an anchor** (lane S 2026-12-08, controller-filed).  On the day-20 box, `GPW_MnO2.Γ_U_Shub_Pol_Smear_Kerker_Pulay_Converges_Panel_Long` (QCHEM_NIGHTLY known red, OpenWork §3 "Kerker+Pulay overshoots β-MnO₂'s U = 1 eV basin") read ΔE +2.28e-5 Ha vs same-box main.  It is iterate 40 of a run that hits NMaxIter (Δρ/N 4.5e-2): the two builds agree to ≤7e-12 for iterates 1-16 (the same D in, re-ordered sums) and the gap grows ~10× every few iterations to 2.3e-5 at the cap, same basin (Mn ±3.5259).  So any re-ordered sum makes every capped runaway an "anchor mover", and a controller has to clear each by hand | `scripts/anchordiff`: a test whose log shows a cap hit (the `qchem.SCFCap` / `ExpectedCapHits` line) is listed "capped, not compared" like a BoundedSCF scope; keep comparing its moments / the asserted cap reason.  Gate: the day-20 logs (`~/Code/qchem6-runs/cloud/20261208-111136/{main-06cb1c05,land-day20}/LastTest.long.log`) list MnO2 as capped, 0 energy movers · `scripts/anchordiff`

## ✅ GDM iterates unchanged: 70 iterations at a zero step (LiCoO₂ PBE+U k222 TZV2P trim) -- CLOSED 2026-12-21 (lane A; gdm_trace cloud run 20261221-135403)

**Verdict.**  Cause (B), confirmed by the gdm_trace cloud run against the old run: the deck is identical but for its label, and GDM engaged
in the RESTORED stage on both, on the same cross-spin hole (gap −4.0e-4 vs −4.1e-4).  On main the stage converged ON that hole: [F,D]
3.2e-2 → 5.3e-6 in 17 restored iterations, nnW 1.1e-6.  So cause (A) -- the held fill is a saddle GDM cannot leave -- is REFUTED.  The old
run used pairRoutingEps 1.47e-4; main uses 3.89e-8 (policy PairRoutingNearNull SWITCH, e6adab9f7, 2026-12-18), and E moved 1.7 mHa
between them.  Under the coarse routing, F was not dE/dD (pin 32a): the step memory collapsed to 0, E stayed flat, [F,D] sat at 2.26e-4,
the STALLED bails raised [F,D] 2.3e-4 → 8.4e-2, and the [F,D]-acceptance mode then accepted t = 0 to the cap.  e6adab9f7 fixed the
trigger.  The REMAINDER -- that under an inconsistent H GDM has no exit, only an uphill bail and t = 0 to the cap -- is its own row,
"Under an inconsistent H, GDM has no exit" (lane A).  Reproducer: the same deck with a stated pairRoutingEps 1.47e-4.
Consoles: `~/Code/qchem6-runs/cloud/20261221-135403/gdmspin-licoo2-trace-cbc7ad62a/deck/LiCoO2_U332_k222_TZV2P_trim.T16/console.log`
(new), `~/Code/qchem6-runs/cloud/20261217-122109/licoo2-tzv2p-trim/deck/LiCoO2_U332_k222_TZV2P_trim.T16/console.log` (old).

**The row, verbatim:**

· **GDM ITERATES UNCHANGED: 70 iterations at a zero step** (lane S 2026-12-17, same run as the autoTrim row in 3J).  On a frontier of 0.37 mHa with an integer fill holding a −0.35 mHa hole, GDM's line search went to t = 0 ("0.00h" rows) and the run sat 70 iterations with ΔE ~1e-15, Δρ 5e-13 and [F,D] stuck at 8.4e-2 (earlier floors 2.3e-4, 2.5e-3): a "line search STALLED" hand-off took one mixed step, and GDM re-engaged on the same stall each time.  LOCALISATION (lane A 2026-12-19, lane-a-gdmspin): NOT reproduced locally -- the DZVP rung of the same deck has no hole (gap +9.7e-2, converges in 57); the vendored Si integer triplet on standalone GDM holds a hole (gap -2.5e-3, cross-spin under its fixed multiplicity) but CRAWLS at t = 1 instead (E -1e-11 per step, [F,D] 9e-7 -> 1.1e-6 in 60), exposing a separate defect: a first-trial descent at the model step never tries t > 1 (fix stacked on lane-a-gdmspin).  Ruled out by reading: the direction (PCFloor keeps P positive), a step-memory ratchet (the 2t probe), the degenerate merge (MergeTol 1e-4 < 3.5e-4).  GDM's AUFBAU RE-PICK compares levels only WITHIN one block (it fired 0 times), while the gap column pools every block and spin: a cross-block or cross-spin hole under a STATED fixed fill is BY DESIGN, so cause (A) -- the held fill is a saddle GDM cannot leave -- is a stated-fill question, not a GDM defect, unless the trace says otherwise; cause (B) -- the frontier sits in the trimmed basis's near-null space, where E cannot resolve the [F,D] it reads -- is the other candidate.  **NEXT, PARKED on one cloud run** (first queue after the threading fix lands): `job=gdmspin-licoo2-trace` at lane S's commit 89e03bc7c with `QCHEM_DIAGNOSTICS=gdm_trace`; the trace tells (A) from (B).  Then fix what it shows, keyed on the iterate (never on run history). · console ~/Code/qchem6-runs/cloud/20261217-122109/licoo2-tzv2p-trim

## ✅ GGATerm thread identity red at 7 threads on the cloud's Genoa: thread-count-dependent forward partitions -- CLOSED 2026-12-22 (lane S, lane-s-ggathreads 90c142297)

**Verdict.**  The diagnosis held.  `ForwardDenseT` and `ForwardFactoredT`'s dense branch (`src/BasisSet/Imp/DeltaFit_IBS.C`) cut their
rows into ceil(npts/nthreads) blocks, so a row's place in its GEMM moved with the thread count.  Both now run on the fixed `kRowBatch`
partition (`ForEachRowBatch` + `blasm::SlabProduct`), serial and threaded alike, and no partition in the file depends on the thread
count.  Cloud short on the cpx62 Genoa against that box's land140 main: rc 0, every test passed including
`GGATerm.ItsMatrixAndEnergyAreIdenticalAtAnyThreadCount`, and 0 movers of 2629 at 1e-10 (the serial ρ did not move either).
Log: `~/Code/qchem6-runs/cloud/20261222-162235/lane-s-ggathreads-90c142297/`.

**The tier-escape answer.**  Only an AVX-512 box sees this class: janr2's i7-10700 (AVX2) runs OpenBLAS's Haswell kernels, where a
GEMM row's bits did not depend on its place, so every local tier passed at every thread count.  The cloud short, on the Genoa, is the
gate.  The structural catch is the review rule the fix enforces: no partition of a threaded forward or reduction depends on the thread
count.

**The row, verbatim:**

| **TIER ESCAPE (cloud only): `GGATerm.ItsMatrixAndEnergyAreIdenticalAtAnyThreadCount` is red at 7 threads on the cloud's AMD EPYC Genoa, green on janr2** (controller 2026-12-22, cloud main 1d842435a; lane S diagnosis; `src/Hamiltonian/tests/GGA_Term.C:154`, H(0,6) 0.0042225326979315981 differs from serial, E_xc equal) | WHEN: NOT a regression after a5443b80e: the test was born 2026-12-17 (843d83934, lane A, explicit BLAS for the Φ-table products), and the last cloud main before it was 12-14, so 1d842435a is its FIRST cloud run.  There is nothing to bisect; it has probably been red on AVX-512 since birth.  WHY JANR2 CANNOT SEE IT: not the thread count (the test scopes 3, 4 and 7 itself, `ScopedWorkerThreads`, and passes at each on janr2, 36 concurrent runs under 12-way oversubscription all identical); it is the CPU.  janr2 is an i7-10700 (AVX2), so the system OpenBLAS runs its Haswell kernels.  The cloud box is Genoa (AVX-512), so it runs the SkylakeX/Cooperlake kernels, which janr2 cannot run at all (`OPENBLAS_CORETYPE=SKYLAKEX` crashes here).  Both trees build `-march=native` with no vector math library, so our own per-row loops compute alike in vector body and scalar tail.  SUSPECT (read, not yet proven on the box): two forwards in `src/BasisSet/Imp/DeltaFit_IBS.C` cut their rows into a THREAD-COUNT-DEPENDENT partition, blk = ceil(npts/nthreads), one GEMM per block, against the file's own rule that every partition is fixed by npts: `ForwardDenseT` (ρ on the dense Φ table, line ~681) and the factored forward (line ~752).  Every other path (`GroupedAdjoint`, `GradForward`, `GradAdjoint`, `ForEachRowBatch`) is already fixed by npts.  The blocked forwards assume a row of Φ·D comes out with the same bits wherever it sits in the product.  BLAS does not promise that: edge tiles, a small-matrix path chosen from M·N·K (OpenBLAS has one on the AVX-512 kernels only) and Blaze's own size-based kernel choice all key on the block height.  It holds on janr2's kernels; it plausibly fails on Genoa at 7 threads (blk 1868; 3 and 4 threads give 4357 and 3268).  ρ moving by an ulp at some points leaves E_xc (ulp ~4e-16 Ha) bit-equal but moves an H element (ulp ~1e-18), which is the logged pattern.  FIX: cut both forwards on the fixed `kRowBatch` partition (`ForEachRowBatch` + `blasm::SlabProduct`, as `GradForward`'s dense branch), serial and threaded alike.  It moves the serial ρ by roundoff once (the serial path stops multiplying the whole table), so it needs a short sweep + anchordiff.  WHICH SHORT GATE CATCHES IT: none on janr2 can, since its kernels hide the defect; the cloud's threaded tiers are the detector (CLAUDE.md, thread rule), and this test is the gate there once green.  The structural catch is a review rule: no partition in a threaded reduction or forward may depend on the thread count (grep `/size_t(nthreads)`; after the fix there are none in `DeltaFit_IBS.C`) | lane S, after S3b's READY: make both forwards partition-fixed, short sweep + anchordiff, then a cloud run of this test (janr2 cannot confirm) · cloud log `~/Code/qchem6-runs/cloud/20261222-162235/main-1d842435a/LastTest.short.log` |
## ✅ O₂ triplet (GTH q6, valence_lowq_vb) does not converge on the molecular facade -- CLOSED 2026-12-22 (lane A, lane-a-o2q6)

**The row, verbatim:**

| [G7] **O₂ triplet (GTH q6, valence_lowq) does not converge on the molecular facade** (lane G S4, 2026-10-30) | DIIS, GDM and Ladder all hit 100 iterations and end non-aufbau; GDM stalls at [F,D] ≈ 4e-4.  CP2K converges the same basis/PP to −31.698101 in 16 steps (200 Ry) | add it to the SCF panel (P4), then diagnose in C1 · lane A |

**VERDICT: it does not reproduce on main 914700e1e (land141).**  The basis is `valence_lowq_vb`: plain `valence_lowq` has no O block (refused by
name), and CP2K's oracle deck transcribes `valence_lowq_vb` (`~/Code/cp2k-runs/O2/O2.r001.basis`, "SOLID2-VALENCE_LOWQ_VB").  On the molecule
facade, triplet, `.pp="gth-lda-valence"`, the SAD seed (the default; the core guess lands on an excited UHF state, M_DFT's note):

| model | accelerator | E (Ha) | iterations | minimum check |
|---|---|---|---|---|
| LDA (Dirac + VWN5) | DIIS / GDM / Ladder | −31.69766608 (all three) | 7 (default) | minimum |
| PADE | DIIS / GDM / Ladder | −31.69180986 (all three) | ~7 | minimum |

CP2K's oracle is LDA_X + LDA_C_VWN (not PADE: `O2.r001.inp`), GTH-PADE-q6, UKS triplet, R = 2.283 bohr, 200 Ry, PERIODIC NONE + MT Poisson,
converged in 16 steps to −31.698100634; ours at that geometry is −31.6977090, +0.39 mHa (CP2K's 200 Ry grid and MT box against our exact J
and Becke mesh; the table's −31.69766608 is at M_DFT's R = 2.282), gated at 1 mHa.  THE TIGHT ROUTE is PySCF (`scripts/pyscf_lowq_o2_oracle.py`:
UKS lda,vwn, exact J, gth-pade-q6, the same .bsd, (200, 590) grid): −31.69770836, 0.7 μHa from ours, gated at 1e-5.  `valence_lowq_sph` lands
136 mHa LOWER (−31.83339758), and PySCF agrees to 0.8 μHa (−31.83339681), min eig S 2.58e-3 in both codes: its restored diffuse O s / p shells
(42 functions against vb's 34).  Basis completeness, a model choice (pin 31), not a basis-file defect or a variational collapse.  WHAT FIXED IT is not bisected: between 2026-10-30 and today the SAD seed became the molecular default for open shells,
GDM's first iterate from a SAD seed was repaired (lane-a-floorlinear, 2026-12-07), the fit bases gained their D shells and the Coulomb route
moved to exact J (2026-11-27/28), and the minimum check steps off saddles (M3/M4, 2026-12-20).  No per-term FD gate was needed (pin 32a's
symptom, an SCF that will not settle, is absent).  Gates (ITMain, the short tier: ~1 s each): `LOWQVB_O2.LDA_M3_CP2K` (CP2K at 1 mHa,
iteration budget 15), `LOWQVB_O2.LDA_M3_MatchesPySCF` (1e-5), `LOWQVB_O2.LDA_M3_GDM_eqDefault` and `LOWQVB_O2.LDA_M3_Ladder_eqDefault` (each accelerator on the default's fixed point
at 1e-7).  Not a panel case: it converges in 7 iterations from the default seed, so it pins a number and a budget, not robustness.

## [G7] The RHF → UKS external check for DFT — ✅ CLOSED 2026-12-22 (lane A, lane-a-m5a-dft; MinimumCheckPlan M5 (a))

The row, verbatim:

| [G7] **The RHF → UKS external check is NOT run for DFT: the UnPolarized XC terms have no spin-polarising response** (lane A 2026-12-22, lane-a-m5 / land140; MinimumCheckPlan M5 (a)) | An UnPol molecule's `MinimumCheckExternal` row runs on HF only.  For a DFT model (PBE0 is the molecular default) it files "NOT checked" with the reason, because the UnPol LDA / GGA `ForDelta` (`PWTerms_XC.C`, `Vxc_DFT_GGA.C`) used to halve the total δ (silently dropping f↑↑ − f↑↓ for a triplet δ) and now THROW on a spin-resolved δ.  The operator, frame door and policy are built (`RotationKind::SpinPolarising`); only the XC kernel's spin channel is missing.  Oracle banked: H₂O dzvp PBE0 triplet 0.2723085136 (`scripts/m5_external_stability.py`). | Build the UnPol XC response to a spin-resolved δ (the spin kernel f↑↑ − f↑↓ at ζ = 0, LDA then GGA, its own FD gate), drop the throw, let `MoleculeCalculation::CheckMinimum` run CheckExternalSpin for DFT, gate H₂O PBE0 on 0.2723085136; the row then reads STABLE / UNSTABLE instead of NOT checked · `doc/MinimumCheckPlan.md` M5 · lane A |

VERDICT.  The UnPol LDA and GGA kernels were already spin-resolved: `tVxc_DFT::Linearise` fills f↑↑, f↑↓, f↓↑, f↓↓ at the ζ = 0 rasters
(VWN5 and libxc through their polarized forms, Slater by spin scaling), and `Libxc_GGA::EvaluateKernel` always calls libxc's POLARIZED fxc.
Only `ForDelta` collapsed the δ: it halved the total.  So the fix is to sample a spin-resolved δ per channel, exactly as a Polarized term
does (`PWTerms_XC.C`, `Vxc_DFT_GGA.C`), and the policy flag that filed "not checked" for DFT is deleted (every term now answers).

| H₂O dzvp, triplet λ (Ha) | ours (dense, UnPol run) | PySCF (`scripts/m5_external_stability.py`, grid 5) | rel |
|---|---|---|---|
| LDA (VWN5) | 0.2628503357 | 0.2628506665 | 1.3e-6 |
| PBE | 0.2566173118 | 0.2566183479 | 4.0e-6 |
| PBE0 | 0.2723077993 | 0.2723085136 | 2.6e-6 |

Second route (the atom, no PySCF basis twin): Ne LDA's UnPol external λ_min 0.520399722 equals the Polarized run's internal λ_min 0.5203996944
(3e-8, both Davidsons residual-limited).

Gates: UTResponse `OrbitalHessian.H2O_{LDA,PBE,PBE0}_SpinPolarisingRotationsOfAnUnPolarizedRunArePySCFsTripletRoots` (1e-5 relative, the
dense operator symmetric to 1e-9; replaces the refusal test), ITMain `DZVP_H2O.TheExternalCheckFindsPySCFsTripletRoot` (PBE0, the molecular
default; replaces `TheExternalCheckSaysItIsNotBuiltForAnUnPolarizedXCTerm`), `DZVP_H2O.PBE_RealToComplexIsStableByConstruction` (now also
PBE's triplet root), `SL_Ne.LDA_TheExternalCheck_eqPolarizedInternal`, `SL_Ne.LDA_TheMinimumCheckFindsAMinimum` (row 0 now STABLE).

## ✅ PES / run-setup remainders -- HARVESTED 2026-12-22 (lane B; checked against the tree on lane-b-solid-iterate over main 58026f6c9)

| **PES / run-setup remainders** (V-CALCNET steps 6–8 landed on lane B 2026-10-30; `doc/Records/CalcNetworkReview.md` §7) | LANDED: `SolidSetup` + `GaussianBasisRecipe` (the trim's one home, frozen at the reference), `MoleculeSetup`, `PotentialEnergySurface` with `SolidSession` / `MoleculeSession` (energy only, D carried block for block); (1)–(3) DONE 2026-10-30 (`Records/OpenWork_History5.md`): gate (c) on NaF Γ (`GPW_NaF.Γ_PathIsContinuous_Long`, which found and closed the per-geometry XC mesh row below), the Q3 refusal UT, the Löwdin carry (no lever: Si 41 vs 42, NaF 110 vs 96 carried iterations; default AO).  (4) DONE 2026-10-31 (`96421e74`): `SCFFailure` has its own module `qchem.SCFFailure`; `Calculation::Converge`/`Result` return `Outcome<Converged, SCFFailure>` (the molecular proof: Energy, EnergyTerms, IterationCount, Density); `PESFailure::scf` carries it -- REMAINDER: the molecular `Energy()`/`Density()`... accessors still sit beside the proof (pybind + GUI read them; moving them is the binding owner's call too), and `AtomCalculation` is still a bool; (6) D-ENV-TOL option A DONE 2026-10-31 (`fea23e1a`, CleanCode → H3).  OPEN: (5) molecular decks (7b); (7) the deck's vet loop now runs AFTER the run policy is installed (it ran under the previous policy before) -- moved nothing in the suite, only campaign decks use `vet` | (5) molecular decks, or the accessors onto the molecular proof (with the binding owner) · `doc/Records/CalcNetworkReview.md` §7 |

Verdict, item by item: (5) molecular decks: DONE by later work (the deck's `RunKind::Molecule`, `DeckRun.C` / `DeckFactory.C`, molecules
from `molecules.json`).  The atom "still a bool": DONE (`Calculation::Converge` / `Result` return `Outcome<Converged, SCFFailure>` for every
kind, the base's template method, V-FACADE-PARITY P3).  (7) the vet loop's order: MOOT (`basis.vet` is retired, refused by name in
`DeckJson.C`).  LIVE REMAINDER, kept as the stub in `OpenWork.md`: the molecular `Energy()` / `EnergyTerms()` beside the proof, read by
pybind's `qchem_bridge.cpp` and the GUI (the binding owner's call).

### The solid discards a Null accelerator's MEASURED [F,D] as NaN -- CLOSED 2026-12-23 (lane B, b1e14c33f)

Verdict: the Null special case is deleted; `lastCommutator` reads the row's [F,D] for every accelerator.  The one Null + LR gate (`GPW_Si.Γ_U_LMult_Kerker_Pulay_Cplx_LinearResponseUIsAFixedPoint_Panel`) keeps chi0, chi, U_0 1.2335285 and U_SC 1.2399454 eV identical to the printed digits; its noise line now prints a measured 1.2e-10 .. 2.0e-8 Ha (it said UNMEASURED) against gaps of ~0.07 Ha.  Short tier: 19 response lines gain a measured noise, every chi and U identical; 0 movers.

The row as it stood:

| **The solid discards a Null accelerator's MEASURED [F,D] as NaN** (lane B 2026-12-20, found in row 290's reader audit; controller: a row, not row 290's fix, which lands at 0 movers) | `SolidCalculation::IterateStage` (SolidCalculation.C ~:1740) sets `lastCommutator = NaN` whenever the stage accelerator is Null ("Null computes no [F,D]", 2026-09-27).  Stale: Null measures [F,D] (`OrbitalGradient`; the O₂ cold stage's Null rows read 4e-5), and since 769e6167f a row that measured none already carries NaN, so the special case only throws a real reading away.  It feeds (a) the state summary's `[F,D]` (printed only if finite: display) and (b) the response reference's eigenvalue noise (`IndependentResponse` / the LR loop, ~:4634 / :4683 → `Response::Reference`).  The noise enters NO χ formula: it gates the UNRESOLVED refusal (`gap <= noise`, Reference.C:94) and prints the "chi0 relative bound" noise/gap.  So removing it can only turn a Kerker/Pulay (Null) response into an UNRESOLVED refusal when its gap is under its last [F,D], or change report text. | Delete the Null branch (read `row.ValueOf("[F,D]")` for every accelerator).  Gates: `GPW_Si.Γ_U_LMult_Kerker_Pulay_Cplx_LinearResponseUIsAFixedPoint_Panel` (the one Null + LR gate in the suite; panel) and the `ResponsePolarizability.*` / `M_Response` unit gates (Ladder, unaffected: check 0 movers).  Judge by pin 10, never by refreshing: χ₀ and U_SC must be BIT-identical (the noise is not in the formula), and the refusal must stay open, i.e. the reported noise/gap bound must be ≪ 1 (Si Γ: gap ~0.1 Ha against [F,D] ~1e-7).  If U_SC moves at all, that is a defect, cross-checked against the finite-difference route (`GPW_Si.Γ_U_LMult_FiniteDifferencePlansComplexBlocks`'s FD-of-occupations) before anything else.  Campaign decks on Kerker/Pulay + LR (`decks/campaigns/NiO/*chi*`, `MnO/*chi*`, `CrossCode/*_G.json`) start printing a measured noise. |

## ✅ Non-Gaussian fallback raster ignored the field's sharpness -- CLOSED 2026-12-24 (lane S, lane-s-gridS4c4)

The row as filed:

· **The non-Gaussian fallback raster ignores the field's sharpness** (lane S, 2026-12-24, found by the S4c step 4 report gate).  A short local PP with no closed-Gaussian face is collocated on the block's floor ladder (`GPW_Evaluator::FallbackLevels`, GridOwnershipDesign D2 (a), since S4c step 3), sized by the orbitals alone (C αmax with `densityEcut` -1, so L0 4 Ha for Si SIPP_SR), never by the field (`LocalPPSharpness`).  On the Si GTH-LDA-q4 short, with its Gaussian face hidden, it misses the analytic matrix by rel 0.18 (`GPW.ANonGaussianShortFieldReportsTheFallbackRastersTolerances` prints it and does not gate it).  No production model reaches it today (every GTH is closed Gaussian), so no anchor moved.  Before step 3 the fallback used the run's own ladder.  NEXT: size the fallback per field (a ladder keyed by the field's sharpness, or the rigorous bound from `LocalPPSharpness`), then gate the printed rel at 1e-8 as `LocalPPShortAnalyticMatchesGrid_C3C4` does · `doc/Records/GridOwnershipDesign.md` S4c step 4 as built

VERDICT (controller 2026-12-24: "fix it now rather than log it ... a silent wrong number"; the miss came in with S4c step 3).  The fallback ladder
(`GPW_Evaluator::FallbackLevels`) is now sized by a RIGOROUS bound from the orbitals and the run's eps alone: its reference level is
`SpectralReach(2 alpha_max, 2 l_chi, PairRoutingEps)`, the larger of the two terms the static-field rule asks of the sharpest pair (its own
reach, and the harmonic p beta/(p+beta) < p against any field).  The field's sharpness enters only the ROUTING: every primitive pair is routed by
`StaticFieldRoute` at the field's stated `SpeciesRadialField::SharpnessQ` (new, non-hub, beside `CanSlopeQ`; `CanSharpnessQ` false = refused
with "-- To fix this, please state the field's sharpness"; no default).  Measured on the gate (Si SIPP_SR, the GTH-LDA-q4 short with its
Gaussian face hidden): L0 161 Ha (was 4), rel 1.3e-10 against the analytic short (was 0.18), the same plateau as
`LocalPPShortAnalyticMatchesGrid_C3C4` (1.3e-10).  Gate `GPW.ANonGaussianShortFieldIsIntegratedToEpsAndReportsItsRaster` at 1e-8, plus the
refusal and the run report's `fallbackRaster` / `fallbackFieldSharpness`.  With the ladder sized by bounds, `GpwFallbackRaster` keeps only
the r-grid registry: cutoffFactor, ladderFactor and rasterFields left the block and its key (they split the point's blocks under an AUTO
ball's "density ball x 2" reference).  No production model reaches the path (every GTH is closed Gaussian): no anchor moved.

## GDM's saved L-BFGS history: closed 2026-12-26 (lane A, [G7])

VERDICT.  The history a state file carries stays (2026-12-23/24).  Handing the standing GDM's own pairs to each raster-pilot round is not
built: once the round runs L-BFGS at all, the pairs add little.  User ruling 2026-12-26, "Yes, L-BFGS", to the controller's question "Should
L-BFGS become the default for pilot rounds, with the history reuse dropped (my recommendation), or should we keep PR-CG?"

MEASURED (main ff1a7d633, ten solids at kT = 0, nothing stated but the direction; one run per arm; gates [F,D] 1e-7 per occupied orbital and
drho 1e-7 per electron; the three arms' energies equal to 1e-10 Ha).  Iterations of the pilot rounds that ran GDM, "-" = a round that did not:

| System | PR-CG x Joint | L-BFGS x Joint, no history | L-BFGS x Joint, pairs handed over |
|---|---|---|---|
| O2 triplet, box | 84, 75 | 9, 5 | 9, 4 |
| LiCoO2 PBE+U Γ | 20, 8, 4 | 14, 5, 5 | 16, 7, 5 |
| Si k222 LDA | 5, 5, 5 | 4, 3, 3 | 4, 3, 2 |
| TiO2 rutile Γ | 7, 3, 3 | 7, 5, 1 | 7, 4, 1 |
| NaF k222 | 6, 4 | 5, 5 | 5, 4 |
| NaF Γ | 5, 5 | 5, 5 | 5, 2 |
| Si Γ LDA | 6, 5 | 6, 5 | 6, 4 |
| Si Γ PBE | 5 | 5 | 5 |
| Si atom, box | 8, -, - | 8, -, - | 8, -, - |
| Al Γ | 1, - | 1, - | 1, - |

L-BFGS without history against PR-CG: three systems fewer (O2 159 -> 14, LiCoO2 32 -> 24, Si k222 15 -> 10), seven equal; of 20 single
rounds 9 fewer, 8 equal, 3 more (TiO2 round 2 3 -> 5, LiCoO2 round 3 4 -> 5, NaF k222 round 2 4 -> 5).  The hand-over on top of it: NaF Γ
saves 3, O2 / Si k222 / TiO2 / NaF k222 / Si Γ LDA save 1 each, three equal, LiCoO2 loses 4.  Not measured: a smeared run (no GDM rung), a molecule or an atom
(their pilot rounds are carried stages and ran L-BFGS already).  Same-geometry restores are another stage and keep the 2026-12-24 rule.
Data: `~/Code/qchem6-runs/LiCoO2/lane-a-pilothistory/`; the dropped patch is branch `lane-a-pilothistory` 2258cf256, local, not landed.

THE ROW AS IT STOOD:

| [G7] **Save GDM's L-BFGS curvature history in the state file, so a restore does not start L-BFGS with no pairs** (user 2026-12-23, on the (c) ruling's "where it has no curvature history yet": "Does this indicate that we should be saving the history in save file?"; controller: plausibly yes, may collapse (c) into (a); owned by lane A, AFTER the (c) work on `lane-a-gdmdefault`) | THE IDEA: write the GDM rung's L-BFGS (s,y) pairs and the REFERENCE orbitals they are expressed against (the tangent space at the reference D) into the saved state.  A restore REUSES them only when its H matches the producer's: same geometry, grids and model.  Otherwise it DROPS them and files a policy row saying so (the producer-settings rule: a mismatch is reported, never used silently).  Cost on disk: m pairs x 2 (s and y) x nocc x nvirt per block, plus the reference orbitals (a saved state holds C already, so possibly free).  Roughly 2 x 8 x 5 x 19 doubles for H2O dzvp, tiny; to SIZE on the biggest vendored solid state (MnO k222, a block per k and spin; estimate tens of MB complex).  GATE: the two warm-restore facade tests (`CalculationFacade.ASameGeometryWarmRestoreStartsTheLadderOnItsGDMRung`: the H2O moved restore, budget 6, and the O atom, budget 4).  Does a carried history bring L-BFGS to PR-CG's warm counts or better?  If YES, the default might simplify to L-BFGS everywhere: that goes back to the USER, never changed by the lane.  ALSO ANSWER: is the history still useful after a RAISED-GRID restore (a changed but close H, e.g. a pilot's re-convergence or a coarse->fine restore)?  Measure both: carried history versus dropped history versus PR-CG.  The pairs hold the old H's curvature, which is close; the risk is a y that no longer matches the new gradient.  So L-BFGS's curvature check (s.y > 0) and a first-step comparison are the evidence.  Record: this row, then the shared notes.  **BUILT 2026-12-23 on `lane-a-gdmhistory` (292899b64), user ruling "Grid + small moves"**: format `qchem-state 2.1` `/gdmHistory` (pairs + the occupied frame, carried onto the new frame), policy `RestoredGDMHistory`, calibration `GDMHistoryMoveBound` 0.1 bohr.  ANSWERS (iterations, PR-CG / L-BFGS with history): raised grid H2O, O2, O2 imposed D2h 3 / 2, O atom radial 30->120 4 / 4, Si k222 Ecut 20->30 unpol 4 / 3 and pol 4 / 3 (L-BFGS WITHOUT history 6 / 4): the history survives a raised grid.  Moves: 0.02 bohr 6 / 6, 0.1 7 / 7, 0.3 7 / 9 (H2O dropped) and O2 stretched 0.3 7 / 9 carried: past 0.1 bohr it costs.  Disk: 17 frames (8 pairs) of n x nocc per block, +17..92% of a vendored state's file (MnO k222 +1.8 MB on 2.9, NiO k222 +5.1 on 6.4), TeF6 +217%.  REMAINDER: the default question ("L-BFGS everywhere" vs restored-with-history -> L-BFGS, else PR-CG) goes to the user with data.  TM OXIDE (2026-12-24, `~/Code/qchem6-runs/LiCoO2/lane-a-gdmhistory/`, LiCoO2 PBE+U Gamma kT 0, standalone GDM x Joint, producer L-BFGS 10 iterations with 8 pairs saved, restore Becke nRadial 100 -> 130): iterations PR-CG 7, L-BFGS with history 7, L-BFGS without 7 (the delta-rho gate binds); [F,D] per occupied orbital at iteration 2: 3.8e-7 / 9.1e-9 / 3.8e-7, minFD 1e-9 first met at iteration 7 / 5 / 6, final 4.0e-10 / 4.5e-11 / 3.3e-10; E equal to 1e-12.  So on a TM oxide the history buys the residual, not the count.  REMAINDER (controller review 2026-12-24, a6cd233ab): the start history is consumed at its FIRST restored stage, so a LATER restored stage (the raster pilot's re-convergence on raised rasters, `SolidCalculation::CalibrateRasters`, built `restored=true`) starts L-BFGS cold; hand it the standing accelerator's own `MakeGDMHistory()` (newer pairs than the file's) and measure the pilot rounds with and without.  **DEFAULT BUILT 2026-12-24 on `lane-a-lbfgsrestore` (594286c20), user ruling "Yes, use L-BFGS"**: a restored stage whose history `RestoredGDMHistory` KEEPS runs L-BFGS x Joint; dropped or absent, PR-CG x Joint; cold or carried, L-BFGS; a stated direction or partition wins (a stated PR-CG, or a partition other than the saver's, DROPS the history), every kind.  The history is judged first, the direction chosen from the answer (row `StageGDMDirection` names the branch).  LATE DROP (an occupied count moved between blocks at `HandOverAdopted`): the stage keeps L-BFGS, started cold, not PR-CG -- an electron moving between blocks means the restore is far from the answer, the regime L-BFGS was ruled for; the `RestoredGDMHistory` KEEP reason says so (controller agreed 2026-12-24).  Movers: the two warm-restore facade tests 99 -> 97 and 88 -> 86 summed iterations, and GPW_NaF.Γ_Imp_eqColdStart_Panel -2e-10 Ha at 37 iterations (its coarse and cold runs are digit-identical; the warm restore at the end now runs L-BFGS on the kept history: the intended effect).  The panel's GPW_MnO2 Kerker_Pulay -1e-10 Ha is NOT this change: it first differs at the smeared restored stage's first iterate (1e-11, before any accelerator step, a stage with no GDM), and its base log predates StateSink step 2's per-block saved scalar (1cf6f352e).  A PerBlock saver restored with nothing stated is DROPPED (the history is judged against the partition the stage WILL run, the rule's Joint from one constant `CalculationImp::StageGDMPartition`), so it runs PR-CG (controller review 2026-12-24; gates `GDMHistoryPolicy.*`, `CalculationFacade.APerBlockSavedGDMHistoryRestoredWithNothingStatedIsDroppedAndTheStageRunsPRCG`).  MnO AFM-II at kT 0 CANNOT carry a history (2026-12-24, `~/Code/qchem6-runs/MnO/lane-a-lbfgsrestore/`, the MnO_AFM2_free deck at kT 0 on the Ladder): the shared d level keeps D' non-idempotent (Tr D' 13 vs Tr D'^2 12.5), GDM declines every iteration, the stage stays on DIIS and caps at 150 ([F,D] 1.8e-5); no pairs are learned and the state has no `/gdmHistory`.  The production MnO / NiO decks are smeared (kT > 0 drops the history), so the default does not reach them. |

✅ **CLOSED 2026-12-27 (lane A, 1621ee1f7)**: the direction is resolved to ‖r‖ ≤ 0.3 |θ₁| before the step; N₂ HF 2.30 bohr (polarized) ends at -108.905346 Ha.  The row as it stood:

| [G7] **The step off a saddle can fail because the check stops at the FIRST negative θ₁, a poor direction: N₂ HF 2.30 bohr (polarized, DZVP) stays 8.9 mHa too high** (lane A 2026-12-27, found measuring the check's stop) | The check ends at θ₁ = -0.0014, ‖r‖ = 0.12 (true λ_min -0.058); the one trial at t = 0.1 raises E by 4.5 μHa, so NO step is taken and the stage stops on the saddle at -108.896458 Ha.  The GDM run of the same molecule had a better direction and reached -108.905346.  The printed reason ("the curvature is not the energy's, pin 32a") points the reader the wrong way.  NEXT: keep the verdict at the first negative θ₁, but before the step resolve the direction to ‖r‖ ≤ 0.3 \|θ₁\| (measured: 0-8 more applications, on saddles only); gate on this N₂ case. | `doc/Records/MinimumCheckDesign.md` §8.4 |

✅ **CLOSED 2026-12-27 (lane A, d1b6e6c78)**: the FLAT verdict, margin m = ‖[F,D]‖_F at the stop (`policy::ZeroModeMargin`), as information; rotations printed in words.  The row as it stood:

| [G7] **The minimum check calls a ZERO mode a saddle: open-shell B, C, O atoms (polarized HF)** (lane A 2026-12-27) | λ_min is 0 by symmetry (the open p shell turns freely); the check says "saddle" at -6e-7, -9e-10, -5e-10 Ha because `signMargin` = 0, tries a step and finds nothing lower.  O₂ singlet gives "undecided" or "saddle" by the start vector.  DERIVED 2026-12-27 (§8.7: m = ‖[F,D]‖_F at the stop; it separates all 68 zero modes from all 82 true saddles measured), not built: the wording is with the user.  NEXT: a verdict of its own ("flat to roundoff") with a margin DERIVED from the residual and the SCF's own convergence, not a fudge; the user sees a new verdict, so its wording goes to the user. | `doc/Records/MinimumCheckDesign.md` §8.4 |

✅ **CLOSED 2026-12-27 (lane A)**: (a) ruled "Leave it alone"; (b) the one-atom partition took the gates from ~2350 to ~775 s; (c) their claim now has two short fixed-D twins,
`GPW_LiBox.Γ_Uni_M2_Saved_FixedDMatchesCP2K` and `Γ_Uni_PADE_M2_Saved_FixedDMatchesCP2K` (~20 s and 2.1 GB each, serial): the cold gates' converged D, vendored as
`decks/states/Li_q3_box12_{LDA,PADE}.h5`, one step on raster x 10.55 (the producer's x 22 costs 45 s and 4.2 GB, and the two differ by 1.33 uHa).  Red on a perturbed operator:
C4 of Li q3 changed by 0.1% moves E 0.60 mHa, 12 times the 5e-5 gate.  What they cannot see (the SCF path, the pilot's raises and the derived tolerances) is stated at the
tests; the cold gates stay in the long tier (nightly) for it and own the two states.  The cold energies moved +1.1 nHa since the morning's run (-7.2857130714 -> -7.2857130702):
the magnitude screens derived from the target (35d46bef7, 1e-10 -> 2e-9); at 1e-10 the twin reads the old value to the last printed digit.  The row as it stood:

| [test cost] **The two LiBox M2 CP2K long gates ran at 55-92% of ctest's 3600 s cap (now 22%), so a loaded box timed them out** (controller 2026-12-19, land124) | `GPW_LiBox.Γ_M2_CP2K_Long` / `Γ_PADE_M2_CP2K_Long` took 1980 s (land123), 3298/3122 s (land122) and timed out at 3600 s on land124 with three other sweeps on the box; re-run alone at load ~9 they passed in 3126/3092 s with 0 movers (`~/Code/qchem6-runs/sweeps/LastTest.libox-rerun.land124.log`). Not a code regression. **ATTRIBUTED (controller 2026-12-27, nightly logs 12-17 8d10e704 vs 12-27 9b247ea7; 568 → 2376 s, the step is between the 12-17 and 12-18 nightlies, where land112's conditioning verdict landed):** (a) at pilot round 1 (raster x 10.55, t = 473 s) every raster term and the density ball MEET ε, but the conditioning verdict raises twice more, x 10.55 → 16.84 (its STABILITY arm: near-null shift 6.85e-2 Ha against gap / 4 = 1.36e-2) → 22 (its ACCURACY arm: Σ n_u\|δε_u\| 1.11e-4 against 1e-5), 1900 s of the 2376. The shift does fall with each raise (alias max 6.85e-2 → 4.20e-3 → 2.88e-4; Σ 1.92e-3 → 1.11e-4 → 7.5e-6), while the converged energy moves only 1.31e-6 and then 2.4e-8 Ha: on this case the accuracy arm overstates the energy error by about three orders. (CORRECTION: the first version of this row, a8b245917, read the density-ball pair's shift as the alias pair's and said the shift does not answer the raster; that was wrong.) (b) each raise rebuilds the periodic site partition (267 + 523 + 792 s, about 1690 competitor images per voxel) for a cell with ONE atom, whose share is 1 at every point. (a) RULED 2026-12-27 (user: "Leave it alone"): the conditioning verdict's accuracy arm stays as it is, no study. (b) DONE 2026-12-27 (lane A, 2e3295b37): a one-atom cell's share is 1 with no gather.  The two gates by name, side by side in one heavy slot as in the nightly: 785 / 765 s against 2376 / 2315 s, every energy and iteration count unchanged; the partition is under 1 s of it (was 1640 / 1600 s).  A cell with SEVERAL atoms still pays the full gather (about 1690 images per point in a box this size).  What is left of the 785 s: collocating the density 510 s, integrate-back 103 s, the pilot's audit 62 s; the pilot's rounds after the first SCF are most of it.  NEXT: the cheaper claim (a fixed-D twin on a vendored state, CLAUDE.md) or a stated per-test TIMEOUT with its reason, never a silent cap raise. Threading campaign (§4 G9) may move it. | land124 row in `doc/QueueCampaignPlan.md` |
✅ **CLOSED 2026-12-27 (lane S, lane-s-nan)**: a non-finite samp/τ row is a FAILED MEASUREMENT: counted apart, reported at the SCF's end ("NOT MEASURED in this SCF", run report `xcSamplingNotMeasured`), and never scales τ (`qchem.SamplerTightening`; `SamplerTightening.ANonFiniteRowIsAFailedMeasurementAndNeverScalesTau` fails on the old logic).  Not `NanMax` as the row proposed: a NaN worst would hide a finite over-target row of the same SCF, and has no size to tighten by.  An infinite row had been worse than a dropped one: 1/(1.5·∞) = 0 unset τ.
The file's other `std::max` / `std::min` on measured values: the minimum-check screen's smallest gap and the grid audit's max|ΔS| dropped a NaN and are fixed; the raster pilot's maxima read audits whose `MakeFold` and energy guard already throw on a NaN.  Left: `RunDiagnostics::HartreeFloor` (an energy trace, not an error) keeps a NaN only when it is the first row.  The row as it stood:

| **A solid drops a NaN sampling error when it keeps the SCF's worst one** (lane B 2026-12-27, qcMath review; controller: read, not run) | `SolidCalculation.C` keeps `samplingScfWorst=std::max(samplingScfWorst, *r)`, and `std::max(a, NaN)` returns a, so a broken ρ̃ sampler reading looks like no error.  `*r>1.0` just below is false for a NaN too, so "OVER TARGET" does not fire and the next stage does not tighten.  Matters more once lane B's qcMath stage lands: its Fourier error check then reports NaN where it gave 0 | `qchem::NanMax` for the worst, and write the over-target tests so a NaN counts as over; a unit test that a NaN row is reported · `src/Calculation/Imp/SolidCalculation.C` (`samplingScfWorst`, `samplingPending`) |

✅ **CLOSED 2026-12-27 (lane A, 2f6ed09d0): VWN's f_xc is not the slope of its own v_xc where one spin density is negative** (found by lane B's
qcAD review; the row itself was lane B's).

THE FIX.  For n_dn < 0 `GetVxc` reads the polarized point (n, 0) of the same total, so its slope along EITHER channel is dv^s/dn at zeta = +-1.
`GetFxc` answers that now, by Enzyme in (n, zeta): in (n_up, n_dn) the chain rule meets 0 x f''(1) = 0 x inf.  AT n_dn = 0, n_up > 0, the slope of
v_dn from above is infinite (v_dn moves as n_dn^(1/3)); every LDA answers the one from BELOW, the only finite one.  An exactly empty channel has
no density change to multiply it.

THE OTHER KERNELS.  Slater exchange: right.  libxc LDA: right to its own zeta threshold (1e-5 relative, Teter93 6e-4), and changed only AT zero.
PBE correlation (and PBEsol, LYP): the SAME fault, d v_dn / d rho_dn = 7e6 to -8e11 where nothing moves; exchange is clean.  A GGA record is
symmetric and the clamped slopes are not, so the clamp's slope sits beside it (`GGAKernel::moves`) and the response multiplies delta rho by it.
NOT fixed, inside libxc: how the EMPTY channel's own v moves with the live density at its threshold (PBE, PBEsol 1%, LYP the wrong sign).
A tiny POSITIVE minority below 1e-10 n keeps VWN's floor: 20x too small at 1e-12 n.  A floor-free form gave the same O2 response.

HOW MUCH IT MATTERED: nothing on any run measured.  The response samples rho from D, positive to roundoff, not a band-limited fit.

| run | points | negative | effect |
|---|---|---|---|
| O2 triplet, 16-bohr box, raster | 216000 | 84 (0.04%), 5e-14 electrons | U(O 2p) 9.4835757 -> 9.4835756 eV; chi 5e-10 |
| O2 triplet, 16-bohr box, Becke mesh | 16904 | 0 | none |
| NiO AFM-II, Γ, Becke mesh | 85056 | 0 | none |
| O2 relaxation, the seed's tolerance (`SizeFourierSampling`) | 49022 | 0 | none |
| Fe+, V+, Co+ radial, Slater High | 50 to 75 | 0 (Fe: 4 floored, 1.6e-33 electrons) | none |

THE MINIMUM CHECK.  Nickel's false saddle was measured under HF, which has no kernel.  The LDA Fe / Co / V checks without a verdict are
bit-identical before and after, and HF fails the same way: the solver, not the kernel.  Not measured: a PBE response, a k-mesh, a surface.

The row as it stood:

· **VWN's f_xc is not the slope of its own v_xc where one spin density rings negative: +3.4e5 where the potential moves by −0.04** (lane B 2026-12-27, found by the qcAD review's independent read, then measured).  For n↓ < 0 `VWN_Correlation::GetVxc` evaluates at the fully polarized point (n, 0) of the same total, so it moves with n↓ only through n.  `GetFxc` floors the minority to 1e-10 n instead (`VWN_KernelPoint`), where f''(ζ) ~ (1−ζ)^(−2/3) is huge.  Measured at (n↑, n↓) = (n+δ, −δ), any δ, f↓↓ against the finite difference of v↓: n = 1: 3.4e5 / −0.041; n = 0.01: 1.7e7 / −2.9; n = 1e-4: 6.5e8 / −145; f↑↓ is wrong by a factor of 10 too.  It is reachable: `PWTerms_XC.C` `Linearise` evaluates the kernel at every raster point, and a band-limited spin density rings below zero in the vacuum and near a fully polarized atom.  So a polarized linear response (Hubbard U, dielectric, Hessian) can be wrong or ill-conditioned there; how much on a real system is NOT measured.  `XCKernel.VWN_FxcIsFiniteAtFullPolarization` checks only that the value is finite.  `Libxc_LDA::GetFxc` answers the slope of its own clamp, which is the rule in `ExchangeFunctional.C`.  Next: for a negative channel return the derivative of `GetVxc` as coded, gate it with the finite difference on both sides of n↓ = 0, then compare one polarized response (NiO or O₂ in a box) before and after · `src/Hamiltonian/Internal/Imp/VWN_Correlation.C` · fits lane A (linear response)

## autoTrim REMOVES AN OCCUPIED CHANNEL: refused at setup (lane S, 2026-12-27, `188eccc06`)

The row as it stood:

| **autoTrim REMOVES AN OCCUPIED CHANNEL, silently: a 4 Ha model change** (lane S 2026-12-17, the LiCoO₂ PBE+U k222 TZV2P trim run on the cloud box, licoo2-tzv2p-trim) | `basis.autoTrim` (pin 22's vet-stage trim) drops whole LMultiplets, and a MOLOPT contraction's s LMultiplet carries ALL its exponents: it removed Li l=0 {7.13, 1.98, 0.61, 0.105, 0.038} from every site, i.e. EVERY Li s function, under a q3 pseudopotential whose pseudo-atom occupies 1s² 2s¹.  min eig S rose 1.4e-6 -> 2.5e-5, and the answer moved 4.08 Ha (cold stage -180.9377 vs -185.0211 untrimmed; gap 94 -> 0.37 mHa; first iterate -57.96 vs -173.6), with NO refusal -- a user who follows CLAUDE.md's "trim the basis" advice gets a wrong number.  A stated `basis.trim` cannot help: it names a Contraction's l (LMultipletTrim::Removes matches the whole exponent set), never one primitive inside it. | Ranked ABOVE the GDM-freeze row.  TZV2P-MOLOPT is GENERALLY contracted (Li: 4 s contractions over ONE shared set of 5 exponents, 2 p over 5, 1 d; Co: 4 s over 6), so every primitive is in every contraction and a primitive trim can never work on this family.  The NATURAL fix shape: trim by CONTRACTION within an LMultiplet, not by exponent set -- drop the contraction(s) carrying the small-eigenvalue directions of S (the vet already holds those eigenvectors, so it can rank contractions by their weight in them), keep at least one contraction in any channel the pseudo-atom occupies, and otherwise REFUSE with the reason.  Other shapes still open (a ruling may be needed): uncontract before trimming, or REFUSE a trim that empties an l the site's pseudo-atom occupies (the reason named, pin 31: a model choice the code must not make silently).  Gate: the LiCoO₂ TZV2P deck's trim, or any cell whose trim would empty an occupied l · console ~/Code/qchem6-runs/cloud/20261217-122109/licoo2-tzv2p-trim |

**CLOSED in its first half: refused.**  Policy `BasisTrim` (`qchem.BasisTrimPolicy`): the vet loop's trim, judged pass by pass before the
trimmed basis is built, and a stated `basis.trim` may not take an atom's last function of an l that the pseudo-atom occupies at the run's q.
The radial atom's `atom.ltrim` that uses up its exponent list is refused too: it was an assert, dead in Release.  A molecule has no trim.
An l the atom does not occupy may still go whole, and an occupied l the file never held is not the trim's doing.

- Gates, all three failing on the code before: `SolidSetup.AnAutoTrimThatEmptiesAnOccupiedChannelIsRefused` (one Li, bcc, TZV2P-MOLOPT,
  k222, orthoTol 1e-3; the old code went from min eig S 2.56e-6 to 1.06e-2 by removing every s), `SolidSetup.AStatedTrimMayEmptyOnlyAnUnoccupiedChannel`,
  `AtomSetup.AnLtrimThatUsesUpTheExponentListIsRefused`.
- Decks: `rundeck --check` on the 16 decks that trim.  14 pass with a trim; two are now refused, both this row's own LiCoO2 case:
  `decks/campaigns/Voltage/LiCoO2_U332_k222_TZV2P_trim.json` and `..._trim_eps147.json`.  The first one's energy effect is the 4.08 Ha above.
  BOTH REMOVED at land174 (controller 2026-12-27): diagnostic variants of 2026-12-17 and 12-21 for GDM rows, on a model with no Li s function;
  `Deck.EveryOtherShippedCampaignDeckVets` went red on them.  Their text is in git at 459cec6df; the untrimmed deck stays.
  Their numbers were never a model anyone wanted.
- Known consequence: the GUI's Contraction what-if resolves the deck's setup, so a deck whose autoTrim is refused shows the refusal, not the table.

The second half, trimming by contraction, stays in `doc/OpenWork.md` with its measurement and waits for a ruling.
✅ **CLOSED 2026-12-27 (lane A): the minimum check gave NO verdict on many heavy atoms** (41 atom checks at the 60-application cap, four one-electron ions
undecided).  The start vector, not the preconditioner: its random part held steep-core rotations (gaps to 1e7 Ha) at the soft ones' weight, so Xe LDA
started at 6.9e4 Ha and needed 130 applications.  The part is now weighted by min(1, 1 Ha / gap): 11 applications on average, and 8.7 against 20.8 on the checks that
already converged.  The ions: on the whole space the inclusion bound alone proves the sign.  All 273 atom checks give a verdict.  Record:
`doc/Records/MinimumCheckDesign.md` §9.  Left open there: stretched N2 LDA's asymmetric Hessian.

## Trim by CONTRACTION: a deck names one, autoTrim refuses a cut that would take several (lane S, 2026-12-27, `42645ec2a`)

The row as it stood, with its measurements:

| **Trim by CONTRACTION: autoTrim cannot thin a generally contracted basis, it can only refuse** (was "autoTrim REMOVES AN OCCUPIED CHANNEL, silently"; the refusal is in, lane S 2026-12-27, `188eccc06`, record in `doc/Records/OpenWork_History5.md`) | A trim names (element, l, exponents), and every MOLOPT contraction of one element and l shares ONE exponent set, so the only s cut is all of them: LiCoO₂ TZV2P with `autoTrim` is now refused and has no trimmed basis at all.  MEASURED at setup level (pivoted-Cholesky drops at orthoTol, one contraction cut per pass on every site of the element, the last contraction of an occupied l protected): **LiCoO₂ k222** min eig S 1.40e-6 at (½,0,0); the 6 directions below 1e-5 are Li s (s2 0.49, s3 0.38, s1 0.12), the 25 below 1e-4 are Li p1 0.56 + Li s 0.24.  At 1e-5 cutting Li s2 ALONE gives 2.49e-5, the same min eig S the whole-channel cut reached; at 1e-4 Li p1 + s2 give 1.57e-4; 3 of 4 Li s stay.  **Li bcc k666** 1.78e-6 at (½,½,½), again Li s; at 1e-5 cutting s2 gives 1.12e-3, at 1e-4 cutting s3 gives 5.52e-3.  **CoO₂ k222** 2.58e-4: nothing to cut at 1e-5 or 1e-4; at 1e-3 one Co p of 3.  What a cut function loses (its norm² outside the kept span, worst k): Li s2 5.7e-4 (LiCoO₂), 8.3e-3 (Li bcc); Li s3 4.3e-3; Li p1 7.8e-4; Co p2 5.1e-3.  RULE COMPARED: "raise min eig S most" cut Li s1 (6.8e-3, 12 x the loss of s2 for the same min eig S) and Co p1 (2.9e-2 against 5.1e-3), so it is the worse rule.  **ENERGY (lane S 2026-12-27; Li bcc, one contraction left out of the file, E minus E of the whole basis, same stated grids, eps 1e-5, FD kT 0.0025; lost norm² at the worst k beside it):** k444: s1 +199.7 mHa (6.0e-2), s2 **+3.76** (8.9e-3), s3 **+0.027** (3.1e-3), s4 +0.13 (0.45), p1 +2.69 (0.95), p2 +0.35 (0.75); k222: s1 +43.5 (1.0e-2), s2 +1.47 (6.2e-4), s3 +0.029 (1.1e-3), s4 +0.10 (0.24), p1 +82.3 (0.95), p2 +2.07 (0.75).  **The lost norm does NOT predict the cost**: energy per unit of lost norm spans a factor ~10⁴, and at k222 it ranks s3 worse than s2, which costs 50 x more.  s1 and s2 carry the 1s core, where a small loss is dear.  **What ranked the three near-dependent s (s1, s2, s3) rightly: the FREE pseudo-atom without the contraction** (Li q3, LDA, radial, `li_atom_cut.py`): s1 5096, s2 218, s3 13.8, s4 1.1 mHa.  An order, not a size: the crystal pays 25 to 500 x less, since the neighbours fill in; and it swaps s3 and s4 | **RULING NEEDED (which functions a trim may remove is a model choice).**  Lane S recommends: (1) a trim names ONE contraction (element, l, its number in the file), in `autoTrim` and in a stated `basis.trim`; an uncontracted basis behaves as now; (2) **CHANGED by the energies**: NOT the contraction with the most weight in the directions below orthoTol (it cuts Li s2 at 1e-5, 3.8 mHa = 0.10 eV per Li atom), but, among the contractions whose removal clears them, the one the free pseudo-atom misses least (Li s3, 0.03 mHa).  Open in that rule: an l the atom does not occupy (Li p1 in LiCoO₂ at 1e-4) has no atomic price, so there it warns or refuses; (3) in an occupied l it keeps at least as many contractions as the atom occupies manifolds of that l (Li q3 1s² 2s¹: two s), else it refuses.  ⚠ The cut depends on the cell (Li s2 in LiCoO₂, s3 in Li metal at 1e-4, none in CoO₂), so a voltage or any energy DIFFERENCE must state one trim for all its phases, never autoTrim each: the run should say so.  NOT measured: LiCoO₂ energies (its k222 TZV2P run peaks at 15.6 to 17.2 GB, too big for janr2).  There each of s1, s2, s3 cut alone gives the same min eig S, 2.49e-5, and s3 loses the least norm (2.1e-4) · probe and logs `~/Code/qchem6-runs/LiCoO2/trimprobe/`; decks, bases, states, logs `~/Code/qchem6-runs/Li/trimcost/` |

**RULED (user 2026-12-27):** a deck may name the single contraction to drop; the automatic trim refuses whenever it would have to remove several at
once, and lists the candidates.  No automatic choice: the ranking has been tested on lithium only.

**CLOSED.**  `basis.trim` takes `{"el": "Li", "l": "s", "contraction": 2}` (the earlier `Z` / `l` / `alpha` form reads as before).  The number counts the
contractions of that l in the element's block, from 1; the reader decorator (`TrimmingReader`) counts, so every client agrees.  Policy `BasisTrim`
(`JudgeStatedTrim`, `JudgeAutoTrimCut`): an unknown number is refused with the ones that exist; an autoTrim cut that several contractions share is
refused, occupied l or not, with min eig S and the AO drops left after each cut alone and the deck line to state; the occupied-channel refusal holds
for the numbered form; a stated trim that leaves an occupied l fewer contractions than the atom has occupied levels of it WARNS.  The restart
fingerprint tells the cuts apart by the saved coefficients, so it needed no change.  The Contraction what-if lists each contraction (it had merged
those that share exponents), and its autoTrim reference says when autoTrim would refuse (`autoTrimRefused`).

- Gates (setup level, no SCF), red on the code before: `Deck.ABasisTrimNamesOneContractionByItsNumberInTheFile` (each number against a file with
  those lines deleted, and the fingerprint), `Deck.ABasisTrimThatNamesNoContractionIsRefusedWithTheOnesThatExist`,
  `Deck.ANumberedTrimKeepsAnOccupiedLAndWarnsBelowItsOccupiedLevels`, `Deck.AnAutoTrimThatWouldTakeSeveralContractionsAtOnceIsRefusedWithTheCandidates`
  (an unoccupied p pair was accepted before).  `Deck.TheContractionTableListsEachContractionAndSaysWhenAutoTrimWouldRefuse` uses fields that are new.

## Molecular point-group detection needed exact axes ✅ 2026-12-28 (lane B, the qcSymmetry review, branch `lane-b-symmetry-review`)

The row, verbatim: | [G3] **Molecular point-group detection needs EXACT axes from the eigensolver** (lane B, 2026-12-22, found by the qcMath review's M10) | `ClassifyTop` takes the principal axes from `SymEigen3`, and the ops are then matched against them EXACTLY.  M10's first cut rotated an already-diagonal inertia tensor (roundoff off-diagonals) by ~1e-17 rad, and nine H2O SALC / folded-XC / fold-audit tests failed with "block 0 is not under op 1" (log `~/Code/qchem6-runs/laneB-blocked/LastTest.short.review-math-M1011-fail9.log`).  M10b restored a roundoff stop, so nothing fails today; but a molecule PLACED a roundoff off its principal frame reaches the same failure with no solver change | a unit test that rotates H2O by ~1e-14 rad and expects the same group and the same irrep blocks; then the fix with `symmetryTol` (ops matched within the Cartesian tolerance, not exactly), owned by the qcSymmetry module review · M10b's commit message (c5df42ac5) |

Closed by the exact frame: `AxisFrame` is orthonormal by construction, the operations are built in it and each is tested on the atoms within the tolerance, so nothing is compared exactly.
Gates: `SALC.ATurnOfARoundoffChangesNoBlock` (water turned by 1e-17 to 1e-5 rad about four axes: the same group and the same irrep on every column) and
`SALC.AMoleculeInAnyOrientationHasBlocksThatSpanItsBasis` (seven molecules, sixty orientations each).

## An exact-J or HF run refused by its seed's fit file: closed 2026-12-30 (lane H, 778edfd03)

The row, verbatim: · **An exact-J or HF run is refused for an element A1 does not cover (I, W, U), by its SEED** (lane H 2026-12-30, record `doc/Records/GeneratedFitBasis.md` §13) | `coulomb.route "Exact"` on I₂, WF₆ and UF₆ stops with "element I (Z=53) has no entry in ... A1_coul.bsd".  The SAD seed's LDA sibling (`MoleculeCalculation.C`, `SeedSibling`) names its Hartree choice `delta` but leaves `.fit` unset and hands an empty fit slot, so the library reads A1.  Seen on exact-J LDA; HF seeds through the same code, not run | state `CoulombFit::Delta` there, as the variable's name says (or the run's own fit), and gate exact J on I₂; every HF and exact-J molecule's seed moves, so judge the iteration counts.  Way round today: restart from a fitted run's saved state.

Closed as the row proposed: `SeedSibling` states `CoulombFit::Delta`, so no fit file is read.  Gate: `MoleculeSetup.AnExactJRunSeedsAnElementNoFitFileCovers` (a tungsten molecule, exact-J LDA and HF; both fail without the fix).
Exact J from the cold start then converges on I₂, WF₆ and UF₆ (`doc/Records/GeneratedFitBasis.md` §14).

## The Coulomb fit's measured error on a basis with a contraction of several l (✅ 2026-12-31, lane H, 515f22a9d)

**What was wrong.**  `HermiteDensity` (the exact Hartree energy of a density, since 2026-12-29) took the l of a contraction from its first function.  A Cartesian contraction with several l on one
radial (SP, SPD) was then treated as s, and its p and d parts were lost.  Found by reading, while moving it to the function list of the engine design.

**What it touched.**  Only the MEASURED error of a Gaussian Coulomb fit: the log's fit/eps, the `CoulombFitResidual` warning and the error table.  The run's energy does not use it.
Spherical functions were right: there each l is its own entry.

**Who could meet it.**
- No shipped orbital basis: a scan of all 37 `.bsd` files in the repo (every contraction's label) finds several l only in the fit files A1, A2, `cd` and `x`.  `valgen` and the Exchange import write one l per contraction.
- A user's own `.bsd`, in Cartesian functions, whose SP contractions are single primitives or have equal s and p coefficients: yes.  An SP contraction with different coefficients (the Pople sets)
  is refused by the reader.
- Seen in a run: H2O LDA, the same exponents written as SP and as separate S and P.  Both give -75.7241443901 Ha in 7 iterations.  The reported fit error was 30.4 Ha for SP and 1.86e-4 Ha for the
  separate form; with the fix both give 1.86e-4 Ha.  Decks and logs: `~/Code/qchem6-runs/Q2/engine/` (`H2O_o_sp`, `H2O_o_split`).

**The fix and the gate.**  The degree is the highest of the contraction's monomials.  `HartreeExpansion.AContractionOfSeveralLIsTheFourCentreHartreeEnergy` compares with the four-centre J on
`A2_coul` used as an orbital basis; with the old line put back it fails, 53.37 against 81.26.
## The seed's projection on a generated Coulomb fit (✅ 2026-12-31, lane H, landed as land193)

The row, verbatim: | [G2] **The seed's projection on a generated Coulomb fit runs on one thread and repeats its exponentials** (lane H 2026-12-30) | the first density refresh of CH₄ PP at ε = 1e-4 takes 1.6 s of a 6.8 s run (A2's refreshes: 0.15 s in all); TeF₆'s refreshes take 2.1 s more than A2's.  Profile of CH₄: `NumericCD::CoulombWith` → `ConstrainedFF::ProjectField` → a mesh integral of the seed's field times every fit function, point by point, serial; each contracted function evaluates all its primitives' exponentials, although an atom's generated functions share one exponent list | thread the point loop (the same bits at any thread count), and evaluate each shared exponential once per atom and point.  Gate: the projection against today's to roundoff; then re-time the three molecules (`~/Code/qchem6-runs/Q2/loosefit/retime.py`, 6 min).  Record: §15 |

Done as the row proposed: one exponential per primitive of an atom, and the points in blocks over the threads.  First density refresh at ε = 1e-4, 4 threads: H₂O 0.46 → 0.05 s, CH₄ 1.35 → 0.07 s, TeF₆ 2.24 → 0.19 s.
Whole runs, together with lane S's parity skip in ⟨ab|c⟩: `doc/Records/GeneratedFitBasis.md` §15, "Measured (lane H 2026-12-31 ...)".

## The multiplets of an SP contraction (✅ 2026-12-31, lane B)

**What was wrong.**  `GetAoLMultiplets` lists the functions of a basis as sets of one l on one atom.  An SP contraction has an s and three p functions on one radial.  Both makers of the list (`PG_Cart/Imp/Symmetry.C`,
`PG_Spherical/Imp/Symmetry.C`) cut it where the radial changes, so SP came out as one set of four functions, and its `L()` was the l of the first one: 0.  Found by the check that a set has one degree, new in the rotation-class
step: `SolidSetup.ThePeriodicA1FittedPotentialCellRefusesGDMAndTheLadder` was refused.  It is the same mistake as the one in `HermiteDensity` (above, lane H), in another place.

**Who read l = 0 for a p function.**

| Reader | What it does with l | Could a result be wrong? |
|---|---|---|
| `Hubbard_U`, choosing a manifold | takes the sets of the stated l | yes: a p manifold left out the p functions of an SP contraction, or was refused when there were no others |
| `GPW_Evaluator::PPMeshParams` and the fallback raster (`OrbitalTopL`) | the top l sizes a mesh | yes: too coarse if no other set of the basis has p or higher.  Both serve pseudopotentials without a closed Gaussian form |
| `PrimitivePairSpectrum`, for the near-null check of the pair routing | the degree of a pair | the check could keep a tolerance that it should tighten |
| the trim and the conditioning report of a crystal (`Lattice/Imp/BasisSet.C`) | names what to drop, by element and l | yes: the trim could name the wrong contraction |
| `basis.functions` in the run report | labels a function | the label only: l = 0, no name |
| the grid audits | name the function of the largest error | the name only |
| a saved state | l and the number of functions of each set, compared on a restart | no; but a state saved on such a basis before today is refused now |

Right all along: how the functions turn under an operation (the matrix of the four functions together is the same), hence every symmetry-adapted basis, imposed symmetry and Bloch phase; and the spherical view, which passes s and p
through as they are.  `scf.basisUsage` pairs its rows with `basis.functions` by irrep and index, which did not change.

**Who could meet it.**  No shipped orbital basis: only the fit files (`A1_*`, `A2_*`, `cd`, `x`) have SP contractions.  Of the fits only the periodic A1 set gives such a list, and there only the exponents and the operation matrices are
read.  A user's own `.bsd` with SP contractions of one primitive, or with equal s and p coefficients, could; the reader refuses the others, and the Exchange import writes S and P apart.  So no number of ours was wrong.

**The gates.**  `Gaussian94Reader.AnSPContractionIsAnSAndAPMultiplet` (both kinds, and a mirror that exchanges two atoms); `CalculationFacade.AnSPContractionAndItsTwoPartsGiveTheSameTablesAndEnergy` (H2O from a file with SP and from one
with S and P: the same `basis.functions`, the same usage to 1e-6 and the same energy to 1e-9, free and imposed).

## A molecule's full point group (✅ 2026-12-31, lane B)

The row, as it stood in OpenWork §2:

| [G3] **A molecule's FULL point group as a `Group`** (lane H, Group-face step 2, controller ruling 2026-11-20) | `Molecule::MakeSymmetry` issues the ABELIAN subgroup of the point group (the user's 2026-11-19 ruling: a molecule's G_target is the abelian subgroup today).  The full group is out of reach: `DetectPointGroup` returns a SUMMARY (symbol, axes, counts), and the only op list is `BuildAbelianGroup`'s.  Meanwhile the issued group NAMES itself as what it is (user, 2026-11-20), e.g. "D2h (abelian subgroup of D6h)", "C2v (abelian subgroup of C∞v)", in `Describe()`, so no report passes it off as the full group.  The admission is unaffected (a finite group contains neither T nor O(3)), but the §7 symmetriser and step 6 (`IsInvariantUnder`) will want every element of C3v, Td, Oh, Ih, … | enumerate the full point group's ops in `qcSymmetry`; the linear groups are EXACT generators, not a list: C∞v = `AxialRotations` + one σv, D∞h = those + the inversion i, all already in the `Generator` record, so they can be issued exactly once this row lands, then `Molecule::MakeSymmetry` issues it; gate: |G| = the Schoenflies order for a panel (H2O, NH3, CH4, SF6, C60 fragment, CO2) · lane H Group-face design note §8 |

**Done** with design 3 of `SymmetryClientsPlan.md`: `StructureSymmetry::Detect(species, positions, tol)` lists every operation of a molecule's point group, and `MakeGroup` gives the group itself.  A linear molecule's is defined by generators, C∞v or D∞h
(`SymmetricLineGroup`).  `Molecule::MakeSymmetry` issues it, so `Describe()` says "D∞h" where it said "D2h (abelian subgroup of D∞h)": the clause of 2026-11-20 named a group that was only part of the molecule's own.  What a run IMPOSES on a molecule is still
the abelian subgroup.

**The gate**: |G| is the Schoenflies order for H2O, NH3, CH4, SF6, benzene, staggered ethane and an icosahedron (`StructureSymmetry.AMoleculesOperationsAreTheWholeGroup`); CO and CO2 against their generators (`ALinearMoleculesGroupHoldsEveryTurn`).
## ✅ The Coulomb fit on libcint, and spherical symmetry blocks on libcint (lane H, engine step 4, 2026-12-31)

`doc/Records/IntegralEngineDesign.md` step 4.  The three rows, verbatim (the second stays open in a shorter form):

| [G3] **Spherical SALC S3b** | libcint-spherical extractor, the one empty grid cell | match libcint's real-harmonic order/normalisation · `OldPlans/SphericalSALCPlan.md` |

· **The Coulomb fit refuses the libcint engine** (lane H 2026-12-26; split from the row below).  **Ruled 2026-12-29** (user: *"We want our MnD code and libCint to be easily interchangeable.  In other words we should exercise both ways."*).  Controller's reading: the DFT route takes either engine by the existing `engine` key, every integral family is unit-tested engine against engine, and one fast SCF per family runs on both and agrees to roundoff.  Order: lane H, after the generated fit set's wiring (step 4c) and lane S's `BasisSet_DFT` stage A.  It also opens fit l > 6 on libcint (the row "Fit functions beyond l = 6").  `CoulombFitFromFile` throws because `PG_LibCint` was built for Hartree-Fock only; the integrals exist.  **Lifting that refusal alone is not enough** (lane H 2026-12-30): `MoleculeCalculation.C` builds the fit for MnD whatever the deck's `engine` says (`MakeCoulombFit` passes `Engine::MnD`, and the slot is filled only when the engine is MnD), so libcint orbitals would meet an MnD fit; both must read the deck's engine.  And libcint blocks have no closed-form pseudopotential integrals, so those terms would go onto a mesh: `engine: LibCint` with a pseudopotential in a density model is refused by name until they are in.  IN WORK: lane H, `lane-h-libcint-dft` (integrals and blocks, then the policy layer, the pseudopotential integrals, speed).  NEXT: `PG_LibCint::Orbital_IBS` derives the DFT mixin, a libcint `EFit_IBS` is added (the charges and the cross metric (k|l') are missing), then the spherical 2- and 3-centre builders.  The set then inherits `BasisSet_DFTImp`, and the setup refusal `MoleculeBasisDFT` lifts by itself (it asks the set class).  No hub change expected.  The full list: `doc/Records/GeneratedFitBasis.md` §5.

· **libcint: a primitive-level oracle now, a full engine later** (interchangeable engines ruled 2026-12-29, the row above; the DFT Coulomb fit comes first, the pullbacks after; was "The libcint engine has no geometry pullbacks", lane H 2026-11-11; user ruling 2026-11-19: *"Yes eventually … if we want to make full libCint engine support as one sprint later, that is fine.  I would think libCint would a good *unit* test level oracle for all out force calculations"*, and *"the lattice sums should engine neutral (SOLID::DIP).  If the raw force integrals are confirmed correct for both MnD and libCint engines, then inject either engine into the lattice sums is clearly proves nothing new."*).  The oracle belongs at the PRIMITIVE level.  Already libcint-gated (`M_GeometryDerivatives.C`): overlap / kinetic / nuclear, the 3-centre Coulomb and its metric (Coulomb fit, which also covers the long-range local PP), HF ERI4 J/K.  ✅ DONE 2026-11-19 (lane H 0bf6a0dea: `M_GeometryDerivatives.C`, r⁰/r²/r⁴ vs `int3c1e_ip1` 4.7e-14 on |F| ≤ 3.8; 54 KB projectors l 0..2 vs `int1e_ipovlp` 1.2e-15; tolerance 1e-11 relative, no Boys function): libcint GRADIENT gates for the two primitives lane B moved to Enzyme 2026-11-13 (b314a325c) that are FD-gated only: the 3-centre overlap with the r²ⁿ operator (short local PP; libcint `int3c1e_ip1`) and the projector overlap `KetGradient` (KB nonlocal).  Their values already agree with libcint.  **The engine is a USER KNOB** (user 2026-11-21, *"libCint versus our MnD should be a user knob"*): TODAY the deck has `molecule.basis.engine` (`MnD` | `LibCint`, `RunOptions::Molecule::engine`); a solid has no engine key, because today only MnD realizes the lattice face (a gap, not the design: the row below makes the engines substitutable).  NEXT: (a) a solid `engine` key over the same `kEngine` names, once the row below lands; (b) until the sprint below, a geometry run with `engine: LibCint` is REFUSED under `policy` (no pullbacks), never a silent MnD substitution.  LATER (one sprint): full libcint engine support: `.engine=LibCint` blocks answer the pullback faces so a geometry run can use the faster engine, plus spherical Gaussians through libcint (the open "Spherical SALC S3b" row).  Not wanted: a libcint lattice-sum oracle (the lattice code is engine-neutral, so it would prove nothing new) · `doc/GeometryOptimizationPlan.md` §15 item 3

## The GUI takes the symmetry from `StructureSymmetry` (✅ 2026-12-31, lane G)

The row as it stood:

| **The GUI takes the symmetry from `StructureSymmetry`, and a field for the CIF tolerance** (lane G; user 2026-12-31: *"0.01A default is fine.  But it should also be exposed as an advanced user knob."*) | `pybind/qchem_bridge.cpp` calls `DetectPointGroup` and `SpaceGroup::Detect`, which are gone, so it does not compile.  Next action: the two calls through `StructureSymmetry::Detect` (`PointGroupName()` also names a crystal's class, so the matrices W need not cross the bridge), then `CrystalFiles::ImportOptions::symmetryToleranceAngstrom` as an advanced field of the import | `doc/SymmetryClientsPlan.md` §3 |

**Built.**  Only `pybind/` changed in this repo.
- `qcb_point_group` and `qcb_space_group` ask `StructureSymmetry::Detect`.  `space_group` returns the class name, the order and whether any operation has a fractional translation; the matrices W no longer cross the bridge.  It takes site moments, and its tolerance is a length in bohr (it was a fraction of the cell).
- Both tolerance defaults are read from `RunOptions::symmetryTol` (1e-4 bohr), so the GUI names the group a run finds.  For a molecule that is a change, from a typed-in 1e-3 (controller's decision, 2026-12-31): a slightly distorted molecule can now show a smaller group.
- The materials op `import` takes an optional `symmetryToleranceAngstrom`, and the op `importOptions` gives the library's default, 0.01 Å.  In qchem-GUI it is File > "Import crystal, advanced…".  It changes the warning only, never the structure.

**Checked.**  `Pybind.CellMatrices`, 15 cases: names and orders of triclinic, hexagonal, hcp and bcc cells, with and without moments; linear molecules; ammonia; both defaults; the import tolerance.  The GUI suite: 338 OK, 3 skipped.

## The GUI names the sorting group (✅ 2027-01-01, lane G)

The row as it stood:

| **The GUI's name of a molecule's largest abelian subgroup** (lane G; found by lane B 2027-01-01) | `qcb_point_group` in `pybind/qchem_bridge.cpp` uses `SymPoint` and `BuildAbelianGroup`, which are gone, so it does not compile.  Next action: `qchem::Symmetry::Molecule::SortingGroup::Detect(kinds, places, tol).Name()` in their place, and the import `qchem.Symmetry.Molecule.SortingGroup` for `qchem.Symmetry.Molecule.AbelianGroup` | `doc/SymmetryClientsPlan.md` design 4 |

**Built.**  As the row says; only `qcb_point_group` changed.

**Checked.**  `qchem_py.point_group` gives the same dictionary as the module built at a9460c62e (`BuildAbelianGroup`) for 15 molecules, each on its axes and turned off them, at the default tolerance and at 1e-3: 60 answers, among them linear molecules, a single atom, C1, Td, Oh and D6h.  `Pybind.CellMatrices` gained methane (C2v before D2) and a molecule in C1.

## The molecular Coulomb fit is audited against exact J (closed 2027-01-01, controller: policy `CoulombFitResidual` (`MoleculeCalculation::CheckCoulombFit`) reports every fitted run's error against its target; the whole-system HF terms joined the per-term lists on the way)

· **The molecular Coulomb fit is not audited against exact J** (lane B 2026-11-08; GeometryOptimizationPlan §14.2, user ruling Q2: the fit set is NUMERICAL, a miss WARNs with a policy row).  The audit compares the run's Dunlap `Eee` term with exact J at the same D.  Exact J exists only as the HF whole-system term, and `tHamiltonianImp::MakeTermEnergies` / `MakeTermMatrices` throw on HF terms by design (HamiltonianImp.C, "whole-system HF terms are not audited").  Proposal: implementation-only, no hub signature change.  Both include the HF terms through the whole basis latched at `RefreshForDensity`, and throw when none is latched; the audit then reads the run's `Eee` against an HF Hamiltonian's `Eee`.  WAITS ON lane S's sprint step 5 (V-ONE-OF-N rewrites the fitted Hartree terms), then to be designed with lane S (controller 2026-11-08).  The fit-set LADDER (raising a missed fit set) is a further row once the audit exists.

## An imposed MnO run's confirming audit settles (closed 2027-01-01, controller: c250e798f is on main)

| **An imposed MnO run's confirming audit ends NOT SETTLED on a rung its first round confirmed** (lane S 2026-12-03, cloud day 11c panel, `GPW_MnO.Γ_Becke_U_LMult_Shub_Pol_Smear_CP2K_Long`; **NEXT for lane S once lane-s-nafpbe lands, AHEAD of the plain-mesh branch** (controller 2026-12-03): every imposed MnO run, our most-used AFM deck, now warns `SolidQuadratureMeshNotSettled`, honest but noise) | Round 0 climbs (40, L29) -> (80, L47) and confirms L47 with a ratio (L47 -> L53 1.07e-6 after L41 -> L47 1.46e-5, r 0.07).  The confirming round is a fresh `ClimbBeckeLadder` call at the re-converged D, so its first angular difference has no ratio and must look past L53; MnO's 12-op site has no invariant L65, so the axis ends AxisEnd and `SolidQuadratureMeshNotSettled` warns on every imposed MnO run, though nothing measured is over (1.07e-6 against 4e-5).  Honest by the rule, noisy in practice | **FIXED on lane-s-ratio c250e798f** (2026-12-04): `ClimbBeckeLadder` takes the previous round's steps; an angular axis without a converging ratio of its own re-forms the carried step's ratio on the same pair with this round's d1 (r >= 1: looks past as before).  MnO Γ and Γ+U now confirm L47 on r 0.07 / 0.08 with 0 references beyond the round's two, policy `SolidQuadratureMeshSettled`; energies as on main.  NEXT: land (short + panel).  Logs: `~/Code/qchem6-runs/cloud/20261203-213520/land-s-nafpbe/LastTest.panel.log` |

## Tier escape (land150, lroute) (closed 2027-01-01, controller: the restated gates are on main and the nightly of 2027-01-01 is green, 67 of 67 long tests)

| **TIER ESCAPE (land150, lroute): four LONG gates are red on main: three beta-MnO2 dense-d refusal gates now converge or pass the setup audit, and the H2OBox MOLOPT anchor is 1.27e-8 off its 1e-8 gate** (controller 2026-12-23, land154's long tier; owner lane H) | WHAT: `GPW_MnO2..._RefusesAnAliasedVlongAtSetup_Long` and `..._StatedRasterIsJudgedOnFailure_Long` (stated x 4, vlocEps 1e-3, pairRoutingEps 1e-2) were refused and now CONVERGE in 25 iterations; `..._LadderStopsWhenARungStopsHelping_Long` passes the setup audit and reaches iteration 1; `GPW_H2OBox.Γ_Becke_PrimitivePairsTakeTheirOwnLevel_Long` reads -17.1821776498 against -17.1821776625, TOWARD the tight-routing value -17.18217723.  CAUSE CONFIRMED (lane H 2026-12-23): land149 da320b423 passes all four (H2O -17.1821776625); 15cb8d063, the lroute merge alone on land149, fails RefusesAnAliased, LadderStops and H2O (-17.1821776498): the l-aware pair reach cures the alias these decks were built to show.  The last green long tier is land147; R5 (land154) has 0 short movers.  WHY THE FASTER TIERS COULD NOT SEE IT: the three gates' subject is a refusal only their own long decks reach, and land150's long tier was stopped (nightly tier).  DONE on lane-h-longgates (lane H 2026-12-23, efe99299a): (1) above; (2) the setup ladder's verdict is a policy function, `qchem.QuotientLadderPolicy` (`JudgeQuotientLadder` / `QuotientLadderFix`, rung 2 and stall 0.5 with their record), and SHORT gates UTCalculation `QuotientLadder.*` hold every branch on the measured excesses -- rebuild, the cap, the STALL (6.1e-7 -> 5.9e-7), stated, no raster; the ConditioningVerdict refusal already had short unit gates (`ConditioningVerdict.*`).  End to end: `..._RefusesAnAliasedVlongAtSetup_Long` -> `..._RefusesAnOutOfRangeHartreeAtSetup_Long` (StatedX4 at pairRoutingEps 1e-1: the SEED audit refuses Vee_Fit, R +109 Ha in +-5.47, V_long now inside); `..._StatedRasterIsJudgedOnFailure_Long` keeps its asserts on the same deck with quotientAllowance raised so the 21863 Ha first iterate reaches ConditioningVerdict; `..._LadderStopsWhenARungStopsHelping_Long` and `MnO2_dD_LooseVlocEps.json` are removed (no deck reaches a stall now: vlocEps 1e-1..3e-2 at the default accuracy runs).  (3) H2O RE-JUDGED by pin 10, not refreshed: pairRoutingEps 1e-12 is bit-identical to the default, vlocEps 1e-12 (and both) -17.1821772330, so the move is V_long's static route TOWARD its tight value (gap 4.295e-7 -> 4.168e-7); anchor -17.1821776498.  WHY SHORT MISSED IT, answered: the ladder and its stall were reachable only through a long deck; the unit gates now hold the rule without one.  NEXT: close to history when it lands | `doc/QueueCampaignPlan.md` land150 / land154 rows; lane H logs `~/Code/qchem6-runs/anchors/lane-h-overtrig/{long,h2o}/`, `LastTest.restated2.log`; logs `~/Code/qchem6-runs/sweeps/LastTest.long.land154.log` vs `.land147.log` |

## Tier escape (land119) (closed 2027-01-01, controller: the vendored state and its short twin are on main)

| [tier escape] **land119: the geometry-only collocation default moved `GPW_MnO.Γ_Shub_Pol_Smear_eqSAD_Long` -1.39e-7, past its 1e-7 gate, and only the long tier runs it** (lane A 2026-12-18, controller; re-judged and re-banked on lane-a-veefit) | WHY SHORT AND PANEL COULD NOT SEE IT: the move is the same screen-off move as its MnO siblings (the D-aware box's truncation of rho[D], here negative), but no short or panel gate sits at THIS state, the imposed Γ LowQ-SR SAD fixed point: the short MnO gates are other states (the k222 uniform and the Γ VA U0/U4 vendored states), and the panel's free MnO Γ twin passes inside its looser band.  Pin 10 judged it: the free twin -61.3031839109 (2.6e-8 from the new -61.3031838851), vlocEps + pairRoutingEps 1e-12 -61.3031838513 (3.4e-8), + densityEps 1e-12 -61.3031838528 (`~/Code/qchem6-runs/anchors/lane-a-veefit/eqsad/`).  WHAT WOULD CATCH IT IN SHORT: a fixed-D gate on a vendored MnO Γ LowQ-SR state (E1 at 1e-8, ~one setup + one Fock build), its cold owner this long test printing the refresh cp, as the k222 uniform state does | DONE on lane-a-mnosad (lane A 2026-12-19): `Γ_Shub_Pol_Smear_eqSAD_Long` writes `decks/states/MnO_AFM2_G_Shub_IonicSAD.h5` and moves to QCHEM_PERIODIC; the short twin `GPW_MnO.Γ_Shub_Pol_Smear_Saved_FixedDHoldsItsAnchor` restores it EXACT and pins E1 -61.3031838851 (the anchor to 1e-10) at 1e-8, [F,D] 4.376e-6.  It fits short only through the orbit route of the site partition (§4 row "the uniform route's site partition", lever (1), landed with it: 237 -> 18.5 s at load 32, 74 s whole).  NEXT: close to history when it lands · this row |

## D-SEED-EMPTY-CHANNEL (closed 2027-01-01, controller: the fix and its test are on main, and RelChecked is green, 3334 of 3334 on 2027-01-01)

| **D-SEED-EMPTY-CHANNEL: a one-electron doublet's molecular SAD seed aborted on `NumericCD.C:19 assert(totalCharge>0)`** (lane G found it 2026-11-23; red in the RelChecked nightly since ~11-18, ownerless until then) | `GPW_NaBox.Γ_Imp_M2_eqFinite`'s molecular twin (Na q1 LSDA doublet) seeds polarized SAD (de6f78936, 2026-11-16): the whole Hund pair lands in the up channel, so the down count (N−M)/2 is 0, or an ulp below it (M was recomputed as f·planted). User-reachable (any H / Li q1 / Na q1 doublet, any fully polarized molecule), but Release ran past the dead assert and was RIGHT: an empty channel is a density. FIXED on lane-b-runpolicy 4d9615772: M is the stated moment exactly; NumericCD admits 0 and THROWS on a negative or non-finite count; `SADSeed.AOneElectronDoubletSeedsAnEmptyMinorityChannel` (H). RelChecked: the NaBox test passes, [Na finite] −0.14195757 as main | Close when 4d9615772 lands and the next RelChecked nightly is green on NaBox |

## D-GDM-SEED-ROW (closed 2027-01-02, lane A: the fix and its unit tests; the direction ruling's re-measurement stays an OpenWork row)

The row as it stood:

| [G7] **A restored GDM stage's first step can be nearly null, and roundoff decides it** (controller 2027-01-01, from landing land209; DIAGNOSED lane A 2027-01-01, fix not built) | `SolidState.GDMResumeReadsTheRowEnergyItsLineSearchJustBuilt` (Si k222) went from 14 to 17 iterations when S, T and V moved by roundoff.  CAUSE: on an exact resume row 1 reads F[D_in] in its own eigenbasis, so its gradient is roundoff ([F,D] 1.4e-15), yet GDM takes that step and its direction model stores it.  `SeedRow()` announces such a row; DIIS and the Ladder act on it, `SCFAcceleratorGDM` inherits the empty default.  At row 2 PR-CG divides by the stored <g,Pg> ~5e-29: beta ~1e23, so the direction IS the stored noise, and only the sign of <g, noise> decides: positive restarts (the good step), negative keeps it (null step).  12 roundoff nudges of F': PR-CG null 9 of 12 (13-18 iterations against 12); L-BFGS (forced) null 2 of 12 (12 and 14 against 8).  The controller's nudges of the local pseudopotential's integrals (1e-16 to 1e-13 relative) flip it both ways too (null in 5 of 7, 12 to 19 iterations).  With row 1 kept out of the history: null 0 of 24, 11-12 and 8 iterations.  Every exact resume in the land209 sweep reads roundoff on row 1, GDM-saved states included.  Next: `SCFAcceleratorGDM::SeedRow` makes the seed row a diagonalising step (no direction, no history; a saved L-BFGS history then meets the first real gradient), with a unit test on the sign of the noise; then re-measure the "PR-CG when no history is kept" ruling, whose L-BFGS arm could carry the same noise |

**THE FIX.**  `SCFAcceleratorGDM::SeedRow` arms a diagonalising step in every block for the one row an exact resume announces.  No direction is asked for and nothing is stored, so a saved L-BFGS history meets the first real gradient.  A resume that converges ON that row still saves the history its state came with (`MakeGDMHistory` returns the one still waiting).  No default, gate or hub declaration changed.

**UNIT TESTS** (UTSCFAccelerator, suite `SCFAcceleratorGDM`): `ASeedRowsNoiseOfEitherSignLeavesTheNextStepAlone`, `ASavedHistoryWaitsOutTheSeedRowAndMeetsTheFirstRealGradient`, `ASeedRowIsOneUncappedDiagonalisation`.  On the 4-function rig the second step moves D' by 4.07e-2; unannounced, PR-CG moves it 2.8e-4 for noise -1e-14 and L-BFGS 3.9e-15 for noise +1e-14.

**DOES THE DIAGONALISATION STEP FURTHER THAN THE GEODESIC WOULD?**  Not where it runs.  It is uncapped, so away from the answer it would (the rig at trust 0.02: 4.1e-2 against 1.5e-2).  But only `SeedRole::AtSavedState` announces the row, and policy RestoredStart gives that role to an exact resume, or to a warm restore on density mixing alone (accelerator Null).  A changed grid or moved atoms on GDM or the Ladder never gets it: no seed step in 144 warm deck runs.  And where it runs, the row's Fock is F[D_in] in its own eigenbasis, so there is nowhere to go even for a state stopped far from the answer: over 270 block steps the occupied space turned by at most 1.4e-11 on either route.  An exactly degenerate frontier is the one place a diagonalisation could mix freely.  The default fill shares such a level and GDM then declines; with the integer fill stated (singlet O2, gap 0.037 to 0.044 Ha) the turn was below 4e-14.  An exact tie was not met.

**ITERATIONS, before to after** (6 roundoff nudges of F', 1e-15, each): exact resumes of states stopped early, production recipe.

| case | before | after |
|---|---|---|
| Si k222 (history kept) | 6 6 6 7 12 6 | 6 each |
| Si k111 (history kept) | 14 5 5 5 6 10 | 5 each |
| H2O | 11 8 8 8 12 9 | 8 each |
| CH4 | 5 8 8 6 8 10 | 5 each |
| O2 triplet | 12 8 12 6 11 12 | 6 each |
| B atom | 19 each | 19 20 19 19 20 19 |

Of 41 restart tests run by name both ways, one count moved: `SolidState.GDMResumeReadsTheRowEnergyItsLineSearchJustBuilt`, 15 to 12.  Runs, scripts and the temporary patch: `~/Code/qchem6-runs/Si/laneA-seedrow/`.
