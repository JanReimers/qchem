# Performance row evidence (moved verbatim from `doc/OpenWork.md` §4, 2026-12-01)

Records the measurement tables and running notes of two §4 rows; the rows themselves stay in OpenWork §4 with their next action.

## From the row starting "Shared-exponent superblocks for the MnD ERI4 — (b) general-contraction groups B…"

· **Shared-exponent superblocks for the MnD ERI4** — (b) general-contraction groups BUILT 2026-11-11, see below; (a) across l not built (user 2026-11-11, on the shell blocks above: *"this is where we shared exponents are a good thing"*).  Shells on one centre that share exponents (Pople SP, general contractions, the even-tempered sets that `KeepEachL` now keeps across l) could share the per-primitive-quartet Ω / RNLM / λ and the per-pair Hermite tables across their L, building one superblock at the top L instead of one block per shell.  MEASURE before building: the fraction of quartets on a shared-exponent basis (MOLOPT, the valence sets) and what the per-primitive work still costs after the ERI4 fix above.  The same idea may reach the 3-centre fit and 2-centre integrals.  **MEASURED 2026-11-11 (lane H, no build; temporary rdtsc probes in `Repulsion4CBlock`, serial, H₂O₂, 3× J+K):**

  | basis (H₂O₂) | N | J+K / build | primitive quartets | cycles: contract / RNLM+λ / Hermite / Ω | superblock work ratio (contract; setup) | BOUND |
  |---|---|---|---|---|---|---|
  | DZVP-MOLOPT-SR (7 primitives shared by O 2s 2p 1d, H 2s 1p) | 38 | 37.6 s | 22.4 M | 91.1 / 7.9 / 0.8 / 0.1 % | 0.295 ; 0.004 | **3.7×** |
  | its disjoint twin (every shell's exponents ×(1+10⁻³·k)) | 38 | 46.0 s | 22.4 M | 76.3 / 22.8 / 0.8 / 0.2 % | 1 ; 1 | 1× |
  | uncontracted s/p/d window SHARED across l (O 7s 7p 3d, H 5s 5p) | 132 | 8.7 s | 1.10 M | 65.4 / 15.5 / 16.4 / 2.7 % | 1 ; 0.039 | **1.2–1.5×** |
  | its disjoint twin | 132 | 7.9 s | 1.10 M | 61.5 / 16.1 / 19.0 / 3.4 % | 1 ; 1 | 1× |
  | DGauss DZVP (segmented, no sharing; the relaxation's basis) | 34 | 0.21 s | 0.39 M | 44.1 / 46.1 / 7.8 / 2.0 % | 1 ; 1 | 1× |

  READING: two different shares.  (a) ACROSS l (the user's remark): a superblock at the top L shares only the per-primitive-quartet SETUP
  (Ω, RNLM, λ; Hermite only if its E-coefficients are shared below the per-component tables) -- the component integrals of s and p are
  different numbers, so the contraction (61-91 % of the cycles) is not shared.  Bound 1.2× (Hermite unshared) to 1.5× (shared) on the
  uncontracted window; ≤ 8 % on MOLOPT.  (b) ACROSS CONTRACTIONS of one l on one exponent set (MOLOPT's 2s and 2p: a GENERAL contraction):
  the primitive integrals themselves are identical, so they are computed once per group quartet and contracted into each shell -- this
  is the lever, bound **3.7×** on MOLOPT (contraction work ×0.295), less the cost of the contraction transform (not measured; it is
  O(prims⁴·ncontr) per index against the primitive work's O(prims⁴·components)).  Today SHARING ALREADY HELPS a little through the RNLM
  cache: same-l contractions share GData, so MOLOPT spends 7.9 % on RNLM+λ against its twin's 22.8 % (37.6 vs 46.0 s).  The bound is
  work-ratio × measured bucket fraction, counted over ordered shell quartets (`superblock_count.py`), not the 8-fold unique set.  Side
  finding: on MnD a MOLOPT molecule costs ~180× DGauss DZVP per J+K (22 M vs 0.39 M primitive quartets: seven primitives on every shell),
  so a HF relaxation on MOLOPT is impractical until (b) lands; and on segmented DZVP the RNLM+λ lookups are 46 % of the cycles -- a
  separate lever (the cache lookup itself), with no sharing involved.  Inputs + counter: `~/Code/qchem6-runs/H2O2/superblock/`.
  **(b) BUILT 2026-11-11 (lane H, GO from the user: *"b will save us embarrassment from an expert trying our code"*; McMurchie-Davidson's
  evaluation in blocks).**  `NR_Evaluator::ShellGroups` cuts the shells into general-contraction GROUPS (consecutive shells on the same
  primitives and components, `GaussianRF::SharesPrimitivesWith`); `GaussianRF::Repulsion4CGroupBlock` / `Repulsion3CGroupBlock` /
  `Overlap3CGroupBlock` compute each primitive quartet (triple) ONCE for every component and contract it into every member shell with that
  shell's coefficients -- the per-shell kernel's products in its order, so every value is BIT-IDENTICAL to the per-element `FourC` /
  `RepulsionThreeC` / `OverlapThreeC` (kept as the reference seam; `Repulsion4CBlock` is the one-member case).  The IBS walks group
  quartets for J, K (`UniqueQuartets`, pairs now GROUP-MAJOR so no group quartet is evaluated twice; and the cross-block loops) and group
  triples for the Dunlap 3-centre tensors (`Make3CGroups`; they were per ELEMENT before -- one Ω and one RNLM lookup per component triple,
  now one per primitive triple).  Gates (`UTGaussian_BS`): `M_ThreeCBlocks.*` every <ab|c> of the A1_coul and A1_exch tensors = the
  per-element kernel EXACTLY (H₂O₂ MOLOPT 112 632 entries, DZVP 90 440); `M_ERI4Blocks.*GeneralContraction` every canonical (ab|cd) of
  OH MOLOPT = `FourC` exactly (19 063), plus the existing J/K packing gates.  The 2-centre fit metric is not touched (fit shells are
  uncontracted: groups of one).  MEASURED, serial, H₂O₂ DZVP-MOLOPT (the box under another lane's sweep, so INSTRUCTIONS are the ratio;
  CPU seconds noted with the load): **J+K 8.15e11 → 3.82e11 instructions, 2.13×** (CPU 113 s at load ~20 → 39.8 s at load ~12; bound
  was 3.7×: the member accumulation, the Hermite tables and the RNLM lookups remain); **the 3-centre build 1.93 s → 0.59 s, 3.3×**
  (same process, same load; bound was ~2.9× on lookups + contraction work, the per-element loop overhead went too); the LDA single point
  (Gaussian Coulomb fit, gth-lda-valence) 3.90e10 → 3.61e10 instructions (×1.08; the 3C build was ~25 % of its CYCLES, memory-bound
  lookups, so instructions understate it: CPU 9.3 s → 5.2 s across differing load), E = −33.052168752243 before and after.  Re-time on
  a quiet box before quoting absolute seconds.  NOT built: (a) across-l setup sharing (bound ≤ 1.5×).  **The RNLM cache lookup BUILT
  2026-11-11 (lane H):** measured COLD (ten fresh geometries, as a relaxation meets them; a warm repeat hides it 10×), 99.4 % of the
  `PG.RNLM` lookups on a DZVP H₂O₂ J+K missed -- the unique-quartet kernel meets each primitive quartet once -- and `findRNLM` was 40 % of
  the instructions (16 points the build, the rest map descent, malloc and insert), while the cache kept all 3.9 M entries.  The group
  kernel now rebuilds one scratch RNLM per quartet (`RNLM::Build`, `BuildRNLM`), and `Repulsion4CTab` walks the triangle by hoisted
  offsets (`Triangle3D::Layer/Row`, ~5 % of it).  Bit-identical (`M_ERI4Blocks`, new `M_BoysTable.ARebuiltScratchRNLMIsAFreshOne`).
  Back to back at load ~4.5: instructions 4.14e10 → 3.07e10 (1.35×), CPU 4.93 → 2.85 s (1.73×), peak RSS 961 → 157 MB.  Still on
  `findRNLM`: the 3C kernels and the per-element references (measure the 3C hit rate before moving them).  The cold J+K is now the
  contraction (`Repulsion4CTab`, ~41 %), the RNLM build (~15 %) and `findΩ`'s map (~3 %)  **THREADED 2026-11-12 (lane H, 3c18237f4; `QCHEM_OPENMP_THREADS`, default serial):** the ERI4 group quartets and the 3C groups fill under a dynamic schedule (see §3 "thread-safe ONLY by the serial-phase rule").  WALL at 1 / 4 / 8 threads, load ~3.5-4.5, two runs each: H₂O₂ MOLOPT cold J+K 20.4 / 5.1 / 2.8 s (4.0× / 7.3×), instructions 2.655e11 / 2.662e11 / 2.670e11 (+0.5 %: the work did not grow); the MOLOPT LDA single point (gth-lda-valence, Gaussian Coulomb fit) 4.2 / 3.7 / 3.45 s, E = −33.052168752245 at every count -- the 3C fill is ~1/4 of it, the rest of the run is serial (Amdahl).  Molecular SCF tests at 4 threads = serial to every printed digit · `GaussianRF::Repulsion4CGroupBlock`

## From the row starting "The solid XC route needs a cost PREDICTOR: selector A tries uniform first, and…"

· **The solid XC route needs a cost PREDICTOR: selector A tries uniform first, and NaF is 3.9× slower there** (lane B selector A, controller 2026-11-28: land with this row).  An energy run with a pilot and an unstated `xc.mesh` tries the uniform XC route first (policy `SolidXCRoute`) and switches to Becke only when uniform cannot meet ε (`SolidXCRouteSwitched`, `qchem.XCRoutePolicy`).  That rule is a FIXED default calibrated on MnO, not a cost prediction (CLAUDE.md, the 2026-11-27 heuristic ruling).  Measured on main 8b37c715f + selector A, four threads, the unstated deck against its Becke-stated twin (every pair inside ε, pin 10; `~/Code/qchem6-runs/anchors/selA/*.r2.log`):
  - NaF Γ eps 1e-5: uniform SETTLES, 123 s against Becke's 46 s (Becke settles at its (40, L29) entry, round 0).  eps 1e-6: 975 s against 337 s, L0 climbing x 4.0 → 8.4 → 18.9 → 36.4 (delivered 8.1e-4, 1.6e-4, 1.4e-5, 1.2e-6: an algebraic, not geometric, fall).
  - MnO Γ eps 1e-5: uniform 165 s against Becke 893 s.  eps 1e-6: 417 s against 3817 s (9.2×).
  - O₂ box (`GPW_O2Box` Pulay pilot): uniform 65 s against main's Becke 228 s.  Si k222: uniform switches to Becke at round 1, cost neutral (291 / 300 s at 1e-5, 1012 / 1263 s at 1e-6).  TiO₂ k222 (the panel case's deck, grids unstated): uniform SETTLES in 720 s, 1.55 GB peak, 26 μHa from the panel case's stated-Becke point (target 6e-5); its default Becke climb was REFUSED ON RESOURCES before (OpenWork §3 row).
  - **Point counts do not predict the winner**: NaF's uniform mesh is 3.1× Becke's points (148877 vs 48320) and uniform is SLOWER; MnO's is 5.9× (571787 vs 96640) and uniform is FASTER.  The per-point cost differs by route (Becke gathers basis pairs at each point; uniform rides the Hartree raster), so the predictor needs a per-route cost model, not a point ratio.  These six cases are its first data.
  - **r3, the clean measurement (2026-11-29, main 99a41ebc5 + selector A, ONE rundeck at a time, `*.r3.log`)**: r2 ran several heavy slots at once and its per-call costs read about 2× (NaF star average 0.166 → 0.087 s/call), so calibrate on r3.  ε 1e-5, uniform-first against Becke stated: NaF Γ 63 / 16 s (3.9× in Becke's favour), Si k222 117 / 123 s (switches at round 1, neutral), MnO Γ 125 / 426 s (3.4× in uniform's favour), TiO₂ k222 uniform 568 s (settles on the r2 grids, E unchanged to every printed digit; at `memsafe -H 4G` its pilot audit is REFUSED ON RESOURCES at round 1, so the cap is part of the measurement).  Every pair inside its target (NaF 4.7 μHa, Si 0, MnO 2e-8).
    - **Becke side, (a') (`kBeckeRelativeScreen` 1e-15)**: the Becke mesh build is 6-8× cheaper per call (MnO 29.4 → 4.6 s, Si 13.2 → 2.1 s, NaF 7.7 → 1.0 s), against 1.2-2× for the site-adapted angular sets it does not touch (the load alone).  MnO Becke's setup is now the angular sets (144 s) before the mesh (56 s): the next Becke-side lever.
    - **Uniform side, the site partition (bb60b4ab6)**: paid on POLARIZED runs only (NaF builds none): MnO 2 × 11.7 s = 23 s of 125 s (19%), TiO₂ 3 × 12.4 s = 37 s of 568 s (7%).  The predictor charges it per pilot round on the uniform side.
  - **NaF's loss is MORE DENSITY BUILDS, and the ρ̃ star-average is what each build costs most** (the `SymmetrizeGMap` row below).  Ledger, the bucket's own timer:

    | NaF Γ | calls | s/call | bucket | line-search E(t) | wall |
    |---|---|---|---|---|---|
    | 1e-5 uniform | 253 | 0.166 | 42 s | 184 | 123 s |
    | 1e-5 Becke | 57 | 0.185 | 11 s | 23 | 46 s |
    | 1e-6 uniform | 1112 | 0.59 | 657 s | 949 | 975 s |
    | 1e-6 Becke | 144 | 0.46 | 67 s | 85 | 337 s |

    Re-run one rundeck at a time (the bucket alone, not a difference of walls): 1e-5 uniform 253 × 0.131 s, Becke 57 × 0.132 s, walls 94 / 37 s.
    Per call the bucket costs the same on both routes: it runs on the density's {G} ball (route-independent) under the 48 ops.  Uniform
    calls it 4-8× more because the pilot re-converges after each L0 raise (20 / 92 re-convergence iterations against 0 / 5) and the
    Ladder's line search evaluates E(t) per trial.  Each call scatters every G of the FULL ball (~64k for NaF) through every op into a
    fresh `std::map` (~3M tree inserts, images recomputed each call; no star table), so per call ∝ |{G}| × |ops| × log |{G}|: MnO's
    12-op magnetic group costs 0.07-0.09 s and a few seconds per run either way.
  - **Two levers.**  (1) Cache the star table (each star's members and glide phases: a fixed function of the {G} ball and the group, so
    the lazy-cache rule allows it), reusing the one the group already builds for V_loc long (`[fold] V_loc-long {G}-star: 48 ops, 63600
    -> 1780 representatives`); a call becomes ~2 flat passes over |{G}|.  Expected on NaF: ~40 of 42 s at 1e-5 (123 → ~83 s against
    Becke ~36 s, still ~2.3×) and ~640 of 657 s at 1e-6 (975 → ~335 s against Becke ~270 s, ~1.25×); Becke's 67 s mostly goes too.
    Shape (user 2026-11-28, "a flat O(1) access list of stars"): the cached table is flat arrays, CSR-style (star offsets; per member its
    G-list position, op index and glide phase), built once by ONE owner per ({G} set, group).  Today `StarGroup::EvaluateOnGStars` rebuilds
    its `Fold` (`FoldGVectors`) on EVERY call and `Fold::members` is a vector of vectors, so there is no persistent table to reuse yet: the
    landing gives it its owner, and V_loc long and the star average both read it.  With ΔG_Map still a tree, the hot path stays tree-free by
    walking the map IN ORDER (std::map iterates sorted, so when its key set is the cached sorted {G} list, element i is G i): one walk out to a
    flat value vector, the average on flat arrays, one walk back overwriting in place (no lookup, no insert; a key-set mismatch throws).
    Gate: the cached average equals the scatter to ROUNDOFF (each star is summed as one mean instead of 48 scattered adds, so the order
    changes), and NaF / MnO per-call before and after.
    **LANDED 2026-11-29 (lane B star-table landing; History5)**: per call 0.099 → 0.00037 s (ρ̃) and 0.093 → 0.00016 s (raster), NaF Γ 1e-5
    uniform 63 → 21 s against Becke 16 → 9.1 s (2.3×, was 3.9×), and at ε 1e-6 uniform 43 s BEATS Becke 61 s (r2: 975 / 337), MnO 83 against Becke 341 s (4.1× in uniform's favour, was 3.4×).  What is
    left of the star cost is the table builds per pilot round (the row below the closed star-average row).
    (2) Cheaper re-convergence after an L0 raise (fewer density builds: the 1e-5 remainder).
    Cache landing scope (controller 2026-11-28, after selector A): ONE flat, one-owner orbit table serves both consumers, the G-star average
    (`GMapStarField`) and the raster voxel average (`RasterStarField`, below), and removes the per-call `FoldGVectors` rebuild; the raster
    average gets its own ledger row; check and report whether a Becke run pays the raster average at all.
  - **Profile, serial, `perf -g` (frame pointers, inlined frames resolved), 1e-5 uniform decks** (`~/Code/qchem6-runs/anchors/selA/perf/`):

    | share of cycles | NaF Γ (77 s) | MnO Γ (227 s) |
    |---|---|---|
    | G-map star average (`GMapStarField`, its `std::map` inserts included) | 28.2% | 2.6% |
    | RASTER star average (`PlaneWaveFit_IBS::RasterStarField`) | 22.1% | 2.5% |
    | `FoldGVectors`, rebuilt per call (V_loc long's `EvaluateOnGStars`, `CountGStars`) | 6.8% | 0.6% |
    | other star code | 3.6% | 0.4% |
    | **tree / allocator work OUTSIDE the star averages** | **3.4%** | **3.4%** |
    | everything else (collocation, gather, FFT, XC) | 35.9% | 90.4% |

    About half the NaF star cycles are the tree itself (`IVec3Less` alone is 20%).  Outside the star averages the tree work is small: on NaF
    the collocator, the Hartree 3-centre tensor and the Projections (~0.6% each); on MnO the mixer's field algebra (`ApplyJoint`,
    `ResidualInnerRe`, `RebuildChannels`, `KerkerStep`, ~1.7% together).  The 3.4% is an UPPER bound: it includes Blaze vector allocation.
    **VERDICT (controller 2026-11-28): replacing ΔG_Map is NOT pursued.**  A flat "fixed {G} + value vector" realization would buy at most
    3.4% of cycles outside the star averages on both NaF and MnO (an upper bound), so there is no case for the hub discussion it would need
    (ΔG_Map is a FitCoefficients realization on the FunctionFitter hub).  The star averages' tree cost goes with the cache below, not with
    a new ΔG_Map.  Re-open only on a profile that shows otherwise.
  - **The RASTER star average is a second consumer of the same lever, and it IS uniform-route specific**: it averages the XC's L0 raster in real
    space, 48 ops × N³ voxels with an integer voxel map and two modulos per coordinate per call (`RasterVoxelMap` recomputed every call),
    so its per-call cost grows with L0³.  It has NO ledger row of its own: it hides in the density-build buckets (line search E(t),
    residual), so the bucket table above does not see it.  Lever: the same one-owner flat orbit table, for voxels (per raster N and
    group; lazy-cache legal), and its own ledger row.  Whether a Becke run pays any of it is not measured.  Lever (1) is lane B's next landing after
    selector A (controller 2026-11-28).

  Next action: a `SolidXCRouteCalibration` beside `CoulombRouteCalibration` (lane S's `src/Calculation/CoulombRoutePolicy.C`, 3cb3171de, the model: every constant one named calibration with its measurement record, the rigorous count and the empirical factor kept apart) that predicts each route's SCF cost from what setup knows (points, basis pairs per point, the uniform demand's expected L0 climb), tries the cheaper first, and keeps the pilot's switch as the safety net.  Calibrate on the r3 walls (r2 ran contended) plus the ε 1e-6 pairs re-measured alone (their walls above are r2) before trusting it; a stated `xc.mesh` always wins.  `src/Calculation/Imp/SolidSetup.C` (`ResolveXCRoute`), `doc/Records/` selector-A design note.

