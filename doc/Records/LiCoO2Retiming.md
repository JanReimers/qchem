# LiCoO₂ PBE k222: qchem vs VASP and CP2K, then and now (lane S, 2026-12-11)

RECORD (cited by OpenWork §4 and §3).  The user (2026-12-11): *"I think was VASP that was 10^4 faster, before we made those
improvements.  So comparing again against is worthwhile."*

## The comparison

- **Structure and model.** The same structure in all three codes: LiCoO₂ R-3m on the r004 geometry, 4 atoms, PBE, k222 Γ-centred full
  grid, kT 0, nonmagnetic.
  - qchem and CP2K: GTH-PBE q17/q3/q6, DZVP-MOLOPT-SR.
  - VASP: PAW, ENCUT 520, EDIFF 1e-7.
- **Timing.** Every wall below is SERIAL and was re-run on janr2 on 2026-12-11.
  - Each run was alone on one dedicated physical core (`scripts/memsafe -T -n 1`, inside a heavy slot).
  - The OpenMP spin-wait the old threaded figure counted is gone (one thread).
- **Commands.** The oracle commands are copied from `~/Code/vasp-runs/LiCoO2/speed_k222/run.sh`: VASP serial via mpirun, and CP2K via
  `OMP_NUM_THREADS=1 mpirun -np 1 cp2k.psmp -i`.
  - Copies of the inputs and the results: `~/Code/vasp-runs/LiCoO2/retime_1211/` and `~/Code/cp2k-runs/LiCoO2/retime_1211/`.
  - Each oracle energy reproduced its banked value to every printed digit.
- **qchem logs and decks:** `~/Code/qchem6-runs/LiCoO2/lane-s-retime/`.
- **Build.** lane-s-stabpart 4a69c446e (= main ffc89f521 + land66's lane S change) for the `s_*` runs and r7 U0.  r7 U3.32 ran on
  main + lane-s-screenfloor, which lacks land66's +U overlap speed-up (~20 s of setup).

| run (serial, wall) | U = 0 | U = 3.32 eV | iterations | peak RSS | E (Ha) |
|---|---|---|---|---|---|
| VASP isym 0 (8 k) | **20.2 s** | 20.9 s | 16 / 16 | 0.13 GB | (PAW: not comparable) |
| VASP isym 2 (4 k) | | 12.7 s | 16 | 0.13 GB | |
| CP2K production `licoo2_U0_k222_prod` (500 Ry, REL 60, NGRIDS 4, EPS_DEFAULT 1e-10, EPS_SCF 1e-6) | **228 s** | — (1) | 14 | 0.46 GB | −185.0732073 |
| CP2K tight `licoo2_U0_k222` (800 Ry, REL 80, NGRIDS 5, eps 1e-14, EPS_SCF 1e-8) | 1131 s | — (1) | 20 | 1.2 GB | −185.0731819 |
| qchem, CP2K's grids (`s_*`: cp2kCompat, 250 Ha / REL 30 Ha / 4 levels, XC on the raster, CP2K's measure MaxΔD 1e-6) | **814 s** | 777 s | 25 / 22 | 0.97 GB | −185.0733337 (2) |
| qchem, the ε 1e-5 pilot's SETTLED grids, no pilot (`r7_*`: cF 8.5, ball rasters, Becke nR 100 L53) | **955 s** | 1087 s (3) | 24 / 23 | 3.8 GB | −185.0731831 |
| qchem, ε-piloted (all defaults) | REFUSED ON RESOURCES at 1.6 h (4) | the same | | | |

Notes:
1. **CP2K has no k-point DFT+U here.** Both U3.32 decks abort: LOWDIN, and MULLIKEN `Method not implemented for k-points`,
   kpoint_transitional.F:51.  The "1m44s" in speed_k222/run.log is the time to that abort.  U3.32 compares against VASP only.
2. **126 µHa below CP2K production on the same 72³ raster.**  Our 800 Ry twin (`s_U0_tight`) reads −185.0731696, which is 12 µHa from
   CP2K tight.
   - Over 500 → 800 Ry our Etot moves 164 µHa, of which Exc moves 383 µHa; CP2K's Etot moves 25 µHa (Exc 3.5 µHa).
   - So the gap is our GGA-on-the-raster's CUTOFF CONVERGENCE, ~6× CP2K's at CP2K's own grid.  It is not a formula difference.
     OpenWork §3B row.
3. The U3.32 settled-grid run paged 1.6 GB while a probe shared the box: an upper bound.
4. **The pilot climbed the Becke angular axis L53 → L77 on a plateau.**  Readings 1.8e-7..2.3e-7, 200× under its 4e-5 target, against
   r ≥ 1 with no rung past L89.  The L77 run's GGA Φ/∇Φ tables then needed 9.82 GB, with 2.2 GB free in a 6 GB scope.
   - It is NOT the partition screen.  Measured at fixed D (`probe_e7.log` / `probe_e9.log`), L53 against L65 GL reads ΔE_xc 1.533e-7
     at beckeEps 1e-7 and 1.591e-7 at 1e-9.  It is a real, slowly converging angular difference.
   - The chain raised anyway at the ladder's end, with its measured sum of 6.0e-7 under the 4e-5 target.  OpenWork §3A has the
     proposed rule.
   - The full piloted run is a cloud job: decks `decks/campaigns/LiCoO2/LiCoO2_k222_PBE{,U}_piloted.json`, ~10 GB, runq's deck tier
     (lane G).
   - The pilot's cost from the r007 record: 2 audit rounds and 21 re-convergence iterations on top of the settled run.

## Then and now

"Then" is the controller's table the user pasted (2026-12-11).  Those were loaded-box walls, and the U3.32 figure counted 4-thread
spin-wait as CPU.

| ratio | then | now (serial, dedicated core) |
|---|---|---|
| qchem U0 / CP2K U0 production | ~170× (qchem ~40 h projected, serial, vs 865 s) | **3.6×** at CP2K's grids (814 / 228 s); 4.2× at our ε-settled grids (955 / 228 s) |
| qchem U0 / CP2K at matched accuracy (CP2K tight, 0.1-1 µHa apart) | — | **0.84×** (955 / 1131 s) |
| CP2K / VASP, U0 | ~11× (397 vs 37 CPU-s) | 11× (228 / 20.2 s) |
| qchem / VASP, U0 | ~2,000× | **40×** (814 / 20.2 s); 47× at the ε-settled grids |
| qchem / VASP, U3.32 | ~12,000× (31 h × 4 threads ≈ 450k CPU-s, counts the spin-wait) | **37×** (777 / 20.9 s, isym 0); 61× against VASP isym 2 |

The banked oracle walls were themselves inflated by load.  CP2K production took 868 s on 2026-12-04 and 228 s here; VASP U0 took 37 s
then and 20 s here.

## Where our wall goes (top 3)

U0, serial.

- **At CP2K's grids** (814 s; setup 81 s, SCF 733 s, 25 iterations, 29 s/iteration):
  1. `scf: integrate-back (pair gather)`: 329 s, 416 calls = 16 per iteration (8 k-blocks × 2), 0.78 s each.
  2. `scf: collocate density (pair scatter)`: 314 s, 50 calls = 2 per iteration, 6.3 s each.  One is the refresh, the other the
     convergence residual.  CP2K collocates once per iteration.
  3. `setup: local-PP SHORT` 34 s and `setup: analytic 1E lattice sums` 34 s.
- **At the ε-settled grids** (955 s; setup 432 s, SCF 522 s):
  1. `setup: XC-mesh grad-Phi tables`: 175 s.
  2. `scf: integrate-back (pair gather)`: 121 s.
  3. `scf: collocate density`: 104 s.
  - Then `setup: becke mesh build` 99 s and `scf: H_xc gradient part` 95 s.

The pair gather and the second collocation per iteration are the levers at CP2K's grids.  The grad-Phi tables and the Becke mesh build
are the levers at our own grids.

## The piloted run, at last (cloud day 23, 2026-12-12)

- **The run.** Deck job `licoo2-ret` on the cpx62 box: 16 vCPU AMD EPYC Genoa, 30 GB RAM plus a 16 GB swapfile.
  - Run at 8 threads, one run at a time.
  - Commit 771689446 = lane-s-climb 2e10bc1e9 plus these decks (archived as tag `archive/lane-s-retmeasure`; the climb itself is on main).
  - Records: `~/Code/qchem6-runs/cloud/20261212-184558/licoo2-ret/`.
- **Why it now finishes.** Rule (A) holds the open angular chain at L53.  Under the RAM + swap ceiling, the L77 and L89 look-past
  references are BUILT, with a Swaps WARN, instead of refusing the run.
- **Memory.** Peak RSS 28.2 GB; memory.swap.peak 6.7 GB.

| run (T8, wall) | wall | CPU | rounds | grids settled | E (Ha) | vs CP2K tight |
|---|---|---|---|---|---|---|
| U = 0 | **1950 s** | 7891 s | 3 | cutoffFactor 7.75, Becke 100/53, angular UNAUDITED (chain open at L89) | −185.0732020 | −2.0e-5, inside the 4e-5 target |
| U = 3.32 eV | **1462 s** | 4174 s | 3 | cutoffFactor 7.75, Becke 100/53, SETTLED (round 1 carried a converging ratio) | −185.0063897 | (no CP2K +U at k) |

**Pilot overhead against the run itself.**  These come from the run's own cost census, which tags each bucket with the phase it ran in.

| | U = 0 | U = 3.32 eV |
|---|---|---|
| setup + the first SCF, at the entry grids (cutoffFactor 2): every bucket NOT tagged `pilot` | 236 s | 247 s |
| the pilot (rounds 0-2: references, the Becke climb, the ball climb, the re-convergences at the raised grids) | 1714 s (88%) | 1215 s (83%) |
| of which: the Becke climb's L77 + L89 look-past references | ~960 s (~320 s per round × 3) | ~320 s (round 0 only) |
| of which: the SCF at the settled grids (the round-0 re-convergence, from the carried D) | ~159 s | |

- **What is fair to compare.** VASP (20.2 s) and CP2K production (228 s) each run ONE serial SCF on grids the user chose.
  - The closest qchem analogues are our serial run on the ε-settled grids with no pilot: 955 s (the table above).
  - Here, at 8 threads, the SCF at the settled grids is ~159 s and setup plus the first SCF is 236 s.
  - What the oracles do not do at all is pick their own grids from ε: that is the pilot's 1714 s.
- **The pilot's largest waste is fixed** (controller 2026-12-12; landed on main as 96cd1355e).
  - U0's angular chain is OPEN at the ladder's end.  The engine re-formed only a converging carried chain, so each confirming round
    rebuilt L77 and L89, ~640 s of rounds 1-2 and two of the three swap episodes.
  - An open chain is now CARRIED: same rung pair, this round's d1 plus the carried d2..dk under the target.
  - Release-on-demand frees the 7.8 GB of retained point sets before a climb reference that would swap.  The retained sets themselves
    earn their keep: they are reused unbuilt in rounds 1 and 2.
  - Expected U0 wall after both: ~1300 s.  To be re-measured on the next box day: wall and swap episodes.

**Re-measured with both fixes** (licoo2-ret2, commit 5011377cf = e9f022acb (main 96cd1355e) + these decks, archived as tag `archive/lane-s-retmeasure2`; U0, T8, same box, 2026-12-13):

| U = 0, T8 | before (771689446) | after (5011377cf) |
|---|---|---|
| wall | 1950 s | **1233 s** (−37%) |
| CPU | 7891 s | 4430 s (−44%) |
| peak RSS | 28.2 GB | 22.6 GB |
| memory.swap.peak | 6.7 GB | **0** |
| E (Ha) | −185.073202031 | −185.073202031 (identical) |

- **The open chain is carried in both confirming rounds**, so L77 and L89 are built in round 0 only.
- **Release on demand fired before both look-past references.**
  - For L77 it reported "would swap 3.00 GB beside 8.47 GB retained; released, it swaps 0".
  - For L89 it printed a 10.60 GB estimate before the release.  The run never swapped: the freed tables returned to the OS.
