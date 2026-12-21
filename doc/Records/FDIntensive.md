# [F,D] size-intensivity: oracle survey, measured scaling, proposed measure (OpenWork row 386)

Lane H, 2026-12-21.  RECORD of the evidence; the proposal in §4 was RULED 2026-12-21 (user: "OK got it, we can do both steps now.")
and is implemented as §5 records.  Row: `doc/OpenWork.md` "[F,D] is not size-intensive" (user 2026-12-20: "Yes please log size-intensive [F,D] as an open
work row.  Also perhaps include how QE/CP2K/ABINIT/VASP/PySCF handle this (if at all).").

## 1. What the gate reads today

`SCFAccelerators::GradientNorm(OrbitalGradient(F', D'))` = ‖[F',D']‖_F per block (`src/SCFAccelerator/SCFAccelerator.C` l.15-17), and
the run's [F,D] is the WORST block's (`WorstIrrep`, user ruling 2026-10-28: "was sqrt(sum of squares)"; DIIS
`SCFAcceleratorDIIS.C` l.207, GDM l.516, Null, `Blocked_WF.C` l.341).  For an integer fill D' = g P, ‖[F',D']‖_F = g√2 ‖F_vo‖_F.

So, correcting the row's wording: [F,D] is a max over blocks (k points, irreps, spins), not a norm over all of them.  It is therefore
already intensive in the NUMBER of k points, but grows with the size of ONE block: a supercell, more molecules in one box, or a
LOWER imposed symmetry (fewer, bigger irreps) all read a larger [F,D] for the same state.

## 2. How the oracle codes stop

Source read 2026-12-20 (the row carries the line citations; re-checked 2026-12-21 for PySCF):

| code | stop measure | size behaviour |
|---|---|---|
| QE `conv_thr` | dr2 = Hartree energy of the density residual, Ω(e²/2)4π Σ_G \|Δρ(G)\|²/G² (`PW/src/mix_rho.f90` `rho_ddot`) | EXTENSIVE, documented so (`INPUT_PW.def`).  The only code with a named floor: the diagonalisation threshold is per electron, ethr = 0.1·dr2/max(1,nelec) (floor 1e-13), and dr2 < ethr·nelec counts as below the diagonalisation error (`electrons.f90`) |
| CP2K `EPS_SCF` (diag + mixing) | max_ij \|ΔP_ij\| (`qs_scf_methods.F`, `qs_scf_loop_utils.F`) | a MAX element: intensive in size, basis-dependent |
| CP2K `EPS_SCF` (OT) | RMS gradient √(‖g‖²/(n·k)) (`qs_ot_minimizer.F`) | RMS PER ELEMENT: dilutes as the system grows (§3) |
| ABINIT `toldfe` | \|ΔE\| twice running, Ha (negative value = per atom since 10.5.1) | extensive (per-atom optional); the doc warns that below ~1e-12 of E_tot is not worth asking, i.e. the floor of row 381 |
| ABINIT `tolvrs` | Σ over FFT points (V_res − mean)², unnormalised (`m_rhotov.F90`, `m_cgtools.F90` `sqnorm_v`) | grows with the FFT count (volume and Ecut) |
| ABINIT `tolwfr` | the largest per-band squared residual ‖(H−εS)ψ‖² (`m_vtowfk.F90`) | a max over bands: intensive |
| VASP `EDIFF` | max(\|ΔE_tot\|, \|ΔE_bands\|) between steps (`electron_common.F`) | extensive; the per-band diagonalisation break EBREAK = 0.25·min(EDIFF, \|EDIFFG\|/10)/NBANDS is normalised per band (`main.F`) |
| PySCF `conv_tol` + `conv_tol_grad` | \|ΔE\| AND ‖g‖_F of the orbital gradient, default √conv_tol (`pyscf/scf/hf.py` l.43, 119-121, 186-195) | ‖g‖ UNNORMALISED by default (`TIGHT_GRAD_CONV_TOL` true; false divides by √size, an RMS per element).  Periodic: k-point gradients are CONCATENATED (`pbc/scf/khf.py` `get_grad` l.230-239), so ‖g‖ grows √N_k, while E_tot and conv_tol are PER CELL |

Summary: every energy gate is extensive (ABINIT offers per atom; PySCF/PBC is per cell).  The matrix/gradient measures split: CP2K's
max and ABINIT's per-band max are intensive, CP2K OT's RMS per element dilutes, PySCF's Frobenius grows √(size).  Only QE scales a
tolerance per electron and names a floor.  No code normalises by the number of occupied orbitals, the choice §3 measures as the
clean one.

## 3. Measured scaling

Instrument: `QCHEM_DIAGNOSTICS=fd_measures` (`src/WaveFunction/Internal/Imp/IrrepWF.C`, `FDMeasures`) prints, per Fock build and
block, ‖[F',D']‖_F beside F_vo in the pseudo-canonical basis of D' (occupied = eigenvalue above half the largest; the oo and vv
blocks of F' diagonalised): its Frobenius norm, largest element and largest Newton rotation |F_ai|/(ε_a−ε_i).  `scripts/fdmeasures`
aggregates per iteration over blocks: comm = today's [F,D] (worst block); fro = √Σ_b‖F_vo,b‖²; **perOcc = fro/√ΣN_occ**;
rmsPair = fro/√Σ N_occ N_virt (pairs within blocks); max; newton.  `--ratios` prints [F,D]/measure as the median over the
converging tail (1e-11 < [F,D] < 1e-4).  Runs: `~/Code/qchem6-runs/Molecules/fdscale/`, `~/Code/qchem6-runs/Si/fdscale/` (decks
beside the outputs).  Build: lane-h-intensive on 2857ed476.

### 3a. Size: N non-interacting waters (HF, dzvp, C1, minFD 1e-9; `H2O_x2/x4/x8` in `molecules.json`, 20 bohr apart)

| run | N_occ | n | [F,D]/fro | [F,D]/perOcc | [F,D]/rmsPair | [F,D]/max | [F,D]/newton | iterations |
|---|---|---|---|---|---|---|---|---|
| H2O | 5 | 19 | 2.83 | 6.32 | 23.7 | 5.49 | 5.20 | 22 |
| H2O_x2 | 10 | 38 | 2.83 | 8.94 | 47.3 | 9.37 | 9.58 | 22 |
| H2O_x4 | 20 | 76 | 2.83 | 12.65 | 94.7 | 11.84 | 13.28 | 20 |
| H2O_x8 | 40 | 152 | 2.83 | 17.89 | 189.3 | 14.34 | 15.06 | 27 |

[F,D]/max and [F,D]/newton grow 2.6-2.9x from N=1 to 8 (√8 = 2.83): [F,D] grows √N against the intensive measures.  perOcc is
intensive by construction for a separable state (the ratio is 2√2·√N_occ exactly).  rmsPair DILUTES by √N relative to the intensive
measures: the cross-fragment pairs carry no gradient, so dividing by every pair over-corrects.  The iteration counts are not a clean
size signal here: the DIIS engage gate is Z²·0.08/32 with Z the WHOLE molecule's charge (`MoleculeSetup.C` l.629), so 8 waters hand
off to DIIS at iteration 3 and one water at 11.  That gate mis-scales too (by Z², against [F,D]'s √N).

### 3b. Basis size (HF, C1, minFD 1e-9)

| run | n | [F,D]/max | [F,D]/newton | [F,D]/rmsPair |
|---|---|---|---|---|
| H2O dzvp / dzvp2 / tzvp | 19 / 25 / 31 | 5.49 / 4.57 / 5.59 | 5.20 / 5.19 / 5.56 | 23.7 / 28.3 / 32.2 |
| CH4 dzvp / dzvp2 / tzvp | 23 / 35 / 43 | 6.28 / 4.96 / 6.26 | 7.83 / 6.85 / 10.32 | 26.8 / 34.6 / 39.0 |
| H2O_x2 dzvp / dzvp2 / tzvp | 38 / 50 / 62 | 9.37 / 8.16 / 8.20 | 9.58 / 6.75 / 8.20 | 47.3 / 56.6 / 64.5 |

[F,D] does NOT grow with the basis (vs max: flat to ±20%): the gradient lives in the low virtuals, and added high-lying functions
carry almost none of it.  The row's √(N_occ·N_virt) model is wrong for the virtual count; rmsPair (÷√N_virt) over-corrects with
basis as well as with size.

### 3c. k mesh vs supercell (Si GPW, SIPP_SR, densityEcut 20, no imposed symmetry, minFD 1e-8)

The same physical state two ways: the primitive cell on an n-mesh, and the n-fold supercell at Γ (folding check: Etot per primitive
cell agrees, -7.4516409 / -7.7784570).

| run | blocks | N_occ | [F,D]/perOcc | [F,D]/max | iterations to [F,D] ≤ 1e-8 | iterations to perOcc ≤ 1.77e-9 |
|---|---|---|---|---|---|---|
| p111 | 1 | 4 | 5.66 | 6.88 | 13 | 13 |
| p211 (k 2x1x1) | 2 | 8 | 6.02 | 5.76 | 12 | 12 |
| s211 (2x1x1 at Γ) | 1 | 8 | 8.00 | 8.44 | 12 | 12 |
| p222 (k 2x2x2) | 8 | 32 | 5.76 | 6.74 | 11 | 11 |
| s222 (2x2x2 at Γ) | 1 | 32 | 16.00 | 17.56 | 12 | 11 |
| p333 (k 3x3x3) | 27 | 108 | 5.76 | 5.45 | 11 | 11 |

Row by row, p222 and s222 agree in fro, perOcc, max and newton to the printed digits (first row: perOcc 4.84e-2 both, max 5.39e-2 /
5.36e-2), while today's [F,D] reads 2.7x higher in the supercell (2.88e-1 vs 7.75e-1; √8 = 2.83).  The k mesh alone does not move
[F,D] (p111 → p333: [F,D]/perOcc 5.66 → 5.76): the worst-block max is k-intensive.  The supercell costs one more iteration at
minFD 1e-8 here; the 1/ln(rate) cost per √N is small while DIIS converges by ~10x per iteration, larger when it crawls.

### 3d. What the measurements say about the candidates

| candidate | size (§3a, §3c) | basis (§3b) | k vs supercell vs irreps | fractional fills | cost |
|---|---|---|---|---|---|
| today: worst-block ‖[F',D']‖_F | √N within a block | flat | NOT invariant (2.7x at 2x2x2; lower symmetry reads higher) | yes | free |
| (i) max_ai \|F_ai\| | intensive | flat | invariant | needs a pseudo-canonical basis (not unitary-invariant inside a degenerate set) | an eigensolve of D' per block |
| (ii) RMS per pair | dilutes 1/√N | over-corrects | invariant | yes | free |
| (iii) max Newton angle | intensive | flat (CH4 ±30%) | invariant | undefined at a zero or negative gap (metals, early iterations read inf) | eigensolves |
| **(iv) RMS per occupied orbital** | intensive (exact for a separable state) | flat | invariant (exactly: the same Σ in every partition) | yes, see §4 | free |

## 4. Proposal (for the user's ruling; not coded)

**The measure.**  The RMS orbital gradient per occupied orbital, over ALL blocks with their weights:

  [F,D]_occ = √( Σ_b w_b ‖[F'_b, D'_b]‖²_F / (2 g Σ_b w_b Tr D'_b) )

with w_b the block's k weight (1 for a molecule), g the full occupation (2 unpolarized, 1 polarized).  For an integer fill
Tr D'_b = g N_occ,b and ‖[F',D']‖ = g√2‖F_vo‖, so [F,D]_occ = √(Σ w‖F_vo‖² / Σ w N_occ): exactly fro/√N_occ of §3.  With smearing
the commutator in the natural-orbital basis is Σ_pq |F_pq|²(n_p−n_q)², so the definition stays meaningful and Tr D' counts the
electrons.  Why √ of a ratio: ‖F_vo‖² is extensive (a sum over occupied orbitals of each orbital's squared gradient), so the square
is divided by an extensive count, the occupied-orbital count, not the pair count (which over-corrects, §3a/§3b) and not by a
per-element size (CP2K OT, PySCF's option, which dilute).  Its physical reading: the second-order energy error per occupied orbital
is ≈ [F,D]²_occ/Δε, an intensive quantity.  It is also the one candidate that reads the same state the same way whether the cell is
split into k points, a supercell or irreps, which today's measure does not.

Cost: none beyond today (the per-block commutator norms are already computed; the traces are free).  The worst-block max is replaced
by a weighted sum, so this also reverses the 2026-10-28 "worst irrep" ruling for the STOP measure; the per-block norms stay available
for the accelerators' own use (DIIS weights, the trace column of the worst block) if wanted.

**The floor gate, restated.**  Row 381's transform bound β_b bounds ‖[δF'_b, D'_b]‖_F per block.  By the triangle inequality on the
weighted 2-norm, δ[F,D]_occ ≤ √( Σ_b w_b β_b² / (2 g Σ_b w_b Tr D'_b) ), so the floor is η_T times that, the same η_T (a ratio,
delivered/bound per block, measured on single-block atoms where both forms coincide up to the constant).  The gate stays
max(minFD, floor); the console and policy rows print both measures during the transition.  The floor does not become intensive: β_b
grows with the block (a roundoff of an extensive sum), so a bigger system still floors higher in the new measure, as it must.

**minFD's meaning and default.**  For a typical small run [F,D]/[F,D]_occ = 2√2·√N_occ ≈ 5.7 (Si primitive, N_occ 4) to 6.3 (H2O,
N_occ 5), 12 for Kr (N_occ 18).  So: default `scf.minFD` 1e-5 → **2e-6** in the new measure (small molecules and primitive cells keep
their stop to within an iteration; supercells, multi-molecule boxes and heavy atoms stop at the same per-orbital quality instead of
being held tighter).  Every minFD stated in a deck or a test is re-judged by converting at its own system: minFD_occ = minFD/(g√2·√N_occ),
rounded; expect movers in the stop iteration and energies by ≲ ε, judged per CLAUDE.md (anchordiff at 1e-10 plus the independent
route), never by refreshing.

**Also to restate in the same measure** (same reason, separate rows if ruled): the molecular DIIS/GDM engage gates (Z²·0.08/32 on the
whole molecule's Z, §3a), the ladder's and GDM's [F,D]-scaled gates, and `minDeltaFD` where still used.

**Rejected alternatives.**  (i) the max element: intensive and cheap enough, but not invariant under rotations within a degenerate
set without a pseudo-canonical eigensolve per block, and noisier row to row (§3b ±20%).  (ii) RMS per pair: dilutes with size and
over-corrects with basis.  (iii) the Newton angle: undefined for metals and before aufbau settles (reads inf); worth keeping as a
DIAGNOSTIC (`fd_measures` prints it).


## 5. Implemented (lane H, 2026-12-21, lane-h-fdocc)

Ruling (user 2026-12-21, verbatim): "OK got it, we can do both steps now."  Hub face (user 2026-12-21, verbatim): "Yes to both, rename to
FDAt".

- **The measure** is §4's, with per-block capacity: \([F,D]_\mathrm{occ}=\sqrt{\sum_b w_b d_b\|[F'_b,D'_b]\|^2/(2c_b^2)\,/\,\sum_b w_b d_b\,\mathrm{Tr}D'_b/c_b}\)
  with w the block's sampling weight, d its spatial degeneracy (a wedge k point's star, an atom's 2l+1: a block's D' carries it in its
  occupations) and c = g d its orbital capacity (`SCFAccelerators::OccupiedNorm`, `BlockShare`).  Each per-irrep accelerator keeps its
  block's share; the managers fold them (`GetErrorPerOccupied`), the wave function too for a side-effect-free reading (`FDAt`, returning
  both measures).
- **What reads which.**  MinFD and the roundoff floor read [F,D]_occ (the trace's gated `[F,D]` column).  The worst block's
  \(\|[F',D']\|_F\) stays the accelerators' own measure (DIIS/GDM engage gates, the ladder, the adaptive mixer, GDM's energy floor, the
  restored-stage cap) and the stagnation gate MinDeltaFD; the trace prints it as `[F,D]max`, and every Iterate prints both at its stop
  (`[F,D] at stop:`, report keys `fdAtStop` / `fdMaxAtStop`).
- **The floor** folds its blocks' bounds with the same weights (`FoldedFloor`), η_T unchanged.  Kr/Xe Gaussian now floor at
  [F,D]_occ 1.2e-9 / 2.7e-9 (worst block 9.6e-9 / 5.3e-8, as before).
- **Default** `scf.minFD` 2e-6 (`DefaultMinFD`); policy `FDStopMeasure` (verdict choose) names the measure and where MinFD came from.
- **Checks.**  H2O 16 iterations at the new default, as at the old (stop 4.1e-7 occ / 2.6e-6 max); eight separated waters stop at 5.4e-7
  occ (9.6e-6 max: the old gate would have held them to 1e-5 of a measure 17.9x the per-orbital one).  Si k222 vs its 2x2x2 supercell at
  Γ: the identical [F,D]_occ 2.915e-8 at the stop, 10 iterations each, the same E per primitive cell (worst block 1.7e-7 vs 4.7e-7).
- **Conversion of stated minFDs.**  Every deck in the repo states `"off"`.  Every C++ statement was divided by the ratio worst/occ of
  the tests that use it, read at their stops in a data sweep (`~/Code/qchem6-runs/sweeps/fdocc/ratios.tsv`, 631 tests; median 5.7,
  range 1.4 (one-orbital blocks, DHF) to 34 (a 16-atom Si box)), rounded to one figure.  Molecules (M_DFT, the Molecule harness) 6.3,
  A_PP 3.4, A_DHF 1.4, A_DFT 9.8, GPW boxes 3.7, NaF/Si 5.7, the radial Kr/Xe floor tests ~15; the atom harness's Z-scaled tables are
  divided by a named `kAtomFDMeasureRatio` = 5 (the 116 atom cases' median).  M_Calculation's loose 1e-4 went to 1e-5 (the nearest,
  2e-5, left its E anchor 1.1e-8 out at 1e-8).  The fixed-D operator pins read `[F,D]max`, the measure their anchors were set in.
