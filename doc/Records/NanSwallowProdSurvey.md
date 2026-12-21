# NanSwallowProdSurvey: where production code takes a max (or min) that drops a NaN

A RECORD (evidence for CleanCode row D-NAN-SWALLOW-PROD; it holds no open work).  Lane A, 2026-12-20, at the controller's request after the
test-side sweep (D-NAN-SWALLOW-GATE, closed the same day, `doc/Records/CleanupHistory3.md`).  A read-only survey by a subagent of lane A's
session, the top two rows spot-checked by hand (IrrepCD.C:660 and SolidCalculation.C:4584 read exactly as described).  Line numbers are at
origin/main 3ab1a1d2a (land130).

THE DEFECT: `m = std::max(m, std::abs(x))` returns m when x is NaN (NaN > m is false), so a NaN reads as the previous max (often 0); the same for
Blaze's `max(abs(v))` (scalar max `a<b ? b : a`), `std::max_element`, `std::max({...})`, `if (d>m) m=d`, and the mirror `std::min` accumulation
of a smallest gap / eigenvalue.  A gate `m < tol` then PASSES on a NaN iterate.


Scope: 268 unique hit lines from the starting greps, plus `std::min` self-accumulations (`x=std::min(x,...)`), with `src/**/tests/` removed.
Note: `std::max({a,b,c})` (initializer list) and `if (d>m) m=d` drop a NaN the same way. Both turn up beside some hits (GridAudit's `T.maxAbsΔH`). The greps did not search for either pattern on its own.

| file:line | what the max measures | what it decides or reports | risk |
|---|---|---|---|
| **Stop gates and convergence** | | | |
| src/ChargeDensity/Internal/Imp/IrrepCD.C:660 | per-block max\|D_new - D_old\| (starts at 0) | CP2K Δρ measure `GetMaxChangeFrom`, the SCF gate under `Measure::MaxΔD` (SCFIterator.C:736) | a NaN D block reads as Δρ = 0 and counts as converged |
| src/ChargeDensity/Imp/Blocked_CD.C:590 | max over blocks of the per-block value above | same SCF Δρ gate | a NaN block is dropped, so the gate reads the other blocks |
| src/Calculation/Imp/SolidCalculation.C:4584 | max\|U_next - U_cur\| over estimated manifolds | outer +U self-consistency stop `dmax<loop.tolU_eV` sets `R.converged=true` | a NaN U estimate reads as dU = 0, so the U loop is declared converged |
| src/Hamiltonian/Imp/Dispersion.C:60-61 | per-atom change in D3 virial / gradient between extrapolations | D3 extrapolation settle test (`Change`) | NaN virial/gradient components are dropped, so the extrapolation reads settled (only the E term carries a NaN through) |
| src/Optimize/Imp/Minimize.C:13 (used at :39-40, :73) | max\|g\|, max\|step\| | geometry-optimizer stop rule; the trace column `maxGradient` | a NaN gradient component reads as small. The stop is saved only by the co-gate `Rms<=`; the trace column still prints a finite max |
| src/Calculation/Imp/AtomCalculation.C:868 | max over terms of \|E_a - E_b\| between two grids | atom grid pilot climb distance (stop/raise) | a NaN term energy reads as distance 0, so the grid is called settled |
| src/Calculation/Imp/MoleculeCalculation.C:960-961, 969-970 | max\|ΔE_t\| / max\|ΔH_rq\| between Becke meshes (+ scale) | molecular Becke mesh pilot distance (`ClimbBeckeMesh`) | a NaN term or matrix element reads as settled, so the mesh is not raised |
| src/Calculation/Imp/SolidCalculation.C:3367 | max\|ΔH\| between two Becke meshes | solid raster-pilot Becke-mesh H distance | a NaN reads as distance 0, so the climb stops |
| src/Calculation/Imp/SolidCalculation.C:3522 | max\|B_k - A_k\| between two density-ball references | ball-pair distance in CalibrateRasters | a NaN reads as distance 0, so the ball is not raised |
| src/Calculation/Imp/SolidCalculation.C:3268-3269, 3283, 3539-3540 | max over terms of the XC/Eee readings (`d`, `needL0`) | raster-pilot XC/Hartree demands and the ball-climb decision | a NaN term reading is dropped and no raster or L0 raise fires |
| src/Calculation/GridAudit.C:69 (+ `d>T.maxAbsΔH` at :70) | per-term max\|ΔH_ij\| | `largest==0` skips the term as "identical"; `maxAbsΔH` feeds the pilot demands | an all-NaN ΔH reads as 0 and the term is skipped as unchanged |
| src/Calculation/Imp/SolidCalculation.C:2615 (+ :2616) | same, solid FoldΔH copy | same skip, and the pilot's maxAbsΔH | same: a NaN term is skipped as "analytic" |
| src/Calculation/Imp/SolidCalculation.C:2627-2628 | max over channels of S-norm ΔH and [ΔH,D'] (fdΔ, fdTotal) | grid-audit stationarity reading (GridAuditTerm::fdΔ) | NaN channels are dropped, so the stationarity reading looks clean |
| **Accelerators and solvers** | | | |
| src/SCFAccelerator/Internal/Imp/SCFAcceleratorDIIS.C:136 | DIIS error scale max_i⟨E_i,E_i⟩ | relative-SV prune gate `svMin<SVTolRel*scale`, `scale==0` | a NaN error norm is dropped: the history is purged as "exact" or the prune is blind |
| src/SCFIterator/Imp/SCFIterator.C:1309, 1315, 1398, 1417, 1448 | GDM line-search best E_t / best [F,D]_t (`std::min`) | the trial value the STALLED test reads | a NaN trial is ignored silently (never reported as a NaN step) |
| src/SCFIterator/Imp/SCFIterator.C:1539 | prevBest = min(prevBest, best) | GDM STALLED short-circuit | a NaN best never registers, so the stall test misjudges |
| src/ChargeDensity/Internal/Imp/GSpaceMixer.C:45 (via src/Math/Projections.C:57) | mixer residual max\|ρ̃_out-ρ̃_in\| over channels / G | returned by `Mix` (the comment says the gate no longer reads it); reported | a NaN residual reads as 0 or small |
| src/Response/Imp/Solver.C:76, 102 | unit-scale guard max\|δD_ij\| | `s==0` returns x, or the zero vector (K[0]=0) | a NaN δD reads as zero, so the response operator silently returns zero |
| src/Response/Imp/Solver.C:342 | max Krylov residual over q | sets the χ realness tolerance | a NaN residual is dropped and the tolerance comes out too tight or meaningless |
| **Policy readings, health detectors, audits** | | | |
| src/Calculation/Imp/SolidCalculation.C:1456 (+ :523 MaxSiteMoment) | peak integrated site moment over iterations (and the seed) | magnetic-collapse detector (`HasOrder`, `kCollapseFraction*OrderPeak`) | NaN moments are dropped and the collapse verdict reads off a stale peak |
| src/Calculation/Imp/SolidCalculation.C:1485 | peak Eee over iterations | run-diagnostics Hartree ratio detector | a NaN Eee is dropped, so the detector stays quiet |
| src/Hamiltonian/Internal/PWTerms.C:344 | potential range [lo,hi] (min/max of v) | TermRangeAudit / QuotientRangeRaster policy (rebuild a rung finer) | NaN v is dropped, so the range audit passes and no rebuild fires |
| src/Hamiltonian/Internal/Imp/PWTerms_XC.C:130 | seed F_xc max\|M_ii\| | sets the XC tolerance τ (`A.target/itsSeedPH`) | a NaN diagonal is dropped, so τ is set from the rest |
| src/Calculation/Imp/SolidCalculation.C:4067, 4069, 4081, 4135-4136 | XC sampler audit: max\|δρ\|, vMax, max\|δH\|, max\|H_ref\|, max\|ΔH\| | `AuditXCSampler` verdict | NaN samples are dropped and the sampler is certified |
| src/Calculation/Imp/SolidCalculation.C:2658 | spectral norm of ΔH (max\|eig\|) | near-null rigorous bound (`NearNullOf`) | a NaN eigenvalue is dropped, so the bound is too small |
| src/ChargeDensity/Internal/Imp/DensitySampler_Singles.C:37-39 | max\|ρ0-ρ\|, max\|m0-m\| / max\|ρ\| | R2.1 group residual (`GroupResidual` health) | a NaN density reads as perfectly symmetric |
| src/Mesh/Internal/FoldedMesh.C:169-170 | max norm of the GGA adjoint's change under symmetrization | `AdjointGroupResidual` health | a NaN adjoint reads as invariant |
| src/ChargeDensity/Internal/Imp/DensitySampler_FitAtPoints.C:79 | min ρ at the fit points (`std::min`) | xcFitAtPoints health report, negative-density warning | a NaN ρ is skipped, so the warning does not fire |
| src/ChargeDensity/Internal/Imp/DensitySampler_FitAtPoints.C:167 | max metric eigenvalue wmax | relative-tolerance drop of metric modes | a NaN eigenvalue is dropped, so the drop count is wrong |
| src/BasisSet/Radial/IrrepBasisSet.C:228 | max metric eigenvalue wmax | drop or `inv(G)` decision | same |
| src/BasisSet/Imp/Conditioning.C:81 | min overlap eigenvalue over blocks (`std::min`) | basis conditioning reading (`MinOverlapEigenvalue`) | a NaN λ is skipped, so the basis reads well-conditioned |
| src/LASolver/OverlapConditioning.C:40 | min\|λ\| of S (`std::min`) | cond number in AnalyzeOverlap ([basis trim] reading) | a NaN λ is skipped, so cond reads finite |
| src/LASolver/Imp/NearNullSubspace.C:74-75 | min λ over blocks (`std::min`) | near-null `LambdaMin` | a NaN is skipped, so λ_min comes from the rest or is +inf |
| src/Calculation/Imp/OrthoDropFloorPolicy.C:74 | min kept λ (`std::min`) | policy row `keptLambdaMin` | a NaN kept λ is skipped in the policy report |
| src/LASolver/Internal/Imp/LASolverLapack.C:207 | max\|S-I\| | refuses Ortho::Orthonormal if > 1e-12 | a NaN S passes the identity check |
| src/LASolver/Internal/Imp/LASolverLapack.C:331, 339 | max pivot diagonal (pivoted Cholesky) | stop tolerance and pivot choice | NaN pivots are dropped, so the rank reveal goes wrong |
| src/Calculation/Imp/MoleculeCalculation.C:702 | max\|J_route - J_ref\| | molecular `CoulombAudit` | a NaN J element passes the audit |
| src/Calculation/Imp/SCFState.C:721 | max\|Im D\| (+ scale) | restart REFUSAL (Realness) `imax>1e-12*scale` | a NaN saved D passes, so the restart is accepted as real |
| src/BasisSet/Gaussian/Evaluators/PG_Cart_MnD/Evaluator.C:3270 | orbit max\|D_scr\| (density-aware screen) | magnitude screen (terms kept or killed) | a NaN \|D\| is dropped, the term is screened out, and H comes out finite with the NaN hidden |
| src/Orbitals/Imp/Orbitals.C:67 | min/max eigenvalue | Fermi-fill μ bracket | a NaN level is left outside the bracket and the fill goes on |
| src/SCFIterator/Imp/SCFIterator.C:2172 | max\|f_adopted - f_saved\| | AdoptConvergedOrbitals occupation check (returned) | a NaN occupation reads as a match |
| src/ChargeDensity/Internal/TransitionDensity.C:207-208 | max\|δD\|, max\|δD - δDᵀ\| | throws if δD is not symmetric | a NaN δD passes the symmetry check |
| src/Response/Imp/OrbitalFrame.C:26-28 | max\|M\|, anti-Hermitian part, max\|Im\| | ToAO refusal of a non-Hermitian δD | a NaN δD passes |
| src/Response/Imp/Solver.C:312-313 | q-star audit max\|χ_gen - χ_solved\| / max\|χ\| (`std::max({..})`) | refusal `!(worst<=starTol*scale)` | NaN χ elements are dropped and the audit passes |
| src/Response/Imp/Probe.C:128-129 | max\|Re\|, max\|Im\| of probe sums | realness refusal and `imagRatio` | a NaN passes as real |
| src/Response/Imp/Response.C:195 | max\|CᴴFC - ε\| | `EigenpairResidual` audit | a NaN element reads as an exact eigenpair |
| src/Response/Imp/LittleGroup.C:15, 46, 66, 68 | max\|V_g - χB\| residual, scale | which little-group ops are accepted; `itsWorstV` | a non-first NaN residual is dropped and the op is accepted |
| src/Calculation/Imp/BandFields.C:214, 217 | max\|ψ\|, max\|Im e^{-iθ}ψ\| | band-field realness refusal | NaN components pass as real |
| **Reported-only readings** | | | |
| src/Calculation/Imp/DeckRun.C:484, 486, 496 | max\|g\|, off-symmetric force / stress | relax record and printout | prints a finite value for a NaN gradient or stress |
| src/Hamiltonian/Internal/Imp/Hubbard.C:391, 723 | min captured fraction, max occupation eigenvalue | [+U projector] / occupation printout | prints a stale or initial value |
| src/WaveFunction/Imp/EigenRows.C:54 | e_HOMO (max occupied e) | eigen-row report | a NaN level is skipped |
| src/Symmetry/BlockedMatrix.C:141; src/Math/Projections.C:106-107, 175 | library `MaxAbs()` helpers | no production caller found by grep (tests / future clients) | a NaN entry reads as 0 for any future gate |

**Counts:** 268 hit lines scanned; 91 kept (grouped into the 50 rows above); 177 dropped. The dropped lines were integer/L/index maxes, exponent or PP tables read from input, geometric bounds and radii, grid extents, print widths, diagnostics-only printouts (IrrepCD IPR, IrrepWF H dump, DensitySampler `[xc route]`), and `Davidson.C:113`, which is already NaN-guarded.

Fix in one phrase: route these through `qchem::NanMax`, or an `isfinite` check before the gate.
