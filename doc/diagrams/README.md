# doc/diagrams

Design diagrams (SVG) and measurement plots (PNG), one line each.  The records and plans embed them by path (`diagrams/<file>`).

## Design diagrams

- `library_dag.svg`: the link DAG of the project modules (every `qc*` library, plus `qchem` = Calculation + SCFIterator), drawn as the
  transitive reduction of CMake's direct link edges, higher rows depending on lower ones; test / CLI support libraries dashed.  Redraw:
  `cmake --graphviz=/tmp/qchem.dot build/Release` then `python3 -I doc/diagrams/library_dag.py /tmp/qchem.dot doc/diagrams/library_dag.svg`.
- `chargedensity_hierarchy.svg`: qcChargeDensity's density-leaf class hierarchy after RealComplexPlan Step 3c-2b (lineage is the class
  axis, the block scalar the template axis; capability faces reached by cross-cast).
- `delta_rho_dataflow.svg`: who needs what from whom for ρ on the delta (singles) XC route, across qcHamiltonian, qcFitting and
  qcChargeDensity: the forward pass (build ρ) and the adjoint pass (build H and E).
- `pp_molecular_vs_pw.svg`: the pseudopotential Hamiltonian, molecular (`Ham_PP`) beside plane-wave/lattice (`Ham_PW_DFT`): the shared
  spine and where the two diverge.
- `pw_hartree_dataflow.svg`: the plane-wave Hartree matrix (`PW_Hartree`) data flow: setup through the basis factory, then the per-iteration
  reciprocal-space path.
- `salc_call_flow.svg`: the SymmetryAdapt call flow, from Structure and the raw basis to the abelian group and the SALCs.
- `scf_hf_call_flow.svg`: one SCF iteration and the Hartree-Fock Fock build (`DoSCFIteration` → per-irrep `CalculateH` →
  `Hamiltonian::GetMatrix`).
- `scf_strategy_roles.svg`: SCF convergence as role seams with one shared extrapolator, the occupation seam and smearing
  (`Records/SCFStrategyPlan.md`).
- `structure_symmetry_design.svg`: steps 1 and 2 of 4 built: who makes a structure's symmetry group and which face each client holds
  (`SymmetryClientsPlan.md`).  Redraw: `dot -Tsvg structure_symmetry_design.dot`.
- `mesh_symmetry_design.svg`: step 3 as drafted, not built: from the choice of the group to the folded mesh (`SymmetryClientsPlan.md`).
  Redraw: `dot -Tsvg mesh_symmetry_design.dot`.

## Measurement plots

Each plot sits beside its data and the script that draws it.  `python3 -I doc/diagrams/pair_routing_eta.py` (matplotlib + numpy)
redraws both pair-routing plots from their `.json`.

- `pair_routing_eta_round1.png`: 2026-12-11, lane A's ε_route campaign, round 1, 10 cases (Al, Li, Si, NaF, H₂O and O₂ boxes, MnO k222,
  NiO, MnO₂ r015 and dD).  y: η = delivered error / ε_route at a fixed converged D (energy per atom, and max|ΔH_ij|), against every pair on
  the finest level, ε_route 1e-3 to 1e-9.  x: three candidate predictors (α_max, shell pairs per atom, λ_min(S)).
- `pair_routing_eta_round2.png`: 2026-12-12, round 2, 13 cases (round 1 plus Si16, LiF and TiO₂).  y as round 1.  x: α_max (bohr⁻²),
  nominal ionic charge per atom, and the trace gap.  Grey line: the least-squares fit; dashed line: the envelope the routing rule uses
  (η_E/atom ≤ 0.072 α_max^0.83, η_H ≤ 0.45 α_max^1.06).
- `pair_routing_eta_factorial.png`: 2026-12-13, round 3, a 2³ factorial at fixed D on TiO₂ and MnO₂: cutoffFactor 2/4 × raster x 0/16 ×
  basis standard/dense-d (same α_max, more tight d-d pairs).  Top: main effects and two-way interactions on log₁₀ η (bars: the max over
  ε_route, which the envelope bounds; rings: the median).  Bottom: η_H at each ε_route, per arm.  The basis and C carry η_H; raster x does
  not.  `python3 -I doc/diagrams/pair_routing_eta_factorial.py` redraws it from `pair_routing_eta_factorial.json`.
- `vlong_eta.png`: 2026-12-14, lane A's η_vlong study (`doc/Records/VLongEtaStudy.md`), 13 cases at a fixed D with the V_long raster stated.
  Left: η_H = max|ΔH| / vlocEps against the hardest species' Z_ion, with the fit and the envelope 1.5 × (fit + largest positive residual).
  Right: η_E per atom, which no X carries (dashed: 1.5 × its largest point).  Hollow markers are molecules in a box; a triangle is a
  censored upper bound.  `python3 -I doc/diagrams/vlong_eta.py` redraws it from `vlong_eta.json`.
