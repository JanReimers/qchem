# doc/diagrams

Measurement plots (PNG), with the data and the script that draws them beside each one.  `python3 -I doc/diagrams/pair_routing_eta.py`
(matplotlib + numpy) redraws both pair-routing plots from their `.json`.

- `pair_routing_eta_round1.png`: 2026-12-11, lane A's ε_route campaign, round 1, 10 cases (Al, Li, Si, NaF, H₂O and O₂ boxes, MnO k222,
  NiO, MnO₂ r015 and dD).  y: η = delivered error / ε_route at a fixed converged D (energy per atom, and max|ΔH_ij|), against every pair on
  the finest level, ε_route 1e-3 to 1e-9.  x: three candidate predictors (α_max, shell pairs per atom, λ_min(S)).
- `pair_routing_eta_round2.png`: 2026-12-12, round 2, 13 cases (round 1 plus Si16, LiF and TiO₂).  y as round 1.  x: α_max (bohr⁻²),
  nominal ionic charge per atom, and the trace gap.  Grey line: the least-squares fit; dashed line: the envelope the routing rule uses
  (η_E/atom ≤ 0.072 α_max^0.83, η_H ≤ 0.45 α_max^1.06).
