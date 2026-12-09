# The site-partition table: Becke, SSF, Laqua, and the two size adjustments, measured (RECORD)

Lane B, 2026-12-08/09, on main a105e6279 plus lane B's landings up to land50 (the partition family 8a5110d92, the tight gather bound
a3e0bf80e, the radius-relative mesh match 2d0d6a2a2).  Asked by the user (2026-12-08):

> what we really need to know is the # of points needed to reach one of the epsilon gates.  Intuitively I would expect the size-adjusted
> partition to be more efficient than the midpoint partition for a given structure.

The user then added the hypothesis that the size-adjusted methods lower the error floor but cost efficiency, and asked whether the ×9-27
periodic image count is real or an artefact of the loose bound.

**VERDICT (scope: the ionic/polar molecules LiF, NaF, TeF₆, the homonuclear N₂, and the NaF and Si cells).**
- Plain Becke reaches ε on the fewest points on every molecule.
- Both size adjustments RAISE the Coulomb floor and the XC floor; they do not lower them.
- On the NaF cell, the size-adjusted gather cost is real under the rigorous bound.
- SSF is the one variant cheaper than plain anywhere: the Si cell (43k points against 109k), and second on the NaF cell.
- The default stays plain Becke.  A default change, if any, is the user's call under pin 10.

## 1. Method
- **Partitions.**  All 12 combinations of the three axes of `qcMesh::Partition<Cell, Normalisation, Shift>` (`src/Mesh/BeckePartition.C`):
  - cell: Becke (order 2 on molecules, 3 on solids) or SSF (a = 0.64);
  - normalisation: Plain, or Laqua (R_cut 5 bohr);
  - shift: None, Bragg–Slater (Becke 1988, χ = R_i/R_j), or Treutler–Ahlrichs (χ = √(R_i/R_j)).
  - Redundant cases are skipped where an axis cannot act: no shift on a homonuclear molecule or cell, and Laqua only where a bond exceeds R_cut.
- **Molecules** (LDA, dzvp, the molecular default δ Hartree):
  - The deck states only `mesh.partition`, at accuracy ε = 1e-5, so the pilot climbs the XC mesh AND the δ-Hartree mesh (`climbsHartree`) until both meet ε × atoms.
  - A postSCF `coulombAudit` gives dE_H, the δ Hartree's error against the exact J at the run's own D.
  - **XC err = E − dE_H − E_ref.**  E_ref is the same molecule at (400, GL101) with the exact J.  The Becke and SSF references agree to 1e-9 (LiF), 3e-8 (NaF) and 1.5e-9 (N₂).
- **Floors**: every partition at a fixed generous (140, 89), the top of the ladder.  This separates the partition's own error from the climb.
- **Solids** (Γ, free, ε 1e-5 × atoms):
  - The deck states `mesh {"cellKind":"Becke","partition":...}` (kind alone), and the raster pilot climbs it.
  - The Hartree is G-space (no partition), so only XC is measured.
  - E_ref: plain Becke at (120, GL65).
- **Times**: run s = setup + SCF from the run record.  The console's `[wall]` also counted the wait for a heavy slot, so it is not used.
- **Decks**: `~/Code/qchem6-runs/{LiF,NaF,N2,TeF6,NaF_rocksalt,Si_diamond}/{part,floor}_*.json`.  Records `<structure>.rNNN.json` sit beside them.

## 2. Points to ε (molecules: the pilot's settled mesh, or the ladder's top when unsettled)
### LiF   E_ref (400, GL101): Becke -105.16753087269919  SSF -105.16753086343574  (|diff| 9.263445122087433e-09)
| partition | mesh | points | settled | XC err vs ref | dE_H | mesh builds (n, s) | run s (setup + SCF) |
|---|---|---|---|---|---|---|---|
| Becke_Laqua_BraggSlater | (140, 53) | 266977 | false | +1.04e-05 | +1.68e-04 | 15, 7.7 | 42 |
| Becke_Laqua_None | (80, 47) | 179232 | true | +6.31e-07 | +2.29e-05 | 13, 5.4 | 28 |
| Becke_Laqua_TreutlerAhlrichs | (140, 65) | 402754 | false | +1.75e-06 | +2.34e-04 | 22, 13.3 | 64 |
| Becke_Plain_BraggSlater | (140, 53) | 266977 | false | +1.04e-05 | +1.68e-04 | 15, 7.6 | 37 |
| Becke_Plain_None | (80, 47) | 179232 | true | +6.31e-07 | +2.29e-05 | 13, 4.3 | 22 |
| Becke_Plain_TreutlerAhlrichs | (140, 65) | 402754 | false | +1.75e-06 | +2.34e-04 | 22, 18.1 | 87 |
| SSF_Laqua_BraggSlater | (140, 35) | 107391 | false | +3.20e-05 | +1.98e-04 | 13, 3.0 | 19 |
| SSF_Laqua_None | (140, 77) | 743652 | false | +9.66e-07 | -1.71e-05 | 21, 14.2 | 75 |
| SSF_Laqua_TreutlerAhlrichs | (140, 89) | 981990 | false | -3.16e-07 | +5.03e-04 | 16, 12.8 | 88 |
| SSF_Plain_BraggSlater | (140, 35) | 107391 | false | +3.20e-05 | +1.98e-04 | 13, 2.7 | 17 |
| SSF_Plain_None | (140, 77) | 743652 | false | +9.66e-07 | -1.71e-05 | 21, 14.3 | 77 |
| SSF_Plain_TreutlerAhlrichs | (140, 89) | 981990 | false | -3.16e-07 | +5.03e-04 | 16, 9.8 | 74 |

### NaF   E_ref (400, GL101): Becke -259.2258387037206  SSF -259.2258386751187  (|diff| 2.860190306819277e-08)
| partition | mesh | points | settled | XC err vs ref | dE_H | mesh builds (n, s) | run s (setup + SCF) |
|---|---|---|---|---|---|---|---|
| Becke_Laqua_BraggSlater | (140, 53) | 267114 | false | -4.25e-06 | -9.06e-04 | 20, 9.9 | 56 |
| Becke_Laqua_None | (120, 29) | 71768 | true | +2.95e-07 | -4.73e-07 | 11, 2.0 | 14 |
| Becke_Laqua_TreutlerAhlrichs | (100, 53) | 192106 | true | -5.47e-07 | -2.83e-04 | 17, 6.0 | 38 |
| Becke_Plain_BraggSlater | (140, 53) | 267114 | false | -4.25e-06 | -9.06e-04 | 20, 9.8 | 57 |
| Becke_Plain_None | (120, 29) | 71768 | true | +2.95e-07 | -4.73e-07 | 11, 2.0 | 14 |
| Becke_Plain_TreutlerAhlrichs | (100, 53) | 192106 | true | -5.47e-07 | -2.83e-04 | 17, 6.0 | 37 |
| SSF_Laqua_BraggSlater | (140, 89) | 968940 | false | -2.52e-05 | -1.28e-04 | 17, 10.7 | 102 |
| SSF_Laqua_None | (140, 35) | 111986 | false | +1.30e-06 | -1.55e-05 | 13, 3.1 | 20 |
| SSF_Laqua_TreutlerAhlrichs | (140, 53) | 246997 | false | -1.66e-06 | +1.41e-04 | 15, 4.5 | 38 |
| SSF_Plain_BraggSlater | (140, 89) | 968940 | false | -2.52e-05 | -1.28e-04 | 17, 11.2 | 108 |
| SSF_Plain_None | (140, 35) | 111986 | false | +1.30e-06 | -1.55e-05 | 13, 3.3 | 21 |
| SSF_Plain_TreutlerAhlrichs | (140, 53) | 246997 | false | -1.66e-06 | +1.41e-04 | 15, 5.5 | 38 |

### N2   E_ref (400, GL101): Becke -108.65813389937182  SSF -108.65813389788914  (|diff| 1.4826753158558859e-09)
| partition | mesh | points | settled | XC err vs ref | dE_H | mesh builds (n, s) | run s (setup + SCF) |
|---|---|---|---|---|---|---|---|
| Becke_Laqua_BraggSlater | (100, 29) | 59698 | true | -6.16e-07 | +1.06e-05 | 11, 6.9 | 22 |
| Becke_Laqua_None | (100, 29) | 59698 | true | -6.16e-07 | +1.06e-05 | 11, 4.9 | 16 |
| Becke_Laqua_TreutlerAhlrichs | (100, 29) | 59698 | true | -6.16e-07 | +1.06e-05 | 11, 5.7 | 19 |
| Becke_Plain_BraggSlater | (100, 29) | 59698 | true | -6.16e-07 | +1.06e-05 | 11, 3.6 | 13 |
| Becke_Plain_None | (100, 29) | 59698 | true | -6.16e-07 | +1.06e-05 | 11, 3.0 | 12 |
| Becke_Plain_TreutlerAhlrichs | (100, 29) | 59698 | true | -6.16e-07 | +1.06e-05 | 11, 7.0 | 22 |
| SSF_Laqua_BraggSlater | (140, 41) | 231472 | false | +1.47e-07 | -2.97e-05 | 15, 7.6 | 28 |
| SSF_Laqua_None | (140, 41) | 231472 | false | +1.47e-07 | -2.97e-05 | 15, 7.6 | 28 |
| SSF_Laqua_TreutlerAhlrichs | (140, 41) | 231472 | false | +1.47e-07 | -2.97e-05 | 15, 7.7 | 28 |
| SSF_Plain_BraggSlater | (140, 41) | 231472 | false | +1.47e-07 | -2.97e-05 | 15, 7.6 | 28 |
| SSF_Plain_None | (140, 41) | 231472 | false | +1.47e-07 | -2.97e-05 | 15, 7.7 | 28 |
| SSF_Plain_TreutlerAhlrichs | (140, 41) | 231472 | false | +1.47e-07 | -2.97e-05 | 15, 7.6 | 27 |

### TeF6   E_ref = plain-Becke FLOOR (140, 89) minus its dE_H: Becke -7194.672835258993  SSF None  (|diff| -)
| partition | mesh | points | settled | XC err vs ref | dE_H | mesh builds (n, s) | run s (setup + SCF) |
|---|---|---|---|---|---|---|---|
| Becke_Plain_BraggSlater | (140, 65) | 1375316 | false | +4.11e-05 | -1.64e-03 | 16, 69.3 | 874 |
| Becke_Plain_None | (120, 47) | 947104 | true | -3.52e-06 | -1.39e-04 | 17, 47.0 | 391 |
| Becke_Plain_TreutlerAhlrichs | (140, 65) | 1400858 | false | +7.05e-06 | +2.59e-04 | 21, 117.5 | 1382 |
| SSF_Plain_None | (140, 65) | 1092626 | false | -2.31e-05 | +1.12e-03 | 17, 45.3 | 416 |
| SSF_Plain_TreutlerAhlrichs | (140, 65) | 1109942 | false | -3.15e-05 | +3.16e-03 | 16, 45.1 | 428 |

## 3. Floors: every partition at (140, 89)
### LiF   E_ref (400, GL101): Becke -105.16753087269919  SSF -105.16753086343574  (|diff| 9.263445122087433e-09)
| partition | mesh | points | settled | XC err vs ref | dE_H | mesh builds (n, s) | run s (setup + SCF) |
|---|---|---|---|---|---|---|---|
| Becke_Laqua_BraggSlater | (140, 89) | 1091880 | false | +1.02e-05 | +1.71e-04 | -, 0.0 | 77 |
| Becke_Laqua_None | (140, 89) | 1122840 | false | +5.91e-08 | +3.05e-05 | -, 0.0 | 80 |
| Becke_Laqua_TreutlerAhlrichs | (140, 89) | 1117530 | false | +1.72e-06 | +2.34e-04 | -, 0.0 | 102 |
| Becke_Plain_BraggSlater | (140, 89) | 1091880 | false | +1.02e-05 | +1.71e-04 | -, 0.0 | 66 |
| Becke_Plain_None | (140, 89) | 1122840 | false | +5.91e-08 | +3.05e-05 | -, 0.0 | 84 |
| Becke_Plain_TreutlerAhlrichs | (140, 89) | 1117530 | false | +1.72e-06 | +2.34e-04 | -, 0.0 | 83 |
| SSF_Laqua_BraggSlater | (140, 89) | 970830 | false | +1.59e-05 | +4.44e-04 | -, 0.0 | 75 |
| SSF_Laqua_None | (140, 89) | 1001880 | false | +5.33e-07 | -1.11e-05 | -, 0.0 | 80 |
| SSF_Laqua_TreutlerAhlrichs | (140, 89) | 990090 | false | -3.16e-07 | +5.03e-04 | -, 0.0 | 84 |
| SSF_Plain_BraggSlater | (140, 89) | 970830 | false | +1.59e-05 | +4.44e-04 | -, 0.0 | 71 |
| SSF_Plain_None | (140, 89) | 1001880 | false | +5.33e-07 | -1.11e-05 | -, 0.0 | 84 |
| SSF_Plain_TreutlerAhlrichs | (140, 89) | 990090 | false | -3.16e-07 | +5.03e-04 | -, 0.0 | 77 |

### NaF   E_ref (400, GL101): Becke -259.2258387037206  SSF -259.2258386751187  (|diff| 2.860190306819277e-08)
| partition | mesh | points | settled | XC err vs ref | dE_H | mesh builds (n, s) | run s (setup + SCF) |
|---|---|---|---|---|---|---|---|
| Becke_Laqua_BraggSlater | (140, 89) | 1093770 | false | -4.28e-06 | -9.06e-04 | -, 0.0 | 85 |
| Becke_Laqua_None | (140, 89) | 1123200 | false | -1.40e-07 | -2.02e-07 | -, 0.0 | 107 |
| Becke_Laqua_TreutlerAhlrichs | (140, 89) | 1114200 | false | -1.52e-06 | -2.30e-04 | -, 0.0 | 114 |
| Becke_Plain_BraggSlater | (140, 89) | 1093770 | false | -4.28e-06 | -9.06e-04 | -, 0.0 | 109 |
| Becke_Plain_None | (140, 89) | 1123200 | false | -1.40e-07 | -2.02e-07 | -, 0.0 | 122 |
| Becke_Plain_TreutlerAhlrichs | (140, 89) | 1114200 | false | -1.52e-06 | -2.30e-04 | -, 0.0 | 107 |
| SSF_Laqua_BraggSlater | (140, 89) | 977040 | false | -2.52e-05 | -1.28e-04 | -, 0.0 | 108 |
| SSF_Laqua_None | (140, 89) | 1006740 | false | -1.22e-06 | +3.00e-05 | -, 0.0 | 87 |
| SSF_Laqua_TreutlerAhlrichs | (140, 89) | 989280 | false | +8.85e-07 | +9.31e-05 | -, 0.0 | 97 |
| SSF_Plain_BraggSlater | (140, 89) | 977040 | false | -2.52e-05 | -1.28e-04 | -, 0.0 | 83 |
| SSF_Plain_None | (140, 89) | 1006740 | false | -1.22e-06 | +3.00e-05 | -, 0.0 | 118 |
| SSF_Plain_TreutlerAhlrichs | (140, 89) | 989280 | false | +8.85e-07 | +9.31e-05 | -, 0.0 | 108 |

### N2   E_ref (400, GL101): Becke -108.65813389937182  SSF -108.65813389788914  (|diff| 1.4826753158558859e-09)
| partition | mesh | points | settled | XC err vs ref | dE_H | mesh builds (n, s) | run s (setup + SCF) |
|---|---|---|---|---|---|---|---|
| Becke_Laqua_BraggSlater | (140, 89) | 1133028 | false | -1.54e-07 | +4.21e-06 | -, 0.0 | 64 |
| Becke_Laqua_None | (140, 89) | 1133028 | false | -1.54e-07 | +4.21e-06 | -, 0.0 | 64 |
| Becke_Laqua_TreutlerAhlrichs | (140, 89) | 1133028 | false | -1.54e-07 | +4.21e-06 | -, 0.0 | 66 |
| Becke_Plain_BraggSlater | (140, 89) | 1133028 | false | -1.54e-07 | +4.21e-06 | -, 0.0 | 70 |
| Becke_Plain_None | (140, 89) | 1133028 | false | -1.54e-07 | +4.21e-06 | -, 0.0 | 76 |
| Becke_Plain_TreutlerAhlrichs | (140, 89) | 1133028 | false | -1.54e-07 | +4.21e-06 | -, 0.0 | 73 |
| SSF_Laqua_BraggSlater | (140, 89) | 1072240 | false | +8.26e-08 | -2.88e-05 | -, 0.0 | 68 |
| SSF_Laqua_None | (140, 89) | 1072240 | false | +8.26e-08 | -2.88e-05 | -, 0.0 | 81 |
| SSF_Laqua_TreutlerAhlrichs | (140, 89) | 1072240 | false | +8.26e-08 | -2.88e-05 | -, 0.0 | 56 |
| SSF_Plain_BraggSlater | (140, 89) | 1072240 | false | +8.26e-08 | -2.88e-05 | -, 0.0 | 68 |
| SSF_Plain_None | (140, 89) | 1072240 | false | +8.26e-08 | -2.88e-05 | -, 0.0 | 56 |
| SSF_Plain_TreutlerAhlrichs | (140, 89) | 1072240 | false | +8.26e-08 | -2.88e-05 | -, 0.0 | 63 |

### TeF6   E_ref = plain-Becke FLOOR (140, 89) minus its dE_H: Becke -7194.672835258993  SSF None  (|diff| -)
| partition | mesh | points | settled | XC err vs ref | dE_H | mesh builds (n, s) | run s (setup + SCF) |
|---|---|---|---|---|---|---|---|
| Becke_Plain_BraggSlater | (140, 89) | 3839642 | false | +4.13e-05 | -1.65e-03 | -, 0.0 | 6132 |
| Becke_Plain_None | (140, 89) | 3929716 | false | +0.00e+00 | -1.80e-04 | -, 0.0 | 6623 |
| Becke_Plain_TreutlerAhlrichs | (140, 89) | 3918512 | false | +7.08e-06 | +2.57e-04 | -, 0.0 | 5848 |
| SSF_Plain_None | (140, 89) | 3056708 | false | -2.33e-05 | +1.14e-03 | -, 0.0 | 3503 |
| SSF_Plain_TreutlerAhlrichs | (140, 89) | 3099859 | false | -2.55e-05 | +2.87e-03 | -, 0.0 | 4455 |

## 4. Solids
### NaF_rocksalt (solid, Γ, eps 1e-5 x atoms)  E_ref plain Becke (120, GL65) = -24.4310510978
| partition | settled mesh | points | settled | rounds | E - E_ref | pilot's last XC audit | mesh builds: n, first s, rest s/call | run s (setup + SCF) |
|---|---|---|---|---|---|---|---|---|
| Becke_Laqua_None | Becke (nR=60, L=29 Lebedev rotated) | 21820 | true | 3 | -1.76e-06 | -1.16e-06 | 6, 1.8, 3.9 | 56 |
| Becke_Plain_BraggSlater | Becke (nR=100, L=89 GL rotated) | 466899 | false | 3 | -7.46e-06 | -7.13e-06 | 22, 115.8, 977.1 | 20755 |
| Becke_Plain_None | Becke (nR=40, L=29 Lebedev rotated) | 14228 | true | 3 | -1.65e-05 | -1.42e-05 | 4, 1.6, 3.3 | 40 |
| Becke_Plain_TreutlerAhlrichs | Becke (nR=100, L=47 GL rotated) | 134974 | true | 3 | +3.44e-06 | +2.99e-07 | 17, 20.5, 123.3 | 2051 |
| SSF_Plain_None | Becke (nR=80, L=29 Lebedev rotated) | 28965 | true | 3 | -2.76e-06 | -1.02e-06 | 9, 1.9, 4.8 | 72 |
| SSF_Plain_TreutlerAhlrichs | Becke (nR=100, L=41 GL rotated) | 103923 | true | 3 | +1.74e-06 | +2.28e-06 | 13, 56.3, 305.3 | 3790 |

### Si_diamond (solid, Γ, eps 1e-5 x atoms)  E_ref plain Becke (120, GL65) = -7.20023875512
| partition | settled mesh | points | settled | rounds | E - E_ref | pilot's last XC audit | mesh builds: n, first s, rest s/call | run s (setup + SCF) |
|---|---|---|---|---|---|---|---|---|
| Becke_Laqua_None | Becke (nR=120, L=41 GL rotated) | 130596 | true | 2 | +2.26e-06 | -1.27e-07 | 17, 2.5, 11.6 | 342 |
| Becke_Plain_None | Becke (nR=100, L=41 GL rotated) | 108648 | true | 2 | +5.22e-07 | -9.73e-07 | 15, 2.3, 9.7 | 261 |
| SSF_Laqua_None | Becke (nR=60, L=41 GL rotated) | 66284 | true | 2 | -8.15e-06 | -1.02e-06 | 12, 2.1, 7.9 | 171 |
| SSF_Plain_None | Becke (nR=80, L=35 Lebedev rotated) | 43174 | true | 2 | -2.64e-07 | -8.02e-06 | 12, 3.3, 9.3 | 194 |

## 5. Findings
1. **Points to ε, molecules.**
   - Plain Becke settles cheapest everywhere: LiF (80, 47) 179k points; NaF (120, 29) 72k; N₂ (100, 29) 60k; TeF₆ (120, 47) 947k.
   - Bragg–Slater never settles.
   - Treutler–Ahlrichs settles only on NaF, at 2.7× plain's points.
   - SSF settles on no molecule.
   - The term that stops the climbs is dE_H, the partitioned δ Hartree's error.
   - Laqua equals Plain on all four molecules: every bond is under R_cut.
2. **Floors.**  Both size adjustments RAISE both floors on the three polar molecules:
   - Coulomb: LiF 3.0e-5 → 1.7e-4 (Bragg–Slater) / 2.3e-4 (Treutler–Ahlrichs); NaF −2e-7 → −9.1e-4 / −2.3e-4; TeF₆ −1.8e-4 → −1.65e-3 / +2.6e-4.
   - XC: LiF 6e-8 → 1.0e-5 / 1.7e-6; NaF −1.4e-7 → −4.3e-6 / −1.5e-6; TeF₆ +4.1e-5 / +7.1e-6 against plain's own floor.
   - SSF's XC floor is comparable to plain's. Its Coulomb floor is lower on LiF (−1.1e-5) and higher on N₂ (−2.9e-5) and TeF₆ (1.14e-3).
3. **The likely mechanism.**
   - Bragg–Slater radii are NEUTRAL-atom radii: Li 1.45, Na 1.80, Te 1.40, F 0.50 Å.
   - In a polar or ionic bond they move the cell boundary INTO the anion, the opposite of the ion sizes (Li⁺ and Na⁺ small, F⁻ large).
   - At χ ≥ 2.9, Bragg–Slater clamps a = ±½, so dν/dμ = 1 + 2a = 0 at one end of the bond. The weight then has a flat corner, which the radial and angular grids resolve badly.
   - Treutler–Ahlrichs (√χ) is milder, and so less bad.
   - Not measured: a COVALENT heteronuclear molecule (e.g. CO, HF, SiC), where the neutral radii may be the right sizes.
4. **Solids.**
   - NaF cell:
     - Plain settles at (40, 29) with 14k points (40 s).
     - Laqua: 22k (56 s). SSF: 29k (72 s).
     - Treutler–Ahlrichs: 135k (2051 s).
     - Bragg–Slater does not settle at (100, 89), 467k points, at 977 s per mesh build (5.8 h).
   - Si: SSF is cheapest, 43k points against plain's 109k (194 s against 261 s). Becke + Laqua: 131k. SSF + Laqua: 66k.
5. **The periodic image count is real, not the loose bound.**
   - The solids ran with the RIGOROUS tight P-set bound (a3e0bf80e: exact factors against the 4 nearest images, admitted by the excluded sum).
   - Mesh-build time per point on the NaF cell is still ×9 plain for Bragg–Slater (2.09 against 0.23 ms per point) and ×4 for Treutler–Ahlrichs.
   - Same mechanism as finding 3: s decays slowly where dν/dμ ≈ 0, so more images keep a factor below 1.

## 6. Caveats
- **TeF₆ has no fine reference.**
  - Its (300, L53) reference at accuracy 1e-7 is raised by the pilot to (300, GL77), 5.86M points.
  - That run was OOM-killed at 8.4 GB RSS beside other lanes' runs.
  - So TeF₆'s XC column is measured against the plain-Becke floor at (140, 89) minus that floor's dE_H.
  - Before 2d0d6a2a2, that mesh threw "point has no image": an absolute 1e-8 bohr match at an MHL m 3 outer shell at 5.3e7 bohr.
- **Snapshots** (all 2026-12-08):
  - the molecules ran before the 1e-15 drop threshold (e449d455e); molecules have no periodic gather;
  - the SSF reruns ran on land46;
  - the solids ran after the tight bound and the partition-survives fix (1bd2fbe40).
  - No completed run reached a mesh affected by the later fixes.
- **One functional, one basis, Γ.**  LDA only, dzvp on the molecules, one ε (1e-5), Γ only on the solids.  The pilot's ladder tops out at
  (140, 89), so "unsettled" means "needs more than the ladder offers", not a measured point count.

## 7. Open (OpenWork)
- **The TeF₆ fine reference**: rerun `part_TeF6_REF_Becke.json` on land50 or later, on a cloud-box day (it needs more than 8.4 GB).
- **A covalent heteronuclear case**: held until the user rules whether to add one.
- **The `PartitionPeriodicCost` warning's text**: it still quotes the loose bound's ×27 images. The measured cost under the tight bound is ×9 (Bragg–Slater) and ×4 (Treutler–Ahlrichs) per point.
