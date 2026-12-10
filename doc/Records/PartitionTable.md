# The site-partition table: Becke, SSF, Laqua, and the two size adjustments, measured (RECORD)

Lane B, 2026-12-08/09, on main a105e6279 plus lane B's landings up to land50 (the partition family 8a5110d92, the tight gather bound
a3e0bf80e, the radius-relative mesh match 2d0d6a2a2).  Asked by the user (2026-12-08):

> what we really need to know is the # of points needed to reach one of the epsilon gates.  Intuitively I would expect the size-adjusted
> partition to be more efficient than the midpoint partition for a given structure.

The user then added the hypothesis that the size-adjusted methods lower the error floor but cost efficiency, and asked whether the ×9-27
periodic image count is real or an artefact of the loose bound.  The covalent heteronuclear rows (H₂O, CH₄) were added on main e36d0c8af
(user 2026-12-09: "Yes, add H₂O/CH₄"), and the SiC and MgO cells on main c241357e7 (user 2026-12-09: "Yes, both SiC and MgO").

**VERDICT (scope: the ionic/polar molecules LiF, NaF, TeF₆; the homonuclear N₂; the covalent heteronuclear H₂O, CH₄; the ionic NaF and MgO cells, the covalent SiC cell, the homonuclear Si cell).**
- **What a size adjustment does depends on the BOND, not the method.**
  - On the ionic bonds (LiF, NaF, TeF₆) both adjustments RAISE the Coulomb and XC floors. Only once do they settle (Treutler–Ahlrichs on NaF, 2.7× plain's points); every other climb ends unsettled at the ladder's top.
  - On the covalent X–H bonds they help or tie:
    - H₂O: both settle on 70k points against plain's 88k, in half the run time. They LOWER the Coulomb floor 20-75× and the XC floor 13-47×.
    - CH₄: Treutler–Ahlrichs ties plain (113k).  Bragg–Slater needs 1.8× the points but lowers the Coulomb floor 17×.
  - On the cells the POINT count splits the same way: SiC (covalent) settles with Bragg–Slater on 0.36× plain's points; on MgO
    Treutler–Ahlrichs needs 1.9× and Bragg–Slater does not settle in 2 h.  SiC Bragg–Slater and MgO Treutler–Ahlrichs share χ 1.57
    and slope 0.53, with opposite outcomes: the direction decides on cells as on molecules.
  - But on a cell a shift costs ×3-13 per point in the periodic image gather, so plain Becke is FASTEST on every heteronuclear cell
    (SiC 211 s against Bragg–Slater's 258 s, MgO 46 s, NaF 40 s).  Bond character decides the points on a cell; it does not decide the
    run time, at the present gather cost.
  - So the user's hypothesis (a lower floor at an efficiency cost) holds on CH₄ with Bragg–Slater only.
    On H₂O both the floor and the cost are lower; on the ionic set both are higher.
- **No single partition is cheapest on the whole set.**
  - Plain Becke is cheapest or tied on five of the six molecules, and fastest on the NaF, MgO and SiC cells.  Its worst cases are
    H₂O (1.26× the size-adjusted points) and the Si cell (SSF 1.35× faster); on SiC it needs 2.7× Bragg–Slater's points yet runs faster.
  - Treutler–Ahlrichs' worst case is the ionic set: 2.7× (NaF), or unsettled (LiF, TeF₆).
  - Bragg–Slater never settles on an ionic molecule.
  - SSF is cheapest only on the Si cell (43k points against 109k).  It is second on the NaF cell and ties plain on SiC and MgO.
    It settles only on the covalent molecules, at about 1.5× plain's points on CH₄ and H₂O, and is never the cheapest molecule variant.
- On the NaF, MgO and SiC cells the size-adjusted gather cost is real under the rigorous bound: ×3-13 per point where measured to the end.
- The default stays plain Becke: it has the smallest worst case on this set.  A default change, if any, is the user's call under pin 10.
  The data does show that a size adjustment's value tracks bond character (both kinds of structure, on points).  Per the user's
  ruling (2026-12-09) that judgement lives in `.claude/skills/grid-partition/SKILL.md`, not in a code heuristic.

## 1. Method
- **Partitions.**  All 12 combinations of the three axes of `qcMesh::Partition<Cell, Normalisation, Shift>` (`src/Mesh/BeckePartition.C`):
  - cell: Becke (order 2 on molecules, 3 on solids) or SSF (a = 0.64);
  - normalisation: Plain, or Laqua (R_cut 5 bohr);
  - shift: None, Bragg–Slater (Becke 1988, χ = R_i/R_j), or Treutler–Ahlrichs (χ = √(R_i/R_j)).
  - Redundant cases are skipped where an axis cannot act: no shift on a homonuclear molecule or cell, and Laqua only where a bond exceeds R_cut.
  - H₂O and CH₄ ran the six Plain-normalisation partitions.  Laqua equals Plain on them by construction: every interatomic distance,
    H–H included (CH₄ 3.4 bohr), is under R_cut, as the identical LiF/NaF/N₂ Laqua rows show.
- **Molecules** (LDA, dzvp, the molecular default δ Hartree):
  - The deck states only `mesh.partition`, at accuracy ε = 1e-5, so the pilot climbs the XC mesh AND the δ-Hartree mesh (`climbsHartree`) until both meet ε × atoms.
  - A postSCF `coulombAudit` gives dE_H, the δ Hartree's error against the exact J at the run's own D.
  - **XC err = E − dE_H − E_ref.**  E_ref is the same molecule at (400, GL101) with the exact J.  The Becke and SSF references agree to 1e-9 (LiF), 3e-8 (NaF), 1.5e-9 (N₂), 1.5e-9 (H₂O) and 4e-11 (CH₄).
- **Floors**: every partition at a fixed generous (140, 89), the top of the ladder.  This separates the partition's own error from the climb.
- **Solids** (Γ, free, ε 1e-5 × atoms):
  - The deck states `mesh {"cellKind":"Becke","partition":...}` (kind alone), and the raster pilot climbs it.
  - The Hartree is G-space (no partition), so only XC is measured.
  - E_ref: plain Becke at (120, GL65).
  - Structures, bases and pseudopotentials (all GTH-LDA valence, `pp: gth-lda-valence`; experimental cubic lattice constants):
    - NaF rocksalt a = 8.73 bohr (4.62 Å), `VALENCE_LOWQ_SR2` (Na q1, F q7).  Si diamond a = 10.26 bohr (5.43 Å), `SIPP` (Si q4).
    - SiC zincblende a = 4.3596 Å (8.2384 bohr): the SIPP family, `~/Code/qchem6-runs/SiC_zincblende/sic_sipp.bsd`: sipp's Si block
      verbatim plus a valgen C (q4) 5s5p even-tempered window, s 0.12-6.0, p 0.09-4.0.  The pseudo-atom sits 1.0 mHa above a 10s9p
      window; SIPP's Si sits 3.1 mHa above its own.
    - MgO rocksalt a = 4.212 Å (7.9596 bohr): the valence_lowq family of NaF's SR2 (anion intact, cation trimmed),
      `~/Code/qchem6-runs/MgO_rocksalt/mgo_lowq_sr.bsd`: valence_lowq_sr's O 5s4p (the MnO oxide anion) plus a valgen Mg 3s1p,
      s 0.29-2.4, p 0.36.  That is SR2's cation-trimmed Na recipe scaled ×1.2 tighter, on Mg q2, the valence variant, as NaF's Na q1.
    - Both new cells: orthoTol 1e-4 pivoted Cholesky, as NaF/Si (SiC [basis trim]: min eig S 2.4e-7, 3 AOs below 1e-6, report only).
      Seeds: SiC Default (as Si), MgO IonicSAD (as NaF).
  - **The 2 h cap** (SiC, MgO; controller 2026-12-09).  Each run is cut at 7200 s inside its heavy slot, with every console line time-stamped.
    A capped run reports its last Becke build's points, the build count, and the mean seconds between builds (build plus its audit).
    It also reports the pilot's last XC audit of the run's entry mesh against that build.
- **Times**: run s = setup + SCF from the run record.  The console's `[wall]` also counted the wait for a heavy slot, so it is not used.
- **Decks**: `~/Code/qchem6-runs/{LiF,NaF,N2,TeF6,H2O,CH4,NaF_rocksalt,MgO_rocksalt,SiC_zincblende,Si_diamond}/{part,floor}_*.json`.  Records `<structure>.rNNN.json` sit beside them.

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

### H2O   E_ref (400, GL101): Becke -75.87729929600422  SSF -75.87729929747114  (|diff| 1.4669154779767268e-09)
| partition | mesh | points | settled | XC err vs ref | dE_H | mesh builds (n, s) | run s (setup + SCF) |
|---|---|---|---|---|---|---|---|
| Becke_Plain_BraggSlater | (80, 29) | 70182 | true | +5.03e-07 | -4.94e-06 | 5, 1.0 | 8 |
| Becke_Plain_None | (100, 29) | 88410 | true | +1.75e-07 | -9.53e-06 | 11, 2.7 | 17 |
| Becke_Plain_TreutlerAhlrichs | (80, 29) | 70394 | true | +2.43e-08 | +6.38e-06 | 5, 1.0 | 8 |
| SSF_Plain_BraggSlater | (120, 35) | 133746 | true | -1.48e-06 | +1.52e-05 | 13, 3.5 | 21 |
| SSF_Plain_None | (140, 35) | 157390 | false | +7.64e-07 | -3.22e-05 | 13, 4.4 | 25 |
| SSF_Plain_TreutlerAhlrichs | (120, 41) | 275650 | true | +8.53e-07 | -7.93e-06 | 15, 6.4 | 36 |

### CH4   E_ref (400, GL101): Becke -40.105288405764455  SSF -40.10528840572122  (|diff| 4.3236525471002096e-11)
| partition | mesh | points | settled | XC err vs ref | dE_H | mesh builds (n, s) | run s (setup + SCF) |
|---|---|---|---|---|---|---|---|
| Becke_Plain_BraggSlater | (100, 35) | 201238 | true | +8.67e-07 | -2.01e-06 | 11, 5.5 | 41 |
| Becke_Plain_None | (80, 29) | 113430 | true | -1.53e-06 | -1.57e-05 | 5, 1.7 | 15 |
| Becke_Plain_TreutlerAhlrichs | (80, 29) | 112634 | true | +2.39e-06 | -2.51e-05 | 5, 2.3 | 18 |
| SSF_Plain_BraggSlater | (120, 35) | 211450 | true | +1.08e-06 | -2.21e-06 | 13, 6.2 | 47 |
| SSF_Plain_None | (100, 35) | 172966 | true | +1.52e-06 | -2.37e-05 | 12, 5.6 | 41 |
| SSF_Plain_TreutlerAhlrichs | (120, 35) | 211766 | true | -2.38e-06 | +2.64e-05 | 13, 6.0 | 45 |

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

### H2O   E_ref (400, GL101): Becke -75.87729929600422  SSF -75.87729929747114  (|diff| 1.4669154779767268e-09)
| partition | mesh | points | settled | XC err vs ref | dE_H | mesh builds (n, s) | run s (setup + SCF) |
|---|---|---|---|---|---|---|---|
| Becke_Plain_BraggSlater | (140, 89) | 1678524 | false | -1.89e-09 | +1.16e-07 | -, 0.0 | 100 |
| Becke_Plain_None | (140, 89) | 1685640 | false | +8.86e-08 | +2.39e-06 | -, 0.0 | 100 |
| Becke_Plain_TreutlerAhlrichs | (140, 89) | 1682974 | false | +6.87e-09 | -3.20e-08 | -, 0.0 | 105 |
| SSF_Plain_BraggSlater | (140, 89) | 1466922 | false | +3.60e-07 | -3.44e-06 | -, 0.0 | 102 |
| SSF_Plain_None | (140, 89) | 1495896 | false | +2.55e-07 | -2.74e-05 | -, 0.0 | 103 |
| SSF_Plain_TreutlerAhlrichs | (140, 89) | 1488630 | false | -3.40e-07 | +5.77e-06 | -, 0.0 | 101 |

### CH4   E_ref (400, GL101): Becke -40.105288405764455  SSF -40.10528840572122  (|diff| 4.3236525471002096e-11)
| partition | mesh | points | settled | XC err vs ref | dE_H | mesh builds (n, s) | run s (setup + SCF) |
|---|---|---|---|---|---|---|---|
| Becke_Plain_BraggSlater | (140, 89) | 2669676 | false | +1.97e-08 | +1.14e-07 | -, 0.0 | 207 |
| Becke_Plain_None | (140, 89) | 2716036 | false | +3.57e-08 | -1.98e-06 | -, 0.0 | 228 |
| Becke_Plain_TreutlerAhlrichs | (140, 89) | 2701772 | false | +3.75e-09 | +3.29e-06 | -, 0.0 | 211 |
| SSF_Plain_BraggSlater | (140, 89) | 2328560 | false | -1.82e-06 | +1.74e-05 | -, 0.0 | 187 |
| SSF_Plain_None | (140, 89) | 2296032 | false | -7.06e-07 | +4.00e-06 | -, 0.0 | 178 |
| SSF_Plain_TreutlerAhlrichs | (140, 89) | 2336044 | false | +3.45e-07 | +6.91e-07 | -, 0.0 | 187 |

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

### SiC_zincblende (solid, Γ, eps 1e-5 x atoms)  E_ref plain Becke (120, GL65) = -8.88402024901
| partition | settled mesh | points | settled | rounds | E - E_ref | pilot's last XC audit | mesh builds: n, first s, rest s/call | run s (setup + SCF) |
|---|---|---|---|---|---|---|---|---|
| Becke_Plain_BraggSlater | Becke (nR=60, L=35 Lebedev rotated) | 30248 | true | 2 | +1.15e-05 | +4.49e-06 | 7, 12.2, 26.6 | 258 |
| Becke_Plain_None | Becke (nR=80, L=41 GL rotated) | 83058 | true | 2 | -1.04e-05 | -1.01e-05 | 12, 2.0, 6.9 | 211 |
| Becke_Plain_TreutlerAhlrichs | Becke (nR=80, L=41 GL rotated) | 82857 | true | 2 | -6.62e-06 | -3.73e-06 | 12, 4.4, 19.5 | 364 |
| SSF_Plain_BraggSlater | Becke (nR=80, L=41 GL rotated) | 83445 | true | 2 | +3.69e-06 | +3.70e-06 | 12, 31.4, 92.4 | 1187 |
| SSF_Plain_None | Becke (nR=80, L=41 GL rotated) | 84306 | true | 2 | -6.21e-06 | -6.05e-06 | 13, 2.4, 8.9 | 249 |
| SSF_Plain_TreutlerAhlrichs | Becke (nR=80, L=41 GL rotated) | 84039 | true | 2 | -4.46e-06 | -2.93e-06 | 12, 8.2, 34.0 | 547 |

### MgO_rocksalt (solid, Γ, eps 1e-5 x atoms)  E_ref plain Becke (120, GL65) = -16.5928834975
| partition | settled mesh | points | settled | rounds | E - E_ref | pilot's last XC audit | mesh builds: n, first s, rest s/call | run s (setup + SCF) |
|---|---|---|---|---|---|---|---|---|
| Becke_Plain_BraggSlater | CAPPED at 7200 s, climbing: last Becke build (nR=80, L=65 Lebedev) | 131381 | false (capped) | - | - | entry mesh (13.5k) vs the (80, 65) climb: -2.96e-02 | 14 builds, ~514 s apart (last 1037 s) | > 7200 |
| Becke_Plain_None | Becke (nR=60, L=29 Lebedev rotated) | 21036 | true | 2 | +2.11e-06 | +1.22e-06 | 7, 1.6, 4.3 | 46 |
| Becke_Plain_TreutlerAhlrichs | Becke (nR=80, L=35 Lebedev rotated) | 40171 | true | 2 | -1.68e-06 | -1.02e-06 | 9, 9.4, 31.7 | 285 |
| SSF_Plain_BraggSlater | CAPPED at 7200 s, climbing: last Becke build (nR=100, L=35 Lebedev) | 49454 | false (capped) | - | - | entry mesh vs the (100, 35) climb: -1.08e-02 | 9 builds, ~731 s apart (last 790 s) | > 7200 |
| SSF_Plain_None | Becke (nR=60, L=29 Lebedev rotated) | 21224 | true | 2 | +1.08e-05 | +1.22e-05 | 6, 2.7, 5.8 | 53 |
| SSF_Plain_TreutlerAhlrichs | Becke (nR=100, L=35 Lebedev rotated) | 50746 | true | 2 | -1.72e-06 | -5.25e-06 | 12, 18.5, 69.3 | 806 |

## 5. Findings
1. **Points to ε, molecules.**
   - Ionic, polar and homonuclear molecules:
     - Plain Becke settles cheapest: LiF (80, 47) 179k points; NaF (120, 29) 72k; N₂ (100, 29) 60k; TeF₆ (120, 47) 947k.
     - Bragg–Slater never settles on LiF, NaF or TeF₆.
     - Treutler–Ahlrichs settles only on NaF, at 2.7× plain's points.
     - SSF settles on none of the four.
   - Covalent heteronuclear molecules:
     - H₂O: Bragg–Slater and Treutler–Ahlrichs both settle at (80, 29) on 70k points, against plain's (100, 29) 88k.
       The run is 8 s against 17 s (5 mesh builds against 11).
     - CH₄: Treutler–Ahlrichs ties plain, (80, 29) on 113k.  Bragg–Slater needs (100, 35), 201k (1.8×).
     - SSF settles on both, except plain-cell SSF on H₂O.  SSF never beats the cheapest Becke variant: CH₄ 173k at best, H₂O 134k.
   - The term that stops the climbs is dE_H, the partitioned δ Hartree's error.
   - Laqua equals Plain on every molecule here: every interatomic distance is under R_cut.
2. **Floors at (140, 89).**
   - On the three ionic/polar molecules, both size adjustments RAISE both floors:
     - Coulomb: LiF 3.0e-5 → 1.7e-4 (Bragg–Slater) / 2.3e-4 (Treutler–Ahlrichs); NaF −2e-7 → −9.1e-4 / −2.3e-4; TeF₆ −1.8e-4 → −1.65e-3 / +2.6e-4.
     - XC: LiF 6e-8 → 1.0e-5 / 1.7e-6; NaF −1.4e-7 → −4.3e-6 / −1.5e-6; TeF₆ +4.1e-5 / +7.1e-6 against plain's own floor.
   - On the covalent heteronuclear molecules they mostly LOWER the floors:
     - Coulomb: H₂O 2.4e-6 → 1.2e-7 (Bragg–Slater, 20×) / −3.2e-8 (Treutler–Ahlrichs, 75×); CH₄ −2.0e-6 → 1.1e-7 (17×) / 3.3e-6 (1.7× higher).
     - XC: H₂O 8.9e-8 → −1.9e-9 / 6.9e-9; CH₄ 3.6e-8 → 2.0e-8 / 3.8e-9.  Every CH₄ and H₂O XC floor is under 1e-7, far below ε.
   - SSF's XC floor is comparable to plain's.  Its Coulomb floor is lower on LiF (−1.1e-5).
     It is higher on N₂ (−2.9e-5), TeF₆ (1.14e-3), H₂O (−2.7e-5, 11× plain's) and CH₄ (4.0e-6, 2×).
3. **The likely mechanism: the DIRECTION the neutral-atom radii move the boundary.**
   - Bragg–Slater radii are NEUTRAL-atom radii: H 0.35, C 0.70, O 0.60, F 0.50, Li 1.45, Na 1.80, Te 1.40 Å.
   - In an ionic bond the cation has the larger neutral radius, so the boundary moves INTO the anion: the opposite of the ion sizes (Li⁺ and Na⁺ small, F⁻ large).
   - In an X–H bond the heavy atom has the larger radius, so the boundary moves toward H, where the bond's density minimum lies: the right direction.
   - The steepness is a second, separate effect.  With a = ¼(1/χ − χ) clamped to ±½, dν/dμ = 1 − 2|a| at one end of the bond.
     - At χ ≥ 2.9 (LiF, NaF, TeF₆ with Bragg–Slater), a is clamped and the slope is 0: the weight has a flat corner that the radial and angular grids resolve badly.
     - CH₄ Bragg–Slater (χ 2.0, slope 0.25) pays in points (1.8×) yet gains the lower Coulomb floor of the right direction.
   - Direction, not steepness, decides the sign.  LiF Treutler–Ahlrichs (χ 1.70, slope 0.44) never settles and raises both floors.
     H₂O Bragg–Slater has the same χ and slope (1.71, 0.43), and it settles cheapest and lowers both floors.
4. **Solids.**
   - NaF cell:
     - Plain settles at (40, 29) with 14k points (40 s).
     - Laqua: 22k (56 s). SSF: 29k (72 s).
     - Treutler–Ahlrichs: 135k (2051 s).
     - Bragg–Slater does not settle at (100, 89), 467k points, at 977 s per mesh build (5.8 h).
   - Si: SSF is cheapest, 43k points against plain's 109k (194 s against 261 s). Becke + Laqua: 131k. SSF + Laqua: 66k.
   - MgO cell (ionic; χ Mg/O 2.5 Bragg–Slater, clamped; 1.58 Treutler–Ahlrichs):
     - Plain settles at (60, 29) with 21k points (46 s).  SSF ties: 21k (53 s).
     - Treutler–Ahlrichs: 40k (1.9×), 285 s.  SSF + Treutler–Ahlrichs: 51k, 806 s.
     - Bragg–Slater: capped at 2 h, still climbing at (80, 65) with 131k points, about 8.5 min per build.  Its entry mesh (13.5k) is
       30 mHa off that build, against plain's 1e-6.  SSF + Bragg–Slater: capped, at (100, 35) with 49k points, entry 11 mHa off.
   - SiC cell (covalent; χ Si/C 1.57 Bragg–Slater, 1.25 Treutler–Ahlrichs; the boundary moves toward C):
     - Plain settles at (80, 41) with 83k points (211 s).
     - Bragg–Slater settles at (60, 35) with 30k points (0.36×), but at 26.6 s per build against 6.9 s, it runs 258 s.
     - Treutler–Ahlrichs, SSF, SSF + Treutler–Ahlrichs and SSF + Bragg–Slater all tie plain on points (83-84k).
       They run 364, 249, 547 and 1187 s.
   - **Bond character decides the points on cells too.**  SiC Bragg–Slater and MgO Treutler–Ahlrichs have the same χ (1.57) and slope
     (0.53).  The covalent one needs 0.36× plain's points and the ionic one 1.9×, as LiF Treutler–Ahlrichs and H₂O Bragg–Slater did on
     molecules (finding 3).  It does NOT decide the run time on a cell: the gather cost (finding 5) outweighs SiC's 2.7× point saving.
5. **The periodic image count is real, not the loose bound.**
   - The solids ran with the RIGOROUS tight P-set bound (a3e0bf80e: exact factors against the 4 nearest images, admitted by the excluded sum).
   - Mesh-build time per point on the NaF cell is still ×9 plain for Bragg–Slater (2.09 against 0.23 ms per point) and ×4 for Treutler–Ahlrichs.
   - SiC (rest s/call over the settled mesh's points; approximate, the builds differ in size):
     - Bragg–Slater ×10.6, Treutler–Ahlrichs ×2.8, SSF ×1.3;
     - SSF + Bragg–Slater ×13.3, SSF + Treutler–Ahlrichs ×4.9.
   - MgO: Treutler–Ahlrichs ×3.9, SSF ×1.3, SSF + Treutler–Ahlrichs ×6.7.
     The capped Bragg–Slater runs' last build interval, including its audit, puts them at up to ×39 (plain cell) and ×78 (SSF).
   - Same mechanism as finding 3 (the flat corner): s decays slowly where dν/dμ ≈ 0, so more images keep a factor below 1.

## 6. Caveats
- **TeF₆ has no fine reference.**
  - Its (300, L53) reference at accuracy 1e-7 is raised by the pilot to (300, GL77), 5.86M points.
  - That run was OOM-killed at 8.4 GB RSS beside other lanes' runs.
  - So TeF₆'s XC column is measured against the plain-Becke floor at (140, 89) minus that floor's dE_H.
  - Before 2d0d6a2a2, that mesh threw "point has no image": an absolute 1e-8 bohr match at an MHL m 3 outer shell at 5.3e7 bohr.
- **Snapshots** (LiF, NaF, N₂, TeF₆ and the NaF/Si cells 2026-12-08; H₂O and CH₄ 2026-12-09 on main e36d0c8af; SiC and MgO 2026-12-09 on main c241357e7; every fix in place on the last two):
  - the molecules ran before the 1e-15 drop threshold (e449d455e); molecules have no periodic gather;
  - the SSF reruns ran on land46;
  - the solids ran after the tight bound and the partition-survives fix (1bd2fbe40).
  - No completed run reached a mesh affected by the later fixes.
- **One functional, one basis, Γ.**  Two covalent heteronuclear molecules, both X–H bonds: a covalent bond between two heavy atoms is measured only in a cell (SiC), not in a molecule (CO).  LDA only, dzvp on the molecules, one ε (1e-5), Γ only on the solids.  The pilot's ladder tops out at
  (140, 89), so "unsettled" means "needs more than the ladder offers", not a measured point count.

## 7. Open (OpenWork)
- **The TeF₆ fine reference**: rerun `part_TeF6_REF_Becke.json` on land50 or later, on a cloud-box day (it needs more than 8.4 GB).
- ✅ 2026-12-09 (lane B): the `PartitionPeriodicCost` warning quotes the measured per-point build cost of §5 (Bragg–Slater ×9–13, MgO
  unsettled up to ×39; Treutler–Ahlrichs ×2.8–6.7), a named measurement record (`GatherCostRecord`, `src/Calculation/Imp/PartitionPolicy.C`), not the loose bound's ×27 images.
- ✅ 2026-12-09 (lane B): the saved `.rNNN.json` carries the run's whole report in `results.report` (the built mesh, `gridPilot`, the
  `timing` ledger, every policy row), and a pilot-settled solid's handed-in mesh now reports its `points`; paths in `.claude/skills/grid-partition/SKILL.md` §4.
