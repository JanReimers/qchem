# Battery plan: materials, oracles, obstacles (lane H, 2026-12-01; accepted by the controller the same day)

A RECORD of the plan that sets lane H's battery series and the obstacle rows it files "(for lane H)" in `doc/OpenWork.md` (user priorities 2026-12-01, QueueCampaignPlan §8a).  The roadmap is `doc/BatteryMaterialsRoadmap.md`; the end-to-end relaxation row is OpenWork §2 "Real relaxations end to end".

Goal: the roadmap's Tier 1 (doc/BatteryMaterialsRoadmap.md): an average intercalation voltage first, a V(x) curve later.
Model for the whole series: PBE + U (stated U, Materials Project values), GTH-PBE NC PPs, DZVP-MOLOPT-SR.
The voltage is V = -[E(LiMO2) - E(MO2) - E(Li bcc)] / e.  So each cathode is a PAIR of relaxed cells plus Li metal.

## Oracles (the same for every material)
- **QE** (primary): the same GTH PPs (gth2upf), atomic projector = ours (PP_CHI), so it is like-for-like on +U.
  Cutoff, k and XC grid stated at convergence (as for LiCoO2: 400 Ry, 120^3, k444).
- **CP2K** (U = 0 cross-check): the same basis and PPs, so it separates basis error from code error.  Its +U projector differs from ours, so it gives no U comparison.
- **ABINIT**: only if we later want a computed U (linear response / cRPA).  Not on the path while U is stated.
- **VASP**: PAW, a different PP: a sanity check on the voltage only, janr2 only, never on a cloud box.
- Experiment / literature: the average voltages (LiCoO2 ~3.9 V, LiFePO4 3.45 V) and the GGA+U literature (Zhou 2004).

**Standing practice: convergence scans run in QE** (user 2026-12-01, via the controller: "we don't have good enough (sparse) PW support in code so we are into GPW in our code. Good idea getting results from QE (sparse PW) instead").  The k-mesh, cutoff and smearing scans run in QE; our code runs ONCE at the converged setting, plus one QE cross-check point at a setting both codes can afford (e.g. Li bcc: QE settles k to 1 meV/atom, our code runs there and at k444 against QE).

## Order, and what our code must do for each
| # | material | atoms | physics | our code must | known/likely obstacles |
|---|---|---|---|---|---|
| 0 | Li bcc (the anode reference) | 1 | metal: smearing, k-dense | PBE single point + cell relax | GGA metal at k-dense; a deck-level relax |
| 1 | LiCoO2 / CoO2 (O3 / O1) | 4 / 3 | Co3+ LS non-magnetic; Co4+ LS, small FM moment | PBE+U single point, relax (a, c, O z), spin on CoO2 | GGA table cost (31 h at k222); no relax in the deck |
| 2 | LiNiO2 / NiO2 | 4 (8 in C2/m) / 3 | Ni3+ d7 Jahn-Teller, FM; basin-sensitive orbital order | PBE+U spin-pol, relax in the JT cell, the basin pinned by starting moments | the first imposed-GGA need (refused today); basin |
| 3 | LiFePO4 / FePO4 (olivine) | 28 / 24 | Fe2+/Fe3+ HS, AFM | PBE+U AFM, relax | cost at 28 atoms; AFM seeding.  The best-documented +U voltage benchmark |
| 4 | LiMn2O4 / Mn2O4 (spinel) | 14 primitive | Mn3+/4+ mixed valence, AFM, charge order | PBE+U AFM, relax | charge-order basin; cost |
| 5 | Li_xCoO2 supercells (x = 1/2, 1/3 ...) | 8-24 | the cluster-expansion training set | many relaxed single points | throughput: k-reduction (Stage 4), the cloud |

Rationale: LiCoO2 first (smallest, non-magnetic, the best-measured cathode); Li bcc beside it because every voltage needs it.
Then rising difficulty: spin + JT (Ni), AFM + size (Fe), mixed valence (Mn).  Then the V(x) curve on LiCoO2, where the oracle data already is.

## Obstacles for S and A (rows "(for lane H)" as I meet them)
1. **GGA cost** (filed, §4, owner S): grad-Phi tables, 442 s per k-block per build, 254k points; LiCoO2 k222 = 31 h.  The symmetric mesh is worse (788k points, no fold).
   Levers: tables that stream, no rebuild per pilot round, and an imposed GGA (a fold that rotates the density gradient).
2. **Imposed GGA is refused** (S): needed from material 2 on (a JT cell, AFM cells), and the main throughput lever for 3-5.
3. **No relax in the deck** (A?): relaxes live only in tests (GeometryOptimizer); a battery series needs `postSCF: relax {cell, positions}`.
   Still to confirm: forces and stress exist for GGA (Vxc_DFT_GGA::AddForces) and for +U (not yet checked).  I check it before filing.
4. **Li bcc under PBE**: the GTH PBE Li q3 PP and a basis for a metal (MOLOPT-SR on a metal).  Check it, file if it fails.

## Cloud asks (the user decides each one)
- First ask, once a deck-level relax exists: the LiCoO2 + CoO2 PBE+U relaxes at k444.  Estimate from the k222 run: setup 11 h + SCF 20 h per point at k222;
  k444 is about 8x the k-blocks, so ~10 days per point on janr2's 4 threads, unless lever 1 lands first.  I ask for a box only after lever 1, or with a cost per point measured on the box.

## Now
- Bank the QE vc-relaxes (U = 0, U = 3.32), then start QE CoO2 and Li bcc (same PPs, 400 Ry), which close the LiCoO2 QE voltage at once.
- In our code, cheapest first: Li bcc PBE single point (1 atom), CoO2 PBE+U k222 single point, checks 3 and 4 above.
</content>
</invoke>
