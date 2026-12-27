# RasterScreenStudy — deriving `densityEps` and `screenEps` from ε (lane S, 2026-12-26)

RECORD.  Data, decks and scripts: `~/Code/qchem6-runs/anchors/lane-s-screens/`.  Per-deck table: `lane-s-screens.csv` there (208 rows).

## 1. The question

Both magnitude screens were fixed at 1e-10.  `densityEps` decides which images and box points the collocation and its adjoint gather compute (Hartree,
V_long, the uniform raster's XC, so Becke runs too).  `screenEps` decides which images the analytic S, T and V_local series sum, and it also limits the
collocation's image list, so it moves raster terms as well.  The user, 2026-12-26: "it looks this is purely heuristic/empirical ... we don't a rigorous
relation between ε and the magnitude cutoff", and "Yes, go ahead under those conditions":

1. matrix elements set the limit, not only energies: max|ΔH_ij| ≤ ε;
2. the overlap gets its own check;
3. the bound and the measured correction stay separate named pieces, combined in one visible place and both printed;
4. before/after SCF energies go to the user before any default moves.

## 2. What the screens deliver

13 decks (Si, Si16, Al, Li, NaF, LiF, H₂O and O₂ in boxes, MnO, NiO, TiO₂, dense-d and r015 β-MnO₂), fixed D, each screen moved alone from 1e-14.

![max|ΔH| against each screen](../diagrams/RasterScreen_H.svg)

max|ΔH_ij| / screen is at most 3355 (dense-d β-MnO₂ at 1e-10; 3.5e3 at 1e-12), for either screen.  The energy's worst term is 790 × screen per atom, so
the matrix elements bind.

## 3. Is there a bound?

**S and T: yes, and it is cheap.**  Each dropped image is under its own rigorous kernel bound, so summing those bounds over the dropped images bounds
the element, and the row sum bounds ‖ΔS‖₂ at every k (`DroppedSeries`, derivation at its declaration).  Delivered / bound for one element of S is
0.19-1.0 over all decks and screens, never above 1.  Gate: `LatticeSeries.DroppedSeriesBoundHolds_*`.

**H: no.**  The summed magnitude outside the boxes times a field estimate covers V_long but overstates it by 2 to 10⁴, so it predicts nothing; the field
factor was itself an estimate.  The whole ΔH is not covered: Li reaches 1.3 × it.  (Inferred, not measured: the scattered density's error reaches H through
f_xc, which grows without limit at low density.)  The short local PP has no cheap bound either (lane B, 2026-11-10).  So the rule for H is an
**empirical calibration** and is named one.

![delivered against the summed dropped magnitude](../diagrams/RasterScreen_Bound.svg)

## 4. What explains the spread between decks

Seven hypotheses were written down before any fit; a predictor is kept only if it lowers the leave-one-deck-out scatter of log₁₀(max|ΔH|/screen).

| predictor | densityEps, all / crystals (dex) | verdict |
|---|---|---|
| none | 0.84 / 0.68 | |
| images in range | 0.75 / 0.72 | no (helps only through the boxed molecules) |
| smallest exponent | 0.93 / 0.73 | no |
| functions per cell | 0.89 / 0.74 | no |
| atoms per cell | 0.94 / 0.81 | no |
| largest exponent | 0.84 / 0.69 | no |
| field strength | 0.94 / 0.86 | no |
| summed dropped magnitude | 0.49 / 0.40 | the only one that helps |

A rule built on the summed magnitude (∝ √(screen × sum)) asks 3e-10 to 1e-9 of the TM oxides and allows light solids only 2-3 × more than a flat rule: it
buys nothing.  So the rule is a flat cover.

## 5. The rule

- `GridAccuracy::MatrixScreenEps()` = ε / `GridCalibration::screenEta`, η = 5000 = 3355 × 1.5 margin, rounded: 2e-9 at ε 1e-5.  For both screens and
  for every client.
- `screenEps` alone is then tightened until the RIGOROUS ‖ΔS‖₂ bound is under `GridAccuracy::OverlapDropLimit` = min(ε, 0.5 × orthoTol).  The 0.5
  (`screenOverlapShare`) is a margin, not a measurement.
- A run with NO `orthoTol` states no threshold to protect, and its ortho keeps every direction, so its `screenEps` is never looser than 1e-10
  (`GridAccuracy::ScreenBeforeOverlapCheck`).  Found by `Deck.ANumericallySingularOverlapOnTheDefaultOrthoIsRefusedWithItsCure`: LiF on
  `VALENCE_LOWQ_VA` is numerically singular and refused at 1e-10; at 2e-9 the dropped images made λ_min read +3.15e-8 and the SCF ran.
- Policy `MagnitudeScreens` (`ResolveMagnitudeScreens`, `SolidSetup.C`) combines them and prints the target, η, the bound, the limit and the result.
  A stated value wins, each screen on its own.  With no accuracy target, or a pre-built basis: 1e-10 (`kScreenEpsNoTarget`).

The ‖ΔS‖₂ bound is evaluated in radial bins, each charged at its inner edge (still an upper bound, about 10 % looser than image by image), with one
table per LMultiplet type pair: summing image by image made `Deck.EveryOtherShippedCampaignDeckVets` time out.  Delivered / bound for the norm is 0.02-0.3, so the overlap check
is stricter than it needs to be by 3 × or more.

## 6. Converged energies, before and after

Same deck, same rasters, only the two screens change (`before` = 1e-10 / 1e-10).  Two threads on a shared box, so the times are indicative only (Si16's
went UP, which is load).  "After" is the rule at ε 1e-5.  Decks: `~/Code/qchem6-runs/anchors/lane-s-screens/scf/`.

| deck | densityEps, screenEps after | ΔE per cell (Ha) | ΔE per atom (Ha) | iterations | SCF seconds |
|---|---|---|---|---|---|
| Si Γ | 2e-9, 1e-10 | -4.3e-8 | -2.2e-8 | 14 → 14 | 8 → 4 |
| Si16 | 2e-9, 1e-10 | -3.5e-7 | -2.2e-8 | 14 → 14 | 42 → 45 |
| Al | 2e-9, 1e-10 | +3.5e-8 | +3.5e-8 | 3 → 3 | 63 → 36 |
| NaF | 2e-9, 2e-9 | -3.7e-8 | -1.8e-8 | 10 → 10 | 242 → 95 |
| LiF | 2e-9, 3.1e-10 | -3.9e-8 | -2.0e-8 | 9 → 9 | 696 → 356 |
| Li * | 2e-9, 1.6e-10 | +1.0e-7 | +1.0e-7 | 10 → 10 | 16 → 12 |
| MnO * | 2e-9, 2e-9 | +7.6e-8 | +1.9e-8 | 10 → 10 | 125 → 56 |
| NiO * | 2e-9, 2e-9 | +8.3e-9 | +2.1e-9 | 10 → 10 | 888 → 436 |
| TiO₂ * | 2e-9, 2e-9 | +4.3e-8 | +7.2e-9 | 37 → 37 | 498 → 515 |
| β-MnO₂, r015 basis * | 2e-9, 2.8e-11 | +1.1e-8 | +1.9e-9 | 24 → 24 | 929 → 673 |
| β-MnO₂, dense d * | 2e-9, 1.4e-11 | -7.9e-7 | -1.3e-7 | 24 → 24 | 194 → 177 |
| O₂ in a box | 2e-9, 1e-10 | +1.5e-9 | +7.5e-10 | 25 → 25 | 460 → 359 |
| H₂O in a box * | 2e-9, 1e-10 | < 1e-10 | < 1e-10 | 12 → 12 | 269 → 206 |

\* These decks state `accuracy: 0`, no target, so the shipped rule leaves them at 1e-10 / 1e-10 and their numbers do not move (checked on Li and dense-d
β-MnO₂: every printed digit).  The row shows the rule's screens, stated by hand.  Their overlap-limited `screenEps` was read before the bound was binned; it
would now come out about 5 % smaller.

The worst change is 1.3e-7 Ha per atom, 75 × under ε, and no iteration count changes.  Without the overlap check (both screens 2e-9) dense-d β-MnO₂
moves by -1.3e-6 per cell and still converges in 24.

## 7. The ruling

User, 2026-12-26, asked "Should the ε-derived screens become the default once those tests pass: yes, or keep 1e-10?": **"Yes, make default"**.

## 8. A geometry series: the screens are held, and the factor-2 share covers the cell

The screens are decided once, at the starting geometry, and frozen with the basis recipe.  `ForClient` re-derives only the image tail and the pair
routing, `SizedForStrain` grows only the sizing box, and `Regridded` throws if asked to move a screen.  So E, the force and the stress of one series are
computed at one screen.  Resolving a new setup (a relaxation continued from its written deck) decides them again, at the new cell.

The overlap limit is therefore met at the starting cell only.  What keeps ‖ΔS‖ under orthoTol on a compressed cell is the share,
`screenOverlapShare` = 0.5, not a re-check.  The rigorous bound at the held screen, over orthoTol (1e-7 for both; isotropic linear strain):

| cell | screenEps | -10 % | -5 % | -3 % | 0 | +5 % |
|---|---|---|---|---|---|---|
| Li bcc | 1.5e-10 | 0.70 | 0.49 | 0.67 | 0.44 | 0.39 |
| β-MnO₂, dense d | 1.3e-11 | 0.63 | 0.46 | 0.43 | 0.49 | 0.42 |

It is not monotone: the held reach is a distance, so whole image shells cross it as the cell strains.  The worst growth is 1.57 × (Li, -10 %) against
the 2 × in hand.  A compression well beyond 10 % could use up the factor of 2 (nothing re-checks it); the actual error is a further 3 × or more under the bound (section 5).  Gate:
`SolidSetup.TheHeldScreensKeepTheDroppedOverlapUnderOrthoTolOnACompressedCell`.  The same shell crossings are steps in E(cell), as they were at 1e-10;
their size was not measured at the new screens.

## 9. The panel and periodic tiers

Run 2026-12-27 on `601fa2073` (4 threads, `-j2`) against main at `55acbc9ec`, the merged base: 33 of 33 pass.  Five tests move by more than 1e-10 Ha; no
iteration count changes.  Each of the five has an accuracy target of 1e-5 and builds its own basis, so it runs at the derived screens.

| test | densityEps, screenEps | largest ΔE per cell (Ha) | per atom |
|---|---|---|---|
| `GPW_MnO2.Γ_U_…_ConvergesThroughARefusedFirstIterate_Panel_Long` | 2e-9, 1.2e-11 | -7.5e-7 (first stage); -3.5e-9 at the final, audited energy | -1.2e-7 |
| `GPW_MnO.Γ_Pol_Smear_Kerker_Pulay_Converges_Panel_Long` | 2e-9, 2e-9 | +6.3e-7 | +1.6e-7 |
| `GPW_Si.Γ_U_LMult_Ladder_LinearResponseUIsAFixedPoint_Panel` | 2e-9, 1e-10 | -2.0e-7 | -1.0e-7 |
| `GPW_Si.Γ_U_LMult_Kerker_Pulay_Cplx_LinearResponseUIsAFixedPoint_Panel` | 2e-9, 1e-10 | -2.0e-7 | -1.0e-7 |
| `GPW_Si.k333_RelaxesToCP2KsCell_Long` | 2e-9, 1e-10 | -1.3e-9 | -6.5e-10 |

The worst is 60 × under ε per atom.  The other 28 tests stay at 1e-10 / 1e-10 or use no lattice screen (no target, or a basis built before the run), so this
tier says little about the new screens beyond those five.

No restore turned warm: NiO k222 and β-MnO₂ r015 restore WARM on main too, for their stated reasons, and the exact resumes stay exact.

One gate had gone empty.  The fixed-D probe's screening route scaled the STATED `densityEps`, which is 0 when unstated, so on NiO k222, MnO k222 and
β-MnO₂ r015 its reference was the run itself and it read exactly 0.  It now scales the value used and throws when the reference is no tighter; the three
read main's values again (3.6e-10, 1.1e-9, -8.8e-10 Ha).  The pass count did not show it; the line-by-line log diff did.

Logs: `~/Code/qchem6-runs/anchors/lane-s-screens/LastTest.{panel4t,fixedD}.lane-s.log`; baseline `~/Code/qchem6-runs/anchors/main-55acbc9e_panel4t.log`.
