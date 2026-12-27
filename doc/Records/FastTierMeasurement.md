# What a 5-minute test tier catches (CleanCode D-FAST-TIER, lane H 2026-12-27)

The user, 2026-12-27: *"Unit tests should be <5 minutes (for say -j4).  And perhaps the longer integration tests should only run once per 24h.
The trick is get enough trust in the unit tests to do this."*  This record holds the measurement.  It changes no tier, label or landing rule:
the user decides the cadence from the numbers.

FAST TIER, the working definition: every test at <= 5 s in the recent logs, the source audits, and the canaries of §3.

## 1. Predictions, written before any canary was built or any mutation planted

Known when these were written: the CleanCode row's numbers, land172's short log (2859 tests, 9082 s; 2506 at <= 5 s summing to 1004 s, so
~4.2 min at -j4) and the time ledger of `GPW_MnO.k222_Uni_Shub_Pol_Smear_Saved_FixedDHoldsItsAnchor` in it.

**Cost.**  That test takes 63 s, of which 30 s is 16 density collocations and 16 s is 36 gathers: it drives the SCF loop for one step.  One
evaluation needs one density (2 spin channels) and one Fock build.  Expected: MnO k222 on the raster 8-10 s, so OVER the 5 s target; MnO Gamma
on the raster 3-5 s; any Becke route on a Mn or Ni cell 20-60 s (the partition and the Phi tables), over the target; NaF Gamma <= 5 s.

**Canaries** (what each should see at fixed D; tolerance 1e-8 Ha unless roundoff forbids):

| route | should move under | should NOT move under |
|---|---|---|
| raster, LDA | pair routing, collocation floor, V_long floor, KB, kinetic, FFT, raster choice | Becke partition, mixers, the pilot |
| Becke, LDA | the above and beckeEps, partition, radial / angular rule | mixers, the pilot |
| GGA | the gradient route, and all of the above on its mesh | the same |
| +U | the projector, the occupation block, E_U and V_U | the same |
| k-points | the k weights, folds, phases | a Gamma-only fault |
| restart | what the file stores and how it is matched to blocks | anything the file does not hold |

**Replay of the 15 unseen movers.**  Expected: 8-10 of 15 are changes to the operators at fixed D (routing, screens, meshes, partition), seen by a
canary; the other 5-7 are pilots, stopping rules, restarts or accelerators, which no fixed-D read can see.

**Mutations, fast tier with canaries:**

| class | expected caught | why |
|---|---|---|
| integrals | all | unit oracles compare to closed forms or a second engine at ~1e-10 |
| Fock assembly | all but perhaps one | FD-of-energy gates catch H != dE/dD; a consistent factor in both E and H needs an anchor |
| screens | about half without canaries, nearly all with | a loosened tolerance is still "a valid run"; only a pinned hard state sees 1e-8..1e-6 Ha |
| mixers / accelerators | about half | a slower path converges to the same answer; only a unit test of the formula or an iteration budget sees it |
| k-weights | nearly all | the weight sum and charge are asserted; a compensated change needs the k canary |

If the canaries turn out to add nothing over the existing <= 5 s tests in the screens class, the proposal fails and I will say so.
