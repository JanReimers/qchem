# Module review: qcCommon

RECORD of the qcCommon row of `doc/ModuleReviewPlan.md` (lane B, started 2026-12-21 on main 7f281d605, land137).  Evidence and
decisions only; open work lives in the trackers (`doc/OpenWork.md`, `doc/OOD-SOLID-Cleanup.md`, `doc/CleanCode.md`).

## The library at the start

qcCommon (`src/Common`) links no qc* library.  It links OpenBLAS privately (`PinBlasToOneThread`, qchem.Parallel) and the serial
HDF5 C library (qchem.HDF5).  After land137 (lane G's D-COMMON-RUN-SPECIFIC step 1 moved Climb, RunControl and SCFCap up into the
qchem library and split the test main) it holds 20 modules:

| module | interface lines | Imp/ | what it is |
|---|---|---|---|
| qchem.Reporting | 425 | yes | the run report (JSON, cursor scopes) |
| qchem.Parallel | 225 | yes | thread counts, the BLAS pin |
| qchem.SlotMap | 210 | -- | the owner-held keyed cache (templates) |
| qchem.RunPolicy | 198 | yes | the named CP2K deviations (OOD V-RUNPOLICY-IN-LIBRARIES) |
| qchem.PeriodicTable | 138 | yes | element data, Saito records |
| qchem.Iterators | 103 | -- | index iterators (templates) |
| qchem.HDF5 | 97 | yes | the saved-state carrier |
| qchem.Outcome | 76 | -- | a call that can legitimately fail |
| qchem.FaceMissing | 71 | yes | `RequireFace`, the checked cross-cast |
| qchem.Diagnostics | 59 | yes | `Diagnostics::Scoped` |
| qchem.FPTrap | 59 | yes | the NaN trap the mains arm |
| qchem.InstanceToken | 42 | -- | an object's instance identity |
| qchem.NanMax | 38 | -- | the NaN-propagating max (MOVED to qcMath, E1) |
| qchem.Json | 33 | -- | the one owner of nlohmann/json |
| qchem.stl_io | 32 | -- | `operator<<` for std containers |
| qchem.Accuracy | 28 | -- | the ε target and what the client consumes |
| qchem.Strings | 26 | yes | display labels, the table width probe |
| qchem.HandOff | 25 | -- | the SCF hand-off request (OOD V-MIXER-HOME) |
| qchem.Environment | 20 | yes | the retired environment variables, reported |
| qchem.Streamable | 19 | -- | the `Write(ostream&)` face |

## Step 8a: the baseline

### Martin's metrics

![qcCommon main sequence](../diagrams/ModuleReview_qcCommon_8a_main_sequence.svg)

From `scripts/importstatic` + `scripts/importtable` on the E1-E3 tree (1075 TUs).  importstatic is the UNPROBED table: every import
line counts, so a stale import is still a dependency.  Ca and "files" are upper bounds; the compile-checked `scripts/importprobe` run
(`doc/Records/InterfaceFanIn.md`) costs hours and is kept for step 8b if the bounds matter.

| module | importer files | other libs | Ca | Ce | I | A | D |
|---|---|---|---|---|---|---|---|
| Reporting | 169 | 32 | 155 | 2 | 0.01 | 0.00 | 0.99 |
| Parallel | 59 | 19 | 56 | 0 | 0.00 | -- | -- |
| FaceMissing | 53 | 17 | 46 | 0 | 0.00 | 0.00 | 1.00 |
| PeriodicTable | 47 | 17 | 47 | 2 | 0.04 | 0.00 | 0.96 |
| Outcome | 38 | 15 | 38 | 0 | 0.00 | -- | -- |
| Json | 30 | 8 | 20 | 0 | 0.00 | -- | -- |
| Streamable | 24 | 9 | 21 | 0 | 0.00 | 1.00 | 0.00 |
| Diagnostics | 24 | 12 | 22 | 0 | 0.00 | -- | -- |
| SlotMap | 17 | 5 | 17 | 1 | 0.06 | 0.00 | 0.94 |
| RunPolicy | 12 | 6 | 11 | 0 | 0.00 | 0.00 | 1.00 |
| Accuracy | 7 | 3 | 7 | 0 | 0.00 | -- | -- |
| Strings | 6 | 4 | 6 | 0 | 0.00 | -- | -- |
| FPTrap | 6 | 6 | 6 | 0 | 0.00 | -- | -- |
| InstanceToken | 5 | 2 | 5 | 0 | 0.00 | 0.00 | 1.00 |
| stl_io | 3 | 3 | 3 | 0 | 0.00 | -- | -- |
| Environment | 3 | 3 | 3 | 0 | 0.00 | -- | -- |
| HDF5 | 3 | 3 | 3 | 1 | 0.25 | 0.00 | 0.75 |
| HandOff | 3 | 2 | 3 | 0 | 0.00 | -- | -- |
| Iterators | 2 | 2 | 2 | 1 | 0.33 | 0.00 | 0.67 |

(-- = no non-value class, so A and D are undefined.)

Reading: as the user expected ("I suspect the Martin fan analysis will not be very applicable to qcCommon and qcMath"), nearly every
module sits at I ≈ 0 and A = 0, the zone of pain: concrete and depended on by everyone.  For a utility library that is the design, not
a defect.  What matters at this level is how often those concrete faces CHANGE, which the next two measures show.  Streamable (a pure
interface, A = 1, I = 0) is the one module on the main sequence.

### Volatility and interface stability

![qcCommon rebuild blast](../diagrams/ModuleReview_qcCommon_8a_volatility.svg)

From `scripts/interface-stability . src/Common 2026-10-22`: every first-parent landing on origin/main from 2026-10-23 to 2026-12-21
(about two months) that touched an interface unit, with each unit's exported surface rendered before and after by
`scripts/audit-hub-interfaces`' renderer (comments dropped, inline bodies replaced by `;`).

Over the modules that stay in qcCommon: **67 interface landings, 19 only added declarations, 16 changed or removed one, and 32 (48%)
changed NO exported declaration**: a comment, a body or a non-exported edit that still rebuilt every importer.

- **Breaking changes per month: about 8**; 11 of the 16 are in two modules: Reporting (7) and RunPolicy (4).
- **Added : breaking = 19 : 16**.  The library grows about as often as it breaks.
- **Rebuild blast** (landings × importer files): Reporting 20 × 169 = 3380 leads by 7×; Parallel 472, PeriodicTable 282, RunPolicy
  120, SlotMap 102, everything else ≤ 38.
- **The body-to-Imp/ target**, ranked by the no-declaration edits weighted by importers: Reporting 5 × 169, Parallel 5 × 59,
  PeriodicTable 3 × 47, RunPolicy 5 × 12.  Reporting's churn is mostly real declaration change (15 of 20), so moving its bodies out
  addresses only a quarter of its blast; Parallel's is mostly bodies (5 of 8).

## Edits

| step | change | commit |
|---|---|---|
| E1 (D-NANMAX-HOME) | qchem.NanMax moves to qcMath; no library link changes (every importer also uses other qcCommon modules) | 8d2a07d05 |
| E2 (Tests) | new UTMath takes qcMath's nine tests out of UTCommon; UTCommon links qcCommon only; `ctest -N -LE long` 2637 unchanged | 8d2a07d05 |
| E3 (Rules) | qchem.Strings' five mutable exported arrays become `constexpr`; the unused mutable `κ_names` pointer is deleted | 4e8223439 |
| E4 | this record and the step-8 tooling (`scripts/interface-stability`, `scripts/importstatic`, `doc/diagrams/module_review_plots.py`) | |

## Placement questions put to the user (2026-12-21, through the controller)

- **qchem.Environment** (imported by Calculation and CLIapps only; it reports retired environment variables at each run's entry):
  "Run" machinery by the user's rule, a candidate to move up into the qchem library.
- **qchem.HDF5** (Calculation is its only client): moving it up takes the serial-HDF5 link out of the bottom of the DAG; against
  that, it is generic I/O.
- Kept by the controller's ruling: InstanceToken, Iterators.  To step 3: Accuracy (with V-RUNPOLICY-IN-LIBRARIES), HandOff
  (V-MIXER-HOME), RunPolicy (V-RUNPOLICY-IN-LIBRARIES).
