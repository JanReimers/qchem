# Module review: qcMath

RECORD of the qcMath row of `doc/ModuleReviewPlan.md` (lane B, started 2026-12-22 on `lane-b-review-math`: the staged qcCommon review
48977e447 merged with origin/main 46adb462f, so qcMath is seen as it stands after land139/140 -- NanMax and UTMath already in it).
Evidence and verdicts only; open work goes to the trackers.

## The library

qcMath (`src/Math`) is a leaf of the link DAG: it links no qc\* library (the one outside import, `qchem.FPTrap`, is in its tests).
29 module interfaces, 5 implementation units (`Imp/`), the unit-test exe UTMath (10 test files).  Third party: Blaze (header-only, one
owner `qchem.Blaze.Core`), PocketFFT (header-only, `qchem.FFT`), OpenBLAS (PRIVATE, `Imp/BlasProducts.C`).

## Step 8a: the baseline

![qcMath main sequence](../diagrams/ModuleReview_qcMath_8a_main_sequence.svg)

From `scripts/importstatic` + `scripts/importtable` (1077 TUs, unprobed: an upper bound on Ca/Ce).  As in qcCommon, most modules have
no non-value class and so no A; those with one sit at I ≈ 0 and A ≈ 0 (Blaze D 0.99, Matrix3D 0.97, ReadOnly 0.88): value types
everyone depends on, the zone of pain by Martin's measure and by design for a math leaf.  The abstract ones (VectorFunction A 1.0,
ScalarFunction 0.67, PointSampling 0.60, Projections 0.50) sit near the main sequence.

![qcMath rebuild blast](../diagrams/ModuleReview_qcMath_8a_volatility.svg)

From `scripts/interface-stability . src/Math 2026-10-23` (origin/main, 37 first-parent landings touched a qcMath interface): **64
module-landings, 13 only added declarations, 15 changed or removed one, 36 (56%) changed no declaration** (a comment or a body in an
interface unit).  NanMax's history is in `src/Common` (it moved with land139) and is not counted.

**The blast is set by RE-EXPORT REACH, not by direct importers** (the plot's bars use the TUs a module reaches through `export import`
chains, `--files`; the table's `files` counts direct importers).  The re-export hubs:
- `qchem.Types` re-exports Vector3D, Matrix3D and Matrix2D (so Vector2D): every one reaches ~800 TUs.  **Matrix2D and Vector2D have ONE
  client** (`BasisSet/Lattice/LAPW_IBS.C` and its Imp, through the `rvec2d_t`/`rmat2d_t` aliases in Types), yet their three and two
  comment-only landings rebuilt ~800 TUs each.
- `qchem.PointSampling` has 8 direct importers but reaches 478 TUs, because `qchem.Mesh` and `qchem.Mesh.Recipe` re-export it; its 7
  landings (3 breaking) make it the second-largest blast.  ScalarFunction (427, re-exported by five hub faces), Projections (414) and
  PositionJet (400) are the same pattern.  Whether those hubs should re-export them is for the qcMesh / qcBasisSet rows.
- CMath, Factorials and IntPow reach ~805 TUs through Vector3D -> CMath; they rarely change (1-2 comment-only landings).

## Step 1: the dependencies (2026-12-22)

- **No qc\* library**: a leaf, as it should be.  UTMath links qcCommon for the shared gtest main and `qchem.FPTrap`.
- **Third party, one owner each**: Blaze in `qchem.Blaze.Core` only (the duplicate-specialization lesson, its file comment); OpenBLAS in
  `Imp/BlasProducts.C` (PRIVATE).  **One leak: PocketFFT is included by the INTERFACE unit `FFT.C`**, because `FFT1D` / `FFT3D` are
  inline bodies there, so all six importers carry `pocketfft_hdronly.h` in the `qchem.FFT` BMI and its include path is needed to read it.
- **Inside the library** the graph is acyclic and shallow: CMath -> {Constants, Factorials, IntPow}; Vector3D -> CMath; Matrix3D ->
  Vector3D; Matrix2D -> Vector2D -> CMath; Types -> {Vector3D, Matrix3D, Matrix2D}; Blaze -> {Blaze.Core, Types}.
- **Fan-in the link DAG does not show**: qcBasisSet (22 qcMath modules imported), qcGaussian_BS (12), qcPlaneWave_BS (8),
  qcRadial_BS (8), qcLattice_BS (5) and qcRunControlOS (5) import qcMath while reaching it only through other libraries' PUBLIC links
  (the same pattern step 1 found for qcCommon).  For those libraries' own rows.
