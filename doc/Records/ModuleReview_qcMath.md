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

## Edits

| step | change | commit |
|---|---|---|
| M1 (8a) | Matrix2D/Vector2D leave `qchem.Types`; the 2D aliases move into `qchem.Matrix2D`; LAPW imports it (reach ~800 TUs -> the LAPW files) | d7af84a1c |
| M2 (step 1) | `FFT1D`/`FFT3D` bodies to `Imp/FFT.C` with the PocketFFT include: PocketFFT leaves the `qchem.FFT` BMI | 8d390a1d4 |
| M3 (7.1) | Matrix3D unary `-` no longer transposes; binary `-` and the scalar constructors take `const&`; first Matrix3D unit tests | f754651ab |
| M4 (7.6) | checked `Factorial(n)`; Slater `RkEngine` checks 4·LMax+2 ≤ NMax once and throws; `Slater::Integral` uses `Factorial`; `DFact`/`Twon` deleted | 36fb8302f |
| M5 (7.5) | `j_0' = -j_1`; `j_1` by series below 0.5; x=0 limits; `lmax<0` throws; bodies to `Imp/SpecialFunctions.C`; tests vs the 500-digit series | 1b1ba6a5d |
| M6 (7.7) | bodies to Imp: NUFFT `Type2`, Angular's generators, SolidHarmonics, DIIS, `SymEigen3` | 044e24543 |
| M7 (7.8) | entry throws: FFT length/size, NUFFT tol/box/k/grid, `NarrowExact`'s imaginary part | f10487dde |
| M8 (7.9) | dead exports deleted (rotations, `SumSquares`, `angle*`, `vec3mat_t`); Vector3D magnitude `<`/`>` removed (no user: -k 0 build green) | fd6104b9a |
| M9 (7.10) | `qchem.Constants` constexpr, bit-identical (UTMath EXPECT_EQ vs the old initialisers); `Rad90` deleted; `c_light` value held for the user | 593d6e58b |
| M10 (7.11) | `SymEigen3`: scale-free Jacobi stop, throws on a non-finite input or no convergence, eigenvalues ascending (ClassifyTop's sort moved in, same tie order); oblate-top test in UTSymmetry | 625cef85f |
| M11 (7.13) | Matrix2D/3D `operator()` through a constexpr pointer-to-member table, no pointer stepping between members; index assert | 53b88882f |
| M10b (7.11) | `SymEigen3`'s stop RELATIVE at roundoff (off-diagonal sum <= 1e-15 x sum abs(a_ii)): M10's exact-zero stop rotated an already-diagonal inertia tensor and failed nine H2O SALC / fold tests (OpenWork 3C row) | c5df42ac5 |
| P4 (placement) | Smearing to qcElConfig; `DeckName` to DeckJson's `SmearingDeckName`; `kSqrt2` = `std::numbers::sqrt2`, `kSqrtPi` kept (the true root, one ulp from `Pi12`) | 244deb75b |
| P5 (placement) | `SamplingAccuracy` (run policy) to qcMesh's Recipe.C; qcMath's `SamplingTarget` keeps `eta`; the consumer's slot is `SamplingSlot` | 7f1a625bf |
| F3 (7.3) | Projections' three hand-written NaN-safe maxes become `qchem::NanMax`; UTMath test | 1d11cb3c3 |
| C1 (7.10) | `c_light` to CODATA 2018, 137.035999084: 11 relativistic movers (Fm q99 Dirac level -1.1e-6 Ha, each equal to the analytic Dirac shift at the same c; Xe DHF -2.2e-7, Ne -2e-10 vs gates orders larger); M9's bit test pins it | 632eaf59d |

## Step 2: placement (2026-12-22)

Importers by library (direct imports, outside qcMath) say most modules are generic math with broad or basis-level clients and stay:
Types, Blaze(.Core), Vector3D/Matrix3D, CMath/Constants/Factorials/IntPow, Math (the umbrella), Angular, SolidHarmonics, Gaussian,
GaussianSlater (deliberately below both radial and atom-centred sets, D-RK-ONCE), SpecialFunctions, FFT/NUFFT, BlasProducts, ReadOnly,
ScalarFunction/VectorFunction, PositionJet, DIIS (ChargeDensity and SCFAccelerator), NanMax.  Candidates to move UP, each with a
consumer-side reason:
- **Smearing** (importers: ElectronConfigurations' `OrbitalView`, SCFIterator's `SCFParams`; its tests already live in UTElConfig):
  occupations, the chemical potential and -TS are electronic-structure physics, and `DeckName()` is input-deck spelling used only by
  `Calculation/Imp/DeckJson.C`.  Home: qcElConfig (layer 2, below both importers), with `DeckName` moving to DeckJson.
- **PointSampling** (importers in qcMesh, qcChargeDensity, qcHamiltonian, Calculation): `SamplingAccuracy` carries SCF/run policy
  (Ha targets, `residualGate` = MinΔρPerElectron, `tauScale` set by SolidCalculation); the math reads only `eta`, `tau`, `tauTarget`.
  The policy half belongs in qcMesh or the policy layer (step 7 finding 2).
- **Projections** (importers: qcBasisSet, qcMesh): `LevelFinish` / `LevelFields` are the GPW ladder's basis/XC-feed vocabulary.  Home:
  qcMesh, below qcBasisSet's use of it.
Naming, no action: six modules are `qchem.Math.X`, the rest `qchem.X`; `Constants.cpp` is the one `.cpp`.  A rename churns every
importer for no behaviour; noted only.

## Step 7: the independent SOLID read (2026-12-22)

A read-only agent was given the code and the house rules, not this review's conclusions.  Its findings, checked against the tree
(CONFIRMED = read in the code here; PLAUSIBLE = consistent with the code, not demonstrated):

| # | finding | verdict |
|---|---|---|
| 1 | **Unary `-` on Matrix3D returns `-Transpose(m)`** (`matrix3d.C:211`, the 9-argument constructor is row-major); the binary `-` takes a non-const left operand; the `Matrix3D(T&)` / `(T&,T&)` constructors take non-const references.  UTMath has no Matrix3D test.  A textual scan found no caller of unary `-` on a Matrix3D (SpaceGroup writes `-1.0*op.W`), not proof. | CONFIRMED (the defect); callers PLAUSIBLY none |
| 2 | `SamplingAccuracy` mixes run policy into the math; `FourierTarget()` is `const` but returns a mutable `SamplingTarget*` the sampler writes statistics through (an output hidden in an input; two samplers sharing one target would race). | CONFIRMED (the shape); the race PLAUSIBLE |
| 3 | `Projections.C` holds GPW ladder vocabulary and non-trivial inline bodies; the NaN-propagating max is hand-written three times beside `qchem::NanMax`. | CONFIRMED |
| 4 | `Smearing` is physics + deck spelling (`DeckName`); `kSqrtPi` & co duplicate `qchem.Constants`. | CONFIRMED |
| 5 | Cancellation at small x: `SphericalBesselPrime` at l=0 (`cos x/x - sin x/x^2`, ~ -x/3) and `SphericalBessel1` for 1e-6 < x < ~1e-2; x = 0 gives inf/NaN; `lmax < 0` writes out of bounds.  LAPW's `SolveRadial` evaluates at q*r[0] on a log grid starting near 0. | CONFIRMED (the formulas); the LAPW impact PLAUSIBLE |
| 6 | `Fact`/`DFact`/`Twon` are raw exported `std::array`s (NMax 19) indexed by callers with no check or an assert only: the Hermite3 failure mode CLAUDE.md names.  `DFact`/`Twon` have no client outside qcMath. | CONFIRMED |
| 7 | Non-trivial non-template bodies in interfaces: NUFFT's `Type2`, SolidHarmonics (`RealYlm`, `YlmCartesian`, `MultiplyR2`), SpecialFunctions, Angular's `GenerateSolidHarmonics`, DIIS, `SymEigen3`. | CONFIRMED |
| 8 | Asserts where a cheap entry throw belongs: FFT's pow2 / size checks, NUFFT's k-in-box and `tol > 0`, Blaze's `NarrowExact`. | CONFIRMED |
| 9 | Dead or trap exports: `RotateX`/`RotationY`/`RotationZ`, `SumSquares`, `angle`, `angle_degrees`, `Rad`, `Rad90`, `vec3mat_t`; Vector3D's `<`/`>` compare MAGNITUDES (two distinct vectors of equal length are equivalent: a map-key trap, which is why `IVec3Less` exists). | CONFIRMED (names to be re-grepped before deletion) |
| 10 | `Constants.cpp`: `const double` with dynamic init where `constexpr` (via `std::numbers`) is the rule; `c_light = 137.035999139` is CODATA 2014 (2018: 137.035999084), and a physics constant in the math leaf. | CONFIRMED; the value is a physics question for the user (it moves relativistic anchors) |
| 11 | `SymEigen3`: absolute 1e-15 stop not scaled by the matrix, silent at 100 sweeps, eigenvalues unsorted. | PLAUSIBLE |
| 12 | Blaze's using-lists kept three times; `zero`/`zeroH` duplicates; a doc comment on the wrong function. | CONFIRMED, minor |
| 13 | Matrix2D/3D `operator()` and `(&M11)[k]` step between members by pointer arithmetic (formally UB), unchecked. | CONFIRMED, minor |

Clean by its read: BlasProducts, ReadOnly, NanMax, GaussianSlater, Gaussian, IntPow, CMath, Math, BlazeCore, VectorFunction,
ScalarFunction, PositionJet, the M2 FFT split (bar 8), the 2D types after M1; PointSampling's `CachedBound` static is justified and locked.

Rulings (2026-12-22, through the controller): **Smearing** moves to qcElConfig (user: "yes qcElConfig").  **`c_light`** moves to
CODATA 2018, 137.035999084 (user: "you decide"; the controller's decision), in its own commit so its movers are attributable: each
relativistic mover is re-judged against its oracle, naming any oracle that used another c and the size of the shift against the
oracle agreement; M9's bit test then pins the new value.  Still with the user: PointSampling's policy half and Projections' placement
(so finding 3's NaN-max triplicate waits with it).  11 and 13 are M10 and M11.  12, no change (controller, 2026-12-22): the four using-lists serve four
lookup scopes (namespace `blaze` for the reduced-BMI ADL set, `qchem::blazem` for qualified names, the global namespace and `qchem`
for operators), `zero`/`zeroH` return different types, and the misplaced comment went in M7.  Finding 3's NaN-propagating maxes wait
with Projections' placement.

Gate for M1-M9 (on land139, merge 4c4a86c5f): Release and RelChecked green; UTMath 55/55 in both trees; short 2661/2661 (+16 = the
new UTMath cases); anchordiff 0 movers against land138 and against land139's rerun of its 8 first-run restart failures
(`LastTest.short.land139.rerun8.log`; the 5 "movers" against `land139.log` are those first-run failures).  So M3 (Matrix3D
negation) and M5 (Bessel at small x) moved no anchor at 1e-10: no caller relied on the transposed negation, and the LAPW/APW
gates did not move.  Log: `~/Code/qchem6-runs/laneB-blocked/LastTest.short.review-math-M39.log`.

## The user's read of the pages (2026-12-27)

The user went through every qcMath page and left comments module by module.  What each led to:

| comment | what was done |
|---|---|
| pages by module, not by file; no history, no insider memos | each module has one page with a compiled sample (`src/Math/examples`, `src/AD/examples`); the history that is still useful is in plain `//` comments |
| `blazem::zero`, `zeroH` | removed: `hmat_t<T>(n, 0.0)` says the same (the constructor is in our Blaze fork) |
| `blazem::conjs` ("blazem is ours, should we not export blazem::conj ?") | removed: Blaze's own `conj` did nothing to a single complex number until our pin c90b4a299; it does now, so `blazem::conj` serves a number, a vector and a matrix (test `Blaze.ConjConjugatesANumberAnElementAndAMatrix`) |
| the Blaze levels on one page | `src/Math/Blaze.dox`, page `blaze_levels`, linked from every level |
| `qchem.Math.ReadOnly` "merge into one of the blaze modules?" | in `qchem.Blaze` |
| `qchem.CMath`: do we still need it? `qchem.Math`: "more noise than convenience" | both removed; a file imports `std` and the module it uses (`qchem.Constants`, `qchem.IntPow`, ...) |
| `qchem.Math.Angular` into SolidHarmonics; `RealYlm` to take an `rvec3` | done |
| GaussianSlater → `Rk_Gaussian`, the same for Slater functions, `n` for the powers | `qchem.Math.Rk_Gaussian` and `qchem.Math.Rk_Slater` on one shared recursion; the radial Slater `RkEngine` fills its tables from it, so the factorial table no longer limits its l and `PascalTriangle.C` is gone |
| FFT: any combination of 1-D / 3-D and size | one engine, PocketFFT, for every size; our radix-2 is gone (3 to 5 times slower on its own sizes, the powers of two) |
| NUFFT into FFT?  PointSampling into FFT? | no: a change to `qchem.PointSet` recompiles 616 files (every mesh is a point set), a change to `qchem.FFT` 11 (`scripts/import-blast`) |
| `PointSampling`: "I don't see a class or struct named PointSet"; `SampleOn` as an overload of `op()` | `qchem.PointSet`, class `PointSet`; `f(mesh)` |
| `PositionJet`: "Why is it a PositionJet and not just a Jet?", "Does this belong in the qcAD library?" | `qchem::AD::Jet<T>`, module `qchem.AD.Jet`, in qcAD |
| `Projections` out of place | OOD-SOLID V-PROJECTIONS-HOME, for the qcFitting or qcChargeDensity row |

Kept, with the reason on the page: `qchem.IntPow` (`std::pow(double,int)` calls the general power; C23's `pown` is not in C++23; ours is also the fastest of
the four measured), `qchem.Math.DIIS` (qcDensityMixing and qcSCFAccelerator both use it, and neither may link the other).  Not added, for want of a client: a Slater
partner of `qchem.Math.Gaussian`; a gradient over a whole mesh in `DifferentiableFunction` (one diagnostic loop would use it).

Removed because nothing called it: `blasm::AddSlabProduct`, `FFT::IsPow2`, `FFT::NextPow2`, `col_t`, `rcol_t`.

## The last steps: trackers, exports, bodies, rules, tests, threads (2026-12-27)

- **3 OOD**: V4.2 (`SolveSPD`/NNLS to qcMath at a second consumer) has no second consumer, so it stays.  V-PROJECTIONS-HOME is new and waits for the
  qcFitting / qcChargeDensity rows.
- **4 Clean**: no row is about qcMath's own code.
- **5 Work**: three rows touch it and stay: the FFT's single thread (a performance row: it needs a measured run), the expert knob for c, and the Blaze fork's `heevx`
  (qcLASolver's workaround).
- **Exp**: `NUFFT::Type2::GridSize` and `MidpointRasterSampling::Divisions` had no caller and are gone; `Type2::AxisErrorMax` is private; `uintpow_tail` is not exported.
- **Imp**: fourteen bodies of `Projections.C` moved to `Imp/Projections.C`.  What is left in the interfaces is templates, `constexpr`, one-liners, and `intpow`,
  which must be inlined (as a call it was 7% of the GPW box walk, `perf` 2026-08-26).
- **Rules**, four defects:
  - The error check of the Fourier sampler dropped a NaN (`std::max(e, NaN)` is `e`): a series with a NaN reported "delivered error 0".  It reports NaN now
    (`NanMax` in `Imp/PointSet.C` and `Imp/NUFFT.C`).
  - `YlmCartesian(l,m)` with |m| > l read outside its table before it reached the check in `RealYlm` (a segmentation fault in the mutation pass); it throws now.
  - `GenerateSolidHarmonics(l<0)` was an assert, dead in Release; it throws.  So does `MultiplyR2(n<0)`, which returned its input unchanged.
  - `Monomial::operator[]` stepped a pointer between members (undefined; the same as M11).
  - The one mutable static (`CachedBound`) is justified and locked; no `getenv`, `void*` or pointer key.
- **Tests**: Vector3D, Vector2D, Matrix2D, IntPow, DIIS and SolidHarmonics had no test in UTMath; 21 new ones, two of them moved here from UTGaussian_BS.  Eight
  deliberate bugs, one at a time, were all caught.
- **Threads**: qcMath has no OpenMP region of its own.  The weekly thread-sanitizer run of 2026-12-23 reports 0 races in 2742 tests.
- **6 Face**: the user's read above.

**The short tier on the finished library** (7ab545c35, 2026-12-27, against land171's): 2897 tests, 0 failed, the 5 usual skips.  Of 2788 compared, no energy moved by more
than 1e-10 Ha, and one iteration count changed: `ResponsePolarizability.GPW_Si_k222_Imposed_RefusesByName`, 29 → 28.  It did not move in the run before the new FFT, so it is
the FFT's roundoff: in the raster pilot's re-convergence the GDM line search weighs an energy difference of 1.8e-15 Ha, below the energy's noise, and so changes to the
[F,D] rule one step earlier.  Both runs meet the gate at the same energy.

## Mut: planted errors, the second pass (2026-12-27)

The eight above were all in SolidHarmonics, DIIS and PointSet.  This pass took the rest with `scripts/plant-errors`: 119 errors that compiled, 109 caught in the end (2 by a crash),
10 equivalent.  When first tried, 41 were missed.

| file | caught | equivalent | what the new tests add |
|---|---|---|---|
| NUFFT | 18 | 2 | the bound is reached by the worst plane wave (a bound cut to a tenth passed before), a repeated coefficient, every face of the box |
| SpecialFunctions | 17 | 2 | Bessel functions at a tiny argument, Legendre polynomials |
| Projections | 14 | 2 | the arithmetic, the empty record, the refusals, the key order |
| Matrix3D, matrix3d, vector3d | 23 | 1 | a nearly diagonal matrix, rows and columns |
| FFT | 10 | 0 | wrong grid sizes |
| BlasProducts | 9 | 0 | the slab product overwrites what was there |
| RkDerivatives, Rk_Gaussian, Rk_Slater | 18 | 3 | the refusals on both sides of each limit |

The equivalent ten, and why no test can see them: the complex conjugate of a transform read only by its absolute value; a `floor` before an index that is wrapped anyway; a rescaling
factor normalised at the end; a value set twice, the same to roundoff; a guard for a length no caller passes; two limits the next function checks again; the transposed read of a symmetric
matrix; two size checks that Blaze repeats with an exception of the same family.

No planted error was a real one.

## Step 8b: the end (2026-12-27)

![qcMath main sequence, end](../diagrams/ModuleReview_qcMath_8b_main_sequence.svg)

Made as at 8a, on 1185 files.

| module | importer files | Ca | Ce | I | A | D | a change recompiles |
|---|---|---|---|---|---|---|---|
| Types | 385 | 369 | 3 | 0.01 | -- | -- | 998 |
| Blaze | 229 | 212 | 2 | 0.01 | 0.00 | 0.99 | 683 |
| NanMax | 119 | 117 | 0 | 0.00 | -- | -- | 162 |
| Constants | 90 | 85 | 0 | 0.00 | -- | -- | 396 |
| Matrix3D | 40 | 39 | 1 | 0.03 | 0.00 | 0.97 | 1002 |
| ScalarFunction | 37 | 37 | 2 | 0.05 | 0.67 | 0.28 | 551 |
| Vector3D | 32 | 32 | 0 | 0.00 | -- | -- | 1009 |
| Math.SolidHarmonics | 27 | 26 | 2 | 0.07 | -- | -- | 310 |
| VectorFunction | 17 | 16 | 1 | 0.06 | 1.00 | 0.06 | 566 |
| IntPow | 16 | 15 | 0 | 0.00 | -- | -- | 259 |
| Math.Gaussian | 9 | 9 | 0 | 0.00 | -- | -- | 311 |
| PointSet | 8 | 7 | 5 | 0.42 | 0.60 | 0.02 | 616 |
| FFT | 7 | 7 | 1 | 0.12 | -- | -- | 11 |
| Math.DIIS | 7 | 7 | 1 | 0.12 | -- | -- | 9 |
| SpecialFunctions | 6 | 6 | 1 | 0.14 | -- | -- | 7 |
| Projections | 6 | 6 | 3 | 0.33 | 0.50 | 0.17 | 529 |
| Factorials | 5 | 5 | 0 | 0.00 | -- | -- | 28 |
| Math.Rk_Gaussian | 5 | 5 | 2 | 0.29 | -- | -- | 6 |
| Matrix2D | 4 | 3 | 1 | 0.25 | 0.00 | 0.75 | 7 |
| Math.Rk_Slater | 4 | 4 | 2 | 0.33 | -- | -- | 5 |
| BlasProducts | 3 | 3 | 1 | 0.25 | -- | -- | 4 |
| NUFFT | 3 | 3 | 4 | 0.57 | 0.00 | 0.43 | 4 |
| Blaze.Core | 2 | 2 | 0 | 0.00 | -- | -- | 999 |
| Vector2D | 2 | 2 | 0 | 0.00 | -- | -- | 9 |
| Math.Internal.RkDerivatives | 2 | 2 | 1 | 0.33 | -- | -- | 3 |

Reading: as at 8a, the shape is that of a math leaf.  The modules everybody uses are concrete types (I = 0, A = 0 or none), and the abstract faces lie near the main
sequence.  What the review changed is **how far a change reaches**:

| module | 8a, of 1077 files | 8b, of 1185 files | why |
|---|---|---|---|
| Matrix2D, Vector2D | ~800 | 7, 9 | they left `qchem.Types` (M1) |
| Factorials | ~805 | 28 | the umbrella `qchem.CMath` is gone |
| IntPow | ~805 | 259 | the same |
| Constants | ~805 | 396 | the same |

8a counted the files a module reaches through re-exports only; 8b (`scripts/import-blast`) counts every chain of imports, which is more.  So the falls above are
real, and at least as large as they look, but a rise may only be the counting: `qchem.PointSet` reads 478 at 8a and 616 here with the same importers.
`qchem.Types` reaches 998 files and has to.

## The user's second round (2026-12-28)

| comment | done |
|---|---|
| the dagger, not a bar | \f$H=H^\dagger\f$, \f$\Phi^\dagger W\Phi\f$; a star for the conjugate of a number or a function.  Now a rule of the Docs step: the other libraries get it in their own reviews, because there a bar also means an average |
| `mat3d_t` beside `vec3_t` | `mat3_t`, `rmat3_t`; and in two dimensions `mat2_t`, `rmat2_t`, `rvec2_t` |
| "stands beside them" | the page now shows three modules to choose from |
| `qchem.Blaze.Core` into Internal | yes: `qchem.Blaze.Internal.Core`.  `qchem.Blaze` used to re-export it, but only four lines outside qcMath wrote `blaze::`; they say `blazem::` now.  `Schur` moved to `qchem.Blaze` |
| formulas on the BlasProducts page | a table with both |
| `Matrix3D` counts from 1 | from 0, `Matrix2D` too: 621 index uses outside qcMath, on 293 lines of 92 files, 151 of those lines in the libraries.  The members `M11` ... are gone (one user outside) |
| `Pi12` rendered badly; π | the hexadecimal literal was to blame.  The names are `π`, `π12`, `π32`, `π52`, `Fourπ`, `Fourπ2`.  The pages' code font drew π like an n: they use DejaVu Sans Mono now |
| `NMax=19` and g orbitals | the comment was wrong: 19 served g (the largest factorial needed is \f$(4l+2)!\f$, 18! for g) and would have stopped at h (22!).  The table goes to 170 now, the last factorial a `double` holds |
| double factorials | `DoubleFactorial(n)`, -1 to 300.  It replaces a table and four loops in the code and three copies in tests |
| "see above" on FFT1D | the formula itself; four such comments in qcCommon's `Reporting` too.  Now a rule of the Docs step |

**Found on the way.**  `Pi12` said "correctly rounded" and was one bit low: it was the root of the rounded π.  `Smearing.C` knew, and kept its own.  The one constant is right now, so results that
use `π32` and `π52` move by roundoff.

**How the index change was checked.**  The compiler listed every place: the access functions were marked `[[deprecated]]` in a scratch state of the asserts-live build, which gives file, line and column of
each use, templates and tests included.  A script then lowered each index and its loop, and listed every other use of the loop variable, and every index that came from a caller, for a decision by eye.  The build with live asserts runs the
tests after the change, where an index of 3 stops the program.

It missed one place, which the tests of the crystal-file reader caught: `Integer(W)` in `CrystalFiles.C` computes an array index from the loop variable, `3*(i-1)+j-1`, after the last access to the
matrix.  All 188 changed loops were then read again to the end of their bodies; there was no second one.

**Blaze's operators.**  With the core no longer re-exported, 18 files did not compile: a template of the standard library looks for `==` or `<<` in the namespace of the operands' types.  So `qchem.Blaze`
exports the operators inside `namespace blaze`, once, in place of the two copies it kept in the global namespace and in `qchem`.  Blaze's `%` is exported nowhere, not even by the core module:
`Schur` calls a named function there.

**A last digit.**  The golden trace of `SCFTrace` moved by one unit in the 14th digit of Ekin.  With the old `Pi12` put back it does not, so that is the cause.  The test's own rule allows one unit, but
its comparison was too strict for a number near 149, where two doubles one unit apart differ by 1e-11 only to their own rounding; it allows for that now, and two units still fail.

**Planted errors in the new code**: 34, in `Matrix3D`, `Matrix2D`, the factorials, the constants and `Schur`.  29 were caught by a test, 3 by a check at compile time, and 2 were missed: `Matrix2D`'s second
column and its default, the unit matrix.  Both have a test now.

**Two contrived H₂ pairs moved by more than the last digits, 2026-12-28** (the landing sweep; UTCalculation).  With the old root of π alone put back into the merged code both energies return exactly,
at 1 and 4 threads.  The two pairs sit 0.008 and 0.05 bohr apart, and their odd block is nearly singular.  Compared with the same Hartree-Fock problem solved in 113-bit arithmetic:

| pair | smallest eigenvalue of S | exact E | old π12, error | new π12, error | exponents moved by up to 3 last bits, 49 runs with the old π12: error |
|---|---|---|---|---|---|
| 0.008 bohr, triplet | 9.35e-6 | 123.3491502940 | −5.8e-8 | +3.7e-7 | −7.5e-7 to +6.4e-7, rms 2.8e-7 |
| the same at 0.08 bohr | 9.34e-4 | 10.8531138558 | −3.3e-11 | not run | −5.7e-11 to +5.2e-11, rms 2.8e-11 |
| 0.05 bohr, held excitation | 9.13e-6 | 19.2022512182 | +3.9e-10 | −8.6e-9 | −6.8e-9 to +1.1e-8, rms 4.6e-9 |

So neither number was exact before, and the new ones lie inside the scatter that roundoff alone gives.  The scatter goes with the square of the smallest eigenvalue: a hundred times larger, ten thousand times
less scatter.  That fits an orbital with coefficients of order 1/√λ, whose repulsion with itself carries four of them; the Coulomb and exchange sums hold that term with opposite signs and different rounding.
Moving a nucleus by a few last bits shows none of this: the overlap's exponent is about 1e-5 and does not notice.
