# The NaN trap (QCHEM_FPTRAP), recipe and first census

User, 2026-12-20: "I used assert(!isnan(matrix)); routinely.  Typically at the lowest levels, trying and catch it at or near the
source.  Is there a way to have any and all nans to just throw?  Unlike +/-inf, nan seems to be a non useful concept for this sort of
work."  Approach left to the controller and lane A; built by lane G (branch `lane-g-fptrap`).

## What it is

- **The hardware does the work.**  Unmask the IEEE INVALID exception (`feenableexcept(FE_INVALID)`) and every instruction that MAKES a
  NaN (0/0, inf-inf, 0*inf, sqrt(<0), a libm domain error, an out-of-range `lround`) raises SIGFPE at that instruction.  Arithmetic on a
  NaN that already exists does not raise, so the trap fires at the SOURCE.  FE_DIVBYZERO / FE_OVERFLOW stay masked: an infinity is a
  legitimate value.
- **`qchem.FPTrap`** (`src/Common/FPTrap.C`, `Imp/FPTrap.C`):
  - `InstallFPTrap(who)`: called ONCE by a main before any OpenMP region.  It is a write-once process setting; a second call throws.
  - The SIGFPE handler prints the kind, the faulting instruction and a backtrace as `[FP trap]` lines, then aborts.  It never throws.
  - `FPTrapSuspended(why)`: a scoped guard for third-party calls that make and clean NaNs internally.  It clears the INVALID flag on
    exit and restores the mask.  No use so far: the first census found no third-party trap.
- **Threads.**  `pthread_create` copies the FP environment, and libomp copies the master's MXCSR into its workers at every fork
  (KMP_INHERIT_FP_CONTROL, on by default), so OpenMP workers trap too.  OpenBLAS's own pool is made at library load, before main, so it
  does not.
- **Where it is armed:** the three gtest mains (`IntegrationTests/`, `src/Common/tests/`, `src/BasisSet/Radial/tests/`) and `rundeck`.
  It is a no-op unless the tree has `QCHEM_FPTRAP`.
- **`QCHEM_FPTRAP` is OFF by default** until the RelChecked short tier runs trap-free (controller 2026-12-20); then it defaults to `QCHEM_RELCHECKED`.  It defines `QCHEM_FPTRAP` for
  `Imp/FPTrap.C` only and changes NO codegen.
- **Canary:** `UTCommon FPTrap.*`.
  - In a trap tree: 0/0 dies by SIGABRT with the handler's lines; quiet operations and infinities live; a suspension lets a 0/0 through
    and re-arms; a second install throws.
  - In Release the trap cases SKIP (4 skips; the install case runs).
- **Reading a trap:** `scripts/fptrap-symbolize <LastTest.log>` groups the tests by trap SITE (function, file:line, inlined frames).
  - `--per-test` prints one stack per test instead.
  - `--tree build/RelChecked` resolves a log whose scripts/snaprun snapshot is gone.

## Why not -ffp-exception-behavior=maytrap (tried first, refused)

maytrap tells the optimizer the FP exceptions are observable, so it never computes a lane it then discards.  Enzyme REFUSES it:
- maytrap lowers every FP op to an `llvm.experimental.constrained.*` intrinsic, which Enzyme at the pin (cdd0d1c2) does not
  differentiate ("Enzyme: ... strictfp").
- An Enzyme TU inherits strictfp from every BMI it imports: qchem.Types' Vector3D, inlined in BeckePartition.  So a per-file `ignore`
  does not rescue the 7 Enzyme TUs.

The tree therefore keeps clang's default `ignore`, with one consequence: **a guarded division or sqrt that the vectorizer turns into a
select can raise INVALID in a lane it discards**.  Example: `d==0 ? 0 : p/d` computed as a `vdivpd` over all lanes.  That is a CODEGEN
false positive.
- **How to tell one:** the scalar code guards the NaN away, and the fault is a packed instruction (`vdivpd`, `vsqrtpd`).
- **The trap-clean form** keeps every lane finite: `(d==0 ? 0.0 : p) / (d==0 ? 1.0 : d)`.

If Enzyme gains constrained-FP support, revisit maytrap: it would remove this class.

**Sentinels:** a scalar `x < tol` on a NaN compiles to the QUIET `ucomisd`, so most NaN sentinels pass silently.  MINSD/MAXSD
(`std::max`) and packed compares DO raise on a NaN operand, so a sentinel that reaches a max traps.  The census found one such case
(NanMax, below).

## First census, RelChecked short tier, 2026-12-20 (lane-g-fptrap on main 3ab1a1d2a)

- `ctest -j4 -LE long` through a heavy slot: **435 of 2578 tests trapped** (Subprocess aborted), 2143 passed.
- Log: `~/Code/qchem6-runs/qchem6/fptrap/LastTest.relchecked-fptrap.log`; sites in `sites.txt` and `pertest.txt` beside it.
- **Each test stops at its FIRST trap**, so sites 1-2 (380 tests) may MASK others.  After they are fixed, rerun the failed list
  (`ctest --rerun-failed`, ~10 min) for the next layer.

| # | site | tests | instr. | class | what |
|---|---|---|---|---|---|
| 1 | `Fitting/FitOperations.C:54` OrthogonalFit | 252 | vdivpd | **codegen** | `d==0 ? 0 : p/d` vectorized; the 0/0 lane is discarded.  The δ-fit's zero-weight Becke points (the 2026-10-31 guard). |
| 2 | `Mesh/BeckePartition.C:489` GatherBeckeImages | 128 | vdivsd | **real** | `(d-dNear)/(d+dNear)` is 0/0 when the point sits ON the nearest nucleus and `ib` is that image.  The NaN goes into `MaxS`, then `loose<eps` / `std::min`. |
| 3 | `SCFAccelerator/Internal/Imp/SCFAcceleratorGDM.C` OrbitalsAt (inlined Blaze `s*frac`) | 34 | vmulsd | **real-suspect** | `theta = s*frac` makes a NaN (inf*0): an inf singular value, or `frac` from `itsTrust/amax`.  GDM unit tests, Deck restarts, SolidState GDM resume. |
| 4 | `Gaussian/.../Boys/AuxillaryFJ.C:60` GetFjAt | 10 | vdivpd | **codegen (probable)** | the 6-term Taylor sum over k vectorized; the denominators are the constant factorials, so the INVALID comes from a lane outside k=1..6.  Confirm by disassembly.  Every HF force / ERI4 pullback test. |
| 5 | `SCFIterator/Imp/SCFIterator.C:1024` → libm log10 | 5 | libm | **real** | `ndigits=log10(-eb["Een"])+1` with Een > 0 or NaN on GPW Al and Na (inferred: log10 of a negative), then `size_t` of a NaN (UB) for a print width.  Not physics: the format. |
| 6 | `Mesh/BeckePartition.C:147` PlainNormalisation::Mu | 2 | vdivpd | **codegen** | `Rij>0 ? (di-dj)/Rij : 0` vectorized; the coincident-pair lane is discarded. |
| 7 | `Common/NanMax.C:18` NanMax | 1 | vmaxsd | **sentinel / codegen** | the test feeds a NaN by design; the isnan-guarded `std::max` became a branchless `maxsd`, which raises on a NaN. |
| 8 | `Symmetry/Lattice_3D/Imp/BlochQN.C:24` → libm lround | 1 | libm | **real-suspect** | `lround(t)` raises when `t` is outside long's range (`t==round(t)` holds for a huge t).  IrrepKey.EqualIndicesInTwoSpacesAreTwoKeys. |
| 9 | `PG_Cart_MnD/Internal/Imp/Hermite1.C` ctor | 1 | vfmadd213sd | **real-suspect** | `Getdef(..)*a12` with `a12=1/(2α)`: 0*inf when α_p=0.  Gaussian94Reader.NearEqualExponentLists…: does a zero exponent reach a primitive? |
| 10 | `Lattice/Imp/LAPW_IBS.C` MuffinTinRadialBlocks | 1 | vsqrtsd | **codegen (probable)** | `assert(E>0); sqrt(2E)` passes in the nightly with asserts live, so the sqrt of a negative was speculated from another branch.  LAPWTests.HydrogenGroundStateNearMinusHalf. |

- **Third-party: none.**  No trap in libxc, OpenBLAS or LAPACK.  The libm traps (sites 5 and 8) are our arguments.
- **Sentinels:** the expected `[F,D]` "unmeas." / `kNoValue` / `nnW` sentinels did NOT trap.  Their comparisons are quiet scalar
  `ucomisd`.  They may still sit behind the masking sites, and a CleanCode row to move them to `std::optional` stands on its own merits.
- **Cost:** none to codegen (the tree's flags are unchanged).  The trap itself costs nothing until it fires.

## Landing note

With the option ON by default in RelChecked, the nightly RelChecked tier reports every site above as a failure.  Today that is 435
tests.  Either fix sites 1-2 first (two codegen-clean guards and one real 0/0), or land with the option OFF and turn it on with the fixes.
