# The NaN trap: always on, in every build and every program

User, 2026-12-20: "I used assert(!isnan(matrix)); routinely.  Typically at the lowest levels, trying and catch it at or near the
source.  Is there a way to have any and all nans to just throw?  Unlike +/-inf, nan seems to be a non useful concept for this sort of
work."  Approach left to the controller and lane A; built by lane G (branch `lane-g-fptrap`).

**Always on since 2026-12-30** (user: "we desire 0 nans anywhere, they are like poison"; every run must "simply crash loudly at the first
creation of a nan"; "All we need to do verify that the trap is always and everywhere active").  Until then it was the option
`QCHEM_FPTRAP`, ON in RelChecked only, armed by a call in four mains.  The option and the call are gone.

## What it is

- **The hardware does the work.**  Unmask the IEEE INVALID exception (`feenableexcept(FE_INVALID)`) and every instruction that MAKES a
  NaN (0/0, inf-inf, 0*inf, sqrt(<0), a libm domain error, an out-of-range `lround`) raises SIGFPE at that instruction.  Arithmetic on a
  NaN that already exists does not raise, so the trap fires at the SOURCE, and it does NOT see a NaN that arrives from a file.
  FE_DIVBYZERO / FE_OVERFLOW stay masked: an infinity is a legitimate value.
- **The arming: `src/Common/FPTrapArm/FPTrapArm.C`**, an object file with a `.preinit_array` entry.  The root CMakeLists links it into every
  executable its own walk finds, so a new program is armed without a line of code.
- **The handler** prints the kind, the instruction, the run in progress, the last state the process saved and a backtrace as `[FP trap]`
  lines, then aborts.  It never throws.
- **`qchem.FPTrap`**: `FPTrapArmed()`; the crash notes (`qchem::report` and `SaveState` write them); `FPTrapSuspended(why)`, a scoped guard
  for a third-party call that makes and cleans NaNs of its own.  Production code has none.
- **Reading a trap:** `scripts/fptrap-symbolize <log>` groups the tests by trap SITE (function, file:line, inlined frames).
  `--per-test` prints one stack per test; `--tree build/Release` resolves a log whose scripts/snaprun snapshot is gone.

## Who is covered

| code | covered by |
|---|---|
| the main thread, `std::thread`, OpenMP workers | `pthread_create` copies the mask; libomp copies the master's MXCSR at every fork |
| OpenBLAS's pool | `.preinit_array` runs before the shared libraries' constructors, so the pool is made with the trap armed |
| libxc, libcint, LAPACK, HDF5, simple-dftd3, spglib | they run on our threads, under our mask; no suspension |
| the Python module `qchem_py` | each run and each Build, by a RECORDING (below): the run ends, the session goes on.  Not field sampling, bands or a reopened state's view, and not OpenBLAS's own workers, whose pool is made when the module loads |

## Inside Python (user 2026-12-30: *"GUI app needs to show a modal popup explaining what happened, and where in the code if possible"*)

`qchem::FPTrapRecording` is the trap for a process that must survive it.  The handler stores the FIRST invalid operation (instruction,
backtrace, the report run), masks the trap in the interrupted thread's own MXCSR and returns, so the instruction runs again and the thread
goes on.  The run is then worthless and is ended:

- the binding asks `FPTrapRecorded()` at each iteration's end and throws; the poisoned row is not shown;
- `Calculation::SaveState` refuses, so no state of such a run is ever written, whatever order a checkpoint and the row come in;
- the call raises `qchem_py.InvalidOperation` (`what`, `run`, `log`), and `qchem_py.nan_trap_canary()` makes a NaN to check a session;
- the row callback runs with the trap suspended: a caller's NaNs are its own.

`qchem-GUI` (`qviz/traps.py`, `qviz/trap_dialog.py`) names the place with `scripts/fptrap-symbolize --json` after the run has ended, which
needs the debug names: `qchem_py….so.debug` (64 MB) beside the module (26 MB), written at each link; without it the place reads "could not be named".  Gates: UTCommon `FPTrap.ARecording*`,
`Pybind.NaNTrap` (a NaN planted in the second iteration of a He SCF), the GUI's `tests/test_traps.py`.

This recording form serves a Python script that uses the library in its own process.

**The GUI: each calculation in a process of its own** (`qviz/worker.py`), and there the trap is FATAL, as in a program.  `libqcFPTrapPreload.so`
(FPTrapArm.C built with `QCHEM_FPTRAP_PRELOAD`, beside `qchem_py`) is in that process's `LD_PRELOAD`, so it is armed before numpy, OpenBLAS's
threads and `qchem_py` exist.  It covers what the recording does not: OpenBLAS's threads, field sampling, bands, a reopened state.  The
module hands it the crash note at import, and records nothing when it finds the trap already armed.  The GUI reads the `[FP trap]` lines from the
process's stderr; a death without them (SIGKILL when memory runs out, a segfault) is reported by its signal and its last lines.
Gates: `Pybind.FatalNaNTrap`; the GUI's `tests/test_worker.py` (a trap, a SIGKILL, a Stop and "End now" in mid-run: the session goes on).

## The two doors a NaN could still use (closed 2026-12-31, branch `lane-g-nan-markers`)

The trap sees a NaN that is MADE.  It does not see one that arrives ready-made, and arithmetic on that one is silent.  So:

- **No NaN marker.**  "Not measured" is an empty `std::optional`: the SCF trace's cells, the accelerator's SV and [F,D] readings, the
  chemical potential, gaps, the minimum check's readings, valgen's floor energy, the saved state's `commutator` / `densityChange` (written
  only when measured), and the Python cells (`None`).  A Davidson failure's residual is +inf, which compares.
- **Every reader refuses one by name.**

| door | what lets a NaN in | the refusal |
|---|---|---|
| JSON (deck, potentials, seeds, structures) | nothing: JSON has no NaN, and nlohmann refuses 1e999 and null-as-number | `Deck.JSONTextHoldsNoNaNAndNoOverflow` states it |
| basis files, crystal files, command-line numbers | libc++'s `stod`, `strtod` and `>>` read the word "nan" | `qchem.ParseNumber` |
| HDF5 states | any stored double | `HDF5::Group::ReadReal` / `ReadComplex` / `AttrReal` throw with file, dataset and element; `AttrMeasured` reads an old file's NaN as "not measured" |
| Python arguments | any double argument | `check_number` in the binding: ValueError naming the argument (option dicts travel as JSON) |

**`NanMax` / `NanMin` stay** (controller and lane G, 2026-12-31; this paragraph said "redundant" until then).  The trap stops a NaN when an
operation MAKES it.  It does not promise to stop one that is already there, because whether a comparison with a NaN raises depends on the
instruction the compiler picks.  Compiled with our clang 23.1.4, 2026-12-31:

| source | `-O3 -march=native` (every tree but a debug one) | `-O0` |
|---|---|---|
| `std::max(m, std::fabs(x))`, `std::min(m, x)` | `vmaxsd` / `vminsd`: raises, traps | `ucomisd`: quiet, the NaN is dropped |
| `a < b` | `vucomisd`: quiet, reads as false | `ucomisd`: quiet |

And a NaN can be there without an operation having made it: uninitialized memory holds any bits, and loading them never raises.  Lane H met
such an uninitialized stack read in `PairGrad2` the same day (reported by the controller).  `NanMax` keeps the NaN whatever the instruction,
and many of its callers then refuse it by name.  No production source of such a NaN is known.

## What proves it (every tree, no skips)

- `FPTrapAudit.EveryProgramIsArmed`: every executable is started with `FPTrapCanary` preloaded, which replaces its `main` by a 0/0 on the
  main thread, then on a new thread.  Each must die by the trap.  The list is configure's own, so a program cannot be left out.
- `FPTrapAudit.ITMainEndsArmed`, `RundeckEndsArmed`: the program runs its own `main` first (rundeck a whole Si SCF), then 0/0.
- `FPTrapAudit.NoSourceTouchesTheMask`: no source outside the trap's own changes the FP mask or suspends the trap in production code.
- `UTCommon FPTrap.*`: the main thread, an OpenMP worker, an OpenBLAS worker, an integer conversion, the message, the suspension.

## Why not -ffp-exception-behavior=maytrap (tried first, refused)

maytrap tells the optimizer the FP exceptions are observable, so it never computes a lane it then discards.  Enzyme REFUSES it:
- maytrap lowers every FP op to an `llvm.experimental.constrained.*` intrinsic, which Enzyme at the pin (cdd0d1c2) does not
  differentiate ("Enzyme: ... strictfp").
- An Enzyme TU inherits strictfp from every BMI it imports: qchem.Types' Vector3D, inlined in BeckePartition.  So a per-file `ignore`
  does not rescue the 7 Enzyme TUs.

The tree therefore keeps clang's default `ignore`, with one consequence, the FALSE ALARM:

### The class: a division the optimizer computes BEFORE its guard

`cond ? a/b : c`, or `if (cond) return a/b;`, is compiled as "divide, then keep or drop the quotient".  When the guard is false and a and b are
both 0 (or a sqrt's argument is negative), the dropped quotient is a NaN, and the trap fires.  The program's numbers never see it.

**Recognize one, in this order:**
1. The faulting instruction is a division or a sqrt: packed (`vdivpd`, a vectorized loop) or SCALAR (`vdivsd`, a plain `if`; site 11).
2. The source line has a guard that excludes the case, and the guard was false for the values at hand.
3. The machine code has no jump between the guard's compare and the division: `llvm-objdump -d -C -l`, or gdb at the SIGFPE.
If 2 fails (the guard let the 0/0 through, or there is no guard), the NaN is REAL: fix what made it.

**The four shapes met so far:** a guarded division in a loop (sites 1, 6); a guarded PRODUCT of array elements, whose unread factors are whatever
the stack holds (site 12, in an Enzyme derivative: no division anywhere near); a guard on a `std::optional`, whose unread value is whatever its bytes
hold (site 11: it comes and goes with the stack's contents, so one machine or one test traps and the next does not); a constant divisor in an
SLP-packed row, padded with zero (site 4).

**The fix:**
- **The trap-clean form floors the DENOMINATOR**, so the speculated quotient stays finite: `d==0 ? 0.0 : p/std::max(d, DBL_MIN)`.  Kept
  lanes are bit-identical whenever the real denominator is never subnormal.
  - Guarding both operands, `(c ? p : 0)/(c ? d : 1)`, is NOT robust: LLVM folds it back to `c ? p/d : 1` and speculates `p/d`
    (site 3 still trapped that way).
  - A guard that an `assert` makes provably redundant is folded away: after `assert(E>0)` the compiler drops `max(2E, 0)` and still
    hoists the sqrt (site 10).  Put the guard BEFORE the assert.
  - Constant DIVISORS packed by the SLP vectorizer get a zero padding lane (site 4: `{6,24,120,0}`).  Multiply by the reciprocal instead.
  - A `std::optional` divisor: read it once with `value_or`, then floor it (site 11).
  - A guarded product: no branch.  Read every factor always, from a valid index when the entry is missing, and multiply by `double(exists)` (site 12).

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

## The fixes (lane-g-fptrap-fix, 2026-12-20)

Each site was diagnosed in gdb at the SIGFPE (registers and the faulting instruction): `gdb -batch -ex "handle SIGFPE stop" -ex run
-ex "bt" -ex "p $xmm0.v2_double" --args <test exe> --gtest_filter=<case>`.

| # | verdict | fix | bits |
|---|---|---|---|
| 1 | codegen | denominator floored at DBL_MIN | identical |
| 2 | real (0/0) | `loose = 0` for the image the point sits on: exactly the decision the NaN made (out of the P-set and the series' stop).  The continuous limit (ratio 0) KEEPS the image and changes the meshes (`FoldedMesh` refuses an on-nucleus orbit point; a GGA gate moves 1.1e-6 → 1.9e-6), so it is an OpenWork row, "Becke gather on a nucleus" | identical |
| 3 | codegen | `itsTrust/std::max(amax, DBL_MIN)` inside the cap (lane A agreed; the uncapped path is untouched for any trust) | identical |
| 4 | codegen (SLP padding lane, `{…,0}/{6,24,120,0}`) | multiply by `InvFactorial[k]` | roundoff (1 ulp per Taylor term) |
| 5 | real (log10 of a positive Een) | `log10(max(|Een|, 1))` for the print width | print width only |
| 6 | codegen | denominator floored at DBL_MIN | identical |
| 7 | codegen (branchless MAXSD on the NaN the test feeds) | the max never sees a NaN | identical |
| 8 | real, harmless (`lround(inf)` before the body refuses an infinite shift) | `std::isfinite(t) &&` | identical |
| 9 | real (dzvp2.bsd S: exponents 0.0 and −0.2794, OpenWork §3) | the Gaussian94 reader refuses a non-positive or unparsed exponent BEFORE a primitive is built; the census's expected-unreadable set is unchanged | identical |
| 10 | codegen (sqrt(2E) hoisted out of the l loop with Znuc ≠ 0, E < 0) | `sqrt(max(2E, 0))` placed BEFORE `assert(E>0)` | identical |

A second layer showed up once these cleared.  `BeckeMeshUT`'s `UnwrapOntoNodes` (a test helper) divided before its `r>0` select; its
denominator is now floored too.

After the fixes: the 435 failed tests rerun 435/435 green with no trap.

## Second census, Release, on the cloud box (AMD Genoa, AVX-512), 2026-12-30

The trap on in Release for the first time: long 66 of 66, short 3194 of 3200, no compared test moved.  Logs:
`~/Code/qchem6-runs/cloud/20261230-190957/lane-g-nan-zero-b69298bac/`.  The local tiers below complete it.

**Clean census, all tiers, janr2 (skylake), 2026-12-30**, trap on, after the census fixes and the merge of land190 (dd6f48d71):
Release short 3214 of 3214 run (2 skipped, `Hardening`), 0 traps, 0 of 3173 compared tests moved against land190; Release panel | periodic
33 of 33, 0 traps, 0 of 31 moved against `main-bd2baf769_panel4t.log`; RelChecked fast tier 2828 of 2828, 0 traps.  The long tier
(66 of 66, 0 traps) ran on the cloud at b69298bac, before the fixes.

| # | site | tests | class | what |
|---|---|---|---|---|
| 11 | `Calculation/Imp/Climb.C` ClimbTailEstimate | 1 (`MOLOPT_Hydroxide.Sph_DeltaFit_LDA_KeepsItsChargeVsPySCF`) | **codegen** | `if (dBelow && d<*dBelow) return d/(1-d/(*dBelow))`: the scalar divisions are done first and discarded after.  With no rung below, `*dBelow` is whatever its bytes hold; with d = 0 and those bytes 0 it is a discarded 0/0.  No number saw it. |

- **How it was placed without the box's binary:** the source's IR compiled for znver4 has the call and the division exactly as far apart as the
  log's two frames (0x1ae2 bytes).  The generic (skylake) build speculates the same division, so the CPU only chooses the stale bytes.
- **No compiler switch turns it off:** `-mllvm -speculate-one-expensive-inst=false` leaves both the scalar and the vectorized form as they are.
- `NanMax`'s sample and `BlockedMatrix.MaxAbsKeepsANaNElement` feed a NaN on purpose: they suspend the trap.
- **A trap while the libraries load has no backtrace**, only its `site` line (object and offset): glibc's backtrace crashed there in all 125 programs.

## Site 12: the kinetic derivative, found by the weekly thread-sanitizer run (lane H, 2026-12-31)

`RealComplexTerms.ARealTRIMGPWBlockGivesTheOneElectronAndPPForcesAndVirialsAndNamesTheRest` trapped in the TSan tree at 3c546d0f.  0 races.

- **Where:** `PairGrad2` inside `KetPairAt`'s Enzyme derivative.  <p²> reads the Hermite block at l-1; for l = 0 that entry does not exist, and `Hermite2::operator()` answered 0 through an early return.
- **What:** the machine code multiplies d·e·f first and asks "was the index negative?" after.  For a missing entry the factors were never read, so their stack slots hold old bytes.  When those make an invalid
  product the trap fires, and the product is thrown away.  The next run of the same binary (under gdb) passed: it depends on what the stack held.
- **Not only TSan:** the Release build has the same defect.  Any run that takes a kinetic-energy gradient (a molecule's or a solid's force) could have stopped at random; none is known to have.
- **No wrong number:** with the trap off and the stack filled with signalling NaNs, the unfixed derivative is bit-identical to the one on a zeroed stack, in both builds, for S, <p²> and (a|b), s to d.
- **Fix:** `Hermite2::OverlapOrZero`, without a branch, used by `PairGrad2` alone.  Every other reader of the block only asks for indices that exist, and a branch-free `operator()` cost the three-centre kernel's runs 1.7 to 2.8 %.
- **Gate:** `KetGradient.DoesNotDependOnWhatTheStackHeld` (30 ms, fast tier): it fills the stack with signalling NaNs before each call.  On the old code it traps every time, in Release and TSan alike.
- **Why the faster tiers missed it:** the leftover bytes were harmless there.  A test that needs bad luck to fail is no gate; the filled stack removes the luck.

### The sweep that followed: no other derivative kernel has it (lane H, 2026-12-31)

Question: does another kernel multiply first and ask "is there an l-1 entry?" after?  A temporary build of `qchem.AutoDiff.Enzyme` filled 64 kB of stack with signalling NaNs before every reverse-mode derivative that
takes arrays (the largest frame of any is 4.8 kB).  It was not committed.

- **Covered:** every such kernel of `GaussianRF_AD.C` (radial, pair overlap and <p²>, pair Coulomb, nuclear, 3-centre, 4-centre, Hermite) and the two Becke weight gradients, molecules and lattices, forces and stress.
- **Ran:** the whole fast tier (2890) and the 61 slow tests on forces, gradients, pullbacks, virials, stress and Hessians, Release.
- **Result:** no derivative kernel trapped.  With `PairGrad2` put back to its old reads, 8 unit tests trapped, so the method sees the defect.
- **Not covered:** the scalar XC functionals (numbers in, no array to leave unread) and the forward-mode directional derivatives.

It found one trap elsewhere, in four tests:

| # | site | tests | class | what |
|---|---|---|---|---|
| 13 | `Calculation/RunOptions.C` `Solid::operator==`, from `MoleculeSetup.C` "is the `solid` block stated?" | 4 (`HamiltonianForces`, `HandGradient`) | **codegen**, OPEN | two `std::optional` values, both empty: libc++'s `==` compares the unread values first and drops the answer.  Traps when the stale bytes are a signalling NaN.  No wrong number.  Any molecular run passes here. |

## Landing note (2026-12-20, history)

Land the tooling OFF (`lane-g-fptrap`), then the fixes with the default flipped ON (`lane-g-fptrap-fix`).  Then tonight's RelChecked
nightly runs with the trap armed, and any new trap is a fresh failure.
