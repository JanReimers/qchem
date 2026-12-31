# CLAUDE — Project Conventions

Brief notes about module/library conventions, naming, and includes.

## My high level biases

- **Priorities, in order** (user, 2026-11-07; "there is probably at least one more"):
    1. **Get the right numbers for the given input deck**: the chosen model solved to ε.  A poor MODEL choice (a terrible basis set,
       too high an imposed symmetry, the wrong functional) gives a different kind of "wrong" number: the code solves what was asked,
       and where it can see the choice is poor (basis trim, a broken-symmetry probe) it WARNS, it does not substitute (pin 31: model
       choices are exempt from ε).  "Right" means right in ABSOLUTE terms, not bit-stable across a refactor (user, 2026-11-08): clean
       code outranks pinning an old number to 1e-10.  A refactor may move numbers by roundoff; judge them against ε and an
       independent route (`doc/Pins.md` pin 10), and never contort a design to keep the old bits.  Refactor movers are judged CASE BY
       CASE (user, 2026-12-01): a re-ordered sum is the common one ("I think all codes in the business just have to live with that"), and
       the test gates are sized to it; but a sum with alternating signs and a huge variance "suggest[s] a bad algo and should be trapped
       by the test gates" (CleanCode D-CANCELLATION-GATE).
    2. **Do it quickly** (CPU, threads) **and efficiently** (threads, RAM).
    3. **Put the burden in the code, not on the user**, as far as possible: be kind to the new grad student.  (Inspiration: the ISO C++
       committee's philosophy of putting the burden on the compiler writers.)  So the run picks its own grids from ε, refuses a bad
       combination with a reason, and reports its own health.
    4. **A clean SOLID / OOD framework**: be kind to future coders.
- **Framework vs efficiency are separate layers** (user, 2026-11-05).  The libraries (basis sets, fitting, charge density, ...) work for
    ANY combination in their product space.  Which combinations are too slow is a POLICY decided above them (facades, setup, defaults,
    warnings, refusals), never a hole left in a library.  "Not a production route" is a policy remark, not a reason to skip a combination.
    This is how priorities 2 and 4 coexist: efficiency is chosen at the policy layer, so it never makes the framework patchy.
    - **Policies live only in the policy layer**: `{Solid,Molecule,Atom}Calculation`, their setups and factories, never inside a library.
      So a future policy manager can find them all.
    - **Every policy reports itself**: when it fires it writes what it decided and why under a `policy` scope of the run report (CLAUDE.md
      run report rules).  The report then lists every policy a run met, and grepping that scope finds them in the code.
    - **Three outcomes**: REFUSE (Outcome with a reason) when the answer would be wrong or meaningless; WARN AND RUN, with a cost
      estimate from what setup already knows (points, functions, predicted RAM), when the answer is right but the cost is silly;
      REFUSE ON RESOURCES when it cannot finish on this machine at all.
    - **A problem-dependent choice is a HEURISTIC, not a fixed default** (user, 2026-11-27, on the molecular Coulomb route: "it is very
      problem dependent, which means emphasizing fixed defaults is folly.  However if we can make a heuristic guess at the fasted route,
      that is very useful.  It would be good to have all of our heuristics easy to locate and fine tune, in the code.").  So an unstated
      route is picked by a policy that predicts each eligible route's cost from what setup knows and takes the cheapest that meets ε; its
      constants are named calibrations with their measurement records, in one findable place (`CoulombRoutePolicy` is the first), and a
      stated choice always wins.
- I used to work on frustrated magnets so one of my biases is that I don't like the "closed shell only, polarized is a special case" mind set. Ultimately I want everything available Pol and UnPol ... and for me UnPol is the special case for efficiency.

## Build & test

- Build & test: `cd build/Release && ninja ITMain`, then `ctest -j4 -LE long` from `build/Release` (the 60 s-CPU `_Long` tier is `ctest -j3 -L long -LE "panel|periodic"`; a test whose name ENDS in `_Long` is in it, ruled 2026-10-02; plain `ctest` runs everything; the SCF convergence PANEL, `doc/SCFRobustnessPlan.md` §4, is `ctest -L panel`, run ON DEMAND through `~/Code/qchem6-runs/heavy` (`scripts/heavy`; never a bare `flock` on `.heavy.lock`, which waits for slot 0 only) (hours; its `_Panel_Long` cases carry a 4 h ctest TIMEOUT), not in the routine long tier (user ruling 2026-10-30): its fast `_Panel` cases ride the regular sweep, its full tier `_Panel_Long` is labelled `long;panel`.  The PERIODIC tier (labels `long;periodic`, controller ruling 2026-10-30) holds the COLD `_Long` gates whose claim a cheap twin now carries -- an anchor resumed from a vendored state in `decks/states/`, an identity at a smaller mesh (list: `QCHEM_PERIODIC` in the root `CMakeLists.txt`); it runs WITH the panel, `ctest -L "panel|periodic"`, and before any vendored state is refreshed (by an explicit `cp` the cold gate prints, never as a sweep side effect).  A LANDING sweep = the FAST tier, `ctest -LE "slow|long"`, or the full short tier when `scripts/needs-full-tier A..B` says FULL (user 2026-12-27, "Yes to all three", to: "run the fast set on ordinary landings. Run the full short tests every night, and before any change to the SCF, grids or defaults"; `cmake/SlowTests.txt` lists the slow tests BY NAME, everything not listed is fast; any doubt is FULL, and the slow tests a FAST verdict names are run beside the tier; the nightly runs the full short tier and compares it with the night before; `doc/Records/FastTierMeasurement.md`), plus `-L "panel|periodic"` when the lane touches SCFAccelerator / SCFIterator / the mixers / Calculation's SCF path, OR changes a grid, a routing rule or a mesh-sizing policy (user 2026-11-26, "Yes, add them", after 4cb017f0 and 5e00e761 moved six panel anchors no landing sweep saw)); the LONG tier is NOT in it (2026-11-29: the LONG tier moved to NIGHTLY: `scripts/nightly` (cron 03:45) builds main and runs `ctest -L long -LE "panel|periodic"`, the long tier AND the `nightly` cases, verdict `~/Code/qchem6-runs/nightly/<date>_<sha>_nightly.summary`; a lane whose change only a long gate can see still runs that gate by name before READY; it also runs before any vendored state is refreshed; landing sweeps run on the day's CLOUD queue box against its own main baseline, janr2 keeps builds, unit checks and RelChecked -- user 2026-11-29, "Yes go ahead. All your comments make sense.", after the tier-escape history showed long caught something short missed in under 1% of ~210 landings) — every
    gtest case (integration + library unit tests) runs as its own ctest test, load-balanced across
    cores with longest-first scheduling after the first run.  **Use -j4 by default on this 14 GB
    box: RAM, not threads, is the limit** (user 2026-10-21, re-ruled 2026-11-17): several GPW integration tests peak
    at 1-2 GB each, and a 16-way fan-out beside the desktop app OOM-killed the session (2026-08-06).  Oversubscribing
    threads is harmless ("if the machine ends up running 25 threads for an hour this is harmless.  RAM is bigger
    issue"), so the CONTROLLER may raise -j for a critical-path lane's build that other lanes wait on; concurrent GPW
    sweeps, not -j, are what to watch.  Longest-first means -j4 costs little wall time.  (ctest is for Claude/CI batch sweeps;
    the user drives tests through the C++ TestMate tree in VSCode, which discovers the same exes
    directly — keep `testMate.cpp.test.executables` in .vscode/settings.json matching any new
    test-exe names.)
- **`-Werror` is ON for qchem's own code** (`QCHEM_WERROR`, user 2026-12-15: "yes that is fine.  I suspect that if we simply disagree with a certain warning, we can just disable it."): third-party code and pybind/ are exempt; a warning we disagree with is turned off BY NAME (`-Wno-…`) in the root CMakeLists' warning-set block, with a one-line reason, never by a pragma in the source.  `-DQCHEM_WERROR=OFF` is the escape for a diagnostic tree (TSan, -O0) that meets a warning the sweep builds do not.
- **After a FAILED build, rebuild an executable or `allTests`, never a single object** (user 2026-12-15, "Yes go ahead"; lane G's finding, `doc/Records/CleanupHistory3.md`): when a module interface unit fails to compile, clang deletes its BMI, and a later `ninja <one .o>` downstream of it answers "no work to do" with the BMI missing and the source still broken.  An executable target (`ITMain`, `UTCommon`, `allTests`) re-runs the failed compile.
- **Removing an import needs the asserts-live build too.**  Every sweep build defines `NDEBUG`, so an import used only inside `assert()` looks stale and
    the sweep stays green; the nightly `build/RelChecked` is then what breaks (2026-11-04/05: two nights, no assert-live tests ran).  After an import or
    re-export change, also `ninja -C build/RelChecked -k 0 allTests`, and check `~/Code/qchem6-runs/relchecked/*.summary` says more than BUILD FAILED.
- **Heavy sweeps and overnight runs go through `scripts/memsafe`** (added 2026-08-17):
    `scripts/memsafe ctest -j4` runs the command in a cgroup scope with `MemoryHigh=9G` (override
    `-H SIZE`; `-p` additionally shields it from the kernel OOM killer for unattended runs — asks sudo
    once at launch), so a RAM
    squeeze SWAPS the scope out and throttles it instead of killing it — invested work survives as a
    crawl, not a corpse.  Context: the box now has a 32G swapfile (`/swap2.img`); the Aug-13 `ITMain`
    OOM kills happened because the old 4G swap sat chronically full, leaving the kernel nothing but the
    kill.  The `-j` discipline above remains the first-line defense; memsafe is the safety net.
    ⚠ memsafe does NOT cap a ROOTLESS PODMAN container: the container runs in its own libpod scope, outside memsafe's.  Cap it with
    `podman run --memory=… --memory-swap=…` (2026-11-27: an uncapped container run swapped 27 GB and was OOM-killed).
- **The compiler is clang 23.1.4, and configure needs ONE input** (switched 2026-11-24, ModuleToolchainPlan Step 0, lane G; user 2026-11-23: "external users who try and build, just need to provide a compiler path ... and our cmake files handle the rest"): `cmake -G Ninja -DCMAKE_CXX_COMPILER=/opt/LLVM-23.1.4-Linux-X64/bin/clang++ <src>`.  The root CMakeLists derives the rest: CC/FC, Release by default, `-fno-modules-reduced-bmi` (full BMIs: reduced ones do not merge the duplicate Blaze specializations of qchem.Types/qchem.Blaze), PIC, the libomp build RPATH with a configure-time LOAD check that refuses a mismatched libomp, and the Enzyme hint.  /opt + RPATH is deliberate: never /usr/local or ldconfig (system-wide, versions collide).  A compiler change needs a FRESH build dir (CMake cannot switch compilers in place, and an old cache carries the clang-21 OpenMP overrides).  Check: `ldd build/Release/CLIapps/rundeck | grep omp` names /opt/LLVM-23.1.4-Linux-X64/lib, and the run banner's `OpenMP regions=N`.
- **The standard library is LLVM's libc++, and `import std` is on** (user ruling 2026-11-25, "Go ahead with libc++"; lane G): the root CMakeLists puts `-stdlib=libc++` into the initial `CMAKE_CXX_FLAGS` (every compile, link, try_compile and dependency) and builds every target as C++23 with `CMAKE_CXX_MODULE_STD` on, so neither is an input.  A tree configured before the switch is REFUSED (`This project builds on LLVM's libc++`): wipe it, because libc++ and libstdc++ objects must never mix in one binary.  `import std` sits behind a per-release CMake UUID (CMake 4.2's), so another CMake stops configure, and the message says where to find the new UUID.  libc++ pulls in far fewer headers transitively than libstdc++ did, so a TU includes (or imports) what it uses: a missing `<string>` that used to compile now errors.  Check: `ldd build/Release/CLIapps/rundeck | grep libc++` names `/opt/LLVM-23.1.4-Linux-X64/lib/x86_64-unknown-linux-gnu/libc++.so.1`.
- **The weekly thread-sanitizer run** (user 2026-11-26: "Maybe the TSan run could be weekly if it is much slower"): no routine sweep runs threaded (landings and nightlies are serial), so it is the only check for races in OpenMP regions.  `~/Code/qchem6-runs/tsan-weekly` (cron, Wednesdays 21:00) checks main out into `~/Code/qchem-tsan`, builds `build/TSan` with `-DQCHEM_TSAN=ON` and runs ctest `-j1` at `QCHEM_OPENMP_THREADS=4` with libarcher (`OMP_TOOL_LIBRARIES`) and `scripts/tsan.supp` (libomp's own false positives only, each with its reason).  Verdict: `~/Code/qchem6-runs/tsan-weekly.d/<date>_<sha>.summary`, races listed by test.  A TSan tree is DIAGNOSTIC: its numbers and timings are never anchors.
- **Enzyme is REQUIRED: configure STOPS without it** (user ruling 2026-11-09: "Yes I think we make it required. Seems like a small burden for a lot of functionality.").  The AD derivatives (`src/AutoDiff`, the per-file `qchem_enzyme_sources` registrations) need the clang plugin built against THIS LLVM.  The pin is **cdd0d1c2** (`QCHEM_ENZYME_PIN`), checked out at `~/Code/Enzyme-cdd0d1c2` (a STANDALONE clone; it was a git worktree of a deleted `~/Code/Enzyme` until 2026-11-27, which broke the pin check) with one build dir per LLVM major: `build-llvm23/Enzyme/ClangEnzyme-23.so` (recipe: `doc/Records/EnzymeSpike.md` §1, lld shim included).  Configure FINDS it there by default; a pin move builds a new `~/Code/Enzyme-<pin>`, and `-UQCHEM_ENZYME_PLUGIN -UQCHEM_ENZYME_INCLUDE` on the reconfigure finds it.  Configure checks three things:
      - the plugin and headers EXIST, else `Enzyme is REQUIRED (user ruling 2026-11-09) and was not found:` with the paths and the build recipe;
      - the headers' git checkout HOLDS the pin (an old checkout silently gave a wrong gradient once);
      - a smoke derivative through the plugin under THIS clang gives 6 (`cmake/EnzymeSmoke.cpp`), else `does not differentiate under this clang`.
      Kernel lambdas capture constants BY VALUE: a by-reference capture of an index makes clang 23's Enzyme warn "Mismatched activity" (13ec4dc16).
- **The NaN trap is ALWAYS ON, in every tree and every program** (user 2026-12-30: "we desire 0 nans anywhere, they are like poison", and runs must "simply crash loudly at the first creation of a nan"): the first invalid operation prints a backtrace and aborts (`scripts/fptrap-symbolize <log>` names function, file and line; recipe `doc/Records/FPTrap.md`).  It is linked into every executable, so a new program needs no code.  So: never use a NaN to mean "not measured" (`std::optional` does that; the old markers are being removed), and never touch the FP mask outside a test.  An out-of-range conversion to an integer traps too.  The Python module `qchem_py` is the exception: there the run ends with an exception.
- **spglib is REQUIRED: configure STOPS without it** (user ruling 2026-12-11, "A: link spglib (Recommended)"; it gives the HPKOT band path its space group and standard cell).  The pin is **2.8.0** (`QCHEM_SPGLIB_PIN`), installed at `~/Code/spglib-2.8.0/install` and linked through RPATH (never /usr/local or ldconfig; the box's `/usr/lib/.../libsymspg.so.2` belongs to an oracle code and is not used).  Configure checks the version and a smoke call (diamond Si = 227), else stops with the recipe `doc/Records/SpglibBuild.md`.  `spglib.h` is included ONLY in `src/Symmetry/Lattice_3D/Imp/SpglibIdentifier.C`, behind the `CrystalIdentifier` face (user 2026-12-11: no C structs, void* or malloc/free leaking into our code, as with libcint).  The toolchain image carries it at `/opt/spglib-2.8.0/install`.
- **A dependency's pin move checks its LICENSE** (user 2026-12-21, "a quick and prudent check"): before moving any third-party pin (Enzyme, spglib, Blaze, nlohmann/json, googletest, libcint, libxc, HDF5, the bundled MathJax in `third_party/mathjax`, the LLVM toolchain), diff the new version's LICENSE / COPYING against the old.  A change that restricts who may use or work on the code -- e.g. the "MIT + NO CLAUDE" license (MITNC-1.0, 2026-12-19), which excludes Anthropic's tools and so the Claude sessions that build this project -- stops the move and goes to the user.  The current pins predate it.
- **To attribute anchor moves, diff two sweeps test by test**: keep each sweep's `build/Release/Testing/Temporary/LastTest.log`
    and run `scripts/anchordiff BASE.log NEW.log --tol 1e-10` (per test: last printed `Etot` and summed SCF iterations).
    The pass/fail line hides moves inside a tolerance; this does not (the 2026-10-22 anchor batch ran on it). A `BoundedSCF` prints `[bounded SCF] <why>` ... `[bounded SCF end]`; anchordiff skips what is printed inside
    that scope and compares what the test prints outside it, listing a test as "bounded, not compared" only when nothing
    is left outside (D-BOUNDED-ANCHOR, 2026-11-17: "looking at the energy or energy shifts after 2 iterations is meaningless").
- For a quick focused run, invoking the exe directly still works: `./IntegrationTests/ITMain`
    (filter `-A_*` for fast runs; a full `ctest -j4` pass is the regression anchor).
- Calling ninja directly is fine. (I earlier suggested cmake only because ninja rebuilds were flaky —
    needing file-touches to trigger them. If ninja works well for you, use it.)
- SCF integration tests (full SCF through the Calculation/AtomCalculation facades) live in
    IntegrationTests/; the exe target is ITMain (renamed from UnitTests/UTMain 2026-07).
- The actual unit tests live in most project-module (library) folders, under tests/ in each one.
- allTests is the CMake target to build every test exe. It is fine to just focus on ITMain or one
    pertinent unit test while developing, but please build and pass everything before any big commits.
- **A NEW test exe must be added to the `allTests` DEPENDS list in the ROOT CMakeLists.txt, or it is
    silently never built and never run.** Adding `add_executable` + `gtest_discover_tests` in a
    `tests/CMakeLists.txt` is NOT enough. When the exe is missing, ctest emits a placeholder named
    `<target>_NOT_BUILT` with status `(Not Run)` — and a Not Run does NOT show up in the
    `100% tests passed, 0 tests failed out of N` line, only in the FAILED list further down. So the
    summary reads green while the tests never executed. This bit `UTSCFAccelerator` (2026-08-09): 163
    lines of accelerator unit tests that had never run once. Two habits that catch it: after adding a
    test exe, check that ctest's total N went UP by the number of tests you wrote; and read the failure
    list, not just the pass percentage. (The `.vscode` TestMate glob is `UT*`, so a `UT`-prefixed name
    needs no settings change — the ctest side is the one that needs the edit.)
- **A ctest "Passed" in 0.0x s for an SCF test is a test that DID NOT RUN.**  CMake ≥ 3.30 discovers gtest
    cases through `--gtest_output=json`, and googletest escapes every non-ASCII BYTE of a name as `\u00XX`, so
    the `Γ` in a test name came back double-encoded (`Î` + U+0093) and its `--gtest_filter` matched nothing:
    gtest ran zero tests, exited 0, ctest printed `Passed 0.02 sec`.  **All 48 Γ-named SCF tests were skipped
    by every sweep from 2026-09-15 to 2026-09-20** while the summary read 100%.  Fixed in
    `IntegrationTests/CMakeLists.txt` (`DISCOVERY_EXTRA_ARGS --gtest_output=` forces the text-listing
    parser).  Two habits: `ctest -N | grep Γ` must show the Gamma itself, never `Î`; and any SCF test that
    "passes" faster than its SCF could possibly run is a filter that matched nothing — `ctest -V` shows the
    exact command, run it by hand.  (The defect only ever caught tests through ctest: `ITMain` run directly,
    and the TestMate tree, always ran them.)
- **An SCF that settles E but floors [F,D], a force that disagrees with the FD of E, a Newton/response solve that misbehaves, or
    a smeared run that will not settle: suspect H ≠ dE/dD FIRST** (user, 2026-12-06, "Otherwise ... we go off on a 2 day hunt and in
    the end (re-)discover" it).  Run the per-term FD gate before touching the optimizer; the full symptom table (GDM, forces,
    Hessian, Janak ε_i ≠ dE/dn_i, ε budgets) is `doc/Pins.md` pin 32a.
- **The SCF/mixing/accelerator guidance below is DISCOVERED BEST PRACTICE, not law** (2026-11-17): "discovered best practices that tend to be structure and possible chemistry (ionic, metallic, covalent) specific."  Each rule states where it was measured; data from another regime may override it (bring the data and the rule's scope).  Contrast the    design rules (no void*, no pointer keys) and doc/Pins.md, which are invariants.
- All same geometry restarts should either use GDM accelerator, or a DIIS->GDM ladder that switches to GDM when ΔE/E<1e-6.  Caveats: 1) kT=0, i.e. not partial occupations. 2) Guidlines for restarts after a geometry optimization move are work in progress.  If GDM is declined and it falls back to linear -- or is WAITING to engage ([F,D] above its gate; F⁻, 2026-11-17) --
the linear relax is capped at 0.2-0.3 (`DeclinedDirectMinRelax`, not 1.0!).  GDM now engages on unpolarized (occ=2) runs too (2026-10-01) -- ⚠ verified then on SINGLE-BLOCK runs only; a symmetry-blocked molecule with electrons in more than one irrep never engaged until lane B's da50a531 (2026-11-04: per-block nocc read off D', empty blocks passive, held fills keep each block's count; CH₄ C2v HF).  **MEASURED 2026-10-02 on NaF (`GPW_NaF.Γ_Imp_eqExactResume` / `Γ_Imp_eqColdStart`): from a converged state, or from a coarse-grid (Ecut 40) density onto the fine grid, standalone GDM starts at the answer (first iterate 4e-10 / 4e-8 Ha) and converges in 2 iterations; the Ladder's DIIS+Kerker rung steps the density away (1.3e-4 / 1.5e-4 Ha) and spends 4-5 iterations before handing off — 9 / 12 in all.**  So a restart test that shows DIIS wandering at ΔE/E<1e-6 is mis-set-up: use GDM for it, and pin a restart's first iterate (not just its iteration count).  Unmeasured: a restart whose density moved more (geometry, U) — may favour the Ladder.  MEASURED 2026-11-17 on the piloted radial ATOMS (Xe, U, Kr, Gd/Mn PP, cations; lane B): a RAISED-GRID re-convergence
is a changed H, so the carried D is at the answer in E but not in [F,D] (3e-5..2e-2): there GDM needs 9-28 iterations
and declines on open shells, while starting the linear step at the relax ceiling (1.0) halves the rounds
(`AtomPilotWarmStart`).  NaF's coarse->fine 2-iteration GDM result above is a SOLID; the atom result differs -- scope, not contradiction.
RESOLVED 2026-10-21: `SolidCalculation::Restart` enters the Ladder at its GDM rung at kT = 0 (a smeared restart starts on DIIS: a restored integer D' would let GDM engage and never apply the smearing), so the NaF gates now run the production Ladder in 2 iterations.  RULED 2026-12-16 (user: "(A) go with the cold recipe.  Follow the data."; OpenWork row 290, lane S): a RESTORED stage whose carried D lies OUTSIDE GDM's manifold (a non-idempotent SharedDegenerateOccupancy fill: GDM has nothing to start from and the Ladder retreats) starts on the COLD stage recipe (Pulay on D 0.45, Null), not the Ladder and not the 0.2-0.3 cap above.  MEASURED on the raster pilot's restored rounds (kT 0): LiCoO₂ PBE k222 converges in 47 (the cap plateaus at 80), SiBox Γ 44 / 35 and Al Γ 59 iterations (land97 56 / 41 / 92, capped 96 / 61 / 110).  A restored D inside the manifold keeps the GDM rung.  Same-geometry warm restores of a molecule or an atom now enter the GDM rung too (user 2026-12-16, OpenWork 3H; measured on H₂O, O₂, O: equal or one fewer iteration).
- **GDM's direction by stage kind** (user rulings 2026-12-23, option (c), 2026-12-24, "Yes, use L-BFGS", and 2026-12-26, "Yes, L-BFGS" for pilot rounds; lane A, landed as land153, land162 and land169): a COLD or carried stage runs GDM as L-BFGS × Joint; a RESTORED stage runs L-BFGS × Joint when it KEEPS the GDM history saved in its state file, and PR-CG × Joint when that history is absent or dropped (policy row `RestoredGDMHistory`; a smeared run always drops it).  The choice is made at the stage's start, never from the run's own iterations, the same rule in every kind (`CalculationImp::ChooseStageGDMDirection`, policy row `StageGDMDirection`); a stated direction or partition wins.  MEASURED: L-BFGS × Joint was the fastest arm on all 23 GDM-driven race cases (O₂ triplet PBE0 27→11, H₂O HF C2v 37→18, B 22→8); the per-block partition was what made L-BFGS look worse before; L-BFGS without curvature history loses 1-6 iterations on short warm restores, hence PR-CG where no history is kept.  The saved history (user 2026-12-23, "Grid + small moves") landed as land159.  A grid PILOT'S ROUND (the pilot changed the grids and re-converges the D it audited) runs L-BFGS × Joint with no history, in every kind; measured on ten solids at kT = 0: fewer iterations on three (O₂ triplet 159→14, LiCoO₂ PBE+U Γ 32→24, Si k222 15→10), as many on seven; not measured on atoms or molecules, whose pilot rounds run DIIS unless GDM is stated.
- Always check [basis trim] on the console output, for diffuse-basis conditioning: every SCF run prints it now.  To trim, the deck states `basis.autoTrim:true` with top-level `orthoTol` > 0 (`solid.orthoTol` is the retired schema-1 place and `basis.vet` is retired, both refused by name).  We have lost a lot of time on this over this project.
- For MnO and most of these TMOs (rocksalt AFM-II transition-metal monoxides), Kerker+Pulay density mixing
    converges a FREE (unimposed) run well; the Ladder/GDM/MOM accelerator stack tends to fight a smeared,
    degenerate d-shell frontier instead.  A known-working FREE MnO recipe is already banked:
    `rundeck decks/MnO_AFM2_free.json` (was `gpwprobe mno` with `MNO_MOM=0 MNO_ACC=Null MNO_PULAY=8 MNO_PULAY_START=5 MNO_EPS=1e-6 MNO_SKIP_FM=1`; those env vars are retired, 2026-10-04)
    (doc/Benchmark.md, the CP2K-LOOP rows) — CONVERGES and holds AFM-II.  MnO AFM-II is hard to converge free
    but we have done it many times; reach for this recipe (or its close relatives already in doc/Benchmark.md)
    before re-deriving one from scratch.
- **Deck keys** (2026-11-12 / 2026-11-17): a renamed key keeps reading as an alias; a key may be RETIRED (refused by
    name, the message naming its new home) when the same change updates every deck in the repo, the GUI's deck writer
    included -- "we have no customers right now so removing keys is fine as long as we update all our decks accordingly."
    Banked `.rNNN.json` records that stop re-running are acceptable.

## Tests — naming and the DISABLED_ rule (from `doc/Records/TestSuitePlan.md`, ruled 2026-09-15)

- An SCF test is a POINT in a product space and is named as one:
    `TEST(<Basis>_<Material>, <k>_[<Grid>_][<Fit>_][<Model>_][<Sym>_][<Spin>_][<Occ>_][<Reservoir>_][<Machinery>_][<Ansatz>_][<Seed>_]<Claim>)`
    — axis tokens in the fixed axis order, the facade's DEFAULTS elided (so "no tokens" = what a user gets),
    k always named (`Γ` spelled `Γ`, `k222` lower-case; `<Model>` = the kind's default when elided: a molecule PBE0, an atom HF, a solid LDA; `U` for DFT+U (added 2026-09-20; molecular default PBE0 2026-11-29; molecular and atom SCF tests ENTER the grammar as `<Basis>_<Molecule>` / `<Basis>_<Atom>`, user 2026-11-29: "the a naming convention is very useful.  Especially with 2x10^3 tests."); a parameterized (TEST_P) atom test reads `<Basis>[_<Tier>]/<Axes or Atom>.<Claim>/<Atom>[_<Axes>]` (user 2026-12-15, "4. yes"), and since gtest keys a fixture by name across the binary, a second case list at one axis point is written as plain `<Basis>_<Atom>` tests, ONE claim per test (`CP2K` | `Anchor` | `eq<Token>`
    for a twin | a verb).  `scripts/testgrid` renders the grid from the binaries and CHECKS the grammar; a
    name that does not parse is a naming defect.  Files: `IntegrationTests/<Basis>/<Material>.C`.  Unit tests
    under `src/<lib>/tests` keep class-named suites; the grammar is for SCF tests only.
- **`DISABLED_` is not a token.**  A disabled test is one of: an INSTRUMENT (ladder/sweep a human reads) →
    a `CLIapps/` probe binary (`gpwprobe`), not gtest; a gate parked for COST → re-enable, `_Long`-tagged if
    needed; a campaign whose verdict is BANKED in `doc/` → delete; a real claim currently FAILING → an open
    tracker row.  Zero-assert tests are campaign leftovers: delete them.  **A claim that FAILS for a KNOWN defect owned by other work runs in the NIGHTLY tier and asserts its SPECIFIC failure** (user 2026-11-29,
    "Yes, specific asserts and move to nightly"; replaces the 2026-10-29 panel WILL_FAIL rule and its 2026-11-08 knownRed extension, "as long as they don't get lost").
    The test computes its real gate, unchanged and never loosened, and `EXPECT_FALSE(gate) << "FIXED: ..."`.  It then asserts the known failure in a stated band (the cap hit
    at its NMaxIter, through `qchem::ExpectedCapHits`; the energy offset; the moment) and prints `[known red] <Suite.Name>: ...`.  So it passes ONLY on that failure: fixed,
    or broken another way, it goes red.  It is listed BY NAME in the root CMakeLists `QCHEM_NIGHTLY`, labelled `long;nightly;knownRed`, out of every other tier, each beside
    an open row naming the work that fixes it.  The fixing lane takes it off the list when it goes red with "FIXED" and restores the plain gate.
- **An SCF that hits NMaxIter FAILS its test** (user, 2026-10-29).  `qchem.SCFCap`: the SCF reports every cap hit and
    both gtest mains turn it into `ADD_FAILURE` of the running test -- no per-test assert to forget.  A test whose subject
    is a deliberately bounded loop says so with `qchem::BoundedSCF bounded("why")` (rare; grep for it).  The cap is a
    safety net (default 100), never the recipe: gate on what the run can meet ([F,D] = `MinFD`, Δρ; Δ[F,D] is retired as
    a default gate, and the virial measures basis completeness, not convergence).
- An energy anchor that moves is RE-JUDGED against an independent route, never refreshed (`doc/Pins.md`
    pin 10); a failing charge / count / weight sum is physics and cannot go stale.
- **Tests tolerate any thread count; gates absorb ROUNDOFF only** (user 2026-11-28: "Our tests should tolerate changes in thread count." ... "We need to set the gates just loose enough to pass for any thread count, but we also don't want users to be surprised by bigger changes when they play with thread settings.").  A gate's tolerance covers summation-order roundoff (derive it at the gate from the sum's size, not by eye); a test failing only at some thread count has a gate too tight.  A change BIGGER than roundoff with the thread count -- a number, an SCF path, an iteration count past its budget -- or ANY run-to-run change at a fixed thread count (an unordered reduction) is a CODE DEFECT: an OpenWork row, never a looser gate.  The cloud box's threaded tiers against a serial run are the detector.
- **A case whose SCF wanders into another basin is not a unit test** (user 2026-11-28: "We also need to be aware of SCF wandering into a different basin.  That means the system&model is not a good unit test candidate.").  Tell it from a thread defect with a SERIAL rerun nudged at roundoff (e.g. the seed density perturbed by 1e-12): if serial flips too, the case is basin-sensitive.  Then pin the basin in the deck (imposed symmetry, starting moments or occupations), move it to the panel (it measures robustness, not a number), or restate the claim (e.g. "converges to the lower of the known states").

## pybind/ — do not modify (GUI/binding-owned)
The `pybind/` directory is the Python binding (nanobind C++ glue that compiles
`qchem_py.so`). It lives here only because it must compile against the C++20
modules; it is owned by the GUI/binding side, not the lib team. Lib-side work
MUST NOT edit `pybind/`. It links `libqchem` and rides the module build, so a lib
API change CAN break its compile — if that happens, FLAG it for the binding owner;
do not "fix" pybind/ yourself. (Built only under `-DQCHEM_PYBIND=ON`.)

## Modules & libraries

- **TIER ESCAPES are tracked** (user 2026-11-29: "We should track examples of short passes ... and a failure shows up in long.  The question then is why we could not catch that problem in the short tests?  Can we make a short test that captures the problem? And same goes for panel ... Right now we are 5% code development, 95% waiting for tests.  This will degrade 1% code development, 99% waiting if we are not careful.").  Every failure or anchor move a slower tier (long, panel, nightly) finds after the faster tiers passed gets an OpenWork §3 row answering WHY the faster tier could not see it and WHICH short gate now captures it.  November's three accuracy escapes were all grid / screening / routing changes on TM oxides at k222 or vendored-state restarts.
- **Prefer fixed-D tests on saved converged states** (user 2026-11-29: "should we be incorporating converged saved states into the UT/IT tests.  Perhaps there is some abstract unit testing theory that says this is a bad idea ... but I think for our situation we should move in this direction.  If restored states start acting differently for any reason we catch it right away.  Maybe only 10-20% of tests need to be full SCF.").  Reading (controller): most claims are operators, Fock builds, energies and identities at a vendored D (`decks/states/`), checked against an independent route; full SCF is kept for what only an SCF can claim (convergence, basin, budget, restart).  A restore whose producer settings differ from the test's in a way the test does not state FAILS, naming each key.  Each vendored state keeps its cold gate in the nightly / periodic tier.
- **A known-failing claim asserts its SPECIFIC failure and runs NIGHTLY** (user 2026-11-29: "Yes, specific asserts and move to nightly."; the mechanics, `QCHEM_NIGHTLY` and `ExpectedCapHits`, are in the DISABLED_ bullet below).  A `WILL_FAIL` passes on ANY failure, so each panel-red / knownRed case asserts its known failure (the cap it stops at, the offset it misses by), passing only on that, and leaves the landing sweep for the nightly tier.
- There is a hierarchy: a library contains many modules, which contain many classes. The compiler
    enforces no cyclic dependencies between modules. The linker enforces no cyclic dependencies between
    libraries. Cyclic dependencies between tightly coupled classes within a single module are allowed.
    I may also refer to the libraries as project-modules, in order to distinguish them from c++ modules.
- Only re-export modules that don't have `.Internal.` in the module name; the goal is to avoid
    importing internals across library boundaries. Unit tests are allowed to cheat and import Internal stuff.
- The only header in the project is `forward.H`. It is used to forward-declare unit test classes that
    need access to internals of certain library classes. Header files for submodules are used where appropriate.
- **Function bodies belong in `Imp/XXX.C`; a module interface unit holds declarations, templates and `constexpr`
    only** (user 2026-11-17).  Editing a body in an interface rewrites its BMI and recompiles every importer
    (CleanCode D-BUILD-BLAST ranks the worst).  Bodies MAY sit in the interface while it is stabilizing -- a judgement
    call, but for a lane working an N-step plan the end of the plan is the obvious point to move them; moving them
    early is not a problem.

## Naming

- Use CamelCase / PascalCase for names, breaking to underscores at acronyms — for example
    `HF_Evaluator` or `HF_DFT_Evaluator`.
- **Hamiltonian term names are `<Operator>_<Theory>[_<Variant>]`** (user, 2026-11-06): the theory is HF or DFT, and a variant appears only where two realizations differ in FORMULA, never for structure or grid: `Vee_HF`, `Vxc_HF`, `Vee_DFT`, `Vee_DFT_Dunlap`, `Vxc_DFT`, `Ven_PP_Local`.  The table of renames is in `doc/HamiltonianSprintPlan.md`.
- Cosmetic: I like using `dcmplx = std::complex<double>;` (already in `src/Math/Types.C`) — it has the
    same number of chars as `double`, so things line up nicely in a class interface.

## Includes & types

- Prefer `import qchem.Math` over `#include <cmath>` — feel free to add symbols you need to `src/Math/Math.C`.
- Prefer `import qchem.Blaze` over `#include <blaze/Math.h>` — feel free to add symbols you need to
    `src/Math/Blaze.C`. There are a couple of exceptions, for example `std::sort` cannot see exported
    Blaze `op==` or `op!=` for iterators.
    - A module that *defines a template* using Blaze operators (e.g. `0.5*matrix`) must `import qchem.Blaze`
        **itself** — ADL at instantiation consults the template's *definition* context, so it is NOT enough
        that the instantiating TU imports it. Symptom: *"call to function 'operator*' that is neither visible
        in the template definition nor found by argument-dependent lookup"*. The import is sufficient; no
        `<blaze/Math.h>` include is needed. Non-template code in an `Imp/` TU never hits this — which is why
        it only surfaces when an existing class gets T-templated into a module interface unit.
- Prefer `rvec_t` over `std::vector<double>`. We even have a push_back builder class (`VecBuilder<T>` in
    `src/Math/Blaze.C`) for `rvec_t` if you need to accumulate when the final length isn't known up front.
- Prefer `rmat_t` over `rvec_t<rvec_t>`. Sometimes there can be a very good reason for `rvec_t<rvec_t>`
    (push_back) — if so, let us discuss.
- **Prefer the standard range views in NEW code** (user 2026-12-12: "We should start using these more as we add code.  Retroactively upgrading old code is a separate project."): iterate two things together with `std::views::zip`, an element and its position with `std::views::enumerate`, a map's keys or values with `std::views::keys` / `values` -- never an iterator and an `int` index kept in step by hand.  All four work under our libc++ `import std` module build; the canary `StdViews.ZipEnumerateKeysValuesWorkUnderTheModuleBuild` (UTSymmetry) breaks if a toolchain bump loses one.  No retroactive sweep of old code.

## Memory & ownership

- Raw `new` ops are fine if the pointer quickly goes into a `std::unique_ptr` or `std::shared_ptr`
    (within a few lines). As a result `delete` should be rare or non-existent.
- void* is banashed from this project. It has no place in modern c++.
- Do not key map/set etc off pointers.
- **A mutable static needs a careful justification at its declaration** (user, 2026-11-22: *"use of static variables requires careful
    justification"*).  Namespace-scope or function-local, it is hidden process-wide state: it leaks between runs in one process (a geometry
    series, a test binary, the GUI session), races under threads, and can route around an interface.  The comment says what it holds, why
    per-process is right, and how it is thread-safe.  Acceptable so far: an atomic monotonic ID counter; a cache of a pure function of fixed
    inputs (a file read, a fixed table).  A WRITE-ONCE process default installed by a test main before any test runs (a second set throws, library code never sets it; user 2026-11-25 on the ITMain default `RunControl`: "I think this is a valid use for the global static.").  PER-THREAD SCRATCH (user 2026-12-15, "Yes please proceed", after "Every one of them is declared inside a function body"): a FUNCTION-LOCAL `static thread_local` work buffer that never escapes the call (no pointer or reference handed out) and is rewritten in full before every use; it saves a hot-path allocation per call, each thread owns its copy, and its comment says "rewritten before every use" so a reviewer can check it (the `PG_Cart_MnD` cube kernels).  A PROCESS RESOURCE'S SETTING written only inside an RAII scope (user 2026-12-22, "yes fine"; the thread counts in `Parallel.C`): module-private, set and restored by the scope (`ScopedWorkerThreads`), and a setter called outside a scope throws.  Not acceptable: warn-once flags, tuning knobs, test overrides, previous-iteration state.  A constant
    is `constexpr`, not `static`.  The controller's landing scan flags every new one.  Code that can never change a number (a diagnostic, a trace) is held to a lighter standard (user, 2026-11-23, keeping `Diagnostics::Scoped`: "For something like Diagnostics which is not part of production code, we can probably be far less disciplined than we are for the production code that needs to generate correct numbers to many decimal places.").

## Design

- The codebase makes liberal use of abstract interface base classes with no data (default constructors).
    These are derived from using virtual inheritance. This design creates many diamond inheritance patterns,
    which are considered harmless in this project. These are not "diamonds of death". Editorial: there is a lot
    of misunderstanding around this, which is why multiple inheritance was incorrectly banished from Java and C#.
- Prefer classes to do/answer high-level operations/questions rather than expose internal data with lots of
    Get functions. Not a rule, just a "prefer" — `src/ChargeDensity/Internal/IrrepCD.C` is a great example: it
    has no `GetDensityMatrix()`. And from the other direction, the outer ChargeDensity classes have no `GetIrrepCD()` methods.
- **Constructors pass concrete objects; factories concentrate the concrete associations** (user, 2026-11-05, on `SolidSCFIterator`).
    A specific class (Solid, not generic) may hold specific objects and should DEMAND them in its constructor signature, with no default
    and no null, instead of probing a generic face at run time (`isPeriodicCell`, a cast).  The burden of gathering or creating them is on
    the factory, and factories (factory constructors included) are the one place all the concrete wiring lives, so everywhere else depends
    on abstractions.  Factory internals are ALLOWED to look ugly.  This is Martin's dependency inversion: the code that knows the concrete
    classes is pushed to the edge, and that edge is the dirty part by design.  Keep the concrete type off shared generic bases.
- There is a lot of `dynamic_cast` in the code. The intention is that we only cast between (almost) pure
    abstract base classes, never from an abstract base to a concrete implementation. Please flag violations as
    you work. I have a TODO item to do a system-wide survey of these casts and throw custom exceptions full of
    relevant information in the event they fail. Again, unit tests are allowed to cheat.
    - **Exception: a symmetry family's quantum-number accessor** (user 2026-12-12, declining an abstract `KPoint` face: "KPoint is roughly the equivalent of making an abstract l_value class with a pure virtual getl() ... it doesn't really fix anything").  Implementation code inside a family needs its labels (l, m, k, κ, ...), and those labels ARE the concrete type's data, so `getl(const Symmetry&)`, `Getk(const Symmetry&)` may cast to the family's concrete label type -- provided it is the family's ONE accessor (never casts scattered through the code) and a failure throws with context (`RequireFace` / `qchem::FaceMissing`), never a bare `bad_cast`.  Future (user): if irrep labels obey common rules (integer or half-integer components; a k-point one direction at a time), a generic label accessor may replace the per-family ones.
- a call that can legitimately fail returns an Outcome; a broken invariant no caller can act on throws. RequireSiteBlocks is the second kind; Converge is the first.
    - **Where to check, and with what** (user, 2026-11-04).  Modern exceptions are zero-cost on the non-throwing path
      (table-based unwinding); what costs is the CHECK (a compare and a branch), so place it where it is cheap.
      - A **fixed-size table indexed by a runtime value** (an LMAX-sized array, a cache slot) checks its bound ONCE at
        the entry point (the table's construction, or the evaluator's) and THROWS -- never per element access in a hot
        loop, and never an `assert` alone: an assert vanishes in Release, which is how the Hermite3 LMAX-3 overrun
        silently corrupted Li q3's C3/C4 local PP by 9-30 mHa (lane H, 2026-11-03).
      - `assert` is for invariants INSIDE hot loops, where even a branch matters.  Those are exercised only by the
        assert-enabled RelChecked tier, so a hot-loop invariant needs a RelChecked case that reaches it.
- **Cross-cast trap (lane B, 2026-11-04; a libstdc++ RUNTIME bug by the standard, not a language rule):** `dynamic_cast` from a shared virtual base to an unrelated
    public face returns NULL when the class lists that face BEFORE a non-public base that also inherits the virtual base; listing the face AFTER it works.  The
    result must not depend on base order.  8-line reproducer, clang and g++ alike: `doc/Records/dynamic_cast_order_repro.cpp`.  So: non-public bases before public
    faces, and a null from a cross-cast that should succeed is this first.  Under libc++ (libc++abi's `dynamic_cast`) the reproducer casts correctly in both orders (re-run 2026-11-28), so no qchem binary hits it now.  Keep the order anyway: it costs nothing and guards any libstdc++ build.
- **`GetXxx()` is the CACHED accessor and returns a REFERENCE; `MakeXxx()` is the uncached compute and
    returns BY VALUE** (user, 2026-08-10).  A caller needing an owned copy asks `Make`; it never asks `Get`
    to change its return type.  If your `MakeXxx` does not COMPUTE anything you are a forwarder, not an
    implementer — override `Get`.  Visibility (public vs protected `Make`) is deliberately UNSETTLED; **when
    you loosen encapsulation, say WHY at the declaration** (which client, why the cached `Get` would not do)
    — the eventual policy can only be decided from those reasons.
- **The tier-1 abstract hubs are PROTECTED** (user, 2026-11-03; `doc/OOD-SOLID-Cleanup.md` V-INTERFACE-TIERS): `qchem.BasisSet`, `Orbital_DFT_IBS`,
    `Orbital_1E_IBS`, `G_FieldEvaluator`, `ChargeDensity`, `LASolver`, `Hamiltonian`, `WaveFunction`, `Fitting.FunctionFitter`, `Symmetry.Representation`.
    Adding to or changing their inheritance or member functions needs a DESIGN DISCUSSION with the user first; trimming a re-export under the
    re-export rule does not (user, 2026-11-05).  PRE-APPROVED (user, 2026-11-08): augmenting a hub's integral / evaluation faces with the
    DERIVATIVE version of an existing method, beside it (a `Make…Pullback` returning an `Outcome`, an evaluation face's jets); cite the
    ruling in the snapshot commit.  ctest `HubInterfaceAudit` (`scripts/audit-hub-interfaces`) fails on any
    change to their exported declarations or re-exports until `scripts/hub-interfaces.snapshot` is regenerated (`--update`) in a commit citing the
    ruling.  Every `Get` on such a face is scrutinised: why does A hold B, what will the client do with it, why can't A do it?
    **Never route around a hub** (user, 2026-11-21: *"A brief discussion is always preferred over finding \"workarounds\" for hub changes."*): a global, a
    namespace or function-local mutable static, a `getenv`, a singleton or a cast to a concrete class that carries what a hub face should is a DEFECT
    hiding a hub change.  Bring the diff instead; the ask is cheap.  The controller scans every landing's diff for these side channels.
- **Lazy caching only for what never changes; density-dependent state is built at the refresh** (user, 2026-11-07).  A pure function of
    fixed inputs (basis integrals, overlap, a mesh) may build on first use and cache forever (the `Get` rule above).  Anything that depends
    on the density may NOT: a block query that builds on the first block it sees is a hidden write, depends on block order and on "the
    density I saw last", races under threads, and grows special cases (the HF "GetEnergy has no whole basis" latch).  All the laziness
    saved was ONE line in the SCF loop that says "everybody, start using this charge density" -- and that line is a GOOD thing: the run
    sequence shows it.  So every term builds its density state in `RefreshForDensity`, the block query is a pure read, and `DensityID`
    checks the two agree (`doc/OOD-SOLID-Cleanup.md` V1.41, option C).
- **One result, several realizations: a one-of-N record, not a class hierarchy** (user, 2026-11-07; `doc/OOD-SOLID-Cleanup.md` V-ONE-OF-N).
    It recurs: one operation whose result can be dense, diagonal, identity, keyed by G, or a matrix-free closure, chosen by the PRODUCER.
    The house shape is a record holding every realization with EXACTLY ONE populated (an empty member is cheap): a discriminated union
    whose tag is implied by which member is filled.  Examples: `Projector3<T>` (dense ⟨ab|c⟩ / PW columns + kernel / apply closures);
    the fit-coefficient record (`rvec_t` or `ΔG_Map`, so `Vee_Hartree` sits on `MatrixForward`/`MatrixAdjoint`); `BasisSet::Overlap` for
    a sparse PW basis (dense / diagonal / identity); `BlockedMatrix`'s real and complex maps.  The rules that keep OOD intact:
    - **Two levels of client** (user, 2026-11-08).  The record's OWN clients are the implementations paired with it, the ones that
      produce or consume one realization (for `FitCoefficients`, the `FunctionFitter` derived classes and their samplers).  They read
      it through a typed accessor (`Vector()`, `GMap()`) that THROWS on a mismatch: they get the answer they need, or else.  Every
      client above them (the SCF, the mixers, a Hamiltonian term) asks through dispatching functions (`Contract`, `ContractAdjoint`,
      `Tr`, `Solve`, `+=`, `Dot`) and never reads a member or tests which one is filled.  Such a client branching on the realization
      is a defect.  A grep for the typed accessors lists exactly the realization-aware code.
    - **A mismatch THROWS**: a dispatcher asked for something its populated realization cannot give throws (an assert is dead in Release).
      A client that needs a dense matrix asks for one and gets it BUILT; identity costs nothing.
    - **Not the alternatives**: inheritance plus a cast to a concrete realization (breaks the cast rule above); `std::variant` with a
      `std::visit` in every client (spreads the dispatch to every client); one `GetDenseX` / `GetDiagonalX` per realization on a hub face;
      a flag handed to clients.
    - Name the record for what it IS, not its first realization (`Projector3` is a 3-, 2- or 1-index object: a misnomer to fix).
- **Structure and scalar type are ORTHOGONAL** (user, 2026-12-14): "solids are *mostly* dcmplx for H,D,W etc. and molecules and atoms are *mostly* real but I think we should not
    be relying on this in the code design.  Sometimes solids can be real, and sometimes molecules and atoms can be dcmplx. So we should code as if structure and {double,dcmplx} are
    orthogonal concepts."  A solid has real blocks at Γ and the TRIM points; a molecule needs complex orbitals under a B field or spin-orbit, and can have a complex lowest fixed point
    under a real H (a real→complex instability).  So no library path assumes solid ⇒ `dcmplx` or molecule/atom ⇒ `double`; the scalar is chosen per block by the POLICY layer and reported
    (OpenWork §2, the scalar-type row).
- **Name a capability query for what the CLIENT consumes, not for the CAUSE**: `IsVirialValid()`, not
    `IsPseudopotential()`.  Write down what the caller will DO with the answer; if the name does not match
    that sentence it is naming the implementation.  (Bit three times: "Becke", "SiteAdaptedBecke", the ERI4
    face.)  Corollary: when an item offers two fixes, first check it named the right DEFECT; and when a
    cache needs an awkward key, suspect the LOOP, not the key.
- **Keep a RIGOROUS formula and its EMPIRICAL correction apart in code. Never fold the constants together** (user,
    2026-11-03).  The failure to avoid: the math says 2ε, a measurement says /10, and the code writes ε/5.  Nobody can
    then tell theory from fudge, and a future session burns days of long runs untangling it.
    - Write the bound as its own function, with its derivation in the comment.
    - Make the correction a separate NAMED calibration, with its measurement record at its declaration, exposed as an
      expert knob.  It may be a factor (η = delivered/bound), an offset, a shape, or a fit.
    - Combine the two in ONE visible place, whatever form the combination takes, and have the run report print the
      rigorous value, the correction, and the result.
    - `GridAccuracy::Rigorous` / `Calibrated` (`GPWTolerances.C`) is the model.
    - A literal fudge inside a bound is a defect to flag.
    - Calibrate an empirical η on REAL runs, never on a synthetic series alone: a smooth test series cancels more than an SCF's field does (sampler η 1/30 → 1/4, 2026-11-04).
- **THE RUN REPORT — every run records itself as JSON; read `src/Common/Reporting.C` (`import qchem.Reporting`,
    namespace `qchem::report`) before printing anything or reading results out of a run** (user, 2026-11-02).
    The report IS json: no per-section C++ structs, no per-section renderers (the console renderer infers
    layout from the json shape).  `report::Begin(id)` / `End()` bracket one run, and nested runs are fine.
    Clients read `report::CurrentRunReport()` (live, during the run, e.g. from an observer row callback) or
    `report::GlobalReport()` (after `End()` has filed it).  A GUI/binding must READ the report, never rebuild
    the same facts.
  - **How code writes to it: the CALLER SETS THE CONTEXT, THE CALLEE WRITES ONE LEVEL IN.**  A caller opens
    an RAII scope naming itself (`report::Section` at top level, `report::Row` for an array entry, a nested
    object scope inside those) just before it calls in.  The called code, however many layers down, writes
    cursor-relative `report::Set(key, value)` and never chooses a section path, key or ID.
  - **Each piece of code adds its own information as it runs.**  It is never "class A tells class B to
    `EmitReport()`", and never a facade collecting facts after the fact.
  - **WHY: the console report is then an accurate trace of the run SEQUENCE.  Unexpected nesting shows a
    peculiar run sequence at once.**  The first catch: Calculation built the Hamiltonian inside its `basis`
    scope, which root-anchored calls had hidden.
  - Root-anchored `report::EmitAt` / `EmitSection` are RETIRED: both are gone from `qchem.Reporting` (the last caller,
    `valgen`, moved to scopes 2026-12-16, lane G ff08ca4a8); do not bring a root-anchored writer back.  When a report nests oddly, fix the run sequence, never the path.

## Style

- Avoid
    ```
    for (...) {
        ...
    }
    ```
    Prefer one line, or
    ```
    for (...)
    {
        ...
    }
    ```
- Liberal use of asserts is encouraged — you know the reasons. And if you ever have to fire up the debugger,
    consider that this is usually an indication that there is a missing assert somewhere!
    **But an assert guards INTERNAL invariants only** (user, 2026-10-31): anything a user can reach -- a deck key, a
    facade option, a combination of them -- is refused with an Outcome (or a throw for a broken invariant no caller can
    act on), never an assert.  Every sweep build (Release, and the lanes' Dev trees) defines `NDEBUG`, so an assert is
    DEAD there: a user-reachable choice guarded only by an assert becomes a SILENT SUBSTITUTION in Release.  Earned by
    `VxcProductSpace` (2026-10-31): PW fit × Becke mesh was an assert, so Release quietly sampled on the raster instead.
    Asserts are live only in a Debug tree or a `-DQCHEM_RELCHECKED=ON` Release tree (asserts + Blaze bounds checks).
- **Name a compound boolean** (user, 2026-11-24, on `dft || !opts.pp->empty()` copied six times in MoleculeSetup.C, which misled a reader): "Bool combos should get a name: bool SomeLongNameThatSelfDocumentsExactlyWhatThisMeans = dft || !opts.pp->empty(); //No comment necessary!"
- Avoid the preprocessor as much as possible. An example of good use is getting info from the compile command
    line (`-DXXX`); as far as I know c++ does not have a modern way of doing this.

## Documentation

- I intend to document this project with Doxygen (if you think a different tool is better, let me know). If you
    can document interfaces as you go, that should result in better docs, since you have full context while
    writing the code.

**Reprints** of papers a lane needs live in `~/Code/reprints/<topic>/` (e.g. `AutoAux`), outside the repo (copyrighted): cite the path, never copy a PDF into the repo.

## Oracle codes — all five are BUILT and ready in `~/Code`

Not just CP2K.  ABINIT, VASP and Quantum Espresso are built here too, with their own confirmation suites,
so a second opinion on a number is available without a build first.  **Verified present 2026-09-09** (paths
checked, not remembered — a path that names a tree rots silently, see the branch-rot warning above):

| code | binary | notes |
|---|---|---|
| **CP2K** | `/usr/bin/cp2k.psmp` (`/usr/bin/cp2k` symlinks to it) | the primary oracle; decks in `IntegrationTests/CP2K/`, results in `doc/Records/CP2Kresults.md`, build + recipe in `doc/Records/CP2KBuild.md` |
| **ABINIT** | `~/Code/abinit/build/src/98_main/abinit` | test suite in `~/Code/abinit/tests` |
| **Quantum Espresso** | `~/Code/q-e/PW/src/pw.x` | test suite in `~/Code/q-e/test-suite` |
| **VASP** | `~/Code/vasp.6.3.0/vasp.6.3.0/bin/vasp_std` | licensed — do not redistribute inputs/outputs |
| **OpenMolcas** (added 2026-12-26, molecules only) | `python3 ~/Code/OpenMolcas-build/pymolcas job.input` with `MOLCAS=~/Code/OpenMolcas-build` and `MOLCAS_WORKDIR` set | the reference for GENERATED Coulomb fit sets (GATEWAY `RICD`, `acCD basis` / `aCD basis`, `CDTH`; the set is written to `<job>.RICDLib` in the work dir) and all-electron molecules; no solids, no GTH. SERIAL build, so no `mpirun`; source `~/Code/OpenMolcas` 2a67300, our libxc 7.0.0, ILP64 reference LAPACK. Water examples: `~/Code/openmolcas-runs/H2O` |

⛔ **ALL BUT OPENMOLCAS ARE MPI BUILDS: NEVER RUN ONE DIRECTLY — IT HANGS.**  `./pw.x`, `./abinit`, `cp2k.psmp` invoked
as a bare executable will sit there forever (the OpenMPI singleton-init hang on this box).  **Always
`mpirun`**, even for one rank; ABINIT additionally needs `--force-mpirun`:
```
mpirun -np 1 cp2k.psmp -i deck.inp        # -np 1 keeps it comparable to the banked serial timings
```
*(Re-confirmed the hard way 2026-09-09: a bare `pw.x --version` hung and had to be killed.  It costs a
two-minute timeout every time somebody forgets, so it is written here rather than only in session memory.)*

⚠ **AND AN ORACLE IS ONLY AS GOOD AS ITS SETTINGS.**  CP2K's own `EPS_PGF_ORB` default once produced a
3.5 Ha "oracle" that was retracted (`doc/OldPlans/GPWPlan.md`); on ill-conditioned bases always re-run tight-eps and
converge the real density before quoting a number.  Copy the run command from `doc/Benchmark.md` §5a rather
than reconstructing it.  **QE's XC grid too** (2026-10-26): pw.x evaluates E_xc on its minimal FFT grid, and on β-MnO₂ (40 Ry) the
default 36×36×24 is 107 μHa off the grid-converged 72³ value -- state `nr1..3` at a converged grid before quoting a μHa comparison.

- **Run data has ONE home** (D-RUNDATA): `~/Code/<app>-runs/<Material>/<name>.<ext>` with `<app>` = cp2k | qe | abinit | qchem6, saved SCF states in `<Material>/states/`.  A batch job script gets its directory from `scripts/rundir <app> <Material>` (template: `scripts/queue_job_template.sh`) instead of a `batch/work/<job>` dir, so results never need graduating; give files a self-describing prefix (several jobs share a Material dir); QE `tmp/` and wavefunction dumps are scratch.  `scripts/rundir --audit` lists strays, un-graduated batch work and big scratch -- run it after a batch.
- **Source builds are the DEFAULT for every comparison code** (user, 2026-09-06: *"we always want to look
    into the source any way … with our own build we can possibly get better control and profiling"*) — apt
    availability does not decide candidates.  Toolchain present: `gfortran`, `mpif90` (OpenMPI), and
    **flang-21 at `/opt/LLVM-21.1.6-Linux-X64/bin`**.  Build with `-g -fno-omit-frame-pointer` so `perf`
    can read it — that is half the point.
- **Measure first, and expect the answer to be work that should not have been happening.**  Phase 1 of
    `doc/Records/ParallelAndOraclePlan.md` went 3.08× → 4.44× on 12 threads without a single threading change: a fold
    index that scanned clustered buckets, a Hamiltonian built twice, a star-average applied twice.
    Three traps that each cost a wrong conclusion once: **the ledger measures WALL, `perf` measures CYCLES**
    (a threaded 50%-of-cycles loop reads as a small wall bucket; a serial 15% one as half the run);
    **CPU time counts OpenMP busy-wait spinning as work** (a 294 s serial build billed ~590 s threaded) —
    where qchem threads and the oracle does not, SERIAL is the honest comparison; and **read gather
    MISSES, not closure calls** — a cost estimate off call counts is wrong whenever a memo sits underneath.
    Measure the suspect ALONE before believing a difference of two whole-run timings.

## Docs

- **`doc/` has THREE levels, and the folder IS the tier (user, 2026-09-16):** the eight files at the top of
    `doc/` are the whole live picture — `README.md` (the index), `OpenWork.md` + `OOD-SOLID-Cleanup.md` + `CleanCode.md` (the
    queues), `Pins.md`, `Benchmark.md` (the instrument), and three deliberately-deferred plans
    (`ModuleToolchainPlan.md`, `LatticeGasPlan.md`, `BatteryMaterialsRoadmap.md`).  **`doc/Records/`** holds
    the RECORDS still cited by open work (the histories, the CP2K build/results, the OT/SCF-strategy
    design, the GPW/MnO/symmetry campaign records).  **`doc/OldPlans/`** is RETIRED.  ⚠ Source comments
    cite the old flat paths (`doc/GPWPlan.md`, `doc/SymmetryUpgradePlan.md`, …): resolve one with
    `ls doc/*/<File>.md`; they were deliberately not rewritten (a comment-only sweep of module interface
    units forces a rebuild).  A new plan is born at the top of `doc/` ONLY while it is being executed.
- **Three files, three questions (ruled 2026-09-16):** `CLAUDE.md` = *how do I work here* (this file:
    conventions, build/test/box, tool paths, the doc system).  `doc/Pins.md` = *what must the code obey*
    (physics, numerics AND design invariants, one paragraph each, earned by a wrong number).  A **RECORD** in
    `doc/` = *why is it this way* (evidence, rejected alternatives, execution logs) — cited, never a queue,
    and **it holds NO open work**: a residual backlog goes to `doc/OpenWork.md`, a durable ruling to
    `Pins.md`, a convention here.  **LIVE** is only the queues (`OpenWork.md`, `OOD-SOLID-Cleanup.md`, `CleanCode.md`), the
    instruments (`Benchmark.md`, CP2K) and a plan under active execution.
- `doc/OpenWork.md` is THE tracker (v4, 2026-10-01; ~100 lines is a TARGET — **never let it stop you logging a defect**, user 2026-10-22: add the row; going past ~100 is the user's SIGNAL to start a session that WORKS rows off, not a cue to condense): **§1 NEXT** (DFT+U pointer),
    **§2 MAJOR FEATURES**, **§3 ACCURACY/OPEN DEFECTS**, **§4 PERFORMANCE** summary (levers: `doc/Benchmark.md` §10).  Every row
    names its next concrete action and the ONE record to read; the argument lives in the record
    (`OpenWork_History4.md` = v2, `OpenWork_History5.md` = v3, verbatim).  A ⛔ that is durable is a pin, one
    in the weeds stays in the history — neither stays in the tracker.
- **`doc/Pins.md` holds the durable physics/numerics invariants** — rulings, not preferences (each is there
    because violating it produced a wrong number at least once).  Pin 1: **"THERE IS NO CUT in r space,
    Gibbs ringing is like a wrecking ball"**.  Cite them as `doc/Pins.md pin N`.
- ⚠ **A plan file that names a WORKSPACE or a BRANCH rots silently.**  Three plans retired on 2026-09-08
    described a tree or branch that no longer existed.  Check `ls ~/Code` and `git branch -a` before
    believing one, and write "landed on main as X" in preference to "in progress on branch Y".
- **A ✅ verdict goes to the matching history file the day it is written** (`doc/Records/OpenWork_History*.md`,
    `doc/Records/CleanupHistory.md`).  A closed item left in a live tracker is indistinguishable from open work — that
    is what made both trackers unreadable by 2026-09-08.  Move the full text, leave a one-line stub, and
    keep any surviving REMAINDER behind in the live file.

## Heads-up

- FYI: I am constantly editing TODO, CLAUDE.md, and NOTES as you work. Just so you're not surprised when you
    do a `git status`.
- I really don't like those "Suggested task" boxes. I don't understand what 2/3 of the options means (We don't want to make another huge code tree).  Just add a line item to  doc/OpenWork.md.  Then we can priotize and sequence with a collection of other pending tasks.
