# Shared dependencies across worktrees — DESIGN NOTE (for review, no code yet)

OpenWork §4 row "Dependencies are vendored per worktree".  Lane G, 2026-11-10.  Status: **RULED 2026-11-10** (§5 below);
lane G executes steps 1-3 of §3, one READY per gate.
The user: *"Each time we add repo tree we should upgrade the priority of the submodule sharing work item"* … *"no huge rush."*

## 1. What is duplicated today (measured 2026-11-10)

| item | per tree | trees | note |
|---|---|---|---|
| `submodules/` sources (8 submodules) | 620 MB (libxc 291, blaze 174, libcint 127, json 20, …) | 9 worktrees + their `.git/modules` | every tree pins the SAME eight commits (`git submodule status`, all trees identical) |
| libxc + libcint BUILT (`add_subdirectory`) | ~51 MB per build tree (`build/*/submodules`) | ~15 build trees (Release, RelChecked, Dev, TSan) | rebuilt in every tree and every flavour |
| nanobind (pybind only, `FetchContent` v2.4.0) | 11 MB | lane-g only | already FetchContent |
| Enzyme | — | one, `~/Code/Enzyme/build` | RULED toolchain (2026-11-08), not a source dependency |

Disk: 45 % of 468 GB used.  The cost that grows is not the bytes but the REBUILDS: a fresh tree, or a fresh flavour, recompiles
libxc (≈ the longest single C target) before the first test can run.

## 2. Proposal

**(1) One shared install prefix per (dependency pin, compiler, flags)**, outside every tree:

```
~/Code/deps/<compiler-id>/<dep>-<pin>/        e.g. ~/Code/deps/clang-21.1.6/libxc-d00e5d0e2/{include,lib,lib/cmake/Libxc}
```

* Each dependency is built ONCE per key and installed (`cmake --install`), never edited in place.
* The root `CMakeLists.txt` asks `find_package(Libxc <pin> CONFIG)` / `find_package(cint …)` / `find_package(blaze …)` /
  `nlohmann_json` / `GTest` with `CMAKE_PREFIX_PATH` (or `<Dep>_ROOT`) pointing at the prefix -- a configure-time choice, not
  an environment variable the library reads (the library itself reads none).
* **Outsider fallback, at the SAME pins:** when `find_package` misses, `FetchContent_Declare(… GIT_TAG <pin>)` +
  `FetchContent_MakeAvailable` builds it in-tree exactly as the submodules do now.  So a fresh clone still builds with no
  prefix, and the pin lives in ONE place (a `cmake/Dependencies.cmake` table: name, repo, tag, options), which both paths read.
* The submodules are then RETIRED (the FetchContent table replaces `.gitmodules`); a tree no longer carries 620 MB.
* A small script (`scripts/deps-install`) builds a missing key into the prefix; a key is immutable (a new pin is a new
  directory), so trees on different pins coexist and no tree can break another by rebuilding.

**(2) The user's forks (blaze, libxc): the patch flow.**  Both are forks on GitHub (JanReimers/blaze, JanReimers/libxc); the
pins are commits ON THE FORKS (blaze 7478a70b9, libxc d00e5d0e2 -- the libxc one carries the "write xc.h only when its content
changes" CMake patch, also kept as `~/Code/libxc.patch`).  The flow stays: change the fork, commit, push, bump the pin in the
table; the prefix gains a new key; trees pick it up when they bump.  Nothing patches a dependency inside a tree any more
(today `submodules/libxc` shows "modified content" in some trees -- exactly the drift this removes).  Blaze is header-only
here (only its CMake module is used), so its "install" is its headers + `Blaze_Import` module at the pin.

**(3) NATIVE flags across trees -- and THE PREFIX INVARIANT.**  Every tree's Release is `QCHEM_ARCH_EXPERIMENT=NATIVE` (`-O3 -march=native`, 15 of 15
cache entries), but the root CMake applies that codegen to the C++ TUs ONLY: the C and Fortran TUs (libxc, libcint) keep plain
`-O3` (root `CMakeLists.txt`, the NATIVE comment).  So the C dependencies are flag-independent of the tree's arch choice and a
key needs only (compiler, build type, PIC).  **INVARIANT (ruled 2026-11-10): a prefix key is PORTABLE plain `-O3`, never
`-march=native`; `scripts/deps-install` REFUSES a native (or any `-march`/`-mtune`) flag.**  That is what lets one prefix serve
every tree on a machine AND another machine over NFS.  Two cautions to keep in the key: (a) RelChecked / TSan / Debug trees -- TSan
needs an instrumented libxc only if libxc's own threads matter (they do not: libxc is called from our threads), so the Release
prefix serves them; ASan/MSan would need their own key; (b) janr1 (the second machine, no FMA) may NFS-mount janr2's
`~/Code/deps/` (the user: *"janr1 is idle for this work, but if we use it for anything we can NFS mount janr2 ~/Code/deps/"*) --
safe ONLY because of the invariant above: a native key would carry janr2's instruction set (FMA) to a CPU without it.

**(4) C++ module BMIs are never shared.**  `qchem.Blaze`, `qchem.Math` and every project module compile their BMIs per tree
and per flag set (a BMI encodes the exact flags: `-march=native` once broke `qchem.Math.pcm`, root CMake comment).  Nothing
in the prefix is a BMI: blaze and json are consumed as HEADERS through the tree's own module wrappers, so the wrappers keep
building per tree and the prefix holds only headers and C libraries.  (If a dependency ever ships C++ modules, it gets built
per tree, not installed.)

**(5) Outsiders and CI: an image.**  A container image (or devcontainer) = the toolchain (LLVM 21.1.6 + flang, libomp from
apt, Enzyme built against that LLVM, the lld libxml2 shim) + the prefix for that compiler, so a CI job or a new contributor
configures with `CMAKE_PREFIX_PATH` already set.  **Spack** is the HPC-native alternative (it models exactly the
(pin, compiler, flags) key as a spec hash); worth it if the code is ever installed on a cluster, heavier than an image for the
desktop.  Recommendation: the FetchContent table first (it is useful alone and costs nothing to outsiders), the shared prefix
second, the image third; Spack only on a cluster request.

## 2b. As built (step 2, lane G 2026-11-10)

* INTEGRITY IS THE COMMIT HASH (controller, 2026-11-10): both paths fetch by git at the full 40-character SHA and check the
  checkout against it.  No archive hash is pinned: a GitHub archive is not byte-stable over time (its compression changed in Jan
  2023 and broke archive checksums across the ecosystem).  Measured: the git checkouts equal the archives except libxc's six
  export-ignored CI / dot files, and the libraries built from them are identical (libxc disassembly 326/326, libcint.a byte for
  byte).  The cost lands on the FALLBACK only: a tree with no prefix clones full histories (2.1 GB of _deps, against 0.8 GB
  from archives) -- the prefix exists so that no tree here takes that path.
* `~/Code/deps/src/<name>-<commit>/` -- every pin's SOURCE (git-fetched at the SHA, verified, `.git` removed, read-only).  A tree uses it in
  place of a download (FetchContent's own `FETCHCONTENT_SOURCE_DIR_<NAME>`).
* `~/Code/deps/<compiler>/<name>-<commit>-release/build/` -- libxc and libcint BUILT once, read-only, with a `KEY` file stating
  pin, compiler and flags.  It is a build TREE, not an install: the project consumes libxc's build layout (`#include <src/xc.h>`,
  four lane-S files) and libcint's generated `include/cint.h`, so the build tree is what an install would have had to re-create.
  The project links them as imported targets of the same names (`xc` shared, `cint` static PIC).
* ONE flavor, `release` (`-O3 -DNDEBUG`), for every tree: RelChecked changes only the C++ flags, exactly as the in-tree build did.
* googletest stays a prefix SOURCE only: it is C++, so it compiles with each tree's own NATIVE flags (never a prefix library).
* Measured: the prefix's libcint objects are byte-identical to the in-tree ones (26/26); libxc's differ only in one embedded
  `__FILE__` path string (the source location), with identical disassembly (checked on every differing object compared).
* Filling the prefix: about 85 s, 671 MB (sources 8 pins + the two C builds).
* `.vscode/c_cpp_properties.json` (the user's IntelliSense) reads blaze from the prefix
  (`${env:HOME}/Code/deps/src/blaze-<commit>`, to bump with the pin); `settings.json`'s submodule exclusions go in step 3.

## 2c. simple-dftd3, the first Fortran pin (lane G 2026-12-02)

OpenWork §2 D3 row, user ruling 2026-12-02: *"Yes we should try both.  I suggest we start by linking simple-dftd3 and then decide
about re-implementing ourselves later."*

* THREE pins: `s-dftd3` v1.7.0 (dftd3/simple-dftd3 84cb7cdd), its library dependency `mctc-lib` v0.7.0 (grimme-lab, aec7f40c) and,
  for its CLI only, `toml-f` v0.5.1 (51a26158) -- the revisions its own `subprojects/*.wrap` name.  `mstore` (its test data) and
  `jonquil` / json-fortran (mctc-lib's optional JSON reader) are not needed: tests off, `WITH_JSON` off.
* LICENCES: simple-dftd3 **LGPL-3.0-or-later** (COPYING.LESSER; fpm.toml).  mctc-lib Apache-2.0, toml-f Apache-2.0 OR MIT.  We link the
  unmodified SHARED library, so the LGPL asks only that a user can swap in another build of it (dynamic linking does that).
* PREFIX ONLY: the project enables no Fortran, so configure never fetches or builds these; `scripts/deps-install` builds
  `~/Code/deps/<fortran compiler>/s-dftd3-<commit>-mctc-lib-<12>-toml-f-<12>-release/build/` (gfortran 15.2 by default, `--fc` for
  another; `-O3`, no native flags).  The key names the commits of the two pins its build reads, so bumping either is a new key.
  Its build sees only the prefix sources (`FETCHCONTENT_SOURCE_DIR_*`, downloads disconnected).  Shared libraries with
  `$ORIGIN`-relative runpaths (the key is built in `.partial` and renamed).
* OPENMP OFF: gfortran's runtime is libgomp, the C++ runs on LLVM's libomp, and two OpenMP runtimes in one process are not supported.
  The two-body sum is milliseconds; the ATM three-body sum ~0.5 s on a 3-atom cell, serial.  A threaded D3 would need a flang build
  linked to libomp: measure first.
* OPTIONAL (user 2026-12-02: *"if it easy to make it optional then we ca do that.  If it gets very complicated just make it
  required."*; it was easy, nothing in `src` calls it yet).  ABSENT: `QCHEM_DFTD3_FOUND` OFF, a status line says D3 is off and how to
  turn it on, `Dftd3Smoke` is not built.  The D3 term (lane A) must then be REFUSED by name with an Outcome, never skipped, from ONE
  place: a small module whose implementation TU CMake picks by `QCHEM_DFTD3_FOUND` (no `#ifdef` in library code).  PRESENT: configure
  runs a smoke (`cmake/Dftd3Smoke.cpp`: version = the pin's, a PBE D3(BJ) energy) and STOPS if a library that is there fails it.  The ctest `Dftd3Smoke.CApiMatchesItsCLIAndItsDerivatives` checks the C API against the library's own CLI
  (bit-identical on CoO₂ O1, with and without ATM) and the gradient and virial against central differences of the energy (1e-12 Ha/bohr,
  2e-11 Ha), which pins the conventions lane A's term relies on: bohr / hartree, lattice vectors as rows, gradient = dE/dR, virial =
  dE/dε (not divided by the volume).
* janr1 reads this prefix over NFS: it needs `libgfortran5` installed to load the library (else its configure smoke stops).

## 3. What changes, and the order

1. `cmake/Dependencies.cmake`: the pin table + `find_package`-else-`FetchContent` per dependency.  Root CMake includes it in
   place of the four `add_subdirectory(submodules/…)` / `CMAKE_MODULE_PATH` lines.  Gate: a fresh tree with NO prefix builds and
   sweeps identically (0 anchors moved) -- the outsider path.
2. `scripts/deps-install <compiler>`: build + install every pin into the prefix.  Gate: a tree configured against the prefix
   sweeps identically, and its first build skips libxc/libcint entirely.
3. Retire the submodules (`.gitmodules`, `submodules/`) once every tree has moved; the lanes move at their next main merge.  **Done 2026-12-01 (lane G, branch lane-g-deps3):** `.gitmodules`, the 8 gitlinks and the IDE / ignore entries removed; every active tree (lanes A, B, S, H, main, nightly) already configured against the prefix with no `submodules/` reference in its build.
4. The image (separate, later).

## 4. Open questions -- all ruled (§5)

## 5. Rulings (2026-11-10, the user via the controller)

1. **The prefix is `~/Code/deps/`.**  janr1 NFS-mounts janr2's when it is used at all; hence the §2(3) invariant (portable `-O3`,
   never native; `deps-install` refuses a native flag).
2. **googletest is a FetchContent PIN, not the distro's `libgtest-dev`** (the controller, the user leaving it to him): test
   discovery has already broken once on a googletest/CMake behaviour change (the Γ double-encoding: 48 tests silently skipped for
   five days, CLAUDE.md), and an apt upgrade bumping googletest out of our control is exactly that risk; it is small and quick to
   build.  **BLAS / LAPACK stay from the distro** (a stable ABI, no test-discovery coupling).
3. **Retire the submodules in ONE landing** (step 3).  The FetchContent fallback keeps unmerged lane trees building.
4. **Order:** step 1 (the pin table; a FRESH tree with no prefix sweeps 0 moved) → step 2 (`deps-install`; a tree on the prefix
   sweeps identically) → step 3 (retire).  Each is its own READY.
