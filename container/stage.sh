#!/bin/bash
# stage.sh -- fill ctx/ (the podman build context for ctx/Dockerfile) from this box's pinned toolchain, then build the image.
#   container/stage.sh            stage + build localhost/qchem-toolchain:llvm23.1.4-enzyme-cdd0d1c2
# A real copy (~2.2 GB: the kernel refuses hard links to root-owned /opt files), so the staged trees are removed after the build.
# The context is staged OUTSIDE the repo, in $QCHEM_CONTAINER_CTX (default ~/Code/qchem6-runs/container/ctx, the run-data home):
# the Dockerfile and LICENSES.txt are copied there from this directory.
# Lane G, 2026-11-27.  The pins: LLVM 23.1.4 (/opt), Enzyme cdd0d1c2 (~/Code/Enzyme-cdd0d1c2, build-llvm23), the shared deps
# prefix (~/Code/deps: every pin's source, libxc/libcint built portable -O3 by clang-23.1.4), spglib 2.8.0 (~/Code/spglib-2.8.0/install).  Bump a pin: change it here and
# in the Dockerfile, restage, rebuild, rerun container/selftest.sh.
set -euo pipefail
C=$(cd "$(dirname "$0")" && pwd); X=${QCHEM_CONTAINER_CTX:-$HOME/Code/qchem6-runs/container/ctx}
mkdir -p "$X"; cp "$C/Dockerfile" "$C/LICENSES.txt" "$X/"
L=/opt/LLVM-23.1.4-Linux-X64; E=$HOME/Code/Enzyme-cdd0d1c2; ENZ_PIN=cdd0d1c207c2d438e00b9307f981b6594a3cfbdc
chmod -R u+w "$X/deps" 2>/dev/null || true; rm -rf "$X/llvm" "$X/enzyme" "$X/deps" "$X/spglib"
# LLVM: only what a qchem build and run use (12 GB -> 1.5 GB): compilers, linker, scan-deps, binutils stand-ins, libc++/libomp/
# compiler-rt, headers, libc++'s module sources (import std).
mkdir -p "$X/llvm/bin" "$X/llvm/lib" "$X/llvm/share"
for f in clang-23 clang clang++ clang-cpp clang-scan-deps flang-23 flang flang-new lld ld.lld llvm-ar llvm-ranlib llvm-nm \
         llvm-symbolizer llvm-addr2line llvm-objcopy llvm-strip; do cp -a "$L/bin/$f" "$X/llvm/bin/"; done
cp -a "$L/lib/clang" "$L/lib/x86_64-unknown-linux-gnu" "$X/llvm/lib/"
cp -a "$L/include" "$X/llvm/"
cp -a "$L/share/libc++" "$X/llvm/share/"
# Enzyme: the checkout + its build-llvm23 plugin, with a fresh standalone depth-1 repo at the pin in place of its .git (configure
# checks the pin with `git merge-base --is-ancestor`).  The checkout was a WORKTREE of ~/Code/Enzyme until 2026-11-27 (a .git FILE
# pointing outside -- useless in the image) and is a standalone clone since; fetching the pin FROM the checkout serves either kind.
cp -a "$E" "$X/enzyme"; rm -rf "$X/enzyme/.git" "$X/enzyme/.git-broken-worktree-link"
git -C "$X/enzyme" init -q
git -C "$X/enzyme" -c protocol.file.allow=always fetch -q --depth 1 "file://$E" $ENZ_PIN
git -C "$X/enzyme" update-ref HEAD $ENZ_PIN; git -C "$X/enzyme" reset -q
test -z "$(git -C "$X/enzyme" status --porcelain --untracked-files=no)"
# The image is PUBLIC (ghcr.io, user 2026-11-28): the reflogs record the local committer's name and email, so they go; the
# old `build/` is an LLVM-21 plugin nothing here loads (the Dockerfile names build-llvm23).
rm -rf "$X/enzyme/.git/logs" "$X/enzyme/build"
! grep -rIqE '@[a-z0-9.-]+\.(com|org|net)>' "$X/enzyme/.git" || { echo "stage.sh: an e-mail address is still in the Enzyme .git"; exit 1; }
# The deps prefix: the clang-23.1.4 builds, the gfortran build of simple-dftd3 (the OPTIONAL D3 dispersion library, added 2026-12-03:
# without it the short tier skips the Dispersion gates and a D3 deck is refused) + the CURRENT pins' sources, read from qchem6 MAIN's
# cmake/Dependencies.cmake (a source not named there is skipped).  Pin names may hold '-' (s-dftd3, mctc-lib, toml-f): the old
# [A-Za-z]+ pattern skipped those three silently.
mkdir -p "$X/deps/src"; cp -a "$HOME/Code/deps/clang-23.1.4" "$X/deps/"
D3=$(ls -d "$HOME"/Code/deps/gfortran-*/s-dftd3-*-release/build) || { echo "stage.sh: no simple-dftd3 build in ~/Code/deps (scripts/deps-install)"; exit 1; }
[ "$(echo "$D3" | wc -l)" = 1 ] || { echo "stage.sh: more than one simple-dftd3 build: $D3"; exit 1; }
mkdir -p "$X/deps/$(basename "$(dirname "$(dirname "$D3")")")"; cp -a "$(dirname "$D3")" "$X/deps/$(basename "$(dirname "$(dirname "$D3")")")/"
PINS=$(git -C "$HOME/Code/qchem6" show main:cmake/Dependencies.cmake | grep -oP '"\K[A-Za-z][A-Za-z0-9-]*\|[^|]+\|[0-9a-f]{40}' | awk -F'|' '{print $1"-"$3}')
for p in $PINS; do cp -a "$HOME/Code/deps/src/$p" "$X/deps/src/"; done
for p in s-dftd3 mctc-lib toml-f; do ls -d "$X/deps/src/$p"-* >/dev/null || { echo "stage.sh: the $p source was not staged"; exit 1; }; done
# spglib (REQUIRED since 2026-12-11, doc/Records/SpglibBuild.md): the install prefix at the root CMakeLists' QCHEM_SPGLIB_PIN, plus its
# licence.  The image names it with -DQCHEM_SPGLIB_ROOT (Dockerfile).
SPG_PIN=$(grep -oP 'set\(QCHEM_SPGLIB_PIN "?\K[0-9.]+' "$C/../CMakeLists.txt"); SPG=$HOME/Code/spglib-$SPG_PIN
[ "$SPG_PIN" = 2.8.0 ] || { echo "stage.sh: QCHEM_SPGLIB_PIN is $SPG_PIN: move the Dockerfile's /opt/spglib-<pin> with it"; exit 1; }
mkdir -p "$X/spglib"; cp -a "$SPG/install/." "$X/spglib/"; cp "$SPG/src/COPYING" "$X/spglib/COPYING"
podman build --format oci -t localhost/qchem-toolchain:llvm23.1.4-enzyme-cdd0d1c2 "$X"
chmod -R u+w "$X/deps" 2>/dev/null || true; rm -rf "$X/llvm" "$X/enzyme" "$X/deps" "$X/spglib"
podman image prune -f
podman images localhost/qchem-toolchain
