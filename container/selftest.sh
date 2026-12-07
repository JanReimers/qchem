#!/bin/bash
# selftest.sh -- build (and optionally test) one qchem commit inside a container, from a fresh clone, on THIS box.
#   container/selftest.sh [--image IMG] [--rev COMMIT] [--tier none|short] [--mem 6g] [--out DIR] [--ro HOSTDIR ...]
#                         [-- EXTRA CMAKE ARGS]
# --ro HOSTDIR (repeatable) bind-mounts a host directory read-only at the SAME path (a stock image takes its compiler this way).
# Defaults: the toolchain image (container/stage.sh), the current HEAD, --tier short, --mem 6g, --out a new directory under
# ~/Code/qchem6-runs/container/selftest-<date>.
# The clone comes from this checkout's COMMON git dir, mounted read-only (a worktree's .git is a file pointing outside, so a
# worktree itself cannot be mounted), so any local commit works, pushed or not.
# Inside: `cmake -S . -B build/Release $QCHEM_CMAKE_ARGS EXTRA`, `ninja -j4 allTests`, then for --tier short `ctest -j4 -LE long`.
# Results in --out: configure.log, build.log, ctest.txt, LastTest.short.log, timings.txt.
# Lessons kept from the first runs (lane G, 2026-11-27):
#   - memsafe does NOT cap a rootless podman container (it lives in its own libpod scope): podman's own --memory/--memory-swap
#     cap it, swap equal to memory (a run with --memory-swap=-1 swapped 27 GB and was OOM-killed).
#   - The image sets LANG=C.UTF-8: the console tables size columns by the locale's character width (SCFTrace goldens).
# A STOCK image (no toolchain baked in) works the same way with --image and the compiler stated as an EXTRA cmake arg;
# QCHEM_CMAKE_ARGS is then empty unless the image sets it.
set -euo pipefail
C=$(cd "$(dirname "$0")" && pwd)
IMG=localhost/qchem-toolchain:llvm23.1.4-enzyme-cdd0d1c2; REV=HEAD; TIER=short; MEM=6g
OUT=$HOME/Code/qchem6-runs/container/selftest-$(date +%Y%m%d-%H%M%S); EXTRA=(); MOUNTS=()
while [ $# -gt 0 ]; do
    case $1 in
        --image) IMG=$2; shift 2;;
        --rev)   REV=$2; shift 2;;
        --tier)  TIER=$2; shift 2;;
        --mem)   MEM=$2; shift 2;;
        --out)   OUT=$2; shift 2;;
        --ro)    MOUNTS+=(-v "$2:$2:ro"); shift 2;;
        --)      shift; EXTRA=("$@"); break;;
        *) echo "selftest.sh: unknown argument $1"; exit 2;;
    esac
done
case $TIER in none|short) ;; *) echo "selftest.sh: --tier is none or short"; exit 2;; esac
GITDIR=$(cd "$C" && git rev-parse --path-format=absolute --git-common-dir)
SHA=$(git -C "$C" rev-parse "$REV")
mkdir -p "$OUT"
echo "selftest: $IMG, commit $SHA, tier $TIER, memory $MEM, results in $OUT"
podman run --rm --memory="$MEM" --memory-swap="$MEM" -v "$GITDIR:/src:ro" -v "$OUT:/out" "${MOUNTS[@]}" "$IMG" bash -c '
  set -u; T0=$(date +%s); stamp() { echo "$1 $(( $(date +%s)-T0 )) s" | tee -a /out/timings.txt; }
  : > /out/timings.txt
  git clone -q --no-hardlinks /src /work/qchem && cd /work/qchem && git checkout -q --detach '"$SHA"' || exit 10
  stamp cloned
  cmake -S . -B build/Release ${QCHEM_CMAKE_ARGS:-} "$@" > /out/configure.log 2>&1 || { tail -30 /out/configure.log; exit 11; }
  stamp configured
  ninja -C build/Release -j4 allTests > /out/build.log 2>&1 || { tail -40 /out/build.log; exit 12; }
  stamp "built $(grep -c "^\[" /out/build.log) steps"
  [ '"$TIER"' = none ] && exit 0
  cd build/Release && ctest -j4 -LE long > /out/ctest.txt 2>&1; RC=$?
  cp Testing/Temporary/LastTest.log /out/LastTest.short.log 2>/dev/null
  stamp "short tier rc $RC"; tail -25 /out/ctest.txt; exit $RC' selftest "${EXTRA[@]}"
