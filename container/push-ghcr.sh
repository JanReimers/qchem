#!/bin/bash
# push-ghcr.sh -- publish the toolchain image to ghcr.io/janreimers/qchem-toolchain (user ruling 2026-11-28: "Yes, public").
#   container/push-ghcr.sh --check    the gates only; pushes nothing
#   container/push-ghcr.sh --push     the gates, then the push
# The token is the USER's: they make a classic token (write:packages only) and run `podman login ghcr.io` in their own terminal.
# This script never reads, asks for or prints it; it only asks podman WHICH user is logged in (`--get-login` prints the user name).
# A new ghcr package starts PRIVATE; the user flips it to public on GitHub (Packages -> qchem-toolchain -> settings).
# Lane G, 2026-11-28.  NEVER run --push without the user's yes in chat: it publishes a PUBLIC image.
# Logs go to $QCHEM_CONTAINER_OUT (default ~/Code/qchem6-runs/container), never into the repo.
set -euo pipefail
MODE=${1:?--check or --push}
SRC=localhost/qchem-toolchain:llvm23.1.4-enzyme-cdd0d1c2
DST=ghcr.io/janreimers/qchem-toolchain:llvm23.1.4-enzyme-cdd0d1c2
C=${QCHEM_CONTAINER_OUT:-$HOME/Code/qchem6-runs/container}; OUT=$C/push-$(date +%Y%m%d-%H%M%S); mkdir -p "$OUT"
ok() { echo "  ok: $*"; }; die() { echo "  REFUSED: $*"; exit 1; }

echo "== gates"
podman image exists "$SRC" || die "no local image $SRC (run container/stage.sh)"
ok "image $SRC ($(podman image inspect --format '{{.Size}}' "$SRC" | numfmt --to=si) uncompressed)"
podman image inspect --format '{{index .Labels "org.opencontainers.image.licenses"}}' "$SRC" | grep -q LLVM-exception \
    || die "the image predates the licence labels (restage)"
ok "licence labels present"
# Public-content gate: inside the image, offline.  No e-mail address, no credential-shaped string, no qchem binary, no oracle code.
podman run --rm --network=none "$SRC" bash -c '
  set -u; bad=0
  test -f /opt/LICENSES.txt || { echo "no /opt/LICENSES.txt"; bad=1; }
  if grep -rIlE "@[a-z0-9.-]+\.(com|org|net)>" /opt/Enzyme-cdd0d1c2/.git 2>/dev/null | grep -q .; then echo "an e-mail address in the Enzyme .git"; bad=1; fi
  if grep -rIlE "ghp_[A-Za-z0-9]{20}|github_pat_|gho_[A-Za-z0-9]{20}|BEGIN (RSA |OPENSSH |EC )?PRIVATE KEY" /opt /root /etc 2>/dev/null | grep -q .; then echo "a credential-shaped string"; bad=1; fi
  if find / -xdev \( -name "libqchem*" -o -name rundeck -o -name ITMain -o -iname vasp -o -iname "vasp_*" -o -iname "vasp.[0-9]*" -o -iname "cp2k*" -o -name pw.x -o -iname "abinit*" \) 2>/dev/null | grep -q .; then echo "a qchem or oracle binary"; bad=1; fi
  exit $bad' || die "public-content gate"
ok "public-content gate (no e-mail, credentials, qchem or oracle binaries)"
# Still a working toolchain: configure a qchem clone in the image (libc++, libomp LOAD check, the Enzyme pin + smoke = 6).
# The commit the image is FOR: qchem6 main (it holds the libc++ landing db4fdc318; a pre-libc++ commit is not this image's target).
LANDING=db4fdc318fcfd30b325b9b8980d9a444a1332c99
REPO=${QCHEM_MAIN_REPO:-$HOME/Code/qchem6}; REV=$(git -C "$REPO" rev-parse main)
git -C "$REPO" merge-base --is-ancestor $LANDING "$REV" || die "$REPO main does not hold the libc++ landing"
rm -rf "$C/work-push"; mkdir -p "$C/work-push"
podman run --rm --memory=4g --memory-swap=4g -v "$REPO/.git:/src:ro" -v "$C/work-push:/work" "$SRC" bash -c "
  git clone -q --no-hardlinks /src /work/qchem && cd /work/qchem && git checkout -q --detach $REV &&
  cmake -S . -B build/Release \$QCHEM_CMAKE_ARGS" > "$OUT/configure.log" 2>&1 || { tail -15 "$OUT/configure.log"; die "configure in the image failed"; }
grep -E "C\+\+ standard library|Enzyme:" "$OUT/configure.log" | sed 's/^/      /'
grep -q "smoke d(x^2)/dx = 6" "$OUT/configure.log" || die "no Enzyme smoke = 6 line"
grep -E "simple-dftd3:" "$OUT/configure.log" | sed 's/^/      /'
grep -q "simple-dftd3: v.*smoke PBE D3(BJ)" "$OUT/configure.log" || die "configure did not find simple-dftd3 (its smoke line is missing)"
rm -rf "$C/work-push"
ok "configure of $(basename "$REPO") $REV in the image"
WHO=$(podman login --get-login ghcr.io 2>/dev/null) || WHO=""
if [ -z "$WHO" ]; then
    [ "$MODE" = --check ] && { echo "  (not logged in to ghcr.io yet: the user runs 'podman login ghcr.io')"; echo "== --check done, nothing pushed"; exit 0; }
    die "not logged in to ghcr.io (the user runs 'podman login ghcr.io' in their own terminal)"
fi
ok "logged in to ghcr.io as $WHO"
[ "$MODE" = --push ] || { echo "== --check done, nothing pushed"; exit 0; }

echo "== push $DST"
podman tag "$SRC" "$DST"
T0=$(date +%s)
podman push --format oci --compression-format gzip --digestfile "$OUT/digest" "$DST" 2>&1 | tail -5
echo "pushed in $(( $(date +%s)-T0 )) s"
echo "digest: $(cat "$OUT/digest")" | tee "$OUT/summary.txt"
# The registry size: readable anonymously only once the package is public, so the size line comes from ghcr-public-check.sh after
# the user's flip (podman cannot read a remote single-image manifest: "Treating single images as manifest lists is not implemented").
echo "pull with: podman pull $DST@$(cat "$OUT/digest")" | tee -a "$OUT/summary.txt"
echo "The package starts PRIVATE: the user flips it to public on GitHub (github.com/users/janreimers/packages/container/qchem-toolchain/settings)."
