#!/bin/bash
# ghcr-public-check.sh -- is the toolchain image PULLABLE WITHOUT CREDENTIALS?  Reads the manifest anonymously (ghcr's anonymous
# pull token, no login, no stored auth), prints the compressed size, exits 0 only if the digest is public.
#   container/ghcr-public-check.sh [sha256:<digest>]
# Run 2's --plan calls this before any server exists: a still-private package refuses HERE, not on a paid box.  Lane G, 2026-11-28.
set -euo pipefail
REPO=janreimers/qchem-toolchain
REF=${1:-sha256:a8d86d094f6a10cba0de13ade0ed4be51d1c499f113052b4f5baba15682f2423}
# The anonymous token comes back in a variable only, never printed or written out.
TOK=$(curl -fsS 2>/dev/null "https://ghcr.io/token?scope=repository:$REPO:pull" | python3 -I -c 'import json,sys; print(json.load(sys.stdin).get("token",""))' 2>/dev/null) || TOK=""
M=$(curl -fsS -H "Authorization: Bearer $TOK" -H "Accept: application/vnd.oci.image.manifest.v1+json" \
        "https://ghcr.io/v2/$REPO/manifests/$REF" 2>/dev/null) \
    || { echo "NOT PUBLIC: ghcr.io/$REPO@$REF cannot be read anonymously (still private, or no such digest)"; exit 1; }
printf '%s' "$M" | python3 -I -c '
import json,sys
m=json.load(sys.stdin); L=m["layers"]; s=sum(l["size"] for l in L)+m["config"]["size"]
print("PUBLIC: %d layers, %.2f GB compressed (%s)" % (len(L), s/1e9, m.get("mediaType","?")))'
