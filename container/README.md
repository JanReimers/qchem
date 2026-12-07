# container/ -- build qchem inside a container

Two images, two jobs.

| file | what it is for |
|---|---|
| `Dockerfile` + `LICENSES.txt` | **The toolchain image** for rented boxes (Hetzner, AWS) and the GUI's ssh back end: the pinned LLVM 23.1.4, Enzyme at its pin built against it, and the shared deps prefix. It holds NO qchem binaries, because Release is `-march=native`: each box clones, builds on itself and keeps its own anchor baselines. It never holds VASP. |
| `stage.sh` | Fills the build context from this box's pinned trees and builds `localhost/qchem-toolchain:llvm23.1.4-enzyme-cdd0d1c2`. The context is a real ~2.2 GB copy, so it is staged OUTSIDE the repo (`$QCHEM_CONTAINER_CTX`, default `~/Code/qchem6-runs/container/ctx`) and removed after the build. |
| `selftest.sh` | Builds one commit from a fresh clone inside a container on this box (`ninja allTests`), then by default runs the short tier. It works with either image. |
| `push-ghcr.sh` | Publishes the toolchain image to `ghcr.io/janreimers/qchem-toolchain` (the user ruled it public on 2026-11-28). `--check` runs the gates and pushes nothing. **`--push` needs the user's yes in chat every time**, and the user's own `podman login ghcr.io`. |
| `ghcr-public-check.sh` | Reads the published manifest anonymously and exits 0 only if anyone can pull it. The cloud drivers call it before a server exists. |
| `Dockerfile.stock` | **A stock build box**: Ubuntu 26.04 with build-essential, git, CMake and ninja, and nothing else. It answers "can an outside user build qchem given only a compiler path?" (CleanCode, user 2026-11-23). `--build-arg EXTRA_PKGS=...` adds packages one probe at a time. |

## Typical commands

Build the toolchain image, then test the current commit in it:

```bash
container/stage.sh
```

```bash
container/selftest.sh
```

Stock box, with the compiler as the only stated input (an LLVM release tree bind-mounted read-only):

```bash
podman build -t localhost/qchem-stock:ubuntu26.04 -f container/Dockerfile.stock container
```

```bash
container/selftest.sh --image localhost/qchem-stock:ubuntu26.04 --tier none --ro /opt/LLVM-23.1.4-Linux-X64 -- -DCMAKE_CXX_COMPILER=/opt/LLVM-23.1.4-Linux-X64/bin/clang++
```

## Lessons from the first runs (lane G, 2026-11-27/28)

- `scripts/memsafe` does NOT cap a rootless podman container, because the container runs in its own libpod scope. Cap it with podman's `--memory` and `--memory-swap` set equal. One run with `--memory-swap=-1` swapped 27 GB and was OOM-killed.
- The console tables size their columns by the locale's character width. Under POSIX the SCFTrace goldens fail, so both images set `LANG=C.UTF-8`.
- A git worktree cannot be mounted or copied into an image, because its `.git` is a file pointing outside. `selftest.sh` clones from the common git dir instead.
- `/opt` files are root-owned, so staging cannot use hard links and must make a real copy.
- On an AMD EPYC-Rome box, `-march=native` gives the same anchors to 1e-10 as the i7-10700 here (cloud run 1, 0 movers of 1869).
