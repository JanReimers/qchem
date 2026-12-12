# qchem toolchain image (lane G, 2026-11-27): the TOOLCHAIN only, for rented boxes (AWS EC2, Hetzner) and the GUI's ssh back end.
#   x86-64 only.  NO qchem binaries: Release is -march=native, so each box clones and builds on itself and keeps its own anchor
#   baselines.  NEVER VASP (licensed).  CP2K / QE / ABINIT: not in this first image.
# Contents: the pinned LLVM 23.1.4 (a slice of /opt/LLVM-23.1.4-Linux-X64: clang, flang, lld, clang-scan-deps, libc++, libomp,
#   compiler-rt, headers, libc++ module sources), Enzyme at its pin cdd0d1c2 built against it (git checkout kept: configure
#   checks the pin), the shared dependency prefix (pinned sources + portable -O3 libxc/libcint + simple-dftd3 built by gfortran 15.2, whose
#   runtime libgfortran5 comes from apt; added 2026-12-03), spglib 2.8.0 (REQUIRED since 2026-12-11), and from Ubuntu 26.04: CMake 4.2,
#   ninja, OpenBLAS + LAPACK, HDF5, Python 3.14, git, GNU time (the runq deck tier's `time -v`, 2026-12-12), the GNU runtime (libstdc++, crt files, binutils).
# Build context: filled by container/stage.sh (a real ~2.2 GB copy OUTSIDE the repo, removed after the build).
FROM docker.io/library/ubuntu:26.04

RUN apt-get update && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
        build-essential git ca-certificates cmake ninja-build \
        libopenblas-dev liblapack-dev libhdf5-dev zlib1g-dev libquadmath0 libgfortran5 time \
        python3 python3-dev python3-venv \
    && rm -rf /var/lib/apt/lists/*

COPY llvm   /opt/LLVM-23.1.4-Linux-X64
COPY enzyme /opt/Enzyme-cdd0d1c2
COPY deps   /opt/qchem-deps
COPY spglib /opt/spglib-2.8.0/install
COPY LICENSES.txt /opt/LICENSES.txt

# The clone (or a bind-mounted tree) belongs to another uid than the container's user: git refuses such a tree without this.
RUN git config --system --add safe.directory '*'

# A UTF-8 locale: the console tables (tabulate) size a column by the locale's character width, so under the image's default POSIX
# locale a column holding "↓" comes out one space wider and SCFTrace.MolecularConsoleIsByteIdentical fails (lane G, 2026-11-27).
ENV LANG=C.UTF-8 \
    PATH=/opt/LLVM-23.1.4-Linux-X64/bin:$PATH \
    CC=/opt/LLVM-23.1.4-Linux-X64/bin/clang \
    CXX=/opt/LLVM-23.1.4-Linux-X64/bin/clang++ \
    FC=/opt/LLVM-23.1.4-Linux-X64/bin/flang \
    QCHEM_CMAKE_ARGS="-G Ninja -DQCHEM_DEPS_PREFIX=/opt/qchem-deps -DQCHEM_ENZYME_PLUGIN=/opt/Enzyme-cdd0d1c2/build-llvm23/Enzyme/ClangEnzyme-23.so -DQCHEM_ENZYME_INCLUDE=/opt/Enzyme-cdd0d1c2/enzyme/include -DQCHEM_SPGLIB_ROOT=/opt/spglib-2.8.0/install"

WORKDIR /work
LABEL org.opencontainers.image.title="qchem-toolchain" \
      org.opencontainers.image.description="LLVM 23.1.4 + Enzyme cdd0d1c2 + deps prefix (incl. simple-dftd3) + spglib 2.8.0; no qchem binaries; contents and licences in /opt/LICENSES.txt" \
      org.opencontainers.image.licenses="Apache-2.0 WITH LLVM-exception AND Apache-2.0 AND MPL-2.0 AND BSD-3-Clause AND MIT AND Unlicense AND LGPL-3.0-or-later"
