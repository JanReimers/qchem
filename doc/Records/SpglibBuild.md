# spglib: the build and the pin (a RECORD; lane G 2026-12-11)

**Why it is here.**  The user ruled on 2026-12-11 ("A: link spglib (Recommended)") that the library links spglib, as a REQUIRED dependency.
The literature band path, Hinuma et al.'s HPKOT (Comp. Mat. Sci. 128, 140 (2017)), is a table over the crystal's standardized conventional
cell and its space-group number.  spglib (BSD-3-Clause, https://github.com/spglib/spglib) is what seekpath, ASE, AiiDA and Materials Cloud
use for both.

**The shape**, the user's on 2026-12-11: "Make a common abs. interface so that 99% of our code has no idea whether it is using spglib or our
own SG code (sort of like the MnD vs libCint Gaussian integral engines) ... no low level C structs, void* and malloc/free stuff leaking into
our main code".  So:
- the face is `qchem.Symmetry.Lattice_3D.CrystalIdentifier`;
- `Imp/SpglibIdentifier.C` is the ONLY file that includes `spglib.h`;
- our own `SpaceGroup::DetectWithin` sits behind the same face;
- the gate `SpglibCrossCheck` compares the two operation sets on every shipped material.

## The pin
`QCHEM_SPGLIB_PIN 2.8.0` in the root CMakeLists (spglib v2.8.0, released 2026-10-14).  Configure, from `QCHEM_SPGLIB_ROOT` (default
`~/Code/spglib-<pin>/install`):
- finds `include/spglib.h` and `lib/libsymspg.so`, or STOPS with the recipe below;
- builds and runs `cmake/SpglibSmoke.cpp`, which prints the library's version and diamond Si's space group.  Configure STOPS unless the
  number is 227 and the version is the pin: a new spglib can move a standardized cell, and with it every band path.
- puts the library's directory on the build RPATH, never /usr/local or ldconfig.  The box's `/usr/lib/x86_64-linux-gnu/libsymspg.so.2`
  belongs to an oracle code, at another version, and is not used.

## The recipe (as built 2026-12-11; the archive the user approved)
```
mkdir ~/Code/spglib-2.8.0 && cd ~/Code/spglib-2.8.0
curl -L -o v2.8.0.tar.gz https://github.com/spglib/spglib/archive/refs/tags/v2.8.0.tar.gz
#   sha256 161562fa082da85a8ecda0339ddaac3714470434de60eb67978a960872cacf78, 2 444 967 bytes
mkdir src && tar xzf v2.8.0.tar.gz -C src --strip-components=1
cmake -S src -B build -G Ninja -DCMAKE_C_COMPILER=/opt/LLVM-23.1.4-Linux-X64/bin/clang -DCMAKE_BUILD_TYPE=Release \
      -DSPGLIB_WITH_TESTS=OFF -DSPGLIB_SHARED_LIBS=ON -DSPGLIB_INSTALL=ON -DSPGLIB_WARNINGS=OFF -DSPGLIB_INFO=OFF \
      -DCMAKE_INSTALL_PREFIX=$HOME/Code/spglib-2.8.0/install -DCMAKE_INSTALL_RPATH='$ORIGIN'
cmake --build build -j4 && cmake --install build
```
Then reconfigure the qchem tree.  Configure prints `spglib: 2.8.0 227 (pin 2.8.0) under ...; smoke: diamond Si is 227`.

## A pin move
Build the new version beside the old one, in `~/Code/spglib-<new>`.  Set `QCHEM_SPGLIB_PIN`, and run the HPKOT gates
(`UTSymmetry BandPathHPKOT.*`), the cross-check (`UTCalculation SpglibCrossCheck.*`) and the band gates (`UTCalculation Bands.*`).  The
pin moves in the same commit.

## The HPKOT tables
Ported from seekpath (MIT, Copyright (c) 2016-2023 Giovanni Pizzi, PSI / EPFL; the point coordinates are Yoyo Hinuma's).  They were read
on 2026-12-11 as page text from raw.githubusercontent.com/materialscloud-org/seekpath/main, with the user's approval of the source; no
archive was fetched.  They live verbatim in `src/Symmetry/Lattice_3D/Imp/BandPathHPKOT.C`, under the attribution, and are keyed on
`CrystalIdentity` alone: they never see spglib.
