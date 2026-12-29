# Who handles symmetry operations outside qcSymmetry, and should they?

LIVE, UNDER DISCUSSION (lane B, 2026-12-29).  It reopens step 3 (OOD) of the qcSymmetry review.  Nothing here is built.  It retires to `doc/Records/` when the last case is settled.

**The user's direction** (2026-12-29): *"I suspect we are exposing much more that we need to.  Part of the problem is that we expose SymOps to the client code ... For every client that asks for the SymOps we
should ask: 1) What operations are you going to do with those SymOps? 2) Why not ask qcSymmetry to do those operations?  What we often find is that operations in question need the SymOps \*and\* some
encapsulated client data.  We need to look at these one at a time and decide between various possible design patterns (double dispatch, or DIP, etc)."*

The same direction stands in `OOD-SOLID-Cleanup.md` as V-SYM-SEQUESTER-OPS (user 2026-11-03), and the review of 2026-12-28 missed it.  Its first piece, `StarGroup` with `StarField`, is built and is the
model: 13 classes use a `StarGroup`, it has no accessor for its operations, and it calls the client's field back.

## What is there now

Production code outside `src/Symmetry` (tests and samples left out), by grep, on 280d23d85:

- 46 files name `SymOp`; 17 look inside one (`W`, `tau`, `sigma`).  An 18th, `SolidCalculation.C`, takes a list of bare matrices (`foldDirect`).  The others only hand a list on.
- `CrystalFiles.C` has a private `struct SymOp` of its own.  The review's F16, "one type for an operation", missed it.
- The sum "where does each operation send each atom" is written out **7 times**, with three different rules for "the same place": the nearest atom in bohr, a fractional distance, and each fractional
  component by itself.
- "Which operations keep this atom in place" is written out **4 times**.  `SpaceGroup::SiteStabilizer` answers it and no production code calls it.  The same holds for `SpaceGroup::LittleGroup`.
- The Cartesian rotation A W A^-1 is formed in 8 places.
- `GMap.C` has three functions over operation lists that only tests call: `SymmetrizeGMap` (both forms), `SymmetryDefects`, `MagneticSymmetryDefects`.

**What the chart does and does not show.**  `SymOp`, `Fold`, `AbelianGroup` are plain structs, so `class-chart` draws no dot for them: the most exposed type of the library is not on the picture.  Hiding
operations would take users away from `SpaceGroup`, `Stabiliser`, `PointIndex` and `Generator`.  It would not move `Irrep` (90 users), the blocked matrices (18 and 21) or `Orbital_QNs`: those are
labels and containers, a separate question.

## Three ways to answer "why not ask qcSymmetry?"

- **MOVE**: the work needs nothing of the client's.  It goes into qcSymmetry.
- **ASK**: the client's part is plain values (positions, species, a mesh size).  It passes them and gets the answer back.  No interface is needed.
- **CALL BACK**: the client's part is private and has variants (a basis, a field).  qcSymmetry owns a small abstract face, the client implements it, the group drives.  This is dependency inversion with a
  double dispatch, the way `StarField` and `Representation<T>` work.  An operation may pass through such a call, as long as only a call to qcSymmetry looks inside it.

The dependency stays qcMesh, qcStructure, qcBasisSet -> qcSymmetry, never back.

## The cases

| # | what the client does with the operations | where | what it adds of its own | way |
|---|---|---|---|---|
| 1 | finds the atom each operation sends each atom to | `WyckoffMap`, `SymmetrySnap`, `MeshFactory` (three times), `SolidCalculation` (+U), `QStars` | positions and species | ASK |
| 2 | finds the operations that keep an atom in place, as Cartesian rotations | `Lattice_3D::SiteRotations`, `MeshFactory` (twice), `WyckoffMap` | the same | ASK, same object as 1 |
| 3 | finds the displacements of the atoms, and the strains of the cell, that keep the symmetry | `WyckoffMap`, `CellWyckoffMap` constructors | the same, and the cell | ASK; the optimizer's part stays |
| 4 | rebuilds a molecule's symmetry axes from its operations, sharpens them on the atoms, moves them to the centre | `MeshFactory`, about 250 lines | positions and species | MOVE: `AbelianGroup` had the axes, the list of operations lost them |
| 5 | picks a subgroup: spin-preserving, without translation, the stated one, those that keep the k mesh | `Imposition.C`, `SolidSetup` (the stated one again), `Lattice/BasisSet` | the k mesh's size and shift | MOVE |
| 6 | asks whether two groups are the same, or makes a key of one | `Hamiltonians.C`, `MeshFactory`, `Lattice/BasisSet` | nothing | MOVE |
| 7 | checks that a list is a group | `Imposition.C`, `WyckoffMap`, `MeshFactory`, `Response/LittleGroup` | nothing | MOVE: a group object is checked once, when it is made |
| 8 | holds a list only to hand it on, or to print its length | `SymmetrySource::MeshOps` and its 11 files, `XCQuadrature`, `DeckRun`, `DeckRelax` | nothing | hold the group instead |
| 9 | folds mesh points; averages values, spin densities and gradients over the stars | `MeshFactory::FoldOrbits`, `FoldedMesh` | points, values | ASK for the fold; the averages follow it |
| 10 | makes a mesh or a set of directions invariant | `SymmetrizeMesh.C` | points, weights | ASK for a point's images; the quadrature stays |
| 11 | averages a density on the FFT grid | `PlaneWaveFit_IBS` | grid size; the FFT for a fractional glide | CALL BACK, built; the voxel map can MOVE beside `GIndexSpace` |
| 12 | sorts products of basis functions into stars | `MakeStreamFold` (MnD evaluator, handed through three layers) | centres, exponents, polarizations | CALL BACK; the hardest (OpenWork §3, "The stream fold's ops list") |
| 13 | sorts q points into stars with the response channels | `QStars` | channels | case 1, then ASK as for k points |
| 14 | measures which operations the orbitals keep | `Response.C`, `Response/LittleGroup` | orbitals, energies | CALL BACK, built (`OrbitalImageSource`); its last look inside is the spin flip |
| 15 | reads operations from a CIF file, expands the atoms, finds the centring | `CrystalFiles.C` | the text | MOVE the operation's part |

`Image(g, ...)`, `MakeRepMatrix(g)` and `OrbitalImage(g)` on the basis sets are not cases: they hand the operation to qcSymmetry's own code unopened.

## Case 1, proposed

**1) What does the client do?**  For every operation and every atom: the image position, then the atom of the same species there.  The answer is a permutation, sometimes with the lattice vector that was
taken off, and the operation's Cartesian rotation.

**2) Why not qcSymmetry?**  No reason was found.  Positions and species are plain values that the library already takes when it detects a group.  Nothing private is needed, so no face and no double dispatch.

`FoldedMesh::SiteAction` in qcMesh already is this record (a rotation and a permutation for each operation), with the averages of forces and of a stress beside it.  The proposal: it moves to qcSymmetry
as a class that a group makes for a list of sites.

```cpp
class SiteAction                        // how a group moves the sites of one structure
{
public:
    size_t NumOrbits() const;
    size_t ImageOf(size_t op, size_t site) const;
    std::vector<rmat3_t> RotationsAbout(size_t site) const;     // case 2
    void AverageVectors(rvec3vec_t& perSite) const;             // forces
    void AverageTensor (rmat3_t& t) const;                      // stress
};
Outcome<SiteAction,std::string> ...ActOn(sites, tolerance);     // fails, by name, when an operation sends an atom to no atom of its species
```

- One rule for "the same place": the nearest atom of the species, by its distance in bohr.  Each client keeps its own tolerance and passes it.
- Order: `WyckoffMap` and `SymmetrySnap` first, then +U and `QStars`, then the three in `MeshFactory`.  Every one has tests, and none should move a number beyond roundoff.
- Case 3 then has the two things it needs, and most of the two constructors goes with it.

**Open**: which object is "the group" that is asked?  `StarGroup` hides its operations but knows only stars; `SpaceGroup` and `AbelianGroup` hand theirs out; `Group` is the Cartesian face that admission
uses.  Case 1 does not need the answer, because the class can be built by a free function at first.  Cases 5 to 8 do.
