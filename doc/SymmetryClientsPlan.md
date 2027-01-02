# Who handles symmetry operations outside qcSymmetry, and should they?

LIVE (lane B, 2026-12-29) for the cases still open; decided case by case with the user.  It is part of step 3 (OOD) of the qcSymmetry review ([its record](Records/ModuleReview_qcSymmetry.md)), and **that review is open**: user 2027-01-01: *"we are just getting started with refactoring"*.

**Built**: cases 1 to 5 and 9; steps 1 and 2 of the design below (one object that holds the operations, and its subgroups); landings 3a and 3b of step 3, the mesh; two rounds of clean-ups; the four designs at the end (R1 and R2 among them).

**Open**: case 12, landing 3c, and one clean-up; see [What is left](#what-is-left-2027-01-01).  Their row is V-SYM-SEQUESTER-OPS in `OOD-SOLID-Cleanup.md`.  The whole point group in a molecule's run goes on in [SymmetryGroupTheory.md](SymmetryGroupTheory.md) (B4; R3's design is part F).
This file retires to `doc/Records/` when the last case is decided.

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
- `GMap.C` has functions over operation lists that only tests call: `SymmetrizeGMap` (both forms) and one form of `EvaluateSymmetricGMap`.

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
| 1 ✅ | finds the atom each operation sends each atom to | `WyckoffMap`, `SymmetrySnap`, `MeshFactory` (three times), `SolidCalculation` (+U), `QStars` | positions and species | ASK |
| 2 ✅ | finds the operations that keep an atom in place, as Cartesian rotations | `Lattice_3D::SiteRotations`, `MeshFactory` (twice), `WyckoffMap` | the same | ASK, same object as 1 |
| 3 ✅ | finds the displacements of the atoms, and the strains of the cell, that keep the symmetry | `WyckoffMap`, `CellWyckoffMap` constructors | the same, and the cell | ASK; the optimizer's part stays |
| 4 ✅ | rebuilds a molecule's symmetry axes from its operations, sharpens them on the atoms, moves them to the centre | `MeshFactory`, about 250 lines | positions and species | MOVE: `AbelianGroup` had the axes, the list of operations lost them |
| 5 ✅ | picks a subgroup: spin-preserving, without translation, the stated one, those that keep the k mesh | `Imposition.C`, `SolidSetup` (the stated one again), `Lattice/BasisSet` | the k mesh's size and shift | MOVE |
| 6 | asks whether two groups are the same, or makes a key of one | `Hamiltonians.C`, `MeshFactory`, `Lattice/BasisSet` | nothing | MOVE |
| 7 | checks that a list is a group | - | nothing | MOVED: a group object is checked once, when it is made; a selection of its operations, by `Subgroup` |
| 8 | holds a list only to hand it on, or to print its length | `SymmetrySource::MeshOps` and its 11 files, `XCQuadrature`, `DeckRun`, `DeckRelax` | nothing | hold the group instead |
| 9 ✅ | folds mesh points; averages values, spin densities and gradients over the stars | `MeshFactory::FoldOrbits`, `FoldedMesh` | points, values | ASK for the fold; the averages follow it: `SymmetryRelatedPoints` |
| 10 | makes a mesh or a set of directions invariant | `SymmetrizeMesh.C` | points, weights | ASK for a point's images; the quadrature stays |
| 11 | averages a density on the FFT grid | `PlaneWaveFit_IBS` | grid size; the FFT for a fractional glide | CALL BACK, built; the voxel map MOVED, built (`GridIndexSpace`) |
| 12 | sorts products of basis functions into stars | `MakeStreamFold` (MnD evaluator, handed through three layers) | centres, exponents, polarizations | CALL BACK; the hardest (OpenWork §3, "The stream fold's ops list") |
| 13 | sorts q points into stars with the response channels | `QStars` | channels | case 1, then ASK as for k points |
| 14 | measures which operations the orbitals keep | `Response.C`, `Response/LittleGroup` | orbitals, energies | CALL BACK, built (`SymmetryRelatedOrbitals`) |
| 15 | reads operations from a CIF file, expands the atoms, finds the centring | `CrystalFiles.C` | the text | MOVE the operation's part |

`Image(g, ...)`, `MakeRepMatrix(g)` and `OrbitalImage(g)` on the basis sets are not cases: they hand the operation to qcSymmetry's own code unopened.

## What is left, 2027-01-01

Checked in the code.  Cases 6, 8, 10 and 13 went with the landings of step 3 and the four designs: nobody compares two lists, holds a list only to hand it on, or opens an operation to make a mesh or a star of q points.  Cases 7, 14 and 15 are built
since.  Outside qcSymmetry, production code takes the list of operations out of a group (`OperationsOf`) at one place: for the stream fold (case 12).

| # | who still opens an operation | proposal | order |
|---|---|---|---|
| 15 | nobody: built 2027-01-01, `ListedOperations` (below) | - | done |
| 7, 14 | nobody: built 2027-01-01, `SymmetryRelatedOrbitals` (below) | - | done |
| - | nobody: `SymmetryDefects` and `MagneticSymmetryDefects` are deleted | - | done |
| 12 | `MakeStreamFold` in the Gaussian collocation | `SymmetryRelatedPairs` (below): the first half, in qcSymmetry, is built 2027-01-02; the second, its use, waits for lane H's move of the collocation (step 5 of the lattice sums).  Then `directDensity` and `OperationsOf` go | third |
| 16 | nobody: built 2027-01-01, `StructureSymmetry::Named` (below) | - | done |
| 3c | the mesh's own folded weights | as designed in step 3 | last |

## Case 12, the first half built: `SymmetryRelatedPairs`

Written and built 2027-01-02, after the user's *"If we can, finish symop work first."*

**What does the collocation do with the operations?**  The density is a sum over pairs of functions, one of each pair in any cell.  With the symmetry imposed it computes one pair of each star and counts it as
often as the star is large.  For that it worked out from the list, for each operation, which function goes to which, with which sign and into which cell; then it sorted the pairs; then it filled in the rest.

**What it asks now.**  The table above said that qcSymmetry gives the list "function i goes to j, sign, cell" and the evaluator keeps the sorting of the pairs.  Built is one step more: the sorting is group theory too
(the signs and phases, the elements that vanish, the exchange of the two functions), and with it the client never sees an operation.  `StructureSymmetry::RelatedPairs(functions, k)` gives the object:

| question | for |
|---|---|
| `Represents(i,j)`, `StarSize(i,j)` | which pairs to compute, and how often each counts |
| `CellsLike(i,j,n)` | the same for the cells of one pair; the list of cells that matter stays the collocation's |
| `Average(D)` | one element per star is right only for a density matrix with the symmetry, and a step of the SCF need not have it |
| `Largest(M)` | the screen must treat the pairs of a star alike |
| `Complete(M)` | the matrix elements that were not computed |
| `Key()`, `NumOps()` | the cache of evaluators; the report |

- **Which operations**: those that take each function to one function or to minus one, measured on the representation matrices of the seeds.  The collocation asked instead whether the Cartesian rotation is a signed
  permutation of the axes.  The two agree, except that a basis of s functions alone now uses every operation, as on a hexagonal cell.
- **Functions**: a `SeedList`, as for every other question about a basis.  So it is not tied to Cartesian Gaussians.
- **Centres that are symmetric only to about the tolerance** are refused with a message: some operations pass then and others do not, what is left is no group, and the stars would be wrong.  `MakeStreamFold`
  does not notice this.  The second half must pass a tolerance at which ordinary runs do not meet it (the one the group was detected with).
- **At another k than 0** the exchange of the two functions fixes a phase that is not used, as before: the stars are then smaller than they could be, and nothing is wrong.

## Case 15, built: `ListedOperations`

`qchem.Symmetry.Lattice_3D.ListedOperations` holds the operations that a CIF file lists.  `Read` takes the texts ("x,1/2+y,-z+1/2"), or says why one of them is no operation.  The object
answers three questions: the places to which the operations take an atom (`Places`), the translations that make the cell a multiple of the primitive one (`Centrings`), and whether a
crystal has the rotations that are listed (`CompareRotations`).  It gives no operation out.  `CrystalFiles` keeps the format, the atoms, the choice of the primitive cell and the warnings; its interface
did not change.

- **Why not a `StructureSymmetry`**: that is a group of a known structure, checked on its atoms.  A file's operations come before the atoms, which they make, and they may be wrong: the import says so in a
  warning, it does not refuse.
- **No result moved.**  The reader of before and this one give the same bytes, warnings and refusals included, for 2658 files: five for each of the 530 settings in spglib's table (among them part of a
  list, and a wrong translation), and the eight files found on the machine.
- **New refusals**: an operation that flattens the crystal ("x,x,z"), an empty component ("x,,z"), and a division by zero ("1/0+y").  The first two were read as they stood, and the third made an infinity.

**Looked at and left** (2027-01-01): a field that is averaged over a group gets the operations one at a time (`StarField::AddImage`).  `GMapStarField` and the raster of `PlaneWaveFit_IBS` read the translation there, to shift themselves.  That is the
callback as it was designed: the field knows how it transforms, the group knows with what.

## The chart before the Irrep work (2027-01-01)

User: *"All I wanted to was to get a snapshot of AI diagram after the SymOp work and before we start the IrrepDesign work."*

![qcSymmetry before the Irrep work: abstractness against instability](diagrams/qcSymmetry_before_Irrep_main_sequence.svg)

Drawn after cases 7, 14 and 15 and without step I1, which is on a branch of its own.  This file stays as it is; `qcSymmetry_main_sequence.svg` is the one that is redrawn.  Cases 12, 16 and 3c were still to come (16 is built since, and added no class): 12 will take nothing off the chart,
3c may take `PointIndex` off it.  52 classes; the chart before was of 2026-12-31, when `StructureSymmetry` took over the searches.

- **New since then**: `IrrepColumns` (5, 0), `IrrepBlocks` (4, 1) and `SortingGroup` (10, 4), the blocks of a molecule (R1 to R3); `ListedOperations` (1, 2), the CIF file; `SymmetryRelatedOrbitals` (3, 2) with its face `OrbitalImageSource` (3, 0), the response.
- **`StructureSymmetry` (29, 10)**, from (26, 7): each question it learns to answer adds a class that it makes.  It is a pure face, so it stays near the line.
- **The labels are what is left**: `Symmetry` (164, 0) at A = 0.5, `Irrep` (91, 1), `SphericalSpinor` and the two classes named `Irrep`.  That is the subject of [IrrepDesign.md](IrrepDesign.md).

## Case 16, built: a subgroup by name

A deck may state a subgroup of a crystal: `"subgroup": "D2h"`, with its axes if the Cartesian ones are not meant.  The setup built the eight rotations, turned them to the lattice vectors, looked for a second axis and compared matrices.
Then a list of matrices went through the setup, the basis parameters and the imposition.

- **`StructureSymmetry::Named(name, z, x)`** does all of it, and gives the subgroup with the axes it chose, or the reason why there is none.  The reason has one of three kinds: the axes, the lattice, the atoms.  The setup turns it into its
  refusal, and the words are the ones it had.
- **`WithRotationsOf(group)`** replaces `Only(matrices)`: after a step of the geometry, the same rotations in the new structure.  The setup, `GPWParams` and `ImpositionOptions` hold one `NamedSubgroup` in place of matrices and a name.
- **Deleted with it**: `WhyNotSubgroupOf`.  `OperationsOnAxes` is now asked by qcSymmetry alone, its tests and a sample.
- **Two changes that can be seen.**  An axis that is the zero vector is refused; it was taken for an axis that is not stated.  The report counts the operations that are kept: in a cell of two primitive ones each rotation counts twice, as in the
  number of the whole group beside it.
- **Checked**: nine names on 54 pairs of axes in seven cells, two of them with opposite moments, old code against new: 2631 refusals with the same text, 771 subgroups with the same axes and the same operations.  Only the count
  differs, in the one cell of two primitive ones.  The silicon box with D2h gives the energy and the iteration counts that it gave.

## Cases 7 and 14, built: `SymmetryRelatedOrbitals`

The user, 2027-01-01: *"Yes please proceed."*

The linear response measures which operations the converged orbitals keep.  For that it took the crystal's list, worked out the image of k and the exchange of the spins itself, and handed each operation to the
basis.  Now it gives its blocks (k point, spin, functions) to the group, `StructureSymmetry::RelatedOrbitals`, and the object that comes back answers by number:

- `ImageOf(op, block)`: the block to which the operation takes this one, or nothing when the set lacks it.  The exchange of the spins is in here, and nowhere outside.
- `Matrix(op, block)`: the matrix on the orbitals, or the reason why the functions do not have the operation.
- `Describe(op)`: the operation in words, for the log of those that were rejected.

What the response keeps is a list of numbers.  `StructureSymmetry::Subgroup(numbers)` says whether they are a group; `RequireClosedGroup` had no other caller and is deleted.

- **The face `OrbitalImageSource` moved** from qcBasisSet to qcSymmetry: a basis set implements it, and only qcSymmetry asks it.  The same arrangement as `Representation`.
- **A perturbation that is zero is refused by name.**  Not even the identity keeps its phase, so the list was empty and the mean over it was 0/0.
- **No number moved**: the seven tests of this path (silicon, five at k222 and two at Γ) print the same text before and after, each rejected operation and its residual included; only times and memory differ.  No run with a magnetic order
  uses this path in the tests; the exchange of the spins is tested on the class itself.
- **Deleted with it**: `SymmetryDefects` and `MagneticSymmetryDefects` in `GMap.C`.  Only their own three tests called them.  What those tests said about the density is said by the tests of the averages: a symmetric
  density is its own average, glides and spin flips included, and a broken one is not.

## Cases 1 and 2, built: `SymmetryRelatedAtoms`

The user, 2026-12-29: *"Yes let's do this.  My only reservation is the name SiteAction, Action is a little vague."*, and on the name: *"If the class is SymmetryRelatedAtoms, the Find() is good enough
for the name."*

`qchem.Symmetry.SymmetryRelatedAtoms`.  `Find(cell, species, positions, ops, tol)` (or without a cell, for a molecule) looks up every atom's image once, or says why the operations do not fit the atoms.
The object answers with the image, the lattice shift, the Cartesian rotations, the representative of each atom, the rotations about an atom, the averages of forces and stress over the group, and how far
moved atoms are from the symmetry.  It has no accessor for the operations it was made from.

- **One rule for "the same place"**: the nearest atom of the species, in bohr, over all lattice translations.  Each client passes its own tolerance.  The three clients that had a fractional one pass
  that number times the longest cell edge.
- **New refusals**: two atoms that land on one, and operations that the atoms show not to be a group.
- **Clients switched**: `WyckoffMap` (it no longer holds operations at all), `SnapToSpaceGroup`, `Lattice_3D::SiteRotations`, the +U k-sum completion, `FoldQMesh`, and in `MeshFactory` the invariant
  molecular mesh, the site-adapted angular sets and the site partition.  `FoldedMesh::SiteAction` is gone; `FoldedMesh::RelatedAtoms()` replaces it.
- **Stricter in two places.**  The site-adapted angular sets used to skip an operation that does not fit an atom; now it is an error that names the operation, the atom and the distance.  `FoldQMesh`
  and the +U completion used to check only the atoms that carry a channel; now they check all.

**On the chart** the new class is a dot at A = 0, I = 0, D = 1, with 11 users (13 now): it is concrete, and others use it.  There is only one way to do this search, so a face would have one realization.
OPEN, the user is thinking about it (2026-12-29: "Yes I will have to ponder this.  As you said previously we don't want to do "ceremony" with no tangible benefit.  Often what happens is that as we
continue refactoring the solution presents itself.").  Look again at cases 5 to 8: if one object becomes "the group" and answers these questions itself, most of the 11 users would hold that one.

**Left of these two cases**: `CartesianMap` (`GeometryOptimizer.C`) takes a list of its own record (a rotation and a permutation, `SymmetryOperation`); only a test fills it, so it changes when the
molecule's relaxation imposes a group.  `SpaceGroup::SiteStabilizer` answers the same question for a point where no atom need be; only tests and the sample call it.

**Open**: which object is "the group" that is asked?  `StarGroup` hides its operations but knows only stars; `SpaceGroup` and `AbelianGroup` hand theirs out; `Group` is the Cartesian face that admission
uses.  Cases 5 to 8 need the answer.  Until then `Find` takes the list.

## Case 3, built: `SymmetricMoves`

(As first built.  The two functions are now members of a face, see "One class behind several faces" below.)

The user, 2026-12-29, asked which case comes next: *"You can choose."*

`qchem.Symmetry.SymmetricMoves` has two functions.  `SymmetricDisplacements(atoms)` gives the independent displacements of the atoms that keep the symmetry, one orthonormal column each;
`SymmetricStrains(rotations)` gives the strains of the cell that keep it.  Two functions, and not two more members of `SymmetryRelatedAtoms`: they need only what that class already answers, so it stays as
it is.

- **Left in the relaxation maps**: the optimizer's part, that is the start, the origin held along a polar axis, the elastic model and the gradients.  `CellWyckoffMap` does not look inside an operation any
  more; the lists come in through the constructors and go to `Find` and to the check that they are a group (case 7).
- **For molecules too**: the displacements need no cell.  Nothing uses that yet: a molecule still relaxes in all its Cartesian coordinates (`CartesianMap`).
- **New refusal**: the average over a group keeps a direction whole or removes it.  An average that does neither says that the operations are no group of rotations, and it is an error now; the old code took
  whatever was above one half.

## Case 4, built: `SymmetryAxes`

The user, 2026-12-29: *"Yes, case 4"*.

`qchem.Symmetry.Molecule.SymmetryAxes`.  `Find(atoms, ops)` gives the three perpendicular axes on which every operation of a molecule's group only changes signs, taken from the atoms, so they are as
exact as the coordinates; the operations rebuilt on them, about the centre of the atoms; the `SymmetryRelatedAtoms` under those; and how far the atoms are from the symmetry.  About 230 lines left
`MeshFactory`.  What stays there is the mesh's: the angular rule turned into the axes, and the check that the finished mesh has the symmetry.

- **Gone**: `PointGroupGeometryError` from the mesh factory's interface.  `MoleculeSetup`, its one caller, asks `SymmetryAxes` for `LargestMiss()`.
- **The atoms are found by `SymmetryRelatedAtoms`** instead of a nearest-atom search of its own.
- **Not done**: `BuildAbelianGroup` could sharpen its axes itself, and then the orbitals' symmetry would gain the same exactness.  The mesh would still ask for itself, because its atoms may have moved
  since the group was found.

## Case 5, built: the subgroups of `StructureSymmetry`

The user, 2026-12-29: *"Start step 2"*, and on every client's group being checked in one place: *"exactly we get more uniform control when we pull relevant operations inside qcSymmetry."*

`SpinPreserving()`, `WithoutTranslation()`, `KeepingKMesh(N, shift)` and `Only(matrices)` each give a new `StructureSymmetry`, checked to be a group where it is made.  `MakeStarGroup()` gives the density its
group, `IrreducibleKPoints(N, shift)` gives the basis its k points.  `CrystalImposition` is now this chain, for a crystal with moments and without:

```cpp
detected  = lat.SymmetryUnder(detectedOps);
stated    = detected->Only(o.subgroupW);                      // when a subgroup is stated
imposed   = stated->KeepingKMesh(N, o.kShift);
perChannel= imposed->SpinPreserving();
imp.densityGroup = perChannel->MakeStarGroup();
imp.kFold        = (magnetic ? perChannel : stated)->WithoutTranslation();
```

- **One object for the k fold and for +U.**  `kFold` replaces `recipFold` and `foldDirect`, two lists of bare matrices.  The +U completion no longer builds operations from the matrices and searches the
  atoms again; `SolidCalculation.C` does not look inside an operation there any more.
- **Three lists are left of the six on `CrystalImposition`**, for the readers that still take one: `meshOps` (was three lists, one for each kind of run), `directDensity` for the stream fold, and
  `spinPairOps`.  They leave with steps 3 and 4.  (`directDensity` alone is left since the second review round.)
- **`Contains(op)`**, not in the draft: those lists are the detected operations that the object has, so each rule is written once, inside qcSymmetry, and the object still gives no operations out.
- **`KeepingKMesh`, not `Keeping`**: it takes the divisions and the shift, because the class `KMesh` is qcStructure's.
- **The stated subgroup was picked in three places** (`ResolveImposition` twice, `SolidSetup`) by two rules: one of the three refused a listed operation that the crystal lacks, two dropped it in silence.
  Now all refuse.
- **The spin counts in the group check.**  `Detect` ignored it in step 1; the check of a magnetic group in `ResolveImposition` did not, and that one is gone.
- **Checked by planted errors**: one error in how the parts are joined slipped through the old tests, spin flips in the group that completes the +U occupations; it has a test now.
- **Left**: `SymOp` lists still come out of the detection (`SpaceGroup::Ops`, `Lattice_3D::ShubnikovOps`) and go into `SymmetryUnder`.

## One class behind several faces: the design, steps 1 and 2 built

The user, 2026-12-29: *"I am wondering SymmetryRelatedAtoms and SymmetricMoves belong in different classes?"*, then: *"Perhaps what we want is one Internal Imp class that holds all the SymOps, that
implements a number of faces: SymmetryRelatedAtoms and SymmetricMoves?"*, and on the offer of a draft: *"Draft the design"*.  On the draft: *"Yes build step 1.  I am curios why the
StructureSymmetry::Find functions are static."*  Step 1 is built.  What came out otherwise than drafted:

- **`Detect`, not `Find`.**  The user, 2026-12-29: *"static Detected Detect(A, species, fractional, ops, tol);  is better naming for me.  Find suggests we searching a pre-existing list for something."*
  It is static because nothing exists yet to call a member on, and a constructor will not do: it cannot answer with a reason, and the class it would make is hidden.
- `SymmetryAxes::Find` of case 4 became `Detect` with it: *"These need to be consistent."*
- **One step, not two.**  The user, 2026-12-29: *"I am wondering if the client code would be more readable if clients were forced to use the two step process 1) Create a (mamanged) StructureSymmetry\* from
  a Factory function, and then 2) run the find step."*  Ruled after a comparison of the two: *"Keep one step"*.  Whoever holds the object knows that the search succeeded, and no question on a face has to
  check it.
- **No `At` and no `Order`.**  No client of step 1 needs them.  The relaxation maps check their geometry with `LargestMiss`, and `NumOps` is the order.
- **The closure check** compares rotations and images of atoms, not translations, so it needs no tolerance on them.
- `UnitCell::DetectSymmetry(ops, tol)` is new: it hands over the cell's own atoms, which five clients did by hand.  `Lattice_3D::SymmetryUnder(ops)` does so at the tolerance of its own detection.

The code below is the draft's sketch; `src/Symmetry/StructureSymmetry.C` is what stands.

### The object

`StructureSymmetry`: a symmetry group together with the numbered atoms it moves.  The operations stand in its one implementation class, in `Imp/`, which no interface shows (as the realizations of `Group` do).
It is made once per geometry, where the group is chosen, and handed on instead of a list.

![who makes it and who holds which face](diagrams/structure_symmetry_design.svg)

```cpp
//! Which atom does each operation take each atom to?
class SymmetryRelatedAtoms            // today's class with its questions unchanged, turned into a face; LargestMiss moves to the other one
{ virtual size_t ImageOf(size_t op, size_t atom) const=0;  ...  virtual void Average(rvec3vec_t& perAtom) const=0;  ... };

//! Which moves of the atoms and the cell keep the symmetry?
class SymmetricMoves
{
    virtual rmat_t               Displacements() const=0;                                    // today's two free functions
    virtual std::vector<rmat3_t> Strains      () const=0;
    virtual double               LargestMiss  (const std::vector<rvec3_t>& positions) const=0;
};

//! A structure's symmetry group: for the code that chooses the group.
class StructureSymmetry : public virtual SymmetryRelatedAtoms, public virtual SymmetricMoves
{
    using Ptr=std::shared_ptr<const StructureSymmetry>;
    using Found=Outcome<Ptr,std::string>;
    static Found Find(A, species, fractional, ops, tol);                                     // as now; also checks once that ops is a group
    static Found Find(species, positions, ops, tol);                                         // a molecule

    virtual size_t Order() const=0;
    virtual Ptr    SpinPreserving    () const=0;                                             // subgroups: each is a new object
    virtual Ptr    WithoutTranslation() const=0;
    virtual Ptr    Keeping(const KMesh& mesh) const=0;
    virtual Found  Only(const std::vector<rmat3_t>& linearParts) const=0;                    // the stated subgroup
    virtual Found  At(A, positions, tol) const=0;                                            // the same group and atoms at another geometry
    virtual std::shared_ptr<const StarGroup> MakeStarGroup() const=0;
};
```

A subgroup keeps some rows of the table of images, so it needs no new search, and a subgroup picked by one of these rules is closed when the whole group is.

### Who holds what

| client | holds | today |
|---|---|---|
| `WyckoffMap`, `CellWyckoffMap` | `SymmetricMoves` | takes a list, calls `Find`, checks closure |
| +U k-sum completion, `FoldQMesh`, `FoldedMesh`, the fit samplers | `SymmetryRelatedAtoms` | the first two take a list and call `Find` |
| `Lattice_3D`, `SnapToSpaceGroup`, `MoleculeSetup`, `CrystalImposition` | `StructureSymmetry`: they choose or change the group | lists |
| density, mixers, raster ladder | `StarGroup`, as now | the same |

No client needs both small faces: the relaxation maps ask only for moves (their count of related sets has only a test as a client), and all the others ask only where atoms go.  That answers the user's first
question from the client's side: two faces, one class.

### One client worked through: the relaxation

```cpp
// now, in MakeSolidGeometryRun
const std::vector<Symmetry::SymOp> ops=setup->KeptOps(setup->lattice);
run.map=std::make_unique<const WyckoffMap>(ref, ops, 1e-4*aMax);          // which converts the positions, checks closure and calls Find

// then
const auto kept=setup->KeptSymmetry(setup->lattice)->At(*ref.cell, fractional, 1e-4*aMax);    // checked: Ok, or the refusal with its reason
run.map=std::make_unique<const WyckoffMap>(ref, kept.Value());            // takes a shared_ptr<const SymmetricMoves>

WyckoffMap::WyckoffMap(const PESGeometry& ref, std::shared_ptr<const Symmetry::SymmetricMoves> moves)
    : itsRef(ref), itsMoves(std::move(moves)), itsJ(itsMoves->Displacements()) { /* the start and the held origin, as now */ }
```

`WyckoffMap` loses its helper `RelatedAtoms`, the closure check and one constructor of two, and so does `CellWyckoffMap`.  Neither names an operation any more, nor imports `SpaceGroup` or `Fold`.

### The three questions that were open

1. **The atoms.**  The object knows which atom goes where, never where a mesh or a cell stands.  The ruling of 2026-11-22 stays: a symmetry source gives no geometry, the maker owns it (gate
   `MeshFactory.AStrainedCellsMakerBuildsOverItsOwnCellUnderTheReferencesOps`).  A client with a geometry of its own calls `At` with it and gets the object for that geometry, or the reason why the group
   does not fit.
2. **Several groups in one run**: several objects, all made from the detected one.

   ```
   detected (magnetic when there are moments), cut to the stated subgroup    -> relaxation
     |- Keeping(k mesh)                  = the imposed group                 -> mesh, spin pair
     |    '- SpinPreserving              -> density (StarGroup)
     '- SpinPreserving, WithoutTranslation                                   -> k fold, +U
   ```
   This is what `ResolveImposition` does today, with two of its rules kept as they are: the relaxation uses the group before the cut to the k mesh (on purpose, says `SolidSetup::KeptSymmetry`), and so does
   the fold of a crystal without moments, while that of a magnetic one comes after the cut.
3. **`StarGroup` and `Group`** are not faces of it.  `StarGroup` never needs the atoms and keeps its tables; the object makes it.  `Group` answers another question, before the run: what a structure
   allows, continuous rotations included.  `Structure::MakeSymmetry` returns it, and that is a tier-1 hub.  Neither changes.

### What it costs, and the smaller choice

- The two faces have one realization each.  They earn their place by what a client can see, not by a second implementation.  They also take `SymmetryRelatedAtoms` (13 users) off the painful corner; that
  alone would not be a reason.
- **The smaller choice**: leave the two modules as they are and only hand a `SymmetryRelatedAtoms` on instead of a list.  That gives most of the gain.  But the subgroups and `At` then join a class that 13
  others use, though only the few that choose a group need them.  So the draft prefers the faces.
- Not a gain in speed: the search is cheap.

### Steps, each to be decided when it comes

1. **BUILT 2026-12-29.  The object and the two faces**: the relaxation maps, `SolidSetup::KeptSymmetry` and `DetectedSymmetry` (were `KeptOps` and `DetectedOps`), `FoldQMesh`, +U, `SiteRotations`,
   `SnapToSpaceGroup`, `SymmetryAxes`, and the two searches in `MeshFactory`.  No number moved (518 tests compared).  42 production files outside qcSymmetry name `SymOp`, against 47 before.  The
   relaxation maps have no tolerance of their own any more: the starting geometry may be off by the detection's 1e-4 of the longest lattice vector, as real runs already stated.
2. **BUILT 2026-12-29.  The subgroups** (case 5, and most of 7): see case 5 above.
3. **The mesh** (cases 6, 8, 9, 10): `SymmetrySource` hands on the object, and a class for points joins it.  Most of the lists on interfaces are here: `MeshFactory`,
   `MeshMaker`, `SymmetrizeMesh`.  DRAFTED 2026-12-30: the last section.
4. **The stream fold and the orbitals' images** (cases 12 and 14) stay apart: they call back into a basis.

No step up to 3 is seen to need a change of a tier-1 hub.

**Ruled** (user, 2026-12-30: *"Yes to both"*): the four questions at the end of the last section, all as recommended.

## Step 3, the mesh: the design, landing 3a built

The user, 2026-12-30: *"Yes, tell lane B to start the mesh design."*  Written on 0fcb7a5e4.  It covers cases 6, 8, 9 and 10, and the part of case 7 that is the mesh factory's.

**Landing 3a is built (2026-12-30).**  The user: *"Yes to both, tell lane B to start 3a."* (the averages move into qcSymmetry, and a point without an image is an error), and on the class: *"let's keep it
concrete for now."*  First the count with the old code: 131 imposed meshes, in the short tests and 14 long ones of crystals, and not one point without an image.  What came out otherwise than drafted:

- **`SymmetryRelatedPoints` has four more members**: `NumOps`, `SizeOfSet`, `SumOverSets` (the weights of the representatives), `ToAllPoints` (a value per set, given to each point).
  `FoldedMesh` needs them once it no longer sees the sets.  The class is a partition of the module `StructureSymmetry`: only the hidden class behind that face may make one, and a friend must be of the same module.
- **A crystal's fold asks for the group at any distance of the atoms**, on a raster and on an atom-centred mesh alike, not at the detection's tolerance (point 2 below).  The atoms take no part in the fold, and the maker
  does not know the run's own tolerance: a run that states a looser one would have been refused.  The atom-centred mesh still makes its own check, at 1e-6 of the longest edge.
- **`FoldByImages` went.**  The molecular mesh was checked by one search over all points and folded from its result.  Now the sorting is the check.
- **The check that the weights agree** compares each point with the representative of its set, not with all its images.  So `orbitWeightSpread` in the report may differ in size (by at most a factor 2).
- **The site partition's message** for a raster that does not have the symmetry says "operation 3 (translation ...) takes 210 of the 3375 points to a place where there is none".
- `UnmatchedCounts`, `Symmetrize` and `FoldMesh` stayed for 3c.  Only tests called them, and they left with the second review round.

### What the mesh asks of symmetry today (written before 3a)

A list of operations goes from setup through the Hamiltonian factories to the mesh factory.  It stands in 26 places on six interfaces (`MeshFactory` 11, `Maker` 7, `SymmetrizeMesh` 4, `Imposition` 2 of its 5,
`XCQuadrature` 1, `TermFactories` 1).

| what is done with the list | where | way |
|---|---|---|
| hold it, hand it on, count it | `SymmetrySource` and its five classes, `XCQuadrature`, `MoleculeCalculation::FoldAudit` | hand on the group |
| is this the same group? | `QuadratureDifferences` (counts the spin), `SiteAngularSetMemo` (does not): two functions, both called `SameOps` | MOVE, one rule |
| fit it to the atoms the mesh is built over | `BuildSiteAngularSets`, `MakeSitePartition`, `InvariantMolecularMesh` | asked already (steps 1 and 2), but from a list each time |
| add the missing images to a raster | `MakeInvariant`, with a point search of its own | MOVE |
| sort points into sets that go into each other | `FoldOrbits` (crystal), `MakeFoldedMesh` (molecule), `MakeSitePartition`: three ways in | ASK |
| find the points that a spin flip leaves in place | `FoldOrbits`, a second pass over all points | with the sorting |
| average a density, a spin density, gradients over those sets | `FoldedMesh`, which gets the sets, the spin actions, the flags, the rotations and the atoms as five separate arguments | MOVE |
| the axes and mirrors of an atom's own group, the images of a direction | `TryInvariantAngularMesh`, `StabilizerOrbitReps`, from bare matrices | ASK |
| does every operation leave the orbitals' products unchanged? | `RequireInvariantPairProducts` | MOVE: the group and `Representation` are both qcSymmetry's |

`FoldedMesh`'s constructor spends about 60 lines checking that its five arguments fit each other.  They do when one object makes them.

**Only tests call** `Symmetrize`, `UnmatchedCounts` and the four overloads that take a `SpaceGroup` in `SymmetrizeMesh`.

### The classes

The group theory under this step, and what it asks for after it, is in [SymmetryGroupTheory.md](SymmetryGroupTheory.md) (reviewed by the user, 2026-12-30).  It keeps 3a as drafted here.  3b becomes M2 there (built): `MeshSymmetry` holds two groups, the mesh's and the density's, in place of one and a flag; `WithAllImages` came with it from 3c; `WhyChanged` goes only in R5.  3c comes after the new library of M3.

![from the choice of the group to the folded mesh](diagrams/mesh_symmetry_design.svg)

(As drafted; what came out otherwise is said above.)

**`SymmetryRelatedPoints`** (new, qcSymmetry): the partner of `SymmetryRelatedAtoms` for a set of points.  It says which points the group takes into each other, and it averages values over them.  A plain class, not
a face: there is one way to do this, and `FoldedMesh` and the mesh factory are its only clients.

```cpp
class SymmetryRelatedPoints                 // made by StructureSymmetry::RelatedPoints only
{
public:
    size_t NumPoints() const;
    size_t NumSets  () const;                                       // how many sets of related points
    const std::vector<size_t>& Representatives() const;             // one point of each set, ascending
    size_t RepresentativeOf    (size_t point) const;
    size_t OpFromRepresentative(size_t point) const;                // numbered as in SymmetryRelatedAtoms
    bool   FlipsSpin           () const;                            // does any operation?
    bool   IsFixedByAFlip      (size_t point) const;                // the spin density is zero there

    void Average         (rvec_t& values) const;
    void AverageSpin     (rvec_t& rho, rvec_t& m) const;            // m changes sign under a flip
    void AverageGradients(rvec3vec_t& up, rvec3vec_t& down) const;
};
```

**`StructureSymmetry`** gets six members:

```cpp
    //! The same group on these atoms: another geometry, or another cell with the same symmetry.  Fails when they do not have it.
    virtual Detected At(const rmat3_t& A, const std::vector<int>& species, const std::vector<rvec3_t>& fractional, double tol) const=0;
    //! The same operations, in the same order, the action on the spin included?
    virtual bool SameOperations(const StructureSymmetry& other) const=0;
    //! The points sorted into sets.  Fails when an operation takes a point to where there is none, and says which operation, its translation, and how many points.
    virtual Outcome<std::shared_ptr<const SymmetryRelatedPoints>,PointsMissed> RelatedPoints(const std::vector<rvec3_t>& points, double tol) const=0;
    //! The points with every image that is missing, the weights shared out over the images.
    virtual WeightedPoints WithAllImages(const std::vector<rvec3_t>& points, const rvec_t& weights, double tol) const=0;
    //! The directions seen from an atom, under the operations that keep it in place.
    virtual SiteDirections DirectionsAbout(size_t atom) const=0;
    //! Empty when every operation leaves the matrix M over these functions unchanged; else the operation, and by how much.
    virtual std::string WhyChanged(const Representation<double>& functions, const rsmat_t& M, double tol) const=0;
```

Points are given as `Detect` received the atoms: along the lattice vectors, or Cartesian for a molecule.  So the mesh code still turns its points into fractions with its own cell.

**`SiteDirections`** (new, small): `Images(direction)`, `Axes()` (each with whether it is the normal of a mirror) and `Representatives(directions, tol)`.  The choice of the directions, the spherical harmonics
and the solve for the weights stay where they are: that is quadrature.

**`FoldedMesh`** (qcMesh) becomes a mesh and a `SymmetryRelatedPoints`, checked to have the same number of points, with the atoms where the mesh has a block for each.  Its public questions keep their names, so
the samplers, the delta fits and the Coulomb code do not change.  `GetFold()` and `GetSpinOps()` go: only `IntegrationTests/GPW/MnO.C` reads them.  `CanSymmetrizeVectors()` then always answers yes; it goes in
3b, with the one check in the gradient sampler that asks it.

**`MeshSymmetry`** (qcMesh), a plain record in place of the face `SymmetrySource`:

```cpp
struct MeshSymmetry {Symmetry::StructureSymmetryPtr group;  bool averagesDensity=false;};     // no group: the plain mesh
```

Once the list is an object, every class behind that face holds one pointer and one bool: `NoSymmetry`, `InvariantOnly`, `FlippedFold`, `MolecularPointGroupSource`, and that part of `CrystalImposition`.  All five
become one line each.

### Who owns what

- **The maker still owns the geometry** (ruling of 2026-11-22).  It gets the group as setup found it and asks for the same group on its own atoms with `At`, before anything else.  The test
  `MeshFactory.AStrainedCellsMakerBuildsOverItsOwnCellUnderTheReferencesOps` stays.  `At` was in the first draft and had no client then; this is the client.
- **A molecule** goes through `SymmetryAxes::Detect(atoms, group)`, which takes the object in place of the list.  Both are in qcSymmetry, so it reads the operations through a private door, one friend.
- **The molecular mesh keeps its radial compression** and passes the compressed points.  Its check that the weights agree compares the points of each set, so the table of all images does not leave qcSymmetry.
- **Rule for "the same place"**: the nearest point within the tolerance, as now.  The code moves, it is not rewritten.

### Hub faces

None changes, by the text in `scripts/hub-interfaces.snapshot`.  It names `FitQuadrature = qcMesh::FoldedMesh` twice, and that class keeps its name.  It names neither `MeshMaker`, `SymmetrySource` nor
`CrystalImposition`.  The operations that still stand on hub faces (`SymmetryImposition::SpinPairOps`, `Representation::Image`) belong to step 4.  The Python binding names none of these classes.

### What could move numbers

None should move.  These are the places where one could, and what the draft does about it:

1. **A point without an image.**  Today a crystal's fold skips it in silence.  With `RelatedPoints` it is an error.  No production mesh should have one, but that is not measured.  So the first act of
   landing 3a is to count them over the short tests with the old code.  (Counted: none.)
2. **A raster under an imposed group** does not check the atoms today; an atom-centred mesh does, to 1e-6 of the longest edge.  At that tolerance a crystal which is symmetric only to the detection's 1e-4
   would be refused on a raster, where it runs now.  So the raster uses the detection's tolerance.
3. **The order of the operations** decides which one is written down for a point, and the order of sums.  The object keeps it.
4. **The rotations** are formed as A W A^-1 on the maker's own cell, the same formula as now.
5. **A molecule's operations** are handed on as the search found them, not as sharpened on the atoms.  Sharpening twice could move the last digit.
6. **A free run on a crystal with a raster** passes the detected group through the check that it is a group.  Today only the atom-centred mesh does.
7. **`WhyChanged` for a molecule** must hand the orbitals the operation without a translation, which is how their own list is written.  The object holds operations about the centre of the atoms.  Without this the
   check would refuse every folded molecule away from the origin.
8. **Time**: a memo of angular rules ignores the spin when it compares groups, and the one rule will count it.  Within one run the group is the same object, so no rule is built twice.  To be confirmed by the
   count on LiCoO2, where one build took 31 s on one core.

### The landings

Each one stands alone, with its own check that nothing moved.

| | what | files | tests that notice a planted error |
|---|---|---|---|
| **3a** | `SymmetryRelatedPoints`, `RelatedPoints`; `FoldedMesh` built from it; the three ways of sorting become one | qcSymmetry, qcMesh, qcStructure | an operation left out of the sorting; the nearest point replaced by the first; a flip not counted; a gradient turned the wrong way round; the sign of m lost; a missing image passed over |
| **3b** | the group handed on: `MeshSymmetry`, `At`, `SameOperations`, `WhyChanged`; all 26 lists go | the same, Hamiltonian, Calculation, one line in `BasisSet/Lattice/Imp/BasisSet.C` | the maker uses the group on the reference cell; equality without the spin, or without the translation; `averagesDensity` turned round; the molecule's translation kept in `WhyChanged` |
| **3c** | `WithAllImages`, `SiteDirections`; the functions that only tests call go | qcSymmetry, qcStructure | a weight not shared out; a mirror taken for an axis; an axis in one sense only |

- **After step 3** the mesh code names no operation.  About 10 of the 41 files outside qcSymmetry that name `SymOp` leave the list.  Left are the stream fold, the orbital images, the CIF reader, the response
  code and the detection.
- **Tests that change**: `FoldedMeshUT` makes its folds by hand and will ask a group for them.  Three of its tests check that pieces which do not fit are refused; those that can no longer be written are
  named in the landing's note.  `SymmetrizeMeshUT` uses `UnmatchedCounts` as its measure and will use `RelatedPoints`.
- **Check of each landing**: the short tests against main at 1e-10, and `panel|periodic` for 3b, which touches Calculation.

### Other lanes

- **3a meets nobody.**  Neither lane S nor lane H changes a file in the three libraries.
- **3b meets both.**  Lane S's stage B changes the factories of the fitters and samplers, which are called in `Hamiltonian/Internal/Imp/TermFactories.C`; lane H has changed `MoleculeCalculation.C` and the tests
  of `MoleculeSetup`.  So 3b waits until both are on main.  Its one line in qcBasisSet clears the mesh's operations for a plane-wave basis.
- `DeltaFit_IBS.C`, which lane S has open, reads `NumSpinOps()` for a report line.  That member stays.

### Questions for the user

1. **Averaging values over related mesh points: should that code move from `FoldedMesh` into qcSymmetry?**  Recommended: yes.  It needs the operations and plain numbers, nothing of the mesh.  The other choice
   is that qcSymmetry only sorts the points, and must then give out the rotations and spin actions for the averaging.
2. **Replace `SymmetrySource` and its five classes by a record with two members?**  Recommended: yes.  They would all hold the same two things, so the face hides nothing.
3. **When an operation takes a mesh point to where there is no point, stop with an error?**  Recommended: yes, after counting that no test does it today.  The average over such a set is not a true
   symmetry average.
4. **Take the directions about an atom (landing 3c) in this step too?**  Recommended: yes, last.  It is the smallest gain, since only bare matrices travel there, but it lets the test-only functions go.

## The chart after 3a, and one proposal per class (2026-12-30; for the user's decision, no code)

User: *"Once the four-library arrangement is established (after step 3a) then we need to go back to reviewing qcSymmetry, starting with what the AI diagram looks like."*

![qcSymmetry: abstractness against instability](diagrams/qcSymmetry_main_sequence.svg)

Drawn on 334c6218f (3a and lane S's stage B, on their way to main); the one before is of 2026-12-29 (64443c509).  45 classes against 44.  `class-chart` did not read module partitions, so it had left out the new class; that is
mended.

**What moved**, in brackets (used by, uses):
- `SymmetryRelatedPoints` (5, 0): new, from 3a.  Concrete and used by five, so it sits in the far corner, as was accepted with *"let's keep it concrete for now"*.
- `StructureSymmetry` uses four classes, not three: it makes the new one.  `PointIndex` is used by two, not one: the new sorting is in the library, the old users are still outside.
- `BlockedMatrixOf` 21 to 23 and `Symmetry` 147 to 148: lane S's work, not 3a.  Nothing else moved.

**The classes half the plane or more from the line.**  "Changes with" names a landing that is already decided or proposed and rewrites the class anyway.

| Class (used by, uses) | What it is, and for whom | Proposal | Changes with |
|---|---|---|---|
| `SymmetryRelatedPoints` (5, 0) | points sorted by symmetry; the folded mesh and its maker | stay concrete (ruled).  Make its file a module of its own, not a partition: the friend goes if its constructor takes what the maker computed | 3c |
| `SpaceGroup` (5, 0) | finds a crystal's operations; `UnitCell`, `Lattice_3D`, the snap, the CIF reader | **behind a face**: most callers take its list only to hand it to `StructureSymmetry`.  Let `StructureSymmetry` be detected from the cell in one step; then Internal | cases 8 and 15 |
| `Generator` (4, 0) | one operation or a family, as a question to a group | **Internal**: outside the library nobody makes one; callers ask `Contains` of another group | |
| `PointIndex` (2, 0) | finds the nearest point; the mesh factory, for directions of angular rules | **Internal** when the directions are asked of the symmetry | 3c |
| `Stabiliser` (4, 0) | which operations leave a set's functions unchanged; `IdentityRepresentation` and three kinds of basis set | stay; `OwnGroup` on the hub would answer the same | M4 (a hub ruling) |
| `StarTable` (5, 0) | the coefficients of a star average; `StarGroup` and two fields | stay: it is how a field averages its own values without seeing an operation | |
| `StarGroup` (15, 3) | averages a field over a group; densities and their fitters | stay: it answers a question and shows no operation | |
| `IsotypicDecomposition` (2, 0) | finds irreps in a list of matrices; +U only | stays; since R2 it shares `FindIrreps` with `IrrepBlocks` | |
| `Irrep` (90, 1), `Orbital_QNs` (9, 2) | keys: the name of a block, of a level | stay: values, with nothing to hide | |
| `tBlockedMatrix` (18, 0), `BlockedMatrixOf` (23, 1), `tBlockedMatrixBuilder` (8, 1) | a matrix stored by block | stay: values | |
| `Symmetry` (148, 0) | the face of a label.  Half its functions have a default | stay: the defaults hold for most families | |
| `UnitQN` (6, 1) | the label of no symmetry; six places in the basis sets and the Hamiltonian's factory write `new UnitQN` | **Internal**: `UnitFactory()` makes the same label already | |
| `Molecule::Irrep` (1, 1) | a molecule's label; one basis set | stays; since R2 it holds its number of partners and a key for any finite group | |
| `CartesianLMultipletRep`, `SphericalLMultipletRep` | how the functions of one l mix under a rotation | **Internal** since 2026-12-31: `CartesianRepFactory` and `SphericalRepFactory` make them behind the face `LMultipletRep` | |
| `SphericalSpinor` (6, 1) | the face of a relativistic label.  Outside the library most use only its arithmetic, j and l from κ | **split**: the arithmetic becomes free functions, the face stays | |
| `IdentityRepresentation` (11, 2) | for sets that the operations leave unchanged; most basis sets | stay.  With partners it is no longer true of every molecular block | R3, R4 |
| `Invariant` (4, 2) | the rule "each block with itself"; the response | stay: it is named only where it is made | |
| `MeshShift` (7, 3) | a wave vector between two points of a k mesh; the response | stay: its two faces exist, and who names it needs the mesh | |
| `GIndexSpace` (1, 1) | a list of G vectors under a group; one field class | stay: it keeps the rule for moving a G vector in one place | |

**Modules without a dot** have only functions or plain data:

| Module | Proposal | Changes with |
|---|---|---|
| `Lattice_3D.Fold` | three imports are left over since 3a: `PWTerms.C`, `DensitySampler.C`, and `Fit_Types.C`, which hands it on to 16 files.  None of the three names anything of it any more (read, not yet compiled).  **Delete them first**; an edit of `Fold` recompiled 527 files.  **Internal** after 3c, when the little group of the response (case 7) also asks the symmetry | 3c |
| `Lattice_3D.BZReduction` | **split**: its result `IBZMesh` stays public, `ReduceToIBZ` becomes Internal; only `StructureSymmetry` calls it | |
| `Labels` | **Internal**: outside the library only tests use it | |
| `CharacterTable`, `AbelianGroup`, `SALC` | gone with R2, for `SortingGroup` and `IrrepBlocks`; `PointGroup` is **Internal** since R1 | |
| `SymOp`, `Spin`, `Factory`, `OperationRep`, `BlochOperationRep`, `BandPathHPKOT` | stay | |

**Decided** (user, 2026-12-30: *"Yes, all of them"*, to: *"Shall lane B do the small qcSymmetry clean-ups as the first review round"*).  After M1 to M3: the three imports go; `Labels`, `UnitQN` and `Generator` become Internal;
`BZReduction` is split.

**Built** (the first review round):
- **The imports.**  `PWTerms.C` and `DensitySampler.C` no longer import `Fold`, and `Fit_Types.C` no longer hands it on.  This tidies the names; it does not yet save recompiling: an edit of
  `Fold` still reaches 573 files (`scripts/import-blast`), 564 of them through `SymmetryRelatedPoints`, which holds a `Fold` in its interface.  3c changes that class, and is the place to end it.
- **`Labels` and `UnitQN`** are `qchem.Symmetry.Internal.Labels` and `qchem.Symmetry.Internal.Unit`.  Everything outside the library, tests included, asks `UnitFactory()` for the label of no symmetry.
- **`Generator`** has a module of its own, `qchem.Symmetry.Internal.Generator`; it was part of `qchem.Symmetry.Group`.  `Group::Contains(const Generator&)` stays public, because the kinds of group implement it, but a
  caller outside asks about another group: "all rotations about this nucleus" is `PointRotationGroup(nucleus, tol)`.  The sample of `Group` shows it.
- **`BZReduction`** is split: `qchem.Symmetry.Lattice_3D.IBZMesh` holds the result, `qchem.Symmetry.Lattice_3D.Internal.BZReduction` makes it.  `StructureSymmetry::IrreducibleKPoints` is the only way to it from outside.

**Built** (the second review round, five steps, 2026-12-31).  Order of the controller, 2026-12-31: *"Go: all five steps, one landing"*.
- **Mesh points.**  `SymmetryRelatedPoints` is a module of its own.  Its interface holds no `Fold` and has no friend: the constructor takes the sets that a search found and throws when no group makes such sets.  `Fold`
  is Internal, and so is everything that only it needs.  `SymmetrizeMesh.C` lost six functions that only tests called; the check that a list is a group stands with `Group`.
- **One search for the nearest point.**  There were three (`PointIndex`, a second one for a cell that repeats, a third for a set that grows), written for three uses with one rule.  Now `PointIndex` does all three.  It is as fast as the
  first on an atom's mesh, and on a uniform mesh in a cell three times as fast as the second (91125 points, 48 operations: 1.0 s against 3.2 s; a shared machine, so to a tenth or two).
  With it went the separate search for the points that a flip leaves in place: the sets already say it.
- **The two spins.**  `SymmetryImposition` gave its two readers a list of operations; it gives them a `SpinPairGroup`, which averages the two density matrices, as `StarGroup` averages a field.  Matrices of different sizes are refused by
  name; that was an `assert`, dead in the builds we run.
- **A grid** (case 11).  How an operation moves the points of a uniform grid was written out in `Fold` for k points and in the plane-wave fit for voxels.  It is one function now, and `GridIndexSpace` stands beside `GIndexSpace`.
  The plane-wave raster names no matrix any more.
- **Tidying.**  How a `Group` is stored is out of its public part.  The bodies of `Stabiliser` and `MonomialRepresentation` are in `Imp/`.  `SameSpatial` stays in the interface of the hub: it is declared `inline` there, and to change that is
  a change of the hub.

`SphericalSpinor`, the two rotation classes and `SpaceGroup` have a page each, next section.

## Three designs for the user, one page each (2026-12-30)

**Decided 2026-12-31.**  Design 1 is not adopted.  Design 2 is approved and grew by two questions.  Design 3's end state is approved; its page is rewritten for it, and its four questions are decided.

Each page: what is wrong, who uses it, the face, the cost, and whether R1 or R2 replaces it anyway.  They do not depend on each other.  In short:

| | What changes for a caller | Production files touched | Can a number move? | R1, R2 |
|---|---|---|---|---|
| 1. `SphericalSpinor` | j and l of a κ are plain functions; the class is out of sight | 7 | no | do not touch it |
| 2. The two rotation classes | three functions make one; the classes are out of sight | 4 | no | R2 uses them as they are |
| 3. `StructureSymmetry` detects | a crystal or a molecule gives its symmetry in one step; `SpaceGroup` and `PointGroup` are out of sight | about 17 | no; a warning about a CIF file can | it does R1 |
| 4. Sorting a molecule ✅ 2027-01-01 | `SortingGroup` and `IrrepBlocks` replace `AbelianGroup`, `CharacterTable` and `BuildSALCs`; any point group | 9 | I expect no | it IS R2 |

### 1. `SphericalSpinor`: not adopted

**The user, 2026-12-31**: *"let's lets handle all the irrep types not just SpericalSpinor"*, and *"I think refactoring SpericalSpinor in isolation right now is a mistake."*  All labels get one design, after the operations are
encapsulated: row V-IRREP-LABELS in `OOD-SOLID-Cleanup.md`.  Until then `SphericalSpinor`, `Spherical`, `AtomicSymmetry` and their static functions stay as they are.  New code writes m_l, m_s or m_j, never a bare m.  What follows is
evidence for that row, not a plan.

**What it is.**  The abstract label of a relativistic atom's level, named by κ.  Two private classes derive from it.  It also carries four static functions of plain numbers: j and l from κ, and κ and j from l and the spin.

**Who uses it**, outside qcSymmetry:
- Production, only the four static functions, never the class: `AtomDirac_EC.C`, and in qcBasisSet `RKBL_Angular.C` with its `Imp`, `RelWigner3j.C`, `RelAngularIntegrals.C`.
- Production, reading a label: `RKBL_Angular` calls the free functions `Getκ` and `Getmjs`.  They take any label and stay.
- Tests: `SymQN.C` (the static j).  `A_DHF.C` calls `Getκ`.  Samples: `Spherical.C` (the static j).

**What is wrong.**
1. Whoever wants j(κ), one line of arithmetic, imports the labels of all atoms and names an abstract class.
2. **κ = 0 is no level, and nothing says so.**  l(0) is -1 in an unsigned number, so 18446744073709551615, and j(0) is -0.5.  The class makes a zero itself: κ(l=0, s=-½) = 0.  Its one caller tests for it by hand.
3. The class has `Getmls()`, the list of m, and answers with an empty list ("stub").  A spinor has m_j, not m.  An empty list means "every m" to `AtomCalculation::LevelPartners`, so a relativistic level is said to have the
   partners -l..l.  Found by reading; its callers are tests and the GUI.  `MakeOrbitalField`, beside it, does refuse a relativistic atom.
4. Three files cast to `AtomicSymmetry` by hand where `Getl` does it: `PseudoAtomOrbital.C`, `gth2upf.C`, the test `ValenceBasisGen.C`.

**The design.**
```cpp
export module qchem.Symmetry.Atom.Kappa;       // imports no label
export namespace qchem::Symmetry::Atom
{
constexpr size_t   lOf(int κ);                 // throws std::invalid_argument for 0
constexpr double   jOf(int κ);                 // the same
std::optional<int> κOf(size_t l, double s);    // s = ±1/2; empty for l=0, s=-1/2: there is no such level
}
```
- j from l and s goes: it is `jOf(κ)`.
- `AtomicSymmetry`, `Spherical` and `SphericalSpinor` move to the Internal module where their derived classes are.  What stays public in `Spherical.C` is what callers use: `Getl`, `Getmls`, `Getκ`, `Getmjs`.
- `Getmls` moves from `AtomicSymmetry` down to `Spherical`.  Asked of a spinor it throws `FaceMissing` with the label's name, as `Getκ` already does for a non-relativistic label.  `LevelPartners` then has to say what a relativistic level
  has: it throws, with the reason that `MakeOrbitalField` gives.

**The smaller choice**: only the new module, the classes stay public.  It mends 1 and 2, not 3.  Not recommended: once the arithmetic is out nobody outside needs the class.

**Cost.**  Seven production files: the five above, `AtomCalculation.C` and `PseudoAtomOrbital.C`; the program `gth2upf`; two tests; the sample is split in two.  Four of the files are in qcBasisSet (Radial).  No hub.  The GUI's binding needs no
edit; its "partners" of a relativistic level become an error, which lane G should know.  The check on κ is one compare, in a branch that is there already.  An edit of the arithmetic would recompile a handful of files, not 43; that is small
either way and not the reason.

**R1, R2**: no.  They are about molecules.

### 2. `CartesianLMultipletRep` and `SphericalLMultipletRep`

**What they are.**  How the functions of one l on one atom mix under a rotation: one class for x^a y^b z^c, one for the real spherical harmonics.  The face exists, `LMultipletRep`, and everything after the construction uses only the face.

**Who uses them**, outside qcSymmetry:
- Production, four places, each time to make one and store it as the face: `PG_Cart/Imp/Symmetry.C` (Cartesian), `PG_Spherical/Imp/Symmetry.C`, `SphericalLatticeView.C`, `Hubbard.C` (spherical).
- Tests: `Hubbard.C`; in qcSymmetry `M_CartesianRep`, `M_SphericalRep`, `M_SALC`, `OperationOnFunctionsUT`, `IsotypicDecompositionUT`.
- Samples: `CartesianRep`, `SphericalRep`, `LMultipletRep`, `OperationRep`, `BlochOperationRep`, `SALC`.

**What is wrong.**
1. The callers depend on two classes and need neither.
2. **An incomplete list gives a wrong matrix, without a word.**  A rotation takes xy into x² and y² too.  When the caller's list lacks one of them, the Cartesian class drops that term.  All production callers give complete lists, so this is a
   trap and not a wrong number today.
3. That the harmonics are independent is checked by an `assert`, which is dead in the builds we run.
4. Two of the three spherical callers pass `Math::SphericalLMultiplet(l)`: they mean "the harmonics of this l" and have to know where to get them.
5. The matrix that belongs to the functions, not to the rotation (a small inverse), is computed again for every rotation.

**The design, approved 2026-12-31** (*"Yes, go ahead"*; and for the two questions *"Yes, do it together with the maker functions"*).  Three functions beside the face, in `qchem.Symmetry.Molecule.LMultipletRep`, named as the library names its
other makers (`UnitFactory`, `ΩFactory`):
```cpp
using lrep_t=std::shared_ptr<const LMultipletRep>;
lrep_t CartesianRepFactory(const std::vector<Math::Monomial>& functions);   // all (l+1)(l+2)/2 of one degree, in any order
lrep_t SphericalRepFactory(const Math::HarmonicC2S& functions);             // 2l+1 independent ones, in the caller's order and signs
lrep_t SphericalRepFactory(int l);                                          // those of Math::SphericalLMultiplet(l)
```
- They throw `std::invalid_argument`, naming what is wrong, when the list is not complete, mixes degrees, repeats a function, or holds functions that are not the harmonics.  The check runs once, when the object is made.
- The two classes become Internal, and the spherical one keeps the inverse from its construction.
- The samples of the two classes become one, the sample of `LMultipletRep`.

**Two questions in place of `Monomials()`.**  The user on what the callers did with the list of monomials: *"ok but what operations is the client doing with those functions? and why can't the client code ask LMultipletRep to do those
operations."*  There were three callers:

| Caller | What it did with the list | What it asks now |
|---|---|---|
| `BuildCartToSphere` (`SphericalLatticeView.C`) | looked up each term of each harmonic, and checked that the list is complete | `Harmonics()`: the matrix that makes the harmonics out of the functions |
| the basis report (`FunctionLabels.C`) and the +U slot table (`Hubbard.C`) | wrote a name for each function, by two rules: one d function was "Y2" in the one and "z2" in the other | `Names()`: one rule, which says what the function is, whatever its place in the list |
| `Hubbard.C`, choosing a manifold | asked whether it was empty, to learn that the functions are harmonics | `nComponents()==2l+1` |

The view keeps passing s and p functions through as they are: a basis has x, y, z, the harmonics come in the order y, z, x.

**Cost.**  Five production files; four are in qcBasisSet, three of them in Gaussian, where lane H works.  No hub.  Numbers: the inverse is the same arithmetic
in the same order, so none should move.

**Built 2026-12-31.**
- The inverse kept from the construction gives the same bits: old and new matrices agree in 2400 comparisons, l = 0 to 5, both kinds.
- The report names a spherical d function "z2" where it said "Y2".  The +U table is unchanged up to l = 3; above it a name reads "m_l=-2", not "m-2".
- `MakeSphericalLatticeView` no longer refuses a basis that is spherical already: such a set answers `Harmonics()` too.
- The check found a fault on its first day: an SP contraction was handed out as one set of l = 0 (`OpenWork_History5.md`, "The multiplets of an SP contraction").
- Tests: `LMultipletRep.*` (5), `FunctionLabels.AFunctionIsNamedForWhatItIs`, `Hubbard_U.ACartesianDSetIsNoManifold`, and two for SP.

**R1, R2**: not replaced.  R2's builder takes the matrices that these classes make, through `BuildOperationRep`.  R2 will ask for them for more operations than eight, so the check and the kept inverse are worth having before it.

### 3. `StructureSymmetry` detects the symmetry: crystals, molecules and atoms

**Decided by the user, 2026-12-31**, for crystals and molecules in one step: *"Your StructureSymmetry plan looks good.  Regarding Infinite groups, those are defined by generators instead of trying to list sym ops."*
Before that: *"let's try and use the word "detect" rather than "find" in the code"*, *"if SpaceGroup group goes internal, then so should the corresponding classes for molecules and atoms"*, and *"Yes let's do molecules at the same time.  But I want get
a clear picture of where we are going."*  This page is the design.

**Built 2026-12-31**, as this page has it.  What is different or was added:
- The moments are the LAST argument of `Detect` and of `UnitCell::DetectSymmetry(tol, moments)`, with none as the default: an empty list in the middle could also mean the overload that is given operations.
- `Lattice_3D::WithoutSymmetry()` is the group with the identity alone, for a run that keeps no symmetry.  It took a one-entry list before.
- `Lattice_3D` keeps what it detected, one per tolerance and moments, so two requests give the same object.
- The tolerance of the CIF check is `CrystalFiles::ImportOptions::symmetryToleranceAngstrom`.
- `scripts/audit-operations-of` (ctest `OperationsOfAudit`) holds the readers of the list to the two.
- The magnetic imposition's test no longer strips the spin from a list for its grey control: the lattice's group without moments has the same 24 operations.

**The end state.**

| | Crystal | Molecule | Single atom |
|---|---|---|---|
| Who detects the operations | `StructureSymmetry`, by a crystal search out of sight | `StructureSymmetry`, by a molecule search out of sight | nobody: the group is known in advance |
| Who keeps them | `StructureSymmetry` | `StructureSymmetry` | `Group`, as "every rotation about the nucleus" |
| What a caller writes | `cell.DetectSymmetry(tol, moments)`, `lattice.DetectSymmetry(moments)` | `molecule.DetectSymmetry(tol)` | `atom.MakeSymmetry(tol)`, as today |
| What goes away | `SpaceGroup` | `PointGroup`, as a public class | nothing |
| What stays public beside it | nothing | `AbelianGroup`, `CharacterTable` until R2, `SymmetryAxes` until R5 | `Spherical` and `SphericalSpinor`: labels, not groups |

**Infinite groups are defined by generators.**  Three of the four kinds of group are infinite.  Each is kept as what generates its infinite part, exactly, and a finite list for the rest:

| | Generators of the infinite part | The finite list |
|---|---|---|
| Crystal | the three lattice vectors | one operation per rotation and fractional translation |
| Atom | all rotations about the nucleus, the inversion included | nothing more |
| Linear molecule, two different ends (CO): C∞v | all rotations about the axis | E, and one mirror through the axis |
| Linear molecule, two equal ends (O₂, CO₂): D∞h | all rotations about the axis | those two, and each of them times the inversion |
| Any other molecule | none | every operation of its group: 24 for CH₄, 48 for SF₆ |

- **The library has most of this.**  `Group` keeps the crystal, the atom and C∞v this way, by the Internal record `Generator`.  D∞h is missing, and `Molecule::MakeSymmetry` uses none of it: it gives the abelian subgroup, D2h for O₂ and C2v for CH₄.  After this design
  it gives the molecule's own group, D∞h and Td.
- **A sum over operations needs a finite group**, for example the mean of a density over the images of a mesh point.  For a linear molecule the generators give one for any n: C_nv or D_nh.  n = 2 is the default, which is what every run uses today (C2v, D2h).
  `WithAxisOrder(n)` gives another, without a new search.  R2 will ask for n > 2 l_max, which sorts the orbitals as the infinite group does.
- **For the atoms n = 2 is already exact**: a half turn cancels every force and every displacement across the axis, as all the turns together do.

**What a caller looks like.**
```cpp
// a crystal: before
auto symmetry = at.SymmetryUnder(spins.empty() ? at.GetSpaceGroup().Ops() : at.ShubnikovOps(spins));
// a crystal: after
auto symmetry = at.DetectSymmetry(spins);

// a molecule: before
std::vector<SymPoint> pts;
st.ForEachSite([&](int Z, const rvec3_t& R, bool){ pts.push_back({Z, R}); });
auto name = DetectPointGroup(pts, tol).symbol;
// a molecule: after
auto name = molecule.DetectSymmetry(tol)->PointGroupName();
```

**What is added to `StructureSymmetry`.**
```cpp
//! The symmetry of a crystal: every operation that takes each atom to within tol bohr of one of its species and, where there are moments, keeps or reverses them all.
//! moments: 1, -1 or 0 per atom; empty for none.
static StructureSymmetryPtr Detect(const rmat3_t& A, const std::vector<int>& species, const std::vector<rvec3_t>& fractional, double tol, const std::vector<int>& moments={});
//! The symmetry of a molecule: every operation about the centre of the atoms.  Of a linear one, those with half turns about the axis.
static StructureSymmetryPtr Detect(const std::vector<int>& species, const std::vector<rvec3_t>& positions, double tol);

virtual std::string PointGroupName() const=0;              // "C2v", "Td", "D∞h"
virtual GroupPtr    MakeGroup(const GroupTolerance&) const=0;   // the whole group, by its generators where it is infinite
virtual StructureSymmetryPtr WithAxisOrder(int n) const=0; // a linear molecule's finite subgroup with n turns; throws for any other structure
```
- **One rule for a nearly symmetric geometry.**  The tolerance is halved until the operations are a group and move the atoms as one.  Crystals have this rule today, in `UnitCell.C`; molecules get it too.
- `Structure::MakeSymmetry` keeps its signature.  For a crystal and a molecule it becomes `DetectSymmetry` and then `MakeGroup`, so there is one search for each.
- **The `Detect` that is given a list stays for now.**  `SymmetryAxes` and the abelian subgroup need it until R2 and R5.
- **A molecule of one atom is still not an `Atom`.**  It keeps today's D2h: such a run is there to show shapes that break the symmetry of the sphere, and a test holds it to that.

**What becomes of each piece.**

| Today | Then |
|---|---|
| `SpaceGroup::Detect`, `DetectWithin` | one Internal function, in bohr |
| `SpaceGroup::Ops`, `Order` | gone; `NumOps()` for the count |
| `AtomSite` | moves to `CrystalIdentifier`, its other user |
| `UnitCell::DetectSpaceGroup`, `Lattice_3D::GetSpaceGroup`, `ShubnikovOps`, `SymmetryUnder` | `DetectSymmetry` |
| `DetectPointGroup`, `PointGroup`, `ClassifyTop`, `InertiaTensor` | Internal; callers read only the name of the group and of its abelian subgroup |
| `FindRotationAxes`, `FindMirrorPlanes`, `FindImproperAxes` | Internal, `Detect...`; no production caller outside the library |
| `SymPoint`, `Centroid`, `AbelianOpsInFrame` | move to `AbelianGroup`, whose callers use them |

**R1 is then done.**  R1 in [SymmetryGroupTheory.md](SymmetryGroupTheory.md) B4 is "every operation of any point group"; this design needs that list for `MakeGroup`.  What a run imposes on a molecule does not change: the abelian subgroup, until R2 and R3.
It also closes the OpenWork row "A molecule's FULL point group as a `Group`".

**What could move a number.**  I expect nothing in a run.  Orbitals and meshes still take their operations from `AbelianGroup`.  What can change:
- a molecule's group in a refusal message reads "D∞h" where it said "D2h (abelian subgroup of D∞h)";
- a nearly symmetric molecule whose operations do not form a group gets the name of a smaller group;
- the check of a CIF file, if question 4 is answered with a length.

The check that a grid or a fit has no more symmetry than the structure then compares with a larger group.  It admits what it admitted: it asks a molecule only about the identity, all rotations about a point, and a lattice.

**Cost.**  No hub, one landing, the full tests.
- Production files outside qcSymmetry: about 10 for crystals (8 in qcStructure, 2 in qcCalculation) and about 7 for molecules (`Molecule.C`, five in qcCalculation, one import in `PG_Cart/Symmetry.C`, lane H's library).
- Tests: about 40 files, most by a changed import or call.
- The binding calls `DetectPointGroup` and `SpaceGroup::Detect`; its owner must change two functions.
- New work, not only moved: the list of a molecule's operations, and D∞h in `Group`.  Proof: the number of operations is the group's order, and the list is closed, for water, NH₃, CH₄, SF₆, benzene, staggered ethane and an icosahedron; CO and CO₂ against their generators.
- An edit of the crystal search then recompiles a few files of qcSymmetry in place of 416.

**What was left to decide**, one at a time.
1. Decided, above.
2. Decided, 2026-12-31: *"Yes, delete them"*.  `SiteStabilizer`, `LittleGroup`, `ReciprocalPointOps`, `CommonOps` and `SpaceGroup::ShubnikovOps` have no caller in production and go.  The tests that use two of them as an independent check keep them as helpers of
   their own.
3. Decided, 2026-12-31: *"Small audited module"*.  Two readers still get a list, the stream fold (case 12) and the images of the orbitals (case 14), from one function in a module of its own, `OperationsOf(const StructureSymmetry&)`.  An audit fails when any other
   production file imports it.  Each reader is redesigned when its case comes, and the module goes with the last one.  The third reader, the snap onto the exact geometry (`SymmetrySnap.C`), needs only questions that `StructureSymmetry` answers already:
   `Rotations()`, made whole numbers along the lattice vectors, and `At` for the corrected cell.
4. Decided, 2026-12-31: *"0.01A default is fine.  But it should also be exposed as an advanced user knob."*  The check of a CIF file allows a length, 0.01 Å unless the caller of the import states another.  That is the length by which the same import already takes two
   sites for one (`kSameSiteAngstrom`), and equals today's 0.002 of the cell edge at 5 Å.  Shorter cells are checked a little more loosely, longer ones more strictly.  Only the warning and the detected symmetry in the entry's record can change.  The one program that
   imports files is the GUI, so its owner adds the field.

**Order**: this design, then R2.

### 4. R2: one class sorts a molecule's functions, for any point group

**Built 2027-01-01** (user: *"Yes, build it"*, with the three recommendations below).  It is R2 of [SymmetryGroupTheory.md](SymmetryGroupTheory.md) B4, and the last round of the qcSymmetry review.

**What was wrong.**  To cut a molecule's basis into blocks, a caller went through three public types, in the right order: `AbelianGroup` (which group, on which axes), its `CharacterTable` (eight tables typed in by hand), and `BuildSALCs`
(the columns).  All three knew only the eight groups without degenerate levels.  NH₃ is sorted by a mirror plane and CH₄ by C2v, so their e and t₂ levels fall into different blocks and are equal only to roundoff.

**What the clients did with them** (production, outside qcSymmetry):

| Client | What it wants | What it took |
|---|---|---|
| `PG_Cart/Imp/SymmetryAdapt.C` | the blocks of this basis | all three, and the centre of the atoms |
| `MoleculeSetup.C` | the group's name, axes and irreps, for the report and to check a stated filling; why a stated subgroup is refused; the operations for the mesh | `AbelianGroup` with its table |
| `BasisMenu.C` | the group's name | `AbelianGroup` with its table |
| `MoleculeGeometryModel.C` | does the group still hold after a step? | the names of two groups, compared |
| `SolidSetup.C` | the operations of a stated subgroup on stated axes | the table and `AbelianOpsInFrame` |
| `InvariantMolecularMesh.C` | the centre of the atoms | `SymPoint`, `Centroid` |

**What the code has** (2027-01-01).  The page below is the proposal; the code differs from it in these points:
- `IrrepBlocks` has a second constructor that is given the irreps, so a group's empty ones keep their place.  `Characters` is real for real matrices.
- `SortingGroup::KeepsTheBlocks()` gives the operations under which a block's matrices stay as they are.  The blocks of the basis hold it, as they held the list before.
- `OperationsOnAxes(name, z, x)` and `IsSortingGroup(name)` serve the stated subgroup of a CRYSTAL (`SolidSetup.C`), which needs the named operations and not the molecule's search.
- `DetectSortingGroup(atoms, tol)` takes a `Structure` and stands beside `SymmetryAdapt` in the Gaussian library.  It is not a member of `Molecule`, whose face is protected.  A geometry point carries the group that its run imposes (`MoleculeSetup::Point::imposedGroup`), and the basis and the mesh both take it from there.
- The names of the irreps live in `Molecule.Internal.PointGroupIrreps`.
- `SymPoint` and `Centroid` are internal.  The mesh gets the centre from `SymmetryAxes::Centre()`.

**The end state.**  Two classes in place of three types.

```cpp
//! The group that sorts a molecule's functions, and the names of its irreps.
class SortingGroup
{
public:
    static SortingGroup Detect(const std::vector<int>& species, const std::vector<rvec3_t>& positions, double tol);   // the largest of the eight, as today
    static Outcome<SortingGroup,std::string> Stated(const StatedGroup&, species, positions, tol);                     // or why it is not a subgroup

    const std::string&          Name()     const;   // "C2v"
    const std::vector<IrrepName>& Irreps() const;   // "A1", 1 partner; ... all of the group's, in a fixed order, whether or not a basis has them
    rvec3_t                     AxisZ()    const;
    rvec3_t                     AxisX()    const;
    const StructureSymmetryPtr& Symmetry() const;   // its operations, encapsulated: the mesh, and "does it still hold after this step?"
    IrrepBlocks<double>         Sort(const SeedList&) const;
};

//! Functions sorted by irrep: for each irrep, one matrix of columns per partner.  It knows no molecule and no group table.
template <class T> class IrrepBlocks
{
public:
    explicit IrrepBlocks(const std::vector<mat_t<T>>& M);   // the operations' matrices over the functions: all it is given
    size_t                         NumBlocks()       const;
    const std::vector<mat_t<T>>&   Partners(size_t b) const;   // d matrices; column i of each is the same copy
    const cvec_t&                  Characters(size_t b) const;
};
```

A caller then writes
```cpp
// before
auto grp  = BuildAbelianGroup(pts, tol, stated);
auto salc = BuildSALCs(lMultiplets, grp, Centroid(pts), tol);
// after
auto blocks = group.Sort(lMultiplets);
```

**How it works, without tables.**
1. The group's multiplication gives one matrix per operation, h × h for h operations.  Every irrep is in them.  A random symmetric matrix is averaged over them: each set of equal eigenvalues is one irrep, and gives its matrices.  This is the
   step that `IsotypicDecomposition` (+U) already has; both will call one function.
2. With an irrep's matrices D(g), the sum (d/h) Σ_g D_m1(g)* M(g) takes partner 1 to partner m.  Partner 1's columns come from m = 1, orthonormalised as today; the other partners follow from them, so copy i means the same for all.
3. The names follow from the characters by the usual rules, on the group's own axes.

For a group with one-dimensional irreps, step 2 is today's formula, so today's runs should get the same columns.

**A crystal can use `IrrepBlocks` as it is.**  At a k point the same step 1 runs on the matrices of the Bloch functions, and no two operations are ever multiplied, so the phases of glides and screws do no harm.

**Tried in Python first:**

| Tried | Result |
|---|---|
| names and order of the irreps of 55 groups: C1, Cs, Ci, all axial groups with n = 2 to 8, S4, S6, S8, the cubic and the icosahedral ones | the number of irreps and partners adds up for each; the eight of today come out with today's names in today's order.  I compared the others with the textbook tables from memory |
| ten molecules' groups and D10h (for a linear molecule), turned to a random orientation, with s, p and Cartesian d functions | the blocks fill the basis; the matrices of the partners agree to 1e-14; different blocks do not mix, to 1e-13 |
| diamond at Γ, X, L, W and on two lines; half of the operations at each are glides or screws | the same |

**What does not change.**  Runs are sorted by the same eight groups until R3, which puts the partners into the density and the Fock matrix.  R2 gives nothing new to a user.  Saved states and stated occupations keep their irrep names.  `SymmetryAxes` stays for the mesh
until R5.  No hub changes.

**What it mended on the way.**  A geometry step compared the names of the two largest subgroups.  A run that STATES a smaller subgroup was therefore refused when a step broke a symmetry that it never imposed, and any imposed run was refused when a step raised the symmetry.
Now the run's own group is asked whether it still holds.  Atoms that have gained symmetry can offer that group on several axes; the run then keeps the reference's.

**Cost.**  One landing, the full tests.
- Goes: `CharacterTable.C`, `AbelianGroup.C`, `SALC.C`, 492 lines.  The search for the largest of the eight and its axes moves into `SortingGroup`.
- Files outside qcSymmetry: the six clients above, two more in qcBasisSet (`SymmetryAdaptedBasisSet.C`, `SymmetryAdapt.C`; lane H's library) and one import in `PG_Cart/Symmetry.C`.  The binding asks for the subgroup's name; its owner changes that call anyway (design 3).
- `Molecule::Irrep` gets the number of partners, and a key for any group.
- Numbers: the columns are bit for bit the same.  Before the old code went, both were run on 12 molecules in 12 orientations, for the group found and for each of the eight stated: 1.5 million matrix elements, all equal, with equal names, axes and characters, and the same
  words in all 685 refusals.

**Decided 2027-01-01, each as recommended.**
1. **Replace the three types now, or build beside them?**  I recommend replacing.  Beside them, the review would close with two ways to sort a molecule, until R8.
2. **The names** `SortingGroup` and `IrrepBlocks`.
3. **Groups with a turn but no mirror through it** (C₃, C₃h, T, ...) have pairs of irreps that are each other's complex conjugates.  I recommend one real block for both, twice as large: its levels come in equal pairs.  The other way is complex orbitals for
   those molecules.  It matters for rare shapes only, such as B(OH)₃, and not before R3.
   *Why B(OH)₃ and not NH₃* (the user's question, 2027-01-01): both have a three-fold axis.  NH₃ also has mirrors that hold the axis, and a mirror turns the wave that runs clockwise round the axis into the one that runs the other way: two partners of one irrep.  In
   B(OH)₃ the O-H bonds all bend the same way round, so there is no such mirror; the two waves are two irreps, equal in energy only because H is real.  With real functions, n copies of an (x, y) pair: NH₃ has F = [A 0; 0 A], one real n × n problem;
   B(OH)₃ has F = [A B; -B A], one real 2n × 2n problem, or the complex n × n problem A + iB.
