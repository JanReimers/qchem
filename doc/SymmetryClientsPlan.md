# Who handles symmetry operations outside qcSymmetry, and should they?

LIVE (lane B, 2026-12-29), decided case by case with the user.  It reopens step 3 (OOD) of the qcSymmetry review.  Cases 1 to 5 are built, and steps 1 and 2 of the design below (one object that holds the operations, and its subgroups).  The others are open.  It retires to `doc/Records/` when the last case is settled.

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
| 1 ✅ | finds the atom each operation sends each atom to | `WyckoffMap`, `SymmetrySnap`, `MeshFactory` (three times), `SolidCalculation` (+U), `QStars` | positions and species | ASK |
| 2 ✅ | finds the operations that keep an atom in place, as Cartesian rotations | `Lattice_3D::SiteRotations`, `MeshFactory` (twice), `WyckoffMap` | the same | ASK, same object as 1 |
| 3 ✅ | finds the displacements of the atoms, and the strains of the cell, that keep the symmetry | `WyckoffMap`, `CellWyckoffMap` constructors | the same, and the cell | ASK; the optimizer's part stays |
| 4 ✅ | rebuilds a molecule's symmetry axes from its operations, sharpens them on the atoms, moves them to the centre | `MeshFactory`, about 250 lines | positions and species | MOVE: `AbelianGroup` had the axes, the list of operations lost them |
| 5 ✅ | picks a subgroup: spin-preserving, without translation, the stated one, those that keep the k mesh | `Imposition.C`, `SolidSetup` (the stated one again), `Lattice/BasisSet` | the k mesh's size and shift | MOVE |
| 6 | asks whether two groups are the same, or makes a key of one | `Hamiltonians.C`, `MeshFactory`, `Lattice/BasisSet` | nothing | MOVE |
| 7 | checks that a list is a group | `Imposition.C`, `WyckoffMap`, `MeshFactory`, `Response/LittleGroup` | nothing | MOVE: a group object is checked once, when it is made.  Built but for the mesh factory and the little group |
| 8 | holds a list only to hand it on, or to print its length | `SymmetrySource::MeshOps` and its 11 files, `XCQuadrature`, `DeckRun`, `DeckRelax` | nothing | hold the group instead |
| 9 | folds mesh points; averages values, spin densities and gradients over the stars | `MeshFactory::FoldOrbits`, `FoldedMesh` | points, values | ASK for the fold; the averages follow it |
| 10 | makes a mesh or a set of directions invariant | `SymmetrizeMesh.C` | points, weights | ASK for a point's images; the quadrature stays |
| 11 | averages a density on the FFT grid | `PlaneWaveFit_IBS` | grid size; the FFT for a fractional glide | CALL BACK, built; the voxel map can MOVE beside `GIndexSpace` |
| 12 | sorts products of basis functions into stars | `MakeStreamFold` (MnD evaluator, handed through three layers) | centres, exponents, polarizations | CALL BACK; the hardest (OpenWork §3, "The stream fold's ops list") |
| 13 | sorts q points into stars with the response channels | `QStars` | channels | case 1, then ASK as for k points |
| 14 | measures which operations the orbitals keep | `Response.C`, `Response/LittleGroup` | orbitals, energies | CALL BACK, built (`OrbitalImageSource`); its last look inside is the spin flip |
| 15 | reads operations from a CIF file, expands the atoms, finds the centring | `CrystalFiles.C` | the text | MOVE the operation's part |

`Image(g, ...)`, `MakeRepMatrix(g)` and `OrbitalImage(g)` on the basis sets are not cases: they hand the operation to qcSymmetry's own code unopened.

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
  `spinPairOps`.  They leave with steps 3 and 4.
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
3. **The mesh** (cases 6, 8, 9, 10): `SymmetrySource` hands on the object, and a face for points is designed then.  Most of the lists on interfaces are here: `MeshFactory`, `MeshMaker`, `SymmetrizeMesh`.
4. **The stream fold and the orbitals' images** (cases 12 and 14) stay apart: they call back into a basis.

No step up to 3 is seen to need a change of a tier-1 hub.

**To rule on**: whether to take step 3.
