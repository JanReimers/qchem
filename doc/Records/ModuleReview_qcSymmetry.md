# Module review: qcSymmetry

RECORD of the qcSymmetry row of `doc/ModuleReviewPlan.md` (lane B, started 2026-12-28 on ec01cf4e7).  Evidence and decisions only; open work lives in the trackers.

## The library

Every symmetry the code blocks by or averages under: the labels of atoms (l, κ), molecules (point-group irreps, SALCs) and crystals (k, space groups), the matrices blocked by
them, and the groups a run imposes.  It links qcMath and qcCommon, and spglib privately.  33 interface modules, 7700 lines with their bodies, 3500 lines of tests (UTSymmetry).

### Step 8a: the baseline (2026-12-28, at ec01cf4e7, before the clean-up)

![qcSymmetry main sequence, start](../diagrams/ModuleReview_qcSymmetry_8a_main_sequence.svg)

Per class, from `scripts/class-chart` (40 classes; its text patterns now read Ω and κ, so `Ωκ` and `Ωκmj` are counted):

- **In the zone of pain (A = 0, many users, D near 1)**: `Irrep` (90 users), `BlockedMatrixOf` (21), `tBlockedMatrix` (18), `StarGroup` (13), `IdentityRepresentation` (11), `SpaceGroup` (9), `Orbital_QNs` (9).
- **On the main sequence**: every face with its realizations behind it: `Group` (33 users, D 0.03), `SelectionRule` (19, D 0.05), `CrystalIdentifier`, `StarIndexSpace`, `WaveVectorShift`.
- **`Symmetry`** (147 users, D 0.50): five of its ten virtual functions have a default body.

A change to an interface recompiles (`scripts/import-blast`, translation units of about 1180):

| module | files | module | files | module | files |
|---|---|---|---|---|---|
| SymOp | 712 | Irrep | 588 | SelectionRule | 238 |
| Lattice_3D.Fold | 684 | Representation | 527 | Molecule.LMultipletRep | 218 |
| Lattice_3D.SpaceGroup | 680 | StarGroup | 480 | Molecule.OperationRep | 212 |
| Group | 668 | BlockedMatrix | 440 | Orbital | 156 |
| Symmetry | 623 | Imposition | 435 | Lattice_3D.BlochQN | 130 |
| Spin | 604 | | | the other 16 | under 51 |

**Stability** (`scripts/interface-stability`, the two months to 2026-12-28): the library is moving.  Breaking changes: 16 in the root modules, 8 in Lattice_3D, 17 in Molecule: about 20 a
month, against 8 for qcCommon.  Edits of an interface with no change of a declaration (comments and bodies): 33, 11 and 24.

## Step 1 and 2: dependencies and placement

qcSymmetry -> qcMath, qcCommon, and spglib behind one implementation file.  No cycle, nothing from above.

| finding | done |
|---|---|
| `Group`, a face with no lattice in it, imported `Lattice_3D.SpaceGroup` for one factory, so 668 files saw the space-group detector | the crystal factories take the operations and the cell; the import is gone |
| `SpaceGroup`'s interface re-exported `Fold` | gone; four files that relied on it now import what they use |
| `GMap`, `LatticeSum1E`, `GPW_Evaluator`, `GPW_IBS`, the collocation evaluator and `PlaneWave_IBS` imported `SpaceGroup` for the type of an operation only | they import `SymOp` |
| `GIndexImage` / `ImageOfGIndex`, how an operation moves a G index, lived in the plane-wave code and in `StarGroup` | in `StarGroup` once |
| `qchem.Outcome` in `Group`'s interface (note in the plan: 664 files recompile through it) | stays: `Intersect` can fail for a reason the caller acts on, so an `Outcome` is its return type, and a type returned by value belongs in the interface |
| the folders are named for the system (`Atom`, `Molecule`, `Lattice_3D`), not the group | left to CleanCode R2.24, one mechanical commit when nobody is at work here |

## Steps 7, 3, 4 and 5: the findings

Two agents read the library without this table, one the crystal half, one the molecular half and the labels, each with a Python copy of the code to try cases on.  Every finding below was then
checked in C++, and every defect was shown by a failing test before it was fixed.  S = shown wrong by a test on the old code.

| # | finding | fix | |
|---|---|---|---|
| F1 | **`SpaceGroup` lost operations of a cell nobody has reduced.**  It looked for the images of the lattice vectors in a box of [-2,2].  A sheared cell's group did not close, so no solid run could start; a 1x1x3 supercell lost two thirds of its group without a word | the box comes from the metric, abs(n_i) <= length(a) length(b_i); the counts agree with spglib's on 4 lattices x 8 cells | S |
| F2 | A translation within tolerance of a lattice vector came back as 0.9999999, so rock salt with its first atom off the origin read as non-symmorphic | it is 0 | S |
| F3 | A stated subgroup was refused on a non-primitive cell: cosets were counted against linear parts | counted against operations | S |
| F4 | Two lattices with a NEAR common multiple were given a common lattice whose vectors belong to neither | each vector is checked in both | S |
| F5 | **A molecule's operations were not quite a group.**  Its axes were perpendicular only to the detection tolerance: 6e-7 off for CH4, 4e-5 with stated axes | the frame is orthonormal by construction (`AxisFrame`) | S |
| F6 | **`BuildSALCs` wrote past the end of its matrix** when the operations were not a group; the check was an assert, dead in Release | each irrep's column count is compared with the trace of its projector, before it is written, and a mismatch throws | S |
| F7 | The abelian subgroup was read from the group's NAME.  SF6 at four decimals was refused, Mg(H2O)6 and C60 were named wrongly | D2h, C2v, D2, C2h, Cs, C2, Ci are tried in turn and every operation is tested on the atoms | S |
| F8 | "Linear" was judged by a small moment of inertia: a long rod with a methyl group at its end was taken for a linear molecule and refused | every atom lies on the line, to the tolerance | S |
| F9 | An axis with no atom on it was not found (the five-fold axes of C60); water at five decimals lost C2v to a badly estimated axis | candidates from triangles of atoms; two estimates of one axis are both tested, then merged | S |
| F10 | An unknown group name gave the character table of C1 | throws | S |
| F11 | **Two blocks could have one key.**  Orbital labels, selection rules and energy levels compared the sequence number and not the index space; two subsets of an l or kappa manifold could share a number | one order, `Compare`, for every key; the number is one-to-one | S |
| F12 | An empty subset of m values was accepted, and the Dirac configuration of a closed level made one: a whole phantom block with no electrons in it | refused; the configuration leaves it out | S |
| F13 | `BlockedMatrix::MaxAbs` lost a NaN, and matrices over different index spaces could be added | kept; refused | S |
| F14 | A fold whose orbits overlap (an operation without its inverse) counted a point twice | throws.  `ReduceToIBZ` had such a check, the other folds had none | S |
| F15 | A NaN in an operation compared equal to anything, in one of the five private copies of the comparison | one `SameLinearPart` / `SameModLattice` / `Compose`, beside `SymOp` | S |
| F16 | **Three types for one operation**: `SymOp`, `SpaceGroupOp`, and `DirectOp` / `ReciprocalOp`, a pair that existed so the direct and the reciprocal matrix could not be confused, and had to be converted at every border | one, `SymOp`, always the direct one.  The two functions that need the reciprocal matrix make it inside; the stream fold, whose old type could not hold a spin flip, now drops one | |
| F17 | `Irrep` with a null symmetry was only asserted; a signed star mean over a point with no operation read before the start of an array in Release | both throw | |
| F18 | Written twice: the loop of `BuildOperationRep` | one | |
| F19 | Called by nobody: `Spherical`'s ms / ml (wrong in sign), four fields of `StandardSetting`, `SymmetryPolicy`, nine members of `SpaceGroup` that built lists for other types | deleted | |
| F20 | **A molecule turned 1e-9 rad from its axes could not run.**  The Gram-Schmidt step took any column whose new part was longer than 1e-9, and normalising so short a part multiplies its roundoff by 1e9: one column too many, refused by F6's check (before it, a write past the end) | a part shorter than 1e-3 is passed over: among n columns some new part is at least sqrt(1/n) long, so none is needed.  Found by the test written to close the tracker's "exact axes" row | S |

F11's history: the number was the whole key until a molecule's irrep and a k point could meet in one map; the ruling of 2026-12-16 gave `Irrep` the index space, and the labels built on it were not
moved along.

**What a run could have seen.**  F1: a solid stated in a sheared cell could not start, and a long supercell ran with too few operations, right but slower.  F5, F7 and F20: a molecule in an
arbitrary orientation, or a roundoff off its axes, was refused, or its blocks leaked by about the tolerance.  F12: a phantom block in the report of a Dirac atom.  The others needed inputs no shipped deck has.

**Missed by this review, found on 2026-12-29** after the user's question who handles operations outside the library: V-SYM-SEQUESTER-OPS (`OOD-SOLID-Cleanup.md`) was open and is not mentioned here; F16's
"one type" leaves out a private `struct SymOp` in `CrystalFiles.C`; F15's comparison has exact twins over whole lists in `Hamiltonians.C` and `MeshFactory.C`.  All in `doc/SymmetryClientsPlan.md`.

### What stays, and why

- **`Symmetry` (147 users), `Irrep` (90), `SpatialIrrep`, `SymOp`, `BlockedMatrix`**: values, the vocabulary every layer speaks.  They have no variants to hide, and their order and meaning have tests.
- **Five of `Symmetry`'s ten virtual functions have a default** that holds for most families; an override says what is different.
- **Exported, used only by tests or the Python binding**: `SpaceGroup::ReciprocalPointOps`, `SiteStabilizer`, `LittleGroup`, `isSymmorphic`; `CommonOps`; `IBZMesh::ownerOfGrid`; `Group`'s `Intersect`,
  `ActsOn`, `LineRotationGroup`, `CrystalGroup`.  The symmetry-chain row (OpenWork §3, "A `Group` face") and the space-group irreps wait for them.
- **`Compose`, `SameLinearPart` and `SameModLattice` stand beside `SymOp`** (user, 2026-12-29, "Keep them there").  The protected hub `Symmetry.Representation` re-exports `SymOp`'s module, so they
  are part of its exported surface and of the hub snapshot; no class or member function of the hub changed.  The alternative was a module of their own, which keeps the hub smaller.  They say what a
  product of two operations is and when two are the same, and beside the type nobody writes a sixth copy (F15).
- **Similar, not the same**: `PointIndex` and the periodic index (open space, a torus); `FindAllTau` and `ShubnikovOps` (the second also sorts by spin).
- **Lazy tables** (`Representation`'s lists, `GIndexSpace`'s lookup) are not guarded: they are built before any thread starts.  `StarGroup`'s cache is shared and has a mutex.
- **Limits, stated where they are**: the highest molecular axis looked for is 12-fold; lattices are compared up to a common denominator of 1000.
- `Group::Intersect` tests each side with that side's own tolerance.
- **Left for their own reviews**: `Lattice_3D.C` and `SymmetrySnap` (qcStructure) keep their own matrix comparisons; five places in the SCF iterator and the response code compare blocks by
  sequence number only, which is right inside one run and needs the panel tier to change.

### New tracker rows

OpenWork §3: the irrep NAMES of a C2v or D2h molecule follow its frame, the frame follows the order of the moments of inertia, and a restart matches blocks by name.

## Exp, Imp, Rules and Threads

- **Exp**: F19's deletions; every other export has a client in the tree, or stands in "What stays".
- **Imp**: the interfaces hold declarations, templates and one-line bodies.  `Irrep`'s spin radix moved to the implementation.
- **Rules**: every null, NaN, empty or non-group input a caller can produce throws or returns an `Outcome`; the asserts left guard loops whose entry is checked.  No mutable static, no `getenv`, no
  pointer key.  The one shared cache (`StarGroup`'s tables) belongs to its object and has a mutex.
- **Threads**: nothing in the library starts a thread.  The star average is called from one; the tables it reads are built before they are read.

## Tests and planted errors (Mut)

61 errors were planted in the library's own code, one at a time, in a scratch worktree, and UTSymmetry run on each.  The tests as they stood after the findings' fixes caught fewer than half.  What
they had not covered, and what covers it now:

| not noticed at first | test |
|---|---|
| anything in the matrix of a Bloch orbital's operation: the image of k, both phases, the norms | `OperationOnFunctions.ACrystalsMatrixMovesItsBlochOrbitals` |
| a molecule's operation about a point off the origin; the ratio of the norms | `OperationOnFunctions.AMoleculesMatrixMovesItsFunctions` |
| species ignored; time reversal left out; a tolerance in bohr read as a fraction; the wrong matrix on k | four tests in `SpaceGroup` |
| the shift of a k mesh | `BZReduction.TheWeightedMeanIsTheMeanOverTheWholeMesh` |
| the operations that keep a star's first point; the nearest point one bucket away | two tests in `Fold` |
| the glide phase where the G list is no union of stars | `StarTable.EvaluateOnGStars...`, extended |
| degeneracies; a density with a block missing; a stated axis of no length; the operations handed on by `BuildSALCs`; a near-half translation | one test each |

The two `OperationOnFunctions` tests are the ones to copy: they evaluate the functions themselves on both sides of g f(r) = f(g^-1 r), so nothing of the way a matrix is built enters.

Four errors are still not noticed.  One skips a shortcut in the search for translations, one renumbers the l manifolds without making two alike, one drops the choice of the better of two
estimates of an axis (accuracy only, no test for it), and one drops the column count in `BuildSALCs` where the sum of the ranks catches the same bad group one irrep later.

One line turned out to do nothing and is gone: `Group` moved a translation just short of a whole cell back to 0 "so equal cosets get equal representatives", and every comparison is modulo the lattice.

## Docs

32 public modules, each with a sample that is compiled, checks its own answer and runs as `Example.qcSymmetry.<name>`; the library page has the words the library works with, the modules in five groups,
which axes each part uses, the import graph and the chart.  History moved from the `//!` lines to plain comments.  Three signs that a name is not yet right, for the user's reading of the page: an
irrep is `qchem::Irrep` (with its spin) and `Symmetry::Molecule::Irrep` (a molecule's label); `Symmetry` is a namespace and a class in it; `UnitQN` prints "No Symmetry".

## Step 8b: after the clean-up (2026-12-28)

![qcSymmetry main sequence](../diagrams/qcSymmetry_main_sequence.svg)

The classes stand where they stood: this review mended behaviour and dependencies, not abstractions.  What an edit recompiles, in files (32 new samples add up to 32 to each):

| module | before | after |
|---|---|---|
| Lattice_3D.SpaceGroup | 680 | 402 |
| Lattice_3D.Fold | 684 | 527 |
| Group | 668 | 669 |
| SymOp | 712 | 731 |
| Symmetry, Irrep | 623, 588 | 633, 592 |
| StarGroup, Imposition | 480, 435 | 482, 436 |

The list of values that `class-chart` leaves out of Ce (qcCommon's and qcMath's) is not extended: `Irrep`, `SymOp` and `BlockedMatrix` are widely used values too, but they speak of physics and
change about twenty times a month with their library, so a class that uses one does depend on it.


## The OOD step, reopened: its first rounds (2026-12-29 to 2027-01-01)

The user reopened step 3 after the first pass: *"I suspect we have a lot more work to on qcSymmetry before moving on. ... For every client that asks for the SymOps we should ask"* what it does with them, and why it
does not ask qcSymmetry.  The cases, the designs and the user's rulings are in [SymmetryClientsPlan.md](../SymmetryClientsPlan.md); the group theory is in [SymmetryGroupTheory.md](../SymmetryGroupTheory.md).  In short:

| Before | After |
|---|---|
| lists of operations travelled to the clients, which worked out images, stabilisers, subgroups and folds themselves | `StructureSymmetry` detects the symmetry and keeps its operations.  It answers through `SymmetryRelatedAtoms`, `SymmetricMoves`, `SymmetryRelatedPoints` and its subgroups |
| `SpaceGroup` and the molecule's `PointGroup` were public, each with a search of its own | both are internal; one `Detect` serves crystals and molecules |
| the list could be taken anywhere | it leaves only through `qchem.Symmetry.OperationsOf`, and ctest `OperationsOfAudit` holds the list of who may ask |
| a molecule's blocks took three types in the right order: `AbelianGroup`, `CharacterTable`, `BuildSALCs`, for eight groups | `SortingGroup` and `IrrepBlocks`, for any point group, without a table of characters |
| a linear molecule had no whole group | its group comes from generators, and the turns about the axis are taken to the order asked for (`WithAxisOrder`) |
| qcMesh knew symmetry | qcSymmetry and qcMesh do not know each other; a small library above both makes the meshes |

**Built**: cases 1 to 5 and 9 of the 15, steps 1 and 2 of the design, landings 3a and 3b of step 3, two rounds on the other classes, designs 1 to 4.  The last landings are land195, 202, 203 and 205 (`QueueCampaignPlan.md`).

**Tests of the last round (R2)**: 31 errors planted.  The tests caught 21 as they stood; tests were added for nine more.  The one left is the guard on an irrep with several partners, which no caller could reach; R3 replaces it.
Old and new code gave the same 1.5 million column elements bit for bit, and the full tests moved none of 3267 numbers.

**Open, and where it is kept**.  The review goes on (user 2027-01-01: *"we are just getting started with refactoring"*):

| What | Where it lives |
|---|---|
| cases 6 to 8 and 10 to 15, and landing 3c | `OOD-SOLID-Cleanup.md` V-SYM-SEQUESTER-OPS; the cases themselves in `SymmetryClientsPlan.md` |
| how the code gets labels such as l, m_l and j; the `Irrep` class, which the user wants to rethink | `OOD-SOLID-Cleanup.md` V-IRREP-LABELS |
| the whole point group in a molecule's run (R3 to R8) | `OpenWork.md` §2; `SymmetryGroupTheory.md` B4, and R3's design in part F |
| the hub change M4 (`Fit_Types` takes plain points) | `SymmetryGroupTheory.md` C3, H1: it needs the user's ruling |

