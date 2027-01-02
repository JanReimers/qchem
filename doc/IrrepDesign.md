# The irrep: one class without spin inside, its numbers, and the analytic seed

DESIGN (lane B, 2027-01-01), **approved by the user the same day**: *"The plan looks very good."*  What was decided is in section 7.  Nothing of it is built yet.  Row: V-IRREP-LABELS in `OOD-SOLID-Cleanup.md`.  The evidence (who reads which
number, and why) is in [Records/IrrepSurvey.md](Records/IrrepSurvey.md).  The file retires to `doc/Records/` when its steps are built or dropped.

## 1. In short

- **The abstract label becomes `Irrep`.**  Today it is called `Symmetry`, and `Irrep` is that label plus a spin.  The new class has the true number of partners and knows nothing of spin.
- **Without relativity an irrep is a product** of a spatial irrep and a spin irrep.  **With it, the spinor label stands alone**, with its 2j+1 partners.  No client writes the factor 2.
- **The angular factors of the repulsion move into qcSymmetry.**  One asks two irreps for their coefficients A_k.  After that no evaluator reads an m_l or m_j.
- **`AnalyticSeed` is a good class**, and my reason against it was wrong (section 2).  It replaces a struct that qcSymmetry has now.
- **The numbers that remain** are given out by one accessor per family.  A point group with a main axis gets an accessor too: Λ of a linear molecule, m modulo n of the others.
- Six steps.  R3 does not wait for any of them.

## 2. The analytic seed

The user: *"The symmetry library would only know that the abstract idea of an AnalyticSeed exists, it does not need know that these things are being used as basis functions ...  But if useful interface AnalyticSeed that
qcSymmetry can do something with is {} (empty set), then OK it is failed idea."*

**It is not empty, and knowing the abstract idea is no fault.**  qcSymmetry does so twice already:

- `Symmetry::Representation<T>` is an abstract face of qcSymmetry, and every basis set derives from it.  It answers for a whole set what an operation does to its matrices.
- `AoLMultiplet` is a seed in all but name: one set of functions on one atom.  It is a struct, and the basis fills in copies of it.

What qcSymmetry does with a seed is what the taxonomy page calls construction:

| qcSymmetry does | it asks the seed |
|---|---|
| the matrix of an operation (`BuildOperationRep`) | where is your centre; could an operation take you to that other seed; how do your functions turn; their norms |
| sort the functions by irreps (`SortingGroup::Sort`) | the same |
| the same with Bloch phases, for a crystal (`BuildBlochOperationRep`) | the same |

So the interface is four questions:

```cpp
//! Which seeds may be exchanged.  A number that the basis gives out as it is built; only equality means anything.
enum class SeedKind : int {};

//! \brief Functions on one centre that turn among themselves: a radial function times angular ones.  What the radial function is, the symmetry never asks.
class AnalyticSeed
{
public:
    virtual ~AnalyticSeed() = default;
    virtual rvec3_t              Centre () const=0;
    virtual SeedKind             Kind   () const=0;   //!< an operation may take a seed only to one of the same kind: the same l and the same radial function
    virtual const LMultipletRep& Angular() const=0;   //!< how the functions turn
    virtual const rvec_t&        Norms  () const=0;
};
```

**Why `SeedKind` is an enum without names.**  The user asked: *"is int the correct return type for AnalyticSeed::Kind?  Is this a known closed set?  If so would a class enum be safer?"*  The set is not closed.  The basis numbers the
different radial functions it meets (oxygen's first s, its second s, ...), so how many kinds there are depends on the molecule and the basis set, and no list of names can be written down.  But a bare `int` is not safe either: it can be mixed up
with an l or with a position in the basis.  An `enum class` without names is a type of its own.  It can be compared, and that is all: no arithmetic, and no silent conversion from or to `int`.

**What we gain.**  `AoLMultiplet` also carries `exponents` and `coefficients`.  Nothing in qcSymmetry reads them, and its samples have to write `.exponents={}, .coefficients={}`.  They are there for two clients elsewhere, the raster
ladder and the saved state, which get at the radial function through a symmetry type.  With the class, the Gaussian seed in qcBasisSet has them, and those two ask it there.

**Who derives.**  The seeds of the molecular Gaussian sets, and through them those of the crystals.  Not these:

- **A radial atom's evaluators.**  Everything sits on one centre, so where it is and who it can be exchanged with are never asked.  Only the angular question remains, and the block's irrep answers it.  Deriving would add a class and no
  question.  This is the one part of the idea I would leave out.
- **Plane waves and the delta functions of a mesh.**  A plane wave has no centre, and an operation takes each one to one other.  They answer through `Representation` already.

**As built (step I2, 2027-01-01).**  The module is `qchem.Symmetry.AnalyticSeed`, with the face as above and two more classes:

- `SeedList` is what the functions of qcSymmetry take.  Any list of seeds converts to it, whatever their class.  It numbers the functions in the order of the seeds, so a seed no longer carries its position.  It refuses a seed whose
  norms and functions differ in number, and two seeds of one kind with different numbers of functions.
- `StoredSeed` holds its four answers.  A +U manifold on pseudo-atomic orbitals, the samples and the tests use it.

`BasisSet::GaussianSeed` derives from `StoredSeed` and adds what the basis's own clients ask: the exponents, the coefficients and the number of its first function in the block.  A seed without exponents is refused, so three checks for
one are gone.  The face `AoLMultipletSource` and `GetAoLMultiplets` keep their names; they return these seeds.

**The cast behind the scenes** that the user describes does occur, one level down: in the coupling of two irreps (section 3).

## 3. The angular factors

Today an evaluator derives from `NR_Angular` or `RKB_Angular` and is asked `a.DirectAk(c)` with the other evaluator, which it then casts to its own kind.  Nothing in that code knows a radial function: it takes l and the listed m_l, or κ
and the listed m_j, of both, and sums 3j symbols.

```cpp
//! The coefficients A_k of the repulsion between two levels: direct, and exchange.  Both irreps must be of one family, without spin-orbit coupling or with it; otherwise it throws.
rvec11_t DirectCoupling  (const Irrep& a, const Irrep& c);
rvec11_t ExchangeCoupling(const Irrep& a, const Irrep& b);
```

- Moves from `BasisSet/Radial/Evaluators/Internal`: `Wigner3j`, `RelWigner3j`, `AngularIntegrals`, `RelAngularIntegrals` (about 500 lines, which import only constants, factorials and the spinor label), and the bodies of the two
  mixins.  The mixins and the `Angular` face go.
- The evaluator keeps **l as the power in r^l exp(-a r²)** and **κ in its small component**, read once when it is built.  That is the radial function's own number, not group theory.
- `AngularID`, part of a cache key, becomes the irrep's own key.

**Checked first, and it is a defect** (2027-01-01, in Python, against the exact jj formula, itself confirmed by summing the amplitudes).  The exchange of two relativistic levels has two formulas.

- **Whole levels: right.**  The formula equals the exact mean over all pairs of m_j, for the eight pairs of κ tried, s½ to d₅/₂.  (It is twice that mean, because each channel holds half of a level today.)
- **Listed m_j: wrong**, except between s levels.  For one pair of m_j the two spin components must be added first and then squared.  `RelAngularIntegrals::Exchange(κa,κb,mja,mjb)` squares each and adds the squares.  Then `ExchangeAk` divides by
  the number of pairs that are not zero, where all pairs count.  For a complete p½ level with itself this gives 0.28 for k = 0, where 1 is right, and 0.04 for k = 2, where there is nothing.  For p₃/₂ it is 0.22 in place of 0.50.
- **Who is hit**: a Dirac-Hartree-Fock atom with a partly filled level of j = 3/2 or more, such as carbon or the transition metals.  Closed shells and boron do not use it, and those are the atoms that have tests.  So nothing has shown it.
- **The repair goes with I5.**  How the sum must be weighted depends on how a level is split into two channels, and I5 removes that split.  The row is in `OpenWork.md` §3.

**I1, as built** (2027-01-01).  `qchem.Symmetry.Atom.AngularCoupling` has `DirectCoupling` and `ExchangeCoupling`, and `RequireCoupling`, which refuses l > 4 once, where a block is made.

- They take two labels (`Symmetry`).  After I4 that type is called `Irrep`.
- The four modules below them are Internal to qcSymmetry.  `RelWigner3j` has no user but its tests: the repair of I5 needs exactly its two symbols.
- The mixins and the `Angular` face are gone.  A radial evaluator knows l, a small component knows κ, and no evaluator reads an m_l or m_j.
- The part of a block's cache key that said "1 {-1 0 1 }" is the label's own text now.  No two labels have one text, and a saved state relies on that already.
- **Same bits** from the old evaluators and the new functions for 48040 pairs of labels, whole and listed, without and with spin-orbit coupling.  The wrong exchange of listed m_j is among them, and the module's page warns of it.

## 4. The irrep

```cpp
//! \brief An irrep of whatever group the calculation has: it names a block, and says how many orbitals share each of its levels.
class Irrep
{
public:
    virtual ~Irrep() = default;
    virtual size_t      Dimension() const=0;   //!< the partners: what one level holds
    virtual bool        IsReal   () const=0;   //!< can the functions be chosen real?
    virtual std::string Label    () const=0;
    // and the order of today: the number, then the index space
};
using irrep_t=std::shared_ptr<const Irrep>;    // sym_t of today
```

| class | is today | dimension | accessor for its numbers |
|---|---|---|---|
| `IrrepSpherical` | `Spherical` (`Yl`, `Ylm`) | 2l+1, or as many m_l as it lists | l, the m_l |
| `IrrepSpinor` | `SphericalSpinor` (`Ωκ`, `Ωκmj`) | **2j+1**, or as many m_j as it lists | κ, j, l, the m_j |
| `IrrepPoint` | `Molecule::Irrep` | its partners | the axial number (section 5) |
| `IrrepBloch` | `BlochQN` | the k points of its star | k |
| `IrrepSpin` | the value `Spin` | 2 for the doublet, 1 for up or down | the channel |
| `IrrepSpaceSpin` | the struct `Irrep` | the product of the two | the spatial irrep, the spin irrep |

**The names** all start with `Irrep`, so that files and classes sort together (user: *"I am starting to prefer the old military way of naming things (with the commas implied): IrrepSpherical, IrrepSpinor .. etc."*).

**Why this is neutral to relativity.**  A wave function, an occupation or an accelerator sees an `Irrep` and its dimension.  Whether that came from a product or from one spinor label, it does not know.

**The spin channel.**  50 to 60 production lines outside qcSymmetry read `.ms`.  Most of them ask "which density or potential is mine": up, down, or the one that serves both.  The accessor `ChannelOf(const Irrep&)` answers that, and for a spinor the
answer is "the one that serves all".  The others count electrons, and those ask `Dimension()`; or they save and print the key.

**What changes for a Dirac atom.**  Today a κ level is filled as two halves, called up and down, of j+½ electrons each.  It becomes one level of 2j+1.  Closed shells must give the same energies.  For an open level the code now lists m_j over
one half only (from -j upwards), so its numbers can move; each one that does is judged against an independent value, not pinned to the old one.

**Two defects that go with it.**  The atom's base class demands the m_l of every label, and the spinor answers with an empty list; so a caller who asks a relativistic level for its partners gets -l..l.  With one accessor per family that question
cannot be put to a spinor.  And κ = 0, which is no level, is refused where the label is made.

**Three questions leave the class**, because they are the clients' bookkeeping:

| today on the label | is | goes to |
|---|---|---|
| `GetPrincipleOffset` | l, to print "2p" | the code that prints |
| `GetWeight` | a k point's share of the mesh | the k mesh, or the block list; to be decided at that step |
| `MergeAcrossIrreps` | list equal levels at different k once | the code that lists levels |

`CarriesSpin` goes: no production code calls it.

**Two kinds of product, kept apart.**  Irreps of two *different* groups make one irrep, and the dimensions multiply: that is `IrrepSpaceSpin`, and g or u inside a point group's label.  Two irreps of the *same* group fall apart into a sum: that is
`DirectCoupling` above, and `SelectionRule` (k and q give k+q).  The three directions of a lattice would be of the first kind for translations alone.  As soon as rotations join, a star of k points is one irrep and no direction stands alone.
So there is no general product class.  If a second client turns up, `IrrepSpaceSpin` is where to start.

## 5. Molecules with an axis: Λ, and m modulo n

The user: *"ok but eventually we need to handle those cases."*  They fit in as the numbers of a `IrrepPoint`:

```cpp
//! \brief How an irrep turns about the group's main axis: as exp(±iΛφ).
struct AxialNumber
{
    int  Λ;                       //!< |m_l| about the axis.  When the axis has an order n, Λ and n-Λ are the same
    int  order;                   //!< n of the main axis, 0 for a linear molecule
    std::optional<bool> even;     //!< g or u, when the group has an inversion
    std::optional<int>  sign;     //!< for Λ = 0 (and n/2): what the second axis or mirror does, +1 or -1.  Σ+ and Σ-, A1 and A2
};
std::optional<AxialNumber> AxialNumberOf(const Irrep&);   // empty for the cubic and icosahedral groups, which have no main axis
```

- **Where it comes from.**  The character of a turn by 2π/n is 2 cos(2πΛ/n) for a pair, and ±1 for a single.  `PointGroupIrreps` reads exactly that today to number E1, E2, ..., and then throws it away.
- **More groups than I said.**  I told the user "a group with a single axis".  It holds for every group with a *main* axis: D_6h has one, and its E1 and E2 are Λ = 1 and 2.  Where the
  main axis is a turn with a reflection (S_2n, and D_nd without an inversion) the numbers count that operation, and `order` is then its order.
- **Who needs it.**
  1. Names.  A linear molecule is sorted by a finite group D_nh, so its levels would print as "E1u" and "A1g", where a chemist writes Πu and Σg+.  The table: A1g Σg+, A2g Σg-, A1u Σu-, A2u Σu+, E1 Π, E2 Δ, E3 Φ.
  2. Stated occupations: "Πu 4" in place of "E1u 4".
  3. A saved state of a linear molecule: with Λ as its key it does not depend on the n of that run's basis.
  4. Selection rules: light polarized along the axis keeps Λ, light polarized across it changes it by 1.
- **R3 should use the names from the start.**  It is the first run with a whole linear group, so no deck has to change later.  The number itself can come with its step below.

**As built (I3, 2027-01-02).**  R3 did use the names from the start, so clients 1 and 2 were there before this step: the levels of a run with "Dinfh" print as Πu and Σg+, and a deck states `"irrep": "Πu"`.  What was missing was the number:
the names came from the text "E1u", read back.

- `PointGroupIrreps` now gives each irrep an `AxialNumber`, read from its characters, and `SortingGroup` makes the names and the order of a line from it.
- **The sign is the mirror's alone.**  The first sketch took the half turn across the axis where there is one.  For a level with u that is the wrong way round: A2u is Σu+.  The mirror that holds the axis is right for g and for u.
- **No `order` in it.**  Λ is the smallest that fits, and the group knows its n (`TurnsOfALine`).
- **It is internal, and there is no `AxialNumberOf(const Irrep&)` yet: nobody would call it.**  Client 3, a saved state, is refused for every whole group until R7 (`SymmetryGroupTheory.md` F7); there the label and the place of an irrep already do
  not depend on n.  Client 4, the selection rules, would be the first caller.
- **What it does not do**: a linear molecule sorted by D2h or C2v, which is what "impose symmetry" alone takes, still prints B1u.  That is no matter of naming: the half turn cannot tell Λ = 1 from 3, so one block holds Π and Φ.

## 6. The steps

| | What | Hub change? | Numbers |
|---|---|---|---|
| I1 ✅ | The angular factors into qcSymmetry, as they are (built 2027-01-01, end of section 3) | no | none moved |
| I2 ✅ | `AnalyticSeed` in place of `AoLMultiplet`; the radial function back to qcBasisSet (built 2027-01-01, end of section 2) | no: `AoLMultipletSource` is not a hub | none moved |
| I3 ✅ | The axial number, read from the characters; internal until it has a caller (built 2027-01-02, end of section 5) | no | none move, and no name |
| I4 | The rename: `Symmetry` to `Irrep`, and today's struct to `IrrepSpaceSpin`, each family's label to its name in section 4 | **yes** | none move |
| I5 | The Dirac atom as one level, with the exchange of section 3 repaired; `ChannelOf` and `Dimension` in place of `.ms` and the hand-written 2 | maybe | open-shell Dirac atoms can move |
| I6 | The three bookkeeping questions off the class | maybe | none move |

- **Order.**  I1 to I3 are small and do not depend on each other.  I4 is wide and mechanical: 115 production files name `Irrep` and 57 name `Symmetry` or `sym_t`.  It should go in alone, on a day when the other lanes have merged.
- **The hub change of I4** touches six hub modules: `qchem.BasisSet`, `IrrepBasisSet`, `ChargeDensity`, `WaveFunction`, `WaveFunction.SCF` and the response's `TransitionFock`.  The diff comes to the user before it is built.
- **Saved states** find their blocks by the label's text and a spin number.  Both stay as they are, except in I5, where a Dirac atom has one block for two.
- **Speed.**  Maps keyed by an irrep are searched often, and the order of comparison was measured (69 to 82 ns).  I4 measures it again.

## 7. What the user decided

2027-01-01, *"The plan looks very good."*

1. Section 2, *"I agree with your recommendations"*: `AnalyticSeed` replaces `AoLMultiplet`, and a radial atom's evaluators do not derive from it.  Its `Kind` gets a type of its own.
2. Section 4: the names start with `Irrep`.  The Dirac atom becomes one level of 2j+1.
3. Section 6, *"you can decide the order that makes sense to you"*: I1 to I6 as listed.  The hub diff of I4 still comes to the user before it is built.
