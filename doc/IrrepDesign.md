# The irrep: one class without spin inside, its numbers, and the analytic seed

DESIGN, for the user's review (lane B, 2027-01-01).  Nothing of it is built.  User the same day: *"Yes write the design page."*  Row: V-IRREP-LABELS in `OOD-SOLID-Cleanup.md`.  The evidence (who reads which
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
//! \brief Functions on one centre that turn among themselves: a radial function times angular ones.  What the radial function is, the symmetry never asks.
class AnalyticSeed
{
public:
    virtual ~AnalyticSeed() = default;
    virtual rvec3_t              Centre () const=0;
    virtual int                  Kind   () const=0;   //!< an operation may take a seed only to one of the same kind: the same radial function, on an atom of the same element
    virtual const LMultipletRep& Angular() const=0;   //!< how the functions turn
    virtual const rvec_t&        Norms  () const=0;
};
```

**What we gain.**  `AoLMultiplet` also carries `exponents` and `coefficients`.  Nothing in qcSymmetry reads them, and its samples have to write `.exponents={}, .coefficients={}`.  They are there for two clients elsewhere, the raster
ladder and the saved state, which get at the radial function through a symmetry type.  With the class, the Gaussian seed in qcBasisSet has them, and those two ask it there.

**Who derives.**  The seeds of the molecular Gaussian sets, and through them those of the crystals.  Not these:

- **A radial atom's evaluators.**  Everything sits on one centre, so where it is and who it can be exchanged with are never asked.  Only the angular question remains, and the block's irrep answers it.  Deriving would add a class and no
  question.  This is the one part of the idea I would leave out.
- **Plane waves and the delta functions of a mesh.**  A plane wave has no centre, and an operation takes each one to one other.  They answer through `Representation` already.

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

**One thing to check on the way.**  The exchange of two relativistic levels has two formulas: one for whole levels, one summed over listed m_j.  The second divides by the number of terms that are not zero, where the non-relativistic one
divides by all pairs, and a complete list of m_j does not take the first formula.  I have not computed whether the two agree for a complete list.  The test is simple, and it comes before the move.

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
| `SphericalIrrep` | `Spherical` (`Yl`, `Ylm`) | 2l+1, or as many m_l as it lists | l, the m_l |
| `SpinorIrrep` | `SphericalSpinor` (`Ωκ`, `Ωκmj`) | **2j+1**, or as many m_j as it lists | κ, j, l, the m_j |
| `PointIrrep` | `Molecule::Irrep` | its partners | the axial number (section 5) |
| `BlochIrrep` | `BlochQN` | the k points of its star | k |
| `SpinIrrep` | the value `Spin` | 2 for the doublet, 1 for up or down | the channel |
| `SpaceSpinIrrep` | the struct `Irrep` | the product of the two | the spatial irrep, the spin irrep |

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

**Two kinds of product, kept apart.**  Irreps of two *different* groups make one irrep, and the dimensions multiply: that is `SpaceSpinIrrep`, and g or u inside a point group's label.  Two irreps of the *same* group fall apart into a sum: that is
`DirectCoupling` above, and `SelectionRule` (k and q give k+q).  The three directions of a lattice would be of the first kind for translations alone.  As soon as rotations join, a star of k points is one irrep and no direction stands alone.
So there is no general product class.  If a second client turns up, `SpaceSpinIrrep` is where to start.

## 5. Molecules with an axis: Λ, and m modulo n

The user: *"ok but eventually we need to handle those cases."*  They fit in as the numbers of a `PointIrrep`:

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

## 6. The steps

| | What | Hub change? | Numbers |
|---|---|---|---|
| I1 | The angular factors into qcSymmetry, after the check of section 3 | no | none move |
| I2 | `AnalyticSeed` in place of `AoLMultiplet`; the radial function back to qcBasisSet | no: `AoLMultipletSource` is not a hub | none move |
| I3 | The axial number and its clients 1 to 3 | no | none; names of linear molecules |
| I4 | The rename: `Symmetry` to `Irrep`, and today's struct to `SpaceSpinIrrep`, each family's label to its name in section 4 | **yes** | none move |
| I5 | The Dirac atom as one level; `ChannelOf` and `Dimension` in place of `.ms` and the hand-written 2 | maybe | open-shell Dirac atoms can move |
| I6 | The three bookkeeping questions off the class | maybe | none move |

- **Order.**  I1 to I3 are small and do not depend on each other.  I4 is wide and mechanical: 115 production files name `Irrep` and 57 name `Symmetry` or `sym_t`.  It should go in alone, on a day when the other lanes have merged.
- **The hub change of I4** touches six hub modules: `qchem.BasisSet`, `IrrepBasisSet`, `ChargeDensity`, `WaveFunction`, `WaveFunction.SCF` and the response's `TransitionFock`.  The diff comes to the user before it is built.
- **Saved states** find their blocks by the label's text and a spin number.  Both stay as they are, except in I5, where a Dirac atom has one block for two.
- **Speed.**  Maps keyed by an irrep are searched often, and the order of comparison was measured (69 to 82 ns).  I4 measures it again.

## 7. What the user decides

1. Section 2: `AnalyticSeed` replaces `AoLMultiplet`, and a radial atom's evaluators do not derive from it.
2. Section 4: the names, and the Dirac atom as one level.
3. Section 6: the order, with I4's hub diff to follow.
