// File: Symmetry.C  Abstract interface for a symmetry-group irrep label.  Most concretes are spatial (spin
//! \file Symmetry/Symmetry.C
//! \brief Abstract interface for a symmetry-group irrep label.
//! \ingroup qcSymmetry
// is added on top by Irrep), but the relativistic double group (SphericalSpinor, Ωκ) is spin-orbit coupled --
// see CarriesSpin().
export module qchem.Symmetry;
import std.compat;
export import qchem.Types;


export namespace qchem::Symmetry
{
//! \brief The symmetry FAMILY a \c SequenceIndex counts in.  The first field of \c IndexSpaceKey, so keys of different families never
//! compare equal, and their order is fixed by this enum, never by which family a run saw first.
enum class Family : std::uint8_t { Unit, PointGroup, Spherical, SphericalSpinor, Bloch };

//! \brief A Bloch mesh shift as an ORDERED KEY FIELD: the shift's exact value, ordered by \c std::strong_order (IEEE totalOrder),
//! so \c IndexSpaceKey's defaulted \c <=> stays a \c std::strong_ordering (a bare \c double member would make it partial: NaN is
//! unordered).  Not "twice the shift as an integer": a general-k probe states shifts like 0.249 (GPW.GeneralK_*), and the key must
//! hold any finite shift exactly.  −0 is normalised to +0 (one mesh, one key); NaN and ±∞ THROW at construction, naming the value.
struct ExactShift
{
    ExactShift() = default;              //!< +0
    explicit ExactShift(double s) : value(s+0.0) {if (!std::isfinite(s)) Unkeyable(s);}   //!< s + 0.0: −0 becomes +0
    [[noreturn]] static void Unkeyable(double s);   //!< THROWS std::invalid_argument naming \a s
    double value=0.0;
    friend std::strong_ordering operator<=>(const ExactShift& a, const ExactShift& b) {return std::strong_order(a.value,b.value);}
    friend bool operator==(const ExactShift& a, const ExactShift& b) {return std::strong_order(a.value,b.value)==0;}
};

//! \brief THE INDEX SPACE a \c SequenceIndex counts in, as an ORDERED KEY (CleanCode D-IRREP-INDEX-COLLIDE; user ruling 2026-12-16:
//! "Yes.  A lot rests on those keys." and "Yes, go with the defaulted <=> struct key.  OK built into c++, even better.").
//!
//! Indices from different families collide (a point-group irrep 1, \c UnitQN's 1, an atom's l = 1), and a \c BlochQN's index depends
//! on its mesh N and shift.  So the key is the family, then every parameter the index depends on: for \c PointGroup the group's id
//! (\c Molecule::PointGroupId), for \c Bloch the mesh N and the shift.  Unused fields stay zero.  The defaulted \c <=> is the
//! lexicographic order of the fields: a strong order, unique by construction, the same in every run and on every thread (no
//! first-seen table, no strings).  \c Symmetry::IndexSpace() renders it for messages and reports.
struct IndexSpaceKey
{
    Family                family=Family::Unit;
    int                   group=0;                    //!< \c PointGroup: the abelian group's id; 0 otherwise
    std::array<int,3>     N{0,0,0};                   //!< \c Bloch: the k-mesh divisions; zero otherwise
    std::array<ExactShift,3> shift{};                 //!< \c Bloch: the mesh shift; zero otherwise
    auto operator<=>(const IndexSpaceKey&) const = default;
};
static_assert(std::is_same_v<decltype(IndexSpaceKey{}<=>IndexSpaceKey{}), std::strong_ordering>);

//! \brief Abstract SPATIAL symmetry label of an orbital/irrep -- the base of the quantum-number hierarchy
//! (spin is added on top by \c Irrep).  Pure quantum-number identity: the concretes (\c Molecule::Irrep for
//! point-group irreps, \c Yl / \c Ylm and \c Ωκ / \c Ωκmj for atomic/Dirac NLManifolds, \c BlochQN for crystal
//! k-points, \c UnitQN for no symmetry) carry only their labelling data.  The class does no physics -- it
//! provides an ORDERING key (\c SequenceIndex, for sorting/caching irreps) plus block metadata (degeneracy,
//! BZ weight).  Passed around polymorphically as \c sym_t.
class Symmetry
{
public:
    virtual ~Symmetry() {};
    virtual size_t SequenceIndex() const=0;         //!< monotone ordering key (defines \c operator< on irreps)
    //! \brief THE INDEX SPACE \c SequenceIndex counts in, as an ordered key: two symmetries' indices are COMPARED only when their spaces
    //! are equal, and every irrep / symmetry key orders by (space, index[, spin]) (\c SymmetryOrder, \c Irrep, \c SpatialIrrep).  A family
    //! may span several concretes that share one index scheme (\c Yl and \c Ylm are one space, "Spherical").  Pure virtual: a new
    //! concrete must answer.
    virtual IndexSpaceKey Space() const=0;
    //! The index space's printable name ("PointGroup C2v", "Bloch N=(4,4,4) shift=(0,0,0)"), built from \c Space(), for messages and
    //! reports only -- never a key.  A family that knows a better name for one of its parameters overrides it (the point group's symbol).
    virtual std::string IndexSpace() const;
    //! Spatial degeneracy of the block.  Does NOT include spin degeneracy -- that is handled by \c Irrep/\c Spin.
    virtual size_t GetDegeneracy     () const=0;
    virtual size_t GetPrincipleOffset() const=0;    //!< offset added to the principal QN (for atoms this is \a l)
    //! \brief Brillouin-zone integration weight of this symmetry's block.  1 for ordinary symmetries; a
    //! Bloch k-point returns the UNIFORM per-point sampling weight \f$1/N_\mathrm{mesh}\f$ -- its k-star
    //! multiplicity lives in \c GetDegeneracy (the ATOM NLMANIFOLD CONVENTION: one stored representative per
    //! star, like an atom's NLManifold), so the BZ average is \f$\sum_\mathrm{blocks} w\,\rho_\mathrm{block}\f$
    //! with the star already inside each block's occupations/density.
    virtual double GetWeight         () const {return 1.0;}
    //! \brief Can this irrep's basis functions be chosen REAL (making S, T, V real-symmetric)?
    //! The basis-type half of doc/RealComplexPlan.md's rule: block is real ⇔ irrep.IsReal() ∧ every
    //! term.PreservesReal().  Default \c true -- point-group irreps, atomic \c Yl / \c Ylm NLManifolds and
    //! \c UnitQN all admit real functions (complex point-group irreps are a CONVENTION, not a necessity:
    //! real combinations always exist for a real H, and the SALC machinery already takes them).  The one
    //! override is \c BlochQN: \f$\chi^k=\sum_R e^{ikR}\chi\f$ is real iff \f$2k\f$ is a reciprocal
    //! lattice vector (a TRIM point) -- an EXACT integer fact there, no tolerance.
    virtual bool   IsReal             () const {return true;}
    //! \brief Does this irrep label already carry spin (spin-orbit coupled)?  \c false for ordinary spatial
    //! symmetries -- spin is layered on top by \c Irrep, whose \a ms is the non-relativistic spin channel.
    //! \c true only for the relativistic double group (\c SphericalSpinor), where \f$\kappa\f$ encodes
    //! \f$j=l\pm\tfrac12\f$; there the layer-2 \a ms is \c Spin::None (spin is already in \f$\kappa\f$).
    virtual bool   CarriesSpin        () const {return false;}
    //! \brief May energy levels of DIFFERENT irreps of this symmetry kind form ONE degenerate multiplet when
    //! their eigenvalues coincide (within the caller's MergeTol)?  \c false for ordinary spatial symmetries:
    //! an accidental cross-irrep degeneracy is NOT a multiplet, and atom/molecule configuration labels must stay
    //! distinct.  \c true for crystal k-points (\c BlochQN): a k-STAR of band levels is one
    //! symmetry-degenerate multiplet of the crystal group, split across k-blocks only by bookkeeping -- the
    //! \c EnergyLevels reporting layer merges them so an equal-eigenvalue star displays as one level (and
    //! the SCF cfg change-flag stops flapping on the ULP ordering of exact cross-k ties).
    virtual bool   MergeAcrossIrreps  () const {return false;}
    //! \brief This block's label ("s", "A1", "(0.5,0,0)"), for messages, console tables and the run report.  ⚠ ITS TEXT IS ALSO A KEY: a state
    //! file finds its blocks by it, the orbital-table store and the up/down pairing of the level table build theirs from it.  So changing a
    //! family's text orphans the saved states that hold it; the test SymmetryLabels.EachFamilysTextIsPinned holds every one.
    virtual std::string GetLabel     () const=0;
};

//! \brief THE STRONG ORDER of two symmetries (CleanCode D-IRREP-INDEX-COLLIDE, user ruling 2026-12-16): \c SequenceIndex, then the
//! \c IndexSpaceKey.  Unique by construction: two families' or two meshes' equal indices differ in the second field, so they are
//! two keys.  Index FIRST is the hot-path choice: almost every comparison in a map walk is decided by one virtual \c SequenceIndex,
//! and \c Space() (a 48-byte key behind a second virtual) is built only on an index tie -- in a \c find, about once, at the final
//! equality test.  Within one space this is exactly the old \c SequenceIndex order; across spaces it is fixed by the key, the same
//! in every run and on every thread.  DO NOT move the space first: measured 2026-12-16, a space-first key took a map<Irrep> find
//! from 95 to 331 ns (every comparison built the key); index first, 69-82 ns.
//! The same OBJECT is equal to itself without building a key: an identity shortcut, not a pointer key (equal objects at two
//! addresses still compare through their keys).  Real maps mostly meet the basis block's own \c sym_t, so a \c find's final
//! equality test is usually this.
inline std::strong_ordering Compare(const Symmetry& a, const Symmetry& b)
{
    if (&a==&b) return std::strong_ordering::equal;
    if (const auto c=a.SequenceIndex()<=>b.SequenceIndex(); c!=0) return c;
    return a.Space()<=>b.Space();
}

} //namespace
//! Polymorphic handle for any concrete \c Symmetry (shared, const) -- the spatial part of an \c Irrep.
export using sym_t=std::shared_ptr<const qchem::Symmetry::Symmetry>;

//! \brief Ordering of SPATIAL symmetries by \c Symmetry::Compare (index, then index space) -- the comparator behind \c SymMap.
//! Compares the SYMMETRY, never the pointer (CLAUDE.md: no keying off pointers), exactly as \c Irrep's
//! \c operator< does one level up.
export struct SymmetryOrder
{
    bool operator()(const sym_t& a, const sym_t& b) const {return qchem::Symmetry::Compare(*a,*b)<0;}
};
//! \brief A map keyed by the SPATIAL symmetry of a basis block (V1.37 step 3).  This is the key for
//! anything that is a property of the BLOCK'S FUNCTIONS and shared by every spin channel over them -- a
//! \f$\Phi\f$ table, a 3-centre tensor, an adjoint view.  Those caches used to be keyed by
//! \c Irrep(Spin::None, sym), borrowing the folded doublet's LABEL as a spin-erased key; a block's spatial
//! identity is \c Symmetry, and this says so.
export template <class V> using SymMap=std::map<sym_t, V, SymmetryOrder>;
