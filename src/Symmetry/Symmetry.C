// File: Symmetry.C  Abstract interface for a symmetry-group irrep label.  Most concretes are spatial (spin
// is added on top by Irrep), but the relativistic double group (SphericalSpinor, Ωκ) is spin-orbit coupled --
// see CarriesSpin().

//! \brief qchem.Symmetry: the face of a symmetry label, which names one block of orbitals.
//! \ingroup qcSymmetry
//!
//! Orbitals of different symmetry do not mix, so every matrix falls into blocks, and a label says which block: the \f$l\f$ of an atom, the irrep of a molecule, the
//! wave vector \f$k\f$ of a crystal.  A label is held through \c sym_t and is used as a key: the order compares what the labels say, never where they are stored.
//!
//! \c SequenceIndex numbers the labels of one family.  Two families, or two k meshes, use the same numbers, so a key also holds the \c IndexSpaceKey that says what
//! the number counts.
//!
//! Labels are made by \ref SymmetryFactory_usage "qchem.Symmetry.Factory".  Spin is added by \ref SymmetryIrrep_usage "qchem.Symmetry.Irrep".
//!
//! \anchor SymmetryLabel_usage
//! \par Usage
//! \include Symmetry/examples/Symmetry.C
export module qchem.Symmetry;
import std.compat;
export import qchem.Types;


export namespace qchem::Symmetry
{
//! \brief The families of labels.  It is the first field of \c IndexSpaceKey, so keys of two families are never equal.
enum class Family : std::uint8_t { Unit, PointGroup, Spherical, SphericalSpinor, Bloch };

//! \brief One component of a k mesh's shift, as a field of a key: compared by its exact value.
//!
//! -0 becomes +0, so one mesh has one key.  NaN and infinity throw.
// Why a type: a bare double member would make IndexSpaceKey's defaulted <=> a partial order (NaN).  Why not "twice the shift as an integer":
// a run may state any shift, 0.249 for instance (GPW.GeneralK_*).
struct ExactShift
{
    ExactShift() = default;              //!< +0
    explicit ExactShift(double s) : value(s+0.0) {if (!std::isfinite(s)) Unkeyable(s);}   //!< s + 0.0: −0 becomes +0
    [[noreturn]] static void Unkeyable(double s);   //!< THROWS std::invalid_argument naming \a s
    double value=0.0;
    friend std::strong_ordering operator<=>(const ExactShift& a, const ExactShift& b) {return std::strong_order(a.value,b.value);}
    friend bool operator==(const ExactShift& a, const ExactShift& b) {return std::strong_order(a.value,b.value)==0;}
};

//! \brief What a label's \c SequenceIndex counts: two labels are equal only when both this and the index agree.
//!
//! The irrep number 1 of a point group, the \f$l=1\f$ of an atom and the point 1 of a k mesh are different things.  The key is the family, and then every parameter
//! that the index depends on.  Fields that a family does not use are zero.
// Ruled by the user 2026-12-16 (D-IRREP-INDEX-COLLIDE): "Yes, go with the defaulted <=> struct key.  OK built into c++, even better."  A strong order,
// unique by construction, the same in every run and on every thread: no first-seen table, no strings.
struct IndexSpaceKey
{
    Family                family=Family::Unit;
    int                   group=0;                    //!< \c PointGroup: the abelian group's id; 0 otherwise
    std::array<int,3>     N{0,0,0};                   //!< \c Bloch: the k-mesh divisions; zero otherwise
    std::array<ExactShift,3> shift{};                 //!< \c Bloch: the mesh shift; zero otherwise
    auto operator<=>(const IndexSpaceKey&) const = default;
};
static_assert(std::is_same_v<decltype(IndexSpaceKey{}<=>IndexSpaceKey{}), std::strong_ordering>);

//! \brief A symmetry label: which block, in what order, and with how many partners.
//!
//! A label does no physics.  It is held as a \c sym_t, and the classes behind it are the \f$l\f$ (and \f$m\f$) of an atom, the \f$\kappa\f$ (and \f$m_j\f$) of a
//! relativistic one, \c Molecule::Irrep, \c Lattice_3D::BlochQN and the one of \c UnitFactory, for no symmetry.
class Symmetry
{
public:
    virtual ~Symmetry() {};
    virtual size_t SequenceIndex() const=0;         //!< the label's number within its index space
    //! \brief What \c SequenceIndex counts.  Two classes that share one numbering (an atom's labels with and without \f$m\f$) give the same key.
    virtual IndexSpaceKey Space() const=0;
    //! The name of the index space, for messages and reports: "PointGroup C2v", "Bloch N=(4,4,4) shift=(0,0,0)".  Never a key.
    virtual std::string IndexSpace() const;
    //! How many orbitals share one level, spin not counted (\c Irrep adds it).
    virtual size_t GetDegeneracy     () const=0;
    virtual size_t GetPrincipleOffset() const=0;    //!< what a level's number is raised by when it is printed: \f$l\f$ for an atom, whose first p level is 2p
    //! \brief The block's weight in a sum over blocks: 1, except for a k point, where it is one over the number of points of the full mesh.
    //!
    //! A k point that stands for its whole star has the size of the star as its degeneracy, not in this weight.
    virtual double GetWeight         () const {return 1.0;}
    //! \brief Can the block's functions be chosen real?  True for atoms and molecules; for a crystal only where \f$2k\f$ is a reciprocal-lattice vector.
    //!
    //! A block's matrices are real when this is true and every term of the Hamiltonian keeps them real.
    virtual bool   IsReal             () const {return true;}
    //! \brief Does the label already include the spin?  True only for the relativistic labels, where \f$\kappa\f$ encodes \f$j=l\pm\tfrac12\f$; the \c Irrep then has \c Spin::None.
    virtual bool   CarriesSpin        () const {return false;}
    //! \brief Do equal eigenvalues in two blocks belong to one level?
    //!
    //! True for k points: the points of one star have the same bands by symmetry.  False for atoms and molecules, where two equal levels of different symmetry are an
    //! accident and are listed apart.
    virtual bool   MergeAcrossIrreps  () const {return false;}
    //! \brief The label as text: "s", "A1", "(0.5,0,0)".
    //!
    //! The text is also a key: a saved state finds its blocks by it.  A change to a family's text makes the states that hold it unreadable.
    // SymmetryLabels.EachFamilysTextIsPinned holds every family's text.
    virtual std::string GetLabel     () const=0;
};

//! \brief The order of two labels: by \c SequenceIndex, then by \c IndexSpaceKey.  A strong order, the same in every run and on every thread.
// Ruled by the user 2026-12-16 (D-IRREP-INDEX-COLLIDE).  THE INDEX COMES FIRST for speed: it decides almost every comparison of a map walk with one
// virtual call, and Space() builds a 48-byte key.  Measured 2026-12-16: space first took a map<Irrep> find from 95 to 331 ns; index first, 69-82 ns.
// The address test is a shortcut for one object compared with itself, not a pointer key: equal labels at two addresses compare through their keys.
inline std::strong_ordering Compare(const Symmetry& a, const Symmetry& b)
{
    if (&a==&b) return std::strong_ordering::equal;
    if (const auto c=a.SequenceIndex()<=>b.SequenceIndex(); c!=0) return c;
    return a.Space()<=>b.Space();
}

} //namespace
//! A symmetry label of any family, shared and read-only.
export using sym_t=std::shared_ptr<const qchem::Symmetry::Symmetry>;

//! \brief Orders \c sym_t by \c Symmetry::Compare: by what the labels say, never by their addresses.
export struct SymmetryOrder
{
    bool operator()(const sym_t& a, const sym_t& b) const {return qchem::Symmetry::Compare(*a,*b)<0;}
};
//! \brief A map keyed by a label without spin: for what depends only on a block's functions, which both spins share.
export template <class V> using SymMap=std::map<sym_t, V, SymmetryOrder>;
