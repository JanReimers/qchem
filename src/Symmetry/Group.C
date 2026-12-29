// File: Symmetry/Group.C  The Group face: ONE vocabulary for every group the symmetry chain H ⊆ G_ρ ⊆ Go ∩ G_Ven compares.
//
// Design: lane H's Group-face note (side-session notes, 2026-11-19), ruled by the user 2026-11-19 ("1-7) Agree with all of your
// recommendations"; face comments: ONE name `Contains` for a generator and for a group; no public generator list).  Here are
// the face, its Generator record, three realizations (finite, crystal, affine stabiliser) built by factories from operation lists, and
// the exact intersection table.
//
// Frame: EVERY operation a Group speaks is CARTESIAN (a.u.): r -> R r + t, R orthogonal.  The native kinds keep their own frames
// (a crystal's W is fractional) and the factories convert once, R = A W A^-1, t = A tau.
//
// Spaces: a group acts on r, on spin, or jointly on both (magnetic).  A magnetic (Shubnikov) group is NOT a product of an r group
// and a spin group: the SPACES factor (r ⊗ spin) and every element is a pair (g, σ), but the group is a SUBGROUP of G_r × G_spin,
// and the moment pattern selects which pairs survive (note §2.4, user 2026-11-19).  Its elements are ops carrying σ.

//! \brief qchem.Symmetry.Group: one set of questions for every kind of group: does it contain this, and what do two groups have in common?
//! \ingroup qcSymmetry
//!
//! An atom's group has every rotation, a crystal's has the translations of its lattice, a molecule's is a short list.  \c Group answers for all three, without a
//! list of the operations: a \c Generator may be one operation or a whole family, such as all rotations about a point.
//!
//! Every operation given to a \c Group or received from one is Cartesian (bohr); only \c CrystalGroup and \c DetectedCrystalGroup read fractional ones.
//!
//! \anchor SymmetryGroup_usage
//! \par Usage
//! \include Symmetry/examples/Group.C
export module qchem.Symmetry.Group;
import std.compat;
export import qchem.Symmetry.SymOp;               // SymOp {W|tau, sigma}, read here in the CARTESIAN frame
export import qchem.Outcome;

export namespace qchem::Symmetry
{

//! \brief What a group acts on: positions, spin, or both together.  Two groups form a direct product only when they act on different spaces.
enum class Space { R=1, Spin=2, RSpin=3 };

//! \brief When two operations count as equal.  Whoever makes a group states it, from how the group was found.
//!
//! The entries of the rotations must agree within \a angle, and the translations within \a length.  Between two groups the looser of the two is used.
struct GroupTolerance
{
    double length;   //!< a.u.: translations, centres, lattice-vector integrality (|A (f - round f)|)
    double angle;    //!< dimensionless: entries of R, and parallelism of axes (|n x n'|)
};

//! \brief The rotations of the spin: all of them (\c SU2, one channel), or those about one axis (\c U1, two channels).
struct SpinRotationGroup
{
    enum class Kind { SU2, U1 };
    Kind    kind;
    rvec3_t axis;    //!< the quantization axis (U1 only)
};

//! \brief Something a group may contain: one operation, or a whole family such as all rotations about a point.
//!
//! A family is exact: it is stored as what it is, never as a sample of its operations.  Exactly one kind is held, and reading another throws.  Most code only makes a
//! generator and hands it to \c Group::Contains.
class Generator
{
public:
    enum class Kind { Op, Translations, FullRotations, AxialRotations, SpinRotations };

    //! A discrete Cartesian op {R|t, σ}: r -> R r + t, R orthogonal.
    static Generator Op            (const SymOp& g);
    //! T(L): every lattice translation; \a A's COLUMNS are the lattice vectors (a.u.), full rank.
    static Generator Translations  (const Matrix3D<double>& A);
    //! O(3)_c: every orthogonal op (proper AND improper) that fixes the point \a c.
    static Generator FullRotations (const rvec3_t& c);
    //! SO(2) about the line through \a c along \a n: every proper rotation about that axis.  \a n need not be normalized.
    static Generator AxialRotations(const rvec3_t& c, const rvec3_t& n);
    //! Rotations of the spin.
    static Generator SpinRotations (const SpinRotationGroup& s);

    Kind GetKind() const {return itsKind;}
    // Typed accessors (the realizations' reads): each THROWS unless its realization is the populated one.
    SymOp                    GetOp          () const;
    Matrix3D<double>         GetLattice     () const;   //!< Translations
    rvec3_t                  GetCentre      () const;   //!< FullRotations, AxialRotations
    rvec3_t                  GetAxis        () const;   //!< AxialRotations (unit)
    const SpinRotationGroup& GetSpinGroup   () const;   //!< SpinRotations

private:
    explicit Generator(Kind k) : itsKind(k) {}
    Kind                             itsKind;
    std::optional<SymOp>             itsOp;
    std::optional<Matrix3D<double>>  itsLattice;
    std::optional<rvec3_t>           itsCentre;
    std::optional<rvec3_t>           itsAxis;
    std::optional<SpinRotationGroup> itsSpin;
};

class Group;
using GroupPtr=std::shared_ptr<const Group>;

//! \brief Where a structure lets a grid or a set of functions be placed: on its lattice, and about its centre.
//!
//! Either may be missing.  A uniform mesh needs the lattice, and a set of functions of the radius alone needs the centre.
// User 2026-11-21: "We know any radial forces O(3) without creating lists of r,w pairs".  The kind of a point set fixes the type of group it forces; the frame
// says only where.
struct Frame
{
    std::optional<Matrix3D<double>> lattice;   //!< columns = the lattice vectors (a.u.)
    std::optional<rvec3_t>          centre;    //!< the one point a rotation family is about
};

//! \brief A group, asked rather than listed.
//!
//! - \c Contains with a \c Generator: does the group hold this operation, or this whole family?
//! - \c Contains with a \c Group: is it a subgroup?
//! - \c Intersect: the largest group inside both.  It fails, with the reason, for two lattices that have no common multiple.
//!
//! The answers are exact within the tolerance: nothing is sampled.
// How Intersect works: a side that is finite modulo its translations lists its operations and the other filters them; two continuous families meet in a closed
// table (O(3) about c with O(3) about c' is every operation that fixes the line through both); two lattices meet by whole-number arithmetic.
//
// There is NO public generator list (user 2026-11-19: "What do clients do with std::vector<Generator>?  Why not ask Group to do that operation?").  A new client
// that wants one, or the canonical form below, asks the user first, with its reason.
class Group
{
public:
    virtual ~Group()=default;

    virtual bool  Contains(const Generator& g) const=0;          //!< a discrete op OR a whole family
            bool  Contains(const Group&     h) const;            //!< H ⊆ G (every generator of H is contained)
    Outcome<GroupPtr,std::string> Intersect(const Group& o) const;  //!< G ∩ O; fails only for incommensurate lattices
    virtual Space ActsOn() const=0;
    virtual std::string Describe() const=0;                      //!< one line for a report or a refusal message
    //! \brief Does the group have three independent translations, so that a sum over a lattice makes sense?
            bool  HasLattice() const;
    //! \brief The lattice and the centre that the group offers (\c Frame).
    //!
    //! A crystal's group gives its lattice; an atom's gives the point it rotates about.  A molecule's gives neither: none of its atoms is special.
            Frame MakeFrame() const;

    //! \brief How a group is stored.  For the code of this module only.
    struct Form
    {
        enum class Kind { Finite, Crystal, Stabiliser };
        Kind                 kind;
        std::vector<SymOp>   ops;        //!< Finite: every element; Crystal: one rep per coset of the lattice
        Matrix3D<double>     lattice;    //!< Crystal: columns = the FULL translation lattice
        rvec3_t              centre;     //!< Stabiliser: a point of the fixed subspace
        std::vector<rvec3_t> directions; //!< Stabiliser: 0 (a point) or 1 (a line) unit direction
        GroupTolerance       tol;
    };

protected:
    virtual Form                   GetForm   () const=0;
    //! What \c Contains(Group) asks about, one by one.
    std::vector<Generator>         Generators() const;
};

// ---------------------------------------------------------------------------------------------------------------------------
//  Factories: the ONLY place the native kinds become Groups (CLAUDE.md: factories concentrate the concrete associations).

//! O(3)_c: the full rotation group about the point \a c (a free atom's spatial group).
GroupPtr PointRotationGroup(const rvec3_t& c, const GroupTolerance& tol);
//! C∞v about the line through \a c along \a n: every orthogonal op fixing the line pointwise.
GroupPtr LineRotationGroup(const rvec3_t& c, const rvec3_t& n, const GroupTolerance& tol);
//! T(L): the pure lattice translations; \a A's columns are the lattice vectors (a.u.).
GroupPtr TranslationGroup(const Matrix3D<double>& A, const GroupTolerance& tol);
//! A finite group from Cartesian ops, CLOSED under composition here (a generating set is enough).  THROWS if the closure does not
//! stay finite (more than \c kMaxFiniteOrder elements: the ops are not a finite group at this tolerance).
GroupPtr FiniteGroup(const std::vector<SymOp>& cartesianOps, const GroupTolerance& tol);
//! A molecule's group from its operations about \a origin.  \a name leads the text of \c Describe; a molecule that gives only part of its group says so there, for
//! example "D2h (abelian subgroup of D6h)".
GroupPtr FiniteGroup(const std::vector<SymOp>& pointOps, const rvec3_t& origin, const GroupTolerance& tol, const std::string& name={});
//! \brief A crystal's group.  \a fractionalOps use the axes of the cell \a A, whose columns are the lattice vectors in bohr.
//!
//! If the cell is not primitive, the translations among the operations join the lattice.  If an operation flips the spin, the group acts on positions and spin together.
GroupPtr CrystalGroup(const std::vector<SymOp>& fractionalOps, const Matrix3D<double>& A, const GroupTolerance& tol);
//! \brief \c CrystalGroup for operations that were found by a search, which may not form a group.
//!
//! When the atoms are only nearly symmetric, each operation may pass the search's tolerance while a product of two does not.  This fails then, with the reason;
//! \c CrystalGroup trusts what it is given.
Outcome<GroupPtr,std::string> DetectedCrystalGroup(const std::vector<SymOp>& fractionalOps, const Matrix3D<double>& A, const GroupTolerance& tol);

//! \brief The tolerance of a group that was built, not found: only rounding needs room.
inline constexpr GroupTolerance kExactTolerance{.length=1e-10, .angle=1e-10};
//! \brief The tolerance for asking whether a structure's group holds a lattice or all rotations about a site: no real geometry is a close case.
inline constexpr GroupTolerance kAdmissionTolerance{.length=1e-4, .angle=1e-4};
//! The group with the identity only.
GroupPtr TrivialGroup();

//! The largest finite group \c FiniteGroup will close (O_h × a flip is 96; this leaves room and still stops a runaway closure).
inline constexpr size_t kMaxFiniteOrder=1024;

} //namespace
