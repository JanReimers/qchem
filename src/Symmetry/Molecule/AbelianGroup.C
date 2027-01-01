// File: Symmetry/AbelianGroup.C  The concrete abelian point group used for SCF blocking.
//
// Stage 3a-ii: detect the full group, take its abelian-subgroup character table, and build a
// concrete SymOp for each operation tag in the molecule's own axis frame (principal axis = z,
// plus secondary C2 axes / mirror normals as x,y).  Every constructed operation is verified
// against the geometry.  The result (character table + matching operations) is exactly what
// the SALC projector consumes: chi(g) paired with the operation rep M(g).

//! \brief qchem.Symmetry.Molecule.AbelianGroup: the group that sorts a molecule's orbitals, with its operations placed on the molecule.
//! \ingroup qcSymmetry
//!
//! \c BuildAbelianGroup joins a character table to the operations of one molecule, column by column.  The caller may ask for a smaller group, or for given axes;
//! \c WhyNotSubgroup says why a request cannot be met.  The molecule's whole group, with its name, comes from \ref SymmetryStructureSymmetry_usage "StructureSymmetry".
//!
//! An atom is a \c SymPoint: a number for its kind, and a position.  All operations act about the centre of the atoms (\c Centroid).
//!
//! \anchor SymmetryAbelianGroup_usage
//! \par Usage
//! \include Symmetry/examples/AbelianGroup.C
export module qchem.Symmetry.Molecule.AbelianGroup;
import std.compat;
export import qchem.Types;                              // rvec3_t
export import qchem.Symmetry.SymOp;                     // SymOp {W|tau}: the one operation type
export import qchem.Symmetry.Molecule.CharacterTable;   // CharacterTable

export namespace qchem::Symmetry::Molecule
{

//! An atom: its kind (the atomic number, say) and its position.  An operation may exchange atoms of one kind only.
struct SymPoint
{
    int     species;
    rvec3_t r;
};

//! The mean position, each point counted once.  Every symmetry operation leaves it in place.
rvec3_t Centroid(const std::vector<SymPoint>& pts);

//! \brief The operations of the table \a t with the principal axis along \a z and the second one along the part of \a x perpendicular to it, one per column.
//!
//! They are \f$\{W|0\}\f$ with \f$W\f$ Cartesian, and exactly a group, however far \a x is from perpendicular.  Whether they are symmetries of anything is for the caller to
//! check.
std::vector<SymOp> AbelianOpsInFrame(const CharacterTable& t, const rvec3_t& z, const rvec3_t& x);

//! A character table and, column by column, the operations of one molecule.
struct AbelianGroup
{
    CharacterTable     table;
    std::vector<SymOp> ops;          //!< one per column of the table
    rvec3_t            ez, ex, ey;   //!< the orthonormal frame the ops were built in (z principal, x secondary)
};

//! \brief A group asked for by name, and optionally its axes: \a z the principal one, \a x the second.
//!
//! They are Cartesian directions of any length.  An axis that is not given is taken from the atoms.
struct AbelianChoice
{
    std::string            group;
    std::optional<rvec3_t> z, x;
};

//! Why \a stated is NOT an abelian subgroup of the points' symmetry at \a tol (empty when it is): an unknown group, axes that are not
//! perpendicular, or an operation that does not map the points onto themselves.
std::string WhyNotSubgroup(const std::vector<SymPoint>& pts, double tol, const AbelianChoice& stated);

//! The abelian group whose irreps block the SCF, with its operations about the centroid of \a pts: the STATED one, or the largest of the eight that the points have (C2v
//! before D2 before C2h, and Cs before C2 before Ci, where a group has several of one size).
//! The operations are exactly a group, whatever the rounding of the coordinates, and each maps the points onto themselves within \a tol.
//! Throws \c std::invalid_argument when \a stated is not a subgroup (ask \c WhyNotSubgroup first).
AbelianGroup BuildAbelianGroup(const std::vector<SymPoint>& pts, double tol, const std::optional<AbelianChoice>& stated=std::nullopt);

} //namespace
