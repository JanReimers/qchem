// File: Symmetry/AbelianGroup.C  The concrete abelian point group used for SCF blocking.
//! \file Symmetry/Molecule/AbelianGroup.C
//! \brief The concrete abelian point group used for SCF blocking.
//! \ingroup qcSymmetry
//
// Stage 3a-ii: detect the full group, take its abelian-subgroup character table, and build a
// concrete SymOp for each operation tag in the molecule's own axis frame (principal axis = z,
// plus secondary C2 axes / mirror normals as x,y).  Every constructed operation is verified
// against the geometry.  The result (character table + matching operations) is exactly what
// the SALC projector consumes: chi(g) paired with the operation rep M(g).
export module qchem.Symmetry.Molecule.AbelianGroup;
import std.compat;
export import qchem.Symmetry.Molecule.PointGroup;       // SymPoint, SymOp, DetectPointGroup, finders
export import qchem.Symmetry.Molecule.CharacterTable;   // CharacterTable

export namespace qchem::Symmetry::Molecule
{

struct AbelianGroup
{
    CharacterTable     table;   // symbol, opTags, irreps (Mulliken labels), characters
    std::vector<SymOp> ops;     // concrete operations aligned to the molecule, one per opTag
    rvec3_t            ez, ex, ey;   //!< the orthonormal frame the ops were built in (z principal, x secondary)
};

//! A STATED abelian subgroup (user ruling 2026-12-17): its group name and, optionally, its frame -- \a z the principal axis, \a x the
//! secondary one (Cartesian directions; need not be unit).  An unstated axis is taken from the points' own symmetry elements.
struct AbelianChoice
{
    std::string            group;
    std::optional<rvec3_t> z, x;
};

//! Why \a stated is NOT an abelian subgroup of the points' symmetry at \a tol (empty when it is): an unknown group, axes that are not
//! perpendicular, or an operation that does not map the points onto themselves.
std::string WhyNotSubgroup(const std::vector<SymPoint>& pts, double tol, const AbelianChoice& stated);

//! The abelian group whose irreps block the SCF, with its operations about the centroid of \a pts: \c PointGroup::abelian, or the STATED one.
//! The operations are exactly a group, whatever the rounding of the coordinates, and each maps the points onto themselves within \a tol.
//! Throws \c std::invalid_argument when \a stated is not a subgroup (ask \c WhyNotSubgroup first).
AbelianGroup BuildAbelianGroup(const std::vector<SymPoint>& pts, double tol, const std::optional<AbelianChoice>& stated=std::nullopt);

} //namespace
