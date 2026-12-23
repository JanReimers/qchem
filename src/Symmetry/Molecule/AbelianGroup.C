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
    rvec3_t            ez, ex, ey;   //!< the frame the ops were built in (z principal, x secondary), for the run report
};

//! A STATED abelian subgroup (user ruling 2026-12-17): its group name and, optionally, its frame -- \a z the principal axis, \a x the
//! secondary one (Cartesian directions; need not be unit).  An unstated axis is taken from the points' own symmetry elements.
struct AbelianChoice
{
    std::string            group;
    std::optional<rvec3_t> z, x;
};

//! Is \a group one of the 8 abelian groups that have irrep blocks: C1, Ci, Cs, C2, C2h, C2v, D2, D2h?
bool IsAbelianGroupName(const std::string& group);

//! The ops of abelian table \a t in the frame (\a ez, \a ex), one per op tag, as \f$\{W|0\}\f$ with \a W Cartesian (unit-normalised axes;
//! ey = ez x ex).  No geometry: the caller checks the ops are symmetries of what it imposes them on.
std::vector<SymOp> AbelianOpsInFrame(const CharacterTable& t, const rvec3_t& ez, const rvec3_t& ex);

//! Why \a stated is NOT an abelian subgroup of the points' symmetry at \a tol (empty when it is): an unknown group, axes that are not
//! perpendicular, or an op of the stated group that does not map the points onto themselves.  The policy layer refuses with it.
std::string WhyNotSubgroup(const std::vector<SymPoint>& pts, double tol, const AbelianChoice& stated);

// Build the concrete abelian point group of a molecule (the subgroup used for SCF blocking): the detected group's D2h-type subgroup, or
// the STATED one (\a stated; checked first with \c WhyNotSubgroup -- a stated group that is not a subgroup THROWS here).
AbelianGroup BuildAbelianGroup(const std::vector<SymPoint>& pts, double tol, const std::optional<AbelianChoice>& stated=std::nullopt);

} //namespace
