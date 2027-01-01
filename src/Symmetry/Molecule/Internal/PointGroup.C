// File: Symmetry/Molecule/Internal/PointGroup.C  The search for a molecule's operations.
//
// StructureSymmetry::Detect and SortingGroup ask it, and are what everyone else asks (user 2026-12-31, doc/SymmetryClientsPlan.md section 3).

//! \brief qchem.Symmetry.Molecule.Internal.PointGroup: the search for the rotations and reflections that map a molecule onto itself.
//! \ingroup qcSymmetry
//!
//! \ref SymmetryStructureSymmetry_usage "StructureSymmetry" makes a group of what this finds, and \ref SymmetrySortingGroup_usage "SortingGroup" takes its axes and
//! mirror planes.  All operations act about a point that the caller holds, the centre of the atoms.
export module qchem.Symmetry.Molecule.Internal.PointGroup;
import std.compat;
export import qchem.Types;                            // rvec3_t
export import qchem.Symmetry.SymOp;                   // SymOp {W|tau}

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

//! \brief The usual operations by name, with \f$\tau=0\f$ and \f$W\f$ Cartesian.
//!
//! An axis or a normal need not be a unit vector.  E and \c Cn are rotations; \c Inversion, \c Sigma and \c Sn also reflect.
namespace Op
{
    SymOp E        ();
    SymOp Inversion();
    SymOp Cn       (const rvec3_t& axis,   int n, int power=1); //!< proper rotation C_n^power
    SymOp Sigma    (const rvec3_t& normal);                     //!< mirror plane (given its normal)
    SymOp Sn       (const rvec3_t& axis,   int n, int power=1); //!< improper rotation S_n^power = sigma_h o C_n^power
}

//! Does \a op, acting about \a origin, take every point to one of the same species, within \a tol?  Throws for an operation with a translation.
bool IsSymmetryOf(const SymOp& op, const std::vector<SymPoint>& pts, const rvec3_t& origin, double tol);

//! Two unit vectors at a right angle, to the margin by which two axes found on the same atoms can differ.
bool Perpendicular(const rvec3_t& a, const rvec3_t& b);

//! A rotation axis through the origin, a unit vector, and the largest \f$n\f$ for which a turn by \f$2\pi/n\f$ is a symmetry.
struct RotationAxis
{
    rvec3_t axis;
    int     order;
};
//! \brief The rotation axes of a molecule that is not linear, highest order first, up to order 12.
//!
//! Every direction that can be an axis is tried: the principal axes of inertia, from the centre to an atom or to the middle of a pair, normal to a pair, and normal to the
//! polygons that the images of an atom would make.
std::vector<RotationAxis> DetectRotationAxes(const std::vector<SymPoint>& pts, const rvec3_t& origin, double tol);
//! The unit normals of the mirror planes, one per plane.
std::vector<rvec3_t> DetectMirrorPlanes(const std::vector<SymPoint>& pts, const rvec3_t& origin, double tol);
//! The axes of a rotation joined to a reflection (S_n with \f$n\ge3\f$), highest order first.  S_1 is a mirror plane, and S_2 the inversion.
std::vector<RotationAxis> DetectImproperAxes(const std::vector<SymPoint>& pts, const rvec3_t& origin, double tol);
//! The direction of the line through \a origin on which every atom lies, to \a tol; empty when there is none.  A single atom lies on one.
std::optional<rvec3_t> DetectLine(const std::vector<SymPoint>& pts, const rvec3_t& origin, double tol);

//! \brief Every operation of a molecule that is not linear: the group that the axes, the mirror planes and the inversion found within \a tol generate.
//!
//! Each operation found on atoms that are a little off is itself a little off.  The matrices given back are the exact group nearest to those.  Empty when the operations found
//! generate no group: some hold only because \a tol is wide.
std::vector<SymOp> DetectPointGroup(const std::vector<SymPoint>& pts, const rvec3_t& origin, double tol);

//! \brief A finite part of a linear molecule's group: the turns by \f$2\pi/n\f$ about \a axis and \a n mirrors that hold it, C_nv.  With \a twoEqualEnds also each of these
//! times the reflection that exchanges the ends, D_nh.
std::vector<SymOp> LinearPointGroup(const rvec3_t& axis, int n, bool twoEqualEnds);

//! The Schoenflies symbol, "C2v" or "Td", of a finite group of Cartesian rotations and reflections, which must hold all its operations, each once.
std::string SchoenfliesSymbol(const std::vector<rmat3_t>& group);

} //namespace
