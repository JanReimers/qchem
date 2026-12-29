// File: Symmetry/PointGroup.C  Point-group symmetry operations + detection primitives.
//! \file Symmetry/Molecule/PointGroup.C
//! \brief Point-group symmetry operations + detection primitives.
//! \ingroup qcSymmetry
//
// Stage 1 of the molecular-symmetry plan (doc/MolecularSymmetryPlan.md).  This is the
// basis-agnostic group-theory foundation: a SymOp is one orthogonal operation about a
// shared origin (the molecular centroid), and IsSymmetryOf() tests whether an operation
// maps a set of labelled points (e.g. nuclei tagged by Z) onto itself.  Detection
// (enumerating the valid operations and naming the group) is built on these in a later
// increment.  Deliberately decoupled from Structure: it operates on SymPoint, so a thin
// Structure->SymPoint adapter can sit on top without qcSymmetry depending on qcStructure.
export module qchem.Symmetry.Molecule.PointGroup;
import std.compat;
export import qchem.Types;       // rvec3_t
export import qchem.Matrix3D;    // Matrix3D, Vector3D, Determinant, operators
export import qchem.Symmetry.Molecule.CharacterTable;   // the eight abelian groups
export import qchem.Symmetry.SymOp;   // Symmetry::SymOp {W|tau}: the ONE operation type (V-SYM-ONE-SYMOP)

export namespace qchem::Symmetry::Molecule
{

// A point in space tagged with a species label (atomic number Z for nuclei).  Two points
// are symmetry-interchangeable only if they share a species.
struct SymPoint
{
    int     species;
    rvec3_t r;
};

//! \brief The named point-group operations, as FACTORIES of the one structure-neutral \c Symmetry::SymOp
//! (OOD-SOLID-Cleanup V-SYM-ONE-SYMOP): a point group is the \f$\tau=0\f$, \f$A=1\f$ case \c SymOp.C documents.
//! Each returns \f$\{W|0\}\f$ with \a W Cartesian, acting about a shared origin the caller holds (the centroid);
//! \c IsSymmetryOf and \c FiniteGroup take that origin.  The axis / plane normal need not be unit length.
//!   proper   (det +1):  E, C_n;   improper (det -1):  i, sigma, S_n
namespace Op
{
    SymOp E        ();
    SymOp Inversion();
    SymOp Cn       (const rvec3_t& axis,   int n, int power=1); //!< proper rotation C_n^power
    SymOp Sigma    (const rvec3_t& normal);                     //!< mirror plane (given its normal)
    SymOp Sn       (const rvec3_t& axis,   int n, int power=1); //!< improper rotation S_n^power = sigma_h o C_n^power
}

// Symmetry-invariant origin: the (unweighted) centroid of the points.  Every symmetry
// operation of the set permutes the points, hence fixes their centroid.
rvec3_t Centroid(const std::vector<SymPoint>& pts);

//! Does the point operation \f$\{W|0\}\f$, acting about \a origin, map every point onto a same-species point within \a tol?  THROWS (std::invalid_argument) on
//! \f$\tau\neq0\f$: an op that carries its own translation is not a point operation about a held origin.
bool IsSymmetryOf(const SymOp& op, const std::vector<SymPoint>& pts,
                  const rvec3_t& origin, double tol);

//---------------------------------------------------------------------------------------
// Inertia tensor + molecular-top classification.  The principal axes are the first source
// of candidate rotation axes for detection (stage 1b-2), and the degeneracy pattern of the
// moments tells the detector which kind of group to look for.
//
//   Linear      every point on one line                      -> C_inf axis = axis[0]
//   Spherical   all three equal                              (Td/Oh/Ih: axes from atoms)
//   Symmetric   exactly two equal                            -> unique axis carries the top C_n
//   Asymmetric  all three distinct                           (C_n axes lie along the 3 axes)
//
enum class TopType { Linear, Spherical, Symmetric, Asymmetric };

struct PrincipalAxes
{
    double  moment[3];   // principal moments of inertia, ascending
    rvec3_t axis[3];     // corresponding unit principal axes (axis[k] <-> moment[k])
    TopType top;
    int     uniqueAxis;  // index of the unique-moment axis for Linear/Symmetric; else -1
};

// Z-weighted inertia tensor of the points about `origin`.
Matrix3D<double> InertiaTensor(const std::vector<SymPoint>& pts, const rvec3_t& origin);

//! Diagonalize the inertia tensor and classify the molecular top.  Linear means every point within \a tol of one line through \a origin;
//! \a rtol is the relative tolerance (against the largest moment) for deciding that two moments are equal.
PrincipalAxes ClassifyTop(const std::vector<SymPoint>& pts, const rvec3_t& origin, double tol, double rtol=1e-3);

//---------------------------------------------------------------------------------------
// A proper rotation axis and its highest order (>= 2).
struct RotationAxis
{
    rvec3_t axis;   // unit direction through the origin
    int     order;  // highest n with C_n a symmetry
};

// All proper rotation axes of the point set about `origin` (order >= 2), highest order
// first.  Candidate directions come from the principal axes, the centroid->atom vectors, the
// midpoints of same-species atom pairs, the normals to those pairs, and the normals of the regular
// polygons an atom's images under an axis would make; each is tested with IsSymmetryOf for the
// highest C_n (n <= 12) it supports.  (Linear molecules are handled
// separately by the top-level detector: their C_inf axis is the unique principal axis.)
std::vector<RotationAxis> FindRotationAxes(const std::vector<SymPoint>& pts,
                                           const rvec3_t& origin, double tol);

// Mirror-plane normals (unit, deduplicated by plane) that are symmetries of the set.
std::vector<rvec3_t> FindMirrorPlanes(const std::vector<SymPoint>& pts,
                                      const rvec3_t& origin, double tol);

// Is inversion through the origin a symmetry?
bool HasInversion(const std::vector<SymPoint>& pts, const rvec3_t& origin, double tol);

// Improper rotation axes S_n (n >= 3) and their highest order, highest first.  S_1 = sigma
// and S_2 = inversion are reported by FindMirrorPlanes / HasInversion instead.  (Reuses
// RotationAxis: .order is the n of S_n.)
std::vector<RotationAxis> FindImproperAxes(const std::vector<SymPoint>& pts,
                                           const rvec3_t& origin, double tol);

//---------------------------------------------------------------------------------------
//! A right-handed orthonormal frame: \a ez along z, \a ex along the part of x perpendicular to it, \f$e_y=e_z\times e_x\f$.
struct AxisFrame
{
    rvec3_t ez{0,0,1}, ex{1,0,0}, ey{0,1,0};
    AxisFrame()=default;
    AxisFrame(const rvec3_t& z, const rvec3_t& x);   //!< Neither need be unit; an \a x along \a z (or zero) gives some perpendicular \a ex.
};

//! The operations of the abelian table \a t in \c AxisFrame(z,x), one per op tag, as \f$\{W|0\}\f$ with \a W Cartesian.  They are exactly a
//! group, however far \a x is from perpendicular.  No geometry: the caller checks they are symmetries of what it imposes them on.
std::vector<SymOp> AbelianOpsInFrame(const CharacterTable& t, const rvec3_t& z, const rvec3_t& x);

//! An abelian group placed on a set of points.
struct FramedGroup
{
    std::string group;   //!< One of \c AbelianGroupSymbols.
    AxisFrame   frame;
    bool        holds;   //!< Does every operation of \a group in \a frame map the points onto themselves?
};

//! \a group on the points, about their centroid: the first frame made of the points' own two-fold axes and mirror planes in which every
//! operation holds within \a tol.  An axis that is given is kept.  When none holds, \c holds is false and the frame is the first tried.
FramedGroup FrameSubgroup(const std::string& group, const std::vector<SymPoint>& pts, double tol,
                          const std::optional<rvec3_t>& z=std::nullopt, const std::optional<rvec3_t>& x=std::nullopt);

//! The largest of the eight abelian groups that holds on the points within \a tol (C2v before D2 before C2h, and Cs before C2 before Ci, where
//! a group has several of one size).  C1 always holds.
FramedGroup LargestAbelianSubgroup(const std::vector<SymPoint>& pts, double tol);

//---------------------------------------------------------------------------------------
// The detected point group: the full Schoenflies symbol for labelling, plus the abelian
// subgroup actually used for SCF blocking (real 1-D irreps: one of C1/Ci/Cs/C2/C2h/C2v/
// D2/D2h), plus the principal axis and a little inventory for callers/tests.
struct PointGroup
{
    std::string symbol;        // full Schoenflies, e.g. "C2v", "D6h", "Td", "D∞h"
    std::string abelian;       // LargestAbelianSubgroup: the subgroup for SCF blocking
    int         order;         // h = number of operations (0 for the infinite linear groups)
    TopType     top;
    rvec3_t     principalAxis; // highest-order (or C∞) axis
    int         principalOrder;// n of the principal C_n (0 = infinite/linear, 1 = none)
    bool        hasInversion;
    int         nC2perp;       // C2 axes perpendicular to the principal axis (-1 if N/A)
    int         nSigma;        // number of mirror planes (-1 if N/A)
};

// Detect the molecular point group of a set of labelled points (the full pipeline:
// centroid -> top -> axes -> mirror/inversion/improper inventory -> classification).
PointGroup DetectPointGroup(const std::vector<SymPoint>& pts, double tol);

} //namespace
