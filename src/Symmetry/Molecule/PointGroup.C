// File: Symmetry/PointGroup.C  Point-group symmetry operations + detection primitives.
//
// Stage 1 of the molecular-symmetry plan (doc/MolecularSymmetryPlan.md).  This is the
// basis-agnostic group-theory foundation: a SymOp is one orthogonal operation about a
// shared origin (the molecular centroid), and IsSymmetryOf() tests whether an operation
// maps a set of labelled points (e.g. nuclei tagged by Z) onto itself.  Detection
// (enumerating the valid operations and naming the group) is built on these in a later
// increment.  Deliberately decoupled from Structure: it operates on SymPoint, so a thin
// Structure->SymPoint adapter can sit on top without qcSymmetry depending on qcStructure.

//! \brief qchem.Symmetry.Molecule.PointGroup: finds the point group of a set of atoms.
//! \ingroup qcSymmetry
//!
//! \c DetectPointGroup gives the group's name and the largest of the eight groups of \ref SymmetryCharacterTable_usage "qchem.Symmetry.Molecule.CharacterTable" inside
//! it, which is the one that sorts the orbitals.  The parts it is made of can be used alone: the operations by name (\c Op), the test of one operation
//! (\c IsSymmetryOf), and the searches for axes and mirror planes.
//!
//! An atom is a \c SymPoint: a number for its kind, and a position.  All operations act about the centre of the atoms (\c Centroid).
//!
//! \anchor SymmetryPointGroup_usage
//! \par Usage
//! \include Symmetry/examples/PointGroup.C
export module qchem.Symmetry.Molecule.PointGroup;
import std.compat;
export import qchem.Types;       // rvec3_t
export import qchem.Matrix3D;    // Matrix3D, Vector3D, Determinant, operators
export import qchem.Symmetry.Molecule.CharacterTable;   // the eight abelian groups
export import qchem.Symmetry.SymOp;   // Symmetry::SymOp {W|tau}: the ONE operation type (V-SYM-ONE-SYMOP)

export namespace qchem::Symmetry::Molecule
{

//! An atom: its kind (the atomic number, say) and its position.  An operation may exchange atoms of one kind only.
struct SymPoint
{
    int     species;
    rvec3_t r;
};

//! \brief The usual operations by name, with \f$\tau=0\f$ and \f$W\f$ Cartesian.
//!
//! They act about an origin that the caller holds.  An axis or a normal need not be a unit vector.  E and \c Cn are rotations; \c Inversion, \c Sigma and \c Sn also reflect.
namespace Op
{
    SymOp E        ();
    SymOp Inversion();
    SymOp Cn       (const rvec3_t& axis,   int n, int power=1); //!< proper rotation C_n^power
    SymOp Sigma    (const rvec3_t& normal);                     //!< mirror plane (given its normal)
    SymOp Sn       (const rvec3_t& axis,   int n, int power=1); //!< improper rotation S_n^power = sigma_h o C_n^power
}

//! The mean position, each point counted once.  Every symmetry operation leaves it in place.
rvec3_t Centroid(const std::vector<SymPoint>& pts);

//! Does \a op, acting about \a origin, take every point to one of the same species, within \a tol?  Throws for an operation with a translation.
bool IsSymmetryOf(const SymOp& op, const std::vector<SymPoint>& pts,
                  const rvec3_t& origin, double tol);

//---------------------------------------------------------------------------------------
//! The kinds of molecule, by its three moments of inertia.
enum class TopType
{
    Linear,       //!< every atom on one line, \c PrincipalAxes::axis[0]
    Spherical,    //!< all three equal: Td, Oh, Ih
    Symmetric,    //!< two equal: the third axis carries the rotations of highest order
    Asymmetric    //!< all different: any rotation axis is one of the three
};

//! The moments of inertia and their axes.
struct PrincipalAxes
{
    double  moment[3];   //!< ascending
    rvec3_t axis[3];     //!< unit vectors, in the order of the moments
    TopType top;
    int     uniqueAxis;  //!< which axis is the one apart, for \c Linear and \c Symmetric; -1 otherwise
};

//! The inertia tensor about \a origin, each point weighted by its species number.
Matrix3D<double> InertiaTensor(const std::vector<SymPoint>& pts, const rvec3_t& origin);

//! Diagonalize the inertia tensor and classify the molecular top.  Linear means every point within \a tol of one line through \a origin;
//! \a rtol is the relative tolerance (against the largest moment) for deciding that two moments are equal.
PrincipalAxes ClassifyTop(const std::vector<SymPoint>& pts, const rvec3_t& origin, double tol, double rtol=1e-3);

//---------------------------------------------------------------------------------------
//! A rotation axis through the origin, a unit vector, and the largest \f$n\f$ for which a turn by \f$2\pi/n\f$ is a symmetry.
struct RotationAxis
{
    rvec3_t axis;
    int     order;
};

//! \brief The rotation axes of a molecule that is not linear, highest order first, up to order 12.
//!
//! Every direction that can be an axis is tried: the principal axes, from the centre to an atom or to the middle of a pair, normal to a pair, and normal to the
//! polygons that the images of an atom would make.
std::vector<RotationAxis> FindRotationAxes(const std::vector<SymPoint>& pts,
                                           const rvec3_t& origin, double tol);

//! The unit normals of the mirror planes, one per plane.
std::vector<rvec3_t> FindMirrorPlanes(const std::vector<SymPoint>& pts,
                                      const rvec3_t& origin, double tol);

//! Is the inversion through \a origin a symmetry?
bool HasInversion(const std::vector<SymPoint>& pts, const rvec3_t& origin, double tol);

//! The axes of a rotation joined to a reflection (S_n with \f$n\ge3\f$), highest order first.  S_1 is a mirror plane, and S_2 the inversion.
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
//! A molecule's point group, and what was found on the way to it.
struct PointGroup
{
    std::string symbol;        //!< the Schoenflies symbol: "C2v", "D6h", "Td", "D∞h"
    std::string abelian;       //!< \c LargestAbelianSubgroup: the group that sorts the orbitals
    int         order;         //!< the number of operations; 0 for a linear molecule, which has infinitely many
    TopType     top;
    rvec3_t     principalAxis; //!< the axis of highest order
    int         principalOrder;//!< its order; 0 for a linear molecule, 1 when there is no axis
    bool        hasInversion;
    int         nC2perp;       //!< two-fold axes perpendicular to the principal one; -1 when that has no meaning
    int         nSigma;        //!< mirror planes; -1 when that has no meaning
};

//! The point group of \a pts, with \a tol the distance by which an atom may miss its image.
PointGroup DetectPointGroup(const std::vector<SymPoint>& pts, double tol);

} //namespace
