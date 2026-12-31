// File: Symmetry/Lattice_3D/Internal/Fold.C  Shared orbit-fold primitive for symmetry reductions.
//
// doc/SymmetryUpgradePlan.md §2: ONE fold algorithm serves every reduction surface --
// {k} (BZReduction is re-expressed on FoldGrid), {G} sums (T1), the {r}/Becke quadrature
// (T2), and eventually the GPW stream offsets (T3).  The fold is pure combinatorics: it
// partitions a point set into symmetry orbits (stars) and records, per member, WHICH op
// maps the representative onto it -- the edge datum consumers need for the glide phase
// e^{+2pi i (Um).tau} (G-space), the monomial +/- sign (streams), and diagnostics.
//
// Deliberately NOT here (per the 2026-08-01 review):
//  - No typed containers: each client keeps its native currency ({G}=vector<ivec3_t>,
//    {r}=qcMesh::Mesh, k=IBZMesh) and rebuilds it from the partition.
//  - No weights and no phases: quadrature weights stay real and stay with the client's
//    container; phases are EDGE data recovered from (member, opIndex).
module;
//! \brief qchem.Symmetry.Lattice_3D.Internal.Fold: sorts a set of points into stars, the points that a group takes into each other.
//! \ingroup qcSymmetry
//!
//! A \c Fold names one point per star, the others in it, and an operation that leads to each.  It holds no weights and no phases, so it serves k points, points in
//! space and integration meshes alike.
//!
//! Code outside this library asks \c StructureSymmetry: \c RelatedPoints for the points of a mesh, \c IrreducibleKPoints for k points.
export module qchem.Symmetry.Lattice_3D.Internal.Fold;
import std.compat;
export import qchem.Types;       // ivec3_t, rvec3_t
export import qchem.Matrix3D;    // Matrix3D
export import qchem.Symmetry.SymOp;

export namespace qchem::Symmetry::Lattice_3D
{

//! \brief A set of points sorted into stars.  A point is known by its number in the caller's list.
//!
//! Stars are numbered from 0, and each is represented by its first point.
struct Fold
{
    std::vector<int> owner;      //!< For each point, its star.
    std::vector<int> repRaw;     //!< For each star, its first point.
    std::vector<int> starSize;   //!< For each star, how many points it has.
    //! \brief For each star, every point in it (the first included), each with the number of an operation that leads there from the first.
    //!
    //! The phase of a glide plane, or the sign of a flip, follows from the operation.  A -1 means that no single operation of the list leads there: that happens
    //! only when the list is not a group.
    std::vector<std::vector<std::pair<int,int>>> members;
    //! \brief For each star, the operations that leave its first point in place.
    //!
    //! The mean of a VECTOR over a star needs them: they turn the vector while the point stays.  Empty in a \c Fold that was filled by hand.
    std::vector<std::vector<int>> stab;

    size_t Reps() const {return repRaw.size();}   //!< The number of stars.
};

//! \brief Sorts points in space into stars; two points within \a tol are the same.
//!
//! An image that is no point of the set is ignored: the stars are then smaller, never wrong.  Throws when the stars overlap, which happens when an operation is given
//! without its inverse.  For a cell that repeats use \c FoldPointsPeriodic.
Fold FoldPoints(const std::vector<rvec3_t>& pts,
                const std::vector<SymOp>& ops, double tol);

//! \brief \c FoldPoints for a cell that repeats: points and operations are fractional, and points that differ by whole numbers are the same.
Fold FoldPointsPeriodic(const std::vector<rvec3_t>& pts,
                        const std::vector<SymOp>& ops, double tol);

//! \brief For each operation, how many points it takes to a place where the set has none.  All zero: the set has the full symmetry.
//!
//! Only then is the mean over a star the mean over the group.
std::vector<int> CountUnmappedPeriodic(const std::vector<rvec3_t>& pts,
                                       const std::vector<SymOp>& ops, double tol);

//! \brief Marks the points that some operation with \c SpinAction::Flip leaves in place: the magnetization is zero there.
std::vector<char> FlipFixedPointsPeriodic(const std::vector<rvec3_t>& pts,
                                          const std::vector<SymOp>& ops, double tol);

//! \brief Sorts the k points \f$(i+s)/N\f$ of a regular mesh into stars, in whole numbers and so exactly.  \a ops act on k: \f$W\f$ is the matrix \f$U\f$ that multiplies \f$k\f$.
//!
//! Point \f$(x,y,z)\f$ has the number \f$(xN_y+y)N_z+z\f$.  An operation that does not map the mesh onto itself (\c MapsMeshOntoItself) is not used.
// THE ACTION ON THE INDEX is M = D U D^-1 with D = diag(N), not U: i' = M(i+s)-s mod N.  They agree only when the three divisions are equal.  An
// operation counts when M and (M-1)s are whole numbers.  Applying U and trusting the wrap is not one-to-one on an uneven mesh: it put 12 electrons in an
// 8-electron silicon cell (2026-09-09).
Fold FoldGrid  (const ivec3_t& N, const rvec3_t& shift,
                const std::vector<SymOp>& ops);

//! \brief Does \a U, acting on k, map the mesh onto itself?  The density must be averaged over these operations only, the ones the sum over k respects.
bool MapsMeshOntoItself(const Matrix3D<double>& U, const ivec3_t& N, const rvec3_t& shift);

//! \brief Fold an explicit G-index list under \f$m \to W m\f$ (exact integer arithmetic;
//! \a W here is the reciprocal G-index map).  \f$|Wm|=|m|\f$, so the Coulomb kernel is
//! constant on each star and a totally symmetric G-sum evaluates at representatives with
//! weight \f$n_\mathrm{star}\f$ (T1).  Images outside the list mean that op is skipped for
//! that point (a symmetric G-ball is closed, so this only trims hand-made sets).
Fold FoldGVectors(const std::vector<ivec3_t>& m,
                  const std::vector<SymOp>& ops);

} // namespace
