// File: Symmetry/Lattice_3D/Fold.C  Shared orbit-fold primitive for symmetry reductions.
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
//! \brief qchem.Symmetry.Lattice_3D.Fold: sorts a set of points into stars, the points that a group takes into each other.
//! \ingroup qcSymmetry
//!
//! A \c Fold names one point per star, the others in it, and an operation that leads to each.  It holds no weights and no phases, so it serves k points, points in
//! space and integration meshes alike.  \c FoldPoints takes points in space, \c FoldPointsPeriodic points in a cell that repeats, \c FoldGrid a regular mesh of
//! k points.  \c SymmetrizeValues replaces values on the points by their mean over each star.
//!
//! \anchor SymmetryFold_usage
//! \par Usage
//! \include Symmetry/examples/Fold.C
export module qchem.Symmetry.Lattice_3D.Fold;
import std.compat;
export import qchem.Types;       // ivec3_t, rvec3_t
export import qchem.Matrix3D;    // Matrix3D
export import qchem.Symmetry.SymOp;   // SymOp / SpinAction (structure-neutral; aliased below)

export namespace qchem::Symmetry::Lattice_3D
{

// SpinAction and SymOp were promoted to the structure-NEUTRAL qchem.Symmetry.SymOp (R2.17.3): the
// operation {W|tau} is not a crystal concept -- a molecule's point group is the tau=0 case -- and living
// in this folder made every signature that took one look crystal-specific.  Aliased here so that every
// existing Symmetry::Lattice_3D::SymOp / ::SpinAction spelling keeps working unchanged; the fold
// primitives below are, and remain, lattice-specific (they fold on the fractional torus).
using qchem::Symmetry::SpinAction;
using qchem::Symmetry::SymOp;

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

//! \brief Finds the point of a set nearest to a given one, within a distance.
//!
//! Of several points at one place, the first is found.
// HOW: a sparse grid of buckets with edge 2 tol, so the 27 buckets about a query hold every candidate; the points are stored bucket by bucket, and an
// open-addressing table finds a bucket.  It replaced a search in a list sorted by x (2026-11-25): a symmetric mesh puts whole planes of points at one x, and
// SF6 (0.73M points, 8 operations) took 25 s per fold.  The flat storage replaced an unordered_map of vectors (2026-12-10): 8.6% of a TeF6 run was this search.
class PointIndex
{
public:
    //! \a pts is held by reference: it must outlive the index.  THROWS on a tolerance that is not positive.
    PointIndex(const std::vector<rvec3_t>& pts, double tol);
    //! The index of the point nearest \a r with distance <= tol, or -1.
    long Find(const rvec3_t& r) const;
private:
    struct Key { long long x, y, z; bool operator==(const Key&) const = default; };
    static size_t Hash(const Key& k);
    Key  KeyOf(const rvec3_t& r) const;
    long Bucket(const Key& k) const;   //!< the bucket holding key \a k, or -1
    void Scan(const Key& k, const rvec3_t& r, long& best, double& bestD2) const;
    const std::vector<rvec3_t>& itsPts;
    double itsTol, itsEdge;
    std::vector<Key>     itsKeys;     //!< bucket -> its key
    std::vector<long>    itsStart;    //!< bucket -> its first entry in itsIdx / itsSorted (one past the last bucket at the end)
    std::vector<long>    itsIdx;      //!< the point indices, bucket by bucket, increasing within a bucket
    std::vector<rvec3_t> itsSorted;   //!< the points in itsIdx's order
    std::vector<int>     itsSlots;    //!< open addressing (linear probe) on Hash: bucket + 1, or 0 for an empty slot
    size_t               itsMask=0;   //!< itsSlots.size() - 1 (a power of two)
};

//! \brief Sorts points in space into stars; two points within \a tol are the same.
//!
//! An image that is no point of the set is ignored: the stars are then smaller, never wrong.  Throws when the stars overlap, which happens when an operation is given
//! without its inverse.  For a cell that repeats use \c FoldPointsPeriodic.
Fold FoldPoints(const std::vector<rvec3_t>& pts,
                const std::vector<SymOp>& ops, double tol);

//! \brief \c FoldPoints for a caller that already knows where each operation takes each point.
//!
//! \a image[o*n+i] is the number of the point where operation \a o takes point \a i, or -1.  Throws when the table has another size or a number out of range.
// The molecular mesh checks every image while it is built; a second search was 29% of building it for SF6 (1.0M points, 8 operations).
Fold FoldByImages(const std::vector<int>& image, size_t n, size_t nops);

//! \brief Is every product of two operations in the list, up to a lattice vector: is it a group?
//!
//! Only the mean over a group gives a symmetric field.  A smaller group is as good as a larger one.  The cost grows as the cube of the number of operations.
bool IsClosedGroup(const std::vector<SymOp>& ops, double tol=1e-6);
// WHY IT EXISTS (2026-09-07): a Si 2x2x2 supercell whose detection kept one translation per linear part gave 48 ops with 864 of the
// 2304 products outside the set, and the run diverged from its first Fock.  Detect keeps every translation now.

//! \brief Throws unless \c IsClosedGroup.  \a who names the caller in the message.
void RequireClosedGroup(const std::vector<SymOp>& ops, const char* who, double tol=1e-6);
// A throw, not an assert: production runs are Release, where an assert is compiled out.

//! \brief \c FoldPoints for a cell that repeats: points and operations are fractional, and points that differ by whole numbers are the same.
Fold FoldPointsPeriodic(const std::vector<rvec3_t>& pts,
                        const std::vector<SymOp>& ops, double tol);

//! \brief For each operation, how many points it takes to a place where the set has none.  All zero: the set has the full symmetry.
//!
//! That is what a mean over the stars needs (\c SymmetrizeValues).
std::vector<int> CountUnmappedPeriodic(const std::vector<rvec3_t>& pts,
                                       const std::vector<SymOp>& ops, double tol);

//! \brief Replaces each value by the mean over its star.
//!
//! This is the mean over the group, \f$(Pf)(r)=\tfrac1{|G|}\sum_g f(gr)\f$, when the operations are a group and the set of points has its symmetry
//! (\c IsClosedGroup, \c CountUnmappedPeriodic).  Otherwise it is only a smoothing.
template <class V> inline void SymmetrizeValues(const Fold& f, V& vals)
{
    for (size_t r = 0; r < f.Reps(); ++r)
    {
        double s = 0.0;
        for (auto [m, o] : f.members[r]) s += vals[m];
        s /= double(f.members[r].size());
        for (auto [m, o] : f.members[r]) vals[m] = s;
    }
}

//! \brief The mean over each star of a field that changes sign under an operation with \c SpinAction::Flip, such as the magnetization.
//!
//! \a sigmas is what each operation of the fold does to the spin, in their order.  The total density does not change sign: use \c SymmetrizeValues for it.
//!
//! A flip that leaves a point in place makes the field zero there, and the fold does not show it: set the points found by \c FlipFixedPointsPeriodic to zero
//! first.  (In antiferromagnetic MnO these are the oxygen atoms.)
template <class V> inline void SymmetrizeValuesSigned(const Fold& f,
                                                      const std::vector<SpinAction>& sigmas, V& vals)
{
    auto chi=[&](int o)->double
    {
        if (o<0) throw std::logic_error("SymmetrizeValuesSigned: a point its star reaches by no single operation has no sign: the operations are not a group");
        return sigmas[size_t(o)]==SpinAction::Flip ? -1.0 : 1.0;
    };
    for (size_t r = 0; r < f.Reps(); ++r)
    {
        double s = 0.0;
        for (auto [m, o] : f.members[r]) s += chi(o)*vals[m];
        s /= double(f.members[r].size());
        for (auto [m, o] : f.members[r]) vals[m] = chi(o)*s;
    }
}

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
