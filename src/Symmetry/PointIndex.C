// File: Symmetry/PointIndex.C  The nearest point of a set.
//! \brief qchem.Symmetry.PointIndex: finds the point of a set nearest to a given one.
//! \ingroup qcSymmetry
//!
//! An operation takes a point of a mesh to where another is, up to rounding.  \c PointIndex says which.  To sort a whole mesh, ask \c StructureSymmetry::RelatedPoints.
//!
//! \anchor SymmetryPointIndex_usage
//! \par Usage
//! \include Symmetry/examples/PointIndex.C
export module qchem.Symmetry.PointIndex;
import std.compat;
export import qchem.Types;   // rvec3_t

export namespace qchem::Symmetry
{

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

} //namespace
