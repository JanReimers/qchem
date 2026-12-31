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

//! \brief Finds the point of a set nearest to a given one, within a distance.  Points can be added at any time.
//!
//! In a cell that repeats the points are fractional, points that differ by whole numbers are the same, and the distance is in fractional units too.
// THE ONE SEARCH: the sorting of points and the images of a mesh both ask here.
//
// NEAREST, NOT FIRST (2026-11-01): the tolerance is absolute, and the innermost points of an atom's mesh lie closer together than it (7.5e-9 against 1e-8 in the O2 box).  Taking the
// first within reach sent the identity of one point onto its twin.  An invariant mesh's true image is ~1e-15 away.
//
// HOW: buckets of edge 2 tol, so the 27 about a place hold every candidate, and they are never fuller than the points are close.  Coarser buckets were slow on every atom's mesh, whose
// points crowd at the nucleus (64 per axis: 9.5 s per fold of MnO, 2026-09-06), and so was a search in a list sorted by x (SF6: 25 s, 2026-11-25).  A table finds a bucket by a hash of
// its place, and the points with one hash are chained.  Two buckets may share a chain, which costs a comparison and no more: the distance decides.
class PointIndex
{
public:
    //! A set without points.  Throws \c std::invalid_argument for a tolerance that is not positive.
    explicit PointIndex(double tol, bool periodic=false);
    //! The points of a list, with its numbers.
    PointIndex(const std::vector<rvec3_t>& points, double tol, bool periodic=false);

    //! Adds a point, and gives its number: how many there were before.
    size_t Add(const rvec3_t& p);
    size_t size() const {return itsPoints.size();}
    //! The number of the point nearest to \a r, at most the tolerance away, or -1.  Of several equally near, the lowest.
    long Find(const rvec3_t& r) const;

private:
    using Bucket=std::array<long long,3>;
    rvec3_t Home    (const rvec3_t& r) const;            //!< in a cell that repeats, between 0 and 1
    Bucket  BucketOf(const rvec3_t& home) const;
    size_t  Slot    (const Bucket& b) const;
    void    Link    (size_t point);
    void    Rebuild (size_t slots);
    void    Scan    (const Bucket& b, const rvec3_t& home, long& best, double& bestD2) const;

    double               itsTol;
    bool                 itsPeriodic;
    double               itsPerUnit;   //!< buckets per unit of length; a whole number in a cell that repeats
    std::vector<rvec3_t> itsPoints;
    std::vector<int>     itsHead;      //!< per slot, 1 + the last point linked there, or 0.  A power of two of them
    std::vector<int>     itsNext;      //!< per point, the same for the one linked before it
};

} //namespace
