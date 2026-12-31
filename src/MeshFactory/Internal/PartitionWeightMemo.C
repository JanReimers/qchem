// File: MeshFactory/Internal/PartitionWeightMemo.C  The partition weights of the radial nodes a mesh climb meets again.
//! \file MeshFactory/Internal/PartitionWeightMemo.C
//! \brief The partition weights of the radial nodes a mesh climb meets again.
//! \ingroup qcMeshFactory
export module qchem.MeshFactory.Internal.PartitionWeightMemo;
import std.compat;
import qchem.Mesh.Recipe;    // MeshParams, PartitionRecipe
import qchem.MeshFactory.Internal.SiteAngularSets;   // SiteAngularSetMemo
import qchem.Types;

export namespace qchem
{

//! \brief What a site's partition weight at a radius depends on, beside the maker's fixed cell: the partition and its image eps, the site, its
//! directions, and which of them are computed (one per stabilizer orbit, \c SiteDirectionReps).  Compared EXACTLY, every part.
struct PartitionRule
{
    PartitionRule(const qcMesh::MeshParams& mp, size_t site, const rvec3vec_t& directions, std::vector<size_t> representative);
    qcMesh::PartitionRecipe partition;
    int                     order;
    double                  eps;
    size_t                  site;
    std::vector<double>     directions;       //!< x,y,z of each, in the rule's order
    std::vector<size_t>     representative;   //!< per direction, the one its weight is copied from (itself: computed)
    bool operator==(const PartitionRule&) const = default;
};

//! \brief The periodic partition weights a cell's mesh maker has computed, one row of directions per (\c PartitionRule, radius).  A climb's
//! rungs nest: the MHL node i of N sits at x = i/N, so 80 radial points repeat every node of 40 at the same angular rule, and a confirming
//! round builds whole meshes again.  A weight does not depend on the rung, so a repeated node's is the same double.
//!
//! Owned by the maker, so it lives with ONE geometry, and it keeps only while asked (\c Keep): the client is a grid pilot, which builds
//! many meshes; a run that builds one has nothing to repeat.  Thread-safe.
class PartitionWeightMemo
{
public:
    void Keep(bool on);   //!< start keeping, or stop and free every row
    //! The kept row at each of \a radii (one weight per COMPUTED direction, in order); empty where there is none.
    std::vector<std::vector<double>> Find(const PartitionRule& rule, const rvec_t& radii) const;
    void   Add (const PartitionRule& rule, double radius, std::vector<double> row);   //!< no effect while not keeping
    double Bytes() const;
private:
    struct Entry {PartitionRule rule; std::map<double, std::vector<double>> rows;};   //!< by radius, the exact double the radial rule formed
    mutable std::mutex itsLock;
    bool               itsKeep=false;
    std::vector<Entry> itsEntries;
};

//! What a cell's mesh maker remembers of the meshes it built over its one geometry.
struct CellMeshMemo
{
    SiteAngularSetMemo  angularSets;
    PartitionWeightMemo weights;
};

} //namespace qchem
