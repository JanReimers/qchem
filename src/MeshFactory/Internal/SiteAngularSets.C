// File: MeshFactory/Internal/SiteAngularSets.C  The angular rules of a crystal's Becke mesh, each invariant under its atom's site group.
//! \file MeshFactory/Internal/SiteAngularSets.C
//! \brief The angular rules of a crystal's Becke mesh, each invariant under its atom's site group.
//! \ingroup qcMeshFactory
export module qchem.MeshFactory.Internal.SiteAngularSets;
import std.compat;
import qchem.Mesh.Product;   // AngularMesh
import qchem.Mesh.XCPolicy;       // AngularRuleMissing
import qchem.MeshFactory.Maker;   // MeshInvariance
import qchem.UnitCell;
import qchem.Matrix3D;
import qchem.Outcome;
import qchem.Symmetry.StructureSymmetry;

export namespace qchem
{

//! \brief The site-adapted angular sets of a Becke cell mesh at degree \a L, one per site (built on each atom orbit's representative, rotated onto its
//! members), with the atom fold they were built on.  A site whose group has no positive exact rule at \a L is a LEGITIMATE failure (MnO's
//! 12-op site past 53): an Outcome naming the site and the degree.  \a why (when the caller builds a mesh) picks the way out the message names.
struct SiteAngularSets
{
    std::vector<qcMesh::AngularMesh> ang;
    Symmetry::StructureSymmetryPtr   atoms;            // the group on this cell: which atoms are equivalent, and the rotations between them
    std::vector<std::vector<Matrix3D<double>>> stab;   // per REPRESENTATIVE, its site group's Cartesian rotations (one partition per stabilizer orbit)
};

//! \brief The site-adapted angular sets a cell's mesh maker has built, by (degree, group): a pure function of the maker's fixed cell, built
//! ONCE and read by both the degree probe (\c SiteAdaptedAngularRule, the Becke climb's question) and the mesh build (lane S 2026-12-21, the
//! LiCoO2 census: each degree's sets, an NNLS per atom orbit, were built by the probe and again by the build).  Owned by the maker, so it
//! lives and dies with that one geometry; thread-safe (a lock around the lookup and the build).
//!
//! The key is (L, the group's operations, exactly):
//! the sets are a pure function of them and of the maker's fixed cell.  (They do not depend on the spin action, so two groups that differ in it alone are
//! built twice; a run has one.)  Only successes are kept: a failure's message names the caller's way out (\a why), and a failed degree ends the climb's
//! angular axis, so it is not asked twice.
class SiteAngularSetMemo
{
public:
    std::shared_ptr<const SiteAngularSets> Find(int L, const Symmetry::StructureSymmetry& group) const;   //!< null: not built yet
    void Keep(int L, std::shared_ptr<const SiteAngularSets> sets);
    std::mutex lock;   //!< held across a lookup and its build, so two threads asking one degree build it once
private:
    std::vector<std::pair<int, std::shared_ptr<const SiteAngularSets>>> itsEntries;   //!< the degree, and the sets with their group
};

//! The sets at (L, group): from \a memo when it holds them, else built (and kept there on success).  No memo: built every time.
Outcome<std::shared_ptr<const SiteAngularSets>, qcMesh::AngularRuleMissing> SiteAngularSetsAt(const UnitCell& cell, int L,
                                                                                              const Symmetry::StructureSymmetry& group,
                                                                                              std::optional<qcMesh::MeshInvariance> why,
                                                                                              SiteAngularSetMemo* memo);

} //namespace qchem
