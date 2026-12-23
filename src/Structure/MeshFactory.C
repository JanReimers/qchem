// File: Structure/MeshFactory.C  THE STRUCTURE MESH FACTORY: one MakeMesh overload per concrete structure (V-MESH-FACTORY, doc/MeshFactoryPlan.md §3).
//! \file Structure/MeshFactory.C
//! \brief THE STRUCTURE MESH FACTORY: one MakeMesh overload per concrete structure (V-MESH-FACTORY, doc/MeshFactoryPlan.md §3).
//! \ingroup qcStructure
//
// Which quadrature a geometry gets is decided HERE, by overload resolution on the concrete structure type: no runtime switch on a kind,
// no cast, and no library that is not the structure's ever switches on a recipe kind (the R2.17 ruling, UnitCell.C history: "a BASIS was
// switching on cellKind to decide how a STRUCTURE builds its own mesh").  The bodies are the geometry's own builders, kept in qcStructure
// beside the geometry they read: the atom-centred Becke grid (Atom, Molecule), the periodic Becke grid and the uniform raster (UnitCell),
// and the site-adapted invariant build under an imposed op set.
//
// A NEW STRUCTURE KIND (a slab) adds an overload here, in a non-hub module (OCP: adding, not modifying).  A library that must choose a
// recipe itself holds a qcMesh::MeshMaker (qchem.Mesh.Maker); StructureMeshMaker<S> below is its one realization, built where S is known.
//
// Structure::CreateIntegrationMesh and its overrides delegated here from §8 step 2 until step 4 deleted them: no Structure names a mesh.
export module qchem.Structure.MeshFactory;
import std.compat;
export import qchem.Mesh.Maker;        // qcMesh::MeshMaker, Mesh, MeshParams
export import qchem.Structure;         // Atom, Molecule
export import qchem.UnitCell;          // UnitCell
export import qchem.Symmetry.SymOp;    // Symmetry::SymOp (the imposed overload's op set)
import qchem.Mesh.XCPolicy;             // AngularRuleMissing: SiteAdaptedAngularRule's legitimate failure

export namespace qchem
{

//! A single atom's mesh: its atom-centred radial x angular product grid (the Becke weight is identically 1 with no other centre).
qcMesh::Mesh MakeMesh(const Atom&,     const qcMesh::MeshParams&);
//! A molecule's mesh: the multi-centre Becke-partitioned grid, one site block per atom (Becke 1988).
qcMesh::Mesh MakeMesh(const Molecule&, const qcMesh::MeshParams&);
//! A periodic cell's mesh; \c mp.cellKind selects it: \c Uniform, the midpoint raster (\c mp.eCut or \c mp.nUniform per axis); \c Becke,
//! the atom-centred periodic fuzzy-Voronoi quadrature (image series converged by magnitude screening, no radius anywhere: pin 1).
qcMesh::Mesh MakeMesh(const UnitCell&, const qcMesh::MeshParams&);
//! The same cell mesh made INVARIANT under \a ops (§6a imposed symmetry): site-adapted by construction for \c Becke (W2b), the generic
//! raster group-averaged onto the op orbits for \c Uniform.  \a ops non-empty.
//! \a why is the CAUSE of the invariance, which a replaced angular recipe's warning names (imposed symmetry, or a free run's symmetric numerics).
//! \brief The site-adapted angular sets a cell's mesh maker has built, by (degree, op set): a pure function of the maker's fixed cell, built
//! ONCE and read by both the degree probe (\c SiteAdaptedAngularRule, the Becke climb's question) and the mesh build (lane S 2026-12-21, the
//! LiCoO2 census: each degree's sets, an NNLS per atom orbit, were built by the probe and again by the build).  Owned by the maker, so it
//! lives and dies with that one geometry; thread-safe (a lock around the lookup and the build).  Opaque: its contents are this module's.
class SiteAngularSetMemo;
std::shared_ptr<SiteAngularSetMemo> MakeSiteAngularSetMemo();
qcMesh::Mesh MakeMesh(const UnitCell&, const qcMesh::MeshParams&, const std::vector<Symmetry::SymOp>& ops, qcMesh::MeshInvariance why,
                      SiteAngularSetMemo* memo=nullptr);
//! \brief Does every site of \a cell have a positive exact invariant angular rule of degree \a L under \a ops (each site's stabilizer)?  The
//! site-adapted Becke mesh's own construction, asked without building the mesh: a site that has none is a legitimate answer (an Outcome
//! naming the site and the degree), which a Becke climb ends its angular axis on.  \c MakeMesh above DEMANDS the rule and throws it.
Outcome<int, qcMesh::AngularRuleMissing> SiteAdaptedAngularRule(const UnitCell& cell, int L, const std::vector<Symmetry::SymOp>& ops,
                                                                 SiteAngularSetMemo* memo=nullptr);
//! An atom's mesh invariant under \a ops: the radial-only set (\c AngularKind::None), whose angular part is analytic, so ANY rotation about
//! the atom leaves it invariant.  An angular recipe THROWS: its finite direction set would claim a symmetry it does not carry.
qcMesh::Mesh MakeMesh(const Atom&,     const qcMesh::MeshParams&, const std::vector<Symmetry::SymOp>& ops, qcMesh::MeshInvariance why);
//! How exactly a geometry must carry its group's ops for an INVARIANT mesh (bohr), molecule or solid.  A molecule: each atom-orbit member's
//! grid is its representative's carried by the op and centred on the member's own nucleus, so a member displaced by d from the op's image
//! puts its points d off the images the fold matches (within kMeshMatchTol = 1e-8).  A tenth of that.  A solid: the same fold, and the
//! site-adapted angular rule's ops A W A⁻¹ are orthogonal only as far as the cell is symmetric (lane H's 8-digit LiCoO₂, 4e-9: no rule at
//! any degree).  The policy layer reads it to decide whether a geometry symmetric to the DETECTION tolerance (\c symmetryTol, 1e-4) and
//! NOT snapped can have an invariant mesh at all.
inline constexpr double kMeshGeometryTol = 1e-9;
//! A molecule's mesh invariant under its point group's ops of D2h TYPE (OOD-SOLID V-FOLD-NEUTRAL; the abelian subgroup the SALC blocking
//! uses): \a ops Cartesian, tau = 0, acting about the molecule's centroid.  The one shared angular set is rotated into the group's frame
//! (Lebedev is octahedrally invariant there), and each atom-orbit member carries its representative's points and weights.  THROWS by name
//! for an op outside D2h type (a C3), an angular rule the frame's reflections do not map onto itself, or a geometry that does not carry
//! the ops to the mesh match tolerance.
qcMesh::Mesh MakeMesh(const Molecule&, const qcMesh::MeshParams&, const std::vector<Symmetry::SymOp>& ops, qcMesh::MeshInvariance why);
//! How far (bohr) a molecule's sites are from carrying its point-group \a ops (D2h type, {W | 0} about the centroid) once the maker has
//! POLISHED them against the sites: the ops a detector hands over are exact only to its tolerance, and the maker re-derives the group's
//! axes from the atoms.  The policy layer compares it with kMeshGeometryTol to decide whether the oriented mesh can be built;
//! +infinity for ops outside D2h type.
double PointGroupGeometryError(const Structure&, const std::vector<Symmetry::SymOp>& ops);

//! \brief THE SITE PARTITION of a structure at \a mp's partition parameters (\c beckeOrder, \c beckeEps; \c qcMesh::MeshMaker::MakeSitePartition):
//! the shares an atom-centred mesh at \a mp builds into its site blocks, at ANY point.  A cell: the periodic Becke partition summed over each
//! cell atom's images (\c qcMesh::PeriodicBeckeShares); a molecule: the Becke partition (\c qcMesh::BeckePartitionShares); an atom: its one
//! site.  CLIENT: a quadrature with no site blocks (the uniform raster's integrated site moments, controller ruling 2026-11-28).
std::shared_ptr<const qcMesh::SitePartition> MakeSitePartition(const Atom&,     const qcMesh::MeshParams&);
std::shared_ptr<const qcMesh::SitePartition> MakeSitePartition(const Molecule&, const qcMesh::MeshParams&);
//! A cell with \a ops (fractional \f$\{W|\tau\}\f$, the structure's own symmetry): a point set they map onto itself is computed one
//! point per orbit and expanded through each op's site permutation (the shares are equivariant); any other point set takes every point,
//! and the console and the caller's report scope say which route ran and why.
std::shared_ptr<const qcMesh::SitePartition> MakeSitePartition(const UnitCell&, const qcMesh::MeshParams&,
                                                              const std::vector<Symmetry::SymOp>& ops={});

//! The mesh \c MakeMesh(cell, mp, ops) builds, ORBIT-FOLDED: the orbit partition (fractional, torus-metric point matching), and on a
//! Shubnikov op set the per-op spin actions and the flip-fixed points (m = 0 there exactly).
qcMesh::FoldedMesh MakeFoldedMesh(const UnitCell&, const qcMesh::MeshParams&, const std::vector<Symmetry::SymOp>& ops, SiteAngularSetMemo* memo=nullptr);
//! An atom's radial-only mesh: one direction per RadialSphere, so every orbit is a single point -- the trivial fold.
qcMesh::FoldedMesh MakeFoldedMesh(const Atom&,     const qcMesh::MeshParams&, const std::vector<Symmetry::SymOp>& ops);
//! A molecule's: the orbit partition under \a ops about its centroid; no Shubnikov tags (a spin action throws).  Folded from the image
//! table \c MakeMesh(Molecule, ops) searches to verify the mesh, so every point is matched under every op once, not twice.
qcMesh::FoldedMesh MakeFoldedMesh(const Molecule&, const qcMesh::MeshParams&, const std::vector<Symmetry::SymOp>& ops);

//! \brief THE concrete \c qcMesh::MeshMaker: closes over one structure of concrete type \a S and builds through \c MakeMesh(const S&, mp).
//! One class template instead of a hand-written hierarchy parallel to the structures (§2 (ii)).  The structure is DEMANDED: no null.
template <class S> class StructureMeshMaker : public qcMesh::MeshMaker
{
public:
    explicit StructureMeshMaker(std::shared_ptr<const S> s) : itsStructure(std::move(s))
    {
        if (!itsStructure) throw std::invalid_argument("StructureMeshMaker: a null structure -- a mesh maker needs the geometry it builds over");
    }
    using qcMesh::MeshMaker::Make;   // the symmetric overload, the face's template method
    qcMesh::Mesh Make(const qcMesh::MeshParams& mp) const override {return MakeMesh(*itsStructure, mp);}
    std::shared_ptr<const qcMesh::SitePartition> MakeSitePartition(const qcMesh::MeshParams& mp, const qcMesh::SymmetrySource& sym) const override
    {
        if constexpr (std::is_base_of_v<UnitCell,S>) return ::qchem::MakeSitePartition(*itsStructure, mp, sym.MeshOps());
        else                                         return ::qchem::MakeSitePartition(*itsStructure, mp);
    }
    qcMesh::MeshGeometry Geometry() const override
    {
        qcMesh::MeshGeometry g;
        const Structure& st=*itsStructure;
        for (const Site& s : st.Sites())
        {
            g.Z.push_back(s.Z);
            g.coordinates.insert(g.coordinates.end(), {s.R.x, s.R.y, s.R.z});
        }
        if constexpr (std::is_base_of_v<UnitCell,S>)
        {
            const auto& A=itsStructure->GetCellMatrix();
            for (size_t j=1;j<=3;j++) for (size_t i=1;i<=3;i++) g.coordinates.push_back(A(i,j));
        }
        return g;
    }
protected:
    qcMesh::Mesh MakeInvariant(const qcMesh::MeshParams& mp, const std::vector<Symmetry::SymOp>& ops) const override
    {
        if constexpr (std::is_base_of_v<UnitCell,S>) return MakeMesh(*itsStructure, mp, ops, qcMesh::MeshInvariance::FreeSymmetricNumerics, itsAngularSets.get());
        else return MakeMesh(*itsStructure, mp, ops, qcMesh::MeshInvariance::FreeSymmetricNumerics);   // the template method reaches this hook on a FREE run only
    }
    qcMesh::FoldedMesh MakeFolded(const qcMesh::MeshParams& mp, const std::vector<Symmetry::SymOp>& ops) const override
    {
        if constexpr (std::is_base_of_v<UnitCell,S>) return MakeFoldedMesh(*itsStructure, mp, ops, itsAngularSets.get());
        else return MakeFoldedMesh(*itsStructure, mp, ops);
    }
    //! Only a cell's Becke mesh is site-adapted; an atom's is radial-only, a molecule's keeps its stated rule and verifies its images.
    Outcome<int, qcMesh::AngularRuleMissing> InvariantAngularRule(int degree, const std::vector<Symmetry::SymOp>& ops) const override
    {
        if constexpr (std::is_base_of_v<UnitCell,S>) return SiteAdaptedAngularRule(*itsStructure, degree, ops, itsAngularSets.get());
        else return Outcome<int, qcMesh::AngularRuleMissing>::Ok(degree);
    }
private:
    std::shared_ptr<const S> itsStructure;
    //! The cell's site-adapted angular sets, built once per (degree, op set) for the probe and the build alike (a cell maker only).
    std::shared_ptr<SiteAngularSetMemo> itsAngularSets=MakeSiteAngularSetMemo();
};

//! A maker over a COPY of \a s (a concrete \c Atom, \c Molecule or \c UnitCell): for a caller that holds its geometry by value -- a
//! facade's point cell, a unit test's -- and hands the maker to a library that builds at a recipe only it knows (the GPW basis, §4.4).
template <class S> std::shared_ptr<const qcMesh::MeshMaker> MakeMeshMaker(const S& s)
{
    return std::make_shared<const StructureMeshMaker<S>>(std::make_shared<const S>(s));
}

} // namespace qchem
