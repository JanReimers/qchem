// File: MeshFactory/Maker.C  qcMesh::MeshMaker -- the abstract seam "build me a mesh from this recipe" (V-MESH-FACTORY, doc/MeshFactoryPlan.md §3).
//! \file MeshFactory/Maker.C
//! \brief qcMesh::MeshMaker -- the abstract seam "build me a mesh from this recipe" (V-MESH-FACTORY, doc/MeshFactoryPlan.md §3).
//! \ingroup qcMeshFactory
//
// A library that must CHOOSE a recipe itself (the GPW basis's PP-fallback mesh at its own projector reach, the Hamiltonian factory's
// PP quadrature, the SAD seed) holds one of these, and nothing else of the structure's mesh machinery: it names only a recipe and a
// built mesh, so the holder imports neither the structure factory nor a concrete structure.  The concrete realization is
// qchem.MeshFactory's StructureMeshMaker<S>, built at the edge (the setup) where the structure's type is known -- the
// house dependency-inversion rule (CLAUDE.md, "Constructors pass concrete objects; factories concentrate the concrete associations").
//
// WHY A MODULE OF ITS OWN and not qchem.Mesh.Recipe (where §3 first put it): Make returns a qcMesh::Mesh, and qchem.Mesh imports the
// recipe, so the seam has to sit above both.
export module qchem.MeshFactory.Maker;
import std.compat;
export import qchem.Mesh;          // qcMesh::Mesh, the built object Make returns
export import qchem.Mesh.Recipe;   // qcMesh::MeshParams, the recipe Make reads
export import qchem.Mesh.Folded;   // qcMesh::FoldedMesh, what the symmetric Make returns (BasisSet::FitQuadrature)
export import qchem.Symmetry.StructureSymmetry;   // StructureSymmetryPtr, the groups of a MeshSymmetry
export import qchem.Mesh.SitePartition;   // qcMesh::SitePartition, what MakeSitePartition returns
export import qchem.Outcome;              // AngularRuleOn: a site without the rule is a legitimate answer
export import qchem.Symmetry.Group;       // Frame, GroupPtr (Forces)
import qchem.Mesh.XCPolicy;               // AngularRuleMissing, AngularRuleOn's error

export namespace qchem
{

//! How exactly a geometry must carry its group's ops for an INVARIANT mesh (bohr), molecule or solid.  A molecule: each atom-orbit member's
//! grid is its representative's carried by the op and centred on the member's own nucleus, so a member displaced by d from the op's image
//! puts its points d off the images the fold matches (within kMeshMatchTol = 1e-8).  A tenth of that.  A solid: the same fold, and the
//! site-adapted angular rule's ops A W A⁻¹ are orthogonal only as far as the cell is symmetric (lane H's 8-digit LiCoO₂, 4e-9: no rule at
//! any degree).  The policy layer reads it to decide whether a geometry symmetric to the DETECTION tolerance (\c symmetryTol, 1e-4) and
//! NOT snapped can have an invariant mesh at all.
inline constexpr double kMeshGeometryTol = 1e-9;

} // namespace qchem

export namespace qchem::qcMesh
{

//! \brief The symmetry that a mesh is built for: two groups, each null for none.
//!
//! A free run may still ask for a mesh with the symmetry of its atoms: then \c density is null.  A mesh maker applies the operations to the atoms of its own structure,
//! which may have moved since the groups were detected.
struct MeshSymmetry
{
    Symmetry::StructureSymmetryPtr mesh;      //!< the mesh has this symmetry; null: the plain mesh
    Symmetry::StructureSymmetryPtr density;   //!< the density is averaged over this group, \c mesh or a part of it; null: it is not averaged
};
//! Neither: an atom, a molecule or a crystal without symmetry, and the plane waves.
inline MeshSymmetry NoSymmetry() {return {};}

//-- What a point set FORCES (doc/Pins.md pin 30) -----------------------------------------------------------------------------------
//! \brief WHAT A STATED XC POINT SET FORCES on a field sampled on it, as a Group in \a frame (Group face step 3b; it replaced the three-state
//! \c ImposedSymmetry and \c ImposedBy(MeshParams)).  The KIND fixes the group's type and the frame supplies where; no point is built (user
//! 2026-11-21: "We know any radial forces O(3) without creating lists of r,w pairs"):
//!  - a uniform cell mesh forces T of the frame's lattice (a field on the raster is periodic by construction; it reads no angular rule);
//!  - the radial-only set (\c AngularKind::None: one direction at \f$4\pi\f$, exact only for a spherical integrand) forces O(3) about the
//!    frame's centre;
//!  - an atom-centred (Becke) mesh forces nothing, and so does \c Auto: each structure resolves it to a mesh it admits.
//! It FAILS, with the reason, when the frame lacks what the kind needs (no lattice for a uniform mesh, no centre for the radial-only set):
//! that point set cannot exist there.  ONE source of truth: the structures' mesh builders stamp \c Mesh::Forces from this, in their own
//! frame, and the pin-30 pre-flight (\c Hamiltonian::AdmitVxc) asks it of the structure's group's frame.  Spin symmetry is a SEPARATE axis
//! and never enters (user, 2026-11-16: the real-space group "should not be conflated with spin space").
Outcome<Symmetry::GroupPtr,std::string> Forces(const MeshParams& mp, const Symmetry::Frame& frame);

//! WHY a mesh is built invariant under its ops: what the builder says when it has to REPLACE a stated recipe to get there (a stated
//! Lebedev / Gauss-Legendre rule cannot be honoured under a low-order site group, and the site-adapted invariant rule of the same degree
//! stands in).  The two causes are different user choices, so the message names the right one: an IMPOSED symmetry (the density is
//! averaged over the ops' orbits), or a FREE run's symmetric numerics (\c quadratureMeshSymmetric: the mesh is invariant, the density is not averaged).
enum class MeshInvariance {ImposedSymmetry, FreeSymmetricNumerics};

//! \brief THE GEOMETRY a mesh maker builds over, as plain numbers: each site's atomic number, then the Cartesian coordinates of every site
//! (x,y,z in site order), then the cell matrix's nine entries (column-major) when the structure is periodic.  CLIENT: a caller handed a mesh
//! built elsewhere (the Hamiltonian factory's handed-in XC quadrature) asks "was it built over THIS geometry?", and compares EXACTLY -- a
//! moved atom (the egg-box probe) or a strained cell is a different mesh, however small the move.
struct MeshGeometry
{
    std::vector<int>    Z;
    std::vector<double> coordinates;
    std::vector<double> sizing;       //!< a cell's sizing box, column-major (\c CellGeometry::SizingGeometry: a uniform mesh's divisions are counted on it)
    bool operator==(const MeshGeometry&) const = default;
};

//! \brief Builds a real-space integration mesh from a recipe over ONE fixed structure (the one the realization closes over).
//! Two overloads (the user, 2026-11-22: one interface, not two parallel class networks for raw and folded meshes): the plain mesh, and
//! the mesh a \c MeshSymmetry asks for.  The second is a TEMPLATE METHOD: the branch logic is the same for every structure; only the
//! two steps that need the geometry -- the invariant mesh, and the invariant mesh with its orbit fold (a cell's matrix, its Shubnikov
//! flip-fixed points) -- are the realization's protected hooks.  Neither hook is reached without a group.
class MeshMaker
{
public:
    virtual ~MeshMaker()=default;
    //! The mesh of the bound structure at recipe \a mp.  Throws what the structure's builder throws (a pin-30 refusal, a broken invariant).
    virtual Mesh Make(const MeshParams& mp) const=0;
    //! \brief The bound structure's SITE PARTITION at the recipe's partition parameters (\a mp's \c beckeOrder and \c beckeEps): the share
    //! of each site at any point, the partition an atom-centred mesh at \a mp builds into its site blocks.  CLIENT: a quadrature with no
    //! site blocks (the uniform raster) that must still answer the integrated site moments (controller ruling 2026-11-28).
    //! \a sym: its \c mesh is the group of the run's structure.  The shares are EQUIVARIANT (\f$s_{\sigma_g(A)}(g\,r)=s_A(r)\f$), so a
    //! point set the ops map onto itself is computed one point per orbit (lane A 2026-12-19, OpenWork §4 "the uniform route's site
    //! partition"); any other point set, or no ops, takes every point.  The shares are the same either way.
    virtual std::shared_ptr<const SitePartition> MakeSitePartition(const MeshParams& mp, const MeshSymmetry& sym) const=0;
    //! The geometry this maker builds over (\c MeshGeometry): what a mesh it built is checked against before it is reused.
    virtual MeshGeometry Geometry() const=0;
    //! \brief Keep the partition weights of the meshes built from here on, or (false) stop and free them.  CLIENT: a grid pilot, whose rungs
    //! repeat radial nodes and whole meshes over one geometry; it stops when its rounds end.  Off until asked.  The meshes are the same
    //! either way, bit for bit.  A structure whose weights are cheap (an atom's, a molecule's) may ignore it.
    virtual void KeepPartitionWeights(bool on) const=0;
    //! The mesh at \a mp that \a sym asks for: plain without a group; invariant under \c sym.mesh, unfolded, when the run does not average
    //! the density; invariant AND sorted into the orbits of \c sym.density when it does.  THROWS for a \c density without a \c mesh.
    FoldedMesh Make(const MeshParams& mp, const MeshSymmetry& sym) const
    {
        if (sym.density && !sym.mesh)
            throw std::invalid_argument("MeshMaker::Make: the density is to be averaged over a group that the mesh is not asked to have");
        if (!sym.mesh) return {std::make_shared<const Mesh>(Make(mp)), {}};
        if (sym.density) return MakeFolded(mp, *sym.mesh, *sym.density);
        Mesh mesh=MakeInvariant(mp, *sym.mesh);
        // FREE run: the same invariant mesh an imposed run gets, but NO fold -- nothing averages the density.
        std::cout << "[XC mesh] free run: mesh invariant under the " << sym.mesh->NumOps() << " detected ops, "
                  << mesh.size() << " points; the density is NOT averaged" << std::endl;
        return {std::make_shared<const Mesh>(std::move(mesh)), {}};
    }
    //! \brief CAN the mesh \a sym asks for be built at angular degree \a degree?  Plain (no group): always.  Invariant: only where every site's
    //! group has a positive exact rule of that degree, which is the builder's answer per site (Li's and NaF's Oh sites reach L65, MnO's 12-op
    //! site stops at 53).  CLIENT: the Becke climb (\c qcMesh::ClimbBeckeLadder via the pilot), which asks before it builds a rung and ends its
    //! angular axis, unaudited, on a failure.  Ok carries \a degree.
    Outcome<int, AngularRuleMissing> AngularRuleOn(int degree, const MeshSymmetry& sym) const
    {
        if (!sym.mesh) return Outcome<int, AngularRuleMissing>::Ok(degree);
        return InvariantAngularRule(degree, *sym.mesh);
    }
protected:
    //! \c AngularRuleOn's hook does every site of the bound structure have an invariant rule at \a degree?
    virtual Outcome<int, AngularRuleMissing> InvariantAngularRule(int degree, const Symmetry::StructureSymmetry& group) const=0;
    //! The bound structure's mesh at \a mp, invariant under \a group.
    virtual Mesh       MakeInvariant(const MeshParams& mp, const Symmetry::StructureSymmetry& group) const=0;
    //! The bound structure's mesh at \a mp, invariant under \a mesh, WITH its orbit partition under \a density (and, when that flips spins, the
    //! Shubnikov tags).  One hook, not "build, then fold": a structure whose build already searches every point's image under every op
    //! (a molecule's, to verify the mesh) folds from that search instead of repeating it (lane H 2026-11-25, SF₆'s mesh pilot).
    virtual FoldedMesh MakeFolded(const MeshParams& mp, const Symmetry::StructureSymmetry& mesh, const Symmetry::StructureSymmetry& density) const=0;
};

} // namespace qchem::qcMesh
