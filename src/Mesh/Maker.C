// File: Mesh/Maker.C  qcMesh::MeshMaker -- the abstract seam "build me a mesh from this recipe" (V-MESH-FACTORY, doc/MeshFactoryPlan.md §3).
//! \file Mesh/Maker.C
//! \brief qcMesh::MeshMaker -- the abstract seam "build me a mesh from this recipe" (V-MESH-FACTORY, doc/MeshFactoryPlan.md §3).
//! \ingroup qcMesh
//
// A library that must CHOOSE a recipe itself (the GPW basis's PP-fallback mesh at its own projector reach, the Hamiltonian factory's
// PP quadrature, the SAD seed) holds one of these, and nothing else of the structure's mesh machinery: it names only a recipe and a
// built mesh, so the holder imports neither the structure factory nor a concrete structure.  The concrete realization is
// qchem.Structure.MeshFactory's StructureMeshMaker<S>, built at the edge (the setup) where the structure's type is known -- the
// house dependency-inversion rule (CLAUDE.md, "Constructors pass concrete objects; factories concentrate the concrete associations").
//
// WHY A MODULE OF ITS OWN and not qchem.Mesh.Recipe (where §3 first put it): Make returns a qcMesh::Mesh, and qchem.Mesh imports the
// recipe, so the seam has to sit above both.
export module qchem.Mesh.Maker;
import std.compat;
export import qchem.Mesh;          // qcMesh::Mesh, the built object Make returns
export import qchem.Mesh.Recipe;   // qcMesh::MeshParams, the recipe Make reads
export import qchem.Mesh.Folded;   // qcMesh::FoldedMesh, what the symmetric Make returns (BasisSet::FitQuadrature)
export import qchem.Symmetry.SymOp;   // Symmetry::SymOp, what a SymmetrySource hands the maker
export import qchem.Mesh.SitePartition;   // qcMesh::SitePartition, what MakeSitePartition returns
export import qchem.Outcome;              // AngularRuleOn: a site without the rule is a legitimate answer
import qchem.Mesh.XCPolicy;               // AngularRuleMissing, AngularRuleOn's error

export namespace qchem::qcMesh
{

//! \brief WHAT A MESH MUST RESPECT: the ops it is built invariant under, and whether the run averages the density over their orbits
//! (controller + user rulings 2026-11-22, doc/MeshFactoryPlan.md §4.1 as built).  DATA-FREE and geometry-free: a source supplies OPS only,
//! the \c MeshMaker owns the geometry they act on, so a source resolved at one cell can never move a mesh built over another.  Realized by
//! \c CrystalImposition (a crystal run), \c NoSymmetry (nothing asked), and \c MolecularPointGroupSource (a symmetric molecule: its D2h-type subgroup, OOD-SOLID V-FOLD-NEUTRAL).
class SymmetrySource
{
public:
    virtual ~SymmetrySource()=default;
    //! The ops the mesh must be invariant under ({} = none: the structure's plain mesh).
    virtual std::vector<Symmetry::SymOp> MeshOps() const=0;
    //! Does the run star-average the density over the ops' orbits?  Yes: the maker FOLDS the invariant mesh (the orbit partition the
    //! averaging consumes).  No: an invariant mesh for symmetric numerics, unfolded, and the density is never averaged (a free run).
    virtual bool AveragesDensityOverOrbits() const=0;
};

//! WHY a mesh is built invariant under its ops: what the builder says when it has to REPLACE a stated recipe to get there (a stated
//! Lebedev / Gauss-Legendre rule cannot be honoured under a low-order site group, and the site-adapted invariant rule of the same degree
//! stands in).  The two causes are different user choices, so the message names the right one: an IMPOSED symmetry (the density is
//! averaged over the ops' orbits), or a FREE run's symmetric numerics (\c quadratureMeshSymmetric: the mesh is invariant, the density is not averaged).
enum class MeshInvariance {ImposedSymmetry, FreeSymmetricNumerics};

//! The null source: no ops, no averaging.  A molecule's, an atom's, the plane-wave family's.
class NoSymmetry : public SymmetrySource
{
public:
    std::vector<Symmetry::SymOp> MeshOps() const override {return {};}
    bool AveragesDensityOverOrbits() const override {return false;}
};

//! \brief THE GEOMETRY a mesh maker builds over, as plain numbers: each site's atomic number, then the Cartesian coordinates of every site
//! (x,y,z in site order), then the cell matrix's nine entries (column-major) when the structure is periodic.  CLIENT: a caller handed a mesh
//! built elsewhere (the Hamiltonian factory's handed-in XC quadrature) asks "was it built over THIS geometry?", and compares EXACTLY -- a
//! moved atom (the egg-box probe) or a strained cell is a different mesh, however small the move.
struct MeshGeometry
{
    std::vector<int>    Z;
    std::vector<double> coordinates;
    bool operator==(const MeshGeometry&) const = default;
};

//! \brief Builds a real-space integration mesh from a recipe over ONE fixed structure (the one the realization closes over).
//! Two overloads (the user, 2026-11-22: one interface, not two parallel class networks for raw and folded meshes): the plain mesh, and
//! the mesh a \c SymmetrySource asks for.  The second is a TEMPLATE METHOD: the branch logic is the same for every structure; only the
//! two steps that need the geometry -- the invariant mesh, and the invariant mesh with its orbit fold (a cell's matrix, its Shubnikov
//! flip-fixed points) -- are the realization's protected hooks.  Neither hook is reached when the source has no ops.
class MeshMaker
{
public:
    virtual ~MeshMaker()=default;
    //! The mesh of the bound structure at recipe \a mp.  Throws what the structure's builder throws (a pin-30 refusal, a broken invariant).
    virtual Mesh Make(const MeshParams& mp) const=0;
    //! \brief The bound structure's SITE PARTITION at the recipe's partition parameters (\a mp's \c beckeOrder and \c beckeEps): the share
    //! of each site at any point, the partition an atom-centred mesh at \a mp builds into its site blocks.  CLIENT: a quadrature with no
    //! site blocks (the uniform raster) that must still answer the integrated site moments (controller ruling 2026-11-28).
    //! \a sym: the ops the run's structure is invariant under.  The shares are EQUIVARIANT (\f$s_{\sigma_g(A)}(g\,r)=s_A(r)\f$), so a
    //! point set the ops map onto itself is computed one point per orbit (lane A 2026-12-19, OpenWork §4 "the uniform route's site
    //! partition"); any other point set, or no ops, takes every point.  The shares are the same either way.
    virtual std::shared_ptr<const SitePartition> MakeSitePartition(const MeshParams& mp, const SymmetrySource& sym) const=0;
    //! The geometry this maker builds over (\c MeshGeometry): what a mesh it built is checked against before it is reused.
    virtual MeshGeometry Geometry() const=0;
    //! The mesh at \a mp that \a sym asks for: plain when it has no ops; invariant under them, unfolded, when the run does not average
    //! the density; invariant AND orbit-folded when it does.
    FoldedMesh Make(const MeshParams& mp, const SymmetrySource& sym) const
    {
        const std::vector<Symmetry::SymOp> ops=sym.MeshOps();
        if (ops.empty()) return {std::make_shared<const Mesh>(Make(mp)), {}};
        if (sym.AveragesDensityOverOrbits()) return MakeFolded(mp, ops);
        Mesh mesh=MakeInvariant(mp, ops);
        // FREE run: the same invariant mesh an imposed run gets, but NO fold -- nothing averages the density.
        std::cout << "[XC mesh] free run: mesh invariant under the " << ops.size() << " detected ops, "
                  << mesh.size() << " points; the density is NOT averaged" << std::endl;
        return {std::make_shared<const Mesh>(std::move(mesh)), {}};
    }
    //! \brief CAN the mesh \a sym asks for be built at angular degree \a degree?  Plain (no ops): always.  Invariant: only where every site's
    //! group has a positive exact rule of that degree, which is the builder's answer per site (Li's and NaF's Oh sites reach L65, MnO's 12-op
    //! site stops at 53).  CLIENT: the Becke climb (\c qcMesh::ClimbBeckeLadder via the pilot), which asks before it builds a rung and ends its
    //! angular axis, unaudited, on a failure.  Ok carries \a degree.
    Outcome<int, AngularRuleMissing> AngularRuleOn(int degree, const SymmetrySource& sym) const
    {
        const std::vector<Symmetry::SymOp> ops=sym.MeshOps();
        if (ops.empty()) return Outcome<int, AngularRuleMissing>::Ok(degree);
        return InvariantAngularRule(degree, ops);
    }
protected:
    //! \c AngularRuleOn's hook (\a ops non-empty): does every site of the bound structure have an invariant rule at \a degree?
    virtual Outcome<int, AngularRuleMissing> InvariantAngularRule(int degree, const std::vector<Symmetry::SymOp>& ops) const=0;
    //! The bound structure's mesh at \a mp, invariant under \a ops (non-empty).
    virtual Mesh       MakeInvariant(const MeshParams& mp, const std::vector<Symmetry::SymOp>& ops) const=0;
    //! The bound structure's mesh at \a mp, invariant under \a ops (non-empty), WITH its orbit partition (and on a magnetic op set the
    //! Shubnikov tags).  One hook, not "build, then fold": a structure whose build already searches every point's image under every op
    //! (a molecule's, to verify the mesh) folds from that search instead of repeating it (lane H 2026-11-25, SF₆'s mesh pilot).
    virtual FoldedMesh MakeFolded(const MeshParams& mp, const std::vector<Symmetry::SymOp>& ops) const=0;
};

} // namespace qchem::qcMesh
