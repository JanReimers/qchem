// File: MeshFactory/Imp/MeshFactory.C  MakeMesh and MakeFoldedMesh, one overload per kind of structure: which mesh a recipe names, and the uniform raster.
module;
#include <cassert>
module qchem.MeshFactory;
import std.compat;
import qchem.MeshFactory.SymmetrizeMesh; // MakeInvariantAngularMesh + FoldPointsPeriodic + MakeInvariant (the §6a imposed builds)
import qchem.Mesh.XCPolicy;   // AngularRuleMissing: a site with no invariant rule at a degree (an Outcome the Becke climb acts on)
import qchem.Symmetry.Group; // Symmetry::Frame, TrivialGroup, kAdmissionTolerance (what each mesh forces, pin 30)
import qchem.Reporting;      // the meshes' fields, one level into the caller's report scope (inert when no run is open)
import qchem.Timing;      // the timing ledger
import qchem.Symmetry.StructureSymmetry;      // the group with the atoms: which atom each operation takes each atom to
import qchem.Matrix3D;                   // Invert (fractional mesh coordinates)
import qchem.MeshFactory.Internal.AtomCentred;
import qchem.MeshFactory.Internal.PeriodicBeckeMesh;
import qchem.MeshFactory.Internal.SiteAngularSets;
import qchem.MeshFactory.Internal.MolecularMesh;
import qchem.MeshFactory.Internal.InvariantMolecularMesh;
import qchem.MeshFactory.Internal.MeshPlaneWaveOrtho;

namespace qchem
{

// WHAT A CELL'S MESH FORCES, from the one descriptor (qcMesh::Forces; doc/Pins.md pin 30, Group face step 3b) in the cell's frame: its
// lattice, and no centre -- a cell has a lattice of sites, and no field periodic on a lattice is spherical about one point (only a
// constant is both).  So the radial-only set (angular none) cannot exist here: a CONSTRUCTION REFUSAL, the descriptor's own reason.
// \a mp is the mesh AS BUILT: an Auto kind reaching the uniform branch is stamped as the uniform raster it became.
static Symmetry::GroupPtr CellMeshForces(const UnitCell& cell, const qcMesh::MeshParams& mp)
{
    const auto H=qcMesh::Forces(mp, Symmetry::Frame{.lattice=cell.GetCellMatrix(), .centre={}});
    if (!H) throw std::invalid_argument("the periodic cell mesh: "+H.Error()+" (doc/Pins.md pin 30)");
    return H.Value();
}
static qcMesh::MeshParams AsUniform(qcMesh::MeshParams mp) {mp.cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Uniform); return mp;}

Outcome<int, qcMesh::AngularRuleMissing> SiteAdaptedAngularRule(const UnitCell& cell, int L, const Symmetry::StructureSymmetry& group,
                                                                 SiteAngularSetMemo* memo)
{
    auto sets=SiteAngularSetsAt(cell, L, group, std::nullopt, memo);
    if (!sets) return Outcome<int, qcMesh::AngularRuleMissing>::Fail(sets.Error());
    return Outcome<int, qcMesh::AngularRuleMissing>::Ok(L);
}

// §6a W2b: the SITE-ADAPTED periodic Becke mesh.  Per atom ORBIT of the imposed ops, the representative
// atom carries a site-group-INVARIANT angular set (MakeInvariantAngularMesh under its CARTESIAN stabilizer
// A·W·A⁻¹) and every symmetry partner carries the op-rotated copy (the atom-fold's edge op) -- so the whole
// mesh maps onto itself under every op BY CONSTRUCTION (the T2 precondition), with the fuzzy-Voronoi
// partition computed on the final point set (a geometric function of the atom distances, so the weights
// inherit the invariance).
qcMesh::Mesh MakeMesh(const UnitCell& cell, const qcMesh::MeshParams& mp, const Symmetry::StructureSymmetry& group, qcMesh::MeshInvariance why,
                      CellMeshMemo* memo)
{
    (void)CellMeshForces(cell, mp);   // refuse what cannot exist on a cell, before any point is built
    namespace SL = Symmetry::Lattice_3D;

    // UNIFORM kind: there is no site-adapted construction to do -- build the generic mesh and give it every
    // image it lacks (W1; a no-op dedup when the grid is already commensurate).  This branch used to
    // sit in the CALLER (GPW_IBS's XC-quadrature factory), which meant a BASIS was switching on cellKind to
    // decide how a STRUCTURE builds its own mesh.  The structure owns the mesh; it owns the strategy.
    if (mp.cellKind!=qcMesh::UnitCellKind::Becke)
    {
        qcMesh::Mesh m=MakeInvariant(MakeMesh(cell, mp), cell.GetCellMatrix(), group, kMeshMatchTol);
        m.InstallForces(CellMeshForces(cell, AsUniform(mp)));   // the orbit-averaged raster is still this cell's lattice of points
        ReportMeshPlaneWaveOrtho(cell, m);
        return m;
    }

    // BECKE kind: site-adapted, invariant by construction (W2b) -- the rest of this function.
    // The ANGULAR part is the invariant rule each site's group admits at the recipe's DEGREE: a Lebedev / GaussLegendre scheme is not
    // invariant under a general site group, so this builder reads the degree and no scheme.  That substitution is a POLICY, decided and
    // said by the caller's policy layer (policy InvariantAngularRule, qchem::ResolveInvariantAngularRule in SolidSetup; it moved there
    // 2026-12-12 from a warning printed here, OOD row "A stated angular rule ... REPLACED in the library").  An unset degree is resolved
    // there too, so one reaching here is a caller that skipped the policy: a broken invariant.
    const int L = mp.angularDegree;
    if (L<=0)
        throw std::logic_error("MakeMesh(cell, group): the site-adapted Becke mesh needs a resolved angular degree, got "+std::to_string(L)+
                               " (the policy layer resolves an unset one: policy InvariantAngularRule)");

    // The sets: the maker's memo when the degree probe built them already (the bucket "setup: site-adapted angular sets (W2b)" is charged
    // inside the build itself).
    auto sets=SiteAngularSetsAt(cell, L, group, why, memo ? &memo->angularSets : nullptr);
    if (!sets) throw std::runtime_error(sets.Error().why);   // this caller DEMANDS the rule (the stated or climbed degree): nothing here can act on its absence
    const SiteAngularSets& built=*sets.Value();
    const std::vector<qcMesh::AngularMesh>& ang=built.ang;
    // V1.22: one partition per ATOM ORBIT, copied to its members point for point (see MakePeriodicBeckeMesh) -- the mesh is
    // orbit-consistent by construction.  This replaced the post-filter that dropped orbit-INCOMPLETE eps-borderline points
    // (the builder's per-point tail drops were bit-different across an orbit) with a SECOND full orbit fold over ~97k points.
    std::vector<size_t> repOf(built.atoms->NumAtoms());
    for (size_t a = 0; a < repOf.size(); ++a) repOf[a] = built.atoms->RepresentativeOf(a);
    qcMesh::Mesh mb = MakePeriodicBeckeMesh(cell, mp, &ang, &repOf, &built.stab, memo ? &memo->weights : nullptr);
    RequireSiteBlocks(mb, "MakeMesh(UnitCell, imposed, Becke)");
    ReportMeshPlaneWaveOrtho(cell, mb);   // the BECKE arm: built for cusps, asked about plane waves
    return mb;
}

// A periodic cell's real-space integration mesh.  Two kinds (mp.cellKind):
// Uniform -- a UNIFORM grid over the cell: n=mp.nUniform points per axis at cell-fractional midpoints
// f = ((i+1/2)/n, (j+1/2)/n, (k+1/2)/n), mapped to Cartesian by r = A f (ToCartesian), each carrying equal
// weight Omega/n^3.  For a cell-periodic integrand the midpoint rule is the natural (and, for smooth
// periodic fields, exponentially convergent) quadrature.  This is the working lattice mesh that lets the
// geometry-neutral PP terms (PP_Local/PP_NonLocal) run on a real-space lattice basis.  (Plane-wave DFT
// integrates in G-space on the basis's own grid, so it never asks for this.)
// Becke -- the atom-centred periodic fuzzy-Voronoi quadrature above (dense radial near each nucleus,
// cheap diffuse tails): the XC quadrature for pointwise-nonlinear, sharp-at-the-core fields.
qcMesh::Mesh MakeMesh(const UnitCell& cell, const qcMesh::MeshParams& mp, CellMeshMemo* memo)
{
    (void)CellMeshForces(cell, mp);   // refuse what cannot exist on a cell, before any point is built
    if (mp.cellKind==qcMesh::UnitCellKind::Becke)
    {
        qcMesh::Mesh mB=MakePeriodicBeckeMesh(cell, mp, nullptr, nullptr, nullptr, memo ? &memo->weights : nullptr);
        RequireSiteBlocks(mB, "MakeMesh(UnitCell, free, Becke)");
        ReportMeshPlaneWaveOrtho(cell, mB);   // the FREE (non-imposed) Becke arm
        return mB;
    }

    // Points per axis: DERIVE from a physical grid cutoff when mp.eCut>0 (the GPW / Nyquist path), else the
    // manual mp.nUniform.  The Nyquist relation itself is qcMesh::UniformDivisions -- named once beside the
    // two MeshParams fields it relates, because the resolution CHECKS (is this mesh fine enough for the
    // basis? which grid is cheaper?) need the same mapping and must not re-derive it.
    const int n = mp.eCut>0.0 ? qcMesh::UniformDivisions(cell.SizingGeometry().GetMaximumCellEdge(), mp.eCut) : mp.nUniform;   // the frozen rule
    assert(n>0);
    const double w=cell.GetCellVolume()/(double(n)*n*n);   // equal weight Omega/n^3
    rvec3vec_t R(size_t(n)*n*n);
    rvec_t     W(size_t(n)*n*n);
    size_t q=0;
    for (int i=0; i<n; i++)
        for (int j=0; j<n; j++)
            for (int k=0; k<n; k++,q++)
            {
                R[q]=cell.ToCartesian(rvec3_t((i+0.5)/n, (j+0.5)/n, (k+0.5)/n));   // r = A f, fractional midpoints
                W[q]=w;
            }

    // Announce, like the Becke branch -- so a run's report always says WHICH cell quadrature is in play -- and LIKE it,
    // ONE LEVEL IN (user ruling 2026-11-02): the caller (PP_Local, PP_NonLocal, the GPW PP quadrature, the XC quadrature)
    // opened a report::Scope naming itself, and these fields land there.  Was a root-anchored grids.unitCellUniform.
    cell.SetUniformGridFields(vec3_t<int>(n,n,n), mp.eCut);
    qcMesh::Mesh m(std::move(R), std::move(W));
    // The points ARE the cell's midpoint raster in (i,j,k) row-major order, so a Fourier series on this cell is sampled
    // here by the exact inverse FFT, not the NUFFT default (the rho-tilde sampler, OpenWork §4; user ruling 2026-11-04).
    m.InstallFourierSampling(std::make_shared<const MidpointRasterSampling>(ivec3_t(n,n,n),
        cell.ToCartesian(rvec3_t(1,0,0)), cell.ToCartesian(rvec3_t(0,1,0)), cell.ToCartesian(rvec3_t(0,0,1))));
    m.InstallForces(CellMeshForces(cell, AsUniform(mp)));   // a field on the raster is periodic on this lattice by construction (pin 30)
    ReportMeshPlaneWaveOrtho(cell, m);   // the UNIFORM control: exact orthogonality up to Nyquist
    return m;
}

// ---- The atom-centred overloads -----------------------------------------------------------------------------------------------------
// Every atom-centred mesh passes through the factory, so the per-site block contract is checked on EVERY one of them (the plan's §7
// gain): until step 2 RequireSiteBlocks ran on the two periodic Becke paths only, and a molecule or atom mesh that lost
// MeshBuilder::BeginSite would have silently disabled the site-moment instrument.  O(sites); a throw that survives NDEBUG.
qcMesh::Mesh MakeMesh(const Atom& atom, const qcMesh::MeshParams& mp)
{
    qcMesh::Mesh m=AtomCentredMesh(atom, mp);
    RequireSiteBlocks(m, "MakeMesh(Atom)");
    return m;
}

qcMesh::Mesh MakeMesh(const Molecule& mol, const qcMesh::MeshParams& mp)
{
    qcMesh::Mesh m=AtomCentredMesh(mol, mp);
    RequireSiteBlocks(m, "MakeMesh(Molecule)");
    return m;
}

// ------------------------------------------------------------------ the symmetric overload's hooks (StructureMeshMaker<S>)

// The orbit fold, moved from CrystalImposition::MakeXCMesh (controller + user rulings 2026-11-22): the geometry it needs -- the cell
// matrix, the points' fractional coordinates -- is the cell's, so it is the maker's, never the source's.
static qcMesh::FoldedMesh FoldOrbits(const UnitCell& cell, qcMesh::Mesh mesh, const Symmetry::StructureSymmetry& group)
{
    // The atoms take no part here, so how far they are from the symmetry is no question of the fold's: the choice of the group judged it, and an atom-centred mesh has.
    const auto symmetry=cell.DetectSymmetry(group, std::numeric_limits<double>::infinity());
    if (!symmetry) throw std::logic_error("the imposed group does not fit the cell's atoms: "+symmetry.Error());
    const Matrix3D<double> Ainv=Invert(cell.GetCellMatrix());
    std::vector<rvec3_t> fractional;
    fractional.reserve(mesh.size());
    for (size_t i=0; i<mesh.size(); ++i) fractional.push_back(Ainv*mesh.Points()[i]);
    auto points=[&]{ qchem::report::Timed timed("setup: XC mesh orbit fold (FoldMesh)");
                     return (*symmetry)->RelatedPoints(fractional, qchem::kMeshMatchTol); }();   // the ONE mesh-point coincidence tolerance (R2.12)
    if (!points) throw std::logic_error("the mesh does not have the imposed symmetry: "+points.Error().message);   // the builder made it invariant
    const Symmetry::SymmetryRelatedPoints& fold=**points;
    std::cout << "[Becke grid] imposed symmetry (" << group.NumOps() << " ops): invariant mesh "
              << mesh.size() << " points in " << fold.NumSets()
              << " orbits; rho star-averaged each iteration (doc/SymmetryUpgradePlan.md 6a)" << std::endl;
    qchem::report::Set("foldOps", (long)group.NumOps()); qchem::report::Set("orbits", (long)fold.NumSets());   // the same, in the caller's scope
    if (fold.FlipsSpin())
    {
        size_t nFixed=0; for (size_t i=0; i<fold.NumPoints(); ++i) if (fold.IsFixedByAFlip(i)) nFixed++;
        std::cout << "[Becke grid] Shubnikov: " << nFixed << " flip-fixed mesh points (m==0 there exactly)"
                  << std::endl;
        qchem::report::Set("flipFixedPoints", (long)nFixed);
    }
    return {std::make_shared<const qcMesh::Mesh>(std::move(mesh)), points.TakeValue()};
}

qcMesh::Mesh MakeMesh(const Atom& atom, const qcMesh::MeshParams& mp, const Symmetry::StructureSymmetry& group, qcMesh::MeshInvariance)   // radial-only: nothing replaced
{
    if (mp.angular!=qcMesh::AngularKind::None)
        throw std::invalid_argument("MakeMesh(Atom, "+std::to_string(group.NumOps())+" ops): an angular mesh on an atom is not invariant under "
                                    "the atom's rotations (a finite direction set claims a symmetry it does not carry) -- To fix this, please "
                                    "state the radial-only set (mesh angular None), whose angular part is analytic");
    return MakeMesh(atom, mp);
}
qcMesh::FoldedMesh MakeFoldedMesh(const UnitCell& cell, const qcMesh::MeshParams& mp, const Symmetry::StructureSymmetry& group, const Symmetry::StructureSymmetry& density, CellMeshMemo* memo)
{
    return FoldOrbits(cell, MakeMesh(cell, mp, group, qcMesh::MeshInvariance::ImposedSymmetry, memo), density);   // folded: the run averages over the orbits
}
qcMesh::FoldedMesh MakeFoldedMesh(const Atom& atom, const qcMesh::MeshParams& mp, const Symmetry::StructureSymmetry& group, const Symmetry::StructureSymmetry&)
{
    return {std::make_shared<const qcMesh::Mesh>(MakeMesh(atom, mp, group, qcMesh::MeshInvariance::ImposedSymmetry)), {}};   // one direction per RadialSphere: every orbit is one point
}

qcMesh::Mesh MakeMesh(const Molecule& mol, const qcMesh::MeshParams& mp, const Symmetry::StructureSymmetry& group, qcMesh::MeshInvariance)   // replaces no recipe: the one Lebedev set is rotated into the frame
{
    return InvariantMolecularMesh(mol, mp, group, group).mesh;
}

qcMesh::FoldedMesh MakeFoldedMesh(const Molecule& mol, const qcMesh::MeshParams& mp, const Symmetry::StructureSymmetry& group, const Symmetry::StructureSymmetry& density)
{
    auto [mesh, points, atoms]=InvariantMolecularMesh(mol, mp, group, density);   // one site block per atom, in the same order (RequireSiteBlocks)
    std::cout << "[Becke grid] molecular point group (" << density.NumOps() << " ops): invariant mesh " << mesh.size() << " points in "
              << points->NumSets() << " orbits; rho star-averaged each iteration" << std::endl;
    qchem::report::Set("foldOps", (long)density.NumOps()); qchem::report::Set("orbits", (long)points->NumSets());   // the same, in the caller's scope
    return {std::make_shared<const qcMesh::Mesh>(std::move(mesh)), std::move(points), std::move(atoms)};
}

std::shared_ptr<const qcMesh::MeshMaker> KeepMeshMaker(const std::shared_ptr<const qcMesh::MeshMaker>& held, const UnitCell& cell)
{
    auto fresh=MakeMeshMaker(cell);
    return held && held->Geometry()==fresh->Geometry() ? held : fresh;
}

} //namespace qchem
