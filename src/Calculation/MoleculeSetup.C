// File: Calculation/MoleculeSetup.C
//! \file Calculation/MoleculeSetup.C
//! \brief qchem::MoleculeSetup -- THE RUN SETUP of a molecular calculation (doc/CalcNetworkReview.md §2 and §7, step 7), the twin of
//! qchem::SolidSetup: the options as asked, and every decision RESOLVED from them ONCE -- the pseudopotential set (or all-electron), the
//! spin group (an open shell promoted to polarized), the electron counts, the seed, the accelerator.
//! \ingroup qchem
//
// qchem::MoleculeSetup -- THE RUN SETUP of a molecular calculation (doc/CalcNetworkReview.md §2 and §7, step 7), the twin of
// qchem::SolidSetup: the options as asked, and every decision RESOLVED from them ONCE -- the pseudopotential set (or
// all-electron), the spin group (an open shell promoted to polarized), the electron counts, the seed, the accelerator.  An
// immutable value, shared: a geometry point (a MoleculeCalculation) is built FROM it and changes none of it.  RunOptions lives here
// because the setup is what reads it; qchem.MoleculeCalculation re-exports it.
export module qchem.MoleculeSetup;
import std.compat;

import qchem.Structure;            // Structure
import qchem.Symmetry.Molecule.SortingGroup;   // the group a point's orbital basis is sorted by
import qchem.Hamiltonian.Model;    // Hamiltonian::Model
export import qchem.Symmetry.Spin; // SpinGroup -- the imposed spin subgroup, a RunOptions field
import qchem.Mesh;                 // qcMesh::MeshParams (the DFT integration grid)
export import qchem.MeshFactory.Maker;    // qcMesh::MeshMaker: a geometry point carries the maker over its own structure (V-MESH-FACTORY)
import qchem.ChargeDensity.Seed;   // SeedStrategy
import qchem.BasisSet.Gaussian.Point.Factory;   // BasisSet::Gaussian::Angular -- the ONE angular option, shared with SolidSetup; IntegralHandles
import qchem.SCFAccelerator.Factory;   // SCFAccelerators::Type (the resolved accelerator)
export import qchem.RunOptions;        // RunOptions: the one options tree (V-FACADE-PARITY P0b-2)
export import qchem.SetupDecisions;   // AcceleratorOptions (the accelerator block, every structure), the spin rule
export import qchem.SCFRecipe;         // SCFRecipe (AcceleratorOptions::recipe)
export import qchem.Pseudopotential.Set;   // PseudopotentialSet -- the setup's resolved choice
export import qchem.Accuracy;            // AccuracyTarget -- a RunOptions field
export import qchem.SetupRefusal;        // SetupRefusal + Outcome: the Admit door's failure half
export import qchem.Setup;               // Setup: what every run setup holds (V-FACADE-PARITY P1)

export namespace qchem
{

using Hamiltonian::Model;          // {E1, HF, DE1, DHF}




//! \brief THE RUN SETUP of a molecular calculation: \c RunOptions as asked, plus every decision resolved from them ONCE.
//!
//! Only geometry-INDEPENDENT decisions live here (doc/CalcNetworkReview.md §2): the pseudopotential set, the spin group, the
//! electron counts, the seed, the accelerator and its EMax gate.  The basis, the Hamiltonian and the electron configuration
//! belong to a geometry point and are built from this by \c MoleculeCalculation.  Built only by \c Resolve, held as
//! \c shared_ptr<const MoleculeSetup>.
//! The Becke XC mesh's ENTRY RUNG on a molecule (pin 31; doc/GeometryOptimizationPlan.md §14.1): an unstated mesh starts here and
//! climbs only up, so an anchor moves only where this rung misses eps.  Today's former default, kept so nothing moves that met eps.
//! The molecule's DEFAULT XC mesh (unstated \c RunOptions::quadratureMesh): MHL m3 alpha 2, Lebedev, Becke order 2, both counts UNSTATED (0) so
//! the run climbs the Becke ladder from the entry rung below (pin 31 rule 1).  Was \c CalcOptions::mesh's member default.
inline const qcMesh::MeshParams kMolecularMeshDefault = {.radial = qcMesh::RadialKind::MHL, .nRadial = 0, .mhl_m = 3, .mhl_alpha = 2.0,
                                                         .angular = qcMesh::AngularKind::Lebedev, .angularDegree = 0, .beckeOrder = 2};
//! The molecule's DEFAULT MODEL (unstated \c RunOptions::model; policy KindDefaults): PBE0 (user ruling 2026-11, relayed by the
//! controller: "molecules default to PBE0"; atoms keep HF, solids LDA -- a solid has no exact exchange).  Gated against PySCF before
//! the flip (M_GGA.*_PBE0_PySCF, H2O and the O2 triplet to 1e-7).  The deck writer reads it too, so a record reloads to the same run.
inline constexpr Hamiltonian::Model kMoleculeDefaultModel = Hamiltonian::Model::PBE0;
//! The engine of a molecule's integrals when the run states none (user 2027-01-01: "default to libCint is fine for now").  Solids have no choice: MnD.
inline constexpr BasisSet::Gaussian::Engine kMoleculeDefaultEngine = BasisSet::Gaussian::Engine::LibCint;
//! The molecule's ORTHOGONALISATION: Auto, and NOT a user option (policy ForeignOption refuses ortho / orthoTol): a molecule's basis is not
//! vetted at setup, so the solver keeps its own guard against near-null overlap modes (the atom's reason, \c kAtomDefaultOrtho; on the
//! short tier's molecules Auto and Cholesky gave the same numbers, 0 movers, 2026-12-15).  \c MoleculeCalculation::FramesOrtho applies it.
inline constexpr qchem::Ortho kMoleculeDefaultOrtho = qchem::Auto;
//! THE MOLECULE'S VIEW of the options tree: \a asked with the molecule's defaults filled (\c kMoleculeDefaultModel, all-electron, \c kMolecularMeshDefault)
//! and what a molecule does not consume REFUSED (policy ForeignOption): the `solid` block, Nelec / charge, ortho, spins, the top-level
//! accelerator / recipe.
RunOptions MoleculeOptions(const RunOptions& asked);
//! A caller that edits ONE field of a molecule's quadrature mesh starts from the molecule's default (\c kMolecularMeshDefault), filled on first use.
inline qcMesh::MeshParams& MoleculeQuadratureMesh(RunOptions& o) { if (!o.quadratureMesh) o.quadratureMesh=kMolecularMeshDefault; return *o.quadratureMesh; }
inline constexpr int kMolecularMeshEntryRadial = 80;
inline constexpr int kMolecularMeshEntryDegree = 29;

struct MoleculeSetup : Setup
{
    //! \brief THE ONE RESOLVE PHASE, as an OUTCOME: the door for USER INPUT (the GUI binding, a command line).  Options that contradict
    //! each other or the structure -- a multiplicity whose parity disagrees with the electron count, an unknown accelerator name, an
    //! unstated basis or one that does not cover an element, a route the code does not realize -- come back as a \c SetupRefusal naming
    //! the policy that refused.  A broken invariant still throws.
    //! TYPED (V-MESH-FACTORY §8 step 2): the door takes the CONCRETE structure, so the setup can build every geometry point's mesh maker
    //! without a cast (CLAUDE.md, "constructors pass concrete objects").  A caller holding only a \c Structure& spells out its concrete type.
    static Outcome<std::shared_ptr<const MoleculeSetup>, SetupRefusal> Admit(const Molecule& st, const RunOptions& opts, const AcceleratorOptions& acc = {});
    //! \brief \c Admit, THROWING its refusal (a \c policy::Refused, a \c std::invalid_argument, with the refusal's sentence).  For CODE that
    //! states its own options -- tests, probes, a campaign driver -- where a refusal is the caller's programming error (CLAUDE.md).  Never for
    //! user input: the GUI binding and \c scfrun go through \c Admit.
    static std::shared_ptr<const MoleculeSetup> Resolve(const Molecule& st, const RunOptions& opts, const AcceleratorOptions& acc = {});

    //! The shared decisions are the base's (\c Setup): \c opts (\c spin promoted for an open shell, \c seed resolved per model), \c acc,
    //! \c accParams (the DIIS engage gate: the model's default when unstated), \c accelerator, \c pp, \c structure (deep-copied, TRUE charges),
    //! \c Ne / \c nUp / \c nDown, \c seedKey, and \c quadratureMesh: \c *opts.quadratureMesh with an unstated axis at the entry rung
    //! (\c kMolecularMeshEntryRadial / \c kMolecularMeshEntryDegree), or the rung a pilot settled on (\c MoleculeCalculation::SizedSetup).
    //! Every Hamiltonian of a point is built on \c quadratureMesh, never on \c opts.quadratureMesh.
    //! The engines' integrals, made once from \c opts.molecule.engine: every basis and fit of the run computes with these.
    BasisSet::Gaussian::IntegralHandles integrals;
    std::string vxcFitFile;      //!< the file an Auxiliary Vxc fit is read from, by its stem (policy VxcFitSet); empty on every other fit
    bool meshStated   = false;   //!< the caller stated \c *opts.quadratureMesh (either number): audited against eps, never raised (pin 31 rule 3)
    bool meshResolved = false;   //!< a pilot settled \c quadratureMesh already (a session's later points): no climb, no audit

    //! \brief A MESH EDIT of a running calculation's setup (OOD-SOLID-Cleanup row "Setup edits by copy-and-patch move onto SetupEdit", the
    //! XC-mesh remainder, lane A 2026-12-16): the molecular twin of \c SolidSetup::GridEdit.  The XC-mesh pilot's rung, its freeze and a
    //! saved state's adopted mesh ask \c Remeshed instead of copying the setup and patching fields.
    struct MeshEdit
    {
        std::optional<qcMesh::MeshParams> quadratureMesh;   //!< the XC mesh the point's Hamiltonian is built on (a pilot's rung, a saved state's)
        std::optional<bool>               meshResolved;     //!< the mesh is final (no pilot to come)
        std::string                       why;              //!< the caller's reason, filed with the edit
        bool Empty() const {return !quadratureMesh && !meshResolved;}
    };
    //! \brief THIS SETUP WITH \a edit APPLIED (policy SetupRegrid, filed here, as the solid's \c Regridded): an empty edit THROWS (a caller
    //! defect); a STATED mesh is the user's, so a mesh edit on it THROWS too.  Never re-runs the basis, the routes or the symmetry.
    std::shared_ptr<MoleculeSetup> Remeshed(const MeshEdit& edit) const;

    //! \brief ONE GEOMETRY POINT: the structure it is built over and the mesh maker over THAT structure (V-MESH-FACTORY §8 step 2).
    //! The structure is the reference's atoms (moved, for \c MakePoint(R)), each ADDING its core charge Z - Zion to the net charge it
    //! states under a pseudopotential (so the electron count is the valence count, an ion's charge kept), or as is when all-electron.
    //! WHY THE SETUP BUILDS THE MAKER: a point's concrete structure type is known only where the reference was handed in (the typed
    //! \c Resolve); a point rebuilt later from the abstract face (\c Clone + \c MoveSites) has lost it, and getting it back would be a cast.
    //! So \c Resolve stores a TYPED point builder, and every point (the reference, or a geometry step) comes out of it with its maker.
    struct Point
    {
        std::shared_ptr<const Structure>         structure;
        std::shared_ptr<const qcMesh::MeshMaker> meshMaker;   //!< builds meshes over \c structure, never over the reference
        //! \brief What the point's meshes respect (policy MeshSymmetry; OOD-SOLID V-FOLD-NEUTRAL, user ruling 2026-11-23): the D2h-type
        //! subgroup H of the point's OWN point group (the abelian subgroup the SALC blocking uses), so a step that breaks a mirror gets the
        //! smaller group at that point; the density averaged over H's orbits only when the run imposes symmetry.  \c NoSymmetry for a run
        //! that builds no XC mesh, a C1 molecule (it stays in the lab frame, D3), a recipe whose angular rule cannot carry H, or a geometry
        //! that carries H only to the detection tolerance, not to \c kMeshGeometryTol.
        qcMesh::MeshSymmetry meshSymmetry;
        //! The group the run imposes, on this point's atoms: the basis is sorted into its irreps.  Empty on a free run.
        std::optional<Symmetry::Molecule::SortingGroup> imposedGroup;
    };
    //! \brief The name of the imposed group when it is the molecule's whole group and not one of the eight abelian ones, "Td"; else empty.
    //!
    //! The blocks of such a group can hold several equal orbitals for each level, and not everything downstream knows that yet.
    std::string WholeGroupImposed() const;
    //! \brief POLICY WholeGroup: REFUSES (\c policy::Refused) \a what, which is not built yet for the blocks of a whole group, when the run imposes one.
    void RefuseUnderAWholeGroup(const std::string& what) const;
    Point MakePoint() const;                                //!< at the reference geometry
    //! \brief The reference's sites moved to \a R (one position per atom, atom order).
    //!
    //! THROWS \c std::invalid_argument when the atoms there no longer have the group the run imposes: the blocks that the carry and the energy surface are written in would change,
    //! which takes a NEW setup, the user's choice.  Every driver that moves atoms off the group runs a lower-group setup, so such an R is a wiring defect.
    Point MakePoint(const std::vector<rvec3_t>& R) const;
    //! THE PRE-RUN PP / FUNCTIONAL CHECK (user 2026-11-12: track, warn and guide, mostly in the GUI): every element's pseudopotential
    //! against this setup's model: its fit (CP2K label + libxc ids), match yes/no, and the model to state to match it.  What the run will warn about,
    //! answered without running, so a GUI reads it here and never recomputes it.  Empty for an all-electron or non-DFT setup.  THROWS on a fit with no libxc mapping.
    std::vector<Hamiltonian::PPFunctionalCheck> PPFunctionalChecks() const;
    //! \brief THE ACCELERATOR ADMISSION, one door for the setup and every schedule stage (OOD "Per-stage accelerator on a molecule or an
    //! atom", 2026-12-04): \a asked (\c Auto = DIIS) as this kind runs it, with the refusals the setup's own type met -- Null (policy
    //! \c AcceleratorType: no density mixer to pair it with), a gradient consumer (GDM, the Ladder) on a route whose H is not dE/dD (pin 32).
    //! THROWS \c policy::Refused; \a who names the caller in the refusal.
    SCFAccelerators::Type AdmitAccelerator(SCFAccelerators::Type asked, const std::string& who) const;

private:
    //! The typed point builder \c Resolve stores: copies the reference as its concrete type, moves its sites (\a R non-null), adds the
    //! core charges (\a pp non-null), and pairs it with \c StructureMeshMaker of that type.
    using PointBuilder=std::function<Point(const std::vector<rvec3_t>* R, const Pseudopotential::PseudopotentialSet* pp)>;
    PointBuilder itsPointBuilder;
    //! The group the run imposes, as it stands at the reference: the stated one, or else the one detected there.  Empty on a free run.
    std::optional<Symmetry::Molecule::SortingGroup> itsImposedGroup;
    //! That group on the atoms of another \a point.  Throws \c std::invalid_argument when they do not have it.
    Symmetry::Molecule::SortingGroup ImposedGroupAt(const Structure& point) const;
    //! The policy MeshSymmetry at one point (see \c Point::meshSymmetry), whose imposed group is known; \a report files the policy row (the reference point; a later
    //! point reports only when its group differs from the reference's).
    qcMesh::MeshSymmetry MeshSymmetryAt(const Point& point, bool report) const;
    std::string itsMeshGroup;   //!< the reference point's mesh group, as MeshSymmetryAt last reported it (a later point's comparison)
    //! The structure-neutral body of \c Resolve, once the typed door has stored \c structure and \c itsPointBuilder in \a s.
    static std::shared_ptr<const MoleculeSetup> Decide(std::shared_ptr<MoleculeSetup> s, const RunOptions& asked, const AcceleratorOptions& acc);
};

} // namespace qchem
