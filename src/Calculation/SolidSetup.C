// File: Calculation/SolidSetup.C
//! \file Calculation/SolidSetup.C
//! \brief qchem::SolidSetup -- THE RUN SETUP of a periodic calculation (doc/CalcNetworkReview.md §2 and §7, step 6): the options as asked,
//! and every decision RESOLVED from them ONCE -- the pseudopotential set, the imposition (the run policy's veto applied), the magnetic
//! decoration, the XC quadrature (Auto resolved), the spin counts.
//! \ingroup qchem
//
// qchem::SolidSetup -- THE RUN SETUP of a periodic calculation (doc/CalcNetworkReview.md §2 and §7, step 6): the options as
// asked, and every decision RESOLVED from them ONCE -- the pseudopotential set, the imposition (the run policy's veto applied),
// the magnetic decoration, the XC quadrature (Auto resolved), the spin counts.  An immutable value, shared: a geometry point
// (a SolidCalculation) is built FROM it and changes none of it, which is what lets a geometry optimizer move the atoms under one
// fixed setup (step 8).  RunOptions lives here because the setup is what reads it; qchem.SolidCalculation re-exports it.
export module qchem.SolidSetup;
import std.compat;

import qchem.Lattice_3D;                      // Lattice_3D (crystal + BZ mesh)
import qchem.Structure;                       // Structure
import qchem.BasisSet;                        // Real_BS (the molecular orbital basis)
import qchem.BasisSet.Lattice.BasisSet;       // CellImages, GPWTolerances, LMultipletTrim
import qchem.BasisSet.Gaussian.Point.Factory; // BasisSetData (the registered basis files)
import qchem.Hamiltonian.Model;               // HubbardManifold, VxcFit
import qchem.SCFAccelerator.Factory;          // Type, AcceleratorParams
import qchem.ChargeDensity.Seed;              // SeedStrategy
import qchem.Mesh;                            // qcMesh::MeshParams / UnitCellKind
import qchem.Mesh.XCPolicy;                   // qcMesh::QuadratureMeshDefault (the BeckeXCParams recipe under Auto)
import qchem.RunPolicy;                       // RunPolicySpec
export import qchem.RunOptions;               // RunOptions: the one options tree (V-FACADE-PARITY P0b-2)
export import qchem.SetupDecisions;           // AcceleratorOptions (the accelerator block, every structure), the spin rule
export import qchem.SCFRecipe;                // SCFRecipe (the stage's material regime, beside its accelerator)
export import qchem.SetupRefusal;             // SetupRefusal + Outcome: the Admit door's failure half
export import qchem.Setup;                    // Setup: what every run setup holds (V-FACADE-PARITY P1)
import qchem.Symmetry.StructureSymmetry;      // StructureSymmetryPtr (KeptSymmetry, DetectedSymmetry)
export import qchem.Symmetry.Spin;            // SpinGroup -- the imposed spin subgroup, a RunOptions field (R6)
export import qchem.AuditFootprint;           // AuditFootprintCalibration (the audit RSS policy's expert knob)
export import qchem.Pseudopotential.Set;      // PseudopotentialSet -- the setup's resolved choice

export namespace qchem
{

//! \brief How to set up a periodic calculation.  Designated-initializer friendly:
//!     auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(lattice, basis, {.Nelec=8, .species={{"Si",4}}})).TakeValue();
//!     auto answer=calc->Converge();
//! A Hubbard manifold spelled the way the literature quotes it: \a U in eV.  (0.147 Ha = 4.0 eV.)  The projector is
//! the DEFAULT one -- the pseudo-atom's own \f$l\f$ orbital, independent of the orbital basis (HubbardProjectorPlan
//! increment 5, 2026-10-25; atomic, i.e. QE's `atomic`).
inline Hamiltonian::HubbardManifold HubbardU(size_t site, int l, double U_eV)
{
    return Hamiltonian::HubbardManifold{site, l, U_eV/27.211386245988};
}
//! CP2K's LOWDIN manifold, NAMED: every LMultiplet of angular momentum \a l on the site, \f$T=S^{1/2}[:,M]\f$ (the block's
//! own columns).  The CP2K-parity route (the CP2K-gated +U tests and the CrossCode decks name it).
inline Hamiltonian::HubbardManifold HubbardU_SiteLMultiplets(size_t site, int l, double U_eV)
{
    Hamiltonian::HubbardManifold M{site, l, U_eV/27.211386245988};
    M.projector=Hamiltonian::HubbardProjectorKind::SiteLMultiplets;
    return M;
}
//! The pseudo-atomic manifold, Löwdin-orthogonalised in the TRUE overlap among every ortho-atomic manifold of the run
//! (QE's `ortho-atomic`); list the spectators (O 2p, O 2s, Mn 4s) at U=0 to reproduce QE's full set.
inline Hamiltonian::HubbardManifold HubbardU_OrthoAtomic(size_t site, int l, double U_eV)
{
    Hamiltonian::HubbardManifold M=HubbardU(site, l, U_eV);
    M.orthoAtomic=true;
    return M;
}


//! \brief REFUSES (\c policy::Refused, rows SiteSpins / StatedMagneticOrdering) unless \a o states its magnetic ordering where the run needs
//! one: a polarized run carrying a Hubbard manifold must give \c spins (\c greyImposition, the erasure control, is exempt), and a stated
//! \c spins must have one entry per site of \a st, each -1, 0 or +1.  User input, so the refusal reaches a caller as a \c SetupRefusal
//! through \c SolidSetup::Admit; \c deck::Vet calls it too, so \c scripts/vet-decks catches a deck before it runs.
//! The solid's DEFAULT MODEL (unstated \c RunOptions::model): LDA, the functional every GTH-LDA pseudopotential and the shipped seed library
//! were made for (a solid has no exact exchange, so not the molecule's PBE0).  The deck writer reads it too, so a record reloads to the same run.
inline constexpr Hamiltonian::Model kSolidDefaultModel = Hamiltonian::Model::LDA;
//! The solid's DEFAULT PSEUDOPOTENTIAL SET (unstated \c RunOptions::pp): a periodic run is valence-only (no all-electron periodic route).
inline constexpr const char* kSolidDefaultPP = "gth-lda-valence";
//! The solid's DEFAULT ORTHOGONALISATION (unstated \c RunOptions::ortho): Cholesky -- a periodic basis's conditioning is vetted (and trimmed
//! on request) at setup, so the solver takes no truncation of its own (\c orthoTol is the trim's, not the solver's).
//! WHY NOT THE ATOM'S AND THE MOLECULE'S Auto (OOD G4 "Per-kind defaults", 2026-12-15): Auto would drop near-null modes silently in the
//! solver, where the solid REFUSES a numerically singular S at setup and trims only on request (79a36d153): a silent drop would hide it.
inline constexpr qchem::Ortho kSolidDefaultOrtho = qchem::Cholesky;
//! The solid's DEFAULT DENSITY-BALL FACTOR (unstated \c RunOptions::Solid::cutoffFactor): the auto ball's START, \f$E_{cut}=2\alpha_{max}\f$
//! (the density's own product exponent).  Only a START: the raster pilot judges it; at accuracy 0 (no pilot) an unstated ball is REFUSED.
inline constexpr double kSolidDefaultCutoffFactor = 2.0;
//! THE SOLID'S VIEW of the options tree: \a asked with the solid's defaults filled (\c kSolidDefaultModel, \c kSolidDefaultPP, \c QuadratureMeshDefault,
//! \c kSolidDefaultOrtho; policy KindDefaults names each one filled) and what a periodic run does not consume REFUSED (policy ForeignOption): the
//! `molecule` block, xalpha, a Hartree route, symmetryTol; and (policy DensityBall) a GPW run at accuracy 0
//! stating neither \c solid.densityEcut nor \c solid.cutoffFactor.  Fills \c solid.cutoffFactor (\c kSolidDefaultCutoffFactor).
RunOptions SolidOptions(const RunOptions& asked);
//! \brief THE ONE PLACE a GPW run's rigorous target and its calibrations meet (module review of qcCommon step 3, 2026-12-22): the run's
//! \c accuracy (eps, the rigorous side) with \c solid.accuracyCalibration (the empirical side).  accuracy 0 builds the EXPLICIT
//! \c GridAccuracy::NoTarget (stated rasters); a negative accuracy is REFUSED.
BasisSet::Gaussian::GridAccuracy GridAccuracyOf(const RunOptions& o);
//! The error measure the library's client-split calibrations are judged on, for what the run's client consumes.
BasisSet::Gaussian::ErrorMeasure MeasureOf(ClientConsumes c);
//! A caller that edits ONE field of a periodic run's XC mesh starts from the solid's default (\c qcMesh::QuadratureMeshDefault), filled on first use.
inline qcMesh::MeshParams& SolidQuadratureMesh(RunOptions& o) { if (!o.quadratureMesh) o.quadratureMesh=qcMesh::QuadratureMeshDefault(); return *o.quadratureMesh; }
void RequireStatedMagneticOrdering(const RunOptions& o, const Structure& st);
//! \brief REFUSES (\c policy::Refused, row SiteCharges) unless a stated \c o.solid.siteCharges has one entry per site of \a st, sums to zero
//! (formal charges conserve the cell's charge, as the derived ones do), and seeds an \c IonicSAD run.  Empty passes.  Called by the
//! resolve phase and by \c deck::Vet, as \c RequireStatedMagneticOrdering is.
void RequireConsistentSiteCharges(const RunOptions& o, const Structure& st);
//! \brief The electron count per spin channel, (nUp, nDown), for \a o.multiplicity and the RESOLVED electron count \a nel (decision 2).
//! REFUSES (\c policy::Refused, row SpinMultiplicity) an impossible request: a multiplicity whose parity disagrees with \a nel or that exceeds it -- in particular multiplicity 1
//! (the EXPLICIT two-channel singlet, nUp = nDown) on an odd \a nel, unless \c o.solid.spinsShareFermi lets one Fermi level set the channels
//! (a metal: the counts are only the split the occupations start from).  Called by the resolve phase and by \c deck::Resolve.
std::pair<int,int> SpinChannelCounts(const RunOptions& o, int nel);
//! \brief THE PERIODIC GGA ROUTE (GGA stage 3), asked once the XC mesh and the imposition are resolved (\a quadratureMesh, \a imposed): a GGA runs
//! on the FREE Becke δ point route, and every other periodic route REFUSES it by name (policy GGARoute).  A non-GGA passes silently.
//! \a choseBecke: the setup itself picked the Becke mesh for an unstated one (the row says so).  CLIENTS: the setup (\c Resolve, on what it
//! resolved) and \c deck::Vet (on the deck's stated mesh; an unstated one is what the setup will choose, Becke).
void RouteSolidGradient(const RunOptions& o, const qcMesh::MeshParams& quadratureMesh, bool imposed, bool choseBecke=false);

//! \brief HOW the molecular orbital basis of a GPW run is made at a geometry: the frozen RECIPE a geometry step rebuilds
//! (doc/CalcNetworkReview.md §3.2 item 2, §7).
//!
//! The trim (doc/Pins.md pin 22) is STATED, or decided ONCE by the vet-stage loop when the setup is resolved -- at the
//! REFERENCE geometry -- and then FROZEN into \c trim: re-vetting at every geometry would make the energy surface
//! discontinuous.  It used to be the deck's (\c deck::Run) and nothing else's, so a calculation built in code got no trim
//! at all; the recipe is its one home now.
struct GaussianBasisRecipe
{
    BasisSet::Gaussian::BasisSetData data = BasisSet::Gaussian::BasisSetData::VALENCE_LOWQ_SR;   //!< the registered basis file
    std::string                       file;   //!< a .bsd path (or a bare name in the shipped directory) used INSTEAD of \c data; empty = \c data
    BasisSet::Gaussian::LMultipletTrim     trim;   //!< LMultiplets read the file WITHOUT (element, l, exponent); empty = the file as written
    //! Decide \c trim by the vet-stage loop at the run's \c orthoTol on the reference geometry's full k-mesh -- EXCLUSIVE with a
    //! stated \c trim.  \c SolidSetup::Resolve runs it once and stores the frozen result (\c autoTrim false, \c trim filled).
    //! Needs an \c orthoTol > 0, which it trims at; \c orthoTol alone never trims (user ruling 2026-11-04).
    bool                              autoTrim = false;
    //! The angular form, the SAME option as the molecular \c CalcOptions::angular (user, 2026-11-12, structure-neutral options).
    //! \c Spherical wraps the MnD Cartesian lattice basis in the spherical lattice view (contaminant-free d/f).
    BasisSet::Gaussian::Angular       angular = BasisSet::Gaussian::Angular::Cartesian;
    //! The pair-loop tolerances \c Make BINDS on the basis it builds (D-ENV-TOL option A, 2026-10-31): set by \c SolidSetup::Resolve
    //! from \c RunOptions::tolerances (the one source -- a caller's value here is replaced), frozen with the trim so a geometry
    //! step's basis computes at the same setting.  The GPW evaluator checks them; it no longer sets them.
    BasisSet::Gaussian::GPWTolerances tolerances;

    //! The basis over \a cell's atoms, its pair-loop \c tolerances bound before anything can compute from it.  CHECKS the file's
    //! declared pseudopotential provenance against \a pp first (D-BASIS-PP): THROWS naming the file, the element and both q on a
    //! mismatch.  \a cell must outlive the basis.  \a box: the cell's lattice, which the image-tail screen
    //! (\c GPWTolerances::imageTailEps) is bound at (ToleranceBinding::BindImageScreen); read during the call only.
    std::shared_ptr<const BasisSet::Real_BS> Make(const Structure& cell, const CellGeometry& box, const Pseudopotential::PseudopotentialSet& pp) const;
};

//! \brief THE RUN SETUP of a periodic calculation: \c RunOptions as asked, plus every decision resolved from them ONCE.
//!
//! WHAT IS HERE, AND WHAT IS NOT (doc/CalcNetworkReview.md §2).  A run splits into three lifetimes: the SETUP (the choices and
//! what is resolved from them), the GEOMETRY POINT (the Bloch basis, S, the Hamiltonian's geometry-keyed terms, the electron
//! configuration over the basis's k-blocks) and the SCF STATE.  Only the first lives here.  Every member is a decision that does
//! not change when the atoms move -- the set, the imposition, the decoration, the XC quadrature (sized from exponents and the cell,
//! never from positions), the spin counts -- so a geometry optimizer can rebuild the point at new positions under the SAME setup.
//! A field that would depend on positions does not belong here.
//!
//! Built only by \c Resolve, held as \c shared_ptr<const SolidSetup>: immutable once made.
struct SolidSetup : Setup
{
    //! \brief THE ONE RESOLVE PHASE (doc/Pins.md pin 11), as an OUTCOME: the door for USER INPUT (a deck, a GUI form, a command line).
    //! Installs \a opts.solid.policy as the process run policy FIRST (every factory after it consults the policy), then decides.  Options
    //! that contradict each other or the structure -- an unstated magnetic ordering, a multiplicity whose parity disagrees with
    //! \c Nelec, a stated Nelec the species disagree with, \c numBands too small, a route the code does not realize, a basis that does
    //! not cover the cell -- come back as a \c SetupRefusal naming the policy that refused (its row is in the run report too).  A
    //! broken invariant still throws.  \a mol: the molecular orbital basis at \a lat's geometry -- the XC-mesh sharpness reads its
    //! α_max, and a GPW point is built over it; a plane-wave run ignores it.
    static Outcome<std::shared_ptr<const SolidSetup>, SetupRefusal> Admit(const Lattice_3D& lat, std::shared_ptr<const BasisSet::Real_BS> mol,
                                                     const RunOptions& opts,
                                                     const AcceleratorOptions& acc = {});
    //! \c Admit from a basis RECIPE: the molecular basis is made at \a lat's geometry by \a recipe (its provenance checked against
    //! the run's set), after the vet-stage loop -- if the recipe asks for it -- has decided the trim, which is then frozen in
    //! \c recipe.  A setup with a recipe can rebuild its basis at moved atoms (a geometry step); one from a pre-built \a mol cannot.
    static Outcome<std::shared_ptr<const SolidSetup>, SetupRefusal> Admit(const Lattice_3D& lat, const GaussianBasisRecipe& recipe,
                                                     const RunOptions& opts,
                                                     const AcceleratorOptions& acc = {});
    //! \brief \c Admit, THROWING its refusal (a \c policy::Refused, a \c std::invalid_argument, with the refusal's sentence).  For CODE
    //! that states its own options -- the tests, the probes (\c gpwprobe), a campaign driver: there a refusal is the caller's programming
    //! error, which no one at run time can act on, so it throws (CLAUDE.md).  Never for user input: a deck, the GUI binding or a command
    //! line goes through \c Admit and reports the refusal.
    static std::shared_ptr<const SolidSetup> Resolve(const Lattice_3D& lat, std::shared_ptr<const BasisSet::Real_BS> mol,
                                                     const RunOptions& opts,
                                                     const AcceleratorOptions& acc = {});
    //! \c Resolve from a basis RECIPE (\c Admit's recipe door, throwing; for code that states its own options).
    static std::shared_ptr<const SolidSetup> Resolve(const Lattice_3D& lat, const GaussianBasisRecipe& recipe,
                                                     const RunOptions& opts,
                                                     const AcceleratorOptions& acc = {});
    //! THE PRE-RUN PP / FUNCTIONAL CHECK (user 2026-11-12: track, warn and guide, mostly in the GUI): every element of the reference
    //! cell, its pseudopotential's fit (CP2K label + libxc ids) against \c opts.model, match yes/no, and the model to state to match it.  What the
    //! run will warn about, answered without running; a GUI reads it here and never recomputes it.  THROWS on a fit with no libxc mapping.
    std::vector<Hamiltonian::PPFunctionalCheck> PPFunctionalChecks() const;
    //! THE RUN'S FUNCTIONAL, as resolved: the model with its LDA correlation (xc.ldaCorrelation, or PZ81 under policy.qeCompat; VWN5 unstated).
    //! Every solid consumer of the functional (the Hamiltonian builds, the XC points, the PP-fit check) asks HERE, never ModelToXC(model),
    //! so an option on the functional cannot be dropped at one site.  THROWS for a non-DFT model (\c ModelToXC's rule).
    Hamiltonian::XCFunctional Functional() const;

    //! The shared decisions are the base's (\c Setup): \c opts (\c ortho: a plane-wave run's default Cholesky becomes Orthonormal; \c seed
    //! and \c Nelec resolved; \c solid.tolerances' raster demands, see \c rastersResolved), \c acc and \c accParams (resolved over the GPW
    //! production recipe, the solid's per-kind defaults; a stage derives its own from it, a restored stage's Ladder rung), \c accelerator
    //! (\c opts.accelerator: \c Auto lets each stage decide), \c pp (always set: \c opts.pp with the \c opts.species overrides), \c structure
    //! (the reference cell, the one the reference basis is built over, held so it outlives that basis), \c Ne / \c nUp / \c nDown, \c seedKey
    //! (\c pp's functional and, per element, its q: the seed is the SAME pseudo-atom as the terms), \c xcMesh (\c Auto RESOLVED, the facade's
    //! decision 1), \c imposed (the caller's \c imposeSymmetry AND the run policy's permission: CP2K parity vetoes the capability) and \c spins
    //! (the imposition's MAGNETIC DECORATION, what makes the group Shubnikov: stated, or -- for an imposed polarized run without +U only --
    //! derived from the seed; EMPTY when the run imposes nothing or the grey group).
    //! The REFERENCE lattice the setup was resolved at (the trim vetted, the imposed group detected); \c structure is its cell.
    Lattice_3D                               lattice;
    std::shared_ptr<const BasisSet::Real_BS> mol;    //!< the molecular orbital basis at the REFERENCE geometry
    //! How \c mol was made, the trim FROZEN; empty when the caller handed a pre-built basis (that setup cannot follow moved atoms).
    std::optional<GaussianBasisRecipe>       recipe;
    bool planeWave = false;   //!< \c opts.solid.orbitalBasis is PlaneWave
    //! \brief THE RUN'S POLICY, resolved ONCE from \c opts.solid.policy (D-MUTABLE-STATICS-RUNPOLICY group A): every decision the setup and
    //! its facade make from a CP2K deviation reads THIS (there is no process-wide policy), so a run states the policy it holds.
    RunPolicy policy;
    //! \brief THE DISPERSION TERM (policy \c Dispersion, qchem.DispersionPolicy): the model and its D3 parameters, resolved once at the
    //! reference geometry; model None when the run adds none.  No lattice: each Hamiltonian build fills its own point's cell.
    Hamiltonian::DispersionTerm dispersion;
    //! \brief THE FIRST ITERATE'S LOWER BOUND (policy \c FirstIterateFloor): the sum of the cell's free pseudo-atom energies (the seed
    //! library's neutral entries at the run's q) less \c opts.solid.firstIterateMargin per atom; EMPTY energy when a species has no
    //! library energy (its \c basis says which).  The iterator refuses a first iterate below it as a collapse.
    FirstIterateFloor firstIterateFloor;
    bool ggaChoseBecke = false;   //!< a GGA with the XC mesh unstated: the setup chose the Becke delta route (policy GGARoute, GGA stage 3)
    //! \brief IS THE XC MESH THE SITE-ADAPTED INVARIANT ONE?  The mesh factory builds it for an imposed run AND for a free run with symmetric
    //! numerics (\c opts.solid.quadratureMeshSymmetric, the default), so every decision that sizes, climbs or prices a Becke mesh asks THIS, never
    //! \c imposed alone.  Asking \c imposed sent the same Li bcc PBE k222 deck, mesh unstated, to L 47 imposed and L 53 free, a 3.6e-7 Ha
    //! split that was the mesh, not the fold (lane S 2026-12-02, OpenWork QuadratureMeshInvariance (4), its first gate).
    bool InvariantQuadratureMesh() const {return imposed || opts.solid.quadratureMeshSymmetric.value();}   //!< resolved by Resolve (policy QuadratureMeshInvariance)
    //! \brief SELECTOR A (policy SolidXCRoute): the XC mesh is unstated and this run's raster pilot measures it, so the setup chose the UNIFORM
    //! route FIRST, with the Becke mesh as the fallback the pilot switches to when the uniform XC term stays over eps with no uniform knob left
    //! (\c SolidCalculation::CalibrateRasters, policy SolidXCRouteSwitched).  Cleared by whoever changes the route (a geometry factory, the switch).
    bool xcUniformFirst = false;
    //! \brief THE ANSATZ, decided ONCE from k and q (user ruling 2026-11-18): a TRIM block may run REAL (\c GPWParams::hamPreservesReal;
    //! a non-TRIM block is complex regardless).  False exactly when \c opts.solid.responseQMeshes plans a response.  The run's ONE source
    //! of the decision; there is no user knob (\c forceComplex retired 2026-11-19).  A test comparing real against complex on purpose sets
    //! it on a COPY of a resolved setup (tests may cheat).
    bool realTRIMBlocks = true;
    //! \brief WHICH FIELDS THE GPW RASTER SERVES, decided ONCE from the resolved XC route (policy RasterRouting, lane A 2026-11-24): a Becke
    //! mesh with the delta XC fit samples V_xc at its own points, so the raster carries V_H alone (\c HartreeOnly: pairs route on their own
    //! bound, no field floor); every other route gathers V_xc through the raster (\c HartreeXC: the V_xc core floor seats every pair on the
    //! reference or finer).  Every \c GPWParams the facade builds reads THIS, so a reference or audit ladder routes as the run does.
    BasisSet::PlaneWave::RasterFields rasterFields = BasisSet::PlaneWave::RasterFields::HartreeXC;
    //! The XC is the plane-wave fit sampled on the GPW raster (the raw XC feed exists): the one case the XC rung feed policy decides.
    bool xcFitOnRaster = false;
    //! \brief DOES THE RUN BUILD AN XC MESH?  False on a uniform route with the plane-wave fit: v_xc is sampled on the density's own L0 raster
    //! and the sized uniform cutoff names nothing built (OpenWork 3G, lane S 2026-12-10), so the banner and the resource sizing skip it.
    bool xcMeshBuilt = true;
    std::vector<int> decoration;   //!< \c spins, or all zeros: the per-site spins the run was built with (the +U site groups read it)
    //! A STATED SUBGROUP the run imposes (policy ImposedGroup; user ruling 2026-12-17): its ops' linear parts W (fractional) and its name.
    //! Empty = the whole detected group (when \c imposed).  Every imposition and \c KeptSymmetry keep only the detected ops with these W.
    std::vector<Matrix3D<double>> subgroupW;
    std::string                   subgroupName;
    //! \brief THE GROUP A GEOMETRY STEP MUST KEEP, read at \a at: the space group detected there (\c GetSpaceGroup's \f$\{W|\tau\}\f$, or
    //! the Shubnikov group under \c spins) when the setup is \c imposed, P1 (the identity alone) when it is free.  ONE rule for its two
    //! clients, so they cannot drift: \c SolidSession::ConvergeAt refuses a geometry that keeps fewer ops than the reference, and
    //! \c MakeSolidGeometryRun builds the coordinate map that keeps exactly these.  It is the DETECTED group, not the k-mesh intersection
    //! the density is star-averaged under: the positions keep the whole group, which is what the session checks.
    Symmetry::StructureSymmetryPtr KeptSymmetry(const Lattice_3D& at) const;
    //! \brief THE GROUP DETECTED at \a at, imposed or not: the space group's \f$\{W|\tau\}\f$, or the Shubnikov group under \c spins.
    //! \c KeptSymmetry is this on an imposed setup and P1 on a free one; the deck's \c gradient action projects on it whatever the
    //! imposition (a free run at a symmetric geometry keeps the group up to its own noise, reported as the off-group residual).
    //! With a stated subgroup, its operations alone; throws \c std::invalid_argument at a geometry that lacks one of them.
    Symmetry::StructureSymmetryPtr DetectedSymmetry(const Lattice_3D& at) const;
    //! \brief THE CONTRACTION WHAT-IF of this setup's basis (the user 2026-11-11, the GUI's conditioning table): its recipe with the trim
    //! CLEARED, built at the reference geometry and analysed on the full k-mesh (\c ContractionConditioning).  THROWS for a plane-wave setup
    //! (no Contractions) and for one built from a pre-built basis (no recipe to clear the trim of).
    std::unique_ptr<BasisSet::Lattice::ContractionConditioning> MakeContractionConditioning() const;
    //! \brief What the vet-stage trim removes from the UNTRIMMED recipe at \a orthoTol -- the same loop \c Resolve runs for autoTrim,
    //! for any tolerance (the what-if's reference: "autoTrim would remove these").  Writes its passes one level in, as in \c Resolve.
    BasisSet::Gaussian::LMultipletTrim MakeVetTrim(double orthoTol) const;
    //! \brief The GPW raster demands in \c opts.solid.tolerances are FINAL (C2 step 3): stated (accuracy 0), derived from a stated calibration,
    //! or settled by a pilot audit (\c SolidCalculation::SizedSetup).  false = this setup's first SCF is the PILOT: it runs on the ball's
    //! own rasters and \c SolidCalculation sizes them from what it delivered.  A plane-wave run has no raster: true.
    bool rastersResolved = true;
    //! \brief WHO SET the raster demands this setup runs (the report's \c grids.rasterSource): the user (\c Stated, accuracy 0), a stated
    //! calibration at Resolve (\c Calibration), the pilot audit (\c Pilot: on the ball's own rasters until it raises them), a saved state
    //! sized for this eps (\c SavedState), or the start raised for an ill-conditioned overlap (\c Conditioning).  Every place that writes
    //! \c opts.solid.tolerances' raster demands writes this beside it; a reader of the grids can then tell a deck value from a measured one.
    enum class RasterSource { Stated, Calibration, Pilot, SavedState, Conditioning };
    RasterSource rasterSource = RasterSource::Stated;

    //! \brief A GRID EDIT of a running calculation's setup: the GPW rasters and the density ball only (OOD-SOLID-Cleanup row "Setup edits
    //! by copy-and-patch move onto SetupEdit", lane A 2026-12-02).  The raster pilot, a conditioning restart, a saved state's adoption and
    //! a geometry client's start each change these mid-run; they ask \c Regridded instead of copying the setup and patching fields, so
    //! every such change is one door that re-checks what it may and files its policy row.  Pilot-internal: NOT the schedule's public
    //! \c SetupEdit.  Its XC-MESH half (lane A 2026-12-16, the row's remainder): the mesh's rung or kind, the uniform-first fallback, and the
    //! re-routing a switch of the XC route to the Becke mesh needs -- applied AFTER the rasters and the ball, in that order.
    struct GridEdit
    {
        std::optional<BasisSet::Gaussian::GPWTolerances> tolerances;   //!< the raster demands (rasterX, vlocRasterX, xcRasterX) and the rest as carried
        std::optional<double>       cutoffFactor;                      //!< the density ball (solid.cutoffFactor); refused beside a STATED densityEcut
        std::optional<bool>         rastersResolved;                   //!< the demands are final (no pilot to come)
        std::optional<RasterSource> source;                            //!< who set the demands (written beside a tolerances edit)
        std::optional<qcMesh::MeshParams> quadratureMesh;              //!< the XC mesh: a Becke rung, or the switch to the Becke recipe
        std::optional<bool>         xcUniformFirst;                    //!< the energy run's uniform-first XC fallback (false: the route is Becke)
        //! the XC route moved to the Becke mesh after the setup: re-run its raster routing (the raster serves V_H alone, policy RasterRouting)
        //! and its angular-rule row (policy InvariantAngularRule) on the edited mesh, as a setup that chose Becke does
        bool                        reRoute=false;
        std::string                 why;                               //!< the caller's reason, filed with the edit
        bool Empty() const {return !tolerances && !cutoffFactor && !rastersResolved && !quadratureMesh && !xcUniformFirst && !reRoute;}
    };
    //! \brief THIS SETUP WITH \a edit APPLIED, re-admitted for what a grid edit can change (policy SetupRegrid, filed here): a plane-wave
    //! setup has no raster (THROWS: a caller defect), a ball edit beside a STATED densityEcut THROWS (the user's ball is never the pilot's),
    //! a negative raster demand or a non-positive ball THROWS.  It never re-runs the basis trim, the vet or the symmetry snap: a grid
    //! cannot move them.  Returns a fresh setup.
    std::shared_ptr<SolidSetup> Regridded(const GridEdit& edit) const;
    //! \brief THIS SETUP FOR A CLIENT that consumes \a c (policies ImageTailScreen and PairRoutingEps, filed here): a setup derives its
    //! eps-derived tolerances for an ENERGY client (|dE| <= eps per atom), before it knows who will consume it; a geometry client
    //! (\c ClientConsumes::MatrixElements) holds max|dH_ij| <= eps per element, a tougher measure, so it takes each tolerance's matrix-element
    //! calibration: the image-tail screen eps / eta_tail,H (user 2026-12-14) and the pair routing eps / eta_H(alpha_max) (user 2026-12-12).
    //! Returns a copy with the tolerances, the frozen recipe and the reference basis re-bound to them (ONE rebuild), or NULL when nothing
    //! changes: stated or target-free tolerances, a plane-wave or pre-built basis, or tolerances already this client's.
    std::shared_ptr<SolidSetup> ForClient(ClientConsumes c) const;
    //! \brief THIS SETUP ROUTING ITS PAIRS AT \a eps (policy PairRoutingNearNull, which the facade files): the tolerances and the frozen
    //! recipe re-bound to it, so every later point of the run (a regrid, a geometry step) keeps it, and the reference basis remade bound to it
    //! (ONE rebuild, as \c ForClient).  A point at another geometry remakes its own basis from \c recipe.  The derivation's record (rigorous, eta, alpha_max) is kept: the
    //! near-null rule tightened a DERIVED value.  THROWS (a caller defect) on a plane-wave or pre-built setup, or on eps outside (0, 1).
    std::shared_ptr<SolidSetup> WithPairRouting(double eps) const;

private:
    SolidSetup(Pseudopotential::PseudopotentialSet p, const Lattice_3D& lat) : lattice(lat)
    {
        pp=std::move(p);
        structure=lat.GetStructure();
    }
    //! The decisions, shared by both \c Resolve overloads (the policy is already installed).
    static std::shared_ptr<SolidSetup> Decide(const Lattice_3D&, std::shared_ptr<const BasisSet::Real_BS> mol,
                                              const RunOptions&, const AcceleratorOptions&);
};

//! \brief HOW THE GPW RASTER IS ROUTED on \a s's XC route (\c s.quadratureMesh) under the asked fit \a asked (policy RasterRouting, filed here).  It
//! sets both facts the ladder reads from the route: \c s.rasterFields (\c HartreeOnly exactly when the mesh is Becke and the fit resolves
//! to the delta fit, V_xc sampled at the Becke points; else \c HartreeXC) and \c s.xcFitOnRaster (the fit resolves to the plane-wave fit,
//! the one case lane A's XC rung feed policy decides).  CLIENTS: the setup (\c Resolve), and the two places that change the route AFTER it
//! -- a geometry run's factory (an unstated mesh -> Becke) and the raster pilot's switch uniform -> Becke (selector A) -- so a route changed
//! later routes the raster as one chosen at setup, and a run switched to Becke is never given the uniform feed's raised rung.
void ResolveRasterRouting(SolidSetup& s, Hamiltonian::VxcFit asked);

//! \brief THE ANGULAR RULE OF AN INVARIANT BECKE MESH (policy InvariantAngularRule, filed here; lane B 2026-12-12, moved out of the mesh library).
//! A Becke XC mesh built invariant -- an imposed group, or a free run's symmetric numerics (\c SolidSetup::InvariantQuadratureMesh) -- is
//! SITE-ADAPTED: each site's angular set must be invariant under that site's own group, which a Lebedev or GaussLegendre rule is not in
//! general, so the builder (\c qchem::MakeMesh(cell, mp, ops, why)) takes the invariant rule of the recipe's DEGREE and reads no scheme.  This
//! names the substitution on every run that meets it: the scheme the recipe carries, the degree, and which of the two user choices caused
//! it.  A recipe whose degree is unset (<= 0) takes the calibrated Becke degree, said in the same row.  No-op on any other route.  CLIENTS:
//! the setup (\c Resolve) and the two places that switch the route to Becke AFTER it (as \c ResolveRasterRouting's).
void ResolveInvariantAngularRule(SolidSetup& s);

//! The report's \c grids.rasterSource spelling: who set the raster demands the run samples on.
const char* RasterSourceName(SolidSetup::RasterSource r);

} //export namespace qchem
