// File: BasisSet/Lattice/BasisSet.C  Factory + container for 3D-periodic (plane-wave) basis sets.
//! \file BasisSet/Lattice/BasisSet.C
//! \brief Factory + container for 3D-periodic (plane-wave) basis sets.
//! \ingroup qcLattice_BS
//
// The public entry point for building a crystal basis set: hand it a Lattice_3D (the cell + its
// Brillouin-zone grid) and a cutoff, get back an abstract tBasisSet<dcmplx>.  The concrete container
// (PW_BasisSet) and the per-k PlaneWave::PlaneWave_IBS list it owns are an implementation detail (Imp/BasisSet.C);
// callers are forced through the polymorphic BasisSet interface, exactly as for molecular bases.
export module qchem.BasisSet.Lattice.BasisSet;
import std.compat;
export import qchem.BasisSet;                          // Complex_BS (= tBasisSet<dcmplx>)
export import qchem.Lattice_3D;                        // Lattice_3D (the crystal structure + BZ grid)
export import qchem.Lattice_3D.Imposition;             // CrystalImposition (GPWParams::imposition, V-BS-SYMMETRY)
export import qchem.Mesh.Maker;                        // qcMesh::MeshMaker (the maker over the cell, an argument below)
export import qchem.BasisSet.Gaussian.Lattice.GPWTolerances;   // GPWParams::tol (D-ENV step 5)
export import qchem.BasisSet.Gaussian.Lattice.CellImages;    // Gaussian::CellImages (the GPWFactory mode argument).  NOT GPW_IBS: the concrete
                                                              // basis stays behind the factory (D-BUILD-BLAST: it put GPW_IBS in 132 TUs' rebuild)
export import qchem.BasisSet.Gaussian.Lattice.RasterLadder;  // Gaussian::GpwRasterLadder (MakeRasterLadder, V-BS-RASTER)
export import qchem.BasisSet.Gaussian.Lattice.LatticeScreener;  // GPWParams::screener + MakeLatticeScreener (V-SCREENER-ON-BASIS)
export import qchem.BasisSet.Orbital_1E_IBS;                   // GPW_PointBlocks::Block (the point's shared blocks, S4c step 4)
export import qchem.BasisSet.BasisCache;                       // GPW_PointBlocks::Cache (the one cache the point's blocks are built with)
export import qchem.BasisSet.Gaussian.Lattice.LocalPPLongStore; // GPWParams::longStore (GridOwnershipDesign S3)
export import qchem.BasisSet.PlaneWave.Evaluators; // PlaneWave::RasterFields (GPWParams::rasterFields)
export import qchem.BasisSet.Gaussian.Point.LMultipletTrim;   // LMultipletTrim (VetStageTrim's decision, pin 22)
import qchem.Types;                                    // dcmplx

export namespace qchem::BasisSet::Lattice
{

//! \brief THE POINT'S BLOCKS (GridOwnershipDesign S4c step 4): every GPW block at one geometry point, shared by every GPW basis over them --
//! the run's, a raised round's, each raster pilot reference's, the band path's.  A block holds no raster fact since S4c step 3 (the fit
//! carries the ladder), so a basis over the point's blocks is a cheap per-recipe VIEW: its own ladder, imposition and fits over shared blocks.
//! Each block is built on the first ask and keyed by the CONTENT of what makes it (the molecular basis's serial, the cell, k and its weight,
//! the scalar, the image mode, the stream fold, the pair-loop tolerances, the screener's kind, the fallback raster's rules; \c GPW_BasisSet
//! writes the key), so a basis over other functions or other pair-loop tolerances gets blocks of its own.  The point's policy objects a
//! block also holds -- the mesh maker, the r-grid registry, the V_loc long store, the imposed density group -- are the point's by the
//! caller's contract (the facade makes one of each per point, as it makes this set) and are the first asker's.  All blocks are built with
//! ONE cache (\c Cache), which a set over them adopts.  The facade drops the set with the point (a new molecular basis or geometry).
class GPW_PointBlocks
{
public:
    using Block=std::variant<std::shared_ptr<Orbital_1E_IBS<double>>, std::shared_ptr<Orbital_1E_IBS<dcmplx>>>;
    //! What a builder hands back: the block, and how to read its KB build count (the census).
    struct Built { Block block; std::function<size_t()> kbBuilds; };
    GPW_PointBlocks() = default;
    GPW_PointBlocks(const GPW_PointBlocks&)            = delete;
    GPW_PointBlocks& operator=(const GPW_PointBlocks&) = delete;
    //! The cache every block of this point is built with.
    const std::shared_ptr<BasisCache>& Cache() const [[clang::lifetimebound]] {return itsCache;}
    //! The block with content key \a key, made by \a make on the first ask.  Thread-safe (the build runs under the set's lock).
    Block Get(const std::string& key, const std::function<Built()>& make);
    size_t Builds() const {return itsBuilds.load();}   //!< blocks built (one per distinct content), for the census gate and the report
    size_t Asks  () const {return itsAsks.load();}     //!< every Get, hits included
    size_t KBBuilds() const;                           //!< KB channel sets built over every block
private:
    std::shared_ptr<BasisCache> itsCache=std::make_shared<BasisCache>();
    mutable std::mutex itsMutex;
    std::map<std::string, Built> itsBlocks;   //!< keyed by content (\c GPW_BasisSet's block key), never by an address
    std::atomic<size_t> itsBuilds{0}, itsAsks{0};
};

//! \brief Which 3D-periodic basis to build.  PW = plane waves (lineage A); APW/LAPW (lineage B) follow.
enum class Type { PW };

//! \brief Build a 3D-periodic basis set for \a lat at energy cutoff \a Ecut.  Returns an abstract
//! tBasisSet<dcmplx> on the heap (caller owns), so callers must use the polymorphic interface.
//! \note The pseudopotential model is NOT configured here: it lives on the Vpseudo Hamiltonian term
//!   (the pseudo-wall), which calls the basis's MakeSpeciesFieldMatrix/MakeProjectorMatrix assembly.
//! \note Single-k for now: the returned basis holds ONE Bloch block at \f$\Gamma\f$.  Phase 2
//!   generalises this to the full BZ k-list (intended to be the only k-loop in the framework).
//! \param type  which basis family (plane waves).
//! \param lat   the lattice: its cell and its k-mesh.
//! \param Ecut  the plane-wave cutoff (Ha).
//! \param siteSpins a MAGNETIC decoration (+1/-1/0 per site) to IMPOSE as a Shubnikov group on the Γ block, by the
//!   (D↑, D↓) pair projection (\c Symmetry::ProjectSpinPair over the block's representation, OpenWork §2 PW-5); {} = a free run.  Γ-only.
//! \param rasterGrids the point's r-grid registry (GridOwnershipDesign S3b), DEMANDED (null throws): the set's density and Vxc fits take
//!   the r-grid object on their rasters from it, so a run's fits on one ball share one.  A caller that is its own point makes one.
Complex_BS* Factory(Type type, const ::qchem::Lattice_3D& lat, double Ecut, std::shared_ptr<qcMesh::RasterGridRegistry> rasterGrids,
                    const std::vector<int>& siteSpins={});

//! \brief Build a GPW basis (periodic Gaussians on the lattice) over \a lat from a molecular Gaussian basis
//! \a mol built on the cell's atoms, at density-collocation cutoff \a densityEcut.
//! Returns an abstract tBasisSet<dcmplx> (caller owns).  Unlike the PW \c Factory this needs a Gaussian
//! orbital basis (GPW = Gaussian orbitals); the pseudopotential still lives on the Hamiltonian term, which
//! reaches GPW's real-space \c Integrals_Pseudo<dcmplx> assembly -- so the same \c Ham_PW_DFT drives it.
//! THERE IS NO CUT IN r SPACE -- Gibbs ringing is like a wrecking ball (doc/Pins.md pin 1): every lattice sum is an eps-converged series enumerated inside the
//! molecular seam -- no radius parameter exists on this surface.
//! \param lat     the lattice: its cell and its k-mesh.
//! \param mol     the molecular Gaussian basis, built on the cell's atoms.
//! \param meshMaker  builds the cell's atom-centred meshes; demanded, never null.
//! \param kShift  fractional Monkhorst-Pack offset of the k-mesh (\f$0\f$ = Γ-centred; \f$½\f$ = the classic MP
//!                offset, i.e. CP2K's default for even grids -- \f$k=\pm¼\f$ at \f$N=2\f$).
//! \param densityEcut  \f$<0\f$ = AUTOMATIC density grid \a cutoffFactor\f$\cdot\alpha_{\max}\f$ (recommended);
//!        \f$=0\f$ = 1E-only; \f$>0\f$ = explicit Hartree cutoff (\c cerr warning if under-resolved).
//! \param images  the lattice-image MODE (\c Gaussian::CellImages::Periodic default; \c HomeCellOnly = the box gates).
//! \param cutoffFactor  \f$C\ge4\f$ in the density-grid floor \f$C\cdot\alpha_{\max}\f$ (default 4).
Complex_BS* GPWFactory(const ::qchem::Lattice_3D& lat, std::shared_ptr<const Real_BS> mol,
                       std::shared_ptr<const qcMesh::MeshMaker> meshMaker, double densityEcut, rvec3_t kShift={0,0,0},
                       Gaussian::CellImages images=Gaussian::CellImages::Periodic, double cutoffFactor=2.0);

//! \brief The GPW factory knobs as ONE readable struct (doc/GPWPlan1.md item 1) -- designated
//! initializers make test recipes self-documenting: GPWFactory(lat, mol, {.densityEcut=40.0}).
//! STANDARD (the one users touch): \c densityEcut.  ADVANCED (sensible defaults, rarely changed):
//! everything else -- the expert-system goal is that the guards make hand-tuning unnecessary.
struct GPWParams
{
    // --- Standard ---
    double       densityEcut = -1.0;    //!< <0 AUTO floor cutoffFactor*alpha_max (recommended); =0 1E-only; >0 explicit Ha
    // --- Advanced ---
    double       cutoffFactor= 2.0;     //!< C in the auto floor C*alpha_max (2 = the density's own product exponent)
    Gaussian::CellImages   images = Gaussian::CellImages::Periodic;     //!< lattice-image MODE (HomeCellOnly = the finite-box gates)
    rvec3_t      kShift = rvec3_t(0,0,0);           //!< fractional MP offset of the k-mesh (0 = Gamma-centred)
    double       ladderFactor = 4.0;                //!< REL_CUTOFF multigrid PROGRESSION factor (CP2K's, default 3;
                                                    //!< ours 4): the per-step Ecut ratio of the coarse-level ladder.
                                                    //!< The DEPTH is automatic (~log_f(alpha_max/alpha_min) levels,
                                                    //!< cell-capped) -- this only tunes the GRADATION.  Smaller =
                                                    //!< more, finer-spaced levels (rarely needed; the auto ladder
                                                    //!< already routes each diffuse pair to a matched coarse grid).
    bool         imposeSymmetry = false;            //!< Impose the detected space group on the whole run (renamed
                                                    //!< from reduceBZ 2026-08-02 -- it does far more than fold k):
                                                    //!< the MP k-mesh folds to its irreducible wedge, the density
                                                    //!< is star-averaged every iteration (G-space glide phase +
                                                    //!< raster/Becke orbit mean), the {G} structure-factor sweeps
                                                    //!< evaluate star representatives only (T1), and the Becke XC
                                                    //!< quadrature becomes the site-adapted op-INVARIANT mesh
                                                    //!< (~2x points, §6a W2).  DEFAULT off (full mesh, free run).
                                                    //!< The switch that asserts the symmetry
                                                    //!< (doc/SymmetryUpgradePlan.md): true = the caller ASSERTS
                                                    //!< imposition of the full detected group (release-check audits
                                                    //!< SSB); false = a FREE run (nothing imposed; the detected group
                                                    //!< still feeds the order-parameter diagnostic).
    PlaneWave::RasterFields rasterFields = PlaneWave::RasterFields::HartreeXC;  //!< field-sharpness ROUTING: which terms the raster serves.
                                                    //!< HartreeOnly (pair with the Becke XC route ONLY) drops the
                                                    //!< 2/3*alpha_max XC floor so diffuse density pairs route to
                                                    //!< coarse ladder levels -- the honest diffuse-basis speedup.
    //! \brief The COLLINEAR magnetic decoration (Shubnikov S3, doc/SymmetryUpgradePlan.md §7 step 7):
    //! one label per atom in cell order (+1/-1 = the site's majority-channel sign, 0 = non-magnetic),
    //! assembled by \c ChargeDensity::MagneticDecoration so it follows the SEED's own species
    //! resolution.  When \c imposeSymmetry is set AND this carries a genuine staggering, the factory
    //! imposes the SHUBNIKOV group of the decoration instead of the grey group -- the grey star-average
    //! maps \f$+m\f$ sites onto \f$-m\f$ sites and would erase the magnetic order it is supposed to
    //! protect.  Empty (the default) = the historical grey imposition.
    std::vector<int> siteSpins = {};
    //! A STATED SUBGROUP's linear parts W (ImpositionOptions::subgroupW): the imposed group keeps only those of the detected ops.  Empty = all.
    std::vector<Matrix3D<double>> subgroupW = {};
    std::string      subgroupName = {};             //!< its name, for the report
    //! \brief FREE run only: build the XC mesh INVARIANT under the group detected at THIS geometry (KAxisPlan ruling 1:
    //! symmetric numerics for a free run).  \c false = the plain atom-centred mesh, whatever the geometry's group.
    //! A POTENTIAL ENERGY SURFACE needs \c false (\c qchem::SolidSession): the detected group is re-decided at every
    //! geometry, so the mesh would SWITCH as atoms move -- measured on the NaF Γ path (F along x, Becke(20,2,24)): 48 ops
    //! and 16752 points on the site, 8 ops and 17536 points off it, a 2.5e-5 Ha step at δ = 0 and a 9.4e-5 Ha/bohr odd
    //! term the mirror through F forbids (the lowered group's site-adapted angular set is not mirror-symmetric).  The
    //! plain mesh is the one choice no path can invalidate: it moves with the atoms, the same at every point.
    bool freeMeshInvariant = true;
    //! \brief The GPW evaluator's numerical tolerances (local-PP G-ball eps, the local-PP kappa, the HartreeOnly floor
    //! fraction, an explicit multigrid cutoff list): typed, injected into every block's evaluator at construction
    //! (D-ENV step 5).  Defaults = today's behaviour; the environment is only an override layer applied by the facade.
    Gaussian::GPWTolerances tol = {};
    //! REALNESS, the term half (doc/RealComplexPlan.md Step 3c-3): the composition root's assertion
    //! that EVERY Hamiltonian term of the run preserves a real basis block (no SOC, no vector
    //! potential).  With it set, each TRIM block (\c irrep.IsReal(), exact integer arithmetic) is
    //! BUILT REAL -- \c Gaussian::tGPW_IBS<double>: real S/T/V/KB and real quadrature GEMMs inside the
    //! complex-faced set.  The basis cannot compute this itself (it would be a basis→Hamiltonian
    //! dependency cycle), so the root that constructs both threads the fact in.  Default FALSE: a bare
    //! factory caller keeps the historical all-complex build; the facades pass the computed fact.
    bool hamPreservesReal = false;
    //! \brief The run's symmetry IMPOSITION, resolved by the caller (\c ResolveImposition; the facade resolves one per geometry
    //! point, V-BS-SYMMETRY).  Unset (the default): the factory resolves it from \c imposeSymmetry / \c siteSpins /
    //! \c freeMeshInvariant / \c kShift with the same builder.  Set: used as is -- and it must have been resolved from those same
    //! fields (\c CrystalImposition::options), or the factory throws rather than pick one of two statements of the policy.
    std::shared_ptr<const CrystalImposition> imposition = {};
    //! \brief The point's raster ladder (V-BS-RASTER), built by the caller with \c MakeRasterLadder from these same params (the facade
    //! builds one per geometry point and holds it).  Unset (the default): the factory builds one with the same builder.  Set: shared by
    //! every block -- and it must have been built from this struct's densityEcut / cutoffFactor / ladderFactor / rasterFields / tol,
    //! or the factory throws.
    std::shared_ptr<const Gaussian::GpwRasterLadder> ladder = {};
    //! \brief The run's COLLOCATION screener, built by the setup from its \c RunPolicy (\c MakeLatticeScreener: D-aware
    //! \f$\varepsilon/|c_{ij}|\f$, or CP2K's flat geometry-only \f$\varepsilon\f$, a declared CP2K deviation) and shared by every Bloch block
    //! (OOD-SOLID V-SCREENER-ON-BASIS, lane B 2026-12-03: the evaluator used to build it from a bool).  Unset (a bare factory call, the
    //! unit tests): the qchem default, D-aware at \c tol.densityEps.  Set: its floor must be \c tol.densityEps, or the blocks throw.
    std::shared_ptr<const Gaussian::LatticeScreener> screener = {};
    //! \brief The run policy's stream fold, handed in by the facade from its setup's \c RunPolicy (D-MUTABLE-STATICS-RUNPOLICY group B):
    //! arm the T3.2 orbit fold of an imposed Γ-only run.  Default = the qchem default; a declared CP2K deviation.
    bool streamFold   = true;
    //! \brief AN EXPLICIT k-LIST in place of the lattice's mesh (a band path; lane G 2026-12-11): every point is \f$k=ik/N\f$ on the ONE
    //! integer grid \c kListMesh (the caller puts the list over a common denominator, so the Bloch labels stay exact integers: distinct
    //! points, distinct irreps, an exact TRIM test), its block weight the uniform \f$1/N_\mathrm{mesh}\f$ (star 1), NEVER folded to a
    //! wedge, and \c kShift NOT applied (the list states k itself).  Such a basis carries no BZ sum: it is for a fixed-density band
    //! pass, never an SCF.  Empty (the default): the lattice's Monkhorst-Pack mesh, as before.  Each label must lie in [-N, N].
    std::vector<ivec3_t> kList = {};
    ivec3_t              kListMesh = ivec3_t(1,1,1);   //!< the grid \c kList is labelled on
    //! \brief The set whose density this one's fits will project, when it is not this one: the run's, for a band path (its Fock matrix is on the
    //! path's blocks, its density on the run's).  Its blocks join the tables of this set's 3-index integrals (\c BasisSet_DFT).  Not owned: it must
    //! outlive this set.  No label of the two sets may name different blocks, or those integrals throw.  Null (the default): the density is on
    //! this set's own blocks.
    const Complex_BS* densityBasis = nullptr;
    //! \brief THE POINT'S BLOCKS (GridOwnershipDesign S4c step 4; was the point's orbital cores, S4b): every block of this basis is taken
    //! from here, so every basis over the same functions at this point -- a raised round, the raster pilot's references, the band path -- is a
    //! view over shared blocks (their S, T, nuclear, local-PP short and KB tables, and every block-keyed cache) instead of building its own.
    //! Keyed by content (\c GPW_PointBlocks), so a basis over a remade molecular basis, moved atoms or other pair-loop tolerances gets blocks
    //! of its own.  Unset (the default): the basis builds its own blocks.
    std::shared_ptr<GPW_PointBlocks> blocks = {};
    std::shared_ptr<Gaussian::LocalPPLongStore> longStore = {};
    //! The point's r-grid registry (GridOwnershipDesign S3b): the ladder's levels take their r-grid objects from it, so the references a
    //! raster pilot builds at this point share every raster they have in common.  REQUIRED whenever the factory builds a ladder with a density tier (no
    //! \c ladder handed in): null is refused, never replaced by a private one.  A caller that is its own point makes one.
    std::shared_ptr<qcMesh::RasterGridRegistry> rasterGrids = {};
};
//! The struct-parameter factory (preferred surface; the positional overload above forwards here).
//! \a meshMaker: the maker over \a lat's cell (the point's \c StructureMeshMaker<UnitCell>, V-MESH-FACTORY §4.4), shared by every k-block
//! like \a mol and the ladder; each block's PP fallback quadrature is built by it.  DEMANDED, never null.
Complex_BS* GPWFactory(const ::qchem::Lattice_3D& lat, std::shared_ptr<const Real_BS> mol,
                       std::shared_ptr<const qcMesh::MeshMaker> meshMaker, const GPWParams& p = {});

//! \brief THE ONE BUILDER of a GPW point's raster ladder (V-BS-RASTER): the density grid and its multigrid levels from the k-independent
//! inputs -- the cell, \a mol's exponent range (its one orbital block, as the evaluator reads it), \a p's densityEcut / cutoffFactor
//! / ladderFactor / rasterFields / tol, and the local PP's sharpness \a ppSharpness (\c Gaussian::LocalPPSharpness; 0 = none known).
//! STEP 1 states the PP's demand as that one number; step 2 replaces it with the PP set's own resolution answer, combined with the
//! basis's \c MakeResolution.  The facade calls it per geometry point and holds the result; \c GPWFactory calls it (with no PP) when
//! the caller handed no ladder in.  Throws if \a mol has no Gaussian orbital block (nothing to size a raster from).
std::shared_ptr<const Gaussian::GpwRasterLadder> MakeRasterLadder(const ::qchem::Lattice_3D& lat, std::shared_ptr<const Real_BS> mol,
                                                                  const GPWParams& p = {}, double ppSharpness = 0.0);
//! \brief The SIZES \c MakeRasterLadder would build from the same params (\c Gaussian::PredictRasterLadderSizes), building no level:
//! what the facade's resource policy admits before the ladder's G spheres are paid for (lane B 2026-12-01).
Gaussian::RasterLadderSizes PredictRasterLadderSizes(const ::qchem::Lattice_3D& lat, std::shared_ptr<const Real_BS> mol, const GPWParams& p);

//! \brief The GPW `grids` facts of one geometry point, written CURSOR-RELATIVE into the caller's open scope (the facade opens "grids"):
//! the \a ladder's own (its levels, settings and audit rows, the {G}-star column under \a imp's density ops) and then \a mol's
//! lattice-sum economy.  Each piece is asked of its owner -- no basis block is consulted.  Call it AFTER the conditioning pre-flight,
//! so a singular basis aborts first.  No-op if a run is not open.  \a cell is the point's cell, which the lattice sums are reported over
//! (it rode in the imposition until V-MESH-FACTORY step 4: an imposition supplies ops, never geometry).
void EmitGpwGrids(const Gaussian::GpwRasterLadder& ladder, const Real_BS& mol, const CrystalImposition& imp, const UnitCell& cell);

//! \brief THE VET-STAGE TRIM (doc/Pins.md pin 22): the cell basis with its near-dependent diffuse LMultiplets
//! removed ONCE, per element, BEFORE anything downstream is built -- so that the ortho step at \a orthoTol has
//! nothing left to drop in ANY k-block.
//!
//! THE LOOP.  Build the Bloch blocks of \a make(trim) on \a lat's FULL k-mesh (analytic overlaps only -- no
//! grids); ask every block which AOs a pivoted Cholesky at \a orthoTol would drop; map each to its LMultiplet
//! (\c AoLMultipletSource: centre -> element, rep -> l); trim the MOST DIFFUSE LMultiplet of the implicated (element, l)
//! -- the conventional choice, and deterministic, unlike which member of a near-dependent pair a greedy pivot
//! happens to discard -- and repeat until no block drops anything.  One LMultiplet per pass, because removing
//! the most diffuse LMultiplet usually cures the rest of the near-dependence it was part of.
//! \param make   builds the cell basis read WITHOUT the given LMultiplets (\c Gaussian::Factory's \c trim).
//! \param p      the GPW knobs of the run (images, kShift); imposition is ignored -- the vet always sees
//!               the full mesh, because the rank decision is a property of the BASIS, not of a fold.
//! THROWS on a CARTESIAN LMultiplet with l >= 2 in the implicated set: its l-2 contaminants (s inside d) make
//! "the most diffuse LMultiplet of that l" the wrong cut (pin 22 (a)); spherical bases only, for now.
//! Reports its decision as a BASIS (element, l, exponents), never as AO indices (pin 17 / pin 22).
struct VetTrimResult
{
    std::shared_ptr<const Real_BS> mol;    //!< the trimmed cell basis (== make(trim))
    Gaussian::LMultipletTrim                      trim;   //!< what was removed; empty when nothing was
};
//! \a meshMaker: the maker over \a lat's cell, which every GPW basis the vet builds demands (V-MESH-FACTORY §4.4); the vet's analytic
//! overlaps build no mesh.
VetTrimResult VetStageTrim(const ::qchem::Lattice_3D& lat, std::shared_ptr<const qcMesh::MeshMaker> meshMaker,
                           const std::function<std::shared_ptr<const Real_BS>(const Gaussian::LMultipletTrim&)>& make,
                           const GPWParams& p, double orthoTol);

//! \brief THE CONTRACTION WHAT-IF (the user 2026-11-11, the GUI's basis-conditioning table): which CONTRACTION to switch off, judged by what
//! switching it off DOES.  Built once from the UNTRIMMED cell basis: the analytic overlap S of every Bloch block on \a lat's FULL
//! k-mesh (no fold, no grids -- exactly as \c VetStageTrim sees it, in each block's NATIVE scalar) and, per block, the AO indices of
//! every Contraction.  A Contraction is a basis fact (element, l, its number in the file; pin 22), so it is switched off at EVERY site of its element and every
//! k, never one AO.  Switching Contractions off is deleting their rows and columns of S -- the overlap of the trimmed basis -- so a question
//! is a handful of factorizations, never a rebuild.  ONE METRIC with the vet stage: lambda_min and cond from S's spectrum, and HEALTHY
//! = no k-block drops an AO under \c PivotedCholeskyDrops at the floor (the vet stage's own stopping test at its orthoTol).
class ContractionConditioning
{
public:
    //! \a number: \c TrimmedLMultiplet::number.  \a nAO: its functions in ONE k-block (every site of Z).
    struct Contraction { int Z; int l; rvec_t exponents; size_t nAO; size_t number; };
    struct Block { std::string k; size_t nFunctions; double lambdaMin, cond; size_t aoDrops; };
    //! The conditioning of the basis with only the \a kept Contractions, and per Contraction what TOGGLING it alone would do.
    struct Answer
    {
        std::vector<Block> blocks;                 //!< per k of the full mesh
        double             lambdaMin=0, cond=0;    //!< worst over k
        std::string        worstK;                 //!< where lambdaMin is
        size_t             aoDrops=0;              //!< PivotedCholeskyDrops at the floor, summed over k: 0 = healthy
        size_t             nFunctions=0;           //!< per k-block, the kept Contractions' functions
        //! Per Contraction, with this ONE toggled (a kept one removed, a removed one restored): lambda_min and cond (worst over k),
        //! and the AO drops at the floor (summed over k).
        std::vector<double> lambdaMinToggled, condToggled;
        std::vector<size_t> aoDropsToggled;
        //! Per Contraction: its share of the near-null space at the worst k -- the sum over its AOs of |v|^2 over the eigenvectors under
        //! the floor (the lowest one when none is), divided by their number: a fraction in [0,1] summing to 1 over the kept Contractions.
        std::vector<double> participation;
        bool Healthy() const {return aoDrops==0;}
    };
    //! Measure the \a untrimmed molecular basis on \a lat, with the grid and tolerance choices of \a p; \a meshMaker as \c VetStageTrim's.
    ContractionConditioning(const ::qchem::Lattice_3D& lat, std::shared_ptr<const qcMesh::MeshMaker> meshMaker,
                      std::shared_ptr<const Real_BS> untrimmed, const GPWParams& p);
    const std::vector<Contraction>& Contractions() const [[clang::lifetimebound]] {return itsContractions;}
    //! \a kept: one flag per \c Contractions() entry.  \a floor: the pivot floor (an orthoTol) and the near-null eigenvalue bound.
    //! WRITES ITS RECORD one level in (the caller opens the scope): the verdict, a \c blocks row per k, a \c shells row per Contraction.
    Answer Analyze(const std::vector<bool>& kept, double floor) const;
    //! The conditioning over the whole k-mesh and nothing else (no toggles, no record): what one set of \a kept Contractions does.
    struct Conditioning { double lambdaMin=0; std::string worstK; size_t aoDrops=0; };
    Conditioning Worst(const std::vector<bool>& kept, double floor) const;
    //! The \c Contractions() flags a stated \a trim leaves on.
    std::vector<bool> KeptBy(const Gaussian::LMultipletTrim& trim) const;
private:
    struct Spectrum { double lambdaMin, cond; size_t aoDrops, nFunctions; };
    Spectrum Measure(size_t block, const std::vector<bool>& kept, double floor) const;
    std::vector<Contraction>                                         itsContractions;
    std::vector<std::string>                                   itsK;      //!< per block
    std::vector<std::variant<hmat_t<double>,hmat_t<dcmplx>>>   itsS;      //!< per block, its native scalar (real at a real k)
    std::vector<std::vector<std::vector<size_t>>>              itsAOs;    //!< [block][contraction] -> AO indices
};

} //namespace

// The concrete containers PW_BasisSet / GPW_BasisSet live in Imp/BasisSet.C (V-RUNOPTIONS-BLAST): callers hold Factory/GPWFactory's
// abstract Complex_BS, and the interface no longer imports BasisSetImp (nor, through it, BasisCache).
