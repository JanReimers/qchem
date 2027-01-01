// File: Calculation/Deck.C  The INPUT DECK: a run as one serialized, versioned JSON value (D-ENV step 6;
//! \file Calculation/Deck.C
//! \brief The INPUT DECK: a run as one serialized, versioned JSON value (D-ENV step 6; doc/Records/EnvKnobInventory.md §9).
//! \ingroup qchem
// doc/Records/EnvKnobInventory.md §9).
//
// THE RULES (user, 2026-10-03):
//   * The deck is the ONLY way to set a tier-1/2 value.  The environment is not a second path.
//   * The file the user wrote is never the record of what ran.  Every run writes a numbered REVISION
//     `<name>.r<NNN>.json`: the deck + every `--set` + every default filled in + a header + a provenance block.
//     Re-running that file reproduces the run; re-running it with one `--set` is the intentional change.
//   * A key beginning with `_` (`_doc`, `_comment`) is a COMMENT and is ignored -- the convention of materials.json; a record does not keep it.
//   * A reader REJECTS an unknown key (a typo in a deck must not silently run the default), and a missing key keeps
//     the field's default (so an old deck keeps working when a field is added).  Units are the library's: atomic
//     units where it matters are in the key name: energies a person quotes are eV (`U_eV`, converted at the boundary -- RAM is atomic units).
//
// This unit is the DATA LAYER: the typed option structs <-> JSON, the dotted-path `--set`, the revision claim.
export module qchem.Deck;
import std.compat;
import qchem.Json;   // nlohmann::json, from its ONE owner (Common/Json.C)

import qchem.SolidCalculation;     // RunOptions
import qchem.FaceMissing;          // RequireFace: PrepareAs's one checked cast
import qchem.SolidSetup;           // SolidSetup: what Setup resolves
export import qchem.Calculation;   // Calculation: what \c Prepare builds, whatever the structure
export import qchem.StateView;     // View's answer: a deck run's saved state, drawn
import qchem.SCFParams;            // SCFParams
import qchem.SCFRecipe;            // SCFRecipe (a stage's `scf.recipe`)
import qchem.Mesh;                 // MeshParams
import qchem.RunPolicy;            // RunPolicySpec
import qchem.Types;                // ivec3_t
import qchem.Parallel;             // ThreadCounts (the run's threads key)
export import qchem.RunControl;    // RunControl: the commands a front end hands Run
import qchem.SCFAccelerator.Factory;   // SCFAccelerators::Type (a stage names its accelerator)
import qchem.Materials;            // Material (the structure section's name resolves to one)
import qchem.BasisSet.Gaussian.Lattice.GPWTolerances;
import qchem.BasisSet.Lattice.BasisSet;   // ContractionConditioning (BasisContractions)
import qchem.BasisSet.Gaussian.Point.Factory;   // BasisSet::Gaussian::Angular (basis.angular)

export namespace qchem::deck
{
using json = nlohmann::json;

//! The schema version written into every deck.  Bumped when a key is RENAMED or its meaning changes (adding a key does not).
//! 2 (V-FACADE-PARITY P0, 2026-11-17): the structure-neutral options at the top, the periodic
//! ones under `solid`.  Schema 1 is still READ, through ONE translator (each key's meaning follows its place; see \c FromJson(RunSpec)).
inline constexpr int kSchemaVersion = 2;

//! \name Typed option structs <-> JSON.  \c To* writes EVERY field (a resolved deck is complete); \c From* overwrites only
//! the keys present and THROWS \c std::runtime_error on a key it does not know, naming the object path and the legal keys.
//!@{
json ToJson(const BasisSet::Gaussian::GPWTolerances&);   void FromJson(const json&, BasisSet::Gaussian::GPWTolerances&);
json ToJson(const SCFParams&);                           void FromJson(const json&, SCFParams&);
//! The solid accelerator chain's knobs (\c AcceleratorParams: diis, gdm, ladder).  \c ladderStartOnGDM is NOT a key: the facade
//! decides it per stage (a restored kT = 0 stage starts on the GDM rung, \c SolidCalculation::Restart).
json ToJson(const SCFAccelerators::AcceleratorParams&);   void FromJson(const json&, SCFAccelerators::AcceleratorParams&);
//! The accelerator BLOCK: only the stated knobs (the rest are the kind's defaults, filled by its setup).
void FromJson(const json&, AcceleratorOptions&);
json ToJson(const qcMesh::MeshParams&);                  void FromJson(const json&, qcMesh::MeshParams&);
//! The solid options.  NOT serialized (not choices): \c Hubbard manifold \c siteOps / \c greyOps
//! (derived by the facade from the structure).  A manifold's U is \c U_eV (and \c Uirrep_eV, \c alpha_eV): eV in the file, converted to Hartree on read; the writer picks the eV value that converts back to the SAME double.
json ToJson(const RunPolicySpec&);                       void FromJson(const json&, RunPolicySpec&);
json ToJson(const RunOptions&);                    void FromJson(const json&, RunOptions&);
//!@}

//! \brief One run, as the deck states it.  The STRUCTURE is just a NAME (user, 2026-10-03): the key into `materials.json` (a
//! crystal or box -> a solid run) or `molecules.json` (a molecule -> a molecular run, not yet supported by the deck).  Everything
//! the structure files own -- lattice, atoms, spin decoration, the pseudopotential vocabulary -- is resolved FROM the name, never
//! restated in the deck.  OR (2026-10-31, the GUI's door: a cell the user built has no registry name) `structure` is an OBJECT,
//! the entry itself -- one \c materials.json entry (`lattice` as Bravais parameters or `vectors_bohr`, `atoms`; optional `name`,
//! `pp`), built by the data file's own parser, so an inline copy of a named entry IS that material.  One key, so a deck cannot
//! state both.
//! \c Nelec / \c species left at their defaults (0 / empty) are DERIVED from the material; stated, they are honoured
//! (a charged cell, a different pseudopotential valence) -- and the resolved deck always records the values actually used.
struct RunSpec
{
    //! The basis the GPW basis is built over: WHICH data file (a file stem, any case, e.g. "VALENCE_LOWQ_VA"), and whether
    //! it is wrapped in the spherical lattice view (contaminant-free d/f).
    struct Basis
    {
        //! One Contraction removed from the basis at every site of its element (pin 22): the element, the angular momentum dropped, and EITHER
        //! its (single) exponent \a alpha, or its number \a contraction among those of l in the file, counted from 1 (user ruling 2026-12-27: the
        //! Contractions of a MOLOPT element share their exponents, so only the number tells them apart).  0 = the other names it.
        struct Trim { int Z=0; int l=0; double alpha=0.0; int contraction=0; };
        //! The basis NAME: a file stem in the shipped BasisSetData directory, any case (D-BASIS-REGISTRY: every .bsd there is
        //! usable by name, registered or not; a name that is not there THROWS when the deck is read, listing the names).
        std::string data = "VALENCE_LOWQ_SR";
        //! OVERRIDE: a path to a .bsd file used INSTEAD of the file \c data names (\c data is then only a label).  Empty = use \c data.
        //! Lets a new basis be tried from the command line (`--set basis.file=/path/x.bsd`) with no registry entry or rebuild.
        std::string file;
        //! A basis carried INLINE: the BasisSetData-layout text, one line per entry, its preamble the attribution (the Basis Set
        //! Exchange name + version, the references, the download date).  User ruling 2026-11-10: a deck that uses a non-shipped basis
        //! INLINES it -- only the elements the deck uses -- so it never depends on a per-user file (~/.solid2/bases) to run.  \c Resolve
        //! turns a non-shipped \c file into this; a run builds from the text (written once to a content-addressed cache file, so its
        //! checksum is the text's).  Exclusive with \c file.
        std::vector<std::string> inlineBsd;
        //! "angular": "cartesian" (default) | "spherical" -- the ONE angular option both setups share (user, 2026-11-12).  The
        //! old bool "spherical" is read as its earlier spelling, so a record written before 2026-11-12 still runs.
        BasisSet::Gaussian::Angular angular=BasisSet::Gaussian::Angular::Cartesian;
        std::vector<Trim> trim;     //!< a STATED trim (built once, no vet loop)
        bool autoTrim=false;        //!< the vet-stage trim at \c orthoTol: near-dependent diffuse LMultiplets removed ONCE on the full k-mesh (exclusive with \c trim)
        //! The orbital basis FAMILY ("gaussian" | "planeWave", OpenWork §2 PW-1); copied into \c solid at run time.  A plane-wave run still
        //! builds the Gaussian \c data basis (the facade takes one; nothing in a plane-wave run reads it).
        RunOptions::Solid::OrbitalBasis family = RunOptions::Solid::OrbitalBasis::GPW;
        double ecut=0.0;            //!< Ha, the plane-wave orbital cutoff (QE's ecutwfc / 2); planeWave only
    };
    //! Saved states (CK-1).  \c save: empty = never, "auto" = `<outDir>/states/<stem>.h5` after every stage, else a path.  \c restartFrom: a REVISION
    //! STEM (`MnO_AFM2.r003` -> `<outDir>/states/MnO_AFM2.r003.h5`, and that revision becomes this run's \c parent) or a path; runs the schedule's FINAL
    //! stage only (a restart is one stage -- the earlier stages exist to deliver the density the file already holds).
    struct State { std::string save, restartFrom; };
    //! One stage of an annealed recipe: its SCF parameters and its accelerator (\c SCFStage, by name).
    //! \c recipe = the stage's material regime (deck key `scf.recipe`, qchem.SCFRecipe; Auto when absent, so every older deck reads as before).
    struct Stage { SCFParams scf; SCFAccelerators::Type accelerator = SCFAccelerators::Type::Auto; SCFRecipe recipe = SCFRecipe::Auto; };

    //! One post-convergence action, run IN ORDER on the converged calculation (the deck's `postSCF` list; each is `{"name":{params}}`).  Each reports
    //! itself to the console; its result summary goes in the revision record under `results`.  Prerequisites are checked by \c Resolve BEFORE the SCF starts.
    struct PostAction
    {
        enum class Kind { EstimateHubbardU, HubbardLoop, IndependentResponse, HubbardLinearResponse, HubbardFiniteDifference, GridAudit, EggBox, MeshAudit, Displace, Gradient, Relax, CoulombAudit };
        Kind                kind = Kind::EstimateHubbardU;
        size_t              maxOuter = 20;        //!< hubbardLoop: outer steps allowed
        double              tolU_eV  = 1e-4;      //!< hubbardLoop: |dU| convergence per manifold (eV)
        //! hubbardLoop: the U estimator (`"ACBN0"` | `"linearResponse"`); linearResponse also reads nq / perturb / tol / maxIter / restart below
        SolidCalculation::HubbardLoop::Estimator estimator = SolidCalculation::HubbardLoop::Estimator::ACBN0;
        //! estimateHubbardU / an ACBN0 hubbardLoop: `"occupancy"`, ACBN0's renormalisation, `"matrix"` | `"perOrbital"` (the paper's eq 10a);
        //! unstated = the facade's default (SolidCalculation::kACBN0Occupancy)
        std::optional<Hamiltonian::ACBN0Occupancy> occupancy;
        ivec3_t             nq{1,1,1};            //!< independentResponse / hubbardLinearResponse: the q-mesh, `n` (cubic) or `[n1,n2,n3]` in the file (must divide the k-mesh; 1 = q = 0 of this cell)
        std::vector<size_t> perturb;              //!< hubbardLinearResponse / an LR hubbardLoop (empty = the manifolds carrying +U, else all) / hubbardFiniteDifference (empty = {0}): manifold indices
        double              tol      = 1e-8;      //!< hubbardLinearResponse / LR hubbardLoop: Krylov relative residual
        size_t              maxIter  = 200, restart = 40;   //!< hubbardLinearResponse / LR hubbardLoop: the GMRES budget and restart length
        double              alpha    = 0.0;       //!< hubbardFiniteDifference: the perturbation step, HARTREE in RAM (`alpha_eV` in the file)
        //! hubbardLinearResponse: `"manifold"` (default, hp.x) | `"slot"` (the +U term's U slots) | `"eigen"` (occupation
        //! eigen-orbitals inside each slot, QE orbital_resolved / Macke 2024) -- see Response::HubbardResolution
        Response::HubbardResolution resolve = Response::HubbardResolution::Manifold;
        bool        qStars = false;    //!< hubbardLinearResponse: one q per star of the ground state's group (KAxisPlan P3; audited)
        bool        littleGroupK = false; //!< hubbardLinearResponse: solve each (q, J) on its little group's k-blocks (KAxisPlan P5)
        //! gridAudit: how much FINER the reference rasters are than the run's, as an alias exponent margin x_ref - x_run (doc/GridEpsilonPlan.md
        //! §3; C2 step 3 -- the named BallOnly/AliasFree rasters are gone)
        double referenceMargin = SolidCalculation::kReferenceMargin;
        //! coulombAudit (a MOLECULE's, OOD deck row remainder (a), 2026-12-04): the reference Hartree route the run's J is measured against
        //! at the converged D (\c MoleculeCalculation::CoulombAudit).  Default the four-centre J, the accuracy oracle; an Auxiliary reference
        //! states its \c auxBasis (no policy runs in an audit).
        Hamiltonian::CoulombRoute coulombReference{.route=Hamiltonian::HartreeRoute::Exact};
        GeneratedFitOptions coulombReferenceFit;   //!< coulombAudit: a reference on a generated fit set (auxBasis "generated") states all three settings
        //! eggBox: the rigid translation (bohr) of every atom; the default is a GENERIC direction (no symmetry plane), 0.037 bohr -- the
        //! NaF F-site egg-box was measured at 0.03 (doc/GridEpsilonPlan.md §5 verdict 5)
        rvec3_t shift{0.03,0.02,0.01};
        //! meshAudit (old name xcMeshAudit, an alias): the REFERENCE Becke mesh (radial count, angular degree) the run's converged D is re-evaluated on, every other
        //! recipe field the run's own; Lebedev at degree 29-35, GaussLegendre otherwise (a family of its own above 35).  ΔE_xc at that FROZEN D is the
        //! XC mesh's quadrature error (a restart with NMaxIter 1 is NOT a frozen D: it rebuilds and re-diagonalises).  Default (80, 48):
        //! lane B's LiF calibration reference (doc/OpenWork.md §3, "A curvature needs an XC-MESH ladder").
        int xcRefNRadial = 80, xcRefAngularDegree = 48;
        //! displace: one geometry point -- the atoms \c atoms (indices in the structure's order; EMPTY = every atom, a rigid translation,
        //! i.e. the egg-box) moved by \c delta (bohr) from the deck's own positions.
        struct Move { std::vector<size_t> atoms; rvec3_t delta{0.0,0.0,0.0}; bool operator==(const Move&) const = default; };
        //! displace: the points, run IN ORDER through ONE \c SolidSession after its reference (the deck's positions), so the rasters are
        //! sized on max|dH_ij| (what a geometry consumes, pin 31) by the reference's pilot and FROZEN across the points -- a standalone
        //! Energy run per point sizes on |dE|/atom instead, and a two-point curvature from two of those can be ~40 % wrong (OpenWork F).
        std::vector<Move> points;
        //! gradient: one point's gradient at the CONVERGED run, no SCF re-run (lane A 2026-12-01; lane H's stationarity check, the TiO2
        //! "CP2KsCellIsStationary" twin as a deck): E, forces, (cell: true) the stress, and the gradient over the free coordinates of the
        //! group DETECTED at the deck's geometry (its Wyckoff parameters, plus its free strains when \c cell), with the off-group residual.
        //! Refused on a final stage gating neither [F,D] nor Δρ: a Hellmann-Feynman gradient needs a stationary density.
        bool cell = true;
        //! \name relax: a GEOMETRY RELAXATION from the converged run (lane A 2026-12-02; lane H's battery plan, items 2-6).  The converged run
        //! IS the first point (no second SCF of the deck's geometry), every later point carries the previous one's density and samples on
        //! the rasters the run's pilot settled.  \c cell (above) relaxes the cell's free strains too; \c positions the free Wyckoff
        //! parameters.  Must be the LAST action (the run moves into the geometry session).
        //!@{
        enum class RelaxGroup { Detected, None };
        enum class RelaxAlgorithm { Auto, BFGS_RFO, L_BFGS };
        bool                  positions = true;             //!< relax the free Wyckoff parameters (false: refused -- a cell-only map is not built yet)
        std::optional<double> eps;                          //!< the optimizer's thresholds from this eps (OptimizerOptions::FromEps); absent = the deck's accuracy.eps
        RelaxAlgorithm        algorithm = RelaxAlgorithm::Auto;   //!< the stepper; \c Auto is the optimizer's policy (BFGS-RFO up to 1000 parameters)
        size_t                maxSteps  = 50;               //!< the optimizer's budget of evaluations
        double                pressureGPa = 0.0;            //!< the target pressure; only 0 for now (refused otherwise: lane H, "not needed now")
        //! The group the geometry KEEPS: \c Detected (default) steps in the free coordinates of the group detected at the deck's geometry
        //! (an imposed run: its kept ops) -- R-3m LiCoO₂: a, c, z_O; \c None steps in all 3N coordinates (P1; refused on an imposed run).
        RelaxGroup            group = RelaxGroup::Detected;
        bool                  writeDeck = true;             //!< write `<revision>.relaxed.json` (the lowest-energy point so far, after every point)
        //! THE CARRIED CURVATURE (lane H item 6): the BFGS Hessian in the relax's map coordinates, row by row, as the relax WRITES it into its
        //! `<revision>.relaxed.json` -- so running that deck resumes with what BFGS learned, not the model Hessian.  Empty = the model.  A
        //! written value, not a user knob: a size that is not the map's is reported and the model used (policy RelaxCurvature).
        std::vector<std::vector<double>> hessian;
        double                trustRadius = 0.0;            //!< the BFGS trust radius beside it (0 = the stepper's initial); written with \c hessian
        //!@}
        bool operator==(const PostAction&) const = default;
    };

    std::string      structure;       //!< a name in materials.json or molecules.json (the file's `structure` as a STRING) ...
    //! ... OR the entry itself (the file's `structure` as an OBJECT; null = a name): keys `lattice`, `atoms`, and optionally
    //! `name`, `pp`, `comment`; `pp` absent = the run's \c pp.  The magnetic decoration and charge order stay in \c solid (siteSpins,
    //! siteCharges), as for a named structure.  Never both (\c Resolve throws).
    json             inlineStructure;
    //! The structure's name: \c structure, or the inline entry's `name` ("inline" when it has none) -- what the revisions and
    //! the run's output are called.
    std::string StructureName() const
    { return inlineStructure.is_null() ? structure : inlineStructure.value("name", std::string("inline")); }
    ivec3_t          kmesh{1,1,1};    //!< Monkhorst-Pack divisions of the Brillouin zone
    Basis            basis;
    State            state;
    RunOptions opts;            //!< the run's options (used when \c structure is a cell)
    //! The accelerator chain's knobs, for every stage (the stage names WHICH accelerator; these say how it is tuned).  Deck key
    //! `acceleratorOptions`: the stated knobs; an unstated one is the GPW production recipe's (\c AcceleratorParams), filled by the
    //! setup, and the record writes the resolved chain.
    AcceleratorOptions accel;
    //! The single-stage recipe is the options' (\c opts.scf, with \c opts.accelerator and \c opts.recipe: deck key `scf`, its `scf.recipe`;
    //! V-FACADE-PARITY P3 folded the spec's own copy into it, R10) ...
    std::vector<Stage> schedule;      //!< ... OR an annealed one; a deck gives one or the other (never both)
    std::vector<PostAction> postSCF;  //!< post-convergence actions, in order (empty = none)
    //! The run's thread counts (deck key `threads`: `{"openmp": N, "blas": M}`; OpenWork §2 "Per-run thread count", user 2026-11-12).  Not
    //! physics: a RESOURCE, so it never enters a state's fingerprint.  0 / absent = the process's own count (QCHEM_OPENMP_THREADS,
    //! QCHEM_BLAS_THREADS), today's behaviour.  \c Run holds the scope for the whole run; a caller of \c Prepare holds it per call.
    ThreadCounts threads;
    //! The stages the run executes: \c schedule, or the one stage (\c opts.scf, the run's \c accelerator).
    std::vector<Stage> Stages() const
    { return schedule.empty() ? std::vector<Stage>{{opts.scf,opts.accelerator,opts.recipe}} : schedule; }
};
//! \brief WHICH FACADE a deck drives, decided by its STRUCTURE alone (V-FACADE-PARITY P0c, 2026-11-17): a cell (a \c materials.json
//! name or an inline entry) runs a \c SolidCalculation, a \c molecules.json entry a \c MoleculeCalculation -- or, when it holds ONE
//! atom, an \c AtomCalculation (the radial atom: the exact route for a lone atom).  THROWS, listing every known name, on a miss.
//! Each kind reads its own keys: the shared ones at the top, `basis` into its home (the solid's GPW recipe, the molecule's
//! \c RunOptions::Molecule), the `atom` block the atom's; anything else a kind does not consume is refused (its options view, policy ForeignOption).
enum class RunKind { Solid, Molecule, Atom };
RunKind KindOf(const RunSpec&);
//! The resolved record: EVERY field, per kind -- the solid's options with its defaults, a molecule's or an atom's with ITS defaults
//! (model HF, all-electron, its XC mesh) and only the keys that kind consumes, so the record reloads to the same run.
json ToJson(const RunSpec&);
//! Strict like the other readers: \c structure (a name or an inline object) is required; an unknown top-level key (or any nested one) throws.
void FromJson(const json&, RunSpec&);
//! \brief Resolve \a spec against the structure files (or its inline entry): returns the Material (cell + atoms + species) and FILLS \c spec.opts.Nelec /
//! \c species when they were left to derive, so \c ToJson(spec) afterwards is the complete record.  THROWS (listing the known names)
//! on an unknown structure, and for a molecule or an atom (a CELL's resolve: \c Run, \c Vet, \c View and \c Prepare take every kind and
//! call it for a cell only; \c Setup and \c MakeBasisContractions are a cell's).  Also PRE-FLIGHT-VALIDATES the deck's `postSCF` against
//! the run (a response needs +U manifolds, a full k-mesh, the complex ansatz, a q-mesh dividing the k-mesh ...) so a deck that cannot work fails in
//! milliseconds, not after the SCF.
Materials::Material Resolve(RunSpec& spec);



//! \brief Apply `"a.b.c=value"` to \a deck: creates the intermediate objects; \c value is parsed as JSON (`1e-8`, `true`,
//! `[1,2]`, `"x"`) and, failing that, taken as a bare string (`tol.mode=fast`).  An array index is a number (`species.0.1=4`).
//! THROWS on a missing `=` or an empty path.  Type/key validity is checked later, by \c From* on the result.
void ApplySet(json& deck, std::string_view assignment);

//! \brief Atomically claim the next free revision `<dir>/<name>.r<NNN>.json` (exclusive create: parallel jobs cannot collide, a
//! number is never reused or overwritten) and return its path.  The file exists, empty, on return; \c WriteRevision fills it.
std::filesystem::path ClaimRevision(const std::filesystem::path& dir, const std::string& name);

//! \brief Provenance of a run: where its deck came from.  \c parent is the revision file the run started from (empty when it
//! started from a hand-written deck), \c commandLine the invocation, \c overrides the `--set` strings in the order applied.
struct Provenance
{
    std::filesystem::path inputDeck;                 //!< the deck as loaded (empty = none, all defaults)
    std::string           commandLine;
    std::string           restartedFrom;             //!< the revision whose saved state this run continues (set by Run from state.restartFrom)
    std::vector<std::string> overrides;
    std::string           policyResolved;            //!< the RESOLVED CP2K-deviation table (RunPolicy::Banner), for the record
    std::string           codeVersion;               //!< git hash (+"-dirty"), supplied by the caller
    std::vector<std::string> ignoredEnvironment;     //!< retired env variables found set (recorded, never honoured; from step 6a on)
    std::vector<std::string> activeEnvironment;      //!< INTERIM (until 6a retires the hooks): env overrides still HONOURED by the library, so the record is honest
    std::string           basisFile;                 //!< the Gaussian basis FILE the run read (set by Run): a name is not an identity...
    std::string           basisChecksum;             //!< ...so its contents' checksum goes in the record too (D-BASIS-REGISTRY)
};
//! Write \a resolved + header + provenance to \a path (a claimed revision).  Header: schema version, \c codeVersion, the input
//! deck's checksum.  The file is the COMPLETE record: loading it reproduces the run with no \c --set.
void WriteRevision(const std::filesystem::path& path, const json& resolved, const Provenance& prov);
//! THE RULE for a relative \c basis.file: a file beside the deck wins, then a path with a directory part found under the repo root
//! (e.g. \c BasisSetData/x.bsd); otherwise the name stays, and the basis reader looks in the shipped directory (a bare name).  An
//! absolute path, or no \c basis.file, is untouched.
void ResolveBasisFile(json& payload, const std::filesystem::path& deckDir);
//! Load a deck file (hand-written or a revision): strips the header/provenance, WARNS on stderr when its \c codeVersion differs
//! from \a currentCodeVersion, and returns the option payload, its \c basis.file resolved (\c ResolveBasisFile).  THROWS if the schema version is newer than \c kSchemaVersion,
//! and REFUSES an ABSOLUTE \c basis.file / \c state.save / \c state.restartFrom that points into the repo (or into any checkout's
//! \c BasisSetData/): such a deck runs on one machine only (OpenWork §3, the cloud cpx62 2026-11-28), so the refusal names the
//! portable spelling.
json LoadDeck(const std::filesystem::path& path, const std::string& currentCodeVersion);

//! \brief VET a deck without running it: resolve it (the postSCF pre-flight included), build the lattice, and build the basis (a stated trim applied; the
//! vet-stage trim loop is NOT run -- it is an SCF-adjacent cost), reporting what the run WOULD be.  THROWS on anything \c Run would refuse before its SCF (an
//! unknown structure, a basis file with no block for an element, a bad postSCF, a spherical view the span refuses ...).  Cheap: seconds, no SCF, no revision.
struct VetReport
{
    std::string              summary;   //!< one line: structure, atoms, Nelec, k-mesh, basis + functions, stages, manifolds, postSCF
    std::vector<std::string> notes;     //!< things that are not errors but a run would hit (a restartFrom state that does not exist yet)
};
VetReport Vet(RunSpec spec, const std::filesystem::path& outDir);

//! \brief THE CONTRACTION WHAT-IF of a deck's basis (the user 2026-11-11, the GUI's conditioning table): the deck's setup, resolved as
//! \c Prepare resolves it, and its UNTRIMMED basis as a \c ContractionConditioning (analytic S on the full k-mesh, no grids, no SCF).  THROWS
//! what \c Prepare would, and for a plane-wave deck.
struct BasisContractions
{
    std::shared_ptr<const SolidSetup>                      setup;
    std::unique_ptr<BasisSet::Lattice::ContractionConditioning> table;
    std::vector<bool> deckKept;       //!< the Contractions the deck's trim keeps: its stated basis.trim, or its autoTrim's frozen choice
    std::vector<bool> autoTrimKept;   //!< the REFERENCE: what the vet-stage trim keeps at \c floor (everything, when autoTrim refuses)
    std::string       autoTrimRefused; //!< why autoTrim refuses this basis at \c floor; empty when it does not
    double            floor=0.0;      //!< orthoTol when stated, else the conditioning report's floor
    //! One question, \a kept a flag per Contraction (empty: the deck's own trim).  WRITES ITS RECORD one level in -- the driver opens
    //! the run (the GUI bridge: \c basisTrimAnalysis): the analysis, then \c floor, \c deckKept, the \c autoTrimKept reference and any \c autoTrimRefused.
    BasisSet::Lattice::ContractionConditioning::Answer Analyze(std::vector<bool> kept) const;
};
BasisContractions MakeBasisContractions(RunSpec spec);

//! \brief What a deck run produced.  \c energy is present ONLY for a converged run (a failed run's last iterate is deliberately not
//! offered as "the energy" -- see \c SCFFailure::lastEnergy).
struct RunOutcome
{
    bool                   converged = false;
    bool                   stopped   = false;     //!< a run-control command stopped it (resumable: rundeck exits 75); see \c SCFFailure::StoppedByUser
    std::optional<double>  energy;                //!< total energy (Ha) of the converged state
    //! A SMEARED run's zero-width energy (Ha), \c EnergyBreakdown::GetSigmaToZeroEnergy, and its formula: what a reaction energy (a voltage)
    //! reads, never \c energy, which is then the free energy \f$A=E-TS\f$ (OpenWork §3E).  nullopt on an integer fill (\c energy is \f$E\f$).
    std::optional<double>  energySigma0;
    std::string            energySigma0Formula;
    std::filesystem::path  revision;              //!< the resolved deck this run wrote: the record
    std::string            summary;               //!< the one-line verdict (or the failure reason)
    struct PostResult { std::string action; bool ok=true; std::string summary; };
    std::vector<PostResult> postSCF;              //!< one per \c RunSpec::postSCF entry, in order (also written to the revision's `results`)
    //! THE RUN SUMMARY, every kind (the record's `results.run`, and rundeck's `RUN ...` line; it replaced CLIapps/q2probe, 2026-12-04):
    //! setupSeconds / scfSeconds (walls), iterations, peakRSS_MB; a molecule adds quadratureMesh, pilotRounds, Eee.  Null when no SCF ran.
    json                    run;
};
//! \brief RUN a deck, ANY structure: resolve it, CLAIM and WRITE its revision `<outDir>/<structure>.rNNN.json` (BEFORE the SCF, so even a
//! crashed run leaves its record), prepare the kind's calculation (a cell's \c SolidCalculation; a molecule's or an atom's through its
//! setup's \c Admit, a refusal filed in the record), converge the schedule, and report to the console.  The postSCF actions are a cell's: a
//! molecule or an atom stating one (or a kmesh) is REFUSED before anything is claimed.
//! The caller supplies the provenance (command line, \c --set strings, input deck); the code version is the caller's too.
//! \a control: the front end's run control (qchem.RunControl), polled at every SCF iteration's end; null = none.  A run it STOPS
//! answers \c stopped, its postSCF actions are recorded as skipped, and the record says where the state went.
RunOutcome Run(RunSpec spec, Provenance prov, const std::filesystem::path& outDir, std::shared_ptr<RunControl> control = nullptr);

//! \brief THE DEMARCATION between the inputs and the run (user 2026-12-08: "a demarcation point between setting up all the input
//! structs (SCFParams, Grid params, structure, basis sets) and starting the run"): \a spec resolved to the \c SolidSetup that \c Prepare
//! hands \c SolidCalculation::Prepare -- the snapped cell, the basis (the trim frozen), the SCF and grid settings, every route decided --
//! with NOTHING built on it (no Hamiltonian, no mesh, no SCF).  A cell's \c Prepare is this plus \c SolidCalculation::Prepare: ONE path.  A refused setup THROWS its
//! sentence, as in \c Prepare.  The first stage's SCF settings are the setup's, as in \c Prepare.
std::shared_ptr<const SolidSetup> Setup(const RunSpec& spec);
//! \brief A RESOLVED SETUP AS DATA: every input a \c SolidSetup carries into the run -- \c opts (\c ToJson(RunOptions)), the accelerator
//! resolved, the pp, the cell and its sites, the k mesh, the electrons and spins, the XC mesh, the basis Contractions (exponents, coefficients,
//! centres), the recipe, the route flags -- with every double at FULL precision, so two setups are the same inputs exactly when their
//! records are \c == (the deck-vs-by-hand twin compares setups, not SCF energies; user 2026-12-08).  A field added to \c SolidSetup that
//! changes the run belongs here too.
json ToJson(const SolidSetup&);

//! \brief PREPARE a deck's calculation, ANY structure, and STOP BEFORE ITS SCF: THE ONE FACTORY DOOR (V-FACADE-PARITY P0c; P4 folded
//! the solid's former \c deck::Build into it, lane G 2026-12-19).  A cell resolves its lattice, basis and \c SolidSetup and prepares
//! \c SolidCalculation (\c Prepare, or \c PrepareRestart for \c state.restartFrom); a molecule runs \c MoleculeSetup::Admit +
//! \c MoleculeCalculation::Prepare, an atom \c AtomSetup::Admit + \c AtomCalculation::Prepare (its Z and charge the structure's).  The caller
//! attaches its observer (\c Calculation::OnIteration) and converges, a cell with \c Converge(ScheduleToRun(spec)); \c Run is this plus
//! that Converge plus the record and the console: ONE path.  Claims no revision and writes nothing (\c state.save, when the caller states a
//! path, is the facade's).  \c state.restartFrom must be a PATH here (a revision stem needs \c Run's outDir).  A refused setup or restart
//! THROWS its sentence (policy and reason): a deck never silently re-seeds.
std::unique_ptr<Calculation> Prepare(const RunSpec& spec);
//! \brief \c Prepare, answered as the KIND's facade \a C (e.g. \c SolidCalculation for the band structure, the grid audit, the solid's
//! \c Result): for a client that needs the kind's own operations (the GUI binding, a test, a probe).  The one checked cast from the
//! generic door to a kind lives HERE, in the factory module (CLAUDE.md: factories concentrate the concrete associations), never spread over
//! the callers.  A deck of another kind THROWS \c FaceMissing naming the structure.
template <class C> std::unique_ptr<C> PrepareAs(const RunSpec& spec)
{
    std::unique_ptr<Calculation> c=Prepare(spec);
    C& as=RequireFace<C>(*c, "deck::PrepareAs", "the deck's structure '"+spec.StructureName()+"'",
                         "state a structure of the kind this caller drives (a cell for SolidCalculation)");
    (void)c.release();   // ownership moves to the typed handle: the SAME object
    return std::unique_ptr<C>(&as);
}
//! \brief A DECK RUN'S SAVED STATE, DRAWN (lane G 2026-11-13), ANY structure: \a spec's setup resolved exactly as \c Run resolves it, then
//! the kind's \c ViewState(\a statePath) -- the basis and the saved state, no Hamiltonian, no SCF.  The GUI's door for a
//! reopened run: its revision's spec and its \c states/ file.  Refused (an Outcome) as \c Calculation::JudgeView refuses; a spec
//! that does not resolve THROWS, as in \c Prepare.
Outcome<std::unique_ptr<StateView>, RestartRefusal> View(const RunSpec& spec, const std::string& statePath);
//! The stages a cell's \c Prepare calculation converges: the deck's whole schedule, or its FINAL stage alone for a restart (the earlier
//! stages exist to deliver the density the saved state already holds).
std::vector<SCFStage> ScheduleToRun(const RunSpec& spec);

} // namespace qchem::deck
