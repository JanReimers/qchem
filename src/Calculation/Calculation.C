// File: Calculation/Calculation.C  The abstract base of the three SCF facades (atom, molecule, solid).
//! \file Calculation/Calculation.C
//! \brief The abstract base of the three SCF facades (atom, molecule, solid).
//! \ingroup qchem
//
// USER RULING (2026-11-02, V-FACADE-PARITY): the abstract base takes the name \c Calculation, the concrete molecular facade became
// \c MoleculeCalculation.  The base is where the TEMPLATE METHOD lives -- the high-level policy setup -> Prepare -> Converge ->
// Restart as a sequence of virtual calls, each step pure virtual or defaulted here and overridden only where the GEOMETRY differs --
// and where the shared state contract goes.  The steps move up one at a time, each flipping cells of the facade matrix
// (UTCalculation Facades/FacadeMatrix.Cell/<Kind>_<Capability>), so nothing lands here that two facades do not already share.
//
// THE STATE CONTRACT (V-FACADE-STATE, executed 2026-11-09): \c SaveState writes what every kind shares -- the wave-function blocks
// (D, C, ε, f, S per Irrep), the run summary, the structure / electron / block identity, the framing (\c qchem.SCFState) -- and each
// facade's \c RecordState override adds its own fingerprint entries.  A restart is each facade's static factory (it must build
// from its own setup), judged here (\c JudgeRestart): read, refuse, compare, carry across moved atoms.
export module qchem.Calculation;
import std.compat;
export import qchem.Accuracy;   // ClientConsumes (Consumes' answer)
export import qchem.Energy;     // EnergyBreakdown (ReportResult's argument)
export import qchem.SCFState;   // the shared saved-state half (RestartRefusal: every Restart's failure)
import qchem.Structure;
import qchem.Types;             // rvec3_t (a level's k)
import qchem.Orbitals;          // Orbital (the level walk's handle)
import qchem.Symmetry.Spin;     // SpinGroup, Spin
export import qchem.SCFFailure; // SCFFailure: why an attempt has no answer (Result's failure half)
export import qchem.Outcome;    // Outcome<Converged, SCFFailure>
import qchem.ScalarFunction;    // ScalarFunction<double> (the spin density's face)
import qchem.ChargeDensity;     // tDM_CD<T> (the converged density)
import qchem.SCFIterator;       // IterationRow: the last iterate every kind keeps (KeepingLastRow)
import qchem.SCFAccelerator;    // SCFAccelerator: the run's accelerator, owned by CalculationImp (V-CALC-IMP step B)
import qchem.BasisSet;          // BasisSet::BasisSet: the run's basis, owned by CalculationImp; tBasisSet<T>: its typed view
import qchem.Hamiltonian;       // tHamiltonian<T>: the run's Hamiltonian, owned by tCalculation<T> (V-CALC-IMP step C)
import qchem.BasisUsageHistory; // policy::BasisUsageHistory: the rows' basis usage, kept beside the last row
export import qchem.RunControl; // RunControl: the commands a running calculation polls (Control, RunControlHook): Control's parameter, so re-exported
import qchem.Timing;      // report::Timed / TimingWindow (the timing ledger)
import qchem.Policy;      // policy::RunTimingGroups: the totals the calculation's timing window sums
export import qchem.SCFParams;  // SCFParams (Converge's edit argument)
import qchem.LASolver.NearNullSubspace;  // NearNullSubspace: the nnW column's directions (NearNullTrace)
import qchem.OrthoDropFloorPolicy;      // policy::OrthoFloorInputs: what each kind states about its frames' floor
import qchem.MinimumCheckPolicy;        // policy::MinimumCheckReading: CheckMinimum's answer, StepOffSaddle's input (M3, M4)
import qchem.GDMHistoryPolicy;          // policy::GDMHistoryInputs: what a restore knows about its saved GDM history
export import qchem.LASolver.Blocked;  // Blocked_LASolver, OrthoChoice: CalculationImp's frames and the hook every kind answers
export import qchem.Setup;      // Setup (a stage's optional setup) + RunOptions (Converge's settings, the checkpoint path) + SCFRecipe

export namespace qchem
{

//! \brief ONE STAGE OF A SCHEDULE (V-FACADE-PARITY P4, R7): its own SCF parameters, accelerator and recipe, on every kind.
//!
//! A schedule is STRUCTURE-NEUTRAL (R7, user 2026-11-17: "I can imagine scheduled runs for any structure"): a descending-kT anneal, an
//! eps ladder, a finish on another accelerator.  Each stage after the first starts from the density the stage before it reached, with
//! every history (accelerator, mixer) dropped: a kT change must not carry stale DIIS history across the re-seed.  A \c vector, not a
//! queue: immutable, printable up front, re-runnable.
//!
//! \c edit, when not empty, CHANGES the run's setup for this stage (R7 (2); user ruling 2026-11-18): a structure-neutral DELTA that each
//! kind applies to its OWN concrete setup and re-admits, so no kind ever casts a base \c Setup to its own.  No kind applies one yet
//! (the density must be carried onto the new point), so a non-empty edit is REFUSED naming it (doc/OpenWork.md "Setup-changing schedule
//! stage").
struct SetupEdit
{
    std::optional<double>    eps;     //!< the accuracy target (\c RunOptions::accuracy.eps): finer grids, everything sized from eps
    std::optional<SpinGroup> spin;    //!< Pol -> UnPol (or back)
    std::optional<ivec3_t>   kmesh;   //!< more k (a solid's Bloch mesh)
    bool        Empty()    const {return !eps && !spin && !kmesh;}
    std::string Describe() const;     //!< "eps -> 1e-08, spin -> UnPolarized": what a refusal names, and a schedule's printout
};

struct SCFStage
{
    SCFParams             params;                                     //!< this stage's parameters; \c SmearingkT is its temperature
    SCFAccelerators::Type accelerator = SCFAccelerators::Type::Auto;  //!< per stage, so a recipe can anneal on DIIS and finish on GDM
    SCFRecipe             recipe = SCFRecipe::Auto;   //!< per stage: the material regime (qchem.SCFRecipe), anneal under Metal, finish under Insulator
    SetupEdit             edit;                       //!< empty = the run's own setup; anything else is refused today (see above)
};

//! \brief The abstract base of \c AtomCalculation, \c MoleculeCalculation and \c SolidCalculation (the template-method home).
//!
//! Data-free, derived from virtually (the project's interface convention).  A facade never opens a report run: it writes into the
//! run its CALLER opened (user ruling D, 2026-11-02).
class Calculation
{
public:
    virtual ~Calculation() = default;
    //! \brief What this run's client consumes of the Hamiltonian -- the measure the ONE accuracy target eps is a tolerance OF (pin 31;
    //! V-FACADE-ACCURACY, user ruling 2026-11-03: every facade answers it through this one rule).  An energy by default; a facade
    //! whose runs can feed a geometry or a surface (\c SolidCalculation under a SolidSession) answers MatrixElements there.
    virtual ClientConsumes Consumes() const {return ClientConsumes::Energy;}

    //! \name THE SAVED STATE (V-FACADE-STATE)
    //!@{
    //! \brief SAVE this run's state to \a path (HDF5, "qchem-state 2.0", see \c qchem.SCFState): converged or not -- a restart says
    //! which.  Written to a temporary and renamed, so a crash never destroys the previous good state.  THROWS before the first
    //! Converge (no wave function) and on an I/O failure.
    void SaveState(const std::string& path) const;
    //! \brief WHAT A RESTART OF THIS RUN FROM \a path WOULD DO, without doing it (a GUI's "can I start from that file?"): the
    //! REFUSAL (unreadable, another kind, a refuse-class difference -- each named), or the warm differences, one line each with
    //! what it means (EMPTY = an exact resume).  Judged against this run as it stands (its last stage's kT).
    Outcome<std::vector<std::string>, RestartRefusal> JudgeState(const std::string& path) const;
    //! What this run's restart did (exact or warm, every difference, the displacement, the electrons the restored density held on
    //! this basis); EMPTY for a run that did not start from a saved state.
    //! A REFERENCE (into the facade): a range-for over a by-value temporary's ->warm dangled (lane A, 2026-11-09).
    virtual const std::optional<RestartSummary>& RestartedFrom() const = 0;
    //!@}

    //! \name THE LEVELS (structure-neutral; OpenWork §2 "Levels on the Calculation face", lane G 2026-11-12)
    //!@{
    //! One eigenlevel of the converged state: what a Levels table and an MO diagram list, for ANY structure.
    struct Level
    {
        double      e = 0.0;           //!< eigen-energy (hartree)
        double      occupation = 0.0;  //!< electrons in it, PHYSICAL (a solid's BZ weight is \c weight, never folded in), a degenerate
                                       //!< level's partners included (an atom's p NLManifold holds up to 6); 0 for a virtual
        Spin        spin = Spin::None; //!< Up / Down for a polarized run, None for an unpolarized one
        rvec3_t     k{0,0,0};          //!< the Bloch vector it belongs to, FRACTIONAL (reciprocal-lattice units); Γ for a molecule or an atom
        double      weight = 1.0;      //!< its k-point's BZ weight (1 for a molecule or an atom): Σ weight·occupation = N
        std::string label;             //!< the orbital's QN label (its irrep under symmetry)
    };
    //! \brief EVERY level of the converged state, virtuals included, ascending in energy (spin channels and k-points interleaved;
    //! ties keep the saved state's block order: spin outer, basis blocks inner).  Built by THIS base from the facade's state blocks
    //! (\c StateBlocks), so every kind answers it the same way.  An owned list (a \c Make: it walks the wave function on each call).
    //! THROWS before the first Converge (no wave function).
    std::vector<Level> MakeLevels() const;
    //!@}

    //! \name THE LAST ATTEMPT, AS A PICTURE (user 2026-12-10: "Users will expect to see something")
    //! \brief rho(r) / m(r) of the LAST SCF attempt, converged or not: what a GUI draws when a run failed or was stopped.  A PICTURE,
    //! never a number: the answers (energy, charge, the density AS a density matrix) live only on \c tCalculation<T>::Converged, which a
    //! failed run never mints (OpenWork N1/T1).  rho is a \c ChargeDensity::ρ (its gradient, its charge: no T), m(r) a
    //! \c DifferentiableFunction.  The same faces as the proof's (\c ProofDensity / \c ProofSpinDensity, so the compiler
    //! polices both), defined ONCE here for every kind; m(r) is the zero field for an unpolarized run.  THROWS before the first attempt
    //! (no SCF has run, so there is nothing to draw).  Valid until the next \c Converge.
    //!@{
    const ChargeDensity::ρ&         LastAttemptDensity()     const [[clang::lifetimebound]];
    const DifferentiableFunction<double>& LastAttemptSpinDensity() const [[clang::lifetimebound]];
    //!@}

    //! \name THE CURRENT ITERATE, for a client sampling a run IN PROGRESS (the GUI's "⧉ Snapshot ρ"; OpenWork "The current SCF iterate's
    //! density cannot be sampled mid-run", lane G 2026-11-10; pure virtuals since 2026-12-10, so the compiler polices every kind: the
    //! radial atom had none)
    //! \brief rho(r) / m(r) of the wave function's LATEST diagonalisation: this iteration's OUTPUT density D_out = C f C†, before any
    //! mixing (not the D_in its Hamiltonian saw), BUILT fresh on each call (an owned copy: one density build, so a client asks only when
    //! a person wants a picture).  Call it from the observer (the compute thread, between iterations: the iterator has updated the wave
    //! function before it reports the row) or between Converge calls -- never from another thread while an SCF runs.  THROWS before the
    //! first iteration (a \c Prepare'd run that has not iterated has no orbitals yet).  A PICTURE, as \c LastAttempt*: public because
    //! the binding samples it from its row callback, where \c LastAttemptDensity (filed when a stage ends) is not yet this iteration's.
    //!@{
    virtual std::unique_ptr<ChargeDensity::ρ>               MakeIterateDensity()     const = 0;
    virtual std::unique_ptr<DifferentiableFunction<double>> MakeIterateSpinDensity() const = 0;   //!< the zero field for an unpolarized run
    //!@}

protected:
    //! \name WHAT EACH KIND ANSWERS ABOUT ITS DENSITY (user 2026-12-10: "Calculation needs a pure virtual Density().  Then the compiler
    //! will police this for us.")  Read only through \c tCalculation<T>::Converged (after a converged attempt) or \c LastAttempt* (after
    //! any), so a caller never reaches them without a state.  \c tCalculation<T> narrows \c ProofDensity to \c tDM_CD<T>.
    //!@{
    virtual const ChargeDensity::ρ&         ProofDensity()     const = 0;
    //! m(r): the kind's own when polarized, else the zero field.
    virtual const DifferentiableFunction<double>& ProofSpinDensity() const = 0;
    //! TRUE once an SCF attempt has left a density (\c LastAttempt*'s precondition).
    virtual bool AttemptLeftDensity() const = 0;
    //!@}
    //! \a f on its gradient face, which every density has (the user's ruling H1, 2026-12-09); THROWS naming \a who when it is not.
    //! WHY A CAST: \c WaveFunction::GetSpinDensity (a tier-1 hub, not ruled on) still answers the value face.
    static const DifferentiableFunction<double>& AsDifferentiable(const ScalarFunction<double>& f, const char* who);
    //! The OWNED twin of \c AsDifferentiable (a \c MakeIterateSpinDensity's field): the same cast, the same throw.
    static std::unique_ptr<DifferentiableFunction<double>> OwnDifferentiable(std::unique_ptr<ScalarFunction<double>> f, const char* who);

    //! A level and the orbital it is, in \c MakeLevels' order: what a facade that also SAMPLES orbitals builds its own list from, so
    //! its indices are the neutral list's (the molecule's \c GetLevels).  The orbital is BORROWED from the wave function.
    struct LevelOrbital
    {
        Level                     level;
        const Orbitals::Orbital*  orbital = nullptr;
    };
    std::vector<LevelOrbital> WalkLevels() const;

    //! \brief THE RESULT LINE: a run reports its own outcome, contemporaneously, as one \c "[label] CONVERGED iters= charge= Eelec=
    //! Etot= (terms)" console line and a \c result section of the run report.  Each facade calls it where its SCF ends, from what
    //! every facade has; a solid's site moments follow as its own lines.  Rendered at Verbose only, since the line already says it.
    //! A Hartree route whose fit basis sits on a mesh (a δ fit, GPW's raster) adds what that mesh lost of the charge, and that charge's energy against \a energyTarget when one is
    //! stated (user ruling 2026-11-06: reported against eps, not rescaled away).  \a iterations is THIS SCF's own (user ruling 2026-12-17, option
    //! (c)): a pilot's re-convergence files its own result where it ran, and the run's total is \c CalculationImp::ReportRunSCF's.
    //! \a lastRow (null before any iteration) files \c gates: every convergence gate of the last iterate, off ones included, as
    //! {name, threshold (null = off), last, met (null = off)} -- so a reader can tell a run converged on the ENERGY alone from one
    //! that certified a stationary density (user 2026-11-30, OpenWork "GUI: teach the difference between ENERGY convergence and
    //! STATIONARITY").  Written from \c IterationRow::Gates, the formatter the failure text uses too.  The last row also files the
    //! iterate's own report fields (CleanCode D-EMITAT-LOOP; they were EmitAt addenda, \c scf.siteMoments and \c scf.xcRhoRoutes):
    //! \c siteMoments, the integrated (Becke-partitioned) site moments of a polarized density, and \c xcRho, which rho XC was served.
    static void ReportResult(const std::string& label, bool converged, size_t iterations, double charge, const EnergyBreakdown& E,
                             const SCFIterator::IterationRow* lastRow, double energyTarget=0.0);

    //! \name THE STATE HOOKS each facade answers (the template method's steps)
    //!@{
    //! What every kind's run is, beyond its structure and its blocks.
    struct StateIdentity
    {
        int         Nelec = 0;
        SpinGroup   spin  = SpinGroup::UnPolarized;
        int         multiplicity = 0;          //!< as stated (0 = the minimal spin)
        std::string functional;                //!< the model / XC functional, named (WARM: an LDA -> PBE restart is a continuation)
        Smearing    smearing;                  //!< the last stage's smearing, flavour and width (WARM: the occupations are re-filled)
    };
    //! The record a save writes and a restart compares.  \c saving: the summary is filled (a save); a
    //! restart's record needs only the fingerprint and the block walk.
    struct StateRecord
    {
        bool                    saving = false;
        StateFingerprint        fp;
        StateSummary            summary;
        std::vector<StateBlock> blocks;
    };
    //! \brief THE BASE fills what every kind shares: the blocks (\c StateBlocks), the summary (a save), and the structure, electron
    //! and block keys of the fingerprint (\c AddStructure, \c AddElectrons, \c AddBlocks, scf.kT).  A facade OVERRIDES it, calls
    //! it, and adds its own keys (its basis, its meshes, its model's knobs).  \a smearing, when stated, replaces the identity's: the
    //! stage a restart is about to run.
    virtual void RecordState(StateRecord&, std::optional<Smearing> smearing) const;
    virtual std::string             StateKind() const = 0;                         //!< "atom" | "molecule" | "solid"
    virtual const Structure&        StateStructure() const = 0;                    //!< the run's atoms (positions: the geometry)
    //! The run's geometry writes itself: \c StateStructure(), or a solid's whole lattice (the cell and the k divisions too).
    virtual void                    SaveStructure(StateSink&) const;
    //! The identity, built ONCE here from the setup (\c Ne, \c StateSpin, \c opts.multiplicity) and the two answers only a kind has.
    StateIdentity                   MakeStateIdentity() const;
    virtual std::string             StateFunctional() const = 0;                   //!< the model / XC functional as the fingerprint names it
    virtual Smearing                StateSmearing() const = 0;                     //!< the last stage's smearing
    //! The run's blocks in the canonical order (spin irreps outer, basis blocks inner), with their orbitals when \a withOrbitals.
    virtual std::vector<StateBlock> StateBlocks(bool withOrbitals) const = 0;
    virtual StateSummary            MakeStateSummary() const = 0;                  //!< THROWS before the first Converge
    //! \brief The run's objects saving themselves, block by block (doc/StateSinkDesign.md §3): the basis set describes the block, the density
    //! writes D, the wave function its orbitals.  The density is the one the CURRENT orbitals make, built here once: a save may come mid-SCF (a runctl checkpoint),
    //! where the kept stage density is absent or an earlier stage's.  THROWS with no wave function yet.
    virtual BlockSaver              MakeBlockSaver() const = 0;
    //! The run's GDM curvature history for its state file (\c SCFAccelerator::MakeGDMHistory); EMPTY when it holds none.
    virtual std::optional<SCFAccelerators::GDMHistory> MakeGDMHistory() const {return std::nullopt;}
    //! The kind's schema history, applied to a saved fingerprint before it is compared (none by default; the solid's has several).
    virtual FingerprintMigration    StateMigration() const {return nullptr;}
    //! \brief THE SPIN WIDENING: an UNPOLARIZED \a saved state restored into this POLARIZED run (OOD-SOLID G4 "fingerprint entries that
    //! classify representation", the spinGroup row; user ruling 2026-12-03: "are we trying automate this?  I think this requires user
    //! intervention.").  An unpolarized state is a polarized one at m = 0, a stationary point the SCF never leaves, so nothing widens
    //! unless the deck STATES the per-site seed; then \a saved is rewritten in place as the polarized state the seed describes and
    //! \return the one line the restart's WARM list carries.  ONE function for every kind (policy SpinWiden); what is the kind's -- the
    //! site of each function -- it asks the blocks' opt-in faces.  An unstated seed, an imposed run, a basis with no sites: REFUSED.
    Outcome<std::string, RestartRefusal> WidenSavedSpin(SavedState& saved, const StateRecord& now) const;
    //! Does this kind read \c opts.spins on a run that widens nothing (a solid: its seed and its Shubnikov imposition)?  A molecule or an
    //! atom reads it ONLY to seed a widening (no spin-resolved cold seed yet), so a stated \c spins anywhere else is refused.
    virtual bool ConsumesSpinsWithoutWidening() const {return false;}
    //!@}

    //! \brief A RESTART'S JUDGEMENT, shared by every facade's Restart once its basis is built: refuse another kind's state, compare
    //! \a saved's fingerprint with this run's at \a kT (after \c StateMigration), leave every block's D across MOVED atoms as AO coefficients
    //! (\c CarryRule::AO: the measured best first iterate; Tr(D S') then N to first order, a diagnostic), and print the EXACT
    //! RESUME / WARM START lines under \a tag.  On success \a saved holds the densities to restore, and the summary says what the
    //! restart is (the facade keeps it for \c RestartedFrom).  A REFUSAL is printed too.
    Outcome<RestartSummary, RestartRefusal> JudgeRestart(SavedState& saved, const Smearing& smearing, const std::string& tag) const;

    //! \brief A VIEW'S JUDGEMENT (\c StateView, lane G 2026-11-13): may \a saved be DRAWN on this run's basis, as it stands?  The
    //! restart's refusals (another kind, a refuse-class difference) and ONE MORE: ANY moved atom (over \c kViewMoveTol), with no
    //! carry -- a view draws the state where it was computed, and a saved D on edited positions is a silent wrong picture (the
    //! carry exists to SEED an SCF, which a view never runs; controller ruling 2026-11-13).  The refusal names the largest move,
    //! its atom and the remedy.  The warm differences are accepted and listed (\c RestartSummary::warm): drawing
    //! \f$\rho=\sum D\chi\chi\f$ needs none of them.  Needs only the basis and the setup (\c RecordState without orbitals), so
    //! a facade answers it before any Hamiltonian exists.  Writes nothing; the caller reports.
    Outcome<RestartSummary, RestartRefusal> JudgeView(const SavedState& saved) const;
    //! The largest atom move (bohr) a view accepts: the positions must be the SAME numbers, so this is a round-off guard, not a
    //! physics tolerance.  A deck -> json -> deck round trip reproduces them bit-exactly (FacadeMatrix ViewMatchesTheLiveState).
    static constexpr double kViewMoveTol = 1e-10;

    //! \brief THE CHECKPOINT (CK-1), every kind's (V-FACADE-PARITY P3): \c SaveState to \a path, converged or not -- the unattended
    //! run's safety net.  EMPTY \a path = no checkpoint.  A failed WRITE WARNS under \a label and the run goes on: losing a finished
    //! SCF to a full disk would make the net the hazard (\c SaveState called directly throws as usual).
    //! \brief THE RUN'S SETUP, as the base sees it (user ruling 2026-11-18): what every kind shares -- the resolved options, the accelerator,
    //! the structure, the electron and spin counts.  Each kind holds its OWN concrete setup (handed in by its factory, never cast) and
    //! answers it here; a hook rather than a second stored pointer, because a kind SWAPS its setup mid-run (the mesh and raster pilots, the
    //! conditioning restart: doc/OpenWork.md "Setup edits by copy-and-patch") and two pointers would drift.
    virtual const Setup& GetSetup() const = 0;
    //! The run's options as the setup resolved them: \c scf is what \c Converge runs, \c saveStateTo where it checkpoints.
    const RunOptions& Options() const;
    //! The spin group the run's blocks are walked in (every saved state, carry and restore): the setup's resolved one (R6).
    SpinGroup StateSpin() const;
    //! THE RUN'S TAG on its console lines, its run-report rows and its saved state's summary: the setup's stated \c label, else the kind's
    //! own name (\c KindTag).  One rule for every kind: a molecule used to print "molecule" whatever label it was given.
    std::string Tag() const;
    //! THE PP / FUNCTIONAL MATCH (user ruling 2026-11-12): warn and guide, and run, never switch.  Every element of the setup's
    //! pseudopotential set fitted with another functional than the run's model files a \c PPFittedFunctional row; no set, no check.
    //! \a run: the structure the run is built on (its valence charges).  The radial atom's pseudo-atom is not a set yet and checks its own.
    void CheckPPFunctional(const Structure& run) const;
    //! \brief THE \c structure SECTION of the run report: the atoms and the cell \a run is built on (\c qchem::ReportStructure).  A kind calls it once, in the
    //! build run, just before its basis (Reporting R7; user 2026-12-25: "Yes, add both").
    //! \a addedCores: the pseudopotential set whose cores the kind's setup ADDED to the sites' net charges (the atom's and the
    //! molecule's valence ions), so the section states the ions the user stated; null when it added none (a solid, all-electron).
    static void ReportRunStructure(const Structure& run, const Pseudopotential::PseudopotentialSet* addedCores);
    //! The kind's own name for an unlabelled run: "atom O", "molecule", the solid's default label.
    virtual std::string KindTag() const = 0;
    //! Saves the state to \a path (nothing when it is empty).  Returns "" on success (or no path), else why the save failed: the
    //! caller remembers it and \c Result answers \c StateNotSaved, so a run that asked for a state never reads green without it.
    [[nodiscard]] std::string Checkpoint(const std::string& path, const std::string& label) const;
    //! A schedule stage's setup edit this kind cannot apply: REFUSED naming the edit (the policy row \c StageSetup, doc/OpenWork.md
    //! "Setup-changing schedule stage").  THROWS \c policy::Refused, which \c Converge answers as an \c SCFFailure.
    [[noreturn]] void RefuseSetupEdit(const SetupEdit& edit, size_t index) const;
    //! A molecule's or an atom's schedule stage runs under the recipe its SETUP states (a molecular recipe has one column: Auto |
    //! Insulator); a stage naming another is REFUSED by name (the policy row \c StageRecipe).  The stage's ACCELERATOR is its own: each
    //! kind admits it per stage through its setup's door (\c MoleculeSetup::AdmitAccelerator, \c AtomSetup::AdmitAccelerator).
    static void AdmitStageRecipe(const SCFStage& stage, const RunOptions& opts, const std::string& kind);
};

//! \brief The ZERO FIELD, analytic: \f$m(r)=0\f$, the spin density of an unpolarized run (user ruling R2, 2026-11-17: "Return zero is
//! better than throwing ... as long as we don't accidentally call it 10^6 times for nothing").  Free to sample, never a raster of zeros;
//! a hot loop that only needs to know WHETHER there is spin asks the run's \c SpinGroup, not this field.
struct ZeroField : public virtual DifferentiableFunction<double>
{
    double         operator()(const rvec3_t&) const override {return 0.0;}
    vec3_t<double> Gradient  (const rvec3_t&) const override {return vec3_t<double>(0.0, 0.0, 0.0);}
};

//! \brief THE ONE PROOF TYPE (V-FACADE-PARITY P2, user ruling R1 2026-11-17: "Non templated base is a well known pattern"): the
//! layer of \c Calculation that knows the run's scalar type \a T (\c double for the atom and the molecule, \c dcmplx for the solid's
//! Bloch blocks), and so can hand back the converged density AS a density, \c tDM_CD<T>, with no cast down from \c ScalarFunction.
//!
//! WHY A SEPARATE PROOF TYPE rather than \c Fallible<double> on each accessor (user, 2026-08-25).  "Did it converge?" is ONE fact
//! governing a whole FAMILY of queries; wrapping each accessor repeats it and asks the caller to check N times.  Worse, a Fallible-style
//! accessor ASSERTS on misuse, and an assert is compiled out under NDEBUG -- exactly how the imposed-mesh site-blocks defect stayed
//! invisible in Release.  Here there is no check to forget and nothing to compile out: \b the \b answers \b do \b not \b exist
//! \b without \b the \b proof.  (CLAUDE.md: give capabilities only to types that have them.)
//!
//! Each kind answers \c MakeFailure (the count is \c CalculationImp::GraphIterations, every kind's alike); the energy terms, the charge and the density the proof reads are the stage's,
//! kept once (\c CalculationImp, \c KeepStageDensity); \c Converged and \c Result are written ONCE, here.
//! Its member bodies live in Imp/Calculation.C, instantiated there for the two scalar types every kind runs on (\c double, \c dcmplx).
//! \brief THE COMMON DATA LAYER of every kind (user 2026-12-14, on lane B's stage c1: "As usual I think this should be structure neutral.
//! The Blocked_LASolver should live (maybe protected instead of private) at base class Calculation level.  If Calculation is pure abstract
//! (no data) then we simply need a CalculationImp layer where the common data lives").  \c Calculation stays data-free; this layer is
//! NON-template, because structure and the scalar {double, dcmplx} are orthogonal (user 2026-12-14): what every kind holds alike lives
//! here once, built through one path, and each kind answers only what is its own.
//!
//! Its first tenant is the run's frames.  Later tenants (the basis handle, the Hamiltonian, the iterator, the saved-state paths) are
//! sequenced by the user from lane B's survey.
template <class T> class tCalculation;

class CalculationImp : public virtual Calculation
{
    // The typed graph calls (tCalculation<T>::AdoptHamiltonian, AdoptIterator, TearDownGraph) are the only clients of the owner's: they
    // keep the typed views in step with what is owned here.
    template <class> friend class tCalculation;
public:
    //! \brief THE COMMANDS this calculation polls at each SCF iteration's end (qchem.RunControl: stop, save-and-stop, checkpoint, threads).
    //! A front end (rundeck, the GUI) ALWAYS hands its own; with none, the calculation polls the process's write-once default (a test
    //! binary's; null in production).  A STOP is sticky: every later stage, pilot and \c Converge of this calculation ends at once, and
    //! \c Result answers \c SCFFailure::StoppedByUser.
    void Control(std::shared_ptr<RunControl> control) {itsControl=std::move(control);}
    //! Whether a run-control command stopped this calculation (\c Result then says where its state went).
    bool Stopped() const {return itsStopped.has_value();}
    //! \brief THE CALLER'S PER-ITERATION TELEMETRY (the console's own cells): replaces the constructor's (or a \c Restart's) observer.
    //! The last-iterate row is kept either way (\c KeepingLastRow); a kind that composes its own detectors in front of the caller's
    //! (the solid's probes) re-attaches them here.
    using RowObserver = std::function<void(const SCFIterator::IterationRow&)>;
    virtual void OnIteration(RowObserver obs) {itsObserver=std::move(obs);}
    //! \c PrepareRestart's judgement (or a session's moved carry); empty for a fresh run.
    const std::optional<RestartSummary>& RestartedFrom() const [[clang::lifetimebound]] final {return itsRestartedFrom;}
    //! The last stage's smearing (the saved state's scf.kT).
    Smearing StateSmearing() const final {return itsLastSmearing;}
    //! The run's SCF iterations (\c GraphIterations: the final stage's own, a policy-stopped stage before it, a pilot's re-convergences),
    //! every kind alike (V-FACADE-HOIST, lane B 2026-12-17: it was three identical per-kind bodies).
    size_t IterationCount() const {return GraphIterations();}
    //! The share of \c IterationCount run by a restored stage a policy STOPPED before the final one (RestoredOffDirectMinManifold), every
    //! kind alike (controller 2026-12-23: the run summary's was the solid's alone), so a summary can say what the stop cost.  0 when
    //! nothing stopped.  A pilot's stopped rounds are in its re-convergence share, not here.
    size_t StoppedStageIterations() const {return itsIterations.stopped;}

    //! \name THE POINT'S GEOMETRY DERIVATIVES: what any driver asks a point without knowing its kind (V-PES-ISP step 1, lane B
    //! 2026-12-17; doc: the design note lane-b-pes-isp-DESIGN.md §2 (S)).
    //! WHY PUBLIC (R2.18's evidence; the controller's ruling (a), 2026-12-17): any driver (the BO surface, BOMD, CP), the deck or the GUI
    //! asks the converged run for its force or why not, a high-level question about the run, not its internals; a friend line per driver
    //! would grow with every driver.
    //!@{
    //! \brief The terms (and the Pulay sum, and a mesh partition that kinks) that cannot give this point's geometry gradient, each named;
    //! EMPTY = forces are available.  The BUILT Hamiltonian's answer, no density needed.  THROWS before the Hamiltonian is built.
    virtual std::vector<std::string> MissingdE_dR() const = 0;
    //! \brief The same for the CELL gradient (a stress).  A kind with no periodic cell answers one named entry, so a driver never
    //! special-cases a kind; the solid answers its Hamiltonian's list.
    virtual std::vector<std::string> MissingdE_dε() const;
    //! \brief THE POINT'S FORCE, −dE/dR (Ha/bohr) in \c StateStructure's atom order, at the converged D and its energy-weighted W
    //! (\c tHamiltonianAt::Forces).  ONE body for every kind with a force (\c tCalculation::MakeForces; V-PES-ISP, the molecule-force
    //! unification).  THROWS before a Converge, while \c MissingdE_dR is not empty, and on a kind with no force (the atom's own
    //! override: its surface is flat, design note §5).
    virtual rvec3vec_t MakeForces() const;
    //! \brief THE POINT'S STRESS σ = V/Ω (Ha/bohr³, tensile positive) on the cell this point was built on (\c tHamiltonianAt::Stress;
    //! the point knows its own cell, so a driver hands none, V-PES-ISP step 3.5).  THROWS before a Converge, while \c MissingdE_dε is
    //! not empty, and on a kind with no cell.
    virtual rmat3_t   MakeStress() const;
    //! \brief THIS POINT'S LAST ITERATE AS A SAVED STATE (per block its D's orbitals, occupations and weights: \c SnapshotState over
    //! \c StateBlocks), on THIS basis: what a molecule's next stage or pilot round restarts from, and what an audit at a fixed D reads.  A
    //! geometry step no longer passes through it: the density moves itself (\c tCalculation::ReleaseForMove, \c tDM_CD::MoveOnto; V-PES-ISP
    //! step 5b).  THROWS before a Converge.
    SavedState MakeGeometryCarry() const;
    //!@}

    virtual ~CalculationImp();   //!< out of line: the accelerator's type is this module's import, not its importers'

protected:
    //! \brief THE RUN'S SOLVERS on its basis, one per spatial block, both spins on each (user ruling Q4 2026-12-14: "calculation builds it
    //! and owns it"), lent to every wave function the run builds.  Built on the first ask from the run's basis's overlap spectrum and the kind's
    //! \c FramesOrtho, and its conditioning reported ONCE then, under an \c ortho scope at the caller's cursor, only when a frame drops
    //! near-null overlap modes.  A pure function of the basis and the choice, so cached until \c ForgetFrames.
    const Blocked_LASolver& Frames() const;
    //! The kind REPLACED its basis: the next \c Frames() (and \c NearNullTrace()) builds on the new one.  Call it wherever the basis handle
    //! is reset.
    void ForgetFrames() {itsFrames.reset(); itsNearNullTrace.reset(); itsNearNullTraceAsked=false;}
    //! \brief THE nnW COLUMN'S SUBSPACE (policy NearNullTrace, lane S 2026-12-19), every kind's: the run's basis's overlap directions below the
    //! policy's near-null level, built on the first ask from the same cached spectrum as \c Frames() and reported then, once per basis.  Null
    //! when the kind says why it has none (\c NoNearNullTraceBecause), also reported.  \c AdoptIterator hands it to every iterator, so the
    //! atom, the molecule and the solid show the same column (controller 2026-12-19, the user's "no odd man out across kinds").
    std::shared_ptr<const NearNullSubspace> NearNullTrace() const;
    //! Why this kind's basis has no near-null directions to watch, or nothing (the default: it is read).  The solid: a plane-wave basis.
    virtual std::optional<std::string> NoNearNullTraceBecause() const {return std::nullopt;}
    //! \brief THE ERROR/ε COLUMNS (user 2026-12-29): which numerical approximations this kind's run makes, of those the energy pass can estimate
    //! (\c ErrorSource), and the target they are read against, ε × atoms.  \c AdoptIterator hands it to every iterator, as the nnW column's
    //! subspace.  Display only.
    virtual SCFIterator::TraceColumns::ErrorColumns ErrorTrace() const=0;
    //! A finite structure's: the XC mesh (\a xcMesh), and a point-set Hartree fit's own count and cut in l.
    static std::vector<ErrorSource> FiniteErrorSources(bool xcMesh, const Hamiltonian::CoulombRoute& c);
    //! \name WHAT EACH KIND ANSWERS for its frames (the spectrum is the run's basis's own, \c BasisSet::GetOverlapSpectrum)
    //!@{
    //! The kind's ortho choice: the atom Cholesky for Dirac, else its stated ortho; the molecule Auto; the solid its deck's ortho with
    //! \c numBands (the partial eigensolve).
    virtual OrthoChoice FramesOrtho() const=0;
    //! What the kind's run STATES about the frames' drop floor (policy OrthoDropFloor, user rulings 2026-12-19): its orthoTol and the expert
    //! gap rule.  Read only when the frames' ortho is Auto; \c Frames() then resolves the per-block lambda_min from it.
    virtual policy::OrthoFloorInputs FramesOrthoFloor() const=0;
    //!@}

    //! \name THE RUN'S COMMON HANDLES (V-CALC-IMP step B): what every kind held alike, once
    //!@{
    //! \brief THE ACCELERATOR the kind's iterator is built on.  OWNED here, so it outlives every member of the kind: the iterator holds a
    //! raw \c SCFAccelerator*, and a base member is destroyed after the derived ones (the safe order without a \c delete FIRST).
    //! A kind ADOPTS one only with the iterator built on it (\c tCalculation::AdoptIterator), which keeps the order safe.
    SCFAccelerators::SCFAccelerator* Accelerator() const {return itsAccel.get();}
    std::optional<SCFAccelerators::GDMHistory> MakeGDMHistory() const override {return itsAccel ? itsAccel->MakeGDMHistory() : std::nullopt;}
    //! \brief The accelerator type AS ASKED: the setup's until a schedule stage admits its own (\c EnterStage); \c Auto is resolved by the
    //! factory, and what a rebuild (an FD or +U stage, a conditioning restart) asks for again.
    SCFAccelerators::Type AskedAccelerator() const {return itsAccelAsked;}
    void AskAccelerator(SCFAccelerators::Type t) {itsAccelAsked=t;}
    //! The caller's observer (may be empty): a kind composes it behind \c KeepingLastRow or its own detectors.
    const RowObserver& IterationObserver() const [[clang::lifetimebound]] {return itsObserver;}
    //! Record \c PrepareRestart's judgement (or a session's moved carry) for \c RestartedFrom.
    void RecordRestart(RestartSummary r) {itsRestartedFrom=std::move(r);}
    //! Record the stage's smearing for \c StateSmearing (each stage, as it starts iterating).
    void RecordSmearing(const Smearing& s) {itsLastSmearing=s;}
    //! The proof's m(r): the one \c tCalculation::KeepStageDensity kept; throws when no stage has kept one.
    const DifferentiableFunction<double>& ProofSpinDensity() const [[clang::lifetimebound]] final;
    //!@}

    //! The control handed to \c Control (null when none was): a SESSION that adopts this calculation as its first point hands the same
    //! control to every point it builds (lane G 2026-12-12, OpenWork "Run control" remainder 2), so the front end's stop reaches them all.
    const std::shared_ptr<RunControl>& GetControl() const [[clang::lifetimebound]] {return itsControl;}
    //! \brief THE POLL each kind installs on its SCF iterator (\c SetBoundaryHook), beside its observer, wherever it builds one.  It
    //! applies the commands that arrived (threads, a checkpoint) and answers TRUE to end the SCF there (stop, save-and-stop; and at once
    //! once stopped).  The meaning of every command lives here, in the policy layer; the iterator only stops.
    std::function<bool(size_t)> RunControlHook();
    //! \brief THE SAME POLL AT A BOUNDARY OUTSIDE AN SCF (OpenWork §3H "A queued runctl stop was not applied ...", lane A 2026-12-17): a
    //! kind calls it where it works for minutes with no SCF iteration ending -- the solid's grid pilot, between its audit and its rebuild
    //! (LiCoO2 PBE+U k222: ~280 s with no boundary; a stop queued there on Si k222 was never applied, the run finished and dropped it).
    //! \a at says where, for the console line and the report ("between the grid pilot's rounds (round 0, before its audit)").  It applies
    //! the commands as \c RunControlHook does (a save writes the state the kind holds at that point) and answers TRUE to stop there.
    bool PollRunControl(const std::string& at);

    //! \name THE RESTORED START'S PULAY POLICY (OpenWork §3, 2026-10-29; moved out of the SCF library into this layer 2026-11-19, R4.1)
    //!@{
    //! \brief The kind just built its iterator: \a atSavedState = it was seeded \c SeedRole::AtSavedState (an exact resume, or a
    //! warm restore policy RestoredStart starts there).  Called at EVERY construction, so the bit always describes the iterator the kind holds (a stage 0
    //! rebuilt from the seed, or a conditioning restart, is not a resume).
    void SeededIterator(bool atSavedState) {itsAtSavedStatePending=atSavedState;}
    //! \brief THE ITERATOR'S START, decided ONCE per construction, every kind alike (OOD-SOLID V-FACADE-HOIST (7)): files the seed (doc/
    //! OpenWork.md "The run report never files the SEED a run took": `seed` one level into the kind's scope, \a role's name -- Guess,
    //! AtSavedState, WorkingDensity, Adopted -- and, when \a restored (the seed IS the state \c RestartedFrom judged, not a pilot's or a
    //! stage's carry), `restoredFrom`) and remembers a start at the saved state for the first iterate (\c SeededIterator).  A Guess's strategy and
    //! per-site facts are filed by the seed itself, inside the same `seed` scope its caller opens.  Answers \a role, which the kind hands
    //! its iterator: the role filed is the role run.
    SCFIterator::SeedRole StartIterator(SCFIterator::SeedRole role, bool restored);
    //! The role a carried or restored D starts as: an exact resume when the start is one (\c StartExact), else a working density.
    SCFIterator::SeedRole CarriedRole() const
    {
        return StartExact() ? SCFIterator::SeedRole::AtSavedState : SCFIterator::SeedRole::WorkingDensity;
    }
    //! \brief THE RULE (qchem.SCFRecipe \c ChooseRestoredPulay): the FIRST Iterate of an iterator that starts at its saved state starts its
    //! Pulay history at once (pulayStart -> 0) when the mixer, as \a resolved by the stage policy (\c ResolveStageMixer), keeps one; a STATED
    //! start (\a params, as the caller stated them) wins, with a warning (user ruling 2026-11-19).  Answers the params to iterate: \a resolved,
    //! with start 0 when the rule fires.  Files policy row RestoredPulayStart.  Consumes the bit.
    //! WHY A CALL AT EACH KIND'S ITERATE SITE, NOT ONE IN \c ConvergeStage: the rule needs the params AS ITERATED and RESOLVED -- each
    //! kind transforms them inside \c RunStage (the solid's recipe knobs and restored step, every kind's degenerate-level fill), and
    //! each kind resolves \c Mixing::Auto against its own G space and its stage's accelerator.  Applied earlier, Auto's resolution would
    //! write start 5 back and the recipe would record a spurious deviation.
    SCFParams RestoredStartMixing(const SCFParams& params, const SCFParams& resolved);
    //!@}

    //! \name THE LAST ITERATE (V-FACADE-HOIST (a), controller's facade survey 2026-11-25): every kind keeps its last iteration's row,
    //! whether or not a caller observes, so a run that misses its gates says by how much (\c LastIterateGates, in \c MakeFailure) and a
    //! saved state records the residual it was saved at (\c RecordResidual, in \c MakeStateSummary; without it every restart printed
    //! "saved residual not recorded").  It lived in the molecule and the solid only; the atom kept none.
    //!@{
    //! The observer a kind hands its iterator: it keeps the row here, then calls \a forward (the caller's own, may be empty).  A kind that
    //! needs the row for its own detectors (the solid's) calls \c KeepLastRow from its own observer instead.
    RowObserver KeepingLastRow(RowObserver forward);
    void KeepLastRow(const SCFIterator::IterationRow& row) {itsLastRow=row; itsUsageHistory.Add(row);}
    void ForgetLastRow() {itsLastRow.reset(); itsUsageHistory.Clear();}   //!< a new iterator: its rows, not the previous one's
    //! THE BASIS USAGE (CleanCode D-EMITAT-LOOP): files \c scf.basisUsage.usage (the last iterate's, full precision) and
    //! \c scf.basisUsage.usageHistory (the kept rows', policy \c BasisUsageHistory) from the rows this SCF delivered, at the caller's
    //! cursor -- where its SCF ends, beside \c ReportResult, and like it ONE LEVEL IN under the \c scf that produced it
    //! (D-REPORT-TREE-REVIEW, controller 2026-12-03).  The rows are then forgotten: a later stage files its own.
    void ReportBasisUsage();
    //! THE BASIS'S FUNCTIONS (CleanCode D-USAGE-LABELS): the wave function's block labels (\c tSCFIterator::MakeBasisLabels), filed ONCE
    //! as \c basis.functions where the basis is built (the build run, right after the iterator exists), each centre mapped onto
    //! \c StateStructure()'s sites (index, element).  They describe the BASIS, not an SCF (controller 2026-12-03): the usage blocks of
    //! every later SCF key into them by block name and index.  A block that names no functions is filed \c "none".
    void ReportBasisFunctions(const WaveFunction::BasisLabels& labels);
    //! The last iterate's row for \c ReportResult's \c gates; null before any iteration.
    const SCFIterator::IterationRow* LastRow() const {return itsLastRow ? &*itsLastRow : nullptr;}
    //! "; the last iterate: <every gated cell, met or missed>" for a failure's details, or "" before any iteration.
    std::string LastIterateGates() const;
    //! The saved state's residual: the last row's [F,D] and the cell titled \a densityLabel (the Hamiltonian's \c DeltaRhoLabel).
    //! Leaves the summary's NaNs (unmeasured) before any iteration.
    void RecordResidual(StateSummary& s, const std::string& densityLabel) const;
    //!@}

    //! \name THE RUN'S ITERATOR AND THE STAGE TAIL EVERY KIND RUNS ON IT (OOD-SOLID V-CALC-IMP step D, lane B 2026-12-15; the user's
    //! N ruling 2026-12-15 names the target)
    //! The iterator is OWNED here, through its scalar-free face (\c SCFIterator::SCFIterator): placement N's iterator half, which needs no
    //! hub change.  \c tCalculation<T>::AdoptIterator builds and adopts it (the typed view \c Iterator() is the same object); the Hamiltonian
    //! it points at waits for its own non-template base (the hub ruling "(b) All six").  What every kind did on it alike now lives here.
    //!@{
    //! The run's iterator; null before the first \c tCalculation::AdoptIterator and after \c AdoptHamiltonian or \c TearDownGraph.
    SCFIterator::SCFIterator* IteratorFace() const {return itsScf.get();}
    //! Wire the run's iterator to this calculation: \a observer (a kind's, which keeps the last row: \c WireIteratorToCaller's, or the
    //! solid's detectors) and the run-control poll (\c RunControlHook) at each iteration's end -- a pilot's re-convergences too.
    void WireIterator(RowObserver observer);
    //! The plain wiring (the atom, the molecule): a fresh last-row record, kept behind the caller's observer (\c IterationObserver).
    void WireIteratorToCaller();
    //! \brief ONE STAGE'S ITERATE, every kind: \a resolved = \a params with the mixer the kind's stage policy resolved (never \c Auto:
    //! qchem.SCFRecipe \c ResolveStageMixer), the off-manifold watch armed when \a restoredStage (\c WatchOffManifold), the exact-resume
    //! Pulay rule (\c RestoredStartMixing), \c Iterate, the stage's own count (\c CountStageIterations), then the stage's policy rows (GDM
    //! energy floor, [F,D] floor, symmetry health).  Answers \c Iterate's.  THROWS with no iterator (a broken invariant).  It does NOT go
    //! cold: a stage the watch stopped files its own result first, and the kind then calls \c GoColdIfOffManifold (ONE SHAPE FOR EVERY
    //! KIND, controller 2026-12-22 under the user's ruling (c) of 2026-12-17: "scf.result is THIS SCF's own in every kind").
    bool IterateGraph(const SCFParams& params, const SCFParams& resolved, bool restoredStage);
    //! \brief THIS SCF's OWN RESULT, where its stage ended, every kind (OOD-SOLID V-CALC-IMP, lane B 2026-12-23: the three kinds each passed
    //! the same five facts to \c ReportResult): the iterator's \c Converged, the stage's own count (\c GraphIterations, as \c IterateGraph left
    //! it), the stage density's charge (\c ProofCharge), the iterator's energy terms and the last row, then \c ReportBasisUsage.  \a energyTarget
    //! is the eps target the Hartree mesh-charge energy is judged against (0 = none stated).  Call after the kind has kept the stage's density
    //! (\c tCalculation::KeepStageDensity); THROWS with no density or no iterator (a broken invariant, as \c ProofCharge).
    void ReportStageResult(double energyTarget=0.0);
    //! \name POLICY RestoredOffDirectMinManifold, ONE WATCH FOR EVERY KIND (OpenWork 3A [G2][G7]; user ruling 2026-12-16, "(A) go with the
    //! cold recipe.  Follow the data."; hoisted from the solid by lane B 2026-12-20, controller: "The rule itself is kind-neutral: a restored
    //! D outside GDM's manifold starts cold").  A restored kT = 0 density whose fill left GDM's integer-occupation manifold (a shared partly
    //! filled degenerate level: LiCoO2's raised-raster restore, an O2 Shared fill) cannot use GDM's warm start: the Ladder retreats to DIIS,
    //! which beside a linear step limit-cycled or crawled.  No reading at stage entry sees it (the shared level can first appear in a later
    //! iteration's Fock), so the watch ENDS the stage at the boundary of the iteration whose Ladder retreated (the accelerator's read-only
    //! fact, \c RetreatedOffDirectMin: only a Ladder reports one), and a NEW stage starts on the COLD recipe (accelerator Null, the Auto
    //! mixer's Pulay on D) from the stopped stage's density.  MEASURED (lane S 2026-12-16): LiCoO2 PBE k222 Ladder not converged at 80,
    //! cold 47; GPW_SiBox Γ Unfolded 56 -> 44, Finite 41 -> 35, GPW_Al Γ 92 -> 59 iterations in all, the energies unmoved.
    //!@{
    //! Arm the watch on the built iterator, composed with run control (\c RunControlHook), when \a restoredStage and \a kT = 0; otherwise
    //! the plain run-control poll stands.  Call after the iterator is wired, before its \c Iterate.
    void WatchOffManifold(bool restoredStage, double kT);
    //! After the stage's own result (its \c IterateGraph and the kind's \c ReportResult): did the watch stop it?  If so, file the row (and the stopped stage's `restoredStageStopped` health),
    //! count its iterations as stopped (\c CountStoppedStageIterations), and run the kind's cold stage (\c RunColdStage) on \a recipe's cold
    //! knobs at \a params (the run's NMaxIter held over both stages).  Answers the cold stage's convergence, or nullopt when nothing stopped.
    std::optional<bool> GoColdIfOffManifold(SCFRecipe recipe, const SCFParams& params);
    //! THE KIND'S COLD STAGE: a new graph on accelerator Null from the stopped stage's density, iterated at \a cold (its \a deviations
    //! reported beside the recipe), \a why its hand-off line, run as a FULL stage that files its own recipe and result (the iterations
    //! THIS SCF ran; the stopped stage's are a share of the run's count, \c CountStoppedStageIterations).  Answers whether it converged.
    virtual bool RunColdStage(const SCFParams& cold, std::vector<std::string> deviations, const std::string& why) = 0;
    //! The graph's start is a RESTORED state (\c KeepGraphStart of an \c ArmStart): the atom's and the molecule's \a restoredStage (the
    //! solid keeps its own stage's, set where its stage is built).
    bool GraphStartRestored() const {return itsGraphStartRestored;}
    //!@}
    //! The stage's symmetry health, after its \c Iterate: policies DegenerateIntegerFill (a degenerate level its first fill split by integers:
    //! warn + advise) and FlatDirection (that stage stopped unconverged: the energy it may still be off by).  \c IterateGraph calls it.
    void ReportStageSymmetryHealth();
    //! \brief The failure the iterator shows, the atom's and the molecule's detectors: EMPTY when it converged; with none built, "no SCF
    //! has run"; else its refusal of a broken first energy (\c UnphysicalStop), or a run out of \a iterations (the kind's count: a pilot's
    //! re-convergences included) with the last iterate's gates.
    std::optional<SCFFailure> IteratorFailure(size_t iterations) const;
    //! \brief THE RUN'S SCF ITERATIONS, every kind (V-CALC-IMP step E, lane B 2026-12-16; the solid's since the user's ruling 2026-12-17,
    //! "(a) count them, same as atom and molecule"): the stage's own (\c IterateGraph sets them to its iterator's count), a stage a policy
    //! stopped before it (RestoredOffDirectMinManifold, \c CountStoppedStageIterations), and a pilot's re-convergences (\c CountPilotIterations), so the count
    //! is the run's, a pilot's included.  A fixed-D audit or a climb is not an iteration.  \c ReportRunSCF files the shares.
    struct SCFIterationShares
    {
        size_t stage   = 0;   //!< the final stage's own
        size_t stopped = 0;   //!< a stage a policy stopped and replaced (0: none)
        size_t pilot   = 0;   //!< a grid pilot's re-convergences (0: none)
        size_t Total() const {return stage+stopped+pilot;}
    };
    size_t GraphIterations() const {return itsIterations.Total();}
    void CountStageIterations(size_t n) {itsIterations=SCFIterationShares{.stage=n};}   //!< a NEW stage's own: the shares restart
    void CountPilotIterations(size_t n) {itsIterations.pilot+=n;}   //!< a pilot's re-convergences, beside the stage's own
    //! A stage a policy STOPPED and replaced by a new one (the solid's RestoredOffDirectMinManifold), beside the new stage's own: one rule
    //! with a pilot's re-convergences, which count a stopped round too (user ruling 2026-12-17 via the controller, the odd-man-out notes).
    void CountStoppedStageIterations(size_t n) {itsIterations.stopped+=n;}
    //! The shares as they stand, and putting them back: a pilot that re-converges through the kind's own stage (the solid's) restores the
    //! stage it started from, then adds its re-convergences.
    SCFIterationShares IterationShares() const {return itsIterations;}
    void RestoreIterationShares(const SCFIterationShares& s) {itsIterations=s;}
    //! \brief THE RUN'S SCF RECORD, filed ONCE where a run ends, every kind alike (user ruling 2026-12-17 on lane B's option (c): "I agree with
    //! you, (c) looks the best."): a section \c scfTotal at the caller's cursor with \c converged, \c iterations (the run's total,
    //! \c GraphIterations), the shares beside it when nonzero (\c pilotIterations, \c stoppedStageIterations), and the ANSWER's \c Etot
    //! (\c Esigma0 beside it on a smeared run).  Each SCF files its OWN \c scf.result where it ran (\c ReportResult); this is the one place
    //! the run's total lives.  Where the total is not the final stage's own, one console line says how it adds up.  The run ends in
    //! \c Converge, a kind's \c Restart and a session's point.
    void ReportRunSCF() const;
    //!@}

    //! \name THE STANDING GRAPH (every kind; OOD-SOLID V-CALC-IMP step E open item (2), lane B 2026-12-16): a build (\c Prepare, a
    //! restore, a stage's rebuild) stands its graph up for ONE stage -- the accelerator it was asked for, the recipe, and the kT the build
    //! READ -- until it iterates.  A schedule's stage 0 runs on it only when it stands for that stage (\c GraphStandsFor); otherwise the kind
    //! rebuilds from the graph's START (the seed, or the restored state) on the stage's own settings.  Settings are fixed before iterating
    //! and change only at an SCF boundary: so a restore armed at kT 0 (the Ladder's GDM rung) never meets a smeared stage.  (Until this rule
    //! the atom and the molecule compared the accelerator alone and ran such a stage on the armed graph, leaving the Ladder's occupation
    //! guard to retreat GDM to DIIS at iteration 1; the solid compared all three but rebuilt a restored stage 0 from the SEED.)
    //!@{
    //! The graph just built stands for accelerator \a t, \a recipe and \a kT.  \a kT is EMPTY when the build read none: an atom's or a
    //! molecule's COLD graph (its accelerator is the setup's block, and no start was armed), which therefore stands at any kT.
    void StandGraph(SCFAccelerators::Type t, SCFRecipe recipe, std::optional<double> kT) {itsStanding=StandingGraph{t, recipe, kT};}
    bool GraphStands() const {return itsStanding.has_value();}   //!< a graph stands and nothing has iterated on it
    //! THE RULE: the standing graph was built for a stage on \a t, \a recipe and \a kT (a build that read no kT matches any).
    bool GraphStandsFor(SCFAccelerators::Type t, SCFRecipe recipe, double kT) const
    {
        return itsStanding && itsStanding->accelerator==t && itsStanding->recipe==recipe && (!itsStanding->kT || *itsStanding->kT==kT);
    }
    void DropStandingGraph() {itsStanding.reset();}   //!< it iterated, or a stage 0 it does not stand for rebuilds
    //! The stage about to run takes the standing graph: TRUE once (it builds nothing), FALSE after (it builds its own).
    bool TakeStandingGraph() {return std::exchange(itsStanding, std::nullopt).has_value();}
    //! \brief THE STAGE-0 DECISION, on both doors (a schedule's \c EnterStage, and the single-stage \c ConvergeStage: \c Converge(),
    //! \c Restart).  FALSE when no graph stands (it iterated: the kind carries the density reached).  Else TRUE: the standing graph runs
    //! \a stage as it is when it was built for it, or is first rebuilt from its start for it (the kind's \c RebuildFromGraphStart).
    bool StandOrRebuild(const SCFStage& stage)
    {
        if (!GraphStands()) return false;
        if (!GraphStandsFor(stage.accelerator, stage.recipe, stage.params.SmearingkT)) RebuildFromGraphStart(stage);
        return true;
    }
    //! The single-stage door states no accelerator or recipe: the asked accelerator and the standing graph's own recipe, at \a params' kT.
    void StandOrRebuild(const SCFParams& params)
    {
        if (GraphStands()) (void)StandOrRebuild(SCFStage{.params=params, .accelerator=AskedAccelerator(), .recipe=itsStanding->recipe});
    }
    //! \brief The kind's half of a rebuild from the graph's START for \a stage, nothing having iterated: the same seed, or the same
    //! restored state (exact as it was judged), with the start's rules at the stage's own settings.  The atom and the molecule re-arm the
    //! start and drop the standing graph (\c RunStage builds); the solid builds the stage.
    virtual void RebuildFromGraphStart(const SCFStage& stage) = 0;
    //!@}

    //! \name THE START (OOD-SOLID V-CALC-IMP §C/§D, lane B 2026-12-15): what every kind that starts a graph from a D tracks beside it.
    //! The D itself is typed, so a RESTORED one is \c tCalculation's (\c RestoreStart, \c TakeRestoredStart) and a handed-on density the
    //! kind's; THIS is the T-free half: whether the start is an EXACT RESUME, the same bit kept with the graph's start (so a first
    //! stage that rebuilds on another accelerator returns to it), and the one-shot rule that starts a Ladder on its GDM rung.
    //!@{
    //! \brief THE RESTORED START'S RUNG, ONE RULE FOR EVERY KIND (OOD-SOLID V-FACADE-HOIST (3); controller 2026-12-19 from the user's
    //! 2026-12-17 "no odd man out across kinds"): does a start from a converged density (a restore, a pilot's re-convergence on raised grids,
    //! a linear-response re-convergence) enter a Ladder at its GDM rung?  YES for a SAME-GEOMETRY start at kT = 0, exact or warm (user
    //! 2026-10-21, OpenWork §3 "Ladder restart starts on the DIIS+Kerker rung"; widened to warm starts by the user's ruling of 2026-12-16 on
    //! OpenWork §3H, "(a)"; CLAUDE.md: "All same geometry restarts should either use GDM accelerator, or a DIIS->GDM ladder").  NO after an
    //! atom MOVED (the guidelines after a move are work in progress), and NO at kT > 0 (a smeared stage restored from an integer state hands
    //! GDM an idempotent D', which it minimises at integer occupations, never applying the smearing: Si k222 kT 0.02, 6 mHa off).  Files the
    //! decision as policy row \c RestoredStartRung.  Until 2026-12-19 the solid armed the rung at kT = 0 for ANY start, moved atoms included,
    //! with no physics reason recorded; no test exercises a solid restore at moved atoms (short, long, panel, nightly), so the alignment moved
    //! no number.  (A restored D that then LEAVES GDM's manifold is policy \c RestoredOffDirectMinManifold's, SolidCalculation::RunStage.)
    static bool RestoredStartOnGDM(bool sameGeometry, double kT);
    //! \brief A RESTORE'S SAVED GDM HISTORY (OpenWork [G7], user ruling 2026-12-23): kept beside the restored start, with what the
    //! restore judged (\a judged: exact, the displacement) and the \a kT it was judged at.  The FIRST restored stage's accelerator is offered it, once (\c AdoptStartHistory).
    void ArmStartHistory(const SavedState& state, const RestartSummary& judged, double kT);
    //! \brief A RESTORED stage at \a kT about to build an accelerator of type \a t (the run's stated options \a asked): policy
    //! RestoredGDMHistory judges the saved history on its own merits, BEFORE the stage's direction is chosen (the direction follows
    //! the answer, \c ChooseStageGDMDirection), and answers the KEPT history (nullopt: dropped, absent, or no restore armed).  Consumes
    //! the armed history: asked once per restore.
    std::optional<SCFAccelerators::GDMHistory> KeepStartHistory(const AcceleratorOptions& asked, SCFAccelerators::Type t, double kT);
    //! The accelerator \a a just built for that stage takes the \a kept history (\c KeepStartHistory); THROWS if it refuses one the
    //! policy kept (the direction rule gave it L-BFGS, so it must take it).
    static void AdoptStartHistory(SCFAccelerators::SCFAccelerator& a, const std::optional<SCFAccelerators::GDMHistory>& kept);
    //! What a stage starts from, as the direction rule reads it: known when the stage is built, never from its iterations.
    enum class StageStart
    {
        Fresh,      //!< a seed, or a density carried on the same run
        Restored,   //!< a saved state
        PilotRound  //!< the kind's grid pilot rebuilt the point on the grids it changed and re-converges the D it audited
    };
    //! \brief THE STAGE'S GDM DIRECTION, ONE RULE FOR EVERY KIND (user rulings 2026-12-23, option (c) "L-BFGS cold, PR-CG warm", and
    //! 2026-12-24, "Yes, use L-BFGS" for a restore that keeps its saved history; 2026-12-26, "Yes, L-BFGS" for a pilot round; via the
    //! controller, OpenWork row 413 and [G7]): a COLD or carried stage's GDM (standalone, and the Ladder's rung) searches with L-BFGS x
    //! Joint; so does a grid PILOT'S ROUND, which starts with no history; a RESTORED stage (a state file, on any grid) whose saved GDM
    //! history policy RestoredGDMHistory KEPT (\a historyKept) with L-BFGS x Joint; any other restored stage with PR-CG x Joint.  A direction or
    //! partition the run STATES (\a asked's \c gdm / \c ladder.gdm) always wins.  Sets them in \a p for the accelerator about to be
    //! built (type \a t) and files policy row \c StageGDMDirection, naming the branch, when that accelerator has a GDM (GDM, the Ladder).
    static void ChooseStageGDMDirection(SCFAccelerators::AcceleratorParams& p, StageStart start, bool historyKept, const AcceleratorOptions& asked,
                                        SCFAccelerators::Type t);
    //! The partition every stage's GDM runs unless the run states one (user ruling 2026-12-23, option (c): Joint in every branch).  ONE
    //! constant read by \c ChooseStageGDMDirection (which sets it) and \c KeepStartHistory (which judges a saved history against the
    //! partition the stage WILL run, so a PerBlock saver restored with nothing stated is dropped, not kept and then refused per space).
    static constexpr SCFAccelerators::GDMParams::Partition StageGDMPartition=SCFAccelerators::GDMParams::Partition::Joint;
    //! A RESTORED start is set: \a exact = an exact resume, \a sameGeometry = no atom moved since the state was saved (an exact resume
    //! always).  A Ladder (\a t) built from it enters at its GDM rung when \c RestoredStartOnGDM says so.
    void ArmStart(bool exact, bool sameGeometry, double kT, SCFAccelerators::Type t);
    bool StartExact() const {return itsStartExact;}   //!< the start the next \c BuildGraph consumes is an exact resume
    //! A new start that is not a resume (a stage's carried density).
    void StartNotExact() {itsStartExact=false; itsStartSameGeometry=false; itsStart=StageStart::Fresh;}
    //! A new start that is a pilot's round (\c StageStart::PilotRound): the audited density on the grids the pilot changed.
    void StartPilotRound() {StartNotExact(); itsStart=StageStart::PilotRound;}
    //! The iterator was built from the start: its exactness is kept with the graph's start until the graph iterates.
    void KeepGraphStart()
    {
        itsGraphStartExact=itsStartExact; itsGraphStartSameGeometry=itsStartSameGeometry; itsGraphStartRestored=itsStart==StageStart::Restored;
        itsStartExact=false; itsStartSameGeometry=false; itsStart=StageStart::Fresh;
    }
    //! A first stage rebuilds on another accelerator \a t from the graph's start: the start again, exact as it was, the rule re-armed for a
    //! restored start (a seed's start has no rung to choose).
    void ReturnToGraphStart(double kT, SCFAccelerators::Type t)
    {
        if (itsGraphStartRestored) ArmStart(itsGraphStartExact, itsGraphStartSameGeometry, kT, t);
        else                       {StartNotExact(); itsStartOnGDM=false;}
    }
    //! The accelerator about to be built (its params \a p): a Ladder starts on its GDM rung when the start armed one, ONCE.
    void ConsumeGDMStart(SCFAccelerators::AcceleratorParams& p) { if (itsStartOnGDM) { p.ladderStartOnGDM=true; itsStartOnGDM=false; } }
    //! \brief THE GRAPH'S ACCELERATOR, as the atom and the molecule build it (OOD-SOLID V-FACADE-HOIST (7)): \a params (the setup's
    //! resolved block) with the start's GDM rung (\c ConsumeGDMStart) and the stage's GDM direction (\c ChooseStageGDMDirection over the
    //! block as \a asked), of the asked type (\c AskedAccelerator: the setup's, or the stage's),
    //! filed as one `accelerators` row (THE RUN REPORT: one row per accelerator built, its Ladder rungs one level further in).  Adopted
    //! with its iterator (\c tCalculation::AdoptIterator).
    std::unique_ptr<SCFAccelerators::SCFAccelerator> MakeGraphAccelerator(SCFAccelerators::AcceleratorParams params,
                                                                           const AcceleratorOptions& asked);
    //! \brief THE RESTORE SKELETON's per-kind steps (OOD-SOLID V-FACADE-HOIST (3)): what a kind's \c PrepareRestart or \c ViewState
    //! hands \c RestoreSkeleton.  The kind keeps what is its own: how a state file is read (a solid refuses another kind's file), how its
    //! setup takes a saved state's sizing (its grids are its own: a mesh, the atom grids, the rasters), and the build itself.
    struct RestoreSteps
    {
        std::string tag;          //!< the restart's console prefix ("[molecule restart] "): the read refusal and the adoption line
        std::string refusedTag;   //!< the policy refusal's prefix ("[molecule restart]", "[molecule view]")
        bool        view = false; //!< a VIEW: silent on a read refusal, the adoption recorded as `adopted` (a view runs no SCF, so no policy row)
        std::function<Outcome<SavedState, RestartRefusal>(const std::string&)> read;   //!< \c ReadState, or the kind's own reader
        //! The kind's \c SizedBySavedState on its own setup: TRUE when the setup took the saved state's sizing (\a why says which).
        std::function<bool(const SavedState&, std::string& why)> adopt;
        std::string adoptRow;      //!< a restart's policy row naming the adoption ("RestartAdoptsMesh")
        std::string adoptDecided;  //!< ...and what it decided
    };
    //! \brief THE RESTORE SKELETON (OOD-SOLID V-FACADE-HOIST (3)): read the state at \a path, let the kind adopt its sizing (a restart files
    //! \a steps.adoptRow, a view records `adopted`), then hand it to \a build, the kind's own build and restore, which answers its refusal or
    //! none.  A policy that refuses to BUILD the run from a usable state (\c policy::Refused) becomes \c RestartRefusal::Why::RunRefused,
    //! printed under \a steps.refusedTag.  Static: the calculation does not exist until \a build makes it, so the kind keeps its own pointer.
    //! Answers the refusal, or none.
    static std::optional<RestartRefusal> RestoreSkeleton(const std::string& path, const RestoreSteps& steps,
                                                         const std::function<std::optional<RestartRefusal>(SavedState)>& build);
    //!@}

    //! \brief THE RUN'S TIMING BREAKDOWN (user 2026-11-22: "we used to have exactly this breakdown at end of every run"): opened when the
    //! calculation is constructed, reported at the end of each \c Converge (its share of the ledger since construction or the previous
    //! \c Converge, and its SCF iterations), unless a driver window (a geometry point, a geometry run, a deck) is open around it.
    void ReportTiming();

    //! \name THE ATTEMPT'S BOOKKEEPING, for the scalar-typed \c Result / \c ConvergeStage (V-CALC-IMP step A): the state they read
    //! and write stays private here, behind two steps.
    //!@{
    //! An SCF stage RAN (its \c RunStage answered TRUE): \c LastAttempt* may draw, and the state is checkpointed (CK-1: after every
    //! stage, converged or not, when \c saveStateTo is set; a failed write is kept for \c AttemptFailure).
    void StageRan();
    //! Why the last attempt has no answer, in \c Result's order: a run-control stop FIRST (a stopped SCF is unconverged too, but WHY
    //! is the stop, which is resumable, not the physics), then the kind's \c MakeFailure, then a checkpoint that failed to write.
    //! EMPTY when the attempt converged and its state (if asked for) was saved.
    std::optional<SCFFailure> AttemptFailure() const;
    //!@}

    //! \name WHAT EACH KIND ANSWERS for the attempt (the scalar-free part; \c tCalculation adds the typed answers)
    //!@{
    //! Why the last attempt has no answer, its detectors ranked by the kind; EMPTY when it converged.  By default the iterator's own
    //! (\c IteratorFailure over the run's count): the atom and the molecule answer that (V-FACADE-HOIST, lane B 2026-12-17: two identical
    //! bodies); the solid ranks its outcome detectors first.
    virtual std::optional<SCFFailure> MakeFailure() const {return IteratorFailure(GraphIterations());}
    //!@}

    //! \name THE STAGE'S DENSITIES, OWNED (V-CALC-IMP step F): rho(r) and m(r), built together where a stage ends
    //! (\c tCalculation::KeepStageDensity), freed with the graph (\c TearDownGraph): both read the run's basis, as the iterator does.
    //! rho(r) is owned through its scalar-free face (\c ChargeDensity::ρ); \c tCalculation<T> keeps the typed view, as for the Hamiltonian.
    //!@{
    //! Whether a stage left its density here, over a live graph (the solid hands it to its next stage, \c ReleaseStageDensity).
    //! \c AttemptLeftDensity adds "and an SCF ran".
    bool HoldsDensity() const {return itsDensity && itsScf;}
    bool AttemptLeftDensity() const override {return itsAttempted && HoldsDensity();}
    //! The proof's electron count: the stage density's.  THROWS with no density (a broken invariant: a \c Converged is minted beside one).
    double          ProofCharge()      const;
    //! The proof's energy terms: the run's iterator's.  THROWS with no iterator (a broken invariant, as \c ProofCharge).
    EnergyBreakdown ProofEnergyTerms() const;
    //!@}
private:
    //! Take ownership of \a a and hand the previous accelerator BACK, so the caller frees it after the iterator that points at it
    //! (\c tCalculation::AdoptIterator).  Private: only the graph calls swap it.
    std::unique_ptr<SCFAccelerators::SCFAccelerator> SwapAccelerator(std::unique_ptr<SCFAccelerators::SCFAccelerator> a)
    {
        std::swap(itsAccel, a);
        return a;
    }
    //! \name THE RUN'S GRAPH, OWNED (OOD-SOLID V-CALC-IMP placement N): the Hamiltonian, the iterator over it, the accelerator it drives.
    //! One owner and ONE ORDER for every kind.  The iterator (and its wave function) holds raw pointers to the Hamiltonian and the
    //! accelerator, so an iterator always dies BEFORE what it points at: a new Hamiltonian first frees the iterator over the old one; a new
    //! accelerator is freed only after the iterator over the old one; \c TearDownGraph frees iterator, Hamiltonian, accelerator, in that
    //! order (and so does a plain destruction: see the members' order).  PRIVATE: only \c tCalculation<T>'s typed calls reach them, which
    //! keep its typed views in step.
    //!@{
    //! Take ownership of the run's Hamiltonian.  The iterator over the previous one dies FIRST.
    void AdoptHamiltonian(std::unique_ptr<Hamiltonian::Hamiltonian> h);
    //! Adopt \a accel and the iterator \a make builds over it; \a handOff (if any) runs while the previous iterator is still alive, then
    //! the previous iterator dies, then the accelerator it pointed at.  THROWS when no Hamiltonian is adopted (a broken invariant).
    void AdoptIterator(std::unique_ptr<SCFAccelerators::SCFAccelerator> accel,
                       const std::function<std::unique_ptr<SCFIterator::SCFIterator>(SCFAccelerators::SCFAccelerator*)>& make,
                       const std::function<void()>& handOff);
    void TearDownGraph();   //!< iterator, Hamiltonian, accelerator, in that order; then the stage's densities
    //! \brief Take ownership of the run's BASIS (OOD-SOLID V-CALC-IMP; the user's ruling of 2026-12-16 on the basis handle, "4. (b) this looks
    //! similar to the recent Hamiltonian base question"), replacing the previous one (\a b null: dropped).  The frames on the old basis are
    //! forgotten with it.  THROWS while a graph or a stage density stands (they point at the basis): the kind tears the graph down first
    //! (\c TearDownGraph), a broken invariant otherwise.
    void AdoptBasis(std::unique_ptr<BasisSet::BasisSet> b);
    //!@}
    //! \brief THE STAGE'S m(r), BUILT WHERE THE STAGE'S DENSITY IS (V-CALC-IMP step B; CLAUDE.md "lazy caching only for what never
    //! changes", 2026-11-07): \c tCalculation::KeepStageDensity calls it as it takes rho(r) out of \a wf, so \c ProofSpinDensity is a pure
    //! read of the same attempt's field.  The wave function's m(r) under the POLARIZED subgroup, the ZERO FIELD under imposed SU(2) (a
    //! field, not an absence).  It replaced a lazy, \c mutable build on the first ask in the atom and the solid: measured on the short
    //! tier's largest solid (GPW_MnO k222, serial) the build is 0.4 ms against a 19.4 s one-iteration stage, with no RSS change.
    template <class T> void KeepSpinDensity(const WaveFunction::tWaveFunction<T>& wf, const char* who)
    {
        if (wf.GetSpinGroup()==SpinGroup::Polarized) itsSpinDensity=OwnDifferentiable(wf.GetSpinDensity(), who);
        else                                         itsSpinDensity=std::make_unique<ZeroField>();
    }
    //! The lazily built frames: \c mutable because \c Frames() is a cached \c Get on a const calculation (a pure function of the basis
    //! and the choice, CLAUDE.md "lazy caching only for what never changes"; \c ForgetFrames is the one invalidation, at a basis reset).
    //! Holds its own shares of the spectrum, so it may outlive the basis it was built on.
    //! THE RUN'S BASIS, OWNED (see \c AdoptBasis; \c tCalculation::BasisView is its typed view).  Declared BEFORE everything built on it
    //! (the frames, the graph, the stage's densities), so a plain destruction frees them first and the basis last.
    std::unique_ptr<BasisSet::BasisSet> itsBasis;
    mutable std::unique_ptr<const Blocked_LASolver> itsFrames;
    mutable std::shared_ptr<const NearNullSubspace> itsNearNullTrace;   //!< see \c NearNullTrace (a pure function of the basis; reset with the frames)
    mutable bool itsNearNullTraceAsked=false;                           //!< \c NearNullTrace has decided for this basis (its row is out)
    std::optional<SCFIterator::IterationRow> itsLastRow;   //!< see \c KeepingLastRow
    policy::BasisUsageHistory                itsUsageHistory;   //!< every row's basis usage, under its cap (\c ReportBasisUsage)
    bool itsAtSavedStatePending=false;   //!< see \c SeededIterator
    bool itsStartExact=false;           //!< see \c ArmStart
    bool itsGraphStartExact=false;      //!< see \c KeepGraphStart
    bool itsStartSameGeometry=false;    //!< see \c ArmStart: no atom moved since the state was saved
    bool itsGraphStartSameGeometry=false;   //!< see \c KeepGraphStart
    bool itsStartOnGDM=false;           //!< see \c ArmStart / \c ConsumeGDMStart
    StageStart itsStart=StageStart::Fresh;   //!< what the next graph starts from: \c ArmStart, \c StartPilotRound or \c StartNotExact
    bool itsGraphStartRestored=false;   //!< see \c KeepGraphStart; cleared by every \c StartIterator (a new graph), set by its restore
    std::optional<SCFAccelerators::GDMHistory> itsStartHistory;   //!< see \c ArmStartHistory
    policy::GDMHistoryInputs                   itsStartHistoryIn;  //!< ...and what the restore judged
    bool                                       itsStartHistoryArmed=false;   //!< a restore armed it (a cold run's stages are asked nothing)
    std::optional<size_t> itsRetreatStopAt;   //!< the iteration whose boundary the off-manifold watch stopped at (\c WatchOffManifold)
    //! What the standing graph was built for (see \c StandGraph); empty once it iterated or was dropped.
    struct StandingGraph { SCFAccelerators::Type accelerator; SCFRecipe recipe; std::optional<double> kT; };
    std::optional<StandingGraph> itsStanding;
    SCFIterationShares itsIterations;   //!< see \c GraphIterations
    std::string itsSaveFailure;          //!< the last \c Checkpoint's failure ("" after a save that succeeded); see \c Checkpoint
    std::shared_ptr<RunControl> itsControl;   //!< see \c Control (null = the process's default, if any)
    std::optional<std::string>  itsStopped;   //!< set by a run-control stop: what stopped it, at which iteration, where the state went
    //! One command, \a at a boundary (\a iteration: the SCF iteration it ended, none outside an SCF); TRUE = stop.
    bool ApplyRunCommand(const RunCommand& c, const std::string& at, std::optional<size_t> iteration);
    //! Every command \a control has, applied \a at one boundary (the body \c RunControlHook and \c PollRunControl share); TRUE = stop.
    bool ApplyRunCommands(const std::string& at, std::optional<size_t> iteration);
    report::TimingWindow itsTiming{"calculation", /*driver*/false, policy::RunTimingGroups()};
    size_t               itsTimedIterations=0;   //!< GraphIterations() at the previous report
    bool itsAttempted=false;   //!< an SCF stage has run (\c ConvergeStage, \c RunStage answered TRUE): \c LastAttempt* may draw
    // THE GRAPH, in its destruction order reversed: a plain destruction frees the iterator, then the Hamiltonian, then the accelerator.
    std::unique_ptr<SCFAccelerators::SCFAccelerator> itsAccel;   //!< see \c Accelerator
    std::unique_ptr<Hamiltonian::Hamiltonian>        itsHam;     //!< the run's Hamiltonian (\c tCalculation::Ham is its typed view)
    std::unique_ptr<SCFIterator::SCFIterator>        itsScf;     //!< see \c IteratorFace
    SCFAccelerators::Type          itsAccelAsked=SCFAccelerators::Type::Auto;   //!< see \c AskedAccelerator
    RowObserver                    itsObserver;        //!< see \c OnIteration (may be empty)
    std::optional<RestartSummary>  itsRestartedFrom;   //!< see \c RestartedFrom
    Smearing                       itsLastSmearing;    //!< see \c StateSmearing
    std::unique_ptr<const DifferentiableFunction<double>> itsSpinDensity;   //!< see \c KeepSpinDensity
    std::unique_ptr<ChargeDensity::ρ>                     itsDensity;       //!< see \c HoldsDensity (\c tCalculation::StageDensity is its typed view)
};

template <class T> class tCalculation : public virtual CalculationImp
{
public:
    //! \brief PROOF that the SCF converged, and the only place the answers live.
    //! \warning NON-OWNING, and invalidated by the next \c Converge(): take it fresh from each attempt; do not store one across a re-run.
    class Converged
    {
    public:
        double          Energy()         const {return itsCalc->ProofEnergyTerms().GetTotalEnergy();}   //!< total energy (hartree)
        EnergyBreakdown EnergyTerms()    const {return itsCalc->ProofEnergyTerms();}
        double          TotalCharge()    const {return itsCalc->ProofCharge();}       //!< the electron count (a charge-conservation check)
        size_t          IterationCount() const {return itsCalc->GraphIterations();}   //!< the run's SCF iterations, a pilot's included
        //! \brief \f$\rho(r)\f$ of the converged state, AS A DENSITY: sample it, or ask it what it can do (its capabilities are the
        //! density's own faces, never a cast down from \c ScalarFunction).  The same lifetime as the proof.
        const ChargeDensity::tDM_CD<T>& Density() const {return itsCalc->ProofDensity();}
        //! \brief \f$m(r)=\rho_\uparrow-\rho_\downarrow\f$; on an unpolarized run the ZERO FIELD (R2), never a null or a throw.
        //!
        //! WHY (ρ, m) AND NOT (ρ↑, ρ↓).  They are the same information -- \f$\rho_\uparrow=(\rho+m)/2\f$ -- but charge and spin are the
        //! channels that BEHAVE differently: the Hartree restoring force acts on ρ alone, which is why Kerker preconditions the charge
        //! channel and has no business on the spin one.  Exposing (ρ, m) makes the physical split the obvious one, and it is what a
        //! magnetic diagnostic wants: \f$m(r)\f$ near a site, in one call.
        const DifferentiableFunction<double>& SpinDensity() const {return itsCalc->ProofSpinDensity();}
    private:
        friend class tCalculation;
        explicit Converged(const tCalculation* c) : itsCalc(c) {}
        const tCalculation* itsCalc;
    };

    //! \brief AN EDIT OF THE SETUP'S SCF SETTINGS (R10 (d), 2026-11-17): it starts from the setup's \c opts.scf and changes only
    //! the fields it names, so the setup's eps, kT and mixer survive a one-field override.  One line at the call site:
    //! \c calc.Converge([](SCFParams& p){ p.NMaxIter=60; }).  (A whole \c SCFParams in its place would reset every OTHER field to its
    //! library default -- the hazard R10 retired.)
    using SCFEdit = std::function<void(SCFParams&)>;
    //! \brief THE TEMPLATE METHOD (V-FACADE-PARITY P3): run the SETUP's SCF settings (R10: they live in \c RunOptions::scf, never in
    //! this call), edited by \a edit when one is given; checkpoint the state; answer the outcome.  Every kind's \c Converge is this one:
    //! the steps it calls are the kind's (\c RunStage) and the base's (\c Checkpoint, \c Result).  The stage's params AS RUN are what
    //! the run report's `scf` header files, so an edit is visible there.  Invalidates any \c Converged from an earlier attempt.
    Outcome<Converged, SCFFailure> Converge(const SCFEdit& edit = {});

    //! \brief RUN A SCHEDULE (V-FACADE-PARITY P4, R7): each stage in turn, every one checkpointed (\c ConvergeStage), each after the first
    //! seeded from the density the one before it reached; \a edit (R10 (d)) applies to EVERY stage's params.  The outcome is the FINAL
    //! stage's -- the honest one, since the earlier stages exist only to deliver a good starting density to it.  An empty schedule is a
    //! caller error and throws; a stage the kind cannot run as stated (a setup edit, an accelerator a molecule's setup did not admit) is
    //! REFUSED by name before it runs: the answer is an \c SCFFailure (\c StageRefused) naming the policy, and the schedule stops there.
    Outcome<Converged, SCFFailure> Converge(const std::vector<SCFStage>& schedule, const SCFEdit& edit = {});

    //! \brief The outcome of the LAST attempt (a Prepare'd run that never converged says "did not converge in 0 iterations"): the
    //! answers, or the reason there are none.  \c [[nodiscard]] via \c Outcome.
    Outcome<Converged, SCFFailure> Result() const;

    //! THE CURRENT ITERATE (\c Calculation::MakeIterateDensity), every kind alike: the run's wave function's density, an owned copy.
    //! THROWS before the first iteration (a \c Prepare'd run samples from its first observer row on).
    std::unique_ptr<ChargeDensity::ρ>               MakeIterateDensity()     const final;
    std::unique_ptr<DifferentiableFunction<double>> MakeIterateSpinDensity() const final;   //!< m(r); the zero field when unpolarized

    //! \c CalculationImp::MissingdE_dR, every kind alike (the molecule's and the solid's were the same body): \c DerivativeRefusal over
    //! the Hamiltonian's term gaps on the run's basis and \c StateStructure.
    std::vector<std::string> MissingdE_dR() const final;
    //! \brief THE POINT'S FORCE (\c CalculationImp::MakeForces), every kind with a force alike (V-PES-ISP, the molecule-force unification):
    //! the Hamiltonian refreshed ONCE at the stage's density (\c StageDensity: the D the final orbitals make, \c KeepStageDensity) with its
    //! energy-weighted W (\c MakeEnergyWeightedDensity), in \c StateStructure's atoms.  The molecule used to rebuild that D from its carry
    //! (the same orbitals, summed again) and the solid refreshed twice (\c RefreshFor runs the refresh itself).  THROWS before a Converge.
    rvec3vec_t MakeForces() const override;
    //! \brief THE ENERGY-WEIGHTED DENSITY W = Σ f ε c c† of the converged point, one block per basis block, keyed by its irrep (spin
    //! included), so Σ_blocks Tr(W S) = Σ_levels f ε: the wave function's (\c tWaveFunction::MakeEnergyWeightedDensity, user ruling
    //! 2026-12-14).  Virtual: a kind composes it as it composes its D (the solid projects its magnetic group's spin pairs).  PUBLIC, and
    //! why (CLAUDE.md: say why at the declaration): its client is the analytic force's orthonormality (Pulay) term +Tr(W ∂S/∂R) (a CP
    //! driver will supply its own W, design note §9), and the force gates read it beside the facade's other converged quantities; a
    //! cached Get would hold matrices no other client wants.  THROWS before a Converge (no wave function).
    virtual BlockedMatrix MakeEnergyWeightedDensity() const;

    //! \name THE GEOMETRY STEP (V-PES-ISP step 5b; user 2026-12-18, "1. yes, MoveOnto.  2. yes, AO default"): the previous point's density
    //! is not copied out and rebuilt, it MOVES ITSELF onto the next point's basis.  The Born-Oppenheimer driver (\c tBOSurface) is the client.
    //!@{
    //! \brief THE HAND-OVER: this converged point's density leaves it (\c ReleaseStageDensity) and its graph is torn down -- iterator,
    //! Hamiltonian, accelerator -- so the next point's Hamiltonian is never built beside this one's.  The BASIS stays: the density's blocks
    //! read it until they move.  THROWS with no stage density (before a Converge).
    std::unique_ptr<ChargeDensity::tDM_CD<T>> ReleaseForMove();
    //! \brief \a d -- the previous point's density (\c ReleaseForMove) -- moves onto THIS point's basis by \a rule (\c tDM_CD::MoveOnto),
    //! asked after this point's Hamiltonian is built, when its basis is final (the solid's build may raise a raster and rebuild its basis).
    //! REFUSED, \a d untouched, by a symmetry-changing move.
    Outcome<size_t,ChargeDensity::MoveRefusal> MoveOntoThisBasis(ChargeDensity::tDM_CD<T>& d, CarryRule rule) const;
    //! \brief THE CARRY a geometry driver hands its next point: the previous point's density, ALREADY MOVED onto the point's basis
    //! (\c MoveOntoThisBasis), the step's largest atom move (bohr) and the rule it moved by, which the point files with its restart summary.
    struct GeometryCarry
    {
        std::unique_ptr<ChargeDensity::tDM_CD<T>> density;
        double                displacement = 0.0;
        CarryRule             rule = CarryRule::AO;
    };
    //! \brief CONVERGE A GEOMETRY POINT built up to its Hamiltonian (a kind's \c MakePoint), from \a carry when given, else from the
    //! setup's seed, on \a schedule (V-PES-ISP step 3.3).  THE START RULE: a cold point runs every stage; a carried one runs the LAST
    //! stage only (its D is already past the early stages' work).  Each kind's own body; THROWS on a kind with no geometry point (the atom)
    //! and on an empty schedule.
    virtual void ConvergeFrom(std::optional<GeometryCarry> carry, const std::vector<SCFStage>& schedule);
    //!@}

protected:
    //! \brief ONE STAGE, the same steps on every kind: the kind runs it (\c RunStage), the base checkpoints it (CK-1: after every
    //! stage, converged or not, when \c saveStateTo is set) and answers it.  \c Converge runs one; a kind's own multi-stage driver (the
    //! solid's annealed schedule, its +U loop, its raster pilot) runs one per stage, so each is checkpointed alike.
    Outcome<Converged, SCFFailure> ConvergeStage(const SCFParams& params);
    //! \name THE STEPS EACH KIND TAKES (\c Converge's)
    //!@{
    //! \brief Build, iterate and report ONE SCF stage on \a params (as run: the caller's edit applied).  FALSE when it was refused
    //! before any iteration (a resource refusal): there is no new state to checkpoint, and \c Result says why.
    virtual bool RunStage(const SCFParams& params) = 0;
    //! \brief Stand up stage \a index of a schedule before it runs: stage 0 may run on what \c Prepare built; every later stage starts
    //! from the density the stage before it reached, with fresh histories.  REFUSES (\c policy::Refuse; \c Converge answers it as an
    //! \c SCFFailure) a stage the kind cannot run.
    virtual void EnterStage(const SCFStage& stage, size_t index) = 0;
    //! Apply stage \a index's setup \a edit to the kind's OWN setup and re-admit it (user ruling 2026-11-18).  No kind can carry its density
    //! onto the edited point yet, so every kind refuses, naming the edit.
    virtual void ApplySetupEdit(const SetupEdit& edit, size_t index) {RefuseSetupEdit(edit, index);}
    //! After stage \a index of \a count ran: the kind's per-stage summary line (the solid's campaign line).  Nothing by default.
    virtual void LeaveStage(size_t index, size_t count, const SCFParams& params) {(void)index; (void)count; (void)params;}
    //! After the whole schedule, or a single \c Converge (a one-stage schedule): a pilot the kind runs once, at the final stage's density
    //! (the solid's raster pilot; the molecule's mesh pilot runs inside its \c RunStage).  Nothing by default.
    virtual void FinishSchedule(const SCFParams& last) {(void)last;}
    //! \brief After EACH stage converged (user ruling 2026-12-20: every stage end), before \c LeaveStage: is the state a MINIMUM? (policy MinimumCheck, \c RunOptions::minimumCheck;
    //! doc/MinimumCheckPlan.md M3).  The molecule checks; the base files a "not checked" row only when the option is STATED true (the
    //! kind's check is not built yet), and nothing otherwise.
    virtual std::optional<policy::MinimumCheckReading> CheckMinimum(const SCFParams& params);   //!< nullopt: not checked (the row says why)
    //! \brief M4 (doc/MinimumCheckPlan.md; user ruling 2026-12-20: an internal saddle is STEPPED and the stage continues): rotate the converged
    //! orbitals along the saddle's soft direction \a r.lowest by the angle an energy line search picks, and hand that density to the next
    //! \c ConvergeStage as its start.  FALSE when the kind cannot step (nothing built for it yet: the base) or no trial lowered E; either way
    //! its policy row says so.  Called only on the FINAL stage of a schedule (an intermediate saddle warns: the next stage re-examines it).
    virtual bool StepOffSaddle(const policy::MinimumCheckReading& r, const SCFParams& params, size_t kick) {(void)r; (void)params; (void)kick; return false;}
    //! The final stage's check, and its steps off an internal saddle: at most \c MinimumCheckParams::maxKicks per stage (a named SAFETY cap).
    void CheckFinalMinimum(const SCFParams& params);
    //!@}

    //! \name THE RUN'S GRAPH, TYPED: THE HAMILTONIAN AND THE ITERATOR OVER IT (OOD-SOLID V-CALC-IMP placement N)
    //! \c CalculationImp OWNS the graph through its scalar-free faces (\c Hamiltonian::Hamiltonian, the user's ruling 2026-12-15 "(b) All
    //! six"; \c SCFIterator::SCFIterator) and keeps its ONE ORDER (see \c CalculationImp's graph calls).  This class keeps the TYPED VIEWS a
    //! kind works with, \c Ham() and \c Iterator(), set by the typed graph calls below, which forward to the owner's: no cast anywhere.
    //! The kinds call only these five, never the owner's.
    //!@{
    using ham_t = Hamiltonian::tHamiltonian<T>;
    using scf_t = SCFIterator::tSCFIterator<T>;
    using accel_t = SCFAccelerators::SCFAccelerator;
    //! Builds the kind's iterator over the ADOPTED Hamiltonian and accelerator (its seed, its role, its wave function: the kind's own).
    using MakeIterator = std::function<std::unique_ptr<scf_t>(ham_t*, accel_t*)>;
    //! What a stage hand-off carries from the iterator being replaced to the new one (the solid's MOM reference), while both are alive.
    using HandOff = std::function<void(scf_t& next, const scf_t& prev)>;
    //! The run's Hamiltonian, TYPED: a view of the one \c CalculationImp owns; null before the first \c AdoptHamiltonian and after
    //! \c TearDownGraph.  Non-const through a const calculation, as the owners always were: a const query still refreshes the terms.
    ham_t* Ham() const {return itsHamView;}
    //! The run's iterator, TYPED: a view of the one \c CalculationImp owns (\c IteratorFace); null before the first \c AdoptIterator,
    //! after \c AdoptHamiltonian and after \c TearDownGraph.
    scf_t* Iterator() const {return itsScfView;}
    //! The wave function's OCCUPIED orbitals, ascending in eigen-energy: what a molecule's and an atom's \c HOMO() / \c Orbital(i) index,
    //! each kind holding the orbital on its own sampling face.  It walks the wave function's OWN blocks (\c OrbitalBlocks), not
    //! \c StateBlocks: a DHF atom's Kramers blocks are not the irreps \c StateBlocks asks for (OpenWork row, lane B 2026-12-20).
    std::vector<std::pair<double, const Orbitals::Orbital*>> WalkOccupied() const;
    //! Take ownership of the run's Hamiltonian.  The iterator over the previous one dies FIRST, so adopt an iterator next.
    void AdoptHamiltonian(std::unique_ptr<ham_t> h);
    //! \brief Adopt the accelerator \a accel and the iterator \a make builds over (\c Ham(), \a accel).  The previous iterator and the
    //! previous accelerator stay alive until the new iterator is built and \a handOff (if any) has read the previous one; then the previous
    //! iterator dies, then the accelerator it pointed at.  THROWS when no Hamiltonian is adopted (a broken invariant).
    void AdoptIterator(std::unique_ptr<accel_t> accel, const MakeIterator& make, const HandOff& handOff={});
    //! Free the graph: iterator, Hamiltonian, accelerator, in that order, then the stage's densities (which read the basis too).  EVERY
    //! kind's destructor calls it first: the iterator points at the kind's electron configuration, a kind's member that dies before this
    //! base's; a kind that drops its basis mid-run (the solid's raster rebuilds) calls it before \c AdoptBasis.
    void TearDownGraph();
    //!@}

    //! \name THE RUN'S BASIS, TYPED (OOD-SOLID V-CALC-IMP; the user's ruling of 2026-12-16, "4. (b)"): \c CalculationImp OWNS it through the
    //! scalar-free face \c BasisSet::BasisSet; this class keeps the TYPED VIEW a kind works with, \c BasisView(), set by \c AdoptBasis: no cast.
    //!@{
    using bs_t = BasisSet::tBasisSet<T>;
    //! The run's basis, TYPED: a view of the one \c CalculationImp owns; null before the kind builds it and after it is dropped.
    bs_t* BasisView() const {return itsBasisView;}
    //! Take ownership of the run's basis \a b (null: drop it).  THROWS while a graph stands (\c CalculationImp::AdoptBasis).
    void AdoptBasis(std::unique_ptr<bs_t> b);
    //!@}

    //! Which derivative \c DerivativeRefusal is asked about: the atoms' (a force) or the cell's (a stress).
    enum class Derivative {Geometry, Cell};
    //! \brief THE POINT'S REFUSAL LIST for a derivative, ONE body for forces and stress, every kind alike (user rulings 2026-12-20: the
    //! Hamiltonian answers \c TermGaps, the Pulay need is no term's).  Three sources, each in its own words: the Hamiltonian's term gaps
    //! \a gaps; the Pulay sum's need, asked of the BASIS itself, one named bool per block (\c CanPullbackOverlap for \c Geometry,
    //! \c CanVirialOverlap for \c Cell); and the mesh partition's refusal (\c policy::PartitionForcesRefusal).  EMPTY = available.
    std::vector<std::string> DerivativeRefusal(const Hamiltonian::TermGaps& gaps, Derivative d) const;

    //! \name THE STAGE'S DENSITY, TYPED (V-CALC-IMP step F): a view of the rho(r) \c CalculationImp owns
    //!@{
    using cd_t = ChargeDensity::tDM_CD<T>;
    //! \brief A stage ENDED: take its rho(r) out of \a wf (built for us: it outlives the iterator's state, reading the run's basis) and
    //! its m(r) beside it (\c KeepSpinDensity), replacing the previous stage's.  \a who names the kind in m(r)'s face check.
    void KeepStageDensity(const WaveFunction::tWaveFunction<T>& wf, const char* who);
    //! The last stage's rho(r): null before the first stage ends, after \c ReleaseStageDensity and after \c TearDownGraph.
    const cd_t* StageDensity() const {return itsDensityView;}
    //! Hand the last stage's rho(r) over (the solid seeds its next stage with it): this calculation holds none until the next stage ends.
    std::unique_ptr<cd_t> ReleaseStageDensity();
    //!@}

    //! \name WHAT THE PROOF READS, TYPED (only through a \c Converged, so only after a converged attempt; the scalar-free \c MakeFailure,
    //! \c GraphIterations, \c ProofCharge and \c ProofEnergyTerms are \c CalculationImp's)
    //!@{
    //! The base's \c ProofDensity, narrowed (covariant) to the density the kind's scalar type makes: \c StageDensity.  THROWS with none
    //! (a broken invariant: a \c Converged is only minted beside one).
    const cd_t& ProofDensity() const [[clang::lifetimebound]] final;
    //!@}

    //! \brief THE BLOCK WALK, every kind (V-FACADE-HOIST (1), lane B 2026-12-17: the atom's and the molecule's were near-verbatim copies):
    //! the run's blocks in the canonical order -- spin irreps outer, basis blocks inner, the order the composite wave function builds its
    //! children in -- each at the scalar it was constructed with (\c BasisSet::tBasisSet::ForEachBlock: a solid's real TRIM block is a
    //! real one), with the run's overlap and, when \a withOrbitals, its orbitals.  A kind adds its own per-block identity in
    //! \c AddBlockIdentity.  THROWS with no basis, or no wave function when \a withOrbitals (a saved state needs the graph and a Converge).
    std::vector<StateBlock> StateBlocks(bool withOrbitals) const final;
    BlockSaver MakeBlockSaver() const final;
    //! A kind's own per-block identity, written into each block \c StateBlocks hands out (the solid's k and BZ weight); none by default.
    virtual void AddBlockIdentity(StateBlock&) const {}

    //! \name A SAVED STATE ON THIS POINT'S BASIS, every kind (doc/StateSinkDesign.md §5: "The three per-kind restore tails collapse onto one")
    //!@{
    //! \a D (keyed by irrep, this point's blocks) as a density on THIS point's basis, by the run's density maker, under the basis's
    //! density group.  THROWS when a block does not fit.
    std::unique_ptr<cd_t> DensityOn(const BlockedMatrix& D) const;
    //! \brief The density of \a st's D on this point's basis (\c RestoredDensity, qchem.StateDensity): judged already (its fingerprint, or
    //! this run made it), so it FAILS only on the Realness case.
    Outcome<std::unique_ptr<cd_t>, RestartRefusal> RestoreDensity(const SavedState& st) const;
    //! How a kind composes a restored D beyond its blocks, as its wave function composes every later density (the solid projects its
    //! magnetic group's spin pairs); nothing by default.
    virtual void ComposeRestored(BlockedMatrix&) const {}
    //! \brief THE RESTORE CORE of every \c PrepareRestart: judge \a state against this run (\c JudgeRestart), build its density on this
    //! basis, record the restart, keep the saved GDM history for the first restored stage, and HOLD the two as the RESTORED START below.
    //! Answers what the restart is (the kind arms its accelerator's rung by it), or the refusal (printed under \a tag, naming \a path).
    Outcome<RestartSummary, RestartRefusal> RestoreStart(SavedState state, const SCFParams& params, const std::string& tag, const std::string& path);
    //! \brief THE RESTORED START: held from \c RestoreStart until a graph is built from it (\c TakeRestoredStart, once), and its state kept
    //! so a first stage that rebuilds starts from it again (\c ReturnToRestoredStart) until the kind drops it (\c DropRestoredStart: the graph
    //! has iterated).  \c TakeRestoredStart THROWS when none waits.
    bool                             HasRestoredStart() const {return itsRestoredWaits;}
    std::unique_ptr<cd_t>            TakeRestoredStart();
    void                             ReturnToRestoredStart() {itsRestoredWaits=itsRestoredState.has_value();}
    void                             DropRestoredStart();
    //! The restored state, empty for a fresh run or once dropped: the solid's fixed-D audit reads it before the first iteration, when no
    //! wave function exists yet to snapshot.
    const std::optional<SavedState>& RestoredState() const {return itsRestoredState;}
    //! \brief WHAT A VIEW DRAWS of \a saved on this point's basis, every kind's \c ViewState: judged (\c JudgeView), the run's blocks, the
    //! density of the saved D and its spin channels, NON-OWNING views into it, both null when it resolves no spin (m is then the zero field).
    struct ViewParts
    {
        RestartSummary                       judged;
        std::vector<StateBlock>              blocks;
        std::unique_ptr<const cd_t>          rho;
        const DifferentiableFunction<double>* up  =nullptr;
        const DifferentiableFunction<double>* down=nullptr;
    };
    Outcome<ViewParts, RestartRefusal> MakeViewParts(const SavedState& saved) const;
    //!@}
private:
    bs_t*  itsBasisView=nullptr;   //!< see \c BasisView: the typed view of \c CalculationImp's basis, never an owner
    ham_t* itsHamView=nullptr;   //!< see \c Ham: the typed view of \c CalculationImp's Hamiltonian, never an owner
    scf_t* itsScfView=nullptr;   //!< see \c Iterator: the typed view of \c CalculationImp's iterator, never an owner
    std::optional<SavedState> itsRestoredState;     //!< see \c RestoredState
    std::unique_ptr<cd_t>     itsRestoredDensity;   //!< its density, until \c TakeRestoredStart (a second take rebuilds it from the state)
    bool                      itsRestoredWaits=false;   //!< see \c HasRestoredStart
    cd_t*  itsDensityView=nullptr;   //!< see \c StageDensity: the typed view of \c CalculationImp's rho(r), never an owner
};


} // namespace qchem
