// File: Calculation/SolidCalculation.C
//! \file Calculation/SolidCalculation.C
//! \brief qchem::SolidCalculation -- the production front door for a PERIODIC (GPW / plane-wave) SCF.
//! \ingroup qchem
//
// qchem::SolidCalculation -- the production front door for a PERIODIC (GPW / plane-wave) SCF.  The
// solid peer of qchem::MoleculeCalculation (molecules) and qchem::AtomCalculation (atoms): it owns the whole
// object graph -- basis, electron configuration, Hamiltonian, accelerator, iterator -- runs the
// canonical assemble->converge recipe, and exposes high-level questions rather than the graph.
//
// WHY IT EXISTS, beyond symmetry with the other two (doc/CleanupCandidates.md Step 4).  The user's
// reason is the operative one: there needs to be something SPECIFIC AND NAMED to point at when a
// decision belongs ABOVE the SCF iterator.  Those decisions were previously spread through a driver
// function in an integration test, which meant that in practice they had no home at all -- D6 moved
// the Becke recipe out of that file, V1.26 moved the grid selector, and each time the question "where
// does this belong?" had no better answer than "not there".  This class is that answer.
//
// DECISIONS THIS CLASS OWNS (the point of it):
//   - WHICH XC QUADRATURE the run uses.  It gathers the run's sharpness (basis alpha_max + local-PP
//     alpha_pp, both off ABSTRACT capability faces) and hands it to policy::ResolveQuadratureMesh, which costs
//     the two grids and picks (V1.26/V2.4).  A caller may still pin cellKind and be obeyed.
//   - WHICH ACCELERATOR, by policy name rather than by constructing internals.
//   - The SPIN BOOKKEEPING: multiplicity -> (nUp,nDown) -> Crystal_EC, with the parity check that
//     catches "singlet with an odd electron count" before it silently empties a channel.
//
// WHY IT COULD NOT BE WRITTEN UNTIL NOW.  Both the solid Hamiltonian and the complex accelerator were
// reachable ONLY through .Internal. modules, which per CLAUDE.md may be imported across a library
// boundary by unit tests and nothing else.  That -- not carelessness -- is why the driver lived in a
// test file: it was the one place the cheat was legal.  Step 4 opened the two public doors first
// (qchem.Hamiltonian.Factory's cHamiltonian overload; qchem.SCFAccelerator.Factory's typed-options
// overload), so this file imports ZERO internals, exactly as the molecular facades already manage.
module;
#include "forward.H"   // RunDiagnosticsTests, ResponseFacadeTests -- the unit-test friends (CLAUDE.md: tests may cheat)
export module qchem.SolidCalculation;
import std.compat;

import qchem.Lattice_3D;                      // Lattice_3D (crystal + BZ mesh)
import qchem.Structure;                       // Structure
import qchem.ScalarFunction;                  // ScalarFunction<double> (the rho(r) face)
import qchem.BasisSet;                        // Real_BS (orbital source), Complex_BS (the Bloch basis)
import qchem.BasisSet.Lattice.BasisSet;    // GPWFactory, GPWParams, MakeRasterLadder, CellImages
export import qchem.Hamiltonian.HubbardEstimator;   // ACBN0Estimate (EstimateHubbardU), HubbardEstimate (the loop)
import qchem.MinimumCheckPolicy;       // policy::MinimumCheckReading: CheckMinimum (M6)
import qchem.Hamiltonian.HubbardHandle;             // the +U handle the friend door reads (ResponseHubbard)
import qchem.Hamiltonian.Difference;                // ΔH / TermValues: the fixed-D comparison's difference and the run's sample (FixedDPoint)
export import qchem.Response;                  // ChannelResponse / ResponseFailure (IndependentResponse, LinearResponsePlan R0)
export import qchem.Response.Solver;           // SelfConsistentResponse / QMeshResponse + KrylovParams (HubbardLinearResponse)
import qchem.SCFAccelerator.Factory;          // Type, AcceleratorParams, the typed solid door
import qchem.SCFIterator;                     // SolidSCFIterator, SCFParams, IterationRow, EnergyBreakdown
import qchem.ChargeDensity;                   // cDM_CD
import qchem.ChargeDensity.Seed;              // SeedStrategy
import qchem.Mesh;                            // qcMesh::MeshParams / UnitCellKind
import qchem.LASolver;                        // qchem::Ortho
import qchem.Outcome;                         // Outcome<T,E> -- the fallible-call vocabulary (N1/T1)
import qchem.Reporting;                      // report::json: the numbers a resource row carries (AdmitReference's detail)
export import qchem.SolidState;               // RestartRefusal (Restart's failure), the saved-state layer (CK-1)
export import qchem.SolidSetup;               // RunOptions + the resolved SolidSetup a run is built from (step 6)
export import qchem.PotentialEnergySurface;   // the face SolidSession implements (step 8)
export import qchem.SolidGeometryModel;       // SolidGeometryModel: the session's model (V-PES-ISP step 2a), MakePoint's argument
export import qchem.BOSurface;                // tBOSurface: the driver SolidSession is (V-PES-ISP step 3.5)
export import qchem.WyckoffMap;               // WyckoffMap, CoordinateMap: the map MakeSolidGeometryRun pairs with a session
export import qchem.SCFFailure;               // SCFFailure: why an attempt has no answer (shared with the molecular facade)
export import qchem.Calculation;              // the abstract base of the three facades
export import qchem.StateView;                // ViewState's answer: a saved state, drawn
export import qchem.BandFields;               // the crystal-orbital fields' vocabulary (LevelField, BandWindow, SpinChannel, FieldRefusal)

export namespace qchem
{

//! \brief WHAT THE RUN DID, iteration by iteration, in the two quantities the OUTCOME DETECTORS judge
//! (doc/OpenWork.md N1/T3-T4).  Measured by the facade itself, so a library user gets the detectors the
//! MnO campaign had to write into its own test file.
//!
//! THE ORGANISING PRINCIPLE (N1): you cannot enumerate bad COMBINATIONS of knobs, but you can detect bad
//! OUTCOMES.  These two instruments catch combinations nobody has thought of yet, which is why they run
//! ALWAYS rather than behind a diagnostic flag.
//!
//! THE TWO INSTRUMENTS, and why exactly these:
//!   - **The INTEGRATED site moment** \f$\max_A|\mu_A|\f$ over the Becke basins.  INTEGRATED, never a
//!     point sample of \f$m(\mathbf r)\f$: a point probe cannot tell an AFM pair \f$(+m,-m)\f$ from a
//!     disproportionated one \f$(0,-2m)\f$ -- measured 2026-08-08, a run reporting "order SURVIVED,
//!     m_stag=0.29" actually sat at sites \f$(+0.0006,-0.579)\f$ -- and its value depends on WHICH
//!     direction you step away from the nucleus.  It is a spin DENSITY, not a moment.
//!   - **The Hartree term** \f$E_{ee}\f$.  A low-G charge runaway roughly DOUBLES it while the total
//!     stays a plausible negative number: measured 2026-08-25 across four MnO collapse arms it read
//!     13.48 (healthy) / 29.0 / 35.1 / 13.6, ranking them correctly WITHOUT having been designed for
//!     any of them -- and the 13.6 row is the one that matters, a run whose moment died with NO slosh.
//!     Two failures with the same symptom and different mechanisms, which is exactly why a detector on
//!     the moment alone is not enough.
//!
//! BOTH ARE FREE.  The moment is a block sum over a raster the XC term has already built for this
//! iteration's density serial; \f$E_{ee}\f$ is already in every iteration's breakdown.  Neither adds a
//! matrix build, so there is nothing to gate behind a flag.
class RunDiagnostics
{
public:
    //! \name The ORDER (magnetic) channel
    //!@{
    //! Did this run have any order to lose?  False on an unpolarized run, on a run whose XC quadrature
    //! answered no site moments (\c SiteMoments empty: the detectors SKIP rather than guess -- since 2026-11-28 every route answers,
    //! a uniform raster through the structure's site partition), and on a genuinely closed-shell one.
    bool   HasOrder() const;
    //! \brief The YARDSTICK: the largest integrated site moment this run ever carried -- the RAW SEED's,
    //! or any iteration's, whichever is bigger.
    //!
    //! WHY THE HIGH-WATER MARK AND NOT THE SEED ALONE.  Both ends of the run mislead.  Iteration 1 is a
    //! terrible baseline for a quantity that GROWS before it dies (MnO reads 0.0046 at iteration 1,
    //! peaks at 0.106 by iteration 7 as the exchange splitting builds it back, then decays to 7e-5 --
    //! judged against iteration 1 that is "survived"; judged against the peak it is a 1400x collapse).
    //! And the seed alone is not enough either, for the mirror-image reason: the density available at
    //! construction is ALREADY post-iteration-0 (the wave function builds a Fock from the seed and fills
    //! it), so a run whose order dies in the very first fill would show no baseline at all -- measured
    //! on Na2, a seed staggered at +/-1 e reads +/-0.07 e one fill later.  Hence: the raw seed, measured
    //! before it is consumed, OR any later peak.
    double OrderPeak() const;
    double OrderFinal() const;   //!< the last iteration's integrated moment
    //! \brief Did the order RISE AND THEN DIE -- fall below 1% of \c OrderPeak and stay there?
    //! The same rule the MnO test's post-mortem used, now where every caller gets it.
    bool   OrderCollapsed() const;
    //! \brief The first STEP from which the order stayed dead; 0 when it never died.
    //! A STEP, not an SCF iteration number: the trajectory accumulates across an annealed schedule's
    //! stages (and across a re-\c Converge), because an order that died in stage 1 must not become
    //! invisible just because stage 2 got a fresh iterator and restarted its counter.
    size_t OrderDiedAt() const;
    //!@}

    //! \name The CHARGE channel
    //!@{
    bool   HasHartree() const;    //!< at least two iterations were observed (one point is not a trend)
    double HartreeFloor() const;  //!< the run's own healthy level: the MINIMUM \f$E_{ee}\f$ it visited
    double HartreePeak()  const;  //!< the largest \f$E_{ee}\f$ it visited
    //! \brief Did the Hartree term RUN AWAY -- did the run END above \c kSloshFactor times its own floor?
    //!
    //! SELF-CALIBRATING, and it has to be: \f$E_{ee}\f$ is extensive and has no universal scale (13.5 Ha
    //! is healthy for the MnO cell and would be a catastrophe for Si), so an absolute threshold would be
    //! an MnO constant wearing a library's clothes.
    //!
    //! \note IT IS A REFINEMENT OF A NON-CONVERGENT OUTCOME, NOT A VERDICT ON A CONVERGED ONE, and it
    //! says so ITSELF -- a converged run answers \c false whatever the ratio, rather than leaving the
    //! caller to remember the rule.  A converged density is stationary by definition, so there is
    //! nothing left sloshing; whereas a run that legitimately RESTRUCTURES on its way to the answer can
    //! raise \c Eee a long way and be perfectly healthy (measured: Na2 in a box, 0.114 -> 0.195 Ha =
    //! 1.71x, converged and correct).  Convicting such a run would trade a missed diagnosis for a WRONG
    //! one, which is much the worse error.
    bool   ChargeSloshed() const;
    double SloshRatio()    const; //!< the LAST \f$E_{ee}\f$ over \c HartreeFloor (1 if it never moved)
    //!@}

    //! \brief The one-line post-mortem -- what the MnO test used to print for itself.  It always says
    //! something: a run with no basins reports that it could not measure, which is a different fact from
    //! "the order was zero" and the two must not be allowed to read alike.
    std::string Summary() const;

    //! \name The rules, named and in one place so they can be argued with
    //!@{
    //! A quantity below 1% of its own high-water mark, and staying there, is DEAD.  Shared by the
    //! trajectory detector and the postcondition, so "collapsed" means one thing in this class.
    static constexpr double kCollapseFraction = 0.01;
    //! Below this many electrons the run never carried order, so there is nothing for a collapse to
    //! contradict.  It is the guard that keeps a closed-shell imposed run -- the common case -- silent.
    static constexpr double kOrderFloor = 0.05;
    //! \brief Ending above this multiple of the run's OWN \f$E_{ee}\f$ floor is a charge runaway.
    //!
    //! CALIBRATED, not guessed (doc/OpenWork.md T3).  Healthy converged runs measured 2026-08-26:
    //! MnO AFM-II imposed **1.05** (Eee 12.51 -> 13.18 Ha, after an early transient to 15.23 -- which
    //! is why the ratio is taken at the END and not at the peak), Na2-in-a-box **1.71** (a genuine
    //! restructuring from diffuse atoms into a bond).  Against that, the two MnO collapse arms measure
    //! **2.48** (flat Kerker, `MNO_KERKER_G0=0.01`: Eee 14.17 -> 35.10 Ha) and **2.01** (the banked
    //! aufbau/shared-mu recipe with `QCHEM_XC_DM_SOURCE=1`: 14.42 -> 29.00 Ha).  The flat-Kerker arm is
    //! worth looking at: after iteration 9 its Eee is a clean PERIOD-2 LIMIT CYCLE (35.210, 35.098,
    //! 35.210, ...) for seventy iterations, which is charge sloshing in the most literal sense
    //! available.  1.5 sits above every healthy run measured and below both collapses -- and because the
    //! detector is only ever consulted on a run that ALREADY failed, being wrong here costs a label,
    //! never a good answer.
    static constexpr double kSloshFactor = 1.5;
    //!@}

private:
    friend class SolidCalculation;
    //! The detector RULES are pure functions of the two trajectories below, so they are unit-tested on
    //! SYNTHETIC ones (src/Calculation/tests/RunDiagnostics.C).  Before that they were reachable only by
    //! coaxing a full SCF into the outcome under test -- which made a LOGIC test hostage to whether a
    //! marginal run converged inside its iteration cap, and it was silently disarmed twice that way.
    friend ::RunDiagnosticsTests;
    bool                itsConverged = false; //!< the last attempt's verdict -- ChargeSloshed() needs it
    double              itsSeedOrder = 0.0;   //!< the RAW seed's max_A |mu_A|, taken before Init consumes it
    bool                itsSeedOrderTaken = false;   //!< the run's FIRST seed was measured: a pilot re-convergence's carried D is no raw seed
    bool                itsHasBasins = false; //!< the XC quadrature owns an atom-centred partition at all
    std::vector<double> itsOrder;             //!< per iteration, max_A |mu_A| (integrated)
    std::vector<double> itsEee;               //!< per iteration, the Hartree term
};

//! (\c SCFStage, one stage of a schedule, is the base's: qchem.Calculation, V-FACADE-PARITY P4.)

//! \brief A periodic SCF: attempt it, and get back either the ANSWERS or the reason there are none.
class SolidCalculation : public virtual tCalculation<dcmplx>
{
    struct Imp;   //!< fwd (the definition lives in the .C, as always)
public:
    //! The proof type is the base's (\c tCalculation<dcmplx>::Converged, V-FACADE-PARITY P2): \c Density() is the converged
    //! \c cDM_CD itself (ask it what it can do: a G-space component, the spin channels), \c SpinDensity() the zero field when unpolarized.

    using sf_t     = ScalarFunction<double>;
    using Observer = qchem::SCFIterator::SolidSCFIterator::Observer;

    //! NO CONVERGING CONSTRUCTOR (V-FACADE-PARITY R8, user 2026-11-17: "60-90% of the run time should not be in a constructor"): the
    //! one path is Setup (\c SolidSetup::Resolve / Admit; the SCF settings are the setup's, R10) -> \c Prepare (the build, an Outcome;
    //! its observer sees every iteration from the first) -> \c Converge (the Go button), or \c Converge(schedule) for an annealed recipe.
    ~SolidCalculation();

    //! \brief START FROM A SAVED STATE (CK-1; doc/OpenWork.md §2 "SCF checkpoint/restart"): build the graph for
    //! \a setup exactly as the constructor does, check the file's fingerprint against the BUILT basis, seed the
    //! SCF with the saved density matrices instead of \c opts.seed, and converge with \a params.
    //!
    //! EXACT RESUME when nothing in the fingerprint differs; WARM START when only the warm class does (+U, the
    //! grids, the multiplicity, kT, the recipe -- the SCU loop and grid continuation); both say so on the
    //! console, with every difference named.  FAILS -- REFUSED, the graph discarded -- on an absent/foreign
    //! file or any difference that makes the saved D meaningless here (structure, species, basis, k-mesh,
    //! electron count, spin group, functional).  A refusal is a value because the caller's fallback (a fresh
    //! seed) is a decision only the caller can make.
    //!
    //! No mixer or accelerator history is carried: a restart is a fresh stage.  With \c opts.solid.momFromSeed the
    //! MOM reference is the restored density's own first fill, as for any seed.  A \c Ladder accelerator STARTS
    //! ON ITS GDM RUNG for the restart's stage when \a params.SmearingkT is 0 (\c AcceleratorParams::ladderStartOnGDM):
    //! the DIIS rung's mixing would step a converged density away before the first energy is read.  A smeared restart
    //! starts on DIIS (GDM would engage on a restored integer D' and never apply the smearing).
    //! The setup's accelerator (\c opts.accelerator) drives the restored stage.  \a onIteration observes the restored stage from
    //! its first iteration (a restart's first iterate is what an exact resume is judged by).
    static Outcome<std::unique_ptr<SolidCalculation>, RestartRefusal>
        Restart(const std::string& path, std::shared_ptr<const SolidSetup> setup, const SCFParams& params = {},
                Observer onIteration = nullptr);
    //! \brief RUN #2 OF THE TWO-RUN SPLIT (user ruling 2026-11-18, OpenWork "LR on REAL TRIM blocks"): the converged state at \a path
    //! ADOPTED on \a setup's basis -- PROMOTE AND VERIFY, no SCF.  Built as \c PrepareRestart builds it (the fingerprint judged, the
    //! saved rasters adopted); then the saved orbitals (C, eps, f) are installed as the wave function -- a real TRIM block's promote to
    //! complex exactly when \a setup builds that k complex -- and VERIFIED once against their own Fock (\c Response::EigenpairResidual,
    //! the response's own reference gate): one Fock build, no iteration.  Measured before the ruling (TiO₂ k222, real -> complex): the
    //! complex SCF's answer IS the real state (E equal to 1e-12, max|Im D| 0, D to 1.8e-9).  A state that fails the check (or saved no
    //! orbitals) is CONVERGED as \c Restart would -- never used unverified; the run report's `policy` scope says which happened.
    //! The use: a real ground state (run #1, real TRIM blocks, its objects destroyed with it) handing a complex response run its state.
    static Outcome<std::unique_ptr<SolidCalculation>, RestartRefusal>
        Adopt(const std::string& path, std::shared_ptr<const SolidSetup> setup, const SCFParams& params = {},
              Observer onIteration = nullptr);

    //! \name BUILT, NOT CONVERGED (2026-10-31, the deck's \c deck::Prepare: lane G binds the GUI to the deck)
    //! For a caller that must HOLD the calculation before its SCF starts -- a GUI hands it to a worker thread and watches it.
    //! The graph is built exactly as the constructors build it; the caller runs the SCF.  ONE path: the annealed constructor
    //! is \c Prepare + \c Converge(schedule), \c Restart is \c PrepareRestart + \c Converge(params).
    //!@{
    //! The SETUP's stage standing (its \c opts.scf, accelerator, recipe and seed) and no SCF (R9: Setup -> Prepare -> Go); run it with
    //! \c Converge() or \c Converge(schedule) -- a schedule's stage 0 runs on this graph when it names the setup's accelerator, recipe
    //! and kT, and is rebuilt over the seed otherwise.  \a onIteration observes from the first iteration.  REFUSED (a value) when a policy
    //! refuses while the graph is built (an accelerator the cell cannot run).
    static Outcome<std::unique_ptr<SolidCalculation>, BuildRefusal> Prepare(std::shared_ptr<const SolidSetup> setup, Observer onIteration = nullptr);
    //! \brief \c Prepare for a GEOMETRY CLIENT (pin 31; lane A 2026-12-02, the deck's relax): the run consumes matrix elements, so its
    //! pilot sizes on max|dH_ij| from the rigorous bound and its XC mesh follows the atoms -- exactly a session's first point
    //! (\c AtGeometry), so a \c SolidSession can adopt the converged run as that point.  An energy run adopted instead carries rasters
    //! sized on |dE|/atom: a relaxed Si cell's E came out 2.6e-4 Ha (13 eps/atom) off its own re-run (measured 2026-12-02).
    static Outcome<std::unique_ptr<SolidCalculation>, BuildRefusal> PrepareGeometryPoint(std::shared_ptr<const SolidSetup> setup,
                                                                                         Observer onIteration = nullptr);
    //! \c Restart up to its SCF: the fingerprint judged, the saved density restored, the restored stage standing for \a params;
    //! run it with \c Converge(params).  Refused exactly when \c Restart is; an exact resume's first convergence prints the resumed
    //! energy beside the saved one, whoever runs it.
    static Outcome<std::unique_ptr<SolidCalculation>, RestartRefusal>
        PrepareRestart(const std::string& path, std::shared_ptr<const SolidSetup> setup, const SCFParams& params = {},
                       Observer onIteration = nullptr);
    //! \brief \c PrepareRestart for a GEOMETRY CLIENT (pin 31): a resumed relax's point 0.  The setup is made as \c PrepareGeometryPoint makes it
    //! (the rigorous pilot start, the Becke mesh that follows the atoms), and the saved state's rasters, ball AND Becke rung are adopted onto it,
    //! so a state a relax point saved resumes EXACTLY (one iteration), on the grids it ran on.  Refusals as \c PrepareRestart's.
    static Outcome<std::unique_ptr<SolidCalculation>, RestartRefusal>
        PrepareGeometryRestart(const std::string& path, std::shared_ptr<const SolidSetup> setup, const SCFParams& params = {},
                               Observer onIteration = nullptr);
    //!@}

    //! \brief A SAVED STATE, DRAWN (\c StateView, lane G 2026-11-13): the state at \a path on THIS setup's Bloch basis -- the point
    //! built as \c PrepareRestart builds it (lattice, trimmed basis, electron configuration: \c BuildPoint), the saved density
    //! restored (\c RestoreDensity), and the saved C, eps, f; NO Hamiltonian, GPW grids or pseudopotential terms, no SCF.  REFUSED as
    //! \c Calculation::JudgeView refuses (another kind, a refuse-class difference, ANY moved atom), never thrown.  The point's own
    //! basis report, and the view's, land one level in, under the scope its caller opened (a \c report::Section "view").
    static Outcome<std::unique_ptr<StateView>, RestartRefusal> ViewState(const std::string& path, std::shared_ptr<const SolidSetup> setup);

    //! SaveState(path) and JudgeState(path) are the base's (\c Calculation, V-FACADE-STATE): the LAST ITERATE's state -- every (k,σ)
    //! block's D, C, ε, f, the fingerprint and the run summary -- in "qchem-state 2.x", kind "solid".

    SolidCalculation(const SolidCalculation&)            = delete;   // owns raw resources
    SolidCalculation& operator=(const SolidCalculation&) = delete;

    //! \brief \c Converge(edit), the base's template method (V-FACADE-PARITY P3): ONE stage on the setup's \c opts.scf, edited by the
    //! caller's one-field override (R10), checkpointed, answered; and \c Converge(schedule), the base's schedule (P4, R7), whose stages
    //! the hooks below stand up.
    using tCalculation<dcmplx>::Converge;
    //! \c Result() (the base's): the outcome of the last attempt ("did not converge in 0 iterations" before the first Converge).
    //! Live per-iteration telemetry, REPLACING the one handed to \c Prepare.  Set BEFORE a Converge() call to observe it.
    void OnIteration(Observer obs) override;   //!< the base's, then the facade's own probes re-attached in front of it

    //! Did it converge?  A cheap STATUS question, kept because reporting and tests ask it without wanting
    //! the answers.  It is NOT the gate on the results any more -- \c Converge()/\c Result() are.
    bool                   DidConverge()    const;

    //! \brief What the OUTCOME DETECTORS saw (doc/OpenWork.md N1/T3-T4).  Available whether the run
    //! succeeded or failed -- on a failure it is the evidence behind \c SCFFailure::details, and on a
    //! success it is the reassurance that the order survived and the charge channel never ran away.
    const RunDiagnostics& Diagnostics() const [[clang::lifetimebound]];

    //! \name The LAST ITERATE, converged or not -- DIAGNOSTICS, deliberately named so
    //! A fixed-iteration A/B (run both arms for exactly one step and compare the arithmetic) is a real and
    //! legitimate need, and the point of N1/T1 is NOT to make unconverged numbers unreachable -- it is to
    //! make them IMPOSSIBLE TO MISTAKE FOR AN ANSWER.  These say what they are in their names; \c Energy()
    //! on the proof says what it is by existing at all.
    //!@{
    qchem::EnergyBreakdown LastIterateTerms()  const;
    double                 LastIterateCharge() const;
    //! The last iterate's DENSITY OBJECT (null before the first Converge) -- for a symmetry or order probe
    //! that deliberately runs a BOUNDED number of iterations and asks the density what it can do
    //! (\c SpinResolved_CD for the channels), exactly as \c Converged::Density does for an answer.
    const qchem::ChargeDensity::cDM_CD* LastIterateDensity() const;
    //!@}


    //! \name CRYSTAL ORBITALS IN THE 3D VIEW (OpenWork §2; lane G design note lane-g-crystal-orbitals-DESIGN.md, the user's picks
    //! 2026-12-09: |ψ|² of a level, the band density of a window in total / up / down / up − down, the signed orbital at Γ and the
    //! TRIMs only).  A converged crystal draws a level and a band, not only ρ and m.  Each answer is an OWNED field; a level's borrows
    //! its orbitals from the wave function, so it is valid until the next Converge.  Every refusal is an Outcome with its reason, and
    //! each choice the facade makes for the user (a degenerate set summed, a band edge, a refused signed orbital) files a \c policy row
    //! where it fires.
    //!@{
    //! The choices' vocabulary, shared with a saved state's view (\c qchem.BandFields: what each one means is documented there).
    using LevelField   = BandFields::LevelField;
    using BandWindow   = BandFields::BandWindow;
    using SpinChannel  = BandFields::SpinChannel;
    using FieldRefusal = BandFields::FieldRefusal;
    //! True when \f$k\equiv-k\f$ modulo the reciprocal lattice (2k integer, k fractional): Γ and the TRIMs, where a Bloch orbital can be real.
    static bool IsTimeReversalInvariant(const rvec3_t& k) {return BandFields::IsTimeReversalInvariant(k);}
    //! \brief Level \a level's field, in \c MakeLevels' order (the index \c qcb_solid_levels lists).  REFUSED before convergence, for an
    //! index past the levels, and for \c Signed at a k that is not Γ or a TRIM or where no single phase makes ψ real (mixed degenerate
    //! partners).  The phase is found basis-neutrally: \f$\theta=\tfrac12\arg\sum_p\psi(r_p)^2\f$ over a grid of the cell.
    Outcome<std::unique_ptr<sf_t>, FieldRefusal> MakeLevelField(size_t level, LevelField) const;
    //! \brief THE BAND DENSITY \f$\sum_k w_k\sum_{n\in W} g_n|\psi_{nk}|^2\f$ of the window's levels of BOTH spins, then the asked channel
    //! read off it.  Each picked level counts FULL (its capacity g, VASP PARCHG's convention, so a conduction band draws), and the whole
    //! goes through the run's own density maker (\c SnapshotState with weights, \c RestoreDensity): the same k weights, symmetry average
    //! and spin-pair projection as ρ.  So the band density of every occupied band of an insulator IS ρ.  REFUSED before convergence and
    //! when the window holds no level.
    Outcome<std::unique_ptr<sf_t>, FieldRefusal> MakeBandDensity(const BandWindow&, SpinChannel) const;
    //!@}

    //! \name BAND DISPERSION (OpenWork item 3; lane G 2026-12-11, the signature the controller approved with its three changes:
    //! laneG-band-dispersion-signature.md).  e_n(k) along a k-path at the CONVERGED density, with no SCF: a second Bloch basis over the
    //! path's points (the run's own recipe: molecular basis, ladder, imposition, screener, realness), a Hamiltonian over it with the run's own
    //! settings and XC quadrature, refreshed at the converged density, and one generalized diagonalisation per k and spin on the run's own
    //! LASolver.  The run's basis, Hamiltonian and SCF state are never touched.
    //!@{
    //! A k-path: corners in FRACTIONAL reciprocal-lattice units, a label per corner, and the points per segment (shared corners once).
    //! When every corner is a fraction with a denominator up to \c kMaxCornerDenominator (Γ, X, L, W, K, ... all are: 1/2, 1/4, 3/8, 1/3)
    //! the path is labelled EXACTLY on one integer grid (distinct points, distinct Bloch irreps, an exact TRIM test); a corner that is not
    //! (an HPKOT point at an irrational eta) is SNAPPED to a fine grid of at least \c kFineGrid divisions, the snap reported in the
    //! \c BandPath policy row.  \c breaks: the corners after which the path JUMPS (no points to the next corner, which starts a new run at
    //! the same abscissa, its tick "A|B"), as a standard path's U|K.
    struct BandPath
    {
        std::vector<rvec3_t>     corners;
        std::vector<std::string> labels;                 //!< one per corner, or empty (unlabelled)
        size_t                   pointsPerSegment = 20;  //!< >= 1
        std::vector<size_t>      breaks;                 //!< corner indices i with a jump from corner i to i + 1
        std::string              source;                 //!< where the path came from ("HPKOT cF2, Fd-3m (227)"), for the plot's title; "" = stated
    };
    static constexpr int  kMaxCornerDenominator = 48;    //!< the largest denominator a corner's components are rationalised to
    static constexpr long kFineGrid = 1L<<19;            //!< the fine grid an off-fraction corner snaps to: |snap| <= 1/(2 kFineGrid)
    //! One spin channel's reference energies, from the CONVERGED run's own levels (not the path's): what a plot draws as its zero.
    struct BandEdges
    {
        bool                  gapped = false;   //!< every level of the channel full or empty, and the highest full below the lowest empty
        std::optional<double> vbm, cbm;         //!< the highest occupied and the lowest not-full level (hartree); absent when the channel has none
        double                eFermi = 0.0;     //!< a gapped channel: its VBM; else the partly filled level whose fill is nearest half
    };
    //! The bands: e_n(k) per spin channel, the path's arc length (the plot's x axis), the corner ticks, and each channel's edges.  An
    //! unpolarized run fills \c up (its one channel) and \c edgesUp; \c down is empty and \c edgesDown equals \c edgesUp.  When the
    //! spins share one Fermi level (solid.spinsShareFermi) both channels' edges are the joint ones.
    struct Bands
    {
        std::vector<rvec3_t>                        k;          //!< fractional, in path order
        rvec_t                                      distance;   //!< cumulative |Δk| in Cartesian 1/bohr
        rmat_t                                      up, down;   //!< [k][band], hartree, ascending at each k
        std::vector<std::pair<size_t,std::string>>  ticks;      //!< (index into k, the corner's label)
        BandEdges                                   edgesUp, edgesDown;
    };
    //! Why no bands were made.
    struct BandRefusal
    {
        enum class Why { NotConverged, ExactExchange, PlaneWaveBasis, BadPath };
        Why         why = Why::NotConverged;
        std::string details;   //!< one sentence, with "-- To fix this, please ..." where the user can act
    };
    //! \brief THE BANDS along \a path, the lowest \a numBands per k and spin (all of them when the block has fewer).  REFUSED before
    //! convergence; for a model with exact exchange (K(k) needs the density matrix at k+q, which the converged state does not hold); on the
    //! plane-wave basis (its factory builds Γ only); and for a malformed path.  Files a \c BandPath row under \c policy (the point count,
    //! the path basis's k count, the predicted cost), WARNING above \c kBandPathPointsWarn points, never capping.  Uncached, by value.
    Outcome<Bands, BandRefusal> MakeBands(const BandPath& path, size_t numBands) const;
    //! \brief THE STANDARD PATH of this crystal: Hinuma et al.'s HPKOT convention (Comp. Mat. Sci. 128, 140 (2017); spglib's standardization
    //! and seekpath's tables, \c Symmetry::Lattice_3D::MakeHPKOTPath) for the run's cell and atoms (species only: the grey crystal), as a
    //! \c BandPath in the run's reciprocal basis with \a pointsPerSegment, its jumps as \c breaks.  Files a \c BandPathConvention row (the
    //! case, the space group, any edge-case note).  REFUSED (\c BadPath) when spglib detects no symmetry.  Needs no SCF.
    Outcome<BandPath, BandRefusal> MakeStandardBandPath(size_t pointsPerSegment) const;
    //! A named threshold, not a cap: a path longer than this WARNS (with its predicted cost) and runs.
    static constexpr size_t kBandPathPointsWarn = 400;
    //!@}

    //! \brief THE CONVERGED RUN'S GRADIENT (the deck's `gradient` action; lane A 2026-12-01, the facade door the controller approved):
    //! E, the forces −dE/dR (Ha/bohr, atom order) and, when \a stress, σ (Ha/bohr³, tensile positive) at the converged D and its
    //! energy-weighted W -- exactly what a \c SolidSession point carries (the same private builders) -- with no SCF re-run.  A term
    //! without its geometry (cell) gradient is NAMED in \c missing (\c point then carries no forces / stress), never a silent zero.
    //! HELLMANN-FEYNMAN: right only at a STATIONARY density.  \c gates is the last iterate's every gate (as the run's \c result.gates)
    //! so whoever reads a gradient sees what certified it; the deck REFUSES the action on a final stage with neither [F,D] nor Δρ gated.
    //! THROWS before a converged run (no Hamiltonian or density).
    struct PointGradient
    {
        PESPoint                              point;
        std::vector<std::string>              missing;   //!< the terms (and the Pulay / overlap term) with no gradient; empty = answered
        std::vector<SCFIterator::GateReading> gates;     //!< the last iterate's gates (empty before any iteration)
    };
    PointGradient Gradient(bool stress) const;

    //! \brief ACBN0 (DFT+U increment 3): \f$(\bar U,\bar J)\f$ per Hubbard manifold FROM THE LAST ITERATE's
    //! orbitals -- the paper's outer-loop estimate (SCF at \f$U^{(n)}\f$, estimate, run again at
    //! \f$U^{(n+1)}=\bar U-\bar J\f$ until \f$|\Delta U|<10^{-4}\f$ eV).  Fed block by block from the wave
    //! function's occupied orbitals; the mechanism (Löwdin renormalisation, bare on-site integrals) is the
    //! Hamiltonian's.  Throws when the run carries no +U manifold.  A DIAGNOSTIC of the last iterate like its
    //! neighbours above: run it on a \c Converged run, and say which iterate it came from when you quote it.
    //! \a occupancy: ACBN0's renormalisation (\c Hamiltonian::ACBN0Occupancy; unstated = \c kACBN0Occupancy).
    std::vector<qchem::Hamiltonian::ACBN0Estimate> EstimateHubbardU(std::optional<qchem::Hamiltonian::ACBN0Occupancy> occupancy={}) const;
    //! \brief POLICY ACBN0Occupancy's default: the renormalisation an ACBN0 estimate takes when the caller states none.  PerOrbital (the
    //! published eq 10a) until the matrix form (user ruling 2026-12-17, OpenWork 3E) has met its oracle; then Matrix.
    static constexpr qchem::Hamiltonian::ACBN0Occupancy kACBN0Occupancy = qchem::Hamiltonian::ACBN0Occupancy::PerOrbital;
    //! \brief The eigenvalues of every +U occupation block the energy uses NOW, ascending, one entry per spin channel x manifold
    //! (\c HubbardChannels::OccupationSpectra).  A read for comparing two runs' n (the folded-mesh gate); empty when the run has no +U.
    std::vector<rvec_t> HubbardOccupationSpectra() const;

    //! \brief THE ACBN0 OUTER LOOP (Agapito et al.'s practice; the true variational functional is their future
    //! work too): estimate \f$(\bar U,\bar J)\f$ from the current orbitals, set every manifold's \f$U\f$ to
    //! \f$U_{\rm eff}=\bar U-\bar J\f$ on the SAME Hamiltonian, re-converge from the current density with
    //! \a params, repeat until every manifold moves less than \c tolU_eV or \c maxOuter is spent.  The result
    //! carries the whole trajectory, so a slow drift and an oscillation are visible, not hidden in a final
    //! number.  The run's +U banner value is the STARTING U; the final one is in the trajectory.
    //! ★ R4 (doc/LinearResponsePlan.md §4c, ruling D4): the SAME loop drives either estimator -- the facade picks the strategy.
    //! \c LinearResponse: each step's U is hp.x's \f$U=(\chi_0^{-1}-\chi^{-1})_{II}\f$ over the \c nq q-mesh's supercell, with
    //! +U FROZEN at that step's state (\c HubbardLinearResponse), written onto the PERTURBED manifolds only (the
    //! spectators keep theirs); the fixed point \f$U_{\rm out}(U_{\rm in})=U_{\rm in}\f$ is Timrov et al. PRB 103,
    //! 045141 (2021)'s self-consistent U.  Started at \f$U_{\rm in}=0\f$, step 1 IS \f$U_0\f$ and the last is
    //! \f$U_{\rm SC}\f$ -- ONE run fills the \c [U table] line (user, 2026-09-27).
    struct HubbardLoop
    {
        enum class Estimator {ACBN0, LinearResponse};
        size_t    maxOuter=20;
        double    tolU_eV=1e-4;
        Estimator estimator=Estimator::ACBN0;
        std::optional<qchem::Hamiltonian::ACBN0Occupancy> acbn0Occupancy;   //!< ACBN0 only: its renormalisation (unstated = kACBN0Occupancy)
        //! \name LinearResponse only
        //!@{
        ivec3_t             nq{1,1,1};             //!< the q-mesh (1 = q = 0 of this cell)
        KrylovParams        krylov{.tol=1e-8};
        //! The manifolds that are Hubbard SITES (perturbed, and given the estimated U); EMPTY = those carrying a U at the
        //! start, else all.  ⚠ Starting at U_in = 0 nothing carries a U, so a deck with projector spectators (orthofull)
        //! must LIST its sites, or every spectator is perturbed too -- a different U (§3d Q10) at 4x the cost.
        std::vector<size_t> perturbed;
        //!@}
    };
    struct HubbardLoopResult
    {
        std::vector<std::vector<double>> U_eV;     //!< per outer step, per manifold: the U estimated FROM that step's SCF (manifolds the
                                                   //!< estimator does not set keep the U they ran with)
        std::vector<size_t> estimated;             //!< the manifolds the loop sets (ACBN0: all; LinearResponse: the perturbed set)
        std::vector<double> Uin_eV;                //!< the U each manifold STARTED with (the U_0 end of the table runs at these)
        //! Per outer step, the state the estimate was made FROM: its band gap (eV; NaN if the basis has no empty level) and each
        //! manifold's integrated moment \f$n_\uparrow-n_\downarrow\f$ through the +U projectors (0 on an unpolarized run).
        std::vector<std::optional<double>> gap_eV;
        std::vector<std::vector<double>> moment;
        std::vector<qchem::Hamiltonian::HubbardEstimate> last;   //!< the final step's estimates (either strategy; ACBN0's detail is EstimateHubbardU's)
        size_t outer=0;                            //!< outer steps run (SCF re-convergences = outer-1)
        bool   converged=false;                    //!< |ΔU| < tolU_eV on every estimated manifold
        bool   scfConverged=false;                 //!< the LAST SCF converged (an unconverged SCF poisons the estimate)
        std::string failure;                       //!< LinearResponse: the response that FAILED and ended the loop (empty = none)
    };
    //! \brief Each +U manifold's integrated spin moment \f$\mathrm{Tr}\,n^\uparrow-\mathrm{Tr}\,n^\downarrow\f$ (electrons, k-weighted) of
    //! the CURRENT orbitals, through the +U term's own projectors -- the same number the [U table] reports per outer step, and
    //! valid on ANY XC mesh (\c RunDiagnostics' order needs Becke basins).  THROWS when the run carries no Hubbard manifold.
    //! PUBLIC because a moment the panel asserts on (doc/SCFRobustnessPlan.md §4 #10: non-magnetic Si must keep m = 0 under a
    //! one-spin alpha*P) is an observable a caller judges a run by, and a uniform-mesh run has no other integrated moment.
    std::vector<double> MakeHubbardMoments() const;
    HubbardLoopResult ConvergeHubbardU(const SCFParams& params, const HubbardLoop& loop);
    HubbardLoopResult ConvergeHubbardU(const SCFParams& params) {return ConvergeHubbardU(params, HubbardLoop{});}

    //! \brief \f$\chi_0\f$ -- the INDEPENDENT-PARTICLE channel response of the last iterate over its Hubbard
    //! manifolds, on the \a Nq q-mesh (doc/LinearResponsePlan.md stage R0; Timrov et al. PRB 98, 085127's
    //! \f$\chi_0\f$).  Sum over states on the stored orbitals (every virtual included), the run's OWN occupancy
    //! rule (the final stage's configuration) and the +U term's OWN projectors; gated on the response gap
    //! against the final iteration's [F,D] commutator as the eigenvalue noise.  Reports as it computes
    //! (per q, then the real-space home-cell block, in eV\f$^{-1}\f$ -- hp.x's unit).
    //! FAILS on an incommensurate q-mesh or an inverted/unresolved coupled pair.  THROWS when the run carries
    //! no +U manifold (list the channels at U=0 to probe a run without +U) or reduced its k-mesh (D5: run
    //! without \c imposeSymmetry).  A diagnostic of the last iterate, like \c EstimateHubbardU.
    Outcome<Response::ChannelResponse,Response::ResponseFailure> IndependentResponse(ivec3_t Nq) const;
    //! \brief THE GRID AUDIT (doc/GridEpsilonPlan.md §3; C2 M2c/M3): every raster term's DELIVERED error at the converged density.
    //! Rebuilds the GPW basis and the Hamiltonian on REFERENCE rasters \a referenceMargin beyond what each of the run's rasters delivers
    //! (x_ref = x_run + margin; the default 8 puts the reference's own tail ~1e-3 of the run's: (x+8)^3 e^{-x-8} / x^3 e^{-x}), carries
    //! the converged D onto it (\c SnapshotState / \c RestoreDensity: the orbital functions are the same Gaussians), and compares term by
    //! term: max|ΔH_ij| over every block, and ΔE.  A FIXED-D evaluator: no SCF step, the run's result is untouched (its own Hamiltonian
    //! is re-refreshed for the restored D; every later caller refreshes for its own).  Beside each row it states the run's own grid-audit
    //! verdict (grids.auditDensity / auditVlocLong) AND the reference's, so the predicted alias of whichever side is the coarse one can be
    //! read against the delivered difference.  Reports to the
    //! console and to the run report (section `gridAudit`).  THROWS on a plane-wave run (no raster) or a margin <= 0.
    //! REFUSED ON RESOURCES (the failure half, with a `policy` row) when even the low end of the reference's calibrated memory band
    //! (\c qchem.AuditFootprint) exceeds the memory available; it then builds nothing, and the run's result is untouched.
    //! label/entries: the ΔH reading's (\c TermΔE).  \c bound / \c eta: the term's RIGOROUS alias bound at the COARSE side's x (GPWTolerances.C
    //! \c AliasTail) and the measured eta = delivered / bound -- on max|dH_ij| for V_loc long (what forces see), on |dE|/|E| for Hartree;
    //! \c etaOn names which ("H", "E"), or "measured" for the XC raster (no rigorous bound: v_xc[rho] is nonlinear), or "" (analytic).
    //! WHERE a term's max|ΔH_ij| sits: its (spin, block), its two functions as "atom, LMultiplet, l", and D_ij there (does the density even see it?).
    struct GridAuditElement { std::string spin, functionI, functionJ; size_t block=0, i=0, j=0; double absD=0.0; };
    //! One term's row.  Beside max|ΔH_ij|, never instead of it, and never a screen (doc/Pins.md pins 19/20; OpenWork ε row step 0b):
    //! \c trDdH = the BZ-weighted Re Tr(D ΔH) of each (spin, block) channel, in canonical block order, at the converged D.  SIGNED, so it
    //! cancels and never carries a verdict alone; and not ΔE term by term (Hartree and XC are not linear in D).
    //! \c sNormDH = the largest channel's S-metric norm ‖V†ΔHV‖_F in the run's orthonormal frame (= sqrt(Tr(S⁻¹ΔH S⁻¹ΔH)) when VV† = S⁻¹, the
    //! dual of \c tDensityMatrixDistance's), which bounds the trace: |Tr(D ΔH)| ≤ sqrt(Σf²)·sNormDH.  Report only: no gate reads either yet.
    //! \c fdΔ = THE STATIONARITY READING (lane B 2026-11-30, doc/OpenWork.md §3 "the Becke route's density-raster miss"): the largest
    //! channel's ‖[ΔH', D']‖_F in the run's orthonormal frame -- the SCF's own [F,D] measure (\c OrbitalGradient, Frobenius, worst block)
    //! applied to the term's difference.  At a D the run converged, [F_run, D] ≈ 0, so this is what the REFERENCE's [F,D] reads there: how far
    //! the D is from stationary on the reference.  It sees what |ΔE| cannot: a matrix error on functions D barely populates, which the SCF
    //! is free to exploit (β-MnO₂ dense-d on the ball's rasters: ΔE 1e-6 at the right D, this 1.8e-1, the SCF 84 uHa off).
    //! \c fdΔOcc = the same commutator in the STOP GATE's measure (OpenWork row 386): every channel's ‖[ΔH', D']‖_F folded per occupied
    //! orbital (\c SCFAccelerators::OccupiedNorm, the SCF's [F,D]_occ), so the pilot's stationarity verdict compares it against MinFD in one
    //! measure.  \c fdΔ stays beside it (the worst channel: where the miss sits).
    struct GridAuditTerm
    {
        std::string label, entries; double maxAbsΔH=0.0, ΔE=0.0, E=0.0, x=0.0, bound=0.0, eta=0.0; std::string etaOn;
        std::vector<double> trDdH; double sNormDH=0.0, fdΔ=0.0, fdΔOcc=0.0; GridAuditElement maxElement;
    };
    struct GridAuditVerdict { std::string audit, status; double alias=0.0; };   //!< one grids.audit* entry (audit = its key)
    //! \brief ONE NEAR-NULL OVERLAP DIRECTION's reading (the conditioning verdict, user ruling 2026-12-17 "1. yes"; lane S): u is a unit
    //! eigenvector of a block's S with one of the \c kNearNullDirections smallest eigenvalues λ_u, and its orthonormalised function's level moves
    //! by δε_u = Re⟨u|ΔH|u⟩/λ_u when H changes by ΔH (H_run − H_reference).  \c weyl = ‖ΔH‖₂/λ_u, the RIGOROUS worst case (printed, never a
    //! verdict); \c occ = n_u = w_k λ_u Re⟨u|D|u⟩, the direction's BZ-weighted occupation.  \c byTerm: each term's share, in \c terms' order.
    //! \c level = Re⟨u|H_run|u⟩/λ_u, the direction's own energy (where its function sits against the frontier: a report column).
    struct NearNullRow { std::string spin; size_t block=0, k=0; double lambda=0.0, occ=0.0, shift=0.0, weyl=0.0, level=0.0; std::vector<double> byTerm; };
    static constexpr size_t kNearNullDirections=4;   //!< per k-block: the smallest-λ S directions the verdict reads (measured: 4 cover the near-null cluster)
    struct GridAuditResult
    {
        std::string reference;                 //!< the reference: its rasters' x, or the egg-box shift
        std::vector<GridAuditVerdict> runVerdicts, referenceVerdicts;   //!< each side's own grid-audit verdicts
        std::vector<GridAuditTerm> terms;      //!< every term, in the Hamiltonian's order (analytic terms read 0)
        double maxAbsΔH=0.0, ΔE=0.0;           //!< the whole Hamiltonian's (ΔE = E_run - E_reference)
        double fdΔ=0.0, fdΔOcc=0.0;            //!< the whole Hamiltonian's stationarity reading (\c GridAuditTerm::fdΔ / fdΔOcc of ΣΔH)
        std::vector<NearNullRow> nearNull;     //!< every block's near-null directions, canonical channel order then k (\c NearNullRow)
        //! \brief The OVERLAP's own difference \f$\Delta S=S_{\rm run}-S_{\rm ref}\f$, which no term of \f$\Delta H\f$ carries: nonzero only when the
        //! reference remade the molecular basis at another \c screenEps (the 1E lattice screen).  First order at a stationary D its energy is
        //! \f$\Delta E_S=-\mathrm{Tr}\,W\Delta S\f$, W the energy-weighted density, read here as \f$W=DHD/g\f$ (g = 2 unpolarized, 1 polarized:
        //! exact for full occupation, an estimate for a smeared run).
        double maxAbsΔS=0.0, trDΔS=0.0, ΔEofS=0.0;
    };
    static constexpr double kReferenceMargin=8.0;   //!< EMPIRICAL: the audit's default x_ref - x_run, chosen for the tail ratio \c GridAudit derives
    static constexpr int    kPilotRounds=4;         //!< the pilot's cap on audit + re-convergence rounds (\c CalibrateRasters)
    Outcome<GridAuditResult, ResourceRefusal> GridAudit(double referenceMargin = kReferenceMargin) const;
    //! \brief THE RASTER PILOT'S VERDICT on one raster term (V_long, Hartree) of an audit at a D: what it demands of the term's raster.
    //! \c need = the raster exponent x it demands (0 = the term meets both conditions at \a xRun, its delivered x):
    //!   - the ENERGY (or, \a onH, the matrix element) against \a target, through the rigorous shape (\c GridAccuracy::MeasuredDemand);
    //!   - STATIONARITY (lane B 2026-11-30, controller design): the term's \c fdΔOcc against the stage's own [F,D] gate \a minFD (both per occupied
    //!     orbital since OpenWork row 386); an unstationary
    //!     term demands \a xConditioning, the conditioning verdict's raster (policy ConditioningVerdict; 0 = none), or one rung
    //!     (\c kQuotientRasterRung) above \a xRun, whichever is larger.
    //! Public so a fixed-D gate asks the pilot's own question (GPW_MnO2 ..._PilotSeesTheBallRasterMissAtFixedD).
    struct RasterTermVerdict { double need=0.0; bool energyOver=false, unstationary=false; };
    static RasterTermVerdict JudgeRasterTerm(const GridAuditTerm& T, double xRun, double target, bool onH, const std::optional<double>& minFD,
                                             double xConditioning);
    //! \brief THE XC SAMPLER'S INTERPOLATION AUDIT (controller design 2026-11-26, from the user: "we need somehow independently measure
    //! that interpolation on its own merits ... We still need to pump it through Vxc to get an epsilon comparison"; pins 28 + 31).
    //!
    //! On the uniform XC route the term evaluates \f$E_{xc}=\sum_g w_g\,e(\rho_g)\f$ on L0's voxels, and \f$\rho_g\f$ is what the pair
    //! sampler hands it: every pair collocated on its routed level and the levels brought onto L0 spectrally (the raster finish of \c MakeLevelCollocator's levels) --
    //! an INTERPOLATION \f$\rho^{\rm int}\f$ of \f$\rho[D]\f$.  This audit measures that interpolation alone: at the converged D, on L0's
    //! OWN points and weights, against \f$\rho[D]\f$ evaluated DIRECTLY at the same points (the density's own pointwise evaluation,
    //! \c G_RasterTransform::Sample).  Same points, same weights, so L0's quadrature error cancels out of it completely.  With
    //! \f$\delta\rho_{\sigma g}=\rho^{\rm int}_{\sigma g}-\rho_\sigma[D](r_g)\f$:
    //!   - first order (the exact derivative):      \f$\delta E^{(1)}=\sum_g w_g\sum_\sigma v^\sigma_g\,\delta\rho_{\sigma g}\f$, \f$v\f$ at \f$\rho[D]\f$;
    //!   - its second-order check:                  \f$\delta E^{(2)}=\tfrac12\sum_g w_g\sum_{\sigma\sigma'} f^{\sigma\sigma'}_g\,\delta\rho_{\sigma g}\delta\rho_{\sigma' g}\f$;
    //!   - the RIGOROUS first-order bound:          \f$|\delta E^{(1)}|\le\|v\|_\infty\,\|\delta\rho\|_1\f$, \f$\|\delta\rho\|_1=\sum_g w_g\sum_\sigma|\delta\rho_{\sigma g}|\f$;
    //!   - the direct difference:                   \f$\delta E=\sum_g w_g\,[e(\rho^{\rm int}_g)-e(\rho[D](r_g))]\f$ (a negative interpolated
    //!     value is evaluated as 0, the functional's own domain);
    //!   - the matrix:                              \f$\delta H^\sigma_{ij}=\sum_g w_g\,\phi_i\phi_j\sum_{\sigma'}f^{\sigma\sigma'}_g\delta\rho_{\sigma' g}\f$,
    //!     the pair sampler's own adjoint for \f$\phi_i\phi_j\f$ (it differs from the point product only at second order); max over blocks.
    //!   - THE WHOLE MATRIX (the user, 2026-11-26: "Do we also need to interpolate phi_i(r) phi_j(r) in the integrand?" -- yes, the gather
    //!     does): \f$H^{\rm ref}_{ij}=\sum_g w_g\,\phi_i^*(r_g)\phi_j(r_g)\,v(\rho[D]_g)\f$ with BOTH \f$\rho[D]\f$ and every \f$\phi_i\f$
    //!     evaluated directly at L0's points (each block's own values), against the production collocate + gather
    //!     \f$H^{\rm prod}=P^\dagger v(\rho^{\rm int})\f$; \c maxAbsΔH is \f$\max|H^{\rm prod}-H^{\rm ref}|\f$.  The gather \f$P^\dagger\f$ is the
    //!     EXACT transpose of the collocation \f$P\f$ (\c MakeRawIntegrator: \f$v\f$ kept on L0, band-truncated to each coarser level -- the
    //!     adjoint of the zero-pad -- and, for the completion rung's pairs, kept on L0 (\c XCRungFeed B) or injected at L0's points of the rung's
    //!     multiple raster (C), then integrated against \f$\phi_i\phi_j\f$ on the pair's routed level), so
    //!     \f$H^{\rm prod}=\partial E^{\rm prod}/\partial D\f$ (gate \c GPW_XC.RawConsistencyFD).  PARSEVAL: on a level of band \f$B\f$,
    //!     \f$\sum_g w\,\phi_i\phi_j\,v=\Omega\sum_{G}\widetilde{\phi_i\phi_j}^*(G)\,\tilde v(G)\f$; when \f$\phi_i\phi_j\f$ has no content
    //!     outside \f$B\f$ (to the routing bound's \f$\varepsilon\f$: \f$|\widetilde{\phi_i\phi_j}(G)|\le\varepsilon\f$ for \f$G\notin B\f$), truncating
    //!     \f$\tilde v\f$ to \f$B\f$ changes the sum by at most \f$\varepsilon\,\Omega\sum_{G\notin B}|\tilde v(G)|\f$, so the SAME bound that
    //!     certifies the collocation certifies the gather; what it does not cover (each level's sampling alias, the finest-level fallback,
    //!     ) is what \c maxAbsΔH measures.
    //! The COMBINING RULE: the sampler's certificate is \f$\max(|\delta E|,\ |\delta E^{(1)}|+|\delta E^{(2)}|)\f$ against its share of \f$\varepsilon\f$;
    //! the bound stands beside it as the worst case.  A miss is the SAMPLER's (raise its rasters, or refuse), never a pilot knob.
    //! REFUSED (the reason) when the run's XC is not the plane-wave fit on the uniform raster -- the only route that interpolates.
    struct XCSamplerAudit
    {
        size_t points=0;                 //!< L0's voxels
        double rhoMax=0.0;               //!< max rho[D] on them
        double maxAbsδρ=0.0;             //!< max |δρ| (summed over spin)
        double l1=0.0;                   //!< \f$\|\delta\rho\|_1\f$
        double vMax=0.0;                 //!< \f$\|v\|_\infty\f$ at rho[D]
        double bound=0.0;                //!< vMax x l1
        double δE1=0.0, δE2=0.0, δE=0.0; //!< first order, second order, direct
        double maxAbsδH=0.0;             //!< max over blocks and spins of |δH_ij| from δρ alone (\f$P^T f\,\delta\rho\f$)
        double maxAbsΔH=0.0;             //!< max |H^{prod}_{ij}-H^{ref}_{ij}|: BOTH interpolations (rho inside v, and phi_i phi_j in the gather)
        double maxAbsHref=0.0;           //!< max |H^{ref}_{ij}|, the scale it is read against
        double chargeInt=0.0, chargeRef=0.0;   //!< \f$\sum_g w\rho\f$ of each side: a reference that is not rho[D] shows here first
    };
    Outcome<XCSamplerAudit, std::string> AuditXCSampler() const;
    //! \brief WHAT THIS RUN'S CLIENT CONSUMES (user ruling 2026-10-31, doc/GridEpsilonPlan.md §1): the measure the one accuracy target
    //! is judged on.  A calculation built on its own answers an \c Energy; one a \c SolidSession builds for a geometry point (a
    //! surface, forces, a relaxation) answers \c MatrixElements.  The run answers it from who built it -- the user never picks a metric.
    ClientConsumes Consumes() const override;
    //! \brief The setup with THIS run's raster sizing FROZEN into it (C2 step 3): the tolerances the pilot audit settled on, marked
    //! resolved -- what a \c SolidSession steps the rest of its surface on, so every point samples on the same rasters (a re-sized raster
    //! per point would make the surface discontinuous).  The setup itself when its rasters were resolved already.
    std::shared_ptr<const SolidSetup> SizedSetup() const;
    //! \brief What the pilot COST (C2 step 3; the controller's condition: a user pays it, so it is reported and gated, never hidden): its
    //! audit rounds, and the SCF iterations of its re-convergences (on top of the run's own).  All zero on a resolved setup.
    //! settled: every term met its target (not the round cap, and no STATED grid over it).  statedOver: a stated densityEcut or XC mesh
    //! missed the target -- honoured, reported (a `warn` policy row), and NOT settled (pin 31 rule 3; lane G's Si Γ catch, 2026-11-07).
    //! \c xcQuadratureBuilds: the run's own XC quadrature builds over the whole run, pilot rounds included (hub option B stage 3 (1): a
    //! round that keeps the mesh keeps its quadrature, so a pilot that never moves the mesh builds ONE; references are not counted).
    //! \c phiBuilds / \c gradBuilds / \c imageBuilds: the Φ, ∇Φ and image-record builds of the run's δ fits and the references it shared its
    //! tables with, over the whole run (stage 3 (2): one per (block, quadrature)).  \c retiredPhiStoresAlive: stores of REPLACED quadratures
    //! still alive -- must be 0 (a climbed mesh's tables are freed, never piled up).
    //! \c hubbardSetBuilds / \c a1SetBuilds: the +U projector set and the periodic A1 set built over the whole run, every Hamiltonian counted
    //! (the run's rounds, the references, a band path): one per geometry point, handed to all of them (user 2026-12-20: no new f per reference).
    struct RasterPilotCost { int rounds=0; size_t reconvergeIterations=0; bool settled=false; bool statedOver=false; size_t xcQuadratureBuilds=0;
                             size_t phiBuilds=0, gradBuilds=0, imageBuilds=0, retiredPhiStoresAlive=0;
                             size_t hubbardSetBuilds=0, a1SetBuilds=0;
                             size_t vlocLongBuilds=0, vlocLongAsks=0;     //!< the point's V_loc long store (GridOwnershipDesign S3): matrices built / asked
                             size_t rasterGridBuilds=0, rasterGridAsks=0;     //!< the point's r-grid registry (S3b): r-grid objects built / asked
                             size_t blockBuilds=0, blockAsks=0;   //!< the point's GPW blocks (S4c step 4; were the S4b cores): built / asked
                             size_t kbBuilds=0; };                //!< KB channel sets built over the point's blocks
    RasterPilotCost PilotCost() const;
    //! \brief THE EGG-BOX GATE (doc/GridEpsilonPlan.md §5 verdict 5): every atom translated rigidly by \a shift (bohr), basis and Hamiltonian
    //! rebuilt there (the molecular basis remade from the setup's frozen recipe), the SAME AO density matrix restored (a rigid
    //! translation moves every function with its atom, so D is unchanged), and every term compared -- with the same GridAuditResult.
    //! An exact method is translation-invariant: every ANALYTIC term must read max|dH_ij| = dE = 0, and the raster terms' dE / dH are
    //! the egg-box.  FIXED-D, and sufficient as a gate: at a converged (stationary) D the self-consistent egg-box differs from this only
    //! at second order.  THROWS on a plane-wave run, on an imposed group (the SALC phases follow the origin, so blocks would not match
    //! function for function), and on a setup resolved from a pre-built basis (no recipe to remake it at the shifted atoms).
    Outcome<GridAuditResult, ResourceRefusal> EggBox(const rvec3_t& shift) const;   //!< refused on resources as \c GridAudit
    //! \brief THE XC-MESH AUDIT: the run against the SAME rasters with the XC quadrature replaced by \a reference, at the same D, term by
    //! term -- the gate of an atom-centred mesh, which the egg-box cannot see (the mesh moves with the atoms).  The pilot's nested Becke
    //! ladder is this comparison against \c qcMesh::BeckeAngularRungAbove and \c BeckeRadialRungAbove; a test gates a settled mesh against a rung of its own choosing.
    Outcome<GridAuditResult, ResourceRefusal> MeshAudit(const qcMesh::MeshParams& reference) const;   //!< refused on resources as \c GridAudit
    //! \brief THE TOLERANCE AUDIT (lane A 2026-11-29, the tier-escape gates; controller, from the user: "can a short test capture it?"): the
    //! run against the SAME rasters, ball and XC mesh with the GPW evaluator's tolerances replaced by \a reference, at the same D, term by
    //! term -- one independent route per tolerance a change can move a number through: every pair on the finest level (\c pairRoutingEps
    //! 1e-300) against the pair routing, a tighter collocation floor (\c densityEps) against the D-aware screen.  \a name names the
    //! reference in the report.  THE D: the last iterate's when the run has iterated, else -- straight after \c PrepareRestart -- the
    //! RESTORED D, so a saved state is probed at its own density with NO SCF iteration (the short tier's fixed-D gates; doc/OpenWork.md
    //! §3 "Tier escapes").  THROWS on a plane-wave run, or before any D (a \c Prepare that has not iterated).
    Outcome<GridAuditResult, ResourceRefusal> ToleranceAudit(const BasisSet::Gaussian::GPWTolerances& reference, const std::string& name) const;   //!< refused on resources as \c GridAudit
    //! \brief The SELF-CONSISTENT channel response at q = 0 over the run's Hubbard manifolds
    //! (doc/LinearResponsePlan.md stage R2): \f$(1-\mathcal R_0\mathcal K)\,\delta D=\mathcal R_0V_J\f$ with the
    //! Hamiltonian's ANALYTIC kernel (Hartree + ALDA f_xc; +U frozen or at U = 0 answers zero, H4), linearised
    //! about the converged orbitals' own density.  Reports \f$\chi_0\f$, \f$\chi\f$ and
    //! \f$U_I=(\chi_0^{-1}-\chi^{-1})_{II}\f$ (eV) as it computes.  In a cell of \f$N\f$ primitive cells that
    //! U is the LR-cDFT U of that supercell (Timrov §III) -- the finite-size limit is R3's q-mesh.
    //! ★ +U IS FROZEN FOR THE WHOLE SOLVE, and restored after (doc/LinearResponsePlan.md §3d Q6): linear-response
    //! U is DEFINED with V_Hub held at its ground-state value (Timrov eq 20), so the +U term contributes no kernel.
    //! \a perturbed: the channels J to perturb (indices into the term's manifolds); EMPTY = the manifolds that
    //! carry a +U (hp.x's "Hubbard sites"), or every manifold when none does.  Every channel is MEASURED; U is read
    //! from the J x J inverse, because an inverse-response U depends on the set it spans (§3d Q10).
    //! FAILS on an inverted/unresolved pair (E1) or a Krylov solve short of \a krylov.tol.  THROWS when the run
    //! carries no +U manifold, reduced its k-mesh (D5), or has a REAL TRIM block (plan the response at setup,
    //! \c RunOptions::Solid::responseQMeshes: the real-block response face is not built).
    //! \note const, although it freezes and unfreezes the +U term: the Hamiltonian comes back exactly as it was.
    Outcome<Response::SelfConsistentResponse,Response::ResponseFailure> HubbardLinearResponse(
        const KrylovParams& krylov={.tol=1e-8}, std::vector<size_t> perturbed={}) const;
    //! \brief The same over the \a Nq q-MESH (doc/LinearResponsePlan.md §3d, R3 step 4): one ground state and one
    //! kernel, a Krylov solve per (q, perturbed channel), each q reported as it finishes; then \f$\chi_0\f$, \f$\chi\f$
    //! and \f$U=(\chi_0^{-1}-\chi^{-1})_{II}\f$ over the q-mesh's SUPERCELL (hp.x's definition) -- the U of an
    //! ISOLATED perturbation in that supercell, which converges with \a Nq.  \a Nq = 1 is the call above.
    //! FAILS as the q = 0 call does, and on a q-mesh that does not divide the k-mesh.
    //! \a res: how finely each manifold is split into channels (OpenWork §2 "Response: REPORT orbital-resolved channels"):
    //! \a perturbed still names MANIFOLDS, and every channel of a named manifold is perturbed; the result's \c group maps each
    //! channel back to its manifold, and the U lines add the 1x1 inversion (Macke 2024's pointwise) to hp.x's full one.
    //! \param Nq the q-mesh; it must divide the k-mesh.
    //! \param krylov the solver's controls.
    //! \param perturbed the manifolds to perturb; empty as in the q = 0 call.
    //! \param res the channel resolution, above.
    //! \param qStars (doc/KAxisPlan.md P3, Q9): solve ONE q per star of the ground state's group and generate the rest; asserts
    //!        the state has that group, so one member is solved directly as an audit (a disagreement FAILS).  Manifold only.
    //! \param littleGroupK (doc/KAxisPlan.md P5, D5-a): solve each (q, perturbed channel) on one k-block per orbit of its little
    //!        group -- the ops of the ground state's group that keep q and the perturbation, each MEASURED on the orbitals first
    //!        (§5 ruling 1: a state that broke an op loses it; none kept = the full mesh).  Exact: χ equals the full-mesh χ.
    Outcome<Response::QMeshResponse,Response::ResponseFailure> HubbardLinearResponse(
        ivec3_t Nq, const KrylovParams& krylov={.tol=1e-8}, std::vector<size_t> perturbed={},
        Response::HubbardResolution res=Response::HubbardResolution::Manifold,
        bool qStars=false,
        bool littleGroupK=false) const;
    //! \brief The INTER-SITE \f$V_{IJ}\f$ of a q-mesh response (doc/LinearResponsePlan.md §5 R4 row): every home-cell row of
    //! \c QMeshResponse::Interaction off its diagonal, with the PAIR's geometry -- what a reader of a V needs is "between which two
    //! atoms, how far apart".  Sorted by distance.
    //! ⚠ A FINITE q-MESH ALIASES V: each entry is the SUM over every image of \c to that differs by a q-mesh SUPERCELL translation;
    //! \c R and \c distance name its NEAREST member.  So an entry is one bond only when the supercell is large enough to separate the
    //! neighbours -- measured on Si 2x1x1 (2026-10-05): three of site 0's four equivalent nearest bonds fold onto ONE entry (1.28 eV)
    //! and the fourth is alone (-0.016 eV), both at d = 4.44 bohr.  Read V on a mesh whose supercell separates the CoordinationSphere you care about.
    struct InterSiteV
    {
        size_t  from=0, to=0;   //!< channel indices of the response's labels (= manifold indices when one channel per manifold; from = home cell)
        ivec3_t R;              //!< the image of \c to, in primitive lattice vectors
        double  distance=0;     //!< bohr
        double  V=0;            //!< Hartree
    };
    std::vector<InterSiteV> InterSiteHubbardV(const Response::QMeshResponse&) const;

    //! \brief The FINITE-DIFFERENCE cross-check of \c HubbardLinearResponse -- LR-cDFT's own definition
    //! (Cococcioni & de Gironcoli 2005; Timrov §III): perturb manifold \a J with the static \f$\pm\alpha\hat P_J\f$
    //! (QE's \c Hubbard_alpha), re-converge each with +U FROZEN (as the linear response holds it), and difference
    //! every channel's occupation: \f$\chi_{IJ}=[n_I(+\alpha)-n_I(-\alpha)]/2\alpha\f$.  No kernel, no solver: the
    //! independent route to suspect a DFPT number with (user, 2026-09-29).  At q = 0 of THIS cell only -- a
    //! q-mesh number is checked in the matching supercell.
    struct FiniteDifferenceChi
    {
        std::vector<std::string> labels;   //!< every channel (the measured set)
        size_t perturbed=0;                //!< J
        double alpha=0;                    //!< the step (Hartree)
        rvec_t nPlus, nMinus;              //!< the channel occupations at +alpha and -alpha
        rvec_t chi;                        //!< \f$\chi_{IJ}\f$ per I, 1/Hartree
        bool   restored=false;             //!< the closing unperturbed, unfrozen SCF converged
    };
    //! Three SCFs (+alpha, -alpha, then the unperturbed state RESTORED, unfrozen), each a fresh stage with
    //! \a params.  FAILS with the first perturbed SCF that does not converge (the state is still restored).
    //! THROWS when the run carries no +U manifold, \a J is out of range, or the setup built REAL TRIM blocks (the
    //! Hubbard probe is complex-only: state \c RunOptions::Solid::responseQMeshes = {{1,1,1}}; a deck does it).
    //! \a reseed: false (default) starts each SCF from the CURRENT state; true starts each from the run's SEED
    //! STRATEGY (R2 gate (b)'s route) and restores from the ground-state density kept aside.  ⚠ A restart sees the
    //! MIXING undressed (measured 2026-09-29, Si Γ): its error vectors are one mode, DIIS keeps 2 of them, so a
    //! relax of 1.0 diverged where it converges from the seed; relax 0.2 restarts cleanly.  Tune \a params, not
    //! this flag.  ⚠ The re-seed is the iterator's PLAIN seed path (\c opts.seed only -- no IonicSAD site
    //! targets), so a MAGNETIC run keeps reseed=false.
    Outcome<FiniteDifferenceChi,SCFFailure> HubbardFiniteDifferenceChi(size_t J, double alpha, const SCFParams& params,
                                                                        bool reseed=false);

    // ⛔ Energy() / EnergyTerms() / TotalCharge() / Density() DELIBERATELY DO NOT LIVE HERE any more
    // (doc/OpenWork.md N1/T1).  They are on Converged, reachable only through Converge()/Result(), because
    // every one of them used to return a plausible number from a run that had failed.

    //! \brief WHICH XC quadrature this run actually used, after \c Auto was resolved.
    //!
    //! Exposed because the resolution is a real decision made here on the run's behalf, and a caller that
    //! wants to reproduce, pin, or report the run needs to see what was chosen rather than re-deriving it.
    qcMesh::MeshParams  ResolvedQuadratureMesh() const;

    //! \brief The GPW (Bloch) basis this run built, for a caller that must ASK IT SOMETHING -- e.g. build a
    //! fit basis to take a Fourier component of the converged density.
    //!
    //! Exposed for the same reason \c ResolvedQuadratureMesh is: the facade MADE this object on the run's behalf,
    //! and a campaign diagnostic that needs to interrogate it should not have to rebuild a second one and
    //! hope the two agree.  It is a const view -- the calculation keeps ownership.
    const BasisSet::Complex_BS& Basis() const [[clang::lifetimebound]];

    //! The point's Hamiltonian's \c MissingdE_dε over its Bloch basis: the terms (and the overlap) without a cell gradient, each named,
    //! plus the mesh partition's refusal.  (Public: see \c CalculationImp's geometry derivatives.)
    std::vector<std::string> MissingdE_dε() const override;
    //! The stress at the stage's density and its W on \a cell (see \c CalculationImp::MakeStress).
    rmat3_t   MakeStress() const override;
    //! \brief The point \c MakePoint built, converged (the base's \c ConvergeFrom: cold runs every stage, carried the last) from
    //! \a carry's density (already moved onto this point's basis by the model's rule, \c MoveOntoThisBasis), then the pilot sizes the
    //! rasters on an unresolved setup and the point files its run total.  \a carry's displacement is not filed (the solid's restart
    //! summary has no such key).
    void ConvergeFrom(std::optional<GeometryCarry> carry, const std::vector<SCFStage>& schedule) override;

private:
    //! \name THE FD RESPONSE ORACLE'S DOOR (src/Response/tests, ruling D6) -- the converged run's Hamiltonian,
    //! wave function and composite basis, which the facade deliberately does not expose.  Friend only.
    //!@{
    friend class ::ResponseFacadeTests;
    qchem::Hamiltonian::cHamiltonian&       ResponseHamiltonian () const [[clang::lifetimebound]];
    const WaveFunction::cWaveFunction&      ResponseWaveFunction() const;
    //! The handle on the run's +U term (user ruling 2026-12-12), or null when the run has none.  It is the CURRENT one: a pilot rebuild
    //! replaces it with the Hamiltonian, which the friend checks (no handle onto an old term survives a rebuild).
    const qchem::Hamiltonian::HubbardHandle* ResponseHubbard   () const [[clang::lifetimebound]];
    //!@}
    //! \name THE FORCE GATES' DOOR (src/Calculation/tests/ForceFacade.C; lane B 2026-11-09) -- what the per-term derivative gates need of a
    //! converged run beyond its protected Hamiltonian, basis and density (which the friend reads itself): the run's structure, a D restored
    //! on the run's basis, and every term's energy at a strained point with D frozen.  The per-term force, virial and matrix lists are the
    //! Hamiltonian's INTERNAL faces (CleanCode D-TERMS-OMIT-HF step 4), which the test reaches itself.  Friend only.  (The whole list of
    //! refusals is the public \c MissingdE_dR / \c MissingdE_dε since V-PES-ISP step 1: the friend-only doubles are retired.)
    //!@{
    friend class ::BandsTests;
    //! \name THE BAND GATES' DOOR (src/Calculation/tests/Bands.C): the band engine run on the RUN'S OWN basis and Hamiltonian at the
    //! converged density -- the reference the path pass must reproduce to roundoff at the mesh's own k.  Friend only.
    //!@{
    //! One block's eigenvalues: its k (fractional) and spin channel.
    struct BandBlock { rvec3_t k; Spin s; rvec_t e; };
    //! Every block of \a bs, diagonalised with \a ham refreshed at the converged density (the engine \c MakeBands runs on its path basis).
    std::vector<BandBlock> DiagonaliseAtConvergedD(const BasisSet::Complex_BS& bs, const qchem::Hamiltonian::cHamiltonian& ham, size_t numBands) const;
    std::vector<BandBlock> RunBasisBandsAtConvergedD(size_t numBands) const;   //!< the engine on the run's own basis and Hamiltonian
    //!@}
    friend class ::ForceFacadeTests;
    const Structure&                        ForceStructure       () const;   //!< the run's structure: what the per-term forces take
    rmat3_t                                ForceVirial          () const;   //!< MakeVirial at the converged D and its energy-weighted W
    //! THE STRAIN GATES' DOOR (doc/Records/CellHalf_Design.md §5; lane H 2026-11-10): every term's energy at the point of \a cell (this run's
    //! cell strained, the atoms at the same fractional positions, carrying the setup's sizing box) with the converged per-block D FROZEN on
    //! that point's basis (no SCF).  The strain finite difference of two such samples (their \c ΔE) is what each term's virial must equal.
    Hamiltonian::TermEnergyValues           FrozenTermEnergiesAt (const UnitCell& cell) const;
    //! THE PIN-32a DOOR (lane S 2026-12-16): \a state's per-block D restored on this run's basis (no SCF; \a state is \c FixedD with its
    //! blocks' D moved).  The test refreshes the run's Hamiltonian on it, so it is for a finished run only; the finite difference of the
    //! terms' energies along a dD is what Tr(H dD) must equal (doc/Pins.md pin 32a).
    std::unique_ptr<ChargeDensity::cDM_CD>  ForceDensityAt       (const SavedState& state) const;
    //!@}
    //! \name THE BUILD, in the two halves Restart needs a gap between (the fingerprint is judged against
    //! the BUILT basis, before anything expensive that depends on the seed)
    //!@{
    struct BuildOnly {};
    explicit SolidCalculation(BuildOnly);
    //! THE GEOMETRY POINT over \a setup (doc/CalcNetworkReview.md §2): the Bloch basis at \a lat's geometry, its vetting report,
    //! and the electron configuration over its k-blocks.  Every DECISION was made by \c SolidSetup::Resolve; this only builds.
    //! \a mol: the molecular basis AT \a lat's geometry (the setup's own at the reference; a geometry step's, made from its recipe).
    void BuildPoint(std::shared_ptr<const SolidSetup> setup, const Lattice_3D& lat, std::shared_ptr<const BasisSet::Real_BS> mol);
    //! The +U manifolds' groups and radials, the Hamiltonian, the accelerator, the seed (\a seed, or
    //! \c opts.seed when null), the iterator and the run banner.
    //! \a accel: the first stage's accelerator, as asked.  \a start: Restored = \a seed is a SAVED state (Restart); PilotRound = the
    //! D the raster pilot audited, on the grids it changed; Fresh = a seed, or a carried D (a geometry step: the Hamiltonian moved with the
    //! atoms).  The Auto accelerator policy reads the first two as a restored stage; the GDM direction policy tells them apart.
    //! \a adopt: \a seed is a converged state whose orbitals \c Adopt installs (SeedRole::Adopted: the iterator builds nothing from it).
    void BuildRun(std::unique_ptr<qchem::ChargeDensity::ρ> seed, const SCFParams& params,
                  SCFAccelerators::Type accel, SCFRecipe recipe, StageStart start, bool adopt=false);
    //! \brief BuildRun's FIRST HALF (V-PES-ISP step 3.1): the point's static Hamiltonian -- the +U manifolds' groups and radials, the
    //! Hamiltonian over this point's basis and meshes, and the quotient range audit of its static terms, whose setup ladder rebuilds the
    //! point one raster rung finer (\c BuildPoint) and builds again.  Reads \a params only for the XC sampler's density gate.  Nothing
    //! here depends on the density the run will start from.
    void BuildHamiltonian(const SCFParams& params);
    //! Policy \c RestoredStart for the RESTORED stage whose accelerator was just chosen: what its saved density is to the iterator; files the row.
    qchem::SCFIterator::SeedRole RestoredRole(const SCFParams& params) const;
    //! \brief BuildRun's SECOND HALF (V-PES-ISP step 3.1): the run's start on the Hamiltonian \c BuildHamiltonian built -- the
    //! accelerator, the seed (\a seed, or \c opts.seed when null), the iterator, the seed's range audit, the probes and the run banner.
    //! The arguments are \c BuildRun's.
    void StartFrom(std::unique_ptr<qchem::ChargeDensity::ρ> seed, const SCFParams& params,
                   SCFAccelerators::Type accel, SCFRecipe recipe, StageStart start, bool adopt);
    //! \c PrepareRestart's body; \a adopt builds the iterator to ADOPT the restored state (\c Adopt) instead of iterating from it.
    static Outcome<std::unique_ptr<SolidCalculation>, RestartRefusal>
        PrepareRestartAs(const std::string& path, std::shared_ptr<const SolidSetup> setup, const SCFParams& params, Observer onIteration,
                         bool adopt, bool geometry=false);
    //! \c Adopt's install-and-verify on a \c PrepareRestart-built calculation: \a state's orbitals installed (their orthonormal-frame
    //! coefficients rebuilt on each block's own LASolver), then the eigenpair residual measured once.  Returns the residual (Hartree),
    //! or the reason nothing was adopted: \a state saved no orbitals, or the run's fill does not reproduce the saved occupations.
    Outcome<double,std::string> AdoptSavedOrbitals(const SavedState& state, const SCFParams& params);
    //! \name THE GEOMETRY POINT a SolidSession steps to (step 8)
    //!@{
    friend class tBOSurface<SolidGeometryModel, SolidCalculation>;   //!< the BO driver builds its points through MakePoint
    //! \brief A GEOMETRY POINT BUILT UP TO ITS HAMILTONIAN (V-PES-ISP steps 3.3, 3.5): the model's point \a at (its cell, lattice and
    //! basis at R), its basis and meshes built (\c BuildPoint) on the model's setup re-bound for a geometry client, its run rasters
    //! admitted, and its static Hamiltonian (\c BuildHamiltonian, \a startParams being the stage it will start on: the XC sampler's
    //! density gate reads them).  Nothing is seeded: \c MissingdE_dR / \c MissingdE_dε answer here, before any SCF is spent, and
    //! \c ConvergeFrom starts it (the driver moves its carry by \c SolidGeometryModel::DensityCarry).  \a onIteration: the driver's
    //! observer, attached before the point's first iteration.  \a control: the driver's run control, handed over BEFORE the SCF (null:
    //! the process's default).  THROWS \c policy::Refused on resources.  The BO driver's typed door (\c tBOSurface).
    static std::unique_ptr<SolidCalculation> MakePoint(const SolidGeometryModel& model, const SolidGeometryPoint& at,
                                                       const SCFParams& startParams, Observer onIteration, std::shared_ptr<RunControl> control);
    //! THE ENERGY-WEIGHTED DENSITY W = Σ f ε c c^† over the Bloch blocks, weighted and composed exactly as the converged density (the
    //! wave function's \c MakeEnergyWeightedDensity, user ruling 2026-12-14, its spin pairs projected as \c RestoreDensity projects a
    //! D): the Pulay term's input, Tr(W ∂S/∂R) in a force and Tr(W ∂S/∂ε) in a stress, on ANY solid basis (a plane wave's overlap
    //! derivatives are zero; a Bloch Gaussian's are not).  THROWS before a converged run.  The base's W, composed as the solid's D.
    BlockedMatrix MakeEnergyWeightedDensity() const override;
    //!@}
    //! Point + run, no SCF: \c Prepare's whole body.
    void BuildFirstStage(std::shared_ptr<const SolidSetup> setup, const SCFParams& params, SCFAccelerators::Type accel, SCFRecipe recipe);
    friend class ::FixedDCanaryTests;   //!< tests/FixedDCanary.C: the point and its Hamiltonian at a restored D, no iterator
    friend class ::DeckTests;   //!< tests/Deck.C: an inline deck and its named twin build the same fingerprint
    //! The rest of an annealed schedule after its stage 0 (\c AtGeometry's cold first point).
    void RunRestOf(const std::vector<SCFStage>& schedule);
    //! This run's saved-state fingerprint, with \a kT the recipe's temperature (the base's record: \c RecordState).
    StateFingerprint Fingerprint(const Smearing& smearing) const;
    //! \name THE STATE HOOKS (\c Calculation's template method, V-FACADE-STATE)
    //!@{
    void                    RecordState(StateRecord&, std::optional<Smearing> smearing) const override;   //!< the base's keys + the solid's (\c AddSolidKeys)
    std::string             StateKind() const override {return "solid";}
    const Structure&        StateStructure() const [[clang::lifetimebound]] override;
    void                    SaveStructure(StateSink&) const override;   //!< the LATTICE: the atoms, the cell and the k divisions
    std::string             StateFunctional() const override;
    std::string             KindTag() const override {return RunOptions{}.label;}   //!< the solid's default label ("gpw") is its name
    void ComposeRestored(BlockedMatrix& D) const override;   //!< the magnetic group's spin pairs projected (\c ProjectSpinPairs)
    void AddBlockIdentity(StateBlock& b) const override;   //!< its k and BZ weight (\c SolidBlockIdentity)
    StateSummary            MakeStateSummary() const override;
    FingerprintMigration    StateMigration() const override {return MigrateSolidFingerprint;}
    bool                    ConsumesSpinsWithoutWidening() const override {return true;}   //!< a solid's seed and imposition read \c spins
    //!@}
    //!@}
    //! Stand up one stage's Hamiltonian + accelerator + iterator, seeded from \a carried when given.  \a params are the
    //! stage's (an \c Auto accelerator is resolved against them).
    //! \a restoredExact set: \a carried is the RESTORED state itself (a restored stage 0 rebuilt on the stage's settings), exact or warm.
    void BuildStage(const std::string& why, SCFAccelerators::Type, SCFRecipe, std::unique_ptr<qchem::ChargeDensity::cDM_CD> carried, const SCFParams& params,
                    std::optional<bool> restoredExact=std::nullopt);
    //! Build this stage's accelerator: resolve \a asked (\c Auto, see \c RunOptions::accelerator) under \a recipe for \a params
    //! and the stage \a kind (qchem.SCFRecipe: \c ChooseAccelerator), and record them for the banner, the recipe's report and for the
    //! stages that re-resolve it.  RETURNS it: the caller adopts it WITH the iterator built on it (\c AdoptIterator).  THROWS (policy::Refuse)
    //! on a recipe that refuses the stage's kT.
    std::unique_ptr<SCFAccelerators::SCFAccelerator> MakeAccelerator(SCFAccelerators::Type asked, SCFRecipe recipe, const SCFParams& params, SCFStageKind kind, StageStart start);
    //! \name \c Converge's STEPS (\c tCalculation's hooks)
    //!@{
    const Setup& GetSetup() const [[clang::lifetimebound]] override;
    //! One stage: the audit RSS preflight (FALSE = refused before any iteration), the restored step and the recipe's knobs, then
    //! \c IterateStage (and its one conditioning-aware restart).
    bool RunStage(const SCFParams& params) override;
    //! POLICY MinimumCheck on a solid (doc/MinimumCheckPlan.md M6): a STATED check only (its setup made every Bloch block complex), behind
    //! the gap screen; a smeared stage is not checked.  WARN only: a solid does not step off a saddle (M4 is the molecule's).
    std::optional<policy::MinimumCheckReading> CheckMinimum(const SCFParams& params) override;
    //! A schedule's stage: stage 0 runs on the standing graph when that graph has not iterated and was built for the stage's accelerator,
    //! recipe and kT (what \c Prepare built for the setup); otherwise the stage is rebuilt over the density the last stage reached (over the
    //! seed, before any SCF).  Every later stage is rebuilt over the carried density, MOM continuation included (\c BuildStage).
    void EnterStage(const SCFStage& stage, size_t index) override;
    void RebuildFromGraphStart(const SCFStage& stage) override;   //!< a stage 0 the standing graph was not built for (CalculationImp::StandOrRebuild)
    //! THE COLD STAGE of policy RestoredOffDirectMinManifold (CalculationImp::GoColdIfOffManifold): a new graph on accelerator Null from the
    //! stopped stage's density.
    bool RunColdStage(const SCFParams& cold, std::vector<std::string> deviations, const std::string& why) override;
    void LeaveStage(size_t index, size_t count, const SCFParams& params) override;   //!< the campaign's per-stage summary line
    void FinishSchedule(const SCFParams& last) override;                              //!< the raster pilot, after the FINAL stage
    //!@}
    //! The stage's SCF after its own adjustment (a restored Auto stage's linear step capped at 0.3): iterate, take the density, report.
    Outcome<Converged, SCFFailure> IterateStage(const SCFParams& params);
    //! \name THE PROOF'S ANSWERS (\c tCalculation's hooks): the one place a failure is ranked, so \c Converge() and \c Result() cannot drift
    //!@{
    std::optional<SCFFailure>             MakeFailure()      const override;
    //! The frames' hooks (\c CalculationImp): the current basis's overlap spectrum and the deck's ortho with \c numBands.
    OrthoChoice                           FramesOrtho()      const override;
    policy::OrthoFloorInputs              FramesOrthoFloor() const override;
    qchem::SCFIterator::TraceColumns::ErrorColumns ErrorTrace() const override;   //!< the error/ε columns (CalculationImp::ErrorTrace)
    std::optional<std::string>            NoNearNullTraceBecause() const override;   //!< a plane-wave basis: orthonormal
    //! Replace the run's basis (null: drop it), forgetting the frames built on the old one: every basis reset goes through here.
    //!@}
    //! Install the composed order probe + observer on the current iterator (see the .C for why the
    //! facade takes both hooks and hands the caller's back through them).
    void AttachProbes();
    //! A Becke XC mesh's name as the pilot prints a rung: the rule THIS run's mesh builds (site-adapted on an invariant mesh).
    std::string BeckeName(const qcMesh::MeshParams& m) const;
    //! The ONE comparison under both audits: the run against a reference built on \a raster at the atoms shifted by \a shift (zero
    //! for the raster audit), at the same D, term by term, in a reference run (\c report::SubRun) started \a by the operation that asked
    //! ("gridAudit" | "gridPilot" | "meshAudit" | "toleranceAudit" | "eggBox").  \a reference names the reference in the report.  \a quadratureMesh: the reference's XC
    //! quadrature (null = the run's own; the pilot's nested Becke audit passes the next ladder rung).  \a ballScale: the reference's density
    //! G-ball cutoff over the run's (1 = the run's own; the pilot's nested ball audit passes 2 -- \c cutoffFactor when the ball is auto,
    //! \c densityEcut when it is stated).  \a keep: when given, also hands back the comparison's ΔH = H_run - H_reference (every term, a
    //! value: the reference may die) -- the climbs' caches (\c CalibrateRasters: the Becke climb keeps its XC term, the density ball's climb
    //! its Hartree term), which compare two REFERENCES through the run's: ΔH − ΔH, both against the one run sample of \a at.
    //! \a at: the fixed D and its density on the run's basis (\c MakeFixedDPoint), the caller's, shared by every comparison it makes.
    struct FixedDPoint;
    GridAuditResult CompareAtFixedD(const char* by, const FixedDPoint& at, const BasisSet::Gaussian::GPWTolerances& raster, const rvec3_t& shift,
                                    const std::string& reference, const qcMesh::MeshParams* quadratureMesh=nullptr, double ballScale=1.0,
                                    std::optional<qchem::Hamiltonian::ΔH<dcmplx>>* keep=nullptr) const;
    //! The D every fixed-D audit compares at, with each block's overlap on the run's basis: the last iterate's (its wave function), else
    //! the D \c PrepareRestart restored.  THROWS when the run has neither.
    SavedState FixedD() const;
    //! \brief The fixed D (\c FixedD) and its density RESTORED ONCE on the run's basis: what one caller hands to every \c CompareAtFixedD it
    //! makes while it holds D and the run's basis fixed (a pilot round, with its two references and every climb rung; a postSCF audit).
    //! The run's side of a comparison is then the same density object each time, so refreshing the run's Hamiltonian on it again is a
    //! read of what that density already keeps (its \c ProjectionMemo, the samplers' density state).  A restore per comparison built the
    //! same density anew, and every refresh collocated it again: the lane G census (2026-12-06) found that this was every duplicate
    //! collocation of a run's D (MnO Γ 7, Si Γ 2), once the D-value memo that hid them was deleted.  Valid until the run's basis or D
    //! moves (a pilot round's re-convergence rebuilds both: the next round makes its own).
    struct FixedDPoint
    {
        SavedState state;                                     //!< the D (\c FixedD); its overlaps are the run's basis's
        std::unique_ptr<qchem::ChargeDensity::cDM_CD> run;    //!< its density on the run's basis (\c RestoreDensity), never null
        //! The run's Hamiltonian at this D, sampled ONCE (CleanCode D-TERMS-OMIT-HF step 3c): every comparison's first operand, so two
        //! comparisons' ΔH share it (the climbs' ΔH − ΔH) and the run's term blocks are built once per point, not once per comparison.
        std::optional<qchem::Hamiltonian::TermValues<dcmplx>> runTerms;
        std::vector<hmat_t<dcmplx>> runH;   //!< the run's whole H on each channel (spin outer, blocks inner): the near-null reading's level
    };
    FixedDPoint MakeFixedDPoint() const;
    //! The reference tolerances of a grid audit: every raster demand at what the run's raster DELIVERS plus \a margin.
    BasisSet::Gaussian::GPWTolerances ReferenceRasters(double margin) const;
    //! \brief THE ONE RASTER OF A DENSITY-BALL COMPARISON (lane B 2026-12-11, controller ruling, item 2): the rasters BOTH references of a ball
    //! pair are built on, for the balls \a lowScale and \a highScale x the run's -- \c ReferenceRasters(kReferenceMargin) with each demand raised
    //! to the finest either ball's own ladder delivers (below the rung gate a ball's completion rung sits at twice it, so the LOWER ball can
    //! deliver the finer raster) -- so the pair differs ONLY in the ball.  The record (measured, own rasters against one) is at the definition.
    BasisSet::Gaussian::GPWTolerances BallPairRasters(double lowScale, double highScale) const;
    //! \brief THE EFFECTIVE BALL of \a ballScale x the run's ball (controller ruling 2026-12-11, option A): the finest cutoff the density reaches
    //! on that ball's ladder, in the run's cutoffFactor units (ball x finest level's Ecut / L0's Ecut).  Below the ladder's rung gate the
    //! completion level puts it at relCutoffSafety x the ball; above, it is the ball.  From \c PredictRasterLadderSizes (no level built).
    double EffectiveBall(double ballScale) const;
    //! The smallest ball (a cutoffFactor, on a quarter) whose \c EffectiveBall reaches \a effective: the climb's proposal, made a ball to build.
    //! Throws when no candidate the ladder's rule allows (the ball itself, or the ball / relCutoffSafety under the rung gate) reaches it.
    double BallForEffective(double effective) const;
    //! The round's reference ball, as a multiple of the run's: the smallest ball reaching TWICE the run's effective ball (2 below the rung gate
    //! for a run whose ball x 2 is also under it; 4 when the run's ball is under the gate and twice it is not, e.g. cutoffFactor 8 -> 32).
    double RoundBallScale() const;
    //! \brief What a \c CompareAtFixedD reference on (\a raster, \a ballScale, \a quadratureMesh) will build, in sizes known BEFORE building it:
    //! its ladder's points (the ladder alone is built: no basis block, no Hamiltonian), its XC mesh's points (\c qcMesh::BeckeMeshCost or
    //! n^3), and the run's blocks.  The input of the audit RSS policy (\c AdmitReference).
    AuditReferenceSize SizeReference(const std::string& name, const BasisSet::Gaussian::GPWTolerances& raster, double ballScale,
                                     const qcMesh::MeshParams* quadratureMesh) const;
    //! The same sizes on \a rasterPoints already known (a ladder's predicted or built levels): the XC mesh's points as \c SizeReference
    //! counts them, and the run's blocks when its basis is built (before it, none: the estimate is then a LOWER bound, every term >= 0).
    AuditReferenceSize SizeOnRasters(const std::string& name, double rasterPoints, const qcMesh::MeshParams* quadratureMesh) const;
    //! \brief THE AUDIT RSS POLICY (OpenWork (e), ruled 2026-11-07): may a reference of \a size be built now?  Its calibrated estimate
    //! (\c EstimateAuditFootprint) against \c QueryResourceRoom: REFUSE (returned, with a `resource` policy row) when even the band's low
    //! end will not fit in the FIXED room (the limit less the run's own memory: deterministic, user ruling 2026-11-27), WARN AND RUN (a
    //! `warn` row) when only its high end will not, or will not beside what the scope holds now, silent when it fits.  \a when and \a escape go
    //! into the row and the refusal.
    //! \a policyName and \a noun name the row ("AuditReferenceMemory", "reference"); \a detail is merged into its numbers.
    std::optional<ResourceRefusal> AdmitReference(const AuditReferenceSize& size, const std::string& when, const std::string& escape,
                                                  const std::string& policyName="AuditReferenceMemory", const std::string& noun="reference",
                                                  const report::json& detail=report::json(), bool warn=true, double reserveBytes=0.0) const;
    //! \brief THE RUN'S OWN RASTERS, admitted before its Hamiltonian is built (policy RunRasterMemory, lane B 2026-12-01): the same
    //! calibrated model a reference is sized by (\c SizeReference on the run's tolerances, ball factor 1, the run's XC mesh), judged by
    //! \c AdmitReference.  A 625^3 raster (Si DZVP all-electron under a GTH PP) was OOM-killed 8 minutes into its density fit instead.
    //! The row says WHY the raster is this size: each level's divisions and cutoff, the basis's steepest exponent and, when the setup
    //! has a basis recipe, the species that carries it.  Judged TWICE on one model: \a beforeTheLadder (\c BuildPoint, the ladder's
    //! PREDICTED sizes, no blocks yet: a lower bound that only REFUSES, so the ladder's own G spheres are never built for a run that
    //! cannot fit -- 8.7 GB on the Si DZVP case), and before the Hamiltonian (the built ladder and the run's blocks: refuse or warn).
    std::optional<ResourceRefusal> AdmitRunRasters(const BasisSet::Gaussian::RasterLadderSizes& sizes, bool beforeTheLadder) const;
    //! The pilot's round-0 references (x + 8 and the density ball x 2, each with its Becke rung on a geometry run), admitted BEFORE the
    //! first SCF of a run that will pilot: a refusal then costs nothing.  None on a resolved setup or a plane-wave run.  \a runTablesHeld:
    //! false before \c BuildRun (Prepare), when the run's own XC orbital tables are not built yet, so the room RESERVES them (\c AdmitReference's
    //! \a reserveBytes); true at \c RunStage, which follows BuildRun, so the live figure already holds them.
    std::optional<ResourceRefusal> PilotPreflight(bool runTablesHeld) const;
    //! \brief THE PILOT (C2 step 3, doc/GridEpsilonPlan.md §1): on a setup whose rasters are not resolved, after the FINAL stage converged
    //! with \a params, audit every raster term against references \c kReferenceMargin finer, fit each over-target term's measured tail
    //! (\c GridAccuracy::MeasuredDemand) at the target for what the client consumes (\c Consumes), and -- when any term demands more --
    //! rebuild the point on the raised rasters and re-converge from this D (a restored stage: the Ladder on its GDM rung at kT = 0).
    //! Repeats until every term meets its target (at most \c kPilotRounds); idempotent once settled.  No-op on a resolved setup.
    //! A run on a Becke XC mesh -- energy or geometry, LDA or GGA (\c BeckePilotRoleOf, the molecule's rule) -- also audits that mesh
    //! against the next rung on each axis of the nested ladder, on |dE_xc| or max|dH_xc| as the client consumes
    //! (\c qcMesh::BeckeAngularRungAbove, \c BeckeRadialRungAbove).  When the mesh was the facade's choice (\c quadratureMesh Auto) it CLIMBS at the
    //! audited D (\c ClimbBeckeMesh): round 0 walks the ladder to settled with no re-convergence between rungs, and every later round
    //! is the confirming audit (one raise at most).  A STATED Becke mesh is audited and reported, never raised (the grid is a user decision).
    void CalibrateRasters(const SCFParams& params);
    void RunRasterPilot(const SCFParams& params);   //!< \c CalibrateRasters' rounds; \c CalibrateRasters keeps the run's count across them
    std::unique_ptr<Imp> itsImp;
};

//! \brief THE SOLID POTENTIAL ENERGY SURFACE (doc/CalcNetworkReview.md §3.1, §7; step 8): one fixed \c SolidSetup, sampled at
//! positions (and, within the setup's strain allowance, cells) the caller chooses.  Each \c ConvergeAt builds a new geometry point -- the
//! asked cell (the reference's unless the setup states \c cellStrainAllowance; then any cell within it, every size frozen at the
//! reference's sizing box: the cell half's frozen rule, \c FollowCell) with the atoms moved, its
//! molecular basis remade from the setup's frozen recipe (the trim is NOT re-vetted) -- seeded from the previous point's density
//! carried onto it.
//!
//! WHAT A POINT REFUSES (each a \c PESFailure, never a crash; positions that break the setup's IMPOSED group THROW, ruling Q4 and a wiring
//! defect since \c MakeSolidGeometryRun pairs every geometry run with a map that keeps the group): a
//! basis that, at these positions, would lose functions in the ortho step the trim was decided to avoid (ruling Q3: the frozen
//! basis left its conditioning window -- checked when the setup states an \c orthoTol); a moved cell on a setup with no strain
//! allowance, or one stretched beyond it (\c CellChange); forces (stress) while the point's Hamiltonian names a term without its
//! geometry (cell) gradient (\c NoGradient lists them, \c MissingdE_dR / \c MissingdE_dε, from the session's current point before any
//! SCF, or the first point once built).  Otherwise a converged point carries −dE/dR and σ at its D and energy-weighted W.  +U is held at the setup's values along the surface (ruling Q5).
class SolidSession : public tBOSurface<SolidGeometryModel, SolidCalculation>
{
public:
    //! \a schedule: the SCF recipe -- the first point runs all of it from the setup's seed, every later point its FINAL stage
    //! from the carried density, moved onto the new basis as \a carry says (\c CarryRule: AO coefficients by default).  THROWS on a free Gaussian setup resolved with
    //! \c RunOptions::quadratureMeshSymmetric (the XC mesh would follow the group detected at each geometry and switch along a path).
    //! \a onIteration observes every point's SCF (each \c ConvergeAt), from its first iteration -- as \c MoleculeSession.
    SolidSession(std::shared_ptr<const SolidSetup> setup, std::vector<SCFStage> schedule, SolidCalculation::Observer onIteration = nullptr,
                 CarryRule carry=CarryRule::AO);
    //! \brief THE SESSION OF A RUN THAT ALREADY CONVERGED (the deck's relax, lane A 2026-12-02): \a converged, run at its setup's own
    //! geometry, IS the session's first point, so no second SCF of the reference is spent (a LiCoO₂ PBE+U k222 point is ~31 h).  The
    //! session's setup is the run's SIZED one (its rasters settled by the run's own pilot), so every later point samples on them, as
    //! after a first \c ConvergeAt.  \a schedule: what every later point runs (its FINAL stage from the carried density).  THROWS as the
    //! other constructor, and when \a converged has no converged result (it would seed nothing).
    SolidSession(std::unique_ptr<SolidCalculation> converged, std::vector<SCFStage> schedule, SolidCalculation::Observer onIteration = nullptr,
                 CarryRule carry=CarryRule::AO);
    //! How the LAST point's rasters were decided (\c LastPointSizing): "piloted" or "frozen".  Empty before any point.
    const std::string& LastPointRasters() const [[clang::lifetimebound]] {return LastPointSizing();}
};

//! \brief A SOLID GEOMETRY RUN: the surface a geometry driver samples and the coordinate map it steps through, built from ONE group.
//! The two must agree on that group (a map that keeps fewer ops than the session imposes would hand it an off-group R, which THROWS),
//! so neither is built alone for a geometry run: this factory reads the group once, \c SolidSetup::KeptSymmetry at the reference, and gives
//! the map exactly that (CLAUDE.md: factories concentrate the concrete associations).  An IMPOSED setup gets the level-1
//! \c WyckoffMap over its detected (or Shubnikov) group: q = the free Wyckoff parameters, the cell fixed.  A FREE setup gets the
//! same map over P1: q = all 3N Cartesian coordinates, the three rigid translations held.
struct SolidGeometryRun
{
    std::unique_ptr<SolidSession>        surface;
    std::unique_ptr<const CoordinateMap> map;
};
//! The arguments are \c SolidSession's.  THROWS as \c SolidSession and \c WyckoffMap do (a reference not symmetric under its own
//! group is a broken invariant).
//! \a relaxCell: the map is a \c CellWyckoffMap over the same ops (q = the free Wyckoff parameters and the free strains; each point asks
//! for forces AND stress), so the cell relaxes too; THROWS unless the setup states a \c cellStrainAllowance (the session follows a cell
//! only within it).
SolidGeometryRun MakeSolidGeometryRun(std::shared_ptr<const SolidSetup> setup, std::vector<SCFStage> schedule,
                                      SolidCalculation::Observer onIteration = nullptr, CarryRule carry = CarryRule::AO,
                                      bool relaxCell = false);

} //export namespace qchem
