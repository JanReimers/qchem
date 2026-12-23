// File: Calculation/AtomCalculation.C
//! \file Calculation/AtomCalculation.C
//! \brief qchem::AtomCalculation -- the production front door for a single-atom SCF (the atom/Dirac/PP analogue of
//! qchem::MoleculeCalculation, which is molecule-only by deliberate design).
//! \ingroup qchem
//
// qchem::AtomCalculation -- the production front door for a single-atom SCF (the atom/Dirac/PP analogue
// of qchem::MoleculeCalculation, which is molecule-only by deliberate design).  It owns the whole object graph
// (atom + atomic EC + atomic basis + Hamiltonian + accelerator + iterator), runs the assemble->converge
// recipe, and exposes high-level questions: Energy(), EnergyTerms(), Orbital(i); rho(r) is the base's (Converged::Density(), LastAttemptDensity()).
//
// This is the single tested atom recipe that previously lived only in the QchemTester/TestAtom test
// scaffold.  A SIBLING of qchem::MoleculeCalculation rather than an extension: the molecular facade is being
// consumed by the GUI team and must stay stable, and atoms genuinely differ (atomic exponent-pool bases,
// atomic / Dirac / pseudo ECs, the degree-0 (1-direction) atomic mesh, relativistic + PP models the molecule facade
// has no business expressing).  The two share the SCFIterator converge machinery and AcceleratorOptions.
module;
#include "forward.H"   // ForceFacadeTests -- a term's energy and matrix at a frozen D (the one-site H = dE/dD gate, lane B 2026-12-06)
export module qchem.AtomCalculation;
import std.compat;
import qchem.Json;   // nlohmann::json, from its ONE owner (Common/Json.C)

import qchem.Structure;             // Structure, Atom
import qchem.Types;                 // hmat_t (a restored block density)
import qchem.ScalarFunction;        // ScalarFunction<double>
import qchem.BasisSet;              // BasisSet::Real_BS
import qchem.BasisSet.Radial.Factory; // BasisSet::Radial::Type, BasisSetAccuracy (the atomic exponent-pool basis)
import qchem.Hamiltonian.Model;     // Hamiltonian::Model, SpinGroup
import qchem.Mesh;                  // qcMesh::MeshParams
import qchem.ElectronConfiguration; // ElectronConfiguration
import qchem.SCFIterator;           // SCFIterator, SCFParams, IterationRow, EnergyBreakdown
import qchem.Symmetry.Irrep;        // Irrep
import qchem.Symmetry.BlockedMatrix;   // tBlockedMatrix: a restored density, keyed by irrep
export import qchem.Calculation;    // the abstract base of the three facades
export import qchem.StateView;      // ViewState's answer: a saved state, drawn
export import qchem.Symmetry.Spin;  // Spin (per-spin irrep enumeration), SpinGroup (an RunOptions field)
export import qchem.Response;       // Reference, OrbitalFrame: the within-block response door's answers
import qchem.Orbitals;              // Orbital, Orbitals
import qchem.ChargeDensity;         // rDM_CD
import qchem.ChargeDensity.Seed;    // SeedStrategy
import qchem.MinimumCheckPolicy;           // policy::MinimumCheckReading: CheckMinimum / StepOffSaddle (M7)
import qchem.MoleculeCalculation;           // reuse AcceleratorOptions (read-only; does NOT modify MoleculeCalculation)
export import qchem.RunOptions;             // RunOptions: the one options tree (V-FACADE-PARITY P0b-2)
export import qchem.AtomSetup;              // AtomSetup: the run setup an AtomCalculation is built from (V-FACADE-PARITY P1)

export namespace qchem
{

using Hamiltonian::Model;                 // {E1, HF, DE1, DHF, Xalpha, LDA}

class AtomCalculation : public virtual tCalculation<double>
{
public:
    using sf_t       = ScalarFunction<double>;
    using orbitals_t = qchem::Orbitals::Orbitals;
    using orbital_t  = qchem::Orbitals::Orbital;
    using Observer   = qchem::SCFIterator::SCFIterator::Observer;

    //! NO CONVERGING CONSTRUCTOR (V-FACADE-PARITY R8): Setup (\c AtomSetup::Resolve: Z, charge, options -- the SCF settings among them,
    //! R10) -> \c Prepare (the build, an Outcome; the EC follows the model: Dirac models get an AtomDirac_EC, the rest an Atom_EC) ->
    //! \c Converge.
    ~AtomCalculation();

    AtomCalculation(const AtomCalculation&)            = delete;
    AtomCalculation& operator=(const AtomCalculation&) = delete;

    //! \name BUILT, NOT CONVERGED (2026-11-02: the twin of \c MoleculeCalculation::Prepare / \c SolidCalculation::Prepare)
    //! The whole graph -- basis, Hamiltonian with every mesh, accelerator, SCF iterator (its wave-function build files
    //! basis.perIrrep) -- into the CALLER'S report run (a facade never opens one, user ruling D 2026-11-02); no SCF.  Run it with
    //! \c Converge(params), whose FIRST call reuses this graph.  Until then the accessors have no SCF to read.
    //!@{
    //! REFUSED (a value, R9) when a policy refuses while the graph is built (a 4-centre tensor that cannot fit in memory, a PP the run
    //! cannot hold); its policy row is already filed.
    static Outcome<std::unique_ptr<AtomCalculation>, BuildRefusal> Prepare(std::shared_ptr<const AtomSetup> setup, Observer onIteration = nullptr);
    //!@}
    //! \name RESTART FROM A SAVED STATE (V-FACADE-STATE; \c SaveState / \c JudgeState are the base's)
    //! The atomic twins of \c MoleculeCalculation::Restart / \c PrepareRestart, built from a setup as the constructor is:
    //! REFUSED on another kind, another radial basis, other electrons or blocks; an EXACT RESUME (the saved D drives the first Fock,
    //! a Ladder starts on its GDM rung at kT = 0) when nothing differs; else a WARM START with every difference named.
    //!@{
    static Outcome<std::unique_ptr<AtomCalculation>, RestartRefusal>
        Restart(const std::string& path, std::shared_ptr<const AtomSetup> setup, const SCFParams& params = {}, Observer onIteration = nullptr);
    //! \c Restart up to its SCF; run it with \c Converge.
    static Outcome<std::unique_ptr<AtomCalculation>, RestartRefusal>
        PrepareRestart(const std::string& path, std::shared_ptr<const AtomSetup> setup, const SCFParams& params = {},
                       Observer onIteration = nullptr);
    //!@}

    //! \brief A SAVED STATE, DRAWN (\c StateView, lane G 2026-11-13): the state at \a path on the basis \a setup builds (as
    //! \c PrepareRestart builds it), then the saved D, C, eps, f -- no Hamiltonian, no SCF.  REFUSED as \c Calculation::JudgeView
    //! refuses, never thrown.  Reports one level in, under the scope its caller opened (a \c report::Section "view").
    static Outcome<std::unique_ptr<StateView>, RestartRefusal>
        ViewState(const std::string& path, std::shared_ptr<const AtomSetup> setup);

    //! \c Converge(edit) is the base's template method (V-FACADE-PARITY P3): the setup's \c opts.scf, edited by a one-field override
    //! (R10); the first call reuses a \c Prepare'd graph.  \c Result() (the base's) re-reads its outcome.

    //! \name ATOMIC ORBITALS IN THE 3D VIEW (OpenWork §2 "an honest atomic op(r)"; lane G 2026-12-11, the user's 2026-11-14 "Homo lumo would be
    //! fed by op(r) as for mol. Solids.")  An atom block stores one RADIAL function per l: the m partners are carried by the irrep, and its
    //! orbitals evaluate the radial factor alone.  A level's 3-D orbital is that radial factor times a real Y_lm, built HERE, for DISPLAY
    //! ONLY: it never feeds D, rho(r) or any integral (the atom's rho is the spherical m-sum, already exact).  So no basis face changes.
    //!@{
    //! Why an orbital field was not drawn.
    struct OrbitalFieldRefusal
    {
        enum class Why { NoState, OutOfRange, NoPartner, Spinor };
        Why         why = Why::NoState;
        std::string details;   //!< one sentence, with "-- To fix this, please ..." where the user can act
    };
    //! \brief Level \a level's orbital (\c MakeLevels' order) as its \a m partner in 3-D, \f$\psi_{m}(\mathbf r)=\sqrt{4\pi}\,\phi(|\mathbf r|)\,
    //! Y_{lm}(\hat r)\f$ with the real (tesseral) \f$Y_{lm}\f$ of \c Math::RealYlm.  WHY \f$\sqrt{4\pi}\f$: the radial functions are normalised as
    //! spherical 3-D functions (\f$4\pi\int\phi^2r^2dr=1\f$, \c Radial::Norm), so \f$\int|\psi_m|^2d^3r=1\f$ and the sphere's average of
    //! \f$\psi_m^2\f$ is \f$\phi^2\f$: a level holding f electrons is the run's own spherical density \f$f\phi^2\f$ on average.  THE m LABELS:
    //! an open-shell atom splits a shell into blocks by m (O's 2p is three levels, 2p{-1}, 2p{0}, 2p{1}); the radial model never tells a
    //! real harmonic from a complex one (its density is the sphere's average either way), so the display reads a block's m as the REAL
    //! harmonic's index -- lobed p and d partners, which is what a chemist draws.  A level draws only its own block's partners
    //! (\c LevelPartners).  An OWNED field that BORROWS the level's radial orbital: valid until the next \c Converge.  REFUSED with its
    //! reason: before any SCF attempt; a level index past the levels, an m outside [-l, l], or l > 3 (\c RealYlm's reach); an m the
    //! level's block does not hold; and a relativistic (RKB) atom, whose orbital is a two-component spinor, not \f$\phi Y_{lm}\f$.
    //! Its gradient is analytic (controller 2026-12-11, "the row asked for it"): \f$\nabla\psi_m=\sqrt{4\pi}\,[\nabla\phi\,Y_{lm}+\phi\,\nabla Y_{lm}]\f$,
    //! with \f$\nabla\phi=\phi'(r)\hat r\f$ the radial orbital's own gradient and \f$Y_{lm}=S_{lm}(\mathbf r)/r^l\f$ through the solid harmonic
    //! \f$S_{lm}\f$ (\c Math::YlmCartesian), so \f$\nabla Y_{lm}=\nabla S_{lm}/r^l-l\,S_{lm}\,\mathbf r/r^{l+2}\f$.
    Outcome<std::unique_ptr<DifferentiableFunction<double>>, OrbitalFieldRefusal> MakeOrbitalField(size_t level, int m) const;
    //! Level \a level's angular momentum l and the m partners its block holds (every m in [-l, l] when the block is not split by m):
    //! what \c MakeOrbitalField draws for it.  THROWS for an index past the levels or before any SCF attempt.
    int              LevelL       (size_t level) const;
    std::vector<int> LevelPartners(size_t level) const;
    //!@}

    double                 Energy()      const;
    qchem::EnergyBreakdown EnergyTerms() const;
    double                 TotalCharge() const;

    const sf_t&       HOMO()            const [[clang::lifetimebound]];
    const sf_t&       Orbital(size_t i) const [[clang::lifetimebound]];
    size_t            NumOccupied()     const;
    const orbitals_t* Orbitals(const Irrep&) const;

    //! Lower-level orbital access for the atomic/Dirac diagnostics (eigenvalues, kappa, fine structure):
    //! enumerate the per-spin irreps, and fetch the index-th orbital within one irrep.
    BasisSet::irrepv_t GetIrreps(const Spin& ms) const;
    const orbital_t*   GetOrbital(size_t index, const Irrep& qns) const;

    bool             IsConverged()    const;
    //! \name THE RESPONSE DOOR, WITHIN EACH BLOCK (lane A 2026-12-20; doc/Records/MinimumCheckDesign.md §1, the atom's adapter)
    //! The converged state's linear-response pieces on the atom's OWN irrep blocks: the reference (every level's ε and f), the AO <-> MO
    //! frame, and the Hamiltonian's analytic kernel about the stage's density.  A perturbation that keeps each block (every rotation that
    //! preserves l, and m on a Ylm run) is answered; one that couples l to l±1 (a dipole) is not: the molecular q = 0 terms refuse a bra !=
    //! ket pair and the atom's DFT mesh is radial-only (OpenWork §2, the cross-irrep response row).  Public because its clients are above
    //! the facade (the convergence-time minimum check, a response test): what they do with the pieces is theirs, and no cached \c Get would
    //! do -- each builds from the converged iterate.  THROWS before a converged stage (no wave function or density).
    //!@{
    //! The reference: integer fill, one reservoir per spin channel, and the eigenvalue noise UNMEASURED (NaN: the gap's sign is gated).
    Response::Reference MakeResponseReference() const;
    //! The frame block-aligned with \a ref, which must be \c MakeResponseReference's and outlive it.
    Response::OrbitalFrame<double> MakeResponseFrame(const Response::Reference& ref) const;
    //! The analytic kernel about the stage's density.  THROWS naming a term with no linearisation (a model the door cannot serve).
    std::unique_ptr<Hamiltonian::ResponseKernel<double>> MakeResponseKernel() const;
    //!@}
    int              GetZ()           const {return itsSetup->Z;}
    const Structure& GetStructure()   const {return *itsSetup->structure;}
    const AtomSetup& GetSetup()       const [[clang::lifetimebound]] override {return *itsSetup;}   //!< the setup this atom was built from (a restart or a sibling reads its decisions); the base's hook, covariant

private:
    friend class ::ForceFacadeTests;   // the one-site H = dE/dD gate reads the Hamiltonian at a frozen D (a test may cheat)
    friend class ::ResponseFacadeTests;   // the kernel = FD gate displaces the run's own Hamiltonian about its converged D (a test may cheat)
    typedef std::pair<double, const sf_t*> occ_t;
    struct BuildOnly {};
    //! Everything but the SCF: the members and the electron configuration (the graph is \c BuildGraph's).
    AtomCalculation(BuildOnly, std::shared_ptr<const AtomSetup> setup, Observer onIteration);
    //! The accelerator, the basis (first time), the Hamiltonian and the SCF iterator -- inside the caller's open report run.
    void BuildGraph();
    std::string AcceleratorTag() const;   //!< the accelerator type the graph is built on (\c AskedAccelerator), as the scf header names it
    void RebuildSampling();
    //! \name \c Converge's STEPS (\c tCalculation's hooks)
    //!@{
    //! One stage: its own SCF (\c IterateStage), the cold stage if the off-manifold watch stopped it, then the grid pilot.
    bool RunStage(const SCFParams& params) override;
    //! ONE STAGE'S OWN SCF, the part a cold stage and each grid pilot re-convergence repeat (ONE SHAPE FOR EVERY KIND, controller 2026-12-22, under the user's ruling (c) of
    //! 2026-12-17): the recipe's report (as a \a kind stage), the graph (\c Prepare's, reused once, else built), \c IterateGraph, and THIS
    //! SCF's own result.  \c RunStage goes cold after it (\c GoColdIfOffManifold) and runs the pilot on the stage's answer.
    bool IterateStage(const SCFParams& params, SCFStageKind kind);
    //! POLICY MinimumCheck on an atom (doc/MinimumCheckPlan.md M7): ON by default, as a molecule's (user rulings 2026-12-20 and "no odd
    //! man out across kinds", 2026-12-17): the internal check within each l block, then the external RHF -> UHF check on a minimum.
    std::optional<policy::MinimumCheckReading> CheckMinimum(const SCFParams& params) override;
    //! M4 on an atom: rotate along the soft direction (within each l block, the occupations kept), hand the density to the next stage.
    bool StepOffSaddle(const policy::MinimumCheckReading& r, const SCFParams& params, size_t kick) override;
    //! A schedule's stage (P4): on ITS accelerator (\c Auto: the setup's), admitted through the setup's door (\c AdmitAccelerator), under
    //! the setup's recipe (\c AdmitStageRecipe refuses another), from the density the last stage reached once any SCF has run.  Stage 0 of
    //! a \c Prepare'd graph runs on that graph when its accelerator is the one it was built on, else on a rebuild from the same start.
    void EnterStage(const SCFStage& stage, size_t index) override;
    void RebuildFromGraphStart(const SCFStage& stage) override;   //!< a stage 0 the standing graph was not built for (CalculationImp::StandOrRebuild)
    //! THE COLD STAGE of policy RestoredOffDirectMinManifold (CalculationImp::GoColdIfOffManifold): a new graph on accelerator Null from the
    //! stopped stage's density, its own SCF through \c IterateStage.
    bool RunColdStage(const SCFParams& cold, std::vector<std::string> deviations, const std::string& why) override;
    //! \a p with its mixer resolved for this stage (policy StageMixer, qchem.SCFRecipe \c ResolveStageMixer): an atom's density matrix
    //! (no G space) beside the stage's admitted accelerator (\c AskedAccelerator).  Refuses what cannot run; never answers \c Auto.
    SCFParams StageMixer(const SCFParams& p) const;
    //!@}
    //! \name THE PROOF'S ANSWERS (\c tCalculation's hooks)
    //!@{
    //! The frames' hook (\c CalculationImp): this kind's ortho choice (the spectrum is the run's basis's own).
    OrthoChoice                           FramesOrtho()      const override;
    policy::OrthoFloorInputs              FramesOrthoFloor() const override;
    //!@}
    //! \name THE STATE HOOKS (\c Calculation's template method, V-FACADE-STATE)
    //!@{
    void                    RecordState(StateRecord&, std::optional<Smearing> smearing) const override;   //!< the base's keys + the radial basis, model, mesh
    std::string             StateKind() const override {return "atom";}
    const Structure&        StateStructure() const override {return *itsSetup->structure;}
    //! An atom has no force face: its surface is flat (V-PES-ISP design note §5), so it refuses by name (\c CalculationImp's refusal).
    rvec3vec_t              MakeForces() const override {return CalculationImp::MakeForces();}
    std::string             StateFunctional() const override;
    std::string             KindTag() const override;
    StateSummary            MakeStateSummary() const override;
    //!@}
    //! A RESTORED density, per block in the canonical order, consumed by the next \c BuildGraph (\c PrepareRestart).
    tBlockedMatrix<double>        itsRestored;   //!< keyed by irrep (never by position)
    std::unique_ptr<qchem::ChargeDensity::rDM_CD> RestoredDensity() const;   //!< \c itsRestored as a density on this basis
    std::string FunctionalName() const;                                        //!< the model as the fingerprint and summary name it
    //! THE GRAPH'S START, kept until the graph has iterated: the restored density \c BuildGraph consumed (empty: the setup's seed), so a
    //! first stage whose accelerator differs from the one \c Prepare built on can rebuild from the same start (its exactness: the base's
    //! \c KeepGraphStart).
    tBlockedMatrix<double>        itsGraphStart;

    std::shared_ptr<const AtomSetup>     itsSetup;       //!< every decision resolved once: Z, Ne, the options, the accelerator, the seed (its structure the Hamiltonian shares)
    const ElectronConfiguration*         itsEC    = nullptr;  //!< the setup's (\c AtomSetup::ec), not owned: the setup outlives the calculation
    //! The run's Coulomb-fit slot (doc/IntegralCacheOwnershipPlan.md S2b): every Hamiltonian builder demands one.  A slot fills ONCE, so the
    //! atom pilot replaces it when it raises the Dunlap fit's rung (a unique_ptr for that reason, never for sharing).
    std::unique_ptr<Hamiltonian::CoulombFitSlot<double>> itsCoulombFit=std::make_unique<Hamiltonian::CoulombFitSlot<double>>();
    //! \brief The atom's RESOLVED grids (policy: \c ResolveGrids at construction, raised by \c PilotGrids): the XC radial count, the Hartree
    //! route with its radial count, and the Dunlap fit's rung.  "stated" = the caller gave it, so it is audited and never raised.
    struct Grids
    {
        int  xcRadial=50;
        bool xcStated=false;
        Hamiltonian::CoulombRoute coulomb;
        bool hStated=false;
        int  fitRung=0;
    };
    Grids itsGrids;
    bool  itsDFT=false;       //!< a density model (DFT, or an atom.xc override): its Hartree route and fit are the atom's to size
    //! The run has a mesh to SIZE from eps (the pilot): a density model's XC mesh, or a pseudo-atom's PP quadrature (an HF pseudo-atom
    //! integrates its PP terms on the radial mesh too, lane G 2026-12-12).
    bool  itsSizesAMesh=false;
    bool  itsPiloted=false;   //!< the atom pilot ran (once per calculation)
    std::unique_ptr<qchem::ChargeDensity::rDM_CD> itsCarried;   //!< the converged D the pilot carries into its re-convergence, consumed by \c BuildGraph
    void ResolveGrids();
    //! \return the SCF iterations its re-convergences on raised grids spent (0 when nothing was raised).
    size_t PilotGrids(const SCFParams& params);
    SCFParams PilotWarmStart(const SCFParams& params) const;   //!< the pilot re-convergence's SCF parameters (policy AtomPilotWarmStart)
    //! A Hamiltonian on \a g, its Coulomb fit from \a slot (filled here with \a g's rung when it is above 0).
    qchem::Hamiltonian::rHamiltonian* MakeHamiltonianOn(const Grids& g, const Hamiltonian::CoulombFitSlot<double>& slot) const;
    //! The Hamiltonian, the iterator and the accelerator are owned by the graph calls (tCalculation, V-CALC-IMP step C); a molecular
    //! Hamiltonian is cheap, so both are still REBUILT per Converge().
    std::vector<occ_t>                   itsOccupied;
};

} // namespace qchem
