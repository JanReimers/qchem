// File: Calculation/AtomCalculation.C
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
import qchem.LASolver.Blocked;      // Blocked_LASolver: the run's solvers (itsFrames)
import qchem.Symmetry.BlockedMatrix;   // tBlockedMatrix: a restored density, keyed by irrep
export import qchem.Calculation;    // the abstract base of the three facades
export import qchem.StateView;      // ViewState's answer: a saved state, drawn
export import qchem.Symmetry.Spin;  // Spin (per-spin irrep enumeration), SpinGroup (an RunOptions field)
import qchem.Orbitals;              // Orbital, Orbitals
import qchem.ChargeDensity;         // rDM_CD
import qchem.ChargeDensity.Seed;    // SeedStrategy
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
    const std::optional<RestartSummary>& RestartedFrom() const [[clang::lifetimebound]] override;   //!< \c PrepareRestart's judgement; empty for a fresh run
    //!@}

    //! \brief A SAVED STATE, DRAWN (\c StateView, lane G 2026-11-13): the state at \a path on the basis \a setup builds (as
    //! \c PrepareRestart builds it), then the saved D, C, eps, f -- no Hamiltonian, no SCF.  REFUSED as \c Calculation::JudgeView
    //! refuses, never thrown.  Reports one level in, under the scope its caller opened (a \c report::Section "view").
    static Outcome<std::unique_ptr<StateView>, RestartRefusal>
        ViewState(const std::string& path, std::shared_ptr<const AtomSetup> setup);

    //! \c Converge(edit) is the base's template method (V-FACADE-PARITY P3): the setup's \c opts.scf, edited by a one-field override
    //! (R10); the first call reuses a \c Prepare'd graph.  \c Result() (the base's) re-reads its outcome.
    void OnIteration(Observer obs);
    //! THE CURRENT ITERATE (\c Calculation::MakeIterateDensity): this iteration's output density, an owned copy
    std::unique_ptr<ChargeDensity::ρ>               MakeIterateDensity()     const override;   //!< see \c Calculation
    std::unique_ptr<DifferentiableFunction<double>> MakeIterateSpinDensity() const override;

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

    size_t           IterationCount() const;   //!< the run's SCF iterations: the entry SCF plus every atom-pilot re-convergence
    bool             IsConverged()    const;
    int              GetZ()           const {return itsSetup->Z;}
    const Structure& GetStructure()   const {return *itsSetup->structure;}
    const AtomSetup& GetSetup()       const [[clang::lifetimebound]] override {return *itsSetup;}   //!< the setup this atom was built from (a restart or a sibling reads its decisions); the base's hook, covariant

private:
    friend class ::ForceFacadeTests;   // the one-site H = dE/dD gate reads the Hamiltonian at a frozen D (a test may cheat)
    typedef std::pair<double, const sf_t*> occ_t;
    struct BuildOnly {};
    //! Everything but the SCF: the members and the electron configuration (the graph is \c BuildGraph's).
    AtomCalculation(BuildOnly, std::shared_ptr<const AtomSetup> setup, Observer onIteration);
    //! The accelerator, the basis (first time), the Hamiltonian and the SCF iterator -- inside the caller's open report run.
    void BuildGraph();
    std::string AcceleratorTag() const;   //!< the accelerator type the graph is built on (\c itsAccelType), as the scf header names it
    bool itsPrepared = false;             //!< \c Prepare built the graph: the next Converge reuses it instead of rebuilding
    void RebuildSampling();
    //! Hands the iterator the base's row keeper (\c KeepingLastRow), forwarding to the caller's observer: at every iterator built
    //! (a stage, a pilot re-convergence), so a failure states its last iterate's gates and a saved state its residual.
    void AttachObserver();
    //! \name \c Converge's STEPS (\c tCalculation's hooks)
    //!@{
    //! One stage: the recipe's report, the graph (\c Prepare's, reused once, else rebuilt), the SCF, the grid pilot, the result line.
    bool RunStage(const SCFParams& params) override;
    //! A schedule's stage (P4): on ITS accelerator (\c Auto: the setup's), admitted through the setup's door (\c AdmitAccelerator), under
    //! the setup's recipe (\c AdmitStageRecipe refuses another), from the density the last stage reached once any SCF has run.  Stage 0 of
    //! a \c Prepare'd graph runs on that graph when its accelerator is the one it was built on, else on a rebuild from the same start.
    void EnterStage(const SCFStage& stage, size_t index) override;
    //!@}
    //! \name THE PROOF'S ANSWERS (\c tCalculation's hooks)
    //!@{
    std::optional<SCFFailure>             MakeFailure()      const override;
    EnergyBreakdown                       ProofEnergyTerms() const override;
    double                                ProofCharge()      const override;
    size_t                                ProofIterations()  const override;
    const ChargeDensity::tDM_CD<double>&  ProofDensity()     const [[clang::lifetimebound]] override;
    const DifferentiableFunction<double>& ProofSpinDensity() const override;
    bool                                  HoldsDensity()     const override {return itsDensity && itsScf;}
    //!@}
    mutable std::unique_ptr<const sf_t>   itsSpin;   //!< m(r) of a polarized attempt, built on first use (reset by \c RebuildSampling)
    //! \name THE STATE HOOKS (\c Calculation's template method, V-FACADE-STATE)
    //!@{
    void                    RecordState(StateRecord&, std::optional<Smearing> smearing) const override;   //!< the base's keys + the radial basis, model, mesh
    std::string             StateKind() const override {return "atom";}
    const Structure&        StateStructure() const override {return *itsSetup->structure;}
    std::string             StateFunctional() const override;
    std::string             KindTag() const override;
    Smearing                StateSmearing() const override;
    std::vector<StateBlock> StateBlocks(bool withOrbitals) const override;
    StateSummary            MakeStateSummary() const override;
    //!@}
    //! A RESTORED density, per block in the canonical order, consumed by the next \c BuildGraph (\c PrepareRestart).
    tBlockedMatrix<double>        itsRestored;   //!< keyed by irrep (never by position)
    std::unique_ptr<qchem::ChargeDensity::rDM_CD> RestoredDensity() const;   //!< \c itsRestored as a density on this basis
    std::string FunctionalName() const;                                        //!< the model as the fingerprint and summary name it
    bool                          itsRestoredExact = false;
    bool                          itsStartOnGDM    = false;   //!< the next accelerator is a Ladder started on its GDM rung, once
    //! The accelerator the graph is (or will be) built on: the setup's until a schedule stage admits its own (\c EnterStage).
    SCFAccelerators::Type         itsAccelType = SCFAccelerators::Type::Auto;
    //! THE GRAPH'S START, kept until the graph has iterated: the restored density \c BuildGraph consumed (empty: the setup's seed), so a
    //! first stage whose accelerator differs from the one \c Prepare built on can rebuild from the same start.
    tBlockedMatrix<double>        itsGraphStart;
    bool                          itsGraphStartExact = false;
    Smearing                      itsLastSmearing;
    std::optional<RestartSummary> itsRestartedFrom;

    std::shared_ptr<const AtomSetup>     itsSetup;       //!< every decision resolved once: Z, Ne, the options, the accelerator, the seed (its structure the Hamiltonian shares)
    const ElectronConfiguration*         itsEC    = nullptr;  //!< the setup's (\c AtomSetup::ec), not owned: the setup outlives the calculation
    BasisSet::Real_BS*                   itsBasis = nullptr;  //!< owned
    //! THE RUN'S SOLVERS on \c itsBasis, one per spatial block, both spins on each (user ruling Q4 2026-12-14: "calculation builds it
    //! and owns it"; lane B stage c1).  Built ONCE, with the first iterator, and lent to every wave function this point builds (and, on the
    //! molecule, to the mesh audit's frames).  The destructor deletes \c itsScf, whose wave function borrows them, in its body, before any
    //! member dies.
    std::unique_ptr<const Blocked_LASolver> itsFrames;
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
    size_t itsIterations=0;   //!< the last Converge's SCF iterations, the pilot's re-convergences included (the iterator counts only its own)
    std::unique_ptr<qchem::ChargeDensity::rDM_CD> itsCarried;   //!< the converged D the pilot carries into its re-convergence, consumed by \c BuildGraph
    void ResolveGrids();
    //! \return the SCF iterations its re-convergences on raised grids spent (0 when nothing was raised).
    size_t PilotGrids(const SCFParams& params);
    SCFParams PilotWarmStart(const SCFParams& params) const;   //!< the pilot re-convergence's SCF parameters (policy AtomPilotWarmStart)
    //! A Hamiltonian on \a g, its Coulomb fit from \a slot (filled here with \a g's rung when it is above 0).
    qchem::Hamiltonian::rHamiltonian* MakeHamiltonianOn(const Grids& g, const Hamiltonian::CoulombFitSlot<double>& slot) const;
    //! R2.22: the iterator no longer deletes what it is handed, so this facade owns the Hamiltonian and
    //! the accelerator.  Both are still REBUILT per Converge() -- a molecular Hamiltonian is cheap, so
    //! that stays as it was; assigning here frees the previous pair at exactly the old moment.  Declared
    //! BEFORE itsScf so they outlive the iterator built over them.
    std::unique_ptr<qchem::Hamiltonian::rHamiltonian>       itsHam;
    std::unique_ptr<qchem::SCFAccelerators::SCFAccelerator> itsAccel;
    qchem::SCFIterator::SCFIterator*     itsScf   = nullptr;  //!< owned (the Hamiltonian/accelerator are NOT its)
    std::unique_ptr<qchem::ChargeDensity::rDM_CD> itsDensity;
    std::vector<occ_t>                   itsOccupied;
    Observer                             itsObserver;
};

} // namespace qchem
