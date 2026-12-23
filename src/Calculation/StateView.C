// File: Calculation/StateView.C  A SAVED STATE, DRAWN: the fields of a run that is not live, from its state file and its spec.
//! \file Calculation/StateView.C
//! \brief A SAVED STATE, DRAWN: the fields of a run that is not live, from its state file and its spec.
//! \ingroup qchem
//
// WHY (doc/OpenWork.md §2 "Fields from a saved state, cheaply, on the structure-neutral face"; user 2026-11-12: a reopened run
// "will expect the 3D plot to come back just the way they left it"; design accepted by the controller 2026-11-13).  The live
// facades answer rho, m and the orbitals only while their SCF graph exists; a reopened GUI run has none, and a restart pays for
// grids, pseudopotentials and fits that drawing never needs.  A view builds ONLY the run's basis (each facade's \c ViewState
// factory, the twin of its \c PrepareRestart) and the saved D, C, ε, f, and answers what a 3D view and a levels table consume.
//
// WHAT IT REFUSES is the facade's \c Calculation::JudgeView: the restart's refusals plus ANY moved atom (no carry: a view draws
// the state where it was computed).  WHAT IT ACCEPTS AND LISTS: the warm differences (functional, meshes, U, policy) --
// \f$\rho=\sum D\chi\chi\f$ needs none of them -- and an unconverged state (drawn; \c Summary says so).
//
// One class for every kind: the factories hand it CONCRETE parts (the facade that owns the basis, the density built from the
// saved D, its spin channels, the blocks), and it builds nothing kind-specific itself.
export module qchem.StateView;
import std.compat;
export import qchem.Calculation;   // Calculation::Level, StateSummary, RestartSummary, RestartRefusal, SavedState, StateBlock
export import qchem.BandFields;    // a crystal's level and band fields: the same choices as the live facade's
import qchem.ScalarFunction;

export namespace qchem
{

class StateView
{
public:
    using sf_t = ScalarFunction<double>;
    using df_t = DifferentiableFunction<double>;   //!< a field that also differentiates (the density's channels)
    //! \brief THE FACTORIES' ASSEMBLY (\c MoleculeCalculation::ViewState, \c SolidCalculation::ViewState), never a client's.
    //! \a owner: the facade whose basis \a blocks point into (built to its basis, no Hamiltonian), kept alive by this view.
    //! \a saved: the state as read (its D already in \a rho; its C, ε, f become the levels and orbitals here).  \a judged: what
    //! \c JudgeView said.  \a rho: the density of the saved D on \a owner's basis.  \a up / \a down: \a rho's spin channels,
    //! NON-OWNING views into it, both null for an unpolarized state (m is then the zero field).  \a blocks: \a owner's
    //! \c StateBlocks, in the saved order (the facade judged that they match).
    //! \brief THE CRYSTAL PARTS a solid's factory hands its view (\c SolidCalculation::ViewState), so a reopened crystal draws its levels
    //! and bands as the live run does (\c qchem.BandFields): \a restore rebuilds a density from a state's (weighted) D on the owner's
    //! basis, through the owner's density maker, as \a rho was built; \a probe is the cell grid a signed orbital's phase is found on;
    //! \a mergeTol the level width (scf.MergeTol).  A molecule's and an atom's view have none: they draw their levels by \c Orbital.
    struct CrystalParts
    {
        struct Restored
        {
            std::unique_ptr<const sf_t> rho;
            const df_t*                 up   = nullptr;   //!< non-owning channel views into \a rho, both null when it resolves no spin
            const df_t*                 down = nullptr;
        };
        std::function<Restored(const SavedState&)> restore;
        rvec3vec_t                                 probe;
        double                                     mergeTol = 1e-4;
    };
    StateView(std::unique_ptr<const Calculation> owner, SavedState saved, RestartSummary judged, std::vector<StateBlock> blocks,
              std::unique_ptr<const sf_t> rho, const df_t* up, const df_t* down, std::optional<CrystalParts> crystal = std::nullopt);
    ~StateView();
    StateView(const StateView&)            = delete;
    StateView& operator=(const StateView&) = delete;

    const sf_t& Density()     const [[clang::lifetimebound]];   //!< rho(r) of the saved D
    const sf_t& SpinDensity() const [[clang::lifetimebound]];   //!< m(r) = rho_up - rho_down; the zero field for an unpolarized state
    //! EVERY level of the saved state, in \c Calculation::MakeLevels' order (so a level index from the live run means the same
    //! level here).  EMPTY for a state that saved no orbitals (a solid 1.x file).
    const std::vector<Calculation::Level>& GetLevels() const [[clang::lifetimebound]];
    //! \brief Level \a i's orbital, as a real field: \f$\psi_i(r)=\sum_\mu C_{\mu i}\chi_\mu(r)\f$.  REFUSED (the call only; rho and
    //! m still draw) when the state saved no orbitals, when \a i is out of range, or when the level is a COMPLEX Bloch orbital
    //! (a crystal's choice of modulus or signed part is \c MakeLevelField's).
    Outcome<const sf_t*, RestartRefusal> Orbital(size_t i) const;
    //! \name A CRYSTAL'S LEVEL AND BAND FIELDS, as the live \c SolidCalculation::MakeLevelField / \c MakeBandDensity draw them, from the
    //! saved C, eps, f.  REFUSED (\c NoState) for a view without \c CrystalParts (a molecule, an atom) or a state that saved no orbitals.
    //! An answer borrows from this view: it must not outlive it.
    //!@{
    Outcome<std::unique_ptr<sf_t>, BandFields::FieldRefusal> MakeLevelField(size_t i, BandFields::LevelField) const;
    Outcome<std::unique_ptr<sf_t>, BandFields::FieldRefusal> MakeBandDensity(const BandFields::BandWindow&, BandFields::SpinChannel) const;
    //!@}
    const StateSummary&   Summary()   const [[clang::lifetimebound]];   //!< what the saving run said of itself (label, converged, E)
    const RestartSummary& Judgement() const [[clang::lifetimebound]];   //!< \c JudgeView's verdict: the warm differences, the electrons on this basis

private:
    struct Imp;
    std::unique_ptr<Imp> itsImp;
};

} // namespace qchem
