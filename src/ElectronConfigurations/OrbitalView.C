// File: ElectronConfigurations/OrbitalView.C  The OccupationPolicy's view of one orbital block (DIP).
//! \file ElectronConfigurations/OrbitalView.C
//! \brief The OccupationPolicy's view of one orbital block (DIP).
//! \ingroup qcElConfig
//
// V1.11 increment 3.  The policy (this library) needs to read orbital occupations, degeneracies and
// orthonormal-basis coefficients for its MOM reference capture and overlap scores -- but qcOrbitals sits
// ABOVE qcElConfig in the link DAG (qcOrbitals -> qcChargeDensity -> ... -> qcElConfig), so the policy
// cannot import it.  This is the CLAUDE.md dependency-inversion example verbatim: the LOWER library owns
// the abstract face, the higher library's class (TOrbitals) derives from it, and instances passed down
// arrive as the abstraction.  The policy never learns what an Orbitals is.
export module qchem.ElectronConfiguration.OrbitalView;
import std.compat;
import qchem.Types;   // vec_t<T> (the orthonormal-basis coefficient column)
export import qchem.Smearing;   // BlockFill::smearing: which occupation function a smeared fill uses

export namespace qchem {

//! \brief What the occupation policy may read from one orbital block: per-orbital occupation, capacity,
//! and the orthonormal-basis coefficient column (metric = I, so overlaps are plain conjugate dots).
//! Implemented by \c Orbitals::TOrbitals<T>; consumed by \c OccupationPolicy<T>.
template <class T> class OrbitalView
{
public:
    virtual ~OrbitalView() = default;
    virtual size_t   NumOrbitals()        const=0;
    virtual double   Occupation (size_t i) const=0;   //!< the whole level's occupation (g·f)
    virtual double   Degeneracy (size_t i) const=0;   //!< the level capacity g
    virtual vec_t<T> CoeffPrime (size_t i) const=0;   //!< orthonormal-basis coefficients C'
};

//! \brief ONE block fill, as DATA -- the §5b two axes (V1.11 increment 4).  The occupancy RULE (Integer
//! count-down / Fermi at this block's own μ / Fermi at a caller-supplied shared μ) times the
//! effective-energy RANKING (\c Integer: an occupy-first priority order, empty = stored/energy order --
//! the aufbau; \c Fermi*: a per-orbital shift added to ε, empty = bare -- the MOM mask).  The
//! \c OccupationPolicy PRODUCES this (\c DecideBlockFill: occupancy from the run config, ranking from the
//! block's MOM state); \c Orbitals::TOrbitals<T>::Fill EXECUTES it.  The five old \c TakeElectrons*
//! virtuals -- one added per policy, the OCP violation V1.11 named -- were exactly the meaningful points
//! of this product.  T-free: the ranking/shift is real whatever the orbital scalar type.
struct BlockFill
{
    enum class Rule { Integer, Smeared, SmearedAtMu };   //!< integer count-down | smeared at this block's own μ | at a shared μ
    Rule     rule=Rule::Integer;
    double   budget=0.0;   //!< the block's electron count (Integer/Smeared; the reservoir distribution's output)
    double   mu=0.0;       //!< the shared chemical potential (SmearedAtMu only -- solved over the whole reservoir)
    Smearing smearing;     //!< the occupation function and its width (Smeared/SmearedAtMu; width > 0)
    rvec_t   ranking;      //!< Integer: priority (empty = stored order); Smeared*: eShift (empty = bare ε)
    //! Integer only: the width of a DEGENERATE LEVEL.  Orbitals within \c levelTol of a level's lowest
    //! energy are ONE level, and a level the budget only partly fills gives each orbital the SAME share
    //! (occ_i = g_i x left / G): the kT -> 0 limit of the Fermi fill, so D is invariant to any rotation inside
    //! the level (user ruling 2026-11-08, D-DEGEN-FILL).  0 = orbital by orbital, in ranking order -- what a
    //! HELD fill needs (it must reproduce the stored block a geodesic rotated).
    double levelTol=0.0;
};

} // namespace qchem
