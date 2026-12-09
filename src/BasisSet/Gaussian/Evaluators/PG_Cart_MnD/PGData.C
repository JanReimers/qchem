// File: BasisSet/Gaussian/Evaluators/PG_Cart_MnD/PGData.C  Flattened rep of PG IBS suitable for integral evaluation.
export module qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.PGData;
import std.compat;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Internal.Block;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Polarization;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;
import qchem.Types;
export import qchem.BasisSet.Gaussian.ExponentSets;   // the partition PGData builds (engine-free, so re-exported to the engines)
import qchem.BasisSet.Internal.PrimitiveStore;   // S5: the store the kernels take (an Internal module: imported directly, never re-exported)

export namespace qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD
{

struct PGData
{
    std::string BasisSetID() const; // geometry-aware cache identity: radial @ centre : pol per fn

    //! Flatten \a blocks and take \a store, the PrimitiveStore this evaluator's own-primitive lookups land in (S5): the host block's
    //! PARENT's (its BasisCache's), so the blocks of one basis set share their Ω.  Demanded, never defaulted by a host.
    void Init(std::vector<const Block*>&, std::shared_ptr<const PrimitiveStore> store);
    //! The store this evaluator's lookups over its OWN (and its parent's other blocks') primitives land in.  A fill whose keys reach
    //! another owner (a lattice image, a fit basis's primitive) passes a scratch store of its own instead.
    const PrimitiveStore& Primitives() const [[clang::lifetimebound]] {return *itsStore;}
    std::vector<const GaussianRF*> radials; // Flattened radials
    std::vector<Polarization>          pols;    // Flattened polarizations
    rvec_t                             ns;      //Norm constants

    size_t size() const {return radials.size();}

    //! \brief Per-function SCREENING RADIUS: beyond it \f$|\chi_i(r)|<\varepsilon\f$ everywhere.
    //!
    //! A magnitude screen -- the only truncation this project allows -- expressed as the radius at which
    //! that magnitude bound is met, exactly as \c BetaSupportRadius does for the KB projectors.  The bound
    //! is \f$n_i\,d^{L}\,|R(d)|\f$: the contracted radial is spherically symmetric, and the Cartesian
    //! monomial obeys \f$|x^ay^bz^c|\le d^{L}\f$ over every direction, so this is an upper bound on the
    //! component at distance \a d and the radius is direction-independent.  Found by SCANNING (the radial
    //! is a sum of Gaussians and need not be monotone under contraction), taking the LAST \a d above
    //! \f$\varepsilon\f$ -- never the first below it.
    //!
    //! WHY IT EXISTS: this is the pointwise sweep behind every mesh quadrature (the atom-centred XC mesh's
    //! Phi tables, molecular Becke grids), and under a PERIODIC Bloch sum it runs once per LATTICE IMAGE
    //! per mesh point -- hundreds of image evaluations of which only the few nearby ones carry anything.
    //! Unscreened, the sweep pays a contracted exp() per shell for every one of them.
    //! Lazily built and cached (geometry-fixed, like the radials themselves).
    //! Built EAGERLY by \c Init (never lazily): the pointwise sweep runs inside \c MakePhi 's OpenMP
    //! region when \c QCHEM_OPENMP_THREADS is set, so a lazy first call would arrive on several threads at
    //! once and race on the resize.  Construction is single-threaded, which settles it with no flag --
    //! and a \c std::once_flag would also make \c PGData non-assignable (PG_LibCint assigns one).
    const rvec_t& Reaches() const [[clang::lifetimebound]] {return itsReach;}
    //! \brief The basis's EXPONENTSET partition (ExponentSet note step S1, lane S 2026-12-08), built by \c Init from the radials: one
    //! contraction per run of consecutive functions on one radial (the MnD evaluator's \c LMultiplets), grouped by centre and exponents.
    //! Built EAGERLY (geometry-fixed, read from threaded fills).  CLIENT: every set-blocked kernel, through the evaluator.
    const ExponentSetTable& SetTable() const [[clang::lifetimebound]] {return itsSets;}

private:
    void   BuildReaches();
    rvec_t itsReach;
    ExponentSetTable itsSets;
    std::shared_ptr<const PrimitiveStore> itsStore=std::make_shared<PrimitiveStore>();   //!< the host's parent's, once Init binds it

};

}