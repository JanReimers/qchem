// File: BasisSet/Gaussian/Evaluators/PG_Cart_MnD/PGData.C  Flattened rep of PG IBS suitable for integral evaluation.
//! \file BasisSet/Gaussian/Evaluators/PG_Cart_MnD/PGData.C
//! \brief Flattened rep of PG IBS suitable for integral evaluation.
//! \ingroup qcGaussian_BS
export module qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.PGData;
import std.compat;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Internal.Block;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Polarization;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;
import qchem.Structure;
import qchem.Types;
export import qchem.BasisSet.Gaussian.FunctionList;   // the list PGData builds (engine-free, so re-exported to the engines)
import qchem.BasisSet.Internal.PrimitiveStore;   // S5: the store the kernels take (an Internal module: imported directly, never re-exported)

export namespace qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD
{

struct PGData
{
    std::string BasisSetID() const; // geometry-aware cache identity: radial @ centre : pol per fn

    //! Flatten \a blocks and take \a store, the PrimitiveStore this evaluator's own-primitive lookups land in (S5): the host block's
    //! PARENT's (its BasisCache's), so the blocks of one basis set share their Ω.  Demanded, never defaulted by a host.
    void Init(std::vector<const Block*>&, std::shared_ptr<const PrimitiveStore> store);
    //! The same from a Cartesian \a list, whose radials this then owns, at the list's centres.  For integrals only: it has no \c Reaches.  THROWS on a list
    //! that needs a transform.
    void Init(const FunctionList& list, std::shared_ptr<const PrimitiveStore> store);
    //! The store this evaluator's lookups over its OWN (and its parent's other blocks') primitives land in.  A fill whose keys reach
    //! another owner (a lattice image, a fit basis's primitive) passes a scratch store of its own instead.
    const PrimitiveStore& Primitives() const [[clang::lifetimebound]] {return *itsStore;}
    std::vector<const GaussianRF*> radials; // Flattened radials
    std::vector<Polarization>          pols;    // Flattened polarizations
    rvec_t                             ns;      //Norm constants

    size_t size() const {return radials.size();}
    //! The site of \a st each function sits on (its centre equals the site's position to 1e-10 bohr).  THROWS on a stray centre.
    std::vector<size_t> ComponentSites(const Structure* st, const char* who) const;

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
    //! Unscreened, the sweep pays a contracted exp() per Contraction for every one of them.
    //! Lazily built and cached (geometry-fixed, like the radials themselves).
    //! Built EAGERLY by \c Init (never lazily): the pointwise sweep runs inside \c MakePhi 's OpenMP
    //! region when \c QCHEM_OPENMP_THREADS is set, so a lazy first call would arrive on several threads at
    //! once and race on the resize.  Construction is single-threaded, which settles it with no flag.
    const rvec_t& Reaches() const [[clang::lifetimebound]] {return itsReach;}
    //! \brief THE LATTICE SCREEN (lane S 2026-12-14; user 2026-12-13: "image cutoff should be derived from ε ... this keeps things
    //! 'balanced'"): rebuild every reach from the IMAGE-TAIL bound (\c ImageTailReach) instead of the pointwise 1e-10 floor, so that
    //! the images a lattice sum DROPS add to at most \a tau per function, at every point and every k.  \a latticeNorms: the sorted
    //! |R| of the cell's lattice points out to \c TailTableRadius() + \a delta; \a delta: the cell's centred circumradius.  Called by
    //! the builder (through \c ToleranceBinding), single-threaded, before any sweep -- the reaches stay eagerly built.  From then on
    //! EVERY screen of this basis (operator(), the Bloch tables, the image records, their gradients and pullbacks) reads the new
    //! reaches, so the dense and image realizations stay bit-identical.  \a tau <= 0 restores the pointwise floor.
    void BindLatticeScreen(const std::vector<double>& latticeNorms, double delta, double tau);
    //! The radius out to which \c BindLatticeScreen tabulates each envelope (and so needs the lattice): where the most diffuse
    //! function's unit envelope is below 1e-45, a level no tau can see.
    double TailTableRadius() const;
    //! The largest reach: an image enumeration must cover it (it covers \c sqrt(-ln 1e-10/alpha_min) too, the old fixed radius).
    double MaxReach() const;
    //! The lattice screen's tau (0 = the pointwise floor).
    double ScreenTau() const {return itsScreenTau;}
    //! These functions as plain data, for an integral engine.  Built by \c Init (geometry-fixed, read from threaded fills).
    const FunctionList& Functions() const [[clang::lifetimebound]] {return itsFunctions;}
    //! \brief The basis's EXPONENTSET partition (ExponentSet note step S1, lane S 2026-12-08), built by \c Init from the radials: one
    //! contraction per run of consecutive functions on one radial (the MnD evaluator's \c LMultiplets), grouped by centre and exponents.
    //! Built EAGERLY (geometry-fixed, read from threaded fills).  CLIENT: every set-blocked kernel, through the evaluator.
    const ExponentSetTable& SetTable() const [[clang::lifetimebound]] {return itsFunctions.Sets();}

private:
    void   BuildReaches();
    rvec_t itsReach;
    double itsScreenTau=0.0;
    FunctionList itsFunctions;
    std::vector<std::shared_ptr<const GaussianRF>> itsOwnRadials;   //!< empty when a host's blocks own them
    std::shared_ptr<const PrimitiveStore> itsStore=std::make_shared<PrimitiveStore>();   //!< the host's parent's, once Init binds it

};

//! \brief THE IMAGE-TAIL BOUND (lane S 2026-12-14).  For one function \f$\chi\f$ with monotone radial envelope
//! \f$\hat b(t)=\sup_{s\ge t}|n|\,s^L|R(s)|\f$ (so \f$|\chi(x)|\le\hat b(|x|)\f$), a lattice \f$\Lambda\f$ and a point r, the images a
//! sum DROPS are \f$\{R\in\Lambda : |r-C-R|>\rho\}\f$, and
//! \f[ \Big|\sum_{\rm dropped} e^{ik\cdot R}\chi(r-C-R)\Big| \;\le\; \sum_{\rm dropped}|\chi(r-C-R)| \;\le\;
//!     T(\rho)=\sum_{R\in\Lambda,\ |R|>\rho-\delta}\hat b\big(\max(\rho,\,|R|-\delta)\big) \f]
//! for EVERY k (all phases equal, the Gamma case, is the worst) and every r.  Proof: reduce \f$s=r-C\f$ into the centred cell, so
//! \f$|s|\le\delta\f$ (its circumradius) and the image set is \f$\{s-R\}\f$ up to relabelling R.  A dropped R has \f$|s-R|>\rho\f$
//! and \f$|s-R|\ge|R|-\delta\f$, so \f$|R|>\rho-\delta\f$ and \f$|\chi|\le\hat b(\max(\rho,|R|-\delta))\f$ since \f$\hat b\f$ does not
//! increase.  (An integral form \f$\frac{4\pi}{V}\int_{\rho-2\delta}^\infty\hat b(t)(t+\delta)^2dt\f$ was rejected: its 2 delta shift is
//! ~26 bohr on LiCoO2's primitive cell, longer than most reaches.)
//! \a bHat: \f$\hat b\f$ sampled at \f$t_k=kh\f$ (non-increasing; a point past the table reads 0, so the table must run out to where
//! \f$\hat b\f$ is negligible), read at the sample at or left of its argument.  \a latticeNorms: sorted |R|, R = 0 included.
double ImageTailBound(const std::vector<double>& bHat, double h, const std::vector<double>& latticeNorms, double delta, double rho);
//! The smallest \f$\rho=kh\f$ with \f$T(\rho)\le\tau\f$ (\c ImageTailBound; T does not increase with rho): the reach whose dropped
//! images sum to at most \a tau.
double ImageTailReach(const std::vector<double>& bHat, double h, const std::vector<double>& latticeNorms, double delta, double tau);


}