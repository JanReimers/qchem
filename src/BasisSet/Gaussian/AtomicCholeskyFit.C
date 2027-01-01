// File: BasisSet/Gaussian/AtomicCholeskyFit.C  A Coulomb fit set generated from ONE element's orbital LMultiplets (atomic Cholesky).
//
// THE RULE (user 2026-12-26: "copy the highest l exponents we know"; measured on six molecules in doc/Records/GeneratedFitBasis.md):
//   1. the PARENT is the element's orbital set plus a copy of each of its highest-l LMultiplets, exponents and contraction as they stand,
//      one l higher.  No table, and no exponent fitted, scaled or tuned.  How many l are added is the recipe's addedL, an EXPERT knob
//      (user 2026-12-29: "I think this should be and advanced user knob, as opposed to hard coded"), 1 by default;
//   2. every product of two parent LMultiplets on one centre is itself a Cartesian LMultiplet (degree l1+l2, exponents a_i+b_j), so the
//      candidates ARE fit LMultiplets.  Those of degree <= lMax are offered to a pivoted Cholesky of (mu nu|la si), the parent's functions
//      normalized to unit self-overlap; a product is kept, whole, as soon as one of its components is a pivot with residual above tau.
//      Two pairs whose products are one function (s*d and p*p on single primitives) are one candidate.  The l limit acts INSIDE the Cholesky: cutting the finished set instead loses what the cut products stood in for.
//   F. Aquilante, L. Gagliardi, T. B. Pedersen, R. Lindh, JCP 130, 154107 (2009), over the parent above.
//
// The integrals come from the engine it is given, the run's own, and it knows nothing of a molecule, a density, an SCF or a deck.  scripts/generated_fitbasis.py (--copy, "shells+1") is the independent
// implementation it is gated against (tests/M_AtomicCholeskyFit.C).

//! \brief qchem.BasisSet.Gaussian.AtomicCholeskyFit: a Coulomb fit set generated from ONE element's orbital LMultiplets (atomic
//! Cholesky, aCD).
//! \ingroup qcGaussian_BS
//!
//! \anchor AtomicCholeskyFit_usage
//! \par Usage
//! \include BasisSet/Gaussian/examples/AtomicCholeskyFit.C
//!
//! \par How a set is made
//! The orbital set gets a copy of each of its highest-l LMultiplets one l higher (addedL of them: at l+1 ... l+addedL), exponents and contraction
//! unchanged.  Every product of two of these LMultiplets, up to degree lMax, is offered to a pivoted Cholesky of the products' Coulomb integrals.  A product is kept, whole, as
//! soon as one of its components is a pivot whose residual is above tau.  No exponent is fitted, scaled or tuned.
export module qchem.BasisSet.Gaussian.AtomicCholeskyFit;
import std.compat;
import qchem.Outcome;
import qchem.Types;
export import qchem.BasisSet.Fit_Types;                // AtomicCholeskyRecipe (tau, lMax, addedL)
export import qchem.BasisSet.Gaussian.IntegralEngine;   // TwoCentreIntegrals

export namespace qchem::BasisSet::Gaussian
{

//! One contracted LMultiplet of an ELEMENT (no centre), in a basis file's convention: \a coefficients on primitives normalized as
//! \f$x^l e^{-\alpha r^2}\f$.  The overall scale is free.
struct ElementLMultiplet
{
    int    l=0;
    rvec_t exponents;
    rvec_t coefficients;   //!< one per exponent
};

//! The contractions of \a orbitals centred at \a site, in their order: an SP contraction gives an s and a p.  Cartesian or spherical, a contraction is its
//! radial and its l here.
std::vector<ElementLMultiplet> ElementLMultipletsAt(const FunctionList& orbitals, const rvec3_t& site);

//! \a orbital plus copies of each of its highest-l LMultiplets at l+1 ... l+\a addedL (the first step of "How a set is made").
std::vector<ElementLMultiplet> PolarizedParent(const std::vector<ElementLMultiplet>& orbital, int addedL);

//! \brief The fit LMultiplets of one element, in the order the Cholesky selects them.
//!
//! A looser tau stops the same Cholesky earlier, so its set is a PREFIX of a tighter one's: the ladder in tau is nested, and the fitted
//! Coulomb energy is monotone in it.  FAILS, saying why, on malformed input (no LMultiplets, l < 0, a coefficient count that is not the
//! exponent count, a non-positive exponent), on a \a lMax that offers a product beyond \a maxL (the product is
//! named), on an \a addedL that is negative or copies an LMultiplet beyond that limit (it is named), and on a tau that is not positive or lies below the Cholesky's own roundoff.  Uncached: see \c AtomicCholeskyFits.
//!
//! \a coulomb: the engine of the products' integrals, which should be the one that uses the set.  What it cannot compute is a failure too.
//! \a maxL: the highest l the set may have where it is USED (\c IntegralHandles::MaxCoulombFitL); the lower of it and \a coulomb's own limit counts.
Outcome<std::vector<ElementLMultiplet>,std::string> MakeAtomicCholeskyFit(const std::vector<ElementLMultiplet>& orbital, const AtomicCholeskyRecipe&,
                                                                        const TwoCentreIntegrals& coulomb, int maxL);

//! \brief A set could not be generated (\c MakeAtomicCholeskyFit's reason, and the element's): thrown by a fit factory, whose caller turns it into
//! a refusal.
class FitNotGenerated : public std::runtime_error { public: using std::runtime_error::runtime_error; };

//! \brief The generated sets already made, by VALUE: the key is the orbital LMultiplets' numbers and the recipe, so every atom of an element
//! (and every geometry) shares one set.  An object its owner holds, not a process-wide cache.  Kept for good: a set is a pure function of
//! its key.  Thread-safe.
//!
//! \ref AtomicCholeskyFit_usage "Sample"
class AtomicCholeskyFits
{
public:
    using Set=std::shared_ptr<const std::vector<ElementLMultiplet>>;
    //! Sets made with \a coulomb, to be used up to \a maxL (\c MakeAtomicCholeskyFit).  THROWS when \a coulomb is null.
    AtomicCholeskyFits(std::shared_ptr<const TwoCentreIntegrals> coulomb, int maxL);
    //! The set of \a orbital under the recipe, made on first use.  A failure (\c MakeAtomicCholeskyFit's) is not kept.
    Outcome<Set,std::string> Get(const std::vector<ElementLMultiplet>& orbital, const AtomicCholeskyRecipe&) const;
private:
    std::shared_ptr<const TwoCentreIntegrals> itsCoulomb;
    int                                       itsMaxL;
    using Key=std::vector<double>;   //!< tau, lMax, addedL, then per LMultiplet: l, the primitive count, the exponents, the coefficients
    mutable std::mutex        itsLock;
    mutable std::map<Key,Set> itsSets;
};

} //namespace
