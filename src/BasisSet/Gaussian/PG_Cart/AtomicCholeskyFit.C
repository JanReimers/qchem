// File: BasisSet/Gaussian/PG_Cart/AtomicCholeskyFit.C  A Coulomb fit set generated from ONE element's orbital LMultiplets (atomic Cholesky).
//! \file BasisSet/Gaussian/PG_Cart/AtomicCholeskyFit.C
//! \brief A Coulomb fit set generated from ONE element's orbital LMultiplets (atomic Cholesky, aCD).
//! \ingroup qcGaussian_BS
//
// THE RULE (user 2026-12-26: "copy the highest l exponents we know"; measured on six molecules in doc/Records/GeneratedFitBasis.md):
//   1. the PARENT is the element's orbital set plus a copy of each of its highest-l LMultiplets, exponents and contraction as they stand,
//      one l higher.  No table, and no exponent fitted, scaled or tuned;
//   2. every product of two parent LMultiplets on one centre is itself a Cartesian LMultiplet (degree l1+l2, exponents a_i+b_j), so the
//      candidates ARE fit LMultiplets.  Those of degree <= lMax are offered to a pivoted Cholesky of (mu nu|la si), the parent's functions
//      normalized to unit self-overlap; a product is kept, whole, as soon as one of its components is a pivot with residual above tau.
//      The l limit acts INSIDE the Cholesky: cutting the finished set instead loses what the cut products stood in for.
//   F. Aquilante, L. Gagliardi, T. B. Pedersen, R. Lindh, JCP 130, 154107 (2009), over the parent above.
//
// It knows nothing of a molecule, a density, an SCF or a deck.  scripts/generated_fitbasis.py (--copy, "shells+1") is the independent
// implementation it is gated against (tests/M_AtomicCholeskyFit.C).
export module qchem.BasisSet.Gaussian.PG_Cart.AtomicCholeskyFit;
import std.compat;
import qchem.Outcome;
import qchem.Types;

export namespace qchem::BasisSet::Gaussian::PG_Cart
{

//! One contracted LMultiplet of an ELEMENT (no centre), in a basis file's convention: \a coefficients on primitives normalized as
//! \f$x^l e^{-\alpha r^2}\f$, which is what \c GaussianRF's contracted constructor takes.  The overall scale is free.
struct ElementLMultiplet
{
    int    l=0;
    rvec_t exponents;
    rvec_t coefficients;   //!< one per exponent
};

//! What a generated set depends on besides the element's orbital LMultiplets.
struct AtomicCholeskyRecipe
{
    double tau;      //!< the Cholesky threshold (Ha): products whose residual self-repulsion is above it are kept
    int    lMax=4;   //!< the highest fit l
};

//! \a orbital plus a copy of each of its highest-l LMultiplets one l higher (rule 1 above).
std::vector<ElementLMultiplet> PolarizedParent(const std::vector<ElementLMultiplet>& orbital);

//! \brief The fit LMultiplets of one element, in the order the Cholesky selects them.
//!
//! A looser tau stops the same Cholesky earlier, so its set is a PREFIX of a tighter one's: the ladder in tau is nested, and the fitted
//! Coulomb energy is monotone in it.  FAILS, saying why, on malformed input (no LMultiplets, l < 0, a coefficient count that is not the
//! exponent count, a non-positive exponent), on a \a lMax that offers a product beyond the Coulomb integrals' l limit (the product is
//! named), and on a tau that is not positive or lies below the Cholesky's own roundoff.  Uncached: see \c AtomicCholeskyFits.
Outcome<std::vector<ElementLMultiplet>,std::string> MakeAtomicCholeskyFit(const std::vector<ElementLMultiplet>& orbital, const AtomicCholeskyRecipe&);

//! \brief The generated sets already made, by VALUE: the key is the orbital LMultiplets' numbers and the recipe, so every atom of an element
//! (and every geometry) shares one set.  An object its owner holds, not a process-wide cache.  Kept for good: a set is a pure function of
//! its key.  Thread-safe.
class AtomicCholeskyFits
{
public:
    using Set=std::shared_ptr<const std::vector<ElementLMultiplet>>;
    //! The set of \a orbital under the recipe, made on first use.  A failure (\c MakeAtomicCholeskyFit's) is not kept.
    Outcome<Set,std::string> Get(const std::vector<ElementLMultiplet>& orbital, const AtomicCholeskyRecipe&) const;
private:
    using Key=std::vector<double>;   //!< tau, lMax, then per LMultiplet: l, the primitive count, the exponents, the coefficients
    mutable std::mutex        itsLock;
    mutable std::map<Key,Set> itsSets;
};

} //namespace
