// File: BasisSet/AoLMultipletSource.C  "I am built from atom-centred LMultiplets": the capability face a consumer
//! \file BasisSet/AoLMultipletSource.C
//! \brief "I am built from atom-centred LMultiplets": the capability face a consumer selecting functions by (site, l) needs -- a Hubbard
//! MANIFOLD (+U, 2026-09-19), a SALC induction.
//! \ingroup qcBasisSet
// selecting functions by (site, l) needs -- a Hubbard MANIFOLD (+U, 2026-09-19), a SALC induction.
//
// It was a pure virtual on the molecular Gaussian block alone (Gaussian::Point::Orbital_1E_IBS::GetAoLMultiplets,
// for the point-group SALC builder).  A Bloch block built by Bloch-summing that molecular block is built
// from the SAME LMultiplets in the SAME order, so it can honestly answer too -- and the +U term, which sees only
// the abstract orbital block, needs the answer on a face it can cross-cast to (abstract to abstract), not
// on a concrete lattice class.  Hence a face of its own, at the level where both lineages can derive it.
//
// ⚠ It says nothing about angular convention: an LMultiplet's rep (Cartesian monomials or real solid harmonics)
// carries that.  A consumer that needs a PARTICULAR convention checks the rep, never the count.
export module qchem.BasisSet.AoLMultipletSource;
import std.compat;
export import qchem.Symmetry.AnalyticSeed;            // StoredSeed: what GaussianSeed is to the symmetry
import qchem.StateSink;                               // where the LMultiplets describe themselves (SaveLMultiplets)

export namespace qchem::BasisSet
{
//! \brief A SEED OF A GAUSSIAN BASIS: the functions of one \f$l\f$ and one contraction on one atom.  The symmetry asks the base class where they sit and how they turn;
//! the radial function \f$\sum_k c_k\,r^l e^{-\alpha_k r^2}\f$ and the functions' numbers in the block are for the basis's other clients.
class GaussianSeed : public Symmetry::StoredSeed
{
public:
    //! Throws \c std::invalid_argument unless there is one coefficient for each exponent, and at least one.
    GaussianSeed(const rvec3_t& centre, Symmetry::SeedKind kind, Symmetry::Molecule::lrep_t angular, rvec_t norms, size_t first, rvec_t exponents, rvec_t coefficients);

    int           L           () const {return Angular().L();}
    size_t        First       () const {return itsFirst;}                     //!< the first function's number in the block
    bool          Holds       (size_t f) const {return f>=itsFirst && f<itsFirst+NumFunctions();}   //!< is function \a f of the block one of these?
    const rvec_t& Exponents   () const {return itsExponents;}
    const rvec_t& Coefficients() const {return itsCoefficients;}
    //! The same functions in another block, where the first has the number \a first.
    GaussianSeed At(size_t first) const {GaussianSeed s(*this); s.itsFirst=first; return s;}
private:
    size_t itsFirst;
    rvec_t itsExponents, itsCoefficients;
};

class AoLMultipletSource
{
public:
    virtual ~AoLMultipletSource() = default;
    //! \brief This block's LMultiplets, in the order of its functions: \c First() of each is the number of functions before it.
    virtual std::vector<GaussianSeed> GetAoLMultiplets() const = 0;
    //! \brief THIS BLOCK'S LMULTIPLETS AS A SAVED STATE DESCRIBES THEM, flat and in order, one level into \a scope (doc/StateSinkDesign.md
    //! §4): the datasets "shellL", "shellComponents", "shellPrimitives" (one entry per LMultiplet), "shellCenters" (x, y, z of each) and
    //! "exponents", "coefficients" (every primitive in turn).  What a saved D is a matrix over; which of them must match on a restart is
    //! the reader's policy (\c SCFState), not said here.
    void SaveLMultiplets(StateSink& scope) const;
};
}
