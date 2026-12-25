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
export import qchem.Symmetry.Molecule.OperationRep;   // Symmetry::Molecule::AoLMultiplet (+ LMultipletRep::L)
import qchem.StateSink;                               // where the LMultiplets describe themselves (SaveLMultiplets)

export namespace qchem::BasisSet
{
class AoLMultipletSource
{
public:
    virtual ~AoLMultipletSource() = default;
    //! \brief This block's LMultiplets: centre, angular rep (which knows its \f$l\f$), per-component normalisation,
    //! and the OFFSET of each LMultiplet's first component in this block's function ordering.  Deliveries that
    //! cannot honour a correct layout THROW (libcint-spherical, S3b).
    virtual std::vector<Symmetry::Molecule::AoLMultiplet> GetAoLMultiplets() const = 0;
    //! \brief THIS BLOCK'S LMULTIPLETS AS A SAVED STATE DESCRIBES THEM, flat and in order, one level into \a scope (doc/StateSinkDesign.md
    //! §4): the datasets "shellL", "shellComponents", "shellPrimitives" (one entry per LMultiplet), "shellCenters" (x, y, z of each) and
    //! "exponents", "coefficients" (every primitive in turn).  What a saved D is a matrix over; which of them must match on a restart is
    //! the reader's policy (\c SCFState), not said here.
    void SaveLMultiplets(StateSink& scope) const;
};
}
