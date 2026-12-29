// File: Symmetry/OperationRep.C  Representation of an orthogonal operation on a whole AO basis.
//
// The angular-agnostic "whole-basis" layer above the per-LMultiplet reps: it combines the center
// permutation (an LMultiplet's center C -> R C, matched by lMultipletType) with each LMultiplet's own angular rep --
// CartesianLMultipletRep for a Cartesian-monomial LMultiplet, SphericalLMultipletRep for a real-solid-harmonic LMultiplet --
// plus the per-component normalization.  Living above BOTH per-LMultiplet reps is what lets one AoLMultiplet list
// mix conventions and resolves the CartesianRep <-> SphericalRep dependency (SphericalRep reuses
// CartesianLMultipletRep, so the dispatcher cannot live in either).

//! \brief qchem.Symmetry.Molecule.OperationRep: the matrix of a symmetry operation on a whole basis of atomic functions.
//! \ingroup qcSymmetry
//!
//! An operation moves each atom onto one of the same kind, and turns the functions on it.  \c AoLMultiplet describes one set of functions: where it sits, where it
//! starts in the basis, and how it turns (\ref SymmetryLMultipletRep_usage "LMultipletRep").  \c BuildOperationRep makes the matrix from a list of them.
//!
//! \anchor SymmetryOperationRep_usage
//! \par Usage
//! \include Symmetry/examples/OperationRep.C
export module qchem.Symmetry.Molecule.OperationRep;
import std.compat;
import qchem.Symmetry.SymOp;                       // SymOp {W|tau} (the Cartesian-frame overload)
export import qchem.Symmetry.Molecule.LMultipletRep;   // LMultipletRep (the angular rep abstraction), rmat_t / rmat3_t / rvec_t

export namespace qchem::Symmetry::Molecule
{

//---------------------------------------------------------------------------------------
//! \brief One set of functions on one atom: a single \f$l\f$ and a single radial function.
//!
//! \c lMultipletType names sets that an operation may exchange: equal functions on atoms of one kind have the same number.
struct AoLMultiplet
{
    int                             lMultipletType;
    rvec3_t                         center;
    rvec_t                          norm;    //!< the norm of each function
    size_t                          offset;  //!< the first function's number in the basis
    std::shared_ptr<const LMultipletRep> rep;     //!< how the functions turn
    //! \name The radial function, \f$\sum_k c_k\,r^l e^{-\alpha_k r^2}\f$: to recognise the functions, never to evaluate them.  Empty when they are not Gaussian.
    //!@{
    rvec_t                          exponents;
    rvec_t                          coefficients;
    //!@}

    size_t nComponents() const { return rep->nComponents(); }
};

//! \brief The matrix \f$M\f$ of the operation \a R about \a origin: \f$\phi_J(R^{-1}r)=\sum_I M(I,J)\,\phi_I(r)\f$, and \f$M(R_1)M(R_2)=M(R_1R_2)\f$.
//!
//! \a tol is the distance by which an atom may miss its image.
rmat_t BuildOperationRep(const std::vector<AoLMultiplet>& lMultiplets, const rmat3_t& R,
                         const rvec3_t& origin, double tol);
//! The same for an operation \f$r\to Wr+\tau\f$ in Cartesian axes.  Both throw when a set of functions has no partner where the operation puts it: the operation is
//! not a symmetry of the basis.  The action on the spin is ignored.
rmat_t BuildOperationRep(const std::vector<AoLMultiplet>& lMultiplets, const ::qchem::Symmetry::SymOp& g, double tol);
//! \brief The matrices of \a ops on functions that all sit on one atom, which every operation leaves in place: one block per set, in the order given.
//!
//! Centres, offsets and types are not read, so the list may hold several sets of one type.  An empty \a ops means the identity only.
std::vector<rmat_t> BuildOnSiteRep(const std::vector<AoLMultiplet>& lMultiplets, const std::vector<rmat3_t>& ops);

} //namespace
