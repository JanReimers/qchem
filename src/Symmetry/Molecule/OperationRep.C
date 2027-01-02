// File: Symmetry/OperationRep.C  Representation of an orthogonal operation on a whole AO basis.
//
// It combines where each seed's centre goes (to a seed of the same kind) with how its functions turn, and the norm of each function.  It does not know whether the
// functions are x^a y^b z^c or harmonics, so one list may hold both.

//! \brief qchem.Symmetry.Molecule.OperationRep: the matrix of a symmetry operation on a whole basis of atomic functions.
//! \ingroup qcSymmetry
//!
//! An operation moves each atom onto one of the same kind, and turns the functions on it.  The basis is a list of seeds (\ref SymmetryAnalyticSeed_usage "AnalyticSeed"), each of
//! which says where its functions sit and how they turn, and \c BuildOperationRep makes the matrix from that.
//!
//! \anchor SymmetryOperationRep_usage
//! \par Usage
//! \include Symmetry/examples/OperationRep.C
export module qchem.Symmetry.Molecule.OperationRep;
import std.compat;
import qchem.Symmetry.SymOp;                       // SymOp {W|tau} (the Cartesian-frame overload)
export import qchem.Symmetry.AnalyticSeed;         // SeedList, LMultipletRep, rmat_t / rmat3_t / rvec_t

export namespace qchem::Symmetry::Molecule
{

//! \brief The matrix \f$M\f$ of the operation \a R about \a origin: \f$\phi_J(R^{-1}r)=\sum_I M(I,J)\,\phi_I(r)\f$, and \f$M(R_1)M(R_2)=M(R_1R_2)\f$.
//!
//! \a tol is the distance by which an atom may miss its image.
rmat_t BuildOperationRep(const SeedList& seeds, const rmat3_t& R, const rvec3_t& origin, double tol);
//! The same for an operation \f$r\to Wr+\tau\f$ in Cartesian axes.  Both throw when a seed has no partner where the operation puts it: the operation is
//! not a symmetry of the basis.  The action on the spin is ignored.
rmat_t BuildOperationRep(const SeedList& seeds, const ::qchem::Symmetry::SymOp& g, double tol);
//! \brief The matrices of \a ops on functions that all sit on one atom, which every operation leaves in place: one block per seed, in the order given.
//!
//! Centres are not read, so the list may hold several seeds of one kind.  An empty \a ops means the identity only.
std::vector<rmat_t> BuildOnSiteRep(const SeedList& seeds, const std::vector<rmat3_t>& ops);

} //namespace
