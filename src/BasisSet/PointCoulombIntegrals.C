// File: BasisSet/PointCoulombIntegrals.C  The abstract face a point set's Coulomb integrals are asked through.
//! \file BasisSet/PointCoulombIntegrals.C
//! \brief The abstract face a point set's Coulomb integrals are asked through.
//! \ingroup qcBasisSet
//
// Its own module (V-RUNOPTIONS-BLAST (c), lane A 2026-12-16): it lived in qchem.BasisSet.CoulombDeltaFit_IBS, whose concrete class
// re-exports BasisCache for its constructor, so the δ density fitter -- which needs only this face -- rebuilt on every BasisCache
// extension.  Data-free; the concrete answerer is CoulombDeltaFit_IBS.
export module qchem.BasisSet.PointCoulombIntegrals;
import std.compat;
import qchem.Types;   // rvec_t, rvec3vec_t
import qchem.Mesh.CoulombOperator;   // qcMesh::PotentialLTail

export namespace qchem::BasisSet
{

//! \brief A point set's COULOMB INTEGRALS, asked of the basis (the physics round of a fitted Hartree term).  \a q are the projections
//! \f$\langle f_a|\rho\rangle\f$ on the basis's functions; the answers are on the same functions.  Data-free.
class PointCoulombIntegrals
{
public:
    virtual ~PointCoulombIntegrals() = default;
    virtual rvec_t Potential    (const rvec_t& q) const=0;                               //!< the potential's coefficients
    //! \copydoc qcMesh::CoulombOperator::PotentialAndLTail
    virtual qcMesh::PotentialLTail PotentialAndLTail(const rvec_t& q) const=0;
    virtual double SelfRepulsion(const rvec_t& q, const rvec_t& v) const=0;              //!< \f$\langle\tilde\rho|\tilde\rho\rangle\f$
    virtual double HartreeEnergy(const rvec_t& q, const rvec_t& v) const=0;              //!< \f$E_H(q)\f$, whose gradient \c Potential is
    //! \copydoc qcMesh::CoulombOperator::MakeSelfRepulsionPullback
    virtual bool       CanPullbackSelfRepulsion() const {return false;}
    virtual rvec3vec_t MakeSelfRepulsionPullback(const rvec_t&) const
    {throw std::logic_error("PointCoulombIntegrals: these Coulomb integrals give no self-repulsion pullback (ask CanPullbackSelfRepulsion first)");}
};

} //namespace qchem::BasisSet
