// File: BasisSet/Internal/ThreeCentreSource.C  Where a BasisSet_DFT gets one block's <ab|f> table from: the block, or a point fit basis.
//! \file BasisSet/Internal/ThreeCentreSource.C
//! \brief Where a BasisSet_DFT gets one block's <ab|f> table from: the block, or a point fit basis.
//! \ingroup qcBasisSet
//
// V-DFT-BASISSET stage B (user 2026-12-30, "Approve.").  The tables belong to the basis SET (BlockedPairProjection), and only its maker asks for one
// block's: BasisSet_DFTImp walks its blocks through InsertOverlap3C and its siblings below.  Two sources, by who can integrate:
//   - an ANALYTIC fit (Gaussian, radial, plane wave): the orbital block does, and its parent's cache keeps the table (BlockTables);
//   - a POINT fit (the delta basis): the fit does, from the block's values at its own points (PointFitTables).
export module qchem.BasisSet.Internal.ThreeCentreSource;
import std.compat;
export import qchem.BasisSet.Orbital_DFT_IBS;
export import qchem.BasisSet.BlockedPairProjection;
import qchem.FaceMissing;   // RequireFace

export namespace qchem::BasisSet
{

//! \brief An orbital block's tables against an analytic fit basis, SHARED with its parent's cache.  The element type follows the FIT.
template <class TFit> class BlockTables
{
public:
    virtual ~BlockTables() = default;
    virtual std::shared_ptr<const PairProjection<TFit>> ShareOverlap3C  (const FIT_SF_ABS<TFit>& fit) const=0;
    virtual std::shared_ptr<const PairProjection<TFit>> ShareRepulsion3C(const FIT_CD_ABS<TFit>& fit) const=0;
};

//! \brief A point fit basis's tables on a block of scalar \a U: the forward and adjoint of \f$\overline{\chi_i}\chi_j\f$ and of its gradient at its points.
//! The tables call back into the fit, so they live no longer than it does (BlockedPairProjection keeps it alive).
template <class U> class PointFitTables
{
public:
    virtual ~PointFitTables() = default;
    virtual std::shared_ptr<const PairProjection<U>> ShareOverlap3C(const Orbital_1E_IBS<U>& block) const=0;
    //! \f$\nabla(\overline{\chi_i}\chi_j)(r_g)\f$, a GGA's: ONE coefficient axis 3N long, x at every point, then y, then z.
    //!   - \c applyRaw(D): \f$[\nabla\rho]_{aN+g}=\sum_{ij}D_{ij}\,\partial_a(\overline{\chi_i}\chi_j)(r_g)\f$, for a Hermitian D;
    //!   - \c applyRawAdjoint(c): \f$H_{ij}=\sum_g w_g\sum_a c_{aN+g}\,\partial_a(\overline{\chi_i}\chi_j)(r_g)\f$, the weights inside, so the pair is
    //!     the exact transpose and \f$H=\partial E/\partial D\f$ holds for the gradient part.
    virtual std::shared_ptr<const PairProjection<U>> ShareGradOverlap3C(const Orbital_1E_IBS<U>& block) const=0;
};

//! \name One block's table into the set's: each asks the source that can integrate it, and THROWS (\c FaceMissing) when neither can.
//!@{
template <class T, class U> void InsertOverlap3C(BlockedPairProjection<T>& tables, const FIT_SF_ABS<T>& fit, const Orbital_1E_IBS<U>& block)
{
    if (const auto* points=dynamic_cast<const PointFitTables<U>*>(&fit)) tables.Insert(block, points->ShareOverlap3C(block));
    else tables.Insert(block, RequireFace<BlockTables<T>>(&block, "BasisSet_DFT::Overlap3C", "an orbital block's integrals against the fit '"+fit.Name()+"'").ShareOverlap3C(fit));
}
template <class T, class U> void InsertRepulsion3C(BlockedPairProjection<T>& tables, const FIT_CD_ABS<T>& fit, const Orbital_1E_IBS<U>& block)
{
    tables.Insert(block, RequireFace<BlockTables<T>>(&block, "BasisSet_DFT::Repulsion3C", "an orbital block's integrals against the fit '"+fit.Name()+"'").ShareRepulsion3C(fit));
}
template <class T, class U> void InsertGradOverlap3C(BlockedPairProjection<T>& tables, const FIT_SF_ABS<T>& fit, const Orbital_1E_IBS<U>& block)
{
    tables.Insert(block, RequireFace<PointFitTables<U>>(&fit, "BasisSet_DFT::GradOverlap3C", "a fit basis whose functions are points").ShareGradOverlap3C(block));
}
//!@}

} //namespace
