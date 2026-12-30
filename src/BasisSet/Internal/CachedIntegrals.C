// File: BasisSet/Internal/CachedIntegrals.C  The cached fit metric and 3-centre accessors, read through a block's CacheSlot.
//! \file BasisSet/Internal/CachedIntegrals.C
//! \brief The cached fit metric and 3-centre accessors, read through a block's CacheSlot.
//! \ingroup qcBasisSet
//
// D-BASISCACHE-FANIN (the user's ruling 2026-11-18, option (a)): the faces declare these Gets pure virtual and never see the cache; a
// family lists the mixin beside the family mixin that supplies the matching Make* (see Internal/CacheSlot.C).
module;
export module qchem.BasisSet.Internal.CachedIntegrals;
export import qchem.BasisSet.Internal.CacheSlot;
export import qchem.BasisSet.Orbital_1E_IBS;
export import qchem.BasisSet.Orbital_DFT_IBS;
export import qchem.BasisSet.Internal.ThreeCentreSource;   // BlockTables: what CachedFit3C answers

export namespace qchem::BasisSet
{

//! A FIT set's cached metric: MakeOverlap() built once, in the parent's cache under this block's index.  Fit sets only (user ruling Q1
//! 2026-12-13): an orbital block's S is cached by its basis (\c tBasisSet::GetOverlap), and the orbital T likewise.  No string key, so no
//! collision class (the NaF 113x113 overlap once served to a later CsI basis at the same address cannot recur: the cache dies with its
//! basis).
class CachedOverlap
    : protected virtual CacheSlot
    , public    virtual FIT_SF_NonOrtho
{
public:
    ReadOnly<rsmat_t> Overlap() const override;   //!< shares the parent cache's table (one refcount)
};

//! The cached 3-centre tensors \f$\langle ab|c\rangle\f$ (overlap and repulsion metric), keyed by (this block's index, the fit's INSTANCE
//! serial) (doc/IntegralCacheOwnershipPlan.md S3a, §3b): never the fit's address (reused after it dies) nor its content ID.  The element
//! type follows the FIT axis (TFit, NOT T), so a real TRIM block on the run's complex fit lands in the cache's TFit map.  SHARED with the
//! cache: the basis set's BlockedPairProjection holds the handles, and an evicted table lives as long as they do.
template <class T, class TFit = T> class CachedFit3C
    : protected virtual CacheSlot
    , public    virtual Orbital_DFT_IBS<T,TFit>
    , public    virtual BlockTables<TFit>
{
public:
    std::shared_ptr<const PairProjection<TFit>> ShareOverlap3C  (const FIT_SF_ABS<TFit>& c) const override;
    std::shared_ptr<const PairProjection<TFit>> ShareRepulsion3C(const FIT_CD_ABS<TFit>& c) const override;
};

} //namespace
