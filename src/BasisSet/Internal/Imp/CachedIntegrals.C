// File: BasisSet/Internal/Imp/CachedIntegrals.C  The cached fit metric and 3-centre accessors.
module;
module qchem.BasisSet.Internal.CachedIntegrals;

namespace qchem::BasisSet
{

ReadOnly<rsmat_t> CachedOverlap::Overlap() const
{
    return ReadOnly<rsmat_t>(this->Cache().template Get<double>(BasisCache::Own::Overlap, this->CacheIndex(), [this]{ return this->MakeOverlap(); }));
}

template <class T, class TFit> std::shared_ptr<const PairProjection<TFit>> CachedFit3C<T,TFit>::ShareOverlap3C(const FIT_SF_ABS<TFit>& c) const
{
    return this->Cache().template Get<TFit>(BasisCache::Three::Overlap, this->CacheIndex(), c.Instance(), c.Name(),
        [this,&c]{ return std::make_shared<const PairProjection<TFit>>(this->MakeOverlap3C(c)); });
}
//! 3 centre repulsion used for DFT \f$\left\langle a\left(1\right)b\left(1\right)\left|\frac{1}{r_{12}}\right|c\left(2\right)\right\rangle =\int d^{3}\vec{r}_{1}\:d^{3}\vec{r}_{2}\:g_{a}\left(\vec{r}_{1}\right)g_{b}\left(\vec{r}_{1}\right)\frac{1}{r_{12}}f_{c}\left(\vec{r}_{2}\right) \f$
template <class T, class TFit> std::shared_ptr<const PairProjection<TFit>> CachedFit3C<T,TFit>::ShareRepulsion3C(const FIT_CD_ABS<TFit>& c) const
{
    return this->Cache().template Get<TFit>(BasisCache::Three::Repulsion, this->CacheIndex(), c.Instance(), c.Name(),
        [this,&c]{ return std::make_shared<const PairProjection<TFit>>(this->MakeRepulsion3C(c)); });
}
template class CachedFit3C<double>;
template class CachedFit3C<dcmplx>;          // the reciprocal-space lineage
template class CachedFit3C<double,dcmplx>;   // a REAL TRIM block on the run's complex fit basis (doc/RealComplexPlan.md)

} //namespace
