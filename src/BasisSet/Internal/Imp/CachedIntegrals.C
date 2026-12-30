// File: BasisSet/Internal/Imp/CachedIntegrals.C  The cached fit metric and 3-centre accessors.
module;
module qchem.BasisSet.Internal.CachedIntegrals;
import qchem.BasisSet.Internal.OneBlockSet;   // a fit basis serves one set of orbital blocks
import qchem.FaceMissing;                      // RequireFace

namespace qchem::BasisSet
{

namespace
{
// A block asked for its table against fit basis \a c: refused when c already serves another set's block of this irrep (OneBlockSet).
template <class B, class F> void RequireSameSet(const B& block, const F& c)
{
    RequireFace<OneBlockSet>(&c, "CachedFit3C", "which orbital blocks a fit basis serves").RequireSameSet(block.GetSymt(), block.Instance(), c.Name());
}
}

ReadOnly<rsmat_t> CachedOverlap::Overlap() const
{
    return ReadOnly<rsmat_t>(this->Cache().template Get<double>(BasisCache::Own::Overlap, this->CacheIndex(), [this]{ return this->MakeOverlap(); }));
}

template <class T, class TFit> const PairProjection<TFit>& CachedFit3C<T,TFit>::Overlap3C(const FIT_SF_ABS<TFit>& c) const
{
    RequireSameSet(*this, c);
    return this->Cache().template Get<TFit>(BasisCache::Three::Overlap, this->CacheIndex(), c.Instance(), c.Name(),
        [this,&c]{ return this->MakeOverlap3C(c); });
}
//! 3 centre repulsion used for DFT \f$\left\langle a\left(1\right)b\left(1\right)\left|\frac{1}{r_{12}}\right|c\left(2\right)\right\rangle =\int d^{3}\vec{r}_{1}\:d^{3}\vec{r}_{2}\:g_{a}\left(\vec{r}_{1}\right)g_{b}\left(\vec{r}_{1}\right)\frac{1}{r_{12}}f_{c}\left(\vec{r}_{2}\right) \f$
template <class T, class TFit> const PairProjection<TFit>& CachedFit3C<T,TFit>::Repulsion3C(const FIT_CD_ABS<TFit>& c) const
{
    RequireSameSet(*this, c);
    return this->Cache().template Get<TFit>(BasisCache::Three::Repulsion, this->CacheIndex(), c.Instance(), c.Name(),
        [this,&c]{ return this->MakeRepulsion3C(c); });
}
template class CachedFit3C<double>;
template class CachedFit3C<dcmplx>;          // the reciprocal-space lineage
template class CachedFit3C<double,dcmplx>;   // a REAL TRIM block on the run's complex fit basis (doc/RealComplexPlan.md)

} //namespace
