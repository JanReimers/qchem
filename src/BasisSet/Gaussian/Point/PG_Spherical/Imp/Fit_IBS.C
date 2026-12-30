// File: BasisSet/Gaussian/Point/PG_Spherical/Imp/Fit_IBS.C  Spherical-Gaussian fit basis set, for MO calcs.
module;
#include <cassert>

module qchem.BasisSet.Gaussian.Point.PG_Spherical;
import std.compat;
import qchem.Blaze;   // blazem:: in the asserts: invisible to an NDEBUG build
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

namespace qchem::BasisSet::Gaussian::PG_Spherical
{

// Per-fit-component charge.  EFit_IBS IS-A spherical NR_Evaluator, so Charge(i) is the inherited
// transform-summed monopole (zero for the l>0 harmonics, nonzero only for the s components).
rvec_t EFit_IBS::MakeCharge() const
{
    rvec_t c(size());
    for (size_t i=0;i<size();i++) c[i]=Sph::NR_Evaluator::Charge(i);  // (Fit_IBS also declares Charge)
    return c;
}

// Cross fit-fit Coulomb repulsion (this fit x another fit), through the evaluator's cross Repulsion2C.
rmat_t EFit_IBS::MakeRepulsion(const rFIT_CD_ABS& _b) const
{
    if (&_b==static_cast<const rFIT_CD_ABS*>(this)) return rmat_t(Repulsion().Ref());   // against itself: the metric, already cached
    // A cross fit-fit repulsion needs the partner's spherical evaluator: a fit of another family has none.
    const Sph::NR_Evaluator* b=&RequireFace<Sph::NR_Evaluator>(_b, "PG_Spherical EFit_IBS::MakeRepulsion", "the partner fit");
    size_t Na=size(),Nb=b->size();
    rmat_t s(Na,Nb);
    for (size_t ia=0;ia<Na;ia++)
        for (size_t ib=0;ib<Nb;ib++)
            s(ia,ib)=Repulsion2C(ia,*b,ib);
    assert(!blazem::isnan(s));
    return s;
}

} //namespace
