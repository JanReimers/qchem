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

rsmat_t EFit_IBS::MakeOverlap() const
{
    return Provided(itsIntegrals.oneElectron, "PG_Spherical EFit_IBS::MakeOverlap").Overlap(Functions(), Pairs());
}
rsmat_t EFit_IBS::MakeRepulsion() const {return Provided(itsIntegrals.twoCentre, "PG_Spherical EFit_IBS::MakeRepulsion").Coulomb2C(Functions());}

rmat_t EFit_IBS::MakeRepulsion(const rFIT_CD_ABS& _b) const
{
    if (&_b==static_cast<const rFIT_CD_ABS*>(this)) return rmat_t(Repulsion().Ref());   // against itself: the metric, already cached
    const GaussianBlock& b=RequireFace<GaussianBlock>(_b, "PG_Spherical EFit_IBS::MakeRepulsion", "the partner fit");
    const rmat_t s=Provided(itsIntegrals.twoCentre, "PG_Spherical EFit_IBS::MakeRepulsion").Coulomb2C(Functions(), b.Functions());
    assert(!blazem::isnan(s));
    return s;
}

bool EFit_IBS::CanPullbackRepulsion() const
{
    const auto& g=itsIntegrals.twoCentreGradients;
    return g && g->CanDifferentiate(Functions());
}
Outcome<rvec3vec_t,AutoDiff::NoGradient> EFit_IBS::MakeRepulsionPullback(const rsmat_t& A, const Structure* st) const
{
    const auto& g=itsIntegrals.twoCentreGradients;
    if (CanPullbackRepulsion()) return Outcome<rvec3vec_t,AutoDiff::NoGradient>::Ok(g->Coulomb2CPullback(Functions(), A, st));
    return NoGeometryDerivativeYet<rvec3vec_t>(g ? "the "+g->Name()+" engine on the PG_Spherical fit block" : std::string("the PG_Spherical fit block, given no such integrals,"), "Coulomb-metric pullback");
}

} //namespace
