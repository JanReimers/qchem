// File: BasisSet/Gaussian/PG_Cart/Imp/Fit_IBS.C  Polarized Gaussian fit basis set, for MO calculations.
module;
#include <cassert>
// #include <algorithm> //Need std::max

module qchem.BasisSet.Gaussian.PG_Cart;
import std.compat;
import qchem.Blaze;   // blazem:: in the asserts: invisible to an NDEBUG build
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;
import qchem.BasisSet;
import qchem.Structure;
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

namespace qchem::BasisSet::Gaussian::PG_Cart
{
using namespace ::qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD;  // Cartesian glue moved out to PG_Cart_MnD

rvec_t EFit_IBS::MakeCharge() const
{
    const PGData* a=&RequireFace<PGData>(this, "PG_Cart EFit_IBS::MakeCharge");
    rvec_t c(a->size());
    int i=0;
    for (auto r:a->radials)
    {
        c[i]=r->GetCharge(a->pols[i])*a->ns[i]; 
        i++;       
    }

    // 1 line copilot version
    //for (auto i:ab->ns.indices())  c(i)=ab->radials[i-1]->GetCharge(ab->pols[i-1])*ab->ns(i);
    return c;
}

rsmat_t EFit_IBS::MakeOverlap() const
{
    return Provided(itsIntegrals.oneElectron, "PG_Cart EFit_IBS::MakeOverlap").Overlap(Functions(), Pairs());
}
rsmat_t EFit_IBS::MakeRepulsion() const {return Provided(itsIntegrals.twoCentre, "PG_Cart EFit_IBS::MakeRepulsion").Coulomb2C(Functions());}

rmat_t EFit_IBS::MakeRepulsion(const rFIT_CD_ABS& _b) const
{
    if (&_b==static_cast<const rFIT_CD_ABS*>(this)) return rmat_t(Repulsion().Ref());   // against itself: the metric, already cached
    const GaussianBlock& b=RequireFace<GaussianBlock>(_b, "PG_Cart EFit_IBS::MakeRepulsion", "the partner fit");
    const rmat_t s=Provided(itsIntegrals.twoCentre, "PG_Cart EFit_IBS::MakeRepulsion").Coulomb2C(Functions(), b.Functions());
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
    return NoGeometryDerivativeYet<rvec3vec_t>(g ? "the "+g->Name()+" engine on the PG_Cart fit block" : std::string("the PG_Cart fit block, given no such integrals,"), "Coulomb-metric pullback");
}

} //namespace