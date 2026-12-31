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

namespace
{
const CoulombFitIntegrals& Coulomb(const EngineBlock& b) {return RequireFace<CoulombFitIntegrals>(b.Engine(), "PG_Cart EFit_IBS", "the integral engine");}
}
rsmat_t EFit_IBS::MakeOverlap() const
{
    return RequireFace<OneElectronIntegrals>(Engine(), "PG_Cart EFit_IBS::MakeOverlap", "the integral engine").Overlap(Functions(), Pairs());
}
rsmat_t EFit_IBS::MakeRepulsion() const {return Coulomb(*this).Coulomb2C(Functions());}

rmat_t EFit_IBS::MakeRepulsion(const rFIT_CD_ABS& _b) const
{
    if (&_b==static_cast<const rFIT_CD_ABS*>(this)) return rmat_t(Repulsion().Ref());   // against itself: the metric, already cached
    const EngineBlock& b=RequireFace<EngineBlock>(_b, "PG_Cart EFit_IBS::MakeRepulsion", "the partner fit");
    const rmat_t s=Coulomb(*this).Coulomb2C(Functions(), b.Functions());
    assert(!blazem::isnan(s));
    return s;
}

Outcome<rvec3vec_t,AutoDiff::NoGradient> EFit_IBS::MakeRepulsionPullback(const rsmat_t& A, const Structure* st) const
{
    const NR_Evaluator& e=*this;   // the block IS-A MnD evaluator (IrrepBasisSet's base): Enzyme over its own Repulsion2C
    return Outcome<rvec3vec_t,AutoDiff::NoGradient>::Ok(e.RepulsionTwoCPullback(A, st));
}

} //namespace