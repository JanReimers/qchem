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
import qchem.BasisSet.Internal.PrimitiveStore;   // S5: the store the kernels take (an Internal module: imported directly, never re-exported)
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

rmat_t EFit_IBS::MakeRepulsion(const rFIT_CD_ABS& _b) const
{   
    // A cross fit-fit repulsion needs the partner's Cartesian data: a fit of another family has none.
    const PGData* a=&RequireFace<PGData>(this, "PG_Cart EFit_IBS::MakeRepulsion");
    const PGData* b=&RequireFace<PGData>(_b, "PG_Cart EFit_IBS::MakeRepulsion", "the partner fit");
    const size_t Na=a->size(),Nb=b->size();
    const PrimitiveStore scratch;   // b may be another fit (another owner): this fill's lookups die with it (S5)
    rmat_t s(Na,Nb);
    for (size_t ia=0;ia<Na;ia++)
        for (size_t ib=0;ib<Nb;ib++)
            s(ia,ib)=a->radials[ia]->Repulsion2C(scratch,
                *b->radials[ib],a->pols[ia],b->pols[ib])*a->ns[ia]*b->ns[ib];
    assert(!blazem::isnan(s));
    return s;
}

Outcome<rvec3vec_t,AD::NoGradient> EFit_IBS::MakeRepulsionPullback(const rsmat_t& A, const Structure* st) const
{
    const NR_Evaluator& e=*this;   // the block IS-A MnD evaluator (IrrepBasisSet's base): Enzyme over its own Repulsion2C
    return Outcome<rvec3vec_t,AD::NoGradient>::Ok(e.RepulsionTwoCPullback(A, st));
}

} //namespace