// File: ChargeDensity.C  Interface for the charge density category.
module;
#include <cassert>
module qchem.ChargeDensity;
import std.compat;
import qchem.Symmetry.Spin;
import qchem.BasisSet.IrrepFoldRecord;   // IrrepFold::FoldDomain, SummedPairWeights: the default whole-density pullback's folds

namespace qchem::ChargeDensity
{

// (The polarized CONTAINER -- tPolarized_CD, its Fourier/HF CRTP mixins and the Up/Down partner guard --
//  is gone: V1.37.  A polarized density is ONE tBlocked_CD over full Irreps whose channels are VIEWS;
//  see Imp/Blocked_CD.C, where the ↑/↓ summation tree those bodies expressed lives on as the
//  per-channel grouping.)

//----------------------------------------------------------------------------------
//
//  The magnetization m(r) = rho_up - rho_down.
//
template <class T> tSpinDensity<T>::tSpinDensity(std::unique_ptr<tDM_CD<T>> up,
                                                 std::unique_ptr<tDM_CD<T>> down)
: itsSpinUpCD  (std::move(up  ))
, itsSpinDownCD(std::move(down))
{
    assert(itsSpinUpCD);
    assert(itsSpinDownCD);
};
// No destructor: the unique_ptr members free the channels, and being move-only they delete the copy
// operations whose absence made the raw-pointer form a double-delete (V1.25).

template <class T> double tSpinDensity<T>::operator()(const rvec3_t& r) const
{
    return (*itsSpinUpCD)(r) - (*itsSpinDownCD)(r);
}

template <class T> rvec_t tSpinDensity<T>::operator()(const rvec3vec_t& rs) const
{
    const rvec_t up=(*itsSpinUpCD)(rs), down=(*itsSpinDownCD)(rs);
    rvec_t m(rs.size());
    for (size_t q=0;q<rs.size();q++) m[q]=up[q]-down[q];   // the pointwise expression, term for term: the same bits
    return m;
}

template <class T> rvec3_t tSpinDensity<T>::Gradient  (const rvec3_t& r) const
{
    // No UT coverage
    return itsSpinUpCD->Gradient(r) - itsSpinDownCD->Gradient(r);
}

template class tSpinDensity<double>;
template class tSpinDensity<dcmplx>;

//----------------------------------------------------------------------------------
//
//  THE DEFAULT WHOLE-DENSITY PULLBACK AND VIRIAL: one call per FOLD (V-BLOCK-DENSITY-SEAL step 2, user rulings 2026-12-19: "Yes let's try
//  the PairWeights idea and remove BlockDensity", "1. Approve PairWeights hubs", and the controller's "the face first (0 movers), then
//  the fold").  Measured beforehand (OOD-SOLID V-BLOCK-DENSITY-SEAL (3)): at k222 one walk over the summed weights is 7-10x faster than
//  eight block walks, and the sum costs nothing measurable.
//
namespace
{
//! One fold: its members' pair weights in block order, and the member block that answers for them (a run-scalar block when the fold has
//! one, else a real TRIM block through the term's real-block face).
template <class T> struct Fold
{
    const tobs_t<T>*      bs =nullptr;
    const tobs_t<double>* rbs=nullptr;
    Spin s=Spin::None;
    bool mixedSpin=false;
    std::vector<std::unique_ptr<BasisSet::PairWeights>> own;   //!< the members' weights, built for the call (each reads its block's D)
    std::vector<const BasisSet::PairWeights*> w;               //!< the same, as the fold's sum takes them
    std::array<uint64_t,2> domain{0,0};   //!< {0,0}: a block that folds with nothing
};
//! A block's fold domain through its record (an abstract -> abstract cross-cast); {0,0} for a basis with no fold (a molecule's raw block,
//! a plane-wave block), which then stands alone.
template <class B> std::array<uint64_t,2> DomainOf(const B* bs)
{
    const auto* f=dynamic_cast<const BasisSet::IrrepFold*>(bs);
    return f ? f->FoldDomain() : std::array<uint64_t,2>{0,0};
}
//! \a b's blocks as folds, in first-appearance order (the run-scalar blocks, then the real ones).
template <class T> std::vector<Fold<T>> FoldsOf(const WeightedBlocks<T>& b)
{
    std::vector<Fold<T>> out;
    auto join=[&]<class U>(const tWeightedBlock<U>* blk)
    {
        if (!blk) throw std::logic_error("tStatic_PC::PullbackBlocks: a null block in the list");
        const tobs_t<U>* bs=blk->GetBasis();
        const Spin s=blk->GetSpin();
        const std::array<uint64_t,2> d=DomainOf(bs);
        const bool folds= d[0]!=0 || d[1]!=0;
        size_t k=out.size();
        if (folds) for (size_t q=0;q<out.size();q++) if (out[q].domain==d) {k=q; break;}
        if (k==out.size()) { out.emplace_back(); out.back().s=s; if (folds) out.back().domain=d; }
        Fold<T>& f=out[k];
        if (s!=f.s) f.mixedSpin=true;
        f.own.push_back(blk->MakePairWeights());
        f.w.push_back(f.own.back().get());
        if constexpr (std::is_same_v<U,T>) { if (!f.bs) f.bs=bs; }
        else                               { if (!f.rbs) f.rbs=bs; }
    };
    for (const auto* x : b.blocks) join(x);
    for (const auto* x : b.real)   join(x);
    return out;
}
//! The term's real-block face, for a fold of real blocks only inside a complex run (an abstract -> abstract cross-cast, as \c tBlocked_CD's
//! per-block loop did); the term itself in a real run.  THROWS without it: a real block needs it.
template <template <class> class Face, class T> const Face<double>* RealFace(const Face<T>* term, bool needed, const char* who, const char* face)
{
    if constexpr (std::is_same_v<T,double>) return term;
    else
    {
        if (!needed) return nullptr;
        auto* rv=dynamic_cast<const Face<double>*>(term);
        if (!rv) throw std::logic_error(std::string(who)+": a real block needs the term's real-block client "+face+" (GeometryOptimizationPlan §13.2)");
        return rv;
    }
}
} // namespace

template <class T> rvec3vec_t tStatic_PC<T>::PullbackBlocks(const WeightedBlocks<T>& b, const Structure* st) const
{
    rvec3vec_t F;
    auto add=[&](const rvec3vec_t& f)
    {
        if (F.size()==0) { F=f; return; }
        if (f.size()!=F.size()) throw std::logic_error("tStatic_PC::PullbackBlocks: two folds answered for different atom counts");
        for (size_t A=0;A<F.size();A++) F[A]+=f[A];
    };
    const std::vector<Fold<T>> folds=FoldsOf(b);
    const tStatic_PC<double>* rv=RealFace<tStatic_PC>(this, !b.real.empty(), "tStatic_PC::PullbackBlocks", "tStatic_PC<double>");
    for (const Fold<T>& f : folds)
    {
        std::optional<BasisSet::SummedPairWeights> sum;
        if (f.w.size()>1) sum.emplace(f.w);
        const BasisSet::PairWeights& w = sum ? static_cast<const BasisSet::PairWeights&>(*sum) : *f.w.front();
        const Spin s= f.mixedSpin ? Spin::None : f.s;
        if (f.bs) add(Pullback(f.bs, s, w, st));
        else      add(rv->Pullback(f.rbs, s, w, st));
    }
    return F;
}
template <class T> rmat3d_t tStatic_VC<T>::VirialBlocks(const WeightedBlocks<T>& b, const Structure* st) const
{
    rmat3d_t V(0,0,0, 0,0,0, 0,0,0);
    const std::vector<Fold<T>> folds=FoldsOf(b);
    const tStatic_VC<double>* rv=RealFace<tStatic_VC>(this, !b.real.empty(), "tStatic_VC::VirialBlocks", "tStatic_VC<double>");
    for (const Fold<T>& f : folds)
    {
        std::optional<BasisSet::SummedPairWeights> sum;
        if (f.w.size()>1) sum.emplace(f.w);
        const BasisSet::PairWeights& w = sum ? static_cast<const BasisSet::PairWeights&>(*sum) : *f.w.front();
        const Spin s= f.mixedSpin ? Spin::None : f.s;
        if (f.bs) V+=Virial(f.bs, s, w, st);
        else      V+=rv->Virial(f.rbs, s, w, st);
    }
    return V;
}
template class tStatic_PC<double>;
template class tStatic_PC<dcmplx>;
template class tStatic_VC<double>;
template class tStatic_VC<dcmplx>;

} //namespace
