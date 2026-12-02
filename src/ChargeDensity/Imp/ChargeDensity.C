// File: ChargeDensity.C  Interface for the charge density category.
module;
#include <cassert>
module qchem.ChargeDensity;
import std.compat;
import qchem.Symmetry.Spin;

namespace qchem::ChargeDensity
{

// (The polarized CONTAINER -- tPolarized_CD, its Fourier/HF CRTP mixins and the Up/Down partner guard --
//  is gone: V1.37.  A polarized density is ONE tComposite_CD over full Irreps whose channels are VIEWS;
//  see Imp/CompositeCD.C, where the ↑/↓ summation tree those bodies expressed lives on as the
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

} //namespace
