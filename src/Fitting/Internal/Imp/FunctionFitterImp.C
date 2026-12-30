    // File: FunctionFitterImp.C  Shared coefficient machinery + the Scalar (overlap-metric) fitter.
module;
#include <cassert>
module qchem.Fitting.Internal.FunctionFitterImp;
import std.compat;
import qchem.Fitting.Types;
import qchem.Blaze;


namespace qchem::Fitting
{

//=========================================================================== FitImpBase (shared)
//
//  Coefficient + real-space machinery common to both faces.  The metric-specific DoFit + contraction
//  live in the leaf impls; everything here touches only itsFitCoeff (+ the basis for real-space eval).
//
template <class T, class Face, class FBS> void FitImpBase<T,Face,FBS>::ReScale(double factor)
{
    itsFitCoeff*=factor;
}

//=========================================================================== FunctionFitterImp (Scalar)
//
//  Overlap-metric (potential) fit:  c = S^-1 <f_a|f>, contracted as Sum_a c_a <Oi|f_a|Oj>.
//
template <class T> void FunctionFitterImp<T>::DoFit(const ProjectedScalar_R& r)
{
    auto Sinv=this->itsBasisSet->InvOverlap();
    this->itsFitCoeff = Sinv.Ref() * this->itsBasisSet->Overlap(*r.GetScalarFunction());
}

// Contract MY coefficients into the orbital basis set's <Oi|f_a|Oj>: the same two steps the delta and plane-wave fitters take.
template <class T> hmat_t<T> FunctionFitterImp<T>::Overlap(const BasisSet::Orbital_1E_IBS<T>& orb) const
{
    // THE ADJOINT HALF (R1.0q): no forward exists here, v(rho(r)) is pointwise nonlinear so no D is ever contracted.
    const hmat_t<T> J=DensePairProjectionIntegrator<T>(itsTables.template Table<T>(orb), this->itsBasisSet->Charge()).Adjoint(this->itsFitCoeff);
    assert(!blazem::isnan(J));
    return J;
}

// The FitImpBase face is emitted HERE, where the shared member definitions above are visible.
template class FitImpBase<double, FunctionFitter_Scalar, BasisSet::FIT_SF_NonOrtho>;
template class FunctionFitterImp<double>;

} //namespace
