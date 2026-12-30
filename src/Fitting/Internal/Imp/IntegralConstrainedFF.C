// File: IntegralConstrainedFF.C  Integral constrained fit.
module;
module qchem.Fitting.Internal.FunctionFitterImp;
import std.compat;
import qchem.Fitting.Types;

namespace qchem::Fitting
{

template <class T> IntegralConstrainedFF<T>::
IntegralConstrainedFF(fbs_t& fbs, BasisSet::BlockedPairProjection<T> tables, bool constrained)
    : ConstrainedFF<T>(fbs,std::move(tables),fbs->Charge(),constrained)
    {};

template class IntegralConstrainedFF<double>;

} //namespace
