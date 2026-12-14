// File: LASolver/Imp/OverlapSpectrum.C  One overlap block's eigendecomposition, built once.
module qchem.LASolver.OverlapSpectrum;
import qchem.Blaze;
import qchem.Reporting;

namespace qchem
{

template <class T> void OverlapSpectrum<T>::Build() const
{
    std::call_once(itsOnce, [this]
    {
        blazem::eigen(itsS.Ref(), itsW, itsU);   // ascending; the call every reader used to make for itself (no number moves)
        // A cached table reports itself as it fills, at the caller's cursor (CLAUDE.md run report; BasisCache's tables do the same).
        report::Accumulate("cache", "overlapSpectrumBytes", double(itsU.rows())*double(itsU.columns())*sizeof(T)+double(itsW.size())*sizeof(double));
        report::Accumulate("cache", "overlapSpectrumEntries", 1.0);
    });
}

template <class T> const rvec_t&   OverlapSpectrum<T>::Eigenvalues () const {Build(); return itsW;}
template <class T> const mat_t<T>& OverlapSpectrum<T>::Eigenvectors() const {Build(); return itsU;}

template class OverlapSpectrum<double>;
template class OverlapSpectrum<dcmplx>;

} // namespace qchem
