// File: LASolver/Imp/Factory.C
module;
#include <cassert>
module qchem.LASolver;
import std.compat;
import qchem.LASolver.Internal.Lapack;
import qchem.Blaze;

using qchem::LASolverEigen;
using qchem::LASolverSVD;
using qchem::LASolverCholesky;
using qchem::LASolverOrthonormal;
using qchem::LASolverCholeskyPivoted;
using qchem::LASolverAuto;

// BASIS-NEUTRAL linear-dependence detector (doc/GPWPlan1.md §4a).  The COUNT of redundant dimensions comes
// from the overlap SPECTRUM (the gap), the WHICH from a pivoted-Cholesky ordering -- decoupled, so the whole
// overlap-defined "block" is removed as a unit and no stray function is left behind by a tol heuristic.
// (Same 3-case gap heuristic as the ortho path's detect_null_gap: leading non-positive; a >30x clean gap in
// the low spectrum; else the 1e-8 absolute floor.)  Pure LA -- knows nothing about basis type; the driver
// hands it the right S (full overlap, or the LARGE sector only for a kinetic-balance RKB basis).
template <class T> std::vector<size_t> qchem::PivotedCholeskyDrops(const hmat_t<T>& S)
{
    return PivotedCholeskyDrops(OverlapSpectrum<T>(ReadOnly<hmat_t<T>>(hmat_t<T>(S))));   // a spectrum of its own: S is no basis's
}
template <class T> std::vector<size_t> qchem::PivotedCholeskyDrops(const OverlapSpectrum<T>& spectrum)
{
    const hmat_t<T>& S = spectrum.S();
    const size_t n = S.rows();
    if (n==0) return {};
    const rvec_t& w = spectrum.Eigenvalues();             // ascending; built once, on the first ask (BasisSet stage 3b, Q6)
    // --- gap-count: the redundant subspace dimension nDrop ---
    static constexpr double kGapRatio=30.0, kLowFrac=1e-3, kEpsFloor=1e-8;
    const double wmax=w[n-1];
    size_t k=0; while (k<n && w[k]<=0.0) ++k;             // (1) leading non-positive (indefinite roundoff)
    size_t cut=k; double bestR=1.0;
    for (size_t i=k;i+1<n && w[i]<wmax*kLowFrac;++i)      // (2) largest low-spectrum ratio
        { double r=w[i+1]/w[i]; if (r>bestR){bestR=r; cut=i+1;} }
    size_t nDrop;
    if (bestR>kGapRatio) nDrop=cut;                       // clean gap
    else { size_t m=k; while (m<n && w[m]<kEpsFloor) ++m; nDrop=m; }   // (3) absolute floor
    if (nDrop==0) return {};                              // well-conditioned: nothing redundant
    // --- pivoted Cholesky for the ORDERING; drop the last nDrop (least-independent) ---
    mat_t<T> Sm(S);
    std::vector<size_t> piv(n);
    const double lo=(nDrop>0?w[nDrop-1]:0.0), hi=w[nDrop];
    const double tol=(lo>0.0)?std::sqrt(lo*hi):hi*1e-3;   // gap-middle just to reveal a clean pivot order
    PivotedCholeskyTieStable(Sm, piv, tol);              // piv: full permutation, most-independent first, ties to the lowest index
    std::vector<size_t> drops;
    for (size_t j=n-nDrop;j<n;++j) drops.push_back(piv[j]);
    std::sort(drops.begin(), drops.end());
    return drops;
}
template std::vector<size_t> qchem::PivotedCholeskyDrops<double>(const hmat_t<double>&);
template <class T> std::vector<size_t> qchem::PivotedCholeskyDrops(const hmat_t<T>& S, double tol)
{
    const size_t n = S.rows();
    if (n==0) return {};
    mat_t<T> Sm(S);
    std::vector<size_t> piv(n);
    const size_t m = PivotedCholeskyTieStable(Sm, piv, tol);   // the SAME call the ortho path makes
    std::vector<size_t> drops;
    for (size_t j=m;j<n;++j) drops.push_back(piv[j]);
    std::sort(drops.begin(), drops.end());
    return drops;
}
template std::vector<size_t> qchem::PivotedCholeskyDrops<double>(const hmat_t<double>&, double);
template std::vector<size_t> qchem::PivotedCholeskyDrops<dcmplx>(const hmat_t<dcmplx>&, double);
template std::vector<size_t> qchem::PivotedCholeskyDrops<dcmplx>(const hmat_t<dcmplx>&);
template std::vector<size_t> qchem::PivotedCholeskyDrops<double>(const OverlapSpectrum<double>&);
template std::vector<size_t> qchem::PivotedCholeskyDrops<dcmplx>(const OverlapSpectrum<dcmplx>&);

template <class T> LASolver<T>* LASolver<T>::
    Factory(qchem::Ortho ortho, double TruncationTolerance, size_t numBands)
{
    if (numBands>0 && ortho!=qchem::Orthonormal)
        throw std::invalid_argument("LASolver::Factory: a band count (partial eigensolve) is implemented for Ortho::Orthonormal only");
    LASolver<T>* ret = nullptr;
    switch (ortho)
    {
    case qchem::Cholesky:
        // Cholesky does not truncate: a tolerance is not ITS input.  The callers pass one only to a truncating solver
        // (RunOptions::SolverTruncation); the floor a user states is the trim's, reported by the facade (OpenWork §3, 2026-11-12).
        ret = new LASolverCholesky<T>();
        break;
    case qchem::Eigen:   ret = new LASolverEigen<T>(TruncationTolerance); break;
    case qchem::SVD:     ret = new LASolverSVD  <T>(TruncationTolerance); break;
    case qchem::CholeskyPivoted: ret = new LASolverCholeskyPivoted<T>(TruncationTolerance); break;
    case qchem::Orthonormal: ret = new LASolverOrthonormal<T>(numBands); break;
    case qchem::Auto:
        ret = new LASolverAuto<T>();                 // Auto derives its own floor (gap detection): no tolerance is its input
        break;
    }
    assert(ret);
    return ret;
}

template LASolver<double>* LASolver<double>::Factory(qchem::Ortho, double, size_t);
template LASolver<dcmplx>* LASolver<dcmplx>::Factory(qchem::Ortho, double, size_t);
