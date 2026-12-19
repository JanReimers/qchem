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

// BASIS-NEUTRAL linear-dependence detector (doc/GPWPlan1.md §4a).  The COUNT of redundant dimensions comes from the overlap SPECTRUM
// (the eigenvalues below the caller's floor), the WHICH from a pivoted-Cholesky ordering -- decoupled, so the whole overlap-defined
// "block" is removed as a unit.  The floor is the caller's: the gap heuristic that used to live here moved to the policy layer
// (OrthoDropFloor, user 2026-12-19).  Pure LA -- knows nothing about basis type.
template <class T> std::vector<size_t> qchem::PivotedCholeskyDropsBelow(const OverlapSpectrum<T>& spectrum, double lambdaMin)
{
    if (!(lambdaMin>=0.0)) throw std::invalid_argument("PivotedCholeskyDropsBelow: lambda_min must be >= 0");
    const hmat_t<T>& S = spectrum.S();
    const size_t n = S.rows();
    if (n==0) return {};
    const rvec_t& w = spectrum.Eigenvalues();             // ascending; built once, on the first ask (BasisSet stage 3b, Q6)
    size_t nDrop=0;
    while (nDrop<n && w[nDrop]<lambdaMin) ++nDrop;       // the COUNT, from the spectrum
    if (nDrop==0) return {};
    mat_t<T> Sm(S);                                       // the WHICH, from the pivot order: the same count-mode factor Auto runs
    std::vector<size_t> piv(n);
    const size_t m=PivotedCholeskyTieStable(Sm, piv, -1.0, n-nDrop);
    std::vector<size_t> drops(piv.begin()+m, piv.end());
    std::sort(drops.begin(), drops.end());
    return drops;
}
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
template std::vector<size_t> qchem::PivotedCholeskyDropsBelow<double>(const OverlapSpectrum<double>&, double);
template std::vector<size_t> qchem::PivotedCholeskyDropsBelow<dcmplx>(const OverlapSpectrum<dcmplx>&, double);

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
        ret = new LASolverAuto<T>(TruncationTolerance);   // the policy's lambda_min: the count below it drops (0: plain Cholesky)
        break;
    }
    assert(ret);
    return ret;
}

template LASolver<double>* LASolver<double>::Factory(qchem::Ortho, double, size_t);
template LASolver<dcmplx>* LASolver<dcmplx>::Factory(qchem::Ortho, double, size_t);
