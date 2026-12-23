// File: LASolver/OverlapSpectrum.C  One overlap block's eigendecomposition, built once, on first ask (BasisSet stage 3b).
//! \file LASolver/OverlapSpectrum.C
//! \brief One overlap block's eigendecomposition, built once, on first ask (BasisSet stage 3b).
//! \ingroup qcLASolver
//
// User ruling Q6 2026-12-13 ("I agree with your recommendations for Q{4,5,6}", on the BasisSet design note §2b): the basis caches only
// the PURE per-block eigendecomposition of S, a function of the basis alone.  The orthoTol-trimmed transform depends on a run setting
// as well, so it stays with whoever holds that tolerance (the block's LASolver), which reads this spectrum instead of redoing it.
//
// Pure linear algebra: it knows no basis type.
export module qchem.LASolver.OverlapSpectrum;
import std.compat;
export import qchem.Types;
export import qchem.Math.ReadOnly;

export namespace qchem
{

//! \brief A Hermitian overlap S and its eigendecomposition S = U diag(w) U^H, the decomposition built ONCE, on the first ask.
//!
//! A pure function of S, so it may build lazily and live as long as S does (CLAUDE.md lazy-caching rule).  It is thread-safe
//! (\c std::call_once) and changes no number: it makes the same \c blazem::eigen call every reader used to make for itself.
//! Readers (BasisSet stage 3b): the LASolver frames (Eigen, Auto, the auto-tolerance pivoted Cholesky), the basis conditioning walks
//! (\c BasisSet::ReportConditioning, \c MinOverlapEigenvalue, \c NumericallySingularOverlap) and the solid's weak-direction census.  A
//! solver that never asks (plain Cholesky, Orthonormal) costs nothing, so a plane-wave block is never diagonalised.
//! It holds S as a SHARE (\c ReadOnly), so the basis's cached S and this spectrum's S are the same storage.
template <class T> class OverlapSpectrum
{
public:
    explicit OverlapSpectrum(ReadOnly<hmat_t<T>> S) : itsS(std::move(S)) {}
    OverlapSpectrum(const OverlapSpectrum&) = delete;   // holds a once_flag; the basis hands it out by reference, a share of it by shared_ptr
    OverlapSpectrum& operator=(const OverlapSpectrum&) = delete;

    const hmat_t<T>& S           () const {return itsS.Ref();}
    size_t           size        () const {return itsS.Ref().rows();}
    const rvec_t&    Eigenvalues () const;   //!< ascending
    const mat_t<T>&  Eigenvectors() const;   //!< columns, in the order of \c Eigenvalues, unit norm
private:
    void Build() const;   //!< the one \c blazem::eigen call; reports its bytes under the caller's \c cache scope
    ReadOnly<hmat_t<T>>     itsS;
    mutable std::once_flag  itsOnce;
    mutable rvec_t          itsW;
    mutable mat_t<T>        itsU;
};

} // namespace qchem
