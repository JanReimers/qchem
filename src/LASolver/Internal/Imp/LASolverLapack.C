// File: LASolver/Internal/Imp/LASolverLapack.C  Eigen/SVD/Cholesky solver implementations.
module;
#include <cassert>
module qchem.LASolver.Internal.Lapack;
import std.compat;
import qchem.Blaze;

namespace qchem {

// Gap-detection auto-tolerance (doc/GPWPlan §1 step 2).  Given the ASCENDING overlap eigenvalues w, decide
// how many leading NEAR-NULL modes to drop -- without the user guessing a tolerance:
//   (1) force-drop w<=0 (indefinite from roundoff -- Cholesky would fail, canonical ortho must not sqrt them);
//   (2) in the LOW spectrum (below kLowFrac*max, where an over-complete null CLUSTER lives) find the largest
//       consecutive ratio w[i+1]/w[i]; a ratio > kGapRatio is a CLEAN spectral gap -> cut there;
//   (3) else (a smoothly over-complete basis: no clean gap, a geometric ramp) fall back to the ABSOLUTE
//       singularity floor kEpsFloor -- drop every mode below it.  Absolute, NOT wmax-relative: an
//       over-complete basis can have a huge wmax (measured 8.9e7), which would make a relative floor cut
//       arbitrarily high; and a normal basis with a 1e-9 near-null needs the floor to actually reach it.
// Returns {nDrop, gap ratio, clean?, the tolerance ACTUALLY APPLIED} (for a never-silent, self-explaining WARN).
struct NullGap { size_t nDrop; double gapRatio; bool clean; double tol; };
static NullGap detect_null_gap(const rvec_t& w)
{
    static constexpr double kGapRatio = 30.0;   //!< a >30x consecutive jump in the low spectrum = a clean gap
    static constexpr double kLowFrac  = 1e-3;   //!< only hunt the null/physical gap below max*kLowFrac
    static constexpr double kEpsFloor = 1e-8;   //!< ABSOLUTE singularity floor (no-clean-gap fallback)
    const size_t n = w.size();
    if (n==0) return {0, 1.0, true, 0.0};
    const double wmax = w[n-1];
    size_t k = 0;                                // (1) leading non-positive
    while (k<n && w[k] <= 0.0) ++k;
    size_t cut = k; double bestR = 1.0;          // (2) largest low-spectrum ratio
    for (size_t i=k; i+1<n && w[i] < wmax*kLowFrac; ++i)
    {
        const double r = w[i+1]/w[i];
        if (r > bestR) { bestR = r; cut = i+1; }
    }
    if (bestR > kGapRatio) return {cut, bestR, true, w[cut>0?cut-1:0]};     // clean gap: tol = last dropped eig
    size_t m = k;                                                          // (3) ambiguous -> absolute floor
    while (m<n && w[m] < kEpsFloor) ++m;
    return {m, bestR, m==0, kEpsFloor};
}

//-----------------------------------------------------------------------------
//  Internal helpers — not exported.  Template on V/Vd types so Blaze can use
//  typed (triangular, etc.) matrix BLAS paths for each solver variant.
//-----------------------------------------------------------------------------

template <class T>
static hmat_t<T> make_hermitian(mat_t<T>& A)
{
    if constexpr (std::is_floating_point_v<T>)
        A = 0.5*(A + blazem::trans(A));
    else
        A = 0.5*(A + blazem::ctrans(A));
    return hmat_t<T>(A);
}

template <class T, class Vd_t, class V_t>
static typename LASolver<T>::Ud_t
solve_impl(const hmat_t<T>& H, const Vd_t& Vd, const V_t& V)
{
    mat_t<T> Hp = Vd * H * V;
    hmat_t<T> Hs = make_hermitian<T>(Hp);
    rvec_t d; mat_t<T> U;
    blazem::eigen(Hs, d, U);
    U = V * U;
    return {U, d};
}

template <class T, class V_t>
static typename LASolver<T>::UUd_t
solve_ortho_impl(const hmat_t<T>& Hprime, const V_t& V)
{
    rvec_t d; mat_t<T> Up;
    blazem::eigen(Hprime, d, Up);
    mat_t<T> U = V * Up;
    return {U, Up, d};
}

template <class T, class Vd_t, class V_t>
static hmat_t<T>
transform_impl(const hmat_t<T>& M, const Vd_t& Vd, const V_t& V)
{
    mat_t<T> Mp = Vd * M * V;
    return make_hermitian<T>(Mp);
}

//=============================================================================
//  LASolverEigen
//=============================================================================

template <class T> void LASolverEigen<T>::SetBasisOverlap(const OverlapSpectrum<T>& S)
{
    rvec_t d=S.Eigenvalues(); mat_t<T> U=S.Eigenvectors();   // copies: Truncate and Rescale edit them (the spectrum is built once, Q6)
    Truncate(U, d, itsTruncationTolerance);
    Rescale(U, d);
    itsVd = blazem::ctrans(U);  // U^H: correct for both real and complex
    itsV  = std::move(U);
    itsD  = d;
}

template <class T> typename LASolver<T>::Ud_t
LASolverEigen<T>::Solve(const hmat_t<T>& H) const
{
    return solve_impl<T>(H, itsVd, itsV);
}

template <class T> typename LASolver<T>::UUd_t
LASolverEigen<T>::SolveOrtho(const hmat_t<T>& Hprime) const
{
    return solve_ortho_impl<T>(Hprime, itsV);
}

template <class T> hmat_t<T>
LASolverEigen<T>::Transform(const hmat_t<T>& M) const
{
    return transform_impl<T>(M, itsVd, itsV);
}

template <class T> mat_t<T>
LASolverEigen<T>::BackTransform(const mat_t<T>& Uprime) const
{
    return itsV * Uprime;
}

template <class T> void LASolverEigen<T>::Rescale(mat_t<T>& V, const rvec_t& w)
{
    for (size_t j = 0; j < V.columns(); j++)
        blazem::column(V, j) /= sqrt(w[j]);
}

template <class T> void LASolverEigen<T>::Truncate(mat_t<T>& U, rvec_t& w, double tol)
{
    assert(U.columns() == w.size());
    const size_t n = w.size();
    size_t index = 0;
    bool ambiguous = false; double gapRatio = 0.0, appliedTol = tol;
    if (tol < 0.0)                                  // AUTO tolerance: gap detection (doc/GPWPlan §1 step 2)
    {
        const NullGap g = detect_null_gap(w);
        index = g.nDrop; gapRatio = g.gapRatio; ambiguous = (index>0 && !g.clean); appliedTol = g.tol;
    }
    else                                            // EXPLICIT floor (tol=0 keeps everything -- PSD w>0)
        for (auto v : w) { if (v < tol) index++; else break; }

    if (index == 0) return;
    // NEVER SILENT (doc/GPWPlan §1 step 3): every drop is reported on cerr with the evidence, INCLUDING the
    // tolerance actually applied (a clean gap's boundary eig, or the absolute floor for a smooth over-complete
    // ramp -- e.g. an even-tempered basis, whose overlap is a geometric ramp with no clean spectral gap).
    std::cerr << "[ortho] dropped " << index << " near-null overlap mode(s) of " << n
              << " (min eig=" << w[0] << ", first kept=" << (index<n ? w[index] : 0.0) << "; ";
    if (tol < 0.0 && !ambiguous) std::cerr << "AUTO clean gap: ratio " << gapRatio << " at eig " << appliedTol;
    else if (tol < 0.0)          std::cerr << "AUTO no clean gap (max ratio " << gapRatio
                                           << ") -> dropped below floor " << appliedTol;
    else                         std::cerr << "explicit tol " << tol;
    std::cerr << ")" << std::endl;

    assert(U.rows() == U.columns());
    const size_t nr = U.rows();
    U = blazem::submatrix(U, 0, index, nr, nr-index);
    w = blazem::subvector(w, index, nr-index);
}

//=============================================================================
//  LASolverSVD
//=============================================================================

template <class T> void LASolverSVD<T>::SetBasisOverlap(const OverlapSpectrum<T>& spectrum)
{
    const hmat_t<T>& S=spectrum.S();   // this solver never reads the spectrum, so it is never built here
    rvec_t s; mat_t<T> U, Vt;
    blazem::svd(S, U, s, Vt);
    Truncate(U, s, Vt, itsTruncationTolerance);
    Rescale(U, s, Vt);
    itsV  = std::move(U);
    itsVd = std::move(Vt);
    itsD  = s;
}

template <class T> typename LASolver<T>::Ud_t
LASolverSVD<T>::Solve(const hmat_t<T>& H) const
{
    return solve_impl<T>(H, itsVd, itsV);
}

template <class T> typename LASolver<T>::UUd_t
LASolverSVD<T>::SolveOrtho(const hmat_t<T>& Hprime) const
{
    return solve_ortho_impl<T>(Hprime, itsV);
}

template <class T> hmat_t<T>
LASolverSVD<T>::Transform(const hmat_t<T>& M) const
{
    return transform_impl<T>(M, itsVd, itsV);
}

template <class T> mat_t<T>
LASolverSVD<T>::BackTransform(const mat_t<T>& Uprime) const
{
    return itsV * Uprime;
}

template <class T> void LASolverSVD<T>::Rescale(mat_t<T>& U, const rvec_t& s, mat_t<T>& Vt)
{
    for (size_t j = 0; j < U.columns(); j++)
        blazem::column(U, j) /= sqrt(s[j]);
    for (size_t i = 0; i < Vt.rows(); i++)
        blazem::row(Vt, i) /= sqrt(s[i]);
}

template <class T> void LASolverSVD<T>::Truncate(mat_t<T>& U, rvec_t& s, mat_t<T>& Vt, double tol)
{
    assert(blazem::isSquare(U));
    assert(blazem::isSquare(Vt));
    assert(U.rows()  == s.size());
    assert(Vt.rows() == s.size());
    size_t index = 0;
    for (auto v : s)
        if (v >= tol) index++;
        else          break;
    size_t n = s.size();
    assert(s[index-1] >= tol);
    assert(index == n || s[index] < tol);
    if (n - index > 0)
        std::cout << "LASolverSVD truncating " << n-index << " singular values."
                  << " Min(s)=" << s[n-1] << " tol=" << tol << std::endl;
    if (index < n)
    {
        U  = blazem::submatrix(U,  0, 0, n,     index);
        s  = blazem::subvector(s,  0,    index);
        Vt = blazem::submatrix(Vt, 0, 0, index, n    );
    }
}

//=============================================================================
//  LASolverOrthonormal
//=============================================================================

template <class T> void LASolverOrthonormal<T>::SetBasisOverlap(const OverlapSpectrum<T>& spectrum)
{
    const hmat_t<T>& S=spectrum.S();   // this solver never reads the spectrum, so it is never built here
    // A broken invariant no caller can act on: the family that chose this solver said S = I.
    const size_t n=S.rows();
    double worst=0.0;
    for (size_t i=0;i<n;i++)
        for (size_t j=i;j<n;j++)
            {
                const T sij=S(i,j);
                worst=std::max(worst, std::abs(sij-(i==j ? T(1.0) : T(0.0))));
            }
    if (worst>1e-12)
        throw std::invalid_argument("LASolverOrthonormal: Ortho::Orthonormal on a basis whose overlap is not the identity (max |S-I| = "
                                    +std::to_string(worst)+")");
    itsN=n;
}

// THE PARTIAL EIGENSOLVE (QE's nbnd): an SCF occupies the lowest few bands of a plane-wave block thousands wide, and the
// n-n-1 virtual eigenvectors it would otherwise carry (in U, U', every orbital's two coefficient vectors and heevd's
// n^2 workspace) were ~10 of the ~31 full-size matrices of the β-MnO₂ PW run.
template <class T> void LASolverOrthonormal<T>::Lowest(const hmat_t<T>& H, rvec_t& d, mat_t<T>& U) const
{
    const size_t n=H.rows();
    if (itsNumBands==0 || itsNumBands>=n) { blazem::eigen(H, d, U); return; }
    // ⚠ THE RAW LAPACK-LEVEL WRAPPER, not blaze's (A,w,Z,...) heevx/syevx: that overload passes jobz='N' to LAPACK
    // (submodules/blaze heevx.h/syevx.h, both call sites) and returns Z UNTOUCHED -- correct eigenvalues, zero
    // eigenvectors (UTLASolver LASolverOrthonormal.PartialSolveIsTheLowestEigenpairsOfTheFullOne caught it).
    using blas_int_t = int;
    mat_t<T> A(H);                      // destroyed by LAPACK; column-major, lda = spacing
    const blas_int_t N=blas_int_t(n), lda=blas_int_t(A.spacing()), il=0, iu=blas_int_t(itsNumBands)-1;   // 0-based: the wrapper adds 1
    d.resize(n); U.resize(n, itsNumBands);
    const blas_int_t ldz=blas_int_t(U.spacing());
    blas_int_t m=0, info=0;
    std::vector<blas_int_t> iwork(5*n), ifail(n);
    if constexpr (std::is_floating_point_v<T>)
    {
        double q=0; blas_int_t lwork=-1;   // workspace query
        blazem::syevx('V','I','L',N,A.data(),lda,0.0,0.0,il,iu,0.0,&m,d.data(),U.data(),ldz,&q,lwork,iwork.data(),ifail.data(),&info);
        lwork=std::max<blas_int_t>(blas_int_t(q), 8*N);
        std::vector<double> work(lwork);
        blazem::syevx('V','I','L',N,A.data(),lda,0.0,0.0,il,iu,0.0,&m,d.data(),U.data(),ldz,work.data(),lwork,iwork.data(),ifail.data(),&info);
    }
    else
    {
        T q=0; blas_int_t lwork=-1;
        std::vector<double> rwork(7*n);
        blazem::heevx('V','I','L',N,A.data(),lda,0.0,0.0,il,iu,0.0,&m,d.data(),U.data(),ldz,&q,lwork,rwork.data(),iwork.data(),ifail.data(),&info);
        lwork=std::max<blas_int_t>(blas_int_t(std::real(q)), 2*N);
        std::vector<T> work(lwork);
        blazem::heevx('V','I','L',N,A.data(),lda,0.0,0.0,il,iu,0.0,&m,d.data(),U.data(),ldz,work.data(),lwork,rwork.data(),iwork.data(),ifail.data(),&info);
    }
    if (info!=0 || size_t(m)!=itsNumBands)
        throw std::runtime_error("LASolverOrthonormal: partial eigensolve failed (info="+std::to_string(info)+", found "
                                 +std::to_string(m)+" of "+std::to_string(itsNumBands)+" eigenpairs)");
    d.resize(itsNumBands, true);
}

template <class T> typename LASolver<T>::Ud_t
LASolverOrthonormal<T>::Solve(const hmat_t<T>& H) const
{
    rvec_t d; mat_t<T> U;
    Lowest(H, d, U);
    return {U, d};
}

template <class T> typename LASolver<T>::UUd_t
LASolverOrthonormal<T>::SolveOrtho(const hmat_t<T>& Hprime) const
{
    rvec_t d; mat_t<T> Up;
    Lowest(Hprime, d, Up);
    return {Up, Up, d};
}

//=============================================================================
//  LASolverCholesky
//=============================================================================

template <class T> void LASolverCholesky<T>::SetBasisOverlap(const OverlapSpectrum<T>& spectrum)
{
    const hmat_t<T>& S=spectrum.S();   // this solver never reads the spectrum, so it is never built here
    mat_t<T> Sm(S);
    blazem::potrf(Sm, 'U');
    // Cholesky diagonal is always real; extract accordingly.
    if constexpr (std::is_floating_point_v<T>) itsD = blazem::diagonal(Sm);
    else                                       itsD = blazem::real(blazem::diagonal(Sm));
    blazem::trtri(Sm, 'U', 'N');
    // zero out lower triangle (trtri leaves it undefined)
    size_t N = Sm.rows();
    for (size_t i = 0; i < N; i++)
        for (size_t j = i+1; j < N; j++)
            Sm(j,i) = T(0);
    itsV  = umat_t(Sm);
    itsVd = lmat_t(blazem::ctrans(Sm));  // (U^{-1})^H for complex, same as trans for real
}

template <class T> typename LASolver<T>::Ud_t
LASolverCholesky<T>::Solve(const hmat_t<T>& H) const
{
    return solve_impl<T>(H, itsVd, itsV);
}

template <class T> typename LASolver<T>::UUd_t
LASolverCholesky<T>::SolveOrtho(const hmat_t<T>& Hprime) const
{
    return solve_ortho_impl<T>(Hprime, itsV);
}

template <class T> hmat_t<T>
LASolverCholesky<T>::Transform(const hmat_t<T>& M) const
{
    return transform_impl<T>(M, itsVd, itsV);
}

template <class T> mat_t<T>
LASolverCholesky<T>::BackTransform(const mat_t<T>& Uprime) const
{
    return itsV * Uprime;
}

//=============================================================================
//  LASolverCholeskyPivoted -- rank-revealing pivoted Cholesky: SELECT m independent AOs, DROP the redundant k.
//=============================================================================

// Right-looking outer-product form on the full Hermitian matrix (n is a basis block, ~10^2: O(n^3/3), one-time).  Step k: the
// residual diagonal of the trailing block, the tie band around its largest, the lowest original index in the band swapped to k,
// row k of U formed, the trailing block downdated.
template <class T> size_t PivotedCholeskyTieStable(mat_t<T>& A, std::vector<size_t>& piv, double tol)
{
    const size_t n=A.rows();
    assert(A.columns()==n);
    piv.resize(n);
    for (size_t j=0;j<n;++j) piv[j]=j;
    double maxDiag=0.0;
    for (size_t j=0;j<n;++j) maxDiag=std::max(maxDiag, std::real(A(j,j)));
    const double eps=std::numeric_limits<double>::epsilon();
    const double stop=(tol<0.0) ? n*eps*maxDiag : tol;
    const double tieBand=kTieRoundoff*n*eps*maxDiag;
    size_t k=0;
    for (;k<n;++k)
    {
        double dmax=-std::numeric_limits<double>::infinity();
        for (size_t j=k;j<n;++j) dmax=std::max(dmax, std::real(A(j,j)));
        if (!(dmax>stop) || dmax<=0.0) break;             // rank revealed (or a non-PSD residual: stop, as pstrf does)
        size_t p=n;                                       // the tie: the LOWEST original index within the band wins
        for (size_t j=k;j<n;++j)
            if (std::real(A(j,j))>=dmax-tieBand && (p==n || piv[j]<piv[p])) p=j;
        if (p!=k)                                         // symmetric swap of rows and columns k, p (U rows above k swap columns)
        {
            for (size_t c=0;c<n;++c) std::swap(A(k,c), A(p,c));
            for (size_t r=0;r<n;++r) std::swap(A(r,k), A(r,p));
            std::swap(piv[k], piv[p]);
        }
        const double ukk=std::sqrt(std::real(A(k,k)));
        A(k,k)=T(ukk);
        for (size_t j=k+1;j<n;++j) A(k,j)/=ukk;
        for (size_t i=k+1;i<n;++i)                        // trailing downdate, kept FULL Hermitian (the swaps need both halves)
        {
            const T uki=A(k,i);
            if constexpr (std::is_floating_point_v<T>) for (size_t j=k+1;j<n;++j) A(i,j)-=uki*A(k,j);
            else                                       for (size_t j=k+1;j<n;++j) A(i,j)-=std::conj(uki)*A(k,j);
        }
    }
    return k;
}
template size_t PivotedCholeskyTieStable<double>(mat_t<double>&, std::vector<size_t>&, double);
template size_t PivotedCholeskyTieStable<dcmplx>(mat_t<dcmplx>&, std::vector<size_t>&, double);

template <class T> void LASolverCholeskyPivoted<T>::SetBasisOverlap(const OverlapSpectrum<T>& spectrum)
{
    const hmat_t<T>& S=spectrum.S();
    const size_t n = S.rows();
    mat_t<T> Sm(S);                                       // plain copy: the factor is written in place
    std::vector<size_t> piv(n);
    double tol = itsTruncationTolerance;
    if (tol < 0.0)                                        // AUTO: pivot floor at the MIDDLE of the eigenvalue gap
    {
        // Eigen-analyse S (cheap: one-time, small n×n) and put the pivot cut at the geometric MIDDLE of the
        // near-null/physical spectral gap the detector finds (user 2026-07-25) -- so the tol adapts to the
        // system's own spectrum instead of a fixed floor.  A pivot is a residual self-overlap ~ eigenvalue
        // scale, so the gap-middle cleanly separates the redundant cluster from the physical modes.
        const rvec_t& w=spectrum.Eigenvalues();          // ascending; built once, on the first ask (Q6)
        const NullGap g = detect_null_gap(w);
        if (g.nDrop == 0) tol = 0.0;                     // nothing near-null -> keep all (pstrf full rank)
        else
        {
            const double lo = w[g.nDrop-1];              // last near-null eigenvalue (may be <=0 from roundoff)
            const double hi = w[g.nDrop];                // first physical eigenvalue
            tol = (lo > 0.0) ? std::sqrt(lo*hi) : hi*1e-3;   // geometric middle of the gap (or a decade below hi)
        }
    }
    // Pivoted Cholesky: P^T S P = U^H U, greedy largest-residual pivoting with a DETERMINISTIC tie rule (roundoff-equal
    // residuals: the lowest AO index is kept first); rank m = where the residual pivot falls below tol.  piv[k] = the ORIGINAL
    // AO index now at permuted position k.
    const size_t m = PivotedCholeskyTieStable(Sm, piv, tol);
    assert(m>0 && m<=n);
    // U_1 = leading m×m factor of the m kept (permuted) functions.  Orthonormalise: V_1 = U_1^{-1} (V_1^H S_11 V_1 = I).
    mat_t<T> V1 = blazem::submatrix(Sm, 0, 0, m, m);
    for (size_t i=0;i<m;++i) for (size_t j=i+1;j<m;++j) V1(j,i)=T(0);   // the factor's strict-lower is undefined
    if constexpr (std::is_floating_point_v<T>) itsD = blazem::diagonal(V1);   // the kept pivots' Cholesky diagonal
    else                                       itsD = blazem::real(blazem::diagonal(V1));
    blazem::trtri(V1, 'U', 'N');
    for (size_t i=0;i<m;++i) for (size_t j=i+1;j<m;++j) V1(j,i)=T(0);   // trtri leaves the strict-lower undefined
    // SCATTER V_1 into the SPARSE n×m V: kept AO row piv[k]-1 gets V_1 row k; DROPPED AO rows stay identically 0
    // -> D=V·D'·V^H is exactly zero on the dropped functions, so the collocation's D-aware screen skips them.
    mat_t<T> V(n, m, T(0));
    for (size_t k=0;k<m;++k) blazem::row(V, piv[k]) = blazem::row(V1, k);
    itsV  = std::move(V);
    itsVd = blazem::ctrans(itsV);
    // NEVER SILENT (doc/GPWPlan §1): the drops are NAMED raw AO functions, not an abstract null-space
    // vector.  And NEVER AMBIGUOUS (2026-08-14, the MnO run-55B lesson): zero drops used to print
    // NOTHING, indistinguishable from the filter not being wired -- 55B ran the complete near-dependent
    // span while its silence was read as "rank-filtered".  One line ALWAYS: the tolerance in effect,
    // the kept rank, and the smallest KEPT residual pivot (the self-overlap left after projecting out
    // the functions kept before it -- pivots above tol survive), so how close the basis sits to the
    // cut is visible even when nothing is dropped.
    double dmin = itsD[0];
    for (double v : itsD) dmin = std::min(dmin, v);
    std::cerr << "[ortho] CholeskyPivoted: tol=" << tol << (itsTruncationTolerance<0.0 ? " (auto)" : "")
              << "  kept " << m << " of " << n << " AO function(s); min kept residual pivot "
              << dmin*dmin;
    if (m < n)
    {
        std::cerr << "; dropped AO index";
        for (size_t k=m;k<n;++k) std::cerr << " " << (size_t)piv[k];
        std::cerr << " -- near-linearly-dependent, ~reproducible by the kept set";
    }
    std::cerr << std::endl;
}

template <class T> typename LASolver<T>::Ud_t
LASolverCholeskyPivoted<T>::Solve(const hmat_t<T>& H) const { return solve_impl<T>(H, itsVd, itsV); }

template <class T> typename LASolver<T>::UUd_t
LASolverCholeskyPivoted<T>::SolveOrtho(const hmat_t<T>& Hprime) const { return solve_ortho_impl<T>(Hprime, itsV); }

template <class T> hmat_t<T>
LASolverCholeskyPivoted<T>::Transform(const hmat_t<T>& M) const { return transform_impl<T>(M, itsVd, itsV); }

template <class T> mat_t<T>
LASolverCholeskyPivoted<T>::BackTransform(const mat_t<T>& Uprime) const { return itsV * Uprime; }

//=============================================================================
//  LASolverAuto -- eigen-analyse S, then pick Cholesky (well-conditioned) or Eigen(auto tol) (near-null).
//=============================================================================

template <class T> void LASolverAuto<T>::SetBasisOverlap(const OverlapSpectrum<T>& S)
{
    const rvec_t& w=S.Eigenvalues();               // ascending -- the "eigen analysis", built once and shared with the Eigen fallback (Q6)
    const NullGap g = detect_null_gap(w);          // 0 droppable modes <=> S is safe for Cholesky
    if (g.nDrop == 0)
        itsImpl = std::make_unique<LASolverCholesky<T>>();
    else
    {
        std::cerr << "[ortho] Auto: overlap has " << g.nDrop << " near-null mode(s) (min eig=" << w[0]
                  << ") -> canonical Eigen orthogonalisation instead of Cholesky." << std::endl;
        itsImpl = std::make_unique<LASolverEigen<T>>(-1.0);   // <0 = AUTO gap-detection tol (re-WARNs the drop)
    }
    itsImpl->SetBasisOverlap(S);
}

//=============================================================================
//  Explicit instantiations
//=============================================================================

template class LASolverEigen  <double>;
template class LASolverSVD    <double>;
template class LASolverCholesky<double>;
template class LASolverCholeskyPivoted<double>;
template class LASolverAuto    <double>;
template class LASolverOrthonormal<double>;
template class LASolverEigen  <dcmplx>;
template class LASolverSVD    <dcmplx>;
template class LASolverCholesky<dcmplx>;
template class LASolverCholeskyPivoted<dcmplx>;
template class LASolverAuto    <dcmplx>;
template class LASolverOrthonormal<dcmplx>;

} // namespace qchem