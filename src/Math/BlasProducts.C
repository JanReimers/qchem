// File: src/Math/BlasProducts.C  Matrix products that always call BLAS.
//
// WHY THIS EXISTS (lane A 2026-12-17, OpenWork §4 "A Becke-route GGA SCF iteration runs ~2/3 serial").  Blaze chooses its product kernel
// by the size of the RESULT alone: C = A^T B goes to BLAS only when C.rows()*C.columns() >= BLAZE_DMATDMATMULT_THRESHOLD (4900, a 70 x 70
// result), whatever the length of the reduction.  H = Phi^dag diag(wv) Phi has a SMALL result (58 x 58 for LiCoO2 DZVP) and a HUGE reduction
// (~340k points): measured on 340362 x 64 real, one thread, 0.60-0.80 s against cblas_dgemm's 0.090 s.  SlabProduct: lane S 2026-12-19,
// GradForward's full npts x n zero-filled product was a serial memset on the main thread (OpenWork §4 G9).

//! \brief qchem.BlasProducts: matrix products that always call BLAS, for the one shape where Blaze chooses badly.
//! \ingroup qcMath
//!
//! \par What Blaze does
//! For `C = A*B` Blaze sees the whole expression and picks the code that computes it.  It has a loop of its own, written for small matrices, and for large
//! ones it calls the \c gemm function of the BLAS library, which works through memory in blocks that fit the processor's caches.  Blaze decides which
//! by looking at the size of the *result* only: below 4900 elements (70 x 70) it uses its own loop.
//!
//! \par Where that is wrong
//! A sum over a mesh of points, \f$H=\Phi^\dagger W\Phi\f$ or \f$H_{ij}=\sum_g(\Phi^\dagger)_{ig}\,w_g\,\Phi_{gj}\f$, has a small result, one row for each of perhaps 60 basis
//! functions, but the sum behind each element runs over hundreds of thousands of points.  Blaze sees a small result and uses the small loop.  For 340000 points and 64
//! functions that takes 0.6 to 0.8 seconds; \c gemm takes 0.09.
//!
//! \par So
//! Use these two functions when the result is small and the sum is long.  Everywhere else write `A*B`.
//!
//! | function | what it computes | |
//! |---|---|---|
//! | `AddAdjointProduct(C, A, B, lo, hi)` | \f$C \mathrel{+}= A^\dagger B\f$ over some of the rows: \f$\displaystyle C_{ij}\mathrel{+}=\sum_{g=lo}^{hi-1}(A^\dagger)_{ig}\,B_{gj}\f$ | a matrix element, from the values at the points |
//! | `SlabProduct(C, A, B, lo, hi)` | some rows of \f$C=AB\f$: \f$\displaystyle C_{gj}=\sum_iA_{lo+g,\,i}\,B_{ij}\f$ for \f$0\le g<hi-lo\f$ | the values at the points, from coefficients |
//!
//! \par Threads
//! Each call computes on the calling thread.  To use more threads, cut the points into fixed row ranges, give each its own result, and add the results in order: the
//! answer then does not depend on the number of threads.  That is what the \a lo and \a hi arguments are for: they select rows \f$lo\le g<hi\f$ without copying them.
//!
//! \anchor BlasProducts_usage
//! \par Usage
//! \include Math/examples/BlasProducts.C
export module qchem.BlasProducts;
import std.compat;
export import qchem.Types;   // mat_t, dcmplx

//! \brief Matrix products that always call BLAS: see \ref BlasProducts_usage "qchem.BlasProducts" for when to use them.
export namespace qchem::blasm
{
//! \brief Adds \f$A^\dagger B\f$ to \a C, over the rows \f$lo\le g<hi\f$ of \a A and \a B.
//!
//! \f[ C_{ij} \mathrel{+}= \sum_{g=lo}^{hi-1} (A^\dagger)_{ig}\,B_{gj}, \qquad (A^\dagger)_{ig}=A_{gi}^* \f]
//! \a A and \a B have the same number of rows; \a C has one row for each column of \a A and one column for each column of \a B.  Throws
//! \c std::invalid_argument when a shape does not fit.
void AddAdjointProduct(mat_t<double>& C, const mat_t<double>& A, const mat_t<double>& B, size_t lo, size_t hi);
void AddAdjointProduct(mat_t<dcmplx>& C, const mat_t<dcmplx>& A, const mat_t<dcmplx>& B, size_t lo, size_t hi);   //!< The same, for complex matrices.
//! \brief The rows \f$lo\le g<hi\f$ of \f$AB\f$, in a matrix of their own.
//!
//! \f[ C_{gj} = \sum_i A_{lo+g,\,i}\,B_{ij}, \qquad g=0\dots hi-lo-1 \f]
//! \a C is resized to \f$(hi-lo)\f$ rows and its old contents are lost.  For a caller that uses one range of points at a time and never needs the whole
//! product in memory.  Throws \c std::invalid_argument when a shape does not fit.
void SlabProduct(mat_t<double>& C, const mat_t<double>& A, const mat_t<double>& B, size_t lo, size_t hi);
void SlabProduct(mat_t<dcmplx>& C, const mat_t<dcmplx>& A, const mat_t<dcmplx>& B, size_t lo, size_t hi);   //!< The same, for complex matrices.
} //namespace
