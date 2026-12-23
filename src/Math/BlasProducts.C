// File: src/Math/BlasProducts.C  Explicit BLAS products for the shapes Blaze will not hand to BLAS.
//! \file Math/BlasProducts.C
//! \brief Explicit BLAS products for the shapes Blaze will not hand to BLAS.
//! \ingroup qcMath
//
// WHY THIS EXISTS (lane A 2026-12-17, OpenWork §4 "A Becke-route GGA SCF iteration runs ~2/3 serial").  Blaze chooses its product kernel
// by the size of the RESULT alone: C = A^T B goes to BLAS only when C.rows()*C.columns() >= BLAZE_DMATDMATMULT_THRESHOLD (4900, a 70 x 70
// result), whatever the length of the reduction.  The XC-mesh quadrature H = Phi^dag diag(wv) Phi has a SMALL result (n x n, n = the
// block's functions, 58 for LiCoO2 DZVP) and a HUGE reduction (the mesh, ~340k points), so below n = 70 Blaze ran its own default kernel:
// measured on 340362 x 64 real, one thread, 0.60-0.80 s against cblas_dgemm's 0.090 s.  So the call sites that reduce over a mesh say
// "BLAS" explicitly here instead of trusting the expression's dispatch.
//
// Serial by contract: one BLAS call on the calling thread, at whatever count the BLAS pool is pinned to (qchem.Parallel, 1 by default).
// The caller supplies the parallelism over a FIXED partition of the rows, so its result does not depend on the thread count.
export module qchem.BlasProducts;
import std.compat;
export import qchem.Types;   // mat_t, dcmplx

export namespace qchem::blasm
{
//! \brief C += A(lo:hi, :)^dag B(lo:hi, :): the adjoint product of a row slab of two tall column-major matrices with the same rows, through
//! BLAS (dgemm / zgemm with A conjugate-transposed) whatever the sizes.  C is A.columns() x B.columns(); nothing is copied, the slab is a
//! pointer offset into A and B.  Throws on a shape mismatch (a caller bug that would otherwise read past the matrices).
void AddAdjointProduct(mat_t<double>& C, const mat_t<double>& A, const mat_t<double>& B, size_t lo, size_t hi);
void AddAdjointProduct(mat_t<dcmplx>& C, const mat_t<dcmplx>& A, const mat_t<dcmplx>& B, size_t lo, size_t hi);
//! \brief C += A(lo:hi, :) B: a row slab of a tall matrix times a small one, written into the SAME rows of C (C.rows() == A.rows()), through BLAS.
void AddSlabProduct(mat_t<double>& C, const mat_t<double>& A, const mat_t<double>& B, size_t lo, size_t hi);
void AddSlabProduct(mat_t<dcmplx>& C, const mat_t<dcmplx>& A, const mat_t<dcmplx>& B, size_t lo, size_t hi);
//! \brief C = A(lo:hi, :) B into a SLAB-SIZED C (resized to (hi-lo) x B.columns(), its old contents ignored: BLAS beta = 0, so nothing
//! is zero-filled first).  For a caller that consumes each row batch at once and never needs the tall product whole (lane S 2026-12-19:
//! GradForward's full npts x n zero-filled product was a serial memset on the main thread, OpenWork §4 G9).
void SlabProduct(mat_t<double>& C, const mat_t<double>& A, const mat_t<double>& B, size_t lo, size_t hi);
void SlabProduct(mat_t<dcmplx>& C, const mat_t<dcmplx>& A, const mat_t<dcmplx>& B, size_t lo, size_t hi);
} //namespace
