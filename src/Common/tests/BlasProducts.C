// File: src/Common/tests/BlasProducts.C  qchem.BlasProducts (qcMath): the explicit BLAS products against the plain Blaze product.
#include "gtest/gtest.h"
import qchem.BlasProducts;
import qchem.Blaze;
import std.compat;
using namespace qchem;

namespace
{
// The gate is the product's own roundoff bound, |dC_ij| <= K eps (|A|^T |B|)_ij with K the reduction length (Higham's gamma_K, first
// order): two summation orders of the same dot product differ by at most twice it.  Derived from the sum, not chosen by eye.
template <class U> void ExpectWithinRoundoff(const mat_t<U>& got, const mat_t<U>& ref, const mat_t<double>& absBound, size_t K, const char* what)
{
    ASSERT_EQ(got.rows(), ref.rows()); ASSERT_EQ(got.columns(), ref.columns());
    const double eps=std::numeric_limits<double>::epsilon();
    for (size_t i=0; i<got.rows(); i++)
        for (size_t j=0; j<got.columns(); j++)
            EXPECT_LE(std::abs(got(i,j)-ref(i,j)), 2.0*double(K)*eps*absBound(i,j)) << what << " (" << i << "," << j << ")";
}
template <class U> mat_t<U> Filled(size_t r, size_t c, double seed)
{
    mat_t<U> m(r, c);
    for (size_t i=0; i<r; i++)
        for (size_t j=0; j<c; j++)
        {
            const double x=std::sin(seed+0.37*double(i)+1.13*double(j)), y=std::cos(seed*0.7+0.11*double(i)-0.5*double(j));
            if constexpr (std::is_same_v<U,dcmplx>) m(i,j)=dcmplx(x, y); else m(i,j)=x;
        }
    return m;
}
template <class U> mat_t<double> Abs(const mat_t<U>& m)
{
    mat_t<double> a(m.rows(), m.columns());
    for (size_t i=0; i<m.rows(); i++) for (size_t j=0; j<m.columns(); j++) a(i,j)=std::abs(m(i,j));
    return a;
}

template <class U> void CheckAdjoint()
{
    const size_t npts=5003, n=7, m=5, lo=123, hi=4321;   // a slab inside the rows, small result (Blaze's own kernel), long reduction
    const mat_t<U> A=Filled<U>(npts, n, 0.3), B=Filled<U>(npts, m, 1.9);
    const mat_t<U> C0=Filled<U>(n, m, 4.1);              // += : the product lands on what C held
    mat_t<U> C=C0;
    blasm::AddAdjointProduct(C, A, B, lo, hi);
    const mat_t<U> As=blazem::submatrix(A, lo, 0, hi-lo, n), Bs=blazem::submatrix(B, lo, 0, hi-lo, m);
    const mat_t<U> ref=C0+mat_t<U>(blazem::trans(blazem::conj(As))*Bs);
    const mat_t<double> bound=Abs(C0)+mat_t<double>(blazem::trans(Abs(As))*Abs(Bs));
    ExpectWithinRoundoff(C, ref, bound, hi-lo+1, "AddAdjointProduct");
    mat_t<U> D=C0;
    blasm::AddAdjointProduct(D, A, B, lo, lo);           // an empty slab adds nothing
    EXPECT_EQ(D, C0);
}

template <class U> void CheckSlab()
{
    const size_t npts=3001, n=9, m=6, lo=1000, hi=2049;
    const mat_t<U> A=Filled<U>(npts, n, 0.8), B=Filled<U>(n, m, 2.2);
    const mat_t<U> C0=Filled<U>(npts, m, 3.3);
    mat_t<U> C=C0;
    blasm::AddSlabProduct(C, A, B, lo, hi);
    mat_t<U> ref=C0;
    blazem::submatrix(ref, lo, 0, hi-lo, m)+=blazem::submatrix(A, lo, 0, hi-lo, n)*B;   // only the slab's rows change
    const mat_t<double> bound=Abs(C0)+mat_t<double>(Abs(A)*Abs(B));
    ExpectWithinRoundoff(C, ref, bound, n+1, "AddSlabProduct");
    for (size_t i=0; i<npts; i++)
        if (i<lo || i>=hi) for (size_t j=0; j<m; j++) EXPECT_EQ(C(i,j), C0(i,j)) << "a row outside the slab changed: " << i;
}
} //namespace

TEST(BlasProducts, AdjointProductOfARowSlabMatchesThePlainProductReal)    {CheckAdjoint<double>();}
TEST(BlasProducts, AdjointProductOfARowSlabMatchesThePlainProductComplex) {CheckAdjoint<dcmplx>();}
TEST(BlasProducts, SlabProductWritesOnlyItsRowsReal)                      {CheckSlab<double>();}
TEST(BlasProducts, SlabProductWritesOnlyItsRowsComplex)                   {CheckSlab<dcmplx>();}
TEST(BlasProducts, AShapeMismatchThrows)
{
    mat_t<double> C(3, 2), A(10, 3), B(9, 2);
    EXPECT_THROW(blasm::AddAdjointProduct(C, A, B, 0, 5), std::invalid_argument) << "A and B differ in rows";
    mat_t<double> B2(10, 2);
    EXPECT_THROW(blasm::AddAdjointProduct(C, A, B2, 4, 11), std::invalid_argument) << "the slab runs past the rows";
    mat_t<double> S(10, 2), Bs(4, 2);
    EXPECT_THROW(blasm::AddSlabProduct(S, A, Bs, 0, 5), std::invalid_argument) << "A's columns are not B's rows";
}
