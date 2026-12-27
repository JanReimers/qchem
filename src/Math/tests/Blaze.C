// File: src/Math/tests/Blaze.C  Tests for blazem helpers.
#include "gtest/gtest.h"
import qchem.Blaze;
using namespace qchem;


// VecBuilder: doubling growth + take() shrinks to the logical length, values preserved in order.
TEST(VecBuilder, DoublingAndTake)
{
    blazem::VecBuilder<double> b(2);              // tiny reserve forces several growths
    for (int i = 0; i < 10; ++i) push_back(b, double(i) * 0.5);   // free fn (ADL)
    EXPECT_EQ(b.size(), 10u);

    rvec_t v = b.take();
    ASSERT_EQ(v.size(), 10u);                     // shrunk to logical length, not capacity
    for (int i = 0; i < 10; ++i) EXPECT_DOUBLE_EQ(v[i], double(i) * 0.5);
}

TEST(VecBuilder, Empty)
{
    blazem::VecBuilder<double> b;
    rvec_t v = b.take();
    EXPECT_EQ(v.size(), 0u);
}

// D-BLAZE-PERCENT (user 2026-12-03): no `%` reaches an importer.  Blaze's `%` is the Schur product on two matrices and the CROSS product
// on two vectors, so `%` is not re-exported at all and the element-wise product is spelled Schur(A, B).  These are COMPILE-TIME probes: a
// requires-expression in a template is false, not an error, when the expression does not compile, so a regression fails this build.
namespace
{
template <class A, class B> constexpr bool HasPercent = requires(const A& a, const B& b) { a % b; };
template <class A, class B> constexpr bool HasSchur   = requires(const A& a, const B& b) { Schur(a, b); };
}
static_assert(!HasPercent<rvec_t, rvec_t>,   "rvec_t % rvec_t would be Blaze's CROSS product: it must not compile (use cross / Cross)");
static_assert(!HasPercent<rvec3_t, rvec3_t>, "Vector3D has no % (D-VEC3-PERCENT): Cross(a, b)");
static_assert(!HasPercent<rmat_t, rmat_t>,   "matrix % is spelled Schur(A, B) (user ruling 2026-12-03)");
static_assert(!HasPercent<rsmat_t, rmat_t>,  "matrix % is spelled Schur(A, B) (user ruling 2026-12-03)");
static_assert(HasSchur<rmat_t, rmat_t> && HasSchur<rsmat_t, rmat_t> && HasSchur<mat_t<dcmplx>, chmat_t>, "Schur takes any two Blaze matrices");
static_assert(!HasSchur<rvec_t, rvec_t>,     "Schur is matrices only");

TEST(Schur, IsTheElementWiseProduct)
{
    rmat_t A{{1.0, 2.0}, {3.0, 4.0}}, B{{5.0, -1.0}, {0.5, 2.0}};
    const rmat_t C=Schur(A, B);
    for (size_t i=0;i<2;i++) for (size_t j=0;j<2;j++) EXPECT_DOUBLE_EQ(C(i,j), A(i,j)*B(i,j));
    EXPECT_DOUBLE_EQ(blazem::sum(Schur(A, blazem::trans(B))), 1.0*5.0+2.0*0.5+3.0*(-1.0)+4.0*2.0);   // Tr(A B), the callers' use
}

// qcMath review M7: NarrowExact checks the imaginary part is EXACTLY zero and throws (was an assert: dead in Release, where a
// non-zero imaginary part was dropped silently).
TEST(Blaze, NarrowExactKeepsAnExactlyRealMatrixAndRefusesAnyImaginaryPart)
{
    hmat_t<dcmplx> m(2);
    m(0,0)=dcmplx(1.0); m(0,1)=dcmplx(2.0); m(1,1)=dcmplx(3.0);
    const hmat_t<double> r=blazem::NarrowExact<double>(m);
    EXPECT_EQ(r(0,1), 2.0);
    EXPECT_EQ(r(1,1), 3.0);
    m(0,1)=dcmplx(2.0, 1e-300);
    EXPECT_THROW(blazem::NarrowExact<double>(m), std::logic_error);
}

// blaze::conj of ONE complex number was the identity in Blaze until our pin c90b4a299, which silently dropped the conjugate of a matrix
// element.  A later pin could bring that back, so the number is pinned here.
TEST(Blaze, ConjConjugatesANumberAnElementAndAMatrix)
{
    const dcmplx z(1.5, -2.0);
    EXPECT_EQ(blazem::conj(z), dcmplx(1.5, 2.0));
    EXPECT_EQ(blazem::conj(-3.0), -3.0);
    const mat_t<dcmplx> M{{z, dcmplx(0.0, 1.0)}};
    EXPECT_EQ(blazem::conj(M(0,1)), dcmplx(0.0, -1.0));
    const mat_t<dcmplx> C=blazem::conj(M);
    EXPECT_EQ(C(0,0), dcmplx(1.5, 2.0));
}
TEST(Blaze, ASymmetricOrHermitianMatrixIsBuiltFilledWithZeros)   // hmat_t<T>(n) leaves the elements unset
{
    const hmat_t<double> S(5, 0.0); const hmat_t<dcmplx> H(5, 0.0);
    for (size_t i=0;i<5;i++) for (size_t j=0;j<5;j++) { EXPECT_EQ(S(i,j), 0.0); EXPECT_EQ(dcmplx(H(i,j)), dcmplx(0.0)); }
}
