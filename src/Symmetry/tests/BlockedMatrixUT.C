// File: BlockedMatrixUT.C  tBlockedMatrix<T> / BlockedMatrix (V-BLOCKED-MATRIX step A, shape ruled 2026-12-12): a block is found
// by its irrep, never its position; blocks are ReadOnly shares no operation writes; whole-run questions match the per-block sums.
#include "gtest/gtest.h"
import qchem.Symmetry.BlockedMatrix;
import qchem.Symmetry.Factory;
import qchem.Blaze;
import std.compat;
using namespace qchem;

namespace
{
// A Hermitian n x n block whose every element says which block and element it is: (i,j) -> tag + i + 10 j (mirrored; a complex
// block has an imaginary part on the off-diagonal, so a mix-up of A_ij and A_ji shows).
hmat_t<double> Block(size_t n, double tag)
{
    hmat_t<double> h(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) h(i,j)=tag+double(i)+10.0*double(j);
    return h;
}
hmat_t<dcmplx> CBlock(size_t n, double tag)
{
    hmat_t<dcmplx> h(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) h(i,j)=dcmplx(tag+double(i)+10.0*double(j), i==j ? 0.0 : 0.5+double(i)-double(j));
    return h;
}
template <class H> double DenseTr(const H& a, const H& b)   // H = hmat_t<T> (an alias the compiler cannot deduce T through)
{
    using T=typename H::ElementType;
    const mat_t<T> A(a), B(b);
    const mat_t<T> AB=A*B;
    T t=T(0);
    for (size_t i=0;i<AB.rows();i++) t+=AB(i,i);
    return std::real(t);
}
const Irrep s_up(Spin::Up,   Symmetry::YFactory(0));
const Irrep s_dn(Spin::Down, Symmetry::YFactory(0));
const Irrep p_up(Spin::Up,   Symmetry::YFactory(1));
const Irrep d_up(Spin::Up,   Symmetry::YFactory(2));
}

// THE DEFECT THE CLASS REMOVES: two SAME-SIZE blocks inserted in either order come back by irrep, each its own.  A position-indexed
// list (the old molecule carry) handed block 0 to whichever irrep came first.
TEST(BlockedMatrix, SameSizeBlocksAreFoundByIrrepInEitherInsertionOrder)
{
    tBlockedMatrix<double> a, b;
    a.Insert(s_up, Block(3, 100.0)); a.Insert(p_up, Block(3, 200.0));
    b.Insert(p_up, Block(3, 200.0)); b.Insert(s_up, Block(3, 100.0));
    for (const auto* m : {&a, &b})
    {
        EXPECT_EQ((*m)[s_up](0,0), 100.0);
        EXPECT_EQ((*m)[p_up](0,0), 200.0);
        EXPECT_EQ((*m)[p_up](1,2), 200.0+1.0+20.0);
        EXPECT_EQ((*m)[p_up](2,1), 200.0+1.0+20.0);   // Hermitian: the mirrored element
    }
    EXPECT_TRUE(a.SameShape(b));
    EXPECT_EQ(a.Irreps().size(), 2u);
}

TEST(BlockedMatrix, SpinIsInTheKey)
{
    tBlockedMatrix<double> m;
    m.Insert(s_up, Block(2, 1.0));
    m.Insert(s_dn, Block(2, 2.0));   // the same spatial irrep, the other spin: a different block
    EXPECT_EQ(m.size(), 2u);
    EXPECT_EQ(m[s_up](0,0), 1.0);
    EXPECT_EQ(m[s_dn](0,0), 2.0);
}

TEST(BlockedMatrix, MissingAndRepeatedIrrepsThrow)
{
    tBlockedMatrix<double> m;
    m.Insert(s_up, Block(2, 1.0));
    EXPECT_THROW(m[p_up], std::logic_error);                    // no default insert
    EXPECT_THROW(m.Insert(s_up, Block(2, 9.0)), std::logic_error);
    EXPECT_THROW(m.Replace(p_up, Block(2, 9.0)), std::logic_error);
    EXPECT_THROW(m.Replace(s_up, Block(3, 9.0)), std::logic_error);   // a block's size is its basis block's
    EXPECT_FALSE(m.Has(p_up));
    EXPECT_EQ(m[s_up](0,0), 1.0);                               // nothing above changed it
}

// A cache's block enters as a SHARE (no copy), and a lookup hands out a share of the same storage.
TEST(BlockedMatrix, ACachedBlockIsSharedNotCopied)
{
    auto cache=std::make_shared<const hmat_t<double>>(Block(4, 7.0));
    tBlockedMatrix<double> m;
    m.Insert(p_up, ReadOnly<hmat_t<double>>(cache));
    const ReadOnly<hmat_t<double>> mine(cache);
    EXPECT_TRUE(m[p_up].SharesStorageWith(mine));
    const tBlockedMatrix<double> copy=m;   // a copy shares every block
    EXPECT_TRUE(copy[p_up].SharesStorageWith(mine));
}

// No operation writes a block in place: a share taken before += / Replace / *= keeps its old values.
TEST(BlockedMatrix, LinearOperatorsAndReplaceRebindNeverWrite)
{
    tBlockedMatrix<double> a, b;
    a.Insert(s_up, Block(3, 1.0)); a.Insert(p_up, Block(2, 2.0));
    b.Insert(p_up, Block(2, 5.0)); b.Insert(s_up, Block(3, 3.0));
    const ReadOnly<hmat_t<double>> before=a[s_up];
    const tBlockedMatrix<double> sum=a+b, diff=a-b, scaled=2.5*a;
    a+=b;
    for (size_t i=0;i<3;i++) for (size_t j=0;j<3;j++)
    {
        const double x=Block(3, 1.0)(i,j), y=Block(3, 3.0)(i,j);
        EXPECT_EQ(sum[s_up](i,j), x+y);
        EXPECT_EQ(diff[s_up](i,j), x-y);
        EXPECT_EQ(scaled[s_up](i,j), 2.5*x);
        EXPECT_EQ(a[s_up](i,j), x+y);
        EXPECT_EQ(before(i,j), x);   // the share taken before += still reads the old block
    }
    a.Replace(s_up, Block(3, 0.0));
    EXPECT_EQ(a[s_up](0,0), 0.0);
    EXPECT_EQ(before(0,0), 1.0);

    tBlockedMatrix<double> other;
    other.Insert(s_up, Block(3, 1.0)); other.Insert(d_up, Block(2, 2.0));   // a different irrep set
    EXPECT_THROW(a+=other, std::logic_error);
    tBlockedMatrix<double> resized;
    resized.Insert(s_up, Block(3, 1.0)); resized.Insert(p_up, Block(3, 2.0));   // same irreps, a different size
    EXPECT_THROW(a+=resized, std::logic_error);
    EXPECT_THROW((void)Tr(a, resized), std::logic_error);
}

// Tr(A,B) is the sum over irreps of the dense Tr(A_Γ B_Γ), real for Hermitian blocks; the norms are the per-element sums.
TEST(BlockedMatrix, TraceAndNormsAreTheBlockSums)
{
    tBlockedMatrix<double> a, b;
    a.Insert(s_up, Block(3, 0.1)); a.Insert(p_up, Block(4, -0.2));
    b.Insert(s_up, Block(3, 0.7)); b.Insert(p_up, Block(4, 0.3));
    const double want=DenseTr(Block(3, 0.1), Block(3, 0.7))+DenseTr(Block(4, -0.2), Block(4, 0.3));
    EXPECT_NEAR(Tr(a, b), want, 1e-12*std::abs(want));

    tBlockedMatrix<dcmplx> c, d;
    c.Insert(s_up, CBlock(3, 0.1)); c.Insert(p_up, CBlock(4, -0.2));
    d.Insert(s_up, CBlock(3, 0.7)); d.Insert(p_up, CBlock(4, 0.3));
    const double cwant=DenseTr(CBlock(3, 0.1), CBlock(3, 0.7))+DenseTr(CBlock(4, -0.2), CBlock(4, 0.3));
    EXPECT_NEAR(Tr(c, d), cwant, 1e-12*std::abs(cwant));

    double s=0.0, mx=0.0;
    for (const auto& h : {Block(3, 0.1), Block(4, -0.2)})
        for (size_t i=0;i<h.rows();i++) for (size_t j=0;j<h.rows();j++) {s+=h(i,j)*h(i,j); mx=std::max(mx, std::abs(h(i,j)));}
    EXPECT_NEAR(a.SquaredNorm(), s, 1e-12*s);
    EXPECT_NEAR(a.FrobeniusNorm(), std::sqrt(s), 1e-12*std::sqrt(s));
    EXPECT_EQ(a.MaxAbs(), mx);
    EXPECT_NEAR(Tr(a, a), s, 1e-12*s);   // Tr(A A) = ||A||² for a Hermitian A
}

// Both scalars in one run, an irrep in EXACTLY one map: refused through the derived class AND through a base reference.
TEST(BlockedMatrix, AnIrrepLivesInExactlyOneScalarsMap)
{
    BlockedMatrix m;
    m.Insert(s_up, Block(2, 1.0));
    m.Insert(p_up, CBlock(3, 2.0));
    EXPECT_EQ(m.size(), 2u);
    EXPECT_TRUE(m.Has(s_up));
    EXPECT_TRUE(m.Has(p_up));
    EXPECT_TRUE(m.IsReal(s_up));
    EXPECT_FALSE(m.IsReal(p_up));
    EXPECT_THROW((void)m.IsReal(d_up), std::logic_error);
    EXPECT_THROW(m.Insert(s_up, CBlock(2, 9.0)), std::logic_error);
    EXPECT_THROW(m.Insert(p_up, Block(3, 9.0)), std::logic_error);
    tBlockedMatrix<double>& real=m.Of<double>();   // a templated client's view: the invariant still holds
    EXPECT_THROW(real.Insert(p_up, Block(3, 9.0)), std::logic_error);
    EXPECT_EQ(m.Of<dcmplx>()[p_up](0,1), CBlock(3, 2.0)(0,1));

    BlockedMatrix n;
    n.Insert(s_up, Block(2, 3.0));
    n.Insert(p_up, CBlock(3, -1.0));
    const double want=DenseTr(Block(2, 1.0), Block(2, 3.0))+DenseTr(CBlock(3, 2.0), CBlock(3, -1.0));
    EXPECT_NEAR(Tr(m, n), want, 1e-12*std::abs(want));
    EXPECT_NEAR(m.SquaredNorm(), m.Of<double>().SquaredNorm()+m.Of<dcmplx>().SquaredNorm(), 0.0);
}

// THE BUILDER: blocks written in place by irrep (an accumulator's scatter), scaled, then frozen into ReadOnly blocks with no copy.
TEST(BlockedMatrix, ABuilderAccumulatesByIrrepAndFreezes)
{
    tBlockedMatrixBuilder<double> b;
    b.Insert(p_up, blazem::zeroH<double>(2));
    b.Insert(s_up, blazem::zeroH<double>(3));
    b[s_up](0,1)+=1.5;   // the Hermitian partner follows
    b[p_up](1,1)+=2.0;
    b[s_up](0,1)+=0.5;
    EXPECT_THROW(b[d_up], std::logic_error);
    EXPECT_THROW(b.Insert(s_up, blazem::zeroH<double>(3)), std::logic_error);
    b*=3.0;
    const tBlockedMatrix<double> m=std::move(b).Freeze();
    EXPECT_EQ(b.size(), 0u);
    EXPECT_EQ(m.size(), 2u);
    EXPECT_EQ(m[s_up](1,0), 6.0);
    EXPECT_EQ(m[p_up](1,1), 6.0);
    EXPECT_EQ(m[s_up](0,0), 0.0);
}
