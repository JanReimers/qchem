// File: BlockedMatrixUT.C  tBlockedMatrix<T> / BlockedMatrix (V-BLOCKED-MATRIX step A, shape ruled 2026-12-12): a block is found
// by its irrep, never its position; blocks are ReadOnly shares no operation writes; whole-run questions match the per-block sums.
#include "gtest/gtest.h"
import qchem.Symmetry.BlockedMatrix;
import qchem.Symmetry.Factory;
import qchem.Symmetry.Internal.Unit;                 // UnitQN: another family whose index collides with l = 1
import qchem.Symmetry.Lattice_3D.BlochQN;   // k-points of two meshes
import qchem.Blaze;
import std.compat;
import qchem.FPTrap;   // a NaN element is one test's subject
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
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
    a[s_up]=Block(3, 100.0); a[p_up]=Block(3, 200.0);
    b[p_up]=Block(3, 200.0); b[s_up]=Block(3, 100.0);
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
    m[s_up]=Block(2, 1.0);
    m[s_dn]=Block(2, 2.0);   // the same spatial irrep, the other spin: a different block
    EXPECT_EQ(m.size(), 2u);
    EXPECT_EQ(m[s_up](0,0), 1.0);
    EXPECT_EQ(m[s_dn](0,0), 2.0);
}

TEST(BlockedMatrix, AReadOfAMissingIrrepOrASizeChangeThrowsAnAssignmentInsertsOrRebinds)
{
    tBlockedMatrix<double> m;
    m[s_up]=Block(2, 1.0);                                      // absent: an insert, any size
    const tBlockedMatrix<double>& c=m;
    EXPECT_THROW(c[p_up], std::logic_error);                    // a READ never default-inserts
    EXPECT_THROW((void)ReadOnly<hmat_t<double>>(m[p_up]), std::logic_error);   // nor does a read through the slot
    EXPECT_FALSE(m.Has(p_up));
    const ReadOnly<hmat_t<double>> before=c[s_up];
    m[s_up]=Block(2, 9.0);                                      // present, the same size: a rebind
    EXPECT_EQ(c[s_up](0,0), 9.0);
    EXPECT_EQ(before(0,0), 1.0);                                // the share taken before keeps the old block
    EXPECT_THROW(m[s_up]=Block(3, 9.0), std::logic_error);      // a block's size is its basis block's
    EXPECT_EQ(c[s_up].rows(), 2u);
    m[p_up]=m[s_up];                                            // slot to slot: the SHARE is copied
    EXPECT_TRUE(c[p_up].SharesStorageWith(c[s_up]));
}

// A cache's block enters as a SHARE (no copy), and a lookup hands out a share of the same storage.
TEST(BlockedMatrix, ACachedBlockIsSharedNotCopied)
{
    auto cache=std::make_shared<const hmat_t<double>>(Block(4, 7.0));
    tBlockedMatrix<double> m;
    m[p_up]=ReadOnly<hmat_t<double>>(cache);
    const ReadOnly<hmat_t<double>> mine(cache);
    EXPECT_TRUE(std::as_const(m)[p_up].SharesStorageWith(mine));
    const tBlockedMatrix<double> copy=m;   // a copy shares every block
    EXPECT_TRUE(copy[p_up].SharesStorageWith(mine));
}

// No operation writes a block in place: a share taken before += / a rebind / *= keeps its old values.
TEST(BlockedMatrix, LinearOperatorsAndRebindsNeverWrite)
{
    tBlockedMatrix<double> a, b;
    a[s_up]=Block(3, 1.0); a[p_up]=Block(2, 2.0);
    b[p_up]=Block(2, 5.0); b[s_up]=Block(3, 3.0);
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
    a[s_up]=Block(3, 0.0);
    EXPECT_EQ(a[s_up](0,0), 0.0);
    EXPECT_EQ(before(0,0), 1.0);

    tBlockedMatrix<double> other;
    other[s_up]=Block(3, 1.0); other[d_up]=Block(2, 2.0);   // a different irrep set
    EXPECT_THROW(a+=other, std::logic_error);
    tBlockedMatrix<double> resized;
    resized[s_up]=Block(3, 1.0); resized[p_up]=Block(3, 2.0);   // same irreps, a different size
    EXPECT_THROW(a+=resized, std::logic_error);
    EXPECT_THROW((void)Tr(a, resized), std::logic_error);
}

// Tr(A,B) is the sum over irreps of the dense Tr(A_Γ B_Γ), real for Hermitian blocks; the norms are the per-element sums.
TEST(BlockedMatrix, TraceAndNormsAreTheBlockSums)
{
    tBlockedMatrix<double> a, b;
    a[s_up]=Block(3, 0.1); a[p_up]=Block(4, -0.2);
    b[s_up]=Block(3, 0.7); b[p_up]=Block(4, 0.3);
    const double want=DenseTr(Block(3, 0.1), Block(3, 0.7))+DenseTr(Block(4, -0.2), Block(4, 0.3));
    EXPECT_NEAR(Tr(a, b), want, 1e-12*std::abs(want));

    tBlockedMatrix<dcmplx> c, d;
    c[s_up]=CBlock(3, 0.1); c[p_up]=CBlock(4, -0.2);
    d[s_up]=CBlock(3, 0.7); d[p_up]=CBlock(4, 0.3);
    const double cwant=DenseTr(CBlock(3, 0.1), CBlock(3, 0.7))+DenseTr(CBlock(4, -0.2), CBlock(4, 0.3));
    EXPECT_NEAR(Tr(c, d), cwant, 1e-12*std::abs(cwant));

    double s=0.0, mx=0.0;
    for (const auto& h : {Block(3, 0.1), Block(4, -0.2)})
        for (size_t i=0;i<h.rows();i++) for (size_t j=0;j<h.rows();j++) {s+=h(i,j)*h(i,j); mx=qchem::NanMax(mx, std::abs(h(i,j)));}
    EXPECT_NEAR(a.SquaredNorm(), s, 1e-12*s);
    EXPECT_NEAR(a.FrobeniusNorm(), std::sqrt(s), 1e-12*std::sqrt(s));
    EXPECT_EQ(a.MaxAbs(), mx);
    EXPECT_NEAR(Tr(a, a), s, 1e-12*s);   // Tr(A A) = ||A||² for a Hermitian A
}

// MaxAbs keeps a NaN element (D-NAN-SWALLOW-PROD): std::max(m, NaN) returns m, so a NaN block read as its finite rest.  The NaN sits
// in the SECOND block, after a finite max is already held.
TEST(BlockedMatrix, MaxAbsKeepsANaNElement)
{
    const FPTrapSuspended nanIsTheSubject("the test puts a NaN element into a block on purpose: it is its subject");
    tBlockedMatrix<double> a;
    hmat_t<double> h=Block(4, -0.2);
    h(1,2)=std::numeric_limits<double>::quiet_NaN();
    a[s_up]=Block(3, 0.1); a[p_up]=std::move(h);
    EXPECT_TRUE(std::isnan(a.MaxAbs()));
}

// Both scalars in one run, an irrep in EXACTLY one map: refused through the derived class AND through a base reference.
TEST(BlockedMatrix, AnIrrepLivesInExactlyOneScalarsMap)
{
    BlockedMatrix m;
    m.Of<double>()[s_up]=Block(2, 1.0);
    m.Of<dcmplx>()[p_up]=CBlock(3, 2.0);
    EXPECT_EQ(m.size(), 2u);
    EXPECT_TRUE(m.Has(s_up));
    EXPECT_TRUE(m.Has(p_up));
    EXPECT_TRUE(m.IsReal(s_up));
    EXPECT_FALSE(m.IsReal(p_up));
    EXPECT_THROW((void)m.IsReal(d_up), std::logic_error);
    EXPECT_THROW(m.Of<dcmplx>()[s_up]=CBlock(2, 9.0), std::logic_error);   // held in the real map
    EXPECT_THROW(m.Of<double>()[p_up]=Block(3, 9.0), std::logic_error);     // held in the complex map
    tBlockedMatrix<double>& real=m.Of<double>();   // a templated client's view: the invariant still holds
    EXPECT_THROW(real[p_up]=Block(3, 9.0), std::logic_error);
    EXPECT_EQ(m.Of<dcmplx>()[p_up](0,1), CBlock(3, 2.0)(0,1));

    BlockedMatrix n;
    n.Of<double>()[s_up]=Block(2, 3.0);
    n.Of<dcmplx>()[p_up]=CBlock(3, -1.0);
    const double want=DenseTr(Block(2, 1.0), Block(2, 3.0))+DenseTr(CBlock(3, 2.0), CBlock(3, -1.0));
    EXPECT_NEAR(Tr(m, n), want, 1e-12*std::abs(want));
    EXPECT_NEAR(m.SquaredNorm(), m.Of<double>().SquaredNorm()+m.Of<dcmplx>().SquaredNorm(), 0.0);
}

// THE BUILDER: blocks written in place by irrep (an accumulator's scatter), scaled, then frozen into ReadOnly blocks with no copy.
TEST(BlockedMatrix, ABuilderAccumulatesByIrrepAndFreezes)
{
    tBlockedMatrixBuilder<double> b;
    b.Insert(p_up, rhmat_t(2, 0.0));
    b.Insert(s_up, rhmat_t(3, 0.0));
    b[s_up](0,1)+=1.5;   // the Hermitian partner follows
    b[p_up](1,1)+=2.0;
    b[s_up](0,1)+=0.5;
    EXPECT_THROW(b[d_up], std::logic_error);
    EXPECT_THROW(b.Insert(s_up, rhmat_t(3, 0.0)), std::logic_error);
    b*=3.0;
    const tBlockedMatrix<double> m=std::move(b).Freeze();
    EXPECT_EQ(b.size(), 0u);
    EXPECT_EQ(m.size(), 2u);
    EXPECT_EQ(m[s_up](1,0), 6.0);
    EXPECT_EQ(m[p_up](1,1), 6.0);
    EXPECT_EQ(m[s_up](0,0), 0.0);
}

// A RANGE of (Irrep, ReadOnly block) pairs in Irrep order (step B2, the user 2026-12-12: "could this whole thing be a range?").
static_assert(std::ranges::range<tBlockedMatrix<double>>);
static_assert(std::ranges::range<const tBlockedMatrix<dcmplx>>);
TEST(BlockedMatrix, ItIsARangeOfIrrepBlockPairsInIrrepOrder)
{
    tBlockedMatrix<double> m;
    m[d_up]=Block(1, 3.0); m[s_up]=Block(3, 1.0); m[p_up]=Block(2, 2.0);   // inserted out of order
    std::vector<size_t> sizes;
    for (const auto& [irr, b] : m) { EXPECT_EQ(b(0,0), m[irr](0,0)); sizes.push_back(b.rows()); }
    EXPECT_EQ(sizes, (std::vector<size_t>{3, 2, 1}));            // Irrep order: s, p, d
    std::vector<size_t> keyed;
    for (const Irrep& irr : std::views::keys(m)) keyed.push_back(irr.SequenceIndex());
    std::vector<size_t> named;
    for (const Irrep& irr : m.Irreps()) named.push_back(irr.SequenceIndex());
    EXPECT_EQ(keyed, named);
    EXPECT_TRUE(std::ranges::is_sorted(keyed));
    double corner=0.0;
    for (const auto& b : std::views::values(m)) corner+=b(0,0);
    EXPECT_EQ(corner, 6.0);
    tBlockedMatrixBuilder<double> w;                             // the builder's walk writes
    w.Insert(s_up, rhmat_t(2, 0.0));
    for (auto& [irr, b] : w) b(0,0)=7.0;
    EXPECT_EQ(std::move(w).Freeze()[s_up](0,0), 7.0);
}

// TWO FAMILIES, TWO KEYS (CleanCode D-IRREP-INDEX-COLLIDE, user ruling 2026-12-16): UnitQN's 1 and the atom's l = 1, two point
// groups' column 1, and two k-meshes' equal indices are DIFFERENT keys, so one map holds them all apart.  (Until the ruling the
// step-B2 guard threw on the mix; the key itself now carries the index space.)
TEST(BlockedMatrix, IrrepsOfTwoFamiliesOrMeshesAreTwoKeys)
{
    const Irrep unit(Spin::Up, std::make_shared<const UnitQN>());
    ASSERT_EQ(unit.sym->SequenceIndex(), p_up.sym->SequenceIndex());   // the collision: equal indices, two families
    EXPECT_TRUE(unit<p_up || p_up<unit);
    tBlockedMatrix<double> m;
    m[p_up]=Block(2, 1.0);
    m[unit]=Block(3, 9.0);                                        // a NEW key, not a rebind of p's block
    EXPECT_EQ(m.size(), 2u);
    EXPECT_EQ(std::as_const(m)[p_up](0,0), 1.0);
    EXPECT_EQ(std::as_const(m)[unit](0,0), 9.0);
    const Irrep p_m1(Spin::Up, Symmetry::YFactory(1, {-1}));     // Ylm beside Yl: one space, two keys (an open-shell atom has both)
    m[p_m1]=Block(1, 2.0);
    EXPECT_EQ(m.size(), 3u);
    BlockedMatrix both;                                           // the one-map invariant still holds per key
    both.Of<dcmplx>()[p_up]=CBlock(2, 1.0);
    both.Of<double>()[unit]=Block(2, 9.0);
    EXPECT_THROW(both.Of<double>()[p_up]=Block(2, 9.0), std::logic_error);
    tBlockedMatrixBuilder<double> w;
    w.Insert(p_up, rhmat_t(2, 0.0));
    w.Insert(unit, rhmat_t(3, 0.0));
    EXPECT_EQ(w.size(), 2u);

    const Irrep k222(Spin::Up, std::make_shared<const Symmetry::Lattice_3D::BlochQN>(ivec3_t(2,2,2), ivec3_t(1,0,0)));
    const Irrep k444(Spin::Up, std::make_shared<const Symmetry::Lattice_3D::BlochQN>(ivec3_t(4,4,4), ivec3_t(1,0,0)));
    tBlockedMatrix<dcmplx> k;
    k[k222]=CBlock(2, 1.0);
    k[k444]=CBlock(2, 9.0);                                       // another mesh: another key
    EXPECT_EQ(k.size(), 2u);
    EXPECT_EQ(std::as_const(k)[k222](0,0), 1.0);
}

//! Two matrices whose blocks agree in index and size but belong to two index spaces are two shapes: no trace, no sum.
TEST(BlockedMatrix, MatricesOfTwoIndexSpacesDoNotCombine)
{
    const Irrep l1(Spin::Up, Symmetry::YFactory(1)), unit(Spin::Up, std::make_shared<const UnitQN>());
    ASSERT_EQ(l1.SequenceIndex(), unit.SequenceIndex());
    tBlockedMatrix<double> a, b;
    a[l1]=Block(3,1.0); b[unit]=Block(3,2.0);
    EXPECT_FALSE(a.SameShape(b));
    EXPECT_THROW(Tr(a,b), std::logic_error);
    EXPECT_THROW(a+=b,    std::logic_error);
    // The mixed trace counts the two blocks of one index as two.
    tBlockedMatrix<double> d; d[l1]=Block(3,1.0); d[unit]=Block(3,2.0);
    tBlockedMatrix<double,SpatialIrrep> s; s[SpatialIrrep(l1.sym)]=Block(3,1.0); s[SpatialIrrep(unit.sym)]=Block(3,2.0);
    EXPECT_NEAR(Tr(d,s), DenseTr(Block(3,1.0),Block(3,1.0))+DenseTr(Block(3,2.0),Block(3,2.0)), 1e-9);
    tBlockedMatrix<double> part; part[l1]=Block(3,1.0);
    EXPECT_THROW(Tr(part,s), std::logic_error) << "a density that leaves out a block of the basis";
}

//! A NaN in either scalar's blocks is the largest element of the whole.
TEST(BlockedMatrix, MaxAbsKeepsANaNOfEitherScalar)
{
    const double nan=std::numeric_limits<double>::quiet_NaN();
    for (const bool complexBlock : {true, false})
    {
        BlockedMatrix m;
        m.Of<double>()[s_up]=Block(2, complexBlock ? 1.0 : nan);
        m.Of<dcmplx>()[p_up]=CBlock(2, complexBlock ? nan : 1.0);
        EXPECT_TRUE(std::isnan(m.MaxAbs())) << (complexBlock ? "complex" : "real");
    }
}

// TOOLCHAIN CANARY (user 2026-12-12: "Have lane B check enumerate under modules too.  We should start using these more as we add
// code."): the C++23 standard views new code is to prefer -- zip, enumerate, keys/values -- compile and run under our libc++
// `import std` module build.  A toolchain bump that breaks one goes red here, not in a library.
TEST(StdViews, ZipEnumerateKeysValuesWorkUnderTheModuleBuild)
{
    const std::vector<int>    a{1, 2, 3};
    const std::vector<double> b{0.5, 1.5, 2.5};
    double dot=0.0;
    for (const auto& [x, y] : std::views::zip(a, b)) dot+=x*y;
    EXPECT_EQ(dot, 0.5+3.0+7.5);
    std::vector<std::ptrdiff_t> where;
    for (const auto& [i, x] : std::views::enumerate(b)) { EXPECT_EQ(x, b[size_t(i)]); where.push_back(i); }
    EXPECT_EQ(where, (std::vector<std::ptrdiff_t>{0, 1, 2}));
    std::vector<int> w{10, 20, 30};
    for (auto&& [i, x] : std::views::enumerate(w)) x+=int(i);   // enumerate over a mutable range writes through
    EXPECT_EQ(w, (std::vector<int>{10, 21, 32}));
    const std::map<int, double> m{{2, 0.25}, {1, 0.5}};
    EXPECT_TRUE(std::ranges::equal(std::views::keys(m), std::vector<int>{1, 2}));
    EXPECT_TRUE(std::ranges::equal(std::views::values(m), std::vector<double>{0.5, 0.25}));
}
