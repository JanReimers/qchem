// File: ReadOnly.C  qchem.Math.ReadOnly (qcMath): the owning read-only matrix a cached OR a non-caching accessor returns
// by value (OOD-SOLID-Cleanup V-CACHED-TABLE-RETURN prototype).  What it must do: outlive its provider, take a fresh
// table with no copy, share a cached one with no copy, read like the matrix, and work in Blaze expressions.
#include "gtest/gtest.h"
#include <memory>
#include <stdexcept>
import qchem.Math.ReadOnly;
import qchem.Types;
import qchem.Blaze;
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)

using namespace qchem;

namespace
{
rsmat_t SomeSymmetric(size_t n, double phase)
{
    rsmat_t S(n);
    for (size_t i=0;i<n;i++) for (size_t j=0;j<=i;j++) S(i,j)=std::sin(phase+0.37*i+0.11*j)+std::sin(phase+0.37*j+0.11*i)+(i==j ? n : 0.0);
    return S;
}
//! ONE interface, the two realizations the row is about (user 2026-12-04: "one return type for caching and non
//! caching implementations of DB_Cache").
struct TableSource
{
    virtual ~TableSource() = default;
    virtual ReadOnly<rsmat_t> Repulsion() const=0;
};
struct CachingSource : TableSource
{
    explicit CachingSource(size_t n) : itsCache(std::make_shared<const rsmat_t>(SomeSymmetric(n, 0.3))) {}
    ReadOnly<rsmat_t> Repulsion() const override {return ReadOnly<rsmat_t>(itsCache);}   // share: one refcount
    std::shared_ptr<const rsmat_t> itsCache;
};
struct DirectSource : TableSource
{
    explicit DirectSource(size_t n) : itsN(n) {}
    ReadOnly<rsmat_t> Repulsion() const override {return ReadOnly<rsmat_t>(SomeSymmetric(itsN, 0.3));}   // sole owner: moved in
    size_t itsN;
};
double MaxDiff(const rmat_t& A, const rmat_t& B)
{
    double m=0.0;
    for (size_t i=0;i<A.rows();i++) for (size_t j=0;j<A.columns();j++) m=qchem::NanMax(m, std::abs(A(i,j)-B(i,j)));
    return m;
}
} // namespace

TEST(ReadOnly, AHandleOutlivesItsProviderAndStillReadsTheTable)
{
    ReadOnly<rsmat_t> r;
    const rsmat_t expect=SomeSymmetric(40, 0.3);
    {
        auto p=std::make_unique<CachingSource>(40);
        r=p->Repulsion();
        EXPECT_EQ(r.Sharers(), 2);                      // the provider's cache + this handle
    }                                                  // the provider (and its cache member) is gone
    EXPECT_EQ(r.Sharers(), 1);
    ASSERT_EQ(r.rows(), 40u); ASSERT_EQ(r.columns(), 40u);
    for (size_t i=0;i<40;i++) for (size_t j=0;j<40;j++) EXPECT_EQ(r(i,j), expect(i,j));
}

TEST(ReadOnly, TheSoleOwnerPathMovesTheStorageInAndCopiesNothing)
{
    rmat_t m(300, 200);
    for (size_t i=0;i<300;i++) for (size_t j=0;j<200;j++) m(i,j)=0.001*i-0.002*j;
    const double* before=m.data();
    const double  last=m(299,199);
    const ReadOnly<rmat_t> r(std::move(m));
    EXPECT_EQ(r.Ref().data(), before);              // the SAME buffer: moved, not copied
    EXPECT_EQ(r.Sharers(), 1);
    EXPECT_EQ(r(299,199), last);
    const ReadOnly<rmat_t> copy=r;                     // a copy is a refcount, not a buffer
    EXPECT_TRUE(copy.SharesStorageWith(r));
    EXPECT_EQ(copy.Ref().data(), before);
    EXPECT_EQ(r.Sharers(), 2);
}

TEST(ReadOnly, OneInterfaceServesACachingAndANonCachingRealization)
{
    const CachingSource cached(25);
    const DirectSource  direct(25);
    const TableSource* sources[]={&cached, &direct};
    for (const TableSource* s : sources)
    {
        const ReadOnly<rsmat_t> a=s->Repulsion(), b=s->Repulsion();
        double trace=0.0; for (size_t i=0;i<a.rows();i++) trace+=a(i,i);   // the client code is the same for both
        EXPECT_NEAR(trace, 25.0*25.0+2.0*[]{ double t=0; for (size_t i=0;i<25;i++) t+=std::sin(0.3+0.48*i); return t; }(), 1e-12);
        EXPECT_EQ(MaxDiff(rmat_t(a.Ref()), rmat_t(b.Ref())), 0.0);
    }
    // ... and the realizations differ only in what is shared: the cache hands out ITS table, the direct one a fresh one.
    EXPECT_TRUE(cached.Repulsion().SharesStorageWith(cached.Repulsion()));
    EXPECT_FALSE(direct.Repulsion().SharesStorageWith(direct.Repulsion()));
    EXPECT_EQ(direct.Repulsion().Sharers(), 1);
}

TEST(ReadOnly, TheRefWorksInBlazeExpressions)
{
    const rsmat_t S=SomeSymmetric(37, 0.9);
    const ReadOnly<rsmat_t> r(std::make_shared<const rsmat_t>(S));
    rvec_t x(37); for (size_t i=0;i<37;i++) x[i]=std::cos(0.2*i);
    const rvec_t y1=r.Ref()*x, y2=S*x;
    for (size_t i=0;i<37;i++) EXPECT_NEAR(y1[i], y2[i], 1e-13);
    const rvec_t y3=blazem::trans(r.Ref())*x;        // symmetric, so S^T x = S x
    for (size_t i=0;i<37;i++) EXPECT_NEAR(y3[i], y2[i], 1e-13);
    const rrow_t y4=blazem::trans(x)*r.Ref();         // x^T S = (S x)^T
    for (size_t i=0;i<37;i++) EXPECT_NEAR(y4[i], y2[i], 1e-13);
    for (size_t i=0;i<37;i++) EXPECT_NEAR(y3[i], y2[i], 1e-13);
    const rmat_t twice=r.Ref()+S, prod=r.Ref()*r.Ref(), prodRef=rmat_t(S)*rmat_t(S);
    EXPECT_NEAR(MaxDiff(twice, 2.0*rmat_t(S)), 0.0, 1e-14);
    EXPECT_NEAR(MaxDiff(prod, prodRef), 0.0, 1e-11);
    EXPECT_NEAR(blazem::dot(x, r.Ref()*x), blazem::dot(x, S*x), 1e-11);
    // A rectangular general matrix, both storage orders' indexing through the inline op(i,j).
    rmat_t A(7, 4); for (size_t i=0;i<7;i++) for (size_t j=0;j<4;j++) A(i,j)=10.0*i+j;
    const ReadOnly<rmat_t> ra(rmat_t{A});
    for (size_t i=0;i<7;i++) for (size_t j=0;j<4;j++) { EXPECT_EQ(ra(i,j), A(i,j)); EXPECT_EQ(ra.Ref()(i,j), A(i,j)); }
}

TEST(ReadOnly, AnEmptyHandleIsZeroByZeroAndRefusesItsRef)
{
    const ReadOnly<rmat_t> e;
    EXPECT_EQ(e.rows(), 0u); EXPECT_EQ(e.columns(), 0u); EXPECT_EQ(e.Sharers(), 0);
    EXPECT_THROW(e.Ref(), std::logic_error);
}

TEST(ReadOnly, MovingAndReassigningHandlesNeverWritesTheSharedTable)
{
    // The first prototype unbound a moved-from handle with Blaze's reset(), which ZEROES the elements it points at: the
    // provider's cache went to 0 through a handle that no longer owned it.  A handle only ever rebinds.
    const CachingSource c(30);
    const rsmat_t expect=SomeSymmetric(30, 0.3);
    {
        ReadOnly<rsmat_t> a=c.Repulsion();
        ReadOnly<rsmat_t> b=std::move(a);          // move-construct
        ReadOnly<rsmat_t> d; d=std::move(b);       // move-assign
        d=c.Repulsion();                           // assign over a live handle
        ReadOnly<rsmat_t> e(DirectSource(30).Repulsion());
        d=e;                                       // copy-assign from another storage
        EXPECT_FALSE(d.SharesStorageWith(c.Repulsion()));
        EXPECT_EQ(a.rows(), 0u);                   // moved-from: empty, not dangling
    }
    for (size_t i=0;i<30;i++) for (size_t j=0;j<30;j++) ASSERT_EQ((*c.itsCache)(i,j), expect(i,j));
}
