// File: ReadOnly.C  An OWNING read-only matrix returned by value: the one return type for a cached table and a
// freshly built one (OOD-SOLID-Cleanup V-CACHED-TABLE-RETURN, prototype 2026-12-07).
//
// THE PROBLEM (user 2026-12-04: "a chronic problem for me since 1988"): a cached accessor returns `const rmat_t&`
// into the provider's cache, which dangles if the caller outlives the provider; and an interface whose one
// realization CACHES and another does NOT (a direct-method DB_Cache) has no common return type -- `const T&` forces
// the non-caching one to park its result in a hidden mutable member, plain `T` forces the caching one to deep-copy.
//
// THE TYPE: a small value that holds the storage alive through a PRIVATE `shared_ptr<const M>` (clients never see
// it) and reads it at full speed.
//   - A caching provider keeps `shared_ptr<const M>` and hands out a ReadOnly that SHARES it: one atomic increment.
//   - A non-caching provider builds an M and MOVES it in: the ReadOnly is its SOLE owner, no element is copied.
//   - `r(i,j)` is inline, non-virtual, one load off a cached base pointer and leading dimension.
//   - `r.view()` is a Blaze `CustomMatrix<const T,...>` over the same storage, for Blaze expressions.
//   - Immutable, so a copy never needs a copy-on-write check: copy = one refcount increment.
// Clients therefore hold a value whose lifetime is its own: it cannot dangle.
module;
#include <cassert>
export module qchem.Math.ReadOnly;
import std.compat;
export import qchem.Blaze;   // qchem.Types' rmat_t / rsmat_t, blaze::CustomMatrix

export namespace qchem
{

//! \brief An owning, read-only, value-semantic handle on a dense Blaze matrix \a M (\c rmat_t, \c rsmat_t, ...).
//!
//! \a M must give its storage as \c data() / \c spacing() (DynamicMatrix and the dense numeric adaptors do).  An adaptor
//! (SymmetricMatrix) keeps its type behind \c Matrix(); \c view() sees the full dense storage it holds.
template <class M> class ReadOnly
{
public:
    using ElementType = typename M::ElementType;
    static constexpr bool storageOrder = M::storageOrder;
private:
    //! The storage as a Blaze matrix: ALIGNED (a DynamicMatrix's storage is; Blaze then takes its BLAS and aligned-SIMD kernels --
    //! the unaligned first version ran gemv 1.3-1.9x slower at n = 800-2000) and UNPADDED (a padded CustomMatrix clears its
    //! padding: a write).  Blaze throws at Bind if a future \a M hands over unaligned storage.  Built with a const_cast and NEVER
    //! handed out: clients see it only as a Submatrix of a CONST CustomMatrix (\c view()), whose element access is read-only
    //! and stays read-only through any copy.  (A CustomMatrix<const T> was the first try: Blaze's padded one clears its
    //! padding in the constructor, and its unpadded one does not compile in x^T*A or trans(A)*x -- no ConstIterator.)
    using Window = blaze::CustomMatrix<ElementType, blaze::aligned, blaze::unpadded, storageOrder>;   // DynamicMatrix storage is aligned
public:
    ReadOnly() = default;                                                       //!< 0 x 0, owns nothing
    // Copy and move REBIND the window: a CustomMatrix's own assignment copies ELEMENTS into its target, never the pointer.
    ReadOnly(const ReadOnly& o) : itsStore(o.itsStore), itsP(o.itsP), itsRows(o.itsRows), itsCols(o.itsCols), itsLd(o.itsLd), itsW(o.itsW) {}   // CustomMatrix COPY-construction is shallow
    ReadOnly(ReadOnly&& o) noexcept : itsStore(std::move(o.itsStore)) {Bind(); o.Bind();}
    ReadOnly& operator=(const ReadOnly& o) {if (this!=&o) {itsStore=o.itsStore; Bind();} return *this;}
    ReadOnly& operator=(ReadOnly&& o) noexcept {if (this!=&o) {itsStore=std::move(o.itsStore); Bind(); o.Bind();} return *this;}
    //! The NON-CACHING producer's path: \a m's storage moves in; this handle is its sole owner and no element is copied.
    explicit ReadOnly(M&& m) : itsStore(std::make_shared<const M>(std::move(m))) {Bind();}
    //! The CACHING producer's path: share the table the provider keeps (one refcount increment, no copy).
    explicit ReadOnly(std::shared_ptr<const M> store) : itsStore(std::move(store)) {Bind();}

    //! Full speed: inline, non-virtual, one load.  The bound is an assert (a hot-loop invariant; live in RelChecked).
    const ElementType& operator()(size_t i, size_t j) const
    {
        assert(i<itsRows && j<itsCols && "ReadOnly: index out of range");
        return storageOrder==blaze::columnMajor ? itsP[i+j*itsLd] : itsP[i*itsLd+j];
    }
    size_t rows   () const {return itsRows;}
    size_t columns() const {return itsCols;}
    //! The Blaze-expression face: a READ-ONLY window on the shared storage (a Submatrix of a const CustomMatrix).  It does
    //! NOT own: keep the ReadOnly it came from alive while it is used (lifetimebound, so the temporary case warns).
    auto view() const [[clang::lifetimebound]] {return blaze::submatrix<blaze::aligned>(itsW, 0UL, 0UL, itsRows, itsCols);}
    //! The typed matrix, for an operation that needs the adaptor's own type (a symmetric solve, an API taking \c const M&).
    //! THROWS on an empty handle.
    const M& Matrix() const [[clang::lifetimebound]]
    {
        if (!itsStore) throw std::logic_error("ReadOnly::Matrix: an empty handle");
        return *itsStore;
    }
    //! How many handles (and the provider's cache, when it keeps one) share the storage.  A diagnostic: the sole-owner
    //! path reads 1, a caching provider's hand-out reads 2 or more.
    long Sharers() const {return itsStore.use_count();}
    bool SharesStorageWith(const ReadOnly& o) const {return itsStore && itsStore==o.itsStore;}

private:
    void Bind()
    {
        // clear() UNBINDS (0 x 0, null pointer); Blaze's reset() would ZERO THE ELEMENTS of the storage it still points at
        // -- the shared table -- which the first version did, through a moved-from handle (caught by the lifetime test).
        if (!itsStore) {itsP=nullptr; itsRows=itsCols=itsLd=0; itsW.clear(); return;}
        itsP=itsStore->data(); itsRows=itsStore->rows(); itsCols=itsStore->columns(); itsLd=itsStore->spacing();
        itsW.reset(const_cast<ElementType*>(itsP), itsRows, itsCols, itsLd);   // read-only by construction: see Window
    }
    std::shared_ptr<const M> itsStore;   // never handed out: clients see values, not the shared_ptr (user 2026-12-04)
    const ElementType*       itsP=nullptr;
    size_t                   itsRows=0, itsCols=0, itsLd=0;
    Window                   itsW;
};

} // namespace qchem
