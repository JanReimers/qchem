// File: ReadOnly.C  An OWNING read-only matrix returned by value: the one return type for a cached table and a
//! \file Math/ReadOnly.C
//! \brief An OWNING read-only matrix returned by value: the one return type for a cached table and a freshly built one (OOD-SOLID-Cleanup
//! V-CACHED-TABLE-RETURN, prototype 2026-12-07).
//! \ingroup qcMath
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
//   - `r.Ref()` is the `const M&` itself, for Blaze expressions and APIs taking `const M&` (it keeps M's adaptor, e.g.
//     SymmetricMatrix).  A dense CustomMatrix window was tried and DELETED (2026-12-07): it was never faster than Ref()
//     in the bench (gemv/gemm 0.96-1.05x at n >= 168, 1.4x SLOWER at n = 42) and needed a const_cast to build.
//   - Immutable, so a copy never needs a copy-on-write check: copy = one refcount increment.
// Clients therefore hold a value whose lifetime is its own: it cannot dangle.
module;
#include <cassert>
export module qchem.Math.ReadOnly;
import std.compat;
export import qchem.Blaze;   // qchem.Types' rmat_t / rsmat_t

export namespace qchem
{

//! \brief An owning, read-only, value-semantic handle on a dense Blaze matrix \a M (\c rmat_t, \c rsmat_t, ...).
//!
//! \a M must give its storage as \c data() / \c spacing() (DynamicMatrix and the dense numeric adaptors do).  An adaptor
//! (SymmetricMatrix) keeps its type behind \c Ref().
template <class M> class ReadOnly
{
public:
    using ElementType = typename M::ElementType;
    static constexpr bool storageOrder = M::storageOrder;

    ReadOnly() = default;                                                       //!< 0 x 0, owns nothing
    ReadOnly(const ReadOnly&) = default;                                        //!< one refcount increment, no element copied
    ReadOnly& operator=(const ReadOnly&) = default;
    //! Moves leave the source EMPTY (0 x 0), never holding a pointer into storage it no longer owns.
    ReadOnly(ReadOnly&& o) noexcept : itsStore(std::move(o.itsStore)) {Bind(); o.Bind();}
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
    //! The matrix itself, by \c const reference: for Blaze expressions and any API taking \c const M&.  It does NOT own:
    //! keep this ReadOnly alive while it is used (lifetimebound, so the temporary case warns).  THROWS on an empty handle.
    const M& Ref() const [[clang::lifetimebound]]
    {
        if (!itsStore) throw std::logic_error("ReadOnly::Ref: an empty handle");
        return *itsStore;
    }
    //! How many handles (and the provider's cache, when it keeps one) share the storage.  A diagnostic: the sole-owner
    //! path reads 1, a caching provider's hand-out reads 2 or more.
    long Sharers() const {return itsStore.use_count();}
    bool SharesStorageWith(const ReadOnly& o) const {return itsStore && itsStore==o.itsStore;}

private:
    void Bind()
    {
        if (!itsStore) {itsP=nullptr; itsRows=itsCols=itsLd=0; return;}
        itsP=itsStore->data(); itsRows=itsStore->rows(); itsCols=itsStore->columns(); itsLd=itsStore->spacing();
    }
    std::shared_ptr<const M> itsStore;   // never handed out: clients see values, not the shared_ptr (user 2026-12-04)
    const ElementType*       itsP=nullptr;
    size_t                   itsRows=0, itsCols=0, itsLd=0;
};

} // namespace qchem
