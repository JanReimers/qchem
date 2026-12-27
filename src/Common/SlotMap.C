// File: Common/SlotMap.C  THE keyed cache of the project: find-or-create under a lock, a once-fill per slot, two disciplines.
//
// HISTORY (doc/IntegralCacheOwnershipPlan.md S1, user rulings 2026-11-12, §8).  Every owner-held cache (a Hamiltonian term's blocks, the
// basis-owned integral slots) is one of these, so the locking and the fill rule are written ONCE.  The two disciplines are CLAUDE.md's
// "Lazy caching only for what never changes" and V1.41's refresh line; threading is the plan's §3.

//! \brief qchem.SlotMap: the project's keyed cache.  It is thread-safe, and comes in two kinds: fixed values, and density-dependent ones.
//! \ingroup qcCommon
//!
//! \anchor SlotMap_usage
//! \par Usage
//! \include Common/examples/SlotMap.C
//!
//! \par The two kinds
//! The kind is part of the type, so the wrong use does not compile:
//!   - \c SlotDiscipline::FillOnce: for a value that depends only on fixed inputs (an integral).  \c GetOrFill builds it on the first ask
//!     and returns the same value from then on.
//!   - \c SlotDiscipline::Refresh: for a value that depends on the density.  It is filled only through the \c RefreshScope that
//!     \c BeginRefresh opens, which first drops the previous density's values.  Everywhere else \c Read reads it, and never builds it.
//!
//! \par What a key, a value and a build function must be
//! These are concepts, so a wrong one is refused where it is written, with the reason:
//!   - the key (\c SlotKey) is a value that \c < orders: not a pointer, whose address is reused after its object dies, and not a floating-point
//!     number, whose NaN matches every other key;
//!   - the value (\c SlotValue) is any object type.  It need not be copyable, but only a map of copyable values can be copied;
//!   - the build function (\c SlotBuilder) returns the value, or something that converts to it.
//!
//! \par Threads
//! The map's lock is held only while a slot is found or created, never while its value is built.  So a build may ask the same map for
//! another key, and different slots are built at the same time.  Two threads that ask for the SAME slot build it once: the second waits.
//! If a build throws, the slot stays empty and the next ask tries again.  A reference handed out stays valid until the map is cleared (by
//! a refresh) or destroyed.
export module qchem.SlotMap;
import std.compat;
import qchem.InstanceToken;

export namespace qchem
{

//! \brief How a \c SlotMap may be filled: lazily for fixed inputs, or only inside a refresh for density-dependent state.  Which is for what: the
//! module page (\ref SlotMap_usage "qchem.SlotMap").
enum class SlotDiscipline
{
    FillOnce,   //!< fixed inputs: built on first ask, never cleared
    Refresh     //!< density-dependent: rebuilt only inside a RefreshScope, read purely otherwise
};

// User 2026-12-27 ("Yes, add them").  Only \c < is asked for, not std::totally_ordered: an Irrep has nothing else.  A pointer INSIDE a tuple or a
// struct key still gets through.
//! \brief What may key a \c SlotMap: a copyable value ordered by \c <, and neither a pointer nor a floating-point number.
template <class K> concept SlotKey = std::copyable<K> && !std::is_pointer_v<K> && !std::is_floating_point_v<K>
    && requires(const K& a, const K& b) { {a<b} -> std::convertible_to<bool>; };

// Nothing here may need V complete: a header names a map of a class it has only declared.  What a value must DO is asked where it is done.
//! \brief What a \c SlotMap may hold: an object type, neither a reference nor \c const (every reader gets it \c const anyway).
template <class V> concept SlotValue = std::is_object_v<V> && std::same_as<V,std::remove_cv_t<V>>;

// "converts", not "constructs": a build that returned 3 for a std::vector<double> used to compile, and stored three zeros.
//! \brief A function that builds a \a V: called with no argument, it returns a \a V or something that converts to one.
template <class F, class V> concept SlotBuilder = std::invocable<F&> && std::convertible_to<std::invoke_result_t<F&>,V>;

//! \brief A function that measures a \a V: called with a <tt>const V&</tt>, it returns a number of bytes.
template <class F, class V> concept SlotMeasure = std::invocable<F&,const V&> && std::convertible_to<std::invoke_result_t<F&,const V&>,size_t>;

//! \brief A keyed cache of \a V: find-or-create under a lock, then a per-slot once-fill, in one of the two disciplines of \c SlotDiscipline.
//! Copyable when \a V is: a copy holds the FILLED values (fresh locks and once-flags), so an owner that is copied keeps its built blocks.
//!
//! \ref SlotMap_usage "Sample"
template <SlotKey Key, SlotValue V, SlotDiscipline D> class SlotMap
{
    struct Slot
    {
        std::once_flag once;
        std::unique_ptr<V> value;    //!< null until filled (a value type need not have an "empty" sentinel)
    };
public:
    SlotMap() = default;
    SlotMap(const SlotMap& o) requires std::copy_constructible<V> {CopyFilled(o);}
    SlotMap& operator=(const SlotMap& o) requires std::copy_constructible<V>
    {
        if (this!=&o) {std::lock_guard<std::mutex> l(itsLock); itsSlots.clear(); CopyFilledLocked(o);}
        return *this;
    }

    //! FillOnce only: the slot for \a key, built by \a make() on the first ask (once, whichever thread asks first).
    template <SlotBuilder<V> F> const V& GetOrFill(const Key& key, F&& make) const requires (D==SlotDiscipline::FillOnce)
    {
        return FillSlot(Node(key), std::forward<F>(make));
    }

    //! A PURE READ: the filled value for \a key, or null if there is none (absent, or not filled yet).  Never builds.
    const V* Read(const Key& key) const
    {
        std::lock_guard<std::mutex> l(itsLock);
        auto it=itsSlots.find(key);
        return it==itsSlots.end() ? nullptr : it->second.value.get();
    }

    //! \brief Refresh only: the one place a density-dependent slot is filled.  Opening it CLEARS the map; while it is open,
    //! \c Fill builds a slot that is not yet filled (so two keys a term folds together are built once).  One refresh at a time.
    class RefreshScope
    {
    public:
        ~RefreshScope() {std::lock_guard<std::mutex> l(itsMap.itsLock); itsMap.itsRefreshing=false;}
        RefreshScope(const RefreshScope&)=delete;
        RefreshScope& operator=(const RefreshScope&)=delete;
        template <SlotBuilder<V> F> const V& Fill(const Key& key, F&& make) const
        {
            return itsMap.FillSlot(itsMap.Node(key), std::forward<F>(make));   // FillSlot is a member: it takes the map lock
        }
    private:
        friend class SlotMap;
        explicit RefreshScope(const SlotMap& m) : itsMap(m) {}
        const SlotMap& itsMap;
    };
    [[nodiscard]] RefreshScope BeginRefresh() const requires (D==SlotDiscipline::Refresh)
    {
        std::lock_guard<std::mutex> l(itsLock);
        if (itsRefreshing) throw std::logic_error("SlotMap: a refresh opened inside another refresh of the same map");
        itsRefreshing=true;
        itsSlots.clear();
        return RefreshScope(*this);
    }

    //! The bytes held by the filled slots, each measured by \a bytesOf(const V&).
    template <SlotMeasure<V> F> size_t Bytes(F&& bytesOf) const
    {
        std::lock_guard<std::mutex> l(itsLock);
        size_t n=0;
        for (const auto& [k,s] : itsSlots) if (s.value) n+=bytesOf(*s.value);
        return n;
    }
    //! Erase every FILLED slot whose key satisfies \a dead(key), and return how many went.  For an owner that KNOWS such a key can never
    //! be asked again (an entry keyed by a dead partner's never-reused serial): nobody can be
    //! building it or holding a reference to it, because any asker would be holding the partner alive.  An unfilled slot is left alone.
    template <std::predicate<const Key&> P> size_t EraseIf(P&& dead) const requires (D==SlotDiscipline::FillOnce)
    {
        std::lock_guard<std::mutex> l(itsLock);
        size_t n=0;
        for (auto it=itsSlots.begin(); it!=itsSlots.end();)
            if (it->second.value && dead(it->first)) {it=itsSlots.erase(it); n++;}
            else ++it;
        return n;
    }
    //! The number of FILLED slots.
    size_t Filled() const
    {
        std::lock_guard<std::mutex> l(itsLock);
        size_t n=0;
        for (const auto& [k,s] : itsSlots) if (s.value) n++;
        return n;
    }

private:
    Slot& Node(const Key& key) const
    {
        std::lock_guard<std::mutex> l(itsLock);
        return itsSlots.try_emplace(key).first->second;
    }
    //! The build runs OUTSIDE the map lock (a nested ask of another slot must not deadlock); only the pointer store takes it,
    //! so a concurrent \c Read of this slot sees null or the finished value, never a half-built one.
    template <SlotBuilder<V> F> const V& FillSlot(Slot& s, F&& make) const
    {
        std::call_once(s.once, [&]
        {
            auto built=std::make_unique<V>(make());
            std::lock_guard<std::mutex> l(itsLock);
            s.value=std::move(built);
        });
        return *s.value;
    }
    void CopyFilled(const SlotMap& o) {std::lock_guard<std::mutex> l(itsLock); CopyFilledLocked(o);}
    void CopyFilledLocked(const SlotMap& o)
    {
        std::lock_guard<std::mutex> lo(o.itsLock);
        for (const auto& [k,s] : o.itsSlots)
            if (s.value)
            {
                Slot& mine=itsSlots.try_emplace(k).first->second;
                std::call_once(mine.once, [&]{mine.value=std::make_unique<V>(*s.value);});
            }
    }

    mutable std::mutex           itsLock;
    mutable std::map<Key,Slot>   itsSlots;
    mutable bool                 itsRefreshing=false;
};

// The integral-cache plan's S2 (doc/IntegralCacheOwnershipPlan.md): a fit basis's metric, its inverse, its charges.
//! \brief ONE cached value, with the same promises as a \c FillOnce \c SlotMap slot: built once on the first ask, whichever thread asks; a
//! build that throws leaves it empty; a copy keeps a built value.
//!
//! \par Usage
//! \snippet Common/examples/SlotMap.C once
//! From \ref SlotMap_usage "the module's sample".
template <SlotValue V> class OnceSlot
{
public:
    //! The value, built by \a make() on the first ask.
    template <SlotBuilder<V> F> const V& GetOrFill(F&& make) const {return itsSlot.GetOrFill(0, std::forward<F>(make));}
    //! The value if built, else null; never builds.
    const V* Read() const {return itsSlot.Read(0);}
    template <SlotMeasure<V> F> size_t Bytes(F&& bytesOf) const {return itsSlot.Bytes(std::forward<F>(bytesOf));}
private:
    SlotMap<int,V,SlotDiscipline::FillOnce> itsSlot;
};

// The integral-cache plan's S3c (user ruling 2026-11-14).  Its first client: a δ fit's Φ_gi=χ_i(r_g) table per orbital block.  Never keyed by
// the partner's address (reused after it dies) or by a content stand-in such as its symmetry: two partners with equal symmetry are still two
// partners, the latent defect S3c removed.  BasisCache frees its ⟨ab|c⟩ slots the same way.
//! \brief A \c FillOnce slot per PARTNER OBJECT, for an owner that caches something about another object it does not own.
//!
//! The key is the partner's \c InstanceToken serial, which is never reused.  Every \c GetOrFill first frees the slots of partners that no
//! longer exist (\c EvictDead); nobody can be building or using such a slot, because anyone who asked for it would hold the partner.
//!
//! \par Usage
//! \snippet Common/examples/SlotMap.C partner
//! From \ref SlotMap_usage "the module's sample".
template <SlotValue V> class InstanceSlotMap
{
public:
    //! The slot for \a partner, built by \a make() on the first ask; dead partners' slots are freed first.
    template <SlotBuilder<V> F> const V& GetOrFill(const InstanceToken& partner, F&& make) const
    {
        EvictDead();
        {
            std::lock_guard<std::mutex> l(itsLock);
            itsAlive.try_emplace(partner.Serial(), partner.Alive());
        }
        return itsSlots.GetOrFill(partner.Serial(), std::forward<F>(make));
    }
    //! Free the slots of every partner that no longer exists; returns how many slots went.
    size_t EvictDead() const
    {
        std::vector<uint64_t> dead;
        {
            std::lock_guard<std::mutex> l(itsLock);
            for (auto it=itsAlive.begin(); it!=itsAlive.end();)
                if (it->second.expired()) {dead.push_back(it->first); it=itsAlive.erase(it);}
                else ++it;
        }
        if (dead.empty()) return 0;
        return itsSlots.EraseIf([&](uint64_t k){for (uint64_t d:dead) if (d==k) return true; return false;});
    }
    //! The number of filled slots (live partners only after an \c EvictDead).
    size_t Filled() const {return itsSlots.Filled();}
    //! The bytes the filled slots hold, each measured by \a bytesOf(const V&).
    template <SlotMeasure<V> F> size_t Bytes(F&& bytesOf) const {return itsSlots.Bytes(std::forward<F>(bytesOf));}

    InstanceSlotMap() = default;
    InstanceSlotMap(const InstanceSlotMap& o) requires std::copy_constructible<V> : itsSlots(o.itsSlots)
        {std::lock_guard<std::mutex> l(o.itsLock); itsAlive=o.itsAlive;}
    InstanceSlotMap& operator=(const InstanceSlotMap&) = delete;

private:
    SlotMap<uint64_t,V,SlotDiscipline::FillOnce>              itsSlots;
    mutable std::mutex                                       itsLock;    //!< itsAlive only, never held across a fill
    mutable std::map<uint64_t,std::weak_ptr<const uint64_t>> itsAlive;
};

} // namespace qchem
