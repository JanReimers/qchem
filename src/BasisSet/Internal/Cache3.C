// File: Cache3.C  Cache object based on three unsigned integer indices.
//! \file BasisSet/Internal/Cache3.C
//! \brief Cache object based on three unsigned integer indices.
//! \ingroup qcBasisSet
//
// The 3-index sibling of Cache2/Cache4.  For molecules it caches the 3-centre Hermite block
// (GaussianH3) used by the DFT Overlap3C path, keyed by the primitive triple -- the analogue of
// Cache2 (2-centre Ω) and Cache4 (4-index atomic Slater Rk).  As with those, the string RadialType
// key is paid once (in the global cache) and the three indices are integers descended by
// loop_1/loop_2/loop_3 so the inner loop is a single-index lookup.
export module qchem.BasisSet.Internal.Cache3;
import std.compat;

namespace qchem {


export class Cache3; //fwd

export class Cache3_Client
{
public:
    virtual ~Cache3_Client() {};
    virtual std::string RadialType() const=0;
    virtual Cache3*     MakeCache3() const=0;
};

export class Cacheable3
{
public:
    virtual ~Cacheable3() {};
    virtual bool   isSupported(const Cache3_Client*) const=0;
    virtual size_t RAMsize() const=0;
};

export class Cache3
{
public:
    virtual ~Cache3();
    virtual void Register(Cache3_Client*);     //base body erases unsupported; subclass may extend

    // Facade form: re-entrant find-or-make on (i1,i2,i3).  const because the storage is mutable.  make is a
    // TEMPLATE parameter (not std::function) so the hot, ~all-hits path builds no wrapper (see Cache2::get).
    //
    // THREAD-SAFE, as Cache2::get (lane B 2026-12-12, OOD row "The MnD geometry caches ... thread-safe ONLY by the serial-phase rule"): a
    // hit takes the SHARED lock; a miss builds the entry with NO lock held, then takes the EXCLUSIVE lock and checks again, so two threads
    // that missed the same key keep ONE entry and the loser's is discarded.  An entry is a pure function of its key, so which thread's copy
    // is kept never changes a number.  std::map nodes never move on insert, so the returned reference stays valid until Clear / Register
    // (which must not run beside a get).  Until 2026-12-12 this form took no lock.  The store is shared by every worker of the per-block
    // threaded Fock assembly, which TSan caught building a static term (Ven -> findΩ, Cache2) concurrently (2026-12-02).  No suite path was
    // seen reaching findH3 from two threads (TSan weekly 2026-12-09, 0 races at 4 threads), but nothing kept one from it.
    template <class Make>
    const Cacheable3& get(size_t i1, size_t i2, size_t i3, Make&& make) const
    {
        ++itsLookups;
        {
            std::shared_lock read(itsMutex);
            if (auto a=cache.find(i1); a!=cache.end())
                if (auto b=a->second.find(i2); b!=a->second.end())
                    if (auto it=b->second.find(i3); it!=b->second.end()) return *it->second;
        }
        std::unique_ptr<const Cacheable3> made(make());
        std::unique_lock write(itsMutex);
        auto [it,inserted] = cache[i1][i2].try_emplace(i3, std::move(made));   // try_emplace leaves `made` alone when the key is already there
        if (inserted) ++itsInserts;
        return *it->second;
    }


    // Descent form: loop_1/loop_2 descend, loop_3 returns/creates via Create.
    void                      loop_1(size_t i1) const;
    void                      loop_2(size_t i2) const;
    virtual const Cacheable3* loop_3(size_t i3) const;

    virtual size_t            RAMsize() const;
    virtual const Cacheable3* Create(size_t i1,size_t i2,size_t i3) const; //default: unused by facade

    //! Drop every stored entry (stats stay cumulative) -- see Cache2::Clear (the lattice-scope bound).
    void Clear() const {std::unique_lock write(itsMutex); cache.clear(); i1_cache=nullptr; i2_cache=nullptr;}

    // Hit/miss stats (see Cache2).  Report takes the cache's name (its RadialType key).
    size_t Lookups() const {return itsLookups;}
    size_t Inserts() const {return itsInserts;}
    void   Report(std::ostream&, const std::string& name) const;
private:

    typedef std::map<size_t,std::unique_ptr<const Cacheable3>> cache_3;
    typedef std::map<size_t,cache_3> cache_2;
    typedef std::map<size_t,cache_2> cache_t;

    mutable cache_t  cache;
    mutable cache_2* i1_cache;
    mutable cache_3* i2_cache;
    mutable size_t   i1,i2,i3; //Current indexes (the loop_1/2/3 descent form: single-threaded, the lock does not cover it)
    mutable std::atomic<size_t> itsLookups=0, itsInserts=0; //hit/miss stats
    // The lock of the facade form get() and Clear() (as Cache2's): a plain per-cache member, never a static.  Its owner (a PrimitiveStore,
    // one per basis-set owner) is shared by the threads of one fill, which is exactly what it serializes.
    mutable std::shared_mutex itsMutex;
};

} // namespace qchem