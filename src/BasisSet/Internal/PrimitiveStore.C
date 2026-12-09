// File: BasisSet/Internal/PrimitiveStore.C  The primitive-level caches of ONE owner: charge distributions Ω, RNLM tables, Hermite3 blocks.
//
// doc/IntegralCacheOwnershipPlan.md S5 (user rulings 1 and 4, 2026-11-12; controller rulings 2026-11-14 on the two open choices):
//   - It belongs to an OWNER and dies with it.  A basis set's BasisCache holds one for its blocks (the within-geometry reuse: Ω across
//     irreps and quartets of one point, §4), and a fill whose keys reach outside its owner (a lattice image term, a block × fit 3-centre
//     fill on the per-component kernels) makes a scratch one on the stack and drops it at scope end.  That replaces the old process-wide
//     Cache2 "PG.Omega" / "PG.RNLM" / Cache3 "PG.H3" and the size-0 GeometryCacheBudget that kept them O(1) on the lattice paths.
//   - So the parent's store only ever holds keys over the parent's OWN primitives (plus what a fill puts in its scratch): nothing needs a
//     sweep.  A key is the primitive's CONTENT, interned PER STORE (lane S, ExponentSet S2, 2026-12-09): the exact bits of its exponent,
//     its centre and its L map to a dense index that lives and dies with this store (KeyOf).  So equal primitives in ONE owner share
//     every entry -- the contractions of one exponent set at one l, the copies a symmetry block or an irrep makes, the same lattice image
//     met twice in one fill -- and two owners never share one (each interns its own).  It replaces the process-wide atomic serial that
//     every PrimGaussian and Ω took at construction: a copy minted a fresh serial, so none of the above shared anything.
//     A key carries L because the RNLM tables do not share across l: Boys F_j is built by DOWNWARD recursion from F_jmax (AuxillaryFJ),
//     so an RNLM built to a higher L has different low entries in the last bits.  Exact bits, not a tolerance: two equal keys are
//     bit-equal inputs, so a shared entry is the number the unshared build gave (bit-identical by construction).
//     A pair (Ω) takes its key from NewKey() at insert, from the same per-store counter, so an RNLM keyed (Ω key, primitive key) or
//     (Ω key, Ω key) never collides.  An Ω therefore only means something in the store it was built in: the lookups that take an Ω
//     check that (OwnedBy), and throw on a foreign one.
//   - It is reached EXPLICITLY: every M&D kernel that looks something up takes the store as a parameter (controller ruling (A)), so which
//     owner a lookup lands in is visible at the call, never a hidden rule.
//
// THREADING (plan §3, option c): single-thread by contract.  Only a fill's serial prepass touches a store (the threaded group kernels
// receive the Ω they need as a PrimitivePairTable built before the parallel region).  In an asserts-live build every access checks that
// no other thread is inside the same store.
module;
#include <cassert>
export module qchem.BasisSet.Internal.PrimitiveStore;
import std.compat;
export import qchem.BasisSet.Internal.Cache2;
export import qchem.BasisSet.Internal.Cache3;

export namespace qchem::BasisSet
{

class PrimitiveStore
{
public:
    PrimitiveStore() = default;
    PrimitiveStore(const PrimitiveStore&)            = delete;   // owned by one owner; a copy would be a second owner of the same keys
    PrimitiveStore& operator=(const PrimitiveStore&) = delete;

    //! RAII proof that the caller is the only thread inside this store (checked only where asserts are live).
    class Use
    {
    public:
        explicit Use(const PrimitiveStore& s) : itsStore(s)
        {
#ifndef NDEBUG
            const std::thread::id me=std::this_thread::get_id();
            std::thread::id none;
            if (!itsStore.itsUser.compare_exchange_strong(none, me)) assert(none==me && "PrimitiveStore used by two threads at once");
            else itsOwned=true;
#endif
        }
        ~Use()
        {
#ifndef NDEBUG
            if (itsOwned) itsStore.itsUser.store(std::thread::id());
#endif
        }
        Use(const Use&)=delete; Use& operator=(const Use&)=delete;
    private:
        [[maybe_unused]] const PrimitiveStore& itsStore;   // read only by the owner-thread check (NDEBUG drops it)
        [[maybe_unused]] bool itsOwned=false;
    };

    const Cache2& Omega() const [[clang::lifetimebound]] {return itsΩ;}      //!< Ω of a primitive pair, keyed (serial a, serial b)
    const Cache2& RNLM () const [[clang::lifetimebound]] {return itsRNLM;}   //!< the 3/4-centre RNLM, keyed (Ω serial, primitive or Ω serial)
    const Cache3& H3   () const [[clang::lifetimebound]] {return itsH3;}     //!< the 3-centre Hermite block, keyed by the primitive triple's serials

    size_t RAMsize() const {return itsΩ.RAMsize()+itsRNLM.RAMsize()+itsH3.RAMsize()+NumPrimitiveKeys()*(sizeof(Content)+3*sizeof(size_t));}

    //! The per-store key of a primitive: its exponent, centre and L compared BIT FOR BIT (an index dense in this store, never reused while
    //! it lives).  Thread-safe (the irreps of one parent fill their Fock blocks in parallel on one store, see Cache2's lock).
    size_t KeyOf(double alpha, double x, double y, double z, int L) const;
    //! A fresh key from the same counter KeyOf draws on: an Ω's identity in this store's RNLM cache.
    size_t NewKey() const {return itsNextKey++;}
    //! Is \a s this store?  CLIENT: the RNLM lookups, which take an Ω whose key means something only in the store that built it.
    bool   Is(const PrimitiveStore& s) const {return &s==this;}
    size_t NumPrimitiveKeys() const;   //!< how many distinct primitives this store has interned (a census, for the tests)

private:
    //! A primitive's content as exact bits: the intern key.  (Doubles compared as bits, so -0.0 and 0.0 are two keys: a cache MISS at
    //! worst, never a wrong hit.)
    struct Content
    {
        std::uint64_t a, x, y, z; int L;
        bool operator==(const Content&) const = default;
    };
    struct ContentHash { size_t operator()(const Content& c) const; };

    Cache2 itsΩ, itsRNLM;
    Cache3 itsH3;
    mutable std::unordered_map<Content,size_t,ContentHash> itsKeys;
    mutable std::shared_mutex  itsKeysMutex;
    mutable std::atomic<size_t> itsNextKey{0};
    mutable std::atomic<std::thread::id> itsUser{};
};

} // namespace qchem::BasisSet
