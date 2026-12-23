// File: BasisSet/Internal/CacheSlot.C  A block's way into its PARENT's cache (the cached Gets read through it: Internal/CachedIntegrals.C).
//! \file BasisSet/Internal/CacheSlot.C
//! \brief A block's way into its PARENT's cache (the cached Gets read through it: Internal/CachedIntegrals.C).
//! \ingroup qcBasisSet
//
// D-BASISCACHE-FANIN (the user's ruling 2026-11-18, option (a): "IrrepBasisSetImp has historically been (almost) everything except
// integrals").  The public faces used to declare Cache() / CacheIndex() on IrrepBasisSet_IDs, and that one protected pair forced
// `import qchem.BasisSet.BasisCache` (with ERI4, Cache4, PrimitiveStore and Cache2 behind it) into a face 381 TUs import.  The faces now
// declare only the cached Gets (a fit set's Overlap, Overlap3C, Repulsion3C, RestMass; an orbital block's S and T are its basis's, Q1 2026-12-13), pure virtual; the cache access lives here, Internal,
// and the Cached* mixins implement the Gets through it.  A family lists the mixin beside the family mixin that supplies the matching Make*.
export module qchem.BasisSet.Internal.CacheSlot;
import std.compat;
export import qchem.BasisSet.BasisCache;
export import qchem.BasisSet.IrrepBasisSet;

export namespace qchem::BasisSet
{

//! \brief A block's slot in its parent's cache: the cache itself and this block's index in it.  Data free; IrrepBasisSetImp is the one
//! implementer (it holds the cache handed to every block at construction, doc/IntegralCacheOwnershipPlan.md S3a).
//!
//! Every member is PROTECTED: only a block's own cached accessors read through it.  Inherit it `protected virtual`, listed BEFORE the
//! public faces (CLAUDE.md, the cross-cast trap: a non-public base listed after a public face can make a cross-cast return null).
class CacheSlot
{
protected:
    virtual ~CacheSlot() = default;
    virtual const BasisCache& Cache     () const=0;
    virtual size_t            CacheIndex() const=0;
    //! Is \a other a block of the SAME parent (one cache)?  CLIENT: an ERI4 pair, which a cache stores only between two blocks of one
    //! parent and refuses otherwise.
    bool SharesCacheWith(const CacheSlot& other) const;
};


} //namespace
