// File: BasisSet/Internal/Imp/CacheSlot.C  A block's slot in its parent's cache.
module qchem.BasisSet.Internal.CacheSlot;
import std.compat;

namespace qchem::BasisSet
{

bool CacheSlot::SharesCacheWith(const CacheSlot& other) const
{
    return &other.Cache()==&Cache();
}


} //namespace
