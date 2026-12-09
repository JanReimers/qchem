// File: BasisSet/Internal/Imp/PrimitiveStore.C  The per-store content keys of the primitives (bodies; the interface carries the design).
module qchem.BasisSet.Internal.PrimitiveStore;
import std.compat;

namespace qchem::BasisSet
{

size_t PrimitiveStore::ContentHash::operator()(const Content& c) const
{
    // A boost-style combine over the five words: the keys are exact, so the hash only has to spread them.
    size_t h=std::hash<std::uint64_t>()(c.a);
    auto mix=[&h](std::uint64_t v){ h ^= std::hash<std::uint64_t>()(v) + 0x9e3779b97f4a7c15ull + (h<<6) + (h>>2); };
    mix(c.x); mix(c.y); mix(c.z); mix(std::uint64_t(c.L));
    return h;
}

size_t PrimitiveStore::KeyOf(double alpha, double x, double y, double z, int L) const
{
    const Content c{std::bit_cast<std::uint64_t>(alpha), std::bit_cast<std::uint64_t>(x), std::bit_cast<std::uint64_t>(y),
                    std::bit_cast<std::uint64_t>(z), L};
    {
        std::shared_lock read(itsKeysMutex);
        if (auto it=itsKeys.find(c); it!=itsKeys.end()) return it->second;
    }
    std::unique_lock write(itsKeysMutex);
    auto [it,inserted]=itsKeys.try_emplace(c, 0);
    if (inserted) it->second=itsNextKey++;
    return it->second;
}

size_t PrimitiveStore::NumPrimitiveKeys() const
{
    std::shared_lock read(itsKeysMutex);
    return itsKeys.size();
}

} // namespace qchem::BasisSet
