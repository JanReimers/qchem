// File: BasisSet/Gaussian/Lattice/Imp/SeparablePPStore.C  The run's shared KB channel matrices (see the interface).
module qchem.BasisSet.Gaussian.Lattice.SeparablePPStore;
import std.compat;

namespace qchem::BasisSet::Gaussian
{

SeparablePPStore::Slot& SeparablePPStore::SlotFor(const Key& k)
{
    ++itsAsks;
    std::lock_guard<std::mutex> lock(itsMutex);
    auto& p=itsSlots[k];
    if (!p) p=std::make_unique<Slot>();
    return *p;
}

void SeparablePPStore::Check(const Channels& ch, const Key& k, size_t n)
{
    for (const auto& [l,m] : ch)
        if (m.rows()!=n || m.columns()!=n)
            throw std::logic_error("SeparablePPStore: the stored KB channel l="+std::to_string(l)+" for block '"+k.block+"' is "
                                   +std::to_string(m.rows())+" x "+std::to_string(m.columns())+", the asking block has "+std::to_string(n)
                                   +" functions (a key collision: a store handed to a basis over another molecular basis or geometry)");
}

} // namespace qchem::BasisSet::Gaussian
