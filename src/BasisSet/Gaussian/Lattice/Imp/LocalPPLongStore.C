// File: BasisSet/Gaussian/Lattice/Imp/LocalPPLongStore.C  the point's shared V_loc long matrices (GridOwnershipDesign S3).
module qchem.BasisSet.Gaussian.Lattice.LocalPPLongStore;
import std.compat;

namespace qchem::BasisSet::Gaussian
{

LocalPPLongStore::Slot& LocalPPLongStore::SlotFor(const Key& k)
{
    ++itsAsks;
    std::lock_guard<std::mutex> lock(itsMutex);
    auto& p=itsSlots[k];
    if (!p) p=std::make_unique<Slot>();
    return *p;
}

void LocalPPLongStore::Check(const chmat_t& m, const Key& k, size_t n)
{
    if (m.rows()!=n || m.columns()!=n)
        throw std::logic_error("LocalPPLongStore: the stored V_loc long matrix for block '"+k.block+"' is "+std::to_string(m.rows())+" x "
                               +std::to_string(m.columns())+", the asking block has "+std::to_string(n)+" functions (a key collision: a store "
                               "handed to a basis over another molecular basis or geometry)");
}

} // namespace qchem::BasisSet::Gaussian
