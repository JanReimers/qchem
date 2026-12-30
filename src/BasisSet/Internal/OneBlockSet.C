// File: BasisSet/Internal/OneBlockSet.C  A fit basis's 3-centre tables serve ONE set of orbital blocks: a block of another set is refused.
//! \file BasisSet/Internal/OneBlockSet.C
//! \brief A fit basis's 3-centre tables serve ONE set of orbital blocks: a block of another set is refused.
//! \ingroup qcBasisSet
//
// V-DFT-BASISSET stage B (user 2026-12-30, "Approve.").  The tables are to belong to the orbital basis SET, looked up by spatial irrep, so a
// block of another set under the same label must not be served: its density would be contracted against another geometry's or another basis's
// functions.  Until the tables move there, a fit made a second table for such a block without a word; this makes the case visible.
export module qchem.BasisSet.Internal.OneBlockSet;
import std.compat;
import qchem.InstanceToken;
import qchem.Symmetry.Irrep;

export namespace qchem::BasisSet
{

//! \brief What a fit basis remembers of the orbital blocks its tables were built from: one block instance per spatial irrep.
//!
//! IrrepBasisSetImp is the one implementer; the two places a 3-centre table is handed out (CachedFit3C, DeltaFit_IBS) ask it.
class OneBlockSet
{
public:
    OneBlockSet() = default;
    OneBlockSet(const OneBlockSet&) : OneBlockSet() {}           // a copied fit basis is a new one: it has served nobody yet
    OneBlockSet& operator=(const OneBlockSet&) = delete;
    virtual ~OneBlockSet() = default;

    //! The first block of a spatial irrep is remembered; another instance under the same irrep THROWS (\a fitName names the fit in the message).
    void RequireSameSet(const sym_t& irrep, const InstanceToken& block, const std::string& fitName) const
    {
        std::lock_guard<std::mutex> l(itsLock);
        const auto [it,isNew]=itsBlocks.try_emplace(SpatialIrrep(irrep), block.Serial());
        if (!isNew && it->second!=block.Serial())
            throw std::logic_error(std::format("the 3-centre tables of the fit basis '{}' were built from another basis set's block of irrep {} "
                                               "(block #{}, asked for #{}): one fitter serves one orbital basis set", fitName, SpatialIrrep(irrep).Label(),
                                               it->second, block.Serial()));
    }
private:
    mutable std::mutex                       itsLock;
    mutable std::map<SpatialIrrep, uint64_t> itsBlocks;
};

} //namespace
