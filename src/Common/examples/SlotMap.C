// The project's two kinds of cache: values that never change, and values rebuilt for each new density.
import std;
import qchem.SlotMap;
import qchem.InstanceToken;

using Block = std::vector<double>;

class Term
{
public:
    // Never changes: built on the first ask, by whichever thread asks first, and kept.
    const Block& Overlap(const std::string& block) const
    {
        return itsOverlap.GetOrFill(block, [&]{ itsBuilds++; return Block{1.0, 0.5}; });
    }
    // Depends on the density: built here and nowhere else.
    void RefreshForDensity(double density)
    {
        const auto refresh = itsFock.BeginRefresh();                         // drops the previous density's blocks
        for (const std::string block : {"s", "p"}) refresh.Fill(block, [&]{ return Block{density, 2*density}; });
    }
    // Everyone else only reads: null when no refresh has built that block.
    const Block* Fock(const std::string& block) const {return itsFock.Read(block);}

    int Builds() const {return itsBuilds;}
private:
    qchem::SlotMap<std::string, Block, qchem::SlotDiscipline::FillOnce> itsOverlap;
    qchem::SlotMap<std::string, Block, qchem::SlotDiscipline::Refresh>  itsFock;
    mutable std::atomic<int> itsBuilds = 0;
};

//! [once]
class FitBasis
{
public:
    const Block& Charges() const {return itsCharge.GetOrFill([]{ return Block{0.25}; });}
    const qchem::InstanceToken& Instance() const {return itsInstance;}
private:
    qchem::OnceSlot<Block> itsCharge;                                       // one value, not a map of them
    qchem::InstanceToken    itsInstance;
};
//! [once]

int main()
{
    Term term;
    term.Overlap("s");
    term.Overlap("s");                                                       // the same matrix again, not rebuilt
    const bool empty = term.Fock("s") == nullptr;
    term.RefreshForDensity(3.0);

    //! [partner]
    const qchem::InstanceSlotMap<Block> projectors;                         // one slot per PARTNER object
    {
        const FitBasis partner;
        projectors.GetOrFill(partner.Instance(), [&]{ return partner.Charges(); });
    }
    const std::size_t freed = projectors.EvictDead();                        // the partner is gone, and so is its slot
    //! [partner]

    return term.Builds() == 1 && empty && (*term.Fock("p"))[1] == 6.0 && freed == 1 ? 0 : 1;
}
