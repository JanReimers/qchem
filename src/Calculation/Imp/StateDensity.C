// File: Calculation/Imp/StateDensity.C  DensityOnBlocks: the density on a run's blocks (see the interface).
module qchem.StateDensity;
import std.compat;
import qchem.Types;

namespace qchem
{

template <class T> std::unique_ptr<ChargeDensity::tBlocked_CD<T>>
DensityOnBlocks(const BlockedMatrix& D, const std::vector<StateBlock>& blocks, std::shared_ptr<const Symmetry::StarGroup> group,
                const ChargeDensity::DensityMaker& maker, const std::string& who)
{
    auto cd=std::make_unique<ChargeDensity::tBlocked_CD<T>>(std::move(group));
    for (const StateBlock& b : blocks)
    {
        if (!D.Has(b.irrep) || D.IsReal(b.irrep)!=bool(b.real))
            throw std::logic_error(who+": the density has no "+(b.real ? "real" : "complex")+" block for irrep "+b.irrep.Label()+" of this basis");
        if (b.real)
        {
            const ReadOnly<hmat_t<double>> d=std::as_const(D).Of<double>()[b.irrep];
            if (d.Ref().rows()!=b.n()) throw std::logic_error(who+": the density's block for irrep "+b.irrep.Label()+" is not this basis block's size");
            cd->Insert(maker.Make<double>(d.Ref(), b.real, b.Overlap<double>(), b.irrep), b.irrep);
        }
        else if constexpr (std::is_same_v<T,dcmplx>)
        {
            const ReadOnly<hmat_t<dcmplx>> d=std::as_const(D).Of<dcmplx>()[b.irrep];
            if (d.Ref().rows()!=b.n()) throw std::logic_error(who+": the density's block for irrep "+b.irrep.Label()+" is not this basis block's size");
            cd->Insert(maker.Make<dcmplx>(d.Ref(), b.cplx, b.Overlap<dcmplx>(), b.irrep), b.irrep);
        }
        else
            throw std::logic_error(who+": a complex block (irrep "+b.irrep.Label()+") in a real-typed density");
    }
    if (D.size()!=blocks.size()) throw std::logic_error(who+": the density has more blocks than this basis");
    return cd;
}
template std::unique_ptr<ChargeDensity::tBlocked_CD<double>> DensityOnBlocks<double>(const BlockedMatrix&, const std::vector<StateBlock>&,
    std::shared_ptr<const Symmetry::StarGroup>, const ChargeDensity::DensityMaker&, const std::string&);
template std::unique_ptr<ChargeDensity::tBlocked_CD<dcmplx>> DensityOnBlocks<dcmplx>(const BlockedMatrix&, const std::vector<StateBlock>&,
    std::shared_ptr<const Symmetry::StarGroup>, const ChargeDensity::DensityMaker&, const std::string&);

} //namespace qchem
