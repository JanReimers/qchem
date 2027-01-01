// File: BasisSet/Gaussian/Point/Imp/SymmetryAdaptedBasisSet.C
// Molecule-general: builds one SymmetryAdapted_IBS per irrep block from functions already sorted.
// No basis-set coupling -- the basis-specific SymmetryAdapt(rawBasis,cl) factory lives in each tree.
module qchem.BasisSet.Gaussian.Point.SymmetryAdaptedBasisSet;
import std.compat;
import qchem.Symmetry.Molecule.Irrep;     // Gaussian::Irrep (the labelled point-group irrep symmetry)
import qchem.BasisSet.Internal.SymmetryAdapted_IBS;

namespace qchem::BasisSet::Gaussian
{

SymmetryAdaptedBasisSet::SymmetryAdaptedBasisSet(const ::qchem::BasisSet::Orbital_1E_IBS<double>* raw,
                                                 ReadOnly<rsmat_t> rawS, ReadOnly<rsmat_t> rawT,
                                                 const Symmetry::Molecule::SortingGroup& group, const Symmetry::IrrepBlocks<double>& sorted)
{
    for (const auto& [i, irrep] : std::views::enumerate(group.Irreps()))
    {
        if (irrep.partners!=1)
            throw std::logic_error("SymmetryAdaptedBasisSet: irrep "+irrep.name+" of "+group.Name()+" has "+std::to_string(irrep.partners)+" partners, and a block holds one");
        const Symmetry::IrrepColumns<double>& columns=sorted.Columns(i);
        if (columns.NumFunctions()==0) continue;        // an irrep without functions in this basis
        sym_t sym(new Symmetry::Molecule::Irrep(irrep.name, i, group.Name(), irrep.partners));
        this->Insert(new ::qchem::BasisSet::SymmetryAdapted_IBS(this->BlockCache(), raw, rawS, rawT, columns, irrep.name, sym, group.KeepsTheBlocks()));
    }
}

SymmetryAdaptedBasisSet_DFT::SymmetryAdaptedBasisSet_DFT(const ::qchem::BasisSet::Orbital_1E_IBS<double>* raw, ReadOnly<rsmat_t> rawS,
                                                         ReadOnly<rsmat_t> rawT, const Symmetry::Molecule::SortingGroup& group, const Symmetry::IrrepBlocks<double>& sorted,
                                                         const ::qchem::BasisSet::BasisSet_DFT<double>& rawDFT)
    : SymmetryAdaptedBasisSet(raw, std::move(rawS), std::move(rawT), group, sorted)
    , itsRawDFT(rawDFT)
{}
rFIT_CD_ABS* SymmetryAdaptedBasisSet_DFT::CreateCDFitBasisSet(const Structure* cl, const FitRecipe_CD& recipe) const
{
    return itsRawDFT.CreateCDFitBasisSet(cl, recipe);
}
rFIT_SF_ABS* SymmetryAdaptedBasisSet_DFT::MakeLineageVxcFit(const Structure* cl, const FitRecipe_Vxc& recipe) const
{
    return itsRawDFT.CreateVxcFitBasisSet(cl, VxcFit::Auxiliary, recipe);
}

} //namespace
