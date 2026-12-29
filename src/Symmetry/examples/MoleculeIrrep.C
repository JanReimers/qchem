// The labels of a molecule's blocks.
import std;
import qchem.Symmetry.Molecule.Irrep;
import qchem.Symmetry.Molecule.CharacterTable;
using namespace qchem;

int main()
{
    std::set<sym_t, SymmetryOrder> labels;
    for (const std::string group : {"C2v", "C2h"})
    {
        const auto table = Symmetry::Molecule::AbelianCharacterTable(group);
        for (std::size_t i=0; i<table.nIrreps(); i++) labels.insert(std::make_shared<Symmetry::Molecule::Irrep>(table.irreps[i], i, group));
    }
    for (const sym_t& s : labels) std::println("{:<4} of {}", s->GetLabel(), s->IndexSpace());
    return labels.size()==8 ? 0 : 1;                 // the first irrep of C2v is not the first irrep of C2h
}
