// The labels of a molecule's blocks.
import std;
import qchem.Symmetry.Molecule.Irrep;
using namespace qchem;

int main()
{
    std::set<sym_t, SymmetryOrder> labels;
    auto add = [&](std::string name, std::size_t index, std::string group, std::size_t partners) {labels.insert(std::make_shared<Symmetry::Molecule::Irrep>(name, index, group, partners));};
    for (const auto& [i, name] : std::views::enumerate(std::array{"A1", "A2", "B1", "B2"})) add(name, i, "C2v", 1);
    add("A1", 0, "C3v", 1);
    add("A2", 1, "C3v", 1);
    add("E",  2, "C3v", 2);
    for (const sym_t& s : labels) std::println("{:<4} of {}: {} equal level(s)", s->GetLabel(), s->IndexSpace(), s->GetDegeneracy());
    return labels.size()==7 ? 0 : 1;                 // the first irrep of C2v is not the first irrep of C3v
}
