// Labels from different families as the keys of one map.
import std;
import qchem.Symmetry;
import qchem.Symmetry.Factory;
using namespace qchem;

int main()
{
    // p orbitals of an atom, and a k point of a crystal: both have the index 1, in two different index spaces.
    const sym_t p = Symmetry::YFactory(1);
    const sym_t k = Symmetry::BlochFactory({1,1,2}, {0,0,1}, 0.5);

    SymMap<std::string> table;                        // ordered by what the label says, never by its address
    for (const sym_t& s : {p, k, Symmetry::YFactory(1)})
        table[s] = std::format("{} in the space \"{}\", {} partner(s)", s->GetLabel(), s->IndexSpace(), s->GetDegeneracy());
    for (const auto& text : std::views::values(table)) std::println("{}", text);

    return table.size()==2 && Symmetry::Compare(*p, *Symmetry::YFactory(1))==0 && Symmetry::Compare(*p, *k)!=0 ? 0 : 1;
}
