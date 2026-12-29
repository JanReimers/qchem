// The character table of C2v, and the rule its rows obey.
import std;
import qchem.Symmetry.Molecule.CharacterTable;
using namespace qchem::Symmetry::Molecule;

int main()
{
    const CharacterTable t = AbelianCharacterTable("C2v");
    for (std::size_t g=0; g<t.nIrreps(); g++)
    {
        std::print("{:<4}", t.irreps[g]);
        for (int chi : t.chi[g]) std::print("{:>3}", chi);
        std::println("");
    }
    // Two different rows are orthogonal, and a row times itself is the number of operations.
    for (const auto& a : t.chi) for (const auto& b : t.chi)
        if (std::inner_product(a.begin(), a.end(), b.begin(), 0)!=(&a==&b ? int(t.order()) : 0)) return 1;
    return IsAbelianGroupName("D2h") && !IsAbelianGroupName("Td") ? 0 : 1;
}
