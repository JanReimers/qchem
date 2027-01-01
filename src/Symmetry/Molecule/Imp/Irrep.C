// File: Symmetry/Molecule/Imp/Irrep.C
module qchem.Symmetry.Molecule.Irrep;
import std.compat;

namespace qchem::Symmetry::Molecule {

//! \brief A number for each finite point group, different for different groups.
//!
//! The groups that are not of a series come first.  A group of a series has 16 n plus its kind.  C2 and the others of order 2 and 4 that the first list holds keep the small numbers.
static int PointGroupId(std::string_view symbol)
{
    constexpr std::array<std::string_view,15> single{"C1","Cs","Ci","C2","C2v","C2h","D2","D2h", "T","Th","Td","O","Oh","I","Ih"};
    for (auto [i,g] : std::views::enumerate(single)) if (g==symbol) return int(i);

    constexpr std::array<std::string_view,7> kinds{"C","Cv","Ch","D","Dh","Dd","S"};   // without the order, which stands after the first letter
    const char* const end=symbol.data()+symbol.size();
    int n=0;
    if (symbol.size()>1)
        if (const auto [rest, bad]=std::from_chars(symbol.data()+1, end, n); bad==std::errc() && n>1)
        {
            const std::string kind=std::string(1,symbol.front())+std::string(rest, end);
            for (auto [i,k] : std::views::enumerate(kinds)) if (k==kind) return 16*n+int(i);
        }
    throw std::invalid_argument("Molecule::Irrep: '"+std::string(symbol)+"' is not a finite point group");
}

Irrep::Irrep(const std::string& label, size_t index, const std::string& group, size_t partners)
    : itsLabel(label), itsIndex(index), itsGroup(group), itsGroupId(PointGroupId(group)), itsPartners(partners) {}

} // namespace qchem::Symmetry::Molecule
