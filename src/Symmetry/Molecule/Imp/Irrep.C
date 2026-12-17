// File: Symmetry/Molecule/Imp/Irrep.C
module qchem.Symmetry.Molecule.Irrep;
import std.compat;

namespace qchem::Symmetry::Molecule {

int PointGroupId(std::string_view symbol)
{
    for (auto [i,g] : std::views::enumerate(AbelianGroupSymbols)) if (g==symbol) return int(i);
    throw std::invalid_argument("Molecule::PointGroupId: '"+std::string(symbol)+"' is not an abelian point group (C1 Cs Ci C2 C2v C2h D2 D2h)");
}

std::ostream& Irrep::Write(std::ostream& os) const
{
    return os << itsLabel;
}

} // namespace qchem::Symmetry::Molecule