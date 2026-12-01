// File: Symmetry/Molecule/Imp/Irrep.C
module qchem.Symmetry.Molecule.Irrep;
import std.compat;

namespace qchem::Symmetry::Molecule {

std::ostream& Irrep::Write(std::ostream& os) const
{
    return os << itsLabel;
}

} // namespace qchem::Symmetry::Molecule