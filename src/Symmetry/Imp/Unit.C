module qchem.Symmetry.Unit;
import std.compat;

namespace qchem {

UnitQN::UnitQN()
{};


size_t UnitQN::GetDegeneracy() const
{
    return 1;
}


std::ostream& UnitQN::Write(std::ostream& os) const
{
    return os << "No Symmetry";
}


} // namespace qchem