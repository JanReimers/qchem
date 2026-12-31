module qchem.Symmetry.Internal.Unit;
import std.compat;

namespace qchem {

UnitQN::UnitQN()
{};


size_t UnitQN::GetDegeneracy() const
{
    return 1;
}


std::string UnitQN::GetLabel() const {return "No Symmetry";}


} // namespace qchem