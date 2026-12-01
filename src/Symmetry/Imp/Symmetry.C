module qchem.Symmetry;
import std.compat;
namespace qchem::Symmetry
{

std::string Symmetry::GetLabel() const
{
    std::ostringstream os;
    Write(os);
    return os.str();
}

} //namespace