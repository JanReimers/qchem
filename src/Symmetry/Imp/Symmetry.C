module qchem.Symmetry;
import std.compat;
namespace qchem::Symmetry
{

void ExactShift::Unkeyable(double s)
{
    std::ostringstream os; os<<std::setprecision(17)<<"ExactShift: a Bloch mesh shift must be finite to be a key; got "<<s;
    throw std::invalid_argument(os.str());
}

std::string Symmetry::IndexSpace() const
{
    const IndexSpaceKey k=Space();
    std::ostringstream os;
    switch (k.family)
    {
        case Family::Unit:            return "Unit";
        case Family::PointGroup:      os<<"PointGroup #"<<k.group; return os.str();
        case Family::Spherical:       return "Spherical";
        case Family::SphericalSpinor: return "SphericalSpinor";
        case Family::Bloch:
            os<<std::setprecision(17)<<"Bloch N=("<<k.N[0]<<","<<k.N[1]<<","<<k.N[2]<<") shift=("
              <<k.shift[0].value<<","<<k.shift[1].value<<","<<k.shift[2].value<<")";
            return os.str();
    }
    throw std::logic_error("Symmetry::IndexSpace: an IndexSpaceKey with an unknown family");
}

std::string Symmetry::GetLabel() const
{
    std::ostringstream os;
    Write(os);
    return os.str();
}

} //namespace