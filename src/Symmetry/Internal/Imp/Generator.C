// File: Symmetry/Internal/Imp/Generator.C
module qchem.Symmetry.Internal.Generator;
import std.compat;

namespace qchem::Symmetry
{

Generator Generator::Op(const SymOp& g)                     {Generator r(Kind::Op); r.itsOp=g; return r;}
Generator Generator::Translations(const Matrix3D<double>& A)
{
    if (std::fabs(Determinant(A))==0.0) throw std::invalid_argument("Generator::Translations: the lattice is not full rank");
    Generator r(Kind::Translations); r.itsLattice=A; return r;
}
Generator Generator::FullRotations(const rvec3_t& c)        {Generator r(Kind::FullRotations); r.itsCentre=c; return r;}
Generator Generator::AxialRotations(const rvec3_t& c, const rvec3_t& n)
{
    const double len=std::sqrt(n*n);
    if (len==0.0) throw std::invalid_argument("Generator::AxialRotations: a zero axis");
    Generator r(Kind::AxialRotations); r.itsCentre=c; r.itsAxis=n/len; return r;
}
Generator Generator::SpinRotations(const SpinRotationGroup& s) {Generator r(Kind::SpinRotations); r.itsSpin=s; return r;}

namespace
{
template <class T> const T& Typed(const std::optional<T>& slot, const char* what)
{
    if (!slot) throw std::logic_error(std::string("Generator: asked for its ")+what+" but that realization is not the populated one");
    return *slot;
}
} //anon
SymOp                    Generator::GetOp       () const {return Typed(itsOp,      "op");}
Matrix3D<double>         Generator::GetLattice  () const {return Typed(itsLattice, "lattice");}
rvec3_t                  Generator::GetCentre   () const {return Typed(itsCentre,  "centre");}
rvec3_t                  Generator::GetAxis     () const {return Typed(itsAxis,    "axis");}
const SpinRotationGroup& Generator::GetSpinGroup() const {return Typed(itsSpin,    "spin group");}

} //namespace
