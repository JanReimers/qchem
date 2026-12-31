// File: Symmetry/Molecule/Imp/LMultipletRep.C  The factory functions.
module qchem.Symmetry.Molecule.LMultipletRep;
import std.compat;
import qchem.Symmetry.Molecule.Internal.LMultipletRep;

namespace qchem::Symmetry::Molecule
{

lrep_t CartesianRepFactory(const std::vector<Math::Monomial>& functions) {return std::make_shared<const CartesianLMultipletRep>(functions);}
lrep_t SphericalRepFactory(const Math::HarmonicC2S& functions)           {return std::make_shared<const SphericalLMultipletRep>(functions);}
lrep_t SphericalRepFactory(int l)                                        {return SphericalRepFactory(Math::SphericalLMultiplet(l));}

} //namespace
