// File:: Symmetry/Imp/Factory.C  Create instances for various symmetry classes.
module qchem.Symmetry.Factory;
import std.compat;
// We want to try hide all these imports from the main code.
import qchem.Symmetry.Atom.Internal.SphericalQNs;
import qchem.Symmetry.Lattice_3D.BlochQN;
import qchem.Symmetry.Internal.Unit;


namespace qchem::Symmetry
{
using namespace Atom::Internal;

sym_t YFactory(size_t l) {return std::make_shared<const Yl>(l);}
sym_t YFactory(size_t l, const ivec_t& mls)
{
    if (mls.size()==0) throw std::invalid_argument("YFactory: an empty set of m is no symmetry (YFactory(l) is every m)");
    return std::make_shared<const Ylm>(l,mls);
}
sym_t ΩFactory(int κ) {return std::make_shared<const Ωκ>(κ);}
sym_t ΩFactory(int κ, const rvec_t& mjs)
{
    if (mjs.size()==0) throw std::invalid_argument("ΩFactory: an empty set of m_j is no symmetry (ΩFactory(κ) is every m_j)");
    return std::make_shared<const Ωκmj>(κ,mjs);
}
sym_t BlochFactory(ivec3_t N, ivec3_t k, double weight, rvec3_t shift)
{
    return sym_t(new Lattice_3D::BlochQN(N,k,weight,shift));
}
sym_t  UnitFactory()
{
    return sym_t(new UnitQN);
}
    
} //namesapce
