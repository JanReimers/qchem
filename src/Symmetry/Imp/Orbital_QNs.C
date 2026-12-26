module qchem.Symmetry.Orbital;
import std.compat;

namespace qchem {

Orbital_QNs::Orbital_QNs(size_t _n, Spin _ms,const sym_t& _sym)
: Irrep(_ms,_sym), n(_n)
{}

Orbital_QNs::Orbital_QNs(size_t _n, const Irrep& irr)
: Irrep(irr), n(_n)
{}

Orbital_QNs::~Orbital_QNs()
{
}
std::string Orbital_QNs::Label() const {return std::to_string(n)+Irrep::Label();}

} // namespace qchem