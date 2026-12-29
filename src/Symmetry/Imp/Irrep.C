// File: Irrep.C  Combine Symmetry with Spin.
module qchem.Symmetry.Irrep;
import std.compat;

namespace qchem {

constexpr size_t kSpinStates=3;   // up, down and none: the radix that puts the spin into SequenceIndex

Irrep::Irrep(Spin _ms,const sym_t& _sym)
    : ms(_ms)
    , sym(_sym)
{
    if (!sym) throw std::logic_error("Irrep: a null spatial symmetry");
}
Irrep::~Irrep() {}
size_t Irrep::SequenceIndex() const {return sym->SequenceIndex()*kSpinStates+qchem::SequenceIndex(ms);}
size_t Irrep::GetDegeneracy() const
{
    return sym->GetDegeneracy()*qchem::GetDegeneracy(ms);
}

SpatialIrrep::SpatialIrrep(sym_t s) : sym(std::move(s))
{
    if (!sym) throw std::logic_error("SpatialIrrep: a null spatial symmetry");
}
std::string SpatialIrrep::Label() const {return sym->GetLabel();}

std::string Irrep::Label() const
{
    std::string s=sym->GetLabel();
    if (IsPolarized(ms)) s+=SpinLabel(ms);
    return s;
}

    

} // namespace qchem