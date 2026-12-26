// File: Irrep.C  Combine Symmetry with Spin.
module;
#include <cassert>
module qchem.Symmetry.Irrep;
import std.compat;

namespace qchem {

const size_t Irrep::ms_max=3; //three states Up/Down and None.

Irrep::Irrep(Spin _ms,const sym_t& _sym) 
    : ms(_ms)
    , sym(_sym) 
{
    assert(sym);
}



Irrep::~Irrep()
{
   
}
size_t Irrep::SequenceIndex() const
{
    assert(qchem::SequenceIndex(ms)<ms_max);
    size_t is=sym->SequenceIndex();
    return is*ms_max+qchem::SequenceIndex(ms);
}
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