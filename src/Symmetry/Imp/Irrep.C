// File: Irrep.C  Combine Symmetry with Spin.
module;
#include <cassert>
module qchem.Symmetry.Irrep;
import std.compat;
import qchem.Streamable;
import qchem.Strings;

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

std::ostream& Irrep::Write(std::ostream& os) const
{
    return os  << (*sym) << spins[static_cast<int>(ms)];
}

SpatialIrrep::SpatialIrrep(sym_t s) : sym(std::move(s))
{
    if (!sym) throw std::logic_error("SpatialIrrep: a null spatial symmetry");
}
std::string SpatialIrrep::Label() const
{
    std::ostringstream os; os << (*sym);
    return os.str();
}

std::string Irrep::Label() const
{
    std::ostringstream os; os << (*sym);
    if (ms!=Spin::None) os << spins[static_cast<int>(ms)];
    return os.str();
}

    

} // namespace qchem