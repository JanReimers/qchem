// File: Hamiltonian/Imp/TermRole.C  The role set's printed form.
module qchem.Hamiltonian.TermRole;

namespace qchem::Hamiltonian
{

std::string ToString(const TermRoles& rs)
{
    std::string out="{";
    for (std::size_t i=0;i<NumTermRoles;i++)
    {
        const TermRole r=static_cast<TermRole>(i);
        if (!rs.Has(r)) continue;
        if (out.size()>1) out+=", ";
        out+=Name(r);
    }
    return out+"}";
}

} //namespace
