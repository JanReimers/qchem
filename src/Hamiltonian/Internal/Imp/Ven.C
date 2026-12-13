// File: Ven.C  Electron-Nuclear potential.
module;
#include <cassert>

module qchem.Hamiltonian.Internal.Terms;
import std.compat;
import qchem.Energy;
import qchem.ChargeDensity;

namespace qchem::Hamiltonian
{

Ven::Ven(const st_t& st, std::shared_ptr<NuclearShare> nuclear)
    : rStatic_HT_Imp()
    , theStructure(st)
    , itsNuclear(nuclear ? std::move(nuclear) : std::make_shared<NuclearShare>())
{
    assert(st->GetNumAtoms()>0);
};


void Ven::BuildBlocks(const rbs_t* bs, const ρ*) const
{
    if (!bs) return;   // an energy evaluation hands no basis: nothing to build (the run's first Fock refresh did)
    NuclearShare& n=*itsNuclear;
    std::call_once(n.once, [&]{n.V=bs->MakeNuclear(*theStructure); n.basis=bs; n.structure=theStructure.get();});
    if (n.basis!=bs || n.structure!=theStructure.get())
        throw std::logic_error("Ven::BuildBlocks: the handed-in nuclear share was filled for another "+std::string(n.basis!=bs ? "basis" : "structure")
                               +" -- a share is handed only to the Hamiltonians of one run point (one basis, one structure)");
}

ReadOnly<hmat_t<double>> Ven::GetMatrix(const robs_t* bs, const Spin&) const
{
    assert(bs);
    if (itsNuclear->V.empty())
        throw std::logic_error("Ven::GetMatrix before its BuildBlocks: call tHamiltonian::RefreshForDensity(bs, cd) with the run's basis "
                               "first (the nuclear matrix is built once, for the whole basis)");
    return itsNuclear->V.Of<double>()[SpatialIrrep(bs->GetSymt())];
}

rsmat_t Ven::MakeMatrix(const robs_t* bs,const Spin& s) const
{
    return GetMatrix(bs, s).Ref();
}

void Ven::GetEnergy(EnergyBreakdown& te,const rDM_CD* cd) const
{
    const double e=cd->DM_Contract(this);
    te.Add("Een", e, EnergyRole::Potential, e);   // linear
}

std::ostream& Ven::Write(std::ostream& os) const
{
    os << "    Nuclear-electron potential Zi/|Ri-r| with " << theStructure->GetNumAtoms() << " atoms." << std::endl;
    return os;
}


} //namespace
