// File: RestMass.C  Reast mass c^2 term for the Dirac hamiltonian.
module;
#include <cassert>

module qchem.Hamiltonian.Internal.Terms;
import std.compat;
import qchem.ChargeDensity;
import qchem.Energy;
import qchem.Constants;
import qchem.Blaze;
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

namespace qchem::Hamiltonian
{

rsmat_t RestMass::MakeMatrix(const robs_t* bs,const Spin&) const
{
    static const double f=-2.0*c_light*c_light;
    // std::cout << "Rest mass/c^2=" << bs->GetRestMass() << std::endl;
    auto sbs=&RequireFace<orkbbs_t>(bs, "RestMass", "basis "+bs->GetID(), "state a Dirac (RKB) basis for a relativistic model");
    return f*sbs->RestMass();
}

void RestMass::GetEnergy(EnergyBreakdown& te,const rDM_CD* cd) const
{
    const double e=cd->DM_Contract(this);
    te.Add("RestMass", e, EnergyRole::RestMass, e);   // linear
}

std::ostream& RestMass::Write(std::ostream& os) const
{
    os << "   Rest mass (beta-alpha)*c^2" << std::endl;
    return os;
}


} //namespace
