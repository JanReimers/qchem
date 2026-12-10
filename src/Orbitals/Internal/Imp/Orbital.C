// File: OrbitalIMp.C  Non template part of hte Orbital implemtaton.
module;
#include <cassert>
module qchem.Orbitals.Internal.OrbitalImp;
import std.compat;
import qchem.Symmetry;

namespace qchem::Orbitals
{

OrbitalImp::OrbitalImp(double e, const Orbital_QNs& qns)
    : itsEigenEnergy(e)
    , itsOccupation       (0)
    , itsQNs(qns)
{};

OrbitalImp::OrbitalImp()
    : itsOccupation       (0)
{};

double OrbitalImp::GetEigenEnergy() const
{
    return itsEigenEnergy;
}

Orbital_QNs OrbitalImp::GetQNs() const
{
    return itsQNs;
}

std::string OrbitalImp::GetLabel() const
{
    std::ostringstream oss;
    oss << GetQNs();
    std::string s(oss.str());
    return s;
}

int OrbitalImp::GetDegeneracy() const
{
    return itsQNs.GetDegeneracy();
}

double OrbitalImp::GetOccupation() const
{
    return itsOccupation;
}

bool OrbitalImp::IsOccupied() const
{
    return itsOccupation>0;
}

void OrbitalImp::Empty()
{
    itsOccupation=0;
}

double OrbitalImp::TakeElectrons(double n)
{
    assert(n>=0);
    double g=GetDegeneracy();
    itsOccupation=std::min(g,n);
    return n-itsOccupation;
}

void OrbitalImp::SetOccupation(double occ)
{
    // The whole level, degeneracy*f.  f is in [0,1] for integer, Fermi-Dirac and Gaussian fills; Methfessel-Paxton and cold smearing leave
    // that range (qchem.Smearing), MEASURED extremes on y in [-8,8]: MP order 1..5 [-0.035,1.035] .. [-0.070,1.070], cold [0,1.083].  The
    // deck refuses MP order > 5 (scf.smearing.order), so [-0.1, 1.1] holds every fill a deck can state.
    assert(occ>=-0.1*GetDegeneracy()-1e-12);
    assert(occ<=1.1*GetDegeneracy()+1e-12);
    itsOccupation=occ;
}


std::ostream& OrbitalImp::Write(std::ostream& os) const
{
    return os << itsQNs;
}

} //namespace