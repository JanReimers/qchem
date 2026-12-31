// File: BasisSet/Gaussian/Point/PG_Spherical/Imp/Orbital_IBS.C  The exact Hartree energy of a density on spherical Gaussians.
module qchem.BasisSet.Gaussian.Point.PG_Spherical;
import std.compat;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Internal.HermiteDensity;   // the exact Hartree energy of a D

namespace qchem::BasisSet::Gaussian::PG_Spherical
{

bool Orbital_IBS::CanExpandHartree() const
{
    return Cart::HermiteDensity::Holds(Functions());
}
std::shared_ptr<const ::qchem::BasisSet::HartreeExpansion<double>> Orbital_IBS::MakeHartreeExpansion() const
{
    return std::make_shared<const Cart::HermiteDensity>(Functions());
}

} //namespace
