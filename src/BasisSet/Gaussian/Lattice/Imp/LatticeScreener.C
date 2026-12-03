// File: BasisSet/Gaussian/Lattice/Imp/LatticeScreener.C  The one builder of a run's collocation screener.
module qchem.BasisSet.Gaussian.Lattice.LatticeScreener;
import std.compat;

namespace qchem::BasisSet::Gaussian
{

std::shared_ptr<const LatticeScreener> MakeLatticeScreener(bool dAware, double floor)
{
    if (dAware) return std::make_shared<const DAwareScreener>(floor);
    return std::make_shared<const GeometryOnlyScreener>(floor);
}

}
