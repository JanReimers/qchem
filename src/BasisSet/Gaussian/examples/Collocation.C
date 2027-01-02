// The density of two electrons in one s function per cell, on the raster of a crystal: its integral is the trace of D times S.
import std;
import qchem.BasisSet.Gaussian.Lattice.Collocation;
import qchem.BasisSet.Gaussian.Lattice.LatticeScreener;
import qchem.BasisSet.Gaussian.Lattice.LatticeSums;
import qchem.BasisSet.Gaussian.MnD_Engine;
import qchem.BasisSet.Gaussian.PG_Cart;
import qchem.BasisSet.BasisCache;
import qchem.Structure;
import qchem.UnitCell;
import qchem.Types;
import qchem.Blaze;
using namespace qchem;
using namespace qchem::BasisSet::Gaussian;

int main()
{
    const UnitCell cell(Matrix3D<double>(8.0,0.0,0.0, 0.0,8.0,0.0, 0.0,0.0,8.0));   // lengths in bohr
    Molecule site;
    site.Insert(Site{1, rvec3_t(4,4,4)});
    const PG_Cart::Orbital_IBS block(std::make_shared<BasisSet::BasisCache>(), MakeMnD_Engine(), rvec_t{0.25}, 0, &site);   // one s function
    const Collocation collocation(block);   // a Cartesian block in a run holds its own

    chmat_t D(1);
    D(0,0) = 2.0;
    const auto gamma = [](const ivec3_t&) {return dcmplx(1.0);};
    const ivec3_t N(32,32,32);   // one raster, good for 78 Ha; a box ends where the product falls below the density tolerance
    const std::vector<rvec_t> rho = collocation.CollocateDensity(D, gamma, cell, {N}, {78.0}, GeometryOnlyScreener(collocation.kDensityEps()));
    double electrons = 0.0;
    for (double r : rho[0]) electrons += r*512.0/(32*32*32);   // the cell's volume per point

    LatticeSums sums(block.Functions(), MakeMnD_Engine().ForLattice());
    sums.BindScreen(1e-12);
    const double expected = 2.0*std::real(dcmplx(sums.Overlap(gamma, cell)(0,0)));
    std::cout << "electrons on the raster: " << electrons << ", trace of D S: " << expected << "\n";
    return std::abs(electrons-expected) < 1e-7 ? 0 : 1;
}
