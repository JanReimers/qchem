// The overlap matrix of two s functions in a crystal, at two k points.
import std;
import qchem.BasisSet.Gaussian.Lattice.LatticeSums;
import qchem.BasisSet.Gaussian.MnD_Engine;
import qchem.UnitCell;
import qchem.Types;
using namespace qchem;
using namespace qchem::BasisSet::Gaussian;

int main()
{
    const UnitCell cell(Matrix3D<double>(8.0,0.0,0.0, 0.0,8.0,0.0, 0.0,0.0,8.0));   // lengths in bohr
    const double a = 0.25, norm = std::pow(2*a/std::numbers::pi, 0.75);
    const FunctionList functions({{{0,0,0}, {a}, {norm}, 0, {{0,0,0}}, {}, {1.0}}, {{4,4,4}, {a}, {norm}, 0, {{0,0,0}}, {}, {1.0}}});

    // The engine is the caller's choice; the sums only know the group of integrals they need.
    LatticeSums sums(functions, MakeMnD_Engine().latticeOneElectron);
    sums.BindScreen(1e-12);   // an image is left out when its integral is below this

    auto phase = [](double kx) {return [kx](const ivec3_t& n) {return std::polar(1.0, 2*std::numbers::pi*kx*n.x);};};   // k along x, in fractions
    const chmat_t atGamma = sums.Overlap(phase(0.0), cell), atEdge = sums.Overlap(phase(0.5), cell);                    // the integrals are computed once
    std::cout << "S(0,1) at Gamma: " << dcmplx(atGamma(0,1)) << ", at the zone edge: " << dcmplx(atEdge(0,1)) << "\n";

    // At the edge the eight equal neighbours cancel in pairs.
    const double neighbour = std::exp(-a/2*48);   // one of them, 4 sqrt(3) bohr away
    return std::abs(dcmplx(atGamma(0,1)) - 8*neighbour) < 1e-4*neighbour*8 && std::abs(dcmplx(atEdge(0,1))) < 1e-12 ? 0 : 1;
}
