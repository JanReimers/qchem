// A crystal operation on Bloch orbitals: where it sends k, and the phase it brings.
import std;
import qchem.Symmetry.Lattice_3D.BlochOperationRep;
import qchem.Symmetry.Molecule.CartesianRep;
using namespace qchem;
using namespace qchem::Symmetry::Lattice_3D;

int main()
{
    // One s function at the fractional position (0, 0, 1/4) of a cubic cell.
    const double a = 6;
    const Matrix3D<double> cell(a,0,0, 0,a,0, 0,0,a);
    const auto s = std::make_shared<Symmetry::Molecule::CartesianLMultipletRep>(std::vector<Symmetry::Molecule::IVec3>{{0,0,0}});
    const std::vector<Symmetry::Molecule::AoLMultiplet> basis{{.lMultipletType=0, .center={0,0,a/4}, .norm={1.0}, .offset=0, .rep=s, .exponents={}, .coefficients={}}};

    // z -> 1/2 - z leaves the function in its place; z -> -1/2 - z puts it one cell lower.
    const Matrix3D<double> down(1,0,0, 0,1,0, 0,0,-1);
    const Symmetry::SymOp stays{down, {0,0,0.5}}, moves{down, {0,0,-0.5}};

    const rvec3_t k(0, 0, 0.125), image = ImageOfK(stays, k);
    std::println("k = {} goes to {}", k.z, image.z);
    const auto M0 = BuildBlochOperationRep(basis, cell, stays, k), M1 = BuildBlochOperationRep(basis, cell, moves, k);
    std::println("phases ({:.4f}, {:.4f}) and ({:.4f}, {:.4f})", M0(0,0).real(), M0(0,0).imag(), M1(0,0).real(), M1(0,0).imag());

    const dcmplx expected = std::polar(1.0, -2*std::numbers::pi*image.z*(-1));    // e^{-2 pi i k'.t}, t = one cell down
    return image.z==-0.125 && std::abs(M0(0,0)-1.0)<1e-12 && std::abs(M1(0,0)-expected)<1e-12 ? 0 : 1;
}
