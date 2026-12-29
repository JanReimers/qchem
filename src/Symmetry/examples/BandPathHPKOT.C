// The usual band path of silicon.
import std;
import qchem.Symmetry.Lattice_3D.BandPathHPKOT;
using namespace qchem;
using namespace qchem::Symmetry::Lattice_3D;

int main()
{
    const double h = 10.26/2;                                             // bohr
    const Matrix3D<double> cell(0,h,h, h,0,h, h,h,0);
    const auto spglib = MakeSpglibIdentifier();
    const auto silicon = spglib->Identify(cell, {{14, {0,0,0}}, {14, {0.25,0.25,0.25}}}, 1e-5);
    if (!silicon) return 1;

    const auto path = MakeHPKOTPath(silicon.Value(), *spglib, 1e-5);
    if (!path) {std::println("{}", path.Error()); return 1;}
    std::println("{}, lattice {}", path.Value().international, path.Value().extendedBravais);
    for (const auto& [from, to] : path.Value().segments) std::print("{}-{} ", from, to);
    const rvec3_t X = path.Value().Point("X");
    std::println("\nX is at ({}, {}, {})", X.x, X.y, X.z);
    return path.Value().segments.front()==std::pair<std::string,std::string>{"Γ", "X"} && norm(path.Value().Point("Γ"))==0 ? 0 : 1;
}
