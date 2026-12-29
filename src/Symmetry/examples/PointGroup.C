// The point group of ammonia, and the part of it that sorts the orbitals.
import std;
import qchem.Symmetry.Molecule.PointGroup;
using namespace qchem;
using namespace qchem::Symmetry::Molecule;

int main()
{
    const double r = 1.77, down = -0.72;                          // bohr
    std::vector<SymPoint> ammonia{{7, {0,0,0}}};                  // atomic number and position
    for (int i=0; i<3; i++)
    {
        const double angle = 2*std::numbers::pi*i/3;
        ammonia.push_back({1, {r*std::cos(angle), r*std::sin(angle), down}});
    }
    const PointGroup g = DetectPointGroup(ammonia, 1e-4);
    std::println("{}: {} operations, a {}-fold axis, {} mirror planes", g.symbol, g.order, g.principalOrder, g.nSigma);
    std::println("orbitals are sorted by its subgroup {}", g.abelian);

    // One operation, tested by itself: a third of a turn about z.
    const bool holds = IsSymmetryOf(Op::Cn({0,0,1}, 3), ammonia, Centroid(ammonia), 1e-4);
    return g.symbol=="C3v" && g.order==6 && g.abelian=="Cs" && holds ? 0 : 1;
}
