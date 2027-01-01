// The axes of a tilted water molecule, and what its operations do along them.
import std;
import qchem.Symmetry.Molecule.SortingGroup;
import qchem.Symmetry.Molecule.SymmetryAxes;
using namespace qchem::Symmetry::Molecule;

int main()
{
    // The molecule's own axis is tilted from z by 30 degrees, in the plane of the atoms.
    const double c = std::cos(std::numbers::pi/6), s = std::sin(std::numbers::pi/6);
    auto place = [&](double y, double z) {return rvec3_t(0, c*y+s*z, -s*y+c*z);};
    const std::vector<int>      Z{8, 1, 1};
    const std::vector<rvec3_t>  R{place(0,0.12), place(1.43,-0.98), place(-1.43,-0.98)};    // bohr

    const SortingGroup group = SortingGroup::Detect(Z, R, 1e-4);
    const auto found = SymmetryAxes::Detect(Z, R, *group.Symmetry());
    if (!found) {std::println("{}", found.Error()); return 1;}
    const SymmetryAxes& axes = *found;
    for (int j=0; j<3; j++) std::println("axis {}: ({:.3f} {:.3f} {:.3f})", j, axes.Axes()(0,j), axes.Axes()(1,j), axes.Axes()(2,j));
    const auto operations = OperationsOnAxes(group.Name(), group.AxisZ(), group.AxisX());    // in the group's order
    for (std::size_t k=0; k<operations.size(); k++)
        std::println("{:4s} multiplies the coordinates by {:2.0f} {:2.0f} {:2.0f}", operations[k].name, axes.Signs(k)(0,0), axes.Signs(k)(1,1), axes.Signs(k)(2,2));
    std::println("the atoms have the symmetry to better than 1e-12 bohr: {}", axes.LargestMiss()<1e-12);
    return axes.LargestMiss()<1e-12 && std::abs(axes.Axes()(1,2)-s)<1e-12 ? 0 : 1;
}
