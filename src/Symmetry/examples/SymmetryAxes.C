// The axes of a tilted water molecule, and what its operations do along them.
import std;
import qchem.Symmetry.Molecule.AbelianGroup;
import qchem.Symmetry.Molecule.SymmetryAxes;
using namespace qchem::Symmetry::Molecule;

int main()
{
    // The molecule's own axis is tilted from z by 30 degrees, in the plane of the atoms.
    const double c = std::cos(std::numbers::pi/6), s = std::sin(std::numbers::pi/6);
    auto place = [&](double y, double z) {return rvec3_t(0, c*y+s*z, -s*y+c*z);};
    const std::vector<SymPoint> water{{8, place(0,0.12)}, {1, place(1.43,-0.98)}, {1, place(-1.43,-0.98)}};    // bohr

    const AbelianGroup group = BuildAbelianGroup(water, 1e-4);
    const auto found = SymmetryAxes::Detect(water, group.ops);
    if (!found) {std::println("{}", found.Error()); return 1;}
    const SymmetryAxes& axes = *found;
    for (int j=0; j<3; j++) std::println("axis {}: ({:.3f} {:.3f} {:.3f})", j, axes.Axes()(0,j), axes.Axes()(1,j), axes.Axes()(2,j));
    for (std::size_t k=0; k<group.ops.size(); k++)
        std::println("{:4s} multiplies the coordinates by {:2.0f} {:2.0f} {:2.0f}", group.table.opTags[k], axes.Signs(k)(0,0), axes.Signs(k)(1,1), axes.Signs(k)(2,2));
    std::println("the atoms have the symmetry to better than 1e-12 bohr: {}", axes.LargestMiss()<1e-12);
    return axes.LargestMiss()<1e-12 && std::abs(axes.Axes()(1,2)-s)<1e-12 ? 0 : 1;
}
