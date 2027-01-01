// The operations that a file lists for copper: what they do to its one atom.
import std;
import qchem.Symmetry.Lattice_3D.ListedOperations;
using namespace qchem;
using namespace qchem::Symmetry;
using Lattice_3D::ListedOperations;

int main()
{
    const double a = 6.83;                                                           // copper, bohr
    const rmat3_t cube(a,0,0, 0,a,0, 0,0,a);
    const auto read = ListedOperations::Read({"x,y,z", "x,1/2+y,1/2+z", "1/2+x,y,1/2+z", "1/2+x,1/2+y,z", "-x,-y,-z", "-y,x,z"});
    if (!read) {std::println("{}", read.Error()); return 1;}
    const ListedOperations& listed = read.Value();

    const std::vector<rvec3_t> places = listed.Places({0,0,0}, cube, 1e-3);          // the four atoms of the cube
    std::println("{} atoms in the cell, which holds {} primitive cells", places.size(), 1+listed.Centrings().size());

    const auto crystal = StructureSymmetry::Detect(cube, std::vector<int>(places.size(), 29), places, 1e-3);
    const Lattice_3D::RotationComparison rotations = listed.CompareRotations(cube, *crystal, cube);
    std::println("{} rotations listed, {} found in the crystal", rotations.listed, rotations.detected);

    std::println("{}", ListedOperations::Read({"x,y,z", "x,y"}).Error());              // a text that is no operation
    return places.size()==4 && rotations.allFound && !rotations.Agree() ? 0 : 1;
}
