// A screw axis of a crystal, applied to a point and multiplied by itself.
import std;
import qchem.Symmetry.SymOp;
using namespace qchem;

int main()
{
    // Turn by 180 degrees about c and move half a cell along it (fractional coordinates).
    const Symmetry::SymOp screw{Matrix3D<double>(-1,0,0, 0,-1,0, 0,0,1), {0,0,0.5}};
    const Symmetry::SymOp identity{Matrix3D<double>(1,0,0, 0,1,0, 0,0,1), {0,0,0}};

    const rvec3_t image = screw.W*rvec3_t(0.1, 0.2, 0.3)+screw.tau;
    std::println("(0.1, 0.2, 0.3) goes to ({:.1f}, {:.1f}, {:.1f})", image.x, image.y, image.z);

    const Symmetry::SymOp twice = Symmetry::Compose(screw, screw);      // a full turn, and one whole cell along c
    std::println("twice: no rotation left, and a move by {} along c", twice.tau.z);
    return Symmetry::SameModLattice(twice, identity, 1e-12, 1e-12) && twice.tau.z==1.0 ? 0 : 1;
}
