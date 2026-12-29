// The k points a simple cubic crystal needs out of a 4x4x4 mesh.
import std;
import qchem.Symmetry.Lattice_3D.BZReduction;
import qchem.Symmetry.Lattice_3D.SpaceGroup;
using namespace qchem;
using namespace qchem::Symmetry::Lattice_3D;

int main()
{
    const Matrix3D<double> cube(6,0,0, 0,6,0, 0,0,6);
    const SpaceGroup group = SpaceGroup::DetectWithin(cube, {{84, {0,0,0}}}, 1e-4);

    const IBZMesh mesh = ReduceToIBZ({4,4,4}, {0,0,0}, group.ReciprocalPointOps());
    std::println("{} k points instead of {}", mesh.points.size(), mesh.FullSize());

    // The mean over the mesh of a band shaped like the crystal, from the few points and from all.
    const auto band = [](const rvec3_t& k)
    {
        const double t = 2*std::numbers::pi;
        return std::pow(std::cos(t*k.x)+std::cos(t*k.y)+std::cos(t*k.z), 2);
    };
    double few = 0, all = 0;
    for (const IBZPoint& p : mesh.points) few += p.weight*band(p.k);
    for (int x=0; x<4; x++) for (int y=0; y<4; y++) for (int z=0; z<4; z++) all += band({x/4.0, y/4.0, z/4.0})/64;
    std::println("mean {:.12f} and {:.12f}", few, all);
    return mesh.points.size()==10 && std::abs(few-all)<1e-12 && std::abs(mesh.WeightSum()-1)<1e-12 ? 0 : 1;
}
