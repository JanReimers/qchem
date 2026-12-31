// The k points a simple cubic crystal needs out of a 4x4x4 mesh.
import std;
import qchem.Symmetry.Lattice_3D.IBZMesh;
import qchem.Symmetry.StructureSymmetry;
using namespace qchem;

int main()
{
    const rmat3_t cube{6,0,0, 0,6,0, 0,0,6};
    std::vector<Symmetry::SymOp> turnsAndMirrors;                                   // the 48 that take a cube into itself: which axis goes where, with which sign
    for (const std::array<int,3>& to : {std::array{0,1,2}, {0,2,1}, {1,0,2}, {1,2,0}, {2,0,1}, {2,1,0}})
        for (int sign=0; sign<8; sign++)
        {
            rmat3_t W{0,0,0, 0,0,0, 0,0,0};
            for (int i=0; i<3; i++) W(i,to[i]) = (sign>>i)&1 ? -1 : 1;
            turnsAndMirrors.push_back({W, {}});
        }
    const auto crystal = Symmetry::StructureSymmetry::Detect(cube, {84}, {{0,0,0}}, turnsAndMirrors, 1e-6);
    if (!crystal) {std::println("{}", crystal.Error()); return 1;}

    const Symmetry::Lattice_3D::IBZMesh mesh = (*crystal)->IrreducibleKPoints({4,4,4}, {0,0,0});
    std::println("{} k points instead of {}", mesh.points.size(), mesh.FullSize());

    // The mean over the mesh of a band shaped like the crystal, from the few points and from all.
    const auto band = [](const rvec3_t& k)
    {
        const double t = 2*std::numbers::pi;
        return std::pow(std::cos(t*k.x)+std::cos(t*k.y)+std::cos(t*k.z), 2);
    };
    double few = 0, all = 0;
    for (const Symmetry::Lattice_3D::IBZPoint& p : mesh.points) few += p.weight*band(p.k);
    for (int x=0; x<4; x++) for (int y=0; y<4; y++) for (int z=0; z<4; z++) all += band({x/4.0, y/4.0, z/4.0})/64;
    std::println("mean {:.12f} and {:.12f}", few, all);
    return mesh.points.size()==10 && std::abs(few-all)<1e-12 && std::abs(mesh.WeightSum()-1)<1e-12 ? 0 : 1;
}
