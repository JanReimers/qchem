// The k points of a mesh: which have real orbitals, and which differ by a wave vector q.
import std;
import qchem.Symmetry.Lattice_3D.BlochQN;
using namespace qchem;
using namespace qchem::Symmetry::Lattice_3D;

int main()
{
    std::vector<BlochQN> mesh;
    for (int i=0; i<4; i++) mesh.emplace_back(ivec3_t(1,1,4), ivec3_t(0,0,i), 0.25);
    int real = 0;
    for (const BlochQN& k : mesh)
    {
        std::println("k = {}: {}", k.GetLabel(), k.IsReal() ? "real orbitals" : "complex orbitals");
        real += k.IsReal();
    }
    const auto q = mesh[0].CommensurateShifts({1,1,2});       // two steps of 1/2
    if (!q) return 1;
    const bool shifted = mesh[3].IsShiftOf(mesh[1], q.Value()[1]);
    std::println("1/4 + 1/2 is the mesh point 3/4: {}", shifted);

    const auto no = mesh[0].CommensurateShifts({1,1,3});      // steps of 1/3 fall between the k points
    if (!no) std::println("{}", no.Error());
    return real==2 && shifted && !no ? 0 : 1;                 // k = 0 and k = 1/2
}
