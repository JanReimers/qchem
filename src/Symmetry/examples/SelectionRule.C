// Which blocks a perturbation couples: one without a wave vector, and one with it.
import std;
import qchem.Symmetry.SelectionRule;
import qchem.Symmetry.Factory;
import qchem.Symmetry.Lattice_3D.BlochQN;
using namespace qchem;

int main()
{
    std::vector<sym_t> k;                                                    // four k points in a row
    for (int i=0; i<4; i++) k.push_back(Symmetry::BlochFactory({1,1,4}, {0,0,i}, 0.25));

    const Symmetry::Invariant uniform;                                       // couples a block to itself
    const auto shifts = Symmetry::Lattice_3D::CommensurateShifts(*k[0], {1,1,2});   // q = 0 and q = 1/2
    if (!shifts) return 1;

    std::vector<std::pair<int,int>> pairs;
    for (int i=0; i<4; i++) for (int j=0; j<4; j++)
    {
        if (uniform.Couples(*k[i], *k[j])!=(i==j)) return 1;
        if (shifts.Value()[1].Couples(*k[j], *k[i])) pairs.push_back({i, j});
    }
    for (auto [i, j] : pairs) std::println("q = 1/2 takes k = {}/4 to k = {}/4", i, j);
    return pairs==std::vector<std::pair<int,int>>{{0,2},{1,3},{2,0},{3,1}} ? 0 : 1;
}
