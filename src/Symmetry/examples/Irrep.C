// Blocks named by a spatial symmetry and a spin.
import std;
import qchem.Symmetry.Irrep;
import qchem.Symmetry.Factory;
using namespace qchem;

int main()
{
    const sym_t s = Symmetry::YFactory(0), p = Symmetry::YFactory(1);

    std::map<Irrep, int> electrons;                    // oxygen: 1s2 2s2 2p4, three 2p electrons up and one down
    electrons[Irrep(Spin::Up,   s)] = 2;
    electrons[Irrep(Spin::Down, s)] = 2;
    electrons[Irrep(Spin::Up,   p)] = 3;
    electrons[Irrep(Spin::Down, p)] = 1;

    int total = 0;
    for (const auto& [irrep, n] : electrons)
    {
        std::println("{}: {} electrons, {} orbitals per level", irrep.Label(), n, irrep.GetDegeneracy());
        total += n;
    }
    // A matrix that does not depend on spin has one block for both: its key has no spin.
    const bool same = !(SpatialIrrep(p)<SpatialIrrep(Symmetry::YFactory(1)));
    return total==8 && same && Irrep(Spin::None, p).GetDegeneracy()==6 ? 0 : 1;
}
