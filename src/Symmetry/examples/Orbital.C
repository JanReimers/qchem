// The levels of an atom, sorted.
import std;
import qchem.Symmetry.Orbital;
import qchem.Symmetry.Factory;
using namespace qchem;

int main()
{
    const sym_t s = Symmetry::YFactory(0), p = Symmetry::YFactory(1);
    // n counts the levels of one block from 1; the label adds l, so the first p level reads "2p".
    std::set<Orbital_QNs> levels;
    for (const auto& level : {Orbital_QNs(1, Spin::None, p), Orbital_QNs(2, Spin::None, s), Orbital_QNs(1, Spin::None, s)}) levels.insert(level);

    std::string order;
    for (const Orbital_QNs& level : levels) order += level.Label()+" ";
    std::println("{}", order);                         // block by block, then by n
    return levels.size()==3 && levels.begin()->n==1 ? 0 : 1;
}
