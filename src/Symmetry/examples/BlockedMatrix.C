// The number of electrons from a density matrix D and the overlap S, block by block.
import std;
import qchem.Symmetry.BlockedMatrix;
import qchem.Symmetry.Factory;
using namespace qchem;

int main()
{
    const sym_t s = Symmetry::YFactory(0), p = Symmetry::YFactory(1);
    auto diagonal = [](std::initializer_list<double> d)
    {
        hmat_t<double> m(d.size());
        for (std::size_t i=0; const double x : d) {m(i,i) = x; i++;}
        return m;
    };

    BlockedMatrix D;                                                     // one block per symmetry AND spin
    D.Of<double>()[Irrep(Spin::Up,   s)] = diagonal({1, 1});
    D.Of<double>()[Irrep(Spin::Down, s)] = diagonal({1, 1});
    D.Of<double>()[Irrep(Spin::Up,   p)] = diagonal({3});
    D.Of<double>()[Irrep(Spin::Down, p)] = diagonal({1});

    SpatialBlockedMatrix S;                                              // the overlap does not depend on spin
    S.Of<double>()[SpatialIrrep(s)] = diagonal({1, 1});
    S.Of<double>()[SpatialIrrep(p)] = diagonal({1});

    std::println("{} electrons in {} blocks", Tr(D, S), D.size());

    bool refused = false;
    try                           {D.Of<double>()[Irrep(Spin::Up, s)] = diagonal({1, 1, 1});}
    catch (const std::logic_error&) {refused = true;}                    // a block keeps its size
    return std::abs(Tr(D, S)-8)<1e-12 && refused ? 0 : 1;
}
