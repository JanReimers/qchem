// Ask an integral engine for the matrices over a small basis and for its density-fit integrals, through one handle for each group.
import std;
import qchem.BasisSet.Gaussian.MnD_Engine;
import qchem.Types;
using namespace qchem::BasisSet::Gaussian;

int main()
{
    // One normalized s function on each of two centres, 1.4 bohr apart.
    const double a = 0.5, norm = std::pow(2*a/std::numbers::pi, 0.75);
    const auto   s = [&](double z) {return FunctionList::Input{{0.0, 0.0, z}, {a}, {1.0}, 0, {{0,0,0}}, {}, {norm}};};
    const FunctionList basis({s(0.0), s(1.4)});

    // The engine is chosen in one place.  What uses it is given the handles it needs, and a missing one is null.
    const IntegralHandles integrals = MakeMnD_Engine();
    const PairTable       pairs     = MakePairTable();   // shared by all blocks of one basis set
    for (const auto& [group, engine] : integrals.Engines()) std::cout << GroupName(group) << ": " << engine << "\n";

    const auto   S     = Provided(integrals.oneElectron, "the example").Overlap(basis, pairs);   // throws, naming the group, when there is none
    const double exact = std::exp(-a/2*1.4*1.4);
    std::cout << "<1|2> = " << S(0,1) << ", exact " << exact << "\n";

    const auto T = Provided(integrals.threeCentre, "the example").Coulomb3C(basis, pairs, basis);
    std::cout << T.dense.size() << " matrices (ab|f), one per fit function, l up to " << integrals.MaxCoulombFitL() << "\n";

    return std::abs(S(0,0) - 1.0) < 1e-12 && std::abs(S(0,1) - exact) < 1e-12 && T.dense.size() == 2 ? 0 : 1;
}
