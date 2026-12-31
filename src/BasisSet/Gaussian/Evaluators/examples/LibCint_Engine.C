// Run a basis set's four-centre integrals on libcint and everything else on our own engine.
import std;
import qchem.BasisSet.Gaussian.LibCint_Engine;
import qchem.BasisSet.Gaussian.MnD_Engine;
import qchem.Types;
using namespace qchem::BasisSet::Gaussian;

int main()
{
    const IntegralHandles ours = MakeMnD_Engine(), libcint = MakeLibCint_Engine();
    IntegralHandles integrals = ours;
    integrals.Take(IntegralGroup::FourCentre, libcint);
    for (const auto& [group, engine] : integrals.Engines()) std::cout << GroupName(group) << ": " << engine << "\n";

    // Both engines return the same functions in the same order, so their numbers can be compared one by one.
    const double a = 0.5, norm = std::pow(2*a/std::numbers::pi, 0.75);
    const FunctionList basis({{{0.0, 0.0, 0.0}, {a}, {1.0}, 0, {{0,0,0}}, {}, {norm}}, {{0.0, 0.0, 1.4}, {a}, {1.0}, 0, {{0,0,0}}, {}, {norm}}});
    const double x = integrals.fourCentre->Coulomb4C(basis, MakePairTable(), {0,1})(0,0,1,1);
    const double y = ours     .fourCentre->Coulomb4C(basis, MakePairTable(), {0,1})(0,0,1,1);
    std::cout << "(11|22) = " << x << " and " << y << "\n";
    return std::abs(x-y) < 1e-13 ? 0 : 1;
}
