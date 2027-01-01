// Generate the Coulomb fit set of one element from its orbital basis: no fit-basis file, and one number, tau, sets the accuracy.
import std;
import qchem.BasisSet.Gaussian.AtomicCholeskyFit;
import qchem.BasisSet.Gaussian.MnD_Engine;
using namespace qchem::BasisSet::Gaussian;

int main()
{
    // A small basis for a first-row element: l, exponents, coefficients.
    const std::vector<ElementLMultiplet> orbital{{0, {8.0, 2.0}, {0.4, 0.7}},       // two primitives contracted into one s
                                                 {0, {0.5},      {1.0}},
                                                 {1, {0.8},      {1.0}}};

    const IntegralHandles integrals = MakeMnD_Engine();                             // the engine that will use the set
    const AtomicCholeskyFits fits(integrals.twoCentre, integrals.MaxCoulombFitL());  // keeps each set it makes
    const auto loose = fits.Get(orbital, {.tau = 1e-2});
    const auto tight = fits.Get(orbital, {.tau = 1e-6});
    if (!loose || !tight) return 1;
    for (const ElementLMultiplet& f : *tight.Value())
        std::cout << "l = " << f.l << ", " << f.exponents.size() << " primitives\n";

    // A smaller tau only appends functions, so tightening it can only improve the fit.
    bool nested = loose.Value()->size() < tight.Value()->size();
    for (const auto& [a, b] : std::views::zip(*loose.Value(), *tight.Value()))
        nested = nested && a.l == b.l && a.exponents.size() == b.exponents.size();

    // Every other atom of the element gets the same set, not a second one.
    const bool shared = fits.Get(orbital, {.tau = 1e-6}).Value() == tight.Value();

    // What cannot be generated comes back as a reason.
    const auto refused = MakeAtomicCholeskyFit(orbital, {.tau = 0.0}, *integrals.twoCentre, integrals.MaxCoulombFitL());
    if (!refused) std::cout << "refused: " << refused.Error() << "\n";

    return nested && shared && !refused ? 0 : 1;
}
