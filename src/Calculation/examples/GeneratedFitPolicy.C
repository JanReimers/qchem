// Which settings does a generated Coulomb fit set start from, for a wanted accuracy?
import std;
import qchem.GeneratedFitPolicy;

int main()
{
    using namespace qchem;
    for (double eps : {1e-5, 1e-6})   // Ha per atom
    {
        const auto r = policy::StartGeneratedFit(eps).recipe;
        std::cout << "accuracy " << eps << ": tau " << r.tau << ", lMax " << r.lMax << ", addedL " << r.addedL << "\n";
    }

    // A stated setting wins; the accuracy fills the rest.  6 is the highest l of the engine's Coulomb integrals.
    const auto r = policy::ResolveGeneratedFit({.lMax = 5}, 1e-5, 6).Recipe();
    return r.lMax == 5 && r.tau > 0.0 && r.addedL == 1 ? 0 : 1;
}
