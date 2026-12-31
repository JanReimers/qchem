// Can the engine a run states compute what the run needs?  libcint's basis sets have no pseudopotential integrals.
import std;
import qchem.IntegralEnginePolicy;
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.Policy;

int main()
{
    using namespace qchem;
    namespace G = BasisSet::Gaussian;
    const std::vector<policy::IntegralNeed> needs{{G::IntegralGroup::OneElectron,     "every run"},
                                                  {G::IntegralGroup::Pseudopotential, "the pseudopotential"}};

    policy::RequireIntegrals(needs, G::MakeIntegrals(G::Engine::MnD).Engines());   // it can: the run report gets a row with the engine of each group
    try
    {
        policy::RequireIntegrals(needs, G::MakeIntegrals(G::Engine::LibCint).Engines());
    }
    catch (const policy::Refused& e)
    {
        std::cout << e.what() << "\n";   // names the missing group, and what needs it
        return 0;
    }
    return 1;
}
