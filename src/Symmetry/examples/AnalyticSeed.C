// The functions of a small basis as the symmetry sees them: two s and one p on a carbon atom, and an s on an oxygen atom.
import std;
import qchem.Symmetry.AnalyticSeed;
using namespace qchem;
using namespace qchem::Symmetry;

int main()
{
    const auto s = Molecule::SphericalRepFactory(0), p = Molecule::SphericalRepFactory(1);
    const rvec3_t C(0,0,-1.066), O(0,0,1.066);
    // The two s functions on carbon have different radial functions, so they are of different kinds.
    const std::vector<StoredSeed> basis{{C, SeedKind{0}, s, {1.0}}, {C, SeedKind{1}, s, {1.0}}, {C, SeedKind{2}, p, {1.0,1.0,1.0}}, {O, SeedKind{3}, s, {1.0}}};

    const SeedList seeds(basis);
    for (std::size_t i=0; i<seeds.NumSeeds(); i++)
        std::println("functions {} to {}: l = {} at z = {}", seeds.First(i), seeds.First(i)+seeds[i].NumFunctions()-1, seeds[i].Angular().L(), seeds[i].Centre().z);

    // No operation may exchange the two atoms: no seed on oxygen is of a kind that carbon has.
    return seeds.NumFunctions()==6 && seeds.First(3)==5 && seeds[0].Kind()!=seeds[3].Kind() ? 0 : 1;
}
