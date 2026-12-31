// Describe a small basis as plain data, read it as an integral engine does, and place a copy of it in the next cell.
import std;
import qchem.BasisSet.Gaussian.FunctionList;
import qchem.Types;
using namespace qchem::BasisSet::Gaussian;

int main()
{
    // One atom, one list of exponents, three contractions on it: two s and one p.
    const rvec3_t atom(0.0, 0.0, 0.7);
    const rvec_t  exponents{8.0, 2.0, 0.5};
    const FunctionList basis({{atom, exponents, {0.4, 0.7, 0.1}, 0, {{0,0,0}},                   {}, {1.0}},
                              {atom, exponents, {0.0, 0.2, 0.9}, 0, {{0,0,0}},                   {}, {1.0}},
                              {atom, exponents, {0.1, 0.5, 0.6}, 1, {{1,0,0},{0,1,0},{0,0,1}},   {}, {1.0, 1.0, 1.0}}});

    // The three share their exponents, so work on pairs of primitives need be done only once.  The two s are one group: the same functions twice.
    const ExponentSetTable& sets = basis.Sets();
    std::cout << basis.size() << " functions, " << sets.NumContractions() << " contractions, " << sets.NumSets() << " exponent set, "
              << sets.LContractionGroups().size() << " groups\n";
    const bool shared = sets.NumSets() == 1 && sets.LContractionGroups().size() == 2;

    // A Cartesian function is its own monomial, so there is no transform to multiply by.
    const bool cartesian = std::ranges::all_of(basis.LMultiplets(), &LMultiplet::IsIdentity);

    // The copy in the next cell shares every number but the centres.  Read those from the list.
    const FunctionList image = basis.Shifted({0.0, 0.0, 5.0});
    const bool moved = image.SameFunctions(basis) && std::abs(image.Centre(2).z - 5.7) < 1e-12;

    return shared && cartesian && moved ? 0 : 1;
}
