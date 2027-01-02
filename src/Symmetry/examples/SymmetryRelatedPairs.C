// Two atoms in a cubic cell, each with an s and three p functions: which elements of a matrix over them must be computed?
import std;
import qchem.Symmetry.StructureSymmetry;
using namespace qchem;
using namespace qchem::Symmetry;

int main()
{
    const double a = 8.0;
    const rmat3_t A(a,0,0, 0,a,0, 0,0,a);
    const auto crystal = StructureSymmetry::Detect(A, {55, 17}, {{0,0,0}, {0.5,0.5,0.5}}, 1e-4);

    const auto s = Molecule::SphericalRepFactory(0), p = Molecule::SphericalRepFactory(1);
    const rvec3_t middle(a/2, a/2, a/2);
    const std::vector<StoredSeed> functions{{{0,0,0}, SeedKind{0}, s, {1.0}}, {{0,0,0}, SeedKind{1}, p, {1.0,1.0,1.0}},
                                            {middle,  SeedKind{2}, s, {1.0}}, {middle,  SeedKind{3}, p, {1.0,1.0,1.0}}};
    const auto pairs = crystal->RelatedPairs(functions);

    std::size_t compute = 0;
    for (std::size_t i=0; i<8; i++) for (std::size_t j=i; j<8; j++) if (pairs->Represents(i,j)) compute++;
    std::println("{} of {} operations are used, and {} of 36 elements are computed", pairs->NumOps(), crystal->NumOps(), compute);

    // The s function in the middle has eight neighbours like the one at the origin of its own cell.
    const auto cells = pairs->CellsLike(0, 4, {0,0,0});
    std::println("the product of the two s functions is the same for {} cells", cells.size());
    return pairs->NumOps()==48 && compute==6 && cells.size()==8 ? 0 : 1;
}
