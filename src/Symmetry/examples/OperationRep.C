// The matrix of a mirror on a whole basis: two hydrogen atoms with one s and three p functions each.
import std;
import qchem.Symmetry.Molecule.OperationRep;
using namespace qchem;
using namespace qchem::Symmetry;
using namespace qchem::Symmetry::Molecule;

int main()
{
    const lrep_t s = SphericalRepFactory(0), p = CartesianRepFactory({{1,0,0},{0,1,0},{0,0,1}});
    const rvec3_t left(0,0,-0.7), right(0,0,0.7);
    const std::vector<StoredSeed> basis                      // centre, kind, how it turns, norms
    {
        {left,  SeedKind{0}, s, {1.0}}, {left,  SeedKind{1}, p, {1.0,1.0,1.0}},
        {right, SeedKind{0}, s, {1.0}}, {right, SeedKind{1}, p, {1.0,1.0,1.0}}
    };
    const rmat_t M = BuildOperationRep(basis, {{1,0,0, 0,1,0, 0,0,-1}, {0,0,0}}, 1e-6);      // z -> -z
    for (int i=0; i<8; i++)
    {
        for (int j=0; j<8; j++) std::print("{:4.0f}", M(i,j));
        std::println("");
    }
    // Each function changes places with that of the other atom; the pz functions also change sign.
    return M(4,0)==1 && M(5,1)==1 && M(7,3)==-1 && M(0,0)==0 ? 0 : 1;
}
