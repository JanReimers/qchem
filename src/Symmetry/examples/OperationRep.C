// The matrix of a mirror on a whole basis: two hydrogen atoms with one s and one pz function each.
import std;
import qchem.Symmetry.Molecule.OperationRep;
import qchem.Symmetry.Molecule.CartesianRep;
import qchem.Symmetry.Molecule.PointGroup;
using namespace qchem;
using namespace qchem::Symmetry::Molecule;

int main()
{
    const auto s = std::make_shared<CartesianLMultipletRep>(std::vector<IVec3>{{0,0,0}});
    const auto z = std::make_shared<CartesianLMultipletRep>(std::vector<IVec3>{{0,0,1}});
    const rvec3_t left(0,0,-0.7), right(0,0,0.7);
    const std::vector<AoLMultiplet> basis                    // kind, centre, norms, position in the basis, how it turns
    {
        {.lMultipletType=0, .center=left,  .norm={1.0}, .offset=0, .rep=s, .exponents={}, .coefficients={}},
        {.lMultipletType=1, .center=left,  .norm={1.0}, .offset=1, .rep=z, .exponents={}, .coefficients={}},
        {.lMultipletType=0, .center=right, .norm={1.0}, .offset=2, .rep=s, .exponents={}, .coefficients={}},
        {.lMultipletType=1, .center=right, .norm={1.0}, .offset=3, .rep=z, .exponents={}, .coefficients={}}
    };
    const rmat_t M = BuildOperationRep(basis, Op::Sigma({0,0,1}), 1e-6);      // z -> -z
    for (int i=0; i<4; i++) std::println("{:4.0f}{:4.0f}{:4.0f}{:4.0f}", M(i,0), M(i,1), M(i,2), M(i,3));
    // The s functions change places; the pz functions change places and sign.
    return M(2,0)==1 && M(3,1)==-1 && M(0,0)==0 ? 0 : 1;
}
