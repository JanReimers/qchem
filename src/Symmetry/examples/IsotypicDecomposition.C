// The three p functions of an atom at a site with a four-fold axis: which stay together.
import std;
import qchem.Symmetry.IsotypicDecomposition;
import qchem.Blaze;
using namespace qchem;

int main()
{
    // The group of the square: its quarter turn and one mirror make eight matrices on (x, y, z).
    const rmat_t E{{1,0,0},{0,1,0},{0,0,1}}, turn{{0,-1,0},{1,0,0},{0,0,1}}, mirror{{-1,0,0},{0,1,0},{0,0,1}};
    std::vector<rmat_t> D;
    rmat_t r = E;
    for (int i=0; i<4; i++) {D.push_back(r); D.push_back(rmat_t(r*mirror)); r = rmat_t(turn*r);}

    const Symmetry::IsotypicDecomposition irreps(D, D);         // the same list twice: no larger group to compare with
    for (const auto& irrep : irreps.Irreps()) std::println("an irrep of dimension {}", irrep.dim);

    // Name the eigenvectors of an occupation matrix.
    rsmat_t n(3);
    n(0,0) = 0.4; n(1,1) = 0.4; n(2,2) = 0.9;
    rvec_t value; rmat_t vector;
    const auto names = irreps.Label(n, value, vector);
    for (std::size_t i=0; i<3; i++) std::println("occupation {:.1f}: irrep {}", value[i], names.branch[i]);
    return irreps.Irreps().size()==2 && names.branch[0]==names.branch[1] && names.branch[1]!=names.branch[2] && names.purity>1-1e-12 ? 0 : 1;
}
