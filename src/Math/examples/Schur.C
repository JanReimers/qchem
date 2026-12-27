// The trace of a product, without forming the product.
import std;
import qchem.Blaze;                              // re-exports qchem.Blaze.Core
using namespace qchem;

int main()
{
    const rmat_t D{{1.0, 2.0}, {3.0, 4.0}}, S{{5.0, -1.0}, {0.5, 2.0}};

    const double trace = blazem::sum(Schur(D, blazem::trans(S)));   // Tr(D S) = sum_ij D_ij S_ji, in one pass

    const rmat_t DS = D*S;                       // the long way
    return std::abs(trace - (DS(0,0)+DS(1,1))) < 1e-14 ? 0 : 1;
}
