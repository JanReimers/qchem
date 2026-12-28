// Solve H c = e S c for the lowest state of a 2 x 2 problem, then build its density matrix.
import std;
import qchem.Blaze;
using namespace qchem;

int main()
{
    rsmat_t H(2, 0.0), S(2, 0.0);
    H(0,0) = -1.0;  H(1,1) = -1.0;  H(0,1) = -0.8;
    S(0,0) =  1.0;  S(1,1) =  1.0;  S(0,1) =  0.6;

    rvec_t e; rmat_t X;                          // the eigenvectors of S (the columns of X) orthogonalise the basis
    blazem::eigen(S, e, X);
    rmat_t Hx = blazem::trans(X)*H*X;            // write the type: "auto" would keep the unevaluated expression
    for (size_t i=0; i<2; i++) for (size_t j=0; j<2; j++) Hx(i,j) /= std::sqrt(e[i]*e[j]);

    rsmat_t Ho(2, 0.0);
    for (size_t i=0; i<2; i++) for (size_t j=i; j<2; j++) Ho(i,j) = Hx(i,j);
    rvec_t E; rmat_t V;
    blazem::eigen(Ho, E, V);                     // eigenvalues in ascending order
    if (std::abs(E[0] - (-1.8/1.6)) > 1e-14) return 1;       // (h11+h12)/(1+s)

    blazem::VecBuilder<double> occupied;         // a vector whose length is not known in advance
    for (double x : E) if (x < -1.0) push_back(occupied, x);
    if (occupied.take().size() != 1) return 2;

    const dcmplx z(1.0, 2.0);
    return blazem::conj(z) == dcmplx(1.0, -2.0) ? 0 : 3;     // conj works on a number, a vector and a matrix
}
