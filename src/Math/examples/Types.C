// One template for a real and a complex Hermitian matrix.
import std;
import qchem.Blaze;                              // re-exports qchem.Types
using namespace qchem;

template <class T> hmat_t<T> TwoLevel(double e1, double e2, T coupling)
{
    hmat_t<T> H(2, 0.0);                         // without the 0.0 the elements are unset
    H(0,0) = e1;
    H(1,1) = e2;
    H(0,1) = coupling;                           // sets H(1,0) too: equal if T is double, conjugated if T is dcmplx
    return H;
}

int main()
{
    const rhmat_t A = TwoLevel(1.0, 2.0, 0.5);
    const chmat_t B = TwoLevel(1.0, 2.0, dcmplx(0.0, 0.5));
    static_assert(std::is_same_v<rhmat_t, rsmat_t>);   // real and Hermitian is symmetric

    const rvec3_t bond(0.0, 0.0, 1.4);           // a small fixed-size vector, not a Blaze one
    return A(1,0) == 0.5 && B(1,0) == dcmplx(0.0, -0.5) && norm(bond) == 1.4 ? 0 : 1;
}
