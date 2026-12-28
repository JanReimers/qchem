// The reciprocal vectors of a cell, and the principal axes of a symmetric tensor.
import std;
import qchem.Matrix3D;
using namespace qchem;

int main()
{
    const Matrix3D<double> A(5.0, 0.0, 0.0,                      // the columns are the cell vectors
                             1.0, 6.0, 0.0,
                             0.0, 0.0, 7.0);
    const Matrix3D<double> B = Transpose(Invert(A));             // its columns b_j: a_i . b_j = 1 if i = j, else 0
    if (std::abs(A.GetCol(1)*B.GetCol(1) - 1.0) > 1e-15 || std::abs(A.GetCol(1)*B.GetCol(2)) > 1e-15) return 1;
    if (Matrix3D<double>().GetRow(1) != Vector3D<double>(1.0, 0.0, 0.0)) return 2;      // a new matrix is the identity

    const Matrix3D<double> tensor(2.0, 1.0, 0.0,
                                  1.0, 2.0, 0.0,
                                  0.0, 0.0, 5.0);
    const Eigen3 e = SymEigen3(tensor);                          // eigenvalues 1, 3, 5 in ascending order
    return std::abs(e.eval[0]-1.0) < 1e-14 && norm(tensor*e.evec[1] - e.eval[1]*e.evec[1]) < 1e-14 ? 0 : 3;
}
