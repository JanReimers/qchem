// File: Math/tests/Matrix3D.C  qchem.Matrix3D: element layout, negation, transpose, products, inverse and the 3x3 symmetric
// eigensolver.  Module review of qcMath (M3): unary minus used to return -Transpose(m), and nothing tested the type.
#include "gtest/gtest.h"
#include <cmath>
import qchem.Matrix3D;

using namespace qchem;
using M3=Matrix3D<double>;

namespace
{
//! A matrix with nine distinct elements, so a transposition anywhere shows.
M3 Distinct() {return M3(1,2,3, 4,5,6, 7,8,10);}
void ExpectNear(const M3& a, const M3& b, double tol, const char* what)
{
    for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++)
        EXPECT_NEAR(a(i,j), b(i,j), tol) << what << " at (" << i << "," << j << ")";
}
}

TEST(Matrix3D, TheNineArgumentConstructorIsRowMajor)
{
    const M3 m=Distinct();
    EXPECT_EQ(m(1,2), 2.0);
    EXPECT_EQ(m(2,1), 4.0);
    EXPECT_EQ(m(3,3), 10.0);
}

TEST(Matrix3D, UnaryMinusNegatesEveryElementWithoutTransposing)
{
    const M3 m=Distinct(), n=-m;
    for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++) EXPECT_EQ(n(i,j), -m(i,j)) << "(" << i << "," << j << ")";
    ExpectNear(-m, -1.0*m, 0.0, "-m == -1*m");
    ExpectNear(m+(-m), M3(0.0), 0.0, "m + (-m) == 0");
}

TEST(Matrix3D, BinaryMinusTakesConstAndTemporaryOperands)
{
    const M3 a=Distinct(), b=Transpose(Distinct());
    const M3 d=a-b;
    EXPECT_EQ(d(1,2), 2.0-4.0);
    ExpectNear(Distinct()-Distinct(), M3(0.0), 0.0, "a temporary on the left");
}

TEST(Matrix3D, TransposeAndProductAgreeWithTheDefinitions)
{
    const M3 a=Distinct(), b(2,0,1, -1,3,0, 0,1,4);
    const M3 t=Transpose(a);
    for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++) EXPECT_EQ(t(i,j), a(j,i));
    const M3 p=a*b;
    for (size_t i=1;i<=3;i++) for (size_t j=1;j<=3;j++)
    {
        double s=0; for (size_t k=1;k<=3;k++) s+=a(i,k)*b(k,j);
        EXPECT_DOUBLE_EQ(p(i,j), s) << "(" << i << "," << j << ")";
    }
    ExpectNear(Transpose(a*b), Transpose(b)*Transpose(a), 1e-12, "(ab)^T = b^T a^T");
}

TEST(Matrix3D, InvertTimesTheMatrixIsTheIdentity)
{
    const M3 a=Distinct();
    ExpectNear(Invert(a)*a, M3(), 1e-13, "inv(a) a");
}

TEST(Matrix3D, SymEigen3ReconstructsTheMatrixFromOrthonormalVectors)
{
    const M3 s(4,1,-2, 1,3,0.5, -2,0.5,5);
    const Eigen3 e=SymEigen3(s);
    M3 r(0.0);
    for (int k=0;k<3;k++)
    {
        EXPECT_NEAR(e.evec[k]*e.evec[k], 1.0, 1e-13) << "eigenvector " << k << " is a unit vector";
        for (int l=k+1;l<3;l++) EXPECT_NEAR(e.evec[k]*e.evec[l], 0.0, 1e-13) << "eigenvectors " << k << "," << l << " are orthogonal";
        const Vector3D<double>& v=e.evec[k];
        r+=M3(v.x*v.x, v.x*v.y, v.x*v.z, v.y*v.x, v.y*v.y, v.y*v.z, v.z*v.x, v.z*v.y, v.z*v.z)*e.eval[k];
    }
    ExpectNear(r, s, 1e-12, "sum_k eval_k v_k v_k^T");
}
