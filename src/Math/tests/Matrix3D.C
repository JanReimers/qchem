// File: Math/tests/Matrix3D.C  qchem.Matrix3D: element layout, negation, transpose, products, inverse and the 3x3 symmetric
// eigensolver.  Module review of qcMath (M3): unary minus used to return -Transpose(m), and nothing tested the type.
#include "gtest/gtest.h"
#include <cmath>
#include <limits>
#include <stdexcept>
import qchem.Matrix3D;

using namespace qchem;
using M3=Matrix3D<double>;

namespace
{
//! sum_k eval_k v_k v_k^T: the matrix an eigendecomposition claims to be.
M3 Reconstruct(const Eigen3& e)
{
    M3 r(0.0);
    for (int k=0;k<3;k++)
    {
        const Vector3D<double>& v=e.evec[k];
        r+=M3(v.x*v.x, v.x*v.y, v.x*v.z, v.y*v.x, v.y*v.y, v.y*v.z, v.z*v.x, v.z*v.y, v.z*v.z)*e.eval[k];
    }
    return r;
}
//! A matrix with nine distinct elements, so a transposition anywhere shows.
M3 Distinct() {return M3(1,2,3, 4,5,6, 7,8,10);}
void ExpectNear(const M3& a, const M3& b, double tol, const char* what)
{
    for (size_t i=0;i<3;i++) for (size_t j=0;j<3;j++)
        EXPECT_NEAR(a(i,j), b(i,j), tol) << what << " at (" << i << "," << j << ")";
}
}

TEST(Matrix3D, TheNineArgumentConstructorIsRowMajor)
{
    const M3 m=Distinct();
    EXPECT_EQ(m(0,1), 2.0);
    EXPECT_EQ(m(1,0), 4.0);
    EXPECT_EQ(m(2,2), 10.0);
}

TEST(Matrix3D, UnaryMinusNegatesEveryElementWithoutTransposing)
{
    const M3 m=Distinct(), n=-m;
    for (size_t i=0;i<3;i++) for (size_t j=0;j<3;j++) EXPECT_EQ(n(i,j), -m(i,j)) << "(" << i << "," << j << ")";
    ExpectNear(-m, -1.0*m, 0.0, "-m == -1*m");
    ExpectNear(m+(-m), M3(0.0), 0.0, "m + (-m) == 0");
}

TEST(Matrix3D, BinaryMinusTakesConstAndTemporaryOperands)
{
    const M3 a=Distinct(), b=Transpose(Distinct());
    const M3 d=a-b;
    EXPECT_EQ(d(0,1), 2.0-4.0);
    ExpectNear(Distinct()-Distinct(), M3(0.0), 0.0, "a temporary on the left");
}

TEST(Matrix3D, TransposeAndProductAgreeWithTheDefinitions)
{
    const M3 a=Distinct(), b(2,0,1, -1,3,0, 0,1,4);
    const M3 t=Transpose(a);
    for (size_t i=0;i<3;i++) for (size_t j=0;j<3;j++) EXPECT_EQ(t(i,j), a(j,i));
    const M3 p=a*b;
    for (size_t i=0;i<3;i++) for (size_t j=0;j<3;j++)
    {
        double s=0; for (size_t k=0;k<3;k++) s+=a(i,k)*b(k,j);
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

// qcMath review M10: the stop is scale-free, the output ascending, a bad input throws.
TEST(Matrix3D, SymEigen3ConvergesToRelativePrecisionAtAnyScale)
{
    const M3 s(4,1,-2, 1,3,0.5, -2,0.5,5);
    for (double scale : {1e-8, 1.0, 1e8})
    {
        const M3 m=s*scale;
        ExpectNear(Reconstruct(SymEigen3(m)), m, 1e-13*scale, "scaled reconstruction");
    }
}

TEST(Matrix3D, SymEigen3ReturnsEigenvaluesAscending)
{
    const Eigen3 e=SymEigen3(M3(9,0.1,0, 0.1,1,0.2, 0,0.2,4));
    EXPECT_LE(e.eval[0], e.eval[1]);
    EXPECT_LE(e.eval[1], e.eval[2]);
    const Eigen3 d=SymEigen3(M3(3,0,0, 0,1,0, 0,0,2));   // already diagonal: no rotation, just the order
    EXPECT_EQ(d.eval[0], 1.0);  EXPECT_EQ(d.eval[1], 2.0);  EXPECT_EQ(d.eval[2], 3.0);
    EXPECT_EQ(d.evec[0].y, 1.0) << "each vector follows its eigenvalue";
    EXPECT_EQ(d.evec[2].x, 1.0);
}

TEST(Matrix3D, SymEigen3KeepsEqualEigenvaluesInAFixedOrder)
{
    // diag(2,1,1): the two equal eigenvalues keep the order ClassifyTop's own sort gave them (Jacobi index 1, then 2).
    const Eigen3 d=SymEigen3(M3(2,0,0, 0,1,0, 0,0,1));
    EXPECT_EQ(d.eval[0], 1.0);  EXPECT_EQ(d.eval[1], 1.0);  EXPECT_EQ(d.eval[2], 2.0);
    EXPECT_EQ(d.evec[0].y, 1.0);
    EXPECT_EQ(d.evec[1].z, 1.0);
    EXPECT_EQ(d.evec[2].x, 1.0);
}

TEST(Matrix3D, SymEigen3LeavesAMatrixAloneThatIsDiagonalToRoundoff)
{
    // A molecule in its own principal frame gives an inertia tensor like this.  Its axes must come back as the exact unit vectors, because the point-group code matches the
    // symmetry operations against them; a rotation by 1e-17 broke that once.
    const Eigen3 e=SymEigen3(M3(1,1e-17,-1e-17, 1e-17,2,1e-17, -1e-17,1e-17,4));
    EXPECT_TRUE(e.evec[0]==Vector3D<double>(1,0,0));
    EXPECT_TRUE(e.evec[1]==Vector3D<double>(0,1,0));
    EXPECT_TRUE(e.evec[2]==Vector3D<double>(0,0,1));
}

TEST(Matrix3D, SymEigen3RefusesANonFiniteMatrix)
{
    const double nan=std::numeric_limits<double>::quiet_NaN(), inf=std::numeric_limits<double>::infinity();
    EXPECT_THROW(SymEigen3(M3(1,nan,0, nan,1,0, 0,0,1)), std::invalid_argument);
    EXPECT_THROW(SymEigen3(M3(inf,0,0, 0,1,0, 0,0,1)),  std::invalid_argument);
}

TEST(Matrix3D, RowsAndColumnsCountFromZero)
{
    const M3 m(1,2,3, 4,5,6, 7,8,9);
    EXPECT_TRUE(m.GetRow(0)==Vector3D<double>(1,2,3) && m.GetRow(2)==Vector3D<double>(7,8,9));
    EXPECT_TRUE(m.GetCol(0)==Vector3D<double>(1,4,7) && m.GetCol(2)==Vector3D<double>(3,6,9));
}

TEST(Matrix3D, SumsScalingAndTheTwoVectorProducts)
{
    const M3 a=Distinct(), b(2,0,1, -1,3,0, 0,1,4);
    M3 c=a; c+=b; c-=a;
    EXPECT_TRUE(c==b);
    EXPECT_TRUE(a+b-b==a);
    EXPECT_TRUE(a*2.0==a+a && 2.0*a==a+a && (a+a)/2.0==a);
    EXPECT_TRUE(a!=b);
    const Vector3D<double> v(1,-1,2);
    EXPECT_TRUE(a*v==Vector3D<double>(a.GetRow(0)*v, a.GetRow(1)*v, a.GetRow(2)*v));
    EXPECT_TRUE(v*a==Transpose(a)*v);
    EXPECT_TRUE(M3()==M3(1,0,0, 0,1,0, 0,0,1) && M3(2.0,0.5)==M3(2,0.5,0.5, 0.5,2,0.5, 0.5,0.5,2) && M3(3.0)==M3(3,3,3, 3,3,3, 3,3,3));
}
