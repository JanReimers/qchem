// File: src/Math/tests/SmallVectors.C  qchem.Vector3D, qchem.Vector2D and qchem.Matrix2D (Matrix3D has a file of its own).
#include "gtest/gtest.h"
import std.compat;
import qchem.Vector3D;
import qchem.Matrix2D;   // Vector2D too
using namespace qchem;
using V3=Vector3D<double>;
using V2=Vector2D<double>;
using M2=Matrix2D<double>;
using C=std::complex<double>;

TEST(Vector3D, ArithmeticIsByComponent)
{
    const V3 a(1,2,3), b(-4,5,0.5);
    EXPECT_EQ(a+b, V3(-3,7,3.5));
    EXPECT_EQ(a-b, V3(5,-3,2.5));
    EXPECT_EQ(-a, V3(-1,-2,-3));
    EXPECT_EQ(2.0*a, V3(2,4,6));
    EXPECT_EQ(a*2.0, V3(2,4,6));
    EXPECT_EQ(a/2.0, V3(0.5,1,1.5));
    V3 c=a; c+=b; c-=a; c*=4.0; c/=2.0;
    EXPECT_EQ(c, 2.0*b);
    EXPECT_NE(a, V3(1,2,4));
}

TEST(Vector3D, TheProductsAndTheNorm)
{
    const V3 a(1,2,3), b(-4,5,0.5);
    EXPECT_EQ(a*b, 7.5);
    EXPECT_EQ(Cross(a,b), V3(-14,-12.5,13));
    EXPECT_EQ(Cross(V3(1,0,0),V3(0,1,0)), V3(0,0,1));   // right-handed
    EXPECT_EQ(norm(V3(2,3,6)), 7.0);
    EXPECT_NEAR(norm(normalize(b)), 1.0, 1e-15);
    EXPECT_NEAR(normalize(b)*b, norm(b), 1e-14);
}

TEST(Vector3D, ConjRealAndImagOfAComplexVector)
{
    const Vector3D<C> v(C(1,2),C(3,-4),C(0,5));
    EXPECT_EQ(real(v), V3(1,3,0));
    EXPECT_EQ(imag(v), V3(2,-4,5));
    EXPECT_EQ(imag(conj(v)), V3(-2,4,-5));
}

// Two vectors one bit apart must not share a cache key.
TEST(Vector3D, AKeyStringKeepsEveryBit)
{
    const V3 a(0.1,0.2,0.3), b(0.1,0.2,std::nextafter(0.3,1.0));
    EXPECT_EQ(KeyString(a), KeyString(V3(0.1,0.2,0.3)));
    EXPECT_NE(KeyString(a), KeyString(b));
}

TEST(Vector2D, ArithmeticProductAndNorm)
{
    const V2 a(1,2), b(-3,0.5);
    const V2 c=2.0*(a+b)-a/2.0;
    EXPECT_EQ(c.x, -4.5); EXPECT_EQ(c.y, 4.0);
    EXPECT_EQ(a*b, -2.0);
    EXPECT_EQ(norm(V2(3,4)), 5.0);
    EXPECT_NEAR(norm(normalize(b)), 1.0, 1e-15);
}

TEST(Matrix2D, TheConstructorIsRowMajorAndTheProductIsRowByColumn)
{
    const M2 a(1,2, 3,4), b(0,1, -1,5);
    EXPECT_EQ(a(0,1), 2.0); EXPECT_EQ(a(1,0), 3.0);
    EXPECT_EQ(a.GetRow(1).x, 3.0); EXPECT_EQ(a.GetCol(1).x, 2.0);
    EXPECT_EQ(a.GetRow(1).y, 4.0); EXPECT_EQ(a.GetCol(1).y, 4.0);
    EXPECT_EQ(M2(), M2(1,0, 0,1)) << "a new one is the unit matrix";
    EXPECT_EQ(a*b, M2(-2,11, -4,23));
    EXPECT_NE(a*b, b*a);
    EXPECT_EQ(Transpose(a*b), Transpose(b)*Transpose(a));
    const V2 mv=a*V2(1,-1), vm=V2(1,-1)*a;
    EXPECT_EQ(mv.x, -1.0); EXPECT_EQ(mv.y, -1.0);
    EXPECT_EQ(vm.x, -2.0); EXPECT_EQ(vm.y, -2.0);
}

TEST(Matrix2D, InvertSolvesAndTheDeterminantIsAntisymmetric)
{
    const M2 a(1,2, 3,4);
    EXPECT_EQ(Determinant(a), -2.0);
    EXPECT_EQ(Determinant(M2(3,4, 1,2)), 2.0);   // the rows exchanged
    EXPECT_EQ(a*Invert(a), M2(1,0, 0,1));        // exact here: the determinant is a power of two
    EXPECT_EQ(Outer(V2(1,2),V2(3,5)), M2(3,5, 6,10));
}
