// File: Math/tests/Constants.C  qchem.Constants is constexpr, and each constant is the double nearest to its value or a product of such (EXPECT_EQ on doubles, no
// tolerance).
#include "gtest/gtest.h"
#include <cmath>
import qchem.Constants;

TEST(Constants, EachConstantIsTheNearestDoubleOrAProductOfSuch)
{
    const double pi=M_PI;
    volatile double vpi=pi;                                                                   // keep the runtime expressions runtime
    const double pi12=double(std::sqrt(3.14159265358979323846264338327950288L));              // the root in long double, then rounded once
    EXPECT_EQ(π, pi);
    EXPECT_EQ(π12, pi12);                                                                      // std::sqrt(M_PI) is one bit lower
    EXPECT_EQ(π32, vpi*pi12);
    EXPECT_EQ(π52, vpi*(vpi*pi12));
    EXPECT_EQ(Fourπ, 4*vpi);
    EXPECT_EQ(Fourπ2, 4*4*vpi*vpi);
    EXPECT_EQ(c_light, 137.035999084);   // CODATA 2018
    EXPECT_EQ(Rad(90.0), 90.0/180.0*vpi);
}

static_assert(Square(3.0)==9.0 && Cube(2.0)==8.0, "Square/Cube are usable in a constant expression");
static_assert(π>3.14159 && π<3.14160, "π is a constant expression");
