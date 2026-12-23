// File: Math/tests/Constants.C  qchem.Constants is constexpr and holds the SAME doubles its old runtime initialisers computed
// (qcMath review M9): each constant against that expression, compared bit for bit (EXPECT_EQ on doubles, no tolerance).
#include "gtest/gtest.h"
#include <cmath>
import qchem.Constants;

TEST(Constants, EachConstexprValueIsBitIdenticalToItsOldRuntimeInitialiser)
{
    const double pi=M_PI;                    // the old Pi
    volatile double vpi=pi;                  // keep the runtime expressions runtime
    const double pi12=std::sqrt(vpi);        // the old Pi12 = sqrt(Pi)
    EXPECT_EQ(Pi, pi);
    EXPECT_EQ(Pi12, pi12);
    EXPECT_EQ(Pi32, vpi*pi12);
    EXPECT_EQ(Pi52, vpi*(vpi*pi12));
    EXPECT_EQ(FourPi, 4*vpi);
    EXPECT_EQ(FourPi2, 4*4*vpi*vpi);
    EXPECT_EQ(c_light, 137.035999084);   // CODATA 2018
    EXPECT_EQ(Rad(90.0), 90.0/180.0*vpi);
}

static_assert(Square(3.0)==9.0 && Cube(2.0)==8.0, "Square/Cube are usable in a constant expression");
static_assert(Pi>3.14159 && Pi<3.14160, "Pi is a constant expression");
