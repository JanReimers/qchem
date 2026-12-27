// File: src/Math/tests/IntPow.C  qchem.IntPow against exact powers and the general std::pow.
#include "gtest/gtest.h"
import std.compat;
import qchem.IntPow;

TEST(IntPow, PowersOfTwoAreExact)
{
    for (int n=-40; n<=40; n++)
    {
        EXPECT_EQ(intpow(2.0,n), std::ldexp(1.0,n)) << "n=" << n;
        EXPECT_EQ(intpow(-2.0,n), (n%2 ? -1.0 : 1.0)*std::ldexp(1.0,n)) << "n=" << n;
        if (n>=0) EXPECT_EQ(uintpow(2.0,unsigned(n)), std::ldexp(1.0,n)) << "n=" << n;
    }
}

// Each multiplication rounds once, and squaring doubles the relative error so far: n roundings for x^n, one more each for 1/x.
TEST(IntPow, AgreesWithTheGeneralPower)
{
    const double eps=std::numeric_limits<double>::epsilon();
    for (double x : {0.3, 1.7, -2.9})
        for (int n=-24; n<=24; n++)
        {
            const double p=std::pow(x,n);
            EXPECT_NEAR(intpow(x,n), p, 2*(std::abs(n)+1)*eps*std::abs(p)) << "x=" << x << " n=" << n;
        }
}

TEST(IntPow, ZeroAsTheBase)
{
    EXPECT_EQ(intpow(0.0,0), 1.0);
    EXPECT_EQ(intpow(0.0,3), 0.0);
    EXPECT_EQ(uintpow(0.0,0), 1.0);
    EXPECT_THROW(intpow(0.0,-1), std::domain_error);
}
