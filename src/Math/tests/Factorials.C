// File: Math/tests/Factorials.C  qchem.Factorials: the tables and their checked lookups (qcMath review M4).
#include "gtest/gtest.h"
import std;
import qchem.Factorials;
using namespace qchem;

TEST(Factorials, TheTableHoldsNFactorial)
{
    double f=1.0;
    for (int n=0; n<=MaxFactorial; n++)
    {
        if (n>0) f*=n;
        EXPECT_EQ(Fact[n], f) << n << "!";
        EXPECT_EQ(Factorial(n), f) << n << "!";
    }
    EXPECT_EQ(Factorial(22), 1124000727777607680000.0) << "the last one that is exact";
}

TEST(Factorials, DoubleFactorialsMultiplyToTheFactorial)
{
    EXPECT_EQ(DoubleFactorial(-1), 1.0); EXPECT_EQ(DoubleFactorial(0), 1.0);
    EXPECT_EQ(DoubleFactorial(7), 105.0); EXPECT_EQ(DoubleFactorial(8), 384.0);
    for (int n=0; n<=MaxFactorial; n++) EXPECT_NEAR(DoubleFactorial(n)*DoubleFactorial(n-1)/Factorial(n), 1.0, 1e-13) << n;   // n!! (n-1)!! = n!
    for (int n=1; n<=MaxDoubleFactorial; n++) EXPECT_EQ(DoubleFactorial(n), DoubleFactorial(n-2)*n) << n << "!!";
}

TEST(Factorials, BothTablesEndWhereDoubleDoes)
{
    EXPECT_TRUE(std::isfinite(Factorial(MaxFactorial)));             EXPECT_FALSE(std::isfinite(Factorial(MaxFactorial)*(MaxFactorial+1)));
    EXPECT_TRUE(std::isfinite(DoubleFactorial(MaxDoubleFactorial))); EXPECT_FALSE(std::isfinite(DoubleFactorial(MaxDoubleFactorial-1)*(MaxDoubleFactorial+1)));
}

TEST(Factorials, ARuntimeIndexOutsideTheTableThrows)
{
    EXPECT_THROW(Factorial(-1), std::out_of_range);
    EXPECT_THROW(Factorial(MaxFactorial+1), std::out_of_range);
    EXPECT_THROW(DoubleFactorial(-2), std::out_of_range);
    EXPECT_THROW(DoubleFactorial(MaxDoubleFactorial+1), std::out_of_range);
}

static_assert(Factorial(5)==120.0 && DoubleFactorial(5)==15.0, "both stay usable in a constant expression");
