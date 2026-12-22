// File: Math/tests/Factorials.C  qchem.Factorials: the table and its checked runtime lookup (qcMath review M4).
#include "gtest/gtest.h"
import qchem.Factorials;

TEST(Factorials, TheTableHoldsNFactorialExactly)
{
    double f=1.0;
    for (int n=0; n<=qchem::NMax; n++)
    {
        if (n>0) f*=n;
        EXPECT_EQ(qchem::Fact[n], f) << n << "!";
        EXPECT_EQ(qchem::Factorial(n), f) << n << "!";
    }
}

TEST(Factorials, ARuntimeIndexOutsideTheTableThrows)
{
    EXPECT_THROW(qchem::Factorial(-1), std::out_of_range);
    EXPECT_THROW(qchem::Factorial(qchem::NMax+1), std::out_of_range);
}

static_assert(qchem::Factorial(5)==120.0, "Factorial stays usable in a constant expression");
