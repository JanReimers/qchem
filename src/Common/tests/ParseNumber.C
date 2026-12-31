// File: Common/tests/ParseNumber.C  A number read from text is finite or refused: libc++'s stod / strtod / >> all accept "nan".
#include <gtest/gtest.h>
import qchem.ParseNumber;
import std.compat;

TEST(ParseNumber, OnlyAWholeFiniteNumberIsOne)
{
    EXPECT_EQ(qchem::ParseNumber("1.5"),     1.5);
    EXPECT_EQ(qchem::ParseNumber("-2.5E-3"), -2.5e-3);
    EXPECT_EQ(qchem::ParseNumber("+7"),      7.0);
    EXPECT_EQ(qchem::ParseNumber("0"),       0.0);
    for (const char* bad : {"nan","NaN","-nan","nan(1)","inf","-Infinity","1e999","","1.5x"," 1.5","1.5 ","1.0D+00","--"})
        EXPECT_FALSE(qchem::ParseNumber(bad)) << "'" << bad << "'";
}

TEST(ParseNumber, AStatedNumberIsRefusedByName)
{
    EXPECT_EQ(qchem::StatedNumber("0.25", "--relax"), 0.25);
    try { (void)qchem::StatedNumber("nan", "--relax"); FAIL() << "a NaN was accepted"; }
    catch (const std::invalid_argument& e) { EXPECT_STREQ(e.what(), "--relax is not a number: 'nan'"); }
}
