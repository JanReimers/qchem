// File: Symmetry/tests/LabelsUT.C  The angular and spin display labels (moved from qcCommon's qchem.Strings, 2026-12-22): every value
// the old arrays spelled is spelled the same, and a value past them throws where the arrays read past their end.
#include "gtest/gtest.h"
#include <stdexcept>
#include <string>
import qchem.Symmetry.Internal.Labels;
import qchem.Symmetry.Spin;

using namespace qchem;

TEST(Labels, TheLLettersMatchTheOldTableAndGoOnToK)
{
    const char* old[]={"s","p","d","f","g"};
    for (int l=0;l<5;l++) EXPECT_EQ(LLabel(l), old[l]);
    EXPECT_EQ(LLabel(5), "h");
    EXPECT_EQ(LLabel(7), "k") << "spectroscopic order skips j";
    EXPECT_THROW(LLabel(8),  std::out_of_range);
    EXPECT_THROW(LLabel(-1), std::out_of_range);
}

TEST(Labels, JIsWrittenFromTwiceJ)
{
    const char* old[]={"1/2","3/2","5/2","7/2","9/2"};
    for (int k=0;k<5;k++) EXPECT_EQ(JLabel(2*k+1), old[k]);
    EXPECT_EQ(JLabel(13), "13/2") << "no table to run off";
    EXPECT_THROW(JLabel(2), std::invalid_argument);
    EXPECT_THROW(JLabel(0), std::invalid_argument);
}

TEST(Labels, SuperscriptsMatchTheOldTableAndComposeBeyondIt)
{
    const char* old[]={"⁰","¹","²","³","⁴","⁵","⁶","⁷","⁸","⁹","¹⁰","¹¹","¹²","¹³","¹⁴","¹⁵","¹⁶","¹⁷","¹⁸"};
    for (int n=0;n<=18;n++) EXPECT_EQ(Superscript(n), old[n]);
    EXPECT_EQ(Superscript(32), "³²");
    EXPECT_THROW(Superscript(-1), std::out_of_range);
}

TEST(Labels, EachSpinHasItsArrow)
{
    EXPECT_EQ(SpinLabel(Spin::Up),   "↑");
    EXPECT_EQ(SpinLabel(Spin::Down), "↓");
    EXPECT_EQ(SpinLabel(Spin::None), " ");
    static_assert(SpinLabel(Spin::Up)=="↑", "constexpr, tied to the enum by a switch");
}
