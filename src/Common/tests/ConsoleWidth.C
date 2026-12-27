// File: Common/tests/ConsoleWidth.C  The console tables' display-width probe: ours, from the code points, with no locale (lane G 2026-12-15).
#include "gtest/gtest.h"
#include "tabulate/table.hpp"
import std.compat;
import qchem.Strings;

using tabulate::qchem_width::DisplayWidth;

//! One column a CHARACTER, as glibc's C.UTF-8 wcswidth counted it -- the bytes our tables print.
TEST(ConsoleWidth, DisplayWidthCountsColumnsNotBytes)
{
    EXPECT_EQ(DisplayWidth(""), 0);
    EXPECT_EQ(DisplayWidth("Etot"), 4);
    EXPECT_EQ(DisplayWidth("ΔE/E"), 4)   << "Greek: one column, two bytes";
    EXPECT_EQ(DisplayWidth("Δρ"), 2);
    EXPECT_EQ(DisplayWidth("⁰¹²↑↓"), 5) << "superscripts and arrows";
    EXPECT_EQ(DisplayWidth("f⁷/₂"), 4)  << "subscripts";
    EXPECT_EQ(DisplayWidth("é"), 1) << "a combining accent takes no column";
    EXPECT_EQ(DisplayWidth("中文"), 4)    << "East Asian wide: two columns each";
    EXPECT_EQ(DisplayWidth("\xff"), -1)   << "not UTF-8";
    EXPECT_EQ(DisplayWidth("\xff\x80\x80"), -1) << "0xF5..0xFF never lead a sequence, even with continuation bytes after them";
    EXPECT_EQ(DisplayWidth("\xf8\x88\x80\x80"), -1) << "nor a 5-byte form";
    EXPECT_EQ(DisplayWidth("\x80"), -1)   << "a stray continuation byte";
    EXPECT_EQ(DisplayWidth("\xc0\x80"), -1) << "an overlong two-byte form";
    EXPECT_EQ(DisplayWidth("\xce"), -1)   << "a truncated sequence";
    EXPECT_EQ(DisplayWidth("a\tb"), -1)   << "a control character: wcswidth's -1, so tabulate falls back";
}

//! A table holding UTF-8 keys pads every line to ONE display width under the POSIX locale, and leaves the global locale as it was:
//! the probe reads the code points, never a locale (tabulate's own swapped std::locale::global around every cell).
TEST(ConsoleWidth, ATableIsAlignedUnderThePOSIXLocaleAndLeavesTheLocaleAlone)
{
    const std::locale before=std::locale::global(std::locale::classic());
    tabulate::Table t;
    t.add_row({"ΔE/E", "1.0e-06"});
    t.add_row({"Δρ",   "2.5e-07"});
    t.add_row({"Etot", "-76.0241"});
    qchem::MeasureDisplayWidth(t);
    const std::string out=t.str();
    EXPECT_EQ(std::locale().name(), std::locale::classic().name());
    std::istringstream in(out);
    std::vector<int> widths;
    for (std::string line; std::getline(in, line); ) widths.push_back(DisplayWidth(line));
    std::locale::global(before);
    ASSERT_GE(widths.size(), 3u);
    for (int w : widths) EXPECT_EQ(w, widths.front()) << out;
}
