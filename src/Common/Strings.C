// File: Common/Strings.C List of strings used for human readable output.
module;
#include "tabulate/table.hpp"
using namespace tabulate;

export module qchem.Strings;
import std.compat;

//! \brief MEASURE A TABLE'S CELLS IN DISPLAY WIDTH, AND ONLY WHERE A BYTE COUNT IS NOT ONE (lane S 2026-12-11).  Turns tabulate's
//! multi-byte width probe on for the table, then OFF cell by cell for every all-ASCII cell, whose byte count IS its display width.
//! Width, not bytes: a byte count prints a UTF-8 key (ΔE/E, Δρ) a column or two short.
//! The probe is OURS (cmake/tabulate-override/tabulate/utf8.hpp, lane G 2026-12-15): it reads the code points alone, so it neither
//! reads nor sets a locale.  tabulate's own swapped \c std::locale::global around every cell (glibc has no wcswidth_l): a race with
//! any thread formatting text, and under an unstated locale (LANG=C) the eigenvalue tables' Greek / arrow headers sized one way and
//! printed another, so the padding underflowed and the table printed spaces without end (lane G 2026-12-01; ctest
//! SCFTrace.GoldenTracesUnderThePOSIXLocale, which still guards it).
//! Call it after the last row is added: a cell added later inherits the table's probe.
export void MeasureDisplayWidth(tabulate::Table& t);

export Color l_colors[]={Color::none,Color::cyan,Color::magenta ,Color::red};
export std::string SPDFG[]={"s","p","d","f","g"};
export std::string spins[]={"↓"," ","↑"};
export std::string superscripts[]={"⁰","¹","²","³","⁴","⁵","⁶","⁷","⁸","⁹","¹⁰","¹¹","¹²","¹³","¹⁴","¹⁵","¹⁶","¹⁷","¹⁸"};
export std::string j2s[]={"1/2","3/2","5/2","7/2","9/2"};
//               index:      -4     -3     -2     -1      0       1      2      3
std::string  κ_names1[]={"f⁷/₂","d⁵/₂","p³/₂","s¹/₂","κ=0!","p¹/₂","d³/₂","f⁵/₂"};
export std::string* κ_names=&κ_names1[4];