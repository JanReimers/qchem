// File: Common/Strings.C List of strings used for human readable output.
module;
#include "tabulate/table.hpp"
using namespace tabulate;

export module qchem.Strings;
import std.compat;

//! \brief The locale every console table measures a cell's DISPLAY width in (tabulate's multi_byte_characters(true) runs wcswidth under
//! \c std::locale(this)).  STATED, so the console's bytes do not depend on the user's environment: unstated it is "", the environment's,
//! and under LANG=C the eigenvalue tables' Greek / arrow headers measured one width when the columns were sized and another when they
//! were printed -- the padding underflowed and the table printed spaces without end (lane G 2026-12-01; ctest
//! SCFTrace.GoldenTracesUnderThePOSIXLocale).  Width, not bytes: a byte count prints a UTF-8 key (ΔE/E, Δρ) a column or two short.
//! C.UTF-8 is built into glibc (>= 2.35), so it exists on any box we run on.
//! KNOWN COST: tabulate's width probe swaps \c std::locale::global around every cell (glibc has no wcswidth_l), so a table printed while
//! another thread formats text can race it -- doc/CleanCode.md; avoiding it needs a patched tabulate.
export constexpr const char* kConsoleWidthLocale="C.UTF-8";

//! \brief MEASURE A TABLE'S CELLS IN DISPLAY WIDTH, AND ONLY WHERE A BYTE COUNT IS NOT ONE (lane S 2026-12-11).  Sets the table's
//! multi-byte width probe under \c kConsoleWidthLocale, then turns it OFF cell by cell for every all-ASCII cell, whose byte count IS
//! its display width.  Same widths, same bytes; but the probe's global locale swap (two std::locale constructions a call, several calls a
//! cell) now runs only on the cells that hold a UTF-8 key (ΔE/E, Δρ).  It was 6.4% of GPW_NaF.Γ_Imp_Anchor's samples (serial perf).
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