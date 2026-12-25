// File: Common/Strings.C  The console tables' display-width probe.
//! \file Common/Strings.C
//! \brief qchem.Strings: \c MeasureDisplayWidth, which makes a tabulate table measure UTF-8 cells in display columns.
//
// (The physics labels -- l letters, j, superscripts, the spin arrow -- moved to qcSymmetry, beside the quantum numbers they label, and
// the level colours to their one client, Blocked_WF: qcCommon review, user ruling 2026-12-22.)
module;
namespace tabulate { class Table; }   // declared, not included: tabulate stays out of this BMI; the Imp and the callers include it

//! \brief qchem.Strings: \c MeasureDisplayWidth, so a console table lines up when its cells hold UTF-8 (Γ, superscripts, arrows).
//! \ingroup qcCommon
//!
//! tabulate counts bytes, so a cell holding "3d⁵ ↑" is measured too wide and the columns drift.  Call this on a table before printing it.
//!
//! \anchor Strings_usage
//! \par Usage
//! \code
//! #include "tabulate/table.hpp"
//! import qchem.Strings;
//! tabulate::Table t;
//! t.add_row({"irrep", "occ"});
//! t.add_row({"Γ₁", "2"});
//! qchem::MeasureDisplayWidth(t);   // measure the UTF-8 cells in display columns
//! std::cout << t << "\n";
//! \endcode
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
