// File: Common/Strings.C  The console tables' display-width probe.
//
// HISTORY.  The physics labels (l letters, j, superscripts, the spin arrow) moved to qcSymmetry, beside the quantum numbers they label, and
// the level colours to their one client, Blocked_WF: qcCommon review, user ruling 2026-12-22.
// The probe is OURS (cmake/tabulate-override/tabulate/utf8.hpp, lane G 2026-12-15): it reads the code points alone, so it neither reads nor
// sets a locale.  tabulate's own swapped std::locale::global around every cell (glibc has no wcswidth_l): a race with any thread
// formatting text, and under an unstated locale (LANG=C) the eigenvalue tables' Greek / arrow headers sized one way and printed another,
// so the padding underflowed and the table printed spaces without end (lane G 2026-12-01; ctest SCFTrace.GoldenTracesUnderThePOSIXLocale
// still guards it).
module;
namespace tabulate { class Table; }   // declared, not included: tabulate stays out of this BMI; the Imp and the callers include it

//! \brief qchem.Strings: \c MeasureDisplayWidth, so a console table lines up when its cells hold UTF-8 (Γ, superscripts, arrows).
//! \ingroup qcCommon
//!
//! The table library, tabulate, counts bytes, so a cell holding "3d⁵ ↑" is measured too wide and the columns drift.
//!
//! \anchor Strings_usage
//! \par Usage
//! \include Common/examples/Strings.C
export module qchem.Strings;
import std.compat;

//! \brief Make table \a t measure its cells in display columns instead of bytes, so UTF-8 text (ΔE/E, Δρ) lines up.
//!
//! Call it after the last row is added.  It switches tabulate's own width probe on for the cells that need it, and off for plain ASCII
//! cells, where the byte count is already right.  It neither reads nor sets a locale.
export namespace qchem { void MeasureDisplayWidth(tabulate::Table& t); }
