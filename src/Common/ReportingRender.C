// File: Common/ReportingRender.C  The report's renderers: json -> console text, json -> json text.
//
// HISTORY.  Its own module since the Reporting split R3 (doc/ReportingSplitDesign.md; module review of qcCommon step 7 finding 1): the
// console sink renders every section, so almost no client calls a renderer itself.  The few that do (a CLI's grouped table, the timing
// window's table, the renderer's tests) import this, and a renderer edit (4 of 20 report-interface landings) rebuilds only those.  The
// console switch (SetConsole, ClearConsole, Detail) stays in qchem.Reporting.

//! \brief qchem.Reporting.Render: the run report's renderers, json to console text and json to json text.
//! \ingroup qcCommon
//!
//! Most code never calls these: the report's console prints each section as it closes.  The overview is \ref run_report "The run report".
//!
//! \anchor ReportingRender_usage
//! \par Usage
//! \include Common/examples/ReportingRender.C
export module qchem.Reporting.Render;
import std.compat;
export import qchem.Reporting;   // json, Detail: the renderers' argument types

export namespace qchem::report {

//============================================================================
// Renderers -- json -> representation.  The SINK (stdout, a file, a rolling log,
// an HDF5 group) is just the caller's ostream; the renderer stays GENERIC.
//============================================================================

//! Generic console renderer: layout INFERRED from json structure -- an object of
//! scalars renders as a two-column key/value table, an array of uniform objects as
//! a multi-column table (>=2 rows), anything more nested as an indented tree.  NO
//! per-section renderers; renders ANY subtree (that is what makes Emit incremental).
void RenderConsole(const json& node, std::ostream& os, Detail = Detail::Normal);

//! \brief One row of a table written as it grows (\c TableFile): \a row's scalar members in fixed-width cells, and their titles likewise.
//! The widths come from the titles alone, so every row with the same members lines up under the same titles.
std::string TextTitles(const json& row);
std::string TextRow(const json& row);

//! The trivial renderer: the model, verbatim (for the GUI/HDF5).
std::string RenderJson(const json& node);

// (The field -> unit table, FormatHint / HintFor, is gone: a value's unit travels with it, report::Set with a report::Unit, and the
//  renderer reads the node's "@units" sidecar.  Reporting split R4, user ruling 2026-12-23 "Carried with value".)

} // export namespace qchem::report
