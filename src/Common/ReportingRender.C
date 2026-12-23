// File: Common/ReportingRender.C  The report's renderers and format hints: json -> console text, json -> json text.
//! \file
//! \brief qchem.Reporting.Render: \c RenderConsole, \c RenderJson, \c FormatHint and \c HintFor, in namespace \c qchem::report.
//!
//! Its own module (the Reporting split R3, doc/ReportingSplitDesign.md; module review of qcCommon step 7 finding 1): the run report's
//! own console sink renders every section, so almost no client calls a renderer itself -- the few that do (a CLI's grouped table, the
//! timing window's table, the renderer's tests) import this.  A renderer edit (4 of 20 report-interface landings) now rebuilds those,
//! not every report client.  The console switch (\c SetConsole, \c ClearConsole, \c Detail) stays in qchem.Reporting.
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

//! The trivial renderer: the model, verbatim (for the GUI/HDF5).
std::string RenderJson(const json& node);

//============================================================================
// Format hints -- field name -> unit + precision, consulted by RenderConsole so
// units live HERE (and in the schema doc), never baked into the data values.
// Unknown fields fall back to a %g-ish default.
//============================================================================
struct FormatHint { std::string unit; int precision; bool fixed = false; };  //!< fixed => decimal places, not sig-figs
FormatHint HintFor(const std::string& field);

} // export namespace qchem::report
