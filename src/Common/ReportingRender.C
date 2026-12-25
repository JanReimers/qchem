// File: Common/ReportingRender.C  The report's renderers and format hints: json -> console text, json -> json text.
//! \file Common/ReportingRender.C
//! \brief qchem.Reporting.Render: \c RenderConsole and \c RenderJson, in namespace \c qchem::report.

//! \brief qchem.Reporting.Render: the run report's renderers, json to console text and json to json text.
//! \ingroup qcCommon
//!
//! Most code never calls these: the report's console sink renders each section as it closes.  The overview is \ref run_report
//! "The run report".
//!
//! \anchor ReportingRender_usage
//! \par Usage
//! \code
//! import qchem.Reporting.Render;
//! namespace rpt = qchem::report;
//! rpt::RenderConsole(rpt::GlobalReport(), std::cout, rpt::Detail::Verbose);   // the whole record, as the console shows it
//! std::string text = rpt::RenderJson(rpt::GlobalReport());                    // for a file or the GUI
//! \endcode
//!
//! \par Design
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

// (The field -> unit table, FormatHint / HintFor, is gone: a value's unit travels with it, report::Set with a report::Unit, and the
//  renderer reads the node's "@units" sidecar.  Reporting split R4, user ruling 2026-12-23 "Carried with value".)

} // export namespace qchem::report
