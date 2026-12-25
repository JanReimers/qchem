// File: Common/FormatGuard.C  A print that changes a stream's format restores it.
//! \file Common/FormatGuard.C
//! \brief qchem.FormatGuard: an RAII guard that puts back a stream's flags, precision and fill.

//! \brief qchem.FormatGuard: a print that changes a stream's format puts it back.
//! \ingroup qcCommon
//!
//! \anchor FormatGuard_usage
//! \par Usage
//! \code
//! import qchem.FormatGuard;
//! {
//!     qchem::FormatGuard keep(std::cout);   // saves flags, precision and fill
//!     std::cout << std::fixed << std::setprecision(10) << E << "\n";
//! }                                         // restored here, also on an exception
//! \endcode
//!
//! \par Design
//! Its own module (the Reporting split R1, doc/ReportingSplitDesign.md; module review of qcCommon step 7 finding 1): about 35 files
//! use the guard, and 20 of them used nothing else of qchem.Reporting, yet every edit of the report's interface rebuilt them all.
export module qchem.FormatGuard;
import std;

export namespace qchem
{
//! \brief A print that changes a stream's format restores it (OpenWork "cout precision leaks between prints", 2026-11-10).
//!
//! cout's format is GLOBAL state: a setprecision(1) left behind by one diagnostic printed the solid banner's mixing alpha 0.45 as
//! 0.5, and an earlier fold line truncated every later energy to "Etot=-7.1".  Open one at the top of any scope that sends a
//! manipulator (setprecision, fixed, scientific, showpos, setfill) to a shared stream; it puts back the flags, the precision and the
//! fill when the scope ends.  (setw needs none: it resets itself after one item.)
//!
//! \ref FormatGuard_usage "Sample"
class FormatGuard
{
public:
    explicit FormatGuard(std::ostream& os) : itsOs(os), itsFlags(os.flags()), itsPrecision(os.precision()), itsFill(os.fill()) {}
    ~FormatGuard() {itsOs.flags(itsFlags); itsOs.precision(itsPrecision); itsOs.fill(itsFill);}
    FormatGuard(const FormatGuard&) = delete;
    FormatGuard& operator=(const FormatGuard&) = delete;
private:
    std::ostream&           itsOs;
    std::ios_base::fmtflags itsFlags;
    std::streamsize         itsPrecision;
    char                    itsFill;
};
} // export namespace qchem
