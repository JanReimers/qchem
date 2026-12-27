// File: Common/FormatGuard.C  A print that changes a stream's format restores it.
//
// HISTORY.  Its own module since the Reporting split R1 (doc/ReportingSplitDesign.md; module review of qcCommon step 7 finding 1): about 35
// files use the guard, 20 of them nothing else of qchem.Reporting, yet every edit of the report's interface rebuilt them all.

//! \brief qchem.FormatGuard: a print that changes a stream's format puts it back.
//! \ingroup qcCommon
//!
//! \anchor FormatGuard_usage
//! \par Usage
//! \include Common/examples/FormatGuard.C
export module qchem.FormatGuard;
import std;

export namespace qchem
{
// WHY (OpenWork "cout precision leaks between prints", 2026-11-10): a setprecision(1) left behind by one diagnostic printed the solid
// banner's mixing alpha 0.45 as 0.5, and an earlier fold line truncated every later energy to "Etot=-7.1".
//! \brief Remembers a stream's flags, precision and fill, and puts them back when the scope ends.
//!
//! \c std::cout's format is global: a \c setprecision left behind by one print changes every number printed after it.  Open a guard at the
//! top of any scope that sends \c setprecision, \c fixed, \c scientific, \c showpos or \c setfill to a shared stream.  (\c setw needs
//! none: it resets itself after one item.)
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
