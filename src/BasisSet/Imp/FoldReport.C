// File: BasisSet/Imp/FoldReport.C  Implementation of qchem.BasisSet.FoldReport (moved verbatim from Common/Imp/Reporting.C, the
// Reporting split R6; the cursor dedup now goes through report::UpsertRow, the stamp through report::ClockStamp).
module qchem.BasisSet.FoldReport;
import std.compat;
import qchem.Reporting;   // json, UpsertRow, ClockStamp

namespace qchem::BasisSet
{

// ONE format for every fold site (see the interface).  Goes to std::cout unconditionally -- a fold that only
// shows up in a json nobody opens is still invisible -- and into the run record as a `folds` row when a
// run is open.  Idempotent (cursor-scoped, below), so a site that re-announces the same fold prints once.

void EmitFold(const std::string& site, size_t nOps, size_t raw, size_t reps, const std::string& note)
{
    const double factor = reps ? double(raw)/double(reps) : 1.0;
    report::json j;
    j["site"]=site; j["ops"]=(long)nOps; j["raw"]=(long)raw; j["reps"]=(long)reps; j["factor"]=factor;
    if (!note.empty()) j["note"]=note;
    // CURSOR-SCOPED DEDUP, on the console as well as in the record.  A site announces UNCONDITIONALLY at its
    // own trigger -- but several triggers repeat per k-block (the V_loc {G}-star fires once per block), and
    // eight identical lines is noise that trains the reader to skip them.  Dedup lives here, at the caller's
    // cursor (A2: the row files under the builder that made the fold, never at the run root, where a later
    // builder of the same site overwrote an earlier one), never in a process-global latch at the call site.
    // A ROW per fold site, the site a FIELD (D-REPORT-TREE-REVIEW C2: "V_loc-long {G}-star" was a key); a site that re-announces
    // with new numbers updates its row in place, so the array keeps first-announcement order.
    if (!report::UpsertRow("folds", "site", j)) return;         // already announced, unchanged
    // ARMED-NESS IS THE REDUCTION, not the op count: some sites know their fold factor but not how many
    // ops produced it (a Fold carries orbits, not the op set), so an absent nOps must not read as "off".
    std::cout << "[fold] " << site << ": ";
    if (reps>=raw)
        std::cout << "NONE (" << raw << " items evaluated in full)";
    else
    {
        if (nOps) std::cout << nOps << " ops, ";
        // std::defaultfloat restores the FORMAT flag but NOT the precision -- leaving cout at 2 for the rest
        // of the run, which silently truncated every energy printed after a fold line ("Etot=-7.1").  Restore
        // both, so a diagnostic can never degrade the numbers the run reports.
        const std::streamsize prec0=std::cout.precision();
        std::cout << raw << " -> " << reps << " representatives = "
                  << std::fixed << std::setprecision(2) << factor << "x" << std::defaultfloat;
        std::cout.precision(prec0);
    }
    if (!note.empty()) std::cout << "  [" << note << "]";
    // STAMPED, like every other item (doc/OpenWork.md item 5): a fold line is one of the most useful
    // "when did this happen" markers a run prints, and it announces at the fold's OWN trigger -- so the
    // stamp says when the site actually folded, not where the line landed in the log.
    std::cout << report::ClockStamp() << std::endl;
}

} // namespace qchem::BasisSet
