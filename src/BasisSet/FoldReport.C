// File: BasisSet/FoldReport.C  THE ONE FORMAT every symmetry-fold site announces itself in (console line + a `folds` row in the report).
//! \file
//! \ingroup qcBasisSet
//! \brief qchem.BasisSet.FoldReport: \c EmitFold.
//!
//! Moved here from qchem.Reporting (the Reporting split R6, doc/ReportingSplitDesign.md; module review of qcCommon step 7 finding 1):
//! every fold site is a basis set's (the delta fit's star-average, the collocation pair terms, the V_loc {G}-stars), so a fold edit
//! rebuilds qcBasisSet's family, not every report client.  It writes through the report's public face (\c UpsertRow, \c ClockStamp).
export module qchem.BasisSet.FoldReport;
import std.compat;

export namespace qchem::BasisSet
{
//! \brief Announce ONE symmetry FOLD, in the one format every fold site uses.
//!
//! WHY THIS EXISTS (doc/OpenWork.md Step 0b; standing user complaint): the folds are the largest
//! reductions in the code — 12–24× on a magnetic group, up to 48× cubic, 71× measured on the pair-stream
//! cache — and until now NONE of them printed anything.  A reduction nobody can see is a reduction nobody
//! trusts, and an ARMED fold is indistinguishable on the console from a disarmed one, which is exactly how
//! an opt-in 71× lever stays opt-in for months.  So every site that folds says so, in one line, ALWAYS —
//! including when it did NOT fold, because "no fold here" is the more actionable message.
//! WHERE IT FILES (D-REPORT-TREE-REVIEW A2, lane B 2026-12-03): a `folds` row {site, ops, raw, reps, factor[, note]} AT THE CALLER'S
//! CURSOR, so each fold files under the builder that made it -- the seed's δ fit under the seed, the SCF's XC mesh under its Hamiltonian.
//! Run-root rows let a later builder of the same site overwrite an earlier one (the seed's 72250-point mesh replaced the SCF's 71344).
//! A site that re-announces at the same cursor updates its row (the dedup is cursor-scoped).
//! \param site  where the fold acts ("XC mesh", "collocation streams", "V_loc {G}-star", …)
//! \param nOps  ops the DENSITY is averaged over by this fold (0 = none, or not reported: a magnetic fold's op count is known, others'
//!               may not be).  NOT a mesh's own invariance: a FREE run's XC mesh is built invariant under the detected point group
//!               (`pointGroupOps` N, symmetric numerics) but the density is NOT averaged, so its fold reads NONE with ops 0 beside it.
//! \param raw   items before folding.
//! \param reps  items actually evaluated.  Factor = raw/reps.
//! \param note  optional qualifier (e.g. "magnetic (Shubnikov)", "opt-in GPW_STREAM_FOLD").
void EmitFold(const std::string& site, size_t nOps, size_t raw, size_t reps,
              const std::string& note = std::string());

} // export namespace qchem::BasisSet
