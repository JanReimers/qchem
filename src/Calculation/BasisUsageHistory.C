// File: Calculation/BasisUsageHistory.C  The run report's basis-usage blocks, and policy BasisUsageHistory (their size cap).
//! \file Calculation/BasisUsageHistory.C
//! \brief The run report's basis-usage blocks, and policy BasisUsageHistory (their size cap).
//! \ingroup qchem
//
// CleanCode D-EMITAT-LOOP (user ruling 2026-12-02, (b) with the usage kept outside the rows, and its heat-map extension: "This data
// would be excellent for making a popout heat map in GUI.  It would let the user see holes and hopping etc. ... this should stay in the
// json so the GUI can get at it.").  Every SCF iteration row carries its basis usage (SCFIterator::IterationRow::usage: per block, each
// basis function's occupation-weighted population; a crystal's k-blocks summed per spin).  A facade keeps the rows' usage here as they
// arrive and files, where its SCF ends, one level in under that SCF's scope (D-REPORT-TREE-REVIEW, controller 2026-12-03):
//   scf.basisUsage.usage         the LAST iterate's, at full precision, as rows {irrep, index, pop} (tests and valgen sum it);
//   scf.basisUsage.usageHistory  every kept iteration's, rounded to 1e-4: {irreps: [labels], every: n, iterations: [i...], pop: [[[...]...]...]}
//                       (pop[r][b][i]: kept row r, block b, function i).
// POLICY BasisUsageHistory caps the history near 1 MB of json: above it, every n-th iteration plus the last (n doubling as the run grows),
// reported as a policy row when it fires.  MnO AFM-II (~200 KB) fits whole.
export module qchem.BasisUsageHistory;
import std.compat;
import qchem.SCFIterator;   // IterationRow

export namespace qchem::policy
{

//! \brief The basis usage of one SCF's iteration rows, kept under the history cap (see the file note).
class BasisUsageHistory
{
public:
    //! The cap on the filed history, in bytes of json (the spec's ~1 MB).
    static constexpr double kCapBytes = 1024.0*1024.0;
    //! Bytes of json per kept value: a population rounded to 1e-4 prints as at most 7 characters ("-0.0001", "12.3456" past ten
    //! electrons is rarer than it is long) plus its separator.  An ESTIMATE for the cap, not a measurement: the cap is a budget.
    static constexpr double kBytesPerValue = 8.0;
    //! Keep \a row's usage under the cap (always as the candidate last).
    void Add(const SCFIterator::IterationRow& row);
    //! Write \c usage (the last row's, full precision) and \c usageHistory at the CURSOR -- the caller opens the \c basis scope -- and
    //! forget the rows: the next SCF (a schedule's next stage) files its own.  Nothing without a row carrying usage.
    void File();
    //! File the policy row (verdict Choose) when the cap thinned the history this SCF; at the caller's cursor.  Call before \c File.
    void ReportThinning() const;
    void Clear();
private:
    struct Kept { size_t position; size_t iteration; std::vector<rvec_t> pop; };   //!< pop rounded to 1e-4, block by block
    std::vector<Kept>                          itsKept;      //!< every itsEvery-th row (positions 1, 1+n, 1+2n, ...)
    std::optional<SCFIterator::IterationRow>   itsLast;      //!< the last row, full precision: usage and the history's last entry
    size_t                                     itsSeen  = 0; //!< rows added this SCF
    size_t                                     itsEvery = 1; //!< the stride the cap set
    size_t                                     itsValuesPerRow = 0;
};

} // namespace qchem::policy
