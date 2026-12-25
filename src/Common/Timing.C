// File: Common/Timing.C  The timing ledger: where a run's wall (and CPU) seconds went, by named bucket and phase; and the peak RSS.
//! \file Common/Timing.C
//! \brief qchem.Timing: \c Timed, \c Phase, \c AddTime, \c TimingWindow and \c PeakRSS_MB, in namespace \c qchem::report.

//! \brief qchem.Timing: the timing ledger (where a run's wall and CPU seconds went, by named bucket), its windows, and the peak RSS.
//! \ingroup qcCommon
//!
//! \anchor Timing_usage
//! \par Usage
//! \code
//! import qchem.Timing;
//! namespace rpt = qchem::report;
//! {
//!     rpt::Timed t("scf: Fock build");            // charges this scope's wall time to the bucket
//!     BuildFock();
//! }
//! rpt::AddTime("setup: grid", seconds);           // or charge a measured time directly
//! // A driver opens a window; at its end Breakdown() tabulates the buckets charged inside it:
//! rpt::TimingWindow window("calculation", true,
//!                          {{"setup:", "SETUP TOTAL (pre-SCF, s)", ""}, {"scf:", "SCF TOTAL (s)", "SCF s/ITERATION"}});
//! ...
//! auto table = window.Breakdown(nIterations);     // the buckets, then each group's total and s/iteration
//! \endcode
//! The production windows take their groups from the policy layer (\c qchem::policy::RunTimingGroups()).
//!
//! \par Design
//! Its own module (the Reporting split R2, doc/ReportingSplitDesign.md; module review of qcCommon step 7 finding 1): about 43 files charge
//! the ledger and 7 of 20 report-interface landings were timing-only, yet each rebuilt every report client.  The interface imports no
//! Reporting: a file that only times its work does not rebuild when the report's interface changes.  The implementation writes the
//! window's table through Reporting's public face.
export module qchem.Timing;
import std.compat;
import qchem.Json;   // nlohmann::ordered_json, TimingWindow::Breakdown's record

export namespace qchem::report {

//============================================================================
// Timing ledger -- a process-global {label -> accumulated wall seconds} map, so ANY layer can charge
// its cost to a named bucket with no plumbing (the same no-refs-threaded philosophy as the cursor).
// The point is DISCOVERY: instrument every suspected setup/iteration site, emit once at run end sorted
// by cost, and whatever dominates simply shows up (the "where did my 300 s go" report).
//============================================================================

//! Accumulate \a seconds of wall time under \a key (creates the bucket on first use), and COUNT the call.
//! The count is what makes two buckets comparable: a total is only meaningful against another total when
//! both fire at the same cadence, and a per-iteration bucket beside a once-per-run one reads as a win that
//! is not there.  \c TimingWindow prints the per-call price for any bucket that fired more than once.
//! \note Entries charging no time (a scope whose body delegated entirely to a nested \c Timed) are NOT
//! counted -- the time is exclusive, so counting them would divide real work by inflated entries.
void AddTime(const std::string& key, double seconds);

//! \brief RAII stopwatch: charges the scope's EXCLUSIVE wall time -- elapsed MINUS any enclosed Timed scopes --
//! to \a key on destruction (a thread-less stack tracks nesting).
//!
//! So the emitted buckets are DISJOINT
//! and sum to the instrumented wall time: an enclosing phase ("seed + ortho") whose cost is really its
//! lazy children ("local-PP", "streams") shows only its own residue, and the sorted-by-cost table needs
//! no indentation to read truthfully.
//!
//! CPU BESIDE WALL (lane S 2026-12-19, the threading census, OpenWork §4 G9: "a per-phase ledger (wall and CPU per bucket)"): a Timed
//! opened on the MAIN thread also charges its exclusive PROCESS CPU (std::clock: every thread's CPU while it was open, its children's
//! subtracted), so cpu / wall is the cores the bucket kept busy: ~1 is a serial phase.  Off the main thread (an outer-loop worker) no CPU
//! is charged (the main thread's enclosing bucket already holds it).  OpenMP spin-waiting counts as CPU: read it under
//! OMP_WAIT_POLICY=passive.  Diagnostic only: it changes no number.
//!
//! \ref Timing_usage "Sample"
class Timed
{
public:
    explicit Timed(std::string key);
    ~Timed();
    Timed(const Timed&)            = delete;
    Timed& operator=(const Timed&) = delete;
private:
    std::string itsKey;
    long long   itsT0;   //!< steady_clock ns at construction (opaque here; <chrono> stays in the impl)
    double      itsCpu0; //!< process CPU seconds (std::clock, every thread) at construction; < 0 off the main thread
};


//! \brief RAII: the SCF PHASE the ledger charges each call to while this scope is open (user 2026-12-05, the molecular cost census:
//! "identify the top 10 time consumers ... Then we can spot unnecessary (extra) calls that don't make sense").  A bucket's total and
//! count say how much and how often; the phase says WHO asked (setup, pilot, refresh, fock, energy, mix, residual, ...), which is what
//! tells a necessary call from an extra one.  Phases NEST and the label is the path ("scf/fock", "pilot/linesearch"); a call charged
//! with no phase open is "setup".  The caller opens the phase around the work it drives; the buckets underneath need no change.
//! DIAGNOSTIC ONLY: it changes no number (CLAUDE.md's lighter standard for diagnostics).  The stack is per thread; a thread with none
//! open (an outer-loop or OpenMP worker) charges the label the driving thread last set, which is exact for a serial run.
//!
//! \par Usage
//! \code
//! {
//!     const rpt::Phase phase("mix");           // who is asking; phases nest ("scf/mix")
//!     const rpt::Timed t("scf: density mix");  // what it costs: charged to this bucket under that phase
//!     Mix();
//! }
//! \endcode
//! See also \ref Timing_usage "the module's sample".
class Phase
{
public:
    explicit Phase(std::string name);
    ~Phase();
    Phase(const Phase&)            = delete;
    Phase& operator=(const Phase&) = delete;
};

//! \brief A TOTAL a \c TimingWindow's table sums: every bucket whose name starts with \a prefix, filed under \a total; and, when
//! \a perIteration is named and the window is told its iteration count, that total over the count under \a perIteration.
//! The code that OPENS a window names its groups (the Reporting split R4, doc/ReportingSplitDesign.md: the ledger names no phase of
//! anybody's run).  A calculation's are the policy layer's \c RunTimingGroups: "setup:" and "scf:".  The bucket WRITERS name their
//! buckets by that convention; a bucket in no group is still in the table, and in the unbucketed remainder's complement.
//!
//! \ref Timing_usage "Sample"
struct TimingGroup { std::string prefix, total, perIteration; };

//! \brief ONE RUN'S SHARE of the ledger: the buckets charged since this window opened (or since its last \c Report), never the process's
//! total (user 2026-11-22: "we used to have exactly this breakdown at end of every run").  The ledger is process-global, so a test, a
//! session or a GUI that runs several calculations would otherwise read one merged total; a window snapshots it at open and reports
//! the DIFFERENCE, so windows nest and overlap freely and nothing clears the ledger under another reader.
//!
//! WHO OPENS ONE.  Every \c Calculation holds one from its construction and reports at the end of each \c Converge -- unless a DRIVER
//! window is open around it: a geometry point (\c SolidSession / \c MoleculeSession \c ConvergeAt: build + SCF + forces + stress), a
//! geometry run's total, a deck run.  The driver's report then covers the calculation's, and the point is not printed twice.
//!
//! WHERE IT GOES (the report rules: the caller sets the context, the callee writes one level in).  \c Report writes the table
//! cursor-relative as \a key when a run is open, so a point's breakdown sits in the row its caller opened; and it prints the table on
//! the console ALWAYS, headed "[timing] <label>", because a facade run driven from a test or a session has no report run open and was
//! silent (the breakdown went missing exactly there).  Rows: the buckets by cost, each KEYED BY ITS NAME with {seconds, calls, perCall} (the console
//! label adds \c [xN, first F s, rest R s/call] when a bucket fired more than once, and the calls per phase when more than one phase
//! asked; the record adds {first, restPerCall, min, max} and {phases: {label: {calls, seconds}}}: an AVERAGE hides a first build behind
//! memo hits, as it hid the LiCoO₂ local PP's one build behind "[x2, 1048 s/call]" on 2026-12-05), peak RSS, each \c TimingGroup's total (the
//! policy layer's: SETUP TOTAL of the "setup:" buckets, SCF TOTAL of the "scf:" ones) and its per-iteration share when \a nIterations > 0, the window's
//! WALL and the UNBUCKETED remainder (wall minus every bucket: what nothing names).  Bucket seconds are wall seconds of the charging
//! thread; a bucket filled by outer-loop workers sums THREAD-seconds (see the ledger note), so the remainder can be negative there.
//!
//! \ref Timing_usage "Sample"
class TimingWindow
{
public:
    //! \param label   what the window measures ("NaF twin point 1", "geometry run total"); heads the console table.
    //! \param driver  true for a point / a run total / a deck: while one is open, a calculation's own window stays quiet.
    //! \param groups  the totals its table sums (\c TimingGroup), in the order they print; none = the buckets alone.
    explicit TimingWindow(std::string label, bool driver=true, std::vector<TimingGroup> groups={});
    ~TimingWindow();
    TimingWindow(const TimingWindow&)            = delete;
    TimingWindow& operator=(const TimingWindow&) = delete;
    //! The buckets charged since the window opened (or since the last \c Report / \c Restart), as the table described above.
    //! \param nIterations  SCF iterations in the window.  >0 adds each group's per-iteration share (SCF s/ITERATION beside the SETUP total).  ⚠ WHY BOTH ARE MANDATORY FOR PERF
    //! WORK (user, 2026-09-07): *"for performance work we always need to report pre-SCF startup time and then average seconds/iteration so
    //! that #iterations does not muck up the interpretation."*  MEASURED CASE: on the Si supercell ladder the 8-atom rung came out FASTER
    //! than the 4-atom one (3.57 s against 6.09 s) purely because it converged in 8 iterations against 12.
    nlohmann::ordered_json Breakdown(size_t nIterations=0) const;   // = report::json (qchem.Reporting's alias)
    //! Write \c Breakdown as \a key at the cursor (when a run is open) and on the console, headed by \a label (the window's own when
    //! empty: a calculation knows its name only after it is built); then restart the window.
    void Report(size_t nIterations=0, const std::string& key="timing", const std::string& label="");
    //! Start the window again from now, reporting nothing (what a quiet calculation does, so its next report is its own).
    void Restart();
    //! Is a DRIVER window open on any thread?  A calculation's window reports only when none is.
    static bool DriverOpen();
private:
    std::string                   itsLabel;
    bool                          itsDriver;
    std::vector<TimingGroup>      itsGroups;  //!< the totals the table sums (the opener's)
    std::map<std::string,double>  itsTimes;   //!< the ledger at open (or at the last Report / Restart)
    std::map<std::string,size_t>  itsCalls;   //!< also each bucket's first per-call sample in this window (the samples are indexed by count)
    std::map<std::string,std::map<std::string,std::pair<size_t,double>>> itsPhases;   //!< per bucket, per phase label: {calls, seconds}
    std::map<std::string,double>  itsCpu;     //!< the ledger's process-CPU seconds at open (main-thread buckets only; see \c Timed)
    long long                     itsT0;      //!< steady_clock ns at open (or at the last Report / Restart)
};

//! \brief PEAK resident set size of this process, in MB (Linux \c VmHWM: the high-water mark, not the
//! instantaneous \c VmRSS).  0 when unavailable.
//!
//! The HIGH-WATER mark is the number that matters for the CP2K comparison and for whether a cell fits the
//! box at all: an instantaneous reading taken after the streams are released, or between two peaks, tells
//! you nothing about what the run actually demanded (doc/OpenWork.md Step 1 — RAM is half that table, and
//! neither code was reporting it).
double PeakRSS_MB();

} // export namespace qchem::report
