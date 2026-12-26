// File: Common/Timing.C  The timing ledger: where a run's wall (and CPU) seconds went, by named bucket and phase; and the peak RSS.
//
// HISTORY.  Its own module since the Reporting split R2 (doc/ReportingSplitDesign.md; module review of qcCommon step 7 finding 1): about 43
// files charge the ledger and 7 of 20 report-interface landings were timing-only, yet each rebuilt every report client.  So this
// interface imports no Reporting; the implementation writes the window's table through Reporting's public face.

//! \brief qchem.Timing: where a run's wall and CPU seconds went, by named bucket; and its peak memory.
//! \ingroup qcCommon
//!
//! Any code can charge its cost to a named bucket: there is one ledger per process, and no object to pass around.  A window reports the
//! buckets charged while it was open, most expensive first.
//!
//! \anchor Timing_usage
//! \par Usage
//! \include Common/examples/Timing.C
//!
//! A calculation's own windows take their groups from the policy layer (\c qchem::policy::RunTimingGroups()).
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

//! \brief A stopwatch for one scope: on destruction it charges the scope's EXCLUSIVE wall time to the bucket \a key.
//!
//! Exclusive means minus any \c Timed scopes inside it, so the buckets do not overlap and add up to the time that was measured.  An
//! enclosing phase whose cost is really in the work it calls shows only its own share.
//!
//! \par CPU time beside wall time
//! A \c Timed opened on the main thread also charges the CPU time of the whole process while it was open, again minus the scopes inside it.
//! So cpu / wall is the number of cores the bucket kept busy: about 1 is a serial phase.  A \c Timed on a worker thread charges no CPU,
//! because the main thread's enclosing bucket already holds it.  OpenMP threads that wait by spinning count as CPU: set
//! OMP_WAIT_POLICY=passive before you read these numbers.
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


// WHY (user 2026-12-05, the molecular cost census): "identify the top 10 time consumers ... Then we can spot unnecessary (extra) calls that
// don't make sense".  Diagnostic only (CLAUDE.md's lighter standard for diagnostics).
//! \brief Names WHO is asking while this scope is open: the phase each charge to the ledger is counted under.
//!
//! A bucket's total and call count say how much and how often.  The phase says for whom (setup, fock, energy, mix, ...), which is what
//! tells a necessary call from an extra one.  Phases nest, and the label is the path: "scf/fock".  A charge with no phase open counts as
//! "setup".  The caller opens the phase around the work it drives; the buckets underneath need no change.
//!
//! The phases are per thread.  A thread that has none open (an OpenMP worker) uses the label the driving thread last set.
//!
//! \par Usage
//! \snippet Common/examples/Timing.C phase
//! From \ref Timing_usage "the module's sample".
class Phase
{
public:
    explicit Phase(std::string name);
    ~Phase();
    Phase(const Phase&)            = delete;
    Phase& operator=(const Phase&) = delete;
};

// The code that OPENS a window names its groups (the Reporting split R4, doc/ReportingSplitDesign.md): the ledger names no phase of
// anybody's run.
//! \brief A total for a \c TimingWindow's table: the sum of every bucket whose name starts with \a prefix, shown as \a total.
//!
//! When \a perIteration is not empty and the window is told its number of iterations, the total divided by that number is shown as
//! \a perIteration.  A calculation's groups are "setup:" and "scf:".  A bucket in no group is still in the table.
//!
//! \ref Timing_usage "Sample"
struct TimingGroup { std::string prefix, total, perIteration; };

// WHY (user 2026-11-22: "we used to have exactly this breakdown at end of every run").  The ledger is process-global, so a test, a session or
// a GUI that runs several calculations would otherwise read one merged total.  The console table is printed ALWAYS, because a facade run
// driven from a test or a session has no report run open, and the breakdown went missing exactly there.  The record keeps the first call
// apart from the rest because an AVERAGE hides a first build behind memo hits, as it hid the LiCoO₂ local PP's one build behind
// "[x2, 1048 s/call]" on 2026-12-05.
//! \brief One run's share of the ledger: the buckets charged since this window opened, or since its last \c Report.
//!
//! The ledger belongs to the whole process and is never cleared.  A window remembers it at open and reports the difference, so windows can
//! nest and overlap.
//!
//! \par Who opens one
//! Every \c Calculation holds a window and reports at the end of each \c Converge, unless a DRIVER window is open around it: a point of a
//! geometry series, a whole geometry run, a deck run.  The driver's report then covers the calculation, and nothing is printed twice.
//!
//! \par What the table holds
//!   - The buckets by cost, each with its seconds, its number of calls and its seconds per call.  A bucket called more than once also
//!     shows its first call apart from the rest, and the calls per phase when more than one phase asked.
//!   - The peak memory.
//!   - Each \c TimingGroup's total, and its share per iteration.
//!   - The window's wall time, and the part of it no bucket covers.  A bucket filled by worker threads adds up THREAD seconds, so that
//!     remainder can be negative.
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
    // WHY BOTH NUMBERS (user, 2026-09-07): "for performance work we always need to report pre-SCF startup time and then average
    // seconds/iteration so that #iterations does not muck up the interpretation."  MEASURED CASE: on the Si supercell ladder the 8-atom
    // rung came out FASTER than the 4-atom one (3.57 s against 6.09 s) purely because it converged in 8 iterations against 12.
    //! \param nIterations  SCF iterations in the window.  Above 0 it adds each group's share per iteration.  Compare two runs by their setup
    //! time and their seconds per iteration, never by their totals: a run can look faster only because it took fewer iterations.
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

//! \brief The most memory this process has held so far, in MB (Linux \c VmHWM, the high-water mark of its resident memory).  0 when
//! unavailable.  This, not the memory held now, says whether a run fits a machine.
double PeakRSS_MB();

} // export namespace qchem::report
