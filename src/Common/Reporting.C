// File: Common/Reporting.C  A JSON-ready reporting layer -- the report IS json.
//
//   Data providers write key-free into CurrentRunReport(); renderers turn the
//   json into console text (a single GENERIC renderer -- table vs tree, layout
//   INFERRED from the json's structure, NO per-section renderers) or a json
//   string for the GUI/HDF5.  See doc/RunReportPlan.md for the full design.
//
//   Typed physics, schemaless display: a report is display, not physics, so we
//   trade compile-time key-safety for an extensible schema and recover it with
//   thin typed writer helpers + a schema-check unit test.
export module qchem.Reporting;
import std.compat;
import qchem.Json;   // nlohmann::json, from its ONE owner (Common/Json.C)

export namespace qchem::report {

//! The report data model IS an nlohmann json.  ordered_json keeps sections in the
//! order providers emit them (a plain json object would sort keys alphabetically).
using json = nlohmann::ordered_json;

//! Console verbosity.  A CONSOLE-ONLY concern: providers ALWAYS store everything,
//! so the json/GUI/HDF5 record is always complete; the level only decides how much
//! of that complete report RenderConsole SHOWS.  (Orthogonal to layout, which comes
//! from structure.)
enum class Detail { Terse, Normal, Verbose };

//============================================================================
// The sink -- a GLOBAL singleton (like the integral Cache and the Report* toggles).
//
// Providers write key-free into CurrentRunReport() at their current print site --
// no new parameters, they never see a run key.  The orchestrator brackets a run
// with Begin/End: Begin pushes a fresh current report, End files it into
// GlobalReport() under "<name>@<startTime>#<seq>" (seq: the process's run counter, zero-padded, so two runs of one name
// in one second keep separate keys).  Runs NEST (the HF/DHF SAD bootstrap):
// each Begin/End pair is its own context and its own top-level GlobalReport key, so
// nested + sequential runs coexist in the json; a depth counter keeps the CONSOLE
// quiet below depth 1.  Setup is single-threaded (OMP only parallelises pair loops,
// which never write the report), so no locking is needed.
//============================================================================

//! The active run's document -- the key-free write target for data providers.
//! Undefined behaviour to call outside a Begin/End bracket (asserts in debug).
json& CurrentRunReport();

//! Every run ever begun, keyed "<name>@<startTime>#<seq>" (the GUI/HDF5 record).  The key is UNIQUE in the process; a
//! reader finds a run by the prefix "<name>@" and takes the LAST match as the newest (the object keeps End order).  Each
//! run's root also says what it is: \c filed {name, startTime, seq}, plus \c parent (the key of the run that was open when it
//! began) for a NESTED run.
const json& GlobalReport();

//! The runs NESTED in the current run that have already ended: every filed run whose \c filed.parent chain reaches the current
//! run, keyed as in GlobalReport, in the order they ended (a pilot's reference runs, an audit's reference, a seed's bootstrap).
//! What a copy of the current run (a saved record) carries beside it, so the nested runs' facts are not left behind in the
//! process.  An empty object when no run is open or none nested.
json NestedRuns();

//! Drop all accumulated runs from GlobalReport (a test/utility hook, like Cache::Clear;
//! also the seam a long-lived process uses to bound retention).  No run may be open.
void ClearGlobal();

//! Open a run.  The common form auto-stamps startTime with NowIso() -- production
//! callers should NOT have to remember a timestamp.
void Begin(const std::string& name);

//! Explicit-timestamp overload: the deterministic seam for tests / reproducible
//! runs (a fixed string keeps a golden-ish render stable; the wall clock does not).
void Begin(const std::string& name, const std::string& startTime);

//! Close the current run: file it into GlobalReport under its key, pop the context.
void End();

//! RAII: \c Begin(name) here, \c End() on scope exit -- even when a step throws, so a failed run never leaks the run-context /
//! cursor stacks.  The DRIVER's bracket (user ruling D, 2026-11-02): a deck, a harness, a CLI, the GUI bridge or a test opens the
//! run; the facades it drives never do, they write into it.
class Run
{
public:
    explicit Run(const std::string& name) { Begin(name); }
    ~Run() { End(); }
    Run(const Run&)            = delete;
    Run& operator=(const Run&) = delete;
};

//! \brief RAII: a REFERENCE run that a run starts for its own purposes -- a grid pilot's or an audit's reference Hamiltonian, a forces
//! probe (D-REPORT-TREE-REVIEW item 1, controller 2026-12-03).  The one place a FACADE opens a run (\c Run is the driver's): what the
//! reference builds and evaluates files into a nested run of its own (its own \c GlobalReport key), so the run's own sections keep
//! describing what the run USED.  Unlike a hand-rolled Begin/End, it says what it is, ONE LEVEL IN at its own root:
//!   reference: {by: <the operation that started it, e.g. "gridPilot" | "gridAudit" | "coulombAudit" | "forcesProbe">,
//!               parent: <the starting run's key>, at: <the starting run's cursor, "a/b[2]/c">, ...\a about}
//! so a reader tells a reference from an ordinary run by the scope it holds (\c reference), never by its ID string.  \c parent and
//! \c at are absent when no run was open.  \a about: the call site's own facts (which reference), merged in.
class SubRun
{
public:
    SubRun(const std::string& name, const std::string& by, const json& about=json::object());
    ~SubRun() { End(); }
    SubRun(const SubRun&)            = delete;
    SubRun& operator=(const SubRun&) = delete;
};

//! Current nesting depth (0 == no run open, 1 == top-level run).  Console renders
//! only at depth 1; the json keeps every depth.
int Depth();

//! True if a section named `name` is currently open on the cursor (an ancestor opened
//! a Section/Row path through it).  Lets a deep provider emit ONLY when the orchestrator
//! has established the expected context -- e.g. conditioning writes into basis.perIrrep
//! only when a "basis" section is open, so the same code stays silent when it is not.
bool InSection(const std::string& name);

//! An ISO-8601-ish "YYYY-MM-DDThh:mm:ss" stamp for Begin's startTime (production use).
std::string NowIso();

//! \brief Seconds since the current run's \c Begin (0.0 when no run is open) -- the run's own monotonic
//! clock, and the one number that makes the report say WHEN as well as WHAT.
//!
//! WHY (doc/OpenWork.md item 5 / Step 0c, user 2026-08-20): the console is the user's view into a run, and
//! a section's POSITION in it is not its construction time -- a Section renders when its ENCLOSING section
//! closes, which once cost the better part of an hour chasing a "late" grid that was built early.  Every
//! emitted item now carries this stamp, on the console and in the record, so ORDER is READ rather than
//! inferred.  It is also an instrument in its own right: the GAPS BETWEEN CONSECUTIVE STAMPS are exactly
//! the time no \c Timed bucket is charging, so unbucketed cost can be LOCALISED without adding a bucket
//! (doc/ParallelAndOraclePlan.md 1.1).
double RunElapsed();

//============================================================================
// Console configuration -- set ONCE at app startup, like a logging config.  Lets
// providers Emit key-free with no ostream parameter (the console is implicit).
//============================================================================

//! Point incremental console rendering at a stream + set the detail level.
void SetConsole(std::ostream& os, Detail = Detail::Normal);

//! A live PROGRESS heartbeat: flush a one-line "step starting" message to the console IMMEDIATELY (not stored
//! in the report json -- it is a pulse, not a record).  The structured sections render only when COMPLETE, so a
//! slow step (grid build, basis construction) is silent meanwhile; Log lets a long run show what it is doing
//! RIGHT NOW so the user can judge whether to let it run or kill + retune.  No-op when no console is attached.
//! (First increment of the deferred "logger" sink; a rolling-file logger is the natural next home for these.)
void Log(const std::string& message);

//! Detach the console (Emit still records into the json, just renders nothing).
void ClearConsole();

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

//! RAII stopwatch: charges the scope's EXCLUSIVE wall time -- elapsed MINUS any enclosed Timed scopes --
//! to \a key on destruction (a thread-less stack tracks nesting).  So the emitted buckets are DISJOINT
//! and sum to the instrumented wall time: an enclosing phase ("seed + ortho") whose cost is really its
//! lazy children ("local-PP", "streams") shows only its own residue, and the sorted-by-cost table needs
//! no indentation to read truthfully.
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
};


//! \brief RAII: the SCF PHASE the ledger charges each call to while this scope is open (user 2026-12-05, the molecular cost census:
//! "identify the top 10 time consumers ... Then we can spot unnecessary (extra) calls that don't make sense").  A bucket's total and
//! count say how much and how often; the phase says WHO asked (setup, pilot, refresh, fock, energy, mix, residual, ...), which is what
//! tells a necessary call from an extra one.  Phases NEST and the label is the path ("scf/fock", "pilot/linesearch"); a call charged
//! with no phase open is "setup".  The caller opens the phase around the work it drives; the buckets underneath need no change.
//! DIAGNOSTIC ONLY: it changes no number (CLAUDE.md's lighter standard for diagnostics).  The stack is per thread; a thread with none
//! open (an outer-loop or OpenMP worker) charges the label the driving thread last set, which is exact for a serial run.
class Phase
{
public:
    explicit Phase(std::string name);
    ~Phase();
    Phase(const Phase&)            = delete;
    Phase& operator=(const Phase&) = delete;
};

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
//! memo hits, as it hid the LiCoO₂ local PP's one build behind "[x2, 1048 s/call]" on 2026-12-05), peak RSS, SETUP TOTAL ("setup:" buckets), SCF TOTAL ("scf:" buckets), SCF s/ITERATION when \a nIterations > 0, the window's
//! WALL and the UNBUCKETED remainder (wall minus every bucket: what nothing names).  Bucket seconds are wall seconds of the charging
//! thread; a bucket filled by outer-loop workers sums THREAD-seconds (see the ledger note), so the remainder can be negative there.
class TimingWindow
{
public:
    //! \param label   what the window measures ("NaF twin point 1", "geometry run total"); heads the console table.
    //! \param driver  true for a point / a run total / a deck: while one is open, a calculation's own window stays quiet.
    explicit TimingWindow(std::string label, bool driver=true);
    ~TimingWindow();
    TimingWindow(const TimingWindow&)            = delete;
    TimingWindow& operator=(const TimingWindow&) = delete;
    //! The buckets charged since the window opened (or since the last \c Report / \c Restart), as the table described above.
    //! \param nIterations  SCF iterations in the window.  >0 adds SCF s/ITERATION beside the SETUP total.  ⚠ WHY BOTH ARE MANDATORY FOR PERF
    //! WORK (user, 2026-09-07): *"for performance work we always need to report pre-SCF startup time and then average seconds/iteration so
    //! that #iterations does not muck up the interpretation."*  MEASURED CASE: on the Si supercell ladder the 8-atom rung came out FASTER
    //! than the 4-atom one (3.57 s against 6.09 s) purely because it converged in 8 iterations against 12.
    json Breakdown(size_t nIterations=0) const;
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
    std::map<std::string,double>  itsTimes;   //!< the ledger at open (or at the last Report / Restart)
    std::map<std::string,size_t>  itsCalls;   //!< also each bucket's first per-call sample in this window (the samples are indexed by count)
    std::map<std::string,std::map<std::string,std::pair<size_t,double>>> itsPhases;   //!< per bucket, per phase label: {calls, seconds}
    long long                     itsT0;      //!< steady_clock ns at open (or at the last Report / Restart)
};

//============================================================================
// Emit -- append a COMPLETED section to the current run AND (at depth 1, if a
// console is set) render THAT section immediately.  Incremental by design:
// (1) bail-out resilience -- a crash mid-setup still shows completed sections;
// (2) slow-section responsiveness -- fast sections appear without blocking on a
// slow grid build.
//============================================================================
//! Emit a completed section: a DATA PROVIDER builds the section json itself (the
//! report IS json -- no mediating C++ struct) and hands it here key-free.  Providers
//! own WHEN + WHAT (the keys); this leaf owns HOW it is filed + rendered.  The
//! provider facet is exactly {CurrentRunReport(), EmitSection()} -- fully generic,
//! no per-section methods, so `qchem.Reporting` carries no domain vocabulary.  Typo
//! safety is recovered by a per-section schema-check test on the emitted json.
//! \note Every emitted item is STAMPED with \c RunElapsed() -- in the console heading and in the run
//! record's chronological \c timeline array.  See \c RunElapsed for why.
//! \note Inert outside a run (a no-op), like every write here: a FACADE never opens a run (user ruling D, 2026-11-02), it writes
//! into its caller's, so a facade driven by a caller that opened none must not need to ask \c Depth() first.
void EmitSection(const std::string& name, json section);

//----------------------------------------------------------------------------
// Section cursor -- the SINK holds WHERE the next write lands, so a deep provider
// writes CONTEXT-FREE: no run key, no section path, no `report&` threaded through
// the physics code.  An ANCESTOR establishes context with an RAII Section/Row; code
// it calls into (however many layers down) just calls Set(key,value) and the field
// lands in the current run AND the current section/row automatically.  This is the
// Begin/End run-nesting idea taken one level finer -- and it is why a five-layers-
// down provider (LASolver) needs no parameters.  ALL cursor ops are inert when no
// run is open (Depth()==0), so a kernel used outside a report is unaffected.
//----------------------------------------------------------------------------

//! Write a field at the current cursor node (a no-op when no run is open).  `value`
//! is any json-convertible primitive (number/bool/string); stringify domain types at
//! the call site (the leaf carries no domain types).
void Set(const std::string& key, json value);
//! ADD \a delta to the number \a object.key at the current cursor node (creating it at 0 first): for a provider that reports a quantity
//! growing over several events in ONE scope -- an owner-held cache reporting each fill's bytes as it fills (IntegralCacheOwnershipPlan S6:
//! the callee writes one level in, as it runs, never collected after the fact).  Safe to call from an outer-loop worker thread (a k-block
//! fill): it takes the same lock as the timing ledger.  A no-op when no run is open.
//!
//! How the tally reaches the console (\a console): \c JsonOnly (the default) leaves it to whatever renders the scope it is filed in
//! (a \c Section renders its whole node); \c AtRunEnd is a run's HEALTH a reader must see wherever it was filed (OpenWork "the
//! densityFactor health counters are json-only": the SCF files at the run root, which nothing renders).  An accumulated tally has no
//! close of its own, so its close is the run's: it renders ONCE when the outermost run ends, headed by its path, unless an open
//! \c Section on that path renders it (as \c RowConsole::OnClose does for a row).
enum class TallyConsole { JsonOnly, AtRunEnd };
void Accumulate(const std::string& object, const std::string& key, double delta, TallyConsole console=TallyConsole::JsonOnly);
//! RAISE the number \a object.key at the current cursor node to \a value if \a value is larger (creating it first): a PEAK, for a
//! quantity that comes and goes and so cannot be a running total -- a density's projection memo, which dies with its density
//! (CleanCode D-CACHE-BYTES-MATRIXFREE, controller ruling 2026-12-15 option B).  Filed by the holder at STORE time, in the scope
//! open then: nothing is ever filed at destruction, so there is no side channel into whatever scope happens to be open when the
//! holder dies.  Same lock and thread-safety as \c Accumulate; a no-op when no run is open.  JSON only.
void Max(const std::string& object, const std::string& key, double value);


//! \brief PEAK resident set size of this process, in MB (Linux \c VmHWM: the high-water mark, not the
//! instantaneous \c VmRSS).  0 when unavailable.
//!
//! The HIGH-WATER mark is the number that matters for the CP2K comparison and for whether a cell fits the
//! box at all: an instantaneous reading taken after the streams are released, or between two peaks, tells
//! you nothing about what the run actually demanded (doc/OpenWork.md Step 1 — RAM is half that table, and
//! neither code was reporting it).
double PeakRSS_MB();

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
//! \param raw   items before folding; \a reps items actually evaluated.  Factor = raw/reps.
//! \param note  optional qualifier (e.g. "magnetic (Shubnikov)", "opt-in GPW_STREAM_FOLD").
void EmitFold(const std::string& site, size_t nOps, size_t raw, size_t reps,
              const std::string& note = std::string());

//! RAII: open a TOP-LEVEL section `name` (cursor descends into it) and RENDER it to
//! the console once, complete, when the scope closes (the incremental unit -- a crash
//! mid-assembly still renders what completed).  Use for a section ASSEMBLED across
//! code layers (basis); use EmitSection for one a single provider builds whole (scf).
class Section
{
public:
    explicit Section(const std::string& name);
    ~Section();
    Section(const Section&)            = delete;
    Section& operator=(const Section&) = delete;
private:
    std::string itsName;
    std::size_t itsDepth;
    double      itsT0;   //!< RunElapsed() at OPEN, so the close render can print the scope's whole span
};

//! How a \c Row reaches the console.  \c WithSection (the default): only as part of an enclosing \c Section's render, where a run of
//! rows reads as one table (iterations, elements, rounds).  \c OnClose: the row is a DECISION a reader must see wherever it was filed
//! (a policy row, OpenWork "setup-time policy rows ... the console does not render them"), so it renders itself when it closes, unless an
//! open \c Section will render it with its siblings.
enum class RowConsole { WithSection, OnClose };

//! RAII: append a fresh row object to array `key` under the current cursor and descend
//! into it, so every Set(...) until this scope closes -- here AND in code this scope
//! calls into -- lands in that row.  Pops the cursor on close, and renders the row then
//! when \a console is \c RowConsole::OnClose (see there).
class Row
{
public:
    explicit Row(const std::string& key, RowConsole console = RowConsole::WithSection);
    ~Row();
    Row(const Row&)            = delete;
    Row& operator=(const Row&) = delete;
private:
    std::size_t itsDepth;
    RowConsole  itsConsole;
    double      itsT0;   //!< RunElapsed() at OPEN, for an OnClose render's span
};

//! RAII: descend into the OBJECT `key` under the current cursor (created if absent), so every Set(...) until this
//! scope closes -- here AND in code this scope calls into -- lands ONE LEVEL IN.  The nested-object twin of \c Row,
//! and like it purely RELATIVE: a caller names ITSELF where it stands and never an absolute path, so the callee it
//! hands the context to (a mesh builder, say) writes cursor-relative fields and chooses no key (user, 2026-11-02:
//! "the caller sets the context, the callee reports one level in").  Pops the cursor on close and renders, at depth
//! 1, the non-object members this scope ADDED OR CHANGED, headed by the cursor path ("grids ▸ xcQuadrature") -- so
//! a builder's fields show when it finishes, and an outer scope whose inner scopes already rendered their own blocks
//! stays quiet.  Inert outside a run.
class Scope
{
public:
    explicit Scope(const std::string& key);
    ~Scope();
    Scope(const Scope&)            = delete;
    Scope& operator=(const Scope&) = delete;
private:
    std::size_t itsDepth;
    json        itsBefore;   //!< the node as it stood at OPEN: close renders only what changed
    double      itsT0;
};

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

//============================================================================
// FormatGuard -- a print that changes a stream's format restores it (OpenWork "cout precision leaks between prints",
// 2026-11-10).  cout's format is GLOBAL state: a setprecision(1) left behind by one diagnostic printed the solid banner's
// mixing alpha 0.45 as 0.5, and an earlier fold line truncated every later energy to "Etot=-7.1".  Open one at the top of
// any scope that sends a manipulator (setprecision, fixed, scientific, showpos, setfill) to a shared stream; it puts back
// the flags, the precision and the fill when the scope ends.  (setw needs none: it resets itself after one item.)
//============================================================================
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

} // export namespace qchem::report
