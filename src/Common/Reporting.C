//! \file Common/Reporting.C
//! \brief qchem.Reporting: the run report's writers, scopes, run bracket and console sink (overview: \ref run_report).

//! \brief qchem.Reporting: the run report, json written by each piece of code as it runs and rendered to the console as it goes.
//! \ingroup qcCommon
//!
//! The overview (intent, the globals production uses, the write rule) is \ref run_report "The run report".
//!
//! \anchor Reporting_usage
//! \par Usage
//! \code
//! import qchem.Reporting;
//! namespace rpt = qchem::report;
//! rpt::SetConsole(std::cout);                  // once (the deck runner does this for rundeck)
//! {
//!     rpt::Run run("H2O pbe0");                // brackets one run; filed into GlobalReport() at scope exit
//!     {
//!         rpt::Section scf("scf");             // the CALLER names the context ...
//!         Converge();                          // ... and code inside, however deep, writes one level in:
//!     }
//! }
//! // Somewhere inside Converge(), five layers down, with no report parameter:
//! rpt::Set("iterations", 12L);
//! rpt::Set("Etot", -76.0242, {"Ha", 8, true});  // a unit travels with the value
//! \endcode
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
//!
//! \ref Reporting_usage "Sample"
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
//!
//! \par Usage
//! \code
//! rpt::SubRun reference("atom pilot reference", "gridPilot", {{"grids", key}});
//! BuildAndEvaluate();                          // everything it reports files into the reference run, not into the run's own sections
//! \endcode
//! See also \ref Reporting_usage "the module's sample".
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
// THE CONSOLE -- ONE sink for every line a run prints (ReportingSplitDesign R5; user 2026-12-23, "Yes, one sink", and: "at some point
// GUI app will be adding a console log window.  That new sink will have to be Liskov substitutatble for std::cout.").  Lets providers
// Emit key-free with no ostream parameter (the console is implicit).
//
// Three states, and what each means for the two kinds of writer:
//   - DEFAULT (no SetConsole, or after ClearConsole): sections render nowhere; the always-on lines (\c Console(): the [timing] table,
//     [fold], [handoff]) go to std::cout.  A facade run from a test or a session prints exactly what it always did.
//   - ATTACHED (\c SetConsole(os) or a \c ConsoleScope): sections AND the always-on lines go to \a os.  Any std::ostream does: a GUI's
//     log window is a streambuf behind an ostream, and it receives byte for byte what std::cout would (the unit test checks it).
//   - SILENT (\c SilenceConsole): nothing prints; the json is recorded as ever.  For a host that shows no console.
// WHICH THREAD may write: the run's own thread, outside any parallel region (sections, rows, Set, and Console() lines alike).  An
// outer-loop worker may only Accumulate / Max (their own lock); a cursor write from inside a parallel region THROWS (it would
// race, and its position in the console would depend on the schedule).  Each always-on writer composes its WHOLE line (or table)
// first and hands it to the sink in one write, then flushes: a sink sees complete lines, never a half-written one.
//============================================================================

//! Point incremental console rendering, and the always-on lines, at \a os + set the detail level (ATTACHED, above).  \a os must
//! outlive the attachment: a driver that attaches a local stream clears it (or uses a \c ConsoleScope) before the stream dies.
void SetConsole(std::ostream& os, Detail = Detail::Normal);

//! THE stream an always-on line goes to: the attached stream, std::cout when none is attached, or a discarding stream when the
//! console is SILENT (above).  Write one composed line (or table) per call and flush it.
std::ostream& Console();

//! Nothing prints until the next \c SetConsole / \c ClearConsole (SILENT, above); the json is recorded as ever.
void SilenceConsole();

//! RAII: attach \a os for this scope, then put back whatever console was there before (attached stream, default or silent).
//! What a run that attaches the console uses, so it hands a host's stream back instead of dropping it: \c deck::Run attaches
//! \c Console(), which is the host's stream when one is attached and std::cout otherwise.
//!
//! \par Usage
//! \code
//! std::ostringstream window;
//! {
//!     const rpt::ConsoleScope scope(window);   // sections and always-on lines go to window ...
//!     Converge();
//! }                                            // ... and back to whatever console was there before
//! \endcode
//! See also \ref Reporting_usage "the module's sample".
class ConsoleScope
{
public:
    explicit ConsoleScope(std::ostream& os, Detail = Detail::Normal);
    ~ConsoleScope();
    ConsoleScope(const ConsoleScope&)            = delete;
    ConsoleScope& operator=(const ConsoleScope&) = delete;
private:
    std::ostream* itsOld;
    Detail        itsOldDetail;
    int           itsOldState;
};

//! A live PROGRESS heartbeat: flush a one-line "step starting" message to the console IMMEDIATELY (not stored
//! in the report json -- it is a pulse, not a record).  The structured sections render only when COMPLETE, so a
//! slow step (grid build, basis construction) is silent meanwhile; Log lets a long run show what it is doing
//! RIGHT NOW so the user can judge whether to let it run or kill + retune.  No-op when no console is attached.
//! (First increment of the deferred "logger" sink; a rolling-file logger is the natural next home for these.)
void Log(const std::string& message);

//! Detach the console: back to DEFAULT (above).  Sections render nothing (the json is recorded as ever); the always-on lines go to
//! std::cout again.  (Not SILENT: the deck runner and the test harnesses clear the console at every run's end, and a later run in
//! the same process must keep its [timing] table.)
void ClearConsole();

//============================================================================
// Emit -- append a COMPLETED section to the current run AND (at depth 1, if a
// console is set) render THAT section immediately.  Incremental by design:
// (1) bail-out resilience -- a crash mid-setup still shows completed sections;
// (2) slow-section responsiveness -- fast sections appear without blocking on a
// slow grid build.
//============================================================================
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
//! \brief THE UNIT A VALUE IS SHOWN IN, carried with the value (the Reporting split R4, user ruling 2026-12-23: "Carried with value
//! (Recommended)"; doc/ReportingSplitDesign.md).  The WRITER knows its quantity's unit and display precision, so it states them; the
//! leaf names no field.  \a unit is appended to a key/value line and put in a table column's header; \a precision is significant
//! figures, or decimal places when \a fixed.  Stored beside the value as the node's \c kUnitsKey sidecar,
//! `"@units": {key: {"unit", "precision", "fixed"}}`, so a json reader (the GUI, HDF5) gets the units too.
//!
//! \ref Reporting_usage "Sample"
struct Unit { std::string unit; int precision = 6; bool fixed = false; };
//! The sidecar's key in a node (\c Set with a \c Unit, \c AddUnit).  The console renderer reads it and never prints it.
inline constexpr char kUnitsKey[] = "@units";
//! \c Set, with the value's \a unit (\c Unit) filed in the cursor node's sidecar.
void Set(const std::string& key, json value, const Unit& unit);
//! File \a unit for \a key in \a object's sidecar: for an object the caller builds and files whole (a table row, a policy row's
//! detail).  \a object must be a json object (or null, which becomes one).
void AddUnit(json& object, const std::string& key, const Unit& unit);
//! \a object with \a units filed in its sidecar (\c AddUnit for each): for a json literal written in one expression.
json WithUnits(json object, std::initializer_list<std::pair<std::string, Unit>> units);
//! ADD \a delta to the number \a object.key at the current cursor node (creating it at 0 first): for a provider that reports a quantity
//! growing over several events in ONE scope -- an owner-held cache reporting each fill's bytes as it fills (IntegralCacheOwnershipPlan S6:
//! the callee writes one level in, as it runs, never collected after the fact).  Safe to call from an outer-loop worker thread (a k-block
//! fill): it takes its own lock (not the timing ledger's), the one \c Max takes too.  A no-op when no run is open.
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



//! \brief Put \a row into the array \a array at the cursor, keyed by its field \a keyField: a row with the same key is REPLACED in place
//! (the array keeps first-announcement order), a new key is appended.  Returns false only when an IDENTICAL row is already there, so a
//! caller that also prints can print once per change (a site that re-announces per k-block); true otherwise, including when no run is
//! open (nothing is filed then).  Cursor-scoped, like \c Set.  Not locked (like \c Set: the main thread's writer).
bool UpsertRow(const std::string& array, const std::string& keyField, json row);

//! \brief The run clock as the console stamps a heading: "  [t=12.34 s]" at \c RunElapsed() -- for a one-line announcement printed
//! outside a \c Section, so it carries the same WHEN as every rendered item.
std::string ClockStamp();

//! RAII: open a TOP-LEVEL section `name` (cursor descends into it) and RENDER it to
//! the console once, complete, when the scope closes (the incremental unit -- a crash
//! mid-assembly still renders what completed).  Use for a section ASSEMBLED across
//! code layers (basis), or filed whole by a caller that holds its values (one Set per key).
//!
//! \ref Reporting_usage "Sample"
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
//!
//! \par Usage
//! \code
//! for (const auto& e : elements)
//! {
//!     const rpt::Row row("fitbasis");          // appends one object to the array "fitbasis" at the cursor
//!     rpt::Set("element", e.symbol);
//!     DescribeFit(e);                          // its own Set calls land in the same row
//! }
//! \endcode
//! See also \ref Reporting_usage "the module's sample".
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
//!
//! \par Usage
//! \code
//! {
//!     const rpt::Scope here("nonlinearMesh");  // descends into the object "nonlinearMesh" at the cursor
//!     BuildMesh();                             // the builder writes its fields one level in and chooses no key
//! }
//! \endcode
//! See also \ref Reporting_usage "the module's sample".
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

} // export namespace qchem::report
