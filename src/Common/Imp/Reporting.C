// File: Common/Imp/Reporting.C  Implementation of qchem.Reporting.
//
//   Holds the global sink (a stack of run contexts + the keyed GlobalReport) and
//   the cursor; the generic console renderer it calls is qchem.Reporting.Render.
module;
#include <cassert>
#include <ctime>     // localtime_r (POSIX, not in import std): NowIso

module qchem.Reporting;
import std.compat;
import qchem.Json;   // nlohmann::json, from its ONE owner (Common/Json.C)
import qchem.Reporting.Render;   // RenderConsole: a completed section renders on the attached console
import qchem.FPTrap;             // NoteRunForCrash: the NaN trap's message names the run in progress
import qchem.Parallel;           // InParallelRegion: the run's own thread writes the cursor and the console (RequireRunThread)

namespace qchem::report {

//============================================================================
// Global sink state.  A stack of run contexts gives nesting for free: each frame
// carries the run's key and its (growing) json document; CurrentRunReport() is the
// top of the stack.  End() files the top frame into g_global under its key and pops.
//============================================================================
namespace {

// A cursor path segment: an object key OR an array index.  We store the PATH (not raw
// json* -- ordered_json is vector-backed, so an insert can reallocate and dangle a
// pointer) and re-resolve from the run root on each write; depth is tiny (<=3).
struct PathSeg
{
    bool        isIndex;
    std::string key;
    std::size_t idx;
    bool        section = false;   //!< opened by a Section, which renders everything under it when it closes
    static PathSeg Key  (const std::string& k) { return { false, k, 0 }; }
    static PathSeg Index(std::size_t i)         { return { true, {}, i }; }
    static PathSeg SectionKey(const std::string& k) { return { false, k, 0, true }; }
};

struct RunContext
{
    std::string          key;
    json                 doc = json::object();
    std::vector<PathSeg> savedCursor;            // the OUTER run's cursor, restored at End (nesting)
    long long            t0ns = 0;               // steady_clock ns at Begin -- the run's own zero (RunElapsed)
    std::vector<std::vector<PathSeg>> tallies;   // AtRunEnd tallies no Section renders: the path of each (object last), once each
};

// THE RUN REPORT IS A PROCESS GLOBAL BY DESIGN (CLAUDE.md "THE RUN REPORT"; user 2026-09-11: the current report is a global, so
// the callee writes one level in with no report object threaded through).  Per process is right: Begin/End bracket one run and NEST,
// so a geometry series or a test binary files one report per run into g_global instead of leaking state between runs.  Thread
// safety: the cursor and the run stack are written by the run's own thread, outside any parallel region (RequireRunThread refuses
// the rest); the calls that outer-loop workers may make take their own mutex (Accumulate and Max below, the timing ledger).
std::vector<RunContext> g_stack;                 // the run-nesting stack (empty == no run)
std::vector<PathSeg>    g_cursor;                // WHERE the next Set lands within the current run
json                    g_global = json::object();

// THE RUN SEQUENCE NUMBER: a MUTABLE STATIC, justified here (CLAUDE.md "a mutable static needs a careful justification").
// What it holds: how many runs this process has begun; Begin takes the next value and puts it into the run's GlobalReport key.
// Why: a key made of name and a one-second stamp alone collided, so two runs of the same name in the same second overwrote each
// other in g_global (OpenWork §3G, lane G 2026-12-09: three GUI band-density queries filed ONE record).  Why per process is right:
// g_global, the sink it keys, is itself per process, so the number only has to be unique among the keys of one process; it never
// changes a number a run computes, and it is never reset (ClearGlobal empties the sink, the next run still gets a fresh value).
// Thread safety: an atomic fetch_add, so even concurrent Begins (not done today: setup is serial) get distinct values.
// The acceptable kind: an atomic monotonic ID counter.
std::atomic<unsigned long long> g_runSeq{0};

// The key's sequence field is ZERO-PADDED so keys sharing a stamp also sort in begin order as strings (a reader that takes the
// "newest" key by string comparison stays right); six digits hold a million runs, and only runs in the SAME second compare on it.
std::string RunKey(const std::string& name, const std::string& startTime, unsigned long long seq)
{
    std::ostringstream ss;
    ss << name << "@" << startTime << "#" << std::setw(6) << std::setfill('0') << seq;
    return ss.str();
}
// THE CONSOLE STATE (Reporting.C, "THE CONSOLE"): attached = g_console set; default = g_console null and !g_silent (the always-on
// lines go to std::cout); silent = g_console null and g_silent.  Same justification as the run stack above: one console per process,
// written only by the run's own thread outside a parallel region (RequireRunThread), saved and restored by a ConsoleScope.
std::ostream*           g_console = nullptr;      // the attached stream; null == sections render nowhere
Detail                  g_detail  = Detail::Normal;
bool                    g_silent  = false;        // with g_console null: Console() discards instead of writing to std::cout

// THE DISCARDING SINK a silent Console() answers.  A MUTABLE STATIC only in form: its streambuf accepts and drops every character
// (overflow answers success, so the stream never enters a fail state), so it holds no state any write can change or any reader can
// see; per process because it is the same nothing for everyone.  Thread-safe: nothing is written.
struct DiscardBuf : std::streambuf
{
    int overflow(int c) override { return traits_type::not_eof(c); }
    std::streamsize xsputn(const char*, std::streamsize n) override { return n; }
};
DiscardBuf   g_discardBuf;
std::ostream g_discard(&g_discardBuf);

// WHICH THREAD MAY WRITE (Reporting.C, "THE CONSOLE"; ReportingSplitDesign R5): the run's own thread, outside any parallel region.
// A cursor write from an outer-loop worker would race on the json and land wherever the schedule put it, so it THROWS (a broken
// invariant no caller can act on).  A no-op call (no run open) is not refused.  The cost is one thread-local read and one libomp
// query per report write, never per point.
void RequireRunThread(const char* what)
{
    if (InParallelRegion())
        throw std::logic_error(std::string("report::")+what+" called inside a parallel region: only the run's own thread writes the "
                               "run report and the console (an outer-loop worker may Accumulate or Max)");
}

// THE OPEN TABLE FILES (TableFile): non-owning, each entered by its constructor and removed by its destructor.  A MUTABLE STATIC with the
// console's justification: the driver says where a run's rows go and the code that files them does not know.  One per process as the run
// stack is; written and read only by the run's own thread, outside a parallel region.
std::vector<TableFile*> g_tables;

// Resolve the current cursor node within the current run's doc (null if no run open).
json* cursorNode()
{
    if (g_stack.empty()) return nullptr;
    json* node = &g_stack.back().doc;
    for (const auto& s : g_cursor) node = s.isIndex ? &(*node)[s.idx] : &(*node)[s.key];
    return node;
}

//============================================================================
// THE RUN CLOCK (doc/OpenWork.md item 5 / Step 0c).  One steady_clock read per emitted item -- the same
// clock Timed already uses -- turning the report from a WHAT into a WHAT+WHEN.  Two consumers:
//   * the console heading carries the stamp, so a reader never has to INFER order from position (a Section
//     renders when its ENCLOSING section closes, which is precisely the trap this closes);
//   * a chronological "timeline" array in the record, so the GUI/HDF5 side gets the order as DATA.
// The nested document and the chronological one are both kept -- that was the open design question, and
// keeping both costs one array and answers it without choosing.
//============================================================================
long long nowNs()
{
    return std::chrono::duration_cast<std::chrono::nanoseconds>(
               std::chrono::steady_clock::now().time_since_epoch()).count();
}

//! Append one {item, [t0,] t} entry to the current run's chronological index.  Inert outside a run.
void stampTimeline(const std::string& label, double tClose, const double* tOpen)
{
    if (g_stack.empty()) return;
    json e = json::object();
    e["item"] = label;
    if (tOpen) e["t0"] = *tOpen;
    e["t"] = tClose;
    g_stack.back().doc["timeline"].push_back(std::move(e));
}

//! The console stamp for one heading: "  [t=12.34 s]", or "  [t=3.21->12.34 s]" for a scope with a span.
std::string stampText(double tClose, const double* tOpen)
{
    std::ostringstream ss;
    ss << std::fixed << std::setprecision(2) << "  [t=";
    if (tOpen) ss << *tOpen << "→";
    ss << tClose << " s]";
    return ss.str();
}

} // anonymous namespace

double RunElapsed()
{
    if (g_stack.empty()) return 0.0;
    return double(nowNs()-g_stack.back().t0ns)*1e-9;
}

json& CurrentRunReport()
{
    assert(!g_stack.empty() && "CurrentRunReport() called outside a Begin/End bracket");
    return g_stack.back().doc;
}

const json& GlobalReport() { return g_global; }

json NestedRuns()
{
    json out = json::object();
    if (g_stack.empty()) return out;
    // A nested run ends before its parent, so a child is filed BEFORE the run it began in: walk g_global from the newest entry back,
    // adding each run whose parent is the current run or a run already added.  Then restore End order.
    std::set<std::string> family{g_stack.back().key};
    std::vector<std::pair<std::string, const json*>> found;
    for (auto it = g_global.rbegin(); it != g_global.rend(); ++it)
    {
        const json& run = it.value();
        if (!run.contains("filed") || !run.at("filed").contains("parent")) continue;
        if (!family.contains(run.at("filed").at("parent").get<std::string>())) continue;
        family.insert(it.key());
        found.emplace_back(it.key(), &run);
    }
    for (auto it = found.rbegin(); it != found.rend(); ++it) out[it->first] = *it->second;
    return out;
}

void ClearGlobal()
{
    assert(g_stack.empty() && "ClearGlobal() while a run is open");
    g_global = json::object();
}

int Depth() { return static_cast<int>(g_stack.size()); }

bool InSection(const std::string& name)
{
    for (const auto& s : g_cursor) if (!s.isIndex && s.key == name) return true;
    return false;
}

void Begin(const std::string& name) { Begin(name, NowIso()); }

void Begin(const std::string& name, const std::string& startTime)
{
    RequireRunThread("Begin");
    RunContext ctx;
    const unsigned long long seq = ++g_runSeq;    // unique in this process: the stamp alone collides within one second
    ctx.key         = RunKey(name, startTime, seq);
    // The run says what it is at its own root, so a copy of the document (the deck's saved record) keeps the readable stamp
    // without its GlobalReport key.
    ctx.doc["filed"] = json{{"name", name}, {"startTime", startTime}, {"seq", seq}};
    if (!g_stack.empty()) ctx.doc["filed"]["parent"] = g_stack.back().key;   // a nested run: the run it began in (NestedRuns follows it)
    ctx.savedCursor = std::move(g_cursor);        // a nested run must not corrupt the outer cursor
    ctx.t0ns        = nowNs();                    // the run's own zero -- every item is stamped against it
    g_cursor.clear();                             // ...it starts at its own run root
    NoteRunForCrash(ctx.key);                     // a crash (the NaN trap) names the run it happened in
    g_stack.push_back(std::move(ctx));
}

static void renderSectionToConsole(const std::string& name, const json& section, double t, const double* tOpen);   // defined below

SubRun::SubRun(const std::string& name, const std::string& by, const json& about)
{
    json reference=json{{"by", by}};
    if (!g_stack.empty())   // the starting run and where in it: read BEFORE Begin, which saves and clears the cursor
    {
        std::string at;
        for (const auto& s : g_cursor) at += s.isIndex ? "["+std::to_string(s.idx)+"]" : (at.empty() ? "" : "/")+s.key;
        reference["parent"]=g_stack.back().key;
        reference["at"]=at;
    }
    for (auto it=about.begin(); it!=about.end(); ++it) reference[it.key()]=it.value();
    Begin(name);
    g_stack.back().doc["reference"]=std::move(reference);   // at the reference run's own root, before anything it builds
}

void End()
{
    RequireRunThread("End");
    assert(!g_stack.empty() && "End() with no matching Begin()");
    // THE RUN'S TALLIES (Accumulate ... AtRunEnd): a tally has no close of its own, so it renders at its run's, once, in its final count.
    // Only the outermost run reaches the console (renderSectionToConsole's Depth()==1), as for every other render.
    for (const auto& path : g_stack.back().tallies)
    {
        std::string heading;
        const json* node = &g_stack.back().doc;
        for (const auto& s : path)
        {
            heading += (heading.empty() ? "" : " ▸ ") + (s.isIndex ? std::to_string(s.idx) : s.key);
            node = s.isIndex ? &(*node)[s.idx] : &(*node)[s.key];
        }
        const json tally = *node;                 // by value: the timeline stamp below may reallocate the doc
        const double t = RunElapsed();
        stampTimeline(heading, t, nullptr);
        renderSectionToConsole(heading, tally, t, nullptr);
    }
    RunContext ctx = std::move(g_stack.back());
    g_stack.pop_back();
    NoteRunForCrash(g_stack.empty() ? std::string_view() : std::string_view(g_stack.back().key));
    g_cursor = std::move(ctx.savedCursor);        // restore the outer run's cursor
    g_global[ctx.key] = std::move(ctx.doc);       // every run kept (parent + nested + sequential)
}

std::string NowIso()
{
    // Production timestamp for Begin's startTime.  (Tests inject a fixed string, so
    // this wall-clock read never taints a golden-ish render.)
    const auto now = std::chrono::system_clock::now();
    const std::time_t t = std::chrono::system_clock::to_time_t(now);
    std::tm tm{};
#if defined(_WIN32)
    localtime_s(&tm, &t);
#else
    localtime_r(&t, &tm);
#endif
    std::ostringstream ss;
    ss << std::put_time(&tm, "%Y-%m-%dT%H:%M:%S");
    return ss.str();
}

void SetConsole(std::ostream& os, Detail d) { RequireRunThread("SetConsole");     g_console = &os;     g_detail = d; g_silent = false; }
void ClearConsole()                          { RequireRunThread("ClearConsole");   g_console = nullptr;                g_silent = false; }
void SilenceConsole()                        { RequireRunThread("SilenceConsole"); g_console = nullptr;                g_silent = true; }

std::ostream& Console()
{
    RequireRunThread("Console");
    if (g_console) return *g_console;
    return g_silent ? g_discard : std::cout;
}

ConsoleScope::ConsoleScope(std::ostream& os, Detail d) : itsOld(g_console), itsOldDetail(g_detail), itsOldState(g_silent ? 1 : 0)
{
    SetConsole(os, d);
}
ConsoleScope::~ConsoleScope()
{
    g_console = itsOld; g_detail = itsOldDetail; g_silent = (itsOldState==1);
}

void Log(const std::string& message)
{
    // STAMPED like every other item: the heartbeat's whole job is to say what is happening RIGHT NOW, and
    // until it carried the run clock a reader still could not tell how long the previous step had taken.
    if (g_console) *g_console << "· " << message << " …" << stampText(RunElapsed(), nullptr)
                              << std::endl;   // endl => flush now (the heartbeat)
}


// Render one completed section to the console -- incremental, depth-1 only (nested
// runs stay quiet on the console but are kept in full in the json).
// STAMPED (doc/OpenWork.md item 5): the heading carries the run clock, and a SCOPED section carries its
// whole span "[t=t0->t1 s]" -- which is the honest reading, because this render fires at scope CLOSE and
// the block's position in the console is therefore not its construction time.
//
// ⚠ THE STAMP IS TAKEN BY THE CALLER, NOT HERE, AND THAT IS LOAD-BEARING.  stampTimeline INSERTS a
// top-level "timeline" key, and ordered_json is VECTOR-BACKED -- so the first insert of a run REALLOCATES
// the document's element storage and dangles any `const json&` already resolved into it.  Section::~Section
// resolves exactly such a reference (doc[itsName]), so it must stamp BEFORE it resolves.  Doing the stamp
// in here instead cost a segfault in GPW_SCF.AlFCCDegenerateShellAufbauStalls -- reproducible only when a
// scoped Section closes before any Emit, i.e. when its own stamp is the run's first timeline entry.
static void renderSectionToConsole(const std::string& name, const json& section,
                                   double t, const double* tOpen = nullptr)
{
    if (g_console && Depth() == 1 && !section.empty())
    {
        *g_console << "\n" << name << stampText(t, tOpen) << "\n";
        RenderConsole(section, *g_console, g_detail);
    }
}

void Set(const std::string& key, json value)
{
    if (!g_stack.empty()) RequireRunThread("Set");
    if (json* n = cursorNode()) (*n)[key] = std::move(value);
}
void AddUnit(json& object, const std::string& key, const Unit& unit)
{
    object[kUnitsKey][key] = json{{"unit", unit.unit}, {"precision", unit.precision}, {"fixed", unit.fixed}};
}
json WithUnits(json object, std::initializer_list<std::pair<std::string, Unit>> units)
{
    for (const auto& [k, u] : units) AddUnit(object, k, u);
    return object;
}
void Set(const std::string& key, json value, const Unit& unit)
{
    if (!g_stack.empty()) RequireRunThread("Set");
    if (json* n = cursorNode()) { (*n)[key] = std::move(value); AddUnit(*n, key, unit); }
}

namespace { std::mutex g_accumulateMutex; }   //!< Accumulate may run on outer-loop workers (a k-block's cache fill)
void Accumulate(const std::string& object, const std::string& key, double delta, TallyConsole console)
{
    std::lock_guard<std::mutex> lock(g_accumulateMutex);
    json* n = cursorNode();
    if (!n) return;
    json& v = (*n)[object][key];
    v = (v.is_number() ? v.get<double>() : 0.0) + delta;
    if (console!=TallyConsole::AtRunEnd || std::any_of(g_cursor.begin(), g_cursor.end(), [](const PathSeg& s){ return s.section; })) return;
    std::vector<PathSeg> path = g_cursor;
    path.push_back(PathSeg::Key(object));
    auto& tallies = g_stack.back().tallies;
    const auto same = [&](const std::vector<PathSeg>& p)
    {
        return std::equal(p.begin(), p.end(), path.begin(), path.end(),
                          [](const PathSeg& a, const PathSeg& b){ return a.isIndex==b.isIndex && a.key==b.key && a.idx==b.idx; });
    };
    if (std::none_of(tallies.begin(), tallies.end(), same)) tallies.push_back(std::move(path));
}

void Max(const std::string& object, const std::string& key, double value)
{
    std::lock_guard<std::mutex> lock(g_accumulateMutex);
    json* n = cursorNode();
    if (!n) return;
    json& v = (*n)[object][key];
    if (!v.is_number() || value > v.get<double>()) v = value;
}

bool UpsertRow(const std::string& array, const std::string& keyField, json row)
{
    if (!g_stack.empty()) RequireRunThread("UpsertRow");
    json* n = cursorNode();
    if (!n) return true;
    json& rows = (*n)[array];
    if (!rows.is_array()) rows=json::array();
    const json key=row.value(keyField, json());
    auto it=std::find_if(rows.begin(), rows.end(), [&](const json& r){return r.value(keyField, json())==key;});
    if (it!=rows.end() && *it==row) return false;           // already filed, unchanged
    if (it!=rows.end()) *it=std::move(row); else rows.push_back(std::move(row));
    return true;
}

std::string ClockStamp() { return stampText(RunElapsed(), nullptr); }

Section::Section(const std::string& name) : itsName(name), itsDepth(g_cursor.size()), itsT0(RunElapsed())
{
    if (g_stack.empty()) return;                           // inert outside a run
    RequireRunThread("Section");
    (*cursorNode())[name];                                 // ensure the member exists
    g_cursor.push_back(PathSeg::SectionKey(name));
}

Section::~Section()
{
    // THE SECTION'S OWN NODE, at the path it was opened on (lane B 2026-12-18, OpenWork §3G): a Section opened INSIDE a scope or a row
    // (the raster pilot's `reconvergences[i]` grids and basis) rendered the ROOT's member of its name, so round 1 reprinted round 0's
    // grids while the record held round 1's.  Its path is kept by VALUE (the doc may reallocate at the stamp); it is headed by its path,
    // as a row is.  One opened inside another Section renders with that Section's whole node, not on its own.
    std::vector<PathSeg> path(g_cursor.begin(), g_cursor.begin()+std::min(itsDepth, g_cursor.size()));
    g_cursor.resize(itsDepth);                             // pop back to the enclosing context
    if (g_stack.empty()) return;
    if (std::any_of(path.begin(), path.end(), [](const PathSeg& s){ return s.section; })) return;
    std::string heading;
    for (const PathSeg& s : path) heading += (s.isIndex ? std::to_string(s.idx) : s.key) + " ▸ ";
    heading += itsName;
    const double t = RunElapsed();
    stampTimeline(heading, t, &itsT0);                     // MAY reallocate the doc (see renderSectionToConsole)
    const json* node = &g_stack.back().doc;                // ...so resolve the node AFTERWARDS, never before
    for (const PathSeg& s : path)
    {
        if (s.isIndex ? !(node->is_array() && s.idx<node->size()) : !(node->is_object() && node->contains(s.key))) return;
        node = s.isIndex ? &(*node)[s.idx] : &(*node)[s.key];
    }
    if (node->is_object() && node->contains(itsName)) renderSectionToConsole(heading, (*node)[itsName], t, &itsT0);
}

Row::Row(const std::string& key, RowConsole console) : itsDepth(g_cursor.size()), itsConsole(console), itsT0(RunElapsed())
{
    if (g_stack.empty()) return;                           // inert outside a run
    RequireRunThread("Row");
    json& arr = (*cursorNode())[key];
    // A key is EITHER an array of rows OR an object scope, never both: silently re-typing it erased whatever was there (the setup's
    // `policy` rows were wiped by a Scope("policy") and its object by the next Row, OpenWork G5 2026-11-22).  A broken invariant: throw.
    if (!arr.is_null() && !arr.is_array())
        throw std::logic_error("report::Row(\""+key+"\"): the key already holds a "+arr.type_name()+" here, not an array of rows -- "
                               "a Scope and a Row share one key at one level");
    if (arr.is_null()) arr = json::array();
    arr.push_back(json::object());
    g_cursor.push_back(PathSeg::Key(key));
    g_cursor.push_back(PathSeg::Index(arr.size() - 1));
}

TableFile::TableFile(const std::string& array, const std::filesystem::path& path) : itsArray(array), itsPath(path), itsRunDepth(Depth())
{
    RequireRunThread("TableFile");
    g_tables.push_back(this);
}
TableFile::~TableFile() { std::erase(g_tables, this); }

void TableFile::Append(const std::string& heading, const json& row)
{
    if (itsFailed) return;
    if (!itsFile.is_open())
    {
        itsFile.open(itsPath, std::ios::trunc);
        if (!itsFile)
        {
            itsFailed=true;
            Console() << "[report] cannot write " << itsPath.string() << ": the rows of " << itsArray << " are in the run report only" << std::endl;
            return;
        }
    }
    const std::string head="# "+heading+"\n"+TextTitles(row)+"\n";
    if (head!=itsHead) itsFile << (itsHead.empty() ? "" : "\n") << head;
    itsHead=head;
    itsFile << TextRow(row) << std::endl;   // flushed: a reader follows the file as the run goes
}

std::optional<std::filesystem::path> TableFilePath(const std::string& array)
{
    for (const TableFile* t : g_tables)
        if (t->itsArray==array && t->itsRunDepth==Depth() && !t->itsFailed) return t->itsPath;
    return std::nullopt;
}

Row::~Row()
{
    if (!g_stack.empty() && g_cursor.size()==itsDepth+2)   // the row's own node is the cursor: copy it to the files that follow its array
        for (TableFile* t : g_tables)
        {
            if (t->itsRunDepth!=Depth() || t->itsArray!=g_cursor[itsDepth].key || cursorNode()->empty()) continue;
            std::string heading;
            for (std::size_t i=0; i<=itsDepth; ++i)
                heading += (heading.empty() ? "" : " ▸ ") + (g_cursor[i].isIndex ? std::to_string(g_cursor[i].idx) : g_cursor[i].key);
            t->Append(heading, *cursorNode());
        }
    // An OnClose row renders itself, headed by its path without the index ("policy", "hamiltonian ▸ policy"), unless an open Section
    // will: that Section renders its whole node at close, the row among its siblings.  Collected BY VALUE before the stamp (see
    // renderSectionToConsole).
    const bool announce = itsConsole==RowConsole::OnClose && !g_stack.empty() && g_cursor.size()>itsDepth+1
                       && std::none_of(g_cursor.begin(), g_cursor.end(), [](const PathSeg& s){ return s.section; });
    if (!announce) { g_cursor.resize(itsDepth); return; }
    std::string path;
    for (std::size_t i=0; i+1<g_cursor.size(); ++i)   // the last segment is the row's index
        path += (path.empty() ? "" : " ▸ ") + (g_cursor[i].isIndex ? std::to_string(g_cursor[i].idx) : g_cursor[i].key);
    const json row = *cursorNode();
    g_cursor.resize(itsDepth);
    if (row.empty()) return;
    const double t = RunElapsed();
    stampTimeline(path, t, &itsT0);
    renderSectionToConsole(path, row, t, &itsT0);
}

Scope::Scope(const std::string& key) : itsDepth(g_cursor.size()), itsT0(RunElapsed())
{
    if (g_stack.empty()) return;                           // inert outside a run
    RequireRunThread("Scope");
    json& node = (*cursorNode())[key];
    if (!node.is_null() && !node.is_object())   // see Row: re-typing the key erased it
        throw std::logic_error("report::Scope(\""+key+"\"): the key already holds a "+std::string(node.type_name())+" here, not an object -- "
                               "a Scope and a Row (or a Set) share one key at one level");
    if (node.is_null()) node = json::object();
    itsBefore = node;                                      // a COPY: the doc may reallocate before we close
    g_cursor.push_back(PathSeg::Key(key));
}

Scope::~Scope()
{
    if (g_stack.empty() || g_cursor.size()<=itsDepth) { g_cursor.resize(itsDepth); return; }
    std::string path;
    for (const auto& s : g_cursor) path += (path.empty() ? "" : " ▸ ") + (s.isIndex ? std::to_string(s.idx) : s.key);
    // The members this scope added or changed, minus the sub-objects (and arrays of them: rows) -- those belong to
    // inner scopes, which rendered themselves.  Collected BY VALUE before the stamp (see renderSectionToConsole).
    json fresh = json::object();
    const json* node = cursorNode();
    for (auto it = node->begin(); it != node->end(); ++it)
    {
        const json& v = it.value();
        if (v.is_object() || (v.is_array() && !v.empty() && v.front().is_object())) continue;
        if (!itsBefore.contains(it.key()) || itsBefore[it.key()] != v) fresh[it.key()] = v;
    }
    // ...and the units of those members (the node's sidecar is an object, so the loop skipped it; Reporting split R4).
    if (node->contains(kUnitsKey))
        for (const auto& [k, u] : node->at(kUnitsKey).items()) if (fresh.contains(k)) fresh[kUnitsKey][k] = u;
    g_cursor.resize(itsDepth);
    if (fresh.empty()) return;
    const double t = RunElapsed();
    stampTimeline(path, t, &itsT0);
    renderSectionToConsole(path, fresh, t, &itsT0);
}

} // namespace qchem::report
