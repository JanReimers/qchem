// File: Common/Imp/Reporting.C  Implementation of qchem.Reporting.
//
//   Holds the global sink (a stack of run contexts + the keyed GlobalReport) and
//   the ONE generic console renderer.  The renderer infers layout from structure:
//   it walks a json subtree and, per node, chooses key/value table | multi-column
//   table | indented tree -- no section ever names its own layout.
module;
#include <cassert>
#include "tabulate/table.hpp"

module qchem.Reporting;
import std.compat;
import qchem.Strings;   // MeasureDisplayWidth: the tables measure display width, not bytes
import qchem.Json;   // nlohmann::json, from its ONE owner (Common/Json.C)

using namespace tabulate;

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
// safety: the cursor and the run stack are written by the run's own thread (setup is serial; OMP parallelises pair loops, which
// do not write sections); the calls that outer-loop workers may make take their own mutex (Accumulate below, the timing ledger).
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
std::ostream*           g_console = nullptr;      // set once at startup; null == silent
Detail                  g_detail  = Detail::Normal;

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

void SetConsole(std::ostream& os, Detail d) { g_console = &os; g_detail = d; }
void ClearConsole()                          { g_console = nullptr; }

void Log(const std::string& message)
{
    // STAMPED like every other item: the heartbeat's whole job is to say what is happening RIGHT NOW, and
    // until it carried the run clock a reader still could not tell how long the previous step had taken.
    if (g_console) *g_console << "· " << message << " …" << stampText(RunElapsed(), nullptr)
                              << std::endl;   // endl => flush now (the heartbeat)
}

//============================================================================
// Scalar formatting -- a json leaf + its field's FormatHint -> a display string.
// Precision comes from the hint; the unit is appended for key/value leaves (table
// columns carry the unit in the header instead -- see renderTable).
//============================================================================
namespace {

bool isScalar(const json& v)                       // primitive leaf, or a flat list of them
{
    if (v.is_primitive()) return true;
    if (v.is_array())
        for (const auto& e : v) if (!e.is_primitive()) return false;
    return v.is_array();                            // empty array counts as a (trivial) scalar list
}

std::string fmtOne(const json& v, const FormatHint& h)
{
    if (v.is_null())            return "-";
    if (v.is_string())          return v.get<std::string>();
    if (v.is_boolean())         return v.get<bool>() ? "true" : "false";
    if (v.is_number_integer())  return std::to_string(v.get<long long>());
    if (v.is_number_unsigned()) return std::to_string(v.get<unsigned long long>());
    if (v.is_number_float())
    {
        std::ostringstream ss;
        if (h.fixed) ss << std::fixed;                     // decimal places (percentages, MB) vs sig-figs
        ss << std::setprecision(h.precision > 0 ? h.precision : 6) << v.get<double>();
        return ss.str();
    }
    return v.dump();
}

std::string fmtScalar(const std::string& field, const json& v, bool withUnit)
{
    const FormatHint h = HintFor(field);
    if (v.is_array())                               // flat list -> "a, b, c"
    {
        std::string s;
        for (std::size_t i = 0; i < v.size(); ++i) { if (i) s += ", "; s += fmtOne(v[i], h); }
        return s;
    }
    std::string s = fmtOne(v, h);
    if (withUnit && !h.unit.empty() && (v.is_number())) s += " " + h.unit;
    return s;
}

//============================================================================
// The generic renderer.  renderNode dispatches; renderKeyValue / renderTable do the
// two table shapes; deeper nesting recurses with indent (the "tree").
//============================================================================

std::string pad(int indent) { return std::string(std::size_t(indent) * 2, ' '); }

// A two-column key/value table (the degenerate depth-1 layout: an object of scalars).
void renderKeyValue(const std::vector<std::pair<std::string, const json*>>& rows,
                    std::ostream& os, int indent)
{
    Table t;
    for (const auto& [k, v] : rows)
        t.add_row(Table::Row_t{ k, fmtScalar(k, *v, /*withUnit*/ true) });
    t.format().hide_border();                       // key/value reads better without a grid
    MeasureDisplayWidth(t);   // DISPLAY width where a cell holds UTF-8 (ΔE/E is one column a character); the byte count elsewhere
    // Named so a run's console cost is visible beside its physics (the molecular cost census, 2026-12-05: tabulate's old width probe
    // swapped the GLOBAL locale twice a cell, ~40% of a sub-second H2O HF run; the probe is ours now, cmake/tabulate-override).
    std::istringstream in([&]{ Timed timed("report: console table render (tabulate)"); return t.str(); }());
    for (std::string line; std::getline(in, line); ) os << pad(indent) << line << "\n";
}

// A multi-column table: an array of uniform objects (>=2 rows).  Columns are the
// union of keys in first-seen order; the unit (if any) rides in the header.
void renderTable(const json& arr, std::ostream& os, int indent)
{
    std::vector<std::string> cols;
    for (const auto& row : arr)
        for (auto it = row.begin(); it != row.end(); ++it)
            if (std::find(cols.begin(), cols.end(), it.key()) == cols.end()) cols.push_back(it.key());

    Table t;
    Table::Row_t header;
    for (const auto& c : cols)
    {
        const FormatHint h = HintFor(c);
        header.push_back(h.unit.empty() ? c : c + " (" + h.unit + ")");
    }
    t.add_row(header);

    for (const auto& row : arr)
    {
        Table::Row_t cells;
        for (const auto& c : cols)
            cells.push_back(row.contains(c) ? fmtScalar(c, row.at(c), /*withUnit*/ false) : "-");
        t.add_row(cells);
    }
    t.row(0).format().font_style({ FontStyle::bold });
    // Inter-row rules: if the LEADING column repeats down the table (a GROUPED table -- e.g. scf.basisUsage.usage,
    // many s rows then many p rows) keep a rule only BETWEEN groups (leading value changes) and none within,
    // so each group reads as one block.  If the leading column is all-distinct (e.g. perIrrep, one row per
    // irrep) drop every inter-row rule for a compact list.  Row 1's top (the header rule) is always kept.
    const std::string key0 = cols.empty() ? std::string() : cols.front();
    auto lead = [&](std::size_t r) -> std::string {                        // leading-column value of arr row r
        return arr[r].contains(key0) ? fmtScalar(key0, arr[r].at(key0), false) : std::string();
    };
    bool grouped = false;
    for (std::size_t r = 1; r < arr.size(); ++r) if (lead(r) == lead(r - 1)) { grouped = true; break; }
    for (std::size_t i = 2; i <= arr.size(); ++i)                          // tabulate row i == arr row i-1
    {
        const bool groupBoundary = grouped && lead(i - 1) != lead(i - 2);
        if (!groupBoundary) t.row(i).format().hide_border_top();           // rule only at a group boundary
    }

    MeasureDisplayWidth(t);   // DISPLAY width where a cell holds UTF-8 (Δρ is one column a character); the byte count elsewhere
    // Named so a run's console cost is visible beside its physics (the molecular cost census, 2026-12-05: tabulate's old width probe
    // swapped the GLOBAL locale twice a cell, ~40% of a sub-second H2O HF run; the probe is ours now, cmake/tabulate-override).
    std::istringstream in([&]{ Timed timed("report: console table render (tabulate)"); return t.str(); }());
    for (std::string line; std::getline(in, line); ) os << pad(indent) << line << "\n";
}

// The field/section -> min console-detail map the RenderConsole skeleton anticipated: a few blocks are
// ALWAYS in the json but render only at higher verbosity (the raw basis-usage tuning data -- a consumer like
// valgen renders a friendlier joined view at Normal; a facade's result, which its own console line already says).  Unknown keys => Terse (shown at every level).
Detail keyMinDetail(const std::string& key)
{
    if (key == "exponents" || key == "usage" || key == "result") return Detail::Verbose;
    return Detail::Terse;
}

void renderNode(const json& node, std::ostream& os, int indent, Detail d)
{
    if (node.is_array())
    {
        // Array of >=2 uniform objects -> table; a single object (or empty) reads
        // better as a tree; a flat scalar list is one key/value-ish line.
        const bool objRows = !node.empty() &&
            std::all_of(node.begin(), node.end(), [](const json& e){ return e.is_object(); });
        if (objRows && node.size() >= 2) { renderTable(node, os, indent); return; }
        if (objRows)                                                     // single-row -> tree
        {
            for (const auto& e : node) renderNode(e, os, indent, d);
            return;
        }
        if (isScalar(node)) { os << pad(indent) << fmtScalar("", node, true) << "\n"; return; }
        for (const auto& e : node) renderNode(e, os, indent, d);         // ragged array -> recurse
        return;
    }

    if (node.is_object())
    {
        // Split scalar members (a key/value block) from container members (headed sub-nodes), skipping any
        // member gated above the current detail level.  Insertion order is preserved (ordered_json).
        std::vector<std::pair<std::string, const json*>> scalars;
        std::vector<std::pair<std::string, const json*>> containers;
        for (auto it = node.begin(); it != node.end(); ++it)
        {
            if ((int)keyMinDetail(it.key()) > (int)d) continue;          // Verbose-only block, below threshold
            (isScalar(it.value()) ? scalars : containers).emplace_back(it.key(), &it.value());
        }

        if (!scalars.empty()) renderKeyValue(scalars, os, indent);
        for (const auto& [k, v] : containers)
        {
            if (v->empty()) continue;                                    // skip empty sections
            os << pad(indent) << k << ":\n";
            renderNode(*v, os, indent + 1, d);
        }
        return;
    }

    os << pad(indent) << fmtScalar("", node, true) << "\n";              // bare scalar
}

} // anonymous namespace

void RenderConsole(const json& node, std::ostream& os, Detail d)
{
    renderNode(node, os, 0, d);                                          // d gates the field->min-level map
}

std::string RenderJson(const json& node) { return node.dump(2); }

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
    if (json* n = cursorNode()) (*n)[key] = std::move(value);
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

// ONE format for every fold site (see the header).  Goes to std::cout unconditionally -- a fold that only
// shows up in a json nobody opens is still invisible -- and into the run record under folds.<site> when a
// run is open.  Idempotent (run-scoped, below), so a site that re-announces the same fold prints once.
// VmHWM -- the kernel's own high-water mark, so it is correct no matter when we ask (unlike VmRSS, which
// reads whatever happens to be resident at the moment of the call).
double PeakRSS_MB()
{
    std::ifstream f("/proc/self/status");
    std::string line;
    while (std::getline(f, line))
        if (line.rfind("VmHWM:", 0) == 0)
        {
            std::istringstream ss(line.substr(6));
            double kb = 0.0;
            ss >> kb;
            return kb / 1024.0;
        }
    return 0.0;
}

void EmitFold(const std::string& site, size_t nOps, size_t raw, size_t reps, const std::string& note)
{
    const double factor = reps ? double(raw)/double(reps) : 1.0;
    json j;
    j["site"]=site; j["ops"]=(long)nOps; j["raw"]=(long)raw; j["reps"]=(long)reps; j["factor"]=factor;
    if (!note.empty()) j["note"]=note;
    // CURSOR-SCOPED DEDUP, on the console as well as in the record.  A site announces UNCONDITIONALLY at its
    // own trigger -- but several triggers repeat per k-block (the V_loc {G}-star fires once per block), and
    // eight identical lines is noise that trains the reader to skip them.  Dedup lives here, at the caller's
    // cursor (A2: the row files under the builder that made the fold, never at the run root, where a later
    // builder of the same site overwrote an earlier one), never in a process-global latch at the call site.
    if (json* n = cursorNode())
    {
        // A ROW per fold site, the site a FIELD (D-REPORT-TREE-REVIEW C2: "V_loc-long {G}-star" was a key); a site that re-announces
        // with new numbers updates its row in place, so the array keeps first-announcement order.
        json& folds = (*n)["folds"];
        if (!folds.is_array()) folds=json::array();
        auto row=std::find_if(folds.begin(), folds.end(), [&](const json& r){return r.value("site",std::string())==site;});
        if (row!=folds.end() && *row==j) return;                 // already announced, unchanged
        if (row!=folds.end()) *row=j; else folds.push_back(j);
    }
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
    std::cout << stampText(RunElapsed(), nullptr) << std::endl;
}

Section::Section(const std::string& name) : itsName(name), itsDepth(g_cursor.size()), itsT0(RunElapsed())
{
    if (g_stack.empty()) return;                           // inert outside a run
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

Row::~Row()
{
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
    g_cursor.resize(itsDepth);
    if (fresh.empty()) return;
    const double t = RunElapsed();
    stampTimeline(path, t, &itsT0);
    renderSectionToConsole(path, fresh, t, &itsT0);
}

FormatHint HintFor(const std::string& field)
{
    // Field -> (unit, precision).  Small on purpose; grows with each migrated section.
    // Units: energies Hartree, lengths Bohr, exponents a.u.  Unknown -> {"", 6}.
    static const std::vector<std::pair<std::string, FormatHint>> hints = {
        { "densityEcut",   { "Ha", 6 } }, { "ecut",       { "Ha", 6 } }, { "densityEcutFloor", { "Ha", 6 } },
        { "cond",          { "",   3 } }, { "lambdaMin",  { "",   3 } },
        { "lambdaMax",     { "",   3 } }, { "ramMB",      { "MB", 3, true } },
        { "reusePct",      { "%",  1, true } }, { "pct",   { "%",  1, true } },
        { "alpha",         { "a.u.", 4 } }, { "kappa",    { "",   4 } },
        { "cutoffFactor",  { "",   3 } }, { "fieldSharpness", { "", 4 } },
        { "smearingkT",    { "Ha", 6 } }, { "minDE",      { "",   2 } },
        { "minDrho",       { "",   2 } }, { "minDFD",     { "",   2 } },
        { "minFD",         { "",   2 } }, { "kerkerG0",   { "a.u.", 3 } },
        { "momSmearPenalty", { "Ha", 3 } },
    };
    for (const auto& [k, h] : hints) if (k == field) return h;
    return FormatHint{ "", 6 };
}

//============================================================================
// Timing ledger (see the interface doc).  Until 2026-10-27 every Timed ran on the master thread (OMP lived INSIDE
// timed regions).  An OUTER loop over k-blocks (doc/KAxisPlan.md P1, qchem::OuterFor) runs timed per-block work on
// worker threads, so the ledger is MUTEX-guarded and the nesting stack is per THREAD.  Consequence, stated where
// it is read (TimingWindow's table): a bucket filled by outer-loop workers is THREAD-seconds, summed over workers,
// and the master's enclosing bucket charges the loop's wall as its own exclusive time.  Insertion order is
// irrelevant; the table sorts by cost.
//============================================================================
namespace
{
//! THE LEDGER (a mutable static, justified per CLAUDE.md 2026-11-22).  It holds accumulated wall seconds per bucket name, for the whole
//! process.  Per-process is the DESIGN: any layer charges a bucket (report::Timed) with no plumbing, as the report cursor is reached.
//! It never leaks a run's numbers into another's report: nothing reads the totals, only a TimingWindow's DIFFERENCE over its own scope
//! (since 2026-11-22; before, deck::Run cleared it and every other run read nothing).  Thread-safe: every access holds g_timesMutex.
std::map<std::string,double> g_times;
// CALL COUNTS beside the seconds.  A bucket's TOTAL is only comparable against another bucket's total
// when the two fire at the same CADENCE, and the ledger gave no way to know: "rho sampling 3.3 s" vs
// "matrix-free density 30.9 s" reads as a 9x only if both fire once per iteration, and they do not.
// (doc/OpenWork.md: the 1.70-vs-35.0 reading that made the low-rank win look 20x.)  One counter per
// bucket makes the per-call price -- the quantity an optimisation decision actually needs -- readable.
std::map<std::string,size_t> g_calls;
// PER-CALL SAMPLES and PER-PHASE TALLIES beside the totals (the molecular cost census, user 2026-12-05): a total over N calls is an
// AVERAGE, which hides a first build behind memo hits (the LiCoO₂ local PP's one 2.1 ks build read "[x2, 1048 s/call]"), and it says
// nothing about WHO asked.  g_samples[key][i] is the i-th counted call's exclusive seconds, so a window reads its first call at the
// count it opened on; g_phases[key][label] is {calls, seconds} charged under each \c Phase label.  Diagnostic: 4 bytes a call.
std::map<std::string,std::vector<float>> g_samples;
// PROCESS-CPU seconds per bucket, exclusive, charged by main-thread Timed scopes only (see Timed's interface note).  Guarded by g_timesMutex.
std::map<std::string,double> g_cpu;
thread_local std::vector<double> g_tcpuChildren;
const std::thread::id g_mainThread=std::this_thread::get_id();   // static init runs on the main thread
double ProcessCpu() {return double(std::clock())/double(CLOCKS_PER_SEC);}
std::map<std::string,std::map<std::string,std::pair<size_t,double>>> g_phases;
// THE PHASE STACK (per thread) and the DRIVING thread's last label (a mutable static, justified: a diagnostic that cannot change a number,
// CLAUDE.md 2026-11-23's lighter standard).  A worker thread opens no phase, so it charges the label the driving thread last set: exact on
// a serial run, the enclosing phase of an outer loop otherwise.  Guarded by g_timesMutex.
thread_local std::vector<std::string> g_phaseStack;
std::string g_lastPhase="setup";
std::string PhaseLabel()
{
    std::string l;
    for (const auto& p : g_phaseStack) { if (!l.empty()) l+="/"; l+=p; }
    return l;
}
// Nesting stack for EXCLUSIVE times: each open Timed accumulates its children's ELAPSED here, and
// charges only (elapsed - children) to its own bucket -- so buckets are disjoint (see the interface doc).
// PER THREAD: a worker's Timed nests only under that worker's own open scopes (a worker starts with an empty stack,
// so it is nobody's child -- its time is not subtracted from the master's enclosing bucket).
thread_local std::vector<double> g_tchildren;
std::mutex g_timesMutex;   //!< guards g_times / g_calls
}

// COUNT ONLY THE ENTRIES THAT ACTUALLY DID WORK.  The time charged here is EXCLUSIVE (my elapsed minus my
// children's), so a scope whose body delegated to a nested Timed contributes ~0 seconds -- and counting it
// anyway divides real work by inflated entries and under-reports the per-call price.  MEASURED 2026-08-21:
// the XC rho-sampling bucket read 0.021 s/call over 83 entries when 42 of them had branched into the
// matrix-free child; the honest figure over the 41 entries that ran the GEMM was 0.042.  A bucket entered
// with nothing to charge is not a call, for the purpose of the question this number exists to answer.
void AddTime(const std::string& key, double seconds)
{
    std::lock_guard<std::mutex> lock(g_timesMutex);
    g_times[key]+=seconds;
    if (seconds > 1e-9)    // sub-ns == a pass-through entry, not a unit of work
    {
        g_calls[key]++;
        g_samples[key].push_back(float(seconds));
        const std::string label = g_phaseStack.empty() ? g_lastPhase : PhaseLabel();
        auto& ph=g_phases[key][label]; ph.first++; ph.second+=seconds;
    }
}

Phase::Phase(std::string name)
{
    std::lock_guard<std::mutex> lock(g_timesMutex);
    g_phaseStack.push_back(std::move(name));
    g_lastPhase=PhaseLabel();
}
Phase::~Phase()
{
    std::lock_guard<std::mutex> lock(g_timesMutex);
    g_phaseStack.pop_back();
    g_lastPhase = g_phaseStack.empty() ? std::string("setup") : PhaseLabel();
}

Timed::Timed(std::string key)
    : itsKey(std::move(key))
    , itsT0(std::chrono::duration_cast<std::chrono::nanoseconds>(
                std::chrono::steady_clock::now().time_since_epoch()).count())
    , itsCpu0(std::this_thread::get_id()==g_mainThread ? ProcessCpu() : -1.0)
{
    g_tchildren.push_back(0.0);
    if (itsCpu0>=0.0) g_tcpuChildren.push_back(0.0);
}

Timed::~Timed()
{
    const long long t1=std::chrono::duration_cast<std::chrono::nanoseconds>(
                std::chrono::steady_clock::now().time_since_epoch()).count();
    const double elapsed=double(t1-itsT0)*1e-9;
    AddTime(itsKey, elapsed-g_tchildren.back());          // exclusive: my elapsed minus my children's
    g_tchildren.pop_back();
    if (!g_tchildren.empty()) g_tchildren.back()+=elapsed; // I am my parent's child, whole
    if (itsCpu0>=0.0)
    {
        const double cpu=ProcessCpu()-itsCpu0;
        {
            std::lock_guard<std::mutex> lock(g_timesMutex);
            g_cpu[itsKey]+=cpu-g_tcpuChildren.back();
        }
        g_tcpuChildren.pop_back();
        if (!g_tcpuChildren.empty()) g_tcpuChildren.back()+=cpu;
    }
}

namespace
{
long long NowNs()
{
    return std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
//! THE TABLE from a share of the ledger (\a times, \a calls: what was charged in a window), sorted by cost.  The split into SETUP and SCF is
//! by bucket PREFIX, which is why every bucket in the tree is named "setup: ..." or "scf: ..." -- that convention is load-bearing here.
//! One bucket's per-call samples in a window: the first call, the rest's mean, the min and the max.
struct CallSpread { double first=0.0, restPerCall=0.0, min=0.0, max=0.0; };
using PhaseTally=std::map<std::string,std::map<std::string,std::pair<size_t,double>>>;
json LedgerTable(const std::map<std::string,double>& times, const std::map<std::string,size_t>& calls, size_t nIterations,
                 std::optional<double> wall, const std::map<std::string,CallSpread>& spread={}, const PhaseTally& phases={},
                 const std::map<std::string,double>& cpu={})
{
    double setupTotal=0.0, scfTotal=0.0, all=0.0;
    for (const auto& [k,v] : times)
    {
        if      (k.rfind("setup:",0)==0) setupTotal+=v;
        else if (k.rfind("scf:"  ,0)==0) scfTotal  +=v;
        all+=v;
    }
    std::vector<std::pair<std::string,double>> rows(times.begin(), times.end());
    std::sort(rows.begin(), rows.end(), [](const auto& a, const auto& b){return a.second>b.second;});
    json j=json::object();
    // THE RECORD: a bucket's KEY is its name, stable run to run, and its value holds the measurements {seconds, calls, perCall}
    // (D-REPORT-TREE-REVIEW C1, 2026-12-03: the calls and s/call once rode IN the key, so no reader could look a bucket up by name).
    // perCall only when the bucket fired more than once -- a one-shot setup bucket has no cadence.  The console keeps its flat table:
    // \c ConsoleTable folds the measurements back into the label (renderNode would head a sub-object per bucket).
    for (const auto& [k,s] : rows)
    {
        const size_t n=calls.count(k) ? calls.at(k) : 0;
        json b; b["seconds"]=s; b["calls"]=n;
        if (n>1) b["perCall"]=s/double(n);
        if (const auto c=cpu.find(k); c!=cpu.end()) { b["cpu"]=c->second; if (s>1e-6) b["cores"]=c->second/s; }
        if (n>1 && spread.count(k))
        {
            const CallSpread& c=spread.at(k);
            b["first"]=c.first; b["restPerCall"]=c.restPerCall; b["min"]=c.min; b["max"]=c.max;
        }
        if (phases.count(k))
        {
            json p=json::object();
            for (const auto& [label,cs] : phases.at(k)) p[label]={{"calls",cs.first},{"seconds",cs.second}};
            b["phases"]=p;
        }
        j[k]=b;                                 // ordered_json keeps the sorted-by-cost order
    }
    // PEAK RAM beside the time buckets.  VmHWM is the process-wide high-water mark, so on a multi-run process it is the WATERMARK SO FAR.
    if (const double mb=PeakRSS_MB(); mb>0.0) j["PEAK RSS (MB, process high-water)"]=mb;
    // LAST, so they sit at the foot of the table where a reader looking for the comparison numbers finds them.
    j["SETUP TOTAL (pre-SCF, s)"]=setupTotal;
    j["SCF TOTAL (s)"]=scfTotal;
    if (nIterations>0) j["SCF s/ITERATION"]=scfTotal/double(nIterations);
    if (wall)
    {
        j["WALL (s)"]=*wall;
        j["UNBUCKETED (wall - buckets, s)"]=*wall-all;   // what no bucket names: where to add one next
    }
    return j;
}
//! THE CONSOLE VIEW of a \c LedgerTable record: the flat sorted-by-cost table, each bucket one line whose label carries its cadence
//! (\c "name  [xN, s/call]" when it fired more than once), the totals as they are.  Derived from the record, never a second source.
json ConsoleTable(const json& record)
{
    json c=json::object();
    for (auto it=record.begin(); it!=record.end(); ++it)
    {
        if (!it.value().is_object()) { c[it.key()]=it.value(); continue; }      // the totals: scalars
        const double s=it.value().at("seconds").get<double>();
        const size_t n=it.value().at("calls").get<size_t>();
        if (n>1)
        {
            std::ostringstream lbl;
            lbl<<it.key()<<"  [x"<<n<<", "<<std::setprecision(4);
            if (it.value().contains("first"))
                lbl<<"first "<<it.value().at("first").get<double>()<<" s, rest "<<it.value().at("restPerCall").get<double>()<<" s/call]";
            else
                lbl<<(s/double(n))<<" s/call]";
            // WHO ASKED, when more than one phase did: "{scf/fock 20, pilot/fock 6}" (the census's extra-call question).
            if (it.value().contains("phases") && it.value().at("phases").size()>1)
            {
                lbl<<" {";
                bool firstPhase=true;
                for (auto p=it.value().at("phases").begin(); p!=it.value().at("phases").end(); ++p)
                {
                    lbl<<(firstPhase ? "" : ", ")<<p.key()<<" "<<p.value().at("calls").get<size_t>();
                    firstPhase=false;
                }
                lbl<<"}";
            }
            if (it.value().contains("cores")) lbl<<std::setprecision(3)<<" <"<<it.value().at("cores").get<double>()<<" cores>";
            c[lbl.str()]=s;
        }
        else if (it.value().contains("cores"))
        {
            std::ostringstream lbl;
            lbl<<it.key()<<std::setprecision(3)<<"  <"<<it.value().at("cores").get<double>()<<" cores>";
            c[lbl.str()]=s;
        }
        else c[it.key()]=s;
    }
    return c;
}
//! The ledger as it stands, and the difference from a snapshot (a bucket that did not move is left out).
void Snapshot(std::map<std::string,double>& times, std::map<std::string,size_t>& calls, PhaseTally& phases, std::map<std::string,double>& cpu)
{
    std::lock_guard<std::mutex> lock(g_timesMutex);
    times=g_times; calls=g_calls; phases=g_phases; cpu=g_cpu;
}
//! The share since a snapshot, with each moved bucket's per-call spread (from the samples past the snapshot's count) and its phase tally.
void Since(const std::map<std::string,double>& t0, const std::map<std::string,size_t>& c0, const PhaseTally& p0,
           std::map<std::string,double>& dt, std::map<std::string,size_t>& dc, std::map<std::string,CallSpread>& spread, PhaseTally& dp,
           const std::map<std::string,double>& cpu0, std::map<std::string,double>& dcpu)
{
    std::lock_guard<std::mutex> lock(g_timesMutex);
    for (const auto& [k,v] : g_cpu)
    {
        const auto it=cpu0.find(k);
        if (const double d=v-(it==cpu0.end() ? 0.0 : it->second); d>1e-9) dcpu[k]=d;
    }
    for (const auto& [k,byLabel] : g_phases)
    {
        const auto old=p0.find(k);
        for (const auto& [label,cs] : byLabel)
        {
            std::pair<size_t,double> was{0,0.0};
            if (old!=p0.end()) if (const auto w=old->second.find(label); w!=old->second.end()) was=w->second;
            if (cs.first>was.first) dp[k][label]={cs.first-was.first, cs.second-was.second};
        }
    }
    for (const auto& [k,v] : g_samples)
    {
        const auto ic=c0.find(k);
        const size_t from = ic==c0.end() ? 0 : ic->second;
        if (v.size()<=from) continue;
        CallSpread c; c.first=v[from]; c.min=v[from]; c.max=v[from];
        double rest=0.0;
        for (size_t i=from+1; i<v.size(); ++i) { rest+=v[i]; c.min=std::min(c.min,double(v[i])); c.max=std::max(c.max,double(v[i])); }
        if (v.size()>from+1) c.restPerCall=rest/double(v.size()-from-1);
        spread[k]=c;
    }
    for (const auto& [k,v] : g_times)
    {
        const auto it=t0.find(k);
        const double d=v-(it==t0.end() ? 0.0 : it->second);
        const auto ic=c0.find(k);
        const size_t n=g_calls.count(k) ? g_calls.at(k) : 0;
        const size_t dn=n-(ic==c0.end() ? 0 : ic->second);
        if (d>1e-9 || dn>0) { dt[k]=d; dc[k]=dn; }
    }
}
//! THE OPEN DRIVER WINDOWS (a mutable static, justified per CLAUDE.md 2026-11-22): how many \c TimingWindow(driver=true) scopes are open
//! right now.  It is one more piece of the report SINK's scope state, beside the run stack and the cursor above, and process-wide for the
//! same reason they are: the ledger it qualifies is process-global by design (any layer charges a bucket with no plumbing), so "is a
//! point or a run total measuring around me?" is a process-wide question.  It is not previous-run state: every window decrements it on
//! close (RAII), so it is 0 between runs and cannot leak across a test binary or a geometry series.  Thread-safe: atomic.
std::atomic<int>             g_driversOpen{0};
}

TimingWindow::TimingWindow(std::string label, bool driver) : itsLabel(std::move(label)), itsDriver(driver), itsT0(NowNs())
{
    Snapshot(itsTimes, itsCalls, itsPhases, itsCpu);
    if (itsDriver) ++g_driversOpen;
}
TimingWindow::~TimingWindow() { if (itsDriver) --g_driversOpen; }

bool TimingWindow::DriverOpen() { return g_driversOpen.load()>0; }

void TimingWindow::Restart() { Snapshot(itsTimes, itsCalls, itsPhases, itsCpu); itsT0=NowNs(); }

json TimingWindow::Breakdown(size_t nIterations) const
{
    std::map<std::string,double> dt; std::map<std::string,size_t> dc; std::map<std::string,CallSpread> spread; PhaseTally dp;
    std::map<std::string,double> dcpu;
    Since(itsTimes, itsCalls, itsPhases, dt, dc, spread, dp, itsCpu, dcpu);
    return LedgerTable(dt, dc, nIterations, double(NowNs()-itsT0)*1e-9, spread, dp, dcpu);
}

void TimingWindow::Report(size_t nIterations, const std::string& key, const std::string& label)
{
    const json j=Breakdown(nIterations);
    Restart();
    if (!g_stack.empty()) Set(key, j);                   // one level in, where the caller stands
    std::cout << "\n[timing] " << (label.empty() ? itsLabel : label) << "\n";      // ALWAYS: a facade run driven from a test or a session has no console attached
    RenderConsole(ConsoleTable(j), std::cout, Detail::Normal);
    std::cout << std::flush;
}

} // namespace qchem::report
