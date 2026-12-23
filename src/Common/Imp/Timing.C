// File: Common/Imp/Timing.C  Implementation of qchem.Timing: the timing ledger, its windows, and the peak RSS.
//
//   Moved verbatim out of Imp/Reporting.C (the Reporting split R2, doc/ReportingSplitDesign.md).  The ledger keeps its own state and its
//   own mutex; it reaches the report only through Reporting's public face (TimingWindow::Report writes its table one level in with Set
//   and renders it with RenderConsole).
module;
#include <ctime>   // CLOCKS_PER_SEC: a macro, which import std does not carry

module qchem.Timing;
import std.compat;
import qchem.Json;        // nlohmann::ordered_json
import qchem.Reporting.Render;   // json, Depth, Set, RenderConsole, Detail: TimingWindow::Report files and prints its table

namespace qchem::report {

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
//! THE TABLE from a share of the ledger (\a times, \a calls: what was charged in a window), sorted by cost, then the \a groups' totals: each
//! sums its buckets by name PREFIX, so the opener's convention (a calculation's "setup: ..." / "scf: ...") is load-bearing there, not here.
//! One bucket's per-call samples in a window: the first call, the rest's mean, the min and the max.
struct CallSpread { double first=0.0, restPerCall=0.0, min=0.0, max=0.0; };
using PhaseTally=std::map<std::string,std::map<std::string,std::pair<size_t,double>>>;
json LedgerTable(const std::map<std::string,double>& times, const std::map<std::string,size_t>& calls, size_t nIterations,
                 std::optional<double> wall, const std::vector<TimingGroup>& groups, const std::map<std::string,CallSpread>& spread={},
                 const PhaseTally& phases={}, const std::map<std::string,double>& cpu={})
{
    std::vector<double> groupTotal(groups.size(), 0.0);
    double all=0.0;
    for (const auto& [k,v] : times)
    {
        for (auto&& [g, total] : std::views::zip(groups, groupTotal)) if (k.rfind(g.prefix,0)==0) total+=v;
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
    for (auto&& [g, total] : std::views::zip(groups, groupTotal)) j[g.total]=total;
    if (nIterations>0)
        for (auto&& [g, total] : std::views::zip(groups, groupTotal)) if (!g.perIteration.empty()) j[g.perIteration]=total/double(nIterations);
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

TimingWindow::TimingWindow(std::string label, bool driver, std::vector<TimingGroup> groups)
    : itsLabel(std::move(label)), itsDriver(driver), itsGroups(std::move(groups)), itsT0(NowNs())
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
    return LedgerTable(dt, dc, nIterations, double(NowNs()-itsT0)*1e-9, itsGroups, spread, dp, dcpu);
}

void TimingWindow::Report(size_t nIterations, const std::string& key, const std::string& label)
{
    const json j=Breakdown(nIterations);
    Restart();
    if (Depth()>0) Set(key, j);                          // one level in, where the caller stands
    // ALWAYS on the console (Console(): std::cout when a facade run from a test or a session has none attached), composed whole first so
    // the sink receives the table in one write (Reporting.C, "THE CONSOLE").
    std::ostringstream os;
    os << "\n[timing] " << (label.empty() ? itsLabel : label) << "\n";
    RenderConsole(ConsoleTable(j), os, Detail::Normal);
    Console() << os.str() << std::flush;
}


} // namespace qchem::report
