// File: Common/Imp/Parallel.C  The BLAS thread pin (rationale on the declaration).
module;
#ifdef QCHEM_OPENMP
#include <omp.h>      // omp_in_parallel: InParallelRegion
#endif
#include <stdlib.h>   // setenv (the OpenMP wait policy -- see StopOmpThreadsBusyWaiting): POSIX, so not in std.compat
#include <cblas.h>   // openblas_set_num_threads -- an OpenBLAS extension, declared here by the
                     // openblas alternative of cblas.h (netlib's has no such call, which is the
                     // point: a BLAS swap breaks the build here rather than silently unpinning).
module qchem.Parallel;
import std.compat;

namespace qchem {

namespace {
//! \brief THE PROCESS'S THREAD SETTING for our OpenMP regions and the BLAS pool, > 0 = set by a run.  MUTABLE STATIC, justified
//! (CLAUDE.md, user 2026-11-22; the category "a process resource's setting, written only inside a RAII scope", controller ruling
//! 2026-12-21 on the module review of qcCommon F3):
//! - WHAT: the counts every region and the OpenBLAS pool use.  Both resources are per process (libomp's team, OpenBLAS's pool), so the
//!   setting is too; handing it down each library's call chain would not make the pool per run.
//! - WHO WRITES: only a \c ScopedWorkerThreads (a run's scope: DeckRun, the binding, a test), which restores the previous value on exit,
//!   and \c SetRunThreads (a run-control command between SCF iterations), which THROWS unless such a scope is open (\c g_scopes), so
//!   every write is undone when its run ends and nothing leaks into the next run in the process.
//! - THREADS: written only on the calling thread outside any parallel region (a scope's ctor/dtor, an SCF iteration boundary); read
//!   inside regions.  The OpenMP fork orders the write before every read, so a plain int is race-free; the weekly TSan run is the check.
//!   Two runs at once in one process would share it; the GUI runs one computation at a time.
//! - NOT importer-writable: module-private here (it was an exported \c inline in the interface until F3).
int g_workerOverride=0;
int g_blasOverride=0;
int g_scopes=0;   //!< open ScopedWorkerThreads (same thread and ordering discipline as the two counts above)
}

int ParseThreadCount(const char* s, int dflt, int autoCount)
{
    if (!s || !*s) return dflt;
    char* end=nullptr;
    const long v=std::strtol(s, &end, 10);
    if (end==s || *end!='\0' || v<0) return 1;
    return v==0 ? autoCount : int(v);
}

int WorkerThreads()
{
    if (g_workerOverride>0) return g_workerOverride;
    static const int n=[]
    {
        const char* s=std::getenv("QCHEM_OPENMP_THREADS");
        if (!s) s=std::getenv("GPW_OMP_THREADS");            // deprecated alias
        return ParseThreadCount(s, 1, PhysicalCores());
    }();
    return n;
}

int BlasThreads()
{
    if (g_blasOverride>0) return g_blasOverride;      // a run's scope (ScopedWorkerThreads)
    static const int n=[]{ const char* s=std::getenv("QCHEM_BLAS_THREADS"); const int v=s?std::atoi(s):1;
                           return v<1 ? 1 : v; }();
    return n;
}

ScopedWorkerThreads::ScopedWorkerThreads(int openmp, int blas)
    : itsOld(g_workerOverride), itsOldBlasOverride(g_blasOverride), itsOldBlasPool(openblas_get_num_threads())
{
    ++g_scopes;
    if (openmp>0) g_workerOverride=openmp;
    if (blas>0) { g_blasOverride=blas; openblas_set_num_threads(blas); }
}

ScopedWorkerThreads::~ScopedWorkerThreads()
{
    if (g_blasOverride!=itsOldBlasOverride || openblas_get_num_threads()!=itsOldBlasPool) openblas_set_num_threads(itsOldBlasPool);
    g_blasOverride=itsOldBlasOverride;
    g_workerOverride=itsOld;
    --g_scopes;
}

void SetRunThreads(const ThreadCounts& c)
{
    if (g_scopes==0)
        throw std::logic_error("SetRunThreads: no ScopedWorkerThreads is open -- a run's thread change must sit inside the run's scope "
                               "(DeckRun, the binding, a test), which restores the counts when the run ends; unscoped, it would leak "
                               "into the next run in this process");
    if (c.openmp>0) g_workerOverride=c.openmp;
    if (c.blas>0)   { g_blasOverride=c.blas; openblas_set_num_threads(c.blas); }
}

ThreadCounts CurrentThreads() {return ThreadCounts{WorkerThreads(), openblas_get_num_threads()};}

int PhysicalCores()
{
    static const int n=[]
    {
        std::set<std::string> cores;
        for (int c=0; c<4096; ++c)
        {
            std::ifstream f("/sys/devices/system/cpu/cpu"+std::to_string(c)+"/topology/thread_siblings_list");
            if (!f) break;
            std::string sib; f>>sib;
            cores.insert(sib);                              // the SMT siblings of one core list the same string
        }
        const int hw=int(std::thread::hardware_concurrency());
        return cores.empty() ? (hw>0 ? hw : 1) : int(cores.size());
    }();
    return n;
}

std::string ThreadSummary()
{
    const char* q=std::getenv("QCHEM_OPENMP_THREADS");
    const char* g=std::getenv("GPW_OMP_THREADS");
    return "OpenMP regions=" + std::to_string(WorkerThreads()) + " ("
         + (g_workerOverride>0 ? std::string("the run's threads.openmp")
            : q ? "QCHEM_OPENMP_THREADS="+std::string(q)
              : g ? "deprecated GPW_OMP_THREADS="+std::string(g)+" -- use QCHEM_OPENMP_THREADS"
                  : std::string("QCHEM_OPENMP_THREADS unset => serial")) + "), BLAS="
         // The count OpenBLAS ACTUALLY runs, not the request: an unpinned pool printed "BLAS=1" here while 16 threads ran (2026-10-31).
         + std::to_string(openblas_get_num_threads())
         + (g_blasOverride>0 ? std::string(" (the run's threads.blas)")
            : " (QCHEM_BLAS_THREADS" + (std::getenv("QCHEM_BLAS_THREADS") ? "="+std::string(std::getenv("QCHEM_BLAS_THREADS")) : std::string(" unset => 1")) + ")")
         + (openblas_get_num_threads()!=BlasThreads() ? "  [WARNING: BLAS is NOT pinned to the requested "+std::to_string(BlasThreads())+"]" : "")
         // ⚠ N BLAS threads INSIDE each of N OpenMP threads is the nesting that measured as a net loss (oversubscription;
         // the OpenBLAS workers spin against our regions).  Say so on the line a benchmark row copies.
         + ((WorkerThreads()>1 && BlasThreads()>1) ? "  [WARNING: threaded BLAS under threaded OpenMP regions -- oversubscribes]" : "");
}

void FixBlasThreads()
{
    // ⛔ STOP THE OpenBLAS POOL BUSY-WAITING FIRST -- it is the SAME defect StopOmpThreadsBusyWaiting
    // fixes for libomp, one runtime down, and without it a threaded BLAS is a NET LOSS (measured
    // 2026-09-06, MnO 12-thread, doc/ParallelAndOraclePlan.md 1.3):
    //
    //     QCHEM_BLAS_THREADS=1                        wall 67.07 s  CPU 587%  H_xc 9.10 s
    //     QCHEM_BLAS_THREADS=6                        wall 69.68 s  CPU 773%  H_xc 5.73 s   <- bucket
    //     QCHEM_BLAS_THREADS=12                       wall 76.97 s  CPU 905%  H_xc 6.11 s      1.6x
    //     QCHEM_BLAS_THREADS=6 + THREAD_TIMEOUT=1     wall 62.01 s  CPU 624%  H_xc 5.75 s      FASTER
    //
    // i.e. threading the GEMM made its own bucket 1.6x faster and the WHOLE RUN SLOWER, because the
    // OpenBLAS workers spin between calls and our OpenMP regions are what they steal from.  With the
    // spin off the bucket win reaches the wall (and V_H drops 8.35 -> 7.65 s for the same reason).
    // The value is an exponent-ish spin count, not ms; 1 is the practical minimum.
    //
    // MUST precede openblas_set_num_threads: OpenBLAS reads this when its pool initialises, and that
    // call is typically the first thing to initialise it.  overwrite=0, so an explicit setting in the
    // environment still wins and the A/B above stays runnable.
    setenv("OPENBLAS_THREAD_TIMEOUT", "1", 0);
    openblas_set_num_threads(BlasThreads());
}

void StopOmpThreadsBusyWaiting()
{
    // overwrite=0: an explicit setting in the environment WINS, so the A/B in the header stays runnable.
    setenv("KMP_BLOCKTIME",   "0",       0);   // libomp: spin 0 ms, then sleep (default is 200 ms)
    setenv("OMP_WAIT_POLICY", "PASSIVE", 0);   // the standard spelling, for any other runtime
}

namespace {
// ★ THE PIN RUNS WHEN qcCommon LOADS, so EVERY executable gets it -- rundeck, gpwprobe, ITMain, the UT mains and the pybind
// module -- not only the mains that remember to call it.  rundeck and gpwprobe never did: OpenBLAS ran its default pool
// (16 spinning threads, ~1300% CPU beside a 6-thread run) while the banner said BLAS=1 (2026-10-31 perf of a β-MnO₂ PW run).
// Load order is safe: libopenblas is a dependency of qcCommon, so its own constructor (the pool) has run, and the libraries
// that call BLAS depend on qcCommon, so they load after this.  This is the ONE home: no main() calls these.
// ★ WHY A LOAD-TIME setenv IS ACCEPTABLE HERE (module review of qcCommon, step 7; CLAUDE.md asks a justification of hidden process state):
//  - it SETS NO NUMBER: the three variables are the runtimes' idle policies (OpenBLAS's spin timeout, libomp's block time, the standard
//    OMP_WAIT_POLICY), so they change CPU use between parallel regions, never a result (D-ENV: env sets no numbers -- this is the
//    opposite direction, our defaults written FOR the runtimes, never read back by our code);
//  - the runtimes read them ONCE, when their pools start, so the only correct time is before the first parallel region or BLAS call:
//    load time is the one point that reaches every executable (the rundeck / gpwprobe lesson above);
//  - overwrite=0: a value the user exports wins, so nothing is hidden from a user who sets one, and the A/B rows above stay runnable;
//  - single-threaded by construction: static initialisation runs before main() starts any thread, and nothing writes them again.
[[maybe_unused]] const bool theThreadPolicyIsSet=[]{ FixBlasThreads(); StopOmpThreadsBusyWaiting(); return true; }();
}


// THE OUTER-LOOP MARKER (declared in the interface, module-linkage; OuterFor and InnerThreads are its only users).  The nesting depth of
// THIS thread: a thread_local RAII counter, so per-thread by construction and never shared; OuterLoopScope increments it on entry and
// decrements it on exit.  CLAUDE.md, mutable statics.
namespace { thread_local int g_outerDepth=0; }
bool InOuterLoop() {return g_outerDepth>0;}
OuterLoopScope::OuterLoopScope()  {++g_outerDepth;}
OuterLoopScope::~OuterLoopScope() {--g_outerDepth;}
int OuterThreads(size_t width)
{
    const int n=WorkerThreads();
    return (n>1 && !InOuterLoop() && width>=size_t(n)) ? n : 1;
}
int InnerThreads() {return InOuterLoop() ? 1 : WorkerThreads();}
bool InParallelRegion()
{
#ifdef QCHEM_OPENMP
    if (omp_in_parallel()) return true;   // an active region (more than one thread)
#endif
    return InOuterLoop();                 // an OuterFor item: on a worker, or on the calling thread of a concurrent loop
}

} // namespace qchem
