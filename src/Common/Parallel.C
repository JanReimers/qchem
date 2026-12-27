// File: Common/Parallel.C  The ONE opt-in worker-thread count, shared by every parallel region.
//
// HISTORY.  The GPW pair loops (PG_Cart_MnD::NR_Evaluator::PairThreads) established the policy: SERIAL BY DEFAULT, opted into with
// QCHEM_OPENMP_THREADS (the old name GPW_OMP_THREADS is a deprecated alias), or per run with a ScopedWorkerThreads (a deck's `threads`).
// This module is that knob, lifted out of the one evaluator that owned it (doc/GPWPlan1.md item 1: "OMP coverage beyond the pair loops"), so
// the other hot sites read the SAME number instead of each growing its own getenv.  Serial by default is not timidity: a threaded reduction
// sums in a load-dependent order, so the bit-anchors (and the OpenBLAS pin) only mean what they say on the serial path, and the suite runs
// many test binaries at once (ctest -j8).  ONE rule for every region (2026-10-02, user): the Becke-mesh build used to default to ALL cores
// while the others defaulted to 1, which made a "serial" run show 500% CPU.

//! \brief qchem.Parallel: the one worker-thread count every parallel region reads, a scope that sets it, and the outer/inner loop split.
//! \ingroup qcCommon
//!
//! A run is serial unless it asks for threads, with the environment variable QCHEM_OPENMP_THREADS or with a \c ScopedWorkerThreads (which is
//! what an input deck's `threads` opens).
//!
//! \anchor Parallel_usage
//! \par Usage
//! \include Common/examples/Parallel.C
//!
//! \par Which loops give the same result at any thread count
//! A loop where each OUTPUT element is computed by one thread, in the serial order, gives bit for bit the serial result.  A loop that sums
//! into one number from several threads does not, because the order of the sum changes with the schedule.  Say so where you write one.
export module qchem.Parallel;
import std.compat;

export namespace qchem {

//! \brief The number of PHYSICAL cores (not hardware threads): the distinct (package, core) pairs in sysfs
//! `thread_siblings_list`, else \c hardware_concurrency().  8 on an i7-10700 (16 hardware threads).  What
//! \c QCHEM_OPENMP_THREADS=0 ("auto") resolves to: SMT adds little for these floating-point loops, so half the
//! hardware threads is the right number only when SMT is on -- this reads the truth.
//! Exported for its unit test (UTCommon Parallel.PhysicalCores...); production reads it through \c WorkerThreads.
int PhysicalCores();

//! \brief The pure parse behind the thread-count knob: null/empty \a s gives \a dflt; "0" means AUTO = \a autoCount;
//! a positive integer is itself; anything else (negative, garbage) is 1.  A function of its arguments so it is
//! unit-testable; the env read below happens once per process.
int ParseThreadCount(const char* s, int dflt, int autoCount);

//! \brief The thread count for every OpenMP region the project owns: the open \c ScopedWorkerThreads's count, else the environment variable
//! \c QCHEM_OPENMP_THREADS, read once per process:
//!   - not set: 1, a serial run;
//!   - 0: the number of physical cores (\c PhysicalCores);
//!   - N: N threads.
//!
//! The older name \c GPW_OMP_THREADS is still read, as a deprecated alias.
int WorkerThreads();

} // export namespace qchem

//--------------------------------------------------------------------------------------------------------------------
//  ONE LEVEL OF THREADS AT A TIME (doc/KAxisPlan.md §5 ruling 2, 2026-10-27).
//
//  An OUTER loop runs independent items (k-blocks, block pairs) concurrently when it is at least as wide as the thread
//  count; otherwise it runs serially and the INNER loops (LMultiplet pairs, mesh points) keep the threads, as before.  Never
//  both: a worker thread of an outer loop is marked (OuterLoopScope), and every inner region asks InnerThreads(), which
//  answers 1 there.  Explicit rather than left to the OpenMP runtime's nesting default.
//
//  DETERMINISM: OuterFor only computes item i into the caller's slot i; the caller reduces the slots IN ITEM ORDER,
//  serially.  So an outer-threaded loop is BIT-IDENTICAL to the serial one -- unlike an inner region that partitions a
//  reduction (per-thread buffers combined in arrival order), which is not.
//--------------------------------------------------------------------------------------------------------------------
// Not exported (module review of qcCommon, the export audit): only InnerThreads and OuterFor below use these, and a template in this
// interface reaches module-linkage names from its definition context.  No importer marks or tests the outer-loop state itself.
// Bodies in Imp/Parallel.C (module review of qcCommon: a body edit rewrote the BMI every importer reads), with the per-thread depth
// counter they share.  The cost is one call per outer ITEM or per inner REGION, never per point.
namespace qchem {
//! Is this thread running an item of an outer loop?
bool InOuterLoop();
//! Marks the current thread as running an outer-loop item for its lifetime (RAII; nests).
struct OuterLoopScope
{
    OuterLoopScope();
    ~OuterLoopScope();
    OuterLoopScope(const OuterLoopScope&)=delete;
    OuterLoopScope& operator=(const OuterLoopScope&)=delete;
};
//! The thread count for an OUTER loop over \a width independent items: \c WorkerThreads() when the loop is at least
//! that wide (and not itself inside an outer item), else 1 -- the inner regions then keep the threads.
int OuterThreads(size_t width);
} // namespace qchem

export namespace qchem {

//! \brief Is this thread inside a parallel region: an item of an \c OuterFor that runs concurrently, or an active OpenMP region of more
//! than one thread?  For code that only the run's own thread may run (the run report's cursor writes and its console: an outer-loop
//! worker writing there would race and land wherever the schedule put it).  False on a serial run, where \c OuterFor runs in order.
bool InParallelRegion();
//! The thread count for an INNER region (pairs, points): 1 inside an outer-loop item, else \c WorkerThreads().
int InnerThreads();
//! \brief Run \a f(i) for i in [0, n): concurrently when \a n is at least \c WorkerThreads() (and this is not already an outer-loop
//! item), else in order on the calling thread.  Inside an item \c InnerThreads() answers 1.  \a f writes ONLY its
//! own result slot (the caller reduces in item order afterwards, which is what keeps the loop bit-identical to serial).
//! The FIRST exception a worker throws is rethrown here, after the loop; later ones are dropped.
template <class F> void OuterFor(size_t n, F&& f)
{
    const int nt=OuterThreads(n);
    if (nt<=1) { for (size_t i=0;i<n;i++) f(i); return; }
    std::exception_ptr first;
    std::mutex         firstLock;
#ifdef QCHEM_OPENMP
    #pragma omp parallel for num_threads(nt) schedule(dynamic,1)
#endif
    for (size_t i=0;i<n;i++)
    {
        OuterLoopScope scope;
        try { f(i); }
        catch (...) { std::lock_guard<std::mutex> g(firstLock); if (!first) first=std::current_exception(); }
    }
    if (first) std::rethrow_exception(first);
}
// OpenWork §2 "Per-run thread count", user 2026-11-12: "The user should have the ability to select thread count for a run".
//! \brief A run's two thread counts, as an input deck's `threads` states them.  0 means the process's own count (the environment variables
//! QCHEM_OPENMP_THREADS and QCHEM_BLAS_THREADS).
//!
//! \ref Parallel_usage "Sample"
struct ThreadCounts
{
    int openmp = 0;   //!< the OpenMP worker regions (\c WorkerThreads()); 0 = the process's
    int blas   = 0;   //!< the BLAS pool (\c BlasThreads(), set on OpenBLAS); 0 = the process's
    bool operator==(const ThreadCounts&) const = default;
};
//! \brief For this scope, \c WorkerThreads() answers \a openmp and the BLAS pool runs \a blas threads (each when > 0); both are
//! restored on destruction.
//!
//! A run opens one around its work, and a test uses it to compare a serial and a threaded result in one program.  Open it outside any
//! parallel region.  The counts belong to the whole process, so two runs going at once in one process share them.
//!
//! \ref Parallel_usage "Sample"
struct ScopedWorkerThreads
{
    explicit ScopedWorkerThreads(int openmp, int blas=0);
    explicit ScopedWorkerThreads(const ThreadCounts& c) : ScopedWorkerThreads(c.openmp, c.blas) {}
    ~ScopedWorkerThreads();
    ScopedWorkerThreads(const ScopedWorkerThreads&)=delete;
    ScopedWorkerThreads& operator=(const ScopedWorkerThreads&)=delete;
private:
    int itsOld, itsOldBlasOverride, itsOldBlasPool;
};
//! \brief Change a run's thread counts while it runs: \a c.openmp for \c WorkerThreads() and \a c.blas for the BLAS pool, each when > 0 (0
//! keeps that pool as it is).
//!
//! The enclosing \c ScopedWorkerThreads restores the counts it found when the run ends.  Throws \c std::logic_error when none is open: the
//! change would outlive its run.  Call it on the run's own thread, outside any parallel region (\c qchem.RunControl applies a user's
//! request between two SCF iterations).
void SetRunThreads(const ThreadCounts& c);
//! The counts the next parallel region will use: \c WorkerThreads() and the BLAS pool's live size.
ThreadCounts CurrentThreads();
//! \brief A mutex for a LAZY cache that an outer-loop worker may fill (\c std::lock_guard on \c m).  Copying the owner
//! gives the copy a FRESH lock -- a copied cache is a different cache, so it never shares the original's mutex.
//!
//! \par Usage
//! \snippet Common/examples/Parallel.C lazylock
//! From \ref Parallel_usage "the module's sample".
struct LazyLock
{
    mutable std::mutex m;
    LazyLock() {}
    LazyLock(const LazyLock&) {}
    LazyLock& operator=(const LazyLock&) {return *this;}
};

// WHY A FIXED COUNT (2026-09-06).  The original pin was a correctness knob: OpenBLAS auto-sizes its pool from machine load when left
// alone, the reduction order inside a GEMM then varies between runs of the same binary, and that was measured moving an SCF total by
// >2e-5 with the machine-eps anchors flapping.  Default 1 is that pin, so no banked number moves unless a run asks.
//! \brief The number of BLAS threads: the environment variable \c QCHEM_BLAS_THREADS, read once per process; 1 when not set.
//!
//! What makes results repeatable is that the count is FIXED, not that it is 1.  Left alone, OpenBLAS sizes its pool from the machine's load,
//! so the order of a sum changes from run to run.  A different fixed count changes the last digit once, and then always the same way.
int BlasThreads();

//! \brief The EFFECTIVE thread state of a run, one line, for the run banner: the OpenMP worker count and the BLAS count,
//! each with the knob that set it.
std::string ThreadSummary();



} // export namespace qchem

// Not exported (module review of qcCommon, the export audit): Imp/Parallel.C's load-time initialiser is their ONE caller.
namespace qchem {

// Fix the BLAS to exactly \c BlasThreads() threads.  **Runs automatically when qcCommon loads** (with
// \c StopOmpThreadsBusyWaiting; 2026-10-31, after rundeck/gpwprobe were found running an unpinned 16-thread pool), so every
// executable and the pybind module are pinned.  That static initialiser is the ONE home: no \c main() calls it.
//
// ⚠ **WHEN >1 IS SAFE, AND WHY IT IS NOT THE NESTING HAZARD IT LOOKS LIKE** (measured 2026-09-06).
// The standing rule was "one level of parallelism, ours": flat OpenMP regions above (pair loops,
// XC-mesh tables), BLAS pinned underneath.  But at the site that motivated this -- the XC-mesh
// quadrature \f$H_{xc}=\Phi^\dagger\mathrm{diag}(wv)\Phi\f$ -- **there is no level above.**
// `Blocked_WF`'s Fock assembly walks the irrep blocks in a PLAIN SERIAL `for`, and there is no
// `#pragma omp` anywhere in `WaveFunction` or `Hamiltonian`.  So the dispatched `zgemm` runs on one
// core with eleven idle, and letting BLAS have them oversubscribes nothing: our OpenMP regions and
// this GEMM never overlap in TIME.  (doc/Benchmark.md §7c read the same 1.21× as "the level above is
// only 2 wide"; the level above is not 2 wide, it is not parallel at all.)
// ⚠ NO LONGER TRUE WHEN AN OUTER LOOP ENGAGES (2026-10-28): the Fock assembly now runs its basis blocks concurrently
// (\c OuterFor, doc/KAxisPlan.md P2) whenever the blocks are at least as many as the worker threads, and the response's
// pair loops have since P1.  Inside such an item a BLAS > 1 oversubscribes -- the banner's WARNING stands.
// ⇒ Raise this only where that holds.  A future concurrent outer level over k-blocks/spins would make
// `outer_width x BlasThreads() ~ cores` the rule instead, which is why the count is a NUMBER here and
// not a bool.
//
// Deliberately a hard call into OpenBLAS rather than the \c OPENBLAS_NUM_THREADS env var (visible in
// the source, not in someone's shell) and rather than a weak symbol (a BLAS swap must fail LOUDLY at
// link time, not silently unpin the run).
//! Fix the BLAS pool to \c BlasThreads() threads.  Runs by itself when the library loads.
void FixBlasThreads();

// Stop the OpenMP threads BUSY-WAITING between parallel regions.  Runs at qcCommon load beside \c FixBlasThreads
// -- same shape, same reason: a process-wide runtime setting belongs in the source where it can be read, not in someone's shell.
//
// ⛔ WHY (measured 2026-09-04).  LLVM's libomp spins for **200 ms** after every parallel region before
// letting a thread sleep (`KMP_BLOCKTIME`, default 200).  Our regions are PER LMULTIPLET PAIR -- short and
// very numerous -- so the threads spend most of their life spinning on a barrier, and every spun cycle
// is billed as CPU.  On NaF SR2 Γ at 12 threads:
//
//     default            wall 10.99 s   CPU 94.6 s
//     KMP_BLOCKTIME=0    wall 10.92 s   CPU 32.6 s      <- same wall, same Etot, 62 s of pure spin gone
//
// ⇒ **65% of the billed CPU was doing nothing**, which made every threaded row in doc/Benchmark.md
// meaningless -- the protocol's standing warning ("a 294 s serial build billed ~590 s CPU at 16
// threads") was this, and §7's threaded table could not be filled while it stood.
//
// Set with overwrite=0, so an explicit `KMP_BLOCKTIME` / `OMP_WAIT_POLICY` in the environment still
// wins -- the A/B above has to stay runnable.  Env rather than \c kmp_set_blocktime() because that is a
// libomp extension needing <omp.h>, and this file deliberately makes no \c omp_*() calls.
// \note MUST run before the first parallel region: libomp reads these at its own init, which is the
// first OMP call in the process; qcCommon's load-time initialiser runs before \c main(), so before any region.
//! Let the OpenMP threads sleep between parallel regions instead of spinning, unless the environment sets
//! KMP_BLOCKTIME or OMP_WAIT_POLICY.  Runs by itself when the library loads, before any parallel region.
void StopOmpThreadsBusyWaiting();

} // namespace qchem
