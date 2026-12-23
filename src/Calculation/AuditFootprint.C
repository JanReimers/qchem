// File: Calculation/AuditFootprint.C  How much memory an audit reference will take, and how much the run has: the resource half of
//! \file Calculation/AuditFootprint.C
//! \brief How much memory an audit reference will take, and how much the run has: the resource half of the raster pilot's and the postSCF
//! audits' policy (OpenWork (e), "the audit RSS refusal", ruled 2026-11-07).
//! \ingroup qchem
// the raster pilot's and the postSCF audits' policy (OpenWork (e), "the audit RSS refusal", ruled 2026-11-07).
//
// An audit (the pilot's x + 8 and density-ball x 2 references, a Becke climb rung, a postSCF gridAudit / meshAudit / eggBox) builds a
// whole REFERENCE basis and Hamiltonian beside the run's, at the converged D.  On Li q3 aug k12 the Becke audit alone added 2.0 GB to a
// 1.3 GB run.  The policy layer (SolidCalculation) asks this module, before each reference is built, what it will take, and REFUSES ON
// RESOURCES when even the low end of the band will not fit (CLAUDE.md: three outcomes).
//
// THREE NAMED PIECES, kept apart (CLAUDE.md: a rigorous formula and its empirical correction never fold together):
//   1. the BYTE COUNT (CountAuditBytes): the objects a reference provably builds per Bloch block, from the sizes setup knows;
//   2. the CALIBRATION (kAuditFootprintCalibration: eta, kappa): measured on real runs, the record at its declaration;
//   3. the BAND (the same record): the spread of measured / estimated over those runs.
// EstimateAuditFootprint combines them in one place, and every policy row reports all three beside the memory available.
export module qchem.AuditFootprint;
import std.compat;
import qchem.Reporting;   // report::json: the policy row's numbers

export namespace qchem
{

//! One Bloch block of a reference, as the byte count needs it.
struct AuditBlock
{
    std::size_t nFunctions = 0;
    bool        real       = false;   //!< a real (TRIM) block stores 8 B per element, a complex one 16 B
};

//! What one audit reference will build, in sizes the run knows BEFORE building it.
struct AuditReferenceSize
{
    std::string             name;
    double                  rasterPoints = 0.0;   //!< P: the reference ladder's points, summed over its levels (N_x N_y N_z each)
    double                  meshPoints   = 0.0;   //!< N_xc: the reference's XC mesh (\c qcMesh::BeckeMeshCost, or n^3 for a uniform one)
    std::vector<AuditBlock> blocks;               //!< the run's IBZ blocks (the reference has the same k mesh and the same functions)
    std::size_t             spinChannels = 1;     //!< 2 on a polarized run
    std::size_t             tablesPerFunction = 1;//!< 4 for a GGA: Phi and its three gradient tables, each N_xc x nf (qchem.PhiTablesPolicy's
                                                  //!< WithGradientTables).  Until 2026-12-11 a GGA reference was counted at 1: LiCoO2 PBE's L77
                                                  //!< Becke climb rung was admitted at 4.9 GB and its tables alone were 9.8 GB (lane S)
};

//! \brief THE RIGOROUS PART: the bytes of the two block-sized objects a reference builds.
//!   - phiTables    = N_xc x Sum_b nf_b s_b x t: every block's functions collocated on the XC mesh (s = 8 real, 16 complex), t tables per
//!                    function (1, or 4 for a GGA's Phi and gradient, \c AuditReferenceSize::tablesPerFunction);
//!   - rasterFields = P x Sum_b s_b x spinChannels: one raster-sized field per block (per spin channel), over every ladder level.
//! What it leaves out (the reference's G-ball, its mesh's weights, the term matrices, allocator slack) is the calibration's to absorb.
//! The spin factor on the raster fields is an ASSUMPTION: every calibration run was unpolarized (record below).
struct AuditBytes
{
    double phiTables    = 0.0;
    double rasterFields = 0.0;
    double Known() const {return phiTables+rasterFields;}
};
AuditBytes CountAuditBytes(const AuditReferenceSize&);

//! \brief THE EMPIRICAL PART: estimate = eta x Known + kappa x P, and the band of measured / estimate it was fitted with.
//!
//! MEASUREMENT RECORD (lane A, 2026-11-07; tables in the side-session notes laneA_e_rss_calibration.md).  A temporary probe read
//! VmRSS / VmHWM around each reference build in SolidCalculation::CompareAtFixedD (malloc_trim(0) and an HWM reset at entry):
//! "measured" = the peak above the trimmed entry.  Four REAL pilot runs (the ruling: never a synthetic series), 5 references each
//! (pilot x + 8 and density ball x 2 at rounds 1 and 2, and the postSCF Becke 60/35 audit), 4 threads, Release:
//!   - Li bcc q3 aug (VALENCE_LOWQ_VA + aug), imposed, k444 / k666 / k12: 8 / 16 / 72 IBZ blocks (3 real), 23 functions each;
//!   - NaF rocksalt VALENCE_LOWQ_SR2, imposed, k222: 3 real blocks, 28 functions each.
//! N_xc was taken as qcMesh::BeckeMeshCost (what this policy sees before a mesh exists: 24160 / 52080 Li, 48320 / 104160 NaF, against
//! 22080 / 49746 and 41440 / 97640 built).  Least squares over the 20 audits: eta = 1.09, kappa = 156 B per raster point; measured /
//! estimate spans 0.788 (Li k12 ball x 2 round 2) to 1.481 (NaF Becke 60/35).  Extrapolating 9x in blocks (k444 -> k12) held the band.
//! Not calibrated: a polarized run, a PlaneWave Vxc fit (no Phi tables: the estimate is then high), a non-imposed Becke mesh.
struct AuditFootprintCalibration
{
    double eta      = 1.09;    //!< the multiple of the byte count a reference really holds
    double kappa    = 156.0;   //!< bytes per reference raster point that do not scale with the blocks (the level buffers)
    double bandLow  = 0.78;    //!< the smallest measured / estimate seen, 0.788 (Li q3 aug k12, density ball x 2, round 2), rounded down:
                               //!< 0.79 would leave that audit outside the band.  A reference below LOW x estimate was never measured.
    double bandHigh = 1.50;    //!< the largest, 1.481 (NaF k222, Becke 60/35), rounded up
    bool operator==(const AuditFootprintCalibration&) const = default;
};
inline constexpr AuditFootprintCalibration kAuditFootprintCalibration{};

//! One row of the measurement record: the sizes the policy saw and the peak the probe read.  \c kAuditFootprintRecord replays it.
struct AuditFootprintMeasurement
{
    const char* run;
    const char* reference;
    double      rasterPoints, meshPoints;
    int         realBlocks, complexBlocks, nFunctions;
    double      measuredMiB;
};
inline constexpr AuditFootprintMeasurement kAuditFootprintRecord[] = {
    {"Li q3 aug k444", "pilot x + 8 r1",      517824,  24160, 3,  5, 23,  162.7},
    {"Li q3 aug k444", "density ball x 2 r1", 288881,  24160, 3,  5, 23,  165.3},
    {"Li q3 aug k444", "pilot x + 8 r2",      975951,  24160, 3,  5, 23,  326.1},
    {"Li q3 aug k444", "density ball x 2 r2", 751597,  24160, 3,  5, 23,  310.9},
    {"Li q3 aug k444", "Becke 60/35",         288881,  52080, 3,  5, 23,  257.6},
    {"Li q3 aug k666", "pilot x + 8 r1",      517824,  24160, 3, 13, 23,  324.9},
    {"Li q3 aug k666", "density ball x 2 r1", 288881,  24160, 3, 13, 23,  273.7},
    {"Li q3 aug k666", "pilot x + 8 r2",      975951,  24160, 3, 13, 23,  550.6},
    {"Li q3 aug k666", "density ball x 2 r2", 751597,  24160, 3, 13, 23,  574.4},
    {"Li q3 aug k666", "Becke 60/35",         288881,  52080, 3, 13, 23,  496.4},
    {"NaF k222",       "pilot x + 8 r1",      369037,  48320, 3,  0, 28,   92.8},
    {"NaF k222",       "density ball x 2 r1", 178342,  48320, 3,  0, 28,   77.7},
    {"NaF k222",       "pilot x + 8 r2",      550224,  48320, 3,  0, 28,  130.3},
    {"NaF k222",       "density ball x 2 r2", 517760,  48320, 3,  0, 28,  135.0},
    {"NaF k222",       "Becke 60/35",         178342, 104160, 3,  0, 28,  153.6},
    {"Li q3 aug k12",  "pilot x + 8 r1",      517824,  24160, 3, 69, 23, 1363.8},
    {"Li q3 aug k12",  "density ball x 2 r1", 288881,  24160, 3, 69, 23, 1248.2},
    {"Li q3 aug k12",  "pilot x + 8 r2",      975951,  24160, 3, 69, 23, 1800.3},
    {"Li q3 aug k12",  "density ball x 2 r2", 751597,  24160, 3, 69, 23, 1295.4},
    {"Li q3 aug k12",  "Becke 60/35",         288881,  52080, 3, 69, 23, 2032.4},
};

//! The three pieces combined, in the ONE place they meet.
struct AuditFootprint
{
    std::string               reference;
    AuditReferenceSize        size;
    AuditBytes                bytes;
    AuditFootprintCalibration cal;
    double                    estimate = 0.0;   //!< eta x Known + kappa x P, bytes
    double Low () const {return cal.bandLow *estimate;}
    double High() const {return cal.bandHigh*estimate;}
};
AuditFootprint EstimateAuditFootprint(const AuditReferenceSize&, const AuditFootprintCalibration& = kAuditFootprintCalibration);

//! \brief WHERE the memory queries read: the proc filesystem and the cgroup v2 mount.  Production reads the defaults; a unit test points
//! them at a MOCKED tree it wrote (a scope's memory.high / memory.current / memory.stat, /proc/self/cgroup and /proc/self/status), since
//! the walk up the tree and the arithmetic over those files are the code under test (lane A 2026-11-29: both 0ed6e0df0 defects lived there).
struct MemorySources
{
    std::string proc   = "/proc";
    std::string cgroup = "/sys/fs/cgroup";
    bool operator==(const MemorySources&) const = default;
};

//! \brief The memory the run may still grow into RIGHT NOW (a LIVE figure), and WHERE it came from.
//! Under a cgroup v2 limit (scripts/memsafe's scope: MemoryHigh) it is the MINIMUM, over every cgroup up the tree with a limit, of
//! that cgroup's tighter of memory.high and memory.max minus its NON-RECLAIMABLE usage (a parent's usage counts the sibling scopes, so a
//! box-wide scope filled by another deck binds before this run's own per-deck scope does; OpenWork §3 row 488): memory.current less the reclaimable part memory.stat names (inactive_file + slab_reclaimable, the
//! cgroup's analogue of MemAvailable's page cache and SReclaimable).  memory.current alone counts the page cache the scope's own logs and
//! state files left behind, which the kernel drops before it throttles: read as used, it refused runs that fit (OpenWork §3, lane H's
//! panel 2026-11-26: "0.00 GB is available" in a 9G scope).  With no limit anywhere up the tree it is /proc/meminfo's MemAvailable.
//! It is still a SHARED figure: the scope's other processes (a ctest -j3 sweep's neighbours) are in it, so it only ever WARNS
//! (\c ResourceRoom: a refusal reads the deterministic room).
struct AvailableMemory
{
    double      bytes  = 0.0;
    std::string source;   //!< "cgroup memory.high - (memory.current - reclaimable) (<path>): ..." | "MemAvailable (/proc/meminfo)" | ...
};
AvailableMemory QueryAvailableMemory(const MemorySources& = {});
//! \brief A DETERMINISTIC memory budget: the TIGHTEST cgroup v2 limit anywhere up the tree (memory.high or memory.max, whichever is
//! smaller, at any level: a per-deck scope under a box-wide one, or a loose per-deck limit under a memsafe / container cap), or with no limit anywhere up the
//! tree /proc/meminfo's MemTotal -- never what happens to be free right now.  CLIENT: a policy whose CHOICE changes the numbers (the δ
//! fit's orbital tables), which must give the same answer for the same input on the same machine (controller 2026-11-19: a live-headroom
//! choice moved a GPW anchor by 2.8e-7 Ha between two sweeps).  A refusal on resources reads it too, less the run's own memory (\c ResourceRoom).
struct MemoryBudget
{
    double      bytes  = 0.0;
    std::string source;   //!< "cgroup memory.high (<path>)" | "cgroup memory.max (<path>)" | "MemTotal (/proc/meminfo)"
};
MemoryBudget QueryMemoryBudget(const MemorySources& = {});
//! \brief THE SWAP a run may grow into beyond RAM (user ruling 2026-12-12: "We added swap to the vm image a while ago, for precisely this
//! reason").  DETERMINISTIC, as the fixed room is: /proc/meminfo's SwapTotal, capped by the tightest cgroup memory.swap.max up the tree
//! (never what happens to be free: the same input on the same machine gets the same refusal).  Swap is a SAFETY NET, NOT A PLAN (user,
//! 2026-12-12: "Running slowely with constant thrashing, is very inefficient for a vm that is charged by the hour"): a refusal reads RAM +
//! swap (\c ResourceRoom::Ceiling), and anything expected to use the swap WARNS AND RUNS saying how much (\c ExpectSwap).
struct SwapAllowance
{
    double      bytes  = 0.0;
    std::string source;   //!< "SwapTotal (/proc/meminfo)" | "... capped by cgroup memory.swap.max (<path>)" | "no swap"
};
SwapAllowance QuerySwapAllowance(const MemorySources& = {});
//! SwapTotal from /proc/meminfo text, in bytes; nothing if the line is absent.
std::optional<double> ParseSwapTotal(const std::string& meminfo);
//! MemTotal from /proc/meminfo text, in bytes; nothing if the line is absent.
std::optional<double> ParseMemTotal(const std::string& meminfo);
//! A cgroup v2 limit file's value: bytes, or nothing for "max" (no limit).  Throws on text that is neither.
std::optional<double> ParseCgroupLimit(const std::string& text);
//! MemAvailable from /proc/meminfo text, in bytes; nothing if the line is absent.
std::optional<double> ParseMemAvailable(const std::string& meminfo);
//! The reclaimable part of a cgroup's memory.current, from its memory.stat text: inactive_file + slab_reclaimable, in bytes (memory.stat
//! counts bytes); nothing if neither key is present.  active_file stays counted as used: the kernel reclaims it only after the inactive
//! list, as MemAvailable counts only part of the page cache.
std::optional<double> ParseCgroupReclaimable(const std::string& memoryStat);
//! This process's resident NON-FILE memory from /proc/self/status text: RssAnon + RssShmem, in bytes; nothing if neither line is present.
//! Its file-backed pages (RssFile: the mapped libraries, the read state files) are page cache, reclaimable as above.
std::optional<double> ParseOwnResidentNonFile(const std::string& procStatus);

//! \brief THE TWO FIGURES A RESOURCE POLICY JUDGES AGAINST (user ruling 2026-11-27, option B "Fixed limit"; OpenWork §3 "REFUSED ON
//! RESOURCES reads page cache as used memory").
//!   - REFUSE against the FIXED room: the deterministic limit (\c QueryMemoryBudget: the tightest cgroup limit up the tree, else MemTotal) less this
//!     process's own resident non-file memory.  The same input on the same machine gets the same refusal, whatever the scope's neighbours
//!     and its page cache hold at that moment; a sweep can no longer refuse a run its previous sweep ran (lane H's panel refused NaF k222
//!     relax at 0.40 GB, Si k333 relax and TiO2 k222 that ran the panel before; the next panel refused MnO k222 instead).  A squeeze by
//!     the neighbours is scripts/memsafe's to handle: it swaps and throttles the scope rather than killing it.
//!   - WARN on the LIVE figure (\c QueryAvailableMemory, cache-fixed): the run is built, and may swap or be throttled.
struct ResourceRoom
{
    MemoryBudget    limit;              //!< the deterministic limit and its source
    double          ownBytes = 0.0;     //!< this process's resident non-file memory when the room was read
    std::string     ownSource;          //!< "RssAnon + RssShmem (/proc/self/status)", or why it is 0
    AvailableMemory live;               //!< the live, cache-fixed figure: warn only
    SwapAllowance   swap;               //!< the swap beyond RAM (deterministic): the refusal's ceiling counts it, a use of it warns
    double Fixed() const {return limit.bytes>ownBytes ? limit.bytes-ownBytes : 0.0;}   //!< the RAM room
    //! \brief What a REFUSAL reads: the RAM room plus the swap (user ruling 2026-12-12; controller list, lane-s-memory-policy-inventory.md).
    //! REFUSE ON RESOURCES only when a thing cannot finish on this machine at all; between RAM and RAM + swap it WARNS AND RUNS.
    double Ceiling() const {return Fixed()+swap.bytes;}
    //! The tighter of the two: what a warning reads (the live figure is the smaller unless the scope's neighbours are idle).
    double Warn() const {return live.bytes<Fixed() ? live.bytes : Fixed();}
};
ResourceRoom QueryResourceRoom(const MemorySources& = {});
//! One line naming both figures and their sources, for a policy row's reason and a refusal's summary.
std::string DescribeRoom(const ResourceRoom&);

//! \brief What a footprint of \a estimateBytes is expected to SWAP in \a room: the estimate beyond the RAM room (0 when it fits in RAM or there
//! is no swap), its share of the run's working set (this run's own + the estimate), and the plain line every WARN AND RUN row on swap carries
//! (user 2026-12-12: swap is a safety net; a metered VM pays for the thrashing by the hour).  The SLOWDOWN is not predicted: no calibration
//! of swap-bound wall time exists yet (a box run that swaps would give one), and the line says so rather than guess.
struct SwapExpectation
{
    double      bytes = 0.0;   //!< expected swap
    double      share = 0.0;   //!< bytes / (own + estimate)
    std::string line;          //!< "this run is expected to swap ...; on a metered box, size up or cut the peak"
    bool Swaps() const {return bytes>0.0;}
};
SwapExpectation ExpectSwap(double estimateBytes, const ResourceRoom& room);

//! The outcomes on resources: it fits; it MAY not fit in RAM (only the band's high end is over: warn and run); it is EXPECTED TO SWAP (its
//! estimate is over the RAM room and the machine has swap: warn and run, naming the swap); it CANNOT (even the low end is over RAM + swap).
//! REFUSE when the band's low end exceeds the CEILING (RAM room + swap, user ruling 2026-12-12; until then the RAM room alone); SWAPS when
//! the estimate exceeds the RAM room with swap there to take it; WARN when the high end exceeds the tighter of the two RAM figures.
enum class FootprintVerdict { Fits, Warn, Swaps, Refuse };
FootprintVerdict Judge(const AuditFootprint&, const ResourceRoom&);

//! The numbers a policy row and a refusal carry: the reference's sizes, the byte count, the calibration, the band, the estimate, and the
//! room with both its figures and their sources.
report::json Describe(const AuditFootprint&, const ResourceRoom&);

//! \brief A REFUSAL ON RESOURCES: an audit reference that cannot fit.  Carried as a value (an Outcome's failure half): the run, or the
//! work it had done, is still there; the caller is told what would not fit, why, and how to run without it (\c escape).
struct ResourceRefusal
{
    AuditFootprint  footprint;
    ResourceRoom    room;
    std::string     when;     //!< "before the first SCF", "pilot round N", "Becke climb, pilot round N", "postSCF gridAudit", ...
    std::string     escape;   //!< what to state to run without this reference
    std::string     subject;  //!< what the summary calls it; empty: "audit reference '<name>'" (the run's own rasters are not an audit's)
    std::string Summary() const;   //!< one line: the reference, its band, the room (both figures, their sources), the escape
};

} // namespace qchem
