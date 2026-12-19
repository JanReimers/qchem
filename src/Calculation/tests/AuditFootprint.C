// File: Calculation/tests/AuditFootprint.C  The audit RSS policy (OpenWork (e), ruled 2026-11-07): the byte count, the calibration that
// must hold its own measurement record, the three verdicts, the memory query, and the two doors a refusal comes out of (the pilot's
// preflight, before any SCF; a postSCF audit).
#include <gtest/gtest.h>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <unistd.h>    // getpid: a per-PROCESS mock tree (ctest runs each case as its own process, in parallel)
#include <chrono>
#include <functional>
#include <string>
#include <vector>
import qchem.AuditFootprint;
import qchem.SolidCalculation;
import qchem.Materials;
import qchem.Lattice_3D;
import qchem.UnitCell;
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.SCFParams;
import qchem.Mesh;
import qchem.Reporting;
import qchem.Policy;                            // policy::Rows: a run's policy rows, wherever they fired
import qchem.Types;

using namespace qchem;

TEST(AuditFootprint, TheByteCountIsTheTablesAndFieldsPerBlock)
{
    AuditReferenceSize s;
    s.rasterPoints=1000.0; s.meshPoints=200.0;
    s.blocks={{10,true},{12,false}};   // 8 B and 16 B an element
    const AuditBytes b=CountAuditBytes(s);
    EXPECT_DOUBLE_EQ(b.phiTables,    200.0*(10*8.0+12*16.0));
    EXPECT_DOUBLE_EQ(b.rasterFields, 1000.0*(8.0+16.0));
    s.spinChannels=2;
    EXPECT_DOUBLE_EQ(CountAuditBytes(s).rasterFields, 2.0*b.rasterFields) << "one raster field per block AND spin channel";
    EXPECT_DOUBLE_EQ(CountAuditBytes(s).phiTables, b.phiTables) << "the Phi tables are the basis's, not a spin channel's";
    s.tablesPerFunction=4;   // a GGA: Phi and its three gradient tables (LiCoO2 PBE's L77 rung was admitted at a quarter of its tables)
    EXPECT_DOUBLE_EQ(CountAuditBytes(s).phiTables, 4.0*b.phiTables);
    EXPECT_DOUBLE_EQ(CountAuditBytes(s).rasterFields, 2.0*b.rasterFields) << "the raster fields are not tables";
}

TEST(AuditFootprint, TheEstimateCombinesTheCountAndTheCalibrationInOnePlace)
{
    AuditReferenceSize s; s.rasterPoints=5.0e5; s.meshPoints=2.0e4; s.blocks={{23,true},{23,false}};
    const AuditFootprintCalibration cal{.eta=2.0, .kappa=100.0, .bandLow=0.5, .bandHigh=3.0};
    const AuditFootprint f=EstimateAuditFootprint(s, cal);
    EXPECT_DOUBLE_EQ(f.estimate, 2.0*CountAuditBytes(s).Known()+100.0*5.0e5);
    EXPECT_DOUBLE_EQ(f.Low(),  0.5*f.estimate);
    EXPECT_DOUBLE_EQ(f.High(), 3.0*f.estimate);
}

//! The calibration's own record (20 audits on 4 real runs) must sit inside its band: a refit that moves eta or kappa and leaves a measured
//! audit outside [bandLow, bandHigh] has made "refuse at the low end" unsafe, and fails here.
TEST(AuditFootprint, TheCalibrationHoldsItsOwnMeasurementRecord)
{
    const AuditFootprintCalibration& cal=kAuditFootprintCalibration;
    double lo=1e300, hi=0.0;
    for (const AuditFootprintMeasurement& m : kAuditFootprintRecord)
    {
        AuditReferenceSize s; s.rasterPoints=m.rasterPoints; s.meshPoints=m.meshPoints;
        for (int i=0;i<m.realBlocks;   ++i) s.blocks.push_back({size_t(m.nFunctions), true});
        for (int i=0;i<m.complexBlocks;++i) s.blocks.push_back({size_t(m.nFunctions), false});
        const double ratio=m.measuredMiB*1048576.0/EstimateAuditFootprint(s).estimate;
        EXPECT_GE(ratio, cal.bandLow)  << m.run << ", " << m.reference;
        EXPECT_LE(ratio, cal.bandHigh) << m.run << ", " << m.reference;
        lo=std::min(lo, ratio); hi=std::max(hi, ratio);
    }
    EXPECT_GT(lo, cal.bandLow-0.02)  << "the low band is the record's smallest ratio, rounded down -- not a wide margin";
    EXPECT_LT(hi, cal.bandHigh+0.02) << "the high band is the record's largest ratio, rounded up";
}

namespace
{
//! A room with a stated limit, own memory and live figure (bytes).
ResourceRoom Room(double limit, double own, double live)
{
    ResourceRoom r;
    r.limit={limit, "stated limit"};
    r.ownBytes=own; r.ownSource="stated own";
    r.live={live, "stated live"};
    return r;
}
}

TEST(AuditFootprint, TheThreeVerdicts)
{
    AuditFootprint f; f.estimate=100.0; f.cal={.eta=1.0, .kappa=0.0, .bandLow=0.8, .bandHigh=1.5};
    EXPECT_EQ(Judge(f, Room(200.0, 0.0, 200.0)), FootprintVerdict::Fits);
    EXPECT_EQ(Judge(f, Room(150.0, 0.0, 150.0)), FootprintVerdict::Fits)   << "the high end exactly fits";
    EXPECT_EQ(Judge(f, Room(120.0, 0.0, 120.0)), FootprintVerdict::Warn)   << "only the high end is over: it may not fit";
    EXPECT_EQ(Judge(f, Room( 80.0, 0.0,  80.0)), FootprintVerdict::Warn)   << "the low end exactly fits";
    EXPECT_EQ(Judge(f, Room( 79.0, 0.0,  79.0)), FootprintVerdict::Refuse) << "even the low end is over: it cannot fit";
}

// USER RULING 2026-11-27 (option B, "Fixed limit"): the refusal reads the deterministic limit less the run's own memory, never what the
// scope's neighbours and its page cache hold; the live figure only warns.  Lane H's panel (2026-11-26) refused NaF k222 relax, 0.40 GB,
// at "0.00 GB available" in a 9G scope.
TEST(AuditFootprint, TheRefusalReadsTheFixedRoomAndTheLiveFigureOnlyWarns)
{
    AuditFootprint f; f.estimate=100.0; f.cal={.eta=1.0, .kappa=0.0, .bandLow=0.8, .bandHigh=1.5};
    EXPECT_EQ(Judge(f, Room(200.0, 0.0, 0.0)), FootprintVerdict::Warn)    << "a full scope beside the run warns, it never refuses";
    EXPECT_EQ(Judge(f, Room(200.0, 0.0, 0.0)), Judge(f, Room(200.0, 0.0, 50.0))) << "the verdict does not move with the neighbours";
    EXPECT_EQ(Judge(f, Room(200.0, 121.0, 200.0)), FootprintVerdict::Refuse) << "the run's OWN memory counts: 79 left, the low end 80";
    EXPECT_EQ(Judge(f, Room(200.0, 40.0, 200.0)), FootprintVerdict::Fits)  << "160 left in the fixed room (the high end 150), the live figure clear";
    EXPECT_EQ(Judge(f, Room(200.0, 60.0, 200.0)), FootprintVerdict::Warn)  << "140 left: the high end 150 is over the fixed room";
    EXPECT_DOUBLE_EQ(Room(10.0, 20.0, 5.0).Fixed(), 0.0) << "the room is never negative";
    // Lane S, 2026-11-27: GPW_MnO.Γ_Shub_Pol_Smear_eqSAD_Long under `memsafe -H 3G` alone in its scope, peak RSS 1.40 GB, was
    // refused its pilot's round-1 reference (0.66-1.27 GB) at "0.00 GB is available": the scope's page cache.  3 - 1.4 = 1.6 GB holds it.
    const double GB=1.0e9;
    AuditFootprint mno; mno.estimate=1.0*GB; mno.cal={.eta=1.0, .kappa=0.0, .bandLow=0.66, .bandHigh=1.27};
    EXPECT_EQ(Judge(mno, Room(3.0*GB, 1.40*GB, 0.0)), FootprintVerdict::Warn) << "a cap just above the run's own RSS does not refuse a run that fits";
    EXPECT_EQ(Judge(mno, Room(3.0*GB, 1.40*GB, 2.0*GB)), FootprintVerdict::Fits);
    const std::string d=DescribeRoom(Room(9e9, 1e9, 2e9));
    for (const char* s : {"fixed room 8.00 GB", "stated limit 9.00 GB", "own 1.00 GB", "live 2.00 GB", "stated live"})
        EXPECT_NE(d.find(s), std::string::npos) << s << " in: " << d;
}

TEST(AuditFootprint, TheMemoryFiguresParse)
{
    EXPECT_FALSE(ParseCgroupLimit("max\n"));
    EXPECT_DOUBLE_EQ(*ParseCgroupLimit("9663676416\n"), 9663676416.0);
    EXPECT_THROW((void)ParseCgroupLimit("lots\n"), std::runtime_error);
    EXPECT_THROW((void)ParseCgroupLimit(""), std::runtime_error);
    const std::string meminfo="MemTotal:       14000000 kB\nMemFree:          100000 kB\nMemAvailable:    6000000 kB\n";
    EXPECT_DOUBLE_EQ(*ParseMemAvailable(meminfo), 6000000.0*1024.0);
    EXPECT_FALSE(ParseMemAvailable("MemTotal: 1 kB\n"));
    // memory.stat counts bytes; only inactive_file and slab_reclaimable are reclaimable here (active_file stays used)
    const std::string stat="anon 1359953920\nfile 1466699776\nactive_file 241168384\ninactive_file 1224663040\nslab_reclaimable 101873400\n"
                           "slab_unreclaimable 5000000\n";
    EXPECT_DOUBLE_EQ(*ParseCgroupReclaimable(stat), 1224663040.0+101873400.0);
    EXPECT_FALSE(ParseCgroupReclaimable("anon 1\nfile 2\n"));
    const std::string status="Name:\tITMain\nVmRSS:\t  3000 kB\nRssAnon:\t  2000 kB\nRssFile:\t   900 kB\nRssShmem:\t   100 kB\n";
    EXPECT_DOUBLE_EQ(*ParseOwnResidentNonFile(status), 2100.0*1024.0) << "RssAnon + RssShmem; RssFile is page cache";
    EXPECT_FALSE(ParseOwnResidentNonFile("Name:\tx\n"));
}

TEST(AuditFootprint, TheMemoryAvailableNamesItsSource)
{
    const AvailableMemory a=QueryAvailableMemory();
    EXPECT_GE(a.bytes, 0.0);
    EXPECT_TRUE(a.source.rfind("cgroup memory.", 0)==0 || a.source=="MemAvailable (/proc/meminfo)") << a.source;
    const ResourceRoom r=QueryResourceRoom();
    EXPECT_GT(r.ownBytes, 0.0) << r.ownSource;
    EXPECT_GT(r.limit.bytes, r.ownBytes) << r.limit.source;
    EXPECT_GT(r.Fixed(), 0.0);
}

namespace
{
//! A MOCKED proc + cgroup v2 tree under a per-process temp dir: /proc/self/cgroup names \a scope, /proc/self/status holds \a ownKB of
//! RssAnon, and each entry of \a files is written under the cgroup mount (path relative to it, text).  Removed with the object.
struct MockTree
{
    std::filesystem::path root;
    MemorySources src;
    MockTree(const std::string& scope, double ownKB, const std::vector<std::pair<std::string,std::string>>& files)
        : root(std::filesystem::temp_directory_path()/("qchem_memmock_"+std::to_string(getpid())))
    {
        std::filesystem::remove_all(root);
        src.proc=(root/"proc").string(); src.cgroup=(root/"cg").string();
        Put("proc/self/cgroup", "0::"+scope+"\n");
        Put("proc/self/status", "Name:\tUTCalculation\nRssAnon:\t"+std::to_string(long(ownKB))+" kB\nRssFile:\t  500000 kB\nRssShmem:\t       0 kB\n");
        Put("proc/meminfo", "MemTotal:       14000000 kB\nMemAvailable:    6000000 kB\n");
        for (const auto& [f, text] : files) Put("cg"+f, text);
    }
    ~MockTree() {std::filesystem::remove_all(root);}
    void Put(const std::string& rel, const std::string& text)
    {
        const std::filesystem::path p=root/rel;
        std::filesystem::create_directories(p.parent_path());
        std::ofstream(p) << text;
    }
};
}

// THE TWO RESOURCE-CHECK DEFECTS OF 0ed6e0df0, through the WALK and the ARITHMETIC over a mocked scope (the parsers alone were tested;
// the files' combination was not, and both defects lived there).  Lane H's panel, 2026-11-26: a 9G memsafe scope whose memory.current
// was mostly the page cache of its own logs read "0.00 GB is available" and REFUSED NaF k222 relax, a 0.40 GB reference.
//   defect 1: memory.current counted the page cache as used (the live figure read 0.1 GB here, not 7.2);
//   defect 2: the refusal read that LIVE figure, not the fixed limit less the run's own memory.
TEST(AuditFootprint, AMockedScopeFullOfPageCacheReadsItsLimitLessItsOwnMemory)
{
    const std::string scope="/user.slice/memsafe-1.scope";
    const MockTree t(scope, 1000000.0, {   // RssAnon 1 000 000 kB = 1.024e9 bytes (a whole kB count, as the kernel writes it)
        {"/user.slice/memory.max",              "max\n"},
        {scope+"/memory.high",                  "9000000000\n"},
        {scope+"/memory.current",               "8900000000\n"},
        {scope+"/memory.stat",                  "anon 1700000000\nfile 7200000000\nactive_file 100000000\ninactive_file 7000000000\n"
                                                "slab_reclaimable 100000000\nslab_unreclaimable 5000000\n"}});
    const AvailableMemory live=QueryAvailableMemory(t.src);
    EXPECT_DOUBLE_EQ(live.bytes, 9.0e9-(8.9e9-7.1e9)) << "defect 1: the page cache is reclaimable, not used -- " << live.source;
    EXPECT_NE(live.source.find("memory.high"), std::string::npos) << live.source;
    EXPECT_NE(live.source.find(scope), std::string::npos)         << "the nearest limit is the scope's own: " << live.source;
    const MemoryBudget limit=QueryMemoryBudget(t.src);
    EXPECT_DOUBLE_EQ(limit.bytes, 9.0e9) << limit.source;
    const ResourceRoom room=QueryResourceRoom(t.src);
    EXPECT_DOUBLE_EQ(room.ownBytes, 1.024e9) << "RssAnon + RssShmem: RssFile is page cache -- " << room.ownSource;
    EXPECT_DOUBLE_EQ(room.Fixed(), 9.0e9-1.024e9) << "defect 2: the refusal's room is the limit less the run's own memory";
    const double GB=1.0e9;
    AuditFootprint naf; naf.estimate=0.40*GB; naf.cal={.eta=1.0, .kappa=0.0, .bandLow=0.8, .bandHigh=1.5};
    EXPECT_EQ(Judge(naf, room), FootprintVerdict::Fits) << "lane H's NaF k222 relax reference fits this scope";
}

// The same scope with its neighbours' memory in it (no page cache to reclaim): the live figure falls to 0.1 GB, and that WARNS; it never
// refuses a reference the fixed room holds.  And the walk: a scope with no limit of its own reads its parent's; no memory.stat counts the
// whole of memory.current, and the source says so.
TEST(AuditFootprint, AMockedScopeFullOfNeighboursWarnsAndTheWalkFindsTheParentsLimit)
{
    const std::string scope="/user.slice/memsafe-2.scope";
    {
        const MockTree t(scope, 1.0e9/1024.0, {
            {scope+"/memory.high",    "9000000000\n"},
            {scope+"/memory.current", "8900000000\n"},
            {scope+"/memory.stat",    "anon 8900000000\nfile 0\ninactive_file 0\nslab_reclaimable 0\n"}});
        const ResourceRoom room=QueryResourceRoom(t.src);
        EXPECT_NEAR(room.live.bytes, 0.1e9, 1.0) << room.live.source;
        AuditFootprint f; f.estimate=0.40e9; f.cal={.eta=1.0, .kappa=0.0, .bandLow=0.8, .bandHigh=1.5};
        EXPECT_EQ(Judge(f, room), FootprintVerdict::Warn) << "a scope full of neighbours warns; the fixed room (8 GB) holds it";
    }
    {
        const MockTree t(scope, 1.0e9/1024.0, {
            {"/user.slice/memory.max",  "12000000000\n"},
            {"/user.slice/memory.current", "3000000000\n"},
            {scope+"/memory.current",   "1000000000\n"}});
        const AvailableMemory live=QueryAvailableMemory(t.src);
        EXPECT_DOUBLE_EQ(live.bytes, 12.0e9-3.0e9) << "the parent's limit against the PARENT's usage -- " << live.source;
        EXPECT_NE(live.source.find("no memory.stat"), std::string::npos) << live.source;
        EXPECT_DOUBLE_EQ(QueryMemoryBudget(t.src).bytes, 12.0e9);
    }
    {
        const MockTree t(scope, 1.0e9/1024.0, {});
        EXPECT_EQ(QueryAvailableMemory(t.src).source, "MemAvailable (/proc/meminfo)") << "no limit anywhere up the tree";
        EXPECT_DOUBLE_EQ(QueryMemoryBudget(t.src).bytes, 14000000.0*1024.0);
    }
}

// RUNS THAT SHARE A BOX (OpenWork §3 row 488, lane H's voltage box 20261216-222306: two decks in one 29.6 GB scope each judged against the
// whole scope).  Once runq gives each deck its own scope, every policy must judge against the TIGHTEST cgroup up the tree, not the nearest:
//   (a) two decks under deck-j 2: each in its own 14.8 GB scope under the shared 29.6 GB one, each sees its share;
//   (b) a sibling deck filling the shared parent: this deck's own scope has room, the parent's is the live bound (a warning, never a refusal:
//       the fixed room stays deterministic);
//   (c) a loose per-deck limit under a tighter cap above it (memsafe, a container): the cap binds the fixed room;
//   (d) memory.max below memory.high in one cgroup: max binds;
//   (e) the swap: a per-deck memory.swap.max under a looser parent's caps the ceiling, and the ceiling still counts it (memory-policies-count-swap).
TEST(AuditFootprint, RunsSharingABoxJudgeAgainstTheTightestCgroupUpTheTree)
{
    const std::string box="/runq.slice/box.scope", deck=box+"/deck-1";
    const std::string idle="anon 0\nfile 0\ninactive_file 0\nslab_reclaimable 0\n";
    {   // (a)
        const MockTree t(deck, 1.0e9/1024.0, {
            {box+"/memory.high", "29600000000\n"}, {box+"/memory.current", "2000000000\n"}, {box+"/memory.stat", idle},
            {deck+"/memory.high", "14800000000\n"}, {deck+"/memory.current", "1000000000\n"}, {deck+"/memory.stat", idle}});
        const ResourceRoom room=QueryResourceRoom(t.src);
        EXPECT_DOUBLE_EQ(room.limit.bytes, 14.8e9) << room.limit.source;
        EXPECT_NE(room.limit.source.find(deck), std::string::npos) << "the row names the binding cgroup: " << room.limit.source;
        EXPECT_DOUBLE_EQ(room.live.bytes, 14.8e9-1.0e9) << room.live.source;
    }
    {   // (b)
        const MockTree t(deck, 1.0e9/1024.0, {
            {box+"/memory.high", "29600000000\n"}, {box+"/memory.current", "20000000000\n"}, {box+"/memory.stat", idle},
            {deck+"/memory.high", "14800000000\n"}, {deck+"/memory.current", "1000000000\n"}, {deck+"/memory.stat", idle}});
        const ResourceRoom room=QueryResourceRoom(t.src);
        EXPECT_DOUBLE_EQ(room.live.bytes, 29.6e9-20.0e9) << "the sibling-filled parent binds the live figure: " << room.live.source;
        EXPECT_NE(room.live.source.find("("+box+")"), std::string::npos) << room.live.source;
        EXPECT_DOUBLE_EQ(room.limit.bytes, 14.8e9) << "the fixed room stays the deck's own limit (deterministic): " << room.limit.source;
        AuditFootprint f; f.estimate=12.0e9; f.cal={.eta=1.0, .kappa=0.0, .bandLow=0.8, .bandHigh=1.5};
        EXPECT_EQ(Judge(f, room), FootprintVerdict::Warn) << "a full parent warns; it never refuses what the fixed room holds -- " << DescribeRoom(room);
    }
    {   // (c) and (d)
        const MockTree t(deck, 1.0e9/1024.0, {
            {"/runq.slice/memory.max", "10000000000\n"},
            {box+"/memory.high", "max\n"},
            {deck+"/memory.high", "14800000000\n"}, {deck+"/memory.max", "12000000000\n"},
            {deck+"/memory.current", "1000000000\n"}, {deck+"/memory.stat", idle}});
        const MemoryBudget b=QueryMemoryBudget(t.src);
        EXPECT_DOUBLE_EQ(b.bytes, 10.0e9) << "a tighter cap above a loose per-deck limit binds: " << b.source;
        EXPECT_NE(b.source.find("(/runq.slice)"), std::string::npos) << b.source;
    }
    {   // (d) alone
        const MockTree t(deck, 1.0e9/1024.0, {{deck+"/memory.high", "14800000000\n"}, {deck+"/memory.max", "12000000000\n"}});
        const MemoryBudget b=QueryMemoryBudget(t.src);
        EXPECT_DOUBLE_EQ(b.bytes, 12.0e9) << b.source;
        EXPECT_NE(b.source.find("memory.max"), std::string::npos) << b.source;
    }
    {   // (e)
        MockTree t(deck, 1.0e9/1024.0, {
            {box+"/memory.high", "29600000000\n"}, {box+"/memory.swap.max", "16000000000\n"},
            {deck+"/memory.high", "8000000000\n"}, {deck+"/memory.swap.max", "4000000000\n"},
            {deck+"/memory.current", "1000000000\n"}, {deck+"/memory.stat", idle}});
        t.Put("proc/meminfo", "MemTotal:       14000000 kB\nMemAvailable:    6000000 kB\nSwapTotal:      32000000 kB\n");
        const ResourceRoom room=QueryResourceRoom(t.src);
        EXPECT_DOUBLE_EQ(room.swap.bytes, 4.0e9) << "the tightest memory.swap.max binds: " << room.swap.source;
        EXPECT_NE(room.swap.source.find("("+deck+")"), std::string::npos) << room.swap.source;
        EXPECT_NEAR(room.Ceiling(), 8.0e9-1.0e9+4.0e9, 1.0e3);   // own = RssAnon, written as a whole kB count
        AuditFootprint f; f.estimate=9.0e9; f.cal={.eta=1.0, .kappa=0.0, .bandLow=0.8, .bandHigh=1.5};
        EXPECT_EQ(Judge(f, room), FootprintVerdict::Swaps) << "between the RAM line and RAM + swap it warns and runs -- " << DescribeRoom(room);
        f.estimate=14.0e9;
        EXPECT_EQ(Judge(f, room), FootprintVerdict::Refuse) << "past RAM + swap it cannot finish -- " << DescribeRoom(room);
    }
}

namespace
{
SCFParams Tight()
{
    SCFParams p;
    p.NMaxIter=100; p.MinΔρPerElectron=1e-8; p.MinΔE=std::nullopt; p.MinΔFD=std::nullopt; p.MinVirial=std::nullopt; p.MinFD=std::nullopt;
    return p;
}
//! Si Γ: a run whose pilot would run (accuracy > 0) or not (accuracy 0, the ball's own rasters stated), on \a basis, with the room read
//! from \a room (a MOCKED tree: the doors are gated by a stated limit, not by the machine's memory).
std::shared_ptr<const SolidSetup> SiGamma(bool pilot, const SCFParams& scf, const MemorySources& room,
                                          BasisSet::Gaussian::BasisSetData basis=BasisSet::Gaussian::BasisSetData::SIPP_SR, double densityEcut=20.0)
{
    const auto mat=Materials::Get("Si_diamond");
    RunOptions o; o.Nelec=8; o.solid.densityEcut=densityEcut; o.label="auditMemory"; o.scf=scf;
    if (!pilot) { o.accuracy.eps=0.0; SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform; }
    o.solid.memorySources=room;
    return SolidSetup::Resolve(Lattice_3D(*mat.cell, ivec3_t(1,1,1)), GaussianBasisRecipe{.data=basis}, o);
}
const report::json* FiledRun(const std::string& prefix)
{
    const auto& G=report::GlobalReport();
    const report::json* last=nullptr;
    for (auto it=G.begin(); it!=G.end(); ++it) if (it.key().rfind(prefix,0)==0) last=&it.value();
    return last;
}
const std::string kScope="/user.slice/memsafe-door.scope";
constexpr double kOwnKB=100000.0;   // the mocked run's own resident memory: 1.024e8 bytes
//! A mocked scope whose FIXED room (its memory.high less the run's own) is \a room bytes, nothing else in it (the live figure equals it).
MockTree ScopeWithRoom(double room)
{
    const double limit=room+kOwnKB*1024.0;
    return MockTree(kScope, kOwnKB, {{kScope+"/memory.high", std::to_string((long long)limit)+"\n"},
                                     {kScope+"/memory.current", "0\n"},
                                     {kScope+"/memory.stat", "anon 0\nfile 0\ninactive_file 0\nslab_reclaimable 0\n"}});
}
//! The estimate of the RunRastersAndTablesMemory refusal a run gets in a room of \a room bytes (the row's estimateBytes), and whether its blocks were known.
std::pair<double,bool> RefusedRunEstimate(bool pilot, double room, const std::string& label)
{
    {
        const MockTree t=ScopeWithRoom(room);
        report::Run run(label);
        const auto P=SolidCalculation::Prepare(SiGamma(pilot, Tight(), t.src));
        EXPECT_FALSE(P) << label << ": the run's own rasters are refused";
    }
    const auto* run=FiledRun(label+"@");
    if (!run) { ADD_FAILURE() << "no filed run"; return {0.0, false}; }
    const auto rows=policy::Rows(*run, "RunRastersAndTablesMemory");
    if (rows.size()!=1u) { ADD_FAILURE() << label << ": " << rows.size() << " RunRastersAndTablesMemory rows"; return {0.0, false}; }
    return {rows.front()["detail"]["estimateBytes"].get<double>(), rows.front()["detail"]["blocksKnown"].get<bool>()};
}
//! THE RUN'S OWN ESTIMATE, in full.  A 1-byte room refuses it before its ladder, on the LOWER bound (no blocks yet); a room just over
//! that bound's low end lets the ladder be built and refuses before the Hamiltonian, on the full estimate.
double RunEstimate(bool pilot, const std::string& label)
{
    const auto [lower, lowerBlocks]=RefusedRunEstimate(pilot, 1.0, label+" lower");
    EXPECT_FALSE(lowerBlocks) << "refused before the ladder: no blocks";
    const auto [full, fullBlocks]=RefusedRunEstimate(pilot, 1.001*kAuditFootprintCalibration.bandLow*lower, label+" full");
    EXPECT_TRUE(fullBlocks) << "refused before the Hamiltonian: the run's blocks are counted";
    EXPECT_GT(full, lower) << "the blocks' terms are >= 0: the full estimate is above the lower bound";
    return full;
}
//! The room the door tests run in: the run's own rasters FIT (the band's low end, just), and anything bigger than 1.05x the run -- every
//! audit reference, since each has finer rasters or a bigger XC mesh on the same blocks -- does not.
double RoomBetweenRunAndReferences(double runEstimate) {return 1.05*kAuditFootprintCalibration.bandLow*runEstimate;}
} // namespace

//! A pilot that cannot fit is refused AT PREPARE (controller ruling 2026-12-02, option A): its two references are sized from the ladder
//! and the blocks before the Hamiltonian is built, so it is a BuildRefusal like the run's own rasters -- no Hamiltonian, no SCF.  The
//! reason carries the numbers and the escape, and the run report holds a `resource` policy row with the byte count, the calibration, the
//! band and the room (both figures, their sources).
TEST(AuditFootprint, APilotThatCannotFitIsRefusedAtPrepare)
{
    const double room=RoomBetweenRunAndReferences(RunEstimate(/*pilot*/true, "audit memory preflight sizing"));
    ASSERT_GT(room, 0.0);
    {
        const MockTree t=ScopeWithRoom(room);
        report::Run run("audit memory preflight");
        const auto P=SolidCalculation::Prepare(SiGamma(/*pilot*/true, Tight(), t.src));
        ASSERT_FALSE(P) << "the pilot's first reference does not fit: refused before the Hamiltonian";
        EXPECT_EQ(P.Error().policy, "AuditReferenceMemory");
        EXPECT_NE(P.Error().reason.find("REFUSED ON RESOURCES"), std::string::npos) << P.Error().reason;
        EXPECT_NE(P.Error().reason.find("before the first SCF"), std::string::npos) << P.Error().reason;
        EXPECT_NE(P.Error().reason.find("accuracy 0"), std::string::npos) << "the refusal names the escape: " << P.Error().reason;
    }
    const auto* run=FiledRun("audit memory preflight@");
    ASSERT_NE(run, nullptr);
    EXPECT_TRUE(policy::Rows(*run, "RunRastersAndTablesMemory").empty() || policy::Rows(*run, "RunRastersAndTablesMemory").front()["verdict"]=="warn")
        << "the run's own rasters were admitted";
    const auto rows=policy::Rows(*run, "AuditReferenceMemory");
    ASSERT_EQ(rows.size(), 1u) << "the first reference refused; the second is never judged";
    const auto& r=rows.front();
    EXPECT_EQ(r["verdict"], "resource");
    EXPECT_GT(r["detail"]["lowBytes"].get<double>(), r["detail"]["fixedRoomBytes"].get<double>()) << "refused on the fixed room";
    for (const char* k : {"byteCount", "calibration", "band", "estimateBytes", "fixedRoomBytes", "limitSource", "ownBytes", "ownSource", "liveBytes",
                         "liveSource"})
        EXPECT_TRUE(r["detail"].contains(k)) << k << " missing from " << r.dump(1);
}

//! A SAVED STATE THAT NO LONGER FITS (OpenWork "The restart and view doors carry a RunRastersAndTablesMemory refusal as an EXCEPTION", lane B
//! 2026-12-11): a state saved on a machine with room, restored or viewed in a 1-byte room.  BuildPoint admits the run's rasters and
//! refuses (RunRastersAndTablesMemory); the restart and view doors return that as their Outcome, RestartRefusal::Why::RunRefused naming the policy,
//! where before it escaped them as a throw.
TEST(AuditFootprint, ASavedStateThatNoLongerFitsIsRefusedAtTheRestartAndViewDoors)
{
    const std::string path=(std::filesystem::temp_directory_path()/("qchem_restartroom_"+std::to_string(getpid())+".h5")).string();
    const auto mat=Materials::Get("Si_diamond");
    const Lattice_3D lat(*mat.cell, ivec3_t(1,1,1));
    const GaussianBasisRecipe recipe{.data=BasisSet::Gaussian::BasisSetData::SIPP_SR};
    auto options=[](const std::string& save, const MemorySources& room)
    {
        RunOptions o; o.Nelec=8; o.solid.densityEcut=20.0; o.label="restart room"; o.scf=Tight(); o.saveStateTo=save; o.solid.memorySources=room;
        o.accuracy.eps=0.0; SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform;   // stated grids: no pilot (not the subject)
        return o;
    };
    {
        auto c=SolidCalculation::Prepare(SolidSetup::Resolve(lat, recipe, options(path, MemorySources{}))).TakeValue(); (void)c->Converge();
        ASSERT_TRUE(c->Result()) << "the saving run converges in the machine's own room";
    }
    ASSERT_TRUE(std::filesystem::exists(path));
    {
        const MockTree t=ScopeWithRoom(1.0);
        const auto setup=SolidSetup::Resolve(lat, recipe, options("", t.src));
        Outcome<std::unique_ptr<SolidCalculation>, RestartRefusal> R=Outcome<std::unique_ptr<SolidCalculation>, RestartRefusal>::Fail({});
        ASSERT_NO_THROW(R=SolidCalculation::PrepareRestart(path, setup, Tight())) << "a resource refusal is the door's Outcome, not a throw";
        ASSERT_FALSE(R);
        EXPECT_EQ(R.Error().why, RestartRefusal::Why::RunRefused);
        EXPECT_EQ(R.Error().policy, "RunRastersAndTablesMemory");
        EXPECT_NE(R.Error().details.find("REFUSED ON RESOURCES"), std::string::npos) << R.Error().details;
        EXPECT_NE(R.Error().details.find("restore on a machine with more memory, or state a smaller densityEcut"), std::string::npos)
            << "a restored state names the larger machine first: " << R.Error().details;
        Outcome<std::unique_ptr<StateView>, RestartRefusal> V=Outcome<std::unique_ptr<StateView>, RestartRefusal>::Fail({});
        ASSERT_NO_THROW(V=SolidCalculation::ViewState(path, setup)) << "the view door too";
        ASSERT_FALSE(V);
        EXPECT_EQ(V.Error().why, RestartRefusal::Why::RunRefused);
        EXPECT_EQ(V.Error().policy, "RunRastersAndTablesMemory");
        EXPECT_NE(V.Error().details.find("restore on a machine with more memory"), std::string::npos) << V.Error().details;
    }
    std::filesystem::remove(path);
}

//! A postSCF audit that cannot fit is refused at its door (the run's own answer untouched); a run with stated grids has no pilot to refuse.
TEST(AuditFootprint, APostSCFAuditThatCannotFitIsRefusedAndTheRunStands)
{
    const double room=RoomBetweenRunAndReferences(RunEstimate(/*pilot*/false, "audit memory postSCF sizing"));
    ASSERT_GT(room, 0.0);
    const MockTree t=ScopeWithRoom(room);
    auto c=SolidCalculation::Prepare(SiGamma(/*pilot*/false, Tight(), t.src)).TakeValue(); (void)c->Converge();
    ASSERT_TRUE(c->Result()) << "stated grids (accuracy 0): no pilot, nothing to refuse";
    const double E=c->Result()->Energy();
    const auto G=c->GridAudit();
    ASSERT_FALSE(G);
    EXPECT_EQ(G.Error().when, "postSCF gridAudit");
    const auto X=c->MeshAudit(qcMesh::MeshParams{.nUniform=96, .cellKind=qcMesh::UnitCellKind::Uniform});   // finer than the run's own mesh
    ASSERT_FALSE(X);
    EXPECT_EQ(X.Error().when, "postSCF meshAudit");
    ASSERT_TRUE(c->Result());
    EXPECT_EQ(c->Result()->Energy(), E) << "a refused audit builds nothing and leaves the run's answer alone";
}

//! POLICY RunRastersAndTablesMemory (lane B 2026-12-01; lane S's OOM): an ALL-ELECTRON basis under a GTH PP floors the auto density ball at its core
//! exponent (Si DZVP alpha_max 17,269), and the run's own raster is a ~600^3 grid.  It is REFUSED ON RESOURCES at Prepare, before the
//! raster LADDER is built (its G spheres alone were 33 s and 8.7 GB; the OOM run reached its density fit at 477 s): on the ladder's
//! PREDICTED sizes, no blocks yet (a lower bound, refuse only).  The row says WHY: the levels, the steepest exponent and the species that
//! carries it.  A deck's mis-set basis, so a Prepare refusal: the escape names the matched basis.
TEST(AuditFootprint, AnAllElectronBasisUnderAPPIsRefusedBeforeItsRasterLadderIsBuilt)
{
    const MockTree t=ScopeWithRoom(8.0e9);   // an 8 GB room: the run needs tens of GB
    const auto t0=std::chrono::steady_clock::now();
    {
        report::Run run("run raster memory");
        const auto P=SolidCalculation::Prepare(SiGamma(/*pilot*/true, Tight(), t.src, BasisSet::Gaussian::BasisSetData::DZVP, /*auto ball*/-1.0));
        ASSERT_FALSE(P);
        EXPECT_EQ(P.Error().policy, "RunRastersAndTablesMemory");
        EXPECT_NE(P.Error().reason.find("REFUSED ON RESOURCES"), std::string::npos) << P.Error().reason;
        EXPECT_NE(P.Error().reason.find("Si"), std::string::npos) << "the escape names the species that sets the floor: " << P.Error().reason;
    }
    const double seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
    EXPECT_LT(seconds, 5.0) << "refused before its raster ladder is built: the ladder's own G spheres were 33 s and 8.7 GB here, and the "
                               "OOM run reached its density fit at 477 s";
    const auto* run=FiledRun("run raster memory@");
    ASSERT_NE(run, nullptr);
    const auto rows=policy::Rows(*run, "RunRastersAndTablesMemory");
    ASSERT_EQ(rows.size(), 1u);
    const auto& d=rows.front()["detail"];
    EXPECT_EQ(rows.front()["verdict"], "resource");
    ASSERT_TRUE(d.contains("levels") && d["levels"].is_array() && !d["levels"].empty()) << rows.front().dump(1);
    for (int axis=0; axis<3; ++axis)
        EXPECT_GT(d["levels"][0]["N"][axis].get<int>(), 400) << "level 0 is the core-exponent raster: " << d["levels"][0].dump();
    EXPECT_GT(d["alphaMaxBySpecies"]["Si"].get<double>(), 1.0e4) << "DZVP Si's steepest primitive (17,269)";
    EXPECT_GT(d["fixedRoomBytes"].get<double>(), 0.0);
    EXPECT_FALSE(d["blocksKnown"].get<bool>()) << "refused on the lower bound, before the ladder and the basis";
    // The model choice behind it is a WARN at setup (pin 31), naming the species.
    const auto core=policy::Rows(*run, "PPBasisCoreMismatch");
    ASSERT_EQ(core.size(), 1u) << "the setup warned on the basis before the build";
    EXPECT_EQ(core.front()["verdict"], "warn");
    EXPECT_EQ(core.front()["detail"]["species"][0]["element"], "Si");
}

//! The matched basis for the same PP: no core mismatch, and its rasters fit the same room (no RunRastersAndTablesMemory row).
TEST(AuditFootprint, AMatchedValenceBasisHasNoCoreMismatchAndItsRastersFit)
{
    const MockTree t=ScopeWithRoom(8.0e9);
    {
        report::Run run("run raster memory matched");
        const auto P=SolidCalculation::Prepare(SiGamma(/*pilot*/true, Tight(), t.src, BasisSet::Gaussian::BasisSetData::SIPP_SR, /*auto ball*/-1.0));
        ASSERT_TRUE(P) << P.Error().reason;
    }
    const auto* run=FiledRun("run raster memory matched@");
    ASSERT_NE(run, nullptr);
    EXPECT_TRUE(policy::Rows(*run, "RunRastersAndTablesMemory").empty());
    EXPECT_TRUE(policy::Rows(*run, "PPBasisCoreMismatch").empty());
}

//! THE RENAME KEEPS OLD RECORDS READABLE (lane B 2026-12-13): RunRasterMemory became RunRastersAndTablesMemory (it counts the run's XC
//! orbital tables too: 92% of CoO2 k444's 23 GB).  A row filed under either name answers a query by either; an unrelated name does not.
TEST(AuditFootprint, ARenamedPolicyAnswersToItsFormerName)
{
    const report::json run={{"policy", report::json::array({{{"name","RunRasterMemory"},{"verdict","resource"}},
                                                            {{"name","RunRastersAndTablesMemory"},{"verdict","warn"}},
                                                            {{"name","ERI4Memory"},{"verdict","warn"}}})}};
    EXPECT_EQ(policy::Rows(run, "RunRastersAndTablesMemory").size(), 2u);   // a banked record's old row, and a new one
    EXPECT_EQ(policy::Rows(run, "RunRasterMemory").size(), 2u);             // an old reader still finds both
    EXPECT_EQ(policy::Rows(run, "ERI4Memory").size(), 1u);
    EXPECT_EQ(policy::Rows(run).size(), 3u);
}

// THE SWAP CEILING (user ruling 2026-12-12: "We added swap to the vm image a while ago, for precisely this reason"; controller list,
// lane-s-memory-policy-inventory.md): REFUSE only when even the low end is over RAM + swap; an estimate over the RAM room with swap to take
// it WARNS AND RUNS (Swaps), naming the expected swap and its share of the working set.  With no swap the verdicts are the old three.
TEST(AuditFootprint, TheSwapCeilingRefusesOnlyBeyondRAMPlusSwap)
{
    AuditFootprint f; f.estimate=100.0; f.cal={.eta=1.0, .kappa=0.0, .bandLow=0.8, .bandHigh=1.5};
    auto withSwap=[](ResourceRoom r, double swap){r.swap={swap, "stated swap"}; return r;};
    EXPECT_EQ(Judge(f, Room(79.0, 0.0, 79.0)), FootprintVerdict::Refuse) << "no swap: as before";
    EXPECT_EQ(Judge(f, withSwap(Room(79.0, 0.0, 79.0), 50.0)), FootprintVerdict::Swaps) << "79 of RAM + 50 of swap holds the low end 80";
    EXPECT_EQ(Judge(f, withSwap(Room(40.0, 0.0, 40.0), 30.0)), FootprintVerdict::Refuse) << "even the low end 80 is over RAM + swap (70)";
    EXPECT_EQ(Judge(f, withSwap(Room(120.0, 0.0, 120.0), 50.0)), FootprintVerdict::Warn) << "the estimate fits in RAM: no swap expected";
    EXPECT_EQ(Judge(f, withSwap(Room(200.0, 0.0, 200.0), 50.0)), FootprintVerdict::Fits);
    const SwapExpectation e=ExpectSwap(100.0, withSwap(Room(80.0, 20.0, 80.0), 50.0));   // RAM room 60, estimate 100: 40 expected to swap
    EXPECT_DOUBLE_EQ(e.bytes, 40.0);
    EXPECT_DOUBLE_EQ(e.share, 40.0/120.0) << "of the working set: own 20 + estimate 100";
    EXPECT_NE(e.line.find("on a metered box, size up or cut the peak"), std::string::npos) << e.line;
    EXPECT_FALSE(ExpectSwap(100.0, Room(80.0, 20.0, 80.0)).Swaps()) << "no swap, nothing expected on it";
}

// LiCoO2 PBE k222's L89 look past on the day-23 box (16 GB swapfile): needs 20.46-39.34 GB (estimate 26.23 GB), RAM room 16.57 GB.  It was
// REFUSED and stopped the run; on RAM + swap it is built and runs on the swap, with 9.66 GB expected there.
TEST(AuditFootprint, LiCoO2sL89LookPastFitsInRAMPlusSwapAndWarns)
{
    constexpr double GB=1.0e9;
    AuditFootprint f; f.cal={.eta=1.0, .kappa=0.0, .bandLow=0.78, .bandHigh=1.50}; f.estimate=26.23*GB;
    ResourceRoom box=Room(29.63*GB, 13.05*GB, 16.20*GB);
    EXPECT_EQ(Judge(f, box), FootprintVerdict::Refuse) << "on RAM alone, as the box refused it";
    box.swap={16.0*1073741824.0, "SwapTotal (/proc/meminfo)"};
    EXPECT_EQ(Judge(f, box), FootprintVerdict::Swaps);
    EXPECT_NEAR(ExpectSwap(f.estimate, box).bytes, (26.23-16.58)*GB, 0.02*GB);
}

// THE SWAP FIGURE is deterministic: SwapTotal, capped by the nearest cgroup memory.swap.max ("max" = no cap).
TEST(AuditFootprint, TheSwapAllowanceIsSwapTotalCappedByTheCgroup)
{
    EXPECT_DOUBLE_EQ(*ParseSwapTotal("MemTotal: 100 kB\nSwapTotal:       16777212 kB\nSwapFree: 5 kB\n"), 16777212.0*1024.0);
    EXPECT_FALSE(ParseSwapTotal("MemTotal: 100 kB\n").has_value());
    {
        MockTree t("/job", 1000000.0, {{"/job/memory.high", "8000000000\n"}, {"/job/memory.swap.max", "max\n"}});
        t.Put("proc/meminfo", "MemTotal:       14000000 kB\nMemAvailable:    6000000 kB\nSwapTotal:       16777212 kB\n");
        const SwapAllowance s=QuerySwapAllowance(t.src);
        EXPECT_DOUBLE_EQ(s.bytes, 16777212.0*1024.0) << s.source;
        EXPECT_DOUBLE_EQ(QueryResourceRoom(t.src).Ceiling(), QueryResourceRoom(t.src).Fixed()+s.bytes);
    }
    {
        MockTree t("/job", 1000000.0, {{"/job/memory.high", "8000000000\n"}, {"/memory.swap.max", "2000000000\n"}});
        t.Put("proc/meminfo", "MemTotal:       14000000 kB\nMemAvailable:    6000000 kB\nSwapTotal:       16777212 kB\n");
        const SwapAllowance s=QuerySwapAllowance(t.src);
        EXPECT_DOUBLE_EQ(s.bytes, 2.0e9) << "the nearest cgroup cap up the tree binds: " << s.source;
    }
    {
        MockTree t("/job", 1000000.0, {{"/job/memory.high", "8000000000\n"}});
        EXPECT_DOUBLE_EQ(QuerySwapAllowance(t.src).bytes, 0.0) << "no SwapTotal: no swap";
    }
}
