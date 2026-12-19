// File: Calculation/Imp/AuditFootprint.C  The audit reference's byte count, its calibrated estimate, and the memory the run has.
module qchem.AuditFootprint;
import std.compat;

namespace qchem
{

AuditBytes CountAuditBytes(const AuditReferenceSize& s)
{
    double sumS=0.0, sumNS=0.0;   // Sum_b s_b and Sum_b nf_b s_b
    for (const AuditBlock& b : s.blocks)
    {
        const double bytes = b.real ? 8.0 : 16.0;
        sumS +=bytes;
        sumNS+=bytes*double(b.nFunctions);
    }
    AuditBytes a;
    a.phiTables   =s.meshPoints*sumNS*double(s.tablesPerFunction);
    a.rasterFields=s.rasterPoints*sumS*double(s.spinChannels);
    return a;
}

AuditFootprint EstimateAuditFootprint(const AuditReferenceSize& s, const AuditFootprintCalibration& cal)
{
    AuditFootprint f;
    f.reference=s.name;
    f.size     =s;
    f.bytes    =CountAuditBytes(s);
    f.cal      =cal;
    f.estimate =cal.eta*f.bytes.Known() + cal.kappa*s.rasterPoints;   // THE ONE PLACE the byte count and the calibration combine
    return f;
}

std::optional<double> ParseCgroupLimit(const std::string& text)
{
    std::istringstream is(text);
    std::string w; is>>w;
    if (w=="max") return std::nullopt;
    std::size_t used=0;
    double v=0.0;
    try { v=std::stod(w, &used); } catch (const std::exception&) { used=0; }
    if (w.empty() || used!=w.size()) throw std::runtime_error("ParseCgroupLimit: '"+text+"' is neither a byte count nor 'max'");
    return v;
}

std::optional<double> ParseMemAvailable(const std::string& meminfo)
{
    std::istringstream is(meminfo);
    std::string line;
    while (std::getline(is, line))
        if (line.rfind("MemAvailable:", 0)==0)
        {
            std::istringstream ls(line.substr(13));
            double kB=0.0; ls>>kB;
            if (!ls) throw std::runtime_error("ParseMemAvailable: unreadable line '"+line+"'");
            return kB*1024.0;
        }
    return std::nullopt;
}

std::optional<double> ParseCgroupReclaimable(const std::string& memoryStat)
{
    std::istringstream is(memoryStat);
    std::string key;
    double v=0.0, sum=0.0;
    bool found=false;
    while (is>>key>>v)
        if (key=="inactive_file" || key=="slab_reclaimable") { sum+=v; found=true; }
    if (found) return sum;
    return std::nullopt;
}

std::optional<double> ParseOwnResidentNonFile(const std::string& procStatus)
{
    std::istringstream is(procStatus);
    std::string line;
    double kB=0.0;
    bool found=false;
    while (std::getline(is, line))
        for (const char* key : {"RssAnon:", "RssShmem:"})
            if (line.rfind(key, 0)==0)
            {
                std::istringstream ls(line.substr(std::string(key).size()));
                double v=0.0; ls>>v;
                if (!ls) throw std::runtime_error("ParseOwnResidentNonFile: unreadable line '"+line+"'");
                kB+=v; found=true;
            }
    if (found) return kB*1024.0;
    return std::nullopt;
}

namespace
{
std::string GB(double b) {std::ostringstream os; os<<std::fixed<<std::setprecision(2)<<b/1.0e9<<" GB"; return os.str();}

std::optional<std::string> ReadFile(const std::string& path)
{
    std::ifstream f(path);
    if (!f) return std::nullopt;
    std::ostringstream os; os<<f.rdbuf();
    return os.str();
}

//! One cgroup on the walk from this process's own cgroup to the root: its path as /proc/self/cgroup names it, and its directory.
struct CgroupDir {std::string path, dir;};
//! This process's cgroup v2 and every ancestor, NEAREST FIRST (/proc/self/cgroup reads "0::/<path>"; the files sit in
//! <cgroup mount>/<path>).  Empty when /proc/self/cgroup is unreadable or names no v2 path.
std::vector<CgroupDir> CgroupAncestors(const MemorySources& src)
{
    std::vector<CgroupDir> out;
    const auto cg=ReadFile(src.proc+"/self/cgroup");
    if (!cg) return out;
    std::istringstream is(*cg);
    std::string line, path;
    while (std::getline(is, line)) if (line.rfind("0::", 0)==0) path=line.substr(3);
    while (!path.empty())
    {
        out.push_back({path, src.cgroup+(path=="/" ? std::string() : path)});
        if (path=="/") break;
        const auto slash=path.find_last_of('/');
        path = slash==0 ? "/" : path.substr(0, slash);
    }
    return out;
}
//! The tighter of one cgroup's memory.high and memory.max (the kernel throttles at high and kills at max: either bounds the run), with the
//! file that gave it; nothing when both are "max" or absent.
struct CgroupLimit {double bytes; std::string file;};
std::optional<CgroupLimit> TightestLimit(const CgroupDir& d)
{
    std::optional<CgroupLimit> best;
    for (const char* file : {"memory.high", "memory.max"})
        if (const auto t=ReadFile(d.dir+"/"+file))
            if (const auto limit=ParseCgroupLimit(*t))
                if (!best || *limit<best->bytes) best=CgroupLimit{*limit, file};
    return best;
}
} // namespace

AvailableMemory QueryAvailableMemory(const MemorySources& src)
{
    // cgroup v2: every limited cgroup up the tree bounds what this run may still grow into, each against its OWN usage (a parent's usage
    // counts the sibling scopes beside this one), so the room is the MINIMUM over them (OpenWork §3 row 488; the nearest alone missed a
    // shared parent filled by a sibling deck).
    std::optional<AvailableMemory> best;
    for (const CgroupDir& d : CgroupAncestors(src))
        if (const auto limit=TightestLimit(d))
            if (const auto cur=ReadFile(d.dir+"/memory.current"))
                if (const auto used=ParseCgroupLimit(*cur))
                {
                    // The page cache and reclaimable slab the cgroup holds are not commitments (the kernel drops them before it
                    // throttles): count only the rest as used.  Without a readable memory.stat the whole of memory.current is counted, and
                    // the source says so.
                    const auto st =ReadFile(d.dir+"/memory.stat");
                    const auto rec=st ? ParseCgroupReclaimable(*st) : std::nullopt;
                    const std::string head="cgroup "+limit->file;
                    AvailableMemory a;
                    if (!rec)
                        a={std::max(0.0, limit->bytes-*used), head+" - memory.current ("+d.path+"; no memory.stat: page cache counted as used)"};
                    else
                        a={std::max(0.0, limit->bytes-std::max(0.0, *used-*rec)),
                           head+" - (memory.current - reclaimable) ("+d.path+"): current "+GB(*used)+", reclaimable "+GB(*rec)
                           +" (inactive_file + slab_reclaimable)"};
                    if (!best || a.bytes<best->bytes) best=a;
                }
    if (best) return *best;
    if (const auto mi=ReadFile(src.proc+"/meminfo"))
        if (const auto a=ParseMemAvailable(*mi)) return {*a, "MemAvailable (/proc/meminfo)"};
    throw std::runtime_error("QueryAvailableMemory: neither a cgroup v2 limit nor /proc/meminfo's MemAvailable could be read");
}

std::optional<double> ParseMemTotal(const std::string& meminfo)
{
    std::istringstream is(meminfo);
    std::string line;
    while (std::getline(is, line))
        if (line.rfind("MemTotal:", 0)==0)
        {
            std::istringstream ls(line.substr(9));
            double kB=0.0; ls>>kB;
            if (!ls) throw std::runtime_error("ParseMemTotal: unreadable line '"+line+"'");
            return kB*1024.0;
        }
    return std::nullopt;
}

MemoryBudget QueryMemoryBudget(const MemorySources& src)
{
    // The same walk as QueryAvailableMemory, but the LIMIT itself: the TIGHTEST memory.high / memory.max anywhere up the tree binds (a
    // per-deck scope under a box-wide one, or a loose per-deck limit under a tighter memsafe / container cap).
    std::optional<MemoryBudget> best;
    for (const CgroupDir& d : CgroupAncestors(src))
        if (const auto limit=TightestLimit(d))
            if (!best || limit->bytes<best->bytes) best=MemoryBudget{limit->bytes, "cgroup "+limit->file+" ("+d.path+")"};
    if (best) return *best;
    if (const auto mi=ReadFile(src.proc+"/meminfo"))
        if (const auto t=ParseMemTotal(*mi)) return {*t, "MemTotal (/proc/meminfo)"};
    throw std::runtime_error("QueryMemoryBudget: neither a cgroup v2 limit nor /proc/meminfo's MemTotal could be read");
}

std::optional<double> ParseSwapTotal(const std::string& meminfo)
{
    std::istringstream is(meminfo);
    std::string line;
    while (std::getline(is, line))
        if (line.rfind("SwapTotal:", 0)==0)
        {
            std::istringstream ls(line.substr(10));
            double kB=0.0; ls>>kB;
            if (!ls) throw std::runtime_error("ParseSwapTotal: unreadable line '"+line+"'");
            return kB*1024.0;
        }
    return std::nullopt;
}

SwapAllowance QuerySwapAllowance(const MemorySources& src)
{
    SwapAllowance s{0.0, "no swap (/proc/meminfo has no SwapTotal)"};
    if (const auto mi=ReadFile(src.proc+"/meminfo"))
        if (const auto t=ParseSwapTotal(*mi)) s={*t, "SwapTotal (/proc/meminfo)"};
    // Every cgroup memory.swap.max up the tree caps it (a container or a scope may be given less swap than the host has): the tightest binds.
    const std::string host=s.source;
    for (const CgroupDir& d : CgroupAncestors(src))
        if (const auto t=ReadFile(d.dir+"/memory.swap.max"))
            if (const auto cap=ParseCgroupLimit(*t))
                if (*cap<s.bytes) s={*cap, host+", capped by cgroup memory.swap.max ("+d.path+")"};
    return s;
}

SwapExpectation ExpectSwap(double estimateBytes, const ResourceRoom& room)
{
    SwapExpectation e;
    if (room.swap.bytes<=0.0 || estimateBytes<=room.Fixed()) return e;
    e.bytes=std::min(estimateBytes-room.Fixed(), room.swap.bytes);
    e.share=e.bytes/std::max(room.ownBytes+estimateBytes, 1.0);
    std::ostringstream os;
    os<<"this run is expected to swap "<<GB(e.bytes)<<" ("<<std::fixed<<std::setprecision(0)<<100.0*e.share<<"% of its working set: "
      <<GB(room.ownBytes)<<" held + "<<GB(estimateBytes)<<" estimated, against a RAM room of "<<GB(room.Fixed())<<"); its slowdown is not "
      "predicted (uncalibrated) -- on a metered box, size up or cut the peak";
    e.line=os.str();
    return e;
}

ResourceRoom QueryResourceRoom(const MemorySources& src)
{
    ResourceRoom r;
    r.limit=QueryMemoryBudget(src);
    r.live =QueryAvailableMemory(src);
    r.swap =QuerySwapAllowance(src);
    const auto st=ReadFile(src.proc+"/self/status");
    const auto own=st ? ParseOwnResidentNonFile(*st) : std::nullopt;
    r.ownBytes =own ? *own : 0.0;
    r.ownSource=own ? "RssAnon + RssShmem (/proc/self/status)" : "/proc/self/status unreadable: 0 counted";
    return r;
}

std::string DescribeRoom(const ResourceRoom& r)
{
    return "fixed room "+GB(r.Fixed())+" ["+r.limit.source+" "+GB(r.limit.bytes)+" less this run's own "+GB(r.ownBytes)+", "+r.ownSource
           +"]; swap "+GB(r.swap.bytes)+" ["+r.swap.source+"], ceiling "+GB(r.Ceiling())+"; live "+GB(r.live.bytes)+" ["+r.live.source+"]";
}

FootprintVerdict Judge(const AuditFootprint& f, const ResourceRoom& r)
{
    if (f.Low ()>r.Ceiling()) return FootprintVerdict::Refuse;   // even the smallest it was ever measured at will not fit in RAM + swap
    if (ExpectSwap(f.estimate, r).Swaps()) return FootprintVerdict::Swaps;   // its estimate is over the RAM room: it runs on the swap
    if (f.High()>r.Warn ()) return FootprintVerdict::Warn;       // it may not, in the fixed room or beside what the scope holds now
    return FootprintVerdict::Fits;
}

report::json Describe(const AuditFootprint& f, const ResourceRoom& r)
{
    const AuditReferenceSize& s=f.size;
    std::size_t nReal=0; for (const auto& b : s.blocks) if (b.real) ++nReal;
    return report::json{
        {"reference", f.reference},
        {"sizes", {{"rasterPoints", s.rasterPoints}, {"meshPoints", s.meshPoints}, {"blocks", s.blocks.size()}, {"realBlocks", nReal},
                   {"spinChannels", s.spinChannels}}},
        {"byteCount", {{"phiTables", f.bytes.phiTables}, {"rasterFields", f.bytes.rasterFields}, {"known", f.bytes.Known()}}},
        {"calibration", {{"eta", f.cal.eta}, {"kappaBytesPerPoint", f.cal.kappa}, {"record", "kAuditFootprintRecord (20 audits, 4 runs)"}}},
        {"band", {{"low", f.cal.bandLow}, {"high", f.cal.bandHigh}}},
        {"estimateBytes", f.estimate}, {"lowBytes", f.Low()}, {"highBytes", f.High()},
        {"fixedRoomBytes", r.Fixed()}, {"limitBytes", r.limit.bytes}, {"limitSource", r.limit.source},
        {"ownBytes", r.ownBytes}, {"ownSource", r.ownSource},
        {"liveBytes", r.live.bytes}, {"liveSource", r.live.source},
        {"swapBytes", r.swap.bytes}, {"swapSource", r.swap.source}, {"ceilingBytes", r.Ceiling()},
        {"expectedSwapBytes", ExpectSwap(f.estimate, r).bytes}, {"swapShare", ExpectSwap(f.estimate, r).share}};
}

std::string ResourceRefusal::Summary() const
{
    return (subject.empty() ? "audit reference '"+footprint.reference+"'" : subject)+" ("+when+") needs "+GB(footprint.Low())+" to "+GB(footprint.High())+" (estimate "
           +GB(footprint.estimate)+"); "+DescribeRoom(room)+" -- "+escape;
}

} // namespace qchem
