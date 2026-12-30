// File: ChargeDensity/Imp/AtomicDensity.C  SAD atomic-density database reader + radial interpolation.
module;
#include <cassert>

module qchem.ChargeDensity.AtomicDensity;
import std.compat;
import qchem.Constants;   // π
import qchem.Json;   // nlohmann::json, from its ONE owner (Common/Json.C)
import qchem.Mesh.Recipe;   // MeshParams and the mesh kinds (V-MESH-FACTORY step 5: qchem.Mesh no longer re-exports it)
import qchem.Mesh.Radial;   // MakeRadial (V-MESH-FACTORY step 5: qchem.Mesh.Quadrature no longer re-exports the radial factory)

#ifndef CHARGEDENSITY_DATA_PATH
#error "CHARGEDENSITY_DATA_PATH must be defined by CMake"
#endif

namespace qchem::ChargeDensity
{

//! The parsed database (array of per-element-x-functional entries) for \a dbfile, loaded once on first use
//! (one cache entry per file name; construct-on-first-use, no static-init-order issue).
static const nlohmann::json& database(const std::string& dbfile)
{
    // A cache of a pure function of fixed inputs (a shipped data file): per process is right; the mutex makes the first parse
    // thread-safe, and std::map nodes are stable, so the returned reference outlives the lock.
    static std::mutex mu;
    static std::map<std::string, nlohmann::json> cache;
    std::lock_guard<std::mutex> lk(mu);
    auto it = cache.find(dbfile);
    if (it!=cache.end()) return it->second;
    std::ifstream f(std::filesystem::path(CHARGEDENSITY_DATA_PATH) / dbfile);
    if (!f) throw std::runtime_error("AtomicDensity: cannot open " + dbfile + " under " CHARGEDENSITY_DATA_PATH);
    nlohmann::json j; f >> j;
    return cache.emplace(dbfile, std::move(j)).first->second;
}

//----------------------------------------------------------------------------------- RadialDensity

//! One segment of the interpolated table, rho(s) = a + b s, and its two moments over [x,y] inside it.
struct Line
{
    double a, b;
    Line(double r0, double r1, double rho0, double rho1) : a(0), b((rho1-rho0)/(r1-r0)) {a=rho0-b*r0;}
    double Moment1(double x, double y) const {return a*(y*y-x*x)/2.0         + b*(y*y*y-x*x*x)/3.0;}           // int rho s ds
    double Moment2(double x, double y) const {return a*(y*y*y-x*x*x)/3.0     + b*(y*y*y*y-x*x*x*x)/4.0;}       // int rho s^2 ds
};

RadialDensity::RadialDensity(double rmin, double rmax, std::vector<double> rho)
    : itsMesh(qcMesh::MakeRadial({.radial=qcMesh::RadialKind::Log, .nRadial=(int)rho.size(),
                                  .logStart=rmin, .logStop=rmax}))
    , itsRho(rho.size(), rho.data())   // tabulated rho on the mesh nodes
    , itsCharge(4.0*π*qcMesh::Integrate(itsMesh, itsRho))   // 4*pi*int r^2 rho dr (weights fold r^2)
    , itsInner(itsRho.size(), 0.0)
    , itsOuter(itsRho.size(), 0.0)
{
    assert(itsRho.size()==itsMesh.size());
    const rvec_t& R=itsMesh.R();
    const size_t  n=R.size();
    if (n==0) return;
    itsInner[0]=itsRho[0]*R[0]*R[0]*R[0]/3.0;   // the flat core
    for (size_t i=1; i<n; i++) itsInner[i]=itsInner[i-1]+Line(R[i-1],R[i],itsRho[i-1],itsRho[i]).Moment2(R[i-1],R[i]);
    for (size_t i=n-1; i-->0;) itsOuter[i]=itsOuter[i+1]+Line(R[i],R[i+1],itsRho[i],itsRho[i+1]).Moment1(R[i],R[i+1]);
}

size_t RadialDensity::Segment(double r) const
{
    const rvec_t& R=itsMesh.R();
    size_t lo=0, hi=R.size()-1;
    while (hi-lo>1) { size_t mid=(lo+hi)/2; if (R[mid]<=r) lo=mid; else hi=mid; }
    return lo;
}

double RadialDensity::Potential(double r) const
{
    const rvec_t& R=itsMesh.R();
    const size_t  last=R.size()-1;
    if (r>=R[last]) return 4.0*π*itsInner[last]/r;
    if (r<=R[0])    return 4.0*π*(itsRho[0]*(r*r/3.0 + 0.5*(R[0]*R[0]-r*r)) + itsOuter[0]);   // inside the flat core
    const size_t lo=Segment(r);
    const Line   seg(R[lo],R[lo+1],itsRho[lo],itsRho[lo+1]);
    return 4.0*π*((itsInner[lo]+seg.Moment2(R[lo],r))/r + itsOuter[lo+1]+seg.Moment1(r,R[lo+1]));
}

double RadialDensity::operator()(double r) const
{
    const rvec_t& R=itsMesh.R();
    if (r<=R[0])            return itsRho[0];         // flat core clamp
    if (r>=R[R.size()-1])   return 0.0;              // stored tail is already ~0
    // bracket r between mesh nodes (monotonic) and linearly interpolate
    const size_t lo=Segment(r), hi=lo+1;
    double f = (r-R[lo])/(R[hi]-R[lo]);
    return itsRho[lo]*(1.0-f) + itsRho[hi]*f;
}

double RadialDensity::FormFactor(double G) const
{
    // 4*pi * int rho(r) sinc(G r) r^2 dr = Sum_i 4*pi*w_i rho_i sinc(G r_i)  (w_i carries the r^2 jacobian).
    const rvec_t& R=itsMesh.R();
    const rvec_t& W=itsMesh.W();
    double sum = 0;
    for (size_t i=0;i<R.size();i++)
    {
        double x = G*R[i];
        double sinc = (x<1e-8) ? 1.0 : std::sin(x)/x;     // sinc(0)=1
        sum += W[i]*itsRho[i]*sinc;
    }
    return 4.0*π*sum;
}

// Match (Z, functional) and -- if Nval>=0 -- the charge state Nelec==Nval; return the entry (or nullptr).
//
// ⛔ Nval<0 MEANS NEUTRAL, AND NEUTRAL IS "Nelec == q", NOT "the first one in the file" (2026-09-23).
// Every entry carries `q`, the GTH valence charge of the PP it was generated under; an ION entry carries
// its NEUTRAL's q (Mn2+ is Nelec 5, q 7).  So the neutral of a family is exactly the entry whose electron
// count equals its own q, which is the DEFINITION of neutral rather than a convention about ordering.
// The old rule was "first (Z, functional) match wins", and it was right only by the accident that every
// ion happened to be appended after its neutral -- with nothing saying so.  Li makes that ambiguous for
// real: q1's neutral holds 1 electron and q3's holds 3, and both are "neutral Li".
// ⇒ an ambiguous neutral THROWS, naming the candidates (`throw` is a marker): a silent pick between two
// physically different seed densities is how a wrong number gets banked.  A caller that MEANS a particular
// variant says so with Nval.
static const nlohmann::json* FindAtomicEntry(int Z, const std::string& functional,
                                             const std::string& dbfile, int Nval, int q)
{
    const nlohmann::json* hit = nullptr;
    std::string ambiguous;
    for (const nlohmann::json& e : database(dbfile))
    {
        if (e.value("Z",-1)!=Z || e.value("functional",std::string())!=functional) continue;
        const int nelec = e.value("Nelec",-1);
        if (q>=0 && e.value("q", nelec)!=q) continue;     // keyed: only this PP variant's entries
        if (Nval>=0)
        {
            // An explicit charge state is ambiguous too when two PP variants share it (Li q3's ion holds 1 electron,
            // exactly as q1's neutral does) -- a first-match-wins pick there is the same silent wrong-seed hazard.
            if (nelec!=Nval) continue;
            if (hit) ambiguous += " q=" + std::to_string(e.value("q", nelec));
            else     { hit = &e; ambiguous = "q=" + std::to_string(e.value("q", nelec)); }
            continue;
        }
        // neutral: Nelec == q.  An entry with no `q` is pre-schema data -- treat its own Nelec as q so a
        // stale file still resolves, rather than silently matching nothing.
        if (nelec != e.value("q", nelec)) continue;
        if (hit) ambiguous += " q=" + std::to_string(e.value("q", nelec));
        else     { hit = &e; ambiguous = "q=" + std::to_string(e.value("q", nelec)); }
    }
    if (!ambiguous.empty() && ambiguous.find(' ')!=std::string::npos)
        throw std::runtime_error("AtomicDensity: Z=" + std::to_string(Z) + " functional='" + functional
            + "' has MORE THAN ONE " + (Nval>=0 ? "entry with Nelec=" + std::to_string(Nval) : std::string("neutral entry"))
            + " in " + dbfile + " (" + ambiguous + ") -- the pseudopotential"
            " variant is part of the identity of a seed density" + (Nval>=0 ? std::string(": disambiguate the library (it needs a q key in the request)")
            : std::string(", so ask for one explicitly with Nval (the neutral of variant q holds q electrons)")));
    return hit;
}

RadialDensity GetAtomicDensity(int Z, const std::string& functional, const std::string& dbfile, int Nval, int q)
{
    if (const nlohmann::json* e = FindAtomicEntry(Z, functional, dbfile, Nval, q))
    {
        const nlohmann::json& g = e->at("grid");
        return RadialDensity(g.at("rmin").get<double>(), g.at("rmax").get<double>(),
                             e->at("rho").get<std::vector<double>>());
    }
    throw std::runtime_error("AtomicDensity: no entry for Z=" + std::to_string(Z)
                             + " functional='" + functional + "'"
                             + (Nval>=0 ? " Nelec=" + std::to_string(Nval) : std::string())
                             + (q>=0 ? " q=" + std::to_string(q) : std::string())
                             + " in " + dbfile);
}

bool HasAtomicDensity(int Z, const std::string& functional, const std::string& dbfile, int Nval, int q)
{
    return FindAtomicEntry(Z, functional, dbfile, Nval, q) != nullptr;
}

std::pair<RadialDensity,RadialDensity>
GetAtomicSpinPair(int Z, const std::string& functional, const std::string& dbfile, int Nval, int q)
{
    const nlohmann::json* e = FindAtomicEntry(Z, functional, dbfile, Nval, q);
    if (!e || !e->contains("rho_up"))
        throw std::runtime_error("AtomicDensity: no spin-resolved pair for Z=" + std::to_string(Z)
                                 + " functional='" + functional + "'"
                                 + (Nval>=0 ? " Nelec=" + std::to_string(Nval) : std::string())
                                 + " in " + dbfile + " (gate on HasAtomicSpinPair)");
    const nlohmann::json& g = e->at("grid");
    const double rmin=g.at("rmin").get<double>(), rmax=g.at("rmax").get<double>();
    RadialDensity up(rmin, rmax, e->at("rho_up").get<std::vector<double>>());
    RadialDensity dn(rmin, rmax, e->at("rho_dn").get<std::vector<double>>());
    assert(up.Charge() >= dn.Charge() - 1e-8 && "spin-pair entries store the MAJORITY channel as rho_up");
    return {std::move(up), std::move(dn)};
}

bool HasAtomicSpinPair(int Z, const std::string& functional, const std::string& dbfile, int Nval, int q)
{
    const nlohmann::json* e = FindAtomicEntry(Z, functional, dbfile, Nval, q);
    return e && e->contains("rho_up") && e->contains("rho_dn");
}

std::optional<double> GetAtomicEnergy(int Z, const std::string& functional, const std::string& dbfile, int Nval, int q)
{
    const nlohmann::json* e = FindAtomicEntry(Z, functional, dbfile, Nval, q);
    if (!e || !e->contains("Etot")) return std::nullopt;
    return e->at("Etot").get<double>();
}

//-------------------------------------------------------------------------------- RecentredAtomicDensity

RecentredAtomicDensity::RecentredAtomicDensity(std::shared_ptr<const RadialDensity> rad, const rvec3_t& R)
    : itsRadial(std::move(rad)), itsR(R)
{
}

double RecentredAtomicDensity::operator()(const rvec3_t& r) const
{
    return (*itsRadial)(norm(r-itsR));
}

double RecentredAtomicDensity::Potential(const rvec3_t& r) const
{
    return itsRadial->Potential(norm(r-itsR));
}

rvec3_t RecentredAtomicDensity::Gradient(const rvec3_t& r) const
{
    const double h=1e-4;
    auto d=[&](const rvec3_t& a, const rvec3_t& b){ return ((*this)(a)-(*this)(b))/(2.0*h); };
    return rvec3_t(d(rvec3_t(r.x+h,r.y,r.z), rvec3_t(r.x-h,r.y,r.z)),
                   d(rvec3_t(r.x,r.y+h,r.z), rvec3_t(r.x,r.y-h,r.z)),
                   d(rvec3_t(r.x,r.y,r.z+h), rvec3_t(r.x,r.y,r.z-h)));
}

} //namespace
