// File: Symmetry/Imp/PointIndex.C  The nearest point of a set, through a sparse grid of buckets.
module qchem.Symmetry.PointIndex;
import std.compat;

namespace qchem::Symmetry
{

PointIndex::PointIndex(double tol, bool periodic) : itsTol(tol), itsPeriodic(periodic)
{
    if (!(tol>0.0)) throw std::invalid_argument("PointIndex: the tolerance must be positive");
    itsPerUnit=0.5/tol;
    if (periodic) itsPerUnit=std::clamp(std::floor(itsPerUnit), 1.0, 1e12);
    Rebuild(16);
}

PointIndex::PointIndex(const std::vector<rvec3_t>& points, double tol, bool periodic) : PointIndex(tol, periodic)
{
    itsPoints.reserve(points.size()); itsNext.reserve(points.size());
    Rebuild(std::bit_ceil(std::max<size_t>(2*points.size(), 16)));
    for (const rvec3_t& p : points) Add(p);
}

size_t PointIndex::Add(const rvec3_t& p)
{
    const size_t n=size();
    if (n>=size_t(std::numeric_limits<int>::max())) throw std::length_error("PointIndex: more points than an int can number");
    itsPoints.push_back(Home(p));
    itsNext  .push_back(0);
    if (2*n>=itsHead.size()) Rebuild(2*itsHead.size());   // at most half full: most chains hold one point
    else                     Link(n);
    return n;
}

void PointIndex::Rebuild(size_t slots)
{
    itsHead.assign(slots, 0);
    for (size_t i=0; i<size(); i++) Link(i);
}

void PointIndex::Link(size_t point)
{
    int& head=itsHead[Slot(BucketOf(itsPoints[point]))];
    itsNext[point]=head;
    head=int(point)+1;
}

rvec3_t PointIndex::Home(const rvec3_t& r) const
{
    auto home=[](double x) {const double f=x-std::floor(x); return f<1.0 ? f : 0.0;};
    return itsPeriodic ? rvec3_t(home(r.x), home(r.y), home(r.z)) : r;
}

// Where the faces of the buckets lie.  Not at zero, where a mirror plane puts many points: a place on a face needs all 27 buckets.  On a uniform mesh this is three times as fast.
constexpr double kFaces=0.37;

PointIndex::Bucket PointIndex::BucketOf(const rvec3_t& home) const
{
    auto bucket=[&](double x) {const double b=std::floor(x*itsPerUnit+kFaces); return (long long)(itsPeriodic && b>=itsPerUnit ? b-itsPerUnit : b);};
    return {bucket(home.x), bucket(home.y), bucket(home.z)};
}

// The points of a uniform mesh lie on multiples of a large power of two of the buckets, so the low bits need the whole number: splitmix64's last steps (without them, 48 s for diamond's
// 16^3 mesh and 48 operations, 2026-12-19).
size_t PointIndex::Slot(const Bucket& b) const
{
    uint64_t z=uint64_t(b[0])*0x9e3779b97f4a7c15ull + uint64_t(b[1])*0xc2b2ae3d27d4eb4full + uint64_t(b[2])*0x165667b19e3779f9ull;
    z=(z^(z>>30))*0xbf58476d1ce4e5b9ull;
    z=(z^(z>>27))*0x94d049bb133111ebull;
    return size_t(z^(z>>31))&(itsHead.size()-1);
}

void PointIndex::Scan(const Bucket& b, const rvec3_t& home, long& best, double& bestD2) const
{
    auto apart=[&](double x, double y) {const double d=std::fabs(x-y); return !itsPeriodic || d<=0.5 ? d : 1.0-d;};
    for (int k=itsHead[Slot(b)]; k!=0; k=itsNext[size_t(k-1)])
    {
        const long     i=k-1;
        const rvec3_t& p=itsPoints[size_t(i)];
        const double dx=apart(p.x, home.x), dy=apart(p.y, home.y), dz=apart(p.z, home.z), d2=dx*dx+dy*dy+dz*dz;
        if (d2<bestD2 || (d2==bestD2 && (best<0 || i<best))) {best=i; bestD2=d2;}
    }
}

long PointIndex::Find(const rvec3_t& r) const
{
    // The place's own bucket first: an invariant mesh's image is ~1e-15 from a point, nearly always there, and a neighbour can hold a nearer point only when the best so far is farther
    // away than the nearest face of this bucket.
    const rvec3_t home=Home(r);
    const Bucket  c=BucketOf(home);
    long best=-1; double bestD2=itsTol*itsTol;
    Scan(c, home, best, bestD2);
    if (best>=0)
    {
        auto face=[&](double x) {const double v=x*itsPerUnit+kFaces, u=v-std::floor(v); return std::min(u, 1.0-u)/itsPerUnit;};
        const double f=std::min({face(home.x), face(home.y), face(home.z)});
        if (bestD2<f*f) return best;
    }
    const long long nb= itsPeriodic ? (long long)itsPerUnit : 0;
    auto beside=[&](long long b, int d) {return itsPeriodic ? (b+d+nb)%nb : b+d;};
    for (int dx=-1; dx<=1; dx++)
    for (int dy=-1; dy<=1; dy++)
    for (int dz=-1; dz<=1; dz++)
        if (dx || dy || dz) Scan({beside(c[0],dx), beside(c[1],dy), beside(c[2],dz)}, home, best, bestD2);
    return best;
}

} //namespace
