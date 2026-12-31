// File: Symmetry/Imp/PointIndex.C  The nearest point of a set, through a sparse grid of buckets.
module qchem.Symmetry.PointIndex;
import std.compat;

namespace qchem::Symmetry
{

PointIndex::PointIndex(const std::vector<rvec3_t>& pts, double tol)
    : itsPts(pts), itsTol(tol), itsEdge(2.0*tol)
{
    if (!(tol>0.0)) throw std::invalid_argument("Symmetry::PointIndex: the tolerance must be positive");
    const size_t n=pts.size();
    std::vector<Key> key(n);
    for (size_t i=0; i<n; ++i) key[i]=KeyOf(pts[i]);
    // The points in bucket order: by key, and by index within a key (a stable sort of the increasing indices), so a bucket's run is
    // increasing in the point index as the tie rule reads it.
    itsIdx.resize(n);
    for (size_t i=0; i<n; ++i) itsIdx[i]=long(i);
    std::stable_sort(itsIdx.begin(), itsIdx.end(), [&key](long a, long b)
    {
        const Key& p=key[size_t(a)]; const Key& q=key[size_t(b)];
        return p.x!=q.x ? p.x<q.x : p.y!=q.y ? p.y<q.y : p.z<q.z;
    });
    itsSorted.resize(n);
    for (size_t e=0; e<n; ++e)
    {
        itsSorted[e]=pts[size_t(itsIdx[e])];
        if (e==0 || !(key[size_t(itsIdx[e])]==key[size_t(itsIdx[e-1])])) { itsKeys.push_back(key[size_t(itsIdx[e])]); itsStart.push_back(long(e)); }
    }
    itsStart.push_back(long(n));
    if (itsKeys.size()>size_t(std::numeric_limits<int>::max()-1))
        throw std::length_error("Symmetry::PointIndex: more buckets than the slot table's int can name");
    size_t slots=1;
    while (slots<2*itsKeys.size()) slots<<=1;   // load <= 1/2: a linear probe stays short
    itsSlots.assign(slots, 0);
    itsMask=slots-1;
    for (size_t b=0; b<itsKeys.size(); ++b)
    {
        size_t s=Hash(itsKeys[b])&itsMask;
        while (itsSlots[s]!=0) s=(s+1)&itsMask;
        itsSlots[s]=int(b)+1;
    }
}

size_t PointIndex::Hash(const Key& k)
{
    size_t h=std::hash<long long>()(k.x);
    h^=std::hash<long long>()(k.y)+0x9e3779b97f4a7c15ull+(h<<6)+(h>>2);
    h^=std::hash<long long>()(k.z)+0x9e3779b97f4a7c15ull+(h<<6)+(h>>2);
    return h*0x9e3779b97f4a7c15ull;   // spread the low bits the mask keeps (std::hash<long long> is the identity in libc++)
}

PointIndex::Key PointIndex::KeyOf(const rvec3_t& r) const
{
    return {(long long)std::floor(r.x/itsEdge), (long long)std::floor(r.y/itsEdge), (long long)std::floor(r.z/itsEdge)};
}

long PointIndex::Bucket(const Key& k) const
{
    for (size_t s=Hash(k)&itsMask; itsSlots[s]!=0; s=(s+1)&itsMask)
        if (itsKeys[size_t(itsSlots[s]-1)]==k) return itsSlots[s]-1;
    return -1;
}

void PointIndex::Scan(const Key& k, const rvec3_t& r, long& best, double& bestD2) const
{
    const long b=Bucket(k);
    if (b<0) return;
    for (long e=itsStart[size_t(b)]; e<itsStart[size_t(b)+1]; ++e)
    {
        const rvec3_t& p=itsSorted[size_t(e)];
        const long     i=itsIdx[size_t(e)];
        const double dx=p.x-r.x, dy=p.y-r.y, dz=p.z-r.z, d2=dx*dx+dy*dy+dz*dz;
        if (d2<bestD2 || (d2==bestD2 && (best<0 || i<best))) {best=i; bestD2=d2;}
    }
}

long PointIndex::Find(const rvec3_t& r) const
{
    // The CENTRE bucket first (TorusIndex::Find says why): an invariant set's image lands ~1e-15 from a point, almost always in the
    // query's own bucket, and a neighbour can hold a nearer point only when the best so far is farther than r is from that bucket's faces.
    const Key c=KeyOf(r);
    long best=-1; double bestD2=itsTol*itsTol;
    Scan(c, r, best, bestD2);
    if (best>=0)
    {
        auto face=[&](double x){const double u=x/itsEdge-std::floor(x/itsEdge); return std::min(u, 1.0-u)*itsEdge;};
        const double f=std::min({face(r.x), face(r.y), face(r.z)});
        if (bestD2<f*f) return best;
    }
    for (long long dx=-1; dx<=1; ++dx)
    for (long long dy=-1; dy<=1; ++dy)
    for (long long dz=-1; dz<=1; ++dz)
        if (dx || dy || dz) Scan({c.x+dx, c.y+dy, c.z+dz}, r, best, bestD2);
    return best;
}

} //namespace
