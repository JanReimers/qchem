// File: Symmetry/Lattice_3D/Imp/Fold.C  Orbit-fold implementation.
module qchem.Symmetry.Lattice_3D.Fold;
import std.compat;

namespace qchem::Symmetry::Lattice_3D
{

//---------------------------------------------------------------------------------------
//  The shared orbit-closure engine.  apply(o,i) returns the raw index of ops[o] acting on
//  point i, or -1 when the image is not in the set (that op is skipped for that point).
//  BFS to a fixpoint because the applicable op subset need not be a subgroup.  Seeds scan
//  in raw order, so each representative is the lowest raw index of its star -- the
//  ReduceToIBZ convention, preserved bit-identically.
//
template <class F> static Fold FoldByAction(int n, int nops, const F& apply)
{
    Fold f;
    f.owner.assign(n, -1);
    for (int seed = 0; seed < n; ++seed)
    {
        if (f.owner[seed] != -1) continue;

        // Orbit closure; a member discovered DIRECTLY from the seed (q==0) records its edge op on the
        // spot -- for a group action that is every member (the o-ascending scan gives the minimal op
        // index, identical to the fallback search below), so the per-member op search only runs for
        // members reachable solely by composition (non-closed hand-made op subsets).
        std::vector<int> orbit{seed};
        std::vector<int> edge{-1};
        std::vector<int> stab;   // the ops fixing the seed (the representative): what a vector star average projects with
        for (size_t q = 0; q < orbit.size(); ++q)
            for (int o = 0; o < nops; ++o)
            {
                int img = apply(o, orbit[q]);
                if (img < 0) continue;
                if (q == 0 && img == seed) stab.push_back(o);
                bool seen = false;
                for (int l : orbit) if (l == img) { seen = true; break; }
                if (!seen) { orbit.push_back(img); edge.push_back(q == 0 ? o : -1); }
            }

        int rep = int(f.repRaw.size());
        f.repRaw.push_back(seed);
        f.starSize.push_back(int(orbit.size()));

        std::vector<std::pair<int,int>> edges;
        edges.reserve(orbit.size());
        for (size_t q = 0; q < orbit.size(); ++q)
        {
            int m = orbit[q];
            f.owner[m] = rep;
            int opIdx = edge[q];
            if (opIdx < 0)    // the rep itself, or a composition-only member: search (may stay -1)
                for (int o = 0; o < nops; ++o)
                    if (apply(o, seed) == m) { opIdx = o; break; }
            edges.emplace_back(m, opIdx);
        }
        f.members.push_back(std::move(edges));
        f.stab.push_back(std::move(stab));
    }
    return f;
}

//---------------------------------------------------------------------------------------
//  Grid path ({k},{G} grids): exact integer permutation of the periodic grid.
//
static int LinearIndex(const ivec3_t& i, const ivec3_t& N)
{
    return (i.x * N.y + i.y) * N.z + i.z;
}

//---------------------------------------------------------------------------------------
//  THE MESH-SYMMETRY SUBGROUP -- the fix for KP-0 (2026-09-09; doc/OpenWork.md item 1).
//
//  A grid point is k=(i+s)/N COMPONENTWISE, so a reciprocal op U acts on the INDEX lattice not as
//  U but as the CONJUGATED matrix M = D U D^{-1} with D=diag(N):
//      i'_a + s_a = N_a sum_b U_ab (i_b+s_b)/N_b   =>   i' = M(i+s) - s,   M_ab = N_a U_ab / N_b.
//  For an ISOTROPIC mesh M==U and the distinction is invisible, which is why folding 4x4x4 grids
//  was right for a year while 2x1x1 was silently wrong.
//
//  ⛔ WHAT WENT WRONG, AND WHY THE OLD CODE COULD NOT SEE IT.  The old action applied U to the index
//  vector and then reduced mod N.  On an ANISOTROPIC mesh U is not a symmetry of the mesh at all --
//  the cubic ops permute axes, and the 2x1x1 grid is not axis-symmetric -- but the mod-N reduction
//  hides that by mapping the stray image back onto a grid point anyway.  The action is then NOT A
//  BIJECTION, so the BFS "orbits" OVERLAP: on Si 2x1x1 an axis-swapping op sent i=(1,0,0) to (0,1,0)
//  -> mod (2,1,1) -> (0,0,0), while nothing sent (0,0,0) back.  Star sizes came out 1 and 2 on a
//  2-POINT grid, Sum(w)=3/2, and every BZ-summed quantity scaled by 1.5 -- the run carried 12
//  electrons where Si has 8 (`GPW_SCF.SiliconMultiKPlumbing`).
//
//  ⇒ AN OP IS EITHER A MESH SYMMETRY OR IT IS NOT, AND THAT IS A PROPERTY OF THE OP, NOT OF THE
//  POINT (doc/Pins.md pin 13).  M integral makes it one: det M = det U = +-1, so an integral M is
//  unimodular over Z and i -> M(i+s)-s mod N is a genuine PERMUTATION of the grid (well defined mod N
//  because M D = D U with U integral).  The shift adds one more per-op condition, (M-I)s integral, which is what makes
//  i' integral for every i.  Ops failing either test are skipped WHOLESALE: the IBZ is then reduced
//  under the mesh-symmetry SUBGROUP, which folds less but never wrong -- the same doctrine as the
//  symmorphic-only guard in `SpaceGroup::ReciprocalPointOps`.
//
struct GridOp
{
    bool valid=false;    //!< Does this op map the SHIFTED mesh onto itself?  If not, it is skipped.
    long M[3][3]{};      //!< \f$D U D^{-1}\f$, integral and unimodular when \c valid.
    long b[3]{};         //!< \f$(M-I)s\f$, integral when \c valid; the action is \f$i'=Mi+b \bmod N\f$.
};

static GridOp MakeGridOp(const Matrix3D<double>& U, const ivec3_t& N, const rvec3_t& shift)
{
    const int    n[3]={N.x,N.y,N.z};
    const double s[3]={shift.x,shift.y,shift.z};
    GridOp g;
    for (int a=0;a<3;++a)
    for (int c=0;c<3;++c)
    {
        const double m =double(n[a])*U(a+1,c+1)/double(n[c]);   // (D U D^{-1})_ac
        const long   im=lround(m);
        if (fabs(m-double(im))>1e-6) return g;                  // U does not map this MESH onto itself
        g.M[a][c]=im;
    }
    for (int a=0;a<3;++a)                                       // b = (M-I)s must be integral too
    {
        double v=-s[a];
        for (int c=0;c<3;++c) v+=double(g.M[a][c])*s[c];
        const long iv=lround(v);
        if (fabs(v-double(iv))>1e-6) return g;                  // the SHIFTED mesh is not invariant
        g.b[a]=iv;
    }
    g.valid=true;
    return g;
}

bool MapsMeshOntoItself(const Matrix3D<double>& U, const ivec3_t& N, const rvec3_t& shift)
{
    return MakeGridOp(U,N,shift).valid;
}

Fold FoldGrid(const ivec3_t& N, const rvec3_t& shift, const std::vector<SymOp>& ops)
{
    const int Ntot = N.x * N.y * N.z;
    std::vector<ivec3_t> pts;
    pts.reserve(Ntot);
    for (int ix = 0; ix < N.x; ++ix)          // KMesh raw order: ix outer, iz inner
    for (int iy = 0; iy < N.y; ++iy)
    for (int iz = 0; iz < N.z; ++iz)
        pts.push_back(ivec3_t(ix, iy, iz));

    std::vector<GridOp> gops;                 // ONCE per op, not once per (op,point): the test is
    gops.reserve(ops.size());                 // point-independent, and the action is then pure integer
    for (const auto& op : ops) gops.push_back(MakeGridOp(op.W, N, shift));

    const int n[3]={N.x,N.y,N.z};
    auto apply = [&](int o, int i) -> int
    {
        const GridOp& g=gops[o];
        if (!g.valid) return -1;
        const long p[3]={pts[i].x, pts[i].y, pts[i].z};
        int r[3];
        for (int a=0;a<3;++a)
        {
            long v=g.b[a];
            for (int c=0;c<3;++c) v+=g.M[a][c]*p[c];
            r[a]=int(((v % n[a]) + n[a]) % n[a]);
        }
        return LinearIndex(ivec3_t(r[0],r[1],r[2]), N);
    };
    return FoldByAction(Ntot, int(ops.size()), apply);
}

//---------------------------------------------------------------------------------------
//  Explicit G-list path: exact integer arithmetic, images matched by index lookup.
//
Fold FoldGVectors(const std::vector<ivec3_t>& ms, const std::vector<SymOp>& ops)
{
    const int n = int(ms.size());
    std::map<std::array<int,3>, int> index;
    for (int i = 0; i < n; ++i) index[{ms[i].x, ms[i].y, ms[i].z}] = i;

    auto apply = [&](int o, int i) -> int
    {
        rvec3_t im = ops[o].W * rvec3_t(double(ms[i].x), double(ms[i].y), double(ms[i].z));
        std::array<int,3> key;
        double t[3] = {im.x, im.y, im.z};
        for (int c = 0; c < 3; ++c)
        {
            long ii = lround(t[c]);
            if (fabs(t[c] - double(ii)) > 1e-6) return -1;   // non-integer image: not a G-index map
            key[c] = int(ii);
        }
        auto it = index.find(key);
        return it == index.end() ? -1 : it->second;
    };
    return FoldByAction(n, int(ops.size()), apply);
}

//---------------------------------------------------------------------------------------
//  Tolerance path ({r}/Becke): r -> W r + tau, images matched within Euclidean tol via a
//  sorted-by-x window search.
//
PointIndex::PointIndex(const std::vector<rvec3_t>& pts, double tol)
    : itsPts(pts), itsTol(tol), itsEdge(2.0*tol)
{
    if (!(tol>0.0)) throw std::invalid_argument("Symmetry::Lattice_3D::PointIndex: the tolerance must be positive");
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
        throw std::length_error("Symmetry::Lattice_3D::PointIndex: more buckets than the slot table's int can name");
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

Fold FoldPoints(const std::vector<rvec3_t>& pts, const std::vector<SymOp>& ops, double tol)
{
    const PointIndex index(pts, tol);   // the NEAREST point within tol (TorusIndex::Find says why)
    auto apply = [&](int o, int i) -> int {return int(index.Find(ops[o].W * pts[i] + ops[o].tau));};
    return FoldByAction(int(pts.size()), int(ops.size()), apply);
}

Fold FoldByImages(const std::vector<int>& image, size_t n, size_t nops)
{
    if (image.size()!=n*nops)
        throw std::invalid_argument("FoldByImages: the image table holds "+std::to_string(image.size())+" entries, not n x nops = "
                                    +std::to_string(n)+" x "+std::to_string(nops));
    for (int j : image)
        if (j<-1 || j>=long(n)) throw std::invalid_argument("FoldByImages: an image index "+std::to_string(j)+" outside [-1, "+std::to_string(n)+")");
    auto apply = [&](int o, int i) -> int {return image[size_t(o)*n+size_t(i)];};
    return FoldByAction(int(n), int(nops), apply);
}

//---------------------------------------------------------------------------------------
//  Torus path (periodic {r}/Becke meshes): fractional coordinates matched modulo the lattice,
//  via a uniform bucket index (real meshes are 1e4-1e5 points x 48 ops -- lookups must be
//  sublinear; buckets wrap, so the boundary needs no special casing).
//
static double Wrap01(double x) {double r = x - floor(x); return r < 1.0 ? r : 0.0;}

static double TorusDelta(double a, double b)   // distance of two wrapped coords on the unit circle
{
    double d = fabs(a - b);
    return d <= 0.5 ? d : 1.0 - d;
}

class TorusIndex
{
public:
    TorusIndex(const std::vector<rvec3_t>& wrapped, double tol)
        : itsPts(wrapped), itsTol(tol)
    {
        // ★ THE GRID IS AS FINE AS THE TOLERANCE ALLOWS, NOT A CONSTANT 64 (2026-09-06,
        // doc/ParallelAndOraclePlan.md 1.1(b)).  The ONLY correctness constraint is that a bucket edge
        // exceed 2*tol, so the 3x3x3 neighbourhood is guaranteed to contain every point within tol; the
        // old code started at 64 and only ever SHRANK, so with the mesh tolerance (1e-8) the shrink loop
        // never ran and every mesh was indexed on a 64^3 grid.
        //
        // WHY THAT WAS SLOW, AND WHY "average occupancy" HID IT: on the MnO Becke mesh 64^3 = 262144
        // buckets hold 97256 points -- 0.37 per bucket ON AVERAGE, which looks ideal and is meaningless.
        // An atom-centred radial mesh is CLUSTERED: the inner RadialSpheres put thousands of points inside one
        // bucket-edge of a nucleus, so every query near a nucleus scanned thousands of candidates, and
        // there are (points x ops) queries.  MEASURED: 9.5 s per fold on MnO, 19 s per Hamiltonian (two
        // folds), 38 s of a 121 s run.  The buckets are a SPARSE unordered_map, so a far finer grid costs
        // no memory it does not use -- at most one bucket per point.
        itsNb = 1;
        while (itsNb < kMaxNb && 1.0/(2*itsNb) > 2.0*tol) itsNb *= 2;   // finest edge still > 2*tol
        itsBuckets.reserve(itsPts.size()*2);
        for (int i = 0; i < int(itsPts.size()); ++i)
            itsBuckets[Key(itsPts[i])].push_back(i);
    }

    //! Index of the mesh point NEAREST \a f within tol (torus metric), or -1.
    //!
    //! ⛔ NEAREST, NOT FIRST (2026-11-01, the RelChecked O2Box abort at Fold.C's SymmetrizeValuesSigned).  tol is
    //! an ABSOLUTE fractional tolerance, and an atom-centred mesh's innermost RadialSpheres put DISTINCT points closer
    //! than it: on the O2 box (16 bohr cell) the r~5e-4 bohr RadialSphere holds a mirror pair across y=z only 1.2e-7 bohr
    //! (7.5e-9 fractional) apart.  First-hit matching sent the IDENTITY op of one onto its twin, so the fold
    //! built 9-member orbits under a 16-op group and left the rep with no mapping op -- wrong orbits that an
    //! NDEBUG sweep star-averaged through silently.  An invariant mesh's true image sits ~1e-15 away, so the
    //! nearest candidate is the right one whatever tol is.
    int Find(const rvec3_t& f) const
    {
        int bx = Bucket(f.x), by = Bucket(f.y), bz = Bucket(f.z);
        // THE CENTRE BUCKET FIRST.  These meshes are op-INVARIANT by construction, so W*p+tau is another
        // mesh point to ~1e-15 -- far inside tol -- and the query lands in the query point's OWN bucket
        // essentially every time.  Probing it alone turns the common case from 27 hash lookups into 1: a
        // neighbour bucket can only hold a NEARER point if the best so far is farther than f is from the
        // centre bucket's nearest face, and only then is the full neighbourhood scanned.
        int best = -1; double bestD2 = itsTol*itsTol;
        Scan(Key(bx, by, bz), f, best, bestD2);
        if (best >= 0)
        {
            const double face = std::min({FaceDistance(f.x), FaceDistance(f.y), FaceDistance(f.z)});
            if (bestD2 < face*face) return best;
        }
        for (int dx = -1; dx <= 1; ++dx)
        for (int dy = -1; dy <= 1; ++dy)
        for (int dz = -1; dz <= 1; ++dz)
        {
            if (!dx && !dy && !dz) continue;                            // already probed, above
            Scan(Key((bx+dx+itsNb)%itsNb, (by+dy+itsNb)%itsNb, (bz+dz+itsNb)%itsNb), f, best, bestD2);
        }
        return best;
    }

private:
    //! 2^20 buckets per axis: Key stays inside int64 (2^60) and no real mesh resolves finer.
    static constexpr int kMaxNb = 1<<20;

    //! Update (\a best, \a bestD2) with the points of bucket \a key nearer \a f.  (Split out of Find so the
    //! centre bucket can be probed on its own without duplicating the distance test.)
    void Scan(long long key, const rvec3_t& f, int& best, double& bestD2) const
    {
        auto it = itsBuckets.find(key);
        if (it == itsBuckets.end()) return;
        for (int i : it->second)
        {
            const rvec3_t& p = itsPts[i];
            double ex = TorusDelta(p.x, f.x), ey = TorusDelta(p.y, f.y), ez = TorusDelta(p.z, f.z);
            const double d2 = ex*ex + ey*ey + ez*ez;
            if (d2 < bestD2 || (best < 0 && d2 <= bestD2)) { best = i; bestD2 = d2; }   // ties keep the first
        }
    }
    //! Distance of the wrapped coordinate \a x to the nearer face of its bucket (fractional units).
    double FaceDistance(double x) const
    {
        const double u = Wrap01(x)*itsNb, du = u - floor(u);
        return std::min(du, 1.0 - du)/itsNb;
    }
    int       Bucket(double x) const {return int(Wrap01(x)*itsNb) % itsNb;}
    long long Key(int bx, int by, int bz) const {return (static_cast<long long>(bx)*itsNb + by)*itsNb + bz;}
    long long Key(const rvec3_t& p) const {return Key(Bucket(p.x), Bucket(p.y), Bucket(p.z));}

    const std::vector<rvec3_t>& itsPts;
    double itsTol;
    int    itsNb;
    //! \brief A MIXING hash for the bucket key (lane A 2026-12-19).  std::hash<long long> is the identity under libc++, and a RASTER's points
    //! sit on exact multiples of 1/N, so their keys are multiples of a large power of two (Nb/N per axis): with a power-of-two bucket
    //! table they all fell into a handful of buckets.  MEASURED: the site partition's orbit fold of diamond's 16^3 raster x 48 ops, 48 s
    //! to count the unmapped images and 51 s to fold (0.25 ms per lookup).  A mesh's irregular coordinates never showed it.  splitmix64's
    //! finaliser: a bijection on 64 bits, so equal keys stay equal and the index's answers are unchanged.
    struct KeyHash
    {
        size_t operator()(long long k) const
        {
            uint64_t z=static_cast<uint64_t>(k)+0x9e3779b97f4a7c15ull;
            z=(z^(z>>30))*0xbf58476d1ce4e5b9ull;
            z=(z^(z>>27))*0x94d049bb133111ebull;
            return static_cast<size_t>(z^(z>>31));
        }
    };
    std::unordered_map<long long, std::vector<int>, KeyHash> itsBuckets;
};

Fold FoldPointsPeriodic(const std::vector<rvec3_t>& pts, const std::vector<SymOp>& ops, double tol)
{
    const int n = int(pts.size());
    std::vector<rvec3_t> wrapped;
    wrapped.reserve(n);
    for (const auto& p : pts) wrapped.push_back(rvec3_t(Wrap01(p.x), Wrap01(p.y), Wrap01(p.z)));
    TorusIndex index(wrapped, tol);

    auto apply = [&](int o, int i) -> int
    {
        rvec3_t img = ops[o].W * wrapped[i] + ops[o].tau;
        return index.Find(rvec3_t(Wrap01(img.x), Wrap01(img.y), Wrap01(img.z)));
    };
    return FoldByAction(n, int(ops.size()), apply);
}

std::vector<int> CountUnmappedPeriodic(const std::vector<rvec3_t>& pts,
                                       const std::vector<SymOp>& ops, double tol)
{
    std::vector<rvec3_t> wrapped;
    wrapped.reserve(pts.size());
    for (const auto& p : pts) wrapped.push_back(rvec3_t(Wrap01(p.x), Wrap01(p.y), Wrap01(p.z)));
    TorusIndex index(wrapped, tol);

    std::vector<int> bad(ops.size(), 0);
    for (size_t o = 0; o < ops.size(); ++o)
        for (const auto& f : wrapped)
        {
            rvec3_t img = ops[o].W * f + ops[o].tau;
            if (index.Find(rvec3_t(Wrap01(img.x), Wrap01(img.y), Wrap01(img.z))) < 0) ++bad[o];
        }
    return bad;
}

// The odd-field fixed-point audit (S2): a point some Flip op maps onto itself.  No point-set index
// needed -- the question is per point, against its OWN image (torus metric).
std::vector<char> FlipFixedPointsPeriodic(const std::vector<rvec3_t>& pts,
                                          const std::vector<SymOp>& ops, double tol)
{
    std::vector<char> fixed(pts.size(), 0);
    for (size_t i = 0; i < pts.size(); ++i)
    {
        const rvec3_t f(Wrap01(pts[i].x), Wrap01(pts[i].y), Wrap01(pts[i].z));
        for (const auto& op : ops)
        {
            if (op.sigma != SpinAction::Flip) continue;
            rvec3_t g = op.W * f + op.tau;
            double ex = TorusDelta(Wrap01(g.x), f.x), ey = TorusDelta(Wrap01(g.y), f.y),
                   ez = TorusDelta(Wrap01(g.z), f.z);
            if (ex*ex + ey*ey + ez*ez <= tol*tol) { fixed[i] = 1; break; }
        }
    }
    return fixed;
}

//---------------------------------------------------------------------------------------
//  CLOSURE -- the property every star-average assumes and nothing checked (rationale on the
//  declaration).  Composition is {W1|t1}{W2|t2} = {W1 W2 | W1 t2 + t1}, tau compared mod 1, and sigma
//  multiplying as +-1 so a Shubnikov set must close in sigma as well as in space.
namespace {
bool SameOp(const SymOp& a, const SymOp& b, double tol)
{
    for (int r=1;r<=3;r++) for (int c=1;c<=3;c++) if (fabs(a.W(r,c)-b.W(r,c))>tol) return false;
    if (a.sigma!=b.sigma) return false;
    const double dx=TorusDelta(Wrap01(a.tau.x),Wrap01(b.tau.x));   // tau is periodic: 0 and 1 are the same
    const double dy=TorusDelta(Wrap01(a.tau.y),Wrap01(b.tau.y));
    const double dz=TorusDelta(Wrap01(a.tau.z),Wrap01(b.tau.z));
    return dx<=tol && dy<=tol && dz<=tol;
}
} // anon

bool IsClosedGroup(const std::vector<SymOp>& ops, double tol)
{
    for (const auto& p : ops)
    for (const auto& q : ops)
    {
        SymOp prod;
        prod.W     = p.W*q.W;
        const rvec3_t t = p.W*q.tau;
        prod.tau   = rvec3_t(t.x+p.tau.x, t.y+p.tau.y, t.z+p.tau.z);
        // Flip o Flip = None: sigma is a sign, so the product carries a flip iff exactly one factor does.
        prod.sigma = (p.sigma==q.sigma) ? SpinAction::None : SpinAction::Flip;
        bool found=false;
        for (const auto& r : ops) if (SameOp(prod,r,tol)) {found=true; break;}
        if (!found) return false;
    }
    return true;
}

void RequireClosedGroup(const std::vector<SymOp>& ops, const char* who, double tol)
{
    if (ops.empty() || IsClosedGroup(ops, tol)) return;
    throw std::runtime_error(std::string(who)+": the op set being IMPOSED is not closed under composition "
        "-- it is not a group, so the star-average built from it is not a projector and it will corrupt the "
        "density silently.  The known cause is a NON-PRIMITIVE cell (a supercell): SpaceGroup::Detect "
        "assumes one tau coset per W, but on an N-fold non-primitive cell tau is defined only modulo the "
        "internal translations, so per-W representatives need not compose.  See doc/SymmetryUpgradePlan.md "
        "\"SUPERCELLS\".  Workaround until that is fixed: run without imposition.");
}

} // namespace
