// File: Symmetry/Lattice_3D/Internal/Imp/Fold.C  Orbit-fold implementation.
module qchem.Symmetry.Lattice_3D.Internal.Fold;
import std.compat;
import qchem.Symmetry.PointIndex;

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
                if (!seen && f.owner[img] != -1)
                    throw std::invalid_argument("Fold: point "+std::to_string(orbit[q])+" maps onto point "+std::to_string(img)+", whose own orbit "
                        "does not reach back: an operation's inverse is missing, so the orbits do not partition the points");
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
        const double m =double(n[a])*U(a,c)/double(n[c]);   // (D U D^{-1})_ac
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
//  Points in space: r -> W r + tau, and the image is the nearest point within tol.
//
Fold FoldPoints(const std::vector<rvec3_t>& pts, const std::vector<SymOp>& ops, double tol, bool periodic)
{
    const PointIndex index(pts, tol, periodic);
    auto apply = [&](int o, int i) {return int(index.Find(ops[o].W * pts[i] + ops[o].tau));};
    return FoldByAction(int(pts.size()), int(ops.size()), apply);
}

std::vector<int> CountUnmapped(const std::vector<rvec3_t>& pts, const std::vector<SymOp>& ops, double tol, bool periodic)
{
    const PointIndex index(pts, tol, periodic);
    std::vector<int> bad(ops.size(), 0);
    for (size_t o = 0; o < ops.size(); ++o)
        for (const rvec3_t& p : pts) if (index.Find(ops[o].W * p + ops[o].tau) < 0) ++bad[o];
    return bad;
}

} // namespace
