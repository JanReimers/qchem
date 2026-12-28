// File: Structure/Lattice_3D/Imp/SymmetrizeMesh.C  Symmetry folding of quadrature meshes: the bodies (the interface,
// Lattice_3D/SymmetrizeMesh.C, holds the declarations and the toolkit's description).
module qchem.SymmetrizeMesh;
import std.compat;
import qchem.Constants;   // Pi
import qchem.Diagnostics;                     // the ONE diagnostics registry (D-ENV)
import qchem.Parallel;                        // InnerThreads: the moment-system loops below are threaded, bit-identically

//-----------------------------------------------------------------------------------------------
//  Module-private helpers + the definitions.
//
namespace qchem
{

static double Wrap01(double x) {double r = x - floor(x); return r < 1.0 ? r : 0.0;}

//! Cartesian mesh points -> wrapped fractional coordinates (f = A^{-1} r).
static std::vector<rvec3_t> Fractional(const qcMesh::Mesh& m, const Matrix3D<double>& A)
{
    const Matrix3D<double> Ainv = Invert(A);
    std::vector<rvec3_t> f;
    f.reserve(m.size());
    for (size_t i = 0; i < m.size(); ++i)   // indexed: Blaze iterator ops are not visible cross-module
    {
        rvec3_t x = Ainv * m.Points()[i];
        f.push_back(rvec3_t(Wrap01(x.x), Wrap01(x.y), Wrap01(x.z)));
    }
    return f;
}

static std::vector<SL::SymOp> OpsOf(const SL::SpaceGroup& sg)
{
    std::vector<SL::SymOp> ops;
    ops.reserve(sg.Ops().size());
    for (const auto& op : sg.Ops()) ops.push_back({op.W, op.tau});
    return ops;
}

SL::Fold FoldMesh(const qcMesh::Mesh& m, const Matrix3D<double>& A,
                         const std::vector<SL::SymOp>& ops, double tol)
{
    return SL::FoldPointsPeriodic(Fractional(m, A), ops, tol);
}

qcMesh::Mesh Symmetrize(const qcMesh::Mesh& m, const Matrix3D<double>& A,
                               const std::vector<SL::SymOp>& ops, double tol)
{
    SL::Fold f = FoldMesh(m, A, ops, tol);
    rvec3vec_t pts(f.Reps());
    rvec_t     w(f.Reps());
    for (size_t r = 0; r < f.Reps(); ++r)
    {
        pts[r] = m.Points()[f.repRaw[r]];            // the representative keeps its ORIGINAL Cartesian point
        double s = 0.0;
        for (auto [mi, o] : f.members[r]) s += m.Weights()[mi];
        w[r] = s;                                    // summed member weights: exact for a symmetric integrand
    }
    return qcMesh::Mesh(std::move(pts), std::move(w));
}

std::vector<int> UnmatchedCounts(const qcMesh::Mesh& m, const Matrix3D<double>& A,
                                        const std::vector<SL::SymOp>& ops, double tol)
{
    return SL::CountUnmappedPeriodic(Fractional(m, A), ops, tol);
}

//  MakeInvariant's growing point set needs a torus-metric merge with sublinear lookup: a uniform
//  bucket hash on the wrapped fractional cube (buckets wrap, edge > 2*tol so a query only visits
//  the 3x3x3 neighbourhood).
class MergeIndex
{
public:
    MergeIndex(double tol) : itsTol(tol)
    {
        itsNb = 64;
        while (itsNb > 1 && 1.0/itsNb <= 2.0*tol) itsNb /= 2;
    }
    int Find(const std::vector<rvec3_t>& pts, const rvec3_t& q) const
    {
        int bx = Bucket(q.x), by = Bucket(q.y), bz = Bucket(q.z);
        for (int dx = -1; dx <= 1; ++dx)
        for (int dy = -1; dy <= 1; ++dy)
        for (int dz = -1; dz <= 1; ++dz)
        {
            auto it = itsBuckets.find(Key((bx+dx+itsNb)%itsNb, (by+dy+itsNb)%itsNb, (bz+dz+itsNb)%itsNb));
            if (it == itsBuckets.end()) continue;
            for (int i : it->second)
            {
                double ex = Delta(pts[i].x, q.x), ey = Delta(pts[i].y, q.y), ez = Delta(pts[i].z, q.z);
                if (ex*ex + ey*ey + ez*ez <= itsTol*itsTol) return i;
            }
        }
        return -1;
    }
    void Insert(const rvec3_t& p, int idx) {itsBuckets[Key(Bucket(p.x), Bucket(p.y), Bucket(p.z))].push_back(idx);}

private:
    static double Delta(double a, double b) {double d = fabs(a - b); return d <= 0.5 ? d : 1.0 - d;}
    int       Bucket(double x) const {return int(Wrap01(x)*itsNb) % itsNb;}
    long long Key(int bx, int by, int bz) const {return (static_cast<long long>(bx)*itsNb + by)*itsNb + bz;}

    double itsTol;
    int    itsNb;
    std::unordered_map<long long, std::vector<int>> itsBuckets;
};

qcMesh::Mesh MakeInvariant(const qcMesh::Mesh& m, const Matrix3D<double>& A,
                                  const std::vector<SL::SymOp>& ops, double tol)
{
    const double wScale = 1.0/double(ops.size());

    std::vector<rvec3_t> outF;      // wrapped fractional points of the growing invariant mesh
    std::vector<double>  outW;
    MergeIndex           index(tol);

    std::vector<rvec3_t> f = Fractional(m, A);
    for (size_t i = 0; i < f.size(); ++i)
        for (const auto& op : ops)
        {
            rvec3_t img = op.W * f[i] + op.tau;
            img = rvec3_t(Wrap01(img.x), Wrap01(img.y), Wrap01(img.z));
            int j = index.Find(outF, img);
            if (j >= 0) outW[j] += wScale*m.Weights()[i];
            else
            {
                index.Insert(img, int(outF.size()));
                outF.push_back(img);
                outW.push_back(wScale*m.Weights()[i]);
            }
        }

    rvec3vec_t pts(outF.size());
    rvec_t     w(outW.size());
    for (size_t i = 0; i < outF.size(); ++i) { pts[i] = A * outF[i]; w[i] = outW[i]; }
    return qcMesh::Mesh(std::move(pts), std::move(w));
}

SL::Fold FoldMesh(const qcMesh::Mesh& m, const SL::SpaceGroup& sg, double tol)
    {return FoldMesh(m, sg.CellMatrix(), OpsOf(sg), tol);}
qcMesh::Mesh Symmetrize(const qcMesh::Mesh& m, const SL::SpaceGroup& sg, double tol)
    {return Symmetrize(m, sg.CellMatrix(), OpsOf(sg), tol);}
std::vector<int> UnmatchedCounts(const qcMesh::Mesh& m, const SL::SpaceGroup& sg, double tol)
    {return UnmatchedCounts(m, sg.CellMatrix(), OpsOf(sg), tol);}
qcMesh::Mesh MakeInvariant(const qcMesh::Mesh& m, const SL::SpaceGroup& sg, double tol)
    {return MakeInvariant(m, sg.CellMatrix(), OpsOf(sg), tol);}

//-----------------------------------------------------------------------------------------------
//  MakeInvariantAngularMesh (§6a W2): generic-orbit invariant angular quadrature.
//

//! All (L+1)^2 ORTHONORMAL real spherical harmonics at unit vector \a n, packed l-major
//! (l=0..L; within l: m=0, then (cos,sin) pairs m=1..l).  Standard stable normalized
//! associated-Legendre recurrences (good far beyond L=30).
static void EvalRealYlm(const rvec3_t& n, int L, std::vector<double>& out)
{
    const double ct = n.z;                                // cos(theta)
    const double st = sqrt(n.x*n.x + n.y*n.y);            // sin(theta) >= 0
    const double phi = atan2(n.y, n.x);

    // Pbar[m][l] built column-by-column in m; store flat as Pbar(l,m) -> p[l*(L+1)+m].
    std::vector<double> p((L+1)*(L+1), 0.0);
    p[0] = sqrt(1.0/(4.0*Pi));                            // Pbar_0^0
    for (int m = 1; m <= L; ++m)                          // diagonal: Pbar_m^m
        p[m*(L+1)+m] = -sqrt((2.0*m+1.0)/(2.0*m)) * st * p[(m-1)*(L+1)+(m-1)];
    for (int m = 0; m < L; ++m)                           // first off-diagonal: Pbar_{m+1}^m
        p[(m+1)*(L+1)+m] = sqrt(2.0*m+3.0) * ct * p[m*(L+1)+m];
    for (int m = 0; m <= L; ++m)                          // upward in l
        for (int l = m+2; l <= L; ++l)
        {
            const double a = sqrt((4.0*l*l-1.0)/(double(l)*l - double(m)*m));
            const double b = sqrt((double(l-1)*(l-1) - double(m)*m)/(4.0*double(l-1)*(l-1) - 1.0));
            p[l*(L+1)+m] = a*(ct*p[(l-1)*(L+1)+m] - b*p[(l-2)*(L+1)+m]);
        }

    out.assign((L+1)*(L+1), 0.0);
    size_t j = 0;
    const double r2 = sqrt(2.0);
    for (int l = 0; l <= L; ++l)
    {
        out[j++] = p[l*(L+1)];                            // m = 0
        for (int m = 1; m <= l; ++m)
        {
            out[j++] = r2 * p[l*(L+1)+m] * cos(m*phi);
            out[j++] = r2 * p[l*(L+1)+m] * sin(m*phi);
        }
    }
}

//! The axis of a (non-identity, non-inversion) orthogonal op: the eigenvector for eigenvalue +1
//! (proper rotation) / -1 (mirror or rotoreflection), i.e. a null vector of \f$R \mp I\f$ -- taken
//! as the largest cross product of two of its rows.  False for E and the inversion (no axis).
static bool OpAxis(const Matrix3D<double>& R, rvec3_t& axis)
{
    const double s = (Determinant(R) > 0) ? -1.0 : +1.0;
    Matrix3D<double> M = R;
    M(1,1) += s; M(2,2) += s; M(3,3) += s;
    rvec3_t r1(M(1,1),M(1,2),M(1,3)), r2(M(2,1),M(2,2),M(2,3)), r3(M(3,1),M(3,2),M(3,3));
    rvec3_t best = Cross(r1,r2);
    rvec3_t c    = Cross(r2,r3); if (c*c > best*best) best = c;
    c            = Cross(r3,r1); if (c*c > best*best) best = c;
    if (best*best < 1e-16) return false;
    axis = best*(1.0/sqrt(best*best));
    return true;
}

//! Lawson-Hanson NNLS on the angular moment system \f$A w = \sqrt{4\pi}\,e_{Y_{00}},\ w \ge 0\f$
//! (\a A row-major nY x K).  The entering column maximizes the gradient PER DIRECTION (\a cost =
//! orbit size), so cheap special orbits win over generic full-size orbits when comparable -- the
//! Lebedev-efficiency bias of the §6a mixed rule.  True when the sup-norm residual reaches \a tol;
//! the returned \a w is nonnegative with a sparse (<= #independent moment conditions) support.
//!
//! THE FACTORIZATION IS UPDATED, NEVER RE-FORMED (OpenWork §3, the LiCoO2 setup hang, 2026-11-29).  The passive-set normal equations
//! \f$G_{ab} = A_{:,P_a}\cdot A_{:,P_b}\f$ used to be rebuilt from A, and Cholesky-factored from scratch, at every solve: m^2 nY/2
//! multiply-adds through a stride-K column walk plus m^3/3 for the factor, per active-set step.  On a C3v site at L=53 (nY 2916, a pool of
//! ~1000 orbits, m ~ 500) the builder sat 2h20 in setup.  Now the Cholesky factor of \f$G + \delta I\f$ is held in passive-set order: an
//! entering column appends one row (m dot products against a contiguous K x nY copy of A, and one triangular solve, O(m nY + m^2)), a
//! dropped column deletes its row and is retriangularized by Givens rotations (O(m^2)), and each solve is two triangular sweeps.
//!
//! THE RIDGE \f$\delta\f$ is the rank-deficiency guard the re-forming solver applied as 1e-14 tr(G_P), a trace that grows with every
//! entering column and so cannot be carried by an updated factor.  It is FIXED for the solve at the same size class: 1e-14 x (the
//! expected support, nY / nOps ~ the invariant moment count) x the pool's largest column norm^2 -- the re-forming ridge at a full
//! support.  It sits ~12 decades below the moments, so it moves the rule by roundoff only; the Td/Oh fingerprints in SymmetrizeMeshUT
//! (taken from the re-forming solver) hold that.
//!
//! THREADED, BIT-IDENTICALLY (lane S, 2026-12-21; the LiCoO2 census's W2b bucket, 31 s on one core).  Every threaded loop computes
//! one independent entry into its own slot -- a residual row r_j (its P-sum in P order), a gradient g_k, a dot G_{P_a,k} -- and the
//! choices (the entering column, the factor's forward solve) are made SERIALLY over those slots in index order, exactly as before.
//! No reduction is partitioned, so the rule is the same bits at any thread count (gate SymmetrizeMesh.TheRuleIsBitIdenticalAcrossThreads).
//! \a At is the moment matrix column by column: At[k*nY + j] = sum over orbit k of Y_j.
static bool SolveNNLS(const std::vector<double>& At, int nY, int K, const std::vector<double>& cost,
                      std::vector<double>& w, double tol, int expectedSupport)
{
    const double b0 = sqrt(4.0*Pi);
    w.assign(K, 0.0);
    std::vector<int>    P;                                // passive (support) set
    std::vector<char>   inP(K, 0);
    std::vector<double> r(nY);
    const int nthreads = qchem::InnerThreads();

    auto col = [&](int k) {return &At[size_t(k)*nY];};
    auto dot = [&](int k, int l)
    {
        const double* a = col(k); const double* b = col(l);
        double s = 0.0;
        for (int j = 0; j < nY; ++j) s += a[j]*b[j];
        return s;
    };
    std::vector<double> slot(K);                          // one entry per column: a norm, a gradient or a dot, filled in parallel
    #pragma omp parallel for schedule(static) num_threads(nthreads)
    for (int k = 0; k < K; ++k) slot[k] = dot(k, k);
    double maxNorm2 = 0.0;
    for (int k = 0; k < K; ++k) maxNorm2 = std::max(maxNorm2, slot[k]);
    const double delta = 1e-14*double(std::max(expectedSupport, 1))*maxNorm2;

    // L: the lower Cholesky factor of G_P + delta I, rows in P order, stored row by row (row a holds a+1 entries).
    std::vector<std::vector<double>> L;
    auto append = [&](int k)                              // P has just had k pushed onto its end
    {
        const int m = int(L.size());
        std::vector<double> row(m+1);
        #pragma omp parallel for schedule(static) num_threads(nthreads) if (m > 16)
        for (int a = 0; a < m; ++a) slot[a] = dot(P[a], k);   // G_{P,k}: independent dots (m < K, so slot has room)
        for (int a = 0; a < m; ++a)                       // forward solve L l = G_{P,k}, serial
        {
            double v = slot[a];
            for (int c = 0; c < a; ++c) v -= L[a][c]*row[c];
            row[a] = v/L[a][a];
        }
        double d = dot(k, k) + delta;
        for (int c = 0; c < m; ++c) d -= row[c]*row[c];
        row[m] = sqrt(std::max(d, delta));                // a (numerically) dependent column keeps the ridge's pivot
        L.push_back(std::move(row));
    };
    auto remove = [&](int a)                              // delete passive entry a: drop its row, then rotate columns a.. back to triangular
    {
        L.erase(L.begin()+a);
        const int m = int(L.size());
        for (int i = a; i < m; ++i)                       // row i (old i+1) has one entry past the diagonal, at column i+1
        {
            const double x = L[i][i], y = L[i][i+1];
            const double h = std::hypot(x, y), c = h>0.0 ? x/h : 1.0, sn = h>0.0 ? y/h : 0.0;
            for (int t = i; t < m; ++t)                   // the rotation acts on columns (i, i+1) of every row from i down
            {
                const double u = L[t][i], v = L[t][i+1];
                L[t][i]   =  c*u + sn*v;
                L[t][i+1] = -sn*u + c*v;
            }
            L[i].pop_back();                              // column i+1 of row i is now zero
        }
    };
    auto solveP = [&]() -> std::vector<double>            // unconstrained LS on the passive set: L L^T z = A_P^T b
    {
        const int m = int(P.size());
        std::vector<double> z(m);
        for (int a = 0; a < m; ++a)                       // b is nonzero only on the Y00 row
        {
            double v = col(P[a])[0]*b0;
            for (int c = 0; c < a; ++c) v -= L[a][c]*z[c];
            z[a] = v/L[a][a];
        }
        for (int a = m-1; a >= 0; --a)
        {
            double v = z[a];
            for (int t = a+1; t < m; ++t) v -= L[t][a]*z[t];
            z[a] = v/L[a][a];
        }
        return z;
    };

    for (int iter = 0; iter < 3*K + 100; ++iter)
    {
        // Residual r = b - A w (drift-free recompute): each row j subtracts the passive columns in P order, so a block of rows per
        // thread gives every r_j the serial bits.
        constexpr int kRowBlock = 64;
        const int nRowBlocks = (nY + kRowBlock - 1)/kRowBlock;
        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (int blk = 0; blk < nRowBlocks; ++blk)
        {
            const int j0 = blk*kRowBlock, j1 = std::min(nY, j0 + kRowBlock);
            for (int j = j0; j < j1; ++j) r[j] = (j == 0) ? b0 : 0.0;
            for (int k : P)
            {
                const double* a = col(k);
                for (int j = j0; j < j1; ++j) r[j] -= a[j]*w[k];
            }
        }
        double rmax = 0.0;
        for (double x : r) rmax = std::max(rmax, fabs(x));
        if (rmax < tol) return true;

        #pragma omp parallel for schedule(static) num_threads(nthreads)
        for (int k = 0; k < K; ++k)                       // each free column's gradient (A^T r)_k, independently
        {
            if (inP[k]) continue;
            const double* a = col(k);
            double g = 0.0;
            for (int j = 0; j < nY; ++j) g += a[j]*r[j];
            slot[k] = g;
        }
        int jin = -1; double best = 0.0;                  // the entering column: chosen serially, first maximum in k order
        for (int k = 0; k < K; ++k)
        {
            if (inP[k]) continue;
            if (slot[k]/cost[k] > best) {best = slot[k]/cost[k]; jin = k;}
        }
        if (jin < 0) return false;                        // gradient exhausted: the pool is too small
        P.push_back(jin); inP[jin] = 1;
        append(jin);

        for (;;)                                          // inner: restore strict positivity on P
        {
            std::vector<double> z = solveP();
            double zmin = 1e300;
            for (double x : z) zmin = std::min(zmin, x);
            if (zmin > 0.0) {for (size_t a = 0; a < P.size(); ++a) w[P[a]] = z[a]; break;}
            double alpha = 1e300;                         // step to the first variable hitting zero
            for (size_t a = 0; a < P.size(); ++a)
                if (z[a] <= 0.0) alpha = std::min(alpha, w[P[a]]/(w[P[a]] - z[a]));
            for (size_t a = 0; a < P.size(); ++a) w[P[a]] += alpha*(z[a] - w[P[a]]);
            for (int a = int(P.size())-1; a >= 0; --a)    // drop from the back, so the factor's earlier rows keep their places
            {
                const int k = P[a];
                if (w[k] > 1e-14) continue;
                w[k] = 0.0; inP[k] = 0;
                P.erase(P.begin()+a);
                remove(a);
            }
            if (P.empty()) break;
        }
    }
    return false;
}

qcMesh::Mesh MakeInvariantAngularMesh(const std::vector<Matrix3D<double>>& ops, int L,
                                      const std::vector<rvec3_t>& avoid)
{
    auto rule=TryInvariantAngularMesh(ops, L, avoid);
    if (!rule) throw std::runtime_error(rule.Error());   // D5: a REAL error, not a bare assert (it returned an EMPTY mesh in Release)
    return rule.TakeValue();
}

Outcome<qcMesh::Mesh, std::string> TryInvariantAngularMesh(const std::vector<Matrix3D<double>>& ops, int L, const std::vector<rvec3_t>& avoid)
{
    const int    nG   = int(ops.size());
    const double dtol = 1e-9;                             // direction-coincidence tolerance
    const int    nY   = (L+1)*(L+1);

    // Deterministic generic seed pool: Fibonacci sphere (never lands on symmetry axes for
    // generic counts), scanned in order.
    auto seed = [](int i)
    {
        const double z   = 1.0 - 2.0*(i + 0.5)/1024.0;
        const double phi = i * (Pi*(3.0 - sqrt(5.0)));
        const double s   = sqrt(1.0 - z*z);
        return rvec3_t(s*cos(phi), s*sin(phi), z);
    };
    auto dist2 = [](const rvec3_t& a, const rvec3_t& b)
    { double dx=a.x-b.x, dy=a.y-b.y, dz=a.z-b.z; return dx*dx+dy*dy+dz*dz; };

    // The orbit of a candidate direction; empty when a member lands ON an avoided (bond) direction
    // (exact coincidence class: the site ops permute the bonds, so a hit is a hit to full precision).
    auto orbitOf = [&](const rvec3_t& d0) -> std::vector<rvec3_t>
    {
        std::vector<rvec3_t> orb;
        for (const auto& R : ops)
        {
            rvec3_t im = R*d0;
            bool dup = false;
            for (const auto& q : orb) if (dist2(im,q) < dtol*dtol) {dup = true; break;}
            if (!dup) orb.push_back(im);
        }
        for (const auto& m : orb)
            for (const auto& b : avoid)
                if (m*b > 1.0 - 1e-6) return {};
        return orb;
    };

    std::vector<std::vector<rvec3_t>> orbits;             // the accepted candidate pool, cheap-first
    auto tryAdd = [&](std::vector<rvec3_t> orb) -> bool   // reject empties and near-duplicate orbits
    {
        if (orb.empty()) return false;
        for (const auto& o : orbits)
            for (const auto& q : o)
                for (const auto& m : orb)
                    if (dist2(m,q) < 1e-8) return false;
        orbits.push_back(std::move(orb));
        return true;
    };

    // ---- THE MIXED RULE (§6a W2 refinement): special-orbit candidates first, smallest first. ----
    // (i) op axes (+-n: opposite special orbits are distinct without inversion -- e.g. T_d's bonded
    // vs anti-bond <111> tetrahedra, only one of which the avoid list kills);
    // (ii) mirror-plane directions (seeds projected into each mirror plane: |G|/2-size semi-special
    // orbits, steerable within the plane).
    {
        std::vector<std::vector<rvec3_t>> cand;
        for (const auto& R : ops)
        {
            rvec3_t n;
            if (!OpAxis(R, n)) continue;
            auto o = orbitOf(n);                          if (!o.empty()) cand.push_back(std::move(o));
            o      = orbitOf(rvec3_t(-n.x,-n.y,-n.z));    if (!o.empty()) cand.push_back(std::move(o));
            if (Determinant(R) < 0.0 && fabs(R(1,1)+R(2,2)+R(3,3) - 1.0) < 1e-9)
                for (int t = 0; t < 6; ++t)               // a mirror: a few in-plane candidates
                {
                    rvec3_t s = seed((t*401) & 1023);
                    rvec3_t v = s - n*(s*n);
                    if (v*v < 0.1) continue;              // seed too close to the normal
                    o = orbitOf(v*(1.0/sqrt(v*v)));
                    if (!o.empty()) cand.push_back(std::move(o));
                }
        }
        std::stable_sort(cand.begin(), cand.end(),
                         [](const auto& a, const auto& b) {return a.size() < b.size();});
        for (auto& o : cand) tryAdd(std::move(o));
    }
    const int nSpecial = int(orbits.size());

    // ---- Generic full-size orbits appended on demand. ----
    int nextSeed = 0;
    auto addGeneric = [&]() -> bool
    {
        for (; nextSeed < 1024; ++nextSeed)
        {
            // Stride the Fibonacci indices (401 coprime to 1024): consecutive CANDIDATES then jump
            // around the sphere, so early orbits cover it instead of clustering at the pole (which
            // left the moment system near-degenerate however many orbits were added).
            std::vector<rvec3_t> orb = orbitOf(seed((nextSeed*401) & 1023));
            if (int(orb.size()) != nG) continue;          // special direction: not generic, skip
            if (!tryAdd(std::move(orb))) continue;
            ++nextSeed;
            return true;
        }
        return false;
    };

    // Grow the pool from the invariant-subspace estimate and NNLS-solve until the moment conditions
    // are met (the solver guarantees nonnegativity; only the positive support is emitted).
    std::vector<double> w, Y;
    for (int K = std::max(nSpecial, 2*(nY/nG) + 8); ; K = 2*K)
    {
        while (int(orbits.size()) < K && addGeneric()) {}
        const int nOrb = int(orbits.size());

        // Column k: the sum of Ylm over orbit k (b: sqrt(4pi) on the Y00 row).  The columns are independent and each sums its members
        // in order, so they build threaded with the serial bits.
        std::vector<double> At(size_t(nOrb)*nY, 0.0), cost(nOrb);
        #pragma omp parallel for schedule(dynamic, 4) num_threads(qchem::InnerThreads()) private(Y)
        for (int k = 0; k < nOrb; ++k)
        {
            cost[k] = double(orbits[k].size());
            double* a = &At[size_t(k)*nY];
            for (const auto& m : orbits[k])
            {
                EvalRealYlm(m, L, Y);
                for (int j = 0; j < nY; ++j) a[j] += Y[j];
            }
        }
        const bool ok = SolveNNLS(At, nY, nOrb, cost, w, 1e-9, nY/nG);
        if (qchem::Diagnostics::Enabled("angmesh_debug"))
        {
            int    sup = 0; size_t nd = 0;
            for (int k = 0; k < nOrb; ++k) if (w[k] > 0.0) {++sup; nd += orbits[k].size();}
            printf("[angmesh] pool=%d (special %d) nnls=%s support=%d dirs=%zu\n",
                   nOrb, nSpecial, ok ? "ok" : "FAIL", sup, nd);
        }
        if (ok)
        {
            size_t n = 0;                                 // flatten: every member carries its orbit weight
            for (int k = 0; k < nOrb; ++k) if (w[k] > 0.0) n += orbits[k].size();
            rvec3vec_t P(n);
            rvec_t     W(n);
            size_t i = 0;
            for (int k = 0; k < nOrb; ++k)
            {
                if (w[k] <= 0.0) continue;
                for (const auto& m : orbits[k]) {P[i] = m; W[i] = w[k]; ++i;}
            }
            return Outcome<qcMesh::Mesh, std::string>::Ok(qcMesh::Mesh(std::move(P), std::move(W)));
        }
        if (nOrb < K) break;                              // seed pool exhausted (the failure below)
    }
    // D5: a REAL error, not a bare assert (compiled out in Release, where it returned an EMPTY mesh): a low-symmetry site
    // (C1/Cs) can exhaust the generic seed pool at high L, and so can ops orthogonal only to a deck's stated digits (MakeMesh says which).
    return Outcome<qcMesh::Mesh, std::string>::Fail("MakeInvariantAngularMesh: no positive exact rule of degree "+std::to_string(L)+" for a site group of "
                                                    +std::to_string(ops.size())+" ops (generic seed pool exhausted)");   // the caller names the way out (it knows why the mesh is invariant)
}


// Each stabilizer op's PERMUTATION of the directions, matched on the unit sphere (so tol is relative to the radius, whatever the RadialSphere).
// Throws, naming the nearest miss, when the set is not invariant.
static std::vector<std::vector<size_t>> StabilizerPermutations(const rvec3vec_t& dirs, const std::vector<Matrix3D<double>>& stab, double tol,
                                                              const char* who)
{
    const size_t nA=dirs.size();
    std::vector<rvec3_t> d(nA);
    for (size_t j=0; j<nA; j++) d[j]=dirs[j];
    const SL::PointIndex index(d, tol);   // holds d by reference: declared after it
    std::vector<std::vector<size_t>> perm(stab.size(), std::vector<size_t>(nA));
    for (size_t k=0; k<stab.size(); k++)
        for (size_t j=0; j<nA; j++)
        {
            const rvec3_t im=stab[k]*dirs[j];
            const long jj=index.Find(im);
            if (jj<0)
            {
                double nearest=std::numeric_limits<double>::infinity();
                for (size_t i=0; i<nA; i++) nearest=std::min(nearest, norm(dirs[i]-im));
                std::ostringstream os; os<<std::scientific<<std::setprecision(3)
                    <<who<<": a site's angular set is not invariant under its stabilizer: direction "<<j<<" has no image within "
                    <<tol<<" on the unit sphere (the nearest direction is "<<nearest<<" away)";
                throw std::logic_error(os.str());
            }
            perm[k][j]=size_t(jj);
        }
    return perm;
}

std::vector<size_t> StabilizerOrbitReps(const rvec3vec_t& dirs, const std::vector<Matrix3D<double>>& stab, double tol)
{
    const size_t nA=dirs.size();
    std::vector<size_t> rep(nA);
    for (size_t j=0; j<nA; j++) rep[j]=j;
    if (stab.size()<=1) return rep;   // the identity alone
    const auto perm=StabilizerPermutations(dirs, stab, tol, "StabilizerOrbitReps");
    // The stabilizer is a group, so j's orbit is { perm[k][j] }: its representative is the lowest of them.
    for (size_t j=0; j<nA; j++)
        for (size_t k=0; k<stab.size(); k++) rep[j]=std::min(rep[j], perm[k][j]);
    return rep;
}

} // namespace
