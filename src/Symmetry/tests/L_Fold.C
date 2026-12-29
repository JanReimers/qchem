// File: Symmetry/tests/L_Fold.C  Shared orbit-fold primitive (doc/SymmetryUpgradePlan.md §7 step 2).
#include <gtest/gtest.h>
#include <limits>
#include <stdexcept>
#include <vector>
import qchem.Symmetry.Lattice_3D.Fold;
import qchem.Symmetry.Lattice_3D.SpaceGroup;
import qchem.Symmetry.Lattice_3D.BZReduction;
using namespace qchem;
using namespace qchem::Symmetry::Lattice_3D;

// FCC primitive cell (columns = half-face diagonals); scale is irrelevant to symmetry.
static Matrix3D<double> FCC(double a=1.0)
{
    return Matrix3D<double>(0.0,   a/2, a/2,
                            a/2,   0.0, a/2,
                            a/2,   a/2, 0.0);
}

static SpaceGroup DiamondSi()
{
    std::vector<AtomSite> basis = {
        {14, rvec3_t(0.0,  0.0,  0.0 )},
        {14, rvec3_t(0.25, 0.25, 0.25)},
    };
    return SpaceGroup::Detect(FCC(), basis);
}

static int LinearIndex(const ivec3_t& i, const ivec3_t& N)
{
    return (i.x * N.y + i.y) * N.z + i.z;
}

//! Test-side replica of the grid action, for edge-op verification.  Note the CONJUGATED matrix
//! M = D U D^{-1} (D=diag(N)): a grid point is k=(i+s)/N componentwise, so i' = M(i+s)-s mod N.
//! On an isotropic mesh M==U; on an anisotropic one a non-integral M means U is not a symmetry of
//! the MESH at all and the op does not act (see FoldGrid's contract).
static bool GridImage(const Matrix3D<double>& U, const ivec3_t& i,
                      const ivec3_t& N, const rvec3_t& shift, ivec3_t& out)
{
    const int    n[3] = {N.x, N.y, N.z};
    const double s[3] = {shift.x, shift.y, shift.z};
    const double ii[3]= {double(i.x), double(i.y), double(i.z)};
    int r[3];
    for (int a = 0; a < 3; ++a)
    {
        double t = -s[a];
        for (int c = 0; c < 3; ++c)
        {
            const double m = double(n[a])*U(a,c)/double(n[c]);
            if (fabs(m - double(lround(m))) > 1e-6) return false;   // not a mesh symmetry
            t += m*(ii[c] + s[c]);
        }
        long v = lround(t);
        if (fabs(t - double(v)) > 1e-6) return false;
        r[a] = int(((v % n[a]) + n[a]) % n[a]);
    }
    out = ivec3_t(r[0], r[1], r[2]);
    return true;
}

//! The k-star of an MP grid: its reciprocal point ops with time reversal.
static Fold KStars(const SpaceGroup& sg, const ivec3_t& N, const rvec3_t& shift)
{
    std::vector<SymOp> ops;
    for (const auto& U : sg.ReciprocalPointOps(true)) ops.push_back({U, rvec3_t(0,0,0)});
    return FoldGrid(N, shift, ops);
}

//! The G-stars of a list: op i takes G-index m to W_i^T m.
static Fold GStars(const SpaceGroup& sg, const std::vector<ivec3_t>& gs)
{
    std::vector<SymOp> ops;
    for (const auto& op : sg.Ops()) ops.push_back({Transpose(op.W), op.tau});
    return FoldGVectors(gs, ops);
}

//! The partition invariants every fold must satisfy.
static void CheckPartition(const Fold& f, size_t n)
{
    ASSERT_EQ(f.owner.size(), n);
    ASSERT_EQ(f.members.size(), f.Reps());
    ASSERT_EQ(f.starSize.size(), f.Reps());
    int total = 0;
    for (size_t r = 0; r < f.Reps(); ++r)
    {
        EXPECT_EQ(f.owner[f.repRaw[r]], int(r));                    // rep owns itself
        EXPECT_EQ(int(f.members[r].size()), f.starSize[r]);         // one edge per member
        total += f.starSize[r];
        for (auto [m, o] : f.members[r]) EXPECT_EQ(f.owner[m], int(r));
    }
    EXPECT_EQ(total, int(n));                                       // stars partition the set
    for (size_t i = 0; i < n; ++i) { EXPECT_GE(f.owner[i], 0); EXPECT_LT(f.owner[i], int(f.Reps())); }
}

//---------------------------------------------------------------------------------------
//  FoldGrid: the k-star, bit-identical to ReduceToIBZ.
//
TEST(Fold, KMeshFoldBitIdenticalToReduceToIBZ)
{
    SpaceGroup sg = DiamondSi();
    const ivec3_t N(4,4,4);
    const rvec3_t s(0,0,0);

    IBZMesh ibz = ReduceToIBZ(N, s, sg.ReciprocalPointOps());
    Fold    f   = KStars(sg, N, s);
    CheckPartition(f, ibz.FullSize());

    ASSERT_EQ(f.Reps(), ibz.points.size());
    for (size_t r = 0; r < f.Reps(); ++r)
    {
        EXPECT_EQ(f.repRaw[r],   LinearIndex(ibz.points[r].index, N));
        EXPECT_EQ(f.starSize[r], ibz.points[r].starSize);
    }
    for (size_t i = 0; i < ibz.FullSize(); ++i)
        EXPECT_EQ(f.owner[i], ibz.ownerOfGrid[i]);
}

TEST(Fold, GridEdgeOpsMapRepToMember)
{
    SpaceGroup sg = DiamondSi();
    const ivec3_t N(4,4,4);
    const rvec3_t s(0,0,0);
    auto U = sg.ReciprocalPointOps(true);
    std::vector<SymOp> ops;
    for (const auto& u : U) ops.push_back({u, rvec3_t(0,0,0)});

    Fold f = FoldGrid(N, s, ops);
    for (size_t r = 0; r < f.Reps(); ++r)
    {
        int lin = f.repRaw[r];
        ivec3_t rep(lin / (N.y*N.z), (lin / N.z) % N.y, lin % N.z);
        for (auto [m, o] : f.members[r])
        {
            ASSERT_GE(o, 0);                       // a full group: every edge has its op
            ivec3_t img;
            ASSERT_TRUE(GridImage(ops[o].W, rep, N, s, img));
            EXPECT_EQ(LinearIndex(img, N), m);     // ops[o] maps rep -> member, exactly
        }
    }
}

//---------------------------------------------------------------------------------------
//  ⛔ KP-0 (2026-09-09): THE ANISOTROPIC MESH.  A cubic op that PERMUTES AXES is not a symmetry of a
//  2x1x1 grid, but the old action applied U to the index vector and let the mod-N wrap land the image
//  on a grid point anyway -- a non-bijection, so the BFS orbits OVERLAPPED and the star sizes came out
//  1 and 2 on a TWO-point grid (Sum(w)=1.5).  Every BZ-summed quantity carries those weights, so the
//  Si multi-k SCF ran on 12 electrons instead of 8.  The action is M=DUD^{-1}, and an op whose M is
//  non-integral simply is not a mesh symmetry.
//
//  These meshes are the ones the ISOTROPIC 4x4x4 gates above cannot see: there M==U identically.
//
TEST(Fold, AnisotropicKMeshStarsStillPartition)
{
    SpaceGroup sg = DiamondSi();
    const rvec3_t s(0,0,0);
    for (const ivec3_t N : {ivec3_t(2,1,1), ivec3_t(1,2,1), ivec3_t(1,1,2),
                            ivec3_t(2,2,1), ivec3_t(4,2,1), ivec3_t(3,2,1)})
    {
        Fold f = KStars(sg, N, s);
        SCOPED_TRACE(testing::Message() << "N=" << N.x << "x" << N.y << "x" << N.z);
        CheckPartition(f, size_t(N.x)*N.y*N.z);          // stars PARTITION -- Sum starSize == Ntot
        ReduceToIBZ(N, s, sg.ReciprocalPointOps());      // and the weight-sum invariant holds (it throws)
    }
}

// THE ORIGINAL DEFECT, PINNED EXACTLY.  Si 2x1x1 has Gamma and the zone boundary k=(1/2,0,0); both are
// TRIM (k = -k modulo a reciprocal vector), so each is its OWN star and the two weights are 1/2 each.
// The reported symptom was starSize {1,2} and Sum(w)=1.5 = 12/8 electrons.
TEST(Fold, Si2x1x1WeightsSumToOne)
{
    SpaceGroup sg = DiamondSi();
    IBZMesh ibz = ReduceToIBZ(ivec3_t(2,1,1), rvec3_t(0,0,0), sg.ReciprocalPointOps());

    ASSERT_EQ(ibz.points.size(), 2u);                    // no reduction is possible: 2 TRIM points
    EXPECT_EQ(ibz.points[0].starSize, 1);
    EXPECT_EQ(ibz.points[1].starSize, 1);
    EXPECT_NEAR(ibz.WeightSum(), 1.0, 1e-14);
}

// THE SHIFTED mesh adds the second per-op condition, (M-I)s integral: an op may map the GRID onto
// itself and still miss the OFFSET point set.  A half-shifted 2x2x2 mesh is the standard MP case, and
// its weights must partition just the same.
TEST(Fold, ShiftedKMeshStarsStillPartition)
{
    SpaceGroup sg = DiamondSi();
    for (const rvec3_t s : {rvec3_t(0.5,0.5,0.5), rvec3_t(0.5,0,0), rvec3_t(0,0.5,0.5)})
    for (const ivec3_t N : {ivec3_t(2,2,2), ivec3_t(2,1,1), ivec3_t(4,2,2)})
    {
        SCOPED_TRACE(testing::Message() << "N=" << N.x << "x" << N.y << "x" << N.z
                                        << " shift=" << s.x << "," << s.y << "," << s.z);
        CheckPartition(KStars(sg, N, s), size_t(N.x)*N.y*N.z);
        ReduceToIBZ(N, s, sg.ReciprocalPointOps());
    }
}

//---------------------------------------------------------------------------------------
//  FoldGVectors: the T1 {G}-sum bookkeeping -- representatives x n_star reproduce the
//  full sum exactly (integer arithmetic, so equality is exact, not 1e-13).
//
TEST(Fold, GBallFoldsToStarsAndSumsExactly)
{
    std::vector<AtomSite> basis = {{14, rvec3_t(0,0,0)}};
    SpaceGroup sg = SpaceGroup::Detect(Matrix3D<double>(), basis);   // simple cubic, O_h

    std::vector<ivec3_t> ball;                                       // |m|^2 <= 4
    for (int x = -2; x <= 2; ++x)
    for (int y = -2; y <= 2; ++y)
    for (int z = -2; z <= 2; ++z)
        if (x*x + y*y + z*z <= 4) ball.push_back(ivec3_t(x,y,z));

    Fold f = GStars(sg, ball);
    CheckPartition(f, ball.size());

    // O_h orbits of the ball: (000), (100)x6, (110)x12, (111)x8, (200)x6 -> 5 stars.
    EXPECT_EQ(f.Reps(), 5u);

    // A totally symmetric G-sum folds exactly: sum |m|^2 over the ball == sum over reps of n_star*|m_rep|^2.
    long full = 0, reduced = 0;
    for (const auto& m : ball) full += m.x*m.x + m.y*m.y + m.z*m.z;
    for (size_t r = 0; r < f.Reps(); ++r)
    {
        const ivec3_t& m = ball[f.repRaw[r]];
        reduced += long(f.starSize[r]) * (m.x*m.x + m.y*m.y + m.z*m.z);
    }
    EXPECT_EQ(reduced, full);

    // Edge ops reproduce every member exactly: member = U_op * rep.
    for (size_t r = 0; r < f.Reps(); ++r)
    {
        const ivec3_t& rep = ball[f.repRaw[r]];
        for (auto [mi, o] : f.members[r])
        {
            ASSERT_GE(o, 0);
            rvec3_t im = Transpose(sg.Ops()[o].W) * rvec3_t(rep.x, rep.y, rep.z);
            EXPECT_EQ(lround(im.x), ball[mi].x);
            EXPECT_EQ(lround(im.y), ball[mi].y);
            EXPECT_EQ(lround(im.z), ball[mi].z);
        }
    }
}

//---------------------------------------------------------------------------------------
//  FoldPoints: the tolerance path, and the non-symmorphic review pin -- tau ACTS on {r},
//  so a bare-W fold cannot merge glide-related points.
//
TEST(Fold, TauActsOnPointsBareWCannotFold)
{
    std::vector<rvec3_t> pts = {rvec3_t(0.10, 0.20, 0.30),
                                rvec3_t(0.35, 0.45, 0.55)};          // = pts[0] + (1/4,1/4,1/4)
    Matrix3D<double> E;                                              // identity

    std::vector<SymOp> withTau = {{E, rvec3_t(0,0,0)}, {E, rvec3_t(0.25,0.25,0.25)}};
    Fold f = FoldPoints(pts, withTau, 1e-9);
    CheckPartition(f, pts.size());
    ASSERT_EQ(f.Reps(), 1u);                                         // {E|tau} merges the pair
    EXPECT_EQ(f.starSize[0], 2);

    std::vector<SymOp> bareW = {{E, rvec3_t(0,0,0)}};                // tau stripped: no fold
    Fold g = FoldPoints(pts, bareW, 1e-9);
    EXPECT_EQ(g.Reps(), 2u);
}

TEST(Fold, DiamondBasisSitesFoldToOneOrbit)
{
    // The two diamond Si sites are symmetry-equivalent (swapped by the inversion glide
    // {-I|(1/4,1/4,1/4)}): the atom-permutation reality of plan §2b item 4.
    SpaceGroup sg = DiamondSi();
    std::vector<rvec3_t> sites = {rvec3_t(0,0,0), rvec3_t(0.25,0.25,0.25)};
    Fold f = FoldPoints(sites, sg.Ops(), 1e-6);
    CheckPartition(f, sites.size());
    ASSERT_EQ(f.Reps(), 1u);
    EXPECT_EQ(f.starSize[0], 2);
}

//! The operations that keep a star's first point, and the points of the star, share the group between them.
TEST(Fold, ThePointsOfAStarTimesTheOperationsThatKeepOneAreTheGroup)
{
    const Fold f=KStars(DiamondSi(), ivec3_t(4,4,4), rvec3_t(0,0,0));
    ASSERT_EQ(f.stab.size(), f.Reps());
    for (size_t r=0;r<f.Reps();++r) EXPECT_EQ(f.stab[r].size()*size_t(f.starSize[r]), 48u) << "star " << r;
}

TEST(Fold, IdentityOnlyGivesSingletonStars)
{
    std::vector<rvec3_t> pts = {rvec3_t(0.1,0,0), rvec3_t(0,0.2,0), rvec3_t(0,0,0.3)};
    std::vector<SymOp> onlyE = {{Matrix3D<double>(), rvec3_t(0,0,0)}};
    Fold f = FoldPoints(pts, onlyE, 1e-9);
    CheckPartition(f, pts.size());
    EXPECT_EQ(f.Reps(), 3u);
    for (size_t r = 0; r < f.Reps(); ++r) EXPECT_EQ(f.starSize[r], 1);
}

//---------------------------------------------------------------------------------------
//  Tier 4a (plan §4): the op type is spin-native from the start -- a pure spatial op has
//  sigma = None; the fold geometry ignores sigma (it acts on field channels, not points).
//
TEST(Fold, SymOpSpinActionDefaultsToNone)
{
    SymOp op{Matrix3D<double>(), rvec3_t(0,0,0)};
    EXPECT_EQ(op.sigma, SpinAction::None);
    SymOp tr{Matrix3D<double>(), rvec3_t(0,0,0), SpinAction::Flip};
    EXPECT_EQ(tr.sigma, SpinAction::Flip);
}

// THE EUCLIDEAN MATCHER (lane H 2026-11-25): the nearest point within tol, through a sparse bucket grid.  A slab of points sharing one x
// is the case the old sorted-by-x window search scanned whole; the answers must be the brute-force nearest.
TEST(Fold, PointIndexFindsTheNearestPointWithinTol)
{
    using namespace qchem::Symmetry::Lattice_3D;
    std::vector<rvec3_t> pts;
    for (int i=0;i<40;i++) for (int j=0;j<40;j++) pts.push_back(rvec3_t(0.0, 0.1*i-2.0, 0.1*j-2.0));   // one plane, x = 0
    pts.push_back(pts[820]);                             // coincident with point 820 (near the origin): ties keep the lowest index
    pts.push_back(pts[820]+rvec3_t(1e-9, 1e-9, -1e-9));   // a near neighbour of it
    const double tol=1e-8;
    const PointIndex index(pts, tol);
    auto brute=[&](const rvec3_t& r)
    {
        long best=-1; double bd=tol*tol;
        for (size_t i=0;i<pts.size();i++)
        {
            const rvec3_t d=pts[i]-r; const double d2=d*d;
            if (d2<bd || (d2==bd && best<0)) {best=long(i); bd=d2;}
        }
        return best;
    };
    for (size_t i=0;i<pts.size();i++) EXPECT_EQ(index.Find(pts[i]), brute(pts[i])) << "point " << i;
    EXPECT_EQ(index.Find(pts[820]), 820) << "the first of two coincident points (40*20+20), not its twin";
    EXPECT_EQ(index.Find(pts[820]+rvec3_t(0.9e-9, 1e-9, -1e-9)), long(pts.size()-1)) << "the nearer of two candidates within tol";
    EXPECT_EQ(index.Find(rvec3_t(0.05, 0.0, 0.0)), -1) << "nothing within tol";
    EXPECT_EQ(index.Find(rvec3_t(0.0, 0.1-2.0+0.5e-8, -2.0)), 40) << "within tol, across a bucket face";
    EXPECT_THROW(PointIndex(pts, 0.0), std::invalid_argument);
}

// THE FOLD FROM A KNOWN IMAGE TABLE (lane H 2026-11-25): a molecule's invariant mesh folds from the images its own invariance check
// searched.  It must be FoldPoints' partition exactly -- owners, reps, star sizes and the edge op onto every member -- on a D2h-invariant
// cloud with full orbits, points on the mirror planes and axes (short orbits), and the centre.
//! The nearest point can lie in the next bucket while another within the tolerance lies in the query's own (buckets are 2 tol wide, from 0).
TEST(Fold, PointIndexLooksPastItsOwnBucket)
{
    const std::vector<rvec3_t> pts={{0.11,0.05,0.05}, {0.21,0.05,0.05}};
    EXPECT_EQ(PointIndex(pts, 0.1).Find(rvec3_t(0.19,0.05,0.05)), 1);
    EXPECT_EQ(PointIndex(pts, 0.1).Find(rvec3_t(0.12,0.05,0.05)), 0);
}

TEST(Fold, FoldByImagesIsFoldPointsOnTheSameImages)
{
    using namespace qchem::Symmetry::Lattice_3D;
    std::vector<SymOp> ops;
    for (int sx : {1,-1}) for (int sy : {1,-1}) for (int sz : {1,-1})
    {
        ops.push_back({Matrix3D<double>(sx,0,0, 0,sy,0, 0,0,sz), rvec3_t(0,0,0)});
    }
    const std::vector<rvec3_t> seeds = {rvec3_t(0.3,0.7,1.1), rvec3_t(0.4,0.0,0.9), rvec3_t(0.0,0.0,1.3), rvec3_t(0,0,0), rvec3_t(0.5,0.2,0.0)};
    std::vector<rvec3_t> pts;
    for (const rvec3_t& s : seeds)
        for (const SymOp& op : ops)
        {
            const rvec3_t p=op.W*s;
            bool seen=false; for (const rvec3_t& q : pts) seen = seen || norm(q-p)<1e-12;
            if (!seen) pts.push_back(p);
        }
    const double tol=1e-8;
    const PointIndex index(pts, tol);
    std::vector<int> images(ops.size()*pts.size());
    for (size_t o=0;o<ops.size();o++) for (size_t i=0;i<pts.size();i++) images[o*pts.size()+i]=int(index.Find(ops[o].W*pts[i]+ops[o].tau));

    const Fold a = FoldPoints(pts, ops, tol);
    const Fold b = FoldByImages(images, pts.size(), ops.size());
    CheckPartition(b, pts.size());
    EXPECT_EQ(b.Reps(), seeds.size());
    EXPECT_EQ(b.owner, a.owner);
    EXPECT_EQ(b.repRaw, a.repRaw);
    EXPECT_EQ(b.starSize, a.starSize);
    EXPECT_EQ(b.members, a.members);

    EXPECT_THROW(FoldByImages(images, pts.size(), ops.size()+1), std::invalid_argument) << "a table of the wrong shape";
    std::vector<int> bad=images; bad[3]=int(pts.size());
    EXPECT_THROW(FoldByImages(bad, pts.size(), ops.size()), std::invalid_argument) << "an image index out of range";
}

//! An op whose inverse is missing maps point 1 onto point 0 but not back: the orbits {0} and {1,0} overlap, and star sizes would count
//! point 0 twice.
TEST(Fold, OrbitsThatOverlapAreRefused)
{
    EXPECT_THROW(FoldByImages({-1, 0}, 2, 1), std::invalid_argument);
    EXPECT_EQ(FoldByImages({-1, 0, 1, -1}, 2, 2).Reps(), 1u);   // with the inverse: one orbit
}

//! A point that its star reaches by a product of operations only has no sign of its own.
TEST(Fold, ASignedMeanNeedsAnOperationForEveryPoint)
{
    const Fold f=FoldByImages({1, 0, 2,  0, 2, 1}, 3, 2);   // the swaps (01) and (12): 0 reaches 2 only through 1
    ASSERT_EQ(f.Reps(), 1u);
    using qchem::Symmetry::SpinAction;
    std::vector<double> v={1.0, 2.0, 6.0};
    EXPECT_THROW(SymmetrizeValuesSigned(f, {SpinAction::Flip, SpinAction::Flip}, v), std::logic_error);
    SymmetrizeValues(f, v);                                    // the unsigned mean needs none
    for (double x : v) EXPECT_DOUBLE_EQ(x, 3.0);
}

TEST(SymOp, AnOperationWithANaNIsNotTheSameAsAnything)
{
    const double nan=std::numeric_limits<double>::quiet_NaN();
    const SymOp E{Matrix3D<double>(), rvec3_t(0,0,0)};
    SymOp badW=E, badTau=E;
    badW.W(1,2)=nan;
    badTau.tau.y=nan;
    for (const SymOp& bad : {badW, badTau})
    {
        EXPECT_FALSE(SameModLattice(bad, E, 1e-6, 1e-6));
        EXPECT_FALSE(IsClosedGroup({bad}));
    }
    EXPECT_FALSE(qchem::Symmetry::SameLinearPart(badW.W, E.W, 1.0));
}

TEST(SymOp, TheProductActsRightFactorFirstAndCarriesTheSpin)
{
    using qchem::Symmetry::SpinAction;
    const SymOp C4z{Matrix3D<double>(0,-1,0, 1,0,0, 0,0,1), rvec3_t(0,0,0.25), SpinAction::Flip};
    const SymOp tx {Matrix3D<double>(), rvec3_t(0.5,0,0), SpinAction::None};
    const rvec3_t f(0.1,0.2,0.3);
    const SymOp p=Compose(C4z, tx);
    const rvec3_t direct=C4z.W*(tx.W*f+tx.tau)+C4z.tau, got=p.W*f+p.tau;
    EXPECT_NEAR(got.x, direct.x, 1e-15); EXPECT_NEAR(got.y, direct.y, 1e-15); EXPECT_NEAR(got.z, direct.z, 1e-15);
    EXPECT_EQ(p.sigma, SpinAction::Flip);
    EXPECT_EQ(Compose(C4z, C4z).sigma, SpinAction::None);
    EXPECT_FALSE(SameModLattice(Compose(tx, C4z), p, 1e-9, 1e-9));                                             // the order matters
    EXPECT_TRUE (SameModLattice(p, {p.W, p.tau+rvec3_t(1,-2,3), p.sigma}, 1e-9, 1e-9));                        // modulo the lattice
    EXPECT_FALSE(SameModLattice(p, {p.W, p.tau, SpinAction::None}, 1e-9, 1e-9));                               // the spin action counts
}
