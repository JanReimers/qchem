// File: SymmetrizeMeshUT.C  Mesh symmetry folding (doc/SymmetryUpgradePlan.md §6 T2 groundwork).
//
// The {r}-quadrature layer of the T2 plan: torus point folding, the invariance checker, the
// group-averaged invariant-mesh constructor, the compact weight fold, and the pointwise
// star-average -- everything the site-adapted Becke grid needs BEFORE any XC wiring.
#include "gtest/gtest.h"
#include <stdexcept>
#include <vector>
#include <cmath>
#include <array>
#include <algorithm>
#include <chrono>
#include <ctime>      // clock_gettime(CLOCK_THREAD_CPUTIME_ID): the load-proof clock of the build-time gates
#include <iostream>
#include <iomanip>

import qchem.MeshFactory.SymmetrizeMesh;   // FoldMesh/Symmetrize/UnmatchedCounts/MakeInvariant/MakeInvariantAngularMesh
import qchem.Constants;   // π
import qchem.Factorials;   // DoubleFactorial
import qchem.Lattice_3D;       // Lattice_3D::GetSpaceGroup + FCCUnitCell/UnitCell (the site-adapted Becke gate)
import qchem.Mesh.Angular;
import qchem.Mesh.XCPolicy;   // BeckeXCParams -- ask for the RECIPE, never for cellKind alone     // MakeAngular (the GL direction-count baseline for the growth measure)
import qchem.Types;
import qchem.MeshFactory;   // MakeMesh: the geometry's mesh, by overload on its concrete type (V-MESH-FACTORY step 4)
import qchem.Parallel;                // ScopedWorkerThreads: the serial-vs-threaded rule gate

using namespace qchem;
using qchem::qcMesh::Mesh;
namespace SL = qchem::Symmetry::Lattice_3D;

// Simple-cubic monatomic crystal: O_h (48 symmorphic ops), identity cell -> fractional == Cartesian.
static SL::SpaceGroup Cubic()
{
    std::vector<SL::AtomSite> basis = {{14, rvec3_t(0,0,0)}};
    return SL::SpaceGroup::Detect(Matrix3D<double>(), basis);
}
// The group a cell's mesh is made invariant under.
static Symmetry::StructureSymmetryPtr GroupOf(const Lattice_3D& lat) {return lat.SymmetryUnder(lat.GetSpaceGroup().Ops());}
// MakeInvariant under all of sg, the group of one atom at the origin of the unit cube.
static Mesh MakeInvariant(const Mesh& m, const SL::SpaceGroup& sg)
{
    const auto group=Symmetry::StructureSymmetry::Detect(Matrix3D<double>(), {14}, {rvec3_t(0,0,0)}, sg.Ops(), 1e-6);
    if (!group) throw std::invalid_argument(group.Error());
    return MakeInvariant(m, Matrix3D<double>(), **group);
}

// A totally symmetric (O_h-invariant, torus-periodic) test integrand.
static double SymF(const rvec3_t& r)
{
    auto c=[](double x){return std::cos(2*M_PI*x);};
    return c(r.x)+c(r.y)+c(r.z) + c(r.x)*c(r.y)*c(r.z);
}

//---------------------------------------------------------------------------------------
TEST(SymmetrizeMesh, GenericPointIsNotInvariantUntilMadeInvariant)
{
    SL::SpaceGroup sg = Cubic();

    Mesh m;
    m.Append(rvec3_t(0.30, 0.10, 0.00), 2.0);   // a generic-ish point: most O_h ops move it off-mesh

    auto bad = UnmatchedCounts(m, sg);
    ASSERT_EQ(bad.size(), 48u);
    int nBad = 0;
    for (int b : bad) if (b > 0) ++nBad;
    EXPECT_GT(nBad, 30);                        // today's situation: the mesh is NOT op-invariant

    Mesh inv = MakeInvariant(m, sg);
    for (int b : UnmatchedCounts(inv, sg)) EXPECT_EQ(b, 0);   // ...and this is the cure

    // The orbit of (0.30,0.10,0) under O_h on the torus: |O_h|/|stabilizer| = 48/2 = 24 points
    // (the z=0 mirror is its 2-element site group).
    EXPECT_EQ(inv.size(), 24u);

    // Group-averaging conserves the total weight exactly.
    double w0 = 0, w1 = 0;
    for (size_t i = 0; i < m.size();   ++i) w0 += m.Weights()[i];     // indexed: Blaze iterator ops
    for (size_t i = 0; i < inv.size(); ++i) w1 += inv.Weights()[i];   // are not visible cross-module
    EXPECT_NEAR(w1, w0, 1e-14);
}

TEST(SymmetrizeMesh, FoldOfInvariantMeshIsExactForSymmetricIntegrand)
{
    SL::SpaceGroup sg = Cubic();

    // A mildly generic mesh: three seed points with distinct weights, made invariant.
    Mesh seed;
    seed.Append(rvec3_t(0.30, 0.10, 0.00), 2.0);
    seed.Append(rvec3_t(0.25, 0.25, 0.25), 1.0);
    seed.Append(rvec3_t(0.40, 0.00, 0.00), 0.5);
    Mesh inv = MakeInvariant(seed, sg);

    Mesh folded = Symmetrize(inv, sg);
    EXPECT_LT(folded.size(), inv.size()/4);     // large stars fold away (the T2 lever)

    // Sum w conserved; Sum w*f identical for a totally symmetric integrand (~1e-13 reordering tier).
    double w0=0, w1=0, i0=0, i1=0;
    for (size_t i = 0; i < inv.size();    ++i) { w0 += inv.Weights()[i];    i0 += inv.Weights()[i]   *SymF(inv.Points()[i]);    }
    for (size_t i = 0; i < folded.size(); ++i) { w1 += folded.Weights()[i]; i1 += folded.Weights()[i]*SymF(folded.Points()[i]); }
    EXPECT_NEAR(w1, w0, 1e-13);
    EXPECT_NEAR(i1, i0, 1e-13);
}

TEST(SymmetrizeMesh, SummedWeightsFoldExactlyEvenWhenUnequalInStar)
{
    // The fold uses Sum_members w (NOT w_rep*n_star): exact for a symmetric integrand even when the
    // weights are NOT equal within a star (a builder wobble must not become an integration error).
    SL::SpaceGroup sg = Cubic();
    Mesh inv = MakeInvariant([&]{Mesh s; s.Append(rvec3_t(0.30,0.10,0.00),2.0); return s;}(), sg);

    Mesh wobbled;                                        // same points, one weight perturbed
    for (size_t i = 0; i < inv.size(); ++i)
        wobbled.Append(inv.Points()[i], inv.Weights()[i]*(i==3 ? 1.17 : 1.0));

    Mesh folded = Symmetrize(wobbled, sg);
    double i0=0, i1=0;
    for (size_t i = 0; i < wobbled.size(); ++i) i0 += wobbled.Weights()[i]*SymF(wobbled.Points()[i]);
    for (size_t i = 0; i < folded.size();  ++i) i1 += folded.Weights()[i] *SymF(folded.Points()[i]);
    EXPECT_NEAR(i1, i0, 1e-13);
}

TEST(SymmetrizeMesh, PointwiseStarAverageIsTheOrbitMean)
{
    SL::SpaceGroup sg = Cubic();
    Mesh inv = MakeInvariant([&]{Mesh s; s.Append(rvec3_t(0.40,0.00,0.00),1.0); return s;}(), sg);
    ASSERT_EQ(inv.size(), 6u);                           // the axis star {±0.4,0,0} etc.

    SL::Fold f = FoldMesh(inv, sg);
    ASSERT_EQ(f.Reps(), 1u);

    std::vector<double> rho(inv.size(), 1.0);
    rho[2] = 1.6;                                        // a symmetry-broken sample
    SL::SymmetrizeValues(f, rho);
    for (double v : rho) EXPECT_NEAR(v, 1.1, 1e-14);     // the orbit mean (5*1.0 + 1.6)/6

    // Idempotent (a projector on an invariant set under the full group).
    SL::SymmetrizeValues(f, rho);
    for (double v : rho) EXPECT_NEAR(v, 1.1, 1e-14);
}

//---------------------------------------------------------------------------------------
//  MakeInvariantAngularMesh (§6a W2): the site-group-invariant angular quadrature.
//
// The full O_h as CARTESIAN orthogonal ops: the 48 signed permutation matrices.
static std::vector<Matrix3D<double>> OhOps()
{
    std::vector<Matrix3D<double>> ops;
    int perm[6][3] = {{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    for (auto& pr : perm)
        for (int s = 0; s < 8; ++s)
        {
            Matrix3D<double> R(0,0,0, 0,0,0, 0,0,0);
            for (int r = 0; r < 3; ++r) R(r, pr[r]) = (s>>r & 1) ? -1.0 : 1.0;
            ops.push_back(R);
        }
    return ops;
}

//! Closed-form sphere integral of x^a y^b z^c: 0 if any exponent odd, else
//! 4π (a-1)!!(b-1)!!(c-1)!!/(a+b+c+1)!!.
static double MonomialIntegral(int a, int b, int c)
{
    if (a%2 || b%2 || c%2) return 0.0;
    return 4.0*M_PI*DoubleFactorial(a-1)*DoubleFactorial(b-1)*DoubleFactorial(c-1)/DoubleFactorial(a+b+c+1);
}

static void CheckAngularQuadrature(const Mesh& q, const std::vector<Matrix3D<double>>& ops, int L)
{
    // Positive weights summing to 4π; every point on the unit sphere.
    double wsum = 0;
    for (size_t i = 0; i < q.size(); ++i)
    {
        EXPECT_GT(q.Weights()[i], 0.0);
        wsum += q.Weights()[i];
        const rvec3_t& p = q.Points()[i];
        EXPECT_NEAR(p.x*p.x+p.y*p.y+p.z*p.z, 1.0, 1e-12);
    }
    EXPECT_NEAR(wsum, 4.0*M_PI, 1e-8);

    // INVARIANCE by construction: every op maps every point onto a point (the T2 precondition).
    for (const auto& R : ops)
        for (size_t i = 0; i < q.size(); ++i)
        {
            rvec3_t im = R*q.Points()[i];
            bool found = false;
            for (size_t j = 0; j < q.size(); ++j)
            {
                const rvec3_t& p = q.Points()[j];
                double dx=p.x-im.x, dy=p.y-im.y, dz=p.z-im.z;
                if (dx*dx+dy*dy+dz*dz < 1e-16) {found = true; break;}
            }
            EXPECT_TRUE(found);
        }

    // EXACTNESS to degree L: every monomial x^a y^b z^c, a+b+c <= L, against the closed form.
    for (int a = 0; a <= L; ++a)
        for (int b = 0; a+b <= L; ++b)
            for (int c = 0; a+b+c <= L; ++c)
            {
                double Q = 0;
                for (size_t i = 0; i < q.size(); ++i)
                {
                    const rvec3_t& p = q.Points()[i];
                    Q += q.Weights()[i]*std::pow(p.x,a)*std::pow(p.y,b)*std::pow(p.z,c);
                }
                EXPECT_NEAR(Q, MonomialIntegral(a,b,c), 1e-8)
                    << "monomial ("<<a<<","<<b<<","<<c<<")";
            }
}

TEST(InvariantAngularMesh, OhInvariantAndExactToDegree9)
{
    auto ops = OhOps();
    ASSERT_EQ(ops.size(), 48u);
    Mesh q = MakeInvariantAngularMesh(ops, 9);
    ASSERT_GT(q.size(), 0u);
    CheckAngularQuadrature(q, ops, 9);
    // Deterministic: a second build is identical.
    Mesh q2 = MakeInvariantAngularMesh(ops, 9);
    ASSERT_EQ(q2.size(), q.size());
    EXPECT_NEAR(q2.Points()[0].x, q.Points()[0].x, 0.0);
}

TEST(InvariantAngularMesh, TrivialGroupStillExact)
{
    std::vector<Matrix3D<double>> onlyE = {Matrix3D<double>()};
    Mesh q = MakeInvariantAngularMesh(onlyE, 5);
    ASSERT_GT(q.size(), 0u);
    CheckAngularQuadrature(q, onlyE, 5);
}

// D5 (anchor batch, 2026-10-21): an unreachable degree is a REAL error naming the way out, not a bare assert -- which is
// compiled out in Release, where the builder returned an EMPTY mesh.  Exhausted cheaply: every direction of the builder's
// 1024-point Fibonacci seed pool is on the AVOID (bond) list, so no candidate orbit survives (white-box: the pool formula).
TEST(InvariantAngularMesh, ExhaustedSeedPoolThrows)
{
    std::vector<Matrix3D<double>> onlyE = {Matrix3D<double>()};
    std::vector<rvec3_t> everySeed;
    for (int i=0;i<1024;i++)
    {
        const double z=1.0-2.0*(i+0.5)/1024.0, phi=i*(π*(3.0-std::sqrt(5.0))), r=std::sqrt(1.0-z*z);
        everySeed.push_back(rvec3_t(r*std::cos(phi), r*std::sin(phi), z));
    }
    EXPECT_THROW(MakeInvariantAngularMesh(onlyE, 5, everySeed), std::runtime_error);
}

//---------------------------------------------------------------------------------------
//  the group-taking MakeMesh(cell, mp, group) (§6a W2b; was UnitCell::CreateIntegrationMesh, deleted step 4b): the whole periodic Becke mesh invariant BY CONSTRUCTION.
//
TEST(SiteAdaptedBeckeMesh, DiamondInvariantByConstruction)
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});          // non-symmorphic: partner grids need the glide's rotation
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    const SL::SpaceGroup& sg = lat.GetSpaceGroup();
    ASSERT_EQ(sg.Order(), 48u);

    const Symmetry::StructureSymmetryPtr group=GroupOf(lat);

    qcMesh::MeshParams mp;
    mp.cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Becke);
    mp.radial=qcMesh::RadialKind::MHL; mp.nRadial=6; mp.mhl_m=2; mp.mhl_alpha=2.0;
    mp.angular=qcMesh::AngularKind::GaussLegendre; mp.angularDegree=5;

    Mesh adapted = MakeMesh(cell, mp, *group, qcMesh::MeshInvariance::ImposedSymmetry);
    ASSERT_GT(adapted.size(), 0u);

    // THE gate: every op maps every mesh point onto a mesh point -- zero unmatched (the T2
    // precondition today's shared-orientation grids fail).
    for (int bad : UnmatchedCounts(adapted, sg))
        EXPECT_EQ(bad, 0);
    int nBadPlain = 0;                            // ...and the plain mesh really does fail it
    Mesh plain = MakeMesh(cell, mp);
    for (int bad : UnmatchedCounts(plain, sg)) if (bad > 0) ++nBadPlain;
    EXPECT_GT(nBadPlain, 30);

    // Same quadrature class: both integrate 1 to the cell volume within radial-tail accuracy.
    double wa=0, wp=0;
    for (size_t i = 0; i < adapted.size(); ++i) wa += adapted.Weights()[i];
    for (size_t i = 0; i < plain.size();   ++i) wp += plain.Weights()[i];
    EXPECT_NEAR(wa/wp, 1.0, 0.05);
}

// An imposed cell's Becke mesh reads the DEGREE and no scheme, so a rule added to the Lebedev menu cannot move it: the same points and weights,
// bit for bit, whether the recipe says Lebedev (590 directions at degree 41), Gauss-Legendre (882) or a rotated rule.
TEST(SiteAdaptedBeckeMesh, TheAngularSchemeNeverReachesAnImposedMesh)
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    const Symmetry::StructureSymmetryPtr group=GroupOf(lat);
    for (int degree : {41, 47})
    {
        qcMesh::MeshParams lebedev;
        lebedev.cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Becke);
        lebedev.radial=qcMesh::RadialKind::MHL; lebedev.nRadial=4; lebedev.mhl_m=2; lebedev.mhl_alpha=2.0;
        lebedev.angular=qcMesh::AngularKind::Lebedev; lebedev.angularDegree=degree;
        qcMesh::MeshParams legendre=lebedev; legendre.angular=qcMesh::AngularKind::GaussLegendre;
        qcMesh::MeshParams rotated =lebedev; rotated.angRot=0.5;
        const Mesh m=MakeMesh(cell, lebedev, *group, qcMesh::MeshInvariance::ImposedSymmetry);
        ASSERT_GT(m.size(), 0u);
        for (const qcMesh::MeshParams& other : {legendre, rotated})
        {
            const Mesh o=MakeMesh(cell, other, *group, qcMesh::MeshInvariance::ImposedSymmetry);
            ASSERT_EQ(o.size(), m.size()) << "degree " << degree;
            size_t moved=0;
            for (size_t i=0; i<m.size(); ++i)
            {
                const rvec3_t &p=m.Points()[i], &q=o.Points()[i];
                if (p.x!=q.x || p.y!=q.y || p.z!=q.z || m.Weights()[i]!=o.Weights()[i]) moved++;
            }
            EXPECT_EQ(moved, 0u) << "degree " << degree;
        }
    }
}

// §7 step 5 REMAINING: the PRODUCTION-L growth re-measure (plan §6a W2b close-out).  The W2b
// measurement at coarse L=9/T_d was 240 dirs vs GL-9's 50 (the low-L generic-orbit premium);
// the claim to test is the ~2x asymptote at the production recipe L=29 (GL-29 = 450 dirs).
// This is a MEASUREMENT gate: it prints the numbers and pins only the asymptote class.
TEST(InvariantAngularMesh, ProductionL29Growth)
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    const SL::SpaceGroup& sg = lat.GetSpaceGroup();

    // Diamond's T_d site group as Cartesian ops (A W A^-1), exactly as the group-taking MakeMesh(cell, mp, group) does.
    const Matrix3D<double>& A = cell.GetCellMatrix();
    const Matrix3D<double> Ainv = Invert(A);
    std::vector<Matrix3D<double>> siteOps;
    for (const auto& op : sg.SiteStabilizer(rvec3_t(0,0,0))) siteOps.push_back(A*op.W*Ainv);
    ASSERT_EQ(siteOps.size(), 24u);

    const int L = 29;
    Mesh q = MakeInvariantAngularMesh(siteOps, L);
    qcMesh::MeshParams mp;
    mp.angular=qcMesh::AngularKind::GaussLegendre; mp.angularDegree=L;
    const size_t nGL = qcMesh::MakeAngular(mp).size();

    const double growth = double(q.size())/double(nGL);
    std::cout << "[MEASURE] L=" << L << " T_d invariant dirs=" << q.size()
              << " GL dirs=" << nGL << " growth=" << growth << "x" << std::endl;

    // Invariant by construction, positive weights, Sum w = 4pi (the cheap subset of
    // CheckAngularQuadrature -- the full monomial sweep at L=29 is the expensive part).
    double wsum = 0;
    for (size_t i = 0; i < q.size(); ++i) {EXPECT_GT(q.Weights()[i], 0.0); wsum += q.Weights()[i];}
    EXPECT_NEAR(wsum, 4.0*M_PI, 1e-8);

    // The asymptote claim: the production-L premium must be well under the coarse-L 4.8x
    // (240/50), in the ~2x class.
    EXPECT_LT(growth, 2.5);
}

// ★ LOW-ORDER SITE GROUPS AT A GGA DEGREE (OpenWork §3 "A GGA solid on a low-order site group HANGS at setup", 2026-11-29).  Lane H's
// LiCoO2 PBE+U run sat 2h20 in setup inside this builder: a D3d (Co) and a C3v (O) site at L=53 have an NNLS pool of ~500+ orbits, and the
// solver re-formed its whole Gram matrix at every active-set step.  The gate: both site groups build at L=53, positive and invariant, in
// SECONDS.  The trigonal ops are about z, the bond lists a trigonally distorted octahedron (Co) and the three nearest Co of an O.
static Matrix3D<double> Rz(double t)
{
    Matrix3D<double> R;
    R(0,0)=std::cos(t); R(0,1)=-std::sin(t); R(0,2)=0;
    R(1,0)=std::sin(t); R(1,1)= std::cos(t); R(1,2)=0;
    R(2,0)=0;           R(2,1)=0;            R(2,2)=1;
    return R;
}
static Matrix3D<double> Diag(double a, double b, double c)
{
    Matrix3D<double> R(0,0,0, 0,0,0, 0,0,0);
    R(0,0)=a; R(1,1)=b; R(2,2)=c;
    return R;
}
static std::vector<Matrix3D<double>> C3vOps()   // E, 2C3, 3 sigma_v (the xz mirror and its C3 images)
{
    std::vector<Matrix3D<double>> ops;
    for (int k=0;k<3;k++) ops.push_back(Rz(2*M_PI*k/3));
    for (int k=0;k<3;k++) ops.push_back(Rz(2*M_PI*k/3)*Diag(1,-1,1));
    return ops;
}
static std::vector<Matrix3D<double>> D3dOps()   // D3 (E, 2C3, 3C2 perpendicular to z) x Ci
{
    std::vector<Matrix3D<double>> d3;
    for (int k=0;k<3;k++) d3.push_back(Rz(2*M_PI*k/3));
    for (int k=0;k<3;k++) d3.push_back(Rz(2*M_PI*k/3)*Diag(1,-1,-1));
    std::vector<Matrix3D<double>> ops=d3;
    for (const auto& R : d3) ops.push_back(R*Diag(-1,-1,-1));
    return ops;
}
// The build-time gates below time the CALLING THREAD'S CPU, not the wall (lane S 2026-12-01, CleanCode G9: the C3v gate read 24 s
// wall against 20 s at load 15-20).  Thread CPU time does not grow with the box's load and only slightly with the thread count; a
// HANG still burns it (the caller's own loop, or libomp's barrier spin), so the gates keep catching what they guard: a 2h20 build.
// Each bound sits far above the healthy cost and far below that hang.  Wall is printed beside it, for a human.
struct BuildClock
{
    std::chrono::steady_clock::time_point wall0=std::chrono::steady_clock::now();
    double cpu0=ThreadCPU();
    static double ThreadCPU() {timespec t; clock_gettime(CLOCK_THREAD_CPUTIME_ID, &t); return t.tv_sec+1e-9*t.tv_nsec;}
    double Wall() const {return std::chrono::duration<double>(std::chrono::steady_clock::now()-wall0).count();}
    double CPU () const {return ThreadCPU()-cpu0;}
};
static rvec3_t Polar(double theta, double phi) {return rvec3_t(std::sin(theta)*std::cos(phi), std::sin(theta)*std::sin(phi), std::cos(theta));}

static void ExpectLowOrderSiteGroupBuildsFast(const std::vector<Matrix3D<double>>& ops, const std::vector<rvec3_t>& bonds, const char* name)
{
    const int L=53;   // the GGA angular degree lane H's LiCoO2 run resolved
    const BuildClock timer;
    Mesh q=MakeInvariantAngularMesh(ops, L, bonds);
    const double seconds=timer.CPU();
    std::cout<<"[MEASURE] "<<name<<" ("<<ops.size()<<" ops) L="<<L<<": "<<q.size()<<" directions in "<<seconds<<" s CPU ("<<timer.Wall()<<" s wall)"<<std::endl;
    ASSERT_GT(q.size(), 0u);
    double wsum=0;
    for (size_t i=0;i<q.size();++i) {EXPECT_GT(q.Weights()[i], 0.0); wsum+=q.Weights()[i];}
    EXPECT_NEAR(wsum, 4.0*M_PI, 1e-8);
    for (const auto& R : ops)   // invariant by construction
        for (size_t i=0;i<q.size();++i)
        {
            const rvec3_t im=R*q.Points()[i];
            bool found=false;
            for (size_t j=0;j<q.size() && !found;++j)
            {
                const rvec3_t d=q.Points()[j]-im;
                found = d*d < 1e-16;
            }
            ASSERT_TRUE(found) << name << ": point " << i << " has no image";
        }
    // Exactness at the degree it was built for: the sphere moments of a few high-degree monomials (the full sweep is the expensive part).
    for (auto [a,b,c] : std::vector<std::array<int,3>>{{L-1,1,0},{0,0,L-1},{20,16,16},{2,24,26},{52,0,0}})
    {
        double Q=0;
        for (size_t i=0;i<q.size();++i)
        {
            const rvec3_t& p=q.Points()[i];
            Q+=q.Weights()[i]*std::pow(p.x,a)*std::pow(p.y,b)*std::pow(p.z,c);
        }
        EXPECT_NEAR(Q, MonomialIntegral(a,b,c), 1e-8) << name << " monomial ("<<a<<","<<b<<","<<c<<")";
    }
    EXPECT_LT(seconds, 60.0) << name << ": the site-adapted angular set must build in seconds of thread CPU (it took 2h20 in setup, 2026-11-29)";
}

TEST(InvariantAngularMesh, D3dSiteAtTheGGADegreeBuildsInSeconds)
{
    std::vector<rvec3_t> oct;   // CoO6: a trigonally squashed octahedron, three bonds up (in the sigma_d planes) and their inversion partners
    for (int k=0;k<3;k++) {const rvec3_t u=Polar(0.97, 2*M_PI*k/3+M_PI/2); oct.push_back(u); oct.push_back(u*-1.0);}
    ExpectLowOrderSiteGroupBuildsFast(D3dOps(), oct, "D3d");
}
TEST(InvariantAngularMesh, C3vSiteAtTheGGADegreeBuildsInSeconds)
{
    std::vector<rvec3_t> co3;   // O's three nearest Co, below the plane
    for (int k=0;k<3;k++) co3.push_back(Polar(2.2, 2*M_PI*k/3));
    ExpectLowOrderSiteGroupBuildsFast(C3vOps(), co3, "C3v");
}

// The moment solve is THREADED (the residual rows, the free columns' gradients, the factor's dots, the moment columns), each entry into
// its own slot with every choice made serially in index order: so the rule is the same BITS at any thread count.  O's C3v site at the
// LiCoO2 census's settled degree (L=35), serial against 4 threads, every direction and weight compared exactly.
TEST(SymmetrizeMesh, TheRuleIsBitIdenticalAcrossThreads)
{
    std::vector<rvec3_t> co3;
    for (int k=0;k<3;k++) co3.push_back(Polar(2.2, 2*M_PI*k/3));
    const int L=35;
    auto build=[&](int threads) {ScopedWorkerThreads scope(threads); return MakeInvariantAngularMesh(C3vOps(), L, co3);};
    const Mesh serial=build(1), threaded=build(4);
    ASSERT_GT(serial.size(), 0u);
    ASSERT_EQ(serial.size(), threaded.size());
    for (size_t i=0;i<serial.size();++i)
    {
        ASSERT_EQ(serial.Weights()[i], threaded.Weights()[i]) << "weight " << i;
        ASSERT_EQ(serial.Points()[i].x, threaded.Points()[i].x) << "direction " << i;
        ASSERT_EQ(serial.Points()[i].y, threaded.Points()[i].y) << "direction " << i;
        ASSERT_EQ(serial.Points()[i].z, threaded.Points()[i].z) << "direction " << i;
    }
}

// The production path on the structure that hung (lane H's LiCoO2 R3m, the deck's cell): the whole site-adapted Becke mesh at the GGA
// degree, its three site classes (Li and Co on D3d, O on C3v) under the detected group.  A small radial count: the cost is the angular sets.
TEST(SiteAdaptedBeckeMesh, LiCoO2AtTheGGADegreeBuildsInSeconds)
{
    // The deck's lattice vectors (bohr) are R-3m to 8 digits only; here they are made EXACTLY trigonal (same radius and height, angles
    // 120 degrees apart), so the cell's Cartesian ops are orthogonal to roundoff.  The 8-digit cell is the next test's.
    Matrix3D<double> A;   // columns are the lattice vectors
    const double rho=3.06886242, h=8.83585468;
    for (int i=0;i<3;i++)
    {
        const double phi=M_PI/2+2*M_PI*i/3;   // 90, 210, 330 degrees: the deck's (0, 3.069, h) and its C3 images
        A(0,i)=rho*std::cos(phi); A(1,i)=rho*std::sin(phi); A(2,i)=h;
    }
    UnitCell cell(A);
    cell.AddAtom(27, {0.5,0.5,0.5});
    cell.AddAtom(3,  {0.0,0.0,0.0});
    cell.AddAtom(8,  {0.2396,0.2396,0.2396});
    cell.AddAtom(8,  {0.7604,0.7604,0.7604});
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    const Symmetry::StructureSymmetryPtr group=GroupOf(lat);
    ASSERT_EQ(group->NumOps(), 12u) << "R-3m";
    const BuildClock timer;
    const Mesh m=MakeMesh(cell, qcMesh::BeckeXCParams(10, 2.0, 53), *group, qcMesh::MeshInvariance::FreeSymmetricNumerics);
    const double seconds=timer.CPU();
    std::cout<<"[MEASURE] LiCoO2 R-3m Becke mesh, L=53, nR=10: "<<m.size()<<" points in "<<seconds<<" s CPU ("<<timer.Wall()<<" s wall)"<<std::endl;
    EXPECT_EQ(m.NSites(), 4u);
    EXPECT_LT(seconds, 180.0) << "thread CPU; the mesh lane H's run sat 2h20 on (2026-11-29)";
}

// ...and the cell as the DECK states it: R-3m to 8 digits (2.65771281 / 1.53443121 is sqrt 3 to 4e-9), so its Cartesian site ops are
// orthogonal only to 3.6e-9 and no positive exact rule exists at any production degree (measured 2026-11-29: L = 29, 35, 41, 47, 53 all
// fail).  It used to sit in the NNLS for hours; now it fails in seconds, naming the precision and this run's way out (a FREE run).
TEST(SiteAdaptedBeckeMesh, ALatticeExactOnlyToItsStatedDigitsFailsFastAndSaysWhy)
{
    Matrix3D<double> A;
    const double v[3][3]={{2.65771281,-1.53443121,8.83585468},{0.0,3.06886242,8.83585468},{-2.65771281,-1.53443121,8.83585468}};
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) A(j,i)=v[i][j];
    UnitCell cell(A);
    cell.AddAtom(27, {0.5,0.5,0.5}); cell.AddAtom(3, {0.0,0.0,0.0}); cell.AddAtom(8, {0.2396,0.2396,0.2396}); cell.AddAtom(8, {0.7604,0.7604,0.7604});
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    const Symmetry::StructureSymmetryPtr group=GroupOf(lat);
    ASSERT_EQ(group->NumOps(), 12u) << "detected R-3m at the detector's tolerance";
    const BuildClock timer;
    std::string msg;
    try {(void)MakeMesh(cell, qcMesh::BeckeXCParams(6, 2.0, 29), *group, qcMesh::MeshInvariance::FreeSymmetricNumerics);}
    catch (const std::runtime_error& e) {msg=e.what();}
    const double seconds=timer.CPU();
    ASSERT_FALSE(msg.empty()) << "no exact rule exists for ops orthogonal only to 3.6e-9";
    EXPECT_NE(msg.find("full precision"), std::string::npos) << msg;
    EXPECT_NE(msg.find("meshSymmetric false"), std::string::npos) << "a FREE run's way out: " << msg;
    EXPECT_EQ(msg.find("imposeSymmetry"), std::string::npos) << "a free run is told nothing about imposition: " << msg;
    EXPECT_LT(seconds, 90.0) << "thread CPU (" << timer.Wall() << " s wall): fails fast, never the hours-long NNLS";
}

// THE PRODUCTION RULES DID NOT MOVE when the NNLS stopped re-forming its Gram (2026-11-29): Si's T_d and NaF's O_h site sets at the
// calibrated degree 29, each with its own bond list, against fingerprints taken from the re-forming solver.  The SUPPORT (the direction
// count) must be the same.  The weights are fixed by the solve only to its moment residual (sup norm < 1e-9), and the updated factor carries
// a fixed ridge where the re-forming one grew with the passive set: measured 1.0e-12 relative on both fingerprints (2026-11-29).  The gate,
// 1e-10 relative, sits two decades above that and below the solve's own tolerance; a changed support moves the kink moment by ~1e-5.  The fingerprints are moments no rule of
// degree 29 integrates exactly (a sharp exponential, a kink): every exact rule agrees on the polynomials, only the rule itself fixes these.
static std::array<double,2> Fingerprint(const Mesh& q)   // two moments far beyond degree 29: a sharp exponential, and |x| (a kink)
{
    std::array<double,2> f{0,0};
    for (size_t i=0;i<q.size();++i)
    {
        const rvec3_t& p=q.Points()[i];
        f[0]+=q.Weights()[i]*std::exp(10.0*(0.6*p.x+0.3*p.y+0.74*p.z));
        f[1]+=q.Weights()[i]*std::fabs(p.x+0.2*p.y);
    }
    return f;
}
static std::vector<Matrix3D<double>> TdOps()   // the 24 ops of O_h that keep a tetrahedron
{
    std::vector<Matrix3D<double>> td;
    for (const auto& R : OhOps())   // T_d = the O_h ops that map the tetrahedron (1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1) onto itself
    {
        const rvec3_t v[4]={{1,1,1},{1,-1,-1},{-1,1,-1},{-1,-1,1}};
        bool keeps=true;
        for (const auto& a : v)
        {
            const rvec3_t im=R*a;
            bool hit=false;
            for (const auto& b : v) {const rvec3_t d=im-b; if (d*d<1e-12) hit=true;}
            keeps = keeps && hit;
        }
        if (keeps) td.push_back(R);
    }
    return td;
}
TEST(InvariantAngularMesh, ProductionRulesMatchTheReformingSolver)
{
    std::vector<rvec3_t> tet, oct;
    for (const rvec3_t& v : {rvec3_t(1,1,1),rvec3_t(1,-1,-1),rvec3_t(-1,1,-1),rvec3_t(-1,-1,1)}) tet.push_back(v*(1.0/std::sqrt(3.0)));
    for (int a=0;a<3;a++) for (double sg : {1.0,-1.0}) {rvec3_t u(0,0,0); (a==0 ? u.x : a==1 ? u.y : u.z)=sg; oct.push_back(u);}
    const auto td=TdOps();
    ASSERT_EQ(td.size(), 24u);
    struct Case {const char* name; std::vector<Matrix3D<double>> ops; std::vector<rvec3_t> bonds; size_t n; std::array<double,2> fp;};
    for (const Case& c : {Case{"Si T_d", td, tet, 886, {13690.893803769164, 6.4066789649306699}},
                         Case{"NaF O_h", OhOps(), oct, 788, {13690.893803776458, 6.4062787532025336}}})
    {
        const Mesh q=MakeInvariantAngularMesh(c.ops, 29, c.bonds);
        const auto f=Fingerprint(q);
        std::cout<<std::setprecision(17)<<"[FINGERPRINT] "<<c.name<<" L=29: "<<q.size()<<" directions, fingerprints "<<f[0]<<" "<<f[1]<<std::endl;
        EXPECT_EQ(q.size(), c.n) << c.name;
        for (int i=0;i<2;i++) EXPECT_NEAR(f[i], c.fp[i], 1e-10*std::fabs(c.fp[i])) << c.name << " fingerprint " << i;
    }
}

// ★ THE FOLD MUST NOT DEPEND ON THE INDEX THAT COMPUTES IT (2026-09-06).
//
// FoldPointsPeriodic matches images through a bucket index whose resolution used to be a CONSTANT 64
// per axis.  With the mesh tolerance (1e-8) the shrink loop in its ctor never ran, so every mesh -- of
// any size, of any shape -- was indexed on a 64^3 grid.  Average occupancy looked ideal (97256 points
// in 262144 buckets = 0.37) and was meaningless: an ATOM-CENTRED RADIAL mesh is clustered, the inner
// RadialSpheres put thousands of points inside one bucket-edge of a nucleus, and every query near a nucleus
// scanned all of them.  Measured on MnO: 9.5 s per fold, two folds per Hamiltonian, 38 s of a 121 s run.
// The grid is now as fine as the tolerance allows.
//
// This gate holds the property that makes any such change safe: the ANSWER is a function of the points,
// the ops and the tolerance -- never of the bucketing.  Folding the same clustered set at three
// tolerances drives three different grids through the same orbits.
TEST(SymmetrizeMesh, TorusFoldIsIndependentOfTheBucketGridOnAClusteredMesh)
{
    // Inversion on the torus: (x,y,z) -> (-x,-y,-z) mod 1.  Pairs +r with 1-r; fixes the origin.
    Matrix3D<double> mI; mI(0,0)=mI(1,1)=mI(2,2)=-1.0;
    Matrix3D<double> E;
    const std::vector<SL::SymOp> ops = {{E, rvec3_t(0,0,0)}, {mI, rvec3_t(0,0,0)}};

    // A RADIALLY CLUSTERED set spanning five decades -- the shape a Becke mesh has and a uniform grid
    // does not.  Plus one point sitting exactly on a fine-grid bucket face (3/2^20), so the query and
    // its image can land on opposite sides of a boundary: the 3x3x3 neighbourhood is what must catch it.
    std::vector<rvec3_t> pts = {rvec3_t(0,0,0)};
    for (double r : {1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 0.1, 0.2, 3.0/1048576.0})
    {
        pts.push_back(rvec3_t(r,0,0));
        pts.push_back(rvec3_t(1.0-r,0,0));     // its inversion partner, written explicitly
    }
    const size_t nPairs = (pts.size()-1)/2;    // every r contributes one 2-orbit; the origin is fixed

    std::vector<size_t> reps;
    std::vector<std::vector<int>> stars;
    for (double tol : {1e-9, 1e-8, 1e-7})      // three tolerances => three different bucket grids
    {
        SL::Fold f = SL::FoldPointsPeriodic(pts, ops, tol);
        reps.push_back(f.Reps());
        stars.push_back(std::vector<int>(f.starSize.begin(), f.starSize.end()));
    }
    EXPECT_EQ(reps[0], nPairs+1);              // the pairs, plus the self-inverse origin
    EXPECT_EQ(reps[0], reps[1]);
    EXPECT_EQ(reps[1], reps[2]);               // ...and the grid never enters the answer
    EXPECT_EQ(stars[0], stars[1]);
    EXPECT_EQ(stars[1], stars[2]);

    // Every non-origin orbit really is a PAIR -- so the clustered points were resolved as distinct,
    // not collapsed by a coarse bucket, and the partners were found, not orphaned.
    SL::Fold f = SL::FoldPointsPeriodic(pts, ops, 1e-8);
    size_t pairs=0, fixedPts=0;
    for (size_t o=0; o<f.Reps(); ++o) (f.starSize[o]==2 ? pairs : fixedPts)++;
    EXPECT_EQ(pairs, nPairs);
    EXPECT_EQ(fixedPts, 1u);
}

TEST(SymmetrizeMesh, TorusFoldMatchesAcrossTheCellBoundary)
{
    // {E|(3/4,3/4,3/4)} maps (1/2,1/2,1/2) -> (5/4,..) == (1/4,..) mod 1: only the TORUS fold merges.
    std::vector<rvec3_t> pts = {rvec3_t(0.50,0.50,0.50), rvec3_t(0.25,0.25,0.25)};
    Matrix3D<double> E;
    std::vector<SL::SymOp> ops = {{E, rvec3_t(0,0,0)}, {E, rvec3_t(0.75,0.75,0.75)}};

    SL::Fold torus = SL::FoldPointsPeriodic(pts, ops, 1e-9);
    EXPECT_EQ(torus.Reps(), 1u);
    EXPECT_EQ(torus.starSize[0], 2);

    SL::Fold plain = SL::FoldPoints(pts, ops, 1e-9);     // no wrap: no merge
    EXPECT_EQ(plain.Reps(), 2u);
}

// The invariance contract AT SCALE (production angular recipe L=29): with tens of thousands of
// points, eps-BORDERLINE tail-drop decisions in the Becke builder flip inconsistently across orbit
// partners (bit-different rotated distances) -- measured 212 orphaned points at nR=40/L=29 before
// the orbit-consistency filter in the group-taking MakeMesh(cell, mp, group).  This gate holds the cured contract:
// UnmatchedCounts identically zero at a recipe big enough to exercise the borderline channel.
// (The full production growth measure, one-off 2026-08-02: adapted 49172 vs plain 25007 = 1.97x,
// the dirs-ratio asymptote of the ProductionL29Growth angular gate above.)
TEST(SiteAdaptedBeckeMesh, ProductionAngularRecipeInvariantAfterTailDrop)
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    const SL::SpaceGroup& sg = lat.GetSpaceGroup();
    const Symmetry::StructureSymmetryPtr group=GroupOf(lat);

    qcMesh::MeshParams mp;
    mp.cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Becke);
    mp.radial=qcMesh::RadialKind::MHL; mp.nRadial=15; mp.mhl_m=2; mp.mhl_alpha=2.0;
    mp.angular=qcMesh::AngularKind::GaussLegendre; mp.angularDegree=29;

    Mesh adapted = MakeMesh(cell, mp, *group, qcMesh::MeshInvariance::ImposedSymmetry);
    ASSERT_GT(adapted.size(), 10000u);
    for (int bad : UnmatchedCounts(adapted, sg)) EXPECT_EQ(bad, 0);
}

// ★ THE GROUP AXIOM NOTHING USED TO CHECK (2026-09-07).  Every star-average assumes its op set is a
// GROUP -- that is what makes it a PROJECTOR.  Detect used to keep the FIRST valid tau per W ("the
// primitive-cell assumption"), and on a non-primitive cell tau is defined only MODULO the internal
// translations, so arbitrary per-W representatives did not compose: a Si 2x2x2 supercell got 48 ops with
// 864 of 2304 products outside the set, and its SCF diverged to +215 Ha from the first Fock.
// Detect now keeps every coset; this gate holds the axiom, and the op COUNTS pin the physics.
TEST(SupercellSymmetry, DetectedOpSetIsAGroupOnNonPrimitiveCellsToo)
{
    FCCUnitCell prim(10.26);
    prim.AddAtom(14,{0.00,0.00,0.00});
    prim.AddAtom(14,{0.25,0.25,0.25});

    for (ivec3_t n : {ivec3_t(1,1,1), ivec3_t(2,2,1), ivec3_t(2,2,2)})
    {
        UnitCell cell=Supercell(prim, n);
        std::vector<SL::AtomSite> basis;
        for (const Site& a : cell.Sites()) basis.push_back(SL::AtomSite{14, cell.ToFractional(a.R), 0});
        SL::SpaceGroup sg=SL::SpaceGroup::Detect(cell.GetCellMatrix(), basis);

        auto wrap=[](double x){double r=x-floor(x); return r<1.0?r:0.0;};
        auto near0=[](double v){return fabs(v)<1e-6 || fabs(v-1.0)<1e-6;};
        auto same=[&](const SL::SymOp& a, const SL::SymOp& b)
        {
            for (int r=0;r<3;r++) for (int c=0;c<3;c++) if (fabs(a.W(r,c)-b.W(r,c))>1e-6) return false;
            return near0(wrap(a.tau.x-b.tau.x)) && near0(wrap(a.tau.y-b.tau.y)) && near0(wrap(a.tau.z-b.tau.z));
        };
        size_t missing=0;
        for (const auto& p1 : sg.Ops())
        for (const auto& p2 : sg.Ops())
        {
            SL::SymOp prod; prod.W=p1.W*p2.W;
            const rvec3_t t=p1.W*p2.tau;
            prod.tau=rvec3_t(wrap(t.x+p1.tau.x), wrap(t.y+p1.tau.y), wrap(t.z+p1.tau.z));
            bool found=false;
            for (const auto& q : sg.Ops()) if (same(prod,q)) {found=true; break;}
            if (!found) missing++;
        }
        std::cout<<"[probe] "<<n.x<<"x"<<n.y<<"x"<<n.z<<"  atoms="<<cell.GetNumAtoms()
                 <<"  |ops|="<<sg.Order()<<"  products NOT in the set: "<<missing
                 <<" of "<<sg.Order()*sg.Order()<<std::endl;
        // ★ A DETECTED OP SET MUST BE A GROUP -- FOR EVERY CELL, PRIMITIVE OR NOT.  The carve-out that
        // used to sit here (2x2x2 failing with 864 of 2304 products outside the set) WAS the acceptance
        // test for the supercell fix, and it is gone because Detect now keeps every tau coset.
        EXPECT_EQ(missing, 0u) << "detected op set is not closed under composition";
        // And the count is the physical one: a supercell describes the SAME crystal, so its group in the
        // larger setting is the primitive group TIMES the internal translations.  Si 2x2x2 = 48 x 8.
        if (n.x==1 && n.y==1 && n.z==1) EXPECT_EQ(sg.Order(),  48u);
        if (n.x==2 && n.y==2 && n.z==2) EXPECT_EQ(sg.Order(), 384u);
    }
}

// ★ IS THE PLAIN LEBEDEV SET ALREADY INVARIANT UNDER THE SITE GROUP? (2026-09-07)
// W2b builds a SITE-ADAPTED angular rule so the mesh is invariant by construction.  But Lebedev grids are
// built from OCTAHEDRAL orbits, so they carry full O_h symmetry about the coordinate axes -- and Si
// diamond's site group is T_d, a SUBGROUP of O_h aligned with those same axes.  If the stock rule is
// already invariant here, the adapted construction is buying invariance we already had, at 886 directions
// per atom against Lebedev's 302 (2.9x) -- an efficiency question, not a correctness one.
TEST(InvariantAngularMesh, StockLebedevIsAlreadyInvariantUnderSiTdSiteGroup)
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    const SL::SpaceGroup& sg = lat.GetSpaceGroup();
    const Matrix3D<double>& A = cell.GetCellMatrix();
    const Matrix3D<double> Ainv = Invert(A);
    std::vector<Matrix3D<double>> siteOps;
    for (const auto& op : sg.SiteStabilizer(rvec3_t(0,0,0))) siteOps.push_back(A*op.W*Ainv);
    ASSERT_EQ(siteOps.size(), 24u);                       // T_d

    qcMesh::MeshParams mp;
    mp.angular=qcMesh::AngularKind::Lebedev; mp.angularDegree=29;
    qcMesh::AngularMesh leb = qcMesh::MakeAngular(mp);   // the STOCK rule the free path uses

    // Invariance of a DIRECTION set: every rotated direction must coincide with a member.
    size_t unmatched=0;
    for (const auto& R : siteOps)
        for (size_t i=0;i<leb.size();++i)
        {
            const rvec3_t d = R*leb.Dirs()[i];
            bool found=false;
            for (size_t j=0;j<leb.size();++j)
            {
                const rvec3_t e=leb.Dirs()[j];
                if ((d.x-e.x)*(d.x-e.x)+(d.y-e.y)*(d.y-e.y)+(d.z-e.z)*(d.z-e.z) < 1e-16) {found=true;break;}
            }
            if (!found) unmatched++;
        }
    std::cout<<"[angmesh] Lebedev-29 dirs="<<leb.size()<<"  unmatched under T_d: "<<unmatched<<std::endl;
    EXPECT_EQ(unmatched, 0u) << "the stock Lebedev rule is NOT invariant under this site group";
}

// ★ THE SUPERCELL MESH MUST BE THE PRIMITIVE MESH, REPLICATED (user, 2026-09-07):
// "Any of the 8 unit cells in the 2x2x2 run should have exactly the same Becke grid as the 1x1x1 run."
// A DIRECT structural check on imposed supercell symmetry -- no energies, no SCF, no tolerance to argue
// about.  Both cells imposed, same recipe.
//
// ▶ WHAT THIS TEST OWNS is the GROUP-LEVEL bookkeeping: the site stabiliser is setting-independent, the
// supercell space group is 8x the primitive one, and the two grids have the counts that implies.  The
// POINT-BY-POINT comparison -- and the site-block/atom-label semantics it needs first -- lives in
// src/MeshFactory/tests/BeckeMeshUT.C, which settled all of it on 2026-09-08:
//   * a site block IS its own atom's radial x angular product grid, WRAPPED into the home cell
//     (`kpt = r - A*n0`), so `|point - atom|` is not the offset and must be recovered modulo the lattice;
//   * recovered that way both Si sites -- the CORNER atom at (0,0,0) and the interior one -- decompose
//     onto the same 7 radial nodes, and each block decomposes about its OWN atom and no other;
//   * folded into the primitive cell the 2x2x2 grid IS the 1x1x1 grid replicated, free AND imposed, to
//     6e-15 in position, with weights inside the partition's own eps.
// ⛔ RETRACTED, do not re-derive: the earlier "826 of 868 per-atom offsets differ" claim, and the
// "199 distinct radii on the corner atom, span [0.0247, 17.75]" that followed it.  Both measured the
// WRAPPED coordinate as if it were the offset; the corner atom looked worse only because an atom at
// (0,0,0) has its whole grid straddling three cell faces.  There is no corner-atom defect here.
TEST(InvariantAngularMesh, SupercellBeckeGridIsThePrimitiveGridReplicated)
{
    auto build=[](const UnitCell& cell)
    {
        Lattice_3D lat(cell, ivec3_t(1,1,1));
        const Symmetry::StructureSymmetryPtr group=GroupOf(lat);
        return std::make_pair(MakeMesh(cell, qcMesh::BeckeXCParams(10, 2.0, 11), *group, qcMesh::MeshInvariance::ImposedSymmetry), group->NumOps());
    };

    FCCUnitCell prim(10.26);
    prim.AddAtom(14,{0.00,0.00,0.00});
    prim.AddAtom(14,{0.25,0.25,0.25});
    UnitCell sup = Supercell(prim, ivec3_t(2,2,2));

    // The SITE symmetry must be setting-independent: a translation never stabilises a point, so the
    // stabiliser of a Si site is T_d in both cells even though the SPACE groups differ by 8x.
    Lattice_3D latP(prim, ivec3_t(1,1,1)), latS(sup, ivec3_t(1,1,1));
    EXPECT_EQ(latP.GetSpaceGroup().SiteStabilizer(rvec3_t(0,0,0)).size(),
              latS.GetSpaceGroup().SiteStabilizer(rvec3_t(0,0,0)).size())
        << "site symmetry changed with the cell setting -- the site-adapted mesh cannot then agree";

    auto [meshP, nOpsP] = build(prim);
    auto [meshS, nOpsS] = build(sup);
    std::cout<<"[mesh] primitive: "<<meshP.size()<<" pts, "<<meshP.NSites()<<" sites, "<<nOpsP<<" ops"
             <<"   supercell: "<<meshS.size()<<" pts, "<<meshS.NSites()<<" sites, "<<nOpsS<<" ops"<<std::endl;

    ASSERT_EQ(meshP.NSites(),  2u);
    ASSERT_EQ(meshS.NSites(), 16u);
    EXPECT_EQ(meshS.size(), 8*meshP.size()) << "the supercell grid is not the primitive grid replicated";
    EXPECT_EQ(nOpsS, 8*nOpsP)               << "the supercell group is not the primitive group x 8";
}

//---------------------------------------------------------------------------------------
// THE DROP, DECIDED PER STABILIZER ORBIT (StabilizerOrbitReps; lane S 2026-12-11, replacing lane B's 2026-12-08 closure of the keep set).
// A representative site's points that its own stabilizer maps onto each other carry independently computed partition weights, equal only
// to roundoff, so a threshold could keep one and drop its image.  The builds now compute the weight ONCE per (RadialSphere, orbit) at the
// orbit's representative and copy it, so the drop is per orbit by construction; this gate pins the representatives that makes it so.
// Shown on the template that pinned the straddle (9 directions under C4 about z): orbit A (0..3), orbit B (4..7), the axis (8).
TEST(SymmetrizeMesh, EachDirectionsOrbitRepresentativeIsTheLowestIndexItsStabilizerMapsItOnto)
{
    const Matrix3D<double> E(1,0,0, 0,1,0, 0,0,1), C4(0,-1,0, 1,0,0, 0,0,1);
    const std::vector<Matrix3D<double>> stab={E, C4, C4*C4, C4*C4*C4};
    const double b=std::sqrt(5.25);
    const std::vector<rvec3_t> d={ {1,0,0}, {0,1,0}, {-1,0,0}, {0,-1,0},                              // A: 0..3
                                   {2/b,1/b,0.5/b}, {-1/b,2/b,0.5/b}, {-2/b,-1/b,0.5/b}, {1/b,-2/b,0.5/b},  // B: 4..7 (C4 images in order)
                                   {0,0,1} };                                                         // the axis: 8
    rvec3vec_t dirs(d.size()); for (size_t j=0; j<d.size(); j++) dirs[j]=d[j];
    const std::vector<size_t> want={0,0,0,0, 4,4,4,4, 8};
    EXPECT_EQ(StabilizerOrbitReps(dirs, stab, 1e-8), want) << "one weight per orbit: a threshold keeps or drops each orbit WHOLE";

    // The identity alone (or no stabilizer) makes every direction its own orbit; an angular set that is NOT invariant under the stabilizer
    // is a broken invariant, and throws.
    const std::vector<size_t> self={0,1,2,3,4,5,6,7,8};
    EXPECT_EQ(StabilizerOrbitReps(dirs, {E}, 1e-8), self);
    EXPECT_EQ(StabilizerOrbitReps(dirs, {},  1e-8), self);
    rvec3vec_t bent=dirs; bent[1]=rvec3_t(0.1,1,0)/norm(rvec3_t(0.1,1,0));
    EXPECT_THROW(StabilizerOrbitReps(bent, stab, 1e-8), std::logic_error);
}

// THE IMAGES ARE MATCHED ON THE UNIT SPHERE, so the representatives hold at ANY radius (lane B 2026-12-09).  TeF6's (300, GL77, MHL m 3)
// mesh put its last RadialSphere at 5.3e7 bohr, where a GaussLegendre direction's ~1e-16 roundoff is ~1e-8 bohr: a POINT match at an absolute 1e-8
// bohr threw "no image".  StabilizerOrbitReps takes the DIRECTIONS only, so no radius can reach it; here: the GL degree-77 set in an
// arbitrary frame Q under Q D2h Q^T (roundoff in every direction), whose orbits must come out whole with one shared representative.
TEST(SymmetrizeMesh, TheOrbitRepresentativesOfARotatedGL77SetUnderD2hAreWholeOrbits)
{
    qcMesh::MeshParams mp; mp.angular=qcMesh::AngularKind::GaussLegendre; mp.angularDegree=77;
    const qcMesh::AngularMesh ang=qcMesh::MakeAngular(mp);
    const rvec3_t n=rvec3_t(0.3,-0.7,0.5)/norm(rvec3_t(0.3,-0.7,0.5));
    const double c=std::cos(0.9), s=std::sin(0.9), t=1.0-c;
    const Matrix3D<double> Q(t*n.x*n.x+c,     t*n.x*n.y-s*n.z, t*n.x*n.z+s*n.y,
                             t*n.x*n.y+s*n.z, t*n.y*n.y+c,     t*n.y*n.z-s*n.x,
                             t*n.x*n.z-s*n.y, t*n.y*n.z+s*n.x, t*n.z*n.z+c);
    std::vector<Matrix3D<double>> stab;
    for (double a : {1.0,-1.0}) for (double b : {1.0,-1.0}) for (double cz : {1.0,-1.0})
        stab.push_back(Q*Matrix3D<double>(a,0,0, 0,b,0, 0,0,cz)*Transpose(Q));
    const size_t nA=ang.size();
    rvec3vec_t dirs(nA); for (size_t j=0; j<nA; j++) dirs[j]=Q*ang.Dirs()[j];

    std::vector<size_t> rep;
    ASSERT_NO_THROW(rep=StabilizerOrbitReps(dirs, stab, 1e-8));
    ASSERT_EQ(rep.size(), nA);
    size_t nontrivial=0;
    for (size_t j=0; j<nA; j++)
    {
        EXPECT_LE(rep[j], j);
        EXPECT_EQ(rep[rep[j]], rep[j]) << "a representative is its own";
        // The orbit, found independently: every image of j (matched at 1e-12 on the sphere) has j's representative, which is the lowest.
        size_t lowest=j;
        for (const auto& W : stab)
            for (size_t jj=0; jj<nA; jj++)
                if (norm(dirs[jj]-W*dirs[j])<1e-12) {EXPECT_EQ(rep[jj], rep[j]) << "direction " << j << " and its image " << jj; lowest=std::min(lowest, jj);}
        EXPECT_EQ(rep[j], lowest) << "direction " << j;
        nontrivial+= rep[j]!=j;
    }
    EXPECT_GT(nontrivial, 0u) << "the stabilizer merged no directions: the gate tests nothing";
}
