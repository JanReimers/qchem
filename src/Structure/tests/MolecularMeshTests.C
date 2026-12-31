// File: src/Structure/tests/MolecularMeshTests.C  Acceptance tests for the Becke molecular mesh.
//
// The mirror of the old MoleculeMesh bug: a homonuclear dimer at separation -> 0 must integrate to
// the SINGLE-atom result, and a well-separated dimer must be ADDITIVE (= 2 x the atom).
#include "gtest/gtest.h"
#include <cmath>
#include <cstdio>
#include <algorithm>
#include <vector>
#include <memory>
#include <stdexcept>

import qchem.Structure;                 // Molecule, Atom, Structure
import qchem.Constants;   // π, π32
import qchem.UnitCell;                   // UnitCell (uniform periodic mesh)
import qchem.Mesh.Quadrature;          // qcMesh::Integrate (over qcMath ScalarFunction)
import qchem.Reporting;                 // report::Scope: the mesh files its fields one level into the caller's scope
import qchem.LatticePoints;   // LatticePointsInSphere (V-STRUCTURE-ISP F2: images off the cell)
import qchem.Structure.MeshFactory;   // MakeMesh, StructureMeshMaker<S> (V-MESH-FACTORY)
import qchem.Lattice_3D.Imposition;   // ResolveImposition: a crystal run's groups (the strain gate)
import qchem.Mesh.CoulombOperator;   // the radial Poisson solve and its folded decorator (the δ-fit Hartree on the representatives)
import qchem.Mesh.Radial;            // MakeRadial / MakeAngular: the rules a SiteMultipoles reads
import qchem.Mesh.Angular;
import qchem.Parallel;               // ScopedWorkerThreads (the periodic response's thread-invariance gate)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
using namespace qchem;

// Note: this TU sees BOTH the old global `Mesh`/`MeshParams` (via qchem.Structure) and the new
// qcMesh::* -- so we qualify qcMesh:: throughout and never name a bare Mesh/MeshParams.

namespace
{
// Gaussian exp(-|r-c|^2); integral over R^3 = pi^{3/2}.
class GaussAt : public ScalarFunction<double>
{
    rvec3_t itsC;
public:
    explicit GaussAt(const rvec3_t& c) : itsC(c) {}
    double  operator()(const rvec3_t& r) const override {double m=norm(r-itsC); return std::exp(-m*m);}
};

// Sum of two unit Gaussians centred at a and b; integral = 2 pi^{3/2}.
class TwoGauss : public ScalarFunction<double>
{
    rvec3_t itsA, itsB;
public:
    TwoGauss(const rvec3_t& a, const rvec3_t& b) : itsA(a), itsB(b) {}
    double  operator()(const rvec3_t& r) const override
    { double ma=norm(r-itsA), mb=norm(r-itsB); return std::exp(-ma*ma)+std::exp(-mb*mb); }
};

qcMesh::MeshParams Params()
{
    qcMesh::MeshParams mp;
    mp.radial=qcMesh::RadialKind::MHL; mp.nRadial=40; mp.mhl_m=2; mp.mhl_alpha=2.0;
    mp.angular=qcMesh::AngularKind::Lebedev; mp.angularDegree=7;   // the 24-direction rule (was nAngular=24)
    return mp;
}
} //anon

// The bug's mirror: two coincident atoms must integrate to exactly the single-atom result.
TEST(MolecularMesh, CoincidentDimerEqualsAtom)
{
    qcMesh::MeshParams mp=Params();
    rvec3_t o(0,0,0);

    Atom a(1,o);
    auto m1=MakeMesh(a, mp);

    Molecule dimer;
    dimer.Insert(Site{1, o});
    dimer.Insert(Site{1, o});          // right on top of each other (R_ab = 0)
    auto m2=MakeMesh(dimer, mp);

    GaussAt g(o);
    double I1=qcMesh::Integrate(m1,g);
    double I2=qcMesh::Integrate(m2,g);
    EXPECT_NEAR(I2,I1,1e-12);             // coincident dimer == single atom (no 0/0 corruption)
    EXPECT_NEAR(I1,π32,1e-4);            // and both reproduce integral exp(-r^2) d^3r = pi^{3/2}
}

// Additivity: a well-separated dimer integrates the sum of two atom-centred Gaussians to 2 pi^{3/2}.
TEST(MolecularMesh, SeparatedDimerIsAdditive)
{
    qcMesh::MeshParams mp=Params();
    rvec3_t RA(-8,0,0), RB(8,0,0);

    Molecule dimer;
    dimer.Insert(Site{1, RA});
    dimer.Insert(Site{1, RB});
    auto m=MakeMesh(dimer, mp);

    TwoGauss f(RA,RB);
    EXPECT_NEAR(qcMesh::Integrate(m,f),2*π32,1e-3);
}

// A far second atom must not corrupt the integral of a function localised on the first.
TEST(MolecularMesh, FarAtomDoesNotCorrupt)
{
    qcMesh::MeshParams mp=Params();
    rvec3_t RA(-8,0,0), RB(8,0,0);

    Molecule dimer;
    dimer.Insert(Site{1, RA});
    dimer.Insert(Site{1, RB});
    auto m=MakeMesh(dimer, mp);

    GaussAt g(RA);                        // localised on atom A only
    EXPECT_NEAR(qcMesh::Integrate(m,g),π32,1e-3);
}

// ---- The uniform periodic (UnitCell) mesh -----------------------------------------------------------
namespace
{
// f == 1 everywhere: its cell integral is exactly the cell volume Omega (validates the equal weights
// sum to Omega for ANY n).
class One : public ScalarFunction<double>
{
public:
    double  operator()(const rvec3_t&) const override {return 1.0;}
};

// cos^2(2 pi x / a): a smooth cell-periodic field on a cubic cell of edge a.  Exact cell integral = Omega/2
// (cos^2 = 1/2 + 1/2 cos(4 pi x/a), and the cos term averages to zero over the cell).  The midpoint rule
// integrates it exactly for n >= 3 points per axis -- a strong check that the fractional-midpoint mapping
// and weights are right.
class CosSqX : public ScalarFunction<double>
{
    double itsA;
public:
    explicit CosSqX(double a) : itsA(a) {}
    double  operator()(const rvec3_t& r) const override { double c=std::cos(2*π*r.x/itsA); return c*c; }
};
} //anon

// Uniform mesh: the equal weights must sum to the cell volume (Omega = a^3 for a cubic cell).
TEST(LatticeMesh, UniformCellIntegratesConstantToVolume)
{
    const double a=5.0;
    UnitCell cell(a);
    qcMesh::MeshParams mp; mp.nUniform=8;
    auto m=MakeMesh(cell, mp);

    EXPECT_EQ(m.size(), size_t(8*8*8));
    EXPECT_NEAR(qcMesh::Integrate(m,One()), a*a*a, 1e-9);   // sum of weights = Omega
}

// A smooth cell-periodic integrand: the midpoint rule is exact -> Omega/2.
TEST(LatticeMesh, UniformCellIntegratesPeriodicCosine)
{
    const double a=5.0;
    UnitCell cell(a);
    qcMesh::MeshParams mp; mp.nUniform=6;
    auto m=MakeMesh(cell, mp);

    EXPECT_NEAR(qcMesh::Integrate(m,CosSqX(a)), 0.5*a*a*a, 1e-9);
}

// Item H: with a physical eCut set, nUniform is DERIVED from the Nyquist bound n = ceil(2 a sqrt(2 eCut)/pi)
// (a = longest edge, x2 for density bandwidth) and the manual nUniform is ignored.  The longest edge binds
// an isotropic n, so a cubic cell's three axes share it.
TEST(LatticeMesh, ECutDerivesNyquistDivisions)
{
    const double a=6.0, eCut=8.0;
    UnitCell cell(a);
    qcMesh::MeshParams mp; mp.nUniform=3; mp.eCut=eCut;   // nUniform deliberately too small -> must be ignored
    auto m=MakeMesh(cell, mp);

    const int nExpect=int(std::ceil(2.0*a*std::sqrt(2.0*eCut)/π));
    EXPECT_EQ(m.size(), size_t(nExpect)*nExpect*nExpect);
    EXPECT_GT(nExpect, 3);                                 // and the manual nUniform=3 was NOT used
    EXPECT_NEAR(qcMesh::Integrate(m,One()), a*a*a, 1e-9);  // still a valid volume quadrature
}

// The derived grid is alias-free BY CONSTRUCTION for a field at the density bandwidth: cos^2(2pi x/a) has a
// component at G = 4pi/a (|G|^2/2 = 8pi^2/a^2 ~ 2.19 a.u. for a=6), well under the density bandwidth eCut
// resolves, so the midpoint rule integrates it exactly.
TEST(LatticeMesh, ECutGridIsAliasFreeForDensityBandwidth)
{
    const double a=6.0, eCut=8.0;
    UnitCell cell(a);
    qcMesh::MeshParams mp; mp.eCut=eCut;
    auto m=MakeMesh(cell, mp);

    EXPECT_NEAR(qcMesh::Integrate(m,CosSqX(a)), 0.5*a*a*a, 1e-9);
}

// ---- The periodic Becke (UnitCell) mesh -------------------------------------------------------------------
namespace
{
// Lattice-summed Gaussians on the cell's atom sites: f(r) = sum_{a,L} exp(-alpha |r - R_a - L|^2), a smooth
// cell-periodic field whose exact cell integral is natom (pi/alpha)^{3/2} (each site contributes one full
// Gaussian per cell).  The image sum is epsilon-converged by magnitude (exp(-alpha d^2) < tiny).
class LatticeGauss : public ScalarFunction<double>
{
    double          itsAlpha;
    std::vector<rvec3_t> itsSites;   // all images within the significant range of every cell point
public:
    LatticeGauss(const UnitCell& cell, double alpha) : itsAlpha(alpha)
    {
        // Significant range from any point in the home cell: exp(-alpha d^2) >= 1e-16.  The home cell
        // (fractional [0,1)^3) reaches out to its farthest corner, so cover that plus the Gaussian reach.
        double rCorner=0;
        for (int c=0; c<8; c++)
            rCorner=std::max(rCorner, norm(cell.ToCartesian(rvec3_t(c&1,(c>>1)&1,(c>>2)&1))));
        double range=std::sqrt(37.0/itsAlpha)+rCorner;
        for (auto n : LatticePointsInSphere(cell, range))
        {
            rvec3_t L=cell.ToCartesian(rvec3_t(n.x,n.y,n.z));
            for (const Site& a : cell.Sites()) itsSites.push_back(a.R+L);
        }
    }
    double  operator()(const rvec3_t& r) const override
    {
        double f=0;
        for (const auto& s : itsSites) {double d2=norm(r-s); f+=std::exp(-itsAlpha*d2*d2);}
        return f;
    }
};

// The periodic-Becke test resolution: MHL nr=40 radial, GaussLegendre L=29 angular -- PINNED to GL
// deliberately, so these tests stay bit-stable across angular-scheme default changes (the GPW gate
// recipe qcMesh::BeckeXCParams flipped its default to the Lebedev tables 2026-08-17, R2.15; the
// canonical tables now reach degree 35, so the old "they stop at L=11" reason is history).
// (EulerMaclaren, also degree-less, was retired 2026-08-07.)  The fuzzy Voronoi switching layer is
// angular-quadrature limited (see Mesh_Angular audits).
qcMesh::MeshParams BeckeParams()
{
    qcMesh::MeshParams mp=Params();
    mp.cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Becke);
    mp.angular=qcMesh::AngularKind::GaussLegendre;
    mp.angularDegree=29;
    return mp;
}
} //anon

// The Si-gate FCC diamond cell + its periodic Becke mesh, built ONCE and shared by the acceptance
// tests below (the ~45 s partition build is the expensive part; the integrals are cheap).
struct FCCBecke
{
    FCCUnitCell cell;
    qcMesh::Mesh mesh;
    FCCBecke() : cell(10.26)
    {
        cell.AddAtom(14, rvec3_t(0,0,0));
        cell.AddAtom(14, rvec3_t(0.25,0.25,0.25));
        mesh=MakeMesh(cell, BeckeParams());
    }
    static const FCCBecke& Get() {static FCCBecke f; return f;}
};

// Partition-of-unity sanity: the lattice translates of the weighted per-atom grids tile the crystal, so a
// constant integrates to the cell volume Omega.  (This is quadrature-limited, not partition-limited: the
// cell functions are smooth but not band-limited, so the tolerance is the mesh's, not machine's --
// measured -2.9e-4 at nr=40/GL-29 on the sparse single-atom cell, the partition-switching worst case.)
TEST(LatticeMesh, BeckeCellIntegratesConstantToVolume)
{
    const double a=6.0;
    UnitCell cell(a);
    cell.AddAtom(1, rvec3_t(0,0,0));
    auto m=MakeMesh(cell, BeckeParams());

    EXPECT_NEAR(qcMesh::Integrate(m,One())/(a*a*a), 1.0, 1e-3);
}

// Two-atom (diamond FCC) cell: a smooth lattice-summed Gaussian must integrate to natom (pi/alpha)^{3/2}.
TEST(LatticeMesh, BeckeFCCIntegratesLatticeGaussian)
{
    const auto& f=FCCBecke::Get();
    const double alpha=1.0, exact=2*std::pow(π/alpha,1.5);
    EXPECT_NEAR(qcMesh::Integrate(f.mesh,LatticeGauss(f.cell,alpha))/exact, 1.0, 1e-4);
}

// The reason the Becke grid exists: a SHARP atom-centred field (alpha=100, the two-scale integrand that
// explodes the uniform grid) is captured by the dense radial region at ordinary point counts.  The uniform
// mesh at the same total point count misses it badly.
TEST(LatticeMesh, BeckeCapturesSharpCoreField)
{
    const auto& f=FCCBecke::Get();
    const double alpha=100.0, exact=2*std::pow(π/alpha,1.5);
    LatticeGauss sharp(f.cell,alpha);
    EXPECT_NEAR(qcMesh::Integrate(f.mesh,sharp)/exact, 1.0, 1e-4);

    qcMesh::MeshParams um; um.nUniform=int(std::ceil(std::cbrt(double(f.mesh.size()))));
    auto u=MakeMesh(f.cell, um);         // uniform grid at the SAME total point count
    EXPECT_GT(std::fabs(qcMesh::Integrate(u,sharp)/exact-1.0), 1e-2);
}

// Wrapped emission: every Becke point lies in the home cell (fractional coordinates in [0,1)).
TEST(LatticeMesh, BeckePointsAreWrappedIntoHomeCell)
{
    const auto& f=FCCBecke::Get();
    for (size_t q=0; q<f.mesh.size(); q++)
    {
        rvec3_t fr=f.cell.ToFractional(f.mesh.Points()[q]);
        EXPECT_GE(fr.x,-1e-12); EXPECT_LT(fr.x,1.0+1e-12);
        EXPECT_GE(fr.y,-1e-12); EXPECT_LT(fr.y,1.0+1e-12);
        EXPECT_GE(fr.z,-1e-12); EXPECT_LT(fr.z,1.0+1e-12);
    }
}

// ---- SITE BLOCKS: the partition an atom-centred mesh already carries (doc/OpenWork.md Step 0a) --------
//
// A Becke mesh IS a union of per-centre grids whose weights already fold in that centre's partition
// function w_A(r) -- that is the scheme's defining identity, Integral f = Sum_A Integral w_A f.  Recording
// which block came from which centre costs one index per atom and turns "the atomic moment/charge" from a
// point sample of a field into a genuine integral.  These three gates pin the contract.

// (1) STRUCTURE: one block per atom, contiguous, covering the whole mesh.
TEST(LatticeMesh, BeckeSiteBlocksPartitionTheMesh)
{
    const auto& f=FCCBecke::Get();
    ASSERT_EQ(f.mesh.NSites(), 2u) << "one site block per atom of the FCC diamond cell";
    EXPECT_EQ(f.mesh.SiteBegin(0), 0u);
    EXPECT_EQ(f.mesh.SiteEnd(f.mesh.NSites()-1), f.mesh.size());
    for (size_t a=0; a+1<f.mesh.NSites(); a++)
        EXPECT_EQ(f.mesh.SiteEnd(a), f.mesh.SiteBegin(a+1)) << "blocks must be contiguous, site " << a;
    for (size_t a=0; a<f.mesh.NSites(); a++)
        EXPECT_GT(f.mesh.SiteEnd(a), f.mesh.SiteBegin(a)) << "site " << a << " kept no points";
}

// (2) THE DEFINING IDENTITY: Sum_A Integral w_A f == Integral f, for a non-trivial f.  This is what makes a
// per-site integral a decomposition of the total rather than an independent (and arbitrary) quantity.
TEST(LatticeMesh, BeckeSiteIntegralsSumToTheTotal)
{
    const auto& f=FCCBecke::Get();
    const double alpha=1.0;
    LatticeGauss g(f.cell,alpha);
    rvec_t fv(f.mesh.size());
    for (size_t q=0; q<f.mesh.size(); q++) fv[q]=g(f.mesh.Points()[q]);

    rvec_t site=qcMesh::SiteIntegrals(f.mesh, fv);
    ASSERT_EQ(site.size(), f.mesh.NSites());
    double sum=0.0; for (size_t a=0;a<site.size();a++) sum+=site[a];
    // Exact to roundoff: both sides are the SAME sum of w_q f_q, only regrouped by block.
    EXPECT_NEAR(sum, qcMesh::Integrate(f.mesh,g), 1e-12*std::fabs(sum));
}

// (3) EQUIVALENT SITES GET EQUAL SHARES.  The two Si of the diamond cell are crystallographically
// equivalent, so each must own half the cell volume and half of any lattice-symmetric field.  This is the
// site-resolved check the aggregate "[Becke grid] ... dropped N tail pts" line cannot make -- and a
// site-DEPENDENT mesh defect is exactly what bit the MnO campaign (the moment died on the corner atom and
// survived on the centre one, 2026-08-11).  Quadrature-limited, not partition-limited.
TEST(LatticeMesh, BeckeEquivalentSitesOwnEqualShares)
{
    const auto& f=FCCBecke::Get();
    rvec_t ones(f.mesh.size(), 1.0);
    rvec_t vol=qcMesh::SiteIntegrals(f.mesh, ones);          // Integral w_A d3r = site A's share of Omega
    ASSERT_EQ(vol.size(), 2u);
    const double tot=vol[0]+vol[1];
    // THE ASSERTION IS THE SHARE, NOT THE VOLUME.  Site equality is a PARTITION property and holds to
    // ~1e-9 here; the absolute Integral w_A d3r sits 0.43% under Omega/2 because a CONSTANT is the worst
    // case for an atom-centred grid (its radial meshes must reach infinity and the partition tails are
    // eps-cut) -- that is quadrature accuracy, a different property, already pinned by
    // BeckeCellIntegratesConstantToVolume.  Testing the ratio keeps this gate on the thing it names.
    EXPECT_NEAR(vol[0]/tot, 0.5, 1e-8) << "crystallographically equivalent sites must own equal shares";
    EXPECT_NEAR(vol[1]/tot, 0.5, 1e-8);
    EXPECT_NEAR(tot/f.cell.GetCellVolume(), 1.0, 1e-2);      // loose: the constant-integration worst case
}

// THE MESH REPORTS ITSELF, ONE LEVEL IN (OpenWork §3, user ruling 2026-11-02): the CALLER opens a report::Scope naming
// itself and the builder writes its fields there, choosing no key -- so two callers' meshes land in two places, never one
// overwriting the other, and a scope opened under another nests (purely relative).
TEST(MolecularMesh, TheMeshFilesItsFieldsOneLevelIntoTheCallersScope)
{
    Molecule n2;
    n2.Insert(Site{7, rvec3_t(-1.03,0,0)});
    n2.Insert(Site{7, rvec3_t( 1.04,0,0)});
    namespace rpt=qchem::report;
    rpt::Begin("MolecularMeshReport", "2026-11-02T00:00:00");
    const qcMesh::Mesh a=[&]{ rpt::Scope s("callerA"); return MakeMesh(n2, qcMesh::MeshParams{.nRadial=20, .angularDegree=5}); }();
    const qcMesh::Mesh b=[&]{ rpt::Scope o("outer"); rpt::Scope s("callerB");
                              return MakeMesh(n2, qcMesh::MeshParams{.nRadial=30, .angularDegree=11}); }();
    const auto doc=rpt::CurrentRunReport();       // COPY before End (End moves the doc out)
    rpt::End();
    EXPECT_EQ(doc["callerA"]["points"].get<long>(), long(a.size()));
    EXPECT_EQ(doc["callerA"]["nRadial"].get<int>(), 20);
    EXPECT_EQ(doc["callerA"]["natom"].get<long>(), 2);
    EXPECT_EQ(doc["outer"]["callerB"]["points"].get<long>(), long(b.size()));
    EXPECT_EQ(doc["outer"]["callerB"]["nRadial"].get<int>(), 30);
    EXPECT_FALSE(doc.contains("points")) << "the builder chose a key of its own, or wrote at the root";
}

// THE MOLECULAR BECKE MESH's WEIGHT RESPONSE (lane B 2026-11-22): for a field f held per point (here a smooth function of the point's
// owner offset u, so it rides with its atom), Pullback(m, f) is d(Σ_g f_g w_g)/dR_D, the points riding their owners.  Against the central
// difference of the rebuilt mesh at R_D ± h, on a bent triatomic (water's shape, unequal Z).  The partition is smooth: h = 1e-4, 1e-8.
// The PERIODIC Becke weight response is the same bits at 1 and 4 workers (OpenWork 3I, lane H 2026-12-08): its points are cut into fixed
// chunks whose partials are summed in chunk order.  The old per-thread partials folded in arrival order changed the threaded force from run
// to run; the routine sweeps are serial, so this gate sets the worker count itself.
TEST(LatticeMesh, ThePeriodicBeckeWeightResponseIsTheSameBitsAtAnyWorkerCount)
{
    UnitCell cell(6.0);
    cell.AddAtom(1, rvec3_t(0,0,0));
    cell.AddAtom(1, rvec3_t(0.31,0.27,0.22));
    qcMesh::MeshParams mp=BeckeParams(); mp.nRadial=20; mp.angularDegree=11;   // coarse: the claim is the reduction order, not the integral
    const qcMesh::Mesh m=MakeMesh(cell, mp);
    ASSERT_NE(m.WeightResponse(), nullptr) << "the periodic Becke mesh installs its weight response";
    ASSERT_GT(m.size(), 4*64u) << "too few points for the response to split into several chunks";
    rvec_t f(m.size());
    for (size_t g=0;g<f.size();g++) { const rvec3_t& u=m.OwnerOffsets()[g]; f[g]=std::exp(-0.3*(u*u))*(1.0+0.4*u.x-0.2*u.y+0.7*u.z); }
    qcMesh::MeshWeightResponse::Result r1, r4;
    { qchem::ScopedWorkerThreads one(1);  r1=m.WeightResponse()->Pullback(m, f); }
    { qchem::ScopedWorkerThreads four(4);
      ASSERT_EQ(qchem::WorkerThreads(), 4) << "the response would not run at 4 workers (a vacuous gate)";
      r4=m.WeightResponse()->Pullback(m, f); }
    ASSERT_EQ(r1.gradient.size(), 2u);
    double big=0.0;
    for (size_t a=0;a<2;a++)
    {
        big=std::max({big, std::fabs(r1.gradient[a].x), std::fabs(r1.gradient[a].y), std::fabs(r1.gradient[a].z)});
        EXPECT_EQ(r4.gradient[a].x, r1.gradient[a].x) << "atom " << a << ": the 4-worker response is not the serial one bit for bit";
        EXPECT_EQ(r4.gradient[a].y, r1.gradient[a].y) << "atom " << a << ": the 4-worker response is not the serial one bit for bit";
        EXPECT_EQ(r4.gradient[a].z, r1.gradient[a].z) << "atom " << a << ": the 4-worker response is not the serial one bit for bit";
    }
    ASSERT_GT(big, 1e-6) << "a vanishing response cannot show the reduction is ordered";
    for (size_t a=0;a<3;a++) for (size_t b=0;b<3;b++)
        EXPECT_EQ(r4.virial(a,b), r1.virial(a,b)) << "the 4-worker response virial is not the serial one, component " << a << b;
}

TEST(MolecularMesh, TheWeightResponseIsTheFiniteDifferenceOfTheRebuiltMesh)
{
    qcMesh::MeshParams mp=Params();
    const std::vector<int>     Z{8, 1, 1};
    const std::vector<rvec3_t> R0{rvec3_t(0.0, 0.0, 0.2214), rvec3_t(0.0, 1.4309, -0.8857), rvec3_t(0.0, -1.4309, -0.8857)};
    auto build=[&](const std::vector<rvec3_t>& R){ Molecule m; for (size_t a=0;a<R.size();a++) m.Insert(Site{Z[a], R[a]}); return MakeMesh(m, mp); };
    const qcMesh::Mesh m0=build(R0);
    ASSERT_NE(m0.WeightResponse(), nullptr) << "the molecular mesh installs its weight response";
    ASSERT_EQ(m0.OwnerOffsets().size(), m0.size()) << "every point records its owner offset";
    ASSERT_EQ(m0.NSites(), R0.size());
    auto field=[](const qcMesh::Mesh& m)
    {
        rvec_t f(m.size());
        for (size_t g=0;g<f.size();g++) { const rvec3_t& u=m.OwnerOffsets()[g]; f[g]=std::exp(-0.3*(u*u))*(1.0+0.4*u.x-0.2*u.y+0.7*u.z); }
        return f;
    };
    const rvec_t f0=field(m0);
    const auto r=m0.WeightResponse()->Pullback(m0, f0);
    ASSERT_EQ(r.gradient.size(), R0.size());
    auto E=[&](size_t a, int k, double s)
    {
        std::vector<rvec3_t> R=R0; (k==0 ? R[a].x : k==1 ? R[a].y : R[a].z)+=s;
        const qcMesh::Mesh m=build(R);
        EXPECT_EQ(m.size(), m0.size()) << "the moved mesh kept the same points";
        const rvec_t f=field(m);
        double e=0.0; for (size_t g=0;g<f.size();g++) e+=f[g]*m.Weights()[g];
        return e;
    };
    const double h=1e-4;
    double big=0.0, worst=0.0;
    rvec3_t sum(0,0,0);
    for (size_t a=0;a<R0.size();a++)
    {
        sum+=r.gradient[a];
        for (int k=0;k<3;k++)
        {
            const double fd=(E(a,k,h)-E(a,k,-h))/(2*h);
            const double an=k==0 ? r.gradient[a].x : k==1 ? r.gradient[a].y : r.gradient[a].z;
            std::printf("  [Becke weight response] atom %zu %c  analytic % .10e  FD % .10e  diff %.2e\n", a, "xyz"[k], an, fd, an-fd);
            big=qchem::NanMax(big, std::fabs(fd)); worst=qchem::NanMax(worst, std::fabs(an-fd));
        }
    }
    EXPECT_GT(big, 1e-3) << "a vanishing response cannot show it is wired";
    EXPECT_LT(worst, 1e-8*std::max(1.0,big)) << "the weight response is not the finite difference of the rebuilt mesh";
    EXPECT_LT(norm(sum), 1e-10) << "translation invariance";
}

// THE STRUCTURE MESH FACTORY (V-MESH-FACTORY §8 step 2).  A StructureMeshMaker<S> handed to a library must build EXACTLY what the
// factory overload builds for the same structure and recipe -- same points, same order, same weights, same per-site blocks -- or a
// library that receives a maker instead of building through the structure would move every number it integrates.
namespace
{
void ExpectSameMesh(const qcMesh::Mesh& a, const qcMesh::Mesh& b)
{
    ASSERT_EQ(a.size(), b.size());
    ASSERT_EQ(a.NSites(), b.NSites());
    for (size_t s=0; s<a.NSites(); s++) EXPECT_EQ(a.SiteBegin(s), b.SiteBegin(s));
    for (size_t q=0; q<a.size(); q++)
    {
        EXPECT_EQ(a.Weights()[q], b.Weights()[q]);
        EXPECT_EQ(norm(a.Points()[q]-b.Points()[q]), 0.0);
    }
}
} //anon

TEST(MeshFactory, AMakerBuildsWhatTheFactoryBuildsForEveryStructureKind)
{
    const qcMesh::MeshParams mp=Params();
    auto atom=std::make_shared<const Atom>(8, rvec3_t(0.1,0.2,0.3));
    auto mol=std::make_shared<Molecule>();
    mol->Insert(Site{8, rvec3_t(0,0,0)}); mol->Insert(Site{1, rvec3_t(0,1.4,1.1)}); mol->Insert(Site{1, rvec3_t(0,-1.4,1.1)});
    auto cell=std::make_shared<UnitCell>(6.0);
    cell->AddAtom(1, rvec3_t(0,0,0));
    cell->AddAtom(1, rvec3_t(0.5,0.5,0.5));
    qcMesh::MeshParams uni; uni.nUniform=6;

    ExpectSameMesh(StructureMeshMaker<Atom>(atom).Make(mp), MakeMesh(*atom, mp));
    ExpectSameMesh(StructureMeshMaker<Molecule>(mol).Make(mp), MakeMesh(*mol, mp));
    ExpectSameMesh(StructureMeshMaker<UnitCell>(cell).Make(uni), MakeMesh(*cell, uni));
    ExpectSameMesh(StructureMeshMaker<UnitCell>(cell).Make(BeckeParams()), MakeMesh(*cell, BeckeParams()));
    // Every ATOM-CENTRED mesh carries one site block per centre (the factory checks it on every overload, NDEBUG-proof).
    EXPECT_EQ(MakeMesh(*atom, mp).NSites(), size_t(1));
    EXPECT_EQ(MakeMesh(*mol, mp).NSites(), size_t(3));
    EXPECT_EQ(MakeMesh(*cell, BeckeParams()).NSites(), size_t(2));
}

TEST(MeshFactory, AMakerDemandsItsStructure)
{
    EXPECT_THROW(StructureMeshMaker<Molecule>(nullptr), std::invalid_argument);
}

// THE STRAIN GATE (controller 2026-11-22, the user's "Does the grid builder hold state information?"): a group gives its operations only, and
// the MAKER owns the geometry.  An imposition resolved at the REFERENCE cell, handed to a maker over a STRAINED cell (an isotropic strain keeps
// the group, so the session keeps the imposition's ops), must build the strained cell's invariant mesh -- never the reference cell's.
TEST(MeshFactory, AStrainedCellsMakerBuildsOverItsOwnCellUnderTheReferencesOps)
{
    const auto bcc=[](double a){ auto c=std::make_shared<UnitCell>(a); c->AddAtom(1, rvec3_t(0,0,0)); c->AddAtom(1, rvec3_t(0.5,0.5,0.5)); return c; };
    const auto ref=bcc(6.0), strained=bcc(6.3);
    const CrystalImposition imp=ResolveImposition(Lattice_3D(*ref, ivec3_t(1,1,1)), {.imposeSymmetry=true});
    ASSERT_TRUE(imp.meshGroup && imp.averagedGroup);
    qcMesh::MeshParams uni; uni.nUniform=6;
    const qcMesh::FoldedMesh q=StructureMeshMaker<UnitCell>(strained).Make(uni, {.mesh=imp.meshGroup, .density=imp.averagedGroup});
    ASSERT_TRUE(q.GetMesh());
    EXPECT_TRUE(q.HasFold()) << "an imposed run folds its mesh";
    ExpectSameMesh(*q.GetMesh(), MakeMesh(*strained, uni, *imp.meshGroup, qcMesh::MeshInvariance::ImposedSymmetry));
    const qcMesh::Mesh atRef=MakeMesh(*ref, uni, *imp.meshGroup, qcMesh::MeshInvariance::ImposedSymmetry);
    ASSERT_EQ(q.GetMesh()->size(), atRef.size());
    double moved=0.0;
    for (size_t i=0;i<atRef.size();i++) moved=std::max(moved, norm(q.GetMesh()->Points()[i]-atRef.Points()[i]));
    EXPECT_GT(moved, 0.1) << "the strained maker built the REFERENCE cell's mesh";
}

//! The group \a ops ({W | tau}, W about the atoms' centre) of the atoms of \a st, or why it is none.
static Symmetry::StructureSymmetry::Detected GroupOf(const Structure& st, const std::vector<Symmetry::SymOp>& ops)
{
    std::vector<int>     Z;
    std::vector<rvec3_t> R;
    rvec3_t c(0,0,0);
    for (const Site& s : st.Sites()) {Z.push_back(s.Z); R.push_back(s.R); c+=s.R;}
    c=c/double(R.size());
    std::vector<Symmetry::SymOp> placed;
    for (const auto& op : ops) placed.push_back({op.W, op.tau+c-op.W*c, op.sigma});
    return Symmetry::StructureSymmetry::Detect(Z, R, placed, 1e-4);
}
//! An imposed run's request: the mesh has the group \a ops and the density is averaged over it.
static qcMesh::MeshSymmetry Imposed(const Structure& st, const std::vector<Symmetry::SymOp>& ops)
{
    const auto group=GroupOf(st, ops);
    if (!group) throw std::invalid_argument("the test's operations are no group of its structure: "+group.Error());
    return {.mesh=*group, .density=*group};
}

// The symmetric overload's per-structure hooks: an atom's invariant mesh is its radial-only set (an angular one refused); a molecule handed
// the identity alone gets its plain mesh, folded trivially (V-FOLD-NEUTRAL: every point its own orbit); and with NO group neither hook is
// reached -- the plain mesh, unfolded.
TEST(MeshFactory, TheSymmetricOverloadsHooksPerStructure)
{
    auto atom=std::make_shared<const Atom>(8, rvec3_t(0,0,0));
    auto mol=std::make_shared<Molecule>();
    mol->Insert(Site{8, rvec3_t(0,0,0)}); mol->Insert(Site{1, rvec3_t(0,1.4,1.1)}); mol->Insert(Site{1, rvec3_t(0,-1.4,1.1)});
    const std::vector<Symmetry::SymOp> E{{Matrix3D<double>(1,0,0, 0,1,0, 0,0,1), rvec3_t(0,0,0)}};
    const qcMesh::MeshSymmetry oneOnAtom=Imposed(*atom, E), oneOnMolecule=Imposed(*mol, E);
    qcMesh::MeshParams radial=Params(); radial.angular=qcMesh::AngularKind::None; radial.angularDegree=0;
    const qcMesh::FoldedMesh a=StructureMeshMaker<Atom>(atom).Make(radial, oneOnAtom);
    ExpectSameMesh(*a.GetMesh(), MakeMesh(*atom, radial));
    EXPECT_FALSE(a.HasFold()) << "one direction per RadialSphere: the trivial fold";
    EXPECT_THROW(StructureMeshMaker<Atom>(atom).Make(Params(), oneOnAtom), std::invalid_argument) << "an angular set on an atom claims a symmetry it lacks";
    const qcMesh::FoldedMesh e=StructureMeshMaker<Molecule>(mol).Make(Params(), oneOnMolecule);
    // The identity's frame is the lab frame: the plain mesh's points and weights, less the zero-weight points a radial node at r = 0 stacks
    // on each nucleus (the symmetric build drops them: coincident points would make the fold ambiguous), and every point its own orbit.
    const qcMesh::Mesh plain=MakeMesh(*mol, Params());
    size_t j=0;
    for (size_t i=0; i<plain.size(); i++)
    {
        if (plain.Weights()[i]==0.0) continue;
        ASSERT_LT(j, e.size());
        EXPECT_EQ(e.GetMesh()->Weights()[j], plain.Weights()[i]);
        EXPECT_EQ(norm(e.GetMesh()->Points()[j]-plain.Points()[i]), 0.0);
        j++;
    }
    EXPECT_EQ(j, e.size());
    EXPECT_TRUE(e.HasFold());
    EXPECT_EQ(e.NumOrbits(), e.size()) << "under the identity alone every point is its own orbit";
    const qcMesh::FoldedMesh m=StructureMeshMaker<Molecule>(mol).Make(Params(), qcMesh::NoSymmetry());
    ExpectSameMesh(*m.GetMesh(), MakeMesh(*mol, Params()));
    EXPECT_FALSE(m.HasFold());
}

// ---- V-FOLD-NEUTRAL step 1: a molecule's mesh invariant under its point group (the D2h-type abelian subgroup) ---------------------------
namespace
{
//! The test recipe at the smallest Lebedev rule that carries a D2h frame (degree 9, 38 directions).
qcMesh::MeshParams SymParams() {qcMesh::MeshParams mp=Params(); mp.angularDegree=9; return mp;}
Matrix3D<double> Diag(double a, double b, double c) {return Matrix3D<double>(a,0,0, 0,b,0, 0,0,c);}
//! A rotation by \a angle about the unit axis \a n (Rodrigues).
Matrix3D<double> Rotation(rvec3_t n, double angle)
{
    n=n/norm(n);
    const double c=std::cos(angle), s=std::sin(angle), t=1.0-c;
    return Matrix3D<double>(t*n.x*n.x+c,     t*n.x*n.y-s*n.z, t*n.x*n.z+s*n.y,
                            t*n.x*n.y+s*n.z, t*n.y*n.y+c,     t*n.y*n.z-s*n.x,
                            t*n.x*n.z-s*n.y, t*n.y*n.z+s*n.x, t*n.z*n.z+c);
}
const Matrix3D<double> kQ=Rotation(rvec3_t(0.3,-0.7,0.5), 0.9);   // an arbitrary deck orientation

//! A molecule given by its atoms in its own symmetry frame, placed in the deck by \a Q and moved by \a shift.
std::shared_ptr<const Molecule> Placed(const std::vector<Site>& frameSites, const Matrix3D<double>& Q, const rvec3_t& shift=rvec3_t(0,0,0))
{
    auto m=std::make_shared<Molecule>();
    for (Site s : frameSites) { s.R=Q*s.R+shift; m->Insert(s); }
    return m;
}
//! The ops \a W (frame) as the deck sees them: Q W Q^T, tau = 0.
std::vector<Symmetry::SymOp> PlacedOps(const std::vector<Matrix3D<double>>& W, const Matrix3D<double>& Q)
{
    std::vector<Symmetry::SymOp> ops;
    for (const auto& w : W) ops.push_back({Q*w*Transpose(Q), rvec3_t(0,0,0)});
    return ops;
}
const std::vector<Site> kWater={{8, rvec3_t(0,0,0.12)}, {1, rvec3_t(0,1.43,-0.98)}, {1, rvec3_t(0,-1.43,-0.98)}};       // C2v: C2 along z, yz plane
const std::vector<Matrix3D<double>> kC2v={Diag(1,1,1), Diag(-1,-1,1), Diag(-1,1,1), Diag(1,-1,1)};
std::vector<Matrix3D<double>> D2h()
{
    std::vector<Matrix3D<double>> w;
    for (double a : {1.0,-1.0}) for (double b : {1.0,-1.0}) for (double c : {1.0,-1.0}) w.push_back(Diag(a,b,c));
    return w;
}
std::vector<Site> SF6()
{
    const double d=2.96;
    return {{16, rvec3_t(0,0,0)}, {9, rvec3_t(d,0,0)}, {9, rvec3_t(-d,0,0)}, {9, rvec3_t(0,d,0)}, {9, rvec3_t(0,-d,0)},
            {9, rvec3_t(0,0,d)}, {9, rvec3_t(0,0,-d)}};
}
// NH3: C3v; its D2h-type subgroup is Cs, the mirror x -> -x (an N-H bond in the yz plane).
std::vector<Site> NH3()
{
    std::vector<Site> s{{7, rvec3_t(0,0,0.21)}};
    for (int k=0;k<3;k++)
    {
        const double phi=M_PI/2+2*M_PI*k/3, r=1.77;
        s.push_back({1, rvec3_t(r*std::cos(phi), r*std::sin(phi), -0.49)});
    }
    return s;
}
//! An anisotropic test integrand that moves with the molecule: Gaussians on the atoms times a polynomial in the frame coordinates.
double Field(const rvec3_t& r, const Molecule& mol, const Matrix3D<double>& Q, const rvec3_t& shift)
{
    const rvec3_t u=Transpose(Q)*(r-shift);   // frame coordinates
    double g=0.0;
    for (const Site& s : mol.Sites()) { const rvec3_t d=r-s.R; g+=std::exp(-0.8*(d*d)); }
    return g*(1.0+0.3*u.x+0.2*u.y*u.z+0.1*u.x*u.x);
}
double Integral(const qcMesh::Mesh& m, const Molecule& mol, const Matrix3D<double>& Q, const rvec3_t& shift=rvec3_t(0,0,0))
{
    double sum=0.0;
    for (size_t i=0;i<m.size();i++) sum+=m.Weights()[i]*Field(m.Points()[i], mol, Q, shift);
    return sum;
}
//! \a q is folded and its star-average is a projector (idempotent).  That every ORBIT carries one weight is the maker's own check, not
//! this helper's: MakeMesh(Molecule, ops) throws when the Becke partition's spread over an orbit, |ΔP| = |Δw| P / w normalized by
//! max(1, r / R_min), passes 1e-10 (ad206b559).  This helper used to judge |Δw|/w at 1e-10, which a correct mesh fails where P ~ 1e-26
//! amplifies roundoff (SF₆ on a raised mesh), and it holds no partitions to judge |ΔP| itself (lane G 2026-12-01, CleanCode row).
void ExpectAnOrbitConsistentFold(const qcMesh::FoldedMesh& q)
{
    ASSERT_TRUE(q.HasFold());
    rvec_t f(q.GetMesh()->size());
    for (size_t i=0;i<f.size();i++) f[i]=std::sin(1.0+q.GetMesh()->Points()[i].x)*std::cos(q.GetMesh()->Points()[i].y);
    q.Symmetrize(f);
    rvec_t g=f;
    q.Symmetrize(g);
    for (size_t i=0;i<f.size();i++) EXPECT_NEAR(g[i], f[i], 1e-14) << "the star-average is a projector";
}
} //anon

// The deck's orientation no longer reaches the answer: water placed in an arbitrary orientation (and off the origin) integrates a
// co-moving field to the same number as water in its symmetry frame -- the plain lab-frame mesh does not.
TEST(MolecularPointGroupMesh, TheDecksOrientationDoesNotReachTheIntegral)
{
    const qcMesh::MeshParams mp=SymParams();
    const Matrix3D<double> I=Diag(1,1,1);
    auto aligned=Placed(kWater, I);
    const rvec3_t shift(0.4,-1.1,2.3);
    auto rotated=Placed(kWater, kQ, shift);
    const qcMesh::MeshSymmetry a=Imposed(*aligned, PlacedOps(kC2v, I)), r=Imposed(*rotated, PlacedOps(kC2v, kQ));
    const qcMesh::FoldedMesh qa=StructureMeshMaker<Molecule>(aligned).Make(mp, a);
    const qcMesh::FoldedMesh qr=StructureMeshMaker<Molecule>(rotated).Make(mp, r);
    const double Ea=Integral(*qa.GetMesh(), *aligned, I), Er=Integral(*qr.GetMesh(), *rotated, kQ, shift);
    // An aligned deck keeps the lab frame: the plain mesh's point set (the mirror image H carries its partner's points, in its own order).
    EXPECT_NEAR(Integral(MakeMesh(*aligned, mp), *aligned, I), Ea, 1e-13*std::abs(Ea));
    ASSERT_EQ(qr.size(), qa.size());
    EXPECT_NEAR(Er, Ea, 1e-12*std::abs(Ea));
    const double Eplain=Integral(MakeMesh(*rotated, mp), *rotated, kQ, shift);
    EXPECT_GT(std::abs(Eplain-Ea), 1e-10) << "the lab-frame mesh on the rotated deck: the artifact this removes (else the gate above is vacuous)";
    ExpectAnOrbitConsistentFold(qa);
    ExpectAnOrbitConsistentFold(qr);
    EXPECT_LT(qr.NumOrbits(), qr.size()/2) << "C2v folds the mesh";
}

// SF6 (Oh) under its D2h subgroup, in an arbitrary orientation: the 8 ops fold the mesh, the S atom at the centre carries all of them.
TEST(MolecularPointGroupMesh, SF6UnderD2hInAnyOrientation)
{
    qcMesh::MeshParams mp=Params(); mp.angularDegree=17;
    auto mol=Placed(SF6(), kQ, rvec3_t(1.0,2.0,3.0));
    const qcMesh::MeshSymmetry s=Imposed(*mol, PlacedOps(D2h(), kQ));
    const qcMesh::FoldedMesh q=StructureMeshMaker<Molecule>(mol).Make(mp, s);
    ExpectAnOrbitConsistentFold(q);
    EXPECT_LT(q.NumOrbits(), q.size()/5) << "D2h's 8 ops: most orbits are full (short ones lie on the planes)";
    // An orientation, not a new rule: the plain mesh of SF6 in its own frame (where the lab frame IS the group's), less its zero weights.
    const qcMesh::Mesh plain=MakeMesh(*Placed(SF6(), Diag(1,1,1)), mp);
    size_t nonzero=0; for (size_t i=0;i<plain.size();i++) nonzero+=(plain.Weights()[i]!=0.0);
    EXPECT_EQ(q.size(), nonzero);
}

// SF6 on a RAISED mesh (as the mesh pilot climbs an SF6 run to, 726k points): points deep in another atom's Becke cell carry partitions
// down to 1e-26, whose RELATIVE roundoff is unbounded, so the orbit-weight check judges the partition's ABSOLUTE spread |ΔP| (lane H
// 2026-11-24: |Δw|/w threw at 1.2e-10 on this correct mesh and stopped every SF6 DFT run).
TEST(MolecularPointGroupMesh, SF6OnARaisedMeshPassesItsOrbitWeightCheck)
{
    qcMesh::MeshParams mp=Params(); mp.nRadial=160; mp.angularDegree=47;
    auto mol=Placed(SF6(), kQ, rvec3_t(1.0,2.0,3.0));
    const qcMesh::MeshSymmetry s=Imposed(*mol, PlacedOps(D2h(), kQ));
    const qcMesh::FoldedMesh q=StructureMeshMaker<Molecule>(mol).Make(mp, s);   // the maker's own check (normalized by r / R_min) is the gate
    ExpectAnOrbitConsistentFold(q);
    EXPECT_LT(q.NumOrbits(), q.size()/5) << "D2h's 8 ops fold it";
}

// THE FOLD FILES ITSELF ONE LEVEL IN (lane B 2026-12-10): the "[Becke grid] ... invariant mesh N points in M orbits" line was console-only, so
// a saved record (a solid pilot's reference builds) lacked it.  The same facts land in the caller's scope: a molecule's point group, and a
// cell's imposed space group.
TEST(MolecularPointGroupMesh, TheFoldFilesItsOrbitsIntoTheCallersScope)
{
    namespace rpt=qchem::report;
    rpt::Begin("FoldReport", "2026-12-10T00:00:00");
    auto mol=Placed(kWater, kQ, rvec3_t(1.0,2.0,3.0));
    const qcMesh::MeshSymmetry s=Imposed(*mol, PlacedOps(kC2v, kQ));
    qcMesh::MeshParams mp=Params(); mp.angularDegree=11;   // a Lebedev rule that carries C2v (degrees 7 and 8 do not)
    const qcMesh::FoldedMesh q=[&]{ rpt::Scope c("molecule"); return StructureMeshMaker<Molecule>(mol).Make(mp, s); }();
    const auto cell=std::make_shared<UnitCell>(6.0); cell->AddAtom(1, rvec3_t(0,0,0)); cell->AddAtom(1, rvec3_t(0.5,0.5,0.5));
    const CrystalImposition imp=ResolveImposition(Lattice_3D(*cell, ivec3_t(1,1,1)), {.imposeSymmetry=true});
    qcMesh::MeshParams uni; uni.nUniform=6;
    const qcMesh::FoldedMesh c=[&]{ rpt::Scope sc("cell"); return StructureMeshMaker<UnitCell>(cell).Make(uni, {.mesh=imp.meshGroup, .density=imp.averagedGroup}); }();
    const auto doc=rpt::CurrentRunReport();       // COPY before End (End moves the doc out)
    rpt::End();
    EXPECT_EQ(doc.at("molecule").at("foldOps").get<long>(), long(s.density->NumOps())) << doc.dump();
    EXPECT_EQ(doc.at("molecule").at("orbits").get<long>(), long(q.NumOrbits()));
    EXPECT_EQ(doc.at("cell").at("foldOps").get<long>(), long(imp.averagedGroup->NumOps())) << doc.dump();
    EXPECT_EQ(doc.at("cell").at("orbits").get<long>(), long(c.NumOrbits()));
    EXPECT_FALSE(doc.contains("orbits")) << "the fold chose a key of its own, or wrote at the root";
}

// NH3 (C3v) under its D2h-type subgroup Cs, rotated; and the C3 it also carries is REFUSED by name (the full group is the follow-up).
TEST(MolecularPointGroupMesh, NH3UnderCsAndItsC3Refused)
{
    const qcMesh::MeshParams mp=SymParams();
    auto mol=Placed(NH3(), kQ);
    const qcMesh::MeshSymmetry cs=Imposed(*mol, PlacedOps({Diag(1,1,1), Diag(-1,1,1)}, kQ));
    ExpectAnOrbitConsistentFold(StructureMeshMaker<Molecule>(mol).Make(mp, cs));
    const Matrix3D<double> C3=Rotation(rvec3_t(0,0,1), 2*M_PI/3);
    const qcMesh::MeshSymmetry c3v=Imposed(*mol, PlacedOps({Diag(1,1,1), C3, C3*C3}, kQ));
    try { StructureMeshMaker<Molecule>(mol).Make(mp, c3v); ADD_FAILURE() << "a C3 was accepted"; }
    catch (const std::invalid_argument& e) { EXPECT_NE(std::string(e.what()).find("D2h type"), std::string::npos) << e.what(); }
}

// A free run gets the same invariant mesh, unfolded; a geometry that carries the group only roughly and a group that flips spins are refused by the
// maker, an op with a translation and a non-closed set by the group.
TEST(MolecularPointGroupMesh, FreeRunsAndRefusals)
{
    const qcMesh::MeshParams mp=SymParams();
    auto mol=Placed(kWater, kQ);
    const qcMesh::MeshSymmetry fold=Imposed(*mol, PlacedOps(kC2v, kQ)), free{.mesh=fold.mesh};
    const qcMesh::FoldedMesh qf=StructureMeshMaker<Molecule>(mol).Make(mp, fold), qn=StructureMeshMaker<Molecule>(mol).Make(mp, free);
    EXPECT_FALSE(qn.HasFold());
    ExpectSameMesh(*qn.GetMesh(), *qf.GetMesh());

    std::vector<Site> bent=kWater; bent[1].R.y+=1e-6;
    EXPECT_THROW(StructureMeshMaker<Molecule>(Placed(bent, kQ)).Make(mp, fold), std::invalid_argument) << "the geometry does not carry the mirror";
    std::vector<Symmetry::SymOp> shifted=PlacedOps(kC2v, kQ), magnetic=shifted;
    shifted[1].tau=rvec3_t(0.1,0,0);
    EXPECT_FALSE(GroupOf(*mol, shifted)) << "a point-group op has no translation";
    for (size_t k : {2,3}) magnetic[k].sigma=Symmetry::SpinAction::Flip;   // both mirrors: a group
    EXPECT_THROW(StructureMeshMaker<Molecule>(mol).Make(mp, Imposed(*mol, magnetic)), std::invalid_argument) << "no molecular Shubnikov imposition";
    EXPECT_FALSE(GroupOf(*mol, PlacedOps({Diag(1,1,1), Diag(-1,-1,1), Diag(-1,1,1)}, kQ))) << "not a group";
}

// The mesh has one group and the density may have another, a part of it: the points are then sorted by the density's, on the same mesh.
TEST(MolecularPointGroupMesh, TheDensitysGroupMayBeAPartOfTheMeshs)
{
    const qcMesh::MeshParams mp=SymParams();
    auto mol=Placed(kWater, kQ, rvec3_t(0.4,-1.1,2.3));
    const StructureMeshMaker<Molecule> maker(mol);
    const Symmetry::StructureSymmetryPtr C2v=Imposed(*mol, PlacedOps(kC2v, kQ)).mesh, Cs=Imposed(*mol, PlacedOps({kC2v[0], kC2v[2]}, kQ)).mesh;
    const qcMesh::FoldedMesh whole=maker.Make(mp, {.mesh=C2v, .density=C2v}), part=maker.Make(mp, {.mesh=C2v, .density=Cs});
    ExpectSameMesh(*part.GetMesh(), *whole.GetMesh());
    ExpectAnOrbitConsistentFold(part);
    EXPECT_GT(part.NumOrbits(), whole.NumOrbits());
    EXPECT_LT(part.NumOrbits(), part.size());
    // The mirror across the molecule's plane alone: a function odd under the other mirror keeps its values.
    rvec_t odd(part.size());
    for (size_t i=0;i<odd.size();i++) odd[i]=(Transpose(kQ)*(part.GetMesh()->Points()[i]-rvec3_t(0.4,-1.1,2.3))).y;
    const rvec_t before=odd;
    part.Symmetrize(odd);
    double moved=0.0, largest=0.0;
    for (size_t i=0;i<odd.size();i++)
    {
        const double scale=std::max(1.0, norm(part.GetMesh()->Points()[i]));
        moved=qchem::NanMax(moved, std::abs(odd[i]-before[i])/scale); largest=qchem::NanMax(largest, std::abs(before[i])/scale);
    }
    EXPECT_GT(largest, 0.5);
    EXPECT_LT(moved, 1e-12);

    EXPECT_THROW((void)maker.Make(mp, {.mesh=Cs, .density=C2v}), std::invalid_argument) << "a mesh with less symmetry than the density";
    EXPECT_THROW((void)maker.Make(mp, {.density=C2v}),           std::invalid_argument) << "a plain mesh";
}

// Which angular rules carry the frame's reflections: every Lebedev rule from degree 9 up (the molecular entry rung is 29); the 24- and
// 30-direction rules (degrees 7, 8) do not, and are REFUSED by name with the degree to state instead.
TEST(MolecularPointGroupMesh, EveryLebedevRuleFromDegree9CarriesTheFrame)
{
    auto mol=Placed({{8, rvec3_t(0,0,0)}}, Diag(1,1,1));
    const qcMesh::MeshSymmetry s=Imposed(*mol, PlacedOps(D2h(), Diag(1,1,1)));
    for (int d : {9,11,15,17,19,21,23,29,31,35,53,65})
    {
        qcMesh::MeshParams mp=Params(); mp.angularDegree=d;
        EXPECT_NO_THROW(StructureMeshMaker<Molecule>(mol).Make(mp, s)) << "degree " << d;
    }
    for (int d : {7,8})
    {
        qcMesh::MeshParams mp=Params(); mp.angularDegree=d;
        try { StructureMeshMaker<Molecule>(mol).Make(mp, s); ADD_FAILURE() << "degree " << d << " accepted"; }
        catch (const std::invalid_argument& e) { EXPECT_NE(std::string(e.what()).find("degree 9"), std::string::npos) << e.what(); }
    }
}

// ---- The per-orbit consumer's view (OpenWork §3, the cost lever V-FOLD-NEUTRAL did not buy; lane H 2026-11-24) -------------------------
namespace
{
//! An INVARIANT integrand under any D2h-type group in the molecule's frame: Gaussians on every atom times an EVEN polynomial of the frame
//! coordinates.  (\c Field above is not: its 0.3 u.x term is odd under the x mirror.)
double EvenField(const rvec3_t& r, const Molecule& mol, const Matrix3D<double>& Q, const rvec3_t& shift)
{
    const rvec3_t u=Transpose(Q)*(r-shift);
    double g=0.0;
    for (const Site& s : mol.Sites()) { const rvec3_t d=r-s.R; g+=std::exp(-0.8*(d*d)); }
    return g*(1.0+0.1*u.x*u.x+0.2*u.y*u.y*u.z*u.z+0.05*u.z*u.z);
}
// CH4: the D2 subgroup of Td (C2 along each frame axis) carries the four H at (±a,±a,±a), an even number of minus signs.
std::vector<Site> CH4()
{
    const double a=1.19;
    return {{6, rvec3_t(0,0,0)}, {1, rvec3_t(a,a,a)}, {1, rvec3_t(a,-a,-a)}, {1, rvec3_t(-a,a,-a)}, {1, rvec3_t(-a,-a,a)}};
}
const std::vector<Matrix3D<double>> kD2={Diag(1,1,1), Diag(1,-1,-1), Diag(-1,1,-1), Diag(-1,-1,1)};

//! On \a q (built for \a mol placed by \a Q, \a shift), the representatives integrate an invariant field exactly and a non-invariant one
//! not; CopyOut restores the full samples of an invariant field; and the per-orbit gradient P g~ is the full one.
void ExpectTheRepresentativesServeAnInvariantIntegrand(const qcMesh::FoldedMesh& q, const Molecule& mol, const Matrix3D<double>& Q,
                                                       const rvec3_t& shift, const char* name)
{
    ASSERT_TRUE(q.HasFold());
    ASSERT_TRUE(q.RelatedAtoms()) << "the molecular fold carries its atoms";
    const qcMesh::Mesh& full=*q.GetMesh();
    const qcMesh::Mesh  rep =q.MakeRepresentativeMesh();
    ASSERT_EQ(rep.size(), q.NumOrbits());
    ASSERT_EQ(rep.NSites(), full.NSites());
    std::printf("[fold factor] %s: %zu points in %zu orbits = %.2fx\n", name, full.size(), rep.size(), double(full.size())/double(rep.size()));

    double Ef=0.0, Er=0.0, Ff=0.0, Fr=0.0, Wf=0.0, Wr=0.0;
    for (size_t i=0;i<full.size();i++)
    {
        Ef+=full.Weights()[i]*EvenField(full.Points()[i], mol, Q, shift);
        Ff+=full.Weights()[i]*Field    (full.Points()[i], mol, Q, shift);
        Wf+=full.Weights()[i];
    }
    for (size_t i=0;i<rep.size();i++)
    {
        Er+=rep.Weights()[i]*EvenField(rep.Points()[i], mol, Q, shift);
        Fr+=rep.Weights()[i]*Field    (rep.Points()[i], mol, Q, shift);
        Wr+=rep.Weights()[i];
    }
    EXPECT_NEAR(Wr, Wf, 1e-13*Wf) << "the orbit weights sum to the mesh's (summation order: 7e11 weights on the 1e6-bohr RadialSphere)";
    EXPECT_NEAR(Er, Ef, 1e-13*std::abs(Ef)) << "an invariant integrand: one point per orbit is exact";
    EXPECT_GT(std::abs(Fr-Ff), 1e-6*std::abs(Ff)) << "a NON-invariant integrand is wrong on the representatives -- why a consumer must know its "
                                                    "integrand is invariant (a single Gaussian fit function, a site multipole)";

    rvec_t fr(rep.size());
    for (size_t i=0;i<rep.size();i++) fr[i]=EvenField(rep.Points()[i], mol, Q, shift);
    const rvec_t ff=q.CopyOut(fr);
    ASSERT_EQ(ff.size(), full.size());
    for (size_t i=0;i<full.size();i++)
    {
        const double e=EvenField(full.Points()[i], mol, Q, shift);
        EXPECT_NEAR(ff[i], e, 1e-12*std::max(1.0,std::abs(e))) << "CopyOut of an invariant field, point " << i;
    }

    // A GRADIENT-shaped quantity: per site A, sum over its block of w f(r) u (u the point's owner offset) -- covariant under the group,
    // as the XC force's point-riding term is.  The per-orbit route accumulates it at the representatives at the orbit weight, then projects.
    ASSERT_EQ(full.OwnerOffsets().size(), full.size());
    rvec3vec_t gFull(full.NSites(), rvec3_t(0,0,0)), gRep(rep.NSites(), rvec3_t(0,0,0));
    for (size_t a=0;a<full.NSites();a++)
        for (size_t i=full.SiteBegin(a);i<full.SiteEnd(a);i++)
            gFull[a]+=full.Weights()[i]*EvenField(full.Points()[i], mol, Q, shift)*full.OwnerOffsets()[i];
    for (size_t a=0;a<rep.NSites();a++)
        for (size_t i=rep.SiteBegin(a);i<rep.SiteEnd(a);i++)
            gRep[a]+=rep.Weights()[i]*EvenField(rep.Points()[i], mol, Q, shift)*rep.OwnerOffsets()[i];
    q.SymmetrizeSiteVectors(gRep);
    double scale=0.0; for (size_t a=0;a<gFull.size();a++) scale=std::max(scale, norm(gFull[a]));
    for (size_t a=0;a<gFull.size();a++)
        EXPECT_NEAR(norm(gRep[a]-gFull[a]), 0.0, 1e-12*std::max(1.0,scale)) << "the per-orbit gradient P g~ at site " << a;
    rvec3vec_t again=gFull;
    q.SymmetrizeSiteVectors(again);
    for (size_t a=0;a<gFull.size();a++) EXPECT_NEAR(norm(again[a]-gFull[a]), 0.0, 1e-12*std::max(1.0,scale)) << "P fixes a covariant field";
}
} //anon

TEST(MolecularPointGroupMesh, TheRepresentativesServeAnInvariantIntegrand)
{
    const rvec3_t shift(0.4,-1.1,2.3);
    {
        auto mol=Placed(kWater, kQ, shift);
        const qcMesh::MeshSymmetry s=Imposed(*mol, PlacedOps(kC2v, kQ));
        ExpectTheRepresentativesServeAnInvariantIntegrand(StructureMeshMaker<Molecule>(mol).Make(SymParams(), s), *mol, kQ, shift, "H2O C2v");
    }
    {
        auto mol=Placed(CH4(), kQ, shift);
        const qcMesh::MeshSymmetry s=Imposed(*mol, PlacedOps(kD2, kQ));
        ExpectTheRepresentativesServeAnInvariantIntegrand(StructureMeshMaker<Molecule>(mol).Make(SymParams(), s), *mol, kQ, shift, "CH4 D2");
    }
    {
        qcMesh::MeshParams mp=Params(); mp.angularDegree=17;
        auto mol=Placed(SF6(), kQ, shift);
        const qcMesh::MeshSymmetry s=Imposed(*mol, PlacedOps(D2h(), kQ));
        ExpectTheRepresentativesServeAnInvariantIntegrand(StructureMeshMaker<Molecule>(mol).Make(mp, s), *mol, kQ, shift, "SF6 D2h");
    }
}

// A FINE radial rule on a site far off the origin: every point but the nuclear node finds its RadialSphere.  The point is stored as centre +
// r*dir, so its distance read back carries ~eps*|centre| of roundoff, and MHL m=3, N=600 puts the first node at 9e-9 bohr: a relative-only
// RadialSphere match threw there (TeF6 AE, the δ Hartree at nRadial 600; lane B 2026-12-07, multipole plan step 4).
TEST(MolecularMesh, AFineRadialRuleFindsEveryRadialSphereOffTheOrigin)
{
    qcMesh::MeshParams mp=Params(); mp.mhl_m=3; mp.nRadial=600;
    const rvec3_t RA(0,0,0), RB(20.3,-11.7,6.1);
    Molecule mol;
    mol.Insert(Site{9, RA});
    mol.Insert(Site{1, RB});
    const qcMesh::Mesh m=MakeMesh(mol, mp);
    const rvec3vec_t centres{RA, RB};
    std::unique_ptr<qcMesh::SiteMultipoles> sites;
    ASSERT_NO_THROW(sites=std::make_unique<qcMesh::SiteMultipoles>(m, centres, qcMesh::MakeRadial(mp), qcMesh::MakeAngular(mp), 4));
    for (size_t a=0;a<centres.size();a++)
        for (size_t g=m.SiteBegin(a);g<m.SiteEnd(a);g++)
            if (norm(m.Points()[g]-centres[a])>0.0) EXPECT_TRUE(sites->OnRadialSphere(g)) << "site " << a << " point " << g;
}

namespace
{
//! THE δ-FIT HARTREE ON THE REPRESENTATIVES (lane H 2026-11-24).  The radial Poisson operator built on an invariant mesh commutes with the
//! group: an invariant charge q has a potential constant over every orbit.  So the folded operator, fed one orbit charge Q_o per
//! representative, answers the full operator's potential there, and its self-repulsion pullback (on the scattered charges) is the full one.
void ExpectTheFoldedPoissonIsTheFullOne(const qcMesh::FoldedMesh& q, const qcMesh::MeshParams& mp, const Molecule& mol,
                                        const Matrix3D<double>& Q, const rvec3_t& shift, const char* name)
{
    ASSERT_TRUE(q.HasFold());
    const qcMesh::Mesh& full=*q.GetMesh();
    rvec3vec_t centres(mol.GetNumAtoms());
    for (size_t a=0;a<centres.size();a++) centres[a]=mol.Sites()[a].R;
    const auto sites=std::make_shared<const qcMesh::SiteMultipoles>(full, centres, qcMesh::MakeRadial(mp), qcMesh::MakeAngular(mp), 8);
    const auto K=qcMesh::MakeRadialPoissonCoulomb(sites);
    ASSERT_TRUE(q.RelatedAtoms()) << "the molecular fold carries its atoms";
    const qcMesh::ChannelAverage average=q.RelatedAtoms()->MakeExpansionAverage(sites->LMax(), [&](const rvec3_t& u){return sites->Harmonics(u);});

    rvec_t qf(full.size());
    for (size_t i=0;i<full.size();i++) qf[i]=full.Weights()[i]*EvenField(full.Points()[i], mol, Q, shift);
    const rvec_t vf=K->Potential(qf);
    double vmax=0.0;
    for (size_t i=0;i<vf.size();i++) vmax=qchem::NanMax(vmax, std::abs(vf[i]));
    ASSERT_GT(vmax, 0.0);

    const std::vector<size_t>& rep=q.RepresentativeIndices();
    const qcMesh::Mesh reps=q.MakeRepresentativeMesh();
    rvec_t vrep(rep.size());
    for (size_t o=0;o<rep.size();o++) vrep[o]=vf[rep[o]];
    const rvec_t vcopy=q.CopyOut(vrep);
    double spread=0.0;
    for (size_t i=0;i<vf.size();i++) spread=qchem::NanMax(spread, std::abs(vcopy[i]-vf[i]));
    std::printf("[folded Poisson] %s: max|v| %.3e, orbit spread of v %.3e\n", name, vmax, spread);
    EXPECT_LT(spread, 1e-12*vmax) << "the Poisson potential of an invariant charge is constant over each orbit";

    rvec_t Qo(rep.size());
    for (size_t o=0;o<rep.size();o++) Qo[o]=reps.Weights()[o]*EvenField(reps.Points()[o], mol, Q, shift);
    const auto F=qcMesh::MakeCoulombOnRepresentatives(qcMesh::MakeRadialPoissonCoulomb(sites), full, q.RepresentativeOfEach(), average);
    const rvec_t vo=F->Potential(Qo);
    ASSERT_EQ(vo.size(), rep.size());
    double dv=0.0;
    for (size_t o=0;o<rep.size();o++) dv=qchem::NanMax(dv, std::abs(vo[o]-vrep[o]));
    EXPECT_LT(dv, 1e-12*vmax) << "the folded operator answers the full one's potential at the representatives";
    double Ef=0.0, Eo=0.0;
    for (size_t i=0;i<full.size();i++) Ef+=qf[i]*vf[i];
    for (size_t o=0;o<rep.size();o++) Eo+=Qo[o]*vo[o];
    EXPECT_NEAR(Eo, Ef, 1e-12*std::abs(Ef)) << "the self-repulsion on the representatives is the full mesh's";

    // Phase B: the radial Poisson's own route on the representatives builds no full-mesh vector, and is the one MakeCoulombOnRepresentatives takes.
    const auto R=K->MakeOnRepresentatives(rep, average);
    ASSERT_TRUE(R) << "given the average, the radial Poisson has its own route on the representatives";
    EXPECT_FALSE(K->MakeOnRepresentatives(rep, {})) << "without it there is none";
    // Without the average the charge is spread over every point: the other route to the same answer.
    const rvec_t vs=qcMesh::MakeCoulombOnRepresentatives(qcMesh::MakeRadialPoissonCoulomb(sites), full, q.RepresentativeOfEach(), {})->Potential(Qo);
    double dsp=0.0;
    for (size_t o=0;o<rep.size();o++) dsp=qchem::NanMax(dsp, std::abs(vs[o]-vrep[o]));
    EXPECT_LT(dsp, 1e-12*vmax) << "spreading the charge answers the full operator's potential";
    const rvec_t vr=R->Potential(Qo);
    double dr=0.0;
    for (size_t o=0;o<rep.size();o++) dr=qchem::NanMax(dr, std::abs(vr[o]-vrep[o]));
    std::printf("[folded Poisson] %s: on the representatives max|v - v_full| %.3e\n", name, dr);
    EXPECT_LT(dr, 1e-12*vmax) << "the representatives' route answers the full operator's potential";
    // Its pieces: the representatives' moments, group-averaged, are the full mesh's (and so is the transposed synthesis).
    {
        auto Mo=sites->MomentsAt(rep,Qo);            average(Mo);
        auto So=sites->SynthesizeAdjointAt(rep,Qo);  average(So);
        const auto Mf=sites->Moments(qf), Sf=sites->SynthesizeAdjoint(qf);
        double mmax=0.0, dm=0.0, smax=0.0, ds=0.0;
        for (size_t a=0;a<Mf.size();a++)
            for (size_t c=0;c<Mf[a].size();c++)
            {
                mmax=qchem::NanMax(mmax,std::abs(Mf[a][c])); dm=qchem::NanMax(dm,std::abs(Mo[a][c]-Mf[a][c]));
                smax=qchem::NanMax(smax,std::abs(Sf[a][c])); ds=qchem::NanMax(ds,std::abs(So[a][c]-Sf[a][c]));
            }
        std::printf("[folded Poisson] %s: moments %.3e of %.3e, transposed synthesis %.3e of %.3e\n", name, dm, mmax, ds, smax);
        EXPECT_LT(dm, 1e-12*mmax);
        EXPECT_LT(ds, 1e-12*smax);
    }

    ASSERT_TRUE(F->CanPullbackSelfRepulsion());
    const rvec3vec_t gf=K->MakeSelfRepulsionPullback(qf), go=F->MakeSelfRepulsionPullback(Qo);
    double gmax=0.0, dg=0.0;
    for (size_t a=0;a<gf.size();a++) {gmax=std::max(gmax, norm(gf[a])); dg=std::max(dg, norm(go[a]-gf[a]));}
    EXPECT_LT(dg, 1e-11*std::max(1.0,gmax)) << "the self-repulsion pullback is taken on the full charges";
}
} //anon

TEST(MolecularPointGroupMesh, TheFoldedPoissonIsTheFullOneOnAnInvariantCharge)
{
    const rvec3_t shift(0.4,-1.1,2.3);
    {
        auto mol=Placed(kWater, kQ, shift);
        const qcMesh::MeshSymmetry s=Imposed(*mol, PlacedOps(kC2v, kQ));
        ExpectTheFoldedPoissonIsTheFullOne(StructureMeshMaker<Molecule>(mol).Make(SymParams(), s), SymParams(), *mol, kQ, shift, "H2O C2v");
    }
    {
        qcMesh::MeshParams mp=Params(); mp.angularDegree=17;
        auto mol=Placed(SF6(), kQ, shift);
        const qcMesh::MeshSymmetry s=Imposed(*mol, PlacedOps(D2h(), kQ));
        ExpectTheFoldedPoissonIsTheFullOne(StructureMeshMaker<Molecule>(mol).Make(mp, s), mp, *mol, kQ, shift, "SF6 D2h");
    }
    {
        auto mol=Placed(kWater, kQ, shift);
        const qcMesh::FoldedMesh free=StructureMeshMaker<Molecule>(mol).Make(SymParams(), qcMesh::NoSymmetry());
        const qcMesh::Mesh& m=*free.GetMesh();
        const rvec_t v=qcMesh::MakeDirectSumCoulomb(m)->Potential(m.Weights());
        const rvec_t w=qcMesh::MakeCoulombOnRepresentatives(qcMesh::MakeDirectSumCoulomb(m), m, free.RepresentativeOfEach(), {})->Potential(m.Weights());
        ASSERT_EQ(w.size(), v.size()) << "in a free run every point represents itself";
        double d=0.0, vmax=0.0;
        for (size_t g=0;g<v.size();g++) {d=qchem::NanMax(d, std::abs(w[g]-v[g])); vmax=qchem::NanMax(vmax, std::abs(v[g]));}
        EXPECT_LE(d, 1e-14*vmax);
        std::vector<size_t> none(m.size()-1,0), notItself(m.size(),1); notItself[1]=0;
        EXPECT_THROW(qcMesh::MakeCoulombOnRepresentatives(qcMesh::MakeDirectSumCoulomb(m), m, none, {}), std::invalid_argument);
        EXPECT_THROW(qcMesh::MakeCoulombOnRepresentatives(qcMesh::MakeDirectSumCoulomb(m), m, notItself, {}), std::invalid_argument);
        EXPECT_THROW(qcMesh::MakeCoulombOnRepresentatives(nullptr, m, free.RepresentativeOfEach(), {}), std::logic_error);
    }
}

//! An operator with a route of its own on the representatives is asked for it, with the average it needs; without the average that route would solve on every point again,
//! and only the time of a run would tell.
TEST(MolecularPointGroupMesh, TheOperatorsOwnRouteGetsTheAverage)
{
    struct Constant : public qcMesh::CoulombOperator
    {
        explicit Constant(double v) : itsV(v) {}
        rvec_t Potential(const rvec_t& q) const override {return rvec_t(q.size(), itsV);}
        double itsV;
    };
    struct WithARoute : public Constant   // 1 on the full mesh; on the representatives 2 with an average, 3 without
    {
        WithARoute() : Constant(1.0) {}
        std::unique_ptr<qcMesh::CoulombOperator> MakeOnRepresentatives(const std::vector<size_t>& representatives, const qcMesh::ChannelAverage& average) const override
        {
            EXPECT_EQ(representatives, (std::vector<size_t>{0,2}));
            return std::make_unique<Constant>(average ? 2.0 : 3.0);
        }
    };
    const qcMesh::Mesh m(rvec3vec_t{rvec3_t(1,0,0), rvec3_t(-1,0,0), rvec3_t(0,0,1)}, rvec_t{0.5,0.5,2.0});
    const std::vector<size_t> representativeOf{0,0,2};
    const auto potential=[&](const qcMesh::ChannelAverage& average)
        {return qcMesh::MakeCoulombOnRepresentatives(std::make_unique<WithARoute>(), m, representativeOf, average)->Potential(rvec_t{1.0,2.0});};
    const auto identity=[](auto&){};
    const rvec_t with=potential(identity), without=potential({});
    ASSERT_EQ(with.size(), 2u);
    EXPECT_EQ(with[0], 2.0);
    EXPECT_EQ(without[0], 3.0);
}

// A PARTITION WITH EXACT ZEROS builds the invariant mesh (lane B 2026-12-08, the partition table: N2 and TeF6 under SSF threw "point has no
// image": the N2 one is rebuilt here).  SSF's cell function is exactly 0 beyond a = 0.64 (and Laqua's at its clamp), so a point's partition weight is 0 where its
// image's is ~1e-60 from roundoff; the maker drops both (kNegligiblePartitionWeight), and the mesh stays invariant.
TEST(MolecularPointGroupMesh, AnSSFPartitionBuildsTheInvariantN2MeshUnderD2h)
{
    for (const qcMesh::PartitionCell cell : {qcMesh::PartitionCell::SSF, qcMesh::PartitionCell::Becke})
        for (const qcMesh::PartitionNormalisation norm : {qcMesh::PartitionNormalisation::Plain, qcMesh::PartitionNormalisation::Laqua})
        {
            // N2 at its bond length on the molecular default recipe (MHL m 3, Lebedev 29, 80 radial): the failing run's mesh.
            qcMesh::MeshParams mp=Params(); mp.nRadial=80; mp.mhl_m=3; mp.angularDegree=29;
            mp.partition.cell=cell; mp.partition.normalisation=norm;
            auto mol=Placed({Site{7, rvec3_t(-1.035,0,0)}, Site{7, rvec3_t(1.035,0,0)}}, kQ, rvec3_t(1.0,2.0,3.0));
            const qcMesh::MeshSymmetry s=Imposed(*mol, PlacedOps(D2h(), kQ));
            qcMesh::FoldedMesh q;
            ASSERT_NO_THROW(q=StructureMeshMaker<Molecule>(mol).Make(mp, s)) << "cell " << int(cell) << ", normalisation " << int(norm);
            ExpectAnOrbitConsistentFold(q);
        }
}

// THE OUTER RADIALSPHERES ARE MATCHED RADIUS-RELATIVE (lane B 2026-12-09).  TeF6's free-run reference (300, GL77, MHL m 3) threw "point has no
// image": that map puts its last RadialSphere at 2 x 300^3 = 5.4e7 bohr, where a GaussLegendre direction's ~1e-16 roundoff is ~1e-8 bohr, the
// absolute match tolerance.  The same recipe on N2 placed in an arbitrary frame (so no op is a bare sign flip) must build its invariant mesh:
// the stabilizer closure matches directions, the final check matches on the radially compressed mesh.
TEST(MolecularPointGroupMesh, AnInvariantMeshWhoseOuterRadialSphereIsAt5e7BohrBuilds)
{
    qcMesh::MeshParams mp=Params(); mp.nRadial=300; mp.mhl_m=3; mp.mhl_alpha=2.0;
    mp.angular=qcMesh::AngularKind::GaussLegendre; mp.angularDegree=77;
    const qcMesh::RadialMesh rad=qcMesh::MakeRadial(mp);
    double rMax=0.0; for (size_t i=0; i<rad.size(); i++) rMax=std::max(rMax, rad.R()[i]);
    ASSERT_GT(rMax, 1e7) << "the recipe no longer reaches the regime the gate is about";
    auto mol=Placed({Site{7, rvec3_t(-1.035,0,0)}, Site{7, rvec3_t(1.035,0,0)}}, kQ, rvec3_t(1.0,2.0,3.0));
    const qcMesh::MeshSymmetry s=Imposed(*mol, PlacedOps(D2h(), kQ));   // imposed: the fold is built from the matched images too
    qcMesh::FoldedMesh q;
    ASSERT_NO_THROW(q=StructureMeshMaker<Molecule>(mol).Make(mp, s));
    ExpectAnOrbitConsistentFold(q);
}
