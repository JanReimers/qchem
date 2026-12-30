// File: SitePartitionUT.C  The structure's SITE PARTITION at any point (qcMesh::SitePartition, controller ruling 2026-11-28): the shares a
// uniform raster's site integrals ride, so the uniform XC route answers the integrated site moments the Becke mesh's site blocks do.
//
// Three claims, structural (no SCF):
//   (1) A PARTITION OF UNITY at every point of a raster, every share >= 0 (gate iii of the ruling).
//   (2) THE SAME PARTITION as the Becke mesh's: a cell's share s_a(r) is the periodic weight summed over a's images,
//       sum_L PeriodicBeckeWeight(a, r - L) -- the leaf the mesh build calls -- and a molecule's is BeckePartitionWeight.
//   (3) THE SAME SITE VOLUMES: sum_g s_a(r_g) Omega/N on a raster equals the weight sum of the Becke mesh's site block a (each is
//       integral w_a over all space), to the two quadratures' own error.
#include "gtest/gtest.h"
#include <cmath>
#include <vector>
#include <algorithm>
#include <iostream>

import qchem.Lattice_3D;      // UnitCell / FCCUnitCell
import qchem.Mesh;
import qchem.Mesh.XCPolicy;   // BeckeXCParams
import qchem.Mesh.BeckePartition;
import qchem.Mesh.SitePartition;
import qchem.Matrix3D;        // Invert / Transpose (the cell's interplanar floor, as the build computes it)
import qchem.Types;
import qchem.Structure.MeshFactory;
import qchem.Symmetry.SymOp;   // the orbit route's ops
import qchem.Reporting;        // the orbit route's report keys (sitePartitionComputed / sitePartitionRoute)
import qchem.Json;
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)

using namespace qchem;

namespace {

UnitCell SiPrimitive()
{
    FCCUnitCell c(10.26);
    c.AddAtom(14, {0.00,0.00,0.00});    // the corner atom (negative-coordinate imaging has bitten before)
    c.AddAtom(14, {0.25,0.25,0.25});
    return c;
}
UnitCell RockSalt()   // two unlike sites in a cubic cell, one at the corner
{
    UnitCell c(8.0);
    c.AddAtom(11, {0.0,0.0,0.0});
    c.AddAtom( 9, {0.5,0.5,0.5});
    return c;
}
//! An N^3 raster of the cell in Cartesian coordinates, with a small offset so no point sits on a symmetry plane by accident.
rvec3vec_t Raster(const UnitCell& c, int N)
{
    rvec3vec_t pts(size_t(N)*N*N);
    size_t g=0;
    for (int i=0;i<N;i++) for (int j=0;j<N;j++) for (int k=0;k<N;k++)
        pts[g++]=c.ToCartesian(rvec3_t((i+0.13)/N, (j+0.29)/N, (k+0.41)/N));
    return pts;
}
//! The UNSHIFTED N^3 raster, as a plane-wave basis lays it out: voxel 0 at the cell origin, so atoms at fractional multiples of 1/N
//! sit ON voxels (MnO's 40^3 raster puts every site on one).
rvec3vec_t OnNucleiRaster(const UnitCell& c, int N)
{
    rvec3vec_t pts(size_t(N)*N*N);
    size_t g=0;
    for (int i=0;i<N;i++) for (int j=0;j<N;j++) for (int k=0;k<N;k++) pts[g++]=c.ToCartesian(rvec3_t(double(i)/N, double(j)/N, double(k)/N));
    return pts;
}
std::vector<rvec3_t> Positions(const UnitCell& c)
{
    std::vector<rvec3_t> R;
    for (const Site& s : c.Sites()) R.push_back(s.R);
    return R;
}
double DPlane(const UnitCell& c)
{
    const Matrix3D<double>& A=c.GetCellMatrix();
    Matrix3D<double> Minv=Invert(Transpose(A)*A);
    return 1.0/std::sqrt(std::max(Minv(0,0),std::max(Minv(1,1),Minv(2,2))));
}
//! The structure's own space-group ops, fractional.
std::vector<Symmetry::SymOp> OpsOf(const UnitCell& c)
{
    Lattice_3D lat(c, ivec3_t(1,1,1));
    std::vector<Symmetry::SymOp> ops;
    for (const auto& op : lat.GetSpaceGroup().Ops()) ops.push_back({op.W, op.tau});
    return ops;
}
//! The shares as a dense (point, site) table, from the CSR record: integrate an indicator field per point.
std::vector<std::vector<double>> Dense(const qcMesh::SiteShares& sh)
{
    std::vector<std::vector<double>> out(sh.NPoints(), std::vector<double>(sh.NSites(), 0.0));
    for (size_t g=0; g<sh.NPoints(); g++)
    {
        rvec_t f(sh.NPoints(), 0.0); f[g]=1.0;
        const rvec_t s=sh.Integrals(f, 1.0);
        for (size_t a=0; a<sh.NSites(); a++) out[g][a]=s[a];
    }
    return out;
}

} // namespace

TEST(SitePartition, ACellsSharesAreAPartitionOfUnityAtEveryRasterPoint)
{
    for (const UnitCell& c : {SiPrimitive(), RockSalt()})
    {
        const auto part=MakeSitePartition(c, qcMesh::BeckeXCParams());
        ASSERT_EQ(part->NSites(), 2u);
        const qcMesh::SiteShares sh=part->Shares(Raster(c, 12));
        ASSERT_EQ(sh.NPoints(), 12u*12u*12u);
        EXPECT_LT(sh.MaxUnitDeviation(), 1e-13) << "sum_a s_a(r) = 1 at every point (the normalization, to roundoff)";
        rvec_t one(sh.NPoints(), 1.0);
        const rvec_t total=sh.Integrals(one, 1.0);
        EXPECT_GT(total[0], 0.0); EXPECT_GT(total[1], 0.0);
        EXPECT_NEAR(total[0]+total[1], double(sh.NPoints()), 1e-9);
    }
}

// A VOXEL ON A NUCLEUS (found 2026-11-28 on MnO AFM-II's 40^3 raster: the gather's bound read 0/0 there, every share went NaN, and the
// order detector read the NaN moments as zero).  The share at a nucleus is 1 for its atom, exactly, and the rest of the raster is unharmed.
TEST(SitePartition, AVoxelOnANucleusHasShareOneForItsAtom)
{
    for (const UnitCell& c : {SiPrimitive(), RockSalt()})
    {
        const auto part=MakeSitePartition(c, qcMesh::BeckeXCParams());
        const qcMesh::SiteShares sh=part->Shares(OnNucleiRaster(c, 8));   // both cells' sites sit on voxels of an 8^3 raster
        EXPECT_LT(sh.MaxUnitDeviation(), 1e-13);
        const auto dense=Dense(sh);
        EXPECT_EQ(dense[0][0], 1.0) << "voxel 0 sits on site 0 (the corner atom)";
        EXPECT_EQ(dense[0][1], 0.0);
        const size_t g1=c.GetNumAtoms()==2 && std::fabs(c.ToFractional(Positions(c)[1]).x-0.5)<1e-12 ? (4*8+4)*8+4 : (2*8+2)*8+2;
        EXPECT_EQ(dense[g1][1], 1.0) << "the voxel on site 1";
    }
}

// The SAME partition as the mesh build: PeriodicBeckeWeight(a, r') is the weight of a's home image at r', so a's share at r is that weight
// summed over a's images, r' = r - L.  The two gathers are centred on different cells, so their eps screens drop different images: they
// agree to the screen's eps (1e-6), not bitwise.
TEST(SitePartition, ACellsShareIsThePeriodicBeckeWeightSummedOverTheSitesImages)
{
    for (const UnitCell& c : {SiPrimitive(), RockSalt()})
    {
        const qcMesh::MeshParams mp=qcMesh::BeckeXCParams();
        const auto part=MakeSitePartition(c, mp);
        const rvec3vec_t pts=Raster(c, 3);   // 27 points x 125 images x 2 sites of the serial weight build
        const auto dense=Dense(part->Shares(pts));
        const std::vector<rvec3_t> R=Positions(c);
        const double dPlane=DPlane(c);
        std::vector<qcMesh::BeckeImage> im;
        double worst=0.0;
        for (size_t g=0; g<pts.size(); g++)
            for (size_t a=0; a<R.size(); a++)
            {
                double sum=0.0;
                for (int i=-2;i<=2;i++) for (int j=-2;j<=2;j++) for (int k=-2;k<=2;k++)
                {
                    long target=-1; qcMesh::BeckePointCost pc;
                    sum+=qcMesh::PeriodicBeckeWeight(c, R, dPlane, a, pts[g]-c.ToCartesian(rvec3_t(i,j,k)), mp.beckeOrder, mp.beckeEps,
                                                     im, target, pc, false);
                }
                worst=qchem::NanMax(worst, std::fabs(sum-dense[g][a]));
            }
        EXPECT_LT(worst, 1e-5) << "the share is the mesh build's weight summed over the site's images, to the screen's eps";
    }
}

TEST(SitePartition, AMoleculesShareIsTheBeckePartitionWeight)
{
    Molecule m;
    m.Insert(Site{8, {0.0, 0.0, 0.0}});
    m.Insert(Site{1, {1.8, 0.0, 0.0}});
    m.Insert(Site{1, {-0.45, 1.75, 0.0}});
    const qcMesh::MeshParams mp=qcMesh::BeckeXCParams();
    const auto part=MakeSitePartition(m, mp);
    const rvec3vec_t pts={{0.3,0.2,0.1},{1.2,-0.4,0.5},{-1.0,1.0,1.0},{4.0,0.0,0.0}};
    const auto dense=Dense(part->Shares(pts));
    std::vector<rvec3_t> R; for (const Site& s : m.Sites()) R.push_back(s.R);
    for (size_t g=0; g<pts.size(); g++)
    {
        double sum=0.0;
        for (size_t a=0; a<R.size(); a++)
        {
            EXPECT_NEAR(dense[g][a], qcMesh::BeckePartitionWeight(R, a, pts[g], mp.beckeOrder), 1e-14) << "point " << g << " site " << a;
            sum+=dense[g][a];
        }
        EXPECT_NEAR(sum, 1.0, 1e-14);
    }
}

TEST(SitePartition, AnAtomHasOneSiteWithShareOne)
{
    Atom at(26, {0.0,0.0,0.0});
    const auto part=MakeSitePartition(at, qcMesh::BeckeXCParams());
    const qcMesh::SiteShares sh=part->Shares({{0.1,0.2,0.3},{5.0,0.0,0.0}});
    EXPECT_EQ(sh.NSites(), 1u);
    EXPECT_EQ(sh.MaxUnitDeviation(), 0.0);
}

// ONE ATOM IN THE CELL (lane A 2026-12-27; GPW_LiBox's 2,985,984 voxels cost 792 s of gathers for a share that is 1): every competitor is an
// image of the one atom, so its share is 1 by the partition of unity.  Three routes to that 1, on a cubic box, an FCC cell and a skewed one:
//   - the full competitor sum the shortcut replaces (PeriodicPartitionShares): numerator and denominator are the same sum, so exactly 1;
//   - INDEPENDENTLY, the mesh build's weights of the atom's images, each from its own gather centred elsewhere: 1 to the image eps;
//   - the factory's partition, which gathers nothing and lets no op set start the orbit rule.
TEST(SitePartition, AOneAtomCellsShareIsOneWithNoGather)
{
    UnitCell box(8.0);  box.AddAtom(3, {0.0,0.0,0.0});
    FCCUnitCell fcc(7.6); fcc.AddAtom(13, {0.0,0.0,0.0});
    Matrix3D<double> A;   // columns: a skewed cell, its atom off every special position
    A(0,0)=6.0; A(0,1)=1.5; A(0,2)=0.7;
    A(1,0)=0.0; A(1,1)=7.0; A(1,2)=2.0;
    A(2,0)=0.0; A(2,1)=0.0; A(2,2)=5.5;
    UnitCell skew(A);   skew.AddAtom(26, {0.21,0.37,0.45});
    for (const UnitCell& c : {box, UnitCell(fcc), skew})
    {
        const qcMesh::MeshParams mp=qcMesh::BeckeXCParams();
        const rvec3vec_t pts=Raster(c, 3);
        const std::vector<rvec3_t> R=Positions(c);
        const double dPlane=DPlane(c);
        std::vector<int> Z;
        for (const Site& s : c.Sites()) Z.push_back(s.Z);
        const auto cellPart=qcMesh::MakeCellPartition(mp.partition, mp.beckeOrder, Z);
        std::vector<qcMesh::BeckeImage> im;
        std::vector<double> share;
        double worst=0.0;
        for (size_t g=0; g<pts.size(); g++)
        {
            const rvec3_t r=pts[g];
            qcMesh::PeriodicPartitionShares(c, R, dPlane, r, *cellPart, mp.beckeEps, im, share);
            ASSERT_EQ(share.size(), 1u);
            EXPECT_GT(im.size(), 1u) << "the full sum has competitors to sum";
            EXPECT_EQ(share[0], 1.0) << "the full competitor sum";
            double sum=0.0;
            for (int i=-3;i<=3;i++) for (int j=-3;j<=3;j++) for (int k=-3;k<=3;k++)
            {
                long target=-1; qcMesh::BeckePointCost pc;
                sum+=qcMesh::PeriodicPartitionWeight(c, R, dPlane, 0, r-c.ToCartesian(rvec3_t(i,j,k)), *cellPart, mp.beckeEps, im, target, pc, false);
            }
            worst=qchem::NanMax(worst, std::fabs(sum-1.0));
        }
        std::cout << "[one-atom cell] |sum of the images' weights - 1| <= " << worst << " at image eps " << mp.beckeEps << std::endl;
        EXPECT_LT(worst, mp.beckeEps);

        const report::Run run("SitePartitionOneAtom");
        const auto part=MakeSitePartition(c, mp, OpsOf(c));
        EXPECT_NE(part->Describe().find("one atom in the cell"), std::string::npos) << part->Describe();
        const qcMesh::SiteShares sh=part->Shares(pts);
        EXPECT_EQ(sh.NSites(), 1u);
        EXPECT_EQ(sh.Entries(), pts.size());
        EXPECT_EQ(sh.MaxUnitDeviation(), 0.0);
        EXPECT_FALSE(report::CurrentRunReport().contains("sitePartitionRoute")) << "no orbit rule ran";
    }
}

// The SAME OBSERVABLE: integral w_a over all space, by the Becke mesh (site block a's weight sum) and by the raster (sum_g s_a Omega/N).
// Both cells here have two sites the unweighted partition treats alike (Si's pair by inversion, the CsCl pair by the body-centre
// translation), so each true volume is Omega/2.  The raster tiles the cell exactly and meets that to roundoff; the atom-centred mesh is
// the coarser quadrature (MEASURED 2026-11-28: it is SHORT, 0.45% of the cell on Si and 0.28% on CsCl, from its radial rule and its dropped
// tail points), and its missing volume Omega - sum_a V_a(mesh) is its own error bar: each site's difference is half of it here.
TEST(SitePartition, ARasterAndTheBeckeMeshGiveTheSameSiteVolumes)
{
    for (const UnitCell& c : {SiPrimitive(), RockSalt()})
    {
        const qcMesh::Mesh mesh=MakeMesh(c, qcMesh::BeckeXCParams());
        ASSERT_EQ(mesh.NSites(), 2u);
        const int N=24;
        const auto part=MakeSitePartition(c, qcMesh::BeckeXCParams());
        const qcMesh::SiteShares sh=part->Shares(Raster(c, N));
        const double vol=c.GetCellVolume();
        const rvec_t onRaster=sh.Integrals(rvec_t(sh.NPoints(), 1.0), vol/double(sh.NPoints()));
        rvec_t onMesh(2, 0.0);
        for (size_t a=0; a<2; a++)
            for (size_t q=mesh.SiteBegin(a); q<mesh.SiteEnd(a); q++) onMesh[a]+=mesh.Weights()[q];
        const double meshShort=vol-onMesh[0]-onMesh[1];
        ASSERT_GT(meshShort, 0.0) << "the mesh's quadrature misses volume (a dropped tail only ever removes weight)";
        for (size_t a=0; a<2; a++)
        {
            std::cout << "[site volume] site " << a << "  Becke mesh " << onMesh[a] << "  raster " << onRaster[a] << "  cell " << vol << std::endl;
            EXPECT_NEAR(onRaster[a], 0.5*vol, 1e-5*vol) << "the raster meets the symmetric volume to the gather's eps, site " << a;
            EXPECT_NEAR(onRaster[a], onMesh[a], meshShort) << "the two quadratures agree to the mesh's own missing volume, site " << a;
        }
        EXPECT_NEAR(onRaster[0]+onRaster[1], vol, 1e-10*vol) << "the raster's shares tile the cell exactly";
    }
}

// ============================ THE ORBIT ROUTE (lane A 2026-12-19; OpenWork §4 "the uniform route's site partition", lever (1)) ============================
// The shares are a function of the geometry only, so an op {W|tau} that maps the structure onto itself maps them onto themselves:
// s_{sigma(A)}(g r) = s_A(r).  A raster the ops map onto itself is then computed one voxel per orbit and expanded through each op's site
// permutation.  THE IDENTITY GATE (controller 2026-12-19): the orbit route equals the full per-voxel route share by share, and a raster the
// ops do NOT map onto itself (a glide that is not a whole number of voxels) takes the full route and says so.
namespace
{
//! MnO AFM-II's cell (src/Structure/Data/materials.json "MnO_AFM2"): rocksalt a = 8.40 bohr doubled along [111] (the T re-basing of the FCC
//! primitive vectors), Mn at 0 and 1/2, O at 1/4 and 3/4 -- the imposed MnO Γ runs' cell.
UnitCell MnOAFM2()
{
    const double a=8.40;
    Matrix3D<double> A;   // columns: a1 = p2+p3, a2 = p1+p3, a3 = p1+p2 (p_i the FCC primitive vectors)
    A(0,0)=a;     A(0,1)=a/2;   A(0,2)=a/2;
    A(1,0)=a/2;   A(1,1)=a;     A(1,2)=a/2;
    A(2,0)=a/2;   A(2,1)=a/2;   A(2,2)=a;
    UnitCell c(A);
    c.AddAtom(25, {0.0,0.0,0.0});
    c.AddAtom(25, {0.5,0.5,0.5});
    c.AddAtom( 8, {0.25,0.25,0.25});
    c.AddAtom( 8, {0.75,0.75,0.75});
    return c;
}
//! The partition's shares at \a pts with and without \a ops, and how many points the ops-route computed (its report key).
struct TwoRoutes {qcMesh::SiteShares full, withOps; long computed=0; std::string route;};
TwoRoutes BothRoutes(const UnitCell& c, const rvec3vec_t& pts, const std::vector<Symmetry::SymOp>& ops)
{
    TwoRoutes t;
    t.full=MakeSitePartition(c, qcMesh::BeckeXCParams())->Shares(pts);
    const report::Run run("SitePartitionOrbitRoute");
    t.withOps=MakeSitePartition(c, qcMesh::BeckeXCParams(), ops)->Shares(pts);
    t.computed=report::CurrentRunReport()["sitePartitionComputed"].get<long>();
    t.route   =report::CurrentRunReport()["sitePartitionRoute"].get<std::string>();
    return t;
}
} // namespace

// WHAT "EQUAL" MEANS HERE, MEASURED 2026-12-19: not roundoff.  The full route is itself equivariant only to the partition's image eps: each
// point's gather is eps-converged around ITS OWN cell, so a point and its image under an op stop their image walks at different shells, and
// their shares differ by up to ~eps (row 639's own record: the weights sit within ~1e-7 of a far gather at eps 1e-7).  The orbit route is
// equivariant EXACTLY (one gather per orbit, renamed).  So the two routes differ by the full route's own truncation, and that difference
// SCALES WITH eps -- on MnO AFM-II 12^3: 8.2e-9 at 1e-7, 6.7e-11 at 1e-9, 5.0e-12 at 1e-11 (the roundoff floor); diamond 16^3: 3.7e-8,
// 5.6e-10, 9.1e-12 -- where a wrong permutation or a wrong op would be O(1) and eps-independent.  The gates: within eps at the default, and
// shrinking with eps.
TEST(SitePartition, TheOrbitRouteEqualsEveryVoxelOnTheMnOAFM2Raster)
{
    const UnitCell c=MnOAFM2();
    const std::vector<Symmetry::SymOp> ops=OpsOf(c);
    ASSERT_GT(ops.size(), 1u);
    const int N=20;   // the production raster is 60^3 (MnO Γ, eps 1e-5); the identity is the same claim on fewer voxels
    const rvec3vec_t pts=OnNucleiRaster(c, N);
    const TwoRoutes t=BothRoutes(c, pts, ops);
    std::cout << "[orbit route] MnO AFM-II " << N << "^3: " << pts.size() << " voxels, " << t.computed << " computed, " << ops.size() << " ops" << std::endl;
    EXPECT_LT(size_t(t.computed)*4, pts.size()) << "the orbit route computes a fraction of the voxels (measured 396 of 8000)";
    EXPECT_LT(t.withOps.MaxDeviationFrom(t.full), qcMesh::BeckeXCParams().beckeEps) << "the routes agree to the full route's image eps (measured 1.3e-8)";
    EXPECT_LT(t.withOps.MaxUnitDeviation(), 1e-12);
}

TEST(SitePartition, TheOrbitAndFullRoutesConvergeTogetherAsTheImageEpsTightens)
{
    const UnitCell c=MnOAFM2();
    const std::vector<Symmetry::SymOp> ops=OpsOf(c);
    const rvec3vec_t pts=OnNucleiRaster(c, 12);
    auto dev=[&](double eps)
    {
        qcMesh::MeshParams mp=qcMesh::BeckeXCParams(); mp.beckeEps=eps;
        return MakeSitePartition(c, mp, ops)->Shares(pts).MaxDeviationFrom(MakeSitePartition(c, mp)->Shares(pts));
    };
    const double loose=dev(1e-7), tight=dev(1e-9);
    std::cout << "[orbit route] MnO AFM-II 12^3: orbit - full " << loose << " at eps 1e-7, " << tight << " at 1e-9" << std::endl;
    EXPECT_LT(loose, 1e-7);
    EXPECT_LT(tight, loose/30.0) << "the difference is the full route's eps truncation (measured 123x for 100x in eps), not a permutation";
}

TEST(SitePartition, TheOrbitRouteEqualsEveryVoxelOnDiamondsCommensurateRaster)
{
    const UnitCell c=SiPrimitive();
    const std::vector<Symmetry::SymOp> ops=OpsOf(c);
    ASSERT_EQ(ops.size(), 48u);
    const rvec3vec_t pts=OnNucleiRaster(c, 16);   // the glide 1/4 is 4 voxels
    const TwoRoutes t=BothRoutes(c, pts, ops);
    EXPECT_LT(size_t(t.computed)*8, pts.size()) << "48 ops: the orbit route computes a small fraction (measured 127 of 4096)";
    EXPECT_LT(t.withOps.MaxDeviationFrom(t.full), qcMesh::BeckeXCParams().beckeEps) << "measured 3.7e-8";
}

// The two cells above have a symmetric cell matrix, which hides a transposed one.  A hexagonal cell does not.
TEST(SitePartition, TheOrbitRouteEqualsEveryVoxelInAHexagonalCell)
{
    const double a=6.0;
    Matrix3D<double> A;   // columns
    A(0,0)=a;     A(0,1)=-a/2;               A(0,2)=0.0;
    A(1,0)=0.0;   A(1,1)=a*std::sqrt(3.0)/2; A(1,2)=0.0;
    A(2,0)=0.0;   A(2,1)=0.0;                A(2,2)=9.0;
    UnitCell c(A);
    c.AddAtom(12, {1.0/3,2.0/3,0.25});
    c.AddAtom(12, {2.0/3,1.0/3,0.75});
    const std::vector<Symmetry::SymOp> ops=OpsOf(c);
    ASSERT_EQ(ops.size(), 24u);
    const rvec3vec_t pts=OnNucleiRaster(c, 12);
    const TwoRoutes t=BothRoutes(c, pts, ops);
    EXPECT_LT(size_t(t.computed)*8, pts.size()) << t.route;
    EXPECT_LT(t.withOps.MaxDeviationFrom(t.full), qcMesh::BeckeXCParams().beckeEps);
}

TEST(SitePartition, ARasterTheOpsDoNotMapOntoItselfTakesEveryVoxel)
{
    const UnitCell c=SiPrimitive();
    const std::vector<Symmetry::SymOp> ops=OpsOf(c);
    const rvec3vec_t pts=OnNucleiRaster(c, 15);   // diamond's glide 1/4 is 3.75 voxels: the raster is not invariant
    const TwoRoutes t=BothRoutes(c, pts, ops);
    EXPECT_EQ(size_t(t.computed), pts.size()) << "the fallback computes every voxel";
    EXPECT_EQ(t.withOps.MaxDeviationFrom(t.full), 0.0) << "the fallback IS the full route";
    EXPECT_EQ(t.route.rfind("every point: operation ", 0), 0u) << "the report names the fallback and the op that broke the raster: " << t.route;
    EXPECT_NE(t.route.find("raster N 15"), std::string::npos) << "... and the raster N a commensurate size would raise: " << t.route;
}
