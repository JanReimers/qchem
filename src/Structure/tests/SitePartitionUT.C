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
    return 1.0/std::sqrt(std::max(Minv(1,1),std::max(Minv(2,2),Minv(3,3))));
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
                worst=std::max(worst, std::fabs(sum-dense[g][a]));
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
