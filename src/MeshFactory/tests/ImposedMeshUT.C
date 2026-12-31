// File: MeshFactory/tests/ImposedMeshUT.C  A cell's mesh under the groups of its imposition, and of a cell snapped onto its space group.
#include "gtest/gtest.h"
#include <cmath>

import qchem.MeshFactory;
import qchem.Mesh.XCPolicy;                // BeckeXCParams
import qchem.Lattice_3D.Imposition;        // ResolveImposition: the groups
import qchem.Lattice_3D.SymmetrySnap;
import qchem.Types;

using namespace qchem;

namespace
{
bool Same(const rvec3_t& a, const rvec3_t& b) {return std::fabs(a.x-b.x)+std::fabs(a.y-b.y)+std::fabs(a.z-b.z)<1e-12;}
FCCUnitCell SiDiamond()
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    return cell;
}
//! MnO AFM-II: the FCC cell doubled along [111] (as SiteGroupsUT).
UnitCell MnO_AFM2(double a=8.40)
{
    UnitCell cell=BravaisCell(Bravais::CubicF, {.a=a}, Matrix3D<int>(0,1,1, 1,0,1, 1,1,0));
    cell.AddAtom(25, {0,0,0});
    cell.AddAtom(25, {0.5,0.5,0.5}, true);
    cell.AddAtom(8,  {0.25,0.25,0.25});
    cell.AddAtom(8,  {0.75,0.75,0.75});
    return cell;
}
//! Lane H's LiCoO₂ (R-3m) cell as its deck stated it on 2026-11-29: lattice vectors to 8 digits, so √3 to 4e-9 only.
UnitCell LiCoO2AsTheDeckStatedIt()
{
    Matrix3D<double> A;   // columns are the lattice vectors
    const double v[3][3]={{2.65771281,-1.53443121,8.83585468},{0.0,3.06886242,8.83585468},{-2.65771281,-1.53443121,8.83585468}};
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) A(j,i)=v[i][j];
    UnitCell cell(A);
    cell.AddAtom(27, {0.5,0.5,0.5}); cell.AddAtom(3, {0.0,0.0,0.0}); cell.AddAtom(8, {0.2396,0.2396,0.2396}); cell.AddAtom(8, {0.7604,0.7604,0.7604});
    return cell;
}
}

//! The imposition's groups are what a cell's mesh maker builds the run's mesh under (V-MESH-FACTORY §4.1): the cell's plain mesh when it imposes nothing and asks no invariance (point for point what the cell itself
//! builds); an invariant, orbit-folded mesh when it imposes; and, magnetically, one Shubnikov spin tag per op and a flip-fixed flag
//! per mesh point.
TEST(ImposedMesh, ACellsMeshIsBuiltUnderItsGroups)
{
    const auto of=[](const CrystalImposition& imp) {return qcMesh::MeshSymmetry{.mesh=imp.meshGroup, .density=imp.averagedGroup};};
    const qcMesh::MeshParams mp{.nUniform=12, .cellKind=qcMesh::UnitCellKind::Uniform};
    const FCCUnitCell si=SiDiamond();
    const Lattice_3D lat(si, ivec3_t(1,1,1));

    const auto siMaker=MakeMeshMaker(static_cast<const UnitCell&>(si));
    const qcMesh::FoldedMesh plain=siMaker->Make(mp, of(ResolveImposition(lat, {.imposeSymmetry=false, .freeMeshInvariant=false})));
    const qcMesh::Mesh ref=MakeMesh(si, mp);
    EXPECT_FALSE(plain.HasFold());
    ASSERT_EQ(plain.size(), ref.size());
    for (size_t i=0;i<ref.size();i++)
    {
        EXPECT_TRUE(Same(plain.GetMesh()->Points()[i], ref.Points()[i])) << "point " << i;
        EXPECT_EQ(plain.GetMesh()->Weights()[i], ref.Weights()[i]) << "weight " << i;
    }

    const CrystalImposition grey=ResolveImposition(lat, {.imposeSymmetry=true});
    const qcMesh::FoldedMesh imposed=siMaker->Make(mp, of(grey));
    EXPECT_TRUE(imposed.HasFold()) << "an imposed run's density is star-averaged on its mesh";
    EXPECT_LT(imposed.NumOrbits(), imposed.size()) << "the 48 Fd-3m ops fold the mesh";
    EXPECT_FALSE(imposed.IsMagnetic());
    double W=0; const auto& w=imposed.GetMesh()->Weights(); for (size_t i=0;i<w.size();i++) W+=w[i];
    EXPECT_NEAR(W, si.GetCellVolume(), 1e-9*si.GetCellVolume()) << "the invariant mesh still integrates the cell";

    UnitCell hcp=BravaisCell(Bravais::HexagonalP, {.a=6.0, .c=9.0});   // its cell matrix is not symmetric, as the two others' are
    hcp.AddAtom(12, {1.0/3,2.0/3,0.25});
    hcp.AddAtom(12, {2.0/3,1.0/3,0.75});
    const qcMesh::FoldedMesh hex=MakeMeshMaker(hcp)->Make(mp, of(ResolveImposition(Lattice_3D(hcp, ivec3_t(1,1,1)), {.imposeSymmetry=true})));
    ASSERT_TRUE(hex.HasFold());
    EXPECT_LT(hex.NumOrbits()*8, hex.size()) << "the 24 ops of P6_3/mmc fold the mesh";

    const UnitCell mno=MnO_AFM2();
    const Lattice_3D mlat(mno, ivec3_t(1,1,1));
    const CrystalImposition mag=ResolveImposition(mlat, {.imposeSymmetry=true, .siteSpins={+1,-1,0,0}});
    const qcMesh::FoldedMesh shub=MakeMeshMaker(mno)->Make(mp, of(mag));
    EXPECT_TRUE(shub.HasFold() && shub.IsMagnetic());
    EXPECT_EQ(shub.NumSpinOps(), mag.averagedGroup->NumOps()) << "the fold is the Shubnikov group's";
    // A mesh with the whole group, and a density averaged over the operations that keep the spin: the same points, more sets.
    const qcMesh::FoldedMesh each=MakeMeshMaker(mno)->Make(mp, {.mesh=mag.meshGroup, .density=mag.averagedGroup->SpinPreserving()});
    EXPECT_TRUE(each.HasFold() && !each.IsMagnetic());
    ASSERT_EQ(each.size(), shub.size());
    for (size_t i=0;i<each.size();i++) EXPECT_TRUE(Same(each.GetMesh()->Points()[i], shub.GetMesh()->Points()[i]));
    EXPECT_GT(each.NumOrbits(), shub.NumOrbits());
}

//! A cell with the space group R-3m only to its 8 stated digits has no site-adapted angular rule at any degree (SymmetrizeMeshUT).  Moved onto the exact geometry it has.
TEST(ImposedMesh, TheSnappedLiCoO2CellHasASiteAdaptedMesh)
{
    const SymmetrySnap s=SnapToSpaceGroup(LiCoO2AsTheDeckStatedIt(), kDefaultSymmetryTol);
    const Lattice_3D lat(s.cell, ivec3_t(1,1,1));
    const auto group=lat.SymmetryUnder(lat.GetSpaceGroup().Ops());
    ASSERT_EQ(group->NumOps(), 12u);
    const qcMesh::Mesh m=MakeMesh(s.cell, qcMesh::BeckeXCParams(6, 2.0, 29), *group, qcMesh::MeshInvariance::FreeSymmetricNumerics);
    EXPECT_EQ(m.NSites(), 4u);
}
