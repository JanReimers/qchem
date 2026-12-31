// File: Structure/tests/SymmetrySnapUT.C  SnapToSpaceGroup: a cell moved onto its space group's exact geometry (user ruling 2026-11-30).
#include "gtest/gtest.h"
#include <cmath>
#include <vector>
#include <iostream>
#include <string>

import qchem.Lattice_3D.SymmetrySnap;
import qchem.Lattice_3D;
import qchem.Types;
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)

using namespace qchem;

namespace
{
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

UnitCell Diamond(double a)
{
    FCCUnitCell cell(a);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    return cell;
}

//! The cell with atom \a i moved by \a d (Cartesian, bohr).
UnitCell Displaced(const UnitCell& c, size_t i, const rvec3_t& d)
{
    UnitCell out(c.GetCellMatrix());
    size_t k=0;
    const Structure& st=c;
    for (const Site& s : st.Sites()) out.Insert(Site{s.Z, s.R+(k++==i ? d : rvec3_t(0,0,0)), s.netCharge, s.spinFlip});
    return out;
}

std::vector<rvec3_t> Positions(const UnitCell& c)
{
    std::vector<rvec3_t> r;
    const Structure& st=c;
    for (const Site& s : st.Sites()) r.push_back(s.R);
    return r;
}

//! max |RᵀR - I| over the cell's Cartesian ops A W A⁻¹: how far its detected group is from a group of rotations.
double OrthogonalityError(const UnitCell& c, double tol)
{
    const Matrix3D<double>& A=c.GetCellMatrix();
    const Matrix3D<double> Ainv=Invert(A);
    double e=0.0;
    for (const auto& op : c.DetectSpaceGroup(tol).Ops())
    {
        const Matrix3D<double> R=A*op.W*Ainv, RtR=Transpose(R)*R;
        for (size_t i=0;i<3;i++) for (size_t j=0;j<3;j++) e=qchem::NanMax(e, std::abs(RtR(i,j)-(i==j ? 1.0 : 0.0)));
    }
    return e;
}
} // namespace

// A NEARLY symmetric cell always snaps, whatever atom is off, by however little, and wherever to.  MnO AFM-II with one atom 3e-5 to 1e-4 bohr off (an imported file, a geometry step) once
// stopped here with "the detection and the snap disagree": the list that the detection gave was a group only when a translation that is nearly the lattice's counts as one.
TEST(SymmetrySnap, ANearlySymmetricCellAlwaysSnaps)
{
    UnitCell mno=BravaisCell(Bravais::CubicF, {.a=8.40}, Matrix3D<int>(0,1,1, 1,0,1, 1,1,0));
    mno.AddAtom(25, {0,0,0}); mno.AddAtom(25, {0.5,0.5,0.5}); mno.AddAtom(8, {0.25,0.25,0.25}); mno.AddAtom(8, {0.75,0.75,0.75});
    for (size_t atom=0; atom<4; atom++)
        for (const rvec3_t dir : {rvec3_t(1,0,0), rvec3_t(1,1,1), rvec3_t(1,-1,0), rvec3_t(0.3,-0.7,0.648)})
            for (double d : {1e-6, 1e-5, 2e-5, 3e-5, 4e-5, 5e-5, 7e-5, 1e-4, 1.5e-4, 2e-4, 3e-4, 1e-3})
            {
                SCOPED_TRACE("atom "+std::to_string(atom)+", moved by "+std::to_string(d*1e6)+"e-6 bohr along ("+std::to_string(dir.x)+","+std::to_string(dir.y)+","+std::to_string(dir.z)+")");
                const UnitCell near=Displaced(mno, atom, d*(dir/norm(dir)));
                EXPECT_TRUE(near.DetectSymmetry(near.DetectSpaceGroup(kDefaultSymmetryTol).Ops(), 4.0*kDefaultSymmetryTol)) << "the detected operations move the atoms as a group";
                SymmetrySnap s{near, 0, 0.0, 0.0};
                ASSERT_NO_THROW(s=SnapToSpaceGroup(near, kDefaultSymmetryTol));
                EXPECT_LT(s.maxAtomMove, 4.0*kDefaultSymmetryTol);
            }
}

// An exactly symmetric cell does not move (roundoff aside), and keeps its group: Si diamond, Fd-3m, 48 ops in the primitive cell.
TEST(SymmetrySnap, AnExactCellDoesNotMove)
{
    const UnitCell si=Diamond(10.26);
    const SymmetrySnap s=SnapToSpaceGroup(si, kDefaultSymmetryTol);
    EXPECT_EQ(s.order, 48u);
    EXPECT_LT(s.maxAtomMove, 1e-13);
    EXPECT_LT(s.maxCellMove, 1e-13);
}

// THE CASE THE SNAP EXISTS FOR (lane H's LiCoO₂, 2026-11-29): a cell R-3m only to its stated 8 digits has Cartesian ops orthogonal to
// 3.6e-9, and no site-adapted angular rule at any degree.  Snapped, it carries R-3m exactly, and it moved by about its last stated digit.
// (Its mesh then builds: ImposedMesh.TheSnappedLiCoO2CellHasASiteAdaptedMesh, UTMeshFactory.)
TEST(SymmetrySnap, TheDecksEightDigitLiCoO2CellSnapsOntoR3m)
{
    const UnitCell stated=LiCoO2AsTheDeckStatedIt();
    ASSERT_GT(OrthogonalityError(stated, kDefaultSymmetryTol), 1e-9) << "the stated cell must be inexact, or this test proves nothing";
    const SymmetrySnap s=SnapToSpaceGroup(stated, kDefaultSymmetryTol);
    std::cout<<"[MEASURE] LiCoO2 8-digit snap: order "<<s.order<<", max atom move "<<s.maxAtomMove<<" bohr, max lattice-vector move "
             <<s.maxCellMove<<" bohr"<<std::endl;
    EXPECT_EQ(s.order, 12u) << "R-3m";
    // Every atom sits on the 3-fold axis (fractional (x,x,x)), which the metric snap leaves in place: only the lattice moves.
    EXPECT_LT(s.maxCellMove, 1e-7) << "8 stated digits: the snap completes them, it does not change the model";
    EXPECT_GT(s.maxCellMove, 1e-10) << "the stated cell was not exact, so something had to move";
    EXPECT_LT(s.maxAtomMove, 1e-7);
    EXPECT_LT(OrthogonalityError(s.cell, 1e-9), 1e-14) << "the snapped group is a group of rotations to roundoff";
}

// A distortion ABOVE the tolerance is the model, not noise: Si with one atom moved 1e-3 bohr is detected at symmetryTol 1e-4 as the lower
// group the distortion leaves, and the snap onto THAT group moves nothing.
TEST(SymmetrySnap, ADistortionAboveTheToleranceIsNotSnapped)
{
    const rvec3_t d(1e-3, 0.0, 0.0);
    const UnitCell bent=Displaced(Diamond(10.26), 1, d);
    const SymmetrySnap s=SnapToSpaceGroup(bent, kDefaultSymmetryTol);
    EXPECT_LT(s.order, 48u) << "the distortion is above the tolerance: not Fd-3m";
    EXPECT_LT(s.maxAtomMove, 1e-12) << "the distorted cell carries its lower group exactly: the snap moves nothing";
    EXPECT_LT(s.maxCellMove, 1e-12);
    const std::vector<rvec3_t> r0=Positions(bent), r1=Positions(s.cell);
    EXPECT_NEAR(r1[1].x-r1[0].x, r0[1].x-r0[0].x, 1e-12) << "the distortion survives";
}

// A distortion BELOW the tolerance is noise: Si with one atom moved 1e-5 bohr snaps back onto Fd-3m, exactly, and the snap reports a move of
// about the distortion (the projection shares it between the two atoms: each moves by half).
TEST(SymmetrySnap, ADistortionBelowTheToleranceIsSnappedAway)
{
    const rvec3_t d(1e-5, 0.0, 0.0);
    const UnitCell bent=Displaced(Diamond(10.26), 1, d);
    const SymmetrySnap s=SnapToSpaceGroup(bent, kDefaultSymmetryTol);
    EXPECT_EQ(s.order, 48u);
    EXPECT_NEAR(s.maxAtomMove, 0.5e-5, 1e-11);
    EXPECT_EQ(s.cell.DetectSpaceGroup(1e-10).Order(), 48u) << "snapped exactly: Fd-3m at roundoff tolerance";
    const std::vector<rvec3_t> r=Positions(s.cell);
    const rvec3_t bond=r[1]-r[0];
    const double q=10.26/4;
    EXPECT_NEAR(bond.x, q, 1e-13); EXPECT_NEAR(bond.y, q, 1e-13); EXPECT_NEAR(bond.z, q, 1e-13);
}

// The lattice metric snaps too: a cubic cell stated with one edge 1e-6 bohr long is cubic within 1e-4, and comes back with three equal
// edges and right angles (the metric averaged over O_h); its orientation is kept.
TEST(SymmetrySnap, ANearlyCubicMetricSnapsToCubic)
{
    Matrix3D<double> A;   // simple cubic, edge 8, the first edge stretched by 1e-6
    A(0,0)=8.0+1e-6; A(1,1)=8.0; A(2,2)=8.0;
    UnitCell cell(A);
    cell.AddAtom(11, {0,0,0});
    cell.AddAtom(9,  {0.5,0.5,0.5});
    const SymmetrySnap s=SnapToSpaceGroup(cell, kDefaultSymmetryTol);
    EXPECT_EQ(s.order, 48u);
    const Matrix3D<double>& Ap=s.cell.GetCellMatrix();
    const double e=8.0+1e-6/3;   // the averaged metric's edge, to first order
    for (size_t i=0;i<3;i++) for (size_t j=0;j<3;j++) EXPECT_NEAR(Ap(i,j), i==j ? e : 0.0, 1e-12) << i << "," << j;
}
