// File: src/Structure/tests/SiteGroupsUT.C  The two site groups a Hubbard manifold is resolved under
// (doc/OpenWork.md step 5 increment 2): Lattice_3D::SiteRotations (the decoration's Shubnikov stabiliser,
// a SPACE-GROUP property) and Lattice_3D::SiteEnvironmentRotations (the coordination polyhedron's point
// group, a CHEMICAL property).  The MnO AFM-II supercell is the case that separates them: rhombohedral, so
// its space-group stabiliser at Mn is D_3d (12) with OR without decoration, while the MnO6 octahedron is
// O_h (48) -- the t2g/e_g parentage a d level is named by lives in the environment, not the cell
// (measured 2026-09-21: the tree's "grey stabiliser = O_h" claim was false for the supercell).
#include "gtest/gtest.h"
#include <stdexcept>
#include <string>
#include <vector>
#include <memory>
#include <cmath>

import qchem.Symmetry.StructureSymmetry;
import qchem.Symmetry.IsotypicDecomposition;
import qchem.Symmetry.Molecule.OperationRep;
import qchem.Symmetry.Molecule.SphericalRep;   // how a d level turns with a rotation
import qchem.Lattice_3D;    // Lattice_3D, UnitCell, FCCUnitCell, BravaisCell
import qchem.Types;

using namespace qchem;

namespace
{
bool Same(const rmat3_t& A, const rmat3_t& B, double tol)
{
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) if (std::fabs(A(i,j)-B(i,j))>tol) return false;
    return true;
}
bool Contains(const std::vector<rmat3_t>& G, const rmat3_t& R, double tol=1e-8) { for (const auto& g : G) if (Same(g,R,tol)) return true; return false; }
bool IsOrthogonal(const rmat3_t& R)
{
    const rmat3_t G=Transpose(R)*R;
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) if (std::fabs(G(i,j)-(i==j?1.0:0.0))>1e-8) return false;
    return true;
}
//! MnO AFM-II: the FCC cell doubled along [111], Mn at 0 and (1/2,1/2,1/2), O at (1/4,1/4,1/4) and (3/4,3/4,3/4)
//! in the doubled cell's fractional coordinates.
UnitCell MnO_AFM2(double a=8.40)
{
    UnitCell cell=BravaisCell(Bravais::CubicF, {.a=a}, Matrix3D<int>(0,1,1, 1,0,1, 1,1,0));
    cell.AddAtom(25, {0,0,0});
    cell.AddAtom(25, {0.5,0.5,0.5}, true);
    cell.AddAtom(8,  {0.25,0.25,0.25});
    cell.AddAtom(8,  {0.75,0.75,0.75});
    return cell;
}
}

TEST(SiteGroups, MnOAFM2_TheCellStabiliserIsD3dEitherWayAndTheEnvironmentIsOh)
{
    Lattice_3D lat(MnO_AFM2(), ivec3_t(1,1,1));
    const std::vector<int> afm{+1,-1,0,0};
    const auto site=lat.SiteRotations(0, afm);
    const auto grey=lat.SiteRotations(0, {});
    const auto env =lat.SiteEnvironmentRotations(0).rotations;
    EXPECT_EQ(site.size(), 12u) << "D_3d: the Shubnikov stabiliser of the ordered Mn";
    EXPECT_EQ(grey.size(), 12u) << "the SUPERCELL's grey stabiliser is D_3d too -- it cannot name t2g/e_g";
    EXPECT_EQ(env.size(),  48u) << "the MnO6 octahedron + fcc Mn12 CoordinationSphere: O_h";
    for (const auto& R : env) EXPECT_TRUE(IsOrthogonal(R));
    // The site group is a subgroup of the environment group (the slot table needs Tr(P_site P_grey) integral).
    for (const auto& R : site) EXPECT_TRUE(Contains(env, R));
    for (const auto& R : grey) EXPECT_TRUE(Contains(env, R));
    // Between an up and a down Mn, half of the operations that keep the O in place exchange the two: with moments they need a spin flip.
    EXPECT_EQ(lat.SiteRotations(2, {}).size(), 12u) << "D_3d";
    EXPECT_EQ(lat.SiteRotations(2, afm).size(), 6u) << "C_3v";
    // The second Mn sees the same chemistry.
    EXPECT_EQ(lat.SiteEnvironmentRotations(1).rotations.size(), 48u);
    // O sits in an Mn6 octahedron: O_h as well.
    EXPECT_EQ(lat.SiteEnvironmentRotations(2).rotations.size(), 48u);
}

//! An atom a little off its symmetric place, as after a geometry step.  The rotations of each site's environment are still a group that holds the site's own, which is what the
//! names of the +U levels need: IsotypicDecomposition throws without it.  At 3e-4 bohr the second Mn once got 46 of the 48 operations of O_h, 88 products missing; at 1e-5 bohr the
//! first got 2, though its own group has 12.
TEST(SiteGroups, ADisplacedAtomLeavesEveryEnvironmentAGroupThatHoldsTheSitesOwn)
{
    const std::vector<int> afm{+1,-1,0,0};
    Symmetry::Molecule::AoLMultiplet d2{.lMultipletType=2, .center=rvec3_t(0,0,0), .norm=rvec_t{1.0, 1.0, 1.0/std::sqrt(3.0), 1.0, 0.5}, .offset=0,
                                        .rep=std::make_shared<Symmetry::Molecule::SphericalLMultipletRep>(Math::SphericalLMultiplet(2)), .exponents={}, .coefficients={}};
    auto matrices=[&](const std::vector<rmat3_t>& G){ return Symmetry::Molecule::BuildOnSiteRep({d2}, G); };
    size_t smaller=0;   // environments whose group needed a smaller tolerance
    for (const rvec3_t dir : {rvec3_t(1,0,0), rvec3_t(1,1,1), rvec3_t(0.3,-0.7,0.648)})
        for (double d : {1e-7, 1e-6, 1e-5, 3e-5, 1e-4, 2e-4, 3e-4, 4e-4, 1e-3, 1e-2})
        {
            UnitCell cell=MnO_AFM2();
            std::vector<rvec3_t> R; for (const Site& s : cell.Sites()) R.push_back(s.R);
            R[0]+=d*(dir/norm(dir));
            cell.MoveSites(R);
            const Lattice_3D lat(cell, ivec3_t(1,1,1));
            for (size_t atom=0; atom<4; atom++)
            {
                SCOPED_TRACE("atom "+std::to_string(atom)+", moved by "+std::to_string(d*1e6)+"e-6 bohr along ("+std::to_string(dir.x)+","+std::to_string(dir.y)+","+std::to_string(dir.z)+")");
                std::vector<rmat3_t> own, env;
                ASSERT_NO_THROW(own=lat.SiteRotations(atom, afm));
                SiteEnvironment found;
                ASSERT_NO_THROW(found=lat.SiteEnvironmentRotations(atom, 3, 1e-4));
                env=found.rotations;
                smaller += !found.sitesOwnGroup && found.tol<1e-4;
                if (found.sitesOwnGroup) EXPECT_EQ(env.size(), lat.SiteRotations(atom, {}).size());
                size_t missing=0;
                for (const auto& a : env) for (const auto& b : env) missing+=!Contains(env, a*b);
                EXPECT_EQ(missing, 0u) << "of the products of " << env.size() << " operations";
                for (const auto& r : own) EXPECT_TRUE(Contains(env, r, 1e-4)) << env.size() << " operations of the environment, " << own.size() << " of the site";
                EXPECT_NO_THROW(Symmetry::IsotypicDecomposition(matrices(own), matrices(env)));
            }
        }
    EXPECT_GT(smaller, 0u) << "a displacement near the tolerance must need a smaller one, or this test does not reach the search";
}

//! Rutile TiO2 (the QE hp.x oracle cell, materials.json "TiO2_rutile"): every O has its three Ti and its nearest
//! O neighbour in one (1-10) mirror plane, so its first three CoordinationSpheres are COPLANAR.  That planar environment once
//! threw "no finite point group" (2026-10-21, the ortho-atomic O 2p spectators); its group is C_2v (mmm's O site, m.m2).
TEST(SiteGroups, RutileTiO2_APlanarOEnvironmentIsC2v_AndTiIsD2h)
{
    UnitCell cell=BravaisCell(Bravais::TetragonalP, {.a=8.681591, .c=5.591509});
    const double u=0.3057;
    cell.AddAtom(22, {0,0,0});
    cell.AddAtom(22, {0.5,0.5,0.5});
    cell.AddAtom(8,  {u,u,0});
    cell.AddAtom(8,  {0.5+u,0.5-u,0.5});
    cell.AddAtom(8,  {0.5-u,0.5+u,0.5});
    cell.AddAtom(8,  {1-u,1-u,0});
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    for (size_t o=2;o<6;o++)
    {
        const auto env=lat.SiteEnvironmentRotations(o).rotations;
        EXPECT_EQ(env.size(), 4u) << "O site " << o << ": C_2v";
        for (const auto& R : env) EXPECT_TRUE(IsOrthogonal(R));
        // Every crystal symmetry fixing the site maps its environment onto itself.
        for (const auto& R : lat.SiteRotations(o, {})) EXPECT_TRUE(Contains(env, R)) << "O site " << o;
    }
    for (size_t ti=0;ti<2;ti++)
    {
        const auto env=lat.SiteEnvironmentRotations(ti).rotations;
        EXPECT_EQ(env.size(), 8u) << "Ti site " << ti << ": D_2h (the distorted TiO6 octahedron)";
        for (const auto& R : lat.SiteRotations(ti, {})) EXPECT_TRUE(Contains(env, R)) << "Ti site " << ti;
    }
}

TEST(SiteGroups, DiamondSi_TheEnvironmentIsTd_AndAgreesWithTheCellStabiliser)
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    Lattice_3D lat(cell, ivec3_t(1,1,1));
    const auto site=lat.SiteRotations(0, {});
    const auto env =lat.SiteEnvironmentRotations(0).rotations;
    EXPECT_EQ(site.size(), 24u);
    EXPECT_EQ(env.size(),  24u) << "the primitive cell already carries the full site symmetry: T_d both ways";
    for (const auto& R : site) EXPECT_TRUE(Contains(env, R));
    // Exactly one CoordinationSphere (the 4 nearest neighbours alone) is a regular tetrahedron: still T_d, and no more.
    EXPECT_EQ(lat.SiteEnvironmentRotations(0, 1).rotations.size(), 24u);
}

//! The cell hands its own atoms to the search, in the order of Sites(); a group it does not have is an error with a reason, and for the lattice's own a broken invariant.
TEST(SiteGroups, HowAGroupMovesTheCellsOwnAtoms)
{
    const Lattice_3D lat(MnO_AFM2(), ivec3_t(1,1,1));
    const auto ops=lat.GetSpaceGroup().Ops();
    const auto symmetry=lat.SymmetryUnder(ops);
    EXPECT_EQ(symmetry->NumOps(), ops.size());
    ASSERT_EQ(symmetry->NumAtoms(), 4u);
    EXPECT_EQ(symmetry->RepresentativeOf(1), 0u) << "the two Mn";
    EXPECT_EQ(symmetry->RepresentativeOf(3), 2u) << "the two O";
    EXPECT_EQ(symmetry->RotationsAbout(0).size(), 12u);

    const std::vector<Symmetry::SymOp> alongA{{rmat3_t(), rvec3_t(0,0,0)}, {rmat3_t(), rvec3_t(0.5,0,0)}};
    const auto detected=lat.GetUnitCell().DetectSymmetry(alongA, 1e-6);
    ASSERT_FALSE(detected);
    EXPECT_NE(detected.Error().find("bohr from the nearest atom"), std::string::npos) << detected.Error();
    EXPECT_THROW((void)lat.SymmetryUnder(alongA), std::logic_error);
}
