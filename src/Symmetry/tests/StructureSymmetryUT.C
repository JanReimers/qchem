// File: Symmetry/tests/StructureSymmetryUT.C  What the makers accept: found groups whole, in cells that hold several primitive ones too, and nothing that is no group.
#include <gtest/gtest.h>
#include <cmath>
#include <string>
#include <vector>
import qchem.Symmetry.StructureSymmetry;
import qchem.Symmetry.Lattice_3D.SpaceGroup;
import qchem.Blaze;
import qchem.Vector3D;

using namespace qchem;
using Symmetry::StructureSymmetry;
using Symmetry::SymOp;
namespace SL=qchem::Symmetry::Lattice_3D;

namespace
{
const rmat3_t kE;
SymOp TurnZ(double degrees, rvec3_t tau=rvec3_t(0,0,0))
{
    const double c=std::cos(degrees*std::acos(-1.0)/180), s=std::sin(degrees*std::acos(-1.0)/180);
    return {rmat3_t(c,-s,0, s,c,0, 0,0,1), tau};
}
std::string Why(const rmat3_t& A, const std::vector<int>& Z, const std::vector<rvec3_t>& f, const std::vector<SymOp>& ops)
{
    const auto found=StructureSymmetry::Detect(A, Z, f, ops, 1e-6);
    return found ? "" : found.Error();
}
}

//! A cell of four primitive ones: the pure translations are operations of their own, and each of them moves every atom.
TEST(StructureSymmetry, AFoundGroupPassesWithItsCentringTranslations)
{
    const rmat3_t A(10,0,0, 0,10,0, 0,0,10);
    const std::vector<int> Z{11,11,11,11, 17,17,17,17};
    const std::vector<rvec3_t> f{{0,0,0},{0,0.5,0.5},{0.5,0,0.5},{0.5,0.5,0}, {0.5,0,0},{0,0.5,0},{0,0,0.5},{0.5,0.5,0.5}};
    std::vector<SL::AtomSite> sites;
    for (size_t a=0;a<Z.size();a++) sites.push_back({Z[a], f[a]});
    const std::vector<SymOp> ops=SL::SpaceGroup::DetectWithin(A, sites, 1e-6).Ops();
    ASSERT_EQ(ops.size(), 192u);
    const auto found=StructureSymmetry::Detect(A, Z, f, ops, 1e-6);
    ASSERT_TRUE(found) << found.Error();
    const auto& s=**found;
    EXPECT_EQ(s.NumOps(), 192u);
    EXPECT_EQ(s.RepresentativeOf(3), 0u);
    EXPECT_EQ(s.RepresentativeOf(7), 4u);
    EXPECT_EQ(s.RotationsAbout(0).size(), 48u);
    EXPECT_EQ(s.Displacements().columns(), 0u);
    EXPECT_EQ(s.Strains().size(), 1u);

    std::vector<SymOp> one=ops; one.pop_back();
    EXPECT_NE(Why(A, Z, f, one).find("not a group"), std::string::npos) << "one operation short";
}

//! These lists take every atom to an atom, and each one equally often, so only the products show that they are no groups.
TEST(StructureSymmetry, AListWhoseProductsAreMissingIsNoGroup)
{
    const rmat3_t A(6,0,0, 0,6,0, 0,0,9);
    const std::vector<rvec3_t> origin{{0,0,0}};
    EXPECT_EQ (Why(A, {14}, origin, {TurnZ(0), TurnZ(90), TurnZ(180), TurnZ(270)}), "");
    EXPECT_NE(Why(A, {14}, origin, {TurnZ(0), TurnZ(90)}).find("the product of two of them is missing"), std::string::npos) << "a quarter turn without the half turn";
    EXPECT_NE(Why(A, {14}, origin, {TurnZ(90)}).find("the product"), std::string::npos) << "without the identity";

    // The same rotations throughout, and only the atoms tell the operations apart: four atoms in a row, moved on by one of them.
    const std::vector<int> Z{14,14,14,14};
    const std::vector<rvec3_t> row{{0,0,0}, {0,0,0.25}, {0,0,0.5}, {0,0,0.75}};
    auto up=[](double z) {return SymOp{kE, rvec3_t(0,0,z)};};
    EXPECT_EQ(Why(A, Z, row, {up(0), up(0.25), up(0.5), up(0.75)}), "");
    EXPECT_EQ(Why(A, Z, row, {up(0), up(0.5)}), "");
    EXPECT_EQ(Why(A, Z, row, {up(1), up(-0.5)}), "") << "whole lattice vectors make no difference";
    EXPECT_NE(Why(A, Z, row, {up(0), up(0.25)}), "");

    // Atom 0 stays in place under all of these, so only the rotations tell them apart.
    const std::vector<rvec3_t> cross{{0,0,0}, {0.3,0,0}, {0,0.3,0}, {0.7,0,0}, {0,0.7,0}};
    EXPECT_EQ (Why(A, {22,8,8,8,8}, cross, {TurnZ(0), TurnZ(90), TurnZ(180), TurnZ(270)}), "");
    EXPECT_NE(Why(A, {22,8,8,8,8}, cross, {TurnZ(0), TurnZ(90), TurnZ(270)}), "");
}

//! Mirrors and turns do not commute, and here every operation moves atom 0 somewhere else: the product must be taken in the right order.
TEST(StructureSymmetry, OperationsThatDoNotCommute)
{
    std::vector<SymOp> c3v; std::vector<rvec3_t> r;
    for (int i=0;i<3;i++)
    {
        c3v.push_back(TurnZ(120*i));
        c3v.push_back({TurnZ(120*i).W*rmat3_t(1,0,0, 0,-1,0, 0,0,1), rvec3_t(0,0,0)});
        for (double y : {0.4,-0.4}) r.push_back(TurnZ(120*i).W*rvec3_t(1.8,y,0));
    }
    const auto found=StructureSymmetry::Detect({1,1,1,1,1,1}, r, c3v, 1e-6);
    ASSERT_TRUE(found) << found.Error();
    EXPECT_EQ((*found)->RotationsAbout(0).size(), 1u);
}

TEST(StructureSymmetry, ASmallTurnIsNotTakenForItsDouble)
{
    EXPECT_FALSE(StructureSymmetry::Detect({18}, {rvec3_t(0,0,0)}, {TurnZ(0), TurnZ(5)}, 1e-6));
}

//! Operations found on slightly displaced atoms are a little off, and still a group.
TEST(StructureSymmetry, OperationsOffByLessThanTheToleranceStillPass)
{
    std::vector<SymOp> ops{TurnZ(0), TurnZ(120), TurnZ(240)};
    ops[1].W(0,1)+=1e-4; ops[2].W(1,0)-=1e-4;
    std::vector<rvec3_t> r;
    for (int i=0;i<3;i++) r.push_back(TurnZ(120*i).W*rvec3_t(1.8,0,0));
    const auto found=StructureSymmetry::Detect({1,1,1}, r, ops, 1e-3);
    EXPECT_TRUE(found) << found.Error();
    EXPECT_FALSE(StructureSymmetry::Detect({1,1,1}, r, ops, 1e-6)) << "the tolerance on the places still counts";
}
