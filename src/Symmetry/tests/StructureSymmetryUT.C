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

namespace
{
constexpr auto kFlip=Symmetry::SpinAction::Flip;
//! A square cell with two equal atoms of opposite moments, one in the middle of each side: a quarter turn exchanges them and flips the spin, a half turn does neither.  Doubled
//! along z, so that every operation comes with half that translation too: 8 operations, numbered 0, 90, 180, 270 degrees and the same with the translation.
struct Altermagnet
{
    rmat3_t              A{6,0,0, 0,6,0, 0,0,9};
    std::vector<int>     Z{25,25,25,25};
    std::vector<rvec3_t> f{{0.5,0,0}, {0,0.5,0}, {0.5,0,0.5}, {0,0.5,0.5}};
    std::vector<SymOp>   ops;
    Altermagnet()
    {
        for (const double z : {0.0, 0.5})
            for (int i=0;i<4;i++) {SymOp op=TurnZ(90*i, rvec3_t(0,0,z)); op.sigma= i%2 ? kFlip : Symmetry::SpinAction::None; ops.push_back(op);}
    }
    Symmetry::StructureSymmetryPtr Whole() const
    {
        auto found=StructureSymmetry::Detect(A, Z, f, ops, 1e-6);
        if (!found) throw std::logic_error(found.Error());
        return found.TakeValue();
    }
};
//! Which of the operations \a ops the group has.
std::vector<size_t> Which(const StructureSymmetry& s, const std::vector<SymOp>& ops)
{
    std::vector<size_t> w;
    for (size_t k=0;k<ops.size();k++) if (s.Contains(ops[k])) w.push_back(k);
    return w;
}
using Numbers=std::vector<size_t>;
}

TEST(StructureSymmetry, EachRulePicksItsOperationsAndTheAtomsFollow)
{
    const Altermagnet m;
    const auto all=m.Whole();
    EXPECT_EQ(Which(*all, m.ops), (Numbers{0,1,2,3,4,5,6,7}));
    EXPECT_EQ(all->RepresentativeOf(3), 0u);

    const auto keepSpin=all->SpinPreserving();
    EXPECT_EQ(Which(*keepSpin, m.ops), (Numbers{0,2,4,6}));
    EXPECT_EQ(keepSpin->NumOps(), 4u);
    EXPECT_EQ(keepSpin->RepresentativeOf(1), 1u) << "atoms of opposite moments are not related any more";
    EXPECT_EQ(keepSpin->RepresentativeOf(2), 0u);
    EXPECT_EQ(keepSpin->RepresentativeOf(3), 1u);
    for (size_t k=0;k<4;k++)
    {
        const size_t was=2*k;
        for (size_t a=0;a<4;a++) {EXPECT_EQ(keepSpin->ImageOf(k, a), all->ImageOf(was, a)); EXPECT_TRUE(keepSpin->LatticeShift(k, a)==all->LatticeShift(was, a));}
        EXPECT_EQ(norm((keepSpin->Rotations()[k]-all->Rotations()[was])*rvec3_t(1,2,3)), 0.0);
    }
    EXPECT_LT(keepSpin->LargestMiss(m.f), 1e-14);
    EXPECT_EQ(keepSpin->Strains().size(), 4u) << "a half turn keeps four strains, a quarter turn two";
    EXPECT_EQ(all->Strains().size(), 2u);

    EXPECT_EQ(Which(*all->WithoutTranslation(), m.ops), (Numbers{0,1,2,3}));
    EXPECT_EQ(Which(*keepSpin->WithoutTranslation(), m.ops), (Numbers{0,2}));

    const rvec3_t none(0,0,0);
    EXPECT_EQ(all->KeepingKMesh(ivec3_t(4,4,1), none)->NumOps(), 8u);
    EXPECT_EQ(Which(*all->KeepingKMesh(ivec3_t(4,2,1), none), m.ops), (Numbers{0,2,4,6})) << "a quarter turn takes x to y";
    EXPECT_EQ(Which(*all->KeepingKMesh(ivec3_t(4,4,1), rvec3_t(0.5,0,0)), m.ops), (Numbers{0,2,4,6})) << "nor does it keep a shift along x alone";
    EXPECT_EQ(all->KeepingKMesh(ivec3_t(4,4,1), rvec3_t(0.5,0.5,0))->NumOps(), 8u);
    EXPECT_EQ(Which(*all->KeepingKMesh(ivec3_t(4,4,1), rvec3_t(0.25,0,0)), m.ops), (Numbers{0,4}));

    EXPECT_EQ(all->MakeStarGroup()->size(), 8u);
    EXPECT_EQ(keepSpin->MakeStarGroup()->size(), 4u);
}

TEST(StructureSymmetry, AStatedSubgroup)
{
    const Altermagnet m;
    const auto all=m.Whole();
    const rmat3_t half=m.ops[2].W, quarter=m.ops[1].W;
    const auto stated=all->Only({half, kE});
    ASSERT_TRUE(stated) << stated.Error();
    EXPECT_EQ(Which(**stated, m.ops), (Numbers{0,2,4,6})) << "with every translation, in the group's order and not in the list's";

    const auto flips=all->Only({kE, quarter, half, m.ops[3].W});
    ASSERT_FALSE(flips) << "the quarter turns flip the spin";
    EXPECT_NE(flips.Error().find("operation #2 is not a spin-preserving operation"), std::string::npos) << flips.Error();
    const auto mirror=all->SpinPreserving()->Only({kE, half, rmat3_t(1,0,0, 0,-1,0, 0,0,1)});
    ASSERT_FALSE(mirror);
    EXPECT_NE(mirror.Error().find("operation #3 is not an operation of the structure's group"), std::string::npos) << mirror.Error();

    const auto turns=StructureSymmetry::Detect(m.A, {14}, {rvec3_t(0,0,0)}, {TurnZ(0), TurnZ(90), TurnZ(180), TurnZ(270)}, 1e-6);
    ASSERT_TRUE(turns);
    EXPECT_FALSE((*turns)->Only({kE, quarter})) << "both are there, and their products are not";
    EXPECT_EQ((*(*turns)->Only({kE}))->NumOps(), 1u);
    EXPECT_THROW((void)(*turns)->Only({}), std::invalid_argument);
}

//! Whether an operation flips the spin is part of it, for the products and for the question whether the group has it.
TEST(StructureSymmetry, TheSpinCountsInAGroup)
{
    Altermagnet m;
    EXPECT_FALSE(m.Whole()->Contains(TurnZ(90))) << "it is there with a flip only";
    m.ops[6].sigma=kFlip;
    EXPECT_NE(Why(m.A, m.Z, m.f, m.ops).find("the product of two of them is missing"), std::string::npos) << "a half turn keeps the spin, and with the translation it must too";
}

//! A magnetic group's translations are not reduced to one cell, so an operation may come with a lattice vector, and may come twice.
TEST(StructureSymmetry, ALatticeVectorIsNoTranslation)
{
    const rmat3_t A(6,0,0, 0,6,0, 0,0,9);
    const std::vector<SymOp> ops{TurnZ(0, rvec3_t(0,0,1)), TurnZ(180, rvec3_t(-1,0,0)), TurnZ(0)};
    const auto found=StructureSymmetry::Detect(A, {14}, {rvec3_t(0,0,0)}, ops, 1e-6);
    ASSERT_TRUE(found) << found.Error();
    const auto once=(*found)->WithoutTranslation();
    EXPECT_EQ(once->NumOps(), 2u) << "each rotation once";
    EXPECT_TRUE(once->Contains(TurnZ(0)) && once->Contains(TurnZ(180, rvec3_t(3,-2,0))));
    EXPECT_FALSE(once->Contains(TurnZ(180, rvec3_t(0.5,0,0))));

    // Half a lattice vector is a translation, along each axis.
    for (const rvec3_t& along : {rvec3_t(0.5,0,0), rvec3_t(0,0.5,0), rvec3_t(0,0,0.5)})
    {
        const auto two=StructureSymmetry::Detect(A, {14,14}, {rvec3_t(0,0,0), along}, {TurnZ(0, along), TurnZ(0)}, 1e-6);
        ASSERT_TRUE(two) << two.Error();
        const auto still=(*two)->WithoutTranslation();
        EXPECT_TRUE(still->NumOps()==1 && still->Contains(TurnZ(0)));
    }
}

//! In hexagonal axes the mirror that keeps the first vector takes the k point (k1,k2) to (k1,-k1-k2): it keeps two points along the second axis, and not two along the first.
TEST(StructureSymmetry, TheMeshAMirrorKeepsInAHexagonalCell)
{
    const double a=5.0;
    const rmat3_t A(a,-a/2,0, 0,a*std::sqrt(3.0)/2,0, 0,0,8);
    const auto found=StructureSymmetry::Detect(A, {14}, {rvec3_t(0,0,0)}, {TurnZ(0), {rmat3_t(1,-1,0, 0,-1,0, 0,0,1), rvec3_t(0,0,0)}}, 1e-6);
    ASSERT_TRUE(found) << found.Error();
    EXPECT_EQ((*found)->KeepingKMesh(ivec3_t(1,2,1), rvec3_t(0,0,0))->NumOps(), 2u);
    EXPECT_EQ((*found)->KeepingKMesh(ivec3_t(2,1,1), rvec3_t(0,0,0))->NumOps(), 1u);
}

//! The bands of one spin have the symmetry of the operations that keep the spin, and time reversal.  Here a half turn and time reversal do the same in the plane, so of 4x4 points the
//! 4 that are their own opposite stay and the other 12 pair up: 10.  With the quarter turns there would be 6.
TEST(StructureSymmetry, TheKPointsOfOneSpin)
{
    const Altermagnet m;
    const auto all=m.Whole();
    const auto k=all->IrreducibleKPoints(ivec3_t(4,4,1), rvec3_t(0,0,0));
    EXPECT_EQ(k.numOps, 4u) << "none and the half turn, each with time reversal; the translations make no difference";
    EXPECT_EQ(k.points.size(), 10u);
    EXPECT_NEAR(k.WeightSum(), 1.0, 1e-14);

    // Without the moments the quarter turns count.
    const auto turns=StructureSymmetry::Detect(m.A, {14}, {rvec3_t(0,0,0)}, {TurnZ(0), TurnZ(90), TurnZ(180), TurnZ(270)}, 1e-6);
    ASSERT_TRUE(turns);
    EXPECT_EQ((*turns)->IrreducibleKPoints(ivec3_t(4,4,1), rvec3_t(0,0,0)).points.size(), 6u);
    EXPECT_EQ((*turns)->IrreducibleKPoints(ivec3_t(4,2,1), rvec3_t(0,0,0)).points.size(), 6u) << "8 points, 4 of them their own opposite: the quarter turns are left out";
}

//! In hexagonal axes a rotation's matrix on k is not the one on positions: W^-T, and with W itself the points would not match.
TEST(StructureSymmetry, TheKPointsOfAHexagonalCell)
{
    const double a=5.0;
    const rmat3_t A(a,-a/2,0, 0,a*std::sqrt(3.0)/2,0, 0,0,8);
    const rmat3_t third(0,-1,0, 1,-1,0, 0,0,1);
    const std::vector<SymOp> ops{{kE, rvec3_t(0,0,0)}, {third, rvec3_t(0,0,0)}, {third*third, rvec3_t(0,0,0)}};
    const auto found=StructureSymmetry::Detect(A, {14}, {rvec3_t(0,0,0)}, ops, 1e-6);
    ASSERT_TRUE(found) << found.Error();
    const auto k=(*found)->IrreducibleKPoints(ivec3_t(3,3,1), rvec3_t(0,0,0));
    EXPECT_EQ(k.numOps, 6u);
    // The corners K=(1/3,1/3) and -K are fixed by the turn and exchanged by time reversal; so of the 9 points Gamma, one K and the star of six remain.
    ASSERT_EQ(k.points.size(), 3u);
    for (const auto& p : k.points) EXPECT_EQ(p.starSize, p.index==ivec3_t(0,0,0) ? 1 : p.index==ivec3_t(1,1,0) ? 2 : 6);
}

//! A molecule away from the origin turns about its own centre, so its operations have translations.  It has no k points.
TEST(StructureSymmetry, AMoleculesSubgroups)
{
    const std::vector<rvec3_t> r{{1,0,0}, {3,0,0}};
    const std::vector<SymOp> ops{TurnZ(0), TurnZ(180, rvec3_t(4,0,0))};
    const auto found=StructureSymmetry::Detect({7,7}, r, ops, 1e-6);
    ASSERT_TRUE(found) << found.Error();
    EXPECT_TRUE ((*found)->Contains(ops[1]));
    EXPECT_FALSE((*found)->Contains(TurnZ(180))) << "a whole number of bohr is no lattice vector";
    EXPECT_EQ((*found)->WithoutTranslation()->NumOps(), 1u);
    EXPECT_THROW((void)(*found)->KeepingKMesh(ivec3_t(1,1,1), rvec3_t(0,0,0)), std::logic_error);
    EXPECT_THROW((void)(*found)->IrreducibleKPoints(ivec3_t(1,1,1), rvec3_t(0,0,0)), std::logic_error);
}
