// File: Symmetry/tests/StructureSymmetryUT.C  What the makers accept: found groups whole, in cells that hold several primitive ones too, and nothing that is no group.
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>
import qchem.Symmetry.StructureSymmetry;
import qchem.Symmetry.OperationsOf;
import qchem.Blaze;
import qchem.Vector3D;
import qchem.FPTrap;   // numbers that are none are the subject of two checks

using namespace qchem;
using Symmetry::StructureSymmetry;
using Symmetry::SymOp;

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
    const std::vector<SymOp> ops=OperationsOf(*StructureSymmetry::Detect(A, Z, f, 1e-6));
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
    EXPECT_EQ(all->MakeSpinPairGroup()->size(), 8u);
    EXPECT_EQ(keepSpin->MakeStarGroup()->size(), 4u);
}

//! The same atom under other operations lends its rotations.
TEST(StructureSymmetry, TheOperationsWithTheRotationsOfAnotherGroup)
{
    const Altermagnet m;
    const auto all=m.Whole();
    auto of=[&](const std::vector<SymOp>& ops) {return StructureSymmetry::Detect(m.A, {14}, {rvec3_t(0,0,0)}, ops, 1e-6).TakeValue();};
    const auto halfTurns=of({TurnZ(180), TurnZ(0)}), quarterTurns=of({TurnZ(0), TurnZ(90), TurnZ(180), TurnZ(270)});
    const auto stated=all->WithRotationsOf(*halfTurns);
    ASSERT_TRUE(stated) << stated.Error();
    EXPECT_EQ(Which(**stated, m.ops), (Numbers{0,2,4,6})) << "with every translation, in this group's order and not in the other's";

    const auto flips=all->WithRotationsOf(*quarterTurns);
    ASSERT_FALSE(flips) << "the quarter turns flip the spin";
    EXPECT_NE(flips.Error().find("operation #2 is not a spin-preserving operation"), std::string::npos) << flips.Error();
    const auto mirror=all->SpinPreserving()->WithRotationsOf(*of({TurnZ(0), {rmat3_t(1,0,0, 0,-1,0, 0,0,1), rvec3_t(0,0,0)}}));
    ASSERT_FALSE(mirror);
    EXPECT_NE(mirror.Error().find("operation #2 is not an operation of the structure's group"), std::string::npos) << mirror.Error();
}

namespace
{
using Fault=Symmetry::NoSuchSubgroup::Fault;
//! One atom at the origin has every rotation and reflection of its lattice; along the vectors \a A, in columns.
Symmetry::StructureSymmetryPtr Bravais(const rmat3_t& A) {return StructureSymmetry::Detect(A, {14}, {rvec3_t(0,0,0)}, 1e-6);}
const rmat3_t kCube(8,0,0, 0,8,0, 0,0,8);
void ExpectNone(const Symmetry::StructureSymmetryPtr& s, std::string_view name, const std::optional<rvec3_t>& z, const std::optional<rvec3_t>& x, Fault fault, const std::string& reason)
{
    const auto found=s->Named(name, z, x);
    ASSERT_FALSE(found) << name;
    EXPECT_TRUE(found.Error().fault==fault) << found.Error().reason;
    EXPECT_EQ(found.Error().reason, reason);
}
}

//! The Cartesian operations of the name on the axes, no more and no fewer, whatever the lattice vectors.
TEST(StructureSymmetry, ASubgroupByNameOnItsAxes)
{
    const rmat3_t fcc(0,4,4, 4,0,4, 4,4,0);
    for (const rmat3_t& A : {kCube, fcc})
    {
        const auto cube=Bravais(A);
        for (const auto& [name, order] : std::vector<std::pair<std::string,size_t>>{{"C1",1},{"Cs",2},{"Ci",2},{"C2",2},{"C2v",4},{"C2h",4},{"D2",4},{"D2h",8}})
        {
            const auto found=cube->Named(name, rvec3_t(0,0,3), rvec3_t(1,1,0));   // of any length
            ASSERT_TRUE(found) << name << ": " << found.Error().reason;
            EXPECT_EQ(found->name, name);
            EXPECT_EQ(found->symmetry->NumOps(), order) << name;
        }
        // C2v along x with its second axis along z has the mirrors across y and z, and the half turn about x.
        const auto c2v=cube->Named("C2v", rvec3_t(1,0,0), rvec3_t(0,0,1));
        ASSERT_TRUE(c2v) << c2v.Error().reason;
        for (const rmat3_t& R : {rmat3_t(1,0,0, 0,1,0, 0,0,1), rmat3_t(1,0,0, 0,-1,0, 0,0,-1), rmat3_t(1,0,0, 0,-1,0, 0,0,1), rmat3_t(1,0,0, 0,1,0, 0,0,-1)})
            EXPECT_TRUE(c2v->symmetry->Contains({Invert(A)*R*A, rvec3_t(0,0,0)}));
    }
}

//! An axis that is not stated: z is the third Cartesian one, and x the first across it that suits the lattice.
TEST(StructureSymmetry, TheAxesOfASubgroupThatAreNotStated)
{
    auto axes=[](const rmat3_t& A, const char* name, const std::optional<rvec3_t>& z)
    {
        const auto found=Bravais(A)->Named(name, z);
        EXPECT_TRUE(found);
        return found ? std::pair(found->z, found->x) : std::pair(rvec3_t(0,0,0), rvec3_t(0,0,0));
    };
    using Axes=std::pair<rvec3_t,rvec3_t>;
    EXPECT_EQ(axes(kCube, "D2h", {}),               Axes({0,0,1}, {1,0,0}));
    EXPECT_EQ(axes(kCube, "D2h", rvec3_t(1,0,0)),   Axes({1,0,0}, {0,1,0}));
    EXPECT_EQ(axes(kCube, "D2h", rvec3_t(1,1,0)),   Axes({1,1,0}, {0,0,1})) << "the axes before the diagonals";
    // The two diagonals of this cell's base are its two-fold axes, and x and y are not.
    const rmat3_t rhombic(3,3,0, 5,-5,0, 0,0,9), turned(8,2,0, 2,8,0, 0,0,9);
    EXPECT_EQ(axes(rhombic, "D2h", {}),             Axes({0,0,1}, {1,0,0}));
    EXPECT_EQ(axes(turned,  "D2h", {}),             Axes({0,0,1}, {1,-1,0}));
    EXPECT_EQ(axes(kCube,  "C2v", rvec3_t(0,1,-1)), Axes({0,1,-1}, {1,0,0}));
}

TEST(StructureSymmetry, WhyThereIsNoSuchSubgroup)
{
    const auto cube=Bravais(kCube);
    const rvec3_t none(0,0,0), x(1,0,0), z(0,0,1);
    ExpectNone(cube, "D2h", none, {},                Fault::Axes, "its axis z is the zero vector");
    ExpectNone(cube, "D2h", z, none,                 Fault::Axes, "its axis x is the zero vector");
    ExpectNone(cube, "D2h", z, rvec3_t(1,0,0.01),    Fault::Axes, "its z and x are not perpendicular");
    EXPECT_TRUE(cube->Named("D2h", z, rvec3_t(1,0,0.0005))) << "nearly is enough: the frame is made exact";
    ExpectNone(cube, "C2",  rvec3_t(1,2,0), {},      Fault::Lattice, "its operation C2z does not map the lattice onto itself");
    ExpectNone(cube, "D2h", z, rvec3_t(1,2,0),       Fault::Lattice, "its operation C2y does not map the lattice onto itself");
    EXPECT_THROW((void)cube->Named("D4h"), std::invalid_argument);
    EXPECT_THROW((void)StructureSymmetry::Detect({8,1,1}, {{0,0,0.2},{0,1.4,-0.9},{0,-1.4,-0.9}}, 1e-4)->Named("C2v"), std::logic_error) << "a molecule";

    // The atoms have less symmetry than their lattice: a second species above the first takes the inversion away, and not the mirrors along z.
    const auto polar=StructureSymmetry::Detect(kCube, {22,8}, {rvec3_t(0,0,0), rvec3_t(0,0,0.3)}, 1e-6);
    EXPECT_TRUE(polar->Named("C2v"));
    ExpectNone(polar, "Ci", {}, {}, Fault::Atoms, "its operation #2 is not an operation of the structure's group (with any translation)");
    // With opposite moments on two atoms, the inversion that swaps them flips the spin.
    const std::vector<rvec3_t> pair{rvec3_t(0,0,0), rvec3_t(0.5,0.25,0)};
    EXPECT_TRUE(StructureSymmetry::Detect(kCube, {25,25}, pair, 1e-6)->Named("Ci"));
    const auto opposite=StructureSymmetry::Detect(kCube, {25,25}, pair, 1e-6, {1,-1});
    EXPECT_TRUE(opposite->Named("Cs"));
    ExpectNone(opposite, "Ci", {}, {}, Fault::Atoms, "its operation #2 is not a spin-preserving operation of the structure's magnetic group (with any translation)");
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

//! Every number of every operation counts, and their order: a table made for one group is then right for the other.
TEST(StructureSymmetry, TheSameOperations)
{
    const Altermagnet c;
    const auto whole=c.Whole();
    EXPECT_TRUE(whole->SameOperations(*whole));
    EXPECT_TRUE(whole->SameOperations(*c.Whole())) << "made twice";
    const auto spin=whole->SpinPreserving();
    EXPECT_FALSE(whole->SameOperations(*spin));
    EXPECT_FALSE(spin->SameOperations(*whole));
    auto with=[&](auto change)
    {
        Altermagnet d;
        change(d.ops);
        return whole->SameOperations(*d.Whole());
    };
    EXPECT_FALSE(with([](auto& ops) {std::swap(ops[1], ops[3]);})) << "another order";
    EXPECT_FALSE(with([](auto& ops) {for (SymOp& op : ops) op.sigma=Symmetry::SpinAction::None;})) << "another action on the spin";
    EXPECT_FALSE(with([](auto& ops) {ops[4].tau.z+=1.0;})) << "another translation, although the crystal cannot tell them apart";
    EXPECT_FALSE(with([](auto& ops) {ops[1].W(0,0)+=1e-13;})) << "another matrix";
}

//! The group is handed to the structure after a move: it must still be one of that structure.
TEST(StructureSymmetry, TheSameGroupOnMovedAtoms)
{
    const Altermagnet c;
    const auto whole=c.Whole();
    const auto strained=whole->At(rmat3_t(6.3,0,0, 0,6.3,0, 0,0,8.0), c.Z, c.f, 1e-6);
    ASSERT_TRUE(strained) << strained.Error();
    EXPECT_TRUE((*strained)->SameOperations(*whole));
    EXPECT_EQ((*strained)->RepresentativeOf(3), whole->RepresentativeOf(3));
    auto moved=c.f; moved[0].z+=0.01;
    EXPECT_FALSE(whole->At(c.A, c.Z, moved, 1e-6)) << "one atom moved off its place";
    EXPECT_FALSE(whole->At(c.A, {25,25,25,26}, c.f, 1e-6)) << "another element";

    const std::vector<SymOp> ops{TurnZ(0), TurnZ(180, rvec3_t(4,0,0))};
    const auto pair=StructureSymmetry::Detect({7,7}, {{1,0,0}, {3,0,0}}, ops, 1e-6);
    ASSERT_TRUE(pair) << pair.Error();
    const auto longer=(*pair)->At(kE, {7,7}, {{0.5,0,0}, {3.5,0,0}}, 1e-6);
    ASSERT_TRUE(longer) << longer.Error();
    EXPECT_THROW((void)(*longer)->KeepingKMesh(ivec3_t(1,1,1), rvec3_t(0,0,0)), std::logic_error) << "still a molecule";
    EXPECT_FALSE((*pair)->At(kE, {7,7}, {{1.5,0,0}, {3.5,0,0}}, 1e-6)) << "the axis stays where it was";
}

TEST(StructureSymmetry, PointsWithAllTheirImages)
{
    const rmat3_t A(6,0,0, 0,6,0, 0,0,9);
    const auto turns=StructureSymmetry::Detect(A, {14}, {{0,0,0}}, {TurnZ(0), TurnZ(90), TurnZ(180), TurnZ(270)}, 1e-6);
    ASSERT_TRUE(turns) << turns.Error();
    // A point off the axis, one on it, and one that is an image of the first: the first and the last share four places.
    const auto all=(*turns)->WithAllImages({{0.3,0.1,0.25}, {0,0,0.4}, {-0.3,-0.1,0.25}}, {2.0, 1.0, 6.0}, 1e-6);
    ASSERT_EQ(all.points.size(), 5u);
    ASSERT_EQ(all.weights.size(), 5u);
    double sum=0;
    for (size_t i=0;i<5;i++)
    {
        const rvec3_t& p=all.points[i];
        EXPECT_NEAR(all.weights[i], std::fabs(p.z-0.4)<1e-12 ? 1.0 : 2.0, 1e-14) << i;
        EXPECT_TRUE(p.x>=0 && p.x<1 && p.y>=0 && p.y<1 && p.z>=0 && p.z<1) << i;
        sum+=all.weights[i];
    }
    EXPECT_NEAR(sum, 9.0, 1e-13);
    EXPECT_TRUE((*turns)->RelatedPoints(all.points, 1e-6));
    // Asked again, nothing changes.
    const auto again=(*turns)->WithAllImages(all.points, all.weights, 1e-6);
    ASSERT_EQ(again.points.size(), 5u);
    for (double w : again.weights) sum-=w;
    EXPECT_NEAR(sum, 0.0, 1e-13);
    // Two places on either side of the cell's face are one, and so are two on either side of a bucket's edge.
    EXPECT_EQ((*turns)->WithAllImages({{0,0,1e-9}, {0,0,1-1e-9}}, {1,1}, 1e-6).points.size(), 1u);
    EXPECT_EQ((*turns)->WithAllImages({{0,0,0.25}, {0,0,0.25-1e-9}}, {1,1}, 1e-6).points.size(), 1u);
    EXPECT_EQ((*turns)->WithAllImages({{0,0,0.25}, {0,0,0.25-1e-5}}, {1,1}, 1e-6).points.size(), 2u);

    EXPECT_THROW((void)(*turns)->WithAllImages({{0,0,0}}, {1,1}, 1e-6), std::invalid_argument);
    EXPECT_THROW((void)(*turns)->WithAllImages({{0,0,0}}, {1}, 0.0), std::invalid_argument);
    const FPTrapSuspended nanIsTheSubject("a tolerance that is not a number is refused");
    EXPECT_THROW((void)(*turns)->WithAllImages({{0,0,0}}, {1}, std::nan("")), std::invalid_argument);
}

//! A molecule has no lattice: a place outside the unit cube is itself, on either side of the origin.
TEST(StructureSymmetry, PointsAroundAMoleculeWithAllTheirImages)
{
    const auto pair=StructureSymmetry::Detect({7,7}, {{1,0,0}, {3,0,0}}, {TurnZ(0), TurnZ(180, rvec3_t(4,0,0))}, 1e-6);
    ASSERT_TRUE(pair) << pair.Error();
    const auto all=(*pair)->WithAllImages({{12.5,1,-3}, {12.5-1e-9,1,-3}, {2,0,7}, {1,0,0}, {2,0,0}}, {1,3,5,8,2}, 1e-6);
    ASSERT_EQ(all.points.size(), 6u) << "two and its image, two on the axis, one and its image";
    double sum=0;
    for (size_t i=0;i<6;i++)
    {
        const rvec3_t& p=all.points[i];
        const double want= std::fabs(p.z+3)<1e-6 ? 2 : std::fabs(p.z-7)<1e-6 ? 5 : std::fabs(p.x-2)<1e-6 ? 2 : 4;
        EXPECT_NEAR(all.weights[i], want, 1e-14) << i;
        if (std::fabs(p.z+3)<1e-6) EXPECT_NEAR(std::fabs(p.x-2), 10.5, 1e-6) << i;
        sum+=all.weights[i];
    }
    EXPECT_NEAR(sum, 19.0, 1e-13);
}

namespace
{
//! Three functions x, y, z on one place.  They know the operations \a known and no other, each number exactly.
struct Three : public Symmetry::DenseRepresentation<double>
{
    std::vector<SymOp> known;
    explicit Three(std::vector<SymOp> ops) : known(std::move(ops)) {}
protected:
    rmat_t MakeRepMatrix(const SymOp& g) const override
    {
        for (const SymOp& op : known)
            if (SameSpatial(op, g))
            {
                rmat_t M(3,3);
                for (int i=0;i<3;i++) for (int j=0;j<3;j++) M(i,j)=g.W(i,j);
                return M;
            }
        throw std::logic_error("another operation");
    }
};
rsmat_t Matrix(double xx, double yy, double zz, double xz)
{
    rsmat_t M(3);
    M(0,0)=xx; M(1,1)=yy; M(2,2)=zz; M(0,1)=0; M(1,2)=0; M(0,2)=xz;
    return M;
}
}

//! The functions of a molecule know its operations about the centre of the atoms; those of a crystal know them with the translation.
TEST(StructureSymmetry, WhichOperationChangesAMatrix)
{
    const auto pair=StructureSymmetry::Detect({7,7}, {{1,0,0}, {3,0,0}}, {TurnZ(0), TurnZ(180, rvec3_t(4,0,0))}, 1e-6);
    ASSERT_TRUE(pair) << pair.Error();
    const Three about({TurnZ(0), TurnZ(180)});
    EXPECT_EQ((*pair)->WhyChanged(about, Matrix(1,2,3,0), 1e-12), "");
    const std::string why=(*pair)->WhyChanged(about, Matrix(1,2,3,0.25), 1e-12);
    EXPECT_NE(why.find("operation 1: it changes an element by 0.5"), std::string::npos) << why;
    EXPECT_EQ((*pair)->WhyChanged(about, Matrix(1,2,3,0.25), 0.6), "") << "the tolerance";
    EXPECT_NE((*pair)->WhyChanged(Three({TurnZ(0)}), Matrix(1,2,3,0), 1e-12).find("operation 1: the functions do not know it"), std::string::npos);

    const rmat3_t A(6,0,0, 0,6,0, 0,0,9);
    const std::vector<SymOp> screw{TurnZ(0), TurnZ(180, rvec3_t(0,0,0.5))};
    const auto crystal=StructureSymmetry::Detect(A, {14,14}, {{0.2,0,0}, {0.8,0,0.5}}, screw, 1e-6);
    ASSERT_TRUE(crystal) << crystal.Error();
    EXPECT_EQ((*crystal)->WhyChanged(Three(screw), Matrix(1,2,3,0), 1e-12), "");
    EXPECT_NE((*crystal)->WhyChanged(about, Matrix(1,2,3,0), 1e-12), "");
    const FPTrapSuspended nanIsTheSubject("a matrix element that is not a number is a change");
    EXPECT_NE((*pair)->WhyChanged(about, Matrix(1,2,std::nan(""),0), 1e-12), "");
}

//---------------------------------------------------------------------------------------------------------------------------------------------
//  What Detect finds by itself.
//
namespace
{
constexpr double kPi=3.14159265358979323846;
struct Atoms {std::vector<int> Z; std::vector<rvec3_t> r;};
Atoms Ring(int Z, int n, double radius, double z, double phase=0)
{
    Atoms a;
    for (int k=0;k<n;k++) {a.Z.push_back(Z); a.r.push_back(rvec3_t(radius*std::cos(phase+2*kPi*k/n), radius*std::sin(phase+2*kPi*k/n), z));}
    return a;
}
Atoms operator+(Atoms a, const Atoms& b) {a.Z.insert(a.Z.end(), b.Z.begin(), b.Z.end()); a.r.insert(a.r.end(), b.r.begin(), b.r.end()); return a;}
Atoms Octahedron(int Z, double d) {return {{Z,Z,Z,Z,Z,Z}, {{d,0,0},{-d,0,0},{0,d,0},{0,-d,0},{0,0,d},{0,0,-d}}};}
Atoms Icosahedron()
{
    Atoms a; const double f=(1+std::sqrt(5.0))/2;
    for (double s : {1.0,-1.0}) for (double t : {f,-f}) for (const rvec3_t& r : {rvec3_t(0,s,t), rvec3_t(s,t,0), rvec3_t(t,0,s)}) {a.Z.push_back(5); a.r.push_back(1.7*r);}
    return a;
}
//! Turned and moved, so that nothing is along an axis or about the origin.
Atoms Somewhere(Atoms a)
{
    const double c=std::cos(0.7), s=std::sin(0.7), d=std::cos(1.9), e=std::sin(1.9);
    const rmat3_t R=rmat3_t(c,-s,0, s,c,0, 0,0,1)*rmat3_t(1,0,0, 0,d,-e, 0,e,d);
    for (rvec3_t& r : a.r) r=R*r+rvec3_t(3.1,-0.4,1.7);
    return a;
}
double Max(const rmat3_t& a, const rmat3_t& b) {double d=0; for (int i=0;i<3;i++) for (int j=0;j<3;j++) d=std::max(d,std::abs(a(i,j)-b(i,j))); return d;}
double Max(const rvec3_t& v) {return std::max({std::abs(v.x), std::abs(v.y), std::abs(v.z)});}
//! Is every product of two operations one of them, exactly, and does each take every atom to within \a tol of one of its species?
void ExpectAGroupOfSymmetries(const StructureSymmetry& s, const Atoms& a, double tol, const std::string& name)
{
    const auto& ops=OperationsOf(s);
    double worst=0;
    for (const SymOp& g : ops) for (const SymOp& h : ops)
    {
        const SymOp gh=Symmetry::Compose(g,h);
        double nearest=1e9;
        for (const SymOp& k : ops) nearest=std::min(nearest, std::max(Max(k.W,gh.W), Max(k.tau-gh.tau)));
        worst=std::max(worst, nearest);
    }
    EXPECT_LT(worst, 1e-12) << name;
    for (const SymOp& g : ops) for (size_t i=0;i<a.r.size();i++)
    {
        double nearest=1e9;
        for (size_t j=0;j<a.r.size();j++) if (a.Z[j]==a.Z[i]) nearest=std::min(nearest, Max(g.W*a.r[i]+g.tau-a.r[j]));
        EXPECT_LT(nearest, tol) << name;
    }
}
}

//! A finite molecule has as many operations as the group of its name, every product is among them, and each takes atoms to atoms.
TEST(StructureSymmetry, AMoleculesOperationsAreTheWholeGroup)
{
    struct Case {const char* name; const char* group; size_t order; Atoms atoms;};
    const std::vector<Case> cases={
        {"water",     "C2v", 4,   {{8,1,1}, {{0,0,0.22},{0,1.43,-0.89},{0,-1.43,-0.89}}}},
        {"ammonia",   "C3v", 6,   Atoms{{7},{{0,0,0.2}}}+Ring(1,3,1.8,-0.5)},
        {"methane",   "Td",  24,  {{6,1,1,1,1}, {{0,0,0},{1.2,1.2,1.2},{1.2,-1.2,-1.2},{-1.2,1.2,-1.2},{-1.2,-1.2,1.2}}}},
        {"SF6",       "Oh",  48,  Atoms{{16},{{0,0,0}}}+Octahedron(9,2.95)},
        {"benzene",   "D6h", 24,  Ring(6,6,2.63,0)+Ring(1,6,4.69,0)},
        {"ethane",    "D3d", 12,  Atoms{{6,6},{{0,0,1.45},{0,0,-1.45}}}+Ring(1,3,1.93,2.2)+Ring(1,3,1.93,-2.2,kPi)},
        {"icosahedron","Ih", 120, Icosahedron()},
        {"general",   "C1",  1,   {{1,6,7,8}, {{0,0,0},{1,0,0},{0,2,0},{0.3,0.4,1.1}}}}};
    for (const Case& c : cases)
    {
        const Atoms a=Somewhere(c.atoms);
        const auto s=StructureSymmetry::Detect(a.Z, a.r, 1e-4);
        EXPECT_EQ(s->PointGroupName(), c.group) << c.name;
        EXPECT_EQ(s->NumOps(), c.order) << c.name;
        ExpectAGroupOfSymmetries(*s, a, 1e-9, c.name);
        const auto g=s->MakeGroup({1e-6,1e-6});
        EXPECT_FALSE(g->HasLattice()) << c.name;
        EXPECT_NE(g->Describe().find(c.group), std::string::npos) << g->Describe();
        EXPECT_THROW(s->WithAxisOrder(3), std::logic_error) << c.name;
    }
}

//! A linear molecule stands for its infinite group: every finite one it can be asked for lies in that, and it holds turns by any angle.
TEST(StructureSymmetry, ALinearMoleculesGroupHoldsEveryTurn)
{
    const rvec3_t n=rvec3_t(1,2,2)/3.0;
    auto onLine=[&](std::vector<int> Z, const std::vector<double>& t)
        {Atoms a{std::move(Z),{}}; for (double x : t) a.r.push_back(rvec3_t(0.4,-1,2)+x*n); return a;};
    struct Case {const char* name; const char* group; const char* finite; size_t perTurn; Atoms atoms;};
    for (const Case& c : {Case{"CO","C∞v","C2v",2,onLine({6,8},{0,2.13})}, Case{"CO2","D∞h","D2h",4,onLine({6,8,8},{0,2.2,-2.2})}})
    {
        const auto s=StructureSymmetry::Detect(c.atoms.Z, c.atoms.r, 1e-4);
        EXPECT_EQ(s->PointGroupName(), c.group);
        EXPECT_EQ(s->NumOps(), 2*c.perTurn);
        const auto whole=s->MakeGroup({1e-8,1e-8});
        EXPECT_NE(whole->Describe().find(c.group), std::string::npos) << whole->Describe();
        for (int order : {1,2,3,5,8,24})
        {
            const auto turned=s->WithAxisOrder(order);
            EXPECT_EQ(turned->NumOps(), order*c.perTurn) << c.name << " " << order;
            ExpectAGroupOfSymmetries(*turned, c.atoms, 1e-12, c.name);
            EXPECT_TRUE(whole->Contains(*turned->MakeGroup({1e-8,1e-8}))) << c.name << " " << order;
            EXPECT_THROW(turned->WithAxisOrder(3), std::logic_error) << "a part of the group has no turns by any angle";
        }
    }
    const Atoms co2=onLine({6,8,8},{0,2.2,-2.2});
    EXPECT_THROW(StructureSymmetry::Detect(co2.Z, co2.r, 1e-4)->WithAxisOrder(0), std::invalid_argument);
}

//! One atom has the finite D2h, for its whole group is the business of the atom itself.
TEST(StructureSymmetry, ASingleAtomAndNoAtom)
{
    const auto s=StructureSymmetry::Detect({6}, {rvec3_t(1,2,3)}, 1e-6);
    EXPECT_EQ(s->PointGroupName(), "D2h");
    EXPECT_EQ(s->NumOps(), 8u);
    EXPECT_THROW(s->WithAxisOrder(3), std::logic_error);
    EXPECT_THROW(StructureSymmetry::Detect(std::vector<int>{}, std::vector<rvec3_t>{}, 1e-6), std::invalid_argument);
    EXPECT_THROW(StructureSymmetry::Detect({6}, {rvec3_t(0,0,0)}, 0.0), std::invalid_argument);
    EXPECT_THROW(StructureSymmetry::Detect({6,6}, {rvec3_t(0,0,0)}, 1e-6), std::invalid_argument);
}

//! Atoms a little off their symmetric places: whatever is found is a group and holds within twice the tolerance, for shifts on both sides of it.
TEST(StructureSymmetry, ANearlySymmetricMoleculeHasAGroupToo)
{
    const Atoms sf6=Somewhere(Atoms{{16},{{0,0,0}}}+Octahedron(9,2.95));
    const double tol=1e-3;
    std::vector<size_t> orders;
    for (int step=0; step<40; step++)
    {
        Atoms a=sf6;
        for (size_t i=0;i<a.r.size();i++) a.r[i]=a.r[i]+(0.0001*step)*rvec3_t(std::sin(1.0+7*i), std::cos(2.0+5*i), std::sin(3.0+11*i));
        const auto s=StructureSymmetry::Detect(a.Z, a.r, tol);
        ExpectAGroupOfSymmetries(*s, a, 2*tol, "step "+std::to_string(step));
        orders.push_back(s->NumOps());
    }
    EXPECT_EQ(orders.front(), 48u);
    EXPECT_EQ(orders[1], 48u) << "a tenth of the tolerance is no distortion";
    EXPECT_EQ(orders.back(), 1u);

    Atoms one=sf6;   // one fluorine off its place by most of the tolerance: every operation still takes each atom to within it
    one.r[1]=one.r[1]+(0.7*tol/norm(one.r[1]-one.r[0]))*(one.r[1]-one.r[0]);
    EXPECT_EQ(StructureSymmetry::Detect(one.Z, one.r, tol)->NumOps(), 48u);
}

//! The moments of a crystal: kept, reversed with a flip, or no symmetry.
TEST(StructureSymmetry, TheMomentsDecideTheActionOnTheSpin)
{
    const rmat3_t A(5,0,0, 0,5,0, 0,0,5);
    const std::vector<int> Z{26,26}; const std::vector<rvec3_t> f{{0,0,0},{0.5,0.5,0.5}};
    auto flips=[&](const std::vector<int>& m)
    {
        const auto s=StructureSymmetry::Detect(A, Z, f, 1e-6, m);
        size_t n=0; for (const SymOp& g : OperationsOf(*s)) n+=g.sigma==Symmetry::SpinAction::Flip;
        return std::pair(s->NumOps(), n);
    };
    EXPECT_EQ(flips({}),      std::pair(size_t(96), size_t(0)));
    EXPECT_EQ(flips({0,0}),   std::pair(size_t(96), size_t(0)));
    EXPECT_EQ(flips({1,1}),   std::pair(size_t(96), size_t(0)));
    EXPECT_EQ(flips({1,-1}),  std::pair(size_t(96), size_t(48)));
    EXPECT_EQ(flips({1,0}),   std::pair(size_t(48), size_t(0)));
    EXPECT_THROW(flips({1}), std::invalid_argument);
    EXPECT_EQ(StructureSymmetry::Detect(A, Z, f, 1e-6)->PointGroupName(), "Oh");
    // Four layers with moments up, up, down, down: of the four translations that each of the 16 rotations has without moments, one keeps them, one reverses them, and two do neither.
    const auto layers=StructureSymmetry::Detect(rmat3_t(5,0,0, 0,5,0, 0,0,10), {26,26,26,26}, {{0,0,0},{0.5,0.5,0.25},{0,0,0.5},{0.5,0.5,0.75}}, 1e-6, {1,1,-1,-1});
    EXPECT_EQ(layers->NumOps(), 32u);
    EXPECT_TRUE(layers->MakeGroup({1e-6,1e-6})->HasLattice());
}
