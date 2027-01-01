// File: Symmetry/tests/SymmetryRelatedOrbitalsUT.C  Which block of orbitals an operation takes a block to, its matrix, its name, and the group of chosen operations.
#include <gtest/gtest.h>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
import qchem.Symmetry.StructureSymmetry;
import qchem.Symmetry.Factory;
import qchem.FaceMissing;
import qchem.Blaze;

using namespace qchem;
using namespace qchem::Symmetry;

namespace
{
//! Returns its own number, and the operation it was asked with: refuses a translation.
struct Marked : OrbitalImageSource
{
    explicit Marked(double mark) : mark(mark) {}
    mat_t<dcmplx> OrbitalImage(const SymOp& g) const override
    {
        if (g.tau.z!=0.0) throw std::runtime_error("not mine");
        return mat_t<dcmplx>(1, 1, dcmplx(mark, g.W(0,1)));
    }
    double mark;
};
const rmat3_t kE(1,0,0, 0,1,0, 0,0,1), kQuarter(0,-1,0, 1,0,0, 0,0,1), kHalf(-1,0,0, 0,-1,0, 0,0,1), kThreeQuarters(0,1,0, -1,0,0, 0,0,1), kHexTurn(0,-1,0, 1,-1,0, 0,0,1);
const rmat3_t kCube(6,0,0, 0,6,0, 0,0,6);

StructureSymmetryPtr OfOps(const std::vector<SymOp>& ops, const rmat3_t& A=kCube) {return StructureSymmetry::Detect(A, {1}, {{0,0,0}}, ops, 1e-6).TakeValue();}
Irrep At(const ivec3_t& N, const ivec3_t& k, Spin s=Spin::None) {return Irrep(s, BlochFactory(N, k));}
}

TEST(SymmetryRelatedOrbitals, AnOperationTakesKToItsImageModuloAReciprocalVector)
{
    const Marked f0(0), f1(1), f2(2), f3(3);
    const ivec3_t N(4,4,1);
    const auto turns=OfOps({{kE,{}}, {kQuarter,{}}, {kHalf,{}}, {kThreeQuarters,{}}});
    const auto r=turns->RelatedOrbitals({{At(N,{1,0,0}),&f0}, {At(N,{0,1,0}),&f1}, {At(N,{3,0,0}),&f2}, {At(N,{0,3,0}),&f3}, {At(N,{2,0,0}),&f0}});
    EXPECT_EQ(r->NumOps(), 4u);
    EXPECT_EQ(r->NumBlocks(), 5u);
    for (size_t g=0;g<4;g++) for (size_t b=0;b<4;b++) EXPECT_EQ(r->ImageOf(g, b), (b+g)%4) << "a turn by g quarters";   // (-1/4,0,0) is stored as (3/4,0,0)
    EXPECT_EQ(r->ImageOf(2, 4), 4u) << "1/2 and -1/2 are one k point";
    EXPECT_EQ(r->ImageOf(1, 4), std::nullopt) << "(0,1/2,0) is not in the set";
    EXPECT_THROW((void)r->ImageOf(4, 0), std::out_of_range);
    EXPECT_THROW((void)r->ImageOf(0, 5), std::out_of_range);

    // k' = W^-T k, which for a turn of a hexagonal lattice is not W k.
    const rmat3_t hexagonal(6,-3,0, 0,5.196152422706632,0, 0,0,9);
    const ivec3_t M(6,6,1);
    const auto three=OfOps({{kE,{}}, {kHexTurn,{}}, {kHexTurn*kHexTurn,{}}}, hexagonal);
    const auto h=three->RelatedOrbitals({{At(M,{1,0,0}),&f0}, {At(M,{0,1,0}),&f1}, {At(M,{1,1,0}),&f2}, {At(M,{5,1,0}),&f3}});
    EXPECT_EQ(h->ImageOf(1, 0), 3u);   // W^-T (1,0) = (-1,1)
}

TEST(SymmetryRelatedOrbitals, AFlipAlsoExchangesTheSpins)
{
    const Marked f(0);
    const ivec3_t N(4,1,1);
    const auto magnetic=OfOps({{kE,{}}, {kHalf,{},SpinAction::Flip}});
    const auto r=magnetic->RelatedOrbitals({{At(N,{1,0,0},Spin::Up),&f}, {At(N,{3,0,0},Spin::Up),&f}, {At(N,{1,0,0},Spin::Down),&f}, {At(N,{3,0,0},Spin::Down),&f}});
    EXPECT_EQ(r->ImageOf(0, 0), 0u);
    EXPECT_EQ(r->ImageOf(1, 0), 3u);
    EXPECT_EQ(r->ImageOf(1, 3), 0u);
    const auto none=magnetic->RelatedOrbitals({{At(N,{1,0,0}),&f}, {At(N,{3,0,0}),&f}});
    EXPECT_EQ(none->ImageOf(1, 0), 1u) << "without spin a flip has nothing to exchange";
}

TEST(SymmetryRelatedOrbitals, TheFunctionsGiveTheMatrixOrTheReasonWhyNot)
{
    const Marked f1(1), f2(2);
    const ivec3_t N(4,4,1);
    const auto r=OfOps({{kE,{}}, {kQuarter,{}}, {kHalf,{}}, {kThreeQuarters,{}}})->RelatedOrbitals({{At(N,{1,0,0}),&f1}, {At(N,{0,1,0}),&f2}});
    EXPECT_EQ((*r->Matrix(1, 0))(0,0), dcmplx(1,-1)) << "block 0, a quarter turn";
    EXPECT_EQ((*r->Matrix(3, 1))(0,0), dcmplx(2, 1)) << "block 1, three quarters";
    EXPECT_EQ(r->Describe(1), "W=[0 -1 0,1 0 0,0 0 1]  tau=(0,0,0)");
    const auto shifted=StructureSymmetry::Detect(kCube, {1,1}, {{0,0,0},{0,0,0.5}}, std::vector<SymOp>{{kE,{}}, {kHalf,{0,0,0.5},SpinAction::Flip}}, 1e-6).TakeValue();
    const auto s=shifted->RelatedOrbitals({{At(N,{1,0,0}),&f1}});
    ASSERT_FALSE(s->Matrix(1, 0));
    EXPECT_EQ(s->Matrix(1, 0).Error(), "not mine");
    EXPECT_EQ(s->Describe(0), "W=[1 0 0,0 1 0,0 0 1]  tau=(0,0,0)");
    EXPECT_EQ(s->Describe(1), "W=[-1 0 0,0 -1 0,0 0 1]  tau=(0,0,0.5) sigma");
}

TEST(SymmetryRelatedOrbitals, WhatIsNoCrystalBlockIsRefused)
{
    const Marked f(0);
    const auto one=OfOps({{kE,{}}});
    EXPECT_THROW((void)one->RelatedOrbitals({{Irrep(Spin::None, YFactory(1)), &f}}), FaceMissing);
    EXPECT_THROW((void)one->RelatedOrbitals({{At({2,1,1},{0,0,0}), nullptr}}), std::invalid_argument);
    const auto molecule=StructureSymmetry::Detect({8,1}, {{0,0,0},{0,0,1.8}}, 1e-4);
    EXPECT_THROW((void)molecule->RelatedOrbitals({{At({2,1,1},{0,0,0}), &f}}), std::logic_error);
}

//! The operations that something was measured to keep, as a group of their own.
TEST(StructureSymmetry, ASubgroupOfChosenOperations)
{
    const auto turns=OfOps({{kE,{}}, {kQuarter,{}}, {kHalf,{}}, {kThreeQuarters,{}}});
    const auto half=turns->Subgroup({0,2});
    ASSERT_TRUE(half);
    EXPECT_EQ((*half)->NumOps(), 2u);
    EXPECT_EQ((*half)->PointGroupName(), "C2");
    EXPECT_TRUE((*half)->SameOperations(*OfOps({{kE,{}}, {kHalf,{}}})));
    EXPECT_FALSE((*half)->SameOperations(**turns->Subgroup({2,0}))) << "the order is the caller's";
    EXPECT_FALSE(turns->Subgroup({0,1}))   << "half a turn is missing";
    EXPECT_FALSE(turns->Subgroup({2}))     << "without the identity";
    EXPECT_THROW((void)turns->Subgroup(std::vector<size_t>{}), std::invalid_argument);
    EXPECT_THROW((void)turns->Subgroup({0,4}),   std::invalid_argument);
    EXPECT_THROW((void)turns->Subgroup({0,2,2}), std::invalid_argument);
}
