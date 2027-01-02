// File: Symmetry/tests/SymmetryRelatedPointsUT.C  The points of a mesh sorted into sets, and the means over them against the sum over every operation of the group.
//
// The class keeps one operation for each point, so the operations that leave a point in place must be supplied apart.  They matter only at special points (on an axis, a mirror, a
// centre), and only for a vector: every set of points here has such points of each kind.
#include <gtest/gtest.h>
#include <cmath>
#include <string>
#include <vector>
import qchem.Symmetry.StructureSymmetry;
import qchem.Blaze;
import qchem.Vector3D;

using namespace qchem;
using Symmetry::PointsMissed;
using Symmetry::SpinAction;
using Symmetry::StructureSymmetry;
using Symmetry::StructureSymmetryPtr;
using Symmetry::SymmetryRelatedPoints;
using Symmetry::SymOp;

namespace
{
constexpr double kTol=1e-8, kPi=3.14159265358979323846;
const rmat3_t kE;

double Whole(double x) {return std::round(x);}
rvec3_t Near0(const rvec3_t& d, bool periodic) {return periodic ? rvec3_t(d.x-Whole(d.x), d.y-Whole(d.y), d.z-Whole(d.z)) : d;}
double  Off(const rmat3_t& a, const rmat3_t& b) {double s=0; for (int i=0;i<3;i++) for (int j=0;j<3;j++) s=std::max(s, std::fabs(a(i,j)-b(i,j))); return s;}

//! Every product of the generators.
std::vector<SymOp> Group(const std::vector<SymOp>& generators, bool periodic)
{
    std::vector<SymOp> all{{kE, rvec3_t(0,0,0)}};
    for (size_t i=0; i<all.size(); i++)
        for (const SymOp& g : generators)
        {
            const SymOp h{g.W*all[i].W, g.W*all[i].tau+g.tau, g.sigma==all[i].sigma ? SpinAction::None : SpinAction::Flip};
            bool have=false;
            for (const SymOp& a : all) have = have || (Off(a.W, h.W)<1e-9 && norm(Near0(a.tau-h.tau, periodic))<1e-9);
            if (!have) all.push_back(h);
        }
    return all;
}
//! Every image of the seeds, once.
std::vector<rvec3_t> Images(const std::vector<rvec3_t>& seeds, const std::vector<SymOp>& ops, bool periodic)
{
    std::vector<rvec3_t> all;
    for (const rvec3_t& s : seeds)
        for (const SymOp& op : ops)
        {
            const rvec3_t p=op.W*s+op.tau;
            bool have=false;
            for (const rvec3_t& a : all) have = have || norm(Near0(a-p, periodic))<1e-9;
            if (!have) all.push_back(p);
        }
    return all;
}

struct Case
{
    std::string          name;
    bool                 periodic;
    rmat3_t              A;        //!< the identity for a molecule
    std::vector<SymOp>   ops;
    std::vector<rvec3_t> atoms;    //!< one species
    std::vector<rvec3_t> seeds;    //!< one point of each set
    std::vector<rvec3_t> points;
    StructureSymmetryPtr symmetry;
};
Case Make(std::string name, bool periodic, const rmat3_t& A, const std::vector<SymOp>& generators, const std::vector<rvec3_t>& atoms, const std::vector<rvec3_t>& seeds)
{
    Case c{std::move(name), periodic, A, Group(generators, periodic), {}, seeds, {}, {}};
    c.atoms =Images(atoms, c.ops, periodic);
    c.points=Images(seeds, c.ops, periodic);
    const std::vector<int> Z(c.atoms.size(), 1);
    c.symmetry=(periodic ? StructureSymmetry::Detect(A, Z, c.atoms, c.ops, 1e-6) : StructureSymmetry::Detect(Z, c.atoms, c.ops, 1e-6)).TakeValue();
    return c;
}
SymOp Flipped(SymOp op) {op.sigma=SpinAction::Flip; return op;}

const double kH=std::sqrt(3.0)/2;
const SymOp kTurn3z {{-0.5,-kH,0, kH,-0.5,0, 0,0,1}, {}};        // C3 about z
const SymOp kMirrorY{{1,0,0, 0,-1,0, 0,0,1}, {}};
const SymOp kTurn3d {{0,0,1, 1,0,0, 0,1,0}, {}};                 // C3 about the diagonal
const SymOp kTurn4z {{0,-1,0, 1,0,0, 0,0,1}, {}};
const SymOp kS4z    {{0,1,0, -1,0,0, 0,0,-1}, {}};               // the quarter turn with a reflection
const SymOp kInvert {{-1,0,0, 0,-1,0, 0,0,-1}, {}};
const rmat3_t kHexagonal{6,-3,0, 0,6*kH,0, 0,0,10};
const SymOp kScrew6 {{1,-1,0, 1,0,0, 0,0,1}, {0,0,0.5}};         // along the lattice vectors: a sixth of a turn and half the cell up
const SymOp kMirrorH{{0,-1,0, -1,0,0, 0,0,1}, {}};

//! Each group with a point of every kind it has: general, on a mirror, on the axes, at the centre.  With and without operations that flip the spin.
std::vector<Case> Cases()
{
    const std::vector<rvec3_t> pyramid{{1.8,0,-0.4}, {0,0,0.3}};
    const std::vector<rvec3_t> onC3v  {{0.7,0.2,0.4}, {0.9,0,-0.6}, {0,0,1.1}};
    const std::vector<rvec3_t> onTd   {{0.13,0.27,0.41}, {0.2,0.2,0.35}, {0.15,0.15,0.15}, {0,0,0.3}, {0,0,0}};
    const std::vector<rvec3_t> onHex  {{0.13,0.27,0.41}, {0.2,-0.2,0.1}, {1.0/3,2.0/3,0.1}, {0,0,0.2}, {0.5,0,0.3}};
    const rmat3_t I;
    // Off the origin the operations have translations: this C3v acts about (1,2,3).
    const rvec3_t c(1,2,3);
    auto about=[&](const SymOp& op) {return SymOp{op.W, c-op.W*c, op.sigma};};
    auto moved=[&](std::vector<rvec3_t> r) {for (rvec3_t& p : r) p+=c; return r;};
    return {Make("C3v",             false, I, {kTurn3z, kMirrorY},                   pyramid, onC3v),
            Make("C3v off origin",  false, I, {about(kTurn3z), about(kMirrorY)},     moved(pyramid), moved(onC3v)),
            Make("C3v off origin, mirrors flip", false, I, {about(kTurn3z), about(Flipped(kMirrorY))}, moved(pyramid), moved(onC3v)),
            Make("C3v, mirrors flip", false, I, {kTurn3z, Flipped(kMirrorY)},        pyramid, onC3v),
            Make("Td",              false, I, {kTurn3d, kS4z},                       {{1.2,1.2,1.2}}, onTd),
            Make("Td, S4 flips",    false, I, {kTurn3d, Flipped(kS4z)},              {{1.2,1.2,1.2}}, onTd),
            Make("Oh",              false, I, {kTurn3d, kTurn4z, kInvert},           {{2.9,0,0}}, onTd),
            Make("Oh, inversion flips", false, I, {kTurn3d, kTurn4z, Flipped(kInvert)}, {{2.9,0,0}}, onTd),
            Make("P6_3mc",          true, kHexagonal, {kScrew6, kMirrorH},           {{1.0/3,2.0/3,0.25}}, onHex),
            Make("P6_3mc, screw flips", true, kHexagonal, {Flipped(kScrew6), kMirrorH}, {{1.0/3,2.0/3,0.25}}, onHex),
            Make("P6_3mc, mirrors flip", true, kHexagonal, {kScrew6, Flipped(kMirrorH)}, {{1.0/3,2.0/3,0.25}}, onHex)};   // the one whose flips leave points in place
}

//! A smooth field without any symmetry, on the coordinates that the case uses; periodic because the wave vectors are whole.
struct Field
{
    int seed;
    static constexpr int K[5][3]={{1,0,0},{1,2,0},{0,1,3},{2,-1,1},{1,1,1}};
    rvec3_t k(int j) const {return rvec3_t(K[j][seed%3], K[j][(seed+1)%3], K[j][(seed+2)%3]);}
    double  a(int j) const {return 0.3+0.17*j+0.05*seed;}
    double  phase(int j, const rvec3_t& u) const {return 2*kPi*(k(j)*u)+0.4*j+0.9*seed+0.1;}
    double  operator()(const rvec3_t& u) const {double s=0; for (int j=0;j<5;j++) s+=a(j)*std::cos(phase(j,u)); return s;}
    //! Cartesian: the lattice vectors are the columns of A.
    rvec3_t Gradient(const rmat3_t& A, const rvec3_t& u) const
    {
        rvec3_t g(0,0,0);
        for (int j=0;j<5;j++) g+=(-a(j)*2*kPi*std::sin(phase(j,u)))*k(j);
        return Transpose(Invert(A))*g;
    }
};
double Sign(const SymOp& op, bool odd) {return odd && op.sigma==SpinAction::Flip ? -1.0 : 1.0;}
//! The means by their definition, over every operation.
double MeanOverGroup(const Case& c, const std::vector<SymOp>& ops, const Field& f, const rvec3_t& u, bool odd)
{
    double s=0; for (const SymOp& op : ops) s+=Sign(op, odd)*f(op.W*u+op.tau);
    return s/double(ops.size());
}
rvec3_t MeanGradientOverGroup(const Case& c, const std::vector<SymOp>& ops, const Field& f, const rvec3_t& u, bool odd)
{
    rvec3_t s(0,0,0);
    for (const SymOp& op : ops) s+=Sign(op, odd)*(Transpose(c.A*op.W*Invert(c.A))*f.Gradient(c.A, op.W*u+op.tau));
    return (1.0/double(ops.size()))*s;
}

//! Every mean of \a mesh, the points of \a c under \a ops, against its definition.
void ExpectTheMeansOverTheGroup(const Case& c, const std::vector<SymOp>& ops, const SymmetryRelatedPoints& mesh)
{
    const Field f{0}, g{1};
    const size_t n=c.points.size();
    ASSERT_EQ(mesh.NumPoints(), n);
    ASSERT_EQ(mesh.NumOps(), ops.size());
    rvec_t one(n), rho(n), m(n);
    rvec3vec_t up(n), down(n);
    for (size_t i=0;i<n;i++)
    {
        const rvec3_t u=c.points[i], dr=f.Gradient(c.A,u), dm=g.Gradient(c.A,u);
        one[i]=rho[i]=f(u); m[i]=g(u); up[i]=0.5*(dr+dm); down[i]=0.5*(dr-dm);
    }
    mesh.Average(one); mesh.AverageSpin(rho, m); mesh.AverageGradients(up, down);
    double worst=0, worstM=0, worstUp=0, worstDown=0;
    for (size_t i=0;i<n;i++)
    {
        const rvec3_t u=c.points[i];
        const double  r=MeanOverGroup(c, ops, f, u, false);
        const rvec3_t dr=MeanGradientOverGroup(c, ops, f, u, false), dm=MeanGradientOverGroup(c, ops, g, u, true);
        worst    =std::max({worst, std::fabs(one[i]-r), std::fabs(rho[i]-r)});
        worstM   =std::max(worstM,    std::fabs(m[i]-MeanOverGroup(c, ops, g, u, true)));
        worstUp  =std::max(worstUp,   norm(up  [i]-0.5*(dr+dm)));
        worstDown=std::max(worstDown, norm(down[i]-0.5*(dr-dm)));
    }
    EXPECT_LT(worst,     1e-13);
    EXPECT_LT(worstM,    1e-13);
    EXPECT_LT(worstUp,   1e-12);
    EXPECT_LT(worstDown, 1e-12);
}
}

TEST(SymmetryRelatedPoints, TheMeansAreTheSumsOverTheWholeGroup)
{
    for (const Case& c : Cases())
    {
        SCOPED_TRACE(c.name);
        const auto mesh=c.symmetry->RelatedPoints(c.points, kTol);
        ASSERT_TRUE(mesh) << mesh.Error().message;
        EXPECT_EQ((*mesh)->NumSets(), c.seeds.size());
        EXPECT_LT(c.points.size(), c.seeds.size()*c.ops.size()) << "some points are special, or the test says little";
        ExpectTheMeansOverTheGroup(c, c.ops, **mesh);
    }
}

//! What the class says of each point, against the operations themselves.
TEST(SymmetryRelatedPoints, EachPointIsTheImageOfItsRepresentative)
{
    for (const Case& c : Cases())
    {
        SCOPED_TRACE(c.name);
        const auto found=c.symmetry->RelatedPoints(c.points, kTol);
        ASSERT_TRUE(found);
        const SymmetryRelatedPoints& mesh=**found;
        std::vector<size_t> size(c.points.size(), 0);
        for (size_t i=0;i<c.points.size();i++)
        {
            const size_t r=mesh.RepresentativeOf(i);
            const SymOp& op=c.ops[mesh.OpFromRepresentative(i)];
            EXPECT_LE(r, i) << "the lowest number represents";
            EXPECT_EQ(mesh.RepresentativeOf(r), r);
            EXPECT_LT(norm(Near0(op.W*c.points[r]+op.tau-c.points[i], c.periodic)), 1e-9);
            size[r]++;
            bool fixed=false;
            for (const SymOp& o : c.ops) fixed = fixed || (o.sigma==SpinAction::Flip && norm(Near0(o.W*c.points[i]+o.tau-c.points[i], c.periodic))<1e-9);
            EXPECT_EQ(mesh.IsFixedByAFlip(i), fixed) << "point " << i;
        }
        ASSERT_EQ(mesh.Representatives().size(), mesh.NumSets());
        for (size_t s=0;s<mesh.NumSets();s++)
        {
            if (s>0) EXPECT_LT(mesh.Representatives()[s-1], mesh.Representatives()[s]);
            EXPECT_EQ(mesh.SizeOfSet(s), size[mesh.Representatives()[s]]);
        }
        bool flips=false; for (const SymOp& o : c.ops) flips = flips || o.sigma==SpinAction::Flip;
        EXPECT_EQ(mesh.FlipsSpin(), flips);
    }
}

//! One group, several of its subgroups, and one set of points, all alive at once: each object averages over its own group.
TEST(SymmetryRelatedPoints, SubgroupsOnTheSamePoints)
{
    const Case c=Make("Oh, S4 flips", false, rmat3_t(), {kTurn3d, Flipped(kTurn4z), kInvert}, {{2.9,0,0}},
                      {{0.13,0.27,0.41}, {0.2,0.2,0.35}, {0.15,0.15,0.15}, {0,0,0.3}, {0,0,0}});
    ASSERT_EQ(c.ops.size(), 48u);
    auto listed=[&](const std::vector<SymOp>& generators)
    {
        const auto some=Group(generators, false);
        std::vector<size_t> numbers;
        for (size_t k=0;k<c.ops.size();k++) if (std::ranges::any_of(some, [&](const SymOp& op) {return Symmetry::SameLinearPart(op.W, c.ops[k].W, 1e-9);})) numbers.push_back(k);
        return c.symmetry->Subgroup(numbers).TakeValue();
    };
    const SymOp half{{-1,0,0, 0,-1,0, 0,0,1}, {}};
    const std::vector<StructureSymmetryPtr> groups{c.symmetry, c.symmetry->SpinPreserving(), listed({kTurn3d}), listed({half, kInvert}), listed({})};
    const std::vector<size_t>               order{48, 24, 3, 4, 1};
    std::vector<std::shared_ptr<const SymmetryRelatedPoints>> meshes;
    for (const auto& g : groups) meshes.push_back(g->RelatedPoints(c.points, kTol).TakeValue());

    // The operations of each, in the order of the whole group.
    auto belongs=[&](const StructureSymmetryPtr& g) {std::vector<SymOp> some; for (const SymOp& op : c.ops) if (g->Contains(op)) some.push_back(op); return some;};
    for (size_t k=0;k<groups.size();k++)
    {
        SCOPED_TRACE(order[k]);
        const std::vector<SymOp> ops=belongs(groups[k]);
        ASSERT_EQ(ops.size(), order[k]);
        ExpectTheMeansOverTheGroup(c, ops, *meshes[k]);
        if (k>0) EXPECT_GT(meshes[k]->NumSets(), meshes[0]->NumSets());
    }
    EXPECT_EQ(meshes.back()->NumSets(), c.points.size()) << "the identity relates no two points";
}

TEST(SymmetryRelatedPoints, OneValuePerSet)
{
    const Case c=Make("C3v", false, rmat3_t(), {kTurn3z, kMirrorY}, {{1.8,0,-0.4}}, {{0.9,0,-0.6}, {0,0,1.1}});
    const auto mesh=c.symmetry->RelatedPoints(c.points, kTol).TakeValue();
    ASSERT_EQ(mesh->NumPoints(), 4u);
    const rvec_t sum=mesh->SumOverSets(rvec_t{1, 2, 4, 5});
    ASSERT_EQ(sum.size(), 2u);
    EXPECT_EQ(sum[0], 7); EXPECT_EQ(sum[1], 5);
    const rvec_t all=mesh->ToAllPoints(rvec_t{7, 5});
    ASSERT_EQ(all.size(), 4u);
    for (size_t i=0;i<3;i++) EXPECT_EQ(all[i], 7);
    EXPECT_EQ(all[3], 5);
}

//! A flip that leaves a point in place makes the magnetization zero there.  Its slope stays: under the inversion with a flip m is odd.
TEST(SymmetryRelatedPoints, TheSlopeOfTheMagnetizationSurvivesWhereItIsZero)
{
    const Case c=Make("inversion flips", false, rmat3_t(), {Flipped(kInvert)}, {{1,0,0}}, {{0,0,0}, {0.1,0.2,0.3}});
    const auto mesh=c.symmetry->RelatedPoints(c.points, kTol).TakeValue();
    rvec_t rho{1,1,1}, m{0.5,0.2,0.1};
    mesh->AverageSpin(rho, m);
    EXPECT_EQ(m[0], 0.0);
    EXPECT_NEAR(m[1], 0.05, 1e-15); EXPECT_NEAR(m[2], -0.05, 1e-15);
    const rvec3_t slope(0.3,-0.2,0.7);
    rvec3vec_t up(3, slope), down(3, -1.0*slope);
    mesh->AverageGradients(up, down);
    for (size_t i=0;i<3;i++) {EXPECT_LT(norm(up[i]-slope), 1e-15); EXPECT_LT(norm(down[i]+slope), 1e-15);}
}

TEST(SymmetryRelatedPoints, APointWithoutItsImageIsAFailure)
{
    for (const Case& c : Cases())
    {
        SCOPED_TRACE(c.name);
        std::vector<rvec3_t> fewer=c.points; fewer.erase(fewer.begin()+1);
        const auto found=c.symmetry->RelatedPoints(fewer, kTol);
        ASSERT_FALSE(found);
        const PointsMissed& miss=found.Error();
        size_t first=c.ops.size(), count=0;
        for (size_t k=0;k<c.ops.size() && count==0;k++)
        {
            for (const rvec3_t& p : fewer) if (norm(Near0(c.ops[k].W*p+c.ops[k].tau-c.points[1], c.periodic))<1e-9) count++;
            if (count>0) first=k;
        }
        EXPECT_EQ(miss.op, first);
        EXPECT_EQ(miss.count, count);
        EXPECT_LT(norm(miss.translation-c.ops[first].tau), 1e-15);
        EXPECT_NE(miss.message.find("operation "+std::to_string(first)), std::string::npos) << miss.message;
        EXPECT_NE(miss.message.find("takes "+std::to_string(count)+" of the "+std::to_string(fewer.size())), std::string::npos) << miss.message;
    }
}

//! Points closer together than the tolerance, as the innermost ones of an atom's mesh are: the image is the NEAREST point, not the first within reach.
TEST(SymmetryRelatedPoints, TheNearestPointIsTheImage)
{
    const double d=0.3e-8;   // two points and their mirror images, all four within the tolerance
    for (bool periodic : {false, true})
    {
        const std::vector<rvec3_t> close{{0.2,d,0}, {0.2,-d,0}, {0.2,2*d,0}, {0.2,-2*d,0}};
        const std::vector<SymOp>   mirror{{kE, {}}, kMirrorY};
        const auto s=(periodic ? StructureSymmetry::Detect(kE, {1}, {rvec3_t(0,0,0)}, mirror, 1e-6) : StructureSymmetry::Detect({1}, {rvec3_t(0,0,0)}, mirror, 1e-6)).TakeValue();
        const auto mesh=s->RelatedPoints(close, kTol);
        ASSERT_TRUE(mesh) << mesh.Error().message;
        ASSERT_EQ((*mesh)->NumSets(), 2u);
        rvec_t v{1,2,3,4};
        (*mesh)->Average(v);
        EXPECT_EQ(v[0], 1.5); EXPECT_EQ(v[1], 1.5); EXPECT_EQ(v[2], 3.5); EXPECT_EQ(v[3], 3.5);
    }
    // Two points at one place cannot be told apart.
    const auto s=StructureSymmetry::Detect({1}, {rvec3_t(0,0,0)}, {{kE, {}}, kMirrorY}, 1e-6).TakeValue();
    EXPECT_THROW((void)s->RelatedPoints({{0.2,0.1,0}, {0.2,0.1,0}, {0.2,-0.1,0}}, kTol), std::exception);
}

//! Sets that are not a group's would give wrong means without a word.
TEST(SymmetryRelatedPoints, SetsThatAGroupDoesNotMakeAreRefused)
{
    using Set=SymmetryRelatedPoints::Set;
    const SymmetryRelatedPoints::Op E{kE, SpinAction::None}, mirror{kMirrorY.W, SpinAction::None}, flip{kMirrorY.W, SpinAction::Flip};
    auto make=[](std::vector<Set> sets, std::vector<SymmetryRelatedPoints::Op> ops) {return SymmetryRelatedPoints(sets, std::move(ops));};
    const Set pair{{{0,0},{1,1}}, {0}}, single{{{2,0}}, {0,1}};
    EXPECT_EQ(make({pair, single}, {E, mirror}).NumPoints(), 3u);
    EXPECT_EQ(make({pair, single}, {E, flip}).NumSets(), 2u);
    EXPECT_THROW(make({pair, {{{2,0}}, {0}}},     {E, mirror}), std::logic_error) << "one point and one operation in a group of two";
    EXPECT_THROW(make({{{{0,0},{1,-1}}, {0}}},    {E, mirror}), std::logic_error) << "no single operation leads to point 1";
    EXPECT_THROW(make({{{{0,0},{1,2}}, {0}}},     {E, mirror}), std::logic_error) << "an operation that is not there";
    EXPECT_THROW(make({pair, {{{1,0}}, {0,1}}},   {E, mirror}), std::logic_error) << "point 1 twice, point 2 never";
    EXPECT_THROW(make({pair, {{{3,0}}, {0,1}}},   {E, mirror}), std::logic_error) << "a point past the last";
    EXPECT_THROW(make({pair, {{}, {}}},           {E, mirror}), std::logic_error) << "an empty set";
}

//! A flip that takes a point to a twin inside the tolerance does not leave it in place: the magnetization there is not zero.
TEST(SymmetryRelatedPoints, AFlipOntoATwinLeavesNoPointInPlace)
{
    const double d=0.3e-8;
    for (bool periodic : {false, true})
    {
        const std::vector<SymOp> mirror{{kE, {}}, Flipped(kMirrorY)};
        const auto s=(periodic ? StructureSymmetry::Detect(kE, {1}, {rvec3_t(0,0,0)}, mirror, 1e-6) : StructureSymmetry::Detect({1}, {rvec3_t(0,0,0)}, mirror, 1e-6)).TakeValue();
        const auto mesh=s->RelatedPoints({{0.2,d,0}, {0.2,-d,0}, {0.3,0,0}}, kTol).TakeValue();
        EXPECT_FALSE(mesh->IsFixedByAFlip(0)); EXPECT_FALSE(mesh->IsFixedByAFlip(1)); EXPECT_TRUE(mesh->IsFixedByAFlip(2));
        rvec_t rho{1,1,1}, m{0.5,-0.3,0.2};
        mesh->AverageSpin(rho, m);
        EXPECT_NEAR(m[0], 0.4, 1e-15); EXPECT_NEAR(m[1], -0.4, 1e-15); EXPECT_EQ(m[2], 0.0);
    }
}

TEST(SymmetryRelatedPoints, WhatDoesNotFitIsRefused)
{
    const Case c=Make("C3v", false, rmat3_t(), {kTurn3z, kMirrorY}, {{1.8,0,-0.4}}, {{0.9,0,-0.6}});
    EXPECT_THROW((void)c.symmetry->RelatedPoints(c.points, 0.0), std::invalid_argument);
    const auto mesh=c.symmetry->RelatedPoints(c.points, kTol).TakeValue();
    rvec_t three(3, 1.0), two(2, 1.0);
    rvec3vec_t v3(3, rvec3_t(0,0,0)), v2(2, rvec3_t(0,0,0));
    EXPECT_NO_THROW(mesh->AverageSpin(three, three));
    EXPECT_THROW(mesh->Average(two), std::invalid_argument);
    EXPECT_THROW(mesh->AverageSpin(three, two), std::invalid_argument);
    EXPECT_THROW(mesh->AverageSpin(two, three), std::invalid_argument);
    EXPECT_THROW(mesh->AverageGradients(v3, v2), std::invalid_argument);
    EXPECT_THROW(mesh->AverageGradients(v2, v3), std::invalid_argument);
    EXPECT_THROW((void)mesh->SumOverSets(two), std::invalid_argument);
    EXPECT_THROW((void)mesh->ToAllPoints(two), std::invalid_argument) << "one set, two values";
}
