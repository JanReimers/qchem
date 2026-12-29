// File: UnitTests/M_SALC.C  Symmetry-adapted linear combinations (stage 3b).
#include <gtest/gtest.h>
#include <vector>
#include <string>
#include <map>
#include <memory>
#include <random>
#include <cmath>
import qchem.Symmetry.Molecule.SALC;          // BuildSALCs, SALCs, AoLMultiplet, BuildOperationRep
import qchem.Symmetry.Molecule.CartesianRep;  // CartesianLMultipletRep, IVec3 (to build the test LMultiplets)
import qchem.Symmetry.Molecule.AbelianGroup;  // BuildAbelianGroup
import qchem.Symmetry.Molecule.PointGroup;    // SymPoint
import qchem.Blaze;
using namespace qchem;

using namespace qchem::Symmetry;
using namespace qchem::Symmetry::Molecule;

// Water, C2 along z, molecule in the yz-plane.  AO basis: O s [0], O p [1,2,3], H1 s [4],
// H2 s [5].  Centers shared between the nuclear point set and the basis LMultiplets.
static rvec3_t O_(0,0,0.117), H1_(0,0.757,-0.467), H2_(0,-0.757,-0.467);

static std::vector<SymPoint> WaterPts()
{
    return { {8,O_}, {1,H1_}, {1,H2_} };
}
static AoLMultiplet Cart(int type, rvec3_t c, std::vector<IVec3> mon, rvec_t norm, size_t off)
{
    return AoLMultiplet{type, c, std::move(norm), off, std::make_shared<CartesianLMultipletRep>(std::move(mon))};
}
static std::vector<AoLMultiplet> WaterLMultiplets()
{
    return {
        Cart(0, O_,  {{0,0,0}},                  {1.0},         0),
        Cart(1, O_,  {{1,0,0},{0,1,0},{0,0,1}},  {1.0,1.0,1.0}, 1),
        Cart(2, H1_, {{0,0,0}},                  {1.0},         4),
        Cart(2, H2_, {{0,0,0}},                  {1.0},         5),
    };
}
static rvec3_t WaterOrigin() { return (O_+H1_+H2_)/3.0; }

TEST(SALC, water_spans_and_block_dims)
{
    auto g = BuildAbelianGroup(WaterPts(), 1e-6);
    auto s = BuildSALCs(WaterLMultiplets(), g, WaterOrigin(), 1e-6);

    EXPECT_EQ(s.O.columns(), 6u);     // SALCs span the full AO space
    EXPECT_EQ(s.O.rows(),    6u);

    std::map<std::string,int> dim;
    for (const auto& lab : s.irrep) dim[lab]++;
    EXPECT_EQ(dim["A1"], 3);          // O s, O pz, (H1+H2)
    EXPECT_EQ(dim["A2"], 0);
    ASSERT_EQ(s.blockStart.size(), g.table.nIrreps()+1) << "an irrep with no functions has a block too, of width 0";
    for (size_t r=0;r<g.table.nIrreps();r++) EXPECT_EQ(s.blockStart[r+1]-s.blockStart[r], size_t(dim[g.table.irreps[r]]));
    EXPECT_EQ(dim["B1"] + dim["B2"], 3);   // O px, O py, (H1-H2) split across b1/b2
    EXPECT_EQ(dim["B1"] * dim["B2"], 2);   // {1,2} in some order (convention-dependent)
}

// The defining property: each SALC column v of irrep Gamma satisfies M(g) v = chi^Gamma(g) v.
TEST(SALC, columns_are_irrep_eigenvectors)
{
    auto lMultiplets = WaterLMultiplets();
    rvec3_t o = WaterOrigin();
    auto g = BuildAbelianGroup(WaterPts(), 1e-6);
    auto s = BuildSALCs(lMultiplets, g, o, 1e-6);

    // index of each irrep label in the character table
    std::map<std::string,size_t> irow;
    for (size_t r=0;r<g.table.irreps.size();++r) irow[g.table.irreps[r]] = r;

    std::vector<rmat_t> M;
    for (const auto& op : g.ops) M.push_back(BuildOperationRep(lMultiplets, op.W, o, 1e-6));

    for (size_t c=0;c<s.O.columns();++c)
    {
        rvec_t v = blazem::column(s.O, c);
        size_t r = irow[s.irrep[c]];
        for (size_t k=0;k<M.size();++k)
        {
            rvec_t Mv  = M[k]*v;
            rvec_t chv = double(g.table.chi[r][k]) * v;
            EXPECT_LT(blazem::norm(Mv - chv), 1e-9) << "irrep " << s.irrep[c] << " col " << c
                                            << " op " << g.table.opTags[k];
        }
    }
}

//---------------------------------------------------------------------------------------
//  MOLECULES AS USERS WRITE THEM: turned any way, with coordinates rounded to a few decimals.  The axes found from the atoms are then
//  perpendicular only to that rounding, and the operations must still be exactly a group, or the projectors leak and the blocks no longer
//  add up to the basis.
//
namespace
{
struct Shape {const char* name; const char* abelian; std::vector<SymPoint> pts;};
std::vector<Shape> Shapes()
{
    const double c=0.6291, s3=std::sqrt(3.0)/2;
    return {
        {"CH4",    "C2v", {{6,{0,0,0}}, {1,{c,c,c}}, {1,{c,-c,-c}}, {1,{-c,c,-c}}, {1,{-c,-c,c}}}},
        {"BF3",    "C2v", {{5,{0,0,0}}, {9,{1.307,0,0}}, {9,{-1.307/2,1.307*s3,0}}, {9,{-1.307/2,-1.307*s3,0}}}},
        {"allene", "C2v", {{6,{0,0,0}}, {6,{0,0,1.308}}, {6,{0,0,-1.308}}, {1,{0.927,0,1.863}}, {1,{-0.927,0,1.863}}, {1,{0,0.927,-1.863}}, {1,{0,-0.927,-1.863}}}},
        {"XeOF4",  "C2v", {{54,{0,0,0}}, {8,{0,0,1.703}}, {9,{1.9,0,-0.05}}, {9,{-1.9,0,-0.05}}, {9,{0,1.9,-0.05}}, {9,{0,-1.9,-0.05}}}},
        {"SF6",    "D2h", {{16,{0,0,0}}, {9,{1.56,0,0}}, {9,{-1.56,0,0}}, {9,{0,1.56,0}}, {9,{0,-1.56,0}}, {9,{0,0,1.56}}, {9,{0,0,-1.56}}}},
        {"NH3",    "Cs",  {{7,{0,0,0.1}}, {1,{0.94,0,-0.27}}, {1,{-0.47,0.94*s3,-0.27}}, {1,{-0.47,-0.94*s3,-0.27}}}},
        {"H2O",    "C2v", WaterPts()},
    };
}
//! \a pts turned by a random rotation and rounded to \a decimals.
std::vector<SymPoint> Turned(const std::vector<SymPoint>& pts, std::mt19937& g, int decimals)
{
    std::normal_distribution<double> n;
    const auto R=Op::Cn(rvec3_t(n(g),n(g),n(g)), 1000, std::uniform_int_distribution<int>(1,999)(g)).W;
    const double d=std::pow(10.0,decimals);
    std::vector<SymPoint> out;
    for (const SymPoint& p : pts) { const rvec3_t r=R*p.r; out.push_back({p.species, {std::round(r.x*d)/d, std::round(r.y*d)/d, std::round(r.z*d)/d}}); }
    return out;
}
//! One s and one p multiplet on every atom.
std::vector<AoLMultiplet> SPBasis(const std::vector<SymPoint>& pts)
{
    std::vector<AoLMultiplet> b; size_t off=0;
    for (const SymPoint& p : pts)
    {
        b.push_back(Cart(2*p.species,   p.r, {{0,0,0}}, {1.0}, off)); off+=1;
        b.push_back(Cart(2*p.species+1, p.r, {{1,0,0},{0,1,0},{0,0,1}}, {1.0,1.0,1.0}, off)); off+=3;
    }
    return b;
}
double LargestEntry(const Matrix3D<double>& m) {double x=0; for (int i=0;i<3;i++) for (int j=0;j<3;j++) x=std::max(x,std::fabs(m(i,j))); return x;}
//! How far the operations are from a group: the largest distance from a product to the nearest operation.
double NotAGroupBy(const std::vector<SymOp>& ops)
{
    double worst=0;
    for (const auto& a : ops) for (const auto& b : ops)
    {
        double best=2;
        for (const auto& c : ops) best=std::min(best, LargestEntry(a.W*b.W-c.W));
        worst=std::max(worst, best);
    }
    return worst;
}
}

TEST(SALC, AMoleculeInAnyOrientationHasBlocksThatSpanItsBasis)
{
    std::mt19937 gen(20261228);
    for (const Shape& s : Shapes())
        for (const int decimals : {15, 6, 5})
            for (int turn=0;turn<20;turn++)
            {
                const std::string what=std::string(s.name)+", "+std::to_string(decimals)+" decimals, turn "+std::to_string(turn);
                const auto pts=Turned(s.pts, gen, decimals);
                const AbelianGroup g=BuildAbelianGroup(pts, 1e-4);
                EXPECT_EQ(g.table.symbol, s.abelian) << what;
                ASSERT_LT(NotAGroupBy(g.ops), 1e-12) << what;
                const SALCs salc=BuildSALCs(SPBasis(pts), g, Centroid(pts), 1e-4);
                const rmat_t O=salc.O, one=blazem::trans(O)*O;
                double off=0;
                for (size_t i=0;i<one.rows();i++) for (size_t j=0;j<one.columns();j++) off=std::max(off, std::fabs(one(i,j)-(i==j)));
                EXPECT_LT(off, 1e-8) << what;
            }
}

//! A molecule placed a roundoff away from its principal frame is the same molecule: the same group, and the same irrep on every column.
TEST(SALC, ATurnOfARoundoffChangesNoBlock)
{
    const std::vector<std::string> irreps=BuildSALCs(WaterLMultiplets(), BuildAbelianGroup(WaterPts(), 1e-6), WaterOrigin(), 1e-6).irrep;
    for (const rvec3_t& axis : {rvec3_t(1,0,0), rvec3_t(0,1,0), rvec3_t(0,0,1), rvec3_t(1,-2,3)})
        for (const double angle : {1e-17, 1e-16, 1e-14, -1e-14, 1e-12, 1e-9, 1e-7, 1e-5})
        {
            const rvec3_t u=axis/std::sqrt(axis*axis);
            auto turned=[&](const rvec3_t& r){ return r+angle*Cross(u,r); };   // to first order: the second is below roundoff
            std::vector<SymPoint> pts=WaterPts();
            for (auto& p : pts) p.r=turned(p.r);
            std::vector<AoLMultiplet> basis=WaterLMultiplets();
            for (auto& b : basis) b.center=turned(b.center);
            const AbelianGroup g=BuildAbelianGroup(pts, 1e-6);
            EXPECT_EQ(g.table.symbol, "C2v") << angle;
            EXPECT_EQ(BuildSALCs(basis, g, Centroid(pts), 1e-6).irrep, irreps) << angle;
        }
}

//! The operations handed on act on the atoms where they are, not about the origin of the coordinates.
TEST(SALC, TheOperationsHandedOnMoveTheAtomsOntoEachOther)
{
    const rvec3_t away(3.0,-1.0,2.0);
    std::vector<SymPoint> pts=WaterPts();
    for (auto& p : pts) p.r+=away;
    const SALCs s=BuildSALCs(SPBasis(pts), BuildAbelianGroup(pts, 1e-6), Centroid(pts), 1e-6);
    ASSERT_EQ(s.ops.size(), 4u);
    for (const auto& g : s.ops)
        for (const auto& p : pts)
            EXPECT_TRUE(std::ranges::any_of(pts, [&](const SymPoint& q){ const rvec3_t d=g.W*p.r+g.tau-q.r; return q.species==p.species && d*d<1e-20; }));
}

//! Stated axes are perpendicular only as far as they were typed.
TEST(SALC, StatedAxesThatAreNearlyPerpendicularStillMakeAGroup)
{
    const AbelianChoice c{"C2v", rvec3_t(0,0,1), rvec3_t(1,0,2e-5)};
    ASSERT_EQ(WhyNotSubgroup(WaterPts(), 1e-4, c), "");
    const AbelianGroup g=BuildAbelianGroup(WaterPts(), 1e-4, c);
    ASSERT_LT(NotAGroupBy(g.ops), 1e-12);
    EXPECT_NEAR(g.ex*g.ez, 0.0, 1e-15) << "the frame reported is the frame used";
    const AxisFrame almostParallel(rvec3_t(0.3,0.4,0.9), rvec3_t(0.3+1e-5,0.4,0.9));
    EXPECT_NEAR(almostParallel.ex*almostParallel.ez, 0.0, 4e-16) << "however little of x is left";
    EXPECT_EQ(BuildSALCs(WaterLMultiplets(), g, WaterOrigin(), 1e-4).irrep.size(), 6u);
}

//! Operations that are not a group are refused before anything is written, not after.
TEST(SALC, OperationsThatAreNotAGroupAreRefused)
{
    AbelianGroup g=BuildAbelianGroup(WaterPts(), 1e-4);
    ASSERT_EQ(g.table.symbol, "C2v");
    for (size_t k=0;k<g.ops.size();k++) if (g.table.opTags[k]=="C2z") g.ops[k]=Op::Cn(g.ez+1e-5*g.ex, 2);
    EXPECT_THROW(BuildSALCs(WaterLMultiplets(), g, WaterOrigin(), 1e-4), std::logic_error);
    // A quarter turn in the place of the half turn: every trace is a whole number, but (1+C4)/2 is no projector, and px and py give two columns for a trace of 1.
    const std::vector<SymPoint> atom={{8, rvec3_t(0,0,0)}};
    const rvec3_t x(1,0,0), y(0,1,0), z(0,0,1);
    auto withTurn=[&](int n){ return AbelianGroup{AbelianCharacterTable("C2"), {Op::Cn(z,1), Op::Cn(z,n)}, z, x, y}; };
    EXPECT_NO_THROW(BuildSALCs(SPBasis(atom), withTurn(2), rvec3_t(0,0,0), 1e-4));
    EXPECT_THROW   (BuildSALCs(SPBasis(atom), withTurn(4), rvec3_t(0,0,0), 1e-4), std::logic_error);
}
