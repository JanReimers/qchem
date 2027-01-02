// File: Symmetry/tests/SortingGroupUT.C  The group that sorts a molecule's functions: which one, on what axes, what it refuses, and the blocks it gives.
#include <gtest/gtest.h>
#include <vector>
#include <string>
#include <map>
#include <memory>
#include <random>
#include <cmath>
import qchem.Symmetry.Molecule.SortingGroup;
import qchem.Symmetry.Molecule.LMultipletRep;   // CartesianRepFactory
import qchem.Symmetry.Molecule.Internal.PointGroup;    // SymPoint, Op, IsSymmetryOf
import qchem.Constants;   // π
import qchem.Blaze;
using namespace qchem;
using namespace qchem::Symmetry;
using namespace qchem::Symmetry::Molecule;

static std::pair<std::vector<int>,std::vector<rvec3_t>> Lists(const std::vector<SymPoint>& pts)
{
    std::pair<std::vector<int>,std::vector<rvec3_t>> l;
    for (const SymPoint& p : pts) {l.first.push_back(p.species); l.second.push_back(p.r);}
    return l;
}
static SortingGroup           Detect(const std::vector<SymPoint>& pts, double tol) {const auto [Z,R]=Lists(pts); return SortingGroup::Detect(Z, R, tol);}
static SortingGroup::Detected Stated(const StatedGroup& g, const std::vector<SymPoint>& pts, double tol) {const auto [Z,R]=Lists(pts); return SortingGroup::Stated(g, Z, R, tol);}
//! How many functions each irrep has.
static std::map<std::string,size_t> Widths(const SortingGroup& g, const std::vector<StoredSeed>& basis)
{
    const auto sorted=g.Sort(basis);
    std::map<std::string,size_t> w;
    for (size_t b=0;b<sorted.NumBlocks();b++) w[g.Irreps().at(b).name]=sorted.Columns(b).NumFunctions();
    return w;
}

// Water, C2 along z, molecule in the yz-plane.  AO basis: O s [0], O p [1,2,3], H1 s [4],
// H2 s [5].  Centers shared between the nuclear point set and the basis LMultiplets.
static rvec3_t O_(0,0,0.117), H1_(0,0.757,-0.467), H2_(0,-0.757,-0.467);

static std::vector<SymPoint> WaterPts()
{
    return { {8,O_}, {1,H1_}, {1,H2_} };
}
static StoredSeed Cart(int kind, rvec3_t c, const std::vector<qchem::Math::Monomial>& mon, rvec_t norm)
{
    return {c, SeedKind{kind}, CartesianRepFactory(mon), std::move(norm)};
}
static std::vector<StoredSeed> WaterLMultiplets()
{
    return {
        Cart(0, O_,  {{0,0,0}},                  {1.0}),
        Cart(1, O_,  {{1,0,0},{0,1,0},{0,0,1}},  {1.0,1.0,1.0}),
        Cart(2, H1_, {{0,0,0}},                  {1.0}),
        Cart(2, H2_, {{0,0,0}},                  {1.0}),
    };
}

namespace
{
struct WholeCase {const char* stated; const char* name; std::vector<SymPoint> pts; std::vector<std::string> irreps;};
const double kHalf=1/std::sqrt(3.0), kS3=std::sqrt(3.0);
//! Each with s and p functions on every atom, and d on the first.
std::vector<StoredSeed> SPD(const std::vector<SymPoint>& pts, int highest=2)
{
    std::vector<StoredSeed> basis;
    auto add=[&](int kind, const rvec3_t& c, const std::vector<qchem::Math::Monomial>& mon, rvec_t norm) {basis.push_back(Cart(kind, c, mon, std::move(norm)));};
    for (const SymPoint& p : pts)
    {
        add(3*p.species,   p.r, {{0,0,0}}, {1.0});
        add(3*p.species+1, p.r, {{1,0,0},{0,1,0},{0,0,1}}, {1.0,1.0,1.0});
        if (highest>1 && p.species==pts.front().species) add(3*p.species+2, p.r, {{2,0,0},{1,1,0},{1,0,1},{0,2,0},{0,1,1},{0,0,2}}, {1.0,kS3,kS3,1.0,kS3,1.0});
    }
    return basis;
}
std::vector<WholeCase> WholeCases()
{
    const double c=kHalf, h=0.5*kS3;
    return {
        {"Td",    "Td",  {{6,{0,0,0}}, {1,{c,c,c}}, {1,{c,-c,-c}}, {1,{-c,c,-c}}, {1,{-c,-c,c}}}, {"A1","A2","E","T1","T2"}},
        {"C3v",   "C3v", {{7,{0,0,0.1}}, {1,{1,0,-0.3}}, {1,{-0.5,h,-0.3}}, {1,{-0.5,-h,-0.3}}},   {"A1","A2","E"}},
        {"C3h",   "C3h", {{5,{0,0,0}}, {8,{1,0,0}}, {8,{-0.5,h,0}}, {8,{-0.5,-h,0}}, {1,{1.2,0.5,0}}, {1,{-0.6-0.5*h,1.2*h-0.25,0}}, {1,{-0.6+0.5*h,-1.2*h-0.25,0}}},
                         {"A'","E'","A''","E''"}},
        {"D2d",   "D2d", {{6,{0,0,0.6}}, {6,{0,0,-0.6}}, {1,{1,0,1.2}}, {1,{-1,0,1.2}}, {1,{0,1,-1.2}}, {1,{0,-1,-1.2}}}, {"A1","A2","B1","B2","E"}},
        {"Oh",    "Oh",  {{16,{0,0,0}}, {9,{1.5,0,0}}, {9,{-1.5,0,0}}, {9,{0,1.5,0}}, {9,{0,-1.5,0}}, {9,{0,0,1.5}}, {9,{0,0,-1.5}}},
                         {"A1g","A2g","Eg","T1g","T2g","A1u","A2u","Eu","T1u","T2u"}},
        {"Dinfh", "D∞h", {{6,{0,0,1.1}}, {6,{0,0,-1.1}}, {1,{0,0,3.1}}, {1,{0,0,-3.1}}}, {"Σg+","Σg-","Σu+","Σu-","Πg","Πu","Δg","Δu"}},
        {"Cinfv", "C∞v", {{6,{0,0,0}}, {8,{0,0,2.1}}},                                   {"Σ+","Σ-","Π","Δ"}},
    };
}
}

TEST(SortingGroup, WatersBlocksTakeUpItsFunctions)
{
    const SortingGroup g=Detect(WaterPts(), 1e-6);
    EXPECT_EQ(g.Name(), "C2v");
    const auto sorted=g.Sort(WaterLMultiplets());
    ASSERT_EQ(sorted.NumBlocks(), 4u) << "an irrep with no functions has a block too, of width 0";
    for (size_t b=0;b<4;b++) {EXPECT_EQ(sorted.Columns(b).NumPartners(), 1u); EXPECT_EQ(sorted.Columns(b).NumUnsorted(), 6u); EXPECT_EQ(g.Irreps()[b].partners, 1u);}
    auto width=Widths(g, WaterLMultiplets());
    EXPECT_EQ(width["A1"], 3u);          // O s, O pz, H1+H2
    EXPECT_EQ(width["A2"], 0u);
    EXPECT_EQ(width["B1"]+width["B2"], 3u);   // O px, O py and H1-H2 in the other two
    EXPECT_EQ(width["B1"]*width["B2"], 2u);   // which is which depends on the sides of the axis
    EXPECT_NEAR(g.AxisZ()*rvec3_t(0,0,1), 1.0, 1e-12);
    EXPECT_NEAR(g.AxisZ()*g.AxisX(), 0.0, 1e-15);
}

//! The defining property: an operation multiplies a column of an irrep by that irrep's character.
TEST(SortingGroup, AnOperationMultipliesAColumnByItsCharacter)
{
    const SortingGroup g=Detect(WaterPts(), 1e-6);
    const auto sorted=g.Sort(WaterLMultiplets());
    const auto ops=OperationsOnAxes(g.Name(), g.AxisZ(), g.AxisX());
    for (size_t k=0;k<ops.size();k++)
    {
        EXPECT_EQ(g.Symmetry()->Rotations()[k], ops[k].W) << "the group's operations are those of its name";
        const rmat_t M=BuildOperationRep(WaterLMultiplets(), ops[k].W, Centroid(WaterPts()), 1e-6);
        for (size_t b=0;b<sorted.NumBlocks();b++)
        {
            const rmat_t& O=sorted.Columns(b).Partner(0);
            const rmat_t off=M*O-sorted.Characters(b)[k]*O;
            for (size_t i=0;i<off.rows();i++) for (size_t j=0;j<off.columns();j++) EXPECT_NEAR(off(i,j), 0.0, 1e-12) << g.Irreps()[b].name << " " << ops[k].name;
        }
    }
}

//! The names and the matrices of each group, on the axes z and x.
TEST(SortingGroup, TheOperationsOfEachNameOnItsAxes)
{
    const rvec3_t x(1,0,0), y(0,1,0), z(0,0,1);
    const std::map<std::string,SymOp> by{{"E",Op::E()}, {"i",Op::Inversion()}, {"C2z",Op::Cn(z,2)}, {"C2y",Op::Cn(y,2)}, {"C2x",Op::Cn(x,2)},
                                         {"sxy",Op::Sigma(z)}, {"sh",Op::Sigma(z)}, {"sxz",Op::Sigma(y)}, {"syz",Op::Sigma(x)}};
    const std::map<std::string,std::vector<std::string>> groups{{"C1",{"E"}}, {"Cs",{"E","sh"}}, {"Ci",{"E","i"}}, {"C2",{"E","C2z"}}, {"C2v",{"E","C2z","sxz","syz"}},
        {"C2h",{"E","C2z","i","sh"}}, {"D2",{"E","C2z","C2y","C2x"}}, {"D2h",{"E","C2z","C2y","C2x","i","sxy","sxz","syz"}}};
    for (const auto& [group, names] : groups)
    {
        EXPECT_TRUE(IsSortingGroup(group));
        const auto ops=OperationsOnAxes(group, 2.0*z, x+0.3*z);   // of any length, and x only as far as it is across z
        ASSERT_EQ(ops.size(), names.size()) << group;
        for (size_t k=0;k<ops.size();k++)
        {
            EXPECT_EQ(ops[k].name, names[k]);
            for (int i=0;i<3;i++) for (int j=0;j<3;j++) EXPECT_NEAR(ops[k].W(i,j), by.at(names[k]).W(i,j), 1e-15) << group << " " << names[k];
        }
    }
    for (const char* no : {"Td","C3","d2h",""})
    {
        EXPECT_FALSE(IsSortingGroup(no));
        EXPECT_THROW((void)OperationsOnAxes(no, z, x), std::invalid_argument);
        EXPECT_THROW((void)IrrepsOf(no), std::invalid_argument);
    }
    // Saved states and stated occupations name the irreps so.
    const std::map<std::string,std::vector<std::string>> irreps{{"C1",{"A"}}, {"Cs",{"A'","A''"}}, {"Ci",{"Ag","Au"}}, {"C2",{"A","B"}}, {"C2v",{"A1","A2","B1","B2"}},
        {"C2h",{"Ag","Bg","Au","Bu"}}, {"D2",{"A","B1","B2","B3"}}, {"D2h",{"Ag","B1g","B2g","B3g","Au","B1u","B2u","B3u"}}};
    for (const auto& [group, names] : irreps)
    {
        std::vector<std::string> found;
        for (const IrrepName& i : IrrepsOf(group)) {found.push_back(i.name); EXPECT_EQ(i.partners, 1u);}
        EXPECT_EQ(found, names) << group;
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
//! The operations of the named group on some axes.
std::vector<rmat3_t> Matrices(std::string_view name, const rvec3_t& z, const rvec3_t& x) {std::vector<rmat3_t> W; for (const auto& op : OperationsOnAxes(name,z,x)) W.push_back(op.W); return W;}
//! One s and one p multiplet on every atom.
std::vector<StoredSeed> SPBasis(const std::vector<SymPoint>& pts)
{
    std::vector<StoredSeed> b;
    for (const SymPoint& p : pts)
    {
        b.push_back(Cart(2*p.species,   p.r, {{0,0,0}}, {1.0}));
        b.push_back(Cart(2*p.species+1, p.r, {{1,0,0},{0,1,0},{0,0,1}}, {1.0,1.0,1.0}));
    }
    return b;
}
double LargestEntry(const Matrix3D<double>& m) {double x=0; for (int i=0;i<3;i++) for (int j=0;j<3;j++) x=std::max(x,std::fabs(m(i,j))); return x;}
//! How far the operations are from a group: the largest distance from a product to the nearest operation.
double NotAGroupBy(const std::vector<rmat3_t>& ops)
{
    double worst=0;
    for (const auto& a : ops) for (const auto& b : ops)
    {
        double best=2;
        for (const auto& c : ops) best=std::min(best, LargestEntry(a*b-c));
        worst=std::max(worst, best);
    }
    return worst;
}
}

TEST(SortingGroup, AMoleculeInAnyOrientationHasBlocksThatSpanItsBasis)
{
    std::mt19937 gen(20261228);
    for (const Shape& s : Shapes())
        for (const int decimals : {15, 6, 5})
            for (int turn=0;turn<20;turn++)
            {
                const std::string what=std::string(s.name)+", "+std::to_string(decimals)+" decimals, turn "+std::to_string(turn);
                const auto pts=Turned(s.pts, gen, decimals);
                const SortingGroup g=Detect(pts, 1e-4);
                EXPECT_EQ(g.Name(), s.abelian) << what;
                ASSERT_LT(NotAGroupBy(g.Symmetry()->Rotations()), 1e-12) << what;
                const auto sorted=g.Sort(SPBasis(pts));
                double off=0; size_t columns=0;
                for (size_t a=0;a<sorted.NumBlocks();a++) for (size_t b=0;b<sorted.NumBlocks();b++)
                {
                    const rmat_t one=blazem::trans(sorted.Columns(a).Partner(0))*sorted.Columns(b).Partner(0);
                    if (a==b) columns+=one.rows();
                    for (size_t i=0;i<one.rows();i++) for (size_t j=0;j<one.columns();j++) off=std::max(off, std::fabs(one(i,j)-(a==b && i==j)));
                }
                EXPECT_EQ(columns, 4*pts.size()) << what;
                EXPECT_LT(off, 1e-8) << what;
            }
}

//! A molecule placed a roundoff away from its principal frame is the same molecule: the same group, and as many functions in each irrep.
TEST(SortingGroup, ATurnOfARoundoffChangesNoBlock)
{
    const auto widths=Widths(Detect(WaterPts(), 1e-6), WaterLMultiplets());
    for (const rvec3_t& axis : {rvec3_t(1,0,0), rvec3_t(0,1,0), rvec3_t(0,0,1), rvec3_t(1,-2,3)})
        for (const double angle : {1e-17, 1e-16, 1e-14, -1e-14, 1e-12, 1e-9, 1e-7, 1e-5})
        {
            const rvec3_t u=axis/std::sqrt(axis*axis);
            auto turned=[&](const rvec3_t& r){ return r+angle*Cross(u,r); };   // to first order: the second is below roundoff
            std::vector<SymPoint> pts=WaterPts();
            for (auto& p : pts) p.r=turned(p.r);
            std::vector<StoredSeed> basis=WaterLMultiplets();
            for (auto& b : basis) b=StoredSeed(turned(b.Centre()), b.Kind(), b.Angular().L()==0 ? SphericalRepFactory(0) : CartesianRepFactory({{1,0,0},{0,1,0},{0,0,1}}), b.Norms());
            const SortingGroup g=Detect(pts, 1e-6);
            EXPECT_EQ(g.Name(), "C2v") << angle;
            EXPECT_EQ(Widths(g, basis), widths) << angle;
        }
}

//! A block's matrices stay as they are under the group's operations, which act on the atoms where they are, not about the origin of the coordinates.
TEST(SortingGroup, TheOperationsHandedOnMoveTheAtomsOntoEachOther)
{
    const rvec3_t away(3.0,-1.0,2.0);
    std::vector<SymPoint> pts=WaterPts();
    for (auto& p : pts) p.r+=away;
    const SortingGroup g=Detect(pts, 1e-6);
    ASSERT_EQ(g.Symmetry()->NumOps(), 4u);
    const rvec3_t c=Centroid(pts);
    for (const rmat3_t& W : g.Symmetry()->Rotations())
    {
        const SymOp op{W, c-W*c};
        EXPECT_TRUE(g.KeepsTheBlocks().Contains(op));
        for (const auto& p : pts)
            EXPECT_TRUE(std::ranges::any_of(pts, [&](const SymPoint& q){ const rvec3_t d=op.W*p.r+op.tau-q.r; return q.species==p.species && d*d<1e-20; }));
    }
    EXPECT_FALSE(g.KeepsTheBlocks().Contains(Op::Cn(g.AxisZ(),2))) << "about the origin it is another operation";
}

//! Stated axes are perpendicular only as far as they were typed.
TEST(SortingGroup, StatedAxesThatAreNearlyPerpendicularStillMakeAGroup)
{
    const auto g=Stated({"C2v", rvec3_t(0,0,1), rvec3_t(1,0,2e-5)}, WaterPts(), 1e-4);
    ASSERT_TRUE(g) << g.Error();
    ASSERT_LT(NotAGroupBy(g->Symmetry()->Rotations()), 1e-12);
    EXPECT_NEAR(g->AxisX()*g->AxisZ(), 0.0, 1e-15) << "the axes reported are the axes used";
    EXPECT_LT(NotAGroupBy(Matrices("D2h", rvec3_t(0.3,0.4,0.9), rvec3_t(0.3+1e-5,0.4,0.9))), 4e-15) << "however little of x is left";
    size_t n=0; for (const auto& [irrep, width] : Widths(*g, WaterLMultiplets())) n+=width;
    EXPECT_EQ(n, 6u);
}

//! \brief The molecule's whole group: its irreps by name, blocks that take up every function, and matrices that show the symmetry.
//!
//! A matrix made invariant under the operations must have nothing between two blocks or between two partners, and the same matrix in each partner.
TEST(SortingGroup, TheWholeGroupSortsEveryFunctionOnceForEachPartner)
{
    for (const WholeCase& c : WholeCases())
    {
        const auto basis=SPD(c.pts);
        const auto g=Stated({c.stated,{},{},2}, c.pts, 1e-6);
        ASSERT_TRUE(g) << c.stated << ": " << g.Error();
        EXPECT_EQ(g.Value().Name(), c.name);
        std::vector<std::string> names; for (const auto& i : g.Value().Irreps()) names.push_back(i.name);
        EXPECT_EQ(names, c.irreps) << c.name;
        const size_t n=SeedList(basis).NumFunctions();
        const auto blocks=g.Value().Sort(basis);

        rmat_t F(n,n,0.0);   // any symmetric matrix, averaged over the operations
        {
            std::mt19937 gen(5); std::normal_distribution<double> draw;
            rmat_t X(n,n); for (size_t i=0;i<n;i++) for (size_t j=0;j<=i;j++) X(i,j)=X(j,i)=draw(gen);
            const auto& W=g.Value().Symmetry()->Rotations();
            for (const rmat3_t& w : W) {const rmat_t M=BuildOperationRep(basis, w, Centroid(c.pts), 1e-5); F+=blazem::trans(M)*X*M;}   // as the matrix of an operator turns; the Cartesian d are not orthogonal, so the order matters
            F/=double(W.size());
        }
        std::vector<std::pair<std::string,rmat_t>> columns;   // one for each block and partner
        size_t found=0;
        for (size_t b=0;b<blocks.NumBlocks();b++)
        {
            const auto& irrep=g.Value().Irreps()[b];
            EXPECT_EQ(blocks.Columns(b).NumPartners(), irrep.partners) << c.name << " " << irrep.name;
            const size_t width=blocks.Columns(b).NumFunctions();
            if (irrep.equalPairs) {EXPECT_EQ(width%2, 0u) << irrep.name << ": a pair of complex irreps in one real block";}
            found+=irrep.partners*width;
            for (size_t m=0;m<irrep.partners && width>0;m++) columns.emplace_back(irrep.name, blocks.Columns(b).Partner(m));
        }
        EXPECT_EQ(found, n) << c.name << ": every function is in one block, the partners counted";
        double between=0, unequal=0;
        for (size_t a=0;a<columns.size();a++) for (size_t b=0;b<columns.size();b++)
        {
            const rmat_t ab=blazem::trans(columns[a].second)*F*columns[b].second;
            if (a!=b) for (size_t i=0;i<ab.rows();i++) for (size_t j=0;j<ab.columns();j++) between=std::max(between, std::fabs(ab(i,j)));
            if (a>0 && b==a && columns[a-1].first==columns[a].first)
            {
                const rmat_t before=blazem::trans(columns[a-1].second)*F*columns[a-1].second;
                for (size_t i=0;i<ab.rows();i++) for (size_t j=0;j<ab.columns();j++) unequal=std::max(unequal, std::fabs(ab(i,j)-before(i,j)));
            }
        }
        EXPECT_LT(between, 1e-10) << c.name;
        EXPECT_LT(unequal, 1e-10) << c.name;
    }
}

//! For a line the turns grow with the functions, and the places and names of the irreps do not: a stated fill or a listed block means the same in every basis.
TEST(SortingGroup, TheWholeGroupOfALineIsNamedTheSameForEveryBasis)
{
    const std::vector<SymPoint> co={{6,{0,0,0}}, {8,{0,0,2.1}}};
    EXPECT_NE(Stated({"Cinfv",{},{}}, co, 1e-6).Error().find("needs the highest l"), std::string::npos);
    const auto small=Stated({"Cinfv",{},{},1}, co, 1e-6), large=Stated({"C∞v",{},{},4}, co, 1e-6);
    ASSERT_TRUE(small); ASSERT_TRUE(large);
    EXPECT_EQ(small.Value().TurnsOfALine(), 6); EXPECT_EQ(large.Value().TurnsOfALine(), 10);
    EXPECT_EQ(Stated({"C2v",{},{}}, WaterPts(), 1e-6).Value().TurnsOfALine(), std::nullopt);
    ASSERT_LT(small.Value().Irreps().size(), large.Value().Irreps().size());
    for (size_t i=0;i<small.Value().Irreps().size();i++) EXPECT_EQ(small.Value().Irreps()[i].name, large.Value().Irreps()[i].name);
    EXPECT_EQ(large.Value().Irreps().back().name, "Γ");
    EXPECT_EQ(Stated({"Cinfv",{},{},6}, co, 1e-6).Value().Irreps().back().name, "Λ=6") << "the letters in use stop at H, for 5";
    EXPECT_EQ(Widths(small.Value(), SPD(co,1)).at("Π"), 2u) << "one p pair on each atom";
    const auto f=Cart(0, co[0].r, {{3,0,0},{2,1,0},{2,0,1},{1,2,0},{1,1,1},{1,0,2},{0,3,0},{0,2,1},{0,1,2},{0,0,3}}, rvec_t(10,1.0));
    try {(void)small.Value().Sort(std::vector{f}); ADD_FAILURE() << "f functions in a group made for p";}
    catch (const std::invalid_argument& e) {EXPECT_NE(std::string(e.what()).find("was made for turns by"), std::string::npos) << e.what();}
}

//! \brief The axes of a whole group: z of highest order, and of the axes across it the one with the most atoms, which decides B1 and B2.
TEST(SortingGroup, TheAxesOfAWholeGroup)
{
    auto along=[](const rvec3_t& a, const rvec3_t& b) {return std::fabs(a*b)/norm(b)>1-1e-9;};
    const std::vector<SymPoint> square={{6,{0,0,0}}, {1,{1,1,0}}, {1,{-1,1,0}}, {1,{-1,-1,0}}, {1,{1,-1,0}}};
    const auto d4h=Stated({"D4h",{},{}}, square, 1e-6);
    ASSERT_TRUE(d4h);
    EXPECT_TRUE(along(d4h.Value().AxisZ(), {0,0,1}));
    EXPECT_TRUE(along(d4h.Value().AxisX(), {1,1,0}) || along(d4h.Value().AxisX(), {1,-1,0})) << "through the atoms, not between them";
    const auto other=Stated({"D4h",{},rvec3_t(1,0,0)}, square, 1e-6);
    ASSERT_TRUE(other);
    EXPECT_TRUE(along(other.Value().AxisX(), {1,0,0})) << "unless it is stated";
    EXPECT_NE(Stated({"D4h",rvec3_t(1,0,0),{}}, square, 1e-6).Error().find("not the group's axis of highest order"), std::string::npos);
    EXPECT_NE(Stated({"D4h",{},rvec3_t(1,0.2,0)}, square, 1e-6).Error().find("neither a two-fold axis"), std::string::npos);
    for (int turn=0;turn<3;turn++)   // whichever of its axes is found first
    {
        auto moved=[turn](rvec3_t r) {for (int i=0;i<turn;i++) r=rvec3_t(r.z,r.x,r.y); return r;};
        std::vector<SymPoint> allene=WholeCases()[3].pts;
        for (SymPoint& p : allene) p.r=moved(p.r);
        EXPECT_TRUE(along(Stated({"D2d",{},{}}, allene, 1e-6).Value().AxisZ(), moved({0,0,1}))) << "of its three two-fold axes, the one that carries the S4; turn " << turn;
        for (const rvec3_t& a : {rvec3_t(1,1,0), rvec3_t(1,-1,0)})
            EXPECT_NE(Stated({"D2d",moved(a),{}}, allene, 1e-6).Error().find("not the group's axis of highest order"), std::string::npos) << "a two-fold axis without the S4";
    }
    const auto nh3=Stated({"C3v",{},{}}, WholeCases()[1].pts, 1e-6);
    const rvec3_t x=nh3.Value().AxisX();
    EXPECT_NEAR(std::fabs(std::cos(3*std::atan2(x.y, x.x))), 1.0, 1e-9) << "no axis across z: x lies in a mirror plane";
}

//! What a stated group is refused for, by name.
TEST(SortingGroup, AStatedGroupThatTheAtomsDoNotHaveIsRefusedByName)
{
    auto why=[](const StatedGroup& g) {const auto s=Stated(g, WaterPts(), 1e-4); return s ? std::string() : s.Error();};
    const rvec3_t x(1,0,0), z(0,0,1);
    EXPECT_NE(why({"Td",{},{}}).find("neither the molecule's whole group, C2v, nor one of the abelian groups"), std::string::npos) << why({"Td",{},{}});
    EXPECT_NE(why({"D2h",{},{}}).find("whose group is C2v"), std::string::npos) << why({"D2h",{},{}});
    EXPECT_NE(why({"C2v",x,z}).find("its operation C2z"), std::string::npos) << why({"C2v",x,z});
    EXPECT_NE(why({"C2v",z,rvec3_t(1,0,1)}).find("not perpendicular"), std::string::npos);
    EXPECT_NE(why({"C2v",rvec3_t(0,0,0),{}}).find("axis z"), std::string::npos);
    EXPECT_NE(why({"C2v",z,rvec3_t(0,0,0)}).find("axis x"), std::string::npos);
    EXPECT_EQ(why({"C2v",z,x}), "");
    EXPECT_EQ(why({"Cs", x,{}}), "") << "the mirror across x";
    EXPECT_THROW((void)SortingGroup::Detect({8,1}, {rvec3_t(0,0,0)}, 1e-4), std::invalid_argument);
}

//---------------------------------------------------------------------------------------
//  Which group: shapes whose symmetry the coordinates do not show at once.
//
static StructureSymmetryPtr GroupOf(const std::vector<SymPoint>& pts, double tol) {const auto [Z,R]=Lists(pts); return StructureSymmetry::Detect(Z, R, tol);}
static std::vector<SymPoint> Ring(int species, int n, double r, double z, double phase=0.0)
{
    std::vector<SymPoint> p;
    for (int k=0;k<n;k++) p.push_back({species, rvec3_t(r*cos(phase+2*π*k/n), r*sin(phase+2*π*k/n), z)});
    return p;
}
static std::vector<SymPoint> operator+(std::vector<SymPoint> a, const std::vector<SymPoint>& b) {a.insert(a.end(), b.begin(), b.end()); return a;}

//! Coordinates written to few decimals, read at a tolerance to match: whatever is found, the group used for the blocks is one whose
//! operations all hold, and a valid molecule is never refused.
TEST(SortingGroup, RoundedCoordinatesNeverRefuseAMolecule)
{
    const std::vector<SymPoint> sf6={{16,rvec3_t(0,0,0)}, {9,rvec3_t(1.561,0,0)}, {9,rvec3_t(-1.561,0,0)}, {9,rvec3_t(0,1.561,0)}, {9,rvec3_t(0,-1.561,0)},
                                     {9,rvec3_t(0,0,1.561)}, {9,rvec3_t(0,0,-1.561)}};
    const std::vector<SymPoint> nh3=std::vector<SymPoint>{{7,rvec3_t(0,0,0.1)}}+Ring(1,3,0.94,-0.27);
    const std::vector<SymPoint> benzene=Ring(6,6,1.39,0)+Ring(1,6,2.48,0);
    struct Case {const char* name; const std::vector<SymPoint>& pts; double decimals, tol;};
    for (const Case& c : {Case{"SF6",sf6,4,1e-4}, Case{"NH3",nh3,3,1e-2}, Case{"NH3",nh3,4,1e-3}, Case{"benzene",benzene,2,1e-2}, Case{"benzene",benzene,4,1e-4}})
        for (int turn=1;turn<=60;turn++)
        {
            const auto R=Op::Cn(rvec3_t(sin(1.0*turn),cos(2.7*turn),sin(5.1*turn)), 997, 16*turn).W;
            const double d=std::pow(10.0,c.decimals);
            std::vector<SymPoint> pts;
            for (const SymPoint& p : c.pts) {const rvec3_t r=R*p.r; pts.push_back({p.species, rvec3_t(std::round(r.x*d)/d, std::round(r.y*d)/d, std::round(r.z*d)/d)});}
            ASSERT_NO_THROW({
                const SortingGroup g=Detect(pts, c.tol);
                for (const rmat3_t& W : g.Symmetry()->Rotations()) EXPECT_TRUE(IsSymmetryOf({W, rvec3_t(0,0,0)}, pts, Centroid(pts), c.tol));
                const auto whole=GroupOf(pts, c.tol);   // or as much of it as the rounding leaves
                if (IsSortingGroup(whole->PointGroupName())) continue;
                const auto sorted=Stated({whole->PointGroupName(),{},{},2}, pts, c.tol);
                ASSERT_TRUE(sorted) << whole->PointGroupName() << ": " << sorted.Error();
                size_t n=0; const auto blocks=sorted.Value().Sort(SPD(pts));
                for (size_t b=0;b<blocks.NumBlocks();b++) n+=blocks.Columns(b).NumPartners()*blocks.Columns(b).NumFunctions();
                EXPECT_EQ(n, SeedList(SPD(pts)).NumFunctions()) << whole->PointGroupName();
            }) << c.name << " to " << c.decimals << " decimals at " << c.tol << ", turn " << turn;
        }
}

//! The blocks come from the operations found, so every group gets the largest of the eight that it holds -- the ones a list forgets too.
TEST(SortingGroup, EveryGroupGetsItsLargestPart)
{
    // A pinwheel: n arms, each an atom and a second one turned off the arm's plane of symmetry.
    auto pinwheel=[](int n, double z){ return Ring(6,n,2.0,z)+Ring(1,n,2.6,z,0.3); };
    struct Case {const char* symbol; const char* abelian; std::vector<SymPoint> pts;};
    const std::vector<Case> cases={
        {"D7h",  "C2v", Ring(6,7,2.0,0)},
        {"D8h",  "D2h", Ring(6,8,2.0,0)},
        {"D10h", "D2h", Ring(6,10,2.0,0)},
        {"C5h",  "Cs",  pinwheel(5,0)},
        {"C4h",  "C2h", pinwheel(4,0)},
        {"C3v",  "Cs",  Ring(6,3,2.0,0)+Ring(7,3,1.0,1.0)},
        {"C3",   "C1",  pinwheel(3,0)+Ring(8,1,0,1.5)},
        {"D3d",  "C2h", Ring(6,3,2.0,0.7)+Ring(6,3,2.0,-0.7,π)},
        {"D4d",  "C2v", Ring(6,4,2.0,0.7)+Ring(6,4,2.0,-0.7,π/4)},
        {"D3",   "C2",  Ring(6,3,2.0,0.7,0.2)+Ring(6,3,2.0,-0.7,-0.2)},
        {"D4",   "D2",  Ring(6,4,2.0,0.7,0.2)+Ring(6,4,2.0,-0.7,-0.2)},
        {"S4",   "C2",  Ring(6,2,2.0,0.7)+Ring(6,2,2.0,-0.7,π/2)+Ring(1,2,2.6,0.9,0.3)+Ring(1,2,2.6,-0.9,π/2+0.3)},
        {"Oh",   "D2h", {{9,rvec3_t(1,0,0)},{9,rvec3_t(-1,0,0)},{9,rvec3_t(0,1,0)},{9,rvec3_t(0,-1,0)},{9,rvec3_t(0,0,1)},{9,rvec3_t(0,0,-1)}}},
    };
    for (const Case& c : cases)
    {
        EXPECT_EQ(GroupOf(c.pts, 1e-6)->PointGroupName(), c.symbol);
        const SortingGroup g=Detect(c.pts, 1e-6);
        EXPECT_EQ(g.Name(), c.abelian) << c.symbol;
        EXPECT_LT(NotAGroupBy(g.Symmetry()->Rotations()), 1e-12) << c.symbol;
    }
    // Rings beyond the highest order looked for keep their blocks.
    for (const int n : {13, 14, 16}) EXPECT_EQ(Detect(Ring(6,n,3.0,0), 1e-6).Name(), n%2 ? "C2v" : "D2h") << n;
}

//! Carbon monoxide has a mirror plane through its axis, and a stated Cs without axes finds it.
TEST(SortingGroup, AStatedMirrorOfALinearMoleculeHoldsItsAxis)
{
    const std::vector<SymPoint> co={{6, rvec3_t(0,0,0)}, {8, rvec3_t(0,0,1.13)}};
    const auto g=Stated({"Cs",{},{}}, co, 1e-6);
    ASSERT_TRUE(g) << g.Error();
    EXPECT_EQ(g->Name(), "Cs");
    EXPECT_NEAR(g->AxisZ().z, 0.0, 1e-12) << "the normal of the mirror, across the molecule";
}

//! A ring of 122 atoms has 488 operations, more than the search holds.  What StructureSymmetry hands out is then the part that sorts the functions, not nothing.
TEST(SortingGroup, AGroupTooLargeForTheSearchStillGivesItsLargestPart)
{
    constexpr int n=122;
    const double radius=2.5*n/(2.0*π);
    std::vector<rvec3_t> R;
    for (int k=0;k<n;k++) R.push_back(rvec3_t(radius*std::cos(2.0*π*k/n), radius*std::sin(2.0*π*k/n), 0));
    const auto symmetry=StructureSymmetry::Detect(std::vector<int>(n,6), R, 1e-4);
    EXPECT_EQ(symmetry->PointGroupName(), "D2h");
    EXPECT_EQ(symmetry->NumOps(), 8u);
}
