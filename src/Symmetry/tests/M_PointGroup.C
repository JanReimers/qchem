// File: Symmetry/tests/M_PointGroup.C  The search for a molecule's operations, and the names of the groups.
#include <gtest/gtest.h>
#include <vector>
import qchem.Symmetry.Molecule.Internal.PointGroup;
import qchem.Symmetry.StructureSymmetry;
import qchem.Constants;   // π
import qchem.Symmetry.Molecule.SortingGroup;
using namespace qchem;

using namespace qchem::Symmetry;
using namespace qchem::Symmetry::Molecule;

//! The whole group of a molecule.
static StructureSymmetryPtr GroupOf(const std::vector<SymPoint>& pts, double tol)
{
    std::vector<int> species; std::vector<rvec3_t> places;
    for (const SymPoint& p : pts) {species.push_back(p.species); places.push_back(p.r);}
    return StructureSymmetry::Detect(species, places, tol);
}

//! The name of the largest group that sorts the functions of a molecule.
static std::string SortedBy(const std::vector<SymPoint>& pts, double tol)
{
    std::vector<int> species; std::vector<rvec3_t> places;
    for (const SymPoint& p : pts) {species.push_back(p.species); places.push_back(p.r);}
    return SortingGroup::Detect(species, places, tol).Name();
}

// Count axes of a given order.
static int CountOrder(const std::vector<RotationAxis>& a, int order)
{
    int n=0; for (const auto& ax : a) if (ax.order==order) ++n; return n;
}

// Water, C2v, lying in the yz-plane with its C2 axis along z.  (Geometry in arbitrary units;
// only the symmetry matters.)  The centroid is NOT at an atom, which exercises the
// origin-centering in IsSymmetryOf.
static std::vector<SymPoint> Water()
{
    return {
        {8, rvec3_t(0.0,  0.000,  0.117)},   // O on the C2 (z) axis
        {1, rvec3_t(0.0,  0.757, -0.467)},   // H
        {1, rvec3_t(0.0, -0.757, -0.467)},   // H
    };
}

TEST(PointGroup, Water_is_C2v)
{
    auto w = Water();
    rvec3_t o = Centroid(w);
    const double tol = 1e-6;
    rvec3_t x(1,0,0), y(0,1,0), z(0,0,1);

    // The four C2v operations { E, C2(z), sigma_v(xz), sigma_v'(yz) } are symmetries.
    EXPECT_TRUE(IsSymmetryOf(Op::E(),      w, o, tol));
    EXPECT_TRUE(IsSymmetryOf(Op::Cn(z,2),  w, o, tol)); // C2 about z
    EXPECT_TRUE(IsSymmetryOf(Op::Sigma(y), w, o, tol)); // sigma(xz), normal along y
    EXPECT_TRUE(IsSymmetryOf(Op::Sigma(x), w, o, tol)); // sigma(yz), normal along x

    // Operations water does NOT have.
    EXPECT_FALSE(IsSymmetryOf(Op::Inversion(), w, o, tol)); // no inversion centre
    EXPECT_FALSE(IsSymmetryOf(Op::Cn(z,3),     w, o, tol)); // no C3
    EXPECT_FALSE(IsSymmetryOf(Op::Cn(x,2),     w, o, tol)); // no C2 perpendicular to z
    EXPECT_FALSE(IsSymmetryOf(Op::Sigma(z),    w, o, tol)); // no sigma_h (xy plane)
}

// --- Proper rotation-axis finder (stage 1b-2a) ---------------------------------------

static std::vector<SymPoint> Benzene()  // D6h, ring in the xy-plane, C6 axis = z
{
    std::vector<SymPoint> b;
    const double Rc=1.39, Rh=2.47;
    for (int k=0;k<6;k++)
    {
        double a = k*π/3.0;                          // 60 degrees apart
        b.push_back({6, rvec3_t(Rc*cos(a), Rc*sin(a), 0.0)});
        b.push_back({1, rvec3_t(Rh*cos(a), Rh*sin(a), 0.0)});
    }
    return b;
}

TEST(PointGroup, Axes_water)
{
    auto w = Water();
    auto ax = DetectRotationAxes(w, Centroid(w), 1e-6);
    EXPECT_EQ(ax.size(), 1u);
    EXPECT_EQ(ax[0].order, 2);
}

TEST(PointGroup, Axes_ammonia_single_C3)
{
    const double c=cos(2.0*π/3.0), s=sin(2.0*π/3.0), rho=0.94;
    std::vector<SymPoint> nh3 = {
        {7, rvec3_t(0.0, 0.0, 0.10)},
        {1, rvec3_t(rho,   0.0,   -0.30)},
        {1, rvec3_t(rho*c, rho*s, -0.30)},
        {1, rvec3_t(rho*c,-rho*s, -0.30)},
    };
    auto ax = DetectRotationAxes(nh3, Centroid(nh3), 1e-6);
    EXPECT_EQ(ax.size(), 1u);     // C3v has only the one C3 axis (no perpendicular C2)
    EXPECT_EQ(ax[0].order, 3);
}

TEST(PointGroup, Axes_benzene_D6h)
{
    auto b = Benzene();
    auto ax = DetectRotationAxes(b, Centroid(b), 1e-6);
    EXPECT_EQ(ax[0].order, 6);          // principal axis C6
    EXPECT_EQ(CountOrder(ax, 6), 1);
    EXPECT_EQ(CountOrder(ax, 2), 6);    // six C2 axes perpendicular to C6
    EXPECT_EQ(ax.size(), 7u);
}

TEST(PointGroup, Axes_methane_Td)
{
    std::vector<SymPoint> ch4 = {
        {6, rvec3_t( 0, 0, 0)},
        {1, rvec3_t( 1, 1, 1)},
        {1, rvec3_t( 1,-1,-1)},
        {1, rvec3_t(-1, 1,-1)},
        {1, rvec3_t(-1,-1, 1)},
    };
    auto ax = DetectRotationAxes(ch4, Centroid(ch4), 1e-6);
    EXPECT_EQ(CountOrder(ax, 3), 4);    // four C3 axes through the C-H bonds
    EXPECT_EQ(CountOrder(ax, 2), 3);    // three C2 axes through opposite H-H edge midpoints
    EXPECT_EQ(ax.size(), 7u);
}

// --- Mirror planes / inversion / improper axes inventory (stage 1b-2b) ---------------

static std::vector<SymPoint> Ammonia()
{
    const double c=cos(2.0*π/3.0), s=sin(2.0*π/3.0), rho=0.94;
    return {
        {7, rvec3_t(0.0, 0.0, 0.10)},
        {1, rvec3_t(rho,   0.0,   -0.30)},
        {1, rvec3_t(rho*c, rho*s, -0.30)},
        {1, rvec3_t(rho*c,-rho*s, -0.30)},
    };
}
static std::vector<SymPoint> Methane()
{
    return {
        {6, rvec3_t( 0, 0, 0)},
        {1, rvec3_t( 1, 1, 1)}, {1, rvec3_t( 1,-1,-1)},
        {1, rvec3_t(-1, 1,-1)}, {1, rvec3_t(-1,-1, 1)},
    };
}

TEST(PointGroup, Inventory_water_C2v)
{
    auto w = Water(); rvec3_t o = Centroid(w);
    EXPECT_EQ(DetectMirrorPlanes(w,o,1e-6).size(), 2u);   // 2 sigma_v
    EXPECT_FALSE(IsSymmetryOf(Op::Inversion(),w,o,1e-6));
    EXPECT_EQ(DetectImproperAxes(w,o,1e-6).size(), 0u);
}

TEST(PointGroup, Inventory_ammonia_C3v)
{
    auto a = Ammonia(); rvec3_t o = Centroid(a);
    EXPECT_EQ(DetectMirrorPlanes(a,o,1e-6).size(), 3u);   // 3 sigma_v
    EXPECT_FALSE(IsSymmetryOf(Op::Inversion(),a,o,1e-6));
    EXPECT_EQ(DetectImproperAxes(a,o,1e-6).size(), 0u);
}

TEST(PointGroup, Inventory_benzene_D6h)
{
    auto b = Benzene(); rvec3_t o = Centroid(b);
    EXPECT_EQ(DetectMirrorPlanes(b,o,1e-6).size(), 7u);   // sigma_h + 3 sigma_v + 3 sigma_d
    EXPECT_TRUE(IsSymmetryOf(Op::Inversion(),b,o,1e-6));
    auto s = DetectImproperAxes(b,o,1e-6);
    EXPECT_EQ(s.size(), 1u);                            // S6 along the C6 axis
    EXPECT_EQ(s[0].order, 6);
}

TEST(PointGroup, Inventory_methane_Td)
{
    auto m = Methane(); rvec3_t o = Centroid(m);
    EXPECT_EQ(DetectMirrorPlanes(m,o,1e-6).size(), 6u);   // 6 sigma_d
    EXPECT_FALSE(IsSymmetryOf(Op::Inversion(),m,o,1e-6));
    auto s = DetectImproperAxes(m,o,1e-6);
    EXPECT_EQ(s.size(), 3u);                            // 3 S4 axes
    EXPECT_EQ(s[0].order, 4);
}

// --- The name of the whole group, how many operations it has, and its abelian part ---

TEST(PointGroup, TheNamesOfTheUsualMolecules)
{
    const std::vector<SymPoint> co2={{6, rvec3_t(0,0,0)}, {8, rvec3_t(0,0,1.16)}, {8, rvec3_t(0,0,-1.16)}};
    // Four equal atoms at the corners of a rectangle, and three different ones in the plane y=0.
    const std::vector<SymPoint> rectangle={{5, rvec3_t(1.5,1,0)}, {5, rvec3_t(-1.5,1,0)}, {5, rvec3_t(-1.5,-1,0)}, {5, rvec3_t(1.5,-1,0)}};
    const std::vector<SymPoint> scalene={{8, rvec3_t(0,0,0)}, {1, rvec3_t(1,0,0)}, {6, rvec3_t(0,0,1)}};
    struct Case {const char* symbol; size_t numOps; const char* abelian; std::vector<SymPoint> pts;};
    for (const Case& c : {Case{"C2v",4,"C2v",Water()}, Case{"C3v",6,"Cs",Ammonia()}, Case{"D6h",24,"D2h",Benzene()}, Case{"Td",24,"C2v",Methane()},
                          Case{"D∞h",8,"D2h",co2}, Case{"D2h",8,"D2h",rectangle}, Case{"Cs",2,"Cs",scalene}})
    {
        const auto g=GroupOf(c.pts, 1e-6);
        EXPECT_EQ(g->PointGroupName(), c.symbol);
        EXPECT_EQ(g->NumOps(), c.numOps) << c.symbol;
        EXPECT_EQ(SortedBy(c.pts, 1e-6), c.abelian) << c.symbol;
    }
}

TEST(PointGroup, SymOp_basics)
{
    rvec3_t z(0,0,1);
    EXPECT_GT(Determinant(Op::Cn(z,2).W), 0.0);       // proper
    EXPECT_LT(Determinant(Op::Sigma(z).W), 0.0);      // improper
    EXPECT_LT(Determinant(Op::Inversion().W), 0.0);

    // C2 about z maps (x,y,z) -> (-x,-y,z).
    rvec3_t r(1.0, 2.0, 3.0);
    rvec3_t Rr = Op::Cn(z,2).W*r;
    EXPECT_NEAR(Rr.x, -1.0, 1e-12);
    EXPECT_NEAR(Rr.y, -2.0, 1e-12);
    EXPECT_NEAR(Rr.z,  3.0, 1e-12);
}

// V-SYM-ONE-SYMOP: the named point operations are factories of the one SymOp {W|0} (step 1 gated them BIT FOR BIT
// against the retired Molecule::SymOp), and a point op that carries a translation is refused.
TEST(PointGroup, ThePointOpFactoriesBuildTranslationFreeOpsAndRefuseATranslatedOne)
{
    for (const SymOp& g : {Op::E(), Op::Inversion(), Op::Cn(rvec3_t(0.3,-1.1,0.7),3), Op::Sigma(rvec3_t(1,0,0)), Op::Sn(rvec3_t(0,0,1),4)})
    {
        EXPECT_EQ(g.tau*g.tau, 0.0);
        EXPECT_EQ(g.sigma, SpinAction::None);
    }
    const SymOp c2=Op::Cn(rvec3_t(0,0,1),2);
    const std::vector<SymPoint> pts{{1, rvec3_t(1,0,0)}, {1, rvec3_t(-1,0,0)}};
    EXPECT_TRUE(IsSymmetryOf(c2, pts, rvec3_t(0,0,0), 1e-9));
    SymOp shifted=c2; shifted.tau=rvec3_t(0.5,0,0);
    EXPECT_THROW(IsSymmetryOf(shifted, pts, rvec3_t(0,0,0), 1e-9), std::invalid_argument);
}

//---------------------------------------------------------------------------------------
//  Shapes whose symmetry the coordinates do not show at once.
//
static std::vector<SymPoint> Ring(int species, int n, double r, double z, double phase=0.0)
{
    std::vector<SymPoint> p;
    for (int k=0;k<n;k++) p.push_back({species, rvec3_t(r*cos(phase+2*π*k/n), r*sin(phase+2*π*k/n), z)});
    return p;
}
static std::vector<SymPoint> operator+(std::vector<SymPoint> a, const std::vector<SymPoint>& b) {a.insert(a.end(), b.begin(), b.end()); return a;}

//! Linear means every atom ON the axis.  A long chain with a methyl group at its end has one small moment of inertia and is not linear.
TEST(PointGroup, ALongRodWithAMethylGroupIsNotLinear)
{
    std::vector<SymPoint> p={{53, rvec3_t(0,0,-2.1)}};
    for (int k=0;k<9;k++) p.push_back({6, rvec3_t(0,0,1.3*k)});
    p=p+Ring(1,3,1.03,1.3*8+0.36);
    EXPECT_FALSE(DetectLine(p, Centroid(p), 1e-4));
    EXPECT_EQ(GroupOf(p, 1e-4)->PointGroupName(), "C3v");
    EXPECT_EQ(SortedBy(p, 1e-4), "Cs");
    // Off the axis by less than the tolerance is on it.
    const std::vector<SymPoint> co={{6, rvec3_t(0,0,0)}, {8, rvec3_t(1e-5,0,1.13)}, {8, rvec3_t(0,-1e-5,-1.13)}};
    EXPECT_EQ(GroupOf(co, 1e-4)->PointGroupName(), "D∞h");
    // And one bent by more is bent, whatever its moments say.
    const std::vector<SymPoint> bent={{6, rvec3_t(0,0,0)}, {8, rvec3_t(0.01,0,1.13)}, {8, rvec3_t(0.01,0,-1.13)}};
    EXPECT_EQ(GroupOf(bent, 1e-4)->PointGroupName(), "C2v");
    EXPECT_EQ(SortedBy(bent, 1e-4), "C2v");
}

//! A three-fold axis with no atom on it: the four of a hexa-aqua complex (Th) and the five-fold ones of a buckyball's icosahedron.
TEST(PointGroup, HighOrderAxesWithNoAtomOnThem)
{
    std::vector<SymPoint> aqua={{12, rvec3_t(0,0,0)}};
    for (int a=0;a<3;a++)
        for (int s : {1,-1})
        {
            auto at=[&](double along, double side){ double v[3]={0,0,0}; v[a]=s*along; v[(a+1)%3]=side; return rvec3_t(v[0],v[1],v[2]); };
            aqua.push_back({8, at(2.1,0)}); aqua.push_back({1, at(2.7,0.77)}); aqua.push_back({1, at(2.7,-0.77)});
        }
    const auto th=GroupOf(aqua, 1e-4);
    EXPECT_EQ(th->PointGroupName(), "Th"); EXPECT_EQ(th->NumOps(), 24u); EXPECT_EQ(SortedBy(aqua, 1e-4), "D2h");
    // Truncated icosahedron: the even permutations of (0,±1,±3φ), (±1,±(2+φ),±2φ), (±φ,±2,±(2φ+1)).
    const double f=(1+std::sqrt(5.0))/2;
    std::vector<SymPoint> c60;
    for (const rvec3_t v : {rvec3_t(0,1,3*f), rvec3_t(1,2+f,2*f), rvec3_t(f,2,2*f+1)})
        for (int s=0;s<8;s++)
        {
            if (v.x==0.0 && (s&1)) continue;
            const rvec3_t w((s&1)?-v.x:v.x, (s&2)?-v.y:v.y, (s&4)?-v.z:v.z);
            c60.push_back({6, w}); c60.push_back({6, rvec3_t(w.y,w.z,w.x)}); c60.push_back({6, rvec3_t(w.z,w.x,w.y)});
        }
    ASSERT_EQ(c60.size(), 60u);
    const auto ih=GroupOf(c60, 1e-4);
    EXPECT_EQ(ih->PointGroupName(), "Ih"); EXPECT_EQ(ih->NumOps(), 120u); EXPECT_EQ(SortedBy(c60, 1e-4), "D2h");
}

