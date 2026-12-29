// File: UnitTests/M_PointGroup.C  Point-group symmetry primitives (stage 1a).
#include <gtest/gtest.h>
#include <vector>
import qchem.Symmetry.Molecule.PointGroup;
import qchem.Constants;   // π
import qchem.Symmetry.Molecule.AbelianGroup;   // BuildAbelianGroup (stage 3a-ii)
using namespace qchem;

using namespace qchem::Symmetry;
using namespace qchem::Symmetry::Molecule;

// Are the operations of g closed under multiplication (a genuine group)?
static bool GroupIsClosed(const AbelianGroup& g)
{
    auto eq = [](const Matrix3D<double>& a, const Matrix3D<double>& b)
    {
        for (int i=0;i<3;i++) for (int j=0;j<3;j++)
            if (fabs(a(i,j)-b(i,j)) > 1e-9) return false;
        return true;
    };
    for (const auto& a : g.ops) for (const auto& b : g.ops)
    {
        Matrix3D<double> p = a.W*b.W;
        bool found=false;
        for (const auto& c : g.ops) if (eq(p, c.W)) { found=true; break; }
        if (!found) return false;
    }
    return true;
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

// --- Molecular-top classification (stage 1b-1) ---------------------------------------

static double AxisAlongZ(const PrincipalAxes& pa)            // |unique axis . z|, ~1 if along z
{
    rvec3_t z(0,0,1);
    return fabs(pa.axis[pa.uniqueAxis] * z);
}

TEST(PointGroup, Top_water_asymmetric)
{
    auto w = Water();
    PrincipalAxes pa = ClassifyTop(w, Centroid(w), 1e-6);
    EXPECT_EQ(pa.top, TopType::Asymmetric);
}

TEST(PointGroup, Top_ammonia_symmetric_axis_z)
{
    // NH3, C3 axis along z: N near the apex, 3 H in a lower plane 120 deg apart.
    const double c=cos(2.0*π/3.0), s=sin(2.0*π/3.0), rho=0.94;
    std::vector<SymPoint> nh3 = {
        {7, rvec3_t(0.0, 0.0, 0.10)},
        {1, rvec3_t(rho,        0.0,        -0.30)},
        {1, rvec3_t(rho*c,      rho*s,      -0.30)},
        {1, rvec3_t(rho*c,     -rho*s,      -0.30)},
    };
    PrincipalAxes pa = ClassifyTop(nh3, Centroid(nh3), 1e-6);
    EXPECT_EQ(pa.top, TopType::Symmetric);
    EXPECT_NEAR(AxisAlongZ(pa), 1.0, 1e-3);   // unique (C3) axis lies along z
}

TEST(PointGroup, Top_methane_spherical)
{
    // CH4, tetrahedral H at alternate cube corners.
    std::vector<SymPoint> ch4 = {
        {6, rvec3_t( 0, 0, 0)},
        {1, rvec3_t( 1, 1, 1)},
        {1, rvec3_t( 1,-1,-1)},
        {1, rvec3_t(-1, 1,-1)},
        {1, rvec3_t(-1,-1, 1)},
    };
    PrincipalAxes pa = ClassifyTop(ch4, Centroid(ch4), 1e-6);
    EXPECT_EQ(pa.top, TopType::Spherical);
}

TEST(PointGroup, Top_co2_linear_axis_z)
{
    // CO2 on the z-axis.
    std::vector<SymPoint> co2 = {
        {6, rvec3_t(0,0, 0.00)},
        {8, rvec3_t(0,0, 1.16)},
        {8, rvec3_t(0,0,-1.16)},
    };
    PrincipalAxes pa = ClassifyTop(co2, Centroid(co2), 1e-6);
    EXPECT_EQ(pa.top, TopType::Linear);
    EXPECT_NEAR(AxisAlongZ(pa), 1.0, 1e-6);   // C_inf axis = z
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

// An OBLATE symmetric top (two equal small moments, the unique axis the largest): benzene, C6 along z.  qcMath review M10 moved the
// ascending sort into SymEigen3; this and the prolate NH3 case above pin that the classification and unique axis did not move.
TEST(PointGroup, Top_benzene_oblate_axis_z)
{
    auto b = Benzene();
    PrincipalAxes pa = ClassifyTop(b, Centroid(b), 1e-6);
    EXPECT_EQ(pa.top, TopType::Symmetric);
    EXPECT_EQ(pa.uniqueAxis, 2) << "oblate: m0 = m1 < m2";
    EXPECT_NEAR(AxisAlongZ(pa), 1.0, 1e-12);
    EXPECT_LE(pa.moment[0], pa.moment[1]);
    EXPECT_LE(pa.moment[1], pa.moment[2]);
}

TEST(PointGroup, Axes_water)
{
    auto w = Water();
    auto ax = FindRotationAxes(w, Centroid(w), 1e-6);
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
    auto ax = FindRotationAxes(nh3, Centroid(nh3), 1e-6);
    EXPECT_EQ(ax.size(), 1u);     // C3v has only the one C3 axis (no perpendicular C2)
    EXPECT_EQ(ax[0].order, 3);
}

TEST(PointGroup, Axes_benzene_D6h)
{
    auto b = Benzene();
    auto ax = FindRotationAxes(b, Centroid(b), 1e-6);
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
    auto ax = FindRotationAxes(ch4, Centroid(ch4), 1e-6);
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
    EXPECT_EQ(FindMirrorPlanes(w,o,1e-6).size(), 2u);   // 2 sigma_v
    EXPECT_FALSE(HasInversion(w,o,1e-6));
    EXPECT_EQ(FindImproperAxes(w,o,1e-6).size(), 0u);
}

TEST(PointGroup, Inventory_ammonia_C3v)
{
    auto a = Ammonia(); rvec3_t o = Centroid(a);
    EXPECT_EQ(FindMirrorPlanes(a,o,1e-6).size(), 3u);   // 3 sigma_v
    EXPECT_FALSE(HasInversion(a,o,1e-6));
    EXPECT_EQ(FindImproperAxes(a,o,1e-6).size(), 0u);
}

TEST(PointGroup, Inventory_benzene_D6h)
{
    auto b = Benzene(); rvec3_t o = Centroid(b);
    EXPECT_EQ(FindMirrorPlanes(b,o,1e-6).size(), 7u);   // sigma_h + 3 sigma_v + 3 sigma_d
    EXPECT_TRUE(HasInversion(b,o,1e-6));
    auto s = FindImproperAxes(b,o,1e-6);
    EXPECT_EQ(s.size(), 1u);                            // S6 along the C6 axis
    EXPECT_EQ(s[0].order, 6);
}

TEST(PointGroup, Inventory_methane_Td)
{
    auto m = Methane(); rvec3_t o = Centroid(m);
    EXPECT_EQ(FindMirrorPlanes(m,o,1e-6).size(), 6u);   // 6 sigma_d
    EXPECT_FALSE(HasInversion(m,o,1e-6));
    auto s = FindImproperAxes(m,o,1e-6);
    EXPECT_EQ(s.size(), 3u);                            // 3 S4 axes
    EXPECT_EQ(s[0].order, 4);
}

// --- Full detection + Schoenflies symbol + abelian descent (stage 1b-2c) -------------

TEST(PointGroup, Detect_water_C2v)
{
    auto g = DetectPointGroup(Water(), 1e-6);
    EXPECT_EQ(g.symbol, "C2v");
    EXPECT_EQ(g.abelian, "C2v");
    EXPECT_EQ(g.order, 4);
    EXPECT_EQ(g.principalOrder, 2);
}

TEST(PointGroup, Detect_ammonia_C3v)
{
    auto g = DetectPointGroup(Ammonia(), 1e-6);
    EXPECT_EQ(g.symbol, "C3v");
    EXPECT_EQ(g.abelian, "Cs");       // C3 has no real abelian subgroup beyond a mirror
    EXPECT_EQ(g.order, 6);
}

TEST(PointGroup, Detect_benzene_D6h)
{
    auto g = DetectPointGroup(Benzene(), 1e-6);
    EXPECT_EQ(g.symbol, "D6h");
    EXPECT_EQ(g.abelian, "D2h");
    EXPECT_EQ(g.order, 24);
    EXPECT_TRUE(g.hasInversion);
    EXPECT_EQ(g.nC2perp, 6);
}

TEST(PointGroup, Detect_methane_Td)
{
    auto g = DetectPointGroup(Methane(), 1e-6);
    EXPECT_EQ(g.symbol, "Td");
    EXPECT_EQ(g.abelian, "C2v");
    EXPECT_EQ(g.order, 24);
    EXPECT_FALSE(g.hasInversion);
}

TEST(PointGroup, Detect_co2_Dinfh)
{
    std::vector<SymPoint> co2 = {
        {6, rvec3_t(0,0, 0.00)}, {8, rvec3_t(0,0, 1.16)}, {8, rvec3_t(0,0,-1.16)},
    };
    auto g = DetectPointGroup(co2, 1e-6);
    EXPECT_EQ(g.symbol, "D∞h");
    EXPECT_EQ(g.abelian, "D2h");
    EXPECT_EQ(g.top, TopType::Linear);
}

TEST(PointGroup, Detect_rectangle_D2h)
{
    // Four identical atoms at the corners of a (non-square) rectangle in the xy-plane.
    std::vector<SymPoint> rect = {
        {5, rvec3_t( 1.5,  1.0, 0)}, {5, rvec3_t(-1.5,  1.0, 0)},
        {5, rvec3_t(-1.5, -1.0, 0)}, {5, rvec3_t( 1.5, -1.0, 0)},
    };
    auto g = DetectPointGroup(rect, 1e-6);
    EXPECT_EQ(g.symbol, "D2h");
    EXPECT_EQ(g.abelian, "D2h");
    EXPECT_EQ(g.order, 8);
    EXPECT_TRUE(g.hasInversion);
}

TEST(PointGroup, Detect_scalene_planar_Cs)
{
    // Three distinct atoms all in the y=0 plane and no other symmetry -> Cs.
    std::vector<SymPoint> cs = {
        {8, rvec3_t(0,0,0)}, {1, rvec3_t(1,0,0)}, {6, rvec3_t(0,0,1)},
    };
    auto g = DetectPointGroup(cs, 1e-6);
    EXPECT_EQ(g.symbol, "Cs");
    EXPECT_EQ(g.abelian, "Cs");
    EXPECT_EQ(g.order, 2);
    EXPECT_EQ(g.nSigma, 1);
}

// --- Concrete abelian group operations (stage 3a-ii) ---------------------------------

TEST(AbelianGroup, water_C2v)
{
    auto g = BuildAbelianGroup(Water(), 1e-6);
    EXPECT_EQ(g.table.symbol, "C2v");
    EXPECT_EQ(g.ops.size(), 4u);
    EXPECT_TRUE(GroupIsClosed(g));
}

TEST(AbelianGroup, ammonia_Cs)
{
    auto g = BuildAbelianGroup(Ammonia(), 1e-6);
    EXPECT_EQ(g.table.symbol, "Cs");
    EXPECT_EQ(g.ops.size(), 2u);
    EXPECT_TRUE(GroupIsClosed(g));
}

TEST(AbelianGroup, benzene_D2h)
{
    auto g = BuildAbelianGroup(Benzene(), 1e-6);
    EXPECT_EQ(g.table.symbol, "D2h");
    EXPECT_EQ(g.ops.size(), 8u);
    EXPECT_TRUE(GroupIsClosed(g));
}

TEST(AbelianGroup, methane_C2v_from_cubic)
{
    // Td descends to C2v: ez must be a C2 axis (not a C3), verified by group closure.
    auto g = BuildAbelianGroup(Methane(), 1e-6);
    EXPECT_EQ(g.table.symbol, "C2v");
    EXPECT_EQ(g.ops.size(), 4u);
    EXPECT_TRUE(GroupIsClosed(g));
}

TEST(AbelianGroup, co2_D2h_from_linear)
{
    std::vector<SymPoint> co2 = {
        {6, rvec3_t(0,0, 0.00)}, {8, rvec3_t(0,0, 1.16)}, {8, rvec3_t(0,0,-1.16)},
    };
    auto g = BuildAbelianGroup(co2, 1e-6);
    EXPECT_EQ(g.table.symbol, "D2h");
    EXPECT_EQ(g.ops.size(), 8u);
    EXPECT_TRUE(GroupIsClosed(g));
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
    const PointGroup pg=DetectPointGroup(p, 1e-4);
    EXPECT_EQ(pg.symbol, "C3v");
    EXPECT_EQ(BuildAbelianGroup(p, 1e-4).table.symbol, "Cs");
    // Off the axis by less than the tolerance is on it.
    const std::vector<SymPoint> co={{6, rvec3_t(0,0,0)}, {8, rvec3_t(1e-5,0,1.13)}, {8, rvec3_t(0,-1e-5,-1.13)}};
    EXPECT_EQ(DetectPointGroup(co, 1e-4).symbol, "D∞h");
    // And one bent by more is bent, whatever its moments say.
    const std::vector<SymPoint> bent={{6, rvec3_t(0,0,0)}, {8, rvec3_t(0.01,0,1.13)}, {8, rvec3_t(0.01,0,-1.13)}};
    EXPECT_EQ(DetectPointGroup(bent, 1e-4).symbol, "C2v");
    EXPECT_EQ(BuildAbelianGroup(bent, 1e-4).table.symbol, "C2v");
}

TEST(AbelianGroup, AStatedAxisOfNoLengthIsRefusedByName)
{
    EXPECT_NE(WhyNotSubgroup(Water(), 1e-4, {"C2v", rvec3_t(0,0,0), {}}).find("axis z"), std::string::npos);
    EXPECT_NE(WhyNotSubgroup(Water(), 1e-4, {"C2v", rvec3_t(0,0,1), rvec3_t(0,0,0)}).find("axis x"), std::string::npos);
}

//! Coordinates written to few decimals, read at a tolerance to match: whatever is found, the group used for the blocks is one whose
//! operations all hold, and a valid molecule is never refused.
TEST(AbelianGroup, RoundedCoordinatesNeverRefuseAMolecule)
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
                const AbelianGroup g=BuildAbelianGroup(pts, c.tol);
                for (const auto& op : g.ops) EXPECT_TRUE(IsSymmetryOf(op, pts, Centroid(pts), c.tol));
                EXPECT_EQ(DetectPointGroup(pts, c.tol).abelian, g.table.symbol) << "the name and the operations are one choice";
            }) << c.name << " to " << c.decimals << " decimals at " << c.tol << ", turn " << turn;
        }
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
    const PointGroup th=DetectPointGroup(aqua, 1e-4);
    EXPECT_EQ(th.symbol, "Th"); EXPECT_EQ(th.order, 24); EXPECT_EQ(th.abelian, "D2h");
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
    const PointGroup ih=DetectPointGroup(c60, 1e-4);
    EXPECT_EQ(ih.symbol, "Ih"); EXPECT_EQ(ih.order, 120); EXPECT_EQ(ih.abelian, "D2h");
}

//! The blocks come from the operations found, so every group gets the largest of the eight that it holds -- the ones a list forgets too.
TEST(AbelianGroup, EveryGroupGetsItsLargestAbelianSubgroup)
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
        const PointGroup pg=DetectPointGroup(c.pts, 1e-6);
        EXPECT_EQ(pg.symbol, c.symbol);
        EXPECT_EQ(pg.abelian, c.abelian) << c.symbol;
        const AbelianGroup g=BuildAbelianGroup(c.pts, 1e-6);
        EXPECT_EQ(g.table.symbol, c.abelian) << c.symbol;
        EXPECT_TRUE(GroupIsClosed(g)) << c.symbol;
    }
    // Rings beyond the highest order looked for keep their blocks.
    for (const int n : {13, 14, 16}) EXPECT_EQ(BuildAbelianGroup(Ring(6,n,3.0,0), 1e-6).table.symbol, n%2 ? "C2v" : "D2h") << n;
}

//! Carbon monoxide has a mirror plane through its axis, and a stated Cs without axes finds it.
TEST(AbelianGroup, AStatedMirrorOfALinearMoleculeHoldsItsAxis)
{
    const std::vector<SymPoint> co={{6, rvec3_t(0,0,0)}, {8, rvec3_t(0,0,1.13)}};
    EXPECT_EQ(WhyNotSubgroup(co, 1e-6, {"Cs"}), "");
    EXPECT_EQ(BuildAbelianGroup(co, 1e-6, AbelianChoice{"Cs"}).table.symbol, "Cs");
}
