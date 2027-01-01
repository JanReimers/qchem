// File: Symmetry/tests/SymmetryAxesUT.C  A molecule's axes from inexact operations and exact atoms, and the refusals.
//
// Each molecule is written down on its own axes, then turned by Q and moved: the axes it must give back are the columns of Q.  The operations are turned by a further 1e-5, as
// a search with a tolerance could leave them.
#include <gtest/gtest.h>
#include <cmath>
#include <string>
#include <vector>
import qchem.Symmetry.Molecule.SymmetryAxes;
import qchem.Symmetry.Molecule.Internal.PointGroup;   // SymPoint, Centroid
import qchem.Vector3D;

using namespace qchem;
using namespace qchem::Symmetry::Molecule;
using Symmetry::SymOp;

namespace
{
using Mat=Matrix3D<double>;
Mat Diag(double a, double b, double c) {return Mat(a,0,0, 0,b,0, 0,0,c);}
double Max(const Mat& a, const Mat& b) {double d=0; for (int i=0;i<3;i++) for (int j=0;j<3;j++) d=std::max(d,std::abs(a(i,j)-b(i,j))); return d;}
rvec3_t Column(const Mat& m, int j) {return rvec3_t(m(0,j), m(1,j), m(2,j));}
Mat Turn(const rvec3_t& axis, double angle)
{
    const rvec3_t n=axis/norm(axis);
    const double c=std::cos(angle), s=std::sin(angle), t=1.0-c;
    return Mat(t*n.x*n.x+c, t*n.x*n.y-s*n.z, t*n.x*n.z+s*n.y,  t*n.x*n.y+s*n.z, t*n.y*n.y+c, t*n.y*n.z-s*n.x,  t*n.x*n.z-s*n.y, t*n.y*n.z+s*n.x, t*n.z*n.z+c);
}
const Mat kE=Diag(1,1,1), kQ=Turn(rvec3_t(0.3,-0.7,0.5), 0.4);   // small enough that each axis stays nearest to its own of x, y, z
const rvec3_t kShift(1.0,-2.0,0.5);

std::vector<SymPoint> Placed(std::vector<SymPoint> own, const Mat& Q, const rvec3_t& shift) {for (auto& p : own) p.r=Q*p.r+shift; return own;}
std::vector<SymOp>    Turned(const std::vector<Mat>& W, const Mat& Q) {std::vector<SymOp> ops; for (const Mat& w : W) ops.push_back({Q*w*Transpose(Q), rvec3_t(0,0,0)}); return ops;}

const std::vector<Mat> kC2v{kE, Diag(-1,-1,1), Diag(-1,1,1), Diag(1,-1,1)}, kCs{kE, Diag(-1,1,1)};
std::vector<Mat> D2h() {std::vector<Mat> W; for (double a : {1.0,-1.0}) for (double b : {1.0,-1.0}) for (double c : {1.0,-1.0}) W.push_back(Diag(a,b,c)); return W;}
const std::vector<SymPoint> kWater{{8,{0,0,0.12}}, {1,{0,1.43,-0.98}}, {1,{0,-1.43,-0.98}}};
const std::vector<SymPoint> kEthylene{{6,{0,0,1.26}}, {6,{0,0,-1.26}}, {1,{0,1.75,2.33}}, {1,{0,-1.75,2.33}}, {1,{0,1.75,-2.33}}, {1,{0,-1.75,-2.33}}};
const std::vector<SymPoint> kSF6{{16,{0,0,0}}, {9,{2.96,0,0}}, {9,{-2.96,0,0}}, {9,{0,2.96,0}}, {9,{0,-2.96,0}}, {9,{0,0,2.96}}, {9,{0,0,-2.96}}};

//! By the operations, or by the group.
template <class G> SymmetryAxes::Detected Detect(const std::vector<SymPoint>& pts, const G& group)
{
    std::vector<int> species; std::vector<rvec3_t> places;
    for (const SymPoint& p : pts) {species.push_back(p.species); places.push_back(p.r);}
    return SymmetryAxes::Detect(species, places, group);
}
SymmetryAxes Axes(const std::vector<SymPoint>& pts, const std::vector<SymOp>& ops)
{
    auto found=Detect(pts, ops);
    if (!found) throw std::runtime_error(found.Error());
    return found.TakeValue();
}
}

TEST(SymmetryAxes, TheAtomsMakeInexactOperationsExact)
{
    struct Case {std::string name; std::vector<SymPoint> own; std::vector<Mat> W;};
    // Water and ethylene are flat: the axis across the plane comes from its normal.
    for (const Case& c : {Case{"water", kWater, kC2v}, Case{"ethylene", kEthylene, D2h()}, Case{"SF6", kSF6, D2h()}})
    {
        const auto pts=Placed(c.own, kQ, kShift);
        const rvec3_t centre=Centroid(pts);
        const auto rough=Turned(c.W, Turn(rvec3_t(1,2,-1), 1e-5)*kQ);
        const SymmetryAxes axes=Axes(pts, rough);
        EXPECT_LT(Max(axes.Axes(), kQ), 1e-14) << c.name;
        EXPECT_LT(axes.LargestMiss(), 1e-14) << c.name;
        ASSERT_EQ(axes.Ops().size(), c.W.size()) << c.name;
        for (size_t k=0; k<c.W.size(); k++)
        {
            const SymOp& op=axes.Ops()[k];
            EXPECT_GT(Max(rough[k].W, kQ*c.W[k]*Transpose(kQ)), k==0 || c.W[k](0,0)*c.W[k](1,1)*c.W[k](2,2)==-1 ? -1.0 : 1e-7) << "the test needs inexact operations";
            EXPECT_LT(Max(axes.Signs(k), c.W[k]), 1e-300) << c.name << ": exact signs, in the order given";
            EXPECT_LT(Max(op.W, kQ*c.W[k]*Transpose(kQ)), 1e-14) << c.name << " op " << k;
            EXPECT_LT(norm(op.W*centre+op.tau-centre), 1e-14) << c.name << ": the centre stays in place";
        }
    }
    EXPECT_EQ(Axes(Placed(kWater, kQ, kShift), Turned(kC2v, kQ)).Symmetry()->RepresentativeOf(2), 1u) << "the two H atoms";
}

//! Where nothing fixes an axis it stays near x, y, z, and a molecule lined up with them gets exactly them.
TEST(SymmetryAxes, AFreeAxisIsTakenFromXYZ)
{
    EXPECT_EQ(Max(Axes(kWater, Turned(kC2v, kE)).Axes(), kE), 0.0);
    const std::vector<SymPoint> one{{8,{1,2,3}}};
    EXPECT_EQ(Max(Axes(one, Turned(D2h(), kE)).Axes(), kE), 0.0) << "one atom fixes no axis";

    const auto nh3=[]{ std::vector<SymPoint> p{{7,{0,0,0.21}}}; for (int k=0;k<3;k++) {const double f=std::acos(-1.0)*(0.5+2.0*k/3); p.push_back({1,{1.77*std::cos(f),1.77*std::sin(f),-0.49}});} return p; }();
    const Mat cs=Axes(Placed(nh3, kQ, kShift), Turned(kCs, kQ)).Axes();
    EXPECT_LT(norm(Column(cs,0)-Column(kQ,0)), 1e-14) << "the mirror's normal";
    EXPECT_LT(Max(cs*Transpose(cs), kE), 1e-14);

    // Along a line, only that axis is fixed.  The other two stay as the operations have them.
    const std::vector<SymPoint> n2{{7,{0,0,1.04}}, {7,{0,0,-1.04}}};
    const SymmetryAxes line=Axes(Placed(n2, kQ, kShift), Turned(D2h(), Turn(rvec3_t(1,2,-1), 1e-5)*kQ));
    EXPECT_LT(norm(Column(line.Axes(),2)-Column(kQ,2)), 1e-14);
    EXPECT_LT(Max(line.Axes(), kQ), 2e-5);
    EXPECT_LT(line.LargestMiss(), 1e-14);
}

//! However the molecule is turned, each axis points along its own of x, y, z rather than against it; at 45 degrees that is a close call.
TEST(SymmetryAxes, AnyOrientationGivesTheSameAxesPointedAlongXYZ)
{
    const double pi=std::acos(-1.0);
    for (const Mat& Q : {Turn(rvec3_t(0,0,1),pi/4), Turn(rvec3_t(0,0,1),-pi/4), Turn(rvec3_t(1,1,0),pi/4), Turn(rvec3_t(1,1,1),1.0), Turn(rvec3_t(0.3,-0.7,0.5),2.2), Turn(rvec3_t(-1,2,0.4),3.0)})
        for (const auto& [own, W] : {std::pair(kWater,kC2v), std::pair(kEthylene,D2h()), std::pair(kSF6,D2h())})
        {
            const SymmetryAxes axes=Axes(Placed(own, Q, kShift), Turned(W, Q));
            EXPECT_LT(axes.LargestMiss(), 1e-14);
            for (int k=0;k<3;k++)
            {
                EXPECT_GE(axes.Axes()(k,k), 0.0);
                double along=0; for (int j=0;j<3;j++) along=std::max(along, std::abs(Column(axes.Axes(),k)*Column(Q,j)));
                EXPECT_NEAR(along, 1.0, 1e-14) << "one of the molecule's own axes";
            }
        }
}

//! Along (1,-1,0) rounding decides which way an operation points its axis; two that disagree still name one axis.
TEST(SymmetryAxes, OneAxisNamedInBothDirections)
{
    auto along=[](const rvec3_t& a, double s)   // s=1: the half turn about a; s=-1: the mirror across it
    {
        const rvec3_t n=a/norm(a); const double c[3]={n.x,n.y,n.z}; Mat W;
        for (int i=0;i<3;i++) for (int j=0;j<3;j++) W(i,j)=s*(2*c[i]*c[j]-(i==j));
        return W;
    };
    const double e=1e-12, r=1.04/std::sqrt(2.0);
    const std::vector<SymPoint> n2{{7,{r,-r,0}}, {7,{-r,r,0}}};
    const SymmetryAxes axes=Axes(n2, Turned({kE, along(rvec3_t(1+e,-1,0),1), along(rvec3_t(1,-1-e,0),-1), Diag(-1,-1,-1)}, kE));
    EXPECT_LT(axes.LargestMiss(), 1e-14);
}

//! A flat molecule whose one operation is the mirror of its own plane: only the plane's normal can sharpen that.
TEST(SymmetryAxes, TheNormalOfAFlatMolecule)
{
    const std::vector<SymPoint> hof{{8,{0,0,0}}, {1,{0,1.8,0.2}}, {9,{0,-0.4,2.7}}};
    const SymmetryAxes axes=Axes(Placed(hof, kQ, kShift), Turned(kCs, Turn(rvec3_t(1,2,-1), 1e-5)*kQ));
    EXPECT_LT(norm(Column(axes.Axes(),0)-Column(kQ,0)), 1e-14);
    EXPECT_LT(axes.LargestMiss(), 1e-14);
}

//! A distorted molecule still gets axes; how far it is off is reported and not judged.
TEST(SymmetryAxes, LargestMissOfADistortedMolecule)
{
    auto bent=kWater; bent[1].r.y+=1e-3;
    const double miss=Axes(Placed(bent, kQ, kShift), Turned(kC2v, kQ)).LargestMiss();
    EXPECT_GT(miss, 3e-4);
    EXPECT_LT(miss, 3e-3);
}

TEST(SymmetryAxes, ItSaysWhyThereAreNoAxes)
{
    auto why=[](const std::vector<SymOp>& ops, const std::vector<SymPoint>& pts=kSF6) {const auto f=Detect(pts, ops); return f ? std::string() : f.Error();};
    const double pi=std::acos(-1.0);
    const Mat C3=Turn(rvec3_t(0,0,1), 2*pi/3), C4=Turn(rvec3_t(0,0,1), pi/2), mirror=Diag(-1,1,1);
    EXPECT_NE(why(Turned({kE,C3,C3*C3}, kE)).find("more than change signs"), std::string::npos) << why(Turned({kE,C3,C3*C3}, kE));
    EXPECT_NE(why(Turned({kE,C4,C4*C4,C4*C4*C4}, kE)).find("more than change signs"), std::string::npos);
    EXPECT_NE(why(Turned({kE,mirror,C3*mirror*Transpose(C3)}, kE)).find("not perpendicular"), std::string::npos);

    auto ops=Turned(kC2v, kE);
    ops[1].tau=rvec3_t(0.1,0,0);
    EXPECT_NE(why(ops).find("operation 1 has a translation"), std::string::npos) << why(ops);
    ops=Turned(kC2v, kE); ops[2].sigma=Symmetry::SpinAction::Flip;
    EXPECT_NE(why(ops).find("operation 2 acts on the spin"), std::string::npos) << why(ops);
    ops=Turned(kC2v, kE); ops[3].W(0,1)=1e-6;
    EXPECT_NE(why(ops).find("operation 3 is no rotation"), std::string::npos) << why(ops);
    EXPECT_NE(why(Turned({kE, Diag(-1,1,1)}, kE), {{1,{0,0,0}}, {1,{1,0,0}}, {1,{1.2,0,0}}}), "") << "two atoms land on one";
    EXPECT_THROW((void)Detect(kWater, std::vector<SymOp>{}), std::invalid_argument);
}

//! A group that was detected before is put on the atoms where they are now, and is handed on with the matrices as they came as well.
TEST(SymmetryAxes, AGroupOnAtomsThatMoved)
{
    const auto rough=Turned(kC2v, Turn(rvec3_t(1,2,-1), 1e-5)*kQ);
    const SymmetryAxes before=Axes(Placed(kWater, kQ, kShift), rough);
    ASSERT_EQ(before.AsGiven()->NumOps(), rough.size());
    for (size_t k=0; k<rough.size(); k++) EXPECT_EQ(Max(before.AsGiven()->Rotations()[k], rough[k].W), 0.0) << "the very matrices, op " << k;
    EXPECT_GT(Max(before.Symmetry()->Rotations()[1], rough[1].W), 1e-7) << "the others are exact";

    auto wider=kWater; wider[1].r.y+=0.2; wider[2].r.y-=0.2;
    const auto pts=Placed(wider, kQ, rvec3_t(-4,0,1));
    const auto after=Detect(pts, *before.AsGiven());
    ASSERT_TRUE(after) << after.Error();
    const SymmetryAxes direct=Axes(pts, rough);
    EXPECT_EQ(Max(after->Axes(), direct.Axes()), 0.0);
    EXPECT_TRUE(after->Symmetry()->SameOperations(*direct.Symmetry()));
    EXPECT_TRUE(after->AsGiven ()->SameOperations(*direct.AsGiven ()));

    const std::vector<int> Z{1,1};
    auto flip=Turned({kE, Diag(-1,1,1)}, kE); flip[1].sigma=Symmetry::SpinAction::Flip;
    const auto magnetic=Symmetry::StructureSymmetry::Detect(Z, {rvec3_t(1,0,0), rvec3_t(-1,0,0)}, flip, 1e-6);
    ASSERT_TRUE(magnetic) << magnetic.Error();
    const auto refused=Detect({{1,{1,0,0}}, {1,{-1,0,0}}}, **magnetic);
    ASSERT_FALSE(refused);
    EXPECT_NE(refused.Error().find("acts on the spin"), std::string::npos) << refused.Error();
}
