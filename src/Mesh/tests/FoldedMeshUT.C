// File: Mesh/tests/FoldedMeshUT.C  FoldedMesh -- the mesh/fold pairing, and the check that makes it a type.
//
// WHY THIS TYPE EXISTS (user, 2026-09-08).  The pointwise star-average is an EXACT projector *only* because
// the mesh is invariant under the ops the fold was built from.  Before this type the two travelled side by
// side in a fitting struct and every consumer wired one to the other by hand; a fold built for a different
// mesh was undetectable until an index happened to go out of range -- or never, if they all happened to
// land in range, in which case the run just averaged the wrong points together.
//
// So the constructor's CHECK is the feature, and these tests are mostly about the check.
#include "gtest/gtest.h"
#include <cmath>
#include <memory>
#include <vector>

import qchem.Mesh.Folded;
import qchem.Symmetry.StructureSymmetry;
import qchem.Mesh.Builder;
import qchem.Types;

using namespace qchem;
using qcMesh::FoldedMesh;
namespace SL = qchem::Symmetry::Lattice_3D;

namespace {

//! \a n points with unit weights -- geometry is irrelevant here, only the point COUNT is.
std::shared_ptr<const qcMesh::Mesh> FlatMesh(size_t n)
{
    qcMesh::MeshBuilder b;
    for (size_t i=0;i<n;i++) b.Append(rvec3_t(double(i),0,0), 1.0);
    return std::make_shared<const qcMesh::Mesh>(b.take());
}

//! A fold pairing 2i <-> 2i+1: \a n/2 orbits of two, each represented by its even member.
SL::Fold PairFold(size_t n)
{
    SL::Fold f;
    f.owner.resize(n);
    for (size_t i=0;i<n;i++) f.owner[i]=int(i/2);
    for (size_t o=0;o<n/2;o++)
    {
        f.repRaw.push_back(int(2*o));
        f.starSize.push_back(2);
        f.members.push_back({{int(2*o),0},{int(2*o+1),1}});
    }
    return f;
}

} // anon

//---------------------------------------------------------------------------------------------------
// The default is a FREE RUN and must be a silent no-op: no consumer should have to ask "was symmetry
// imposed?" before calling.  That is what lets the engine call Symmetrize unconditionally.
TEST(FoldedMesh, DefaultIsAFreeRunAndSymmetrizingIsANoOp)
{
    FoldedMesh fm;
    EXPECT_FALSE(fm.HasFold());
    EXPECT_FALSE(fm.IsMagnetic());
    EXPECT_EQ(fm.size(), 0u);
    EXPECT_EQ(fm.GetMesh(), nullptr);

    rvec_t f{1.0, 2.0, 3.0};
    fm.Symmetrize(f);
    EXPECT_DOUBLE_EQ(f[0], 1.0);   // untouched: the projector is the identity
    EXPECT_DOUBLE_EQ(f[1], 2.0);
    EXPECT_DOUBLE_EQ(f[2], 3.0);
}

//---------------------------------------------------------------------------------------------------
TEST(FoldedMesh, StarAverageReplacesEveryOrbitByItsMean)
{
    FoldedMesh fm(FlatMesh(4), PairFold(4));
    ASSERT_TRUE(fm.HasFold());
    EXPECT_EQ(fm.size(), 4u);
    EXPECT_EQ(fm.NumOrbits(), 2u);

    rvec_t f{1.0, 3.0, 10.0, 20.0};
    fm.Symmetrize(f);
    EXPECT_DOUBLE_EQ(f[0], 2.0);    // (1+3)/2
    EXPECT_DOUBLE_EQ(f[1], 2.0);
    EXPECT_DOUBLE_EQ(f[2], 15.0);   // (10+20)/2
    EXPECT_DOUBLE_EQ(f[3], 15.0);

    // IDEMPOTENT -- it is a projector, so a second application must change nothing.
    const rvec_t once=f;
    fm.Symmetrize(f);
    for (size_t i=0;i<f.size();i++) EXPECT_DOUBLE_EQ(f[i], once[i]);
}

//---------------------------------------------------------------------------------------------------
// With no fold, every point is its own star -- so NumOrbits must report the point count, not zero.  It is
// the denominator of the fold FACTOR in the run report, and a zero there would read as an infinite win.
TEST(FoldedMesh, WithoutAFoldEveryPointIsItsOwnOrbit)
{
    FoldedMesh fm(FlatMesh(7), SL::Fold{});
    EXPECT_FALSE(fm.HasFold());
    EXPECT_EQ(fm.size(), 7u);
    EXPECT_EQ(fm.NumOrbits(), 7u);
}

//---------------------------------------------------------------------------------------------------
// ★ THE POINT OF THE TYPE: a fold that does not belong to this mesh is rejected AT CONSTRUCTION, with a
// message, in Release as well as Debug.  Each of these was previously either an assert compiled out under
// NDEBUG or nothing at all.
TEST(FoldedMesh, AFoldBuiltForADifferentMeshIsRejected)
{
    // Wrong point count -- the common case: the mesh was rebuilt (tail-dropped, orbit-filtered) and the
    // fold was not.
    EXPECT_THROW(FoldedMesh(FlatMesh(6), PairFold(4)), std::runtime_error);
    EXPECT_THROW(FoldedMesh(FlatMesh(4), PairFold(6)), std::runtime_error);

    // Right count, but an orbit names a point this mesh does not have.  This is the one that used to be
    // undetectable: the sizes agree, so every size assert passes, and the average silently reads garbage.
    SL::Fold f=PairFold(4);
    f.repRaw[1]=99;
    EXPECT_THROW(FoldedMesh(FlatMesh(4), std::move(f)), std::runtime_error);

    // The odd-field audit must cover every point too.
    EXPECT_THROW(FoldedMesh(FlatMesh(4), PairFold(4), {}, std::vector<char>{1,0}), std::runtime_error);
}

//---------------------------------------------------------------------------------------------------
// A SPIN-TAGGED fold reads a character off every edge, so an edge with no mapping op (-1) is refused at
// construction.  Before 2026-11-01 only an assert at the use guarded it, dead in every NDEBUG sweep -- and the
// O2 box's Shubnikov fold carried exactly such edges (L_SpaceGroup.C, the near-twin fold test, has the cause).
TEST(FoldedMesh, ASpinTaggedFoldWithAnUnmappedEdgeIsRejected)
{
    const std::vector<qchem::Symmetry::SpinAction> sig{qchem::Symmetry::SpinAction::None, qchem::Symmetry::SpinAction::Flip};
    EXPECT_NO_THROW(FoldedMesh(FlatMesh(4), PairFold(4), sig));
    SL::Fold f=PairFold(4);
    f.members[1][1].second=-1;
    EXPECT_THROW(FoldedMesh(FlatMesh(4), std::move(f), sig), std::runtime_error);
    SL::Fold g=PairFold(4);   // the same edge is harmless WITHOUT spin tags: the plain mean reads no op
    g.members[1][1].second=-1;
    EXPECT_NO_THROW(FoldedMesh(FlatMesh(4), std::move(g)));
}

//---------------------------------------------------------------------------------------------------
// A well-formed bundle must NOT throw -- the check has to be a filter, not a wall.
TEST(FoldedMesh, AConsistentBundleIsAccepted)
{
    EXPECT_NO_THROW(FoldedMesh(FlatMesh(4), PairFold(4)));
    EXPECT_NO_THROW(FoldedMesh(FlatMesh(4), PairFold(4), {}, std::vector<char>(4,0)));
    EXPECT_NO_THROW(FoldedMesh(nullptr, SL::Fold{}));           // the free-run default
}

//---------------------------------------------------------------------------------------------------
// The magnetic (Shubnikov) projection: rho is EVEN under the orbit mean, m is ODD under the chi-signed
// one, and m must vanish exactly at the flip-fixed points.  Grey semantics (no spin tags) fall back to
// averaging each channel independently -- which is the S4 negative control, and it ERASES a staggered m.
TEST(FoldedMesh, GreySemanticsAverageEachChannelAndSoEraseAStaggeredMoment)
{
    FoldedMesh grey(FlatMesh(4), PairFold(4));       // no sigmas => grey
    EXPECT_FALSE(grey.IsMagnetic());

    rvec_t rho{1.0, 1.0, 1.0, 1.0}, m{+1.0, -1.0, +1.0, -1.0};
    grey.SymmetrizeSpin(rho, m);
    for (size_t i=0;i<4;i++) EXPECT_DOUBLE_EQ(rho[i], 1.0);
    // the +/- pair sits inside ONE orbit, so the spatial mean cancels it: order destroyed, as designed
    for (size_t i=0;i<4;i++) EXPECT_NEAR(m[i], 0.0, 1e-15);
}

// The per-orbit view: one point per orbit at the orbit's summed weight, CopyOut back, and the atoms of the site blocks.
TEST(FoldedMesh, TheRepresentativeMeshCarriesTheOrbitWeights)
{
    qcMesh::MeshBuilder b;
    for (size_t i=0;i<6;i++) b.Append(rvec3_t(double(i),0,0), 1.0+double(i));
    FoldedMesh fm(std::make_shared<const qcMesh::Mesh>(b.take()), PairFold(6));
    const qcMesh::Mesh r=fm.MakeRepresentativeMesh();
    ASSERT_EQ(r.size(), 3u);
    for (size_t o=0;o<3;o++)
    {
        EXPECT_EQ(r.Points()[o].x, double(2*o));
        EXPECT_EQ(r.Weights()[o], (1.0+2*o)+(2.0+2*o)) << "W_o = the members' summed weight";
    }
    const rvec_t full=fm.CopyOut(rvec_t{10.0, 20.0, 30.0});
    const rvec_t want{10.0, 10.0, 20.0, 20.0, 30.0, 30.0};
    for (size_t i=0;i<6;i++) EXPECT_EQ(full[i], want[i]);
    EXPECT_THROW(fm.CopyOut(rvec_t{1.0, 2.0}), std::invalid_argument);
    EXPECT_FALSE(fm.RelatedAtoms());
    rvec3vec_t g(1, rvec3_t(0,0,0));
    EXPECT_THROW(fm.SymmetrizeSiteVectors(g), std::logic_error);
    EXPECT_THROW(FoldedMesh().MakeRepresentativeMesh(), std::logic_error) << "a free run has no orbits to represent";
}

TEST(FoldedMesh, TheRelatedAtomsAreTheSiteBlocks)
{
    auto mesh=std::make_shared<const qcMesh::Mesh>(rvec3vec_t{rvec3_t(1,0,0), rvec3_t(-1,0,0)}, rvec_t{1.0,1.0}, std::vector<size_t>{0,1});
    SL::Fold f;
    f.owner={0,0}; f.repRaw={0}; f.starSize={2}; f.members={{{0,0},{1,1}}};
    f.stab={{0}};   // only the identity fixes the rep: the atoms supply rotations, so the fold carries its stabilisers
    const Matrix3D<double> I(1,0,0, 0,1,0, 0,0,1), Mx(-1,0,0, 0,1,0, 0,0,1);
    const std::vector<Symmetry::SymOp> ops{{I, rvec3_t(0,0,0)}, {Mx, rvec3_t(0,0,0)}};
    auto atoms=[&](std::vector<int> Z, std::vector<rvec3_t> r) {return Symmetry::StructureSymmetry::Detect(Z, r, ops, 1e-6).TakeValue();};
    EXPECT_THROW(FoldedMesh(mesh, f, atoms({1}, {rvec3_t(0,0,0)})), std::runtime_error) << "one atom, two site blocks";
    EXPECT_THROW(FoldedMesh(nullptr, f, atoms({1}, {rvec3_t(0,0,0)})), std::runtime_error) << "atoms without a mesh";
    EXPECT_THROW(FoldedMesh(mesh, f, std::shared_ptr<const Symmetry::SymmetryRelatedAtoms>()), std::invalid_argument) << "no atoms";
    const FoldedMesh fm(mesh, f, atoms({1,1}, {rvec3_t(1,0,0), rvec3_t(-1,0,0)}));
    rvec3vec_t g{rvec3_t(0.5,0.2,0), rvec3_t(-0.5,0.2,0)};   // covariant under the x mirror: fixed
    fm.SymmetrizeSiteVectors(g);
    EXPECT_NEAR(g[0].x, 0.5, 1e-15); EXPECT_NEAR(g[1].x, -0.5, 1e-15); EXPECT_NEAR(g[0].y, 0.2, 1e-15);
    rvec3vec_t h{rvec3_t(0.5,0,0), rvec3_t(0.5,0,0)};         // the antisymmetric part is projected out
    fm.SymmetrizeSiteVectors(h);
    EXPECT_NEAR(h[0].x, 0.0, 1e-15); EXPECT_NEAR(h[1].x, 0.0, 1e-15);
}

//---------------------------------------------------------------------------------------------------
// THE VECTOR STAR AVERAGE (the imposed periodic GGA, lane S 2026-12-02; design: side-session-notes lane-s-gradrho-fold-DESIGN.md).
// The star average of rho differentiates to grad(P rho)(r) = (1/|G|) sum_g chi_g W_g^T (grad rho)(g r).  The fold keeps ONE op per orbit
// member, so FoldedMesh adds the stabiliser projector at the representative; these tests compare it with the FULL group sum, evaluated
// analytically, on an Oh-invariant point set that holds every kind of special point (a mirror, a 3-fold and a 4-fold axis, two
// inversion centres) -- exactly where one op per member alone would give a non-invariant vector.
namespace {

//! Oh about the origin: the 48 signed permutation matrices (the cube's point group, tau = 0).
std::vector<SL::SymOp> CubicOps()
{
    std::vector<SL::SymOp> ops;
    const int perm[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    for (const auto& p : perm)
        for (int s=0; s<8; s++)
        {
            double M[3][3]={{0,0,0},{0,0,0},{0,0,0}};
            for (int i=0;i<3;i++) M[i][p[i]]= (s>>i)&1 ? -1.0 : 1.0;
            ops.push_back({Matrix3D<double>(M[0][0],M[0][1],M[0][2], M[1][0],M[1][1],M[1][2], M[2][0],M[2][1],M[2][2]), rvec3_t(0,0,0)});
        }
    return ops;
}
double Det(const Matrix3D<double>& W)
{
    return W(0,0)*(W(1,1)*W(2,2)-W(1,2)*W(2,1)) - W(0,1)*(W(1,0)*W(2,2)-W(1,2)*W(2,0)) + W(0,2)*(W(1,0)*W(2,1)-W(1,1)*W(2,0));
}
constexpr double kPi=3.141592653589793;
double Wrap(double x) {double r=x-std::floor(x); return r<1.0 ? r : 0.0;}

//! The orbits of \a seeds under \a ops in the unit cube (a cubic cell of edge 1, so fractional = Cartesian), deduplicated.
std::vector<rvec3_t> OrbitPoints(const std::vector<rvec3_t>& seeds, const std::vector<SL::SymOp>& ops)
{
    std::vector<rvec3_t> pts;
    for (const auto& s : seeds)
        for (const auto& op : ops)
        {
            rvec3_t p=op.W*s+op.tau; p=rvec3_t(Wrap(p.x), Wrap(p.y), Wrap(p.z));
            bool seen=false;
            for (const auto& q : pts) if (norm(p-q)<1e-12) {seen=true; break;}
            if (!seen) pts.push_back(p);
        }
    return pts;
}
const std::vector<rvec3_t> kSeeds={rvec3_t(0.13,0.27,0.41), rvec3_t(0.2,0.2,0.35), rvec3_t(0.15,0.15,0.15), rvec3_t(0,0,0.3),
                                   rvec3_t(0,0,0), rvec3_t(0.5,0.5,0.5), rvec3_t(0.5,0.1,0.1)};

//! A smooth, periodic, deliberately NON-symmetric field: a few cosines with integer wavevectors.
struct Field
{
    std::vector<rvec3_t> K; std::vector<double> a, phi;
    explicit Field(int seed)
    {
        const int k[5][3]={{1,0,0},{1,2,0},{0,1,3},{2,-1,1},{1,1,1}};
        for (int j=0;j<5;j++)
        {
            K.push_back(rvec3_t(k[j][(seed)%3], k[j][(seed+1)%3], k[j][(seed+2)%3]));
            a.push_back(0.3+0.17*j+0.05*seed); phi.push_back(0.4*j+0.9*seed+0.1);
        }
    }
    rvec3_t Grad(const rvec3_t& r) const
    {
        rvec3_t g(0,0,0);
        for (size_t j=0;j<K.size();j++) g+=(-a[j]*2*kPi*std::sin(2*kPi*(K[j]*r)+phi[j]))*K[j];
        return g;
    }
};
//! The analytic projection: (1/|G|) sum_g chi_g W_g^T grad f(g r) -- the FULL group sum the fold must reproduce.
rvec3_t ProjectedGrad(const Field& f, const rvec3_t& r, const std::vector<SL::SymOp>& ops, bool odd)
{
    rvec3_t s(0,0,0);
    for (const auto& op : ops)
    {
        const double chi= odd && op.sigma==SL::SpinAction::Flip ? -1.0 : 1.0;
        s+=chi*(Transpose(op.W)*f.Grad(op.W*r+op.tau));
    }
    return (1.0/double(ops.size()))*s;
}
FoldedMesh VectorFold(const std::vector<rvec3_t>& pts, const std::vector<SL::SymOp>& ops, bool magnetic)
{
    qcMesh::MeshBuilder b;
    for (const auto& p : pts) b.Append(p, 1.0);   // orbit-uniform weights: what makes Q self-adjoint
    std::vector<Matrix3D<double>> W;
    std::vector<SL::SpinAction> sig;
    for (const auto& op : ops) {W.push_back(op.W); sig.push_back(op.sigma);}
    return FoldedMesh(std::make_shared<const qcMesh::Mesh>(b.take()), SL::FoldPointsPeriodic(pts, ops, 1e-10),
                      magnetic ? sig : std::vector<SL::SpinAction>{}, {}, W);
}
double MaxDiff(const rvec3vec_t& a, const rvec3vec_t& b)
{
    double d=0.0;
    for (size_t i=0;i<a.size();i++) d=std::max(d, norm(a[i]-b[i]));
    return d;
}

} // anon

// The fold's one-op-per-member edges plus the stabiliser projector reproduce the full Oh sum at EVERY point, special ones included.
TEST(FoldedMesh, VectorStarAverageIsTheGroupSumOfTheRotatedGradient)
{
    const auto ops=CubicOps();
    const auto pts=OrbitPoints(kSeeds, ops);
    const FoldedMesh fm=VectorFold(pts, ops, false);
    ASSERT_TRUE(fm.CanSymmetrizeVectors());
    ASSERT_EQ(fm.NumOrbits(), kSeeds.size());
    const Field f(0), h(1);
    rvec3vec_t gu(pts.size()), gd(pts.size()), eu(pts.size()), ed(pts.size());
    for (size_t i=0;i<pts.size();i++)
    {
        gu[i]=f.Grad(pts[i]); gd[i]=h.Grad(pts[i]);
        eu[i]=ProjectedGrad(f, pts[i], ops, false); ed[i]=ProjectedGrad(h, pts[i], ops, false);
    }
    fm.SymmetrizeGradSpin(gu, gd);   // grey: each channel on its own
    EXPECT_LT(MaxDiff(gu, eu), 1e-12);
    EXPECT_LT(MaxDiff(gd, ed), 1e-12);
    // the inversion centres carry no gradient, and a point on the 4-fold axis (0,0,0.3) only an axial one
    for (size_t i=0;i<pts.size();i++)
    {
        if (norm(pts[i])<1e-12 || norm(pts[i]-rvec3_t(0.5,0.5,0.5))<1e-12) EXPECT_LT(norm(gu[i]), 1e-12) << "an inversion centre";
        if (norm(pts[i]-rvec3_t(0,0,0.3))<1e-12) {EXPECT_LT(std::fabs(gu[i].x)+std::fabs(gu[i].y), 1e-12); EXPECT_GT(std::fabs(gu[i].z), 1e-3);}
    }
}

// A projector: applying it twice changes nothing, and with orbit-uniform weights it is self-adjoint -- why the GGA gather needs no Q^T.
TEST(FoldedMesh, VectorStarAverageIsAnIdempotentSelfAdjointProjector)
{
    const auto ops=CubicOps();
    const auto pts=OrbitPoints(kSeeds, ops);
    const FoldedMesh fm=VectorFold(pts, ops, false);
    const Field f(0), h(2);
    rvec3vec_t g(pts.size()), k(pts.size());
    for (size_t i=0;i<pts.size();i++) {g[i]=f.Grad(pts[i]); k[i]=h.Grad(pts[i]);}
    rvec3vec_t Qg=g, Qk=k;
    fm.SymmetrizeGradSpin(Qg, Qk);
    double kQg=0.0, Qkg=0.0;
    for (size_t i=0;i<pts.size();i++) {kQg+=k[i]*Qg[i]; Qkg+=Qk[i]*g[i];}
    EXPECT_NEAR(kQg, Qkg, 1e-12*std::max(1.0, std::fabs(kQg)));
    rvec3vec_t QQg=Qg, QQk=Qk;
    fm.SymmetrizeGradSpin(QQg, QQk);
    EXPECT_LT(MaxDiff(QQg, Qg), 1e-13);
    EXPECT_NEAR(fm.VectorGroupResidual(Qg, Qk), 0.0, 1e-13);   // the health measure on an already-covariant pair
    EXPECT_GT  (fm.VectorGroupResidual(g, k), 0.1);            // ... and on a raw one
}

// MAGNETIC: grad rho is even, grad m carries chi (here chi = det W, a homomorphism of Oh onto +-1) -- the full signed group sum.
TEST(FoldedMesh, MagneticVectorStarAverageSignsTheMagnetizationGradient)
{
    auto ops=CubicOps();
    for (auto& op : ops) if (Det(op.W)<0.0) op.sigma=SL::SpinAction::Flip;
    const auto pts=OrbitPoints(kSeeds, ops);
    const FoldedMesh fm=VectorFold(pts, ops, true);
    const Field r(0), m(1);
    rvec3vec_t gu(pts.size()), gd(pts.size());
    for (size_t i=0;i<pts.size();i++) {gu[i]=0.5*(r.Grad(pts[i])+m.Grad(pts[i])); gd[i]=0.5*(r.Grad(pts[i])-m.Grad(pts[i]));}
    fm.SymmetrizeGradSpin(gu, gd);
    double dRho=0.0, dM=0.0;
    for (size_t i=0;i<pts.size();i++)
    {
        dRho=std::max(dRho, norm(gu[i]+gd[i]-ProjectedGrad(r, pts[i], ops, false)));
        dM  =std::max(dM,   norm(gu[i]-gd[i]-ProjectedGrad(m, pts[i], ops, true )));
    }
    EXPECT_LT(dRho, 1e-12);
    EXPECT_LT(dM,   1e-12);
}

// ⚠ grad m SURVIVES at a flip-fixed point.  Under {E, I'} (inversion with a spin flip) m is odd through the origin, so m(0)=0 exactly --
// but its slope there is free (P_H^chi = (1 + (-1)(-1))/2 = 1).  Zeroing grad m with m (the scalar flip-fixed rule) would be wrong.
TEST(FoldedMesh, MagnetizationGradientSurvivesAtAFlipFixedPoint)
{
    std::vector<SL::SymOp> ops{{Matrix3D<double>(1,0,0, 0,1,0, 0,0,1), rvec3_t(0,0,0), SL::SpinAction::None},
                               {Matrix3D<double>(-1,0,0, 0,-1,0, 0,0,-1), rvec3_t(0,0,0), SL::SpinAction::Flip}};
    const auto pts=OrbitPoints({rvec3_t(0,0,0), rvec3_t(0.1,0.2,0.3)}, ops);
    const FoldedMesh fm=VectorFold(pts, ops, true);
    const Field r(0), m(1);
    rvec3vec_t gu(pts.size()), gd(pts.size());
    for (size_t i=0;i<pts.size();i++) {gu[i]=0.5*(r.Grad(pts[i])+m.Grad(pts[i])); gd[i]=0.5*(r.Grad(pts[i])-m.Grad(pts[i]));}
    fm.SymmetrizeGradSpin(gu, gd);
    size_t origin=pts.size();
    for (size_t i=0;i<pts.size();i++) if (norm(pts[i])<1e-12) origin=i;
    ASSERT_LT(origin, pts.size());
    EXPECT_LT(norm(gu[origin]+gd[origin]), 1e-12) << "grad rho vanishes at an inversion centre";
    EXPECT_LT(norm(gu[origin]-gd[origin]-m.Grad(rvec3_t(0,0,0))), 1e-12) << "grad m there is the raw slope, untouched";
    EXPECT_GT(norm(m.Grad(rvec3_t(0,0,0))), 0.1);
}

// A fold built without rotations averages scalars only: asked for a vector it THROWS (never a silent skip), and a fold handed rotations
// without its stabilisers (a hand-made Fold) is refused at construction.  A free run stays a silent no-op.
TEST(FoldedMesh, AScalarOnlyFoldRefusesToAverageAVector)
{
    FoldedMesh fm(FlatMesh(4), PairFold(4));
    EXPECT_FALSE(fm.CanSymmetrizeVectors());
    rvec3vec_t a(4, rvec3_t(1,2,3)), b=a;
    EXPECT_THROW(fm.SymmetrizeGradSpin(a, b), std::logic_error);
    std::vector<Matrix3D<double>> W(2, Matrix3D<double>(1,0,0, 0,1,0, 0,0,1));
    EXPECT_THROW(FoldedMesh(FlatMesh(4), PairFold(4), {}, {}, W), std::runtime_error);
    FoldedMesh free;
    EXPECT_TRUE(free.CanSymmetrizeVectors());
    EXPECT_NO_THROW(free.SymmetrizeGradSpin(a, b));
    EXPECT_EQ(a[0], rvec3_t(1,2,3));
}
