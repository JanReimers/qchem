// File: Mesh/tests/FoldedMeshUT.C  FoldedMesh -- the mesh/fold pairing, and the check that makes it a type.
//
// WHY THIS TYPE EXISTS (user, 2026-09-08).  The pointwise star-average is an EXACT projector *only* because
// the mesh is invariant under the ops the fold was built from.  Before this type the two travelled side by
// side in a fitting struct and every consumer wired one to the other by hand; a fold built for a different
// mesh was undetectable until an index happened to go out of range -- or never, if they all happened to
// land in range, in which case the run just averaged the wrong points together.
//
// So the constructor's CHECK is the feature.  The sorting of the points and the averages are qcSymmetry's, and are tested there (SymmetryRelatedPointsUT).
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
using Symmetry::SpinAction;
using Symmetry::StructureSymmetry;
using Symmetry::StructureSymmetryPtr;
using Symmetry::SymOp;
using PointsPtr=std::shared_ptr<const Symmetry::SymmetryRelatedPoints>;

namespace {

const rmat3_t kE;
const rmat3_t kMirrorX(-1,0,0, 0,1,0, 0,0,1);

//! \a n points on the x axis, 2i and 2i+1 mirror images of each other, with the weights 1, 2, 3, ... times \a slope plus one.
std::shared_ptr<const qcMesh::Mesh> PairedMesh(size_t n, double slope=0.0)
{
    qcMesh::MeshBuilder b;
    for (size_t i=0;i<n;i++) b.Append(rvec3_t((i%2 ? -1.0 : 1.0)*double(i/2+1),0,0), 1.0+slope*double(i));
    return std::make_shared<const qcMesh::Mesh>(b.take());
}
//! The identity and the mirror x -> -x, which may flip the spin, on the atoms at \a places.
StructureSymmetryPtr Mirror(SpinAction spin=SpinAction::None, const std::vector<rvec3_t>& places={rvec3_t(0,0,0)})
{
    return StructureSymmetry::Detect(std::vector<int>(places.size(), 1), places, {{kE, {}}, {kMirrorX, {}, spin}}, 1e-6).TakeValue();
}
PointsPtr Sorted(const qcMesh::Mesh& m, const StructureSymmetryPtr& symmetry)
{
    std::vector<rvec3_t> r; for (size_t i=0;i<m.size();i++) r.push_back(m.Points()[i]);
    return symmetry->RelatedPoints(r, 1e-8).TakeValue();
}
//! \a n points in \a n/2 mirror pairs, folded.
FoldedMesh Paired(size_t n, SpinAction spin=SpinAction::None, double slope=0.0)
{
    const auto m=PairedMesh(n, slope);
    return {m, Sorted(*m, Mirror(spin))};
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
    const FoldedMesh fm=Paired(4);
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
    const FoldedMesh fm(PairedMesh(7), nullptr);
    EXPECT_FALSE(fm.HasFold());
    EXPECT_EQ(fm.size(), 7u);
    EXPECT_EQ(fm.NumOrbits(), 7u);
}

//---------------------------------------------------------------------------------------------------
// ★ THE POINT OF THE TYPE: a fold that does not belong to this mesh is rejected AT CONSTRUCTION, with a
// message, in Release as well as Debug.  The common case: the mesh was rebuilt and the fold was not.
TEST(FoldedMesh, AFoldBuiltForADifferentMeshIsRejected)
{
    const PointsPtr four=Sorted(*PairedMesh(4), Mirror()), six=Sorted(*PairedMesh(6), Mirror());
    EXPECT_THROW(FoldedMesh(PairedMesh(6), four), std::runtime_error);
    EXPECT_THROW(FoldedMesh(PairedMesh(4), six), std::runtime_error);
    EXPECT_THROW(FoldedMesh(nullptr, four), std::runtime_error);
    // the check has to be a filter, not a wall
    EXPECT_NO_THROW(FoldedMesh(PairedMesh(4), four));
    EXPECT_NO_THROW(FoldedMesh(nullptr, nullptr));
}

//---------------------------------------------------------------------------------------------------
// The magnetic (Shubnikov) projection: rho is EVEN under the orbit mean, m is ODD under the chi-signed
// one, and m must vanish exactly at the flip-fixed points.  Grey semantics (no spin tags) fall back to
// averaging each channel independently -- which is the S4 negative control, and it ERASES a staggered m.
TEST(FoldedMesh, AFlipKeepsAStaggeredMoment)
{
    const FoldedMesh mag=Paired(4, SpinAction::Flip);
    EXPECT_TRUE(mag.IsMagnetic());
    EXPECT_EQ(mag.NumSpinOps(), 2u);
    EXPECT_EQ(Paired(4).NumSpinOps(), 0u);
    EXPECT_FALSE(mag.IsFlipFixed(0));
    rvec_t rho{1.0, 3.0, 1.0, 1.0}, m{+1.0, -3.0, +1.0, +1.0};
    mag.SymmetrizeSpin(rho, m);
    EXPECT_EQ(rho[0], 2.0); EXPECT_EQ(rho[1], 2.0);
    EXPECT_EQ(m[0], 2.0); EXPECT_EQ(m[1], -2.0); EXPECT_EQ(m[2], 0.0); EXPECT_EQ(m[3], 0.0);
}

TEST(FoldedMesh, GreySemanticsAverageEachChannelAndSoEraseAStaggeredMoment)
{
    const FoldedMesh grey=Paired(4);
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
    const FoldedMesh fm=Paired(6, SpinAction::None, 1.0);
    const qcMesh::Mesh r=fm.MakeRepresentativeMesh();
    ASSERT_EQ(r.size(), 3u);
    for (size_t o=0;o<3;o++)
    {
        EXPECT_EQ(r.Points()[o].x, double(o+1));
        EXPECT_EQ(r.Weights()[o], (1.0+2*o)+(2.0+2*o)) << "W_o = the members' summed weight";
    }
    const rvec_t full=fm.CopyOut(rvec_t{10.0, 20.0, 30.0});
    const rvec_t want{10.0, 10.0, 20.0, 20.0, 30.0, 30.0};
    for (size_t i=0;i<6;i++) EXPECT_EQ(full[i], want[i]);
    EXPECT_THROW(fm.CopyOut(rvec_t{1.0, 2.0}), std::invalid_argument);
    const rvec_t scattered=fm.ScatterToRepresentatives(rvec_t{10.0, 20.0, 30.0}), at{20.0, 0.0, 40.0, 0.0, 60.0, 0.0};
    for (size_t i=0;i<6;i++) EXPECT_EQ(scattered[i], at[i]) << "each value times the size of its orbit";
    EXPECT_THROW(fm.ScatterToRepresentatives(rvec_t{1.0, 2.0}), std::invalid_argument);
    EXPECT_TRUE(FoldedMesh().RepresentativeIndices().empty());
    EXPECT_FALSE(fm.RelatedAtoms());
    rvec3vec_t g(1, rvec3_t(0,0,0));
    EXPECT_THROW(fm.SymmetrizeSiteVectors(g), std::logic_error);
    EXPECT_THROW(FoldedMesh().MakeRepresentativeMesh(), std::logic_error) << "a free run has no orbits to represent";
}

TEST(FoldedMesh, TheRelatedAtomsAreTheSiteBlocks)
{
    auto mesh=std::make_shared<const qcMesh::Mesh>(rvec3vec_t{rvec3_t(1,0,0), rvec3_t(-1,0,0)}, rvec_t{1.0,1.0}, std::vector<size_t>{0,1});
    const StructureSymmetryPtr two=Mirror(SpinAction::None, {rvec3_t(1,0,0), rvec3_t(-1,0,0)}), one=Mirror();
    const PointsPtr points=Sorted(*mesh, two);
    EXPECT_THROW(FoldedMesh(mesh, points, one), std::runtime_error) << "one atom, two site blocks";
    EXPECT_THROW(FoldedMesh(nullptr, nullptr, one), std::runtime_error) << "atoms without a mesh";
    EXPECT_THROW(FoldedMesh(mesh, nullptr, two), std::runtime_error) << "atoms without a fold";
    const FoldedMesh fm(mesh, points, two);
    rvec3vec_t g{rvec3_t(0.5,0.2,0), rvec3_t(-0.5,0.2,0)};   // covariant under the x mirror: fixed
    fm.SymmetrizeSiteVectors(g);
    EXPECT_NEAR(g[0].x, 0.5, 1e-15); EXPECT_NEAR(g[1].x, -0.5, 1e-15); EXPECT_NEAR(g[0].y, 0.2, 1e-15);
    rvec3vec_t h{rvec3_t(0.5,0,0), rvec3_t(0.5,0,0)};         // the antisymmetric part is projected out
    fm.SymmetrizeSiteVectors(h);
    EXPECT_NEAR(h[0].x, 0.0, 1e-15); EXPECT_NEAR(h[1].x, 0.0, 1e-15);
}

//---------------------------------------------------------------------------------------------------
// The vector star average is a projector, and with orbit-uniform weights a self-adjoint one: why the GGA gather needs no adjoint projection.  The health measure reads zero on a pair
// that is already covariant, and not on a raw one.
TEST(FoldedMesh, VectorStarAverageIsAnIdempotentSelfAdjointProjector)
{
    // The 48 operations of the cube, on a general orbit, one on the diagonals, one on the axes, and the centre.
    std::vector<SymOp> ops;
    const int perm[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
    for (const auto& p : perm)
        for (int s=0; s<8; s++)
        {
            rmat3_t W(0,0,0, 0,0,0, 0,0,0);
            for (int i=0;i<3;i++) W(i,p[i])= (s>>i)&1 ? -1.0 : 1.0;
            ops.push_back({W, {}});
        }
    std::vector<rvec3_t> r;
    qcMesh::MeshBuilder b;
    for (const rvec3_t& seed : {rvec3_t(0.13,0.27,0.41), rvec3_t(0.15,0.15,0.15), rvec3_t(0,0,0.3), rvec3_t(0,0,0)})
        for (const SymOp& op : ops)
        {
            const rvec3_t p=op.W*seed;
            bool have=false; for (const rvec3_t& q : r) have = have || norm(p-q)<1e-12;
            if (!have) {r.push_back(p); b.Append(p, 1.0);}
        }
    const auto cube=StructureSymmetry::Detect({1}, {rvec3_t(0,0,0)}, ops, 1e-6).TakeValue();
    const FoldedMesh fm(std::make_shared<const qcMesh::Mesh>(b.take()), cube->RelatedPoints(r, 1e-8).TakeValue());
    ASSERT_EQ(fm.NumOrbits(), 4u);
    auto MaxDiff=[](const rvec3vec_t& x, const rvec3vec_t& y) {double d=0; for (size_t i=0;i<x.size();i++) d=std::max(d, norm(x[i]-y[i])); return d;};

    rvec3vec_t g(r.size()), k(r.size());   // no symmetry at all
    for (size_t i=0;i<r.size();i++) {g[i]=rvec3_t(std::sin(1.0+i), std::cos(2.0*i), 0.3*std::sin(3.0*i)); k[i]=rvec3_t(std::cos(1.0+2.0*i), 0.7, std::sin(5.0*i));}
    rvec3vec_t Qg=g, Qk=k;
    fm.SymmetrizeGradSpin(Qg, Qk);
    double kQg=0.0, Qkg=0.0;
    for (size_t i=0;i<r.size();i++) {kQg+=k[i]*Qg[i]; Qkg+=Qk[i]*g[i];}
    EXPECT_NEAR(kQg, Qkg, 1e-12*std::max(1.0, std::fabs(kQg)));
    rvec3vec_t QQg=Qg, QQk=Qk;
    fm.SymmetrizeGradSpin(QQg, QQk);
    EXPECT_LT(MaxDiff(QQg, Qg), 1e-13);
    EXPECT_LT(MaxDiff(QQk, Qk), 1e-13);
    EXPECT_GT(MaxDiff(Qg, g), 0.1);
    EXPECT_NEAR(fm.VectorGroupResidual(Qg, Qk), 0.0, 1e-13);
    EXPECT_GT  (fm.VectorGroupResidual(g, k), 0.1);

    const FoldedMesh free;
    EXPECT_TRUE(free.CanSymmetrizeVectors());
    rvec3vec_t a=g, c=k;
    free.SymmetrizeGradSpin(a, c);
    EXPECT_EQ(MaxDiff(a, g), 0.0);
    EXPECT_EQ(free.VectorGroupResidual(g, k), 0.0);
}
