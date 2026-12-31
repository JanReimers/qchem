// File: Symmetry/tests/StarTableUT.C  The cached star table against the per-op averages it replaces (lane B star-table landing).
//
// THE GATE (controller 2026-11-28): the table's average equals the scatter (a G map) and the gather (a raster) to ROUNDOFF, on a
// symmorphic group (O_h, every phase 1) and a non-symmorphic one (diamond Fd-3m, 24 ops with the 1/4 glide, extinct stars
// included).  The tolerance is derived from the sum's size: each averaged value is a sum of |G| terms, each at most max|f|/|G| in
// size, so reordering it moves it by at most |G| u max|f| (u = 2^-53); x4 covers the table's gather and its expansion multiply.
#include <gtest/gtest.h>
#include <array>
#include <cmath>
#include <complex>
#include <limits>
#include <map>
#include <span>
#include <stdexcept>
#include <tuple>
#include <vector>
import qchem.Symmetry.StarGroup;
import qchem.Symmetry.Lattice_3D.SpaceGroup;   // SpaceGroup::Detect
import qchem.Symmetry.Lattice_3D.Internal.Fold;         // FoldGVectors: the star count the table must agree with
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)

using namespace qchem;
using qchem::Symmetry::SymOp;
using qchem::Symmetry::StarGroup;
using qchem::Symmetry::GIndexSpace;
namespace SL=qchem::Symmetry::Lattice_3D;

namespace
{
//! O_h on the simple-cubic cell (one atom at the origin): 48 ops, every τ = 0.
std::vector<SymOp> CubicOh()
{
    std::vector<SL::AtomSite> basis={{14, rvec3_t(0,0,0)}};
    return SL::SpaceGroup::Detect(Matrix3D<double>(), basis).Ops();
}
//! Diamond Si in the FCC primitive cell: Fd-3m, 48 ops, 24 carrying τ = (1/4,1/4,1/4).
std::vector<SymOp> DiamondFd3m()
{
    const Matrix3D<double> fcc(0.0,0.5,0.5, 0.5,0.0,0.5, 0.5,0.5,0.0);
    std::vector<SL::AtomSite> basis={{14, rvec3_t(0,0,0)}, {14, rvec3_t(0.25,0.25,0.25)}};
    return SL::SpaceGroup::Detect(fcc, basis).Ops();
}
//! The G ball \f$m^\top K m\le Q\f$ for an INTEGER reciprocal metric K (so no boundary member loses its star partner to roundoff).
std::vector<ivec3_t> Ball(const int K[3][3], int Q, int R)
{
    std::vector<ivec3_t> gs;
    for (int x=-R;x<=R;++x) for (int y=-R;y<=R;++y) for (int z=-R;z<=R;++z)
    {
        const int m[3]={x,y,z};
        int q=0;
        for (int a=0;a<3;++a) for (int b=0;b<3;++b) q+=m[a]*K[a][b]*m[b];
        if (q<=Q) gs.push_back(ivec3_t(x,y,z));
    }
    return gs;
}
constexpr int kCubic[3][3]={{1,0,0},{0,1,0},{0,0,1}};
constexpr int kFCC  [3][3]={{3,-1,-1},{-1,3,-1},{-1,-1,3}};   // (A^T A)^{-1} for the FCC primitive cell, a = 1

unsigned gSeed=12345;
double Rnd() {gSeed=gSeed*1103515245u+12345u; return double((gSeed>>8)&0xffff)/65536.0-0.5;}

//! The per-op SCATTER the G map's star-average always was: out[U m] += e^{+2πi m·τ} f(m) / |G| (GMapStarField::FinishStar).
std::vector<dcmplx> Scatter(const std::vector<ivec3_t>& gs, const std::vector<dcmplx>& f, const std::vector<SymOp>& ops)
{
    std::map<std::array<int,3>,size_t> at;
    for (size_t i=0;i<gs.size();++i) at[{gs[i].x,gs[i].y,gs[i].z}]=i;
    std::vector<dcmplx> out(gs.size(), dcmplx(0.0));
    const double w=1.0/double(ops.size());
    for (size_t i=0;i<gs.size();++i)
        for (const SymOp& g : ops)
        {
            const Symmetry::GIndexImage im=Symmetry::ImageOfGIndex(g, gs[i]);
            out[at.at({im.m.x,im.m.y,im.m.z})]+=im.phase*(w*f[i]);
        }
    return out;
}

double Tol(size_t nOps, double scale) {return 4.0*double(nOps)*std::numeric_limits<double>::epsilon()*scale;}
}

TEST(StarTable, TheGMapAverageEqualsTheScatterToRoundoff)
{
    struct Case {const char* name; std::vector<SymOp> ops; const int (*K)[3]; int Q; int R; bool phased;};
    for (const Case& c : {Case{"O_h", CubicOh(), kCubic, 30, 6, false}, Case{"Fd-3m", DiamondFd3m(), kFCC, 60, 8, true}})
    {
        ASSERT_EQ(c.ops.size(), 48u) << c.name;
        const std::vector<ivec3_t> gs=Ball(c.K, c.Q, c.R);
        std::vector<dcmplx> f(gs.size());
        double scale=0.0;
        for (dcmplx& v : f) {v=dcmplx(Rnd(), Rnd()); scale=qchem::NanMax(scale, std::abs(v));}
        const StarGroup group(c.ops);
        const auto t=group.StarsOf(GIndexSpace(gs));
        ASSERT_TRUE(t) << c.name << ": a whole ball under a closed group is a union of whole stars";
        EXPECT_EQ(t->Phased(), c.phased) << c.name;
        EXPECT_EQ(t->Stars(), SL::FoldGVectors(gs, [&]{std::vector<SymOp> u; for (const auto& g : c.ops) u.push_back({Transpose(g.W), g.tau}); return u;}()).Reps())
            << c.name << ": the table's stars are the fold's";
        std::vector<dcmplx> v=f;
        t->Average(std::span<dcmplx>(v));
        const std::vector<dcmplx> want=Scatter(gs, f, c.ops);
        double worst=0.0;
        for (size_t i=0;i<gs.size();++i) worst=qchem::NanMax(worst, std::abs(v[i]-want[i]));
        EXPECT_LE(worst, Tol(c.ops.size(), scale)) << c.name << ": the table and the scatter are two averages";
        // A projector: a second average moves nothing past roundoff.
        std::vector<dcmplx> v2=v;
        t->Average(std::span<dcmplx>(v2));
        double drift=0.0;
        for (size_t i=0;i<gs.size();++i) drift=qchem::NanMax(drift, std::abs(v2[i]-v[i]));
        EXPECT_LE(drift, Tol(c.ops.size(), scale)) << c.name;
        // The same space asked again is the same table (built once, shared).
        EXPECT_EQ(group.StarsOf(GIndexSpace(gs)).get(), t.get()) << c.name;
    }
}

TEST(StarTable, ADiamondExtinctStarAveragesToZero)
{
    // Fd-3m's glide extinguishes the (2,0,0)-type reflections of the conventional cell; in FCC primitive Miller indices any star
    // whose gather coefficients cancel is extinct.  The scatter puts roundoff there; the table must put ~0 too (both are P f).
    const std::vector<SymOp> ops=DiamondFd3m();
    const std::vector<ivec3_t> gs=Ball(kFCC, 60, 8);
    std::vector<dcmplx> f(gs.size());
    for (dcmplx& v : f) v=dcmplx(Rnd(), Rnd());
    const StarGroup group(ops);
    const auto t=group.StarsOf(GIndexSpace(gs));
    ASSERT_TRUE(t);
    const std::vector<dcmplx> want=Scatter(gs, f, ops);
    std::vector<dcmplx> v=f;
    t->Average(std::span<dcmplx>(v));
    size_t extinct=0;
    for (size_t i=0;i<gs.size();++i)
        if (std::abs(want[i])<1e-14) {++extinct; EXPECT_LT(std::abs(v[i]), 1e-14) << "G (" << gs[i].x << "," << gs[i].y << "," << gs[i].z << ")";}
    EXPECT_GT(extinct, 0u) << "Fd-3m has systematic absences on this ball";
}

namespace
{
//! The number of the point of an \a N grid that lies at \f$Wx+\tau\f$, for \f$x\f$ point \a i, from the positions themselves; -1 when no point does.
int PointAt(const SymOp& g, const ivec3_t& N, const ivec3_t& i)
{
    const rvec3_t r=g.W*rvec3_t(double(i.x)/N.x, double(i.y)/N.y, double(i.z)/N.z)+g.tau;
    const double at[3]={r.x*N.x, r.y*N.y, r.z*N.z}; const int n[3]={N.x, N.y, N.z};
    int number=0;
    for (int a=0;a<3;++a)
    {
        const double whole=std::round(at[a]);
        if (std::fabs(at[a]-whole)>1e-9) return -1;
        number=number*n[a]+((int(whole)%n[a])+n[a])%n[a];
    }
    return number;
}
std::vector<int> ImagesOf(const Symmetry::GridIndexSpace& space, const SymOp& g)
{
    std::vector<int> img(space.Size());
    std::vector<dcmplx> phase(space.Size(), dcmplx(1.0));
    EXPECT_TRUE(space.Images(g, img, phase));
    for (const dcmplx& p : phase) EXPECT_EQ(p, dcmplx(1.0));
    return img;
}
}

//! On an isotropic grid W itself moves the points; on a grid with unequal divisions an op may still take the grid onto itself, through another whole-number matrix.
TEST(GridIndexSpace, EachPointGoesWhereTheOperationTakesIt)
{
    const rmat3_t E(1,0,0, 0,1,0, 0,0,1), swapXY(0,1,0, 1,0,0, 0,0,1), c3hex(0,-1,0, 1,-1,0, 0,0,1), shear(1,1,0, 0,1,0, 0,0,1);
    const rvec3_t none(0,0,0);
    for (const auto& [W, tau, N] : {std::tuple{E, none, ivec3_t(5,7,9)}, {swapXY, none, ivec3_t(15,15,15)}, {swapXY, rvec3_t(0,0,0.75), ivec3_t(6,6,4)},
                                    {c3hex, none, ivec3_t(9,9,5)}, {c3hex, rvec3_t(1./3,2./3,-0.2), ivec3_t(9,9,5)}, {shear, none, ivec3_t(8,4,3)}, {shear, rvec3_t(0.125,-1.25,0), ivec3_t(8,4,3)}})
    {
        const Symmetry::GridIndexSpace space(N);
        ASSERT_EQ(space.Size(), size_t(N.x)*N.y*N.z);
        const SymOp g{W, tau}, turn{W, none};
        const std::vector<int> img=ImagesOf(space, g), rotated=space.Rotated(g);
        int i=0;
        for (int x=0;x<N.x;++x) for (int y=0;y<N.y;++y) for (int z=0;z<N.z;++z, ++i)
        {
            ASSERT_EQ(img[i], PointAt(g, N, ivec3_t(x,y,z))) << i << " of " << N.x << "x" << N.y << "x" << N.z;
            ASSERT_EQ(rotated[i], PointAt(turn, N, ivec3_t(x,y,z))) << "without the translation: " << i;
        }
    }
}

TEST(GridIndexSpace, WhatTakesTheGridOffItselfIsRefused)
{
    const SymOp swapXY{rmat3_t(0,1,0, 1,0,0, 0,0,1), {}}, c3hex{rmat3_t(0,-1,0, 1,-1,0, 0,0,1), {}}, glide{rmat3_t(1,0,0, 0,1,0, 0,0,1), {0.25,0,0}};
    std::vector<dcmplx> phase(300);
    auto images=[&](const ivec3_t& N, const SymOp& g) {const Symmetry::GridIndexSpace s(N); std::vector<int> img(s.Size()); return s.Images(g, img, phase);};
    EXPECT_THROW((void)images({6,4,6}, swapXY), std::logic_error);
    EXPECT_THROW((void)images({9,6,5}, c3hex),  std::logic_error);
    EXPECT_THROW((void)Symmetry::GridIndexSpace({6,4,6}).Rotated(swapXY), std::logic_error);
    EXPECT_FALSE(images({6,4,6}, glide)) << "a step and a half";
    EXPECT_TRUE (images({8,4,6}, glide));
    EXPECT_THROW(Symmetry::GridIndexSpace({6,0,6}), std::invalid_argument);
    EXPECT_FALSE(Symmetry::GridIndexSpace({6,4,5}).Key()==Symmetry::GridIndexSpace({6,5,4}).Key()) << "as many points, another grid";
}

TEST(StarTable, TheVoxelMeanEqualsThePerOpGatherToRoundoff)
{
    for (const auto& [name, ops] : {std::pair{"O_h", CubicOh()}, std::pair{"Fd-3m", DiamondFd3m()}})
    {
        const Symmetry::GridIndexSpace r({8,8,8});                                   // τ⊙N = 2 voxels: diamond's glide is a whole number of voxels
        std::vector<double> rho(r.Size());
        double scale=0.0;
        for (double& v : rho) {v=Rnd(); scale=qchem::NanMax(scale, std::fabs(v));}
        const StarGroup group(ops);
        const auto t=group.StarsOf(r);
        ASSERT_TRUE(t) << name;
        EXPECT_FALSE(t->Phased()) << name << ": a raster permutes its voxels, no phase";
        std::vector<double> v=rho;
        t->Average(std::span<double>(v));
        double worst=0.0;
        for (int x=0;x<8;++x) for (int y=0;y<8;++y) for (int z=0;z<8;++z)
        {
            double want=0.0;
            for (const SymOp& g : ops) want+=rho[size_t(PointAt(g, {8,8,8}, {x,y,z}))];
            want/=double(ops.size());
            worst=qchem::NanMax(worst, std::fabs(v[size_t((x*8+y)*8+z)]-want));
        }
        EXPECT_LE(worst, Tol(ops.size(), scale)) << name << ": the voxel mean and the per-op gather are two averages";
    }
    // N = 6: the 1/4 glide is 1.5 voxels, no permutation -- no table (the per-op route's FFT shift is the exact one).
    EXPECT_FALSE(StarGroup(DiamondFd3m()).StarsOf(Symmetry::GridIndexSpace({6,6,6})));
    EXPECT_TRUE (StarGroup(CubicOh()).StarsOf(Symmetry::GridIndexSpace({6,6,6}))) << "a symmorphic group permutes any isotropic grid";
}

TEST(StarTable, NoTableForWhatItCannotServe)
{
    const std::vector<SymOp> oh=CubicOh();
    const std::vector<ivec3_t> gs=Ball(kCubic, 30, 6);
    EXPECT_FALSE(StarGroup().StarsOf(GIndexSpace(gs))) << "the trivial group averages nothing";
    EXPECT_FALSE(StarGroup({oh[1]}).StarsOf(GIndexSpace(gs))) << "one op of O_h is not a closed group: the average is no projector";
    std::vector<ivec3_t> cut=gs;
    for (size_t i=0;i<cut.size();++i) if (cut[i]==ivec3_t(1,2,3)) {cut.erase(cut.begin()+long(i)); break;}
    EXPECT_FALSE(StarGroup(oh).StarsOf(GIndexSpace(cut))) << "a ball missing one member of a star is not a union of whole stars";
}

TEST(StarTable, EvaluateOnGStarsExpandsASymmetricFieldFromItsRepresentatives)
{
    const std::vector<SymOp> ops=DiamondFd3m();
    const std::vector<ivec3_t> gs=Ball(kFCC, 60, 8);
    std::vector<dcmplx> f(gs.size());
    double scale=0.0;
    for (dcmplx& v : f) {v=dcmplx(Rnd(), Rnd()); scale=qchem::NanMax(scale, std::abs(v));}
    const std::vector<dcmplx> sym=Scatter(gs, f, ops);   // a field with the group's full symmetry (P f)
    std::map<std::array<int,3>,dcmplx> at;
    for (size_t i=0;i<gs.size();++i) at[{gs[i].x,gs[i].y,gs[i].z}]=sym[i];
    const StarGroup group(ops);
    size_t nReps=0, calls=0;
    const std::vector<dcmplx> out=group.EvaluateOnGStars(gs, [&](const ivec3_t& m){++calls; return at.at({m.x,m.y,m.z});}, &nReps);
    EXPECT_EQ(nReps, group.CountGStars(gs));
    EXPECT_EQ(calls, nReps) << "the field runs once per star";
    double worst=0.0;
    for (size_t i=0;i<gs.size();++i) worst=qchem::NanMax(worst, std::abs(out[i]-sym[i]));
    EXPECT_LE(worst, Tol(ops.size(), scale)) << "the expansion reproduces a symmetric field from its representatives";
    // A list that is not a union of whole stars has no table: the general fold must give the same field, its glide phases included.
    std::vector<ivec3_t> cut;
    for (size_t i=0;i<gs.size();++i) if (i%7!=3) cut.push_back(gs[i]);
    ASSERT_FALSE(group.StarsOf(GIndexSpace(cut)));
    const std::vector<dcmplx> part=group.EvaluateOnGStars(cut, [&](const ivec3_t& m){return at.at({m.x,m.y,m.z});}, &nReps);
    EXPECT_LT(nReps, cut.size());
    worst=0.0;
    for (size_t i=0;i<cut.size();++i) worst=qchem::NanMax(worst, std::abs(part[i]-at.at({cut[i].x,cut[i].y,cut[i].z})));
    EXPECT_LE(worst, Tol(ops.size(), scale));
}
