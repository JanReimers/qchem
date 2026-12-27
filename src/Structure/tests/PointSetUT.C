// File: src/Structure/tests/PointSetUT.C  The point set chooses how a Fourier series is sampled on it (qchem.PointSet).
//
// The rho-tilde sampler (doc/OpenWork.md §4, user rulings 2026-11-04): a Becke mesh takes the NUFFT default, the cell's uniform
// midpoint raster overrides with the exact inverse FFT, and a field that is NOT a Fourier series is sampled exactly as before.
#include "gtest/gtest.h"
#include <cmath>
#include <algorithm>
#include <complex>
#include <stdexcept>
#include <string>
#include <utility>
import qchem.Lattice_3D;      // UnitCell / FCCUnitCell
import qchem.Mesh;            // qcMesh::Mesh (a PointSet)
import qchem.Mesh.XCPolicy;   // BeckeXCParams
import qchem.PointSet;
import qchem.ScalarFunction;
import qchem.Types;
import qchem.Structure.MeshFactory;   // MakeMesh: the geometry's mesh, by overload on its concrete type (V-MESH-FACTORY step 4)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
using namespace qchem;

namespace
{
UnitCell SiPrimitive()
{
    FCCUnitCell c(10.26);
    c.AddAtom(14, {0.00,0.00,0.00});
    c.AddAtom(14, {0.25,0.25,0.25});
    return c;
}
//! A ball of terms on \a cell's reciprocal lattice with NO conjugate symmetry, and its box and l1 norm.
struct Series {FourierTerms t; FourierBox box; double l1=0.0;};
Series Ball(const UnitCell& cell, int m)
{
    const CellGeometry rc=cell.MakeReciprocal();
    Series s;
    s.box={rc.ToCartesian(rvec3_t(1,0,0)), rc.ToCartesian(rvec3_t(0,1,0)), rc.ToCartesian(rvec3_t(0,0,1)), ivec3_t(-m,-m,-m), ivec3_t(m,m,m)};
    for (int x=-m; x<=m; x++) for (int y=-m; y<=m; y++) for (int z=-m; z<=m; z++)
        if (x*x+y*y+z*z<=m*m)
        {
            // NO symmetry between c(k) and c(-k) on purpose: a series with c(-k) = -conj(c(k)) is purely IMAGINARY, and its real part -- what
            // a sampler returns -- is identically zero (this test's first series was, and passed vacuously).
            const dcmplx c((std::cos(1.3*x+0.7*y-0.4*z)+0.4*std::sin(0.9*x-1.1*y+0.3*z))/(1.0+x*x+y*y+z*z),
                           (std::sin(0.9*x-1.1*y+0.3*z)+0.2*std::cos(1.3*x+0.7*y-0.4*z))/(2.0+x*x+y*y+z*z));
            s.t.push_back({ivec3_t(x,y,z),c}); s.l1+=std::abs(c);
        }
    return s;
}
double Direct(const Series& s, const rvec3_t& r)
{
    dcmplx f(0.0);
    for (const auto& [dm,c] : s.t)
    {
        const rvec3_t G=double(dm.x)*s.box.b1+double(dm.y)*s.box.b2+double(dm.z)*s.box.b3;
        f+=c*std::exp(dcmplx(0.0, G*r));
    }
    return std::real(f);
}
//! The max deviation of \a mesh's own sampler from the direct series, and which sampler answered.
std::pair<double,std::string> Deviation(const qcMesh::Mesh& mesh, const Series& s)
{
    auto smp=mesh.MakeFourierSampler(s.box);
    smp->Load(s.t);
    double e=0.0;
    for (size_t p=0; p<mesh.size(); p+=7) e=qchem::NanMax(e, std::abs(smp->ValueAt(p)-Direct(s,mesh.Points()[p])));
    return {e, smp->Method()};
}
struct Plain : ScalarFunction<double>   //!< a field that is not a Fourier series
{
    using ScalarFunction<double>::operator();   // keep the batched overload visible
    double operator()(const rvec3_t& r) const override {return std::sin(r.x)*std::cos(0.3*r.y)+r.z*r.z;}
};
}

// A Becke (atom-centred) mesh takes the NUFFT default, to the series at its stated tolerance.
TEST(PointSet, ABeckeMeshSamplesTheSeriesByNUFFT)
{
    const UnitCell cell=SiPrimitive();
    const qcMesh::Mesh m=MakeMesh(cell, qcMesh::BeckeXCParams(10, 2.0, 11));
    const Series s=Ball(cell, 6);
    const auto [e, how]=Deviation(m, s);
    EXPECT_EQ(how.rfind("NUFFT",0), 0u) << how;
    EXPECT_LT(e, kNUFFTTolerance*s.l1);
}

// The uniform midpoint raster answers with the EXACT inverse FFT -- including a series wider than the raster's Nyquist,
// which the bin-folding samples exactly (the phase is n-periodic in dm) -- and a copy keeps that sampling.
TEST(PointSet, TheUniformRasterSamplesTheSeriesByAnExactInverseFFT)
{
    const UnitCell cell=SiPrimitive();
    const qcMesh::Mesh m=MakeMesh(cell, {.nUniform=9, .cellKind=qcMesh::UnitCellKind::Uniform});
    for (int ball : {3, 7})   // 7: |dm| up to 7 on a 9-point raster
    {
        const Series s=Ball(cell, ball);
        const auto [e, how]=Deviation(m, s);
        EXPECT_EQ(how, "inverse FFT (midpoint raster)");
        EXPECT_LT(e, 1e-14*s.l1) << "ball " << ball;
    }
    const qcMesh::Mesh copy=m;
    EXPECT_EQ(copy.MakeFourierSampler(Ball(cell,3).box)->Method(), "inverse FFT (midpoint raster)");
}

// The raster strategy is a statement about the points: moving them drops it (the NUFFT default answers), and a series
// written on ANOTHER lattice is refused rather than sampled as a different function.
TEST(PointSet, TheRasterStrategyGuardsItsOwnPointsAndLattice)
{
    const UnitCell cell=SiPrimitive();
    qcMesh::Mesh m=MakeMesh(cell, {.nUniform=6, .cellKind=qcMesh::UnitCellKind::Uniform});
    Series other=Ball(cell, 2);
    other.box.b1=0.5*other.box.b1;   // a supercell's reciprocal vector
    EXPECT_THROW(m.MakeFourierSampler(other.box), std::logic_error);
    m.ShiftOrigin(rvec3_t(0.1,0,0));
    EXPECT_EQ(m.MakeFourierSampler(Ball(cell,2).box)->Method().rfind("NUFFT",0), 0u);
}

// A field that is NOT a Fourier series is sampled on any point set exactly as f(points) -- BITWISE, on both meshes.
TEST(PointSet, ANonFourierFieldIsSampledBitwiseAsBefore)
{
    const UnitCell cell=SiPrimitive();
    const Plain f;
    for (const qcMesh::Mesh& m : {MakeMesh(cell, {.nUniform=6, .cellKind=qcMesh::UnitCellKind::Uniform}),
                                  MakeMesh(cell, qcMesh::BeckeXCParams(6, 2.0, 7))})
    {
        const rvec_t a=f(m), b=f(m.Points());
        ASSERT_EQ(a.size(), b.size());
        for (size_t p=0; p<a.size(); p++) ASSERT_EQ(a[p], b[p]) << "point " << p;
    }
}

// STEP 2: a SIZED sampler on a Becke mesh, at the rigorous eta = 1, delivers within its tau (checked here against the direct series, and
// by its own audit) with a narrower kernel than the fixed step-1 tolerance; a tighter tau never takes a narrower kernel.  The sampler
// only MEASURES: its audit fills the per-iteration window and never changes its settings.  Unset tau = the step-1 width.
TEST(PointSet, ASizedNUFFTMeetsItsTauWithTheSmallestWidth)
{
    const UnitCell cell=SiPrimitive();
    const Series s=Ball(cell, 6);
    {
        const qcMesh::Mesh m=MakeMesh(cell, qcMesh::BeckeXCParams(10, 2.0, 11));
        SamplingTarget T;   // the CONSUMER'S slot (a mesh holds none, 2026-11-30): unset = step 1
        auto smp=m.MakeFourierSampler(s.box, &T);
        smp->Load(s.t);
        EXPECT_EQ(smp->Method().rfind("NUFFT (w 14",0), 0u) << smp->Method();
        EXPECT_EQ(T.loads, 0u) << "an unsized Load is not counted";
        EXPECT_EQ(m.FourierTarget(), nullptr) << "a point set holds no slot: it is a shareable geometry value";
    }
    int wPrev=0;
    for (double tau : {1e-4, 1e-6, 1e-8})
    {
        const qcMesh::Mesh m=MakeMesh(cell, qcMesh::BeckeXCParams(10, 2.0, 11));
        SamplingTarget T;   // a fresh consumer slot per tau, seen through the consumer's view of the mesh
        const SizedPoints view(m, &T);
        T.tau=tau;   // accuracy.eta defaults to 1: rigorous
        for (int call=0; call<2; call++)
        {
            auto smp=view.MakeFourierSampler(s.box);
            smp->Load(s.t);
            double e=0.0;
            for (size_t p=0; p<m.size(); p+=5) e=qchem::NanMax(e, std::abs(smp->ValueAt(p)-Direct(s,m.Points()[p])));
            EXPECT_LE(e, tau) << "tau " << tau << " call " << call;
        }
        EXPECT_EQ(T.tau, tau) << "the sampler never changes its own tau";
        EXPECT_EQ(T.wMin, T.wMax) << "the same series takes the same width: no in-run adaptation";
        EXPECT_LT(T.wMax, 14) << "tau " << tau << ": narrower than the fixed step-1 width";
        EXPECT_GE(T.wMin, wPrev) << "a tighter tau must not take a narrower kernel";
        EXPECT_GT(T.worstDeliveredOverTau, 0.0); EXPECT_LE(T.worstDeliveredOverTau, 1.0);
        const double w1=T.TakeWindow();
        EXPECT_EQ(w1, T.worstDeliveredOverTau);
        EXPECT_EQ(T.TakeWindow(), 0.0) << "the window is reset by its read";
        wPrev=T.wMin;
        EXPECT_EQ(T.loads, 2u);
    }
}

// AN OPTIMISTIC CALIBRATION IS SEEN, NOT HIDDEN: with eta far below the truth the width is too narrow, and the audit reports a
// delivered/tau over 1 -- while the sampler keeps its settings (tau, width) exactly as configured.
TEST(PointSet, AnOverTargetIsReportedNotActedOn)
{
    const UnitCell cell=SiPrimitive();
    const Series s=Ball(cell, 6);
    const qcMesh::Mesh m=MakeMesh(cell, qcMesh::BeckeXCParams(10, 2.0, 11));
    SamplingTarget T;
    T.tau=1e-8; T.eta=1e-9;   // absurdly optimistic: the narrowest kernel
    for (int call=0; call<3; call++) {auto smp=m.MakeFourierSampler(s.box, &T); smp->Load(s.t);}
    EXPECT_GT(T.worstDeliveredOverTau, 1.0);
    EXPECT_EQ(T.tau, 1e-8);
    EXPECT_EQ(T.wMin, T.wMax) << "never widened inside the run";
    EXPECT_LT(T.wMax, 5) << "the optimistic calibration takes a narrow kernel";
}

// A NaN coefficient must not read as "delivered error 0": std::max(0, NaN) is 0, so the audit once reported a perfect run.
TEST(PointSet, ANaNSeriesReadsAsANaNError)
{
    const UnitCell cell=SiPrimitive();
    Series s=Ball(cell, 6);
    s.t.front().second=std::numeric_limits<double>::quiet_NaN();
    const qcMesh::Mesh m=MakeMesh(cell, qcMesh::BeckeXCParams(10, 2.0, 11));
    SamplingTarget T;
    T.tau=1e-6;
    auto smp=m.MakeFourierSampler(s.box, &T);
    smp->Load(s.t);
    EXPECT_TRUE(std::isnan(T.worstDeliveredOverTau));
    EXPECT_TRUE(std::isnan(T.TakeWindow()));
}
