// File: Hamiltonian/tests/GGA_Raster.C  THE RASTER GGA (lane S 2026-12-09; OpenWork §3B "GGA on the uniform grid is a missing library feature").
//
// The GGA term on GPW's uniform XC raster: the pair strategy's collocated ρ with the raster's SPECTRAL gradient, and the GGA gather the pair
// route's scalar gather of v − ∇·w (ChargeDensity::PairGradientSampler; the derivation is at BasisSet::G_RasterSpectralDerivative).  Gates:
//   1. the spectral ∇ and −∇· are each other's adjoint on the raster (the Nyquist bins zeroed), to roundoff;
//   2. ∇ρ on the raster is the density's own gradient (a Richardson difference of its POINTWISE ρ at the voxels) to the raster's band-limit
//      error -- a collocated ρ carries the tails past the raster's Nyquist, which a spectral derivative cannot see;
//   3. the {v, w} gather is the EXACT adjoint of (ρ, ∇ρ) on the raster: Tr(D H(v, w)) = Ω/N Σ_g [v ρ + w·∇ρ]_g, Bloch k = (1/3,0,0) and the
//      real TRIM Γ block;
//   4. the whole PBE term: H = dE/dD (Richardson central difference of E along a Hermitian direction), on the Bloch block.
#include "gtest/gtest.h"
#include <cmath>
#include <complex>
#include <cstdio>
#include <memory>
#include <functional>
#include <utility>

import qchem.Tests.GPW_TestBlock;   // a bare GPW block WITH the ladder its fits come from (S4c step 3: a block holds none)
using qchem::tests::gpw::GpwTestBlock;
using qchem::tests::gpw::tGpwTestBlock;
import qchem.Hamiltonian.Internal.Vxc_DFT_GGA;      // the term under test (tests may cheat-import internals)
import qchem.Hamiltonian.Internal.GGAFunctional;
import qchem.Hamiltonian.Internal.Libxc_GGA;
import qchem.Hamiltonian;                           // tDynamic_HT, DensityID
import qchem.Hamiltonian.Types;
import qchem.Energy;
import qchem.Structure;
import qchem.UnitCell;
import qchem.BasisSet;
import qchem.BasisSet.G_FieldEvaluator;             // G_RasterTransform (the raster's size)
import qchem.BasisSet.G_RasterSpectralDerivative;   // the face under gate 1
import qchem.BasisSet.PlaneWave.Evaluators;         // PW_Grid_Evaluator: the raster's voxel positions (a test may cast to the concrete)
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.BasisSet.Gaussian.Lattice.GPW_IBS;     // tGPW_IBS<T>
import qchem.Symmetry.Factory;                      // BlochFactory
import qchem.ChargeDensity;
import qchem.ChargeDensity.DensitySampler;          // MakeDensityGradientSampler (the raster takes the pair strategy)
import qchem.ChargeDensity.Imp.IrrepCD;             // PeriodicIrrepCD
import qchem.Blocked_CD;                           // tBlocked_CD<dcmplx>
import qchem.Tests.PW_Fields;                       // OneBlockBS: a one-block whole basis for the refresh
import qchem.Mesh;
import qchem.Types;
import qchem.Structure.MeshFactory;                 // MakeMeshMaker (the GPW block demands its cell's mesh maker)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
using namespace qchem;
using namespace qchem::Hamiltonian;

namespace
{
template <class U> U Entry(size_t i, size_t m, double s)
{
    const double a=std::sin(s+0.7*double(i)+1.3*double(m))/(1.0+0.1*double(i));
    if constexpr (std::is_same_v<U,dcmplx>) return dcmplx(a, std::cos(0.4*s+0.9*double(i)-0.6*double(m))*0.5);
    else                                    return a;
}
//! A deterministic Hermitian PSD D = L L^dagger (rank 3), scaled to a modest density.
template <class U> hmat_t<U> SomeD(size_t n, double s=1.0, double scale=0.05)
{
    hmat_t<U> D(n);
    for (size_t i=0; i<n; i++) for (size_t j=i; j<n; j++)
    {
        U t{};
        for (size_t m=0; m<3; m++)
            if constexpr (std::is_same_v<U,dcmplx>) t+=Entry<U>(i,m,s)*std::conj(Entry<U>(j,m,s));
            else                                    t+=Entry<U>(i,m,s)*Entry<U>(j,m,s);
        D(i,j)=scale*t;
    }
    return D;
}

struct Rig
{
    UnitCell cell;
    std::shared_ptr<const BasisSet::Real_BS> mol;
    std::unique_ptr<tGpwTestBlock<dcmplx>> cx;   // Bloch, k = (1/3, 0, 0)
    std::unique_ptr<tGpwTestBlock<double>> re;   // real TRIM, Gamma
    std::shared_ptr<const BasisSet::cFIT_SF_ABS> fb;             // the GPW raster (the uniform XC grid)
    std::shared_ptr<const ChargeDensity::DensityGradientSampler> sampler;
    explicit Rig(double ecut=20.0) : cell(8.0)
    {
        cell.AddAtom(14, {0.5,0.5,0.5});
        namespace M = qchem::BasisSet::Gaussian;
        mol.reset(M::Factory(M::BasisSetData::SIPP, &cell, M::Engine::MnD, M::Angular::Cartesian));
        cx=std::make_unique<tGpwTestBlock<dcmplx>>(std::make_shared<BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(3,1,1), ivec3_t(1,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), ecut);
        re=std::make_unique<tGpwTestBlock<double>>(std::make_shared<BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(2,2,2), ivec3_t(0,0,0), mol, cx->RasterLadder());   // the twin's ladder: one point, as a whole set's fits share
        fb.reset(cx->CreateVxcFitBasisSet(&cell, {}));
        sampler=ChargeDensity::MakeDensityGradientSampler(qchem::tests::pw::LooseBlocks<dcmplx>(cx.get(), re.get()), fb);
    }
    template <class U> std::unique_ptr<ChargeDensity::cDM_CD> Density(const hmat_t<U>& D) const
    {
        using namespace qchem::ChargeDensity;
        auto cd=std::make_unique<tBlocked_CD<dcmplx>>();
        if constexpr (std::is_same_v<U,dcmplx>)
            cd->Insert(std::unique_ptr<tDM_CD<dcmplx>>(new PeriodicIrrepCD<dcmplx>(D, cx.get(), ReadOnly<hmat_t<dcmplx>>(cx->MakeOverlap()), cx->GetIrrep(Spin::None))), cx->GetIrrep(Spin::None));
        else
            cd->Insert(std::unique_ptr<tDM_CD<double>>(new PeriodicIrrepCD<double>(D, re.get(), ReadOnly<hmat_t<double>>(re->MakeOverlap()), re->GetIrrep(Spin::None))), re->GetIrrep(Spin::None));
        return cd;
    }
};

//! Gate 3, the GGA claim isolated from the pair route's own pairing: with rho and grad rho the sampler's, the spectral identity
//!   <v - div w, rho> = <v, rho> + <w, grad rho>                                                     (exact: gate 1 on this rho)
//! holds to roundoff, and the gather's Tr(D H(v, w)) is <v - div w, rho> to the pair route's collocation/gather pairing level -- the SAME
//! level an LDA field has on this route (the collocation and the gather screen at densityEps / screenEps, so they are not each other's
//! transpose to the last bit; the H = dE/dD gate 4 is the run's claim).  That level prints and is bounded loosely.
template <class U, class H> void ExpectGatherIsTheAdjoint(const Rig& rig, const hmat_t<U>& D, const ChargeDensity::cDM_CD& cd, H gather, const char* what)
{
    const auto* sd=dynamic_cast<const BasisSet::G_RasterSpectralDerivative*>(rig.fb.get());
    ASSERT_TRUE(sd);
    const size_t N=rig.sampler->NumPoints();
    rig.sampler->RefreshGradientForDensity(&cd);
    const rvec_t&     ru=rig.sampler->RhoPol(&cd, Spin::Up);
    const rvec_t&     rd=rig.sampler->RhoPol(&cd, Spin::Down);
    const rvec3vec_t& gu=rig.sampler->GradRhoPol(&cd, Spin::Up);
    const rvec3vec_t& gd=rig.sampler->GradRhoPol(&cd, Spin::Down);
    rvec_t v(N); rvec3vec_t w(N); std::array<rvec_t,3> wc{rvec_t(N), rvec_t(N), rvec_t(N)};
    for (size_t g=0; g<N; g++)
    {
        v[g]=std::cos(0.3+0.013*double(g));
        w[g]=rvec3_t(std::sin(0.1+0.37*double(g)), std::cos(0.2+0.11*double(g)), std::sin(0.5+0.07*double(g)));
        wc[0][g]=w[g].x; wc[1][g]=w[g].y; wc[2][g]=w[g].z;
    }
    const rvec_t div=sd->SpectralDivergence(wc);
    const hmat_t<U> Hvw=gather(v, w);
    U tr{};
    for (size_t i=0; i<Hvw.rows(); i++) for (size_t j=0; j<Hvw.columns(); j++) tr+=D(i,j)*Hvw(j,i);
    rvec_t fG(N), fL(N), af(N);
    for (size_t g=0; g<N; g++)
    {
        const double r=ru[g]+rd[g];
        fG[g]=v[g]*r+w[g]*(gu[g]+gd[g]);
        fL[g]=(v[g]-div[g])*r;
        af[g]=std::fabs(v[g]*r)+std::fabs(w[g]*(gu[g]+gd[g]))+std::fabs(div[g]*r);
    }
    const double gga=rig.sampler->Integrate(fG), lda=rig.sampler->Integrate(fL), mag=rig.sampler->Integrate(af);
    const double route=std::fabs(std::real(dcmplx(tr))-lda)/mag;
    std::printf("  [raster {v,w}, %s] <v,rho>+<w,grad rho> %.15e, <v-div w,rho> %.15e; Tr(D H) %.15e (imag %.1e): route pairing %.1e relative\n",
                what, gga, lda, std::real(dcmplx(tr)), std::imag(dcmplx(tr)), route);
    ASSERT_GT(mag, 1e-6) << what << ": a vacuous pairing would pass anything";
    EXPECT_NEAR(gga, lda, 1e-13*mag) << what << ": <w, grad rho> = -<div w, rho> on the raster's own rho (the spectral pair's adjointness)";
    EXPECT_LE(route, 1e-6) << what << ": the pair route's collocation and gather are far from each other's transpose";
    EXPECT_NEAR(std::imag(dcmplx(tr)), 0.0, 1e-12*mag) << what;
}
} //anon

TEST(GGARaster, TheSpectralGradientAndDivergenceAreAdjoint)
{
    Rig rig;
    const auto* sd=dynamic_cast<const BasisSet::G_RasterSpectralDerivative*>(rig.fb.get());   // a test may cast: the face under test
    const auto* rt=dynamic_cast<const BasisSet::G_RasterTransform*>(rig.fb.get());
    ASSERT_TRUE(sd && rt);
    const size_t N=rt->RasterSize();
    rvec_t f(N); std::array<rvec_t,3> w{rvec_t(N), rvec_t(N), rvec_t(N)};
    for (size_t g=0; g<N; g++)
    {
        f[g]=std::sin(0.7+0.029*double(g))+0.3*std::cos(1.1*double(g));
        w[0][g]=std::cos(0.2+0.013*double(g)); w[1][g]=std::sin(0.31*double(g)); w[2][g]=std::cos(0.9+0.0071*double(g)*double(g%17));
    }
    const std::array<rvec_t,3> gf=sd->SpectralGradient(f);
    const rvec_t dw=sd->SpectralDivergence(w);
    rvec_t lhs(N), rhs(N), mag(N);
    for (size_t g=0; g<N; g++)
    {
        lhs[g]=gf[0][g]*w[0][g]+gf[1][g]*w[1][g]+gf[2][g]*w[2][g];
        rhs[g]=-f[g]*dw[g];
        mag[g]=std::fabs(lhs[g])+std::fabs(rhs[g]);
    }
    const double L=rt->Integral(lhs), R=rt->Integral(rhs), S=rt->Integral(mag);
    std::printf("  [raster spectral] N %zu: <grad f, w> %.15e, -<f, div w> %.15e\n", N, L, R);
    ASSERT_GT(S, 1e-3);
    EXPECT_NEAR(L, R, 1e-13*S) << "the spectral divergence must be the negative adjoint of the spectral gradient (Nyquist bins zeroed)";
}

TEST(GGARaster, TheGradientIsTheDensitysOwnToTheBandLimit)
{
    Rig rig(80.0);   // a raster fine enough to resolve this basis's density (at 20 the collocated rho is 10 % off band-limited)
    const hmat_t<dcmplx> D=SomeD<dcmplx>(rig.cx->GetNumFunctions());
    const auto cd=rig.Density<dcmplx>(D);
    rig.sampler->RefreshGradientForDensity(cd.get());
    const rvec3vec_t& gu=rig.sampler->GradRhoPol(cd.get(), Spin::Up);
    const rvec3vec_t& gd=rig.sampler->GradRhoPol(cd.get(), Spin::Down);
    const rvec_t& ru=rig.sampler->RhoPol(cd.get(), Spin::Up);
    // The raster's voxels: the fit basis's own mesh (a test may cast to its quadrature face).
    const auto* rt=dynamic_cast<const BasisSet::G_RasterTransform*>(rig.fb.get());
    ASSERT_TRUE(rt);
    const size_t N=rt->RasterSize();
    ASSERT_EQ(gu.size(), N);
    const auto* pw=dynamic_cast<const BasisSet::PlaneWave::PW_Grid_Evaluator*>(rig.fb.get());
    ASSERT_TRUE(pw);
    const rvec3vec_t& pts=pw->Mesh().Points();
    ASSERT_EQ(pts.size(), N);
    const double h=1e-4;
    double worst=0.0, scale=0.0;
    size_t n=0;
    for (size_t g=0; g<N; g+=37)
    {
        if (2.0*ru[g]<1e-4) continue;
        const rvec3_t e[3]={rvec3_t(h,0,0), rvec3_t(0,h,0), rvec3_t(0,0,h)};
        const rvec3_t a=gu[g]+gd[g];
        const double an[3]={a.x, a.y, a.z};
        for (int k=0; k<3; k++)
        {
            const double d1=((*cd)(pts[g]+e[k])-(*cd)(pts[g]-e[k]))/(2*h), d2=((*cd)(pts[g]+2.0*e[k])-(*cd)(pts[g]-2.0*e[k]))/(4*h);
            const double fd=(4*d1-d2)/3;
            worst=qchem::NanMax(worst, std::fabs(an[k]-fd)); scale=qchem::NanMax(scale, std::fabs(fd));
        }
        n++;
    }
    std::printf("  [raster grad rho] %zu voxels, max|grad rho| %.3e, max|spectral - Richardson| %.3e (%.1e relative)\n", n, scale, worst, worst/scale);
    ASSERT_GT(n, 20u);
    ASSERT_GT(scale, 1e-3) << "a vacuous gradient would pass anything";
    // The raster resolves rho to its own band limit: the spectral derivative cannot see the collocated tails past Nyquist.  MEASURED
    // 2026-12-09: 2.6e-4 relative at Ecut 80 (11 % at Ecut 20, where this basis's density is not band-limited on the raster); the bound
    // keeps ~4x of that.  The exact claims are gates 1, 3 and 4.
    EXPECT_LE(worst, 1e-3*scale) << "the spectral grad rho is not the density's own gradient to the raster's band limit";
}

TEST(GGARaster, TheGatherIsTheExactAdjointOfRhoAndGradRho)
{
    Rig rig;
    {
        const hmat_t<dcmplx> D=SomeD<dcmplx>(rig.cx->GetNumFunctions());
        const auto cd=rig.Density<dcmplx>(D);
        ExpectGatherIsTheAdjoint<dcmplx>(rig, D, *cd, [&](const rvec_t& v, const rvec3vec_t& w){return rig.sampler->Matrix(rig.cx.get(), v, w);},
                                         "Bloch k=(1/3,0,0)");
    }
    Rig rig2;   // a fresh sampler: the pair route latches one block kind per engine's caches
    {
        const hmat_t<double> D=SomeD<double>(rig2.re->GetNumFunctions());
        const auto cd=rig2.Density<double>(D);
        ExpectGatherIsTheAdjoint<double>(rig2, D, *cd, [&](const rvec_t& v, const rvec3vec_t& w){return rig2.sampler->Matrix(rig2.re.get(), v, w);},
                                         "real TRIM Gamma");
    }
}

TEST(GGARaster, TheMatrixIsTheEnergysDerivative)
{
    Rig rig;
    auto pbe=std::make_shared<const CompositeGGAFunctional>(std::vector<std::shared_ptr<const GGAFunctional>>{
        std::make_shared<const Libxc_GGA>(101), std::make_shared<const Libxc_GGA>(130)});   // GGA_X_PBE + GGA_C_PBE
    tVxc_DFT_GGA<dcmplx> term(pbe, rig.sampler, SpinGroup::UnPolarized);
    const size_t n=rig.cx->GetNumFunctions();
    auto Exc=[&](const hmat_t<dcmplx>& D)
    {
        const auto cd=rig.Density<dcmplx>(D);
        term.RefreshForDensity(cd.get());
        EnergyBreakdown e;
        term.GetEnergy(e, cd.get());
        return e["Exc"];
    };
    const hmat_t<dcmplx> D=SomeD<dcmplx>(n, 1.0), Delta=SomeD<dcmplx>(n, 2.3, 1.0);
    hmat_t<dcmplx> H;
    {
        const auto cd=rig.Density<dcmplx>(D);
        term.RefreshForDensity(cd.get());
        qchem::tests::pw::OneBlockBS<dcmplx> one(rig.cx.get());
        term.BuildBlocks(&one, cd.get());
        const tDynamic_HT<dcmplx>& face=term;
        H=face.GetEMatrix(rig.cx.get(), Spin::None, DensityID(cd.get())).Ref();
    }
    dcmplx tr(0.0); double scale=0.0;
    for (size_t i=0; i<n; i++) for (size_t j=0; j<n; j++) {tr+=Delta(i,j)*H(j,i); scale=qchem::NanMax(scale, std::abs(dcmplx(H(i,j))));}
    const double e=1e-4;
    auto shifted=[&](double s){hmat_t<dcmplx> X=D; for (size_t i=0; i<n; i++) for (size_t j=i; j<n; j++) X(i,j)+=s*Delta(i,j); return X;};
    const double d1=(Exc(shifted(e))-Exc(shifted(-e)))/(2*e), d2=(Exc(shifted(2*e))-Exc(shifted(-2*e)))/(4*e);
    const double fd=(4*d1-d2)/3;   // Richardson: O(e^4)
    std::printf("  [raster GGA term] E_xc %.12f, Tr(Delta H) %.14e (imag %.1e), dE/de (Richardson) %.14e, max|H| %.3e\n", Exc(D), std::real(tr),
                std::imag(tr), fd, scale);
    ASSERT_GT(std::fabs(std::real(tr)), 1e-3) << "a vacuous direction would pass anything";
    // MEASURED 7.6e-9 relative: the pair route's collocation and gather pair to ~5e-10 (gate 3 prints it) and the Richardson difference of
    // E (0.26 Ha) at e = 1e-4 carries ~1e-12 / 1e-4 of roundoff per evaluation; the bound allows a thread-order reshuffle of both.
    EXPECT_NEAR(std::real(tr), fd, 2e-8*std::fabs(fd)) << "H = dE/dD: the raster GGA's {v, w} gather is the derivative of its energy";
}

//! The SCF asks one engine for BOTH faces: the GGA term samples \c RhoPol, the loop's Δρ column asks \c Rho (lane S 2026-12-13; RelChecked
//! tripped a one-shape assert here, nightly 2026-12-10..13).  Each face keys on its own globally unique density serial, so either face must be
//! what a FRESH engine gives for that density, whatever the other face served last -- on the raster GGA engine (whose \c Rho is the sum of
//! its spin cache) and on the plain pair engine (two independent caches).  Bitwise: the same collocation, at the same thread count.
TEST(GGARaster, EitherFaceIsRightWhateverTheOtherServed)
{
    Rig rig;
    const size_t n=rig.cx->GetNumFunctions();
    const auto A=rig.Density<dcmplx>(SomeD<dcmplx>(n, 1.0)), B=rig.Density<dcmplx>(SomeD<dcmplx>(n, 2.3));
    using Sampler=std::shared_ptr<const ChargeDensity::DensitySampler>;
    const std::pair<const char*, std::function<Sampler()>> kinds[]={
        {"raster GGA", [&]{return Sampler(ChargeDensity::MakeDensityGradientSampler(qchem::tests::pw::LooseBlocks<dcmplx>(rig.cx.get(), rig.re.get()), rig.fb));}},
        {"plain pair", [&]{return Sampler(ChargeDensity::MakeDensitySampler(qchem::tests::pw::LooseBlocks<dcmplx>(rig.cx.get(), rig.re.get()), rig.fb));}}};
    auto diff=[](const rvec_t& a, const rvec_t& b){double d=0.0; for (size_t g=0; g<a.size(); g++) d=qchem::NanMax(d, std::fabs(a[g]-b[g])); return d;};
    for (const auto& [what, make] : kinds)
    {
        auto rho=[](const Sampler& q, const ChargeDensity::ρ* cd){q->RefreshForDensity(cd, false); return rvec_t(q->Rho(cd));};
        auto pol=[](const Sampler& q, const ChargeDensity::ρ* cd, Spin s){q->RefreshForDensity(cd, true); return rvec_t(q->RhoPol(cd, s));};
        auto freshRho=[&](const ChargeDensity::ρ* cd){return rho(make(), cd);};
        auto freshPol=[&](const ChargeDensity::ρ* cd, Spin s){return pol(make(), cd, s);};
        const Sampler q=make();
        const rvec_t a1=pol(q, A.get(), Spin::Up);      // the term's face ...
        const rvec_t b1=rho(q, B.get());                // ... the Δρ column on another density ...
        const rvec_t b2=pol(q, B.get(), Spin::Down);
        const rvec_t a2=rho(q, A.get());
        const rvec_t a3=pol(q, A.get(), Spin::Up);      // ... and back
        ASSERT_EQ(a1.size(), q->NumPoints()) << what;
        ASSERT_GT(blazem::max(a2), 1e-6) << what << ": a vacuous density would pass anything";
        EXPECT_EQ(diff(a1, freshPol(A.get(), Spin::Up)),   0.0) << what;
        EXPECT_EQ(diff(b1, freshRho(B.get())),             0.0) << what;
        EXPECT_EQ(diff(b2, freshPol(B.get(), Spin::Down)), 0.0) << what;
        EXPECT_EQ(diff(a2, freshRho(A.get())),             0.0) << what;
        EXPECT_EQ(diff(a3, a1),                            0.0) << what;
        const rvec_t sum=freshPol(A.get(), Spin::Up)+freshPol(A.get(), Spin::Down);
        EXPECT_LE(diff(a2, sum), 1e-14*blazem::max(sum)) << what << ": rho is the sum of its channels";
    }
}
