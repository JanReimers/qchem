// File: Hamiltonian/tests/GGA_XC.C  The GGA functionals from libxc (GGA stage 1, user ruling 2026-11-20): libxc's derivatives against a
// finite difference of libxc's own energy (trust but verify), the LDA batch face against the LDA point face, and the gradient as a TYPE
// (user 2026-11-20): a GGA has no rho-only face and its input cannot be made without sigma -- checked at COMPILE time.
#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>
#include "gtest/gtest.h"

import qchem.Hamiltonian.Internal.ExFunctional;      // LDAInput / LDAOutput, the LDA batch face
import qchem.Hamiltonian.Internal.GGAFunctional;     // GGAInput / GGAOutput
import qchem.Hamiltonian.Internal.Libxc_GGA;         // the GGA under test
import qchem.Hamiltonian.Internal.Libxc_LDA;
import qchem.Hamiltonian.Internal.SlaterExchange;
import qchem.Hamiltonian.Internal.VWN_Correlation;
import qchem.Symmetry.Spin;
import qchem.Parallel;   // ScopedWorkerThreads (the chunked batch at several thread counts)
import qchem.Types;
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
using namespace qchem;
using namespace qchem::Hamiltonian;

namespace
{
//! One point of (ρ↑, ρ↓, σ↑↑, σ↑↓, σ↓↓).
struct P { double up, dn, uu, ud, dd; };

//! The test points: densities over five decades (the low-density tail included), spin polarizations from ζ=0 to ζ=0.8 of either
//! sign, and reduced gradients s = |∇ρ_σ|/(2ρ_σ)^{4/3} from 0.05 to 3 (well past PBE's enhancement knee), with the two channel gradients
//! at 60° (σ↑↓ = |∇ρ↑||∇ρ↓| cos 60°).
std::vector<P> Points()
{
    std::vector<P> ps;
    for (double rho : {1e-4, 3e-3, 0.05, 0.7, 12.0})
        for (double zeta : {0.0, 0.3, -0.55, 0.8})
            for (double s : {0.05, 0.4, 1.2, 3.0})
            {
                const double up=0.5*rho*(1+zeta), dn=0.5*rho*(1-zeta);
                const double gu=s*std::pow(2*up,4.0/3.0), gd=s*std::pow(2*dn,4.0/3.0);
                ps.push_back({up, dn, gu*gu, 0.5*gu*gd, gd*gd});
            }
    return ps;
}

GGAInput Input(const std::vector<P>& ps)
{
    const size_t n=ps.size();
    rvec_t up(n), dn(n), uu(n), ud(n), dd(n);
    for (size_t g=0;g<n;++g) { up[g]=ps[g].up; dn[g]=ps[g].dn; uu[g]=ps[g].uu; ud[g]=ps[g].ud; dd[g]=ps[g].dd; }
    return GGAInput(up, dn, uu, ud, dd);
}

GGAOutput Eval(const GGAFunctional& f, const GGAInput& in)
{
    GGAOutput out(in); f.Evaluate(in, out); return out;
}

//! e at one point with one argument displaced by \a h.
double EAt(const GGAFunctional& f, P p, int arg, double h)
{
    double* a[5]={&p.up, &p.dn, &p.uu, &p.ud, &p.dd};
    *a[arg]+=h;
    return Eval(f, Input({p})).e[0];
}
} // namespace

// THE DERIVATIVES libxc hands us (v_ρσ = ∂e/∂ρ_σ, v_σστ = ∂e/∂σ_στ) are its energy's derivatives: a four-point central difference of e in
// each of the five arguments, step relative to the argument, at every test point, for every GGA part the models use.  MEASURED 2026-11-20
// (libxc d00e5d0e): worst |v - fd|/scale = 2.6e-11 over the set (PBEsol correlation; PBE exchange 3.1e-12), the difference's own O(h⁴)
// truncation plus O(ε/h) roundoff.  The gate is 1e-9: 40x that, tight enough that a factor-of-two slip in any v (the σ↑↓ convention, a
// missing ρ weight) fails by eight orders.
TEST(LibxcGGA, EachDerivativeIsItsEnergysFiniteDifference)
{
    for (int id : {101, 130, 116, 133, 106, 131})   // PBE x/c, PBEsol x/c, B88, LYP
    {
        const Libxc_GGA f(id);
        const std::vector<P> ps=Points();
        const GGAOutput out=Eval(f, Input(ps));
        for (size_t g=0;g<ps.size();++g)
        {
            const double v[5]={out.vUp[g], out.vDn[g], out.vsUU[g], out.vsUD[g], out.vsDD[g]};
            const double x[5]={ps[g].up, ps[g].dn, ps[g].uu, ps[g].ud, ps[g].dd};
            for (int a=0;a<5;++a)
            {
                const double h=1e-4*std::abs(x[a]);
                if (!(h>0.0)) continue;
                const double fd=(8.0*(EAt(f,ps[g],a,h)-EAt(f,ps[g],a,-h))-(EAt(f,ps[g],a,2*h)-EAt(f,ps[g],a,-2*h)))/(12.0*h);
                // The scale: this derivative, or (for a near-zero one) e over its argument -- a relative test where the derivative is large,
                // an absolute one on the energy's own scale where it vanishes (exchange's v_σ↑↓ is exactly 0).
                const double scale=std::max(std::abs(v[a]), std::abs(out.e[g]/x[a]));
                EXPECT_NEAR(v[a], fd, 1e-9*scale) << "libxc id " << id << ", point " << g << ", argument " << a;
            }
        }
    }
}

namespace
{
//! The first derivative \a b (0 v_up, 1 v_dn, 2-4 v_sigma uu/ud/dd) at one point with argument \a arg displaced by \a h.
double VAt(const GGAFunctional& f, P p, int b, int arg, double h)
{
    double* a[5]={&p.up, &p.dn, &p.uu, &p.ud, &p.dd};
    *a[arg]+=h;
    const GGAOutput o=Eval(f, Input({p}));
    const double v[5]={o.vUp[0], o.vDn[0], o.vsUU[0], o.vsUD[0], o.vsDD[0]};
    return v[b];
}
//! The kernel's \f$\partial v_b/\partial x_a\f$ (the 5x5 Hessian of e) read off the GGAKernel layout.
double KernelEntry(const GGAKernel& k, size_t g, int b, int a)
{
    if (b>a) std::swap(a,b);
    if (a<2) return k.rr[b+a][g];                              // (0,0) uu, (0,1) ud, (1,1) dd
    if (b<2) return k.rs[GGAKernel::RS(size_t(b), size_t(a-2))][g];
    return k.ss[GGAKernel::SS(size_t(b-2), size_t(a-2))][g];
}
} // namespace

// THE SECOND DERIVATIVES libxc hands the response kernel (GGA stage 6; user ruling 2026-11-19, "trust but verify"): every entry of the 5x5
// Hessian of e in (ρ↑, ρ↓, σ↑↑, σ↑↓, σ↓↓) is the four-point central difference of libxc's own FIRST derivative, at every test point, for
// every GGA part the models use -- both halves of each off-diagonal pair, so the layout (which index is which) is checked as well as the
// values.  MEASURED 2026-11-30 (libxc d00e5d0e): worst |f - fd|/scale = 4.4e-11 over the set.  Gate 1e-9: 20x that; a slipped index or a
// factor of two fails by O(1).
TEST(LibxcGGA, EachSecondDerivativeIsItsFirstDerivativesFiniteDifference)
{
    double worst=0.0;
    for (int id : {101, 130, 116, 133, 106, 131})   // PBE x/c, PBEsol x/c, B88, LYP
    {
        const Libxc_GGA f(id);
        const std::vector<P> ps=Points();
        const GGAInput in=Input(ps);
        GGAKernel k(in); f.EvaluateKernel(in, k);
        const GGAOutput out=Eval(f, in);
        for (size_t g=0;g<ps.size();++g)
        {
            const double x[5]={ps[g].up, ps[g].dn, ps[g].uu, ps[g].ud, ps[g].dd};
            const double v[5]={out.vUp[g], out.vDn[g], out.vsUU[g], out.vsUD[g], out.vsDD[g]};
            for (int b=0;b<5;++b) for (int a=0;a<5;++a)
            {
                const double h=1e-4*std::abs(x[a]);
                if (!(h>0.0)) continue;
                const double fd=(8.0*(VAt(f,ps[g],b,a,h)-VAt(f,ps[g],b,a,-h))-(VAt(f,ps[g],b,a,2*h)-VAt(f,ps[g],b,a,-2*h)))/(12.0*h);
                const double kk=KernelEntry(k, g, b, a);
                // The scale: this entry, or the first derivative over the argument (where the entry vanishes: exchange's σ↑↓ rows).
                const double scale=std::max({std::abs(kk), std::abs(v[b]/x[a]), std::abs(out.e[g]/(x[a]*x[b]))});
                worst=qchem::NanMax(worst, std::abs(kk-fd)/scale);
                EXPECT_NEAR(kk, fd, 1e-9*scale) << "libxc id " << id << ", point " << g << ", d v_" << b << " / d x_" << a;
            }
        }
    }
    std::cout << "[LibxcGGA kernel] worst |f - fd|/scale = " << worst << std::endl;
}

// A COMPOSITE AND A SCALED PART SUM AND SCALE THE KERNEL as they do the first derivatives: PBE0's 0.75 x PBE exchange + PBE correlation.
TEST(LibxcGGA, ACompositesKernelIsItsPartsWeightedSum)
{
    auto x=std::make_shared<Libxc_GGA>(101), c=std::make_shared<Libxc_GGA>(130);
    const CompositeGGAFunctional sum({std::make_shared<ScaledGGAFunctional>(0.75, x), c});
    const GGAInput in=Input(Points());
    GGAKernel ks(in), kx(in), kc(in);
    sum.EvaluateKernel(in, ks); x->EvaluateKernel(in, kx); c->EvaluateKernel(in, kc);
    for (size_t g=0; g<in.size(); g++)
    {
        for (size_t i=0;i<3;i++) EXPECT_NEAR(ks.rr[i][g], 0.75*kx.rr[i][g]+kc.rr[i][g], 1e-13*(std::abs(kx.rr[i][g])+std::abs(kc.rr[i][g])));
        for (size_t i=0;i<6;i++)
        {
            EXPECT_NEAR(ks.rs[i][g], 0.75*kx.rs[i][g]+kc.rs[i][g], 1e-13*(std::abs(kx.rs[i][g])+std::abs(kc.rs[i][g])));
            EXPECT_NEAR(ks.ss[i][g], 0.75*kx.ss[i][g]+kc.ss[i][g], 1e-13*(std::abs(kx.ss[i][g])+std::abs(kc.ss[i][g])));
        }
    }
}

// THE UNPOLARIZED COLLAPSE the term will feed (ρ↑ = ρ↓ = ρ/2, σ_στ = σ/4): both channels answer alike, as they must for a ζ = 0 run.
TEST(LibxcGGA, TheUnpolarizedCollapseAnswersBothChannelsAlike)
{
    for (int id : {101, 130, 106, 131})
    {
        const Libxc_GGA f(id);
        std::vector<P> ps;
        for (double rho : {1e-3, 0.2, 5.0}) for (double sig : {1e-6, 0.03, 2.0}) ps.push_back({rho/2, rho/2, sig/4, sig/4, sig/4});
        const GGAOutput out=Eval(f, Input(ps));
        for (size_t g=0;g<ps.size();++g)
        {
            EXPECT_NEAR(out.vUp[g], out.vDn[g], 1e-13*std::abs(out.vUp[g])) << id;
            EXPECT_NEAR(out.vsUU[g], out.vsDD[g], 1e-13*std::abs(out.vsUU[g])+1e-300) << id;
        }
    }
}

// THE LDA BATCH FACE IS ITS POINT FACE, number for number, PART BY PART: the default loops the spin-native face, so every LDA term
// moved onto the batch later keeps each functional's numbers.  The SUM associates differently (the composite's point face is
// up·Σε↑ + dn·Σε↓, the batch Σ(up·ε↑ + dn·ε↓)): its e agrees to roundoff, its v (a plain sum either way) bit for bit.
TEST(LibxcGGA, AnLDAsBatchFaceIsItsPointFace)
{
    const std::vector<std::shared_ptr<ExFunctional>> parts{std::make_shared<SlaterExchange>(2.0/3.0), std::make_shared<VWN_Correlation>(),
                                                           std::make_shared<Libxc_LDA>(20)};
    const CompositeExFunctional lda(parts);
    const LDAInput in{rvec_t{0.3, 1e-3, 2.0, 0.4}, rvec_t{0.3, 4e-3, 0.5, 0.0}};   // ζ = 0, ζ < 0, ζ > 0, fully polarized
    for (const auto& f : parts)
    {
        LDAOutput out(in); f->Evaluate(in, out);
        for (size_t g=0;g<in.size();++g)
        {
            EXPECT_EQ(out.e  [g], f->GetExcDensity(in.up[g], in.dn[g]));
            EXPECT_EQ(out.vUp[g], f->GetVxc(in.up[g], in.dn[g], Spin::Up));
            EXPECT_EQ(out.vDn[g], f->GetVxc(in.up[g], in.dn[g], Spin::Down));
        }
    }
    LDAOutput out(in); lda.Evaluate(in, out);
    for (size_t g=0;g<in.size();++g)
    {
        const double e=lda.GetExcDensity(in.up[g], in.dn[g]);
        EXPECT_NEAR(out.e[g], e, 4e-16*std::abs(e)) << "the sum's e: roundoff of the association only";
        EXPECT_EQ(out.vUp[g], lda.GetVxc(in.up[g], in.dn[g], Spin::Up));
        EXPECT_EQ(out.vDn[g], lda.GetVxc(in.up[g], in.dn[g], Spin::Down));
    }
}

// THE GRADIENT IS A TYPE (user 2026-11-20: "If b the compile fails"): these are COMPILE-TIME facts, so a regression fails the build.
// A GGA is not an ExFunctional, so it has no rho-only (or rho_up, rho_dn) face to call; it takes no LDA input; and a GGA input cannot be
// made from densities alone.  Nothing here is a run-time refusal to test, because the wrong call does not exist.
template <class F>            concept HasRhoOnlyFace   = requires(const F& f) { f.GetVxc(0.1); };
template <class F>            concept HasSpinPointFace = requires(const F& f) { f.GetExcDensity(0.1, 0.1); };
template <class F, class In, class Out> concept TakesInput = requires(const F& f, const In& in, Out& out) { f.Evaluate(in, out); };
static_assert(!std::is_base_of_v<ExFunctional, Libxc_GGA>,             "a GGA is not an LDA-faced functional");
static_assert(!std::is_base_of_v<ExFunctional, CompositeGGAFunctional>);
static_assert( HasRhoOnlyFace<SlaterExchange> && HasSpinPointFace<SlaterExchange>, "(the probes see an LDA's faces)");
static_assert(!HasRhoOnlyFace<Libxc_GGA>,                              "no rho-only face on a GGA");
static_assert(!HasSpinPointFace<Libxc_GGA>,                            "no (rho_up, rho_dn) face on a GGA");
static_assert( TakesInput<Libxc_GGA, GGAInput, GGAOutput> && TakesInput<SlaterExchange, LDAInput, LDAOutput>, "(the probes see the right inputs)");
static_assert(!TakesInput<Libxc_GGA, LDAInput, LDAOutput>,                      "a GGA takes no LDA input");
static_assert(!TakesInput<SlaterExchange, GGAInput, GGAOutput>,                 "an LDA takes no GGA input");
static_assert(!std::is_constructible_v<GGAInput, rvec_t, rvec_t>,      "sigma is REQUIRED: no GGA input from densities alone");
static_assert(!std::is_default_constructible_v<GGAInput>);

// WHAT IS LEFT AT RUN TIME is what only a run-time value can get wrong: a libxc id (user-reachable through XCFunctional) that is not a
// pure GGA, and a GGA input whose five arrays disagree in length.
TEST(LibxcGGA, ANonGGAIdAndAMisSizedInputThrow)
{
    EXPECT_THROW(Libxc_GGA(1),   std::invalid_argument) << "LDA_X is an LDA";
    EXPECT_THROW(Libxc_GGA(402), std::invalid_argument) << "B3LYP is a hybrid";
    EXPECT_THROW(Libxc_GGA(-7),  std::invalid_argument) << "no such id";
    EXPECT_THROW(GGAInput(rvec_t{0.1}, rvec_t{0.1}, rvec_t{0.0}, rvec_t{}, rvec_t{0.0}), std::invalid_argument) << "sigma_ud has no entry";
    EXPECT_THROW(CompositeGGAFunctional({}), std::invalid_argument);
}

// THE QUERY each face answers (what the factory asks), and THE FORGOTTEN-GRADIENT DETECTOR the GGA term runs per refresh: an all-zero
// sigma over a varying density THROWS, naming the route; a real sigma, or a uniform density (sigma = 0 is physics there), passes.
TEST(LibxcGGA, AZeroedSigmaOverAVaryingDensityThrows)
{
    EXPECT_TRUE (Libxc_GGA(101).ConsumesDensityGradient());
    EXPECT_FALSE(SlaterExchange(2.0/3.0).ConsumesDensityGradient());
    const rvec_t up{0.3, 0.1, 0.02}, dn{0.2, 0.1, 0.01}, zero(3, 0.0);
    try
    {
        RequireGradientSampled(GGAInput(up, dn, zero, zero, zero), "the test route");
        ADD_FAILURE() << "a zeroed sigma over a varying density passed";
    }
    catch (const std::logic_error& e)
    {
        EXPECT_NE(std::string(e.what()).find("the test route"), std::string::npos) << e.what();
    }
    EXPECT_NO_THROW(RequireGradientSampled(GGAInput(up, dn, rvec_t{1e-3, 2e-4, 0.0}, zero, zero), "real sigma"));
    EXPECT_NO_THROW(RequireGradientSampled(GGAInput(rvec_t(3, 0.2), rvec_t(3, 0.2), zero, zero, zero), "the uniform gas"));
}

// PBE0's exchange part (lane S 2026-11-29): ScaledGGAFunctional(w, f) is w times f in every output -- the energy density and all five
// derivatives -- and it ACCUMULATES like every Evaluate (it adds to what the record already holds, the composite's other parts).
TEST(LibxcGGA, AScaledPartIsItsWeightTimesThePartAndAccumulates)
{
    const auto x=std::make_shared<const Libxc_GGA>(101);
    const ScaledGGAFunctional scaled(0.75, x);
    const GGAInput in=Input(Points());
    const GGAOutput one=Eval(*x, in);
    GGAOutput out(in);
    scaled.Evaluate(in, out);
    scaled.Evaluate(in, out);   // twice: 1.5 times the part
    for (size_t i=0; i<in.size(); ++i)
        for (auto [a, b] : {std::pair{out.e[i], one.e[i]}, {out.vUp[i], one.vUp[i]}, {out.vDn[i], one.vDn[i]},
                            {out.vsUU[i], one.vsUU[i]}, {out.vsUD[i], one.vsUD[i]}, {out.vsDD[i], one.vsDD[i]}})
            EXPECT_NEAR(a, 1.5*b, 1e-13*std::max(1.0, std::abs(b))) << "point " << i;
    EXPECT_THROW(ScaledGGAFunctional(0.5, nullptr), std::invalid_argument);
}

// THE BATCH IN CHUNKS IS THE SERIAL BATCH, BIT FOR BIT, AT ANY THREAD COUNT (OpenWork §4 fix 3, lane A 2026-12-17): Libxc_GGA hands libxc
// fixed 4096-point chunks concurrently; libxc is pointwise, so no sum is split and every output is exact.  ~40k points (the 80 test points
// repeated, so many chunks, the last one short) at 1 thread against 3, 4 and 7, e/v and the second derivatives alike.
TEST(LibxcGGA, TheChunkedBatchIsIdenticalAtAnyThreadCount)
{
    std::vector<P> ps;
    const std::vector<P> base=Points();
    while (ps.size()<40001) for (const P& p : base) ps.push_back(p);
    const GGAInput in=Input(ps);
    const Libxc_GGA x(101), c(130);   // PBE exchange, PBE correlation
    auto run=[&](int threads)
    {
        ScopedWorkerThreads scope(threads);
        GGAOutput out(in); x.Evaluate(in, out); c.Evaluate(in, out);
        GGAKernel k(in);   x.EvaluateKernel(in, k);
        return std::pair<GGAOutput,GGAKernel>(std::move(out), std::move(k));
    };
    const auto ref=run(1);
    for (int t : {3, 4, 7})
    {
        const auto got=run(t);
        for (size_t g=0; g<in.size(); g++)
        {
            ASSERT_EQ(got.first.e[g],    ref.first.e[g])    << "threads "<<t<<" point "<<g;
            ASSERT_EQ(got.first.vUp[g],  ref.first.vUp[g])  << "threads "<<t<<" point "<<g;
            ASSERT_EQ(got.first.vDn[g],  ref.first.vDn[g])  << "threads "<<t<<" point "<<g;
            ASSERT_EQ(got.first.vsUU[g], ref.first.vsUU[g]) << "threads "<<t<<" point "<<g;
            ASSERT_EQ(got.first.vsUD[g], ref.first.vsUD[g]) << "threads "<<t<<" point "<<g;
            ASSERT_EQ(got.first.vsDD[g], ref.first.vsDD[g]) << "threads "<<t<<" point "<<g;
            for (size_t i=0;i<3;i++) ASSERT_EQ(got.second.rr[i][g], ref.second.rr[i][g]) << "threads "<<t<<" point "<<g;
            for (size_t i=0;i<6;i++) {ASSERT_EQ(got.second.rs[i][g], ref.second.rs[i][g]); ASSERT_EQ(got.second.ss[i][g], ref.second.ss[i][g]);}
        }
    }
    // and each point is the point evaluated alone (the chunk boundaries cut nothing)
    for (size_t g : {size_t(0), size_t(4095), size_t(4096), in.size()-1})
        EXPECT_EQ(Eval(x, Input({ps[g]})).vUp[0]+Eval(c, Input({ps[g]})).vUp[0], ref.first.vUp[g]) << "point "<<g;
}

// A CLAMPED CHANNEL'S SLOPE (2026-12-27; the GGA twin of XCKernel.FxcIsTheDerivativeOnBothSidesOfAnEmptyChannel): where a channel is negative
// Evaluate reads it as 0, so no first derivative moves with it.  libxc's second derivatives at that zero are finite and huge (PBE correlation's
// ∂v_dn/∂ρ_dn: 7e6 at n = 1 with no gradient, -8e11 with one), so the density column counts only times GGAKernel::moves.  The columns in
// the LIVE channel are the finite difference as everywhere, for the live channel's own v_rho and v_sigma.  NOT asserted: how the EMPTY
// channel's derivatives move with the live density.  libxc evaluates them at its own density threshold, and its second derivative is not the
// slope of its first there (measured at n = 1 and 0.01: PBE and PBEsol correlation 1%, LYP the wrong sign, -2.5 against 29.6).
TEST(LibxcGGA, ANegativeChannelsDensityMovesNothing)
{
    for (int id : {101, 130, 116, 133, 106, 131})
    {
        const Libxc_GGA f(id);
        for (double n : {1e-4, 0.01, 1.0})
            for (double r : {-1e-3, -1e-9})
                for (bool upIsMinority : {false, true})
                {
                    const double sig=0.1*std::pow(n, 8.0/3.0);
                    P p{n*(1-r), n*r, sig, 1e-3*sig, 1e-6*sig};
                    if (upIsMinority) {std::swap(p.up, p.dn); std::swap(p.uu, p.dd);}
                    const GGAInput in=Input({p});
                    GGAKernel k(in); f.EvaluateKernel(in, k);
                    const double x[2]={p.up, p.dn};
                    for (int a=0;a<2;++a) for (int b=0;b<5;++b)
                    {
                        const double h = x[a]<0.0 ? 0.25*std::abs(x[a]) : 1e-3*x[a];
                        const double fd=(8.0*(VAt(f,p,b,a,h)-VAt(f,p,b,a,-h))-(VAt(f,p,b,a,2*h)-VAt(f,p,b,a,-2*h)))/(12.0*h);
                        const double kk=KernelEntry(k, 0, b, a)*k.moves[a][0];
                        if (x[a]<0.0) {EXPECT_EQ(fd, 0.0) << id; EXPECT_EQ(kk, 0.0) << "libxc id " << id << " n=" << n << " d v_" << b << " / d rho_" << a;}
                        else if (b==a || b==(a==0 ? 2 : 4)) EXPECT_NEAR(kk, fd, 1e-2*std::abs(fd)+1e-9) << "libxc id " << id << " n=" << n << " r=" << r << " d v_" << b << " / d rho_" << a;
                    }
                }
    }
}
