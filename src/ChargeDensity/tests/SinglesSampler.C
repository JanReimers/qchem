// File: ChargeDensity/tests/SinglesSampler.C  The molecular (real-axis) δ sampler's ρ FORWARD (lane H, 2026-11-12).
//
// Until 2026-11-12 the real δ fitter vended no forward face, so a molecule's XC sampler took the POINTWISE field projection
// for a density-matrix density: every basis function evaluated at every mesh point on every sampling (45 % of an H₂O₂ LDA
// single point, serial; OpenWork §4).  The fitter now vends \c PairProjector<double>, so ρ is the GEMM
// \f$\rho_g=\sum_{ij}\Phi_{gi}D_{ij}\Phi_{gj}\f$ over the Φ table the H_xc adjoint already holds.  Same ρ[D] (pin 28), a different
// summation order, so the gate is ELEMENTWISE to roundoff against the pointwise route it replaced -- for ρ, and for the H_xc it
// feeds -- and it also pins that the capability is THERE, since a missing face falls back to the pointwise route silently.
#include "gtest/gtest.h"
#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>

import qchem.ChargeDensity;
import qchem.ChargeDensity.DensitySampler;      // MakeDensitySampler (the real overload)
import qchem.ChargeDensity.Factory;             // IrrepCD_Factory<double>
import qchem.BasisSet;                          // Real_BS, VxcFit, rFIT_SF_ABS
import qchem.BasisSet.Gaussian.Point.Factory;   // Gaussian::Factory
import qchem.Fitting.FunctionFitter;            // MakeDeltaScalarFitter, FieldProjector, PairProjector
import qchem.Mesh;                              // qcMesh::MeshParams
import qchem.Structure;
import qchem.Symmetry.Irrep;
import qchem.Types;
import qchem.Blaze;
import qchem.Structure.MeshFactory;   // MakeMeshMaker: the quadrature a delta fit is built over (V-MESH-FACTORY step 4)
import qchem.Mesh.Maker;              // qcMesh::MeshSymmetry (the imposed-GGA Fock gate)
import qchem.Symmetry.StructureSymmetry;
import qchem.ChargeDensity.TransitionDensity;   // the molecular q = 0 transition density (the response faces' gate)
import qchem.Symmetry.SelectionRule;            // Invariant
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
using namespace qchem;
using namespace qchem::ChargeDensity;

namespace
{
Molecule H2O()
{
    Molecule m;
    m.Insert(Site{8, rvec3_t( 0.000, 0.000, 0.000)});
    m.Insert(Site{1, rvec3_t( 1.430, 1.107, 0.000)});
    m.Insert(Site{1, rvec3_t(-1.430, 1.107, 0.000)});
    return m;
}

//! A deterministic PSD density matrix D = L Lᵀ (rank 5, ~ five doubly occupied orbitals), so ρ ≥ 0 as a real one is.
hmat_t<double> SomePSD_D(size_t n)
{
    const size_t r=5;
    hmat_t<double> D(n);
    for (size_t i=0; i<n; i++) for (size_t j=0; j<=i; j++)
    {
        double s=0.0;
        for (size_t m=0; m<r; m++) s+=std::sin(0.3+1.1*i+0.7*m)*std::sin(0.3+1.1*j+0.7*m);
        D(i,j)=2.0*s/double(n);
    }
    return D;
}

struct Rig
{
    Molecule                                      mol=H2O();
    std::unique_ptr<BasisSet::Real_BS>            bs;
    const BasisSet::Orbital_1E_IBS<double>*       block=nullptr;
    BasisSet::FitQuadrature                       quad;
    std::shared_ptr<const BasisSet::rFIT_SF_ABS>  fb;
    std::unique_ptr<tDM_CD<double>>               cd;
    Rig()
    {
        bs.reset(BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::DZVP, &mol,
                                             BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
        block=dynamic_cast<const BasisSet::Orbital_1E_IBS<double>*>((*bs)[0]);
        const qcMesh::MeshParams mp{.radial=qcMesh::RadialKind::MHL, .nRadial=40, .mhl_m=3, .mhl_alpha=2.0,
                                    .angular=qcMesh::AngularKind::Lebedev, .angularDegree=17, .beckeOrder=2};
        quad=MakeMeshMaker(mol)->Make(mp, qcMesh::NoSymmetry());
        fb.reset(qchem::BasisSet::RequireDFT(&*bs, "test").CreateVxcFitBasisSet(&mol, BasisSet::VxcFit::Delta, {.quad=&quad}));
        cd=Density();
    }
    //! A density on the rig's one block: a new object at each call, of equal D.
    std::unique_ptr<tDM_CD<double>> Density() const
    {
        return std::unique_ptr<tDM_CD<double>>(IrrepCD_Factory<double>(SomePSD_D(block->GetNumFunctions()), block, bs->GetOverlap().Of<double>()[SpatialIrrep(block->GetSymt())], bs->GetIrreps(Spin::None)[0], qchem::ChargeDensity::RhoRoute::PivotedCholesky));
    }
    //! The route the sampler used before: the fitter's FIELD projection of the density, point by point.
    rvec_t PointwiseRho() const
    {
        std::shared_ptr<const BasisSet::rFIT_SF_ABS> f=fb;
        const auto fitter=Fitting::MakeDeltaScalarFitter(qchem::BasisSet::RequireDFT(&*bs, "test"), f);
        return static_cast<const Fitting::FieldProjector&>(*fitter).Project(*cd);
    }
};

double MaxAbs(const rvec_t& v) {double m=0.0; for (double x : v) m=qchem::NanMax(m,std::fabs(x)); return m;}
} //anon

TEST(SinglesSampler, TheRealDeltaFitterVendsTheForward)
{
    Rig rig;
    std::shared_ptr<const BasisSet::rFIT_SF_ABS> f=rig.fb;
    const auto fitter=Fitting::MakeDeltaScalarFitter(qchem::BasisSet::RequireDFT(&*rig.bs, "test"), f);
    EXPECT_NE(dynamic_cast<const BasisSet::PairProjector<double>*>(fitter.get()), nullptr)
        << "the molecular δ fitter must vend PairProjector<double>: without it the sampler falls back to the pointwise raster SILENTLY";
}

// ⚠ NOT at the zero-weight points (measured 2026-11-12: 330 of 13164 here, Becke weights that underflow to 0).  There the
// pointwise route's δ fit, \f$c_g=\langle\delta_g|f\rangle/\langle\delta_g|\delta_g\rangle\f$, is 0/0 and comes out 0, while the
// forward returns the true ρ(r_g).  Every consumer integrates with w (E_xc, H_xc, the Δρ residual, the site moments), so the
// two are the same functional; the gate says so exactly: equal to roundoff where w > 0, and every difference sits at w = 0.
TEST(SinglesSampler, TheForwardRhoIsThePointwiseOneElementwise)
{
    Rig rig;
    const auto sampler=MakeDensitySampler(qchem::BasisSet::RequireDFT(&*rig.bs, "test"), rig.fb, rig.quad);
    sampler->RefreshForDensity(rig.cd.get(), false);
    const rvec_t rho=sampler->Rho(rig.cd.get());
    const rvec_t ref=rig.PointwiseRho();
    const rvec_t w=rig.fb->Charge();   // a δ basis's own integrals are its weights
    ASSERT_EQ(rho.size(), ref.size());
    ASSERT_EQ(w.size(), ref.size());
    const double scale=MaxAbs(rho);
    ASSERT_GT(scale, 1e-3) << "a vacuous ρ would pass anything";
    double worst=0.0;
    size_t nZeroW=0, nDiffAtZeroW=0;
    for (size_t g=0; g<ref.size(); g++)
    {
        if (w[g]!=0.0) {worst=qchem::NanMax(worst, std::fabs(rho[g]-ref[g])); continue;}
        nZeroW++;
        if (rho[g]!=ref[g]) nDiffAtZeroW++;
        EXPECT_EQ(ref[g], 0.0) << "the pointwise δ fit at a zero-weight point is 0/0 -> 0 (point " << g << ")";
    }
    std::printf("  [singles ρ] %zu points (%zu at w = 0, %zu of those differ), max|ρ| %.3e, max|Δρ| at w > 0 %.3e\n",
                ref.size(), nZeroW, nDiffAtZeroW, scale, worst);
    EXPECT_LE(worst, 1e-13*scale) << "the forward and the pointwise ρ are the same ρ[D] to roundoff wherever the weight is not 0";
}

TEST(SinglesSampler, TheHxcFromTheForwardRhoIsThePointwiseOnesElementwise)
{
    Rig rig;
    const auto sampler=MakeDensitySampler(qchem::BasisSet::RequireDFT(&*rig.bs, "test"), rig.fb, rig.quad);
    sampler->RefreshForDensity(rig.cd.get(), false);
    auto v=[](const rvec_t& rho)   // a Slater-shaped potential: nonlinear and pointwise, as v_xc is
    {
        rvec_t out(rho.size());
        for (size_t g=0; g<rho.size(); g++) out[g]=-std::cbrt(std::max(rho[g],0.0));
        return out;
    };
    const hmat_t<double> H   =sampler->Matrix(rig.block, v(rvec_t(sampler->Rho(rig.cd.get()))));
    const hmat_t<double> Href=sampler->Matrix(rig.block, v(rig.PointwiseRho()));
    double scale=0.0, worst=0.0;
    for (size_t i=0; i<H.rows(); i++) for (size_t j=0; j<H.columns(); j++)
    {
        scale=qchem::NanMax(scale, std::fabs(Href(i,j)));
        worst=qchem::NanMax(worst, std::fabs(H(i,j)-Href(i,j)));
    }
    std::printf("  [singles H_xc] n %zu, max|H| %.3e, max|ΔH| %.3e\n", H.rows(), scale, worst);
    ASSERT_GT(scale, 1e-3);
    EXPECT_LE(worst, 1e-12*scale);
}

// ---- THE DENSITY-GRADIENT STRATEGY (GGA stage 2, the molecular point route) -----------------------------------------------------------
// ∇ρ at the XC points through the δ basis's gradient 3-centre overlap, and the {v, w} gather back.  Three claims: ∇ρ is the density's own
// (a central difference of its POINTWISE ρ, an independent route through the basis's values alone), the w half of H is the exact adjoint of
// that ∇ρ (a dot-product identity, which is H = dE/dD for the gradient part), and ρ itself is the LDA strategy's to the bit.

TEST(SinglesGradientSampler, TheGradientIsTheDensitysOwnByCentralDifference)
{
    Rig rig;
    const auto sampler=MakeDensityGradientSampler(qchem::BasisSet::RequireDFT(&*rig.bs, "test"), rig.fb, rig.quad);
    sampler->RefreshGradientForDensity(rig.cd.get());
    const rvec3vec_t& gUp=sampler->GradRhoPol(rig.cd.get(), Spin::Up);   // a spin-agnostic density: ∇ρ/2 per channel
    const rvec3vec_t& gDn=sampler->GradRhoPol(rig.cd.get(), Spin::Down);
    const rvec3vec_t& pts=rig.quad.GetMesh()->Points();
    ASSERT_EQ(gUp.size(), pts.size());
    sampler->RefreshForDensity(rig.cd.get(), false);
    const rvec_t rho=sampler->Rho(rig.cd.get());
    const double h=1e-5;   // Richardson below: the O(h²) term of a central difference is ~1e-5 relative at h = 1e-4 on the O 1s core
    size_t n=0;
    double worst=0.0, scale=0.0;
    for (size_t g=0; g<pts.size(); g+=53)
    {
        if (rho[g]<1e-4) continue;   // a point where the density matters (the difference loses digits in the tail)
        const rvec3_t r=pts[g];
        const rvec3_t e[3]={rvec3_t(h,0,0), rvec3_t(0,h,0), rvec3_t(0,0,h)};
        const rvec3_t a=gUp[g]+gDn[g];
        const double an[3]={a.x, a.y, a.z};
        for (int k=0; k<3; k++)
        {
            const double d1=((*rig.cd)(r+e[k])-(*rig.cd)(r-e[k]))/(2.0*h);
            const double d2=((*rig.cd)(r+2.0*e[k])-(*rig.cd)(r-2.0*e[k]))/(4.0*h);
            const double fd=(4.0*d1-d2)/3.0;   // Richardson: O(h⁴)
            worst=qchem::NanMax(worst, std::fabs(an[k]-fd));
            scale=qchem::NanMax(scale, std::fabs(fd));
        }
        EXPECT_EQ(gUp[g].x, gDn[g].x) << "a spin-agnostic density splits its gradient evenly";
        n++;
    }
    std::printf("  [singles ∇ρ] %zu points checked, max|∇ρ| %.3e, max|analytic - central difference| %.3e\n", n, scale, worst);
    ASSERT_GT(n, 50u);
    ASSERT_GT(scale, 1e-2) << "a vacuous gradient would pass anything";
    EXPECT_LE(worst, 1e-8*scale) << "∇ρ through the gradient tensor is the density's own (Richardson central difference, h = 1e-5)";
}

TEST(SinglesGradientSampler, TheGradientHalfOfHIsTheAdjointOfTheGradient)
{
    Rig rig;
    const auto sampler=MakeDensityGradientSampler(qchem::BasisSet::RequireDFT(&*rig.bs, "test"), rig.fb, rig.quad);
    const size_t N=sampler->NumPoints();
    sampler->RefreshGradientForDensity(rig.cd.get());
    const rvec3vec_t& gUp=sampler->GradRhoPol(rig.cd.get(), Spin::Up);
    const rvec3vec_t& gDn=sampler->GradRhoPol(rig.cd.get(), Spin::Down);
    rvec3vec_t w(N);
    for (size_t g=0; g<N; g++) w[g]=rvec3_t(std::sin(0.1+0.37*g), std::cos(0.2+0.11*g), std::sin(0.5+0.07*g));
    const rvec_t zero(N, 0.0), w8=rig.fb->Charge();
    const hmat_t<double> H=sampler->Matrix(rig.block, zero, w);
    const hmat_t<double> D=SomePSD_D(rig.block->GetNumFunctions());
    double trDH=0.0;
    for (size_t i=0; i<H.rows(); i++) for (size_t j=0; j<H.columns(); j++) trDH+=D(i,j)*H(i,j);
    double ref=0.0, mag=0.0;
    for (size_t g=0; g<N; g++)
    {
        const rvec3_t gr=gUp[g]+gDn[g];
        const double t=w8[g]*(w[g].x*gr.x+w[g].y*gr.y+w[g].z*gr.z);
        ref+=t; mag+=std::fabs(t);
    }
    std::printf("  [singles {v,w}] Tr(D H_w) %.12e, sum_g w_g w.grad rho %.12e, sum|terms| %.3e\n", trDH, ref, mag);
    ASSERT_GT(mag, 1e-2);
    EXPECT_NEAR(trDH, ref, 1e-12*mag) << "Tr(D H_w) = sum_g w_g w_g . grad rho_g: the w gather is the exact transpose of the gradient";
}

TEST(SinglesGradientSampler, ItsRhoAndItsZeroWGatherAreTheLDAStrategys)
{
    Rig rig;
    const auto lda=MakeDensitySampler(qchem::BasisSet::RequireDFT(&*rig.bs, "test"), rig.fb, rig.quad);
    const auto gga=MakeDensityGradientSampler(qchem::BasisSet::RequireDFT(&*rig.bs, "test"), rig.fb, rig.quad);
    lda->RefreshForDensity(rig.cd.get(), false);
    gga->RefreshForDensity(rig.cd.get(), false);
    const rvec_t r0=lda->Rho(rig.cd.get()), r1=gga->Rho(rig.cd.get());
    ASSERT_EQ(r0.size(), r1.size());
    double worst=0.0;
    for (size_t g=0; g<r0.size(); g++) worst=qchem::NanMax(worst, std::fabs(r0[g]-r1[g]));
    EXPECT_LE(worst, 1e-15*MaxAbs(r0)) << "ρ = ρ↑ + ρ↓ off the spin cache is the LDA strategy's ρ (ρ/2 + ρ/2)";
    rvec_t v(r0.size());
    for (size_t g=0; g<v.size(); g++) v[g]=-std::cbrt(std::max(r0[g],0.0));
    const hmat_t<double> H0=lda->Matrix(rig.block, v);
    const hmat_t<double> H1=gga->Matrix(rig.block, v, rvec3vec_t(v.size(), rvec3_t(0,0,0)));
    double dh=0.0, sc=0.0;
    for (size_t i=0; i<H0.rows(); i++) for (size_t j=0; j<H0.columns(); j++) {dh=qchem::NanMax(dh, std::fabs(H0(i,j)-H1(i,j))); sc=qchem::NanMax(sc, std::fabs(H0(i,j)));}
    EXPECT_LE(dh, 1e-14*sc) << "a zero w adds nothing: the {v, 0} gather is the LDA one";
}

// ---- THE IMPOSED GGA (lane S 2026-12-02): grad rho star-averaged as a VECTOR, and the {v, w} gather WITHOUT a Q^T --------------------------
// On a FOLDED quadrature the sampler hands XC P rho and Q grad rho (FoldedMesh::SymmetrizeGradSpin); the gather contracts the raw tables
// with v and w as they are.  That is H = dE/dD only because Q is self-adjoint on an invariant mesh with orbit-uniform weights and w,
// built from invariant inputs, is covariant (Q w = w).  The gate is the fixed-D one: Tr(Delta H) against a central difference of the
// energy along a Delta that does NOT respect the group, at a D that does not either (so P and Q both do real work).  H2O under C2v.
namespace
{
//! The mesh and the density of \a mol under C2v, the twofold axis along y.
qcMesh::MeshSymmetry C2v(const Molecule& mol)
{
    std::vector<int>     Z;
    std::vector<rvec3_t> R;
    rvec3_t c(0,0,0);
    for (const Site& s : mol.Sites()) {Z.push_back(s.Z); R.push_back(s.R); c+=s.R;}
    c=c/double(R.size());
    std::vector<Symmetry::SymOp> ops;
    for (const double x : {1.0,-1.0}) for (const double z : {1.0,-1.0})
    {
        const Matrix3D<double> W(x,0,0, 0,1,0, 0,0,z);
        ops.push_back({W, c-W*c});
    }
    const auto group=Symmetry::StructureSymmetry::Detect(Z, R, ops, 1e-6);
    if (!group) throw std::invalid_argument(group.Error());
    return {.mesh=*group, .density=*group};
}
//! A smooth model GGA per channel, e = g(rho_s) + b sigma_ss/(1+sigma_ss), g(r) = -r^2/(1+r): any smooth e will do for an adjoint test.
struct ModelGGA
{
    static constexpr double b=0.3;
    static double g (double r) {return -r*r/(1.0+r);}
    static double dg(double r) {return -(2.0*r+r*r)/((1.0+r)*(1.0+r));}
};
double ModelEnergy(const tDensityGradientSampler<double>& s, const ρ* cd, const rvec_t& w8)
{
    double E=0.0;
    s.RefreshGradientForDensity(cd);
    for (Spin sp : {Spin::Up, Spin::Down})
    {
        const rvec_t& r=s.RhoPol(cd, sp);
        const rvec3vec_t& gr=s.GradRhoPol(cd, sp);
        for (size_t g=0; g<r.size(); g++) {const double sg=gr[g]*gr[g]; E+=w8[g]*(ModelGGA::g(r[g])+ModelGGA::b*sg/(1.0+sg));}
    }
    return E;
}
} //anon

TEST(SinglesGradientSampler, OnAFoldedMeshTheGatherIsTheEnergysDerivativeWithoutAnAdjointProjection)
{
    Rig rig;
    const BasisSet::FitQuadrature quad=MakeMeshMaker(rig.mol)->Make(
        qcMesh::MeshParams{.radial=qcMesh::RadialKind::MHL, .nRadial=40, .mhl_m=3, .mhl_alpha=2.0,
                           .angular=qcMesh::AngularKind::Lebedev, .angularDegree=17, .beckeOrder=2}, C2v(rig.mol));
    ASSERT_TRUE(quad.HasFold());
    ASSERT_TRUE(quad.CanSymmetrizeVectors()) << "a molecular fold carries its ops' rotations (the related atoms')";
    std::shared_ptr<const BasisSet::rFIT_SF_ABS> fb(qchem::BasisSet::RequireDFT(&*rig.bs, "test").CreateVxcFitBasisSet(&rig.mol, BasisSet::VxcFit::Delta, {.quad=&quad}));
    const auto s=MakeDensityGradientSampler(qchem::BasisSet::RequireDFT(&*rig.bs, "test"), fb, quad);
    const rvec_t w8=fb->Charge();
    const size_t n=rig.block->GetNumFunctions();
    const hmat_t<double> D=SomePSD_D(n);   // not C2v-symmetric: the fold has work to do
    auto CD=[&](const hmat_t<double>& M)
        {return std::unique_ptr<tDM_CD<double>>(IrrepCD_Factory<double>(M, rig.block, rig.bs->GetOverlap().Of<double>()[SpatialIrrep(rig.block->GetSymt())], rig.bs->GetIrreps(Spin::None)[0],
                                                                        qchem::ChargeDensity::RhoRoute::PivotedCholesky));};
    const auto cd=CD(D);

    // the sampler's grad rho is invariant: its own health measure reads roundoff
    s->RefreshGradientForDensity(cd.get());
    const rvec3vec_t& gu=s->GradRhoPol(cd.get(), Spin::Up);
    const rvec3vec_t& gd=s->GradRhoPol(cd.get(), Spin::Down);
    EXPECT_LT(quad.VectorGroupResidual(gu, gd), 1e-13);

    // H for the total D: the Up channel's {v, w} (rho_up = rho_dn = rho/2, so dE/dD = (H_up + H_dn)/2 = H_up), gathered WITHOUT Q
    const rvec_t& ru=s->RhoPol(cd.get(), Spin::Up);
    rvec_t v(ru.size());
    rvec3vec_t w(ru.size());
    for (size_t g=0; g<ru.size(); g++)
    {
        const double sg=gu[g]*gu[g];
        v[g]=ModelGGA::dg(ru[g]);
        w[g]=(2.0*ModelGGA::b/((1.0+sg)*(1.0+sg)))*gu[g];
    }
    EXPECT_LT(quad.VectorGroupResidual(w, w), 1e-13) << "w built from invariant inputs is covariant: Q w = w";
    const hmat_t<double> H=s->Matrix(rig.block, v, w);

    hmat_t<double> Delta(n);   // a symmetric direction that breaks C2v
    for (size_t i=0; i<n; i++) for (size_t j=0; j<=i; j++) Delta(i,j)=std::sin(0.7+0.31*i+0.53*j)/double(n);
    double trDH=0.0;
    for (size_t i=0; i<n; i++) for (size_t j=0; j<n; j++) trDH+=Delta(i,j)*H(i,j);
    const double h=1e-4;
    auto E=[&](double t){hmat_t<double> M=D+t*Delta; return ModelEnergy(*s, CD(M).get(), w8);};
    const double d1=(E(h)-E(-h))/(2.0*h), d2=(E(2*h)-E(-2*h))/(4.0*h), fd=(4.0*d1-d2)/3.0;
    std::printf("  [imposed GGA] %zu points in %zu orbits; Tr(Delta H) %.12e, central difference %.12e\n", quad.size(), quad.NumOrbits(), trDH, fd);
    ASSERT_GT(std::fabs(fd), 1e-4) << "a vacuous direction would pass anything";
    EXPECT_NEAR(trDH, fd, 1e-8*std::fabs(fd)) << "H = dE/dD on the folded mesh with no Q^T on w";
}

// THE REAL TRANSITION FACES (lane A 2026-12-19; tTransitionSampler<T> / tTransitionGradientSampler<T>, templated on the block scalar): a
// molecule's q = 0 transition density, sampled by the singles gradient sampler (which is a tTransitionGradientSampler<double> by cross-cast,
// as the response kernel will ask).  (1) δρ and ∇δρ are the GROUND-STATE route's ρ and ∇ρ of a density with D = δD (the same tables, no
// cache, no orbit mean -- equal to roundoff); (2) the {v, W} adjoint is the exact transpose: Σ δD_ij h_ij = Σ_g w_g (δρ_g v_g + ∇δρ_g . W_g);
// (3) a real pair at q != 0 is refused by name.
TEST(SinglesGradientSampler, AMoleculesTransitionDensityIsSampledAsItsGroundStateRouteAndGatheredByItsTranspose)
{
    Rig rig;
    const auto sampler=MakeDensityGradientSampler(qchem::BasisSet::RequireDFT(&*rig.bs, "test"), rig.fb, rig.quad);
    const auto* ts=dynamic_cast<const tTransitionGradientSampler<double>*>(sampler.get());
    ASSERT_TRUE(ts) << "the molecular singles sampler carries the transition faces";
    const size_t n=rig.block->GetNumFunctions(), N=sampler->NumPoints();
    hmat_t<double> dD(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) dD(i,j)=std::sin(0.4+0.9*i+1.3*j);   // indefinite, as a δD is
    const Irrep ir=rig.bs->GetIrreps(Spin::None)[0];
    const ReadOnly<hmat_t<double>> S=rig.bs->GetOverlap().Of<double>()[SpatialIrrep(rig.block->GetSymt())];
    auto delta=AO_TransitionDensity_Factory<double>({{ir, ir, rig.block, rig.block, mat_t<double>(dD), S}}, std::make_shared<Symmetry::Invariant>());
    const rvec_t drho=ts->Sample(*delta, Spin::None);
    const std::array<rvec_t,3> dgrad=ts->SampleGradient(*delta, Spin::None);
    // (1) the ground-state route on D = δD (Direct: δD is indefinite)
    const auto gs=std::unique_ptr<tDM_CD<double>>(IrrepCD_Factory<double>(dD, rig.block, S, ir, RhoRoute::Direct));
    sampler->RefreshGradientForDensity(gs.get());
    sampler->RefreshForDensity(gs.get(), false);
    const rvec_t rho=sampler->Rho(gs.get());
    const rvec3vec_t& gUp=sampler->GradRhoPol(gs.get(), Spin::Up);
    const rvec3vec_t& gDn=sampler->GradRhoPol(gs.get(), Spin::Down);
    double big=0.0, d=0.0, bigG=0.0, dG=0.0;
    for (size_t g=0; g<N; g++)
    {
        big=qchem::NanMax(big, std::fabs(rho[g])); d=qchem::NanMax(d, std::fabs(drho[g]-rho[g]));
        const rvec3_t gr=gUp[g]+gDn[g];
        const double a[3]={gr.x, gr.y, gr.z};
        for (size_t k=0;k<3;k++) {bigG=qchem::NanMax(bigG, std::fabs(a[k])); dG=qchem::NanMax(dG, std::fabs(dgrad[k][g]-a[k]));}
    }
    ASSERT_GT(big, 1e-2);
    EXPECT_LE(d,  1e-12*big)  << "δρ is the ground-state route's ρ of D = δD";
    EXPECT_LE(dG, 1e-12*bigG) << "∇δρ is the ground-state route's ∇ρ of D = δD";
    // (2) the exact transpose
    rvec_t v(N); std::array<rvec_t,3> W{rvec_t(N), rvec_t(N), rvec_t(N)};
    for (size_t g=0; g<N; g++) {v[g]=std::sin(0.3+0.21*g); for (size_t k=0;k<3;k++) W[k][g]=std::cos(0.1*k+0.13*g);}
    const mat_t<double> h=ts->Matrix(rig.block, rig.block, v, W, rvec3_t(0,0,0));
    double lhs=0.0, rhs=0.0, mag=0.0;
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) lhs+=dD(i,j)*h(i,j);
    const rvec_t w8=rig.fb->Charge();
    for (size_t g=0; g<N; g++)
    {
        double t=drho[g]*v[g];
        for (size_t k=0;k<3;k++) t+=dgrad[k][g]*W[k][g];
        rhs+=w8[g]*t; mag+=std::fabs(w8[g]*t);
    }
    ASSERT_GT(mag, 1e-2);
    EXPECT_NEAR(lhs, rhs, 1e-12*mag) << "Σ δD h = Σ_g w_g (δρ v + ∇δρ . W)";
    // (3) a real pair at q != 0
    EXPECT_THROW((void)ts->Matrix(rig.block, rig.block, v, rvec3_t(0.25,0,0)), std::logic_error);
}

// ---- THE REFRESH IS THE ONLY SAMPLING ACT (V-ENERGY-LAZY-FIT, 2026-12-26) --------------------------------------------------------------
// Each read answers the density its own refresh sampled and THROWS for any other.  The plain refresh samples no gradient (a caller that wants
// ρ alone does not pay for ∇ρ), so ∇ρ is refused until RefreshGradientForDensity.  (Every strategy's Rho / RhoPol refusal is walked by
// VxcProductSpace.EverySamplersPin28CertificateMatchesItsMeasuredDistanceFromRhoD.)
TEST(SinglesGradientSampler, TheReadsRefuseWhatNoRefreshSampled)
{
    Rig rig;
    const auto other=rig.Density();   // two densities of equal D on one basis set: only their identities differ
    const auto s=MakeDensityGradientSampler(qchem::BasisSet::RequireDFT(&*rig.bs, "test"), rig.fb, rig.quad);
    const ρ *a=rig.cd.get(), *b=other.get();
    EXPECT_THROW((void)s->RhoPol(a, Spin::Up),     std::logic_error);
    EXPECT_THROW((void)s->GradRhoPol(a, Spin::Up), std::logic_error);
    s->RefreshForDensity(a, true);
    EXPECT_NO_THROW((void)s->RhoPol(a, Spin::Up));
    EXPECT_THROW((void)s->Rho(a),                  std::logic_error) << "the total was not asked for";
    EXPECT_THROW((void)s->GradRhoPol(a, Spin::Up), std::logic_error) << "nor the gradient";
    s->RefreshGradientForDensity(a);
    EXPECT_NO_THROW((void)s->GradRhoPol(a, Spin::Up));
    s->RefreshGradientForDensity(b);
    EXPECT_THROW((void)s->RhoPol(a, Spin::Up),     std::logic_error) << "one density per shape, the last refreshed";
    EXPECT_THROW((void)s->GradRhoPol(a, Spin::Up), std::logic_error);
    EXPECT_NO_THROW((void)s->GradRhoPol(b, Spin::Up));
}

// The refresh's bookkeeping: once per density, and a sampling that THROWS leaves the cache naming none, so the next read refuses instead of
// answering a half-written raster.
TEST(SinglesSampler, ASamplingThatThrowsLeavesNothingToRead)
{
    struct Bookkeeping : DensitySamplerBase {using DensitySamplerBase::SampleOnce; using DensitySamplerBase::RequireSampled;};
    Rig rig;
    const ρ* cd=rig.cd.get();
    size_t sampled=size_t(-1);
    int fills=0;
    Bookkeeping::SampleOnce(cd, sampled, [&]{fills++;});
    Bookkeeping::SampleOnce(cd, sampled, [&]{fills++;});
    EXPECT_EQ(fills, 1) << "one sampling per density";
    EXPECT_NO_THROW(Bookkeeping::RequireSampled(cd, sampled, "test"));
    Rig next;
    EXPECT_THROW(Bookkeeping::SampleOnce(next.cd.get(), sampled, []{throw std::runtime_error("refused");}), std::runtime_error);
    EXPECT_THROW(Bookkeeping::RequireSampled(next.cd.get(), sampled, "test"), std::logic_error);
    EXPECT_THROW(Bookkeeping::RequireSampled(cd, sampled, "test"), std::logic_error) << "the old raster may be half overwritten";
}
