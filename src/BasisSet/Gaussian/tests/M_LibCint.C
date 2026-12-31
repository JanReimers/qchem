// File: BasisSet/Gaussian/tests/M_LibCint.C
//
// Guard for the PG_LibCint matrix-delivery evaluator: it integrates the SAME Cartesian PG basis as
// PG_Cart_MnD but via the external libcint library.  Because it reproduces PGData's component ORDER and
// unit-self-overlap NORMALIZATION, every matrix / ERI it delivers must equal -- element for element -- what
// the M&D scalar IBS builds through its public accessors (the M&D path is itself oracle-validated to machine
// precision in M_PG_Oracle, so this makes libcint an independent second engine cross-checked against it).
//
// The 1E case deliberately includes d functions (LMax=2): libcint's Cartesian order (xx,xy,xz,yy,yz,zz)
// differs from PG's (xx,xy,yy,xz,yz,zz) for l>=2, so a wrong permutation would show up here (s,p alone
// would not catch it).
#include "gtest/gtest.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <numbers>
#include <string>
#include <random>
#include <utility>
#include <vector>

import qchem.StructureData;
import qchem.BasisSet.Gaussian.MnD_Engine;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.PGData;     // PGData (the IBS IS-A one)
import qchem.BasisSet.Gaussian.Evaluators.PG_LibCint;        // the evaluator under test
import qchem.BasisSet.Gaussian.Point.Factory;   // the whole set a fit comes from
import qchem.BasisSet;   // RequireDFT
import qchem.BasisSet.Gaussian.PG_Cart;                           // Orbital_IBS (M&D reference)
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD;            // NR_Evaluator: the group blocks and pullbacks the Coulomb fit runs on
import qchem.BasisSet.Orbital_1E_IBS;
import qchem.BasisSet.Orbital_DFT_IBS;
import qchem.BasisSet.Internal.Orbital_ERI4_IBS;
import qchem.BasisSet.PairProjection;
import qchem.BasisSet.Internal.ERI4;
import qchem.Structure;
import qchem.Types;
import qchem.Blaze;
import qchem.VectorFunction;
import qchem.MeshFactory;   // MakeMeshMaker: the quadrature an A1 Vxc fit projects on (V-MESH-FACTORY step 4)
import qchem.BasisSet.Fit_Types;   // FitQuadrature: the Vxc fit factory's quadrature argument (V-MESH-FACTORY §5)
import qchem.BasisSet.Internal.ThreeCentreSource;   // the per-block tables' faces (tests may cheat)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
using qchem::BasisSet::Gaussian::MakeMnD_Engine;

namespace
{
//! One orbital block's own table against an analytic fit (the face \c BasisSet_DFT gathers them through).
std::shared_ptr<const qchem::PairProjection<double>> Overlap3COf  (const qchem::BasisSet::Orbital_1E_IBS<double>& b, const qchem::BasisSet::rFIT_SF_ABS& f)
{return dynamic_cast<const qchem::BasisSet::BlockTables<double>&>(b).ShareOverlap3C(f);}
std::shared_ptr<const qchem::PairProjection<double>> Repulsion3COf(const qchem::BasisSet::Orbital_1E_IBS<double>& b, const qchem::BasisSet::rFIT_CD_ABS& f)
{return dynamic_cast<const qchem::BasisSet::BlockTables<double>&>(b).ShareRepulsion3C(f);}
} // namespace
using namespace qchem;

using BasisSet::Gaussian::PG_Cart::Orbital_IBS;
using LibCintEval = BasisSet::Gaussian::Evaluators::PG_LibCint::NR_Evaluator;
using PGData      = BasisSet::Gaussian::Evaluators::PG_Cart_MnD::PGData;

// The shared water geometry (bohr) from the structure data -- D-STRUCTDATA; was a private Angstrom-valued copy.
static Molecule* MakeWater() { return new Molecule(qchem::StructureData::GetMolecule("H2O")); }

namespace
{
//! The whole DZVP set of \a st: the DFT face the A1 fits come from (they are atom-centred, no block's).
std::unique_ptr<const BasisSet::Real_BS> FitSource(const Structure* st)
{return std::unique_ptr<const BasisSet::Real_BS>(BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::DZVP, st, BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));}
}

TEST(M_LibCint, matrix_1E_matches_scalar)
{
    Molecule* h2o = MakeWater();
    rvec_t exps{1.0, 0.25};
    Orbital_IBS ibs(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), exps, 2, h2o);                           // s + p + d (exercises the d reorder)
    LibCintEval lc(dynamic_cast<const PGData&>(ibs), h2o);
    ASSERT_EQ(lc.size(), ibs.GetNumFunctions());

    const BasisSet::Orbital_1E_IBS<double>& bs1e = ibs;
    rsmat_t So=lc.OverlapMatrix(), Ko=lc.KineticMatrix(), Vo=lc.NuclearMatrix(h2o);
    const rsmat_t S1e=bs1e.MakeOverlap(), K1e=bs1e.MakeKinetic();   // built once (the block's Make is uncached, Q1)
    for (size_t i=0;i<lc.size();++i)
        for (size_t j=i;j<lc.size();++j)
        {
            EXPECT_NEAR(So(i,j), S1e(i,j),    1e-10) << "overlap ("<<i<<","<<j<<")";
            EXPECT_NEAR(Ko(i,j), K1e(i,j),    1e-10) << "kinetic ("<<i<<","<<j<<")";
            EXPECT_NEAR(Vo(i,j), bs1e.MakeNuclear(h2o)(i,j), 1e-10) << "nuclear ("<<i<<","<<j<<")";
        }
}

// Cartesian g (LMax=4) through the M&D engine vs libcint (OpenWork §3 "l=4 (g) shells", 2026-10-21): the g row is
// the first one no CP2K/QE gate exercises, so libcint is its oracle before a g LMultiplet is trusted in a lattice run.
TEST(M_LibCint, matrix_1E_matches_scalar_g)
{
    Molecule* h2o = MakeWater();
    rvec_t exps{1.2, 0.4};
    Orbital_IBS ibs(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), exps, 4, h2o);                           // s..g
    LibCintEval lc(dynamic_cast<const PGData&>(ibs), h2o);
    ASSERT_EQ(lc.size(), ibs.GetNumFunctions());

    const BasisSet::Orbital_1E_IBS<double>& bs1e = ibs;
    rsmat_t So=lc.OverlapMatrix(), Ko=lc.KineticMatrix(), Vo=lc.NuclearMatrix(h2o);
    const rsmat_t S=bs1e.MakeOverlap(), K=bs1e.MakeKinetic(), V=bs1e.MakeNuclear(h2o);
    for (size_t i=0;i<lc.size();++i)
        for (size_t j=i;j<lc.size();++j)
        {
            EXPECT_NEAR(So(i,j), S(i,j), 1e-10) << "overlap ("<<i<<","<<j<<")";
            EXPECT_NEAR(Ko(i,j), K(i,j), 1e-9)  << "kinetic ("<<i<<","<<j<<")";
            EXPECT_NEAR(Vo(i,j), V(i,j), 1e-9)  << "nuclear ("<<i<<","<<j<<")";
        }
}

TEST(M_LibCint, matrix_3C_4C_match_scalar)
{
    Molecule* h2o = MakeWater();
    rvec_t exps{1.0, 0.25};
    Orbital_IBS ibs(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), exps, 1, h2o);                           // s + p (keeps the dense 4C tensor small)
    LibCintEval lc(dynamic_cast<const PGData&>(ibs), h2o);

    // 4-centre (HF): partner = self.  Reference = the public, energy-validated scalar Direct/Exchange.
    const BasisSet::Orbital_ERI4_IBS<double>& hf = ibs;
    EXPECT_LT(fnorm(lc.DirectMatrix(lc),   hf.Direct(ibs)),   1e-10);
    EXPECT_LT(fnorm(lc.ExchangeMatrix(lc), hf.Exchange(ibs)), 1e-10);

    // 3-centre (DFT): a real Coulomb-fit basis from the orbital IBS; reference = public Overlap3C/Repulsion3C.
    auto  cdfit = BasisSet::RequireDFT(&*FitSource(h2o), "test").CreateCDFitBasisSet(h2o, {});
    const BasisSet::FitQuadrature vxcq=MakeMeshMaker(*h2o)->Make(qcMesh::MeshParams{.radial=qcMesh::RadialKind::MHL, .nRadial=30, .mhl_m=2, .mhl_alpha=2.0, .angular=qcMesh::AngularKind::Lebedev, .angularDegree=3, .beckeOrder=3}, qcMesh::NoSymmetry());
    auto vxcfit = BasisSet::RequireDFT(&*FitSource(h2o), "test").CreateVxcFitBasisSet(h2o, BasisSet::VxcFit::Auxiliary, {.quad=&vxcq});
    LibCintEval lcdfit(dynamic_cast<const PGData&>(*cdfit), h2o);
    LibCintEval lvxcfit(dynamic_cast<const PGData&>(*vxcfit), h2o);
    const BasisSet::Orbital_DFT_IBS<double>& dft = ibs;
    EXPECT_LT(fnorm(lc.OverlapThreeC_Matrix(lvxcfit),   *Overlap3COf(dft, *vxcfit)),   1e-10);
    EXPECT_LT(fnorm(lc.RepulsionThreeC_Matrix(lcdfit), *Repulsion3COf(dft, *cdfit)), 1e-10);
    delete vxcfit;
    delete  cdfit;
}

// Spherical grid-eval (an HF run samples rho on a mesh for its D-MINDRHO residual, so the spherical libcint oracle needs
// it): the values and gradients, integrated on a mesh, must reproduce libcint's OWN spherical overlap and kinetic
// (<grad i|grad j> = <-nabla^2>) matrices -- that pins the cart->sph map, the order and the normalization together, with no
// convention-matching of our own.  ONE off-origin atom, so every product is a polynomial of degree <= 6 on one centre and
// Lebedev 35 is exact: the residual is radial quadrature only (on water the Becke partition of the cross-centre products
// leaves ~1e-6, which would hide a small convention error).  LMax=3: f is the first LMultiplet whose cart->sph map is not a
// relabelling of a few monomials.
TEST(M_LibCint, spherical_grid_eval_matches_matrices)
{
    Molecule* o = new Molecule;
    o->Insert(Site{8, rvec3_t(0.3, -0.2, 0.5)});     // off the origin: exercises the r - R_A shift
    rvec_t exps{1.0, 0.3};
    Orbital_IBS ibs(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), exps, 3, o);                             // s..f
    LibCintEval lc(dynamic_cast<const PGData&>(ibs), o);
    lc.Init(o, true);                                        // re-pack as libcint-native spherical
    const size_t n=lc.size();
    ASSERT_EQ(n, (1+3+5+7)*exps.size());

    const qcMesh::Mesh m=MakeMesh(*o, qcMesh::MeshParams{.radial=qcMesh::RadialKind::MHL, .nRadial=120, .mhl_m=2,
                                     .mhl_alpha=2.0, .angular=qcMesh::AngularKind::Lebedev, .angularDegree=35, .beckeOrder=3});
    rmat_t S(n,n,0.0), K(n,n,0.0);
    for (size_t g=0; g<m.size(); ++g)
    {
        const rvec_t     f =lc.SphericalValues  (m.Points()[g]);
        const rvec3vec_t df=lc.SphericalGradient(m.Points()[g]);
        const double w=m.Weights()[g];
        for (size_t i=0;i<n;++i)
            for (size_t j=i;j<n;++j)
            {
                S(i,j)+=w*f[i]*f[j];
                K(i,j)+=w*(df[i]*df[j]);
            }
    }
    const rsmat_t So=lc.OverlapMatrix(), Ko=lc.KineticMatrix();
    for (size_t i=0;i<n;++i)
        for (size_t j=i;j<n;++j)
        {
            EXPECT_NEAR(S(i,j), So(i,j), 1e-10) << "overlap ("<<i<<","<<j<<")";
            EXPECT_NEAR(K(i,j), Ko(i,j), 1e-9)  << "kinetic ("<<i<<","<<j<<")";
        }
    delete o;
}

// THE 1E GEOMETRY GRADIENTS (the analytic force's Pulay, kinetic and nuclear terms; doc/GeometryOptimizationPlan.md §4-§5): libcint's
// dM/dR_A against a central finite difference of OUR engine's matrices (McMurchie-Davidson) at moved atoms -- two engines, two methods.
// The nuclear matrix moves twice: its basis centres and its nuclei.  Translation invariance: the gradients sum to zero over the atoms.
TEST(M_LibCint, matrix_1E_geometry_gradients_match_finite_differences_of_the_MnD_matrices)
{
    Molecule* h2o = MakeWater();
    const rvec_t exps{1.0, 0.25};
    const size_t L=2;                                           // s + p + d (the d reorder and its renormalization)
    Orbital_IBS ibs(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), exps, L, h2o);
    LibCintEval lc(dynamic_cast<const PGData&>(ibs), h2o);
    const auto dS=lc.OverlapGradient(), dK=lc.KineticGradient(), dV=lc.NuclearGradient();
    const size_t nAtoms=h2o->GetNumAtoms(), n=lc.size();
    ASSERT_EQ(dS.size(), nAtoms);
    std::vector<rvec3_t> R0; h2o->ForEachSite([&](int, const rvec3_t& r, bool){ R0.push_back(r); });
    const double h=1e-4;
    double largest=0.0;
    for (size_t A=0;A<nAtoms;++A)
        for (int c=0;c<3;++c)
        {
            auto at=[&](double s)
            {
                auto R=R0;
                (c==0 ? R[A].x : c==1 ? R[A].y : R[A].z)+=s;
                std::shared_ptr<Structure> st=h2o->Clone(); st->MoveSites(R);
                Orbital_IBS b(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), exps, L, st.get());
                const BasisSet::Orbital_1E_IBS<double>& b1=b;
                return std::array<rsmat_t,3>{b1.MakeOverlap(), b1.MakeKinetic(), b1.MakeNuclear(st.get())};
            };
            const auto p=at(h), m=at(-h);
            for (size_t i=0;i<n;++i) for (size_t j=0;j<n;++j)
            {
                const double fS=(p[0](i,j)-m[0](i,j))/(2*h), fK=(p[1](i,j)-m[1](i,j))/(2*h), fV=(p[2](i,j)-m[2](i,j))/(2*h);
                EXPECT_NEAR(dS[A][c](i,j), fS, 1e-7) << "dS/dR atom " << A << " axis " << c << " (" << i << "," << j << ")";
                EXPECT_NEAR(dK[A][c](i,j), fK, 2e-7) << "dK/dR atom " << A << " axis " << c << " (" << i << "," << j << ")";
                EXPECT_NEAR(dV[A][c](i,j), fV, 2e-7) << "dV/dR atom " << A << " axis " << c << " (" << i << "," << j << ")";
                largest=std::max({largest, std::fabs(fS), std::fabs(fV)});
            }
        }
    EXPECT_GT(largest, 0.1) << "the derivatives tested are not trivially zero";
    for (int c=0;c<3;++c)
        for (size_t i=0;i<n;++i) for (size_t j=0;j<n;++j)
        {
            double s=0.0, k=0.0, v=0.0;
            for (size_t A=0;A<nAtoms;++A) { s+=dS[A][c](i,j); k+=dK[A][c](i,j); v+=dV[A][c](i,j); }
            EXPECT_NEAR(s, 0.0, 1e-12); EXPECT_NEAR(k, 0.0, 1e-11); EXPECT_NEAR(v, 0.0, 1e-11);
        }
}

// THE DUNLAP FORCE'S INTEGRALS, contracted: Σ D_ij c_k ∂(ij|k)/∂R_A and Σ c_k c_l ∂(k|l)/∂R_A, against a central finite difference of our
// engine's (MnD) contractions at moved atoms, with a random symmetric D and random c (no SCF: the integrals alone).  The 2-centre
// metric itself is gated against the fit basis's own Repulsion first.
TEST(M_LibCint, coulomb_fit_geometry_gradients_match_finite_differences_of_the_MnD_contractions)
{
    Molecule* h2o = MakeWater();
    const rvec_t exps{1.0, 0.25};
    auto build=[&](const Structure* st)
    {
        auto ibs=std::make_unique<Orbital_IBS>(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), exps, 1, st);                 // s + p
        std::unique_ptr<BasisSet::rFIT_CD_ABS> fit(BasisSet::RequireDFT(&*FitSource(st), "test").CreateCDFitBasisSet(st, {}));
        return std::pair{std::move(ibs), std::move(fit)};
    };
    auto [ibs, fit]=build(h2o);
    LibCintEval lc(dynamic_cast<const PGData&>(*ibs), h2o), lf(dynamic_cast<const PGData&>(*fit), h2o);
    const size_t n=lc.size(), nf=lf.size();
    const auto& metric=dynamic_cast<const BasisSet::FIT_CD_NonOrtho&>(*fit).Repulsion();
    {
        const rsmat_t M2=lf.RepulsionTwoC_Matrix();
        double worst=0.0; for (size_t k=0;k<nf;++k) for (size_t l=0;l<nf;++l) worst=qchem::NanMax(worst, std::fabs(M2(k,l)-metric(k,l)));
        EXPECT_LT(worst, 1e-10) << "the 2-centre Coulomb metric";
    }

    std::mt19937 rng(7); std::uniform_real_distribution<double> u(-1.0, 1.0);
    rmat_t D(n, n); for (size_t i=0;i<n;++i) for (size_t j=0;j<=i;++j) D(i,j)=D(j,i)=u(rng);
    rvec_t c(nf);   for (size_t k=0;k<nf;++k) c[k]=u(rng);
    const auto g3=lc.RepulsionThreeC_Gradient(lf, D, c), g2=lf.RepulsionTwoC_Gradient(c);
    auto contractions=[&](const Structure* st)
    {
        auto [b, f]=build(st);
        const BasisSet::Orbital_DFT_IBS<double>& dft=*b;
        const auto P=*Repulsion3COf(dft, *f);
        double s3=0.0; for (size_t k=0;k<nf;++k) for (size_t i=0;i<n;++i) for (size_t j=0;j<n;++j) s3+=D(i,j)*c[k]*P.dense[k](i,j);
        const auto& G=dynamic_cast<const BasisSet::FIT_CD_NonOrtho&>(*f).Repulsion();
        double s2=0.0; for (size_t k=0;k<nf;++k) for (size_t l=0;l<nf;++l) s2+=c[k]*c[l]*G(k,l);
        return std::pair{s3, s2};
    };
    std::vector<rvec3_t> R0; h2o->ForEachSite([&](int, const rvec3_t& r, bool){ R0.push_back(r); });
    const double h=1e-4;
    double largest=0.0;
    for (size_t A=0;A<R0.size();++A)
        for (int x=0;x<3;++x)
        {
            auto at=[&](double s){ auto R=R0; (x==0 ? R[A].x : x==1 ? R[A].y : R[A].z)+=s; std::shared_ptr<Structure> st=h2o->Clone(); st->MoveSites(R); return contractions(st.get()); };
            const auto p=at(h), m=at(-h);
            const double f3=(p.first-m.first)/(2*h), f2=(p.second-m.second)/(2*h);
            const double a3 = x==0 ? g3[A].x : x==1 ? g3[A].y : g3[A].z, a2 = x==0 ? g2[A].x : x==1 ? g2[A].y : g2[A].z;
            EXPECT_NEAR(a3, f3, 1e-6*std::max(1.0, std::fabs(f3))) << "Σ D c ∂(ij|k)/∂R, atom " << A << " axis " << x;
            EXPECT_NEAR(a2, f2, 1e-6*std::max(1.0, std::fabs(f2))) << "Σ c c ∂(k|l)/∂R, atom " << A << " axis " << x;
            largest=std::max({largest, std::fabs(f3), std::fabs(f2)});
        }
    EXPECT_GT(largest, 0.1) << "the contractions move with the atoms";
    rvec3_t s3(0,0,0), s2(0,0,0); for (size_t A=0;A<R0.size();++A) { s3+=g3[A]; s2+=g2[A]; }
    EXPECT_LT(norm(s3), 1e-9); EXPECT_LT(norm(s2), 1e-9);
}

// THE COULOMB FIT'S INTEGRALS UP TO l = 6 (the user's ruling on the generated fit basis, 2026-12-26; doc/Records/GeneratedFitBasis.md §5: a
// product of two d shells is a g function, of two f shells an i function).  <ab|k> by the group blocks the fit tensor is built from, and
// (k|l), against libcint's int3c2e / int2c2e, each fit l judged against its own largest entry.  Until this day our side stopped at l = 3
// (Hermite1's fixed table).  Two atoms off every axis, so no entry vanishes by symmetry; orbitals to g (uranium's molopt set has one),
// so the top corner is g x g x i (R_NLM to order 14): the case the asserts-live (RelChecked) tier needs to exercise every table index of the path.
namespace
{
using MnDEval = BasisSet::Gaussian::Evaluators::PG_Cart_MnD::NR_Evaluator;

Molecule OffAxisOH()
{
    Molecule m;
    m.Insert(Site{.Z=8, .R={0.1,-0.2, 0.3}});
    m.Insert(Site{.Z=1, .R={0.7, 1.1,-0.9}});
    return m;
}
constexpr size_t kTopFitL=6;
const rvec_t theOrbitalExponents{0.9}, theFitExponents{1.4};
} //namespace

TEST(M_LibCint, coulomb_fit_integrals_match_through_l6)
{
    const Molecule oh=OffAxisOH();
    const Orbital_IBS orb(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), theOrbitalExponents, 4,        &oh);   // s..g
    const Orbital_IBS fit(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), theFitExponents,     kTopFitL, &oh);   // s..i
    const auto& e=dynamic_cast<const MnDEval&>(orb); const auto& f=dynamic_cast<const MnDEval&>(fit);   // a test may cheat
    const LibCintEval lc(dynamic_cast<const PGData&>(orb), &oh), lf(dynamic_cast<const PGData&>(fit), &oh);
    ASSERT_EQ(lc.size(), e.size()); ASSERT_EQ(lf.size(), f.size());

    std::array<double,kTopFitL+1> worst3{}, largest3{}, worst2{}, largest2{};
    auto l=[&](size_t k){ return size_t(f.pols[k].GetTotalL()); };
    const auto R=lc.RepulsionThreeC_Matrix(lf);
    const auto &G=e.LContractionGroups(), &GF=f.LContractionGroups();
    const auto  S=e.LMultipletRanges(), SF=f.LMultipletRanges();
    std::vector<double> out;
    for (size_t ga=0;ga<G.size();ga++) for (size_t gb=0;gb<G.size();gb++) for (size_t gc=0;gc<GF.size();gc++)
    {
        // One exponent per l and centre: every group is one LMultiplet.
        ASSERT_EQ(G[ga].second-G[ga].first, 1u); ASSERT_EQ(GF[gc].second-GF[gc].first, 1u);
        const auto [a0,a1]=S[G[ga].first]; const auto [b0,b1]=S[G[gb].first]; const auto [c0,c1]=SF[GF[gc].first];
        out.assign((a1-a0)*(b1-b0)*(c1-c0), 0.0);
        e.RepulsionThreeCGroupBlock(ga, e, gb, f, gc, out.data());
        size_t q=0;
        for (size_t a=a0;a<a1;a++) for (size_t b=b0;b<b1;b++) for (size_t c=c0;c<c1;c++,q++)
        {
            worst3  [l(c)]=qchem::NanMax(worst3  [l(c)], std::fabs(out[q]-R.dense[c](a,b)));
            largest3[l(c)]=qchem::NanMax(largest3[l(c)], std::fabs(R.dense[c](a,b)));
        }
    }
    const rsmat_t M=lf.RepulsionTwoC_Matrix(), Mq=BasisSet::Gaussian::MnD_Engine().Coulomb2C(f.Functions());
    for (size_t k=0;k<f.size();k++) for (size_t m=k;m<f.size();m++)
    {
        const size_t top=std::max(l(k),l(m));
        worst2  [top]=qchem::NanMax(worst2  [top], std::fabs(Mq(k,m)-M(k,m)));
        largest2[top]=qchem::NanMax(largest2[top], std::fabs(M(k,m)));
    }
    for (size_t L=0;L<=kTopFitL;L++)
    {
        std::printf("  [fit l=%zu] <ab|k> %.1e of %.1e, (k|l) %.1e of %.1e\n", L, worst3[L], largest3[L], worst2[L], largest2[L]);
        EXPECT_GT(largest3[L], 1e-2) << "l=" << L << ": the 3-centre block compared is not trivially zero";
        EXPECT_LE(worst3[L], 1e-12*largest3[L]) << "<ab|k>, fit l=" << L;
        EXPECT_LE(worst2[L], 1e-12*largest2[L]) << "(k|l), top l=" << L;
    }
}

// The same integrals' geometry pullbacks (the Dunlap force, Enzyme over MnD) through l = 6 against libcint's analytic ip1 / ip2.
TEST(M_LibCint, coulomb_fit_pullbacks_match_through_l6)
{
    const Molecule oh=OffAxisOH();
    const Orbital_IBS orb(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), theOrbitalExponents, 2,        &oh);   // s..d
    const Orbital_IBS fit(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), theFitExponents,     kTopFitL, &oh);   // s..i
    const auto& e=dynamic_cast<const MnDEval&>(orb); const auto& f=dynamic_cast<const MnDEval&>(fit);
    const LibCintEval lc(dynamic_cast<const PGData&>(orb), &oh), lf(dynamic_cast<const PGData&>(fit), &oh);
    std::mt19937 rng(11); std::uniform_real_distribution<double> u(-1.0, 1.0);
    rmat_t D(e.size(), e.size()); for (size_t i=0;i<e.size();i++) for (size_t j=0;j<=i;j++) D(i,j)=D(j,i)=u(rng);
    for (size_t L=4;L<=kTopFitL;L++)
    {
        rvec_t c(f.size()); for (size_t k=0;k<f.size();k++) c[k]= size_t(f.pols[k].GetTotalL())==L ? u(rng) : 0.0;   // one l at a time
        rsmat_t A(f.size()); for (size_t k=0;k<f.size();k++) for (size_t m=k;m<f.size();m++) A(k,m)=c[k]*c[m];
        const auto g3=e.RepulsionThreeCPullback(f, D, c, &oh), g2=f.RepulsionTwoCPullback(A, &oh);
        const auto r3=lc.RepulsionThreeC_Gradient(lf, D, c),   r2=lf.RepulsionTwoC_Gradient(c);
        double d3=0.0, s3=0.0, d2=0.0, s2=0.0;
        for (size_t a=0;a<r3.size();a++)
        {
            d3=qchem::NanMax(d3, norm(g3[a]-r3[a])); s3=qchem::NanMax(s3, norm(r3[a]));
            d2=qchem::NanMax(d2, norm(g2[a]-r2[a])); s2=qchem::NanMax(s2, norm(r2[a]));
        }
        std::printf("  [fit pullback l=%zu] 3-centre %.1e of %.1e, 2-centre %.1e of %.1e\n", L, d3, s3, d2, s2);
        EXPECT_GT(s3, 1e-2); EXPECT_GT(s2, 1e-2);
        EXPECT_LE(d3, 1e-10*s3) << "Σ D c ∂(ij|k)/∂R, fit l=" << L;
        EXPECT_LE(d2, 1e-10*s2) << "Σ c c ∂(k|l)/∂R, fit l=" << L;
    }
}

// THE SPHERICAL FIT INTEGRALS.  The two engines order the harmonics differently, so the reference is the Cartesian matrices (gated against MnD above)
// carried through the map from the Cartesian to the spherical functions.  The map is checked first, against the functions' values at points.
namespace
{
//! T: spherical function p = Σ_c T(p,c) (normalized Cartesian function c).
rmat_t SphericalFromCartesian(const LibCintEval& sph, const LibCintEval& cart)
{
    rmat_t T(sph.size(), cart.size(), 0.0);
    const auto s=sph.DeliveredFunctions(), c=cart.DeliveredFunctions();
    const auto &sm=s.LMultiplets(), &cm=c.LMultiplets();
    EXPECT_EQ(sm.size(), cm.size());
    //! Function g over monomial k of its LMultiplet, the norm included.
    auto entry=[](const auto& list, const auto& m, size_t g, size_t k)
        {return list.Norms()[g]*(m.IsIdentity() ? (g-m.begin==k ? 1.0 : 0.0) : m.S[(g-m.begin)*m.monomials.size()+k]);};
    for (size_t m=0;m<sm.size();m++)
    {
        for (size_t p=sm[m].begin;p<sm[m].end;p++)
            for (size_t q=cm[m].begin;q<cm[m].end;q++)
                for (size_t k=0;k<sm[m].monomials.size();k++)
                    if (const double norm=entry(c,cm[m],q,k); norm!=0.0) T(p,q)=entry(s,sm[m],p,k)/norm;
    }
    return T;
}
struct Forms
{
    Orbital_IBS mnd;
    LibCintEval cart, sph;
    rmat_t      T;
    Forms(const rvec_t& exponents, size_t L, const Structure* st)
        : mnd(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), exponents, L, st)
        , cart(dynamic_cast<const PGData&>(mnd), st), sph(dynamic_cast<const PGData&>(mnd), st)
    {
        sph.Init(st, true);
        T=SphericalFromCartesian(sph, cart);
    }
};
template <class A, class B> double Worst(const A& a, const B& b)
{
    EXPECT_EQ(a.rows(), b.rows()); EXPECT_EQ(a.columns(), b.columns());
    double w=0.0;
    for (size_t i=0;i<a.rows();i++) for (size_t j=0;j<a.columns();j++) w=qchem::NanMax(w, std::fabs(a(i,j)-b(i,j)));
    return w;
}
template <class A> double Largest(const A& a) {double w=0.0; for (size_t i=0;i<a.rows();i++) for (size_t j=0;j<a.columns();j++) w=qchem::NanMax(w, std::fabs(a(i,j))); return w;}
rmat_t Mapped(const rmat_t& A, const rmat_t& M, const rmat_t& B) {const rmat_t AM=A*M; return rmat_t(AM*blazem::trans(B));}
} //namespace

TEST(M_LibCint, the_cartesian_form_is_the_function_at_every_point)
{
    const Molecule oh=OffAxisOH();
    const Forms f(theFitExponents, kTopFitL, &oh);
    std::mt19937 rng(3); std::uniform_real_distribution<double> u(-2.0, 2.0);
    for (int n=0;n<20;n++)
    {
        const rvec3_t r(u(rng),u(rng),u(rng));
        const rvec_t mapped=f.T*f.mnd(r), direct=f.sph.SphericalValues(r);
        // 1e-9: MnD's values are screened to zero below 1e-10 a function.
        for (size_t i=0;i<direct.size();i++) EXPECT_NEAR(mapped[i], direct[i], 1e-9) << "function " << i << ", point " << n;
    }
}

TEST(M_LibCint, spherical_fit_integrals_are_the_mapped_cartesian_ones_through_l6)
{
    const Molecule oh=OffAxisOH();
    const Forms orb(theOrbitalExponents, 3, &oh), fit(theFitExponents, kTopFitL, &oh), other(rvec_t{0.5}, 3, &oh);
    auto close=[](const auto& a, const auto& b, const char* what){ EXPECT_GT(Largest(b), 1e-2) << what; EXPECT_LE(Worst(a,b), 1e-12*Largest(b)) << what; };

    const rmat_t M(fit.cart.RepulsionTwoC_Matrix());
    close(rmat_t(fit.sph.RepulsionTwoC_Matrix()), Mapped(fit.T,M,fit.T), "(k|l)");
    const rmat_t X=fit.cart.RepulsionTwoC_Matrix(other.cart);
    close(X, BasisSet::Gaussian::MnD_Engine().Coulomb2C(dynamic_cast<const MnDEval&>(fit.mnd).Functions(), dynamic_cast<const MnDEval&>(other.mnd).Functions()), "(k|l') against MnD");
    close(fit.sph.RepulsionTwoC_Matrix(other.sph), Mapped(fit.T,X,other.T), "(k|l')");

    const auto Cc=orb.cart.RepulsionThreeC_Matrix(fit.cart), Oc=orb.cart.OverlapThreeC_Matrix(fit.cart);
    const auto Ss=orb.sph .RepulsionThreeC_Matrix(fit.sph),  Os=orb.sph .OverlapThreeC_Matrix(fit.sph), Sc=orb.sph.RepulsionThreeC_Matrix(fit.cart);
    ASSERT_EQ(Ss.dense.size(), fit.sph.size()); ASSERT_EQ(Sc.dense.size(), fit.cart.size());
    std::vector<rmat_t> CoulombOf, OverlapOf;   // the orbitals mapped, the fit function still Cartesian
    double top=0.0, topO=0.0, worstSc=0.0, worstSs=0.0, worstOs=0.0;
    for (size_t c=0;c<fit.cart.size();c++)
    {
        CoulombOf.push_back(Mapped(orb.T,rmat_t(Cc.dense[c]),orb.T)); OverlapOf.push_back(Mapped(orb.T,rmat_t(Oc.dense[c]),orb.T));
        top=qchem::NanMax(top, Largest(CoulombOf[c])); topO=qchem::NanMax(topO, Largest(OverlapOf[c]));
        worstSc=qchem::NanMax(worstSc, Worst(Sc.dense[c],CoulombOf[c]));
    }
    for (size_t p=0;p<fit.sph.size();p++)
    {
        rmat_t C(orb.sph.size(),orb.sph.size(),0.0), O(C);
        for (size_t c=0;c<fit.cart.size();c++) if (fit.T(p,c)!=0.0) { C+=fit.T(p,c)*CoulombOf[c]; O+=fit.T(p,c)*OverlapOf[c]; }
        worstSs=qchem::NanMax(worstSs, Worst(Ss.dense[p],C)); worstOs=qchem::NanMax(worstOs, Worst(Os.dense[p],O));
    }
    EXPECT_GT(top, 1e-1); EXPECT_GT(topO, 1e-2);
    EXPECT_LE(worstSc, 1e-12*top)  << "<ab|k>, spherical orbitals, a Cartesian fit";
    EXPECT_LE(worstSs, 1e-12*top)  << "<ab|k>, all spherical";
    EXPECT_LE(worstOs, 1e-12*topO) << "<abk>, all spherical";

    EXPECT_THROW((void)orb.cart.RepulsionThreeC_Matrix(fit.sph),  std::logic_error);
    EXPECT_THROW((void)orb.sph .OverlapThreeC_Matrix  (fit.cart), std::logic_error);
    EXPECT_THROW((void)fit.sph .RepulsionTwoC_Matrix  (fit.cart), std::logic_error);
    const Molecule water=qchem::StructureData::GetMolecule("H2O");
    const Forms elsewhere(theFitExponents, 1, &water);
    EXPECT_THROW((void)orb.cart.RepulsionThreeC_Matrix(elsewhere.cart), std::invalid_argument) << "the two evaluators must share their atoms";
    EXPECT_THROW((void)LibCintEval(dynamic_cast<const PGData&>(orb.mnd), &water), std::invalid_argument) << "a function off every atom";
}

// Each function's integral over space: the overlap with an s function so diffuse it is constant, which is libcint's own answer.
TEST(M_LibCint, charges_are_the_overlaps_with_a_constant)
{
    const Molecule oh=OffAxisOH();
    const double tiny=1e-14;   // e^{-tiny r²} is 1 to roundoff over the functions
    const Forms f(theFitExponents, kTopFitL, &oh);
    Orbital_IBS both(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), std::vector<BasisSet::Gaussian::PG_Cart::ContractedLMultiplet>{
        {rvec3_t(0.1,-0.2,0.3), 0, rvec_t{tiny}, rvec_t{1.0}}, {rvec3_t(0.7,1.1,-0.9), 2, rvec_t{1.4}, rvec_t{1.0}}, {rvec3_t(0.7,1.1,-0.9), 6, rvec_t{1.4}, rvec_t{1.0}}});
    const LibCintEval lc(dynamic_cast<const PGData&>(both), &oh);
    const rsmat_t S=lc.OverlapMatrix();
    const rvec_t  q=lc.Charges();
    const double  norm=std::pow(2.0*tiny/std::numbers::pi, 0.75);   // of the s function
    double largest=0.0;
    for (size_t i=1;i<lc.size();i++) { EXPECT_NEAR(q[i], S(0,i)/norm, 1e-10) << "function " << i; largest=std::max(largest, std::fabs(q[i])); }
    EXPECT_GT(largest, 0.1);

    const rvec_t cart=f.cart.Charges(), sph=f.sph.Charges(), mapped=f.T*cart;
    for (size_t i=0;i<sph.size();i++) EXPECT_NEAR(sph[i], mapped[i], 1e-12) << "spherical function " << i;
}
