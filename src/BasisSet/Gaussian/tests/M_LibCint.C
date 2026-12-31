// File: BasisSet/Gaussian/tests/M_LibCint.C
// libcint against our own engine beyond the plain matrices (those: M_IntegralEngine.C): the geometry gradients of every integral a force reads, and
// the functions' values on a mesh.
#include "gtest/gtest.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <string>
#include <random>
#include <utility>
#include <vector>

import qchem.StructureData;
import qchem.BasisSet.Gaussian.MnD_Engine;
import qchem.BasisSet.Gaussian.LibCint_Engine;
import qchem.BasisSet.Gaussian.Point.PG_Spherical;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.PGData;     // PGData (the IBS IS-A one)
import qchem.BasisSet.Gaussian.Evaluators.PG_LibCint;        // the gradients under test
import qchem.BasisSet.Gaussian.Point.Factory;   // the whole set a fit comes from
import qchem.BasisSet;   // RequireDFT
import qchem.BasisSet.Gaussian.PG_Cart;                           // Orbital_IBS (M&D reference)
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD;            // NR_Evaluator: the group blocks and pullbacks the Coulomb fit runs on
import qchem.BasisSet.Orbital_1E_IBS;
import qchem.BasisSet.Orbital_DFT_IBS;
import qchem.BasisSet.PairProjection;
import qchem.Structure;
import qchem.Types;
import qchem.Blaze;
import qchem.VectorFunction;
import qchem.MeshFactory;   // MakeMesh
import qchem.BasisSet.Internal.ThreeCentreSource;   // the per-block tables' faces (tests may cheat)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
using qchem::BasisSet::Gaussian::MakeMnD_Engine;

namespace
{
//! One orbital block's own table against an analytic fit (the face \c BasisSet_DFT gathers them through).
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

// The functions a run samples on a mesh are the functions libcint integrates: a spherical block's values and gradients, integrated on a mesh, against
// libcint's overlap and kinetic (<grad i|grad j> = <-nabla^2>) matrices.  That pins the order, the harmonics and the norms together, without our own
// integrals.  ONE off-origin atom, so every product is a polynomial of degree <= 6 on one centre and Lebedev 35 is exact: the residual is radial
// quadrature only.  l goes to 3: f is the first whose harmonics are not a relabelling of a few monomials.
TEST(M_LibCint, a_spherical_blocks_values_integrate_to_libcints_matrices)
{
    Molecule o;
    o.Insert(Site{8, rvec3_t(0.3, -0.2, 0.5)});     // off the origin: exercises the r - R_A shift
    const BasisSet::Gaussian::PG_Spherical::Orbital_IBS block(std::make_shared<::qchem::BasisSet::BasisCache>(), BasisSet::Gaussian::MakeLibCint_Engine(), rvec_t{1.0, 0.3}, 3, &o);
    const size_t n=block.GetNumFunctions();
    ASSERT_EQ(n, (1+3+5+7)*2);

    const qcMesh::Mesh m=MakeMesh(o, qcMesh::MeshParams{.radial=qcMesh::RadialKind::MHL, .nRadial=120, .mhl_m=2,
                                     .mhl_alpha=2.0, .angular=qcMesh::AngularKind::Lebedev, .angularDegree=35, .beckeOrder=3});
    rmat_t S(n,n,0.0), K(n,n,0.0);
    for (size_t g=0; g<m.size(); ++g)
    {
        const rvec_t     f =block(m.Points()[g]);
        const rvec3vec_t df=block.Gradient(m.Points()[g]);
        const double w=m.Weights()[g];
        for (size_t i=0;i<n;++i)
            for (size_t j=i;j<n;++j)
            {
                S(i,j)+=w*f[i]*f[j];
                K(i,j)+=w*(df[i]*df[j]);
            }
    }
    const BasisSet::Orbital_1E_IBS<double>& oneElectron=block;
    const rsmat_t So=oneElectron.MakeOverlap(), Ko=oneElectron.MakeKinetic();
    for (size_t i=0;i<n;++i)
    {
        EXPECT_NEAR(So(i,i), 1.0, 1e-12) << "norm " << i;
        for (size_t j=i;j<n;++j)
        {
            EXPECT_NEAR(S(i,j), So(i,j), 1e-9) << "overlap ("<<i<<","<<j<<")";
            EXPECT_NEAR(K(i,j), Ko(i,j), 1e-9) << "kinetic ("<<i<<","<<j<<")";
        }
    }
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
        std::unique_ptr<BasisSet::rFIT_CD_ABS> fit(BasisSet::RequireDFT(&*FitSource(st), "test").CreateCDFitBasisSet(st, {.fitFile="A1_coul"}));
        return std::pair{std::move(ibs), std::move(fit)};
    };
    auto [ibs, fit]=build(h2o);
    LibCintEval lc(dynamic_cast<const PGData&>(*ibs), h2o), lf(dynamic_cast<const PGData&>(*fit), h2o);
    const size_t n=lc.size(), nf=lf.size();
    const auto& metric=dynamic_cast<const BasisSet::FIT_CD_NonOrtho&>(*fit).Repulsion();
    {
        const rsmat_t M2=BasisSet::Gaussian::LibCint_Engine().Coulomb2C(dynamic_cast<const BasisSet::Gaussian::GaussianBlock&>(*fit).Functions());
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

// The Coulomb fit's geometry pullbacks (the Dunlap force, Enzyme over MnD) through l = 6 against libcint's analytic ip1 / ip2.  Two atoms off every axis,
// so no entry vanishes by symmetry.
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
