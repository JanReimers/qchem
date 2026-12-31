// File: BasisSet/Gaussian/tests/M_GeometryDerivatives.C  The derivative methods on the integral faces (GeometryOptimizationPlan §13.2),
// one unit gate per derivative method per family that implements it (the user, 2026-11-08: "we will need to make sure these are all
// correct").  FD tolerances are stated against the central difference's own truncation error, h²/6 |f‴|, at each test.
// - PointJets, filled with analytic s Gaussians through its test friend (no family's Forward exists yet): each function's jet, ρ's jet and
//   the density pullback against central finite differences, each point riding with its owner and each function with its centre.
// - PG_Cart's overlap / kinetic / nuclear pullbacks, asked of the faces the block already is: libcint's gradient matrices (gated in
//   M_LibCint.C) contracted with the adjoint; translation invariance; a mismatched adjoint throws.
// - PG_Cart's Coulomb-fit (Dunlap) pullbacks, MakeRepulsion3CPullback and its fit's MakeRepulsionPullback, against the central difference
//   of the same faces' contractions at displaced atoms; translation invariance; a mismatched adjoint throws.
// - The libcint ORACLES: the S/T/V, Coulomb-fit and ERI4 pullbacks, and the two PP primitives (the local short part's 3-centre overlap,
//   int3c1e_ip1; the KB projectors' overlap, int1e_ipovlp), contracted with an adjoint; translation invariance.
// - The SALC decorator's pullbacks (1E, and the ERI pair and whole-system ones) against the central difference of its OWN blocks' matrices,
//   the raw basis rebuilt at displaced atoms under the SAME SALC columns.
// - A family with no derivative yet answers Can...() false and refuses with NoGradient.
#include "gtest/gtest.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <memory>
#include <random>
#include <stdexcept>
#include <vector>
#include "forward.H"
import qchem.StructureData;
import qchem.BasisSet.Gaussian.MnD_Engine;
import qchem.BasisSet.IrrepBasisSet;
import qchem.BasisSet.Orbital_1E_IBS;
import qchem.BasisSet.Orbital_HF_IBS;                     // the ERI4 contractions + their pullbacks (the HF pieces)
import qchem.BasisSet.Orbital_DFT_IBS;                    // Repulsion3C + the Coulomb-fit faces (the Dunlap pieces)
import qchem.Mesh;                                        // qcMesh::MeshParams (the fit basis's own mesh, unused by the Coulomb metric)
import qchem.BasisSet.Gaussian.PG_Cart;
import qchem.BasisSet.Gaussian.Point.PG_Spherical;
import qchem.BasisSet.Gaussian.Point.PG_LibCint;               // its own hand Gradient(r) (the hand-gradient audit)
import qchem.BasisSet.Gaussian.Point.BasisFiles;          // BasisFile (the contracted dzvp)
import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.PGData;
import qchem.BasisSet.Gaussian.Evaluators.PG_LibCint;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD;          // NR_Evaluator: the PP primitives' pullbacks (the IBS IS-A one)
import qchem.Math.SolidHarmonics;                              // CartGaussian, YlmCartesian, MultiplyR2 (the PP field Gaussians)
import qchem.BasisSet.Gaussian.PG_Cart.Symmetry;               // ExtractAoLMultiplets, StructureToSymPoints (the SALC gate)
import qchem.BasisSet.Internal.SymmetryAdapted_IBS;
import qchem.BasisSet.IrrepFoldRecord;                          // MakePairWeights: a SALC block's D folded up (V-BLOCK-DENSITY-SEAL)
import qchem.BasisSet.Gaussian.Point.SymmetryAdaptedBasisSet;
import qchem.Symmetry.Molecule.SALC;                            // BuildAbelianGroup, BuildSALCs
import qchem.BasisSet.DeltaFit_IBS;                             // the folded Φ tables' gate: a hand-built UNFOLDED δ basis beside the factory's
import qchem.MeshFactory;                             // MakeMeshMaker: that gate's quadrature
import qchem.Symmetry.Factory;   // UnitFactory: the label of no symmetry
import qchem.Structure;
import qchem.Types;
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

namespace
{
// THREE s Gaussians, one per atom of a bent triatomic: φ_i(r) = exp(-α_i |r - R_i|²), ∇_r φ_i = -2 α_i (r - R_i) φ_i.
const std::vector<rvec3_t> kR={rvec3_t(0,0,0.2), rvec3_t(0,1.4,-0.9), rvec3_t(0.3,-1.3,-0.8)};
const double kAlpha[3]={0.9, 0.5, 0.7};
double Phi(const std::vector<rvec3_t>& R, size_t i, const rvec3_t& r) {const rvec3_t d=r-R[i]; return std::exp(-kAlpha[i]*(d*d));}
const std::vector<rvec3_t> kOffsets={rvec3_t(0.3,-0.2,0.1), rvec3_t(-0.4,0.5,0.2), rvec3_t(0.1,0.1,-0.6)};
rmat_t SomeD() { rmat_t D(3,3); const double v[9]={0.9,0.2,-0.1, 0.2,0.6,0.05, -0.1,0.05,0.4}; for (size_t k=0;k<9;k++) D(k/3,k%3)=v[k]; return D; }
double Rho(const std::vector<rvec3_t>& R, const rvec3_t& r, const rmat_t& D)
{ double s=0.0; for (size_t i=0;i<3;i++) for (size_t j=0;j<3;j++) s+=Phi(R,i,r)*D(i,j)*Phi(R,j,r); return s; }
double& C(rvec3_t& v, int k) {return k==0 ? v.x : k==1 ? v.y : v.z;}
double  C(const rvec3_t& v, int k) {return k==0 ? v.x : k==1 ? v.y : v.z;}
}

//! The friend (forward.H): fills a PointJets with the analytic functions above, at the points of one owner's slab.
class CentreJetsTests
{
public:
    static BasisSet::CentreJets<double> Analytic(const std::vector<rvec3_t>& R, size_t owner, const rvec3vec_t& pts)
    {
        BasisSet::CentreJets<double> J;
        auto t=J.Fill(owner, pts.size(), {0,1,2});
        for (size_t q=0;q<pts.size();q++) for (size_t i=0;i<3;i++)
        {
            const double f=Phi(R,i,pts[q]); const rvec3_t g=(-2.0*kAlpha[i]*f)*(pts[q]-R[i]);
            t.phi(q,i)=f; t.grad[0](q,i)=g.x; t.grad[1](q,i)=g.y; t.grad[2](q,i)=g.z;
        }
        return J;
    }
};

TEST(PointJets, AFunctionsAndADensitysJetsAreTheFiniteDifferenceWithThePointRidingWithItsOwner)
{
    const rmat_t D=SomeD();
    const double h=1e-6;
    for (size_t owner=0;owner<3;owner++)
    {
        rvec3vec_t pts(kOffsets.size()); for (size_t q=0;q<pts.size();q++) pts[q]=kR[owner]+kOffsets[q];
        const auto J=CentreJetsTests::Analytic(kR, owner, pts);
        ASSERT_EQ(J.NumPoints(), pts.size());
        for (size_t q=0;q<pts.size();q++)
        {
            const auto rho=J.Density(q, D);
            EXPECT_NEAR(rho.Value(), Rho(kR, pts[q], D), 1e-15);
            for (size_t A=0;A<3;A++) for (int k=0;k<3;k++)
            {
                auto p=kR, m=kR; C(p[A],k)+=h; C(m[A],k)-=h;
                const rvec3_t rp=p[owner]+kOffsets[q], rm=m[owner]+kOffsets[q];   // the point rides with its owner
                EXPECT_NEAR(C(rho.D(A),k), (Rho(p,rp,D)-Rho(m,rm,D))/(2*h), 1e-8) << "dρ/dR owner " << owner << " point " << q << " atom " << A << " axis " << k;
                for (size_t i=0;i<3;i++)
                    EXPECT_NEAR(C(J.Jet(q,i).D(A),k), (Phi(p,i,rp)-Phi(m,i,rm))/(2*h), 1e-8) << "dφ_" << i << "/dR atom " << A << " axis " << k;
            }
            EXPECT_LT(norm(J.Jet(q,owner).D(owner)), 1e-15) << "a function riding with its own point does not change";
        }
    }
}

TEST(PointJets, TheDensityPullbackIsTheWeightedSumOfTheDensityJets)
{
    const rmat_t D=SomeD();
    rvec3vec_t pts(kOffsets.size()); for (size_t q=0;q<pts.size();q++) pts[q]=kR[1]+kOffsets[q];
    const auto J=CentreJetsTests::Analytic(kR, 1, pts);
    rvec_t a(pts.size()); for (size_t q=0;q<a.size();q++) a[q]=0.3+0.2*q;
    rvec3vec_t F(3, rvec3_t(0,0,0)), G(3, rvec3_t(0,0,0));
    J.AddDensityPullback(D, a, F);
    for (size_t q=0;q<pts.size();q++) { const auto rho=J.Density(q,D); for (size_t A=0;A<3;A++) G[A]+=a[q]*rho.D(A); }
    for (size_t A=0;A<3;A++) EXPECT_LT(norm(F[A]-G[A]), 1e-14) << "atom " << A;
    rvec3_t sum(0,0,0); for (size_t A=0;A<F.size();A++) sum+=F[A];   // an index loop: Blaze iterators lack op!= here (CLAUDE.md)
    EXPECT_LT(norm(sum), 1e-14) << "translation invariance";
    rvec3vec_t small(2);
    EXPECT_THROW(J.AddDensityPullback(D, a, small), std::out_of_range);
    EXPECT_THROW(J.AddDensityPullback(D, rvec_t(2), F), std::invalid_argument);
}

// ORACLE (since 2026-11-13): PG_Cart's overlap, kinetic and nuclear pullbacks are Enzyme over the MnD kernel, so they AGREE with libcint's
// derivative integrals contracted with A (the nuclear one with the nuclei moving) to roundoff, not bit for bit.
TEST(GeometryDerivatives, PG_CartsPullbacksAgreeWithLibcintsGradientsContractedAndTranslationInvariant)
{
    double worstS=0.0, worstK=0.0, worstV=0.0;
    std::unique_ptr<Molecule> h2o(new Molecule(StructureData::GetMolecule("H2O")));
    const Orbital_IBS ibs(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), rvec_t{1.0, 0.25}, 2, h2o.get());
    const BasisSet::Orbital_1E_IBS<double>& block=ibs;   // a term holds this face; it asks it, no cast
    ASSERT_TRUE(block.CanPullbackOverlap() && block.CanPullbackKinetic() && block.CanPullbackNuclear());
    const size_t n=block.GetNumFunctions();
    std::mt19937 rng(11); std::uniform_real_distribution<double> U(-1,1);
    hmat_t<double> A(n); for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) A(i,j)=U(rng);
    const BasisSet::Gaussian::Evaluators::PG_LibCint::NR_Evaluator lc(dynamic_cast<const BasisSet::Gaussian::Evaluators::PG_Cart_MnD::PGData&>(ibs), h2o.get());
    const auto dS=lc.OverlapGradient(), dK=lc.KineticGradient(), dV=lc.NuclearGradient();
    const auto FS=block.MakeOverlapPullback(BasisSet::DensePairWeights<double>(A),h2o.get()), FK=block.MakeKineticPullback(BasisSet::DensePairWeights<double>(A),h2o.get()), FV=block.MakeNuclearPullback(BasisSet::DensePairWeights<double>(A),h2o.get());
    ASSERT_TRUE(FS && FK && FV);
    ASSERT_EQ(FS->size(), h2o->GetNumAtoms());
    rvec3_t sS(0,0,0), sK(0,0,0), sV(0,0,0);
    for (size_t at=0;at<FS->size();at++)
    {
        for (int k=0;k<3;k++)
        {
            double s=0, kk=0, v=0;
            for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) { s+=A(i,j)*dS[at][k](i,j); kk+=A(i,j)*dK[at][k](i,j); v+=A(i,j)*dV[at][k](i,j); }
            EXPECT_NEAR(C((*FS)[at],k), s,  1e-11*std::max(1.0,std::fabs(s)));  worstS=qchem::NanMax(worstS,std::fabs(C((*FS)[at],k)-s));
            EXPECT_NEAR(C((*FK)[at],k), kk, 1e-11*std::max(1.0,std::fabs(kk))); worstK=qchem::NanMax(worstK,std::fabs(C((*FK)[at],k)-kk));
            // V at 1e-9, not 1e-11: the two engines' Boys F_j differ (MnD's tabulated Taylor vs libcint's own), so their nuclear VALUES agree
            // to ~1e-10 per element (M_LibCint.matrix_1E_matches_scalar's tolerance); measured 1.6e-10 contracted.  The force's own
            // correctness is the FD gate below and KetGradient.TheNuclearTwin...: it differentiates MnD's energy, Boys table included.
            EXPECT_NEAR(C((*FV)[at],k), v,  1e-9*std::max(1.0,std::fabs(v)));   worstV=qchem::NanMax(worstV,std::fabs(C((*FV)[at],k)-v));
        }
        sS+=(*FS)[at]; sK+=(*FK)[at]; sV+=(*FV)[at];
    }
    EXPECT_LT(norm(sS), 1e-11); EXPECT_LT(norm(sK), 1e-10); EXPECT_LT(norm(sV), 1e-10);
    std::printf("  [MnD vs libcint] worst |Enzyme-MnD - libcint| contracted: S %.2e, T %.2e, V %.2e\n", worstS, worstK, worstV);
    EXPECT_THROW((void)block.MakeOverlapPullback(BasisSet::DensePairWeights<double>(hmat_t<double>(n+1)), h2o.get()), std::invalid_argument) << "a mismatched adjoint throws";
}

namespace
{
std::unique_ptr<Molecule> Water() {return std::make_unique<Molecule>(StructureData::GetMolecule("H2O"));}
std::vector<rvec3_t> Sites(const Structure& st) {std::vector<rvec3_t> R; st.ForEachSite([&](int, const rvec3_t& r, bool){ R.push_back(r); }); return R;}
//! The contracted DZVP block of \a st (s, p, d LMultiplets, contracted Cartesian Gaussians).
//! \a cache = the parent's: two blocks an ERI4 pairs must share one (the pair lives in the parent's cache, plan S3a).
std::unique_ptr<Orbital_IBS> Dzvp(const Structure* st, std::shared_ptr<::qchem::BasisSet::BasisCache> cache=std::make_shared<::qchem::BasisSet::BasisCache>())
{
    BasisSet::Gaussian::Gaussian94Reader reader(BasisSet::Gaussian::BasisFile("dzvp.bsd"));
    return std::make_unique<Orbital_IBS>(cache, MakeMnD_Engine(), &reader, st);
}
//! The whole DZVP set of \a st, Cartesian or spherical: the DFT face the fits come from (they are atom-centred, no block's).
template <class Set=BasisSet::Gaussian::PG_Cart::BasisSet> std::unique_ptr<Set> DzvpSet(const Structure* st)
{
    BasisSet::Gaussian::Gaussian94Reader reader(BasisSet::Gaussian::BasisFile("dzvp.bsd"));
    return std::make_unique<Set>(MakeMnD_Engine(), &reader, st);
}
double TrAM(const hmat_t<double>& A, const hmat_t<double>& M)
{ double t=0.0; for (size_t i=0;i<A.rows();i++) for (size_t j=0;j<A.rows();j++) t+=A(i,j)*M(i,j); return t; }
}

// GATE 1, PG_Cart's pullbacks: Σ A ∂M/∂R_A against the central difference of Tr(A M) of the SAME matrices (our M&D engine) at displaced
// atoms, on the contracted DZVP block.  Step h = 1e-4: the truncation error is h²/6 |∂³Tr(AM)/∂R³| ~ 2e-9 |∂³|, and with a random ±1 A
// over ~25² entries |∂³| stays below ~1e2, so 2e-6 (relative above 1) is ~10× the estimate.  Translation invariance: S and K (only the
// functions move), and V with the nuclei moving too.
TEST(GeometryDerivatives, PG_CartsPullbacksAreTheFiniteDifferenceOfItsOwnMatricesAndTranslationInvariant)
{
    const auto h2o=Water();
    const auto ibs=Dzvp(h2o.get());
    const BasisSet::Orbital_1E_IBS<double>& block=*ibs;
    const size_t n=block.GetNumFunctions();
    std::mt19937 rng(7); std::uniform_real_distribution<double> U(-1,1);
    hmat_t<double> A(n); for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) A(i,j)=U(rng);
    const auto FS=block.MakeOverlapPullback(BasisSet::DensePairWeights<double>(A),h2o.get()), FK=block.MakeKineticPullback(BasisSet::DensePairWeights<double>(A),h2o.get()), FV=block.MakeNuclearPullback(BasisSet::DensePairWeights<double>(A),h2o.get());
    ASSERT_TRUE(FS && FK && FV);
    const double h=1e-4;
    const auto R=Sites(*h2o);
    rvec3_t sS(0,0,0), sK(0,0,0), sV(0,0,0);
    for (size_t at=0;at<R.size();at++)
    {
        sS+=(*FS)[at]; sK+=(*FK)[at]; sV+=(*FV)[at];
        for (int k=0;k<3;k++)
        {
            auto at_=[&](double s){ auto Rs=R; C(Rs[at],k)+=s; std::shared_ptr<Structure> st=h2o->Clone(); st->MoveSites(Rs);
                                     auto b=Dzvp(st.get()); const BasisSet::Orbital_1E_IBS<double>& b1=*b;
                                     return std::array<double,3>{TrAM(A,b1.MakeOverlap()), TrAM(A,b1.MakeKinetic()), TrAM(A,b1.MakeNuclear(st.get()))}; };
            const auto p=at_(h), m=at_(-h);
            const double fS=(p[0]-m[0])/(2*h), fK=(p[1]-m[1])/(2*h), fV=(p[2]-m[2])/(2*h);
            EXPECT_NEAR(C((*FS)[at],k), fS, 2e-6*std::max(1.0,std::fabs(fS))) << "overlap atom " << at << " axis " << k;
            EXPECT_NEAR(C((*FK)[at],k), fK, 2e-6*std::max(1.0,std::fabs(fK))) << "kinetic atom " << at << " axis " << k;
            EXPECT_NEAR(C((*FV)[at],k), fV, 2e-6*std::max(1.0,std::fabs(fV))) << "nuclear atom " << at << " axis " << k;
        }
    }
    EXPECT_LT(norm(sS), 1e-10); EXPECT_LT(norm(sK), 1e-9); EXPECT_LT(norm(sV), 1e-9);
}

// GATE 2, PG_Cart's Gradient(r) (Enzyme's since 2026-11-09, GaussianRF_AD.C), load-bearing for the jets: against the central difference
// of operator()(r), every component of every LMultiplet, for s through g (uncontracted, two exponents) and the contracted DZVP, at points near
// (0.3 bohr) and far (3 bohr) from the centres, and ON the z axis through each centre (x - C_x = 0 exactly: a branch on a zero coordinate,
// as intpow has, would make AD read 0 there for a p_x function).  Step h = 1e-5: the error h²/6 |φ‴| is about 2e-11 |φ‴|, and |φ‴| ≲ (2α)^{3/2} for the exponents probed (≲ 1e3 for the DZVP
// cores at 0.3 bohr), so 1e-7 absolute (relative above 1) is ≥ 5× the estimate.  The magnitude screen (|φ| < 1e-10 → 0) never fires here.
TEST(GeometryDerivatives, PG_CartsGradientIsTheFiniteDifferenceOfItsValuesForEveryLMultipletType)
{
    const auto h2o=Water();
    const auto R=Sites(*h2o);
    std::vector<std::unique_ptr<Orbital_IBS>> blocks;
    blocks.push_back(std::make_unique<Orbital_IBS>(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), rvec_t{1.3, 0.35}, 4, h2o.get()));   // s, p, d, f, g
    blocks.push_back(Dzvp(h2o.get()));                                                 // contracted s, p, d
    const double h=1e-5;
    for (const auto& b : blocks)
        for (const rvec3_t& base : R)
            for (const rvec3_t& off : {rvec3_t(0.17,-0.21,0.12), rvec3_t(1.9,1.2,-1.8), rvec3_t(0.0,0.0,0.4)})
            {
                const rvec3_t r=base+off;
                const rvec3vec_t g=b->Gradient(r);
                for (int k=0;k<3;k++)
                {
                    rvec3_t p=r, m=r; C(p,k)+=h; C(m,k)-=h;
                    const rvec_t vp=(*b)(p), vm=(*b)(m);
                    for (size_t i=0;i<b->GetNumFunctions();i++)
                    {
                        const double fd=(vp[i]-vm[i])/(2*h);
                        EXPECT_NEAR(C(g[i],k), fd, 1e-7*std::max(1.0,std::fabs(fd))) << "function " << i << " axis " << k << " at " << r;
                    }
                }
            }
}

// GATE 2b, PG_Cart's HessianTimes(r, v) (GGA stage 5a, lane S 2026-11-27; Enzyme forward over reverse, GaussianRF_AD.C): against the
// central difference of Gradient(r) along v, at the same LMultiplets and points as GATE 2 and two directions (one off-axis, one along z, so a
// p_x function on the z axis through its centre is probed).  Step h = 1e-5: the FD error is h²/6 |∂³(v·∇χ)|, one derivative above GATE 2's.
// Gate 1e-6 (relative above 1); measured worst 9.1e-9 (2026-11-27), so the gate has two orders of headroom and still catches a wrong term.
TEST(GeometryDerivatives, PG_CartsHessianTimesIsTheFiniteDifferenceOfItsGradientForEveryLMultipletType)
{
    const auto h2o=Water();
    const auto R=Sites(*h2o);
    std::vector<std::unique_ptr<Orbital_IBS>> blocks;
    blocks.push_back(std::make_unique<Orbital_IBS>(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), rvec_t{1.3, 0.35}, 4, h2o.get()));   // s, p, d, f, g
    blocks.push_back(Dzvp(h2o.get()));                                                 // contracted s, p, d
    const double h=1e-5;
    double worst=0.0;
    for (const auto& b : blocks)
        for (const rvec3_t& base : R)
            for (const rvec3_t& off : {rvec3_t(0.17,-0.21,0.12), rvec3_t(1.9,1.2,-1.8), rvec3_t(0.0,0.0,0.4)})
                for (const rvec3_t& v : {rvec3_t(0.6,-0.3,0.74), rvec3_t(0.0,0.0,1.0)})
                {
                    const rvec3_t r=base+off;
                    const rvec3vec_t Hv=b->HessianTimes(r, v);
                    const rvec3vec_t gp=b->Gradient(r+h*v), gm=b->Gradient(r-h*v);
                    ASSERT_EQ(Hv.size(), b->GetNumFunctions());
                    for (size_t i=0;i<b->GetNumFunctions();i++)
                        for (int k=0;k<3;k++)
                        {
                            const double fd=(C(gp[i],k)-C(gm[i],k))/(2*h);
                            const double tol=1e-6*std::max(1.0,std::fabs(fd));
                            worst=qchem::NanMax(worst, std::fabs(C(Hv[i],k)-fd)/std::max(1.0,std::fabs(fd)));
                            EXPECT_NEAR(C(Hv[i],k), fd, tol) << "function " << i << " axis " << k << " at " << r << " along " << v;
                        }
                }
    std::cout << "[HessianTimes] worst |Hv - FD| (relative above 1) = " << worst << std::endl;
}

// GATE 3, PG_Cart's jets: Forward's φ jets, ρ's jet and the density pullback against central differences in the ATOM positions, the block
// rebuilt at each displaced geometry and each point riding with its owner.  Step h = 1e-5, the error as GATE 2: 1e-7 (relative above 1).
TEST(GeometryDerivatives, PG_CartsJetsAreTheFiniteDifferenceInTheAtomPositionsWithThePointRidingItsOwner)
{
    const auto h2o=Water();
    const auto R=Sites(*h2o);
    const auto ibs=Dzvp(h2o.get());
    const BasisSet::CentreForward<double>& eval=*ibs;   // the jets are the block's forward face (D-POINTSET-CAST)
    const size_t n=ibs->GetNumFunctions();
    rmat_t D(n,n); std::mt19937 rng(3); std::uniform_real_distribution<double> U(-0.5,0.5);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)=D(j,i)=U(rng);
    const std::vector<rvec3_t> offsets={rvec3_t(0.2,-0.3,0.1), rvec3_t(-0.6,0.5,0.4), rvec3_t(1.1,0.2,-0.7)};
    const double h=1e-5;
    for (size_t owner=0;owner<R.size();owner++)
    {
        rvec3vec_t pts(offsets.size()); for (size_t q=0;q<pts.size();q++) pts[q]=R[owner]+offsets[q];
        BasisSet::CentreJets<double> J;
        const auto filled=eval.Forward(pts, owner, h2o.get(), J);
        ASSERT_TRUE(filled); ASSERT_EQ(*filled, pts.size());
        rvec_t a(pts.size()); for (size_t q=0;q<a.size();q++) a[q]=0.4+0.3*q;
        rvec3vec_t F(R.size(), rvec3_t(0,0,0));
        J.AddDensityPullback(D, a, F);
        for (size_t A=0;A<R.size();A++) for (int k=0;k<3;k++)
        {
            auto rebuilt=[&](double s){ auto Rs=R; C(Rs[A],k)+=s; std::shared_ptr<Structure> st=h2o->Clone(); st->MoveSites(Rs);
                                         auto b=Dzvp(st.get()); std::vector<rvec_t> v;
                                         for (const auto& off : offsets) v.push_back((*b)(Rs[owner]+off));   // the point rides with its owner
                                         return v; };
            const auto vp=rebuilt(h), vm=rebuilt(-h);
            double sumFD=0.0;
            for (size_t q=0;q<pts.size();q++)
            {
                double rp=0.0, rm=0.0;
                for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) { rp+=vp[q][i]*D(i,j)*vp[q][j]; rm+=vm[q][i]*D(i,j)*vm[q][j]; }
                const double fdRho=(rp-rm)/(2*h);
                EXPECT_NEAR(C(J.Density(q,D).D(A),k), fdRho, 1e-7*std::max(1.0,std::fabs(fdRho))) << "dρ/dR owner " << owner << " point " << q << " atom " << A << " axis " << k;
                sumFD+=a[q]*fdRho;
                for (size_t i=0;i<n;i++)
                {
                    const double fd=(vp[q][i]-vm[q][i])/(2*h);
                    EXPECT_NEAR(C(J.Jet(q,i).D(A),k), fd, 1e-7*std::max(1.0,std::fabs(fd))) << "dφ_" << i << "/dR owner " << owner << " atom " << A << " axis " << k;
                }
            }
            EXPECT_NEAR(C(F[A],k), sumFD, 1e-7*std::max(1.0,std::fabs(sumFD))) << "pullback owner " << owner << " atom " << A << " axis " << k;
        }
    }
}

// GATE 3b, PG_Cart's GGA point-set pullback (stage 5b, lane S 2026-11-27): E = Σ_q [c_q ρ(r_q) + b_q·∇ρ(r_q)], ρ = φᵀDφ and ∇ρ = 2 Σ_i (Dφ)_i ∇φ_i
// (Gradient(r), itself FD-gated by GATE 2), against central differences: `gradient` with the ATOMS moved and the points held, `perPoint`
// with ONE point moved, `moment` with every position (atoms and points) strained, x -> (1+ε)x.  Points off-axis near each atom and one far.
// Step h = 1e-5, gate 1e-7 (relative above 1), as GATE 3.  And b = 0 is Adjoint bit for bit.
TEST(GeometryDerivatives, PG_CartsGGAPointSetPullbackIsTheFiniteDifferenceOfItsEnergy)
{
    const auto h2o=Water();
    const auto R=Sites(*h2o);
    const auto ibs=Dzvp(h2o.get());
    const BasisSet::CentreAdjoint<double>& face=*ibs;   // the δ XC quadrature derivative (and its GGA sibling): the block's adjoint face
    ASSERT_TRUE(face.CanAdjointGGA());
    const size_t n=ibs->GetNumFunctions();
    rmat_t D(n,n); std::mt19937 rng(5); std::uniform_real_distribution<double> U(-0.5,0.5);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)=D(j,i)=U(rng);
    std::vector<rvec3_t> pv;
    for (const rvec3_t& r : R) for (const rvec3_t& off : {rvec3_t(0.21,-0.17,0.09), rvec3_t(-0.5,0.45,0.35)}) pv.push_back(r+off);
    pv.push_back(rvec3_t(1.9,-1.4,1.6));
    rvec3vec_t pts(pv.size()); for (size_t q=0;q<pv.size();q++) pts[q]=pv[q];
    rvec_t c(pts.size()); rvec3vec_t b(pts.size());
    for (size_t q=0;q<pts.size();q++) { c[q]=U(rng); b[q]=rvec3_t(U(rng),U(rng),U(rng)); }
    const auto energy=[&](const std::vector<rvec3_t>& Rs, const rvec3vec_t& P)
    {
        std::shared_ptr<Structure> st=h2o->Clone(); st->MoveSites(Rs);
        const auto blk=Dzvp(st.get());
        double E=0.0;
        for (size_t q=0;q<P.size();q++)
        {
            const rvec_t phi=(*blk)(P[q]); const rvec3vec_t G=blk->Gradient(P[q]);
            double rho=0.0; rvec3_t grho(0,0,0);
            for (size_t i=0;i<n;i++) { double z=0.0; for (size_t j=0;j<n;j++) z+=D(i,j)*phi[j]; rho+=phi[i]*z; grho+=(2.0*z)*G[i]; }
            E+=c[q]*rho+b[q]*grho;
        }
        return E;
    };
    const auto res=face.AdjointGGA(pts, c, b, D, h2o.get());
    ASSERT_TRUE(res) << res.Error().why;
    const double h=1e-5;
    for (size_t A=0;A<R.size();A++) for (int k=0;k<3;k++)
    {
        auto Rp=R, Rm=R; C(Rp[A],k)+=h; C(Rm[A],k)-=h;
        const double fd=(energy(Rp,pts)-energy(Rm,pts))/(2*h);
        EXPECT_NEAR(C(res->gradient[A],k), fd, 1e-7*std::max(1.0,std::fabs(fd))) << "gradient atom " << A << " axis " << k;
    }
    for (size_t q=0;q<pts.size();q++) for (int k=0;k<3;k++)
    {
        auto Pp=pts, Pm=pts; C(Pp[q],k)+=h; C(Pm[q],k)-=h;
        const double fd=(energy(R,Pp)-energy(R,Pm))/(2*h);
        EXPECT_NEAR(C(res->perPoint[q],k), fd, 1e-7*std::max(1.0,std::fabs(fd))) << "perPoint " << q << " axis " << k;
    }
    for (int a=0;a<3;a++) for (int bb=0;bb<3;bb++)
    {
        auto strained=[&](double e)
        {
            auto map=[&](rvec3_t x){ const double xb=C(x,bb); C(x,a)+=e*xb; return x; };
            std::vector<rvec3_t> Rs; for (const auto& r : R) Rs.push_back(map(r));
            rvec3vec_t P(pts.size()); for (size_t q=0;q<pts.size();q++) P[q]=map(pts[q]);
            return energy(Rs,P);
        };
        const double fd=(strained(h)-strained(-h))/(2*h);
        EXPECT_NEAR(res->moment(a,bb), fd, 1e-7*std::max(1.0,std::fabs(fd))) << "moment " << a << bb;
    }
    // b = 0: the LDA pullback bit for bit (the LDA arithmetic is a separate branch, untouched)
    const auto lda=face.Adjoint(pts, c, D, h2o.get());
    const auto gga0=face.AdjointGGA(pts, c, rvec3vec_t(pts.size(), rvec3_t(0,0,0)), D, h2o.get());
    ASSERT_TRUE(lda); ASSERT_TRUE(gga0);
    for (size_t A=0;A<R.size();A++) for (int k=0;k<3;k++) EXPECT_NEAR(C(gga0->gradient[A],k), C(lda->gradient[A],k), 1e-14*std::max(1.0,std::fabs(C(lda->gradient[A],k))));
    EXPECT_THROW((void)face.AdjointGGA(pts, c, rvec3vec_t(2), D, h2o.get()), std::invalid_argument);
}

// GATE 4, the refusals: a family with no derivative yet answers Can...() false AND its methods refuse with a reason (the Outcome); a family
// that gives them answers Can...() true AND its methods answer.  PG_Spherical refuses all four in increment 1; PG_Cart gives all four.  The jets
// (CentreForward::Forward) have no Can query since 2026-12-04 (D-POINTSET-CAST "2a"): the Outcome alone says whether they answer.
TEST(GeometryDerivatives, EachCanQueryAgreesWithWhetherItsMethodAnswers)
{
    const auto h2o=Water();
    BasisSet::Gaussian::Gaussian94Reader reader(BasisSet::Gaussian::BasisFile("dzvp.bsd"));
    const BasisSet::Gaussian::PG_Spherical::Orbital_IBS sph(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), &reader, h2o.get());
    const auto cart=Dzvp(h2o.get());
    for (const BasisSet::Orbital_1E_IBS<double>* b : {static_cast<const BasisSet::Orbital_1E_IBS<double>*>(&sph), static_cast<const BasisSet::Orbital_1E_IBS<double>*>(cart.get())})
    {
        const hmat_t<double> A(b->GetNumFunctions());
        BasisSet::CentreJets<double> J;
        const auto s=b->MakeOverlapPullback(BasisSet::DensePairWeights<double>(A),h2o.get()), k=b->MakeKineticPullback(BasisSet::DensePairWeights<double>(A),h2o.get()), v=b->MakeNuclearPullback(BasisSet::DensePairWeights<double>(A),h2o.get());
        const auto j=b->Forward(rvec3vec_t(1, rvec3_t(0.1,0.2,0.3)), 0, h2o.get(), J);
        EXPECT_EQ(b->CanPullbackOverlap(), bool(s)); EXPECT_EQ(b->CanPullbackKinetic(), bool(k));
        EXPECT_EQ(b->CanPullbackNuclear(), bool(v));
        EXPECT_EQ(b==cart.get(), bool(j)) << "Forward has no Can query (deleted 2026-12-04): it answers, or refuses by name";
        if (!s) EXPECT_FALSE(s.Error().why.empty());
        if (!j) EXPECT_FALSE(j.Error().why.empty());
    }
    EXPECT_FALSE(sph.CanPullbackOverlap()) << "PG_Spherical has no geometry derivative in increment 1";
    EXPECT_TRUE(cart->CanPullbackOverlap()) << "PG_Cart gives them";
}

// GATE 5, the Dunlap pieces (§13.2): the DZVP block's MakeRepulsion3CPullback(fit, D, a) = Σ D_ij a_k ∂(ij|k)/∂R and its Coulomb fit's
// MakeRepulsionPullback(A) = Σ A_kl ∂(k|l)/∂R, against the central difference of the SAME faces' contractions (our M&D engine:
// Repulsion3C and the fit's Repulsion) at displaced atoms, the block, the fit and their centres all rebuilt.  Step h = 1e-4: the
// truncation error h²/6 |f‴| is ~2e-9 |f‴|, and with random ±1 adjoints (D over ~25², a over the fit, A over its square) |f‴| stays below
// ~1e2 relative to |f′|, so 2e-6 (relative above 1) is ~10× the estimate.  Translation invariance: every centre is an atom's.
TEST(GeometryDerivatives, PG_CartsCoulombFitPullbacksAreTheFiniteDifferenceOfItsOwnIntegralsAndTranslationInvariant)
{
    const auto h2o=Water();
    auto build=[&](const Structure* st)
    {
        auto b=Dzvp(st);
        std::unique_ptr<BasisSet::rFIT_CD_ABS> f(DzvpSet(st)->CreateCDFitBasisSet(st, {}));
        return std::pair{std::move(b), std::move(f)};
    };
    auto [ibs, fit]=build(h2o.get());
    const BasisSet::Orbital_DFT_IBS<double>& dft=*ibs;
    const auto& metric=dynamic_cast<const BasisSet::FIT_CD_NonOrtho&>(*fit);
    const size_t n=dft.GetNumFunctions(), nf=fit->GetNumFunctions();
    std::mt19937 rng(11); std::uniform_real_distribution<double> U(-1,1);
    hmat_t<double> D(n); for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)=U(rng);
    rvec_t a(nf); for (size_t k=0;k<nf;k++) a[k]=U(rng);
    rsmat_t A(nf); for (size_t k=0;k<nf;k++) for (size_t l=k;l<nf;l++) A(k,l)=U(rng);
    ASSERT_TRUE(dft.CanPullbackRepulsion3C(*fit)); ASSERT_TRUE(metric.CanPullbackRepulsion());
    const auto F3=dft.MakeRepulsion3CPullback(*fit, D, a, h2o.get());
    const auto F2=metric.MakeRepulsionPullback(A, h2o.get());
    ASSERT_TRUE(F3 && F2);
    auto contractions=[&](const Structure* st)
    {
        auto [b, f]=build(st);
        const BasisSet::Orbital_DFT_IBS<double>& d=*b;
        const auto& P=*Repulsion3COf(d, *f);
        double s3=0.0; for (size_t k=0;k<nf;k++) s3+=a[k]*TrAM(D, P.dense[k]);
        const auto& G=dynamic_cast<const BasisSet::FIT_CD_NonOrtho&>(*f).Repulsion();
        double s2=0.0; for (size_t k=0;k<nf;k++) for (size_t l=0;l<nf;l++) s2+=A(k,l)*G(k,l);
        return std::array<double,2>{s3, s2};
    };
    const double h=1e-4;
    const auto R=Sites(*h2o);
    rvec3_t s3(0,0,0), s2(0,0,0);
    double largest=0.0, worst3=0.0, worst2=0.0;
    for (size_t at=0;at<R.size();at++)
    {
        s3+=(*F3)[at]; s2+=(*F2)[at];
        for (int k=0;k<3;k++)
        {
            auto at_=[&](double s){ auto Rs=R; C(Rs[at],k)+=s; std::shared_ptr<Structure> st=h2o->Clone(); st->MoveSites(Rs); return contractions(st.get()); };
            const auto p=at_(h), m=at_(-h);
            const double f3=(p[0]-m[0])/(2*h), f2=(p[1]-m[1])/(2*h);
            EXPECT_NEAR(C((*F3)[at],k), f3, 2e-6*std::max(1.0,std::fabs(f3))) << "Σ D a ∂(ij|k)/∂R, atom " << at << " axis " << k;
            EXPECT_NEAR(C((*F2)[at],k), f2, 2e-6*std::max(1.0,std::fabs(f2))) << "Σ A ∂(k|l)/∂R, atom " << at << " axis " << k;
            largest=std::max({largest, std::fabs(f3), std::fabs(f2)});
            worst3=qchem::NanMax(worst3, std::fabs(C((*F3)[at],k)-f3)); worst2=qchem::NanMax(worst2, std::fabs(C((*F2)[at],k)-f2));
        }
    }
    std::printf("  [Coulomb fit pullbacks] worst |pullback - FD|: 3-centre %.2e, metric %.2e (largest |FD| %.2e); |sum F|: %.1e, %.1e\n",
                worst3, worst2, largest, norm(s3), norm(s2));
    EXPECT_GT(largest, 0.1) << "the contractions move with the atoms";
    EXPECT_LT(norm(s3), 1e-9); EXPECT_LT(norm(s2), 1e-9);
    EXPECT_THROW((void)dft.MakeRepulsion3CPullback(*fit, hmat_t<double>(n+1), a, h2o.get()), std::invalid_argument) << "a mismatched D";
    EXPECT_THROW((void)metric.MakeRepulsionPullback(rsmat_t(nf+1), h2o.get()), std::invalid_argument) << "a mismatched adjoint";
}

// ORACLE (since 2026-11-13): the Coulomb-fit pullbacks are Enzyme over the MnD kernels (Repulsion3C, Repulsion2C), so they AGREE with
// libcint's int3c2e_ip1/_ip2 and int2c2e_ip1 contracted with the same adjoints to the two engines' Boys-function difference, not bit for
// bit.  Their own correctness is the FD gate above and KetGradient's kernel gates.
TEST(GeometryDerivatives, PG_CartsCoulombFitPullbacksAgreeWithLibcintsGradients)
{
    const auto h2o=Water();
    auto ibs=Dzvp(h2o.get());
    std::unique_ptr<BasisSet::rFIT_CD_ABS> fit(DzvpSet(h2o.get())->CreateCDFitBasisSet(h2o.get(), {}));
    const BasisSet::Orbital_DFT_IBS<double>& dft=*ibs;
    const auto& metric=dynamic_cast<const BasisSet::FIT_CD_NonOrtho&>(*fit);
    const size_t n=dft.GetNumFunctions(), nf=fit->GetNumFunctions();
    std::mt19937 rng(11); std::uniform_real_distribution<double> U(-1,1);
    hmat_t<double> D(n); for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)=U(rng);
    rvec_t a(nf); for (size_t k=0;k<nf;k++) a[k]=U(rng);
    rsmat_t A(nf); for (size_t k=0;k<nf;k++) for (size_t l=k;l<nf;l++) A(k,l)=U(rng);
    const auto F3=dft.MakeRepulsion3CPullback(*fit, D, a, h2o.get());
    const auto F2=metric.MakeRepulsionPullback(A, h2o.get());
    ASSERT_TRUE(F3 && F2);
    using PGD=BasisSet::Gaussian::Evaluators::PG_Cart_MnD::PGData;
    using LC=BasisSet::Gaussian::Evaluators::PG_LibCint::NR_Evaluator;
    const LC orb(dynamic_cast<const PGD&>(*ibs), h2o.get()), lfit(dynamic_cast<const PGD&>(*fit), h2o.get());
    rmat_t Dd(D);
    const auto g3=orb.RepulsionThreeC_Gradient(lfit, Dd, a);
    const auto g2=lfit.RepulsionTwoC_Gradient(A);
    ASSERT_EQ(g3.size(), F3->size()); ASSERT_EQ(g2.size(), F2->size());
    double worst3=0.0, worst2=0.0;
    for (size_t at=0;at<g3.size();at++)
        for (int k=0;k<3;k++)
        {
            // 1e-9 relative above 1, as the nuclear oracle's: the engines' Boys F_j differ, so their Coulomb values agree to roundoff of
            // that difference, not bit for bit (measured 2026-11-13: 3-centre 6.3e-12, metric 3.0e-11 against |g| up to ~20).
            EXPECT_NEAR(C((*F3)[at],k), C(g3[at],k), 1e-9*std::max(1.0,std::fabs(C(g3[at],k)))) << "3-centre, atom " << at << " axis " << k;
            EXPECT_NEAR(C((*F2)[at],k), C(g2[at],k), 1e-9*std::max(1.0,std::fabs(C(g2[at],k)))) << "metric, atom " << at << " axis " << k;
            worst3=qchem::NanMax(worst3, std::fabs(C((*F3)[at],k)-C(g3[at],k))); worst2=qchem::NanMax(worst2, std::fabs(C((*F2)[at],k)-C(g2[at],k)));
        }
    std::printf("  [Coulomb fit, MnD vs libcint] worst |Enzyme-MnD - libcint|: 3-centre %.2e, metric %.2e\n", worst3, worst2);
}

// ORACLE for the two PP primitives lane B moved to Enzyme over MnD (b314a325c, 2026-11-13), until then gated only by the FD of our own kernel
// (KetGradient.TheThreeCentreTwins...): the molecular GTH forces stand on them.  libcint is the oracle here only (the user's 2026-11-10
// ruling: it stays out of the production path).  Both are OVERLAPS -- no Boys function -- so the two engines are the same closed form by
// different recursions, and they agree to roundoff, not to the Coulomb oracles' Boys-difference 1e-9: 1e-11 relative above 1, as the S/T
// oracle above (measured 2026-11-19: 3-centre 4.7e-14 against |F| up to 3.8; projectors 1.2e-15 against 0.54).  The contracted DZVP
// block (s, p, d) on H2O; each field Gaussian sits on one atom, as the PP's do.
namespace
{
//! The worst |a-b| over every atom and axis, with the per-entry tolerance \a tol relative above 1; \a biggest tracks the largest |libcint| entry, so a
//! comparison of two zero vectors cannot pass for an agreement.
double CompareForces(const rvec3vec_t& ours, const std::vector<rvec3_t>& lc, double tol, const std::string& what, double& biggest)
{
    EXPECT_EQ(ours.size(), lc.size()) << what;
    double worst=0.0;
    for (size_t at=0;at<std::min(ours.size(),lc.size());at++)
        for (int k=0;k<3;k++)
        {
            EXPECT_NEAR(C(ours[at],k), C(lc[at],k), tol*std::max(1.0,std::fabs(C(lc[at],k)))) << what << ", atom " << at << " axis " << k;
            worst=qchem::NanMax(worst, std::fabs(C(ours[at],k)-C(lc[at],k)));
            biggest=qchem::NanMax(biggest, std::fabs(C(lc[at],k)));
        }
    return worst;
}
}

// (1) The local PP's short part, <i| r^2n e^{-α|r-R|²} |j> summed against a symmetric D: OperatorThreeCPullback (Enzyme over the cache-free
// twin of PrimGaussian::Overlap3C, GaussianRF::ThreeCentreGradient(Overlap)) against libcint's int3c1e_ip1 (OperatorThreeCGradient).  The
// GTH short part reaches r⁴ (n = 0, 1, 2); every atom carries the field in turn, so the field centre coincides with each basis centre
// once.  Translation invariance: the field moves with the atoms, so Σ_A F[A] = 0.
TEST(GeometryDerivatives, PG_CartsLocalPPShortPullbackAgreesWithLibcintsThreeCentreOverlapGradient)
{
    const auto h2o=Water();
    auto ibs=Dzvp(h2o.get());
    const BasisSet::Gaussian::Evaluators::PG_Cart_MnD::NR_Evaluator& mnd=*ibs;   // the IBS IS-A MnD evaluator
    using LC=BasisSet::Gaussian::Evaluators::PG_LibCint::NR_Evaluator;
    const LC lc(dynamic_cast<const BasisSet::Gaussian::Evaluators::PG_Cart_MnD::PGData&>(*ibs), h2o.get());
    const size_t n=ibs->GetNumFunctions();
    std::mt19937 rng(17); std::uniform_real_distribution<double> U(-1,1);
    rmat_t D(n,n); for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)=D(j,i)=U(rng);   // libcint's route doubles <∇i j|g>: D symmetric
    const std::vector<rvec3_t> R=Sites(*h2o);
    const double alphas[3]={0.6, 1.7, 4.3};   // GTH-scale exponents (1/(2 r_loc²) for r_loc 0.2..0.9)
    double worst=0.0, biggest=0.0;
    for (size_t A=0;A<R.size();A++)
        for (int nr=0;nr<=2;nr++)
        {
            const Math::CartGaussian g{R[A], alphas[(A+nr)%3], Math::MultiplyR2({Math::CartTerm{Math::Monomial{0,0,0},1.0}}, nr)};
            const std::string what="field on atom "+std::to_string(A)+", r^"+std::to_string(2*nr);
            const auto ours=mnd.OperatorThreeCPullback(g, A, D, h2o.get());
            const auto ref =lc.OperatorThreeCGradient(g, A, D);
            worst=std::max(worst, CompareForces(ours, ref, 1e-11, what, biggest));
            rvec3_t s(0,0,0); for (size_t B=0;B<ours.size();B++) s+=ours[B];   // indexed: range-for can't see Blaze's iterator op!=
            EXPECT_LT(norm(s), 1e-11) << what << ": translation invariance";
        }
    EXPECT_GT(biggest, 1e-2) << "the forces compared are not all ~0";
    std::printf("  [local PP short, MnD vs libcint int3c1e_ip1] worst |Enzyme-MnD - libcint|: %.2e (largest |F| %.2e)\n", worst, biggest);
}

// (2) The KB projectors' overlap <i|g>, g = r^2n Y_lm e^{-α|r-R|²} on one atom (the projector Gaussian as the bra of libcint's 2-centre
// gradient), summed against weights w: OverlapWithPullback (Enzyme over GaussianRF::KetGradient(Overlap)) against libcint's int1e_ipovlp
// (OverlapWithGradient).  GTH projectors reach l = 2 here (the s, p, d of the DZVP elements) with n = 0, 1; every m.  Translation
// invariance of a 2-centre integral: Σ_A F[A] = 0.
TEST(GeometryDerivatives, PG_CartsProjectorPullbackAgreesWithLibcintsOverlapGradient)
{
    const auto h2o=Water();
    auto ibs=Dzvp(h2o.get());
    const BasisSet::Gaussian::Evaluators::PG_Cart_MnD::NR_Evaluator& mnd=*ibs;
    using LC=BasisSet::Gaussian::Evaluators::PG_LibCint::NR_Evaluator;
    const LC lc(dynamic_cast<const BasisSet::Gaussian::Evaluators::PG_Cart_MnD::PGData&>(*ibs), h2o.get());
    const size_t n=ibs->GetNumFunctions();
    std::mt19937 rng(23); std::uniform_real_distribution<double> U(-1,1);
    rvec_t w(n); for (size_t i=0;i<n;i++) w[i]=U(rng);
    const std::vector<rvec3_t> R=Sites(*h2o);
    const double alphas[3]={0.8, 2.1, 5.0};
    double worst=0.0, biggest=0.0;
    size_t cases=0;
    for (size_t A=0;A<R.size();A++)
        for (int l=0;l<=2;l++)
            for (int nr=0;nr<=1;nr++)
                for (int m=-l;m<=l;m++)
                {
                    const Math::CartGaussian g{R[A], alphas[(A+l+nr)%3], Math::MultiplyR2(Math::YlmCartesian(l,m), nr)};
                    const std::string what="projector on atom "+std::to_string(A)+", l="+std::to_string(l)+" m="+std::to_string(m)+" r^"+std::to_string(2*nr);
                    const auto ours=mnd.OverlapWithPullback(g, A, w, h2o.get());
                    const auto ref =lc.OverlapWithGradient(g, A, w);
                    worst=std::max(worst, CompareForces(ours, ref, 1e-11, what, biggest));
                    rvec3_t s(0,0,0); for (size_t B=0;B<ours.size();B++) s+=ours[B];   // indexed: range-for can't see Blaze's iterator op!=
                    EXPECT_LT(norm(s), 1e-11) << what << ": translation invariance";
                    cases++;
                }
    EXPECT_GT(biggest, 1e-2) << "the forces compared are not all ~0";
    std::printf("  [KB projector, MnD vs libcint int1e_ipovlp] worst |Enzyme-MnD - libcint| over %zu projectors: %.2e (largest |F| %.2e)\n", cases, worst, biggest);
}

// The Coulomb-fit Can queries agree with their methods: PG_Cart with its own fit answers both; PG_Spherical, and its own fit, refuse both
// with a reason.
TEST(GeometryDerivatives, EachCoulombFitCanQueryAgreesWithWhetherItsMethodAnswers)
{
    const auto h2o=Water();
    BasisSet::Gaussian::Gaussian94Reader reader(BasisSet::Gaussian::BasisFile("dzvp.bsd"));
    const BasisSet::Gaussian::PG_Spherical::Orbital_IBS sph(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), &reader, h2o.get());
    const auto cart=Dzvp(h2o.get());
    const auto cartSet=DzvpSet(h2o.get());
    const auto sphSet=DzvpSet<BasisSet::Gaussian::PG_Spherical::BasisSet>(h2o.get());
    using Case=std::pair<const BasisSet::Orbital_DFT_IBS<double>*, const BasisSet::BasisSet_DFT<double>*>;   // a block, and the set its fit comes from
    for (const auto& [b, set] : {Case{&sph, sphSet.get()}, Case{cart.get(), cartSet.get()}})
    {
        std::unique_ptr<BasisSet::rFIT_CD_ABS> f(set->CreateCDFitBasisSet(h2o.get(), {}));
        const auto& metric=dynamic_cast<const BasisSet::FIT_CD_NonOrtho&>(*f);
        const auto r3=b->MakeRepulsion3CPullback(*f, hmat_t<double>(b->GetNumFunctions()), rvec_t(f->GetNumFunctions(), 0.0), h2o.get());
        const auto r2=metric.MakeRepulsionPullback(rsmat_t(f->GetNumFunctions()), h2o.get());
        EXPECT_EQ(b->CanPullbackRepulsion3C(*f), bool(r3)); EXPECT_EQ(metric.CanPullbackRepulsion(), bool(r2));
        if (!r3) EXPECT_FALSE(r3.Error().why.empty());
        if (!r2) EXPECT_FALSE(r2.Error().why.empty());
    }
    std::unique_ptr<BasisSet::rFIT_CD_ABS> fc(cartSet->CreateCDFitBasisSet(h2o.get(), {})), fs(sphSet->CreateCDFitBasisSet(h2o.get(), {}));
    EXPECT_TRUE(cart->CanPullbackRepulsion3C(*fc)) << "PG_Cart with its own fit gives it";
    EXPECT_FALSE(sph.CanPullbackRepulsion3C(*fs)) << "PG_Spherical has no geometry derivative yet";
    EXPECT_FALSE(cart->CanPullbackRepulsion3C(*fs)) << "a fit of another family: refused, not cast";
}

// GATE 6, the HF pieces (§13.2): PG_Cart's MakeDirectPullback / MakeExchangePullback(Da, Db, other) against the central difference of the
// SAME block's own contractions, Σ Da (J or K)[Db] through AccumulateDirect / AccumulateExchange (our M&D ERI4), at displaced atoms, all
// four centres rebuilt.  Two pairings: the DZVP block with itself, and the DZVP block against an even-tempered s+p block (the cross
// pair: two different sets of LMultiplets).  Step h = 1e-4: the truncation error h²/6 |f‴| is ~2e-9 |f‴|, and with random ±1 densities |f‴| stays
// below ~1e2 relative to |f′|, so 2e-6 (relative above 1) is ~10× the estimate.  Translation invariance; the Can query agrees.
TEST(GeometryDerivatives, PG_CartsERI4PullbacksAreTheFiniteDifferenceOfItsOwnContractionsAndTranslationInvariant)
{
    const auto h2o=Water();
    const auto R=Sites(*h2o);
    // The two blocks of a cross pair share ONE parent cache (an ERI4 pair of two parents throws, plan S3a).
    auto even=[](const Structure* st, std::shared_ptr<::qchem::BasisSet::BasisCache> cache){ return std::make_unique<Orbital_IBS>(cache, MakeMnD_Engine(), rvec_t{1.0,0.25}, 1, st); };
    double worstJ=0.0, worstK=0.0;
    // Three pairings: the block with itself (two densities), the cross pair, and the block with itself on ONE density object -- the self
    // pair, which the evaluator walks 8-fold (bra <-> ket; lane B 2026-12-16).  A two-density self pair takes the 4-fold walk.
    enum class Pairing {Self, Cross, OneDensity};
    for (Pairing pairing : {Pairing::Self, Pairing::Cross, Pairing::OneDensity})
    {
        const bool cross = pairing==Pairing::Cross;
        const char* const label = cross ? "cross " : pairing==Pairing::Self ? "self " : "one-density ";
        const auto parent=std::make_shared<::qchem::BasisSet::BasisCache>();
        const auto a=Dzvp(h2o.get(), parent);
        const auto bOwn=even(h2o.get(), parent);
        const BasisSet::Orbital_HF_IBS<double>& A=*a;
        const BasisSet::Orbital_HF_IBS<double>& B=cross ? static_cast<const BasisSet::Orbital_HF_IBS<double>&>(*bOwn) : A;
        const size_t na=a->GetNumFunctions(), nb=cross ? bOwn->GetNumFunctions() : na;
        std::mt19937 rng(cross ? 17 : pairing==Pairing::Self ? 13 : 29); std::uniform_real_distribution<double> U(-1,1);
        rsmat_t Da(na), DbOwn(nb);
        for (size_t i=0;i<na;i++) for (size_t j=i;j<na;j++) Da(i,j)=U(rng);
        for (size_t i=0;i<nb;i++) for (size_t j=i;j<nb;j++) DbOwn(i,j)=U(rng);
        const rsmat_t& Db = pairing==Pairing::OneDensity ? Da : DbOwn;
        ASSERT_TRUE(A.CanPullbackERI4(&B));
        const auto FJ=A.MakeDirectPullback(Da, Db, &B, h2o.get()), FK=A.MakeExchangePullback(Da, Db, &B, h2o.get());
        ASSERT_TRUE(FJ && FK);
        if (cross)
        {   // THE SWAP the composite's block-pair sweep folds on (it walks k <= l and doubles): (A,Da) against (B,Db) is (B,Db) against (A,Da),
            // every atom's share included -- the bra <-> ket image of every integral, so equal to summation-order roundoff.
            const BasisSet::Orbital_HF_IBS<double>& Bh=*bOwn;
            const auto GJ=Bh.MakeDirectPullback(Db, Da, &A, h2o.get()), GK=Bh.MakeExchangePullback(Db, Da, &A, h2o.get());
            ASSERT_TRUE(GJ && GK);
            for (size_t at=0;at<R.size();at++)
                for (int k=0;k<3;k++)
                {
                    EXPECT_NEAR(C((*GJ)[at],k), C((*FJ)[at],k), 1e-11*std::max(1.0,std::fabs(C((*FJ)[at],k)))) << "swapped Coulomb, atom " << at << " axis " << k;
                    EXPECT_NEAR(C((*GK)[at],k), C((*FK)[at],k), 1e-11*std::max(1.0,std::fabs(C((*FK)[at],k)))) << "swapped exchange, atom " << at << " axis " << k;
                }
        }
        auto contractions=[&](const Structure* st)
        {
            const auto parent1=std::make_shared<::qchem::BasisSet::BasisCache>();
            const auto a1=Dzvp(st, parent1); const auto b1=even(st, parent1);
            const BasisSet::Orbital_HF_IBS<double>& A1=*a1;
            const BasisSet::Orbital_HF_IBS<double>& B1=cross ? static_cast<const BasisSet::Orbital_HF_IBS<double>&>(*b1) : A1;
            rsmat_t J(na), K(na);
            if (!cross) {A1.AccumulateDirect(J, Db, &B1); A1.AccumulateExchange(K, Db, &B1);}
            else
            {   // A CROSS PAIR goes through the canonical-pair form, which orders the two blocks by their index in the parent's cache
                // itself (the cache stores only the canonical block; S3a, was BasisSetID).  A plain AccumulateDirect(A1,B1) would depend
                // on which block enrolled first.  Ji += J(A,B)·Db with Di = 0, so the B side collects an exact zero.
                rsmat_t Jb(nb), Kb(nb); const rsmat_t zero(na);
                A1.AccumulateDirectBoth(J, Jb, zero, Db, &B1); A1.AccumulateExchangeBoth(K, Kb, zero, Db, &B1);
            }
            return std::array<double,2>{TrAM(Da, J), TrAM(Da, K)};
        };
        const double h=1e-4;
        rvec3_t sJ(0,0,0), sK(0,0,0); double largest=0.0;
        for (size_t at=0;at<R.size();at++)
        {
            sJ+=(*FJ)[at]; sK+=(*FK)[at];
            for (int k=0;k<3;k++)
            {
                auto at_=[&](double s){ auto Rs=R; C(Rs[at],k)+=s; std::shared_ptr<Structure> st=h2o->Clone(); st->MoveSites(Rs); return contractions(st.get()); };
                const auto p=at_(h), m=at_(-h);
                const double fJ=(p[0]-m[0])/(2*h), fK=(p[1]-m[1])/(2*h);
                EXPECT_NEAR(C((*FJ)[at],k), fJ, 2e-6*std::max(1.0,std::fabs(fJ))) << label << "Coulomb, atom " << at << " axis " << k;
                EXPECT_NEAR(C((*FK)[at],k), fK, 2e-6*std::max(1.0,std::fabs(fK))) << label << "exchange, atom " << at << " axis " << k;
                largest=std::max({largest, std::fabs(fJ), std::fabs(fK)});
                worstJ=qchem::NanMax(worstJ, std::fabs(C((*FJ)[at],k)-fJ)); worstK=qchem::NanMax(worstK, std::fabs(C((*FK)[at],k)-fK));
            }
        }
        EXPECT_GT(largest, 0.1) << "the contractions move with the atoms";
        EXPECT_LT(norm(sJ), 1e-8); EXPECT_LT(norm(sK), 1e-8);
    }
    std::printf("  [HF ERI4 pullbacks] worst |pullback - FD|: Coulomb %.2e, exchange %.2e\n", worstJ, worstK);
    BasisSet::Gaussian::Gaussian94Reader reader(BasisSet::Gaussian::BasisFile("dzvp.bsd"));
    const BasisSet::Gaussian::PG_Spherical::Orbital_IBS sph(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), &reader, h2o.get());
    const BasisSet::Orbital_HF_IBS<double>& S=sph;
    EXPECT_FALSE(S.CanPullbackERI4(&S)) << "PG_Spherical has no geometry derivative yet";
    const auto r=S.MakeDirectPullback(rsmat_t(sph.GetNumFunctions()), rsmat_t(sph.GetNumFunctions()), &S, h2o.get());
    EXPECT_FALSE(bool(r)); if (!r) EXPECT_FALSE(r.Error().why.empty());
}

// The HF ERI4 pullbacks (Enzyme over MnD's Repulsion4C, lane B 2026-11-14) against libcint's int2e_ip1 (PG_LibCint::ERI4Gradient, the route
// they replaced) on the same blocks: random symmetric Da, Db, the DZVP block with itself and against an even-tempered s+p block.  1e-9
// relative above 1: the two engines' Boys F_j differ, so the gradients agree to roundoff of that difference, not bit for bit.
TEST(GeometryDerivatives, PG_CartsERI4PullbacksAgreeWithLibcintsGradients)
{
    const auto h2o=Water();
    using PGD=BasisSet::Gaussian::Evaluators::PG_Cart_MnD::PGData;
    using LC=BasisSet::Gaussian::Evaluators::PG_LibCint::NR_Evaluator;
    double worst[2]={0.0,0.0};
    enum class Pairing {Self, Cross, OneDensity};   // OneDensity: the same density object twice, the 8-fold self-pair walk
    for (Pairing pairing : {Pairing::Self, Pairing::Cross, Pairing::OneDensity})
    {
        const bool cross = pairing==Pairing::Cross;
        const auto parent=std::make_shared<::qchem::BasisSet::BasisCache>();   // the cross pair shares ONE parent cache (plan S3a)
        const auto a=Dzvp(h2o.get(), parent);
        const auto bOwn=std::make_unique<Orbital_IBS>(parent, MakeMnD_Engine(), rvec_t{1.0,0.25}, 1, h2o.get());
        const BasisSet::Orbital_HF_IBS<double>& A=*a;
        const BasisSet::Orbital_HF_IBS<double>& B=cross ? static_cast<const BasisSet::Orbital_HF_IBS<double>&>(*bOwn) : A;
        const size_t na=a->GetNumFunctions(), nb=cross ? bOwn->GetNumFunctions() : na;
        std::mt19937 rng(cross ? 23 : pairing==Pairing::Self ? 19 : 31); std::uniform_real_distribution<double> U(-1,1);
        rsmat_t Da(na), DbOwn(nb);
        for (size_t i=0;i<na;i++) for (size_t j=i;j<na;j++) Da(i,j)=U(rng);
        for (size_t i=0;i<nb;i++) for (size_t j=i;j<nb;j++) DbOwn(i,j)=U(rng);
        const rsmat_t& Db = pairing==Pairing::OneDensity ? Da : DbOwn;
        const auto FJ=A.MakeDirectPullback(Da, Db, &B, h2o.get()), FK=A.MakeExchangePullback(Da, Db, &B, h2o.get());
        ASSERT_TRUE(FJ && FK);
        const LC la(dynamic_cast<const PGD&>(*a), h2o.get());
        const LC lb(cross ? dynamic_cast<const PGD&>(*bOwn) : dynamic_cast<const PGD&>(*a), h2o.get());
        const rmat_t Dda(Da), Ddb(Db);
        const auto gJ=la.ERI4Gradient(lb, Dda, Ddb, false), gK=la.ERI4Gradient(lb, Dda, Ddb, true);
        ASSERT_EQ(gJ.size(), FJ->size()); ASSERT_EQ(gK.size(), FK->size());
        for (size_t at=0;at<gJ.size();at++)
            for (int k=0;k<3;k++)
            {
                EXPECT_NEAR(C((*FJ)[at],k), C(gJ[at],k), 1e-9*std::max(1.0,std::fabs(C(gJ[at],k)))) << int(pairing) << " (0 self, 1 cross, 2 one density) Coulomb, atom " << at << " axis " << k;
                EXPECT_NEAR(C((*FK)[at],k), C(gK[at],k), 1e-9*std::max(1.0,std::fabs(C(gK[at],k)))) << int(pairing) << " (0 self, 1 cross, 2 one density) exchange, atom " << at << " axis " << k;
                worst[0]=qchem::NanMax(worst[0], std::fabs(C((*FJ)[at],k)-C(gJ[at],k))); worst[1]=qchem::NanMax(worst[1], std::fabs(C((*FK)[at],k)-C(gK[at],k)));
            }
    }
    std::printf("  [HF ERI4, MnD vs libcint] worst |Enzyme-MnD - libcint|: Coulomb %.2e, exchange %.2e\n", worst[0], worst[1]);
}

// GATE 6, the SALC decorator (§13.2; lane B 2026-11-09): every C2v block of water's DZVP gets a random symmetric density D_Γ, and
//   Σ_Γ MakeXPullback(D_Γ)                         (X = overlap, kinetic, nuclear),
//   Σ_ΓΔ MakeDirect/ExchangePullback(D_Γ, D_Δ, Δ)  (every ordered pair), and the whole-system MakeAOPullback(Σ_Γ O_Γ D_Γ O_Γᵀ),
// against the central difference of Σ_Γ Tr(D_Γ M_Γ) and Σ_ΓΔ Tr(D_Γ X_Γ[D_Δ]) of the SAME blocks' own matrices and contractions, the raw
// basis rebuilt at displaced atoms under the SAME SALC columns (O is held: it is made of symmetry-operation images, not of R).  Step and
// tolerance as gates 1 and 5; the whole-system pullback is the pair sum to roundoff (the pair pullback is bilinear).
TEST(GeometryDerivatives, SALCPullbacksAreTheFiniteDifferenceOfTheirOwnBlocksWithTheColumnsHeld)
{
    using SALCBlock=BasisSet::SymmetryAdapted_IBS;
    const auto h2o=Water();
    const auto R=Sites(*h2o);
    const auto raw=Dzvp(h2o.get());
    const auto pts=BasisSet::Gaussian::PG_Cart::StructureToSymPoints(*h2o);
    const auto grp=Symmetry::Molecule::BuildAbelianGroup(pts, 1e-4);
    const auto salc=Symmetry::Molecule::BuildSALCs(BasisSet::Gaussian::PG_Cart::ExtractAoLMultiplets(*raw), grp, Symmetry::Molecule::Centroid(pts), 1e-4);
    auto blocks=[&](const BasisSet::Gaussian::SymmetryAdaptedBasisSet& sab)
    {
        std::vector<const SALCBlock*> b;
        for (auto oi : sab.Iterate<BasisSet::Real_OIBS>()) b.push_back(dynamic_cast<const SALCBlock*>(oi));   // a test may cheat
        return b;
    };
    const BasisSet::Gaussian::SymmetryAdaptedBasisSet sab(raw.get(), ReadOnly<rsmat_t>(raw->MakeOverlap()), ReadOnly<rsmat_t>(raw->MakeKinetic()), salc);
    const auto B=blocks(sab);
    ASSERT_GE(B.size(), 2u);
    std::mt19937 rng(23); std::uniform_real_distribution<double> U(-1,1);
    std::vector<rsmat_t> D;
    rsmat_t Dao(raw->GetNumFunctions());
    for (const SALCBlock* b : B)
    {
        ASSERT_NE(b, nullptr);
        ASSERT_TRUE(b->CanPullbackOverlap() && b->CanPullbackKinetic() && b->CanPullbackNuclear());
        const size_t n=b->GetNumFunctions();
        rsmat_t X(n); for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) X(i,j)=U(rng);
        b->AddAODensity(Dao, X);
        D.push_back(X);
    }
    const size_t nat=R.size();
    rvec3vec_t FS(nat, rvec3_t(0,0,0)), FK=FS, FV=FS, FJ=FS, FX=FS;
    auto add=[](rvec3vec_t& F, const Outcome<rvec3vec_t,AutoDiff::NoGradient>& g){ ASSERT_TRUE(bool(g)) << (g ? "" : g.Error().why); for (size_t A=0;A<F.size();A++) F[A]+=(*g)[A]; };
    for (size_t k=0;k<B.size();k++)
    {
        const auto w=BasisSet::MakePairWeights(D[k], dynamic_cast<const BasisSet::IrrepFold*>(B[k]));   // the block's D folded up, as the density does
        add(FS, B[k]->MakeOverlapPullback(*w, h2o.get())); add(FK, B[k]->MakeKineticPullback(*w, h2o.get()));
        add(FV, B[k]->MakeNuclearPullback(*w, h2o.get()));
        for (size_t l=0;l<B.size();l++)
        {
            ASSERT_TRUE(B[k]->CanPullbackERI4(B[l]));
            add(FJ, B[k]->MakeDirectPullback(D[k], D[l], B[l], h2o.get())); add(FX, B[k]->MakeExchangePullback(D[k], D[l], B[l], h2o.get()));
        }
    }
    const auto WJ=B[0]->MakeAOPullback(Dao, false, h2o.get()), WK=B[0]->MakeAOPullback(Dao, true, h2o.get());
    ASSERT_TRUE(WJ && WK);
    for (size_t A=0;A<nat;A++) { EXPECT_LT(norm((*WJ)[A]-FJ[A]), 1e-10) << "whole-system Coulomb, atom " << A;
                                 EXPECT_LT(norm((*WK)[A]-FX[A]), 1e-10) << "whole-system exchange, atom " << A; }
    auto contractions=[&](const Structure* st)
    {
        const auto r1=Dzvp(st);
        const BasisSet::Gaussian::SymmetryAdaptedBasisSet s1(r1.get(), ReadOnly<rsmat_t>(r1->MakeOverlap()), ReadOnly<rsmat_t>(r1->MakeKinetic()), salc);   // the SAME columns
        const auto B1=blocks(s1);
        std::array<double,5> t{0,0,0,0,0};
        for (size_t k=0;k<B1.size();k++)
        {
            t[0]+=TrAM(D[k], B1[k]->MakeOverlap()); t[1]+=TrAM(D[k], B1[k]->MakeKinetic()); t[2]+=TrAM(D[k], B1[k]->MakeNuclear(st));
            for (size_t l=0;l<B1.size();l++)
            {
                rsmat_t J(D[k].rows()), K(D[k].rows());
                B1[k]->AccumulateDirect(J, D[l], B1[l]); B1[k]->AccumulateExchange(K, D[l], B1[l]);
                t[3]+=TrAM(D[k], J); t[4]+=TrAM(D[k], K);
            }
        }
        return t;
    };
    const std::array<const rvec3vec_t*,5> F{&FS, &FK, &FV, &FJ, &FX};
    const char* name[5]={"overlap", "kinetic", "nuclear", "Coulomb", "exchange"};
    const double h=1e-4;
    std::array<rvec3_t,5> sum; sum.fill(rvec3_t(0,0,0));
    double largest=0.0;
    for (size_t at=0;at<nat;at++)
    {
        for (size_t q=0;q<5;q++) sum[q]+=(*F[q])[at];
        for (int k=0;k<3;k++)
        {
            auto at_=[&](double s){ auto Rs=R; C(Rs[at],k)+=s; std::shared_ptr<Structure> st=h2o->Clone(); st->MoveSites(Rs); return contractions(st.get()); };
            const auto p=at_(h), m=at_(-h);
            for (size_t q=0;q<5;q++)
            {
                const double fd=(p[q]-m[q])/(2*h);
                EXPECT_NEAR(C((*F[q])[at],k), fd, 2e-6*std::max(1.0,std::fabs(fd))) << name[q] << ", atom " << at << " axis " << k;
                largest=qchem::NanMax(largest, std::fabs(fd));
            }
        }
    }
    EXPECT_GT(largest, 0.1) << "the contractions move with the atoms";
    for (size_t q=0;q<5;q++) EXPECT_LT(norm(sum[q]), 1e-8) << name[q] << ": translation invariance";
    // A partner with no whole-system face (the raw AO block itself) cannot fold into this block's AO space: refused by name, Can agreeing.
    const BasisSet::Orbital_HF_IBS<double>& rawHF=*raw;
    EXPECT_FALSE(B[0]->CanPullbackERI4(&rawHF));
    const auto r=B[0]->MakeDirectPullback(D[0], rsmat_t(raw->GetNumFunctions()), &rawHF, h2o.get());
    EXPECT_FALSE(bool(r)); if (!r) EXPECT_FALSE(r.Error().why.empty());
}

// GATE 6b, THE SALC IRREP FOLD (D-IRREPFOLD-SALC, lane B 2026-12-05): the SALC blocks of one raw basis share a fold domain, and the folded
// point-set pullback, AdjointFolded (and its GGA sibling), walks the raw basis ONCE on Σ_Γ O_Γ D_Γ O_Γᵀ.  The adjoint is linear in D, so that is
// the per-block sum Σ_Γ Adjoint(D_Γ) -- gradient, per-point and moment -- to roundoff (the same terms, summed before the walk instead of after).
// C2v water's DZVP blocks with random symmetric D_Γ, widened onto the complex face as the XC sampler hands them.
TEST(GeometryDerivatives, SALCBlocksFoldTheirPointSetPullbackIntoOneRawPass)
{
    using SALCBlock=BasisSet::SymmetryAdapted_IBS;
    const auto h2o=Water();
    const auto R=Sites(*h2o);
    const auto raw=Dzvp(h2o.get());
    const auto sp=BasisSet::Gaussian::PG_Cart::StructureToSymPoints(*h2o);
    const auto grp=Symmetry::Molecule::BuildAbelianGroup(sp, 1e-4);
    const auto salc=Symmetry::Molecule::BuildSALCs(BasisSet::Gaussian::PG_Cart::ExtractAoLMultiplets(*raw), grp, Symmetry::Molecule::Centroid(sp), 1e-4);
    const BasisSet::Gaussian::SymmetryAdaptedBasisSet sab(raw.get(), ReadOnly<rsmat_t>(raw->MakeOverlap()), ReadOnly<rsmat_t>(raw->MakeKinetic()), salc);
    std::vector<const SALCBlock*> B;
    for (auto oi : sab.Iterate<BasisSet::Real_OIBS>()) B.push_back(dynamic_cast<const SALCBlock*>(oi));   // a test may cheat
    ASSERT_EQ(B.size(), 4u) << "C2v: four irreps";
    std::mt19937 rng(31); std::uniform_real_distribution<double> U(-0.5,0.5);
    std::vector<rsmat_t> D; std::vector<chmat_t> Dc;
    for (const SALCBlock* b : B)
    {
        ASSERT_NE(b, nullptr);
        ASSERT_TRUE(b->FoldDomain()==B[0]->FoldDomain()) << "one raw basis: one fold domain";
        const size_t n=b->GetNumFunctions();
        rsmat_t X(n); chmat_t Y(n);
        for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) { X(i,j)=U(rng); Y(i,j)=dcmplx(X(i,j),0.0); }
        D.push_back(X); Dc.push_back(Y);
    }
    ASSERT_NE(B[0]->FoldDomain()[0], 0u);
    std::vector<BasisSet::IrrepFoldTerm> terms;
    for (size_t k=0;k<B.size();k++) terms.push_back({B[k], &Dc[k]});
    std::vector<rvec3_t> pv;
    for (const rvec3_t& r : R) for (const rvec3_t& off : {rvec3_t(0.21,-0.17,0.09), rvec3_t(-0.5,0.45,0.35)}) pv.push_back(r+off);
    pv.push_back(rvec3_t(1.9,-1.4,1.6));
    rvec3vec_t pts(pv.size()); for (size_t q=0;q<pv.size();q++) pts[q]=pv[q];
    rvec_t c(pts.size()); rvec3vec_t b(pts.size());
    for (size_t q=0;q<pts.size();q++) { c[q]=U(rng); b[q]=rvec3_t(U(rng),U(rng),U(rng)); }
    auto compare=[&](const char* what, const auto& folded, auto perBlock)
    {
        ASSERT_TRUE(bool(folded)) << what << ": " << folded.Error().why;
        BasisSet::CentreAdjoint<double>::Result sum;
        for (size_t k=0;k<B.size();k++)
        {
            const auto p=perBlock(k);
            ASSERT_TRUE(bool(p)) << what << ": " << p.Error().why;
            if (k==0) { sum=*p; continue; }
            for (size_t A=0;A<R.size();A++) sum.gradient[A]+=p->gradient[A];
            for (size_t q=0;q<pts.size();q++) sum.perPoint[q]+=p->perPoint[q];
            sum.moment+=p->moment;
        }
        double big=0.0, d=0.0;
        for (size_t A=0;A<R.size();A++) for (int k=0;k<3;k++)
        { big=qchem::NanMax(big, std::fabs(C(sum.gradient[A],k))); d=qchem::NanMax(d, std::fabs(C(folded->gradient[A],k)-C(sum.gradient[A],k))); }
        for (size_t q=0;q<pts.size();q++) for (int k=0;k<3;k++)
        { big=qchem::NanMax(big, std::fabs(C(sum.perPoint[q],k))); d=qchem::NanMax(d, std::fabs(C(folded->perPoint[q],k)-C(sum.perPoint[q],k))); }
        for (int a=0;a<3;a++) for (int bb=0;bb<3;bb++)
        { big=qchem::NanMax(big, std::fabs(sum.moment(a,bb))); d=qchem::NanMax(d, std::fabs(folded->moment(a,bb)-sum.moment(a,bb))); }
        std::printf("  [SALC fold, %s] max %.3e  |folded - per-block sum| %.2e\n", what, big, d);
        EXPECT_GT(big, 1e-3) << what << ": a vanishing pullback cannot show the fold is wired";
        EXPECT_LT(d, 1e-12*big) << what << ": the folded SALC pullback differs from the per-block sum";
    };
    compare("LDA", B[0]->AdjointFolded(pts, c, terms, h2o.get()), [&](size_t k){return B[k]->Adjoint(pts, c, D[k], h2o.get());});
    compare("GGA", B[0]->AdjointGGAFolded(pts, c, b, terms, h2o.get()), [&](size_t k){return B[k]->AdjointGGA(pts, c, b, D[k], h2o.get());});
    // The one-of-N record: a SALC block's transform is SALC, and asking it for Bloch phases throws; a D that is not real is refused.
    EXPECT_EQ(&B[1]->FoldTransform().SALC(), &B[1]->GetO());
    EXPECT_THROW((void)B[1]->FoldTransform().Bloch(), std::logic_error);
    chmat_t bad=Dc[0]; if (bad.rows()>1) bad(0,1)=dcmplx(bad(0,1).real(), 0.25);
    std::vector<BasisSet::IrrepFoldTerm> badTerms{{B[0], &bad}};
    EXPECT_THROW((void)B[0]->AdjointFolded(pts, c, badTerms, h2o.get()), std::logic_error);
}

// GATE 7, THE GRADIENT AUDIT (lane B 2026-11-09; the Cartesian families' Gradient(r) is Enzyme's since the same day): every other
// point-Gaussian family's Gradient(r) against the central difference of its own operator()(r), every function, at points near (≈0.3 bohr),
// far (≈3 bohr) and on the z axis through each atom (as GATE 2).  PG_Spherical (s through g uncontracted, and the contracted DZVP), PG_LibCint Cartesian and spherical (the same two), and a
// SALC block of water's DZVP (Oᵀ applied to the raw gradients).  Step and tolerance as GATE 2; the largest derivative probed must be
// 0.1 or more (each family's is O(1) except the SALC A2 block, d functions only, ~0.36), so a sign or a missing factor would show.
TEST(GeometryDerivatives, EveryPointGaussianFamilysGradientIsTheFiniteDifferenceOfItsValues)
{
    const auto h2o=Water();
    const auto R=Sites(*h2o);
    BasisSet::Gaussian::Gaussian94Reader reader(BasisSet::Gaussian::BasisFile("dzvp.bsd"));
    std::vector<std::pair<std::string, std::unique_ptr<BasisSet::Orbital_1E_IBS<double>>>> blocks;
    blocks.emplace_back("PG_Spherical spdfg", std::make_unique<BasisSet::Gaussian::PG_Spherical::Orbital_IBS>(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), rvec_t{1.3, 0.35}, 4, h2o.get()));
    blocks.emplace_back("PG_Spherical DZVP",  std::make_unique<BasisSet::Gaussian::PG_Spherical::Orbital_IBS>(std::make_shared<::qchem::BasisSet::BasisCache>(), MakeMnD_Engine(), &reader, h2o.get()));
    for (bool sph : {false, true})
    {
        const std::string tag=sph ? "PG_LibCint spherical " : "PG_LibCint Cartesian ";
        blocks.emplace_back(tag+"spdfg", std::make_unique<BasisSet::Gaussian::PG_LibCint::Orbital_IBS>(std::make_shared<::qchem::BasisSet::BasisCache>(), rvec_t{1.3, 0.35}, 4, h2o.get(), sph));
        blocks.emplace_back(tag+"DZVP",  std::make_unique<BasisSet::Gaussian::PG_LibCint::Orbital_IBS>(std::make_shared<::qchem::BasisSet::BasisCache>(), &reader, h2o.get(), sph));
    }
    const auto raw=Dzvp(h2o.get());
    const auto pts=BasisSet::Gaussian::PG_Cart::StructureToSymPoints(*h2o);
    const auto grp=Symmetry::Molecule::BuildAbelianGroup(pts, 1e-4);
    const auto salc=Symmetry::Molecule::BuildSALCs(BasisSet::Gaussian::PG_Cart::ExtractAoLMultiplets(*raw), grp, Symmetry::Molecule::Centroid(pts), 1e-4);
    const BasisSet::Gaussian::SymmetryAdaptedBasisSet sab(raw.get(), ReadOnly<rsmat_t>(raw->MakeOverlap()), ReadOnly<rsmat_t>(raw->MakeKinetic()), salc);
    std::vector<std::pair<std::string, const BasisSet::Orbital_1E_IBS<double>*>> all;
    for (const auto& [n,b] : blocks) all.emplace_back(n, b.get());
    for (auto oi : sab.Iterate<BasisSet::Real_OIBS>()) all.emplace_back("SALC "+oi->Name(), dynamic_cast<const BasisSet::Orbital_1E_IBS<double>*>(oi));
    const double h=1e-5;
    for (const auto& [name, b] : all)
    {
        ASSERT_NE(b, nullptr) << name;
        double largest=0.0;
        for (const rvec3_t& base : R)
            for (const rvec3_t& off : {rvec3_t(0.17,-0.21,0.12), rvec3_t(1.9,1.2,-1.8), rvec3_t(0.0,0.0,0.4)})
            {
                const rvec3_t r=base+off;
                const rvec3vec_t g=b->Gradient(r);
                ASSERT_EQ(g.size(), b->GetNumFunctions()) << name;
                for (int k=0;k<3;k++)
                {
                    rvec3_t p=r, m=r; C(p,k)+=h; C(m,k)-=h;
                    const rvec_t vp=(*b)(p), vm=(*b)(m);
                    for (size_t i=0;i<b->GetNumFunctions();i++)
                    {
                        const double fd=(vp[i]-vm[i])/(2*h);
                        EXPECT_NEAR(C(g[i],k), fd, 1e-7*std::max(1.0,std::fabs(fd))) << name << ": function " << i << " axis " << k << " at " << r;
                        largest=qchem::NanMax(largest, std::fabs(fd));
                    }
                }
            }
        EXPECT_GT(largest, 0.1) << name << ": the derivatives probed are not trivially small";
    }
}

// D-IRREPFOLD-FORWARD (lane B 2026-12-05): a molecule's SALC blocks fill their Φ / ∇Φ tables from ONE raw evaluation per point chunk
// (IrrepFoldForward: ParentRows, then each block's FromParent = P O_Γ), where each block evaluated the whole raw
// basis at every point before (Oᵀχ(r), pointwise).  (1) The face against that per-point route, at every point of the quadrature, values and
// the three gradient tables, water C2v and SF6 D2h: equal to a re-ordered sum, 1e-14 of the table's largest entry.  (2) The δ fit basis the
// factory builds (which lists the blocks in its fold roster) against a hand-built UNFOLDED one on the same quadrature: every block's
// forward ρ(r_g), its adjoint H and the gradient tensor's forward and adjoint agree to roundoff.
TEST(GeometryDerivatives, SALCBlocksFillTheirPhiTablesFromOneRawPass)
{
    using SALCBlock=BasisSet::SymmetryAdapted_IBS;
    for (const char* name : {"H2O", "SF6"})
    {
        const auto mol=std::make_unique<Molecule>(StructureData::GetMolecule(name));
        const auto raw=Dzvp(mol.get());
        const auto sp=BasisSet::Gaussian::PG_Cart::StructureToSymPoints(*mol);
        const auto grp=Symmetry::Molecule::BuildAbelianGroup(sp, 1e-4);
        const auto salc=Symmetry::Molecule::BuildSALCs(BasisSet::Gaussian::PG_Cart::ExtractAoLMultiplets(*raw), grp, Symmetry::Molecule::Centroid(sp), 1e-4);
        const auto rawSet=DzvpSet(mol.get());   // the raw set's DFT face, which the adapted set refers to
        const BasisSet::Gaussian::SymmetryAdaptedBasisSet_DFT sab(raw.get(), ReadOnly<rsmat_t>(raw->MakeOverlap()), ReadOnly<rsmat_t>(raw->MakeKinetic()), salc, *rawSet);
        std::vector<const SALCBlock*> B;
        for (auto oi : sab.Iterate<BasisSet::Real_OIBS>()) B.push_back(dynamic_cast<const SALCBlock*>(oi));   // a test may cheat
        ASSERT_GE(B.size(), 4u) << name << ": blocked";
        const BasisSet::FitQuadrature quad=MakeMeshMaker(*mol)->Make(qcMesh::MeshParams{}, qcMesh::NoSymmetry());
        const rvec3vec_t& pts=quad.GetMesh()->Points();
        ASSERT_GT(pts.size(), 1000u) << name;

        // (1) the face against the per-point route
        const std::array<BasisSet::FoldParentRows,3> P=B[0]->ParentRows(pts, false);
        const std::array<BasisSet::FoldParentRows,3> G=B[0]->ParentRows(pts, true);
        for (const SALCBlock* b : B)
        {
            ASSERT_TRUE(b->FoldDomain()==B[0]->FoldDomain()) << name << ": one raw basis, one fold domain";
            const mat_t<double> F=b->FromParent(P[0]);
            std::array<mat_t<double>,3> FG; for (size_t a=0;a<3;a++) FG[a]=b->FromParent(G[a]);
            double big=0.0, gbig=0.0, d=0.0, gd=0.0;
            for (size_t q=0;q<pts.size();q++)
            {
                const rvec_t     v=(*b)(pts[q]);             // Oᵀχ(r): the pointwise op
                const rvec3vec_t g=b->Gradient(pts[q]);
                for (size_t i=0;i<v.size();i++)
                {
                    big=qchem::NanMax(big, std::fabs(v[i])); d=qchem::NanMax(d, std::fabs(F(q,i)-v[i]));
                    const double ga[3]={g[i].x, g[i].y, g[i].z};
                    for (size_t a=0;a<3;a++) { gbig=qchem::NanMax(gbig, std::fabs(ga[a])); gd=qchem::NanMax(gd, std::fabs(FG[a](q,i)-ga[a])); }
                }
            }
            EXPECT_GT(big, 0.1) << name << " " << b->Name() << ": the values are not trivially small";
            EXPECT_LE(d,  1e-14*big)  << name << " " << b->Name() << ": folded Φ against the pointwise op (largest " << big << ")";
            EXPECT_LE(gd, 1e-14*gbig) << name << " " << b->Name() << ": folded ∇Φ against the pointwise gradient (largest " << gbig << ")";
        }
        EXPECT_THROW((void)B[0]->FromParent(BasisSet::FoldParentRows::Dense(mat_t<double>(3, P[0].DenseRows().columns()+1))), std::logic_error)
            << name << ": a parent of another width throws";
        EXPECT_THROW((void)B[0]->FromParent(BasisSet::FoldParentRows::Images(BasisSet::PointImages())), std::logic_error)
            << name << ": a SALC block reads a dense parent; a Bloch image record throws";

        // (2) the factory's δ basis (folded) against a hand-built unfolded one on the same quadrature
        std::unique_ptr<BasisSet::rFIT_SF_ABS> folded(sab.CreateVxcFitBasisSet(mol.get(), BasisSet::VxcFit::Delta, {.quad=&quad}));
        BasisSet::DeltaFit_IBS<double> alone(std::make_shared<BasisSet::BasisCache>(), quad, Symmetry::UnitFactory());
        const auto& f3 =dynamic_cast<const BasisSet::PointFitTables<double>&>(*folded);
        const auto& fg3=dynamic_cast<const BasisSet::PointFitTables<double>&>(*folded);
        std::mt19937 rng(17); std::uniform_real_distribution<double> U(-0.5,0.5);
        rvec_t c(pts.size()), c3(3*pts.size());
        for (size_t q=0;q<c.size();q++) c[q]=U(rng);
        for (size_t q=0;q<c3.size();q++) c3[q]=U(rng);
        for (const SALCBlock* b : B)
        {
            const BasisSet::Orbital_1E_IBS<double>& orb=*b;
            const size_t n=b->GetNumFunctions();
            hmat_t<double> D(n);
            for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)=U(rng);
            auto vecClose=[&](const rvec_t& x, const rvec_t& y, const char* what)
            {
                ASSERT_EQ(x.size(), y.size()) << name << " " << what;
                double big=0.0, d=0.0;
                for (size_t k=0;k<x.size();k++) { big=qchem::NanMax(big, std::fabs(y[k])); d=qchem::NanMax(d, std::fabs(x[k]-y[k])); }
                EXPECT_LE(d, 1e-12*std::max(big,1.0)) << name << " " << b->Name() << ": " << what;
            };
            auto matClose=[&](const hmat_t<double>& x, const hmat_t<double>& y, const char* what)
            {
                double big=0.0, d=0.0;
                for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) { big=qchem::NanMax(big, std::fabs(y(i,j))); d=qchem::NanMax(d, std::fabs(x(i,j)-y(i,j))); }
                EXPECT_LE(d, 1e-12*std::max(big,1.0)) << name << " " << b->Name() << ": " << what;
            };
            const auto pf=f3.ShareOverlap3C(orb), pa=alone.ShareOverlap3C(orb);
            vecClose(pf->applyRaw(D), pa->applyRaw(D), "forward ρ(r_g)");
            matClose(pf->applyRawAdjoint(c), pa->applyRawAdjoint(c), "adjoint H");
            const auto gf=fg3.ShareGradOverlap3C(orb), ga=alone.ShareGradOverlap3C(orb);
            vecClose(gf->applyRaw(D), ga->applyRaw(D), "gradient forward ∇ρ(r_g)");
            matClose(gf->applyRawAdjoint(c3), ga->applyRawAdjoint(c3), "gradient adjoint");
        }
    }
}


// THE TRANSITION PAIR ON A MOLECULE'S REAL BLOCKS (lane A 2026-12-19; Transition_Overlap3C<T> / Transition_GradOverlap3C<T>, templated on the
// block scalar by the user's 2026-12-14 orthogonality ruling).  On the factory's δ basis for water's SALC blocks (C2v): (1) at q = 0 on ONE
// block with a symmetric δD the pair IS the ground-state tensor -- forward ρ(r_g), adjoint H, gradient forward and adjoint -- to roundoff;
// (2) across two DIFFERENT blocks (a non-symmetric δD, bra x ket) the adjoint is the forward's exact adjoint: Σ δD_ij h_ij = Σ_g w_g δρ_g v_g,
// for the values and for the gradient's three components.
TEST(GeometryDerivatives, AMoleculesRealTransitionPairIsTheGroundStateTensorAtQZeroAndItsOwnAdjoint)
{
    const auto mol=std::make_unique<Molecule>(StructureData::GetMolecule("H2O"));
    const auto raw=Dzvp(mol.get());
    const auto sp=BasisSet::Gaussian::PG_Cart::StructureToSymPoints(*mol);
    const auto grp=Symmetry::Molecule::BuildAbelianGroup(sp, 1e-4);
    const auto salc=Symmetry::Molecule::BuildSALCs(BasisSet::Gaussian::PG_Cart::ExtractAoLMultiplets(*raw), grp, Symmetry::Molecule::Centroid(sp), 1e-4);
    const auto rawSet=DzvpSet(mol.get());   // the raw set's DFT face, which the adapted set refers to
    const BasisSet::Gaussian::SymmetryAdaptedBasisSet_DFT sab(raw.get(), ReadOnly<rsmat_t>(raw->MakeOverlap()), ReadOnly<rsmat_t>(raw->MakeKinetic()), salc, *rawSet);
    std::vector<const BasisSet::Orbital_DFT_IBS<double,double>*> B;
    for (auto oi : sab.Iterate<BasisSet::Real_OIBS>()) B.push_back(&dynamic_cast<const BasisSet::Orbital_DFT_IBS<double,double>&>(*oi));
    ASSERT_GE(B.size(), 2u);
    const BasisSet::FitQuadrature quad=MakeMeshMaker(*mol)->Make(qcMesh::MeshParams{}, qcMesh::NoSymmetry());
    std::unique_ptr<BasisSet::rFIT_SF_ABS> fit(sab.CreateVxcFitBasisSet(mol.get(), BasisSet::VxcFit::Delta, {.quad=&quad}));
    const auto& t3 =dynamic_cast<const BasisSet::Transition_Overlap3C<double>&>(*fit);
    const auto& tg3=dynamic_cast<const BasisSet::Transition_GradOverlap3C<double>&>(*fit);
    const auto& f3 =dynamic_cast<const BasisSet::PointFitTables<double>&>(*fit);
    const auto& fg3=dynamic_cast<const BasisSet::PointFitTables<double>&>(*fit);
    const rvec_t& w=quad.GetMesh()->Weights();
    const size_t np=w.size();
    std::mt19937 rng(20261219); std::uniform_real_distribution<double> U(-0.5,0.5);
    rvec_t v(np), W(3*np);
    for (auto& x : v) x=U(rng);
    for (auto& x : W) x=U(rng);
    auto maxRel=[](const auto& x, const auto& y, size_t n)
    {
        double big=0.0, d=0.0;
        for (size_t k=0;k<n;k++) { big=qchem::NanMax(big, std::fabs(y[k])); d=qchem::NanMax(d, std::fabs(x[k]-y[k])); }
        return d/std::max(big, 1e-300);
    };
    // (1) one block, symmetric δD: the ground-state tensor
    for (const auto* b : B)
    {
        const size_t n=b->GetNumFunctions();
        hmat_t<double> D(n);
        for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)=U(rng);
        const mat_t<double> Dm(D);
        EXPECT_LT(maxRel(t3.TransitionForward(*b,*b,Dm), f3.ShareOverlap3C(*b)->applyRaw(D), np), 1e-13) << "forward ρ(r_g)";
        EXPECT_LT(maxRel(tg3.TransitionGradForward(*b,*b,Dm), fg3.ShareGradOverlap3C(*b)->applyRaw(D), 3*np), 1e-13) << "gradient forward";
        const mat_t<double> h=t3.TransitionAdjoint(*b,*b,v), hg=tg3.TransitionGradAdjoint(*b,*b,W);
        const hmat_t<double> H=f3.ShareOverlap3C(*b)->applyRawAdjoint(v), HG=fg3.ShareGradOverlap3C(*b)->applyRawAdjoint(W);
        double big=0.0, d=0.0, bigG=0.0, dG=0.0;
        for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++)
        {
            big =qchem::NanMax(big , std::fabs(H(i,j)));  d =qchem::NanMax(d , std::fabs(h(i,j)-H(i,j)));
            bigG=qchem::NanMax(bigG, std::fabs(HG(i,j))); dG=qchem::NanMax(dG, std::fabs(hg(i,j)-HG(i,j)));
        }
        EXPECT_GT(big, 1e-3);
        EXPECT_LT(d/big, 1e-13) << "adjoint H";
        EXPECT_LT(dG/bigG, 1e-13) << "gradient adjoint";
    }
    // (2) two different blocks: the exact adjoint pairing
    const auto& bra=*B[0]; const auto& ket=*B[1];
    mat_t<double> dD(bra.GetNumFunctions(), ket.GetNumFunctions());
    for (size_t i=0;i<dD.rows();i++) for (size_t j=0;j<dD.columns();j++) dD(i,j)=U(rng);
    auto pair=[&](const mat_t<double>& h){double s=0.0; for (size_t i=0;i<h.rows();i++) for (size_t j=0;j<h.columns();j++) s+=dD(i,j)*h(i,j); return s;};
    const rvec_t rho=t3.TransitionForward(bra,ket,dD), grho=tg3.TransitionGradForward(bra,ket,dD);
    double rhs=0.0, rhsG=0.0;
    for (size_t g=0;g<np;g++) {rhs+=w[g]*rho[g]*v[g]; for (size_t a=0;a<3;a++) rhsG+=w[g]*grho[a*np+g]*W[a*np+g];}
    EXPECT_GT(std::fabs(rhs), 1e-6);
    EXPECT_NEAR(pair(t3.TransitionAdjoint(bra,ket,v)), rhs, 1e-12*std::fabs(rhs)) << "Σ δD h = Σ w δρ v";
    EXPECT_NEAR(pair(tg3.TransitionGradAdjoint(bra,ket,W)), rhsG, 1e-12*std::fabs(rhsG)) << "the gradient's pairing";
}
