// File: BasisSet/Gaussian/tests/M_TransitionCollocation.C  The (k+q, k) transition collocation and its adjoint
// (doc/LinearResponsePlan.md §3d B1, R3 step 2).
//
// THREE GATES, each an independent route to the same object:
//   1. q = 0 with a HERMITIAN δD, it IS the ground-state collocation -- CollocateDensity under the geometry-only
//      screener (the transition entry points screen on geometry alone, by construction).  Run on an uncontracted
//      fixture, on a CONTRACTED basis (dzvp: the ground-state walk vs the transition's primitive-pair cubes), and
//      through the SPHERICAL view (the T congruence).
//   2. at q != 0 the scatter and the gather are EXACT adjoints: Σ conj(δD_ij) h_ij = Σ_L w_L Σ_g conj(u_L) v_L.
//   3. the periodic part u against EXPLICIT Bloch sums: u(r) = e^{-iq.r} Σ_ij δD_ij Φ^{k+q}_i(r) conj(Φ^k_j(r)),
//      with Φ from BlochPointValues (the lattice sum at points -- no collocation machinery at all), at a non-TRIM
//      k and q on a single-level ladder (so every pair lands on the one grid and u is pointwise).
#include "gtest/gtest.h"
#include <cmath>
#include <complex>
#include <cstdio>
#include <functional>
#include <memory>
#include <vector>
#include <stdexcept>

import qchem.BasisSet.Gaussian.Point.Factory;     // Factory(BasisSetData, cell, engine, angular)
import qchem.BasisSet.Gaussian.Lattice.LatticeSum1E;     // LatticeCollocation, TransitionCollocation
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.GaussianRF;  // the image clones' kernels and their PrimitiveStore
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.Polarization;
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD;   // NR_Evaluator (SeriesEqualsPerK: unit tests may cast to the concrete evaluator)
import qchem.BasisSet.Gaussian.Lattice.Collocation;      // the pair loops, whose kernel the friend sets
import qchem.BasisSet.Gaussian.PG_Cart;                  // the block that holds them
import qchem.BasisSet.Internal.PrimitiveStore;   // S5: the store the kernels take (an Internal module: imported directly, never re-exported)
import qchem.LatticePoints;   // LatticePointsInSphere (the bound gate walks images past the reach)
import qchem.BasisSet.Gaussian.Lattice.ImageWalk;        // ForEachImage (the per-k reference)
import qchem.BasisSet.Gaussian.Lattice.KernelBounds;     // the bounds the gates check
import qchem.BasisSet.Gaussian.Lattice.LatticeSums;      // field_t
import qchem.BasisSet.Gaussian.Lattice.LatticeScreener;  // GeometryOnlyScreener, CollocationEps
import qchem.BasisSet.Gaussian.Lattice.SphericalLatticeView;   // MakeSphericalLatticeView (the GPW_SPHERICAL block)
import qchem.BasisSet;
import qchem.BasisSet.Orbital_1E_IBS;
import qchem.UnitCell;
import qchem.Types;
import qchem.Blaze;
import qchem.Parallel;   // ScopedWorkerThreads (the series' thread-count identity gate)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)

using namespace qchem;
using namespace qchem::BasisSet::Gaussian;
#include "forward.H"
//! THE FRIEND of Collocation and of the block that holds it (src/forward.H): sets the collocation kernel on every block of a fresh Cartesian MnD basis, before any work.
//! The route is the class's private implementation detail (D-MUTABLE-STATICS-RUNPOLICY E-b); tests may cheat: abstract -> concrete.
class CollocationRouteTests
{
public:
    static void Bind(::qchem::BasisSet::Real_BS& bs, const ::qchem::BasisSet::Gaussian::CollocationRoute& r)
    {
        for (auto ibs : bs.Iterate<::qchem::BasisSet::Real_OIBS>())
        {
            using Block=::qchem::BasisSet::Gaussian::PG_Cart::Orbital_IBS;
            auto* block=const_cast<Block*>(dynamic_cast<const Block*>(ibs));   // a fresh basis the test owns
            if (!block) throw std::logic_error("CollocationRouteTests: not a Cartesian Gaussian block");
            auto* ev=&block->itsCollocation;
            if (!ev->itsBoxTasks.empty() || !ev->itsIntegrateMemos.empty())
                throw std::logic_error("CollocationRouteTests: the route changes only on a fresh basis, before any collocation work");
            ev->itsRoute=r;
        }
    }
};

namespace {

constexpr double kTwoPi=6.283185307179586476925286766559;

struct Periodic
{
    std::shared_ptr<const BasisSet::Real_BS> bs;
    const LatticeCollocation*    lc=nullptr;
    const TransitionCollocation* tc=nullptr;
    size_t n=0;
};
//! \a spherical: the SPHERICAL LATTICE VIEW over the Cartesian block (what a GPW_SPHERICAL run uses -- the NiO
//! recipe), made the way M_Spherical makes it; the Factory's own Spherical angular is the molecular family.  \a route: the collocation
//! kernel, bound on the Cartesian basis before any integral (and before a view wraps it: a view does not offer the binding).
Periodic Make(BasisSetData data, const UnitCell& cell, bool spherical, const ::qchem::BasisSet::Gaussian::CollocationRoute& route={})
{
    Periodic p;
    std::shared_ptr<const BasisSet::Real_BS> cart(Factory(data, &cell, Engine::MnD, Angular::Cartesian));
    if (!(route==::qchem::BasisSet::Gaussian::CollocationRoute{}))
        CollocationRouteTests::Bind(const_cast<BasisSet::Real_BS&>(*cart), route);
    p.bs = spherical ? std::shared_ptr<const BasisSet::Real_BS>(PG_Spherical::MakeSphericalLatticeView(cart)) : cart;
    for (auto ibs : const_cast<BasisSet::Real_BS&>(*p.bs).Iterate<BasisSet::Real_OIBS>())
    {
        p.lc=dynamic_cast<const LatticeCollocation*>(ibs);
        p.tc=dynamic_cast<const TransitionCollocation*>(ibs);
        p.n =ibs->GetNumFunctions();
        break;
    }
    return p;
}
UnitCell SiCell()
{
    UnitCell c(Matrix3D<double>(0.0,5.13,5.13, 5.13,0.0,5.13, 5.13,5.13,0.0));   // FCC primitive, a = 10.26
    c.AddAtom(14, {0.0 ,0.0 ,0.0 });
    c.AddAtom(14, {0.25,0.25,0.25});
    return c;
}
UnitCell MnOCell()   // rocksalt MnO, FCC primitive: Mn d LMultiplets, so the SPHERICAL view's T really drops contaminants
{
    UnitCell c(Matrix3D<double>(0.0,4.20,4.20, 4.20,0.0,4.20, 4.20,4.20,0.0));
    c.AddAtom(25, {0.0,0.0,0.0});
    c.AddAtom( 8, {0.5,0.5,0.5});
    return c;
}
UnitCell WaterBox()   // a contracted (dzvp) basis in a periodic box -- the collocation does not care about conditioning
{
    UnitCell c(Matrix3D<double>(9.0,0.0,0.0, 0.0,9.5,0.0, 0.0,0.0,10.0));
    c.AddAtom(8, {0.50,0.50,0.50});
    c.AddAtom(1, {0.60,0.58,0.50});
    c.AddAtom(1, {0.42,0.59,0.50});
    return c;
}
LatticeSum1E::cellphase_t PhaseOf(const rvec3_t& k)
{ return [k](const ivec3_t& n){ const double a=kTwoPi*(k.x*n.x+k.y*n.y+k.z*n.z); return dcmplx(std::cos(a),std::sin(a)); }; }

mat_t<dcmplx> RandomMatrix(size_t n, unsigned long long seed, bool hermitian)
{
    unsigned long long r=seed;
    auto next=[&]{ r^=r<<13; r^=r>>7; r^=r<<17; return double(r%2000)/1000.0-1.0; };
    mat_t<dcmplx> M(n,n);
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) M(i,j)=0.05*dcmplx(next(),next());
    if (hermitian)
        for (size_t i=0;i<n;i++) { M(i,i)=dcmplx(M(i,i).real(),0.0); for (size_t j=i+1;j<n;j++) M(j,i)=std::conj(M(i,j)); }
    return M;
}

// The two-level ladder the gates run on (the second level a factor 4 coarser in Ecut, as the production ladder).
struct Ladder { std::vector<ivec3_t> N; std::vector<double> ecut; };
Ladder Two() { return {{ivec3_t(24,24,24), ivec3_t(12,12,12)}, {30.0, 7.5}}; }
Ladder One() { return {{ivec3_t(20,20,20)}, {30.0}}; }

//! GATE 1: q = 0, Hermitian δD == the ground-state collocation (geometry-only screen), at a non-TRIM k.
void QZeroIsTheGroundState(const Periodic& p, const UnitCell& cell, const char* what)
{
    ASSERT_TRUE(p.lc && p.tc) << what << ": the block does not realise both collocation faces";
    const Ladder L=Two();
    const rvec3_t k(0.25,0.0,0.125);
    const mat_t<dcmplx> dD=RandomMatrix(p.n, 88172645463325252ULL, true);
    chmat_t D(p.n);
    for (size_t i=0;i<p.n;i++) for (size_t j=i;j<p.n;j++) D(i,j)=dD(i,j);
    const GeometryOnlyScreener screen(CollocationEps());
    const std::vector<rvec_t>  rho=p.lc->CollocateDensity(D, PhaseOf(k), cell, L.N, L.ecut, screen);
    const std::vector<cvec_t>  u  =p.tc->CollocateTransition(dD, PhaseOf(k), rvec3_t(0,0,0), cell, L.N, L.ecut);
    ASSERT_EQ(rho.size(), u.size());
    double d=0, sc=0, im=0;
    for (size_t l=0;l<u.size();l++)
        for (size_t g=0;g<u[l].size();g++)
        {
            d =qchem::NanMax(d , std::abs(u[l][g].real()-rho[l][g]));
            im=qchem::NanMax(im, std::abs(u[l][g].imag()));
            sc=qchem::NanMax(sc, std::abs(rho[l][g]));
        }
    std::printf("  [transition q=0] %-28s max|u-rho| %.2e  max|Im u| %.2e  (max|rho| %.2e)\n", what, d, im, sc);
    ASSERT_GT(sc, 1e-6) << what;
    EXPECT_LT(d , 1e-10*sc) << what << ": q=0 transition collocation != ground-state collocation";
    EXPECT_LT(im, 1e-10*sc) << what << ": a Hermitian δD at q = 0 must collocate a REAL density";
}

} // namespace

TEST(M_TransitionCollocation, QZero_EqualsTheGroundState_Uncontracted)
{
    const UnitCell cell=SiCell();
    QZeroIsTheGroundState(Make(BasisSetData::SIPP_SR, cell, false), cell, "Si SIPP_SR cartesian");
}
TEST(M_TransitionCollocation, QZero_EqualsTheGroundState_Spherical)
{
    const UnitCell cell=MnOCell();
    const Periodic c=Make(BasisSetData::VALENCE_LOWQ_VA, cell, false), v=Make(BasisSetData::VALENCE_LOWQ_VA, cell, true);
    ASSERT_LT(v.n, c.n) << "the spherical view must drop Cartesian contaminants, or this gate does not test T";
    QZeroIsTheGroundState(v, cell, "MnO VA spherical view");
}
TEST(M_TransitionCollocation, QZero_EqualsTheGroundState_Contracted)
{
    const UnitCell cell=WaterBox();
    QZeroIsTheGroundState(Make(BasisSetData::DZVP, cell, false), cell, "H2O dzvp (contracted)");
}

//! GATE 2: at q != 0 the scatter and the gather are EXACT adjoints, on the two-level ladder.
TEST(M_TransitionCollocation, ScatterGather_AreExactAdjoints)
{
    const UnitCell cell=MnOCell();
    for (bool spherical : {false, true})
    {
        const Periodic p=Make(BasisSetData::VALENCE_LOWQ_VA, cell, spherical);
        ASSERT_TRUE(p.tc);
        const Ladder L=Two();
        const rvec3_t k(0.25,0.0,0.125), q(0.5,0.25,0.0);
        const mat_t<dcmplx> dD=RandomMatrix(p.n, 1181783497276652981ULL, false);
        const std::vector<cvec_t> u=p.tc->CollocateTransition(dD, PhaseOf(k), q, cell, L.N, L.ecut);
        std::vector<cvec_t> v(u.size());
        unsigned long long r=0x9E3779B97F4A7C15ULL;
        for (size_t l=0;l<u.size();l++)
        {
            v[l]=cvec_t(u[l].size());
            for (size_t g=0;g<v[l].size();g++)
            { r^=r<<13; r^=r>>7; r^=r<<17; const double a=double(r%2000)/1000.0-1.0;
              r^=r<<13; r^=r>>7; r^=r<<17; const double b=double(r%2000)/1000.0-1.0; v[l][g]=dcmplx(a,b); }
        }
        const mat_t<dcmplx> h=p.tc->IntegrateTransition(v, PhaseOf(k), q, cell, L.N, L.ecut);
        dcmplx lhs(0.0), rhs(0.0);
        for (size_t l=0;l<u.size();l++)
        {
            const double w=cell.GetCellVolume()/double(u[l].size());
            for (size_t g=0;g<u[l].size();g++) lhs+=w*std::conj(u[l][g])*v[l][g];
        }
        for (size_t i=0;i<p.n;i++) for (size_t j=0;j<p.n;j++) rhs+=std::conj(dD(i,j))*h(i,j);
        const double sc=std::abs(lhs);
        std::printf("  [transition adjoint] %s  |<u,v> - Tr(dD^H h)| = %.3e  (rel %.2e)\n",
                    spherical ? "spherical view" : "cartesian", std::abs(lhs-rhs), std::abs(lhs-rhs)/sc);
        ASSERT_GT(sc, 1e-8) << "the pairing must be non-trivial";
        EXPECT_LT(std::abs(lhs-rhs), 1e-12*sc) << "the transition scatter and gather are not adjoint";
    }
}

//! GATE 3: u against EXPLICIT Bloch sums at a non-TRIM k and q (a single-level ladder: u is then pointwise).
TEST(M_TransitionCollocation, PeriodicPart_EqualsExplicitBlochSums)
{
    const UnitCell cell=SiCell();
    const Periodic p=Make(BasisSetData::SIPP_SR, cell, false);
    ASSERT_TRUE(p.lc && p.tc);
    const Ladder L=One();
    const rvec3_t k(0.25,0.0,0.125), q(0.5,0.25,0.0), kq=k+q;
    const mat_t<dcmplx> dD=RandomMatrix(p.n, 7640891576956012809ULL, false);
    const std::vector<cvec_t> u=p.tc->CollocateTransition(dD, PhaseOf(k), q, cell, L.N, L.ecut);
    const ivec3_t N=L.N[0];
    blazem::VecBuilder<rvec3_t> ptb; std::vector<size_t> idx;
    for (int a : {0, 3, 7, 11, 17}) for (int b : {1, 9, 14}) for (int c : {2, 10, 19})
    {
        push_back(ptb, cell.ToCartesian(rvec3_t(double(a)/N.x, double(b)/N.y, double(c)/N.z)));
        idx.push_back((size_t(a)*N.y+b)*N.z+c);
    }
    const rvec3vec_t pts=ptb.take();
    mat_t<dcmplx> Pk, Pkq;
    p.lc->BlochPointValues(pts, PhaseOf(k),  cell, Pk);
    p.lc->BlochPointValues(pts, PhaseOf(kq), cell, Pkq);
    double d=0, sc=0;
    for (size_t t=0;t<pts.size();t++)
    {
        dcmplx drho(0.0);
        for (size_t i=0;i<p.n;i++) for (size_t j=0;j<p.n;j++) drho+=dD(i,j)*Pkq(t,i)*std::conj(Pk(t,j));
        const rvec3_t f=cell.ToFractional(pts[t]);
        const double a=-kTwoPi*(q.x*f.x+q.y*f.y+q.z*f.z);
        const dcmplx ref=drho*dcmplx(std::cos(a),std::sin(a));
        d =qchem::NanMax(d , std::abs(u[0][idx[t]]-ref));
        sc=qchem::NanMax(sc, std::abs(ref));
    }
    std::printf("  [transition vs Bloch sums] %zu points  max|u - e^{-iqr} drho| %.2e  (max|u| %.2e)\n", pts.size(), d, sc);
    ASSERT_GT(sc, 1e-6);
    EXPECT_LT(d, 1e-9*sc) << "the transition collocation disagrees with explicit Bloch sums";
}


//! D-CUBE0: the production collocate (CollocateDensity) and gather (IntegratePotential) must give the SAME numbers
//! on the default separable-contraction route and on the reference box walk (GPW_CONTRACT_CUBE=0).  Until this test
//! the walk was only ever checked kernel-by-kernel in M_PG_BoxWalk; nothing exercised the production routing, so a
//! regression in the walk arm (the oracle a future change is judged against) could sit unseen.  Both routes are eps-
//! converged answers to one sum, so they agree at the screening tier, not bitwise (no per-component screen on the cube).
// Run on an uncontracted basis (Si SIPP_SR: one cube per LMultiplet pair) and a CONTRACTED one (H2O dzvp: one cube per
// PRIMITIVE pair, each with its own box -- the walk sized one box from the most diffuse primitives; OpenWork §3, the
// CH4 MOLOPT crawl, 2026-11-02).
static void WalkAndContractionAgree(const UnitCell& cell, BasisSetData data, const char* what)
{
    const Ladder L=Two();
    const rvec3_t k(0.25,0.0,0.125);
    const GeometryOnlyScreener screen(CollocationEps());

    std::vector<rvec_t> rho[2]; chmat_t h[2]; size_t n=0;
    for (int route=0; route<2; route++)                       // 0 = contraction (default), 1 = reference walk
    {
        const Periodic p=Make(data, cell, false, {.contractCube=(route==0)});   // a FRESH basis per route, bound before any integral
        ASSERT_TRUE(p.lc);
        n=p.n;
        const mat_t<dcmplx> Dm=RandomMatrix(n, 88172645463325252ULL, true);
        chmat_t D(n);
        for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)=Dm(i,j);
        rho[route]=p.lc->CollocateDensity(D, PhaseOf(k), cell, L.N, L.ecut, screen);
        std::vector<rvec_t> V(rho[route].size());             // an arbitrary smooth-ish field: the density itself
        for (size_t l=0;l<V.size();l++) V[l]=rho[route][l];
        h[route]=p.lc->IntegratePotential(V, PhaseOf(k), cell, L.N, L.ecut, screen);
    }

    double dRho=0, sRho=0;
    for (size_t l=0;l<rho[0].size();l++)
        for (size_t g=0;g<rho[0][l].size();g++)
        { dRho=qchem::NanMax(dRho, std::abs(rho[0][l][g]-rho[1][l][g])); sRho=qchem::NanMax(sRho, std::abs(rho[0][l][g])); }
    double dH=0, sH=0;
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++)
    { dH=qchem::NanMax(dH, std::abs(dcmplx(h[0](i,j))-dcmplx(h[1](i,j)))); sH=qchem::NanMax(sH, std::abs(dcmplx(h[0](i,j)))); }
    std::printf("  [walk vs contraction] %-12s max|drho|/max|rho| = %.2e   max|dh|/max|h| = %.2e\n", what, dRho/sRho, dH/sH);
    ASSERT_GT(sRho, 1e-6) << what;
    ASSERT_GT(sH, 1e-8) << what;
    EXPECT_LT(dRho, 1e-10*sRho) << what << ": the two collocation routes disagree on the density";
    EXPECT_LT(dH,   1e-10*sH)  << what << ": the two gather routes disagree on the potential matrix";
}
TEST(M_TransitionCollocation, WalkAndContractionRoutesAgree)
{
    WalkAndContractionAgree(SiCell(),   BasisSetData::SIPP_SR, "Si SIPP_SR");
    WalkAndContractionAgree(WaterBox(), BasisSetData::DZVP,    "H2O dzvp");
}

// ---- D-ENV step 5/6a: the typed GPW tolerances; the environment is NOT a way to set them ----
#include <cstdlib>
import qchem.BasisSet.Gaussian.Lattice.GPWTolerances;
TEST(GPWTolerances, DefaultsAreTodaysBehaviourAndTheRetiredEnvironmentIsIgnored)
{
    using namespace qchem::BasisSet::Gaussian;
    GPWTolerances t;
    EXPECT_EQ(t.vlocEps, 0.0) << "DERIVED (2026-11-02): the facade writes the accuracy target's";
    EXPECT_EQ(kVlocEpsNoTarget, 1e-5) << "and a run without a target keeps the old tolerance";
    // (GridAccuracy takes eps as a required argument beside its calibration: a small builder.)
    auto Accuracy=[](double eps, double vlocRoutingEta=GridCalibration{}.vlocRoutingEta)
    { GridCalibration c; c.vlocRoutingEta=vlocRoutingEta; return GridAccuracy(eps, c); };
    EXPECT_DOUBLE_EQ(Accuracy(1e-5).VlocEps(), 1e-6);
    EXPECT_EQ(Accuracy(1e-5).RigorousVlocEps(), 1e-5) << "the rigorous per-pair map is the identity";
    EXPECT_EQ(GridCalibration{}.vlocRoutingEta, 10.0) << "the measured calibration (delivered/bound <= 6, >= 1.5 x margin), an expert knob";
    EXPECT_EQ(Accuracy(1e-5).VlocEps(), 1e-5/10.0) << "the default is bit-identical to the old eps/10";
    EXPECT_DOUBLE_EQ((Accuracy(1e-5, 2.0)).VlocEps(), 5e-6) << "a non-default calibration reaches VlocEps";
    EXPECT_EQ(t.localPPRelCutoff, 30.0);
    EXPECT_EQ(t.relFieldSharp, 0.0) << "no beta floor under the pair routing (2026-11-24): the absolute bound replaces it";
    EXPECT_EQ(t.pairRoutingEps, 0.0) << "0 = derived from the target (2026-12-12)";
    EXPECT_EQ(PairRoutingEps(t), kPairRoutingEps) << "with no target: the pair routing's named calibration";
    // THE alpha_max RULE (user ruling 2026-12-12): eps_route = eps / eta(alpha_max), the rigorous per-pair map the identity, eta the
    // measured envelope per client; a stated pairRoutingEps wins (PairRoutingEps(t) reads it as is).
    EXPECT_EQ(Accuracy(1e-5).RigorousPairRoutingEps(), 1e-5);
    EXPECT_DOUBLE_EQ(Accuracy(1e-5).cal.PairRoutingEta(ErrorMeasure::Energy, 2.0), 0.072*std::pow(2.0, 0.83));
    EXPECT_DOUBLE_EQ(Accuracy(1e-5).cal.PairRoutingEta(ErrorMeasure::MatrixElements, 36.0), 0.45*std::pow(36.0, 1.06));
    EXPECT_DOUBLE_EQ(Accuracy(1e-5).PairRoutingEps(ErrorMeasure::Energy, 2.0), 1e-5/(0.072*std::pow(2.0, 0.83)));
    EXPECT_GE(kPairRoutingEtaEnergy.At(40.0), 1.517903) << "the envelope bounds LiF's measured eta_E/atom";
    EXPECT_GE(kPairRoutingEtaMatrix.At(36.0), 19.726)   << "the envelope bounds MnO2 dD's measured eta_H";
    { GPWTolerances s; s.pairRoutingEps=1e-9; EXPECT_EQ(PairRoutingEps(s), 1e-9) << "stated wins"; }
    EXPECT_DOUBLE_EQ(SpectralReach(1.0, 0, 1e-7), 2.0*std::log(1e7)) << "the rigorous bound: ecut >= 2 p ln(1/eps)";
    EXPECT_TRUE(t.mgridEcuts.empty());
    EXPECT_EQ(ScreenEps(t), kScreenEpsNoTarget);  EXPECT_EQ(DensityEps(t), kScreenEpsNoTarget);  EXPECT_EQ(t.relCutoff, 0.0);
    EXPECT_NEAR(t.fieldSharp, 2.0/3.0, 1e-15);
    EXPECT_TRUE(t.Describe().empty()) << "defaults print nothing on the banner";
    EXPECT_TRUE(t == GPWTolerances{});
    t.vlocEps=1e-7; t.mgridEcuts={53.33,17.78};
    EXPECT_NE(t.Describe().find("vlocEps"), std::string::npos);
    EXPECT_NE(t.Describe().find("mgridEcuts=53.33,17.78"), std::string::npos);
    EXPECT_FALSE(t == GPWTolerances{});

    // 6a: the old variables are retired and change NOTHING here (no ApplyEnvOverrides exists).  That they are REPORTED with the deck key
    // that replaces them is qchem.Environment's claim, tested beside it in UTCalculation (Environment moved up, qcCommon review 2026-12-22).
    setenv("GPW_SCREEN_EPS","1e-6",1);
    EXPECT_EQ(ScreenEps(GPWTolerances{}), kScreenEpsNoTarget) << "a retired variable must not reach the typed default";
    unsetenv("GPW_SCREEN_EPS");
}

// A tolerance BOUND on the molecular basis (ToleranceBinding, the builder's door -- D-ENV-TOL option A) REACHES its pair loops (a looser
// analytic screen moves the lattice-summed overlap, a little), and re-binding the default restores the bits -- the tolerance-dependent
// caches are dropped and rebuilt, none of it leaks across settings.  (The test binds after building, as a builder would; it cheats
// with a const_cast because the fixture hands out the const basis.)
TEST(GPWTolerances, BindTolerancesReachesThePairLoopsAndIsReversible)
{
    const UnitCell cell=SiCell();
    const Periodic p=Make(BasisSetData::SIPP_SR, cell, false);
    const Periodic_Gaussian_IBS* pg=nullptr;
    for (auto ibs : const_cast<BasisSet::Real_BS&>(*p.bs).Iterate<BasisSet::Real_OIBS>()) { pg=dynamic_cast<const Periodic_Gaussian_IBS*>(ibs); break; }
    ASSERT_NE(pg, nullptr);
    auto* bind=dynamic_cast<ToleranceBinding*>(const_cast<BasisSet::Real_BS*>(p.bs.get()));
    ASSERT_NE(bind, nullptr) << "the MnD Cartesian set offers the builder's door";
    const auto phase=PhaseOf(rvec3_t(0.25,0.0,0.125));
    auto diff=[&](const chmat_t& a, const chmat_t& b)
    { double d=0; for (size_t i=0;i<p.n;i++) for (size_t j=i;j<p.n;j++) d=qchem::NanMax(d,std::abs(dcmplx(a(i,j))-dcmplx(b(i,j)))); return d; };
    const chmat_t S0=pg->MakeOverlap(phase,cell);
    GPWTolerances loose; loose.screenEps=1e-3;
    bind->BindTolerances(loose);
    EXPECT_EQ(pg->Tolerances().screenEps, 1e-3);
    const chmat_t S1=pg->MakeOverlap(phase,cell);
    EXPECT_GT(diff(S0,S1), 1e-9) << "a 1e-3 screen must drop terms the 1e-10 screen kept";
    EXPECT_LT(diff(S0,S1), 1e-1);
    bind->BindTolerances(GPWTolerances{});
    EXPECT_EQ(diff(S0,pg->MakeOverlap(phase,cell)), 0.0) << "restoring the default restores the bits";
}

// The guard: once a basis has built collocation work, a DIFFERENT tolerance is a broken invariant (two evaluators sharing one basis),
// so it throws; the same tolerance is a no-op.
TEST(GPWTolerances, BindTolerancesThrowsIfChangedAfterCollocationWork)
{
    const UnitCell cell=SiCell();
    const Periodic p=Make(BasisSetData::SIPP_SR, cell, false);
    auto* bind=dynamic_cast<ToleranceBinding*>(const_cast<BasisSet::Real_BS*>(p.bs.get()));
    ASSERT_NE(bind, nullptr);
    GPWTolerances loose; loose.screenEps=1e-6;
    bind->BindTolerances(loose);                   // before any work: fine
    const Ladder L=One();
    chmat_t D(p.n);
    for (size_t i=0;i<p.n;i++) for (size_t j=i;j<p.n;j++) D(i,j)=(i==j);
    const GeometryOnlyScreener screen(DensityEps(loose));
    (void)p.lc->CollocateDensity(D, PhaseOf(rvec3_t(0,0,0)), cell, L.N, L.ecut, screen);   // builds the task list
    EXPECT_NO_THROW(bind->BindTolerances(loose));   // equal: no-op
    EXPECT_THROW(bind->BindTolerances(GPWTolerances{}), std::runtime_error);
}

// D-ENV 6c: the retired A/B switches survive as a per-basis CollocationRoute.  The exp recurrence is ulp-level against direct evaluation,
// and the route belongs to the basis it was bound on (until 2026-11-23 it was a process-wide static that a test had to reset).
TEST(GPWTolerances, TheExpRecurrenceIsUlpLevelAndTheRouteIsPerBasis)
{
    const UnitCell cell=SiCell();
    const Periodic p=Make(BasisSetData::SIPP_SR, cell, false);
    const Ladder L=One();
    chmat_t D(p.n);
    for (size_t i=0;i<p.n;i++) for (size_t j=i;j<p.n;j++) D(i,j)=0.1*(1.0+0.01*double(i+j));
    const GeometryOnlyScreener screen(CollocationEps());
    auto rho=[&](bool recurrence)
    {
        const Periodic q=Make(BasisSetData::SIPP_SR, cell, false, {.expRecurrence=recurrence});   // a FRESH basis per arm
        return q.lc->CollocateDensity(D, PhaseOf(rvec3_t(0,0,0)), cell, L.N, L.ecut, screen);
    };
    const auto a=rho(true), b=rho(false);
    double d=0, sc=0;
    for (size_t l=0;l<a.size();l++) for (size_t g=0;g<a[l].size();g++) { d=qchem::NanMax(d,std::abs(a[l][g]-b[l][g])); sc=qchem::NanMax(sc,std::abs(a[l][g])); }
    EXPECT_GT(sc,1e-6);
    EXPECT_LT(d, 1e-12*sc) << "the exp recurrence is a ~n*eps accurate rebuild of the same tables";
}

//! The pair-loop tolerances of the block \a ev belongs to.
const GPWTolerances& TolerancesOf(const Evaluators::PG_Cart_MnD::NR_Evaluator& ev) {return dynamic_cast<const GaussianSharpness&>(ev).Tolerances();}
// ---- THE R-RESOLVED 1E SERIES (short-PP lever 2, lane A 2026-11-07) -------------------------------------------------------------
// Each lattice-summed 1E operator's integrals {K_ij(n)} are computed once and phased per k (LatticeSums; the local Gaussian still in the MnD
// evaluator).  The gate: at several k (Gamma, a TRIM, two generic) on a two-atom cell, that equals the definition, summed afresh at each k,
// to summation roundoff.
namespace {
//! The definition of S, T and the nuclear matrix, one function pair and image at a time.  \a reach(contraction, contraction) = how far the images go.
template <class Kernel, class Reach>
chmat_t PerK(const Evaluators::PG_Cart_MnD::NR_Evaluator& ev, const LatticeSum1E::cellphase_t& phase, const UnitCell& cell, Kernel K, Reach reach)
{
    const auto& M=ev.Functions().LMultiplets();
    chmat_t S(ev.size());
    for (size_t a=0;a<M.size();a++) for (size_t b=a;b<M.size();b++)
        for (size_t i=M[a].begin;i<M[a].end;i++) for (size_t j=std::max(i,M[b].begin);j<M[b].end;j++)
        {
            const rvec3_t cj=ev.radials[j]->GetCenter();
            dcmplx s(0.0);
            ForEachImage(cell, ev.radials[i]->GetCenter()-cj, reach(a,b), [&](const ivec3_t& n, const rvec3_t& R)
            {
                const BasisSet::PrimitiveStore scratch;
                s+=phase(n)*K(scratch, *ev.radials[i], ev.radials[j]->AtCenter(cj+R), ev.pols[i], ev.pols[j]);
            });
            s*=ev.ns[i]*ev.ns[j];
            S(i,j) = i==j ? dcmplx(std::real(s),0.0) : s;
        }
    return S;
}
//! The same for a field: \a ofZ on every atom of the cell and its images, one function pair, image, Gaussian and monomial at a time.
chmat_t PerKField(const Evaluators::PG_Cart_MnD::NR_Evaluator& ev, const LatticeSum1E::cellphase_t& phase, const UnitCell& cell, const LatticeSums::field_t& ofZ)
{
    using namespace Evaluators::PG_Cart_MnD;
    const KernelBounds bounds(ev.Functions());
    const double eps=ScreenEps(TolerancesOf(ev)), lne=-std::log(eps);
    struct Image { double alpha; rvec3_t C; std::unique_ptr<GaussianRF> radial; std::vector<Math::CartTerm> terms; };
    std::vector<Image> field;
    for (const auto& x : bounds.FieldImages(cell, ofZ, &cell, eps))
        field.push_back({x.g.alpha, x.g.center, std::make_unique<GaussianRF>(x.g.alpha, x.g.center, 2), x.g.terms});
    auto least=[](const GaussianRF& r) {double a=r.GetExponents()[0]; for (double e : r.GetExponents()) a=std::min(a,e); return a;};
    return PerK(ev, phase, cell, [&](const auto& ps, const auto& ri, const auto& rj, const auto& pi, const auto& pj)
    {
        double s=0.0;
        for (const Image& x : field)
        {
            if (ThreeGaussianExponent(least(ri), ri.GetCenter(), least(rj), rj.GetCenter(), x.alpha, x.C)>lne) continue;
            for (const auto& t : x.terms) s+=t.c*x.radial->Overlap3C(ps, ri, rj, pi, pj, Polarization(t.p));
        }
        return s;
    }, [&](size_t a, size_t b) {return bounds.PrefactorReach(a,b,eps);});
}
//! \a file: a basis FILE to read instead of \a data (the MOLOPT case, whose ExponentSets span several l).
void SeriesEqualsPerK(BasisSetData data, const UnitCell& cell, const char* what, const std::string& file="")
{
    using Evaluators::PG_Cart_MnD::NR_Evaluator;
    std::shared_ptr<const BasisSet::Real_BS> bs(file.empty() ? Factory(data, &cell, Engine::MnD, Angular::Cartesian)
                                                             : FactoryFromFile(file, &cell, Engine::MnD, Angular::Cartesian));
    const NR_Evaluator* ev=nullptr;
    const LatticeSum1E* sums=nullptr;
    size_t n=0;
    for (auto ibs : const_cast<BasisSet::Real_BS&>(*bs).Iterate<BasisSet::Real_OIBS>())
    {   ev=dynamic_cast<const NR_Evaluator*>(ibs); sums=dynamic_cast<const LatticeSum1E*>(ibs); n=ibs->GetNumFunctions(); break; }   // unit tests may cast to the concrete
    ASSERT_TRUE(ev && sums) << what;
    const KernelBounds bounds(ev->Functions());
    const double eps=ScreenEps(TolerancesOf(*ev));
    // A local Gaussian operator with a polynomial part, as the GTH short PP: g(r) = (-1.3 + 0.4 r^2) e^{-0.9 r^2}, same at every Z.
    auto opForZ=[](int)
    {
        LatticeSum1E::GaussianFunction g; g.alpha=0.9;
        g.terms.push_back({{0,0,0},-1.3});
        g.terms.push_back({{2,0,0},0.4}); g.terms.push_back({{0,2,0},0.4}); g.terms.push_back({{0,0,2},0.4});
        return g;
    };
    auto maxDiff=[&](const chmat_t& a, const chmat_t& b, double& scale)
    {
        double d=0; scale=0;
        for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++)
        {   d=qchem::NanMax(d,std::abs(dcmplx(a(i,j))-dcmplx(b(i,j)))); scale=qchem::NanMax(scale,std::abs(dcmplx(b(i,j)))); }
        return d;
    };
    for (const rvec3_t& k : {rvec3_t(0,0,0), rvec3_t(0.5,0,0), rvec3_t(0.25,0.0,0.125), rvec3_t(0.1,0.3,-0.2)})
    {
        const auto phase=PhaseOf(k);
        struct Op { const char* name; chmat_t series, perK; };
        const Op ops[]={
            {"overlap", sums->MakeOverlap(phase,cell), PerK(*ev, phase, cell,
                [](const auto& ps, const auto& ri, const auto& rj, const auto& pi, const auto& pj) {return ri.Overlap2C(ps,rj,pi,pj);},
                [&](size_t a, size_t b) {return bounds.Reach(SeriesKernel::Overlap,a,b,eps);})},
            {"kinetic", sums->MakeKinetic(phase,cell), PerK(*ev, phase, cell,
                [](const auto& ps, const auto& ri, const auto& rj, const auto& pi, const auto& pj) {return ri.Grad2(ps,rj,pi,pj);},
                [&](size_t a, size_t b) {return bounds.Reach(SeriesKernel::Kinetic,a,b,eps);})},
            {"nuclear", sums->MakeNuclear(phase,cell,&cell), PerK(*ev, phase, cell,
                [&](const auto& ps, const auto& ri, const auto& rj, const auto& pi, const auto& pj) {return ri.Nuclear(ps,rj,pi,pj,&cell);},
                [&](size_t a, size_t b) {return bounds.PrefactorReach(a,b,eps);})},
            {"local Gaussian", sums->MakeLocalGaussian(phase,cell,&cell,opForZ), PerKField(*ev,phase,cell,opForZ)}};
        for (const Op& o : ops)
        {
            double scale=0;
            const double d=maxDiff(o.series, o.perK, scale);
            // Summation roundoff: a few hundred terms per element at ~1e-16 each, in another order than the reference's for the local Gaussian.
            const double tol = std::string(o.name)=="local Gaussian" ? 1e-13 : 1e-14;
            EXPECT_GT(scale, 0.0) << what << " " << o.name;
            EXPECT_LE(d, tol*scale) << what << " " << o.name << " at k=(" << k.x << "," << k.y << "," << k.z << ")";
            if (std::string(o.name)=="local Gaussian")
                std::printf("  [series vs per-k] %-28s local Gaussian k=(%g,%g,%g)  max|d| %.2e (scale %.2e)\n", what, k.x,k.y,k.z, d, scale);
        }
    }
    // The memo is a function of its inputs: a second call at another k reads the same series and still matches.
    const auto phase=PhaseOf(rvec3_t(0.375,-0.125,0.25));
    double scale=0;
    EXPECT_LE(maxDiff(sums->MakeLocalGaussian(phase,cell,&cell,opForZ), PerKField(*ev,phase,cell,opForZ), scale), 1e-13*scale);
}
} // namespace

//! THREAD-COUNT IDENTITY (lane S 2026-12-19, OpenWork §4 G9): the S / T / nuclear series threaded over rows and the set-blocked local
//! Gaussian over ordered set pairs, each writing only its own pairs' term lists in image order and concatenated in order: the matrices
//! from a FRESH basis (the series is cached per basis) at 1 and at 4 threads are bit-identical, at a non-TRIM k.
TEST(LatticeSeries, TheSeriesAreBitIdenticalAcrossThreads_MnO)
{
    const UnitCell cell=MnOCell();
    auto opForZ=[](int)
    {
        LatticeSum1E::GaussianFunction g; g.alpha=0.9;
        g.terms.push_back({{0,0,0},-1.3});
        g.terms.push_back({{2,0,0},0.4}); g.terms.push_back({{0,2,0},0.4}); g.terms.push_back({{0,0,2},0.4});
        return g;
    };
    const auto phase=PhaseOf(rvec3_t(0.25,0.0,0.125));
    auto build=[&](int threads)
    {
        std::shared_ptr<const BasisSet::Real_BS> bs(Factory(BasisSetData::VALENCE_LOWQ_VA, &cell, Engine::MnD, Angular::Cartesian));
        const LatticeSum1E* ev=nullptr;
        for (auto ibs : const_cast<BasisSet::Real_BS&>(*bs).Iterate<BasisSet::Real_OIBS>()) { ev=dynamic_cast<const LatticeSum1E*>(ibs); break; }
        if (!ev) throw std::logic_error("TheSeriesAreBitIdenticalAcrossThreads: no lattice sums");
        const ScopedWorkerThreads t(threads);
        return std::vector<chmat_t>{ev->MakeOverlap(phase,cell), ev->MakeKinetic(phase,cell), ev->MakeNuclear(phase,cell,&cell),
                                    ev->MakeLocalGaussian(phase,cell,&cell,opForZ)};
    };
    const std::vector<chmat_t> m1=build(1), m4=build(4);
    const char* names[]={"overlap","kinetic","nuclear","local Gaussian"};
    for (size_t o=0;o<m1.size();o++)
        for (size_t i=0;i<m1[o].rows();i++) for (size_t j=i;j<m1[o].columns();j++)
            ASSERT_EQ(dcmplx(m1[o](i,j)), dcmplx(m4[o](i,j))) << names[o] << " (" << i << "," << j << ")";
}
TEST(LatticeSeries, TheRResolvedRouteEqualsThePerKRoute_Si)  { SeriesEqualsPerK(BasisSetData::SIPP_SR, SiCell(),  "Si SIPP_SR"); }
TEST(LatticeSeries, TheRResolvedRouteEqualsThePerKRoute_MnO) { SeriesEqualsPerK(BasisSetData::VALENCE_LOWQ_VA, MnOCell(), "MnO valence (d LMultiplets)"); }
//! MOLOPT: every contraction of an atom on one exponent vector, so an ExponentSet holds s, p and d members together (the case the
//! set-blocked local Gaussian exists for; LiCoO2's local-PP SHORT).  The local Gaussian ONLY, at Gamma and one non-TRIM k, in a 14 bohr
//! box: the per-function reference is the slow kernel this replaced (the four-k, four-operator SeriesEqualsPerK on the 9-10 bohr water box
//! ran 39 min), and the S / T / nuclear series do not change with it.
TEST(LatticeSeries, TheSetBlockedLocalGaussianEqualsThePerFunctionKernel_WaterMolopt)
{
    using Evaluators::PG_Cart_MnD::NR_Evaluator;
    UnitCell cell(Matrix3D<double>(14.0,0.0,0.0, 0.0,14.5,0.0, 0.0,0.0,15.0));
    cell.AddAtom(8, {0.50,0.50,0.50});
    cell.AddAtom(1, {0.565,0.555,0.50});
    cell.AddAtom(1, {0.45,0.56,0.50});
    std::shared_ptr<const BasisSet::Real_BS> bs(FactoryFromFile("dzvp_molopt_gth.bsd", &cell, Engine::MnD, Angular::Cartesian));
    const NR_Evaluator* ev=nullptr; const LatticeSum1E* sums=nullptr; size_t n=0;
    for (auto ibs : const_cast<BasisSet::Real_BS&>(*bs).Iterate<BasisSet::Real_OIBS>())
    {   ev=dynamic_cast<const NR_Evaluator*>(ibs); sums=dynamic_cast<const LatticeSum1E*>(ibs); n=ibs->GetNumFunctions(); break; }
    ASSERT_TRUE(ev && sums);
    auto opForZ=[](int)
    {
        LatticeSum1E::GaussianFunction g; g.alpha=0.9;
        g.terms.push_back({{0,0,0},-1.3});
        g.terms.push_back({{2,0,0},0.4}); g.terms.push_back({{0,2,0},0.4}); g.terms.push_back({{0,0,2},0.4});
        return g;
    };
    for (const rvec3_t& k : {rvec3_t(0,0,0), rvec3_t(0.25,0.0,0.125)})
    {
        const chmat_t a=sums->MakeLocalGaussian(PhaseOf(k),cell,&cell,opForZ), b=PerKField(*ev,PhaseOf(k),cell,opForZ);
        double d=0, scale=0;
        for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++)
        {   d=qchem::NanMax(d,std::abs(dcmplx(a(i,j))-dcmplx(b(i,j)))); scale=qchem::NanMax(scale,std::abs(dcmplx(b(i,j)))); }
        std::printf("  [series vs per-k] water dzvp_molopt_gth 14 bohr  local Gaussian k=(%g,%g,%g)  max|d| %.2e (scale %.2e)\n", k.x,k.y,k.z, d, scale);
        ASSERT_GT(scale, 0.0);
        EXPECT_LE(d, 1e-13*scale) << "the set-blocked series and the per-function kernel differ beyond summation roundoff";
    }
}

// ---- THE PER-KERNEL 1E SERIES SCREEN (lane B 2026-11-10; KernelBounds, doc/Pins.md pin 1) ---------------------------
// The overlap and kinetic series used to screen on the pair prefactor exp(-mu d^2) alone, and so dropped kinetic terms up to 1.9e-6 Ha
// on MnO at screenEps 1e-10.  Each is now screened on a rigorous bound of its own kernel.  Two gates:
//   1. the bound HOLDS: |ns_i ns_j K_ij(n)| <= KernelBounds::Block(r = |d|) for every component pair and every image out to past the reach
//      (Si sp, MnO with d LMultiplets, the contracted water dzvp), and the reach is where the bound falls below screenEps;
//   2. the screened series at the production screenEps CONVERGES to the eps -> 0 series: every element within 30 screenEps (the
//      per-term contract's remainder; the measurement is at the gate).
namespace {
struct SeriesFixture { std::shared_ptr<const BasisSet::Real_BS> bs; const Evaluators::PG_Cart_MnD::NR_Evaluator* ev=nullptr; const LatticeSum1E* sums=nullptr; };
SeriesFixture MakeSeries(BasisSetData data, const UnitCell& cell)
{
    SeriesFixture f;
    f.bs.reset(Factory(data, &cell, Engine::MnD, Angular::Cartesian));
    for (auto ibs : const_cast<BasisSet::Real_BS&>(*f.bs).Iterate<BasisSet::Real_OIBS>())
    {   f.ev=dynamic_cast<const Evaluators::PG_Cart_MnD::NR_Evaluator*>(ibs); f.sums=dynamic_cast<const LatticeSum1E*>(ibs); break; }   // unit tests may cast to the concrete
    return f;
}
void KernelBoundHolds(BasisSetData data, const UnitCell& cell, const char* what)
{
    using NR=Evaluators::PG_Cart_MnD::NR_Evaluator;
    const SeriesFixture f=MakeSeries(data, cell);
    ASSERT_NE(f.ev, nullptr) << what;
    const NR& ev=*f.ev;
    const double eps=ScreenEps(TolerancesOf(ev));
    const KernelBounds bounds(ev.Functions());
    const auto& M=ev.Functions().LMultiplets();
    std::vector<double> block;
    for (SeriesKernel K : {SeriesKernel::Overlap, SeriesKernel::Kinetic})
    {
        const char* kn= K==SeriesKernel::Overlap ? "overlap" : "kinetic";
        double worst=0.0;      // max |K| / bound (must be <= 1)
        double maxOut=0.0;     // max |K| beyond the reach (must be < eps)
        size_t checked=0;
        for (size_t a=0;a<M.size();a++) for (size_t b=0;b<M.size();b++) for (size_t i=M[a].begin;i<M[a].end;i++)
            for (size_t j=M[b].begin;j<M[b].end;j++)
            {
                const double reach=bounds.Reach(K,a,b,eps);
                const size_t at=(i-M[a].begin)*M[b].size()+(j-M[b].begin);
                bounds.Block(K,a,b,reach*(1.0+1e-9),block);
                EXPECT_LT(block[at], eps) << what << " " << kn << " (" << i << "," << j << ")";
                const rvec3_t cj=ev.radials[j]->GetCenter(), dij=ev.radials[i]->GetCenter()-cj;
                const double rTest=1.25*reach;
                for (const auto& n : LatticePointsInSphere(cell, rTest+norm(dij)))
                {
                    const rvec3_t Roff=cell.ToCartesian(rvec3_t(double(n.x),double(n.y),double(n.z)));
                    const double r=norm(dij-Roff);
                    if (r>rTest) continue;
                    const auto img=ev.radials[j]->AtCenter(cj+Roff);
                    const BasisSet::PrimitiveStore scratch;   // the image clone's lookups die with the term, as the evaluator's own (S5)
                    const double k=ev.ns[i]*ev.ns[j]*(K==SeriesKernel::Overlap ? ev.radials[i]->Overlap2C(scratch,img,ev.pols[i],ev.pols[j])
                                                                                    : ev.radials[i]->Grad2   (scratch,img,ev.pols[i],ev.pols[j]));
                    bounds.Block(K,a,b,r,block);
                    if (std::abs(k)>1e-300) worst=qchem::NanMax(worst,std::abs(k)/block[at]);
                    if (r>reach) maxOut=qchem::NanMax(maxOut,std::abs(k));
                    checked++;
                }
            }
        EXPECT_GT(checked, ev.size()*ev.size()) << what << " " << kn;
        EXPECT_LE(worst, 1.0+1e-12) << what << " " << kn << ": |K| exceeded its bound";
        EXPECT_LT(maxOut, eps) << what << " " << kn << ": an image past the reach is above screenEps";
        std::printf("[KernelBound] %s %s: %zu images, max |K|/bound %.3g, max |K| past the reach %.3g (eps %.0e)\n",
                    what, kn, checked, worst, maxOut, eps);
    }
}
void ScreenedSeriesConverges(BasisSetData data, const UnitCell& cell, const char* what)
{
    const SeriesFixture prod=MakeSeries(data, cell), exact=MakeSeries(data, cell);
    ASSERT_NE(prod.ev, nullptr) << what;
    auto* bind=dynamic_cast<ToleranceBinding*>(const_cast<BasisSet::Real_BS*>(exact.bs.get()));
    ASSERT_NE(bind, nullptr);
    GPWTolerances tight; tight.screenEps=1e-16;
    bind->BindTolerances(tight);
    const double eps=ScreenEps(TolerancesOf(*prod.ev));
    const size_t n=prod.ev->size();
    for (const rvec3_t& k : {rvec3_t(0,0,0), rvec3_t(0.25,0.0,0.125)})
    {
        const auto phase=PhaseOf(k);
        struct Op { const char* name; chmat_t a, b; };
        const Op ops[]={{"overlap", prod.sums->MakeOverlap(phase,cell), exact.sums->MakeOverlap(phase,cell)},
                        {"kinetic", prod.sums->MakeKinetic(phase,cell), exact.sums->MakeKinetic(phase,cell)}};
        for (const Op& o : ops)
        {
            double d=0;
            for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) d=qchem::NanMax(d,std::abs(dcmplx(o.a(i,j))-dcmplx(o.b(i,j))));
            // The screen is PER TERM (each dropped image is below eps), so an element's remainder is the sum of the first dropped
            // image layers' sub-eps terms, which add COHERENTLY at Gamma: measured 18.6 eps (MnO overlap, Gamma), 8.4 eps (MnO kinetic).
            // The prefactor screen it replaced left 400 eps (overlap) and 19 000 eps (kinetic) on the same MnO cell.
            EXPECT_LT(d, 30.0*eps) << what << " " << o.name << " at k=(" << k.x << "," << k.y << "," << k.z << ")";
            std::printf("[KernelBound] %s %s k=(%g,%g,%g): max|M(eps %.0e) - M(1e-16)| = %.3g\n", what, o.name, k.x, k.y, k.z, eps, d);
        }
    }
}
} // namespace

TEST(LatticeSeries, KernelBoundHolds_Si)    { KernelBoundHolds(BasisSetData::SIPP_SR, SiCell(), "Si SIPP_SR"); }
TEST(LatticeSeries, KernelBoundHolds_MnO)   { KernelBoundHolds(BasisSetData::VALENCE_LOWQ_VA, MnOCell(), "MnO valence (d LMultiplets)"); }
TEST(LatticeSeries, KernelBoundHolds_Water) { KernelBoundHolds(BasisSetData::DZVP, WaterBox(), "water dzvp (contracted)"); }
TEST(LatticeSeries, ScreenedSeriesConverges_Si)  { ScreenedSeriesConverges(BasisSetData::SIPP_SR, SiCell(), "Si SIPP_SR"); }
TEST(LatticeSeries, ScreenedSeriesConverges_MnO) { ScreenedSeriesConverges(BasisSetData::VALENCE_LOWQ_VA, MnOCell(), "MnO valence (d LMultiplets)"); }

// THE SUMMED DROP (lane S 2026-12-26; DroppedSeries, the rigorous piece the setup sizes screenEps's overlap check with): at a loose screen the
// delivered dS and dT against the 1e-16 series are within the summed bound -- each element, and S's infinity norm -- at Gamma, where the
// dropped images add coherently, and at a general k; and the bound is not vacuous (delivered at least 1% of it at Gamma).
static void DroppedSeriesBoundHolds(BasisSetData data, const UnitCell& cell, Angular angular, const char* what)
{
    auto make=[&](double eps)
    {
        std::shared_ptr<BasisSet::Real_BS> b(Factory(data, &cell, Engine::MnD, Angular::Cartesian));
        auto* bind=dynamic_cast<ToleranceBinding*>(b.get());
        if (!bind) throw std::logic_error("no builder's door");
        GPWTolerances t; t.screenEps=eps; bind->BindTolerances(t);
        return angular==Angular::Spherical ? PG_Spherical::MakeSphericalLatticeView(b) : std::shared_ptr<const BasisSet::Real_BS>(b);
    };
    auto lattice=[](const BasisSet::Real_BS& b)
    { const LatticeSum1E* l=nullptr; for (auto i : b.Iterate<BasisSet::Real_OIBS>()) if ((l=dynamic_cast<const LatticeSum1E*>(i))) break; return l; };
    const auto exact=make(1e-16);
    for (const double eps : {1e-9, 1e-6})
    {
        const auto loose=make(eps);
        const LatticeSum1E *a=lattice(*loose), *b=lattice(*exact);
        ASSERT_TRUE(a && b) << what;
        const DroppedSeries B=b->DroppedSeriesBound(SeriesKernel::Overlap, cell, eps), BT=b->DroppedSeriesBound(SeriesKernel::Kinetic, cell, eps);
        EXPECT_EQ(B.norm, a->DroppedSeriesBound(SeriesKernel::Overlap, cell, eps).norm) << "the argument decides, not the bound screen";
        EXPECT_GE(B.norm, B.element);
        for (const rvec3_t& k : {rvec3_t(0,0,0), rvec3_t(0.25,0.0,0.125)})
        {
            const auto ph=PhaseOf(k);
            const chmat_t Sa=a->MakeOverlap(ph,cell), Sb=b->MakeOverlap(ph,cell), Ta=a->MakeKinetic(ph,cell), Tb=b->MakeKinetic(ph,cell);
            double s=0, row=0, t=0;
            for (size_t i=0;i<Sa.rows();i++)
            {
                double r=0;
                for (size_t j=0;j<Sa.rows();j++)
                {
                    const double d=std::abs(dcmplx(Sa(i,j))-dcmplx(Sb(i,j)));
                    r+=d; s=qchem::NanMax(s,d); t=qchem::NanMax(t, 0.5*std::abs(dcmplx(Ta(i,j))-dcmplx(Tb(i,j))));
                }
                row=qchem::NanMax(row,r);
            }
            const double roundoff=1e-13;   // the reference's own drop (1e-16 class) and the sums' roundoff, S and T of order 1..100
            EXPECT_LE(s,   B.element+roundoff) << what << " eps " << eps;
            EXPECT_LE(row, B.norm   +roundoff) << what << " eps " << eps;
            EXPECT_LE(t,   BT.element+roundoff) << what << " eps " << eps;
            if (k==rvec3_t(0,0,0)) EXPECT_GE(s, 0.01*B.element) << what << " eps " << eps << ": the bound is vacuous";
            std::printf("[DroppedSeries] %s eps %.0e k.x %.2f: dS %.3g / %.3g, norm %.3g / %.3g, dT %.3g / %.3g\n", what, eps, k.x, s, B.element,
                        row, B.norm, t, BT.element);
        }
    }
}
TEST(LatticeSeries, DroppedSeriesBoundHolds_Si)           { DroppedSeriesBoundHolds(BasisSetData::SIPP_SR, SiCell(), Angular::Cartesian, "Si SIPP_SR"); }
TEST(LatticeSeries, DroppedSeriesBoundHolds_MnO)          { DroppedSeriesBoundHolds(BasisSetData::VALENCE_LOWQ_VA, MnOCell(), Angular::Cartesian, "MnO valence"); }
TEST(LatticeSeries, DroppedSeriesBoundHolds_MnOSpherical) { DroppedSeriesBoundHolds(BasisSetData::VALENCE_LOWQ_VA, MnOCell(), Angular::Spherical, "MnO valence, spherical"); }

// The two pieces and where they meet: the matrix-element screen is the target over the EMPIRICAL calibration; the overlap limit is the target, or the
// share of orthoTol when that is smaller; the tightening returns a screen that was itself checked, and the start when it already passes.
TEST(GPWTolerances, TheMagnitudeScreensAreTheTargetOverTheirCalibrationAndTheOverlapCheckTightens)
{
    const GridAccuracy a(1e-5, GridCalibration{});
    EXPECT_DOUBLE_EQ(a.MatrixScreenEps(), 1e-5/a.cal.screenEta);
    EXPECT_GE(a.cal.screenEta, 3355.0) << "the cover holds the worst measured max|dH|/screen (dense-d beta-MnO2)";
    EXPECT_EQ(a.ScreenBeforeOverlapCheck(0.0), kScreenEpsNoTarget) << "no stated threshold: never looser than the old floor";
    EXPECT_EQ(a.ScreenBeforeOverlapCheck(1e-7), a.MatrixScreenEps());
    EXPECT_DOUBLE_EQ(a.OverlapDropLimit(1e-7), a.cal.screenOverlapShare*1e-7);
    EXPECT_EQ(a.OverlapDropLimit(1e-2), 1e-5) << "a loose orthoTol does not loosen past the matrix-element target";
    const auto norm=[](double e){ return 200.0*std::pow(e, 0.97); };
    EXPECT_EQ(TightenScreenForOverlap(1e-9, 1e-5, norm), 1e-9);
    const double e=TightenScreenForOverlap(1e-9, 5e-8, norm);
    EXPECT_LE(norm(e), 5e-8);
    EXPECT_GE(norm(e), 0.8*5e-8) << "tightened no further than the limit asks";
    EXPECT_THROW((void)TightenScreenForOverlap(1e-9, 5e-8, [](double){ return 1.0; }), std::runtime_error);
    EXPECT_THROW((void)TightenScreenForOverlap(1e-9, 0.0, norm), std::invalid_argument);
}

// THE PRIMITIVE-PAIR LEVEL GATES (lane S 2026-12-07; user ruling that day: "I would think there should be no code path leads to diffuse
// pairs being cached in the finest grid").  A CONTRACTED LMultiplet pair is a sum of primitive pairs; each is collocated and gathered on the
// level ITS OWN exponent asks for, never on its LMultiplet pair's (the LMultiplet pair's level is set by its most compact primitives).  LiCoO2
// DZVP-MOLOPT-SR walked all 291k cubes on the 60^3 rung before this (OpenWork §4, the collocation row).  On the dzvp water box the O and H
// contractions carry sharp primitives (every LMultiplet pair routes to the fine level) and diffuse ones (their primitive pairs belong on the
// coarse level), so the census (QCHEM_DIAGNOSTICS collocate_census, the kernel's own tally) must show: no cube finer than its own level, the
// coarse level populated, and fewer box points than the LMultiplet-pair routing walked.  At Gamma and on a FOLDED two-block collocation.
import qchem.Reporting;
import qchem.Diagnostics;
namespace
{
//! The census ladder: a fine level at 120 Ha and a coarse one at 30 Ha.  The routing bound is ecut >= 2 p ln(1/1e-7) = 32.2 p, so the
//! primitive pairs with p < 0.93 (the dzvp diffuse H and O pairs) belong on the coarse level, while every contraction pair carries a sharp
//! primitive and routed to the fine one (Two()'s 7.5 Ha coarse level takes only p < 0.23, which this basis does not have).
Ladder CensusLadder() { return {{ivec3_t(48,48,48), ivec3_t(24,24,24)}, {120.0, 30.0}}; }
//! relFieldSharp = 0: the HartreeOnly routing of a Becke-XC run (LiCoO2's), with no field floor.  Under the default (V_xc on the raster) the
//! floor seats every pair at the reference level or finer whatever its exponent, so there is no coarse level for a diffuse pair to reach.
constexpr double kHartreeOnly=0.0;
struct CensusRead { long finer=-1, walkedCubes=0, contractionCubes=0, coarseCubes=0; double walkedPts=0, contractionPts=0; };
CensusRead ReadCensus(const report::json& r)
{
    CensusRead c;
    if (!r.contains("collocateCensus")) return c;
    const report::json& s=r.at("collocateCensus");
    c.finer      =s.at("finerThanOwn").get<long>();
    c.walkedCubes=s.at("walked").at("cubes").get<long>();
    c.walkedPts  =s.at("walked").at("boxPoints").get<double>();
    c.contractionCubes =s.at("contractionRouted").at("cubes").get<long>();
    c.contractionPts   =s.at("contractionRouted").at("boxPoints").get<double>();
    c.coarseCubes=s.at("walked").at("cubesByLevel").at(1).get<long>();   // Two(): level 1 is the coarse one
    return c;
}
void ExpectOwnLevels(const CensusRead& c, const char* what)
{
    std::printf("  [primitive levels] %-22s cubes %ld (coarse %ld), finer than own %ld; box points %.3e walked vs %.3e LMultiplet-pair-routed\n",
                what, c.walkedCubes, c.coarseCubes, c.finer, c.walkedPts, c.contractionPts);
    ASSERT_GE(c.finer, 0) << what << ": the census did not report (collocate_census)";
    EXPECT_EQ(c.finer, 0) << what << ": a primitive pair was collocated on a finer level than its own exponent needs";
    EXPECT_EQ(c.walkedCubes, c.contractionCubes) << what << ": the same cubes, only their levels move";
    EXPECT_GT(c.coarseCubes, 0) << what << ": the diffuse primitive pairs must reach the coarse level (else this gate tests nothing)";
    EXPECT_LT(c.walkedPts, c.contractionPts) << what << ": per-primitive routing must walk fewer box points than the LMultiplet-pair routing";
}
} // namespace
TEST(M_PrimitiveLevels, ContractedPairsCollocateOnTheirOwnLevel_Gamma)
{
    const UnitCell cell=WaterBox();
    const Periodic p=Make(BasisSetData::DZVP, cell, false);
    ASSERT_TRUE(p.lc);
    const Ladder L=CensusLadder();
    const mat_t<dcmplx> dD=RandomMatrix(p.n, 0x5DEECE66DULL, true);
    chmat_t D(p.n); for (size_t i=0;i<p.n;i++) for (size_t j=i;j<p.n;j++) D(i,j)=dcmplx(dD(i,j).real(),0.0);
    Diagnostics::Scoped on("collocate_census");
    report::Run run("M_PrimitiveLevels Gamma");
    (void)p.lc->CollocateDensity(D, PhaseOf(rvec3_t(0,0,0)), cell, L.N, L.ecut, GeometryOnlyScreener(CollocationEps()), kHartreeOnly);
    ExpectOwnLevels(ReadCensus(report::CurrentRunReport()), "water dzvp, Gamma");
}
TEST(M_PrimitiveLevels, ContractedPairsCollocateOnTheirOwnLevel_FoldedK)
{
    const UnitCell cell=WaterBox();
    const Periodic p=Make(BasisSetData::DZVP, cell, false);
    ASSERT_TRUE(p.lc);
    const Ladder L=CensusLadder();
    const mat_t<dcmplx> d1=RandomMatrix(p.n, 0x2545F4914F6CDD1DULL, true), d2=RandomMatrix(p.n, 0x9E3779B97F4A7C15ULL, true);
    chmat_t D1(p.n), D2(p.n);
    for (size_t i=0;i<p.n;i++) for (size_t j=i;j<p.n;j++) { D1(i,j)=d1(i,j); D2(i,j)=d2(i,j); }
    const LatticeSum1E::cellphase_t ph1=PhaseOf(rvec3_t(0.25,0.0,0.125)), ph2=PhaseOf(rvec3_t(-0.25,0.0,-0.125));
    Diagnostics::Scoped on("collocate_census");
    report::Run run("M_PrimitiveLevels folded k");
    (void)p.lc->CollocateDensityFolded({{&D1,&ph1},{&D2,&ph2}}, cell, L.N, L.ecut, GeometryOnlyScreener(CollocationEps()), kHartreeOnly);
    ExpectOwnLevels(ReadCensus(report::CurrentRunReport()), "water dzvp, folded k");
}
//! The collocation and the gather route each primitive pair IDENTICALLY, so they stay EXACT adjoints on a contracted basis with
//! primitive pairs on both levels: sum_L w_L <rho_L, V_L> = Re Tr(D h[V]), at Gamma and at a non-TRIM k (complex D and h).
TEST(M_PrimitiveLevels, ContractedCollocateAndGatherAreExactAdjoints)
{
    const UnitCell cell=WaterBox();
    const Periodic p=Make(BasisSetData::DZVP, cell, false);
    ASSERT_TRUE(p.lc);
    const Ladder L=CensusLadder();   // primitive pairs on BOTH levels (the census tests show 332 of 1108 on the coarse one)
    const GeometryOnlyScreener screen(CollocationEps());
    for (const rvec3_t& k : {rvec3_t(0,0,0), rvec3_t(0.25,0.0,0.125)})
    {
        const bool gamma=(k.x==0.0 && k.y==0.0 && k.z==0.0);
        const mat_t<dcmplx> dD=RandomMatrix(p.n, 0xD1B54A32D192ED03ULL, true);
        chmat_t D(p.n);
        for (size_t i=0;i<p.n;i++) for (size_t j=i;j<p.n;j++) D(i,j)= gamma ? dcmplx(dD(i,j).real(),0.0) : dD(i,j);
        const std::vector<rvec_t> rho=p.lc->CollocateDensity(D, PhaseOf(k), cell, L.N, L.ecut, screen, kHartreeOnly);
        std::vector<rvec_t> V(rho.size());
        unsigned long long r=0x853C49E6748FEA9BULL;
        for (size_t l=0;l<V.size();l++)
        {
            V[l]=rvec_t(rho[l].size());
            for (size_t g=0;g<V[l].size();g++) { r^=r<<13; r^=r>>7; r^=r<<17; V[l][g]=double(r%2000)/1000.0-1.0; }
        }
        const chmat_t h=p.lc->IntegratePotential(V, PhaseOf(k), cell, L.N, L.ecut, screen, 0.0, nullptr, 0.0, kHartreeOnly);
        double lhs=0.0, scale=0.0;
        for (size_t l=0;l<V.size();l++)
        {
            const double w=cell.GetCellVolume()/double(V[l].size());
            for (size_t g=0;g<V[l].size();g++) { lhs+=w*rho[l][g]*V[l][g]; scale+=w*std::abs(rho[l][g]*V[l][g]); }
        }
        dcmplx rhs(0.0);
        for (size_t i=0;i<p.n;i++) for (size_t j=0;j<p.n;j++) rhs+=dcmplx(D(i,j))*dcmplx(h(j,i));
        std::printf("  [primitive levels adjoint] k=(%g,%g,%g)  <rho,V> %.15e  Re Tr(D h) %.15e  |diff| %.2e (scale %.2e), Im %.2e\n",
                    k.x,k.y,k.z, lhs, rhs.real(), std::abs(lhs-rhs.real()), scale, std::abs(rhs.imag()));
        ASSERT_GT(scale, 1e-6) << "the pairing must be non-trivial";
        EXPECT_LT(std::abs(lhs-rhs.real()), 1e-13*scale) << "collocate and gather are not exact adjoints at k=("<<k.x<<","<<k.y<<","<<k.z<<")";
        EXPECT_LT(std::abs(rhs.imag()), 1e-13*scale) << "Tr(D h) must be real (both Hermitian)";
    }
}
//! The STATIC-FIELD gather (the local PP's long tail, \c StaticFieldRoute) routes every primitive pair by the harmonic rule too.  Before the
//! 2026-12-07 face change it took an explicit level per FUNCTION pair, i.e. the contraction pair's, so a contracted basis put its diffuse
//! primitive pairs on the field's finest level (LiCoO2: the 1470 s local-PP LONG setup).  beta = 1 and eps = 1e-6: a primitive pair with
//! p < 0.9 needs ecut <= 2 ln(1e6) p/(p+1) < 13 Ha, so it belongs on the 30 Ha level whatever its contraction carries.
TEST(M_PrimitiveLevels, StaticFieldGatherRoutesEachPrimitivePair)
{
    const UnitCell cell=WaterBox();
    const Periodic p=Make(BasisSetData::DZVP, cell, false);
    ASSERT_TRUE(p.lc);
    const Ladder L=CensusLadder();
    const GeometryOnlyScreener screen(CollocationEps());
    const StaticFieldRoute field{1.0, std::log(1e6)};
    std::vector<rvec_t> V(L.N.size());
    unsigned long long r=0x2545F4914F6CDD1DULL;
    for (size_t l=0;l<V.size();l++)
    {
        V[l]=rvec_t(size_t(L.N[l].x)*L.N[l].y*L.N[l].z);
        for (size_t g=0;g<V[l].size();g++) { r^=r<<13; r^=r>>7; r^=r<<17; V[l][g]=double(r%2000)/1000.0-1.0; }
    }
    const mat_t<dcmplx> dD=RandomMatrix(p.n, 0x5DEECE66DULL, true);
    chmat_t D(p.n); for (size_t i=0;i<p.n;i++) for (size_t j=i;j<p.n;j++) D(i,j)=dcmplx(dD(i,j).real(),0.0);
    Diagnostics::Scoped on("collocate_census");
    report::Run run("M_PrimitiveLevels static field");
    (void)p.lc->IntegratePotential(V, PhaseOf(rvec3_t(0,0,0)), cell, L.N, L.ecut, screen, 0.0, nullptr, 0.0, kHartreeOnly, &field);
    (void)p.lc->IntegratePotentialPullback(V, D, PhaseOf(rvec3_t(0,0,0)), cell, L.N, L.ecut, screen, kHartreeOnly, &cell, &field);
    const report::json& rep=report::CurrentRunReport();
    for (const char* key : {"staticGatherCensus", "pullbackCensus"})
    {
        ASSERT_TRUE(rep.contains(key)) << key << ": the census did not report";
        const long finer=rep.at(key).at("finerThanOwn").get<long>(), coarse=rep.at(key).at("cubesByLevel").at(1).get<long>();
        std::printf("  [primitive levels] static field %-18s coarse cubes %ld, finer than own %ld\n", key, coarse, finer);
        EXPECT_EQ(finer, 0) << key << ": a primitive pair was gathered on a finer level than the static rule asks";
        EXPECT_GT(coarse, 0) << key << ": the diffuse primitive pairs must reach the coarse level (else this gate tests nothing)";
    }
}
//! THE REFERENCE WALK routes per primitive pair too (the user's "no code path"): forced onto the walk (a test's CollocationRoute), the
//! collocation and a JET gather (the pullback, which takes the walk in production when a g LMultiplet puts lp past kMaxPoly) walk no box finer
//! than its own level, and agree with the separable kernel -- which routes the same way -- to roundoff.
TEST(M_PrimitiveLevels, TheReferenceWalkRoutesEachPrimitivePair)
{
    const UnitCell cell=WaterBox();
    ::qchem::BasisSet::Gaussian::CollocationRoute walk; walk.contractCube=false;
    const Periodic w=Make(BasisSetData::DZVP, cell, false, walk), c=Make(BasisSetData::DZVP, cell, false);
    ASSERT_TRUE(w.lc && c.lc);
    const Ladder L=CensusLadder();
    const GeometryOnlyScreener screen(CollocationEps());
    const rvec3_t k(0.25,0.0,0.125);
    const mat_t<dcmplx> dD=RandomMatrix(w.n, 0xD1B54A32D192ED03ULL, true);
    chmat_t D(w.n); for (size_t i=0;i<w.n;i++) for (size_t j=i;j<w.n;j++) D(i,j)=dD(i,j);
    std::vector<rvec_t> rhoW, rhoC; rvec3vec_t GW, GC;
    {
        Diagnostics::Scoped on("collocate_census");
        report::Run run("M_PrimitiveLevels reference walk");
        rhoW=w.lc->CollocateDensity(D, PhaseOf(k), cell, L.N, L.ecut, screen, kHartreeOnly);
        const CensusRead cr=ReadCensus(report::CurrentRunReport());
        std::printf("  [primitive levels] reference walk collocation: walked boxes %ld (coarse %ld), finer than own %ld\n",
                    cr.walkedCubes, cr.coarseCubes, cr.finer);
        EXPECT_EQ(cr.finer, 0) << "the walk collocated a primitive pair finer than its own level";
        EXPECT_GT(cr.coarseCubes, 0) << "the walk's diffuse primitive pairs must reach the coarse level";
        GW=w.lc->IntegratePotentialPullback(rhoW, D, PhaseOf(k), cell, L.N, L.ecut, screen, kHartreeOnly, &cell);
        const report::json& pb=report::CurrentRunReport().at("pullbackCensus");
        std::printf("  [primitive levels] reference walk pullback (jets): coarse boxes %ld, finer than own %ld\n",
                    pb.at("cubesByLevel").at(1).get<long>(), pb.at("finerThanOwn").get<long>());
        EXPECT_EQ(pb.at("finerThanOwn").get<long>(), 0) << "the jet walk gathered a primitive pair finer than its own level";
        EXPECT_GT(pb.at("cubesByLevel").at(1).get<long>(), 0);
    }
    rhoC=c.lc->CollocateDensity(D, PhaseOf(k), cell, L.N, L.ecut, screen, kHartreeOnly);
    GC=c.lc->IntegratePotentialPullback(rhoW, D, PhaseOf(k), cell, L.N, L.ecut, screen, kHartreeOnly, &cell);
    double dr=0, sr=0;
    for (size_t l=0;l<rhoW.size();l++) for (size_t g=0;g<rhoW[l].size();g++) { dr=qchem::NanMax(dr,std::abs(rhoW[l][g]-rhoC[l][g])); sr=qchem::NanMax(sr,std::abs(rhoC[l][g])); }
    double dg=0, sg=0;
    auto len=[](const rvec3_t& v){ return std::sqrt(v.x*v.x+v.y*v.y+v.z*v.z); };
    for (size_t a=0;a<GC.size();a++) { dg=std::max(dg, len(GW[a]-GC[a])); sg=std::max(sg, len(GC[a])); }
    std::printf("  [primitive levels] walk vs kernel: max|drho| %.2e (max|rho| %.2e), max|dG| %.2e (max|G| %.2e)\n", dr, sr, dg, sg);
    ASSERT_GT(sr, 1e-6); ASSERT_GT(sg, 1e-8);
    EXPECT_LT(dr, 1e-9*sr) << "the routed walk and the kernel collocate different densities";
    EXPECT_LT(dg, 1e-9*sg) << "the routed jet walk and the kernel's jets pull back different gradients";
}
//! THE LOCAL GAUSSIAN BUILDS ONE HERMITE3 PER (ExponentSet pair, image, Gaussian, primitive triple) (user 2026-12-07: "as much sharing of exponents
//! as possible, across polarization/l 'shells'").  MOLOPT water: O's five contractions (s s p p d) are ONE set, each H's three (s s p) one more, so 11
//! contractions have 66 pairs but 6 pairs of sets.  The census (collocate_census) counts what the engine built.
TEST(LatticeSeries, TheLocalGaussianBuildsOneHermite3PerExponentSetTriple)
{
    using Evaluators::PG_Cart_MnD::NR_Evaluator;
    const UnitCell cell=WaterBox();
    std::shared_ptr<const BasisSet::Real_BS> bs(FactoryFromFile("dzvp_molopt_gth.bsd", &cell, Engine::MnD, Angular::Cartesian));
    const NR_Evaluator* ev=nullptr; const LatticeSum1E* sums=nullptr;
    for (auto ibs : const_cast<BasisSet::Real_BS&>(*bs).Iterate<BasisSet::Real_OIBS>())
    {   ev=dynamic_cast<const NR_Evaluator*>(ibs); sums=dynamic_cast<const LatticeSum1E*>(ibs); break; }
    ASSERT_TRUE(ev && sums);
    auto opForZ=[](int)
    {
        LatticeSum1E::GaussianFunction g; g.alpha=0.9;
        g.terms.push_back({{0,0,0},-1.3});
        g.terms.push_back({{2,0,0},0.4}); g.terms.push_back({{0,2,0},0.4}); g.terms.push_back({{0,0,2},0.4});
        return g;
    };
    const FunctionList f=ev->Functions();
    ASSERT_EQ(f.Sets().NumSets(), 3u) << "O's s s p p d and each H's s s p share one exponent list: one set per atom";
    ASSERT_EQ(f.LMultiplets().size(), 11u);
    Diagnostics::Scoped on("collocate_census");
    report::Run run("LatticeSeries local Gaussian census");
    // The finite form has one image and, in this small molecule, every Gaussian in reach of every pair.
    (void)sums->MakeLocalGaussian(&cell, opForZ);
    report::json c=report::CurrentRunReport().at("localGaussianCensus");
    EXPECT_EQ(c.at("blocks").get<long>(), 66);
    EXPECT_EQ(c.at("runs").get<long>(), 6) << "the contractions of a pair of sets are computed together";
    EXPECT_EQ(c.at("visits").get<long>(), 18);
    EXPECT_EQ(c.at("hermite3Builds").get<long>(), c.at("primitiveTriples").get<long>());
    // In the crystal as well.
    (void)sums->MakeLocalGaussian(PhaseOf(rvec3_t(0,0,0)), cell, &cell, opForZ);
    c=report::CurrentRunReport().at("localGaussianCensus");
    EXPECT_LT(5*c.at("runs").get<long>(), c.at("blocks").get<long>());
    EXPECT_EQ(c.at("hermite3Builds").get<long>(), c.at("primitiveTriples").get<long>());
}

//! THE MOLOPT ROUTING GATE at FIXED D (lane S 2026-12-07; controller: the short-tier twin of the long SCF gate
//! GPW_H2OBox.Γ_Becke_PrimitivePairsTakeTheirOwnLevel_Long, "the claim doesn't need an SCF").  DZVP-MOLOPT is a GENERAL contraction: every
//! contraction of an atom carries the atom's sharpest exponent, so routing by contraction pair put EVERY diffuse primitive pair on the finest
//! level (the defect 0becd2eaf fixed; LiCoO2 1.29e12 box points per collocation against 7.1e10).  The H2O box of that gate (12 bohr, the
//! probe's geometry re-expressed, decks/probes/H2O_dzvp_molopt.json) on the ladder the gate's run builds (densityEcut 25 Ha, levels / 4).
//! The census is a property of the geometry and the routing (GeometryOnlyScreener), so any Hermitian D serves; the adjoint identity is
//! linear in D and V, so a random pair tests it everywhere.  One collocation and one gather: no SCF.
TEST(M_PrimitiveLevels, MoloptWaterPairsCollocateOnTheirOwnLevelAndGatherIsTheAdjoint)
{
    const double L=12.0, s=15.0/L;
    UnitCell cell(Matrix3D<double>(L,0.0,0.0, 0.0,L,0.0, 0.0,0.0,L));
    cell.AddAtom(8, {0.5, 0.5,                 0.5+(0.4508-0.5)*s});
    cell.AddAtom(1, {0.5, 0.5+(0.5954-0.5)*s,  0.5+(0.5246-0.5)*s});
    cell.AddAtom(1, {0.5, 0.5+(0.4046-0.5)*s,  0.5+(0.5246-0.5)*s});
    std::shared_ptr<const BasisSet::Real_BS> bs(FactoryFromFile("dzvp_molopt_gth.bsd", &cell, Engine::MnD, Angular::Cartesian));
    const LatticeCollocation* lc=nullptr; size_t n=0;
    for (auto ibs : const_cast<BasisSet::Real_BS&>(*bs).Iterate<BasisSet::Real_OIBS>()) { lc=dynamic_cast<const LatticeCollocation*>(ibs); n=ibs->GetNumFunctions(); break; }
    ASSERT_NE(lc, nullptr);
    const Ladder lad{{ivec3_t(48,48,48), ivec3_t(24,24,24), ivec3_t(12,12,12)}, {25.0, 6.25, 1.5625}};
    // eps 1e-6, not CollocationEps() (1e-10): the routing (each primitive pair's level) does not depend on the screen, and the
    // cube reach of the diffuse MOLOPT pairs at 1e-10 (~23 bohr) wraps a 12 bohr box ~4x per axis: the test took 26 s at 1e-10, 7 s here.
    const GeometryOnlyScreener screen(1e-6);
    const mat_t<dcmplx> dD=RandomMatrix(n, 0x6A09E667F3BCC909ULL, true);
    chmat_t D(n); for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)=dcmplx(dD(i,j).real(),0.0);
    const auto ph=PhaseOf(rvec3_t(0,0,0));
    Diagnostics::Scoped on("collocate_census");
    report::Run run("M_PrimitiveLevels MOLOPT water");
    const std::vector<rvec_t> rho=lc->CollocateDensity(D, ph, cell, lad.N, lad.ecut, screen, kHartreeOnly);
    // The census.
    const report::json& r=report::CurrentRunReport();
    ASSERT_TRUE(r.contains("collocateCensus")) << "the census did not report (collocate_census)";
    const report::json& c=r.at("collocateCensus");
    const long finer=c.at("finerThanOwn").get<long>();
    const double walked=c.at("walked").at("boxPoints").get<double>(), routed=c.at("contractionRouted").at("boxPoints").get<double>();
    long coarse=0; const auto& byLevel=c.at("walked").at("cubesByLevel");
    for (size_t l=1;l<byLevel.size();l++) coarse+=byLevel.at(l).get<long>();
    std::printf("  [primitive levels] water dzvp-molopt 12 bohr: cubes %ld (coarser than L0 %ld), finer than own %ld; box points %.3e walked vs %.3e contraction-routed\n",
                c.at("walked").at("cubes").get<long>(), coarse, finer, walked, routed);
    EXPECT_EQ(finer, 0) << "a primitive pair was collocated on a finer level than its own exponent needs";
    EXPECT_GT(coarse, 0) << "the diffuse primitive pairs must reach a coarse level (else this gate tests nothing)";
    EXPECT_LT(walked, 0.9*routed) << "the diffuse primitive pairs did not reach coarser levels";
    // THE SET-PAIR WALK (ExponentSet note step S3, lane S 2026-12-08): one cube per (ExponentSet pair, image, primitive pair), every
    // contraction and l of the two sets riding it -- CP2K's task.  DZVP-MOLOPT puts all of an atom's contractions on ONE set, so the cubes
    // walked are exactly the census's distinct set-pair cubes (its key: the two centres and the two exponents); under a geometry-only
    // screen every member presents one tolerance, so the boxes are the same ones too.  Before S3 it walked one cube per CONTRACTION pair.
    const long cubes=c.at("walked").at("cubes").get<long>(), setCubes=c.at("setPairCubes").at("cubes").get<long>();
    std::printf("  [set pairs] cubes walked %ld, distinct set-pair cubes %ld\n", cubes, setCubes);
    EXPECT_EQ(cubes, setCubes) << "the collocation did not walk one cube per set-pair primitive pair";
    // The gather routes each primitive pair identically: sum_L w_L <rho_L, V_L> = Tr(D h[V]) to roundoff.
    std::vector<rvec_t> V(rho.size());
    unsigned long long x=0xBB67AE8584CAA73BULL;
    for (size_t l=0;l<V.size();l++)
    {
        V[l]=rvec_t(rho[l].size());
        for (size_t g=0;g<V[l].size();g++) { x^=x<<13; x^=x>>7; x^=x<<17; V[l][g]=double(x%2000)/1000.0-1.0; }
    }
    const chmat_t h=lc->IntegratePotential(V, ph, cell, lad.N, lad.ecut, screen, 0.0, nullptr, 0.0, kHartreeOnly);
    ASSERT_TRUE(report::CurrentRunReport().contains("gatherCensus")) << "the gather census did not report";
    EXPECT_EQ(report::CurrentRunReport().at("gatherCensus").at("cubes").get<long>(), cubes) << "the gather must walk the collocation's cubes";
    double lhs=0.0, scale=0.0;
    for (size_t l=0;l<V.size();l++)
    {
        const double w=cell.GetCellVolume()/double(V[l].size());
        for (size_t g=0;g<V[l].size();g++) { lhs+=w*rho[l][g]*V[l][g]; scale+=w*std::abs(rho[l][g]*V[l][g]); }
    }
    dcmplx rhs(0.0);
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) rhs+=dcmplx(D(i,j))*dcmplx(h(j,i));
    std::printf("  [primitive levels adjoint] water dzvp-molopt  <rho,V> %.15e  Tr(D h) %.15e  |diff| %.2e (scale %.2e)\n", lhs, rhs.real(), std::abs(lhs-rhs.real()), scale);
    ASSERT_GT(scale, 1e-6) << "the pairing must be non-trivial";
    // Roundoff: two sums of ~1e9 box-point products in different orders, each term bounded by scale; 1e-12 relative is ~1e4 ulps of room.
    EXPECT_LT(std::abs(lhs-rhs.real()), 1e-12*scale) << "collocate and gather are not exact adjoints on the MOLOPT box";
}

// CP2K's TASK LIST (GPWTolerances::CP2KTaskList; policy.prefactorTaskList off, which cp2kCompat implies; lane S 2026-12-08): the same MOLOPT
// water box collocated and gathered on CP2K's list (kind / set / primitive radii at EPS_PGF_ORB, geometry-only cubes at EPS_RHO).  The two
// directions stay EXACT adjoints, no cube sits finer than its own level, and the density is the qchem list's to the truncation.  CP2K's
// primitive-pair screen is the coarser one: it drops a pair once each primitive is below EPS_PGF_ORB = 1e-5 of its coefficient at the
// other's centre (r_a + r_b < d), so a dropped product is ~1e-10 at its peak, and with an O(1) random D over ~1e4 pairs the grid charge
// moves ~1e-6 of itself (measured 2.3e-6): the gate is 1e-5 relative, one decade above it.  (qchem's list drops at 1e-10 of the product.)
TEST(M_PrimitiveLevels, CP2KTaskListCollocatesAndGathersAsExactAdjoints)
{
    const double L=12.0, s=15.0/L;
    UnitCell cell(Matrix3D<double>(L,0.0,0.0, 0.0,L,0.0, 0.0,0.0,L));
    cell.AddAtom(8, {0.5, 0.5,                 0.5+(0.4508-0.5)*s});
    cell.AddAtom(1, {0.5, 0.5+(0.5954-0.5)*s,  0.5+(0.5246-0.5)*s});
    cell.AddAtom(1, {0.5, 0.5+(0.4046-0.5)*s,  0.5+(0.5246-0.5)*s});
    auto collocated=[&](bool cp2k, long& cubes, double& adjointDiff, double& adjointScale)
    {
        std::shared_ptr<const BasisSet::Real_BS> bs(FactoryFromFile("dzvp_molopt_gth.bsd", &cell, Engine::MnD, Angular::Cartesian));
        auto* bind=dynamic_cast<ToleranceBinding*>(const_cast<BasisSet::Real_BS*>(bs.get()));
        EXPECT_NE(bind, nullptr);
        GPWTolerances t; t.cp2kTaskList.on=cp2k;
        bind->BindTolerances(t);
        const LatticeCollocation* lc=nullptr; size_t n=0;
        for (auto ibs : const_cast<BasisSet::Real_BS&>(*bs).Iterate<BasisSet::Real_OIBS>()) { lc=dynamic_cast<const LatticeCollocation*>(ibs); n=ibs->GetNumFunctions(); break; }
        EXPECT_NE(lc, nullptr);
        const Ladder lad{{ivec3_t(48,48,48), ivec3_t(24,24,24), ivec3_t(12,12,12)}, {25.0, 6.25, 1.5625}};
        const GeometryOnlyScreener screen(1e-10);
        const mat_t<dcmplx> dD=RandomMatrix(n, 0x6A09E667F3BCC909ULL, true);
        chmat_t D(n); for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)=dcmplx(dD(i,j).real(),0.0);
        const auto ph=PhaseOf(rvec3_t(0,0,0));
        Diagnostics::Scoped on("collocate_census");
        report::Run run(cp2k ? "CP2K task list" : "qchem task list");
        const std::vector<rvec_t> rho=lc->CollocateDensity(D, ph, cell, lad.N, lad.ecut, screen, kHartreeOnly);
        const report::json& c=report::CurrentRunReport().at("collocateCensus");
        cubes=c.at("walked").at("cubes").get<long>();
        EXPECT_EQ(c.at("finerThanOwn").get<long>(), 0) << (cp2k ? "CP2K" : "qchem") << " list: a cube sits finer than its own level";
        std::vector<rvec_t> V(rho.size());
        unsigned long long x=0xBB67AE8584CAA73BULL;
        for (size_t l=0;l<V.size();l++)
        {
            V[l]=rvec_t(rho[l].size());
            for (size_t g=0;g<V[l].size();g++) { x^=x<<13; x^=x>>7; x^=x<<17; V[l][g]=double(x%2000)/1000.0-1.0; }
        }
        const chmat_t h=lc->IntegratePotential(V, ph, cell, lad.N, lad.ecut, screen, 0.0, nullptr, 0.0, kHartreeOnly);
        double lhs=0.0, charge=0.0; adjointScale=0.0;
        for (size_t l=0;l<V.size();l++)
        {
            const double w=cell.GetCellVolume()/double(V[l].size());
            for (size_t g=0;g<V[l].size();g++) { lhs+=w*rho[l][g]*V[l][g]; adjointScale+=w*std::abs(rho[l][g]*V[l][g]); charge+=w*rho[l][g]; }
        }
        dcmplx rhs(0.0);
        for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) rhs+=dcmplx(D(i,j))*dcmplx(h(j,i));
        adjointDiff=std::abs(lhs-rhs.real());
        return charge;
    };
    long cubesQ=0, cubesC=0; double dQ=0, sQ=0, dC=0, sC=0;
    const double qQ=collocated(false, cubesQ, dQ, sQ), qC=collocated(true, cubesC, dC, sC);
    std::printf("  [CP2K task list] cubes %ld (qchem list %ld); charge %.12f vs %.12f; adjoint |diff| %.2e (scale %.2e)\n",
                cubesC, cubesQ, qC, qQ, dC, sC);
    EXPECT_GT(cubesC, 0);
    EXPECT_LT(dC, 1e-12*sC) << "CP2K's list: collocate and gather are not exact adjoints";
    EXPECT_NEAR(qC, qQ, 1e-5*std::abs(qQ)) << "the two task lists drop only terms below their tolerances: the grid charge must agree";
    EXPECT_LT(cubesC, cubesQ) << "CP2K's EPS_PGF_ORB pair screen must keep fewer cubes than qchem's 1e-10 product screen here";
}

// ---- THE EXPONENTSET POINT TABLES (lane S 2026-12-09, L1 of the 3C census) -----------------------------------------------------------
// The Φ / ∇Φ image tables (BlochPointValues / BlochPointGradients, which the δ fit's tables are) are built per (point, image, ExponentSet):
// the exponentials once per set, the gradient Enzyme's forward mode over the set's value kernel.  The gate is the PER-FUNCTION route they
// replaced, written out here: per image, each function's screened value (IrrepBasisSet::operator()) and its Enzyme gradient
// (IrrepBasisSet::Gradient) zeroed past the function's reach, Bloch-summed over a generous image list.  Values: the same products in the
// same order per term, the image order aside, so 1e-14 of the largest entry.  Gradients: the same derivative through another Enzyme pass
// (forward over the set kernel vs reverse per function) and another image order: 1e-14 too (a sum of a few hundred terms at ~1e-16 each).
// On a MOLOPT water box (sets of s, p and d members together) and the Si SIPP cell, at a non-TRIM k.
namespace {
void SetPointTablesAreThePerFunctionOnes(const char* what, const UnitCell& cell, std::shared_ptr<const BasisSet::Real_BS> bs)
{
    using Evaluators::PG_Cart_MnD::NR_Evaluator;
    const LatticeCollocation* lc=nullptr; const NR_Evaluator* ev=nullptr; const BasisSet::Real_OIBS* ibs=nullptr;
    for (auto b : const_cast<BasisSet::Real_BS&>(*bs).Iterate<BasisSet::Real_OIBS>())
    {   lc=dynamic_cast<const LatticeCollocation*>(b); ev=dynamic_cast<const NR_Evaluator*>(b); ibs=b; break; }   // a test may cheat
    ASSERT_TRUE(lc && ev && ibs) << what;
    const size_t n=ibs->GetNumFunctions();
    const rvec3_t k(0.25,0.0,0.125);
    const auto phase=PhaseOf(k);
    rvec3vec_t pts(60);
    unsigned long long s=0x2545F4914F6CDD1DULL;
    for (auto& r : pts)
    {
        double f[3];
        for (double& x : f) { s^=s<<13; s^=s>>7; s^=s<<17; x=double(s%100000)/100000.0; }
        r=cell.ToCartesian(rvec3_t(f[0],f[1],f[2]));
    }
    mat_t<dcmplx> Phi; std::array<mat_t<dcmplx>,3> G;
    lc->BlochPointValues(pts, phase, cell, Phi);
    lc->BlochPointGradients(pts, phase, cell, G);
    // The tables' own image enumeration (PG_Cart::Orbital_IBS::MakePointImages: offsets within Rcut, an image skipped when the cell's
    // bounding sphere about it cannot reach the point), so the gate compares kernels, not image lists.
    double amin=1e300;
    for (size_t i=0;i<n;i++) for (double e : ev->radials[i]->GetExponents()) amin=std::min(amin,e);
    const double maxReach=std::sqrt(-std::log(1e-10)/amin);
    const rvec3_t ctr=cell.ToCartesian(rvec3_t(0.5,0.5,0.5));
    double cellRad=0.0;
    for (int cx=0;cx<=1;cx++) for (int cy=0;cy<=1;cy++) for (int cz=0;cz<=1;cz++)
        cellRad=std::max(cellRad, norm(cell.ToCartesian(rvec3_t(double(cx),double(cy),double(cz)))-ctr));
    const double R=std::max(2.0*maxReach+2.0*cell.GetMaximumCellEdge(), maxReach+2.0*cellRad), rr=cellRad+maxReach;
    const rvec_t& reach=ev->Reaches();
    double dv=0, sv=0, dg=0, sg=0;
    for (size_t q=0;q<pts.size();q++)
    {
        cvec_t v(n, dcmplx(0.0)); std::array<cvec_t,3> g{cvec_t(n,dcmplx(0.0)), cvec_t(n,dcmplx(0.0)), cvec_t(n,dcmplx(0.0))};
        for (const auto& m : LatticePointsInSphere(cell, R))
        {
            const rvec3_t Rk=cell.ToCartesian(rvec3_t(double(m.x),double(m.y),double(m.z)));
            const rvec3_t d=pts[q]-Rk-ctr;
            if (d*d > rr*rr) continue;
            const rvec3_t r=pts[q]-Rk;
            const dcmplx ph=phase(m);
            const rvec_t vi=(*ibs)(r);
            const rvec3vec_t gi=ibs->Gradient(r);
            for (size_t i=0;i<n;i++)
            {
                v[i]+=ph*vi[i];
                const rvec3_t dr=r-ev->radials[i]->GetCenter();
                if (dr*dr > reach[i]*reach[i]) continue;   // the tables' per-function screen
                g[0][i]+=ph*gi[i].x; g[1][i]+=ph*gi[i].y; g[2][i]+=ph*gi[i].z;
            }
        }
        for (size_t i=0;i<n;i++)
        {
            dv=qchem::NanMax(dv,std::abs(Phi(q,i)-v[i])); sv=qchem::NanMax(sv,std::abs(v[i]));
            for (size_t a=0;a<3;a++) { dg=qchem::NanMax(dg,std::abs(G[a](q,i)-g[a][i])); sg=qchem::NanMax(sg,std::abs(g[a][i])); }
        }
    }
    std::printf("  [set point tables] %-24s %zu pts x %zu fns: Φ max|d| %.2e of %.2e, ∇Φ max|d| %.2e of %.2e\n", what, pts.size(), n, dv, sv, dg, sg);
    ASSERT_GT(sv, 0.0); ASSERT_GT(sg, 0.0);
    EXPECT_LE(dv, 1e-14*sv) << what << ": the set-kernel Φ is not the per-function one to roundoff";
    EXPECT_LE(dg, 1e-14*sg) << what << ": the set-kernel ∇Φ is not the per-function Enzyme gradient to roundoff";
}
}
TEST(LatticeSeries, TheExponentSetPointTablesAreThePerFunctionOnes)
{
    UnitCell box(Matrix3D<double>(14.0,0.0,0.0, 0.0,14.5,0.0, 0.0,0.0,15.0));
    box.AddAtom(8, {0.50,0.50,0.50});
    box.AddAtom(1, {0.565,0.555,0.50});
    box.AddAtom(1, {0.45,0.56,0.50});
    SetPointTablesAreThePerFunctionOnes("water dzvp_molopt_gth", box,
        std::shared_ptr<const BasisSet::Real_BS>(FactoryFromFile("dzvp_molopt_gth.bsd", &box, Engine::MnD, Angular::Cartesian)));
    const UnitCell si=SiCell();
    SetPointTablesAreThePerFunctionOnes("Si SIPP_SR", si, std::shared_ptr<const BasisSet::Real_BS>(Factory(BasisSetData::SIPP_SR, &si, Engine::MnD, Angular::Cartesian)));
}
