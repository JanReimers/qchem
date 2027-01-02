// File: SCFAccelerator/tests/SCFAccelerator.C  Unit tests for the accelerator STEP-REJECTION contract.
//
// An accelerator PROPOSES a step; only the caller can judge it, because only the caller can evaluate the
// energy (the accelerator sits below the wavefunction/Hamiltonian in the library DAG).  RejectStep() is how
// that judgement comes back.  The contract has one clause that is a SAFETY guarantee rather than a quality
// knob, and it is the clause worth a test:
//
//     RejectStep()==false ("exhausted") MUST leave the accelerator in a state where ComputeStep() is false
//     and CanLineSearch() is false.
//
// Without it the caller cannot fall back at all: its fallback runs NextOrbitals(), and a minimizer still
// holding a live step TAKES that step there (GDM: OrbitalsAt(1.0,true)) -- the very step just rejected, at
// FULL length.  A regression in that clause would not throw or crash; it would silently re-commit rejected
// steps, which is exactly the defect these tests were written for (doc/SymmetryUpgradePlan.md §7 step 7:
// a committed non-descent step threw MnO by +14.5 Ha).
//
// Mock setup -- no BasisSet, no Hamiltonian: an ORTHONORMAL basis (S=I) so the ortho transform is the
// identity, and a diagonally-dominant Fock with a clean occ/virt gap.
#include <gtest/gtest.h>
#include <memory>   // std::unique_ptr (the test ladder's rung vector)
#include <vector>
#include <algorithm> // std::min (the scripted stall rung)
#include <string>
#include <cmath>    // std::sin (the multi-direction dependent-history rig)
#include <iostream>
import qchem.SCFAccelerator;
import qchem.SCFAccelerator.Internal.SCFAcceleratorGDM;
import qchem.SCFAccelerator.Internal.SCFAcceleratorDIIS;        // the relative-conditioning prune test
import qchem.SCFAccelerator.Factory;                            // the typed door: AcceleratorParams holds no recipe
import qchem.SCFAccelerator.Internal.SCFAcceleratorLadder;      // the Engageable veto/retreat tests
import qchem.SCFAccelerator.Internal.SCFIrrepAcceleratorNull;   // rung 0 of the test ladder
import qchem.LASolver;
import qchem.Blaze;      // blazem::eigen (the passive block's diagonalization)
import qchem.Symmetry;
import qchem.Symmetry.Factory;   // UnitFactory: a block without symmetry; BlochFactory: one with a k weight (the LinearΔE gates)

namespace
{
// The direction seam (GDMDirection) is injected: these tests drive GDM as it was before the seam, PR-CG per block.
qchem::SCFAccelerators::GDM_ModelFactory PRCG()
{ return []{return std::unique_ptr<qchem::SCFAccelerators::GDM_DirectionModel>(new qchem::SCFAccelerators::PolakRibiereCG());}; }
constexpr auto PerBlock=qchem::SCFAccelerators::GDMParams::Partition::PerBlock;
}

using namespace qchem;
//! A no-symmetry block's irrep (UnitFactory, unpolarized): a real one, since every accelerator reads its share of the stop measure off it.
static Irrep UnitIrrep() {return Irrep(Spin::None, Symmetry::UnitFactory());}
using namespace qchem::SCFAccelerators;

namespace
{
constexpr size_t N=4, NOCC=2;

rsmat_t Identity(size_t n) { rsmat_t I(n); for (size_t i=0;i<n;i++) I(i,i)=1.0; return I; }

// TWO Focks, and the second one is the whole point.  A rig that diagonalizes F and then asks GDM to step
// on that SAME F is at the exact minimum already: in its own eigenbasis the occupied-virtual block of F is
// zero, so the gradient vanishes and every step is a no-op.  (Measured: the band energy was bit-identical
// at t=0, 0.05 and 1.0 -- which is what exposed the first draft of these tests as vacuous.)  A real SCF
// iteration never looks like that: the orbitals come from the PREVIOUS Fock and the current one has moved.
// So: seed by diagonalizing F1, then hand the accelerator F2.  The o-v gradient is then genuinely nonzero
// and there is something to descend.
rsmat_t MakeFock()
{
    rsmat_t F(N);
    F(0,0)=-2.0; F(1,1)=-1.5; F(2,2)=1.0; F(3,3)=1.5;
    F(0,2)=0.20; F(1,3)=0.15;      // occ-virt coupling => nonzero gradient
    return F;
}

// The SECOND Fock: same gapped structure, different couplings, so F1's eigenvectors are not F2's.
rsmat_t MakeFock2()
{
    rsmat_t F(N);
    F(0,0)=-2.1; F(1,1)=-1.4; F(2,2)=1.1; F(3,3)=1.6;
    F(0,2)=0.35; F(1,3)=0.05; F(0,3)=0.10;
    return F;
}

// D' for the lowest NOCC orbitals of the CURRENT orbital set (columns of C).
rsmat_t MakeDPrime(const rmat_t& C)
{
    rsmat_t D(N);
    for (size_t i=0;i<N;i++)
        for (size_t j=0;j<=i;j++)
        {
            double v=0.0;
            for (size_t k=0;k<NOCC;k++) v += C(i,k)*C(j,k);
            D(i,j)=v;
        }
    return D;
}

// The band energy of the occupied block, E(C)=sum_k <c_k|F|c_k> over the leading NOCC columns -- the
// quantity a direct minimizer descends at FIXED F, so a correct search direction must lower it for
// small enough t.  That is precisely the property a sign error in the preconditioner destroys: PG
// divides the gradient by (eps_a - eps_i), and an unfloored gap flips sign on a non-aufbau pair,
// turning part of "steepest descent" into ascent (hence GDMParams::PCFloor).  The rest of this file
// tests the bail-out BOOKKEEPING; this is what tests that the thing being bailed out of points the
// right way.
double BandEnergy(const rmat_t& Cp, const rsmat_t& F)
{
    double e=0.0;
    for (size_t k=0;k<NOCC;k++)
        for (size_t i=0;i<N;i++)
            for (size_t j=0;j<N;j++)
                e += Cp(i,k)*F(i,j)*Cp(j,k);
    return e;
}

// A GDM accelerator seeded far enough to hold a live geodesic step: one diagonalizing NextOrbitals (which
// caches the orbitals), then a second UseFD so the residual is current.  EngageBelowFD is set high so the [F,D]
// gate never blocks the step -- this test is about rejection, not about engagement.
struct Rig
{
    GDMParams                    params{ .EngageBelowFD=1e30, .Trust=0.1, .TrustBackoff=0.25, .TrustMin=1e-4 };
    LASolver<double>*            las = LASolver<double>::Factory(qchem::Cholesky);
    SCFAcceleratorGDM            acc{params, PerBlock, PRCG()};
    tSCFIrrepAccelerator<double>* irrep=nullptr;

    rsmat_t F2=MakeFock2();   // the Fock the accelerator is CURRENTLY on (see MakeFock's note)
    Rig()
    {
        las->SetBasisOverlap(Identity(N));
        irrep = acc.Create(las, UnitIrrep(), (int)NOCC);
        irrep->UseFD(MakeFock(), MakeDPrime(rmat_t(Identity(N))));
        auto [U,Up,e] = irrep->NextOrbitals();     // diagonalize F1: caches orbitals (itsHaveC)
        irrep->UseFD(F2, MakeDPrime(Up));          // ...then MOVE to F2, so the o-v gradient is nonzero
    }
    ~Rig() { delete las; }   // acc owns the irrep accelerators
};
} //anon

// The rig itself must hold a LIVE step, or every assertion below passes vacuously.
TEST(SCFAcceleratorGDM, RigHoldsALiveGeodesicStep)
{
    Rig r;
    EXPECT_TRUE(r.acc.CanLineSearch()) << "the [F,D] gate should be open (EngageBelowFD=1e30)";
    EXPECT_TRUE(r.irrep->ComputeStep()) << "a seeded GDM must offer a step";
    r.acc.ComputeDirection();
    // ...and the step must be REAL: on a Fock the orbitals do not diagonalize, the band energy
    // must actually move.  Without this the whole file could pass on a zero gradient.
    auto [U0,Cp0,e0] = r.irrep->OrbitalsAt(0.0,false);
    auto [U1,Cp1,e1] = r.irrep->OrbitalsAt(1.0,false);
    EXPECT_GT(std::abs(BandEnergy(Cp1,r.F2)-BandEnergy(Cp0,r.F2)), 1e-12)
        << "the rig is at a stationary point -- every other test here would be vacuous";
}

// THE FOLDED DOUBLET (unpolarized, g=2): D'=2P and the Create 'occ' is the ELECTRON count 2*NOCC.  GDM must
// engage and take exactly the step its polarized singlet twin (g=1, NOCC orbitals) takes -- the gate
// "unpolarized GDM == polarized twin".  Before the g-aware checks it declined silently (Tr D'=2 Tr D'^2/2...).
TEST(SCFAcceleratorGDM, AFoldedDoubletEngagesAndStepsLikeItsPolarizedTwin)
{
    Rig twin;
    ASSERT_TRUE(twin.irrep->ComputeStep());
    twin.acc.ComputeDirection();

    GDMParams params{ .EngageBelowFD=1e30, .Trust=0.1, .TrustBackoff=0.25, .TrustMin=1e-4 };
    std::unique_ptr<LASolver<double>> las(LASolver<double>::Factory(qchem::Cholesky));
    las->SetBasisOverlap(Identity(N));
    SCFAcceleratorGDM acc{params, PerBlock, PRCG()};
    auto* irrep = acc.Create(las.get(), UnitIrrep(), (int)(2*NOCC));
    auto Fold=[](rsmat_t D){ rsmat_t R(N); for (size_t i=0;i<N;i++) for (size_t j=0;j<=i;j++) R(i,j)=2.0*D(i,j); return R; };
    irrep->UseFD(MakeFock(), Fold(MakeDPrime(rmat_t(Identity(N)))));
    auto [U,Up,e] = irrep->NextOrbitals();
    irrep->UseFD(MakeFock2(), Fold(MakeDPrime(Up)));
    ASSERT_TRUE(irrep->ComputeStep()) << "a folded doublet must not be declined";
    acc.ComputeDirection();

    auto [U1,Cp1,e1] = irrep->OrbitalsAt(1.0,false);
    auto [Ut,Cpt,et] = twin.irrep->OrbitalsAt(1.0,false);
    for (size_t i=0;i<N;i++) for (size_t j=0;j<N;j++) EXPECT_NEAR(Cp1(i,j),Cpt(i,j),1e-10);
}

// THE BLOCK'S OCCUPIED COUNT IS READ OFF D', NOT THE RESERVOIR (OpenWork, user 2026-11-03).  A molecular reservoir spans every irrep, so
// the Create 'occ' is the WHOLE molecule's electron count (CH4 C2v HF: 10 handed to a1, b1 and b2 alike).  GDM must take the block's
// count from Tr(D')/g -- here NOCC orbitals of a 5*NOCC-electron reservoir -- engage, and take exactly the step a block created with
// its own count takes.
TEST(SCFAcceleratorGDM, TheBlockCountIsReadOffTheDensityNotTheReservoir)
{
    Rig own;
    ASSERT_TRUE(own.irrep->ComputeStep());
    own.acc.ComputeDirection();

    GDMParams params{ .EngageBelowFD=1e30, .Trust=0.1, .TrustBackoff=0.25, .TrustMin=1e-4 };
    std::unique_ptr<LASolver<double>> las(LASolver<double>::Factory(qchem::Cholesky));
    las->SetBasisOverlap(Identity(N));
    SCFAcceleratorGDM acc{params, PerBlock, PRCG()};
    auto* irrep = acc.Create(las.get(), UnitIrrep(), (int)(5*NOCC));   // the reservoir's count, > N orbitals
    irrep->UseFD(MakeFock(), MakeDPrime(rmat_t(Identity(N))));
    auto [U,Up,e] = irrep->NextOrbitals();
    irrep->UseFD(MakeFock2(), MakeDPrime(Up));
    EXPECT_TRUE(acc.Engageable());
    ASSERT_TRUE(irrep->ComputeStep()) << "a block holding NOCC of a larger reservoir's electrons must not be declined";
    acc.ComputeDirection();
    auto [U1,Cp1,e1] = irrep->OrbitalsAt(1.0,false);
    auto [Uo,Cpo,eo] = own.irrep->OrbitalsAt(1.0,false);
    for (size_t i=0;i<N;i++) for (size_t j=0;j<N;j++) EXPECT_NEAR(Cp1(i,j),Cpo(i,j),1e-12);
}

// ...and a block the hand-off left EMPTY (CH4 C2v: a2) is PASSIVE.  It has no occupied-virtual pair, so no geodesic, but it must
// still report a step (the composite steps only when EVERY block does), and that step is F' diagonalized.  It casts no vote on a
// retry: an all-passive minimizer rejects (falls back) instead of retrying forever.
TEST(SCFAcceleratorGDM, AnEmptyBlockIsPassiveAndDoesNotVetoTheStep)
{
    Rig r;   // the live block
    std::unique_ptr<LASolver<double>> las(LASolver<double>::Factory(qchem::Cholesky));
    las->SetBasisOverlap(Identity(N));
    auto* empty = r.acc.Create(las.get(), UnitIrrep(), (int)NOCC);   // the reservoir has electrons; this block got none
    empty->UseFD(MakeFock(), rsmat_t(N));
    (void)empty->NextOrbitals();
    empty->UseFD(MakeFock2(), rsmat_t(N));
    EXPECT_TRUE(r.acc.Engageable());
    EXPECT_TRUE(r.acc.CanLineSearch()) << "an empty block must not veto the live block's geodesic";
    ASSERT_TRUE(empty->ComputeStep());
    ASSERT_TRUE(r.irrep->ComputeStep());
    r.acc.ComputeDirection();
    auto [U,Cp,e] = empty->OrbitalsAt(0.5,false);
    rvec_t ev; rmat_t R; blazem::eigen(MakeFock2(), ev, R);
    for (size_t i=0;i<N;i++) EXPECT_NEAR(e[i], ev[i], 1e-12) << "the passive step is F' diagonalized";
    EXPECT_TRUE(r.acc.RejectStep()) << "the live block still holds a direction to shrink";

    GDMParams params{ .EngageBelowFD=1e30, .Trust=0.1, .TrustBackoff=0.25, .TrustMin=1e-4 };
    SCFAcceleratorGDM lone{params, PerBlock, PRCG()};
    auto* only = lone.Create(las.get(), UnitIrrep(), (int)NOCC);
    only->UseFD(MakeFock(), rsmat_t(N));
    (void)only->NextOrbitals();
    only->UseFD(MakeFock2(), rsmat_t(N));
    ASSERT_TRUE(only->ComputeStep());
    EXPECT_FALSE(lone.RejectStep()) << "all passive: nothing can shrink, so the caller must fall back";
}

// A MOM occupation still declines: an idempotent D' whose occupied set is NOT the leading block (orbitals 0 and 2 of the current set,
// MOM's overlap pick past a crossed level).  The count Tr(D')/g is right; the leading-block check is what catches it.
TEST(SCFAcceleratorGDM, AMomOccupationStillDeclines)
{
    GDMParams params{ .EngageBelowFD=1e30, .Trust=0.1, .TrustBackoff=0.25, .TrustMin=1e-4 };
    std::unique_ptr<LASolver<double>> las(LASolver<double>::Factory(qchem::Cholesky));
    las->SetBasisOverlap(Identity(N));
    SCFAcceleratorGDM acc{params, PerBlock, PRCG()};
    auto* irrep = acc.Create(las.get(), UnitIrrep(), (int)NOCC);
    irrep->UseFD(MakeFock(), MakeDPrime(rmat_t(Identity(N))));
    auto [U,Up,e] = irrep->NextOrbitals();
    rsmat_t Dmom(N);
    for (size_t i=0;i<N;i++)
        for (size_t j=0;j<=i;j++) Dmom(i,j) = Up(i,0)*Up(j,0) + Up(i,2)*Up(j,2);
    irrep->UseFD(MakeFock2(), Dmom);
    EXPECT_FALSE(acc.Engageable())    << "a non-leading (MOM) occupation fails the standing precondition";
    EXPECT_FALSE(irrep->ComputeStep()) << "...and no geodesic is offered";
}

// THE SAFETY CLAUSE.  Reject until exhausted, then check the guarantee the caller relies on.
TEST(SCFAcceleratorGDM, ExhaustedRejectionForcesADiagonalizeSoTheCallerCanFallBackSafely)
{
    Rig r;
    ASSERT_TRUE(r.irrep->ComputeStep());
    // Trust 0.1 backing off by 0.25 hits TrustMin=1e-4 after 5 rejections; allow slack but require
    // TERMINATION -- an accelerator that never exhausts would spin the caller's retry loop forever.
    int rejects=0;
    while (r.acc.RejectStep()) { ASSERT_LT(++rejects, 50) << "RejectStep never reports exhaustion"; }
    EXPECT_GT(rejects, 0) << "the trust radius should buy at least one retry before giving up";

    EXPECT_FALSE(r.irrep->ComputeStep())
        << "EXHAUSTED must silence ComputeStep -- else the caller's NextOrbitals() fallback re-takes the "
           "rejected step at full length";
    EXPECT_FALSE(r.acc.CanLineSearch())
        << "EXHAUSTED must also close the line-search gate, so the iterator picks the fixed-point driver";
}

// ...and the forced diagonalize must be CONSUMED by an actual diagonalize, not by a mere query -- otherwise
// a CanLineSearch()/ComputeStep() probe (the iterator makes several per iteration) would clear the guarantee
// before the fallback step it was armed for ever runs.
TEST(SCFAcceleratorGDM, TheForcedDiagonalizeSurvivesQueriesAndIsClearedOnlyByADiagonalize)
{
    Rig r;
    ASSERT_TRUE(r.irrep->ComputeStep());
    while (r.acc.RejectStep()) {}

    for (int i=0;i<3;i++)                                  // queries must NOT consume the flag
    {
        EXPECT_FALSE(r.irrep->ComputeStep()) << "query " << i << " consumed the forced diagonalize";
        EXPECT_FALSE(r.acc.CanLineSearch())  << "query " << i << " consumed the forced diagonalize";
    }

    auto [U,Up,e] = r.irrep->NextOrbitals();               // THE diagonalize the flag was armed for
    r.irrep->UseFD(r.F2, MakeDPrime(Up));
    EXPECT_TRUE(r.acc.CanLineSearch()) << "after diagonalizing, the geodesic must be re-armed";
    EXPECT_TRUE(r.irrep->ComputeStep()) << "a rejection must not disable the minimizer permanently";
}

// A rejection is a per-step backoff, not a permanent ratchet: an ACCEPTED step restores the full trust
// radius, so one bad direction cannot leave the minimizer crawling for the rest of the run.  Probed
// behaviourally (the trust radius is private): after rejections shrink it, a committed step must restore
// the ability to absorb many further rejections -- i.e. the backoff budget is replenished.
TEST(SCFAcceleratorGDM, AnAcceptedStepRestoresTheTrustRadius)
{
    Rig r;
    ASSERT_TRUE(r.irrep->ComputeStep());
    int firstBudget=0;
    while (r.acc.RejectStep()) ++firstBudget;
    ASSERT_GT(firstBudget, 0);

    auto [U0,Up0,e0] = r.irrep->NextOrbitals();            // clear the forced diagonalize
    r.irrep->UseFD(r.F2, MakeDPrime(Up0));
    ASSERT_TRUE(r.irrep->ComputeStep());
    r.acc.ComputeDirection();
    r.irrep->OrbitalsAt(1.0,/*commit*/true);               // an ACCEPTED step
    ASSERT_TRUE(r.irrep->ComputeStep());

    int secondBudget=0;
    while (r.acc.RejectStep()) ++secondBudget;
    EXPECT_EQ(secondBudget, firstBudget)
        << "an accepted step must restore the full trust radius (backoff is recovery, not a ratchet)";
}

//=== THE SEED ROW (SCFAccelerator::SeedRow; OpenWork "A restored GDM stage's first step can be nearly null") ============================
namespace
{
using Direction=GDMParams::Direction;
GDM_ModelFactory Model(Direction d)
{
    return [d]{ return d==Direction::LBFGS ? std::unique_ptr<GDM_DirectionModel>(new LBFGS(8)) : std::unique_ptr<GDM_DirectionModel>(new PolakRibiereCG()); };
}
// An exact resume in small: the orbitals are F1's own, and row 1 reads F1 again but for a roundoff-sized occupied-virtual element
// (`noise`, signed).  Row 2 reads F2, the first real gradient.
struct ResumeRig
{
    GDMParams                     params;
    std::unique_ptr<LASolver<double>> las{LASolver<double>::Factory(qchem::Cholesky)};
    SCFAcceleratorGDM             acc;
    tSCFIrrepAccelerator<double>* irrep=nullptr;
    rmat_t                        C;     // the current orbitals
    ResumeRig(Direction d, double trust=0.4)
        : params{ .EngageBelowFD=1e30, .Trust=trust, .TrustBackoff=0.25, .TrustMin=1e-4, .DirectionModel=d }, acc{params, GDMParams::Partition::Joint, Model(d)}
    {
        las->SetBasisOverlap(Identity(N));
        irrep=acc.Create(las.get(), UnitIrrep(), (int)NOCC);
        irrep->UseFD(MakeFock(), MakeDPrime(rmat_t(Identity(N))));
        C=std::get<1>(irrep->NextOrbitals());
    }
    static rsmat_t Nudged(double noise) { rsmat_t F=MakeFock(); F(1,2)+=noise; return F; }
    // One fixed-point step as tBlocked_WF::DoSCFIteration takes it: the direction phase runs only when the block steps itself.
    void Step(const rsmat_t& F)
    {
        irrep->UseFD(F, MakeDPrime(C));
        if (const auto Fd=irrep->DiagonalisingFock())
        {
            const auto t=las->SolveOrtho(*Fd);
            irrep->AdoptDiagonalised(t);
            C=std::get<1>(t);
        }
        else { acc.ComputeDirection(); C=std::get<1>(irrep->SelfStep()); }
    }
};
// The largest element of D' - D'0: how far a step moved the density.
double Moved(const rmat_t& C, const rmat_t& C0)
{
    const rsmat_t D=MakeDPrime(C), D0=MakeDPrime(C0);
    double m=0.0; for (size_t i=0;i<N;i++) for (size_t j=0;j<=i;j++) m=std::max(m, std::abs(D(i,j)-D0(i,j)));
    return m;
}
} //anon

// Row 2's step must not depend on the SIGN of row 1's roundoff, for either model.  The premise is checked in the same test: PR-CG without
// the announcement takes two different second steps for the two signs.
TEST(SCFAcceleratorGDM, ASeedRowsNoiseOfEitherSignLeavesTheNextStepAlone)
{
    auto secondStep=[](Direction d, double noise, bool announce)
    {
        ResumeRig r(d);
        const rmat_t C0=r.C;
        if (announce) r.acc.SeedRow();
        r.Step(ResumeRig::Nudged(noise));
        EXPECT_LT(Moved(r.C,C0), 1e-13) << "row 1 starts at its own orbitals: nowhere to go";
        const rmat_t C1=r.C;
        r.Step(MakeFock2());
        return Moved(r.C,C1);
    };
    const double noise=1e-14;
    for (Direction d : {Direction::PolakRibiereCG, Direction::LBFGS})
    {
        const char* name=d==Direction::LBFGS ? "L-BFGS" : "PR-CG";
        ResumeRig fresh(d);
        const rmat_t C0=fresh.C;
        fresh.Step(MakeFock2());                       // the step with no row 1 behind it
        const double want=Moved(fresh.C,C0);
        ASSERT_GT(want, 1e-3) << "the rig is at a stationary point: the test would be vacuous";
        for (double s : {+noise,-noise})
        {
            EXPECT_NEAR(secondStep(d,s,true), want, 1e-10) << name << ", noise " << s;
            std::printf("[seed row] %s noise %+.0e: second step moves D' by %.3e announced, %.3e unannounced (no row 1: %.3e)\n", name, s,
                        secondStep(d,s,true), secondStep(d,s,false), want);
        }
    }
    EXPECT_GT(std::abs(secondStep(Direction::PolakRibiereCG,noise,false)-secondStep(Direction::PolakRibiereCG,-noise,false)), 1e-4)
        << "the premise: unannounced, the sign of row 1's roundoff decides PR-CG's second step";
}

// A saved L-BFGS history waits out the seed row and meets the first REAL gradient: the second step is the one the history gives when that
// gradient is the run's first.  And a resume that stops on its seed row still saves the history it was given.
TEST(SCFAcceleratorGDM, ASavedHistoryWaitsOutTheSeedRowAndMeetsTheFirstRealGradient)
{
    auto third=[]{ rsmat_t F=MakeFock2(); F(0,2)+=0.10; F(1,3)+=0.12; return F; };
    ResumeRig producer(Direction::LBFGS);
    producer.Step(MakeFock2()); producer.Step(third()); producer.Step(MakeFock());
    const auto h=producer.acc.MakeGDMHistory();
    ASSERT_TRUE(h);
    ASSERT_GT(h->Pairs(), 0u) << "the producer stored no pair: the test would be vacuous";

    ResumeRig direct(Direction::LBFGS);                // the history, then the real gradient at once
    const rmat_t C0=direct.C;
    ASSERT_TRUE(direct.acc.AdoptGDMHistory(*h));
    direct.Step(MakeFock2());
    ResumeRig plain(Direction::LBFGS);                 // no history at all
    plain.Step(MakeFock2());
    ASSERT_GT(Moved(direct.C,plain.C), 1e-5) << "the history changes nothing here: the test would be vacuous";

    for (double s : {+1e-14,-1e-14})
    {
        ResumeRig r(Direction::LBFGS);
        ASSERT_TRUE(r.acc.AdoptGDMHistory(*h));
        r.acc.SeedRow();
        r.Step(ResumeRig::Nudged(s));
        const auto kept=r.acc.MakeGDMHistory();
        ASSERT_TRUE(kept) << "a resume that stops here must not lose the history its state came with";
        EXPECT_EQ(kept->Pairs(), h->Pairs());
        r.Step(MakeFock2());
        EXPECT_LT(Moved(r.C,direct.C), 1e-10) << "noise " << s << ": the history met the seed row's roundoff instead";
        EXPECT_GT(Moved(r.C,C0), 1e-3);
    }
}

// The announcement holds for ONE step, and it is a diagonalisation: uncapped by the trust radius, so it belongs only to a row that starts at
// F's own orbitals.  On any other row it goes further than the geodesic would (the numbers are printed).
TEST(SCFAcceleratorGDM, ASeedRowIsOneUncappedDiagonalisation)
{
    ResumeRig geo(Direction::PolakRibiereCG, 0.02), diag(Direction::PolakRibiereCG, 0.02);
    const rmat_t C0=geo.C;
    geo.Step(MakeFock2());
    diag.acc.SeedRow();
    diag.Step(MakeFock2());
    std::printf("[seed row] away from the answer, trust 0.02: the diagonalisation moves D' by %.3e, the capped geodesic by %.3e\n", Moved(diag.C,C0), Moved(geo.C,C0));
    EXPECT_GT(Moved(diag.C,C0), Moved(geo.C,C0));
    diag.irrep->UseFD(MakeFock(), MakeDPrime(diag.C));
    EXPECT_TRUE(diag.irrep->ComputeStep()) << "the next row steps on the manifold again";
}

// Every non-minimizer inherits the base default: nothing to reject, no retry to offer.  That default is what
// makes the caller's fallback trivially safe for DIIS/Null (their ComputeStep() is false to begin with).
TEST(SCFAccelerator, NonMinimizersDeclineToRetryByDefault)
{
    struct Plain : public virtual tSCFIrrepAccelerator<double>
    {
        void UseFD(const hmat_t<double>&, const hmat_t<double>&) override {}
        LASolver<double>::UUd_t NextOrbitals() override { return {}; }
    } p;
    EXPECT_FALSE(p.ComputeStep()) << "a non-minimizer holds no step";
    EXPECT_FALSE(p.RejectStep())  << "...so it can offer no retry";
}


TEST(SCFAcceleratorGDM, TheGeodesicStepDescendsTheBandEnergy)
{
    Rig r;
    ASSERT_TRUE(r.irrep->ComputeStep());
    r.acc.ComputeDirection();

    auto [U0,Cp0,e0] = r.irrep->OrbitalsAt(0.0,/*commit*/false);   // t=0 IS the pre-step point
    const double E0=BandEnergy(Cp0,r.F2);
    // Small t: a geodesic is a rotation, so a descent direction is only guaranteed to descend for
    // sufficiently small steps -- test the guarantee, not the full model step.
    auto [Ut,Cpt,et] = r.irrep->OrbitalsAt(0.05,/*commit*/false);
    EXPECT_LT(BandEnergy(Cpt,r.F2), E0)
        << "a geodesic step must LOWER the occupied-block band energy at fixed F";
}

// ...and the floor must not have broken the ordinary well-gapped case by over-damping it: the model step
// (t=1) should still descend when the occ/virt gap is healthy, the regime PCFloor=0.1 sits below.
TEST(SCFAcceleratorGDM, TheModelStepStillDescendsOnAWellGappedProblem)
{
    Rig r;
    ASSERT_TRUE(r.irrep->ComputeStep());
    r.acc.ComputeDirection();
    auto [U0,Cp0,e0] = r.irrep->OrbitalsAt(0.0,false);
    auto [U1,Cp1,e1] = r.irrep->OrbitalsAt(1.0,false);
    EXPECT_LT(BandEnergy(Cp1,r.F2), BandEnergy(Cp0,r.F2))
        << "PCFloor must not damp a healthy gap (this Fock's occ/virt gap is ~1 Ha, PCFloor is 0.1)";
}

// ===== The STANDING-PRECONDITION (Engageable) contract, and the ladder's veto + retreat ================
// A Fermi-SMEARED D' (fractional occupations) is outside the integer-occupation determinant manifold GDM
// rotates -- and it is knowable from D' alone (idempotency: Tr(D'^2)==Tr(D')) on EVERY UseFD, before the
// rung ever diagonalizes.  The ladder must (a) never advance onto a rung whose standing precondition
// fails, and (b) retreat off one whose precondition fails while it is active -- otherwise the loop
// degrades to bare mixed fixed-point steps under the minimizer's tag, which on an ionic cell is the
// unstable iteration the previous rung was taming (MnO run 31, 2026-08-11: DIIS at -61.414 handed off to
// a smeared-declined GDM and Kerker-only steps un-converged the run to a -60.49 limit cycle).

namespace
{
// A fractionally-occupied (smeared) D': diag occupations {0.9, 0.6, 0.4, 0.1}, Tr=2 like the aufbau
// projector but Tr(D'^2)=1.34 -- decisively non-idempotent.
rsmat_t MakeSmearedDPrime()
{
    rsmat_t D(N);
    D(0,0)=0.9; D(1,1)=0.6; D(2,2)=0.4; D(3,3)=0.1;
    return D;
}
} //anon

TEST(SCFAcceleratorGDM, ASmearedDensityIsNotEngageable)
{
    GDMParams params{ .EngageBelowFD=1e30, .Trust=0.1, .TrustBackoff=0.25, .TrustMin=1e-4 };
    LASolver<double>* las = LASolver<double>::Factory(qchem::Cholesky);
    las->SetBasisOverlap(Identity(N));
    SCFAcceleratorGDM acc{params, PerBlock, PRCG()};
    auto* irrep = acc.Create(las, UnitIrrep(), (int)NOCC);

    EXPECT_TRUE(acc.Engageable()) << "optimistically true before any UseFD (nothing is known yet)";
    irrep->UseFD(MakeFock(), MakeSmearedDPrime());
    EXPECT_FALSE(acc.Engageable())    << "a non-idempotent (smeared) D' fails the standing precondition";
    EXPECT_FALSE(acc.CanLineSearch()) << "...and Ready() must fail with it";
    irrep->UseFD(MakeFock(), MakeDPrime(rmat_t(Identity(N))));
    EXPECT_TRUE(acc.Engageable()) << "an integer-occupation (idempotent) D' restores engageability";
    delete las;
}

// THE AUFBAU RE-PICK (GDMParams::AufbauTol; OpenWork §3 "GDM crawls at a near-degenerate frontier").  Seed on
// F1 (aufbau: orbitals 0,1 occupied), then MOVE to a Fock on which orbital 1 has risen ABOVE orbital 2: the held
// block {0,1} is now non-aufbau INSIDE this block (eo = {-2, 0.8}, ev = {-0.5, 1.5}).  The geodesic only rotates
// within the block it holds, so without the re-pick GDM would descend to the best state of the WRONG manifold.
namespace
{
rsmat_t MakeCrossedFock()
{
    rsmat_t F(N);
    F(0,0)=-2.0; F(1,1)=0.8; F(2,2)=-0.5; F(3,3)=1.5;
    F(0,2)=0.02; F(1,3)=0.02;      // weak occ-virt coupling: the crossing, not the gradient, is the story
    return F;
}
struct CrossedRig
{
    GDMParams                    params;
    LASolver<double>*            las = LASolver<double>::Factory(qchem::Cholesky);
    SCFAcceleratorGDM            acc;
    tSCFIrrepAccelerator<double>* irrep=nullptr;
    tSCFIrrepAcceleratorGDM<double>* gdm=nullptr;   // tests may cheat: the repick counter
    rsmat_t Fx=MakeCrossedFock();
    explicit CrossedRig(int maxRepicks)
    : params{ .EngageBelowFD=1e30, .Trust=0.1, .TrustBackoff=0.25, .TrustMin=1e-4, .AufbauTol=1e-5, .AufbauMaxRepicks=maxRepicks }   // the re-pick is OFF by default
    , acc{params, PerBlock, PRCG()}
    {
        las->SetBasisOverlap(Identity(N));
        irrep = acc.Create(las, UnitIrrep(), (int)NOCC);
        gdm   = dynamic_cast<tSCFIrrepAcceleratorGDM<double>*>(irrep);
        irrep->UseFD(MakeFock(), MakeDPrime(rmat_t(Identity(N))));
        auto [U,Up,e] = irrep->NextOrbitals();     // aufbau on F1: columns 0,1 occupied
        irrep->UseFD(Fx, MakeDPrime(Up));          // the held block {0,1} is now crossed on Fx
    }
    ~CrossedRig() { delete las; }
};
} //anon

TEST(SCFAcceleratorGDM, ACrossedFrontierIsRepickedByAufbau)
{
    CrossedRig r(8);
    ASSERT_NE(r.gdm, nullptr);
    ASSERT_TRUE(r.irrep->ComputeStep());
    EXPECT_EQ(r.gdm->Repicks(), 1) << "a virtual 1.3 Ha below an occupied level of the same block must be re-picked";
    r.acc.ComputeDirection();
    // The block the step starts from (t=0) is now the lowest-energy pair: band energy ~ -2.0 + -0.5.
    auto [U0,Cp0,e0] = r.irrep->OrbitalsAt(0.0,false);
    EXPECT_NEAR(BandEnergy(Cp0,r.Fx), -2.5, 1e-2) << "the re-picked block is {-2.0, -0.5}, not the held {-2.0, +0.8}";
    // ...and a second ComputeStep on the same Fock finds nothing left to re-pick.
    ASSERT_TRUE(r.irrep->ComputeStep());
    EXPECT_EQ(r.gdm->Repicks(), 1);
}

TEST(SCFAcceleratorGDM, TheRepickCapLeavesTheBlockAlone)
{
    CrossedRig r(0);   // AufbauMaxRepicks=0: "no integer aufbau solution" already declared
    ASSERT_TRUE(r.irrep->ComputeStep());
    r.acc.ComputeDirection();
    auto [U0,Cp0,e0] = r.irrep->OrbitalsAt(0.0,false);
    EXPECT_NEAR(BandEnergy(Cp0,r.Fx), -1.2, 1e-2) << "past the cap the held (non-aufbau) block is kept";
}

TEST(SCFAcceleratorLadder, HandOffIsVetoedAndRetreatsOnANonEngageableRung)
{
    std::vector<std::unique_ptr<SCFAccelerator>> rungs;
    rungs.emplace_back(new SCFAcceleratorNull);
    rungs.emplace_back(new SCFAcceleratorGDM(
        GDMParams{ .EngageBelowFD=1e30, .Trust=0.1, .TrustBackoff=0.25, .TrustMin=1e-4 }, PerBlock, PRCG()));
    SCFAcceleratorLadder lad(std::move(rungs), /*ethresh*/1e-8, /*stall*/5, /*floor*/1e-8,
                                      /*switchat*/1e-3, ScheduleSignal::EnergyChange);
    LASolver<double>* las = LASolver<double>::Factory(qchem::Cholesky);
    las->SetBasisOverlap(Identity(N));
    auto* irrep = lad.Create(las, UnitIrrep(), (int)NOCC);   // the per-irrep ladder feeds EVERY rung's UseFD

    // Tail hand-off wants to fire (|dE/E| ~ 1e-9 < switchat) but the GDM rung has seen a smeared D'.
    irrep->UseFD(MakeFock(), MakeSmearedDPrime());
    lad.SetEnergy(-1.0); lad.SetEnergy(-1.0-1e-9);
    lad.CalculateProjections();
    EXPECT_STREQ(lad.Tag(), "Null") << "the tail hand-off must be VETOED onto a non-engageable rung";
    EXPECT_FALSE(lad.TakeHandOff()) << "a vetoed advance is not a hand-off (R1.3)";
    EXPECT_FALSE(lad.RetreatedOffDirectMin()) << "a VETOED advance never ran the minimiser: nothing retreated";

    // Integer occupations restore the precondition: the same trigger may now advance.
    irrep->UseFD(MakeFock(), MakeDPrime(rmat_t(Identity(N))));
    lad.SetEnergy(-1.0-2e-9);
    lad.CalculateProjections();
    EXPECT_STREQ(lad.Tag(), "GDM") << "with an idempotent D' the tail hand-off proceeds";
    {   // R1.3: the advance is REPORTED to the owner (the iterator prints it), once
        const auto h=lad.TakeHandOff();
        ASSERT_TRUE(h);
        EXPECT_EQ(h->from, "Null"); EXPECT_EQ(h->to, "GDM");
        EXPECT_FALSE(lad.TakeHandOff()) << "taking it clears it";
    }

    // The occupation turns smeared UNDER the active rung (late discovery): the ladder must retreat.
    irrep->UseFD(MakeFock(), MakeSmearedDPrime());
    lad.SetEnergy(-1.0-3e-9);
    lad.CalculateProjections();
    EXPECT_STREQ(lad.Tag(), "Null") << "an active rung whose standing precondition failed must be RETREATED from";
    {
        const auto h=lad.TakeHandOff();
        ASSERT_TRUE(h) << "a retreat is a hand-off too";
        EXPECT_EQ(h->from, "GDM"); EXPECT_EQ(h->to, "Null");
        EXPECT_NE(h->why.find("RETREAT"), std::string::npos);
    }
    // THE RETREAT IS REPORTED (OpenWork 3A [G2][G7]): the facade ends a restored stage on it and starts a cold one.  Latched: the occupation
    // structure that made GDM decline can come back.
    EXPECT_TRUE(lad.RetreatedOffDirectMin()) << "a retreat off a non-engageable GDM rung must be reported";
    irrep->UseFD(MakeFock(), MakeDPrime(rmat_t(Identity(N))));
    lad.SetEnergy(-1.0-4e-9);
    lad.CalculateProjections();
    EXPECT_TRUE(lad.RetreatedOffDirectMin()) << "latched";
    delete las;
}

// ===== The STALL exit: a rung that stops beating its own best error hands off (user ruling 2026-11-10) =========
// A DIIS LIMIT CYCLE extrapolates every step and goes nowhere: never Exhausted (B is not singular), and the |ΔE/E|
// tail fires on it only by a lucky tie (GPW_Si.Γ_U_LMult_Ladder_LinearResponseUIsAFixedPoint_Panel: iteration 66, then the
// 100 cap).  The stall exit sees it: `stall` steps without a better error, the energy still moving.
namespace
{
//! A first rung whose error follows a SCRIPT, one entry per CalculateProjections (0 = "no orbitals yet").
struct ScriptedRung : public SCFAcceleratorNull
{
    explicit ScriptedRung(std::vector<double> e) : errs(std::move(e)) {}
    bool   CalculateProjections() override {++calls; return false;}
    double GetError() const override {return errs[std::min(calls,errs.size())-1];}
    std::vector<double> errs;
    size_t              calls=0;
};
//! Run the ladder over the script with the energy moving by \a dE per step; the step (1-based) it hands off at, 0 if never.
size_t StallStep(std::vector<double> errs, double dE)
{
    const size_t n=errs.size();
    std::vector<std::unique_ptr<SCFAccelerator>> rungs;
    rungs.emplace_back(new ScriptedRung(std::move(errs)));
    rungs.emplace_back(new SCFAcceleratorNull);
    SCFAcceleratorLadder lad(std::move(rungs), /*ethresh*/1e-8, /*stall*/5, /*floor*/1e-8, /*switchat*/0.0);  // no tail
    double E=-10.0;
    for (size_t k=1;k<=n;k++)
    {
        lad.SetEnergy(E); E-=dE;
        lad.CalculateProjections();
        if (auto h=lad.TakeHandOff())
        {
            EXPECT_NE(h->why.find("stalled"), std::string::npos) << h->why;
            return k;
        }
    }
    return 0;
}
} //anon

TEST(SCFAcceleratorLadder, ALimitCycleHandsOffAfterStallStepsWithoutABetterError)
{
    // best 0.02 at step 3, then five steps that never beat it: the 5th of them (step 8) hands off
    EXPECT_EQ(StallStep({0.0, 0.05, 0.02, 0.04, 0.03, 0.05, 0.025, 0.04, 0.03}, 1e-4), 8u);
}
TEST(SCFAcceleratorLadder, AStalledErrorOnASettledEnergyIsAPlateauNotAStall)
{
    // the same cycle with |ΔE/E| ~ 1e-13: a converged plateau (design note 1, Xe DHF), never a hand-off
    EXPECT_EQ(StallStep({0.0, 0.05, 0.02, 0.04, 0.03, 0.05, 0.025, 0.04, 0.03}, 1e-12), 0u);
}
TEST(SCFAcceleratorLadder, TheErrorBeforeAnyOrbitalsIsNotABest)
{
    // err = 0 before the first orbitals must not seed the best (nothing beats 0): a steadily improving rung never stalls
    EXPECT_EQ(StallStep({0.0, 0.1, 0.09, 0.08, 0.07, 0.06, 0.05, 0.04}, 1e-4), 0u);
}

// ===== The RELATIVE conditioning prune (DIISParams::SVTolRel) ==========================================
// The absolute SVTol is applied to a B matrix whose scale is |[F,D]|^2, so at a PLATEAU (residual finite,
// history DEPENDENT) it never fires: MnO run 32 sat with svMin pinned at ~1e-9 -- near-singular relative
// to B's own 2.5e-5 scale, "just slightly above the SVTol limit" (user) -- and a wild depth-8
// extrapolation then threw a converged -61.414 into a -60.49 limit cycle.  The relative prune purges the
// oldest entries while svMin < SVTolRel * max_i B_ii, i.e. it measures DEPENDENCE, not smallness.
namespace
{
// Drive a DIIS accelerator with a NEAR-DEPENDENT error history: the same Fock perturbation fed
// repeatedly, so successive [F',D'] errors are almost parallel and B is rank-deficient at any depth>2.
size_t DriveDegenerateHistory(double svTolRel)
{
    // The PRODUCTION absolute SVTol (1e-9), and a history dependent at a level ABOVE it -- the MnO
    // arrangement: svMin small relative to B's own scale yet above the absolute gate, so only the
    // relative test can see the dependence.
    DIISParams p{ .Nproj=6, .EngageBelowFD=1e30, .SVTol=1e-9, .SVTolRel=svTolRel };
    LASolver<double>* las = LASolver<double>::Factory(qchem::Cholesky);
    las->SetBasisOverlap(Identity(N));
    SCFAcceleratorDIIS acc{p};
    auto* irrep = acc.Create(las, UnitIrrep(), (int)NOCC);
    const rsmat_t D=MakeDPrime(rmat_t(Identity(N)));
    // [F,D] is LINEAR in F, so a one-direction perturbation family is exactly rank-2 and the ABSOLUTE
    // gate already prunes it (sv==0).  Perturb in a DIFFERENT direction each iteration, with magnitudes
    // small enough that the history is DEPENDENT relative to its own scale (~1e-5) yet the svs stay far
    // above the absolute 1e-9 -- the MnO window.
    for (int it=0; it<5; it++)
    {
        rsmat_t F=MakeFock();
        F(0,2)+=1e-3*it;
        F(1,3)+=1e-3*std::sin(1.0+it);
        F(0,3)+=1e-4*it*it;
        irrep->UseFD(F, D);
        acc.CalculateProjections();
    }
    const size_t nproj=(size_t)acc.Count();
    delete las;
    return nproj;
}
} //anon

TEST(SCFAcceleratorDIIS, ARelativeConditioningPrunePurgesADependentHistory)
{
    EXPECT_GE(DriveDegenerateHistory(0.0),  4u) << "control: with the relative prune OFF, the absolute "
                                                   "test alone keeps stacking a dependent history";
    EXPECT_LE(DriveDegenerateHistory(1e-4), 3u) << "with SVTolRel on, a history that is near-singular "
                                                   "RELATIVE to its own scale must be purged";
}

// THE TYPED DOOR HOLDS NO RECIPE (OOD-SOLID-Cleanup G4 "Per-kind defaults", item 3, 2026-12-03): AcceleratorParams' knobs are unstated until a
// caller states them, and Factory refuses a chain that needs one nobody stated, naming it.  A test STATES its recipe.
TEST(SCFAcceleratorFactory, AChainMissingAKnobIsRefusedByNameAndAStatedOneBuilds)
{
    using namespace qchem::SCFAccelerators;
    const AcceleratorParams none;
    EXPECT_NO_THROW(std::unique_ptr<SCFAccelerator>(Factory(Type::Null, none))) << "Null needs nothing";
    for (Type t : {Type::DIIS, Type::GDM, Type::Ladder})
        EXPECT_THROW(std::unique_ptr<SCFAccelerator>(Factory(t, none)), std::invalid_argument);
    AcceleratorParams stated;
    stated.diis      = DIISParams{.Nproj=6, .EngageBelowFD=0.1, .SVTol=1e-9, .SVTolRel=1e-4};
    stated.gdm       = GDMParams{.EngageBelowFD=1.0, .Trust=0.2};
    stated.ladderGdm = GDMParams{.EngageBelowFD=1.0, .Trust=0.4};
    stated.ladderEThresh=1e-8; stated.ladderStall=5; stated.ladderFloor=1e-8; stated.ladderSwitchAt=1e-6;
    try { auto a=std::unique_ptr<SCFAccelerator>(Factory(Type::Ladder, stated)); FAIL() << "the Ladder's signal is unstated"; }
    catch (const std::invalid_argument& e) { EXPECT_NE(std::string(e.what()).find("ladderSignal"), std::string::npos) << e.what(); }
    stated.ladderSignal=ScheduleSignal::EnergyChange;
    for (Type t : {Type::DIIS, Type::GDM, Type::Ladder})
        EXPECT_NO_THROW(std::unique_ptr<SCFAccelerator>(Factory(t, stated)));
}

//=== LinearΔE: the first-order energy change GDM predicts, checked against a finite difference of the energy it differentiates ======
// The CONSISTENT toy: E(D') = w Re Tr(F D') with D' = g Y Y^H, so F is exactly dE/dD' divided by the block's weight w.  The prediction
// 2 g w Re<g_ov, H> (derived at GDM_Block::LinearΔE) must then equal the slope of E along the trial path to roundoff, for each factor
// the derivation names: the capacity g (1 per spin, 2 for an unpolarized doublet), the block weight w (1, or a Bloch block's 1/N_mesh)
// and the scalar (real, complex).  A dropped or doubled factor is off by 2 or by 8, far outside the gate.
namespace
{
template <class T> T ConjT(const T& x) { if constexpr (std::is_same_v<T,double>) return x; else return std::conj(x); }
template <class T> T Coupling(double re, double im) { if constexpr (std::is_same_v<T,double>) return re+im; else return T(re,im); }
template <class T> hmat_t<T> IdentityT(size_t n) { hmat_t<T> I(n); for (size_t i=0;i<n;i++) I(i,i)=T(1.0); return I; }
//! The two gapped Focks (MakeFock / MakeFock2's pattern), complex couplings on a complex block.
template <class T> hmat_t<T> SlopeFock(bool second)
{
    hmat_t<T> F(N);
    F(0,0)=second ? -2.1 : -2.0;  F(1,1)=second ? -1.4 : -1.5;  F(2,2)=second ? 1.1 : 1.0;  F(3,3)=second ? 1.6 : 1.5;
    F(2,0)=Coupling<T>(second ? 0.35 : 0.20, second ? 0.12 : 0.05);
    F(3,1)=Coupling<T>(second ? 0.05 : 0.15, second ? -0.09 : 0.02);
    F(3,0)=Coupling<T>(second ? 0.10 : 0.00, second ? 0.04 : 0.00);
    return F;
}
//! D' = g sum_k c_k c_k^H over the leading NOCC columns of \a C.
template <class T> hmat_t<T> DPrimeOf(const mat_t<T>& C, double g)
{
    hmat_t<T> D(N);
    for (size_t i=0;i<N;i++)
        for (size_t j=0;j<=i;j++)
        {
            T v(0.0);
            for (size_t k=0;k<NOCC;k++) v += C(i,k)*ConjT(C(j,k));
            D(i,j)=g*v;
        }
    return D;
}
template <class T> struct SlopeRig
{
    GDMParams         params;
    std::unique_ptr<LASolver<T>> las{LASolver<T>::Factory(qchem::Cholesky)};
    SCFAcceleratorGDM acc;
    tSCFIrrepAccelerator<T>* irrep=nullptr;
    hmat_t<T>         F=SlopeFock<T>(true);   // the Fock the block is ON (seeded on the other one, so the gradient is not zero)
    double            g, w;
    SlopeRig(double g_, const Irrep& ir, double trust)
        : params{ .EngageBelowFD=1e30, .Trust=trust, .TrustBackoff=0.25, .TrustMin=1e-6 }, acc{params, PerBlock, PRCG()}, g(g_)
        , w(ir.sym ? ir.sym->GetWeight() : 1.0)
    {
        las->SetBasisOverlap(IdentityT<T>(N));
        irrep=acc.Create(las.get(), ir, int(g*NOCC));
        irrep->UseFD(SlopeFock<T>(false), DPrimeOf<T>(mat_t<T>(IdentityT<T>(N)), g));
        auto [U,Up,e]=irrep->NextOrbitals();
        irrep->UseFD(F, DPrimeOf<T>(Up, g));
        EXPECT_TRUE(irrep->ComputeStep());
        acc.ComputeDirection();
    }
    //! The toy's energy at the trial t (OrbitalsAt moves nothing: commit false).
    double E(double t)
    {
        auto [U,Up,e]=irrep->OrbitalsAt(t,false);
        const hmat_t<T> D=DPrimeOf<T>(Up, g);
        double tr=0.0;
        for (size_t i=0;i<N;i++) for (size_t j=0;j<N;j++) tr += std::real(F(i,j)*D(j,i));
        return w*tr;
    }
};
//! Richardson on the central difference: slope with O(h^4) truncation.  Roundoff ~ eps |E| / h ~ 1e-12 at h = 1e-3, truncation
//! ~ h^4 |E^(5)| ~ 1e-12: the gate below (1e-9 relative) sits three orders above both, and a wrong factor misses it by 50% or more.
template <class T> void ExpectTheSlopeIsTheEnergysFD(double g, const Irrep& ir, const char* what)
{
    SlopeRig<T> r(g, ir, /*trust: uncapped at t = 1*/10.0);
    const std::optional<double> lin=r.acc.LinearΔE(1.0);
    ASSERT_TRUE(lin.has_value()) << what;
    const double h=1e-3;
    auto central=[&](double hh){ return (r.E(hh)-r.E(-hh))/(2.0*hh); };
    const double fd=(4.0*central(0.5*h)-central(h))/3.0;
    EXPECT_GT(std::fabs(fd), 1e-3) << what << ": the toy's slope must not vanish, or the gate is vacuous";
    EXPECT_LT(*lin, 0.0) << what << ": the model step is a descent direction";
    EXPECT_NEAR(*lin, fd, 1e-9*std::fabs(fd)) << what << ": LinearΔE(1) " << *lin << " vs the finite difference of E " << fd
                                              << " (g " << g << ", w " << r.w << ")";
    EXPECT_DOUBLE_EQ(*r.acc.LinearΔE(0.25), 0.25*(*lin)) << what << ": uncapped, the change is linear in t";
}
qchem::Irrep BlochBlock() { return qchem::Irrep(Spin::None, qchem::Symmetry::BlochFactory(ivec3_t(2,2,2), ivec3_t(1,0,0))); }
} //anon

TEST(SCFAcceleratorGDM, LinearΔEIsTheEnergysSlope_RealSpinBlock)          { ExpectTheSlopeIsTheEnergysFD<double>(1.0, UnitIrrep(), "real, g 1, w 1"); }
TEST(SCFAcceleratorGDM, LinearΔEIsTheEnergysSlope_RealDoubletAtAKPoint)   { ExpectTheSlopeIsTheEnergysFD<double>(2.0, BlochBlock(), "real, g 2, Bloch w"); }
TEST(SCFAcceleratorGDM, LinearΔEIsTheEnergysSlope_ComplexSpinBlockAtAKPoint) { ExpectTheSlopeIsTheEnergysFD<dcmplx>(1.0, BlochBlock(), "complex, g 1, Bloch w"); }
TEST(SCFAcceleratorGDM, LinearΔEIsTheEnergysSlope_ComplexDoublet)         { ExpectTheSlopeIsTheEnergysFD<dcmplx>(2.0, UnitIrrep(), "complex, g 2, w 1"); }

TEST(SCFAcceleratorGDM, LinearΔEIsNotVacuousOnTheKWeight)
{
    EXPECT_LT(BlochBlock().sym->GetWeight(), 1.0) << "the Bloch block's weight must differ from 1, or the w factor goes unchecked";
}

// THE TRUST CAP: past it every trial moves the same capped fraction Trust / max(angle), so the prediction stops growing with t.
TEST(SCFAcceleratorGDM, LinearΔEFollowsTheTrustCap)
{
    SlopeRig<double> capped(1.0, UnitIrrep(), /*trust*/1e-3), free(1.0, UnitIrrep(), 10.0);
    const double l1=*capped.acc.LinearΔE(1.0), lHalf=*capped.acc.LinearΔE(0.5), lFree=*free.acc.LinearΔE(1.0);
    EXPECT_DOUBLE_EQ(l1, lHalf) << "both capped: the same fraction";
    EXPECT_LT(std::fabs(l1), 0.1*std::fabs(lFree)) << "the cap shrinks the step";
    // ...and the capped prediction is still the slope times the fraction actually moved: E(1) - E(0) to first order
    EXPECT_NEAR(capped.E(1.0)-capped.E(0.0), l1, 0.02*std::fabs(l1)) << "the second-order remainder of a 1e-3 rotation is ~0.1% of it";
}

// THE FIXED-POINT STEP CARRIES A SPANNING HISTORY (OpenWork "GDM direction chosen by data", lane A 2026-12-22).  The blocked step
// (tBlocked_WF::DoSCFIteration) runs the manager's direction phase between every block's DiagonalisingFock and its SelfStep, so a
// Joint run's fixed-point step is the JOINT model's and its history runs on into the next point.  Before, every lone step reset it:
// a one-block LiCoO2 restart took 15 iterations under Joint against 9 per block.  The same step with no direction phase (a bare
// SelfStep) still steps alone and breaks a Joint history; and under PerBlock the direction phase changes no bit of the step.
namespace
{
qchem::SCFAccelerators::GDM_ModelFactory LBFGS8()
{ return []{return std::unique_ptr<qchem::SCFAccelerators::GDM_DirectionModel>(new qchem::SCFAccelerators::LBFGS(8));}; }
constexpr auto Joint=qchem::SCFAccelerators::GDMParams::Partition::Joint;

//! Two GDM blocks of one manager, seeded on F1 and moved to F2 (the Rig's recipe per block).  Step() is one blocked fixed-point step:
//! every block's DiagonalisingFock, the direction phase when \a direct, then every SelfStep; the blocks then read F2 at the new orbitals.
struct TwoBlockRig
{
    GDMParams                    params{ .EngageBelowFD=1e30, .Trust=0.1, .TrustBackoff=0.25, .TrustMin=1e-4 };
    std::unique_ptr<LASolver<double>> las{LASolver<double>::Factory(qchem::Cholesky)};
    SCFAcceleratorGDM            acc;
    std::vector<tSCFIrrepAccelerator<double>*> blocks;
    std::vector<rmat_t>          Cp;
    TwoBlockRig(GDMParams::Partition part, GDM_ModelFactory f) : acc{params, part, std::move(f)}
    {
        las->SetBasisOverlap(Identity(N));
        for (int b=0;b<2;b++)
        {
            blocks.push_back(acc.Create(las.get(), UnitIrrep(), (int)NOCC));
            blocks[b]->UseFD(MakeFock(), MakeDPrime(rmat_t(Identity(N))));
            auto [U,Up,e]=blocks[b]->NextOrbitals();
            blocks[b]->UseFD(MakeFock2(), MakeDPrime(Up));
            Cp.push_back(Up);
        }
    }
    void Step(bool direct)
    {
        for (auto* b:blocks) EXPECT_FALSE(b->DiagonalisingFock().has_value()) << "a seeded block on an open gate steps itself";
        if (direct) acc.ComputeDirection();
        for (size_t b=0;b<blocks.size();b++)
        {
            auto [U,Up,e]=blocks[b]->SelfStep();
            Cp[b]=Up;
            blocks[b]->UseFD(MakeFock2(), MakeDPrime(Up));
        }
    }
    bool Continues() { bool all=true; for (auto* b:blocks) { (void)b->DiagonalisingFock(); all = all && dynamic_cast<GDM_Block&>(*b).Continues(); } return all; }
};
} //anon

TEST(SCFAcceleratorGDM, AJointFixedPointStepWithItsDirectionPhaseKeepsTheHistory)
{
    TwoBlockRig directed(Joint, LBFGS8());
    directed.Step(true);
    EXPECT_TRUE(directed.Continues()) << "the joint model directed the step: its history must run on";

    TwoBlockRig alone(Joint, LBFGS8());
    alone.Step(false);
    EXPECT_FALSE(alone.Continues()) << "a bare SelfStep under Joint steps alone and breaks the spanning history";
}

TEST(SCFAcceleratorGDM, APerBlockFixedPointStepIsTheSameWithOrWithoutTheDirectionPhase)
{
    TwoBlockRig directed(PerBlock, LBFGS8()), alone(PerBlock, LBFGS8());
    for (int k=0;k<3;k++) { directed.Step(true); alone.Step(false); }
    for (size_t b=0;b<2;b++)
        for (size_t i=0;i<N;i++) for (size_t j=0;j<N;j++) EXPECT_EQ(directed.Cp[b](i,j), alone.Cp[b](i,j)) << "block " << b;
    EXPECT_TRUE(directed.Continues());
    EXPECT_TRUE(alone.Continues());
}

// THE SAVED GDM HISTORY'S HAND-OVER (OpenWork [G7]; controller review 2026-12-24).  A restore hands the history over at the first
// direction phase, after the stage may have run DIIS; so (1) a block whose occupied count moved since the save DROPS the whole history
// instead of throwing inside CarryFrom, and (2) a block active now whose saved frame is EMPTY (passive, or no geodesic, when saved) carries
// the ZERO tangent of its own shape, so the active-block algebra (Dot, Precondition) runs.  Two blocks of N=4, NOCC=2, joint L-BFGS.
namespace
{
struct HistoryRig
{
    GDMParams params;
    std::unique_ptr<LASolver<double>> las0{LASolver<double>::Factory(qchem::Cholesky)}, las1{LASolver<double>::Factory(qchem::Cholesky)};
    std::unique_ptr<SCFAcceleratorGDM> acc;
    tSCFIrrepAccelerator<double> *b0=nullptr, *b1=nullptr;
    HistoryRig()
    {
        params.EngageBelowFD=1e30; params.Trust=0.1; params.TrustBackoff=0.25; params.TrustMin=1e-4;
        params.DirectionModel=GDMParams::Direction::LBFGS; params.BlockPartition=GDMParams::Partition::Joint;
        const size_t depth=params.LBFGSDepth;
        acc=std::make_unique<SCFAcceleratorGDM>(params, GDMParams::Partition::Joint,
            [depth]{return std::unique_ptr<GDM_DirectionModel>(new LBFGS(depth));});
        las0->SetBasisOverlap(Identity(N)); las1->SetBasisOverlap(Identity(N));
        b0=acc->Create(las0.get(), UnitIrrep(), (int)NOCC);
        b1=acc->Create(las1.get(), UnitIrrep(), (int)NOCC);
    }
    //! Seed both blocks (diagonalize F1), move them to F2, and run the first direction phase (the hand-over).
    void FirstDirection()
    {
        for (auto* b : {b0,b1})
        {
            b->UseFD(MakeFock(), MakeDPrime(rmat_t(Identity(N))));
            auto [U,Up,e]=b->NextOrbitals();
            b->UseFD(MakeFock2(), MakeDPrime(Up));
        }
        ASSERT_TRUE(b0->ComputeStep());
        ASSERT_TRUE(b1->ComputeStep());
        acc->ComputeDirection();
    }
};
//! The identity frame's leading NOCC columns, and a tangent in its virtual rows (so the carry keeps it nonzero).
mat_t<double> Frame() { mat_t<double> Y(N,NOCC,0.0); for (size_t i=0;i<NOCC;i++) Y(i,i)=1.0; return Y; }
mat_t<double> VirtualTangent(double a) { mat_t<double> X(N,NOCC,0.0); X(2,0)=a; X(3,1)=0.5*a; X(3,0)=0.2*a; return X; }
//! One joint space over both blocks with one pair (y = 2 s, positive curvature); block 1's frame and tangents as given.
GDMHistory TwoBlockHistory(size_t nocc1, BlockTangent frame1, BlockTangent s1, BlockTangent y1)
{
    GDMHistory h;
    h.model="L-BFGS(8)";
    const std::string label=UnitIrrep().Label();
    h.blocks.push_back({label, N, NOCC,  BlockTangent(Frame())});
    h.blocks.push_back({label, N, nocc1, std::move(frame1)});
    GDMHistory::Space sp;
    sp.blocks={0,1};
    sp.rho={0.5};
    sp.s.push_back({BlockTangent(VirtualTangent(0.1)), std::move(s1)});
    sp.y.push_back({BlockTangent(VirtualTangent(0.2)), std::move(y1)});
    h.spaces.push_back(std::move(sp));
    return h;
}
} //anon

TEST(SCFAcceleratorGDM, AnAdoptedHistoryWhoseOccupiedCountMovedIsDroppedNotThrown)
{
    HistoryRig r;
    ASSERT_TRUE(r.acc->AdoptGDMHistory(TwoBlockHistory(NOCC-1, BlockTangent(Frame()), BlockTangent(VirtualTangent(0.1)), BlockTangent(VirtualTangent(0.2)))));
    EXPECT_NO_THROW(r.FirstDirection());
    EXPECT_FALSE(r.acc->MakeGDMHistory().has_value()) << "dropped: the first step forms no pair, so nothing is learned yet";

    HistoryRig kept;   // the control: the same history with the counts matching is carried
    ASSERT_TRUE(kept.acc->AdoptGDMHistory(TwoBlockHistory(NOCC, BlockTangent(Frame()), BlockTangent(VirtualTangent(0.1)), BlockTangent(VirtualTangent(0.2)))));
    kept.FirstDirection();
    const auto h=kept.acc->MakeGDMHistory();
    ASSERT_TRUE(h.has_value());
    EXPECT_EQ(h->Pairs(), 1u);
}

TEST(SCFAcceleratorGDM, AnAdoptedHistoryWithAnEmptyFrameForANowActiveBlockCarriesAZeroTangent)
{
    HistoryRig r;
    ASSERT_TRUE(r.acc->AdoptGDMHistory(TwoBlockHistory(NOCC, BlockTangent(mat_t<double>()), BlockTangent(mat_t<double>()), BlockTangent(mat_t<double>()))));
    EXPECT_NO_THROW(r.FirstDirection()) << "the two-loop's Dot and Precondition meet block 1's carried component";
    const auto h=r.acc->MakeGDMHistory();
    ASSERT_TRUE(h.has_value()) << "block 0's half of the pair has positive curvature: the pair is kept";
    ASSERT_EQ(h->Pairs(), 1u);
    const BlockTangent& s1=h->spaces.at(0).s.at(0).at(1);
    ASSERT_EQ(s1.real.rows(), N);
    ASSERT_EQ(s1.real.columns(), NOCC);
    for (size_t i=0;i<N;i++) for (size_t j=0;j<NOCC;j++) EXPECT_EQ(s1.real(i,j), 0.0) << "block 1 holds nothing of the saved pair";
}
