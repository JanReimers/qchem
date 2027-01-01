// File: Calculation/tests/MoleculeSession.C  The MOLECULAR potential energy surface (doc/CalcNetworkReview.md §5 step 8, §7):
// H2O, HF/DZVP.  (a) ConvergeAt the reference == the single point, bit for bit; (b) a step from the carried density == a
// fresh run at the new positions, in fewer iterations, each step's first iterate near its answer; and the refusals that are outcomes.
#include <gtest/gtest.h>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>
#include <memory>
#include <optional>
#include <stdexcept>
#include <vector>
import qchem.MoleculeCalculation;
import qchem.StructureData;
import qchem.Structure;
import qchem.SCFParams;
import qchem.SCFIterator;
import qchem.Types;
import qchem.Vector3D;   // Cross
import qchem.SCFCap;   // BoundedSCF: the SCF-failure arm
import qchem.Testing.Scratch;   // ScratchDir: every file a test writes (CleanCode D-TEST-TMP-LEAK)

using namespace qchem;
using StructureData::GetMolecule;

namespace
{
//! For its scope the cap/stop hook COUNTS the stop reports instead of failing the test (the main's ADD_FAILURE hook is put back on exit).
class CaptureStops
{
public:
    CaptureStops()  {qchem::SetSCFCapHook([this](const std::string& what){ itsReports.push_back(what); });}
    ~CaptureStops() {qchem::SetSCFCapHook([](const std::string& what){ ADD_FAILURE() << what; });}
    std::vector<std::string> itsReports;
};
SCFParams Tight()
{
    SCFParams p; p.NMaxIter=100; p.MinΔρPerElectron=1e-9;
    return p;
}
//! \a h2o with every atom moved by the factor \a f about the centroid (its point group kept).
Molecule Stretched(const Molecule& h2o, double f)
{
    std::vector<rvec3_t> R; h2o.ForEachSite([&](int, const rvec3_t& r, bool){ R.push_back(r); });
    rvec3_t c(0,0,0); for (const auto& r : R) c+=r; c/=double(R.size());
    for (auto& r : R) r=c+f*(r-c);
    std::shared_ptr<Structure> st=h2o.Clone(); st->MoveSites(R);
    return dynamic_cast<const Molecule&>(*st);
}
//! A converged H2O (HF dzvp, \a imposed or free) handing its density over for a move (\c ReleaseForMove), and its point.
struct Handed
{
    std::unique_ptr<MoleculeCalculation> point;
    std::unique_ptr<ChargeDensity::rDM_CD> density;
};
Handed ConvergedH2O(bool imposed)
{
    RunOptions o{.model=Model::HF, .scf=Tight(), .molecule={.basis="dzvp"}}; o.imposeSymmetry=imposed;
    auto c=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(GetMolecule("H2O"), o)).TakeValue(); (void)c->Converge();
    EXPECT_TRUE(c->IsConverged());
    auto d=c->ReleaseForMove();
    return {std::move(c), std::move(d)};
}
//! The point at the stretched geometry, built up to its graph: only its basis is read by a move.
std::unique_ptr<MoleculeCalculation> StretchedPoint(bool imposed)
{
    RunOptions o{.model=Model::HF, .scf=Tight(), .molecule={.basis="dzvp"}}; o.imposeSymmetry=imposed;
    return MoleculeCalculation::Prepare(MoleculeSetup::Resolve(Stretched(GetMolecule("H2O"), 1.02), o)).TakeValue();
}
} // namespace

// tDM_CD::MoveOnto (V-PES-ISP step 5b; user 2026-12-18 "1. yes, MoveOnto"): the density MOVES ITSELF onto a basis at moved atoms, in place.
// The AO rule keeps D (so N holds only to first order in the move); it reads only the moved basis afterwards (the old point is dropped
// before it is sampled), and it is a new density (a new Version: every term rebuilds).
TEST(DensityMoveOnto, AnAOMoveReadsOnlyTheMovedBasisAndIsANewDensity)
{
    Handed h=ConvergedH2O(false);
    const size_t v0=h.density->Version();
    EXPECT_NEAR(h.density->GetTotalCharge(), 10.0, 1e-8) << "the converged point's own density";
    auto next=StretchedPoint(false);
    auto moved=next->MoveOntoThisBasis(*h.density, CarryRule::AO);
    ASSERT_TRUE(moved) << moved.Error().why;
    EXPECT_GT(moved.Value(), 0u);
    EXPECT_NE(h.density->Version(), v0) << "a moved density is a new density";
    const double N=h.density->GetTotalCharge();
    EXPECT_GT(std::abs(N-10.0), 1e-5) << "Tr D S' on the moved basis: the AO carry holds N only to first order (else nothing moved)";
    const rvec3_t r(0.1, -0.2, 0.3);
    const double rho=(*h.density)(r);
    h.point.reset();   // the old point and its basis go: the moved density must not read them
    EXPECT_EQ(h.density->GetTotalCharge(), N);
    EXPECT_EQ((*h.density)(r), rho) << "rho(r) is the moved basis's, bit for bit, with the old basis gone";
}

// The Löwdin rule takes D through D' = A D A†, A = S'^-1/2 S^1/2: N is exact on the moved basis (the AO rule's is not, test above).
TEST(DensityMoveOnto, ALowdinMoveHoldsNExactlyOnTheMovedBasis)
{
    Handed h=ConvergedH2O(false);
    auto next=StretchedPoint(false);
    auto moved=next->MoveOntoThisBasis(*h.density, CarryRule::Lowdin);
    ASSERT_TRUE(moved) << moved.Error().why;
    EXPECT_NEAR(h.density->GetTotalCharge(), 10.0, 1e-10);
}

// A move whose basis has other irreps (a C2v-blocked density onto an unblocked basis) is REFUSED, and the density is untouched: the
// composite checks every block before any block moves.
TEST(DensityMoveOnto, ASymmetryChangingMoveIsRefusedAndLeavesTheDensityUntouched)
{
    Handed h=ConvergedH2O(true);
    const size_t v0=h.density->Version();
    const double N0=h.density->GetTotalCharge();
    const rvec3_t r(0.1, -0.2, 0.3);
    const double rho0=(*h.density)(r);
    auto next=StretchedPoint(false);
    auto moved=next->MoveOntoThisBasis(*h.density, CarryRule::AO);
    ASSERT_FALSE(moved) << "a C2v-blocked density has no block to land on in an unblocked basis";
    EXPECT_NE(moved.Error().why.find("symmetry-changing"), std::string::npos) << moved.Error().why;
    EXPECT_EQ(h.density->Version(), v0);
    EXPECT_EQ(h.density->GetTotalCharge(), N0);
    EXPECT_EQ((*h.density)(r), rho0) << "still the old point's density, on the old basis";
}

TEST(MoleculeSession, ConvergeAtTheReferenceIsTheSinglePointBitForBit)
{
    const auto setup=MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::HF, .scf=Tight(),.molecule={.basis="dzvp"}});
    auto single=MoleculeCalculation::Prepare(setup).TakeValue(); (void)single->Converge();
    ASSERT_TRUE(single->IsConverged());

    MoleculeSession pes(setup, Tight());
    const PESGeometry ref=pes.Reference();
    EXPECT_FALSE(ref.cell) << "a molecule has no cell";
    auto P=pes.ConvergeAt(std::nullopt, ref.R);
    ASSERT_TRUE(P) << P.Error().details;
    EXPECT_DOUBLE_EQ(P->energy, single->Energy());
    EXPECT_EQ(P->iterations, single->IterationCount());
}

TEST(MoleculeSession, ACarriedStepEqualsAFreshRunAtTheNewPositionsInFewerIterations)
{
    const Molecule h2o=GetMolecule("H2O");
    MoleculeSession pes(MoleculeSetup::Resolve(h2o, {.model=Model::HF, .molecule={.basis="dzvp"}}), Tight());
    std::vector<rvec3_t> R=pes.Reference().R;
    auto P0=pes.ConvergeAt(std::nullopt, R); ASSERT_TRUE(P0) << P0.Error().details;
    R[1].x+=0.05; R[1].y-=0.03;   // bohr, Cartesian: one H off its equilibrium position
    auto P1=pes.ConvergeAt(std::nullopt, R); ASSERT_TRUE(P1) << P1.Error().details;

    Molecule moved(h2o);
    moved.MoveSites(R);
    auto fresh=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(moved, {.model=Model::HF, .scf=Tight(),.molecule={.basis="dzvp"}})).TakeValue(); (void)fresh->Converge();   // seeded from scratch at the new positions
    ASSERT_TRUE(fresh->IsConverged());
    EXPECT_NEAR(P1->energy, fresh->Energy(), 1e-8);
    EXPECT_LT(P1->iterations, fresh->IterationCount()) << "the carried density is the point of the session";
}

// THE STEP'S CARRY starts the step near its answer (lane A, 2026-11-09): every step's FIRST iterate is within 1e-5 Ha of the step's
// converged energy (measured 1.7e-6 for the first step with the AO carry; the N-exact carries measured 1.5e-6 to
// 5.5e-6 here and ten times worse under LDA -- the table is at CarryRule, qchem.SCFState).  DISCRIMINATING: with the carry switched off (each
// point seeded afresh) the first iterate is 4.1 Ha out and the gate fails.  Tr(D S') is a diagnostic: N to first order in the move.
TEST(MoleculeSession, EveryStepsFirstIterateStartsNearItsAnswer)
{
    const Molecule h2o=GetMolecule("H2O");
    std::vector<double> E;
    MoleculeSession pes(MoleculeSetup::Resolve(h2o, {.model=Model::HF, .molecule={.basis="dzvp"}}), Tight(),
                        [&](const SCFIterator::IterationRow& r){ E.push_back(r.eb.GetTotalEnergy()); });
    std::vector<rvec3_t> R=pes.Reference().R;
    auto P0=pes.ConvergeAt(std::nullopt, R); ASSERT_TRUE(P0) << P0.Error().details;
    EXPECT_FALSE(pes.Current()->RestartedFrom()) << "the first point starts from the setup's seed, not a carry";
    const rvec3_t steps[2]={rvec3_t(0.0, 0.05, -0.04), rvec3_t(0.03, -0.02, 0.05)};
    for (const rvec3_t& d : steps)
    {
        R[1]=R[1]+d;   // one hydrogen
        E.clear();
        auto P=pes.ConvergeAt(std::nullopt, R); ASSERT_TRUE(P) << P.Error().details;
        ASSERT_FALSE(E.empty());
        EXPECT_LT(std::abs(E.front()-P->energy), 1e-5) << "the first iterate of a carried step";
        const auto& how=pes.Current()->RestartedFrom();
        ASSERT_TRUE(how) << "a step records its carry";
        EXPECT_FALSE(how->exact);
        EXPECT_NEAR(how->maxDisplacement, norm(d), 1e-12);
        EXPECT_NEAR(how->electrons, 10.0, 1e-2) << "Tr(D S'), a diagnostic: N to first order in the move";
    }
}

// THE CARRY RULE (V-PES-ISP step 5a: one rule per model, as the solid's SolidSession.TheLowdinCarryLandsOnTheSameSurface): a session that
// carries D through the Löwdin frame lands on the SAME energies as one that carries the AO coefficients -- the carry is a start, never the
// answer -- and its carried density holds EXACTLY N electrons on the moved basis, where the AO carry holds N only to first order in the move
// (9.995 of 10 for one H moved 0.064 bohr, the table at CarryRule, qchem.SCFState).  DISCRIMINATING both ways: the Löwdin step's Tr(D S') is N to
// round-off, the AO step's is not; a rule that did not reach the point would fail one of the two.
TEST(MoleculeSession, ALowdinCarryLandsOnTheSameSurfaceWithExactlyNElectrons)
{
    const auto setup=MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::HF, .molecule={.basis="dzvp"}});
    const rvec3_t step(0.0, 0.05, -0.04);   // one hydrogen, 0.064 bohr
    struct Step { double E0, E, electrons; };
    auto walk=[&](CarryRule how)
    {
        std::vector<double> E;
        MoleculeSession pes(setup, Tight(), [&](const SCFIterator::IterationRow& r){ E.push_back(r.eb.GetTotalEnergy()); }, how);
        std::vector<rvec3_t> R=pes.Reference().R;
        auto P0=pes.ConvergeAt(std::nullopt, R); EXPECT_TRUE(P0) << P0.Error().details;
        R[1]=R[1]+step;
        E.clear();
        auto P=pes.ConvergeAt(std::nullopt, R); EXPECT_TRUE(P) << P.Error().details;
        const auto& from=pes.Current()->RestartedFrom();
        EXPECT_TRUE(from) << "a step records its carry";
        return Step{E.empty() ? 0.0 : E.front(), P ? P->energy : 0.0, from ? from->electrons : 0.0};
    };
    const Step ao=walk(CarryRule::AO), lw=walk(CarryRule::Lowdin);
    EXPECT_NEAR(lw.E, ao.E, 2e-8) << "each stop is good to ~1e-8 Ha: the two carries land on one surface";
    EXPECT_NEAR(lw.electrons, 10.0, 1e-10) << "the Löwdin carry holds N exactly on the moved basis";
    EXPECT_GT(std::abs(ao.electrons-10.0), 1e-4) << "the AO carry holds N only to first order (else the rule never reached the point)";
    EXPECT_LT(std::abs(lw.E0-lw.E), 1e-4) << "the Löwdin step still starts near its answer (4.3e-6 measured for HF, H 0.064 bohr)";
}

// THE HELD POINT (V-PES-ISP D3 (i), the solid's rule): a driver re-asking the session's own geometry is answered from the point it holds --
// no build, no SCF, the same energy bit for bit -- and its forces too, asked or not the first time.  A geometry that differs is a new point.
TEST(MoleculeSession, ReAskingTheHeldGeometryIsAnsweredWithoutAnSCF)
{
    size_t rows=0;
    MoleculeSession pes(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::HF, .molecule={.basis="dzvp"}}), Tight(),
                        [&](const SCFIterator::IterationRow&){ ++rows; });
    std::vector<rvec3_t> R=pes.Reference().R;
    auto P0=pes.ConvergeAt(std::nullopt, R); ASSERT_TRUE(P0) << P0.Error().details;
    ASSERT_GT(P0->iterations, 0u);
    const MoleculeCalculation* first=pes.Current();
    const size_t rowsAfterFirst=rows;

    auto again=pes.ConvergeAt(std::nullopt, R, {.forces=true}); ASSERT_TRUE(again) << again.Error().details;
    EXPECT_EQ(again->energy, P0->energy) << "the held point's own energy, bit for bit";
    EXPECT_EQ(again->iterations, 0u) << "no SCF";
    EXPECT_EQ(rows, rowsAfterFirst) << "no iteration was observed";
    EXPECT_EQ(pes.Current(), first) << "the same point, not a rebuilt one";
    ASSERT_TRUE(again->forces);
    EXPECT_EQ(again->forces->size(), R.size());

    R[1].x+=0.02;   // C2v -> Cs is fine: the setup imposes nothing
    auto moved=pes.ConvergeAt(std::nullopt, R); ASSERT_TRUE(moved) << moved.Error().details;
    EXPECT_GT(moved->iterations, 0u) << "a geometry that differs is a new point";
    EXPECT_NE(moved->energy, P0->energy);
}

TEST(MoleculeSession, RefusalsAreOutcomesAndAWrongCountThrows)
{
    // The ANALYTIC (ij|δ_g) Hartree has no fixed-D force yet (its fitter's CanPullbackRepulsion says no), so a forces request is refused BY
    // NAME before any point is built or converged.  (PBE was the refused model until GGA stage 5b gave its XC term a force, lane S
    // 2026-11-27; LDA before that, until lane B 2026-11-22.)
    MoleculeSession pes(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::LDA, .coulomb={.fit=Hamiltonian::CoulombFit::Delta, .solver=Hamiltonian::CoulombSolver::Analytic},
                                                                   .imposeSymmetry=true, .molecule={.basis="dzvp", .engine=BasisSet::Gaussian::Engine::MnD}}), Tight());   // libcint has no point charges
    const std::vector<rvec3_t> R=pes.Reference().R;
    auto F=pes.ConvergeAt(std::nullopt, R, {.forces=true});
    ASSERT_FALSE(F); EXPECT_EQ(F.Error().why, PESFailure::Why::NoGradient);
    EXPECT_NE(F.Error().details.find("MissingdE_dR"), std::string::npos) << F.Error().details;
    EXPECT_EQ(pes.Current(), nullptr) << "refused before any SCF: no point was kept";
    auto S=pes.ConvergeAt(std::nullopt, R, {.stress=true});
    ASSERT_FALSE(S); EXPECT_EQ(S.Error().why, PESFailure::Why::NoGradient) << "a molecule has no cell to strain";

    std::vector<rvec3_t> broken=R; broken[1].x+=0.05; broken[1].y-=0.03;   // one H only: C2v -> Cs
    EXPECT_THROW((void)pes.ConvergeAt(std::nullopt, broken), std::invalid_argument) << "an off-group R on an imposed setup is a wiring defect";

    EXPECT_THROW((void)pes.ConvergeAt(std::nullopt, {R[0]}), std::invalid_argument);
    rmat3_t box; for (size_t i=0;i<3;i++) for (size_t j=0;j<3;j++) box(i,j)= i==j ? 20.0 : 0.0;
    EXPECT_THROW((void)pes.ConvergeAt(box, R), std::invalid_argument) << "a molecule has no cell";
}

// A run that states a smaller group steps through a geometry that breaks the rest of the molecule's symmetry, and finds the energy of the run without symmetry.
TEST(MoleculeSession, AStepMayBreakASymmetryThatTheRunDoesNotImpose)
{
    RunOptions free{.model=Model::HF, .molecule={.basis="dzvp"}}, stated=free;
    MoleculeSession all(MoleculeSetup::Resolve(GetMolecule("H2O"), free), Tight());
    std::vector<rvec3_t> R=all.Reference().R;
    const rvec3_t across=Cross(R[1]-R[0], R[2]-R[0]);
    stated.subgroup=RunOptions::StatedSubgroup{.group="Cs", .z=across, .x={}};   // the molecule's own plane
    MoleculeSession plane(MoleculeSetup::Resolve(GetMolecule("H2O"), stated), Tight());
    ASSERT_TRUE(plane.ConvergeAt(std::nullopt, R));
    R[1]+=0.15*(R[1]-R[0]);                                                       // one bond longer: C2v -> Cs
    const auto a=all.ConvergeAt(std::nullopt, R), p=plane.ConvergeAt(std::nullopt, R);
    ASSERT_TRUE(a); ASSERT_TRUE(p);
    EXPECT_NEAR(p->energy, a->energy, 1e-9);
}

// A FORCES REQUEST on HF (every term has its force): the point carries −dE/dR, at the first point and at a carried step, equal to the
// central difference of the session's own re-converged energies (each a full SCF at MinΔρ/N 1e-9; h = 1e-4 puts the FD's h²/6 |E‴| at
// ≲ 1e-8, so 2e-6, as the facade's force gate).  One H is pulled 0.15 bohr off the stored water so the force is ~1e-1.
TEST(MoleculeSession, AForcesRequestOnHFCarriesTheForceAtEveryPoint)
{
    MoleculeSession pes(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::HF, .molecule={.basis="dzvp"}}), Tight());
    std::vector<rvec3_t> R=pes.Reference().R;
    R[1].y+=0.15;
    for (int point=0;point<2;point++)
    {
        if (point==1) R[2].z-=0.05;   // a carried step
        auto p=pes.ConvergeAt(std::nullopt, R, {.forces=true});
        ASSERT_TRUE(p) << p.Error().details;
        ASSERT_TRUE(p->forces);
        ASSERT_EQ(p->forces->size(), R.size());
        rvec3_t sum(0,0,0); for (const auto& f : *p->forces) sum+=f;
        EXPECT_LT(norm(sum), 1e-8) << "translation invariance";
        const double h=1e-4;
        auto E=[&](double s){ auto Rs=R; Rs[1].y+=s; auto q=pes.ConvergeAt(std::nullopt, Rs); EXPECT_TRUE(q); return q ? q->energy : 0.0; };
        const double fd=(E(h)-E(-h))/(2*h);
        EXPECT_NEAR((*p->forces)[1].y, -fd, 2e-6*std::max(1.0, std::fabs(fd))) << "point " << point;
        EXPECT_GT(std::fabs(fd), 1e-2) << "the force is not trivially small";
    }
}

// A point whose SCF fails is Why::SCF CARRYING the SCF's own failure (the shared SCFFailure, 2026-10-31), so a driver can see
// why and retry with another recipe.
TEST(MoleculeSession, AnSCFFailureIsAnOutcomeCarryingTheSCFsOwnReason)
{
    qchem::BoundedSCF bounded("the failure arm is the subject: one iteration cannot converge water");
    MoleculeSession pes(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::HF, .molecule={.basis="dzvp"}}), {.NMaxIter=1});
    auto F=pes.ConvergeAt(std::nullopt, pes.Reference().R);
    ASSERT_FALSE(F);
    EXPECT_EQ(F.Error().why, PESFailure::Why::SCF);
    ASSERT_TRUE(F.Error().scf.has_value());
    EXPECT_EQ(F.Error().scf->why, SCFFailure::Why::NotConverged);
    EXPECT_EQ(F.Error().scf->iterations, 1u);
    EXPECT_EQ(F.Error().details, F.Error().scf->details);
}

// RUN CONTROL REACHES EVERY POINT (lane G 2026-12-12, OpenWork "Run control" remainder 2).  A front end's control handed to the SESSION is
// handed to each point it builds, before that point's SCF polls it: a save-and-stop posted after the first point ends the second one
// (StoppedByUser, a failed ConvergeAt) and saves its state where the command says.  Before, a session's points polled only the process's
// default (null in production), so rundeck's runctl and the GUI's Stop never reached a relaxation's later points.
TEST(MoleculeSession, ItsRunControlReachesEveryPointItBuilds)
{
    auto control=std::make_shared<QueuedRunControl>();
    MoleculeSession pes(MoleculeSetup::Resolve(GetMolecule("H2O"), {.model=Model::HF, .molecule={.basis="dzvp"}}), Tight());
    pes.Control(control);
    std::vector<rvec3_t> R=pes.Reference().R;
    auto P0=pes.ConvergeAt(std::nullopt, R);
    ASSERT_TRUE(P0) << "nothing posted yet: " << P0.Error().details;
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string saved=scratch.File("molsession_saveandstop.h5");
    control->Post({.kind=RunCommand::Kind::SaveAndStop, .path=saved});
    R[1].x+=0.05;
    CaptureStops stops;
    auto P1=pes.ConvergeAt(std::nullopt, R);
    ASSERT_FALSE(P1) << "the posted save-and-stop must end the second point";
    ASSERT_TRUE(P1.Error().scf.has_value());
    EXPECT_EQ(P1.Error().scf->why, SCFFailure::Why::StoppedByUser) << P1.Error().details;
    EXPECT_TRUE(std::ifstream(saved).good()) << "the point saved its state where the command said: " << saved;
    EXPECT_TRUE(control->Poll().empty()) << "the point drained the queue";
}

// A Coulomb-fit metric with no solve reaches the user as an Outcome naming the policy, never as a throw: two H atoms on top of each other make
// every fit function of one a copy of the other's.
TEST(MoleculeSession, ACoulombFitWithNoSolvableMetricIsARefusalWithAReason)
{
    Molecule h2;
    h2.Insert(Site{.Z=1, .R={0,0,0}});
    h2.Insert(Site{.Z=1, .R={0,0,1e-7}});
    const RunOptions o{.model=Model::LDA, .coulomb={.fit=Hamiltonian::CoulombFit::Auxiliary}, .molecule={.basis="dzvp"}};
    const auto run=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(h2, o));
    ASSERT_FALSE(run);
    std::printf("  %s: %s\n", run.Error().policy.c_str(), run.Error().reason.c_str());
    EXPECT_EQ(run.Error().policy, "CoulombFitMetric");
    EXPECT_NE(run.Error().reason.find("not positive definite"), std::string::npos);
}
