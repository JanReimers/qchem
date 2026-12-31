// Saved periodic SCF states (CK-1; qchem.SolidState + SolidCalculation::SaveState/Restart).
//
// The gates, in the order the design argues them:
//   - an EXACT RESUME reconverges at once to the energy it was saved at (the restored D IS the state);
//   - the file is what the layout says (h5py's reader sees the same): one group per (k,σ) block, f summing
//     to the block's electrons, D = C f C^† exactly;
//   - a WARM-class difference restarts and says what differs; a REFUSE-class one is a failed Outcome built
//     from nothing more than the basis (no SCF paid);
//   - a complex-saved state restarts onto REAL TRIM blocks (D real at a TRIM point) and back.
// Si diamond, GTH SIPP_SR, densityEcut 20 -- the Response kernel gates' cell, on a 2x2x2 mesh so every block
// is TRIM (real by default) and there is more than one block to get in the wrong order.
#include <gtest/gtest.h>
#include <optional>   // std::nullopt: an OFF SCF gate
#include <algorithm>  // std::any_of (the samp/τ column)
#include <cmath>
#include <complex>
#include <cstdint>
#include <filesystem>
#include <map>
#include <utility>
#include <memory>
#include <string>
#include <vector>
import qchem.SolidCalculation;
import qchem.SCFCap;                             // IterationBudget: the convergence PANEL's budget (doc/SCFRobustnessPlan.md §4)
import qchem.SolidState;
import qchem.Lattice_3D;
import qchem.Structure;
import qchem.UnitCell;
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.SCFParams;
import qchem.SCFAccelerator.Factory;   // SCFAccelerators::Type::Ladder (the restart-rung gate)
import qchem.SCFIterator;   // IterationRow (the first-iterate probe)
import qchem.HDF5;
import qchem.StateSink.HDF5;   // H5StateSource: the vendored-scalar gate reads each dataset's written scalar
import qchem.Types;
import qchem.Mesh;   // qcMesh::UnitCellKind (the field-mixer restart gate's XC mesh)
import qchem.RunPolicy;   // RunPolicy::Deviations (the policy-keys gate)
import qchem.RunControl;  // RunControl, RunCommand (the mid-SCF save-and-stop gate)
import qchem.Timing;      // report::Timed / TimingWindow (the timing ledger)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
import qchem.Testing.Scratch;   // ScratchDir: every file a test writes (CleanCode D-TEST-TMP-LEAK)
import qchem.Policy;      // policy::Rows (the RestoredGDMHistory row)
import qchem.Reporting;   // report::Run, GlobalReport
import qchem.SCFState;    // ReadState (the saved GDM history)

using namespace qchem;
namespace {

//! Per PROCESS (ctest runs each case as its own process, in parallel, and the cached saved states are rebuilt in each).

struct SiRun
{
    std::unique_ptr<Lattice_3D>                   lat;
    std::shared_ptr<const BasisSet::Real_BS>      mol;
};
SiRun Si(ivec3_t N, double shift=0.0)   // shift: the second atom's displacement along the diagonal, fractional
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25+shift,0.25+shift,0.25+shift});
    SiRun r;
    r.lat=std::make_unique<Lattice_3D>(cell, N);
    r.mol=std::shared_ptr<const BasisSet::Real_BS>(
        BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::SIPP_SR, &cell,
                                    BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    return r;
}
SCFParams Params()
{
    SCFParams p;
    p.NMaxIter=80; p.MinΔρPerElectron=1e-7; p.MinΔE=1e-10; p.MinΔFD=1e-7; p.MinVirial=std::nullopt; p.MinFD=std::nullopt;
    return p;
}
RunOptions Options(int multiplicity, const std::string& save)
{
    return RunOptions{.Nelec=8, .multiplicity=multiplicity, .spin=multiplicity>=1 ? SpinGroup::Polarized : SpinGroup::UnPolarized, .species={{"Si",4}}, .label="ck1", .saveStateTo=save, .scf=Params(), .solid={.densityEcut=20.0}};
}
//! TEST-ONLY HOOK (tests may cheat): \a o resolved, with every TRIM block COMPLEX when \a complexBlocks -- the ansatz the retired
//! \c forceComplex stated (OpenWork G4, 2026-11-19: no user knob; a run is complex only when it plans a response).  These gates
//! compare the two representations ON PURPOSE (a state saved in one restarts in the other), so they set the setup's one decision,
//! \c SolidSetup::realTRIMBlocks, on a copy.
std::shared_ptr<const SolidSetup> ResolvedSetup(const SiRun& si, const RunOptions& o, bool complexBlocks)
{
    auto s=std::make_shared<SolidSetup>(*SolidSetup::Resolve(*si.lat, si.mol, o));
    if (complexBlocks) s->realTRIMBlocks=false;
    return s;
}

//! One converged-and-saved state per (spin, ansatz), built once for the whole suite.
struct Saved
{
    std::shared_ptr<qchem::testsupport::ScratchDir> dir;   // the state's directory, removed when the cache goes at process exit
    std::string path;
    double      energy=0.0;
    size_t      iterations=0;
};
Saved& SavedState(int multiplicity, bool complexBlocks)
{
    static std::map<std::pair<int,bool>, Saved> cache;
    auto key=std::make_pair(multiplicity, complexBlocks);
    if (auto i=cache.find(key); i!=cache.end()) return i->second;
    Saved s;
    s.dir=std::make_shared<qchem::testsupport::ScratchDir>("SavedState");
    s.path=s.dir->File("ck1_si_m"+std::to_string(multiplicity)+(complexBlocks?"_c":"_r")+".h5");
    SiRun si=Si(ivec3_t(2,2,2));
    auto calc=SolidCalculation::Prepare(ResolvedSetup(si, Options(multiplicity, s.path), complexBlocks)).TakeValue(); (void)calc->Converge();
    auto r=calc->Result();
    EXPECT_TRUE(r) << "the Si reference run must converge";
    if (r) { s.energy=r->Energy(); s.iterations=r->IterationCount(); }
    return cache[key]=s;
}

void ExpectExactResume(int multiplicity, bool complexBlocks)
{
    const Saved& s=SavedState(multiplicity, complexBlocks);
    ASSERT_TRUE(std::filesystem::exists(s.path));
    SiRun si=Si(ivec3_t(2,2,2));
    auto c=SolidCalculation::Restart(s.path, ResolvedSetup(si, Options(multiplicity, ""), complexBlocks), Params());
    ASSERT_TRUE(c) << c.Error().details;
    auto r=(*c)->Result();
    ASSERT_TRUE(r);
    EXPECT_NEAR(r->Energy(), s.energy, 1e-8);
    // The restored density IS the converged one: the SCF only has to confirm it (ΔE needs two iterates).
    EXPECT_LE(r->IterationCount(), 3u) << "the reference run took " << s.iterations;
    EXPECT_LT(r->IterationCount(), s.iterations);
}

TEST(SolidState, ExactResume_UnPol_Real)  {ExpectExactResume(0, false);}
TEST(SolidState, ExactResume_Pol_Complex) {ExpectExactResume(1, true);}

// AN EXACT RESUME OF AN UNCONVERGED STATE ONTO GDM STARTS FROM THE TRUE GRADIENT (OpenWork [G7] "An EXACT RESUME of an unconverged
// state onto the GDM rung starts with a zero gradient", lane A 2026-12-05).  A runctl save-and-stop in mid-SCF -- the recommended way
// to pause a run -- saves D_in; the resume diagonalises F[D_in], so its orbitals' own D is D_out != D_in.  GDM's first Fock was built
// from D_in and read in F[D_in]'s own eigenbasis: a gradient of ZERO by construction (LiCoO2 ball 4: [F,D] 3.7e-14 against a true
// 1.44e-4), the energy floor switched on, no trial could beat it, and 24 line-search builds went before a STALLED mixed step.  The
// claim: the first GDM row's [F,D] is the orbitals' true one -- of the order of the stopped run's last [F,D], never roundoff -- and
// the line search never stalls on the way to the converged answer.  The ExactResume gates above restore CONVERGED states (D_in ~
// D_out), which is why they never saw it.
namespace {
class ScriptedControl : public RunControl
{
public:
    explicit ScriptedControl(std::vector<std::vector<RunCommand>> script) : itsScript(std::move(script)) {}
    std::vector<RunCommand> Poll() override {return itsPolls<itsScript.size() ? itsScript[itsPolls++] : (++itsPolls, std::vector<RunCommand>{});}
private:
    std::vector<std::vector<RunCommand>> itsScript;
    size_t itsPolls=0;
};
} // namespace
// A cold Si k222 run, stopped and saved by runctl at the end of iteration 3 (far from converged); returns its [F,D] per row.
static std::vector<double> SaveStoppedSi(const SiRun& si, const std::string& path)
{
    std::filesystem::remove(path);
    std::vector<double> stoppedFD;
    RunCommand save; save.kind=RunCommand::Kind::SaveAndStop; save.path=path;
    auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(*si.lat, si.mol, Options(0, "")),
                                        [&stoppedFD](const SCFIterator::IterationRow& pr){ stoppedFD.push_back(pr.ValueOf("[F,D]").value()); }).TakeValue();
    calc->Control(std::make_shared<ScriptedControl>(std::vector<std::vector<RunCommand>>{{}, {}, {save}}));
    qchem::SetSCFCapHook([](const std::string&){});   // the stop is the point: it is reported, not a failure here
    auto r=calc->Converge();
    qchem::SetSCFCapHook([](const std::string& what){ ADD_FAILURE() << what; });
    EXPECT_FALSE(r) << "the save-and-stop must stop the run at iteration 3 (pick a slower case if it converged)";
    EXPECT_TRUE(std::filesystem::exists(path));
    return stoppedFD;
}
TEST(SolidState, ExactResume_Unconverged_GDMStartsFromTheTrueGradient)
{
    SiRun si=Si(ivec3_t(2,2,2));
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("ck1_si_stopped.h5");
    const std::vector<double> stoppedFD=SaveStoppedSi(si, path);
    ASSERT_EQ(stoppedFD.size(), 3u);
    RunOptions o=Options(0, "");
    o.accelerator=SCFAccelerators::Type::GDM;
    std::vector<double> FD;
    testing::internal::CaptureStdout();
    auto c=SolidCalculation::Restart(path, SolidSetup::Resolve(*si.lat, si.mol, o), Params(),
                                     [&FD](const SCFIterator::IterationRow& pr){ FD.push_back(pr.ValueOf("[F,D]").value()); });
    const std::string out=testing::internal::GetCapturedStdout();
    std::filesystem::remove(path);
    ASSERT_TRUE(c) << c.Error().details;
    EXPECT_NE(out.find("EXACT RESUME"), std::string::npos) << "the gate is about an exact resume";
    ASSERT_FALSE(FD.empty());
    EXPECT_GT(FD.front(), 1e-3*stoppedFD.back()) << "GDM's first [F,D] is the orbitals' true one, not the zero of F[D_in] in its own eigenbasis";
    EXPECT_EQ(out.find("line search STALLED"), std::string::npos) << "a resume from a true gradient descends";
    auto r=(*c)->Result();
    ASSERT_TRUE(r) << "the resumed GDM run converges";
}

// A STOP IS APPLIED AT THE NEXT BOUNDARY, IN THE SCF AND BETWEEN THE GRID PILOT'S ROUNDS (OpenWork §3H "A queued runctl stop was not
// applied ...", lane A 2026-12-17).  The iterator polls at the end of every iteration but the converged one; the grid pilot's audit and
// rebuild end no iteration, so a stop queued after the run's last iteration waited out the pilot (LiCoO2 PBE+U k222: ~280 s) or, when
// the pilot settled with no re-convergence, was never applied (Si k222 below: the run finished and the command sat in its file).
// MID-SCF: posted while iteration 2 runs (its row), it ends the SCF at iteration 2's end.
TEST(SolidRunControl, AStopQueuedMidSCFAppliesAtTheNextIterationBoundary)
{
    SiRun si=Si(ivec3_t(2,2,2));
    auto control=std::make_shared<QueuedRunControl>();
    size_t rows=0;
    auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(*si.lat, si.mol, Options(0, "")),
                                        [&](const SCFIterator::IterationRow& row)
                                        {
                                            ++rows;
                                            if (row.iteration==2) {RunCommand c; c.kind=RunCommand::Kind::Stop; control->Post(c);}
                                        }).TakeValue();
    calc->Control(control);
    qchem::SetSCFCapHook([](const std::string&){});   // the stop is the point: it is reported, not a failure here
    auto r=calc->Converge();
    qchem::SetSCFCapHook([](const std::string& what){ ADD_FAILURE() << what; });
    ASSERT_FALSE(r) << "the stop posted in iteration 2 must end the run (pick a slower case if it converged first)";
    EXPECT_EQ(r.Error().why, SCFFailure::Why::StoppedByUser);
    EXPECT_EQ(rows, 2u) << "applied at the end of the iteration it was queued in, not later";
    EXPECT_NE(r.Error().details.find("at the end of SCF iteration 2"), std::string::npos) << r.Error().details;
}
// AFTER THE LAST ITERATION: the cold run's SCF polls once per iteration but the converged one; the next poll is the grid pilot's first
// boundary (before its round-0 audit).  A control that answers stop there must stop the run there.
TEST(SolidRunControl, AStopQueuedAfterTheLastIterationAppliesBetweenTheGridPilotsRounds)
{
    SiRun si=Si(ivec3_t(2,2,2));
    size_t iterations=0;
    {
        auto free=SolidCalculation::Prepare(SolidSetup::Resolve(*si.lat, si.mol, Options(0, "")),
                                            [&](const SCFIterator::IterationRow&){ ++iterations; }).TakeValue();
        testing::internal::CaptureStdout();
        auto r=free->Converge();
        const std::string out=testing::internal::GetCapturedStdout();
        ASSERT_TRUE(r) << "the uncontrolled twin converges";
        ASSERT_NE(out.find("raster pilot] sizing"), std::string::npos) << "the gate needs a run whose grid pilot runs";
    }
    ASSERT_GE(iterations, 2u);
    std::vector<std::vector<RunCommand>> script(iterations-1);   // the SCF's polls: nothing
    RunCommand stop; stop.kind=RunCommand::Kind::Stop;
    script.push_back({stop});                                     // the first poll after the converged iteration: the pilot's
    size_t rows=0;
    auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(*si.lat, si.mol, Options(0, "")),
                                        [&](const SCFIterator::IterationRow&){ ++rows; }).TakeValue();
    calc->Control(std::make_shared<ScriptedControl>(script));
    qchem::SetSCFCapHook([](const std::string&){});
    testing::internal::CaptureStdout();
    auto r=calc->Converge();
    const std::string out=testing::internal::GetCapturedStdout();
    qchem::SetSCFCapHook([](const std::string& what){ ADD_FAILURE() << what; });
    EXPECT_EQ(rows, iterations) << "the controlled run's SCF is its twin's, iteration for iteration";
    ASSERT_FALSE(r) << "the stop queued after the last iteration was not applied: the run finished\n" << out;
    EXPECT_EQ(r.Error().why, SCFFailure::Why::StoppedByUser);
    EXPECT_NE(r.Error().details.find("between the grid pilot's rounds (round 0, before its audit)"), std::string::npos) << r.Error().details;
    EXPECT_EQ(out.find("raster pilot] round 0"), std::string::npos) << "the stop came before the round's audit, so no audit ran";
}

// A GDM STEP BUILDS EACH DENSITY ONCE (OpenWork [G7] "GDM below the energy floor converges LINEARLY", lane A 2026-12-07; lane S priced a
// GDM iteration at 4.7 DIIS ones on LiCoO2, nearly all of it density builds).  Two of a step's builds were the SAME density again: the
// row's energy, at the point the line search committed, which is its last trial when the search ends there, and the next step's E(t = 0),
// which is that row's energy under the same held fill.  So the row READS the last trial's refresh (tHamiltonian::Read) and the next
// E(0) is carried (SCFIterator::itsHeldE0).  MEASURED on the Si Dispersion deck: a floor step 12 -> 8 collocations, an E-path step
// that accepts its first trial 8 -> 4.  The claim, from the ledger: some rows' energies are reads, and fewer rows than not build their
// energy afresh (each did, before).  And a step whose committed density was a floor trial's, refreshed over the basis, BUILDS ITS FOCK
// FROM THAT REFRESH (a Read; tSCFWaveFunction::BuildFockAndComputeSteps(tHamiltonianAt), user ruling 2026-12-07): fewer eager refreshes
// than rows (each row had one, before; measured 16 of 19).
// ITS ROW COUNT VARIES WITH THE THREAD COUNT, BY DESIGN (controller 2026-12-16; CleanCode [G9] D-THREAD-VARIANT-COUNT): gated on [F,D] 1e-10
// alone, the run spends its last steps BELOW the energy's roundoff floor, where the line search's path is set by the last bits of a threaded
// sum -- 25 / 22 / 18 rows at 1 / 4 / all threads (each repeatable, main the same).  So it asserts NO count, only the read-vs-build
// structure, which holds on any path.
TEST(SolidState, GDMResumeReadsTheRowEnergyItsLineSearchJustBuilt)
{
    SiRun si=Si(ivec3_t(2,2,2));
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("ck1_si_stopped_gdmreads.h5");
    const std::vector<double> stoppedFD=SaveStoppedSi(si, path);
    ASSERT_EQ(stoppedFD.size(), 3u);
    RunOptions o=Options(0, "");
    o.accelerator=SCFAccelerators::Type::GDM;
    // Gated on [F,D] alone, tight: the run then takes several steps below the energy floor, where the line search's trials refresh over
    // the basis and the next step's Fock can be a read (the default gates stop it on the handoff row, before any floor step commits).
    SCFParams p=Params();
    p.MinΔρPerElectron=std::nullopt; p.MinΔE=std::nullopt; p.MinΔFD=std::nullopt; p.MinFD=2e-11;
    size_t rows=0;
    qchem::report::TimingWindow w("GDM resume", false);
    auto c=SolidCalculation::Restart(path, SolidSetup::Resolve(*si.lat, si.mol, o), p,
                                     [&rows](const SCFIterator::IterationRow&){ ++rows; });
    std::filesystem::remove(path);
    ASSERT_TRUE(c) << c.Error().details;
    ASSERT_TRUE((*c)->Result()) << "the resumed GDM run converges";
    const auto b=w.Breakdown();   // keyed by bucket name: {seconds, calls, ...}
    auto calls=[&b](const std::string& bucket) -> size_t { return b.contains(bucket) ? b.at(bucket).at("calls").get<size_t>() : 0u; };
    const size_t reads=calls("scf: total energy, read at the last refresh (all terms)"), fresh=calls("scf: total energy (all terms)");
    std::printf("[gdm reads] %zu rows: %zu row energies read at the last trial's refresh, %zu built afresh (the final E included)\n", rows, reads, fresh);
    const size_t eager=calls("scf: eager refresh (density-derived, k-independent)"), trials=calls("scf: line-search [F,D] trial refresh (density-derived, k-independent)");
    std::printf("[gdm reads] step Fock: %zu eager refreshes, %zu [F,D] trial refreshes\n", eager, trials);
    EXPECT_GT(trials, 0u) << "no floor step: the gate no longer reaches the path whose Fock it is about";
    EXPECT_LT(eager, rows) << "every step refreshed its Fock: a floor step's last trial refresh (over the basis) is not being read";
    EXPECT_GT(reads, 0u) << "a commit at the last trial reads that trial's refresh";
    EXPECT_LT(fresh, rows) << "every row built its energy afresh: the line search's last refresh is not being read";
}

// AN EXACT RESUME'S FIRST ROW READS AN HONEST [F,D] (OpenWork [G7], lane S's finding on LiCoO2 r007, lane A 2026-12-06).  The fixed-point
// twin of the gate above: the saved D_in drives the first Fock and the restored orbitals diagonalise F[D_in] itself, so the accelerator
// read that F in its own eigenbasis -- roundoff by construction -- and a run gated on [F,D] alone printed "CONVERGED iters=1" without
// moving (Si_off Gamma: saved at 4.3e-8, gate 1e-11, read 9.1e-15).  The claim: row 1's [F,D] is the output's own, of the order of the
// stopped run's, and the resume ITERATES to its gate.  Every other gate is off, so nothing but [F,D] can stop it.
TEST(SolidState, ExactResume_Unconverged_FixedPointFirstRowIsNotRoundoff)
{
    SiRun si=Si(ivec3_t(2,2,2));
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("ck1_si_stopped_fp.h5");
    const std::vector<double> stoppedFD=SaveStoppedSi(si, path);
    ASSERT_EQ(stoppedFD.size(), 3u);
    // Null: the fixed-point driver with nothing between the Fock and the next orbitals.  DIIS: the accelerator's own row-1 error is
    // the same roundoff, and an entry at ~1e-14 would carry every later extrapolation's weight (SCFAccelerator::SeedRow; lane B review).
    for (auto acc : {SCFAccelerators::Type::Null, SCFAccelerators::Type::DIIS})
    {
        SCOPED_TRACE(acc==SCFAccelerators::Type::Null ? "Null" : "DIIS");
        RunOptions o=Options(0, "");
        o.accelerator=acc;   // fixed-point steps: no line search rebuilds the Fock
        SCFParams p=Params();
        p.MinΔρPerElectron=std::nullopt; p.MinΔE=std::nullopt; p.MinΔFD=std::nullopt; p.MinFD=2e-10;
        std::vector<double> FD;
        std::vector<std::optional<double>> depth;   // the DIIS history behind each extrapolated row (absent when the row was not extrapolated)
        testing::internal::CaptureStdout();
        auto c=SolidCalculation::Restart(path, SolidSetup::Resolve(*si.lat, si.mol, o), p,
                                         [&FD,&depth](const SCFIterator::IterationRow& pr)
                                         { FD.push_back(pr.ValueOf("[F,D]").value()); depth.push_back(pr.ValueOf("accel")); });
        const std::string out=testing::internal::GetCapturedStdout();
        ASSERT_TRUE(c) << c.Error().details;
        EXPECT_NE(out.find("EXACT RESUME"), std::string::npos) << "the gate is about an exact resume";
        ASSERT_FALSE(FD.empty());
        EXPECT_GT(FD.front(), 1e-3*stoppedFD.back()) << "row 1's [F,D] is the output's own, not F[D_in] read in its own eigenbasis";
        EXPECT_GT(FD.size(), 1u) << "a state stopped at [F,D] " << stoppedFD.back() << " cannot meet a 1e-9 gate without iterating";
        auto r=(*c)->Result();
        ASSERT_TRUE(r) << "the resume reaches its gate honestly";
        EXPECT_LT(FD.back(), 1e-9);
        // SeedRow's teeth: row 1 is never a DIIS entry, so row k extrapolates over at most k-1 entries (row k's own is appended first).
        size_t extrapolated=0;
        for (size_t k=1; k<=depth.size(); k++)
            if (depth[k-1]) { ++extrapolated; EXPECT_LE(*depth[k-1], double(k-1)) << "row " << k << ": row 1's roundoff error is in the history"; }
        if (acc==SCFAccelerators::Type::DIIS) EXPECT_GT(extrapolated, 0u) << "the DIIS arm must extrapolate to gate SeedRow";
        std::cout << "[exact resume gate] " << (acc==SCFAccelerators::Type::Null ? "Null" : "DIIS") << ": " << FD.size() << " rows" << std::endl;
    }
    std::filesystem::remove(path);
}

// A state SIZED FOR ITS TARGET carries the density ball with its rasters: the auto ball is pilot-sized (the ball ladder doubles
// cutoffFactor), and adopting the saved rasters skips the pilot, so a resume that kept the setup's own starting ball would walk to that
// ball's fixed point (the MnO +U vendored twin, 2026-11-03: saved at cutoffFactor 4, resumed at 2, 150 uHa off).  Here the saved run's
// ball is simply larger than the resume's default; the resume must land on the SAVED fixed point.
TEST(SolidState, ASizedStateResumesOnItsOwnDensityBall)
{
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("ck1_si_ball4.h5");
    SiRun si=Si(ivec3_t(1,1,1));
    RunOptions o{.Nelec=8, .multiplicity=0, .species={{"Si",4}}, .label="ck1", .saveStateTo=path, .solid={.cutoffFactor=4.0}};
    o.scf=Params(); auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(*si.lat, si.mol, o)).TakeValue(); (void)calc->Converge();
    auto r0=calc->Result();
    ASSERT_TRUE(r0);
    o.solid.cutoffFactor.reset(); o.saveStateTo="";   // the resume's setup starts on the DEFAULT ball (kSolidDefaultCutoffFactor)
    ASSERT_NE(kSolidDefaultCutoffFactor, 4.0);
    std::vector<double> E;
    auto c=SolidCalculation::Restart(path, SolidSetup::Resolve(*si.lat, si.mol, o), Params(),
                                     [&E](const SCFIterator::IterationRow& p){ E.push_back(p.eb.GetTotalEnergy()); });
    ASSERT_TRUE(c) << c.Error().details;
    auto r=(*c)->Result();
    ASSERT_TRUE(r);
    // The FIRST iterate is the claim (CLAUDE.md: pin a restart's first iterate): on the default ball it would sit more than 1e-5 Ha away (cutoffFactor 4 vs 8 alone is 1.3e-5 here).  The iteration
    // COUNT is not -- this state is saved at drho 9.5e-8 beside a 1e-7 gate, and GDM spends a few steps confirming it (measured 7).
    ASSERT_FALSE(E.empty());
    EXPECT_NEAR(E.front(),   r0->Energy(), 1e-9) << "the resume's first iterate left the saved ball's fixed point";
    EXPECT_NEAR(r->Energy(), r0->Energy(), 1e-8);
}

TEST(SolidState, FileLayoutIsWhatTheDocSays)
{
    const Saved& s=SavedState(0, false);
    auto o=H5::File::Open(s.path);
    ASSERT_TRUE(o) << o.Error();
    H5::File f=o.TakeValue();
    EXPECT_EQ(f.AttrString("format"), "qchem-state 2.2");   // 2.1 (2026-12-23): + the optional /gdmHistory; 2.2 (2026-12-24): no S
    EXPECT_EQ(f.AttrString("kind"),   "solid");
    EXPECT_EQ(f.AttrInt("converged"), 1);
    EXPECT_TRUE(std::isfinite(f.AttrReal("densityChange"))) << "1.1: the residual the state was saved at";
    EXPECT_NEAR(f.AttrReal("energy"), s.energy, 1e-12);
    H5::Group blocks=f.OpenGroup("blocks");
    ASSERT_EQ(blocks.Children().size(), 8u);                        // 2x2x2, unpolarized, nothing folded
    double wsum=0.0;
    for (size_t b=0;b<8;b++)
    {
        H5::Group g=blocks.OpenGroup(std::to_string(b));
        const size_t n=size_t(g.AttrInt("n")), nmo=size_t(g.AttrInt("nmo"));
        EXPECT_EQ(g.AttrInt("real"), 1) << "every 2x2x2 block is TRIM, so real by default";
        EXPECT_FALSE(g.IsComplex("D"));
        EXPECT_FALSE(g.Has("S")) << "2.2: the overlap is the basis's own, recomputed by the restoring run, never saved";
        const std::vector<double> D=g.ReadReal("D"), C=g.ReadReal("C"), fv=g.ReadReal("f");
        ASSERT_EQ(C.size(), n*nmo);
        double ne=0.0;
        for (double x : fv) ne+=x;
        EXPECT_NEAR(ne, 8.0, 1e-8) << "block " << b << ": f is the PHYSICAL occupation (unweighted)";
        // D == C f C^T, element by element (the writer's own definition, checked from the file side).
        double dmax=0.0;
        for (size_t a=0;a<n;a++)
            for (size_t c=0;c<n;c++)
            {
                double x=0.0;
                for (size_t i=0;i<nmo;i++) x+=C[a*nmo+i]*fv[i]*C[c*nmo+i];
                dmax=qchem::NanMax(dmax, std::fabs(x-D[a*n+c]));
            }
        EXPECT_LT(dmax, 1e-12);
        wsum+=g.AttrReal("weight");
    }
    EXPECT_NEAR(wsum, 1.0, 1e-12);
    H5::Group refuse=f.OpenGroup("fingerprint").OpenGroup("refuse");
    EXPECT_TRUE(refuse.Has("basis.exponents"));
    EXPECT_EQ(refuse.ReadReal("structure.cell").size(), 9u);
    EXPECT_EQ(refuse.ReadReal("lattice.kMesh"), (std::vector<double>{2,2,2})) << "the lattice's own Nx, Ny, Nz";
}

TEST(SolidState, WarmClassDifferencesRestartAndAreNamed)
{
    auto st=ReadSolidState(SavedState(0, false).path);
    ASSERT_TRUE(st) << st.Error().details;
    StateFingerprint now=st->fingerprint;
    auto same=CompareSolidFingerprints(st->fingerprint, now);
    ASSERT_TRUE(same);
    EXPECT_TRUE(same->empty()) << "a state compared with itself is an EXACT resume";
    now.warmNum["scf.kT"]={0.01};
    now.warmNum["hubbard.U"]={0.147};
    auto warm=CompareSolidFingerprints(st->fingerprint, now);
    ASSERT_TRUE(warm);
    ASSERT_EQ(warm->size(), 2u);
    EXPECT_NE((*warm)[0].find("hubbard.U"), std::string::npos);
    EXPECT_NE((*warm)[1].find("scf.kT"), std::string::npos);
    now.refuseNum["structure.cell"][0]+=0.01;
    now.refuseStr["pp.set"]="some-other-family";
    auto refused=CompareSolidFingerprints(st->fingerprint, now);
    ASSERT_FALSE(refused);
    EXPECT_EQ(refused.Error().why, RestartRefusal::Why::Mismatch);
    EXPECT_NE(refused.Error().details.find("structure.cell"), std::string::npos);
    EXPECT_NE(refused.Error().details.find("pp.set"), std::string::npos);
}

// C4 step 5: the functional and the atom positions are WARM (an LDA->PBE restart, a geometry step), and a moved atom is
// reported as ONE line that says how far.
TEST(SolidState, AFunctionalChangeAndAMovedAtomAreWarmAndSayHowFar)
{
    auto st=ReadSolidState(SavedState(0, false).path);
    ASSERT_TRUE(st) << st.Error().details;
    StateFingerprint now=st->fingerprint;
    now.warmStr["functional"]="PBE";
    now.warmNum["structure.positions"][0]+=0.03;
    now.warmNum["structure.positions"][1]+=0.04;
    now.warmNum["basis.shellCenters"][0]+=0.03;
    auto warm=CompareSolidFingerprints(st->fingerprint, now);
    ASSERT_TRUE(warm) << warm.Error().details;
    ASSERT_EQ(warm->size(), 2u);
    EXPECT_NE((*warm)[0].find("functional"), std::string::npos);
    EXPECT_NE((*warm)[1].find("max displacement 0.05"), std::string::npos) << (*warm)[1];
}

// ...and a state written under the OLD schema (functional, positions and LMultiplet centres filed under REFUSE, no pp.set) still loads.
TEST(SolidState, AStateFromBeforeStep5StillLoads)
{
    auto st=ReadSolidState(SavedState(0, false).path);
    ASSERT_TRUE(st) << st.Error().details;
    StateFingerprint old=st->fingerprint;
    for (const char* k : {"structure.positions","basis.shellCenters"}) { old.refuseNum[k]=old.warmNum.at(k); old.warmNum.erase(k); }
    old.refuseStr["functional"]=old.warmStr.at("functional"); old.warmStr.erase("functional");
    old.refuseStr.erase("pp.set");
    ASSERT_EQ(old.refuseNum.erase("lattice.kMesh"), 1u) << "written since 2026-12-25";
    auto same=CompareSolidFingerprints(old, st->fingerprint);
    ASSERT_TRUE(same) << same.Error().details;
    EXPECT_TRUE(same->empty()) << "an old file against the same run is an EXACT resume";
}

// Gap 2 (2026-10-30): the numerics that move the ground state are recorded WARM -- and a state from before them is still an
// exact resume (none of them compared), while a state that HAS them is held to them.
TEST(SolidState, TheNumericsKeysAreWarmAndAnOlderStateIsStillExact)
{
    auto st=ReadSolidState(SavedState(0, false).path);
    ASSERT_TRUE(st) << st.Error().details;
    const StateFingerprint& fp=st->fingerprint;
    EXPECT_EQ(fp.warmStr.at("xc.fit"), "PlaneWave") << "Auto on a uniform mesh resolves to the plane-wave fit";
    EXPECT_EQ(fp.warmStr.at("grids.raster"), BallRastersLabel);
    for (const char* k : {"grids.ladderFactor","gpw.vlocEps","gpw.screenEps","gpw.relCutoff","gpw.mgridEcuts"})
        EXPECT_TRUE(fp.warmNum.count(k)) << k;
    EXPECT_FALSE(fp.warmNum.count("grids.beckeEps")) << "no Becke mesh, no Becke eps";

    StateFingerprint old=fp;
    old.warmStr.erase("xc.fit"); old.warmStr.erase("grids.raster"); old.warmNum.erase("grids.ladderFactor");
    std::erase_if(old.warmNum, [](const auto& e){ return e.first.rfind("gpw.",0)==0; });
    auto same=CompareSolidFingerprints(old, fp);
    ASSERT_TRUE(same) << same.Error().details;
    EXPECT_TRUE(same->empty()) << "a state written before the numerics keys is an EXACT resume of the same run";

    EXPECT_TRUE(fp.warmNum.count("gpw.rungGateC"));
    StateFingerprint noGate=fp;
    noGate.warmNum.erase("gpw.rungGateC");
    auto gateDefault=CompareSolidFingerprints(noGate, fp);
    ASSERT_TRUE(gateDefault) << gateDefault.Error().details;
    EXPECT_TRUE(gateDefault->empty()) << "a state with no gpw.rungGateC was built on the default: an EXACT resume of a default run";
    StateFingerprint stated=fp;
    stated.warmNum["gpw.rungGateC"]={6.0};
    auto gateMoved=CompareSolidFingerprints(noGate, stated);
    ASSERT_TRUE(gateMoved) << gateMoved.Error().details;
    EXPECT_FALSE(gateMoved->empty()) << "...and differs from a run stating another C";
    EXPECT_TRUE(fp.warmNum.count("gpw.relCutoffSafety"));
    StateFingerprint noSafety=fp;
    noSafety.warmNum.erase("gpw.relCutoffSafety");
    auto safetyDefault=CompareSolidFingerprints(noSafety, fp);
    ASSERT_TRUE(safetyDefault) << safetyDefault.Error().details;
    EXPECT_TRUE(safetyDefault->empty()) << "a state with no gpw.relCutoffSafety was built on the evaluator's old constant, the default";

    StateFingerprint oldName=fp;
    oldName.warmStr["grids.raster"]="BallOnly";
    auto alias=CompareSolidFingerprints(oldName, fp);
    ASSERT_TRUE(alias) << alias.Error().details;
    EXPECT_TRUE(alias->empty()) << "a state that says BallOnly is the same run: an EXACT resume";

    StateFingerprint now=fp;
    now.warmStr["xc.fit"]="Delta";
    now.warmNum["gpw.screenEps"]={1e-12};
    auto warm=CompareSolidFingerprints(fp, now);
    ASSERT_TRUE(warm) << warm.Error().details;
    ASSERT_EQ(warm->size(), 2u);
    // Gap 3: each line says what the difference MEANS, not only the two values.
    EXPECT_NE((*warm)[0].find("gpw.screenEps"), std::string::npos);
    EXPECT_NE((*warm)[0].find("GPW numerical tolerance changed"), std::string::npos) << (*warm)[0];
    EXPECT_NE((*warm)[1].find("saved 'PlaneWave', now 'Delta'"), std::string::npos) << (*warm)[1];
    EXPECT_NE((*warm)[1].find("v_xc fit basis changed: the converged ground state moves"), std::string::npos) << (*warm)[1];
}

// The run POLICY (2026-10-30): every route that moves the converged state is recorded WARM, one key per route; the mixing basis
// and the imposition PERMISSION are not (they move nothing the state is).  A state from before the keys is still exact.
TEST(SolidState, ThePolicyRoutesAreWarmAndAnOlderStateIsStillExact)
{
    auto st=ReadSolidState(SavedState(0, false).path);
    ASSERT_TRUE(st) << st.Error().details;
    const StateFingerprint& fp=st->fingerprint;
    for (const Deviation& d : RunPolicy().Deviations())
    {
        auto it=fp.warmStr.find(d.knob);
        if (!d.movesState) { EXPECT_TRUE(it==fp.warmStr.end()) << d.knob << " moves no state, so it is not recorded"; continue; }
        ASSERT_TRUE(it!=fp.warmStr.end()) << d.knob;
        EXPECT_EQ(it->second, d.value ? "on" : "off") << d.knob << ": the fixture runs the default policy";
    }

    StateFingerprint old=fp;
    std::erase_if(old.warmStr, [](const auto& e){ return e.first.rfind("policy.",0)==0; });
    auto same=CompareSolidFingerprints(old, fp);
    ASSERT_TRUE(same) << same.Error().details;
    EXPECT_TRUE(same->empty()) << "a state written before the policy keys is an EXACT resume of the same run";

    StateFingerprint now=fp;
    now.warmStr.at("policy.xcFromDM")="on";
    auto warm=CompareSolidFingerprints(fp, now);
    ASSERT_TRUE(warm) << warm.Error().details;
    ASSERT_EQ(warm->size(), 1u);
    EXPECT_NE((*warm)[0].find("policy.xcFromDM: saved 'off', now 'on' -- a declared CP2K-deviation route changed the Hamiltonian"),
              std::string::npos) << (*warm)[0];
}

// A restart ACROSS one of the new keys (the multigrid ladder) is a warm start that says so, and converges to the new run's answer.
// (The raster was the first choice: AliasFree on this cell costs ~230 s, far over a unit test's budget.)
TEST(SolidState, ARestartAcrossTheLadderPrintsItsLineAndConverges)
{
    const Saved& s=SavedState(0, false);
    SiRun si=Si(ivec3_t(2,2,2));
    RunOptions o=Options(0, "");
    o.solid.ladderFactor=3.0;
    testing::internal::CaptureStdout();
    auto c=SolidCalculation::Restart(s.path, SolidSetup::Resolve(*si.lat, si.mol, o), Params());
    const std::string out=testing::internal::GetCapturedStdout();
    ASSERT_TRUE(c) << c.Error().details;
    EXPECT_NE(out.find("WARM START"), std::string::npos);
    EXPECT_NE(out.find("differs: grids.ladderFactor: saved [4], now [3] -- the multigrid ladder changed"), std::string::npos) << out;
    EXPECT_NE(out.find("saved at Δρ"), std::string::npos) << "the saved state's own residual is reported";
    auto r=(*c)->Result();
    ASSERT_TRUE(r);
    EXPECT_NEAR(r->Energy(), s.energy, 1e-3) << "the ladder moves the answer only slightly";
}

//! The same state as the format-1.0 writer made it: every attribute, group and dataset EXCEPT the 1.1 fields and the 2.0 ones (kind,
//! the block irrep labels and overlaps), stamped "qchem-solid-state 1".  Built by copying, so the test needs no 1.0 writer kept
//! alive in the library.
void CopyAsFormat10(const H5::Group& from, H5::Group& to, bool root)
{
    for (const std::string& a : from.AttrNames())
    {
        if (root && (a=="densityChange" || a=="kind")) continue;
        if (a=="irrep" || a=="blocks.irrep") continue;   // 2.0: a block's label, and the fingerprint's list of them
        if (root && a=="format") { to.SetAttr("format", "qchem-solid-state 1"); continue; }
        if (from.AttrIsString(a)) { to.SetAttr(a, from.AttrString(a)); continue; }
        const double x=from.AttrReal(a);
        if (std::isfinite(x) && x==std::floor(x) && std::fabs(x)<1e15) to.SetAttr(a, std::int64_t(x)); else to.SetAttr(a, x);
    }
    for (const std::string& c : from.Children())
    {
        bool isGroup=true;   // the wrapper has no "is a group" ask: a dataset refuses OpenGroup
        try { (void)from.OpenGroup(c); } catch (...) { isGroup=false; }
        if (isGroup) { H5::Group g=to.CreateGroup(c); CopyAsFormat10(from.OpenGroup(c), g, false); continue; }
        if (c=="S") continue;                            // 2.0: the block overlap
        if (from.IsComplex(c)) to.Write(c, from.ReadComplex(c), from.Shape(c));
        else                   to.Write(c, from.ReadReal(c),    from.Shape(c));
    }
}

// V-FACADE-STATE (2026-11-09): the VENDORED solid 1.x states (decks/states/, written by the old WriteSolidState) read through the
// shared 2.0 reader as kind "solid": every block's k arrives as its "k" extra, a 1.x block has no irrep label, and the fingerprint still lists one entry per block.
TEST(SolidState, AVendoredFormat1StateReadsThroughTheSharedReader)
{
    const std::string path=std::string(DECKS_DIR)+"/states/MnO_AFM2_VA_sph_Shub_U0.h5";   // a 1.x file (r015 was, until its 2026-12-11 refresh)
    auto st=ReadState(path);
    ASSERT_TRUE(st) << st.Error().details;
    EXPECT_EQ(st->kind, "solid");
    ASSERT_FALSE(st->blocks.empty());
    for (const SavedBlock& b : st->blocks)
    {
        ASSERT_EQ(b.extras.count("k"), 1u);
        EXPECT_EQ(b.extras.at("k").size(), 3u);
        EXPECT_TRUE(b.irrep.empty()) << "1.x recorded no irrep labels";
        EXPECT_EQ(b.D.rows(), b.D.columns());
    }
    ASSERT_EQ(st->fingerprint.refuseNum.count("blocks.n"), 1u);
    EXPECT_EQ(st->fingerprint.refuseNum.at("blocks.n").size(), st->blocks.size());
    EXPECT_EQ(st->fingerprint.refuseStr.count("blocks.irrep"), 0u) << "the migration supplies it on comparison";
    auto solid=ReadSolidState(path);
    EXPECT_TRUE(solid);
}

// THE quadratureMesh RENAME (user 2026-12-07, "yes rename it, quadratureMesh is fine"): every VENDORED state (decks/states/, never
// refreshed by a rename) names the run's mesh by its OLD fingerprint key, grids.xcMesh.  The reader moves it to grids.mesh, so the state
// compares as a new one would and restores (the periodic tier's resumed anchors restore these files end to end).
TEST(SolidState, AVendoredStatesOldMeshKeyReadsAsTheNewOne)
{
    size_t files=0, moved=0;
    for (const auto& e : std::filesystem::directory_iterator(std::string(DECKS_DIR)+"/states"))
    {
        if (e.path().extension()!=".h5") continue;
        files++;
        auto st=ReadState(e.path().string());
        ASSERT_TRUE(st) << e.path() << ": " << st.Error().details;
        const auto& fp=st->fingerprint;
        EXPECT_EQ(fp.warmStr.count("grids.xcMesh")+fp.warmNum.count("grids.xcMesh"), 0u) << e.path() << ": the old key survived the read";
        moved+=fp.warmStr.count("grids.mesh")+fp.warmNum.count("grids.mesh");
    }
    EXPECT_GT(files, 0u) << "no vendored state found under " << DECKS_DIR;
    EXPECT_GT(moved, 0u) << "the vendored states carry grids.xcMesh: the reader's translation has something to translate";
}

// D-STATE-SCHEMA (CleanCode): a minor version only ADDS optional fields, so a state written BEFORE one (format 1.0, no
// densityChange) still reads and restores, and the restart says the field was not recorded.
TEST(SolidState, AFormat10StateStillRestores)
{
    const Saved& s=SavedState(0, false);
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string old=scratch.File("ck1_si_format10.h5");
    {
        auto o=H5::File::Open(s.path);
        ASSERT_TRUE(o) << o.Error();
        H5::File from=o.TakeValue();
        H5::File to=H5::File::Create(old);
        CopyAsFormat10(from, to, true);
    }
    auto st=ReadSolidState(old);
    ASSERT_TRUE(st) << st.Error().details;
    EXPECT_FALSE(st->summary.densityChange) << "absent in 1.0 = not recorded";
    SiRun si=Si(ivec3_t(2,2,2));
    testing::internal::CaptureStdout();
    auto c=SolidCalculation::Restart(old, SolidSetup::Resolve(*si.lat, si.mol, Options(0, "")), Params());
    const std::string out=testing::internal::GetCapturedStdout();
    ASSERT_TRUE(c) << c.Error().details;
    EXPECT_NE(out.find("EXACT RESUME"), std::string::npos) << out;
    EXPECT_NE(out.find("saved residual not recorded (a format-1.0 state"), std::string::npos) << out;
    auto r=(*c)->Result();
    ASSERT_TRUE(r);
    EXPECT_NEAR(r->Energy(), s.energy, 1e-8);
    EXPECT_LE(r->IterationCount(), 3u);
    std::filesystem::remove(old);
}

TEST(SolidState, WarmStart_OtherGrid_StartsAtTheAnswer)
{
    // Grid continuation across processes: the same orbital basis on a finer density grid.  THE CLAIM IS WHERE THE
    // SCF STARTS, not how many iterations it takes: measured 2026-09-28, the warm start's FIRST iterate is 2e-10
    // Ha from the converged Ecut=30 energy (a fresh IonicSAD start: 6.5e-4), yet it still takes 9 iterations to
    // the fresh run's 8 -- the recipe's near-convergence tail (rho_mix halves to 0.5/0.4 and DIIS resets on
    // 1e-12 energy noise), a property of the accelerator, not of the restart.
    const Saved& s=SavedState(0, false);
    SiRun si=Si(ivec3_t(2,2,2));
    RunOptions o=Options(0, "");
    o.solid.densityEcut=30.0;
    std::vector<double> E;
    auto c=SolidCalculation::Restart(s.path, SolidSetup::Resolve(*si.lat, si.mol, o), Params(),
                                     [&E](const SCFIterator::IterationRow& p){ E.push_back(p.eb.GetTotalEnergy()); });
    ASSERT_TRUE(c) << c.Error().details;
    auto r=(*c)->Result();
    ASSERT_TRUE(r);
    ASSERT_FALSE(E.empty());
    EXPECT_NEAR(r->Energy(), s.energy, 1e-3) << "a finer grid moves E a little, not a lot";
    EXPECT_NEAR(E.front(), r->Energy(), 1e-8) << "the first iterate on the new grid is already the answer";
}

// THE SAVED GDM HISTORY ON A SOLID (OpenWork [G7], user rulings 2026-12-23 "Grid + small moves" and 2026-12-24 "Yes, use L-BFGS"):
// Si k222 saved by a cold Ladder run (its GDM rung on L-BFGS, the cold recipe) at densityEcut 20, restored at 30 on the DEFAULT direction.
// The state carries the pairs (format 2.1), policy RestoredGDMHistory KEEPS them (a grid change), so the restored stage runs L-BFGS
// starting with that curvature (policy row StageGDMDirection says so).  Measured (lane A 2026-12-23): unpolarized PR-CG 4, L-BFGS without the history 6, with it 3; polarized (16 blocks, one
// Joint space) PR-CG 4, without 4, with 3.  The budgets are the measured runs, polarized held at PR-CG's 4.
TEST(SolidState, AGridRestoreOnLBFGSStartsFromTheSavedGDMHistory)
{
    qchem::testsupport::ScratchDir scratch("GDMHistory");
    SiRun si=Si(ivec3_t(2,2,2));
    struct Case { const char* name; int multiplicity; size_t budget; };
    for (const Case& c : {Case{"Si unpolarized", 0, 3u}, Case{"Si polarized", 1, 4u}})
    {
        const std::string file=scratch.File(std::string("si_m")+std::to_string(c.multiplicity)+".h5");
        RunOptions o=Options(c.multiplicity, file);
        o.accelerator=SCFAccelerators::Type::Ladder;
        { auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(*si.lat, si.mol, o)).TakeValue(); ASSERT_TRUE(calc->Converge()) << c.name; }
        auto saved=ReadState(file);
        ASSERT_TRUE(saved) << c.name;
        ASSERT_TRUE(saved->gdmHistory && saved->gdmHistory->Pairs()>0) << c.name << ": the cold Ladder's state carries its L-BFGS pairs";
        o.saveStateTo="";
        o.solid.densityEcut=30.0;
        const std::string run=std::string("solid gdm history ")+c.name;
        size_t iterations=0;
        {
            report::Run r(run);
            auto R=SolidCalculation::Restart(file, SolidSetup::Resolve(*si.lat, si.mol, o), Params());
            ASSERT_TRUE(R) << c.name << ": " << R.Error().details;
            auto res=(*R)->Result();
            ASSERT_TRUE(res) << c.name;
            iterations=res->IterationCount();
        }
        std::optional<report::json> filed;
        const auto& G=report::GlobalReport();
        for (auto it=G.begin(); it!=G.end(); ++it) if (it.key().rfind(run,0)==0) filed=it.value();
        ASSERT_TRUE(filed) << c.name;
        const auto rows=policy::Rows(*filed, "RestoredGDMHistory");
        ASSERT_FALSE(rows.empty()) << c.name << ": the restore files its RestoredGDMHistory row";
        const std::string decided=rows.front()["decided"].get<std::string>();
        EXPECT_EQ(decided.rfind("KEEP", 0), 0u) << c.name << ": " << decided;
        const auto dir=policy::Rows(*filed, "StageGDMDirection");
        ASSERT_FALSE(dir.empty()) << c.name;
        EXPECT_EQ(dir.front()["decided"].get<std::string>(), "L-BFGS x Joint (a restored stage that keeps its saved history)") << c.name;
        EXPECT_LE(iterations, c.budget) << c.name << ": the carried history at or under the budget";
        std::cout << "[gdm history] " << c.name << " Ecut 20->30: " << iterations << " iterations, " << decided << std::endl;
    }
}

// A MOM RESTORE STEPS LIKE ITS PLAIN TWIN (lane A 2026-12-26).  At kT = 0 MOM picks a closed shell's aufbau orbitals, so stating it on a
// restore changes nothing.  Before, the MOM refill rebuilt the carried Fock a second time in its own eigenbasis: GDM stepped on a gradient of
// roundoff size, L-BFGS stored that step with the next point's whole gradient as a curvature pair, and the direction collapsed.  MEASURED on
// main ff1a7d633, this case as a deck (Ecut 20 -> 28, 6 pairs kept): 11 iterations with MOM, 2 without, one energy.
TEST(SolidState, AMOMGridRestoreTakesTheStepsOfItsPlainTwin)
{
    qchem::testsupport::ScratchDir scratch("MOMRestore");
    SiRun si=Si(ivec3_t(1,1,1));
    const std::string file=scratch.File("si_gamma.h5");
    RunOptions o=Options(0, file);
    o.accelerator=SCFAccelerators::Type::GDM;
    SCFParams p=Params();
    p.MinFD=1e-7; p.MinΔE=std::nullopt; p.MinΔFD=std::nullopt;
    o.scf=p;
    { auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(*si.lat, si.mol, o)).TakeValue(); ASSERT_TRUE(calc->Converge()); }
    auto saved=ReadState(file);
    ASSERT_TRUE(saved);
    ASSERT_TRUE(saved->gdmHistory && saved->gdmHistory->Pairs()>0) << "the premise: the state carries L-BFGS pairs";
    o.saveStateTo="";
    o.solid.densityEcut=28.0;
    auto restore=[&](bool mom)
    {
        SCFParams q=p; q.UseMOM=mom;
        auto R=SolidCalculation::Restart(file, SolidSetup::Resolve(*si.lat, si.mol, o), q);
        EXPECT_TRUE(R) << (mom ? "MOM" : "plain");
        if (!R) return std::make_pair(size_t(0), 0.0);
        auto res=(*R)->Result();
        EXPECT_TRUE(res) << (mom ? "MOM" : "plain");
        return res ? std::make_pair(size_t(res->IterationCount()), res->Energy()) : std::make_pair(size_t(0), 0.0);
    };
    const auto plain=restore(false), mom=restore(true);
    ASSERT_GT(plain.first, 0u);
    EXPECT_EQ(mom.first, plain.first) << "iterations";
    EXPECT_NEAR(mom.second, plain.second, 1e-9);   // two runs at [F,D] 1e-7: the energy is quadratic in it
}

// A restart enters the Ladder at its GDM rung at kT = 0 only (user 2026-10-21; the NaF gates GPW_NaF.Γ_Imp_eq{ExactResume,
// ColdStart} pin the integer-occupation win).  A SMEARED restart from a kT = 0 state must start on DIIS: the restored D' is
// idempotent, so GDM would ENGAGE and minimise with integer occupations, never applying the smearing (measured 2026-10-21
// once the carried density became the working density: 6 mHa off the cold smeared run).  It must land where a cold smeared
// Ladder run does.
TEST(SolidState, LadderRestart_Smeared_StartsOnDIIS)
{
    const Saved& s=SavedState(0, false);                     // a kT=0 state: the restart is a WARM start (kT differs)
    SiRun si=Si(ivec3_t(2,2,2));
    RunOptions o=Options(0, "");
    o.accelerator=SCFAccelerators::Type::Ladder;
    SCFParams p=Params();
    p.SmearingkT=0.02;
    double cold=0.0;
    {
        o.scf=p; auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(*si.lat, si.mol, o)).TakeValue(); (void)calc->Converge();
        auto r=calc->Result();
        ASSERT_TRUE(r) << "the cold smeared Ladder reference must converge";
        cold=r->Energy();
    }
    testing::internal::CaptureStdout();
    auto c=SolidCalculation::Restart(s.path, SolidSetup::Resolve(*si.lat, si.mol, o), p);
    const std::string out=testing::internal::GetCapturedStdout();
    ASSERT_TRUE(c) << c.Error().details;
    auto r=(*c)->Result();
    ASSERT_TRUE(r) << "a smeared Ladder restart must still converge";
    EXPECT_EQ(out.find("starting on rung 1 (GDM)"), std::string::npos) << "a smeared restart must not start on the GDM rung";
    EXPECT_NEAR(r->Energy(), cold, 1e-6);
}

// A CARRIED density is the working density (OpenWork §3 "A carried density is re-filled at kT = 0", 2026-10-21).  A SMEARED
// converged state restarted EXACTLY (same kT) must start AT the saved energy: before the fix, iteration 0 re-filled the
// restored density at kT = 0 (the occupation policy's default) and iteration 1 started from that integer re-fill.
TEST(SolidState, SmearedExactResume_StartsAtTheSavedState)
{
    SiRun si=Si(ivec3_t(2,2,2));
    SCFParams p=Params();
    p.SmearingkT=0.02;                                       // Si's gap is ~0.02 Ha: the frontier is genuinely fractional
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("ck1_si_smeared.h5");
    double saved=0.0;
    {
        RunOptions o=Options(0, path); o.scf=p;
        auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(*si.lat, si.mol, o)).TakeValue(); (void)calc->Converge();
        auto r=calc->Result();
        ASSERT_TRUE(r) << "the smeared Si reference must converge";
        saved=r->Energy();
    }
    RunOptions o=Options(0, "");
    std::vector<double> E;
    auto c=SolidCalculation::Restart(path, SolidSetup::Resolve(*si.lat, si.mol, o), p,
                                     [&E](const SCFIterator::IterationRow& pr){ E.push_back(pr.eb.GetTotalEnergy()); });
    ASSERT_TRUE(c) << c.Error().details;
    auto r=(*c)->Result();
    ASSERT_TRUE(r);
    ASSERT_FALSE(E.empty());
    EXPECT_NEAR(E.front(), saved, 1e-7) << "the first iterate of an exact smeared resume is the saved state, not a kT = 0 re-fill";
    EXPECT_NEAR(r->Energy(), saved, 1e-8);
    EXPECT_LE(r->IterationCount(), 3u);
}

// A FIELD-MIXER restart starts at its own fixed point (OpenWork §3 "A CARRIED density's first iteration feeds XC the FITTED
// rho", 2026-10-28).  With the Null accelerator the Fock is built from the mixer's PRESENTED field; under a Kerker filter that
// field's first iterate had no DM source seated, so iteration 1's XC took the fitted rho and the exact resume re-opened off its
// fixed point (TiO2 k222: drho 6e-4, 15 iterations back).  Pulay with and without the Kerker filter: the first iterate is the
// saved energy, XC sees rho[D] from iteration 1, and the resume confirms in <= 3 iterations.  Polarized on the Becke mesh: the
// singles sampler reaches rho[D] only through the field's N4 correction, which a mixer formed only inside Mix -- so a field
// taken straight from a D (the seed, a re-seat) had none.
namespace {
void ExpectFieldMixerExactResume(double kerkerG0)
{
    SiRun si=Si(ivec3_t(2,2,2));
    SCFParams p=Params();
    p.Mixer=SCFParams::Mixing::Pulay; p.PulayDepth=8; p.PulayStart=2; p.KerkerG0=kerkerG0;
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("ck1_si_fieldmix_m1_"+std::to_string(int(kerkerG0*10))+".h5");
    RunOptions o=Options(1, path);               // POLARIZED: the (ρ,m) mixer, as on the TiO2 / NiO campaign decks
    o.accelerator=SCFAccelerators::Type::Null;
    SolidQuadratureMesh(o).cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Becke);     // the singles route: rho[D] only through the N4 correction
    double saved=0.0;
    {
        o.scf=p; auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(*si.lat, si.mol, o)).TakeValue(); (void)calc->Converge();
        auto r=calc->Result();
        ASSERT_TRUE(r) << "the Si field-mixer reference must converge";
        saved=r->Energy();
    }
    o.saveStateTo="";
    std::vector<SCFIterator::IterationRow> it;
    qchem::IterationBudget budget(3, "field-mixer exact resume (regime 4)");   // the PANEL case: the resume only
    testing::internal::CaptureStdout();
    auto c=SolidCalculation::Restart(path, SolidSetup::Resolve(*si.lat, si.mol, o), p,
                                     [&it](const SCFIterator::IterationRow& pr){ it.push_back(pr); });
    const std::string out=testing::internal::GetCapturedStdout();
    ASSERT_TRUE(c) << c.Error().details;
    auto r=(*c)->Result();
    ASSERT_TRUE(r);
    ASSERT_FALSE(it.empty());
    // The restored start's Pulay is a POLICY of the facade (R4.1, 2026-11-19).  This recipe STATES pulayStart 2, which wins, with a warning
    // (user ruling 2026-11-19; until 2026-12-28 the policy overrode it).
    EXPECT_NE(out.find("policy] RestoredPulayStart: the stated pulayStart 2 is kept"), std::string::npos) << out;
    EXPECT_NE(it.front().eb.charge.xcRho, "fitted") << "iteration 1's XC must see rho[D] (pin 28), not the fitted field";
    EXPECT_NEAR(it.front().eb.GetTotalEnergy(), saved, 1e-7) << "the first iterate of an exact resume is the saved state";
    EXPECT_NEAR(r->Energy(), saved, 1e-7) << "the reference stopped at drho/N 1e-7: its energy is that far from the fixed point";
    EXPECT_LE(r->IterationCount(), 3u);
}
} // namespace
TEST(SolidState, ExactResume_Pulay_Null_StartsAtTheSavedState_Panel)       {ExpectFieldMixerExactResume(0.0);}   // PANEL case 3
TEST(SolidState, ExactResume_KerkerPulay_Null_StartsAtTheSavedState_Panel) {ExpectFieldMixerExactResume(1.0);}

// POLICY RestoredStart ON A BUILT RUN (user ruling 2026-12-28, "Yes, build it"): a WARM restore on density mixing starts AT the saved state, with
// Pulay from the first step -- the short twin of GPW_MnO2.Γ_U_Shub_Pol_Smear_Kerker_Pulay_Saved_eqExactResume_Panel_Long, which only the panel
// caught.  Si's response is mild, so the claim is the START each restore kind takes (its rows, and the iterator's own line), not a rescue.
TEST(SolidState, AWarmRestoreOnDensityMixingStartsAtTheSavedState)
{
    qchem::testsupport::ScratchDir scratch;
    const std::string path=scratch.File("si_mixing.h5");
    SiRun si=Si(ivec3_t(1,1,1));
    auto options=[&](const std::string& save)
    {
        RunOptions o=Options(0, save);
        o.accelerator=SCFAccelerators::Type::Null;   // beside the Auto mixer: Pulay on D, start 5
        return o;
    };
    double saved=0.0;
    {
        auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(*si.lat, si.mol, options(path))).TakeValue(); (void)calc->Converge();
        auto r=calc->Result();
        ASSERT_TRUE(r);
        saved=r->Energy();
    }
    struct Read { std::string start, pulay; std::string out; double energy=0.0; size_t iterations=0; };
    auto restore=[&](const std::string& name, const SiRun& on, RunOptions o) -> Read
    {
        Read x;
        {
            report::Run run(name);
            testing::internal::CaptureStdout();
            auto R=SolidCalculation::Restart(path, SolidSetup::Resolve(*on.lat, on.mol, o), o.scf);
            x.out=testing::internal::GetCapturedStdout();
            EXPECT_TRUE(R) << name << ": " << (R ? std::string() : R.Error().details);
            if (!R) return x;
            auto r=(*R)->Result();
            EXPECT_TRUE(r) << name;
            if (r) { x.energy=r->Energy(); x.iterations=r->IterationCount(); }
        }
        const auto& G=report::GlobalReport();
        for (auto it=G.begin(); it!=G.end(); ++it)
            if (it.key().rfind(name,0)==0)
            {
                if (const auto rows=policy::Rows(it.value(), "RestoredStart"); !rows.empty()) x.start=rows.front()["decided"].get<std::string>();
                if (const auto rows=policy::Rows(it.value(), "RestoredPulayStart"); !rows.empty()) x.pulay=rows.front()["decided"].get<std::string>();
            }
        std::cout<<"["<<name<<"] "<<x.iterations<<" iterations, E "<<std::setprecision(12)<<x.energy<<"; "<<x.start<<"; "<<x.pulay<<std::endl;
        return x;
    };
    const std::string at="the saved density is the first working density", fill="the first Fock's fill is the first working density";
    const std::string first="[restored state] iteration 1";   // the iterator measured iteration 1 at the output of a step from the saved D

    RunOptions warm=options(""); warm.solid.densityEcut=30.0;   // a grid change: WARM, the same spins and geometry
    const Read w=restore("warm mixing", si, warm);
    EXPECT_NE(w.out.find("WARM START"), std::string::npos);
    EXPECT_EQ(w.start, at);
    EXPECT_EQ(w.pulay, "pulayStart 5 -> 0 on a run that starts at its saved state");
    EXPECT_NE(w.out.find(first), std::string::npos) << w.out;
    EXPECT_NEAR(w.energy, saved, 1e-3);

    RunOptions stated=warm; stated.scf.PulayDepth=8; stated.scf.PulayStart=2;   // the caller's own priming wins
    const Read s=restore("warm mixing stated", si, stated);
    EXPECT_EQ(s.start, at);
    EXPECT_EQ(s.pulay, "the stated pulayStart 2 is kept on a run that starts at its saved state");
    EXPECT_NEAR(s.energy, w.energy, 1e-7);

    RunOptions diis=warm; diis.accelerator=SCFAccelerators::Type::DIIS;   // DIIS beside linear mixing: unchanged
    const Read d=restore("warm diis", si, diis);
    EXPECT_EQ(d.start, fill);
    EXPECT_TRUE(d.pulay.empty()) << d.pulay;
    EXPECT_EQ(d.out.find(first), std::string::npos);

    SiRun moved=Si(ivec3_t(1,1,1), 0.002);   // an atom moved by 0.036 bohr: the same rule, though the carried D holds 7.9997 electrons
    const Read m=restore("warm moved", moved, options(""));
    EXPECT_EQ(m.start, at);
    auto cold=SolidCalculation::Prepare(SolidSetup::Resolve(*moved.lat, moved.mol, options(""))).TakeValue(); (void)cold->Converge();
    auto c=cold->Result();
    ASSERT_TRUE(c);
    EXPECT_NEAR(m.energy, c->Energy(), 1e-7) << "the carried density's missing charge must not survive the restore";
}

TEST(SolidState, RealnessCrossesBothWays)
{
    // Complex-saved -> real run (D at a TRIM point is real) and real-saved -> complex run (the test hook): the working type is REPRESENTATION,
    // not physics (user ruling 2026-11-18), so with nothing else changed both are EXACT resumes and land on the saved energy.  (When
    // blocks.real was a warm entry, TiO₂ k222 real -> complex took 9 iterations through the warm seed role against 3 exact.)
    for (bool savedComplex : {true, false})
    {
        const Saved& s=SavedState(savedComplex ? 1 : 0, savedComplex);
        SiRun si=Si(ivec3_t(2,2,2));
        auto c=SolidCalculation::Restart(s.path, ResolvedSetup(si, Options(savedComplex ? 1 : 0, ""), !savedComplex), Params());
        ASSERT_TRUE(c) << c.Error().details;
        ASSERT_TRUE((*c)->RestartedFrom());
        EXPECT_TRUE((*c)->RestartedFrom()->exact) << (savedComplex ? "complex -> real" : "real -> complex") << " is a warm start: a "
            << "representation change classified as physics";
        for (const auto& w : (*c)->RestartedFrom()->warm) ADD_FAILURE() << "warm entry: " << w;
        auto r=(*c)->Result();
        ASSERT_TRUE(r);
        EXPECT_NEAR(r->Energy(), s.energy, 1e-8);
        EXPECT_LE(r->IterationCount(), 3u);
    }
}

// THE SCALAR PER BLOCK (doc/StateSinkDesign.md §5, step 2; structure and scalar are orthogonal, user 2026-12-14).  A saved block's D and
// C read back at the scalar the block was SAVED in: a real-at-TRIM Si state (every k of a 2x2x2 mesh is a TRIM point) reads all-real, the
// same state run complex reads all-complex, never promoted on the way in.  (Before step 2 the record held only complex matrices: the reader promoted every block.)
// (The crossings -- complex save onto a real run, real save onto a complex one -- restore exactly: RealnessCrossesBothWays.)
TEST(SolidState, EachBlockReadsBackAtTheScalarItWasSavedIn)
{
    for (bool complexBlocks : {false, true})
    {
        auto st=ReadState(SavedState(complexBlocks ? 1 : 0, complexBlocks).path);
        ASSERT_TRUE(st) << st.Error().details;
        ASSERT_FALSE(st->blocks.empty());
        for (const SavedBlock& b : st->blocks)
        {
            EXPECT_EQ(b.real, !complexBlocks) << "the block's recorded working type";
            for (const SavedMatrix* m : {&b.D, &b.C})
            {
                ASSERT_FALSE(m->empty());
                EXPECT_EQ(m->HoldsReal(), !complexBlocks) << (complexBlocks ? "a complex block read back real" : "a real TRIM block was promoted to complex");
            }
            if (!complexBlocks) EXPECT_NO_THROW((void)b.D.Of<double>());
            else                EXPECT_NO_THROW((void)b.D.Of<dcmplx>());
        }
    }
}

// A SOLID'S BLOCKS, as SavedStateKeys.EveryBlockHoldsTheBasisTheDensityAndTheOrbitalsAndTheyAgree checks a molecule's: the k beside D, C, eps
// and f, no overlap, and the saved orbitals make the saved D.  Polarized and not, real TRIM blocks and complex ones.
TEST(SolidState, EachBlockHoldsItsKItsDensityAndItsOrbitalsAndTheyAgree)
{
    for (const auto& [mult, complexBlocks] : {std::pair{0,false}, std::pair{1,false}, std::pair{1,true}})
    {
        const std::string path=SavedState(mult, complexBlocks).path;
        {
            auto file=H5StateSource::OpenFile(path);
            ASSERT_TRUE(file) << file.Error();
            const auto all=(*file)->Open("blocks");
            for (const std::string& b : all->Children())
            {
                std::vector<std::string> data=all->Open(b)->Children();
                std::ranges::sort(data);
                EXPECT_EQ(data, (std::vector<std::string>{"C", "D", "eps", "f", "k"})) << "block " << b;
            }
        }
        const auto st=ReadState(path);
        ASSERT_TRUE(st) << st.Error().details;
        for (const SavedBlock& sb : st->blocks)
        {
            rvec_t f(sb.f.size());
            for (size_t i=0;i<f.size();i++) f[i]=sb.f[i];
            const SavedMatrix D=BandDensity(sb.C, f);
            double dD=0.0;
            for (size_t i=0;i<D.rows();i++) for (size_t j=0;j<D.columns();j++) dD=qchem::NanMax(dD, std::abs(D(i,j)-sb.D(i,j)));
            EXPECT_LT(dD, 1e-12) << "the saved orbitals do not make the saved D";
        }
    }
}

// EVERY VENDORED STATE (decks/states/, written before step 2 and never rewritten) reads each block's D and C AT THE SCALAR ITS DATASET
// WAS WRITTEN IN: no promotion, no narrowing on the way in (a state whose writer stored a real block complex reads complex, and the
// restore's realness check narrows it).
TEST(SolidState, EveryVendoredStateReadsEachMatrixAtItsWrittenScalar)
{
    size_t files=0, realBlocks=0, complexBlocks=0;
    for (const auto& e : std::filesystem::directory_iterator(std::string(DECKS_DIR)+"/states"))
    {
        if (e.path().extension()!=".h5") continue;
        files++;
        auto st=ReadState(e.path().string());
        ASSERT_TRUE(st) << e.path() << ": " << st.Error().details;
        auto file=H5StateSource::OpenFile(e.path().string());
        ASSERT_TRUE(file) << file.Error();
        const auto blocks=(*file)->Open("blocks");
        for (size_t b=0;b<st->blocks.size();b++)
        {
            const auto g=blocks->Open(std::to_string(b));
            const SavedBlock& sb=st->blocks[b];
            const std::pair<const char*, const SavedMatrix*> each[]={{"D",&sb.D},{"C",&sb.C}};
            for (const auto& [name, m] : each)
            {
                if (!g->Has(name)) { EXPECT_TRUE(m->empty()) << e.path() << " block " << b << " " << name; continue; }
                EXPECT_EQ(m->HoldsReal(), !g->IsComplex(name)) << e.path() << " block " << b << " " << name << ": read at another scalar than written";
            }
            (sb.D.HoldsReal() ? realBlocks : complexBlocks)++;
        }
    }
    std::printf("  [vendored scalars] %zu files: %zu blocks read real, %zu complex\n", files, realBlocks, complexBlocks);
    EXPECT_GT(files, 0u) << "no vendored state found under " << DECKS_DIR;
}

TEST(SolidState, RefusedOnAnotherKMesh_OrSpinGroup_OrMissingFile)
{
    const Saved& s=SavedState(0, false);
    {
        SiRun si=Si(ivec3_t(1,1,1));
        auto c=SolidCalculation::Restart(s.path, SolidSetup::Resolve(*si.lat, si.mol, Options(0, "")), Params());
        ASSERT_FALSE(c);
        EXPECT_EQ(c.Error().why, RestartRefusal::Why::Mismatch);
        EXPECT_NE(c.Error().details.find("blocks.k"), std::string::npos);
        EXPECT_NE(c.Error().details.find("lattice.kMesh: saved [2,2,2], now [1,1,1]"), std::string::npos) << c.Error().details;
    }
    {
        SiRun si=Si(ivec3_t(2,2,2));
        auto c=SolidCalculation::Restart(s.path, SolidSetup::Resolve(*si.lat, si.mol, Options(1, "")), Params());
        ASSERT_FALSE(c);
        EXPECT_NE(c.Error().details.find("spinGroup"), std::string::npos);
        EXPECT_NE(c.Error().details.find("please state `spins`"), std::string::npos);   // unpolarized -> polarized needs a stated seed (ruled 2026-12-03)
    }
    {
        SiRun si=Si(ivec3_t(2,2,2));
        qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
        auto c=SolidCalculation::Restart(scratch.File("ck1_no_such_state.h5"), SolidSetup::Resolve(*si.lat, si.mol, Options(0, "")), Params());
        ASSERT_FALSE(c);
        EXPECT_EQ(c.Error().why, RestartRefusal::Why::Unreadable);
    }
}

//! A PLANE-WAVE state (OpenWork §3 "PW states cannot be saved (or restarted)", 2026-10-30): saved through the same fingerprint and
//! block path as a Gaussian one, the cutoff standing in for the LMultiplets.  \a numBands > 0 is the partial eigensolve a production
//! PW run uses, whose restored stage starts on DIIS (GDM needs every virtual).
RunOptions PWOptions(size_t numBands, const std::string& save)
{
    RunOptions o=Options(0, save);
    o.solid.orbitalBasis=RunOptions::Solid::OrbitalBasis::PlaneWave; o.solid.planeWaveEcut=4.0; o.solid.numBands=numBands; o.label="ck1pw";
    return o;
}
void ExpectPlaneWaveExactResume(size_t numBands)
{
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("ck1_si_pw_"+std::to_string(numBands)+".h5");
    SiRun si=Si(ivec3_t(1,1,1));
    auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(*si.lat, si.mol, PWOptions(numBands, path))).TakeValue(); (void)calc->Converge();
    auto r=calc->Result();
    ASSERT_TRUE(r) << "the Si plane-wave reference run must converge";
    ASSERT_TRUE(std::filesystem::exists(path)) << "a plane-wave state must be SAVED";

    auto c=SolidCalculation::Restart(path, SolidSetup::Resolve(*si.lat, si.mol, PWOptions(numBands, "")), Params());
    ASSERT_TRUE(c) << c.Error().details;
    auto rr=(*c)->Result();
    ASSERT_TRUE(rr);
    // Full eigensolve: the restored stage starts on the Ladder's GDM rung, AT the saved state.  Partial: it starts on DIIS, which
    // takes one real step from an iterate the saved run stopped at Δρ/N 1e-7 -- measured 1.2e-8 Ha (2026-10-30), inside that stop.
    EXPECT_NEAR(rr->Energy(), r->Energy(), numBands==0 ? 1e-8 : 5e-8);
    EXPECT_LE(rr->IterationCount(), 3u) << "the reference run took " << r->IterationCount();

    // The family is REFUSE: a plane-wave state cannot seed a Gaussian run, nor the other way round.
    auto g=SolidCalculation::Restart(path, SolidSetup::Resolve(*si.lat, si.mol, Options(0, "")), Params());
    ASSERT_FALSE(g);
    EXPECT_NE(g.Error().details.find("basis.family"), std::string::npos) << g.Error().details;
}
TEST(SolidState, ExactResume_PlaneWave)                 {ExpectPlaneWaveExactResume(0);}
TEST(SolidState, ExactResume_PlaneWave_PartialEigensolve) {ExpectPlaneWaveExactResume(8);}

} //namespace

// THE rho-tilde SAMPLER'S ONE TIGHTENING (step 2, user rulings 2026-11-04): settings are fixed BEFORE iteration 1 and never change inside
// an SCF; an over-target is SEEN in the samp/τ column, and acted on ONCE, at the next SCF boundary that rebuilds the Hamiltonian (here
// the raster pilot's re-convergence).  Forced with an absurdly optimistic calibration (eta 1e-3: the NUFFT runs too narrow).
TEST(SolidState, AnOverTargetSamplerIsFlaggedAndTightenedOnceAtTheNextSCF)
{
    SiRun si=Si(ivec3_t(1,1,1));
    SCFParams p=Params();
    p.Mixer=SCFParams::Mixing::Kerker; p.KerkerG0=1.0; p.StartingRelaxRo=0.4;   // Kerker at relax 1 diverges on this Si cell
    RunOptions o{.Nelec=8, .multiplicity=0, .species={{"Si",4}}, .label="sampler"};
    o.accelerator=SCFAccelerators::Type::Null;
    SolidQuadratureMesh(o).cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Becke);     // the singles route: the N4 correction is NUFFT-sampled every iteration
    o.solid.accuracyCalibration.samplerEta=1e-3;   // ~150x below the measured 0.147: the NUFFT runs over its tau, by an error still far below what moves the SCF
    std::vector<std::optional<double>> col;
    testing::internal::CaptureStdout();
    o.scf=p; auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(*si.lat, si.mol, o), [&col](const SCFIterator::IterationRow& r){ col.push_back(r.eb.charge.samplingOverTau); }).TakeValue(); (void)calc->Converge();
    const std::string out=testing::internal::GetCapturedStdout();
    ASSERT_TRUE(calc->Result()) << "the forced over-target Si run must still converge";
    // the column FLAGGED it: some row is over target, and the trace marks it
    EXPECT_TRUE(std::any_of(col.begin(), col.end(), [](const auto& v){return v && *v>1.0;}));
    EXPECT_NE(out.find("!"), std::string::npos);
    EXPECT_NE(out.find("samp/τ"), std::string::npos) << "the column header";
    // tau is fixed inside the first SCF: ONE settings line before the tightening
    const size_t tightened=out.find("XC sampling] TIGHTENED once");
    ASSERT_NE(tightened, std::string::npos) << "the next SCF boundary must tighten tau once";
    const std::string first=out.substr(0, tightened);
    size_t lines=0;
    for (size_t at=first.find("[XC sampling] rho-tilde NUFFT: tau"); at!=std::string::npos; at=first.find("[XC sampling] rho-tilde NUFFT: tau", at+1)) lines++;
    EXPECT_EQ(lines, 1u) << "tau is set once, before the sampler's first use, and not changed inside the SCF";
    EXPECT_NE(first.find("OVER TARGET in this SCF"), std::string::npos) << "the over-target SCF is reported at its end";
    // ...and exactly once per run
    EXPECT_EQ(out.find("XC sampling] TIGHTENED once", tightened+1), std::string::npos) << "tightened at most once per run";
    // ...and it WORKED: the re-converged SCF, sized at the tightened tau, delivers within what the consumer needs
    ASSERT_TRUE(!col.empty() && col.back());
    EXPECT_LT(*col.back(), 1.0) << "after the one tightening the column must read under target";
}

// The default calibration on the run it was measured from: the first cut (eta 1/30, from a synthetic series) read 4.4 here.
TEST(SolidState, TheDefaultSamplerCalibrationMeetsItsTarget)
{
    SiRun si=Si(ivec3_t(1,1,1));
    SCFParams p=Params();
    p.Mixer=SCFParams::Mixing::Kerker; p.KerkerG0=1.0; p.StartingRelaxRo=0.4;
    RunOptions o{.Nelec=8, .multiplicity=0, .species={{"Si",4}}, .label="sampler"};
    o.accelerator=SCFAccelerators::Type::Null;
    SolidQuadratureMesh(o).cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Becke);
    std::vector<std::optional<double>> col;
    o.scf=p; auto calc=SolidCalculation::Prepare(SolidSetup::Resolve(*si.lat, si.mol, o), [&col](const SCFIterator::IterationRow& r){ col.push_back(r.eb.charge.samplingOverTau); }).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->Result());
    ASSERT_TRUE(std::any_of(col.begin(), col.end(), [](const auto& v){return v.has_value();})) << "the sampler must have run";
    for (const auto& v : col)
        if (v) EXPECT_LE(*v, 1.0);
}
