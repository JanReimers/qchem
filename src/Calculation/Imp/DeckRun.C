// File: Calculation/Imp/DeckRun.C  deck::Run: a deck's run sequence, every kind (record, prepare, converge, postSCF, results)
// One job of qchem.Deck's implementation (D-DECK-SRP, lane A 2026-12-17; the jobs are listed in Internal/Deck.C).
module;
#include <cstdio>
#include <fcntl.h>
#include <unistd.h>
module qchem.Deck;
import qchem.Deck.Internal;   // the deck's shared implementation (D-DECK-SRP); its Imp units only
import std.compat;
import qchem.Json;   // nlohmann::json, from its ONE owner (Common/Json.C)

import qchem.BasisSet.Lattice.BasisSet;    // CellImages, GPWTolerances
import qchem.Hamiltonian.Factory;           // VxcFit, HubbardManifold
import qchem.SCFAccelerator.Factory;        // SCFAccelerators::Type
import qchem.SCFRecipe;                     // SCFRecipe, AdmitRecipe, FillRecipeKnobs, ResolveStageMixer: `scf.recipe` and the stage's mixer, refused at --check
import qchem.ChargeDensity.Seed;            // SeedStrategy
import qchem.LASolver;                      // qchem::Ortho
import qchem.LASolver.OverlapConditioning;  // ConditioningFloor (MakeBasisContractions' default floor)
import qchem.Types;
import qchem.Materials;
import qchem.SolidCalculation;
import qchem.Lattice_3D;
import qchem.BasisSet;
import qchem.BasisSet.Gaussian.Point.BasisFiles;   // BasisFileOfName / BasisFileChecksum: a basis is named by its file stem
import qchem.Reporting;
import qchem.Pseudopotential.Set;           // PseudopotentialSet -- the run's PP, which the basis file's provenance is checked against
import qchem.Outcome;
import qchem.BasisSet.Lattice.BasisSet;   // VetStageTrim, GPWParams
import qchem.BasisSet.Gaussian.Point.LMultipletTrim;
import qchem.RunPolicy;
import qchem.Policy;                        // policy::Report: the two-run split files its row
import qchem.PartitionPolicy;               // policy::PartitionForcesRefusal: the Vet pre-flight of a gradient / relax
import qchem.PeriodicTable;                 // the material's element symbols, for an inlined basis
import qchem.BasisSet.Gaussian.Point.Readers.Gaussian94Import;   // SubsetBasis: the elements a deck inlines
import qchem.XCRhoPolicy;                   // RefuseUnroutedGradient: Vet refuses a GGA as the setup will
import qchem.SetupDecisions;                // ResolveAcceleratorParams / SolidAcceleratorDefaults: the record's resolved accelerator chain
import qchem.SolidSetup;                    // SolidQuadratureMesh: the cell's XC mesh, defaulted as the setup does
import qchem.SCFState;                      // AddLMultiplets: the basis as a saved state identifies it
import qchem.Mesh.XCPolicy;                 // QuadratureMeshDefault
import qchem.XCRoutePolicy;                 // policy::RefuseRecipeUnderAuto (a recipe field under cellKind Auto is refused at resolve)
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.StructureData;   // KindOf
import qchem.MoleculeSetup;        // MoleculeSetup::Admit, MoleculeQuadratureMesh: a molecule deck's setup (P0c)
import qchem.MoleculeCalculation;  // MoleculeCalculation::Prepare
import qchem.AtomCalculation;      // AtomCalculation::Prepare, kAtomMeshDefault: an atom deck's (P0c)
import qchem.GeometryOptimizer;    // GeometryOptimizer, OptimizerOptions: the relax action

namespace qchem::deck
{

//! The one-line verdict of a run that did not converge, every kind's (the record's and rundeck's).
static std::string FailureSummary(const SCFFailure& f)
{
    return (f.why==SCFFailure::Why::ResourceRefused ? "REFUSED ON RESOURCES: "
          : f.why==SCFFailure::Why::StageRefused    ? "REFUSED: "
          : f.why==SCFFailure::Why::StateNotSaved   ? "converged, STATE NOT SAVED: "
          : f.why==SCFFailure::Why::StoppedByUser   ? "STOPPED (resumable): " : "NOT converged: ")+f.details;
}

//! THE RUN REPORT IN THE RECORD (OpenWork partition row NEXT, lane B 2026-12-09): the run's own report document, as the run wrote it, is
//! copied into the record's \c results.report, so a reader of the saved file checks a choice (the built mesh, the pilot's verdict, the
//! timing ledger, every policy row) at the SAME paths the live report has -- no fact rebuilt by hand (CLAUDE.md run report rules).  Called
//! once, as the run ends (after the deck's \c timing section).  The runs NESTED in it (a pilot's reference runs, an audit's reference, a
//! seed's bootstrap) file their own reports, as in GlobalReport; they are copied beside it, into \c results.subRuns under their
//! GlobalReport keys (unique, each naming its parent in \c filed.parent), so the record holds what they built too (lane B 2026-12-10).
static void FileRunReport(const std::filesystem::path& revision)
{
    if (qchem::report::Depth()==0) return;
    using ordered=qchem::report::json;   // ordered: the report's sections stay in the order the run wrote them
    std::ifstream in(revision); ordered rec=ordered::parse(in); in.close();
    rec["results"]["report"]=qchem::report::CurrentRunReport();
    rec["results"]["subRuns"]=qchem::report::NestedRuns();
    std::ofstream os(revision,std::ios::trunc); os<<rec.dump(2)<<"\n";
}

//! A run REFUSED by its setup or its build: the outcome says so and the record (already claimed) files it -- no SCF ran.
static void FileRefusal(RunOutcome& out, const std::string& policy, const std::string& reason)
{
    out.summary="REFUSED (policy "+policy+"): "+reason;
    std::ifstream in(out.revision); json rec=json::parse(in); in.close();
    rec["results"]={{"converged",false},{"refused",{{"policy",policy},{"reason",reason}}}};
    std::ofstream os(out.revision,std::ios::trunc); os<<rec.dump(2)<<"\n";
}

//! A molecule's or an atom's deck run, after the record is claimed (\c Run's kind-neutral skeleton around it): the kind's setup
//! (\c Admit, a refusal filed in the record as the solid's is), \c Prepare or \c PrepareRestart, the schedule, the verdict.  The
//! state is saved by the facade (\c opts.saveStateTo, every Converge's checkpoint), and the record's \c results carry the answer.
//! THE RUN SUMMARY (OOD deck row remainder (a), 2026-12-04; q2probe's line, now rundeck's for every kind): the WALL of the setup (Admit +
//! Prepare: basis, meshes, fits and integral tables built before the first iteration) and of the SCF (Converge: every stage, a pilot's climb
//! and re-convergence included), the iterations, and the process's peak RSS.  A molecule adds its XC mesh, its pilot's rounds and E_ee.  The
//! per-term costs stay in the run's own `timing` ledger.
template <class Calc> static json RunSummary(const Calc& calc, double setupSeconds, double scfSeconds)
{
    json j={{"setupSeconds",setupSeconds},{"scfSeconds",scfSeconds},{"iterations",calc.IterationCount()},{"peakRSS_MB",qchem::report::PeakRSS_MB()}};
    if constexpr (std::is_same_v<Calc, SolidCalculation>)   // a restored stage STOPPED before the final one (RestoredOffDirectMinManifold): its cost,
        if (const size_t s=calc.StoppedStageIterations(); s>0)   // PART of `iterations` (one rule with a stopped pilot round)
        {
            j["stoppedStageIterations"]=s;
            j["stages"]=2;
        }
    if constexpr (std::is_same_v<Calc, MoleculeCalculation>)
    {
        const auto S=calc.SizedSetup();
        j["mesh"]={{"nRadial",S->quadratureMesh.nRadial},{"angularDegree",S->quadratureMesh.angularDegree}};
        j["pilotRounds"]=calc.PilotCost().rounds;
        j["Eee"]=calc.EnergyTerms()["Eee"];
    }
    return j;
}
//! The summary as ONE machine-readable console line (what the Q2 table and scripts/bench-style greps read): `key=value` pairs.
static std::string RunSummaryLine(const RunOutcome& out)
{
    std::ostringstream os; os<<std::setprecision(12)<<"RUN converged="<<out.converged;
    if (out.energy) os<<" E="<<*out.energy;
    if (out.energySigma0) os<<" Esigma0="<<*out.energySigma0;   // a smeared run: E is A=E-TS
    const json& r=out.run;
    if (r.is_object())
    {
        // `iterations=`, not `iters=`: the result line already prints that, and scripts/anchordiff sums every one.  (The setup_s / scf_s
        // inserts used to sit INSIDE this comment's line, so the line never printed them.)
        os<<" iterations="<<r.value("iterations",0L);
        if (r.contains("stoppedStageIterations"))   // a stopped restored stage before the final one: its share of `iterations`
            os<<" stoppedStageIterations="<<r["stoppedStageIterations"].get<long>()<<" stages="<<r["stages"].get<long>();
        os<<std::setprecision(4)<<" setup_s="<<r.value("setupSeconds",0.0)<<" scf_s="<<r.value("scfSeconds",0.0)
          <<" peakRSS_MB="<<r.value("peakRSS_MB",0.0);
        if (r.contains("mesh")) os<<" mesh="<<r["mesh"]["nRadial"].get<int>()<<"/"<<r["mesh"]["angularDegree"].get<int>();
        if (r.contains("pilotRounds")) os<<" pilotRounds="<<r["pilotRounds"].get<int>();
        if (r.contains("Eee")) os<<std::setprecision(12)<<" Eee="<<r["Eee"].get<double>();
    }
    return os.str();
}

//! A molecule's or an atom's deck run, after the record is claimed (\c Run's kind-neutral skeleton around it): the kind's setup
//! (\c Admit, a refusal filed in the record as the solid's is), \c Prepare or \c PrepareRestart, the schedule, the verdict, the run
//! summary, and the postSCF actions the kind runs (a molecule's \c coulombAudit; \c RefuseCellOnly refused every other before the claim).
//! The state is saved by the facade (\c opts.saveStateTo, every Converge's checkpoint), and the record's \c results carry the answer.
template <class Calc, class SetupT> static void ConvergeNonPeriodic(const std::function<Outcome<std::shared_ptr<const SetupT>, SetupRefusal>()>& admit,
                                                                   const RunSpec& spec, const std::vector<SCFStage>& stages,
                                                                   std::shared_ptr<RunControl> control, RunOutcome& out)
{
    using clock=std::chrono::steady_clock;
    const auto t0=clock::now();
    auto setup=admit();
    if (!setup) { FileRefusal(out, setup.Error().policy, setup.Error().reason); return; }
    std::unique_ptr<Calc> calc;
    if (spec.state.restartFrom.empty())
    {
        auto built=Calc::Prepare(setup.Value());
        if (!built) { FileRefusal(out, built.Error().policy, built.Error().reason); return; }
        calc=built.TakeValue();
    }
    else
    {
        auto P=Calc::PrepareRestart(spec.state.restartFrom, setup.Value(), stages.front().params);
        if (!P) RefuseDeck("deck: state.restartFrom "+spec.state.restartFrom+" refused: "+P.Error().details);   // never a silent re-seed
        calc=P.TakeValue();
    }
    const auto t1=clock::now();
    calc->Control(control);
    (void)calc->Converge(stages);
    const auto t2=clock::now();
    if (auto R=calc->Result())
    {
        out.converged=true; out.energy=R->Energy();
        std::ostringstream os; os<<"CONVERGED  E "<<std::setprecision(12)<<R->Energy()<<" Ha, "<<R->IterationCount()<<" SCF iterations";
        out.summary=os.str();
    }
    else out.summary=FailureSummary(R.Error());
    out.stopped=calc->Stopped();
    out.run=RunSummary(*calc, std::chrono::duration<double>(t1-t0).count(), std::chrono::duration<double>(t2-t1).count());

    // postSCF: what this kind runs, each reporting itself (a result, never an exception: the remaining actions still run)
    json results=json::array();
    const std::string stem=out.revision.stem().string();
    for (const auto& a : spec.postSCF)
    {
        RunOutcome::PostResult pr; pr.action=PostName(a.kind);
        json rj={{"action",pr.action}};
        if (out.stopped) pr.ok=false, pr.summary="SKIPPED: the run was stopped by run control";
        else
        {
            std::cout<<"["<<stem<<"] postSCF: "<<pr.action<<(out.converged ? "" : "  (the SCF did NOT converge -- a diagnostic only)")<<std::endl;
            if constexpr (std::is_same_v<Calc, MoleculeCalculation>)
            {
                if (a.kind!=RunSpec::PostAction::Kind::CoulombAudit) throw std::logic_error("deck: a molecule's postSCF reached "+pr.action);
                MoleculeCalculation::CoulombAuditResult A;
                { qchem::report::Section sec("coulombAudit"); A=calc->CoulombAudit(a.coulombReference); }
                rj["reference"]=A.reference; rj["EH_run"]=A.EH_run; rj["EH_ref"]=A.EH_ref; rj["dE_H"]=A.ΔE_H; rj["maxAbsDJ"]=A.maxAbsΔJ;
                rj["wallSeconds"]=A.wallSeconds;
                std::ostringstream os; os<<std::scientific<<std::setprecision(4)<<"vs "<<A.reference<<": dE_H "<<A.ΔE_H<<" Ha, max|dJ_ij| "<<A.maxAbsΔJ
                                         <<std::fixed<<", "<<A.wallSeconds<<" s";
                pr.summary=os.str();
            }
            else throw std::logic_error("deck: an atom's postSCF reached "+pr.action+" (RefuseCellOnly refuses every one)");
        }
        rj["ok"]=pr.ok; rj["summary"]=pr.summary; results.push_back(rj);
        out.postSCF.push_back(pr);
    }

    std::ifstream in(out.revision); json rec=json::parse(in); in.close();
    rec["results"]={{"converged",out.converged},{"postSCF",results},{"run",out.run}};
    if (out.energy) rec["results"]["energy"]=*out.energy;
    if (out.stopped) rec["results"]["stopped"]=out.summary;
    std::ofstream os(out.revision,std::ios::trunc); os<<rec.dump(2)<<"\n";
}
//! The converged state's energies into the outcome: \c energy (A under smearing) and, for a smeared fill, the zero-width \c energySigma0.
static void SetEnergies(RunOutcome& out, const EnergyBreakdown& E)
{
    out.energy=E.GetTotalEnergy();
    out.energySigma0=E.GetSigmaToZeroEnergy();
    out.energySigma0Formula=E.SigmaToZeroFormula();
}
static void RunNonPeriodic(const RunSpec& spec, RunKind kind, const std::vector<SCFStage>& stages, std::shared_ptr<RunControl> control,
                           RunOutcome& out)
{
    RunOptions o=spec.opts;
    o.scf=stages.front().params;      // Converge()'s settings are the setup's (R10); the schedule states each stage's own
    o.saveStateTo=spec.state.save;    // resolved by Run (auto / a bare name / a path)
    const Molecule st=StructureData::GetMolecule(spec.structure);
    if (kind==RunKind::Molecule)
        ConvergeNonPeriodic<MoleculeCalculation, MoleculeSetup>([&]{ return MoleculeSetup::Admit(st, o, spec.accel); }, spec, stages, control, out);
    else
        ConvergeNonPeriodic<AtomCalculation, AtomSetup>([&]{ return AtomSetup::Admit(st, o, spec.accel); }, spec, stages, control, out);
}

RunOutcome Run(RunSpec spec, Provenance prov, const std::filesystem::path& outDir, std::shared_ptr<RunControl> control)
{
    namespace fs=std::filesystem;
    struct Close { ~Close() { qchem::report::End(); qchem::report::ClearConsole(); } };   // End first: a run-end tally renders to the console
    // A run is OPEN before anything can refuse, so a refusal files its record (its policy rows) too.  The checks before the
    // revision is claimed (Resolve, the restart) run in "<structure> resolve"; the build and SCF in the revision's own run.
    const qchem::ScopedWorkerThreads threads(spec.threads);   // the run's thread counts, for the whole run (absent = the process's)
    // THE KIND (OOD "Deck: Run / Vet / View for a molecule or an atom", 2026-12-04): the record, the revision, the state names, the schedule,
    // the run control and the verdict are every kind's; the PREPARE and the postSCF actions are the kind's (the solid's below, a molecule's
    // or an atom's in RunNonPeriodic).
    const RunKind kind=KindOf(spec);
    if (kind!=RunKind::Solid) RefuseCellOnly(spec, kind, "Run");
    std::optional<Close> resolving;
    qchem::report::Begin(spec.StructureName()+" resolve");
    qchem::report::SetConsole(std::cout, qchem::report::Detail::Normal);
    resolving.emplace();
    if (kind==RunKind::Solid) (void)Resolve(spec);   // the record states the derived Nelec / species; Build resolves its own copy

    // RESTART: resolve (and check) the saved state BEFORE claiming a revision, so a typo leaves no half-record.  A bare stem names a revision of this
    // outDir (-> its states/<stem>.h5, and it becomes this run's lineage); anything with a '/' or an .h5 suffix is a path.
    std::string restartPath;
    if (!spec.state.restartFrom.empty())
    {
        const std::string r=spec.state.restartFrom;
        const bool isPath = r.find('/')!=std::string::npos || (r.size()>3 && r.substr(r.size()-3)==".h5");
        restartPath = isPath ? r : (outDir/"states"/(r+".h5")).string();
        if (!fs::exists(restartPath)) RefuseDeck("deck: state.restartFrom '"+r+"': no saved state at "+restartPath);
        if (!isPath) prov.restartedFrom=r+".json";
    }

    resolving.reset();
    RunOutcome out;
    out.revision=ClaimRevision(outDir, spec.StructureName());
    if (kind==RunKind::Solid)
    {
        prov.policyResolved=RunPolicy(spec.opts.solid.policy).Banner();   // the stated policy is in the deck; what it RESOLVED to is the record
        prov.basisFile=!spec.basis.inlineBsd.empty() ? MaterializedBasis(spec.basis.inlineBsd)
                      : spec.basis.file.empty() ? BasisSet::Gaussian::BasisFileOfName(spec.basis.data) : spec.basis.file;
    }
    else if (kind==RunKind::Molecule)   // the molecule's Gaussian file (a radial atom reads none: no basis file, no checksum)
        prov.basisFile=!spec.opts.molecule.basisFile.empty() ? spec.opts.molecule.basisFile : BasisSet::Gaussian::BasisFileOfName(spec.opts.molecule.basis);
    if (!prov.basisFile.empty()) prov.basisChecksum=BasisSet::Gaussian::BasisFileChecksum(prov.basisFile);
    WriteRevision(out.revision, ToJson(spec), prov);     // the record exists BEFORE the SCF: a crashed run still leaves it
    const std::string stem=out.revision.stem().string(); // <structure>.rNNN -- the run's name in its own output

    if (spec.opts.label=="gpw" && kind!=RunKind::Atom) spec.opts.label=stem;   // an atom names itself by its element (ForeignOption)
    if (!spec.state.save.empty())
    {
        if (spec.state.save=="auto") { fs::create_directories(outDir/"states"); spec.state.save=(outDir/"states"/(stem+".h5")).string(); }
        // A bare NAME (no '/', no .h5 suffix: restartFrom's rule) is <outDir>/states/<name>.h5, so a deck names its state portably and
        // `--out $(scripts/rundir qchem6 <Material>)` puts it in the run-data home on any machine (OpenWork §3, 2026-11-28).
        else if (const std::string& s=spec.state.save; s.find('/')==std::string::npos && !(s.size()>3 && s.substr(s.size()-3)==".h5"))
        {
            fs::create_directories(outDir/"states");
            spec.state.save=(outDir/"states"/(s+".h5")).string();
        }
        // A STATED path's directory too: a missing one made the save WARN after the whole SCF and the run read CONVERGED with no state
        // written (OpenWork §3, TiO₂ 2026-11-18: a 26-min run lost).
        else if (const fs::path dir=fs::path(spec.state.save).parent_path(); !dir.empty()) fs::create_directories(dir);
    }
    if (!restartPath.empty()) spec.state.restartFrom=restartPath;   // Build takes a path: the stem was this outDir's
    const std::vector<SCFStage> stages=ScheduleToRun(spec);

    qchem::report::Begin(stem);
    qchem::report::SetConsole(std::cout, qchem::report::Detail::Normal);
    const Close close;
    // A DRIVER timing window for the whole deck run: its calculations stay quiet (the deck emits ONE `timing` section at its end, below,
    // what scripts/bench greps); a displaced point or a geometry step still reports its own.
    qchem::report::TimingWindow deckTiming(stem);
    if (kind!=RunKind::Solid)
    {
        RunNonPeriodic(spec, kind, stages, control, out);
        deckTiming.Report();   // the run's `timing`, at its root, as the solid's
        FileRunReport(out.revision);
        if (out.run.is_object()) std::cout<<"["<<stem<<"] "<<RunSummaryLine(out)<<std::endl;
        return out;
    }
    // THE TWO-RUN SPLIT (SplitsAtResponse): run #1 is the ground state on a setup with no response planned (real TRIM blocks); the
    // responses run on run #2, which adopts run #1's state (below, at the first linear response).
    const bool split=SplitsAtResponse(spec);
    ApplyRelaxPolicies(spec);   // a cell relax's strain allowance, before the setup sizes anything on it (reported under policy)
    const auto tSetup=std::chrono::steady_clock::now();   // the run summary's setup wall: the prepare (resolve, basis, rasters, tables)
    auto prepared=PrepareOf(spec, nullptr, split ? RunPart::GroundState : RunPart::Whole);   // ONE path with the GUI's (Build): built, then converged here
    if (!prepared)
    {   // REFUSED by the setup: the outcome says so and the record (claimed above) files it -- no SCF ran, so no postSCF action did either
        FileRefusal(out, prepared.Error().policy, prepared.Error().reason);
        FileRunReport(out.revision);   // its policy rows: why it refused
        return out;
    }
    std::unique_ptr<SolidCalculation> calc=prepared.TakeValue();   // not const: the split replaces run #1 by run #2
    calc->Control(control);   // the front end's commands (rundeck: runctl, signals); a run never relies on the process's default
    const auto tSCF=std::chrono::steady_clock::now();
    (void)calc->Converge(stages);
    out.run=RunSummary(*calc, std::chrono::duration<double>(tSCF-tSetup).count(),
                       std::chrono::duration<double>(std::chrono::steady_clock::now()-tSCF).count());   // before postSCF: the SCF's own
    if (auto R=calc->Result())
    {
        out.converged=true; SetEnergies(out, calc->LastIterateTerms());
        out.summary="CONVERGED  "+calc->Diagnostics().Summary();
    }
    else out.summary=FailureSummary(R.Error());
    out.stopped=calc->Stopped();
    // A run REFUSED ON RESOURCES (the audit RSS policy) did not reach the state its postSCF actions read: before the first SCF there is no D
    // at all, and mid-pilot the rasters are not settled.  Each action is recorded as skipped, and the record carries the refusal's numbers.
    std::optional<ResourceRefusal> refused;
    if (const auto R=calc->Result(); !R && R.Error().resource) refused=R.Error().resource;

    // postSCF: each action on the converged calculation, in order, each reporting itself; the summaries go in the revision's `results`.  A failed
    // action (a response gate, an unconverged FD step) is a RESULT, not an exception: the remaining actions still run.
    json results=json::array();
    bool handedOver=false;   // the split's run #2 has replaced run #1
    for (const auto& a : spec.postSCF)
    {
        RunOutcome::PostResult pr; pr.action=PostName(a.kind);
        json rj={{"action",pr.action}};
        if (refused || out.stopped)
        {
            pr.ok=false; pr.summary=out.stopped ? "SKIPPED: the run was stopped by run control" : "SKIPPED: the run was refused on resources ("+refused->when+")";
            std::cout<<"["<<stem<<"] postSCF: "<<pr.action<<"  "<<pr.summary<<std::endl;
            rj["ok"]=pr.ok; rj["summary"]=pr.summary; results.push_back(rj);
            out.postSCF.push_back(pr);
            continue;
        }
        std::cout<<"["<<stem<<"] postSCF: "<<pr.action<<(out.converged ? "" : "  (the SCF did NOT converge -- a diagnostic only)")<<std::endl;
        using K=PostAction::Kind;
        // THE HAND-OVER (the two-run split, user ruling 2026-11-18): at the first linear response, run #1's converged state goes to
        // file, run #1 is DESTROYED (its real tables with it), and run #2 -- the response setup, every block complex -- adopts the state
        // with one Fock check and no SCF (SolidCalculation::Adopt).  Every action from here on is a response (SplitsAtResponse).
        if (split && a.kind==K::HubbardLinearResponse && !handedOver && out.converged)
        {
            handedOver=true;
            bool real=false;
            calc->Basis().ForEachBlock([&]<class U>(size_t, const BasisSet::Orbital_1E_IBS<U>*) {real = real || std::is_same_v<U,double>;});
            if (!real)
            {
                const std::string decided="ONE run serves the responses: the ground state has no real TRIM block to hand over";
                policy::Report("ResponseSplit", decided, policy::Verdict::Choose, "every k of this mesh is complex already");
            }
            else
            {
                std::string path=spec.state.save;   // the run saved its final state there after its last Converge
                if (path.empty())
                {
                    fs::create_directories(outDir/"states");
                    path=(outDir/"states"/(stem+".groundstate.h5")).string();
                    calc->SaveState(path);
                }
                const std::string decided="TWO runs: the real ground state hands its state to a complex response run (no SCF in it)";
                const std::string reason="the ansatz is decided once per run from k and q: the ground state keeps its real TRIM blocks (faster, "
                                         "lighter), the response needs complex ones; run #1 is destroyed before run #2 is built, and run #2 "
                                         "adopts the state, verified by one Fock build ("+path+")";
                policy::Report("ResponseSplit", decided, policy::Verdict::Choose, reason);
                calc.reset();                 // run #1's objects die with it
                qchem::report::Scope run2("responseRun");   // run #2's build and its adoption report one level in, under the hand-over
                calc=AdoptOf(spec, path);     // run #2
                calc->Control(control);       // the front end's commands, as run #1 had them
            }
        }
        switch (a.kind)
        {
        case K::EstimateHubbardU:
        {
            json est=json::array(); std::ostringstream os;
            for (const auto& e : calc->EstimateHubbardU(a.occupancy))
            {
                est.push_back({{"site",e.site},{"l",e.l},{"Ubar_eV",e.Ubar*kHaToEV},{"Jbar_eV",e.Jbar*kHaToEV},{"Ueff_eV",e.Ueff()*kHaToEV}});
                os<<" site"<<e.site<<" l="<<e.l<<" Ueff="<<e.Ueff()*kHaToEV<<" eV;";
            }
            rj["estimates"]=est; pr.summary="ACBN0:"+os.str(); break;
        }
        case K::HubbardLoop:
        {
            SolidCalculation::HubbardLoop lp; lp.maxOuter=a.maxOuter; lp.tolU_eV=a.tolU_eV; lp.estimator=a.estimator; lp.acbn0Occupancy=a.occupancy;
            lp.nq=a.nq; lp.krylov=KrylovParams{.tol=a.tol}; lp.krylov.maxIter=a.maxIter; lp.krylov.restart=a.restart; lp.perturbed=a.perturb;
            auto L=calc->ConvergeHubbardU(stages.back().params, lp);
            rj["estimator"]=NameOf(a.estimator,kLoopEstimator);
            rj["outer"]=L.outer; rj["converged"]=L.converged; rj["scfConverged"]=L.scfConverged; rj["U_eV"]=L.U_eV;
            rj["estimated"]=L.estimated; rj["Uin_eV"]=L.Uin_eV; rj["moment"]=L.moment;
            json gap=json::array(); for (double g : L.gap_eV) gap.push_back(std::isfinite(g) ? json(g) : json(nullptr)); rj["gap_eV"]=gap;
            if (!L.failure.empty()) rj["failure"]=L.failure;
            pr.ok=L.converged && L.scfConverged && L.failure.empty();
            std::ostringstream os; os<<NameOf(a.estimator,kLoopEstimator)<<": "<<L.outer<<" outer steps, U "<<(L.converged?"CONVERGED":"NOT converged")
                                  <<", last SCF "<<(L.scfConverged?"converged":"NOT converged");
            if (!L.failure.empty()) os<<"; FAILED: "<<L.failure;
            pr.summary=os.str();
            if (auto R=calc->Result()) { out.converged=true; SetEnergies(out, calc->LastIterateTerms()); }   // the final-U SCF is now the run's answer
            break;
        }
        case K::IndependentResponse:
        {
            auto R=calc->IndependentResponse(a.nq);
            pr.ok=bool(R);
            if (R) { rj["labels"]=R->labels; rj["gap"]=R->gap; pr.summary="chi0 over "+std::to_string(R->labels.size())+" channels, gap "+std::to_string(R->gap); }
            else   { pr.summary="FAILED: "+R.Error().detail; rj["failure"]=R.Error().detail; }
            break;
        }
        case K::HubbardLinearResponse:
        {
            KrylovParams kp{.tol=a.tol}; kp.maxIter=a.maxIter; kp.restart=a.restart;
            auto R=calc->HubbardLinearResponse(a.nq, kp, a.perturb, a.resolve, a.qStars, a.littleGroupK);
            pr.ok=bool(R);
            if (R)
            {
                // Per q: chi0 and chi (measured x perturbed; real and imaginary parts -- off-diagonal chi(q) is complex at a non-TRIM
                // q), the Krylov residuals and costs.  Then the supercell's real-space perturbed blocks and U, hp.x's quantities.
                const auto& s0=R->atQ[0];
                rj["nq"]=QMeshJson(a.nq); rj["labels"]=s0.labels; rj["perturbed"]=s0.perturbed;
                auto mat=[](const auto& M, auto part)
                { json m=json::array(); for (size_t i=0;i<M.rows();++i) { json row=json::array(); for (size_t c=0;c<M.columns();++c) row.push_back(part(M(i,c))); m.push_back(row); } return m; };
                auto re=[](const auto& z){ return z.real(); };
                auto im=[](const auto& z){ return z.imag(); };
                json perQ=json::array();
                for (size_t iq=0;iq<R->atQ.size();++iq)
                {
                    const auto& s=R->atQ[iq]; const rvec3_t q=R->q[iq].q();
                    perQ.push_back({{"q",{q.x,q.y,q.z}},{"gap",s.gap},{"residual",s.residual},{"iterations",s.iterations},
                                    {"chi0_real",mat(s.chi0,re)},{"chi0_imag",mat(s.chi0,im)},{"chi_real",mat(s.chi,re)},{"chi_imag",mat(s.chi,im)}});
                }
                rj["perQ"]=perQ;
                rj["chi0R"]=mat(R->Chi0RealSpace(),[](double x){return x;});
                rj["chiR"] =mat(R->ChiRealSpace (),[](double x){return x;});
                const rvec_t U=R->U(); std::vector<double> UeV; for (size_t c=0;c<U.size();++c) UeV.push_back(ToEV(U[c]));
                rj["U_eV"]=UeV;
                if (U.size()>1)                                   // the orbital-resolved 1x1 inversion (Macke 2024's pointwise) beside hp.x's
                {
                    const rvec_t us=R->UScalar(); std::vector<double> u1; for (size_t c=0;c<us.size();++c) u1.push_back(ToEV(us[c]));
                    rj["U1x1_eV"]=u1;
                    if (!R->group.empty()) rj["manifold"]=R->group;
                }
                json V=json::array();
                for (const auto& v : calc->InterSiteHubbardV(*R))
                    V.push_back({{"from",v.from},{"to",v.to},{"fromLabel",s0.labels[v.from]},{"toLabel",s0.labels[v.to]},
                                 {"R",{v.R.x,v.R.y,v.R.z}},{"d_bohr",v.distance},{"V_eV",ToEV(v.V)}});
                rj["V"]=V;
                std::ostringstream os; os<<"self-consistent chi over "<<s0.labels.size()<<" channels at "<<R->atQ.size()<<" q; U(eV)";
                for (double u : UeV) os<<" "<<u;
                pr.summary=os.str();
            }
            else { pr.summary="FAILED: "+R.Error().detail; rj["failure"]=R.Error().detail; }
            break;
        }
        case K::HubbardFiniteDifference:
        {
            std::vector<size_t> J=a.perturb; if (J.empty()) J.push_back(0);
            json fds=json::array(); bool ok=true;
            for (size_t j : J)
            {
                auto R=calc->HubbardFiniteDifferenceChi(j, a.alpha, stages.back().params);
                if (R) { std::vector<double> c; for (size_t i=0;i<R->chi.size();++i) c.push_back(R->chi[i]); fds.push_back({{"perturbed",j},{"chi",c},{"restored",R->restored}}); ok = ok && R->restored; }
                else   { fds.push_back({{"perturbed",j},{"failure",R.Error().details}}); ok=false; }
            }
            rj["fd"]=fds; pr.ok=ok; pr.summary=std::to_string(J.size())+" manifold(s) perturbed"; break;
        }
        case K::Gradient:
        {
            const auto S=calc->SizedSetup();
            const auto G=calc->Gradient(a.cell);
            json gates=json::array();
            for (const auto& g : G.gates)
                gates.push_back({{"name",g.title},{"threshold",g.threshold ? json(*g.threshold) : json(nullptr)},
                                 {"last",std::isfinite(g.last) ? json(g.last) : json(nullptr)},{"met",g.met ? json(*g.met) : json(nullptr)}});
            rj["gates"]=gates;   // what certified this gradient (the run's result.gates, controller 2026-12-01)
            rj["energy"]=G.point.energy;
            if (!G.missing.empty())
            {
                pr.ok=false; rj["failure"]=G.missing;
                std::string list; for (const auto& m : G.missing) list+=(list.empty() ? "" : "; ")+m;
                pr.summary="FAILED: no gradient: "+list; break;
            }
            PESGeometry ref;
            ref.cell=S->lattice.GetUnitCell().GetCellMatrix();
            S->structure->ForEachSite([&](int Z, const rvec3_t& r, bool){ ref.R.push_back(r); ref.Z.push_back(Z); });
            const std::vector<Symmetry::SymOp> ops=S->DetectedOps(S->lattice);
            double aMax=0.0;   // the map's symmetry check at the detection tolerance, in bohr (as MakeSolidGeometryRun)
            for (size_t j=1;j<=3;j++) aMax=std::max(aMax, std::sqrt((*ref.cell)(1,j)*(*ref.cell)(1,j)+(*ref.cell)(2,j)*(*ref.cell)(2,j)+(*ref.cell)(3,j)*(*ref.cell)(3,j)));
            const std::vector<rvec3_t>& F=*G.point.forces;
            rvec_t g; std::vector<rvec3_t> Fsym; std::optional<rmat3d_t> sigSym; size_t nInt=0, nCell=0, held=0;
            if (a.cell)
            {
                const CellWyckoffMap m(ref, ops, ElasticModel{}, 1e-4*aMax);
                g=m.Project(m.Start(), m.Gradient(m.Start(), G.point));
                Fsym=m.Internal().SymmetricPart(F); sigSym=m.SymmetricStressPart(*G.point.stress);
                nInt=m.InternalDimension(); nCell=m.CellDimension(); held=m.HeldModes();
            }
            else
            {
                const WyckoffMap m(ref, ops, 1e-4*aMax);
                g=m.Project(m.Start(), m.Gradient(m.Start(), G.point));
                Fsym=m.SymmetricPart(F); nInt=m.Dimension(); held=m.HeldModes();
            }
            double maxG=0.0, offF=0.0, offS=0.0;
            for (size_t i=0;i<g.size();++i) maxG=std::max(maxG, std::fabs(g[i]));
            json fj=json::array();
            for (size_t A=0;A<F.size();++A) { fj.push_back({F[A].x,F[A].y,F[A].z}); offF=std::max(offF, norm(F[A]-Fsym[A])); }
            rj["forces"]=fj;
            const double toGPa=ElasticModel::kHartreePerBohr3InGPa;
            if (G.point.stress)
            {
                const rmat3d_t& s=*G.point.stress;
                json sj=json::array(), sg=json::array();
                for (size_t i=1;i<=3;i++)
                {
                    sj.push_back({s(i,1),s(i,2),s(i,3)}); sg.push_back({s(i,1)*toGPa,s(i,2)*toGPa,s(i,3)*toGPa});
                    for (size_t j=1;j<=3;j++) offS=std::max(offS, std::fabs(s(i,j)-(*sigSym)(i,j)));
                }
                rj["stress"]=sj; rj["stress_GPa"]=sg; rj["pressure_GPa"]=-(s(1,1)+s(2,2)+s(3,3))/3.0*toGPa;
            }
            std::vector<double> gv; for (size_t i=0;i<g.size();++i) gv.push_back(g[i]);
            rj["map"]={{"groupOrder",ops.size()},{"wyckoffParameters",nInt},{"strains",nCell},{"heldModes",held},
                       {"units","bohr (q), Ha/bohr (g); q = the free Wyckoff parameters then the free strains (CellWyckoffMap)"}};
            rj["g"]=gv; rj["maxAbsG"]=maxG;
            rj["offGroup"]={{"maxForce",offF},{"maxStress",a.cell ? json(offS) : json(nullptr)}};
            std::ostringstream os;
            os<<std::setprecision(12)<<"E "<<G.point.energy<<" Ha; max|g| "<<std::scientific<<std::setprecision(3)<<maxG<<" Ha/bohr over "
              <<nInt<<" Wyckoff + "<<nCell<<" strain coordinate(s) of a "<<ops.size()<<"-op group; off-group |F| "<<offF;
            if (a.cell) os<<", |sigma| "<<offS<<" Ha/bohr^3; P "<<std::fixed<<std::setprecision(4)<<rj["pressure_GPa"].get<double>()<<" GPa";
            pr.summary=os.str(); pr.ok=true;
            std::cout<<"[gradient] "<<pr.summary<<std::endl;
            break;
        }
        case K::CoulombAudit: throw std::logic_error("deck: coulombAudit reached a cell's run (Resolve's pre-flight refuses it)");
        case K::Relax:   // the LAST action (Vet): the converged run moves into the geometry session as its first point
        {
            if (!out.converged) { pr.ok=false; pr.summary="SKIPPED: the run did not converge, so it has no point to start from"; break; }
            auto R=RunRelax(spec, a, std::move(calc), stages, out.revision);
            pr.ok=R.ok; pr.summary=R.summary;
            for (auto& [k,v] : R.record.items()) rj[k]=v;
            break;
        }
        case K::Displace:
        {
            json pj=json::array(); std::ostringstream os;
            const auto D=Displace(spec, a.points, control);
            pr.ok=D.ok;
            rj["reference"]={{"energy",D.E0 ? json(*D.E0) : json(nullptr)},{"iterations",D.it0}};
            if (!D.failure0.empty()) rj["reference"]["failure"]=D.failure0;
            for (size_t k=0;k<D.points.size();++k)
            {
                const auto& q=D.points[k];
                json x={{"atoms",a.points[k].atoms},{"delta",{a.points[k].delta.x,a.points[k].delta.y,a.points[k].delta.z}},{"iterations",q.iterations}};
                if (q.energy) { x["energy"]=*q.energy; if (D.E0) x["dE"]=*q.energy-*D.E0; }
                else          x["failure"]=q.failure;
                pj.push_back(x);
            }
            rj["points"]=pj;
            if (D.E0) os<<"reference "<<std::setprecision(12)<<*D.E0<<" Ha;"; else os<<"reference FAILED: "<<D.failure0<<";";
            os<<std::setprecision(6);
            for (const auto& q : D.points) { if (q.energy && D.E0) os<<" dE "<<std::scientific<<(*q.energy-*D.E0); else os<<" FAILED"; }
            pr.summary=os.str(); break;
        }
        case K::GridAudit:
        case K::EggBox:
        case K::MeshAudit:
        {
            auto xcRef=[&]
            {
                const auto S=calc->SizedSetup();
                return qcMesh::XCAuditReference(S->quadratureMesh, a.xcRefNRadial, a.xcRefAngularDegree, S->opts.solid.beckeLadder);
            };
            const auto O= a.kind==K::EggBox      ? calc->EggBox(a.shift)
                        : a.kind==K::MeshAudit ? calc->MeshAudit(xcRef())
                        :                          calc->GridAudit(a.referenceMargin);
            if (!O)
            {   // REFUSED ON RESOURCES (the audit RSS policy): nothing was built; the record carries the numbers and the escape
                const ResourceRefusal& r=O.Error();
                rj["refused"]=Describe(r.footprint, r.room); rj["escape"]=r.escape;
                pr.ok=false; pr.summary="REFUSED ON RESOURCES: "+r.Summary(); break;
            }
            const auto& R=O.Value();
            json t=json::array();
            for (const auto& x : R.terms) t.push_back({{"term",x.label},{"entries",x.entries},{"maxAbsDH",x.maxAbsΔH},{"dE",x.ΔE},
                                                       {"x",x.x},{"bound",x.bound},{"eta",x.eta},{"etaOn",x.etaOn},
                                                       {"trDdH",x.trDdH},{"sNormDH",x.sNormDH}});
            rj["reference"]=R.reference; rj["terms"]=t; rj["maxAbsDH"]=R.maxAbsΔH; rj["dE"]=R.ΔE;
            auto vj=[](const auto& vs) { json o=json::object(); for (const auto& v : vs) o[v.audit]={{"status",v.status},{"alias",v.alias}}; return o; };
            rj["verdicts"]=vj(R.runVerdicts); rj["referenceVerdicts"]=vj(R.referenceVerdicts);
            // ok = the audit MEETS THE RUN'S OWN TARGET on the run's own measure (lane H beta (c), 2026-11-07): max|dH_ij| <= eps for a client
            // that consumes matrix elements, |dE| <= eps N for an energy run -- the pilot's Target().  It used to stay the default true,
            // whatever the audit measured.  A run with no target (accuracy 0, stated rasters) has nothing to judge against: ok, and says so.
            const auto S=calc->SizedSetup();
            const ClientConsumes c=calc->Consumes();
            const double target=S->opts.accuracy.Target(c, S->structure->GetNumAtoms());
            const bool onH = c==ClientConsumes::MatrixElements;
            const double measured = onH ? R.maxAbsΔH : std::abs(R.ΔE);
            pr.ok = target<=0.0 || measured<=target;
            rj["target"]=target>0.0 ? json(target) : json(nullptr); rj["measure"]=onH ? "maxAbsDH" : "absDE";
            std::ostringstream os; os<<"vs "<<R.reference<<": max|dH_ij| "<<R.maxAbsΔH<<", dE "<<R.ΔE<<" Ha";
            if (target>0.0) os<<(pr.ok ? "  -- meets " : "  -- OVER ")<<(onH ? "max|dH_ij| " : "|dE| ")<<target<<" Ha (the run's target)";
            else            os<<"  (no accuracy target: not judged)";
            pr.summary=os.str(); break;
        }
        }
        rj["ok"]=pr.ok; rj["summary"]=pr.summary; results.push_back(rj);
        out.postSCF.push_back(pr);
    }
    deckTiming.Report();   // the run's `timing`, at its root: sorted by cost + PEAK RSS + SETUP / SCF TOTAL (what scripts/retake5a greps)
    std::cout<<"["<<stem<<"] "<<RunSummaryLine(out)<<std::endl;
    {   // fold the results into the record (the revision written before the run keeps the deck; `results` is what the run produced)
        std::ifstream in(out.revision); json rec=json::parse(in); in.close();
        rec["results"]={{"converged",out.converged},{"postSCF",results},{"run",out.run}};
        if (refused) rec["results"]["refusedOnResources"]=Describe(refused->footprint, refused->room);
        if (out.energy) rec["results"]["energy"]=*out.energy;
        if (out.energySigma0)   // a smeared run: `energy` is A=E-TS; a voltage reads this one
        {
            rec["results"]["energySigma0"]=*out.energySigma0;
            rec["results"]["energySigma0Formula"]=out.energySigma0Formula;
        }
        if (out.stopped) rec["results"]["stopped"]=out.summary;   // run control: resumable, and where the state went
        std::ofstream os(out.revision,std::ios::trunc); os<<rec.dump(2)<<"\n";
    }
    FileRunReport(out.revision);
    return out;
}

} // namespace qchem::deck
