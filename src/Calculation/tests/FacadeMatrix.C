// File: Calculation/tests/FacadeMatrix.C  THE FACADE PARITY MATRIX (doc/OOD-SOLID-Cleanup.md V-FACADE-MATRIX, user 2026-11-02:
// "if the OOD/SOLID decoupling was really working well for us there should be almost nothing that works for solids and not for
// molecules (or the other way around)").
//
// ONE parameterised test over {structure kind} x {capability}: every cell exists, so a capability that lands on one facade and not
// the others is a red cell in the sweep, not a GUI report.  A cell that cannot hold YET is an EXPECTED FAILURE naming its tracker
// row (kExpected below) -- and it is asserted to FAIL, so the day the row's work lands the cell goes red and forces the flip (the
// panel's WILL_FAIL rule, CLAUDE.md "Tests", carried to a unit test).  Never delete a cell; flip it.
//
// The fixtures are the cheapest of each kind that exercise a DFT run with every grid: the O atom (Gaussian, LDA), H2O (dzvp, GTH
// LDA: XC + PP quadratures + the auxiliary fit) and Si Γ (SIPP_SR, densityEcut 20) -- seconds each.
#include <gtest/gtest.h>
#include <cmath>
#include <exception>
#include <functional>
#include <algorithm>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <optional>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <vector>
#include <nlohmann/json.hpp>
import qchem.Calculation;   // Calculation::MakeLevels (the levels cell)
import qchem.StateView;     // the view cell
import qchem.ScalarFunction;
import qchem.MoleculeCalculation;
import qchem.AtomCalculation;
import qchem.SolidCalculation;
import qchem.Deck;
import qchem.Materials;
import qchem.Lattice_3D;
import qchem.Structure;
import qchem.StructureData;
import qchem.UnitCell;
import qchem.BasisSet.Gaussian.Point.Factory;   // BasisSetData::SIPP_SR
import qchem.SCFParams;
import qchem.SCFCap;                            // BoundedSCF (the outcome cell's failing attempt)
import qchem.RunControl;                        // RunControl, RunCommand (the run-control cell)
import qchem.Parallel;                          // ScopedWorkerThreads, CurrentThreads (the run-control cell)
import qchem.SCFIterator;                       // IterationRow
import qchem.SCFAccelerator.Factory;            // SCFAccelerators::Type, AcceleratorParams
import qchem.Reporting;
import qchem.Types;
import qchem.Testing.Scratch;   // ScratchDir: every file a test writes (CleanCode D-TEST-TMP-LEAK)

using namespace qchem;
using json  = nlohmann::json;   // the deck's
using rjson = report::json;      // the run report's (ordered)

namespace
{
enum class Kind       { Atom, Molecule, Solid };
enum class Capability
{
    PrepareFilesTheSetup,       //!< Prepare files basis.perIrrep + every grids.* entry in its own build run, before any SCF iteration
    ConvergeFilesTheScfHeader,  //!< a converge's run report holds scf.standard (the "what recipe am I running" header)
    AcceleratorKnobsArrive,     //!< every accelerator knob (the Ladder's switchAt included) reaches the accelerator built
    SaveRestartRoundTrips,      //!< a saved state restarts as an EXACT resume (the saved energy, in <= 3 iterations)
    DeckRoundTrips,             //!< a deck naming the structure builds the run, and its json reloads to the same deck
    LevelsAnswerTheState,       //!< the structure-neutral levels (Calculation::MakeLevels): ascending, Σ weight·f = N, at the k they belong to
    ViewMatchesTheLiveState,    //!< a saved state, DRAWN (StateView): rho, m, the levels and the orbitals equal the live run's; a moved atom,
                                //!< another basis, another kind and a missing file are REFUSED as Outcomes, never thrown
    SetupRefusesAnUnrealisableRequest,  //!< the setup's Admit door answers an unknown accelerator, an impossible spin and a foreign option
                                        //!< with a SetupRefusal naming its policy -- a value, never a throw and never a silent substitution
    ConvergeAnswersAnOutcome,           //!< Converge answers the ONE proof type (tCalculation<T>): an SCFFailure value for an attempt that
                                        //!< runs out, a Converged whose answers are the run's own (its typed density's charge, m = 0 unpolarized)
    EveryConvergeCheckpoints,           //!< a setup's saveStateTo is written by EVERY Converge, converged or not (the base's template method),
                                        //!< and the converged one is an exact resume of its own run
    ScheduleRunsOnEveryKind,            //!< Converge(schedule) runs a kT ramp on every kind and lands where its final stage alone lands; a stage
                                        //!< naming another setup is REFUSED by name (R7: the schedule is structure-neutral, V-FACADE-PARITY P4)
    StagesStateTheirAccelerator,        //!< each schedule stage builds on the accelerator IT states (DIIS, then GDM), a first stage's own
                                        //!< type replaces the one Prepare built on, both land where one stage does, and a type the setup's
                                        //!< own admission refuses is refused per stage, as a value (OOD "Per-stage accelerator", 2026-12-04)
    RunControlStopsAndSaves,            //!< a RUN CONTROL (qchem.RunControl) reaches every kind's SCF at each iteration's end: threads change,
                                        //!< a checkpoint saves and the run goes on, save-and-stop saves and ends it as StoppedByUser (no cap
                                        //!< report), the stop is reported through the test main's hook, and it is sticky for that calculation
    IterateDensityIsSampleable          //!< \c Calculation::MakeIterateDensity (the GUI's "⧉ Snapshot ρ") on every kind: it throws before the
                                        //!< first iteration, and from the observer at iteration 2 it is that iterate's output density (N
                                        //!< electrons, not yet the final rho); after the run it is the last attempt's density
};

//! THE EXPECTED FAILURES: the row whose work will make the cell hold; nullptr = the cell must hold now.
//! The SAME non-default Ladder knobs for every kind (V-FACADE-PARITY P0b-1: one accelerator block; the type is the options', P2).
AcceleratorOptions LadderKnobs()
{
    AcceleratorOptions a;
    a.diis.nProj=6; a.diis.engageBelowFD=0.05; a.diis.svTol=1e-8;
    a.ladder.gdm.trust=0.2; a.ladder.eThresh=1e-7; a.ladder.stall=4; a.ladder.floor=1e-9; a.ladder.switchAt=1e-5;
    return a;
}

const char* ExpectedFailure(Kind k, Capability c)
{
    switch (c)
    {
        // A solid's grids section is the raster LADDER's flat bag (grids.densityEcut, grids.ladder, ...), not one entry per grid
        // with its points: the ladder reporting itself as one grid is V-BS-RASTER's.
        case Capability::PrepareFilesTheSetup:      return k==Kind::Solid ? "V-BS-RASTER" : nullptr;
        case Capability::ConvergeFilesTheScfHeader: return nullptr;
        case Capability::AcceleratorKnobsArrive:    return nullptr;
        case Capability::SaveRestartRoundTrips:     return nullptr;   // V-FACADE-STATE landed for the atom and the molecule, 2026-11-09
        case Capability::DeckRoundTrips:            return nullptr;   // the molecule and the atom joined the deck (V-FACADE-PARITY P0c)
        case Capability::LevelsAnswerTheState:      return nullptr;
        case Capability::ViewMatchesTheLiveState:   return nullptr;
        case Capability::SetupRefusesAnUnrealisableRequest: return nullptr;   // the atom's setup and the solid's block type (V-FACADE-PARITY P1)
        case Capability::ConvergeAnswersAnOutcome:  return nullptr;   // one proof type for every kind (V-FACADE-PARITY P2)
        case Capability::EveryConvergeCheckpoints:  return nullptr;   // one template method for every kind (V-FACADE-PARITY P3)
        case Capability::ScheduleRunsOnEveryKind:   return nullptr;   // the schedule is the base's (V-FACADE-PARITY P4)
        case Capability::StagesStateTheirAccelerator: return nullptr;   // the molecule and the atom joined the solid (2026-12-04)
        case Capability::RunControlStopsAndSaves:   return nullptr;   // the poll is the base's (tCalculation::RunControlHook), every kind installs it
        case Capability::IterateDensityIsSampleable: return nullptr;  // a pure virtual on Calculation since 2026-12-10 (the atom joined)
    }
    return nullptr;
}

//! Every knob, at a NON-default value, so a knob that never arrives cannot pass by matching its default -- read back from the
//! OBJECT THAT USES IT: each accelerator files what it was BUILT with, one level into the context its builder opened (CLAUDE.md
//! "THE RUN REPORT"): the facade opens one `accelerators` row per accelerator it builds, the factory one `rungs` row per Ladder rung.
const rjson kLadder={{"type","Ladder"}, {"eThresh",1e-7}, {"stall",4}, {"floor",1e-9}, {"switchAt",1e-5},
                     {"rungs", rjson::array({ {{"type","DIIS"}, {"nProj",6}, {"engageBelowFD",0.05}, {"svTol",1e-8}},
                                              {{"type","GDM"},  {"trust",0.2}} })}};

//! Every key of \a want is in \a got with the same value (an object recursively, an array element by element); "" when so.
std::string Holds(const rjson& got, const rjson& want, const std::string& path)
{
    if (want.is_object())
    {
        if (!got.is_object()) return path+" is "+got.dump()+", not an object; ";
        std::string why;
        for (auto it=want.begin(); it!=want.end(); ++it)
            why+= got.contains(it.key()) ? Holds(got[it.key()], it.value(), path+"."+it.key()) : path+"."+it.key()+" is absent; ";
        return why;
    }
    if (want.is_array())
    {
        if (!got.is_array() || got.size()!=want.size()) return path+" is "+got.dump()+", asked "+want.dump()+"; ";
        std::string why;
        for (size_t i=0;i<want.size();i++) why+=Holds(got[i], want[i], path+"["+std::to_string(i)+"]");
        return why;
    }
    return got==want ? "" : path+" is "+got.dump()+", asked "+want.dump()+"; ";
}


//! The newest FILED run whose key starts with \a prefix (e.g. "<ID> build@"); null when none.
const rjson* FiledRun(const std::string& prefix)
{
    const auto& G=report::GlobalReport();
    const rjson* last=nullptr;
    for (auto it=G.begin(); it!=G.end(); ++it) if (it.key().rfind(prefix,0)==0) last=&it.value();
    return last;
}
std::string FiledKeys()
{
    std::string s;
    for (auto it=report::GlobalReport().begin(); it!=report::GlobalReport().end(); ++it) s+=" '"+it.key()+"'";
    return s.empty() ? " (none)" : s;
}

//! Each verdict below is "" when the capability HOLDS, else WHY it does not.
std::string SetupFiled(const rjson* build, const std::string& prefix, size_t rows)
{
    if (rows>0) return "Prepare ran "+std::to_string(rows)+" SCF iterations";
    if (!build) return "no filed '"+prefix+"' run; filed runs:"+FiledKeys();
    const rjson& b=*build;
    if (!b.contains("basis") || !b["basis"].contains("perIrrep") || b["basis"]["perIrrep"].empty()) return "no basis.perIrrep in the build run";
    for (const rjson& row : b["basis"]["perIrrep"])
        for (const char* k : {"irrep", "lambdaMin", "lambdaMax", "cond"})
            if (!row.contains(k)) return std::string("a basis.perIrrep row has no ")+k;
    if (!b["basis"].contains("conditioning")) return "no basis.conditioning in the build run";
    for (const char* k : {"lambdaMin", "lambdaMinAt", "cond", "condAt", "floor", "wouldDrop"})
        if (!b["basis"]["conditioning"].contains(k)) return std::string("basis.conditioning has no ")+k;
    if (!b.contains("hamiltonian") || b["hamiltonian"].empty()) return "no hamiltonian in the build run";
    const rjson& ham=b["hamiltonian"];
    if (!ham.contains("nonlinearMesh")) return "no hamiltonian.nonlinearMesh in the build run (a DFT run)";
    // A member of the Hamiltonian's context is a mesh, filed as built, or a term, filing its fit basis -- or `cache`, the bytes the tables
    // filled while it was built reported themselves under (doc/IntegralCacheOwnershipPlan.md S6: each store writes its own bytes as it fills).
    std::set<std::string> terms;
    for (auto it=ham.begin(); it!=ham.end(); ++it)
    {
        if (it.key()=="cache")
        {
            for (auto c=it->begin(); c!=it->end(); ++c)
                if (!c->is_number() || c->get<double>()<0.0) return "hamiltonian.cache."+c.key()+" is not a byte count or entry count";
            continue;
        }
        if (it.key()=="terms") continue;   // the term list, read below
        if (!it->is_object()) return "hamiltonian."+it.key()+" is neither a mesh nor a term";
        if (it->contains("coulombRoute") && !it->contains("fitbasis"))   // the exact four-centre J (the route policy's pick): a term that fits nothing
        {
            terms.insert(it->value("operator", ""));
            continue;
        }
        if (!it->contains("fitbasis"))
        {
            if (!it->contains("points") || (*it)["points"].get<long>()<=0) return "hamiltonian."+it.key()+" files no points";
            continue;
        }
        terms.insert(it->value("operator", ""));   // a term files its OPERATOR (D-REPORT-TREE-REVIEW D4); its section is the route's rule name
        for (const auto& fit : (*it)["fitbasis"])
            if (fit.value("role","").empty() || fit.value("name","").empty() || fit.value("nFunctions",0L)<=0)
                return "a hamiltonian."+it.key()+".fitbasis row is incomplete: "+fit.dump();
    }
    for (const char* op : {"Vee", "Vxc"}) if (!terms.count(op)) return std::string("no hamiltonian term with operator ")+op+" (its fitbasis, or an exact J's coulombRoute)";
    if (b.contains("scf") && b["scf"].contains("standard")) return "the build run holds an SCF header";
    // THE TERM LIST (Reporting R7): the Hamiltonian's terms by canonical name, one XC term and one kinetic term among them.
    if (!ham.contains("terms") || !ham["terms"].is_array()) return "no hamiltonian.terms in the build run";
    for (const char* name : {"Vxc_DFT", "Kinetic"})
        if (std::ranges::count(ham["terms"], rjson(name))!=1) return std::string("hamiltonian.terms does not name one ")+name+": "+ham["terms"].dump();
    // THE STRUCTURE: one row an atom, its element and position (the ion charge is checked beside each kind's structure).
    if (!b.contains("structure") || !b["structure"].contains("atoms")) return "no structure.atoms in the build run";
    if (b["structure"]["atoms"].size()!=b["structure"].value("nAtoms",size_t(0)) || b["structure"]["atoms"].empty()) return "structure.nAtoms does not count its rows";
    for (const rjson& a : b["structure"]["atoms"])
        for (const char* k : {"element", "x", "y", "z", "netCharge"})
            if (!a.contains(k)) return std::string("a structure.atoms row has no ")+k;
    return "";
}
template <class Calc> std::string ScfHeaderFiled(const rjson* run, const std::string& prefix, const Calc& calc)
{
    if (!run) return "no filed '"+prefix+"' run; filed runs:"+FiledKeys();
    if (!run->contains("scf") || !(*run)["scf"].contains("standard") || (*run)["scf"]["standard"].empty()) return "the run report has no scf.standard";
    for (const char* k : {"model", "pol", "nElectrons"})   // ONE HEADER, EVERY FACADE (D-REPORT-TREE-REVIEW B5)
        if (!(*run)["scf"]["standard"].contains(k)) return std::string("scf.standard has no ")+k;
    // ONE LEVEL IN, ONE SCHEMA (user ruling 2026-12-03): no run-root `result`; the run's own SCF files `scf.result`, with the common keys.
    if (run->contains("result")) return "the run report has a ROOT result (every SCF files its result one level in, under its scf scope)";
    if (!(*run)["scf"].contains("result")) return "the run's SCF files no scf.result";
    for (const char* k : {"converged", "iterations", "charge", "Eelec", "Etot", "gates"})
        if (!(*run)["scf"]["result"].contains(k)) return std::string("scf.result has no ")+k;
    // THE RUN'S TOTAL, ONE RECORD, EVERY KIND (user ruling 2026-12-17, option (c)): `scfTotal` where the run ends, beside the per-SCF results;
    // its iterations are the run's (IterationCount), the final SCF's own plus the shares it files, and its Etot is the answer's.
    if (!run->contains("scfTotal")) return "the run files no scfTotal";
    const rjson& t=(*run)["scfTotal"];
    for (const char* k : {"converged", "iterations", "Etot"}) if (!t.contains(k)) return std::string("scfTotal has no ")+k;
    if (t["iterations"].get<long>()!=(long)calc.IterationCount()) return "scfTotal.iterations "+t["iterations"].dump()+" is not IterationCount() "+std::to_string(calc.IterationCount());
    if (!t["converged"].get<bool>()) return "scfTotal says not converged";
    if (std::fabs(t["Etot"].get<double>()-calc.Result()->Energy())>1e-12) return "scfTotal.Etot is not the answer's energy";
    const long shares=t.value("pilotIterations",0L)+t.value("stoppedStageIterations",0L);
    if (t["iterations"].get<long>()!=(*run)["scf"]["result"]["iterations"].get<long>()+shares)
        return "scfTotal.iterations is not the run's own scf.result plus its shares: "+t.dump();
    return "";
}
std::string AcceleratorFiled(const rjson* build, const std::string& prefix)
{
    if (!build) return "no filed '"+prefix+"' run; filed runs:"+FiledKeys();
    if (!build->contains("accelerators") || (*build)["accelerators"].empty()) return "the build run files no accelerators row";
    return Holds((*build)["accelerators"].back(), kLadder, "accelerators[last]");
}
std::string DeckBuilds(const json& payload)
{
    try
    {
        deck::RunSpec spec; deck::FromJson(payload, spec);
        const json once=deck::ToJson(spec);
        deck::RunSpec again; deck::FromJson(once, again);
        if (deck::ToJson(again)!=once) return "the deck's json does not reload to the same deck";
        auto calc=deck::Prepare(spec);
        if (!calc) return "deck::Prepare returned nothing";
        // the test may cast to the concrete facade (CLAUDE.md: unit tests may cheat); P2's tCalculation gives every kind one query
        bool ran=false;
        if (auto* s=dynamic_cast<const SolidCalculation*>(calc.get()))         ran=s->DidConverge();
        else if (auto* m=dynamic_cast<const MoleculeCalculation*>(calc.get())) ran=m->IsConverged();
        else if (auto* a=dynamic_cast<const AtomCalculation*>(calc.get()))     ran=a->IsConverged();
        else return "deck::Prepare built an unknown facade";
        if (ran) return "deck::Prepare ran the SCF";
        return "";
    }
    catch (const std::exception& e) { return std::string("the deck refuses it: ")+e.what(); }
}

//! One structure kind's facade, driven the same way for every capability.
class FacadeProbe
{
public:
    virtual ~FacadeProbe() = default;
    virtual std::string PrepareFilesTheSetup()      = 0;
    virtual std::string ConvergeFilesTheScfHeader() = 0;
    virtual std::string AcceleratorKnobsArrive()    = 0;
    virtual std::string SaveRestartRoundTrips()     = 0;
    virtual std::string DeckRoundTrips()            = 0;
    virtual std::string LevelsAnswerTheState()      = 0;
    virtual std::string ViewMatchesTheLiveState()   = 0;
    virtual std::string SetupRefusesAnUnrealisableRequest() = 0;
    virtual std::string ConvergeAnswersAnOutcome()  = 0;
    virtual std::string EveryConvergeCheckpoints()  = 0;
    virtual std::string ScheduleRunsOnEveryKind()   = 0;
    virtual std::string StagesStateTheirAccelerator() = 0;
    virtual std::string RunControlStopsAndSaves()   = 0;
    virtual std::string IterateDensityIsSampleable() = 0;

    std::string Check(Capability c)
    {
        switch (c)
        {
            case Capability::PrepareFilesTheSetup:      return PrepareFilesTheSetup();
            case Capability::ConvergeFilesTheScfHeader: return ConvergeFilesTheScfHeader();
            case Capability::AcceleratorKnobsArrive:    return AcceleratorKnobsArrive();
            case Capability::SaveRestartRoundTrips:     return SaveRestartRoundTrips();
            case Capability::DeckRoundTrips:            return DeckRoundTrips();
            case Capability::LevelsAnswerTheState:      return LevelsAnswerTheState();
            case Capability::ViewMatchesTheLiveState:   return ViewMatchesTheLiveState();
            case Capability::SetupRefusesAnUnrealisableRequest: return SetupRefusesAnUnrealisableRequest();
            case Capability::ConvergeAnswersAnOutcome:  return ConvergeAnswersAnOutcome();
            case Capability::EveryConvergeCheckpoints:  return EveryConvergeCheckpoints();
            case Capability::ScheduleRunsOnEveryKind:   return ScheduleRunsOnEveryKind();
            case Capability::StagesStateTheirAccelerator: return StagesStateTheirAccelerator();
            case Capability::RunControlStopsAndSaves:   return RunControlStopsAndSaves();
            case Capability::IterateDensityIsSampleable: return IterateDensityIsSampleable();
        }
        return "unknown capability";
    }
};

//! The refusal's claim, for every kind: \a admit (a setup's Admit door) answers a refusal VALUE, filed under \a policy -- never a throw,
//! never a setup.  "" when so.
template <class F> std::string RefusedBy(const std::string& what, const std::string& policy, F&& admit)
{
    try
    {
        const auto r=admit();
        if (r) return what+": ADMITTED; ";
        if (r.Error().policy!=policy) return what+": refused by "+r.Error().policy+" ("+r.Error().reason+"), not "+policy+"; ";
        return "";
    }
    catch (const std::exception& e) { return what+": THREW ("+e.what()+") instead of answering a refusal; "; }
}

//! THE OUTCOME'S CLAIM, for every kind (V-FACADE-PARITY P2): on a Prepare'd \a calc, a ONE-iteration attempt (the setup's scf, edited:
//! R10) answers an SCFFailure VALUE (never a throw, never a proof) that counts its iteration; a converged attempt (the setup's scf as it
//! stands) answers the proof, and \c Result() re-reads
//! the same outcome.  The proof's answers are the run's own: Energy = its terms' total, TotalCharge = \a N = its TYPED density's charge
//! (\c tDM_CD<T>, no cast), and m(r) the zero field on these unpolarized runs (R2: a field, never a null).  "" when so.
template <class C> std::string AnswersAnOutcome(C& calc, double N)
{
    std::ostringstream why;
    // THE LAST ATTEMPT, through the T-free base (user 2026-12-10): every kind draws rho and m the same way, as a ChargeDensity::ρ.
    const Calculation& base=calc;
    try { (void)base.LastAttemptDensity(); why << "LastAttemptDensity answered before any attempt; "; } catch (const std::logic_error&) {}
    try { (void)base.LastAttemptSpinDensity(); why << "LastAttemptSpinDensity answered before any attempt; "; } catch (const std::logic_error&) {}
    try
    {
        qchem::BoundedSCF bounded("the outcome cell's FAILING attempt: one iteration, so Converge must answer an SCFFailure");
        auto r=calc.Converge([](SCFParams& p){ p.NMaxIter=1; });
        // A failed attempt has no answers but still a picture: its rho, with its charge, through the T-free face.
        const ChargeDensity::ρ& rho=base.LastAttemptDensity();
        if (std::fabs(rho.GetTotalCharge()-N)>1e-6) why << "the failed attempt's drawn rho holds " << rho.GetTotalCharge() << " electrons, the run has " << N << "; ";
        if (base.LastAttemptSpinDensity()(rvec3_t(0.31,0.17,-0.12))!=0.0) why << "the failed attempt's m(r) is not zero on an UNPOLARIZED run; ";
        if (r) why << "a 1-iteration attempt answered a proof; ";
        else if (r.Error().iterations!=1) why << "the failure counts " << r.Error().iterations << " iterations, not 1; ";
        // V-FACADE-HOIST (a): every kind keeps its last iterate's row, so a run that misses its gates says by how much.
        if (!r && r.Error().details.find("the last iterate: ")==std::string::npos)
            why << "the failure does not state the last iterate's gates: " << r.Error().details << "; ";
        if (calc.Result()) why << "Result() after the failed attempt answered a proof; ";
    }
    catch (const std::exception& e) { why << "the failing attempt THREW (" << e.what() << ") instead of answering an SCFFailure; "; }
    auto r=calc.Converge();
    if (!r) return why.str()+"the full attempt did not converge: "+r.Error().details;
    auto again=calc.Result();
    if (!again) return why.str()+"Result() after a converged attempt answered a failure: "+again.Error().details;
    if (again->Energy()!=r->Energy()) why << "Result()'s energy " << again->Energy() << " is not Converge's " << r->Energy() << "; ";
    if (std::fabs(r->Energy()-r->EnergyTerms().GetTotalEnergy())>0.0) why << "Energy() is not EnergyTerms()' total; ";
    if (std::fabs(r->TotalCharge()-N)>1e-6) why << "TotalCharge " << std::setprecision(12) << r->TotalCharge() << ", the run has " << N << "; ";
    if (std::fabs(r->Density().GetTotalCharge()-r->TotalCharge())>1e-6)
        why << "the typed density holds " << r->Density().GetTotalCharge() << " electrons, the proof says " << r->TotalCharge() << "; ";
    for (const rvec3_t& p : {rvec3_t(0,0,0), rvec3_t(0.31,0.17,-0.12), rvec3_t(1.1,0.53,0.21)})
        if (r->SpinDensity()(p)!=0.0) why << "m(r) is " << r->SpinDensity()(p) << " on an UNPOLARIZED run; ";
    if (r->IterationCount()==0) why << "the proof counts 0 iterations; ";
    if (&base.LastAttemptDensity()!=static_cast<const ChargeDensity::ρ*>(&r->Density())) why << "a converged run's last attempt is not its proof's density; ";
    return why.str();
}

//! THE CHECKPOINT'S CLAIM, for every kind (V-FACADE-PARITY P3): on a Prepare'd \a calc whose setup states \c saveStateTo = \a path, a
//! ONE-iteration attempt (not converged) writes it -- the net covers a failed SCF too -- and the converged attempt writes it again, a
//! state its own run judges an EXACT resume (no differences).  Each attempt is the base's \c Converge, so no kind can skip the step.
template <class C> std::string Checkpoints(C& calc, const std::string& path)
{
    std::ostringstream why;
    std::filesystem::remove(path);
    {
        qchem::BoundedSCF bounded("the checkpoint cell's UNCONVERGED attempt: one iteration, whose state must still be saved");
        (void)calc.Converge([](SCFParams& p){ p.NMaxIter=1; });
    }
    if (!std::filesystem::exists(path)) why << "an unconverged attempt wrote no checkpoint to " << path << "; ";
    std::filesystem::remove(path);
    auto r=calc.Converge();
    if (!r) return why.str()+"the full attempt did not converge: "+r.Error().details;
    if (!std::filesystem::exists(path)) return why.str()+"a converged attempt wrote no checkpoint to "+path;
    auto judged=calc.JudgeState(path);
    // V-FACADE-HOIST (a): the state records the residual it was saved at (else every restart prints "saved residual not recorded").
    if (auto saved=ReadState(path); !saved) why << "the checkpoint does not read back: " << saved.Error().details << "; ";
    else if (!std::isfinite(saved->summary.densityChange)) why << "the checkpoint records no density change (its saved residual); ";
    std::filesystem::remove(path);
    if (!judged) why << "the checkpoint does not judge against its own run: " << judged.Error().details << "; ";
    else if (!judged->empty()) why << "the checkpoint is not an exact resume of its own run: " << judged->front() << "; ";
    return why.str();
}

//! A SCRIPTED run control: the commands it answers at each poll (1-based); an empty poll answers nothing.
class ScriptedControl : public RunControl
{
public:
    explicit ScriptedControl(std::vector<std::vector<RunCommand>> script) : itsScript(std::move(script)) {}
    std::vector<RunCommand> Poll() override {return itsPolls<itsScript.size() ? itsScript[itsPolls++] : (++itsPolls, std::vector<RunCommand>{});}
    size_t Polls() const {return itsPolls;}
private:
    std::vector<std::vector<RunCommand>> itsScript;
    size_t itsPolls=0;
};

//! For its scope the cap/stop hook COUNTS the stop reports instead of failing the test (the main's ADD_FAILURE hook is put back on exit).
class CaptureStops
{
public:
    CaptureStops()  {qchem::SetSCFCapHook([this](const std::string& what){ itsReports.push_back(what); });}
    ~CaptureStops() {qchem::SetSCFCapHook([](const std::string& what){ ADD_FAILURE() << what; });}
    std::vector<std::string> itsReports;
};

//! THE RUN-CONTROL CLAIM, for every kind (OpenWork "Run control", user 2026-11-25).  On a Prepare'd \a calc handed a scripted control:
//! poll 1 changes the threads, poll 2 checkpoints to \a ckpt, poll 3 saves-and-stops to \a stop.  The SCF must end at iteration 3 as
//! \c StoppedByUser (both files written; no cap report, ONE stop report through the main's hook, naming the save), the threads must be
//! the commanded ones, and a second \c Converge must end at once, stopped still (sticky).  Then a FRESH run of the same setup must judge
//! the stopped state as its own (a restartable file) and converge (a stop is per calculation, not process-wide).
template <class C> std::string ControlledByRunControl(C& calc, C& fresh, const std::string& ckpt, const std::string& stop)
{
    std::ostringstream why;
    std::filesystem::remove(ckpt); std::filesystem::remove(stop);
    const qchem::ScopedWorkerThreads restore(1, 1);   // the SetThreads below changes the process's counts: put them back after
    RunCommand threads; threads.kind=RunCommand::Kind::SetThreads; threads.threads={2, 1};
    RunCommand check;   check.kind=RunCommand::Kind::Checkpoint;   check.path=ckpt;
    RunCommand save;    save.kind=RunCommand::Kind::SaveAndStop;   save.path=stop;
    auto control=std::make_shared<ScriptedControl>(std::vector<std::vector<RunCommand>>{{threads}, {check}, {save}});
    calc.Control(control);
    std::vector<std::string> reports;
    {
        CaptureStops capture;
        auto r=calc.Converge();
        if (r) return "a save-and-stop at poll 3 answered a CONVERGED proof (the run converged in <= 3 iterations: pick a slower case)";
        if (r.Error().why!=SCFFailure::Why::StoppedByUser) why << "the stopped run answered why=" << int(r.Error().why) << ", not StoppedByUser: " << r.Error().details << "; ";
        if (control->Polls()!=3) why << "the SCF polled " << control->Polls() << " times, not 3 (stopped at the end of iteration 3); ";
        if (r.Error().details.find("state saved to "+stop)==std::string::npos) why << "the stop does not name its saved state: " << r.Error().details << "; ";
        if (qchem::CurrentThreads().openmp!=2) why << "SetThreads(2) left WorkerThreads at " << qchem::CurrentThreads().openmp << "; ";
        if (!calc.Stopped()) why << "Stopped() is false after a stop; ";
        auto again=calc.Converge();
        if (again || again.Error().why!=SCFFailure::Why::StoppedByUser) why << "a second Converge of the stopped calculation was not StoppedByUser (not sticky); ";
        if (control->Polls()!=3) why << "the second Converge polled again (" << control->Polls() << "): a stopped calculation runs no SCF; ";
        reports=capture.itsReports;
    }
    if (reports.size()!=1) why << reports.size() << " reports through the main's hook, not ONE stop report; ";
    else if (reports[0].find("STOPPED by run control")==std::string::npos) why << "the hook's report is not the stop: " << reports[0] << "; ";
    if (!std::filesystem::exists(ckpt)) why << "the checkpoint wrote no " << ckpt << "; ";
    if (!std::filesystem::exists(stop)) return why.str()+"save-and-stop wrote no "+stop;
    auto judged=fresh.JudgeState(stop);
    if (!judged) why << "a fresh run of the same setup does not judge the stopped state as its own: " << judged.Error().details << "; ";
    auto f=fresh.Converge();
    if (!f) why << "a fresh calculation after another one's stop did not converge (a stop leaked past its calculation): " << f.Error().details << "; ";
    std::filesystem::remove(ckpt); std::filesystem::remove(stop);
    return why.str();
}

//! THE CURRENT ITERATE'S CLAIM, for every kind (\c Calculation::MakeIterateDensity; the GUI's "⧉ Snapshot ρ").  On a Prepare'd \a calc
//! with \a N electrons: both faces THROW before any iteration; sampled from the observer at iteration 2 (the compute thread, as the binding
//! does) the density holds N electrons and at a point is not yet the final density; m(r) of an unpolarized run is 0 there; after the run
//! the iterate is the last attempt's density (the stage's end files the same last diagonalisation).
template <class C> std::string IterateSampled(C& calc, double N)
{
    std::ostringstream why;
    const Calculation& base=calc;   // the face the binding reads
    bool threw=false;
    try { (void)base.MakeIterateDensity(); } catch (const std::logic_error&) { threw=true; }
    if (!threw) why << "MakeIterateDensity answered before any iteration; ";
    threw=false;
    try { (void)base.MakeIterateSpinDensity(); } catch (const std::logic_error&) { threw=true; }
    if (!threw) why << "MakeIterateSpinDensity answered before any iteration; ";
    const rvec3_t probe(0.31,0.17,-0.12);
    double charge=0, rhoAt=0, mAt=1; size_t seen=0;
    calc.OnIteration([&](const SCFIterator::IterationRow& row)
    {
        if (row.iteration!=2) return;
        ++seen;
        const auto rho=base.MakeIterateDensity();
        charge=rho->GetTotalCharge(); rhoAt=(*rho)(probe);
        mAt=(*base.MakeIterateSpinDensity())(probe);
    });
    auto r=calc.Converge();
    calc.OnIteration({});
    if (!r) return why.str()+"the run did not converge: "+r.Error().details;
    if (seen!=1) return why.str()+"the observer saw iteration 2 "+std::to_string(seen)+" times (the run converged in < 2 iterations?)";
    if (std::fabs(charge-N)>1e-6*N) why << "iteration 2's density holds " << std::setprecision(12) << charge << " electrons, not " << N << "; ";
    if (mAt!=0.0) why << "m(r) of an unpolarized iterate is " << mAt << "; ";
    const double rhoFinal=base.LastAttemptDensity()(probe);
    if (std::fabs(rhoAt-rhoFinal)<=1e-12*std::fabs(rhoFinal)) why << "iteration 2's rho at a point is already the final one (" << rhoAt << "); ";
    const double rhoLast=(*base.MakeIterateDensity())(probe);
    if (std::fabs(rhoLast-rhoFinal)>1e-12*std::fabs(rhoFinal))
        why << "after the run the iterate's rho " << std::setprecision(16) << rhoLast << " is not the last attempt's " << rhoFinal << "; ";
    return why.str();
}

//! The schedule's claim, for every kind (R7): a two-stage kT ramp (hot, then the setup's own settings) on \a ramped lands within 1e-6 Ha of
//! the one-stage schedule of its final stage on \a direct (a fresh run on the same setup: both pilot alike, so the ramp's only difference is
//! where the final stage STARTS), and a stage carrying a setup edit (no kind applies one yet) is refused by name before it runs, as a value.
template <class C> std::string Scheduled(C& ramped, C& direct, const SCFParams& base)
{
    std::ostringstream why;
    SCFParams hot=base; hot.SmearingkT=0.01;   // Ha: a hot stage that smears the frontier, then the cold finish
    auto r=ramped.Converge({SCFStage{.params=hot}, SCFStage{.params=base}});
    if (!r) return "the kT ramp did not converge: "+r.Error().details;
    const double Eramp=r->Energy();
    auto d=direct.Converge({SCFStage{.params=base}});
    if (!d) return "the one-stage schedule did not converge: "+d.Error().details;
    std::cout << "[schedule cell] ramp E=" << std::setprecision(12) << Eramp << " direct E=" << d->Energy()
              << " |dE|=" << std::fabs(Eramp-d->Energy()) << std::endl;
    if (std::fabs(Eramp-d->Energy())>1e-6) why << "the ramp lands at " << Eramp << ", its final stage alone at " << d->Energy() << "; ";
    auto refused=ramped.Converge({SCFStage{.params=base, .edit={.spin=SpinGroup::UnPolarized}}});   // a deck can reach it: a value, never a throw
    if (refused) why << "a stage with a setup edit RAN; ";
    else if (refused.Error().why!=SCFFailure::Why::StageRefused || refused.Error().details.find("StageSetup")==std::string::npos)
        why << "refused for another reason: " << refused.Error().details << "; ";
    return why.str();
}

//! The round trip's claim, for every kind (the solid's): an EXACT resume lands on the saved energy to 1e-8 within 3 iterations.
std::string Resumed(bool converged, double E, double Esaved, size_t iters, size_t itersSaved, const std::optional<RestartSummary>& how)
{
    std::ostringstream why;
    if (!converged) why << "the restart did not converge; ";
    if (!how) why << "the restart does not report what it did (RestartedFrom); ";
    else if (!how->exact) { why << "a WARM start, not an exact resume:"; for (const auto& w : how->warm) why << " [" << w << "]"; why << "; "; }
    if (std::fabs(E-Esaved)>1e-8) why << "resumed at " << std::setprecision(12) << E << ", saved " << Esaved << "; ";
    if (iters>3) why << "the resume took " << iters << " iterations (the reference " << itersSaved << ")";
    return why.str();
}

//! Every accelerator type built in a filed run, in tree order (an `accelerators` row anywhere: a stage's row, the pilot's rebuild).
void BuiltAccelerators(const rjson& j, std::vector<std::string>& out)
{
    if (j.is_object())
        for (auto it=j.begin(); it!=j.end(); ++it)
        {
            if (it.key()=="accelerators" && it->is_array()) { for (const rjson& a : *it) out.push_back(a.value("type", "?")); continue; }
            BuiltAccelerators(*it, out);
        }
    else if (j.is_array()) for (const rjson& e : j) BuiltAccelerators(e, out);
}
std::string Joined(const std::vector<std::string>& v) {std::string s; for (const auto& t : v) s+=(s.empty() ? "" : ",")+t; return s;}

//! The per-stage accelerator's claim, for every kind.  \a prepare builds a calculation on the setup's DIIS, INSIDE the caller's open run
//! (so the run files every accelerator built).  A DIIS stage then a GDM stage build exactly those, in that order (stage 0 reuses the
//! prepared DIIS graph); a one-stage schedule on the Ladder replaces the prepared DIIS graph by a Ladder one from the same seed; both
//! land within 1e-6 Ha of each other; and a stage on \a unvetted (when the kind refuses one: Null for a molecule or an atom) is refused by
//! name, as a value.  \a restart (the kind's PrepareRestart on the same DIIS setup) resumes the DIIS -> GDM state with a first stage on the
//! Ladder: the rebuild keeps the RESTORED start, so it is still an exact resume (to 1e-8, within 3 iterations).  (The first stage is the Ladder.  It was chosen
//! because GDM from a molecule's SAD seed was refused at its first iterate on this H2O; fixed 2026-12-07, gate
//! DZVP_H2O.LDA_GDM_ConvergesFromItsSADSeed.)
template <class C> std::string StagedAccelerators(const std::function<std::unique_ptr<C>()>& prepare,
                                                  const std::function<std::unique_ptr<C>(const std::string&)>& restart, const SCFParams& base,
                                                  const std::string& id, std::optional<SCFAccelerators::Type> unvetted, const std::string& refusedBy,
                                                  const std::function<std::unique_ptr<C>()>& prepareTight=nullptr)
{
    using T=SCFAccelerators::Type;
    std::ostringstream why;
    double Estaged=0.0, Efirst=0.0;
    size_t staged2=0;   // the GDM stage's iterations, the resume's reference
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("facade_matrix_staged_"+std::to_string(std::hash<std::string>{}(id))+".h5");
    const auto built=[&](const std::string& run){ std::vector<std::string> t; if (const rjson* f=FiledRun(run+"@")) BuiltAccelerators(*f, t); return t; };
    {
        report::Run run(id+" staged");
        auto calc=prepare();
        auto r=calc->Converge({SCFStage{.params=base, .accelerator=T::DIIS}, SCFStage{.params=base, .accelerator=T::GDM}});
        if (!r) return "the DIIS -> GDM schedule did not converge: "+r.Error().details;
        Estaged=r->Energy();
        staged2=calc->IterationCount();
        calc->SaveState(path);
    }
    if (const auto t=built(id+" staged"); t.size()<2 || t.front()!="DIIS" || t.back()!="GDM" || std::count(t.begin(), t.end(), "DIIS")!=1)
        why << "the DIIS -> GDM schedule built [" << Joined(t) << "], not one DIIS then GDM; ";
    {
        report::Run run(id+" first");
        auto calc=prepare();
        auto r=calc->Converge({SCFStage{.params=base, .accelerator=T::Ladder}});
        if (!r) return why.str()+"a first stage on the Ladder (Prepare built on DIIS) did not converge: "+r.Error().details;
        Efirst=r->Energy();
    }
    if (const auto t=built(id+" first"); t.size()<2 || t.front()!="DIIS" || std::count(t.begin(), t.end(), "DIIS")!=1 || t[1]!="Ladder"
                                         || std::count(t.begin(), t.end(), "Ladder")!=int(t.size())-1)
        why << "a first stage on the Ladder built [" << Joined(t) << "], not Prepare's DIIS then the Ladder only; ";
    std::cout << "[staged accelerator cell] DIIS->GDM E=" << std::setprecision(12) << Estaged << " first-stage Ladder E=" << Efirst
              << " |dE|=" << std::fabs(Estaged-Efirst) << "; built: staged [" << Joined(built(id+" staged")) << "], first ["
              << Joined(built(id+" first")) << "] (a pilot round's rebuild inside a stage adds that stage's type)" << std::endl;
    if (std::fabs(Estaged-Efirst)>1e-6) why << "DIIS -> GDM lands at " << Estaged << ", a first-stage Ladder at " << Efirst << "; ";
    if (restart)
    {
        auto calc=restart(path);
        std::filesystem::remove(path);
        if (!calc) return why.str()+"the restart of the DIIS -> GDM state was refused";
        auto r=calc->Converge({SCFStage{.params=base, .accelerator=T::Ladder}});
        if (!r) why << "a restored first stage on the Ladder did not converge: " << r.Error().details << "; ";
        else if (const std::string w=Resumed(true, r->Energy(), Estaged, calc->IterationCount(), staged2, calc->RestartedFrom()); !w.empty())
            why << "a restored first stage on the Ladder is not an exact resume: " << w << "; ";
    }
    else std::filesystem::remove(path);
    if (prepareTight)   // a pilot round INSIDE the stage (a tight eps raises the grids): its rebuild keeps the stage's type, not the setup's
    {
        {
            report::Run run(id+" piloted");
            auto calc=prepareTight();
            auto r=calc->Converge({SCFStage{.params=base, .accelerator=T::Ladder}});
            if (!r) why << "a tight-eps first stage on the Ladder did not converge: " << r.Error().details << "; ";
        }
        const auto t=built(id+" piloted");
        std::cout << "[staged accelerator cell] tight eps, first-stage Ladder built [" << Joined(t) << "]" << std::endl;
        if (std::count(t.begin(), t.end(), "Ladder")<2) why << "a tight-eps Ladder stage rebuilt no pilot round ([" << Joined(t) << "]): the claim is untested; ";
        if (t.empty() || t.front()!="DIIS" || std::count(t.begin(), t.end(), "DIIS")!=1)
            why << "a pilot round inside the Ladder stage rebuilt on another type: [" << Joined(t) << "]; ";
    }
    if (unvetted)
    {
        auto calc=prepare();
        auto r=calc->Converge({SCFStage{.params=base, .accelerator=*unvetted}});
        if (r) why << "a stage on " << NameOf(*unvetted) << " RAN; ";
        else if (r.Error().why!=SCFFailure::Why::StageRefused || r.Error().details.find(refusedBy)==std::string::npos)
            why << "a stage on " << NameOf(*unvetted) << " was refused for another reason: " << r.Error().details << "; ";
    }
    return why.str();
}


//! The levels' claim, for every kind: a non-empty list, ascending in e, holding the run's \a N electrons (Σ weight·f, to 1e-8), every
//! level at a k the run has (\a gamma: all of them at Γ), and no level holding negative charge.
std::string LevelsHold(const Calculation& c, double N, bool gamma)
{
    const auto levels=c.MakeLevels();
    std::ostringstream why;
    if (levels.empty()) return "no levels";
    double sum=0.0;
    for (size_t i=0;i<levels.size();i++)
    {
        const auto& L=levels[i];
        if (i>0 && L.e<levels[i-1].e) why << "level " << i << " is below level " << i-1 << "; ";
        if (L.occupation<-1e-12) why << "level " << i << " holds " << L.occupation << " electrons; ";
        if (gamma && (L.k.x!=0.0 || L.k.y!=0.0 || L.k.z!=0.0)) why << "level " << i << " is off Γ; ";
        sum+=L.weight*L.occupation;
    }
    if (std::fabs(sum-N)>1e-8) why << "Σ weight·f = " << std::setprecision(12) << sum << ", the run has " << N << " electrons; ";
    return why.str();
}

//! Points around the origin, off every symmetry element (a field that vanished on a mirror would compare as 0 = 0).
const std::vector<rvec3_t>& ProbePoints()
{
    static const std::vector<rvec3_t> pts={{0.0,0.0,0.0}, {0.31,0.17,-0.12}, {1.1,0.53,0.21}, {-0.74,0.41,0.93}, {0.05,-1.2,0.6}, {2.3,-0.4,1.7}};
    return pts;
}
std::string Agree(const char* what, const ScalarFunction<double>& live, const ScalarFunction<double>& drawn)
{
    std::ostringstream why;
    for (const rvec3_t& r : ProbePoints())
    {
        const double a=live(r), b=drawn(r);
        if (!(std::fabs(a-b)<=1e-12*std::max(1.0, std::fabs(a))))
            why << what << " at (" << r.x << "," << r.y << "," << r.z << "): live " << std::setprecision(16) << a << ", drawn " << b << "; ";
    }
    return why.str();
}
//! THE VIEW'S CLAIM, for every kind: a view of the state \a live saved draws what \a live draws -- rho and m at the probe points to
//! 1e-12 (relative), the SAME level list (e, occupation, spin, k, weight, label: bit-equal, it is the saved data), and each orbital the
//! live run samples (\a liveOrbital(i), null = not sampled live) to 1e-12.  Every other level's orbital answers an Outcome, never a throw.
std::string ViewMatches(const StateView& v, const Calculation& live, const ScalarFunction<double>& rho, const ScalarFunction<double>& m,
                        const std::function<const ScalarFunction<double>*(size_t)>& liveOrbital)
{
    std::ostringstream why;
    why << Agree("rho", rho, v.Density()) << Agree("m", m, v.SpinDensity());
    const auto L=live.MakeLevels();
    const auto& V=v.GetLevels();
    if (L.size()!=V.size()) return why.str()+"the view has "+std::to_string(V.size())+" levels, the live run "+std::to_string(L.size());
    for (size_t i=0;i<L.size();i++)
    {
        const auto& a=L[i]; const auto& b=V[i];
        if (a.e!=b.e || a.occupation!=b.occupation || a.spin!=b.spin || a.weight!=b.weight || a.label!=b.label
            || a.k.x!=b.k.x || a.k.y!=b.k.y || a.k.z!=b.k.z)
            { why << "level " << i << ": live " << a.label << " e=" << a.e << " f=" << a.occupation << ", drawn " << b.label << " e=" << b.e
                  << " f=" << b.occupation << "; "; break; }
        try
        {
            auto o=v.Orbital(i);
            if (const ScalarFunction<double>* phi=liveOrbital(i))
            {
                if (!o) why << "level " << i << "'s orbital was refused: " << o.Error().details << "; ";
                else    why << Agree(("orbital "+std::to_string(i)).c_str(), *phi, **o);
            }
        }
        catch (const std::exception& e) { why << "level " << i << "'s orbital THREW: " << e.what() << "; "; }
    }
    try { (void)v.Orbital(L.size()); }   // out of range: an Outcome
    catch (const std::exception& e) { why << "an out-of-range orbital THREW: " << e.what() << "; "; }
    if (!v.Judgement().exact) { why << "the view of the run's own state is not exact:"; for (const auto& w : v.Judgement().warm) why << " [" << w << "]"; why << "; "; }
    return why.str();
}
using ViewCall = std::function<Outcome<std::unique_ptr<StateView>, RestartRefusal>()>;
//! A view that MUST BE REFUSED with \a why (and, when \a mention is not empty, a reason that says it) -- as an Outcome: a throw fails.
std::string Refused(const std::string& what, const ViewCall& view, RestartRefusal::Why why, const std::string& mention="")
{
    try
    {
        auto r=view();
        if (r) return what+" was drawn, not refused; ";
        if (r.Error().why!=why) return what+" was refused for the wrong reason: "+r.Error().details+"; ";
        if (!mention.empty() && r.Error().details.find(mention)==std::string::npos)
            return what+"'s refusal does not say '"+mention+"': "+r.Error().details+"; ";
        return "";
    }
    catch (const std::exception& e) { return what+" THREW instead of refusing: "+e.what()+"; "; }
}
//! The view, opened the way a GUI opens it: inside the caller's run, under its "view" section (the view reports one level in).
Outcome<std::unique_ptr<StateView>, RestartRefusal> Opened(const std::string& run, const ViewCall& view)
{
    report::Run r(run);
    report::Section s("view");
    return view();
}
//! The view's report, filed under the caller's "view" section.
std::string ViewFiled(const std::string& run)
{
    const rjson* f=FiledRun(run+"@");
    if (!f) return "no filed '"+run+"@' run; filed runs:"+FiledKeys();
    if (!f->contains("view")) return "the view filed no 'view' section";
    for (const char* k : {"state", "converged", "energy", "exact", "warm", "electrons", "levels"})
        if (!(*f)["view"].contains(k)) return std::string("the view section has no ")+k;
    return "";
}

class AtomProbe : public FacadeProbe
{
    static constexpr int Z=8;
    static RunOptions Options() {return {.model=Model::LDA, .atom={.type=AtomType::Gaussian}};}
    static std::string ID() {return Atom(Z, 0.0, rvec3_t(0,0,0)).ID();}
public:
    std::string PrepareFilesTheSetup() override
    {
        size_t rows=0;
        { report::Run run(ID()+" build"); if (auto b=AtomCalculation::Prepare(AtomSetup::Resolve(Z, 0, Options()), [&](const SCFIterator::IterationRow&){ rows++; }); !b) return "Prepare refused: "+b.Error().reason; }   // the probe is the DRIVER: it opens the runs, the facade writes into them (user ruling D)
        return SetupFiled(FiledRun(ID()+" build@"), ID()+" build@", rows);
    }
    std::string ConvergeFilesTheScfHeader() override
    {
        std::unique_ptr<AtomCalculation> calc;
        { report::Run run(ID()); calc=AtomCalculation::Prepare(AtomSetup::Resolve(Z, 0, Options())).TakeValue(); (void)calc->Converge(); }
        if (!calc->IsConverged()) return "the O atom did not converge";
        return ScfHeaderFiled(FiledRun(ID()+"@"), ID()+"@", *calc);
    }
    std::string AcceleratorKnobsArrive() override
    {
        // The atom states its type and its knobs where every kind does: the options' type and the typed block (its json escape hatch was
        // retired 2026-12-03, OOD "Atom options").
        RunOptions o=Options();
        o.accelerator=SCFAccelerators::Type::Ladder;
        { report::Run run(ID()+" build"); if (auto b=AtomCalculation::Prepare(AtomSetup::Resolve(Z, 0, o, LadderKnobs())); !b) return "Prepare refused: "+b.Error().reason; }
        return AcceleratorFiled(FiledRun(ID()+" build@"), ID()+" build@");
    }
    std::string SaveRestartRoundTrips() override
    {
        qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
        const std::string path=scratch.File("facade_matrix_o_atom.h5");
        auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(Z, 0, Options())).TakeValue(); (void)calc->Converge();
        if (!calc->IsConverged()) return "the O atom reference did not converge";
        calc->SaveState(path);
        auto restarted=AtomCalculation::Restart(path, AtomSetup::Resolve(Z, 0, Options()));
        std::filesystem::remove(path);
        if (!restarted) return "the restart was refused: "+restarted.Error().details;
        return Resumed((*restarted)->IsConverged(), (*restarted)->Energy(), calc->Energy(), (*restarted)->IterationCount(),
                       calc->IterationCount(), (*restarted)->RestartedFrom());
    }
    std::string DeckRoundTrips()        override {return DeckBuilds({{"structure","B"}});}   // the atom molecules.json carries
    std::string LevelsAnswerTheState() override
    {
        auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(Z, 0, Options())).TakeValue(); (void)calc->Converge();
        if (!calc->IsConverged()) return "the O atom did not converge";
        return LevelsHold(*calc, Z, true);
    }
    //! The atom samples no orbital by level index (its Orbital(i) counts occupied orbitals), so rho, m and the levels are compared,
    //! and every level's orbital must answer.  Refused: another element's spec, a missing file.
    std::string ViewMatchesTheLiveState() override
    {
        qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
        const std::string path=scratch.File("facade_matrix_view_o_atom.h5");
        auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(Z, 0, Options())).TakeValue(); (void)calc->Converge();
        if (!calc->IsConverged()) return "the O atom did not converge";
        calc->SaveState(path);
        auto v=Opened("O view", [&]{ return AtomCalculation::ViewState(path, AtomSetup::Resolve(Z, 0, Options())); });
        std::string why;
        if (!v) why="the atom's own state was refused: "+v.Error().details+"; ";
        else
        {
            why+=ViewMatches(**v, *calc, calc->Result()->Density(), ZeroField(), [](size_t){ return (const ScalarFunction<double>*)nullptr; });
            for (size_t i=0;i<(*v)->GetLevels().size();i++)
                if (!(*v)->Orbital(i)) why+="level "+std::to_string(i)+"'s orbital was refused; ";
            why+=ViewFiled("O view");
        }
        why+=Refused("N's spec on O's state", [&]{ return AtomCalculation::ViewState(path, AtomSetup::Resolve(7, 0, Options())); }, RestartRefusal::Why::Mismatch);
        std::filesystem::remove(path);
        why+=Refused("a missing file", [&]{ return AtomCalculation::ViewState(path, AtomSetup::Resolve(Z, 0, Options())); }, RestartRefusal::Why::Unreadable);
        return why;
    }
    std::string ConvergeAnswersAnOutcome() override
    {
        auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(Z, 0, Options())).TakeValue();
        return AnswersAnOutcome(*calc, Z);
    }
    std::string EveryConvergeCheckpoints() override
    {
        qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
        const std::string path=scratch.File("facade_matrix_checkpoint_o_atom.h5");
        RunOptions o=Options(); o.saveStateTo=path;
        auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(Z, 0, o)).TakeValue();
        return Checkpoints(*calc, path);
    }
    std::string RunControlStopsAndSaves() override
    {
        auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(Z, 0, Options())).TakeValue();
        auto fresh=AtomCalculation::Prepare(AtomSetup::Resolve(Z, 0, Options())).TakeValue();
        qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
        return ControlledByRunControl(*calc, *fresh, scratch.File("facade_matrix_runctl_ckpt_atom.h5"), scratch.File("facade_matrix_runctl_stop_atom.h5"));
    }
    std::string IterateDensityIsSampleable() override
    {
        auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(Z, 0, Options())).TakeValue();
        return IterateSampled(*calc, double(Z));
    }
    std::string ScheduleRunsOnEveryKind() override
    {
        auto ramped=AtomCalculation::Prepare(AtomSetup::Resolve(Z, 0, Options())).TakeValue();
        auto direct=AtomCalculation::Prepare(AtomSetup::Resolve(Z, 0, Options())).TakeValue();
        return Scheduled(*ramped, *direct, Options().scf);
    }
    std::string StagesStateTheirAccelerator() override
    {
        return StagedAccelerators<AtomCalculation>([]{ return AtomCalculation::Prepare(AtomSetup::Resolve(Z, 0, Options())).TakeValue(); },
            [](const std::string& path){ auto r=AtomCalculation::PrepareRestart(path, AtomSetup::Resolve(Z, 0, Options()), Options().scf);
                                         return r ? r.TakeValue() : nullptr; },
                                                   Options().scf, ID(), SCFAccelerators::Type::Null, "AcceleratorType",
            []{ RunOptions o=Options(); o.accuracy.eps=1e-8; return AtomCalculation::Prepare(AtomSetup::Resolve(Z, 0, o)).TakeValue(); });
    }
    std::string SetupRefusesAnUnrealisableRequest() override
    {
        std::string why;
        why+=RefusedBy("the Null accelerator", "AcceleratorType", [&]{ RunOptions o=Options(); o.accelerator=SCFAccelerators::Type::Null; return AtomSetup::Admit(Atom(Z), o); });
        why+=RefusedBy("the Kerker mixer", "DensityMixerGSpace", [&]{ RunOptions o=Options(); o.scf.Mixer=SCFParams::Mixing::Kerker; o.scf.KerkerG0=0.8; return AtomSetup::Admit(Atom(Z), o); });
        why+=RefusedBy("a stated multiplicity", "ForeignOption", [&]{ RunOptions o=Options(); o.multiplicity=3; return AtomSetup::Admit(Atom(Z), o); });
        why+=RefusedBy("two atoms", "AtomStructure", [&]{ return AtomSetup::Admit(StructureData::GetMolecule("H2O"), Options()); });
        return why;
    }
};

class MoleculeProbe : public FacadeProbe
{
    static std::shared_ptr<const MoleculeSetup> Setup(const AcceleratorOptions& acc={}, SCFAccelerators::Type type=SCFAccelerators::Type::Auto,
                                                      const std::string& saveStateTo="")
    {
        return MoleculeSetup::Resolve(StructureData::GetMolecule("H2O"), {.model=Model::LDA, .pp="gth-lda-valence", .accelerator=type,
                                      .saveStateTo=saveStateTo, .molecule={.basis="dzvp"}}, acc);
    }
    static std::string ID() {return StructureData::GetMolecule("H2O").ID();}
public:
    std::string PrepareFilesTheSetup() override
    {
        size_t rows=0;
        { report::Run run(ID()+" build"); if (auto b=MoleculeCalculation::Prepare(Setup(), [&](const SCFIterator::IterationRow&){ rows++; }); !b) return "Prepare refused: "+b.Error().reason; }
        return SetupFiled(FiledRun(ID()+" build@"), ID()+" build@", rows);
    }
    std::string ConvergeFilesTheScfHeader() override
    {
        std::unique_ptr<MoleculeCalculation> calc;
        { report::Run run(ID()); calc=MoleculeCalculation::Prepare(Setup()).TakeValue(); (void)calc->Converge(); }
        if (!calc->IsConverged()) return "H2O did not converge";
        return ScfHeaderFiled(FiledRun(ID()+"@"), ID()+"@", *calc);
    }
    std::string AcceleratorKnobsArrive() override
    {
        { report::Run run(ID()+" build"); if (auto b=MoleculeCalculation::Prepare(Setup(LadderKnobs(), SCFAccelerators::Type::Ladder)); !b) return "Prepare refused: "+b.Error().reason; }
        return AcceleratorFiled(FiledRun(ID()+" build@"), ID()+" build@");
    }
    std::string SaveRestartRoundTrips() override
    {
        qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
        const std::string path=scratch.File("facade_matrix_h2o.h5");
        const auto setup=Setup();
        auto calc=MoleculeCalculation::Prepare(setup).TakeValue(); (void)calc->Converge();
        auto saved=calc->Result();
        if (!saved) return "the H2O reference did not converge: "+saved.Error().details;
        calc->SaveState(path);
        auto restarted=MoleculeCalculation::Restart(path, Setup());   // a FRESH setup: its mesh is adopted from the state
        std::filesystem::remove(path);
        if (!restarted) return "the restart was refused: "+restarted.Error().details;
        return Resumed((*restarted)->IsConverged(), (*restarted)->Energy(), saved->Energy(), (*restarted)->IterationCount(),
                       saved->IterationCount(), (*restarted)->RestartedFrom());
    }
    //! The probe's own H2O run, as a deck: the molecule's `basis` is the solid's key, read into RunOptions::Molecule.
    std::string DeckRoundTrips()        override
    {
        return DeckBuilds({{"structure","H2O"}, {"model","LDA"}, {"pp","gth-lda-valence"}, {"basis",{{"data","dzvp"}}}});
    }
    //! Plus the molecule's own field-carrying list: index i there is index i here (the binding samples orbital i by it).
    std::string LevelsAnswerTheState() override
    {
        auto calc=MoleculeCalculation::Prepare(Setup()).TakeValue(); (void)calc->Converge();
        if (!calc->IsConverged()) return "H2O did not converge";
        std::string why=LevelsHold(*calc, 8.0, true);   // GTH: O 6 + 2 H
        const auto neutral=calc->MakeLevels();
        const auto& fields=calc->GetLevels();
        if (fields.size()!=neutral.size()) return why+"GetLevels has "+std::to_string(fields.size())+" levels, MakeLevels "+std::to_string(neutral.size());
        for (size_t i=0;i<fields.size();i++)
            if (fields[i].e!=neutral[i].e || fields[i].label!=neutral[i].label || !fields[i].phi)
                return why+"GetLevels["+std::to_string(i)+"] is not MakeLevels["+std::to_string(i)+"]";
        return why;
    }
    //! H2O: rho, m and EVERY orbital (the live GetLevels' fields).  O2 triplet: the spin channels (m is not zero).  Refused: one H
    //! moved by 0.01 bohr (the refusal names the atom and the remedy), the spherical basis, an atom's state, a missing file.
    std::string ViewMatchesTheLiveState() override
    {
        qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
        const std::string path=scratch.File("facade_matrix_view_h2o.h5"), path2=scratch.File("facade_matrix_view_o2.h5"),
                          atomPath=scratch.File("facade_matrix_view_atom.h5");
        std::string why;
        {
            auto calc=MoleculeCalculation::Prepare(Setup()).TakeValue(); (void)calc->Converge();
            if (!calc->IsConverged()) return "H2O did not converge";
            calc->SaveState(path);
            auto v=Opened("H2O view", [&]{ return MoleculeCalculation::ViewState(path, Setup()); });
            if (!v) why+="H2O's own state was refused: "+v.Error().details+"; ";
            else
            {
                const auto& fields=calc->GetLevels();
                why+=ViewMatches(**v, *calc, calc->Result()->Density(), calc->Result()->SpinDensity(),
                                 [&](size_t i){ return i<fields.size() ? fields[i].phi : nullptr; });
                why+=ViewFiled("H2O view");
            }
        }
        {
            const auto o2=MoleculeSetup::Resolve(StructureData::GetMolecule("O2"),
                                                 {.multiplicity=3, .model=Model::LDA, .pp="gth-lda-valence", .molecule={.basis="dzvp"}});
            auto calc=MoleculeCalculation::Prepare(o2).TakeValue(); (void)calc->Converge();
            if (!calc->IsConverged()) return why+"O2 (triplet) did not converge";
            calc->SaveState(path2);
            auto v=MoleculeCalculation::ViewState(path2, o2);
            if (!v) why+="O2's own state was refused: "+v.Error().details+"; ";
            else
            {
                const auto& fields=calc->GetLevels();
                why+=ViewMatches(**v, *calc, calc->Result()->Density(), calc->Result()->SpinDensity(),
                                 [&](size_t i){ return i<fields.size() ? fields[i].phi : nullptr; });
                if (std::fabs((*v)->SpinDensity()(rvec3_t(0.3,0.2,0.1)))<1e-6) why+="O2's drawn m is ~0 near the bond: the channels did not arrive; ";
            }
        }
        {
            Molecule moved;
            size_t a=0;
            const auto h2o=StructureData::GetMolecule("H2O");   // held: Sites() is a VIEW, it must not outlive its structure
            for (const Site& site : h2o.Sites())
            {
                Site m=site;
                if (a++==1) m.R.x+=0.01;
                moved.Insert(m);
            }
            const auto movedSetup=MoleculeSetup::Resolve(moved, {.model=Model::LDA, .pp="gth-lda-valence", .molecule={.basis="dzvp"}});
            why+=Refused("H2O with H 1 moved 0.01 bohr", [&]{ return MoleculeCalculation::ViewState(path, movedSetup); },
                         RestartRefusal::Why::Mismatch, "atom 1 is 0.01 bohr");
            why+=Refused("H2O with H 1 moved 0.01 bohr", [&]{ return MoleculeCalculation::ViewState(path, movedSetup); },
                         RestartRefusal::Why::Mismatch, "reopen the run's own spec, or continue from this run");
        }
        {
            const auto spherical=MoleculeSetup::Resolve(StructureData::GetMolecule("H2O"),
                                                        {.model=Model::LDA, .pp="gth-lda-valence", .molecule={.basis="dzvp", .angular=Angular::Spherical}});
            why+=Refused("the spherical basis", [&]{ return MoleculeCalculation::ViewState(path, spherical); }, RestartRefusal::Why::Mismatch);
        }
        {
            auto atom=AtomCalculation::Prepare(AtomSetup::Resolve(8, 0, {.model=Model::LDA, .atom={.type=AtomType::Gaussian}})).TakeValue(); (void)atom->Converge();
            atom->SaveState(atomPath);
            why+=Refused("an atom's state", [&]{ return MoleculeCalculation::ViewState(atomPath, Setup()); }, RestartRefusal::Why::Kind);
        }
        for (const auto& p : {path, path2, atomPath}) std::filesystem::remove(p);
        why+=Refused("a missing file", [&]{ return MoleculeCalculation::ViewState(path, Setup()); }, RestartRefusal::Why::Unreadable);
        return why;
    }
    std::string ConvergeAnswersAnOutcome() override
    {
        auto calc=MoleculeCalculation::Prepare(Setup()).TakeValue();
        return AnswersAnOutcome(*calc, 8.0);   // H2O's 8 valence electrons (gth-lda-valence)
    }
    std::string EveryConvergeCheckpoints() override
    {
        qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
        const std::string path=scratch.File("facade_matrix_checkpoint_h2o.h5");
        auto calc=MoleculeCalculation::Prepare(Setup({}, SCFAccelerators::Type::Auto, path)).TakeValue();
        return Checkpoints(*calc, path);
    }
    std::string RunControlStopsAndSaves() override
    {
        auto calc=MoleculeCalculation::Prepare(Setup()).TakeValue();
        auto fresh=MoleculeCalculation::Prepare(Setup()).TakeValue();
        qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
        return ControlledByRunControl(*calc, *fresh, scratch.File("facade_matrix_runctl_ckpt_h2o.h5"), scratch.File("facade_matrix_runctl_stop_h2o.h5"));
    }
    std::string IterateDensityIsSampleable() override
    {
        auto calc=MoleculeCalculation::Prepare(Setup()).TakeValue();
        return IterateSampled(*calc, 8.0);
    }
    std::string ScheduleRunsOnEveryKind() override
    {
        auto ramped=MoleculeCalculation::Prepare(Setup()).TakeValue();
        auto direct=MoleculeCalculation::Prepare(Setup()).TakeValue();
        std::string why=Scheduled(*ramped, *direct, SCFParams{});
        // a stage stating a mixer a molecule cannot run is refused by name, as a value (policy DensityMixerGSpace, per stage)
        SCFParams kerker; kerker.Mixer=SCFParams::Mixing::Kerker; kerker.KerkerG0=0.8;
        auto k=MoleculeCalculation::Prepare(Setup()).TakeValue()->Converge({SCFStage{.params=kerker}});
        if (k) why+="a Kerker stage RAN on a molecule; ";
        else if (k.Error().why!=SCFFailure::Why::StageRefused || k.Error().details.find("DensityMixerGSpace")==std::string::npos)
            why+="a Kerker stage was refused for another reason: "+k.Error().details+"; ";
        return why;
    }
    std::string StagesStateTheirAccelerator() override
    {
        return StagedAccelerators<MoleculeCalculation>([]{ return MoleculeCalculation::Prepare(Setup()).TakeValue(); },
            [](const std::string& path){ auto r=MoleculeCalculation::PrepareRestart(path, Setup()); return r ? r.TakeValue() : nullptr; },
                                                       SCFParams{}, ID(), SCFAccelerators::Type::Null, "AcceleratorType",
            []{ return MoleculeCalculation::Prepare(MoleculeSetup::Resolve(StructureData::GetMolecule("H2O"), {.model=Model::LDA,
                        .pp="gth-lda-valence", .accuracy=AccuracyTarget(1e-7), .molecule={.basis="dzvp"}})).TakeValue(); });
    }
    std::string SetupRefusesAnUnrealisableRequest() override
    {
        const Molecule h2o=StructureData::GetMolecule("H2O");
        const RunOptions o={.model=Model::LDA, .pp="gth-lda-valence", .molecule={.basis="dzvp"}};
        std::string why;
        why+=RefusedBy("the Null accelerator", "AcceleratorType", [&]{ RunOptions d=o; d.accelerator=SCFAccelerators::Type::Null; return MoleculeSetup::Admit(h2o, d); });
        why+=RefusedBy("Kerker-preconditioned Pulay", "DensityMixerGSpace", [&]{ RunOptions d=o; d.scf.Mixer=SCFParams::Mixing::Pulay; d.scf.KerkerG0=0.8; d.scf.PulayDepth=8; return MoleculeSetup::Admit(h2o, d); });
        why+=RefusedBy("an Auto mixer with a Pulay depth it would drop", "DensityMixerGSpace", [&]{ RunOptions d=o; d.scf.PulayDepth=8; return MoleculeSetup::Admit(h2o, d); });
        {   // Pulay on D (KerkerG0 0) runs on a molecule beside GDM: admitted.  Beside the default DIIS it is two extrapolators (R1.1), which the
            // iterator threw at its first Iterate until policy DensityMixer (2026-12-16; lane G's GUI re-run): refused, as is Pulay with no depth.
            RunOptions d=o; d.scf.Mixer=SCFParams::Mixing::Pulay; d.scf.PulayDepth=8; d.accelerator=SCFAccelerators::Type::GDM;
            if (!MoleculeSetup::Admit(h2o, d)) why+="Pulay on D (KerkerG0 0) beside GDM was refused on a molecule; ";
        }
        why+=RefusedBy("Pulay on D beside the default DIIS", "DensityMixer", [&]{ RunOptions d=o; d.scf.Mixer=SCFParams::Mixing::Pulay; d.scf.PulayDepth=8; return MoleculeSetup::Admit(h2o, d); });
        why+=RefusedBy("Pulay with no depth", "DensityMixer", [&]{ RunOptions d=o; d.scf.Mixer=SCFParams::Mixing::Pulay; d.accelerator=SCFAccelerators::Type::GDM; return MoleculeSetup::Admit(h2o, d); });
        why+=RefusedBy("a doublet on 8 valence electrons", "SpinMultiplicity", [&]{ RunOptions d=o; d.multiplicity=2; return MoleculeSetup::Admit(h2o, d); });
        why+=RefusedBy("a stated Nelec", "ForeignOption", [&]{ RunOptions d=o; d.Nelec=8; return MoleculeSetup::Admit(h2o, d); });
        return why;
    }
};

class SolidProbe : public FacadeProbe
{
    static SCFParams Params()
    {
        SCFParams p;
        p.NMaxIter=80; p.MinΔρPerElectron=1e-7; p.MinΔE=1e-10; p.MinΔFD=std::nullopt; p.MinVirial=std::nullopt; p.MinFD=std::nullopt;   // off (a Gate of 1e30 would be a LIVE gate)
        return p;
    }
    static std::shared_ptr<const SolidSetup> Setup(SCFAccelerators::Type type=SCFAccelerators::Type::Auto,
                                                   const AcceleratorOptions& acc={}, const std::string& saveStateTo="")
    {
        const auto mat=Materials::Get("Si_diamond");
        RunOptions o; o.Nelec=8; o.species=mat.species; o.solid.densityEcut=20.0; o.label="matrix"; o.accelerator=type;
        o.scf=Params();   // Converge()'s settings are the setup's (R10)
        o.saveStateTo=saveStateTo;
        return SolidSetup::Resolve(Lattice_3D(*mat.cell, ivec3_t(1,1,1)),
                                   GaussianBasisRecipe{.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, o, acc);
    }
    static std::string ID(const SolidSetup& s) {return s.structure->ID();}
public:
    std::string PrepareFilesTheSetup() override
    {
        const auto setup=Setup();
        size_t rows=0;
        { report::Run run(ID(*setup)+" build"); if (auto b=SolidCalculation::Prepare(setup, [&](const auto&){ rows++; }); !b) return "Prepare refused: "+b.Error().reason; }
        return SetupFiled(FiledRun(ID(*setup)+" build@"), ID(*setup)+" build@", rows);
    }
    std::string ConvergeFilesTheScfHeader() override
    {
        const auto setup=Setup();
        std::unique_ptr<SolidCalculation> calc;
        { report::Run run(ID(*setup)); calc=SolidCalculation::Prepare(setup).TakeValue(); (void)calc->Converge(); }
        if (!calc->DidConverge()) return "Si Γ did not converge";
        return ScfHeaderFiled(FiledRun(ID(*setup)+"@"), ID(*setup)+"@", *calc);
    }
    std::string AcceleratorKnobsArrive() override
    {
        const auto setup=Setup(SCFAccelerators::Type::Ladder, LadderKnobs());
        { report::Run run(ID(*setup)+" build"); if (auto b=SolidCalculation::Prepare(setup); !b) return "Prepare refused: "+b.Error().reason; }
        return AcceleratorFiled(FiledRun(ID(*setup)+" build@"), ID(*setup)+" build@");
    }
    std::string SaveRestartRoundTrips() override
    {
        qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
        const std::string path=scratch.File("facade_matrix_si.h5");
        const auto setup=Setup();
        auto calc=SolidCalculation::Prepare(setup).TakeValue(); (void)calc->Converge();
        auto saved=calc->Result();
        if (!saved) return "the Si Γ reference did not converge: "+saved.Error().details;
        calc->SaveState(path);
        auto restarted=SolidCalculation::Restart(path, setup, Params());
        std::filesystem::remove(path);
        if (!restarted) return "the restart was refused: "+restarted.Error().details;
        auto r=(*restarted)->Result();
        if (!r) return "the restart did not converge: "+r.Error().details;
        std::ostringstream why;
        if (std::fabs(r->Energy()-saved->Energy())>1e-8) why << "resumed at " << r->Energy() << ", saved " << saved->Energy() << "; ";
        if (r->IterationCount()>3) why << "the resume took " << r->IterationCount() << " iterations (the reference " << saved->IterationCount() << ")";
        return why.str();
    }
    std::string DeckRoundTrips() override
    {
        return DeckBuilds({{"structure","Si_diamond"}, {"basis",{{"data","SIPP_SR"}}}, {"solid",{{"densityEcut",20.0}}}});
    }
    std::string LevelsAnswerTheState() override
    {
        auto calc=SolidCalculation::Prepare(Setup()).TakeValue(); (void)calc->Converge();
        if (!calc->DidConverge()) return "Si Γ did not converge";
        return LevelsHold(*calc, 8.0, true);   // two Si, 4 valence each
    }
    //! Si Γ: rho, m and the levels (the solid samples no orbital live; each level's orbital must answer an Outcome).  THE POSITIONS
    //! ROUND TRIP (controller condition 2, 2026-11-13): a deck whose structure is INLINE with an off-symmetry fraction runs and saves,
    //! its json is written and re-read, and the state is drawn on the re-read spec -- an exact resume of the positions, bit for bit.
    std::string ViewMatchesTheLiveState() override
    {
        qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
        const std::string path=scratch.File("facade_matrix_view_si.h5"), deckPath=scratch.File("facade_matrix_view_si_deck.h5");
        std::string why;
        {
            auto calc=SolidCalculation::Prepare(Setup()).TakeValue(); (void)calc->Converge();
            auto r=calc->Result();
            if (!r) return "Si Γ did not converge: "+r.Error().details;
            calc->SaveState(path);
            auto v=Opened("Si view", [&]{ return SolidCalculation::ViewState(path, Setup()); });
            if (!v) why+="Si's own state was refused: "+v.Error().details+"; ";
            else
            {
                why+=ViewMatches(**v, *calc, r->Density(), r->SpinDensity(), [](size_t){ return (const ScalarFunction<double>*)nullptr; });
                why+=ViewFiled("Si view");
            }
            std::filesystem::remove(path);
        }
        try
        {
            const json inlineSi={{"lattice",{{"type","CubicF"},{"a",10.26}}},
                                 {"atoms",{{{"el","Si"},{"frac",{0.0,0.0,0.0}}}, {{"el","Si"},{"frac",{0.25,0.2503333333333333,1.0/3.0-0.0833}}}}}};
            const json payload={{"structure",inlineSi}, {"basis",{{"data","SIPP_SR"}}}, {"solid",{{"densityEcut",20.0}}},
                                {"state",{{"save",deckPath}}}};
            deck::RunSpec spec; deck::FromJson(payload, spec);
            auto calc=deck::PrepareAs<SolidCalculation>(spec);
            auto ok=calc->Converge(deck::ScheduleToRun(spec));
            if (!ok) return why+"the inline Si deck did not converge";
            const std::string text=deck::ToJson(spec).dump(2);   // what Run writes as the revision
            deck::RunSpec again; deck::FromJson(json::parse(text), again);
            auto v=deck::View(again, deckPath);
            if (!v) why+="the re-read deck's state was REFUSED (the positions did not round-trip?): "+v.Error().details+"; ";
            else if ((*v)->Judgement().maxDisplacement!=0.0)
                why+="the re-read deck's positions moved "+std::to_string((*v)->Judgement().maxDisplacement)+" bohr; ";
            std::filesystem::remove(deckPath);
        }
        catch (const std::exception& e) { why+=std::string("the inline deck round trip threw: ")+e.what()+"; "; }
        return why;
    }
    std::string ConvergeAnswersAnOutcome() override
    {
        auto calc=SolidCalculation::Prepare(Setup()).TakeValue();
        return AnswersAnOutcome(*calc, 8.0);
    }
    std::string EveryConvergeCheckpoints() override
    {
        qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
        const std::string path=scratch.File("facade_matrix_checkpoint_si.h5");
        auto calc=SolidCalculation::Prepare(Setup(SCFAccelerators::Type::Auto, {}, path)).TakeValue();
        return Checkpoints(*calc, path);
    }
    std::string RunControlStopsAndSaves() override
    {
        auto calc=SolidCalculation::Prepare(Setup()).TakeValue();
        auto fresh=SolidCalculation::Prepare(Setup()).TakeValue();
        qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
        return ControlledByRunControl(*calc, *fresh, scratch.File("facade_matrix_runctl_ckpt_si.h5"), scratch.File("facade_matrix_runctl_stop_si.h5"));
    }
    std::string IterateDensityIsSampleable() override
    {
        auto calc=SolidCalculation::Prepare(Setup()).TakeValue();
        return IterateSampled(*calc, 8.0);
    }
    std::string ScheduleRunsOnEveryKind() override
    {
        auto ramped=SolidCalculation::Prepare(Setup()).TakeValue();
        auto direct=SolidCalculation::Prepare(Setup()).TakeValue();
        return Scheduled(*ramped, *direct, Params());
    }
    std::string StagesStateTheirAccelerator() override
    {
        // The solid's setup runs Auto (Null on a cold stage); every stage's type is its own already, and Null is a solid's to run.
        const auto setup=Setup(SCFAccelerators::Type::DIIS);
        return StagedAccelerators<SolidCalculation>([&]{ return SolidCalculation::Prepare(setup).TakeValue(); },
            // The restored first stage (OpenWork 3H "A solid's restored first stage on another accelerator re-seeds", closed by the
            // standing-graph rule, lane B 2026-12-16: it rebuilds from the restored state, exact as judged).
            [&](const std::string& path){ auto r=SolidCalculation::PrepareRestart(path, setup, Params()); return r ? r.TakeValue() : nullptr; },
            Params(), ID(*setup), std::nullopt, "");
    }
    std::string SetupRefusesAnUnrealisableRequest() override
    {
        const auto mat=Materials::Get("Si_diamond");
        const Lattice_3D lat(*mat.cell, ivec3_t(1,1,1));
        const GaussianBasisRecipe recipe{.data=BasisSet::Gaussian::BasisSetData::SIPP_SR};
        RunOptions o; o.species=mat.species; o.solid.densityEcut=20.0; o.label="matrix";
        std::string why;
        why+=RefusedBy("a singlet on 7 electrons", "SpinMultiplicity", [&]{ RunOptions d=o; d.Nelec=7; d.charge=1; d.multiplicity=1; return SolidSetup::Admit(lat, recipe, d); });
        why+=RefusedBy("a molecule's basis", "ForeignOption", [&]{ RunOptions d=o; d.molecule.basis="dzvp"; return SolidSetup::Admit(lat, recipe, d); });
        return why;
    }
};

std::unique_ptr<FacadeProbe> Probe(Kind k)
{
    switch (k)
    {
        case Kind::Atom:     return std::make_unique<AtomProbe>();
        case Kind::Molecule: return std::make_unique<MoleculeProbe>();
        case Kind::Solid:    return std::make_unique<SolidProbe>();
    }
    return nullptr;
}

const char* Name(Kind k)       {return k==Kind::Atom ? "Atom" : k==Kind::Molecule ? "Molecule" : "Solid";}
const char* Name(Capability c)
{
    switch (c)
    {
        case Capability::PrepareFilesTheSetup:      return "PrepareFilesTheSetup";
        case Capability::ConvergeFilesTheScfHeader: return "ConvergeFilesTheScfHeader";
        case Capability::AcceleratorKnobsArrive:    return "AcceleratorKnobsArrive";
        case Capability::SaveRestartRoundTrips:     return "SaveRestartRoundTrips";
        case Capability::DeckRoundTrips:            return "DeckRoundTrips";
        case Capability::LevelsAnswerTheState:      return "LevelsAnswerTheState";
        case Capability::ViewMatchesTheLiveState:   return "ViewMatchesTheLiveState";
        case Capability::SetupRefusesAnUnrealisableRequest: return "SetupRefusesAnUnrealisableRequest";
        case Capability::ConvergeAnswersAnOutcome:  return "ConvergeAnswersAnOutcome";
        case Capability::EveryConvergeCheckpoints:  return "EveryConvergeCheckpoints";
        case Capability::ScheduleRunsOnEveryKind:   return "ScheduleRunsOnEveryKind";
        case Capability::StagesStateTheirAccelerator: return "StagesStateTheirAccelerator";
        case Capability::RunControlStopsAndSaves:   return "RunControlStopsAndSaves";
        case Capability::IterateDensityIsSampleable: return "IterateDensityIsSampleable";
    }
    return "?";
}

//! One cell's coordinates.  Printed as its test-name suffix, so ctest's discovery (which names a value-parameterised case by its
//! PRINTED value) lists "Facades/FacadeMatrix.Cell/Solid_SaveRestartRoundTrips", not the bytes of two enums.
struct CellId { Kind kind; Capability cap; };
std::string Name(const CellId& c) {return std::string(Name(c.kind))+"_"+Name(c.cap);}
void PrintTo(const CellId& c, std::ostream* os) {*os << Name(c);}

std::vector<CellId> AllCells()
{
    std::vector<CellId> cells;
    for (Kind k : {Kind::Atom, Kind::Molecule, Kind::Solid})
        for (Capability c : {Capability::PrepareFilesTheSetup, Capability::ConvergeFilesTheScfHeader, Capability::AcceleratorKnobsArrive,
                             Capability::SaveRestartRoundTrips, Capability::DeckRoundTrips, Capability::LevelsAnswerTheState,
                             Capability::ViewMatchesTheLiveState, Capability::SetupRefusesAnUnrealisableRequest,
                             Capability::ConvergeAnswersAnOutcome, Capability::EveryConvergeCheckpoints,
                             Capability::ScheduleRunsOnEveryKind, Capability::StagesStateTheirAccelerator,
                             Capability::RunControlStopsAndSaves, Capability::IterateDensityIsSampleable})
            cells.push_back({k,c});
    return cells;
}

class FacadeMatrix : public testing::TestWithParam<CellId> {};

} // namespace

TEST_P(FacadeMatrix, Cell)
{
    const auto [kind, cap]=GetParam();
    const std::string why=Probe(kind)->Check(cap);
    if (const char* row=ExpectedFailure(kind, cap))
    {
        EXPECT_FALSE(why.empty()) << Name(GetParam()) << " now HOLDS: " << row << " made it pass -- flip the cell in ExpectedFailure";
        std::cout << "EXPECTED FAILURE (" << row << "): " << Name(GetParam()) << ": " << why << std::endl;
    }
    else
        EXPECT_TRUE(why.empty()) << Name(GetParam()) << ": " << why;
}

INSTANTIATE_TEST_SUITE_P(Facades, FacadeMatrix, testing::ValuesIn(AllCells()),
                         [](const testing::TestParamInfo<CellId>& i) {return Name(i.param);});

