// File: Calculation/Internal/Imp/DeckAdmission.C  a deck's admission steps, shared by the factories (Vet, Setup, Prepare, Build, View) and Run
// Part of qchem.Deck.Internal (D-DECK-SRP, lane A 2026-12-17): the deck's shared implementation, imported by qchem.Deck's Imp units only.
module;
#include <cstdio>
#include <fcntl.h>
#include <unistd.h>
module qchem.Deck.Internal;
import qchem.Deck;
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

//! What a molecule or an atom deck cannot state, refused by name before anything is claimed: the reader refuses them in a deck FILE
//! (FromJson), and this guards a \c RunSpec built in code (the GUI, a test).  \a what names the door.
//! Why a postSCF action does not run on a molecule (\a atom false) or an atom TODAY, one line per action: "not yet" where the molecule or
//! the atom has (or could have) the capability and only the deck key is missing (OpenWork "Molecule and atom postSCF actions in the deck"),
//! "a cell's" where the action is periodic by nature.
static std::string NonPeriodicPostSCF(RunSpec::PostAction::Kind k, bool atom)
{
    using K=RunSpec::PostAction::Kind;
    switch (k)
    {
    case K::Gradient: case K::Relax: case K::Displace:
        return atom ? "a lone atom has no geometry to move"
                    : "not yet: a molecule's forces and relaxation live in MoleculeSession, not yet behind a deck key";
    case K::GridAudit: case K::MeshAudit:
        return atom ? "not yet: the atom's grid pilot audits its own grids, not yet behind a deck key"
                    : "not yet: a molecule's MeshAudit exists, not yet behind a deck key";
    case K::EggBox:
        return "a cell's: the egg-box test translates the atoms against a lattice raster";
    case K::CoulombAudit:
        return atom ? "not yet: the atom's Hartree route is audited by its grid pilot, not yet behind a deck key" : "";   // "" = a molecule runs it
    case K::EstimateHubbardU: case K::HubbardLoop: case K::HubbardLinearResponse: case K::HubbardFiniteDifference: case K::IndependentResponse:
        return "a cell's today: the +U manifolds and the q-mesh responses are built on the periodic run";
    }
    return "?";
}

void RefuseCellOnly(const RunSpec& spec, RunKind kind, const std::string& what)
{
    const bool atom = kind==RunKind::Atom;
    const std::string who=std::string("deck: ")+what+" of "+(atom ? "an atom" : "a molecule")+" ('"+spec.structure+"')";
    if (!spec.postSCF.empty())
    {
        std::string why;
        for (const auto& a : spec.postSCF)
            if (const std::string w=NonPeriodicPostSCF(a.kind, atom); !w.empty()) why+=std::string("; postSCF ")+PostName(a.kind)+": "+w;
        if (!why.empty()) throw std::runtime_error(who+" states a postSCF action it cannot run"+why+" -- drop it");
    }
    if (spec.kmesh!=ivec3_t(1,1,1))
        throw std::runtime_error(who+": a kmesh -- it has no Brillouin zone: drop it");
}

//! \c Build's spec, ready for the setup: the structure resolved, the basis family copied into \c solid (the facade reads it there), a stated
//! \c state.save path made the facade's.  Shared by \c PrepareOf and \c Setup, so the setup a test compares is the one \c Build prepares.
Materials::Material ForBuild(RunSpec& spec)
{
    const Materials::Material mat=Resolve(spec);
    spec.opts.solid.orbitalBasis=spec.basis.family; spec.opts.solid.planeWaveEcut=spec.basis.ecut;   // the basis block names the family; the facade reads it from solid
    if (!spec.state.save.empty())
    {
        if (spec.state.save=="auto") throw std::runtime_error("deck: state.save 'auto' names a file under Run's outDir; Build takes a path");
        spec.opts.saveStateTo=spec.state.save;
    }
    return mat;
}

//! The q-meshes of the deck's planned LINEAR responses (a hubbardLinearResponse, a linear-response U loop, and a hubbardFiniteDifference
//! as q = 0: its +-alpha SCFs measure occupations through the complex-only Hubbard probe), once each: what the setup decides the ansatz
//! from.  (An independentResponse is not one: chi0 runs on real TRIM blocks.)
static std::vector<ivec3_t> PlannedResponseQMeshes(const RunSpec& spec)
{
    std::vector<ivec3_t> out;
    for (const auto& a : spec.postSCF)
    {
        const bool lrLoop = a.kind==PostAction::Kind::HubbardLoop && a.estimator==SolidCalculation::HubbardLoop::Estimator::LinearResponse;
        const bool fd     = a.kind==PostAction::Kind::HubbardFiniteDifference;
        if (a.kind!=PostAction::Kind::HubbardLinearResponse && !lrLoop && !fd) continue;
        const ivec3_t q = fd ? ivec3_t(1,1,1) : a.nq;
        bool known=false;
        for (const ivec3_t& p : out) known = known || (p.x==q.x && p.y==q.y && p.z==q.z);
        if (!known) out.push_back(q);
    }
    return out;
}

//! \brief Does the deck run as TWO runs (user ruling 2026-11-18)?  Run #1, the SCF and every action before the first linear response,
//! on a setup with no response planned (real TRIM blocks: the SCF ~1.3x faster and lighter, TiO₂ k222 1619 vs 2139 s); run #2, the
//! responses, on a complex setup that ADOPTS run #1's converged state (no SCF).  Only when it can work: a linear response is planned,
//! no U loop re-runs a complex SCF (a linear-response loop), no finite-difference chi runs its +-alpha SCFs (on a complex setup, from
//! wherever it sits), and nothing after the first response needs an SCF'd run (only responses follow it).  Otherwise the deck is one
//! run, complex from the start when a response is planned.
bool SplitsAtResponse(const RunSpec& spec)
{
    if (PlannedResponseQMeshes(spec).empty()) return false;
    bool inResponses=false;
    for (const auto& a : spec.postSCF)
    {
        if (a.kind==PostAction::Kind::HubbardLoop && a.estimator==SolidCalculation::HubbardLoop::Estimator::LinearResponse) return false;
        if (a.kind==PostAction::Kind::HubbardFiniteDifference) return false;
        const bool response = a.kind==PostAction::Kind::HubbardLinearResponse || a.kind==PostAction::Kind::IndependentResponse;
        if (a.kind==PostAction::Kind::HubbardLinearResponse) inResponses=true;
        if (inResponses && !response) return false;
    }
    return true;
}

// THE SETUP, resolved ONCE: the basis from the deck's recipe (the trim stated, or vetted at the run's own orthoTol and frozen), and every
// decision the run makes before it builds anything.  The first stage's SCF settings, accelerator and recipe (a restart's: its one stage's)
// are the setup's, so Prepare builds exactly stage 0; each later stage names its own.  \a spec is Build's (its family copied into solid, its save path resolved).
// A deck is USER INPUT, so its setup goes through SolidSetup::Admit (OpenWork "SolidSetup refusals are throws", 2026-11-14): Run reports a
// refusal as its outcome and files it in the record; the doors whose signatures carry no refusal (Build, View, MakeBasisContractions: the GUI
// binding calls them) say it as the deck's own refusal, a throw naming the policy -- the deck's convention for every key it refuses.
Outcome<std::shared_ptr<const SolidSetup>, SetupRefusal> AdmitSetup(const RunSpec& spec, const Materials::Material& mat,
                                                                    const std::vector<SCFStage>& stages, RunPart part)
{
    Lattice_3D lat(*mat.cell, spec.kmesh);
    RunOptions so=spec.opts; so.scf=stages.front().params; so.accelerator=stages.front().accelerator; so.recipe=stages.front().recipe;
    so.solid.responseQMeshes = part==RunPart::GroundState ? std::vector<ivec3_t>{} : PlannedResponseQMeshes(spec);
    // The invariant XC mesh's one consumer, for EVERY part: the ground state builds the mesh its little-group response reads.
    for (const auto& a : spec.postSCF)
        so.solid.littleGroupResponse = so.solid.littleGroupResponse || (a.kind==PostAction::Kind::HubbardLinearResponse && a.littleGroupK);
    return SolidSetup::Admit(lat, RecipeOf(spec.basis), so, spec.accel);
}

std::string Refusal(const SetupRefusal& r) {return "deck: the setup refused the deck (policy "+r.policy+"): "+r.reason;}

std::string Refusal(const BuildRefusal& r) {return "deck: the build refused the deck (policy "+r.policy+"): "+r.reason;}

std::shared_ptr<const SolidSetup> SetupOf(const RunSpec& spec, const Materials::Material& mat, const std::vector<SCFStage>& stages,
                                          RunPart part)
{
    auto S=AdmitSetup(spec, mat, stages, part);
    if (!S) throw std::runtime_error(Refusal(S.Error()));
    return S.TakeValue();
}

Outcome<std::unique_ptr<SolidCalculation>, SetupRefusal> PrepareOf(const RunSpec& specIn, SolidCalculation::Observer onIteration,
                                                                   RunPart part)
{
    using R=Outcome<std::unique_ptr<SolidCalculation>, SetupRefusal>;
    namespace fs=std::filesystem;
    RunSpec spec=specIn;
    const Materials::Material mat=ForBuild(spec);
    const std::string& r=spec.state.restartFrom;
    if (!r.empty())
    {
        const bool isPath = r.find('/')!=std::string::npos || (r.size()>3 && r.substr(r.size()-3)==".h5");
        if (!isPath) RefuseDeck("deck: state.restartFrom '"+r+"' is a revision STEM, which only Run (with its outDir) can resolve; "
                                              "Build takes the saved state's path");
        if (!fs::exists(r)) RefuseDeck("deck: state.restartFrom '"+r+"': no saved state there");
    }
    const std::vector<SCFStage> stages=ScheduleToRun(spec);
    auto admitted=AdmitSetup(spec, mat, stages, part);
    if (!admitted) return R::Fail(admitted.Error());
    const auto setup=admitted.TakeValue();
    if (r.empty())
    {   // a BUILD refusal is reported as the setup's is (Run files both alike: a policy row and its sentence, no SCF ran)
        // A deck that RELAXES is a geometry client from its first SCF (pin 31): the relax adopts this run as its point 0.
        bool relaxes=false; for (const auto& a : spec.postSCF) relaxes = relaxes || a.kind==PostAction::Kind::Relax;
        auto built= relaxes ? SolidCalculation::PrepareGeometryPoint(setup, std::move(onIteration))
                            : SolidCalculation::Prepare(setup, std::move(onIteration));
        if (!built) return R::Fail(SetupRefusal{built.Error().policy, built.Error().reason});
        return R::Ok(built.TakeValue());
    }
    // a refusal THROWS -- a deck never silently re-seeds.  A deck that RELAXES restarts as a geometry client (pin 31): a resumed relax's point
    // 0 on the grids its saved point ran on (PrepareGeometryRestart adopts its rasters, ball and Becke rung).
    bool relaxes=false; for (const auto& a : spec.postSCF) relaxes = relaxes || a.kind==PostAction::Kind::Relax;
    auto P= relaxes ? SolidCalculation::PrepareGeometryRestart(r, setup, stages.front().params, std::move(onIteration))
                    : SolidCalculation::PrepareRestart(r, setup, stages.front().params, std::move(onIteration));
    if (!P) RefuseDeck("deck: state.restartFrom "+r+" refused: "+P.Error().details);
    return R::Ok(P.TakeValue());
}

std::unique_ptr<SolidCalculation> AdoptOf(const RunSpec& specIn, const std::string& statePath)
{
    RunSpec spec=specIn;
    const Materials::Material mat=Resolve(spec);
    spec.opts.solid.orbitalBasis=spec.basis.family; spec.opts.solid.planeWaveEcut=spec.basis.ecut;   // as Build
    spec.opts.saveStateTo.clear();   // run #2 converges nothing to save (a fallback restart re-saves nothing either)
    const std::vector<SCFStage> stages=ScheduleToRun(spec);
    auto A=SolidCalculation::Adopt(statePath, SetupOf(spec, mat, stages, RunPart::Response), stages.back().params);
    if (!A) throw std::runtime_error("deck: the response run could not adopt the ground state "+statePath+": "+A.Error().details);
    return A.TakeValue();
}

} // namespace qchem::deck
