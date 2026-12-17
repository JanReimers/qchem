// File: Calculation/Imp/DeckFactory.C  a deck's admission and factories: Vet, Setup, Prepare, Build, View, the Contraction what-if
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



VetReport Vet(RunSpec spec, const std::filesystem::path& outDir)
{
    namespace fs=std::filesystem;
    // A MOLECULE or an ATOM deck (Group face step 3b; controller 2026-11-21: the early pin-30 refusal end to end): its own setup's Admit --
    // every policy decision, the Vxc pre-flight among them, and nothing built (no basis, no mesh) -- refused with the setup's own reason.
    if (const RunKind kind=KindOf(spec); kind!=RunKind::Solid)
    {
        RefuseCellOnly(spec, kind, "Vet");
        const auto& st=StructureData::GetMolecule(spec.structure);
        if (kind==RunKind::Molecule)
        {
            if (auto s=MoleculeSetup::Admit(st, spec.opts, spec.accel); !s) throw std::runtime_error(Refusal(s.Error()));
        }
        else if (auto s=AtomSetup::Admit(st, spec.opts, spec.accel); !s) throw std::runtime_error(Refusal(s.Error()));
        VetReport v;
        v.summary=spec.StructureName()+": "+(kind==RunKind::Molecule ? "molecule" : "atom")+", its setup admitted (no basis or mesh built)";
        return v;
    }
    // A SOLID deck: the setup's own Admit, the entry Prepare uses (OpenWork G4, lane S 2026-11-20: Vet hand-picked GGARoute and the pin-30
    // pre-flight, so --check printed OK on a deck the run then refused).  Every solid policy decision -- the basis built and vetted (its
    // trim loop too), no mesh, no SCF -- refused with the setup's own reason.  The parts Run admits: the ground state alone when the run
    // splits at a response, the response's setup beside it.
    RunSpec bs=spec; bs.state.save.clear();   // a save path is Run's (\c "auto" names a file under its outDir): nothing is saved by a vet
    const Materials::Material mat=ForBuild(bs);
    const std::vector<SCFStage> stages=ScheduleToRun(bs);
    const bool split=SplitsAtResponse(bs);
    auto admitted=AdmitSetup(bs, mat, stages, split ? RunPart::GroundState : RunPart::Whole);
    if (!admitted) throw std::runtime_error(Refusal(admitted.Error()));
    if (split)
        if (auto r=AdmitSetup(bs, mat, stages, RunPart::Response); !r) throw std::runtime_error(Refusal(r.Error()));
    const std::shared_ptr<const SolidSetup> setup=admitted.TakeValue();
    spec=std::move(bs);   // the summary reads the RESOLVED deck (Nelec from the species), as Run's would
    VetReport v;
    if (!spec.state.restartFrom.empty())
    {
        const std::string r=spec.state.restartFrom;
        const bool isPath = r.find('/')!=std::string::npos || (r.size()>3 && r.substr(r.size()-3)==".h5");
        const std::string path = isPath ? r : (outDir/"states"/(r+".h5")).string();
        if (!fs::exists(path)) v.notes.push_back("state.restartFrom: no saved state at "+path+" (a run would refuse)");
    }
    size_t nf=0;   // the basis the setup built (trimmed when the deck asks for autoTrim); a plane-wave setup has none
    if (setup->mol) for (auto ibs : const_cast<BasisSet::Real_BS&>(*setup->mol).Iterate<BasisSet::Real_OIBS>()) nf+=ibs->GetNumFunctions();
    {
        bool resp=false; for (const auto& a : spec.postSCF) resp = resp || a.kind==RunSpec::PostAction::Kind::IndependentResponse || a.kind==RunSpec::PostAction::Kind::HubbardLinearResponse;
        if (resp && spec.opts.imposeSymmetry && spec.kmesh.x*spec.kmesh.y*spec.kmesh.z>1)
            v.notes.push_back("a response with imposeSymmetry on a k-mesh: if the imposed group REDUCES the mesh the response throws at run time (D5); the NiO AFM-II 2x2x2 Shubnikov group does not reduce it");
        if (resp && LooserThan(spec.Stages().back().scf.MinΔρPerElectron, kResponseReferenceMinΔρ))
            v.notes.push_back("a response reference should converge to scf.minDeltaRhoPerElectron <= 1e-9 (a few more iterations; ρ_lost/N does not floor it): "
                              "at 1e-6 its orbitals carry ~1e-6 symmetry and eigenpair residuals");
    }
    std::ostringstream os;
    os<<spec.StructureName()<<(spec.inlineStructure.is_null() ? "" : " (inline)")<<": "<<mat.cell->GetNumAtoms()<<" atoms, Nelec "<<spec.opts.Nelec<<", multiplicity "<<spec.opts.multiplicity
      <<", k-mesh "<<spec.kmesh.x<<"x"<<spec.kmesh.y<<"x"<<spec.kmesh.z<<", basis "<<(!spec.basis.inlineBsd.empty() ? spec.basis.data+" (inline)" : spec.basis.file.empty()?spec.basis.data:spec.basis.file)<<(spec.basis.angular==BasisSet::Gaussian::Angular::Spherical?" (spherical)":"")
      <<" "<<nf<<" functions, "<<spec.Stages().size()<<" SCF stage(s), "<<spec.opts.solid.hubbard.size()<<" Hubbard manifold(s), "<<spec.postSCF.size()<<" postSCF action(s)"
      <<(spec.opts.subgroup ? ", symmetry IMPOSED (stated subgroup "+spec.opts.subgroup->group+")"
                               : spec.opts.imposeSymmetry ? std::string(", symmetry IMPOSED") : std::string(", symmetry FREE"));
    v.summary=os.str();
    return v;
}


std::shared_ptr<const SolidSetup> Setup(const RunSpec& specIn)
{
    RunSpec spec=specIn;
    const Materials::Material mat=ForBuild(spec);
    return SetupOf(spec, mat, ScheduleToRun(spec), RunPart::Whole);
}


// Run #2 of the split: the deck's RESPONSE setup, the saved ground state at \a statePath adopted on it (SolidCalculation::Adopt).

//=== Build: the calculation a deck states, stopped before its SCF =====================================
std::vector<SCFStage> ScheduleToRun(const RunSpec& spec)
{
    std::vector<SCFStage> stages;
    for (const auto& s : spec.Stages()) stages.push_back({s.scf,s.accelerator,s.recipe});
    if (!spec.state.restartFrom.empty()) stages={stages.back()};   // a restart is ONE stage: the schedule's final one
    return stages;
}


std::unique_ptr<SolidCalculation> Build(const RunSpec& specIn, SolidCalculation::Observer onIteration)
{
    auto C=PrepareOf(specIn, std::move(onIteration));
    if (!C) throw std::runtime_error(Refusal(C.Error()));
    return C.TakeValue();
}

std::unique_ptr<Calculation> Prepare(const RunSpec& spec)
{
    switch (KindOf(spec))
    {
    case RunKind::Solid: return Build(spec);
    case RunKind::Molecule:
    {
        auto setup=MoleculeSetup::Admit(StructureData::GetMolecule(spec.structure), spec.opts, spec.accel);
        if (!setup) throw std::runtime_error(Refusal(setup.Error()));
        auto built=MoleculeCalculation::Prepare(setup.Value());
        if (!built) throw std::runtime_error(Refusal(built.Error()));
        return built.TakeValue();
    }
    case RunKind::Atom:
    {
        auto setup=AtomSetup::Admit(StructureData::GetMolecule(spec.structure), spec.opts, spec.accel);   // ONE atom: its Z and charge are the structure's
        if (!setup) throw std::runtime_error(Refusal(setup.Error()));
        auto built=AtomCalculation::Prepare(setup.Value());
        if (!built) throw std::runtime_error(Refusal(built.Error()));
        return built.TakeValue();
    }
    }
    throw std::logic_error("deck::Prepare: RunKind");
}



Outcome<std::unique_ptr<StateView>, RestartRefusal> View(const RunSpec& specIn, const std::string& statePath)
{
    if (const RunKind kind=KindOf(specIn); kind!=RunKind::Solid)   // the kind's own view, on its own setup (nothing saved)
    {
        RefuseCellOnly(specIn, kind, "View");
        RunOptions o=specIn.opts; o.saveStateTo.clear();
        const Molecule st=StructureData::GetMolecule(specIn.structure);
        if (kind==RunKind::Molecule)
        {
            auto S=MoleculeSetup::Admit(st, o, specIn.accel);
            if (!S) throw std::runtime_error(Refusal(S.Error()));
            return MoleculeCalculation::ViewState(statePath, S.Value());
        }
        auto S=AtomSetup::Admit(st, o, specIn.accel);
        if (!S) throw std::runtime_error(Refusal(S.Error()));
        return AtomCalculation::ViewState(statePath, S.Value());
    }
    RunSpec spec=specIn;
    const Materials::Material mat=Resolve(spec);
    spec.opts.solid.orbitalBasis=spec.basis.family; spec.opts.solid.planeWaveEcut=spec.basis.ecut;   // as Build
    spec.opts.saveStateTo.clear();   // a view saves nothing
    return SolidCalculation::ViewState(statePath, SetupOf(spec, mat, ScheduleToRun(spec)));
}

//=== The Contraction what-if: the deck's setup, its UNTRIMMED basis, and the Contractions its trim keeps ============================
BasisContractions MakeBasisContractions(RunSpec spec)
{
    if (const RunKind kind=KindOf(spec); kind!=RunKind::Solid)
        throw std::runtime_error("deck: the basis-Contraction analysis of "+std::string(kind==RunKind::Molecule ? "a molecule" : "an atom")+" ('"+spec.structure
                                 +"') -- it is a CELL's: each Contraction's conditioning on the lattice-summed overlap over the k-mesh, and the vet-stage "
                                 "trim it drives; a molecule's conditioning is in its run's [basis trim] line");
    const Materials::Material mat=Resolve(spec);
    spec.opts.solid.orbitalBasis=spec.basis.family; spec.opts.solid.planeWaveEcut=spec.basis.ecut;   // as Build: the basis block names the family
    BasisContractions out;
    out.setup=SetupOf(spec, mat, ScheduleToRun(spec));
    out.table=out.setup->MakeContractionConditioning();
    out.floor=spec.opts.orthoTol>0.0 ? spec.opts.orthoTol : ConditioningFloor;
    out.deckKept=out.table->KeptBy(out.setup->recipe->trim);              // the trim FROZEN in the setup: stated, or autoTrim's choice
    out.autoTrimKept=out.table->KeptBy(out.setup->MakeVetTrim(out.floor));
    return out;
}

BasisSet::Lattice::ContractionConditioning::Answer BasisContractions::Analyze(std::vector<bool> kept) const
{
    if (kept.empty()) kept=deckKept;
    auto a=table->Analyze(kept, floor);
    report::Set("deckKept", deckKept);
    report::Set("autoTrimKept", autoTrimKept);
    return a;
}

} // namespace qchem::deck
