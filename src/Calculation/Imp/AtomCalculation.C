// File: Calculation/Imp/AtomCalculation.C  Implementation of the qchem::AtomCalculation facade.
module;
#include <cassert>
module qchem.AtomCalculation;
import qchem.GDMEnergyFloorPolicy;   // policy GDMEnergyFloor: the row a stage files when its line search reached E's floor
import std.compat;
import qchem.NanMax;   // NanMax: a gate or pilot distance must not drop a NaN (D-NAN-SWALLOW-PROD)
import qchem.Json;   // nlohmann::json, from its ONE owner (Common/Json.C)

import qchem.SetupDecisions;   // DIISEngageGate: the engage gate every setup shares (V-FACADE-SETUP)
import qchem.Hamiltonian.Factory;                   // Factory(...), IsDFT, XCFunctional (XC selector)
import qchem.Policy;                                  // policy::PPFittedFunctional (the PP / functional match)
import qchem.XCRhoPolicy;                            // ReportXCRho: the XC ρ-axis policy row
import qchem.PeriodicTable;                          // thePeriodicTable().GetSymbol(Z) (the PP element)
import qchem.SCFAccelerator.Factory;                // SCFAccelerators::Type, Factory
import qchem.WaveFunction;                           // WaveFunction (MakeChargeDensity/GetOrbitals/OrbitalBlocks)
import qchem.Orbitals;                               // Orbital, Orbitals
import qchem.Types;                                  // Vector3D / rvec3_t
import qchem.BasisSet.CoulombMetricSolver;           // CoulombMetricNotPositive: a fit basis with no solvable metric
import qchem.BasisSet.Conditioning;                  // ReportConditioning
import qchem.Reporting;                              // report:: run sink + the scf-section writer
import qchem.Timing;      // the timing ledger
import qchem.FormatGuard;   // FormatGuard
import qchem.SCFRecipeReport;                        // ReportSCFRecipe: the `scf` header every facade files (V-FACADE-PARITY)
import qchem.SCFRecipe;                              // ReportRecipe: the recipe policy's row
import qchem.DegenerateFillReport;                   // the `choose` row for a kT = 0 fill of a partly filled degenerate level
import qchem.BasisSet.Orbital_1E_IBS;                // Real_OIBS -- the per-irrep blocks a saved state walks
import qchem.Blocked_CD;                            // tBlocked_CD (a restored density's shape)
import qchem.ChargeDensity.Factory;                  // IrrepCD_Factory
import qchem.BasisSet.Radial.Factory;                // CoulombFitLadder: the Dunlap fit's rungs (the pilot's third axis)
import qchem.Climb;                                  // ClimbTailEstimate: a rung's error from its difference to the rung above
import qchem.Accuracy;                               // AccuracyTarget, ClientConsumes
import qchem.ERI4MemoryPolicy;                       // policy::ERI4Memory: the ERI4 RAM cap at setup (S6)
import qchem.Constants;   // Fourπ
import qchem.Math.SolidHarmonics;                    // RealYlm / YlmCartesian: a level's m partner in 3-D and its gradient (MakeOrbitalField)
import qchem.Symmetry.Atom.Spherical;                // Getl / Getmls: a level's l and the m partners its block holds
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

namespace qchem
{

using SCFIter = qchem::SCFIterator::tSCFIterator<double>;   // the plain trace layout (TraceColumns unstated, V1.27)

//! THE SAD BOOTSTRAP'S SIBLING (\c SCFIterator::seed_sibling_t; lane G 2026-12-11): Dirac exchange (alpha 2/3) on the run's mesh, over
//! the run's OWN one-electron part.  Any Hamiltonian that \c RequiresDensityMatrix() bootstraps a matrix-free seed through it: HF, and a
//! density model whose Hartree is the exact four-centre J -- a pseudo-atom among them, whose sibling must be pseudized too (\a element at
//! \a valence; empty all-electron): an all-electron sibling puts the valence electrons in the full nuclear field (the molecular twin
//! started F2's LDA+PP run at -32.7 Ha for a -48.2 answer).  Its Hartree is STATED, the delta route on that mesh: a seed is a cheap
//! guess, never an N^4 tensor, and a library factory refuses an unresolved route.  Its own Coulomb fit slot lives as long as the callable.
static SCFIter::seed_sibling_t SeedSibling(std::shared_ptr<const Structure> st, std::string element, int valence, qcMesh::MeshParams mesh,
                                           std::shared_ptr<const qcMesh::MeshMaker> maker, const BasisSet::Real_BS* bs)
{
    namespace H=qchem::Hamiltonian;
    auto slot=std::make_shared<H::CoulombFitSlot<double>>();
    return [=](SpinGroup g)
    {
        const H::XCFunctional dirac{H::XC::SlaterXalpha, 2.0/3.0};
        const H::CoulombRoute delta{.route=H::HartreeRoute::Fit};
        return std::unique_ptr<H::rHamiltonian>(element.empty()
            ? H::Factory(g, st, dirac, mesh, *maker, qcMesh::NoSymmetry(), bs, *slot, H::XCRoute{}, delta)
            : H::Factory(g, st, element, valence, mesh, *maker, qcMesh::NoSymmetry(), bs, *slot, H::XCRoute{}, delta, dirac));
    };
}


// Human-readable model tag for the run report's `scf` section (a PP run reports "PP" -- it bypasses the Model enum).
static std::string ModelName(Model m) {return qchem::Hamiltonian::Name(m);}

//! A DFT pseudo-atom's functional: an \c xc override when stated, PADE when the model says so (the GTH-PADE PPs' own, 2026-11-12), else
//! LDA (Dirac + VWN5).  An HF pseudo-atom takes the HF door instead (MakeHamiltonianOn); the setup refuses any other model.
static qchem::Hamiltonian::XCFunctional PseudoAtomXC(const RunOptions& o)
{
    if (o.atom.xc) return *o.atom.xc;
    return *o.model==Model::PADE ? qchem::Hamiltonian::ModelToXC(Model::PADE) : qchem::Hamiltonian::XCFunctional{};
}

// Atomic-basis family tag for the report (mirrors the scfrun --basis names).
static std::string AtomTypeName(AtomType t)
{
    switch (t)
    {
        case AtomType::Slater:       return "Slater";       case AtomType::Gaussian:     return "Gaussian";
        case AtomType::BSpline6:     return "BSpline6";      case AtomType::BSpliner6:    return "BSpliner6";
        case AtomType::Slater_RKB:   return "Slater_RKB";    case AtomType::Gaussian_RKB: return "Gaussian_RKB";
    }
    return "?";
}

// The atom's own keys of the run report's `scf` header (the knobs are the shared ReportSCFRecipe's): what model, which spin
// representation, how many electrons, and a pseudo-atom's valence.
static qchem::report::json AtomRecipeKeys(const RunOptions& o, int ne, int valence)
{
    qchem::report::json own;
    // ONE HEADER, EVERY FACADE (D-REPORT-TREE-REVIEW B5): model (the functional's name, a pseudo-atom's too: "PP" was the atom's alone),
    // pol, nElectrons -- the molecule and the solid file the same three; a pseudo-atom adds its valence beside them.
    own["model"]      = ModelName(*o.model);
    own["pol"]        = (o.spin == SpinGroup::Polarized) ? "P" : "U";
    own["nElectrons"] = ne;
    if (valence>0) own["valence"] = valence;   // the set's q (until 2026-12-03 the retired atom.valence AS STATED: 0 when the set decided)
    return own;
}

// Build the atomic exponent-pool basis.  An explicit pool ({type,N,emin,emax}, opts.atom.N>0) reproduces the
// A_SG/A_SL exponent-sweep json the scaffold built by hand; otherwise the BasisSetAccuracy preset is used
// (the EC fixes which angular irreps the pool spans).
static BasisSet::Real_BS* BuildBasis(const RunOptions& opts, int Z, const ElectronConfiguration& ec)
{
    // Explicit pool: build from the EC (which fixes the angular irreps), NOT the nuclear Z -- the
    // Factory(Spec,Z) overload treats Z as an electron count, so for an ion that would over-populate the
    // angular irreps (e.g. a 1-electron hydrogenic ion would gain p/d LMultiplets).
    // Independent per-l exponent lists -- highest precedence (the generator's per-l validation path).
    if (!opts.atom.exponentsByL.empty())
    {
        std::map<int,std::vector<double>> byL;
        for (const auto& [l,es] : opts.atom.exponentsByL) byL[l]=es;   // a repeated l: the LAST list wins, as the json route's did
        return BasisSet::Radial::Factory({.type=opts.atom.type, .exponentsByL=byL}, ec);
    }
    // Explicit single exponent list ("bring your own exponents") -- applied to every occupied l (with ltrim).
    if (!opts.atom.exponents.empty())
        return BasisSet::Radial::Factory({.type=opts.atom.type,
                                          .exponents=BasisSet::Radial::ExponentList{opts.atom.exponents, opts.atom.ltrim}}, ec);
    if (opts.atom.N > 0)
        return BasisSet::Radial::Factory({.type=opts.atom.type,
                                          .evenTempered=BasisSet::Radial::EvenTempered{size_t(opts.atom.N), opts.atom.emin, opts.atom.emax}}, ec);
    return BasisSet::Radial::Factory(opts.atom.basisPool, opts.atom.type, Z, ec);
}

Outcome<std::unique_ptr<AtomCalculation>, BuildRefusal> AtomCalculation::Prepare(std::shared_ptr<const AtomSetup> setup, Observer onIteration)
{
    std::unique_ptr<AtomCalculation> c;
    try   // the configuration (the constructor) and the graph, into the CALLER'S run (user ruling D, 2026-11-02: drivers own the runs)
    {
        // A COLD run that states `spins` (policy SpinWiden's other half): a atom reads it only to seed an unpolarized state restored
        // into a polarized run -- it has no spin-resolved cold seed to consume it yet (OpenWork §2).
        if (!setup->opts.spins.empty())
            policy::Refuse("SpinsUnconsumed", "`spins` stated for a cold atom run", "a atom reads `spins` only to seed an UNPOLARIZED "
                           "saved state restored into a polarized run (restartFrom); a cold atom run has no spin-resolved seed to consume it "
                           "yet -- To fix this, please drop `spins`, or restart from an unpolarized state");
        c.reset(new AtomCalculation(BuildOnly{}, std::move(setup), std::move(onIteration)));
        c->BuildGraph();
    }
    catch (const policy::Refused& r) { return Outcome<std::unique_ptr<AtomCalculation>, BuildRefusal>::Fail(BuildRefusal{r.Name(), r.what()}); }   // its policy row is filed
    c->StandGraph(c->AskedAccelerator(), c->itsSetup->opts.recipe, std::nullopt);   // a cold graph: its build read no kT
    return Outcome<std::unique_ptr<AtomCalculation>, BuildRefusal>::Ok(std::move(c));
}

AtomCalculation::AtomCalculation(BuildOnly, std::shared_ptr<const AtomSetup> setup, Observer onIteration)
    : itsSetup(std::move(setup))
{
    if (!itsSetup) throw std::invalid_argument("AtomCalculation: a null setup (build one with AtomSetup::Resolve or Admit)");
    itsEC = itsSetup->ec.get();   // the configuration the setup resolved (policy AtomConfiguration, AtomSetup::Resolve)
    if (!itsEC) throw std::logic_error("AtomCalculation: the setup carries no electron configuration");
    itsDFT = itsSetup->DensityFock();
    itsSizesAMesh = itsDFT || itsSetup->PseudoAtom();
    AskAccelerator(itsSetup->accelerator);   // until a schedule stage admits its own
    CalculationImp::OnIteration(std::move(onIteration));
    ResolveGrids();
    // The basis is NOT built here: BuildGraph builds it INSIDE an open run report's "basis" scope, so the ExponentSets'
    // exponents are announced by the ExponentSets themselves as they are constructed (V1.14).
}

AtomCalculation::~AtomCalculation()
{
    TearDownGraph();   // FIRST: the iterator points at itsEC, which dies with this kind (the basis is the base's: V-CALC-IMP)
}

// RELATIVISTIC (Dirac) bases are even-tempered / kinetic-balanced: their overlap is near-singular BY CONSTRUCTION, and canonical-ortho
// mode-dropping breaks kinetic balance -> variational collapse.  So a Dirac SCF ALWAYS uses PLAIN Cholesky (never truncate); a
// non-relativistic atom uses *opts.ortho (Auto by default, but Cholesky when a caller deliberately wants an over-complete basis kept whole).
OrthoChoice AtomCalculation::FramesOrtho() const
{
    return {.ortho=IsDirac(*itsSetup->opts.model) ? qchem::Cholesky : *itsSetup->opts.ortho, .tol=itsSetup->opts.SolverTruncation()};
}
qchem::SCFIterator::TraceColumns::ErrorColumns AtomCalculation::ErrorTrace() const
{
    std::vector<ErrorSource> s=FiniteErrorSources(itsDFT && itsSizesAMesh, itsGrids.coulomb);
    std::erase(s, ErrorSource::HartreeLMax);   // an atom's density is spherical: no cut in l
    std::erase(s, ErrorSource::CoulombFit);    // a radial block has no pair expansion, so its fit is not measured (Fitting::ExactHartree::CanMeasure)
    return {std::move(s), itsSetup->opts.accuracy.Target(ClientConsumes::Energy, 1)};
}
policy::OrthoFloorInputs AtomCalculation::FramesOrthoFloor() const {return {itsSetup->opts.orthoTol, itsSetup->opts.orthoGapRule};}

// The accelerator TYPE the setup resolved, as the scf header names it.
std::string AtomCalculation::AcceleratorTag() const
{
    using AType = qchem::SCFAccelerators::Type;
    return AskedAccelerator()==AType::GDM ? "GDM" : AskedAccelerator()==AType::Ladder ? "Ladder" : "DIIS";
}

// THE GRAPH, built inside the caller's open report run (if any: with none, every report write is a no-op).
void AtomCalculation::BuildGraph()
{
    namespace H = qchem::Hamiltonian;
    // The accelerator the setup resolved (its type, its stated knobs over the molecular defaults at the atom's Z-scaled engage gate): the
    // TYPED door, as the molecule's and the solid's (V-JSON-AT-THE-EDGE).
    std::unique_ptr<accel_t> accel=MakeGraphAccelerator(itsSetup->accParams, itsSetup->acc);   // the asked type, the start's GDM rung, its report row
    const auto seed = itsSetup->opts.seed;   // resolved by the setup: the core guess unless stated

    namespace rpt = qchem::report;

    // The `basis` section is ASSEMBLED across layers, and since V1.14 it spans the basis's whole LIFE in this
    // run: the FIRST Converge BUILDS the basis (each ExponentSet announces its own basis.exponents row as it is
    // constructed -- nobody asks it to), the orchestrator stamps the scalars and asks for the conditioning
    // report (basis.perIrrep, removed, conditioning).  The HAMILTONIAN is built OUTSIDE
    // it, in its own context "hamiltonian" (user rulings 2026-11-02, 2026-11-04: the caller sets the context, the callee
    // reports one level in -- its meshes and terms file there, the same paths as a molecule's and a solid's).  So the basis context is entered twice:
    // SILENTLY for the build (a Scope renders only the scalars it added; the build adds rows), then as the rendering
    // Section, which renders the whole basis once, complete, on close.  A later Converge reuses the basis and truthfully
    // carries no exponents rows.
    if (!BasisView()) ReportRunStructure(*itsSetup->structure, itsSetup->pp ? &*itsSetup->pp : nullptr);
    {
        rpt::Scope basis("basis");
        if (!BasisView()) AdoptBasis(std::unique_ptr<BasisSet::Real_BS>(BuildBasis(itsSetup->opts, itsSetup->Z, *itsEC)));
    }
    // THE ERI4 RAM CAP (S6, user ruling 6): an HF / DHF atom builds the 4-centre tensors, all-electron or a pseudo-atom; judged once here
    // from the block sizes.  (An XC override is DFT: it builds none.)
    const bool ItBuildsTheERI4Tensors = !itsSetup->opts.atom.xc.has_value() && (*itsSetup->opts.model==Model::HF || *itsSetup->opts.model==Model::DHF);
    if (ItBuildsTheERI4Tensors)
    {
        std::vector<size_t> blocks;
        for (auto b : BasisView()->Iterate<BasisSet::Real_IBS>()) blocks.push_back(b->GetNumFunctions());
        policy::ERI4Memory(blocks, "atom Z="+std::to_string(itsSetup->Z));
    }
    // Three DFT/HF routes: a pseudopotential (PP front door, valence electrons = itsSetup->Ne), an explicit XC functional
    // override (the public selector, e.g. libxc), or the model's built-in Hamiltonian/functional.
    ham_t* ham=nullptr;   // adopted below (AdoptHamiltonian)
    {
        rpt::Scope hamiltonian("hamiltonian");
        if (itsDFT)
            ReportXCRho(itsSetup->opts.vxcFit, itsSetup->opts.xcRho);   // the ρ axis (user ruling 2026-11-09): warns on the Gaussian x δ cell
        if (itsSetup->PseudoAtom())   // THE PP / FUNCTIONAL MATCH (user ruling 2026-11-12): warn and run, never switch
        {
            policy::PPFittedFunctional(itsSetup->opts.atom.xc ? H::PPFunctionalChecks(*itsSetup->pp, *itsSetup->structure, *itsSetup->opts.atom.xc)
                                                              : H::PPFunctionalChecks(*itsSetup->pp, *itsSetup->structure, *itsSetup->opts.model, itsSetup->opts.xalpha));
        }
        ham = MakeHamiltonianOn(itsGrids, *itsCoulombFit);
    }
    {
        {
            rpt::Section basis("basis");
            rpt::Set("type",       AtomTypeName(itsSetup->opts.atom.type));
            rpt::Set("nFunctions", (long)BasisView()->GetNumFunctions());
            qchem::BasisSet::ReportConditioning(*BasisView(), policy::UniformOrthoFloor(FramesOrthoFloor()));
        }   // THE BASIS SECTION CLOSES HERE, as the molecule's does (D-REPORT-TREE-REVIEW B2): the seed the iterator builds next is the
            // RUN's, filed at the run's level, not under basis.
        // THE GRAPH CALLS own the pair and keep the order (V-CALC-IMP step C): the previous iterator dies before the Hamiltonian and the
        // accelerator it pointed at.
        AdoptHamiltonian(std::unique_ptr<ham_t>(ham));
        using SR=qchem::SCFIterator::SeedRole;
        const bool restoring=!itsCarried && HasRestoredStart();   // a pilot's carry is not a restore
        const SR role=StartIterator(itsCarried ? SR::WorkingDensity : restoring ? CarriedRole() : SR::Guess, restoring);
        AdoptIterator(std::move(accel), [&](ham_t* h, accel_t* a) -> std::unique_ptr<scf_t>
        {
            auto wf=[&]{ return std::unique_ptr<qchem::WaveFunction::tSCFWaveFunction<double>>(qchem::WaveFunction::Factory(h, BasisView(), itsEC, a, itsSetup->densityMaker, Frames())); };
            if (itsCarried)   // the atom pilot's re-convergence on raised grids: the converged D drives the first Fock
                return std::unique_ptr<scf_t>(new SCFIter(BasisView(), itsEC, h, a, wf(),
                                     itsCarried.release(), itsSetup->structure.get(), role));
            if (role==SR::Guess)
                return std::unique_ptr<scf_t>(new SCFIter(BasisView(), itsEC, h, a, wf(), itsSetup->densityMaker,
                                     seed, itsSetup->structure.get(), *itsSetup->opts.quadratureMesh,
                                     itsSetup->meshMaker, itsSetup->seedKey,   // a stated SAD seed reads the run's own atom (the setup's key)
                                     SeedSibling(itsSetup->structure, itsSetup->PseudoAtom() ? thePeriodicTable().GetSymbol(itsSetup->Z) : std::string(),
                                                 itsSetup->PseudoAtom() ? itsSetup->pp->Valence(thePeriodicTable().GetSymbol(itsSetup->Z)) : 0,
                                                 *itsSetup->opts.quadratureMesh, itsSetup->meshMaker, BasisView())));   // an HF SAD seed's sibling: the run's mesh
            // A RESTORED state (PrepareRestart), consumed here once: an exact resume drives the first Fock from the saved D.
            std::unique_ptr<scf_t> it(new SCFIter(BasisView(), itsEC, h, a, wf(),
                                     TakeRestoredStart().release(), itsSetup->structure.get(), role));   // its state is kept until the graph iterates (EnterStage's rebuild)
            KeepGraphStart();
            return it;
        });
    }
    ReportBasisFunctions(Iterator()->MakeBasisLabels());   // basis.functions, once, where the basis is built (D-USAGE-LABELS)
    // (A GDM accelerator's WantsLineSearch() drives the direct-min loop -- no SetDirectMin needed.)
}


bool AtomCalculation::RunColdStage(const SCFParams& cold, std::vector<std::string> deviations, const std::string& why)
{
    // A new graph from the stopped stage's density on accelerator Null (the cold recipe's), asked for THIS stage only: a later stage asks
    // as before.  Not a restore (StartNotExact), so the cold graph arms no watch of its own.
    std::cout<<"["<<Tag()<<"] "<<why<<": a new graph on accelerator Null from the stopped stage's density"<<std::endl;
    {
        qchem::report::Scope stage("coldStage");
        qchem::report::Set("why", why);
        if (!deviations.empty()) qchem::report::Set("deviations", deviations);
    }
    const SCFAccelerators::Type asked=AskedAccelerator();
    itsCarried=Iterator()->GetWaveFunction()->MakeChargeDensity();   // the stopped stage's density drives the cold graph's first Fock (as a pilot's carry)
    StartNotExact();
    AskAccelerator(SCFAccelerators::Type::Null);
    const bool ok=IterateStage(cold, SCFStageKind::Carried);   // a full stage: its recipe and its own result (the solid's shape)
    AskAccelerator(asked);
    return ok;
}

void AtomCalculation::EnterStage(const SCFStage& stage, size_t index)
{
    AdmitStageRecipe(stage, itsSetup->opts, "atom");
    // THE STAGE'S ACCELERATOR (OOD "Per-stage accelerator on a molecule or an atom", 2026-12-04): Auto is the setup's; a stated one passes
    // the setup's own admission (Null, pin 32), so no stage runs a type nobody vetted.
    const SCFAccelerators::Type t = stage.accelerator==SCFAccelerators::Type::Auto ? itsSetup->accelerator
                                  : itsSetup->AdmitAccelerator(stage.accelerator, "qchem::AtomCalculation, schedule stage "+std::to_string(index));
    // THE STAGE'S MIXER (policy StageMixer, qchem.SCFRecipe): refused here, per stage, if it cannot run beside t (policies
    // DensityMixerGSpace, DensityMixer).  RunStage resolves the same params against the same t for its report and its iterate.
    (void)ResolveStageMixer(stage.params, /*gSpace*/false, t, AutoMixingRecipe(), "an atom, schedule stage "+std::to_string(index));
    AskAccelerator(t);
    if (index==0 && !Iterator()) return;   // nothing built yet: RunStage builds on t
    // THE STANDING-GRAPH RULE (CalculationImp::StandOrRebuild, every kind): the graph Prepare stood up runs stage 0 only when it was built
    // for it -- its accelerator, the recipe (the setup's: AdmitStageRecipe refused another) and the kT its start was armed at (a cold graph
    // read none); otherwise it is rebuilt from its start (RebuildFromGraphStart).  Gate CalculationFacade.APreparedGraphAtKT0DoesNotStandFor
    // ASmearedStage.
    if (index==0 && StandOrRebuild(SCFStage{.params=stage.params, .accelerator=t, .recipe=itsSetup->opts.recipe})) return;
    itsCarried=Iterator()->GetWaveFunction()->MakeChargeDensity();   // the density reached drives the next stage's first Fock (as the pilot's)
}

// A STAGE 0 THE STANDING GRAPH WAS NOT BUILT FOR (CalculationImp::StandOrRebuild): nothing has iterated, so it starts over from the SAME
// start (the seed, or the restored state, still unconsumed) on the stage's accelerator (already asked), the start's rule re-armed at the
// stage's own kT; RunStage builds the graph.
void AtomCalculation::RebuildFromGraphStart(const SCFStage& stage)
{
    ReturnToRestoredStart();
    ReturnToGraphStart(stage.params.SmearingkT, AskedAccelerator());
    DropStandingGraph();
}

// THE STAGE'S MIXER (policy StageMixer, qchem.SCFRecipe): an atom mixes its density matrix (no G space), beside the accelerator
// EnterStage admitted for this stage (AskedAccelerator: never Auto on an atom, whose Auto is DIIS).
SCFParams AtomCalculation::StageMixer(const SCFParams& p) const
{
    return ResolveStageMixer(p, /*gSpace*/false, AskedAccelerator(), AutoMixingRecipe(), "an atom");
}

bool AtomCalculation::RunStage(const SCFParams& asked)
{
    // An atom mixes as a molecule does: the stated accelerator beside linear D-mixing (no G space).
    const SCFParams mixing=StageMixer(asked);
    // THE DEGENERATE-LEVEL RULE (D-DEGEN-FILL, user 2026-11-08; filed by the atom since OOD-SOLID V-FACADE-HOIST (6)): a stated rule
    // passes; Auto is THIS facade's policy, orbital by orbital, which is what an atom always ran (the library's fill when nothing is
    // shared), and it changes nothing an atom can meet: the configuration PRESCRIBES every block's count (policy AtomConfiguration: an
    // atom never pools electrons across blocks, as a molecule's aufbau does), and a shell's 2l+1 m partners are ONE radial orbital of
    // its block, or each its own block with its own prescribed count, so a partly filled shell is never chosen among.
    const SCFParams params=ResolveDegenerateLevelFill(asked, SCFParams::DegenerateLevelFill::OrbitalByOrbital,
        "an atom: its configuration prescribes every block's electron count (policy AtomConfiguration), and a shell's m partners are one "
        "radial orbital of its block (or each their own block, with its own count), so no partly filled shell is chosen among: the rule "
        "orders only a block's own radial levels", true,
        // A GDM run (user 2026-11-08: guide the user; GDM works only on integer occupations): the fallback is the atom's D-mixing.
        DegenerateFillContext{.directMin=AskedAccelerator()==SCFAccelerators::Type::GDM, .fallback=DescribeDeclinedFallback(mixing)});
    const SCFStageKind kind = !RestartedFrom() ? SCFStageKind::Cold : RestartedFrom()->exact ? SCFStageKind::Restored : SCFStageKind::Carried;
    bool ok=IterateStage(params, kind);
    // POLICY RestoredOffDirectMinManifold (CalculationImp::WatchOffManifold, every kind): the watch IterateGraph armed stopped a restored
    // kT = 0 stage whose Ladder retreated off GDM; it has filed its own result, and a NEW stage starts here on the cold recipe (RunColdStage).
    if (auto cold=GoColdIfOffManifold(Options().recipe, params)) ok=*cold;
    // The pilot builds a fresh iterator per re-convergence, so its iterations are counted here (OpenWork row, 2026-11-14).
    if (ok && itsSizesAMesh && !itsPiloted && itsSetup->opts.accuracy.eps>0.0) CountPilotIterations(PilotGrids(params));
    return true;
}

bool AtomCalculation::IterateStage(const SCFParams& params, SCFStageKind kind)
{
    // The atomic SCF writes into the CALLER'S report run, as every facade does (user ruling D, 2026-11-02): scfrun, valgen, the
    // valence-basis generator and the tests that read the report open it.  With no run open every write is a no-op.
    namespace rpt = qchem::report;
    {   // the "what recipe am I running" header
        rpt::Section scf("scf");
        ReportSCFRecipe(params, AcceleratorTag(), AtomRecipeKeys(itsSetup->opts, itsSetup->Ne, itsSetup->PseudoValence()));
        policy::ReportFDStopMeasure(params.MinFD);   // what the [F,D] stop gate reads, and where MinFD came from (OpenWork row 386)
        // THE RECIPE POLICY'S REPORT (qchem.SCFRecipe; filed by the atom since OOD-SOLID V-FACADE-HOIST (6)): an atom's Auto / Insulator
        // is the molecular column -- the stated accelerator (DIIS by default) beside linear D-mixing.
        ReportRecipe(Tag(), itsSetup->opts.recipe, kind, AskedAccelerator(), AskedAccelerator(), StageMixer(params),
                     {}, "accelerator (Auto = DIIS)", "the atom's column, the molecular one: the accelerator + linear D-mixing");
        ReportAccuracy(itsSetup->opts.accuracy, itsSizesAMesh && itsSetup->opts.accuracy.eps>0.0
            ? std::string("the XC radial mesh and the Hartree route's mesh or Coulomb fit (the atom pilot, at the converged density)")
            : std::string(kNoAccuracyConsumerYet));
    }
    if (!TakeStandingGraph()) BuildGraph();   // the graph Prepare stood up (in its caller's run) for this stage: reuse it, once
    WireIteratorToCaller();

    RecordSmearing(params.SmearingFunction());
    (void)IterateGraph(params, StageMixer(params), GraphStartRestored());   // the base's stage iterate: mixing resolved, the exact-resume Pulay policy, the GDM floor row
    DropRestoredStart();   // the graph has iterated: no stage rebuilds from its start
    // (No end-of-run cache snapshot since S6: each owner-held table reported its own bytes under `cache` where it was filled.)
    RebuildSampling();
    // THIS SCF's OWN RESULT, where it ended (user ruling 2026-12-17, option (c)): a pilot round files its own in its `rounds` row, and the
    // run's total is the base's `scfTotal` (ReportRunSCF).
    ReportStageResult();
    // The stage answers the ITERATOR's verdict (every gate met), as the molecule's and the solid's do; Iterate's own return reads the drho
    // gate alone, so a capped stage with drho met used to answer true here and the grid pilot ran on an unconverged density.
    return Iterator()->Converged();
}



void AtomCalculation::RebuildSampling()
{
    const auto* wf = Iterator()->GetWaveFunction();
    KeepStageDensity(*wf, "AtomCalculation");   // rho(r) and m(r), the NEW attempt's, built together (the base owns them)

    itsOccupied.clear();
    for (const auto& [e, o] : WalkOccupied())   // ascending energy
        itsOccupied.push_back({e, &RequireFace<sf_t>(o, "AtomCalculation occupied orbitals", "an orbital")});
}


double                 AtomCalculation::Energy()      const {return Iterator()->GetEnergy().GetTotalEnergy();}
qchem::EnergyBreakdown AtomCalculation::EnergyTerms() const {return Iterator()->GetEnergy();}
double                 AtomCalculation::TotalCharge() const
{
    // V1.25: this LEAKED before -- MakeChargeDensity BUILDS a whole composite density, and the raw pointer
    // was dropped after reading one number off it.  The owning return makes the temporary free itself.
    return Iterator()->GetWaveFunction()->MakeChargeDensity()->GetTotalCharge();
}

const AtomCalculation::sf_t& AtomCalculation::HOMO()    const {assert(!itsOccupied.empty()); return *itsOccupied.back().second;}
const AtomCalculation::sf_t& AtomCalculation::Orbital(size_t i) const {assert(i<itsOccupied.size()); return *itsOccupied[i].second;}
size_t                       AtomCalculation::NumOccupied() const {return itsOccupied.size();}

const AtomCalculation::orbitals_t* AtomCalculation::Orbitals(const Irrep& qns) const
{
    return Iterator()->GetWaveFunction()->GetOrbitals(qns);
}

bool   AtomCalculation::IsConverged()    const {return Iterator()->Converged();}

// THE RESPONSE DOOR (within each block): the molecule's StaticPolarizability builds the same three pieces the same way.
namespace
{
const qchem::WaveFunction::tWaveFunction<double>& ConvergedWaveFunction(const qchem::SCFIterator::tSCFIterator<double>* it, const char* who)
{
    const auto* wf = it ? it->GetWaveFunction() : nullptr;
    if (!wf) throw std::logic_error(std::string("AtomCalculation::")+who+": no converged wave function (run a stage first)");
    return *wf;
}
} // namespace

// POLICY MinimumCheck (doc/MinimumCheckPlan.md M7): the molecule's check through the atom's response door.  The rotations are those of each
// irrep block onto itself: within l (and within m on a Ylm run), so a rotation that mixes l (a lower symmetry, M5 (c)) is not checked.
std::optional<policy::MinimumCheckReading> AtomCalculation::CheckMinimum(const SCFParams&)
{
    if (!Options().minimumCheck.value_or(true)) return std::nullopt;
    const auto* wf=Iterator() ? Iterator()->GetWaveFunction() : nullptr;
    if (!wf || !Iterator()->Converged()) return std::nullopt;   // no stationary point: the cap's own failure already speaks
    const Hamiltonian::Model model=*itsSetup->opts.model;
    if (IsDirac(model))
    {   // a four-component state is a MINIMAX: rotations into the negative-energy sea lower E by ~2c^2, so "lowest eigenvalue < 0" says nothing
        policy::ReportMinimumNotChecked("a Dirac (four-component) state is a minimax, not a minimum: its rotations into the negative-energy "
                                        "states lower the energy by ~2c^2, so the orbital Hessian's lowest eigenvalue does not judge it");
        return std::nullopt;
    }
    if (const Hamiltonian::TermGaps gaps=Ham()->MissingδF_δD(); !gaps.empty())
    {
        std::string why="no response kernel: these density-dependent terms cannot be linearised yet ("+ToString(Hamiltonian::Roles(gaps))+"):";
        for (const auto& g : gaps) why+="\n    "+g.why;
        policy::ReportMinimumNotChecked(why);
        return std::nullopt;
    }
    qchem::report::Timed timed("scf: minimum check (orbital Hessian, Davidson; its kernel builds nest)");   // the cost census
    // The Hessian's gaps, its frame, its kernel and its margin all at ONE density, the state's own (Response::CanonicalOrbitals).
    const auto own=Response::MakeCanonicalOrbitals(*wf, *Ham(), BasisView(), StageDensity());
    const Response::Reference ref=Response::MakeReference(*wf, OccupationConfig{}, {.acrossK=true, .acrossSpin=false}, own, Response::FoldedBlocks::SelfPaired);
    const Response::OrbitalFrame<double> frame=Response::MakeOrbitalFrame(ref, *wf, BasisView()->GetOverlap(), own);
    const auto kernel=MakeResponseKernel();
    const bool polarized=StateSpin()==SpinGroup::Polarized;
    const bool aDFTTermIsPresent = Hamiltonian::IsDFT(model) || itsSetup->opts.atom.xc.has_value();   // an xc override on an HF model is DFT too
    // HF exchange sees the imaginary part of δD; J and the radial atom's semilocal XC do not (M5 (b) R1; the atom builds no hybrid, no +U)
    const bool aTermSeesAnImaginaryδD = model==Hamiltonian::Model::HF && !aDFTTermIsPresent;
    policy::RealBlockCheckContext ctx{.polarized=polarized,
                                      .complexRotationsSeeOnlyTheirGap=!aTermSeesAnImaginaryδD, .zeroMargin=policy::ZeroModeMargin(own.fdAllBlocks)};
    ctx.scope="the INTERNAL check (each l block's rotations onto itself, real)";
    if (!polarized) ctx.scope+="; an UnPolarized run's spin-polarizing (RHF -> UHF) rotations are the external check (its own row)";
    ctx.scope+="; rotations that mix l (a lower symmetry) are not checked (doc/MinimumCheckPlan.md M5 (c))";
    ctx.externalScope="the spin-polarising rotations (kappa_up = -kappa_down) of each l block onto itself, real; rotations that also mix l are "
                      "not checked (M5 (c))";
    auto r=policy::CheckAndReportRealBlocks(ref, frame, *kernel, ctx);
    if (r.lowest.size()>0) r.lowest=Response::ToStoredOrbitals(ref, own, r.lowest);   // StepOffSaddle rotates the wave function's stored orbitals
    return r;
}

bool AtomCalculation::StepOffSaddle(const policy::MinimumCheckReading& r, const SCFParams&, size_t kick)
{
    const auto* wf=Iterator() ? Iterator()->GetWaveFunction() : nullptr;
    if (!wf || r.lowest.size()==0) return false;
    qchem::report::Timed timed("scf: step off a saddle (line search along the soft rotation)");   // the cost census
    const Response::Reference ref=MakeResponseReference();
    auto rotated=[&](double t){ return Response::MakeRotatedDensity(ref, *wf, BasisView()->GetOverlap(), itsSetup->densityMaker, r.lowest, t); };
    auto energyAt=[&](double t)
    {
        auto cd=rotated(t);
        Ham()->RefreshForDensity(BasisView(), cd.get());
        return Ham()->GetTotalEnergy(cd.get()).GetTotalEnergy();
    };
    const policy::SaddleStep step=policy::SearchAlongSoftDirection(energyAt, kick);
    policy::ReportSaddleStep(r, step);
    if (!(step.e<step.e0)) return false;
    itsCarried=rotated(step.t);   // the rotated density drives the next stage's first Fock (BuildGraph: a working density, as a pilot's carry)
    StartNotExact();
    return true;
}

Response::Reference AtomCalculation::MakeResponseReference() const
{
    return Response::MakeReference(ConvergedWaveFunction(Iterator(), "MakeResponseReference"), OccupationConfig{},
                                   {.acrossK=true, .acrossSpin=false}, std::numeric_limits<double>::quiet_NaN(),
                                   Response::FoldedBlocks::SelfPaired);   // a Yl block folds its m partners into g: within-block only
}
Response::OrbitalFrame<double> AtomCalculation::MakeResponseFrame(const Response::Reference& ref) const
{
    return Response::MakeOrbitalFrame(ref, ConvergedWaveFunction(Iterator(), "MakeResponseFrame"), BasisView()->GetOverlap());
}
std::unique_ptr<Hamiltonian::ResponseKernel<double>> AtomCalculation::MakeResponseKernel() const
{
    if (!StageDensity()) throw std::logic_error("AtomCalculation::MakeResponseKernel: no stage density (run a stage first)");
    return Ham()->MakeResponseKernel(BasisView(), StageDensity());
}

BasisSet::irrepv_t AtomCalculation::GetIrreps(const Spin& ms) const
{
    return BasisView()->GetIrreps(ms);
}

const AtomCalculation::orbital_t* AtomCalculation::GetOrbital(size_t index, const Irrep& qns) const
{
    // Iterate<orbital_t>() yields the concrete orbitals in level order (matches the old QchemTester
    // accessor) -- the plain Iterate() order is not the per-irrep level order the Dirac diagnostics want.
    const auto* orbs = Iterator()->GetWaveFunction()->GetOrbitals(qns);
    for (const auto* o : orbs->template Iterate<orbital_t>())
        if (index-- == 0) return o;
    return nullptr;
}

//====================================================================================================
//  THE SAVED STATE (V-FACADE-STATE): the atom's hooks and its restart
//====================================================================================================
std::string AtomCalculation::StateFunctional() const {return FunctionalName();}
std::string AtomCalculation::KindTag()         const {return "atom "+thePeriodicTable().GetSymbol(itsSetup->Z);}


std::string AtomCalculation::FunctionalName() const
{
    if (itsSetup->PseudoAtom())   // the PP front door: LDA (Dirac + VWN5), PADE or HF, as stated (the setup refuses any other)
        return itsSetup->opts.atom.xc ? "LDA (xc override)" : *itsSetup->opts.model==Model::PADE ? "PADE" : *itsSetup->opts.model==Model::HF ? "HF" : "LDA";
    return ModelName(*itsSetup->opts.model)+(itsSetup->opts.atom.xc ? " (xc override)" : "");
}

StateSummary AtomCalculation::MakeStateSummary() const
{
    if (!Iterator() || !Iterator()->GetWaveFunction()) throw std::logic_error("AtomCalculation: no wave function yet");
    StateSummary s{.label=Tag(), .converged=Iterator()->Converged(), .iterations=GraphIterations(),
                   .energy=Iterator()->GetEnergy().GetTotalEnergy(), .charge=StageDensity() ? StageDensity()->GetTotalCharge() : 0.0,
                   .recipe="model "+FunctionalName()+", basis "+AtomTypeName(itsSetup->opts.atom.type)+", accelerator "+AcceleratorTag()};
    RecordResidual(s, Ham() ? Ham()->DeltaRhoLabel() : std::string("Δρ"));
    return s;
}

void AtomCalculation::RecordState(StateRecord& r, std::optional<Smearing> smearing) const
{
    Calculation::RecordState(r, smearing);   // the structure, electron and block keys, and the blocks
    const RunOptions& o=itsSetup->opts;
    StateFingerprint& fp=r.fp;
    // ---- REFUSE: the saved D is a matrix over THIS radial basis's functions (the blocks' sizes are the shared keys) ----
    fp.refuseStr["basis.family"]="radial "+AtomTypeName(o.atom.type);
    fp.refuseNum["basis.pool"]={double(int(o.atom.basisPool)), double(o.atom.N), o.atom.emin, o.atom.emax, double(o.atom.ltrim)};
    fp.refuseNum["basis.exponents"]=o.atom.exponents;
    {
        std::vector<double> byL;   // l, count, exponents... per entry
        for (const auto& [l,es] : o.atom.exponentsByL) { byL.push_back(l); byL.push_back(es.size()); byL.insert(byL.end(), es.begin(), es.end()); }
        fp.refuseNum["basis.exponentsByL"]=byL;
    }
    fp.refuseNum["pp.valence"]={itsSetup->pp ? double(itsSetup->pp->Valence(thePeriodicTable().GetSymbol(itsSetup->Z))) : 0.0};
    if (!o.atom.configuration.empty()) fp.refuseStr["configuration"]=o.atom.configuration;   // a state of another configuration seeds nothing (stated only: the derived default keeps its old fingerprint)
    // ---- WARM ----
    if (*o.model==Model::Xalpha) fp.warmNum["xc.xalpha"]={o.xalpha};
    // The grids the run CONVERGED ON (V-FACADE-HOIST (b)): a DFT atom's are \c itsGrids, as resolved and as its pilot raised them, so a
    // restart of this state at the same eps adopts them (SizedBySavedState) and compares equal; the entry mesh named only where it climbed FROM.
    const int xcRadial=itsSizesAMesh ? itsGrids.xcRadial : o.quadratureMesh->nRadial;
    const auto& route=itsDFT ? itsGrids.coulomb : o.coulomb;
    fp.warmNum["grids.mesh"]={double(xcRadial), double(o.quadratureMesh->angularDegree), double(int(o.quadratureMesh->radial)), double(int(o.quadratureMesh->angular))};
    fp.warmNum["xc.fit"]={double(int(o.vxcFit))};
    fp.warmNum["coulomb.route"]={double(int(route.fit)), double(int(route.solver)), double(route.lMax), double(route.nRadial)};
    if (itsDFT) fp.warmNum["grids.coulombFitRung"]={double(itsGrids.fitRung)};
    if (itsSizesAMesh) fp.recordNum["accuracy.eps"]={o.accuracy.eps};   // RECORDED: the grids.* entries judge its effect; SizedBySavedState reads it
    fp.warmNum["ortho.kind"]={double(int(*o.ortho))};
}


namespace
{
//! \brief A STATE SIZED FOR THIS TARGET (the molecule's and the solid's \c SizedBySavedState, for the atom's grids; V-FACADE-HOIST (b)):
//! a setup whose eps the saved state was made at adopts the grids that state CONVERGED ON -- what the atom pilot settled for that eps -- so
//! an exact resume stays exact and a view of the run's own state is exact too.  Null when nothing is adopted (another eps, eps 0, another
//! kind, an older state without the keys, grids already sized); else the adopted setup, and \a why says what and why.
std::shared_ptr<const AtomSetup> SizedBySavedState(const std::shared_ptr<const AtomSetup>& setup, const SavedState& saved, std::string& why)
{
    if (setup->sizedGrids || saved.kind!="atom" || !(setup->opts.accuracy.eps>0.0)) return nullptr;
    const auto& w=saved.fingerprint.warmNum;
    auto key=[&](const char* k, size_t n) -> const std::vector<double>*
    { auto it=w.find(k); return it!=w.end() && it->second.size()==n ? &it->second : nullptr; };
    const auto& r=saved.fingerprint.recordNum;
    const auto* eps=[&]() -> const std::vector<double>* { auto it=r.find("accuracy.eps"); return it!=r.end() && it->second.size()==1 ? &it->second : nullptr; }();
    const auto* xc =key("grids.mesh", 4);
    const auto* cr =key("coulomb.route", 4);
    const auto* fit=key("grids.coulombFitRung", 1);
    if (!(eps && xc && cr && fit && (*eps)[0]==setup->opts.accuracy.eps)) return nullptr;
    auto adopted=std::make_shared<AtomSetup>(*setup);
    adopted->sizedGrids=AtomSetup::SizedGrids{.xcRadial=int((*xc)[0]), .hartreeRadial=int((*cr)[3]), .fitRung=int((*fit)[0])};
    std::ostringstream os;
    os<<"the saved state's grids (XC radial "<<int((*xc)[0])<<", Hartree radial "<<int((*cr)[3])<<", Coulomb-fit rung "<<int((*fit)[0])
      <<") were sized for this accuracy (eps "<<(*eps)[0]<<")";
    why=os.str();
    return adopted;
}
} //anonymous namespace

Outcome<std::unique_ptr<StateView>, RestartRefusal>
AtomCalculation::ViewState(const std::string& path, std::shared_ptr<const AtomSetup> setup)
{
    std::unique_ptr<StateView> view;
    const RestoreSteps steps{.tag="[atom view] ", .refusedTag="[atom view]", .view=true, .read=ReadState,
                             .adopt=[&](const SavedState& s, std::string& why){ auto a=SizedBySavedState(setup, s, why); if (a) setup=std::move(a); return bool(a); }};
    auto refused=RestoreSkeleton(path, steps, [&](SavedState saved) -> std::optional<RestartRefusal>
    {
        std::unique_ptr<AtomCalculation> c(new AtomCalculation(BuildOnly{}, std::move(setup), nullptr));
        {
            qchem::report::Scope basis("basis");
            c->AdoptBasis(std::unique_ptr<BasisSet::Real_BS>(BuildBasis(c->itsSetup->opts, c->itsSetup->Z, *c->itsEC)));
        }
        auto parts=c->MakeViewParts(saved);
        if (!parts) return parts.Error();
        ViewParts v=parts.TakeValue();
        view=std::make_unique<StateView>(std::move(c), std::move(saved), std::move(v.judged), std::move(v.blocks), std::move(v.rho), v.up, v.down);
        return std::nullopt;
    });
    using O=Outcome<std::unique_ptr<StateView>, RestartRefusal>;
    return refused ? O::Fail(std::move(*refused)) : O::Ok(std::move(view));
}

Outcome<std::unique_ptr<AtomCalculation>, RestartRefusal>
AtomCalculation::Restart(const std::string& path, std::shared_ptr<const AtomSetup> setup, const SCFParams& params, Observer onIteration)
{
    auto R=PrepareRestart(path, std::move(setup), params, std::move(onIteration));
    if (R) { (void)R.Value()->ConvergeStage(params); R.Value()->ReportRunSCF(); }   // a restart is a run: its total, as Converge's
    return R;
}

Outcome<std::unique_ptr<AtomCalculation>, RestartRefusal>
AtomCalculation::PrepareRestart(const std::string& path, std::shared_ptr<const AtomSetup> setup, const SCFParams& params,
                                Observer onIteration)
{
    std::unique_ptr<AtomCalculation> c;
    const std::string tag="[atom restart] ";
    const RestoreSteps steps{.tag=tag, .refusedTag="[atom restart]", .read=ReadState,
                             .adopt=[&](const SavedState& s, std::string& why){ auto a=SizedBySavedState(setup, s, why); if (a) setup=std::move(a); return bool(a); },
                             .adoptRow="RestartAdoptsGrids", .adoptDecided="the restart runs on the saved state's atom grids, no pilot"};
    auto refused=RestoreSkeleton(path, steps, [&](SavedState state) -> std::optional<RestartRefusal>
    {
        c.reset(new AtomCalculation(BuildOnly{}, std::move(setup), std::move(onIteration)));
        {
            qchem::report::Scope basis("basis");
            c->AdoptBasis(std::unique_ptr<BasisSet::Real_BS>(BuildBasis(c->itsSetup->opts, c->itsSetup->Z, *c->itsEC)));   // BuildGraph reuses it
        }
        auto judged=c->RestoreStart(std::move(state), params, tag, path);   // the base's restore core: judged, its density built, recorded
        if (!judged) return judged.Error();
        c->ArmStart(judged->exact, !judged->moved, params.SmearingkT, c->AskedAccelerator());
        c->BuildGraph();
        c->StandGraph(c->AskedAccelerator(), c->itsSetup->opts.recipe, params.SmearingkT);   // the restore armed its start at this kT
        return std::nullopt;
    });
    using O=Outcome<std::unique_ptr<AtomCalculation>, RestartRefusal>;
    return refused ? O::Fail(std::move(*refused)) : O::Ok(std::move(c));
}

} // namespace qchem

namespace qchem
{
// ====================================================================================================================================
// THE ATOM'S GRIDS (pin 31; lane B 2026-11-14, the atom-below-NIST row).  Two approximations were fixed and eps-blind, and both pulled
// the energy DOWN: the 50-point XC radial mesh (Xe 0.6-1.7 mHa, U 1-6) and the Dunlap Coulomb fit on the s block x 2 (its robust energy
// is J - (Δρ|Δρ)/2 <= J: Slater U 32 mHa).  Converged, every atom lands above NIST.  So both are SIZED here, from the accuracy target.
// ====================================================================================================================================
namespace
{
//! The ladders the pilot climbs (policy, measured on Xe and U, Slater and Gaussian High, 2026-11-14): the XC count is flat from 100 on
//! Xe and from 150 on U Gaussian; the Hartree's radial-Poisson mesh moves U 40 μHa from 200 to 400 and nothing from 400 to 800.
constexpr int kAtomXCRadials[]     ={50, 75, 100, 150, 200, 300, 400};
constexpr int kAtomHartreeRadials[]={200, 300, 400, 600, 800, 1200};
constexpr int kAtomPilotRounds=3;   //!< the first round climbs freely; each later one confirms at the re-converged D, raising at most once
template <size_t N> std::optional<int> RungAbove(const int (&rungs)[N], int n)
{
    for (int r : rungs) if (r>n) return r;
    return std::nullopt;
}
}

void AtomCalculation::ResolveGrids()
{
    namespace H = qchem::Hamiltonian;
    itsGrids.coulomb=itsSetup->opts.coulomb;
    // The atom's Hartree routes are all fits (Multipole, Auxiliary; HF's unstated fit is its own exact J): an unstated route is the fit one,
    // resolved HERE (the policy layer) for every model, so the library never sees HartreeRoute::Auto (it throws on one).
    if (itsGrids.coulomb.route==H::HartreeRoute::Auto) itsGrids.coulomb.route=H::HartreeRoute::Fit;
    if (!itsSizesAMesh) return;   // all-electron HF, Dirac, 1-electron: no mesh, no Hartree grid to size
    const bool sized=itsSetup->opts.accuracy.eps>0.0;
    itsGrids.xcStated=itsSetup->opts.quadratureMesh->nRadial>0;
    itsGrids.xcRadial=itsGrids.xcStated ? itsSetup->opts.quadratureMesh->nRadial : kAtomXCRadials[0];
    using CF=H::CoulombFit;
    if (itsDFT)   // the Hartree route and its grid are a DENSITY model's to size; an HF pseudo-atom keeps HF's own exact J
    {
    if (itsGrids.coulomb.fit==CF::Delta)
        policy::Refuse("AtomHartreeRoute", "the δ Hartree route on an atom",
                       "its radial-Poisson projection needs angular channels, and the atom's mesh is the radial-only set (one direction), so every channel "
                       "above l = 0 aliases: Xe gives half its energy and never converges.  The Multipole route is the δ route's exact l = 0 form "
                       "on this rule -- state Multipole or Auxiliary, or leave the route unstated (Multipole)");
    if (itsGrids.coulomb.fit==CF::Auto)
    {
        itsGrids.coulomb.fit=CF::Multipole;
        policy::Report("AtomHartreeRoute", "the atom's Hartree is the radial-Poisson multipole route (l = 0)", policy::Verdict::Choose,
                       "no Hartree route stated: radial Poisson on the density's l = 0 channel is exact to its mesh and as cheap as the fit "
                       "(U 0.27 s vs 0.36 s); the Dunlap fit (Auxiliary) is one stated choice away");
    }
    if (itsGrids.coulomb.fit==CF::Multipole)
    {
        if (const auto a=H::AdmitCoulomb(*itsSetup->structure, itsGrids.coulomb, *itsSetup->opts.quadratureMesh); !a)
            policy::Refuse("AdmitCoulomb", "the stated Hartree route on this atom", a.Error());
        itsGrids.hStated=itsGrids.coulomb.nRadial>0;
        if (!itsGrids.hStated) itsGrids.coulomb.nRadial=kAtomHartreeRadials[0];
    }
    }
    itsGrids.fitRung=0;
    if (const auto& g=itsSetup->sizedGrids)   // a restart of a state sized for this eps: adopt its grids, no pilot (SizedBySavedState)
    {
        if (!itsGrids.xcStated) itsGrids.xcRadial=g->xcRadial;
        if (itsGrids.coulomb.fit==CF::Multipole && !itsGrids.hStated && g->hartreeRadial>0) itsGrids.coulomb.nRadial=g->hartreeRadial;
        if (itsGrids.coulomb.fit==CF::Auxiliary) itsGrids.fitRung=g->fitRung;
        itsPiloted=true;
        policy::Report("AtomGridsAdopted", "the atom runs on the saved state's sized grids: XC radial "+std::to_string(itsGrids.xcRadial),
                       policy::Verdict::Choose, "the state was converged on grids a pilot sized for this accuracy (eps "+
                       std::to_string(itsSetup->opts.accuracy.eps)+"), so they are adopted and the pilot does not run again");
        return;
    }
    const std::string xc=std::to_string(itsGrids.xcRadial);
    if (!sized)
        policy::Report("AtomGridsAsStated", "the atom's grids as stated: XC radial "+xc, policy::Verdict::Choose,
                       "accuracy eps = 0 states no target, so nothing is sized: the XC mesh enters at its rung, and the Dunlap fit (if stated) "
                       "is the s block x 2 (rung 0)");
    else if (!itsGrids.xcStated)
        policy::Report("AtomXCRadialClimbs", "the atom's XC radial mesh climbs from "+xc+" points to eps at the converged density",
                       policy::Verdict::Choose, "no XC radial count stated: the run sizes it from the accuracy target (pin 31), only up");
}

qchem::Hamiltonian::rHamiltonian* AtomCalculation::MakeHamiltonianOn(const Grids& g, const Hamiltonian::CoulombFitSlot<double>& slot) const
try
{
    namespace H = qchem::Hamiltonian;
    qcMesh::MeshParams mesh=*itsSetup->opts.quadratureMesh;
    mesh.nRadial=g.xcRadial;
    if (itsDFT && g.coulomb.fit==H::CoulombFit::Auxiliary && g.fitRung>0)
    {
        // The Dunlap fit above rung 0 (rung 0 is the basis's own CreateCDFitBasisSet, which the Hartree term fills itself).  A cross-cast
        // between two abstract faces: the radial basis realizes the ladder; a basis without one never reached a raised rung (PilotGrids).
        const auto* ladder=dynamic_cast<const BasisSet::Radial::CoulombFitLadder*>(BasisView());
        if (!ladder) throw std::logic_error("AtomCalculation::MakeHamiltonianOn: a raised Coulomb-fit rung on a basis without a CoulombFitLadder");
        using fit_t=std::shared_ptr<const BasisSet::rFIT_CD_ABS>;
        slot.GetOrFill([&]{return fit_t(ladder->MakeCoulombFitRung(g.fitRung));});
    }
    const std::string el=thePeriodicTable().GetSymbol(itsSetup->Z);
    const bool AHartreeFockPseudoAtom = itsSetup->PseudoAtom() && !itsSetup->opts.atom.xc && *itsSetup->opts.model==Model::HF;
    if (AHartreeFockPseudoAtom)   // HF on the pseudized one-electron part (lane G 2026-12-12)
        return H::Factory(Model::HF, itsSetup->opts.spin, itsSetup->structure, el, itsSetup->pp->Valence(el), mesh, *itsSetup->meshMaker,
                          qcMesh::NoSymmetry(), BasisView(), slot, itsSetup->opts.xalpha, H::XCRoute(itsSetup->opts.vxcFit, itsSetup->opts.xcRho), g.coulomb);
    return itsSetup->PseudoAtom()
        ? H::Factory(itsSetup->opts.spin, itsSetup->structure, el, itsSetup->pp->Valence(el), mesh, *itsSetup->meshMaker, qcMesh::NoSymmetry(), BasisView(),
                     slot, H::XCRoute(itsSetup->opts.vxcFit, itsSetup->opts.xcRho), g.coulomb, PseudoAtomXC(itsSetup->opts))
        : itsSetup->opts.atom.xc.has_value()
            ? H::Factory(itsSetup->opts.spin, itsSetup->structure, *itsSetup->opts.atom.xc, mesh, *itsSetup->meshMaker, qcMesh::NoSymmetry(), BasisView(), slot, H::XCRoute(itsSetup->opts.vxcFit, itsSetup->opts.xcRho), g.coulomb)
            : H::Factory(*itsSetup->opts.model, itsSetup->opts.spin, itsSetup->structure, mesh, *itsSetup->meshMaker, qcMesh::NoSymmetry(), BasisView(), slot, itsSetup->opts.xalpha,
                         H::XCRoute(itsSetup->opts.vxcFit, itsSetup->opts.xcRho), g.coulomb);
}
catch (const BasisSet::CoulombMetricNotPositive& e) {policy::RefuseCoulombFitMetric(e.what());}   // building the Dunlap term factors the fit's metric

// THE PILOT'S WARM START (policy AtomPilotWarmStart, approved by the user 2026-11-17): a pilot re-convergence starts its linear D step at
// the run's relax CEILING (MaxRelaxRo), not at its cold-start StartingRelaxRo; the accelerator is the run's own, unchanged.  The carried D
// is already at the answer in energy (|E1 - E_final| <= 4e-8 Ha, 3.4e-5 on SL_U), so the cold start's damping (0.1 on A_DFT, a far-from-
// seed recipe) only made DIIS work from damped inputs while the mixer climbed 0.1 -> 0.16 -> 0.26 -> ...
// WHERE MEASURED (a scoped best practice, not a law; lane B 2026-11-17, doc/Records/OpenWork_History5.md): the piloted atoms only --
// A_DFT_heavy SL/SG x Xe/U, the A_DFT_U Kr pair, the Gd q18 PP atom, the Mn q7 PP pilot, the Fe+/V+/Co+ cations -- each a RAISED-GRID
// re-convergence, which is a CHANGED H ([F,D] at the carried D 3e-5 .. 2e-2), not an exact resume.  Rounds per re-convergence:
//     atom      cold start   GDM    relax <= 0.3   start at the ceiling
//     Xe SL        15         28        11              7
//     Xe SG        21          9        20              5
//     U SL         10         14        10              7
//     U SG         14         17        17              6
//     Kr / Gd / Mn PP and the cations: within +-2 (they already start at 0.5 or 1.0, or are open shells GDM declines)
// Final energies of every variant agree to 6e-10 Ha.  GDM was NOT chosen here: it was slower in 7 of 9 closed-shell rounds, declines
// every open shell and is refused on the Auxiliary Vxc fit (pin 32) -- CLAUDE.md's "restarts use GDM" was measured on an exact resume
// ([F,D] ~4e-8), a different case.  A re-convergence whose D moved further (a stiffer H change) may want the cold start back.
SCFParams AtomCalculation::PilotWarmStart(const SCFParams& params) const
{
    SCFParams warm=params;
    if (params.StartingRelaxRo>=params.MaxRelaxRo) return warm;
    warm.StartingRelaxRo=params.MaxRelaxRo;
    policy::Report("AtomPilotWarmStart", "the pilot re-convergence's linear step starts at relax "+std::to_string(warm.StartingRelaxRo),
                   policy::Verdict::Choose, "the carried density is at the answer in energy, so the cold start's relax "+
                   std::to_string(params.StartingRelaxRo)+" only damps it; the accelerator is unchanged");
    return warm;
}

namespace
{
//! \brief The atom pilot's grids as a qchem.Climb client (V-PILOT-CLIMB step 3): one coordinate per active axis (the XC radial count, the
//! Hartree route's radial count, the Dunlap fit's rung -- the pilot's own lambdas name, read and raise each), the distance the pilot's own
//! worst term |ΔE| at its fixed D.  A point is the axis values in the pilot's axis order.
template <class Grids, class Axis>
class AtomGridsClient : public ClimbClient
{
public:
    using NameOf=std::function<std::string(Axis)>;
    using ValueOf=std::function<int(const Grids&, Axis)>;
    using AboveOf=std::function<std::optional<Grids>(const Grids&, Axis)>;
    using DistanceOf=std::function<double(const Grids&, const Grids&)>;
    AtomGridsClient(const Grids& base, const std::vector<std::pair<Axis,bool>>& axes, NameOf name, ValueOf value, AboveOf above, DistanceOf distance)
        : itsBase(base), itsAxisList(axes), itsName(std::move(name)), itsValue(std::move(value)), itsAbove(std::move(above)), itsDistance(std::move(distance))
    {
        for (const auto& [a, stated] : axes) itsAxes.push_back({itsName(a), ClimbTailModel::SingleDifference, stated});
    }
    ClimbPoint PointOf(const Grids& g) const {ClimbPoint p; for (const auto& [a, s] : itsAxisList) p.push_back(itsValue(g, a)); return p;}
    //! The grids a point names: the base grids with each axis's value set by walking that axis's ladder from the base (the pilot's own
    //! raise rule, so a value off the ladder cannot be named).
    Grids GridsOf(const ClimbPoint& p) const
    {
        Grids g=itsBase;
        for (size_t i=0;i<itsAxisList.size();i++)
        {
            const Axis a=itsAxisList[i].first;
            while (itsValue(g, a)<int(p[i]))
            {
                const auto up=itsAbove(g, a);
                if (!up) throw std::logic_error("AtomGridsClient: a point off the "+itsName(a)+" ladder");
                g=*up;
            }
            if (itsValue(g, a)!=int(p[i])) throw std::logic_error("AtomGridsClient: a point off the "+itsName(a)+" ladder");
        }
        return g;
    }
    const std::vector<ClimbAxis>& Axes() const override {return itsAxes;}
    Outcome<ClimbPoint, ClimbRungMissing> Above(const ClimbPoint& at, size_t axis) override
    {
        const auto up=itsAbove(GridsOf(at), itsAxisList[axis].first);
        if (!up) return Outcome<ClimbPoint, ClimbRungMissing>::Fail({});
        return Outcome<ClimbPoint, ClimbRungMissing>::Ok(PointOf(*up));
    }
    std::string Identity(const ClimbPoint& p) const override {return Name(p);}
    std::string Name(const ClimbPoint& p) const override
    {
        std::string s;
        for (size_t i=0;i<p.size();i++) s+=(s.empty() ? "" : ", ")+itsName(itsAxisList[i].first)+" "+std::to_string(int(p[i]));
        return s;
    }
    Outcome<ClimbDifference, ClimbRefusal> Distance(const ClimbPoint& a, const ClimbPoint& b) override
    {
        return Outcome<ClimbDifference, ClimbRefusal>::Ok(ClimbDifference(itsDistance(GridsOf(a), GridsOf(b))));
    }
private:
    Grids                              itsBase;
    std::vector<std::pair<Axis,bool>>  itsAxisList;
    NameOf itsName; ValueOf itsValue; AboveOf itsAbove; DistanceOf itsDistance;
    std::vector<ClimbAxis>             itsAxes;
};
} // namespace

// THE ATOM PILOT (pin 31; the molecule's mesh pilot, one-dimensional per axis).  The run has converged on its entry grids.  At THIS D,
// each unstated axis climbs its ladder: the distance between a rung and the rung above is the worst change of any term energy (each axis
// moves only its own term), and the rung's error is the single-difference tail (qchem.Climb, PerAxis).  Up to three axes: the XC radial count, the Hartree route's
// radial count (Multipole) or the Dunlap fit's rung (Auxiliary).  A stated axis is audited once and never raised.  If anything was raised,
// rebuild on the raised grids, re-converge ONCE from the carried D, and confirm (each later round raises an axis at most once).
size_t AtomCalculation::PilotGrids(const SCFParams& params)
{
    size_t reconverged=0;
    namespace rpt = qchem::report;
    const rpt::Phase censusPhase("pilot");   // the cost census: the pilot's re-convergences and audits read "pilot/..." under their stage
    namespace H = qchem::Hamiltonian;
    itsPiloted=true;
    const double target=itsSetup->opts.accuracy.Target(ClientConsumes::Energy, 1);
    const auto* ladder=dynamic_cast<const BasisSet::Radial::CoulombFitLadder*>(BasisView());
    const bool  dunlap=itsGrids.coulomb.fit==H::CoulombFit::Auxiliary;
    const std::string tag="[atom pilot] ";
    qchem::FormatGuard keep(std::cout);
    // ONE NAME FOR ONE ROLE (D-REPORT-TREE-REVIEW B4, lane B 2026-12-03): the grid pilot is `gridPilot` in every facade (it was atomPilot /
    // xcMeshPilot / rasterPilot), with `sizes` saying which grid it sizes, so a reader finds it under one key.
    rpt::Section pilot("gridPilot");
    rpt::Set("sizes", "atomRadial");
    rpt::Set("measure", "E"); rpt::Set("target", target);
    if (dunlap && !ladder)
        policy::Report("AtomCoulombFitNotSized", "the Dunlap fit stays at the basis's own (rung 0)", policy::Verdict::Warn,
                       "this radial basis carries no CoulombFitLadder, so its fit cannot be climbed; its energy error is -(Δρ|Δρ)/2, unmeasured");
    enum class Axis {XC, Hartree, Fit};
    auto name=[](Axis a){return a==Axis::XC ? std::string("xcRadial") : a==Axis::Hartree ? std::string("hartreeRadial") : std::string("coulombFitRung");};
    auto value=[](const Grids& g, Axis a){return a==Axis::XC ? g.xcRadial : a==Axis::Hartree ? g.coulomb.nRadial : g.fitRung;};
    auto above=[&](const Grids& g, Axis a) -> std::optional<Grids>
    {
        Grids u=g;
        if (a==Axis::XC)      { auto n=RungAbove(kAtomXCRadials, g.xcRadial);           if (!n) return std::nullopt; u.xcRadial=*n; }
        if (a==Axis::Hartree) { auto n=RungAbove(kAtomHartreeRadials, g.coulomb.nRadial); if (!n) return std::nullopt; u.coulomb.nRadial=*n; }
        if (a==Axis::Fit)     { if (g.fitRung+1>=BasisSet::Radial::CoulombFitLadder::kCoulombFitRungs) return std::nullopt; u.fitRung=g.fitRung+1; }
        return u;
    };
    std::vector<std::pair<Axis,bool>> axes{{Axis::XC, itsGrids.xcStated}};   // (axis, stated)
    if (itsGrids.coulomb.fit==H::CoulombFit::Multipole) axes.push_back({Axis::Hartree, itsGrids.hStated});
    if (dunlap && ladder)                               axes.push_back({Axis::Fit, false});

    for (int round=0; round<kAtomPilotRounds; round++)
    {
        rpt::Row row("rounds");
        const qchem::ChargeDensity::rDM_CD* d=StageDensity();
        auto key=[](const Grids& g){return std::to_string(g.xcRadial)+"/"+std::to_string(g.coulomb.nRadial)+"/"+std::to_string(g.fitRung);};
        std::map<std::string, H::TermEnergyValues> probes;   // each grid sampled once at this D: every term's energy, no block (ruling 2026-12-21)
        probes.emplace(key(itsGrids), Ham()->RefreshFor(BasisView(), d).MakeTermEnergyValues());
        auto probe=[&](const Grids& g) -> const H::TermEnergyValues&
        {
            if (auto it=probes.find(key(g)); it!=probes.end()) return it->second;
            // A REFERENCE RUN: its own mesh and fit reports go to a nested run, so this run's `hamiltonian` keeps describing what it USED;
            // inside it, the reference Hamiltonian files under its own `hamiltonian` (D-REPORT-TREE-REVIEW B1).
            rpt::SubRun reference("atom pilot reference "+key(g), "gridPilot", {{"grids", key(g)}});
            rpt::Scope hamiltonian("hamiltonian");
            H::CoulombFitSlot<double> slot;   // a reference's own fit (a raised rung), never the run's
            const std::unique_ptr<H::rHamiltonian> h(MakeHamiltonianOn(g, slot));
            return probes.emplace(key(g), h->RefreshFor(BasisView(), d).MakeTermEnergyValues()).first->second;
        };
        auto distance=[&](const Grids& a, const Grids& b)
        {
            // E(a) − E(b) term by term, paired by role (ΔE: energies only, no block was built).
            const auto diff=probe(a)-probe(b);
            if (!diff) throw std::logic_error("AtomCalculation::PilotGrids: two grids' Hamiltonians do not pair: "+diff.Error().details);
            double worst=0.0;
            for (const auto& t : diff->MakeΔE()) worst=NanMax(worst, std::fabs(t.ΔE));   // a NaN reaches the climb, which refuses it (D-NAN-SWALLOW-PROD)
            return worst;
        };
        // THE CLIMB (V-PILOT-CLIMB step 3, controller 2026-12-12): qchem.Climb with the PER-AXIS stop -- each axis climbs alone, the earlier
        // axes' raises held (each axis moves only its own term) -- and the single-difference tail model (each ladder is one family).  The
        // engine's shared rules apply as to every pilot: a ladder's top ends the axis unaudited, a stated axis is measured and never raised, a
        // confirming round raises each axis at most once, and a refused reference (none today: the atom builds no reference it cannot hold)
        // ends the round NOT SETTLED with a policy row.  The axes' order and rungs are this pilot's, unchanged.
        AtomGridsClient<Grids, Axis> client(itsGrids, axes, name, value, above, distance);
        const ClimbResult climb=Climb(client, client.PointOf(itsGrids),
                                      ClimbRules{.target=target, .stop=ClimbRules::Stop::PerAxis, .maxRaises = round>0 ? 1 : 0});
        rpt::json steps=rpt::json::array();
        for (const ClimbStep& st : climb.steps)
        {
            const Axis axis=axes[st.axis].first;
            const Grids cur=client.GridsOf(st.rung), up=client.GridsOf(st.reference);
            steps.push_back({{"axis",name(axis)}, {"rung",value(cur,axis)}, {"reference",value(up,axis)}, {"delivered",st.delivered},
                             {"tailEstimate",st.tailEstimate}, {"over",st.over}});
            steps.back()["climb"]=ClimbStepRecord(st, [&](const ClimbPoint& p){return client.Name(p);});   // the one step schema (V-PILOT-CLIMB step 5)
            std::cout<<tag<<"round "<<round<<"  "<<name(axis)<<" "<<value(cur,axis)<<" vs "<<value(up,axis)<<": |ΔE| "
                     <<std::scientific<<std::setprecision(2)<<st.delivered<<", tail "<<st.tailEstimate<<(st.over ? " > " : " <= ")<<target<<std::defaultfloat<<std::endl;
        }
        const Grids next=client.GridsOf(climb.point);
        for (size_t i=0;i<climb.axisEnd.size();i++)
        {
            const Axis axis=axes[i].first;
            const ClimbResult::End e=climb.axisEnd[i];
            if (e==ClimbResult::End::AxisEnd)
            {
                std::cout<<tag<<"WARNING: "<<name(axis)<<" "<<value(next,axis)<<" is the ladder's top: unaudited, not settled"<<std::endl;
                policy::Report("AtomGridLadderTop", name(axis)+" at its ladder's top "+std::to_string(value(next,axis)), policy::Verdict::Warn,
                               "no rung above it to measure against, so its error against eps "+std::to_string(target)+" is unknown");
            }
            else if (e==ClimbResult::End::StatedOver)
            {
                const ClimbStep* last=nullptr;
                for (const ClimbStep& st : climb.steps) if (st.axis==i) last=&st;
                policy::Report("AtomStatedGridOverTarget", "the stated "+name(axis)+" "+std::to_string(value(next,axis))+" misses eps",
                               policy::Verdict::Warn, "a stated grid is audited, never raised (pin 31): tail estimate "+std::to_string(last ? last->tailEstimate : 0.0)+
                               " > target "+std::to_string(target)+"; the rung above, "+std::to_string(last ? value(client.GridsOf(last->reference),axis) : 0)
                               +", would be the next try");
            }
            else if (e==ClimbResult::End::Refused)
            {
                std::cout<<tag<<"WARNING: "<<name(axis)<<": a reference was refused ("<<(climb.refusal ? climb.refusal->reason : std::string("no reason"))
                         <<"), so the grids are NOT SETTLED"<<std::endl;
                policy::Report("AtomGridPilotNotSettled", "the atom pilot stops on "+name(axis)+" "+std::to_string(value(next,axis))+", NOT SETTLED",
                               policy::Verdict::Warn, "a reference the climb needed was refused ("+(climb.refusal ? climb.refusal->reason : std::string("no reason"))
                               +"), and a single-difference ladder has no model to predict past it, so its error against eps "+std::to_string(target)+" is unknown");
            }
        }
        const bool raised=climb.raises>0;
        rpt::Set("round", round); rpt::Set("steps", steps);
        rpt::Set("climbEnd", NameOf(climb.end)); rpt::Set("climbRaises", climb.raises);
        rpt::Set("grids", rpt::json{{"xcRadial",next.xcRadial}, {"hartreeRadial",next.coulomb.nRadial}, {"coulombFitRung",next.fitRung}});
        if (!raised) { std::cout<<tag<<"settled: every axis meets eps "<<target<<" at this D"<<std::endl; break; }
        if (round+1==kAtomPilotRounds)
        {
            std::cout<<tag<<"WARNING: the last round raised; its grids are NOT audited at the re-converged D"<<std::endl;
            policy::Report("AtomPilotRoundCap", "the atom pilot stops after "+std::to_string(kAtomPilotRounds)+" rounds", policy::Verdict::Warn,
                           "the last round raised a grid, and its re-converged density is not audited again");
        }
        // Raised: rebuild on the raised grids (a fresh fit slot when the rung moved) and re-converge ONCE from the carried D.
        if (next.fitRung!=itsGrids.fitRung) itsCoulombFit=std::make_unique<H::CoulombFitSlot<double>>();
        itsGrids=next;
        itsCarried=Iterator()->GetWaveFunction()->MakeChargeDensity();
        // THE RE-CONVERGENCE IS A STAGE (OOD-SOLID V-FACADE-HOIST (5), lane B 2026-12-23), as the solid's pilot round is: its own header,
        // graph, iterate (IterateGraph: the policy rows and the stage's symmetry health), and its OWN result in its round's row.  The run's
        // count is the stage the pilot started from plus the rounds (RunStage's CountPilotIterations), so the stage's shares are put back.
        const SCFIterationShares stage=IterationShares();
        StartPilotRound();
        (void)IterateStage(PilotWarmStart(params), SCFStageKind::Carried);
        RestoreIterationShares(stage);
        reconverged+=Iterator()->GetIterationCount();
        if (!Iterator()->Converged()) { std::cout<<tag<<"WARNING: the re-convergence on the raised grids did not converge"<<std::endl; break; }
        if (round+1==kAtomPilotRounds) break;
    }
    return reconverged;
}

//====================================================================================================
//  ATOMIC ORBITALS IN THE 3D VIEW (OpenWork §2 "an honest atomic op(r)"; lane G 2026-12-11): a level's radial orbital x a real Y_lm,
//  display only
//====================================================================================================

namespace
{
//! \f$\psi_m(\mathbf r)=\sqrt{4\pi}\,\phi(|\mathbf r|)\,Y_{lm}(\hat r)\f$ over a BORROWED radial orbital \f$\phi\f$ (an atom orbital evaluates its radial
//! factor alone: the irrep carries the angle), with its analytic gradient.  \f$Y_{lm}=s\,S(\mathbf r)/r^l\f$: \f$S\f$ is the solid harmonic
//! (\c Math::YlmCartesian, a homogeneous degree-l polynomial) and \f$s\f$ its scale to \c Math::RealYlm, fixed at construction (YlmCartesian is
//! RealYlm up to a sign per m) and checked at a second direction.  At the nucleus: l = 0 gives \f$\phi(0)\f$ and no gradient; l = 1 has
//! \f$\psi\to\sqrt{4\pi}\,\phi'(0)\,sS\f$ (\f$\phi\sim r\f$), so its gradient is \f$\sqrt{4\pi}\,\phi'(0)\,s\nabla S\f$ with \f$\phi'(0)\f$ from
//! \f$\phi(\epsilon\hat z)/\epsilon\f$ Richardson-extrapolated (error \f$O(\zeta^2\epsilon^2)\f$, \f$\epsilon=10^{-8}\f$ bohr); l >= 2 vanishes there with its gradient.
class AtomicOrbitalField : public DifferentiableFunction<double>
{
public:
    AtomicOrbitalField(const DifferentiableFunction<double>& radial, int l, int m) : itsRadial(radial), itsL(l), itsTerms(Math::YlmCartesian(l, m))
    {
        const rvec3_t u1=rvec3_t(0.3, 0.5, 0.81)/norm(rvec3_t(0.3, 0.5, 0.81)), u2=rvec3_t(-0.6, 0.2, 0.77)/norm(rvec3_t(-0.6, 0.2, 0.77));
        itsScale=Math::RealYlm(l, m, u1)/S(u1);
        const double check=Math::RealYlm(l, m, u2)/S(u2);
        if (std::abs(check-itsScale)>1e-12*std::abs(itsScale))
            throw std::logic_error("AtomicOrbitalField: YlmCartesian("+std::to_string(l)+","+std::to_string(m)+") is not RealYlm's harmonic");
    }
    double operator()(const rvec3_t& r) const override
    {
        const double n=norm(r);
        if (n==0.0) return itsL==0 ? itsRadial(r) : 0.0;   // sqrt(4 pi) Y_00 = 1
        return kRoot4Pi*itsScale*itsRadial(r)*S(r)/std::pow(n, itsL);
    }
    rvec3_t Gradient(const rvec3_t& r) const override
    {
        const double n=norm(r);
        if (n==0.0)
        {
            if (itsL!=1) return rvec3_t(0,0,0);
            // phi'(0) by Richardson: phi(r)/r = phi'(0) + O(r) (a Slater radial's e^{-zeta r} puts a LINEAR term there, ~zeta eps), so
            // 2 phi(eps)/eps - phi(2 eps)/(2 eps) leaves O((zeta eps)^2).  eps is tiny because zeta reaches ~1e3 in an atom's core and
            // nothing cancels: phi(eps)/eps is a ratio, not a difference (measured 2026-12-11, O: 1e-6 left 1.3e-5 relative).
            const double eps=1e-8, dphi0=2.0*itsRadial(rvec3_t(0,0,eps))/eps-itsRadial(rvec3_t(0,0,2*eps))/(2*eps);
            return kRoot4Pi*itsScale*dphi0*GradS(r);
        }
        const double rl=std::pow(n, itsL), Y=itsScale*S(r)/rl;
        const rvec3_t gY=itsScale*(GradS(r)/rl-(double(itsL)*S(r)/(rl*n*n))*r);
        return kRoot4Pi*(itsRadial.Gradient(r)*Y+itsRadial(r)*gY);
    }
private:
    static inline const double kRoot4Pi=std::sqrt(Fourπ);
    double S(const rvec3_t& r) const
    {
        double s=0.0;
        for (const auto& t : itsTerms) s+=t.c*std::pow(r.x, t.p.n)*std::pow(r.y, t.p.l)*std::pow(r.z, t.p.m);
        return s;
    }
    rvec3_t GradS(const rvec3_t& r) const
    {
        rvec3_t g(0,0,0);
        auto pw=[](double x, int k){ return k<=0 ? (k==0 ? 1.0 : 0.0) : std::pow(x, k); };
        for (const auto& t : itsTerms)
        {
            g.x+=t.c*t.p.n*pw(r.x, t.p.n-1)*pw(r.y, t.p.l)*pw(r.z, t.p.m);
            g.y+=t.c*t.p.l*pw(r.x, t.p.n)*pw(r.y, t.p.l-1)*pw(r.z, t.p.m);
            g.z+=t.c*t.p.m*pw(r.x, t.p.n)*pw(r.y, t.p.l)*pw(r.z, t.p.m-1);
        }
        return g;
    }
    const DifferentiableFunction<double>& itsRadial;
    int                                   itsL;
    std::vector<Math::CartTerm>           itsTerms;
    double                                itsScale=1.0;
};
} // namespace

int AtomCalculation::LevelL(size_t level) const
{
    if (!AttemptLeftDensity()) throw std::logic_error("AtomCalculation::LevelL: no SCF has run, so there are no levels yet");
    const std::vector<LevelOrbital> L=WalkLevels();
    if (level>=L.size()) throw std::out_of_range("AtomCalculation::LevelL: level "+std::to_string(level)+" of "+std::to_string(L.size()));
    return int(Symmetry::Atom::Getl(*L[level].orbital->GetQNs().sym));
}

std::vector<int> AtomCalculation::LevelPartners(size_t level) const
{
    const int l=LevelL(level);
    const ivec_t mls=Symmetry::Atom::Getmls(*WalkLevels()[level].orbital->GetQNs().sym);
    std::vector<int> out;
    if (mls.size()==0) for (int m=-l; m<=l; m++) out.push_back(m);   // an unsplit block: every partner
    else               for (size_t i=0;i<mls.size();i++) out.push_back(int(mls[i]));
    return out;
}

Outcome<std::unique_ptr<DifferentiableFunction<double>>, AtomCalculation::OrbitalFieldRefusal> AtomCalculation::MakeOrbitalField(size_t level, int m) const
{
    using O=Outcome<std::unique_ptr<DifferentiableFunction<double>>, OrbitalFieldRefusal>;
    using Why=OrbitalFieldRefusal::Why;
    const auto type=itsSetup->opts.atom.type;
    if (type==BasisSet::Radial::Type::Gaussian_RKB || type==BasisSet::Radial::Type::Slater_RKB)
        return O::Fail({Why::Spinor, "a relativistic (RKB) atom's orbital is a two-component spinor, not a radial function times Y_lm"});
    if (!AttemptLeftDensity()) return O::Fail({Why::NoState, "no SCF has run, so there are no orbitals to draw yet"});
    const std::vector<LevelOrbital> L=WalkLevels();
    if (level>=L.size())
        return O::Fail({Why::OutOfRange, "level "+std::to_string(level)+" asked of an atom with "+std::to_string(L.size())+" levels"});
    const Orbitals::Orbital* o=L[level].orbital;
    const sym_t& sym=o->GetQNs().sym;
    const int l=int(Symmetry::Atom::Getl(*sym));
    if (std::abs(m)>l)
        return O::Fail({Why::OutOfRange, "m = "+std::to_string(m)+" asked of "+L[level].level.label+" (l = "+std::to_string(l)+"): m runs over [-l, l]"});
    if (l>3)
        return O::Fail({Why::OutOfRange, L[level].level.label+" has l = "+std::to_string(l)+": the real harmonics drawn here reach l = 3"});
    const ivec_t mls=Symmetry::Atom::Getmls(*sym);
    bool holds=mls.size()==0;   // an empty list: every partner (the Y_l irrep)
    for (size_t i=0;i<mls.size();i++) holds = holds || mls[i]==m;
    if (!holds)
        return O::Fail({Why::NoPartner, L[level].level.label+"'s block holds other m partners than m = "+std::to_string(m)});
    const auto* radial=dynamic_cast<const DifferentiableFunction<double>*>(o);   // abstract -> abstract: a real orbital differentiates
    if (!radial) throw std::logic_error("AtomCalculation::MakeOrbitalField: an atom orbital that is not a differentiable real field");
    return O::Ok(std::make_unique<AtomicOrbitalField>(*radial, l, m));
}

} // namespace qchem
