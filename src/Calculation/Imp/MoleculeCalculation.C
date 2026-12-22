// File: Calculation/Imp/MoleculeCalculation.C  Implementation of the qchem::MoleculeCalculation facade.
module;
#include <cassert>
module qchem.MoleculeCalculation;
import qchem.GDMEnergyFloorPolicy;   // policy GDMEnergyFloor: the row a stage files when its line search reached E's floor
import std.compat;
import qchem.NanMax;   // NanMax: a gate or pilot distance must not drop a NaN (D-NAN-SWALLOW-PROD)
import qchem.StateDensity;   // DensityOnBlocks: the density on the run's blocks, every kind's one builder
import qchem.Json;   // nlohmann::json, from its ONE owner (Common/Json.C)

import qchem.BasisSet.Gaussian.Point.Factory;             // BasisSet::Gaussian::Factory
import qchem.BasisSet.Gaussian.Point.BasisFiles;          // BasisFileChecksum: a stated basis file's identity (report, fingerprint)
import qchem.BasisSet.Conditioning;                  // ReportConditioning
import qchem.BasisSet.Gaussian.PG_Cart.SymmetryAdapt;   // PG::SymmetryAdapt (the SALC builder)
import qchem.ElectronConfiguration.Molecule;        // Molecule_EC (global aufbau)
import qchem.ElectronConfiguration.StatedIrrep;     // StatedIrrep_EC (a stated per-irrep fill, held)
import qchem.SCFAccelerator.Factory;                // SCFAccelerators::Type, Factory
import qchem.WaveFunction;                           // WaveFunction (MakeChargeDensity/GetOrbitals/OrbitalBlocks)
import qchem.Orbitals;                               // Orbital, Orbitals
import qchem.Reporting;                              // report:: run sink + the scf-section writer
import qchem.SCFRecipeReport;                        // ReportSCFRecipe: the `scf` header every facade files (V-FACADE-PARITY)
import qchem.SCFRecipe;                              // ReportRecipe: the recipe policy's row
import qchem.DegenerateFillReport;                   // the `choose` row for a kT = 0 fill that shared a degenerate level
import qchem.BasisSet.Orbital_1E_IBS;                // Real_OIBS -- the per-irrep blocks a carry is re-homed onto
import qchem.Blocked_CD;                            // tBlocked_CD (the carried density's shape)
import qchem.ChargeDensity.Factory;                  // IrrepCD_Factory
import qchem.Symmetry.Molecule.PointGroup;           // DetectPointGroup (a session step must keep the SALC group)
import qchem.Hamiltonian.Factory;
import qchem.MinimumCheckPolicy;   // policy MinimumCheck (doc/MinimumCheckPlan.md M3)
import qchem.Response;          // MakeReference, MakeOrbitalFrame, MakeDipoleProbe
import qchem.Response.Solver;   // LinearResponse
import qchem.Response.OrbitalHessian;   // OrbitalHessian: the λmin column's operator (M3b)
import qchem.LASolver.Davidson;         // SolveDavidson: the λmin column's lowest root (M3b)
import qchem.BasisSet.AoLMultipletSource;   // MeshAudit: the largest element named by atom, LMultiplet and l
import qchem.BeckeMeshClimb;           // ClimbBeckeMesh: the mesh pilot's climb at a fixed D (qchem.Climb's Becke client)
import qchem.LASolver.Blocked;         // Blocked_LASolver, OrthoChoice: the run's frames on its basis, from one choice
import qchem.Policy;                   // policy::Report: the pilot's decision files itself
import qchem.ERI4MemoryPolicy;         // policy::ERI4Memory: the ERI4 RAM cap at setup (S6)
import qchem.PartitionPolicy;          // PartitionForcesRefusal: Laqua's kink refuses forces
import qchem.AuditFootprint;           // QueryAvailableMemory: the Coulomb-fit check's table budget
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

namespace qchem
{

namespace PG = ::qchem::BasisSet::Gaussian::PG_Cart;
using SCFIter = qchem::SCFIterator::tSCFIterator<double>;   // the plain trace layout (TraceColumns unstated, V1.27)

namespace {
} //anon

//! THE MOLECULAR RUN'S ORTHO CHOICE (Auto: no molecular deck key states one): the run's frames (\c CalculationImp::Frames) are built on
//! it, and every wave function and the mesh audit solve on them (user ruling Q4 2026-12-14: the calculation builds the run's solver and
//! owns it).  The mesh audit used plain Cholesky until 2026-12-14, another frame than the SCF's wherever Auto drops a near-null mode.
OrthoChoice MoleculeCalculation::FramesOrtho() const
{
    return {.ortho=itsSetup->opts.ortho.value_or(kMoleculeDefaultOrtho), .tol=itsSetup->opts.SolverTruncation()};
}
policy::OrthoFloorInputs MoleculeCalculation::FramesOrthoFloor() const {return {itsSetup->opts.orthoTol, itsSetup->opts.orthoGapRule};}

//! THE SAD BOOTSTRAP'S SIBLING (\c SCFIterator::seed_sibling_t; lane G 2026-12-11): Dirac exchange (alpha 2/3) on the run's mesh, over the
//! run's OWN one-electron part.  Any Hamiltonian that \c RequiresDensityMatrix() bootstraps a matrix-free seed through it: HF, and a
//! density model whose Hartree is the exact four-centre J (the route heuristic's pick on small molecules).  Under a pseudopotential it
//! takes the PP door: the all-electron sibling it had before put the valence electrons in the full nuclear field, and started F2's
//! LDA+PP run at -32.7 Ha for a -48.2 answer (11 iterations; 8 now, the answer unmoved to 1e-10).  All-electron, the all-electron one.  Its
//! Hartree is STATED, the delta route on that mesh: a seed is a cheap guess, never an N^4 tensor, and a library factory refuses an
//! unresolved route (HartreeRoute::Auto is the policy layer's).  Its own Coulomb fit slot lives as long as the callable.
static SCFIter::seed_sibling_t SeedSibling(std::shared_ptr<const Structure> st, std::optional<Pseudopotential::PseudopotentialSet> pp,
                                           qcMesh::MeshParams mesh, std::shared_ptr<const qcMesh::MeshMaker> maker, const BasisSet::Real_BS* bs,
                                           std::shared_ptr<qchem::Hamiltonian::NuclearShare> nuclear)   // the point's one V (all-electron)
{
    namespace H=qchem::Hamiltonian;
    auto slot=std::make_shared<H::CoulombFitSlot<double>>();
    return [=](SpinGroup g)
    {
        const H::XCFunctional dirac{H::XC::SlaterXalpha, 2.0/3.0};
        const H::CoulombRoute delta{.route=H::HartreeRoute::Fit};
        return std::unique_ptr<H::rHamiltonian>(pp
            ? H::Factory(g, st, *pp,  mesh, *maker, qcMesh::NoSymmetry(), bs, *slot, H::XCRoute{}, delta, dirac)
            : H::Factory(g, st, dirac, mesh, *maker, qcMesh::NoSymmetry(), bs, *slot, H::XCRoute{}, delta, {}, nuclear));
    };
}


// Build the molecular orbital basis, optionally SALC point-group-blocked.  When symmetry is off the
// caller owns the raw basis directly; when on, the raw basis is handed to PG::SymmetryAdapt as a
// shared_ptr that the returned SymmetryAdaptedBasisSet keep-alives -- so the facade owns (and deletes)
// only the adapted basis, and the raw lifetime rides along.  PG::SymmetryAdapt throws if the basis has
// no Cartesian PGData IBS (the guard); the facade only ever builds that basis today, so it is safe.
// \a ao receives the SALC run's raw basis (shared with the adapted one), whose LMultiplets identify a saved state; null without symmetry.
// \a imposed is the setup's RESOLVED decision (Setup::imposed), never opts.imposeSymmetry: nothing reads the option after Resolve.
static BasisSet::Real_BS* BuildBasis(const RunOptions& opts, bool imposed, const std::shared_ptr<const Structure>& st,
                                     std::shared_ptr<const BasisSet::Real_BS>& ao)
{
    ao.reset();
    const bool spherical = (opts.molecule.angular == Angular::Spherical);
    // SALC now supports the Cartesian PGData basis AND the in-house MnD-spherical basis (SphData;
    // doc/OldPlans/SphericalSALCPlan.md S3a/S4).  Only libcint-spherical is unwired (S3b) -- and it presents as a
    // PGData with spherical components, which the Cartesian extractor would silently misread, so reject that
    // one combination clearly here rather than let SymmetryAdapt take the wrong path.
    if (imposed && spherical && opts.molecule.engine == Engine::LibCint)
        throw std::runtime_error("qchem::MoleculeCalculation: {.symmetry=true} with angular=Spherical requires "
                                 "engine=MnD (libcint-spherical SALC is not yet supported)");

    // A NAMED basis is its file stem's file (any .bsd in the data directory); a stated file (RunOptions::basisFile) is read as given.
    const std::string file = opts.molecule.basisFile.empty() ? BasisSet::Gaussian::BasisFileOfName(opts.molecule.basis) : opts.molecule.basisFile;
    BasisSet::Real_BS* raw = BasisSet::Gaussian::FactoryFromFile(file, st.get(),
              opts.molecule.engine==Engine::LibCint ? BasisSet::Gaussian::Engine::LibCint : BasisSet::Gaussian::Engine::MnD,
              spherical ? BasisSet::Gaussian::Angular::Spherical : BasisSet::Gaussian::Angular::Cartesian);
    if (!imposed) return raw;
    std::shared_ptr<const BasisSet::Real_BS> rawShared(raw);
    ao=rawShared;
    std::optional<Symmetry::Molecule::AbelianChoice> stated;   // a stated subgroup blocks the basis by ITS irreps (policy ImposedGroup checked it)
    if (opts.subgroup) stated=Symmetry::Molecule::AbelianChoice{opts.subgroup->group, opts.subgroup->z, opts.subgroup->x};
    return PG::SymmetryAdapt(rawShared, *st, opts.symmetryTol, stated);
}

// Build the molecular electron configuration from the setup's spin channels (MoleculeSetup::Resolve, the rule every structure shares).
// An unstated multiplicity is the minimal-spin default through Molecule_EC(Ne) (closed-shell singlet for even Ne, doublet for odd).
static ElectronConfiguration* MakeMoleculeEC(const MoleculeSetup& setup)
{
    if (!setup.statedFill.empty())   // the STATED per-irrep fill, held (policy StatedOccupations judged it)
    {
        std::map<std::string,StatedIrrep_EC::Count> c;
        for (const auto& [l,n] : setup.statedFill) c[l]={n.first,n.second};
        return new StatedIrrep_EC(std::move(c));
    }
    if (setup.opts.multiplicity <= 0) return new Molecule_EC(setup.Ne);   // auto / minimal spin (historical behaviour)
    return new Molecule_EC(setup.nUp, setup.nDown);
}

Outcome<std::unique_ptr<MoleculeCalculation>, BuildRefusal> MoleculeCalculation::Prepare(std::shared_ptr<const MoleculeSetup> setup, Observer onIteration)
{
    std::unique_ptr<MoleculeCalculation> c;
    try   // the configuration (the constructor) and the graph, into the CALLER'S run (user ruling D, 2026-11-02: drivers own the runs)
    {
        // A COLD run that states `spins` (policy SpinWiden's other half): a molecule reads it only to seed an unpolarized state restored
        // into a polarized run -- it has no spin-resolved cold seed to consume it yet (OpenWork §2).
        if (!setup->opts.spins.empty())
            policy::Refuse("SpinsUnconsumed", "`spins` stated for a cold molecule run", "a molecule reads `spins` only to seed an UNPOLARIZED "
                           "saved state restored into a polarized run (restartFrom); a cold molecule run has no spin-resolved seed to consume it "
                           "yet -- To fix this, please drop `spins`, or restart from an unpolarized state");
        MoleculeSetup::Point point=setup->MakePoint();
        c.reset(new MoleculeCalculation(BuildOnly{}, std::move(setup), std::move(point), std::move(onIteration)));
        c->BuildGraph();
    }
    catch (const policy::Refused& r) { return Outcome<std::unique_ptr<MoleculeCalculation>, BuildRefusal>::Fail(BuildRefusal{r.Name(), r.what()}); }   // its policy row is filed
    c->StandGraph(c->AskedAccelerator(), c->itsSetup->opts.recipe, std::nullopt);   // a cold graph: its build read no kT
    return Outcome<std::unique_ptr<MoleculeCalculation>, BuildRefusal>::Ok(std::move(c));
}

MoleculeCalculation::MoleculeCalculation(BuildOnly, std::shared_ptr<const MoleculeSetup> setup, MoleculeSetup::Point point,
                                         Observer onIteration, bool geometryPoint)
    : itsGeometryPoint(geometryPoint)
    , itsSetup(std::move(setup))
    // A pseudopotential run works on the VALENCE ions (Z-Zion charge) so the electron count is the valence count -- the
    // structure the basis and the EC both read.
    , itsStructure(std::move(point.structure))
    , itsMeshMaker(std::move(point.meshMaker))
    , itsMeshSymmetry(std::move(point.meshSymmetry))
{
    itsEC    = MakeMoleculeEC(*itsSetup);
    AskAccelerator(itsSetup->accelerator);   // until a schedule stage admits its own
    CalculationImp::OnIteration(std::move(onIteration));
    // The basis is NOT built here: BuildGraph builds it INSIDE an open run report's "basis" scope, so a basis with something
    // to announce does so as it is constructed (V1.14).
}

std::unique_ptr<MoleculeCalculation> MoleculeCalculation::MakePoint(const MoleculeGeometryModel& model, const MoleculeSetup::Point& at,
                                                                  const SCFParams&, Observer onIteration, std::shared_ptr<RunControl> control)
{
    std::unique_ptr<MoleculeCalculation> c(new MoleculeCalculation(BuildOnly{}, model.Setup(), at, std::move(onIteration), /*geometryPoint*/true));
    c->Control(std::move(control));   // the session's run control, before the point's SCF polls it
    c->BuildHamiltonian();
    return c;
}

void MoleculeCalculation::ConvergeFrom(std::optional<GeometryCarry> carry, const std::vector<SCFStage>& schedule)
{
    if (schedule.size()!=1)
        throw std::invalid_argument("MoleculeCalculation::ConvergeFrom: a molecule's geometry point runs ONE stage (design note D2), not "
                                    +std::to_string(schedule.size()));
    if (carry)
    {
        if (!carry->density) throw std::invalid_argument("MoleculeCalculation::ConvergeFrom: a carry with no density");
        itsHandedStart=std::move(carry->density);   // the previous point's, already moved onto this basis (tBOSurface)
        RecordCarry(carry->displacement, carry->rule);
    }
    StartFrom();
    StandGraph(AskedAccelerator(), itsSetup->opts.recipe, std::nullopt);   // built for this stage: RunStage takes it, builds nothing
    (void)ConvergeStage(schedule.front().params);   // the point's SCF; Result() is its outcome
    ReportRunSCF();                                 // the point's run total (scfTotal), as Converge files it
}

MoleculeCalculation::~MoleculeCalculation()
{
    TearDownGraph();   // FIRST: the iterator points at itsEC, which dies with this kind (the basis is the base's: V-CALC-IMP)
    delete itsEC;
}

// THE GRAPH, built inside the caller's open report run (if any: with none, every report write is a no-op): the point's static
// Hamiltonian, then the run's start on it (V-PES-ISP step 3.2: the solid's split, BuildHamiltonian + StartFrom).
void MoleculeCalculation::BuildGraph()
{
    qchem::report::Timed timed("setup: molecule graph build (basis, Hamiltonian, iterator; residue)");   // the cost census: the builds it calls nest
    BuildHamiltonian();
    StartFrom();
}

void MoleculeCalculation::BuildHamiltonian()
{
    namespace rpt = qchem::report;
    const RunOptions& opts=itsSetup->opts;

    // The `basis` section is ASSEMBLED across layers, and since V1.14 it spans the basis's whole LIFE in this
    // run: the FIRST Converge BUILDS the basis (a basis with something to announce does so as it is constructed --
    // nobody asks it to), the orchestrator stamps the scalars and asks for the conditioning
    // report (basis.perIrrep, removed, conditioning).  The HAMILTONIAN is built OUTSIDE it, in its own context "hamiltonian" (user rulings 2026-11-02:
    // the caller sets the context, the callee reports one level in; 2026-11-04: the report's nesting is the run sequence)
    // -- each mesh files there as it is built, just before the term that needs it, and each term its fit basis, so a
    // molecule and a solid file the same paths.  So the basis context is entered twice: SILENTLY for the build (a Scope renders only the
    // scalars it added, and the build adds rows), then as the rendering Section for the rest -- which renders the
    // whole basis once, complete, on close.  A later Converge reuses the basis.
    {
        rpt::Scope basis("basis");
        if (!BasisView()) AdoptBasis(std::unique_ptr<BasisSet::Real_BS>(BuildBasis(opts, itsSetup->imposed, itsStructure, itsAoBasis)));   // raw, or SALC-blocked if .symmetry
    }
    // The unified resolver turns the Model token into the concrete Hamiltonian; the DFT extras (mesh, orbital basis,
    // xalpha) are ignored for HF/1-e/Dirac.  A pseudopotential run takes the PP front door instead (the valence
    // Hamiltonian, DFT or HF: V_loc + KB projectors + Zion ion-ion in place of Ven).
    // THE PP / FUNCTIONAL MATCH (user ruling 2026-11-12): warn and run, never switch.  Decided BEFORE the Hamiltonian is built, so its
    // row sits beside the run's other policies, not inside the "hamiltonian" scope (which holds meshes and terms only).
    CheckPPFunctional(*itsStructure);
    // THE ERI4 RAM CAP (S6, user ruling 6): a model that builds the 4-centre tensors (HF, DHF) is judged ONCE here, from the block sizes,
    // against the memory available -- warn and run, or refuse on resources -- instead of a collector evicting them mid-run.
    // A hybrid's exact exchange builds the same tensors (policy Hybrid: judged as HF's, conservative when J is fitted).
    if (*opts.model==qchem::Hamiltonian::Model::HF || *opts.model==qchem::Hamiltonian::Model::DHF || opts.exactExchange)
    {
        std::vector<size_t> blocks;
        for (auto b : BasisView()->Iterate<BasisSet::Real_IBS>()) blocks.push_back(b->GetNumFunctions());
        policy::ERI4Memory(blocks, opts.molecule.basis);
    }
    else if (opts.coulomb.route==qchem::Hamiltonian::HartreeRoute::Exact)   // a density model's exact J: its Direct tensor, a row on every use
    {
        std::vector<size_t> blocks;
        for (auto b : BasisView()->Iterate<BasisSet::Real_IBS>()) blocks.push_back(b->GetNumFunctions());
        policy::ExactCoulomb(blocks, opts.molecule.basis);
    }
    // THE COULOMB FIT, built HERE from the setup's choice (policy CoulombFit, MoleculeSetup::Resolve), never by an orbital family: the
    // run's slot is filled before the first Hamiltonian asks, so every Hamiltonian of this point reads the fit the policy named.  The
    // libcint engine has no DFT face (no fit pairs with it); its density-model run is refused where the Hamiltonian asks for one.
    if (qchem::Hamiltonian::UsesCoulombFitBasis(opts.coulomb) && !opts.coulomb.auxBasis.empty() && opts.molecule.engine==Engine::MnD)
        (void)itsCoulombFit.GetOrFill([&]
        {
            namespace G=BasisSet::Gaussian;
            return std::shared_ptr<const BasisSet::rFIT_CD_ABS>(G::CoulombFitFromFile(opts.coulomb.auxBasis+".bsd", opts.coulomb.auxBasis,
                itsStructure.get(), G::Engine::MnD, opts.molecule.angular==Angular::Spherical ? G::Angular::Spherical : G::Angular::Cartesian));
        });
    ham_t* ham=nullptr;   // adopted below (AdoptHamiltonian)
    {
        rpt::Scope hamiltonian("hamiltonian");
        // A FRESH share per build: this Hamiltonian fills it on this mesh and basis, and the same-mesh references read it.
        itsXCShare=std::make_shared<qchem::Hamiltonian::MolecularXCShare>();
        itsXCShare->owner="the run Hamiltonian";
        ham = MakeHamiltonianOn(itsSetup->quadratureMesh, itsSetup->opts.coulomb, itsCoulombFit, nullptr, itsXCShare);
    }
    {
        rpt::Section basis("basis");
        rpt::Set("name",       opts.molecule.basis);
        if (!opts.molecule.basisFile.empty())
        {
            rpt::Set("file",     opts.molecule.basisFile);
            rpt::Set("checksum", BasisSet::Gaussian::BasisFileChecksum(opts.molecule.basisFile));
        }
        rpt::Set("engine",     opts.molecule.engine  == Engine::LibCint  ? "libcint"   : "mnd");
        rpt::Set("angular",    opts.molecule.angular == Angular::Spherical ? "spherical" : "cartesian");
        rpt::Set("nFunctions", (long)BasisView()->GetNumFunctions());
        qchem::BasisSet::ReportConditioning(*BasisView(), policy::UniformOrthoFloor(FramesOrthoFloor()));
    }   // THE BASIS SECTION CLOSES HERE (D-REPORT-TREE-REVIEW B2): the seed the iterator builds next is the RUN's, not the basis's -- it
        // filed under basis ▸ seedDensity / seedHamiltonian, while the solid files it at the run's level, as here now.
    // THE GRAPH CALLS own the pair and keep the order (V-CALC-IMP step C): the previous iterator dies before the Hamiltonian and the
    // accelerator it pointed at.
    AdoptHamiltonian(std::unique_ptr<ham_t>(ham));
}

void MoleculeCalculation::StartFrom()
{
    // The setup's accelerator block resolved over the molecular defaults: the TYPED door, as the solid's (V-FACADE-PARITY P0b-1).  Built
    // on the Hamiltonian, as the solid's is (step 3.2: its report row now follows the "hamiltonian" scope, never precedes the basis).
    std::unique_ptr<accel_t> accel=MakeGraphAccelerator(itsSetup->accParams);   // the asked type, the start's GDM rung, its report row
    const auto seed = itsSetup->opts.seed;
    {
        // The seed's role, filed one level in; a carry is a RESTORE when PrepareRestart judged one (a session's moved carry files its
        // move there too: RestartedFrom is the carry's own summary).
        const bool handed=itsHandedStart!=nullptr;
        const bool fromSeed=!itsCarry && !handed;
        const auto role=StartIterator(fromSeed ? qchem::SCFIterator::SeedRole::Guess : CarriedRole(), !fromSeed && RestartedFrom().has_value());
        AdoptIterator(std::move(accel), [&](ham_t* h, accel_t* a) -> std::unique_ptr<scf_t>
        {
            auto wf=[&]{ return std::unique_ptr<qchem::WaveFunction::tSCFWaveFunction<double>>(qchem::WaveFunction::Factory(h, BasisView(), itsEC, a, itsSetup->densityMaker, Frames())); };
            if (fromSeed)
                return std::unique_ptr<scf_t>(new SCFIter(BasisView(), itsEC, h, a, wf(), itsSetup->densityMaker,
                                     seed, itsStructure.get(), itsSetup->quadratureMesh, itsMeshMaker, itsSetup->seedKey,
                                     SeedSibling(itsStructure, itsSetup->pp, itsSetup->quadratureMesh, itsMeshMaker, BasisView(), itsNuclear)));   // an HF SAD seed's sibling: the run's mesh and model
            // A HANDED density, itself: a MoleculeSession step's (the previous point's, moved onto THIS basis, V-PES-ISP step 5b), or a
            // later stage's or a pilot round's (the density the last stage reached, on this same basis) -- a WorkingDensity of the new
            // Hamiltonian.  No saved start is kept: only a first stage rebuilds from its start.
            if (handed)
            {
                itsStartedHanded=true;
                KeepGraphStart();
                return std::unique_ptr<scf_t>(new SCFIter(BasisView(), itsEC, h, a, wf(), itsHandedStart.release(), itsStructure.get(), role));
            }
            // A RESTORED state: the D, block for block, onto THIS point's basis -- an EXACT RESUME of a state saved by this very run, or a
            // warm restore, consumed here once.
            std::unique_ptr<scf_t> it(new SCFIter(BasisView(), itsEC, h, a, wf(),
                                     MakeDensityFrom(*itsCarry).release(), itsStructure.get(), role));
            itsStartedHanded=false;
            itsGraphStart=std::move(itsCarry);   // kept until the graph iterates (EnterStage's rebuild from the same start)
            KeepGraphStart();
            return it;
        });
        if (fromSeed)
        {
            // The fit's error BEFORE the SCF (warn and run): on D0, the seed's first matrix density (the iteration-0 Fock's fill).
            const auto D0=Iterator()->GetWaveFunction()->MakeChargeDensity();
            CheckCoulombFit(D0.get(), "seed");
        }
    }
    if (itsSetup->opts.lambdaMinColumn) InstallLambdaMinColumn();   // the expert per-iteration λmin column (M3b), before the header prints
    ReportBasisFunctions(Iterator()->MakeBasisLabels());   // basis.functions, once, where the basis is built (D-USAGE-LABELS)
}

const Setup& MoleculeCalculation::GetSetup() const {return *itsSetup;}

bool MoleculeCalculation::RunColdStage(const SCFParams& cold, std::vector<std::string> deviations, const std::string& why)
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
    itsHandedStart=Iterator()->GetWaveFunction()->MakeChargeDensity();   // the stopped stage's density, on the same basis
    StartNotExact();
    AskAccelerator(SCFAccelerators::Type::Null);
    BuildGraph();
    WireIteratorToCaller();
    const bool ok=IterateGraph(cold, StageMixer(cold));
    AskAccelerator(asked);
    return ok;
}

void MoleculeCalculation::EnterStage(const SCFStage& stage, size_t index)
{
    AdmitStageRecipe(stage, itsSetup->opts, "molecule");
    // THE STAGE'S ACCELERATOR (OOD "Per-stage accelerator on a molecule or an atom", 2026-12-04): Auto is the setup's; a stated one passes
    // the setup's own admission (Null, pin 32), so no stage runs a type nobody vetted.
    const SCFAccelerators::Type t = stage.accelerator==SCFAccelerators::Type::Auto ? itsSetup->accelerator
                                  : itsSetup->AdmitAccelerator(stage.accelerator, "qchem::MoleculeCalculation, schedule stage "+std::to_string(index));
    // THE STAGE'S MIXER (policy StageMixer, qchem.SCFRecipe): refused here, per stage, if it cannot run beside t (policies
    // DensityMixerGSpace, DensityMixer).  RunStage resolves the same params against the same t for its report and its iterate.
    (void)ResolveStageMixer(stage.params, /*gSpace*/false, t, AutoMixingRecipe(), "a molecule, schedule stage "+std::to_string(index));
    AskAccelerator(t);
    if (index==0 && !Iterator()) return;   // nothing built yet: RunStage builds on t
    // THE STANDING-GRAPH RULE (CalculationImp::StandOrRebuild, every kind): the graph Prepare stood up runs stage 0 only when it was built
    // for it -- its accelerator, the recipe (the setup's: AdmitStageRecipe refused another) and the kT its start was armed at (a cold graph
    // read none); otherwise it is rebuilt from its start (RebuildFromGraphStart).  Gate CalculationFacade.APreparedGraphAtKT0DoesNotStandFor
    // ASmearedStage.
    if (index==0 && StandOrRebuild(SCFStage{.params=stage.params, .accelerator=t, .recipe=itsSetup->opts.recipe})) return;
    itsHandedStart=ReleaseStageDensity();   // the density the last stage reached, itself (the basis stays: no move)
    StartNotExact();
}

// A STAGE 0 THE STANDING GRAPH WAS NOT BUILT FOR (CalculationImp::StandOrRebuild): nothing has iterated, so it starts over from the SAME
// start (the seed, or the restored state, still unconsumed) on the stage's accelerator (already asked), the start's rule re-armed at the
// stage's own kT; RunStage builds the graph.
void MoleculeCalculation::RebuildFromGraphStart(const SCFStage& stage)
{
    if (itsStartedHanded)
        throw std::logic_error("MoleculeCalculation: a graph started from a handed density (a moved point's, or a stage's) is never a first "
                               "stage's: there is no saved start to rebuild it from");
    itsCarry=std::move(itsGraphStart);
    ReturnToGraphStart(stage.params.SmearingkT, AskedAccelerator());
    DropStandingGraph();
}

// THE STAGE'S MIXER (policy StageMixer, qchem.SCFRecipe): a molecule mixes its density matrix (no G space), beside the accelerator
// EnterStage admitted for this stage (AskedAccelerator: never Auto on a molecule, whose Auto is DIIS).
SCFParams MoleculeCalculation::StageMixer(const SCFParams& p) const
{
    return ResolveStageMixer(p, /*gSpace*/false, AskedAccelerator(), AutoMixingRecipe(), "a molecule");
}

bool MoleculeCalculation::RunStage(const SCFParams& asked)
{
    // The SCF writes into the CALLER'S report run: a facade never opens one (user ruling D, 2026-11-02 -- drivers own the
    // runs, the caller sets the context one level up).  With no run open every write is a no-op.
    namespace rpt = qchem::report;
    // THE DEGENERATE-LEVEL RULE (D-DEGEN-FILL, user 2026-11-08): a stated rule passes; Auto is THIS facade's policy, by model.
    //   * DFT (LDA, Xalpha, any PP run): Shared, the kT -> 0 Fermi limit (D invariant to the rotation inside the level);
    //   * HF and the one-electron models: OrbitalByOrbital (user ruling 2026-11-08, "if B gives the lower symmetry, lower energy, then
    //     B"): HF charges a fractional open shell its same-spin self-interaction, so the integer symmetry-broken state lies lower
    //     (Boron UHF/dzvp: -24.525932 integer vs -24.40769 shared).  Which of the equivalent orbitals fills is arbitrary among them.
    using qchem::Hamiltonian::Model;
    const Model model=*itsSetup->opts.model;
    const bool isDFT = qchem::Hamiltonian::IsDFT(model);   // HF under a pseudopotential is HF here: integer fill
    const SCFParams params=ResolveDegenerateLevelFill(asked,
        isDFT ? SCFParams::DegenerateLevelFill::Shared : SCFParams::DegenerateLevelFill::OrbitalByOrbital,
        isDFT ? "a DFT model: a partly filled degenerate level takes the kT -> 0 Fermi limit, so its density does not depend on the "
                "eigensolver's rotation inside the level"
              : "HF: integer fill, the lower-energy symmetry-broken state; which degenerate orbital fills is arbitrary among equivalent ones "
                "(a fractionally shared HF open shell pays its same-spin self-interaction: Boron UHF/dzvp 118 mHa higher).  State "
                "degenerateLevelFill: Shared for the symmetric state", true,
        // A GDM run (user 2026-11-08: guide the user; GDM works only on integer occupations): a molecule mixes in D space.
        DegenerateFillContext{.directMin = AskedAccelerator()==SCFAccelerators::Type::GDM,
                              .fallback  = DescribeDeclinedFallback(StageMixer(asked))});
    const SCFParams mixed=StageMixer(params);   // the mixer this stage runs: reported below and iterated (IterateGraph)
    {   // the "what recipe am I running" header; eps is consumed by the XC mesh wherever there is one (pin 31)
        rpt::Section scf("scf");
        // ONE HEADER, EVERY FACADE (D-REPORT-TREE-REVIEW B5): model, pol, nElectrons, as the atom and the solid file them.
        ReportSCFRecipe(params, NameOf(AskedAccelerator()),
                        rpt::json{{"model", qchem::Hamiltonian::Name(*itsSetup->opts.model)}, {"pol", itsSetup->Polarized() ? "P" : "U"},
                                  {"nElectrons", itsSetup->Ne}});
        policy::ReportFDStopMeasure(params.MinFD);   // what the [F,D] stop gate reads, and where MinFD came from (OpenWork row 386)
        // THE RECIPE POLICY'S REPORT (qchem.SCFRecipe): a molecule's Auto / Insulator is its own column -- the stated accelerator (DIIS by
        // default) beside linear D-mixing (no G space), as before B5.
        const SCFStageKind kind = !RestartedFrom() ? SCFStageKind::Cold : RestartedFrom()->exact ? SCFStageKind::Restored : SCFStageKind::Carried;
        ReportRecipe(Tag(), itsSetup->opts.recipe, kind, AskedAccelerator(), AskedAccelerator(), mixed,
                     {}, "accelerator (Auto = DIIS)", "the molecular column: the accelerator + linear D-mixing");
        ReportAccuracy(itsSetup->opts.accuracy, !HasQuadratureMesh()           ? std::string(kNoAccuracyConsumerYet)
                                              : itsSetup->meshResolved ? std::string("the Becke XC mesh (sized by an earlier pilot)")
                                              : !(itsSetup->opts.accuracy.eps>0.0) ? std::string("the Becke XC mesh (stated, accuracy 0: taken as is, no pilot)")
                                              : itsSetup->meshStated   ? std::string("the Becke XC mesh (stated: audited, never raised)")
                                              :                          std::string("the Becke XC mesh (climbed at the converged density)"));
    }
    if (!TakeStandingGraph()) BuildGraph();   // the graph Prepare stood up (in its caller's run) for this stage: reuse it, once
    RecordSmearing(params.SmearingFunction());
    WireIteratorToCaller();
    (void)IterateGraph(params, mixed);   // the base's stage iterate; the outcome is the iterator's Converged(), minted below
    itsGraphStart.reset();   // the graph has iterated: no stage rebuilds from its start
    RebuildSampling();
    // THIS SCF's OWN RESULT, where it ended (user ruling 2026-12-17, option (c)): a pilot round files its own in its `rounds` row, and the
    // run's total is the base's `scfTotal` (ReportRunSCF).
    ReportResult(Tag(), Iterator()->Converged(), GraphIterations(), StageDensity()->GetTotalCharge(), Iterator()->GetEnergy(), LastRow(),
                 itsSetup->opts.accuracy.Target(Consumes(), itsStructure->GetNumAtoms()));
    ReportBasisUsage();   // scf.basisUsage: usage + its history (CleanCode D-EMITAT-LOOP)
    // The pilot builds a fresh iterator per raised mesh, so its re-convergences are counted here (OpenWork row, the atom's twin 00dcde5b0).
    const size_t pilotBefore=itsPilotCost.reconvergeIterations;
    // Accuracy 0 runs no pilot (policy MolecularMeshAtAccuracy0, MoleculeSetup): the mesh is stated and there is no eps to audit against.
    const bool aPilotSizesThisMesh = HasQuadratureMesh() && !itsSetup->meshResolved && itsSetup->opts.accuracy.eps>0.0;
    if (!itsPiloted && aPilotSizesThisMesh && Iterator()->Converged()) PilotMesh(params);
    const size_t pilotIterations=itsPilotCost.reconvergeIterations-pilotBefore;
    CountPilotIterations(pilotIterations);
    if (!itsFitConfirmed && Iterator()->Converged()) { itsFitConfirmed=true; CheckCoulombFit(StageDensity(), "converged"); }   // the seed's estimate, confirmed
    // (No end-of-run cache snapshot since S6: each owner-held table reported its own bytes under `cache` where it was filled.)
    return true;
}



// POLICY MinimumCheck (doc/MinimumCheckPlan.md M3): is the converged state a minimum?  The orbital Hessian of each stage's converged state, over
// the rotations of each block onto itself (the internal check), its lowest eigenvalue by Davidson.  ON by default for a molecule (user
// ruling 2026-12-20); a non-converged stage has no stationary point to judge, and a term with no response kernel cannot be checked (the
// row says which).  It WARNS only: stepping off a saddle is M4.
std::optional<policy::MinimumCheckReading> MoleculeCalculation::CheckMinimum(const SCFParams&)
{
    if (!Options().minimumCheck.value_or(true)) return std::nullopt;
    const auto* wf=Iterator() ? Iterator()->GetWaveFunction() : nullptr;
    if (!wf || !Iterator()->Converged()) return std::nullopt;   // no stationary point: the cap's own failure already speaks
    // A term with no response kernel cannot be checked: ASK first (user ruling 2026-12-20, "Yes, add MissingδF_δD()"), and the row
    // names each such term in its own words.
    if (const Hamiltonian::TermGaps gaps=Ham()->MissingδF_δD(); !gaps.empty())
    {
        std::string why="no response kernel: these density-dependent terms cannot be linearised yet ("+ToString(Hamiltonian::Roles(gaps))+"):";
        for (const auto& g : gaps) why+="\n    "+g.why;
        policy::ReportMinimumNotChecked(why);
        return std::nullopt;
    }
    qchem::report::Timed timed("scf: minimum check (orbital Hessian, Davidson; its kernel builds nest)");   // the cost census
    const std::unique_ptr<Hamiltonian::ResponseKernel<double>> kernel=Ham()->MakeResponseKernel(BasisView(), StageDensity());
    const Response::Reference ref=Response::MakeReference(*wf, OccupationConfig{}, {.acrossK=true, .acrossSpin=false},
                                                          std::numeric_limits<double>::quiet_NaN());
    const Response::OrbitalFrame<double> frame=Response::MakeOrbitalFrame(ref, *wf, BasisView()->GetOverlap());
    const bool polarized  = StateSpin()==SpinGroup::Polarized;
    const bool blocked    = ref.NumBlocks() > (polarized ? 2u : 1u);
    std::string scope="the INTERNAL check (each block's rotations onto itself, real)";
    if (!polarized) scope+="; an UnPolarized run's spin-polarizing (RHF -> UHF) rotations are the external check (its own row)";
    scope+="; real -> complex rotations are not checked (doc/MinimumCheckPlan.md M5 (b))";
    if (blocked)    scope+="; rotations that mix irreps (they would break the imposed symmetry) are not checked (M5 (c))";
    auto r=policy::CheckMinimum(ref, frame, *kernel);
    policy::ReportMinimumCheck(r, scope);
    // THE EXTERNAL CHECK RHF -> UHF (M5 (a); user ruling 2026-12-20: "giving user info on External saddles is critically important"):
    // only on a MINIMUM (at an internal saddle the answer is not the model's ground state, so a widening question is premature; M4 steps
    // first and the re-converged stage is checked again), and only on an UnPolarized run (a Polarized run's internal check holds these).
    if (!polarized && r.verdict==policy::MinimumCheckReading::Verdict::Minimum)
    {
        const std::string widened="Polarized (UHF / UKS)";
        // An XC term's spin-polarising response (f_up,up - f_up,down at zeta = 0) is not built: its kernel refuses a spin-resolved δ.
        const bool everyTermAnswersASpinResolvedDelta = !qchem::Hamiltonian::IsDFT(*itsSetup->opts.model);
        if (!everyTermAnswersASpinResolvedDelta)
            policy::ReportExternalNotChecked(widened, "an UnPolarized XC term's spin-polarising response (f_up,up - f_up,down at zeta = 0) is not "
                                             "built yet (doc/MinimumCheckPlan.md M5 (a)); run the same deck Polarized to have its internal check see "
                                             "these rotations");
        else
        {
            std::string extScope="the spin-polarising rotations (kappa_up = -kappa_down) of each block onto itself, real";
            if (blocked) extScope+="; rotations that also mix irreps are not checked (M5 (c))";
            policy::ReportExternalCheck(policy::CheckExternalSpin(ref, frame, *kernel), widened, extScope);
        }
    }
    return r;
}

// M3b: THE PER-ITERATION λmin COLUMN (doc/MinimumCheckPlan.md; user ruling 2026-12-20 (2)).  Each row: the orbital Hessian of THE ITERATE --
// its orbitals and their gaps, its D_out, the kernel rebuilt there (the linearisation point moves) -- and Davidson's lowest root to a LOOSE
// residual, warm-started from the previous row's Ritz vector.  Off convergence the orbitals are F[D_in]'s, not F[D_out]'s, so the operator is
// the Hessian of the iterate's orbital manifold at the iterate's gaps: exact at the fixed point, where it is the M3 check's.  It prints, and
// nothing reads it.  Like M3 it is the INTERNAL check only (each block's real rotations onto itself).
namespace
{
// The probe's Davidson.  kTol: a column a human reads at 3 digits, far looser than M3's verdict residual (1e-4).  kMaxApplications: a quiet
// run costs 1-2 per row from the warm start; a row that needs more shows its last Ritz value with '~'.  kRandomShare: the start carries a
// fixed-seed random part so it reaches every symmetry sector (the M5 lesson: a start in one sector keeps Davidson there), small, so the
// warm start still dominates.
constexpr double kLambdaColumnTol    =1e-3;
constexpr size_t kLambdaColumnMaxApps=20;
constexpr double kLambdaColumnRandom =0.1;

qchem::SCFIterator::TraceColumns::LambdaMinCell LowestRitz(const LinearOperator<double>& H, const rvec_t& gaps, vec_t<double>& warm)
{
    qchem::SCFIterator::TraceColumns::LambdaMinCell cell;
    const size_t n=H.Dimension();
    if (n==0) return cell;   // no rotation: no lowest eigenvalue to print
    vec_t<double> v(n);
    if (warm.size()==n) v=warm;                 // the previous row's Ritz vector (the same rotations: the occupations did not move)
    else
    {
        v=0.0;
        size_t k=0;
        for (size_t i=1; i<n; ++i) if (gaps[i]<gaps[k]) k=i;
        v[k]=1.0;                               // a cold start: the smallest gap
    }
    {
        std::mt19937_64 g(20261222);   // fixed: the same start on every run (a local engine: no shared state)
        std::uniform_real_distribution<double> u(-1.0, 1.0);
        vec_t<double> r(n);
        double nr=0.0;
        for (size_t i=0; i<n; ++i) { r[i]=u(g); nr+=r[i]*r[i]; }
        v+=(kLambdaColumnRandom/std::sqrt(nr))*r;
    }
    double last=std::numeric_limits<double>::quiet_NaN();
    DavidsonParams dp;
    dp.nRoots=1; dp.tol=kLambdaColumnTol; dp.maxIter=kLambdaColumnMaxApps; dp.stop=DavidsonParams::Stop::Converged;
    dp.observer=[&last](const DavidsonStep& s){ last=s.lowest; };
    auto out=SolveDavidson<double>(H, &gaps, {v}, dp);
    if (out)
    {
        cell.value=out->values[0]; cell.converged=true;
        warm=out->vectors[0];
    }
    else
    {
        cell.value=last;             // an upper bound on λ_min (Courant-Fischer), flagged '~'
        warm=vec_t<double>();        // no Ritz vector came back: the next row starts cold
    }
    return cell;
}
} // namespace

void MoleculeCalculation::InstallLambdaMinColumn()
{
    if (const Hamiltonian::TermGaps gaps=Ham()->MissingδF_δD(); !gaps.empty())
    {   // a stated expert column this Hamiltonian cannot answer: WARN AND RUN without it (the SCF itself is unaffected)
        std::string why="lambdaMinColumn: no response kernel for these density-dependent terms ("+ToString(Hamiltonian::Roles(gaps))+"):";
        for (const auto& g : gaps) why+="\n    "+g.why;
        policy::Report("LambdaMinColumn", "no λmin column", policy::Verdict::Warn, why);
        return;
    }
    auto warm=std::make_shared<vec_t<double>>();   // the previous row's Ritz vector: this run's, owned by the probe (no shared state)
    Iterator()->SetLambdaMinTrace([this, warm]()
    {
        qchem::report::Timed timed("scf: λmin column (the iterate's orbital Hessian, warm Davidson; its kernel builds nest)");   // the cost census
        const auto* wf=Iterator()->GetWaveFunction();
        const std::unique_ptr<ChargeDensity::ρ> D=wf->MakeChargeDensity();   // the iterate's D_out
        const std::unique_ptr<Hamiltonian::ResponseKernel<double>> kernel=Ham()->MakeResponseKernel(BasisView(), D.get());
        const Response::Reference ref=Response::MakeReference(*wf, OccupationConfig{}, {.acrossK=true, .acrossSpin=false},
                                                              std::numeric_limits<double>::quiet_NaN());
        const Response::OrbitalFrame<double> frame=Response::MakeOrbitalFrame(ref, *wf, BasisView()->GetOverlap());
        const Response::OrbitalHessian<double> H(ref, frame, *kernel);
        return LowestRitz(H, H.GetDiagonal(), *warm);
    });
}

// M4: STEP OFF AN INTERNAL SADDLE (doc/MinimumCheckPlan.md; user ruling 2026-12-20).  The converged orbitals rotated along the soft direction
// y (the lowest Ritz vector of the orbital Hessian, in its scaled variable): E(t) = E0 + lambda_min t^2 + O(t^3) falls, and an energy line
// search picks t -- doubling from kFirstTrial while E keeps falling (a HOMO <-> LUMO swap sits near t = pi/sqrt(2 w)), then the vertex of
// the parabola through the best trial and its neighbours, kept only if it is lower still.  The rotated density (exact rotation, idempotent,
// the same occupations) is handed to the next ConvergeStage as a WorkingDensity start: no iterator face (SCFIterator is untouched).
bool MoleculeCalculation::StepOffSaddle(const policy::MinimumCheckReading& r, const SCFParams&, size_t kick)
{
    const auto* wf=Iterator() ? Iterator()->GetWaveFunction() : nullptr;
    if (!wf || r.lowest.size()==0) return false;
    qchem::report::Timed timed("scf: step off a saddle (line search along the soft rotation)");   // the cost census
    const Response::Reference ref=Response::MakeReference(*wf, OccupationConfig{}, {.acrossK=true, .acrossSpin=false},
                                                          std::numeric_limits<double>::quiet_NaN());
    auto energyAt=[&](double t)
    {
        auto cd=Response::MakeRotatedDensity(ref, *wf, BasisView()->GetOverlap(), itsSetup->densityMaker, r.lowest, t);
        Ham()->RefreshForDensity(BasisView(), cd.get());
        return std::make_pair(Ham()->GetTotalEnergy(cd.get()).GetTotalEnergy(), std::move(cd));
    };
    constexpr double kFirstTrial=0.1;    // a tenth of a scaled radian: E falls by ~|lambda_min| 1e-2 there, far above its noise
    constexpr size_t kMaxDoublings=8;    // t up to 25.6: past any swap (the trials stop at the first rise)
    policy::SaddleStep step; step.kick=kick;
    step.e0=energyAt(0.0).first;
    step.trials.push_back({0.0, step.e0});
    double tBest=0.0, eBest=step.e0, tPrev=0.0, ePrev=step.e0;
    double t=kFirstTrial;
    for (size_t k=0; k<=kMaxDoublings; ++k, t*=2.0)
    {
        const double e=energyAt(t).first;
        step.trials.push_back({t, e});
        if (!(e<eBest)) {   // the first rise (or a NaN): the minimum is bracketed by tPrev's neighbours
            if (tBest>0.0)
            {   // the parabola through (tPrev, ePrev), (tBest, eBest), (t, e) -- its vertex, if it lies inside and is lower
                const double a=tPrev, b=tBest, c=t, fa=ePrev, fb=eBest, fc=e;
                const double num=(b-a)*(b-a)*(fb-fc)-(b-c)*(b-c)*(fb-fa), den=(b-a)*(fb-fc)-(b-c)*(fb-fa);
                if (den!=0.0)
                {
                    const double tv=b-0.5*num/den;
                    if (tv>a && tv<c) { const double ev=energyAt(tv).first; step.trials.push_back({tv, ev}); if (ev<eBest) { tBest=tv; eBest=ev; } }
                }
            }
            break;
        }
        tPrev=tBest; ePrev=eBest; tBest=t; eBest=e;
    }
    step.t=tBest; step.e=eBest;
    policy::ReportSaddleStep(r, step);
    if (!(eBest<step.e0)) return false;
    itsHandedStart=energyAt(tBest).second;   // the rotated density, on this basis
    StartNotExact();
    return true;
}

// The linear response of the converged state: Reference (R0, orbital basis) + frame (AO <-> MO) + the
// Hamiltonian's kernel + the dipole probe, solved together by GMRES (qcResponse).  The facade is the one place
// that owns all four ingredients, which is why the entry point is here.
Outcome<rmat_t,Response::ResponseFailure> MoleculeCalculation::StaticPolarizability(const qcMesh::MeshParams& dipoleMesh,
                                                                            const KrylovParams& krylov) const
{
    const auto* wf=Iterator() ? Iterator()->GetWaveFunction() : nullptr;
    if (!wf) throw std::logic_error("MoleculeCalculation::StaticPolarizability: no converged wave function");
    // Integer occupations (the molecular aufbau fills across irreps, per spin channel).  The eigenvalue noise is
    // not measured by this facade yet: NaN says so, and E1 then gates on the gap's sign only.
    const Response::Reference ref=Response::MakeReference(*wf, OccupationConfig{}, {.acrossK=true, .acrossSpin=false},
                                                          std::numeric_limits<double>::quiet_NaN());
    const Response::OrbitalFrame<double> frame=Response::MakeOrbitalFrame(ref, *wf, BasisView()->GetOverlap());
    const auto kernel=Ham()->MakeResponseKernel(BasisView(), StageDensity());
    const qcMesh::Mesh probeMesh=[&]{ qchem::report::Scope here("dipoleProbe");   // the mesh builder reports one level in
                                      return itsMeshMaker->Make(dipoleMesh); }();
    const Response::OperatorProbe probe=Response::MakeDipoleProbe(ref, frame, *wf, probeMesh);
    auto r=Response::LinearResponse(ref, frame, *kernel, probe, std::make_shared<Symmetry::Invariant>(), krylov);
    using O=Outcome<rmat_t,Response::ResponseFailure>;
    if (!r)
    {
        std::cout << "[response] FAILED: " << r.Error().detail << std::endl;
        return O::Fail(r.Error());
    }
    r->Write(std::cout);
    // H = H0 + F.r for an electron (charge -1), so mu = -<r> and alpha = d mu / dF = -chi.
    rmat_t alpha(3,3);
    for (size_t i=0;i<3;i++) for (size_t j=0;j<3;j++) alpha(i,j)=-r->chi(i,j).real();
    return O::Ok(std::move(alpha));
}

void MoleculeCalculation::RebuildSampling()
{
    const auto* wf = Iterator()->GetWaveFunction();
    KeepStageDensity(*wf, "MoleculeCalculation");   // rho(r) and m(r) together (the base owns them); the zero m(r) under imposed SU(2)

    itsOccupied.clear();
    for (const auto& [e, o] : WalkOccupied())   // ascending energy; an Orbital IS a DifferentiableFunction<double> (abstract -> abstract)
        itsOccupied.push_back({e, &RequireFace<df_t>(o, "MoleculeCalculation occupied orbitals", "an orbital")});

    itsLevels.clear();
    for (const auto& lo : WalkLevels())   // the neutral walk: this list's index i is MakeLevels' index i
    {
        const auto* phi = dynamic_cast<const df_t*>(lo.orbital);   // abstract -> abstract, as above
        if (!phi) throw std::logic_error("qchem::MoleculeCalculation: an orbital is not a scalar field");
        Level L; static_cast<Calculation::Level&>(L)=lo.level; L.phi=phi;
        itsLevels.push_back(std::move(L));
    }
}


void MoleculeCalculation::RecordCarry(double displacement, CarryRule rule)
{
    std::ostringstream moved;
    moved<<"structure.positions: the atoms moved by up to "<<std::setprecision(6)<<displacement<<" bohr from the previous point";
    RecordRestart(RestartSummary{.path="(previous geometry point)", .exact=false, .warm={moved.str()},
                                 .maxDisplacement=displacement, .moved=true, .electrons=itsHandedStart->GetTotalCharge()});
    report::FormatGuard keep(std::cout);
    std::cout<<"[molecule session] the previous point's density is carried "<<CarryRuleName(rule)<<" (atoms moved up to "
             <<std::setprecision(6)<<displacement<<" bohr): "<<std::setprecision(12)<<RestartedFrom()->electrons
             <<" electrons on this basis"<<std::endl;
}

std::unique_ptr<qchem::ChargeDensity::rDM_CD> MoleculeCalculation::MakeDensityFrom(const SavedState& st) const
{
    // Both points come from ONE setup (same recipe, same blocks), or the restore judged the state: a refusal here is a broken invariant.
    auto D=CheckedBlockedDensity(st, StateBlocks(false));
    if (!D) throw std::logic_error("qchem::MoleculeCalculation: a carried density does not fit this point: "+D.Error().details);
    return DensityOn(*D);
}

std::unique_ptr<qchem::ChargeDensity::rDM_CD> MoleculeCalculation::DensityOn(const BlockedMatrix& D) const
{
    return DensityOnBlocks<double>(D, StateBlocks(false), BasisView()->GetImposition() ? BasisView()->GetImposition()->DensityGroup() : nullptr,
                                   itsSetup->densityMaker, "qchem::MoleculeCalculation: the carried density");
}

GridAuditResult MoleculeCalculation::MeshAudit(const qcMesh::MeshParams& reference) const
{
    return AuditAgainst(reference, *itsMeshSymmetry,
                        "Becke mesh ("+std::to_string(reference.nRadial)+", "+std::to_string(reference.angularDegree)+")", "[mesh audit]", "meshAudit");
}

namespace {
//! The run's mesh source with the FOLD CHOICE flipped: the same ops, the other answer to "average over orbits?" (the fold audit's reference).
class FlippedFold : public qcMesh::SymmetrySource
{
public:
    explicit FlippedFold(const qcMesh::SymmetrySource& s) : itsSource(s) {}
    std::vector<Symmetry::SymOp> MeshOps() const override {return itsSource.MeshOps();}
    bool AveragesDensityOverOrbits() const override {return !itsSource.AveragesDensityOverOrbits();}
private:
    const qcMesh::SymmetrySource& itsSource;
};
} //anon

GridAuditResult MoleculeCalculation::FoldAudit() const
{
    if (!itsSetup->imposed)
        throw std::invalid_argument("qchem::MoleculeCalculation::FoldAudit: a FREE run's density is not invariant under the mesh's ops, so a folded "
                                    "mesh would compute a different (wrong) answer, not the same one cheaper -- the fold audit needs an imposed run");
    if (itsMeshSymmetry->MeshOps().size()<2)
        throw std::invalid_argument("qchem::MoleculeCalculation::FoldAudit: this run's mesh has no point group to fold under (C1, or the lab frame kept)");
    const bool folded=itsMeshSymmetry->AveragesDensityOverOrbits();
    return AuditAgainst(itsSetup->quadratureMesh, FlippedFold(*itsMeshSymmetry),
                        std::string("the same mesh ")+(folded ? "unfolded" : "folded"), "[fold audit]", "foldAudit");
}

GridAuditResult MoleculeCalculation::AuditAgainst(const qcMesh::MeshParams& reference, const qcMesh::SymmetrySource& symmetry,
                                                  const std::string& referenceName, const char* title, const char* by) const
{
    namespace rpt = qchem::report;
    const auto* wf = Iterator() ? Iterator()->GetWaveFunction() : nullptr;
    if (!wf || !StageDensity()) throw std::logic_error(std::string("qchem::MoleculeCalculation: ")+title+" before a converged density (the audit runs at a fixed D)");
    const RunOptions& opts=itsSetup->opts;
    const qchem::ChargeDensity::rDM_CD* d=StageDensity();
    // this run's own D, block for block (the shared snapshot path: Σ f c c† per block, checked on its own blocks)
    auto checked=CheckedBlockedDensity(MakeGeometryCarry(), StateBlocks(false));
    if (!checked) throw std::logic_error("qchem::MoleculeCalculation: the run's own D does not fit its own blocks: "+checked.Error().details);
    const tBlockedMatrix<double> D=checked->AllReal();
    GridAuditResult R;
    std::vector<std::vector<Symmetry::Molecule::AoLMultiplet>> lMultipletsOf;   // per basis block: its AO LMultiplets, empty for a SALC block
    R.reference = referenceName;
    {
        // A REFERENCE RUN: the reference Hamiltonian files its meshes and fit bases as it builds and first evaluates; a nested run keeps
        // them out of this run's `hamiltonian` section, and inside it they file under its own `hamiltonian` (D-REPORT-TREE-REVIEW B1).
        // RAII: an exception mid-audit must not leave the report nested.
        rpt::SubRun run(std::string(title)+" reference ("+R.reference+")", by,
                        {{"reference", R.reference}});
        rpt::Scope hamiltonian("hamiltonian");
        std::unique_ptr<qchem::Hamiltonian::rHamiltonian> hamRef(MakeHamiltonianOn(reference, symmetry));
        // ΔH = H_run[D] − H_ref[D], term by term, paired by role (CleanCode D-TERMS-OMIT-HF step 3c): every term, the whole-system HF
        // ones included (between two meshes they read 0).  A term with no partner is a broken invariant of the reference's build.
        auto dh=Ham()->RefreshFor(BasisView(), d).MakeTermValues()-hamRef->RefreshFor(BasisView(), d).MakeTermValues();
        if (!dh) throw std::logic_error("MeshAudit: the reference Hamiltonian does not pair with the run's: "+dh.Error().details);
        // The fold's contexts, one per channel in the samples' order (spin outer, basis blocks inner): this run's D, and its frames, one per
        // spatial block, both spins on it -- the solvers the SCF's wave function solved on (ruling Q4; stage c1).
        const Blocked_LASolver& frames=Frames();
        std::vector<qchem::Hamiltonian::ΔH<double>::ChannelContext> ctx;
        for (Spin s : SpinIrreps(StateSpin()))
        {
            size_t block=0;
            for (auto ibs : BasisView()->Iterate<BasisSet::Real_OIBS>())
            {
                ctx.push_back({mat_t<double>(D[ibs->GetIrrep(s)].Ref()), 1.0, &frames.Of<double>(SpatialIrrep(ibs->GetSymt())), std::nullopt});
                if (lMultipletsOf.size()<=block)   // a block's LMultiplets, once (the spin channels share the blocks); a SALC block is not an AO block
                {
                    const auto* src=dynamic_cast<const BasisSet::AoLMultipletSource*>(ibs);
                    lMultipletsOf.push_back(src && !itsSetup->imposed ? src->GetAoLMultiplets() : std::vector<Symmetry::Molecule::AoLMultiplet>{});
                }
                ++block;
            }
        }
        for (const auto& t : dh->MakeFold(ctx).terms)
        {
            if (!std::isfinite(t.E) || !std::isfinite(t.E-t.ΔE))   // a NaN term never reads as a small difference (D-NAN-SWALLOW-PROD)
                throw std::runtime_error("MeshAudit: term '"+t.label+"' reads E = "+std::to_string(t.E)+" on the run and "
                                         +std::to_string(t.E-t.ΔE)+" on the reference -- a non-finite term energy no grid raise can answer");
            GridAuditTerm T{t.label, t.entries, t.maxAbs, t.ΔE, t.E};
            T.trDdH=t.trDdH; T.sNormDH=t.sNorm;
            if (t.maxAbs>0.0) T.maxElement={t.spin==Spin::Up ? "up" : t.spin==Spin::Down ? "down" : "none", "", "", t.block, t.i, t.j, t.absD};
            R.terms.push_back(std::move(T));
            R.ΔE+=t.ΔE;
        }
    }
    for (auto& t : R.terms) if (t.maxAbsΔH>0.0 && !lMultipletsOf.at(t.maxElement.block).empty())   // the largest element of each term, named
    {
        t.maxElement.functionI=FunctionName(lMultipletsOf[t.maxElement.block], *itsStructure, t.maxElement.i);
        t.maxElement.functionJ=FunctionName(lMultipletsOf[t.maxElement.block], *itsStructure, t.maxElement.j);
    }
    for (auto& t : R.terms)
    {
        R.maxAbsΔH=std::max(R.maxAbsΔH, t.maxAbsΔH);
        if (t.entries=="Exc" && t.maxAbsΔH>0.0) t.etaOn="measured";   // the XC mesh has no rigorous bound
    }
    const ClientConsumes c=Consumes();
    ReportGridAudit(R, title, "Becke mesh ("+std::to_string(itsSetup->quadratureMesh.nRadial)+", "+std::to_string(itsSetup->quadratureMesh.angularDegree)+")",
                    c==ClientConsumes::Energy ? 'E' : 'H', opts.accuracy.Target(c, itsStructure->GetNumAtoms()));
    return R;
}

namespace
{
std::string RouteName(const qchem::Hamiltonian::CoulombRoute& c)
{
    namespace H=qchem::Hamiltonian;
    if (c.route==H::HartreeRoute::Exact) return "Exact";
    std::string s = c.fit==H::CoulombFit::Delta ? "Delta" : c.fit==H::CoulombFit::Multipole ? "Multipole" : c.fit==H::CoulombFit::Auxiliary ? "Auxiliary" : "Auto";
    if (c.solver==H::CoulombSolver::Analytic)  s+="/Analytic";
    if (c.solver==H::CoulombSolver::DirectSum) s+="/DirectSum";
    if (!c.auxBasis.empty()) s+=" "+c.auxBasis;
    if (c.constraint==H::ChargeConstraint::None) s+=" unconstrained";
    return s;
}
} //anon

MoleculeCalculation::CoulombAuditResult MoleculeCalculation::CoulombAudit(const qchem::Hamiltonian::CoulombRoute& stated) const
{
    namespace rpt=qchem::report;
    namespace H=qchem::Hamiltonian;
    // The reference is a STATED route: an unstated HartreeRoute is the fit one (the reference names its fit, e.g. {.fit=Auxiliary}), resolved
    // HERE (the policy layer), so the library factory never sees HartreeRoute::Auto; the route heuristic (policy CoulombRoute) is the RUN's.
    H::CoulombRoute reference=stated;
    if (reference.route==H::HartreeRoute::Auto) reference.route=H::HartreeRoute::Fit;
    const auto* wf = Iterator() ? Iterator()->GetWaveFunction() : nullptr;
    if (!wf || !StageDensity()) throw std::logic_error("qchem::MoleculeCalculation::CoulombAudit before a converged density (the audit runs at a fixed D)");
    // An HF run sizes no mesh, so its references are the mesh-free routes: the exact J, or a Gaussian fit (RI-J HF).
    const bool referenceOnMesh=reference.route==H::HartreeRoute::Fit && !H::UsesCoulombFitBasis(reference);
    if (!HasQuadratureMesh() && referenceOnMesh)
        throw std::invalid_argument("qchem::MoleculeCalculation::CoulombAudit: a Hartree-Fock run sizes no mesh, so its reference is the exact J "
                                    "(coulomb.route Exact) or a Gaussian fit (coulomb.fit Auxiliary + auxBasis)");
    if (const auto a=H::AdmitCoulomb(*itsStructure, reference, itsSetup->quadratureMesh, itsSetup->opts.vxcFit); !a)
        throw std::invalid_argument("qchem::MoleculeCalculation::CoulombAudit: the reference route is refused -- "+a.Error());
    if (H::UsesCoulombFitBasis(reference) && reference.auxBasis.empty())
        throw std::invalid_argument("qchem::MoleculeCalculation::CoulombAudit: a Gaussian-fit reference must state its auxBasis (no policy names it here)");
    const qchem::ChargeDensity::rDM_CD* d=StageDensity();
    CoulombAuditResult R;
    R.reference=RouteName(reference);
    const auto t0=std::chrono::steady_clock::now();
    {
        // A REFERENCE RUN, as MeshAudit's: its mesh, fit and policy rows go to a nested run, under its own `hamiltonian` (B1).  RAII: an
        // exception must not leave the report nested.
        rpt::SubRun run("coulomb audit reference ("+R.reference+")", "coulombAudit", {{"reference", R.reference}});
        rpt::Scope hamiltonian("hamiltonian");
        H::CoulombFitSlot<double> slot;   // the reference's own fit, if it has one; never the run's
        if (H::UsesCoulombFitBasis(reference))
            (void)slot.GetOrFill([&]
            {
                namespace G=BasisSet::Gaussian;
                const auto& m=itsSetup->opts.molecule;
                return std::shared_ptr<const BasisSet::rFIT_CD_ABS>(G::CoulombFitFromFile(reference.auxBasis+".bsd", reference.auxBasis, itsStructure.get(),
                    G::Engine::MnD, m.angular==Angular::Spherical ? G::Angular::Spherical : G::Angular::Cartesian));
            });
        const std::unique_ptr<H::rHamiltonian> ref(MakeHamiltonianOn(itsSetup->quadratureMesh, reference, slot, itsMeshSymmetry.get(), itsXCShare));
        Ham()->RefreshForDensity(BasisView(), d);
        ref->RefreshForDensity(BasisView(), d);
        const EnergyBreakdown eRun=Ham()->GetTotalEnergy(d), eRef=ref->GetTotalEnergy(d);
        // Only the Hartree may differ: the reference is the run's Hamiltonian with one route changed.  A difference anywhere else is a wiring defect.
        for (const auto& [name,term] : eRun.Terms()) if (name!="Eee" && std::fabs(eRun[name]-eRef[name])>1e-10)
            throw std::logic_error("CoulombAudit: the reference's "+name+" differs from the run's by "+std::to_string(eRun[name]-eRef[name])
                                   +" Ha at the same D -- only the Hartree term may change");
        R.EH_run=eRun["Eee"]; R.EH_ref=eRef["Eee"]; R.ΔE_H=R.EH_run-R.EH_ref;
        for (Spin s : SpinIrreps(StateSpin()))
            for (auto ibs : BasisView()->Iterate<BasisSet::Real_OIBS>())
            {
                const hmat_t<double> Fr=Ham()->MakeMatrix(ibs,s,d,BasisView()), Ff=ref->MakeMatrix(ibs,s,d,BasisView());
                for (size_t r=0;r<Fr.rows();r++) for (size_t c=r;c<Fr.columns();c++) R.maxAbsΔJ=qchem::NanMax(R.maxAbsΔJ, std::fabs(Fr(r,c)-Ff(r,c)));
            }
    }
    R.wallSeconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
    report::FormatGuard keep(std::cout);
    std::cout<<"[coulomb audit] run ("<<RouteName(itsSetup->opts.coulomb)<<") vs "<<R.reference<<" at the converged D: E_H "<<std::setprecision(12)
             <<R.EH_run<<" vs "<<R.EH_ref<<"  dE_H "<<std::scientific<<std::setprecision(3)<<R.ΔE_H<<"  max|dJ_ij| "<<R.maxAbsΔJ
             <<"  ("<<std::fixed<<std::setprecision(2)<<R.wallSeconds<<" s)"<<std::endl;
    rpt::Set("run", RouteName(itsSetup->opts.coulomb)); rpt::Set("reference", R.reference);
    rpt::Set("EH_run", R.EH_run); rpt::Set("EH_ref", R.EH_ref); rpt::Set("dE_H", R.ΔE_H); rpt::Set("maxAbsdJ", R.maxAbsΔJ); rpt::Set("wallSeconds", R.wallSeconds);
    return R;
}

qchem::Hamiltonian::rHamiltonian* MoleculeCalculation::MakeHamiltonianOn(const qcMesh::MeshParams& mesh) const
{
    // Every Hamiltonian of this point shares ONE Coulomb fit (S2b): BuildGraph fills the slot from the setup's choice (policy CoulombFit).
    return MakeHamiltonianOn(mesh, itsSetup->opts.coulomb, itsCoulombFit);
}
qchem::Hamiltonian::rHamiltonian* MoleculeCalculation::MakeHamiltonianOn(const qcMesh::MeshParams& mesh, const qcMesh::SymmetrySource& symmetry) const
{
    return MakeHamiltonianOn(mesh, itsSetup->opts.coulomb, itsCoulombFit, &symmetry);
}
qchem::Hamiltonian::rHamiltonian* MoleculeCalculation::MakeHamiltonianOn(const qcMesh::MeshParams& mesh, const qchem::Hamiltonian::CoulombRoute& coulomb,
                                                                         const qchem::Hamiltonian::CoulombFitSlot<double>& fit,
                                                                         const qcMesh::SymmetrySource* symmetry,
                                                                         std::shared_ptr<qchem::Hamiltonian::MolecularXCShare> share) const
{
    const RunOptions& opts=itsSetup->opts;
    const qcMesh::SymmetrySource& sym = symmetry ? *symmetry : *itsMeshSymmetry;
    if (itsSetup->pp)   // the pseudopotential doors, the same three cases as the all-electron ones below
    {
        if (opts.exactExchange)   // a hybrid (policy Hybrid admitted it)
        {
            qchem::Hamiltonian::XCFunctional xc=qchem::Hamiltonian::ModelToXC(*opts.model, opts.xalpha);
            xc.exactExchange=*opts.exactExchange;
            return qchem::Hamiltonian::Factory(opts.spin, itsStructure, *itsSetup->pp, mesh, *itsMeshMaker, sym, BasisView(), fit, {opts.vxcFit, opts.xcRho},
                                               coulomb, xc, std::move(share));
        }
        return qchem::Hamiltonian::Factory(*opts.model, opts.spin, itsStructure, *itsSetup->pp, mesh, *itsMeshMaker, sym, BasisView(), fit, opts.xalpha,
                                           {opts.vxcFit, opts.xcRho}, coulomb, std::move(share));   // HF, or a DFT model's functional
    }
    if (opts.exactExchange)   // a hybrid: the DFT model's functional with its exact-exchange fraction (policy Hybrid admitted only DFT models)
    {
        qchem::Hamiltonian::XCFunctional xc=qchem::Hamiltonian::ModelToXC(*opts.model, opts.xalpha);
        xc.exactExchange=*opts.exactExchange;
        return qchem::Hamiltonian::Factory(opts.spin, itsStructure, xc, mesh, *itsMeshMaker, sym, BasisView(), fit, {opts.vxcFit, opts.xcRho}, coulomb,
                                           std::move(share), itsNuclear);
    }
    return qchem::Hamiltonian::Factory(*opts.model, opts.spin, itsStructure, mesh, *itsMeshMaker, sym, BasisView(), fit, opts.xalpha,
                                       {opts.vxcFit, opts.xcRho}, coulomb, std::move(share), itsNuclear);   // the point's one V (itsNuclear)
}

// THE COULOMB-FIT CHECK (policy CoulombFitResidual; OpenWork "The Coulomb-fit default is a hidden policy", lane S 2026-11-21; the
// controller's ruling the same day: warn BEFORE the SCF on the seed, confirm on the converged density).  A Dunlap (robust) fit's energy
// error is the self-energy of its residual r = rho - rho~: J_fit = J - (r|r)/2, second order and one-signed, so J_delta - J_fit >= 0 up
// to the delta route's own error.  The delta route (rho on the XC mesh, radial Poisson, lMax 16) is mesh-converged to uHa on the molecules
// measured (water LDA dzvp 150/47: 2 uHa, Hamiltonian/Types.C ResolvedLMax), three orders below the mHa a mismatched fit costs (OH- /
// H2O on DZVP-MOLOPT-GTH: 1.9 / 4.4 mHa).  So ONE delta J at the same D estimates the fit's error; it WARNs over the run's energy target.
// COST: one reference Hamiltonian on the run's mesh (its delta basis tabulates every function at every point) and one refresh -- about
// one SCF iteration of the default (delta) XC route.  The table is the one silly cost: skipped, saying so, when it would not fit in
// a quarter of the memory available.
// The mesh pilot sizes the MESH: a Gaussian fit's Hartree does not move with the mesh, so "both axes meet the target" says nothing about it
// (controller 2026-11-22: TeF6 / SF6 settled at (80, 29) while the energy was 4-11 mHa low).  On a fit route the pilot's line says so,
// with the CoulombFitResidual check's latest number when there is one.
std::string MoleculeCalculation::FitCaveat(double target) const
{
    const auto& c=itsSetup->opts.coulomb;
    if (!HasQuadratureMesh() || !qchem::Hamiltonian::UsesCoulombFitBasis(c)) return "";
    std::ostringstream os;
    os<<" on the MESH's error; the "<<c.auxBasis<<" Coulomb fit's own J error is not on the mesh";
    if (itsFitResidual>=0.0)
        os<<std::scientific<<std::setprecision(3)<<" ("<<itsFitResidual<<" Ha"<<(itsFitResidual>target ? ", OVER the target: the energy does NOT meet it" : ", within the target")<<")";
    else os<<" (unmeasured: see CoulombFitResidual)";
    return os.str();
}

void MoleculeCalculation::CheckCoulombFit(const qchem::ChargeDensity::rDM_CD* d, const std::string& when)
{
    namespace rpt=qchem::report;
    namespace H=qchem::Hamiltonian;
    const RunOptions& opts=itsSetup->opts;
    if (!d || !HasQuadratureMesh() || !H::UsesCoulombFitBasis(opts.coulomb)) return;
    const size_t nAtoms=itsStructure->GetNumAtoms(), nFun=BasisView()->GetNumFunctions();
    // The predicted delta table: points ~ atoms x radial x the angular rule's (L+1)^2/3 (Lebedev), x functions x 8 bytes.
    const double L=itsSetup->quadratureMesh.angularDegree;
    const double points=double(nAtoms)*itsSetup->quadratureMesh.nRadial*(L+1.0)*(L+1.0)/3.0;
    const double bytes=points*double(nFun)*sizeof(double);
    const double target=opts.accuracy.Target(ClientConsumes::Energy, nAtoms);
    const std::string tag="[coulomb fit] ";
    const AvailableMemory avail=QueryAvailableMemory();
    if (bytes>0.25*avail.bytes)
    {
        std::cout<<tag<<when<<": the delta-J check is SKIPPED -- its table ("<<bytes/1e9<<" GB) exceeds a quarter of the memory available ("
                 <<avail.bytes/1e9<<" GB); the "<<opts.coulomb.auxBasis<<" fit's error is unmeasured"<<std::endl;
        policy::Report("CoulombFitResidual", "the "+when+" check of the "+opts.coulomb.auxBasis+" Coulomb fit is skipped", policy::Verdict::Warn,
                       "one delta J needs a table of every function at every mesh point, predicted "+std::to_string(bytes/1e9)+" GB against "
                       +std::to_string(avail.bytes/1e9)+" GB available ("+avail.source+"); the fit's J error is unmeasured -- state coulomb.fit "
                       "Delta to run on the mesh route itself", policy::Cost{.memoryBytes=bytes});
        return;
    }
    const auto t0=std::chrono::steady_clock::now();
    double Jfit=0.0, Jdelta=0.0, residual=0.0;   // residual = J_delta − J_fit, the Hartree terms' ΔE as the pairing reads it
    {
        // A REFERENCE RUN: the delta reference's mesh and term reports go to a nested run, under its own `hamiltonian` (B1), so this
        // run's `hamiltonian` keeps describing what it USED.
        rpt::SubRun run("coulomb fit check "+when, "coulombFitCheck", {{"when", when}, {"reference", "delta"}});
        rpt::Scope hamiltonian("hamiltonian");
        H::CoulombRoute deltaRoute=opts.coulomb; deltaRoute.fit=H::CoulombFit::Delta; deltaRoute.auxBasis.clear();
        deltaRoute.metric=H::CoulombMetric::Auto; deltaRoute.constraint=H::ChargeConstraint::Auto;   // the Gaussian fit's axes (V-FIT-AXES) are not the δ route's
        const H::CoulombFitSlot<double> none;   // the delta route reads no fit basis
        const std::unique_ptr<H::rHamiltonian> ref(MakeHamiltonianOn(itsSetup->quadratureMesh, deltaRoute, none, nullptr, itsXCShare));   // the run's mesh + Φ
        const H::TermEnergyValues eDelta=ref->RefreshFor(BasisView(), d).MakeTermEnergyValues();
        // a read of the run's own Hartree at d (every iteration refreshes it again); energies only (user ruling 2026-12-21)
        const auto diff=eDelta-Ham()->RefreshFor(BasisView(), d).MakeTermEnergyValues();
        if (!diff) throw std::logic_error("MoleculeCalculation::CheckCoulombFit: the delta route's Hamiltonian does not pair with the run's: "+diff.Error().details);
        const H::ΔE dJ=diff->Restricted(H::TermRole::Hartree);
        if (dJ.GetNumTerms()==0) throw std::logic_error("MoleculeCalculation::CheckCoulombFit: a density model's Hamiltonian has no Hartree term");
        for (const auto& t : dJ.MakeΔE()) Jdelta+=t.E;
        residual=dJ.MakeTotalΔE();
        Jfit=Jdelta-residual;
    }
    const double wall=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
    itsFitResidual=std::fabs(residual);
    const bool over=std::fabs(residual)>target;
    report::FormatGuard keep(std::cout);
    std::cout<<tag<<when<<" density: J("<<opts.coulomb.auxBasis<<" fit) "<<std::setprecision(10)<<Jfit<<"  J(delta) "<<Jdelta
             <<"  residual self-energy "<<std::scientific<<std::setprecision(3)<<residual<<" Ha against the target "<<target
             <<(over ? "  WARNING: over the target" : "  meets")<<"  ("<<std::fixed<<std::setprecision(2)<<wall<<" s)"<<std::endl;
    const rpt::json detail={{"when",when},{"auxBasis",opts.coulomb.auxBasis},{"Jfit",Jfit},{"Jdelta",Jdelta},{"residual",residual},{"target",target},
                            {"predictedTableBytes",bytes}};
    policy::Report("CoulombFitResidual",
                   "the "+opts.coulomb.auxBasis+" Coulomb fit at the "+when+" density: J error "+std::to_string(residual)+" Ha"+(over ? ", over the target" : ""),
                   over ? policy::Verdict::Warn : policy::Verdict::Choose,
                   over ? "the fit's residual self-energy (J_delta - J_fit) exceeds the energy target "+std::to_string(target)+" Ha, so the energy "
                          "is that far LOW whatever the mesh does; the run goes on -- state coulomb.fit Delta (rho on the XC mesh) or a larger "
                          "coulomb.auxBasis for an answer within the target"
                        : "one delta-route J at the same density: the fit's residual self-energy is within the energy target",
                   policy::Cost{.wallSeconds=wall, .memoryBytes=bytes}, detail);
}

//! A pseudopotential run has a mesh exactly when its model does: an HF+PP run's PP terms are closed form on a Gaussian block (policy
//! PseudopotentialModel admits HF, LDA and PADE).
bool MoleculeCalculation::HasQuadratureMesh() const {return qchem::Hamiltonian::IsDFT(*itsSetup->opts.model);}

ClientConsumes MoleculeCalculation::Consumes() const {return itsGeometryPoint ? ClientConsumes::MatrixElements : ClientConsumes::Energy;}

namespace
{
std::string MeshName(const qcMesh::MeshParams& m)
{
    return "("+std::to_string(m.nRadial)+", "+std::to_string(m.angularDegree)+(m.angular==qcMesh::AngularKind::GaussLegendre ? " GL" : "")+")";
}
//! Does the Hartree term's error FALL as the mesh rises, so a climb can size it?  The δ-ρ direct sum's does not: a Becke mesh is a poor rule
//! for the singular kernel near each point, and its J error sits at about 1e-2 on every rung tried (TeF₆: no better at 80 radial points than
//! at 50; Fitting/Internal/DirectSumCoulomb.C).  Chasing it raised water to the ladder's top at O(N²) per reference and per re-convergence
//! iteration (lane B, 2026-11-08: DZVP_H2O.DeltaFit_DirectSum_LDA_Anchor_Long ran ~10 h where its entry rung takes 196 s).  Every other route's
//! mesh-borne Hartree (δ-ρ by radial Poisson, the multipole channels) converges with the mesh and is climbed.
bool HartreeConvergesWithMesh(const Hamiltonian::CoulombRoute& c)
{
    return !(c.fit==Hamiltonian::CoulombFit::Delta && c.solver==Hamiltonian::CoulombSolver::DirectSum);
}
}

// THE MESH PILOT (doc/GeometryOptimizationPlan.md §14.2; pin 31).  The run has converged at its entry rung.  Climb the Becke ladder AT
// THIS D (qchem.Mesh.BeckeClimb, the solid's rule): each step compares the rung against the rung above on each axis, a molecule's basis
// does not depend on its mesh, so both sides are the SAME basis and the SAME D, and nothing is restored.  The distance is the run's own
// measure (Consumes), the worst over the mesh-borne terms (XC, and a δ-ρ Hartree rung riding the mesh; every other term reads 0), less a
// Hartree whose error does not fall with the mesh (HartreeConvergesWithMesh: the direct sum, WARNed, never chased).  If the
// climb raised: rebuild the point on the settled rung, re-converge ONCE from the carried D, and audit again (one raise at most) -- up to
// kPilotRounds.  A STATED mesh is audited once and never raised.  Then FREEZE: SizedSetup() carries the settled rung, resolved.
void MoleculeCalculation::PilotMesh(const SCFParams& params)
{
    namespace rpt = qchem::report;
    const rpt::Phase censusPhase("pilot");   // the cost census: the pilot's re-convergences and audits read "pilot/..." under their stage
    itsPiloted=true;
    const bool   stated=itsSetup->meshStated;
    const ClientConsumes c=Consumes();
    const bool   onE=c==ClientConsumes::Energy;
    const double target=itsSetup->opts.accuracy.Target(c, itsStructure->GetNumAtoms());
    const qcMesh::BeckeLadderCalibration cal{.angRot=0.0};   // the ladder's rungs unrotated, as the entry rung is (the rotation is a cubic-site calibration)
    const qcMesh::MeshParams entry=itsSetup->quadratureMesh;
    const std::string tag="[mesh pilot] ";
    const std::streamsize prec0=std::cout.precision();
    report::FormatGuard keep(std::cout);
    // ONE NAME FOR ONE ROLE (D-REPORT-TREE-REVIEW B4, lane B 2026-12-03): the grid pilot is `gridPilot` in every facade (it was atomPilot /
    // xcMeshPilot / rasterPilot), with `sizes` saying which grid it sizes, so a reader finds it under one key.
    rpt::Section pilot("gridPilot");
    rpt::Set("sizes", "mesh");
    rpt::Set("measure", onE ? "E" : "H"); rpt::Set("target", target); rpt::Set("stated", stated); rpt::Set("entry", MeshName(entry));
    const bool climbHartree=HartreeConvergesWithMesh(itsSetup->opts.coulomb);
    if (!climbHartree)
    {
        std::cout<<tag<<"WARNING: the δ-ρ DIRECT-SUM Hartree is not climbed: its error (about 1e-2) does not fall with the mesh; the climb sizes the "
                 <<"other mesh-borne terms (XC).  Leave the solver unstated (radial Poisson) for a Hartree that reaches the target"<<std::endl;
        policy::Report("DirectSumHartreeNotClimbed", "the mesh climb leaves the δ-ρ direct-sum Hartree term out of its distance", policy::Verdict::Warn,
                       "the direct sum's J error sits near 1e-2 on every rung (no better at 80 radial points than at 50), so no rung meets the target "
                       +std::to_string(target)+" on it, and chasing it costs O(N_points^2) per rung; the solver is the run's stated choice, so the "
                       "run keeps it and its Hartree is the solver's, not the mesh's");
    }
    rpt::Set("climbsHartree", climbHartree);
    std::string endWhy;
    std::optional<BeckeMeshClimb> climbBefore;   // the previous round's climb, at its D: a confirming round carries its ratios
    for (int round=0; ; round++)
    {
        rpt::Row row("rounds");
        // Each rung sampled ONCE at this D, keyed by the rung's spelling: on |ΔE| every term's energy alone (a TermEnergyValues, no block
        // built: user ruling 2026-12-21), on max|ΔH| every term's energy and every (term, channel) block (a TermValues).
        namespace H=qchem::Hamiltonian;
        const qchem::ChargeDensity::rDM_CD* d=StageDensity();
        std::map<std::string, H::TermEnergyValues> probesE;
        std::map<std::string, H::TermValues<double>> probesH;   // std::map: references stay valid across later inserts
        auto sample=[&](const qcMesh::MeshParams& m, const H::tHamiltonianAt<double>& h)
        {
            if (onE)
            {
                rpt::Timed timed("scf: mesh pilot sample (each term's energy on a rung)");   // the cost census: its term buckets nest
                probesE.emplace(MeshName(m), h.MakeTermEnergyValues());
            }
            else
            {
                rpt::Timed timed("scf: mesh pilot sample (each term's energy and matrices on a rung)");
                probesH.emplace(MeshName(m), h.MakeTermValues());
            }
        };
        sample(itsSetup->quadratureMesh, Ham()->RefreshFor(BasisView(), d));
        auto ensure=[&](const qcMesh::MeshParams& m)
        {
            if (onE ? probesE.contains(MeshName(m)) : probesH.contains(MeshName(m))) return;
            // A REFERENCE RUN: its own mesh and fit reports go to a nested run, under its own `hamiltonian` (B1), so this run's
            // `hamiltonian` keeps describing what it USED.
            rpt::Timed timed("scf: mesh pilot reference build (a Hamiltonian on a candidate rung, refreshed)");   // the census: mesh + terms nest
            rpt::SubRun run("mesh pilot reference "+MeshName(m), "gridPilot", {{"mesh", MeshName(m)}});
            rpt::Scope hamiltonian("hamiltonian");
            const std::unique_ptr<H::rHamiltonian> h(MakeHamiltonianOn(m));
            const auto at=h->RefreshFor(BasisView(), d);
            ++itsPilotCost.referencesBuilt;
            sample(m, at);
        };
        // The roundoff of a rung's sums (SumRoundoff): its point count bounded ABOVE by atoms x radial x (L+1)^2 (a Lebedev or
        // Gauss-Legendre product rule of degree L has fewer than (L+1)^2 directions), the scale the largest element (or term energy) the mesh
        // MOVED: a mesh-free value (the kinetic, an analytic Een) is bit-equal on both rungs and is no mesh sum (Rb's Een, 7e3 Ha, would set it).
        const double nAtoms=itsStructure->GetNumAtoms();
        auto pointsAtMost=[&](const qcMesh::MeshParams& m){return nAtoms*m.nRadial*double(m.angularDegree+1)*double(m.angularDegree+1);};
        const BeckeMeshDistance distance=[&](const qcMesh::MeshParams& a, const qcMesh::MeshParams& b) -> Outcome<ClimbDifference, ClimbRefusal>
        {
            // H(a) − H(b) term by term, paired by role; the Hartree left out when the mesh cannot size it (HartreeConvergesWithMesh).
            ensure(a); ensure(b);
            auto refused=[](const std::string& why)
                {return std::logic_error("MoleculeCalculation::PilotMesh: two meshes' Hamiltonians do not pair: "+why);};
            double worst=0.0, scale=0.0;
            if (onE)
            {
                auto diff=probesE.at(MeshName(a))-probesE.at(MeshName(b));
                if (!diff) throw refused(diff.Error().details);
                const H::ΔE de = climbHartree ? std::move(*diff) : diff->Without(H::TermRole::Hartree);
                for (const auto& t : de.MakeΔE()) { worst=NanMax(worst, std::fabs(t.ΔE)); scale=NanMax(scale, t.scale); }   // a NaN reaches the climb,
            }
            else
            {
                auto diff=probesH.at(MeshName(a))-probesH.at(MeshName(b));
                if (!diff) throw refused(diff.Error().details);
                const H::ΔH<double> dh = climbHartree ? std::move(*diff) : diff->Without(H::TermRole::Hartree);
                for (const auto& t : dh.MakeMaxAbs()) { worst=NanMax(worst, t.maxAbs); scale=NanMax(scale, t.scale); }   // which refuses it (D-NAN-SWALLOW-PROD)
            }
            return Outcome<ClimbDifference, ClimbRefusal>::Ok(ClimbDifference(worst, SumRoundoff(pointsAtMost(a), scale)+SumRoundoff(pointsAtMost(b), scale)));
        };
        const int cap = BeckePilotMaxRaises(BeckePilotRoleOf(stated), round);   // THE rule (qchem.BeckeMeshClimb), as the solid
        climbBefore=ClimbBeckeMesh(itsSetup->quadratureMesh, target, cal, distance, cap, {}, climbBefore ? &*climbBefore : nullptr, {}, round);   // a confirming round carries the ratios
        const BeckeMeshClimb& climbed=*climbBefore;
        const ClimbResult& climb=climbed.result;
        auto M=[&](const ClimbPoint& p) -> const qcMesh::MeshParams& {return climbed.Mesh(p);};
        itsPilotCost.rounds=round+1;
        rpt::json steps=rpt::json::array();
        bool over=false;
        for (const ClimbStep& step : climb.steps)
        {
            over = over || step.over;
            std::cout<<tag<<"round "<<round<<"  "<<std::setw(8)<<std::left<<step.axisName<<std::right<<" delivered "<<std::scientific<<std::setprecision(3)
                     <<step.delivered<<" (tail estimate "<<step.tailEstimate<<") on "<<MeshName(M(step.rung))<<" against "<<MeshName(M(step.reference))
                     <<climbed.StepBracket(step, MeshName);
            if (step.openAtEnd) std::cout<<"  OPEN at the ladder's end: measured sum "<<step.measuredSum<<" (a lower bound), UNAUDITED, not raised;";
            std::cout<<"  "
                     <<(!step.over ? "meets " : stated ? "OVER, and the mesh is STATED: honoured, " : "OVER ")<<(onE ? "|ΔE| " : "max|ΔH| ")<<"target "
                     <<target<<std::endl<<std::defaultfloat<<std::setprecision(prec0);
            steps.push_back(climbed.StepRecord(step, MeshName));
        }
        climbed.ReportSettledByBound(target, MeshName);   // POLICY QuadratureMeshSettledByBound (user ruling 2026-12-13)
        const char* end = climb.end==ClimbResult::End::Settled ? "settled"
                        : climb.end==ClimbResult::End::AxisEnd ? "axisEnd" : "raiseCap";
        rpt::Set("round", round); rpt::Set("from", MeshName(itsSetup->quadratureMesh)); rpt::Set("to", MeshName(climbed.Stop()));
        rpt::Set("raises", climb.raises); rpt::Set("end", end); rpt::Set("steps", steps);
        rpt::Set("climbEnd", NameOf(climb.end)); rpt::Set("climbRaises", climb.raises);
        if (climb.end==ClimbResult::End::AxisEnd) endWhy=climb.why;
        if (stated)
        {
            itsPilotCost.statedOver=over;
            itsPilotCost.settled=!over && climb.end==ClimbResult::End::Settled;
            break;
        }
        std::cout<<tag<<"round "<<round<<"  "<<(round==0 ? "climb" : "confirming audit")<<" at this D: "<<MeshName(itsSetup->quadratureMesh);
        if (climb.raises>0) std::cout<<" -> "<<MeshName(climbed.Stop())<<" in "<<climb.raises<<" raise(s)";
        std::cout<<"; "<<(climb.end==ClimbResult::End::Settled ? std::string("both axes meet the target")+FitCaveat(target)
                       : climb.end==ClimbResult::End::AxisEnd ? climb.why : std::string("one raise, audited at the next round's D"))<<std::endl;
        if (climb.raises==0) { itsPilotCost.settled = climb.end==ClimbResult::End::Settled; break; }
        if (round+1>=kPilotRounds) { itsPilotCost.settled=false; endWhy="the pilot's round cap ("+std::to_string(kPilotRounds)+")"; break; }
        // RAISED: rebuild the point on the settled rung and re-converge ONCE from this D (handed on itself: the same basis).
        itsSetup=itsSetup->Remeshed({.quadratureMesh=climbed.Stop(), .why="the XC-mesh pilot's round "+std::to_string(round)+" raised the mesh to the target"});
        itsHandedStart=ReleaseStageDensity();   // the D just audited, itself, on the same basis (only the XC mesh is rebuilt)
        BuildGraph();
        WireIteratorToCaller();
        (void)Iterator()->Iterate(StageMixer(params));
        policy::ReportGDMEnergyFloor(Iterator()->EnergyFloor());
        policy::ReportFDFloor(Iterator()->FDFloorAtStop(), params.MinFD);   // a stop the [F,D] roundoff floor governed (OpenWork row 381)
        policy::ReportFDFloorContraction(Iterator()->LastFDFloor(), params.MinFD);   // the J/K share: reported and warned (ruling (c))
        itsPilotCost.reconvergeIterations+=Iterator()->GetIterationCount();
        RebuildSampling();
        // this re-convergence's OWN result, in its round's row (as the solid's `gridPilot.reconvergences[i].scf.result`)
        ReportResult(Tag(), Iterator()->Converged(), Iterator()->GetIterationCount(), StageDensity()->GetTotalCharge(), Iterator()->GetEnergy(),
                     LastRow(), itsSetup->opts.accuracy.Target(Consumes(), itsStructure->GetNumAtoms()));
        ReportBasisUsage();
        if (!Iterator()->Converged()) { itsPilotCost.settled=false; endWhy="the re-convergence on "+MeshName(itsSetup->quadratureMesh)+" did not converge"; break; }
    }
    // FREEZE (§2 rule 4): a session steps every later point on this mesh.  A stated mesh stays stated (it was never the pilot's to move).
    if (!stated)
    {
        itsSetup=itsSetup->Remeshed({.meshResolved=true, .why="the XC-mesh pilot settled the mesh: every later point runs on it"});
    }
    // the round COUNT is `auditRounds` (the solid's spelling): `rounds` is the array of round rows above, which this Set used to OVERWRITE
    rpt::Set("auditRounds", itsPilotCost.rounds); rpt::Set("referencesBuilt", itsPilotCost.referencesBuilt);
    rpt::Set("reconvergeIterations", (long)itsPilotCost.reconvergeIterations); rpt::Set("settled", itsPilotCost.settled);
    rpt::Set("statedOver", itsPilotCost.statedOver); rpt::Set("mesh", MeshName(itsSetup->quadratureMesh));
    const std::string cost=std::to_string(itsPilotCost.rounds)+" round(s), "+std::to_string(itsPilotCost.referencesBuilt)+" reference Hamiltonian(s), "
                          +std::to_string(itsPilotCost.reconvergeIterations)+" re-convergence iteration(s)";
    if (itsPilotCost.statedOver)
    {
        std::cout<<tag<<"WARNING: the STATED XC mesh "<<MeshName(itsSetup->quadratureMesh)<<" misses the target "<<target<<"; honoured (leave the mesh unstated to let the run size it)"<<std::endl;
        policy::Report("StatedQuadratureMeshMissesEps", "the stated Becke XC mesh "+MeshName(itsSetup->quadratureMesh)+" is kept", policy::Verdict::Warn,
                       "a stated mesh is honoured, never raised (pin 31 rule 3), and its delivered error is over the target "+std::to_string(target)
                       +" on "+(onE ? "|ΔE|" : "max|ΔH_ij|"));
    }
    else if (!stated && itsPilotCost.settled)
        policy::Report("MolecularQuadratureMeshSettled", "the Becke XC mesh "+MeshName(itsSetup->quadratureMesh)+" (entered at "+MeshName(entry)+")", policy::Verdict::Choose,
                       "climbed at the converged density until both axes meet the target "+std::to_string(target)+" on "+(onE ? "|ΔE|" : "max|ΔH_ij|")
                       +FitCaveat(target)+"; "+cost);
    else if (!stated)
    {
        std::cout<<tag<<"WARNING: the XC mesh is NOT SETTLED at "<<MeshName(itsSetup->quadratureMesh)<<": "<<endWhy<<std::endl;
        policy::Report("MolecularQuadratureMeshNotSettled", "the Becke XC mesh stops at "+MeshName(itsSetup->quadratureMesh), policy::Verdict::Warn,
                       endWhy+"; the delivered error may be over the target "+std::to_string(target)+"; "+cost);
    }
}

//====================================================================================================
//  THE SAVED STATE (V-FACADE-STATE): the molecule's hooks and its restart
//====================================================================================================
namespace
{
std::string MoleculeModelName(const MoleculeSetup& su)
{
    return qchem::Hamiltonian::Name(*su.opts.model);   // a PP run's model is LDA, PADE or HF (Resolve refuses any other)
}
} //anonymous namespace

std::string MoleculeCalculation::StateFunctional() const {return MoleculeModelName(*itsSetup);}


StateSummary MoleculeCalculation::MakeStateSummary() const
{
    if (!Iterator() || !Iterator()->GetWaveFunction()) throw std::logic_error("qchem::MoleculeCalculation: no wave function yet");
    StateSummary s{.label=Tag(), .converged=Iterator()->Converged(), .iterations=GraphIterations(),
                   .energy=Iterator()->GetEnergy().GetTotalEnergy(), .charge=StageDensity() ? StageDensity()->GetTotalCharge() : 0.0};
    s.recipe="model "+MoleculeModelName(*itsSetup)+", basis "+itsSetup->opts.molecule.basis+", accelerator "+std::string(NameOf(AskedAccelerator()));
    RecordResidual(s, Ham() ? Ham()->DeltaRhoLabel() : std::string("Δρ"));
    return s;
}

void MoleculeCalculation::RecordState(StateRecord& r, std::optional<Smearing> smearing) const
{
    Calculation::RecordState(r, smearing);   // the structure, electron and block keys, and the blocks
    const RunOptions& o=itsSetup->opts;
    StateFingerprint& fp=r.fp;
    // ---- REFUSE: the saved D is a matrix over THIS basis's functions ----
    fp.refuseStr["basis.family"] ="gaussian";
    // The name and a stated file's checksum LABEL the basis; its LMultiplets (below) ARE it.  RECORDED when they are reported -- a
    // changed file that changes the basis is refused by the basis.shell* keys, one that does not (a comment, an alias) is no reason to refuse;
    // REFUSE only when the LMultiplets are unreported, where they are the only identity left (ruled 2026-12-03, OOD row "fingerprint entries
    // that classify REPRESENTATION").
    fp.recordStr["basis.name"]=o.molecule.basis;
    if (!o.molecule.basisFile.empty()) fp.recordStr["basis.fileChecksum"]=BasisSet::Gaussian::BasisFileChecksum(o.molecule.basisFile);
    // What D is a matrix over is the functions' ORDER and convention, not the code evaluating them: libcint's Cartesian components are
    // permuted into PG's own order (PG_LibCint/Imp/Evaluator.C), so a Cartesian basis is the same under either engine; libcint's
    // spherical LMultiplets keep libcint's own order and convention (ruled 2026-12-03; was basis.engine).
    fp.refuseStr["basis.componentConvention"]=ComponentConvention(o.molecule.engine==Engine::LibCint, o.molecule.angular==Angular::Spherical);
    fp.refuseStr["basis.angular"]=o.molecule.angular==Angular::Spherical ? "spherical" : "cartesian";
    fp.refuseStr["basis.blocks"] =itsSetup->imposed ? "SALC" : "AO";
    fp.refuseStr["pp.set"]       =itsSetup->pp ? itsSetup->pp->Name() : std::string();
    {
        std::string ov;
        for (const auto& [el,q] : o.species) ov += (ov.empty() ? "" : ",") + el + ":" + std::to_string(q);
        fp.refuseStr["pp.override"]=ov;
    }
    // The LMultiplets, from the AO basis the run built: an AO run's own blocks, a SALC run's unsymmetrized basis (a SALC block is a
    // combination of its LMultiplets and cannot report them itself).  So a .bsd edited under the same name refuses, SALC or not (lane A,
    // 2026-11-10).  A block that cannot report its LMultiplets is identified by name alone, and says so.
    {
        const BasisSet::Real_BS& ao = itsAoBasis ? *itsAoBasis : *BasisView();
        if (itsSetup->imposed && !itsAoBasis) throw std::logic_error("MoleculeCalculation::RecordState: a SALC run without its AO basis");
        std::vector<const BasisSet::Orbital_1E_IBS<double>*> blocks;
        bool all=true;
        for (auto ibs : ao.Iterate<BasisSet::Real_OIBS>())
        {
            blocks.push_back(ibs);
            all = all && dynamic_cast<const BasisSet::AoLMultipletSource*>(ibs)!=nullptr;
        }
        if (all) AddLMultiplets(fp, blocks);
        else
        {
            fp.refuseStr["basis.shells"]="unreported";
            for (const char* k : {"basis.name", "basis.fileChecksum"})
                if (auto it=fp.recordStr.find(k); it!=fp.recordStr.end()) { fp.refuseStr[k]=std::move(it->second); fp.recordStr.erase(it); }
        }
    }
    // ---- WARM: what moves the converged state without changing what D is a matrix over ----
    if (*o.model==Model::Xalpha) fp.warmNum["xc.xalpha"]={o.xalpha};
    if (HasQuadratureMesh())
    {
        fp.warmNum["grids.meshRadial"]={double(itsSetup->quadratureMesh.nRadial)};
        fp.warmNum["grids.meshDegree"]={double(itsSetup->quadratureMesh.angularDegree)};
        fp.recordNum["accuracy.eps"]={o.accuracy.eps};   // RECORDED: the grids.* entries judge its effect; SizedBySavedState reads it
        fp.warmNum["xc.fit"]={double(int(o.vxcFit))};
    }
    fp.warmNum["coulomb.route"]={double(int(o.coulomb.fit)), double(int(o.coulomb.solver)), double(o.coulomb.lMax), double(o.coulomb.nRadial)};
}


namespace
{
//! \brief A STATE SIZED FOR THIS TARGET (the solid's raster adoption, for the molecule's XC mesh): a setup whose mesh is neither stated
//! nor sized adopts the saved state's when the state was made for the same eps -- that mesh is what a pilot settled for this eps, so an
//! exact resume stays exact (a fresh pilot would start at the entry rung, a warm difference, and climb again), and a VIEW of the run's
//! own state is exact too.  Null when nothing is adopted; else the adopted setup, and \a why says what and why.
std::shared_ptr<const MoleculeSetup> SizedBySavedState(const std::shared_ptr<const MoleculeSetup>& setup, const SavedState& saved, std::string& why)
{
    if (setup->meshStated || setup->meshResolved || saved.kind!="molecule") return nullptr;
    auto one=[&](const char* k)->std::optional<double>
    {
        const auto& m = std::string(k)=="accuracy.eps" ? saved.fingerprint.recordNum : saved.fingerprint.warmNum;
        auto it=m.find(k); return it!=m.end() && it->second.size()==1 ? std::optional<double>(it->second[0]) : std::nullopt;
    };
    const auto nR=one("grids.meshRadial"), L=one("grids.meshDegree"), eps=one("accuracy.eps");
    if (!(nR && L && eps && *eps==setup->opts.accuracy.eps)) return nullptr;
    std::ostringstream os;
    os<<"the saved state's XC mesh ("<<int(*nR)<<" radial, degree "<<int(*L)<<") was sized for this accuracy (eps "<<*eps<<")";
    why=os.str();
    qcMesh::MeshParams m=setup->quadratureMesh;
    m.nRadial=int(*nR);
    m.angularDegree=int(*L);
    return setup->Remeshed({.quadratureMesh=m, .meshResolved=true, .why=why});
}
} //anonymous namespace

Outcome<std::unique_ptr<MoleculeCalculation>, RestartRefusal>
MoleculeCalculation::Restart(const std::string& path, std::shared_ptr<const MoleculeSetup> setup, const SCFParams& scf, Observer onIteration)
{
    auto R=PrepareRestart(path, std::move(setup), scf, std::move(onIteration));
    if (R)   // the restored stage, on the graph PrepareRestart built; it is the run's answer, so it is checked as every Converge stage is
    {
        auto& c=*R.Value();
        SCFParams p=c.Options().scf; p=scf;   // ConvergeStage's own argument
        (void)c.ConvergeStage(p);
        if (!c.Stopped()) c.CheckFinalMinimum(p);   // and steps off an internal saddle (M4)
        c.ReportRunSCF();   // the run's total
    }
    return R;
}

Outcome<std::unique_ptr<MoleculeCalculation>, RestartRefusal>
MoleculeCalculation::PrepareRestart(const std::string& path, std::shared_ptr<const MoleculeSetup> setup, const SCFParams& scf,
                                    Observer onIteration)
{
    std::unique_ptr<MoleculeCalculation> c;
    const std::string tag="[molecule restart] ";
    const RestoreSteps steps{.tag=tag, .refusedTag="[molecule restart]", .read=ReadState,
                             .adopt=[&](const SavedState& s, std::string& why){ auto a=SizedBySavedState(setup, s, why); if (a) setup=std::move(a); return bool(a); },
                             .adoptRow="RestartAdoptsMesh", .adoptDecided="the restart integrates on the saved state's XC mesh, no pilot"};
    auto refused=RestoreSkeleton(path, steps, [&](SavedState state) -> std::optional<RestartRefusal>
    {
        c.reset(new MoleculeCalculation(BuildOnly{}, setup, setup->MakePoint(), std::move(onIteration)));
        {
            qchem::report::Scope basis("basis");
            c->AdoptBasis(std::unique_ptr<BasisSet::Real_BS>(BuildBasis(c->itsSetup->opts, c->itsSetup->imposed, c->itsStructure, c->itsAoBasis)));   // BuildGraph reuses it
        }
        auto D=c->RestoreStart(state, scf, tag, path);   // the base's restore core: judged, checked, recorded, the start armed (its GDM rule)
        if (!D) return D.Error();
        c->itsCarry=std::make_unique<const SavedState>(std::move(state));   // judged and moved onto this basis by RestoreStart
        c->BuildGraph();
        c->StandGraph(c->AskedAccelerator(), c->itsSetup->opts.recipe, scf.SmearingkT);   // the restore armed its start at this kT
        return std::nullopt;
    });
    using O=Outcome<std::unique_ptr<MoleculeCalculation>, RestartRefusal>;
    return refused ? O::Fail(std::move(*refused)) : O::Ok(std::move(c));
}

Outcome<std::unique_ptr<StateView>, RestartRefusal>
MoleculeCalculation::ViewState(const std::string& path, std::shared_ptr<const MoleculeSetup> setup)
{
    std::unique_ptr<StateView> view;
    const RestoreSteps steps{.tag="[molecule view] ", .refusedTag="[molecule view]", .view=true, .read=ReadState,
                             .adopt=[&](const SavedState& s, std::string& why){ auto a=SizedBySavedState(setup, s, why); if (a) setup=std::move(a); return bool(a); }};
    auto refused=RestoreSkeleton(path, steps, [&](SavedState saved) -> std::optional<RestartRefusal>
    {
        std::unique_ptr<MoleculeCalculation> c(new MoleculeCalculation(BuildOnly{}, setup, setup->MakePoint(), nullptr));
        {
            qchem::report::Scope basis("basis");
            c->AdoptBasis(std::unique_ptr<BasisSet::Real_BS>(BuildBasis(c->itsSetup->opts, c->itsSetup->imposed, c->itsStructure, c->itsAoBasis)));
        }
        auto judged=c->JudgeView(saved);
        if (!judged) return judged.Error();
        std::vector<StateBlock> blocks=c->StateBlocks(false);
        auto D=CheckedBlockedDensity(saved, blocks);
        if (!D) return D.Error();
        // the saved D as the real blocks it is (CheckedBlockDensities refused a complex one with an imaginary part)
        std::unique_ptr<const qchem::ChargeDensity::rDM_CD> rho=c->DensityOn(*D);
        const auto* up  =qchem::ChargeDensity::ChannelOf(rho.get(), Spin::Up);
        const auto* down=qchem::ChargeDensity::ChannelOf(rho.get(), Spin::Down);
        if (!up || !down) up=down=nullptr;   // an unpolarized state resolves no channel: m is the zero field
        view=std::make_unique<StateView>(std::move(c), std::move(saved), judged.TakeValue(), std::move(blocks), std::move(rho), up, down);
        return std::nullopt;
    });
    using O=Outcome<std::unique_ptr<StateView>, RestartRefusal>;
    return refused ? O::Fail(std::move(*refused)) : O::Ok(std::move(view));
}

//====================================================================================================
//  THE MOLECULAR SESSION (doc/CalcNetworkReview.md §7, step 8)
//====================================================================================================
MoleculeSession::MoleculeSession(std::shared_ptr<const MoleculeSetup> setup, const SCFParams& scf, MoleculeCalculation::Observer onIteration,
                                 CarryRule carry)
    : tBOSurface(std::make_unique<MoleculeGeometryModel>(std::move(setup), carry), {SCFStage{.params=scf}}, std::move(onIteration))
{}

double                 MoleculeCalculation::Energy()      const {return Iterator()->GetEnergy().GetTotalEnergy();}
qchem::EnergyBreakdown MoleculeCalculation::EnergyTerms() const {return Iterator()->GetEnergy();}

const MoleculeCalculation::df_t& MoleculeCalculation::HOMO() const
{
    assert(!itsOccupied.empty());
    return *itsOccupied.back().second;
}

const std::vector<MoleculeCalculation::Level>& MoleculeCalculation::GetLevels() const {return itsLevels;}

const MoleculeCalculation::df_t& MoleculeCalculation::Orbital(size_t i) const
{
    assert(i < itsOccupied.size());
    return *itsOccupied[i].second;
}

size_t MoleculeCalculation::NumOccupied() const {return itsOccupied.size();}

const MoleculeCalculation::orbitals_t* MoleculeCalculation::Orbitals(const Irrep& qns) const
{
    return Iterator()->GetWaveFunction()->GetOrbitals(qns);
}

bool   MoleculeCalculation::IsConverged()    const {return Iterator()->Converged();}

} // namespace qchem
