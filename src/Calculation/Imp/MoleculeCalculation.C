// File: Calculation/Imp/MoleculeCalculation.C  Implementation of the qchem::MoleculeCalculation facade.
module;
#include <cassert>
module qchem.MoleculeCalculation;
import qchem.GDMEnergyFloorPolicy;   // policy GDMEnergyFloor: the row a stage files when its line search reached E's floor
import std.compat;
import qchem.Json;   // nlohmann::json, from its ONE owner (Common/Json.C)

import qchem.BasisSet.Gaussian.Point.Factory;             // BasisSet::Gaussian::Factory
import qchem.BasisSet.Gaussian.Point.BasisFiles;          // BasisFileChecksum: a stated basis file's identity (report, fingerprint)
import qchem.BasisSet.Conditioning;                  // ReportConditioning
import qchem.BasisSet.Gaussian.PG_Cart.SymmetryAdapt;   // PG::SymmetryAdapt (the SALC builder)
import qchem.ElectronConfiguration.Molecule;        // Molecule_EC (global aufbau)
import qchem.SCFAccelerator.Factory;                // SCFAccelerators::Type, Factory
import qchem.WaveFunction;                           // WaveFunction (GetChargeDensity/GetOrbitals/GetQNs)
import qchem.Orbitals;                               // Orbital, Orbitals
import qchem.Reporting;                              // report:: run sink + the scf-section writer
import qchem.SCFRecipeReport;                        // ReportSCFRecipe: the `scf` header every facade files (V-FACADE-PARITY)
import qchem.SCFRecipe;                              // ReportRecipe: the recipe policy's row
import qchem.DegenerateFillReport;                   // the `choose` row for a kT = 0 fill that shared a degenerate level
import qchem.BasisSet.Orbital_1E_IBS;                // Real_OIBS -- the per-irrep blocks a carry is re-homed onto
import qchem.CompositeCD;                            // tComposite_CD (the carried density's shape)
import qchem.ChargeDensity.Factory;                  // IrrepCD_Factory
import qchem.Symmetry.Molecule.PointGroup;           // DetectPointGroup (a session step must keep the SALC group)
import qchem.Hamiltonian.Factory;
import qchem.Response;          // MakeReference, MakeOrbitalFrame, MakeDipoleProbe
import qchem.Response.Solver;   // LinearResponse
import qchem.BasisSet.AoLMultipletSource;   // MeshAudit: the largest element named by atom, shell and l
import qchem.BeckeMeshClimb;           // ClimbBeckeMesh: the mesh pilot's climb at a fixed D (qchem.Climb's Becke client)
import qchem.LASolver.Blocked;         // Blocked_LASolver, OrthoChoice: the run's frames on its basis, from one choice
import qchem.Policy;                   // policy::Report: the pilot's decision files itself
import qchem.ERI4MemoryPolicy;         // policy::ERI4Memory: the ERI4 RAM cap at setup (S6)
import qchem.PartitionPolicy;          // PartitionForcesRefusal: Laqua's kink refuses forces
import qchem.AuditFootprint;           // QueryAvailableMemory: the Coulomb-fit check's table budget

namespace qchem
{

namespace PG = ::qchem::BasisSet::Gaussian::PG_Cart;
using SCFIter = qchem::SCFIterator::tSCFIterator<double>;   // the plain trace layout (TraceColumns unstated, V1.27)

namespace {
//! THE MOLECULAR RUN'S ORTHO CHOICE (Auto: no molecular deck key states one), stated once: the run's frames (\c itsFrames) are built on
//! it, and every wave function and the mesh audit solve on them (user ruling Q4 2026-12-14: the calculation builds the run's solver and
//! owns it).  The mesh audit used plain Cholesky until 2026-12-14, another frame than the SCF's wherever Auto drops a near-null mode.
OrthoChoice MoleculeOrtho() {return {.ortho=Auto};}
} //anon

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
// \a ao receives the SALC run's raw basis (shared with the adapted one), whose shells identify a saved state; null without symmetry.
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
    return PG::SymmetryAdapt(rawShared, *st, opts.symmetryTol);
}

// Build the molecular electron configuration from the setup's spin channels (MoleculeSetup::Resolve, the rule every structure shares).
// An unstated multiplicity is the minimal-spin default through Molecule_EC(Ne) (closed-shell singlet for even Ne, doublet for odd).
static Molecule_EC* MakeMoleculeEC(const MoleculeSetup& setup)
{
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
        c.reset(new MoleculeCalculation(BuildOnly{}, std::move(setup), std::move(point), nullptr, std::move(onIteration)));
        c->BuildGraph();
    }
    catch (const policy::Refused& r) { return Outcome<std::unique_ptr<MoleculeCalculation>, BuildRefusal>::Fail(BuildRefusal{r.Name(), r.what()}); }   // its policy row is filed
    c->itsPrepared=true;
    return Outcome<std::unique_ptr<MoleculeCalculation>, BuildRefusal>::Ok(std::move(c));
}

MoleculeCalculation::MoleculeCalculation(BuildOnly, std::shared_ptr<const MoleculeSetup> setup, MoleculeSetup::Point point,
                         std::unique_ptr<const Carry> carry, Observer onIteration, bool geometryPoint)
    : itsGeometryPoint(geometryPoint)
    , itsCarry(std::move(carry))
    , itsSetup(std::move(setup))
    // A pseudopotential run works on the VALENCE ions (Z-Zion charge) so the electron count is the valence count -- the
    // structure the basis and the EC both read.
    , itsStructure(std::move(point.structure))
    , itsMeshMaker(std::move(point.meshMaker))
    , itsMeshSymmetry(std::move(point.meshSymmetry))
    , itsObserver(std::move(onIteration))
{
    itsEC    = MakeMoleculeEC(*itsSetup);
    itsAccelType = itsSetup->accelerator;   // until a schedule stage admits its own
    // The basis is NOT built here: BuildGraph builds it INSIDE an open run report's "basis" scope, so a basis with something
    // to announce does so as it is constructed (V1.14).
}

MoleculeCalculation::~MoleculeCalculation()
{
    delete itsScf;     // FIRST: the iterator references itsHam/itsAccel, which are freed after this body (R2.22)
    delete itsBasis;
    delete itsEC;
}

// THE GRAPH, built inside the caller's open report run (if any: with none, every report write is a no-op).
void MoleculeCalculation::BuildGraph()
{
    namespace rpt = qchem::report;
    rpt::Timed timed("setup: molecule graph build (basis, Hamiltonian, iterator; residue)");   // the cost census: the builds it calls nest
    const RunOptions& opts=itsSetup->opts;
    // The setup's accelerator block resolved over the molecular defaults: the TYPED door, as the solid's (V-FACADE-PARITY P0b-1).
    // The facade sets the context, the accelerator files what it was built with (THE RUN REPORT): one `accelerators` row per
    // accelerator built in this run (a solid rebuilds one per stage), its Ladder rungs one level further in.
    qchem::SCFAccelerators::AcceleratorParams params = itsSetup->accParams;
    if (itsStartOnGDM) { params.ladderStartOnGDM=true; itsStartOnGDM=false; }   // the restored stage only (PrepareRestart)
    qchem::SCFAccelerators::SCFAccelerator* accel=nullptr;
    { rpt::Row built("accelerators"); accel = qchem::SCFAccelerators::Factory(itsAccelType, params); }   // the setup's, or the stage's (EnterStage)
    const auto seed = itsSetup->opts.seed;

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
        if (!itsBasis) itsBasis = BuildBasis(opts, itsSetup->imposed, itsStructure, itsAoBasis);   // raw, or SALC-blocked if .symmetry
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
        for (auto b : itsBasis->Iterate<BasisSet::Real_IBS>()) blocks.push_back(b->GetNumFunctions());
        policy::ERI4Memory(blocks, opts.molecule.basis);
    }
    else if (opts.coulomb.route==qchem::Hamiltonian::HartreeRoute::Exact)   // a density model's exact J: its Direct tensor, a row on every use
    {
        std::vector<size_t> blocks;
        for (auto b : itsBasis->Iterate<BasisSet::Real_IBS>()) blocks.push_back(b->GetNumFunctions());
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
    decltype(itsHam.get()) ham=nullptr;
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
        rpt::Set("nFunctions", (long)itsBasis->GetNumFunctions());
        qchem::BasisSet::ReportConditioning(*itsBasis);
    }   // THE BASIS SECTION CLOSES HERE (D-REPORT-TREE-REVIEW B2): the seed the iterator builds next is the RUN's, not the basis's -- it
        // filed under basis ▸ seedDensity / seedHamiltonian, while the solid files it at the run's level, as here now.
    {
        // R2.22: the iterator no longer deletes what it is handed, so this facade adopts the pair.  Order is
        // deliberate -- the PREVIOUS iterator dies first, then the previous Hamiltonian/accelerator it pointed
        // at are freed by these resets, which is exactly when `delete itsScf` used to free them.
        delete itsScf; itsScf = nullptr;
        itsHam.reset(ham);
        if (!itsFrames)   // once per point: the run's solvers on its basis, lent to every wave function (ruling Q4; stage c1)
        {
            itsFrames=std::make_unique<const Blocked_LASolver>(itsBasis->GetOverlapSpectrum(), MoleculeOrtho());
            if (itsFrames->DroppedModes()>0) { qchem::report::Scope ortho("ortho"); itsFrames->ReportConditioning(); }   // conditioning, ONCE
        }
        itsAccel.reset(accel);
        if (itsCarry && itsCarry->moved) itsCarry=std::make_unique<const Carry>(CarryOntoThisBasis(*itsCarry));   // a session step
        SeededIterator(itsCarry && itsCarryExact);   // the exact-resume Pulay policy's first-stage bit
        // The seed's role, filed one level in; a carry is a RESTORE when PrepareRestart judged one (a session's moved carry files its
        // move there too: RestartedFrom is the carry's own summary).
        FileSeed(!itsCarry ? "Guess" : itsCarryExact ? "ExactResume" : "WorkingDensity", itsCarry && itsRestartedFrom.has_value());
        if (!itsCarry)
        {
            itsScf = new SCFIter(itsBasis, itsEC, itsHam.get(), itsAccel.get(), std::unique_ptr<qchem::WaveFunction::tSCFWaveFunction<double>>(qchem::WaveFunction::Factory(itsHam.get(), itsBasis, itsEC, itsAccel.get(), itsSetup->densityMaker, *itsFrames)), itsSetup->densityMaker,
                                 seed, itsStructure.get(), itsSetup->quadratureMesh, itsMeshMaker, itsSetup->seedKey,
                                 SeedSibling(itsStructure, itsSetup->pp, itsSetup->quadratureMesh, itsMeshMaker, itsBasis, itsNuclear));   // an HF SAD seed's sibling: the run's mesh and model
            // The fit's error BEFORE the SCF (warn and run): on D0, the seed's first matrix density (the iteration-0 Fock's fill).
            const auto D0=itsScf->GetWaveFunction()->GetChargeDensity();
            CheckCoulombFit(D0.get(), "seed");
        }
        else
        {
            // THE CARRY (a MoleculeSession step, or a restored state): the D, block for block, onto THIS point's basis -- a
            // WorkingDensity of the moved Hamiltonian, or an EXACT RESUME of a state saved by this very run, consumed here once.
            itsScf = new SCFIter(itsBasis, itsEC, itsHam.get(), itsAccel.get(), std::unique_ptr<qchem::WaveFunction::tSCFWaveFunction<double>>(qchem::WaveFunction::Factory(itsHam.get(), itsBasis, itsEC, itsAccel.get(), itsSetup->densityMaker, *itsFrames)),
                                 MakeCarriedDensity(*itsCarry).release(), itsStructure.get(),
                                 itsCarryExact ? qchem::SCFIterator::SeedRole::ExactResume
                                                                 : qchem::SCFIterator::SeedRole::WorkingDensity);
            itsGraphStart=std::move(itsCarry);   // kept until the graph iterates (EnterStage's rebuild from the same start)
            itsGraphStartExact=itsCarryExact;
            itsCarryExact=false;
        }
    }
    ReportBasisFunctions(itsScf->MakeBasisLabels());   // basis.functions, once, where the basis is built (D-USAGE-LABELS)
}

const Setup& MoleculeCalculation::GetSetup() const {return *itsSetup;}

void MoleculeCalculation::EnterStage(const SCFStage& stage, size_t index)
{
    AdmitStageRecipe(stage, itsSetup->opts, "molecule");
    RefuseGSpaceMixing(stage.params, "a molecule, schedule stage "+std::to_string(index));   // policy DensityMixerGSpace, per stage
    // THE STAGE'S ACCELERATOR (OOD "Per-stage accelerator on a molecule or an atom", 2026-12-04): Auto is the setup's; a stated one passes
    // the setup's own admission (Null, pin 32), so no stage runs a type nobody vetted.
    const SCFAccelerators::Type t = stage.accelerator==SCFAccelerators::Type::Auto ? itsSetup->accelerator
                                  : itsSetup->AdmitAccelerator(stage.accelerator, "qchem::MoleculeCalculation, schedule stage "+std::to_string(index));
    const SCFAccelerators::Type built=itsAccelType;
    itsAccelType=t;
    if (index==0 && !itsScf) return;   // nothing built yet: RunStage builds on t
    if (index==0 && itsPrepared)
    {
        if (t==built) return;   // the Prepare'd graph, from its start
        // Prepare built on another accelerator: rebuild on t from the SAME start (the seed, or the restored state, still unconsumed).
        itsCarry=std::move(itsGraphStart);
        itsCarryExact=itsGraphStartExact;
        itsStartOnGDM=itsCarryExact && stage.params.SmearingkT==0.0 && t==SCFAccelerators::Type::Ladder;
        itsPrepared=false;
        return;
    }
    itsCarry=std::make_unique<const Carry>(MakeCarry());   // the density reached, block for block onto the same basis
    itsCarryExact=false;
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
        DegenerateFillContext{.directMin = itsAccelType==SCFAccelerators::Type::GDM,
                              .fallback  = DescribeDeclinedFallback(ResolveMixing(asked, /*gSpace*/false, /*fockExtrapolates*/false, AutoMixingRecipe()))});
    {   // the "what recipe am I running" header; eps is consumed by the XC mesh wherever there is one (pin 31)
        rpt::Section scf("scf");
        // ONE HEADER, EVERY FACADE (D-REPORT-TREE-REVIEW B5): model, pol, nElectrons, as the atom and the solid file them.
        ReportSCFRecipe(params, NameOf(itsAccelType),
                        rpt::json{{"model", qchem::Hamiltonian::Name(*itsSetup->opts.model)}, {"pol", itsSetup->Polarized() ? "P" : "U"},
                                  {"nElectrons", itsSetup->Ne}});
        // THE RECIPE POLICY'S REPORT (qchem.SCFRecipe): a molecule's Auto / Insulator is its own column -- the stated accelerator (DIIS by
        // default) beside linear D-mixing (no G space), as before B5.
        const SCFStageKind kind = !itsRestartedFrom ? SCFStageKind::Cold : itsRestartedFrom->exact ? SCFStageKind::Restored : SCFStageKind::Carried;
        ReportRecipe(Tag(), itsSetup->opts.recipe, kind, itsAccelType, itsAccelType, ResolveMixing(params, /*gSpace*/false, /*fockExtrapolates*/false, AutoMixingRecipe()),
                     {}, "accelerator (Auto = DIIS)", "the molecular column: the accelerator + linear D-mixing");
        ReportAccuracy(itsSetup->opts.accuracy, !HasQuadratureMesh()           ? std::string(kNoAccuracyConsumerYet)
                                              : itsSetup->meshResolved ? std::string("the Becke XC mesh (sized by an earlier pilot)")
                                              : !(itsSetup->opts.accuracy.eps>0.0) ? std::string("the Becke XC mesh (stated, accuracy 0: taken as is, no pilot)")
                                              : itsSetup->meshStated   ? std::string("the Becke XC mesh (stated: audited, never raised)")
                                              :                          std::string("the Becke XC mesh (climbed at the converged density)"));
    }
    if (itsPrepared) itsPrepared=false;                       // Prepare built the graph (in its caller's run): reuse it, once
    else             BuildGraph();
    itsLastSmearing=params.SmearingFunction();
    AttachObserver();
    (void)itsScf->Iterate(ExactResumeMixing(params, itsScf->ResolveMixing(params, AutoMixingRecipe())));   // the outcome is the iterator's Converged(), minted below
    itsGraphStart.reset();   // the graph has iterated: no stage rebuilds from its start
    policy::ReportGDMEnergyFloor(itsScf->EnergyFloor());   // the line search's energy-floor switch, if this stage reached it
    itsIterations=itsScf->GetIterationCount();
    RebuildSampling();
    // The pilot builds a fresh iterator per raised mesh, so its re-convergences are counted here (OpenWork row, the atom's twin 00dcde5b0).
    const size_t pilotBefore=itsPilotCost.reconvergeIterations;
    // Accuracy 0 runs no pilot (policy MolecularMeshAtAccuracy0, MoleculeSetup): the mesh is stated and there is no eps to audit against.
    const bool aPilotSizesThisMesh = HasQuadratureMesh() && !itsSetup->meshResolved && itsSetup->opts.accuracy.eps>0.0;
    if (!itsPiloted && aPilotSizesThisMesh && itsScf->Converged()) PilotMesh(params);
    const size_t pilotIterations=itsPilotCost.reconvergeIterations-pilotBefore;
    itsIterations+=pilotIterations;
    if (!itsFitConfirmed && itsScf->Converged()) { itsFitConfirmed=true; CheckCoulombFit(itsDensity.get(), "converged"); }   // the seed's estimate, confirmed

    // (No end-of-run cache snapshot since S6: each owner-held table reported its own bytes under `cache` where it was filled.)

    ReportResult(Tag(), itsScf->Converged(), itsIterations, itsDensity->GetTotalCharge(), itsScf->GetEnergy(), LastRow(),
                 itsSetup->opts.accuracy.Target(Consumes(), itsStructure->GetNumAtoms()), pilotIterations);
    ReportBasisUsage();   // scf.basisUsage: usage + its history (CleanCode D-EMITAT-LOOP)
    return true;
}

std::optional<SCFFailure> MoleculeCalculation::MakeFailure() const
{
    if (itsScf->Converged()) return std::nullopt;
    SCFFailure f;   // the molecular facade's detectors: the iterator's own refusal, else a run out of iterations
    const bool refused=!itsScf->UnphysicalStop().empty();
    f.why        = refused ? SCFFailure::Why::UnphysicalEnergy : SCFFailure::Why::NotConverged;
    f.iterations = itsIterations;
    f.lastEnergy = itsScf->GetEnergy().GetTotalEnergy();
    f.details    = refused ? itsScf->UnphysicalStop() : "the SCF did not converge in "+std::to_string(f.iterations)+" iterations";
    if (!refused) f.details += LastIterateGates();
    return f;
}

EnergyBreakdown MoleculeCalculation::ProofEnergyTerms() const {return itsScf->GetEnergy();}
double          MoleculeCalculation::ProofCharge()      const {assert(itsDensity); return itsDensity->GetTotalCharge();}
size_t          MoleculeCalculation::ProofIterations()  const {return itsIterations;}
const ChargeDensity::tDM_CD<double>& MoleculeCalculation::ProofDensity() const {assert(itsDensity); return *itsDensity;}
const DifferentiableFunction<double>& MoleculeCalculation::ProofSpinDensity() const
{
    assert(itsSpinDensity);
    return AsDifferentiable(*itsSpinDensity, "MoleculeCalculation::ProofSpinDensity");
}

// The linear response of the converged state: Reference (R0, orbital basis) + frame (AO <-> MO) + the
// Hamiltonian's kernel + the dipole probe, solved together by GMRES (qcResponse).  The facade is the one place
// that owns all four ingredients, which is why the entry point is here.
Outcome<rmat_t,Response::ResponseFailure> MoleculeCalculation::StaticPolarizability(const qcMesh::MeshParams& dipoleMesh,
                                                                            const KrylovParams& krylov) const
{
    const auto* wf=itsScf ? itsScf->GetWaveFunction() : nullptr;
    if (!wf) throw std::logic_error("MoleculeCalculation::StaticPolarizability: no converged wave function");
    // Integer occupations (the molecular aufbau fills across irreps, per spin channel).  The eigenvalue noise is
    // not measured by this facade yet: NaN says so, and E1 then gates on the gap's sign only.
    const Response::Reference ref=Response::MakeReference(*wf, OccupationConfig{}, {.acrossK=true, .acrossSpin=false},
                                                          std::numeric_limits<double>::quiet_NaN());
    const Response::OrbitalFrame<double> frame=Response::MakeOrbitalFrame(ref, *wf, itsBasis->GetOverlap());
    const auto kernel=itsHam->MakeResponseKernel(itsBasis, itsDensity.get());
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
    const auto* wf = itsScf->GetWaveFunction();
    itsDensity = wf->GetChargeDensity();               // it BUILDS the density and hands ownership over

    itsOccupied.clear();
    for (const Irrep& irr : wf->GetQNs())
        for (const auto* o : wf->GetOrbitals(irr)->Iterate())   // Iterate() yields const Orbital*
            if (o->IsOccupied())
            {
                // An Orbital IS a DifferentiableFunction<double> (cast between abstract faces, per CLAUDE.md).
                const auto* phi = dynamic_cast<const df_t*>(o);
                assert(phi);
                itsOccupied.push_back({o->GetEigenEnergy(), phi});
            }
    std::sort(itsOccupied.begin(), itsOccupied.end(),
              [](const occ_t& a, const occ_t& b){ return a.first < b.first; });   // ascending energy

    itsLevels.clear();
    for (const auto& lo : WalkLevels())   // the neutral walk: this list's index i is MakeLevels' index i
    {
        const auto* phi = dynamic_cast<const df_t*>(lo.orbital);   // abstract -> abstract, as above
        if (!phi) throw std::logic_error("qchem::MoleculeCalculation: an orbital is not a scalar field");
        Level L; static_cast<Calculation::Level&>(L)=lo.level; L.phi=phi;
        itsLevels.push_back(std::move(L));
    }

    if (wf->GetSpinGroup()==SpinGroup::Polarized)
        itsSpinDensity = wf->GetSpinDensity();
    else
        itsSpinDensity = std::make_unique<ZeroField>();   // m == 0 under imposed SU(2): a field, not an absence
}

void MoleculeCalculation::OnIteration(Observer obs) {itsObserver = std::move(obs);}

tBlockedMatrix<double> MoleculeCalculation::BlockDensities(bool energyWeighted) const
{
    const auto* wf = itsScf ? itsScf->GetWaveFunction() : nullptr;
    if (!wf) throw std::logic_error("qchem::MoleculeCalculation: no wave function yet (a block density needs a Converge)");
    tBlockedMatrix<double> out;
    for (Spin s : SpinIrreps(StateSpin()))
        for (auto ibs : itsBasis->Iterate<BasisSet::Real_OIBS>())
        {
            const size_t n=ibs->GetNumFunctions();
            const auto* os=dynamic_cast<const qchem::Orbitals::TOrbitals<double>*>(wf->GetOrbitals(ibs->GetIrrep(s)));
            if (!os) throw std::logic_error("qchem::MoleculeCalculation: a block's orbitals are not real");
            hmat_t<double> D(n);
            for (size_t a=0;a<n;a++) for (size_t b=a;b<n;b++) D(a,b)=0.0;
            for (const auto* o : os->Iterate<qchem::Orbitals::TOrbital<double>>())
            {
                const double f=o->GetOccupation()*(energyWeighted ? o->GetEigenEnergy() : 1.0);
                if (o->GetOccupation()==0.0) continue;
                const auto& v=o->GetCoeff();
                for (size_t a=0;a<n;a++) for (size_t b=a;b<n;b++) D(a,b)+=f*v[a]*v[b];
            }
            out[ibs->GetIrrep(s)]=std::move(D);
        }
    return out;
}

MoleculeCalculation::Carry MoleculeCalculation::MakeCarry() const {return Carry{BlockDensities(false)};}
MoleculeCalculation::Carry MoleculeCalculation::MakeMovedCarry(double displacement) const
{
    return Carry{.D={}, .moved=SnapshotState(StateBlocks(true), StateKind()), .displacement=displacement};
}

MoleculeCalculation::Carry MoleculeCalculation::CarryOntoThisBasis(const Carry& carry)
{
    assert(carry.moved);
    SavedState st=*carry.moved;
    const std::vector<StateBlock> now=StateBlocks(false);
    CarryToMovedAtoms(st, now);   // the AO coefficients follow their atoms (the shared carry; its declaration has the measurement)
    auto D=CheckedBlockedDensity(st, now);
    // Both points come from ONE setup (same recipe, same blocks), so a refusal here is a broken invariant, not a caller's choice.
    if (!D) throw std::logic_error("qchem::MoleculeCalculation: a session step's carry does not fit the next point: "+D.Error().details);
    Carry out;
    out.D=D->AllReal();
    std::ostringstream moved;
    moved<<"structure.positions: the atoms moved by up to "<<std::setprecision(6)<<carry.displacement<<" bohr from the previous point";
    itsRestartedFrom=RestartSummary{.path="(previous geometry point)", .exact=false, .warm={moved.str()},
                                    .maxDisplacement=carry.displacement, .electrons=Electrons(st, now)};
    report::FormatGuard keep(std::cout);
    std::cout<<"[molecule session] the previous point's density is carried as AO coefficients (atoms moved up to "
             <<std::setprecision(6)<<carry.displacement<<" bohr): "<<std::setprecision(12)<<itsRestartedFrom->electrons
             <<" electrons on this basis"<<std::endl;
    return out;
}
tBlockedMatrix<double> MoleculeCalculation::MakeEnergyWeightedDensity() const {return BlockDensities(true);}

std::vector<std::string> MoleculeCalculation::MissingGradients() const
{
    if (!itsHam) throw std::logic_error("MoleculeCalculation::MissingGradients: no Hamiltonian yet (BuildGraph builds it)");
    std::vector<std::string> missing=itsHam->MissingGradients(itsBasis, itsStructure.get());
    if (auto why=policy::PartitionForcesRefusal(itsSetup->quadratureMesh)) missing.push_back(*why);   // the mesh's, not a term's
    return missing;
}

rvec3vec_t MoleculeCalculation::MakeForces() const
{
    if (!itsScf || !itsHam) throw std::logic_error("MoleculeCalculation::MakeForces: no converged point yet");
    const auto D=MakeCarriedDensity(MakeCarry());
    const auto W=MakeCarriedDensity(Carry{MakeEnergyWeightedDensity()});
    return itsHam->RefreshFor(itsBasis, D.get()).Forces(W.get(), itsStructure.get());
}

std::unique_ptr<qchem::ChargeDensity::rDM_CD> MoleculeCalculation::MakeCarriedDensity(const Carry& carry) const
{
    using namespace qchem::ChargeDensity;
    auto cd=std::make_unique<tComposite_CD<double>>(itsBasis->GetImposition() ? itsBasis->GetImposition()->DensityGroup() : nullptr);
    size_t b=0;
    for (Spin s : SpinIrreps(StateSpin()))
        for (auto ibs : itsBasis->Iterate<BasisSet::Real_OIBS>())
        {
            const Irrep irr=ibs->GetIrrep(s);
            if (!carry.D.Has(irr) || carry.D[irr].rows()!=ibs->GetNumFunctions())
                throw std::logic_error("qchem::MoleculeCalculation: the carried density has no block for irrep "+irr.Label()+" of this point's basis");
            cd->Insert(itsSetup->densityMaker.Make<double>(carry.D[irr].Ref(), ibs, itsBasis->GetOverlap().Of<double>()[SpatialIrrep(ibs->GetSymt())], irr), irr);
            ++b;
        }
    if (b!=carry.D.size())
        throw std::logic_error("qchem::MoleculeCalculation: the carried density has more blocks than this point's basis");
    return cd;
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
    const auto* wf = itsScf ? itsScf->GetWaveFunction() : nullptr;
    if (!wf || !itsDensity) throw std::logic_error(std::string("qchem::MoleculeCalculation: ")+title+" before a converged density (the audit runs at a fixed D)");
    const RunOptions& opts=itsSetup->opts;
    const qchem::ChargeDensity::rDM_CD* d=itsDensity.get();
    const tBlockedMatrix<double> D=BlockDensities(false);
    GridAuditResult R;
    std::vector<std::vector<Symmetry::Molecule::AoLMultiplet>> lMultipletsOf;   // per basis block: its AO shells, empty for a SALC block
    R.reference = referenceName;
    {
        // A REFERENCE RUN: the reference Hamiltonian files its meshes and fit bases as it builds and first evaluates; a nested run keeps
        // them out of this run's `hamiltonian` section, and inside it they file under its own `hamiltonian` (D-REPORT-TREE-REVIEW B1).
        // RAII: an exception mid-audit must not leave the report nested.
        rpt::SubRun run(std::string(title)+" reference ("+R.reference+")", by,
                        {{"reference", R.reference}});
        rpt::Scope hamiltonian("hamiltonian");
        std::unique_ptr<qchem::Hamiltonian::rHamiltonian> hamRef(MakeHamiltonianOn(reference, symmetry));
        itsHam->RefreshForDensity(itsBasis, d);
        hamRef->RefreshForDensity(itsBasis, d);
        const std::vector<qchem::Hamiltonian::TermEnergy> eRun=itsHam->MakeTermEnergies(d), eRef=hamRef->MakeTermEnergies(d);
        if (eRun.size()!=eRef.size()) throw std::logic_error("MeshAudit: the reference Hamiltonian has a different term list");
        for (size_t t=0;t<eRun.size();t++)
        {
            // Matched by the ENERGY ENTRIES, not the label: a mesh term's description states its own point count, which is what differs.
            if (eRun[t].entries!=eRef[t].entries)
                throw std::logic_error("MeshAudit: term "+std::to_string(t)+" reports '"+eRun[t].entries+"' here, '"+eRef[t].entries+"' on the reference");
            R.terms.push_back({eRun[t].label, eRun[t].entries, 0.0, eRun[t].E-eRef[t].E, eRun[t].E});
            R.ΔE+=eRun[t].E-eRef[t].E;
        }
        // The run's frames, one per spatial block, both spins on it: the solvers the SCF's wave function solved on (ruling Q4; stage c1).
        if (!itsFrames) throw std::logic_error("MeshAudit: no run frames (the audit runs after a Converge)");
        const Blocked_LASolver& frames=*itsFrames;
        for (Spin s : SpinIrreps(StateSpin()))
        {
            size_t block=0;
            for (auto ibs : itsBasis->Iterate<BasisSet::Real_OIBS>())
            {
                const LASolver<double>& frame=frames.Of<double>(SpatialIrrep(ibs->GetSymt()));
                const std::string spin = s==Spin::Up ? "up" : s==Spin::Down ? "down" : "none";
                FoldΔH(itsHam->MakeTermMatrices(ibs,s,d), hamRef->MakeTermMatrices(ibs,s,d), D[ibs->GetIrrep(s)].Ref(), 1.0, frame, spin, block, R.terms);
                if (lMultipletsOf.size()<=block)   // a block's shells, once (the spin channels share the blocks); a SALC block is not an AO block
                {
                    const auto* src=dynamic_cast<const BasisSet::AoLMultipletSource*>(ibs);
                    lMultipletsOf.push_back(src && !itsSetup->imposed ? src->GetAoLMultiplets() : std::vector<Symmetry::Molecule::AoLMultiplet>{});
                }
                ++block;
            }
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
    const auto* wf = itsScf ? itsScf->GetWaveFunction() : nullptr;
    if (!wf || !itsDensity) throw std::logic_error("qchem::MoleculeCalculation::CoulombAudit before a converged density (the audit runs at a fixed D)");
    // An HF run sizes no mesh, so its references are the mesh-free routes: the exact J, or a Gaussian fit (RI-J HF).
    const bool referenceOnMesh=reference.route==H::HartreeRoute::Fit && !H::UsesCoulombFitBasis(reference);
    if (!HasQuadratureMesh() && referenceOnMesh)
        throw std::invalid_argument("qchem::MoleculeCalculation::CoulombAudit: a Hartree-Fock run sizes no mesh, so its reference is the exact J "
                                    "(coulomb.route Exact) or a Gaussian fit (coulomb.fit Auxiliary + auxBasis)");
    if (const auto a=H::AdmitCoulomb(*itsStructure, reference, itsSetup->quadratureMesh, itsSetup->opts.vxcFit); !a)
        throw std::invalid_argument("qchem::MoleculeCalculation::CoulombAudit: the reference route is refused -- "+a.Error());
    if (H::UsesCoulombFitBasis(reference) && reference.auxBasis.empty())
        throw std::invalid_argument("qchem::MoleculeCalculation::CoulombAudit: a Gaussian-fit reference must state its auxBasis (no policy names it here)");
    const qchem::ChargeDensity::rDM_CD* d=itsDensity.get();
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
        itsHam->RefreshForDensity(itsBasis, d);
        ref->RefreshForDensity(itsBasis, d);
        const EnergyBreakdown eRun=itsHam->GetTotalEnergy(d), eRef=ref->GetTotalEnergy(d);
        // Only the Hartree may differ: the reference is the run's Hamiltonian with one route changed.  A difference anywhere else is a wiring defect.
        for (const auto& [name,term] : eRun.Terms()) if (name!="Eee" && std::fabs(eRun[name]-eRef[name])>1e-10)
            throw std::logic_error("CoulombAudit: the reference's "+name+" differs from the run's by "+std::to_string(eRun[name]-eRef[name])
                                   +" Ha at the same D -- only the Hartree term may change");
        R.EH_run=eRun["Eee"]; R.EH_ref=eRef["Eee"]; R.ΔE_H=R.EH_run-R.EH_ref;
        for (Spin s : SpinIrreps(StateSpin()))
            for (auto ibs : itsBasis->Iterate<BasisSet::Real_OIBS>())
            {
                const hmat_t<double> Fr=itsHam->MakeMatrix(ibs,s,d,itsBasis), Ff=ref->MakeMatrix(ibs,s,d,itsBasis);
                for (size_t r=0;r<Fr.rows();r++) for (size_t c=r;c<Fr.columns();c++) R.maxAbsΔJ=std::max(R.maxAbsΔJ, std::fabs(Fr(r,c)-Ff(r,c)));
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
            return qchem::Hamiltonian::Factory(opts.spin, itsStructure, *itsSetup->pp, mesh, *itsMeshMaker, sym, itsBasis, fit, {opts.vxcFit, opts.xcRho},
                                               coulomb, xc, std::move(share));
        }
        return qchem::Hamiltonian::Factory(*opts.model, opts.spin, itsStructure, *itsSetup->pp, mesh, *itsMeshMaker, sym, itsBasis, fit, opts.xalpha,
                                           {opts.vxcFit, opts.xcRho}, coulomb, std::move(share));   // HF, or a DFT model's functional
    }
    if (opts.exactExchange)   // a hybrid: the DFT model's functional with its exact-exchange fraction (policy Hybrid admitted only DFT models)
    {
        qchem::Hamiltonian::XCFunctional xc=qchem::Hamiltonian::ModelToXC(*opts.model, opts.xalpha);
        xc.exactExchange=*opts.exactExchange;
        return qchem::Hamiltonian::Factory(opts.spin, itsStructure, xc, mesh, *itsMeshMaker, sym, itsBasis, fit, {opts.vxcFit, opts.xcRho}, coulomb,
                                           std::move(share), itsNuclear);
    }
    return qchem::Hamiltonian::Factory(*opts.model, opts.spin, itsStructure, mesh, *itsMeshMaker, sym, itsBasis, fit, opts.xalpha,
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
    const size_t nAtoms=itsStructure->GetNumAtoms(), nFun=itsBasis->GetNumFunctions();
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
    double Jfit=0.0, Jdelta=0.0;
    {
        // A REFERENCE RUN: the delta reference's mesh and term reports go to a nested run, under its own `hamiltonian` (B1), so this
        // run's `hamiltonian` keeps describing what it USED.
        rpt::SubRun run("coulomb fit check "+when, "coulombFitCheck", {{"when", when}, {"reference", "delta"}});
        rpt::Scope hamiltonian("hamiltonian");
        auto eee=[&](const H::rHamiltonian& h)
        {
            double E=0.0; bool found=false;
            for (const auto& te : h.MakeTermEnergies(d)) if (te.entries=="Eee") { E+=te.E; found=true; }
            if (!found) throw std::logic_error("MoleculeCalculation::CheckCoulombFit: a density model's Hamiltonian reports no Hartree (Eee) term");
            return E;
        };
        H::CoulombRoute deltaRoute=opts.coulomb; deltaRoute.fit=H::CoulombFit::Delta; deltaRoute.auxBasis.clear();
        deltaRoute.metric=H::CoulombMetric::Auto; deltaRoute.constraint=H::ChargeConstraint::Auto;   // the Gaussian fit's axes (V-FIT-AXES) are not the δ route's
        const H::CoulombFitSlot<double> none;   // the delta route reads no fit basis
        const std::unique_ptr<H::rHamiltonian> ref(MakeHamiltonianOn(itsSetup->quadratureMesh, deltaRoute, none, nullptr, itsXCShare));   // the run's mesh + Φ
        ref->RefreshForDensity(itsBasis, d);
        Jdelta=eee(*ref);
        itsHam->RefreshForDensity(itsBasis, d);   // a read of the run's own Hartree at d (every iteration refreshes it again)
        Jfit=eee(*itsHam);
    }
    const double wall=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
    const double residual=Jdelta-Jfit;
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

void MoleculeCalculation::AttachObserver()
{
    ForgetLastRow();   // the base keeps the last row (a failure states its gates); the caller's observer is read at each row
    itsScf->SetObserver(KeepingLastRow([this](const qchem::SCFIterator::IterationRow& row){ if (itsObserver) itsObserver(row); }));
    itsScf->SetBoundaryHook(RunControlHook());   // run control (qchem.RunControl): stop / save / threads at each iteration's end
}

namespace
{
std::string MeshName(const qcMesh::MeshParams& m)
{
    return "("+std::to_string(m.nRadial)+", "+std::to_string(m.angularDegree)+(m.angular==qcMesh::AngularKind::GaussLegendre ? " GL" : "")+")";
}
//! Does the Hartree term's error FALL as the mesh rises, so a climb can size it?  The δ-ρ direct sum's does not: a Becke mesh is a poor rule
//! for the singular kernel near each point, and its J error sits at about 1e-2 on every rung tried (TeF₆: no better at 80 radial points than
//! at 50; Fitting/Internal/DirectSumCoulomb.C).  Chasing it raised water to the ladder's top at O(N²) per reference and per re-convergence
//! iteration (lane B, 2026-11-08: M_DFT.WaterLDA_DeltaCoulomb_Long ran ~10 h where its entry rung takes 196 s).  Every other route's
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
        // Each rung sampled ONCE at this D: every term's energy and every (term, channel) block, keyed by the rung's spelling.
        struct Probe { std::vector<double> E; std::vector<bool> climbed; std::vector<std::vector<hmat_t<double>>> H; };   // H[term][channel]
        const qchem::ChargeDensity::rDM_CD* d=itsDensity.get();
        std::map<std::string, Probe> probes;
        auto sample=[&](const qchem::Hamiltonian::rHamiltonian& h)
        {
            rpt::Timed timed("scf: mesh pilot sample (each term's energy and matrices on a rung)");   // the cost census: its term buckets nest
            Probe p;
            for (const auto& te : h.MakeTermEnergies(d)) { p.E.push_back(te.E); p.climbed.push_back(climbHartree || te.entries!="Eee"); }
            p.H.resize(p.E.size());
            for (Spin s : SpinIrreps(StateSpin()))
                for (auto ibs : itsBasis->Iterate<BasisSet::Real_OIBS>())
                {
                    auto blocks=h.MakeTermMatrices(ibs, s, d);
                    if (blocks.size()!=p.E.size()) throw std::logic_error("MoleculeCalculation::PilotMesh: a block's term list differs from the energies'");
                    for (size_t t=0;t<blocks.size();t++) p.H[t].push_back(std::move(blocks[t]));
                }
            return p;
        };
        itsHam->RefreshForDensity(itsBasis, d);
        probes.emplace(MeshName(itsSetup->quadratureMesh), sample(*itsHam));
        auto probe=[&](const qcMesh::MeshParams& m) -> const Probe&
        {
            if (auto it=probes.find(MeshName(m)); it!=probes.end()) return it->second;
            // A REFERENCE RUN: its own mesh and fit reports go to a nested run, under its own `hamiltonian` (B1), so this run's
            // `hamiltonian` keeps describing what it USED.
            rpt::Timed timed("scf: mesh pilot reference build (a Hamiltonian on a candidate rung, refreshed)");   // the census: mesh + terms nest
            rpt::SubRun run("mesh pilot reference "+MeshName(m), "gridPilot", {{"mesh", MeshName(m)}});
            rpt::Scope hamiltonian("hamiltonian");
            const std::unique_ptr<qchem::Hamiltonian::rHamiltonian> h(MakeHamiltonianOn(m));
            h->RefreshForDensity(itsBasis, d);
            ++itsPilotCost.referencesBuilt;
            return probes.emplace(MeshName(m), sample(*h)).first->second;   // std::map: references stay valid across later inserts
        };
        // The roundoff of a rung's sums (SumRoundoff): its point count bounded ABOVE by atoms x radial x (L+1)^2 (a Lebedev or
        // Gauss-Legendre product rule of degree L has fewer than (L+1)^2 directions), the scale the largest element (or term energy) the mesh
        // MOVED: a mesh-free value (the kinetic, an analytic Een) is bit-equal on both rungs and is no mesh sum (Rb's Een, 7e3 Ha, would set it).
        const double nAtoms=itsStructure->GetNumAtoms();
        auto pointsAtMost=[&](const qcMesh::MeshParams& m){return nAtoms*m.nRadial*double(m.angularDegree+1)*double(m.angularDegree+1);};
        const BeckeMeshDistance distance=[&](const qcMesh::MeshParams& a, const qcMesh::MeshParams& b) -> Outcome<ClimbDifference, ClimbRefusal>
        {
            const Probe& pa=probe(a);
            const Probe& pb=probe(b);
            if (pa.E.size()!=pb.E.size()) throw std::logic_error("MoleculeCalculation::PilotMesh: two meshes hand back different term lists");
            double worst=0.0, scale=0.0;
            for (size_t t=0;t<pa.E.size();t++)
            {
                if (!pa.climbed[t]) continue;   // a Hartree the mesh cannot size (HartreeConvergesWithMesh)
                if (onE)
                {
                    worst=std::max(worst, std::fabs(pa.E[t]-pb.E[t]));
                    if (pa.E[t]!=pb.E[t]) scale=std::max({scale, std::fabs(pa.E[t]), std::fabs(pb.E[t])});
                    continue;
                }
                for (size_t k=0;k<pa.H[t].size();k++)
                {
                    const auto& x=pa.H[t][k]; const auto& y=pb.H[t][k];
                    for (size_t r=0;r<x.rows();r++) for (size_t q=r;q<x.columns();q++)
                    {
                        worst=std::max(worst, std::fabs(x(r,q)-y(r,q)));
                        if (x(r,q)!=y(r,q)) scale=std::max({scale, std::fabs(x(r,q)), std::fabs(y(r,q))});
                    }
                }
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
                     <<(step.carried ? " [carried from the previous round's D: " : step.beyond ? " [one rung past: d2 " : "");
            if (step.carried)
            {
                if (step.beyond)
                {
                    std::cout<<"d2 "<<step.beyondDelivered<<" against "<<MeshName(M(*step.beyond));
                    for (const auto& f : step.further) std::cout<<", further "<<f.delivered<<" against "<<MeshName(M(f.rung));
                }
                else             std::cout<<"the difference below "<<step.below;
                if (step.beyondAtRoundoff) std::cout<<", at its roundoff: estimate d1 + d2]";
                else                       std::cout<<", r = d2/d1 re-formed with this d1 "<<step.ratio<<"]";
            }
            else if (step.beyond)
            {
                std::cout<<step.beyondDelivered<<" against "<<MeshName(M(*step.beyond));
                if (step.beyondAtRoundoff) std::cout<<", at its roundoff: no change seen, estimate d1 + d2]";
                else                       std::cout<<", r = d2/d1 "<<step.ratio;
                for (const auto& f : step.further) std::cout<<"; r >= 1 under the target, so further: "<<f.delivered<<" against "<<MeshName(M(f.rung))<<(f.atRoundoff ? " (at its roundoff)" : "");
                if (!step.beyondAtRoundoff) std::cout<<"]";
            }
            if (step.openAtEnd) std::cout<<"  OPEN at the ladder's end: measured sum "<<step.measuredSum<<" (a lower bound), UNAUDITED, not raised;";
            std::cout<<"  "
                     <<(!step.over ? "meets " : stated ? "OVER, and the mesh is STATED: honoured, " : "OVER ")<<(onE ? "|ΔE| " : "max|ΔH| ")<<"target "
                     <<target<<std::endl<<std::defaultfloat<<std::setprecision(prec0);
            steps.push_back({{"axis",step.axisName},{"delivered",step.delivered},{"tailEstimate",step.tailEstimate},{"mesh",MeshName(M(step.rung))},
                             {"reference",MeshName(M(step.reference))},{"over",step.over}});
            if (step.beyond) {steps.back()["beyond"]=MeshName(M(*step.beyond)); steps.back()["d1"]=step.delivered; steps.back()["d2"]=step.beyondDelivered; steps.back()["r"]=step.ratio; steps.back()["d2AtRoundoff"]=step.beyondAtRoundoff;
                             for (const auto& f : step.further) steps.back()["further"].push_back({{"mesh",MeshName(M(f.rung))},{"delivered",f.delivered},{"atRoundoff",f.atRoundoff}});}
            if (step.carried) {steps.back()["carried"]=true; steps.back()["r"]=step.ratio; if (!step.beyond) steps.back()["below"]=step.below;}
            if (step.openAtEnd) {steps.back()["openAtEnd"]=true; steps.back()["measuredSum"]=step.measuredSum;}
            steps.back()["climb"]=ClimbStepRecord(step, [&](const ClimbPoint& p){return MeshName(M(p));});   // the one step schema (V-PILOT-CLIMB step 5)
        }
        for (const ClimbStep& step : climb.steps)   // POLICY QuadratureMeshSettledByBound (user ruling 2026-12-13): the bound is the audit, its assumption named
            if (step.earlyBound>0.0 && !step.over)
                policy::Report("QuadratureMeshSettledByBound", "the "+step.axisName+" axis settles "+MeshName(M(step.rung))+" by the early bound",
                               policy::Verdict::Choose, std::format("assumed: later differences <= the largest measured one; bound {:.3e} (the measured sum + {} "
                               "rung(s) left x the largest measured difference) under the target {:.3e}, so no look-past reference is built (user ruling "
                               "2026-12-13)", step.earlyBound, step.rungsLeft, target), std::nullopt,
                               report::json{{"bound",step.earlyBound},{"rungsLeft",step.rungsLeft},{"target",target},{"mesh",MeshName(M(step.rung))}});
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
        // RAISED: rebuild the point on the settled rung and re-converge ONCE from this D (the carry: same basis, block for block).
        // An XC-mesh edit, not a GridEdit: lane S takes it with its QuadratureMeshInvariance policy (OOD-SOLID-Cleanup row "Setup edits by
        // copy-and-patch move onto SetupEdit", split 2026-12-02).
        auto next=std::make_shared<MoleculeSetup>(*itsSetup);
        next->quadratureMesh=climbed.Stop();
        itsSetup=next;
        itsCarry=std::make_unique<const Carry>(MakeCarry());
        BuildGraph();
        AttachObserver();
        (void)itsScf->Iterate(params);
        policy::ReportGDMEnergyFloor(itsScf->EnergyFloor());
        itsPilotCost.reconvergeIterations+=itsScf->GetIterationCount();
        RebuildSampling();
        if (!itsScf->Converged()) { itsPilotCost.settled=false; endWhy="the re-convergence on "+MeshName(itsSetup->quadratureMesh)+" did not converge"; break; }
    }
    // FREEZE (§2 rule 4): a session steps every later point on this mesh.  A stated mesh stays stated (it was never the pilot's to move).
    if (!stated)
    {
        // An XC-mesh edit, not a GridEdit: lane S takes it with its QuadratureMeshInvariance policy (OOD-SOLID-Cleanup row "Setup edits by
        // copy-and-patch move onto SetupEdit", split 2026-12-02).
        auto sized=std::make_shared<MoleculeSetup>(*itsSetup);
        sized->meshResolved=true;
        itsSetup=sized;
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
Smearing      MoleculeCalculation::StateSmearing()         const {return itsLastSmearing;}

std::vector<StateBlock> MoleculeCalculation::StateBlocks(bool withOrbitals) const
{
    if (!itsBasis) throw std::logic_error("qchem::MoleculeCalculation: no basis yet (a saved state needs the graph)");
    const auto* wf = withOrbitals && itsScf ? itsScf->GetWaveFunction() : nullptr;
    if (withOrbitals && !wf) throw std::logic_error("qchem::MoleculeCalculation: no wave function yet (a saved state needs a Converge)");
    std::vector<StateBlock> out;   // the carry's order: spin irreps outer, basis blocks inner
    for (Spin s : SpinIrreps(StateSpin()))
        for (auto ibs : itsBasis->Iterate<BasisSet::Real_OIBS>())
        {
            StateBlock b;
            b.real=ibs;
            b.overlap=&itsBasis->GetOverlap();
            b.irrep=ibs->GetIrrep(s);
            if (wf) b.orbitals=wf->GetOrbitals(b.irrep);
            out.push_back(std::move(b));
        }
    return out;
}

StateSummary MoleculeCalculation::MakeStateSummary() const
{
    if (!itsScf || !itsScf->GetWaveFunction()) throw std::logic_error("qchem::MoleculeCalculation: no wave function yet");
    StateSummary s{.label=Tag(), .converged=itsScf->Converged(), .iterations=itsIterations,
                   .energy=itsScf->GetEnergy().GetTotalEnergy(), .charge=itsDensity ? itsDensity->GetTotalCharge() : 0.0};
    s.recipe="model "+MoleculeModelName(*itsSetup)+", basis "+itsSetup->opts.molecule.basis+", accelerator "+std::string(NameOf(itsAccelType));
    RecordResidual(s, itsHam ? itsHam->DeltaRhoLabel() : std::string("Δρ"));
    return s;
}

void MoleculeCalculation::RecordState(StateRecord& r, std::optional<Smearing> smearing) const
{
    Calculation::RecordState(r, smearing);   // the structure, electron and block keys, and the blocks
    const RunOptions& o=itsSetup->opts;
    StateFingerprint& fp=r.fp;
    // ---- REFUSE: the saved D is a matrix over THIS basis's functions ----
    fp.refuseStr["basis.family"] ="gaussian";
    // The name and a stated file's checksum LABEL the basis; its shells (below) ARE it.  RECORDED when the shells are reported -- a
    // changed file that changes the basis is refused by the shell keys, one that does not (a comment, an alias) is no reason to refuse;
    // REFUSE only when the shells are unreported, where they are the only identity left (ruled 2026-12-03, OOD row "fingerprint entries
    // that classify REPRESENTATION").
    fp.recordStr["basis.name"]=o.molecule.basis;
    if (!o.molecule.basisFile.empty()) fp.recordStr["basis.fileChecksum"]=BasisSet::Gaussian::BasisFileChecksum(o.molecule.basisFile);
    // What D is a matrix over is the functions' ORDER and convention, not the code evaluating them: libcint's Cartesian components are
    // permuted into PG's own order (PG_LibCint/Imp/Evaluator.C), so a Cartesian basis is the same under either engine; libcint's
    // spherical shells keep libcint's own order and convention (ruled 2026-12-03; was basis.engine).
    fp.refuseStr["basis.componentConvention"]=ComponentConvention(o.molecule.engine==Engine::LibCint, o.molecule.angular==Angular::Spherical);
    fp.refuseStr["basis.angular"]=o.molecule.angular==Angular::Spherical ? "spherical" : "cartesian";
    fp.refuseStr["basis.blocks"] =itsSetup->imposed ? "SALC" : "AO";
    fp.refuseStr["pp.set"]       =itsSetup->pp ? itsSetup->pp->Name() : std::string();
    {
        std::string ov;
        for (const auto& [el,q] : o.species) ov += (ov.empty() ? "" : ",") + el + ":" + std::to_string(q);
        fp.refuseStr["pp.override"]=ov;
    }
    // The shells, from the AO basis the run built: an AO run's own blocks, a SALC run's unsymmetrized basis (a SALC block is a
    // combination of its shells and cannot report them itself).  So a .bsd edited under the same name refuses, SALC or not (lane A,
    // 2026-11-10).  A block that cannot report its shells is identified by name alone, and says so.
    {
        const BasisSet::Real_BS& ao = itsAoBasis ? *itsAoBasis : *itsBasis;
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

const std::optional<RestartSummary>& MoleculeCalculation::RestartedFrom() const {return itsRestartedFrom;}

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
    // An XC-mesh edit, not a GridEdit: lane S takes it with its QuadratureMeshInvariance policy (OOD-SOLID-Cleanup row "Setup edits by
    // copy-and-patch move onto SetupEdit", split 2026-12-02).
    auto adopted=std::make_shared<MoleculeSetup>(*setup);
    adopted->quadratureMesh.nRadial=int(*nR);
    adopted->quadratureMesh.angularDegree=int(*L);
    adopted->meshResolved=true;
    std::ostringstream os;
    os<<"the saved state's XC mesh ("<<int(*nR)<<" radial, degree "<<int(*L)<<") was sized for this accuracy (eps "<<*eps<<")";
    why=os.str();
    return adopted;
}
} //anonymous namespace

Outcome<std::unique_ptr<MoleculeCalculation>, RestartRefusal>
MoleculeCalculation::Restart(const std::string& path, std::shared_ptr<const MoleculeSetup> setup, const SCFParams& scf, Observer onIteration)
{
    auto R=PrepareRestart(path, std::move(setup), scf, std::move(onIteration));
    if (R) (void)R.Value()->ConvergeStage(scf);   // the restored stage, on the graph PrepareRestart built
    return R;
}

Outcome<std::unique_ptr<MoleculeCalculation>, RestartRefusal>
MoleculeCalculation::PrepareRestart(const std::string& path, std::shared_ptr<const MoleculeSetup> setup, const SCFParams& scf,
                                    Observer onIteration)
try
{
    using O=Outcome<std::unique_ptr<MoleculeCalculation>, RestartRefusal>;
    namespace rpt = qchem::report;
    const std::string tag="[molecule restart] ";
    auto saved=ReadState(path);
    if (!saved)
    {
        std::cout<<tag<<"REFUSED ("<<path<<"): "<<saved.Error().details<<std::endl;
        return O::Fail(saved.Error());
    }
    // A STATE SIZED FOR THIS TARGET: an unsized setup adopts the saved state's mesh (SizedBySavedState).
    {
        std::string why;
        if (auto adopted=SizedBySavedState(setup, *saved, why))
        {
            qchem::policy::Report("RestartAdoptsMesh", "the restart integrates on the saved state's XC mesh, no pilot",
                                  qchem::policy::Verdict::Choose, why);
            std::cout<<tag<<"adopting "<<why<<std::endl;
            setup=std::move(adopted);
        }
    }
    std::unique_ptr<MoleculeCalculation> c(new MoleculeCalculation(BuildOnly{}, setup, setup->MakePoint(), nullptr, std::move(onIteration)));
    {
        rpt::Scope basis("basis");
        c->itsBasis=BuildBasis(c->itsSetup->opts, c->itsSetup->imposed, c->itsStructure, c->itsAoBasis);   // BuildGraph reuses it
    }
    SavedState state=saved.TakeValue();
    auto judged=c->JudgeRestart(state, scf.SmearingFunction(), tag);
    if (!judged) return O::Fail(judged.Error());
    auto D=CheckedBlockedDensity(state, c->StateBlocks(false));
    if (!D)
    {
        std::cout<<tag<<"REFUSED ("<<path<<"): "<<D.Error().details<<std::endl;
        return O::Fail(D.Error());
    }
    c->itsCarry=std::make_unique<const Carry>(Carry{.D=D->AllReal()});
    c->itsCarryExact=judged->exact;
    // At the answer: a Ladder starts on its GDM rung (kT = 0 only: a smeared stage restored from an integer state would let GDM
    // engage and never apply the smearing -- the solid's rule, SolidCalculation::PrepareRestart).
    c->itsStartOnGDM=judged->exact && scf.SmearingkT==0.0 && c->itsAccelType==SCFAccelerators::Type::Ladder;
    c->itsRestartedFrom=*judged;
    c->BuildGraph();
    c->itsPrepared=true;
    return O::Ok(std::move(c));
}
catch (const policy::Refused& r)   // a policy refused to BUILD this run from a usable state (RestartRefusal::Why::RunRefused)
{
    std::cout<<"[molecule restart] REFUSED ("<<path<<"): "<<r.what()<<std::endl;
    return Outcome<std::unique_ptr<MoleculeCalculation>, RestartRefusal>::Fail(RestartRefusal{RestartRefusal::Why::RunRefused, r.what(), r.Name()});
}

Outcome<std::unique_ptr<StateView>, RestartRefusal>
MoleculeCalculation::ViewState(const std::string& path, std::shared_ptr<const MoleculeSetup> setup)
try
{
    using O=Outcome<std::unique_ptr<StateView>, RestartRefusal>;
    namespace rpt = qchem::report;
    auto saved=ReadState(path);
    if (!saved) return O::Fail(saved.Error());
    {
        std::string why;
        if (auto adopted=SizedBySavedState(setup, *saved, why)) { rpt::Set("adopted", why); setup=std::move(adopted); }   // the mesh is warm: an exact view
    }
    std::unique_ptr<MoleculeCalculation> c(new MoleculeCalculation(BuildOnly{}, setup, setup->MakePoint(), nullptr, nullptr));
    {
        rpt::Scope basis("basis");
        c->itsBasis=BuildBasis(c->itsSetup->opts, c->itsSetup->imposed, c->itsStructure, c->itsAoBasis);
    }
    auto judged=c->JudgeView(*saved);
    if (!judged) return O::Fail(judged.Error());
    std::vector<StateBlock> blocks=c->StateBlocks(false);
    auto D=CheckedBlockedDensity(*saved, blocks);
    if (!D) return O::Fail(D.Error());
    // the saved D as the real blocks it is (CheckedBlockDensities refused a complex one with an imaginary part)
    std::unique_ptr<const qchem::ChargeDensity::rDM_CD> rho=c->MakeCarriedDensity(Carry{.D=D->AllReal()});
    const auto* up  =qchem::ChargeDensity::ChannelOf(rho.get(), Spin::Up);
    const auto* down=qchem::ChargeDensity::ChannelOf(rho.get(), Spin::Down);
    if (!up || !down) up=down=nullptr;   // an unpolarized state resolves no channel: m is the zero field
    return O::Ok(std::make_unique<StateView>(std::move(c), saved.TakeValue(), judged.TakeValue(), std::move(blocks), std::move(rho), up, down));
}
catch (const policy::Refused& r)   // a policy refused to BUILD this run from a usable state (RestartRefusal::Why::RunRefused)
{
    std::cout<<"[molecule view] REFUSED ("<<path<<"): "<<r.what()<<std::endl;
    return Outcome<std::unique_ptr<StateView>, RestartRefusal>::Fail(RestartRefusal{RestartRefusal::Why::RunRefused, r.what(), r.Name()});
}

//====================================================================================================
//  THE MOLECULAR SESSION (doc/CalcNetworkReview.md §7, step 8)
//====================================================================================================
MoleculeSession::MoleculeSession(std::shared_ptr<const MoleculeSetup> setup, const SCFParams& scf, MoleculeCalculation::Observer onIteration)
    : itsSetup(std::move(setup)), itsSCF(scf), itsObserver(std::move(onIteration)) {}
MoleculeSession::~MoleculeSession() = default;

PESGeometry MoleculeSession::Reference() const
{
    PESGeometry g;   // no cell
    itsSetup->structure->ForEachSite([&](int Z, const rvec3_t& r, bool){ g.R.push_back(r); g.Z.push_back(Z); });
    return g;
}

Outcome<PESPoint, PESFailure> MoleculeSession::ConvergeAt(const std::optional<rmat3d_t>& cell, const std::vector<rvec3_t>& R,
                                                         const PESRequest& want)
{
    using O=Outcome<PESPoint, PESFailure>;
    using Why=PESFailure::Why;
    if (cell) throw std::invalid_argument("MoleculeSession::ConvergeAt: a molecule has no cell -- pass an empty one (Reference().cell)");
    const Structure& ref=*itsSetup->structure;
    const size_t nAtoms=ref.GetNumAtoms();
    if (R.size()!=nAtoms)
        throw std::invalid_argument("MoleculeSession::ConvergeAt: "+std::to_string(R.size())+" positions for "+std::to_string(nAtoms)+" atoms");
    if (want.stress) return O::Fail({Why::NoGradient, "stress: a molecule has no cell to strain"});
    // THE POINT'S TIMING BREAKDOWN (the solid's rule): build + SCF + forces of THIS point, one level into the caller's row, and printed.
    size_t pointIterations=0;
    struct PointTiming
    {
        report::TimingWindow w; const size_t& it;
        ~PointTiming() { w.Report(it); }
    } timing{report::TimingWindow((itsSetup->opts.label.empty() ? std::string("molecule") : itsSetup->opts.label)+" point "+std::to_string(++itsPointsRun)), pointIterations};

    const MoleculeSetup::Point at=itsSetup->MakePoint(R);   // the setup's TYPED point builder: the moved structure and the mesh maker over it

    // THE IMPOSED GROUP must survive (Q4): the SALC blocks are built on the abelian point group, so a step that changes it changes
    // the blocks the carry and the energy surface are written in -- a NEW setup, the user's choice.  A THROW: every driver that moves
    // atoms off the group runs a lower-group setup, so an off-group R here is a wiring defect (PotentialEnergySurface.C).
    if (itsSetup->imposed)
    {
        auto abelian=[&](const Structure& st)
        {
            std::vector<qchem::Symmetry::Molecule::SymPoint> pts;
            st.ForEachSite([&](int Z, const rvec3_t& r, bool){ pts.push_back({Z, r}); });
            return qchem::Symmetry::Molecule::DetectPointGroup(pts, itsSetup->opts.symmetryTol).abelian;
        };
        if (const std::string now=abelian(*at.structure), was=abelian(ref); now!=was)
            throw std::invalid_argument("MoleculeSession::ConvergeAt: these positions lower the imposed abelian group "+was+" to "+now
                                        +" -- step through a map given the group's operations (CartesianMap), or resolve a new setup without the symmetry");
    }

    // FORCES: the point's own Hamiltonian names what it lacks (GeometryOptimizationPlan §13), and NO SCF is spent finding out (the solid's
    // rule): the term set is the SETUP's, the same at every point, so a session that holds a point asks THAT one; the first point's
    // question is put to a probe built up to its Hamiltonian, in a report run of its own, and discarded.
    if (want.forces)
    {
        std::vector<std::string> missing;
        if (itsPoint) missing=itsPoint->MissingGradients();
        else
        {
            report::SubRun run("forces probe", "forcesProbe");   // the probe's build files as a build run does (its basis, its hamiltonian)
            MoleculeCalculation probe(MoleculeCalculation::BuildOnly{}, itsSetup, at, nullptr, nullptr, /*geometryPoint*/true);
            probe.BuildGraph();
            missing=probe.MissingGradients();
        }
        if (!missing.empty())
        {
            std::string why="forces: these cannot give their geometry gradient yet (Hamiltonian::MissingGradients):";
            for (const auto& m : missing) why+="\n    "+m;
            return O::Fail({Why::NoGradient, why});
        }
    }

    // THE CARRY (lane A, 2026-11-09): the previous point's state, carried onto this point's basis when it is built, by the function a
    // file restart at moved atoms uses (CarryToMovedAtoms: AO coefficients, the measured best first iterate).
    std::unique_ptr<const MoleculeCalculation::Carry> carry;
    if (itsPoint)
    {
        std::vector<rvec3_t> was;
        itsPoint->StateStructure().ForEachSite([&](int, const rvec3_t& r, bool){ was.push_back(r); });
        double dmax=0.0;
        for (size_t i=0;i<R.size();i++) dmax=std::max(dmax, norm(R[i]-was[i]));
        carry=std::make_unique<const MoleculeCalculation::Carry>(itsPoint->MakeMovedCarry(dmax));
    }
    itsPoint.reset();   // one point's memory at a time
    itsPoint.reset(new MoleculeCalculation(MoleculeCalculation::BuildOnly{}, itsSetup, at, std::move(carry), itsObserver, /*geometryPoint*/true));
    itsPoint->Control(itsControl);           // the session's run control, before the point's SCF polls it
    (void)itsPoint->ConvergeStage(itsSCF);   // the point's SCF on the session's settings; Result() below is its outcome
    auto out=itsPoint->Result();
    if (!out) return O::Fail({Why::SCF, out.Error().details, out.Error()});
    itsSetup=itsPoint->SizedSetup();   // the first point's pilot froze the mesh: every later point steps on it (§2 rule 4)
    PESPoint p{.energy=out->Energy(), .forces={}, .iterations=out->IterationCount()};
    pointIterations=p.iterations;
    if (want.forces)
    {
        const rvec3vec_t F=itsPoint->MakeForces();
        std::vector<rvec3_t> f(F.size());
        for (size_t a=0;a<F.size();a++) f[a]=F[a];
        p.forces=std::move(f);
    }
    return O::Ok(std::move(p));
}

double                 MoleculeCalculation::Energy()      const {return itsScf->GetEnergy().GetTotalEnergy();}
qchem::EnergyBreakdown MoleculeCalculation::EnergyTerms() const {return itsScf->GetEnergy();}

const MoleculeCalculation::df_t& MoleculeCalculation::HOMO() const
{
    assert(!itsOccupied.empty());
    return *itsOccupied.back().second;
}

const std::vector<MoleculeCalculation::Level>& MoleculeCalculation::GetLevels() const {return itsLevels;}

std::unique_ptr<ChargeDensity::ρ> MoleculeCalculation::MakeIterateDensity() const
{
    if (!itsScf || itsScf->GetIterationCount()==0)
        throw std::logic_error("MoleculeCalculation::MakeIterateDensity: no iteration has run yet (a prepared run samples from "
                               "its first observer row on)");
    return itsScf->GetWaveFunction()->GetChargeDensity();
}

std::unique_ptr<DifferentiableFunction<double>> MoleculeCalculation::MakeIterateSpinDensity() const
{
    if (!itsScf || itsScf->GetIterationCount()==0)
        throw std::logic_error("MoleculeCalculation::MakeIterateSpinDensity: no iteration has run yet");
    const auto* wf=itsScf->GetWaveFunction();
    if (wf->GetSpinGroup()==SpinGroup::Polarized) return OwnDifferentiable(wf->GetSpinDensity(), "MoleculeCalculation::MakeIterateSpinDensity");
    return std::make_unique<ZeroField>();
}

const MoleculeCalculation::df_t& MoleculeCalculation::Orbital(size_t i) const
{
    assert(i < itsOccupied.size());
    return *itsOccupied[i].second;
}

size_t MoleculeCalculation::NumOccupied() const {return itsOccupied.size();}

const MoleculeCalculation::orbitals_t* MoleculeCalculation::Orbitals(const Irrep& qns) const
{
    return itsScf->GetWaveFunction()->GetOrbitals(qns);
}

size_t MoleculeCalculation::IterationCount() const {return itsIterations;}
bool   MoleculeCalculation::IsConverged()    const {return itsScf->Converged();}

} // namespace qchem
