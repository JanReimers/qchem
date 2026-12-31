// File: Calculation/Imp/Calculation.C  What every facade shares.
module qchem.Calculation;
import qchem.NearNullTracePolicy;   // policy NearNullTrace: the nnW column's subspace, every kind's
import std.compat;
import qchem.Reporting;
import qchem.Timing;      // the timing ledger
import qchem.FPTrap;      // NoteStateForCrash: the NaN trap's message names the last saved state; FPTrapRecorded: a poisoned run saves none
import qchem.RunControl;         // RunCommand, ProcessRunControl (the poll)
import qchem.Parallel;           // SetRunThreads, CurrentThreads (a SetThreads command)
import qchem.SCFCap;             // ReportSCFStopped: a stop fails the running test (a test main's hook)
import qchem.Policy;             // policy::Refuse: a schedule stage a kind cannot run as stated
import qchem.BasisSet.FunctionLabels; // FunctionSites: which site each function sits on (the spin widening)
import qchem.Structure.Report;     // ReportStructure (the structure section)
import qchem.PeriodicTable;      // GetSymbol: basis.functions names each label's sites by element; the spin widening's messages
import qchem.GDMEnergyFloorPolicy;   // policy GDMEnergyFloor: the row IterateGraph files when a stage's line search reached E's floor
import qchem.StatedOccupationPolicy;   // policies DegenerateIntegerFill / FlatDirection
import qchem.StateDensity;           // DensityOnBlocks, RestoredDensity: a D, or a saved state, on the run's blocks
import qchem.StateSink.Memory;        // the run's geometry writes itself into RAM, for the fingerprint to file (RecordState)
import qchem.SCFRecipe;             // SCFRecipe: a stage's recipe against the setup's (AdmitStageRecipe)
import qchem.Hamiltonian.Factory;   // PPFunctionalChecks, ModelToXC (CheckPPFunctional)
import qchem.Hamiltonian.Model;     // UsesCoulombFitBasis (FiniteErrorSources)
import qchem.MinimumCheckPolicy;    // policy MinimumCheck: the base's "not checked" row (a kind with no check yet)
import qchem.PartitionPolicy;       // policy::PartitionForcesRefusal: a kinked partition refuses forces and stress (MissingdE_dR)

namespace qchem
{

void Calculation::ReportResult(const std::string& label, bool converged, size_t iterations, double charge, const EnergyBreakdown& E,
                               const SCFIterator::IterationRow* lastRow, double energyTarget)
{
    namespace rpt = qchem::report;
    const double dq=E.Diagnostic("HartreeChargeError"), dE=E.Diagnostic("HartreeChargeEnergy");
    const bool meshCharge=dq!=0.0;    // only a fit basis on a mesh (a δ fit, GPW's raster) writes it, and a mesh never integrates a density exactly
    // ONE LEVEL IN, NEVER AT THE ROOT (user ruling 2026-12-03, D-REPORT-TREE-REVIEW A1: "why do have to think of "result" as a "top level"
    // entry?  If the true top level has nothing say (no data) then the json report simply has no top level output"): every SCF files its
    // result under the `scf` scope of WHATEVER RAN IT -- the run's own SCF at the run, a schedule stage in its `stages[i]` row, a pilot round
    // in its `reconvergences[i]` row, a geometry point in its `geometryPoints[i]` row -- so one writer per scope, and the run sequence says
    // which came last.  ONE SCHEMA on every path (the user: "a consistent key naming scheme so ... the GUI code does not have to try three key
    // strings to get #iterations"): converged, iterations (THIS SCF's own), charge, Eelec, Etot, gates?, siteMoments?, xcRho?, hartreeCharge*?;
    // a path with more facts adds them beside these, never instead.  A reader wanting the run's ANSWER asks the run (Result()), not the report.
    rpt::Scope scf("scf");
    {
        rpt::Section result("result");
        rpt::Set("converged",  converged);
        rpt::Set("iterations", (long)iterations);
        rpt::Set("charge",     charge);
        rpt::Set("Eelec",      E.GetElectronicEnergy());
        rpt::Set("Etot",       E.GetTotalEnergy());
        // A SMEARED RUN'S THREE ENERGIES beside Etot (= A = E - TS, the quantity the SCF made stationary), read off the same breakdown: the
        // entropy term and the internal energy E (until 2026-12-10 on the solid console line only), and the zero-width answer E(sigma->0),
        // the rule's named combination of the two (OpenWork §3E: bcc Li's A at kT 0.01 Ha is 57 meV/atom below it).  A reaction energy (a
        // voltage) reads Esigma0.
        if (const auto e0=E.GetSigmaToZeroEnergy())
        {
            rpt::Set("minusTS",        E["MinusTS"]);
            rpt::Set("Einternal",      E.GetTotalEnergy()-E["MinusTS"]);
            rpt::Set("Esigma0",        *e0);
            rpt::Set("Esigma0Formula", E.SigmaToZeroFormula());
        }
        if (lastRow)
        {
            rpt::json gates=rpt::json::array();
            for (const auto& g : lastRow->Gates())
                gates.push_back({{"name",      g.title},
                                 {"threshold", g.threshold ? rpt::json(*g.threshold) : rpt::json(nullptr)},
                                 {"last",      std::isfinite(g.last) ? rpt::json(g.last) : rpt::json(nullptr)},
                                 {"met",       g.met ? rpt::json(*g.met) : rpt::json(nullptr)}});
            rpt::Set("gates", std::move(gates));
            // THE ITERATE'S OWN FIELDS: each row carries them, the record keeps the last (CleanCode D-EMITAT-LOOP).
            const rvec_t& mu=lastRow->eb.charge.siteMoments;
            double net=0.0, absSum=0.0;
            for (size_t a=0;a<mu.size();a++) { net+=mu[a]; absSum+=std::fabs(mu[a]); }
            if (absSum>=1e-8)   // silent without an atom-centred partition (empty) or a moment (an unpolarized density)
            {
                std::vector<double> v(mu.size());
                for (size_t a=0;a<mu.size();a++) v[a]=mu[a];
                rpt::Set("siteMoments", rpt::json{{"partition","Becke"},{"units","electrons"},{"mu",v},{"net",net}});   // Becke: not canonical
            }
            if (!lastRow->eb.charge.xcRho.empty()) rpt::Set("xcRho", lastRow->eb.charge.xcRho);
        }
        if (meshCharge)
        {
            rpt::Set("hartreeChargeError",  dq);
            rpt::Set("hartreeChargeEnergy", dE);
            if (energyTarget>0.0) rpt::Set("hartreeChargeEnergy/target", std::fabs(dE)/energyTarget);
        }
    }
    // Precision STATED, not inherited from whatever the trace left on cout: doc/Benchmark.md compares codes at the 1e-5 Ha level,
    // and anchordiff reads Etot at 1e-10.
    const std::ios_base::fmtflags flags=std::cout.flags();
    const std::streamsize         prec =std::cout.precision();
    std::cout<<std::fixed<<std::setprecision(11)
             <<"["<<label<<"] "<<(converged ? "CONVERGED" : "NOT converged")<<" iters="<<iterations;
    std::cout<<" charge="<<charge
             <<" Eelec="<<E.GetElectronicEnergy()<<" Etot="<<std::setprecision(10)<<E.GetTotalEnergy()<<std::setprecision(11)<<"  (";
    const char* sep="";
    for (const auto& [name,shown] : {std::pair{"Kinetic","Ekin"}, {"Een","Een"}, {"Eee","Eee"}, {"Exc","Exc"}, {"Enn","Enn"}, {"E_alphaZ","E_alphaZ"}})
        if (E.Has(name)) { std::cout<<sep<<shown<<"="<<E[name]; sep=" "; }
    std::cout<<")"<<std::endl;
    if (const auto e0=E.GetSigmaToZeroEnergy())
        std::cout<<std::setprecision(10)<<"["<<label<<"] smeared: Etot is A=E-TS;  -TS="<<E["MinusTS"]<<"  Esigma0="<<*e0
                 <<"  ["<<E.SigmaToZeroFormula()<<"]"<<std::endl;
    if (meshCharge)
    {
        std::cout<<std::scientific<<std::setprecision(3)<<"["<<label<<"] Hartree mesh charge error="<<dq<<" energy="<<dE;
        if (energyTarget>0.0) std::cout<<" target="<<energyTarget<<" ratio="<<std::fabs(dE)/energyTarget;
        std::cout<<std::endl;
    }
    std::cout.flags(flags);
    std::cout.precision(prec);
}

//====================================================================================================
//  THE LEVELS: one walk over the state blocks, for every kind
//====================================================================================================
std::vector<Calculation::LevelOrbital> Calculation::WalkLevels() const
{
    std::vector<LevelOrbital> out;
    for (const StateBlock& b : StateBlocks(true))
    {
        if (!b.orbitals) throw std::logic_error("Calculation::WalkLevels: a state block has no orbitals");
        rvec3_t k(0,0,0);
        if (auto it=b.extras.find("k"); it!=b.extras.end() && it->second.size()==3) k=rvec3_t(it->second[0], it->second[1], it->second[2]);
        for (const auto* o : b.orbitals->Iterate())
            out.push_back({{.e=o->GetEigenEnergy(), .occupation=o->GetOccupation(), .spin=b.irrep.ms, .k=k, .weight=b.weight,
                            .label=o->GetLabel()}, o});
    }
    std::stable_sort(out.begin(), out.end(), [](const LevelOrbital& a, const LevelOrbital& b){ return a.level.e < b.level.e; });
    return out;
}

std::vector<Calculation::Level> Calculation::MakeLevels() const
{
    std::vector<Level> out;
    for (auto& l : WalkLevels()) out.push_back(std::move(l.level));
    return out;
}

//====================================================================================================
//  THE SAVED STATE (V-FACADE-STATE): the shared half of every facade's save and restart
//====================================================================================================
void Calculation::SaveStructure(StateSink& s) const {StateStructure().Save(s);}

void Calculation::RecordState(StateRecord& r, std::optional<Smearing> smearing) const
{
    const StateIdentity id=MakeStateIdentity();
    r.blocks=StateBlocks(false);
    if (r.saving) r.summary=MakeStateSummary();
    MemoryStateSink geometry;
    SaveStructure(geometry);
    AddStructure(r.fp, MemoryStateSource(geometry));
    AddElectrons(r.fp, id.Nelec, id.spin, id.multiplicity, id.functional);
    AddBlocks(r.fp, r.blocks);
    // The smearing's WIDTH alone for Fermi-Dirac (or integer fills), as every state saved before 2026-12-10 recorded it; another flavour
    // appends its kind and order, so a restore across flavours is a WARM start (the occupations are re-filled), never an exact one.
    const Smearing s=smearing.value_or(id.smearing);
    if (s.kind==Smearing::Kind::FermiDirac || !s.IsOn()) r.fp.warmNum["scf.kT"]={s.width};
    else r.fp.warmNum["scf.kT"]={s.width, s.kind==Smearing::Kind::MethfesselPaxton ? 1.0 : 2.0, double(s.order)};
}

void Calculation::SaveState(const std::string& path) const
{
    if (qchem::FPTrapRecorded())   // only inside a host process (Python): a program would have died at the NaN
        throw std::runtime_error("an invalid floating-point operation was trapped in this run, so its state is not worth saving");
    StateRecord r;
    r.saving=true;
    RecordState(r, std::nullopt);
    {
        qchem::report::Timed timed("state: save (HDF5)");
        std::vector<Irrep> irreps;
        for (const StateBlock& b : r.blocks) irreps.push_back(b.irrep);
        WriteState(path, StateKind(), r.fp, r.summary, irreps, MakeBlockSaver(), MakeGDMHistory());
    }
    qchem::NoteStateForCrash(path);   // a later crash (the NaN trap) says what to restart from
    std::cout << "["<<r.summary.label<<"] state saved to "<<path
              << (r.summary.converged ? "" : "  (NOT converged -- a restart will say so)") << std::endl;
    // The save reports itself one level into the caller's context (D-REPORT-TREE-REVIEW D1: a "<ID> state save" run used to file nothing).
    qchem::report::Set("stateSave", qchem::report::json{{"path",path},{"label",r.summary.label},{"converged",r.summary.converged},
                                                         {"withOrbitals",true}});
}

std::string Calculation::Checkpoint(const std::string& path, const std::string& label) const
{
    if (path.empty()) return "";
    try { SaveState(path); return ""; }
    catch (const std::exception& e)   // the run asked for a state: it FAILS without one (tCalculation::Result), never only a warning
    {
        const std::string why="the state was NOT saved to "+path+": "+e.what();
        std::cout << "["<<label<<"] ERROR: "<<why<<std::endl;
        return why;
    }
}

std::string SetupEdit::Describe() const
{
    std::ostringstream os;
    const char* sep="";
    if (eps)   { os<<sep<<"eps -> "<<*eps; sep=", "; }
    if (spin)  { os<<sep<<"spin -> "<<(*spin==SpinGroup::Polarized ? "Polarized" : "UnPolarized"); sep=", "; }
    if (kmesh) { os<<sep<<"kmesh -> "<<kmesh->x<<"x"<<kmesh->y<<"x"<<kmesh->z; }
    return os.str();
}

std::string Calculation::Tag() const
{
    static const std::string unlabelled=RunOptions{}.label;
    const std::string& l=Options().label;
    return l==unlabelled ? KindTag() : l;
}

void Calculation::CheckPPFunctional(const Structure& run) const
{
    const Setup& S=GetSetup();
    if (!S.pp) return;
    policy::PPFittedFunctional(Hamiltonian::PPFunctionalChecks(*S.pp, run, *S.opts.model, S.opts.xalpha));   // HF: no functional, every fit a mismatch
}

void Calculation::ReportRunStructure(const Structure& run, const Pseudopotential::PseudopotentialSet* addedCores)
{
    const report::Section here("structure");
    if (addedCores)
        ReportStructure(run, [addedCores](int Z) {return double(Z-addedCores->Valence(thePeriodicTable().GetSymbol(Z)));});
    else
        ReportStructure(run);
}

Calculation::StateIdentity Calculation::MakeStateIdentity() const
{
    // An atom's multiplicity is 0 always (its setup refuses a stated one: the configuration decides its spin); every kind's resolved
    // count is Setup::Ne (a solid's opts.Nelec stays as stated, 0 = derive).
    const Setup& S=GetSetup();
    return {.Nelec=S.Ne, .spin=StateSpin(), .multiplicity=S.opts.multiplicity, .functional=StateFunctional(), .smearing=StateSmearing()};
}

void Calculation::RefuseSetupEdit(const SetupEdit& edit, size_t index) const
{
    policy::Refuse("StageSetup", "schedule stage "+std::to_string(index)+": this "+StateKind()+" cannot apply the setup edit "+edit.Describe(),
                   "no kind carries its density onto an edited setup yet (doc/OpenWork.md \"Setup-changing schedule stage\"): run the edited "
                   "setup as its own calculation, from a saved state (PrepareRestart judges what carries)");
}

void Calculation::AdmitStageRecipe(const SCFStage& stage, const RunOptions& opts, const std::string& kind)
{
    if (stage.recipe!=SCFRecipe::Auto && stage.recipe!=opts.recipe)
        policy::Refuse("StageRecipe", std::string("a ")+kind+" schedule stage on another recipe than its setup's",
                       "a "+kind+" runs every stage under the recipe its setup states: state it in the setup");
}

Outcome<std::vector<std::string>, RestartRefusal> Calculation::JudgeState(const std::string& path) const
{
    using O=Outcome<std::vector<std::string>, RestartRefusal>;
    auto saved=ReadState(path);
    if (!saved) return O::Fail(saved.Error());
    if (saved->kind!=StateKind())
        return O::Fail({RestartRefusal::Why::Kind, "'"+path+"' holds a "+saved->kind+" state; this is a "+StateKind()+" run"});
    StateRecord now;
    RecordState(now, std::nullopt);
    return CompareFingerprints(saved->fingerprint, now.fp, StateMigration());
}

namespace
{
std::string SeedRoleName(SCFIterator::SeedRole r)
{
    using R=SCFIterator::SeedRole;
    switch (r)
    {
        case R::Guess:          return "Guess";
        case R::WorkingDensity: return "WorkingDensity";
        case R::AtSavedState:   return "AtSavedState";
        case R::Adopted:        return "Adopted";
    }
    throw std::logic_error("SeedRoleName: a SeedRole with no name");
}
} // namespace

SCFIterator::SeedRole CalculationImp::StartIterator(SCFIterator::SeedRole role, bool restored)
{
    itsGraphStartRestored=false;   // a new graph: a restored start says so again (KeepGraphStart), a seed or a pilot's carry does not
    SeededIterator(role==SCFIterator::SeedRole::AtSavedState);   // the exact-resume Pulay policy's first-stage bit
    report::Scope seed("seed");
    report::Set("role", SeedRoleName(role));
    if (restored)
        if (const auto& r=RestartedFrom())
            report::Set("restoredFrom", report::json{{"path",r->path},{"exact",r->exact},{"warm",r->warm},{"maxDisplacement",r->maxDisplacement},
                                                     {"electrons",r->electrons}});
    return role;
}

std::unique_ptr<SCFAccelerators::SCFAccelerator> CalculationImp::MakeGraphAccelerator(SCFAccelerators::AcceleratorParams params,
                                                                                     const AcceleratorOptions& asked)
{
    const bool restored=itsStart==StageStart::Restored;   // a pilot round takes no history
    // The saved history is judged FIRST, on its own merits; the stage's direction follows the answer (user ruling 2026-12-24).
    const auto kept=restored ? KeepStartHistory(asked, AskedAccelerator(), itsStartHistoryIn.kT) : std::nullopt;
    ChooseStageGDMDirection(params, itsStart, kept.has_value(), asked, AskedAccelerator());   // before ConsumeGDMStart: it reads the restore bit
    ConsumeGDMStart(params);   // the restored stage only (PrepareRestart): the start rule
    std::unique_ptr<SCFAccelerators::SCFAccelerator> a;
    {
        report::Row built("accelerators");
        a.reset(SCFAccelerators::Factory(AskedAccelerator(), params));
    }
    AdoptStartHistory(*a, kept);
    return a;
}

Outcome<RestartSummary, RestartRefusal> Calculation::JudgeView(const SavedState& saved) const
{
    using O=Outcome<RestartSummary, RestartRefusal>;
    if (saved.kind!=StateKind())
        return O::Fail({RestartRefusal::Why::Kind, "'"+saved.path+"' holds a "+saved.kind+" state; this is a "+StateKind()+" spec"});
    StateRecord now;
    RecordState(now, std::nullopt);
    const FingerprintMigration migrate=StateMigration();
    auto warm=CompareFingerprints(saved.fingerprint, now.fp, migrate);
    if (!warm) return O::Fail(warm.Error());
    // MOVED ATOMS: refused, never carried.  Name the atom that moved most, by how much, and what to do.
    const StateFingerprint fp=migrate ? migrate(saved.fingerprint, now.fp) : saved.fingerprint;
    const auto sp=fp.warmNum.find("structure.positions");
    const auto np=std::as_const(now.fp).warmNum.find("structure.positions");
    double worst=0.0;
    size_t atom=0;
    if (sp!=fp.warmNum.end() && np!=now.fp.warmNum.end() && sp->second.size()==np->second.size())
        for (size_t a=0;3*a+2<sp->second.size();a++)
        {
            const double dx=sp->second[3*a]-np->second[3*a], dy=sp->second[3*a+1]-np->second[3*a+1], dz=sp->second[3*a+2]-np->second[3*a+2];
            const double d=std::sqrt(dx*dx+dy*dy+dz*dz);
            if (std::isnan(d) || d>worst) {worst=d; atom=a;}   // a NaN position sticks (D-NAN-SWALLOW-PROD)
        }
    if (!(worst<=kViewMoveTol))   // ... and is refused
    {
        std::ostringstream why;
        why<<std::setprecision(6)<<"atom "<<atom<<" is "<<worst<<" bohr from where the saved state has it (the largest move): the spec "
              "was edited since this state was saved; reopen the run's own spec, or continue from this run";
        return O::Fail({RestartRefusal::Why::Mismatch, why.str()});
    }
    return O::Ok(RestartSummary{.path=saved.path, .exact=warm->empty(), .warm=std::move(*warm), .maxDisplacement=worst,
                                .electrons=Electrons(saved, now.blocks)});
}

namespace
{
//! THE SITE OF EACH FUNCTION of a block, the one lookup the spin widening asks (structure neutral): a one-site structure (the radial
//! atom) has every function on site 0; else the block names its functions (\c BasisSet::FunctionLabels_IBS, the opt-in labels face: the
//! molecular Gaussian and the Bloch blocks answer it), each label's single centre matched to the site it sits on.  EMPTY when the block
//! cannot name its functions (a plane-wave basis), or a function sits on more than one centre (a SALC) or on no site.
std::vector<size_t> FunctionSites(const StateBlock& b, const std::vector<rvec3_t>& R)
{
    const size_t n=b.n();
    if (R.size()==1) return std::vector<size_t>(n, 0);
    const auto* src = b.real ? dynamic_cast<const BasisSet::FunctionLabels_IBS*>(b.real) : dynamic_cast<const BasisSet::FunctionLabels_IBS*>(b.cplx);
    if (!src) return {};
    const std::vector<BasisSet::FunctionLabel> labels=src->MakeFunctionLabels();
    if (labels.size()!=n) return {};
    std::vector<size_t> site(n);
    for (size_t f=0;f<n;f++)
    {
        if (labels[f].centres.size()!=1) return {};
        size_t best=0; double d=std::numeric_limits<double>::max();
        for (size_t A=0;A<R.size();A++) if (norm(R[A]-labels[f].centres[0])<d) { d=norm(R[A]-labels[f].centres[0]); best=A; }
        if (d>1e-8) return {};
        site[f]=best;
    }
    return site;
}
} //anonymous namespace

// POLICY SpinWiden (OOD-SOLID G4 spinGroup row; user ruling 2026-12-03: "are we trying automate this?  I think this requires user
// intervention."; mechanism (A) and STRUCTURE NEUTRAL, controller 2026-12-03 after the user's "is it possible to make this code structure
// neutral?").  An unpolarized state is a polarized one at m = 0 -- a stationary point the SCF never leaves -- so it widens ONLY under a
// stated per-site seed (opts.spins), applied on site, in the density matrix itself:
//     D_up = (1 + s_A zeta_A) D_AA / 2,   D_dn = (1 - s_A zeta_A) D_AA / 2   on each site A's own block (its functions' rows AND columns),
//     D_up = D_dn = D / 2                                                       everywhere else,
// so D_up + D_dn = D exactly (the charge and Tr(DS) are untouched).  zeta_A = (N_up - N_dn)/N of the seed library's Hund pair at the site's
// IonicSAD target count (the pair MagneticDecoration reads; a neutral target on a molecule with no electronegativity gap), else at the
// neutral count; s_A in {+1, -1, 0} is the stated spin.  A guess, as every seed is: the SCF does the rest.  Every kind runs this one
// function; what is the kind's -- which functions sit on which site -- is asked through FunctionSites.  NOT for an imposed run: its blocks
// are symmetry-adapted (a SALC, the grey group's irreps), with no site rows (OpenWork §2 "seeded restore into an imposed run").
Outcome<std::string, RestartRefusal> Calculation::WidenSavedSpin(SavedState& saved, const StateRecord& now) const
{
    using O=Outcome<std::string, RestartRefusal>;
    auto fail=[](const std::string& why){ return O::Fail({RestartRefusal::Why::Mismatch, "spinGroup: "+why}); };   // names the fingerprint key, as every refusal does
    const RunOptions& o=GetSetup().opts;
    const Structure& st=StateStructure();
    std::vector<rvec3_t> R;
    std::vector<int> Zs;
    st.ForEachSite([&](int Z, const rvec3_t& r, bool){ R.push_back(r); Zs.push_back(Z); });
    const size_t nSite=R.size();
    const std::string example="e.g. \"spins\": [1,-1] for an antiparallel pair, [1,1] for parallel, 0 for a non-magnetic site";
    if (o.spins.empty())
        return fail("the saved state is UNPOLARIZED and this run is spin-polarized: restoring it starts at m = 0, a stationary point the SCF "
                    "never leaves, so it would quietly converge non-magnetic -- To fix this, please state `spins`, one per site ("+example+
                    "), to seed the moments on the restored charge, or start cold (drop restartFrom)");
    if (o.spins.size()!=nSite)
        return fail("`spins` names "+std::to_string(o.spins.size())+" sites and the structure has "+std::to_string(nSite)+
                    " -- To fix this, please state one per site ("+example+")");
    if (o.imposeSymmetry)
        return fail("restoring an unpolarized state into an IMPOSED polarized run: its blocks are symmetry-adapted, with no site rows to seed "
                    "-- To fix this, please state imposeSymmetry false for this restore (impose on a later stage)");
    const size_t N=saved.blocks.size();
    if (now.blocks.size()!=2*N)
        return fail("the saved state has "+std::to_string(N)+" blocks and this run "+std::to_string(now.blocks.size())+" ("+
                    std::to_string(now.blocks.size()/2)+" per spin) -- To fix this, please restart on the saved run's basis (and k mesh), "
                    "or start cold (drop restartFrom)");
    std::vector<std::vector<size_t>> siteOf(N);
    for (size_t b=0;b<N;b++)
    {
        const SavedBlock& sb=saved.blocks[b];
        const StateBlock& up=now.blocks[b];
        bool sameK=true;
        if (const auto nk=up.extras.find("k"); nk!=up.extras.end())
        {
            const auto sk=sb.extras.find("k");
            sameK = sk!=sb.extras.end() && sk->second.size()==nk->second.size();
            for (size_t i=0;sameK && i<nk->second.size();i++) sameK = std::fabs(sk->second[i]-nk->second[i])<=1e-10;
        }
        if (sb.D.rows()!=up.n() || !sameK || (!sb.irrep.empty() && sb.irrep!=up.Label()))
            return fail("saved block "+std::to_string(b)+" is not this run's block "+std::to_string(b)+" (its size, irrep or k differ) -- "
                        "To fix this, please restart on the saved run's basis (and k mesh), or start cold (drop restartFrom)");
        siteOf[b]=FunctionSites(up, R);
        if (siteOf[b].empty())
            return fail("this run's basis does not say which site each function sits on (it cannot label its functions: a plane-wave basis), so a per-site "
                        "seed has nowhere to go -- To fix this, please start cold (drop restartFrom)");
    }

    // Each site's zeta, from the seed library (the pair the polarized SAD seed plants).
    const ChargeDensity::SeedKey& key=GetSetup().seedKey;
    const std::vector<int> targets=ChargeDensity::IonicSADTargets(&st, key);
    std::vector<double> zeta(nSite, 0.0);
    for (size_t A=0;A<nSite;A++)
    {
        if (o.spins[A]==0) continue;
        if (o.spins[A]!=1 && o.spins[A]!=-1)
            return fail("`spins` entry "+std::to_string(A)+" is "+std::to_string(o.spins[A])+" -- To fix this, please state +1, -1 or 0");
        const int Z=Zs[A];
        const std::string db=ChargeDensity::SeedLibrary(key, Z);
        int Nval=targets.size()==nSite ? targets[A] : -1;
        if (Nval<=0 || !ChargeDensity::HasAtomicSpinPair(Z, key.functional, db, Nval, key.Q(Z))) Nval=-1;
        if (!ChargeDensity::HasAtomicSpinPair(Z, key.functional, db, Nval, key.Q(Z)))
            return fail("site "+std::to_string(A)+" ("+thePeriodicTable().GetSymbol(Z)+") is stated magnetic, but the seed library holds no "
                        "spin pair for it -- To fix this, please state 0 for it, or generate the entry (CLIapps/valgen)");
        const auto [rup, rdn]=ChargeDensity::GetAtomicSpinPair(Z, key.functional, db, Nval, key.Q(Z));
        const double nu=rup.Charge(), nd=rdn.Charge();
        zeta[A]=(nu-nd)/(nu+nd);
        // Each spin's on-site weight (1 +- s zeta)/2 must be >= 0: a library pair has |zeta| <= 1 by construction; refuse, never clip.
        if (!(std::fabs(zeta[A])<=1.0))
            return fail("site "+std::to_string(A)+": the library pair gives zeta "+std::to_string(zeta[A])+", outside [-1, 1] -- a broken "
                        "seed-library entry; To fix this, please state 0 for the site, or regenerate the entry (CLIapps/valgen)");
    }

    // Split every block, and measure the moment that results: m_A = sum_b w_b Re Tr_A[(D_up - D_dn) S] over site A's rows.  (D_up - D_dn
    // is non-zero only on A's own block, so the full-row trace and the on-site-block trace are the same number.)
    std::vector<double> m(nSite, 0.0);
    std::vector<SavedBlock> widened(2*N);
    for (size_t b=0;b<N;b++)
    {
        const SavedBlock& sb=saved.blocks[b];
        const StateBlock& r=now.blocks[b];
        const std::vector<size_t>& site=siteOf[b];
        const size_t n=r.n();
        SavedBlock u=sb, d=sb;
        u.C=SavedMatrix(); d.C=SavedMatrix(); u.eps.clear(); u.f.clear(); d.eps.clear(); d.f.clear();   // the orbitals were the unpolarized run's
        u.ms=std::int64_t(now.blocks[b].irrep.ms);
        d.ms=std::int64_t(now.blocks[b+N].irrep.ms);
        // each spin's share of the saved D, at the saved block's own scalar
        auto sz=[&](size_t a, size_t c){ return site[a]==site[c] ? o.spins[site[a]]*zeta[site[a]] : 0.0; };
        u.D=sb.D.Weighted([&](size_t a, size_t c){ return 0.5*(1.0+sz(a,c)); });
        d.D=sb.D.Weighted([&](size_t a, size_t c){ return 0.5*(1.0-sz(a,c)); });
        const mat_t<dcmplx> Sb = r.real ? mat_t<dcmplx>(r.Overlap<double>().Ref()) : mat_t<dcmplx>(r.Overlap<dcmplx>().Ref());   // read once per block
        for (size_t a=0;a<n;a++)
        {
            if (o.spins[site[a]]==0) continue;
            dcmplx t=0.0;
            for (size_t c=0;c<n;c++)
            {
                const dcmplx S = Sb(c,a);
                t+=(u.D(a,c)-d.D(a,c))*S;
            }
            m[site[a]]+=r.weight*t.real();
        }
        widened[b]=std::move(u);
        widened[b+N]=std::move(d);
    }
    saved.blocks=std::move(widened);
    // The saved fingerprint now describes the widened state: its spin group and its per-block keys are this run's (each block checked above).
    for (const char* k : {"blocks.ms", "blocks.n", "blocks.k", "blocks.weight"})
        if (auto it=now.fp.refuseNum.find(k); it!=now.fp.refuseNum.end()) saved.fingerprint.refuseNum[k]=it->second;
    for (const char* k : {"spinGroup", "blocks.irrep"})
        if (auto it=now.fp.refuseStr.find(k); it!=now.fp.refuseStr.end()) saved.fingerprint.refuseStr[k]=it->second;

    std::ostringstream sp, mo;
    report::json detail=report::json::array();
    for (size_t A=0;A<nSite;A++)
    {
        sp<<(A?",":"")<<o.spins[A];
        mo<<(A?",":"")<<std::setprecision(4)<<m[A];
        detail.push_back({{"site",A},{"element",thePeriodicTable().GetSymbol(Zs[A])},{"spin",o.spins[A]},{"zeta",zeta[A]},{"startMoment",m[A]}});
    }
    policy::Report("SpinWiden", "the unpolarized saved state widened to polarized, seeded by the stated spins ["+sp.str()+"]: starting site "
                   "moments ["+mo.str()+"] (Tr over each site's function rows of (D_up - D_dn) S)", policy::Verdict::Choose,
                   "restartFrom an unpolarized state with spins stated: rho_up = rho_dn = rho/2, then each stated site's own block split by the "
                   "seed library's Hund polarization", std::nullopt, detail);
    return O::Ok("spinGroup: an UNPOLARIZED state widened, seeded by the stated spins ["+sp.str()+"] (starting site moments ["+mo.str()+"])");
}

Outcome<RestartSummary, RestartRefusal> Calculation::JudgeRestart(SavedState& saved, const Smearing& smearing, const std::string& tag) const
{
    using O=Outcome<RestartSummary, RestartRefusal>;
    auto refuse=[&](RestartRefusal r)
    {
        std::cout << tag << "REFUSED ("<<saved.path<<"): "<<r.details<<std::endl;
        return O::Fail(std::move(r));
    };
    if (saved.kind!=StateKind())
        return refuse({RestartRefusal::Why::Kind, "the file holds a "+saved.kind+" state; this is a "+StateKind()+" run"});
    StateRecord now;
    RecordState(now, smearing);
    // THE SPIN GROUP is judged before the fingerprint: a change of it is the user's decision, never the restart's (ruling 2026-12-03).
    std::optional<std::string> widened;
    {
        const auto sg=saved.fingerprint.refuseStr.find("spinGroup");
        const auto ng=now.fp.refuseStr.find("spinGroup");
        if (sg!=saved.fingerprint.refuseStr.end() && ng!=now.fp.refuseStr.end() && sg->second!=ng->second)
        {
            if (sg->second=="Polarized")
                return refuse({RestartRefusal::Why::Mismatch, "spinGroup: the saved state is spin-POLARIZED and this run is unpolarized: restoring it "
                               "would discard its magnetization -- To fix this, please state spin Polarized, or start cold (drop "
                               "restartFrom)"});
            auto w=WidenSavedSpin(saved, now);
            if (!w) return refuse(w.Error());
            widened=w.TakeValue();
        }
    }
    if (!widened && !GetSetup().opts.spins.empty() && !ConsumesSpinsWithoutWidening())
        return refuse({RestartRefusal::Why::Mismatch, "`spins` stated for a "+StateKind()+" restart that widens nothing (the saved state "
                       "is already "+saved.fingerprint.refuseStr["spinGroup"]+"): a "+StateKind()+" reads `spins` only to seed an "
                       "UNPOLARIZED state restored into a polarized run -- To fix this, please drop `spins`"});
    auto multiplicity=[](const StateFingerprint& f){ auto it=f.warmNum.find("spin.multiplicity"); return it==f.warmNum.end() ? std::vector<double>{} : it->second; };
    const bool spinsChanged=widened.has_value() || multiplicity(saved.fingerprint)!=multiplicity(now.fp);
    auto compared=CompareFingerprints(saved.fingerprint, now.fp, StateMigration());
    if (!compared) return refuse(compared.Error());
    std::vector<std::string> warm=compared.TakeValue();
    if (widened) warm.insert(warm.begin(), *widened);   // the widening is the first thing that differs

    // MOVED ATOMS (a geometry step, or a state from a nearby geometry): the saved D is a matrix over the OLD centres' functions,
    // carried onto the new ones as AO coefficients, so it stays as it is (CarryRule::AO, whose table holds the measurement: the N-exact
    // carries all started further from the answer).  Its Tr(D S') is a diagnostic, printed below.
    const FingerprintMigration migrate=StateMigration();
    const double moved=MaxDisplacement(migrate ? migrate(saved.fingerprint, now.fp) : saved.fingerprint, now.fp);
    RestartSummary R{.path=saved.path, .exact=warm.empty(), .warm=std::move(warm), .maxDisplacement=std::max(0.0, moved),
                     .moved=moved>1e-10, .electrons=Electrons(saved, now.blocks), .spinsChanged=spinsChanged};
    std::ostringstream os;
    os<<tag<<(R.exact ? "EXACT RESUME" : "WARM START")<<" from "<<saved.path<<" (saved by '"<<saved.summary.label<<"', "
      <<(saved.summary.converged ? "converged" : "NOT converged")<<" after "<<saved.summary.iterations
      <<" iterations, E="<<std::setprecision(10)<<saved.summary.energy<<"; "<<saved.summary.recipe<<")";
    for (const std::string& d : R.warm) os<<"\n"<<tag<<"  differs: "<<d;
    if (moved>1e-10)
        os<<"\n"<<tag<<"  the density is carried onto the moved basis as AO coefficients (the functions follow their atoms)";
    // THE SAVED STATE'S OWN RESIDUAL (gap 4, user 2026-10-29): even an exact resume starts where the state was SAVED, not at the
    // fixed point.  A density-MIXED run (no [F,D] measured) stops with D a mixture, one undamped Fock away from self-consistency, so
    // its first iteration re-opens that residual (amplified on a soft system).
    const StateSummary& ss=saved.summary;
    if (std::isfinite(ss.densityChange))
    {
        os<<"\n"<<tag<<"  saved at Δρ "<<std::setprecision(3)<<ss.densityChange;
        if (std::isfinite(ss.commutator)) os<<", [F,D] "<<ss.commutator;
        else os<<" by a density-MIXED run (no [F,D]): D is a mixture, so the first Fock re-opens a residual of about that size -- "
                 "amplified on a soft system (β-MnO₂ r015: 40x), where even an exact resume iterates";
    }
    else os<<"\n"<<tag<<"  saved residual not recorded (a format-1.0 state, before 2026-10-30, or a run that measured none)";
    os<<"\n"<<tag<<"  the restored density holds "<<std::setprecision(12)<<R.electrons<<" electrons on this basis";
    std::cout<<os.str()<<std::endl;
    return O::Ok(std::move(R));
}

const RunOptions& Calculation::Options() const {return GetSetup().opts;}

const ChargeDensity::ρ& Calculation::LastAttemptDensity() const
{
    if (!AttemptLeftDensity())
        throw std::logic_error("Calculation::LastAttemptDensity: no SCF attempt has run yet, so there is no density to draw");
    return ProofDensity();
}

const DifferentiableFunction<double>& Calculation::LastAttemptSpinDensity() const
{
    if (!AttemptLeftDensity())
        throw std::logic_error("Calculation::LastAttemptSpinDensity: no SCF attempt has run yet, so there is no spin density to draw");
    return ProofSpinDensity();
}

const DifferentiableFunction<double>& Calculation::AsDifferentiable(const ScalarFunction<double>& f, const char* who)
{
    const auto* df=dynamic_cast<const DifferentiableFunction<double>*>(&f);   // abstract -> abstract (CLAUDE.md cast rule)
    if (!df) throw std::logic_error(std::string(who)+": a density without its gradient face (every density differentiates, H1 2026-12-09)");
    return *df;
}
std::unique_ptr<DifferentiableFunction<double>> Calculation::OwnDifferentiable(std::unique_ptr<ScalarFunction<double>> f, const char* who)
{
    auto* df=dynamic_cast<DifferentiableFunction<double>*>(f.get());   // abstract -> abstract (CLAUDE.md cast rule)
    if (!df) throw std::logic_error(std::string(who)+": a density without its gradient face (every density differentiates, H1 2026-12-09)");
    (void)f.release();   // the same object, now owned through its gradient face
    return std::unique_ptr<DifferentiableFunction<double>>(df);
}

SpinGroup Calculation::StateSpin() const {return GetSetup().opts.spin;}

//====================================================================================================
//  THE TEMPLATE METHOD (tCalculation<T>): Converge, a schedule, one stage, the outcome
//====================================================================================================
template <class T> Outcome<typename tCalculation<T>::Converged, SCFFailure> tCalculation<T>::Converge(const SCFEdit& edit)
{
    SCFParams params=Options().scf;
    if (edit) edit(params);
    (void)ConvergeStage(params);
    if (!Stopped()) CheckFinalMinimum(params);
    if (!Stopped()) FinishSchedule(params);   // a single Converge is a one-stage schedule: the kind's pilot runs after it too (the solid's rasters)
    ReportRunSCF();
    ReportTiming();
    return Result();
}

template <class T> Outcome<typename tCalculation<T>::Converged, SCFFailure> tCalculation<T>::Converge(const std::vector<SCFStage>& schedule, const SCFEdit& edit)
{
    if (schedule.empty())
        throw std::invalid_argument("Calculation::Converge: an EMPTY schedule has no meaning -- pass at least one stage, or call Converge()");
    const bool stageRows = schedule.size()>1;   // a schedule of 2+ stages files each in its own `stages[i]` row: one writer per stage's records
    for (size_t s=0; s<schedule.size(); ++s)
    {
        std::optional<report::Row> stageRow;
        if (stageRows) { stageRow.emplace("stages"); report::Set("stage", (long)s); }
        SCFStage stage=schedule[s];
        if (edit) edit(stage.params);
        try
        {
            if (!stage.edit.Empty()) ApplySetupEdit(stage.edit, s);
            EnterStage(stage, s);
        }
        catch (const policy::Refused& r)   // a deck can reach it: an Outcome, its policy row already filed
        {
            SCFFailure f; f.why=SCFFailure::Why::StageRefused; f.details="schedule stage "+std::to_string(s)+" REFUSED (policy "+r.Name()+"): "+r.what();
            return Outcome<Converged, SCFFailure>::Fail(std::move(f));
        }
        (void)ConvergeStage(stage.params);
        // EVERY stage end is checked (user ruling 2026-12-20 (1)): a saddle is flagged before the next stage carries it.  Only the FINAL
        // stage steps off one (M4): an intermediate stage's saddle is re-examined by the next stage under its own settings.
        if (!Stopped()) { if (s+1==schedule.size()) CheckFinalMinimum(stage.params); else (void)CheckMinimum(stage.params); }
        LeaveStage(s, schedule.size(), stage.params);
        if (Stopped()) { ReportRunSCF(); return Result(); }   // a run-control stop ends the SCHEDULE: no later stage, no pilot
    }
    FinishSchedule(schedule.back().params);
    ReportRunSCF();
    ReportTiming();
    return Result();
}

template <class T> std::optional<policy::MinimumCheckReading> tCalculation<T>::CheckMinimum(const SCFParams&)
{
    if (Options().minimumCheck.value_or(false))
        policy::ReportMinimumNotChecked("minimumCheck is stated, and a "+StateKind()+"'s minimum check is not built yet (doc/MinimumCheckPlan.md)");
    return std::nullopt;
}

template <class T> void tCalculation<T>::CheckFinalMinimum(const SCFParams& params)
{
    using V=policy::MinimumCheckReading::Verdict;
    const size_t cap=policy::MinimumCheckParams{}.maxKicks;
    auto r=CheckMinimum(params);
    for (size_t kick=1; r && r->verdict==V::Saddle && !Stopped(); ++kick)
    {
        if (kick>cap) { policy::ReportSaddleKickCap(*r, cap); break; }
        if (!StepOffSaddle(*r, params, kick)) break;
        (void)ConvergeStage(params);
        if (Stopped()) break;
        r=CheckMinimum(params);
    }
}

std::vector<std::string> CalculationImp::MissingdE_dε() const
{
    return {"["+Tag()+"] a stress needs a periodic cell, and a "+StateKind()+" has none"};
}

SavedState CalculationImp::MakeGeometryCarry() const {return SnapshotState(StateBlocks(true), StateKind());}


rvec3vec_t CalculationImp::MakeForces() const
{
    throw std::logic_error("["+Tag()+"] MakeForces: a "+StateKind()+" has no force face");
}
rmat3_t CalculationImp::MakeStress() const
{
    throw std::logic_error("["+Tag()+"] MakeStress: a stress needs a periodic cell, and a "+StateKind()+" has none");
}

template <class T> std::vector<std::string> tCalculation<T>::DerivativeRefusal(const Hamiltonian::TermGaps& gaps, Derivative d) const
{
    std::vector<std::string> missing;
    for (const auto& g : gaps) missing.push_back(g.why);
    const char* what = d==Derivative::Geometry ? "Pulay, Tr(W dS/dR)" : "Pulay, Tr(W dS/dε)";
    if (!BasisView()) missing.push_back(std::string(what)+": no basis to differentiate");
    else BasisView()->ForEachBlock([&]<class U>(size_t, const BasisSet::Orbital_1E_IBS<U>* b)
    {
        const bool blockGivesPulayNeed = d==Derivative::Geometry ? b->CanPullbackOverlap() : b->CanVirialOverlap();
        if (!blockGivesPulayNeed)
            missing.push_back(std::string(what)+": the basis block "+b->Name()+" gives no "+(d==Derivative::Geometry ? "overlap pullback" : "overlap virial"));
    });
    if (auto why=policy::PartitionForcesRefusal(GetSetup().quadratureMesh)) missing.push_back(*why);   // the mesh's, not a term's
    return missing;
}

template <class T> std::vector<std::string> tCalculation<T>::MissingdE_dR() const
{
    if (!Ham()) throw std::logic_error("["+Tag()+"] MissingdE_dR: no Hamiltonian yet");
    return DerivativeRefusal(Ham()->MissingdE_dR(BasisView(), &StateStructure()), Derivative::Geometry);
}

template <class T> BlockedMatrix tCalculation<T>::MakeEnergyWeightedDensity() const
{
    const auto* wf=Iterator() ? Iterator()->GetWaveFunction() : nullptr;
    if (!wf) throw std::logic_error("["+Tag()+"] MakeEnergyWeightedDensity: no wave function yet (W needs a Converge)");
    return wf->MakeEnergyWeightedDensity();
}

template <class T> rvec3vec_t tCalculation<T>::MakeForces() const
{
    if (!Ham() || !StageDensity()) throw std::logic_error("["+Tag()+"] MakeForces: no converged point yet");
    const BlockedMatrix W=MakeEnergyWeightedDensity();
    return Ham()->RefreshFor(BasisView(), StageDensity()).Forces(W, &StateStructure());
}

template <class T> std::vector<std::pair<double, const Orbitals::Orbital*>> tCalculation<T>::WalkOccupied() const
{
    const auto* wf = Iterator() ? Iterator()->GetWaveFunction() : nullptr;
    if (!wf) throw std::logic_error("["+Tag()+"] WalkOccupied: no wave function yet");
    std::vector<std::pair<double, const Orbitals::Orbital*>> out;
    for (const auto& [irr, os] : wf->OrbitalBlocks())
        for (const auto* o : os.Iterate())
            if (o->IsOccupied()) out.push_back({o->GetEigenEnergy(), o});
    std::sort(out.begin(), out.end(), [](const auto& a, const auto& b){ return a.first < b.first; });   // ascending energy
    return out;
}

template <class T> BlockSaver tCalculation<T>::MakeBlockSaver() const
{
    const auto* wf = Iterator() ? Iterator()->GetWaveFunction() : nullptr;
    if (!wf) throw std::logic_error("["+Tag()+"] no wave function yet (a saved state needs a Converge)");
    const std::shared_ptr<const cd_t> D=wf->MakeChargeDensity();
    const auto* basis=BasisView();
    if (!basis) throw std::logic_error("["+Tag()+"] no basis yet (a saved state needs the graph)");
    return [D, wf, basis](const Irrep& irrep, StateSink& block)
    {
        basis->SaveBlock(irrep, block);   // what the block is
        D    ->SaveBlock(irrep, block);   // its D
        wf   ->SaveBlock(irrep, block);   // its orbitals
    };
}

template <class T> std::vector<StateBlock> tCalculation<T>::StateBlocks(bool withOrbitals) const
{
    if (!BasisView()) throw std::logic_error("["+Tag()+"] no basis yet (a saved state needs the graph)");
    const auto* wf = withOrbitals && Iterator() ? Iterator()->GetWaveFunction() : nullptr;
    if (withOrbitals && !wf) throw std::logic_error("["+Tag()+"] no wave function yet (a saved state needs a Converge)");
    std::vector<StateBlock> out;
    for (Spin s : SpinIrreps(StateSpin()))
        BasisView()->ForEachBlock([&]<class U>(size_t, const BasisSet::Orbital_1E_IBS<U>* blk)
        {
            StateBlock b;
            if constexpr (std::is_same_v<U,double>) b.real=blk; else b.cplx=blk;
            b.overlap=&BasisView()->GetOverlap();
            b.irrep=blk->GetIrrep(s);
            if (wf) b.orbitals=wf->GetOrbitals(b.irrep);
            AddBlockIdentity(b);
            out.push_back(std::move(b));
        });
    return out;
}

void CalculationImp::ReportRunSCF() const
{
    namespace rpt = qchem::report;
    const SCFIterationShares& n=itsIterations;
    rpt::Section total("scfTotal");
    rpt::Set("converged", !Stopped() && !MakeFailure());
    rpt::Set("iterations", (long)n.Total());
    if (n.stopped>0) rpt::Set("stoppedStageIterations", (long)n.stopped);
    if (n.pilot>0)   rpt::Set("pilotIterations", (long)n.pilot);
    if (itsScf)   // the answer's energy: the last SCF's (a pilot's last re-convergence when it re-converged)
    {
        const EnergyBreakdown E=itsScf->GetEnergy();
        rpt::Set("Etot", E.GetTotalEnergy());
        if (const auto e0=E.GetSigmaToZeroEnergy()) rpt::Set("Esigma0", *e0);
    }
    if (n.Total()!=n.stage)   // spelled out where it differs from the final stage's own (no `iters=`: anchordiff sums the per-SCF lines)
    {
        std::cout<<"["<<Tag()<<"] the run's SCF iterations: "<<n.Total()<<" = "<<n.stage<<" (its stage)";
        if (n.stopped>0) std::cout<<" + "<<n.stopped<<" (the stage a policy stopped before it)";
        if (n.pilot>0)   std::cout<<" + "<<n.pilot<<" (the pilot's re-convergences)";
        std::cout<<std::endl;
    }
}

void CalculationImp::ReportTiming()
{
    const size_t it=GraphIterations();
    const size_t n = it>=itsTimedIterations ? it-itsTimedIterations : it;   // a rebuilt iterator restarts its count
    itsTimedIterations=it;
    if (report::TimingWindow::DriverOpen()) { itsTiming.Restart(); return; }   // the driver's report covers this one
    itsTiming.Report(n, "timing", Tag());
}

template <class T> Outcome<typename tCalculation<T>::Converged, SCFFailure> tCalculation<T>::Result() const
{
    using O=Outcome<Converged, SCFFailure>;
    if (std::optional<SCFFailure> f=AttemptFailure()) return O::Fail(std::move(*f));
    return O::Ok(Converged(this));
}

template <class T> Outcome<typename tCalculation<T>::Converged, SCFFailure> tCalculation<T>::ConvergeStage(const SCFParams& params)
{
    if (Stopped()) return Result();   // sticky: a stopped calculation runs no further SCF (its drivers' later stages end here)
    StandOrRebuild(params);   // THE STANDING-GRAPH RULE on the single-stage door: a graph built for another kT is rebuilt from its start first
    const report::Phase censusPhase("scf");   // the cost census's phase (report::Phase): a stage's calls read "scf/...", the build's "setup"
    if (RunStage(params)) StageRan();
    return Result();
}

void CalculationImp::StageRan()
{
    itsAttempted=true;
    itsSaveFailure=Checkpoint(Options().saveStateTo, Tag());
}

std::optional<SCFFailure> CalculationImp::AttemptFailure() const
{
    if (itsStopped)   // FIRST: a stopped SCF is unconverged too, but WHY is the stop (resumable), not the physics
    {
        SCFFailure f; f.why=SCFFailure::Why::StoppedByUser; f.iterations=GraphIterations(); f.details=*itsStopped;
        return f;
    }
    if (std::optional<SCFFailure> f=MakeFailure()) return f;
    if (!itsSaveFailure.empty())
    {
        SCFFailure f; f.why=SCFFailure::Why::StateNotSaved; f.iterations=GraphIterations(); f.details=itsSaveFailure;
        return f;
    }
    return std::nullopt;
}

//----------------------------------------------------------------------------------------------------
//  RUN CONTROL (qchem.RunControl; OpenWork "Run control", user 2026-11-25; design laneG-runcontrol-design.md): the policy layer owns
//  what each command means.  The iterator calls the hook at the end of every iteration and only stops when it says so.
//----------------------------------------------------------------------------------------------------
std::function<bool(size_t)> CalculationImp::RunControlHook()
{
    return [this](size_t iteration) -> bool
    {
        if (itsStopped) return true;   // a pilot or a later Iterate of a stopped calculation ends at its first boundary
        return ApplyRunCommands("at the end of SCF iteration "+std::to_string(iteration), iteration);
    };
}

bool CalculationImp::PollRunControl(const std::string& at)
{
    if (itsStopped) return true;
    return ApplyRunCommands(at, std::nullopt);
}

bool CalculationImp::ApplyRunCommands(const std::string& at, std::optional<size_t> iteration)
{
    const std::shared_ptr<RunControl> control = itsControl ? itsControl : ProcessRunControl();
    if (!control) return false;
    bool stop=false;
    for (RunCommand c : control->Poll())
    {
        if ((c.kind==RunCommand::Kind::SaveAndStop || c.kind==RunCommand::Kind::Checkpoint) && c.path.empty() && Options().saveStateTo.empty())
            c.path=control->DefaultSavePath();   // the run states no saveStateTo: the front end's default place
        stop = ApplyRunCommand(c, at, iteration) || stop;
    }
    return stop;
}

bool CalculationImp::ApplyRunCommand(const RunCommand& c, const std::string& at, std::optional<size_t> iteration)
{
    const std::string tag="["+Tag()+" run control] ";
    using K=RunCommand::Kind;
    switch (c.kind)
    {
    case K::SetThreads:
    {
        const ThreadCounts was=CurrentThreads();
        SetRunThreads(c.threads);
        const ThreadCounts now=CurrentThreads();
        const std::string decided="threads OpenMP "+std::to_string(was.openmp)+" -> "+std::to_string(now.openmp)
                                 +", BLAS "+std::to_string(was.blas)+" -> "+std::to_string(now.blas)+" "+at;
        const std::string why="a run-control command; an output-partitioned loop stays bit-identical, a threaded reduction may move by round-off";
        std::cout<<tag<<decided<<std::endl;
        policy::Report("RunControlThreads", decided, policy::Verdict::Choose, why, std::nullopt,
                       iteration ? report::json{{"openmp",now.openmp},{"blas",now.blas},{"iteration",*iteration}}
                                 : report::json{{"openmp",now.openmp},{"blas",now.blas},{"at",at}});
        return false;
    }
    case K::Checkpoint:
    {
        const std::string path=c.path.empty() ? Options().saveStateTo : c.path;
        if (path.empty()) { std::cout<<tag<<"checkpoint IGNORED "<<at<<": no path given, the run has no saveStateTo and the front end no default"<<std::endl; return false; }
        const std::string err=Checkpoint(path, Tag());   // CK-1: a failed write is reported, and the run goes on
        std::cout<<tag<<"checkpoint "<<at<<": "<<(err.empty() ? "state saved to "+path : err)<<std::endl;
        return false;
    }
    case K::Stop:
    case K::SaveAndStop:
    {
        std::string saved="no state saved";
        if (c.kind==K::SaveAndStop)
        {
            const std::string path=c.path.empty() ? Options().saveStateTo : c.path;
            if (path.empty()) saved="no state saved (no path given, the run has no saveStateTo and the front end no default)";
            else if (const std::string err=Checkpoint(path, Tag()); err.empty()) saved="state saved to "+path;
            else saved=err;
        }
        itsStopped="STOPPED by run control ("+Name(c.kind)+") "+at+"; "+saved;
        std::cout<<tag<<*itsStopped<<std::endl;
        ReportSCFStopped("["+Tag()+"] "+*itsStopped);   // a test main makes it a failure of the running test
        return true;
    }
    }
    return false;
}

// A RUN THAT STARTS AT ITS SAVED STATE STARTS PULAY AT ONCE (OpenWork §3, 2026-10-29; the field-mixer twin of "a restart enters the Ladder at
// its GDM rung").  Plain-Kerker priming exists because a history built far from the fixed point is unstable; such a run starts AT it, where
// priming only hands a soft mode undamped-ish steps: beta-MnO2 A1AFM r015 walked 0.29 Ha away and took 23 iterations back with pulayStart 5,
// 4 with 0.  The history itself is NOT saved (qchem.SolidState: a WARM restart's old residuals extrapolate onto the old fixed point); it is
// rebuilt in two steps.  It lived in tSCFIterator::Iterate until 2026-11-19 (a policy inside a library).  A STATED start WINS, with a warning
// (user ruling 2026-11-19; until 2026-12-28 this rule overrode it).
SCFParams CalculationImp::RestoredStartMixing(const SCFParams& params, const SCFParams& resolved)
{
    const bool first=itsAtSavedStatePending;
    itsAtSavedStatePending=false;
    if (!first) return resolved;
    const RestoredPulay p=ChooseRestoredPulay(params, resolved);
    if (p.decided.empty()) return p.params;   // no Pulay history, or none to prime: nothing was decided
    std::cout<<"["<<Tag()<<" policy] RestoredPulayStart: "<<p.decided<<"; why: "<<p.why<<std::endl;
    policy::Report("RestoredPulayStart", p.decided, p.statedKept ? policy::Verdict::Warn : policy::Verdict::Choose, p.why, std::nullopt,
                   report::json{{"pulayStart", p.params.PulayStart}, {"stated", p.statedKept}});
    return p.params;
}

CalculationImp::RowObserver CalculationImp::KeepingLastRow(RowObserver forward)
{
    return [this, forward=std::move(forward)](const SCFIterator::IterationRow& row)
    {
        KeepLastRow(row);
        if (forward) forward(row);
    };
}

// basis.functions (CleanCode D-USAGE-LABELS, user ruling 2026-12-03 option A; filed by the build, controller 2026-12-03): per spatial block, one row per function in the block's
// order -- the heat map's row labels.  A label's centres are geometry; the report numbers them by the run's own sites (index, element).
static report::json FunctionsJson(const WaveFunction::BasisLabels& labels, const Structure& st)
{
    std::vector<rvec3_t> R; std::vector<int> Z;
    for (const Site& s : st.Sites()) { R.push_back(s.R); Z.push_back(s.Z); }
    auto siteOf=[&](const rvec3_t& c)->long
    {
        for (size_t a=0;a<R.size();a++) if (norm(R[a]-c)<1e-6) return (long)a;
        return -1;                                                    // not one of the run's sites (cannot happen for an atom-centred basis)
    };
    report::json out=report::json::object();
    for (const auto& b : labels)
    {
        if (!b.labels) { out[b.irrep]="none"; continue; }
        report::json rows=report::json::array();
        for (size_t i=0;i<b.labels->size();i++)
        {
            const BasisSet::FunctionLabel& f=(*b.labels)[i];
            report::json sites=report::json::array(), elems=report::json::array();
            for (const rvec3_t& c : f.centres)
            {
                const long a=siteOf(c);
                sites.push_back(a);
                elems.push_back(a>=0 ? thePeriodicTable().GetSymbol(size_t(Z[size_t(a)])) : std::string("?"));
            }
            report::json row{{"index",(long)i},{"sites",sites},{"elements",elems},{"l",f.l}};
            if (!f.component.empty()) row["component"]=f.component;
            if (!f.exponents.empty()) row["exponents"]=f.exponents;
            if (!f.radial.empty())    row["radial"]=f.radial;
            rows.push_back(std::move(row));
        }
        out[b.irrep]=std::move(rows);
    }
    return out;
}

void CalculationImp::ReportBasisUsage()
{
    itsUsageHistory.ReportThinning();   // the policy row, at the caller's cursor (beside the stage's other policy rows)
    report::Scope scf("scf");           // the SCF's own fact, one level in, as its result (D-REPORT-TREE-REVIEW, controller 2026-12-03)
    report::Scope usage("basisUsage");
    itsUsageHistory.File();
}

void CalculationImp::ReportBasisFunctions(const WaveFunction::BasisLabels& labels)
{
    report::Scope basis("basis");   // merges into the build's basis (a Scope renders only what it adds)
    report::Set("functions", FunctionsJson(labels, StateStructure()));
}

std::string CalculationImp::LastIterateGates() const
{
    return itsLastRow ? "; the last iterate: "+itsLastRow->GatesText() : std::string();
}

void CalculationImp::RecordResidual(StateSummary& s, const std::string& densityLabel) const
{
    if (!itsLastRow) return;
    s.commutator   =itsLastRow->ValueOf("[F,D]");
    s.densityChange=itsLastRow->ValueOf(densityLabel);
}

CalculationImp::~CalculationImp() = default;

double CalculationImp::ProofCharge() const
{
    if (!itsDensity) throw std::logic_error("["+Tag()+"] ProofCharge: no stage has kept a density (KeepStageDensity)");
    return itsDensity->GetTotalCharge();
}
EnergyBreakdown CalculationImp::ProofEnergyTerms() const
{
    if (!itsScf) throw std::logic_error("["+Tag()+"] ProofEnergyTerms: no iterator");
    return itsScf->GetEnergy();
}

const DifferentiableFunction<double>& CalculationImp::ProofSpinDensity() const
{
    if (!itsSpinDensity) throw std::logic_error("["+Tag()+"] ProofSpinDensity: no SCF stage has kept an m(r) yet (KeepSpinDensity)");
    return *itsSpinDensity;
}

const Blocked_LASolver& CalculationImp::Frames() const
{
    if (!itsFrames)
    {
        if (!itsBasis) throw std::logic_error("["+Tag()+"] the run's frames were asked for with no basis built");
        const policy::OrthoFloorInputs floor=FramesOrthoFloor();
        const OrthoChoice choice=policy::OrthoDropFloor(FramesOrtho(), floor, itsBasis->GetOverlapSpectrum());   // Auto's per-block lambda_min
        itsFrames=std::make_unique<const Blocked_LASolver>(itsBasis->GetOverlapSpectrum(), choice);
        policy::ReportOrthoDropFloor(choice, floor, *itsFrames);
        if (itsFrames->DroppedModes()>0) { report::Scope ortho("ortho"); itsFrames->ReportConditioning(); }   // conditioning, ONCE
    }
    return *itsFrames;
}

std::vector<ErrorSource> CalculationImp::FiniteErrorSources(bool xcMesh, const Hamiltonian::CoulombRoute& c)
{
    using namespace Hamiltonian;
    std::vector<ErrorSource> s;
    if (UsesCoulombFitBasis(c)) s.push_back(ErrorSource::CoulombFit);   // RI-J HF's too
    if (!xcMesh) return s;   // HF: no mesh, and its J is the four-centre one or that fit's
    s.push_back(ErrorSource::XCMesh);
    const bool jOnPoints = c.route!=HartreeRoute::Exact && !UsesCoulombFitBasis(c);
    if (jOnPoints) s.push_back(ErrorSource::HartreeMesh);
    if (jOnPoints && (c.solver==CoulombSolver::Auto || c.solver==CoulombSolver::RadialPoisson)) s.push_back(ErrorSource::HartreeLMax);
    return s;
}

std::shared_ptr<const NearNullSubspace> CalculationImp::NearNullTrace() const
{
    if (!itsNearNullTraceAsked)
    {
        if (!itsBasis) throw std::logic_error("["+Tag()+"] the nnW column's subspace was asked for with no basis built");
        itsNearNullTraceAsked=true;
        if (const auto why=NoNearNullTraceBecause()) policy::ReportNoNearNullTrace(*why);
        else                                         itsNearNullTrace=policy::NearNullTrace(Frames());   // the KEPT spans (user 2026-12-19)
    }
    return itsNearNullTrace;
}

//====================================================================================================
//  THE START (V-CALC-IMP §C/§D)
//====================================================================================================
void CalculationImp::ArmStartHistory(const SavedState& state, const RestartSummary& judged, double kT)
{
    itsStartHistory=state.gdmHistory;
    itsStartHistoryArmed=true;
    itsStartHistoryIn=policy::GDMHistoryInputs{};
    itsStartHistoryIn.saved=state.gdmHistory.has_value();
    if (state.gdmHistory)
    {
        itsStartHistoryIn.pairs=state.gdmHistory->Pairs();
        itsStartHistoryIn.savedModel=state.gdmHistory->model;
        if (state.gdmHistory->blocks.size()>1)   // one block fits either partition: its partition is unset
        {
            bool joint=false;
            for (const auto& sp : state.gdmHistory->spaces) joint = joint || sp.blocks.size()>1;
            itsStartHistoryIn.savedJoint=joint;
        }
    }
    itsStartHistoryIn.kT=kT;
    itsStartHistoryIn.exact=judged.exact;
    itsStartHistoryIn.maxDisplacement=judged.maxDisplacement;
}

std::optional<SCFAccelerators::GDMHistory> CalculationImp::KeepStartHistory(const AcceleratorOptions& asked, SCFAccelerators::Type t, double kT)
{
    // CONSUMED AT THE FIRST OFFER (controller review 2026-12-24): the file's pairs describe the state as saved, and this run has learned
    // newer curvature by any later stage.
    if (!itsStartHistoryArmed) return std::nullopt;
    itsStartHistoryArmed=false;
    std::optional<SCFAccelerators::GDMHistory> saved=std::move(itsStartHistory);
    itsStartHistory.reset();
    using T=SCFAccelerators::Type;
    using GDMP=SCFAccelerators::GDMParams;
    policy::GDMHistoryInputs in=itsStartHistoryIn;
    in.kT=kT;
    in.gdm=t==T::GDM || t==T::Ladder;
    const AcceleratorOptions::GDM& stated=t==T::GDM ? asked.gdm : asked.ladder.gdm;
    in.statedPRCG=stated.direction && *stated.direction==GDMP::Direction::PolakRibiereCG;
    in.partitionStated=stated.partition.has_value();
    in.runsJoint=stated.partition.value_or(StageGDMPartition)==GDMP::Partition::Joint;   // the partition the stage WILL run
    if (!policy::KeepGDMHistory(in) || !saved) return std::nullopt;
    return saved;
}

void CalculationImp::AdoptStartHistory(SCFAccelerators::SCFAccelerator& a, const std::optional<SCFAccelerators::GDMHistory>& kept)
{
    if (kept && !a.AdoptGDMHistory(*kept))
        throw std::logic_error("AdoptStartHistory: policy kept the history, the direction rule gave the stage L-BFGS, and its GDM did not take it");
}

bool CalculationImp::RestoredStartOnGDM(bool sameGeometry, double kT)
{
    const bool gdm=sameGeometry && kT==0.0;
    const std::string why =
        gdm           ? "a same-geometry start at kT = 0, exact or warm, is at or next to the answer (user 2026-10-21; warm starts by the "
                        "ruling of 2026-12-16 on OpenWork 3H; measured NaF coarse->fine 9 -> 2 iterations, H2O / O2 / O equal or one fewer)"
      : !sameGeometry ? "an atom moved since the state was saved: the guidelines after a move are work in progress"
      :                 "a smeared stage (kT > 0) restored from an integer state would let GDM engage at integer occupations and never "
                        "apply the smearing (Si k222 kT 0.02: 6 mHa off the cold smeared run)";
    policy::Report("RestoredStartRung", gdm ? "a Ladder enters at its GDM rung" : "a Ladder starts on its first rung", policy::Verdict::Choose, why);
    return gdm;
}

void CalculationImp::ChooseStageGDMDirection(SCFAccelerators::AcceleratorParams& p, StageStart start, bool historyKept,
                                             const AcceleratorOptions& asked, SCFAccelerators::Type t)
{
    using GDMP=SCFAccelerators::GDMParams;
    const bool fresh=start==StageStart::Fresh, pilotRound=start==StageStart::PilotRound;
    const bool lbfgs=fresh || pilotRound || historyKept;
    const GDMP::Direction direction=lbfgs ? GDMP::Direction::LBFGS : GDMP::Direction::PolakRibiereCG;
    const GDMP::Partition partition=StageGDMPartition;
    auto apply=[&](std::optional<GDMP>& g, const AcceleratorOptions::GDM& stated)
    {
        if (!g) return;
        if (!stated.direction) g->DirectionModel=direction;
        if (!stated.partition) g->BlockPartition=partition;
    };
    apply(p.gdm, asked.gdm);
    apply(p.ladderGdm, asked.ladder.gdm);
    using T=SCFAccelerators::Type;
    if (t!=T::GDM && t!=T::Ladder) return;   // no GDM in this accelerator: nothing was decided that runs
    const AcceleratorOptions::GDM& stated=t==T::GDM ? asked.gdm : asked.ladder.gdm;
    const std::optional<GDMP>& g=t==T::GDM ? p.gdm : p.ladderGdm;
    if (!g) return;
    auto name=[](GDMP::Direction d){ return d==GDMP::Direction::LBFGS ? "L-BFGS" : "PR-CG"; };
    auto part=[](GDMP::Partition q){ return q==GDMP::Partition::Joint ? "Joint" : "PerBlock"; };
    const std::string decided=std::string(name(g->DirectionModel))+" x "+part(g->BlockPartition)
                             +(fresh ? " (a cold stage)" : pilotRound  ? " (a pilot round on changed grids)"
                                                          : historyKept ? " (a restored stage that keeps its saved history)"
                                                                        : " (a restored stage with no saved history kept)")
                             +(stated.direction || stated.partition ? ", the stated part kept" : "");
    const std::string why = fresh
        ? "a cold stage descends far, where L-BFGS x Joint saves iterations (short tier on main 635f2dd9b: 24 tests fewer, 5 more, summed "
          "1008 -> 771; panel 33/33); user ruling 2026-12-23, option (c)"
        : pilotRound
        ? "the pilot changed the grids, so H moved and the stage re-converges.  Measured on solids only: on ten at kT = 0 L-BFGS without history took fewer "
          "iterations than PR-CG on three (O2 triplet 159 -> 14, LiCoO2 PBE+U Gamma 32 -> 24, Si k222 15 -> 10), as many on seven, more on "
          "none (single rounds: 9 fewer, 8 equal, 3 more by 1-2); user ruling 2026-12-26, \"Yes, L-BFGS\""
        : historyKept
        ? "policy RestoredGDMHistory kept the saved L-BFGS pairs, so the L-BFGS starts with the saving run's curvature: never more "
          "iterations than PR-CG on the kept restores measured (H2O, O2, O2 D2h mesh change 3 -> 2; Si k222 Ecut 20 -> 30 unpol and pol "
          "4 -> 3; O atom, H2O moved 0.02 bohr, LiCoO2 PBE+U Gamma tie, LiCoO2's [F,D] 40x lower at iteration 2); user ruling 2026-12-24, "
          "\"Yes, use L-BFGS\""
        : "no saved history kept (policy RestoredGDMHistory says why): a restored stage starts at or next to the answer, where L-BFGS "
          "without pairs costs iterations (H2O moved restore 6 -> 8, O atom 4 -> 5, Si k222 4 -> 6) and PR-CG keeps them; user rulings "
          "2026-12-23, option (c), and 2026-12-24";
    policy::Report("StageGDMDirection", decided, policy::Verdict::Choose,
                   why+(stated.direction || stated.partition ? "; a stated direction or partition always wins" : ""));
}

void CalculationImp::ArmStart(bool exact, bool sameGeometry, double kT, SCFAccelerators::Type t)
{
    itsStartExact=exact;
    itsStartSameGeometry=sameGeometry;
    itsStart=StageStart::Restored;
    itsStartOnGDM=RestoredStartOnGDM(sameGeometry, kT) && t==SCFAccelerators::Type::Ladder;   // the rung is a Ladder's: another accelerator has none
}

std::optional<RestartRefusal> CalculationImp::RestoreSkeleton(const std::string& path, const RestoreSteps& steps,
                                                              const std::function<std::optional<RestartRefusal>(SavedState)>& build)
try
{
    auto saved=steps.read(path);
    if (!saved)
    {
        if (!steps.view) std::cout<<steps.tag<<"REFUSED ("<<path<<"): "<<saved.Error().details<<std::endl;
        return saved.Error();
    }
    // A STATE SIZED FOR THIS TARGET: an unsized setup adopts the saved state's grids (the kind's SizedBySavedState), so an exact resume
    // never re-pilots.  A restart files it as the kind's policy row; a view, which runs no SCF, records it.
    std::string why;
    if (steps.adopt(*saved, why))
    {
        if (steps.view) report::Set("adopted", why);
        else
        {
            policy::Report(steps.adoptRow, steps.adoptDecided, policy::Verdict::Choose, why);
            std::cout<<steps.tag<<"adopting "<<why<<std::endl;
        }
    }
    return build(saved.TakeValue());
}
catch (const policy::Refused& r)   // a policy refused to BUILD this run from a usable state (RestartRefusal::Why::RunRefused)
{
    std::cout<<steps.refusedTag<<" REFUSED ("<<path<<"): "<<r.what()<<std::endl;
    return RestartRefusal{RestartRefusal::Why::RunRefused, r.what(), r.Name()};
}

//====================================================================================================
//  THE STAGE TAIL (V-CALC-IMP step D): what every kind did on its iterator alike, through its scalar-free face
//====================================================================================================
void CalculationImp::WireIterator(RowObserver observer)
{
    SCFIterator::SCFIterator* it=IteratorFace();
    if (!it) throw std::logic_error(Tag()+": WireIterator with no iterator built");
    it->SetObserver(std::move(observer));
    it->SetBoundaryHook(RunControlHook());   // run control (qchem.RunControl): stop / save / threads at each iteration's end (the pilot's too)
}

void CalculationImp::WireIteratorToCaller()
{
    ForgetLastRow();
    WireIterator(KeepingLastRow([this](const SCFIterator::IterationRow& row){ if (IterationObserver()) IterationObserver()(row); }));
}

bool CalculationImp::IterateGraph(const SCFParams& params, const SCFParams& resolved, bool restoredStage)
{
    SCFIterator::SCFIterator* it=IteratorFace();
    if (!it) throw std::logic_error(Tag()+": IterateGraph with no iterator built");
    WatchOffManifold(restoredStage, params.SmearingkT);   // policy RestoredOffDirectMinManifold's watch, every kind
    const bool ok=it->Iterate(RestoredStartMixing(params, resolved));   // the exact-resume Pulay policy
    if (itsLastRow && it->FDAtReturnedState()) itsLastRow->TakeReturnedFD(*it->FDAtReturnedState());   // the last iterate is judged where it ended
    CountStageIterations(it->GetIterationCount());   // the stage's own; a pilot adds its re-convergences (CountPilotIterations)
    policy::ReportGDMEnergyFloor(it->EnergyFloor());   // the line search's energy-floor switch, if this stage reached it
    policy::ReportFDFloor(it->FDFloorAtStop(), params.MinFD);   // a stop the [F,D] roundoff floor governed (OpenWork row 381)
    policy::ReportFDFloorContraction(it->LastFDFloor(), params.MinFD);   // the J/K share: reported and warned (ruling (c))
    ReportStageSymmetryHealth();
    return ok;   // a stage the watch stopped answers false here; the kind goes cold after its own result (GoColdIfOffManifold)
}

// THIS SCF's OWN RESULT, where it ended (user ruling 2026-12-17, option (c)): a pilot round files its own in its round's row, and the run's
// total is ReportRunSCF's.  The converged flag is the ITERATOR's (every gate it ran met), never Iterate's return, which reads the drho gate
// alone: until 2026-12-23 the atom filed that one, so an atom stage capped with drho met read CONVERGED.
void CalculationImp::ReportStageResult(double energyTarget)
{
    if (!itsScf) throw std::logic_error("["+Tag()+"] ReportStageResult: no iterator");
    ReportResult(Tag(), itsScf->Converged(), GraphIterations(), ProofCharge(), itsScf->GetEnergy(), LastRow(), energyTarget);
    ReportBasisUsage();   // scf.basisUsage: usage + its history (CleanCode D-EMITAT-LOOP)
}

void CalculationImp::WatchOffManifold(bool restoredStage, double kT)
{
    itsRetreatStopAt.reset();
    if (!restoredStage || kT!=0.0) return;   // the policy's scope: a restored kT = 0 stage (a smeared stage never arms GDM's rung)
    SCFIterator::SCFIterator* it=IteratorFace();
    if (!it) throw std::logic_error(Tag()+": WatchOffManifold with no iterator built");
    const SCFAccelerators::SCFAccelerator* acc=Accelerator();
    it->SetBoundaryHook([this, acc, runControl=RunControlHook()](size_t iteration) -> bool
    {
        if (runControl(iteration)) return true;
        if (!acc || !acc->RetreatedOffDirectMin()) return false;
        itsRetreatStopAt=iteration;
        return true;
    });
}

std::optional<bool> CalculationImp::GoColdIfOffManifold(SCFRecipe recipe, const SCFParams& params)
{
    if (!itsRetreatStopAt) return std::nullopt;
    const size_t n=*itsRetreatStopAt;
    itsRetreatStopAt.reset();
    const SCFIterator::SCFIterator* it=IteratorFace();
    const size_t stopped=it ? it->GetIterationCount() : 0;
    const std::string health="the restored kT = 0 stage STOPPED at the end of iteration "+std::to_string(n)+": its Ladder retreated off "
                             "GDM (the fill shares a partly filled degenerate level, outside GDM's integer-occupation manifold)";
    std::cout<<"["<<Tag()<<"] "<<health<<std::endl;
    {
        report::Scope scope("restoredStageStopped");   // the stopped stage's HEALTH, beside its scf record
        report::Set("iteration", (long)n);
        report::Set("why", health);
    }
    policy::Report("RestoredOffDirectMinManifold",
                   "a NEW stage on the COLD recipe (accelerator Null, Pulay on D) from the stopped stage's density, not the Ladder",
                   policy::Verdict::Choose,
                   "the restored density left GDM's integer-occupation manifold at iteration "+std::to_string(n)+", so GDM's warm start "
                   "cannot use it: the Ladder retreated to DIIS, which limit-cycled or crawled beside a linear step (LiCoO2 PBE k222: not "
                   "converged at 80; the cold recipe 47)");
    RecipeKnobs cold=FillRecipeKnobs(recipe, SCFStageKind::Carried, params);   // the cold recipe: Null + the Auto mixer
    cold.params.NMaxIter = params.NMaxIter>n ? params.NMaxIter-n : 1;   // the run's NMaxIter holds over both stages
    const bool ok=RunColdStage(cold.params, std::move(cold.deviations),
                               "policy RestoredOffDirectMinManifold: the restored stage left GDM's manifold at iteration "+std::to_string(n));
    // ONE KIND, ONE RULE (controller 2026-12-17, the V-CALC-IMP odd-man-out notes): the stopped stage's iterations are the run's, as a
    // stopped pilot round's are the pilot's.  Counted after the cold stage, whose own count restarts the shares.
    CountStoppedStageIterations(stopped);
    return ok;
}

void CalculationImp::ReportStageSymmetryHealth()
{
    const SCFIterator::SCFIterator* it=IteratorFace();
    if (!it) return;
    policy::ReportDegenerateIntegerFill(it->DegenerateIntegerFills(), StateKind(), Options());   // a degenerate level split by integers: warn + advise
    policy::ReportFlatDirection(it->DegenerateIntegerFills(), it->Converged(),   // ...and a stage that then stopped unconverged: its health
                                itsLastRow ? std::optional<double>(itsLastRow->ValueOf("[F,D]")) : std::nullopt);
}

std::optional<SCFFailure> CalculationImp::IteratorFailure(size_t iterations) const
{
    const SCFIterator::SCFIterator* it=IteratorFace();
    if (it && it->Converged()) return std::nullopt;
    SCFFailure f;
    if (!it) { f.details=Tag()+": no SCF has run yet (Prepare'd, not converged)"; return f; }
    const bool refused=!it->UnphysicalStop().empty();
    const bool noDescent=!refused && !it->NoDescentStop().empty();
    f.why        = refused ? SCFFailure::Why::UnphysicalEnergy : noDescent ? SCFFailure::Why::NoDescent : SCFFailure::Why::NotConverged;
    f.iterations = iterations;
    f.lastEnergy = it->GetEnergy().GetTotalEnergy();
    f.details    = refused ? it->UnphysicalStop() : noDescent ? it->NoDescentStop()
                 : "the SCF did not converge in "+std::to_string(f.iterations)+" iterations";
    if (!refused && !noDescent) f.details += LastIterateGates();
    // THE TRUE ENERGY BESIDE THE ROW'S (user 2026-12-18): the last row may be the first-order E_T, which was misread as the answer.
    f.details += "; "+SCFIterator::StopEnergyText(f.lastEnergy, itsLastRow && itsLastRow->energyIsTaylor
                                                                ? std::optional<double>(itsLastRow->ValueOf("Etotal")) : std::nullopt);
    return f;
}

void CalculationImp::AdoptHamiltonian(std::unique_ptr<Hamiltonian::Hamiltonian> h)
{
    itsScf.reset();          // the iterator over the previous Hamiltonian dies first
    itsHam=std::move(h);
}
void CalculationImp::AdoptIterator(std::unique_ptr<SCFAccelerators::SCFAccelerator> accel,
                                   const std::function<std::unique_ptr<SCFIterator::SCFIterator>(SCFAccelerators::SCFAccelerator*)>& make,
                                   const std::function<void()>& handOff)
{
    if (!itsHam) throw std::logic_error(Tag()+": AdoptIterator before AdoptHamiltonian -- an iterator needs the run's Hamiltonian");
    // Declared accelerator FIRST, so an unwinding (\a make throws) frees them in the graph's order too: the iterator, then its accelerator.
    auto prevAccel=SwapAccelerator(std::move(accel));       // alive while prevScf (and its wave function) still point at it
    auto prevScf  =std::move(itsScf);                       // alive until the hand-off has read it
    itsScf=make(Accelerator());
    if (itsScf) itsScf->SetNearNullTrace(NearNullTrace());   // the nnW column, every kind's (after the kind's own layout)
    if (itsScf) itsScf->SetErrorTrace(ErrorTrace());         // the error/ε columns, likewise
    if (handOff) handOff();
    prevScf.reset();                                        // the previous iterator first,
    prevAccel.reset();                                      // then the accelerator it pointed at
}
void CalculationImp::TearDownGraph()
{
    itsScf.reset();
    itsHam.reset();
    SwapAccelerator(nullptr);
    itsDensity.reset();       // the stage's rho(r) and m(r) read the basis the kind is about to drop, as the iterator did
    itsSpinDensity.reset();
}

void CalculationImp::AdoptBasis(std::unique_ptr<BasisSet::BasisSet> b)
{
    if (itsScf || itsHam || itsDensity)
        throw std::logic_error("["+Tag()+"] AdoptBasis: the graph or a stage density still points at the run's basis (TearDownGraph first)");
    ForgetFrames();
    itsBasis=std::move(b);
}

// The typed graph calls: forward to the owner's, keeping the typed views in step (no cast: each view is the pointer as it was made).
template <class T> std::unique_ptr<ChargeDensity::ρ> tCalculation<T>::MakeIterateDensity() const
{
    if (!Iterator() || Iterator()->GetIterationCount()==0)
        throw std::logic_error(Tag()+": MakeIterateDensity: no iteration has run yet (a prepared run samples from its first observer row on)");
    return Iterator()->GetWaveFunction()->MakeChargeDensity();
}

template <class T> std::unique_ptr<DifferentiableFunction<double>> tCalculation<T>::MakeIterateSpinDensity() const
{
    if (!Iterator() || Iterator()->GetIterationCount()==0)
        throw std::logic_error(Tag()+": MakeIterateSpinDensity: no iteration has run yet");
    const auto* wf=Iterator()->GetWaveFunction();
    if (wf->GetSpinGroup()==SpinGroup::Polarized) return OwnDifferentiable(wf->GetSpinDensity(), "tCalculation::MakeIterateSpinDensity");
    return std::make_unique<ZeroField>();
}

template <class T> void tCalculation<T>::AdoptHamiltonian(std::unique_ptr<ham_t> h)
{
    itsScfView=nullptr;
    itsHamView=h.get();
    CalculationImp::AdoptHamiltonian(std::move(h));
}
template <class T> void tCalculation<T>::AdoptIterator(std::unique_ptr<accel_t> accel, const MakeIterator& make, const HandOff& handOff)
{
    scf_t* const prev=itsScfView;
    scf_t*       next=nullptr;
    itsScfView=nullptr;   // the previous iterator dies in the owner's call: never a dangling view, even if \a make throws
    auto build=[&](accel_t* a) -> std::unique_ptr<SCFIterator::SCFIterator>
    {
        std::unique_ptr<scf_t> s=make(itsHamView, a);
        next=s.get();
        return s;
    };
    auto carry=[&]{ if (handOff && prev) handOff(*next, *prev); };
    CalculationImp::AdoptIterator(std::move(accel), build, carry);
    itsScfView=next;
}
template <class T> void tCalculation<T>::AdoptBasis(std::unique_ptr<bs_t> b)
{
    itsRestoredDensity.reset();   // it reads the basis being replaced; its state rebuilds it on the new one (TakeRestoredStart)
    bs_t* const v=b.get();
    CalculationImp::AdoptBasis(std::move(b));   // throws before any change while a graph stands
    itsBasisView=v;
}
template <class T> void tCalculation<T>::TearDownGraph()
{
    itsScfView=nullptr;
    itsHamView=nullptr;
    itsDensityView=nullptr;
    CalculationImp::TearDownGraph();
}

// The stage's density, typed: the view is the pointer as it was made, and the owner's is the same object (no cast).
template <class T> void tCalculation<T>::KeepStageDensity(const WaveFunction::tWaveFunction<T>& wf, const char* who)
{
    std::unique_ptr<cd_t> d=wf.MakeChargeDensity();   // BUILT for us; we take it
    itsDensityView=d.get();
    itsDensity=std::move(d);
    KeepSpinDensity(wf, who);   // m(r): the same attempt's, built beside it
}
template <class T> auto tCalculation<T>::ReleaseStageDensity() -> std::unique_ptr<cd_t>
{
    std::unique_ptr<cd_t> d(std::exchange(itsDensityView, nullptr));
    const ChargeDensity::ρ* const owned=itsDensity.release();   // the same object as the view: ownership moves to d
    if (owned!=d.get()) throw std::logic_error(Tag()+": ReleaseStageDensity: the typed view and the owner disagree");
    return d;
}
template <class T> auto tCalculation<T>::ReleaseForMove() -> std::unique_ptr<ChargeDensity::tDM_CD<T>>
{
    if (!itsDensityView) throw std::logic_error(Tag()+": ReleaseForMove: no converged point holds a density to move");
    std::unique_ptr<cd_t> d=ReleaseStageDensity();
    TearDownGraph();   // iterator, Hamiltonian, accelerator, m(r): the next point's are built without these beside them
    return d;
}
template <class T> Outcome<size_t,ChargeDensity::MoveRefusal> tCalculation<T>::MoveOntoThisBasis(cd_t& d, CarryRule rule) const
{
    if (!BasisView()) throw std::logic_error(Tag()+": MoveOntoThisBasis: this point has no basis yet");
    return d.MoveOnto(*BasisView(), rule);
}
template <class T> void tCalculation<T>::ConvergeFrom(std::optional<GeometryCarry>, const std::vector<SCFStage>&)
{
    throw std::logic_error("["+Tag()+"] ConvergeFrom: a "+StateKind()+" has no geometry point");
}
//====================================================================================================
//  A SAVED STATE ON THIS POINT'S BASIS (doc/StateSinkDesign.md §5): one restore for every kind
//====================================================================================================
template <class T> auto tCalculation<T>::DensityOn(const BlockedMatrix& D) const -> std::unique_ptr<cd_t>
{
    const auto* imposed=BasisView()->GetImposition();
    return DensityOnBlocks<T>(D, StateBlocks(false), imposed ? imposed->DensityGroup() : nullptr, GetSetup().densityMaker, "["+Tag()+"] a density on the run's blocks");
}

template <class T> auto tCalculation<T>::RestoreDensity(const SavedState& st) const -> Outcome<std::unique_ptr<cd_t>, RestartRefusal>
{
    return RestoredDensity<T>(st, StateBlocks(false), *BasisView(), GetSetup().densityMaker, "["+Tag()+"] the restored density",
                              [this](BlockedMatrix& D){ ComposeRestored(D); });
}

template <class T> Outcome<RestartSummary, RestartRefusal> tCalculation<T>::RestoreStart(SavedState state, const SCFParams& params,
                                                                                         const std::string& tag, const std::string& path)
{
    using O=Outcome<RestartSummary, RestartRefusal>;
    auto judged=JudgeRestart(state, params.SmearingFunction(), tag);
    if (!judged) return judged;
    auto density=RestoreDensity(state);
    if (!density)
    {
        std::cout<<tag<<"REFUSED ("<<path<<"): "<<density.Error().details<<std::endl;
        return O::Fail(density.Error());
    }
    ArmStartHistory(state, *judged, params.SmearingkT);
    RecordRestart(*judged);
    itsRestoredState=std::move(state);
    itsRestoredDensity=density.TakeValue();
    itsRestoredWaits=true;
    return judged;
}

template <class T> auto tCalculation<T>::TakeRestoredStart() -> std::unique_ptr<cd_t>
{
    if (!itsRestoredWaits) throw std::logic_error("["+Tag()+"] TakeRestoredStart: no restored start waits");
    itsRestoredWaits=false;
    if (itsRestoredDensity) return std::move(itsRestoredDensity);
    auto again=RestoreDensity(*itsRestoredState);   // a first stage rebuilt from the same start
    if (!again) throw std::logic_error("["+Tag()+"] the restored state no longer restores onto this run's basis: "+again.Error().details);
    return again.TakeValue();
}

template <class T> void tCalculation<T>::DropRestoredStart()
{
    itsRestoredWaits=false;
    itsRestoredDensity.reset();
    itsRestoredState.reset();
}

template <class T> auto tCalculation<T>::MakeViewParts(const SavedState& saved) const -> Outcome<ViewParts, RestartRefusal>
{
    using O=Outcome<ViewParts, RestartRefusal>;
    auto judged=JudgeView(saved);
    if (!judged) return O::Fail(judged.Error());
    auto rho=RestoreDensity(saved);
    if (!rho) return O::Fail(rho.Error());
    ViewParts v{.judged=judged.TakeValue(), .blocks=StateBlocks(false), .rho=rho.TakeValue()};
    v.up  =ChargeDensity::ChannelOf(v.rho.get(), Spin::Up);
    v.down=ChargeDensity::ChannelOf(v.rho.get(), Spin::Down);
    if (!v.up || !v.down) v.up=v.down=nullptr;   // an unpolarized state resolves no channel: m is the zero field
    return O::Ok(std::move(v));
}

template <class T> auto tCalculation<T>::ProofDensity() const -> const cd_t&
{
    if (!itsDensityView) throw std::logic_error(Tag()+": ProofDensity: no stage has kept a density (KeepStageDensity)");
    return *itsDensityView;
}

template class tCalculation<double>;   // the atom and the molecule
template class tCalculation<dcmplx>;   // the solid's Bloch blocks

} // namespace qchem
