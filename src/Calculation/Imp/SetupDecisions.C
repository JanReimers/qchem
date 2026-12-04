// File: Calculation/Imp/SetupDecisions.C  The bodies of the structure-neutral setup decisions (interface and docs: ../SetupDecisions.C).
module qchem.SetupDecisions;
import std.compat;
import qchem.Json;   // nlohmann::json, from its ONE owner (Common/Json.C)
import qchem.Policy;                         // policy::Refuse / RefuseAs: each refusal files its row
import qchem.PeriodicTable;                  // GetZ: the seed library is keyed by Z

namespace qchem
{

SpinChannels ResolveSpinChannels(int multiplicity, int nel, std::optional<bool> spinsShareFermi, const std::string& who)
{
    const bool singlet = multiplicity==1 && !spinsShareFermi.value_or(false);
    if (singlet && nel%2!=0)
        policy::RefuseAs("SpinMultiplicity", who+": multiplicity 1 is the SINGLET (nUp = nDown), impossible with an odd Nelec "
                                            +std::to_string(nel)+" -- state multiplicity 2 (a doublet) or 0 (minimal spin)"
                                            +(spinsShareFermi ? ", or spinsShareFermi true so one Fermi level sets the channels (a metal)" : ""));
    const int twoS = multiplicity>1 ? multiplicity-1 : (singlet ? 0 : nel%2);
    if (twoS>nel || (nel-twoS)%2!=0)
        policy::RefuseAs("SpinMultiplicity", who+": multiplicity "+std::to_string(multiplicity)+" (2S="+std::to_string(twoS)
                                            +") parity disagrees with Nelec "+std::to_string(nel)+" -- need 0 <= 2S <= Nelec and Nelec-2S even");
    return {(nel+twoS)/2, (nel-twoS)/2};
}

SpinGroup ResolveSpinGroup(SpinGroup stated, int multiplicity)
{
    return multiplicity>1 ? SpinGroup::Polarized : stated;
}

SCFAccelerators::AcceleratorParams ResolveAcceleratorParams(const AcceleratorOptions& acc, SCFAccelerators::AcceleratorParams p)
{
    auto gdm=[](const AcceleratorOptions::GDM& g, SCFAccelerators::GDMParams& o)
    {
        if (g.engageBelowFD) o.EngageBelowFD=*g.engageBelowFD;
        if (g.trust)         o.Trust=*g.trust;
        if (g.trustBackoff)  o.TrustBackoff=*g.trustBackoff;
        if (g.trustMin)      o.TrustMin=*g.trustMin;
        if (g.pcFloor)       o.PCFloor=*g.pcFloor;
        if (g.aufbauTol)     o.AufbauTol=*g.aufbauTol;
        if (g.aufbauMaxRepicks) o.AufbauMaxRepicks=*g.aufbauMaxRepicks;
    };
    // A stated knob lands on the kind's default, or on a value-initialized record where the kind left that part of the chain unstated.
    auto at=[](auto& opt) -> auto& { if (!opt) opt.emplace(); return *opt; };
    if (acc.diis.nProj)         at(p.diis).Nproj=*acc.diis.nProj;
    if (acc.diis.engageBelowFD) at(p.diis).EngageBelowFD=*acc.diis.engageBelowFD;
    if (acc.diis.svTol)         at(p.diis).SVTol=*acc.diis.svTol;
    if (acc.diis.svTolRel)      at(p.diis).SVTolRel=*acc.diis.svTolRel;
    auto anyStated=[](const AcceleratorOptions::GDM& g)
    { return g.engageBelowFD || g.trust || g.trustBackoff || g.trustMin || g.pcFloor || g.aufbauTol || g.aufbauMaxRepicks; };
    if (p.gdm       || anyStated(acc.gdm))        gdm(acc.gdm, at(p.gdm));
    if (p.ladderGdm || anyStated(acc.ladder.gdm)) gdm(acc.ladder.gdm, at(p.ladderGdm));
    if (acc.ladder.eThresh)  p.ladderEThresh=*acc.ladder.eThresh;
    if (acc.ladder.stall)    p.ladderStall=*acc.ladder.stall;
    if (acc.ladder.floor)    p.ladderFloor=*acc.ladder.floor;
    if (acc.ladder.switchAt) p.ladderSwitchAt=*acc.ladder.switchAt;
    if (acc.ladder.signal)   p.ladderSignal=*acc.ladder.signal;
    p.ladderStartOnGDM = p.ladderStartOnGDM || acc.ladder.startOnGDM;
    return p;
}

// THE ACCELERATOR RECIPES, one per kind (OOD-SOLID-Cleanup G4 "Per-kind defaults", item 3, controller ruling 2026-12-03): the library's
// AcceleratorParams holds none, so these are the only places a chain's knobs come from when a run states nothing.

// The molecule's and the atom's tuning constants (the chain they always ran).
constexpr size_t kMolecularDIISNproj    = 4;      // the short history a few-block molecular Fock needs
constexpr double kMolecularGDMTrust     = 0.1;    // standalone GDM and the Ladder rung alike: a molecule descends from further away than a restart
constexpr double kMolecularLadderGdmGate= 1e10;   // the Ladder's GDM rung always steps once it is the active one

SCFAccelerators::AcceleratorParams MolecularAcceleratorDefaults(double eMax)
{
    SCFAccelerators::AcceleratorParams p;
    p.diis      = SCFAccelerators::DIISParams{.Nproj=kMolecularDIISNproj, .EngageBelowFD=eMax, .SVTol=0.0, .SVTolRel=1e-4};
    p.gdm       = SCFAccelerators::GDMParams{.EngageBelowFD=eMax, .Trust=kMolecularGDMTrust};
    p.ladderGdm = SCFAccelerators::GDMParams{.EngageBelowFD=kMolecularLadderGdmGate, .Trust=kMolecularGDMTrust};
    p.ladderEThresh=1e-8; p.ladderStall=5; p.ladderFloor=1e-8; p.ladderSwitchAt=1e-6;
    p.ladderSignal=SCFAccelerators::ScheduleSignal::EnergyChange;
    return p;
}

// THE GPW PRODUCTION RECIPE: the solid's accelerator chain when the run states none.  MOVED VERBATIM 2026-12-03 from the member initializers
// of SCFAccelerators::AcceleratorParams (src/SCFAccelerator/Factory.C), where it was a policy hidden in a library.
SCFAccelerators::AcceleratorParams SolidAcceleratorDefaults()
{
    SCFAccelerators::AcceleratorParams p;
    // Nproj, the [F,D] gate, the absolute SV prune, and -- ON for solids (see DIISParams::SVTolRel; the MnO run-32 dependent-history
    // blow-up) -- the RELATIVE conditioning prune at 1e-4.
    p.diis = SCFAccelerators::DIISParams{.Nproj=8, .EngageBelowFD=0.1, .SVTol=1e-9, .SVTolRel=1e-4};
    p.gdm  = SCFAccelerators::GDMParams{.EngageBelowFD=1.0, .Trust=0.1};            // standalone GDM
    // The Ladder's GDM rung takes a larger trust radius than standalone, because it is polishing a tail DIIS has already brought
    // close rather than descending from far away.
    p.ladderGdm = SCFAccelerators::GDMParams{.EngageBelowFD=1.0, .Trust=0.5};
    p.ladderEThresh  = 1e-8;   // STALL trigger: energy still moving by more than this...
    p.ladderStall    = 5;      // ...for this many non-improving steps
    p.ladderFloor    = 1e-8;   // low backstop on the stall trigger
    p.ladderSwitchAt = 1e-6;   // TAIL trigger: hand off to GDM once the signal is below this
    // EnergyChange, not the molecular Error default: on a solid, [F,D] is contaminated by charge-transfer slosh and may never settle while
    // the total energy does (see ScheduleSignal).
    p.ladderSignal   = SCFAccelerators::ScheduleSignal::EnergyChange;
    return p;
}

void ApplyAcceleratorKnobs(AcceleratorOptions& a, const nlohmann::json& knobs)
{
    if (!knobs.is_object()) return;
    for (auto it=knobs.begin(); it!=knobs.end(); ++it)
    {
        const std::string& k=it.key();
        const nlohmann::json& v=it.value();
        if      (k=="type")
            policy::Refuse("AcceleratorType", "atom.accelerator key \"type\"",
                           "retired (OOD \"The common Setup\", seam (3)): the accelerator type has ONE home, the top-level `accelerator` "
                           "(RunOptions::accelerator: DIIS, GDM, Ladder); `directmin` is `accelerator` GDM with the knob EngageBelowFD 1e10");
        else if (k=="NProj")         a.diis.nProj        =v.get<size_t>();
        else if (k=="EngageBelowFD") a.diis.engageBelowFD=v.get<double>();               // standalone GDM follows through the shared gate
        else if (k=="SVTol")         a.diis.svTol        =v.get<double>();
        else if (k=="SVTolRel")      a.diis.svTolRel     =v.get<double>();
        else if (k=="Trust")       { a.gdm.trust=v.get<double>(); a.ladder.gdm.trust=v.get<double>(); }   // both, as the door's one "Trust"
        else if (k=="ethresh")       a.ladder.eThresh    =v.get<double>();
        else if (k=="stall")         a.ladder.stall      =v.get<int>();
        else if (k=="floor")         a.ladder.floor      =v.get<double>();
        else if (k=="switchat")      a.ladder.switchAt   =v.get<double>();
        else if (k=="signal")
        {
            const std::string sg=v.get<std::string>();
            if      (sg=="EnergyChange") a.ladder.signal=SCFAccelerators::ScheduleSignal::EnergyChange;
            else if (sg=="Error")        a.ladder.signal=SCFAccelerators::ScheduleSignal::Error;
            else policy::Refuse("AcceleratorKnob", "atom.accelerator signal \""+sg+"\"", "the Ladder's tail signal is Error or EnergyChange");
        }
        else if (k=="EMax")
            policy::Refuse("AcceleratorKnob", "atom.accelerator key \"EMax\"",
                           "retired (user ruling 2026-11-17): it was never an energy maximum but the [F,D] gate -- spell it \"EngageBelowFD\"");
        else
            policy::Refuse("AcceleratorKnob", "atom.accelerator key \""+k+"\"",
                           "not a knob of the atom's accelerator: NProj, EngageBelowFD, SVTol, SVTolRel, Trust, ethresh, stall, floor, switchat, signal "
                           "(the TYPE is the top-level `accelerator`)");
    }
}

RunSeed ResolveRunSeed(ChargeDensity::SeedStrategy stated, const Structure& st, const Pseudopotential::PseudopotentialSet* pp,
                              bool densityFock, const std::vector<int>& siteCharges, const std::vector<int>& siteSpins)
{
    RunSeed r;
    if (pp) r.key=SeedKeyOf(*pp, st);
    // A SEED IS A GUESS (GGA stage 3): a run whose functional the seed library does not hold (a GGA: the atom route that generates entries
    // has no GGA yet) but whose LDA entries it does, for the same pseudopotential variants, starts from the LDA atoms' densities -- a far
    // better guess than the core Hamiltonian, and no part of the answer.  Reported, so the run says which densities it started from.
    if (pp && r.key.functional!="LDA")
    {
        bool own=true, lda=true;
        ChargeDensity::SeedKey ldaKey=r.key; ldaKey.functional="LDA";
        for (const auto& [element, q] : pp->Species(st))
        {
            const int Z=(int)thePeriodicTable().GetZ(element);
            own = own && SeedLibraryCovers(r.key, Z);
            lda = lda && SeedLibraryCovers(ldaKey, Z);
        }
        if (!own && lda)
        {
            policy::Report("SeedFunctional", "the seed starts from the LDA atoms' densities (the library holds no "+r.key.functional+" entries)",
                policy::Verdict::Choose, "a seed is a guess, not part of the answer: the seed library lacks the run's functional for these species "
                "but holds their LDA atoms at the same pseudopotential variants, a far better start than the core-Hamiltonian guess");
            r.key.functional="LDA";
        }
    }
    r.key.siteCharges=siteCharges;
    r.key.siteSpins=siteSpins;
    r.seed=ResolveSeed(stated, st, {.densityFock = densityFock, .periodic = st.MakeSymmetry(Symmetry::kAdmissionTolerance)->HasLattice(),
                                    .chargesStated = !siteCharges.empty(),
                                    .covered = [key=r.key](int Z){ return SeedLibraryCovers(key, Z); }});
    return r;
}

void RefuseMatrixFreeSeedUnderDirac(Hamiltonian::Model model, ChargeDensity::SeedStrategy seed)
{
    using ChargeDensity::SeedStrategy;
    const bool matrixFree = seed==SeedStrategy::SAD || seed==SeedStrategy::IonicSAD;
    if (model==Hamiltonian::Model::DHF && matrixFree)
        policy::Refuse("DiracSeed", std::string("a DHF run seeded from ")+(seed==SeedStrategy::SAD ? "SAD" : "IonicSAD"),
                       "DHF's exact exchange needs the density MATRIX, and a matrix-free superposition seed is bootstrapped through a "
                       "non-relativistic LDA sibling that a Dirac (large + small component) basis does not have -- To fix this, please "
                       "state seed CoreGuess (the default for DHF) or Uniform");
}

SCFAccelerators::Type AcceleratorTypeByName(const std::string& name, const std::string& who)
{
    using T=SCFAccelerators::Type;
    if (name=="DIIS")   return T::DIIS;
    if (name=="GDM")    return T::GDM;
    if (name=="Ladder") return T::Ladder;
    policy::RefuseAs("AcceleratorType", who+": unknown accelerator type \""+name+"\" (expected DIIS | GDM | Ladder)");
}

SCFAccelerators::Type MolecularAcceleratorType(SCFAccelerators::Type asked, const std::string& who)
{
    using T=SCFAccelerators::Type;
    if (asked==T::Auto) return T::DIIS;
    if (asked==T::Null)
        policy::RefuseAs("AcceleratorType", who+": the Null accelerator -- a molecular SCF has no density mixer to pair it with (expected "
                                            "DIIS | GDM | Ladder, or Auto = DIIS)");
    return asked;
}

double DIISEngageGate(double stated, int Z, bool densityFock)
{
    return stated>0.0 ? stated : (densityFock ? 100.0 : Z*Z*0.08/32);
}

void RequireVxcAdmitted(const Structure& st, Hamiltonian::VxcFit fit, const qcMesh::MeshParams& mesh, const std::string& where)
{
    // THE PIN-30 PRE-FLIGHT (Group face step 3b; controller ruling 2026-11-21: a policy, so it reports under `policy` either way).  It asks
    // the structure's group alone, nothing built; the Vxc build then checks the built objects' Forces, and a disagreement there THROWS.
    if (const auto a=Hamiltonian::AdmitVxc(st, fit, mesh); !a)
        policy::Refuse("AdmitVxc", "the stated Vxc fit and XC mesh on this "+where, a.Error());
    policy::Report("AdmitVxc", "the stated Vxc fit and XC mesh on this "+where+": admitted", policy::Verdict::Choose,
                   "pin 30 pre-flight, asked of the structure's group G alone: what the fit and the XC points force lies within G; the Vxc "
                   "build checks the same of the BUILT objects (their Forces) and throws if the two ever disagree");
}
} //namespace qchem
