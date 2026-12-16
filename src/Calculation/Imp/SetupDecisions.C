// File: Calculation/Imp/SetupDecisions.C  The bodies of the structure-neutral setup decisions (interface and docs: ../SetupDecisions.C).
module qchem.SetupDecisions;
import std.compat;
import qchem.Policy;                         // policy::Refuse / RefuseAs: each refusal files its row
import qchem.Mesh.Angular;                   // LebedevMenu: the tabulated angular rules (policy AngularRule)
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

// HARMONIZED ACROSS THE KINDS (OOD-SOLID G4 "Per-kind defaults", lane A 2026-12-15; each measured by two short sweeps on main 66957e43c,
// scripts/anchordiff; mover tables in the shared notes, laneA-g4-*-movers.md, data ~/Code/qchem6-runs/anchors/lane-a-g4/):
//  - the DIIS DEPTH is 8 for every kind (user ruling 2026-12-15, "DIIS depth (A) 8, matching solids").  Measured NEUTRAL on the molecule and the
//    atom: 4 -> 8 moved no energy past 1.02e-10 Ha and the summed iterations of the 45 tests it moved 1586 -> 1575 (22 down, 20 up).  It is
//    a free choice, not physics; 8 is also PySCF 2.14's SCF default (scf/hf.py diis_space, scf/diis.py CDIIS.space).
//  - the Ladder's GDM rung trust is 0.5 for every kind: the molecule's 0.1 -> 0.5 moved NOTHING (0 movers of 2407), because at the default
//    hand-off the rung's steps sit inside either radius (a clip counter saw none in any molecule or atom test, panel included).  Where it binds,
//    a rung entered at the seed (gate DZVP_H2O.HF_Ladder_ARungEnteredAtTheSeedStepsInsideItsTrustToTheDIISAnswer), it is a wash: H2O, O2, N2
//    HF and H2O LDA, 100 -> 103 summed iterations, every energy unchanged.  The rung polishes a tail DIIS brought close (the solid's recipe).
constexpr size_t kDIISDepth             = 8;
constexpr double kLadderGdmTrust        = 0.5;
// The molecule's and the atom's own tuning constants.
// The ABSOLUTE SV prune stays OFF on a molecule and an atom (the solid prunes at 1e-9): MEASURED 2026-12-15, the solid's 1e-9 here moved 132
// tests and cost +41% summed iterations (4078 -> 5733; the d/f-shell dfPin self-pins x1.5-2): a molecule's DIIS history needs its small
// singular directions.  The RELATIVE prune (1e-4) is every kind's.
constexpr double kMolecularDIISSVTol    = 0.0;
constexpr double kMolecularGDMTrust     = 0.1;    // standalone GDM: a molecule descends from further away than a restart
constexpr double kMolecularLadderGdmGate= 1e10;   // the Ladder's GDM rung always steps once it is the active one

SCFAccelerators::AcceleratorParams MolecularAcceleratorDefaults(double diisGate, double gdmGate)
{
    SCFAccelerators::AcceleratorParams p;
    p.diis      = SCFAccelerators::DIISParams{.Nproj=kDIISDepth, .EngageBelowFD=diisGate, .SVTol=kMolecularDIISSVTol, .SVTolRel=1e-4};
    p.gdm       = SCFAccelerators::GDMParams{.EngageBelowFD=gdmGate, .Trust=kMolecularGDMTrust};
    p.ladderGdm = SCFAccelerators::GDMParams{.EngageBelowFD=kMolecularLadderGdmGate, .Trust=kLadderGdmTrust};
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
    // THE ENGAGE GATES ARE FIXED HERE, NOT THE MOLECULE'S Z-SCALED RULE (OOD G4 "Per-kind defaults", 2026-12-15, not measured -- a solid sweep
    // and the panel would be the measurement): DIISEngageGate's Z^2*0.08/32 reads the structure's TOTAL nuclear charge, which on a periodic
    // cell is the valence charge of whatever cell was chosen (a 2x supercell quadruples Z^2 at the same physics), while the [F,D] it gates
    // is the worst irrep's of one k block.  A structure-neutral form would need an INTENSIVE scale: Z^2 per atom (or per valence electron),
    // or the [F,D] normalized the same way, then calibrated on both kinds.  Until then: DIIS 0.1, standalone GDM 1.0 (the GPW production
    // recipe, moved verbatim 2026-12-03, provenance unmeasured).
    p.diis = SCFAccelerators::DIISParams{.Nproj=kDIISDepth, .EngageBelowFD=0.1, .SVTol=1e-9, .SVTolRel=1e-4};
    p.gdm  = SCFAccelerators::GDMParams{.EngageBelowFD=1.0, .Trust=0.1};            // standalone GDM
    // The Ladder's GDM rung takes a larger trust radius than standalone, because it is polishing a tail DIIS has already brought
    // close rather than descending from far away.
    p.ladderGdm = SCFAccelerators::GDMParams{.EngageBelowFD=1.0, .Trust=kLadderGdmTrust};
    p.ladderEThresh  = 1e-8;   // STALL trigger: energy still moving by more than this...
    p.ladderStall    = 5;      // ...for this many non-improving steps
    p.ladderFloor    = 1e-8;   // low backstop on the stall trigger
    p.ladderSwitchAt = 1e-6;   // TAIL trigger: hand off to GDM once the signal is below this
    // EnergyChange, not the molecular Error default: on a solid, [F,D] is contaminated by charge-transfer slosh and may never settle while
    // the total energy does (see ScheduleSignal).
    p.ladderSignal   = SCFAccelerators::ScheduleSignal::EnergyChange;
    return p;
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

void RefuseUntabulatedAngularRule(const qcMesh::MeshParams& mesh, const std::string& where)
{
    if (mesh.angular!=qcMesh::AngularKind::Lebedev) return;
    const qcMesh::LebedevRule top=qcMesh::LebedevMenu().back();
    if (mesh.angularDegree<=top.degree) return;
    policy::Refuse("AngularRule", std::format("mesh.angularDegree {} on a Lebedev rule for {}", mesh.angularDegree, where),
                   std::format("the Lebedev menu is tabulated to degree {} ({} directions); higher orders exist in the literature but are not "
                               "built here -- To fix this, please state an angularDegree <= {}, or mesh.angular GaussLegendre for any degree",
                               top.degree, top.nDir, top.degree));
}

void RefuseGSpaceMixing(const SCFParams& p, const std::string& where)
{
    using M=SCFParams::Mixing;
    std::string what;
    if (p.Mixer==M::Kerker)                                what="scf.mixer Kerker";
    else if (p.Mixer==M::Pulay && p.KerkerG0>0.0)          what="scf.mixer Pulay with scf.kerkerG0 > 0 (Kerker-preconditioned)";
    else if (p.Mixer==M::Auto && p.KerkerG0>0.0)           what="scf.kerkerG0 > 0 under scf.mixer Auto (which would drop it)";
    else if (p.Mixer==M::Auto && p.PulayDepth>0)           what="scf.pulayDepth > 0 under scf.mixer Auto (which would drop it for linear mixing)";
    if (what.empty()) return;
    policy::Refuse("DensityMixerGSpace", what+" on "+where,
                   "Kerker screens the density in G space, which only a periodic run has; a molecule or an atom mixes its density matrix -- "
                   "To fix this, please state scf.mixer Linear, or scf.mixer Pulay with scf.kerkerG0 0 (Pulay on D)");
}

void RefuseUnrunnableDensityMixer(const SCFParams& p, SCFAccelerators::Type accel, const std::string& where)
{
    if (p.Mixer!=SCFParams::Mixing::Pulay) return;
    using T=SCFAccelerators::Type;
    if (p.PulayDepth<=0)
        policy::Refuse("DensityMixer", "scf.mixer Pulay with no scf.pulayDepth on "+where,
                       "Pulay mixes over a HISTORY of densities, and its length was not stated -- To fix this, please state scf.pulayDepth "
                       "(8 is the periodic default), or scf.mixer Linear");
    const bool fockHistory = accel==T::DIIS || accel==T::Ladder || accel==T::Auto;
    if (fockHistory)
        policy::Refuse("DensityMixer", "scf.mixer Pulay beside the "+std::string(accel==T::Ladder ? "Ladder" : "DIIS")+" accelerator"
                       +(accel==T::Auto ? " (the default)" : "")+" on "+where,
                       "Pulay keeps a density history and DIIS a Fock history, and two extrapolators each extrapolate the other's output: at "
                       "most one may be live (doc/SCFRobustnessPlan.md R1.1) -- To fix this, please state accelerator GDM beside Pulay, or "
                       "scf.mixer Linear beside DIIS");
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

void ReportEngageGates(const std::string& kind, double diisGate, double gdmGate, const AcceleratorOptions& acc, bool densityFock)
{
    const bool diisStated=acc.diis.engageBelowFD.has_value(), gdmStated=acc.gdm.engageBelowFD.has_value();
    const std::string diisWhy = diisStated ? "stated" : densityFock ? "a density Fock: DIIS engages from iteration 0 (EMax 100)"
                                                                    : "the Z-scaled gate Z^2*0.08/32";
    const std::string gdmWhy  = gdmStated ? "stated" : "the Z-scaled gate Z^2*0.08/32 on every model";
    policy::Report("AcceleratorEngageGates",
                   std::format("the {}'s engage gates on [F,D]: DIIS below {:.4g} ({}), standalone GDM below {:.4g} ({})", kind, diisGate, diisWhy,
                               gdmGate, gdmWhy),
                   policy::Verdict::Choose,
                   "DIIS extrapolates harmlessly from far away, so a density Fock engages it from the start; GDM's geodesic is a LOCAL "
                   "quadratic model and stepped from the raw seed orbitals under DIIS's 100 (H2O LDA: refused at +42 Ha; OpenWork §3D, "
                   "lane A 2026-12-07), so it keeps the Z-scaled gate.  A stated diis/gdm.engageBelowFD wins.");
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
