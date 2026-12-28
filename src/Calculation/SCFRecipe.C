// File: Calculation/SCFRecipe.C  THE SCF RECIPE POLICY: which accelerator and which mixer knobs a stage runs, from the MATERIAL REGIME
//! \file Calculation/SCFRecipe.C
//! \brief THE SCF RECIPE POLICY: which accelerator and which mixer knobs a stage runs, from the MATERIAL REGIME the caller names (or Auto)
//! and the STAGE KIND the facade knows.
//! \ingroup qchem
// the caller names (or Auto) and the STAGE KIND the facade knows.  doc/SCFRobustnessPlan.md §3 (the regime matrix) and R4.1 as ruled
// for B5 (user, 2026-11-12).
//
// A recipe names the REGIME only (Insulator | MagneticInsulator | Metal, or Auto).  The stage kind (cold, carried, restored) is never a
// name a user picks: the facade always knows it, and every regime has its cold / carried / restored column (ruling (a)).  So a recipe
// resolves through a 2-D table, (regime) x (stage kind), and that table IS §3:
//
//   regime \ stage      COLD (seeded)                  CARRIED (anneal, U loop, +-alpha, geometry)   RESTORED (same Hamiltonian, row 4)
//   Insulator (row 1)   Null + Pulay-D (0.45, 8, 5)    Null + Pulay-D, fresh history (row 5)          kT 0: Ladder@GDM; kT > 0 or a partial
//                                                                                                       eigensolve: DIIS.  Either beside LINEAR
//                                                                                                       D-mixing, step AND ceiling <= 0.3
//   MagneticInsulator   Null + K+P (G0 1, 0.45, 8, 5)  Null + K+P, fresh history                        Null + K+P, history from iteration 1
//     (row 2)                                                                                           (pulayStart 0; Q-R ruling (b), user 2026-11-13)
//   Metal (row 3)       Null + K+P (G0 1, PROVISIONAL) Null + K+P, fresh history                        Null + K+P, pulayStart 0 (as row 2)
//
// WHY a named magnetic or metallic regime restores on its OWN mixer (Q-R, user ruling 2026-11-13: "OK b then"): DIIS beside linear
// D-mixing is the Insulator's restore, and on a smeared, degenerate d frontier the Fock-extrapolating stack fights the frontier where K+P
// converges it (CLAUDE.md, the TMO note); K+P and Pulay-on-D reach the same NiO state to 1e-9 Ha (lane B, 2026-11-13).  pulayStart 0:
// a restored density starts AT the fixed point, where priming only hands a soft mode undamped steps (the exact-resume rule, tCalculation::RestoredStartMixing).
// Auto and Insulator keep row 4 as it was.
//
// AUTO, in B5, IS TODAY'S POLICY NAMED AND PRINTED, and nothing else: it resolves every stage to the Insulator column, which is exactly what
// SolidCalculation::MakeAccelerator + qchem::ResolveMixing did before (the golden table in tests/SCFRecipe.C holds the old rules verbatim).
// Auto picking Metal (after Q4's Al measurement) or MagneticInsulator (after the C1-DEG detector) is LATER work that moves anchors.
//
// SMEARING IS A MODEL CHOICE, so no recipe sets kT: MagneticInsulator and Metal REFUSE kT = 0 (§3 row 2', ruling (b)); Insulator takes any.
// STATED KNOBS WIN: a knob the caller set (not the SCFParams default) beside a named recipe is kept and printed as a DEVIATION, so every
// existing deck and test means exactly what it meant (decks stay backward compatible: user convention 2026-11-12).
export module qchem.SCFRecipe;
import std.compat;
export import qchem.SCFParams;
export import qchem.SCFAccelerator.Factory;   // SCFAccelerators::Type
import qchem.Policy;
import qchem.Reporting;

export namespace qchem
{

//! The MATERIAL REGIME a stage's SCF recipe is chosen for (doc/SCFRobustnessPlan.md §3; deck key `scf.recipe`).
enum class SCFRecipe { Auto, Insulator, MagneticInsulator, Metal };
//! What the stage starts from -- the facade's knowledge, never the user's name (R4.1 ruling (a)).
enum class SCFStageKind { Cold, Carried, Restored };

inline const char* NameOf(SCFRecipe r)
{
    switch (r)
    {
    case SCFRecipe::Auto:              return "Auto";
    case SCFRecipe::Insulator:         return "Insulator";
    case SCFRecipe::MagneticInsulator: return "MagneticInsulator";
    case SCFRecipe::Metal:             return "Metal";
    }
    return "?";
}
inline const char* NameOf(SCFAccelerators::Type t)
{
    using T=SCFAccelerators::Type;
    switch (t)
    {
    case T::DIIS:   return "DIIS";
    case T::GDM:    return "GDM";
    case T::Ladder: return "Ladder";
    case T::Null:   return "Null";
    case T::Auto:   return "Auto";
    }
    return "?";
}
inline const char* NameOf(SCFStageKind k)
{
    switch (k)
    {
    case SCFStageKind::Cold:     return "COLD";
    case SCFStageKind::Carried:  return "CARRIED";
    case SCFStageKind::Restored: return "RESTORED";
    }
    return "?";
}

//! Rows 2 and 3's mixer: Kerker-preconditioned Pulay on rho-tilde -- exactly the banked free MnO AFM-II recipe's knobs
//! (`decks/MnO_AFM2_free.json`, CLAUDE.md; doc/Benchmark.md the CP2K-LOOP rows).  ⚠ Metal's G0 1.0 is PROVISIONAL: the K+P decks'
//! value, UNMEASURED on a large metallic cell (§3 row 3) until Q4's Al measurement (Pulay-D vs K+P).
//! THE POLICY'S AUTO MIXER (Insulator, and an unstated recipe): Pulay on D at \c theAutoMixing's knobs (\c qchem.SCFParams, the measured
//! defaults and their record).  Every facade hands this to \c ResolveStageMixer BY NAME (OOD-SOLID-Cleanup G4 item 3, 2026-12-03), so the
//! recipe an Auto mixer becomes is chosen here, in the policy layer; the library keeps \c theAutoMixing as this recipe's DATA only (the
//! iterator resolves nothing: a direct driver states its mixer).
inline constexpr const MixingRecipe& AutoMixingRecipe() { return theAutoMixing; }
inline constexpr MixingRecipe theKerkerPulayRecipe{.relax=0.45, .G0=1.0, .depth=8, .start=5};
//! Row 4's linear step on a restored density: a converged density wants a restart's step, not the ground state's (relax 1.0 diverged a
//! restart, Si Γ 2026-09-29; CLAUDE.md "a linear fallback relaxes at 0.2-0.3", "not 1.0!").  It caps the START and the CEILING
//! (\c SCFParams::MaxRelaxRo): capping the start alone let the adaptive step grow back to 1.0 (OpenWork NEAR-TERM row, landed
//! 2026-11-12 after B5; the ±α FD-LRT stages already capped both).
inline constexpr double theRestoredLinearStep=0.3;
//! A named MagneticInsulator / Metal RESTORED stage's Pulay history starts at iteration 1: plain-Kerker priming is for a start far from
//! the fixed point, and a restored density starts at it (beta-MnO2 A1AFM r015: 23 iterations with pulayStart 5, 4 with 0; Iterate's
//! exact-resume rule, tCalculation::RestoredStartMixing).  Q-R ruling (b), user 2026-11-13.
inline constexpr int theRestoredPulayStart=0;

//! The regime the policy RUNS: Auto resolves to Insulator in B5 (see the file comment).
inline SCFRecipe Resolved(SCFRecipe r) {return r==SCFRecipe::Auto ? SCFRecipe::Insulator : r;}

//! \brief REFUSE a recipe the stage cannot run as asked (a policy::Refuse: its row, then std::invalid_argument).
//! \a molecule: MagneticInsulator / Metal have no molecular column (no G-space Kerker on a molecule; ruling (c)).  At kT = 0 they refuse:
//! a near-degenerate d frontier has no integer aufbau solution (§3 row 2': J5, F4), and a metal's sloshing needs the smeared fill.
inline void AdmitRecipe(SCFRecipe r, double kT, bool molecule)
{
    if (r!=SCFRecipe::MagneticInsulator && r!=SCFRecipe::Metal) return;
    const std::string name=NameOf(r);
    if (molecule)
        policy::Refuse("SCFRecipe", "scf.recipe "+name+" on a molecule",
                       "a molecule takes Auto or Insulator only: the "+name+" recipe is Kerker-preconditioned Pulay, which mixes in G space "
                       "(doc/SCFRobustnessPlan.md R4.1, ruling (c))");
    if (kT==0.0)
        policy::Refuse("SCFRecipe", "scf.recipe "+name+" at smearingkT 0",
                       "no integer aufbau at a degenerate d frontier or a metal's Fermi level (doc/SCFRobustnessPlan.md §3 row 2': J5, F4); "
                       "state smearingkT >= the frontier splitting (doc/Pins.md pin 15a), typically 1e-3...5e-3 Ha -- smearing is a model "
                       "choice, so the recipe never sets it");
}

//! The accelerator a stage runs.  (Whether a restored Ladder STARTS on its GDM rung is not the chooser's: it is the one rule
//! CalculationImp::RestoredStartOnGDM, which also asks whether an atom moved -- OOD-SOLID V-FACADE-HOIST (3); the chooser's old
//! forceGDMRung, read by no production code after that, was removed 2026-12-20.)
struct RecipeAccelerator
{
    SCFAccelerators::Type type;
};
//! \brief THE ACCELERATOR (§3's accelerator column).  A stated \a asked (not Auto) is obeyed.  Otherwise:
//!   a COLD or CARRIED stage -> Null, so the mixer runs its density history alone (R1.1: no Fock history beside it -- they fight,
//!                              measured 2026-10-22).  A carried stage may have a NEW Hamiltonian or kT: GDM there false-converges on
//!                              its own small steps (F3);
//!   a RESTORED stage at kT = 0 with every virtual built -> the Ladder (same Hamiltonian, the density IS the answer: the restore arms
//!                              its GDM rung by CalculationImp::RestoredStartOnGDM);
//!   a RESTORED smeared stage   -> DIIS (GDM would minimise an integer D' and never apply the smearing; `SolidState.SmearedExactResume_
//!                                 StartsAtTheSavedState`); a RESTORED partial eigensolve (\a numBands > 0) -> DIIS (GDM needs every virtual).
//! A NAMED MagneticInsulator or Metal stage runs Null in EVERY column, its restored one included (Q-R ruling (b), 2026-11-13): its
//! K+P history is the accelerator.
inline bool RestoresOnKerkerPulay(SCFRecipe r)
{
    const SCFRecipe R=Resolved(r);
    return R==SCFRecipe::MagneticInsulator || R==SCFRecipe::Metal;
}
inline RecipeAccelerator ChooseAccelerator(SCFRecipe r, SCFStageKind k, SCFAccelerators::Type asked, double kT, int numBands)
{
    using T=SCFAccelerators::Type;
    if (asked!=T::Auto)               return {asked};
    if (k!=SCFStageKind::Restored)    return {T::Null};
    if (RestoresOnKerkerPulay(r))     return {T::Null};
    if (kT==0.0 && numBands==0)       return {T::Ladder};
    return {T::DIIS};
}

//! \brief Does an accelerator of type \a t keep a FOCK history?  DIIS yes; the Ladder yes (\c SCFAcceleratorLadder::ExtrapolatesFock is
//! "ANY rung", so a Ladder started on its GDM rung answers true from iteration 1); GDM and Null no.  A fact of the TYPE, which the stage
//! policy has chosen before anything is built; the unit test \c SCFRecipe.ExtrapolatesFockIsTheBuiltAcceleratorsTypeByType holds it to
//! \c SCFAccelerator::ExtrapolatesFock on every built instance.  \c Auto is not a type yet: THROWS (resolve the accelerator first).
bool ExtrapolatesFock(SCFAccelerators::Type t);

//! \brief THE MIXER'S ARITHMETIC: \a p with \c p.Mixer resolved to a concrete mode and its knobs filled (the result's \c Mixer is never
//! \c Auto).  \a gSpace = the run's density mixes in G space (a cell); \a fockExtrapolates = the stage's accelerator keeps a Fock history,
//! beside which \c Auto stays LINEAR (a density history next to a Fock history fights, measured 2026-10-22); \a recipe = what \c Auto
//! becomes otherwise.  A hand-set knob is kept under \c Auto (\c PulayDepth > 0 -> Pulay, \c KerkerG0 > 0 -> Kerker) on a cell; a
//! molecule or an atom mixes LINEAR.  Idempotent.  THROWS \c std::invalid_argument on a mixer that cannot run (an explicit G-space mode
//! without its knob or without \a gSpace; a density history beside a Fock history, R1.1): \c ResolveStageMixer refuses each of these
//! first, by policy, so a facade never meets the throw.  It moved here from the library (qchem.SCFParams) with OOD-SOLID G5, unchanged.
SCFParams ResolveMixing(const SCFParams& p, bool gSpace, bool fockExtrapolates, const MixingRecipe& recipe);

//! \brief POLICY StageMixer: the concrete mixer a stage runs, from what was \a stated, whether the run mixes in G space (\a gSpace: a cell
//! yes, a molecule or an atom no -- known by STRUCTURE) and the accelerator type the stage CHOSE (\a chosen, never \c Auto).  REFUSES, by
//! name, what cannot run: policy DensityMixerGSpace (a G-space mixer, or a G-space knob \c Auto would drop, on a run with no G space) and
//! policy DensityMixer (Kerker with no G0, Pulay with no depth, a density history beside a Fock history).  Then \c ResolveMixing.  The
//! choice itself is reported where the stage files its recipe (\c ReportRecipe's row carries the resolved mixer).  \a where names the run
//! and the stage for the refusal ("a molecule, schedule stage 1").  Every facade calls it at stage entry, and the setups at Admit.
SCFParams ResolveStageMixer(const SCFParams& stated, bool gSpace, SCFAccelerators::Type chosen, const MixingRecipe& autoRecipe,
                            const std::string& where);

//! A stage's SCF parameters with the recipe's mixer knobs filled, and the stated knobs that differ from the recipe (the DEVIATIONS).
struct RecipeKnobs
{
    SCFParams                params;
    std::vector<std::string> deviations;
};
//! \brief THE MIXER KNOBS (§3's mixer column) a NAMED regime fills on a cold or carried stage.  Insulator (and so Auto) fills nothing:
//! its Pulay-D is \c theAutoMixing, which \c ResolveStageMixer applies to an Auto mixer with no Fock history.  MagneticInsulator and Metal
//! fill \c theKerkerPulayRecipe into every knob left at its \c SCFParams default; a knob the caller stated WINS and is a deviation.  The
//! \c Mixer stays as stated (Auto keeps resolving through \c ResolveMixing, which keeps a hand-set history), so a deck that moves its
//! K+P knobs into `scf.recipe` runs bit-identically.  A RESTORED stage: Insulator (and Auto) fills nothing (its row 4 is DIIS / the
//! Ladder beside linear); MagneticInsulator and Metal fill the same K+P with \c theRestoredPulayStart (Q-R ruling (b)).
inline RecipeKnobs FillRecipeKnobs(SCFRecipe r, SCFStageKind k, const SCFParams& p)
{
    RecipeKnobs out{p, {}};
    const SCFRecipe R=Resolved(r);
    if (R==SCFRecipe::Insulator) return out;
    const SCFParams d{};
    auto num=[](double x){std::ostringstream s; s<<x; return s.str();};
    if (p.Mixer!=SCFParams::Mixing::Auto)
    {
        out.deviations.push_back("mixer stated (the recipe's knobs are not filled)");
        return out;
    }
    MixingRecipe K=theKerkerPulayRecipe;
    if (k==SCFStageKind::Restored) K.start=theRestoredPulayStart;
    SCFParams& q=out.params;
    if (q.KerkerG0==d.KerkerG0)               q.KerkerG0=K.G0;           else if (q.KerkerG0!=K.G0)          out.deviations.push_back("kerkerG0 "+num(q.KerkerG0));
    if (q.PulayDepth==d.PulayDepth)           q.PulayDepth=K.depth;      else if (q.PulayDepth!=K.depth)     out.deviations.push_back("pulayDepth "+num(q.PulayDepth));
    if (q.PulayStart==d.PulayStart)           q.PulayStart=K.start;      else if (q.PulayStart!=K.start)     out.deviations.push_back("pulayStart "+num(q.PulayStart));
    if (q.StartingRelaxRo==d.StartingRelaxRo) q.StartingRelaxRo=K.relax; else if (q.StartingRelaxRo!=K.relax) out.deviations.push_back("startingRelaxRo "+num(q.StartingRelaxRo));
    if (q.UseMOM)                                                        out.deviations.push_back("useMOM true (the recipe runs no MOM: it fights K+P, A7)");
    return out;
}

//! \brief ROW 4's STEP: an Auto accelerator on a RESTORED density pairs with a LINEAR mixer (beside its Fock history), whose START
//! and CEILING are capped at \c theRestoredLinearStep.  \a resolvesLinear = the stage's mixer resolves to linear (\c ResolveStageMixer).
//! A stated accelerator keeps the caller's step.
inline SCFParams CapRestoredStep(SCFStageKind k, SCFAccelerators::Type asked, const SCFParams& p, bool resolvesLinear)
{
    SCFParams q=p;
    if (k==SCFStageKind::Restored && asked==SCFAccelerators::Type::Auto && resolvesLinear)
    {
        q.StartingRelaxRo=std::min(q.StartingRelaxRo, theRestoredLinearStep);
        q.MaxRelaxRo     =std::min(q.MaxRelaxRo,      theRestoredLinearStep);
    }
    return q;
}

//! \name POLICY RestoredStart: WHERE A RESTORED RUN STARTS (user ruling 2026-12-28, "Yes, build it"; doc/Records/ReturnedStateGate.md §6)
//! A restored D is either the FIRST WORKING DENSITY (the run starts AT the saved state: \c SeedRole::AtSavedState, and Pulay from the first
//! step), or it only builds the first Fock, whose fill is the working density (\c SeedRole::WorkingDensity): one undamped step away.  That step
//! multiplies the error by the dielectric response, 26 on beta-MnO2 r015, and priming at 0.45 by 11 more each time.
//!@{
//! What the restart judge found, as this policy reads it (\c RestartSummary).
struct RestoredStateFacts
{
    bool exact        = false;   //!< no difference from the saving run
    bool spinsChanged = false;   //!< widened to polarized, or another multiplicity: far from its fixed point on purpose
};
struct RestoredStart
{
    bool        atSavedState;   //!< the saved D is the first working density
    std::string decided, why;
};
//! An EXACT resume starts at the saved state on every accelerator.  A WARM one does where the stage runs on DENSITY MIXING (accelerator
//! \a chosen Null, \a p's mixer not linear) with the same spins; every other warm restore keeps the first Fock's fill.  MOVED ATOMS are no
//! exception, though the carried D is then not exactly N electrons: Si Gamma moved 0.036 / 0.18 bohr (7.9997 / 7.994 e) lands on the cold energy,
//! 11 -> 9 and 12 -> 10 iterations on Pulay-D, 8 -> 9 and 10 -> 11 on Kerker-Pulay at pulayStart 0 (lane A 2026-12-28).
RestoredStart ChooseRestoredStart(const RestoredStateFacts& state, SCFAccelerators::Type chosen, const SCFParams& p);
//! The mixing such a run iterates on.  \c decided is empty when the mixer has no Pulay history or no priming to drop.
struct RestoredPulay
{
    SCFParams   params;
    bool        statedKept = false;   //!< the caller's own pulayStart won (user ruling 2026-11-19): the row is a warning
    std::string decided, why;
};
//! \a resolved with its Pulay history from the first step, unless \a stated (the stage's parameters before the mixer was resolved) names a
//! start of its own, which wins.  (An unstated \c PulayStart is 0, so any other value was stated or is a recipe's fill.)
RestoredPulay ChooseRestoredPulay(const SCFParams& stated, const SCFParams& resolved);
//!@}

//! The §3 row a (regime, stage) cell is.
inline const char* RowOf(SCFRecipe r, SCFStageKind k)
{
    if (k==SCFStageKind::Restored) return RestoresOnKerkerPulay(r) ? "row 4, the K+P restore" : "row 4";
    if (k==SCFStageKind::Carried)  return "row 5";
    switch (Resolved(r))
    {
    case SCFRecipe::MagneticInsulator: return "row 2";
    case SCFRecipe::Metal:             return "row 3";
    default:                           return "row 1";
    }
}

//! The mixer a RESOLVED \a p builds, in words.
inline std::string DescribeMixer(const SCFParams& p)
{
    using M=SCFParams::Mixing;
    std::ostringstream s;
    switch (p.Mixer)
    {
    case M::Linear: s<<"linear D-mixing, step "<<p.StartingRelaxRo<<" (ceiling "<<p.MaxRelaxRo<<")"; break;
    case M::Kerker: s<<"Kerker(G0 "<<p.KerkerG0<<"), step "<<p.StartingRelaxRo; break;
    case M::Pulay:
        s<<(p.KerkerG0>0.0 ? "Kerker(G0 " : "Pulay on D (");
        if (p.KerkerG0>0.0) s<<p.KerkerG0<<")-Pulay (";
        s<<"alpha "<<p.StartingRelaxRo<<", depth "<<p.PulayDepth<<", start "<<p.PulayStart<<")"; break;
    case M::Auto:   s<<"Auto (unresolved)"; break;
    }
    return s.str();
}

//! \brief THE POLICY'S REPORT, one per Converge (CLAUDE.md "every policy reports itself"): one `policy` row at the caller's report cursor,
//! which the console renders where it was filed (\c report::RowConsole::OnClose).  \a built = the accelerator \c ChooseAccelerator gave; \a resolved = the
//! stage's parameters as \c ResolveStageMixer resolved them; \a statedBy = who stated a non-Auto accelerator ("" = the caller, a deviation).
inline void ReportRecipe(const std::string& label, SCFRecipe r, SCFStageKind k, SCFAccelerators::Type asked, SCFAccelerators::Type built,
                         const SCFParams& resolved, const std::vector<std::string>& deviations, const std::string& statedBy={},
                         const std::string& rowOverride={})
{
    const SCFRecipe R=Resolved(r);
    const std::string acc=NameOf(built);
    std::ostringstream d;
    d<<NameOf(r);
    if (r==SCFRecipe::Auto) d<<" -> "<<NameOf(R);
    d<<", "<<NameOf(k)<<" stage";
    if (k==SCFStageKind::Restored) d<<", kT "<<resolved.SmearingkT;
    const std::string row = rowOverride.empty() ? std::string("SCFRobustnessPlan §3 ")+RowOf(r,k) : rowOverride;
    d<<" ("<<row<<"): accelerator "<<acc;
    if (asked!=SCFAccelerators::Type::Auto) d<<(statedBy.empty() ? " (stated)" : " (stated by "+statedBy+")");
    d<<" + "<<DescribeMixer(resolved);
    if (!deviations.empty())
    {
        d<<"; stated beside it:";
        for (size_t i=0; i<deviations.size(); ++i) d<<(i ? ", " : " ")<<deviations[i];
        d<<" (deviation"<<(deviations.size()>1 ? "s" : "")<<")";
    }
    const std::string why = r==SCFRecipe::Auto
        ? "Auto resolves every stage to Insulator until it can detect a metal or a magnetic frontier (R4.1 as ruled for B5)"
        : k==SCFStageKind::Restored && RestoresOnKerkerPulay(r)
        ? "the deck's scf.recipe: a named "+std::string(NameOf(R))+" restores on its own K+P history from iteration 1, not row 4's DIIS + linear "
          "(Q-R ruling (b), user 2026-11-13)"
        : "the deck's scf.recipe";
    report::json detail{{"recipe",NameOf(r)}, {"regime",NameOf(R)}, {"stage",NameOf(k)}, {"row",row},
                        {"accelerator",acc}, {"mixer",DescribeMixer(resolved)}, {"deviations",deviations}};
    policy::Report("SCFRecipe", d.str(), policy::Verdict::Choose, why, std::nullopt, detail);
}

} // namespace qchem
