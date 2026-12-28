// File: Calculation/Imp/SCFRecipe.C  The bodies of the stage-mixer policy (interface and docs: ../SCFRecipe.C).
module qchem.SCFRecipe;
import std.compat;
import qchem.Policy;   // policy::Refuse: each refusal files its row

namespace qchem
{

bool ExtrapolatesFock(SCFAccelerators::Type t)
{
    using T=SCFAccelerators::Type;
    switch (t)
    {
    case T::DIIS:   return true;
    case T::Ladder: return true;    // "ANY rung" (SCFAcceleratorLadder::ExtrapolatesFock): its DIIS rung is built from iteration 1
    case T::GDM:    return false;
    case T::Null:   return false;
    case T::Auto:   break;
    }
    throw std::logic_error("ExtrapolatesFock: the accelerator type is Auto -- the stage policy (ChooseAccelerator, AdmitAccelerator) "
                           "resolves it before the mixer is resolved");
}

//! R1.1 (doc/SCFRobustnessPlan.md P1): THROWS when a density history (Pulay) would run beside a Fock history.  Evidence: free MnO
//! with Ladder DIIS + density Pulay never took max|ΔD| below 1e-2 (A1, 2026-09-20); Pulay on ρ beside DIIS stalled Si k222 and
//! diverged Si Γ (A2, 2026-10-22).  Two extrapolators each extrapolate the other's output.
static void RequireOneExtrapolator(bool fockExtrapolates, const char* densityHistory)
{
    if (fockExtrapolates)
        throw std::invalid_argument(std::string("SCFParams (R1.1): ")+densityHistory+" keeps a density HISTORY, and the run's "
            "accelerator keeps a FOCK history (DIIS, or a Ladder with a DIIS rung) -- at most one extrapolator may be live "
            "(doc/SCFRobustnessPlan.md A1, A2).  Use the Null accelerator (or GDM) with Pulay, or linear/Kerker mixing beside DIIS.");
}

SCFParams ResolveMixing(const SCFParams& p, bool gSpace, bool fockExtrapolates, const MixingRecipe& recipe)
{
    using M = SCFParams::Mixing;
    SCFParams r=p;
    switch (p.Mixer)
    {
    case M::Linear:
        return r;
    case M::Kerker:
    case M::Pulay:
        if (!gSpace && !(p.Mixer==M::Pulay && p.KerkerG0<=0.0))   // Pulay at G0 = 0 mixes D: any run (PulayDMixer)
            throw std::invalid_argument("SCFParams: Kerker / Kerker-preconditioned Pulay mixing needs a periodic (G-space) run; "
                                        "use Mixing::Linear, or Mixing::Pulay with KerkerG0 = 0 (Pulay on D).");
        if (p.Mixer==M::Kerker && p.KerkerG0<=0.0)
            throw std::invalid_argument("SCFParams: Mixing::Kerker needs KerkerG0 > 0.");
        if (p.Mixer==M::Pulay && p.PulayDepth<=0)
            throw std::invalid_argument("SCFParams: Mixing::Pulay needs PulayDepth > 0.");
        if (p.Mixer==M::Kerker) r.PulayDepth=0;
        if (p.Mixer==M::Pulay) RequireOneExtrapolator(fockExtrapolates, "Mixing::Pulay");
        return r;
    case M::Auto:
        break;
    }
    if (!gSpace)              { r.Mixer=M::Linear; return r; }   // molecules / atoms: linear D-mixing
    if (p.PulayDepth>0)                                          // a hand-set recipe is kept as it was -- unless it is illegal
    {
        RequireOneExtrapolator(fockExtrapolates, "Mixing::Auto with a hand-set PulayDepth");
        r.Mixer=M::Pulay; return r;
    }
    if (p.KerkerG0>0.0)       { r.Mixer=M::Kerker; return r; }
    if (fockExtrapolates)     { r.Mixer=M::Linear; return r; }   // beside DIIS: linear + DIIS
    r.StartingRelaxRo=recipe.relax; r.KerkerG0=recipe.G0;
    r.Mixer=M::Pulay; r.PulayDepth=recipe.depth; r.PulayStart=recipe.start;
    return r;
}

SCFParams ResolveStageMixer(const SCFParams& p, bool gSpace, SCFAccelerators::Type chosen, const MixingRecipe& autoRecipe,
                            const std::string& where)
{
    using M=SCFParams::Mixing;
    // POLICY DensityMixerGSpace: a run with NO G-space density (a molecule, an atom) has no Kerker to screen with.
    if (!gSpace)
    {
        std::string what;
        if (p.Mixer==M::Kerker)                                what="scf.mixer Kerker";
        else if (p.Mixer==M::Pulay && p.KerkerG0>0.0)          what="scf.mixer Pulay with scf.kerkerG0 > 0 (Kerker-preconditioned)";
        else if (p.Mixer==M::Auto && p.KerkerG0>0.0)           what="scf.kerkerG0 > 0 under scf.mixer Auto (which would drop it)";
        else if (p.Mixer==M::Auto && p.PulayDepth>0)           what="scf.pulayDepth > 0 under scf.mixer Auto (which would drop it for linear mixing)";
        if (!what.empty())
            policy::Refuse("DensityMixerGSpace", what+" on "+where,
                           "Kerker screens the density in G space, which only a periodic run has; a molecule or an atom mixes its density matrix -- "
                           "To fix this, please state scf.mixer Linear, or scf.mixer Pulay with scf.kerkerG0 0 (Pulay on D)");
    }
    // POLICY DensityMixer: a mixer whose knob was not stated, or a density history beside a Fock history.
    if (p.Mixer==M::Kerker && p.KerkerG0<=0.0)
        policy::Refuse("DensityMixer", "scf.mixer Kerker with no scf.kerkerG0 on "+where,
                       "Kerker screens the density at a wavevector G0, and none was stated -- To fix this, please state scf.kerkerG0 (> 0, "
                       "in 1/bohr; 1.0 is the banked K+P value), or scf.mixer Pulay");
    if (p.Mixer==M::Pulay && p.PulayDepth<=0)
        policy::Refuse("DensityMixer", "scf.mixer Pulay with no scf.pulayDepth on "+where,
                       "Pulay mixes over a HISTORY of densities, and its length was not stated -- To fix this, please state scf.pulayDepth "
                       "(8 is the periodic default), or scf.mixer Linear");
    const bool densityHistory = p.Mixer==M::Pulay || (p.Mixer==M::Auto && gSpace && p.PulayDepth>0);
    if (densityHistory && ExtrapolatesFock(chosen))
        policy::Refuse("DensityMixer", std::string(p.Mixer==M::Pulay ? "scf.mixer Pulay" : "scf.pulayDepth > 0 under scf.mixer Auto (a Pulay history)")
                       +" beside the "+NameOf(chosen)+" accelerator on "+where,
                       "Pulay keeps a density history and DIIS a Fock history, and two extrapolators each extrapolate the other's output: at "
                       "most one may be live (doc/SCFRobustnessPlan.md R1.1) -- To fix this, please state accelerator GDM (or Null on a periodic "
                       "run) beside Pulay, or scf.mixer Linear beside DIIS");
    return ResolveMixing(p, gSpace, ExtrapolatesFock(chosen), autoRecipe);
}

RestoredStart ChooseRestoredStart(const RestoredStateFacts& state, SCFAccelerators::Type chosen, const SCFParams& p)
{
    const std::string at="the saved density is the first working density", fill="the first Fock's fill is the first working density";
    if (state.exact)
        return {true, at, "an exact resume: the saved state is this run's own (beta-MnO2 r015: one undamped step away re-opened drho 6e-6 as 1e-2)"};
    const bool densityMixing = chosen==SCFAccelerators::Type::Null && p.Mixer!=SCFParams::Mixing::Linear;
    if (!densityMixing)
        return {false, fill, "a warm restore that does not run on density mixing alone: starting at the saved density is not measured there"};
    if (state.spinsChanged)
        return {false, fill, "the run changes the saved spin arrangement, so it starts far from its fixed point on purpose"};
    return {true, at, "a warm restore on density mixing: the step to the first Fock's fill is undamped and leaves a soft fixed point (beta-MnO2 "
                      "r015: not converged in 20 rows, 1 from the saved density; NiO k222 4 -> 3, MnO k222 3 -> 3; user ruling 2026-12-28)"};
}

RestoredPulay ChooseRestoredPulay(const SCFParams& stated, const SCFParams& resolved)
{
    RestoredPulay r{.params=resolved};
    if (resolved.PulayDepth<=0) return r;
    if (stated.PulayStart>0)
    {
        r.params.PulayStart=stated.PulayStart;   // Auto with no stated depth fills its recipe's start over it
        r.statedKept=true;
        r.decided="the stated pulayStart "+std::to_string(stated.PulayStart)+" is kept on a run that starts at its saved state";
        r.why="a stated knob wins (user ruling 2026-11-19), but plain-Kerker priming is for a start far from the fixed point and can walk a soft "
              "system away from it (beta-MnO2 A1AFM r015: 23 iterations with pulayStart 5, 4 with 0) -- To fix this, please drop scf.pulayStart";
        return r;
    }
    if (resolved.PulayStart<=0) return r;
    r.params.PulayStart=0;
    r.decided="pulayStart "+std::to_string(resolved.PulayStart)+" -> 0 on a run that starts at its saved state";
    r.why="it starts at or next to the fixed point, and plain-Kerker priming is for a start far from it (beta-MnO2 A1AFM r015: 23 iterations with "
          "pulayStart 5, 4 with 0)";
    return r;
}

} // namespace qchem
