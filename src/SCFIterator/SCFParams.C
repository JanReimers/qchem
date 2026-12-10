// File: SCFParams.C Parameters used for controling SCF iteration and convergence.
export module qchem.SCFParams;
import std.compat;
export import qchem.Smearing;   // SCFParams::Smearing(): the occupation function a smeared stage fills with

namespace qchem {

// Defaults are the proven molecular-HF recipe (matches M_HF_U / the bridge): they converge a
// neutral molecule (e.g. water/dzvp) out of the box, so a facade caller can write
// `calc.Converge({.NMaxIter=60})` and override only what they care about.  Positional aggregate
// init (`{20,1e-4,...}`) and per-field assignment (`par.MinΔρPerElectron=...`) both still work unchanged --
// default member initializers do not disqualify the aggregate.
//! A convergence GATE: a threshold the iterate's measure must fall below, or OFF (\c std::nullopt).  Off used to be spelled
//! 1e30 -- a sentinel every reader had to recognise (`minFD<1e30`) and every printer showed as "(1e+30)"; nullopt says it.
export using Gate = std::optional<double>;
//! Does \a value pass \a gate?  An off gate passes everything.
export inline bool Meets(const Gate& gate, double value) {return !gate || value<*gate;}

//! \brief THE LOWER SIDE OF A PERIODIC RUN'S FIRST-ITERATE REFUSAL (OpenWork "The periodic first-iterate refusal is a SCALE", lane H
//! 2026-11-25): a first iterate whose energy lies below \c energy is refused as a COLLAPSE.  The iterator only compares; how the floor
//! was derived is the policy layer's (\c SolidSetup: the free-atom reference and the cohesive allowance, kept apart), and \c basis says
//! it in the words the refusal quotes.  An EMPTY \c energy is a run with no floor (a species without a free-atom energy), \c basis then
//! saying why.  Measured motivation: a near-singular overlap (Li bcc q3, a diffuse s 0.04 kept, lambda_min 1.3e-7) put ONE Li atom's
//! first iterate at -1418 Ha against the free atom's -7.4, and the run iterated for 24 h without complaint.
export struct FirstIterateFloor
{
    std::optional<double> energy;   //!< Ha: the lowest first-iterate total energy that is physical; empty = no floor
    std::string           basis;    //!< how \c energy was derived (quoted by the refusal), or why there is none
};

export struct SCFParams
{
    //! Max allowed iterations -- a SAFETY NET, never the recipe: a run that ends here is reported (qchem.SCFCap) and fails a
    //! test (user 2026-10-29).  100 (was 20): the facade constructors converge on these defaults, and 20 stopped real runs
    //! just short of their gates (the Si PP atom at [F,D] 1.6e-5 vs 1e-5).
    size_t NMaxIter        = 100;
    //! THE density convergence gate (D-MINDRHO, 2026-10-22; was \c MinΔρPerElectron, whose meaning depended on the mixer): converged
    //! when the step would still move fewer than this many electrons PER ELECTRON, \f$\int|\rho_{out}-\rho_{in}|\,d^3r/N\f$
    //! on the run's own real-space quadrature (per spin channel for a polarized run; see \c Δρmeasure).  A Hamiltonian with no
    //! such quadrature (HF, 1-electron, an auxiliary Vxc fit) compares \f$\sqrt{\mathrm{Tr}(\Delta D\,S\,\Delta D\,S)}/N\f$
    //! instead (\c tHamiltonian::DeltaRho).  ONE default serves both: on HF H2O, CH4, N2, CO, O2 (triplet) and the Be, B, Ne, Fe atoms the S-metric norm stayed
    //! within 0.4-2.3x of the L1 measure near this gate (2026-11-04), and \c MinFD is the gate that usually binds.
    Gate   MinΔρPerElectron = 1e-4;
    //! WHAT THE GATE MEASURES.  L1PerElectron (default) = the one intensive residual above, computed once in the SCF
    //  iterator, the same number for every mixer, representation and system (a field mixer's in/out fields are presented
    //  alike).  It REPLACED "MixerResidual" -- whatever the mixer reported: max|ρ̃_out(G)−ρ̃_in(G)| on the Kerker/Pulay
    //  path, Σ‖ΔD‖_F/N on the linear-D path -- which the calibration (2026-10-22) found ~faithful for linear mixing but
    //  50-120x LOOSE for Kerker/Pulay (runs "converged" with ~2 % of the electrons still moving).  MaxΔD = CP2K's EPS_SCF
    //  measure: max_ij|D_ij−D'_ij| between successive OUTPUT density matrices, un-normalised (qs_scf_loop_utils.F); then
    //  \c MinΔρPerElectron is compared with THAT -- select it with the EPS_SCF value when an iteration count is to be
    //  compared with a CP2K deck's.
    enum class Measure { L1PerElectron, MaxΔD };
    Measure Δρmeasure      = Measure::L1PerElectron;
    //! |[F,D] - [F,D]_old| for convergence -- RETIRED AS A DEFAULT GATE (user 2026-10-29): off unless a run sets it.
    //! It is a STAGNATION measure, not the orbital gradient: near convergence it is as large as [F,D] itself, so the old
    //! 1e-7 default silently demanded [F,D] ~ 1e-7 and overrode MinFD (1e-5) -- converged water runs ([F,D] 3.8e-7, still
    //! shrinking 1.5e-7 a step) never met it and ran out their caps -- and it passes by accident when [F,D] STALLS high.
    //! Orbital convergence is MinFD (the worst irrep's [F,D]); tighten that for a run that needs more.
    Gate   MinΔFD;
    Gate   MinΔE;                    //Minimum RELATIVE total-energy change |ΔE/E| for convergence (default
                                     //  off).  The physical gate for a NON-variational SCF (density-fit /
                                     //  GPW collocation) whose [F,D]/Δρ limit-cycle above the fit floor while
                                     //  the total energy is settled -- see doc/GPWPlan.md.
    Gate   MinVirial;                //Max |error| in the virial ratio -V/K.  DEFAULT OFF, because
                                     //  the test below is |err| < MinVirial: a SMALL threshold is STRICT,
                                     //  not lax.  The old 1e-13 default read as "off" but was the tightest
                                     //  possible gate -- unsatisfiable, so it could only ever BLOCK
                                     //  convergence.  It never bit because every serious caller sets this.
                                     //  Turn it ON (e.g. 4e-2) for what it is actually good at: very
                                     //  high-precision ATOM work on BSpline bases, where -V/K=2 is a real
                                     //  accuracy check (user 2026-08-10).  Meaningless under a
                                     //  pseudopotential -- V1.27's IsVirialValid() drops the gate there
                                     //  automatically, so no caller has to remember.
    Gate   MinFD           = 1e-5;   //Minimum error from SCF accelerator.  i.e. [F,D] (orbital gradient).
    double StartingRelaxRo = 1.0;    //relaxation for mixing Ro.  Dynamically adjusted during iterations.
    //! The CEILING of linear D-mixing's adaptive step (\c StartingRelaxRo is only where it starts).  1.0 = passthrough allowed.
    //! A RESTART recipe sets 0.3 (CLAUDE.md: a restart's linear fallback runs at 0.2-0.3, not 1.0) -- capping only the start
    //! let the adaptive rule grow straight back to 1.0 (the Si frozen-χ ±α runs, 2026-10-29).
    double MaxRelaxRo      = 1.0;
    //! The FLOOR of linear D-mixing's adaptive step: a retraction (a step that made [F,D] worse) shrinks α by 0.8, never below
    //! this.  0 (default) = no floor -- every recipe means what it meant.
    double MinRelaxRo      = 0.0;
    //! The linear D-mixing CEILING once a direct minimiser (GDM) has DECLINED this run's density as outside its
    //! integer-occupation manifold -- a kT = 0 fill that shares a partly filled degenerate level (D-DEGEN-FILL) is the
    //! case: GDM's steps then fall back to mixed fixed-point steps for the rest of the run, and CLAUDE.md's rule is that a
    //! declined GDM's linear fallback runs at 0.2-0.3, never 1.0 (the passthrough a molecular GDM recipe otherwise
    //! carries).  The same ceiling holds while a seeded standalone GDM WAITS to engage ([F,D] above its engage threshold;
    //! F- limit-cycled at 0.97 for 100 iterations, lane B 2026-11-17).  Applied once, announced as a hand-off; a field mixer
    //! (Kerker/Pulay) is left alone.
    double DeclinedDirectMinRelax = 0.25;
    //! \brief EMPIRICAL: the RESOLUTION of a direct minimiser's line-search energy, in units of \f$\epsilon_{mach}|E|\f$ -- the
    //! calibration half of GDM's energy floor (the rigorous half is \c GDMEnergyFloorFD, SCFIterator; the two combine in ONE place,
    //! \c tSCFIterator::DirectMinStep, whose hand-off line and \c EnergyFloor record print the bound, this value and the result).
    //! \f$\sigma_E = c\,\epsilon_{mach}|E|\f$ is the smallest energy CHANGE the line search can tell from the evaluation's own noise
    //! (the summation roundoff of a total built from terms of size ~|E| over ~1e5 grid points); a step whose best possible decrease
    //! is below it cannot be judged on E.
    //! MEASUREMENT RECORD (lane B 2026-12-02, OpenWork 3D; `GPW_NaF.Γ_Imp_EnergyRunSizesItsBeckeMeshFromEps_Long`, serial, gdm_trace,
    //! E = -24.431 Ha, Becke (40|60, L29)): at the 12th halving (t = 2.4e-4, where a smooth E(t)-E(0) is ~1e-18) the trace read
    //! +1.1e-14..+1.9e-13; the parabolic line minimum's E(t*)-E(t), ALWAYS positive on the plateaus, +5e-14..+4.2e-13.  The largest,
    //! 4.2e-13 Ha = 77 eps|E|, sets c = 80.  Measured on ONE system (an ionic Gamma cell); a cell with larger cancelling terms may
    //! want more.  0 disables the energy-floor switch (the line search then judges every step on E, as before 2026-12-02).
    double GDMEnergyNoise = 80.0;
    //! Merge eigen levels (like Px,Py Pz) that are equal within +/- MergeTol -- in the level table AND, under
    //! \c DegenerateLevels = Shared, in the kT = 0 fill (\c OccupationConfig::levelTol; D-DEGEN-FILL 2026-11-08).
    double MergeTol        = 1e-4;
    bool   Verbose         = true;   //Display iteration details.  ON by default (user, 2026-10-05): a run's console without its iteration table hides where the time goes.
    //! \brief Feed \f$V_{xc}\f$ the CUSP-DEFICIT correction \f$\rho[D]-\tilde\rho_{fit}\f$ on top of the mixed density,
    //! instead of the fitted \f$\tilde\rho_{mix}\f$ alone (doc/OpenWork.md N4) -- how a Kerker/Pulay run meets doc/Pins.md pin 28
    //! (XC from ρ[D]): at the fixed point \f$\tilde\rho_{mix}=\tilde\rho_{fit}\f$ and XC sees ρ[D] exactly.
    //!
    //! A MIXER-CONSTRUCTION policy, deliberately, not a switch the XC code reads: CP2K parity is a property
    //! of WHICH MIXER WAS BUILT, so it must be decidable at the factory.  TRUE BY DEFAULT since 2026-10-22 (pin 28; user);
    //! false = the pre-pin-28 mixer, XC on the fitted ρ̃_mix (the correction is not even formed) -- a control, not a recipe.
    //! Read only by the Kerker/Pulay mixers (linear D-mixing and GDM already feed XC ρ[D]).  Wired on Kerker and Pulay,
    //! unpolarized and in both spin coordinates; the pair (raster) XC route serves it with its raw shadow and refuses it on
    //! the BALL fallback (DensitySampler_Pair.C).
    bool   XCCuspDeficit   = true;
    double KerkerG0        = 0.0;    //Kerker density-mixing screening wavevector G0 (a.u.^-1).  0 (default) =
                                     //  OFF -> classic linear density-matrix mixing (atoms/molecules unchanged).
                                     //  >0 -> preconditioned rho-mixing on the periodic (GPW/PW) path: damp the
                                     //  low-G charge-transfer slosh by G^2/(G^2+G0^2) (breaks the ionic-crystal
                                     //  limit cycle -- see doc/GPWPlan.md).  Typical G0 ~ 1.0.  dcmplx path only.
    bool   UseMOM          = false;  //Maximum Overlap Method: occupy the orbitals with the largest overlap onto a
                                     //  FIXED reference occupied subspace instead of the lowest eigenvalues.  OFF
                                     //  (default) -> plain aufbau (atoms/molecules unchanged).  ON -> occupied-
                                     //  subspace continuity, the fix for a diving diffuse virtual being aufbau-
                                     //  captured (the NaF Γ occupation-swap instability -- see doc/GPWPlan §0b″).
    int    PulayDepth      = 0;      //Density-face Pulay (density-DIIS) history depth on the periodic ρ̃ path.  0
                                     //  (default) = plain Kerker/linear mixing.  >0 = Kerker-preconditioned Pulay
                                     //  mixing keeping this many (ρ̃_in, ρ̃_out) pairs (VASP/QE/CP2K scheme; the
                                     //  quasi-Newton cure for the charge-transfer slosh -- see doc/SCFStrategyPlan.md).
    int    PulayStart      = 0;      //Prime with plain Kerker for this many iterations before engaging Pulay (only
                                     //  used when PulayDepth>0).  History-based mixing is UNSTABLE far from the fixed
                                     //  point (residuals not yet in the linear-response regime), so descend first,
                                     //  then accelerate -- the density-side of the ladder hand-off.  0 = immediate.
    int    MOMStartIter    = 10;     //Delayed-IMOM reference-capture iteration (only used when UseMOM).  Run plain
                                     //  aufbau for this many fills so the SCF descends to the physical fixed point,
                                     //  THEN capture the occupied subspace ONCE and hold it fixed (the seed is
                                     //  mid-transient, so capturing at iteration 0 anchors garbage).
    Smearing::Kind SmearingKind = Smearing::Kind::FermiDirac;   //The smearing FLAVOUR (2026-12-10): Fermi-Dirac (default), Methfessel-Paxton
                                     //  (order SmearingOrder; 0 = Gaussian) or Marzari-Vanderbilt cold smearing.  SmearingkT is its WIDTH.
    int    SmearingOrder   = 1;      //Methfessel-Paxton order N (N >= 0); ignored by the other flavours
    double SmearingkT      = 0.0;    //The smearing WIDTH sigma (Hartree): for Fermi-Dirac, the electronic temperature kT.  0 (default) = OFF
                                     //  -> integer aufbau (atoms/molecules/gapped solids unchanged).  >0 -> fractional
                                     //  occupations f_i=1/(1+exp((ε_i−μ)/kT)) with μ solved per block by bisection on
                                     //  Σg_i f_i=nₑ; the Mermin −TS enters ONLY the free energy (EnergyBreakdown::MinusTS
                                     //  -> GetTotalEnergy becomes A=E−TS), never H.  The cure for near-gapless occupation
                                     //  flapping (NaF Ecut=160; doc/GPWPlan1.md 4b).  Typical kT ~ 1e-3..1e-2 Ha.
                                     //  Composes with UseMOM via MOMSmearPenalty below (MOM-masked Fermi).
    //! The stage's occupation smearing as one value (flavour, width, order); width 0 = integer fills.
    qchem::Smearing SmearingFunction() const { return {SmearingKind, SmearingkT, SmearingOrder}; }
    double MOMSmearPenalty = 0.0;    //Advanced (only when UseMOM AND SmearingkT>0): the MOM-overlap penalty Λ that
                                     //  pushes LOW-overlap states (diffuse ghosts) up in EFFECTIVE energy
                                     //  ε_i+Λ(1−s_i)² for the Fermi fill, so they stay empty by CHARACTER while
                                     //  the physical frontier smears by TRUE energy.  0 (default) = smearing alone
                                     //  (fills by energy; a diving diffuse ghost would be occupied).  Λ needs only
                                     //  exceed the ghost's dive depth (Ha-scale); doc/GPWPlan1.md 4b.

    bool StopOnAccelExhausted = false; //End the SCF loop when the accelerator declares itself Exhausted()
                                     //  (the LADDER's hand-off trigger fired but the next rung is NOT
                                     //  ENGAGEABLE -- e.g. DIIS out of steam and GDM vetoed by smeared
                                     //  occupations; doc/SCFStrategyPlan.md "Ladder exhaustion bail-out",
                                     //  run 49's 30 wasted DIIS iterations).  OFF (default) = keep grinding
                                     //  (run 38's post-veto tail DID eventually converge).  The annealed
                                     //  driver turns this ON for NON-FINAL stages: their job -- get the
                                     //  density near the next stage's fixed point -- is done at the tie
                                     //  floor, and the cold stage re-arms GDM.

    //! ADVANCED (doc/GPWPlan1.md item 1): the 0h occupation-guard tunings.  Sensible defaults that only
    //! rarely need touching -- the guard exists precisely so users do NOT hand-tune around a pinned
    //! excited state (the expert-system direction: detect, self-correct, and never be silent).
    struct MOMGuardParams
    {
        int HolePersistence = 3;     //Consecutive non-aufbau (hole) iterations before the MOM reference is
                                     //  released (drop + re-arm the delayed-IMOM capture).
        int MaxReleases     = 2;     //Releases per run; a hole surviving them is WARNED loudly at run end.
    };
    MOMGuardParams Guard;            //Advanced: the MOM guard (only consulted when UseMOM).

    //! \brief WHICH density mixer (OpenWork §3 "Kerker/Pulay as the DEFAULT mixer"; user 2026-10-04: *"in general
    //! Kerker/Pulay should be the default mixer"*).
    //!
    //! \c Auto (default) is resolved by the ITERATOR, which knows whether it can mix in G space and whether its accelerator
    //! keeps a Fock history (\c ResolveMixing below): a periodic run with NO Fock extrapolator gets Pulay on D (no Kerker:
    //! user 2026-10-26, pin 28) with ITS OWN recipe (\c theAutoMixing -- \c StartingRelaxRo's 1.0 default is LINEAR's step);
    //! a molecule/atom, or a run beside DIIS, gets linear D-mixing at \c StartingRelaxRo (Pulay beside DIIS fights; the solid
    //! facade's \c Auto accelerator is the other half of the pair).  A caller
    //! that already set a G-space knob (\c KerkerG0>0, \c PulayDepth>0) keeps exactly that recipe under \c Auto, so
    //! every hand-tuned recipe in the tree means what it meant.  The explicit modes say what they read: \c Linear =
    //! \c StartingRelaxRo only (the G-space knobs are ignored); \c Kerker = \c KerkerG0 (>0), no history; \c Pulay =
    //! \c PulayDepth (>0), \c PulayStart, \c KerkerG0 (0 = an unpreconditioned history).  Kerker and Pulay THROW on a
    //! run that cannot mix in G space.
    enum class Mixing { Auto, Linear, Kerker, Pulay };
    Mixing Mixer           = Mixing::Auto;
    //! \brief HOW a kT = 0 fill distributes a partly filled DEGENERATE level that nothing stated (D-DEGEN-FILL, user 2026-11-08):
    //! \c OrbitalByOrbital (the occupied orbitals inside the level are whichever the eigensolver listed first) or \c Shared (every
    //! member the same share: the kT -> 0 Fermi limit, D invariant to the rotation inside the level; the level is \c MergeTol wide).
    //! \c Auto = the FACADE chooses, as a policy that reports itself (Solid: Shared; Molecule: by model); a caller that drives the
    //! iterator directly gets OrbitalByOrbital, the framework's plain integer rule.  A stated order (MOM, a held fill, an Atom_EC
    //! count per m) wins exactly under either.  Deck key \c degenerateLevelFill.
    enum class DegenerateLevelFill { Auto, OrbitalByOrbital, Shared };
    DegenerateLevelFill DegenerateLevels = DegenerateLevelFill::Auto;
};

//! The density-mixing recipe \c Mixing::Auto resolves to on a periodic run (\c ResolveMixing).
export struct MixingRecipe
{
    double relax;   //!< the mixing step α (→ \c StartingRelaxRo)
    double G0;      //!< Kerker screening wavevector, a.u.⁻¹ (→ \c KerkerG0)
    int    depth;   //!< Pulay history depth (→ \c PulayDepth)
    int    start;   //!< plain-Kerker priming iterations before the history engages (→ \c PulayStart)
};
//! THE default periodic mixer: PULAY ON D (user 2026-10-26) -- the history on density matrices, so V_xc sees rho[D] with no
//! fit and no cusp deficit (pin 28), and no rho-tilde is built per iteration (the Kerker arm cost a vacuum box 20x per
//! iteration).  The step/history are the banked Kerker/Pulay recipe's (free MnO AFM-II, Si k211 FD gate), close to VASP's
//! AMIX 0.4 and CP2K's ALPHA 0.4 + NBUFFER; Kerker (G0 > 0) is a stated choice, not the default.
export inline constexpr MixingRecipe theAutoMixing{.relax=0.45, .G0=0.0, .depth=8, .start=5};

//! R1.1 (doc/SCFRobustnessPlan.md P1): THROWS when a density history (Pulay) would run beside a Fock history.  Evidence: free MnO
//! with Ladder DIIS + density Pulay never took max|ΔD| below 1e-2 (A1, 2026-09-20); Pulay on ρ beside DIIS stalled Si k222 and
//! diverged Si Γ (A2, 2026-10-22).  Two extrapolators each extrapolate the other's output.
inline void RequireOneExtrapolator(bool fockExtrapolates, const char* densityHistory)
{
    if (fockExtrapolates)
        throw std::invalid_argument(std::string("SCFParams (R1.1): ")+densityHistory+" keeps a density HISTORY, and the run's "
            "accelerator keeps a FOCK history (DIIS, or a Ladder with a DIIS rung) -- at most one extrapolator may be live "
            "(doc/SCFRobustnessPlan.md A1, A2).  Use the Null accelerator (or GDM) with Pulay, or linear/Kerker mixing beside DIIS.");
}

//! \brief Resolve \c p.Mixer to a concrete mode with its knobs filled; the result's \c Mixer is never \c Auto.
//! \a gSpace = can this run mix in G space (the periodic iterator asks its density); \a fockExtrapolates = the run's accelerator
//! keeps a Fock history (DIIS, a ladder with a DIIS rung), beside which \c Auto stays LINEAR -- a density history next to a Fock
//! history fights (measured 2026-10-22); \a recipe = what \c Auto becomes otherwise.
//! Idempotent: resolving a resolved value returns it unchanged.  Throws on an explicit G-space mode without its knob,
//! or without \a gSpace, and on a density HISTORY beside a Fock history (doc/SCFRobustnessPlan.md R1.1: at most ONE
//! extrapolator is live -- Pulay is a history, Kerker and linear α are not).
export inline SCFParams ResolveMixing(const SCFParams& p, bool gSpace, bool fockExtrapolates=false,
                                     const MixingRecipe& recipe=theAutoMixing)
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
    if (!gSpace)              { r.Mixer=M::Linear; return r; }   // molecules / atoms: today's linear D-mixing
    if (p.PulayDepth>0)                                          // a hand-set recipe is kept as it was -- unless it is illegal
    {
        RequireOneExtrapolator(fockExtrapolates, "Mixing::Auto with a hand-set PulayDepth");
        r.Mixer=M::Pulay; return r;
    }
    if (p.KerkerG0>0.0)       { r.Mixer=M::Kerker; return r; }
    if (fockExtrapolates)     { r.Mixer=M::Linear; return r; }   // beside DIIS: today's linear + DIIS
    r.StartingRelaxRo=recipe.relax; r.KerkerG0=recipe.G0;
    r.Mixer=M::Pulay; r.PulayDepth=recipe.depth; r.PulayStart=recipe.start;
    return r;
}



} // namespace qchem