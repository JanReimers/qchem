// File: DensityMixer.C  The DENSITY-FACE of SCF convergence (doc/SCFStrategyPlan.md).
//! \file DensityMixing/DensityMixer.C
//! \brief The DENSITY-FACE of SCF convergence (doc/SCFStrategyPlan.md).
//! \ingroup qcDensityMixing
//
// A density mixer folds a freshly diagonalised density (rho_out) into the running one (rho_in) and returns
// the convergence gate ‖Δρ‖.  It is one of the four SCF role-seams: the SCFIterator owns the density
// LIFECYCLE (SetWorkingCD / lineage / GetTotalEnergy) and the mixer owns the POLICY + arithmetic + state.
// This module is the whole CLIENT SURFACE -- the abstract face and the factories.  The concrete mixers live
// in their own modules under Internal/ (linear D-mixing; Kerker and Pulay on the G-space field; the polarized
// channel composition) and nothing outside this library names them: a client asks a factory for a mixer and
// talks to it through tDensityMixer alone.
export module qchem.DensityMixing.DensityMixer;
import std.compat;
export import qchem.HandOff;                       // HandOffRequest (TakeHandOff, R1.3)
export import qchem.ChargeDensity;                 // ρ, tDM_CD<T>, tMixableDensity<T>
import qchem.BasisSet;                             // tBasisSet<T> (the periodic factory's fit-basis source)
import qchem.UnitCell;                             // UnitCell (the periodic factories' cell)
import qchem.Types;                                // dcmplx

namespace qchem::DensityMixing { using namespace qchem::ChargeDensity; }   // the density faces I mix (hub qchem.ChargeDensity)
export namespace qchem::DensityMixing
{

//! Signals available to an adaptive density-mixing policy once the energy + orbital gradient are known.
struct MixSignals { double E=0.0, FD=0.0, FDold=0.0; };

//! The density-face of SCF convergence.  The SCFIterator calls, per fixed-point iteration:
//!   working = fresh diagonalised density (already made the lineage head by the iterator)
//!   dρ = Mix(working, old);            // fold rho_out into the running density
//! and drives the next Fock from FockDensity(working).  A mixer whose step size ADAPTS to the loop's
//! signals additionally implements tAdaptiveMixer (below) -- a capability face, reached by cross-cast, so a
//! fixed-step mixer carries nothing for it.
template <class T> class tDensityMixer
{
public:
    //! THE SUBJECT OF MIXING: a density that can be mixed in place -- NOT the whole tDM_CD contract (ISP;
    //! see tMixableDensity).  A plain reference, not a shared_ptr: mixing never re-seats the caller's
    //! pointer (it mutates the pointee or keeps its own running ρ̃), and the caller necessarily outlives
    //! the call, so ownership never needed to be shared with the mixer at all.
    typedef tMixableDensity<T> cd_t;
    virtual ~tDensityMixer() {}
    //! Fold the fresh \a working density (this step's D_out) into the running one; returns ‖Δρ‖ (the legacy number).
    //! ★ CONST (2026-11-09): a mixer READS the loop's working density and never writes it.  The loop evaluates the energy, saves
    //! the state and hands out the converged density from it, and all of those need the diagonalisation's idempotent output;
    //! a mixer that wrote its mix there (the D-mixers did, until 2026-11-09) made E first order in the mixing error.  What the
    //! next Fock sees is the mixer's own (\c FockDensity).
    virtual double Mix(const cd_t& working, const cd_t& old) = 0;
    //! The density that drives the NEXT Fock: the mixer's own mixed D_in for a D-mixer (the working density itself until it
    //! has mixed it), the running mixed field for a G-space mixer.  Either way NOT the working density the loop holds, which
    //! stays the idempotent D_out (2026-11-09).
    virtual const ρ* FockDensity(const cd_t& working) const = 0;
    //! \brief The convergence residual's PAIR (D-MINDRHO, 2026-10-22): rho_in and rho_out in ONE representation, asked
    //! BEFORE \c Mix.  EMPTY for a D-mixer: the caller compares \c FockDensity(old) with \a out directly (both density
    //! matrices).  A field mixer presents BOTH of its fields the same way (rho-tilde + raw raster shadow, NO N4 correction)
    //! -- comparing its Fock presentation with the raw rho[D] measured the G-ball truncation (2 % of the electrons on Si),
    //! not the distance to the fixed point.
    struct ResidualPair { std::shared_ptr<const ρ> in, out; };
    virtual ResidualPair ResidualDensities(const cd_t& /*out*/) const {return {};}
    //! \brief THE DENSITY MOVED UNDER THE MIXER: make \a current the running density and forget the history.  Client: the
    //! direct-min loop's MIXED FALLBACK step (\c tSCFIterator::DirectMinStep) -- GDM moves D through geodesic steps that never
    //! pass through \c Mix, so a field mixer's running field is still the density of its LAST mix (at a restart: the restored
    //! state), and a Fock driven from it jumps back there (+2.6 mHa on NaF, OpenWork §3, 2026-10-27).  A no-op for a D-mixer:
    //! its \c FockDensity IS the working D.  Returns true when something was re-seated (the caller says so on the console).
    virtual bool Reseat(const cd_t& /*current*/) {return false;}
    //! R1.3 (doc/SCFRobustnessPlan.md): a regime change INSIDE this mixer since the last call (Pulay's priming steps giving way
    //! to its history), handed to the owner (the iterator), which prints it in the one hand-off format.  Taking it clears it.
    virtual std::optional<HandOffRequest> TakeHandOff() {return std::nullopt;}
    // (No SetDMSource here -- V1.18: which D a mixed field was built from is PROVENANCE the loop driver seats
    //  on the Fock density itself, through tDM_SourceSink.  A mixer neither stashes nor replays it.)
    //! The current step size α (for the SCF trace only).
    //! (No "effective α" beside it any more -- user ruling 2026-09-13: the fraction of a step that survived a
    //! preconditioner is not physics, nothing consumes it, and printing it implied something did.)
    virtual double GetRelax() const = 0;
    //! A short self-identifier for the per-iteration ρ_mix column (doc/GPWPlan1.md item 2): "Lin", "Ker", "Pul" -- and
    //! "Pul+K" for a Kerker-preconditioned history, so the column says what the banner says (2026-10-24: a reader checking
    //! pin 28 pairs the XC ρ column's "cusp" with a Kerker filter here; "cusp" beside a bare "Pul" cannot happen -- it is "cusp*").
    virtual const char* Tag() const = 0;
    //! Does my step apply a G-DEPENDENT filter (a Kerker G0 > 0)?  Client: the SCF trace's pin-28 audit -- the N4 cusp
    //! deficit is pin 28's EXCUSED form only when such a filter forces the step into the fit's {G}; without one the
    //! history could live on D (doc/Pins.md pin 28), so the trace marks that cusp route distinctly.
    virtual bool HasGFilter() const = 0;
    //! Will the NEXT \c Mix hand the working density straight back, so \c FockDensity(working) IS this step's D_out?  Client: the
    //! SCF's energy pass (tSCFIterator::TaylorEnergy, 2026-11-09) -- when it is, E_KS[D_out] costs nothing (it is the next Fock's
    //! refresh), so the first-order E_T is not formed.  Asked BEFORE Mix; a later re-mix (an adaptive retraction) only costs a
    //! refresh, never accuracy.  Default false: every field mixer, and a D-mixer with a step, presents a density of its own.
    virtual bool PassesOutputThrough() const {return false;}
};

//! \brief Capability face: a mixer whose STEP SIZE adapts to the loop's signals.  Only the linear D-mixer has
//! it (its [F,D]-keyed α), so it lives here and not on tDensityMixer -- the iterator cross-casts ONCE when
//! it builds the mixer, and a fixed-step mixer implements nothing.
//!
//! This replaced three defaulted hooks (WantsReDamp / ReDampMix / UpdateRelax, V1.18) whose choreography
//! had the ITERATOR rebuilding ρ_out from the wave function so the mixer could re-mix it -- unnecessary:
//! the mixer keeps the step's D_in and is handed its D_out (see LinearMixer::Adapt).  Since 2026-11-09 a
//! re-damp changes only the mixer's own D_in, never the loop's working D_out, so no energy is recomputed.
template <class T> class tAdaptiveMixer
{
public:
    typedef tMixableDensity<T> cd_t;
    virtual ~tAdaptiveMixer() {}
    //! POST-ENERGY hook, once this step's E and [F,D] are known.  May RE-MIX the next Fock's D_in with a smaller step from this
    //! step's \a out (the loop's working D_out, which it leaves alone); returns true when it did.  Either way, sets the step for
    //! the NEXT iteration.  The energy is unaffected: it is E[D_out] (2026-11-09).
    virtual bool Adapt(const MixSignals&, const cd_t& out) = 0;
    //! The Fock accelerator EXTRAPOLATED this step (DIIS diagonalised its extrapolated F): mix at the CURRENT step with no downward move
    //! -- no late cap here, and the following \c Adapt only GROWS the step toward the stated ceiling (no retraction, no shrink).
    //! Returns the relative change from the D_in that drove this Fock, as \c Mix does.
    //! WHY (lane A, 2026-11-11; user ruling "I think we have previously encountered problematic interactions between mixers and DIIS"):
    //! DIIS assumes D_next = diag(F_extrapolated).  The mixer's DOWNWARD moves -- the late cap to 0.5 once ‖ΔD‖/N < 1e-5, and the
    //! quarter-step retraction with a 0.8 shrink whenever [F,D] rises (and DIIS's [F,D] is not monotone) -- made the two fight:
    //! [F,D] wandered 3e-8..2e-6 and never met a 1e-9 gate (HF/DZVP H2O2).  Without them the same point converges in 21 iterations
    //! instead of 48 (a relaxation: 483 -> 181; H2O 353 -> 141).  doc/Records/SCFStrategyPlan.md §3 had claimed linear damping
    //! composes with F-DIIS; it does not once the damping can move down.
    //! WHY NOT "relax 1.0 under DIIS" (the first cut): (1) a restart caps the linear start AND ceiling at 0.3 because DIIS at relax 1.0
    //! diverged one (Si Γ 2026-09-29; doc/Records/LinearResponsePlan.md finding 5, SCFRobustnessPlan D4); (2) atoms that state a damped
    //! START (0.1-0.5) diverged when DIIS engaged at [F,D] ~1 and the step jumped to 1.0 (O, Ne, Xe, O_PP_U; 2026-11-11).  Growth from the
    //! current step keeps both: a 0.3 ceiling stays 0.3, a 0.1 start ramps as it always did.
    //! THE BASE OF A DAMPED STEP (lane A, 2026-11-11, lane G's GUI case: water LDA dzvp at a stated start 0.2 and ceiling 0.3 hit the
    //! 100-iteration cap, [F,D] spiking to ~1 every few steps).  F is affine in D, so the extrapolated Fock is \f$F(\bar D)\f$ with
    //! \f$\bar D=\sum_k c_kD_{in,k}\f$ (the accelerator's weights over the inputs of the Focks it holds), this step's D_out is ITS
    //! diagonalisation, and the damped step is \f$(1-\alpha)\bar D+\alpha D_{out}\f$.  Damping from this step's own D_in instead mixed
    //! the output of \f$\bar D\f$ with the input of another point (the cap).  The CALLER forms \a base = \f$\bar D\f$: only it sees
    //! every Fock the accelerator was fed (the seed's included, before any mixer exists).  Null \a base: \f$\bar D\f$ could not be
    //! formed, and the step damps from this step's D_in (the caller reports why).  At \f$\alpha=1\f$ the base drops out: the default
    //! passthrough is unchanged.
    virtual double ExtrapolatedStep(const cd_t& working, const cd_t& old, const cd_t* base) = 0;
};

//=========================================================================================================
//  FACTORIES.  The implementations (all in Internal/, none of them a client concern):
//    * LinearMixer<T>          -- ρ_next = (1−α)ρ_in + α ρ_out on the density MATRIX (IrrepCD::MixIn), plus the
//                                 [F,D]-keyed adaptive α.  α=1 is passthrough, so there is NO NullMixer: "no
//                                 mixing" == the molecular default (StartingRelaxRo defaults to 1.0).
//    * GSpaceMixer             -- ρ̃(G) mixing on the G-space field (periodic / dcmplx): one Kerker-filtered channel, or two
//                                 ((ρ↑,ρ↓) or (ρ,m)), and ONE extrapolator over all of them -- none (Kerker) or a Pulay
//                                 history (OOD D9: residual -> per-channel filter -> one joint extrapolation).
//=========================================================================================================

//! Linear D-mixing: any run, any scalar -- it asks nothing of the geometry.  \a relax0 = α (StartingRelaxRo;
//! α=1, the molecular default, is passthrough); \a relaxMax / \a relaxMin = the adaptive step's ceiling / floor (Max/MinRelaxRo).
template <class T> std::unique_ptr<tDensityMixer<T>> LinearMixerFactory(double relax0, double relaxMax=1.0, double relaxMin=0.0);
//! \brief Pulay on the density MATRIX (no G filter, no fit): any run, any scalar.  The factory's answer to \c Mixing::Pulay
//! at \c KerkerG0 = 0 -- "Pulay without Kerker" mixes D, never a fitted ρ̃ (pin 28).  \a relax = α, \a depth = history,
//! \a start = plain linear steps before the history engages.
template <class T> std::unique_ptr<tDensityMixer<T>> PulayDMixerFactory(double relax, int depth, int start);

//! The recipe of a Kerker-preconditioned ρ̃ mixer.
struct KerkerParams
{
    double relax       = 0.25;    //!< α, the step
    double G0          = 1.0;     //!< Kerker's \f$G_0\f$ in \f$G^2/(G^2+G_0^2)\f$; 0 makes the filter identically 1 (plain linear G-space mixing)
    bool   cuspDeficit = false;   //!< N4: ALSO form + deposit the cusp-deficit correction for \f$V_{xc}\f$ (Kerker and Pulay; pin 28)
    //! TEST ONLY -- the negative control: take the SINGLE-MAP (spin-blind) path on a polarized density, which hands the
    //! Fock a total with no channels and collapses v_xc to the zeta=0 branch (the MnO AFM-II collapse, 2026-08-07).
    //! Was the env valve QCHEM_SPINBLIND_KERKER; a constructor argument now (D-ENV), so it cannot leak in from a shell.
    bool   spinBlind   = false;
    //! The CHANNEL BASIS of a polarized mix: (ρ,m) -- Kerker on ρ, plain linear on m -- or (ρ↑,ρ↓), which reproduces CP2K's Kerker.
    //! A declared CP2K deviation (policy.mixRhoM, D-MUTABLE-STATICS-RUNPOLICY group C: was a \c theRunPolicy() read in the factory); the
    //! solid iterator fills it from its setup's policy.  Default = the qchem default (ρ,m).
    bool   mixRhoM     = true;
};
//! ...plus the density HISTORY a Pulay (density-DIIS) extrapolation keeps in front of that filter.
struct PulayParams : KerkerParams
{
    //! No recipe here (OOD-SOLID-Cleanup G4 item 3, 2026-12-03): the caller states both (the iterator from its resolved \c SCFParams,
    //! whose recipe is the facade's policy); \c PulayMixerFactory refuses a depth below 1.  The old 8 / 3 defaults were never read.
    int depth = 0;    //!< history length (residual pairs kept); must be stated, >= 1
    int start = 0;    //!< prime with plain Kerker for this many steps before extrapolating
};

//! \brief The two PERIODIC G-space mixers.  \a basis and \a cell supply the fit basis the running ρ̃ lives on
//! and the reciprocal lattice; \a seed is ANY density -- a G-space mixer reads its starting ρ̃ off the seed's
//! Fourier face and THROWS if it has none (a solid run has the periodic pieces by construction, so they are
//! preconditions, not things to probe for: doc/CleanupCandidates.md V1.10b).  A POLARIZED seed gets the
//! polarized composition -- one leaf per channel, one joint history -- detected from the seed, not a second
//! overload; a spin-resolved seed that cannot hand out mutable channels degrades to linear D-mixing with a
//! warning (a real configuration, not a broken precondition).
//! \note The caller picks the RECIPE.  There is no "Pulay if depth>0 else Kerker" switch here any more: a
//! caller that wants Kerker calls the Kerker factory and supplies Kerker's knobs, nothing else.
//! Can a G-space mixer be built for this run?  The factories' precondition beyond the cell they demand (a basis, a seed with a
//! Fourier face).  Asked by \c SCFParams::Mixing::Auto, which must pick a mixer that EXISTS for the run; an explicit
//! Kerker/Pulay throws.
bool CanMixInGSpace(const BasisSet::tBasisSet<dcmplx>* basis, const ρ* seed);
std::unique_ptr<tDensityMixer<dcmplx>> KerkerMixerFactory(const KerkerParams&, const BasisSet::tBasisSet<dcmplx>* basis,
                                                          const UnitCell& cell, const ρ* seed);
std::unique_ptr<tDensityMixer<dcmplx>> PulayMixerFactory (const PulayParams&,  const BasisSet::tBasisSet<dcmplx>* basis,
                                                          const UnitCell& cell, const ρ* seed);

} //namespace
