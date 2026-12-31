// File: SCFAcceleratorLadder.C  Chain of SCF accelerators (e.g. DIIS -> GDM).
//! \file SCFAccelerator/Internal/SCFAcceleratorLadder.C
//! \brief Chain of SCF accelerators (e.g.
//! \ingroup qcSCFAccelerator
//
// A composite accelerator: it IS-A SCFAccelerator, so the WaveFunction/SCFIterator see one
// accelerator and never know there is a queue behind it.  It runs the active rung until that
// rung hands off, then advances to the next rung -- which re-seeds itself (e.g. GDM
// diagonalizes on its first step).  Hand-off is hot because the NextOrbitals() interface
// makes every rung an interchangeable orbital producer.
//
// The MANAGER is non-template (scalar-agnostic, doc/RealComplexPlan.md §6); only the per-irrep
// ladder carries the block type T.  The solid path chains DIIS -> GDM for a plane-wave / GPW SCF
// (DIIS heavy-lifts, GDM polishes the tail once DIIS limit-cycles).
//
//==========================================================================================
// WHEN TO HAND OFF -- design notes (atoms; revisit for molecules/solids/post-HF)
//==========================================================================================
// Deciding *when* a rung is "out of steam" turned out to be the whole problem.  What we
// learned tuning DIIS->GDM on hard cases (heavy DHF atoms, lanthanide BSpline-High HF):
//
//  1. "[F,D] stopped dropping fast" is NOT a usable hand-off signal.  Near convergence DIIS
//     prunes its subspace (singular B, "B.rows()<=2") and [F,D] plateaus at a noise floor
//     while *still converged* -- e.g. Xe DHF bottoms at [F,D]~1e-6, a lanthanide HF stalls
//     ~1e-5.  Reading that plateau as a stall and switching to GDM wrecked the converged Xe
//     result.  An ABSOLUTE [F,D] floor can't separate the two regimes: they are an order of
//     magnitude apart and both oscillate.
//
//  2. The robust signal is the ENERGY, not [F,D].  At every one of those plateaus the energy
//     was already settled (dE/E ~ 1e-13) -- chasing [F,D] further is chasing numerical dust,
//     so GDM there is marginal value and real risk.  GDM's genuine payoff is when DIIS is
//     stuck *and the energy is still moving* (genuine non-convergence: bad guess, near
//     degeneracy, open shell).  So we gate the hand-off on |dE/E| > EThresh AND the rung's
//     error not improving for `stall` steps.  (It also required the rung to be Exhausted() until
//     2026-11-10: a DIIS LIMIT CYCLE is never Exhausted, so the stall never fired on one -- see Imp.)
//
//  3. GDM only pays off when it OWNS the loop.  Running GDM as a per-macro-iteration orbital
//     producer inside the SCF density-mixing loop caps it: the outer relax/MixIn damping
//     fights its direct orbital step and it oscillates in the tail.  The fix (now in place):
//     when the active rung WantsLineSearch(), the SCFIterator switches to its direct-min loop
//     -- a geodesic line search, NO density mixing.  Combined with a TAIL hand-off (switchat:
//     once DIIS drives [F,D] below a small threshold, near convergence, hand to the GDM
//     polisher) this is the production recipe.  Measured on Nd (Z=60) BSpline-High HF to
//     [F,D]<1e-8: DIIS-alone takes 57 iters with an oscillating tail (bounces 1e-8<->4e-8);
//     DIIS->direct-min (switchat=1e-4) reaches the SAME energy in 27 iters with a smooth,
//     strictly monotone tail.  (GDM far from convergence is still useless -- direct-min from
//     a cold start on an open shell crawls and stalls -- which is exactly why it is wired as
//     the near-convergence polisher, not a from-scratch solver.)
//
// For molecules/solids/post-HF the *signals* (energy stability + a genuine stall) should
// carry over, but the thresholds (EThresh, stall) will likely need to be revisited per
// problem class, which is why they are run-time params (factory JSON), not constants.
//==========================================================================================
module;
#include <cassert>
export module qchem.SCFAccelerator.Internal.SCFAcceleratorLadder;
import std.compat;
export import qchem.SCFAccelerator;

export namespace qchem::SCFAccelerators
{

// Per-irrep: one rung accelerator per ladder rung; delegates to the active one.
template <class T> class tSCFIrrepAcceleratorLadder : public virtual tSCFIrrepAccelerator<T>
{
public:
    tSCFIrrepAcceleratorLadder(std::vector<std::unique_ptr<tSCFIrrepAccelerator<T>>> rungs, const size_t* active)
        : itsRungs(std::move(rungs)), itsActiveIdx(active) {}
    virtual void UseFD(const hmat_t<T>& F, const hmat_t<T>& DPrime);
    virtual typename LASolver<T>::UUd_t NextOrbitals();
    // Delegate the direct-min line-search hooks to the active rung (so a GDM rung's geodesic
    // step is reachable once the ladder hands off to it).
    virtual bool ComputeStep() { return Active()->ComputeStep(); }
    virtual typename LASolver<T>::UUd_t OrbitalsAt(double t, bool commit) { return Active()->OrbitalsAt(t,commit); }
    virtual bool RejectStep() { return Active()->RejectStep(); }   // bail-out: the ACTIVE rung owns the step
    // The blocked step (stage c2): the ACTIVE rung's, as NextOrbitals is (a hand-off happens between steps, never inside one).
    virtual std::optional<hmat_t<T>> DiagonalisingFock() { return Active()->DiagonalisingFock(); }
    virtual void AdoptDiagonalised(const typename LASolver<T>::UUd_t& t) { Active()->AdoptDiagonalised(t); }
    virtual typename LASolver<T>::UUd_t SelfStep() { return Active()->SelfStep(); }
private:
    // itsActiveIdx is a non-owning pointer to the top-level ladder's index member, so every
    // per-irrep ladder follows the parent's hand-offs without its own copy.  Active() reads
    // that shared index and returns the live rung, bounds-checked.
    tSCFIrrepAccelerator<T>* Active() const
        { assert(itsActiveIdx && *itsActiveIdx<itsRungs.size()); return itsRungs[*itsActiveIdx].get(); }

    std::vector<std::unique_ptr<tSCFIrrepAccelerator<T>>> itsRungs;
    const size_t*                                         itsActiveIdx; //shared with the top-level ladder
};

// (ScheduleSignal moved to the public qchem.SCFAccelerator 2026-08-09 -- documented there.)

// Top-level: chain {DIIS, GDM, ...}.  Switch when the active rung has stalled, or reached the tail.
// NON-template (doc/RealComplexPlan.md §6): the rungs are themselves scalar-agnostic managers, and the
// ladder's own state is scheduling scalars, so one ladder serves real and complex blocks alike.
class SCFAcceleratorLadder : public virtual SCFAccelerator
{
public:
    // Two distinct hand-off triggers (see the design notes above):
    //   STALL  -- the active rung's error has not improved for `stall` steps (a limit cycle, or a
    //             rung out of steam) AND the energy is still moving (|dE/E| > ethresh): a genuine
    //             non-convergence the next rung should rescue.  `floor` is a low backstop.
    //   TAIL   -- the active rung has driven the SCHEDULE SIGNAL below `switchat` (i.e. we are near
    //             convergence): hand off to the next rung to POLISH the tail.  This is the
    //             slot for a direct minimizer (GDM owns the loop), which is fast and robust
    //             near the minimum but useless far from it.  switchat<=0 disables this.  `signal`
    //             selects [F,D] (Error, molecular default) vs |ΔE/E| (EnergyChange, solids).
    //   start   : the rung the run STARTS on (default 0).  A restart from a converged or near-converged
    //             state starts on the last (direct-min) rung: the first rung's mixing would step the density
    //             away from the answer before the first energy is read (NaF, 2026-10-02).  If that rung
    //             cannot engage (smeared occupations), the RETREAT rule below drops back a rung, loudly.
    SCFAcceleratorLadder(std::vector<std::unique_ptr<SCFAccelerator>> rungs,
                         double ethresh=1e-8, int stall=5, double floor=1e-8, double switchat=0.0,
                         ScheduleSignal signal=ScheduleSignal::Error, size_t start=0);   // files its knobs (Imp)
    virtual tSCFIrrepAccelerator<double>* Create(const LASolver<double>*,const Irrep&, int occ);
    virtual tSCFIrrepAccelerator<dcmplx>* Create(const LASolver<dcmplx>*,const Irrep&, int occ);
    virtual bool   CalculateProjections();
    virtual void   SeedRow() {itsSeedRow=true; Active()->SeedRow();}   // the ACTIVE rung reads the next row (forwarding to idle rungs would leak)
    virtual void   ShowLabels     (std::ostream&) const;
    virtual void   ShowConvergence(std::ostream&) const;
    virtual double GetError() const;
    virtual OccupiedNorm GetOccupiedNorm() const;
    virtual const char* Tag  () const;
    virtual int         Count() const;
    virtual bool        Extrapolated() const;
    virtual std::vector<std::pair<size_t,double>> ExtrapolationWeights() const;   // the live rung's
    virtual std::optional<double> MinSV() const;
    virtual void   SetEnergy(double E);
    virtual bool   WantsLineSearch() const; //true once the active rung is a direct minimizer
    virtual bool   MayLineSearch() const //ANY rung: a ladder started on DIIS may hand off to GDM
    { for (const auto& r : itsRungs) if (r->MayLineSearch()) return true; return false; }
    virtual bool   ExtrapolatesFock() const //ANY rung: a ladder started on GDM can still retreat to DIIS
    { for (const auto& r : itsRungs) if (r->ExtrapolatesFock()) return true; return false; }
    //! The ladder's history is its rungs': the first rung that has one answers (only a GDM rung keeps one).
    virtual std::optional<GDMHistory> MakeGDMHistory() const
    { for (const auto& r : itsRungs) if (auto h=r->MakeGDMHistory()) return h; return std::nullopt; }
    //! Handed to every rung; TRUE when one took it (the GDM rung, whenever it engages).
    virtual bool AdoptGDMHistory(const GDMHistory& h)
    { bool took=false; for (auto& r : itsRungs) took = r->AdoptGDMHistory(h) || took; return took; }
    virtual bool   CanLineSearch() const;   //delegates to the active rung's readiness
    virtual bool   RetreatedOffDirectMin() const {return itsRetreatedOffDirectMin;}
    virtual double DirectMinEngageGate() const {return Active()->DirectMinEngageGate();}   //the live rung's gate
    virtual void   ComputeDirection();      //the direction phase belongs to the active rung
    virtual std::optional<double> LinearΔE(double t) const {return Active()->LinearΔE(t);}   //the active rung's prediction
    //! Bail-out: the ACTIVE rung proposed the step, so it is the one that must degrade or declare itself
    //! exhausted.  A rung that cannot retry leaves ITSELF forced-to-diagonalize; the ladder does not hand
    //! off on a rejected step (a hand-off is an ENERGY-progress decision, made in SetEnergy, not a
    //! step-acceptance one) -- so a rung is never advanced past just for having a bad direction.
    virtual bool   RejectStep();
    //! LADDER EXHAUSTION (doc/SCFStrategyPlan.md "Ladder exhaustion bail-out", user 2026-08-13, run 49's
    //! wasted tail): true when the hand-off trigger has FIRED but the next rung is NOT ENGAGEABLE (the
    //! veto) -- the active rung's own out-of-steam signal with nothing left to advance onto, so every
    //! further iteration on it is the measured 30-iteration DIIS grind to nowhere.  Sticky while the veto
    //! stands; reset by any rung change (advance or retreat).  POLICY lives with the caller: the SCF loop
    //! ends the stage on this only when SCFParams::StopOnAccelExhausted says so (annealed non-final
    //! stages), never unconditionally -- run 38's post-veto tail grind DID eventually converge.
    virtual bool   Exhausted() const {return itsVetoAnnounced;}
    //! R1.3: the rung advance / retreat CalculateProjections decided, for the owner's HandOff.
    virtual std::optional<HandOffRequest> TakeHandOff() {auto h=std::move(itsHandOff); itsHandOff.reset(); return h;}
private:
    template <class T> tSCFIrrepAccelerator<T>* CreateT(const LASolver<T>*,const Irrep&, int occ);
    SCFAccelerator* Active() const //the live rung, bounds-checked
        { assert(itsActive<itsRungs.size()); return itsRungs[itsActive].get(); }

    std::vector<std::unique_ptr<SCFAccelerator>> itsRungs;
    double                       itsEThresh; //hand off only while |dE/E| exceeds this
    int                          itsStall;
    double                       itsFloor;
    double                       itsSwitchAt; //tail hand-off: switch once the schedule signal < this
    ScheduleSignal               itsSignal;   //which signal the tail hand-off gates on ([F,D] vs |ΔE/E|)
    size_t                       itsActive=0;
    double                       itsBestErr=1e300; //best (smallest) error since this rung started
    int                          itsNoImprove=0;   //consecutive steps without beating itsBestErr
    bool                         itsSeedRow=false; //!< the next CalculateProjections reads roundoff: no best, no hand-off (SeedRow)
    bool                         itsVetoAnnounced=false; //hand-off veto printed once (reset on any rung change)
    bool                         itsRetreatedOffDirectMin=false; //!< a RETREAT left a direct-min rung that could not engage; latched
    std::optional<HandOffRequest> itsHandOff;            //a rung change not yet taken by the owner (R1.3)
    double                       itsLastE=0.0, itsPrevE=0.0; //last two reported total energies
};

using SCFIrrepAcceleratorLadder  = tSCFIrrepAcceleratorLadder<double>;  using cSCFIrrepAcceleratorLadder = tSCFIrrepAcceleratorLadder<dcmplx>;

} //namespace
