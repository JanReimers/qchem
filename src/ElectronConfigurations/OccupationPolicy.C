// File: ElectronConfigurations/OccupationPolicy.C  The occupation seam -- WHO decides how orbitals fill,
//! \file ElectronConfigurations/OccupationPolicy.C
//! \brief The occupation seam -- WHO decides how orbitals fill, and WHERE the decision's memory lives.
//! \ingroup qcElConfig
// and WHERE the decision's memory lives.
//
// V1.11 increment 3 (design: doc/SCFStrategyPlan.md §5b, user rulings 2026-08-17) moved the occupation
// state and configuration OFF the wave function: the WF face used to carry SetMOM / SetSmearing /
// AdoptMOMReference / ReleaseMOMReference / GetEntropyTerm as post-ctor setters and side-channels, with the
// MOM reference matrices living inside every tIrrepWF.  Now the SCFIterator owns the seam (its occupation
// SLOT, built like the density mixer from SCFParams) and passes it to every fill; the WF carries no
// occupation state at all.  This also makes the seed fill's occupation EXPLICIT: Init receives the
// iterator's policy in its DEFAULT state (prescribed integer fill, kT=0, no MOM) -- which is what a seed
// fill SHOULD do, and what the old two-phase configuration did implicitly while losing charge on metals
// when anyone assumed otherwise (the D11 lesson, see tBlocked_WF::FillOrbitals).
//
// R2.21 (2026-08-17) SPLIT THE SEAM IN TWO, which is what this file now holds:
//
//   OccupationState   -- the run's persistent MEMORY: per-block MOM references + fill counts, the
//                        cross-irrep arming, the −TS aggregate.  NOT templated, and that is the point:
//                        it survives reconfiguration (grid continuation adopts references before Iterate;
//                        an annealed run calls Iterate per stage with different kT), and it is SHARED by
//                        every policy acting on the run -- including a <double> policy over a real TRIM
//                        block inside a <dcmplx> run, which is what makes MOM work on a mixed mesh.
//   OccupationPolicy  -- the per-fill DECISION, and nothing else.  Templated on the block's scalar,
//                        because a decision reads that block's orbitals.
//
// WHY THE REFERENCES ARE TYPED PER BLOCK, not per run (the defect this split repairs).  A MOM reference is
// a matrix of the BLOCK's scalar (mat_t<double> for a real TRIM block, mat_t<dcmplx> for a general-k one),
// so a run-typed home cannot store one for a block of the other scalar.  Before this split a real block in
// a complex run had nowhere to put its reference and its capture THREW ("run with forceComplex") -- turning
// "the user switched MOM on" into a mid-run failure after the basis, the seed and the first Fock were
// already paid for.  The state keys each block's reference by the BLOCK's own scalar, so both live in one
// ledger and neither is a special case.
//
// HOME: qcElectronConfiguration (user ruling D6) -- beside ElectronConfiguration, whose reservoir
// PARTITION this policy's fill rules act over.  qcOrbitals sits ABOVE this library in the DAG, so the
// reference capture and overlap scores read orbitals through the OrbitalView DIP face (user ruling:
// invert, never re-point the DAG) -- TOrbitals implements it from above.
//
// THE POLICY IS A TWO-AXIS ASSEMBLY (R2.21 shape half, 2026-08-17).  It used to be ONE concrete class
// whose Configure(useMOM, momStartIter, kT, momPenalty) flags selected among four behaviours, re-branched
// on every fill.  Now the behaviour is COMPOSED, once, at assembly:
//
//     occupancy {Integer, Fermi(kT)}   x   ranking {Bare, MOM(startIter, Λ)}
//
// The occupancy axis says HOW the budget is distributed (a count-down, or a Fermi solve at this block's own
// μ); the ranking axis says in WHAT ORDER -- the null object Bare (stored/energy order = plain aufbau) or
// MOM (overlap onto the reference occupied subspace).  The axes are genuinely independent, which is the
// point: `kT>0` is answered ONCE by which occupancy object exists, never re-asked per fill, and adding a
// third occupancy or a third ranking is a new class rather than a fifth flag combination.
//
// CONFIGURATION IS A VALUE (OccupationConfig), not a set of setters.  Two things need it: the Factory that
// assembles the concretes at the top of each Iterate, and the mixed-mesh cross arm, which rebuilds the SAME
// policy at ANOTHER SCALAR over the SAME state (a real TRIM block inside a complex run -- see the state
// note above).  Both are one call, and neither can drift from the other.
//
// (The Factory takes an OccupationConfig rather than SCFParams as the item sketched: SCFParams lives in
// qcSCFIterator, which is ABOVE this library in the link DAG.  The iterator converts -- the same direction
// as every other DIP face here.)
export module qchem.ElectronConfiguration.OccupationPolicy;
import std.compat;
export import qchem.ElectronConfiguration.OrbitalView;  // the DIP view of an orbital block (see its header)
export import qchem.Symmetry.Irrep;  // Irrep (the per-block key)
import qchem.Types;              // mat_t<T>, rvec_t

export namespace qchem {

//! \brief The occupation seam's PERSISTENT state: what the run remembers between fills, between
//! reconfigurations, and across the whole SCF.  Owned by the SCFIterator beside its policy slot.
//!
//! Deliberately NOT templated.  Two independent reasons, both load-bearing:
//!   * it must survive RECONFIGURATION (a staged/annealed run re-assembles its policy per Iterate against
//!     the SAME memory -- the constraint that originally forced the policy's Configure flags), and
//!   * one run's blocks may carry DIFFERENT scalars (a real TRIM block beside complex general-k ones),
//!     and they share one entropy ledger, one fill clock and one arming flag while each keeping a
//!     reference of its OWN scalar.
class OccupationState
{
public:
    //! Does \a q hold a usable MOM reference (present AND non-empty)?  Scalar-agnostic: the caller asking
    //! "is there a reference" does not need to know the block's type.
    bool HasReference(const Irrep& q) const;
    //! \a q's MOM reference as the BLOCK's scalar -- null when none is held.  THROWS when a reference is
    //! held under the other scalar: a block does not change type mid-run, so that is a defect, not a miss.
    template <class T> const mat_t<T>* Reference(const Irrep& q) const;
    //! Score each of \a orbs' orbitals by the norm of its projection onto \a q's reference occupied
    //! subspace (coefficients are orthonormal-basis, metric = I); empty when no reference is held.
    template <class T> rvec_t Scores(const Irrep& q, const OrbitalView<T>& orbs) const;
    //! Adopt \a from's MAJORITY-filled orbitals as \a q's fixed reference -- grid continuation
    //! (a CONVERGED foreign WF's block) or the delayed-IMOM self-capture.  Stored as \a from's scalar.
    template <class T> void AdoptReference(const Irrep& q, const OrbitalView<T>& from);
    //! The 0h MOM-guard actuator: drop EVERY reference and restart the fill counts, so the next fills run
    //! plain aufbau for the settling window and a fresh reference is captured from the recovered state.
    void ReleaseReferences();

    // ---- the fill clock (the delayed-IMOM capture delay) ----
    void CountFill(const Irrep& q);   //!< one per block fill
    int  FillCount(const Irrep& q) const;

    // ---- cross-irrep (molecular, parked) MOM arming -- ex tBlocked_WF::itsMOMActive ----
    bool CrossIrrepMOMArmed() const;
    void ArmCrossIrrepMOM();

    // ---- per-fill aggregation ----
    void   BeginFill();                        //!< composite fill entry: reset the aggregate
    void   AccumulateEntropy(double wMinusTS); //!< one block's BZ-weighted −TS
    //! The run's Mermin \f$-TS=\sum_k w_k(-TS_k)\le0\f$ from the most recent fill; 0 unless smearing is on.
    //! The SCFIterator stamps it into EnergyBreakdown::MinusTS (and gates direct-min on A=E−TS with it).
    double EntropyTerm() const;

private:
    //! One block's memory.  The reference is keyed by the BLOCK's scalar (see the file header): monostate
    //! = none yet.  A run with a real TRIM block and complex general-k blocks stores both alternatives in
    //! one map, which is exactly the mixed-mesh case R2.21 exists to serve.
    struct BlockState
    {
        std::variant<std::monostate, mat_t<double>, mat_t<dcmplx>> ref;
        int fillCount=0;   //!< # fills of this block (≈ SCF iteration) -- the IMOM capture delay
    };
    std::map<Irrep,BlockState> itsBlocks;
    bool   itsCrossIrrepArmed=false;  //!< the parked molecular cross-irrep MOM, armed after the 1st ranked fill
    double itsMinusTS=0.0;
};

//! \brief The occupation seam's CONFIGURATION, as a value.  What the run asked for -- never how it is
//! implemented.  The Factory turns it into objects; the mixed-mesh cross arm re-runs the Factory at another
//! scalar with the SAME value, which is why this is a struct and not a set of setters (R2.21).
struct OccupationConfig
{
    bool   useMOM       = false;  //!< rank fills by overlap onto a captured reference
    int    momStartIter = 10;     //!< the delayed-IMOM settling window, in fills of the block
    Smearing smearing;            //!< the occupation smearing (flavour, width in Hartree); width 0 = integer fills
    double momPenalty   = 0.0;    //!< Λ: the MOM-masked-Fermi effective-energy shift (smeared runs only)
    //! kT = 0 only: HOW a partly filled DEGENERATE level that nothing stated is filled -- the choice between the two integer
    //! occupancy rules (D-DEGEN-FILL, user 2026-11-08).  The facade chooses it as a policy (reported as a `choose` row).
    enum class DegenerateLevels { OrbitalByOrbital, Shared };
    DegenerateLevels degenerate = DegenerateLevels::OrbitalByOrbital;   //!< IntegerOccupancy | SharedDegenerateOccupancy
    //! The width of one degenerate level for the Shared rule: the run's \c SCFParams::MergeTol, so the level the table shows
    //! merged is the level the fill shares.
    double levelTol     = 1e-4;
};

//! \brief A smearing rule's ZERO-WIDTH ESTIMATE: \f$E(\sigma\to0)\approx A-w\,(-TS)\f$, \f$A=E-TS\f$ the free energy the smeared SCF
//! makes stationary.  The weight \f$w\f$ follows from the SHAPE of the rule's \f$f(\varepsilon)\f$ (its low-width expansion), so the rule
//! states it; \c EnergyBreakdown::GetSigmaToZeroEnergy is the one place it is combined with an energy.  \c formula names it in the report.
struct SigmaToZeroEstimate
{
    double      weight=0.0;
    std::string formula;
};

//! \name The OCCUPANCY axis -- HOW a block's electron budget is distributed.
//! Scalar-FREE: distributing a budget over levels never touches an orbital coefficient.
//!@{
class OccupancyRule
{
public:
    virtual ~OccupancyRule() = default;
    virtual void   Apply(BlockFill&) const = 0;   //!< stamp the rule (and its parameters) onto the spec
    virtual double kT() const;                    //!< the smearing width; 0 for every integer rule
    virtual Smearing SmearingFunction() const;    //!< the smearing; width 0 for every integer rule
    //! \brief THE RESPONSE WEIGHT of a level pair: \f$(f_n-f_m)/(\varepsilon_n-\varepsilon_m)\f$, with its
    //! degenerate limit where the rule has one (doc/LinearResponsePlan.md §3 row E1).
    //!
    //! WHY THE OCCUPANCY RULE ANSWERS IT.  The rule that decided \f$f(\varepsilon)\f$ is the only thing
    //! that knows \f$f'(\varepsilon)\f$.  A linear response built on the same composed rule as the ground
    //! state it linearises can never disagree with it about metal vs insulator -- there is no second
    //! metal-detection path (pin 15, insight 2 of doc/HubbardUPlan.md).  \a fn, \a fm are FRACTIONAL
    //! (occupation / level capacity; in [0,1] except under MP / cold smearing); the caller multiplies by the capacity.
    //! \a mu is the chemical potential the levels were filled at (absent for an integer fill): MP's and cold smearing's degenerate limit
    //! \f$f'(\varepsilon)=-\tilde\delta((\varepsilon-\mu)/\sigma)/\sigma\f$ needs it, since their \f$f\f$ does not determine \f$\varepsilon-\mu\f$.
    virtual double ResponseWeight(double en, double fn, double em, double fm, std::optional<double> mu) const = 0;
    //! \brief Must every coupled pair with \f$f_n\ne f_m\f$ have its energy gap RESOLVED before
    //! \c ResponseWeight is asked?  True for integer occupations, whose weight diverges as the gap closes;
    //! false for a smeared rule, whose weight is bounded (\f$|f'|\le1/4kT\f$).  The client (the response's
    //! reference state) gates on the answer: it measures the response gap and returns an Outcome.
    virtual bool   RequiresResolvedGap() const = 0;
    //! The width of a degenerate level this rule SHARES a partial fill over (\c BlockFill::levelTol); 0 = it shares none.
    //! Asked by a fill that distributes a budget across several blocks itself (the ranked molecular reservoir), so a level the
    //! point group splits over irreps is shared exactly as one block's would be.
    virtual double LevelWidth() const;
    //! The rule's \f$\sigma\to0\f$ estimate (\c SigmaToZeroEstimate); nullopt for an integer rule, whose \f$A\f$ IS \f$E\f$.
    virtual std::optional<SigmaToZeroEstimate> SigmaToZero() const;
};

//! Prescribed integer count-down -- the aufbau/seed occupancy, and \c BlockFill's own default, so this is
//! the axis's null object as well as a member of it.  ORBITAL BY ORBITAL: a partly filled degenerate level goes to whichever
//! of its orbitals come first (the eigensolver's order) -- the occupied subspace inside the level is then an accident of the
//! rotation the eigensolver returned (D-DEGEN-FILL option B, user 2026-11-08).
class IntegerOccupancy : public OccupancyRule
{
public:
    virtual void Apply(BlockFill&) const override;     //!< BlockFill::Rule::Integer, levelTol 0: the defaults
    //! Zero between equally-occupied levels (the same full/empty/partial level, or two of them);
    //! otherwise the plain quotient.  ⛔ THROWS on \f$\varepsilon_n=\varepsilon_m\f$ with \f$f_n\ne f_m\f$:
    //! the caller must have gated on the response gap first (\c RequiresResolvedGap), so reaching it is a
    //! broken invariant, never a value.
    virtual double ResponseWeight(double en, double fn, double em, double fm, std::optional<double> mu) const override;
    virtual bool   RequiresResolvedGap() const override;   //!< true: an integer weight diverges as the gap closes
};

//! \brief Integer count-down that SHARES a partly filled degenerate level (D-DEGEN-FILL option A, user 2026-11-08): orbitals within
//! \a levelTol of a level's lowest energy are one level, whole levels fill in turn, and the one the budget only partly fills gives
//! every member the same share (\c Orbitals::ShareDegenerateLevels) -- the kT -> 0 limit of the Fermi fill, so D does not depend on
//! the eigensolver's rotation inside the level.  Everything else is the integer rule (the response weight too: inside one shared
//! level every f is equal).  A STATED order still wins exactly: a MOM ranking or a held fill shares nothing.
class SharedDegenerateOccupancy final : public IntegerOccupancy
{
public:
    explicit SharedDegenerateOccupancy(double levelTol);
    virtual void   Apply(BlockFill& f) const override;
    virtual double LevelWidth() const override;
private:
    double itsLevelTol;
};

//! SMEARING (doc/GPWPlan1.md 4b; Methfessel-Paxton and cold smearing 2026-12-10): solve μ per block by bisection on Σg_i f_i=ne and
//! fill fractionally with the stated \c Smearing.  It cures the near-gapless occupation FLAPPING (NaF Ecut=160) that MOM (an
//! occupied-subspace pin) cannot -- the frontier there IS near-degenerate, so no integer configuration is stable; the fractional fill
//! is.  Fermi-Dirac is the default flavour; MP / cold smearing are what metals at a modest k mesh ask for (their free energy has no
//! \f$\sigma^2\f$ bias), at the price of occupations outside [0, 1] (MP order >= 1 goes slightly negative, so D is not PSD: doc/Pins.md pin 7;
//! cold smearing overshoots 1 and stays PSD).
class SmearedOccupancy final : public OccupancyRule
{
public:
    explicit SmearedOccupancy(const Smearing& s);   //!< THROWS on width <= 0
    virtual void   Apply(BlockFill& f) const override;
    virtual double kT() const override;              //!< the width \f$\sigma\f$ (kT for Fermi-Dirac)
    virtual Smearing SmearingFunction() const override;
    //! The quotient, and within \f$10^{-6}\sigma\f$ of degeneracy its limit \f$f'(\bar\varepsilon)\f$ at the pair's mean level (the n = m
    //! intraband term of a q = 0 response is this limit exactly).  Fermi-Dirac reads it off \f$f\f$, \f$f'=-\bar f(1-\bar f)/kT\f$ (\a mu
    //! unused: bit for bit the pre-2026-12-10 weight); MP and cold smearing evaluate \f$-\tilde\delta((\bar\varepsilon-\mu)/\sigma)/\sigma\f$
    //! and THROW on a NaN \a mu (a reference built without its chemical potential).  Bounded for every flavour (\f$1/4kT\f$ for Fermi-Dirac).
    virtual double ResponseWeight(double en, double fn, double em, double fm, std::optional<double> mu) const override;
    virtual bool   RequiresResolvedGap() const override;   //!< false: the weight is bounded
    //! \brief The flavour's weight \f$w_0\f$ (\c Smearing::SigmaToZeroWeight, where the derivation lives): \f$\tfrac12\f$ -- the Sommerfeld
    //! \f$(E+A)/2\f$ -- for Fermi-Dirac and Gaussian, 0 (\f$A\f$ itself) for MP order \f$\ge1\f$ and cold smearing.
    //! MEASURED (QE bcc Li PBE, FD kT 0.01 Ha, against \f$E(\sigma\to0,k\to\infty)\f$, `~/Code/qe-runs/Li/RECORD.md`): \f$A\f$ −55.7 / −57.1
    //! meV per atom at k8 / k12, the FD estimate +2.1 / −0.75; mv 0.01 Ha +7.4 / +3.0 (the k error, not a σ bias).
    virtual std::optional<SigmaToZeroEstimate> SigmaToZero() const override;
private:
    Smearing itsSmearing;
};
//!@}

//! \name The RANKING axis -- in WHAT ORDER the occupancy sees the levels.
//! Scalar-TYPED: a ranking reads this block's orbitals.
//!@{
template <class T> class RankingRule
{
public:
    virtual ~RankingRule() = default;
    //! Stamp the effective-energy ranking onto \a f, whose occupancy rule is ALREADY set (the two axes
    //! meet here: \c Integer takes a priority order, \c Fermi an ε-shift -- see MOMRanking).
    virtual void Apply(BlockFill&, const Irrep&, const OrbitalView<T>&, const OccupationState&) const {}
    //! Does this ranking consult captured references?  (The run-config query the reservoir driver asks.)
    virtual bool UsesReferences() const {return false;}
    //! The end-of-fill hook: capture a reference if this ranking wants one and it is due.
    virtual void CaptureIfDue(const Irrep&, const OrbitalView<T>&, OccupationState&) const {}
};

//! The NULL OBJECT of the ranking axis: stored/energy order, i.e. plain aufbau.  Not a "MOM off" flag --
//! a member of the axis, which is what lets the policy hold a ranking unconditionally.
template <class T> class BareRanking final : public RankingRule<T> {};

//! MOM (maximum-overlap method): rank by projection onto the reference occupied subspace.
//!
//! HOW THE TWO PATHS DIFFER, and they are DIFFERENT INSTRUMENTS rather than two strengths of one:
//!  * COLD (integer occupancy): the scores ARE the priority order, so any separation, however small,
//!    decides the fill.
//!  * MASKED FERMI (smeared occupancy, Λ>0): push low-overlap ghosts UP in effective energy
//!    (ε_i + Λ(1−s_i)²) so they stay empty BY CHARACTER, while retained high-overlap physical states smear
//!    by their TRUE energy.  Only differences worth more than Λ in ENERGY decide anything.
//!
//! HOW TO SCALE Λ (measured on MnO 2026-08-08, doc/SymmetryUpgradePlan.md §7 step 7 -- and NOT what the
//! idealised s≈0.9-vs-s≈0.1 picture suggests).  Real scores do NOT split into two clean camps: MnO's first
//! fill runs 0.95 down to 0.69 with a CUT GAP of 0.0147 between the last occupied and the first virtual.
//! So the shift separating them is Λ·[(1−s_lo)²−(1−s_hi)²] ≈ 0.0086·Λ -- 2.6 mHa at Λ=0.3, against a raw-ε
//! spread of 0.2-1 Ha.  **Λ scaled to the TIE does nothing at all** (Λ=0.3 measured indistinguishable from
//! MOM off).  What a working Λ buys is the shift on genuinely FOREIGN states (s≈0.5 ⇒ Λ(0.51)² ≈ 0.39 Ha at
//! Λ=1.5), which is what keeps a diving foreign state out.  So: scale Λ to the PHYSICAL-vs-FOREIGN score
//! gap, not to the frontier tie.  QCHEM_MOM_SCORES prints the distribution to calibrate against.
//!
//! IMOM (Initial MOM): the reference is captured ONCE, after a settling delay, from the (now physical)
//! occupied subspace, then held FIXED.  Capturing too early (the raw seed, mid-transient) locks onto
//! garbage (measured: +5 Ha states occupied, −112 Ha empty); re-capturing every iteration DRIFTS and a
//! spike corrupts the reference.
template <class T> class MOMRanking final : public RankingRule<T>
{
public:
    MOMRanking(int startIter, double penalty) : itsStartIter(startIter), itsPenalty(penalty) {}
    virtual void Apply(BlockFill&, const Irrep&, const OrbitalView<T>&, const OccupationState&) const override;
    virtual bool UsesReferences() const override {return true;}
    virtual void CaptureIfDue(const Irrep& q, const OrbitalView<T>& own, OccupationState& st) const override;
private:
    int    itsStartIter;
    double itsPenalty;
};
//!@}

//! \brief The occupation POLICY for one SCF run: the per-fill DECISION, and nothing else.  All memory
//! lives in the OccupationState it is built over (R2.21); all configuration arrived as a value.
//!
//! Owned by the SCFIterator (its occupation slot); handed to every WF fill by reference.  A policy
//! assembled from a default OccupationConfig IS the seed policy: prescribed integer fill, kT=0, no MOM.
//!
//! MIXED RUNS: a policy is templated on the BLOCK's scalar, not the run's.  Every policy over one run
//! shares that run's single OccupationState, so a \c OccupationPolicy<double> serving a real TRIM block
//! inside a complex run keeps the same entropy ledger, the same fill clock and the same arming flag as its
//! complex siblings -- and captures its reference into the same map, under its own scalar.
template <class T> class OccupationPolicy
{
public:
    OccupationPolicy(OccupationState& state, const OccupationConfig& cfg)
        : itsState(state), itsConfig(cfg) {}
    virtual ~OccupationPolicy() = default;

    //! \brief THE per-block fill decision (V1.11 inc 4; the §5b two-axis product): the occupancy rule
    //! stamps how the budget is distributed, the ranking stamps in what order.  \a ne is the block's
    //! electron budget -- the reservoir distribution's output.  The orbitals EXECUTE the returned spec
    //! (\c TOrbitals::Fill); the WF decides nothing.  (Only the shared-μ metal fill still builds its spec
    //! at the call site -- the reservoir-driver migration.)
    virtual BlockFill DecideBlockFill(const Irrep& q, const OrbitalView<T>& orbs, double ne) const = 0;

    //! Does this policy pin each block's STORED occupied set -- i.e. must the reservoir loop degrade to
    //! per-block fills, with no cross-block re-decision (ranking, shared μ)?  The direct minimiser's
    //! HeldOccupationPolicy answers true; the run policy false.  (V1.11 inc 5 -- the ex-holdBlock bool.)
    virtual bool   HoldsStoredBlocks() const = 0;
    virtual bool   UseMOM()            const = 0;
    virtual double SmearingkT()        const = 0;   //!< the smearing width: 0 = integer fills; >0 = smeared (Hartree)
    virtual Smearing SmearingFunction() const = 0;  //!< the occupation function a smeared fill uses (width 0 = integer fills)
    //! The occupancy rule's \f$\sigma\to0\f$ estimate (\c OccupancyRule::SigmaToZero), stamped into the energy beside \f$-TS\f$; nullopt = no smearing.
    virtual std::optional<SigmaToZeroEstimate> SigmaToZero() const = 0;
    //! The occupancy rule's degenerate-level width (\c OccupancyRule::LevelWidth): what a cross-block fill shares over.
    virtual double LevelWidth()        const = 0;

    //! \brief The END-OF-FILL hook: this block was just filled (V1.11's two calls, collapsed).  Advances
    //! the block's clock and lets the ranking capture a reference if it wants one and it is due.
    virtual void OnBlockFilled(const Irrep& q, const OrbitalView<T>& own) = 0;

    // ---- the shared ledger: forwarded so the WF face (FillOrbitals(pol,...)) never sees the state ----
    bool   HasReference(const Irrep& q) const                    {return itsState.HasReference(q);}
    rvec_t Scores(const Irrep& q, const OrbitalView<T>& o) const  {return itsState.Scores(q,o);}
    //! The shared-μ metal path's clock tick.  Deliberately NOT OnBlockFilled: that fill is a plain energy
    //! Fermi at a μ solved on bare ε (no MOM eShift entered it), so capturing a reference FROM it would
    //! snapshot a subspace the ranking never shaped.  The clock still advances.
    void   CountFill(const Irrep& q)                             {itsState.CountFill(q);}
    bool   CrossIrrepMOMArmed() const                            {return itsState.CrossIrrepMOMArmed();}
    void   ArmCrossIrrepMOM()                                    {if (UseMOM()) itsState.ArmCrossIrrepMOM();}
    //! A composite fill starts: reset the -TS aggregate -- unless this policy HOLDS the stored blocks.  A held fill re-applies the
    //! occupations the last fill left, and -TS is a function of the occupations alone, so it keeps that fill's -TS.
    void   BeginFill()                                           {if (!HoldsStoredBlocks()) itsState.BeginFill();}
    void   AccumulateEntropy(double wMinusTS)                    {itsState.AccumulateEntropy(wMinusTS);}
    double EntropyTerm() const                                   {return itsState.EntropyTerm();}

    //! The run's memory and the run's request -- so a composite can rebuild THIS policy at ANOTHER scalar
    //! (the mixed-mesh cross arm) with one Factory call and no side channel.
    OccupationState&        State()  const [[clang::lifetimebound]] {return itsState;}
    const OccupationConfig& Config() const [[clang::lifetimebound]] {return itsConfig;}

protected:
    OccupationState& itsState;    //!< the run's persistent memory (not owned; outlives every policy)
    OccupationConfig itsConfig;   //!< what the run asked for (the Factory's input, kept for the cross arm)
};

//! \brief The assembled run policy: one occupancy object times one ranking object, both chosen ONCE by the
//! Factory.  This class holds no flags and takes no branches -- the four behaviours Configure used to
//! select between are four pairs of objects.
template <class T> class RunOccupationPolicy final : public OccupationPolicy<T>
{
public:
    RunOccupationPolicy(OccupationState& state, const OccupationConfig& cfg,
                        std::unique_ptr<OccupancyRule> occ, std::unique_ptr<RankingRule<T>> rank)
        : OccupationPolicy<T>(state,cfg), itsOccupancy(std::move(occ)), itsRanking(std::move(rank)) {}

    virtual BlockFill DecideBlockFill(const Irrep& q, const OrbitalView<T>& orbs, double ne) const override
    {
        BlockFill f;
        f.budget=ne;
        itsOccupancy->Apply(f);                                    // WHICH rule distributes the budget
        itsRanking->Apply(f,q,orbs,this->itsState);                // in WHAT order it sees the levels
        return f;
    }
    virtual bool   HoldsStoredBlocks() const override {return false;}
    virtual bool   UseMOM()            const override {return itsRanking->UsesReferences();}
    virtual double SmearingkT()        const override {return itsOccupancy->kT();}
    virtual Smearing SmearingFunction() const override {return itsOccupancy->SmearingFunction();}
    virtual std::optional<SigmaToZeroEstimate> SigmaToZero() const override {return itsOccupancy->SigmaToZero();}
    virtual double LevelWidth()        const override {return itsOccupancy->LevelWidth();}
    virtual void   OnBlockFilled(const Irrep& q, const OrbitalView<T>& own) override
    {
        this->itsState.CountFill(q);
        itsRanking->CaptureIfDue(q,own,this->itsState);
    }
private:
    std::unique_ptr<OccupancyRule>   itsOccupancy;
    std::unique_ptr<RankingRule<T>>  itsRanking;
};

//! \brief The direct minimiser's fill policy (V1.11 increment 5 -- the §5-flagged {occupation ×
//! direct-min} cell, NAMED): KEEP THE STORED OCCUPIED BLOCK.  A geodesic rotates a FIXED occupied block
//! and returns it as the leading columns, so only a stored-order fill reproduces the block its search
//! direction was built for; a Fermi μ solved over the whole spectrum, or a MOM overlap ranking, may
//! occupy a DIFFERENT set, making E(t) discontinuous in t and the line search meaningless (measured on
//! MnO: the best of 12 backtracks still +14.5 Ha at t=2.4e-4; doc/SymmetryUpgradePlan.md §7 step 7).
//! The entropy is HELD with the occupations: −TS is a function of the occupations alone, a held fill changes none of them, so
//! the last real fill's −TS stands (\c BeginFill does not reset it) and is a constant along every geodesic: minimising E and
//! minimising A=E−TS are the same search.  It is zero for an integer fill, NOT for every fill GDM accepts: an unpolarized level
//! holding one electron of two has D'=P, which GDM reads as an integer block of capacity 1, and carries −TS=−kT ln 4.  Until
//! 2027-01-02 a held fill reset it to zero, so such a run converged kT ln 4 too high.
//!
//! It is Integer×Bare with one thing added -- \c HoldsStoredBlocks -- so it is a genuine sibling of the
//! assembled policy rather than a wrapper: the shared clocks and the −TS aggregate are the STATE's, so a
//! held policy built over the same state gets them for free (the delayed-IMOM delay keeps advancing
//! through a direct-min leg, as before, and the iterator still reads ONE −TS), and no reference is ever
//! captured from a trial state.  Ready for OT+smearing: a coupled leg that holds the block but keeps kT is
//! a new sibling with a Fermi occupancy -- a new object, not a new bool.
template <class T> class HeldOccupationPolicy final : public OccupationPolicy<T>
{
public:
    explicit HeldOccupationPolicy(OccupationPolicy<T>& run) : OccupationPolicy<T>(run.State(), OccupationConfig{}) {}
    virtual BlockFill DecideBlockFill(const Irrep&, const OrbitalView<T>&, double ne) const override
    { BlockFill f; f.budget=ne; return f; }   // stored-order integer fill == exactly the geodesic's block
    virtual bool   HoldsStoredBlocks() const override {return true;}
    virtual bool   UseMOM()            const override {return false;}  // never rank a trial by overlap
    virtual double SmearingkT()        const override {return 0.0;}    // never re-smear a trial
    virtual Smearing SmearingFunction() const override {return {};}     // width 0: an integer fill
    virtual std::optional<SigmaToZeroEstimate> SigmaToZero() const override {return std::nullopt;}   // the run's policy answers it: the iterator stamps −TS through that one
    virtual double LevelWidth()        const override {return 0.0;}    // a held fill reproduces the stored block: shares nothing
    //! The clock still ticks; the capture never fires (never from a trial state).
    virtual void   OnBlockFilled(const Irrep& q, const OrbitalView<T>&) override {this->itsState.CountFill(q);}
};

//! \brief The OCCUPANCY axis alone, from the run's configuration value: the one place `kT>0` becomes an
//! object.  \c MakeOccupationPolicy assembles its policy from this, and a linear response rebuilds the SAME
//! rule from the SAME value (doc/LinearResponsePlan.md E1), so the two can never disagree.
std::unique_ptr<OccupancyRule> MakeOccupancyRule(const OccupationConfig&);

//! \brief Assemble the run's policy from what it asked for.  THE one place the two axes are chosen, and it
//! runs once per Iterate -- so `kT>0` is a question about which object exists, never a per-fill branch.
template <class T> std::unique_ptr<OccupationPolicy<T>> MakeOccupationPolicy(const OccupationConfig&,
                                                                             OccupationState&);

} // namespace qchem
