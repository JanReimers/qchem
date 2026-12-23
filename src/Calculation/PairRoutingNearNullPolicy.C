// File: Calculation/PairRoutingNearNullPolicy.C  POLICY PairRoutingNearNull: is the pair routing tolerance tight enough for the basis's
//! \file Calculation/PairRoutingNearNullPolicy.C
//! \brief POLICY PairRoutingNearNull: is the pair routing tolerance tight enough for the basis's near-null overlap directions?
//! \ingroup qchem
// near-null overlap directions?  It switches a DERIVED route and reports the rest (lane S 2026-12-18; user ruling: "record all the decisions
// and the numbers that decide things, in CurrentReport ... then if we get a few examples ... we can just read the console log and see what
// happened and why"; controller: the report-only sweep found no calibration-route case that would switch, so the switch is derived-only).
//
// THE DEFECT IT WATCHES (doc/OpenWork.md §3, LiCoO2 TZV2P; lane S's measurement 2026-12-18): the routing tolerance pairRoutingEps is sized
// for the ENERGY at the converged density (eps / eta(alpha_max), policy PairRoutingEps), where S's near-null directions carry almost no
// weight.  The SCF's eigenproblem reads H along those directions divided by their overlap lambda, so a routing error there is amplified by
// 1/lambda.  Measured as a STEP, not a law: on LiCoO2 DZVP round 0's density at fixed grids, eps_route 1e-3 and 1.99e-4 admit a coarse level
// (1.299 Ha) that seats the most diffuse pair product (2 alpha_min 0.065, the pairs spanning the near-null directions), and the Fitted
// Hartree's quotient at lambda_min 1.24e-4 reads -3.75 Ha; from 3e-5 to 1e-9 that level is absent and the quotient reads -1.604 Ha, the same
// to four digits, at the same cost per iteration.  On TZV2P (lambda_min 1.4e-6) the derived 1.47e-4 failed the run and 1e-7 converged it.
//
// THE RULE (steps 1 and 2 of the accepted shape; step 3, the measured Hartree difference, is deferred until real runs ask for it):
//   1. A BOUND: the reference tolerance eps_ref the near-null directions can carry (\c NearNullRoutingEps, its derivation there), with the
//      run's gap and operator scale -- unknown at setup -- as NAMED calibrations (\c kNearNullGapScale, \c kNearNullOperatorScale).
//   2. A PAIR CHECK (lane H 2026-12-22, replacing the plan check): every primitive pair of the basis is routed at eps_run on eps_run's level
//      plan and at eps_ref on eps_ref's, by the router's own rule (the coarsest level at or above its spectral reach, \c SpectralReach, else
//      the finest).  No pair changes level: keep eps_run.  One does on a DERIVED route (accuracy > 0): SWITCH to eps_ref and warn (the facade
//      rebuilds the point at it, \c SolidSetup::WithPairRouting).  On the CALIBRATION route (no accuracy target, kPairRoutingEps) the row
//      says what it would do and applies nothing, so a future case shows in the log before anyone measures it.
//      WHY NOT THE PLAN: the plan's coarse end is set by the most diffuse pair alone (2 alpha_min), so it misses a pair that changes level
//      INSIDE an unchanged plan -- Li bcc TZV2P + d0.0725 + f0.127 (OpenWork §3A, the routing row, 2026-12-22): the same two levels at both
//      tolerances, while its f x diffuse-s pairs sat on the coarse one and the Fitted Hartree's quotient read -33.6 Ha at lambda 2.45e-6.
//      THE FIELD FLOOR (lane H 2026-12-23, OpenWork §3A, the over-trigger row): a raster-XC ladder (RasterFields::HartreeXC) seats no pair
//      below \c RoutingFieldFloor (~2/3 of the reference level), so every pair sits on the reference or finer at either tolerance.  Each
//      pair is routed at max(reach, the plan's floor), as the router does, so the check can never report a move the floor hides.  The
//      Becke-XC ladder (HartreeOnly) has no floor.
//      NOT MODELLED: whether a moved pair carries anything.  Si Gamma LDA switches (7.81e-5 -> 4.22e-5) because s0.7 x p0.16 (p 0.86, L 1)
//      really moves from the 20 Ha reference to the 40 Ha rung -- the router agrees, instrumented 2026-12-23 -- yet the energy is
//      bit-identical: at Gamma diamond's occupied states are Gamma1 (s) and Gamma25' (p), so every s x p density element is zero by
//      symmetry, and under imposition s and p sit in different blocks.  Telling such a pair apart needs the imposition's blocks; the
//      cost of not doing so is one setup rebuild (OpenWork §3A, the over-trigger row).
// A STATED pairRoutingEps always wins: its row says "stated, not judged".
export module qchem.PairRoutingNearNullPolicy;
import std.compat;

export namespace qchem::policy
{

//! \brief RIGOROUS: the routing tolerance a near-null direction can carry.  The routing bounds each pair's dropped spectral tail RELATIVE
//! to the pair's own G = 0 term by eps_route, so a matrix element carries |dH_ab| <= eps_route |H|, with |H| the operator's range.  Along a
//! unit coefficient vector u with overlap <u|S|u> = lambda, the eigenproblem reads the quotient <u|H|u> / lambda: the pair terms are O(1)
//! and cancel to lambda in S, but their routing errors do NOT cancel, so the quotient's error is up to eps_route |H| / lambda.  Holding it
//! under a quarter of the gap \a gap (the ConditioningVerdict's limit, gap/4) gives eps_route <= lambda (gap/4) / |H|.
//! \pre lambda > 0, gap > 0, operatorRange > 0.
double NearNullRoutingEps(double lambda, double gap, double operatorRange);

//! \brief EMPIRICAL: the gap the bound holds a near-null quotient to, in Ha, before the run has a Fock matrix to read one from.  MEASURED
//! 2026-12-18 (lane S) on LiCoO2 R-3m PBE+U k222: the HOMO-LUMO gap 0.094 (TZV2P) / 0.098 (DZVP) Ha at the converged density.  0.1 Ha
//! is that class; an insulator with a smaller gap is judged too loosely by it (step 3, deferred, would read the run's own).
inline constexpr double kNearNullGapScale = 0.1;
//! \brief EMPIRICAL: the operator range |H| of the term the near-null directions breach first, in Ha.  MEASURED 2026-12-18 (lane S): the
//! Fitted Hartree's rigorous range at lambda_min, +-16.12 Ha (LiCoO2 DZVP, the quotient range audit), +-6.4 / +-6.0 Ha on the β-MnO₂ /
//! NiO vendored states.  The largest measured value is taken: a larger range only tightens eps_ref, which costs nothing per iteration.
inline constexpr double kNearNullOperatorScale = 16.0;

//! Which unstated route set the run's routing tolerance (a STATED one is never judged).
enum class PairRoute { Stated, Derived, Calibration };
const char* NameOf(PairRoute r);

//! One primitive pair as the router sees it: its product exponent p = alpha_i + alpha_j (bohr^-2) and its routing degree L (the polynomial
//! degree the spectral reach reads; each side's ExponentSet's largest l).
struct PrimitivePairClass
{
    double p = 0.0;
    int    L = 0;
};

//! What the rule reads at setup.
struct PairRoutingNearNullInputs
{
    PairRoute   route        = PairRoute::Calibration;
    double      epsRun       = 0.0;   //!< the tolerance the pairs are routed at
    double      lambdaMin    = 0.0;   //!< the smallest overlap eigenvalue over the run's blocks (analytic S)
    double      pairMin      = 0.0;   //!< the most diffuse pair product 2 alpha_min (bohr^-2): the pair the coarsening floor seats
    std::string notJudged;            //!< non-empty: why no bound applies (the levels are stated or kappa-ruled; lambda_min <= 0)
    std::vector<PrimitivePairClass> pairs;   //!< the basis's distinct primitive pairs, each routed at both tolerances
};

//! A level plan at one routing tolerance, as the router reads it: the ladder's density levels and the field floor no pair is seated below.
struct RoutingPlan
{
    std::vector<double> levels;          //!< the density levels (Ha, reference first, the completion rung last)
    double              floor = 0.0;     //!< the router's field floor (Ha, \c RoutingFieldFloor; 0 = none)
};

//! What the rule decided, with every number that decided it (the row's detail).
struct PairRoutingNearNullVerdict
{
    bool                judged       = false;   //!< false: stated, or the levels are not the routing's (no bound applies)
    double              bound        = 0.0;     //!< NearNullRoutingEps at the calibrations (the rigorous formula's value)
    double              epsRef       = 0.0;     //!< min(epsRun, bound): the reference the run is checked against
    std::vector<double> levelsRun, levelsRef;   //!< each plan's density levels (Ha, reference first, the completion rung last)
    double              floorRun = 0.0, floorRef = 0.0;   //!< each plan's field floor (Ha; 0 = none)
    std::vector<double> onlyRun, onlyRef;       //!< levels one plan has and the other lacks (reported; the pairs decide)
    size_t              nPairs       = 0;       //!< the primitive pairs routed
    size_t              nMoved       = 0;       //!< of them, those whose level differs at eps_ref
    //! The moved pair with the largest coarse-to-fine step (ecutRef / ecutRun), when any moved.
    PrimitivePairClass  worst;
    double              worstRun     = 0.0, worstRef = 0.0;   //!< its level at eps_run and at eps_ref (Ha)
    bool                wouldSwitch  = false;   //!< a pair changes level
};

//! The router's rule, the one \c LevelForExponent applies: the coarsest of \a levels at or above \a reach, else the finest (Ha).
//! \pre \a levels non-empty.
double RoutedLevel(double reach, const std::vector<double>& levels);

//! \brief POLICY PairRoutingNearNull, the judge (pure: \a planAt is the ladder's level plan and field floor at a routing tolerance, the
//! facade's \c PredictRasterLadderSizes; \a reachAt a pair's spectral reach at a tolerance, the facade's \c SpectralReach).  Each pair is
//! routed at max(reach, floor) by \c RoutedLevel, as the router does.  Nothing is built or switched.
PairRoutingNearNullVerdict JudgePairRoutingNearNull(const PairRoutingNearNullInputs& in,
                                                    const std::function<RoutingPlan(double)>& planAt,
                                                    const std::function<double(const PrimitivePairClass&, double)>& reachAt);

//! What the facade does with a verdict that would switch.
enum class PairRoutingAction
{
    Switch,        //!< a derived route: the point is rebuilt at eps_ref
    NotApplied,    //!< the calibration route: reported, not applied
    PreBuilt,      //!< a derived route over a pre-built molecular basis, which cannot be remade at eps_ref: warned, not applied
};
//! The action for \a in's route (\a canRemake: the setup holds a basis recipe).  Meaningful only when the verdict would switch.
PairRoutingAction ActionFor(const PairRoutingNearNullInputs& in, bool canRemake);

//! \brief File ONE row: "stated, not judged" (choose), "no pair moves, keep" (choose), or, when a pair moves, "SWITCHED" / "would switch,
//! not applied" (warn) by \a act -- with the route, the rigorous formula, the calibrations, both tolerances, both level plans, the pair
//! count, the moved count and the worst moved pair.
void ReportPairRoutingNearNull(const PairRoutingNearNullInputs& in, const PairRoutingNearNullVerdict& v, PairRoutingAction act);

} // namespace qchem::policy
