// File: Calculation/PairRoutingNearNullPolicy.C  POLICY PairRoutingNearNull: is the pair routing tolerance tight enough for the basis's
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
//   2. A LADDER CHECK: the coarse levels depend on the routing tolerance only through the most diffuse pair (the ladder's coarsening floor
//      2 (2 alpha_min) ln(1/eps)), so the ladder's level plan at eps_run and at eps_ref answers EXACTLY whether a near-null pair changes
//      level.  Same plan: keep eps_run.  A different plan on a DERIVED route (accuracy > 0): SWITCH to eps_ref and warn (the facade rebuilds
//      the point at it, \c SolidSetup::WithPairRouting).  On the CALIBRATION route (no accuracy target, kPairRoutingEps) the row says what it
//      would do and applies nothing, so a future case shows in the log before anyone measures it.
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

//! What the rule reads at setup.
struct PairRoutingNearNullInputs
{
    PairRoute   route        = PairRoute::Calibration;
    double      epsRun       = 0.0;   //!< the tolerance the pairs are routed at
    double      lambdaMin    = 0.0;   //!< the smallest overlap eigenvalue over the run's blocks (analytic S)
    double      pairMin      = 0.0;   //!< the most diffuse pair product 2 alpha_min (bohr^-2): the pair the coarsening floor seats
    std::string notJudged;            //!< non-empty: why no bound applies (the levels are stated or kappa-ruled; lambda_min <= 0)
};

//! What the rule decided, with every number that decided it (the row's detail).
struct PairRoutingNearNullVerdict
{
    bool                judged       = false;   //!< false: stated, or the levels are not the routing's (no bound applies)
    double              bound        = 0.0;     //!< NearNullRoutingEps at the calibrations (the rigorous formula's value)
    double              epsRef       = 0.0;     //!< min(epsRun, bound): the reference the run is checked against
    std::vector<double> levelsRun, levelsRef;   //!< each plan's density levels (Ha, reference first, the completion rung last)
    std::vector<double> onlyRun, onlyRef;       //!< levels one plan has and the other lacks
    bool                wouldSwitch  = false;   //!< the plans differ: a near-null pair changes level
};

//! \brief POLICY PairRoutingNearNull, the judge (pure: \a levelsAt is the ladder's level plan at a routing tolerance, the facade's
//! \c PredictRasterLadderSizes).  Nothing is built or switched.
PairRoutingNearNullVerdict JudgePairRoutingNearNull(const PairRoutingNearNullInputs& in,
                                                    const std::function<std::vector<double>(double)>& levelsAt);

//! What the facade does with a verdict that would switch.
enum class PairRoutingAction
{
    Switch,        //!< a derived route: the point is rebuilt at eps_ref
    NotApplied,    //!< the calibration route: reported, not applied
    PreBuilt,      //!< a derived route over a pre-built molecular basis, which cannot be remade at eps_ref: warned, not applied
};
//! The action for \a in's route (\a canRemake: the setup holds a basis recipe).  Meaningful only when the verdict would switch.
PairRoutingAction ActionFor(const PairRoutingNearNullInputs& in, bool canRemake);

//! \brief File ONE row: "stated, not judged" (choose), "same ladder, keep" (choose), or, when the plans differ, "SWITCHED" / "would switch,
//! not applied" (warn) by \a act -- with the route, the rigorous formula, the calibrations, both tolerances, both level plans and the
//! levels that differ.
void ReportPairRoutingNearNull(const PairRoutingNearNullInputs& in, const PairRoutingNearNullVerdict& v, PairRoutingAction act);

} // namespace qchem::policy
