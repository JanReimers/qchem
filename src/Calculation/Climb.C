// File: Climb.C  THE CLIMB ENGINE: a pilot's grid ladders walked to eps at ONE fixed density, for every grid family (V-PILOT-CLIMB).
//! \file Calculation/Climb.C
//! \brief THE CLIMB ENGINE: a pilot's grid ladders walked to eps at ONE fixed density, for every grid family (V-PILOT-CLIMB).
//! \ingroup qchem
//
// WHY ONE ENGINE (OOD V-PILOT-CLIMB, controller 2026-12-12, design side-session-notes/.../lane-s-V-PILOT-CLIMB-shape.md).  Three pilots climb
// a ladder of grids to eps at a fixed D: the Becke XC mesh (angular + radial; the solid and the molecule), the solid's density ball, and the
// atom's radial grids and Coulomb-fit rung.  Each loop had its own stop, ratio and floor rules, so each fix was local: rule (A) at the
// ladder's end (LiCoO2, Becke only) and the empty pair (RequireDistinct, the ball only) were each a rule only one loop had.  Here they are
// written ONCE, for every axis.
//
// WHAT IS WHERE.  This module is MECHANISM and knows no grid: a point is one double per axis, in the client's coordinates.
//  - THE ENGINE (here): the tail models, the stopping rules, the raise budget, roundoff, the empty-pair check, the open end, the ratios a
//    confirming round carries, and the record of every step.
//  - THE CLIENT (\c ClimbClient, one per pilot, in the policy layer): the axes, the rung above, a point's identity, the distance at the
//    fixed D (building references), and whether the run fits at a raised point.
//  - THE POLICY (the client's pilot): when to climb (stated = audit), every calibration (\c ClimbRules), and the policy rows a result's
//    \c End calls for.  The engine decides nothing a user could want reported: it returns the End and its reason.
//
// THE THREE PARTS, kept apart (CLAUDE.md, rigorous vs empirical):
//  - RIGOROUS: one step, \c ClimbErrorSum (the errors of several axes add, by the triangle inequality), with no factor on it.  A grid
//    ladder has no error bound of its own here: every difference is MEASURED (a point against the point above, at one D).
//  - THE MODELS: the geometric tail (\c ClimbTailEstimate, \c ClimbChainEstimate) and the exponential tail with a rate measured on the run
//    (\c RateTail).  Shapes, not calibrated constants.
//  - THE CALIBRATIONS: none here.  The client's pilot passes them in \c ClimbRules (the rate model's margin, step and quantum; the raise
//    budget), named at their declaration with their records.
export module qchem.Climb;
import std.compat;
export import qchem.Outcome;   // ClimbClient::Above / Distance: a missing rung and a refused reference are legitimate answers
import qchem.Reporting;        // report::json: ClimbStepRecord, the step rows every pilot writes

export namespace qchem
{

//==================================================================================================================================
//  THE MODELS
//==================================================================================================================================

//! \brief THE GEOMETRIC TAIL from one difference: a rung's error from its difference to the rung above, \a d, and the axis's previous
//! difference \a dBelow.  If the differences fall geometrically with ratio r = d/dBelow < 1, the rung's error is the whole tail d/(1 - r).
//! No \a dBelow (the axis's first measurement), or r >= 1 (not converging), gives d itself: the next rung measures again.  TWO KNOWN
//! PROPERTIES (doc/Records/SeedTestReport.md addendum):
//!  - without a ratio, d UNDER-reads a geometric tail by (1 - r) -- bounded by 1/(1 - r), and 6 of 6 banked Becke climbs still met eps;
//!  - \a dBelow may come from a point where ANOTHER axis differs, so an unchanged difference reads r ~ 1 and the estimate explodes: an extra
//!    raise (a cost), never an early stop (LiF nR 60 GL 47: d 2.9e-5, estimate 5.0e-4).
double ClimbTailEstimate(double d, std::optional<double> dBelow);

//! \brief THE GEOMETRIC TAIL LOOKING ONE RUNG PAST: a rung's error from its difference to the rung above, \f$d_1\f$, and the next one up,
//! \f$d_2\f$.  On a geometric tail with \f$r = d_2/d_1 < 1\f$, \f$e_0 = d_1 + d_2/(1-r) = d_1/(1-r)\f$.  \f$r \ge 1\f$ is no geometric tail:
//! \f$+\infty\f$.  Exact on a geometric tail, NOT a bound: \f$d_1\f$ alone is the only lower bound.
double ClimbLookAheadEstimate(double d1, double d2);

//! \brief THE GEOMETRIC TAIL ALONG A CHAIN OF LOOKS PAST: \f$e_0 = \sum_{i<k} d_i + d_k/(1 - d_{k+1}/d_k)\f$ at the first converging ratio.
//! k = 1 is \c ClimbLookAheadEstimate.  A chain exists because a ladder may switch rule FAMILIES (Becke's Lebedev L35 -> GL L41 on NaF),
//! where r >= 1 says "not geometric YET", not "divergent" (lane A 2026-12-08).  \f$+\infty\f$ when no ratio converges: the chain is OPEN.
double ClimbChainEstimate(const std::vector<double>& d);

//! \brief RIGOROUS: the error of a point that is off on several axes at once is at most the SUM of the axes' errors, \f$|E(a,b)-E|\le
//! |E(a,b)-E(\infty,b)|+|E(\infty,b)-E|\f$ (the triangle inequality; the second term is read at the run's a instead of at infinity, a
//! difference of second order).  No calibration enters.  Its INPUTS are the models' estimates, so the sum is as good as they are: an estimate that
//! reads low stays low in the sum (doc/Records/GridSearchCost.md section 11: O2, imposed NaF).
double ClimbErrorSum(const std::vector<double>& estimates);

//! One reading on a MeasuredRate axis: the distance \a d between the points \a c1 < \a c2 (the axis's coordinate), and whether \a d is at
//! its roundoff (a difference at roundoff measured nothing, so no rate is fitted through it).
struct RateReading
{
    double c1=0.0;
    double c2=0.0;
    double d =0.0;
    bool   atRoundoff=false;
};

//! \brief THE EXPONENTIAL TAIL, T(c) = A e^{-b c}: what a grid still lacks at coordinate c (an ESTIMATE, not a bound).  Its shape is the
//! density ball's (qchem.RasterPilotBall says why: a Gaussian pair density's |rho(G)|^2 falls as e^{-G^2/(2p)}); the rate b is MEASURED on
//! the run, never assumed, from two readings; a reading d(c1, c2) = T(c1) - T(c2) then fixes A.
struct RateTail
{
    double A=0.0;   //!< the amplitude
    double b=0.0;   //!< the decay rate per unit coordinate, MEASURED from two readings
    double Tail(double c) const {return A*std::exp(-b*c);}
    //! The coordinate whose tail meets \a target (no margin).
    double Need(double target) const {return std::log(A/target)/b;}
};

//! \brief The rate model through two readings \a lo, \a hi (\a hi further out), or nothing when they give no positive rate: \a hi not
//! smaller than \a lo, either at roundoff, or not further out.  b solves d_lo/d_hi = annulus(lo)/annulus(hi) by bisection (the ratio is
//! monotone in b for nested or disjoint annuli).
std::optional<RateTail> FitRateTail(const RateReading& lo, const RateReading& hi);

//! The rate model through the two LATEST readings that give one (the rate this run measured at this D), or nothing.
std::optional<RateTail> LatestRateTail(const std::vector<RateReading>& readings);

//! \brief The tail beyond \a r's lower point from its annulus reading: d / (1 - e^{-b (c2 - c1)}) with the measured rate \a b; with no rate
//! (b <= 0), the reading itself.
double RateTailEstimate(const RateReading& r, double b);

struct ClimbRules;
//! A MeasuredRate axis's next probe, and why.
struct RateProposal
{
    double c=0.0;                   //!< the coordinate to probe next (rounded UP to the rules' quantum)
    std::optional<RateTail> model;  //!< the rate it came from (none: no rate yet, so the step doubles)
    double need=0.0;                //!< the model's Need(target) (0 without a model)
    std::string why;
};
//! \brief The next probe from \a readings above \a lastOver (the largest coordinate read OVER): with a rate from the two latest readings
//! that give one, the rules' margin x the need, clamped to [minStep x lastOver, 2 x lastOver] and never past 2 x the need; without one,
//! 2 x lastOver.  Rounded UP to the rules' quantum.
RateProposal ProposeRate(const std::vector<RateReading>& readings, double lastOver, const ClimbRules& rules);

//==================================================================================================================================
//  THE CLIENT
//==================================================================================================================================

//! A point: one coordinate per axis, in the CLIENT's coordinates (a radial count, an angular rung's code, a fit-rung index, an effective
//! ball).  Equal vectors are the same point; the encoding must be stable across the rounds of one client (a confirming round matches the
//! previous round's steps by point).
using ClimbPoint = std::vector<double>;

//! How an axis reads a rung's error from its measured differences.
enum class ClimbTailModel
{
    SingleDifference,   //!< \c ClimbTailEstimate with the axis's difference below: one rule family, smooth (Becke radial, the atom's axes)
    ChainLookPast,      //!< as SingleDifference, but never settles without a converging ratio: it looks past (\c ClimbChainEstimate) and
                        //!< carries a previous round's ratio (Becke angular: its rungs switch rule families)
    MeasuredRate        //!< \c RateTail: the rate measured at this D predicts where the axis meets, and a raise goes THERE (the ball)
};

//! One axis of a climb.
struct ClimbAxis
{
    std::string    name;                                       //!< as the step rows and the console name it ("angular", "radial", ...)
    ClimbTailModel model=ClimbTailModel::SingleDifference;
    bool           stated=false;                               //!< the user's: measured (AUDITED), never raised (pin 31 rule 3)
};

//! One measured distance between two points, and the ROUNDOFF of the sums it differences (the client's estimate; 0 = not stated).
struct ClimbDifference
{
    double delivered=0.0;   //!< the measured difference (max|ΔH| or |ΔE|)
    double roundoff=0.0;    //!< its roundoff: a difference at or below it measured nothing
    ClimbDifference() = default;
    ClimbDifference(double d, double r=0.0) : delivered(d), roundoff(r) {}   // NOLINT: implicit, a bare difference states no roundoff
    bool AtRoundoff() const {return delivered<=roundoff;}
};

//! \brief RIGOROUS (statistical) roundoff of an N-term floating-point sum of terms of size \a scale: it grows as \f$\sqrt{N}\,u\,\mathrm{scale}\f$
//! for independent rounding errors (Higham, Accuracy and Stability, §2.8; the worst case is \f$N u\f$), u taken as machine epsilon (2u:
//! conservative).  A difference of two such sums carries the sum of their two roundoffs.  \a nTerms may be an upper bound: an over-estimate
//! only calls more of the noise noise.  (A mesh sum's, the Becke client's distances; was qcMesh::MeshSumRoundoff.)
double SumRoundoff(double nTerms, double scale);

//! Why an axis has no point further.
struct ClimbRungMissing
{
    bool        ladderEnd=true;   //!< the ladder's end; false: a point exists but cannot be built (Becke: a site without the invariant rule)
    std::string account;          //!< the client's account when not the ladder's end ("degree 47 has no invariant rule on site 0")
    std::optional<ClimbPoint> at; //!< the point that cannot be built (not the ladder's end)
};

//! A reference or a raised run the client cannot afford: a value, not a throw (the client keeps its full account for its report).
struct ClimbRefusal
{
    std::string reason;
};

//! \brief THE CLIENT: one pilot of one Calculation, at ONE fixed D.  It owns the axes, builds references and measures; the engine asks.
//! Data-free face (CLAUDE.md design).  Not const: a client caches what it builds.
class ClimbClient
{
public:
    virtual ~ClimbClient() = default;
    virtual const std::vector<ClimbAxis>& Axes() const = 0;
    //! \brief The point above \a at on \a axis: a ladder's next rung, or, on a MeasuredRate axis, the reference \a at is read against.  The
    //! engine SKIPS a rung whose \c Identity equals the one below (an empty certificate, recorded in the step's \c skips).
    virtual Outcome<ClimbPoint, ClimbRungMissing> Above(const ClimbPoint& at, size_t axis) = 0;
    //! \brief A point's EFFECTIVE identity: two points with one identity reach the same grid (the ball's effective ball; a Becke mesh's
    //! per-site rules).  A pair of them is never a reading (controller ruling 2026-12-11).
    virtual std::string Identity(const ClimbPoint& p) const = 0;
    //! A point as the console and the why texts spell it.
    virtual std::string Name(const ClimbPoint& p) const = 0;
    //! The distance between \a a and \a b at the fixed D, or a refusal (a reference the machine cannot hold).
    virtual Outcome<ClimbDifference, ClimbRefusal> Distance(const ClimbPoint& a, const ClimbPoint& b) = 0;
    //! \brief A MeasuredRate axis's proposal as the grid that realizes it (the ball: the smallest cutoffFactor reaching an effective ball,
    //! and the effective ball IT reaches).  Default: the proposal itself.
    virtual ClimbPoint Realize(const ClimbPoint& proposal, size_t axis) {(void)axis; return proposal;}
    //! Before the climb hands back a point it raised to: does the RUN fit there?  A refusal ends the climb RefusedRun.  Default: it fits.
    virtual std::optional<ClimbRefusal> AdmitRun(const ClimbPoint& to) {(void)to; return std::nullopt;}
    //! \brief How many rungs the ladder has above \a at on \a axis, counted WITHOUT building or judging them (no rule, no resource
    //! query): what the early bound multiplies.  None: unknown, so the bound never fires (the default).  An over-count only widens the bound.
    virtual std::optional<int> RungsAbove(const ClimbPoint& at, size_t axis) const {(void)at; (void)axis; return std::nullopt;}
};

//==================================================================================================================================
//  THE RULES, THE RECORD, THE CLIMB
//==================================================================================================================================

//! \brief The rules one climb runs under.  Every number here is the CLIENT's pilot's to name and record (a calibration at its declaration):
//! the engine holds no constant.
struct ClimbRules
{
    double target=0.0;   //!< eps for the measure; THROWS when not > 0
    //! How the axes stop.
    enum class Stop
    {
        Joint,   //!< every axis meets at ONE point; raise the axis furthest over (Becke: one axis's difference cannot see the other's error)
        PerAxis  //!< each axis in turn climbs alone, the others held (the atom: each axis moves only its own term)
    } stop=Stop::Joint;
    //! \brief What a Joint climb holds against the target (user ruling 2027-01-01, "Yes, build it"; doc/Records/GridSearchCost.md section 11).
    //! EachAxis: every axis's estimate alone, so a settled point may be off by the target times the number of axes.  Sum: the axes' estimates
    //! TOGETHER (\c ClimbErrorSum): an axis is judged against what the axes read before it leave of the target, and where each meets the target
    //! alone but their sum does not, the axis with the larger estimate is raised (\c ClimbResult::sumOver).  Sum THROWS with the PerAxis stop
    //! or a MeasuredRate axis.
    enum class Judge { EachAxis, Sum } judge=Judge::EachAxis;
    //! 0 = no cap.  Joint: raises per climb; PerAxis: raises per axis.  At the cap the climb stops on the raised point UNMEASURED (RaiseCap):
    //! a pilot's confirming round, at its re-converged D, raises once and stops.
    int maxRaises=0;
    //! The client's round (the pilot's round index), recorded on every step: a carried open chain names the round that measured it.
    int round=0;
    //! MeasuredRate axes (THROWS when such an axis has margin outside (1, 2]): a probe at margin x the model's need, clamped to
    //! [minStep x the last point read over, 2 x it] and never past 2 x the need, rounded UP to a multiple of quantum (0: not rounded).
    double rateMargin=0.0;
    double rateMinStep=0.0;
    double rateQuantum=0.0;
    //! \brief THE EARLY BOUND on a ChainLookPast axis (user ruling 2026-12-13, "Allow it (Recommended)"; LiCoO2 U0 built L77 and L89 to
    //! prove a chain whose measured part sat 70x under the target): before each look past, if the measured differences plus the rungs left
    //! (\c ClimbClient::RungsAbove) times the LARGEST measured difference stay under the target, the axis stops looking.  Its assumption,
    //! stated in the row: no unmeasured rung jumps by more than the largest measured difference (the caveat rule (A) already accepts beyond
    //! the ladder's top).  Off: never; Unaudited: the axis ends OPEN (AxisEnd), the bound in the why; Settles: the bound IS the rung's tail
    //! estimate, so the axis meets the target, the bound named in the step.
    enum class EarlyBound { Off, Unaudited, Settles } earlyBound=EarlyBound::Off;
};

//! \brief A reading the client already HAS for the start point (the ball's round reference): measured and estimated by the pilot's own
//! round, recorded as the first step and never re-measured.
struct ClimbSeed
{
    size_t          axis=0;
    ClimbPoint      reference;   //!< the point the start was read against
    ClimbDifference d;
    double          estimate=0.0;   //!< the pilot's estimate of the start's tail
};

//! One audit: \c rung against \c reference on \c axis.
struct ClimbStep
{
    ClimbPoint  rung;
    size_t      axis=0;
    std::string axisName;
    ClimbTailModel model=ClimbTailModel::SingleDifference;   //!< the axis's model, as the step was read
    ClimbPoint  reference;
    double      delivered=0.0;      //!< the measured difference
    double      roundoff=0.0;       //!< its roundoff (0: not stated)
    double      tailEstimate=0.0;   //!< the axis's model's estimate of the rung's error
    double      spent=0.0;          //!< Judge::Sum: the estimates of the axes read before this one at this point (0: EachAxis, or the first)
    double      allowance=0.0;      //!< what the estimate was judged against: the target less \c spent (the whole target when \c spent is over it)
    double      ErrorSum() const {return spent+tailEstimate;}   //!< the point's error with this axis and those before it
    bool        over=false;         //!< the estimate is above \c allowance
    //! ChainLookPast: the rung past \c reference, measured against it (none: no look past)
    std::optional<ClimbPoint> beyond;
    double      beyondDelivered=0.0;
    bool        beyondAtRoundoff=false;   //!< d2 (or the last further) at its roundoff: the estimate is the chain's sum, no ratio formed
    struct LookPast {ClimbPoint rung; double delivered=0.0; bool atRoundoff=false;};
    std::vector<LookPast> further;        //!< the chain continued past \c beyond, in order
    bool        openAtEnd=false;          //!< the chain is OPEN where no rung further exists, its measured sum under the target (rule (A))
    double      measuredSum=0.0;          //!< \c openAtEnd: d1 + d2 + ... (a LOWER bound on the rung's error)
    ClimbPoint  openLast;                 //!< \c openAtEnd: the last rung the chain reached (no rung past it could be measured)
    std::string openAt;                   //!< \c openAtEnd: why no rung past it ("the ladder's end", or the client's account)
    std::optional<ClimbPoint> openMissingAt; //!< \c openAtEnd on a point that cannot be built: that point
    int         openFrom=-1;              //!< \c openAtEnd: the round whose measurement found the chain open (a carried one keeps it)
    int         round=0;                  //!< the round this step was read in (\c ClimbRules::round)
    double      earlyBound=0.0;           //!< the early bound when it stopped the look past (measured sum + rungs left x largest d), else 0
    int         rungsLeft=0;              //!< the rungs it multiplied
    double      ratio=0.0;                //!< r = d2/d1 (a look past), or the ratio a \c carried step re-formed with this d1; else 0
    double      below=0.0;                //!< the axis's previous difference the tail used (r = d/below), 0 = none
    bool        carried=false;            //!< the ratio's other difference is the PREVIOUS round's, on this same rung pair
    double      rate=0.0;                 //!< MeasuredRate: the rate measured at this D including this reading (0: none)
    bool        atRoundoff=false;         //!< MeasuredRate: this reading is at its roundoff (its estimate is the reading)
    bool        seeded=false;             //!< the client's \c ClimbSeed (not measured here)
    std::string why;                      //!< MeasuredRate: why this point was probed (the proposal's reason)
    //! Rungs the ladder walk passed over because they reach the same grid as the one below (\c ClimbClient::Identity), with why.
    struct Skip {ClimbPoint rung; std::string why;};
    std::vector<Skip> skips;
};

//! Where and why the climb stopped.
struct ClimbResult
{
    enum class End
    {
        Settled,     //!< every axis meets the target at \c point
        AxisEnd,     //!< nothing measured is over, but an axis is unaudited (no rung above, a missing rule, an open chain): \c why names it
        RaiseCap,    //!< the raise budget ran out: \c point is the last raise, NOT measured at this D
        StatedOver,  //!< a STATED axis is over: audited, never raised (\c point is the start)
        Refused,     //!< a reference was refused (\c refusal): a MeasuredRate axis goes on at its proposal (\c point, UNCERTIFIED, with
                     //!< \c predictedTail); any other stops at the last point measured, NOT SETTLED
        RefusedRun   //!< the run does not fit at the raised \c point (\c ClimbClient::AdmitRun): REFUSE ON RESOURCES
    };
    ClimbPoint             point;            //!< the point the climb stopped at
    std::vector<ClimbStep> steps;            //!< every audit, in order
    int                    raises=0;         //!< points climbed
    End                    end=End::Settled;
    std::string            why;              //!< AxisEnd: the axis that ran out; MeasuredRate: why \c point (the last proposal's reason)
    std::vector<End>       axisEnd;          //!< PerAxis: each axis's own end, in axis order (Joint: one entry, the climb's)
    //! \brief Judge::Sum: the points where every axis met the target alone and only the sum was over, with what was done.
    struct SumOver
    {
        ClimbPoint          at;
        size_t              axis=0;        //!< the axis raised (the largest estimate), or the stated one that is over
        std::vector<double> estimates;     //!< per axis
        bool                raised=true;   //!< false: only stated axes were left, so nothing is raised
    };
    std::vector<SumOver>  sumOver;
    std::optional<double> errorSum;          //!< the axes' estimates summed at the last point measured (none: an axis is unaudited there)
    //! The axis and point that could not be built when the climb ended on a missing rule (not the ladder's end)
    std::optional<std::pair<size_t, ClimbPoint>> missingAt;
    std::optional<ClimbRefusal> refusal;     //!< Refused / RefusedRun: the client's refusal
    // MeasuredRate (one such axis per climb):
    std::optional<RateTail> model;           //!< the rate \c point was predicted from (none: no rate yet, the step doubled)
    double                 predictedTail=0.0;//!< Refused with a model: model->Tail(point) (an estimate, not a reading)
    double                 lastOver=0.0;     //!< the largest coordinate read OVER
    double                 lastOverMiss=0.0; //!< its tail estimate: the miss \c point replaces
};

//! The model's name, as the step rows spell it.
std::string NameOf(ClimbTailModel m);
//! The end's name, as the round rows spell it ("Settled", "AxisEnd", "RaiseCap", "StatedOver", "Refused", "RefusedRun").
std::string NameOf(ClimbResult::End e);
//! \brief THE STEP RECORD every pilot adds to its own step row, under the key "climb" (V-PILOT-CLIMB step 5; lane G told first): the
//! engine's fields, one schema for every pilot -- model, allowance and spent (what the estimate was judged
//! against), roundoff, openAtEnd and measuredSum, carried, ratio, below, the rate and its roundoff on a MeasuredRate axis, seeded, the skipped rungs (\a name spells a point), the early bound and its rungs left when it fired,
//! and "audit": how the rung was judged (earlyBound | openAtEnd | lookPast | carriedLookPast | ratioBelow | carriedRatio | singleDifference).  A pilot's own keys stay as they were.
report::json ClimbStepRecord(const ClimbStep& s, const std::function<std::string(const ClimbPoint&)>& name);

//! \brief THE CLIMB at one fixed D: from \a start, measure each axis against the point above, estimate each rung's error with the axis's
//! model, and raise until the rules' stop is met.  The rules every axis shares (V-PILOT-CLIMB, controller 2026-12-12):
//!  1. AN UNAUDITABLE AXIS ENDS, never raises: no point above, a missing rule, or an OPEN chain whose measured sum is under the target at
//!     the ladder's end (controller ruling (A), 2026-12-11; LiCoO2 PBE k222 L53).  AxisEnd, with the reason.  A sum OVER still raises.
//!  2. NO EMPTY CERTIFICATE: a ladder walk skips a rung with the identity of the one below (recorded in \c ClimbStep::skips); a reading
//!     whose two ends share an identity anyway THROWS (a broken invariant; the ball's RequireDistinct, ruling 2026-12-11).
//!  3. ROUNDOFF: a look-past difference, or a rate reading, at its roundoff forms no ratio.
//!  4. A RAISED POINT IS ADMITTED before it is handed back (\c ClimbClient::AdmitRun): RefusedRun, at setup, before building.
//!  5. A REFUSED REFERENCE: a MeasuredRate axis goes on at its proposal, UNCERTIFIED (ruling 2026-12-05); any other axis stops NOT SETTLED.
//!  6. A STATED axis is measured, never raised: StatedOver.
//! Each pair of points is measured at most once.  \a carried: the previous round's steps, at its D (a confirming round re-forms a
//! ChainLookPast ratio with this round's d1 on the same rung pair).  \a seed: a reading the client already has for \a start.
//! \a onStep sees each step as it is recorded (the console trace, in run order: a client's references print as they are built between
//! the steps).
ClimbResult Climb(ClimbClient& client, const ClimbPoint& start, const ClimbRules& rules, const std::vector<ClimbStep>& carried={},
                  const std::optional<ClimbSeed>& seed=std::nullopt, const std::function<void(const ClimbStep&)>& onStep={});

} // namespace qchem
