// File: Calculation/RasterPilotBall.C  The raster pilot's density-ball CLIMB at a fixed D (lane B, 2026-12-04; OpenWork "The ball-first
// Hartree raster on LiCoO2: bank the saving"; design side-session-notes/.../laneB-ball-policy-DESIGN.md, controller-ruled B1 + B2).
//
// The density ball (the auto cutoffFactor C, the Hartree term's G-space quadrature) is judged each pilot round by the Hartree term against a
// reference with TWICE the ball, at the round's converged D.  Before this, a ball over its target doubled and the run RE-CONVERGED: one full
// round (rebuild, SCF, two references) per doubling.  On lane H's LiCoO2 PBE+U k222 the ball went C 2 -> 4 -> 8, and the C = 4 round alone
// cost 111 ks (MEASURED, `~/Code/qchem6-runs/LiCoO2/gradient_k222_main9c803.log`).
//
// B1: a ball that misses by MORE than one doubling can cure (kClimbOver x the target) CLIMBS at this D instead: more ball references
// compared THROUGH the run (H(a) - H(b) = (H_run - H(b)) - (H_run - H(a))), no SCF between them, as the Becke XC mesh already climbs
// (qchem.Mesh.BeckeClimb).  The run then re-converges ONCE at the climbed ball, and the next round's x2 reference CONFIRMS it at the new D
// (controller ruling 2026-12-04: the confirmation is kept -- Na FCC flipped meets -> OVER between two D's at one ball).
// B2: once two readings give a decay rate measured ON THIS RUN, the next probe is the ball that rate predicts (with a margin), not 2C.
//
// A policy of the pilot's, so it lives in the policy layer; SolidCalculation's pilot loop drives it and files the PilotBallClimb row.
export module qchem.RasterPilotBall;
import std.compat;

export namespace qchem
{

//! One reading of the density ball at a fixed D: the Hartree term's distance between the balls \a c1 < \a c2, as the pilot measures it
//! (max|dH| for a run that consumes H, |dE| otherwise).  Each ball is the EFFECTIVE one, in cutoffFactor units: the finest cutoff the
//! density reaches over alpha_max (controller ruling 2026-12-11, lane B, option A).  Below the raster ladder's rung gate a completion level at
//! relCutoffSafety x the ball (2x) carries the density's top G shell, so cutoffFactor 8 reaches 16 -- the same as cutoffFactor 16, which has
//! no such level.  The climb reads, models and proposes in this coordinate; the policy layer maps a proposal back to a cutoffFactor.
struct BallReading
{
    double c1=0.0;   //!< the (effective) ball being judged
    double c2=0.0;   //!< the (effective) reference ball above it
    double d =0.0;   //!< |X(c1) - X(c2)|
};

//! \brief The ball's TAIL MODEL, T(C) = A e^{-b C}: what the Hartree term still lacks at ball C (an ESTIMATE, not a bound).
//! DERIVATION.  The ball keeps G with G^2/2 <= C alpha_max.  A Gaussian pair density of exponent p has |rho(G)|^2 ~ e^{-G^2/(2p)}, so the
//! Hartree energy beyond the ball (the 4 pi |rho(G)|^2 / G^2 sum) falls as e^{-C alpha_max / p}: exponential in C at a rate set by the pairs
//! that still carry weight at the ball's edge.  The RIGOROUS rate is the tightest pair's (p = 2 alpha_max: b = 1/2), and it is 7x too slow to
//! steer by: the tight pairs carry little weight (MEASURED b, per unit C, from two readings: LiCoO2 3.45, r004 3.05, Mn2 3.1, the Mn atom
//! 3.4, the O2 box 1.63).  So b is MEASURED on the run, never assumed; a shell reading d(c1,c2) = T(c1) - T(c2) fixes A once b is known.
struct BallTail
{
    double A=0.0;   //!< the amplitude
    double b=0.0;   //!< the decay rate per unit cutoffFactor, MEASURED from two readings
    double Tail(double c) const {return A*std::exp(-b*c);}
    //! The ball whose tail meets \a target (no margin).
    double Need(double target) const {return std::log(A/target)/b;}
};

//! \brief The decay model through two readings \a lo, \a hi (\a hi further out), or nothing when they give no positive rate: \a hi not
//! smaller than \a lo, either at roundoff (\c BallClimb::AtRoundoff), or not further out.  b solves d_lo/d_hi = shell(lo)/shell(hi)
//! (bisection: the ratio is monotone in b for nested or disjoint shells).
std::optional<BallTail> FitBallTail(const BallReading& lo, const BallReading& hi, double scale);

//! The decay model through the two LATEST readings above roundoff that give one (the rate this run measured at this D), or nothing.
std::optional<BallTail> LatestBallTail(const std::vector<BallReading>& readings, double scale);

//! \brief The tail beyond \a r's ball from its shell reading: d / (1 - e^{-b (c2 - c1)}) with the measured \a b (the geometric tail the
//! pilot used across doubling rounds, d / (1 - d/d_before), in the model's form); with no rate (b <= 0), the reading itself.
double BallTailEstimate(const BallReading& r, double b);

//! The climb's rules and their NAMED CALIBRATIONS (each with its record).  Pure: the pilot loop builds the references and asks.
class BallClimb
{
public:
    //! \brief A ball over by more than this factor of the target CLIMBS at the round's D; at or under it, it doubles and re-converges as
    //! before (one doubling cures it).  CALIBRATION: the slowest measured drop per doubling, the O2 box's 25x (C 2 -> 4: 4.2e-1 -> 1.7e-2);
    //! every other system measured fell 450-1000x (LiCoO2 live 990, r004 450, Mn2 500, the Mn atom 960; lane B's short sweep 2026-12-04).
    //! So a miss within it is cured by one doubling on every system seen, and climbing would only add a reference.
    static constexpr double kClimbOver=25.0;
    //! \brief The margin on the predicted ball (B2): probe kMargin x Need(target).  CALIBRATION, not derived: the model is log-linear in C
    //! and the measured rate ACCELERATES with C (r004: 3.05 over C 2 -> 4, steeper after), so the prediction errs toward a bigger ball; the
    //! margin covers a rate read across a coarser shell than the next.  The controller's cap bounds it: never more than ONE DOUBLING past the
    //! measured need (kMargin <= 2, asserted below).
    static constexpr double kMargin=1.25;
    //! The smallest step a probe takes past the last ball read OVER (a probe at the same ball would re-read it).
    static constexpr double kMinStep=1.2;
    //! References one round's climb may build beyond the round's own two (the Becke climb's budget idea): then the run re-converges at the
    //! last proposal and the next round goes on.
    static constexpr int kMaxProbes=3;
    //! \brief A reading at or under this fraction of the Hartree term's magnitude is ROUNDOFF: no rate is fitted through it, and the ball it
    //! judges is taken as meeting (as the pilot always has).  JUDGEMENT, with its record: Li bcc's C 8 vs 16 read exactly 0.000 and LiCoO2
    //! r004's C 8 vs 16 read 1.4e-14 Ha (on |E_H| ~ 1e2): neither is explained yet (not a raster clip: L0's box grows with the ball), so
    //! neither may steer a rate.
    static constexpr double kRoundoff=1e-12;
    //! \brief Two balls whose effective balls agree to this relative tolerance reach the SAME G set: their difference is EMPTY, not a
    //! reading.  MEASURED (lane B 2026-12-11, ~/Code/qchem6-runs/laneB-ballladder/): LiCoO2 r007's cutoffFactor 8.5 vs 17 read exactly 0
    //! and certified 8.5; Li bcc's 8 vs 16 read 3.7e-9 (both reach 16), with the rung everywhere 3.6e-8 (16 vs 32), with none 4.7e-6 (8 vs 16).
    static constexpr double kCoincident=1e-9;
    //! THROWS when \a r's two balls coincide (or are out of order): an empty certificate is never a reading (controller ruling 2026-12-11).
    static void RequireDistinct(const BallReading& r);
    static_assert(kMargin>1.0 && kMargin<=2.0, "the controller's cap: a probe never more than one doubling past the measured need");

    //! True when a ball read \a est (its tail estimate) over \a target climbs at this D (B1), false when it doubles as before.
    static bool Climbs(double est, double target) {return est>kClimbOver*target;}
    //! True when \a d is at roundoff on a Hartree term of magnitude \a scale.
    static bool AtRoundoff(double d, double scale) {return d<=kRoundoff*std::max(scale, 1.0);}

    //! The next ball to probe, and why.
    struct Proposal
    {
        double c=0.0;                   //!< the ball (cutoffFactor) to read next, rounded UP to a quarter
        std::optional<BallTail> model;  //!< the decay model it came from (none: no rate yet, so the step doubles)
        double need=0.0;                //!< the model's Need(target) (0 without a model)
        std::string why;
    };
    //! \brief The next probe from \a readings taken at this D (in the order read), above \a lastOver (the largest ball read OVER), against
    //! \a target; \a scale is the Hartree term's magnitude (roundoff).  With a rate from the two latest readings above roundoff: kMargin x
    //! the predicted need, clamped to [kMinStep x lastOver, 2 x lastOver] and never past 2 x the need.  Without one: 2 x lastOver.
    static Proposal Next(const std::vector<BallReading>& readings, double lastOver, double target, double scale);

    //! One probe of the climb, as read.
    struct Probe
    {
        BallReading reading;
        double tailEstimate=0.0;   //!< the tail beyond reading.c1 (the reading itself at roundoff or with no rate)
        bool   roundoff=false;
        double rate=0.0;           //!< the rate measured so far at this D (0: none)
        bool   meets=false;
        std::string why;           //!< why this ball was probed
    };
    //! \brief Reads ball \a c against the nearest reference ball above it, building what it needs, at the round's D; nothing when the
    //! audit RSS policy REFUSED a reference it needed (the reader keeps the refusal for its report).
    using Reader=std::function<std::optional<BallReading>(double c)>;
    //! The climb's outcome: the ball the run re-converges at, and how it was chosen.
    struct Result
    {
        double next=0.0;                //!< the ball (cutoffFactor) the run re-converges at
        bool   settled=false;           //!< a probe MET the target at this D (a reference read it)
        bool   refused=false;           //!< a reference was refused on resources: \c next is the proposal, UNCERTIFIED
        std::optional<BallTail> model;  //!< the rate \c next was predicted from (none: no rate yet, so \c next doubled)
        double predictedTail=0.0;       //!< model->Tail(next) when \c refused with a model (an estimate, not a reading)
        double lastOver=0.0;            //!< the largest ball read OVER at this D
        double lastOverMiss=0.0;        //!< its tail estimate: the miss \c next replaces
        std::vector<Probe> probes;
        std::string why;                //!< why \c next
    };
    //! \brief THE CLIMB AT ONE D: from the round's \a first reading (tail estimate \a firstEstimate, over \a target by more than kClimbOver),
    //! probe Next() through \a read up to kMaxProbes times; stop at the first probe that meets.  \a onProbe sees each probe as it is read (the
    //! console trace, in run order).  Out of probes: \c next is the next proposal.
    //! REFUSED (controller ruling 2026-12-05, LiCoO2 on the 14 GB box): a reference the climb needs does not fit, so the probe cannot be
    //! read; the run does NOT stay at the last ball read over.  It re-converges at the PROPOSAL, chosen by the rate measured on this run and
    //! reported UNCERTIFIED with its predicted tail beside the miss it replaced -- a predicted 1.9e-7 beats a measured 2.4x miss (priority 1);
    //! a later round's confirming reference, when it fits, certifies the ball as usual.  With no rate yet the proposal is the doubling.
    static Result Climb(const BallReading& first, double firstEstimate, const Reader& read, double target, double scale,
                        const std::function<void(const Probe&)>& onProbe={});
};

} // namespace qchem
