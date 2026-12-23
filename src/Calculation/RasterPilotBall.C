// File: Calculation/RasterPilotBall.C  The raster pilot's density-ball CLIMB at a fixed D (lane B, 2026-12-04; OpenWork "The ball-first
//! \file Calculation/RasterPilotBall.C
//! \brief The raster pilot's density-ball CLIMB at a fixed D (lane B, 2026-12-04; OpenWork "The ball-first Hartree raster on LiCoO2: bank
//! the saving"; design side-session-notes/.../laneB-ball-policy-DESIGN.md, controller-ruled B1 + B2).
//! \ingroup qchem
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
// V-PILOT-CLIMB step 4 (lane S 2026-12-12): the climb's LOOP, its exponential tail and its proposal are qchem.Climb's (the MeasuredRate
// model, the one engine every pilot shares); what stays here is the ball's: its named calibrations (now handed to the engine as its
// ClimbRules), its policy predicates, and its client.
export module qchem.RasterPilotBall;
import std.compat;
export import qchem.Climb;   // ClimbRules, ClimbClient, RateTail, the MeasuredRate model

export namespace qchem
{

//! One reading of the density ball at a fixed D: the Hartree term's distance between the balls \a c1 < \a c2, as the pilot measures it
//! (max|dH| for a run that consumes H, |dE| otherwise).  Each ball is the EFFECTIVE one, in cutoffFactor units: the finest cutoff the
//! density reaches over alpha_max (controller ruling 2026-12-11, lane B, option A).  Below the raster ladder's rung gate a completion level at
//! relCutoffSafety x the ball (2x) carries the density's top |G| layer, so cutoffFactor 8 reaches 16 -- the same as cutoffFactor 16, which has
//! no such level.  The climb reads, models and proposes in this coordinate; the policy layer maps a proposal back to a cutoffFactor.
struct BallReading
{
    double c1=0.0;   //!< the (effective) ball being judged
    double c2=0.0;   //!< the (effective) reference ball above it
    double d =0.0;   //!< |X(c1) - X(c2)|
};

//! \brief The ball's TAIL MODEL is qchem.Climb's \c RateTail, T(C) = A e^{-b C}: what the Hartree term still lacks at ball C (an ESTIMATE).
//! DERIVATION.  The ball keeps G with G^2/2 <= C alpha_max.  A Gaussian pair density of exponent p has |rho(G)|^2 ~ e^{-G^2/(2p)}, so the
//! Hartree energy beyond the ball (the 4 pi |rho(G)|^2 / G^2 sum) falls as e^{-C alpha_max / p}: exponential in C at a rate set by the pairs
//! that still carry weight at the ball's edge.  The RIGOROUS rate is the tightest pair's (p = 2 alpha_max: b = 1/2), and it is 7x too slow to
//! steer by: the tight pairs carry little weight (MEASURED b, per unit C, from two readings: LiCoO2 3.45, r004 3.05, Mn2 3.1, the Mn atom
//! 3.4, the O2 box 1.63).  So b is MEASURED on the run, never assumed.

//! The climb's rules and their NAMED CALIBRATIONS (each with its record), handed to the engine as \c Rules.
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
    //! margin covers a rate read across a coarser annulus than the next.  The controller's cap bounds it: never more than ONE DOUBLING past the
    //! measured need (kMargin <= 2, asserted below; the engine throws outside (1, 2]).
    static constexpr double kMargin=1.25;
    //! The smallest step a probe takes past the last ball read OVER (a probe at the same ball would re-read it).
    static constexpr double kMinStep=1.2;
    //! A probe is rounded UP to a quarter of a cutoffFactor: the ball a deck could state.
    static constexpr double kQuantum=0.25;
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
    //! The roundoff of a reading on a Hartree term of magnitude \a scale (a reading at or under it is noise).
    static double Roundoff(double scale) {return kRoundoff*std::max(scale, 1.0);}
    static bool AtRoundoff(double d, double scale) {return d<=Roundoff(scale);}
    //! \brief The engine's rules for the ball's climb at one D: the MeasuredRate calibrations above, and a raise budget of kMaxProbes probes
    //! (+1: out of probes, the climb stops on the next proposal, unread -- \c ClimbResult::End::RaiseCap).
    static ClimbRules Rules(double target)
    {
        return ClimbRules{.target=target, .maxRaises=kMaxProbes+1, .rateMargin=kMargin, .rateMinStep=kMinStep, .rateQuantum=kQuantum};
    }
};

//! \brief THE BALL'S CLIMB CLIENT: one MeasuredRate axis, the effective ball.  The pilot hands it three doors on its own references:
//! \a realize (the effective ball a proposal's cutoffFactor reaches), \a reference (the effective ball a probe is read against: the nearest
//! built larger one, else twice it), and \a read (the distance between two effective balls, building both on one set of rasters; nothing
//! when the audit RSS policy refused a reference, which the pilot keeps for its report).  The engine's refusal rule for a MeasuredRate axis
//! is the ball's (controller ruling 2026-12-05): re-converge at the proposal, UNCERTIFIED.
class BallClimbClient : public ClimbClient
{
public:
    using Realize_=std::function<double(double e)>;
    using Reference_=std::function<double(double e)>;
    using Read_=std::function<std::optional<double>(double e1, double e2)>;
    BallClimbClient(Realize_ realize, Reference_ reference, Read_ read, double scale)
        : itsRealize(std::move(realize)), itsReference(std::move(reference)), itsRead(std::move(read)), itsRoundoff(BallClimb::Roundoff(scale)) {}
    const std::vector<ClimbAxis>& Axes() const override {return itsAxes;}
    Outcome<ClimbPoint, ClimbRungMissing> Above(const ClimbPoint& at, size_t) override
    {
        return Outcome<ClimbPoint, ClimbRungMissing>::Ok(ClimbPoint{itsReference(at[0])});
    }
    ClimbPoint Realize(const ClimbPoint& proposal, size_t) override {return ClimbPoint{itsRealize(proposal[0])};}
    //! Exact: two different effective balls are two points (the coincidence test is \c BallClimb::RequireDistinct's, in \c Distance).
    std::string Identity(const ClimbPoint& p) const override {std::ostringstream os; os<<std::setprecision(17)<<p[0]; return os.str();}
    std::string Name(const ClimbPoint& p) const override {std::ostringstream os; os<<"effective ball "<<p[0]; return os.str();}
    Outcome<ClimbDifference, ClimbRefusal> Distance(const ClimbPoint& a, const ClimbPoint& b) override
    {
        BallClimb::RequireDistinct({a[0], b[0], 0.0});
        const std::optional<double> d=itsRead(a[0], b[0]);
        if (!d) return Outcome<ClimbDifference, ClimbRefusal>::Fail({"a density-ball reference was refused on resources"});
        return Outcome<ClimbDifference, ClimbRefusal>::Ok(ClimbDifference(*d, itsRoundoff));
    }
    //! The seed a round's own pair gives: \a first read, estimated \a estimate by the round (THROWS on an empty pair).
    ClimbSeed Seed(const BallReading& first, double estimate) const
    {
        BallClimb::RequireDistinct(first);
        return ClimbSeed{0, {first.c2}, ClimbDifference(first.d, itsRoundoff), estimate};
    }
private:
    Realize_   itsRealize;
    Reference_ itsReference;
    Read_      itsRead;
    double     itsRoundoff;
    std::vector<ClimbAxis> itsAxes{{"density ball", ClimbTailModel::MeasuredRate, false}};
};

} // namespace qchem
