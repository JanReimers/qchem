// File: BeckeClimb.C  The Becke XC mesh's ONE-ROUND CLIMB: the nested ladder walked to SETTLED at one fixed density.
//! \file Mesh/BeckeClimb.C
//! \brief The Becke XC mesh's ONE-ROUND CLIMB: the nested ladder walked to SETTLED at one fixed density.
//! \ingroup qcMesh
//
// WHY A CLIMB AT FIXED D (lane B, 2026-11-07; OpenWork "Size every mesh from the seed density").  The geometry pilot judges the Becke mesh
// against the next rung up on each axis and, until now, RE-CONVERGED the SCF after every raise: MnO at eps 1e-5 from the smallest rung is
// 7 raises, so 7 re-convergences.  The seed test (doc/Records/SeedTestReport.md) shows a rung picked at a decent D is the rung the
// converged D picks (5 of 5 systems), and its addendum replays this very rule on banked matrices at one fixed D: 6 of 6 climbs stop on a
// rung that meets eps (4 at the fixed reference's pick, 2 one rung finer).  So the pilot climbs here at the D it has, re-converges ONCE,
// and confirms with one more audit (this function again, with maxRaises 1).  Settings change only at an SCF boundary (pin 31 catch 2).
//
// THE THREE PARTS, kept apart (CLAUDE.md, rigorous vs empirical):
//  - RIGOROUS: none.  The XC mesh has no error bound; every number here is MEASURED (a rung against the rung above, at one D).
//  - THE MODEL: the geometric tail, \c BeckeTailEstimate.  It assumes the rung differences fall geometrically, so a rung's own error is the
//    whole tail d/(1 - r).  It is a shape, not a calibrated constant; where the shape fails (r >= 1) it falls back to d and the next rung
//    measures again.
//  - THE STOPPING RULE: both axes' estimates <= target at the same rung (\c ClimbBeckeLadder).  Never one axis alone: an axis's difference
//    cannot see the other axis's error (LiF nR 30: angular d 1.1e-6 against a true 1.8e-3, which the radial axis's d 1.4e-3 catches).
//    And the ANGULAR axis never settles on a difference without a converging ratio: it looks one rung past (\c BeckeLookAheadEstimate).  Its
//    rungs switch rule families (GL, Lebedev, site-adapted), so two neighbours can agree by accident: NaF under PBE read L47 against L53
//    1.45e-5, under a 2e-5 target, while L47 sat 31 uHa from the L65 answer (lane S 2026-12-03, a tier escape).  The radial axis is one
//    family (MHL counts) whose differences fall smoothly (measured, \c BeckeLadderCalibration), so it keeps the single-difference rule.
//  The calibrated part (where the climb STARTS, \c BeckeEntryRung's \c BeckeLadderCalibration) lives in qchem.Mesh.XCPolicy, and changes
//  only how many rungs the climb walks, never where it stops.
export module qchem.Mesh.BeckeClimb;
import std.compat;
export import qchem.Mesh.XCPolicy;   // MeshParams, BeckeLadderCalibration, BeckeAngularRungAbove / BeckeRadialRungAbove
export import qchem.Outcome;         // BeckeAngularRuleQuery: a site without the rule is a legitimate answer
import qchem.Mesh.Recipe;   // MeshParams and the mesh kinds (V-MESH-FACTORY step 5: qchem.Mesh no longer re-exports it)

export namespace qchem::qcMesh
{

//! \brief \a num / \a den for two differences (both >= 0) as a step reports it: infinite over a zero \a den, and 0 for 0/0, two rungs that saw no
//! change.  The floor matters although the branch excludes 0: the optimizer divides first and discards after, and a discarded 0/0 still trips
//! the NaN trap (doc/Records/FPTrap.md).
inline double BeckeRatio(double num, double den)
{
    if (den>0.0) return num/std::max(den, std::numeric_limits<double>::min());
    return num>0.0 ? std::numeric_limits<double>::infinity() : 0.0;
}

//! \brief THE MODEL: a rung's own error from its difference to the rung above, \a d, and the axis's previous difference \a dBelow.  If the
//! differences fall geometrically with ratio r = d/dBelow < 1, the rung's error is the whole tail d/(1 - r).  No \a dBelow (the axis's first
//! measurement), or r >= 1 (not converging), gives d itself: the next rung measures again.  TWO KNOWN PROPERTIES (unit-tested, kept as the
//! pilot has them; doc/Records/SeedTestReport.md addendum):
//!  - without a ratio, d UNDER-reads a geometric tail by (1 - r) -- bounded by 1/(1 - r), and 6 of 6 banked climbs still met eps;
//!  - \a dBelow may come from a rung where the OTHER axis differs, so an unchanged difference reads r ~ 1 and the estimate explodes: an extra
//!    raise (a cost), never an early stop (LiF nR 60 GL 47: d 2.9e-5, estimate 5.0e-4).
//! A same-axis-only ratio with the calibrated factor as fallback was tried and FAILS on NaF (OpenWork, the seed row); the angular axis now
//! MEASURES its ratio one rung past instead (\c BeckeLookAheadEstimate).
inline double BeckeTailEstimate(double d, std::optional<double> dBelow)
{
    const double below=dBelow.value_or(0.0);   // read once: the unset optional's bytes used to reach the division the optimizer moved up
    if (d<below) return d/(1.0-BeckeRatio(d, below));
    return d;
}

//! \brief THE MODEL LOOKING ONE RUNG PAST: a rung's error from its difference to the rung above and the next difference up.
//!
//! Let \f$e_0, e_1, e_2, \dots\f$ be the errors of the rung, the rung above, the one past it, ..., and \f$d_1 = |e_0 - e_1|\f$,
//! \f$d_2 = |e_1 - e_2|\f$ the two measured differences.  On a GEOMETRIC tail, \f$d_{k+1} = r\,d_k\f$ with \f$r = d_2/d_1 < 1\f$, so
//! \f[ e_1 = \sum_{k\ge 2} d_k = \frac{d_2}{1-r}, \qquad e_0 = d_1 + e_1 = d_1 + \frac{d_2}{1-r} = \frac{d_1}{1-r}. \f]
//! (Not \f$d_1 + d_2\,r/(1-r)\f$: that is \f$d_1 + d_2 + e_2\f$ less \f$d_2\f$.)  \f$r \ge 1\f$ is no geometric tail at all -- a plateau
//! then a jump, as NaF's F under PBE reads between L47, L53 and L65 -- so the estimate is \f$+\infty\f$ and the axis is raised.
//! WHAT IT IS NOT: a bound.  It is exact on a geometric tail; on any other it can UNDER-read (a later jump the two differences cannot see).
//! It only closes the case a single difference cannot: \f$d_1\f$ alone is a lower bound on \f$e_0\f$ whatever the tail, since the rung
//! above is not exact.  No calibrated factor: \f$r\f$ is measured.  \c ClimbBeckeLadder reports \f$d_1\f$, \f$d_2\f$, \f$r\f$ and this.
inline double BeckeLookAheadEstimate(double d1, double d2)
{
    if (d2<d1) return d1/(1.0-BeckeRatio(d2, d1));
    return std::numeric_limits<double>::infinity();
}

//! \brief THE MODEL ALONG A CHAIN OF LOOKS PAST: a rung's error from its difference to the rung above, \f$d_1\f$, and the differences further
//! up, \f$d_2, d_3, \dots\f$ (\a d, in order).  The error telescopes, \f$e_0 = d_1 + d_2 + \dots + d_k + e_k\f$, and the first converging ratio
//! \f$r = d_{k+1}/d_k < 1\f$ closes it with the geometric tail \f$e_{k-1} = d_k/(1-r)\f$:
//! \f[ e_0 = \sum_{i<k} d_i + \frac{d_k}{1 - d_{k+1}/d_k}. \f]
//! For \f$k = 1\f$ this is \c BeckeLookAheadEstimate.  WHY A CHAIN (lane A 2026-12-08, OpenWork §3A): the angular ladder switches rule
//! FAMILIES (Lebedev L35 -> GL L41 on NaF), and a difference across the switch is not the same tail as the one below it, so r >= 1 there says
//! "not geometric YET", not "divergent".  NaF LDA eps 1e-5: \f$d_1\f$ 1.85e-6, \f$d_2\f$ 2.54e-6 (r 1.37) -- the measured part alone is 4.4e-6,
//! a fifth of the 2e-5 target, and was raised.  A plateau then a jump (NaF PBE: 1.45e-5 then 1.49e-5) has a measured part OVER the target
//! and is raised as before: that decision is \c ClimbBeckeLadder's, which looks further only while \f$\sum d_i\f$ meets the target.
//! Returns \f$+\infty\f$ when no ratio in \a d converges (the chain is OPEN).  No calibrated factor: every \f$d_i\f$ is measured.
inline double BeckeChainEstimate(const std::vector<double>& d)
{
    double measured=0.0;
    for (size_t k=0;k+1<d.size();++k)
    {
        if (d[k+1]<d[k]) return measured+d[k]/(1.0-BeckeRatio(d[k+1], d[k]));
        measured+=d[k];
    }
    return std::numeric_limits<double>::infinity();
}

//! \brief Can the mesh be built at this angular degree?  The site-adapted (invariant) builder's answer per site (\c MeshMaker::AngularRuleOn);
//! an empty query means every degree can (a plain mesh).
using BeckeAngularRuleQuery = std::function<Outcome<int, AngularRuleMissing>(int degree)>;

//! \brief One measured difference between two rungs, and the ROUNDOFF of the sums it differences (the producer's estimate; 0 = not stated).
//!
//! A difference at its own roundoff is noise: a ratio of two such numbers says nothing about the tail (boron, a spherical atom, read
//! angular differences of 6e-14..1.3e-13 with r = 1.4..3.2, and the look-ahead raised it L29 -> L53 to the pilot's round cap on them;
//! lane S 2026-12-03).  The producer knows the sums; the climb only compares.  Implicit from a bare double, which states no roundoff.
struct BeckeRungDifference
{
    double delivered=0.0;   //!< the measured difference (max|ΔH_xc| or |ΔE_xc|)
    double roundoff=0.0;    //!< its roundoff: a difference at or below it measured nothing
    BeckeRungDifference(double d, double r=0.0) : delivered(d), roundoff(r) {}   // NOLINT: implicit, a bare difference states no roundoff
    bool AtRoundoff() const {return delivered<=roundoff;}
};

//! \brief RIGOROUS (statistical) roundoff of a mesh sum: an N-term floating-point sum of terms of size \a scale carries an error that
//! grows as \f$\sqrt{N}\,u\,\mathrm{scale}\f$ for independent rounding errors (Higham, Accuracy and Stability, §2.8; the worst case is
//! \f$N u\f$), u the unit roundoff (taken as machine epsilon, 2u: conservative).  A difference of two such sums carries the sum of their two roundoffs.  \a nPoints may be an upper
//! bound: an over-estimate only calls more of the noise noise.
inline double MeshSumRoundoff(double nPoints, double scale)
{
    return std::sqrt(std::max(nPoints, 1.0))*std::numeric_limits<double>::epsilon()*std::fabs(scale);
}

//! \brief max|H_xc(a) - H_xc(b)| at ONE fixed density, for two meshes, in the normalised basis (pin 31's matrix-element measure).  The
//! caller samples and CACHES: each climb step's reference becomes the next step's rung, so a mesh is sampled once.
using BeckeRungDistance = std::function<BeckeRungDifference(const MeshParams& a, const MeshParams& b)>;

//! One audit of the climb: \a rung against \a reference, one rung up on \a axis.
struct BeckeClimbStep
{
    MeshParams  rung;
    std::string axis;            //!< "angular" or "radial"
    MeshParams  reference;       //!< the rung above on that axis
    double      delivered=0.0;   //!< max|ΔH_xc| between the two (measured)
    double      tailEstimate=0.0;//!< \c BeckeTailEstimate of it (the model), or \c BeckeLookAheadEstimate when the axis looked one rung past
    bool        over=false;      //!< the estimate is above the target
    std::optional<MeshParams> beyond;   //!< the angular look-ahead: the rung past \c reference, measured against it (none: no look-ahead)
    double      beyondDelivered=0.0;    //!< d2: max|ΔH_xc| between \c reference and \c beyond
    //! One more rung past \c beyond: the look past CONTINUED because no ratio so far converged and the measured differences still met the
    //! target (\c BeckeChainEstimate; a rule-family switch, NaF L35 -> GL L41).  In order: \c further[0] is \c beyond against the rung past it.
    struct LookPast {MeshParams rung; double delivered=0.0; bool atRoundoff=false;};
    std::vector<LookPast> further;
    //! The chain is OPEN where no rung further exists (the ladder's end, or a site without the rule) with its measured sum under the
    //! target: the axis ends here unaudited (\c BeckeClimbResult::End::AxisEnd), not raised (controller ruling (A), 2026-12-11).
    bool        openAtEnd=false;
    double      measuredSum=0.0;        //!< \c openAtEnd: d1 + d2 + ... (a LOWER bound on the rung's error)
    double      ratio=0.0;              //!< r = d2/d1 when the axis looked one rung past (\c BeckeLookAheadEstimate), or the ratio a \c carried step
                                        //!< re-formed with this round's d1; else 0
    bool        beyondAtRoundoff=false; //!< d2 is at its roundoff: the look past saw no change, so the estimate is d1 + d2 (no ratio formed);
                                        //!< likewise the last of \c further at ITS roundoff: the estimate is the sum of the chain
    double      below=0.0;              //!< the axis's previous difference at a lower rung that \c BeckeTailEstimate used (r = d/below), 0 = none
    bool        carried=false;          //!< the ratio's OTHER difference (\c below, or \c beyond's d2) is the PREVIOUS round's, at its D, on this same
                                        //!< rung pair; \c ratio is then the ratio this round formed with its own d1 (nothing of it re-measured)
};

//! Where and why the climb stopped.
struct BeckeClimbResult
{
    enum class End
    {
        Settled,    //!< both axes meet the target at \c mesh
        AxisEnd,    //!< nothing measured is over, but an axis has no rung above \c mesh, so it is unaudited (\c why names it): not settled, said so
        RaiseCap    //!< \c maxRaises reached: \c mesh is the last raise, NOT audited at this D (a confirming round's single raise)
    };
    MeshParams                  mesh;      //!< the rung the climb stopped at
    std::vector<BeckeClimbStep> steps;     //!< every audit, in order
    int                         raises=0;  //!< rungs climbed
    End                         end=End::Settled;
    std::string                 why;       //!< AxisEnd: the axis that ran out
    std::optional<AngularRuleMissing> missingRule;   //!< AxisEnd on a site without the angular rule: the builder's account (site, degree, why)
};

//! \brief THE PILOT'S RULE for a Becke XC mesh: ONE rule, read by every facade (controller 2026-11-24, D-BECKE-ENERGY-AUDIT; user: "What
//! should not depend on the structure: the decision of when to climb").  Whenever a pilot judges a converged D on a Becke XC mesh -- whatever
//! the run consumes (energy or matrix elements), whatever the functional -- an UNSTATED mesh is the pilot's to size, so it CLIMBS; a STATED
//! mesh is the user's, so it is AUDITED and reported, never raised (pin 31 rule 3).  The two facades once wrote this twice and drifted: the
//! solid judged its mesh only on a geometry run (or a GGA), so an LDA energy run kept the default (40, 29) whatever eps said.
enum class BeckePilotRole { Climb, Audit };
constexpr BeckePilotRole BeckePilotRoleOf(bool meshStated) {return meshStated ? BeckePilotRole::Audit : BeckePilotRole::Climb;}
//! \brief The \c maxRaises a pilot hands \c ClimbBeckeLadder: round 0 of a climb walks the ladder to settled (0 = no cap); a confirming
//! round, at the re-converged D, raises at most once; an audit measures (1, and its raise is never applied).
constexpr int BeckePilotMaxRaises(BeckePilotRole role, int round) {return (role==BeckePilotRole::Audit || round>0) ? 1 : 0;}

//! \brief THE STOPPING RULE: climb from \a start until both axes' tail estimates meet \a target at one rung.  Each step audits the rung
//! against the rung above on EACH axis (\c BeckeAngularRungAbove, \c BeckeRadialRungAbove), and raises the axis further over.  An axis's
//! estimate uses its own previous difference only when that was measured at a DIFFERENT rung (a re-measure of the same rung has no ratio:
//! d/d ~ 1 made the estimate blow up, NaF geometry 2026-11-02).  This is the pilot's rule (\c SolidCalculation::CalibrateRasters) as it was,
//! lifted out so it can climb at one D and be tested on its own.  THE ANGULAR AXIS does not settle on a difference without a converging ratio
//! (none measured below, or r >= 1): it measures the rung above against the one past it and takes \c BeckeLookAheadEstimate.  A degree
//! \a ruleOn says the mesh cannot be built at (a site with no invariant rule there) ends the angular axis, unaudited: AxisEnd, never Settled,
//! with \c missingRule saying which site.  Every rung pair is measured at most once (a look-ahead's pair is the next raise's audit). A
//! look-past difference at its roundoff (\c BeckeRungDifference::AtRoundoff) saw no change, so no ratio is formed: the estimate is d1 + d2.
//! A look past whose ratio does not converge (r >= 1) LOOKS FURTHER while the measured differences still meet the target
//! (\c BeckeChainEstimate, \c BeckeClimbStep::further): across a rule-family switch r >= 1 is not a divergent tail.  Their sum over the target
//! raises the axis as before.  No rung further (the ladder's end, a site without the rule) with the sum still under the target ENDS the axis
//! there, unaudited (AxisEnd, \c BeckeClimbStep::openAtEnd): a raise could not certify either (controller ruling (A), 2026-12-11; LiCoO2).
//! A CONFIRMING ROUND CARRIES THE RATIO (lane S 2026-12-04): \a carried is the previous round's steps, at that round's D.  When the angular
//! axis has no converging ratio of its own and a carried step audited the SAME rung pair with one (its difference below, or its look past),
//! that other difference is kept and the ratio re-formed with THIS round's d1: the D moved by one re-convergence, the tail above a rung is
//! the mesh's.  If the new d1 left it (the re-formed r >= 1) the axis looks past as before.  So a site with no invariant rung past the
//! settled one (MnO's 12-op site at L53) is confirmed on the ratio round 0 measured, and a look-ahead reference is not built twice.
//! \param start  the rung to begin at.
//! \param target  what both axes' estimates must meet (Ha).
//! \param cal  the ladder's calibration.
//! \param distance  measures the difference between two rungs at the D being judged.
//! \param ruleOn  says whether the mesh can be built at a degree; empty = always.
//! \param carried  the previous round's steps; empty = none.
//! \param maxRaises  0 = no cap (the ladder's ends bound it: 7 degrees + 5 counts above the bottom).  1 = the pilot's CONFIRMING audit after
//!                   its one re-convergence: measure, and if over, raise once and stop (\c RaiseCap).  THROWS when negative.
BeckeClimbResult ClimbBeckeLadder(const MeshParams& start, double target, const BeckeLadderCalibration& cal,
                                  const BeckeRungDistance& distance, int maxRaises, const BeckeAngularRuleQuery& ruleOn={},
                                  const std::vector<BeckeClimbStep>& carried={});

} // namespace qchem::qcMesh
