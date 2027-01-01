// File: Calculation/BeckeMeshClimb.C  The Becke XC mesh's CLIMB at one fixed density: qchem.Climb's client for the Becke ladder, shared by
//! \file Calculation/BeckeMeshClimb.C
//! \brief The Becke XC mesh's CLIMB at one fixed density: qchem.Climb's client for the Becke ladder, shared by the solid's and the
//! molecule's pilots (V-PILOT-CLIMB step 2; it replaces qcMesh::ClimbBeckeLadder, whose loop the engine now runs).
//! \ingroup qchem
// the solid's and the molecule's pilots (V-PILOT-CLIMB step 2; it replaces qcMesh::ClimbBeckeLadder, whose loop the engine now runs).
//
// WHY A CLIMB AT FIXED D (lane B, 2026-11-07; OpenWork "Size every mesh from the seed density").  The pilot judges the Becke mesh against the
// next rung up on each axis and, until then, RE-CONVERGED the SCF after every raise: MnO at eps 1e-5 from the smallest rung is 7 raises, so 7
// re-convergences.  The seed test (doc/Records/SeedTestReport.md) shows a rung picked at a decent D is the rung the converged D picks (5 of 5
// systems), and its addendum replays this very rule on banked matrices at one fixed D: 6 of 6 climbs stop on a rung that meets eps.  So the
// pilot climbs at the D it has, re-converges ONCE, and confirms with one more audit.  Settings change only at an SCF boundary (pin 31 catch 2).
//
// THE TWO AXES (the engine's rules, qchem.Climb, with these choices):
//  - ANGULAR: \c ClimbTailModel::ChainLookPast.  Its rungs switch rule families (GL, Lebedev, site-adapted), so two neighbours can agree by
//    accident: NaF under PBE read L47 against L53 1.45e-5, under a 2e-5 target, while L47 sat 31 uHa from the L65 answer (lane S 2026-12-03, a
//    tier escape).  It never settles on a difference without a converging ratio; it carries a previous round's ratio; and an open chain at the
//    ladder's end under the target ENDS it unaudited (controller ruling (A), 2026-12-11, LiCoO2).
//  - RADIAL: \c ClimbTailModel::SingleDifference: one family (MHL counts) whose differences fall smoothly (\c BeckeLadderCalibration).
//  - JUDGED ON THE SUM (\c kBeckeJudge): the radial axis is read first, and the angular axis must fit in what it leaves of the target.
//  - JOINT stop: both axes at one rung.  Never one axis alone: an axis's difference cannot see the other axis's error (LiF nR 30: angular d
//    1.1e-6 against a true 1.8e-3, which the radial axis's d 1.4e-3 catches).
// The calibrated part (where the climb STARTS, \c BeckeEntryRung's \c BeckeLadderCalibration) lives in qchem.Mesh.XCPolicy, and changes only
// how many rungs the climb walks, never where it stops.
export module qchem.BeckeMeshClimb;
import std.compat;
export import qchem.Climb;               // ClimbResult, ClimbStep, ClimbDifference, ClimbRefusal
export import qchem.Mesh.XCPolicy;       // MeshParams, BeckeLadderCalibration, AngularRuleMissing
import qchem.Mesh.Recipe;                // MeshParams and the mesh kinds
import qchem.Reporting;                  // report::json: a step's record

export namespace qchem
{

//! \brief THE PILOT'S RULE for a Becke XC mesh: ONE rule, read by every facade (controller 2026-11-24, D-BECKE-ENERGY-AUDIT; user: "What
//! should not depend on the structure: the decision of when to climb").  Whenever a pilot judges a converged D on a Becke XC mesh -- whatever
//! the run consumes (energy or matrix elements), whatever the functional -- an UNSTATED mesh is the pilot's to size, so it CLIMBS; a STATED
//! mesh is the user's, so it is AUDITED and reported, never raised (pin 31 rule 3).  The two facades once wrote this twice and drifted: the
//! solid judged its mesh only on a geometry run (or a GGA), so an LDA energy run kept the default (40, 29) whatever eps said.
enum class BeckePilotRole { Climb, Audit };
constexpr BeckePilotRole BeckePilotRoleOf(bool meshStated) {return meshStated ? BeckePilotRole::Audit : BeckePilotRole::Climb;}
//! \brief The raise budget a pilot round hands the climb: round 0 of a climb walks the ladder to settled (0 = no cap); a confirming round,
//! at the re-converged D, raises at most once; an audit measures (1, and its raise is never applied).
constexpr int BeckePilotMaxRaises(BeckePilotRole role, int round) {return (role==BeckePilotRole::Audit || round>0) ? 1 : 0;}

//! \brief THE EARLY BOUND's verdict for the Becke angular axis (user ruling 2026-12-13, "Allow it (Recommended)": stop looking past
//! when the measured sum + the rungs left x the largest measured difference stays under the target).  The verdict a satisfied bound
//! gives: SETTLED (user ruling 2026-12-13, "Settled by the bound (Recommended)"): the bound is the audit, its assumption -- no unmeasured
//! rung jumps by more than the largest measured difference -- named in the step and in the QuadratureMeshSettledByBound policy row.
inline constexpr ClimbRules::EarlyBound kBeckeEarlyBound=ClimbRules::EarlyBound::Settles;

//! \brief THE SUM RULE for the Becke mesh (user ruling 2027-01-01, "Yes, build it"): the radial and the angular error TOGETHER meet the target.
//! Judging each axis alone let a settled mesh be off by up to twice the target.  MEASURED on 22 systems at the default target (one climb each,
//! doc/Records/GridSearchCost.md section 11): over the target 3 -> 2, the worst 1.26 x -> 1.03 x, the final mesh x1.07, the climb x1.18.
inline constexpr ClimbRules::Judge kBeckeJudge=ClimbRules::Judge::Sum;

//! \brief Can the mesh be built at this angular degree?  The site-adapted (invariant) builder's answer per site (\c MeshMaker::AngularRuleOn);
//! an empty query means every degree can (a plain mesh).
using BeckeAngularRuleQuery = std::function<Outcome<int, qcMesh::AngularRuleMissing>(int degree)>;

//! \brief Can the machine afford a rung's REFERENCE?  The reason it cannot (none: it can).  A reference only buys a CERTIFICATE, so the pilot
//! judges it on the footprint ESTIMATE against the fixed room (controller ruling 2026-12-12: never risk swapping or an OOM for a certificate;
//! the run's own refusal keeps the band's low end).  An unaffordable rung is one more reason a rung is MISSING, beside a site without the
//! rule: the audit rung ends its axis unaudited, a look past ends the chain OPEN (rule (A)) -- WARN AND RUN, the run fits where it is.
using BeckeRungAffordable = std::function<std::optional<std::string>(const qcMesh::MeshParams&)>;

//! \brief The distance between two Becke meshes at ONE fixed density (max|ΔH_xc| in the normalised basis, or |ΔE_xc|), with its roundoff;
//! or the audit RSS policy's refusal of a reference the climb needs (the pilot keeps its full account).  The caller samples and CACHES:
//! each step's reference becomes the next step's rung, so a mesh is sampled once.
using BeckeMeshDistance = std::function<Outcome<ClimbDifference, ClimbRefusal>(const qcMesh::MeshParams& a, const qcMesh::MeshParams& b)>;

//! \brief One climb of the Becke mesh: the engine's record, and every mesh its points name.  A point is {angular code, radial count}; the
//! angular code is degree x 16 + the rule family, so it is the same in every round.
struct BeckeMeshClimb
{
    ClimbResult result;
    std::map<ClimbPoint, qcMesh::MeshParams> meshes;          //!< every point the climb (and the round before it) handed out, keyed by value
    std::optional<qcMesh::AngularRuleMissing> missingRule;    //!< AxisEnd on a site without the angular rule: the builder's account
    std::optional<std::string> unaffordable;                  //!< AxisEnd on a rung whose reference the machine cannot afford: why
    const qcMesh::MeshParams& Mesh(const ClimbPoint& p) const;
    //! The mesh the climb stopped at.
    const qcMesh::MeshParams& Stop() const {return Mesh(result.point);}

    //! \name WHAT EVERY BECKE PILOT REPORTS OF A STEP (OOD-SOLID V-FACADE-HOIST (5), lane B 2026-12-19): the molecule's and the solid's pilot
    //! wrote these line for line; a kind adds only its own keys (the solid's term and max|ΔH_xc|).  \a name spells a mesh (the molecule's
    //! \c MeshName, the solid's \c BeckeName).
    //!@{
    using MeshNamer = std::function<std::string(const qcMesh::MeshParams&)>;
    //! The step's json record: axis, delivered, tail estimate, mesh, reference, over; a look-past's d1/d2/r and further rungs; a carried
    //! ratio; an open chain's measured sum; and the engine's one step schema (\c ClimbStepRecord) as `climb`.
    report::json StepRecord(const ClimbStep& step, const MeshNamer& name) const;
    //! The console's account of a step's look-past or carried ratio, " [...]" (empty for a plain difference), in the stream format the
    //! pilot set (scientific, 3 digits).
    std::string StepBracket(const ClimbStep& step, const MeshNamer& name) const;
    //! POLICY QuadratureMeshSettledByBound (user ruling 2026-12-13): every step that settles on the early bound files it, with the bound's
    //! assumption named, against \a target.
    void ReportSettledByBound(double target, const MeshNamer& name) const;
    //! POLICY QuadratureMeshErrorSum (user ruling 2027-01-01): every rung where each axis met \a target alone and only their sum was over files
    //! what was done about it: the axis raised, or (\a stated, or a climb that may not raise it) the mesh kept.
    void ReportErrorSum(double target, bool stated, const MeshNamer& name) const;
    //! The console's note on a step judged against less than the whole target, " (judged on ...)" (empty when it had all of it).
    std::string ShareText(const ClimbStep& step, double target) const;
    //! The console's words for a settled climb: the two errors' sum against \a target.
    std::string SettledText(double target) const;
    //!@}
};

//! \brief THE BECKE CLIMB: from \a start, both axes against the rung above (\c BeckeAngularRungAbove, \c BeckeRadialRungAbove), to \a target,
//! under at most \a maxRaises raises (0 = none; \c BeckePilotMaxRaises).  A degree \a ruleOn says the mesh cannot be built at ends the angular
//! axis, unaudited (\c missingRule says which site); so does a rung \a affordable says the machine cannot hold a reference of
//! (\c unaffordable says why).  \a round: the pilot's round (a carried open chain names the round that measured it).  \a before: the previous round's climb, at its D (a confirming round carries its
//! ratios).  A refused reference ends the climb \c ClimbResult::End::Refused at the last rung measured, NOT SETTLED.  THROWS when \a target
//! is not > 0 or \a maxRaises is negative.
BeckeMeshClimb ClimbBeckeMesh(const qcMesh::MeshParams& start, double target, const qcMesh::BeckeLadderCalibration& cal,
                              const BeckeMeshDistance& distance, int maxRaises, const BeckeAngularRuleQuery& ruleOn={},
                              const BeckeMeshClimb* before=nullptr, const BeckeRungAffordable& affordable={}, int round=0,
                              ClimbRules::EarlyBound early=kBeckeEarlyBound, ClimbRules::Judge judge=kBeckeJudge);

} // namespace qchem
