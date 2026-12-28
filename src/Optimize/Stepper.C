// File: Optimize/Stepper.C  One algorithm as ask/tell.
//
// Split from qchem.Optimize.Minimize (module review, 2026-12-28): the algorithms implement this face and never call the driver.
// Design: doc/Records/VOptimizeDIP_Design.md §2 (user ruling 2026-11-09, decision 3).

//! \brief qchem.Optimize.Stepper: the face of one minimization algorithm, which is asked for a step and told how it went.
//! \ingroup qcOptimize
//!
//! An algorithm does not evaluate anything itself.  It proposes a step, someone else finds out what the cost says there, and the algorithm is told:
//!
//!     Start  ->  Propose  ->  Tell  ->  Propose  ->  Tell  ->  ...
//!
//! So the same algorithm serves a client that hands its loop over, to \ref OptimizeMinimize_usage "Minimize", and a client that keeps its loop and only holds a stepper.
//!
//! \anchor OptimizeStepper_usage
//! \par Usage
//! A client that keeps its own loop:
//! \include Optimize/examples/Stepper.C
//! A run that stops when its budget is spent, and a second that goes on with what the first had learned (\c CurvatureCarrier):
//! \include Optimize/examples/CurvatureCarrier.C
export module qchem.Optimize.Stepper;
import std.compat;
export import qchem.Optimize.Cost;

export namespace qchem::Optimize
{

//! \brief A proposed step.  An empty \c step means that nothing can move.
struct Proposal
{
    rvec_t step;
    double bound   = 0.0;     //!< the length the step was held to (a trust radius); 0 for none
    bool   limited = false;   //!< the step was cut to that length
};

//! \brief What the algorithm makes of a trial.
struct Verdict
{
    enum class Kind
    {
        Accept,      //!< the trial is where the run stands now
        Reject,      //!< the run stays where it was, and the next proposal will differ
        Collapsed    //!< no step can be found that the values accept: the run is over
    };
    Kind        kind = Kind::Accept;
    std::string details;      //!< the reason, for \c Collapsed
};

//! \brief One algorithm.  The gradients it is given are already projected onto the step space (\c Projected).
class Stepper
{
public:
    virtual ~Stepper() = default;
    virtual std::string Name() const = 0;
    //! Asked before any evaluation: the reason, when the cost lacks a face this algorithm cannot do without; otherwise nothing.
    virtual std::optional<std::string> Refuse(const Cost&) const = 0;
    //! A run starts at \a q.  The algorithm reads the cost's faces here, and forgets the run before.  The cost must outlive the run.
    virtual void Start(const Cost&, const rvec_t& q) = 0;
    //! The next step to try, from \a q, where the run stands and the cost said \a here.
    virtual Proposal Propose(const rvec_t& q, const CostValue& here) = 0;
    //! What the cost said at the end of the step last proposed.  A change of the value smaller than \a noise is not a change.
    virtual Verdict Tell(const rvec_t& step, const CostValue& there, double noise) = 0;
};

//! \brief What an algorithm hands on to a later run: its curvature, and the length of step it had come to trust.
// Both travel together: MEASURED on a 6-d coupled bowl stopped after 3 evaluations, a resume with the curvature alone took as many steps as a cold one (11), because
// the radius grew again from its initial value.
struct CarriedCurvature
{
    rmat_t curvature;           //!< a model of the second derivatives in the cost's parameters
    double trustRadius = 0.0;   //!< 0 for the algorithm's own initial radius
};

//! \brief An algorithm whose curvature can be carried from run to run.  A client asks for it by a cast from \c Stepper; not every algorithm keeps a curvature matrix.
//!
//! A run that stopped part-way, because its budget ran out say, then goes on where it stopped.  After \c Collapsed the state is one that a new run can start well from, not the one that failed.
class CurvatureCarrier
{
public:
    virtual ~CurvatureCarrier() = default;
    //! The present state.  Before the first \c Start: what \c Seed was given, else an empty matrix.
    virtual CarriedCurvature Carried() const = 0;
    //! Start the next run, and only that one, from \a c.  If its size is not the cost's dimension the run starts as if there were no seed.
    virtual void Seed(CarriedCurvature c) = 0;
    //! Did the last \c Start take a seed?
    virtual bool Seeded() const = 0;
};

} // namespace qchem::Optimize
