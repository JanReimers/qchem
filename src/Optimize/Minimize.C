// File: Optimize/Minimize.C  The driver between a cost, an algorithm and a stopping rule.
//
// Design: doc/Records/VOptimizeDIP_Design.md §2-§4 (user ruling 2026-11-09, decisions 3 and 4).
// WHO OWNS WHAT.  The STEPPER owns the algorithm's knobs and state, the client's STOPPING RULE convergence and the budget, the DRIVER the sequence: evaluate, project the
// gradient, tell the stepper, judge EVERY evaluated point by the rule (§4 rule 3), report.
// REPORTING (CLAUDE.md): one `optimizer` row per evaluation at the caller's cursor, and the evaluation happens INSIDE that row, so a cost's own facts (a PES point's SCF) land in
// the row of the step that asked for them.

//! \brief qchem.Optimize.Minimize: find a minimum of any cost, with any algorithm, to the client's own standard.
//! \ingroup qcOptimize
//!
//! \c Minimize brings three things together that know nothing of each other: a \ref OptimizeCost_usage "Cost", a \ref OptimizeStepper_usage "Stepper" (the algorithm), and a
//! \ref OptimizeStoppingRule_usage "StoppingRule".  It evaluates the cost, lets the algorithm judge each trial, and stops when the rule says so.  Every evaluation is kept in the history
//! and written as one row of the run report.
//!
//! A run that finds no minimum gives a \c Failure, which says why, keeps the history, and gives the point the run had come to, from which another can go on.
//!
//! \anchor OptimizeMinimize_usage
//! \par Usage
//! \include Optimize/examples/Minimize.C
export module qchem.Optimize.Minimize;
import std.compat;
export import qchem.Optimize.Cost;
export import qchem.Optimize.Stepper;
export import qchem.Optimize.StoppingRule;

export namespace qchem::Optimize
{

//! \brief One evaluation, as the history keeps it.
struct Iteration
{
    size_t index       = 0;      //!< 0 for the start
    double value       = 0.0;
    double maxGradient = 0.0;    //!< the largest component of the projected gradient
    double rmsGradient = 0.0;    //!< its root mean square
    double stepLength  = 0.0;    //!< of the step that led here
    double bound       = 0.0;    //!< the length the algorithm held that step to; 0 for none
    bool   accepted    = true;   //!< false: the run stayed where it was
    bool   limited     = false;  //!< the step was cut to \c bound
};

//! \brief The answer.
struct Minimum
{
    rvec_t                 q;
    double                 value = 0.0;
    std::vector<Iteration> history;   //!< every evaluation in order, the start first
    size_t Steps() const;             //!< the steps that were accepted
};

//! \brief Why there is no answer.
struct Failure
{
    enum class Why
    {
        Cost,               //!< an evaluation failed, or gave a value or a gradient that is not finite
        MaxSteps,           //!< the rule's budget ran out
        TrustCollapsed,     //!< no step could be found that the values accept, yet the gradient does not meet the rule
        GradientDisagrees,  //!< a trial met the rule although its value is higher, beyond the noise: the gradient's zero is not the value's minimum
        NothingMoves,       //!< the algorithm has no step to propose, yet the gradient does not meet the rule
        MissingCapability   //!< the algorithm needs a face that the cost does not have
    };
    Why                    why = Why::Cost;
    std::string            details;
    std::vector<Iteration> history;
    rvec_t                 q;         //!< where the run stood: the last point accepted, or the start
};

//! \brief A \c Failure with the cost's own failure beside it, when that was the reason.  Empty when the cost did answer, with a number that is not finite.
template <class Fail> struct MinimizeFailure : Failure
{
    std::optional<Fail> cost;
};

//! Minimize \a cost from \a start.  Throws if \a start has the wrong size.
Outcome<Minimum, Failure> Minimize(Cost& cost, Stepper& stepper, const StoppingRule& rule, rvec_t start);

//! The same for a cost with its own type of failure, which is handed back.
template <class Fail> Outcome<Minimum, MinimizeFailure<Fail>> Minimize(tCost<Fail>& cost, Stepper& stepper, const StoppingRule& rule, rvec_t start)
{
    using O=Outcome<Minimum, MinimizeFailure<Fail>>;
    auto r=Minimize(static_cast<Cost&>(cost), stepper, rule, std::move(start));
    if (r) return O::Ok(r.TakeValue());
    MinimizeFailure<Fail> f;
    static_cast<Failure&>(f)=r.Error();
    if (f.why==Failure::Why::Cost) f.cost=cost.LastFailure();
    return O::Fail(std::move(f));
}

} // namespace qchem::Optimize
