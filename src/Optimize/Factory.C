// File: Optimize/Factory.C  Makes the library's algorithms and its stopping rule.
//
// User 2026-12-28: the algorithms are internal and made here by an enum class, which no algorithm and none of their base classes may see (the open-closed principle: a new algorithm is a new
// file and one line here, and nothing else changes).
// The usual stopping rule is made here too, and its class is internal (user 2026-12-28).

//! \brief qchem.Optimize.Factory: makes an algorithm from its name, and the usual stopping rule from its thresholds.
//! \ingroup qcOptimize
//!
//! | \c Algorithm | for | what it keeps | a step costs |
//! |---|---|---|---|
//! | \c BFGS_RFO | few parameters, up to about a thousand, and costly evaluations: the positions of atoms | the whole matrix of second derivatives (\ref OptimizeBFGSRFO "more") | \f$O(n^3)\f$ |
//! | \c L_BFGS | many parameters | the last few steps (\ref OptimizeLBFGS "more") | \f$O(n)\f$ |
//!
//! With few parameters \c BFGS_RFO often needs fewer evaluations.  It also hands on what it has learned to a later run: ask the \c Stepper by a cast whether it is a \c CurvatureCarrier.
//!
//! The client gets a \c Stepper and a \c StoppingRule and knows no more of them.  An algorithm or a rule of its own needs no factory: whatever implements the interface will do.
//!
//! \anchor OptimizeFactory_usage
//! \par Usage
//! \include Optimize/examples/Factory.C
export module qchem.Optimize.Factory;
import std.compat;
export import qchem.Optimize.Stepper;
export import qchem.Optimize.StepperOptions;
export import qchem.Optimize.StoppingRule;

export namespace qchem::Optimize
{

enum class Algorithm
{
    BFGS_RFO,
    L_BFGS
};

//! Throws unless 0 < min <= initial <= max for the radii, and the curvature and, for \c L_BFGS, the memory are positive.
std::unique_ptr<Stepper> Factory(Algorithm, const StepperOptions& = {});

//! \brief What the usual stopping rule holds a point to (\ref OptimizeGradientStepValue "how the tests combine").  In the units of the cost and its parameters.
struct StoppingThresholds
{
    double maxGradient   = 0.0;   //!< for the gradient's largest component; must be given
    double rmsGradient   = 0.0;   //!< for its root mean square; must be given
    double maxStep       = 0.0;   //!< for the last step's largest component; must be given
    double valueChange   = 0.0;   //!< for the last change of the value
    size_t maxIterations = 200;   //!< steps tried, accepted or not
};

//! Throws unless the first three thresholds are positive and \c valueChange is not negative.
std::unique_ptr<StoppingRule> Factory(const StoppingThresholds&);

} // namespace qchem::Optimize
