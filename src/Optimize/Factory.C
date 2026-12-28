// File: Optimize/Factory.C  Makes the library's algorithms.
//
// User 2026-12-28: the algorithms are internal and made here by an enum class, which no algorithm and none of their base classes may see (the open-closed principle: a new algorithm is a new
// file and one line here, and nothing else changes).

//! \brief qchem.Optimize.Factory: makes an algorithm from its name.
//! \ingroup qcOptimize
//!
//! | \c Algorithm | for | what it keeps | a step costs |
//! |---|---|---|---|
//! | \c BFGS_RFO | few parameters, up to about a thousand, and costly evaluations: the positions of atoms | the whole matrix of second derivatives (\ref OptimizeBFGSRFO "more") | \f$O(n^3)\f$ |
//! | \c L_BFGS | many parameters | the last few steps (\ref OptimizeLBFGS "more") | \f$O(n)\f$ |
//!
//! With few parameters \c BFGS_RFO often needs fewer evaluations.  It also hands on what it has learned to a later run: ask the \c Stepper by a cast whether it is a \c CurvatureCarrier.
//!
//! The client gets a \c Stepper and knows no more of it.  An algorithm of its own needs no factory: whatever implements \c Stepper will do.
//!
//! \anchor OptimizeFactory_usage
//! \par Usage
//! \include Optimize/examples/Factory.C
export module qchem.Optimize.Factory;
import std.compat;
export import qchem.Optimize.Stepper;
export import qchem.Optimize.StepperOptions;

export namespace qchem::Optimize
{

enum class Algorithm
{
    BFGS_RFO,
    L_BFGS
};

//! Throws unless 0 < min <= initial <= max for the radii, and the curvature and, for \c L_BFGS, the memory are positive.
std::unique_ptr<Stepper> Factory(Algorithm, const StepperOptions& = {});

} // namespace qchem::Optimize
