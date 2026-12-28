// File: Optimize/StepperOptions.C  What a client may tell an algorithm.
//
// A module of its own, apart from the factory's enum: the algorithms read these, and must not see the list of the algorithms (user 2026-12-28).

//! \brief qchem.Optimize.StepperOptions: how far an algorithm may step, and what it starts from.
//! \ingroup qcOptimize
//!
//! The defaults suit a cost in atomic units whose parameters are positions of atoms.  With other units, or with very many parameters, the radii are the first thing to change: they are
//! lengths of the whole step, over all parameters together.
//!
//! \anchor OptimizeStepperOptions_usage
//! \par Usage
//! \include Optimize/examples/StepperOptions.C
export module qchem.Optimize.StepperOptions;
import std.compat;

export namespace qchem::Optimize
{

//! \brief The trust radius: a step is never longer, and it grows and shrinks with the success of the steps (\ref OptimizeTrustRegion_rules "the rules").  In the units of the cost's parameters.
struct TrustOptions
{
    double initial = 0.3;
    double max     = 1.0;
    double min     = 1.0e-6;   //!< a rejection that cuts the radius below this ends the run
};

//! \brief What every algorithm of the library is made from (\ref OptimizeFactory_usage "Factory").
struct StepperOptions
{
    TrustOptions trust;
    double       initialCurvature = 0.5;   //!< the first model of the second derivatives is this times the unit matrix, when nobody offers a better one
    size_t       memory           = 8;     //!< the steps that \c L_BFGS remembers; \c BFGS_RFO does not use it
};

} // namespace qchem::Optimize
