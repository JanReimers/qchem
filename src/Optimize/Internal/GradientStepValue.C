// File: Optimize/Internal/GradientStepValue.C  The usual stopping rule.
//
// Internal, and made by the factory as a StoppingRule (user 2026-12-28).  It reads five numbers, not the factory's StoppingThresholds: like the algorithms it does not see the factory.

//! \brief qchem.Optimize.Internal.GradientStepValue: the usual stopping rule.
//! \ingroup qcOptimize
//!
//! \anchor OptimizeGradientStepValue
//! A run is converged when the gradient is small, by its largest component and by its root mean square, and the run has settled: the largest component of the last step or the last
//! change of the value is small.  At the start the gradient alone decides.  A gradient test is only as good as the curvature: an error of \f$g/\kappa\f$ remains along a direction
//! of curvature \f$\kappa\f$.
export module qchem.Optimize.Internal.GradientStepValue;
import std.compat;
export import qchem.Optimize.StoppingRule;

export namespace qchem::Optimize
{

//! \brief Four tests, and a limit on the steps.
class GradientStepValue : public virtual StoppingRule
{
public:
    //! Throws unless the first three are positive and \a valueChange is not negative.
    GradientStepValue(double maxGradient, double rmsGradient, double maxStep, double valueChange, size_t maxIterations);
    Decision Judge(const IterationState&) const override;
private:
    double itsMaxGradient, itsRmsGradient, itsMaxStep, itsValueChange;
    size_t itsMaxIterations;
};

} // namespace qchem::Optimize
