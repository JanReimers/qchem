// File: Optimize/Internal/Imp/GradientStepValue.C  The usual stopping rule.
module qchem.Optimize.Internal.GradientStepValue;
import std.compat;

namespace qchem::Optimize
{

GradientStepValue::GradientStepValue(double g, double rms, double s, double dv, size_t n)
    : itsMaxGradient(g), itsRmsGradient(rms), itsMaxStep(s), itsValueChange(dv), itsMaxIterations(n)
{
    if (!(g>0.0 && rms>0.0 && s>0.0 && dv>=0.0))
        throw std::invalid_argument("The stopping rule: the thresholds of the gradient (largest and rms) and of the step must be > 0, and that of the value change >= 0");
}

StoppingRule::Decision GradientStepValue::Judge(const IterationState& s) const
{
    const bool smallGradient = MaxAbs(s.gradient)<=itsMaxGradient && RootMeanSquare(s.gradient)<=itsRmsGradient;
    const bool settled       = !s.step || MaxAbs(*s.step)<=itsMaxStep || std::fabs(s.valueChange)<=itsValueChange;
    if (smallGradient && settled)  return Decision::Converged;
    if (s.index>=itsMaxIterations) return Decision::Budget;
    return Decision::Continue;
}

} // namespace qchem::Optimize
