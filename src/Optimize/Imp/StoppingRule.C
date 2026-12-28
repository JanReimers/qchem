// File: Optimize/Imp/StoppingRule.C  The usual stopping rule.
module qchem.Optimize.StoppingRule;
import std.compat;
import qchem.Blaze;
import qchem.NanMax;

namespace qchem::Optimize
{

double MaxAbs(const rvec_t& v) {double m=0.0; for (double x : v) m=NanMax(m, std::fabs(x)); return m;}   // a NaN component never reads as small (D-NAN-SWALLOW-PROD)
double RootMeanSquare(const rvec_t& v) {return v.size() ? blazem::norm(v)/std::sqrt(double(v.size())) : 0.0;}

GradientStepValue::GradientStepValue(double g, double rms, double s, double dv, size_t n)
    : maxGradient(g), rmsGradient(rms), maxStep(s), valueChange(dv), maxIterations(n)
{
    if (!(g>0.0 && rms>0.0 && s>0.0 && dv>=0.0))
        throw std::invalid_argument("GradientStepValue: the gradient and step thresholds must be > 0 and the value change >= 0");
}

StoppingRule::Decision GradientStepValue::Judge(const IterationState& s) const
{
    const bool smallGradient = MaxAbs(s.gradient)<=maxGradient && RootMeanSquare(s.gradient)<=rmsGradient;
    const bool settled       = !s.step || MaxAbs(*s.step)<=maxStep || std::fabs(s.valueChange)<=valueChange;
    if (smallGradient && settled) return Decision::Converged;
    if (s.index>=maxIterations)   return Decision::Budget;
    return Decision::Continue;
}

} // namespace qchem::Optimize
