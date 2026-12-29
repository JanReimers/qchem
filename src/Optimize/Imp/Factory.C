// File: Optimize/Imp/Factory.C  The one place that names the classes of the algorithms and of the usual stopping rule.
module qchem.Optimize.Factory;
import std.compat;
import qchem.Optimize.Internal.BFGS_RFO;
import qchem.Optimize.Internal.L_BFGS;
import qchem.Optimize.Internal.GradientStepValue;

namespace qchem::Optimize
{

std::unique_ptr<Stepper> Factory(Algorithm algorithm, const StepperOptions& options)
{
    switch (algorithm)
    {
        case Algorithm::BFGS_RFO: return std::make_unique<BFGS_RFO>(options);
        case Algorithm::L_BFGS:   return std::make_unique<L_BFGS>(options);
    }
    throw std::invalid_argument("Optimize::Factory: no such algorithm, "+std::to_string(int(algorithm)));
}

std::unique_ptr<StoppingRule> Factory(const StoppingThresholds& t)
{
    return std::make_unique<GradientStepValue>(t.maxGradient, t.rmsGradient, t.maxStep, t.valueChange, t.maxIterations);
}

} // namespace qchem::Optimize
