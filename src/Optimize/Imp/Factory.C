// File: Optimize/Imp/Factory.C  The one place that names the algorithms' classes.
module qchem.Optimize.Factory;
import std.compat;
import qchem.Optimize.Internal.BFGS_RFO;
import qchem.Optimize.Internal.L_BFGS;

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

} // namespace qchem::Optimize
