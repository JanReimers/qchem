// The usual rule, and one of a client's own: stop when the value has settled to a number of digits.
import std;
import qchem.Optimize.StoppingRule;
import qchem.Optimize.Factory;
using namespace qchem;
using Decision = Optimize::StoppingRule::Decision;

class Digits : public virtual Optimize::StoppingRule
{
public:
    Digits(int digits, std::size_t budget) : itsRelative(std::pow(10.0, -digits)), itsBudget(budget) {}
    Decision Judge(const Optimize::IterationState& s) const override
    {
        if (s.step && std::abs(s.valueChange)<=itsRelative*std::abs(s.value)) return Decision::Converged;
        return s.index<itsBudget ? Decision::Continue : Decision::Budget;
    }
private:
    double      itsRelative;
    std::size_t itsBudget;
};

int main()
{
    const rvec_t gradient{2e-5, -3e-5}, step{0.02, 0.01};
    const Optimize::IterationState point{.index=7, .value=-1.5, .gradient=gradient, .step=&step, .valueChange=-1e-4};

    // Gradient components to 1e-4 and 7e-5 in the mean; then a step below 1e-3, or a change of the value below 1e-6.  At most 100 steps.
    const auto usual = Optimize::Factory(Optimize::StoppingThresholds{.maxGradient=1e-4, .rmsGradient=7e-5, .maxStep=1e-3, .valueChange=1e-6, .maxIterations=100});
    const Digits three(3, 100), six(6, 7);

    const bool ok = usual->Judge(point)==Decision::Continue     // the gradient is small, but the run is still moving
                 && three.Judge(point)==Decision::Converged
                 && six  .Judge(point)==Decision::Budget;       // seven steps were all it had
    return ok ? 0 : 1;
}
