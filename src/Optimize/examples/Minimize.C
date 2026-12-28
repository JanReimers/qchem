// One cost, two algorithms, one rule: the curved valley of Rosenbrock, whose lowest point is (1, 1).
import std;
import qchem.Optimize.Minimize;
import qchem.Optimize.BFGS_RFO;
import qchem.Optimize.L_BFGS;
using namespace qchem;

struct Rosenbrock : public virtual Optimize::Cost
{
    std::size_t Dimension() const override {return 2;}
    Outcome<Optimize::CostValue, Optimize::CostFailure> Evaluate(const rvec_t& q) override
    {
        const double a = 1-q[0], b = q[1]-q[0]*q[0];
        return Outcome<Optimize::CostValue, Optimize::CostFailure>::Ok({a*a+100*b*b, rvec_t{-2*a-400*q[0]*b, 200*b}});
    }
};

int main()
{
    const Optimize::GradientStepValue rule(1e-6, 1e-6, 1e-4, 1e-10, 200);   // gradient, its mean, step, change of the value; at most 200 steps
    Optimize::BFGS_RFO bfgs;
    Optimize::L_BFGS   lbfgs;
    for (Optimize::Stepper* algorithm : std::initializer_list<Optimize::Stepper*>{&bfgs, &lbfgs})
    {
        Rosenbrock valley;
        const auto found = Optimize::Minimize(valley, *algorithm, rule, rvec_t{-1.2, 1.0});
        if (!found)
        {
            std::println("{}: {}", algorithm->Name(), found.Error().details);
            return 1;
        }
        std::println("{}: ({:.6f}, {:.6f}) after {} evaluations", algorithm->Name(), found->q[0], found->q[1], found->history.size());
        if (std::abs(found->q[0]-1)>1e-5 || std::abs(found->q[1]-1)>1e-5) return 1;
    }
    return 0;
}
