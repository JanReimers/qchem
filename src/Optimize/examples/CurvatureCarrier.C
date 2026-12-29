// A run whose budget is spent, and a second one that goes on from the same point with what the first had learned.
import std;
import qchem.Blaze;
import qchem.Optimize.Minimize;
import qchem.Optimize.Factory;
using namespace qchem;

struct CoupledBowl : public virtual Optimize::Cost
{
    std::size_t evaluations = 0;
    std::size_t Dimension() const override {return 6;}
    Outcome<Optimize::CostValue, Optimize::CostFailure> Evaluate(const rvec_t& q) override
    {
        evaluations++;
        rvec_t g(6);
        for (std::size_t i=0; i<6; i++) g[i] = (1+2*double(i))*q[i]+(i>0 ? 0.3*q[i-1] : 0.0)+(i<5 ? 0.3*q[i+1] : 0.0);
        return Outcome<Optimize::CostValue, Optimize::CostFailure>::Ok({0.5*blazem::dot(q, g), g});
    }
};
auto Within(std::size_t steps) {return Optimize::Factory(Optimize::StoppingThresholds{.maxGradient=1e-7, .rmsGradient=1e-7, .maxStep=1e-4, .valueChange=1e-12, .maxIterations=steps});}

int main()
{
    const rvec_t start{0.1, -0.1, 0.05, 0.1, -0.08, 0.1};

    CoupledBowl first;
    const auto tired = Optimize::Factory(Optimize::Algorithm::BFGS_RFO);
    const auto stopped = Optimize::Minimize(first, *tired, *Within(5), start);
    if (stopped || stopped.Error().why!=Optimize::Failure::Why::MaxSteps) return 1;

    CoupledBowl second, third;
    const auto informed = Optimize::Factory(Optimize::Algorithm::BFGS_RFO), ignorant = Optimize::Factory(Optimize::Algorithm::BFGS_RFO);
    const auto* from = dynamic_cast<const Optimize::CurvatureCarrier*>(tired.get());     // not every algorithm has something to hand on
    auto*       to   = dynamic_cast<Optimize::CurvatureCarrier*>(informed.get());
    if (!from || !to) return 1;
    to->Seed(from->Carried());                                      // the second derivatives so far, and the trust radius
    const auto resumed = Optimize::Minimize(second, *informed, *Within(100), stopped.Error().q);
    const auto afresh  = Optimize::Minimize(third, *ignorant, *Within(100), stopped.Error().q);
    if (!resumed || !afresh || !to->Seeded()) return 1;

    std::println("{} more evaluations with what the first run had learned, {} without", second.evaluations, third.evaluations);
    return blazem::norm(resumed->q)<1e-6 && second.evaluations<third.evaluations ? 0 : 1;
}
