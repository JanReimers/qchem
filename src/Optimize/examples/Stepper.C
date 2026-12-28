// A client that keeps its own loop: it asks for a step, looks at the function itself, and says what it found.
import std;
import qchem.Blaze;                       // the sum of two vectors
import qchem.Optimize.Factory;
using namespace qchem;

struct Valley : public virtual Optimize::Cost       // (x-1)² + 10 y²
{
    std::size_t Dimension() const override {return 2;}
    Outcome<Optimize::CostValue, Optimize::CostFailure> Evaluate(const rvec_t& q) override
    {
        const double x = q[0]-1.0, y = q[1];
        return Outcome<Optimize::CostValue, Optimize::CostFailure>::Ok({x*x+10*y*y, rvec_t{2*x, 20*y}});
    }
};

int main()
{
    Valley valley;
    const auto algorithm = Optimize::Factory(Optimize::Algorithm::BFGS_RFO);            // the loop below works with any

    rvec_t q{0.0, 0.5};
    Optimize::CostValue here = *valley.Evaluate(q);
    algorithm->Start(valley, q);
    for (int k=0; k<50 && std::hypot(here.gradient[0], here.gradient[1])>1e-8; k++)
    {
        const Optimize::Proposal trial = algorithm->Propose(q, here);
        const rvec_t there = q+trial.step;
        const Optimize::CostValue found = *valley.Evaluate(there);
        const auto verdict = algorithm->Tell(trial.step, found, Optimize::RoundoffNoise(found.value));
        if (verdict.kind==Optimize::Verdict::Kind::Accept) { q = there; here = found; }
        if (verdict.kind==Optimize::Verdict::Kind::Collapsed) return 1;
    }
    return std::abs(q[0]-1.0)<1e-7 && std::abs(q[1])<1e-8 ? 0 : 1;
}
