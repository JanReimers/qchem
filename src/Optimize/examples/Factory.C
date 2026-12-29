// The algorithm is chosen by the size of the problem.  Nothing after the choice depends on it.
import std;
import qchem.Blaze;
import qchem.Optimize.Factory;
import qchem.Optimize.Minimize;
using namespace qchem;

struct Bowl : public virtual Optimize::Cost        // ½ Σ (1+i/n) q_i²
{
    explicit Bowl(std::size_t n) : n(n) {}
    std::size_t n;
    std::size_t Dimension() const override {return n;}
    Outcome<Optimize::CostValue, Optimize::CostFailure> Evaluate(const rvec_t& q) override
    {
        rvec_t g(n);
        for (std::size_t i=0; i<n; i++) g[i] = (1+double(i)/double(n))*q[i];
        return Outcome<Optimize::CostValue, Optimize::CostFailure>::Ok({0.5*blazem::dot(q, g), g});
    }
};

int main()
{
    for (std::size_t n : {3, 5000})
    {
        const auto algorithm = Optimize::Factory(n<=1000 ? Optimize::Algorithm::BFGS_RFO : Optimize::Algorithm::L_BFGS);
        const auto rule = Optimize::Factory(Optimize::StoppingThresholds{.maxGradient=1e-7, .rmsGradient=1e-7, .maxStep=1e-4, .valueChange=1e-12});
        Bowl bowl(n);
        const auto found = Optimize::Minimize(bowl, *algorithm, *rule, rvec_t(n, 0.1));
        if (!found) return 1;
        std::println("{} parameters: {}, {} evaluations", n, algorithm->Name(), found->history.size());
        if (blazem::norm(found->q)>1e-4) return 1;
    }
    try                                    { Optimize::Factory(Optimize::Algorithm::BFGS_RFO, {.trust={.initial=2.0, .max=1.0}}); return 1; }
    catch (const std::invalid_argument& e) { std::println("refused: {}", e.what()); }         // radii out of order
    return 0;
}
