// The method of Barzilai and Borwein: the model's curvature is one number, taken from the last step.
import std;
import qchem.Blaze;
import qchem.Optimize.Minimize;
import qchem.Optimize.TrustStepper;
using namespace qchem;

class BarzilaiBorwein : public Optimize::TrustStepper
{
public:
    BarzilaiBorwein() : TrustStepper(Optimize::TrustOptions{}) {}
    std::string Name() const override {return "Barzilai-Borwein";}
protected:
    void Begin(const Optimize::Cost&, const rvec_t&) override {itsCurvature = 1.0;}
    Step Move(const rvec_t&, const rvec_t& g, double radius) override
    {
        const double length = blazem::norm(g)/itsCurvature;
        if (length==0.0) return {};
        const bool   cut = length>radius;
        const rvec_t s   = -(cut ? radius/length : 1.0)/itsCurvature*g;
        return {s, blazem::dot(g, s)+0.5*itsCurvature*blazem::dot(s, s), cut};
    }
    void Learn(const rvec_t& s, const rvec_t&, double sy) override {itsCurvature = sy/blazem::dot(s, s);}
private:
    double itsCurvature = 1.0;
};

struct Bowl : public virtual Optimize::Cost
{
    std::size_t Dimension() const override {return 3;}
    Outcome<Optimize::CostValue, Optimize::CostFailure> Evaluate(const rvec_t& q) override
    {
        const rvec_t g{q[0], 2*q[1], 5*q[2]};
        return Outcome<Optimize::CostValue, Optimize::CostFailure>::Ok({0.5*blazem::dot(q, g), g});
    }
};

int main()
{
    Bowl bowl;
    BarzilaiBorwein algorithm;
    const auto found = Optimize::Minimize(bowl, algorithm, Optimize::GradientStepValue(1e-8, 1e-8, 1e-4, 1e-12, 200), rvec_t{1.0, -1.0, 0.5});
    return found && blazem::norm(found->q)<2e-8 ? 0 : 1;
}
