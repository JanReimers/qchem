// Twenty thousand parameters: a smooth curve through noisy data, near each point and with little change from one to the next.
import std;
import qchem.Optimize.Minimize;
import qchem.Optimize.Factory;
using namespace qchem;

struct Smoothing : public virtual Optimize::Cost          // ½ Σ (u_i - d_i)² + ½ stiffness Σ (u_i+1 - u_i)²
{
    rvec_t data;
    double stiffness = 10.0;
    std::size_t Dimension() const override {return data.size();}
    Outcome<Optimize::CostValue, Optimize::CostFailure> Evaluate(const rvec_t& u) override
    {
        Optimize::CostValue c{0.0, rvec_t(u.size(), 0.0)};
        for (std::size_t i=0; i<u.size(); i++)
        {
            const double off = u[i]-data[i], jump = i+1<u.size() ? u[i+1]-u[i] : 0.0;
            c.value += 0.5*off*off+0.5*stiffness*jump*jump;
            c.gradient[i] += off-stiffness*jump;
            if (i+1<u.size()) c.gradient[i+1] += stiffness*jump;
        }
        return Outcome<Optimize::CostValue, Optimize::CostFailure>::Ok(c);
    }
};

int main()
{
    Smoothing curve;
    curve.data = rvec_t(20000);
    std::mt19937 random(1);
    for (std::size_t i=0; i<curve.data.size(); i++) curve.data[i] = std::sin(1e-3*double(i))+0.2*(double(random())/double(random.max())-0.5);

    const Optimize::StepperOptions options{.trust={.initial=10.0, .max=1000.0, .min=1e-6}, .initialCurvature=1.0, .memory=10};   // so many parameters make a long step
    const auto algorithm = Optimize::Factory(Optimize::Algorithm::L_BFGS, options);
    const auto rule = Optimize::Factory(Optimize::StoppingThresholds{.maxGradient=1e-6, .rmsGradient=1e-6, .maxStep=1e-4, .valueChange=1e-9, .maxIterations=500});
    const auto smooth = Optimize::Minimize(curve, *algorithm, *rule, curve.data);
    if (!smooth) return 1;

    double sumData = 0.0, sumCurve = 0.0, error = 0.0;
    for (std::size_t i=0; i<curve.data.size(); i++)
    {
        sumData  += curve.data[i];
        sumCurve += smooth->q[i];
        error = std::max(error, std::abs(smooth->q[i]-std::sin(1e-3*double(i))));
    }
    std::println("{} evaluations; the noise is 0.1 at most, the curve is within {:.3f}", smooth->history.size(), error);
    return std::abs(sumCurve-sumData)<0.02 && error<0.1 ? 0 : 1;        // the springs between the points pull no way as a whole
}
