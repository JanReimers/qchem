// Atoms on a line, joined by springs.  Two atoms that pass each other are a failure of the client's own kind; the chain as a whole may not drift.
import std;
import qchem.Blaze;                       // a loop over a vector
import qchem.Optimize.Cost;
using namespace qchem;

struct Crossed {std::size_t atom; std::string details;};

class Springs : public virtual Optimize::tCost<Crossed>, public virtual Optimize::Projected
{
public:
    explicit Springs(std::size_t atoms) : itsAtoms(atoms) {}
    std::size_t Dimension() const override {return itsAtoms;}

    Outcome<Optimize::CostValue, Crossed> EvaluateTyped(const rvec_t& x) override
    {
        Optimize::CostValue c{0.0, rvec_t(itsAtoms, 0.0)};
        for (std::size_t i=0; i+1<itsAtoms; i++)
        {
            if (x[i+1]<=x[i]) return Outcome<Optimize::CostValue, Crossed>::Fail({i, std::format("atom {} has passed atom {}", i, i+1)});
            const double stretch = x[i+1]-x[i]-1.0;          // the springs' length and strength are 1
            c.value += 0.5*stretch*stretch;
            c.gradient[i]   -= stretch;
            c.gradient[i+1] += stretch;
        }
        return Outcome<Optimize::CostValue, Crossed>::Ok(c);
    }
    rvec_t Project(const rvec_t&, const rvec_t& v) const override   // take out the common part: a drift of the whole chain
    {
        double mean = 0.0;
        for (double a : v) mean += a/double(v.size());
        rvec_t w = v;
        for (double& a : w) a -= mean;
        return w;
    }
private:
    std::size_t itsAtoms;
};

int main()
{
    Springs chain(3);
    const auto good = chain.Evaluate(rvec_t{0.0, 1.5, 2.0});       // stretches 0.5 and -0.5
    const auto bad  = chain.Evaluate(rvec_t{0.0, 2.0, 1.5});       // what an algorithm sees of it is a text ...
    const bool told = !bad && chain.LastFailure()->atom==1;        // ... and the client still has its own failure
    const rvec_t drift = chain.Project(rvec_t(3, 0.0), rvec_t{1.0, 1.0, 1.0});
    return good && good->value==0.25 && good->gradient[1]==1.0 && told && std::abs(drift[0])<1e-15 ? 0 : 1;
}
