// The radius after four trials: a good step, a good step that needed no limit, a rise, and a rise too small to mean anything.
import std;
import qchem.Optimize.TrustRegion;
using namespace qchem::Optimize;

int main()
{
    TrustRegion trust({.initial=0.2, .max=1.0, .min=1e-6});
    bool ok = true;
    auto check = [&](const Trial& trial, Verdict::Kind kind, double radius)
    {
        ok = ok && trust.Judge(trial).kind==kind && std::abs(trust.Radius()-radius)<1e-15;
    };
    check({.change=-0.9,  .predicted=-1.0, .noise=1e-9, .length=0.2, .limited=true }, Verdict::Kind::Accept, 0.4);   // doubled
    check({.change=-0.9,  .predicted=-1.0, .noise=1e-9, .length=0.3, .limited=false}, Verdict::Kind::Accept, 0.4);
    check({.change= 0.1,  .predicted=-1.0, .noise=1e-9, .length=0.4, .limited=true }, Verdict::Kind::Reject, 0.1);   // a quarter
    check({.change= 1e-7, .predicted=-1e-8, .noise=1e-6, .length=0.1, .limited=true}, Verdict::Kind::Accept, 0.1);   // lost in the noise
    return ok ? 0 : 1;
}
