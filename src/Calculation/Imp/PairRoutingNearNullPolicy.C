// File: Calculation/Imp/PairRoutingNearNullPolicy.C  POLICY PairRoutingNearNull (qchem.PairRoutingNearNullPolicy): report-only.
module qchem.PairRoutingNearNullPolicy;
import std.compat;
import qchem.Policy;
import qchem.Reporting;

namespace qchem::policy
{

double NearNullRoutingEps(double lambda, double gap, double operatorRange)
{
    if (!(lambda>0.0 && gap>0.0 && operatorRange>0.0))
        throw std::invalid_argument(std::format("NearNullRoutingEps: lambda {:.3g}, gap {:.3g} and operator range {:.3g} must all be > 0",
                                                lambda, gap, operatorRange));
    return lambda*(0.25*gap)/operatorRange;
}

const char* NameOf(PairRoute r)
{
    switch (r)
    {
    case PairRoute::Stated:      return "stated";
    case PairRoute::Derived:     return "derived";
    case PairRoute::Calibration: return "calibration";
    }
    return "?";
}

namespace
{
//! The levels of \a a that \a b lacks (a level is the same to 1e-9 relative: both plans divide the same reference by the same factor).
std::vector<double> Missing(const std::vector<double>& a, const std::vector<double>& b)
{
    std::vector<double> out;
    for (double e : a)
        if (std::ranges::none_of(b, [e](double f){return std::abs(e-f)<=1e-9*std::max(std::abs(e), std::abs(f));})) out.push_back(e);
    return out;
}

std::string Levels(const std::vector<double>& e)
{
    if (e.empty()) return "none";
    std::string s;
    for (auto [i, x] : std::views::enumerate(e)) s+=(i ? ", " : "")+std::format("{:.4g}", x);
    return s+" Ha";
}
} // anon

PairRoutingNearNullVerdict JudgePairRoutingNearNull(const PairRoutingNearNullInputs& in,
                                                    const std::function<std::vector<double>(double)>& levelsAt)
{
    PairRoutingNearNullVerdict v;
    if (in.route==PairRoute::Stated || !in.notJudged.empty()) return v;
    if (!(in.epsRun>0.0 && in.epsRun<1.0))
        throw std::invalid_argument(std::format("JudgePairRoutingNearNull: the run's routing tolerance {:.3g} is not in (0, 1)", in.epsRun));
    v.judged=true;
    v.bound =NearNullRoutingEps(in.lambdaMin, kNearNullGapScale, kNearNullOperatorScale);
    v.epsRef=std::min(in.epsRun, v.bound);
    v.levelsRun=levelsAt(in.epsRun);
    v.levelsRef=v.epsRef==in.epsRun ? v.levelsRun : levelsAt(v.epsRef);
    v.onlyRun=Missing(v.levelsRun, v.levelsRef);
    v.onlyRef=Missing(v.levelsRef, v.levelsRun);
    v.wouldSwitch=!v.onlyRun.empty() || !v.onlyRef.empty();
    return v;
}

void ReportPairRoutingNearNull(const PairRoutingNearNullInputs& in, const PairRoutingNearNullVerdict& v)
{
    const std::string route=NameOf(in.route);
    qchem::report::json detail={{"route",route},{"epsRun",in.epsRun},{"lambdaMin",in.lambdaMin},{"pairMin",in.pairMin},
                                {"reportOnly",true}};
    if (in.route==PairRoute::Stated)
    {
        Report("PairRoutingNearNull", std::format("route stated: pairRoutingEps {:.3g}, stated, not judged", in.epsRun), Verdict::Choose,
               "a stated solid.tolerances.pairRoutingEps always wins; the near-null rule judges only an unstated route", std::nullopt, detail);
        return;
    }
    if (!in.notJudged.empty())
    {
        Report("PairRoutingNearNull", std::format("route {}: pairRoutingEps {:.3g}, not judged", route, in.epsRun), Verdict::Choose,
               "no bound applies: "+in.notJudged, std::nullopt, detail);
        return;
    }
    detail["bound"]=v.bound;                 detail["epsRef"]=v.epsRef;
    detail["gapScale"]=kNearNullGapScale;    detail["operatorScale"]=kNearNullOperatorScale;
    detail["levelsRun"]=v.levelsRun;         detail["levelsRef"]=v.levelsRef;
    detail["onlyRun"]=v.onlyRun;             detail["onlyRef"]=v.onlyRef;
    detail["wouldSwitch"]=v.wouldSwitch;
    const std::string bound=std::format("the bound eps_ref = lambda_min (gap/4) / |H| = {:.3g} x ({:.3g}/4) / {:.3g} = {:.3g} (RIGOROUS formula "
        "NearNullRoutingEps: a routing error is amplified 1/lambda along a near-null direction, held under gap/4; gap and |H| are the CALIBRATIONS "
        "kNearNullGapScale and kNearNullOperatorScale, the setup's stand-ins for the run's own), so eps_ref = min(eps_run {:.3g}, {:.3g}) = {:.3g}",
        in.lambdaMin, kNearNullGapScale, kNearNullOperatorScale, v.bound, in.epsRun, v.bound, v.epsRef);
    const std::string plans=std::format("the ladder's levels at eps_run: {}; at eps_ref: {} (the most diffuse pair product 2 alpha_min {:.4g} "
        "bohr^-2 sets the coarsest level a plan keeps, so the plans differ exactly when that pair -- the near-null directions' -- changes level)",
        Levels(v.levelsRun), Levels(v.levelsRef), in.pairMin);
    if (!v.wouldSwitch)
    {
        Report("PairRoutingNearNull", std::format("route {}: same ladder, keep pairRoutingEps {:.3g}", route, in.epsRun), Verdict::Choose,
               (v.epsRef==in.epsRun ? std::string("eps_run is already under the bound: ") : std::string("")) + bound + "; " + plans, std::nullopt, detail);
        return;
    }
    Report("PairRoutingNearNull", std::format("route {}: WOULD SWITCH pairRoutingEps {:.3g} -> {:.3g} (report-only: the run keeps {:.3g})",
                                              route, in.epsRun, v.epsRef, in.epsRun), Verdict::Warn,
           bound+"; "+plans+"; levels only eps_run has: "+Levels(v.onlyRun)+", only eps_ref has: "+Levels(v.onlyRef)
           +".  A level that only eps_run has seats the near-null pairs on a coarse raster, where the measured Hartree quotient moved by Ha "
            "(LiCoO2 DZVP -3.75 vs -1.60 Ha at lambda 1.24e-4; TZV2P failed its SCF).  To route at eps_ref now, state "
            "solid.tolerances.pairRoutingEps", std::nullopt, detail);
}

} // namespace qchem::policy
