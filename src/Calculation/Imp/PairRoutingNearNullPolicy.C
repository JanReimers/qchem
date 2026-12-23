// File: Calculation/Imp/PairRoutingNearNullPolicy.C  POLICY PairRoutingNearNull (qchem.PairRoutingNearNullPolicy).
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

std::string Floor(double f) {return f>0.0 ? std::format("{:.4g} Ha", f) : std::string("none");}

std::string Levels(const std::vector<double>& e)
{
    if (e.empty()) return "none";
    std::string s;
    for (auto [i, x] : std::views::enumerate(e)) s+=(i ? ", " : "")+std::format("{:.4g}", x);
    return s+" Ha";
}
} // anon

double RoutedLevel(double reach, const std::vector<double>& levels)
{
    if (levels.empty()) throw std::invalid_argument("RoutedLevel: an empty level plan");
    double finest=levels.front(), best=std::numeric_limits<double>::infinity();
    for (double e : levels) { finest=std::max(finest, e); if (e>=reach) best=std::min(best, e); }
    return std::isfinite(best) ? best : finest;
}

PairRoutingNearNullVerdict JudgePairRoutingNearNull(const PairRoutingNearNullInputs& in,
                                                    const std::function<RoutingPlan(double)>& planAt,
                                                    const std::function<double(const PrimitivePairClass&, double)>& reachAt)
{
    PairRoutingNearNullVerdict v;
    if (in.route==PairRoute::Stated || !in.notJudged.empty()) return v;
    if (!(in.epsRun>0.0 && in.epsRun<1.0))
        throw std::invalid_argument(std::format("JudgePairRoutingNearNull: the run's routing tolerance {:.3g} is not in (0, 1)", in.epsRun));
    v.judged=true;
    v.bound =NearNullRoutingEps(in.lambdaMin, kNearNullGapScale, kNearNullOperatorScale);
    v.epsRef=std::min(in.epsRun, v.bound);
    const RoutingPlan run=planAt(in.epsRun);
    const RoutingPlan ref=v.epsRef==in.epsRun ? run : planAt(v.epsRef);
    v.levelsRun=run.levels;  v.floorRun=run.floor;
    v.levelsRef=ref.levels;  v.floorRef=ref.floor;
    v.onlyRun=Missing(v.levelsRun, v.levelsRef);
    v.onlyRef=Missing(v.levelsRef, v.levelsRun);
    // THE PAIR CHECK: each pair on its own level at both tolerances, each on its own plan, never below that plan's field floor.
    v.nPairs=in.pairs.size();
    double worstStep=0.0;
    if (!v.levelsRun.empty() && !v.levelsRef.empty())
        for (const PrimitivePairClass& c : in.pairs)
        {
            const double atRun=RoutedLevel(std::max(reachAt(c, in.epsRun), v.floorRun), v.levelsRun);
            const double atRef=v.epsRef==in.epsRun ? atRun : RoutedLevel(std::max(reachAt(c, v.epsRef), v.floorRef), v.levelsRef);
            if (std::abs(atRun-atRef)<=1e-9*std::max(atRun, atRef)) continue;
            v.nMoved++;
            const double step=atRef/atRun;
            if (step>worstStep) { worstStep=step; v.worst=c; v.worstRun=atRun; v.worstRef=atRef; }
        }
    v.wouldSwitch=v.nMoved>0;
    return v;
}

PairRoutingAction ActionFor(const PairRoutingNearNullInputs& in, bool canRemake)
{
    if (in.route!=PairRoute::Derived) return PairRoutingAction::NotApplied;
    return canRemake ? PairRoutingAction::Switch : PairRoutingAction::PreBuilt;
}

void ReportPairRoutingNearNull(const PairRoutingNearNullInputs& in, const PairRoutingNearNullVerdict& v, PairRoutingAction act)
{
    const std::string route=NameOf(in.route);
    qchem::report::json detail=qchem::report::WithUnits({{"route",route},{"epsRun",in.epsRun},{"lambdaMin",in.lambdaMin},{"pairMin",in.pairMin}}, {{"lambdaMin",{"",3}}});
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
    detail["floorRun"]=v.floorRun;           detail["floorRef"]=v.floorRef;
    detail["onlyRun"]=v.onlyRun;             detail["onlyRef"]=v.onlyRef;
    detail["nPairs"]=v.nPairs;               detail["nMoved"]=v.nMoved;
    if (v.nMoved>0) detail["worstMoved"]={{"p",v.worst.p},{"L",v.worst.L},{"levelRun",v.worstRun},{"levelRef",v.worstRef}};
    detail["wouldSwitch"]=v.wouldSwitch;
    const std::string bound=std::format("the bound eps_ref = lambda_min (gap/4) / |H| = {:.3g} x ({:.3g}/4) / {:.3g} = {:.3g} (RIGOROUS formula "
        "NearNullRoutingEps: a routing error is amplified 1/lambda along a near-null direction, held under gap/4; gap and |H| are the CALIBRATIONS "
        "kNearNullGapScale and kNearNullOperatorScale, the setup's stand-ins for the run's own), so eps_ref = min(eps_run {:.3g}, {:.3g}) = {:.3g}",
        in.lambdaMin, kNearNullGapScale, kNearNullOperatorScale, v.bound, in.epsRun, v.bound, v.epsRef);
    const std::string plans=std::format("the ladder's levels at eps_run: {}; at eps_ref: {} (the most diffuse pair product 2 alpha_min {:.4g} "
        "bohr^-2 sets the coarsest level a plan keeps); the router's field floor (RoutingFieldFloor: no pair seated below it) at eps_run: {}; "
        "at eps_ref: {}; each of the basis's {} distinct primitive pairs routed at both, on max(its own spectral reach SpectralReach(p, L, eps), "
        "the floor): {} change level", Levels(v.levelsRun), Levels(v.levelsRef), in.pairMin, Floor(v.floorRun), Floor(v.floorRef), v.nPairs, v.nMoved);
    const std::string worst = v.nMoved==0 ? std::string("")
        : std::format(" (the largest step: p {:.4g} bohr^-2, L {}, from {:.4g} to {:.4g} Ha)", v.worst.p, v.worst.L, v.worstRun, v.worstRef);
    if (!v.wouldSwitch)
    {
        Report("PairRoutingNearNull", std::format("route {}: no pair changes level, keep pairRoutingEps {:.3g}", route, in.epsRun), Verdict::Choose,
               (v.epsRef==in.epsRun ? std::string("eps_run is already under the bound: ") : std::string("")) + bound + "; " + plans, std::nullopt, detail);
        return;
    }
    detail["action"]= act==PairRoutingAction::Switch ? "switch" : act==PairRoutingAction::PreBuilt ? "preBuilt" : "notApplied";
    const std::string why=bound+"; "+plans+worst+"; levels only eps_run has: "+Levels(v.onlyRun)+", only eps_ref has: "+Levels(v.onlyRef)
        +".  A pair seated too coarse at eps_run carries a routing error the near-null directions amplify by 1/lambda: the measured Hartree "
         "quotient moved by Ha (LiCoO2 DZVP -3.75 vs -1.60 Ha at lambda 1.24e-4; TZV2P failed its SCF at the derived 1.47e-4 and converged at "
         "1e-7; Li bcc TZV2P + d + f read -33.6 Ha at lambda 2.45e-6 under the s-pair bound)";
    switch (act)
    {
    case PairRoutingAction::Switch:
        Report("PairRoutingNearNull", std::format("route derived: SWITCHED pairRoutingEps {:.3g} -> {:.3g}, the point is rebuilt at it",
                                                  in.epsRun, v.epsRef), Verdict::Warn,
               why+".  The tighter routing costs about nothing per iteration at fixed grids (measured 1e-3 .. 1e-9 on that deck); a stated "
                   "solid.tolerances.pairRoutingEps wins over this", std::nullopt, detail);
        return;
    case PairRoutingAction::PreBuilt:
        Report("PairRoutingNearNull", std::format("route derived: would switch pairRoutingEps {:.3g} -> {:.3g}, NOT applied (a pre-built basis)",
                                                  in.epsRun, v.epsRef), Verdict::Warn,
               why+".  The molecular basis was handed in pre-built, so it cannot be remade at eps_ref -- To fix this, please build it from a "
                   "basis recipe, or state solid.tolerances.pairRoutingEps", std::nullopt, detail);
        return;
    case PairRoutingAction::NotApplied:
        Report("PairRoutingNearNull", std::format("route {}: would switch pairRoutingEps {:.3g} -> {:.3g}, not applied", route, in.epsRun, v.epsRef),
               Verdict::Warn, why+".  The switch applies to a DERIVED route only (controller 2026-12-18: no calibration-route case in the landing "
               "tiers would switch); this row is the first one -- bring it to OpenWork.  To route at eps_ref, state solid.tolerances.pairRoutingEps",
               std::nullopt, detail);
        return;
    }
}

} // namespace qchem::policy
