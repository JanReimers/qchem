// File: Calculation/Imp/ConditioningVerdictPolicy.C  POLICY ConditioningVerdict (qchem.ConditioningVerdictPolicy).
module qchem.ConditioningVerdictPolicy;
import qchem.Policy;
import qchem.Reporting;   // report::json (the row's detail)

namespace qchem::policy
{

double PredictConditioningRaster(double shift, double x, double limit, const std::optional<std::pair<double,double>>& before)
{
    if (!(shift>limit) || !(limit>0.0)) return 0.0;
    double c=kConditioningDecayFloor;
    bool plateau=false;
    if (before && before->first<x && before->second>0.0 && shift>0.0)
    {
        const double slope=std::log(before->second/shift)/(x-before->first);
        if (slope>=kConditioningDecayFloor) c=slope; else plateau=true;   // a slope below the floor: still on the plateau
    }
    const double dx=std::log(shift/limit)/c;
    return x+std::max(dx, plateau ? kConditioningPlateauStep : 0.0);
}

ConditioningDecision JudgeConditioning(const ConditioningInputs& in)
{
    ConditioningDecision d;
    const double limit = in.frontier>0.0 ? in.frontier/kConditioningStabilityMargin : 0.0;
    const bool   aliasBreach = limit>0.0 && in.alias.maxShift>limit;
    const bool   ballBreach  = limit>0.0 && in.ball.maxShift>limit;
    const bool   aliasMiss   = in.target>0.0 && in.alias.occShift>in.target;
    const bool   ballMiss    = in.target>0.0 && in.ball.occShift>in.target;
    const std::string scale = in.frontier>0.0 ? std::format("{} {:.3e} Ha / {} = {:.3e}", in.smeared ? "the smearing width" : "the gap", in.frontier,
                                                            kConditioningStabilityMargin, limit)
                                              : std::string("no frontier to hold (a hole or a metal at kT 0): stability not judged");
    auto reading=[](const char* kind, const NearNullReading& r)
    {
        return std::format("{} pair: max|de_u| {:.3e} Ha at lambda_u {:.3e} ({}; the rigorous bound ||dH||/lambda_u there {:.3e}), sum n_u|de_u| {:.3e} Ha",
                           kind, r.maxShift, r.lambda, r.where.empty() ? std::string("-") : r.where, r.weyl, r.occShift);
    };
    const std::string readings=reading("alias (x + 8)", in.alias)+"; "+reading("density ball", in.ball);
    const qchem::report::json detail=qchem::report::WithUnits({{"alias",{{"maxShift",in.alias.maxShift},{"occShift",in.alias.occShift},{"lambda",in.alias.lambda},{"weyl",in.alias.weyl},{"where",in.alias.where}}},
                                      {"ball",{{"maxShift",in.ball.maxShift},{"occShift",in.ball.occShift},{"lambda",in.ball.lambda},{"weyl",in.ball.weyl},{"where",in.ball.where}}},
                                      {"frontier",in.frontier},{"smeared",in.smeared},{"limit",limit},{"margin",kConditioningStabilityMargin},{"target",in.target},
                                      {"xRun",in.xRun},{"lambdaMin",in.lambdaMin}}, {{"lambdaMin",{"",3}}});
    if (aliasBreach || aliasMiss)
    {
        const double want = aliasBreach ? PredictConditioningRaster(in.alias.maxShift, in.xRun, limit, in.before) : in.xRun+kConditioningPlateauStep;
        if (in.rasterStated)
        {
            if (aliasBreach)
            {
                const std::string why=std::format("the stated raster x {:.3g} moves a near-null level by {:.3e} Ha against {} -- To fix this, please state "
                                  "solid.tolerances.rasterX and vlocRasterX >= {:.3g} (or leave them and accuracy unstated: the pilot sizes them)",
                                  in.xRun, in.alias.maxShift, scale, std::min(want, kConditioningXCap));
                Refuse("ConditioningVerdict", "the stated raster cannot hold the basis's near-null directions", readings+"; "+why);
            }
            Report("ConditioningVerdict", std::format("the stated raster x {:.3g} misses the energy target on the near-null directions", in.xRun), Verdict::Warn,
                   readings+std::format("; target {:.3e} Ha -- raising rasterX to {:.3g} would meet it (the stated value is honoured)", in.target, want),
                   std::nullopt, detail);
        }
        else if (in.xRun>=kConditioningXCap-1e-9)
        {
            if (aliasBreach)
            {
                const std::string why=std::format("at x {:.3g} (the cap {}) a near-null level still moves {:.3e} Ha against {}: the BASIS, not the raster -- its "
                                  "smallest overlap eigenvalue is {:.3e} (the [basis trim] report floor is 1e-6) -- To fix this, please trim the basis "
                                  "(basis.autoTrim, or the contraction trim of OpenWork §3J) or state a basis with fewer near-linear dependencies",
                                  in.xRun, kConditioningXCap, in.alias.maxShift, scale, in.lambdaMin);
                Refuse("ConditioningVerdict", "the raster cap cannot hold the basis's near-null directions", readings+"; "+why);
            }
            d.xRaster=kConditioningXCap;
        }
        else d.xRaster=std::min(want, kConditioningXCap);   // the cap is the last rung; a breach THERE is the basis's (refused above)
    }
    if ((ballBreach || ballMiss) && !in.ballStated) d.ballUp=true;
    const bool acted = d.xRaster>0.0 || d.ballUp;
    std::string decided = acted ? std::string("RAISE:")+(d.xRaster>0.0 ? std::format(" the rasters to x {:.3g} ({})", d.xRaster, aliasBreach ? "stability" : "accuracy") : "")
                                  +(d.ballUp ? std::string(d.xRaster>0.0 ? " and" : "")+" the density ball (x2, "+(ballBreach ? "stability" : "accuracy")+")" : "")
                                : std::string("met: the raster and the ball hold the near-null directions");
    if ((ballBreach || ballMiss) && in.ballStated) decided+="; the STATED ball misses (honoured)";
    qchem::report::json out=detail; out["xRaster"]=d.xRaster; out["ballUp"]=d.ballUp;
    Report("ConditioningVerdict", decided, (ballBreach || ballMiss) && in.ballStated ? Verdict::Warn : Verdict::Choose,
           readings+"; stability against "+scale+std::format("; accuracy against the target {:.3e} Ha", in.target), std::nullopt, out);
    return d;
}

std::string JudgeStatedRasterOnFailure(const NearNullReading& r5, const NearNullReading& r10, double x, double frontier, bool smeared,
                                 double lambdaMin, const std::string& unphysical)
{
    // r10 ~ de(x) (x + 10 is near converged on the decay); r10 - r5 ~ de(x + 5): the pair the prediction fits.
    const double at5=std::fabs(r10.maxShift-r5.maxShift);
    const double limit=frontier>0.0 ? frontier/kConditioningStabilityMargin : 0.0;
    double want = limit>0.0 ? PredictConditioningRaster(std::max(at5, 1e-300), x+5.0, limit, std::pair{x, r10.maxShift}) : 0.0;
    if (want<=0.0) want=x+10.0;   // nothing to compare against at a wrecked iterate: the finest raster measured
    want=std::min(std::max(want, x+5.0), kConditioningXCap);
    const std::string why=std::format("the first iterate was refused on the STATED rasters (x {:.3g}: {}); at that D a near-null overlap direction "
        "(lambda_u {:.3e}; the basis's smallest overlap eigenvalue {:.3e}, the [basis trim] report floor 1e-6) moves {:.3e} Ha against x + 5 and "
        "{:.3e} Ha against x + 10 (the rigorous bound ||dH||/lambda_u there {:.3e}){} -- To fix this, please state solid.tolerances.rasterX >= {:.3g} "
        "and solid.tolerances.vlocRasterX >= {:.3g} (or leave the rasters and accuracy unstated: the pilot sizes them)",
        x, unphysical, r10.lambda, lambdaMin, r5.maxShift, r10.maxShift, r10.weyl,
        frontier>0.0 ? std::format(", against {} {:.3e} Ha / {}", smeared ? "the smearing width" : "the gap", frontier, kConditioningStabilityMargin) : std::string(),
        want, want);
    Report("ConditioningVerdict", "REFUSE: the stated rasters cannot hold the basis's near-null directions", Verdict::Refuse, why, std::nullopt,
           qchem::report::WithUnits({{"x",x},{"shiftAt5",r5.maxShift},{"shiftAt10",r10.maxShift},{"lambda",r10.lambda},{"lambdaMin",lambdaMin},
                                     {"weyl",r10.weyl},{"frontier",frontier},{"predictedX",want}}, {{"lambdaMin",{"",3}}}));
    return "policy ConditioningVerdict: the stated rasters cannot hold the basis's near-null directions -- "+why;
}

std::vector<size_t> NearNullDirections(std::span<const double> ascending, size_t count, double dropFloor)
{
    std::vector<size_t> ks;
    for (size_t k=0;k<ascending.size() && ks.size()<count;k++)
        if (ascending[k]>0.0 && ascending[k]>dropFloor) ks.push_back(k);
    return ks;
}

} // namespace qchem::policy
