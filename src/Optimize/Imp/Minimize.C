// File: Optimize/Imp/Minimize.C  The Minimize driver.
module qchem.Optimize.Minimize;
import std.compat;
import qchem.Blaze;
import qchem.Reporting;

namespace qchem::Optimize
{

namespace
{
bool IsFinite(const CostValue& v)
{
    if (!std::isfinite(v.value)) return false;
    for (double x : v.gradient) if (!std::isfinite(x)) return false;
    return true;
}
}

size_t Minimum::Steps() const
{
    size_t n=0;
    for (size_t k=1;k<history.size();++k) if (history[k].accepted) ++n;
    return n;
}

Outcome<Minimum, Failure> Minimize(Cost& cost, Stepper& stepper, const StoppingRule& rule, rvec_t q)
{
    using O=Outcome<Minimum, Failure>;
    using Decision=StoppingRule::Decision;
    namespace rpt=qchem::report;
    const size_t n=cost.Dimension();
    if (q.size()!=n) throw std::invalid_argument("Minimize: the start has "+std::to_string(q.size())+" coordinates for the cost's dimension "+std::to_string(n));
    std::vector<Iteration> history;
    auto fail=[&](Failure::Why why, std::string details) {return O::Fail(Failure{why, std::move(details), history, q});};
    if (auto why=stepper.Refuse(cost)) return fail(Failure::Why::MissingCapability, stepper.Name()+": "+*why);

    const auto* projected=dynamic_cast<const Projected*>(&cost);
    const auto* noisy    =dynamic_cast<const ValueNoise*>(&cost);
    auto noise=[&](const rvec_t& x, double v) {return noisy ? noisy->Noise(x, v) : RoundoffNoise(v);};
    // One evaluation, the gradient projected onto the step space.  The CALLER holds the report row open around it (the cost's facts
    // land in it) and around the stepper's verdict.
    auto evaluate=[&](const rvec_t& x, Iteration row, std::string& why)->std::optional<CostValue>
    {
        rpt::Set("step", (long)row.index);
        auto e=cost.Evaluate(x);
        if (!e) { why=e.Error().details; row.accepted=false; rpt::Set("failed", why); history.push_back(row); return std::nullopt; }
        CostValue v=e.TakeValue();
        if (v.gradient.size()!=n) throw std::logic_error("Minimize: the cost returned a gradient of "+std::to_string(v.gradient.size())+" for dimension "+std::to_string(n));
        if (!IsFinite(v))   // one check for every cost and stepper: below, a NaN compares false everywhere, so it would be accepted as a good point
        {
            why=std::format("the value or the gradient is not finite (value {:.3g}, max|g| {:.3g})", v.value, MaxAbs(v.gradient));
            row.value=v.value; row.maxGradient=MaxAbs(v.gradient); row.rmsGradient=RootMeanSquare(v.gradient); row.accepted=false;
            rpt::Set("failed", why); history.push_back(row);
            return std::nullopt;
        }
        if (projected) v.gradient=projected->Project(x, v.gradient);
        row.value=v.value; row.maxGradient=MaxAbs(v.gradient); row.rmsGradient=RootMeanSquare(v.gradient);
        rpt::Set("value", v.value); rpt::Set("maxGradient", row.maxGradient); rpt::Set("rmsGradient", row.rmsGradient);
        rpt::Set("stepLength", row.stepLength); rpt::Set("bound", row.bound); rpt::Set("limited", row.limited);
        history.push_back(row);
        return v;
    };
    auto setAccepted=[&](bool a) {history.back().accepted=a; rpt::Set("accepted", a);};
    auto done=[&](const rvec_t& x, double v) {return O::Ok(Minimum{x, v, history});};

    std::string why;
    std::optional<CostValue> here;
    { rpt::Row r("optimizer"); here=evaluate(q, Iteration{}, why); if (here) setAccepted(true); }
    if (!here) return fail(Failure::Why::Cost, "the starting point: "+why);
    stepper.Start(cost, q);   // before the rule: a run that stops here still hands on the state it was given (CurvatureCarrier)
    switch (rule.Judge({.index=0, .value=here->value, .gradient=here->gradient}))
    {
        case Decision::Converged: return done(q, here->value);
        case Decision::Budget:    return fail(Failure::Why::MaxSteps, "the rule's budget allows no step");
        case Decision::Continue:  break;
    }
    for (size_t index=1;;++index)
    {
        const Proposal p=stepper.Propose(q, *here);
        if (p.step.size()==0)   // nothing can move: the gradient alone decides, as at the start
        {
            if (rule.Judge({.index=index-1, .value=here->value, .gradient=here->gradient})==Decision::Converged) return done(q, here->value);
            return fail(Failure::Why::NothingMoves, std::format("{} has no step to propose, and the gradient (max {:.3g}) does not meet the rule", stepper.Name(), MaxAbs(here->gradient)));
        }
        if (p.step.size()!=n) throw std::logic_error("Minimize: "+stepper.Name()+" proposed a step of "+std::to_string(p.step.size())+" for dimension "+std::to_string(n));
        Iteration row; row.index=index; row.stepLength=blazem::norm(p.step); row.bound=p.bound; row.limited=p.limited;
        const rvec_t q1=q+p.step;
        rpt::Row r("optimizer");
        auto there=evaluate(q1, row, why);
        if (!there) return fail(Failure::Why::Cost, "step "+std::to_string(index)+": "+why);
        const double change=there->value-here->value;
        const Verdict v=stepper.Tell(p.step, *there, noise(q, here->value)+noise(q1, there->value));
        const bool accepted = v.kind==Verdict::Kind::Accept;
        setAccepted(accepted);
        // RULE 3 (§4): every evaluated point is judged, accepted or not.
        const Decision d=rule.Judge({.index=index, .value=there->value, .gradient=there->gradient, .step=&p.step, .valueChange=change});
        if (accepted)
        {
            q=q1; here=std::move(there);
            if (d==Decision::Converged) return done(q, here->value);
        }
        else if (d==Decision::Converged)
            return fail(Failure::Why::GradientDisagrees, std::format("step {}: the gradient meets the rule (max {:.3g}) at a trial {:.3g} above the incumbent, beyond the "
                                                                     "value noise: the gradient's zero is not the value's minimum", index, history.back().maxGradient, change));
        if (v.kind==Verdict::Kind::Collapsed) return fail(Failure::Why::TrustCollapsed, "step "+std::to_string(index)+": "+v.details);
        if (d==Decision::Budget) return fail(Failure::Why::MaxSteps, "not converged after "+std::to_string(index)+" steps");
    }
}

} // namespace qchem::Optimize
