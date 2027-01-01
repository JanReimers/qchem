// File: src/Calculation/Imp/Climb.C  The bodies of qchem.Climb (the interface says why one engine, and what is where).
module qchem.Climb;
import std.compat;
import qchem.Reporting;

namespace qchem
{

//==================================================================================================================================
//  THE MODELS
//==================================================================================================================================

namespace
{
//! \a num / \a den for two differences (both >= 0) as a step reports it: infinite over a zero \a den, and 0 for 0/0, two rungs that saw no change.
//! The floor matters although the branch already excludes 0: the optimizer divides first and discards after, and a discarded 0/0 still trips
//! the NaN trap (doc/Records/FPTrap.md).
double Ratio(double num, double den)
{
    if (den>0.0) return num/std::max(den, std::numeric_limits<double>::min());
    return num>0.0 ? std::numeric_limits<double>::infinity() : 0.0;
}
}

double ClimbTailEstimate(double d, std::optional<double> dBelow)
{
    const double below=dBelow.value_or(0.0);   // read once: the unset optional's bytes used to reach the division the optimizer moved up
    if (d<below) return d/(1.0-Ratio(d, below));
    return d;
}

double ClimbLookAheadEstimate(double d1, double d2)
{
    if (d2<d1) return d1/(1.0-Ratio(d2, d1));
    return std::numeric_limits<double>::infinity();
}

double ClimbChainEstimate(const std::vector<double>& d)
{
    double measured=0.0;
    for (size_t k=0;k+1<d.size();++k)
    {
        if (d[k+1]<d[k]) return measured+d[k]/(1.0-Ratio(d[k+1], d[k]));
        measured+=d[k];
    }
    return std::numeric_limits<double>::infinity();
}

double ClimbErrorSum(const std::vector<double>& estimates) {return std::accumulate(estimates.begin(), estimates.end(), 0.0);}

double SumRoundoff(double nTerms, double scale)
{
    return std::sqrt(std::max(nTerms, 1.0))*std::numeric_limits<double>::epsilon()*std::fabs(scale);
}

namespace
{
//! ln of an annulus reading under the rate model, less ln A: ln(e^{-b c1} - e^{-b c2}) = -b c1 + ln(1 - e^{-b (c2 - c1)}).
double LnAnnulus(const RateReading& r, double b) {return -b*r.c1+std::log(-std::expm1(-b*(r.c2-r.c1)));}
}

std::optional<RateTail> FitRateTail(const RateReading& lo, const RateReading& hi)
{
    if (!(lo.c2>lo.c1) || !(hi.c2>hi.c1) || !(hi.c1>lo.c1)) return std::nullopt;   // hi must be further out
    if (lo.atRoundoff || hi.atRoundoff) return std::nullopt;
    if (!(hi.d<lo.d)) return std::nullopt;
    const double want=std::log(lo.d/hi.d);
    auto f=[&](double b){return LnAnnulus(lo,b)-LnAnnulus(hi,b)-want;};   // increasing in b: the further annulus falls faster
    double a=1e-9, z=1e3;
    if (f(a)>=0.0 || f(z)<=0.0) return std::nullopt;   // the ratio is under what any positive rate gives, or beyond any sane rate
    for (int i=0;i<200 && z-a>1e-12*z;i++) { const double m=0.5*(a+z); (f(m)<0.0 ? a : z)=m; }
    const double b=0.5*(a+z);
    return RateTail{.A=hi.d*std::exp(-LnAnnulus(hi,b)), .b=b};
}

std::optional<RateTail> LatestRateTail(const std::vector<RateReading>& readings)
{
    std::optional<RateTail> model;
    for (size_t j=readings.size(); j-->0 && !model;)
        for (size_t i=j; i-->0 && !model;)
            model=FitRateTail(readings[i], readings[j]);
    return model;
}

double RateTailEstimate(const RateReading& r, double b)
{
    if (b<=0.0) return r.d;
    return r.d/(-std::expm1(-b*(r.c2-r.c1)));
}

//==================================================================================================================================
//  THE CLIMB
//==================================================================================================================================

namespace
{
using End=ClimbResult::End;

//! The differences a ChainLookPast step measured, in order: d1 (\a d, this round's), d2 (its look past), then each further look.
std::vector<double> Chain(double d, const ClimbStep& s)
{
    std::vector<double> c={d, s.beyondDelivered};
    for (const auto& f : s.further) c.push_back(f.delivered);
    return c;
}
//! The chain's last look past is at its roundoff: it saw no change, so the estimate is the chain's sum (no ratio formed).
bool LastAtRoundoff(const ClimbStep& s) {return s.further.empty() ? s.beyondAtRoundoff : s.further.back().atRoundoff;}
double Sum(const std::vector<double>& c) {double t=0.0; for (double x : c) t+=x; return t;}

using Proposal=RateProposal;
} // namespace

RateProposal ProposeRate(const std::vector<RateReading>& readings, double lastOver, const ClimbRules& rules)
{
    RateProposal p;
    const std::optional<RateTail> model=LatestRateTail(readings);
    const double lo=rules.rateMinStep*lastOver, hi=2.0*lastOver;
    if (model)
    {
        p.model=model;
        const double need=model->Need(rules.target);
        p.need=need;
        const double want=rules.rateMargin*need;
        p.c=std::clamp(std::min(want, 2.0*need), lo, hi);
        std::ostringstream os;
        os<<std::setprecision(3)<<"the rate measured at this D, b "<<model->b<<" per unit C, predicts the ball meets at C "<<need<<"; x "
          <<rules.rateMargin<<" margin"<<(p.c==hi ? ", capped at one doubling of the last ball over" : p.c==lo ? ", raised to the smallest step" : "");
        p.why=os.str();
    }
    else
    {
        p.c=hi;
        p.why="no rate measured at this D yet (one reading above roundoff): the ball doubles";
    }
    if (rules.rateQuantum>0.0) p.c=std::ceil(p.c/rules.rateQuantum-1e-9)*rules.rateQuantum;
    return p;
}

namespace
{

//! One climb: the engine's state over its axes, kept between the per-axis climbs of a PerAxis stop (each pair measured once).
struct Engine
{
    ClimbClient&                  client;
    const ClimbRules&             rules;
    const std::vector<ClimbStep>& carried;
    const std::optional<ClimbSeed>& seed;
    const ClimbPoint&             start;
    const std::vector<ClimbAxis>& axes;
    ClimbResult&                  out;

    struct Measured {ClimbPoint a, b; ClimbDifference d;};
    std::vector<Measured> measured;
    std::vector<std::vector<RateReading>> readings;   // per axis: the MeasuredRate readings at this D, in order
    std::optional<Proposal> lastProposal;              // the MeasuredRate axis's last proposal (the raise it led to)

    std::string Name(const ClimbPoint& p) const {return client.Name(p);}
    bool JudgesTheSum() const {return rules.judge==ClimbRules::Judge::Sum;}
    //! The order the axes are read in.  Under Judge::Sum the axes with one reference come first: an axis that looks past decides how far to
    //! look from what the others leave of the target.
    std::vector<size_t> ReadingOrder(const std::vector<size_t>& active) const
    {
        std::vector<size_t> order=active;
        if (JudgesTheSum()) std::stable_partition(order.begin(), order.end(), [&](size_t a){return axes[a].model!=ClimbTailModel::ChainLookPast;});
        return order;
    }
    //! What \a step was judged against, as the why texts spell it.
    std::string Allowed(const ClimbStep& step) const
    {
        std::ostringstream os;
        os<<std::scientific<<std::setprecision(2);
        if (step.allowance==rules.target) os<<"the target "<<rules.target;
        else os<<"the "<<step.allowance<<" the other axis's estimate leaves of the target "<<rules.target;
        return os.str();
    }
    const std::function<void(const ClimbStep&)>* onStep=nullptr;
    void Record(const ClimbStep& step) {out.steps.push_back(step); if (onStep && *onStep) (*onStep)(out.steps.back());}

    //! The distance, each pair once; nothing when the client refused it (out.refusal says why).  THROWS on an empty certificate.
    std::optional<ClimbDifference> Dist(const ClimbPoint& a, const ClimbPoint& b)
    {
        for (const auto& m : measured) if (m.a==a && m.b==b) return m.d;
        RequireDistinct(a, b);
        auto r=client.Distance(a, b);
        if (!r) { out.refusal=r.Error(); return std::nullopt; }
        // A NaN distance compares false against every target, so the axis would read SETTLED (est > target is false): a term went NaN on one
        // of the two grids, and no raise answers that.  Said here, for every client (D-NAN-SWALLOW-PROD).
        if (std::isnan(r->delivered))
            throw std::runtime_error("Climb: the distance between "+Name(a)+" and "+Name(b)+" is NaN -- a term went NaN on one of the two grids");
        measured.push_back({a, b, *r});
        return *r;
    }
    void RequireDistinct(const ClimbPoint& a, const ClimbPoint& b) const
    {
        if (client.Identity(a)==client.Identity(b))
            throw std::logic_error("Climb: "+Name(a)+" and "+Name(b)+" reach the same grid (identity "+client.Identity(a)+"): an empty "
                                   "certificate is never a reading (controller ruling 2026-12-11)");
    }
    //! The point above \a at on \a axis.  On a ladder, a rung reaching the same grid as the one below is SKIPPED (an empty certificate),
    //! each skip recorded in \a skips; a MeasuredRate axis's reference is the client's choice, read as it is.
    Outcome<ClimbPoint, ClimbRungMissing> Above(const ClimbPoint& at, size_t a, std::vector<ClimbStep::Skip>& skips)
    {
        Outcome<ClimbPoint, ClimbRungMissing> up=client.Above(at, a);
        if (axes[a].model==ClimbTailModel::MeasuredRate) return up;
        const std::string id=client.Identity(at);
        while (up && client.Identity(*up)==id)
        {
            skips.push_back({*up, Name(*up)+" skipped: same identity as "+Name(at)});
            up=client.Above(*up, a);
        }
        return up;
    }
    //! The previous round's audit of this rung pair on a ChainLookPast axis, if it formed a ratio (its own, or one it carried in turn).
    const ClimbStep* CarriedFor(size_t a, const ClimbPoint& rung, const ClimbPoint& ref) const
    {
        for (const auto& p : carried)
            if (p.axis==a && p.rung==rung && p.reference==ref && (p.beyond || p.below>0.0 || p.openAtEnd)) return &p;
        return nullptr;
    }

    //! \brief RULE (A): \a step's chain of looks past \a cur is OPEN at \a last -- no ratio converged, the measured \a sum is under the target, and
    //! no rung past \a last can be measured (\a stoppedBy: the client's account; none: the ladder's end).  Marks the step and returns the why.
    std::string OpenAtEnd(ClimbStep& step, const ClimbAxis& axis, const ClimbPoint& cur, const ClimbPoint& last, double sum,
                          const std::optional<ClimbRungMissing>& stoppedBy, size_t a)
    {
        step.openAtEnd=true;
        step.measuredSum=sum;
        step.openLast=last;
        step.openAt = stoppedBy ? stoppedBy->account : std::string("the ladder's end");
        step.openFrom=rules.round;
        if (stoppedBy && stoppedBy->at) {out.missingAt={a, *stoppedBy->at}; step.openMissingAt=*stoppedBy->at;}
        std::ostringstream os;
        os<<std::scientific<<std::setprecision(2)<<"the "<<axis.name<<" axis's chain of looks past "<<Name(cur)<<" is open at "<<Name(last)
          <<(stoppedBy ? " ("+stoppedBy->account+")" : std::string(" (the ladder's end)"))<<": it cannot look past "<<Name(last)
          <<", no ratio converged (the tail is OPEN), so "<<Name(cur)<<" is UNAUDITED -- its error is at least the measured sum "<<sum
          <<" (under "<<Allowed(step)<<"), and a raise could not certify either";
        return os.str();
    }

    //! \brief THE EARLY BOUND (\c ClimbRules::EarlyBound, user ruling 2026-12-13): before looking past \a last, with the differences \a chain
    //! measured so far, does sum + (rungs above \a last) x max stay under the target?  Nothing: look past.  True: the axis ended OPEN
    //! (Unaudited; \a ended says why).  False: the bound is the tail estimate (Settles; \a step carries it).
    std::optional<bool> EarlyStop(ClimbStep& step, const ClimbAxis& axis, const ClimbPoint& cur, const ClimbPoint& last,
                                  const std::vector<double>& chain, size_t a, std::string& ended)
    {
        if (rules.earlyBound==ClimbRules::EarlyBound::Off) return std::nullopt;
        const std::optional<int> left=client.RungsAbove(last, a);
        if (!left) return std::nullopt;
        const double maxd=*std::max_element(chain.begin(), chain.end());
        const double bound=Sum(chain)+double(*left)*maxd;
        if (!(bound<=step.allowance)) return std::nullopt;
        step.earlyBound=bound;
        step.rungsLeft=*left;
        std::ostringstream os;
        os<<std::scientific<<std::setprecision(2)<<"the measured sum "<<Sum(chain)<<" + "<<*left<<" rung(s) left x the largest measured difference "
          <<maxd<<" = "<<bound<<" stays under "<<Allowed(step)<<" (assumed: no unmeasured rung jumps by more than that; user ruling 2026-12-13)";
        if (rules.earlyBound==ClimbRules::EarlyBound::Unaudited)
        {
            step.openAtEnd=true; step.measuredSum=Sum(chain); step.openLast=last; step.openFrom=rules.round;
            step.openAt="the early bound: "+os.str();
            step.tailEstimate=std::numeric_limits<double>::infinity();
            ended="the "+axis.name+" axis stops looking past "+Name(last)+": "+os.str()+" -- "+Name(cur)+" is UNAUDITED";
            return true;
        }
        step.tailEstimate=bound;
        return false;
    }

    //! \brief The climb over the axes in \a active from \a from, under at most \a cap raises (0: none): the Joint stop over \a active.
    //! Returns the end; \a from is moved to the point it stopped at, \a raises counts the raises made, \a why the end's reason.
    End ClimbAxes(const std::vector<size_t>& active, ClimbPoint& cur, int cap, int& raises, std::string& why)
    {
        struct Last {ClimbPoint rung; double d;};
        std::vector<std::optional<Last>> before(axes.size());
        bool realizeRate=false;   // the point was raised on a MeasuredRate axis: realize the proposal before measuring it
        size_t rateAxis=0;
        ClimbPoint proposed;      // the raw proposal (what a refusal or the cap hands back)
        for (;;)
        {
            out.missingAt.reset();   // this rung's account only
            if (realizeRate) {proposed=cur; cur=client.Realize(cur, rateAxis); realizeRate=false;}
            std::vector<std::optional<ClimbPoint>> up(axes.size());
            int worstAxis=-1; double worst=0.0;
            std::string ended;   // an axis that cannot be audited: it blocks Settled -- but the OTHER axes still climb
            std::vector<double> estimates(axes.size(), 0.0);   // each audited axis's estimate at this point
            std::vector<char> audited(axes.size(), 0);         // the axes that gave one (an unaudited axis's share of the sum is unknown)
            for (size_t a : ReadingOrder(active))
            {
                const ClimbAxis& axis=axes[a];
                const double spent = JudgesTheSum() ? ClimbErrorSum(estimates) : 0.0;
                ClimbStep step;
                step.rung=cur; step.axis=a; step.axisName=axis.name; step.model=axis.model; step.round=rules.round;
                step.spent=spent;
                step.allowance = spent<=rules.target ? rules.target-spent : rules.target;   // spent over the target: that axis is raised whatever this one reads
                const bool seeded = seed && seed->axis==a && cur==start && readings[a].empty() && axis.model==ClimbTailModel::MeasuredRate;
                double d=0.0, est=0.0;
                if (seeded)
                {
                    RequireDistinct(cur, seed->reference);
                    up[a]=seed->reference;
                    d=seed->d.delivered;
                    est=seed->estimate;
                    step.reference=seed->reference; step.delivered=d; step.roundoff=seed->d.roundoff; step.tailEstimate=est; step.seeded=true;
                    step.atRoundoff=seed->d.AtRoundoff();
                    readings[a].push_back({cur[a], seed->reference[a], d, step.atRoundoff});
                }
                else
                {
                    const auto above=Above(cur, a, step.skips);
                    if (!above)
                    {
                        const ClimbRungMissing& m=above.Error();
                        if (m.ladderEnd) ended="the ladder's "+axis.name+" axis has no rung above "+Name(cur)+", so that axis is unaudited";
                        else
                        {
                            ended="the "+axis.name+" axis has no buildable rung above "+Name(cur)+": "+m.account+", so that axis is unaudited";
                            if (m.at) out.missingAt={a, *m.at};
                        }
                        continue;
                    }
                    up[a]=*above;
                    const std::optional<ClimbDifference> dd=Dist(cur, *up[a]);
                    if (!dd) return Refuse(a, cur, proposed);
                    d=dd->delivered;
                    step.reference=*up[a]; step.delivered=d; step.roundoff=dd->roundoff;
                    if (axis.model==ClimbTailModel::MeasuredRate)
                    {
                        step.atRoundoff=dd->AtRoundoff();
                        const RateReading r{cur[a], (*up[a])[a], d, step.atRoundoff};
                        readings[a].push_back(r);
                        const std::optional<RateTail> m=LatestRateTail(readings[a]);
                        step.rate = m ? m->b : 0.0;
                        est = step.atRoundoff ? d : RateTailEstimate(r, step.rate);
                        if (lastProposal) step.why=lastProposal->why;
                    }
                    else
                    {
                        std::optional<double> dBelow;
                        if (before[a] && before[a]->rung!=cur) dBelow=before[a]->d;
                        est=ClimbTailEstimate(d, dBelow);
                        before[a]=Last{cur, d};
                        if (dBelow) step.below=*dBelow;
                        step.tailEstimate=est;
                        if (axis.model==ClimbTailModel::ChainLookPast)
                        {
                            const bool withoutAConvergingRatio = !dBelow || d>=*dBelow;
                            if (withoutAConvergingRatio && est<=step.allowance)
                                if (const ClimbStep* p=CarriedFor(a, cur, *up[a]))
                                {   // the previous round's other difference on this pair, re-formed with this round's d1
                                    if (p->openAtEnd)
                                    {   // AN OPEN CHAIN CARRIED (controller 2026-12-12, LiCoO2 U0 day 23: every confirming round rebuilt L77 and L89,
                                        // ~320 s each, to re-find a chain open at the ladder's end).  The differences above the rung are the mesh's,
                                        // as for a carried ratio; if this round's d1 with the carried d2..dk still sums under the target, the axis
                                        // ends OPEN again (rule (A)) with no look-past reference built.  A sum over the target looks past as before.
                                        double sum=d+(p->beyond ? p->beyondDelivered : 0.0);
                                        for (const auto& f : p->further) sum+=f.delivered;
                                        if (sum<=step.allowance)
                                        {
                                            step.carried=true;
                                            if (p->beyond) {step.beyond=p->beyond; step.beyondDelivered=p->beyondDelivered; step.beyondAtRoundoff=p->beyondAtRoundoff;
                                                            step.ratio=Ratio(p->beyondDelivered, d); step.further=p->further;}
                                            step.openAtEnd=true; step.measuredSum=sum; step.openLast=p->openLast; step.openAt=p->openAt;
                                            step.openMissingAt=p->openMissingAt; step.openFrom=p->openFrom;
                                            step.tailEstimate=std::numeric_limits<double>::infinity();
                                            if (p->openMissingAt) out.missingAt={a, *p->openMissingAt};
                                            std::ostringstream os;
                                            os<<std::scientific<<std::setprecision(2)<<"the "<<axis.name<<" axis's chain of looks past "<<Name(cur)<<" is open at "
                                              <<Name(p->openLast)<<" ("<<p->openAt<<"): the open chain carried from round "<<p->openFrom<<" (no rung past it, "
                                              <<"measured then), with this round's d1 "<<d<<", measured sum "<<sum<<" under "<<Allowed(step)<<" -- "
                                              <<Name(cur)<<" is UNAUDITED, and no look-past reference is built";
                                            ended=os.str();
                                            Record(step);
                                            continue;
                                        }
                                    }
                                    else if (p->beyond)
                                    {
                                        const std::vector<double> chain=Chain(d, *p);
                                        const double e = LastAtRoundoff(*p) ? Sum(chain) : ClimbChainEstimate(chain);
                                        if (std::isfinite(e)) { step.carried=true; step.ratio=Ratio(p->beyondDelivered, d); est=e; }
                                    }
                                    else if (d<p->below)
                                    {
                                        step.carried=true;
                                        step.ratio=Ratio(d, p->below);
                                        est=ClimbTailEstimate(d, p->below);
                                    }
                                    if (step.carried)
                                    {
                                        if (p->beyond) {step.beyond=p->beyond; step.beyondDelivered=p->beyondDelivered; step.beyondAtRoundoff=p->beyondAtRoundoff; step.further=p->further;}
                                        else            step.below=p->below;
                                        step.tailEstimate=est;
                                    }
                                }
                            // the axis would settle on a lower bound: it measures one rung past -- unless the early bound already holds
                            std::optional<bool> early;
                            if (withoutAConvergingRatio && !step.carried && est<=step.allowance) early=EarlyStop(step, axis, cur, *up[a], {d}, a, ended);
                            if (early && *early) { Record(step); continue; }   // Unaudited: the axis ends OPEN
                            if (early) est=step.tailEstimate;                  // Settles: the bound is the tail estimate
                            if (withoutAConvergingRatio && !step.carried && est<=step.allowance && !early)
                            {
                                const auto past=Above(*up[a], a, step.skips);
                                if (!past)
                                {   // the chain is d1 alone, under the target, with no rung past: RULE (A) at its shortest (a ladder's end, a
                                    // missing rule, or a reference the machine cannot afford -- LiCoO2 on a 30 GB box, L77)
                                    const ClimbRungMissing& m=past.Error();
                                    ended=OpenAtEnd(step, axis, cur, *up[a], d, m.ladderEnd ? std::nullopt : std::optional<ClimbRungMissing>(m), a);
                                    Record(step);
                                    continue;
                                }
                                const std::optional<ClimbDifference> d2=Dist(*up[a], *past);
                                if (!d2) return Refuse(a, cur, proposed);
                                step.beyond=*past;
                                step.beyondDelivered=d2->delivered;
                                step.ratio=Ratio(d2->delivered, d);
                                step.beyondAtRoundoff=d2->AtRoundoff();
                                est = step.beyondAtRoundoff ? d+d2->delivered : ClimbLookAheadEstimate(d, d2->delivered);
                                // No converging ratio yet, but the measured part meets the target: across a rule-family switch r >= 1 is
                                // not a divergent tail, so look one more rung past (ClimbChainEstimate).
                                ClimbPoint last=*past;
                                std::optional<ClimbRungMissing> stoppedBy;   // the chain ran out on a point that cannot be built
                                while (!std::isfinite(est) && Sum(Chain(d, step))<=step.allowance)
                                {
                                    if (const auto stop=EarlyStop(step, axis, cur, last, Chain(d, step), a, ended); stop)
                                    {
                                        if (*stop) break;                    // Unaudited: OPEN (recorded below)
                                        est=step.tailEstimate;              // Settles
                                        break;
                                    }
                                    const auto next=Above(last, a, step.skips);
                                    if (!next) { if (!next.Error().ladderEnd) stoppedBy=next.Error(); break; }
                                    const std::optional<ClimbDifference> dk=Dist(last, *next);
                                    if (!dk) return Refuse(a, cur, proposed);
                                    step.further.push_back({*next, dk->delivered, dk->AtRoundoff()});
                                    est = dk->AtRoundoff() ? Sum(Chain(d, step)) : ClimbChainEstimate(Chain(d, step));
                                    last=*next;
                                }
                                if (step.openAtEnd) { Record(step); continue; }   // the early bound ended it OPEN (Unaudited)
                                step.tailEstimate=est;
                                // RULE (A), THE CHAIN OPEN WHERE NO RUNG FURTHER EXISTS (controller ruling 2026-12-11): no ratio converged, yet
                                // every measured difference sums under the target, and there is no rung past the last look.  A raise could not
                                // certify either -- the raised rung's chain is a SUFFIX of this one (lane A's review), so no ratio in it can
                                // converge -- so the axis ENDS here, unaudited, and says its measured sum.  LiCoO2 PBE k222 (target 4e-5):
                                // 1.84e-7 / 1.85e-7 / 2.28e-7 to L89, sum 6.0e-7; the old raise went L53 -> L77 and needed 9.8 GB.  A sum
                                // OVER the target still raises (NaF PBE).
                                if (!std::isfinite(est))
                                {
                                    const double sum=Sum(Chain(d, step));
                                    if (sum<=step.allowance)
                                    {
                                        ended=OpenAtEnd(step, axis, cur, last, sum, stoppedBy, a);
                                        Record(step);
                                        continue;
                                    }
                                }
                            }
                        }
                    }
                }
                step.tailEstimate=est;
                step.over=est>step.allowance;
                estimates[a]=est; audited[a]=1;
                if (axis.model==ClimbTailModel::MeasuredRate && (step.over || step.seeded)) {out.lastOver=cur[a]; out.lastOverMiss=est;}
                Record(step);
                if (step.over && est>worst) { worst=est; worstAxis=int(a); }
            }
            const bool everyAxisAudited=std::ranges::all_of(active, [&](size_t a){return audited[a]!=0;});
            out.errorSum = everyAxisAudited ? std::optional<double>(ClimbErrorSum(estimates)) : std::nullopt;
            const bool onlyTheSumIsOver = worstAxis>=0 && worst<=rules.target;   // each axis meets the target alone (Judge::Sum only)
            if (onlyTheSumIsOver)
            {   // the axis that carries most of the error is raised; a stated one is not the climb's to raise
                int raise=-1;
                for (size_t a : active) if (up[a] && !axes[a].stated && (raise<0 || estimates[a]>estimates[size_t(raise)])) raise=int(a);
                if (raise>=0) worstAxis=raise;
                out.sumOver.push_back({cur, size_t(worstAxis), estimates, !axes[size_t(worstAxis)].stated});
            }
            if (worstAxis<0)
            {
                why = ended.empty() && lastProposal ? lastProposal->why : ended;
                return ended.empty() ? End::Settled : End::AxisEnd;
            }
            const size_t w=size_t(worstAxis);
            if (axes[w].stated)
            {
                why="the stated "+axes[w].name+" axis is over the target at "+Name(cur)+": audited, never raised";
                return End::StatedOver;
            }
            if (axes[w].model==ClimbTailModel::MeasuredRate)
            {
                lastProposal=ProposeRate(readings[w], out.lastOver, rules);
                cur[w]=lastProposal->c;
                why=lastProposal->why;
                realizeRate=true; rateAxis=w;
            }
            else cur=*up[w];
            ++raises;
            if (cap>0 && raises>=cap) return End::RaiseCap;
        }
    }

    //! A reference refused on \a axis: a MeasuredRate axis goes on at its proposal (the raw one), UNCERTIFIED; any other stops at the last
    //! point measured.
    End Refuse(size_t axis, ClimbPoint& cur, const ClimbPoint& proposed)
    {
        if (axes[axis].model==ClimbTailModel::MeasuredRate && lastProposal && !proposed.empty())
        {
            cur=proposed;
            out.model=lastProposal->model;
            out.predictedTail = out.model ? out.model->Tail(cur[axis]) : 0.0;
        }
        return End::Refused;
    }
};

int Rank(End e)   // the PerAxis climb's end: the worst any axis met
{
    switch (e)
    {
        case End::Settled:    return 0;
        case End::AxisEnd:    return 1;
        case End::StatedOver: return 2;
        case End::RaiseCap:   return 3;
        case End::Refused:    return 4;
        case End::RefusedRun: return 5;
    }
    return 0;
}
} // namespace

std::string NameOf(ClimbTailModel m)
{
    switch (m)
    {
        case ClimbTailModel::SingleDifference: return "SingleDifference";
        case ClimbTailModel::ChainLookPast:    return "ChainLookPast";
        case ClimbTailModel::MeasuredRate:     return "MeasuredRate";
    }
    return "?";
}

std::string NameOf(ClimbResult::End e)
{
    switch (e)
    {
        case End::Settled:    return "Settled";
        case End::AxisEnd:    return "AxisEnd";
        case End::RaiseCap:   return "RaiseCap";
        case End::StatedOver: return "StatedOver";
        case End::Refused:    return "Refused";
        case End::RefusedRun: return "RefusedRun";
    }
    return "?";
}

report::json ClimbStepRecord(const ClimbStep& s, const std::function<std::string(const ClimbPoint&)>& name)
{
    report::json r={{"model", NameOf(s.model)}, {"roundoff", s.roundoff}, {"openAtEnd", s.openAtEnd}, {"measuredSum", s.measuredSum},
                    {"allowance", s.allowance}, {"spent", s.spent},
                    {"carried", s.carried}, {"ratio", s.ratio}, {"below", s.below}, {"seeded", s.seeded}};
    if (s.model==ClimbTailModel::MeasuredRate) {r["rate"]=s.rate; r["atRoundoff"]=s.atRoundoff;}
    if (s.earlyBound>0.0) {r["earlyBound"]=s.earlyBound; r["rungsLeft"]=s.rungsLeft;}
    // HOW the step judged its rung, so a report tells a bound's verdict from a measured ratio's (controller 2026-12-13)
    r["audit"] = s.earlyBound>0.0 ? "earlyBound" : s.openAtEnd ? "openAtEnd" : s.beyond ? (s.carried ? "carriedLookPast" : "lookPast")
               : s.below>0.0 ? (s.carried ? "carriedRatio" : "ratioBelow") : "singleDifference";
    report::json skips=report::json::array();
    for (const auto& k : s.skips) skips.push_back({{"rung", name ? name(k.rung) : std::string()}, {"why", k.why}});
    r["skips"]=skips;
    return r;
}

ClimbResult Climb(ClimbClient& client, const ClimbPoint& start, const ClimbRules& rules, const std::vector<ClimbStep>& carried,
                  const std::optional<ClimbSeed>& seed, const std::function<void(const ClimbStep&)>& onStep)
{
    if (rules.maxRaises<0) throw std::invalid_argument("Climb: maxRaises must be >= 0 (0 = no cap)");
    if (!(rules.target>0.0)) throw std::invalid_argument("Climb: the target must be > 0");
    const std::vector<ClimbAxis>& axes=client.Axes();
    if (axes.empty() || start.size()!=axes.size())
        throw std::invalid_argument("Climb: the start point has "+std::to_string(start.size())+" coordinates for "+std::to_string(axes.size())+" axes");
    if (rules.judge==ClimbRules::Judge::Sum)
    {
        if (rules.stop!=ClimbRules::Stop::Joint) throw std::invalid_argument("Climb: the sum of the axes' errors is judged at ONE point, so it needs the Joint stop");
        for (const auto& a : axes)
            if (a.model==ClimbTailModel::MeasuredRate)
                throw std::invalid_argument("Climb: a MeasuredRate axis proposes for the whole target, so it cannot share one with another axis");
    }
    for (const auto& a : axes)
        if (a.model==ClimbTailModel::MeasuredRate && !(rules.rateMargin>1.0 && rules.rateMargin<=2.0 && rules.rateMinStep>1.0))
            throw std::invalid_argument("Climb: a MeasuredRate axis needs rateMargin in (1, 2] (never more than one doubling past the need) "
                                        "and rateMinStep > 1");
    if (seed && seed->axis>=axes.size()) throw std::invalid_argument("Climb: the seed names no axis");

    ClimbResult out;
    Engine E{client, rules, carried, seed, start, axes, out, {}, std::vector<std::vector<RateReading>>(axes.size()), {}};
    E.onStep=&onStep;
    ClimbPoint cur=start;
    std::vector<size_t> all(axes.size());
    std::iota(all.begin(), all.end(), size_t(0));
    if (rules.stop==ClimbRules::Stop::Joint)
    {
        std::string why;
        out.end=E.ClimbAxes(all, cur, rules.maxRaises, out.raises, why);
        out.why=why;
        out.axisEnd={out.end};
    }
    else
    {
        for (size_t a : all)
        {
            int raises=0;
            std::string why;
            const End e=E.ClimbAxes({a}, cur, rules.maxRaises, raises, why);
            out.raises+=raises;
            out.axisEnd.push_back(e);
            if (Rank(e)>=Rank(out.end)) {out.end=e; if (!why.empty()) out.why=why;}
            if (e==End::Refused) break;
        }
    }
    out.point=cur;
    if ((out.end==End::RaiseCap || out.end==End::Refused) && E.lastProposal) {out.model=E.lastProposal->model; out.why=E.lastProposal->why;}
    // RULE 4: a raised point is admitted before it is handed back -- the run re-converges there.
    if (out.end!=End::StatedOver && out.point!=start)
        if (auto r=client.AdmitRun(out.point)) {out.end=End::RefusedRun; out.refusal=std::move(r);}
    return out;
}

} // namespace qchem
