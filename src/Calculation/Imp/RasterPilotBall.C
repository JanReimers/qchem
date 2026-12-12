// File: Calculation/Imp/RasterPilotBall.C  The density ball's climb at a fixed D (the interface says why).
module qchem.RasterPilotBall;
import std.compat;

namespace qchem
{

namespace
{
//! ln of a shell reading under the model, less ln A: ln(e^{-b c1} - e^{-b c2}) = -b c1 + ln(1 - e^{-b (c2 - c1)}).
double LnAnnulus(const BallReading& r, double b) {return -b*r.c1+std::log(-std::expm1(-b*(r.c2-r.c1)));}
}

std::optional<BallTail> FitBallTail(const BallReading& lo, const BallReading& hi, double scale)
{
    if (!(lo.c2>lo.c1) || !(hi.c2>hi.c1) || !(hi.c1>lo.c1)) return std::nullopt;   // hi must be further out
    if (BallClimb::AtRoundoff(lo.d, scale) || BallClimb::AtRoundoff(hi.d, scale)) return std::nullopt;
    if (!(hi.d<lo.d)) return std::nullopt;
    const double want=std::log(lo.d/hi.d);
    auto f=[&](double b){return LnAnnulus(lo,b)-LnAnnulus(hi,b)-want;};   // increasing in b: the further shell falls faster
    double a=1e-9, z=1e3;
    if (f(a)>=0.0 || f(z)<=0.0) return std::nullopt;   // the ratio is under what any positive rate gives, or beyond any sane rate
    for (int i=0;i<200 && z-a>1e-12*z;i++) { const double m=0.5*(a+z); (f(m)<0.0 ? a : z)=m; }
    const double b=0.5*(a+z);
    return BallTail{.A=hi.d*std::exp(-LnAnnulus(hi,b)), .b=b};
}

std::optional<BallTail> LatestBallTail(const std::vector<BallReading>& readings, double scale)
{
    std::optional<BallTail> model;
    for (size_t j=readings.size(); j-->0 && !model;)
        for (size_t i=j; i-->0 && !model;)
            model=FitBallTail(readings[i], readings[j], scale);
    return model;
}

double BallTailEstimate(const BallReading& r, double b)
{
    if (b<=0.0) return r.d;
    return r.d/(-std::expm1(-b*(r.c2-r.c1)));
}

BallClimb::Proposal BallClimb::Next(const std::vector<BallReading>& readings, double lastOver, double target, double scale)
{
    Proposal p;
    const std::optional<BallTail> model=LatestBallTail(readings, scale);
    const double lo=kMinStep*lastOver, hi=2.0*lastOver;
    if (model)
    {
        p.model=model;
        p.need=model->Need(target);
        const double want=kMargin*p.need;
        p.c=std::clamp(std::min(want, 2.0*p.need), lo, hi);
        std::ostringstream os;
        os<<std::setprecision(3)<<"the rate measured at this D, b "<<model->b<<" per unit C, predicts the ball meets at C "<<p.need<<"; x "
          <<kMargin<<" margin"<<(p.c==hi ? ", capped at one doubling of the last ball over" : p.c==lo ? ", raised to the smallest step" : "");
        p.why=os.str();
    }
    else
    {
        p.c=hi;
        p.why="no rate measured at this D yet (one reading above roundoff): the ball doubles";
    }
    p.c=std::ceil(p.c*4.0-1e-9)/4.0;   // a quarter step: the ball a deck could state
    return p;
}

void BallClimb::RequireDistinct(const BallReading& r)
{
    if (!(r.c2>r.c1*(1.0+kCoincident)))
        throw std::logic_error("BallClimb: the density-ball pair "+std::to_string(r.c1)+" vs "+std::to_string(r.c2)+" (effective balls) reaches "
                               "no new G shell -- an empty certificate is never a reading (controller ruling 2026-12-11)");
}

BallClimb::Result BallClimb::Climb(const BallReading& first, double firstEstimate, const Reader& read, double target, double scale,
                                   const std::function<void(const Probe&)>& onProbe)
{
    Result res;
    RequireDistinct(first);
    std::vector<BallReading> readings{first};
    res.lastOver=first.c1;
    res.lastOverMiss=firstEstimate;
    for (int probe=0; probe<kMaxProbes; ++probe)
    {
        const Proposal P=Next(readings, res.lastOver, target, scale);
        res.why=P.why;
        const std::optional<BallReading> r=read(P.c);
        if (!r)   // refused on resources: re-converge at the proposal, uncertified
        {
            res.refused=true;
            res.next=P.c;
            res.model=P.model;
            res.predictedTail = P.model ? P.model->Tail(P.c) : 0.0;
            return res;
        }
        RequireDistinct(*r);
        readings.push_back(*r);
        const std::optional<BallTail> m=LatestBallTail(readings, scale);
        Probe pr{.reading=*r, .roundoff=AtRoundoff(r->d, scale), .rate=m ? m->b : 0.0, .why=P.why};
        pr.tailEstimate = pr.roundoff ? r->d : BallTailEstimate(*r, pr.rate);
        pr.meets=pr.tailEstimate<=target;
        res.probes.push_back(pr);
        if (onProbe) onProbe(pr);
        if (pr.meets)
        {
            res.settled=true;
            res.next=r->c1;
            return res;
        }
        res.lastOver=r->c1;
        res.lastOverMiss=pr.tailEstimate;
    }
    const Proposal P=Next(readings, res.lastOver, target, scale);   // out of probes: re-converge at the next proposal, go on next round
    res.next=P.c;
    res.model=P.model;
    res.why=P.why;
    return res;
}

} // namespace qchem
