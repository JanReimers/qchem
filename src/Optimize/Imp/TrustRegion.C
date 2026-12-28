// File: Optimize/Imp/TrustRegion.C  The shared trust radius and its noise rules (the header says why).
module qchem.Optimize.TrustRegion;
import std.compat;

namespace qchem::Optimize
{

TrustRegion::TrustRegion(const TrustOptions& options) : itsOpts(options), itsRadius(options.initial)
{
    if (!(itsOpts.min>0.0 && itsOpts.min<=itsOpts.initial && itsOpts.initial<=itsOpts.max))
        throw std::invalid_argument("TrustRegion: the radii must satisfy 0 < min <= initial <= max");
}

Verdict TrustRegion::Judge(const Trial& t)
{
    if (t.change>t.noise)   // RULE 1
    {
        // A trial that changed the model changes the next proposal by itself.  One that did not leaves only the radius to do it, and a step
        // already shorter than the radius would come back unchanged unless the cut starts from the step.
        itsRadius=0.25*(t.learned ? itsRadius : std::min(itsRadius, t.length));
        if (itsRadius<itsOpts.min)
            return {Verdict::Kind::Collapsed, std::format("the trust radius fell below {:.3g} after a value rise of {:.3g} (noise bound {:.3g})", itsOpts.min, t.change, t.noise)};
        return {Verdict::Kind::Reject, {}};
    }
    if (std::fabs(t.predicted)>t.noise)   // RULE 2
    {
        const double ratio = t.predicted<0.0 ? t.change/t.predicted : 0.0;
        if      (ratio>0.75 && t.limited) itsRadius=std::min(2.0*itsRadius, itsOpts.max);
        else if (ratio<0.25)            itsRadius=std::max(0.5*itsRadius, itsOpts.min);
    }
    return {Verdict::Kind::Accept, {}};
}

} // namespace qchem::Optimize
