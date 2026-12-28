// File: Optimize/Internal/Imp/TrustRegion.C  The shared trust radius and its noise rules (the header says why).
module qchem.Optimize.Internal.TrustRegion;
import std.compat;
import qchem.Reporting;   // which of the two judged a trial, into the row its caller opened

namespace qchem::Optimize
{

TrustRegion::TrustRegion(const TrustOptions& options) : itsOpts(options), itsRadius(options.initial)
{
    if (!(itsOpts.min>0.0 && itsOpts.min<=itsOpts.initial && itsOpts.initial<=itsOpts.max))
        throw std::invalid_argument("TrustRegion: the radii must satisfy 0 < min <= initial <= max");
}

Verdict TrustRegion::Judge(const Trial& t)
{
    if (t.change>t.noise)   // RULE 1: a rise beyond the noise is a rise, whatever the gradients say
    {
        report::Set("judgedBy", "value");
        // A trial that changed the model changes the next proposal by itself.  One that did not leaves only the radius to do it, and a step
        // already shorter than the radius would come back unchanged unless the cut starts from the step.
        itsRadius=0.25*(t.learned ? itsRadius : std::min(itsRadius, t.length));
        if (itsRadius<itsOpts.min)
            return {Verdict::Kind::Collapsed, std::format("the trust radius fell below {:.3g} after a value rise of {:.3g} (noise bound {:.3g})", itsOpts.min, t.change, t.noise)};
        return {Verdict::Kind::Reject, {}};
    }
    // RULE 2.  The error of the ratio is noise/(|g| radius) from the values, so it grows as the radius shrinks; from the gradients it is (error of g)/|g| at any radius.
    // The slope form is Hager and Zhang's (SIAM J. Optim. 16, 170, §4), who use it in a line search below the value's error.
    const bool predictionIsLostInTheNoise = std::fabs(t.predicted)<=t.noise;
    report::Set("judgedBy", predictionIsLostInTheNoise ? "gradients" : "value");
    const double change = predictionIsLostInTheNoise ? t.slopeChange : t.change;
    const double ratio  = t.predicted<0.0 ? change/t.predicted : 0.0;
    if      (ratio>0.75 && t.limited) itsRadius=std::min(2.0*itsRadius, itsOpts.max);
    else if (ratio<0.25)              itsRadius=std::max(0.5*itsRadius, itsOpts.min);
    return {Verdict::Kind::Accept, {}};
}

} // namespace qchem::Optimize
