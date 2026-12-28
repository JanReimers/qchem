// File: Optimize/Internal/Imp/TrustStepperImp.C  The common half of the trust-radius steppers.
module qchem.Optimize.Internal.TrustStepperImp;
import std.compat;
import qchem.Blaze;
import qchem.Reporting;   // a reset after a collapse, into the row its caller opened

namespace qchem::Optimize
{

rvec_t TrustStepperImp::Project(const rvec_t& q, const rvec_t& v) const {return itsProjected ? itsProjected->Project(q, v) : v;}

void TrustStepperImp::Start(const Cost& cost, const rvec_t& q)
{
    itsProjected=dynamic_cast<const Projected*>(&cost);
    itsTrust.Reset();
    Begin(cost, q);
    Keep();
}

Proposal TrustStepperImp::Propose(const rvec_t& q, const CostValue& here)
{
    itsQ=q; itsG=here.gradient; itsValue=here.value;
    Step m=Move(q, here.gradient, itsTrust.Radius());
    itsPredicted=m.predicted; itsLimited=m.limited;
    return {std::move(m.s), itsTrust.Radius(), m.limited};
}

Verdict TrustStepperImp::Tell(const rvec_t& step, const CostValue& there, double noise)
{
    // Learn from the step that was TAKEN, accepted or not (the 6-d bowl from 1.5 bohr: 3 rejections without the rejected steps' curvature, 2 with it, 2026-11-07).
    const rvec_t y=Project(rvec_t(itsQ+step), rvec_t(there.gradient-itsG));
    const double sy=blazem::dot(step, y);
    const bool isCurvature = sy>1e-12*blazem::norm(step)*blazem::norm(y);
    if (isCurvature) Learn(step, y, sy);
    const double slopeChange=0.5*blazem::dot(step, rvec_t(itsG+there.gradient));
    Verdict v=itsTrust.Judge({.change=there.value-itsValue, .slopeChange=slopeChange, .predicted=itsPredicted, .noise=noise, .length=blazem::norm(step), .limited=itsLimited, .learned=isCurvature});
    switch (v.kind)
    {
        case Verdict::Kind::Accept: Keep(); break;
        case Verdict::Kind::Reject: break;
        case Verdict::Kind::Collapsed:
            Restore();
            itsTrust.Reset();
            report::Set("reset", "the model of the last accepted point, and the initial radius");
            break;
    }
    return v;
}

} // namespace qchem::Optimize
