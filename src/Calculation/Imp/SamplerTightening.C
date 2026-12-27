// File: Calculation/Imp/SamplerTightening.C  The sampler's record of one SCF and the run's one tightening (the interface says why).
module qchem.SamplerTightening;
import std.compat;

namespace qchem
{

void SamplerTightening::BeginSCF() {itsSCF=SCFRecord{};}

void SamplerTightening::Read(size_t iteration, double deliveredOverTau)
{
    if (!std::isfinite(deliveredOverTau))   // a failed measurement: counted apart, never a size
    {
        if (itsSCF.failed++==0) itsSCF.firstFailed=iteration;
        return;
    }
    itsSCF.worst=std::max(itsSCF.worst, deliveredOverTau);
    if (deliveredOverTau>1.0 && itsSCF.firstOver==0) itsSCF.firstOver=iteration;
}

SamplerTightening::SCFRecord SamplerTightening::EndSCF()
{
    itsSCF.alreadyTightened=itsTightened;
    if (itsSCF.IsOverTarget() && !itsTightened) itsPending=itsSCF.worst;
    return itsSCF;
}

std::optional<SamplerTightening::Tightening> SamplerTightening::AtBoundary()
{
    const double worst=std::exchange(itsPending, 0.0);
    if (!(worst>1.0) || itsTightened) return std::nullopt;
    const double old=itsTauScale;
    itsTauScale=std::min(old, 1.0/(kSamplerTighteningMargin*worst));
    itsTightened=true;
    return Tightening{worst, old, itsTauScale};
}

} // namespace qchem
