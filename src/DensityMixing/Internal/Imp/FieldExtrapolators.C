// File: ChargeDensity/Internal/Imp/FieldExtrapolators.C  The Pulay extrapolation over every channel's ρ̃ history.
module;
#include <cassert>
module qchem.DensityMixing.Internal.FieldExtrapolators;
import qchem.Math.DIIS;                             // the shared Pulay/DIIS bordered-solve engine
import qchem.Blaze;                                 // rsmat_t + blazem::zero
import qchem.Types;

namespace qchem::DensityMixing
{
using namespace qchem::ChargeDensity;   // the density faces I mix (hub qchem.ChargeDensity)

std::vector<ChannelStep> PulayExtrapolation::Extrapolate(std::vector<ChannelStep> staged)
{
    if (staged.size()!=itsH.size())
        throw std::logic_error("PulayExtrapolation: "+std::to_string(staged.size())+" channels staged, the history spans "
                               +std::to_string(itsH.size()));
    for (size_t ch=0;ch<staged.size();++ch)                         // a channel that stopped answering raw forgets its shadow
        if (!staged[ch].raw) { itsH[ch].rawIns.clear(); itsH[ch].rawOuts.clear(); }
    if (++itsCount<=itsStart) return staged;                        // priming: no history, the plain pairs
    if (itsStart>0 && itsCount==itsStart+1)                         // R1.3: the priming regime gives way to the history
        itsHandOff=HandOffRequest{"Kerker priming", "Pulay history (depth "+std::to_string(itsDepth)+")",
                                  "pulayStart "+std::to_string(itsStart)+" priming steps done"};
    for (size_t ch=0;ch<staged.size();++ch)                         // grow every channel's history, prune to `depth`
    {
        History& h=itsH[ch];
        const ChannelStep& s=staged[ch];
        h.ins.push_back(s.in); h.outs.push_back(s.out); h.res.push_back(s.res);
        if (s.raw) { h.rawIns.push_back(s.rawIn); h.rawOuts.push_back(s.rawOut); }
        while ((int)h.res.size()>itsDepth) { h.ins.pop_front(); h.outs.pop_front(); h.res.pop_front(); }
        while (h.rawIns.size()>h.res.size()) { h.rawIns.pop_front(); h.rawOuts.pop_front(); }
    }
    const size_t n=itsH[0].res.size();
    if (n<2) return staged;                                         // not enough history yet: the plain pairs
    // ONE B summed over the channels, in channel order (each channel's block built whole, then added).
    rsmat_t B=blazem::zero<double>(n);
    for (const History& h : itsH)
    {
        assert(h.res.size()==n && "PulayExtrapolation: the channels' histories are out of step");
        rsmat_t Bc=blazem::zero<double>(n);                         // B_ij = <res_i, res_j> (symmetric)
        for (size_t i=0;i<n;++i)
            for (size_t j=i;j<n;++j) Bc(i,j)=ResidualInnerRe(h.res[i],h.res[j]);
        B+=Bc;
    }
    const rvec_t c=qchem::Math::DIIS::Coefficients(qchem::Math::DIIS::Bordered(B));
    for (size_t ch=0;ch<staged.size();++ch)                         // ONE coefficient vector for every channel
    {
        const History& h=itsH[ch];
        ChannelStep& s=staged[ch];
        s.in =LinearCombination(h.ins ,c);                          // ρ̃_in*  = Σ cᵢ ρ̃_inᵢ
        s.out=LinearCombination(h.outs,c);                          // ρ̃_out* = Σ cᵢ ρ̃_outᵢ
        if (s.raw && h.rawIns.size()==c.size())                     // the shadow, once its history spans the window
        {
            s.rawIn =c[0]*h.rawIns[0];  for (size_t i=1;i<c.size();++i) s.rawIn +=c[i]*h.rawIns[i];
            s.rawOut=c[0]*h.rawOuts[0]; for (size_t i=1;i<c.size();++i) s.rawOut+=c[i]*h.rawOuts[i];
        }
    }
    return staged;
}

void PulayExtrapolation::Drop()
{
    for (History& h : itsH) h=History{};
    itsCount=0;
}

} //namespace
