// File: ChargeDensity/Internal/Imp/GSpaceMixer.C  The ρ̃ mixer's step: residuals -> one extrapolator -> per-channel filters.
module;
#include <cassert>
module qchem.DensityMixing.Internal.GSpaceMixer;
import qchem.Types;
import qchem.NanMax;   // NanMax / NanMin: a max or min that keeps a NaN (D-NAN-SWALLOW-PROD)

namespace qchem::DensityMixing
{
using namespace qchem::ChargeDensity;   // the density faces I mix (hub qchem.ChargeDensity)

GSpaceMixer::GSpaceMixer(std::vector<ChannelSpec> channels, std::unique_ptr<FieldExtrapolator> x, DensityGSpace g,
                         ChannelBasis basis, bool spinCusp)
    : itsX(std::move(x)), itsG(std::move(g)), itsBasis(basis), itsSpinCusp(spinCusp)
{
    const size_t want = Polarized() ? 2 : 1;
    if (channels.size()!=want)
        throw std::logic_error("GSpaceMixer: "+std::to_string(channels.size())+" channels for a basis that has "+std::to_string(want));
    if (!itsX) throw std::logic_error("GSpaceMixer: no extrapolator (NoExtrapolation is the memoryless one)");
    if (itsSpinCusp && itsBasis!=ChannelBasis::TotalAndMoment)
        throw std::logic_error("GSpaceMixer: the per-spin N4 correction is the (ρ,m) basis's; the other bases present it per channel");
    for (ChannelSpec& s : channels)
    {
        auto presented=PresentFromD(s.seed, s.pc.Recip(), s.charge, s.cusp);   // iteration 0's Fock has a density to be driven from
        itsCh.push_back(Channel{std::move(s.pc), std::move(s.seed), s.charge, s.cusp, std::move(presented)});
    }
    if (Polarized() && itsX->HasHistory())
        std::cerr << "[Pulay] JOINT HISTORY: one B summed over both channels, one coefficient vector "
                  << "(spin is just another irrep)." << std::endl;
}

double GSpaceMixer::MixFields(const std::vector<GField>& out)
{
    if (out.size()!=itsCh.size())
        throw std::logic_error("GSpaceMixer::MixFields: "+std::to_string(out.size())+" fields for "+std::to_string(itsCh.size())+" channels");
    // STAGE: each channel's residual, and its raw-raster shadow (0.5(f2)): it late-activates the first time the output answers raw
    // (a SAD-seeded run's iteration 1) and switches off for the run if a raw answer stops coming or changes raster.
    std::vector<ChannelStep> staged(itsCh.size());
    double resid=0.0;
    for (size_t ch=0;ch<itsCh.size();++ch)
    {
        Channel& c=itsCh[ch];
        ChannelStep& s=staged[ch];
        s.in =c.in.tilde;                                    // ρ̃_in: the field fed to this iteration's Fock
        s.out=out[ch].tilde;
        s.res=s.out-s.in;                                    // the residual ρ̃_out − ρ̃_in
        resid=qchem::NanMax(resid, MaxAbs(s.res));
        // A raw answer with no raster filter is a WIRING defect (R7b): the factory pairs every raw route with its filter, so the shadow
        // is never silently dropped.
        if (out[ch].raster.size() && !c.pc.RasterEvaluator())
            throw std::logic_error("GSpaceMixer::MixFields: channel "+std::to_string(ch)+" was handed a raw raster ("
                                   +std::to_string(out[ch].raster.size())+" points) but its G-space has no raster filter to step it");
        s.raw=out[ch].raster.size()>0;
        if (s.raw && c.in.raster.size()!=out[ch].raster.size()) c.in.raster=out[ch].raster;   // bootstrap / late-activate
        if (!s.raw) c.in.raster=rvec_t{};
        s.rawIn=c.in.raster; s.rawOut=out[ch].raster;
    }
    // ONE extrapolation over every channel, then each channel's FILTER on the pair it was handed.
    const std::vector<ChannelStep> stars=itsX->Extrapolate(std::move(staged));
    for (size_t ch=0;ch<itsCh.size();++ch)
    {
        Channel& c=itsCh[ch];
        const ChannelStep& s=stars[ch];
        KerkerStepResult r=c.pc.Step(s.in, s.out);
        c.in.tilde=std::move(r.mix);
        if (s.raw) c.in.raster=c.pc.RasterStep(s.rawIn, s.rawOut);
        // N4 (pin 28): XC samples rho[D] + (rho_mix - rho_fit), with rho[D] the LATEST output's density matrix -- so the correction
        // is taken against the latest out, NOT the extrapolated out* the filter stepped on (that would leave XC a history-weighted D).
        // At the fixed point mix = out and XC sees rho[D] exactly.  (With no extrapolation out* IS the latest out.)
        ΔG_Map corr;
        if (c.cusp) corr=c.in.tilde-out[ch].tilde;
        c.mixed=Present(c.in, c.pc.Recip(), c.charge, corr, r.alphaEff);
    }
    return resid;
}

void GSpaceMixer::ReseatFields(const std::vector<GField>& current)
{
    if (current.size()!=itsCh.size())
        throw std::logic_error("GSpaceMixer::ReseatFields: "+std::to_string(current.size())+" fields for "+std::to_string(itsCh.size())+" channels");
    for (size_t ch=0;ch<itsCh.size();++ch)
    {
        Channel& c=itsCh[ch];
        c.in=current[ch];
        c.mixed=PresentFromD(c.in, c.pc.Recip(), c.charge, c.cusp);
    }
    itsX->Drop();
}

GSpaceMixer::WorkingFields GSpaceMixer::FieldsOf(const ρ& cd) const
{
    WorkingFields w;
    if (!Polarized()) { w.fields.push_back(itsCh[0].pc.FieldOf(cd)); return w; }
    // The two spin channels THROUGH THE FACE (V1.37).  A working density that does not resolve spin is the mixer's LINEAGE
    // contract broken (one mixer, one density family), so it throws.
    const ρ* up=ChannelOf(&cd, Spin::Up);
    const ρ* dn=ChannelOf(&cd, Spin::Down);
    if (!up || !dn)
        throw std::runtime_error("GSpaceMixer: the working density does not resolve spin -- a per-channel mixer can only be "
                                 "driven with a polarized (Up/Down) density.");
    w.qUp=up->GetTotalCharge(); w.qDn=dn->GetTotalCharge();
    GField gu=itsCh[0].pc.FieldOf(*up), gd=itsCh[0].pc.FieldOf(*dn);
    w.up=std::move(gu.tilde); w.dn=std::move(gd.tilde);
    if (itsBasis==ChannelBasis::SpinChannels) w.fields={GField{w.up, gu.raster}, GField{w.dn, gd.raster}};
    else w.fields={GField{w.up+w.dn, RawCombine(gu.raster,gd.raster,+1.0,1.0)}, GField{w.up-w.dn, RawCombine(gu.raster,gd.raster,-1.0,1.0)}};
    return w;
}

double GSpaceMixer::Mix(const cd_t& working, const cd_t& /*old*/)
{
    const WorkingFields w=FieldsOf(working);
    const double d=MixFields(w.fields);
    if (itsBasis==ChannelBasis::TotalAndMoment) RebuildSpinPair(w.qUp, w.qDn, &w.up, &w.dn);
    return d;
}

bool GSpaceMixer::Reseat(const cd_t& current)
{
    const WorkingFields w=FieldsOf(current);
    ReseatFields(w.fields);
    // (ρ,m): the spin pair's N4 correction is formed against `current` itself -- ~zero, since the field IS ρ[D]'s, but PRESENT:
    // it is what routes XC to ρ[D] (see PresentFromD).
    if (itsBasis==ChannelBasis::TotalAndMoment) RebuildSpinPair(w.qUp, w.qDn, &w.up, &w.dn);
    return true;
}

const ρ* GSpaceMixer::FockDensity(const cd_t& working) const
{
    switch (itsBasis)
    {
    case ChannelBasis::Single: return itsCh[0].mixed.get();
    case ChannelBasis::SpinChannels:
        itsFock.Seat(itsCh[0].mixed.get(), itsCh[1].mixed.get());   // re-seat: each mix presents fresh channels
        return &itsFock;
    case ChannelBasis::TotalAndMoment:
        if (!itsSpinUp)                                             // iteration 1: FockDensity runs BEFORE the first Mix
        {   // the channels were seeded FROM `working`: its spin channels are the output the N4 correction is formed against (~zero)
            const WorkingFields w=FieldsOf(working);
            RebuildSpinPair(w.qUp, w.qDn, &w.up, &w.dn);
        }
        return &itsFock;
    }
    throw std::logic_error("GSpaceMixer::FockDensity: unknown channel basis");
}

GSpaceMixer::ResidualPair GSpaceMixer::ResidualDensities(const cd_t& working) const
{
    if (!Polarized())
    {
        const Channel& c=itsCh[0];
        return {Present(c.in, c.pc.Recip(), c.charge), Present(c.pc.FieldOf(working), c.pc.Recip(), c.charge)};
    }
    const ρ* up=ChannelOf(&working, Spin::Up);
    const ρ* dn=ChannelOf(&working, Spin::Down);
    if (!up || !dn) throw std::runtime_error("GSpaceMixer::ResidualDensities: the working density does not resolve spin");
    const double qUp=up->GetTotalCharge(), qDn=dn->GetTotalCharge();
    auto outUp=Present(itsCh[0].pc.FieldOf(*up), itsG.recip, qUp);
    auto outDn=Present(itsCh[0].pc.FieldOf(*dn), itsG.recip, qDn);
    const GField& a=itsCh[0].in;
    const GField& b=itsCh[1].in;
    std::shared_ptr<FourierMixCD> inUp, inDn;
    if (itsBasis==ChannelBasis::SpinChannels) { inUp=Present(a, itsG.recip, qUp); inDn=Present(b, itsG.recip, qDn); }
    else
    {
        inUp=Present(GField{0.5*(a.tilde+b.tilde), RawCombine(a.raster,b.raster,+1.0,0.5)}, itsG.recip, qUp);
        inDn=Present(GField{0.5*(a.tilde-b.tilde), RawCombine(a.raster,b.raster,-1.0,0.5)}, itsG.recip, qDn);
    }
    return {std::make_shared<OwnedChannelPair>(inUp, inDn), std::make_shared<OwnedChannelPair>(outUp, outDn)};
}

const char* GSpaceMixer::Tag() const
{
    if (!itsX->HasHistory()) return "Ker";
    return HasGFilter() ? "Pul+K" : "Pul";
}

void GSpaceMixer::RebuildSpinPair(double qUp, double qDn, const ΔG_Map* outUp, const ΔG_Map* outDn) const
{
    assert(itsBasis==ChannelBasis::TotalAndMoment);
    const GField& r=itsCh[0].in;   // the channels' own fields -- read, never edited (V1.18)
    const GField& m=itsCh[1].in;
    GField up{0.5*(r.tilde+m.tilde), RawCombine(r.raster,m.raster,+1.0,0.5)};
    GField dn{0.5*(r.tilde-m.tilde), RawCombine(r.raster,m.raster,-1.0,0.5)};
    // N4 per SPIN channel: rho_sigma,mix - rho_sigma,out (linear in (ρ,m), so formed here, not by the channels).
    ΔG_Map corrUp, corrDn;
    if (itsSpinCusp && outUp && outDn) { corrUp=up.tilde-*outUp; corrDn=dn.tilde-*outDn; }
    itsSpinUp=Present(up, itsG.recip, qUp, corrUp);
    itsSpinDn=Present(dn, itsG.recip, qDn, corrDn);
    itsFock.Seat(itsSpinUp.get(), itsSpinDn.get());
}

} //namespace
