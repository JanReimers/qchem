// File: ChargeDensity/Internal/FieldExtrapolators.C  The realizations of the ONE ρ̃ extrapolator (OOD D9): none (Kerker) and Pulay.
//! \file DensityMixing/Internal/FieldExtrapolators.C
//! \brief The realizations of the ONE ρ̃ extrapolator (OOD D9): none (Kerker) and Pulay.
//! \ingroup qcDensityMixing
export module qchem.DensityMixing.Internal.FieldExtrapolators;
import std.compat;
export import qchem.DensityMixing.Internal.FieldMixer;   // FieldExtrapolator, ChannelStep
import qchem.Types;

namespace qchem::DensityMixing { using namespace qchem::ChargeDensity; }   // the density faces I mix (hub qchem.ChargeDensity)
export namespace qchem::DensityMixing
{

//! NO HISTORY: every step hands the staged pairs back unchanged, so each channel's filter steps on its own (in, out).  With a
//! Kerker filter that is Kerker mixing; with G0 = 0 plain linear G-space mixing.  (A memoryless filter is channel-diagonal, so
//! "jointly" and "per channel" are the same operator here: there is nothing to share.)
class NoExtrapolation : public FieldExtrapolator
{
public:
    std::vector<ChannelStep> Extrapolate(std::vector<ChannelStep> staged) override { return staged; }
    void Drop() override {}
    bool HasHistory() const override { return false; }
};

//! \brief PULAY (density-DIIS) over the ρ̃ history of EVERY channel at once.  Keeps, per channel, the fed fields ρ̃_in and the
//! fresh outputs ρ̃_out; each step solves ONE bordered DIIS system (\c qchem.Math.DIIS) over \f$B_{ij}=\sum_c\langle r^{(c)}_i,
//! r^{(c)}_j\rangle\f$ (\c ResidualInnerRe: G = 0 excluded, it is the charge) for the coefficients c (Σc = 1), and hands each
//! channel \f$(\sum_i c_i\tilde\rho_{in,i},\ \sum_i c_i\tilde\rho_{out,i})\f$ for its filter.  doc/SCFStrategyPlan.md §4.
//!
//! PRIMING: the first \a start steps hand back the plain pairs and record NOTHING (history-based mixing is unstable far from the
//! fixed point, so the history starts with linear-regime residuals); the step that ends it is reported once as a hand-off
//! (R1.3).  The raw-raster shadow takes the SAME coefficients once its own history spans the window (a late-activated shadow
//! falls back to the plain pair until the deques align), and is forgotten the step a channel stops answering raw.
class PulayExtrapolation : public FieldExtrapolator
{
public:
    //! \a depth: the history window (>= 1); \a start: the priming steps; \a nChannels: the mixer's channel count.
    PulayExtrapolation(int depth, int start, size_t nChannels) : itsDepth(depth), itsStart(start), itsH(nChannels) {}
    std::vector<ChannelStep> Extrapolate(std::vector<ChannelStep> staged) override;
    void Drop() override;
    std::optional<HandOffRequest> TakeHandOff() override { auto h=std::move(itsHandOff); itsHandOff.reset(); return h; }
    bool HasHistory() const override { return true; }
private:
    //! One channel's history (aligned index-wise; the raw deques only while the shadow is on).
    struct History
    {
        std::deque<ΔG_Map> ins, outs, res;
        std::deque<rvec_t> rawIns, rawOuts;
    };
    int itsDepth, itsStart, itsCount=0;
    std::vector<History> itsH;
    std::optional<HandOffRequest> itsHandOff;   //!< the priming -> history change, until the owner takes it (R1.3)
};

} //namespace
