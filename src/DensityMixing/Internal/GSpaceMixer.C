// File: ChargeDensity/Internal/GSpaceMixer.C  THE ρ̃ MIXER (OOD D9): per-channel preconditioners feeding ONE joint extrapolator.
//! \file DensityMixing/Internal/GSpaceMixer.C
//! \brief THE ρ̃ MIXER (OOD D9): per-channel preconditioners feeding ONE joint extrapolator.
//! \ingroup qcDensityMixing
export module qchem.DensityMixing.Internal.GSpaceMixer;
import std.compat;
export import qchem.DensityMixing.DensityMixer;
export import qchem.DensityMixing.Internal.FieldMixer;       // GField, DensityGSpace, KerkerPreconditioner, FieldExtrapolator
export import qchem.DensityMixing.Internal.PolarizedMixCD;   // PolarizedMixCD, ChannelBasis
import qchem.Types;

namespace qchem::DensityMixing { using namespace qchem::ChargeDensity; }   // the density faces I mix (hub qchem.ChargeDensity)
export namespace qchem::DensityMixing
{

//---------------------------------------------------------------------------------------------------------
//  THE ρ̃ MIXER (D9, lane G 2026-12-12; was KerkerMixer + PulayMixer + PolarizedDensityMixer)
//
//  ONE STEP:  residual (per channel) -> ONE extrapolator (one history, one c over all channels) -> each channel's
//  FILTER on the pair it was handed -> the presentation the next Fock is driven from.  The VASP/QE/CP2K architecture:
//  CP2K's BETA 1.5 is its Kerker preconditioner in front of ONE Broyden history.  The two concepts COMPOSE; they used to be
//  fused (PulayMixer held the filter AND the history, and a polarized run stitched one history out of two leaves' halves).
//
//  THE CHANNELS.  An unpolarized run has one (the density).  A polarized one has two, in a basis (\c ChannelBasis):
//    - (ρ↑, ρ↓): reproduces CP2K's Kerker exactly.  CP2K transforms to (ρ, m) in its mixing DRIVER and runs the same filter
//      and α on both; for a LINEAR filter that is algebraically identical to filtering (ρ↑, ρ↓) per channel.
//    - (ρ, m = ρ↑−ρ↓): lets the two get DIFFERENT filters (Kerker on ρ, plain linear on m; doc/OpenWork.md N5).  Kerker
//      models the Hartree restoring force against long-wavelength CHARGE fluctuations, and m has none.
//  A ρ̃ mixer with ONE map for a polarized run hands the Fock a spin-blind total, so v_xc collapses to the ζ = 0 branch from
//  iteration 1 (MnO, 2026-08-07): the channels are what the XC engine reads (\c PolarizedMixCD).
//
//  WHAT THE HISTORY MAY *NOT* DO (2026-08-10, the MnO ejections; doc/SymmetryUpgradePlan.md §7 step 7).  Splitting the FILTER
//  per channel is free; splitting the HISTORY is not.  Two independent B-solves give c↑ ≠ c↓, and the extrapolated state
//  (Σcᵢ↑ρ↑ᵢ, Σcᵢ↓ρ↓ᵢ) never occurred on the trajectory: each channel conserves its charge, but the MOMENT is an arbitrary
//  combination of history moments (MnO run 27: E −61.25 → −49, m_stag 0.4 → 0.1, recovering, repeating).  Here there is ONE
//  extrapolator over all channels, so the defect cannot be built.
//
//  WHERE PAW JOINS: another mixed quantity (a compensation charge, on-site occupations) is another channel of the ONE
//  extrapolator, with its own filter, and the joint B sums over it.
//---------------------------------------------------------------------------------------------------------

//! What one channel starts from: its filter, its seed field, its charge, and whether IT presents the N4 correction (pin 28).
struct ChannelSpec
{
    KerkerPreconditioner pc;     //!< the channel's filter (and G-space); G0 = 0 is plain linear mixing
    GField               seed;   //!< the running field's starting value, read off the seed density by the factory
    double               charge; //!< the channel's electron count (0 for m)
    bool                 cusp=false;   //!< N4: present rho_mix - rho_out for XC.  (ρ,m): the MIXER forms it per spin, the channels none
};

//! \brief THE ρ̃ MIXER: one or two channels (\c ChannelBasis), each a \c KerkerPreconditioner and the running field it owns, and
//! ONE \c FieldExtrapolator over all of them (\c NoExtrapolation = Kerker, \c PulayExtrapolation = Pulay; a Broyden drops in).
//! THE MIXER OWNS ITS FIELDS (V1.18): each step is arithmetic on them, and the density the Fock sees is a presentation built
//! from the result -- nothing is read back out of a density, nothing deposited into one.
class GSpaceMixer : public tDensityMixer<dcmplx>
{
public:
    //! \a channels: one (\c ChannelBasis::Single) or two (the polarized bases, in the leaf order (↑, ↓) or (ρ, m)); \a x: the one
    //! extrapolator, built for this channel count; \a g: the density's G-space (reads a working density's fields; its recip is the
    //! rebuilt (ρ,m) pair's metric); \a spinCusp: (ρ,m) only, form the N4 correction per SPIN channel (linear in (ρ,m)).
    GSpaceMixer(std::vector<ChannelSpec> channels, std::unique_ptr<FieldExtrapolator> x, DensityGSpace g, ChannelBasis basis,
                bool spinCusp=false);

    //! The density-face step: read the working density's channel fields and \c MixFields them.  The SCF gate is the WORSE channel
    //! (an AFM solution whose total has settled while the staggering still moves is not converged).
    double Mix(const cd_t& working, const cd_t& old) override;
    const ρ* FockDensity(const cd_t& working) const override;
    //! The residual pair (D-MINDRHO): the channels' input fields and the fresh output's, each presented alike (no N4 correction);
    //! a polarized pair is an OWNING channel view (the spin-native quadrature measures both channels).
    ResidualPair ResidualDensities(const cd_t& working) const override;
    //! Each channel takes its field of \a current, the history is dropped and priming restarts.
    bool Reseat(const cd_t& current) override;
    std::optional<HandOffRequest> TakeHandOff() override { return itsX->TakeHandOff(); }
    double      GetRelax  () const override { return itsCh[0].pc.Relax(); }
    //! "Ker" for no history, "Pul+K" / "Pul" for a Pulay history with / without a G filter: the filter is half the recipe.
    const char* Tag       () const override;
    bool        HasGFilter() const override { return itsCh[0].pc.HasGFilter(); }

    // --- the FIELD-level faces: the unit tests drive the algebra on hand-made fields (a G-space with no ρ̃ projector) ---
    //! Fold the fresh channel fields \a out (in the channel basis) into the running ones; returns the worst ‖out − in‖_∞.
    double MixFields(const std::vector<GField>& out);
    //! The running fields become \a current (in the channel basis), presented with no N4 correction (they ARE ρ[D]'s); the
    //! history is dropped.
    void ReseatFields(const std::vector<GField>& current);
    const GField& Field(size_t ch) const [[clang::lifetimebound]] { return itsCh.at(ch).in; }
    //! Channel \a ch's presentation (its field with the N4 correction and alpha_eff).  Client: MixerParity, D9's bit-level gate.
    const FourierMixCD& Presented(size_t ch) const [[clang::lifetimebound]] { return *itsCh.at(ch).mixed; }
    size_t        NumChannels() const { return itsCh.size(); }
    ChannelBasis  Basis() const { return itsBasis; }

private:
    //! One channel: its spec's filter / charge / N4 flag, its running field and that field's presentation.
    struct Channel
    {
        KerkerPreconditioner          pc;
        GField                        in;      //!< THE running mixed field (ρ̃_in for the next step + its raster shadow)
        double                        charge;
        bool                          cusp;
        std::shared_ptr<FourierMixCD> mixed;   //!< its presentation, rebuilt each step (Single / (ρ↑,ρ↓))
    };
    //! The working density's fields in the channel basis, plus its two spin channels' maps ((ρ,m): the N4 outputs).
    struct WorkingFields { std::vector<GField> fields; ΔG_Map up, dn; double qUp=0.0, qDn=0.0; };
    WorkingFields FieldsOf(const ρ& cd) const;
    //! (ρ,m) only: rebuild the spin pair ρ̃_σ = (ρ̃ ± m̃)/2 the Fock consumes from the two running fields, with the per-spin N4
    //! correction against \a outUp / \a outDn (null = none), and re-seat the view on it.
    void RebuildSpinPair(double qUp, double qDn, const ΔG_Map* outUp, const ΔG_Map* outDn) const;
    bool Polarized() const { return itsBasis!=ChannelBasis::Single; }

    std::vector<Channel>               itsCh;
    std::unique_ptr<FieldExtrapolator> itsX;
    DensityGSpace                      itsG;
    ChannelBasis                       itsBasis;
    bool                               itsSpinCusp=false;
    mutable std::shared_ptr<FourierMixCD> itsSpinUp, itsSpinDn;   //!< the rebuilt spin pair ((ρ,m) mode)
    mutable PolarizedMixCD             itsFock;                  //!< the polarized Fock view, re-seated after each mix
};

} //namespace
