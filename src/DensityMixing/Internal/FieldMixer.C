// File: ChargeDensity/Internal/FieldMixer.C  The G-SPACE mixing vocabulary of GSpaceMixer: the mixable FIELD (GField), the
//! \file DensityMixing/Internal/FieldMixer.C
//! \brief The G-SPACE mixing vocabulary of GSpaceMixer: the mixable FIELD (GField), the density's G-space, the per-channel preconditioner
//! (Kerker), the ONE extrapolator face, the raster-space Kerker step and the ΔG_Map arithmetic.
//! \ingroup qcDensityMixing
// density's G-space, the per-channel preconditioner (Kerker), the ONE extrapolator face, the raster-space Kerker step and the
// ΔG_Map arithmetic.  Internal: the only consumers are the mixer, its extrapolators (and their unit tests).
module;
#include <cassert>
export module qchem.DensityMixing.Internal.FieldMixer;
import std.compat;
export import qchem.ChargeDensity;                        // ρ::Project, ΔG_Map + its field algebra
export import qchem.DensityMixing.FourierMixCD;           // FourierMixCD (the field's PRESENTATION as a density)
export import qchem.ReciprocalLattice;                    // KerkerStep's |G|
export import qchem.HandOff;                              // HandOffRequest (FieldExtrapolator::TakeHandOff, R1.3)
export import qchem.BasisSet.G_FieldEvaluator;     // G_SpectralFilter: the raster Kerker step (0.5(f2)), held by DensityGSpace
import qchem.Blaze;                                 // rvec_t / ivec3_t
import qchem.Types;

namespace qchem::DensityMixing { using namespace qchem::ChargeDensity; }   // the density faces I mix (hub qchem.ChargeDensity)
export namespace qchem::DensityMixing
{

// --- The RASTER-SPACE Kerker step (the raw-XC shadow of FourierMixCD::KerkerMix; doc/GPWPlan 0.5(f2)) ---
// rho_mix(r) = rho_in + alpha * F^-1[ G^2/(G^2+G0^2) F(rho_out - rho_in) ] over the FULL box.  The filter is
// a SMOOTH multiplier (no truncation -> no Gibbs), k(0)=0 conserves charge -- identical algebra to the ball
// mix but over every mode the raster represents, so the raw feed's out-of-ball content keeps mixing at k~1.
inline rvec_t RasterKerker(const BasisSet::G_SpectralFilter& ge, const rvec_t& in, const rvec_t& out,
                           double alpha, double G0)
{
    const double G0sq=G0*G0;
    rvec_t delta=out; delta-=in;
    rvec_t mix=in;
    // G=0 -> full mixing, exactly as KerkerStep's fK: with G0=0 (the LINEAR leaf -- the m channel of the
    // (rho,m) basis) the unguarded ratio is 0/0 at G=0, a NaN that rode the raster shadow into the rebuilt
    // channels and v_xc on every polarized Kerker singlet (found 2026-09-20 by GPW_Si.Γ_Imp_Pol_Kerker_eqUnpol).
    mix+=alpha*ge.ApplySpectralFilter(delta, [G0sq](double g2){return (g2>0.0) ? g2/(g2+G0sq) : 1.0;});
    return mix;
}

//! THE MIXABLE ENTITY: a G-space field \f$\tilde f(G)\f$ plus its optional raw-raster shadow.
//!
//! This type exists to make \f$m=\rho_\uparrow-\rho_\downarrow\f$ a FIRST-CLASS SUBJECT OF MIXING (user,
//! 2026-08-08).  A ρ̃ mixer's real precondition was never "a density" -- Kerker and Pulay only ever touched
//! the \c FourierDensity face -- yet they DECLARED \c Mix(cd_t&,...), i.e. a density-matrix-backed density.
//! That wider-than-necessary precondition is precisely what made m unsubstitutable: m has no density matrix,
//! no charge and no positivity, so it could never satisfy a requirement none of those mixers actually had.
//! Naming the true subject fixes it -- ρ and m are now THE SAME TYPE, and any field mixer takes either.
//! (Faking a density instead -- a \c tDM_CD with asserting stubs -- is the anti-pattern this codebase
//! avoids: capabilities live only on the types that have them.)
//!
//! NB the asymmetry is real and deliberate: the mix INPUT is a field (ρ or m equally), while the Fock
//! OUTPUT is genuinely a density -- the Hamiltonian consumes ρ, never m.  So substitutability belongs on
//! the input side, which is where it now lives.
struct GField
{
    ΔG_Map tilde;    //!< \f$\tilde f(G)\f$ on the density fit's G set (\c DensityGSpace)
    rvec_t raster;   //!< the raw-raster shadow (doc/GPWPlan 0.5(f2)); empty = the raw pipeline is off
};

//! The ledger row a mixer's ρ̃ star-average is timed under (its projector's; the Hartree fitter keeps its own).
inline constexpr const char* kMixerStarAverageBucket="mixer: rho-tilde IBZ star-average (SymmetrizeGMap)";

//! \brief THE DENSITY'S G-SPACE, as the ρ̃ mixers consume it (OOD V-MIXER-GBALL, 2026-12-06): what a mixer reads a density's field
//! on, built ONCE by the mixer factory from the run's DENSITY fit (the Hartree ball, \c Orbital_DFT_IBS::CreateCDFitBasisSet) and shared
//! by every leaf and the polarized composition.  Kerker's metric is Hartree's 4π/G², and ρ̃ is the density fit's own coefficients.
//! No mixer holds a fit basis: it consumes these four things and nothing else.  (It was the Vxc fit until 2026-12-06: the user,
//! "The Vxc fitting framework is not a public service for providing {G} balls".)  A record built with only \c recip drives the
//! algebra on hand-made fields (the unit tests); it cannot read a density.
struct DensityGSpace
{
    std::shared_ptr<const BasisSet::PairProjector<dcmplx>> rho;      //!< ρ̃(G) of a density on {G}_ρ; null = no density can be read
    std::shared_ptr<const BasisSet::PairProjector<dcmplx>> raster;   //!< raw ρ_DM on {G}_ρ's raster; null = no raw route (R1.0n/o)
    std::shared_ptr<const BasisSet::G_SpectralFilter>     filter;   //!< the raster's spectral filter (the raw shadow's Kerker); null = none
    ReciprocalLattice                                      recip;    //!< |G| for the Kerker filter and the presented fields' metric
};

//! \brief \a d's field on the mixer's G-space: ρ̃(G), the density's projection onto \a p (\c DensityGSpace::rho; V-ONE-OF-N 3c),
//! and its raw-raster shadow, the density's projection onto \a raster (\c DensityGSpace::raster; R1.0n/o, 2026-11-19).
//! \a raster is null when the run has no raw route (decided once at setup, from the orbital lineage): the shadow is then empty, the
//! raw pipeline off.  A density with no D answers its own raster values, empty when it has none (a seed; the pipeline not yet on).
inline GField FieldOf(const ρ& d, const BasisSet::PairProjector<dcmplx>& p, const BasisSet::PairProjector<dcmplx>* raster)
{
    return {d.Project(p).GMap(), raster ? d.Project(*raster).Vector() : rvec_t{}};
}

//! The result of ONE Kerker step on a field: the mixed map, plus the realized mixing fraction \f$\alpha_{\rm eff}\f$ the
//! mixed density's presentation carries for XC (see \c cDM_Sourced_CD).  (The N4 correction is the MIXER's: it is formed against
//! the LATEST output, which an extrapolated step does not hand the filter -- \c GSpaceMixer.)
struct KerkerStepResult
{
    ΔG_Map mix;              //!< \f$\tilde\rho_{in}+\alpha f_K(\tilde\rho_{out}-\tilde\rho_{in})\f$ over the union of both index sets
    double alphaEff=0.0;     //!< \f$\lVert\tilde\rho_{mix}-\tilde\rho_{in}\rVert_2/\lVert\tilde\rho_{out}-\tilde\rho_{in}\rVert_2\f$; 0 when converged
};

//! THE KERKER STEP, a pure function of fields: \f$\tilde\rho_{mix}(G)=\tilde\rho_{in}(G)+\alpha\,\frac{G^2}{G^2+G_0^2}
//! \,(\tilde\rho_{out}(G)-\tilde\rho_{in}(G))\f$.  \a G0 the Kerker screening wavevector (a.u.\f$^{-1}\f$;
//! \f$G_0\to0\f$ recovers plain linear mixing).  G=0 is mixed at full α (our ρ̃ is a fit-basis PROJECTION whose
//! (0,0,0) coefficient is shape-dependent, not the fixed \f$N/\Omega\f$; freezing it strands the XC's mean
//! density at the seed -- CP2K does the same).  Carries the GPW_KERKER_SPECTRUM residual-spectrum instrument.
KerkerStepResult KerkerStep(const ΔG_Map& in, const ΔG_Map& out, double alpha, double G0, const ReciprocalLattice& recip);

//! Build the PRESENTATION of a mixed field: the FourierMixCD the Fock is driven from, constructed whole from
//! the field the mixer owns and the step's provenance (never edited afterwards).  The N4 correction, when
//! formed, is presented as a field of ~ZERO net charge -- it is a difference of two densities of the same N.
inline std::shared_ptr<FourierMixCD> Present(const GField& f, const ReciprocalLattice& recip, double charge,
                                             const ΔG_Map& corr=ΔG_Map{}, double alphaEff=0.0)
{
    FourierMixCD::Extras x;
    x.raster=f.raster;
    if (!corr.empty()) x.xcCorrection=std::make_shared<const FourierMixCD>(corr, recip, 0.0);
    x.alphaEff=alphaEff;
    return std::make_shared<FourierMixCD>(f.tilde, recip, charge, std::move(x));
}

//! The presentation of a field taken STRAIGHT FROM A D -- a mixer's seed, a re-seat.  With the cusp deficit armed its N4
//! correction rho_mix - rho_out is identically ZERO, but it must be PRESENT: the correction is what routes XC to rho[D]
//! (pin 28; ExactSourceOf), so without it such a field's first Fock fed XC the FITTED rho -- every restart, every re-seat
//! (OpenWork §3 "A CARRIED density's first iteration feeds XC the FITTED rho", 2026-10-28).
inline std::shared_ptr<FourierMixCD> PresentFromD(const GField& f, const ReciprocalLattice& recip, double charge, bool cusp)
{
    return Present(f, recip, charge, cusp ? ΔG_Map(0.0*f.tilde) : ΔG_Map{});
}

//! \brief THE PRECONDITIONER (doc/SCFRobustnessPlan.md R1.4, OOD D9): residual -> per-channel filter -> the step.
//!
//! The Kerker filter \f$\alpha\,G^2/(G^2+G_0^2)\f$ is NOT a history -- it is memoryless and channel-diagonal -- so it is
//! a value each CHANNEL of \c GSpaceMixer holds and applies to whatever pair the ONE extrapolator hands it (the plain pair
//! while priming, the extrapolated pair after), never a mixer of its own.  G0 = 0 is the linear filter (the (ρ,m) basis's m channel).
//! It reads fields on the DENSITY's G-space (\c DensityGSpace, OOD V-MIXER-GBALL), handed in by the factory.
class KerkerPreconditioner
{
public:
    KerkerPreconditioner(double relax, double G0, DensityGSpace g) : itsRelax(relax), itsG0(G0), itsG(std::move(g)) {}
    //! \a d's field on this mixer's G-space: ρ̃(G) and its raster shadow.  A preconditioner built with no ρ̃ projector (a unit test
    //! driving the algebra on hand-made fields) cannot answer.
    GField FieldOf(const ρ& d) const
    {
        if (!itsG.rho) throw std::logic_error("KerkerPreconditioner::FieldOf: built with no ρ̃ projector, so it has no G-space to project onto");
        return DensityMixing::FieldOf(d, *itsG.rho, itsG.raster.get());
    }
    //! The filtered step on the (in, out) pair the extrapolator chose (\c KerkerStep).
    KerkerStepResult Step(const ΔG_Map& in, const ΔG_Map& out) const { return KerkerStep(in, out, itsRelax, itsG0, itsG.recip); }
    //! The raster shadow's evaluator, or nullptr when the G-space cannot raster (⇒ the raw pipeline is off).
    const BasisSet::G_SpectralFilter* RasterEvaluator() const { return itsG.filter.get(); }
    //! The same filtered step on the raster shadow (\c RasterKerker).  Only with a \c RasterEvaluator.
    rvec_t RasterStep(const rvec_t& in, const rvec_t& out) const
    { assert(RasterEvaluator()); return RasterKerker(*RasterEvaluator(), in, out, itsRelax, itsG0); }
    double                   Relax()      const { return itsRelax; }
    bool                     HasGFilter() const { return itsG0>0.0; }   //!< G0 = 0 is the linear filter
    const ReciprocalLattice& Recip()      const [[clang::lifetimebound]] { return itsG.recip; }
private:
    double itsRelax, itsG0;
    DensityGSpace itsG;   //!< shared projectors: a preconditioner is copyable
};

//! \brief ONE CHANNEL'S STAGED STEP: the pair a channel hands the extrapolator, and the pair the extrapolator hands back for the
//! channel's filter.  Staged: \a in = the channel's running field, \a out = the fresh output, \a res = out - in; the raster pair is
//! the shadow's (\a raw = the channel's raw pipeline is on this step).  Handed back: the same fields, or their extrapolations.
struct ChannelStep
{
    ΔG_Map in, out, res;
    rvec_t rawIn, rawOut;
    bool   raw=false;
};

//! \brief THE EXTRAPOLATOR (OOD D9): the ONE object that turns a residual HISTORY into the pair each channel's filter steps on.
//!
//! It spans EVERY channel of the run at once, so there is one history and one coefficient vector by construction -- the
//! property the MnO ejections taught (doc/SymmetryUpgradePlan.md §7 step 7: two per-channel fits give \f$c^\uparrow\neq
//! c^\downarrow\f$ and synthesise a moment that never occurred on the trajectory).  The joint inner product is the sum over
//! channels, \f$B_{ij}=\sum_c\langle r^{(c)}_i,r^{(c)}_j\rangle\f$: spin is just another irrep, exactly as the Fock-space DIIS
//! sums its B over spatial irreps.  A memoryless filter needs none of this: it is the channel's \c KerkerPreconditioner.
//! Realizations: \c NoExtrapolation (the plain pair: Kerker), \c PulayExtrapolation; a Broyden is a drop-in.
class FieldExtrapolator
{
public:
    virtual ~FieldExtrapolator() {}
    //! Absorb this step's \a staged pairs (one per channel, in the mixer's channel order) into the history, and hand back the
    //! pairs the filters step on: the staged ones unchanged (no history yet, priming), or every channel's extrapolation
    //! with ONE coefficient vector.
    virtual std::vector<ChannelStep> Extrapolate(std::vector<ChannelStep> staged) = 0;
    //! The density moved under the mixer (\c tDensityMixer::Reseat): forget the history and restart any priming.  Its residuals
    //! were measured about densities the run has LEFT; extrapolating through them would step toward a mixture of stale states.
    virtual void Drop() = 0;
    //! R1.3: a regime change inside the extrapolator (priming giving way to the history), until the owner takes it.
    virtual std::optional<HandOffRequest> TakeHandOff() { return std::nullopt; }
    //! Does it extrapolate at all?  Client: the mixer's trace tag ("Ker" vs "Pul+K"), so the column names the recipe.
    virtual bool HasHistory() const = 0;
};

//! s*(a + sign*b) for the raster shadows, empty unless BOTH arms answer on the same raster.
inline rvec_t RawCombine(const rvec_t& a, const rvec_t& b, double sign, double s)
{
    if (a.size()==0 || a.size()!=b.size()) return rvec_t{};
    rvec_t r=a; r+=sign*b; r*=s;
    return r;
}
//! The Pulay RESIDUAL metric \f$\mathrm{Re}\sum_{G\neq0}\overline{a_G}\,b_G\f$ -- G=0 is excluded because it is
//! never part of the mix's residual (the (0,0,0) coefficient is the charge, fixed by construction).  A
//! mixer-specific inner product, which is why it is here and not with the field algebra in PairProjection.
inline double ResidualInnerRe(const ΔG_Map& a, const ΔG_Map& b)
{
    double s=0.0;
    for (const auto& [k,v]:a)
    {
        if (k==ivec3_t(0,0,0)) continue;
        auto it=b.find(k);
        if (it!=b.end()) s+=std::real(std::conj(v)*it->second);
    }
    return s;
}

} //namespace
