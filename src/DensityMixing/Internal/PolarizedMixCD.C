// File: ChargeDensity/Internal/PolarizedMixCD.C  The polarized ρ̃ mixer's PRESENTATION: two spin channels shown as ONE density
//! \file DensityMixing/Internal/PolarizedMixCD.C
//! \brief The polarized ρ̃ mixer's PRESENTATION: two spin channels shown as ONE density with both faces the framework consumes (Hartree
//! reads the total, the spin-native XC the channels), and the channel basis.
//! \ingroup qcDensityMixing
// with both faces the framework consumes (Hartree reads the total, the spin-native XC the channels), and the channel basis.
module;
#include <cassert>
export module qchem.DensityMixing.Internal.PolarizedMixCD;
import std.compat;
export import qchem.DensityMixing.Internal.FieldMixer;   // FourierMixCD, the field algebra
import qchem.ReciprocalLattice;
import qchem.Types;
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

namespace qchem::DensityMixing { using namespace qchem::ChargeDensity; }   // the density faces I mix (hub qchem.ChargeDensity)
export namespace qchem::DensityMixing
{


//! The polarized ρ̃ Fock density: the two channel mixers' outputs presented as ONE density carrying BOTH
//! faces the framework needs.  Hartree reads the ↑+↓ TOTAL through \c FourierDensity (spin never enters
//! V_H); the spin-native XC engine reads the CHANNELS through \c SpinResolved_CD -- which is precisely
//! what a single-map ρ̃ mixer could not provide.  A non-owning VIEW: the channel densities belong to the
//! leaf mixers, which outlive every Fock build they feed; \c Seat re-points it after each mix.
class PolarizedMixCD
    : public virtual ρ
    , public virtual BasisSet::AnalyticFourier   //!< my Fourier components, the field capability a G-space projector asks (V-ONE-OF-N 3b)
    , public virtual BasisSet::RasterValuedField //!< the summed raw-raster shadow, as the raster projector asks it (R1.0n/o)
    , public virtual SpinResolved_CD
    , public virtual cDM_SourceSink   //!< the driver seats the polarized D here; the view splits it per channel
{
public:
    void Seat(const ρ* up, const ρ* dn) { itsUp=up; itsDn=dn; }

    //! cDM_SourceSink -- split the polarized D into its channels and seat each on the channel it belongs to.
    //! ALIASING shared_ptrs: each channel pointer keeps the PARENT density alive while pointing at the child,
    //! the ownership the channel accessors (raw, non-owning) cannot express on their own -- and a retained
    //! XC source genuinely outlives the call, unlike a mix.  A non-polarized D (the iteration-0 seed) seats
    //! nothing.  Seated on whatever channels the view CURRENTLY presents -- which in (ρ,m) mode are the
    //! rebuilt ones, closing a hole the mixer-side deposit had: it reached the leaves, never the rebuilt pair.
    virtual void SetDMSource(std::shared_ptr<const cDM_CD> dm) const override
    {
        const cDM_CD* up=DM_ChannelOf<dcmplx>(dm.get(), Spin::Up);     // the composite's channel VIEWS (V1.37)
        const cDM_CD* dn=DM_ChannelOf<dcmplx>(dm.get(), Spin::Down);
        if (!up || !dn) return;
        Sink(itsUp).SetDMSource(std::shared_ptr<const cDM_CD>(dm, up));
        Sink(itsDn).SetDMSource(std::shared_ptr<const cDM_CD>(dm, dn));
    }

    //! SpinResolved_CD -- the spin-native XC engine's channel access (the whole point of this class).
    virtual const ρ* GetChannel(const Spin& s) const override
    {
        assert(s!=Spin::None && "PolarizedMixCD::GetChannel: ask for a channel, not the total");
        assert(itsUp && itsDn && "PolarizedMixCD: never seated");
        return s==Spin::Up ? itsUp : itsDn;
    }
    // AnalyticFourier -- the ↑+↓ TOTAL.  ρ̃ is linear, so summing the channels' components IS the total's.
    virtual ΔG_Map FourierComponents() const override
    { return Fourier(itsUp).FourierComponents() + Fourier(itsDn).FourierComponents(); }
    //! RasterValuedField: the channels' shadows summed -- empty (pipeline off) unless BOTH channels answer on the same raster.
    virtual rvec_t RasterValues() const override
    {
        rvec_t u=RasterField(itsUp).RasterValues(), d=RasterField(itsDn).RasterValues();
        if (u.size()==0 || u.size()!=d.size()) return rvec_t{};
        u+=d;
        return u;
    }
    // ScalarFunction<double> / ρ -- the total ρ(r), summed.
    //! Batch evaluation DELEGATES to the channels' batch form.  The inherited default (a loop over the
    //! single-point \c operator() ) would re-walk each channel's ρ̃ map per point and throw away exactly the
    //! flattening + phase-factor hoisting \c FourierMixCD's batch override exists to provide -- and the XC
    //! mesh asks for tens of thousands of points every iteration.
    //! (Spelled as the inherited \c ScalarFunction batch operator: the parallel \c EvalBatch fork this used
    //! to call was deleted by R1.5, precisely so a neutral-face caller cannot miss the fast path.)
    virtual rvec_t operator()(const rvec3vec_t& r) const override
    {
        rvec_t u=(*itsUp)(r);
        u+=(*itsDn)(r);
        return u;
    }
    virtual double  operator()(const rvec3_t& r) const override { return (*itsUp)(r) + (*itsDn)(r); }
    virtual rvec3_t Gradient  (const rvec3_t& r) const override { return itsUp->Gradient(r) + itsDn->Gradient(r); }
    virtual double  GetTotalCharge() const override { return itsUp->GetTotalCharge() + itsDn->GetTotalCharge(); }
    //! Read-only VIEW: scaling belongs to the channels the leaf mixers own, never to their presentation.
    virtual void    ReScale(double) override { assert(false && "PolarizedMixCD is a read-only view of the mixers' channels"); }
    //! Self-maintaining logical-clock serial.  DERIVED from the channels' serials rather than stamped in
    //! \c Seat on purpose: a mixer frees its old channel density and allocates the new one, which can land at
    //! the SAME address, so pointer identity is not a safe change detector — that is exactly the stale-cache
    //! failure [[project_hamiltonian_dynamic_cache_bug]] cured by moving to serials.  Channel serials come
    //! from the one global counter, so they are unique and never reused.
    virtual size_t Version() const override
    {
        const size_t u=itsUp->Version(), d=itsDn->Version();
        if (u!=itsUpV || d!=itsDnV) { itsUpV=u; itsDnV=d; itsVersion=NextDensityVersion(); }
        return itsVersion;
    }
private:
    //! The channel's Fourier components -- a ρ̃ mixer's output (a FourierMixCD) always has them.
    static const BasisSet::AnalyticFourier& Fourier(const ρ* cd)
    {
        auto* f=dynamic_cast<const BasisSet::AnalyticFourier*>(cd);
        if (!f) throw std::logic_error("PolarizedMixCD: a channel density must carry its Fourier components (AnalyticFourier)");
        return *f;
    }
    //! ...and its raw-raster shadow face (a ρ̃ mixer's output always has it: a FourierMixCD).
    static const BasisSet::RasterValuedField& RasterField(const ρ* cd)
    {
        auto* f=dynamic_cast<const BasisSet::RasterValuedField*>(cd);
        if (!f) throw std::logic_error("PolarizedMixCD: a channel density must carry its raster values (RasterValuedField)");
        return *f;
    }
    //! The channel's sink face -- a ρ̃ mixer's output always has it (a FourierMixCD).
    static const cDM_SourceSink& Sink(const ρ* cd)
    {
        return RequireFace<cDM_SourceSink>(cd, "PolarizedMixCD", "a channel density (a G-space mixer's FourierMixCD)");
    }
    const ρ* itsUp=nullptr;
    const ρ* itsDn=nullptr;
    mutable size_t itsVersion=0, itsUpV=0, itsDnV=0;   // 0 = the reserved "no density yet" sentinel
};

//! WHICH pair of linear combinations the two leaves mix.
enum class ChannelBasis
{
    Single,          //!< ONE channel, the whole density (an unpolarized run, or the spin-blind test valve).
    SpinChannels,    //!< (ρ↑, ρ↓) -- one leaf each.  Reproduces CP2K's Kerker exactly (see the note above).
    TotalAndMoment   //!< (ρ, m=ρ↑−ρ↓) -- lets the two get DIFFERENT leaves.  The physics reason to want it:
                     //!< Kerker's G²/(G²+G₀²) models the Hartree restoring force against long-wavelength
                     //!< CHARGE fluctuations, and the magnetization has no such force, so damping its low-G
                     //!< residual is unmotivated.  Pairing a Kerker leaf on ρ with a PLAIN LINEAR leaf on m
                     //!< (= Kerker at G₀=0) is a 2x2 COUPLED mix in spin space -- provably NOT reachable by
                     //!< any per-(ρ↑,ρ↓) leaf pair, which is why the G₀ sweep could not test it.  Here we
                     //!< deliberately DIVERGE from CP2K, which damps m with the same filter as ρ.
};

//! A PolarizedMixCD that OWNS its two channels (the residual pair's presentations live only as long as the pair).
class OwnedChannelPair : public PolarizedMixCD
{
public:
    OwnedChannelPair(std::shared_ptr<FourierMixCD> up, std::shared_ptr<FourierMixCD> dn) : itsU(std::move(up)), itsD(std::move(dn))
        { Seat(itsU.get(), itsD.get()); }
private:
    std::shared_ptr<FourierMixCD> itsU, itsD;
};

} //namespace
