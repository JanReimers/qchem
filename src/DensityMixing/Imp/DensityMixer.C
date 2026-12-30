// File: ChargeDensity/Imp/DensityMixer.C  The mixer factories -- the one place that names the concretes.
module qchem.DensityMixing.DensityMixer;
import std.compat;
import qchem.DensityMixing.Internal.LinearMixer;
import qchem.DensityMixing.Internal.FieldMixer;
import qchem.BasisSet.GSpaceDensityProjector;   // the ρ̃ projector factory
import qchem.BasisSet.RasterDensityProjector;   // the raw ρ_DM projector factory + the lineage face that decides it (R1.0n/o)
import qchem.FaceMissing;   // RequireFace: the raw shadow's filter is a required face (R7b)
import qchem.DensityMixing.Internal.GSpaceMixer;          // the ρ̃ mixer: per-channel filters + ONE extrapolator (D9)
import qchem.DensityMixing.Internal.FieldExtrapolators;   // NoExtrapolation (Kerker), PulayExtrapolation
import qchem.BasisSet.Orbital_DFT_IBS;             // cFIT_CD_ABS (the density fit the mixer's G-space is read off) + the periodic face
import qchem.ReciprocalLattice;
import qchem.Mesh;                                 // qcMesh::MeshParams
import qchem.Reporting;                            // report::Scope (the mixer's G-space grid)
import qchem.Types;

namespace qchem::DensityMixing
{
using namespace qchem::ChargeDensity;   // the density faces I mix (hub qchem.ChargeDensity)

namespace {

//! The ONE extrapolator of a G-space recipe, built for the run's channel count (1, or 2 when polarized): the recipe's half that
//! is not a filter.  Kerker: none; Pulay: one joint history (D9).
using ExtrapolatorBuilder = std::function<std::unique_ptr<FieldExtrapolator>(size_t nChannels)>;

//! THE RAW ROUTE, DECIDED ONCE FROM THE ORBITAL LINEAGE (R1.0n/o): every block collocates its pair products raw on a raster (GPW).  A
//! plane-wave block's pair products ARE plane waves, so it has no raw route and the mixer's raster shadow stays off for the run.  Until
//! 2026-11-19 this was rediscovered on every call, by an empty vector from each block.  AND an XC term must READ it (lane S 2026-12-07): a
//! Becke or delta run has no raw reader, so its mixer keeps no shadow (which cost route B's second collocation per density, unread).
bool HasRawRasterRoute(const BasisSet::tBasisSet<dcmplx>& bs)
{
    if (bs.GetNumIBS()==0) return false;
    // The reader is the SET's recipe (its raster ladder), the raw route each block's (GridOwnershipDesign S4c step 4).
    const auto* feed=dynamic_cast<const BasisSet::RasterXCFeed*>(&bs);   // abstract -> abstract
    if (!feed || !feed->XCReadsRawRaster()) return false;
    bool all=true;
    bs.ForEachBlock([&](size_t, const auto* b)
    {
        all = all && dynamic_cast<const BasisSet::RasterPairCollocation*>(b);   // abstract -> abstract
    });
    return all;
}

void Banner(const char* tag, const std::string& label, double G0, double charge, const GField& seed0)
{
    std::cerr << "[" << tag << "] ENABLED" << (label.empty() ? std::string() : " ("+label+")") << ": G0=" << G0
              << ", ρ̃-mixing on " << charge << " electrons (" << seed0.tilde.size() << " G-vectors"
              << (seed0.raster.size() ? ", raw-XC shadow ON" : "") << ")." << std::endl;
}


//! The periodic COMPOSITION shared by both G-space recipes: check the preconditions, gather the DENSITY's G-space once
//! (\c DensityGSpace), then build the channels -- ONE (unpolarized), or the polarized pair in the run's channel basis -- each
//! with its own Kerker filter, and hand them the recipe's ONE extrapolator.  \a tag names the recipe in each channel's banner.
std::unique_ptr<tDensityMixer<dcmplx>> ComposePeriodic(
    const KerkerParams& p, const char* tag, const BasisSet::tBasisSet<dcmplx>* basis, const UnitCell& cell,
    const ρ* seed, const ExtrapolatorBuilder& extrapolator)
{
    if (!CanMixInGSpace(basis, seed))
        throw std::runtime_error(std::string(tag)+"MixerFactory: a G-space mixer needs a periodic Orbital_DFT_IBS<dcmplx> "
                                 "basis and a seed.");
    // THE MIXER'S G-SPACE IS THE DENSITY'S (OOD V-MIXER-GBALL, 2026-12-06): the run's density fit, the Hartree ball, whose Poisson
    // kernel is Kerker's 4π/G² and whose coefficients ρ̃ ARE.  Read off the WHOLE-SET density-fit factory (it serves from the first
    // periodic block; a non-periodic basis fails loudly there), gathered ONCE into the record every channel shares.  It was the Vxc fit
    // set until this date -- the same ball on GPW (both DensityGrid()) and on plane-wave orbitals (both 4 Ecut), so no number moved.
    const auto& orbitals=BasisSet::RequireDFT(basis, "DensityMixer (G-space)");
    auto densityFit=[&]{ qchem::report::Scope here("densityMixer");   // the mixer's G-space grid reports one level in
                         return std::shared_ptr<const BasisSet::cFIT_CD_ABS>(orbitals.CreateCDFitBasisSet(&cell, {})); }();
    const auto sf=BasisSet::ProjectionFaceOf(densityFit);
    // THE RAW SHADOW NEEDS ITS FILTER (R7b, 2026-12-14): with a raw route the shadow is stepped by the raster's Kerker face, so the
    // density fit MUST answer it -- a wiring invariant (the fit's projection face is the plane-wave evaluator, which always does), never
    // a shadow silently switched off.  With no raw route the filter is never read.
    const bool rawRoute=HasRawRasterRoute(*basis);
    const BasisSet::G_SpectralFilter* filter=rawRoute
        ? &RequireFace<BasisSet::G_SpectralFilter>(*sf, "DensityMixer (G-space)", "the density fit's projection face, for the raw-XC shadow's Kerker step")
        : nullptr;
    const DensityGSpace g{
        .rho   =BasisSet::MakeGSpaceDensityProjector(orbitals, sf, kMixerStarAverageBucket),   // ρ̃ (V-ONE-OF-N 3c), ONE for every channel
        .raster=rawRoute ? std::shared_ptr<const BasisSet::PairProjector<dcmplx>>(BasisSet::MakeRasterDensityProjector(orbitals, sf))
                         : nullptr,
        .filter=filter ? std::shared_ptr<const BasisSet::G_SpectralFilter>(sf, filter) : nullptr,   // co-owned through the fit
        .recip =ReciprocalLattice(cell.MakeReciprocal())};
    auto field=[&](const ρ& cd){return FieldOf(cd, *g.rho, g.raster.get());};
    //! One channel, seeded from a field; \a label names it in the one-time banner ("" / "↑" / "↓" / "ρ" ...), emitted HERE because
    //! this is where the ρ̃ map and the raw-raster shadow are in hand.  \a cusp: does THIS channel present the N4 correction?  Yes
    //! for an unpolarized or (ρ↑,ρ↓) channel; no for a (ρ,m) channel, whose field is not a spin channel's.
    auto channel=[&](GField seed0, double charge, double G0, const std::string& label, bool cusp)
    {
        Banner(tag, label, G0, charge, seed0);
        return ChannelSpec{KerkerPreconditioner(p.relax, G0, g), std::move(seed0), charge, cusp};
    };
    // POLARIZED: one ρ̃ field PER CHANNEL (the mixer's ChannelBasis).  A single-map mixer would hand the
    // Fock a spin-blind total and collapse v_xc to the ζ=0 branch from iteration 1 -- the MnO AFM-II collapse,
    // 2026-08-07.  (KerkerParams::spinBlind takes the single-map path on a polarized density anyway: the negative
    // control that re-creates the collapse, pinned by KerkerMix.SpinBlindValveCollapsesTheChannels.  TEST ONLY.)
    const bool spinBlind = p.spinBlind;
    // THE CHANNELS THROUGH THE FACE (V1.37): a polarized composite answers its Up/Down views, the spin-SAD
    // seed its channel seeds -- either way a FourierDensity per channel, which is all the leaves read.  A
    // spin-agnostic density answers null and takes the single-map path below.
    const ρ* up = spinBlind ? nullptr : ChannelOf(seed, Spin::Up  );
    const ρ* dn = spinBlind ? nullptr : ChannelOf(seed, Spin::Down);
    if (up && dn)
    {
        // CHANNEL BASIS.  Default (ρ↑,ρ↓) reproduces CP2K's Kerker exactly -- which is why the choice is one of
        // the declared CP2K deviations (policy.mixRhoM, handed in as KerkerParams::mixRhoM; doc/OpenWork.md N5).  It selects
        // (ρ,m): the recipe on ρ, PLAIN LINEAR on m (G0=0 -- the filter is identically 1), the construction the
        // G₀ sweep could NOT test, because a uniform filter on (ρ↑,ρ↓) is algebraically the same operator as
        // that filter on (ρ,m).  Physics: Kerker models the Hartree restoring force against long-wavelength
        // CHARGE fluctuations; m has none.
        if (p.mixRhoM)
        {
            // N4 x (ρ,m): the correction is per SPIN channel, rho_sigma,mix - rho_sigma,out, and both terms are linear in
            // (ρ,m) -- so the mixer forms it from the rebuilt spin pair and the latest outputs; the ρ and m channels present none.
            const GField gu=field(*up), gd=field(*dn);
            std::vector<ChannelSpec> ch;
            ch.push_back(channel(GField{gu.tilde+gd.tilde, RawCombine(gu.raster,gd.raster,+1.0,1.0)},
                                 up->GetTotalCharge()+dn->GetTotalCharge(), p.G0, "ρ", /*cusp*/false));
            ch.push_back(channel(GField{gu.tilde-gd.tilde, RawCombine(gu.raster,gd.raster,-1.0,1.0)},
                                 0.0, /*G0*/0.0, "m: LINEAR, undamped", /*cusp*/false));
            return std::make_unique<GSpaceMixer>(std::move(ch), extrapolator(2), g, ChannelBasis::TotalAndMoment, p.cuspDeficit);
        }
        std::vector<ChannelSpec> ch;
        ch.push_back(channel(field(*up), up->GetTotalCharge(), p.G0, "↑", p.cuspDeficit));
        ch.push_back(channel(field(*dn), dn->GetTotalCharge(), p.G0, "↓", p.cuspDeficit));
        return std::make_unique<GSpaceMixer>(std::move(ch), extrapolator(2), g, ChannelBasis::SpinChannels);
    }
    std::vector<ChannelSpec> ch;
    ch.push_back(channel(field(*seed), seed->GetTotalCharge(), p.G0, "", p.cuspDeficit));
    return std::make_unique<GSpaceMixer>(std::move(ch), extrapolator(1), g, ChannelBasis::Single);
}

} // anonymous

bool CanMixInGSpace(const BasisSet::tBasisSet<dcmplx>* basis, const ρ* seed)
{
    // A PERIODIC basis -- every block carries the G-space DFT face (\c Orbital_DFT_IBS<.,dcmplx>), which is what the density-fit factory
    // builds the mixer's G-space from -- and a seed.  (Until R1.0n/o the seed's interim raw-raster face stood in for "periodic".)
    if (!basis || !seed || basis->GetNumIBS()==0) return false;
    bool all=true;
    basis->ForEachBlock([&]<class U>(size_t, const BasisSet::Orbital_1E_IBS<U>* b)
        {all = all && dynamic_cast<const BasisSet::Orbital_DFT_IBS<U,dcmplx>*>(b)!=nullptr;});   // abstract -> abstract
    return all;
}

template <class T> std::unique_ptr<tDensityMixer<T>> LinearMixerFactory(double relax0, double relaxMax, double relaxMin)
{
    return std::make_unique<LinearMixer<T>>(relax0, relaxMax, relaxMin);
}
template std::unique_ptr<tDensityMixer<double>> LinearMixerFactory<double>(double,double,double);
template std::unique_ptr<tDensityMixer<dcmplx>> LinearMixerFactory<dcmplx>(double,double,double);

template <class T> std::unique_ptr<tDensityMixer<T>> PulayDMixerFactory(double relax, int depth, int start)
{
    return std::make_unique<PulayDMixer<T>>(relax, depth, start);
}
template std::unique_ptr<tDensityMixer<double>> PulayDMixerFactory<double>(double,int,int);
template std::unique_ptr<tDensityMixer<dcmplx>> PulayDMixerFactory<dcmplx>(double,int,int);

std::unique_ptr<tDensityMixer<dcmplx>> KerkerMixerFactory(const KerkerParams& p, const BasisSet::tBasisSet<dcmplx>* basis,
                                                          const UnitCell& cell, const ρ* seed)
{
    return ComposePeriodic(p, "Kerker", basis, cell, seed,
                           [](size_t){ return std::unique_ptr<FieldExtrapolator>(std::make_unique<NoExtrapolation>()); });
}

std::unique_ptr<tDensityMixer<dcmplx>> PulayMixerFactory(const PulayParams& p, const BasisSet::tBasisSet<dcmplx>* basis,
                                                         const UnitCell& cell, const ρ* seed)
{
    if (p.depth<1)
        throw std::invalid_argument("PulayMixerFactory: a Pulay history needs depth >= 1 (got "+std::to_string(p.depth)+
                                    ") -- the caller states its recipe; PulayParams holds none");
    // N4 (pin 28) on the Pulay arm: the correction is rho_mix - rho_fit of the LATEST output (GSpaceMixer::MixFields), the
    // D XC samples -- the extrapolation only changes which rho_mix is presented, not what the deficit is measured against.
    return ComposePeriodic(p, "Pulay", basis, cell, seed, [&p](size_t n)
                           { return std::unique_ptr<FieldExtrapolator>(std::make_unique<PulayExtrapolation>(p.depth, p.start, n)); });
}

} //namespace
