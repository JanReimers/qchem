// File: ChargeDensity/Imp/DensityMixer.C  The mixer factories -- the one place that names the concretes.
module qchem.ChargeDensity.DensityMixer;
import std.compat;
import qchem.ChargeDensity.Internal.LinearMixer;
import qchem.ChargeDensity.Internal.FieldMixer;
import qchem.BasisSet.GSpaceDensityProjector;   // the ρ̃ projector factory
import qchem.BasisSet.RasterDensityProjector;   // the raw ρ_DM projector factory + the lineage face that decides it (R1.0n/o)
import qchem.ChargeDensity.Internal.KerkerMixer;
import qchem.ChargeDensity.Internal.PulayMixer;
import qchem.ChargeDensity.Internal.PolarizedDensityMixer;
import qchem.BasisSet.Orbital_DFT_IBS;             // cFIT_CD_ABS (the density fit the mixer's G-space is read off) + the periodic face
import qchem.ReciprocalLattice;
import qchem.Mesh;                                 // qcMesh::MeshParams
import qchem.Reporting;                            // report::Scope (the mixer's G-space grid)
import qchem.Types;

namespace qchem::ChargeDensity
{

namespace {

//! One G-space LEAF, seeded from a field: the whole recipe in one place, so the polarized path composes two of
//! these rather than duplicating it.  \a label names the arm in the one-time banner ("" / "↑" / "↓" / "ρ" ...),
//! emitted HERE because this is where the ρ̃ map and the raw-raster shadow are in hand.
//! \a cusp: does THIS leaf present the N4 correction?  Yes for an unpolarized or (ρ↑,ρ↓) leaf; no for a (ρ,m) leaf, whose
//! channel is not a spin channel -- there the polarized mixer forms the per-spin corrections itself.
using LeafBuilder = std::function<std::unique_ptr<tDensityMixer<dcmplx>>(
    GField seed0, double charge, double G0, const std::string& label, const DensityGSpace& g, bool cusp)>;

//! THE RAW ROUTE, DECIDED ONCE FROM THE ORBITAL LINEAGE (R1.0n/o): every block collocates its pair products raw on a raster (GPW).  A
//! plane-wave block's pair products ARE plane waves, so it has no raw route and the mixer's raster shadow stays off for the run.  Until
//! 2026-11-19 this was rediscovered on every call, by an empty vector from each block.  AND an XC term must READ it (lane S 2026-12-07): a
//! Becke or delta run has no raw reader, so its mixer keeps no shadow (which cost route B's second collocation per density, unread).
bool HasRawRasterRoute(const BasisSet::tBasisSet<dcmplx>& bs)
{
    if (bs.GetNumIBS()==0) return false;
    for (size_t i=0;i<bs.GetNumIBS();++i)
    {
        const auto* raw = bs.GetRealIBS(i) ? dynamic_cast<const BasisSet::RasterPairCollocation*>(bs.GetRealIBS(i))
                                           : dynamic_cast<const BasisSet::RasterPairCollocation*>(bs[i]);   // abstract -> abstract
        if (!raw || !raw->XCReadsRawRaster()) return false;
    }
    return true;
}

void Banner(const char* tag, const std::string& label, double G0, double charge, const GField& seed0)
{
    std::cerr << "[" << tag << "] ENABLED" << (label.empty() ? std::string() : " ("+label+")") << ": G0=" << G0
              << ", ρ̃-mixing on " << charge << " electrons (" << seed0.tilde.size() << " G-vectors"
              << (seed0.raster.size() ? ", raw-XC shadow ON" : "") << ")." << std::endl;
}


//! The periodic COMPOSITION shared by both G-space recipes: check the preconditions, gather the DENSITY's G-space once
//! (\c DensityGSpace), then either ONE leaf (unpolarized), or the polarized pair in the run's channel basis.
std::unique_ptr<tDensityMixer<dcmplx>> ComposePeriodic(
    const KerkerParams& p, const char* tag, const BasisSet::tBasisSet<dcmplx>* basis, const UnitCell& cell,
    const tChargeDensity<dcmplx>* seed, const LeafBuilder& leaf)
{
    if (!CanMixInGSpace(basis, seed))
        throw std::runtime_error(std::string(tag)+"MixerFactory: a G-space mixer needs a periodic Orbital_DFT_IBS<dcmplx> "
                                 "basis and a seed.");
    // THE MIXER'S G-SPACE IS THE DENSITY'S (OOD V-MIXER-GBALL, 2026-12-06): the run's density fit, the Hartree ball, whose Poisson
    // kernel is Kerker's 4π/G² and whose coefficients ρ̃ ARE.  Read off the WHOLE-SET density-fit factory (it serves from the first
    // periodic block; a non-periodic basis fails loudly there), gathered ONCE into the record every leaf shares.  It was the Vxc fit
    // set until this date -- the same ball on GPW (both DensityGrid()) and on plane-wave orbitals (both 4 Ecut), so no number moved.
    auto densityFit=[&]{ qchem::report::Scope here("densityMixer");   // the mixer's G-space grid reports one level in
                         return std::shared_ptr<const BasisSet::cFIT_CD_ABS>(basis->CreateCDFitBasisSet(&cell)); }();
    const auto sf=BasisSet::ProjectionFaceOf(densityFit);
    const auto* filter=dynamic_cast<const BasisSet::G_SpectralFilter*>(sf.get());   // abstract -> abstract: the raster's Kerker face
    const DensityGSpace g{
        .rho   =BasisSet::MakeGSpaceDensityProjector(sf, kMixerStarAverageBucket),   // ρ̃ (V-ONE-OF-N 3c), ONE for every leaf
        .raster=HasRawRasterRoute(*basis) ? std::shared_ptr<const BasisSet::PairProjector<dcmplx>>(BasisSet::MakeRasterDensityProjector(sf))
                                          : nullptr,
        .filter=filter ? std::shared_ptr<const BasisSet::G_SpectralFilter>(sf, filter) : nullptr,   // co-owned through the fit
        .recip =ReciprocalLattice(cell.MakeReciprocal())};
    auto field=[&](const tChargeDensity<dcmplx>& cd){return FieldOf(cd, *g.rho, g.raster.get());};
    // POLARIZED: one ρ̃ mixer PER CHANNEL, composed (PolarizedDensityMixer).  A single-map mixer would hand the
    // Fock a spin-blind total and collapse v_xc to the ζ=0 branch from iteration 1 -- the MnO AFM-II collapse,
    // 2026-08-07.  (KerkerParams::spinBlind takes the single-map path on a polarized density anyway: the negative
    // control that re-creates the collapse, pinned by KerkerMix.SpinBlindValveCollapsesTheChannels.  TEST ONLY.)
    const bool spinBlind = p.spinBlind;
    // THE CHANNELS THROUGH THE FACE (V1.37): a polarized composite answers its Up/Down views, the spin-SAD
    // seed its channel seeds -- either way a FourierDensity per channel, which is all the leaves read.  A
    // spin-agnostic density answers null and takes the single-map path below.
    const tChargeDensity<dcmplx>* up = spinBlind ? nullptr : ChannelOf(seed, Spin::Up  );
    const tChargeDensity<dcmplx>* dn = spinBlind ? nullptr : ChannelOf(seed, Spin::Down);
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
            // (ρ,m) -- so the polarized mixer forms it from the rebuilt channels and the latest outputs; the ρ and m
            // leaves present none.
            const GField gu=field(*up), gd=field(*dn);
            auto mr=leaf(GField{gu.tilde+gd.tilde, RawCombine(gu.raster,gd.raster,+1.0,1.0)},
                         up->GetTotalCharge()+dn->GetTotalCharge(), p.G0, "ρ", g, /*cusp*/false);
            auto mm=leaf(GField{gu.tilde-gd.tilde, RawCombine(gu.raster,gd.raster,-1.0,1.0)},
                         0.0, /*G0*/0.0, "m: LINEAR, undamped", g, /*cusp*/false);
            return std::make_unique<PolarizedDensityMixer>(std::move(mr), std::move(mm), g, ChannelBasis::TotalAndMoment, p.cuspDeficit);
        }
        auto mu=leaf(field(*up), up->GetTotalCharge(), p.G0, "↑", g, p.cuspDeficit);
        auto md=leaf(field(*dn), dn->GetTotalCharge(), p.G0, "↓", g, p.cuspDeficit);
        return std::make_unique<PolarizedDensityMixer>(std::move(mu), std::move(md), g, ChannelBasis::SpinChannels, /*cusp*/false);
    }
    return leaf(field(*seed), seed->GetTotalCharge(), p.G0, "", g, p.cuspDeficit);
}

} // anonymous

bool CanMixInGSpace(const BasisSet::tBasisSet<dcmplx>* basis, const tChargeDensity<dcmplx>* seed)
{
    // A PERIODIC basis -- every block carries the G-space DFT face (\c Orbital_DFT_IBS<.,dcmplx>), which is what the density-fit factory
    // builds the mixer's G-space from -- and a seed.  (Until R1.0n/o the seed's interim raw-raster face stood in for "periodic".)
    if (!basis || !seed || basis->GetNumIBS()==0) return false;
    for (size_t i=0;i<basis->GetNumIBS();++i)
    {
        const bool periodic = basis->GetRealIBS(i)
            ? dynamic_cast<const BasisSet::Orbital_DFT_IBS<double,dcmplx>*>(basis->GetRealIBS(i))!=nullptr    // abstract -> abstract
            : dynamic_cast<const BasisSet::Orbital_DFT_IBS<dcmplx,dcmplx>*>((*basis)[i])!=nullptr;
        if (!periodic) return false;
    }
    return true;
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
                                                          const UnitCell& cell, const tChargeDensity<dcmplx>* seed)
{
    LeafBuilder leaf=[&p](GField seed0, double charge, double G0, const std::string& label, const DensityGSpace& g, bool cusp)
    {
        Banner("Kerker", label, G0, charge, seed0);
        return std::unique_ptr<tDensityMixer<dcmplx>>(
            std::make_unique<KerkerMixer>(KerkerPreconditioner(p.relax, G0, g), std::move(seed0), charge, cusp));
    };
    return ComposePeriodic(p, "Kerker", basis, cell, seed, leaf);
}

std::unique_ptr<tDensityMixer<dcmplx>> PulayMixerFactory(const PulayParams& p, const BasisSet::tBasisSet<dcmplx>* basis,
                                                         const UnitCell& cell, const tChargeDensity<dcmplx>* seed)
{
    if (p.depth<1)
        throw std::invalid_argument("PulayMixerFactory: a Pulay history needs depth >= 1 (got "+std::to_string(p.depth)+
                                    ") -- the caller states its recipe; PulayParams holds none");
    // N4 (pin 28) on the Pulay arm: the correction is rho_mix - rho_fit of the LATEST output (PulayMixer::ApplyJoint), the
    // D XC samples -- the extrapolation only changes which rho_mix is presented, not what the deficit is measured against.
    LeafBuilder leaf=[&p](GField seed0, double charge, double G0, const std::string& label, const DensityGSpace& g, bool cusp)
    {
        Banner("Pulay", label, G0, charge, seed0);
        return std::unique_ptr<tDensityMixer<dcmplx>>(
            std::make_unique<PulayMixer>(KerkerPreconditioner(p.relax, G0, g), p.depth, p.start,
                                         std::move(seed0), charge, cusp));
    };
    return ComposePeriodic(p, "Pulay", basis, cell, seed, leaf);
}

} //namespace
