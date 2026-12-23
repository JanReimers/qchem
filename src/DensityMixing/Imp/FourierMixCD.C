// File: ChargeDensity/Imp/FourierMixCD.C  Kerker-mixable G-space density (see FourierMixCD.C).
module qchem.DensityMixing.FourierMixCD;
import std.compat;
import qchem.Types;        // rvec3_t, dcmplx
import qchem.PointSampling; // FourierSampler, MakeNUFFTSampler (the batched sampler)
import qchem.Parallel;     // WorkerThreads (QCHEM_OPENMP_THREADS -- the batched inverse FT over mesh points)

namespace qchem::DensityMixing
{
using namespace qchem::ChargeDensity;   // the density faces I mix (hub qchem.ChargeDensity)

FourierMixCD::FourierMixCD(ΔG_Map rhoTilde, ReciprocalLattice recip, double charge)
    : itsRho(std::move(rhoTilde)), itsRecip(std::move(recip))
    , itsCharge(charge), itsVersion(NextDensityVersion())
{}

FourierMixCD::FourierMixCD(ΔG_Map rhoTilde, ReciprocalLattice recip, double charge, Extras extras)
    : itsRho(std::move(rhoTilde)), itsRhoRaw(std::move(extras.raster))
    , itsXCCorrection(std::move(extras.xcCorrection)), itsEffectiveAlpha(extras.alphaEff)
    , itsRecip(std::move(recip)), itsCharge(charge), itsVersion(NextDensityVersion())
{}

ΔG_Map FourierMixCD::FourierComponents() const
{
    if (itsScale==1.0) return itsRho;
    ΔG_Map r=itsRho; for (auto& [dm,v] : r) v = itsScale*dcmplx(v); return r;   // apply ReScale on the way out
}

double FourierMixCD::operator()(const rvec3_t& r) const
{
    // rho(r) = Sum_G rho-tilde(G) e^{iG.r} (inverse FT).  Real by construction for a real density
    // (conjugate-symmetric rho-tilde).  Single-point form; the mesh-XC quadrature batches via the
    // rvec3vec_t overload below.
    dcmplx s(0.0);
    for (const auto& [dm, rt] : itsRho)
    {
        rvec3_t G = itsRecip.GetCell().ToCartesian(rvec3_t(dm));
        s += dcmplx(rt) * std::exp(dcmplx(0.0, G*r));
    }
    return itsScale*std::real(s);
}

// THE rho-tilde SAMPLER (doc/OpenWork.md §4, step 1, user 2026-11-03/04).  rho(r) = Sum_dm c(dm) e^{iG.r} with G = B dm is
// evaluated by a sampler the POINT SET makes (qchem.PointSampling): a type-2 NUFFT on any set, the exact inverse FFT on
// the uniform cell raster.  No lattice sum is cut (pin 1).
//
// WHY: the direct per-point G-sum this replaces was O(N_G * N_r) and grew with the density ball though the mesh does not
// -- the matrix-free and the N4 cusp-deficit samplings, both through here, were 1415 + 689 s of a 4100 s MnO geometry
// SCF.  The pointwise operator() above is the direct series, kept as the reference.
static FourierBox BoxOf(const ΔG_Map& rho, const ReciprocalLattice& recip)
{
    ivec3_t lo=rho.begin()->first, hi=lo;
    for (const auto& [dm, rt] : rho)
    {
        lo.x=std::min(lo.x,dm.x); hi.x=std::max(hi.x,dm.x);
        lo.y=std::min(lo.y,dm.y); hi.y=std::max(hi.y,dm.y);
        lo.z=std::min(lo.z,dm.z); hi.z=std::max(hi.z,dm.z);
    }
    return {recip.GetCell().ToCartesian(rvec3_t(1,0,0)), recip.GetCell().ToCartesian(rvec3_t(0,1,0)),
            recip.GetCell().ToCartesian(rvec3_t(0,0,1)), lo, hi};
}

// Load once, then one value per point: each ro[p] is ONE thread's work, so the result is bit-identical at any thread count.
// It needs to be: under rho-tilde mixing the Fock build sees this density on every iteration.  Opt-in threading
// (QCHEM_OPENMP_THREADS; see qchem.Parallel).
static rvec_t SampleWith(FourierSampler& s, const ΔG_Map& rho, size_t n, double scale)
{
    s.Load(FourierTerms(rho.begin(), rho.end()));
    rvec_t ro(n);
    auto at=[&](size_t p) {ro[p]=scale*s.ValueAt(p);};
#ifdef QCHEM_OPENMP
    if (const int nthreads=qchem::InnerThreads(); nthreads>1)
    {
        #pragma omp parallel for num_threads(nthreads) schedule(static)
        for (size_t p=0; p<n; p++) at(p);
        return ro;
    }
#endif
    for (size_t p=0; p<n; p++) at(p);
    return ro;
}

rvec_t FourierMixCD::SampleOn(const PointSampling& ps) const
{
    const size_t n=ps.Points().size();
    if (itsRho.empty()) return rvec_t(n, 0.0);
    auto s=ps.MakeFourierSampler(BoxOf(itsRho, itsRecip));
    return SampleWith(*s, itsRho, n, itsScale);
}

rvec_t FourierMixCD::operator()(const rvec3vec_t& r) const
{
    if (itsRho.empty()) return rvec_t(r.size(), 0.0);
    auto s=MakeNUFFTSampler(r, BoxOf(itsRho, itsRecip), kNUFFTTolerance);
    return SampleWith(*s, itsRho, r.size(), itsScale);
}

// grad rho(r) = Sum_G i G rho-tilde(G) e^{iG.r}: the pointwise series above, differentiated term by term (V-SCALARFUNCTION-GRADIENT,
// user 2026-12-09: "densities all differentiate"; FD-gated in UTChargeDensity).  Pointwise only, as the reference operator() is: a GUI /
// diagnostic path (a GGA refuses a Kerker-mixed density, policy GGARoute).
rvec3_t FourierMixCD::Gradient(const rvec3_t& r) const
{
    dcmplx gx(0.0), gy(0.0), gz(0.0);
    for (const auto& [dm, rt] : itsRho)
    {
        const rvec3_t G = itsRecip.GetCell().ToCartesian(rvec3_t(dm));
        const dcmplx  t = dcmplx(0.0, 1.0) * dcmplx(rt) * std::exp(dcmplx(0.0, G*r));   // i rho-tilde(G) e^{iG.r}
        gx += G.x*t; gy += G.y*t; gz += G.z*t;
    }
    return rvec3_t(itsScale*std::real(gx), itsScale*std::real(gy), itsScale*std::real(gz));
}

void FourierMixCD::ReScale(double factor)
{
    itsScale *= factor;
    itsVersion = NextDensityVersion();
}

} //namespace
