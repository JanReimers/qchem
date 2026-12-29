// File: ChargeDensity/Internal/Imp/DensitySampler_Singles.C  the SINGLES strategy: rho and H_xc both
// contracted through a cached table of SINGLE basis functions Phi_gi = chi_i(r_g).
//
// One implementation unit of module qchem.ChargeDensity.DensitySampler (extracted from
// qchem.Hamiltonian.Internal.PWTerms 2026-09-08 -- see that module's header for why).  Split 2026-09-08 out of a
// single 1213-line Imp/PWTerms.C (user: "PWTerms.C is huge, again doing too many things") into the
// interface-plus-many-Imp-units shape Internal/Terms.C has always had.  Helpers shared by more than
// one unit (NarrowExact, SampledField) live in the module INTERFACE's non-exported section, which is
// exactly what module-internal linkage is for -- they are visible to every unit of this module and to
// nothing outside it.
module;
#include <cassert>
module qchem.ChargeDensity.Internal.DensitySampler;
import std.compat;
import qchem.NanMax;   // NanMax / NanMin: a max or min that keeps a NaN (D-NAN-SWALLOW-PROD)
import qchem.Diagnostics;                     // the ONE diagnostics registry (D-ENV)
import qchem.XCSourceRoute;   // XCSourceRoute -- the declared XC-feed deviation (N5), handed in by the setup
import qchem.ChargeDensity;
import qchem.BasisSet.Orbital_DFT_IBS;         // cast bs UP to the reciprocal-space DFT capability (Hartree/XC)
import qchem.BasisSet.G_FieldEvaluator;    // G_RasterTransform: the fit basis's FFT pair (RhoOnGrid, the BALL route)
import qchem.Fitting.FunctionFitter;        // Fitting::Factory (both PW fitters) + ProjectedDensity_G / ProjectedScalar_R
import qchem.BasisSet.Transition_DFT_IBS;    // the (k+q, k) pair faces the transition Sample/Matrix go through (R3)
import qchem.Mesh.Quadrature;                 // qcMesh::Mesh (the cVxc_DFT engine's quadrature mesh)
import qchem.Timing;      // report::Timed / TimingWindow (the timing ledger)
import qchem.Blaze;
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where


namespace qchem::ChargeDensity
{

namespace {
// R2.1 (doc/SCFRobustnessPlan.md P2): max|f - Pf| over rho (and m), relative to max|rho| -- the PROJECTED rho \a scale, which a
// projector cannot inflate.  Empty m vectors = an unpolarized raster.
double GroupResidualOf(const rvec_t& rho0, const rvec_t& rho, const rvec_t& m0, const rvec_t& m, const rvec_t& scale)
{
    double d=0.0, r=0.0;
    for (size_t g=0; g<rho.size(); g++) d=qchem::NanMax(d, std::abs(rho0[g]-rho[g]));   // a NaN density never reads as symmetric
    for (size_t g=0; g<m.size();   g++) d=qchem::NanMax(d, std::abs(m0[g]-m[g]));
    for (size_t g=0; g<scale.size(); g++) r=qchem::NanMax(r, std::abs(scale[g]));
    return r>0.0 ? d/r : d;
}
} // namespace

// ---- SinglesDensitySampler: the pair-shared mesh + Phi tables + per-serial rho ----------------------------------

template <class T> tSinglesDensitySampler<T>::tSinglesDensitySampler(fit_t fit, BasisSet::FitQuadrature quad, const XCSourceRoute& source,
                                                                     std::shared_ptr<const qcMesh::SitePartition> sites,
                                                                     const SamplingAccuracy& accuracy, BasisSet::FoldPlan folds)
    : itsFit(std::move(fit))
    , itsXCSource(source)
    , itsQuad(std::move(quad))
    , itsFoldPlan(std::move(folds))
    , itsSites(std::move(sites))
{
    itsTarget.Stated(accuracy);
    // A delta basis, so the delta fitter, by type (V1.34).  A named lvalue because the factory takes its argument by non-const
    // reference, as its siblings do.
    std::shared_ptr<const BasisSet::FIT_SF_ABS<T>> fb=itsFit;
    itsScalarFitter=Fitting::MakeDeltaScalarFitter(fb);
    // THE MATRIX FORWARD IS REQUIRED (R7a, 2026-12-14): every δ fitter vends it, on both axes (since 2026-11-12), so a fitter
    // without it is a broken wiring, said here once -- never a silent pointwise route that costs 45 % of an LDA single point.
    itsForward=&RequireFace<BasisSet::PairProjector<T>>(*itsScalarFitter, "SinglesDensitySampler",
                                                        "the δ fitter's matrix forward (what a density projects itself onto)");
    assert(itsFit && "SinglesDensitySampler: the delta fit basis IS the quadrature -- it cannot be null");
    // The bundle's own invariants (fold partitions the mesh, sigmas need a fold, flags cover it) are
    // checked where the bundle becomes an object -- in the basis's ctor -- and the star-average announces
    // itself there too (providers self-report).  What IS this object's business is that the bundle it was
    // handed is the same one the basis holds: same length, so the fold's orbit indices and my coefficient
    // vectors index the same functions.
    assert((!itsQuad.GetMesh() || itsQuad.GetMesh()->size()==itsFit->GetNumFunctions()) &&
           "SinglesDensitySampler: the injected quadrature and the delta fit basis must be the SAME object "
           "-- one mesh point per fit function");
}

// THE FITTER'S PROJECTION FACE.  Since 2026-08-24 rho does NOT go to the fit basis: a projection is
// qcFitting's operation, and this strategy holds a fitter that already owns the fit basis's Phi handles
// for the adjoint direction (user).  So both directions of the SAME tensor now come off ONE object, which
// is the invariant this class's own header argues for one level up.
// The forward is checked once in the ctor (R7a); before 2026-11-12 the real axis lacked it and a molecule sampled ρ POINTWISE,
// 45 % of an LDA single point (OpenWork §4) -- the reason a missing forward now throws instead of falling back.
template <class T> const Fitting::FieldProjector& tSinglesDensitySampler<T>::FieldProjection() const
{
    return *itsScalarFitter;
}
template <class T> rvec_t tSinglesDensitySampler<T>::ProjectDM(const tDM_CD<T>& dm) const
{
    return dm.Project(MatrixProjector()).Vector();   // the paired sampler: a delta fit's values
}
template <class T> rvec_t tSinglesDensitySampler<T>::ProjectField(const ScalarFunction<double>& f) const
{
    return FieldProjection().Project(SizedField<double>(f, FourierTarget()));
}

// The quadrature questions go THROUGH the basis, and since 2026-08-23 in its own FUNCTION vocabulary:
// f is an expansion over the delta basis (c_g = f(r_g), which is what makes a pointwise functional
// applicable to it at all), so its integral is the coefficients dotted with the functions' own integrals,
// Integral(sum_g c_g delta_g) = sum_g c_g <delta_g|1> = sum_g c_g w_g.  Algebraically the old
// Integrate(values) and, written as this loop, the SAME summation order as qcMesh::Integrate was -- which
// is what keeps the pinned energies bit-unmoved.
template <class T> const rvec_t& tSinglesDensitySampler<T>::FunctionIntegrals() const
{
    if (itsIntegrals.size()==0)
    {
        const vec_t<T> I=itsFit->Charge();
        itsIntegrals.resize(I.size());
        for (size_t a=0; a<I.size(); a++) itsIntegrals[a]=std::real(I[a]);
    }
    return itsIntegrals;
}
template <class T> double tSinglesDensitySampler<T>::Integrate(const rvec_t& f) const
{
    const rvec_t& I=FunctionIntegrals();
    assert(f.size()==I.size() && "SinglesDensitySampler::Integrate: one coefficient per fit function");
    double s=0.0;
    for (size_t a=0; a<f.size(); a++) s+=I[a]*f[a];
    return s;
}
template <class T> size_t tSinglesDensitySampler<T>::NumPoints() const {return itsFit->GetNumFunctions();}

// THE XC DM-rho REPAIR (doc/OpenWork.md, the factored-rho section).  Under rho-tilde mixing the density
// driving the Fock build is a G-space FIELD, so XC has to inverse-transform a truncated series at every
// mesh point -- 5.19 s per sampling on MnO (51% of the run) AND 8.5-18% of the points come back with
// rho<0, where the functionals guard `if (rho>0)` and silently contribute nothing.  But the mixer BUILT
// that field from a density matrix and now retains it (cDM_Sourced_CD), so the exact density is one
// cross-cast away: 0.042 s and rho>=0 by construction.  Hartree keeps the preconditioned field -- Poisson
// is LINEAR and diagonal in G -- while XC, a NONLINEAR POINTWISE functional, gets the cusp.  At the fixed
// point they agree, so this changes the SCF TRAJECTORY, not the answer.
// policy.xcFromDM arms it (XCSourceRoute::fromDM, handed in by the setup).  OPT-IN: a trajectory change must earn its place against
// banked recipes.
//! The exact density behind a field-backed one + THE DAMPING THAT FIELD APPLIED -- always together, because
//! taking the first without the second is the half-damped map (see cDM_Sourced_CD::EffectiveAlpha).
template <class T> struct ExactSource
{
    const tDM_CD<T>* cd=nullptr; double alpha=0.0;
    std::shared_ptr<const ρ> corr;   //!< N4: rho_mix - rho[D] as a field (null = wholesale route)
    explicit operator bool() const {return cd;}
};
// THE CUSP-DEFICIT ROUTE (doc/OpenWork.md N4):
//     rho_XC = rho[D]_exact + IFT[rho_mix - rho[D]]
// instead of the WHOLESALE replacement (damped rho[D]) QCHEM_XC_DM_SOURCE takes.  The difference is not
// cosmetic: this form's BAND-LIMITED content is identically rho_mix -- the array Hartree uses -- so Kerker's
// f(G) reaches XC unmodified and there is NO alpha_eff to choose.  A flat alpha_eff cannot reproduce that
// SHAPE, and measurement (2026-08-25) says destroying the selectivity costs the MnO magnetic basin
// (-61.403 -> -45.529, Eee 13.5 -> 29.0 Ha).
// NOT A FLAG HERE, BY DESIGN (user, 2026-08-25): whether the correction exists is decided when the MIXER is
// BUILT (SCFParams::XCCuspDeficit -> KerkerMixerFactory), so CP2K parity is a property of the constructed
// object and the plain Kerker mixer stays bit-identical.  This code just uses what it was handed: a
// non-null XCCorrection() means the run asked for the correction route.
template <class T> ExactSource<T> ExactSourceOf(const qchem::ChargeDensity::ρ* cd, bool fromDM)
{
    if (!cd) return {};
    auto* src=dynamic_cast<const qchem::ChargeDensity::tDM_Sourced_CD<T>*>(cd);
    if (!src) return {};
    auto corr=src->XCCorrection();
    if (!corr && !fromDM) return {};      // neither route armed
    return {src->DMSource().get(), src->EffectiveAlpha(), std::move(corr)};
}
// policy.xcDMMix overrides alpha_eff for CONTROLS only (=1 reproduces the undamped route); unset = use the
// mix's own.  policy.xcDMBoost scales it: alpha_eff came out ~0.20 on NaF and ~0.35 on MnO -- measured, but
// low against fractions those cells tolerate, and MnO converged 53 -> 39 iterations at boost 2.  NB f_K<=1
// forces alpha_eff<=alpha, so a boost >1/mean(f) puts XC ABOVE the mixer's own alpha -- defensible (XC's
// response kernel is finite at G->0, unlike Hartree's 4pi/G^2) but outside the preconditioner's bracket,
// hence a knob and not a default.  (Typed on RunPolicySpec since D-ENV 6c; the env variables are retired.)
//! Blend \a fresh into \a running at the mix's own alpha (outside (0,1) => passthrough, which is the right
//! bootstrap AND the right answer for an unmixed or overshooting step).  Non-negativity survives: a convex
//! combination of non-negative rasters is non-negative.
void DampXCChannel(rvec_t& running, const rvec_t& fresh, double alphaEff, const XCSourceRoute& source)
{
    const double ov=source.mix;
    const double a =(ov>=0.0) ? ov : source.boost*alphaEff;
    static const bool trace=qchem::Diagnostics::Enabled("xc_alpha");
    if (trace) std::cout<<"[XC alpha] alpha_eff="<<alphaEff<<(ov>=0.0?"  (OVERRIDDEN by policy.xcDMMix)":"")
                        <<"  boost="<<source.boost
                        <<"  applied="<<((a>0.0&&a<1.0)?a:1.0)<<std::endl;
    if (a<=0.0 || a>=1.0 || running.size()!=fresh.size()) { running=fresh; return; }
    for (size_t g=0; g<fresh.size(); ++g) running[g]=(1.0-a)*running[g]+a*fresh[g];
}

// GPW_RHO_NEGATIVE=1: IS THE SAMPLED rho EVER NEGATIVE, AND WHAT DOES THAT COST?  A direct A/B between the
// two routes feeding this mesh, because they differ in KIND: the DM route gives rho = ||L^dag Phi||^2, a
// sum of squares, so rho>=0 BY CONSTRUCTION; the rho-tilde route inverse-transforms a TRUNCATED Fourier
// series, which RINGS, and rings NEGATIVE where the true density is sharpest -- the nuclear cusps this mesh
// exists to integrate.  And it is not loud: SlaterExchange::GetVxc guards `if (ro > 0.0)` and returns 0, so
// such a point contributes NOTHING to v_xc or E_xc with no diagnostic.  Hence the WEIGHTED MASS, not just
// the count -- that is the E_xc being silently dropped.
// Takes the QUADRATURE, not its mesh: the two masses are integrals, so it asks for them (R1.0) and never
// touches a weight -- which is what let the last Mesh() use out of this diagnostic.  It asks the STRATEGY
// rather than the fit basis (2026-08-23): integrating an expansion is the quadrature's question, and the
// basis now answers only the per-function pieces it is built from.
//! Does \a cd carry the N4 cusp-deficit route (a correction map)?  A bool-returning wrapper so a caller declared ABOVE ExactSource's
//! definition can still ask.  It does not depend on policy.xcFromDM (the raster routes refuse that at construction).
bool HasXCCorrection(const qchem::ChargeDensity::ρ* cd) {return bool(ExactSourceOf<dcmplx>(cd, /*fromDM*/false).corr);}

//! The engine notes which ρ source it served XC from (the free helper below reports the sign census).
template <class T> void tSinglesDensitySampler<T>::NoteRoute(const char* /*route*/, XCRhoSource src) const
{
    itsSource=src;
}

void ReportNegativeRho(const DensitySamplerBase& q, const rvec_t& rho, const char* route)
{
    static const bool on=qchem::Diagnostics::Enabled("rho_negative");
    if (!on || rho.size()==0) return;
    rvec_t negOnly(rho.size(), 0.0), absRho(rho.size());
    size_t cnt=0; double minRho=0.0;
    for (size_t g=0; g<rho.size(); g++)
    {
        absRho[g]=std::fabs(rho[g]);
        if (rho[g]>=0.0) continue;
        cnt++; negOnly[g]=rho[g]; minRho=std::min(minRho,rho[g]);
    }
    const double negMass=q.Integrate(negOnly), absMass=q.Integrate(absRho);
    std::cout<<"[rho<0] route="<<route<<"  points="<<cnt<<" of "<<rho.size()
             <<" ("<<100.0*double(cnt)/double(rho.size())<<"%)"
             <<"  negative mass="<<negMass<<" e ("<<100.0*std::fabs(negMass)/std::max(absMass,1e-30)
             <<"% of integral|rho|)  min rho="<<minRho
             <<"   [these points contribute ZERO to E_xc -- GetVxc guards rho>0]"<<std::endl;
}

// rho at the mesh points, once per density serial for the WHOLE pair: the density GEMMs the cached
// tables against its private D (ProjectOnto; blocks not yet tabled self-evaluate pointwise -- first
// pass only).  A non-DM density (no DM face) falls back to the pointwise ScalarFunction sweep.
template <class T> const rvec_t& tSinglesDensitySampler<T>::Rho(const ρ* cd) const
{
    this->RequireSampled(cd, itsRhoVersion, "SinglesDensitySampler::Rho");
    return itsRho;
}
template <class T> void tSinglesDensitySampler<T>::SampleTotal(const ρ* cd) const
{
    assert(cd);
    // R2.9(i): the scalar and spin-resolved caches do not cross-invalidate (see the \warning on the
    // members).  An engine belongs to ONE xc/correlation pair, and a pair is either polarized or not, so
    // only one of the two routes is ever driven.  Pin it here rather than trusting the comment.
    assert(itsPolVersion==size_t(-1) && "SinglesDensitySampler: this engine already served RhoPol -- the scalar "
           "and spin-resolved rho caches have no cross-invalidation, so one of them would go stale");
    qchem::report::Timed timed("scf: XC-mesh rho sampling (all iterations)");
    if (auto dm=dynamic_cast<const tDM_CD<T>*>(cd))
    {
        itsRho=ProjectDM(*dm);   // the density contracts its D into the fitter's handles
        NoteRoute("DM", XCRhoSource::DM);
        ReportNegativeRho(*this, itsRho, "DM");
    }
    else if (auto ex=ExactSourceOf<T>(cd, itsXCSource.fromDM))
    {   // THE REPAIR, unpolarized sibling of the RhoPol branch below: the field retains the D it was mixed
        // from, so XC samples that instead of inverse-transforming a truncated series.
        if (ex.cd->Version()==itsSrcVersion)
            std::cerr<<"[XC DM-source] ** STALE: the mixed field advanced to serial "<<cd->Version()
                     <<" but its retained density matrix did NOT (still "<<itsSrcVersion
                     <<") -- V_xc is being built from the PREVIOUS iteration's D."<<std::endl;
        itsSrcVersion=ex.cd->Version();
        if (ex.corr)
        {   // N4: exact cusps + the band-limited difference.  No damping decision exists here by design.
            itsRho=ProjectDM(*ex.cd);
            const rvec_t c=ProjectField(*ex.corr);
            assert(c.size()==itsRho.size() && "XC cusp-deficit: correction and rho must share the mesh");
            for (size_t g=0; g<itsRho.size(); ++g) itsRho[g]+=c[g];
            NoteRoute("cusp-deficit", XCRhoSource::CuspDeficit);
            ReportNegativeRho(*this, itsRho, "cusp-deficit");
        }
        else
        {
            DampXCChannel(itsXCMix, ProjectDM(*ex.cd), ex.alpha, itsXCSource);
            itsRho=itsXCMix;   // the running mix lives in its OWN buffer -- see the \warning on itsXCMix
            NoteRoute("DM-source", XCRhoSource::DMSource);
            ReportNegativeRho(*this, itsRho, "DM-source");
        }
    }
    else
    {
        itsRho=ProjectField(*cd);   // non-DM (mixed rho-tilde / seed): the fitter projects the FIELD
        NoteRoute("matrix-free", XCRhoSource::Fitted);
        ReportNegativeRho(*this, itsRho, "matrix-free");
    }
    {
        const rvec_t raw=itsRho;      // R2.1: what XC was handed, measured against the projector it is about to apply
        itsQuad.Symmetrize(itsRho);   // §6a W1: the orbit-mean projector, straight off the FoldedMesh I hold
                                      // (no-op on a free run, so no caller asks whether symmetry was imposed)
        itsGroupResidual=GroupResidualOf(raw, itsRho, {}, {}, itsRho);
    }
}

// δρ of a transition density at my points (R2; pair-shaped since R3 step 3): each block pair through the δ basis's
// Φ tables (Transition_Overlap3C) -- the same tables as Rho, deliberately WITHOUT itsQuad.Symmetrize (see the face)
// and without touching the caches.
namespace {
//! The δ basis's transition pair as the density's projector (q unused: the point route samples δρ itself).
template <class T> class DeltaTransitionProjector : public tTransitionProjector<T>
{
public:
    DeltaTransitionProjector(const BasisSet::Transition_Overlap3C<T>& f, size_t n) : itsF(f), itsN(n) {}
    virtual vec_t<T> Forward(const tobs_t<T>& bra, const tobs_t<T>& ket, const mat_t<T>& dD, const rvec3_t&) const override
    {
        return itsF.TransitionForward(RequireFace<BasisSet::Orbital_DFT_IBS<T,T>>(bra, "SinglesDensitySampler", "the orbital block"),
                                      RequireFace<BasisSet::Orbital_DFT_IBS<T,T>>(ket, "SinglesDensitySampler", "the orbital block"), dD);
    }
    virtual size_t NumCoefficients() const override {return itsN;}
private:
    const BasisSet::Transition_Overlap3C<T>& itsF;
    size_t                                   itsN;
};
template <class T> const BasisSet::Transition_Overlap3C<T>& TransitionFace(const BasisSet::FIT_SF_ABS<T>& fit)
{
    auto* f=dynamic_cast<const BasisSet::Transition_Overlap3C<T>*>(&fit);   // abstract -> abstract
    if (!f) throw std::logic_error("SinglesDensitySampler: this point fit basis has no Transition_Overlap3C face");
    return *f;
}
//! A REAL pair exists only at q = 0 (a q != 0 pair is complex for any structure): a real block handed a wave vector is a composition error.
template <class T> void RequireRealAtQZero(const rvec3_t& q, const char* who)
{
    if constexpr (std::is_same_v<T,double>)
        if (q.x!=0.0 || q.y!=0.0 || q.z!=0.0)
            throw std::logic_error(std::string(who)+": a real transition pair at q != 0 (a q != 0 pair is complex)");
}
//! The channel of \a delta, projectable pair by pair (THROWS with \a who otherwise).
template <class T> const tProjectableTransition<T>& Projectable(const TransitionDensity<T>& delta, const Spin& s, const char* who)
{
    const auto* ch=delta.Channel(s);
    if (!ch) throw std::logic_error(std::string(who)+": the transition density does not resolve this spin channel");
    auto* p=dynamic_cast<const tProjectableTransition<T>*>(ch);   // abstract -> abstract
    if (!p) throw std::logic_error(std::string(who)+": this transition density cannot be projected pair by pair");
    return *p;
}
} // namespace

template <class T> vec_t<T> tSinglesDensitySampler<T>::Sample(const TransitionDensity<T>& delta, const Spin& s) const
{
    const auto& p=Projectable(delta, s, "SinglesDensitySampler::Sample");
    qchem::report::Timed timed("response: XC-mesh delta-rho sampling");
    return p.ProjectOnto(DeltaTransitionProjector<T>(TransitionFace<T>(*itsFit), NumPoints()));
}

template <class T> mat_t<T> tSinglesDensitySampler<T>::Matrix(const tobs_t<T>* bra, const tobs_t<T>* ket, const vec_t<T>& v, const rvec3_t& q) const
{
    RequireRealAtQZero<T>(q, "SinglesDensitySampler::Matrix");
    return TransitionFace<T>(*itsFit).TransitionAdjoint(RequireFace<BasisSet::Orbital_DFT_IBS<T,T>>(*bra, "SinglesDensitySampler", "the orbital block"),
                                                        RequireFace<BasisSet::Orbital_DFT_IBS<T,T>>(*ket, "SinglesDensitySampler", "the orbital block"), v);
}

// The real-block ensure siblings (3c-3): build the real block's OWN typed table first (PhiR), then the
// shared sampling path -- the exact mirror of the complex ensureBlock argument.

// The spin-resolved sibling of Rho: the {up,down} PAIR is cached under ONE density serial (a polarized
// density's Version() forwards to its Up child -- a single scalar cache would hand the Up raster to the
// Down channel).  A polarized composite answers per channel VIEW (each channel GEMMs its own D against the
// SHARED Phi tables); a spin-agnostic density (the seed) collapses to rho/2 per channel, so the first
// iterations run the exact unpolarized collapse (v^sigma(rho/2,rho/2)=v^P(rho)).
template <class T> const rvec_t& tSinglesDensitySampler<T>::RhoPol(const ρ* cd, const Spin& s) const
{
    assert(s!=Spin::None && "SinglesDensitySampler::RhoPol: ask for a channel, not the total");
    this->RequireSampled(cd, itsPolVersion, "SinglesDensitySampler::RhoPol");
    return s==Spin::Up ? itsRhoUp : itsRhoDn;
}
template <class T> void tSinglesDensitySampler<T>::SampleChannels(const ρ* cd) const
{
    assert(cd);
    assert(itsRhoVersion==size_t(-1) && "SinglesDensitySampler: this engine already served the scalar Rho -- the "
           "two rho caches have no cross-invalidation, so one of them would go stale");
    qchem::report::Timed timed("scf: XC-mesh rho sampling (all iterations)");
    // THE CHANNELS THROUGH THE FACE (V1.37): a polarized composite answers its Up/Down VIEWS, each a
    // tDM_CD<T> that GEMMs its own D against the SHARED Phi tables; the matrix-free pair below answers its
    // channel objects; a spin-agnostic density answers null and collapses to rho/2 per channel.
    const ρ* up=ChannelOf(cd, Spin::Up  );
    const ρ* dn=ChannelOf(cd, Spin::Down);
    if (auto* dmUp=dynamic_cast<const tDM_CD<T>*>(up))
    {
        auto* dmDn=&RequireFace<tDM_CD<T>>(dn, "SinglesDensitySampler", "the Down channel beside a D-backed Up channel");
        itsRhoUp=ProjectDM(*dmUp);
        itsRhoDn=ProjectDM(*dmDn);
        NoteRoute("DM(up)", XCRhoSource::DM);
        ReportNegativeRho(*this, itsRhoUp, "DM(up)");
        NoteRoute("DM(dn)", XCRhoSource::DM);
        ReportNegativeRho(*this, itsRhoDn, "DM(dn)");
    }
    else if (up && dn)
    {   // MATRIX-FREE spin-resolved density: the seed (PolarizedSeedCD, SCFSeedingPlan §10) at
        // iteration 0, and -- the expensive case -- the ρ̃-MIXED density (PolarizedMixCD over
        // FourierMixCD) on EVERY Kerker/Pulay iteration.  Neither carries a D, so both batch through
        // the plain ρ face instead of the Phi GEMM: an image-summed atomic sum for the
        // seed, a batched inverse FT over the whole {G} for the mixer.  Its OWN bucket because it is
        // a different algorithm at a different cadence -- lumping it into the GEMM hid the fact that
        // the mixed-density sampling, not the GEMM, was the iteration's largest XC cost.
        // THE REPAIR: each channel of a rho-tilde-mixed density retains the DM-backed channel it was
        // mixed from, so ask for the exact one FIRST and fall back per CHANNEL -- the seed has no source
        // on either while a mixed density has one on both, so a pair-level test would be right today and
        // wrong the first time they differ.
        const ExactSource<T> exUp=ExactSourceOf<T>(up, itsXCSource.fromDM);
        const ExactSource<T> exDn=ExactSourceOf<T>(dn, itsXCSource.fromDM);
        if (exUp && exDn)
        {
            // STALENESS GUARD (see itsSrcVersion): the field's serial just advanced, so the SOURCE's
            // must have too, or XC gets last iteration's D under a cache that believes it is fresh.
            if (exUp.cd->Version()==itsSrcVersion)
                std::cerr<<"[XC DM-source] ** STALE: the mixed field advanced to serial "<<cd->Version()
                         <<" but its retained density matrix did NOT (still "<<itsSrcVersion
                         <<") -- V_xc is being built from the PREVIOUS iteration's D."<<std::endl;
            itsSrcVersion=exUp.cd->Version();
            rvec_t up=ProjectDM(*exUp.cd);
            rvec_t dn=ProjectDM(*exDn.cd);
            if (exUp.corr && exDn.corr)
            {   // N4, per channel: each channel's own rho_mix - rho[D] (the polarized split gives the
                // mixer one FourierMixCD per spin, so the corrections are already channel-private).
                const rvec_t cu=ProjectField(*exUp.corr), cd_=ProjectField(*exDn.corr);
                assert(cu.size()==up.size() && cd_.size()==dn.size());
                for (size_t g=0; g<up.size(); ++g) {up[g]+=cu[g]; dn[g]+=cd_[g];}
                itsRhoUp=up; itsRhoDn=dn;
                NoteRoute("cusp-deficit(up)", XCRhoSource::CuspDeficit);
                ReportNegativeRho(*this, itsRhoUp, "cusp-deficit(up)");
                NoteRoute("cusp-deficit(dn)", XCRhoSource::CuspDeficit);
                ReportNegativeRho(*this, itsRhoDn, "cusp-deficit(dn)");
            }
            else
            {
                DampXCChannel(itsXCMixUp, up, exUp.alpha, itsXCSource);   // match the damping Hartree gets, so the map
                DampXCChannel(itsXCMixDn, dn, exDn.alpha, itsXCSource);   //   is not half-damped
                itsRhoUp=itsXCMixUp; itsRhoDn=itsXCMixDn;
                NoteRoute("DM-source(up)", XCRhoSource::DMSource);
                ReportNegativeRho(*this, itsRhoUp, "DM-source(up)");
                NoteRoute("DM-source(dn)", XCRhoSource::DMSource);
                ReportNegativeRho(*this, itsRhoDn, "DM-source(dn)");
            }
        }
        else
        {
        qchem::report::Timed seed("scf: XC-mesh rho sampling (matrix-free density)");
        itsRhoUp=ProjectField(*up);
        itsRhoDn=ProjectField(*dn);
        NoteRoute("matrix-free(up)", XCRhoSource::Fitted);
        ReportNegativeRho(*this, itsRhoUp, "matrix-free(up)");
        NoteRoute("matrix-free(dn)", XCRhoSource::Fitted);
        ReportNegativeRho(*this, itsRhoDn, "matrix-free(dn)");
        }
    }
    else
    {   // spin-agnostic seed: rho_up=rho_down=rho/2 (the molecular HalfDensity rule, cd85d13c)
        if (auto dm=dynamic_cast<const tDM_CD<T>*>(cd))
        {
            itsRhoUp=ProjectDM(*dm);
            itsSource=XCRhoSource::DM;
        }
        else
        {
            itsRhoUp=ProjectField(*cd);
            itsSource=XCRhoSource::Fitted;
        }
        itsRhoUp*=0.5;
        itsRhoDn=itsRhoUp;
    }
    {
        // Project the (ρ,m) PAIR over the injected quadrature: magnetic (σ tags -> ρ even, m odd with
        // the flip-fixed zeros), grey (each argument averaged independently) or free (a no-op).  The
        // three-way decision belongs to the FoldedMesh, which owns the fold, the σ tags and the
        // flip-fixed audit -- this class only knows WHICH pair to hand it.
        rvec_t rho = itsRhoUp + itsRhoDn;
        rvec_t m   = itsRhoUp - itsRhoDn;
        const rvec_t rho0=rho, m0=m;   // R2.1: the pair XC was handed, measured against the projector it is about to apply
        itsQuad.SymmetrizeSpin(rho, m);
        itsGroupResidual=GroupResidualOf(rho0, rho, m0, m, rho);
        itsRhoUp = 0.5*(rho + m);
        itsRhoDn = 0.5*(rho - m);
    }
}

// The ONE place the injected partition is read: Integral w_A f over each site block.  Not a fit-basis
// question and no longer asked of one -- the mesh arrives from the factory that built it for the basis,
// so this and the basis index the SAME points in the SAME order (one object, two collaborators).
template <class T> rvec_t tSinglesDensitySampler<T>::SiteIntegrals(const rvec_t& f) const
{
    if (!itsQuad.GetMesh()) return rvec_t();
    const qcMesh::Mesh& m=*itsQuad.GetMesh();
    if (m.NSites()==0)
    {   // No site blocks on this mesh (a uniform mesh under the delta fit): the structure's partition at my points, when the factory handed
        // one in (controller ruling 2026-11-28), else "none" -- the facade's result line says which.
        if (!itsSites) return rvec_t();
        {
            std::lock_guard<std::mutex> lock(itsSharesLock.m);
            if (!itsShares) itsShares=itsSites->Shares(m.Points());
        }
        return itsShares->Integrals(f, m.Weights());
    }
    assert(f.size()==itsQuad.GetMesh()->size() && "SinglesDensitySampler: the injected quadrature and the fit "
           "basis must be the same object -- one field value per mesh point");
    return qcMesh::SiteIntegrals(*itsQuad.GetMesh(), f);
}

// <i|v|j>: ASK THE BASIS.  It owns the points, the weights and the Phi table, so the whole quadrature
// -- Phi^dag diag(w v) Phi -- is its operation; this strategy only decides WHICH v to hand it.  That is
// what closed the last weight/coordinate escape (doc/CleanupCandidates.md R1.0 increment 2).
// <i|v|j> THROUGH THE FITTER, exactly as the molecular XC term does it (the Liskov conformance,
// doc/CleanupCandidates.md R1.0): fit the sampled field, then contract against this block.  The fit is
// re-done only when v CHANGES -- the Fock build calls this once per block with the same v, and DoFit
// on a delta basis is a copy, but re-copying per block would still be per-block work for nothing.  One fit PER v
// (FitFor), so the up and down blocks of a concurrent Fock loop never refit each other's fitter mid-contraction.
template <class T> std::shared_ptr<const Fitting::DeltaScalarFit<T>> tSinglesDensitySampler<T>::FitFor(const rvec_t& v) const
{
    auto same=[&](const rvec_t& a)
    {
        if (a.size()!=v.size()) return false;
        for (size_t g=0; g<v.size(); g++) if (a[g]!=v[g]) return false;
        return true;
    };
    std::lock_guard<std::mutex> lock(itsFieldFitsLock.m);
    for (const auto& f : itsFieldFits) if (same(f.v)) return f.fitter;
    std::shared_ptr<Fitting::DeltaScalarFit<T>> fitter;
    if (itsFieldFits.size()>=kFieldFits)                       // recycle the OLDEST slot no block is reading
        for (auto i=itsFieldFits.begin(); i!=itsFieldFits.end(); ++i)
            if (i->fitter.use_count()==1) {fitter=std::move(i->fitter); itsFieldFits.erase(i); break;}
    if (!fitter)
    {
        std::shared_ptr<const BasisSet::FIT_SF_ABS<T>> fb=itsFit;   // Factory takes a non-const lvalue (see the ctor)
        fitter=Fitting::MakeDeltaScalarFitter(fb);
    }
    fitter->DoFit(SampledField(v, NumPoints()));                // under the lock: on a delta basis the fit is a copy
    itsFieldFits.push_back({v, fitter});
    return fitter;
}

template <class T> template <class U> hmat_t<U> tSinglesDensitySampler<T>::MatrixT(const tobs_t<U>* bs, const rvec_t& v) const
{
    const std::shared_ptr<const Fitting::DeltaScalarFit<T>> fitter=FitFor(v);   // held: its slot cannot be recycled
    // TWO scalars on the face, and they DIFFER here (3c-3): the block is U, but the delta fit basis this
    // strategy holds is the run's periodic one, so the fit axis is dcmplx for both.  <U> alone would name
    // <U,U>, which for a real TRIM block is a face no fitter in the tree declares.  And the DFT cross-cast
    // is the XC strategy's, for the reason given on FitContraction: this layer is DFT by construction.
    const auto& orb=RequireFace<BasisSet::Orbital_DFT_IBS<U,T>>(*bs, "SinglesDensitySampler", "basis "+bs->GetID());
    const Fitting::FitContraction<U,T>& contraction=*fitter;   // a block scalar this fit lacks does not compile (V1.34)
    return contraction.Overlap(orb);
}
template <class T> hmat_t<T> tSinglesDensitySampler<T>::Matrix(const tobs_t<T>* bs, const rvec_t& v) const {return MatrixT<T>(bs,v);}
rsmat_t SinglesDensitySampler::Matrix(const robs_t* bs, const rvec_t& v) const {return MatrixT<double>(bs,v);}

// ---- THE DERIVATIVES ON A FREE ATOM-CENTRED MESH (lane B 2026-11-19, READY 4; the controller-approved split of the design note) ------------
// E_xc = Σ_g w_g e(ρ_g), w_g = w_q W(R_owner + u_g).  At fixed D, dE = Σ_g ∂w_g e_g + Σ_g w_g v_g ∂ρ_g: the second sum per block (the
// functions moving, the points riding their owners, the weights HELD: MakeMatrixPullback / MakeMatrixVirial), the first the quadrature's own
// (MakeQuadraturePullback, the mesh builder's weight response; the XC term contracts it with e).
//
// ON THE REPRESENTATIVES OF A FOLDED MESH (the per-orbit consumer, OpenWork §3; lane H 2026-11-24).  The sampler sums over one point per
// orbit at the orbit's weight W_o = |o| w_o, so each per-point contribution c(r_o) to the gradient is taken |o| times: g~ = Σ_o |o| c(r_o).
// A member's contribution is the representative's carried by the edge op (ρ, the mesh and D are all invariant), so the full mesh's
// gradient is the A1 projection P g~ (FoldedMesh::SymmetrizeSiteVectors), the virial likewise (SymmetrizeTensor).  The weight response is
// the FULL mesh's (the parent's), contracted with |o| e_o at each representative and 0 elsewhere (ScatterToRepresentatives).
static void ProjectOntoA1(const BasisSet::FitQuadrature& q, rvec3vec_t& g) {if (q.IsRepresentatives()) q.Parent()->SymmetrizeSiteVectors(g);}
static void ProjectOntoA1(const BasisSet::FitQuadrature& q, rmat3_t& V)   {if (q.IsRepresentatives()) q.Parent()->SymmetrizeTensor(V);}

template <class T> std::string tSinglesDensitySampler<T>::MeshDerivativeGap() const
{
    const auto& m=itsQuad.GetMesh();
    if (!m) return "the XC quadrature has no mesh injected";
    if (itsQuad.HasFold()) return "an IMPOSED-symmetry XC mesh (orbit-rotated grids, a star-averaged rho) gives no geometry derivative yet";
    if (const qcMesh::FoldedMesh* P=itsQuad.Parent())
    {
        const qcMesh::Mesh& pm=*P->GetMesh();
        if (!P->RelatedAtoms()) return "the folded XC mesh's builder supplied no related atoms (which atom each op carries onto which)";
        if (pm.OwnerOffsets().size()!=pm.size() || pm.NSites()==0) return "the folded XC mesh records no point owners (not an atom-centred build)";
        if (!pm.WeightResponse()) return "the folded XC mesh's builder installed no weight response";
        if (m->NSites()!=pm.NSites()) return "the representatives' site blocks are not the folded mesh's";
        return "";
    }
    if (m->OwnerOffsets().size()!=m->size() || m->NSites()==0) return "the XC mesh records no point owners (not an atom-centred build)";
    if (!m->WeightResponse()) return "the XC mesh's builder installed no weight response";
    return "";
}
template <class T> bool tSinglesDensitySampler<T>::HasQuadratureResponse() const {return MeshDerivativeGap().empty();}
template <class T> Outcome<typename tDensitySampler<T>::QuadraturePullback,AutoDiff::NoGradient>
tSinglesDensitySampler<T>::MakeQuadraturePullback(const rvec_t& f, const Structure* st) const
{
    using R=Outcome<typename tDensitySampler<T>::QuadraturePullback,AutoDiff::NoGradient>;
    if (const std::string gap=MeshDerivativeGap(); !gap.empty()) return R::Fail({gap});
    const qcMesh::Mesh& m=*itsQuad.GetMesh();
    if (!st || st->GetNumAtoms()!=m.NSites()) return R::Fail({"the XC mesh's site blocks are not the structure's atoms"});
    if (const qcMesh::FoldedMesh* P=itsQuad.Parent())
    {   // one point per orbit: the full mesh's weight response at |o| e_o on each representative, then the A1 projection
        const qcMesh::Mesh& pm=*P->GetMesh();
        auto r=pm.WeightResponse()->Pullback(pm, P->ScatterToRepresentatives(f));
        P->SymmetrizeSiteVectors(r.gradient);
        P->SymmetrizeTensor(r.virial);
        return R::Ok({r.gradient, r.virial});
    }
    const auto r=m.WeightResponse()->Pullback(m, f);
    return R::Ok({r.gradient, r.virial});
}

// THE BLOCK's ADJOINT FACE (user rulings 2026-12-04, D-POINTSET-CAST: "(a) Evaluatable_IBS", "1a" CentreForward / CentreAdjoint).  Every
// orbital block IS a BasisSet::CentreAdjoint, so the block this sampler is handed per call, Bloch or real TRIM, gives the face by an implicit
// upcast and the sampler uses only that face.  A family without the derivative answers CanAdjoint false and is refused by name (CanT false,
// PointSetOf's Fail, naming the block).
template <class T> template <class U> bool tSinglesDensitySampler<T>::CanT(const tobs_t<U>* bs) const
{
    if (!MeshDerivativeGap().empty()) return false;
    const BasisSet::CentreAdjoint<U>& face=*bs;
    return face.CanAdjoint();
}
template <class T> template <class U> Outcome<typename BasisSet::CentreAdjoint<U>::Result,AutoDiff::NoGradient>
tSinglesDensitySampler<T>::PointSetOf(const tobs_t<U>* bs, const rvec_t& v, const hmat_t<U>& D, const Structure* st) const
{
    using R=Outcome<typename BasisSet::CentreAdjoint<U>::Result,AutoDiff::NoGradient>;
    if (const std::string gap=MeshDerivativeGap(); !gap.empty()) return R::Fail({gap});
    const BasisSet::CentreAdjoint<U>& face=*bs;
    if (!face.CanAdjoint()) return R::Fail({"the orbital block "+bs->Name()+" gives no point-set pullback"});
    const qcMesh::Mesh& m=*itsQuad.GetMesh();
    if (v.size()!=m.size()) return R::Fail({"the XC field is not on the mesh"});
    if (!st || st->GetNumAtoms()!=m.NSites()) return R::Fail({"the XC mesh's site blocks are not the structure's atoms"});
    rvec_t c(m.size());
    const rvec_t& w=m.Weights();
    for (size_t g=0; g<c.size(); g++) c[g]=w[g]*v[g];
    return face.Adjoint(m.Points(), c, D, st);
}
// The GGA sibling of PointSetOf (stage 5b; on the base since the k-fold of 2026-11-29, which calls both): c = w v and b = w 𝐰.
template <class T> template <class U> Outcome<typename BasisSet::CentreAdjoint<U>::Result,AutoDiff::NoGradient>
tSinglesDensitySampler<T>::GGAPointSetOf(const tobs_t<U>* bs, const rvec_t& v, const rvec3vec_t& w, const hmat_t<U>& D, const Structure* st) const
{
    using R=Outcome<typename BasisSet::CentreAdjoint<U>::Result,AutoDiff::NoGradient>;
    if (const std::string gap=MeshDerivativeGap(); !gap.empty()) return R::Fail({gap});
    const BasisSet::CentreAdjoint<U>& face=*bs;
    if (!face.CanAdjointGGA()) return R::Fail({"the orbital block "+bs->Name()+" gives no GGA point-set pullback (its family has no basis Hessian yet)"});
    const qcMesh::Mesh& m=*itsQuad.GetMesh();
    if (v.size()!=m.size() || w.size()!=m.size()) return R::Fail({"the GGA XC field {v, w} is not on the mesh"});
    if (!st || st->GetNumAtoms()!=m.NSites()) return R::Fail({"the XC mesh's site blocks are not the structure's atoms"});
    rvec_t c(m.size()); rvec3vec_t b(m.size());
    const rvec_t& wt=m.Weights();
    for (size_t g=0; g<c.size(); g++) { c[g]=wt[g]*v[g]; b[g]=wt[g]*w[g]; }
    return face.AdjointGGA(m.Points(), c, b, D, st);
}
template <class T> template <class P> rvec3vec_t tSinglesDensitySampler<T>::FinishPullback(const P& p) const
{
    rvec3vec_t g=p.gradient;
    const qcMesh::Mesh& m=*itsQuad.GetMesh();
    for (size_t a=0; a<m.NSites(); a++)
        for (size_t q=m.SiteBegin(a); q<m.SiteEnd(a); q++) g[a]+=p.perPoint[q];   // the point rides its owner
    return g;
}
template <class T> template <class P> rmat3_t tSinglesDensitySampler<T>::FinishVirial(const P& p) const
{
    rmat3_t V=p.moment;
    const rvec3vec_t& Uq=itsQuad.GetMesh()->OwnerOffsets();
    for (size_t q=0; q<Uq.size(); q++)   // the point is X_owner + u (u not strained): moment - perPoint (x) u
    {
        const double pp[3]={p.perPoint[q].x, p.perPoint[q].y, p.perPoint[q].z}, uu[3]={Uq[q].x, Uq[q].y, Uq[q].z};
        for (size_t a=0;a<3;a++) for (size_t b=0;b<3;b++) V(a,b)-=pp[a]*uu[b];
    }
    return V;
}
template <class T> template <class U> Outcome<rvec3vec_t,AutoDiff::NoGradient>
tSinglesDensitySampler<T>::PullbackT(const tobs_t<U>* bs, const rvec_t& v, const hmat_t<U>& D, const Structure* st) const
{
    const auto p=PointSetOf(bs, v, D, st);
    if (!p) return Outcome<rvec3vec_t,AutoDiff::NoGradient>::Fail(p.Error());
    rvec3vec_t g=FinishPullback(*p);
    ProjectOntoA1(itsQuad, g);
    return Outcome<rvec3vec_t,AutoDiff::NoGradient>::Ok(std::move(g));
}
template <class T> template <class U> Outcome<rmat3_t,AutoDiff::NoGradient>
tSinglesDensitySampler<T>::VirialT(const tobs_t<U>* bs, const rvec_t& v, const hmat_t<U>& D, const Structure* st) const
{
    const auto p=PointSetOf(bs, v, D, st);
    if (!p) return Outcome<rmat3_t,AutoDiff::NoGradient>::Fail(p.Error());
    rmat3_t V=FinishVirial(*p);
    ProjectOntoA1(itsQuad, V);
    return Outcome<rmat3_t,AutoDiff::NoGradient>::Ok(V);
}

// THE k-FOLD of the whole-density calls (user ruling 2026-11-22 "yes"; an IRREP fold since D-KFOLDABLE-CAST, 2026-12-04).  Each block (either
// scalar) is one entry; entries whose blocks MY FOLD PLAN names (the factory's \c BasisSet::FoldPlan, never a cast on the block) with one
// non-zero domain AND see the same field (one spin's v, and on a GGA its w) form a group, and a group of two or more goes
// through its first block's IrrepFoldAdjoint::AdjointFolded (a GGA: AdjointGGAFolded, lane S 2026-11-29) with every member's D widened
// onto the complex face.  The rest go alone, exactly as the per-block calls.  Linear end to end: the finish (owners, the u moment) of a summed
// result is the sum of the finishes.  An entry's w null is the LDA call, bit for bit the pre-GGA fold.
template <class T> template <class Res, class Finish, class Add> Outcome<Res,AutoDiff::NoGradient>
tSinglesDensitySampler<T>::FoldedEntriesT(const std::vector<FoldEntry>& e, const Structure* st, Res total, Finish finish, Add add) const
{
    using R=Outcome<Res,AutoDiff::NoGradient>;
    if (const std::string gap=MeshDerivativeGap(); !gap.empty()) return R::Fail({gap});
    auto alone=[&](const FoldEntry& x)->R
    {
        auto one=[&](const auto& p)->R { if (!p) return R::Fail(p.Error()); return R::Ok(finish(*p)); };
        if (x.bs) return x.w ? one(GGAPointSetOf<T>(x.bs, *x.v, *x.w, *x.D, st)) : one(PointSetOf<T>(x.bs, *x.v, *x.D, st));
        return x.w ? one(GGAPointSetOf<double>(x.rbs, *x.v, *x.w, *x.rD, st)) : one(PointSetOf<double>(x.rbs, *x.v, *x.rD, st));
    };
    std::vector<bool> done(e.size(), false);
    for (size_t i=0;i<e.size();i++)
    {
        if (done[i]) continue;
        done[i]=true;
        std::vector<size_t> grp{i};
        const BasisSet::IrrepFold* fi=e[i].Fold();
        if (fi && fi->FoldDomain()[0]!=0)
            for (size_t j=i+1;j<e.size();j++)
                if (!done[j] && e[j].Fold() && e[j].v==e[i].v && e[j].w==e[i].w && e[j].Fold()->FoldDomain()==fi->FoldDomain())
                    { grp.push_back(j); done[j]=true; }
        if (grp.size()==1) { const R r=alone(e[i]); if (!r) return r; add(total, *r); continue; }
        // The group: the lead's face, the weights c = w v (and b = w 𝐰), every member's D on the complex face.
        const qcMesh::Mesh& m=*itsQuad.GetMesh();
        const rvec_t& v=*e[i].v;
        if (v.size()!=m.size() || (e[i].w && e[i].w->size()!=m.size())) return R::Fail({"the XC field is not on the mesh"});
        if (!st || st->GetNumAtoms()!=m.NSites()) return R::Fail({"the XC mesh's site blocks are not the structure's atoms"});
        rvec_t c(m.size());
        const rvec_t& w=m.Weights();
        for (size_t g=0; g<c.size(); g++) c[g]=w[g]*v[g];
        rvec3vec_t b;
        if (e[i].w) { b.resize(m.size()); for (size_t g=0; g<b.size(); g++) b[g]=w[g]*(*e[i].w)[g]; }
        std::vector<chmat_t> widened; widened.reserve(grp.size());   // reserved: the terms point into it
        std::vector<BasisSet::IrrepFoldTerm> terms;
        for (size_t j : grp)
        {
            const FoldEntry& x=e[j];
            if (x.bs)
            {
                if constexpr (std::is_same_v<T,dcmplx>) { terms.push_back({x.Fold(), x.D}); continue; }
                else { chmat_t d(x.D->rows()); for (size_t r=0;r<d.rows();r++) for (size_t s=r;s<d.rows();s++) d(r,s)=dcmplx((*x.D)(r,s),0.0);
                       widened.push_back(std::move(d)); }
            }
            else { chmat_t d(x.rD->rows()); for (size_t r=0;r<d.rows();r++) for (size_t s=r;s<d.rows();s++) d(r,s)=dcmplx((*x.rD)(r,s),0.0);
                   widened.push_back(std::move(d)); }
            terms.push_back({x.Fold(), &widened.back()});
        }
        // The lead block's adjoint face (an implicit upcast) for its refusals, and its fold face (from my plan) for the folded walk.
        auto viaLead=[&]<class U>(const tobs_t<U>* lead, const BasisSet::IrrepFoldAdjoint<U>* fold)->R
        {
            const BasisSet::CentreAdjoint<U>& face=*lead;
            if (!face.CanAdjoint()) return R::Fail({"the orbital block "+lead->Name()+" gives no point-set pullback"});
            if (e[i].w && !face.CanAdjointGGA()) return R::Fail({"the orbital block "+lead->Name()+" gives no GGA point-set pullback (its family has no basis Hessian yet)"});
            const auto p= e[i].w ? fold->AdjointGGAFolded(m.Points(), c, b, terms, st)
                                 : fold->AdjointFolded(m.Points(), c, terms, st);
            if (!p) return R::Fail(p.Error());
            return R::Ok(finish(*p));
        };
        const R r= e[i].bs ? viaLead(e[i].bs, e[i].fold) : viaLead(e[i].rbs, e[i].rfold);
        if (!r) return r;
        add(total, *r);
    }
    return R::Ok(std::move(total));
}
template <class T> template <class Res, class Finish, class Add> Outcome<Res,AutoDiff::NoGradient>
tSinglesDensitySampler<T>::FoldedBlocksT(const SampledBlocks<T>& b, const Structure* st, Res total, Finish finish, Add add) const
{
    std::vector<FoldEntry> e;
    for (const auto& x : b.blocks) e.push_back({x.bs, x.D, nullptr, nullptr, x.v, nullptr, itsFoldPlan.Find(*x.bs), nullptr});
    for (const auto& x : b.real)   e.push_back({nullptr, nullptr, x.bs, x.D, x.v, nullptr, nullptr, itsFoldPlan.Find(*x.bs)});
    return FoldedEntriesT(e, st, std::move(total), finish, add);
}
template <class T> Outcome<rvec3vec_t,AutoDiff::NoGradient> tSinglesDensitySampler<T>::MakeMatrixPullbackBlocks(const SampledBlocks<T>& b, const Structure* st) const
{
    auto r=FoldedBlocksT<rvec3vec_t>(b, st, rvec3vec_t{},
        [this](const auto& p){return this->FinishPullback(p);},
        [](rvec3vec_t& F, const rvec3vec_t& f)
        {
            if (F.size()==0) { F=f; return; }
            if (f.size()!=F.size()) throw std::logic_error("MakeMatrixPullbackBlocks: two blocks answered for different atom counts");
            for (size_t A=0;A<F.size();A++) F[A]+=f[A];
        });
    if (!r) return r;
    rvec3vec_t g=*r;
    ProjectOntoA1(itsQuad, g);   // linear: the projection of the block sum is the sum of the blocks' projections
    return Outcome<rvec3vec_t,AutoDiff::NoGradient>::Ok(std::move(g));
}
template <class T> Outcome<rmat3_t,AutoDiff::NoGradient> tSinglesDensitySampler<T>::MakeMatrixVirialBlocks(const SampledBlocks<T>& b, const Structure* st) const
{
    auto r=FoldedBlocksT<rmat3_t>(b, st, rmat3_t(0,0,0, 0,0,0, 0,0,0),
        [this](const auto& p){return this->FinishVirial(p);},
        [](rmat3_t& V, const rmat3_t& v){V+=v;});
    if (!r) return r;
    rmat3_t V=*r;
    ProjectOntoA1(itsQuad, V);
    return Outcome<rmat3_t,AutoDiff::NoGradient>::Ok(V);
}
template <class T> bool tSinglesDensitySampler<T>::CanPullbackMatrix(const tobs_t<T>* bs) const {return CanT<T>(bs);}
template <class T> bool tSinglesDensitySampler<T>::CanVirialMatrix  (const tobs_t<T>* bs) const {return CanT<T>(bs);}
template <class T> Outcome<rvec3vec_t,AutoDiff::NoGradient> tSinglesDensitySampler<T>::MakeMatrixPullback(const tobs_t<T>* bs, const rvec_t& v, const hmat_t<T>& D, const Structure* st) const
{return PullbackT<T>(bs, v, D, st);}
template <class T> Outcome<rmat3_t,AutoDiff::NoGradient> tSinglesDensitySampler<T>::MakeMatrixVirial(const tobs_t<T>* bs, const rvec_t& v, const hmat_t<T>& D, const Structure* st) const
{return VirialT<T>(bs, v, D, st);}
bool SinglesDensitySampler::CanPullbackMatrix(const robs_t* bs) const {return CanT<double>(bs);}
bool SinglesDensitySampler::CanVirialMatrix  (const robs_t* bs) const {return CanT<double>(bs);}
Outcome<rvec3vec_t,AutoDiff::NoGradient> SinglesDensitySampler::MakeMatrixPullback(const robs_t* bs, const rvec_t& v, const hmat_t<double>& D, const Structure* st) const
{return PullbackT<double>(bs, v, D, st);}
Outcome<rmat3_t,AutoDiff::NoGradient> SinglesDensitySampler::MakeMatrixVirial(const robs_t* bs, const rvec_t& v, const hmat_t<double>& D, const Structure* st) const
{return VirialT<double>(bs, v, D, st);}

template class tSinglesDensitySampler<double>;   // the molecular / atom path (V-XC-ONE-TERM)
template class tSinglesDensitySampler<dcmplx>;   // the periodic path

// ---- THE DENSITY-GRADIENT STRATEGY (GGA stages 2-3, the point route) ------------------------------------------------------------------

template <class T> DeltaGradientProjector<T>::DeltaGradientProjector(std::shared_ptr<const BasisSet::FIT_SF_ABS<T>> fb, const qcMesh::Mesh& mesh)
    : itsFit(std::move(fb))
    , itsPoints(mesh.Points())
{
    if (!dynamic_cast<const BasisSet::Integrals_GradOverlap3C<T,T>*>(itsFit.get()))   // abstract -> abstract
        throw std::invalid_argument("DeltaGradientProjector: the fit basis "+itsFit->Name()+" has no gradient 3-centre overlap "
                                    "(BasisSet::Integrals_GradOverlap3C), so this route cannot sample the density gradient");
    if (itsPoints.size()!=itsFit->GetNumFunctions())
        throw std::logic_error("DeltaGradientProjector: the mesh and the delta basis must be one object -- one point per function");
    const rvec_t& w=mesh.Weights();
    const size_t n=w.size();
    rvec_t w3(3*n);
    for (size_t a=0; a<3; a++) for (size_t g=0; g<n; g++) w3[a*n+g]=w[g];
    itsW3=std::make_shared<const rvec_t>(std::move(w3));
}

template <class T> template <class U>
const ScreenedMatrixIntegrator<U>& DeltaGradientProjector<T>::Integrator(const BasisSet::Orbital_DFT_IBS<U,T>& orb) const
{
    std::lock_guard<std::mutex> lock(itsIntLock.m);   // filled from the parallel Fock pass
    return Cache<U>().GetOrFill(orb.Instance(), [&]
    {
        const auto* face=dynamic_cast<const BasisSet::Integrals_GradOverlap3C<U,T>*>(itsFit.get());   // abstract -> abstract
        if (!face) throw std::logic_error("DeltaGradientProjector: the fit basis has no gradient 3-centre overlap for this block scalar");
        return ScreenedMatrixIntegrator<U>(face->GradOverlap3C(orb), itsW3);
    });
}

template <class T> Projections DeltaGradientProjector<T>::ProjectField(const DifferentiableFunction<double>& f) const
{
    const size_t n=itsPoints.size();
    rvec_t c(3*n);
    for (size_t g=0; g<n; g++)
    {
        const rvec3_t d=f.Gradient(itsPoints[g]);
        c[g]=d.x; c[n+g]=d.y; c[2*n+g]=d.z;
    }
    return Projections(std::move(c));
}

template <class T, class Base> tSinglesGradientSampler<T,Base>::tSinglesGradientSampler(typename tSinglesDensitySampler<T>::fit_t fit,
                                                                                         BasisSet::FitQuadrature quad, BasisSet::FoldPlan folds)
    : Base(fit, quad, {}, {}, {}, std::move(folds))
    , itsGrad(fit, *quad.GetMesh())
{
    if (!this->itsQuad.CanSymmetrizeVectors())
        throw std::invalid_argument("tSinglesGradientSampler: a FOLDED quadrature star-averages rho over orbits, and the density gradient "
                                    "is a vector field the fold must rotate -- this fold's builder supplied no op rotations to do it with");
}

template <class T, class Base> rvec3vec_t tSinglesGradientSampler<T,Base>::Unpack(const rvec_t& c) const
{
    const size_t n=this->NumPoints();
    if (c.size()!=3*n) throw std::logic_error("tSinglesGradientSampler: a gradient projection is not three components per point");
    rvec3vec_t out(n);
    for (size_t g=0; g<n; g++) out[g]=rvec3_t(c[g], c[n+g], c[2*n+g]);
    return out;
}
template <class T, class Base> rvec3vec_t tSinglesGradientSampler<T,Base>::ProjectGradDM(const tDM_CD<T>& dm) const
{
    return Unpack(dm.Project(itsGrad).Vector());   // the density contracts its D into the gradient tensor
}
template <class T, class Base> rvec3vec_t tSinglesGradientSampler<T,Base>::ProjectGradField(const ρ& cd) const
{
    return Unpack(itsGrad.ProjectField(cd).Vector());
}

template <class T, class Base> const rvec3vec_t& tSinglesGradientSampler<T,Base>::GradRhoPol(const ρ* cd, const Spin& s) const
{
    if (s==Spin::None) throw std::logic_error("tSinglesGradientSampler::GradRhoPol: ask for a channel, not the total");
    this->RequireSampled(cd, itsGradVersion, "tSinglesGradientSampler::GradRhoPol");
    return s==Spin::Up ? itsGradUp : itsGradDn;
}

template <class T, class Base> void tSinglesGradientSampler<T,Base>::RefreshGradientForDensity(const ρ* cd) const
{
    RefreshForDensity(cd, true);
    this->SampleOnce(cd, itsGradVersion, [&]
    {
        qchem::report::Timed timed("scf: XC-mesh grad-rho sampling (all iterations)");
        const ρ* up=ChannelOf(cd, Spin::Up  );
        const ρ* dn=ChannelOf(cd, Spin::Down);
        auto refuseMixed=[](const ρ* c)
        {
            if (ExactSourceOf<T>(c, /*fromDM*/false))
                throw std::logic_error("tSinglesGradientSampler: a density mixed as a field with its exact source retained (the cusp-deficit "
                                       "route) -- its correction is a G-series whose gradient no field gives yet, so a GGA on the point "
                                       "route needs rho[D] at the points (D-mixing); the policy layer should have chosen it");
        };
        if (auto* dmUp=dynamic_cast<const tDM_CD<T>*>(up))
        {
            auto* dmDn=dynamic_cast<const tDM_CD<T>*>(dn);
            if (!dmDn) throw std::logic_error("tSinglesGradientSampler: a D-backed Up channel beside a matrix-free Down channel");
            itsGradUp=ProjectGradDM(*dmUp);
            itsGradDn=ProjectGradDM(*dmDn);
        }
        else if (up && dn)
        {
            refuseMixed(up); refuseMixed(dn);
            itsGradUp=ProjectGradField(*up);
            itsGradDn=ProjectGradField(*dn);
        }
        else
        {   // spin-agnostic: grad rho_up = grad rho_down = grad rho / 2 (the HalfDensity rule RhoPol applies)
            if (auto dm=dynamic_cast<const tDM_CD<T>*>(cd)) itsGradUp=ProjectGradDM(*dm);
            else {refuseMixed(cd); itsGradUp=ProjectGradField(*cd);}
            for (auto& d : itsGradUp) d*=0.5;
            itsGradDn=itsGradUp;
        }
        // THE VECTOR STAR AVERAGE beside RhoPol's scalar one, over the same fold in the same refresh (a no-op on a free run): grad rho even,
        // grad m odd under a magnetic fold, each channel under a grey one.
        this->itsQuad.SymmetrizeGradSpin(itsGradUp, itsGradDn);
    });
}

template <class T, class Base> const rvec_t& tSinglesGradientSampler<T,Base>::Rho(const ρ* cd) const
{
    this->RequireSampled(cd, itsRhoSumVersion, "tSinglesGradientSampler::Rho");
    return itsRhoSum;
}

template <class T, class Base> void tSinglesGradientSampler<T,Base>::RefreshForDensity(const ρ* cd, bool polarized) const
{
    Base::RefreshForDensity(cd, true);
    if (!polarized) this->SampleOnce(cd, itsRhoSumVersion, [&]{itsRhoSum=this->RhoPol(cd, Spin::Up)+this->RhoPol(cd, Spin::Down);});
}

template <class T, class Base> template <class U>
hmat_t<U> tSinglesGradientSampler<T,Base>::MatrixVW(const tobs_t<U>* bs, const rvec_t& v, const rvec3vec_t& w) const
{
    const size_t n=this->NumPoints();
    if (v.size()!=n || w.size()!=n) throw std::invalid_argument("tSinglesGradientSampler::Matrix: v and w must be one entry per point");
    rvec_t c(3*n);
    for (size_t g=0; g<n; g++) {c[g]=w[g].x; c[n+g]=w[g].y; c[2*n+g]=w[g].z;}
    const auto& orb=RequireFace<BasisSet::Orbital_DFT_IBS<U,T>>(*bs, "SinglesDensitySampler", "basis "+bs->GetID());   // the DFT tier, as the LDA Matrix asks it
    hmat_t<U> H=this->template MatrixT<U>(bs, v);                                // v chi_i chi_j, through the LDA path
    H+=itsGrad.template Integrator<U>(orb).Adjoint(c);                           // + w . grad(chi_i chi_j), through the gradient tensor
    return H;
}
template <class T, class Base> hmat_t<T> tSinglesGradientSampler<T,Base>::Matrix(const tobs_t<T>* bs, const rvec_t& v, const rvec3vec_t& w) const
{
    return MatrixVW<T>(bs, v, w);
}

// THE GGA FORCE's orbital side (stage 5b): c = w v and b = w 𝐰 on the mesh, the block's GGA point-set pullback, the points riding their owners
// (FinishPullback, as the LDA pullback).  On a representatives mesh the A1 projection follows, as the LDA path's (ProjectOntoA1): b_g = w_g 𝐰_g
// is carried by each edge op exactly as ∇ρ is, so a member's contribution is the representative's rotated, as for the scalar terms.
template <class T, class Base> template <class U> bool tSinglesGradientSampler<T,Base>::CanGGA(const tobs_t<U>* bs) const
{
    if (!this->MeshDerivativeGap().empty()) return false;
    const BasisSet::CentreAdjoint<U>& face=*bs;
    return face.CanAdjointGGA();
}
template <class T, class Base> template <class U> Outcome<rvec3vec_t,AutoDiff::NoGradient>
tSinglesGradientSampler<T,Base>::PullbackGGAT(const tobs_t<U>* bs, const rvec_t& v, const rvec3vec_t& w, const hmat_t<U>& D, const Structure* st) const
{
    const auto p=this->template GGAPointSetOf<U>(bs, v, w, D, st);
    if (!p) return Outcome<rvec3vec_t,AutoDiff::NoGradient>::Fail(p.Error());
    rvec3vec_t g=this->FinishPullback(*p);
    ProjectOntoA1(this->itsQuad, g);
    return Outcome<rvec3vec_t,AutoDiff::NoGradient>::Ok(std::move(g));
}
// THE GGA VIRIAL's orbital side (stage 5c): the GGA moment with the points riding their owners (FinishVirial, as the LDA virial).
template <class T, class Base> template <class U> Outcome<rmat3_t,AutoDiff::NoGradient>
tSinglesGradientSampler<T,Base>::VirialGGAT(const tobs_t<U>* bs, const rvec_t& v, const rvec3vec_t& w, const hmat_t<U>& D, const Structure* st) const
{
    const auto p=this->template GGAPointSetOf<U>(bs, v, w, D, st);
    if (!p) return Outcome<rmat3_t,AutoDiff::NoGradient>::Fail(p.Error());
    rmat3_t V=this->FinishVirial(*p);
    ProjectOntoA1(this->itsQuad, V);
    return Outcome<rmat3_t,AutoDiff::NoGradient>::Ok(V);
}
template <class T, class Base> bool tSinglesGradientSampler<T,Base>::CanPullbackMatrixGGA(const tobs_t<T>* bs) const {return CanGGA<T>(bs);}
template <class T, class Base> Outcome<rvec3vec_t,AutoDiff::NoGradient>
tSinglesGradientSampler<T,Base>::MakeMatrixPullbackGGA(const tobs_t<T>* bs, const rvec_t& v, const rvec3vec_t& w, const hmat_t<T>& D, const Structure* st) const
{return PullbackGGAT<T>(bs, v, w, D, st);}
template <class T, class Base> Outcome<rmat3_t,AutoDiff::NoGradient>
tSinglesGradientSampler<T,Base>::MakeMatrixVirialGGA(const tobs_t<T>* bs, const rvec_t& v, const rvec3vec_t& w, const hmat_t<T>& D, const Structure* st) const
{return VirialGGAT<T>(bs, v, w, D, st);}

// THE k-FOLD of the GGA force and virial (lane S 2026-11-29): the base's fold engine with each entry's {v, w}, finished and A1-projected as
// the single-block calls (linear, so the finish and the projection of the sum are the sum of theirs).
template <class T, class Base> std::vector<typename Base::FoldEntry> tSinglesGradientSampler<T,Base>::GGAEntries(const SampledBlocksGGA<T>& b) const
{
    std::vector<typename Base::FoldEntry> e;
    for (const auto& x : b.blocks)
    {
        if (!x.w) throw std::invalid_argument("tSinglesGradientSampler: a GGA block arrived without its gradient adjoint w");
        e.push_back({x.bs, x.D, nullptr, nullptr, x.v, x.w, this->itsFoldPlan.Find(*x.bs), nullptr});
    }
    for (const auto& x : b.real)
    {
        if (!x.w) throw std::invalid_argument("tSinglesGradientSampler: a GGA block arrived without its gradient adjoint w");
        e.push_back({nullptr, nullptr, x.bs, x.D, x.v, x.w, nullptr, this->itsFoldPlan.Find(*x.bs)});
    }
    return e;
}
template <class T, class Base> Outcome<rvec3vec_t,AutoDiff::NoGradient>
tSinglesGradientSampler<T,Base>::MakeMatrixPullbackBlocksGGA(const SampledBlocksGGA<T>& b, const Structure* st) const
{
    auto r=this->FoldedEntriesT(GGAEntries(b), st, rvec3vec_t{},
        [this](const auto& p){return this->FinishPullback(p);},
        [](rvec3vec_t& F, const rvec3vec_t& f)
        {
            if (F.size()==0) { F=f; return; }
            if (f.size()!=F.size()) throw std::logic_error("MakeMatrixPullbackBlocksGGA: two blocks answered for different atom counts");
            for (size_t A=0;A<F.size();A++) F[A]+=f[A];
        });
    if (!r) return r;
    rvec3vec_t g=*r;
    ProjectOntoA1(this->itsQuad, g);
    return Outcome<rvec3vec_t,AutoDiff::NoGradient>::Ok(std::move(g));
}
template <class T, class Base> Outcome<rmat3_t,AutoDiff::NoGradient>
tSinglesGradientSampler<T,Base>::MakeMatrixVirialBlocksGGA(const SampledBlocksGGA<T>& b, const Structure* st) const
{
    auto r=this->FoldedEntriesT(GGAEntries(b), st, rmat3_t(0,0,0, 0,0,0, 0,0,0),
        [this](const auto& p){return this->FinishVirial(p);},
        [](rmat3_t& V, const rmat3_t& v){V+=v;});
    if (!r) return r;
    rmat3_t V=*r;
    ProjectOntoA1(this->itsQuad, V);
    return Outcome<rmat3_t,AutoDiff::NoGradient>::Ok(V);
}

// THE GGA RESPONSE'S SAMPLING (GGA stage 6): ∇δρ pair by pair through the δ basis's transition gradient pair, the 3N vector split into its
// components; the {v, W} adjoint is the value pair's plus the gradient pair's, on the same tables.
namespace {
template <class T> class DeltaTransitionGradProjector : public tTransitionProjector<T>
{
public:
    DeltaTransitionGradProjector(const BasisSet::Transition_GradOverlap3C<T>& f, size_t n) : itsF(f), itsN(n) {}
    virtual vec_t<T> Forward(const tobs_t<T>& bra, const tobs_t<T>& ket, const mat_t<T>& dD, const rvec3_t&) const override
    {
        return itsF.TransitionGradForward(RequireFace<BasisSet::Orbital_DFT_IBS<T,T>>(bra, "SinglesDensitySampler", "the orbital block"),
                                          RequireFace<BasisSet::Orbital_DFT_IBS<T,T>>(ket, "SinglesDensitySampler", "the orbital block"), dD);
    }
    virtual size_t NumCoefficients() const override {return 3*itsN;}
private:
    const BasisSet::Transition_GradOverlap3C<T>& itsF;
    size_t                                       itsN;
};
template <class T> const BasisSet::Transition_GradOverlap3C<T>& TransitionGradFace(const BasisSet::FIT_SF_ABS<T>& fit)
{
    auto* f=dynamic_cast<const BasisSet::Transition_GradOverlap3C<T>*>(&fit);   // abstract -> abstract
    if (!f) throw std::logic_error("SinglesGradientSampler: this point fit basis has no Transition_GradOverlap3C face (a GGA response needs it)");
    return *f;
}
} // namespace

template <class T, class Base> std::array<vec_t<T>,3> tSinglesGradientSampler<T,Base>::SampleGradient(const TransitionDensity<T>& delta, const Spin& s) const
{
    const auto& p=Projectable(delta, s, "SinglesGradientSampler::SampleGradient");
    qchem::report::Timed timed("response: XC-mesh delta-grad-rho sampling");
    const size_t n=this->NumPoints();
    const vec_t<T> c=p.ProjectOnto(DeltaTransitionGradProjector<T>(TransitionGradFace<T>(*this->itsFit), n));
    std::array<vec_t<T>,3> out;
    for (size_t a=0; a<3; a++) out[a]=blazem::subvector(c, a*n, n);
    return out;
}

template <class T, class Base> mat_t<T> tSinglesGradientSampler<T,Base>::Matrix(const tobs_t<T>* bra, const tobs_t<T>* ket, const vec_t<T>& v,
                                                                              const std::array<vec_t<T>,3>& W, const rvec3_t& q) const
{
    const size_t n=this->NumPoints();
    if (v.size()!=n || W[0].size()!=n || W[1].size()!=n || W[2].size()!=n)
        throw std::invalid_argument("SinglesGradientSampler::Matrix: v and the three components of W must be one entry per point");
    vec_t<T> c(3*n);
    for (size_t a=0; a<3; a++) blazem::subvector(c, a*n, n)=W[a];
    const auto& b=RequireFace<BasisSet::Orbital_DFT_IBS<T,T>>(*bra, "SinglesDensitySampler", "the orbital block");
    const auto& k=RequireFace<BasisSet::Orbital_DFT_IBS<T,T>>(*ket, "SinglesDensitySampler", "the orbital block");
    return mat_t<T>(Base::Matrix(bra, ket, v, q)+TransitionGradFace<T>(*this->itsFit).TransitionGradAdjoint(b, k, c));
}

template class DeltaGradientProjector<double>;
template class DeltaGradientProjector<dcmplx>;
template class tSinglesGradientSampler<double>;                          // stage 2: the molecular point route
template class tSinglesGradientSampler<dcmplx, SinglesDensitySampler>;   // stage 3: the periodic point route
// The member templates the interface's inline faces call (a class instantiation does not reach them): each lineage's block scalars.
template const ScreenedMatrixIntegrator<double>& DeltaGradientProjector<double>::Integrator<double>(const BasisSet::Orbital_DFT_IBS<double,double>&) const;
template const ScreenedMatrixIntegrator<double>& DeltaGradientProjector<dcmplx>::Integrator<double>(const BasisSet::Orbital_DFT_IBS<double,dcmplx>&) const;
template const ScreenedMatrixIntegrator<dcmplx>& DeltaGradientProjector<dcmplx>::Integrator<dcmplx>(const BasisSet::Orbital_DFT_IBS<dcmplx,dcmplx>&) const;
template hmat_t<double> tSinglesGradientSampler<dcmplx, SinglesDensitySampler>::MatrixVW<double>(const tobs_t<double>*, const rvec_t&, const rvec3vec_t&) const;
template bool tSinglesGradientSampler<dcmplx, SinglesDensitySampler>::CanGGA<double>(const tobs_t<double>*) const;
template Outcome<rvec3vec_t,AutoDiff::NoGradient> tSinglesGradientSampler<dcmplx, SinglesDensitySampler>::PullbackGGAT<double>(const tobs_t<double>*, const rvec_t&, const rvec3vec_t&, const hmat_t<double>&, const Structure*) const;
template Outcome<rmat3_t,AutoDiff::NoGradient> tSinglesGradientSampler<dcmplx, SinglesDensitySampler>::VirialGGAT<double>(const tobs_t<double>*, const rvec_t&, const rvec3vec_t&, const hmat_t<double>&, const Structure*) const;

} //namespace
