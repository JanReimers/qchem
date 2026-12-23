// File: Hamiltonian/Internal/Imp/PWTerms_XC.C  the XC TERMS -- the thin layer that owns the FUNCTIONAL and nothing else.
//
// One implementation unit of module qchem.Hamiltonian.Internal.PWTerms.  Split 2026-09-08 out of a
// single 1213-line Imp/PWTerms.C (user: "PWTerms.C is huge, again doing too many things") into the
// interface-plus-many-Imp-units shape Internal/Terms.C has always had.  Helpers shared by more than
// one unit (NarrowExact, SampledField) live in the module INTERFACE's non-exported section, which is
// exactly what module-internal linkage is for -- they are visible to every unit of this module and to
// nothing outside it.
module;
#include <cassert>
module qchem.Hamiltonian.Internal.PWTerms;
import std.compat;
import qchem.NanMax;   // NanMax / NanMin: a max or min that keeps a NaN (D-NAN-SWALLOW-PROD)
import qchem.Energy;
import qchem.ChargeDensity;
import qchem.BasisSet.Orbital_DFT_IBS;         // cast bs UP to the reciprocal-space DFT capability (Hartree/XC)
import qchem.Fitting.FunctionFitter;        // Fitting::Factory (both PW fitters) + ProjectedDensity_G / ProjectedScalar_R
import qchem.Blaze;                            // blazem::zeroH<dcmplx> (the null-PP V_long block)
import qchem.Mesh.Quadrature;                 // qcMesh::Mesh (the cVxc_DFT engine's quadrature mesh)
import qchem.Reporting;                       // Timed (the setup/scf timing ledger)
import qchem.Timing;      // the timing ledger
import qchem.Mesh.Recipe;                     // SamplingSlot / SamplingAccuracy (the rho-tilde sampler's tolerance, step 2)


namespace qchem::Hamiltonian
{

// ---- cVxc_DFT ------------------------------------------------------------------------------------------

// Built with the SHARED quadrature engine (mesh + Phi tables + per-serial rho) and the imposed spin subgroup.
template <class T> tVxc_DFT<T>::tVxc_DFT(const xc_t& xc, sampler_t quad, SpinGroup g) requires std::is_same_v<T,double>
    : itsXc(xc)
    , itsSampler(std::move(quad))
    , itsGroup(g)
{
    assert(itsXc);
    assert(itsSampler);
}
// A Bloch run keeps the same sampler for the real-TRIM and response faces: ONE engine, two views.
template <class T> tVxc_DFT<T>::tVxc_DFT(const xc_t& xc, std::shared_ptr<const ChargeDensity::DensitySampler> quad, SpinGroup g)
    requires std::is_same_v<T,dcmplx>
    : itsXc(xc)
    , itsSampler(quad)
    , itsGroup(g)
{
    assert(itsXc);
    assert(itsSampler);
    itsBloch.periodic=std::move(quad);
}

// THE CHANNEL RASTERS -- the one place the imposed subgroup is read on the Fock/energy path.  Polarized:
// the sampler's {up,dn} pair (a spin-agnostic seed collapses to rho/2 per channel INSIDE RhoPol).  SU(2):
// the folded doublet's one raster, halved into `scratch` and handed over as BOTH channels -- the exact
// zeta=0 collapse, so the functional's spin-native face reproduces the old scalar path bit for bit
// (2*(rho/2)==rho; VWN routes exact zeta=0 through its scalar formula).
template <class T> typename tVxc_DFT<T>::Rasters tVxc_DFT<T>::ChannelRasters(const ρ* cd, rvec_t& scratch) const
{
    if (itsGroup==SpinGroup::Polarized)
        return {itsSampler->RhoPol(cd,Spin::Up), itsSampler->RhoPol(cd,Spin::Down)};
    scratch=0.5*itsSampler->Rho(cd);
    return {scratch, scratch};
}

// v^sigma(rho_up, rho_dn) pointwise on the channel rasters, then the engine's Phi-table quadrature (one
// GEMM).  ONE body for both block scalars (Step 3c): the rasters are block-independent; only the final
// quadrature (typed Phi table) differs.  A folded-doublet block (Spin::None) is the same field either
// channel would see, so it asks for Up by convention.
template <class T> rvec_t tVxc_DFT<T>::PotentialAt(const Spin& fs, const Rasters& r) const
{
    rvec_t v(r.up.size());
    for (size_t g=0; g<v.size(); g++) v[g]=itsXc->GetVxc(r.up[g], r.dn[g], fs);
    return v;
}
// The block path (V1.41 stage 2, ruling C): it READS what the refresh built for \a cd and computes nothing from rho.  A
// miss is a caller that skipped the refresh, a broken contract no caller can act on, so it throws.
template <class T> const typename tVxc_DFT<T>::Refreshed& tVxc_DFT<T>::RefreshedFor(DensityID id) const
{
    if (id.IsNone() || !(id==itsRefreshed.id))
        throw std::logic_error("tVxc_DFT: block asked for a density the refresh did not see (RefreshForDensity first)");
    // What THIS V_xc saw (pin 28): recorded by the FOCK pass, which is the only pass that asks for blocks, so the energy
    // pass at rho_out reports the source and group residual of the potential the Fock was built from.
    std::lock_guard<std::mutex> lock(itsFockSourceLock.m);
    itsFockSource=itsRefreshed.source;
    itsFockDensityIsRhoD=itsRefreshed.densityIsRhoD;
    itsFockGroupResidual=itsRefreshed.groupResidual;
    return itsRefreshed;
}
template <class T> hmat_t<T> tVxc_DFT<T>::MakeMatrix(const tobs_t<T>* bs, const Spin& s, DensityID id) const
{
    return BlockOn(*itsSampler, bs, s, id);
}
template <class T> template <class U, class S> hmat_t<U> tVxc_DFT<T>::BlockOn(const S& sampler, const tobs_t<U>* bs, const Spin& s, DensityID id) const
{
    const Refreshed& R=RefreshedFor(id);
    const int c = s==Spin::Down ? 1 : 0;
    SizeFourierSampling(s, R, [&](const rvec_t& f){return sampler.Matrix(bs, f);});
    return sampler.Matrix(bs, R.v[c]);
}

template <class T> rsmat_t tVxc_DFT<T>::RealBlock(const robs_t* bs, const Spin& s, DensityID id) const requires std::is_same_v<T,dcmplx>
{
    return BlockOn(*itsBloch.periodic, bs, s, id);
}

// THE ONE TOLERANCE tau on max|delta rho| of a Fourier series sampled on my points (the rho-tilde sampler, step 2; doc/Pins.md pin 31).
// RIGOROUS, per consumer of the sampled field, each prefactor an integral this quadrature answers:
//   - the XC energy:     |dE_xc| <= tau Sum_sigma Integral |v_xc^sigma|                 => tau_E = target / P_E;
//   - a matrix element:  |dH_ij^sigma| <= tau max_i <i| Sum_t |f_xc^{sigma t}| |i>       => tau_H = target / P_H
//     (Cauchy-Schwarz on a non-negative weight: |<i|w|j>| <= sqrt(<i|w|i><j|w|j>) <= max_i <i|w|i>);
//   - the SCF residual:  the L1 distance of a sampled pair moves by <= 2 tau Integral 1, per electron of the smaller channel, which
//     may use the share kappa_R of the density gate (a CALIBRATION, GridAccuracy::samplerResidualMargin) => tau_R.
// An energy run takes min(tau_E, tau_R), a geometry run min(tau_E, tau_H, tau_R).  ON THE SEED, once (user ruling 2026-11-04: never a
// per-iteration input): every block of the first Fock build lowers it, and the sampler's first SIZED Load freezes it.
template <class T> template <class Mat>
void tVxc_DFT<T>::SizeFourierSampling(const Spin& s, const Refreshed& R, Mat matrixOf) const
{
    const rvec_t& v=R.v[s==Spin::Down ? 1 : 0];
    SamplingSlot* tgt=itsSampler->FourierTarget();
    if (!tgt || tgt->loads>0 || !(tgt->accuracy.target>0.0)) return;   // no stated accuracy, or tau already frozen by its first use
    std::lock_guard<std::mutex> lock(itsSamplingLock.m);
    const SamplingAccuracy& A=tgt->accuracy;
    const bool pol=itsGroup==SpinGroup::Polarized;
    rvec_t av(v.size());
    for (size_t g=0; g<v.size(); g++) av[g]=std::fabs(v[g]);
    itsSeedPE[s==Spin::Down ? 1 : 0]=itsSampler->Integrate(av);
    const double PE = pol ? itsSeedPE[0]+itsSeedPE[1] : itsSeedPE[0];
    double tau=A.target/PE;
    std::string from="the XC energy";
    if (A.perElement)
    {
        const auto M=matrixOf(R.seedFxc[s==Spin::Down ? 1 : 0]);
        for (size_t i=0; i<M.rows(); i++) itsSeedPH=qchem::NanMax(itsSeedPH, std::abs(M(i,i)));
        if (std::isnan(itsSeedPH))   // a NaN diagonal would be dropped and tau set from the rest (D-NAN-SWALLOW-PROD)
            throw std::runtime_error("Vxc_DFT: the seed F_xc has a NaN diagonal element -- no XC tolerance can be set from it");
        if (itsSeedPH>0.0 && A.target/itsSeedPH<tau) {tau=A.target/itsSeedPH; from="the XC matrix elements";}
    }
    if (A.residualGate>0.0)
    {
        const double N=R.seedN;
        const double W=itsSampler->Integrate(rvec_t(v.size(), 1.0));
        if (N>0.0 && W>0.0)
            if (const double tR=A.residualMargin*A.residualGate*N/(2.0*W); tR<tau) {tau=tR; from="the SCF residual";}
    }
    // The consumer's target, and the SIZING tolerance: the run's ONE tightening (decided at an SCF boundary by SolidCalculation, never here)
    // shrinks the latter only.
    if (!(tgt->tauTarget>0.0) || tau<tgt->tauTarget) {tgt->tauTarget=tau; tgt->tau=tau*A.tauScale; tgt->tauFrom=from;}
}

template <class T> void tVxc_DFT<T>::ReportFourierSampling() const
{
    const SamplingSlot* tgt=itsSampler->FourierTarget();
    if (!tgt || tgt->loads==0 || itsSamplingReported) return;
    std::lock_guard<std::mutex> lock(itsSamplingLock.m);
    if (itsSamplingReported) return;
    // ONCE, when the sampler's first sized use froze tau: the settings the whole SCF runs under.  What it DELIVERS is the samp/τ column.
    std::ostringstream os;   // its own stream: the console's ambient precision would round tau away
    os<<"[XC sampling] rho-tilde NUFFT: tau "<<tgt->tauTarget<<" (set by "<<tgt->tauFrom<<" on the seed: P_E "<<itsSeedPE[0]+itsSeedPE[1];
    if (itsSeedPH>0.0) os<<", P_H "<<itsSeedPH;
    os<<"), eta "<<tgt->accuracy.eta;
    if (tgt->accuracy.tauScale<1.0) os<<", sized at the TIGHTENED "<<tgt->tau<<" (x"<<tgt->accuracy.tauScale<<")";
    std::cout<<os.str()<<std::endl;
    qchem::report::Scope here("xcSampling");
    qchem::report::Set("tau", tgt->tauTarget);
    qchem::report::Set("tauSizing", tgt->tau);
    qchem::report::Set("tauFrom", tgt->tauFrom);
    qchem::report::Set("seedPE", itsSeedPE[0]+itsSeedPE[1]);
    if (itsSeedPH>0.0) qchem::report::Set("seedPH", itsSeedPH);
    qchem::report::Set("eta", tgt->accuracy.eta);
    qchem::report::Set("tauScale", tgt->accuracy.tauScale);
    itsSamplingReported=true;
}

template <class T> void tVxc_DFT<T>::GetEnergy(EnergyBreakdown& te, const tDM_CD<T>* cd) const
{
    rvec_t half;
    const Rasters r=ChannelRasters(cd, half);   // reuses the iteration's rasters (same density serial)
    rvec_t exc(r.up.size()), rho(r.up.size());
    // E_xc = Integral e(rho_up,rho_dn), the PER-VOLUME energy density, because that is the form that
    // COMPOSES: exchange contributes Sum_sigma eps_x(rho_sigma) rho_sigma and correlation eps_c rho_tot, and
    // those share no denominator.
    for (size_t g=0; g<exc.size(); g++) { exc[g]=itsXc->GetExcDensity(r.up[g], r.dn[g]); rho[g]=r.up[g]+r.dn[g]; }
    // THE PIN-28 CERTIFICATE travels with the energy (fail closed, user ruling 2026-11-15): the last V_xc build's density answered
    // HasNoFitComponent and its sampler said how it handed that density to XC; ChargeDensity::CertifiesRhoD combines the two.  No build
    // yet, or any case not on its list, is uncertified.
    te.AddXC(itsSampler->Integrate(exc), std::nullopt,
             itsFockSource ? ChargeDensity::CertificateLabel(*itsFockSource, itsFockDensityIsRhoD) : "",
             itsFockSource && ChargeDensity::CertifiesRhoD(*itsFockSource, itsFockDensityIsRhoD));
    // The charge accounting of the same density: the mesh-charge leak (the quadrature's health metric --
    // CP2K's grid-charge-lost readout) is the quadrature integral of rho vs the analytic Tr(DS).  The integrated site moments are the
    // Hamiltonian's, on the same mesh (V-NONLINEAR-MESH): it writes them beside this energy.
    te.charge.lost        = itsSampler->Integrate(rho) - cd->GetTotalCharge();
    te.charge.xcGroupResidual = itsFockGroupResidual;
    ReportFourierSampling();
    // THE samp/τ COLUMN: the worst audited delivered/tau of the sized samplings since the last energy that saw new ones (one iteration's:
    // the Fock build's correction and the residual pair).  An energy pass with no new samplings (GDM's line search) repeats the value.
    if (SamplingSlot* tgt=itsSampler->FourierTarget(); tgt && tgt->loads>0)
    {
        std::lock_guard<std::mutex> lock(itsSamplingLock.m);
        if (tgt->loads!=itsSamplingLastLoads) {itsSamplingShown=tgt->TakeWindow(); itsSamplingLastLoads=tgt->loads;}
        te.charge.samplingOverTau=itsSamplingShown;
    }
}

// THE RESPONSE (R2; both block scalars, lane A 2026-12-19): the ALDA kernel at the linearisation density, times δρ_σ, gathered by the same adjoint.  The kernel arrays are
// built ONCE per kernel (Linearise), δv once per δ (ForDelta); both live in objects the kernel owns (V-RESPONSE-STATE stage 2).
namespace
{
struct LDAKernelArrays { rvec_t fuu, fud, fdu, fdd; };

template <class T> class LDAResponse : public TermResponse<T>
{
public:
    LDAResponse(std::shared_ptr<const ChargeDensity::tTransitionSampler<T>> ts, vec_t<T> up, vec_t<T> dn, rvec3_t q)
        : itsSampler(std::move(ts)), itsDvUp(std::move(up)), itsDvDn(std::move(dn)), itsQ(q) {}
    // A folded-doublet block (Spin::None) sees the same δv either channel would: Up by convention, as MakeMatrixT.
    virtual mat_t<T> GetMatrix(const tobs_t<T>* bra, const tobs_t<T>* ket, const Spin& s) const override
    {return itsSampler->Matrix(bra, ket, s==Spin::Down ? itsDvDn : itsDvUp, itsQ);}
private:
    std::shared_ptr<const ChargeDensity::tTransitionSampler<T>> itsSampler;
    vec_t<T> itsDvUp, itsDvDn;
    rvec3_t  itsQ;   //!< the wave vector δv was sampled at (the raster adjoint needs it)
};

template <class T> class LDALinearisation : public TermLinearisation<T>
{
public:
    LDALinearisation(std::shared_ptr<const ChargeDensity::tTransitionSampler<T>> ts, SpinGroup g, LDAKernelArrays f)
        : itsSampler(std::move(ts)), itsGroup(g), itsF(std::move(f)) {}
    virtual std::unique_ptr<const TermResponse<T>> ForDelta(const TransitionDensity<T>& delta) const override
    {
        vec_t<T> du, dd;
        // A spin-RESOLVED δ on an UnPolarized term is the spin-polarising (RHF -> UHF) channel (doc/MinimumCheckPlan.md M5 (a)): sampled per
        // channel exactly as a Polarized term samples it.  The kernel arrays are the spin-resolved f^{σσ'} at ζ = 0 (every LDA functional
        // answers GetFxc per channel pair: VWN5 and libxc through their polarized forms, Slater by spin scaling), so f↑↑ - f↑↓ acts on
        // δρ↑ = -δρ↓.  Halving the TOTAL instead would hand back the shared-spin answer (zero there) and silently drop it.
        const bool spinResolvedDelta = itsGroup==SpinGroup::Polarized || (delta.Channel(Spin::Up) && delta.Channel(Spin::Down));
        if (spinResolvedDelta) {du=itsSampler->Sample(delta, Spin::Up); dd=itsSampler->Sample(delta, Spin::Down);}
        else                   {du=0.5*itsSampler->Sample(delta, Spin::None); dd=du;}
        const rvec3_t q=qchem::ChargeDensity::WaveVectorOf(*delta.Coupling());
        const size_t n=du.size();
        if (n!=itsF.fuu.size()) throw std::logic_error("tVxc_DFT: δρ and the kernel live on different quadratures");
        vec_t<T> up(n), dn(n);
        for (size_t g=0; g<n; g++)
        {
            up[g]=itsF.fuu[g]*du[g]+itsF.fud[g]*dd[g];
            dn[g]=itsF.fdu[g]*du[g]+itsF.fdd[g]*dd[g];
        }
        return std::make_unique<LDAResponse<T>>(itsSampler, std::move(up), std::move(dn), q);
    }
private:
    std::shared_ptr<const ChargeDensity::tTransitionSampler<T>> itsSampler;
    SpinGroup       itsGroup;
    LDAKernelArrays itsF;   //!< f_xc^{σσ'} at the linearisation density, per point
};
} // namespace

template <class T> std::string tVxc_DFT<T>::MissingδF_δD() const
{
    const bool samplesTransitions=static_cast<bool>(std::dynamic_pointer_cast<const ChargeDensity::tTransitionSampler<T>>(itsSampler));   // abstract -> abstract
    return samplesTransitions ? "" : "this XC quadrature's strategy cannot sample a transition density (no tTransitionSampler face), so the term has no response";
}

template <class T> std::unique_ptr<const TermLinearisation<T>> tVxc_DFT<T>::Linearise(const tbs_t<T>*, const ρ* D0) const
{
    if (!D0) throw std::logic_error("tVxc_DFT: the XC response needs the density it linearises about (D0)");
    if (std::string why=MissingδF_δD(); !why.empty()) throw std::logic_error("tVxc_DFT: "+why);
    auto ts=std::dynamic_pointer_cast<const ChargeDensity::tTransitionSampler<T>>(itsSampler);   // abstract -> abstract: the capability
    qchem::report::Timed timed("response: f_xc at rho0");
    rvec_t half;
    const Rasters r=ChannelRasters(D0, half);
    const size_t n=r.up.size();
    LDAKernelArrays f;
    f.fuu.resize(n); f.fud.resize(n); f.fdu.resize(n); f.fdd.resize(n);
    for (size_t g=0; g<n; g++)
    {
        f.fuu[g]=itsXc->GetFxc(r.up[g], r.dn[g], Spin::Up,   Spin::Up  );
        f.fud[g]=itsXc->GetFxc(r.up[g], r.dn[g], Spin::Up,   Spin::Down);
        f.fdu[g]=itsXc->GetFxc(r.up[g], r.dn[g], Spin::Down, Spin::Up  );
        f.fdd[g]=itsXc->GetFxc(r.up[g], r.dn[g], Spin::Down, Spin::Down);
    }
    return std::make_unique<LDALinearisation<T>>(std::move(ts), itsGroup, std::move(f));
}

template <class T> std::ostream& tVxc_DFT<T>::Write(std::ostream& os) const
{
    return os << "    XC-mesh " << (itsGroup==SpinGroup::Polarized ? "SPIN-NATIVE v_xc^sigma(rho_up,rho_down)"
                                                                   : "v_xc(rho(r))")
              << ", exchange+correlation in ONE gather (" << itsSampler->NumPoints() << " points)." << std::endl;
}

// ---- THE EAGER REFRESH PHASE (doc/OpenWork.md item KP) -------------------------------------------------
// rho on the quadrature's points is k-INDEPENDENT -- one array (or one pair), correct for every Bloch block
// -- but it was filled by whichever block asked first.  Warming it here makes the block loop read-only in
// the ordinary path, which is the precondition for running the blocks concurrently.
// ★ V1.41 STAGE 2: the refresh also builds v^sigma, once per spin channel, which every block then only reads (it used to be
// recomputed per block from the rasters).  And on the seed, while tau is unfrozen, the |f_xc| fields and the charge the sizing needs.
// Every refresh, the energy pass's included: warm the channel raster(s) GetEnergy integrates.  The potential is not built here:
// only the blocks read it, so BuildPotential builds it in the Fock refresh's BuildBlocks (the energy pass, bs = null, never pays
// for v^sigma on the whole mesh: +2.4 s of a 247 s MnO run when it did, lane S 2026-11-07).
template <class T> void tVxc_DFT<T>::RefreshForDensity(const ρ* cd) const
{
    assert(cd);
    itsSampler->WarmForDensity(cd, itsGroup==SpinGroup::Polarized);
}

template <class T> void tVxc_DFT<T>::BuildBlocks(const tbs_t<T>* bs, const ρ* cd) const
{
    BuildPotential(bs, cd);
    tDynamic_HT_Imp<T>::BuildBlocks(bs, cd);
    this->BuildRealBlocks(bs, cd);   // <dcmplx>: the real TRIM blocks too (a no-op on <double>)
}

// The block-only state for cd, built at the Fock refresh (RefreshForDensity(cd) has warmed the rasters just before, so
// ChannelRasters reads the sampler's cache).  bs null: an energy evaluation, no blocks, nothing to build.
template <class T> void tVxc_DFT<T>::BuildPotential(const tbs_t<T>* bs, const ρ* cd) const
{
    if (!cd || !bs) return;
    const bool pol=itsGroup==SpinGroup::Polarized;
    rvec_t half;
    const Rasters r=ChannelRasters(cd, half);
    Refreshed& R=itsRefreshed;
    R.source=itsSampler->RhoSource();          // read while the sampler's cache is cd's
    R.densityIsRhoD=cd->HasNoFitComponent();   // the density's half of the pin-28 certificate (user ruling 2026-11-15)
    R.groupResidual=itsSampler->GroupResidual();
    const int nc = pol ? 2 : 1;               // a folded doublet (Spin::None) is the same field either channel would see: Up
    for (int c=0; c<nc; c++) R.v[c]=PotentialAt(c==1 ? Spin::Down : Spin::Up, r);
    for (int c=nc; c<2; c++) R.v[c]=rvec_t();
    const SamplingSlot* tgt=itsSampler->FourierTarget();
    const bool sizing = tgt && tgt->loads==0 && tgt->accuracy.target>0.0;
    for (int c=0; c<2; c++) R.seedFxc[c]=rvec_t();
    R.seedN=0.0;
    if (sizing && tgt->accuracy.perElement)
        for (int c=0; c<nc; c++)
        {
            const Spin fs = c==1 ? Spin::Down : Spin::Up;
            rvec_t& f=R.seedFxc[c];
            f.resize(r.up.size());
            for (size_t g=0; g<f.size(); g++)
                f[g] = pol ? std::fabs(itsXc->GetFxc(r.up[g], r.dn[g], fs, Spin::Up))+std::fabs(itsXc->GetFxc(r.up[g], r.dn[g], fs, Spin::Down))
                           : 0.5*std::fabs(itsXc->GetFxc(r.up[g], r.dn[g], Spin::Up, Spin::Up)+itsXc->GetFxc(r.up[g], r.dn[g], Spin::Up, Spin::Down));
        }
    if (sizing && tgt->accuracy.residualGate>0.0)
    {
        double N=cd->GetTotalCharge();
        if (pol)
            if (const auto* up=ChargeDensity::ChannelOf(cd,Spin::Up); up)
                if (const auto* dn=ChargeDensity::ChannelOf(cd,Spin::Down); dn) N=std::min(up->GetTotalCharge(), dn->GetTotalCharge());
        R.seedN=N;
    }
    R.id=DensityID(cd);
}

template class tVxc_DFT<double>;   // the molecular / atom path (V-XC-ONE-TERM, 2026-10-31)
template class tVxc_DFT<dcmplx>;   // the periodic path (cVxc_DFT: + the Bloch faces)

} //namespace
