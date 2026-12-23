// File: Hamiltonian/Internal/Imp/Vxc_DFT_GGA.C  The GGA XC term's bodies (GGA stage 2; the declarations and the physics are in the interface).
module;
#include <cassert>
module qchem.Hamiltonian.Internal.Vxc_DFT_GGA;
import std.compat;
import qchem.Energy;
import qchem.ChargeDensity;
import qchem.Timing;      // report::Timed / TimingWindow (the timing ledger)
import qchem.Blaze;       // the response arrays (complex vector algebra)

namespace qchem::Hamiltonian
{

template <class T> tVxc_DFT_GGA<T>::tVxc_DFT_GGA(gga_t xc, sampler_t sampler, SpinGroup g) requires std::is_same_v<T,double>
    : itsXc(std::move(xc))
    , itsSampler(std::move(sampler))
    , itsGroup(g)
{
    if (!itsXc)      throw std::invalid_argument("tVxc_DFT_GGA: no GGA functional");
    if (!itsSampler) throw std::invalid_argument("tVxc_DFT_GGA: no density-gradient sampler");
}

template <class T> tVxc_DFT_GGA<T>::tVxc_DFT_GGA(gga_t xc, std::shared_ptr<const ChargeDensity::DensityGradientSampler> sampler, SpinGroup g)
    requires std::is_same_v<T,dcmplx>
    : itsXc(std::move(xc))
    , itsSampler(sampler)
    , itsPeriodic(std::move(sampler))
    , itsGroup(g)
{
    if (!itsXc)      throw std::invalid_argument("tVxc_DFT_GGA: no GGA functional");
    if (!itsSampler) throw std::invalid_argument("tVxc_DFT_GGA: no density-gradient sampler");
}

// sigma_{st} = grad rho_s . grad rho_t at every point, beside the channel densities: the functional's whole input, one record.
template <class T> GGAInput tVxc_DFT_GGA<T>::InputAt(const ρ* cd) const
{
    const rvec_t&     up=itsSampler->RhoPol(cd, Spin::Up);
    const rvec_t&     dn=itsSampler->RhoPol(cd, Spin::Down);
    const rvec3vec_t& gu=itsSampler->GradRhoPol(cd, Spin::Up);
    const rvec3vec_t& gd=itsSampler->GradRhoPol(cd, Spin::Down);
    const size_t n=up.size();
    if (dn.size()!=n || gu.size()!=n || gd.size()!=n)
        throw std::logic_error("tVxc_DFT_GGA: the sampler's channels and gradients are not one entry per point");
    rvec_t uu(n), ud(n), dd(n), u(n), d(n);
    for (size_t g=0; g<n; g++)
    {
        // A negative channel (a seed's ringing) is clamped to 0 by Libxc_GGA itself, the rule Libxc_LDA follows; sigma is passed as given.
        u[g]=up[g]; d[g]=dn[g];
        uu[g]=gu[g]*gu[g]; ud[g]=gu[g]*gd[g]; dd[g]=gd[g]*gd[g];
    }
    return GGAInput(std::move(u), std::move(d), std::move(uu), std::move(ud), std::move(dd));
}

template <class T> void tVxc_DFT_GGA<T>::RefreshForDensity(const ρ* cd) const
{
    assert(cd);
    itsSampler->WarmForDensity(cd, true);   // always spin-resolved: the sampler's collapse makes an unpolarized run its ζ = 0 case
    RequireGradientSampled(InputAt(cd), "the molecular delta route");   // the forgotten-gradient detector (user, 2026-11-20): live, per refresh
}

template <class T> void tVxc_DFT_GGA<T>::BuildBlocks(const tbs_t<T>* bs, const ρ* cd) const
{
    if (cd && bs)
    {
        const GGAInput in=InputAt(cd);
        GGAOutput out(in);
        itsXc->Evaluate(in, out);
        const rvec3vec_t& gu=itsSampler->GradRhoPol(cd, Spin::Up);
        const rvec3vec_t& gd=itsSampler->GradRhoPol(cd, Spin::Down);
        const size_t n=in.size();
        Refreshed& R=itsRefreshed;
        R.v[0]=out.vUp; R.v[1]=out.vDn;
        R.w[0].resize(n); R.w[1].resize(n);
        for (size_t g=0; g<n; g++)   // w_s = 2 v_sigma_ss grad rho_s + v_sigma_ud grad rho_(other)
        {
            R.w[0][g]=(2.0*out.vsUU[g])*gu[g]+out.vsUD[g]*gd[g];
            R.w[1][g]=(2.0*out.vsDD[g])*gd[g]+out.vsUD[g]*gu[g];
        }
        R.adjointResidual=itsSampler->AdjointGroupResidual(R.w[0], R.w[1]);   // health: Q w = w is assumed by the gather, measured here
        R.source=itsSampler->RhoSource();
        R.densityIsRhoD=cd->HasNoFitComponent();
        R.id=DensityID(cd);
    }
    tDynamic_HT_Imp<T>::BuildBlocks(bs, cd);
    this->BuildRealBlocks(bs, cd);   // <dcmplx>: the real TRIM blocks too (a no-op on <double>)
}

// A block READS the refreshed field: Up for a folded (unpolarized) block, as the LDA term reads it -- the zeta = 0 collapse gives both
// channels the same field, and H = dE/dD for the total D is either channel's.
// The block path's read of the refreshed field: throws if the refresh never saw the density, and records the pin-28 source of the potential
// the Fock is built from (every block writes the same value; concurrent blocks take turns, as the LDA term's do).
template <class T> auto tVxc_DFT_GGA<T>::RefreshedFor(DensityID id) const -> const Refreshed&
{
    const Refreshed& R=itsRefreshed;
    if (id.IsNone() || !(id==R.id))
        throw std::logic_error("tVxc_DFT_GGA: block asked for a density the refresh did not see (RefreshForDensity first)");
    std::lock_guard<std::mutex> lock(itsFockSourceLock.m);
    itsFockSource=R.source;
    itsFockDensityIsRhoD=R.densityIsRhoD;
    return R;
}

// A block READS the refreshed field: Up for a folded (unpolarized) block, as the LDA term reads it -- the zeta = 0 collapse gives both
// channels the same field, and H = dE/dD for the total D is either channel's.
template <class T> hmat_t<T> tVxc_DFT_GGA<T>::MakeMatrix(const tobs_t<T>* bs, const Spin& s, DensityID id) const
{
    const Refreshed& R=RefreshedFor(id);
    const int c = s==Spin::Down ? 1 : 0;
    return itsSampler->Matrix(bs, R.v[c], R.w[c]);
}

template <class T> rsmat_t tVxc_DFT_GGA<T>::RealBlock(const robs_t* bs, const Spin& s, DensityID id) const requires std::is_same_v<T,dcmplx>
{
    const Refreshed& R=RefreshedFor(id);   // the real TRIM blocks are the Fock pass too: they record the pin-28 source
    const int c = s==Spin::Down ? 1 : 0;
    return itsPeriodic->Matrix(bs, R.v[c], R.w[c]);
}

// THE RESPONSE (GGA stage 6): the kernel arrays at the linearisation density (Linearise), then δv and δ𝐰 per δ (ForDelta), each in an
// object the kernel owns (V-RESPONSE-STATE stage 2; the file note of the interface has the formulas).  An unpolarized run is the ζ = 0
// collapse: δρ_σ = δρ/2 and δ∇ρ_σ = δ∇ρ/2 in each channel, as the ground state samples ρ/2.
namespace
{
struct GGAKernelArrays
{
    rvec3vec_t grad[2];
    rvec_t     vs[3];          //!< v_σ: uu, ud, dd
    std::optional<GGAKernel> f;
};

template <class T> class GGAResponse : public TermResponse<T>
{
public:
    GGAResponse(std::shared_ptr<const ChargeDensity::tTransitionGradientSampler<T>> p) : itsPeriodic(std::move(p)) {}
    // A folded doublet reads Up, as MakeMatrix.
    virtual mat_t<T> GetMatrix(const tobs_t<T>* bra, const tobs_t<T>* ket, const Spin& s) const override
    {
        const int c = s==Spin::Down ? 1 : 0;
        return itsPeriodic->Matrix(bra, ket, dv[c], dW[c], deltaQ);
    }
    std::shared_ptr<const ChargeDensity::tTransitionGradientSampler<T>> itsPeriodic;
    vec_t<T>               dv[2];
    std::array<vec_t<T>,3> dW[2];
    rvec3_t              deltaQ{0,0,0};
};

template <class T> class GGALinearisation : public TermLinearisation<T>
{
public:
    GGALinearisation(std::shared_ptr<const ChargeDensity::tTransitionGradientSampler<T>> p, SpinGroup g, GGAKernelArrays k)
        : itsPeriodic(std::move(p)), itsGroup(g), itsK(std::move(k)) {}
    virtual std::unique_ptr<const TermResponse<T>> ForDelta(const TransitionDensity<T>& delta) const override;
private:
    std::shared_ptr<const ChargeDensity::tTransitionGradientSampler<T>> itsPeriodic;
    SpinGroup       itsGroup;
    GGAKernelArrays itsK;
};

template <class T> std::unique_ptr<const TermResponse<T>> GGALinearisation<T>::ForDelta(const TransitionDensity<T>& delta) const
{
    auto out=std::make_unique<GGAResponse<T>>(itsPeriodic);
    GGAResponse<T>& r=*out;
    const GGAKernelArrays& k=itsK;
    // δρ_σ and δ∇ρ_σ at my points (complex on a Bloch run, real for a molecule's q = 0 pair).
    vec_t<T> drho[2];
    std::array<vec_t<T>,3> dgrad[2];
    // A spin-RESOLVED δ on an UnPolarized term (the spin-polarising response, doc/MinimumCheckPlan.md M5 (a)) is sampled per channel, as a
    // Polarized term samples it: the kernel is libxc's POLARIZED f at ζ = 0 (Libxc_GGA::EvaluateKernel always calls the polarized functional),
    // so its spin-flip combinations act on δρ↑ = -δρ↓, δ∇ρ↑ = -δ∇ρ↓.
    const bool spinResolvedDelta = itsGroup==SpinGroup::Polarized || (delta.Channel(Spin::Up) && delta.Channel(Spin::Down));
    if (spinResolvedDelta)
    {
        drho[0]=itsPeriodic->Sample(delta, Spin::Up);   drho[1]=itsPeriodic->Sample(delta, Spin::Down);
        dgrad[0]=itsPeriodic->SampleGradient(delta, Spin::Up); dgrad[1]=itsPeriodic->SampleGradient(delta, Spin::Down);
    }
    else
    {
        drho[0]=0.5*itsPeriodic->Sample(delta, Spin::None); drho[1]=drho[0];
        dgrad[0]=itsPeriodic->SampleGradient(delta, Spin::None);
        for (auto& c : dgrad[0]) c*=0.5;
        dgrad[1]=dgrad[0];
    }
    const size_t n=drho[0].size();
    if (n!=k.f->rr[0].size()) throw std::logic_error("tVxc_DFT_GGA: δρ and the kernel live on different quadratures");
    const GGAKernel& f=*k.f;
    using K=GGAKernel;
    for (int s=0;s<2;s++) {r.dv[s].resize(n); for (auto& c : r.dW[s]) c.resize(n);}
    for (size_t g=0; g<n; g++)
    {
        const double gu[3]={k.grad[0][g].x, k.grad[0][g].y, k.grad[0][g].z};
        const double gd[3]={k.grad[1][g].x, k.grad[1][g].y, k.grad[1][g].z};
        // ∇ρ_σ · δ∇ρ_τ (real · complex)
        auto dot=[&](const double* a, const std::array<vec_t<T>,3>& b){return a[0]*b[0][g]+a[1]*b[1][g]+a[2]*b[2][g];};
        const T dsig[3]={2.0*dot(gu,dgrad[0]), dot(gu,dgrad[1])+dot(gd,dgrad[0]), 2.0*dot(gd,dgrad[1])};
        const T dr[2]={drho[0][g], drho[1][g]};
        // δv_σ = Σ_τ f_ρσρτ δρ_τ + Σ_c f_ρσσc δσ_c
        r.dv[0][g]=f.rr[0][g]*dr[0]+f.rr[1][g]*dr[1];
        r.dv[1][g]=f.rr[1][g]*dr[0]+f.rr[2][g]*dr[1];
        for (size_t c=0;c<3;c++) {r.dv[0][g]+=f.rs[K::RS(0,c)][g]*dsig[c]; r.dv[1][g]+=f.rs[K::RS(1,c)][g]*dsig[c];}
        // δv_σc = Σ_τ f_ρτσc δρ_τ + Σ_c' f_σcσc' δσ_c'
        T dvs[3];
        for (size_t c=0;c<3;c++)
        {
            dvs[c]=f.rs[K::RS(0,c)][g]*dr[0]+f.rs[K::RS(1,c)][g]*dr[1];
            for (size_t d=0;d<3;d++) dvs[c]+=f.ss[K::SS(c,d)][g]*dsig[d];
        }
        // δ𝐰_↑ = 2δv_uu ∇ρ_↑ + 2v_uu δ∇ρ_↑ + δv_ud ∇ρ_↓ + v_ud δ∇ρ_↓, and the mirror for ↓
        const double vuu=k.vs[0][g], vud=k.vs[1][g], vdd=k.vs[2][g];
        for (int a=0;a<3;a++)
        {
            r.dW[0][a][g]=2.0*dvs[0]*gu[a]+2.0*vuu*dgrad[0][a][g]+dvs[1]*gd[a]+vud*dgrad[1][a][g];
            r.dW[1][a][g]=2.0*dvs[2]*gd[a]+2.0*vdd*dgrad[1][a][g]+dvs[1]*gu[a]+vud*dgrad[0][a][g];
        }
    }
    r.deltaQ=qchem::ChargeDensity::WaveVectorOf(*delta.Coupling());
    return out;
}
} // namespace

template <class T> std::string tVxc_DFT_GGA<T>::MissingδF_δD() const
{
    const bool samplesTransitionGradients=static_cast<bool>(std::dynamic_pointer_cast<const ChargeDensity::tTransitionGradientSampler<T>>(itsSampler));
    return samplesTransitionGradients ? "" : "this XC quadrature's strategy cannot sample a transition density's gradient (no "
                                             "tTransitionGradientSampler face), so the term has no response";
}

template <class T> std::unique_ptr<const TermLinearisation<T>> tVxc_DFT_GGA<T>::Linearise(const tbs_t<T>*, const ρ* D0) const
{
    if (!D0) throw std::logic_error("tVxc_DFT_GGA: the XC response needs the density it linearises about (D0)");
    if (std::string why=MissingδF_δD(); !why.empty()) throw std::logic_error("tVxc_DFT_GGA: "+why);
    auto ts=std::dynamic_pointer_cast<const ChargeDensity::tTransitionGradientSampler<T>>(itsSampler);   // abstract -> abstract: the capability
    qchem::report::Timed timed("response: GGA f_xc at rho0");
    itsSampler->WarmForDensity(D0, true);
    const GGAInput in=InputAt(D0);
    GGAOutput out(in);
    itsXc->Evaluate(in, out);
    GGAKernelArrays k;
    k.f.emplace(in);
    itsXc->EvaluateKernel(in, *k.f);
    k.grad[0]=itsSampler->GradRhoPol(D0, Spin::Up);
    k.grad[1]=itsSampler->GradRhoPol(D0, Spin::Down);
    k.vs[0]=out.vsUU; k.vs[1]=out.vsUD; k.vs[2]=out.vsDD;
    return std::make_unique<GGALinearisation<T>>(std::move(ts), itsGroup, std::move(k));
}

template <class T> void tVxc_DFT_GGA<T>::GetEnergy(EnergyBreakdown& te, const tDM_CD<T>* cd) const
{
    const GGAInput in=InputAt(cd);
    GGAOutput out(in);
    itsXc->Evaluate(in, out);
    te.AddXC(itsSampler->Integrate(out.e), std::nullopt,
             itsFockSource ? ChargeDensity::CertificateLabel(*itsFockSource, itsFockDensityIsRhoD) : "",
             itsFockSource && ChargeDensity::CertifiesRhoD(*itsFockSource, itsFockDensityIsRhoD));
    rvec_t rho(in.size());
    for (size_t g=0; g<rho.size(); g++) rho[g]=in.up[g]+in.dn[g];
    te.charge.lost=itsSampler->Integrate(rho)-cd->GetTotalCharge();   // the mesh-charge leak, as the LDA term reports it
    te.charge.xcGroupResidual=itsSampler->GroupResidual();             // R2.1: rho vs the imposed group, before the projector
    te.charge.xcAdjointResidual=itsRefreshed.adjointResidual;         // and the GGA adjoint w vs its vector star average (health)
}

template <class T> std::ostream& tVxc_DFT_GGA<T>::Write(std::ostream& os) const
{
    os << "    XC-mesh GGA e(rho_up,rho_dn,sigma) "
       << (itsGroup==SpinGroup::Polarized ? "SPIN-NATIVE" : "(unpolarized: the zeta=0 collapse of the spin-native call)")
       << ", v and w in ONE gather (" << itsSampler->NumPoints() << " points): ";
    itsXc->Write(os);
    return os << std::endl;
}

// THE FORCE AT FIXED D (stage 5b; the physics at the declarations).  Both lineages (stage 5c): a block of the run's own scalar through the
// sampler, a periodic run's real TRIM block through its periodic face.
template <class T> template <class U> bool tVxc_DFT_GGA<T>::CanBlock(const tobs_t<U>* b) const
{
    if constexpr (std::is_same_v<U,T>) return itsSampler->CanPullbackMatrixGGA(b);
    else return itsPeriodic && itsPeriodic->CanPullbackMatrixGGA(b);
}

template <class T> std::string tVxc_DFT_GGA<T>::MissingdE_dR(const tbs_t<T>* bs, const Structure*) const
{
    if (!bs) return "Vxc_DFT_GGA: no basis to differentiate";
    std::string why;
    ForEachBlock(bs, [&](const auto* b)
    {
        if (!why.empty()) return;
        // The ROUTE refuses, not the block: one wording, so a symmetry-blocked run lists the entry its unblocked twin does.
        if (!CanBlock(b))
            why="Vxc_DFT_GGA: no geometry gradient (its XC quadrature gives no GGA matrix pullback on this run: an IMPOSED-symmetry or "
                "folded mesh, a mesh without owners or a weight response, or a basis family without a Hessian)";
    });
    return why;
}

template <class T> int tVxc_DFT_GGA<T>::FieldChannel(const Spin& s, const char* who) const
{
    const int c = s==Spin::Down ? 1 : 0;   // a folded doublet (Spin::None) reads Up, as MakeMatrix
    if (itsRefreshed.v[c].size()==0)
        throw std::logic_error(std::string("tVxc_DFT_GGA::")+who+": the refresh built no {v, w} for spin "+std::to_string(int(s))+" (check the density first)");
    return c;
}

template <class T> template <class U> rvec3vec_t tVxc_DFT_GGA<T>::PullbackBlock(const tobs_t<U>* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const
{
    const Refreshed& R=itsRefreshed;
    const int c=FieldChannel(s, "Pullback");
    const hmat_t<U>& D=this->template LentMatrix<U>(w.Lend(), "tVxc_DFT_GGA::Pullback");   // a borrower: the sampler's face (ruling (b) 2026-12-19)
    const auto r=[&]
    {
        if constexpr (std::is_same_v<U,T>) return itsSampler->MakeMatrixPullbackGGA(bs, R.v[c], R.w[c], D, st);
        else
        {
            if (!itsPeriodic) throw std::logic_error("tVxc_DFT_GGA::Pullback: a real TRIM block needs the periodic sampler's real-block face");
            return itsPeriodic->MakeMatrixPullbackGGA(bs, R.v[c], R.w[c], D, st);
        }
    }();
    if (!r) throw std::logic_error("tVxc_DFT_GGA::Pullback: "+r.Error().why+" (MissingdE_dR() names it before a force is asked)");
    return *r;
}

template <class T> ChargeDensity::SampledBlocksGGA<T> tVxc_DFT_GGA<T>::SampledGGA(const ChargeDensity::WeightedBlocks<T>& b, const char* who) const
{
    const Refreshed& R=itsRefreshed;
    ChargeDensity::SampledBlocksGGA<T> s;
    for (const auto* x : b.blocks) { const int c=FieldChannel(x->GetSpin(), who); s.blocks.push_back({x->GetBasis(), &R.v[c], &R.w[c], &this->template LentMatrix<T>(x->MakePairWeights()->Lend(), who)}); }   // borrowed (ruling (b))
    for (const auto* x : b.real)   { const int c=FieldChannel(x->GetSpin(), who); s.real  .push_back({x->GetBasis(), &R.v[c], &R.w[c], &this->template LentMatrix<double>(x->MakePairWeights()->Lend(), who)}); }
    return s;
}
template <class T> rvec3vec_t tVxc_DFT_GGA<T>::PullbackBlocks(const ChargeDensity::WeightedBlocks<T>& b, const Structure* st) const
{
    const auto r=itsSampler->MakeMatrixPullbackBlocksGGA(SampledGGA(b, "PullbackBlocks"), st);
    if (!r) throw std::logic_error("tVxc_DFT_GGA::PullbackBlocks: "+r.Error().why+" (MissingdE_dR() names it before a force is asked)");
    return *r;
}
template <class T> rmat3d_t tVxc_DFT_GGA<T>::VirialBlocks(const ChargeDensity::WeightedBlocks<T>& b, const Structure* st) const
{
    const auto r=itsSampler->MakeMatrixVirialBlocksGGA(SampledGGA(b, "VirialBlocks"), st);
    if (!r) throw std::logic_error("tVxc_DFT_GGA::VirialBlocks: "+r.Error().why+" (MissingdE_dε() names it before a stress is asked)");
    return *r;
}

template <class T> void tVxc_DFT_GGA<T>::AddForces(rvec3vec_t& F, const tDM_CD<T>* D, const Structure* st) const
{
    // A READ of what the refresh built: {v, w} at THIS density (RefreshForDensity + BuildBlocks ran for D).
    if (!(DensityID(D)==itsRefreshed.id))
        throw std::logic_error("tVxc_DFT_GGA::AddForces: the refresh built {v, w} for another density (refresh with the basis for D first)");
    const rvec3vec_t g=D->DM_Pullback(this, st);
    if (g.size()!=F.size()) throw std::logic_error("tVxc_DFT_GGA::AddForces: the pullback and the force array differ in atom count");
    for (size_t A=0;A<F.size();A++) F[A]-=g[A];
    // The atom-centred mesh's weights move with the atoms: their response against e (the LDA term's split, lane B 2026-11-19).
    if (itsSampler->HasQuadratureResponse())
    {
        const GGAInput in=InputAt(D);
        GGAOutput out(in);
        itsXc->Evaluate(in, out);
        const auto q=itsSampler->MakeQuadraturePullback(out.e, st);
        if (!q) throw std::logic_error("tVxc_DFT_GGA::AddForces: "+q.Error().why+" (MissingdE_dR() names it before a force is asked)");
        if (q->gradient.size()!=F.size()) throw std::logic_error("tVxc_DFT_GGA::AddForces: the weight response and the force array differ in atom count");
        for (size_t A=0;A<F.size();A++) F[A]-=q->gradient[A];
    }
}

// THE VIRIAL AT FIXED D (stage 5c; the physics at the declarations).  Two quadratures: an ATOM-CENTRED mesh, whose points ride their owners
// (its weights' strain response against e), and since lane S 2026-12-09 (step R3) the RASTER fixed in fractional coordinates (the LDA
// term's dilation branch, plus the strained spectral operator's own term: see AddVirial).
template <class T> std::string tVxc_DFT_GGA<T>::MissingdE_dε(const tbs_t<T>* bs, const Structure* st) const
{
    if (!itsSampler->HasQuadratureResponse() && !itsSampler->HasDilationVirial())
        return "Vxc_DFT_GGA: no virial (its XC quadrature's points neither stay fractional under a strain nor give their weights' response)";
    const std::string g=MissingdE_dR(bs, st);
    return g.empty() ? g : "Vxc_DFT_GGA: no virial (its XC quadrature gives no GGA matrix virial on this run)";
}

template <class T> template <class U> rmat3d_t tVxc_DFT_GGA<T>::VirialBlock(const tobs_t<U>* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const
{
    const Refreshed& R=itsRefreshed;
    const int c=FieldChannel(s, "Virial");
    const hmat_t<U>& D=this->template LentMatrix<U>(w.Lend(), "tVxc_DFT_GGA::Virial");   // a borrower: the sampler's face (ruling (b) 2026-12-19)
    const auto r=[&]
    {
        if constexpr (std::is_same_v<U,T>) return itsSampler->MakeMatrixVirialGGA(bs, R.v[c], R.w[c], D, st);
        else
        {
            if (!itsPeriodic) throw std::logic_error("tVxc_DFT_GGA::Virial: a real TRIM block needs the periodic sampler's real-block face");
            return itsPeriodic->MakeMatrixVirialGGA(bs, R.v[c], R.w[c], D, st);
        }
    }();
    if (!r) throw std::logic_error("tVxc_DFT_GGA::Virial: "+r.Error().why+" (MissingdE_dε() names it before a stress is asked)");
    return *r;
}

template <class T> void tVxc_DFT_GGA<T>::AddVirial(rmat3d_t& V, const tDM_CD<T>* D, const Structure* st) const
{
    if (!(DensityID(D)==itsRefreshed.id))
        throw std::logic_error("tVxc_DFT_GGA::AddVirial: the refresh built {v, w} for another density (refresh with the basis for D first)");
    if (!itsSampler->HasQuadratureResponse() && !itsSampler->HasDilationVirial())
        throw std::logic_error("tVxc_DFT_GGA::AddVirial: "+MissingdE_dε(nullptr, st));
    const rmat3d_t orb=D->DM_Virial(this, st);   // the orbital side, block by block and spin by spin
    for (size_t a=1;a<=3;a++) for (size_t b=1;b<=3;b++) V(a,b)+=orb(a,b);
    const GGAInput in=InputAt(D);
    GGAOutput out(in);
    itsXc->Evaluate(in, out);
    if (!itsSampler->HasQuadratureResponse())
    {
        // THE RASTER (step R3, lane S 2026-12-09), fixed in fractional coordinates with weights Ω/N.  Under a strain ε of the cell at fixed D:
        //  - the orbital side above is the pair route's LDA virial at v_eff = v - ∇·w (the moment of the strained centres, and the weight
        //    dilation δ_ab ∫ v_eff ρ that route carries);
        //  - the weights scale by (1 + tr ε): with the orbital side's dilation this term adds δ_ab (E - Σ_σ ∫ v_eff,σ ρ_σ), and
        //    ∫ v_eff,σ ρ_σ = ∫ v_σ ρ_σ + ∫ w_σ·∇ρ_σ exactly (the spectral ∇ and -∇· are adjoints), so no divergence is formed here;
        //  - the spectral operator itself strains: ∇ = A^{-T}∇_x on a field fixed in fractional coordinates, and A -> (1+ε)A gives
        //    ∇ -> (1 - εᵀ)∇, so δ(∂_aρ) = -Σ_b ε_ba ∂_bρ and ∂E/∂ε_ab = -Σ_σ ∫ ∂_aρ_σ w_σ,b  (with w ∥ ∇ρ in each channel's own term).
        const rvec_t&     up=itsSampler->RhoPol(D, Spin::Up);
        const rvec_t&     dn=itsSampler->RhoPol(D, Spin::Down);
        const rvec3vec_t& gu=itsSampler->GradRhoPol(D, Spin::Up);
        const rvec3vec_t& gd=itsSampler->GradRhoPol(D, Spin::Down);
        const Refreshed&  R=itsRefreshed;
        const size_t n=up.size();
        rvec_t pair(n);
        std::array<std::array<rvec_t,3>,3> strained;
        for (auto& row : strained) for (auto& c : row) c=rvec_t(n);
        for (size_t g=0; g<n; g++)
        {
            pair[g]=R.v[0][g]*up[g]+R.v[1][g]*dn[g]+R.w[0][g]*gu[g]+R.w[1][g]*gd[g];
            const double ga[2][3]={{gu[g].x,gu[g].y,gu[g].z},{gd[g].x,gd[g].y,gd[g].z}};
            const double wb[2][3]={{R.w[0][g].x,R.w[0][g].y,R.w[0][g].z},{R.w[1][g].x,R.w[1][g].y,R.w[1][g].z}};
            for (int a=0;a<3;a++) for (int b=0;b<3;b++) strained[a][b][g]=ga[0][a]*wb[0][b]+ga[1][a]*wb[1][b];
        }
        const double dilation=itsSampler->Integrate(out.e)-itsSampler->Integrate(pair);
        for (size_t a=1;a<=3;a++) V(a,a)+=dilation;
        for (size_t a=1;a<=3;a++) for (size_t b=1;b<=3;b++) V(a,b)-=itsSampler->Integrate(strained[a-1][b-1]);
        return;
    }
    const auto q=itsSampler->MakeQuadraturePullback(out.e, st);   // the weights' strain response, against e
    if (!q) throw std::logic_error("tVxc_DFT_GGA::AddVirial: "+q.Error().why+" (MissingdE_dε() names it before a stress is asked)");
    for (size_t a=1;a<=3;a++) for (size_t b=1;b<=3;b++) V(a,b)+=q->virial(a,b);
}

template class tVxc_DFT_GGA<double>;   // stage 2: the molecular point route
template class tVxc_DFT_GGA<dcmplx>;
template rvec3vec_t tVxc_DFT_GGA<dcmplx>::PullbackBlock<double>(const tobs_t<double>*, const Spin&, const BasisSet::PairWeights&, const Structure*) const;
template rmat3d_t   tVxc_DFT_GGA<dcmplx>::VirialBlock<double>  (const tobs_t<double>*, const Spin&, const BasisSet::PairWeights&, const Structure*) const;   // stage 3: the periodic point route

} //namespace
