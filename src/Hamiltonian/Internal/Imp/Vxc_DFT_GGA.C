// File: Hamiltonian/Internal/Imp/Vxc_DFT_GGA.C  The GGA XC term's bodies (GGA stage 2; the declarations and the physics are in the interface).
module;
#include <cassert>
#include <memory>
#include <mutex>
#include <optional>
#include <ostream>
#include <stdexcept>
#include <string>
#include <type_traits>
module qchem.Hamiltonian.Internal.Vxc_DFT_GGA;
import qchem.Energy;
import qchem.ChargeDensity;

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
template <class T> GGAInput tVxc_DFT_GGA<T>::InputAt(const tChargeDensity<T>* cd) const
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

template <class T> void tVxc_DFT_GGA<T>::RefreshForDensity(const tChargeDensity<T>* cd) const
{
    assert(cd);
    itsSampler->WarmForDensity(cd, true);   // always spin-resolved: the sampler's collapse makes an unpolarized run its ζ = 0 case
    RequireGradientSampled(InputAt(cd), "the molecular delta route");   // the forgotten-gradient detector (user, 2026-11-20): live, per refresh
}

template <class T> void tVxc_DFT_GGA<T>::BuildBlocks(const tbs_t<T>* bs, const tChargeDensity<T>* cd) const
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

template <class T> std::string tVxc_DFT_GGA<T>::MissingGradient(const tbs_t<T>* bs, const Structure*) const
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

template <class T> template <class U> rvec3vec_t tVxc_DFT_GGA<T>::PullbackBlock(const tobs_t<U>* bs, const Spin& s, const hmat_t<U>& D, const Structure* st) const
{
    const Refreshed& R=itsRefreshed;
    const int c=FieldChannel(s, "Pullback");
    const auto r=[&]
    {
        if constexpr (std::is_same_v<U,T>) return itsSampler->MakeMatrixPullbackGGA(bs, R.v[c], R.w[c], D, st);
        else
        {
            if (!itsPeriodic) throw std::logic_error("tVxc_DFT_GGA::Pullback: a real TRIM block needs the periodic sampler's real-block face");
            return itsPeriodic->MakeMatrixPullbackGGA(bs, R.v[c], R.w[c], D, st);
        }
    }();
    if (!r) throw std::logic_error("tVxc_DFT_GGA::Pullback: "+r.Error().why+" (MissingGradients() names it before a force is asked)");
    return *r;
}

template <class T> ChargeDensity::SampledBlocksGGA<T> tVxc_DFT_GGA<T>::SampledGGA(const ChargeDensity::DensityBlocks<T>& b, const char* who) const
{
    const Refreshed& R=itsRefreshed;
    ChargeDensity::SampledBlocksGGA<T> s;
    for (const auto& x : b.blocks) { const int c=FieldChannel(x.s, who); s.blocks.push_back({x.bs, &R.v[c], &R.w[c], x.D}); }
    for (const auto& x : b.real)   { const int c=FieldChannel(x.s, who); s.real  .push_back({x.bs, &R.v[c], &R.w[c], x.D}); }
    return s;
}
template <class T> rvec3vec_t tVxc_DFT_GGA<T>::PullbackBlocks(const ChargeDensity::DensityBlocks<T>& b, const Structure* st) const
{
    const auto r=itsSampler->MakeMatrixPullbackBlocksGGA(SampledGGA(b, "PullbackBlocks"), st);
    if (!r) throw std::logic_error("tVxc_DFT_GGA::PullbackBlocks: "+r.Error().why+" (MissingGradients() names it before a force is asked)");
    return *r;
}
template <class T> rmat3d_t tVxc_DFT_GGA<T>::VirialBlocks(const ChargeDensity::DensityBlocks<T>& b, const Structure* st) const
{
    const auto r=itsSampler->MakeMatrixVirialBlocksGGA(SampledGGA(b, "VirialBlocks"), st);
    if (!r) throw std::logic_error("tVxc_DFT_GGA::VirialBlocks: "+r.Error().why+" (MissingVirials() names it before a stress is asked)");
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
        if (!q) throw std::logic_error("tVxc_DFT_GGA::AddForces: "+q.Error().why+" (MissingGradients() names it before a force is asked)");
        if (q->gradient.size()!=F.size()) throw std::logic_error("tVxc_DFT_GGA::AddForces: the weight response and the force array differ in atom count");
        for (size_t A=0;A<F.size();A++) F[A]-=q->gradient[A];
    }
}

// THE VIRIAL AT FIXED D (stage 5c; the physics at the declarations).  The GGA runs only on an atom-centred mesh (GGARoute), whose points
// ride their owners: no dilation branch (the LDA term's raster one), so a quadrature without a weight response refuses.
template <class T> std::string tVxc_DFT_GGA<T>::MissingVirial(const tbs_t<T>* bs, const Structure* st) const
{
    if (!itsSampler->HasQuadratureResponse())
        return "Vxc_DFT_GGA: no virial (its XC quadrature's weights give no strain response: a GGA virial needs the atom-centred mesh)";
    const std::string g=MissingGradient(bs, st);
    return g.empty() ? g : "Vxc_DFT_GGA: no virial (its XC quadrature gives no GGA matrix virial on this run)";
}

template <class T> template <class U> rmat3d_t tVxc_DFT_GGA<T>::VirialBlock(const tobs_t<U>* bs, const Spin& s, const hmat_t<U>& D, const Structure* st) const
{
    const Refreshed& R=itsRefreshed;
    const int c=FieldChannel(s, "Virial");
    const auto r=[&]
    {
        if constexpr (std::is_same_v<U,T>) return itsSampler->MakeMatrixVirialGGA(bs, R.v[c], R.w[c], D, st);
        else
        {
            if (!itsPeriodic) throw std::logic_error("tVxc_DFT_GGA::Virial: a real TRIM block needs the periodic sampler's real-block face");
            return itsPeriodic->MakeMatrixVirialGGA(bs, R.v[c], R.w[c], D, st);
        }
    }();
    if (!r) throw std::logic_error("tVxc_DFT_GGA::Virial: "+r.Error().why+" (MissingVirials() names it before a stress is asked)");
    return *r;
}

template <class T> void tVxc_DFT_GGA<T>::AddVirial(rmat3d_t& V, const tDM_CD<T>* D, const Structure* st) const
{
    if (!(DensityID(D)==itsRefreshed.id))
        throw std::logic_error("tVxc_DFT_GGA::AddVirial: the refresh built {v, w} for another density (refresh with the basis for D first)");
    if (!itsSampler->HasQuadratureResponse())
        throw std::logic_error("tVxc_DFT_GGA::AddVirial: "+MissingVirial(nullptr, st));
    const rmat3d_t orb=D->DM_Virial(this, st);   // the orbital side, block by block and spin by spin
    for (size_t a=1;a<=3;a++) for (size_t b=1;b<=3;b++) V(a,b)+=orb(a,b);
    const GGAInput in=InputAt(D);
    GGAOutput out(in);
    itsXc->Evaluate(in, out);
    const auto q=itsSampler->MakeQuadraturePullback(out.e, st);   // the weights' strain response, against e
    if (!q) throw std::logic_error("tVxc_DFT_GGA::AddVirial: "+q.Error().why+" (MissingVirials() names it before a stress is asked)");
    for (size_t a=1;a<=3;a++) for (size_t b=1;b<=3;b++) V(a,b)+=q->virial(a,b);
}

template class tVxc_DFT_GGA<double>;   // stage 2: the molecular point route
template class tVxc_DFT_GGA<dcmplx>;
template rvec3vec_t tVxc_DFT_GGA<dcmplx>::PullbackBlock<double>(const tobs_t<double>*, const Spin&, const hmat_t<double>&, const Structure*) const;
template rmat3d_t   tVxc_DFT_GGA<dcmplx>::VirialBlock<double>  (const tobs_t<double>*, const Spin&, const hmat_t<double>&, const Structure*) const;   // stage 3: the periodic point route

} //namespace
