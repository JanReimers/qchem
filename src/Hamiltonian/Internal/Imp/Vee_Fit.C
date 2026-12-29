// File: Vee_Fit.C  The two fitted Hartree terms, Dunlap and first-order, and the periodic response half.
module qchem.Hamiltonian.Internal.Terms;
import std.compat;
import qchem.Energy;
import qchem.ChargeDensity.Factory;
import qchem.ChargeDensity;
import qchem.Hamiltonian.Types;
import qchem.Diagnostics;                      // eh_trace (the first-order energy vs Tr(DV) A/B)
import qchem.Timing;      // report::Timed / TimingWindow (the timing ledger)
import qchem.FormatGuard;   // FormatGuard
import qchem.BasisSet.Orbital_DFT_IBS;          // the block's DFT face (what the fitter's physics round takes)
import qchem.BasisSet.Transition_DFT_IBS;       // the (k+q, k) pair's adjoint gather (the response, R3)
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

namespace qchem::Hamiltonian
{

Vee_FitDunlap::Vee_FitDunlap(FitPtr fit, double numElectrons, std::unique_ptr<const Fitting::ExactHartree> exact)
    : itsFit(std::move(fit)), itsNumElectrons(numElectrons), itsExact(std::move(exact))
{
    if (!itsFit) throw std::logic_error("Vee_FitDunlap: no fitter");
    if (!(itsNumElectrons>0.0)) throw std::logic_error("Vee_FitDunlap: the charge constraint needs the electron count N > 0");
}

Vee_FitDunlap::~Vee_FitDunlap() = default;

//########################################################################
//
//  This is where we calculate the overlap of the fit basis functions with
//  the real coulomb potential:
//              /
//  Vreal(r1) = | dr2 Ro_fit(r2)/r12 .
//              /
//  Where ro is the fitted charge density.
//

rsmat_t Vee_FitDunlap::MakeMatrix(const robs_t* bs,const Spin& s,DensityID id) const
{
    RequireFitFor(id);   // a READ (V1.41 stage 2): the refresh fitted this density
    return itsFit->Repulsion(RequireFace<BasisSet::Orbital_DFT_IBS<double,double>>(*bs, "Vee_Fit", "basis "+bs->GetID()));
}

// Fit ONCE per density, here: MakeMatrix only reads the fit and throws when it is another density's (RequireFitFor).
void Vee_FitDunlap::RefreshForDensity(const ρ* cd) const
{
    if (!cd || !newCD(cd)) return;
    Fit(*cd);
    // The fit's measure, once per density (its energy is read several times); a seed with no density matrix has no exact pair expansion.
    itsExactEnergy.reset();
    if (itsExact && dynamic_cast<const rDM_CD*>(cd))
    {
        qchem::report::Timed timed("fit error: exact Hartree energy");
        itsExactEnergy=itsExact->Energy(cd->Project(*itsExact));
    }
}

void Vee_FitDunlap::GetEnergy(EnergyBreakdown& te,const rDM_CD* cd) const
{
    RequireFitFor(DensityID(cd));   // a READ, as MakeMatrix: the refresh fitted this density
    // The Dunlap combination of THIS term's two fit pieces is the contribution; the pieces themselves are
    // diagnostics (reported, never summed).  Tr(D V) is left ABSENT: under density mixing the fitted V_H's
    // expectation in the Fock is Tr(D_out V[rho_in]) -- the Harris-Foulkes subtlety -- not 2 eeeFit.
    double eeeFit   =0.5*cd->DM_Contract(this,cd);
    double eeeFitFit=itsFit->SelfRepulsion();
    te.AddDiagnostic("EeeFit",    eeeFit);
    te.AddDiagnostic("EeeFitFit", eeeFitFit);
    te.Add("Eee", 2*eeeFit - eeeFitFit, EnergyRole::Potential);
    if (itsExactEnergy) te.AddErrorEstimate(ErrorSource::CoulombFit, *itsExactEnergy - (2*eeeFit - eeeFitFit));
}

// THE RESPONSES (lane A 2026-12-19).  Dunlap: J_ab = Σ_f c_f (ab|f) with c the fixed-N Coulomb fit, affine in D, so δJ_ab = Σ_f δc_f (ab|f) with δc
// the same fit of δρ at ΔN = 0.  The first-order δ fit (Vee_Fit<double>) is linear in D outright.  δρ projects itself (its q = 0 leaves contract δD into the fitter's forward, as a ground-state density
// does); the fit holds δc; each block query is a read of it.  Hartree sees the TOTAL density, so every spin reads the one fit.
namespace
{
//! One δ's fitted Hartree response, either fit (Dunlap's or the first-order one): a read of the fit's \c DensityResponseFit.
class FitResponse : public TermResponse<double>
{
public:
    FitResponse(std::unique_ptr<const Fitting::DensityResponseFit> f, const char* who) : itsFit(std::move(f)), itsWho(who) {}
    virtual rmat_t GetMatrix(const robs_t* bra, const robs_t* ket, const Spin&) const override
    {
        if (bra->BasisSetID()!=ket->BasisSetID())
            throw std::logic_error(std::string(itsWho)+": a response on a (bra != ket) block pair -- a symmetry-lowering molecular response is "
                                   "not built (q = 0, one block at a time)");
        return rmat_t(itsFit->Repulsion(RequireFace<BasisSet::Orbital_DFT_IBS<double,double>>(*bra, itsWho, "basis "+bra->GetID())));
    }
private:
    std::unique_ptr<const Fitting::DensityResponseFit> itsFit;
    const char* itsWho;
};
//! δρ's projections onto a fitter: the q = 0 transition density contracts its own δD (\c PairProjectableTransition).
Projections ProjectionsOf(const ChargeDensity::TransitionDensity<double>& delta, const BasisSet::PairProjector<double>& fit, const char* who)
{
    auto* p=dynamic_cast<const ChargeDensity::PairProjectableTransition*>(&delta);   // abstract -> abstract
    if (!p) throw std::logic_error(std::string(who)+": this transition density cannot project itself onto a fit (no PairProjectableTransition face)");
    return p->Project(fit);
}
class DunlapLinearisation : public TermLinearisation<double>
{
public:
    explicit DunlapLinearisation(const Fitting::DunlapDensityFit<double>& f) : itsFit(f) {}
    virtual std::unique_ptr<const TermResponse<double>> ForDelta(const ChargeDensity::TransitionDensity<double>& delta) const override
    {return std::make_unique<FitResponse>(itsFit.FitResponse(ProjectionsOf(delta, itsFit, "Vee_FitDunlap")), "Vee_FitDunlap");}
private:
    const Fitting::DunlapDensityFit<double>& itsFit;
};
class FirstOrderLinearisation : public TermLinearisation<double>
{
public:
    explicit FirstOrderLinearisation(const Fitting::FirstOrderDensityFit<double>& f) : itsFit(f) {}
    virtual std::unique_ptr<const TermResponse<double>> ForDelta(const ChargeDensity::TransitionDensity<double>& delta) const override
    {return std::make_unique<FitResponse>(itsFit.FitResponse(ProjectionsOf(delta, itsFit, "Vee_Fit")), "Vee_Fit");}
private:
    const Fitting::FirstOrderDensityFit<double>& itsFit;
};
} //anon

std::unique_ptr<const TermLinearisation<double>> Vee_FitDunlap::Linearise(const rbs_t*, const ρ*) const
{
    return std::make_unique<DunlapLinearisation>(*itsFit);
}

template <class T> Vee_Fit<T>::Vee_Fit(FitPtr fit, double numElectrons, std::shared_ptr<const BasisSet::FIT_CD_ABS<T>> responseFit)
    : VeeFitCorners<T, Vee_Fit<T>>(std::move(responseFit))
    , itsFit(std::move(fit))
    , itsNumElectrons(numElectrons)
{
    if (!itsFit) throw std::logic_error("Vee_Fit: no fitter");
}

template <class T> Vee_Fit<T>::~Vee_Fit() = default;

// The density projects ITSELF onto the fitter (a matrix its forward, a seed its field); the fitter keeps what it fits.
template <class T> void Vee_Fit<T>::Fit(const ρ& cd) const
{
    itsFit->DoFit(cd.Project(*itsFit));
}

// The PHYSICS round, for either block scalar on this run's fit axis: the fitter contracts its fit with its basis's Coulomb 3-centre
// integrals.  No basis kind is named here (ruling (g)).
template <class T> template <class U> hmat_t<U> Vee_Fit<T>::MakeBlock(const tobs_t<U>* bs, const Spin&, DensityID id) const
{
    this->RequireFitFor(id);   // a READ (V1.41 stage 2): the refresh fitted this density
    return itsFit->Repulsion(RequireFace<BasisSet::Orbital_DFT_IBS<U,T>>(*bs, "Vee_Fit", "basis "+bs->GetID()));
}

template <class T> void Vee_Fit<T>::RefreshForDensity(const ρ* cd) const
{
    if (cd && this->newCD(cd)) Fit(*cd);
}

template <class T> void Vee_Fit<T>::GetEnergy(EnergyBreakdown& te,const tDM_CD<T>* cd) const
{
    this->RequireFitFor(DensityID(cd));   // a READ, as MakeBlock: the refresh fitted this density
    const double e=itsFit->HartreeEnergy();   // the fit's own E_H (no Tr(DV): X-a-2 retired its last reader, the multipole)
    te.Add("Eee", e, EnergyRole::Potential);   // Tr(D V_H[rho_mix]) under mixing is NOT 2e: not claimed
    if (itsNumElectrons>0.0)
    {
        const double dq=itsFit->Integral()-itsNumElectrons;
        te.AddDiagnostic("HartreeChargeError",  dq);
        te.AddDiagnostic("HartreeChargeEnergy", 2*e*dq/itsNumElectrons);
        te.AddErrorEstimate(ErrorSource::HartreeMesh, 2*e*dq/itsNumElectrons);
    }
    if constexpr (std::is_same_v<T,dcmplx>) {if (const auto t=itsFit->BallTail()) te.AddErrorEstimate(ErrorSource::DensityBall, *t);}
    else                                    {if (const auto t=itsFit->LTail   ()) te.AddErrorEstimate(ErrorSource::HartreeLMax, *t);}
    if (qchem::Diagnostics::Enabled("eh_trace"))
    {
        const double eTrace=0.5*cd->DM_Contract(this,cd);
        qchem::FormatGuard keep(std::cout);
        std::cout << "[E_H A/B] first-order=" << std::setprecision(12) << e << " trace=" << eTrace
                  << " diff=" << e-eTrace << " rel=" << (eTrace!=0.0 ? (e-eTrace)/eTrace : 0.0)
                  << std::endl;
    }
}

template <class T> std::unique_ptr<const TermLinearisation<double>> Vee_Fit<T>::LineariseFit() const requires std::is_same_v<T,double>
{
    if (std::string why=MissingFitResponse(); !why.empty()) throw std::logic_error("Vee_Fit: "+why);
    return std::make_unique<FirstOrderLinearisation>(*itsFit);
}

template class Vee_Fit<double>;
template class Vee_Fit<dcmplx>;

// THE RESPONSE: the transition density's own G+q Poisson -- linear, so no D0 -- then each pair's exact adjoint.  The field is built ONCE
// per δ, in the response object's constructor (the response phase), and only read by its GetMatrix (V-RESPONSE-STATE stage 2).
namespace
{
class VeeResponse : public TermResponse<dcmplx>
{
public:
    VeeResponse(std::shared_ptr<const BasisSet::cFIT_CD_ABS> fb, const TransitionDensity<dcmplx>& delta) : itsFitBasis(std::move(fb))
    {
        auto* fd=dynamic_cast<const qchem::ChargeDensity::TransitionFourierDensity*>(&delta);   // abstract -> abstract
        if (!fd) throw std::logic_error("Vee_Response: this transition density has no G+q (TransitionFourierDensity) face");
        qchem::report::Timed miss("response: delta V_H field");
        itsDeltaField=fd->GetTransitionRepulsion(*itsFitBasis);
    }
    virtual mat_t<dcmplx> GetMatrix(const cobs_t* bra, const cobs_t* ket, const Spin&) const override
    {
        auto* k=dynamic_cast<const BasisSet::Transition_DFT_IBS*>(ket);   // abstract -> abstract
        auto* b=dynamic_cast<const BasisSet::Transition_DFT_IBS*>(bra);
        if (!k || !b) throw std::logic_error("Vee_Response: the response needs Transition_DFT_IBS (collocating) blocks");
        return k->TransitionPotential(*itsFitBasis, *b, itsDeltaField);
    }
private:
    std::shared_ptr<const BasisSet::cFIT_CD_ABS> itsFitBasis;
    ΔGq_Map                                      itsDeltaField;   //!< \f$\delta V_H(G+q)\f$ of this response's δ
};
class VeeLinearisation : public TermLinearisation<dcmplx>
{
public:
    explicit VeeLinearisation(std::shared_ptr<const BasisSet::cFIT_CD_ABS> fb) : itsFitBasis(std::move(fb)) {}
    virtual std::unique_ptr<const TermResponse<dcmplx>> ForDelta(const TransitionDensity<dcmplx>& delta) const override
    {return std::make_unique<VeeResponse>(itsFitBasis, delta);}
private:
    std::shared_ptr<const BasisSet::cFIT_CD_ABS> itsFitBasis;
};
} // namespace

std::unique_ptr<const TermLinearisation<dcmplx>> Vee_Response::Linearise(const cbs_t*, const ρ*) const
{
    if (std::string why=MissingδF_δD(); !why.empty()) throw std::logic_error("Vee_Response: "+why);
    return std::make_unique<VeeLinearisation>(itsFitBasis);
}

} //namespace
