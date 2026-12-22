// File: HamiltonianImp.C  General matrix implementation of a Hamiltonian operator.
module;
#include <cassert>
module qchem.Hamiltonian.Internal.Hamiltonian;
import std.compat;
import qchem.Hamiltonian.Internal.Term;     // DensityMatrixRequirement (folded at Add)
import qchem.Hamiltonian.Internal.ACBN0;    // ACBN0 + HubbardProjection (MakeHubbardHandle)
import qchem.Energy;
import qchem.ChargeDensity;
import qchem.ChargeDensity.DensityMatrixDistance;   // DeltaRho without a quadrature
import qchem.stl_io;
import qchem.Streamable;
import qchem.Blaze;
import qchem.Parallel;   // OuterFor (InducedFock's coupled pairs, KAxisPlan P1)
import qchem.Hamiltonian.Internal.Term;   // tHT_RangeAuditor: the quotient range audit's term face (asked by cross-cast)

namespace qchem::Hamiltonian
{

//! EVERY TERM PLAYS A ROLE (user rulings 2026-12-20; CleanCode D-TERMS-OMIT-HF step 3): THROWS, naming the term, when \a t answers none.
//! Checked once, at Add, so a term the pairing or a role filter could not place never reaches a Hamiltonian.
template <class Term> static void RequireARole(const Term& t)
{
    if (!t.Role().IsEmpty()) return;
    throw std::logic_error("tHamiltonianImp::Add: a term plays no TermRole (every term answers at least one): "+std::string(t.Name()));
}

template <class T> tHamiltonianImp<T>::tHamiltonianImp(SpinGroup g)
    : itsSpinGroup(g)
    , itsIsRelativistic(false)
{};

template <class T> void tHamiltonianImp<T>::Add(tStatic_HT<T>* p)
{
    itsSHTs.push_back(std::unique_ptr<tStatic_HT<T>>(p));   // owned first, so a refusal below leaks nothing
    RequireARole(*p);
    // AND, not OR: the virial holds only if EVERY term is Coulombic (V1.27).  One PP term kills it.
    itsIsVirialValid  = itsIsVirialValid  && p->IsVirialValid();
    itsIsRelativistic = itsIsRelativistic || p->IsRelativistic();
    itsPreservesReal  = itsPreservesReal  && p->PreservesReal();   // AND: one SOC/A-field term flips all blocks complex
}
// THE +U HANDLE (user ruling 2026-12-12): abstract -> abstract cross-casts onto the one +U term, wrapped as ALIASING shared_ptrs of its
// owning pointer, so every face -- and every ACBN0 estimator the handle makes -- co-owns the term.  Nothing here names Hubbard_U.
template <class T> std::optional<HubbardHandle> tHamiltonianImp<T>::MakeHubbardHandle() const
{
    for (const auto& t : itsDHTs)
        if (auto* ch=dynamic_cast<const HubbardChannels*>(t.get()))
        {
            auto* target=dynamic_cast<HubbardUTarget*>(t.get());
            auto* proj  =dynamic_cast<HubbardProjection*>(t.get());
            if (!target || !proj)
                throw std::logic_error("Hamiltonian::MakeHubbardHandle: the term answering HubbardChannels lacks the HubbardUTarget or "
                                       "HubbardProjection face");
            HubbardHandle h;
            h.channels=std::shared_ptr<const HubbardChannels>(t, ch);
            h.target  =std::shared_ptr<HubbardUTarget>(t, target);
            std::shared_ptr<HubbardProjection> p(t, proj);
            h.makeACBN0=[p](ACBN0Occupancy occ){return std::unique_ptr<ACBN0Estimator>(std::make_unique<ACBN0>(p, occ));};
            return h;
        }
    return std::nullopt;
}

namespace {

//! \brief The Hamiltonian's linearisation, folded over its dynamic terms' \c tResponse_HT capabilities
//! (doc/LinearResponsePlan.md H1/H2).  Non-owning: the terms belong to the Hamiltonian.
template <class T> class FoldedResponseKernel : public ResponseKernel<T>
{
public:
    //! Each term is linearised about \a D0 HERE, once: the per-D0 state lives exactly as long as this kernel (V-RESPONSE-STATE stage 2).
    FoldedResponseKernel(const std::vector<const tResponse_HT<T>*>& terms, const tbs_t<T>* wholeBasis, const ρ* D0)
        : itsWholeBasis(wholeBasis)
    {
        if (!itsWholeBasis) throw std::invalid_argument("ResponseKernel: the whole (composite) basis is required");
        for (const auto* t : terms) itsTerms.push_back(t->Linearise(itsWholeBasis, D0));
    }
    virtual std::unique_ptr<TransitionFock<T>> InducedFock(const TransitionDensity<T>& delta) const override
    {
        // THE RESPONSE PHASE: each term's δ state, built once and owned HERE -- a local, so any number of δ may be in flight at once.
        std::vector<std::unique_ptr<const TermResponse<T>>> responses;
        for (const auto& t : itsTerms) responses.push_back(t->ForDelta(delta));
        // The spin irreps δ resolves: {Up, Down}, or {None} -- the folded doublet (SpinIrrepsOf's rule).
        const std::vector<Spin> spins = (delta.Channel(Spin::Up) && delta.Channel(Spin::Down))
                                      ? std::vector<Spin>{Spin::Up, Spin::Down} : std::vector<Spin>{Spin::None};
        auto rule=delta.Coupling();
        auto dF=std::make_unique<AO_TransitionFock<T>>(rule);
        const auto blocks=itsWholeBasis->template Iterate<tobs_t<T>>();
        // THE COUPLED PAIRS RUN CONCURRENTLY (doc/KAxisPlan.md P1).  The phase above built every term's δ-derived state, so
        // GetMatrix(bra, ket, s) is a READ of an immutable TermResponse; each pair's δF goes to its own
        // slot and is added IN THE SERIAL ORDER below, so the result is bit-identical at any thread count.
        struct Pair { Spin s; const tobs_t<T>* bra; const tobs_t<T>* ket; };
        std::vector<Pair> pairs;
        for (const Spin& s : spins)
            for (const auto* ket : blocks)
                for (const auto* bra : blocks)
                    if (rule->Couples(bra->GetSymmetry(), ket->GetSymmetry())) pairs.push_back({s, bra, ket});
        std::vector<mat_t<T>> each(pairs.size());
        qchem::OuterFor(pairs.size(), [&](size_t i)
        {
            const Pair& p=pairs[i];
            mat_t<T> m(p.bra->GetNumFunctions(), p.ket->GetNumFunctions(), T(0));
            for (const auto& r : responses) m+=r->GetMatrix(p.bra, p.ket, p.s);
            each[i]=std::move(m);
        });
        for (size_t i=0;i<pairs.size();i++) dF->Add(pairs[i].bra->GetIrrep(pairs[i].s), pairs[i].ket->GetIrrep(pairs[i].s), each[i]);
        return dF;
    }
private:
    std::vector<std::unique_ptr<const TermLinearisation<T>>> itsTerms;   //!< one per dynamic term, at this kernel's D0
    const tbs_t<T>*                                         itsWholeBasis;
};

//! Collect \a t's response capability, or its gap (its roles and its own description) into \a missing.
template <class T> void CollectResponse(const TermView<T>& t, std::vector<const tResponse_HT<T>*>& out, TermGaps& missing)
{
    const std::string name(t.Name());
    auto* r=t.template As<tResponse_HT<T>>();
    if (!r) {missing.push_back({t.Role(), name+": no response (the term has no tResponse_HT capability yet)"}); return;}
    if (std::string why=r->MissingδF_δD(); !why.empty()) {missing.push_back({t.Role(), name+": "+why}); return;}
    out.push_back(r);
}

} // namespace

// Static terms are never asked: they do not depend on D.  Every DYNAMIC term must answer (ruling Q2).  ONE walk, shared by the
// question (MissingδF_δD) and the build (MakeResponseKernel), so the two cannot disagree.
template <class T> TermGaps tHamiltonianImp<T>::MissingδF_δD() const
{
    std::vector<const tResponse_HT<T>*> terms;
    TermGaps missing;
    ForEachTerm([&](const TermView<T>& t){ if (t.GetFamily()!=TermView<T>::Family::Static) CollectResponse<T>(t, terms, missing); });
    return missing;
}

template <class T> std::unique_ptr<ResponseKernel<T>> tHamiltonianImp<T>::MakeResponseKernel(const tbs_t<T>* wholeBasis,
                                                                                            const ρ* D0) const
{
    std::vector<const tResponse_HT<T>*> terms;
    TermGaps missing;
    ForEachTerm([&](const TermView<T>& t){ if (t.GetFamily()!=TermView<T>::Family::Static) CollectResponse<T>(t, terms, missing); });
    if (!missing.empty())
    {
        std::string why;
        for (const TermGap& g : missing) why+="\n    "+g.why;
        throw std::logic_error("Hamiltonian::MakeResponseKernel: these density-dependent terms cannot be linearised "
                               "(MissingδF_δD() says so), so this Hamiltonian has no response kernel:"
                               + why);
    }
    return std::make_unique<FoldedResponseKernel<T>>(terms, wholeBasis, D0);
}

template <class T> void tHamiltonianImp<T>::Add(tDynamic_HT<T>* p)
{
    itsDHTs.push_back(std::shared_ptr<tDynamic_HT<T>>(p));   // owned first, so a refusal below leaks nothing
    RequireARole(*p);
    // AND, not OR: the virial holds only if EVERY term is Coulombic (V1.27).  One PP term kills it.
    itsIsVirialValid  = itsIsVirialValid  && p->IsVirialValid();
    itsIsRelativistic = itsIsRelativistic || p->IsRelativistic();
    itsPreservesReal  = itsPreservesReal  && p->PreservesReal();   // AND: one SOC/A-field term flips all blocks complex
    // OR: one term that needs D (the analytic (ij|δ) Hartree) makes the whole Hamiltonian need it.  Abstract -> abstract.
    if (auto* r=dynamic_cast<const DensityMatrixRequirement*>(p)) itsTermNeedsDensityMatrix = itsTermNeedsDensityMatrix || r->RequiresDensityMatrix();
}
template <class T> void tHamiltonianImp<T>::HoldNonlinearMesh(mesh_t m)
{
    if (!m) throw std::logic_error("tHamiltonianImp::HoldNonlinearMesh: no mesh (a factory that needs none holds none)");
    if (itsNonlinearMesh) throw std::logic_error("tHamiltonianImp::HoldNonlinearMesh: this Hamiltonian already holds a nonlinear integration "
                                                 "mesh -- one Hamiltonian, one mesh; its clients share it (V-NONLINEAR-MESH)");
    itsNonlinearMesh=std::move(m);
}

// THE OBSERVABLE (doc/OpenWork.md N1/T2; R1.0h): mu_A = Integral w_A (rho_up - rho_dn), in electrons, over the mesh's atom-centred
// partition.  FREE -- both channel rasters are cached for this density serial.  Empty when the run resolves no spin (m == 0
// identically), when the mesh has no site blocks, or when there is no mesh: the caller treats empty as "this run cannot answer",
// never as "zero".  It moved here from the XC term (V-NONLINEAR-MESH): the partition is the mesh's, not the functional's.
template <class T> rvec_t tHamiltonianImp<T>::SiteMoments(const ρ* cd) const
{
    if (!itsNonlinearMesh || itsSpinGroup!=SpinGroup::Polarized) return rvec_t();
    const auto& m=*itsNonlinearMesh;
    return m.SiteIntegrals(rvec_t(m.RhoPol(cd,Spin::Up)-m.RhoPol(cd,Spin::Down)));
}

// D-MINDRHO (2026-10-22, user: "option A"): the L1 distance per electron on the run's nonlinear mesh -- the fraction of the electrons
// the step would still move, the same number for every mixer, representation and system (cached rasters: ~one extra raster per
// iteration), per spin channel on a polarized run (a moment still moving keeps the SCF unconverged).  With no mesh, the S-metric
// size of ΔD per electron over every block and spin, which needs no mesh at all.  The sampler caches ONE density serial (both
// channels of it), so BOTH of a's channels are copied before b's replace them -- two rasters per call, not four.
template <class T> double tHamiltonianImp<T>::DeltaRho(const ρ* in, const ρ* out) const
{
    double d=0.0;
    if (itsNonlinearMesh)
    {
        const auto& m=*itsNonlinearMesh;
        auto l1=[&](const rvec_t& fa, const rvec_t& fb)
        {
            rvec_t x(fa.size());
            for (size_t g=0; g<x.size(); g++) x[g]=std::fabs(fa[g]-fb[g]);
            return m.Integrate(x);
        };
        if (itsSpinGroup!=SpinGroup::Polarized)
        {
            const rvec_t fa=m.Rho(in);
            d=l1(fa, m.Rho(out));
        }
        else
        {
            const rvec_t au=m.RhoPol(in,Spin::Up), ad=m.RhoPol(in,Spin::Down);
            const rvec_t bu=m.RhoPol(out,Spin::Up), bd=m.RhoPol(out,Spin::Down);
            d=l1(au,bu)+l1(ad,bd);
        }
    }
    else
    {
        const auto* a=dynamic_cast<const ChargeDensity::tDensityMatrixDistance<T>*>(in);
        const auto* b=dynamic_cast<const ChargeDensity::tMixableDensity<T>*>(out);
        if (!a || !b) throw std::logic_error("tHamiltonianImp::DeltaRho: no nonlinear integration mesh in this Hamiltonian and no density "
                                             "matrix in these densities, so nothing can measure the change");
        d=std::sqrt(a->SquaredDistanceTo(*b));
    }
    const double N=out->GetTotalCharge();
    return N!=0.0 ? d/N : d;
}

template <class T> void tHamiltonianImp<T>::Add(tDynamic_HF_HT<T>* p)
{
    itsHF_HTs.push_back(std::unique_ptr<tDynamic_HF_HT<T>>(p));   // owned first, so a refusal below leaks nothing
    RequireARole(*p);
    // AND, not OR: the virial holds only if EVERY term is Coulombic (V1.27).  One PP term kills it.
    itsIsVirialValid  = itsIsVirialValid  && p->IsVirialValid();
    itsIsRelativistic = itsIsRelativistic || p->IsRelativistic();
    itsPreservesReal  = itsPreservesReal  && p->PreservesReal();   // AND: one SOC/A-field term flips all blocks complex
    // A whole-system J/K term contracts D itself, so it needs D unless it says otherwise (DensityMatrixRequirement).  Abstract -> abstract.
    const auto* r=dynamic_cast<const DensityMatrixRequirement*>(p);
    itsTermNeedsDensityMatrix = itsTermNeedsDensityMatrix || (r ? r->RequiresDensityMatrix() : true);
}

template <class T> void tHamiltonianImp<T>::Add(tTerm<T>&& t)
{
    const int filled=int(bool(t.statik))+int(bool(t.dynamic))+int(bool(t.hf));
    if (filled!=1) throw std::logic_error("tHamiltonianImp::Add(Term): a term record holds "+std::to_string(filled)+" terms (exactly one expected)");
    if (t.mesh) HoldNonlinearMesh(std::move(t.mesh));   // the mesh BEFORE its first client term
    if (t.statik)  Add(t.statik.release());
    if (t.dynamic) Add(t.dynamic.release());
    if (t.hf)      Add(t.hf.release());
}

template <class T> hmat_t<T> tHamiltonianImp<T>::MakeMatrix(const tobs_t<T>* bs,const Spin& S,const ρ* cd,const tbs_t<T>* wholeBasis) const
{
    // Layer-2 lineage guard: never build a Fock from a SUPERSEDED density (a previous iteration's, or a stale
    // copy).  The active (live-head) density is trivially active; a superseded one trips here at the exact
    // call site instead of silently returning a plausible-but-wrong matrix.  See ChargeDensity::Lineage.
    assert((!cd || cd->isActive()) && "Hamiltonian::MakeMatrix computing with a superseded charge density");
    int n=bs->GetNumFunctions();
    hmat_t<T> H=blazem::zeroH<T>(n);
    // Static terms need no density; the others are left out while there is no guess for the charge density.
    ForEachTerm([&](const TermView<T>& t){ if (cd || t.GetFamily()==TermView<T>::Family::Static) H+=t.GetMatrix(bs,S,cd,wholeBasis).Ref(); });
    return H;
}


// The terms' roundoff bound (OpenWork row 381): the whole-system HF terms are the ones that report one (the static and per-irrep terms keep
// the default, nothing beyond the transform's bound).  Summed, as the terms' blocks are; one term that cannot bound -> unavailable.
template <class T> std::optional<tBlockedMatrix<double>> tHamiltonianImp<T>::MakeRoundoffBound(const tbs_t<T>* wholeBasis, const Spin& s, const ρ* cd) const
{
    tBlockedMatrix<double> sum;
    for (auto& t:itsHF_HTs)
    {
        auto b=t->MakeRoundoffBound(s, cd, wholeBasis);
        if (!b) return std::nullopt;
        if (b->empty()) continue;
        if (sum.empty()) sum=std::move(*b); else sum+=*b;
    }
    return sum;
}

// The real-block fold (Step 3c-2): the same assembly as the native MakeMatrix, through each term's
// real block face, tStatic_CC<double> / tDynamic_CC<double> (V1.6/V1.7 cross-cast; a term without the face is a wiring
// error and throws LOUDLY -- every periodic term has carried it since 3c-1).  Only ever called on the
// <dcmplx> instantiation (the real WF children of a complex run); molecular Hamiltonians never see it.
namespace
{
template <class HT> const tStatic_CC<double>& StaticRealOf(const HT& t)
{
    auto* rb=dynamic_cast<const tStatic_CC<double>*>(&t);   // abstract to abstract: the term's real block face (V1.35)
    if (!rb) throw std::logic_error("Hamiltonian real-block assembly: a static term does not carry the "
                                    "real block face tStatic_CC<double> (RealComplexPlan Step 3c-1)");
    return *rb;
}
template <class HT> const tDynamic_CC<double>& DynamicRealOf(const HT& t)
{
    auto* rb=dynamic_cast<const tDynamic_CC<double>*>(&t);   // abstract to abstract: the term's real block face (V1.35)
    if (!rb) throw std::logic_error("Hamiltonian real-block assembly: a dynamic term does not carry the "
                                    "real block face tDynamic_CC<double> (RealComplexPlan Step 3c-1)");
    return *rb;
}
} //anon

template <class Imp> hmat_t<double> HamiltonianImp_RealBlock<Imp>::MakeMatrix(const tobs_t<double>* bs,const Spin& S,
                                                                             const ρ* cd,
                                                                             const tbs_t<dcmplx>*) const
{
    assert((!cd || cd->isActive()) && "Hamiltonian::MakeMatrix computing with a superseded charge density");
    int n=bs->GetNumFunctions();
    hmat_t<double> H=blazem::zeroH<double>(n);
    // A whole-system HF term THROWS (no periodic exact exchange: a real block asked of one is a wiring error), as before only with a density.
    self().ForEachTerm([&](const TermView<dcmplx>& t){ if (cd || t.GetFamily()==TermView<dcmplx>::Family::Static) H+=t.GetRealMatrix(bs,S,cd).Ref(); });
    return H;
}

template <class Imp> std::vector<hmat_t<double>> HamiltonianImp_RealBlock<Imp>::MakeTermMatrices(const tobs_t<double>* bs,const Spin& S,
                                                                                            const ρ* cd) const
{
    assert(cd && cd->isActive());
    if (self().itsHF_HTs.size()>0) throw std::logic_error("Hamiltonian::MakeTermMatrices: whole-system HF terms cannot serve a real TRIM block");
    std::vector<hmat_t<double>> out;
    self().ForEachTerm([&](const TermView<dcmplx>& t){ out.push_back(t.GetRealMatrix(bs,S,cd).Ref()); });
    return out;
}

template <class T> EnergyBreakdown tHamiltonianImp<T>::GetTotalEnergy( const tDM_CD<T>* cd ) const
{
    assert(cd);
    assert(cd->isActive() && "Hamiltonian::GetTotalEnergy computing with a superseded charge density");
    RefreshForDensity(nullptr, cd);   // the contract (KAxisPlan P2): every term is refreshed for cd before it is asked
    EnergyBreakdown e;
    ForEachTerm([&](const TermView<T>& t){ t.GetEnergy(e,cd); });
    // The integrated site moments are the MESH's observable (V-NONLINEAR-MESH), written with the energy so the trace and the
    // observer read them off the breakdown they already hold (R1.0h); free -- the energy pass cached both channel rasters.
    e.charge.siteMoments=SiteMoments(cd);
    return e;
}


// THE GRID AUDIT's per-term fold (doc/GridEpsilonPlan.md §3): GetTotalEnergy's / GetMatrix's walk, one entry per term instead of a sum.
namespace
{
template <class T> TermEnergy EnergyOfTerm(const TermView<T>& t, const tDM_CD<T>* cd)
{
    EnergyBreakdown e;
    t.GetEnergy(e,cd);
    TermEnergy r;
    for (const auto& [name,term] : e.Terms()) r.entries += (r.entries.empty() ? "" : "+") + name;
    r.E=e.GetTotalEnergy();
    r.label=t.Label();
    if (r.label.empty()) r.label=r.entries;
    return r;
}
} //anon

template <class T> std::vector<TermEnergy> tHamiltonianImp<T>::MakeTermEnergies(const tDM_CD<T>* cd) const
{
    assert(cd && cd->isActive());
    // EVERY term, the whole-system HF ones included (CleanCode D-TERMS-OMIT-HF step 2): the walk's order, which MakeTermMatrices,
    // MakeTermForces and MakeTermVirials share, so the four lists line up term for term.
    std::vector<TermEnergy> out;
    ForEachTerm([&](const TermView<T>& t){ out.push_back(EnergyOfTerm(t,cd)); });
    return out;
}

template <class T> TermValues<T> tHamiltonianImp<T>::MakeTermValues(const tbs_t<T>* wholeBasis, const ρ* cd) const
{
    if (!wholeBasis) throw std::logic_error("Hamiltonian::MakeTermValues: no composite basis (a sample holds every block): refresh with one");
    const auto* dm=dynamic_cast<const tDM_CD<T>*>(cd);   // abstract -> abstract
    if (!dm) throw std::logic_error("Hamiltonian::MakeTermValues: a sample needs a density-MATRIX density (this one is a seed or a fit)");
    assert(dm->isActive());
    using TV=TermValues<T>;
    std::vector<typename TV::Term> terms;
    ForEachTerm([&](const TermView<T>& t)
    {
        const TermEnergy e=EnergyOfTerm(t,dm);
        terms.push_back({t.Role(), e.label, e.entries, e.E, {}});
    });
    // Every channel, the run's spin irreps outer and the composite basis's blocks inner, each at the scalar it was built with: a real TRIM
    // block of a complex run reads the term's real face and is held widened (exact), so one sample has one scalar.
    std::vector<typename TV::Channel> channels;
    for (Spin s : SpinIrreps(itsSpinGroup))
        wholeBasis->ForEachBlock([&]<class U>(size_t i, const tobs_t<U>* b)
        {
            channels.push_back({s, i});
            size_t k=0;
            ForEachTerm([&](const TermView<T>& t)
            {
                if constexpr (std::is_same_v<U,T>) terms[k].blocks.push_back(t.GetMatrix(b,s,cd,wholeBasis).Ref());
                else
                {
                    const ReadOnly<hmat_t<double>> held=t.GetRealMatrix(b,s,cd);   // keep the block alive while it is widened
                    const hmat_t<double>& r=held.Ref();
                    hmat_t<T> w(r.rows());
                    for (size_t p=0;p<r.rows();p++) for (size_t q=p;q<r.columns();q++) w(p,q)=r(p,q);
                    terms[k].blocks.push_back(std::move(w));
                }
                ++k;
            });
        });
    return TV(std::move(channels), std::move(terms));
}

template <class T> TermEnergyValues tHamiltonianImp<T>::MakeTermEnergyValues(const tDM_CD<T>* cd) const
{
    assert(cd && cd->isActive());
    // MakeTermValues' energy walk alone: every term, the whole-system HF ones included, and no block.
    std::vector<TermEnergyValues::Term> terms;
    ForEachTerm([&](const TermView<T>& t)
    {
        const TermEnergy e=EnergyOfTerm(t,cd);
        terms.push_back({t.Role(), e.label, e.entries, e.E});
    });
    return TermEnergyValues(std::move(terms));
}

template <class T> std::vector<hmat_t<T>> tHamiltonianImp<T>::MakeTermMatrices(const tobs_t<T>* bs,const Spin& S,const ρ* cd) const
{
    assert(cd && cd->isActive());
    // Every term, as MakeTermEnergies.  A whole-system HF term's block is a READ of the J/K its refresh built, against the composite
    // basis that refresh latched (no extra exchange build); with no refresh by a basis yet it THROWS, naming the missing step.
    if (!itsWholeBasis && !itsHF_HTs.empty())
        throw std::logic_error("Hamiltonian::MakeTermMatrices: a whole-system HF term needs the composite basis, and no RefreshForDensity(wholeBasis, cd) has run");
    std::vector<hmat_t<T>> out;
    ForEachTerm([&](const TermView<T>& t){ out.push_back(t.GetMatrix(bs,S,cd,itsWholeBasis).Ref()); });
    return out;
}


namespace
{
//! A term's label for the range audit: the walk's one label, "(unnamed term)" when it writes none.
template <class T> std::string LabelOf(const TermView<T>& t)
{
    const std::string l=t.Label();
    return l.empty() ? std::string("(unnamed term)") : l;
}
//! The real part of a TRIM block's weak directions, which are real by construction (a real S): a complex part is a wiring error.
inline mat_t<double> RealDirections(const mat_t<dcmplx>& v)
{
    mat_t<double> r(v.rows(), v.columns());
    for (size_t i=0;i<v.rows();i++) for (size_t j=0;j<v.columns();j++)
    {
        if (std::abs(std::imag(v(i,j)))>1e-12*(1.0+std::abs(v(i,j))))
            throw std::logic_error("MakeTermRangeAudit: a real TRIM block's weak direction is complex");
        r(i,j)=std::real(v(i,j));
    }
    return r;
}
} //anon

// THE QUOTIENT RANGE AUDIT (user rulings 2026-11-25): the composite asks each static term, block by block, and keeps each term's worst
// direction.  It holds no range and knows no operator; a term that does not carry tHT_RangeAuditor answers "no static range".
template <class T> std::vector<TermRangeAudit> tHamiltonianImp<T>::MakeTermRangeAudit(const tbs_t<T>* bs, const std::vector<WeakDirections<T>>& weak) const
{
    if (!bs) throw std::logic_error("Hamiltonian::MakeTermRangeAudit: no basis");
    if (weak.size()!=bs->GetNumIBS())
        throw std::logic_error("Hamiltonian::MakeTermRangeAudit: "+std::to_string(weak.size())+" blocks of weak directions for a "
                               +std::to_string(bs->GetNumIBS())+"-block basis");
    std::vector<TermRangeAudit> out;
    // ONE body for both lists: a static term answers its operator's range, a density term the range of ITS operator at the density it was
    // last refreshed for (v2 §3, user ruling 2026-11-27: the XC term at the seed), or "no range" with its reason.
    auto auditTerm=[&](const TermView<T>& t, const char* noFace)
    {
        TermRangeAudit worst; worst.label=LabelOf(t);
        bool any=false;
        std::string why;
        bs->ForEachBlock([&]<class U>(size_t i, const tobs_t<U>* b)   // each block at its own scalar (a real TRIM block: U=double)
        {
            if (!why.empty()) return;    // the first block without a range decides the term
            const WeakDirections<T>& w=weak[i];
            if (w.v.columns()==0) return;
            auto* aud=t.template As<tHT_RangeAuditor<U>>();   // abstract to abstract (internal term face)
            if (!aud) { why=noFace; return; }
            TermRangeAudit a;
            if constexpr (std::is_same_v<U,T>) a=aud->AuditRange(b, Spin::None, w.v, w.lambda);
            else                               a=aud->AuditRange(b, Spin::None, RealDirections(w.v), w.lambda);
            if (!a.hasRange) { why=a.why.empty() ? std::string("no range") : a.why; return; }
            a.block=i; a.blockLabel=b->GetSymmetry().GetLabel(); a.label=worst.label;
            if (!any || a.Excess()>worst.Excess()) worst=a;
            any=true;
        });
        if (!why.empty() || !any) { worst=TermRangeAudit{}; worst.label=LabelOf(t); worst.why=why.empty() ? "no weak directions to probe" : why; }
        out.push_back(worst);
    };
    ForEachTerm([&](const TermView<T>& t)
    {
        if      (t.GetFamily()==TermView<T>::Family::Static)  auditTerm(t, "no static range: the term answers none");
        else if (t.GetFamily()==TermView<T>::Family::Dynamic) auditTerm(t, "density-dependent: the term answers no range");
    });
    return out;
}

template <class T> std::ostream& tHamiltonianImp<T>::Write(std::ostream& os) const
{
    if (itsSpinGroup==SpinGroup::Polarized) os << "Polarized ";
    if (itsIsRelativistic) os << "Relativistic ";
    os << "Hamiltonian with " << itsSHTs.size() << " static terms:" << std::endl;
    os << itsSHTs;
    os << "and " << itsDHTs.size() << " dynamic terms:" << std::endl;
    for (const auto& t : itsDHTs) os << *t << " ";   // shared_ptr terms (a HubbardHandle co-owns +U): stl_io dereferences only unique_ptr
    os << "and " << itsHF_HTs.size() << " Hartree-Fock terms:" << std::endl;
    os << itsHF_HTs;
    return os;
}

//====================================================================================================
//  THE TERM VIEW (CleanCode D-TERMS-OMIT-HF step 1): one term, whichever family
//====================================================================================================
template <class T> std::string TermView<T>::Label() const
{
    std::ostringstream os; itsAny->Write(os);
    std::istringstream in(os.str());
    for (std::string line; std::getline(in, line); )
        if (const auto b=line.find_first_not_of(" \t"); b!=std::string::npos) return line.substr(b);
    return {};
}
template <class T> TermRoles TermView<T>::Role() const
{
    if (itsStatic)  return itsStatic ->Role();
    if (itsDynamic) return itsDynamic->Role();
    return itsHF->Role();
}
template <class T> std::string_view TermView<T>::Name() const
{
    if (itsStatic)  return itsStatic ->Name();
    if (itsDynamic) return itsDynamic->Name();
    return itsHF->Name();
}
template <class T> void TermView<T>::GetEnergy(EnergyBreakdown& e, const tDM_CD<T>* cd) const
{
    if      (itsStatic)  itsStatic ->GetEnergy(e,cd);
    else if (itsDynamic) itsDynamic->GetEnergy(e,cd);
    else                 itsHF     ->GetEnergy(e,cd);
}
template <class T> ReadOnly<hmat_t<T>> TermView<T>::GetMatrix(const tobs_t<T>* bs, const Spin& s, const ρ* cd, const tbs_t<T>* wholeBasis) const
{
    if (itsStatic)  return itsStatic ->GetMatrix(bs,s);
    if (itsDynamic) return itsDynamic->GetMatrix(bs,s,DensityID(cd));
    return itsHF->GetMatrix(bs,s,DensityID(cd),wholeBasis);
}
template <class T> ReadOnly<hmat_t<double>> TermView<T>::GetRealMatrix(const tobs_t<double>* bs, const Spin& s, const ρ* cd) const
{
    if (itsStatic)  return StaticRealOf (*itsStatic ).GetMatrix(bs,s);
    if (itsDynamic) return DynamicRealOf(*itsDynamic).GetMatrix(bs,s,DensityID(cd));
    throw std::logic_error("Hamiltonian real-block assembly: whole-system HF terms cannot serve a real TRIM block (no periodic exact exchange)");
}

template class TermView<double>;
template class TermView<dcmplx>;
template class tHamiltonianImp<double>;
template class tHamiltonianImp<dcmplx>;
template class HamiltonianImp_RealBlock<tHamiltonianImp<dcmplx>>;

} //namespace
