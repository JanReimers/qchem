// File: HF_HT.C  Shared whole-system machinery for the 4-index Hartree-Fock terms (Vee, Vxc).
//
// The version guard + composite-basis walk + per-irrep block cache used to be copy-pasted between
// Vee::ContractAllDirect and Vxc::ContractAllExchange (they differed by exactly one contraction call and
// Vxc's scale).  It now lives once here on Dynamic_HF_HT_Imp; each term supplies only AccumulateAll (the
// Direct-vs-Exchange line) and, optionally, Scale.  See doc/ERI4Rework.md §5.4.
module;
#include <cassert>
module qchem.Hamiltonian.Internal.Terms;
import std.compat;
import qchem.Hamiltonian.Types;
import qchem.ChargeDensity;
import qchem.ChargeDensity.TransitionDensity;   // δD: the response face (LinearResponsePlan C1/H2)
import qchem.Blaze;

namespace qchem::Hamiltonian
{

ReadOnly<rsmat_t> Dynamic_HF_HT_Imp::GetMatrix(const robs_t* bs,const Spin& s,DensityID id,
                                               const rbs_t* wholeBasis) const
{
    if (!wholeBasis || wholeBasis!=itsWholeBasis)
        throw std::runtime_error("HF term: GetMatrix's composite basis is not the one the refresh latched (a null one, or "
                                 "RefreshForDensity(wholeBasis, cd) was skipped).");
    // A SHARE of the refreshed block, no copy: the energy pass hands the same ReadOnly blocks to the hub's DM_ContractBlocks
    // (V-BLOCKED-MATRIX step B, user 2026-12-12; closes V-CACHED-TABLE-RETURN).  The next refresh rebinds, never rewrites.  An absent
    // irrep THROWS, as .at() did.
    return RefreshedBlocks(id, CacheSpin(s))[bs->GetIrrep(Spin::None)];
}

// THE GROUND-STATE REFRESH (V1.41 stage 2, ruling 2026-11-07): every block GetMatrix and GetEnergy will read, built here.  The spin
// irreps cd resolves are the ones its Fock blocks and its energy ask for: {Up, Down}, or {None}, each folded through CacheSpin.
void Dynamic_HF_HT_Imp::RefreshForDensity(const rbs_t* wholeBasis, const ρ* cd) const
{
    LatchWholeBasis(wholeBasis);
    if (!cd) return;
    for (const Spin& s : ChargeDensity::SpinIrrepsOf(cd)) ContractAll(cd, CacheSpin(s));
}

const tBlockedMatrix<double>& Dynamic_HF_HT_Imp::RefreshedBlocks(DensityID id, const Spin& s) const
{
    auto it=itsJKs.find(s);
    if (id.IsNone() || it==itsJKs.end() || !(it->second.id==id) || it->second.jk.empty())
        throw std::logic_error("HF term: blocks asked for a density the refresh did not see (RefreshForDensity first)");
    return it->second.jk;
}

void Dynamic_HF_HT_Imp::LatchWholeBasis(const rbs_t* wholeBasis) const
{
    if (!wholeBasis)
    {
        if (itsWholeBasis) return;   // an energy evaluation: the composite basis the Fock refresh latched
        throw std::runtime_error("HF term: the whole-system build requires the composite basis (the cross-irrep view), "
                                 "and no Fock refresh has latched one yet.");
    }
    if (!itsWholeBasis) itsWholeBasis=wholeBasis;
    else if (itsWholeBasis!=wholeBasis)
        throw std::runtime_error("HF term: the whole-system (composite) basis changed mid-run.  This term "
                                 "latched a different basis on its first Fock build, and its per-irrep "
                                 "blocks (itsJKs) are keyed by Irrep against THAT basis -- serving them "
                                 "for a different composite would silently mix cross-irrep views.  A term "
                                 "belongs to one wavefunction; do not share it across two.");
}

// THE RESPONSE (V-RESPONSE-STATE stage 2): the linearisation is stateless (J and K are linear in D); each δ's response contracts the
// blocks of every spin irrep δ resolves -- {Up, Down}, or {None}, CacheSpin then folding it (Coulomb: None) -- into blocks it OWNS, so
// its GetMatrix is a read and any number of δ may be in flight.
class Dynamic_HF_HT_Imp::HF_Response : public TermResponse<double>
{
public:
    HF_Response(const Dynamic_HF_HT_Imp& t, const ChargeDensity::TransitionDensity<double>& delta) : itsTerm(t)
    {
        const bool resolved=delta.Channel(Spin::Up) && delta.Channel(Spin::Down);
        for (const Spin& s : resolved ? std::vector<Spin>{Spin::Up, Spin::Down} : std::vector<Spin>{Spin::None})
        {
            const Spin c=t.CacheSpin(s);
            if (!itsBlocks.contains(c)) t.ContractResponse(itsBlocks[c], delta, c);
        }
    }
    virtual rmat_t GetMatrix(const robs_t* bra, const robs_t* ket, const Spin& s) const override
    {
        if (bra->BasisSetID()!=ket->BasisSetID())
            throw std::logic_error("HF term: a response on a (bra != ket) block pair -- q != 0 / symmetry-lowering "
                                   "HF response is not implemented (doc/LinearResponsePlan.md: R1 is q = 0)");
        const auto it=itsBlocks.find(itsTerm.CacheSpin(s));
        if (it==itsBlocks.end())
            throw std::runtime_error("HF term: a spin-polarized block asked for its channel of a transition density that does not resolve spin.");
        return rmat_t(it->second.jk[bra->GetIrrep(Spin::None)].Ref());   // the response face returns by value; an absent irrep THROWS
    }
private:
    const Dynamic_HF_HT_Imp& itsTerm;
    std::map<Spin,Blocks>    itsBlocks;   //!< per CacheSpin, built in the constructor and never written again
};

class Dynamic_HF_HT_Imp::HF_Linearisation : public TermLinearisation<double>
{
public:
    explicit HF_Linearisation(const Dynamic_HF_HT_Imp& t) : itsTerm(t) {}
    virtual std::unique_ptr<const TermResponse<double>> ForDelta(const ChargeDensity::TransitionDensity<double>& delta) const override
    {return std::make_unique<HF_Response>(itsTerm, delta);}
private:
    const Dynamic_HF_HT_Imp& itsTerm;
};

std::unique_ptr<const TermLinearisation<double>> Dynamic_HF_HT_Imp::Linearise(const rbs_t* wholeBasis, const ρ*) const
{
    LatchWholeBasis(wholeBasis);
    return std::make_unique<HF_Linearisation>(*this);
}

void Dynamic_HF_HT_Imp::ContractResponse(Blocks& slot, const ChargeDensity::TransitionDensity<double>& delta, const Spin& s) const
{
    assert(itsWholeBasis && "HF term: a response before Linearise latched the composite basis");
    const auto* ch=delta.Channel(s);
    if (!ch) throw std::runtime_error("HF term: a spin-polarized block asked for its channel of a transition "
                                      "density that does not resolve spin.");
    auto* sys=dynamic_cast<const ChargeDensity::tHF_System_CD<double>*>(ch);
    if (!sys) throw std::runtime_error("HF term: this transition density cannot be scattered through the ERI "
                                       "(it has no tHF_System_CD face -- not an AO, q = 0 transition density).");
    (void)Contract(slot, *sys, delta.Version(), s);
}

// One (density, spin) contraction: the density's CacheSpin channel, presented through its HF sweep face.
// \a s is a CacheSpin: None for a spin-blind operator (one set of blocks for the run), Up/Down for a
// per-channel one -- so a polarized exchange keeps K_up and K_dn side by side under one density serial.
const tBlockedMatrix<double>& Dynamic_HF_HT_Imp::ContractAll(const ρ* cd, const Spin& s) const
{
    Blocks& b=itsJKs[s];
    if (cd->Version()==b.version && !b.jk.empty()) return b.jk;   // already current: skip the channel lookup too
    // V1.6: ask for the WHOLE-SYSTEM exact-exchange face rather than calling through the general density
    // face.  Before, a density that could not span the irreps (a bare leaf) hit an assert-only default --
    // a silent NO-OP under -DNDEBUG, i.e. a zeroed J/K and a wrong Fock in the build we ship.
    auto* sys=dynamic_cast<const ChargeDensity::tHF_System_CD<double>*>(DensityFor(cd, s));
    if (!sys) throw std::runtime_error("HF term: this density does not span every irrep block, so the "
                                       "whole-system D cannot be built from it.");
    const auto& jk=Contract(b, *sys, cd->Version(), s);
    b.id=DensityID(cd);
    return jk;
}

std::optional<tBlockedMatrix<double>> Dynamic_HF_HT_Imp::MakeRoundoffBound(const Spin& s, const ρ* cd, const rbs_t* wholeBasis) const
{
    const rbs_t* wb = wholeBasis ? wholeBasis : itsWholeBasis;
    if (!wb) throw std::logic_error("HF term: MakeRoundoffBound before any refresh latched the composite basis, and none was given");
    auto* sys=dynamic_cast<const ChargeDensity::tHF_System_CD<double>*>(DensityFor(cd, s));
    if (!sys) throw std::runtime_error("HF term: this density does not span every irrep block, so its bound sweep cannot run.");
    tBlockedMatrixBuilder<double> X;
    double M=0.0;   // the products summed into one element: every block's n^2 (the scatter visits each block's whole inner matrix), per
    for (auto* ob:wb->Iterate<robs_t>())   //   spin group (a polarized total sweeps two into one block: counted twice), plus the Scale
    {
        const size_t n=ob->GetNumFunctions();
        X.Insert(ob->GetIrrep(Spin::None), blazem::zero<double>(n));
        M+=2.0*double(n*n);
    }
    if (!AccumulateBoundAll(X,*sys)) return std::nullopt;
    // gamma_k = k u/(1 - k u), u = eps/2 (Higham §3.1; the same constant as SCFAccelerators::RoundoffGamma, which this library does not
    // import): a sum of k products carries at most gamma_k times the sum of the magnitudes.  +1: the Scale multiply.
    const double u=std::numeric_limits<double>::epsilon()/2.0, ku=(M+1.0)*u;
    if (!(ku<1.0)) throw std::logic_error("HF term: the bound sweep sums too many terms for a roundoff bound (k u >= 1)");
    X*=ku/(1.0-ku)*std::fabs(Scale(s));
    return std::move(X).Freeze();
}

const tBlockedMatrix<double>& Dynamic_HF_HT_Imp::Contract(Blocks& b, const ChargeDensity::tHF_System_CD<double>& sweep,
                                                                 size_t version, const Spin& s) const
{
    assert(itsWholeBasis);
    if (version==b.version && !b.jk.empty()) return b.jk;   // already current for this operand
    tBlockedMatrixBuilder<double> X;                         // one zeroed block per SPATIAL irrep of the whole basis, keyed by it
    for (auto* ob:itsWholeBasis->Iterate<robs_t>())
        X.Insert(ob->GetIrrep(Spin::None), blazem::zero<double>(ob->GetNumFunctions()));   // a repeated irrep THROWS
    AccumulateAll(X,sweep);                                 // canonical-pair scatter (diagonal + off-diagonal), each block by its irrep
    if (const double w=Scale(s); w!=1.0) X*=w;              // no-op multiply skipped for Coulomb (w==1)
    b.jk=std::move(X).Freeze();                             // ReadOnly storage: a GetMatrix share taken earlier keeps its old block
    b.version=version;
    return b.jk;
}

// The spin rule of BOTH terms, from their one answer (CacheSpin): Coulomb (None) reads the whole density,
// exchange (s) its own channel -- ChannelOf answers the whole density for None, so one line covers both.
// A polarized block handed a density that does not resolve its spin is a composition error, not a case.
const rDM_CD* Dynamic_HF_HT_Imp::DensityFor(const ρ* cd, const Spin& s) const
{
    const rDM_CD* dm=ChargeDensity::DM_ChannelOf<double>(cd, CacheSpin(s));
    if (!dm) throw std::runtime_error("HF term: a spin-polarized block asked for its channel of a density that "
                                      "does not resolve spin (or the density carries no density matrix).");
    return dm;
}

} //namespace
