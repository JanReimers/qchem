// File: Hamiltonian/Internal/Imp/HamiltonianForces.C  The Hamiltonian's force, folded over its terms (doc/GeometryOptimizationPlan.md §13,
// §13.2; lane B 2026-11-08).  Its own TU so the force work stays out of the term files lane S's sprint edits.
//
// THE SUM.  F_A = −dE/dR_A at the converged density = Σ_terms −∂E_term/∂R_A |_D (each term's tGeometryGradient_HT, reached by the
// sanctioned abstract -> abstract cross-cast, as MakeResponseKernel reaches tResponse_HT) + Tr(W ∂S/∂R_A) (the orthonormality, or Pulay,
// term: the orbitals stay S-orthonormal as the basis moves; W = Σ f ε c cᵀ).  MissingGradients() names every term without the face, every
// face that refuses, and a basis without the overlap pullback the Pulay sum needs: never a silent zero.
module qchem.Hamiltonian.Internal.Hamiltonian;
import std.compat;
import qchem.Hamiltonian.Internal.GeometryGradient;
import qchem.ChargeDensity;
import qchem.BasisSet.IrrepFoldRecord;   // MakePairWeights: W's blocks answer the pair-weight face (the overlap ruling 2026-12-19)
import qchem.Structure;
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

namespace qchem::Hamiltonian
{
namespace
{
//! \brief ONE BLOCK OF W as the overlap's whole-W derivative takes it (user rulings 2026-12-19: "Approve PairWeights hubs", then "Approve,
//! same ruling for the overlap pullback"): W is not a density, but its blocks answer the same face as the density's (\c tWeightedBlock),
//! their pair weights built through the block's fold record exactly as an IrrepCD builds its own.  So the Pulay sum folds as the static
//! terms do.  Holds pointers into the basis and W: valid while they live.
template <class U> class PulayBlock : public ChargeDensity::tWeightedBlock<U>
{
public:
    PulayBlock(const tobs_t<U>* bs, Spin s, const hmat_t<U>* W) : itsBasis(bs), itsSpin(s), itsW(W) {}
    const tobs_t<U>* GetBasis() const override {return itsBasis;}
    const Spin&      GetSpin () const override {return itsSpin;}
    std::unique_ptr<BasisSet::PairWeights> MakePairWeights() const override
    {return BasisSet::MakePairWeights(*itsW, dynamic_cast<const BasisSet::IrrepFold*>(itsBasis));}
private:
    const tobs_t<U>* itsBasis;
    Spin             itsSpin;
    const hmat_t<U>* itsW;
};
//! W's blocks in the BASIS's order: spin channel by spin channel (None, or Up then Down -- the order a wave function builds its blocks in),
//! the basis's own walk inside each; a real TRIM block of a complex run goes to the real list.  Every block of \a W must be one of the
//! basis's: a block left over is a W of another run, and THROWS.  \c list() points into the two vectors: valid while this lives.
template <class T> struct PulayBlocks
{
    std::vector<PulayBlock<T>>      blocks;
    std::vector<PulayBlock<double>> real;
    PulayBlocks(const tbs_t<T>* bs, const BlockedMatrix& W, const char* who)
    {
        std::map<Irrep, const hmat_t<double>*> rmap;
        std::map<Irrep, const hmat_t<dcmplx>*> cmap;
        for (const auto& [irr, b] : W.Of<double>()) rmap[irr]=&b.Ref();
        for (const auto& [irr, b] : W.Of<dcmplx>()) cmap[irr]=&b.Ref();
        size_t used=0;
        for (Spin s : {Spin::None, Spin::Up, Spin::Down})
            ForEachBlock(bs, [&]<class U>(const tobs_t<U>* b)
            {
                const Irrep irr=b->GetIrrep(s);
                const auto& map=[&]() -> const auto& {if constexpr (std::is_same_v<U,double>) return rmap; else return cmap;}();
                const auto i=map.find(irr);
                if (i==map.end()) return;
                if constexpr (std::is_same_v<U,T>) blocks.emplace_back(b, s, i->second);
                else                               real  .emplace_back(b, s, i->second);   // U = double inside a complex run
                ++used;
            });
        if (used!=W.size())
            throw std::logic_error(std::string(who)+": W holds "+std::to_string(W.size())+" blocks, of which only "+std::to_string(used)
                                   +" are blocks of this basis (a W of another run?)");
    }
    ChargeDensity::WeightedBlocks<T> list() const
    {
        ChargeDensity::WeightedBlocks<T> l;
        for (const auto& b : blocks) l.blocks.push_back(&b);
        for (const auto& b : real)   l.real  .push_back(&b);
        return l;
    }
};
//! THE OVERLAP AT W, one scalar's static-term face: the block's \c MakeOverlapPullback / \c MakeOverlapVirial at W's pair weights.  A pair
//! walk at the weights, so the faces' DEFAULT whole-list derivative folds it (one walk per parent basis).  A refusal THROWS, naming \a who.
template <class U> class OverlapAt : public virtual tStatic_PC<U>, public virtual tStatic_VC<U>
{
public:
    explicit OverlapAt(const char* who) : itsWho(who) {}
    rvec3vec_t Pullback(const tobs_t<U>* bs, const Spin&, const BasisSet::PairWeights& w, const Structure* st) const override
    {
        const auto r=bs->MakeOverlapPullback(w, st);
        if (!r) throw std::logic_error(std::string(itsWho)+", the Pulay term: "+r.Error().why);
        return *r;
    }
    rmat3d_t Virial(const tobs_t<U>* bs, const Spin&, const BasisSet::PairWeights& w, const Structure* st) const override
    {
        const auto r=bs->MakeOverlapVirial(w, st);
        if (!r) throw std::logic_error(std::string(itsWho)+", the Pulay term: "+r.Error().why);
        return *r;
    }
private:
    const char* itsWho;
};
struct NoRealOverlap { explicit NoRealOverlap(const char*) {} };
//! The run scalar's face and, in a complex run, the real TRIM blocks' face beside it (the default reaches it by cross-cast).
template <class T> class OverlapTerm : public OverlapAt<T>, public std::conditional_t<std::is_same_v<T,dcmplx>, OverlapAt<double>, NoRealOverlap>
{
public:
    explicit OverlapTerm(const char* who) : OverlapAt<T>(who), std::conditional_t<std::is_same_v<T,dcmplx>, OverlapAt<double>, NoRealOverlap>(who) {}
};
//! The Pulay sum Σ_blocks Tr(W ∂S/∂R), folded per parent basis (the static terms' default).
template <class T> rvec3vec_t PulayPullback(const tbs_t<T>* bs, const BlockedMatrix& W, const Structure* st, const char* who)
{
    const PulayBlocks<T> b(bs, W, who);
    const OverlapTerm<T> S(who);
    return static_cast<const tStatic_PC<T>&>(S).PullbackBlocks(b.list(), st);
}
//! The Pulay term's virial, Σ_blocks the overlap's virial at W (CellHalf_Design §5), folded the same way.
template <class T> rmat3d_t PulayVirial(const tbs_t<T>* bs, const BlockedMatrix& W, const Structure* st, const char* who)
{
    const PulayBlocks<T> b(bs, W, who);
    const OverlapTerm<T> S(who);
    return static_cast<const tStatic_VC<T>&>(S).VirialBlocks(b.list(), st);
}
//! A term's name: the first non-blank line of its Write, trimmed.
template <class Term> std::string NameOf(const Term& t)
{
    std::ostringstream os; t.Write(os);
    std::istringstream in(os.str());
    for (std::string line; std::getline(in, line); )
        if (const auto b=line.find_first_not_of(" \t"); b!=std::string::npos) return line.substr(b);
    return "(unnamed term)";
}
} // namespace

template <class T> std::vector<std::string> tHamiltonianImp<T>::MissingGradients(const tbs_t<T>* bs, const Structure* st) const
{
    std::vector<std::string> out;
    auto ask=[&](const auto& t)
    {
        if (const auto* g=dynamic_cast<const tGeometryGradient_HT<T>*>(&t))
        {
            if (std::string m=g->MissingGradient(bs, st); !m.empty()) out.push_back(m);
        }
        else out.push_back(NameOf(t)+": no geometry gradient (the term has no tGeometryGradient_HT face yet)");
    };
    for (const auto& t : itsSHTs)   ask(*t);
    for (const auto& t : itsDHTs)   ask(*t);
    for (const auto& t : itsHF_HTs) ask(*t);
    if (!bs) out.push_back("Pulay, Tr(W dS/dR): no basis to differentiate");
    else ForEachBlock(bs, [&](const auto* b)
        { if (!b->CanPullbackOverlap()) out.push_back("Pulay, Tr(W dS/dR): the basis block "+b->Name()+" gives no overlap pullback"); });
    return out;
}

template <class T> rvec3vec_t tHamiltonianImp<T>::MakeForces(const tbs_t<T>* bs, const tDM_CD<T>* D, const BlockedMatrix& W,
                                                             const Structure* st) const
{
    if (!st || !D) throw std::invalid_argument("Hamiltonian::Forces: needs the structure and the density matrix");
    if (const auto missing=MissingGradients(bs, st); !missing.empty())
    {
        std::string why;
        for (const auto& m : missing) why+="\n    "+m;
        throw std::logic_error("Hamiltonian::Forces: asked of a Hamiltonian that cannot give one (MissingGradients() says so):"+why);
    }
    rvec3vec_t F(st->GetNumAtoms(), rvec3_t(0,0,0));
    auto add=[&](const auto& t){ RequireFace<tGeometryGradient_HT<T>>(t, "Hamiltonian forces / virial", "a term").AddForces(F, D, st); };
    for (const auto& t : itsSHTs)   add(*t);
    for (const auto& t : itsDHTs)   add(*t);
    for (const auto& t : itsHF_HTs) add(*t);
    const rvec3vec_t g=PulayPullback(bs, W, st, "Hamiltonian::Forces");
    if (g.size()!=F.size()) throw std::logic_error("Hamiltonian::Forces: the Pulay sum and the force array differ in atom count");
    for (size_t A=0;A<F.size();A++) F[A]+=g[A];
    return F;
}

template <class T> std::vector<TermForce> tHamiltonianImp<T>::MakeTermForces(const tbs_t<T>* bs, const tDM_CD<T>* D, const Structure* st) const
{
    if (!st || !D) throw std::invalid_argument("Hamiltonian::MakeTermForces: needs the structure and the density matrix");
    std::vector<TermForce> out;
    auto one=[&](const auto& t)
    {
        TermForce f{NameOf(t), "", {}};
        const auto* g=dynamic_cast<const tGeometryGradient_HT<T>*>(&t);
        f.missing = g ? g->MissingGradient(bs, st) : f.label+": no geometry gradient (the term has no tGeometryGradient_HT face yet)";
        if (f.missing.empty()) { f.F=rvec3vec_t(st->GetNumAtoms(), rvec3_t(0,0,0)); g->AddForces(f.F, D, st); }
        out.push_back(std::move(f));
    };
    for (const auto& t : itsSHTs)   one(*t);   // MakeTermEnergies' order: static, then dynamic ...
    for (const auto& t : itsDHTs)   one(*t);
    for (const auto& t : itsHF_HTs) one(*t);   // ... then the whole-system HF terms, which MakeTermEnergies leaves out (its grid audit has no raster in them)
    return out;
}

// THE VIRIAL SUM (CellHalf_Design §5; user ruling §6.2, 2026-11-10): ∂E/∂ε = Σ_terms ∂E_term/∂ε|_D − Tr(W ∂S/∂ε), each term through its
// tStrainGradient_HT face, the Pulay term through the overlap's virial at W, exactly as the forces fold.  MissingVirials() names every gap.
template <class T> std::vector<std::string> tHamiltonianImp<T>::MissingVirials(const tbs_t<T>* bs, const Structure* st) const
{
    std::vector<std::string> out;
    auto ask=[&](const auto& t)
    {
        if (const auto* g=dynamic_cast<const tStrainGradient_HT<T>*>(&t))
        {
            if (std::string m=g->MissingVirial(bs, st); !m.empty()) out.push_back(m);
        }
        else out.push_back(NameOf(t)+": no virial (the term has no tStrainGradient_HT face yet)");
    };
    for (const auto& t : itsSHTs)   ask(*t);
    for (const auto& t : itsDHTs)   ask(*t);
    for (const auto& t : itsHF_HTs) ask(*t);
    if (!bs) out.push_back("Pulay, Tr(W dS/dε): no basis to differentiate");
    else ForEachBlock(bs, [&](const auto* b)
        { if (!b->CanVirialOverlap()) out.push_back("Pulay, Tr(W dS/dε): the basis block "+b->Name()+" gives no overlap virial"); });
    return out;
}

template <class T> rmat3d_t tHamiltonianImp<T>::MakeVirial(const tbs_t<T>* bs, const tDM_CD<T>* D, const BlockedMatrix& W, const Structure* st) const
{
    if (!st || !D) throw std::invalid_argument("Hamiltonian::Stress: needs the cell and the density matrix");
    if (const auto missing=MissingVirials(bs, st); !missing.empty())
    {
        std::string why;
        for (const auto& m : missing) why+="\n    "+m;
        throw std::logic_error("Hamiltonian::Stress: asked of a Hamiltonian that cannot give one (MissingVirials() says so):"+why);
    }
    rmat3d_t V(0,0,0, 0,0,0, 0,0,0);
    auto add=[&](const auto& t){ RequireFace<tStrainGradient_HT<T>>(t, "Hamiltonian forces / virial", "a term").AddVirial(V, D, st); };
    for (const auto& t : itsSHTs)   add(*t);
    for (const auto& t : itsDHTs)   add(*t);
    for (const auto& t : itsHF_HTs) add(*t);
    const rmat3d_t vs=PulayVirial(bs, W, st, "Hamiltonian::Stress");
    for (size_t a=1;a<=3;a++) for (size_t b=1;b<=3;b++) V(a,b)-=vs(a,b);
    return V;
}

template <class T> std::vector<TermVirial> tHamiltonianImp<T>::MakeTermVirials(const tbs_t<T>* bs, const tDM_CD<T>* D, const Structure* st) const
{
    if (!st || !D) throw std::invalid_argument("Hamiltonian::MakeTermVirials: needs the structure and the density matrix");
    std::vector<TermVirial> out;
    auto one=[&](const auto& t)
    {
        TermVirial v{NameOf(t), "", rmat3d_t(0,0,0, 0,0,0, 0,0,0)};
        const auto* g=dynamic_cast<const tStrainGradient_HT<T>*>(&t);
        v.missing = g ? g->MissingVirial(bs, st) : v.label+": no virial (the term has no tStrainGradient_HT face yet)";
        if (v.missing.empty()) g->AddVirial(v.V, D, st);
        out.push_back(std::move(v));
    };
    for (const auto& t : itsSHTs)   one(*t);   // MakeTermForces' order
    for (const auto& t : itsDHTs)   one(*t);
    for (const auto& t : itsHF_HTs) one(*t);
    return out;
}

// Only THIS file's members: the class itself is explicitly instantiated in Imp/HamiltonianImp.C (a second class-level instantiation
// would be a duplicate definition).
template std::vector<std::string> tHamiltonianImp<double>::MissingGradients(const tbs_t<double>*, const Structure*) const;
template std::vector<std::string> tHamiltonianImp<dcmplx>::MissingGradients(const tbs_t<dcmplx>*, const Structure*) const;
template rvec3vec_t tHamiltonianImp<double>::MakeForces(const tbs_t<double>*, const tDM_CD<double>*, const BlockedMatrix&, const Structure*) const;
template rvec3vec_t tHamiltonianImp<dcmplx>::MakeForces(const tbs_t<dcmplx>*, const tDM_CD<dcmplx>*, const BlockedMatrix&, const Structure*) const;
template std::vector<TermForce> tHamiltonianImp<double>::MakeTermForces(const tbs_t<double>*, const tDM_CD<double>*, const Structure*) const;
template std::vector<TermForce> tHamiltonianImp<dcmplx>::MakeTermForces(const tbs_t<dcmplx>*, const tDM_CD<dcmplx>*, const Structure*) const;
template std::vector<std::string> tHamiltonianImp<double>::MissingVirials(const tbs_t<double>*, const Structure*) const;
template std::vector<std::string> tHamiltonianImp<dcmplx>::MissingVirials(const tbs_t<dcmplx>*, const Structure*) const;
template rmat3d_t tHamiltonianImp<double>::MakeVirial(const tbs_t<double>*, const tDM_CD<double>*, const BlockedMatrix&, const Structure*) const;
template rmat3d_t tHamiltonianImp<dcmplx>::MakeVirial(const tbs_t<dcmplx>*, const tDM_CD<dcmplx>*, const BlockedMatrix&, const Structure*) const;
template std::vector<TermVirial> tHamiltonianImp<double>::MakeTermVirials(const tbs_t<double>*, const tDM_CD<double>*, const Structure*) const;
template std::vector<TermVirial> tHamiltonianImp<dcmplx>::MakeTermVirials(const tbs_t<dcmplx>*, const tDM_CD<dcmplx>*, const Structure*) const;

} // namespace qchem::Hamiltonian
