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
import qchem.Structure;
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

namespace qchem::Hamiltonian
{
namespace
{
//! \brief W's blocks in the BASIS's order, as the Pulay sum takes them: spin channel by spin channel (None, or Up then Down -- the order a
//! wave function builds its blocks in), the basis's own walk inside each; a real TRIM block of a complex run goes to the real list.  This is
//! the order the energy-weighted DENSITY walked its blocks in before W became a matrix (user ruling 2026-12-14: "yes that is fine"), so the
//! Pulay sum is unchanged bit for bit.  Every block of \a W must be one of the basis's: a block left over is a W of another run, and THROWS.
//! The pointers are into \a W, valid while it lives.  W is not a density, so it never meets the density's pair weights
//! (V-BLOCK-DENSITY-SEAL): the overlap faces take it as the matrix it is.
template <class T> struct PulayBlockList
{
    std::vector<std::pair<const tobs_t<T>*,      const hmat_t<T>*>>      blocks;
    std::vector<std::pair<const tobs_t<double>*, const hmat_t<double>*>> real;
};
template <class T> PulayBlockList<T> PulayBlocks(const tbs_t<T>* bs, const BlockedMatrix& W, const char* who)
{
    std::map<Irrep, const hmat_t<double>*> real;
    std::map<Irrep, const hmat_t<dcmplx>*> cplx;
    for (const auto& [irr, b] : W.Of<double>()) real[irr]=&b.Ref();
    for (const auto& [irr, b] : W.Of<dcmplx>()) cplx[irr]=&b.Ref();
    PulayBlockList<T> out;
    size_t used=0;
    for (Spin s : {Spin::None, Spin::Up, Spin::Down})
        ForEachBlock(bs, [&]<class U>(const tobs_t<U>* b)
        {
            const Irrep irr=b->GetIrrep(s);
            const auto& map=[&]() -> const auto& {if constexpr (std::is_same_v<U,double>) return real; else return cplx;}();
            const auto i=map.find(irr);
            if (i==map.end()) return;
            if constexpr (std::is_same_v<U,T>) out.blocks.push_back({b, i->second});
            else                               out.real  .push_back({b, i->second});   // U = double inside a complex run
            ++used;
        });
    if (used!=W.size())
        throw std::logic_error(std::string(who)+": W holds "+std::to_string(W.size())+" blocks, of which only "+std::to_string(used)
                               +" are blocks of this basis (a W of another run?)");
    return out;
}
//! The Pulay sum Σ_blocks Tr(W ∂S/∂R): the run-scalar blocks, then the real TRIM blocks (the order the per-block default summed in).
template <class T> rvec3vec_t PulayPullback(const PulayBlockList<T>& l, const Structure* st)
{
    rvec3vec_t F;
    auto add=[&](const auto& r)
    {
        if (!r) throw std::logic_error("Hamiltonian::Forces, the Pulay term: "+r.Error().why);
        const rvec3vec_t& f=*r;
        if (F.size()==0) { F=f; return; }
        if (f.size()!=F.size()) throw std::logic_error("Hamiltonian::Forces, the Pulay term: two blocks answered for different atom counts");
        for (size_t A=0;A<F.size();A++) F[A]+=f[A];
    };
    for (const auto& [b, W] : l.blocks) add(b->MakeOverlapPullback(*W, st));
    for (const auto& [b, W] : l.real)   add(b->MakeOverlapPullback(*W, st));
    return F;
}
//! The Pulay term's virial, Σ_blocks the overlap's virial at W (CellHalf_Design §5), in the pullback's order.
template <class T> rmat3d_t PulayVirial(const PulayBlockList<T>& l, const Structure* st)
{
    rmat3d_t V(0,0,0, 0,0,0, 0,0,0);
    auto add=[&](const auto& r)
    {
        if (!r) throw std::logic_error("Hamiltonian::Stress, the Pulay term: "+r.Error().why);
        V+=*r;
    };
    for (const auto& [b, W] : l.blocks) add(b->MakeOverlapVirial(*W, st));
    for (const auto& [b, W] : l.real)   add(b->MakeOverlapVirial(*W, st));
    return V;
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
    const rvec3vec_t g=PulayPullback(PulayBlocks(bs, W, "Hamiltonian::Forces"), st);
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
    const rmat3d_t vs=PulayVirial(PulayBlocks(bs, W, "Hamiltonian::Stress"), st);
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
