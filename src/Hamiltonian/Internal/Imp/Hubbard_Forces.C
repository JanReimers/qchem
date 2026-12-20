// File: Hamiltonian/Internal/Imp/Hubbard_Forces.C  The DFT+U term's force and virial at fixed D (lane A 2026-12-01; OpenWork 3I "+U has no
// force and no stress, so no DFT+U solid can relax", lane H's row: every battery cathode is PBE+U).  Its own TU, beside Imp/Hubbard.C.
//
// THE DERIVATIVE.  E_U is a function of the occupations n^σ_M = Σ_k T_k^† D^σ_k T_k alone, and W = ∂E_U/∂n is what the refresh built (the
// Fock matrix's own W), so at fixed D
//     dE_U = Σ_{σ,M} Tr[W dn] = Σ_{blocks} 2 Re Tr[W T^† D dT] = Σ_{blocks} Re Σ_ia conj(G_ia) dT_ia,     G = 2 D T W
// (D Hermitian, W real symmetric).  On the pseudo-atomic projector T = B, the block's overlap with the atom-centred set, whose derivative is
// the basis's (AtomCentredOverlapSource::MakeAtomCentredOverlapPullback / ...Virial): the basis centres move, and the set's centres ride the
// manifolds' sites.  The overlap has no explicit cell dependence, so the virial is channel A only.  Unpolarized, E = 2 E_σ(n_tot/2), so
// dE = Tr[W dn_tot]: the same G on the total D.  Frozen, E = E_U(n0) + Tr[W0 (n - n0)], so dE = Tr[W0 dn]: the same G with the held W0.
module qchem.Hamiltonian.Internal.Hubbard;
import std.compat;
import qchem.ChargeDensity;   // cDM_CD
import qchem.BasisSet.AtomCentredSet;
import qchem.Blaze;           // the matrix products of G = 2 D B W
import qchem.FaceMissing;   // RequireFace: a required face, or a FaceMissing naming what, which, who and where

namespace qchem::Hamiltonian
{

namespace
{
//! Does block \a b give the derivative of its overlap with \a set?  (The block's own scalar U: a real TRIM child is a tobs_t<double>.)
template <class U> bool CanDifferentiateOverlap(const tobs_t<U>* b, const BasisSet::AtomCentredSet& set)
{
    const auto* src=dynamic_cast<const BasisSet::AtomCentredOverlapSource<U>*>(b);
    return src && src->CanPullbackAtomCentredOverlap(set);
}
} // namespace

std::vector<size_t> Hubbard_U::CentreAtoms() const
{
    std::vector<size_t> a;
    for (const HubbardManifold& M : itsManifolds) a.push_back(M.site);   // the set's manifolds are the term's, in order (the constructor)
    return a;
}

std::string Hubbard_U::MissingDerivative(const tbs_t<dcmplx>* bs, const char* what) const
{
    if (!PseudoAtomic())
        return std::string("Hubbard_U: no ")+what+" on the site-LMultiplet (LOWDIN) projector: T = S^{1/2}[:,M] needs the derivative of S^{1/2}, "
               "not implemented (the pseudo-atomic projector, the default, has one)";
    for (const HubbardManifold& M : itsManifolds)
        if (M.orthoAtomic)
            return std::string("Hubbard_U: no ")+what+" on the ORTHO-ATOMIC projector (site "+std::to_string(M.site)+"): T = B O^{-1/2} needs "
                   "the derivative of the set's O^{-1/2}, not implemented (the plain pseudo-atomic projector, the default, has one)";
    if (!bs) return std::string("Hubbard_U: no basis to differentiate");
    std::string why;
    ForEachBlock(bs, [&](const auto* b)
    {
        if (!why.empty()) return;
        if (!CanDifferentiateOverlap(b, *itsSet))
            why=std::string("Hubbard_U: no ")+what+": the basis block "+b->Name()+" gives no derivative of its overlap with the +U projector set";
    });
    return why;
}
std::string Hubbard_U::MissingGradient(const tbs_t<dcmplx>* bs, const Structure*) const {return MissingDerivative(bs, "geometry gradient");}
std::string Hubbard_U::MissingVirial  (const tbs_t<dcmplx>* bs, const Structure*) const {return MissingDerivative(bs, "virial");}

template <class U> mat_t<U> Hubbard_U::DerivativeWeight(const tobs_t<U>* bs, const Spin& s, const hmat_t<U>& D) const
{
    if (!PseudoAtomic()) throw std::logic_error("Hubbard_U: a derivative on the site-LMultiplet projector (MissingGradients() names it first)");
    const Spin chan = (itsGroup==SpinGroup::UnPolarized) ? Spin::None : s;   // as MakeMatrix
    auto it=itsChannels.find(chan);
    if (it==itsChannels.end()) throw std::logic_error("Hubbard_U: a derivative asked for a spin block this term was not built for (SpinIrreps(g))");
    const Channel& ch=it->second;
    const auto* src=dynamic_cast<const BasisSet::AtomCentredOverlapSource<U>*>(bs);
    if (!src) throw std::logic_error("Hubbard_U: the block has no overlap with the +U projector set (MissingGradients() names it first)");
    const mat_t<U> B=src->MakeAtomCentredOverlap(*itsSet);
    const size_t n=B.rows(), N=B.columns();
    mat_t<U> W(N, N, U(0));
    if (ch.W.size()==NumCoefficients() && ch.W.size()>0)   // before any density W is empty: no occupations, no force
    {
        size_t at=0;
        for (size_t M=0;M<itsManifolds.size();M++)
        {
            const size_t m=itsManifoldSizes[M], off=itsSet->Offset(M);
            if (m!=itsSet->Size(M)) throw std::logic_error("Hubbard_U: a manifold's projector size and its set size differ");
            for (size_t a=0;a<m;a++) for (size_t b=0;b<m;b++) W(off+a, off+b)=U(ch.W[at+a*m+b]);
            at+=m*m;
        }
    }
    mat_t<U> Dm(n, n);
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) Dm(i,j)=D(i,j);
    return U(2)*(Dm*(B*W));
}

namespace
{
template <class T> T Value(const Outcome<T,AD::NoGradient>& r, const char* what)
{
    if (!r) throw std::logic_error(std::string("Hubbard_U::")+what+": "+r.Error().why+" (MissingGradients() / MissingVirials() name it first)");
    return *r;
}
} // namespace

rvec3vec_t Hubbard_U::Pullback(const cobs_t* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const
{
    const auto& src=RequireFace<BasisSet::AtomCentredOverlapSource<dcmplx>>(*bs, "Hubbard_U forces / virial", "basis "+bs->GetID());
    return Value(src.MakeAtomCentredOverlapPullback(st, *itsSet, CentreAtoms(), DerivativeWeight<dcmplx>(bs, s, LentMatrix<dcmplx>(w.Lend(), "Hubbard_U"))), "Pullback");
}
rvec3vec_t Hubbard_U::Pullback(const robs_t* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const
{
    const auto& src=RequireFace<BasisSet::AtomCentredOverlapSource<double>>(*bs, "Hubbard_U forces / virial", "basis "+bs->GetID());
    return Value(src.MakeAtomCentredOverlapPullback(st, *itsSet, CentreAtoms(), DerivativeWeight<double>(bs, s, LentMatrix<double>(w.Lend(), "Hubbard_U"))), "Pullback");
}
rmat3d_t Hubbard_U::Virial(const cobs_t* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const
{
    const auto& src=RequireFace<BasisSet::AtomCentredOverlapSource<dcmplx>>(*bs, "Hubbard_U forces / virial", "basis "+bs->GetID());
    return Value(src.MakeAtomCentredOverlapVirial(st, *itsSet, CentreAtoms(), DerivativeWeight<dcmplx>(bs, s, LentMatrix<dcmplx>(w.Lend(), "Hubbard_U"))), "Virial");
}
rmat3d_t Hubbard_U::Virial(const robs_t* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const
{
    const auto& src=RequireFace<BasisSet::AtomCentredOverlapSource<double>>(*bs, "Hubbard_U forces / virial", "basis "+bs->GetID());
    return Value(src.MakeAtomCentredOverlapVirial(st, *itsSet, CentreAtoms(), DerivativeWeight<double>(bs, s, LentMatrix<double>(w.Lend(), "Hubbard_U"))), "Virial");
}

// W is the refresh's: the D asked must be the density the refresh saw, or the force is another density's (the XC term's check).
void Hubbard_U::AddForces(rvec3vec_t& F, const cDM_CD* D, const Structure* st) const
{
    if (!(DensityID(D)==itsRefreshedID))
        throw std::logic_error("Hubbard_U::AddForces: the refresh built W for another density (refresh with the basis for D first)");
    const rvec3vec_t g=D->DM_Pullback(this, st);
    if (g.size()!=F.size()) throw std::logic_error("Hubbard_U::AddForces: the pullback and the force array differ in atom count");
    for (size_t A=0;A<F.size();A++) F[A]-=g[A];
}
void Hubbard_U::AddVirial(rmat3d_t& V, const cDM_CD* D, const Structure* st) const
{
    if (!(DensityID(D)==itsRefreshedID))
        throw std::logic_error("Hubbard_U::AddVirial: the refresh built W for another density (refresh with the basis for D first)");
    const rmat3d_t v=D->DM_Virial(this, st);
    for (size_t a=1;a<=3;a++) for (size_t b=1;b<=3;b++) V(a,b)+=v(a,b);
}

} // namespace qchem::Hamiltonian
