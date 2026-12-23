// File: Hamiltonian/Internal/GeometryGradient.C  The TERM face of the analytic force (doc/GeometryOptimizationPlan.md §13, §13.2; lane B
//! \file Hamiltonian/Internal/GeometryGradient.C
//! \brief The TERM face of the analytic force (doc/GeometryOptimizationPlan.md §13, §13.2; lane B 2026-11-08).
//! \ingroup qcHamiltonian
// 2026-11-08).  A term that can give its own geometry gradient implements it; tHamiltonianImp reaches it by the sanctioned abstract ->
// abstract cross-cast (as MakeResponseKernel reaches tResponse_HT), and a term WITHOUT it is a MissingdE_dR() entry: never a silent zero.
export module qchem.Hamiltonian.Internal.GeometryGradient;
import std.compat;
export import qchem.Hamiltonian;   // tbs_t, tDM_CD and the Types vocabulary
export import qchem.Structure;     // the atoms a force is taken in
import qchem.FaceMissing;          // RequireFace: PullbackEachBlock's real-block client

export namespace qchem::Hamiltonian
{

using ChargeDensity::tStatic_PC;   // the per-block pullback client tDM_CD::DM_Pullback walks (the force twin of tStatic_CC)
using ChargeDensity::tStatic_VC;   // ... and the virial client tDM_CD::DM_Virial walks (its strain twin)

template <class T> class tGeometryGradient_HT
{
public:
    virtual ~tGeometryGradient_HT() = default;
    //! EMPTY when this term can give its force on every block of \a bs for \a st; otherwise why not, as "<term>: <what is missing>" (the
    //! basis face that refuses, or the route).  CLIENT: the Hamiltonian's MissingdE_dR(), asked at setup before an optimization.
    virtual std::string MissingdE_dR(const tbs_t<T>* bs, const Structure* st) const=0;
    //! F[A] -= ∂E_term/∂R_A at the FIXED density \a D, per atom of \a st: the Hellmann-Feynman part with the basis motion included (the
    //! Pulay part, Tr(W ∂S), is the Hamiltonian's).  THROWS when a face it needs refuses: MissingdE_dR said so first.
    //! THE CONTRACT WITH THE PULAY SUM: W is built from the eigen-system of the terms' MATRICES, so a term's force is taken with ITS MATRIX
    //! as its D-gradient, and each term's force is its own energy's R-derivative at fixed D -- its per-term fixed-D finite difference, with
    //! no exception.  (A charge-constrained fit whose target Tr(DS) moved with the basis was one until 2026-11-09: the user ruled the
    //! Dunlap target back to the FIXED electron count N, so λ dN/dR = 0 and Vee_DFT_Dunlap carries no left-out piece.)
    virtual void AddForces(rvec3vec_t& F, const tDM_CD<T>* D, const Structure* st) const=0;
};

//! \brief The TERM face of the strain derivative, beside \c tGeometryGradient_HT (doc/Records/CellHalf_Design.md §5; user ruling §6.2,
//! 2026-11-10: the per-term virial beside each pullback, and the Hamiltonian's Stress sums them).  A separate face, not two more methods on
//! the force face: a term can have its force long before its virial (channel B, the explicit cell dependence, is per-term physics), and a
//! term WITHOUT this face is a MissingdE_dε() entry, never a silent zero in the Stress.
template <class T> class tStrainGradient_HT
{
public:
    virtual ~tStrainGradient_HT() = default;
    //! EMPTY when this term can give its virial on every block of \a bs for \a st; otherwise why not, as "<term>: <what is missing>".
    virtual std::string MissingdE_dε(const tbs_t<T>* bs, const Structure* st) const=0;
    //! V += ∂E_term/∂ε_ab at the FIXED density \a D and fractional k (V_ab = Σ_X (∂E/∂X_a) X_b over every unfolded centre for what rides
    //! the strain, channel A, plus the term's explicit cell dependence, channel B), with the GRADIENT's sign, in Ha.  The Pulay part, the
    //! overlap's virial at W, is the Hamiltonian's.  THROWS when a face it needs refuses: MissingdE_dε said so first.
    virtual void AddVirial(rmat3d_t& V, const tDM_CD<T>* D, const Structure* st) const=0;
};

//! Visits every block of \a bs with ITS OWN scalar: a complex set's real TRIM child as \c tobs_t<double>, every other block as
//! \c tobs_t<T>, so \a f is a generic callable.  CLIENT: a term's MissingdE_dR (and the Pulay check), which must name a real TRIM
//! block's missing pullback rather than throw on it: the typed \c Iterate view throws on a cross-scalar child.
template <class T, class F> void ForEachBlock(const tbs_t<T>* bs, F&& f)
{
    bs->ForEachBlock([&](size_t, const auto* b) {f(b);});   // the basis's own walk (user 2026-12-12), without the index
}

//! \brief THE REAL-BLOCK PULLBACK of a T-templated static term's complex instantiation (the force twin of \c Static_HT_RealBlock_Of): a
//! real TRIM block inside a complex run is walked through the term's \c tStatic_PC<double> face (\c tBlocked_CD::DM_Pullback's
//! cross-cast, as \c DM_Contract reaches \c tStatic_CC<double>).  The term writes ONE \c template<class U> PullbackBlock body and this
//! mixin, present on the \c dcmplx instantiation only, routes the real block to it (a virtual cannot carry a \c requires clause).
template <class D> class tStatic_PC_RealBlock_Of : public virtual tStatic_PC<double>
{
public:
    virtual rvec3vec_t Pullback(const tobs_t<double>* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override
    {return static_cast<const D&>(*this).template PullbackBlock<double>(bs, s, w, st);}
};
//! The virial twin of \c tStatic_PC_RealBlock_Of: a real TRIM block's virial routed to the term's \c template<class U> VirialBlock body.
template <class D> class tStatic_VC_RealBlock_Of : public virtual tStatic_VC<double>
{
public:
    virtual rmat3d_t Virial(const tobs_t<double>* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const override
    {return static_cast<const D&>(*this).template VirialBlock<double>(bs, s, w, st);}
};
//! \brief A BORROWER's whole-density pullback: block by block, NEVER folded.  \c tStatic_PC::PullbackBlocks' default folds one fold domain's
//! blocks into one pair walk at their summed weights; a term whose derivative is not a pair walk (it reads each block's lent D: the KB
//! projectors, the +U occupations; ruling (b) 2026-12-19) or depends on the spin overrides it with this.  A real TRIM block of a complex
//! run goes through the term's real-block face (\c tStatic_PC<double>).
template <class T> rvec3vec_t PullbackEachBlock(const tStatic_PC<T>& term, const ChargeDensity::WeightedBlocks<T>& b, const Structure* st)
{
    rvec3vec_t F;
    auto add=[&](const rvec3vec_t& f)
    {
        if (F.size()==0) { F=f; return; }
        if (f.size()!=F.size()) throw std::logic_error("PullbackEachBlock: two blocks answered for different atom counts");
        for (size_t A=0;A<F.size();A++) F[A]+=f[A];
    };
    for (const auto* x : b.blocks) add(term.Pullback(x->GetBasis(), x->GetSpin(), *x->MakePairWeights(), st));
    if (b.real.empty()) return F;
    if constexpr (std::is_same_v<T,double>) { for (const auto* x : b.real) add(term.Pullback(x->GetBasis(), x->GetSpin(), *x->MakePairWeights(), st)); }
    else
    {
        const auto& rv=RequireFace<tStatic_PC<double>>(term, "PullbackEachBlock", "a real TRIM block's pullback client");
        for (const auto* x : b.real) add(rv.Pullback(x->GetBasis(), x->GetSpin(), *x->MakePairWeights(), st));
    }
    return F;
}
//! The virial twin of \c PullbackEachBlock.
template <class T> rmat3d_t VirialEachBlock(const tStatic_VC<T>& term, const ChargeDensity::WeightedBlocks<T>& b, const Structure* st)
{
    rmat3d_t V(0,0,0, 0,0,0, 0,0,0);
    for (const auto* x : b.blocks) V+=term.Virial(x->GetBasis(), x->GetSpin(), *x->MakePairWeights(), st);
    if (b.real.empty()) return V;
    if constexpr (std::is_same_v<T,double>) { for (const auto* x : b.real) V+=term.Virial(x->GetBasis(), x->GetSpin(), *x->MakePairWeights(), st); }
    else
    {
        const auto& rv=RequireFace<tStatic_VC<double>>(term, "VirialEachBlock", "a real TRIM block's virial client");
        for (const auto* x : b.real) V+=rv.Virial(x->GetBasis(), x->GetSpin(), *x->MakePairWeights(), st);
    }
    return V;
}
struct NoRealVirial {};
template <class T, class D> using RealVirialBase =
    std::conditional_t<std::is_same_v<T,dcmplx>, tStatic_VC_RealBlock_Of<D>, NoRealVirial>;
struct NoRealPullback {};
template <class T, class D> using RealPullbackBase =
    std::conditional_t<std::is_same_v<T,dcmplx>, tStatic_PC_RealBlock_Of<D>, NoRealPullback>;

} // namespace qchem::Hamiltonian
