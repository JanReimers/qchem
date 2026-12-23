// File: BasisSet/Gaussian/Evaluators/Evaluator.C
//! \file BasisSet/Gaussian/Evaluators/Evaluator.C
//! \brief Molecular evaluator interfaces.
//! \ingroup qcGaussian_BS
//
// Molecular evaluator interfaces.  COPIED from BasisSet/Radial/Evaluators/Evaluator.C and left free to
// diverge (the "copy, don't share" approach): once the molecular evaluators work end to end we can see
// what genuinely remains common with the atom ones and lift that out -- guessing the shared abstraction
// up front is what we are deliberately avoiding.
//
// Known divergences from the atom version so far:
//  - NO Getl():  an atom radial carries a single l; a molecular Cartesian LMultiplet spreads over components
//    each with its own (lx,ly,lz), so "the l" is not a property of the evaluator.
//  - NO Angular / DirectAk / ExchangeAk:  that is the atomic angular (Ak) factorization of the ERI.
//    Molecular HF uses the 4-centre McMurchie-Davidson integrals instead.
//  - Kinetic:  the building block is the FULL Cartesian \f$-\nabla^2\f$ (see Grad2 below) -- there is no
//    separate centrifugal \f$l(l+1)\langle r^{-2}\rangle\f$ term (that is an atom radial/angular split).
//  - NOT (yet) a VectorFunction<double>:  the atom Evaluator is one so it can be evaluated on the DFT
//    mesh via operator()(r).  Molecular Cartesian grid-eval belongs with the DFT (3-centre) increment,
//    so for the 1E-first cut the base is just Streamable; VectorFunction + operator()(r) come back then.
//
// As in the atom design: virtual functions for the cold paths, C++20 concepts for the inline hot-loop
// kernels.  Start with 1E (Overlap/Kinetic/Nuclear); DFT (3-centre) and HF (4-centre) concepts come
// later and will diverge further (no Cache4/Grouper -- molecular caching is Cache2/Cache3).
export module qchem.BasisSet.Gaussian.Evaluators;
import std.compat;
export import qchem.Streamable;
import qchem.Types;
import qchem.Structure;  // Structure* threaded through the Nuclear kernel
import qchem.BasisSet.PairProjection; // PairProjection<double> -- return type of the isM_DFT concept
import qchem.BasisSet.Internal.ERI4;   // ERI4         -- return type of the isM_HF  concept

export namespace qchem::BasisSet::Gaussian::Evaluators
{

// Abstract interface common to all molecular evaluators.  The virtuals here are only touched outside
// hot loops (sizing, identity, streaming); the per-element integral kernels are the concepts below.
class Evaluator
    : public virtual Streamable
{
public:
    virtual size_t  size    () const = 0;                  // number of basis functions (components)
    virtual size_t  maxSpan () const {return size();}      // assume no overlap for |i-j| > maxSpan
    virtual rvec_t  Norm    () const = 0;                  // per-component normalization constants
    virtual std::ostream& Write    (std::ostream&) const=0;
    virtual std::string   Name     () const=0;
    // Helpers for range-based loops over the i,j matrix indices.
    iv_t indices(             ) const {return iv_t(size_t(0),size());}
    iv_t indices(size_t start ) const {return iv_t(start    ,size());}  // 2nd index of symmetric matrices
};

// We probably want every evaluator to support this (plotting + numerical-integration unit tests); for a
// ground-state calculation it is only required by the DFT/Fit evaluators.
template <class E> concept isOpr_Evaluator = requires (E e, const rvec3_t& r)
{
    {e.operator()(r)} -> std::same_as<rvec_t>;
    {e.Gradient  (r)} -> std::same_as<rvec3vec_t>;
};

// One-electron inline integrals common to all Hamiltonians (the hot loops).
//
// Grad2(i,j) is the KINETIC BUILDING BLOCK \f$\langle p^2\rangle = \langle i|-\nabla^2|j\rangle\f$ --
// the FULL Cartesian negative-Laplacian (positive-definite), with NO 1/2 and NO centrifugal term.
// The 1/2 of \f$T=-\tfrac12\nabla^2\f$ is applied at the Hamiltonian boundary, NOT here
// (see BasisSet/Orbital_1E_IBS.C).  Nuclear(i,j) is the full multi-centre attraction
// \f$\sum_c -Z_c\langle i|\,|r-R_c|^{-1}|j\rangle\f$ (the evaluator carries the structure).
template <class E> concept is1E_Evaluator = std::derived_from<E, Evaluator> && requires (E e,size_t i,size_t j,const Structure* cl)
{
    {e.Norm    (i)     } -> std::same_as<double>;
    {e.Overlap (i,j)   } -> std::same_as<double>;
    {e.Grad2   (i,j)   } -> std::same_as<double>;   // <p^2> = <-nabla^2>, full Cartesian, no 1/2
    {e.Nuclear (i,j,cl)} -> std::same_as<double>;   // multi-centre sum_c -Z_c/|r-R_c|; structure passed per call
};

// --- Matrix-delivery 1E evaluators (isM_*) --------------------------------------------------------
// The SECOND evaluator-customer category: an "opaque assembler" that produces whole 1E matrices itself
// rather than per-element kernels -- a disk / external-code source, or a block-oriented integral library
// (libcint/libint) that computes LMultiplet blocks.  The IBS mixin FORWARDS these instead of running the i,j
// loop (and such an evaluator opts OUT of the shared Omega/RNLM cache -- it owns its own assembly).  An
// evaluator satisfies is1E_Evaluator (cheap per-element kernels, we loop) OR this (it hands us the matrix);
// the 1E mixin dispatches on which.  KineticMatrix is the <p^2>=<-nabla^2> block (no 1/2), like Grad2.
template <class E> concept isM_1E_Evaluator = std::derived_from<E, Evaluator>
    && requires (const E e, const Structure* cl)
{
    {e.OverlapMatrix()  } -> std::same_as<rsmat_t>;
    {e.KineticMatrix()  } -> std::same_as<rsmat_t>;
    {e.NuclearMatrix(cl)} -> std::same_as<rsmat_t>;
};

// --- 3-centre (DFT) and 4-centre (HF) inline kernels ----------------------------------------------
// These mirror the atom isDFT_Evaluator / isHF_Evaluator concepts, but the molecular kernels are
// *multi-evaluator*: each (evaluator, index) pair names one basis component, so the same kernel serves
// Coulomb and Exchange (the caller maps its loop indices into the slots).  `e` is the A slot; the
// remaining evaluators are passed as same-type references (a member may read another evaluator's data).
//
// Divergence from atom: NO isOpr_Evaluator requirement here.  The molecular DFT 3-centre integrals are
// analytic (M&D ThreeC); numerical grid-eval for the XC potential still lives on the IBS (operator()(r)),
// not the evaluator -- so requiring isOpr would (correctly) reject PG_Evaluator today.  When grid-eval
// moves onto the evaluator, fold isOpr<E> back into isDFT_Evaluator to match the atom side.
template <class E> concept isDFT_Evaluator = std::derived_from<E, Evaluator>
    && requires (const E e, size_t iA, size_t iB, size_t iC)
{
    {e.OverlapThreeC  (iA, e, iB, e, iC)} -> std::same_as<double>;   // <ab|c> overlap,   M&D 3-centre
    {e.RepulsionThreeC(iA, e, iB, e, iC)} -> std::same_as<double>;   // <ab|c> repulsion, M&D 3-centre
};

// 4-centre electron-repulsion (ab|cd), M&D 4-centre.  No Cache4/Grouper (that is the atom Ak design);
// molecular caching is the Cache2/Cache3 work of plan Stages 2-3, layered on later.
template <class E> concept isHF_Evaluator = std::derived_from<E, Evaluator>
    && requires (const E e, size_t iA, size_t iB, size_t iC, size_t iD)
{
    {e.FourC(iA, e, iB, e, iC, e, iD)} -> std::same_as<double>;   // (ab|cd)
};

// Matrix-delivery siblings of isDFT/isHF (see isM_1E_Evaluator above): an opaque assembler / block library
// hands back the assembled 3-centre PairProjection (dense, for each fit component) and ERI4 (4-centre) directly, instead of
// per-element 3C/4C kernels.  The fit / partner basis is passed as the SAME evaluator type E (as the scalar
// mixins reach it via dynamic_cast<const E&>).  The DFT/HF mixins dispatch on these vs the scalar concepts.
// NOTE: ExchangeMatrix must hand back ERI4 in our packing convention -- the diagnostic for whether a block
// library wants its own (block-granularity) category that lets the framework own the packing.
template <class E> concept isM_DFT_Evaluator = std::derived_from<E, Evaluator>
    && requires (const E e, const E fit)
{
    {e.OverlapThreeC_Matrix  (fit)} -> std::same_as<PairProjection<double>>;
    {e.RepulsionThreeC_Matrix(fit)} -> std::same_as<PairProjection<double>>;
};
//! A scalar HF evaluator (\c isHF_Evaluator) that ALSO delivers a whole LMultiplet quartet of \c FourC at once, each value the one FourC
//! gives: the ERI4 loops then walk LMultiplet quartets and do the per-primitive-quartet work once per quartet, not once per component
//! quartet (lane H 2026-11-11, the molecular geometry point's ERI4 cost).  Additive: the per-element FourC stays (BareCoulomb, oracles).
//! It also delivers whole L-CONTRACTION GROUP quartets (\c LContractionGroups: consecutive contractions of one l on the same primitives; \c FourCGroupBlock),
//! each primitive quartet evaluated once for every member quartet (McMurchie-Davidson's evaluation in blocks; OpenWork §4).
template <class E> concept isLMultipletBlock_HF_Evaluator = isHF_Evaluator<E> && requires (const E e, size_t i, double* out)
{
    {e.LMultipletRanges()} -> std::same_as<std::vector<std::pair<size_t,size_t>>>;
    {e.LContractionGroups()} -> std::same_as<const std::vector<std::pair<size_t,size_t>>&>;
    {e.FourCBlock(i, i, e, i, i, e, i, i, e, i, i, out)} -> std::same_as<void>;
    {e.FourCGroupBlock(i, e, i, e, i, e, i, out)} -> std::same_as<void>;
    // the THREADED fill (OpenWork §3): the group pairs' Ω built serially, a worker-safe block on them, and how many workers may run it
    {e.FourCGroupBlock(e.MakeGroupPairΩ(), i, i, i, i, out)} -> std::same_as<void>;
    // ... and the cross-block one (lane H 2026-11-16): any two blocks' group pairs, and a block reading both pairs' Ω from tables
    {e.FourCGroupBlock(e.MakeGroupPairΩ(e, e)[i], i, e, i, e, i, e, i, e.MakeGroupPairΩ(e, e)[i], out)} -> std::same_as<void>;
    {E::GroupBlockThreads()} -> std::same_as<int>;
};
//! The 3-centre twin: a scalar DFT evaluator that also delivers an LContractionGroup TRIPLE of \c RepulsionThreeC / \c OverlapThreeC
//! at once, each value the per-element kernel's (lane H 2026-11-11).  Additive: the per-element kernels stay (the gates' reference).
template <class E> concept isLMultipletBlock_DFT_Evaluator = isDFT_Evaluator<E> && requires (const E e, size_t i, double* out)
{
    {e.LMultipletRanges()} -> std::same_as<std::vector<std::pair<size_t,size_t>>>;
    {e.LContractionGroups()} -> std::same_as<const std::vector<std::pair<size_t,size_t>>&>;
    {e.RepulsionThreeCGroupBlock(i, e, i, e, i, out)} -> std::same_as<void>;
    {e.OverlapThreeCGroupBlock  (i, e, i, e, i, out)} -> std::same_as<void>;
    // the THREADED fill (OpenWork §3): the orbital group pairs' Ω built serially, a worker-safe repulsion block on them, the worker count
    {e.RepulsionThreeCGroupBlock(e.MakeGroupPairΩ(), i, i, e, i, out)} -> std::same_as<void>;
    {E::GroupBlockThreads()} -> std::same_as<int>;
};
template <class E> concept isM_HF_Evaluator = std::derived_from<E, Evaluator>
    && requires (const E e, const E partner)
{
    {e.DirectMatrix  (partner)} -> std::same_as<ERI4>;
    {e.ExchangeMatrix(partner)} -> std::same_as<ERI4>;
};

// Composite the molecular Orbital_IBS will instantiate against (it IS-A 1E + DFT + HF).  A basis is wired
// from a scalar evaluator (this) or an all-matrix one (isM_1E_DFT_HF_Evaluator) -- the IBS mixins accept
// either per integral tier.
template <class E> concept is1E_DFT_HF_Evaluator  = is1E_Evaluator<E>  && isDFT_Evaluator<E>  && isHF_Evaluator<E>;
template <class E> concept isM_1E_DFT_HF_Evaluator = isM_1E_Evaluator<E> && isM_DFT_Evaluator<E> && isM_HF_Evaluator<E>;

// The basis-agnostic i,j / 3C / 4C matrix-build loops that consume these kernels live in the templated
// IBS mixins (qchem.BasisSet.Gaussian.Point.IBS), mirroring the atom Integrals_*<E> / Orbital_*_IBS<E> pattern.
//
// TODO (later increment): isFit_Evaluator (Charge/Overlap/Repulsion for auxiliary fit basis sets).

} //namespace
