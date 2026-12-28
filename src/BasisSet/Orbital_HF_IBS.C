// File: BasisSet/Orbital_HF_IBS.C  Interface for a Hartree-Fock (HF) Orbital Irrep Basis Set.
//! \file BasisSet/Orbital_HF_IBS.C
//! \brief Interface for a Hartree-Fock (HF) Orbital Irrep Basis Set.
//! \ingroup qcBasisSet
module;
export module qchem.BasisSet.Orbital_HF_IBS;
export import qchem.BasisSet.IrrepBasisSet;   // IrrepBasisSet_IDs

export namespace qchem::BasisSet
{

//--------------------------------------------------------------------------------
//
//! \brief The CONTRACTION face of a Hartree-Fock orbital irrep basis set -- everything a Fock-matrix
//! client ever needs, and nothing about how the numbers are produced.
//!
//! Client code rarely needs ERIs directly, it only needs the CONTRACTION over a density matrix, and
//! then only accumulated over many irreps.  That -- and only that -- is what this interface promises.
//! How a basis PRODUCES the contraction is its own business, and the two implementations in the tree
//! do it in genuinely different ways:
//!   - a concrete AO basis builds 4-index ERI blocks; that lineage is the substrate face
//!     \c Orbital_ERI4_IBS (BasisSet/Internal/Orbital_ERI4_IBS.C), which implements these four
//!     methods once, for every basis that has ERI4 blocks;
//!   - the SALC decorator \c SymmetryAdapted_IBS builds the whole-molecule AO Fock and SLICES its
//!     irrep block out of it -- it has no per-irrep-pair ERI4 blocks at all.
//!
//! \par Why the split (doc/CleanupCandidates.md R1.7)
//! \c MakeDirect / \c MakeExchange used to live here, so the SALC decorator -- which cannot answer
//! them -- had to supply dummy bodies returning an empty \c ERI4.  A generic ERI4 caller would then
//! get a ZERO Fock contribution with no diagnostic.  With the substrate on its own face, the SALC
//! decorator simply does not have that face, so the question cannot be asked of it: the failure moves
//! from a silent wrong answer to a compile-time (or, across an abstract cross-cast, a loud run-time)
//! error.  See also the ISP note in doc/CleanupCandidates.md: an interface should promise what its
//! clients consume, not what its most capable implementation happens to own.
//
template <class T> class Orbital_HF_IBS
    : public virtual IrrepBasisSet_IDs   // Name / BasisSetID identity face
{
public:
    //! Coulomb contraction of THIS irrep block against the \a bs_cd block's density:
    //! \f$S_{ab} \mathrel{+}= \sum_{cd} (ab|cd)\,D_{cd}\f$.  \a Dcd must be pre-screened for zero.
    virtual void AccumulateDirect  (rsmat_t& Sab, const smat_t<T>& Dcd, const Orbital_HF_IBS<T>* bs_cd) const=0;
    //! Exchange counterpart of AccumulateDirect: \f$S_{ab} \mathrel{+}= \sum_{cd} (ad|cb)\,D_{cd}\f$
    //! (same-spin densities only -- the caller supplies \a Dcd from one spin channel).
    virtual void AccumulateExchange(rsmat_t& Sab, const smat_t<T>& Dcd, const Orbital_HF_IBS<T>* bs_cd) const=0;
    //! Fused bra-ket contraction for an irrep PAIR: \f$J_i \mathrel{+}= J(i,j)\cdot D_j\f$ AND
    //! \f$J_j \mathrel{+}= J(j,i)\cdot D_i\f$ from ONE traversal of the pair.  Equivalent to the two
    //! independent AccumulateDirect calls; an implementation that exploits \f$J(j,i)=J(i,j)^\mathsf{T}\f$
    //! never builds the partner orientation (halving ERI RAM+build across the pair -- see
    //! \c Orbital_ERI4_IBS and doc/ERI4Rework.md §4).  \a Di / \a Dj may be zero (an empty irrep).
    virtual void AccumulateDirectBoth(rsmat_t& Ji, rsmat_t& Jj, const smat_t<T>& Di, const smat_t<T>& Dj,
                                      const Orbital_HF_IBS<T>* cd) const=0;
    //! Exchange analogue of AccumulateDirectBoth (\f$K(i,j)=K(j,i)^\mathsf{T}\f$).  Same-spin densities
    //! only -- the caller (a single-spin density) supplies \a Di, \a Dj from one spin channel.
    virtual void AccumulateExchangeBoth(rsmat_t& Ki, rsmat_t& Kj, const smat_t<T>& Di, const smat_t<T>& Dj,
                                        const Orbital_HF_IBS<T>* cd) const=0;
    //! \brief THE ROUNDOFF-BOUND TWINS of the two pair contractions (OpenWork row 381; user ruling 2026-12-20, "Yes, add the two bound
    //! contractions"): the same traversal with every integral's magnitude, handed \a absDi = |D_i|, \a absDj = |D_j|, so \a Ji / \a Jj
    //! gain \f$\sum|(ab|cd)||D|\f$ -- what the contraction's roundoff is bounded by.  \a cd == this is the DIAGONAL pair: only \a Ji is
    //! fed (there is no bra-ket partner), from \a absDj.  Returns FALSE, writing nothing, when this family cannot give it (a SALC
    //! decorator has no per-pair integrals): the caller reports the bound as unavailable, never as zero.
    virtual bool AccumulateDirectBoundBoth  (rsmat_t& Ji, rsmat_t& Jj, const smat_t<T>& absDi, const smat_t<T>& absDj,
                                             const Orbital_HF_IBS<T>* cd) const {return false;}
    virtual bool AccumulateExchangeBoundBoth(rsmat_t& Ki, rsmat_t& Kj, const smat_t<T>& absDi, const smat_t<T>& absDj,
                                             const Orbital_HF_IBS<T>* cd) const {return false;}
    //! Can this block give the two pullbacks below against \a other?  CLIENT: the HF terms' MissingdE_dR() entries.  False exactly
    //! when they would refuse.
    virtual bool CanPullbackERI4(const Orbital_HF_IBS<T>* other) const=0;
    //! THE PULLBACKS of the two contractions (GeometryOptimizationPlan §13.2), for the density pair (\a Da on this block, \a Db on
    //! \a other), both symmetric: F[A] = Σ Da_ab Db_cd ∂(ab|cd)/∂R_A (Coulomb, AccumulateDirect's tensor) and Σ Da_ab Db_cd ∂(ad|cb)/∂R_A
    //! (exchange, AccumulateExchange's), all four centres moving.  A family without them refuses with NoGradient.
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeDirectPullback  (const smat_t<T>& Da, const smat_t<T>& Db, const Orbital_HF_IBS<T>* other,
                                                                    const Structure* st) const=0;
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeExchangePullback(const smat_t<T>& Da, const smat_t<T>& Db, const Orbital_HF_IBS<T>* other,
                                                                    const Structure* st) const=0;
};

//--------------------------------------------------------------------------------
//
//! \brief CAPABILITY FACE (cross-cast; absence means "not me") for a basis whose Fock is built ONCE from
//! the WHOLE-SYSTEM density and then SLICED per irrep -- instead of contracted per irrep PAIR.
//!
//! The pair loop in \c tBlocked_CD::Accumulate*All exists for bases with real per-irrep-pair ERI4 blocks.
//! A SALC decorator has none (R1.7): every one of its \c AccumulateDirect calls rebuilds the SAME
//! whole-molecule AO Fock from one block's density and slices it, so the loop costs ~N whole-AO builds where
//! ONE would do -- \f$J\f$ is LINEAR in \f$D\f$, hence
//! \f$\sum_\Gamma J_{AO}(O_\Gamma D_\Gamma O_\Gamma^\mathsf{T}) =
//!    J_{AO}(\sum_\Gamma O_\Gamma D_\Gamma O_\Gamma^\mathsf{T})\f$.
//!
//! V1.31: the previous fix for that was \c SymFockCache, a memo hung off the basis that kept a copy of every
//! block's density and compared it ELEMENTWISE to decide freshness.  It was caching a PARTIAL AO Fock, at the
//! BASIS level, inside a loop that should not have been iterating -- and the elementwise compare was forced
//! by that position (down there the only thing in hand is a matrix, so no density Version() is reachable).
//! With the whole-system route the memo has nothing to memoize and is gone, along with its incomplete key.
//!
//! Three primitives and the pullback of the build, no stubs and no default bodies: a basis either has this face or does not have it.
template <class T> class WholeSystemFock_IBS
{
public:
    virtual ~WholeSystemFock_IBS() = default;
    //! Dimension of the underlying whole-system (AO) space -- the size of the matrices below.
    virtual size_t    AODimension() const=0;
    //! \f$D_{AO} \mathrel{+}= O\,D\,O^\mathsf{T}\f$: fold THIS block's density into the AO total.
    virtual void      AddAODensity(hmat_t<T>& Dao, const hmat_t<T>& D) const=0;
    //! The ONE whole-system build from the assembled AO density (\a exchange selects K over J).
    virtual hmat_t<T> MakeAOFock(const hmat_t<T>& Dao, bool exchange) const=0;
    //! \f$F_{ab} \mathrel{+}= O^\mathsf{T} F_{AO} O\f$: slice the whole-system Fock into THIS block.
    virtual void      SliceAOFock(hmat_t<T>& Fab, const hmat_t<T>& Fao) const=0;
    //! THE PULLBACK of MakeAOFock (GeometryOptimizationPlan §13.2; a derivative beside the build, user ruling 2026-11-08):
    //! \f$F_A = \partial\,\mathrm{Tr}(D_{AO} X[D_{AO}])/\partial R_A\f$ at fixed \a Dao, X = J (Coulomb) or K (\a exchange), all four
    //! centres moving -- the AO pair pullback with the assembled density on both sides.  CLIENT: the composite's whole-system force route,
    //! which folds every block up first (the pair pullback is bilinear, so that is exact) and calls this ONCE.  NoGradient when the
    //! underlying AO basis has no ERI pullback (the blocks' CanPullbackERI4 says so first).
    virtual Outcome<rvec3vec_t,AutoDiff::NoGradient> MakeAOPullback(const hmat_t<T>& Dao, bool exchange, const Structure* st) const=0;
};

typedef Orbital_HF_IBS<double>    Real_HF_OIBS;
typedef Orbital_HF_IBS<dcmplx> Complex_HF_OIBS;

} //namespace
