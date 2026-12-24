// File: ChargeDensity.C  Interface for a charge density
//! \file ChargeDensity/ChargeDensity.C
//! \brief Interface for a charge density
//! \ingroup qcChargeDensity
module;
#include <cassert>
export module qchem.ChargeDensity;
import std.compat;
export import qchem.Symmetry.Spin;
export import qchem.BasisSet.PairProjection;        // ΔG_Map algebra + Contract (was re-exported through the retired FourierDensity module)
import qchem.ScalarFunction;
import qchem.Structure;   // DM_Pullback: the atoms a force is taken in
export import qchem.BasisSet.PairProjector;   // the one projection face a density answers (V-ONE-OF-N 3a)
export import qchem.Fitting.FunctionFitter;   // the scalar fitter faces this hub's consumers reach through it (no hub
                                              // declaration names it since V-ONE-OF-N 3c: trimming it is a follow-up)
export import qchem.Math.ReadOnly;    // ReadOnly<M>: the cached blocks' owning read-only return (V-CACHED-TABLE-RETURN batch 3)
export import qchem.Symmetry.BlockedMatrix;   // tBlockedMatrix / its builder: the irrep-keyed blocks DM_ContractBlocks and the HF sweeps take (V-BLOCKED-MATRIX step B, user 2026-12-12)
export import qchem.ChargeDensity.Carry;   // CarryRule, MoveRefusal: what tDM_CD::MoveOnto speaks (V-PES-ISP 5b, user 2026-12-18)
import qchem.StateSink;                   // where a density saves itself (tDM_CD::SaveBlock)
import qchem.BasisSet;                    // Real_BS / Complex_BS: the basis a density moves onto (MoveOnto)
import qchem.Outcome;
import qchem.ChargeDensity.Types;

export namespace qchem::ChargeDensity
{

//! Hand out the next TRANSIENT density-freshness serial -- the monotonic logical clock the dynamic-term
//! caches key on (Version()).  EVERY concrete density (IrrepCD, NumericCD, SeedCD, ...) MUST
//! draw from this ONE counter: a serial that collides across density KINDS makes a dynamic term reuse a
//! stale cached matrix (the iter-0 seed Fock for the iter-1 working density), silently breaking the SCF --
//! see [[project_hamiltonian_dynamic_cache_bug]].  A SINGLE program-wide std::atomic (not per-T: the cache
//! only needs globally-distinct serials, and one counter makes EVERY density's Version() unique, real or
//! complex).  Serial 0 is the reserved "no density yet" sentinel; the first handed out is 1.
inline size_t NextDensityVersion()
{
    static std::atomic<size_t> theClock{0};
    return ++theClock;
}

//! A "lineage" is one charge density as it EVOLVES across an SCF run: iteration k's density is superseded by
//! iteration k+1's.  Consecutive densities are UNRELATED objects (each iteration builds a fresh one from the
//! new orbitals), so "which one is current?" cannot be answered by a density alone -- we track it explicitly.
//! This shared object holds one number: the Version() of whichever density is the live head.  A density is
//! active iff its Version() still equals that head (see LineageTracked); an older, superseded density (a
//! kept itsOldCD, or a stale copy) has Version() < head and reports isActive()==false, so handing it to the
//! Hamiltonian trips an assert instead of silently building a Fock from the wrong density.  Head 0 = none yet.
class Lineage
{
    std::atomic<size_t> itsHead{0};
public:
    void   MakeHead(size_t v) {itsHead.store(v);}   //!< \a v is a NextDensityVersion serial (globally monotonic)
    size_t Head() const       {return itsHead.load();}
};
using LineagePtr = std::shared_ptr<Lineage>;


//======================================================================================================
//  EXACT-EXCHANGE (HF) FACES -- V1.6/V1.8
//
//  These four operations used to be asserting defaults on tDM_CD<T>.  They are REAL-ONLY BY CONSTRUCTION:
//  Vee/Vxc are added by the molecular HF Hamiltonians alone, while the periodic Ham_PW_DFT adds
//  Vee_Hartree and never exact exchange -- which is why a finite complex leaf carried four overrides saying "HF
//  is not applicable to a complex plane-wave density".  So they move to faces the REAL path inherits and
//  the complex path does not: the dcmplx instantiation now grows NOTHING, instead of one more denial per
//  method (the R2.8 smell).
//
//  T-TYPED, not type-erased, per doc/RealComplexPlan.md: an impossible pairing must fail to COMPILE
//  rather than throw.  Both faces mirror tMixableDensity<T>'s shape for that reason.
//
//! \brief The WHOLE-SYSTEM exact-exchange face: a density that spans EVERY irrep block, so it can drive the
//! canonical-pair sweep.  A composite density has it; a lone leaf does not -- and now cannot be
//! asked, where before it silently answered with a zeroed J.
template <class T> class tHF_System_CD
{
public:
    virtual ~tHF_System_CD() = default;
    //! Whole-system HF Coulomb via the ERI4 bra-ket symmetry \f$J(i,j)=J(j,i)^\mathsf{T}\f$
    //! (doc/ERI4Rework.md \S4/\S5.4): one loop over canonical pairs \f$k\le l\f$ feeds BOTH Fock blocks,
    //! so \f$J(j,i)\f$ is never built or stored.  \a Jall holds one block per irrep, keyed by its SPATIAL irrep
    //! (\c GetIrrep(Spin::None)) and pre-zeroed by the caller: each density block scatters into ITS irrep's block, never a
    //! position (V-BLOCKED-MATRIX step B, user 2026-12-12).  A missing key THROWS.
    virtual void AccumulateDirectAll  (tBlockedMatrixBuilder<T>& Jall) const=0;
    //! Exchange analogue.  Exchange is SAME-SPIN, so the whole-system build runs per single-spin density.
    virtual void AccumulateExchangeAll(tBlockedMatrixBuilder<T>& Kall) const=0;
    //! \brief THE ROUNDOFF-BOUND TWINS of the two sweeps (OpenWork row 381; user ruling 2026-12-20, verbatim: "Yes, add the two bound
    //! contractions."): the same canonical-pair sweep with every integral's magnitude and every density element's, so \a Jall / \a Kall
    //! gain \f$\sum|(ab|cd)||D_{cd}|\f$ (resp. the exchange tensor's) -- the sum a contraction's roundoff is bounded by (Higham §3.1).  D
    //! stays inside the density.  Returns FALSE when a block's basis cannot give it (the whole-system SALC route has no per-pair integrals):
    //! the caller reports the bound unavailable, never zero; what was written by then is to be discarded.
    virtual bool AccumulateDirectBoundAll  (tBlockedMatrixBuilder<T>& Jall) const=0;
    virtual bool AccumulateExchangeBoundAll(tBlockedMatrixBuilder<T>& Kall) const=0;
    //! THE PULLBACKS of the two sweeps (GeometryOptimizationPlan §13.2), at this fixed density, over EVERY ordered pair of its blocks
    //! (a, b): F[A] = Σ_ab Σ D^a_ij D^b_kl ∂(ij|kl)/∂R_A = ∂Tr(D J[D])/∂R_A (Coulomb), and the same with the exchange tensor,
    //! ∂Tr(D K[D])/∂R_A.  Exchange is same-spin, so its caller hands it ONE spin channel's density (or the folded RHF total).  The basis
    //! centres move.  THROWS when a block's basis refuses: the term's MissingdE_dR() names it first.
    virtual rvec3vec_t DirectPullback  (const Structure* st) const=0;
    virtual rvec3vec_t ExchangePullback(const Structure* st) const=0;
};

//! \brief The PAIR-PARTNER face: the composite<->leaf collaboration protocol for ONE canonical irrep pair.
//! Only a leaf is a pair partner, and this is the whole of what the composite needs from one -- it was never
//! public-face business (its only callers are the two loops in Imp/Blocked_CD.C).
template <class T> class tHF_Pair_CD
{
public:
    virtual ~tHF_Pair_CD() = default;
    //! Contract the canonical pair (this = irrep i, \a other = irrep j, i<=j) into their Fock blocks.
    //! Off-diagonal: one fused scatter feeds both.  Diagonal (\a other IS this): a single localized
    //! contraction into \a Ji, since there is no bra-ket partner.
    virtual void AccumulateDirectBoth  (hmat_t<T>& Ji, hmat_t<T>& Jj, const tHF_Pair_CD<T>& other) const=0;
    virtual void AccumulateExchangeBoth(hmat_t<T>& Ki, hmat_t<T>& Kj, const tHF_Pair_CD<T>& other) const=0;
    //! The roundoff-bound twins of the two above (\c tHF_System_CD::AccumulateDirectBoundAll): |integrals| x |densities|, false when a
    //! basis cannot give it.
    virtual bool AccumulateDirectBoundBoth  (hmat_t<T>& Ji, hmat_t<T>& Jj, const tHF_Pair_CD<T>& other) const=0;
    virtual bool AccumulateExchangeBoundBoth(hmat_t<T>& Ki, hmat_t<T>& Kj, const tHF_Pair_CD<T>& other) const=0;

    // The two below are called by a PEER partner, not by clients -- protected would not do, since a sibling
    // instance is not `this`.  Public on a face that is itself the composite<->leaf protocol is honest: the
    // face's whole existence is that collaboration, and nothing outside it holds a tHF_Pair_CD.
    //! \brief The partner's half, named for the OPERATION rather than the data (V1.8).
    //!
    //! The pair contraction belongs to the BASIS -- the caller ends up handing (D_i, bs_i, D_j, bs_j) to
    //! \c Orbital_HF_IBS::AccumulateDirectBoth -- so a partner's only job is to present ITS OWN block to
    //! that routine, given the caller's.  Expressed as "finish this contraction with your block", NOT as
    //! "give me your density matrix": \c IrrepCD deliberately has no \c GetDensityMatrix(), and CLAUDE.md
    //! cites that very class as the example of preferring a high-level operation to an exposed member.  An
    //! abstract block ACCESSOR would have smuggled the getter back in behind an interface.
    //!
    //! This is what retires V1.8's abstract->concrete `IrrepCD*` cast: the caller no longer needs the
    //! partner's TYPE, only its cooperation.
    virtual void CompleteDirectPair  (hmat_t<T>& Ji, hmat_t<T>& Jj, const hmat_t<T>& Di,
                                      const BasisSet::Orbital_HF_IBS<T>* bs_i) const=0;
    virtual void CompleteExchangePair(hmat_t<T>& Ki, hmat_t<T>& Kj, const hmat_t<T>& Di,
                                      const BasisSet::Orbital_HF_IBS<T>* bs_i) const=0;
    //! The partner's half of the roundoff-bound twins: \a absDi is the caller's |D_i|; this block presents its own |D_j|.
    virtual bool CompleteDirectBoundPair  (hmat_t<T>& Ji, hmat_t<T>& Jj, const hmat_t<T>& absDi,
                                           const BasisSet::Orbital_HF_IBS<T>* bs_i) const=0;
    virtual bool CompleteExchangeBoundPair(hmat_t<T>& Ki, hmat_t<T>& Kj, const hmat_t<T>& absDi,
                                           const BasisSet::Orbital_HF_IBS<T>* bs_i) const=0;
    //! The pullback twins of the pair protocol (GeometryOptimizationPlan §13.2): this block (D_i, bs_i) against \a other's,
    //! Σ D^i D^j ∂(ij|kl)/∂R (or the exchange tensor), finished by the partner exactly as the Complete*Pair methods finish a contraction.
    virtual rvec3vec_t DirectPullbackWith    (const tHF_Pair_CD<T>& other, const Structure* st) const=0;
    virtual rvec3vec_t ExchangePullbackWith  (const tHF_Pair_CD<T>& other, const Structure* st) const=0;
    virtual rvec3vec_t CompleteDirectPullback  (const hmat_t<T>& Di, const BasisSet::Orbital_HF_IBS<T>* bs_i, const Structure* st) const=0;
    virtual rvec3vec_t CompleteExchangePullback(const hmat_t<T>& Di, const BasisSet::Orbital_HF_IBS<T>* bs_i, const Structure* st) const=0;
};

//! Empty stand-ins: the periodic (dcmplx) path has no exact exchange, so it inherits nothing at all.
struct NoHF_System {};
struct NoHF_Pair   {};
//! The HF faces on the finite path (T=double), empty bases on the periodic path (T=dcmplx) -- the same
//! idiom as the periodic composite's conditional base.
// (No HF_SystemBase alias: the whole-system density carries its sweep in a CRTP mixin of its own --
// Blocked_HFSystem -- so the face is inherited there, real path only.)
template <class T> using HF_PairBase   = std::conditional_t<std::is_same_v<T,double>, tHF_Pair_CD<double>,   NoHF_Pair>;

//
//  These little interfaces allow us to invert a dependency with Hamiltonian Terms.
//  Templated on the matrix element type T (double for atoms/molecules; dcmplx for the
//  plane-wave lattice lineage where k-points make the blocks Hermitian-complex).  For T=double,
//  hmat_t<double> IS rsmat_t and tobs_t<double> IS robs_t, so the aliases below leave all existing
//  real code source- and binary-unchanged.
//
class ρ;                                   // forward (the DFT face the framework consumes)
template <class T> class tDM_CD;           // forward (the density-matrix face)

//! \brief THE IDENTITY of one density state (OOD V1.41, ruled 2026-10-27): it wraps \c Version() and is constructible
//! ONLY from a density, so a block query that carries one can LOOK UP what the refresh built for that density but cannot
//! compute from rho.  A null density (the iteration-0 core guess: no dynamic terms) has an identity too -- "no density".
//! It lives here, beside \c tDynamic_CC, because the block face takes it (V1.35, user ruling 2026-11-07).
class DensityID
{
public:
    explicit DensityID(const ρ* cd);
    bool operator==(const DensityID&) const=default;
    bool IsNone() const {return itsVersion==kNone;}
private:
    static constexpr size_t kNone=size_t(-1);
    size_t itsVersion;
};

template <class T> class tStatic_CC //Contract client for static Ham terms.
{
public:
    virtual ReadOnly<hmat_t<T>> GetMatrix(const tobs_t<T>*,const Spin&) const=0;
};

//! \brief ONE BLOCK of a density, as a whole-density derivative sees it (user ruling 2026-11-22 "yes", the k-fold of the forces and the
//! stress): the density block ITSELF behind a data-free face, never a bag of its parts (user 2026-12-19 on the old \c BlockDensity bag: "a
//! completely un-encapsulated version of Irrep_CD"; rulings "Yes let's try the PairWeights idea and remove BlockDensity", "Approve
//! PairWeights hubs"; V-BLOCK-DENSITY-SEAL).  It answers its irrep, the (orbital block, spin) pair, and BUILDS its PAIR WEIGHTS on the
//! block's parent pairs: D stays in the density.  CLIENTS: \c tStatic_PC::PullbackBlocks / \c tStatic_VC::VirialBlocks (the fold groups
//! by the block's basis, calls the term at the block and spin, and walks the weights), and the Pulay sum's W blocks, which implement it too.
template <class T> class tWeightedBlock
{
public:
    virtual ~tWeightedBlock() = default;
    //! WHY TWO GETS on this face (a Get on a hub face is scrutinised): every pullback evaluates the TERM's OWN integrals and their
    //! derivatives on the block's basis (overlap, kinetic, a lattice potential, a projector) at the weights, so the term must be handed the
    //! basis and the spin.  The density cannot do that walk for the term: the TERM owns the integrals and their derivatives, the DENSITY
    //! owns D and the fold.  So the block answers which (basis, spin) it is and builds its weights; D itself never leaves it.  No
    //! \c Irrep(): no client consumes one (it is the basis's \c GetIrrep(spin) if one ever does).
    //! WHO: the static term's Pullback/Virial (via the fold default, which also groups blocks by this basis's fold domain).  WHY: the term
    //! evaluates ITS OWN integral derivatives over this basis at my weights; I own D and the fold, not the integrals, so I cannot do it.
    virtual const tobs_t<T>* GetBasis() const=0;
    //! WHO: the same term call.  WHY: a spin-dependent term (+U's per-spin potential, a polarized XC sampler) picks its spin channel's
    //! operator from it; the operator is the term's, not mine, so I hand over the label and never apply the term myself.
    virtual const Spin&      GetSpin () const=0;
    //! My pair weights on my block's parent pairs (\c BasisSet::MakePairWeights through the block's fold record), BUILT per call: they hold a
    //! reference to my D, so they are valid while I am unchanged.  They expose NO D: a walk reads chunk \c Fill calls, and \c Lend gives a
    //! \c FoldBlockD only a ruled \c FoldBorrower opens (the whole-table helpers are family-internal: qchem.BasisSet.Internal.PairWeightTable).
    virtual std::unique_ptr<BasisSet::PairWeights> MakePairWeights() const=0;
};
//! \brief The blocks of ONE density for one derivative call: the blocks on the run's own scalar \a T and, in a complex (periodic) run, its
//! real TRIM blocks (the lineage's two block types; \c real is empty when \a T is double).  The density's own blocks, for the call.
template <class T> struct WeightedBlocks
{
    std::vector<const tWeightedBlock<T>*>      blocks;
    std::vector<const tWeightedBlock<double>*> real;
};

//! \brief The PULLBACK client of a static term: the force twin of \c tStatic_CC (doc/GeometryOptimizationPlan.md §13.2; the user's ruling
//! 2026-11-08: a derivative version beside a hub face's method).  For ONE irrep block (\a bs, \a s), the density entering through its
//! PAIR WEIGHTS \a w on the block's parent pairs (user rulings 2026-12-19, V-BLOCK-DENSITY-SEAL; a pair walk reads them, a term whose
//! derivative is not a pair walk borrows the sealed D, \c BasisSet::FoldBorrower): Σ_ij Re(D_ij* ∂M_ij/∂R_A) per atom of \a st, where M is
//! the term's matrix: what \c tDM_CD::DM_Pullback sums over the blocks, exactly as \c DM_Contract sums the energy.
template <class T> class tStatic_PC
{
public:
    virtual ~tStatic_PC() = default;
    virtual rvec3vec_t Pullback(const tobs_t<T>* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const=0;
    //! \brief THE WHOLE DENSITY'S PULLBACK (user ruling 2026-11-22 "yes"): the sum of \c Pullback over \a b's blocks, asked ONCE by a
    //! composite density instead of block by block.  The DEFAULT FOLDS (V-BLOCK-DENSITY-SEAL step 2, user rulings 2026-12-19): the blocks
    //! whose bases share one \c BasisSet::IrrepFold domain (one parent basis: a lattice basis's k blocks and real TRIM blocks, a molecule's
    //! SALC blocks; every spin) are ONE call, at the sum of their pair weights (\c BasisSet::SummedPairWeights; a pair walk is linear in
    //! its weights), asked of a member block (\c Spin::None when the members' spins differ); every other block alone.  So a term whose
    //! derivative is NOT a pair walk at the weights, or depends on the spin, OVERRIDES it (a borrower: \c PullbackEachBlock).  Implemented
    //! in Imp/ChargeDensity.C for T = double, dcmplx.
    virtual rvec3vec_t PullbackBlocks(const WeightedBlocks<T>& b, const Structure* st) const;
};

//! \brief The VIRIAL client of a static term, beside \c tStatic_PC (doc/Records/CellHalf_Design.md §5; user ruling §6.2, 2026-11-10: "the
//! derivative version beside").  For ONE irrep block and its density's pair weights \a w: V_ab = ∂ Re Tr(D† M)/∂ε_ab at fixed D and
//! fractional k, the channel-A image virial Σ_X (∂E/∂X_a) X_b, with the pullback's sign.  What \c tDM_CD::DM_Virial sums over the blocks.
template <class T> class tStatic_VC
{
public:
    virtual ~tStatic_VC() = default;
    virtual rmat3d_t Virial(const tobs_t<T>* bs, const Spin& s, const BasisSet::PairWeights& w, const Structure* st) const=0;
    //! \brief THE WHOLE DENSITY'S VIRIAL, the twin of \c tStatic_PC::PullbackBlocks (user ruling 2026-11-22 "yes"): the sum of \c Virial
    //! over \a b's blocks; the DEFAULT folds as that one does.
    virtual rmat3d_t VirialBlocks(const WeightedBlocks<T>& b, const Structure* st) const;
};

template <class T> class tDynamic_CC //Contract client for dynamic (CD dependent) Ham terms.
{
public:
    //! \brief The ENERGY matrix of a density-dependent term: the block whose D-contraction IS this term's
    //! energy contribution, \f$E=\mathrm{Tr}(D\,B)\f$.  \a cd is the density defining the term (the DFT-only
    //! face -- a fit has no matrix); the basis/spin identify which irrep block the caller wants.
    //!
    //! DELIBERATELY NOT SPELLED \c GetMatrix.  For nearly every term the energy matrix IS the Fock block
    //! (\f$E=D\cdot V\f$), and \c tDynamic_HT's default forwards to it.  The xc family is the exception --
    //! \f$v_{xc}=\delta E_{xc}/\delta\rho=\epsilon_{xc}+\rho\,\partial\epsilon_{xc}/\partial\rho\f$, so
    //! \f$\int v_{xc}\rho\neq\int\epsilon_{xc}\rho=E_{xc}\f$ (Slater exchange: a factor 4/3) -- and it
    //! overrides this with the ENERGY-DENSITY block \f$\langle i|\tilde\epsilon_{xc}|j\rangle\f$.  While the
    //! two faces shared the \c GetMatrix spelling a term could only ever offer ONE of the two matrices, which
    //! is why the xc terms had to hang a second \c tDynamic_CC object (an "eps adapter") off the side purely
    //! to carry the other one.  Distinct names dissolve that collision (V1.3).
    virtual ReadOnly<hmat_t<T>> GetEMatrix(const tobs_t<T>*,const Spin&,DensityID) const=0;
    //! This irrep's POTENTIAL block (V) for basis \a bs / spin \a s, for the density \a id names -- what the Fock/KS assembly
    //! adds up.  A READ of what the term's refresh built for that density (V1.41): the block cannot compute from rho, and a
    //! block of the other scalar (a real TRIM block of a complex run) is the \c tDynamic_CC<double> face of the same term
    //! (V1.35: the mixed corner is not a type).
    virtual ReadOnly<hmat_t<T>> GetMatrix(const tobs_t<T>*,const Spin&,DensityID) const=0;
};

//====================================================================================================
//  REAL-BLOCK CONTRACT CLIENTS (doc/RealComplexPlan.md Step 3c-2b).  A real TRIM block inside a COMPLEX run
//  energy-contracts against the run's terms.  Both cases are the ordinary real faces: a static term's real-block
//  capability IS a tStatic_CC<double>, and since the block face takes a DensityID instead of the run's density
//  (V1.35, 2026-11-07) a dynamic term's IS a tDynamic_CC<double>.  (The run-typed Dynamic_CC_RealBlock it replaced is gone.)
//! \brief The capability of a REAL block density living inside a COMPLEX run: energy-contract this
//! block's (real) D against the term's real block face, for the RUN's density \a id.  Carried by the real periodic leaf
//! alone (PeriodicIrrepCD<double>); the composite's cross-scalar contract arm cross-casts to it.
class RealBlockEnergy_CD
{
public:
    virtual ~RealBlockEnergy_CD() {};
    virtual double DM_ContractE(const tDynamic_CC<double>*, DensityID) const=0;
};

// Naming convention (mirrors rsmat_t/chmat_t in Common/Types.C): r* = <double>, c* = <dcmplx>.
using rStatic_CC  = tStatic_CC<double>;   using cStatic_CC  = tStatic_CC<dcmplx>;
using rDynamic_CC = tDynamic_CC<double>;  using cDynamic_CC = tDynamic_CC<dcmplx>;

//----------------------------------------------------------------------------------
//
//  Charge density has a simple mandate:
//    1) Provide numerical evluation of ro(r).
//    2) Calculate the Coulomb self energy = sum ni <i(1)|Ro(2)/r12|i(1)> = sum Dab <a(1)|Ro(2)/r12|b(1)>
//    3) Calculate Vcoul(0) = <Ro(r)/r>.
//    4) Calculate the overlap   integrals  < ro(1)| b(1) > for some basis set b.
//    5) Calculate the repulsion integrals  < ro(1)/r12 | b(2) > for some basis set b.
//    6) Calculate the orbital repulsion integrals  < i(1) | ro(2)/r12 | j(1) > for orbitals i,j.
//    7) calculate the self repulsion = 1/2 <ro(1)|1/r12|ro(2)>
//
//  Base charge-density interface: everything that does NOT need a density matrix -- evaluate ro(r)
//  (ScalarFunction), the total charge, a transient freshness serial, and uniform scaling.  A
//  fitted/analytic density (e.g. the SAD seed, NumericCD) IS-A ρ but NOT a tDM_CD.
//  The DFT Fock build consumes densities through THIS face; the HF terms cross-cast to tDM_CD.
//
//! \brief A CHARGE DENSITY, whatever scalar type its orbitals carry: rho(r) and its gradient, the total charge, the projection,
//! the freshness serial and the lineage.  NON-TEMPLATE (user 2026-12-10, "Historical artifact, got it": none of these members
//! uses T, so the split by T carried no design reason), so a client that only draws or integrates rho -- the GUI, the binding,
//! \c Calculation's \c ProofDensity -- holds a real and a Bloch density alike.  What DOES depend on T stays on the template
//! faces below: \c tMixableDensity<T> (Axpy/Dot must never mix a real and a complex density) and \c tDM_CD<T>.
//! Named \c ρ (the user, 2026-12-10: "How about ChargeDensity::ρ"): a class \c ChargeDensity would shadow its own namespace.
class ρ
: public virtual DifferentiableFunction<double>
{
public:
    virtual double GetTotalCharge() const=0;       // <ro>
    virtual void   ReScale(double factor)     =0;  // Ro *= factor

    //! \brief THE DENSITY'S ONE PROJECTION OPERATION (V-ONE-OF-N 3a, user rulings 2026-11-08,
    //! doc/Records/VOneOfN_D2Design.md §2): \f$\langle c|\rho\rangle\f$ for every function \f$c\f$ of \a p's basis.
    //! A density with a matrix contracts its own D into \a p's per-block forward; one without projects its FIELD.  No fit
    //! concept is named: what \a p's basis is, and what the caller then solves, are the caller's.  One overload per fit
    //! lineage (\c PairProjector's two specializations).
    //!
    //! ★ IT HAS A DEFAULT, AND IT IS LIVE (not the dead field default of 2026-08-25): a density with NO matrix -- a seed, a
    //! mixed field, a numeric atom sum -- is exactly a \c ScalarFunction, and handing it to \c ProjectField is its honest
    //! answer.  The DM densities override the lineage they carry a matrix for.
    virtual Projections Project(const BasisSet::PairProjector<double>& p) const {return p.ProjectField(*this);}
    virtual Projections Project(const BasisSet::PairProjector<dcmplx>& p) const {return p.ProjectField(*this);}

    //  rho at MANY points is INHERITED, not re-declared: ScalarFunction<double>::operator()(rvec3vec_t)
    //  already IS that function (same signature after alias expansion), with the same pointwise-loop
    //  default.  A density that can vectorize the batch overrides THAT (FourierMixCD's factorized phase
    //  tables); the DM densities have the richer, table-driven ProjectOnto instead.  The mesh-XC
    //  quadrature engine's entry for non-DM densities.  (There WAS a duplicate `EvalBatch` spelling here,
    //  and it had forked: FourierMixCD overrode only EvalBatch, so any caller reaching a density through
    //  the neutral ScalarFunction batch face would have silently taken the per-G std::exp loop instead.
    //  Every such caller happened to spell it EvalBatch -- the fast path was correct by luck of spelling.
    //  R1.5.)

    //! Monotonic logical-clock serial: distinct (or mutated) densities have distinct serials, so a cache
    //! can ask "is this a *different* density than the one I hold?".  TRANSIENT runtime identity (like a
    //! pointer) -- not part of the persisted value, never serialize it.  (Concrete densities stamp this
    //! from the ONE program-wide counter, \c NextDensityVersion, so a real and a complex density never share a serial; a
    //! composite forwards to a child.)
    virtual size_t Version() const=0;

    //! Layer-2 SCF-lineage check: am I the live head of my lineage, or a superseded density?  (See Lineage.)
    //! The default is "yes" -- a density that never joined a lineage (a seed, a one-off fit) is never a stale
    //! working density, so it is trivially active.  The top-level SCF working densities override this via
    //! LineageTracked.  Consumers (the Hamiltonian) assert this before building a Fock from the density.
    virtual bool isActive() const {return true;}
    //! Become the current head of \a l (called by the SCFIterator on each new working density).  No-op for
    //! untracked densities.
    virtual void JoinLineage(const LineagePtr&) {}
    //! \brief PIN 28's QUESTION (user ruling 2026-11-15): is this density \f$\rho[D]\f$ of a density matrix and nothing else -- no fitted,
    //! mixed, seeded or numeric component?  FAIL CLOSED: the default is false, so \c SeedCD / \c PolarizedSeedCD, \c NumericCD,
    //! \c FourierMixCD, \c PolarizedMixCD, and any density added later that does not override it, count as fitted.  \c IrrepCD_Core<T> is the
    //! ONE override (true, "D is only in one place"); \c tBlocked_CD<T> forwards to its irreps and THROWS if they disagree.  A mixer that can
    //! REACH a D (\c tDM_Sourced_CD) still answers false: reaching D is not being D.
    //! Client: the XC term at its \f$V_{xc}\f$ build, so the SCF's \c RequirePin28 throws past the seed on a density that is not \f$\rho[D]\f$.
    virtual bool HasNoFitComponent() const {return false;}
};

inline DensityID::DensityID(const ρ* cd) : itsVersion(cd ? cd->Version() : kNone) {}

//! Mixin that makes a versioned density track its SCF lineage head (see Lineage).  Mixed into the top-level
//! density the SCFIterator hands the Hamiltonian (tBlocked_CD).  A tracked density starts
//! with NO lineage (isActive() still true); JoinLineage makes it the head; MixIn/ReScale call AdvanceHead so
//! the mutated density stays the head (its Version() moved, so the head must move with it).
//! Non-template (V-RHO-UNTEMPLATE): it tracks \c ρ's serial, which no T touches.
class LineageTracked : public virtual ρ
{
    LineagePtr itsLineage;   //!< null until this density joins an SCF lineage
protected:
    void AdvanceHead() {if(itsLineage) itsLineage->MakeHead(this->Version());}   //!< after an in-place mutation
public:
    virtual bool isActive() const override {return !itsLineage || this->Version()==itsLineage->Head();}
    virtual void JoinLineage(const LineagePtr& l) override {itsLineage=l; l->MakeHead(this->Version());}
};

// RETIRED 2026-11-08 (V-ONE-OF-N 3c): tProjectable_CD and its ProjectOnto(Fitting::ScalarProjector).  Every density answers the
// one hub method, ρ::Project(BasisSet::PairProjector<T>), and a transition density keeps its own ProjectOnto
// (TransitionProjector) on its own face.

//! \brief A charge density that can be MIXED IN PLACE -- the whole of what an SCF density mixer needs of
//! its subject, and nothing else.
//!
//! ISP (user, 2026-08-08).  \c LinearMixer uses exactly \c GetChangeFrom, \c MixIn and \c GetTotalCharge,
//! yet it used to take a \c tDM_CD -- dragging in \c DM_Contract, \c DM_ContractBlocks, \c ProjectOnto
//! and the four HF J/K accumulators, none of which mixing has any business knowing about.  This is the
//! sibling of the \c GField subject on the G-space side (\c GSpaceMixer): each mixer family now names the
//! narrowest subject that supports its arithmetic.
//!
//! NB the two operations are BINARY, so they dispatch on both operands -- which C++ cannot do (single
//! dispatch only; the classic binary-method problem).  Every implementation therefore opens with a
//! same-kind \c dynamic_cast of \a other.  That is NOT a cost of this narrowing: the casts were already
//! there and are unavoidable (IrrepCD needs the other IrrepCD's MATRIX), and abstract-base to
//! abstract-base is exactly the cast this project sanctions.  A double-dispatch seam would remove them;
//! parked as not worth the second virtual hop today.
template <class T> class tMixableDensity
: public virtual ρ
{
public:
    //! \brief this += c*that -- the ONE binary mutation (2026-10-26): with \c ReScale (this *= f) it spans every linear
    //! combination a mixer forms, the convex \c MixIn below and a Pulay extrapolation \f$\sum_i c_i D_i\f$ with negative
    //! coefficients alike.  \a that must be the same representation (same blocks, same basis).  c = 0 is a no-op: no
    //! version bump, so caches keyed on \c Version() stay valid.
    virtual void   Axpy         (double c, const tMixableDensity<T>&)   =0;
    //! \brief this = (1-c)*this + c*that, as \c ReScale(1-c) then \c Axpy(c).  NOT bit-identical to the one-expression
    //! \f$D(1-c)+D'c\f$ it replaced: clang's default -ffp-contract=on fuses that into an FMA (one rounding fewer).  Measured
    //! 2026-10-26: every energy within 1e-10, three iteration counts moved by 3 (GPW_SiBox x2, GPW_Al).  c = 0 (a linear mixer
    //! at relax 1, the molecular default) is a no-op with no version bump.
    //! \brief A fresh, UNTRACKED copy (no lineage, its own version serial) -- the history a D-space Pulay keeps of its
    //! D_in / D_out (the working density is mixed in place, so the history must own copies).  By value: \c Make.
    virtual std::unique_ptr<tMixableDensity<T>> MakeCopy() const =0;
    //! \brief \f$\mathrm{Re}\sum_{\rm blocks}\mathrm{Tr}(A^\dagger B)\f$ (Frobenius, as \c GetChangeFrom) -- the D-space
    //! Pulay's residual inner product.  It sets only the DIIS weights, never the fixed point (R = 0 <=> D_out = D_in).
    virtual double Dot          (const tMixableDensity<T>&) const =0;
    void           MixIn        (const tMixableDensity<T>& that, double c)
    {
        if (c==0.0) return;
        this->ReScale(1.0-c);
        this->Axpy(c, that);
    }
    //! \brief \f$\lVert D-D'\rVert_F\f$ per block, SUMMED over blocks by a composite (the historic Δρ; the
    //! loop divides it by the electron count).  ⚠ Not a max-abs, whatever older comments said.
    virtual double GetChangeFrom(const tMixableDensity<T>&       ) const=0;  //!< convergence check
    //! \brief \f$\max_{ij}|D_{ij}-D'_{ij}|\f$ over every block and spin, un-normalised: CP2K's \c EPS_SCF
    //! measure (\c qs_scf_loop_utils.F, \c self_consistency_check on successive AO density matrices).  The
    //! criterion a run selects with \c SCFParams::Δρmeasure when its iteration count is to be compared with a
    //! CP2K deck's (2026-09-20).
    virtual double GetMaxChangeFrom(const tMixableDensity<T>&    ) const=0;
};

//  A charge density represented BY A DENSITY MATRIX: adds the matrix-only capabilities -- operator
//  contraction (DM_Contract) and the Hartree-Fock J/K accumulators.  Mixing is NOT here: it needs no
//  matrix, so it lives one level up on tMixableDensity (ISP).  Densities with no matrix (fits) are
//  a plain ρ instead.
//
template <class T> class tDM_CD
: public virtual tMixableDensity<T>
{
public:
    virtual double DM_Contract(const tStatic_CC<T>*) const=0; //Amounts to Integral(ro*V*d3r);
    virtual double DM_Contract(const tDynamic_CC<T>*,const tDM_CD<T>*) const=0; //Integral(ro*V(ro)*d3r);
    //! d/dR (§13.2; beside DM_Contract): Σ over this density's blocks of the client's per-block pullback, Σ_ij Re(D_ij* ∂M_ij/∂R_A) per atom
    //! of \a st.  For an energy E = Tr(D M) at fixed D this IS ∂E/∂R; for the energy-weighted density W and the overlap it is the
    //! Pulay sum Tr(W ∂S/∂R).
    virtual rvec3vec_t DM_Pullback(const tStatic_PC<T>*, const Structure* st) const=0;
    //! d/dε beside it (CellHalf_Design §5; user ruling §6.2): Σ over this density's blocks of the client's per-block virial.  For E = Tr(D M)
    //! at fixed D this IS ∂E/∂ε (channel A); for W and the overlap it is the Pulay term's.
    virtual rmat3d_t DM_Virial(const tStatic_VC<T>*, const Structure* st) const=0;
    //! Energy contraction of THIS density against per-irrep Fock blocks (keyed by each block's spatial
    //! \c Irrep, i.e. \c GetIrrep(Spin::None); user ruling 2026-11-12; a \c tBlockedMatrix of \c ReadOnly shares since
    //! V-BLOCKED-MATRIX step B, user 2026-12-12, so the HF term hands over its cached blocks with no copy):
    //! \f$\sum_i \mathrm{sum}(D_i \odot B_i^\mathsf{T}) = \mathrm{Tr}(D\,B)\f$.  The whole-system DUAL of
    //! AccumulateDirectAll -- lets a whole-system term (HF Coulomb/exchange) take its energy from its own
    //! cached blocks WITHOUT a per-irrep GetMatrix round-trip through DM_Contract.  Every density
    //! implements it, including the periodic path (PW_Hartree contracts its long-range blocks here).
    virtual double DM_ContractBlocks(const tBlockedMatrix<T>&) const=0;

    // The exact-exchange (HF) accumulators are NOT here any more -- see tHF_System_CD / tHF_Pair_CD
    // below (V1.6).  They were four asserting defaults on this general face, which every concrete family
    // relied on for exactly two of the four, and which the dcmplx instantiation overrode with four more
    // asserts saying "HF does not apply to me".  Two costs: the void assert-only bodies are silent NO-OPS
    // under -DNDEBUG, so a bare leaf reaching Vee::AccumulateAll yielded a ZEROED J and a silently wrong
    // Fock in the build we actually ship; and every future density kind had to re-declare the same denials.

    //! \brief The WHOLE-SYSTEM Fock route for THIS block's basis, or null if it has none (V1.31).
    //!
    //! A capability PROBE (R2.4): the caller branches on presence, ONCE, at
    //! the top of the sweep.  Non-null means the basis builds one Fock from the total AO density and slices
    //! it per irrep, so the canonical-PAIR loop above is the wrong shape for it -- a SALC basis has no
    //! per-irrep-pair ERI4 blocks at all (R1.7), and driving the pair loop made it rebuild the same
    //! whole-AO Fock ~N times.  Null (every ERI4 basis) means the pair loop applies, unchanged.
    virtual const BasisSet::WholeSystemFock_IBS<T>* WholeSystemFock() const {return nullptr;}
    //! Fold THIS block's density into the whole-system (AO) total.  Only meaningful on a leaf whose basis
    //! answered \c WholeSystemFock(); the composite calls it once per leaf before the single build.
    virtual void AddAODensity(hmat_t<T>& Dao) const
    { assert(false && "AddAODensity: only a leaf (irrep) density carries a block density matrix"); }

    //! \brief THIS DENSITY MOVES ITSELF onto \a moved -- the SAME recipe's basis at moved atoms -- by \a rule, IN PLACE (user 2026-12-18:
    //! "1. yes, MoveOnto"; "why copy construct at all? ... just reused the old instance").  Each block finds ITS irrep's block in \a moved
    //! (by its spatial irrep, at its own scalar: a real TRIM block in a complex run finds its real block) and that block's overlap, a share
    //! of the basis's one cached S; \c CarryRule::AO keeps D, \c CarryRule::Lowdin takes it through \c LowdinFrame.  Afterwards the
    //! density reads only \a moved (the old basis may go) and has a NEW \c Version(), so every term rebuilds in \c RefreshForDensity.
    //! ALL OR NOTHING: REFUSED, with the density untouched, when a block's irrep has no block of its scalar in \a moved (a symmetry-
    //! changing move; the caller starts fresh).  A block of the right irrep but another size THROWS (the same recipe at moved atoms
    //! never resizes a block: a broken invariant, as the saved-state carry has it).  Ok = the number of blocks moved.  The geometry step (the Born-Oppenheimer
    //! driver) is the caller; a file restart has no old density and keeps its saved-state path.
    //! TWO overloads, one per basis scalar, as \c ρ::Project has: the scalar-free \c BasisSet face walks no typed blocks, and a block
    //! never casts to find its own.
    virtual Outcome<size_t,MoveRefusal> MoveOnto(const BasisSet::Real_BS&    moved, CarryRule rule)=0;
    virtual Outcome<size_t,MoveRefusal> MoveOnto(const BasisSet::Complex_BS& moved, CarryRule rule)=0;

    //! \brief THIS DENSITY SAVES ITS OWN BLOCK (user 2026-12-14: "don't try pry the D/W out of the CD"; hub change ruled 2026-12-23,
    //! doc/StateSinkDesign.md §4): the block labelled \a irrep (spatial ⊗ spin) writes its dataset "D" into \a block, one level in, at
    //! the BLOCK's own scalar.  What is written is \f$D=\sum_i f_i c_i c_i^\dagger\f$ WITHOUT the block's Brillouin-zone weight
    //! (\c Symmetry::GetWeight, which a held block carries): the saved file's convention, for which the restore multiplies it back.
    //! THROWS when this density holds no such block (the caller walks the run's own blocks: a broken invariant).
    virtual void SaveBlock(const Irrep& irrep, StateSink& block) const=0;
};

using rDM_CD = tDM_CD<double>;
using cDM_CD = tDM_CD<dcmplx>;


//---------------------------------------------------------------------------------------
//
//  Capability face: a COLLINEAR SPIN-RESOLVED density -- one that can hand out its \f$m_s=\pm\tfrac12\f$
//  channels.  THE ONE WAY TO REACH A CHANNEL (V1.37): there is no polarized CONTAINER type any more.
//  Pol/UnPol is the IMPOSED SPIN SUBGROUP (qchem::SpinGroup), not a property of a density; every SCF
//  density is ONE composite over full Irreps (spatial ⊗ Spin), and a channel is a VIEW of it -- the
//  blocks whose irrep carries that ms.  The matrix-free densities that resolve spin (the spin-SAD seed,
//  the ρ̃-mixed pair) answer the same face with their own channel objects.
//
//  Consumers ask for what they need of the channel through ITS faces: a spin-native XC engine reads it
//  as a plain ρ (the batched op()), the molecular exchange/correlation terms cross-cast it
//  to tDM_CD for the energy contraction, the periodic mixer to FourierDensity -- abstract->abstract,
//  the sanctioned kind, and capabilities live only on the objects that have them (a seed channel has
//  no D, and cannot be asked for one).
//
//
//  Non-template (V-RHO-UNTEMPLATE): a channel is a ρ, whatever T its blocks carry, so the face carries no T.
//
class SpinResolved_CD
{
public:
    virtual ~SpinResolved_CD() {}
    //! \brief The \a s channel (Up/Down only, never None).  A capability PROBE in the R2.4 sense: NULL
    //! when this density does not resolve that spin -- a composite built under imposed SU(2) (every block
    //! Spin::None) -- so a spin-native consumer can take its spin-agnostic branch (ρ↑=ρ↓=ρ/2, the exact
    //! collapse) without a container-type test.  Non-owning: the channel lives as long as this density.
    virtual const ρ* GetChannel(const Spin&) const=0;
    //! \f$\langle\uparrow\rangle-\langle\downarrow\rangle\f$, the collinear net moment; 0 when spin is not resolved.
    virtual double GetTotalSpin() const
    {
        const ρ* u=GetChannel(Spin::Up);
        const ρ* d=GetChannel(Spin::Down);
        return (u && d) ? u->GetTotalCharge()-d->GetTotalCharge() : 0.0;
    }
};


//! \brief The \a s channel of \a cd, or null when \a cd is not spin-resolved / does not resolve \a s.
//! The one spelling of "ask a density for a channel" -- no consumer names a container type to reach one.
//! \c Spin::None names the FOLDED DOUBLET -- the whole density -- so it answers \a cd itself: a consumer
//! walking \c SpinIrrepsOf(cd) reaches every block of any density through this one call.
inline const ρ* ChannelOf(const ρ* cd, const Spin& s)
{
    if (s==Spin::None) return cd;
    const SpinResolved_CD* sr=dynamic_cast<const SpinResolved_CD*>(cd);
    return sr ? sr->GetChannel(s) : nullptr;
}
//! \brief The spin irreps \a cd RESOLVES: {Up, Down} when it answers channels, else {None} -- the folded
//! doublet, i.e. a density built under imposed SU(2) or a spin-agnostic seed.  A term that must touch every
//! block of a density exactly once (an energy) walks this list and asks \c ChannelOf for each.
inline std::vector<Spin> SpinIrrepsOf(const ρ* cd)
{
    return (ChannelOf(cd,Spin::Up) && ChannelOf(cd,Spin::Down)) ? std::vector<Spin>{Spin::Up, Spin::Down}
                                                                : std::vector<Spin>{Spin::None};
}
//! Same, for a consumer that needs the channel's MATRIX face (the molecular exchange/correlation terms'
//! energy contraction, the mixer's DM-source split): null when there is no such channel, or it carries
//! no D (a matrix-free seed channel).  \a T is the caller's: the matrix face it will contract (not deducible from \a cd).
template <class T> const tDM_CD<T>* DM_ChannelOf(const ρ* cd, const Spin& s)
{
    return dynamic_cast<const tDM_CD<T>*>(ChannelOf(cd,s));
}

//---------------------------------------------------------------------------------------
//
//  Capability face: a FIELD-backed density that RETAINS THE DENSITY MATRIX IT WAS BUILT FROM.
//
//  WHY IT EXISTS.  Under ρ̃-mixing (Kerker/Pulay) the density driving the Fock build is a G-space FIELD
//  with no D, so a consumer that wants ρ(r) must inverse-transform a TRUNCATED Fourier series at every
//  point.  For the Hartree term that is exactly right -- Poisson is LINEAR and diagonal in G, so the
//  preconditioned field is the object the operator wants.  For XC it is wrong twice over, and both were
//  MEASURED on the MnO benchmark (2026-08-21):
//    * COST: the direct summation is O(npts x nG) with no BLAS -- 5.19 s per sampling, 51% of the whole
//      run -- against 0.042 s for the same rho through the (factored) DM GEMM.
//    * ACCURACY: a truncated series RINGS, and it rings NEGATIVE where the true density is sharpest, at
//      the nuclear cusps the atom-centred mesh exists to integrate.  8.5-18% of mesh points came back
//      with rho<0, min rho ~ -0.14 -- and the functionals guard `if (rho>0)`, so every one of those
//      points contributes ZERO to v_xc and E_xc with no diagnostic.  rho = ||L^dag Phi||^2 cannot.
//  Hartree and XC therefore want DIFFERENT REPRESENTATIONS OF THE SAME DENSITY, and this face is how the
//  second one stays reachable: the mixer retains the DM-backed density it built the field from, and a
//  quadrature consumer cross-casts for it.  At the fixed point the two agree, so this changes the SCF
//  TRAJECTORY, not the answer.
//
//  SHARED ownership, deliberately: the retained density must outlive the Mix() call that produced it (XC
//  samples it later in the iteration), which is exactly the case tDensityMixer's plain-reference subject
//  does NOT cover.  A raw back-pointer here would be valid only between mixes and its failure mode --
//  a stale D silently producing a wrong V_xc -- is invisible in Release.
//
template <class T> class tDM_Sourced_CD
{
public:
    virtual ~tDM_Sourced_CD() {}
    //! The DM-backed density this field was built from; null when none has been deposited (iteration 0,
    //! or a mixer that does not track one) -- callers fall back to the field's own \c operator().
    virtual std::shared_ptr<const tDM_CD<T>> DMSource() const=0;

    //! \brief THE EFFECTIVE MIXING FRACTION this field actually applied -- the FRACTION OF THE UPDATE that
    //! survived the preconditioner, \f$\alpha_{\rm eff}=\lVert\tilde\rho_{mix}-\tilde\rho_{in}\rVert_2 /
    //! \lVert\tilde\rho_{out}-\tilde\rho_{in}\rVert_2\f$.
    //!
    //! WHY IT BELONGS ON THIS FACE.  A consumer that reaches around the field to \c DMSource() gets the
    //! UNDAMPED output density, so it has stepped outside the mixing the rest of the SCF is subject to.
    //! Feeding XC that raw while Hartree keeps the preconditioned field is a HALF-DAMPED map, and it
    //! measurably wrecks convergence (NaF DIIS 34 -> 100+ iterations, 2026-08-21).  So the two pieces are
    //! wanted TOGETHER, always: the exact density, and how much of it to take.
    //!
    //! MEASURED, NOT MODELLED.  Being a ratio of norms of objects the mixer already holds, it needs no
    //! knowledge of WHICH preconditioner ran: for Kerker it evaluates to
    //! \f$\alpha\sqrt{\sum f^2|\delta\tilde\rho|^2/\sum|\delta\tilde\rho|^2}\f$ (α times the
    //! residual-power-weighted RMS of the filter, so it rises toward α as the residual moves to high G);
    //! for a plain linear mix it is exactly α; and for a Pulay step it may EXCEED 1, which is honest --
    //! extrapolation overshoots on purpose.
    //!
    //! \return 0 when nothing has been mixed yet (iteration 0) -- callers should treat that as "no damping
    //! information", not as "damp to zero".
    virtual double EffectiveAlpha() const=0;

    //! \brief \f$\tilde\rho_{mix}-\tilde\rho[D]\f$ AS A FIELD -- the band-limited half of the CUSP-DEFICIT
    //! XC feed (doc/OpenWork.md N4).  Null when none was built (seed, or a mixer that does not form one).
    //!
    //! WHY THIS EXISTS, AND WHY IT BEATS \c EffectiveAlpha.  Taking \c DMSource() and damping it by
    //! \f$\alpha_{\rm eff}\f$ REPLACES the mixed density wholesale, which forces a damping choice -- and a
    //! flat scalar cannot reproduce Kerker's \f$f(G)\f$ SHAPE.  Measured 2026-08-25: that destroys Kerker's
    //! mode selectivity (on MnO it leaves the AFM mode at \f$|G|=1.24\f$ almost untouched while un-damping
    //! the CHARGE mode at \f$|G|=0.65\f$ by 2.4x), the charge channel runs away (Eee 13.5 -> 29.0 Ha) and the
    //! magnetic basin is lost (-61.403 -> -45.529).
    //!
    //! The correction form has no such freedom:
    //! \f[ \rho_{XC}=\rho[D]_{exact}+\mathrm{IFT}\big[\tilde\rho_{mix}-\tilde\rho[D]\big] \f]
    //! Its BAND-LIMITED content is IDENTICALLY \f$\rho_{mix}\f$ -- the array Hartree itself uses -- so
    //! \f$f(G)\f$ reaches XC unmodified and the selectivity is preserved BY CONSTRUCTION; what is added is
    //! only the cusp content no \f${G}\f$ ball can represent.  There is no \f$\alpha_{\rm eff}\f$ to choose.
    //!
    //! COST: one sampling sweep of THIS field plus the \f$\rho[D]\f$ GEMM -- i.e. today's cost, not double.
    //! Forming the difference in G-space first is what collapses the two sweeps the naive form would need.
    //! And since \f$\tilde\rho_{mix}-\tilde\rho[D]=(\alpha f(G)-1)\,\tilde\delta\f$ is proportional to the SCF
    //! RESIDUAL, it vanishes at convergence: the fixed point is the EXACT-density one.
    virtual std::shared_ptr<const ρ> XCCorrection() const=0;
};

using rDM_Sourced_CD = tDM_Sourced_CD<double>;
using cDM_Sourced_CD = tDM_Sourced_CD<dcmplx>;

//! \brief The WRITE side of \c tDM_Sourced_CD: a field-backed density that can be TOLD which DM-backed
//! density it was mixed from.  Seated by the SCF LOOP DRIVER on the mixer's Fock density right after each
//! mix -- the one actor that holds both the fresh \f$D\f$ and the field built from it.
//!
//! V1.18: this used to be a method on the MIXER face, which made every G-space mixer a courier for a
//! quadrature consumer's stash (stash, replay onto each freshly allocated mix, split per channel...) --
//! none of it ρ-mixing.  The density that carries the source is the right place to be told about it.
//! \c const because the source is PROVENANCE ("the \f$D\f$ that produced ρ_out"), not a change to the
//! field's values: seating it alters no number the density answers, only what \c DMSource() reports.
template <class T> class tDM_SourceSink
{
public:
    virtual ~tDM_SourceSink() {}
    virtual void SetDMSource(std::shared_ptr<const tDM_CD<T>>) const = 0;
};

using rDM_SourceSink = tDM_SourceSink<double>;
using cDM_SourceSink = tDM_SourceSink<dcmplx>;

//! The magnetization ρ↑−ρ↓ as a real ScalarFunction (any T -- ρ_σ(r) is real for both lineages).
template <class T> class tSpinDensity : public virtual DifferentiableFunction<double>
{
public:
    //! TAKES OWNERSHIP of both channels (V1.25).  The old form held raw pointers AND deleted them in a
    //! hand-written dtor while declaring no copy ctor or assignment -- so copying it was a double-delete.
    //! It was safe only because its one caller happened to hand it two freshly-built densities.
    tSpinDensity(std::unique_ptr<tDM_CD<T>> up, std::unique_ptr<tDM_CD<T>> down);
    virtual double operator()(const rvec3_t&) const override;
    //! m at many points in one call: each channel's own batch evaluation (threaded over the points), then up − down.  The value at
    //! each point is the pointwise one (gate: UTCalculation CalculationFacade.APolarizedSpinDensityInOneBatchIsItsPointwiseValues).
    //! Added for the GUI's field sampling (user ruling 2026-12-02: "tSpinDensity yes please add the override.").
    virtual rvec_t   operator()(const rvec3vec_t&) const override;
    virtual rvec3_t  Gradient  (const rvec3_t&) const override; // No UT coverage
private:
    std::unique_ptr<tDM_CD<T>> itsSpinUpCD;
    std::unique_ptr<tDM_CD<T>> itsSpinDownCD;
};

using SpinDensity = tSpinDensity<double>;

} //namespace