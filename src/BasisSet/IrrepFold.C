// File: BasisSet/IrrepFold.C  The IRREP FOLD: irrep blocks of one parent basis share one real-space pass of a derivative that is linear in D.
//
// D-KFOLDABLE-CAST (user rulings 2026-12-04: "(a) F, the lattice-only face (recommended)", and the question "If we think k folding as
// really irrep folding, does the concept of irrep folding apply to molecules?  COnnection with SALC?").  A Bloch block is its parent cell
// functions times the phases e^{ik.R} (the irreps of the translation group); a SALC block is its parent atom-centred functions times the
// projection coefficients O_Γ of a point-group irrep.  The point-set pullback is LINEAR in D, so the blocks of one parent can be folded
// into the parent's own density and walked ONCE: D(R_n) = Σ_k D_k e^{-ik.R_n} for Bloch, D_AO = Σ_Γ O_Γ D_Γ O_Γᵀ for SALC.
//
// The face is structure-NEUTRAL; only what folds implements it (GPW_IBS, Bloch; SymmetryAdapted_IBS, SALC, D-IRREPFOLD-SALC 2026-12-05:
// no radial block carries a fold member), and a client never discovers it on a block: the factory that knows its blocks fold (the
// plane-wave Hamiltonian's, the molecular XC term's) hands the sampler a \c FoldPlan.
export module qchem.BasisSet.IrrepFold;
import std.compat;
export import qchem.BasisSet.KFoldable;        // the Bloch realization (FoldPhase) and KFoldTerm, the lattice engine's own fold list
export import qchem.BasisSet.IrrepBasisSet;    // CentreAdjoint<T>::Result: what a folded adjoint returns
export import qchem.BasisSet.Orbital_1E_IBS;   // the blocks a FoldPlan is keyed by (their Instance serial)

export namespace qchem::BasisSet
{

//! \brief HOW ONE IRREP BLOCK FOLDS INTO ITS PARENT: a ONE-OF-N record (V-ONE-OF-N), exactly one realization populated, named for what it
//! is (the fold transform), not for its first realization.  Bloch: the block's phase provider (\c KFoldable::FoldPhase, e^{ik.R_n}).
//! SALC (D-IRREPFOLD-SALC, lane B 2026-12-05): the block's coefficient columns O_Γ (nAO x d_Γ), so its D folds up as O_Γ D_Γ O_Γᵀ.  Its OWN
//! clients are the families that fold (the lead block reads its members' transforms through the typed accessors, which THROW on a
//! mismatch); no client above them reads it.
class IrrepFoldTransform
{
public:
    static IrrepFoldTransform Bloch(const KFoldable& phases) {IrrepFoldTransform t; t.itsBloch=&phases; return t;}
    static IrrepFoldTransform SALC (const rmat_t& O)         {IrrepFoldTransform t; t.itsSALC =&O;      return t;}
    //! The Bloch realization; THROWS when the record holds another (a lead folding a member of another family: a broken invariant).
    const KFoldable& Bloch() const
    {
        if (!itsBloch) throw std::logic_error("IrrepFoldTransform::Bloch: this fold transform is not a Bloch phase");
        return *itsBloch;
    }
    //! The SALC realization, O_Γ; THROWS when the record holds another.
    const rmat_t& SALC() const
    {
        if (!itsSALC) throw std::logic_error("IrrepFoldTransform::SALC: this fold transform is not a SALC coefficient block");
        return *itsSALC;
    }
private:
    const KFoldable* itsBloch=nullptr;   //!< the block's Bloch phases (not owned: the block is)
    const rmat_t*    itsSALC =nullptr;   //!< the block's SALC columns O_Γ (not owned: the block is)
};

//! \brief AN IRREP BLOCK THAT FOLDS (data-free, scalar-free: a real TRIM block and a Bloch block of one basis fold together).
class IrrepFold
{
public:
    virtual ~IrrepFold() = default;
    //! Blocks may fold together when their domains are EQUAL and NON-ZERO: one parent basis (its instance) and one grid ladder.
    virtual std::array<uint64_t,2> FoldDomain() const=0;
    //! How MY functions are my parent's: the one-of-N record above.
    virtual IrrepFoldTransform FoldTransform() const=0;
};

//! One member of a fold: its fold face and its density matrix on the complex face (a real block's D widened; the caller keeps both alive).
struct IrrepFoldTerm
{
    const IrrepFold* member=nullptr;
    const chmat_t*   D     =nullptr;
};

//! \brief THE FOLDED CENTRE ADJOINT: \c CentreAdjoint::Adjoint (and its GGA sibling) SUMMED over \a terms, blocks of MY fold domain (me among
//! them), each with its own D, the functions evaluated once at each point for all of them.  Moved here from \c CentreAdjoint (2026-12-04)
//! so only a block that folds carries it (a Bloch block; a SALC block, whose members' D fold up into ONE raw AO D).  CLIENT: the XC
//! sampler's multi-block pullback, through its \c FoldPlan.
template <class T> class IrrepFoldAdjoint : public virtual IrrepFold
{
public:
    using Result=typename CentreAdjoint<T>::Result;
    virtual Outcome<Result,AD::NoGradient> AdjointFolded(const rvec3vec_t& pts, const rvec_t& c, const std::vector<IrrepFoldTerm>& terms,
                                                         const Structure* st) const=0;
    //! The GGA sibling (lane S 2026-11-29): one field {\a c, \a b} (one spin's), each term with its own D.
    virtual Outcome<Result,AD::NoGradient> AdjointGGAFolded(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t& b,
                                                            const std::vector<IrrepFoldTerm>& terms, const Structure* st) const=0;
};

//! \brief THE FOLDED FORWARD (D-IRREPFOLD-FORWARD, lane B 2026-12-05; controller GO the same day): a block's values at a point set are its
//! parent's, transformed, so the blocks of one fold domain evaluate their parent ONCE per point chunk and each takes its own rows from it.
//! It is the SALC twin of the k-blocks' chunk-phased fill (\c DeltaFit_IBS::ChunkPhasedFill), which serves the Bloch realization already;
//! only a SALC block implements it.  MEASURED on SF6 D2h (8 blocks): each block evaluated the whole raw basis at every point of the folded
//! mesh, so the Φ / ∇Φ tables cost a free run's (25.7 s blocked vs 22.4 s free, serial PBE).  CLIENT: the δ fit basis's table fill, through
//! the factory's \c DeltaFit_IBS::FoldOf closure (never a cast in the δ basis).
template <class T> class IrrepFoldForward : public virtual IrrepFold
{
public:
    //! The PARENT basis's functions at \a pts (npts x n_parent): asked of ONE member (the lead) per point chunk.
    virtual mat_t<T>               ParentPointValues   (const rvec3vec_t& pts) const=0;
    //! The parent's three Cartesian gradient tables at \a pts (each npts x n_parent).
    virtual std::array<mat_t<T>,3> ParentPointGradients(const rvec3vec_t& pts) const=0;
    //! MY rows from the parent's (rows x n_mine): SALC, \f$P\,O_\Gamma\f$.  Linear, so it serves the values and each gradient table alike.
    virtual mat_t<T>               FromParent(const mat_t<T>& parentRows) const=0;
};

//! \brief WHICH BLOCKS FOLD, handed to the XC sampler by the factory that built them (D-KFOLDABLE-CAST F): each folding block's fold face,
//! keyed by the block's \c Instance() serial (never reused; not a pointer).  Built ONCE with the basis and never changed.  EMPTY = nothing
//! folds: every block goes alone (an unblocked molecule, an atom, a plane-wave basis).  A NON-empty plan must know every block it is asked about: a
//! block it does not know was built after it, or by another basis, which \c Find refuses (THROWS) instead of quietly walking it alone.
class FoldPlan
{
public:
    void Add(const Orbital_1E_IBS<double>& block, const IrrepFoldAdjoint<double>& fold);
    void Add(const Orbital_1E_IBS<dcmplx>& block, const IrrepFoldAdjoint<dcmplx>& fold);
    //! The block's fold face; null when the plan is empty.  THROWS for a block a non-empty plan does not know.
    const IrrepFoldAdjoint<double>* Find(const Orbital_1E_IBS<double>& block) const;
    const IrrepFoldAdjoint<dcmplx>* Find(const Orbital_1E_IBS<dcmplx>& block) const;
    size_t size () const {return itsReal.size()+itsBloch.size();}
    bool   empty() const {return size()==0;}
private:
    std::map<uint64_t, const IrrepFoldAdjoint<double>*> itsReal;    //!< a complex run's real TRIM blocks (and a real run's blocks)
    std::map<uint64_t, const IrrepFoldAdjoint<dcmplx>*> itsBloch;   //!< its Bloch blocks
};

} // namespace qchem::BasisSet
