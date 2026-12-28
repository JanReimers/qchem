// File: BasisSet/IrrepFold.C  The IRREP FOLD: irrep blocks of one parent basis share one real-space pass of a derivative that is linear in D.
//! \file BasisSet/IrrepFold.C
//! \brief The IRREP FOLD: irrep blocks of one parent basis share one real-space pass of a derivative that is linear in D.
//! \ingroup qcBasisSet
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
export import qchem.BasisSet.IrrepFoldRecord;  // IrrepFold + IrrepFoldTransform: the record itself (light: a PairProjection carries it)
export import qchem.BasisSet.KFoldable;        // the Bloch realization (FoldPhase) and KFoldTerm, the lattice engine's own fold list
export import qchem.BasisSet.IrrepBasisSet;    // CentreAdjoint<T>::Result: what a folded adjoint returns
export import qchem.BasisSet.Orbital_1E_IBS;   // the blocks a FoldPlan is keyed by (their Instance serial)
export import qchem.BasisSet.PointImages;      // a Bloch parent's rows: the k-independent image record (FoldParentRows)

export namespace qchem::BasisSet
{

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
    virtual Outcome<Result,AutoDiff::NoGradient> AdjointFolded(const rvec3vec_t& pts, const rvec_t& c, const std::vector<IrrepFoldTerm>& terms,
                                                         const Structure* st) const=0;
    //! The GGA sibling (lane S 2026-11-29): one field {\a c, \a b} (one spin's), each term with its own D.
    virtual Outcome<Result,AutoDiff::NoGradient> AdjointGGAFolded(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t& b,
                                                            const std::vector<IrrepFoldTerm>& terms, const Structure* st) const=0;
};

//! \brief THE PARENT'S ROWS at one point chunk, as a fold domain's lead hands them to every member (V-ONE-FOLD (ii), lane B 2026-12-19): a
//! one-of-N record (V-ONE-OF-N), exactly one realization populated, chosen by the PRODUCER.  A SALC parent is the raw basis, a dense
//! (points x n_raw) table; a Bloch parent is the k-INDEPENDENT lattice basis, its image record (\c PointImages), which each k-block phases
//! at its own k.  The record's own clients are the \c IrrepFoldForward implementations, reading it through the typed accessors (THROW on
//! the other realization); the δ fit above them only passes it from the lead to the members.
class FoldParentRows
{
public:
    static FoldParentRows Dense (mat_t<double> rows);
    static FoldParentRows Images(PointImages images);
    //! A SALC parent's raw table.  THROWS on an image record.
    const mat_t<double>& DenseRows() const [[clang::lifetimebound]];
    //! A Bloch parent's image record.  THROWS on a dense table.
    const PointImages& ImageRows() const [[clang::lifetimebound]];
private:
    mat_t<double> itsDense;
    PointImages   itsImages;
    bool          itsIsDense=false;
};

//! \brief THE FOLDED FORWARD (D-IRREPFOLD-FORWARD, lane B 2026-12-05; controller GO the same day; both realizations since V-ONE-FOLD (ii),
//! lane B 2026-12-19): a block's values at a point set are its parent's, transformed, so the blocks of one fold domain evaluate their parent
//! ONCE per point chunk and each takes its own rows from it.  SALC: the raw basis's table times \f$O_\Gamma\f$.  Bloch: the lattice basis's
//! k-independent images, phased at the block's k (a real TRIM block takes the real part).  MEASURED on SF6 D2h (8 blocks): each block
//! evaluated the whole raw basis at every point of the folded mesh, so the Φ / ∇Φ tables cost a free run's (25.7 s blocked vs 22.4 s free,
//! serial PBE); the Bloch twin was the δ fit's own chunk-phased fill (lane S 2026-12-02), which this face replaces.  CLIENT: the δ fit
//! basis's table fill, through the factory's \c DeltaFit_IBS::FoldOf closures (never a cast in the δ basis).
template <class T> class IrrepFoldForward : public virtual IrrepFold
{
public:
    //! The PARENT's rows at \a pts: its values in [0], or (\a gradient) its three Cartesian gradients.  Asked of ONE member (the lead) per
    //! point chunk; every member of the domain reads the same record.
    virtual std::array<FoldParentRows,3> ParentRows(const rvec3vec_t& pts, bool gradient) const=0;
    //! MY rows (points x n_mine) from one of the parent's records.  Linear, so it serves the values and each gradient alike.
    virtual mat_t<T> FromParent(const FoldParentRows& parent) const=0;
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
