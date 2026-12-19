// File: BasisSet/IrrepFoldRecord.C  THE IRREP FOLD RECORD: what a block that folds IS (its fold domain and its fold transform), apart from
// the clients that consume a fold (qchem.BasisSet.IrrepFold: the folded adjoint and forward faces, the FoldPlan).
//
// Split out (lane B 2026-12-19, OOD-SOLID V-ONE-FOLD (i)) so a low-level record can CARRY a block's fold without importing the orbital-basis
// faces: \c PairProjection holds the orbital block's \c IrrepFold (set by the block that built it), where it used to hold copies of the
// same two facts (foldDomain, foldPhase).  qchem.BasisSet.IrrepFold re-exports this module, so its importers see no change.
export module qchem.BasisSet.IrrepFoldRecord;
import std.compat;
export import qchem.Types;                 // rmat_t (the SALC realization), uint64_t
export import qchem.BasisSet.KFoldable;    // the Bloch realization (FoldPhase)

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

} // namespace qchem::BasisSet
