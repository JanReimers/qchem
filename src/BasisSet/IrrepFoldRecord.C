// File: BasisSet/IrrepFoldRecord.C  THE IRREP FOLD RECORD: what a block that folds IS (its fold domain and its fold transform), apart from
//! \file BasisSet/IrrepFoldRecord.C
//! \brief THE IRREP FOLD RECORD: what a block that folds IS (its fold domain and its fold transform), apart from the clients that consume a
//! fold (qchem.BasisSet.IrrepFold: the folded adjoint and forward faces, the FoldPlan).
//! \ingroup qcBasisSet
// the clients that consume a fold (qchem.BasisSet.IrrepFold: the folded adjoint and forward faces, the FoldPlan).
//
// Split out (lane B 2026-12-19, OOD-SOLID V-ONE-FOLD (i)) so a low-level record can CARRY a block's fold without importing the orbital-basis
// faces: \c PairProjection holds the orbital block's \c IrrepFold (set by the block that built it), where it used to hold copies of the
// same two facts (foldDomain, foldPhase).  qchem.BasisSet.IrrepFold re-exports this module, so its importers see no change.
export module qchem.BasisSet.IrrepFoldRecord;
import std.compat;
export import qchem.Types;                 // uint64_t
export import qchem.Symmetry.IrrepColumns;   // the SALC realization
export import qchem.BasisSet.KFoldable;    // the Bloch realization (FoldPhase)
export import qchem.BasisSet.PairWeights;  // what a block's D weighs on its parent's pairs (MakePairWeights)

export namespace qchem::BasisSet
{

//! \brief HOW ONE IRREP BLOCK FOLDS INTO ITS PARENT: a ONE-OF-N record (V-ONE-OF-N), exactly one realization populated, named for what it
//! is (the fold transform), not for its first realization.  Bloch: the block's phase provider (\c KFoldable::FoldPhase, e^{ik.R_n}).
//! SALC (D-IRREPFOLD-SALC, lane B 2026-12-05): the block's columns for every partner of its irrep (\c IrrepColumns), which fold its D up.  Its OWN
//! clients are the families that fold (the lead block reads its members' transforms through the typed accessors, which THROW on a
//! mismatch); no client above them reads it.
class IrrepFoldTransform
{
public:
    static IrrepFoldTransform Bloch(const KFoldable& phases) {IrrepFoldTransform t; t.itsBloch=&phases; return t;}
    static IrrepFoldTransform SALC (const Symmetry::IrrepColumns<double>& columns) {IrrepFoldTransform t; t.itsSALC=&columns; return t;}
    //! The Bloch realization; THROWS when the record holds another (a lead folding a member of another family: a broken invariant).
    const KFoldable& Bloch() const
    {
        if (!itsBloch) throw std::logic_error("IrrepFoldTransform::Bloch: this fold transform is not a Bloch phase");
        return *itsBloch;
    }
    //! The SALC realization; THROWS when the record holds another.
    const Symmetry::IrrepColumns<double>& SALC() const
    {
        if (!itsSALC) throw std::logic_error("IrrepFoldTransform::SALC: this fold transform is not a SALC coefficient block");
        return *itsSALC;
    }
    //! \brief A BLOCK'S PAIR WEIGHTS on the parent (qchem.BasisSet.PairWeights): the dispatching function of this record, so a density
    //! builds its weights without testing which realization it holds.  Bloch: Re[conj(D) phase(n)]; SALC: \c IrrepColumns::Unsorted (a real block only; a
    //! complex SALC block THROWS: none exists).  The returned object holds a reference to \a D: valid while D is.
    std::unique_ptr<PairWeights> Weights(const hmat_t<double>& D) const {return WeightsOf<double>(D);}
    std::unique_ptr<PairWeights> Weights(const hmat_t<dcmplx>& D) const {return WeightsOf<dcmplx>(D);}
private:
    // (hmat_t<T> is a conditional alias, so T cannot be deduced from it: the public overloads name it.)
    template <class T> std::unique_ptr<PairWeights> WeightsOf(const hmat_t<T>& D) const
    {
        if (itsBloch) return std::make_unique<BlochPairWeights<T>>(D, *itsBloch);
        if constexpr (std::is_same_v<T,double>) return std::make_unique<SALCPairWeights>(D, SALC());
        else throw std::logic_error("IrrepFoldTransform::Weights: a complex block with a SALC fold (none exists)");
    }
    const KFoldable* itsBloch=nullptr;   //!< the block's Bloch phases (not owned: the block is)
    const Symmetry::IrrepColumns<double>* itsSALC=nullptr;   //!< the block's columns (not owned: the block is)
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

//! \brief The PAIR WEIGHTS of a block's density matrix \a D (V-BLOCK-DENSITY-SEAL, user rulings 2026-12-19): through the block's fold record
//! \a fold, or -- \a fold null, the block is its own parent (a molecule's raw block, a plane-wave block) -- D itself.  CLIENT: a density
//! answering a derivative walk (IrrepCD), and a matrix that is not a density (the Pulay W).  Holds a reference to \a D.
inline std::unique_ptr<PairWeights> MakePairWeights(const hmat_t<double>& D, const IrrepFold* fold)
{
    if (!fold) return std::make_unique<DensePairWeights<double>>(D);
    return fold->FoldTransform().Weights(D);
}
//! The same for a complex block.
inline std::unique_ptr<PairWeights> MakePairWeights(const hmat_t<dcmplx>& D, const IrrepFold* fold)
{
    if (!fold) return std::make_unique<DensePairWeights<dcmplx>>(D);
    return fold->FoldTransform().Weights(D);
}

} // namespace qchem::BasisSet
