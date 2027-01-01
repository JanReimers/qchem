//! \file
//! \ingroup qcGaussian_BS
//! \brief A molecular basis re-expressed in symmetry-adapted (SALC) blocks: one \c SymmetryAdapted_IBS per
//! point-group irrep, each carrying its Mulliken label.  The SCF iterator / accelerators iterate these IBSs
//! exactly as they do the \f$l\f$-channels of an atom -- the molecular case is now "atoms with
//! \f$O\neq\mathbb{1}\f$".
export module qchem.BasisSet.Gaussian.Point.SymmetryAdaptedBasisSet;
import std.compat;
export import qchem.BasisSet;                         // tBasisSet<double>, Orbital_1E_IBS
export import qchem.Structure;                          // Structure (for the factory hook)
import qchem.BasisSet.Internal.BasisSetImp;           // BasisSetImp (iteration/Insert)
import qchem.BasisSet.Internal.BasisSet_DFTImp;       // the DFT face's common part (V-DFT-BASISSET)
export import qchem.Symmetry.Molecule.SortingGroup;   // SortingGroup, IrrepBlocks (the constructor)

export namespace qchem::BasisSet::Gaussian
{

//! \brief The whole-molecule basis presented as per-irrep SALC blocks (built by \c PG::SymmetryAdapt from a
//! raw basis, the group and the functions it sorted).  Each block is a \c SymmetryAdapted_IBS decorating the raw
//! basis with its irrep's columns \f$O_\Gamma\f$.
class SymmetryAdaptedBasisSet
    : public virtual ::qchem::BasisSet::tBasisSet<double>
    , public ::qchem::BasisSet::BasisSetImp<double>
{
public:
    //! \param raw the whole-molecule AO basis -- REFERENCED by the per-irrep decorators (not owned here), so
    //! it must outlive this object.  \param group the group, for the irreps' names; \param sorted its \c Sort
    //! of the raw basis's functions.  THROWS for a group with an irrep of more than one partner: a block here holds the density of one.
    //! \param rawS, rawT the raw block's S and <p^2>: shares of the raw basis's one cached copy (\c tBasisSet::GetOverlap / \c GetKinetic),
    //! handed to every irrep block.
    SymmetryAdaptedBasisSet(const ::qchem::BasisSet::Orbital_1E_IBS<double>* raw, ReadOnly<rsmat_t> rawS, ReadOnly<rsmat_t> rawT,
                            const Symmetry::Molecule::SortingGroup& group, const Symmetry::IrrepBlocks<double>& sorted);

    //! Optionally hold the raw basis alive (used by \c SymmetryAdapt so the returned object is self-contained
    //! and the caller need not manage the raw basis lifetime separately).
    void KeepAlive(std::shared_ptr<const ::qchem::BasisSet::tBasisSet<double>> raw) {itsRawBasis = raw;}

private:
    std::shared_ptr<const ::qchem::BasisSet::tBasisSet<double>> itsRawBasis;  //!< raw AO basis (kept alive)
};

//! \brief ...over a raw set that serves density fits: the same blocks, with the DFT face.  The auxiliary fits are atom-centred (geometry, not
//! symmetry), so they are the raw set's unchanged; the delta fit is wired to the irrep blocks (the common part), which fold their tables.
//! A separate class because a raw set may be Hartree-Fock only (libcint), and then its symmetry-adapted set is too.
class SymmetryAdaptedBasisSet_DFT
    : public SymmetryAdaptedBasisSet
    , public ::qchem::BasisSet::BasisSet_DFTImp<double>
{
public:
    //! \a rawDFT is the DFT face of the raw set \a raw is a block of -- REFERENCED, as \a raw is (\c KeepAlive holds the set).
    SymmetryAdaptedBasisSet_DFT(const ::qchem::BasisSet::Orbital_1E_IBS<double>* raw, ReadOnly<rsmat_t> rawS, ReadOnly<rsmat_t> rawT,
                                const Symmetry::Molecule::SortingGroup& group, const Symmetry::IrrepBlocks<double>& sorted, const ::qchem::BasisSet::BasisSet_DFT<double>& rawDFT);
    virtual rFIT_CD_ABS* CreateCDFitBasisSet(const Structure* cl, const FitRecipe_CD& recipe) const override;
private:
    virtual rFIT_SF_ABS* MakeLineageVxcFit(const Structure* cl, const FitRecipe_Vxc& recipe) const override;
    const ::qchem::BasisSet::BasisSet_DFT<double>& itsRawDFT;
};

// The SymmetryAdapt(rawBasis, cl) factory is basis-specific (it extracts AO LMultiplets from the concrete
// PGData) and lives in the basis tree: PG_Cart::SymmetryAdapt builds this same
// Molecule-general SymmetryAdaptedBasisSet.

} //namespace
