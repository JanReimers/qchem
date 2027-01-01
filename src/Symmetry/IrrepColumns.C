// File: Symmetry/IrrepColumns.C  The functions of one irrep's block, for every partner.
//
// WHY A CLASS AND NOT A LIST OF MATRICES: the sum over the partners and its factor 1/d are written here once.  A factor left out on the way to the block still gives the right
// energy, so no run would show it (doc/SymmetryGroupTheory.md F7, F10).

//! \brief qchem.Symmetry.IrrepColumns: the functions of one irrep's block, as columns over the functions they are made of.
//! \ingroup qcSymmetry
//!
//! An irrep of dimension \f$d\f$ comes as \f$d\f$ sets of functions, its partners.  An operator with the symmetry has the same matrix in each, and nothing between them, so one
//! block stands for all.  Two rules go with that.  The block of an operator is the mean over the partners,
//! \f[ F_{block} = \frac1d\sum_m O_m^+\,F\,O_m , \f]
//! and the density matrix of the block holds the electrons of all of them:
//! \f[ D = \frac1d\sum_m O_m\,D_{block}\,O_m^+ . \f]
//! Then \f$\mathrm{Tr}(D_{block}F_{block})=\mathrm{Tr}(D\,F)\f$ for every \f$F\f$, with the symmetry or without it.
//!
//! \anchor SymmetryIrrepColumns_usage
//! \par Usage
//! \include Symmetry/examples/IrrepColumns.C
export module qchem.Symmetry.IrrepColumns;
import std.compat;
export import qchem.Types;   // mat_t, hmat_t

export namespace qchem::Symmetry
{

//! \brief The functions of one block: the same combinations once per partner.
template <class T> class IrrepColumns
{
public:
    //! \a partners: one matrix of columns for each.  Throws \c std::invalid_argument for an empty list, and when they differ in shape.
    explicit IrrepColumns(std::vector<mat_t<T>> partners);

    size_t NumFunctions() const {return itsPartners.front().columns();}   //!< in the block: the columns of one partner
    size_t NumUnsorted () const {return itsPartners.front().rows   ();}   //!< the functions they are made of
    size_t NumPartners () const {return itsPartners.size();}
    //! The columns of partner \a m.  The first partner's are the block's own functions.
    const mat_t<T>& Partner(size_t m) const [[clang::lifetimebound]] {return itsPartners.at(m);}

    //! \brief The density matrix over the unsorted functions, of a block whose density matrix is \a D.  Throws \c std::invalid_argument for another size.
    hmat_t<T> Unsorted(const hmat_t<T>& D) const;
    //! \brief The block of the operator \a F, which is given over the unsorted functions.  Throws \c std::invalid_argument for another size.
    hmat_t<T> Block   (const hmat_t<T>& F) const;

private:
    std::vector<mat_t<T>> itsPartners;
};

} //namespace
