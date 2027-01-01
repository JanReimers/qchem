// File: Symmetry/IrrepBlocks.C  Irreps found from a group's own matrices, and functions sorted by them.
//
// WHY NO TABLE OF CHARACTERS: the matrices hold every irrep already (doc/SymmetryClientsPlan.md design 4).  A table would have to be typed in for each group and joined to the
// operations by their order, and a space group at a k point has no table of its own: its glides and screws bring phases that depend on k.

//! \brief qchem.Symmetry.IrrepBlocks: sorts functions so that a matrix with the symmetry of a group falls into blocks, one per irrep.
//! \ingroup qcSymmetry
//!
//! Give it the matrices \f$M(g)\f$ that say what each operation does to the functions.  It gives back new functions as columns over the old ones.  Two of them that belong to
//! different irreps have no matrix element with each other, for every matrix with the symmetry.
//!
//! An irrep of dimension \f$d\f$ comes as \f$d\f$ sets of columns, its partners: the \f$p_x\f$, \f$p_y\f$ and \f$p_z\f$ of an atom at a cubic site, say.  The partners' blocks
//! are equal, so one of them gives all the levels, each \f$d\f$ times.
//!
//! \par How
//! \c FindIrreps averages a random Hermitian matrix over the group and diagonalizes it: the vectors with one eigenvalue belong to one irrep, and the operations' matrices
//! between them are the irrep's \f$D(g)\f$.  Then
//! \f[ P_{m1} = \frac{d}{h}\sum_g D_{m1}(g)^*\,M(g) \f]
//! for a group of \f$h\f$ operations: \f$P_{11}\f$ keeps the part of a function that belongs to the first partner, and \f$P_{m1}\f$ takes the first partner to partner \f$m\f$.
//! No two operations are multiplied, so the matrices of a crystal's glides and screws at a k point serve as they are.
//!
//! \anchor SymmetryIrrepBlocks_usage
//! \par Usage
//! \include Symmetry/examples/IrrepBlocks.C
export module qchem.Symmetry.IrrepBlocks;
import std.compat;
export import qchem.Types;   // mat_t, vec_t
export import qchem.Symmetry.IrrepColumns;

export namespace qchem::Symmetry
{

//! \brief One irrep: its matrix for each operation, in the operations' order.  The matrices are unitary, and orthogonal when \a T is real.
template <class T> struct IrrepMatrices
{
    std::vector<mat_t<T>> D;
    vec_t<T>              characters;   //!< the trace of each
    //! \brief Two complex irreps of dimension 1, each the other's conjugate, as one real one of dimension 2.  Only for a real \a T.
    //!
    //! A turn by 120 degrees without a mirror plane through its axis has such a pair.
    bool                  conjugatePair=false;

    size_t Dimension() const {return D.at(0).rows();}
};

//! \brief The irreps that the matrices \a M contain, each once: by dimension, then by their characters, the largest first.
//!
//! \a M holds one matrix per operation of a group, all over the same functions, which need not be orthonormal.  Throws \c std::invalid_argument for an empty list or matrices of
//! different sizes, and \c std::logic_error when their characters are not those of a group.  Real matrices with a conjugate pair of more than two dimensions are refused too: give
//! them as complex ones.
template <class T> std::vector<IrrepMatrices<T>> FindIrreps(const std::vector<mat_t<T>>& M);

//! \brief Functions sorted by irrep: for each irrep, the columns of its partners.
//!
//! Column \f$i\f$ means the same in every partner of an irrep.  The columns of the first partner are orthonormal as lists of numbers, whatever the functions' overlap is.
template <class T> class IrrepBlocks
{
public:
    //! The blocks of the irreps that \a M contains, in the order of \c FindIrreps.
    explicit IrrepBlocks(const std::vector<mat_t<T>>& M);
    //! \brief The blocks of the irreps \a irreps, which the caller knows: one block for each, in their order, without columns where the functions have none.
    //!
    //! Throws \c std::logic_error when they do not take up all the functions, or the matrices are not those of a group.
    IrrepBlocks(const std::vector<mat_t<T>>& M, const std::vector<IrrepMatrices<T>>& irreps);

    size_t NumBlocks() const {return itsColumns.size();}
    //! The block's columns over the functions, for each partner.  A pair of conjugate irreps is one block with one partner.
    const IrrepColumns<T>& Columns(size_t block) const [[clang::lifetimebound]] {return itsColumns.at(block);}
    //! The irrep's characters, one per operation.
    const vec_t<T>& Characters(size_t block) const [[clang::lifetimebound]] {return itsCharacters.at(block);}

private:
    std::vector<IrrepColumns<T>> itsColumns;
    std::vector<vec_t<T>>        itsCharacters;
};

} //namespace
