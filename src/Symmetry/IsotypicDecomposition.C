// File: Symmetry/IsotypicDecomposition.C  A finite orthogonal matrix representation decomposed into its irreps,
// their isotypic projectors, and the BRANCHING of a subgroup's irreps against a parent group's.
//
// Moved out of qcHamiltonian (OOD-SOLID-Cleanup V1.40, 2026-12-07): it was three quarters of the DFT+U term's
// `ManifoldSymmetry` and has no Hubbard concept in it.  The +U term keeps only the word "U slot", the U per slot
// and the printed slot table (Hamiltonian/Internal/Hubbard.C).
//
// WHY CLUSTERING, NOT A TABLE.  The molecular character tables are abelian-only, and a d LMultiplet on a cubic or
// trigonal site carries 3-D / 2-D irreps.  So a generic symmetric matrix is averaged over the group and
// eigen-decomposed: a degenerate cluster IS an irrep copy, and its character vector \f$\chi(g)=\mathrm{Tr}(P D(g))\f$
// names it (two clusters with equal characters are the same irrep).  This needs a symmetric eigensolver
// (`blazem::eigen`): LAPACK in qcSymmetry was ruled "a totally harmless dependency" (user, 2026-09-21).

//! \brief qchem.Symmetry.IsotypicDecomposition: finds the irreps in a list of matrices, and names the eigenvectors of a matrix by them.
//! \ingroup qcSymmetry
//!
//! No character table is needed.  A symmetric matrix is averaged over the group and diagonalized: vectors with one eigenvalue belong to one irrep, and the traces of
//! the operations on them name it.  A second, larger group may be given, to say which of its irreps each one comes from.
//!
//! \anchor SymmetryIsotypicDecomposition_usage
//! \par Usage
//! \include Symmetry/examples/IsotypicDecomposition.C
export module qchem.Symmetry.IsotypicDecomposition;
import std.compat;
export import qchem.Types;   // rvec_t, rmat_t, rsmat_t

export namespace qchem::Symmetry
{

//! \brief The isotypic decomposition of a representation \f$D\f$ of a group \f$G\f$, branched against a
//! representation \f$D'\f$ of a PARENT group \f$G'\supseteq G\f$ on the same space.
//!
//! The parent is kept for PARENTAGE only: a vector is named "irrep \f$k\f$ of \f$G\f$ inside irrep \f$p\f$ of
//! \f$G'\f$".  A BRANCH is the intersection of \f$G\f$'s isotypic component \f$k\f$ with \f$G'\f$'s component
//! \f$p\f$, \f$\dim=\mathrm{Tr}(P_kP'_p)\f$ (the two commute because \f$G\f$ is a subgroup), fixed by group
//! theory alone.  Pass the same list twice for no parent; then the branches are the irreps themselves.
//!
//! Example (AFM-II MnO, the DFT+U client): a d LMultiplet on a Mn site, \f$G=D_{3d}\f$ (the magnetic decoration's
//! stabiliser) inside \f$G'=O_h\f$, has three branches \f$a_{1g}<t_{2g}\f$, \f$e_g<e_g\f$, \f$e_g<t_{2g}\f$ of
//! dimensions {1, 2, 2}.
class IsotypicDecomposition
{
public:
    //! ONE irrep the representation contains: its characters over the ops and its dimension.
    struct IrrepSig { rvec_t chi; size_t dim=0; };
    //! ONE branch: (irrep of \f$G\f$, parent irrep of \f$G'\f$) with \f$\dim=\mathrm{Tr}(P_kP'_p)\f$ -- more than
    //! the irrep's dimension when the irrep occurs several times inside one parent.
    struct Branch { size_t irrep; size_t parent; size_t dim; };
    //! What one eigen-decomposition was told about itself (\c Label).
    struct Labelling
    {
        std::vector<size_t> branch;      //!< per eigenvalue: its branch index
        double              purity=1.0;  //!< min over eigenvectors of the chosen irrep's weight (1 = a G-symmetric matrix)
        rvec_t              parentage;   //!< per branch: min over its eigenvectors of the parent irrep's weight (1 if unused)
    };

    //! \a D the group on the space, \a Dparent the parent group on it (the same list for no parent).  Both
    //! lists must be orthogonal, contain the identity and be closed under products.  THROWS (std::logic_error)
    //! when \a D is not a subgroup of \a Dparent (a non-integer \f$\mathrm{Tr}(P_kP'_p)\f$).
    IsotypicDecomposition(std::vector<rmat_t> D, std::vector<rmat_t> Dparent);

    //! \brief Eigen-decompose the symmetric \a n (\a lam ascending, \a v its eigenvectors in columns) and name
    //! each eigenvector by the branch whose projectors carry most of it.
    //!
    //! \a n is NOT symmetrised: symmetry only NAMES its eigenvectors, and the \c Labelling reports how impure
    //! they are.  Inside a DEGENERATE cluster the eigenbasis is the eigensolver's arbitrary choice, so the
    //! cluster is first rotated to diagonalise the projectors; the names become well-defined.
    //!
    //! A cluster's eigenvalues agree to 1e-7, not exactly, so its named vectors are NOT quite eigenvectors: \a lam[i] is
    //! \f$v_i^Tnv_i\f$, and \f$\sum_i\lambda_iv_iv_i^T\f$ misses \a n by up to that spread, in a way that depends on the
    //! eigensolver.  A client that needs \a n uses \a n itself, with the names.
    Labelling Label(const rsmat_t& n, rvec_t& lam, rmat_t& v) const;

    size_t Size()           const {return itsM;}                 //!< the space's dimension
    size_t NumOps()         const {return itsD.size();}
    size_t NumParentOps()   const {return itsDparent.size();}
    bool   Graded()         const {return itsDparent.size()!=itsD.size();}   //!< is there a parentage to report?
    const std::vector<IrrepSig>& Irreps()       const [[clang::lifetimebound]] {return itsIrreps;}
    const std::vector<IrrepSig>& ParentIrreps() const [[clang::lifetimebound]] {return itsParent;}
    //! Sorted by (dim, parent, irrep): an order fixed by group theory, before any matrix is labelled.
    const std::vector<Branch>&   Branches()     const [[clang::lifetimebound]] {return itsBranches;}
    const rmat_t& Projector      (size_t k) const {return itsP[k];}         //!< onto \f$G\f$'s isotypic component \a k
    const rmat_t& ParentProjector(size_t p) const {return itsPparent[p];}   //!< onto \f$G'\f$'s isotypic component \a p

private:
    size_t                itsM;
    std::vector<rmat_t>   itsD, itsDparent;
    std::vector<IrrepSig> itsIrreps, itsParent;
    std::vector<rmat_t>   itsP, itsPparent;
    std::vector<Branch>   itsBranches;
};

} // namespace qchem::Symmetry
