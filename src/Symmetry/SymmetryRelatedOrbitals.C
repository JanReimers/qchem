// File: Symmetry/SymmetryRelatedOrbitals.C  Which block of a crystal's orbitals each operation takes each block to, and the matrix that takes it there.
//
// WHY IT IS HERE (user 2027-01-01: "Yes please proceed").  doc/SymmetryClientsPlan.md, cases 7 and 14.  The linear response took the list of operations, worked out the image of k and the exchange
// of the spins itself, and handed each operation to the basis.  OrbitalImageSource was qchem.BasisSet.OrbitalImageSource (doc/KAxisPlan.md P4 and section 6: the basis ANSWERS, it does not
// hand out its centres or Cartesian powers for a caller to rotate); only qcSymmetry asks it now.
module;
//! \brief qchem.Symmetry.SymmetryRelatedOrbitals: which block of a crystal's orbitals each operation takes each block to, and with which matrix.
//! \ingroup qcSymmetry
//!
//! A crystal's orbitals come in blocks, one for each k point and spin.  An operation takes the orbitals at \f$k\f$ to orbitals at \f$k'=W^{-\mathsf T}k\f$, and one that flips the
//! spin also takes spin up to spin down.  \c StructureSymmetry::RelatedOrbitals (qchem.Symmetry.StructureSymmetry) makes the object that answers for a set of blocks.
//!
//! The matrices come from the functions themselves, through the face \c OrbitalImageSource.
//!
//! \anchor SymmetryRelatedOrbitals_usage
//! \par Usage
//! \include Symmetry/examples/SymmetryRelatedOrbitals.C
export module qchem.Symmetry.SymmetryRelatedOrbitals;
import std.compat;
export import qchem.Symmetry.SymOp;
export import qchem.Symmetry.Irrep;
export import qchem.Outcome;
export import qchem.Types;
import qchem.Blaze;

export namespace qchem::Symmetry
{

//! \brief The functions of one k point, which know what an operation makes of them.
class OrbitalImageSource
{
public:
    virtual ~OrbitalImageSource() = default;
    //! \brief The matrix \f$M\f$ of \f$\hat g\,\phi_{k,\mu}=\sum_\nu M(\nu,\mu)\,\phi_{k',\nu}\f$, with \f$k'=W^{-\mathsf T}k\f$.
    //!
    //! Coefficients of orbitals go to \f$C_{k'}=MC_k\f$, and an operator with the symmetry has \f$F_k=M^\dagger F_{k'}M\f$.  What \a g does to the spin is not part of \f$M\f$.
    //! Throws \c std::runtime_error when \a g is no symmetry of the functions in their cell.
    // Complex for every block: a real TRIM block's image is real only when k' is TRIM too, which the caller can check.
    // COLLINEAR ONLY: with non-collinear moments an operation also mixes the two spin components, M (x) U(g) on a spinor block.
    virtual mat_t<dcmplx> OrbitalImage(const SymOp& g) const = 0;
};

//! \brief How the operations of a crystal's group move a set of blocks of orbitals.
//!
//! Blocks are numbered as \c StructureSymmetry::RelatedOrbitals received them, and operations as \c StructureSymmetry::Detect did.  The functions must outlive the object.
class SymmetryRelatedOrbitals
{
public:
    //! \brief One block: its k point and spin, and its functions.
    struct Block {Irrep irrep; const OrbitalImageSource* functions;};

    //! \brief For the group.  Other code asks \c StructureSymmetry::RelatedOrbitals for one.
    //!
    //! Throws \c FaceMissing for a label that is no k point, and \c std::invalid_argument for a block without functions.
    SymmetryRelatedOrbitals(std::vector<SymOp> ops, const std::vector<Block>& blocks);

    size_t NumOps   () const {return itsOps.size();}
    size_t NumBlocks() const {return itsBlocks.size();}

    //! \brief The block to which operation \a op takes \a block; empty when it is not in the set.
    //!
    //! A mesh of k points need not have the symmetry of the crystal, and a calculation that uses the symmetry stores only one k point of each star.
    std::optional<size_t> ImageOf(size_t op, size_t block) const;
    //! \brief The matrix \f$M\f$ of \c OrbitalImageSource::OrbitalImage, or the reason why \a op is no symmetry of the functions.
    Outcome<mat_t<dcmplx>,std::string> Matrix(size_t op, size_t block) const;
    //! \brief Operation \a op in words, for a log: its matrix and translation along the lattice vectors, and "sigma" when it flips the spin.
    std::string Describe(size_t op) const;

private:
    struct AtK {rvec3_t k; Spin spin; const OrbitalImageSource* functions;};
    std::vector<SymOp> itsOps;
    std::vector<AtK>   itsBlocks;
};

} //namespace
