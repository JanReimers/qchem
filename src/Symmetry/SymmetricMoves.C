// File: Symmetry/SymmetricMoves.C  The atom displacements and the cell strains that keep a structure's symmetry: the face.
//
// WHY IT IS HERE (user 2026-12-29: "Why not ask qcSymmetry to do those operations?").  The relaxation's coordinate maps worked these out in their constructors.  What is the
// optimizer's own stays there: the start, the held origin, the elastic model.  doc/SymmetryClientsPlan.md, case 3.
module;
//! \brief qchem.Symmetry.SymmetricMoves: the displacements of the atoms, and the strains of the cell, that keep the symmetry.
//! \ingroup qcSymmetry
//!
//! Most displacements of the atoms break a structure's symmetry.  Those that keep it are few: one for water's bond length and one for its angle (and one that shifts the whole
//! molecule along its axis), none at all for rock salt.  A geometry optimization that moves only along these keeps the symmetry, and has fewer unknowns.
//! \c StructureSymmetry::Detect (qchem.Symmetry.StructureSymmetry) makes the object that answers.
//!
//! \anchor SymmetrySymmetricMoves_usage
//! \par Usage
//! \include Symmetry/examples/SymmetricMoves.C
export module qchem.Symmetry.SymmetricMoves;
import std.compat;
import qchem.Types;
import qchem.Blaze;

export namespace qchem::Symmetry
{

//! \brief Which moves of a structure keep its symmetry.
class SymmetricMoves
{
public:
    virtual ~SymmetricMoves()=default;

    //! \brief The displacements that keep the symmetry: one column for each independent one.
    //!
    //! The rows are x, y and z of atom 0, then of atom 1, and so on, in Cartesian axes.  The columns are orthonormal, so J Jᵀ takes the symmetric part of any displacement
    //! or force, as \c SymmetryRelatedAtoms::Average does.  No column at all: every atom is held in place by the symmetry.  Moving all atoms together counts as a
    //! displacement wherever the symmetry allows it.  Throws \c std::logic_error when the operations do not keep the shape of the cell.
    virtual rmat_t Displacements() const=0;

    //! \brief The strains that keep the symmetry: 1 for a cubic cell, up to 6 for a triclinic one.
    //!
    //! The strains are symmetric matrices in Cartesian axes, orthonormal in the sum of the products of their elements.  Throws as \c Displacements does.
    virtual std::vector<rmat3_t> Strains() const=0;

    //! \brief The farthest that any atom lands from its image, in bohr, when the atoms have moved to \a positions.
    //!
    //! The images stay those of the unmoved atoms.  Zero means that the moved atoms still have the symmetry.  \a positions uses the axes that the search was given: along the
    //! lattice vectors for a crystal, Cartesian for a molecule.
    virtual double LargestMiss(const std::vector<rvec3_t>& positions) const=0;
};

} // namespace qchem::Symmetry
