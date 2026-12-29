// File: Symmetry/SymmetricMoves.C  The atom displacements and the cell strains that keep a structure's symmetry.
//
// WHY IT IS HERE (user 2026-12-29: "Why not ask qcSymmetry to do those operations?").  The relaxation's coordinate maps worked these out in their constructors.  What is the
// optimizer's own stays there: the start, the held origin, the elastic model.  doc/SymmetryClientsPlan.md, case 3.
module;
//! \brief qchem.Symmetry.SymmetricMoves: the displacements of the atoms, and the strains of the cell, that keep the symmetry.
//! \ingroup qcSymmetry
//!
//! Most displacements of the atoms break a structure's symmetry.  Those that keep it are few: one for water's bond length and one for its angle (and one that shifts the whole
//! molecule along its axis), none at all for rock salt.  A geometry optimization that moves only along these keeps the symmetry, and has fewer unknowns.
//!
//! \anchor SymmetrySymmetricMoves_usage
//! \par Usage
//! \include Symmetry/examples/SymmetricMoves.C
export module qchem.Symmetry.SymmetricMoves;
import std.compat;
export import qchem.Symmetry.SymmetryRelatedAtoms;
import qchem.Types;
import qchem.Blaze;

export namespace qchem::Symmetry
{

//! \brief The displacements that keep the symmetry: one column for each independent one.
//!
//! The rows are x, y and z of atom 0, then of atom 1, and so on, in Cartesian axes.  The columns are orthonormal, so J Jᵀ takes the symmetric part of any displacement or
//! force, as \c SymmetryRelatedAtoms::Average does.  No column at all: every atom is held in place by the symmetry.  Moving all atoms together counts as a displacement
//! wherever the symmetry allows it.  Throws \c std::logic_error when the operations are not a group of rotations and reflections.
rmat_t SymmetricDisplacements(const SymmetryRelatedAtoms& atoms);

//! \brief The strains of a cell that keep the symmetry, for the \a rotations of its group in Cartesian axes: 1 for a cubic cell, up to 6 for a triclinic one.
//!
//! The strains are symmetric matrices, orthonormal in the sum of the products of their elements.  Throws \c std::invalid_argument for an empty list, and \c std::logic_error
//! when the \a rotations are not a group of rotations and reflections.
std::vector<rmat3_t> SymmetricStrains(const std::vector<rmat3_t>& rotations);

} // namespace qchem::Symmetry
