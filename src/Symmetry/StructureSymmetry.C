// File: Symmetry/StructureSymmetry.C  A structure's symmetry group with the atoms it moves: the one holder of the operations behind the faces its clients ask.
//
// WHY (user 2026-12-29: "Perhaps what we want is one Internal Imp class that holds all the SymOps, that implements a number of faces").  doc/SymmetryClientsPlan.md.
// Detect is static and no constructor: it may fail with a reason, and the class it makes is hidden in Imp/.  The name is the user's (2026-12-29: "Find suggests we searching a
// pre-existing list for something").
module;
//! \brief qchem.Symmetry.StructureSymmetry: the symmetry group of a molecule or a crystal, together with the atoms it moves.
//! \ingroup qcSymmetry
//!
//! The code that chooses a structure's group makes one \c StructureSymmetry, with \c StructureSymmetry::Detect, and hands it on instead of a list of operations.  Other code asks
//! only the face it needs: \ref SymmetryRelatedAtoms_usage "SymmetryRelatedAtoms" for where the atoms go, \ref SymmetrySymmetricMoves_usage "SymmetricMoves" for the
//! moves that keep the symmetry.
//!
//! \anchor SymmetryStructureSymmetry_usage
//! \par Usage
//! \include Symmetry/examples/StructureSymmetry.C
export module qchem.Symmetry.StructureSymmetry;
import std.compat;
export import qchem.Symmetry.SymOp;
export import qchem.Symmetry.SymmetryRelatedAtoms;
export import qchem.Symmetry.SymmetricMoves;
export import qchem.Outcome;
import qchem.Types;

export namespace qchem::Symmetry
{

class StructureSymmetry;
using StructureSymmetryPtr=std::shared_ptr<const StructureSymmetry>;

//! \brief A structure's symmetry group with the atoms it moves, for the code that chooses the group.
//!
//! It does not give its operations out.
class StructureSymmetry : public virtual SymmetryRelatedAtoms, public virtual SymmetricMoves
{
public:
    using Detected=Outcome<StructureSymmetryPtr,std::string>;   //!< the symmetry, or the reason why the operations are not one of this structure

    //! \brief Detects how the group \a ops moves the atoms of a crystal.
    //!
    //! The image of an atom is the nearest atom of its species, counting every lattice translation.  It fails, with the reason, when an atom lands farther than \a tol from
    //! that atom, when two atoms land on one, or when \a ops is not a group.  The spin part of an operation is ignored.  Throws \c std::invalid_argument for an empty list,
    //! for a tolerance that is not positive, and when \a species and \a fractional differ in length.
    //! \param A          The lattice vectors, in columns, in bohr.
    //! \param species    One number per atom.  Only equality counts.
    //! \param fractional The atoms' positions along the lattice vectors.
    //! \param ops        The group, along the lattice vectors.
    //! \param tol        In bohr.
    static Detected Detect(const rmat3_t& A, const std::vector<int>& species, const std::vector<rvec3_t>& fractional, const std::vector<SymOp>& ops, double tol);
    //! \brief The same for a molecule: the positions (in bohr) and the operations are Cartesian, and there are no lattice translations.
    static Detected Detect(const std::vector<int>& species, const std::vector<rvec3_t>& positions, const std::vector<SymOp>& ops, double tol);
};

} //namespace
