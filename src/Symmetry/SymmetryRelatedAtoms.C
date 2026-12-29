// File: Symmetry/SymmetryRelatedAtoms.C  Which atom each operation of a group takes each atom to.
//
// WHY IT IS HERE (user 2026-12-29: "Why not ask qcSymmetry to do those operations?").  This search was written out in seven places outside qcSymmetry, with three
// different rules for "the same place".  A client adds only positions and species, plain values, so it asks and gets the answer; no face is needed.
// doc/SymmetryClientsPlan.md, cases 1 and 2.
module;
//! \brief qchem.Symmetry.SymmetryRelatedAtoms: which atom each operation of a group takes each atom to, and what follows from it.
//! \ingroup qcSymmetry
//!
//! An operation of a structure's symmetry group moves every atom onto an atom of the same kind.  \c SymmetryRelatedAtoms::Find looks up which one, once, and the
//! object then answers: which atoms are equivalent, which rotations leave an atom in place, and what the average of the forces over the group is.
//!
//! \anchor SymmetryRelatedAtoms_usage
//! \par Usage
//! \include Symmetry/examples/SymmetryRelatedAtoms.C
export module qchem.Symmetry.SymmetryRelatedAtoms;
import std.compat;
export import qchem.Symmetry.SymOp;
export import qchem.Outcome;
import qchem.Types;
import qchem.Blaze;

export namespace qchem::Symmetry
{

//! \brief The atoms of one structure, as the operations of its symmetry group move them.
//!
//! Atoms and operations are numbered in the order in which \c Find received them.
//!
//! Atoms that some operation takes into each other are related.  The one with the lowest number represents them.
class SymmetryRelatedAtoms
{
public:
    using Found=Outcome<SymmetryRelatedAtoms,std::string>;   //!< The atoms, or the reason why the operations do not fit them.

    //! \brief Finds the related atoms of a crystal.
    //!
    //! The image of an atom is the nearest atom of its species, counting every lattice translation.  It fails, with the reason, when an atom lands farther than \a tol
    //! from that atom, when two atoms land on one, or when the atoms show that \a ops is not a group.  The spin part of an operation is ignored.
    //! \param A          The lattice vectors, in columns, in bohr.
    //! \param species    One number per atom.  Only equality counts.
    //! \param fractional The atoms' positions along the lattice vectors.
    //! \param ops        The group, along the lattice vectors.
    //! \param tol        In bohr.
    static Found Find(const rmat3_t& A, const std::vector<int>& species, const std::vector<rvec3_t>& fractional, const std::vector<SymOp>& ops, double tol);
    //! \brief The same for a molecule: the positions (in bohr) and the operations are Cartesian, and there are no lattice translations.
    static Found Find(const std::vector<int>& species, const std::vector<rvec3_t>& positions, const std::vector<SymOp>& ops, double tol);

    size_t NumAtoms() const {return itsRepresentative.size();}
    size_t NumOps  () const {return itsOps.size();}

    //! \brief The atom that operation \a op takes \a atom to.
    size_t  ImageOf(size_t op, size_t atom) const {return itsImage[op][atom];}
    //! \brief The lattice vector \f$n\f$ in \f$Wf+\tau=f'+n\f$, with \f$f'\f$ the position of \c ImageOf.  Zero in a molecule.
    ivec3_t LatticeShift(size_t op, size_t atom) const {return itsShift[op][atom];}
    //! \brief The Cartesian rotation (or reflection) of each operation.
    const std::vector<rmat3_t>& Rotations() const [[clang::lifetimebound]] {return itsRotations;}

    //! \brief The atom that represents the ones related to \a atom.
    size_t         RepresentativeOf(size_t atom) const {return itsRepresentative[atom];}
    //! \brief The Cartesian rotation of the first operation that takes the representative to \a atom.
    const rmat3_t& RotationFromRepresentative(size_t atom) const [[clang::lifetimebound]] {return itsRotations[itsOpFromRepresentative[atom]];}
    //! \brief The Cartesian rotations of the operations that leave \a atom in place.
    std::vector<rmat3_t> RotationsAbout(size_t atom) const;

    //! \brief The farthest that any atom lands from its image, in bohr, when the atoms have moved to \a positions.
    //!
    //! The images stay those that \c Find found.  Zero means that the moved atoms still have the symmetry.  \a positions uses the axes that \c Find was given.
    double LargestMiss(const std::vector<rvec3_t>& positions) const;

    //! \brief Replaces one Cartesian vector per atom, such as the forces, by the mean over the group: \f$g_a\leftarrow\frac1{|G|}\sum_kW_k^{\mathsf T}g_{k(a)}\f$.
    void Average(rvec3vec_t& perAtom) const;
    //! \brief Replaces a Cartesian tensor, such as the stress, by the mean over the group: \f$V\leftarrow\frac1{|G|}\sum_kW_kVW_k^{\mathsf T}\f$.
    void Average(rmat3_t& tensor) const;

private:
    SymmetryRelatedAtoms(const rmat3_t& A, bool periodic, const std::vector<SymOp>& ops);
    static Found Search(SymmetryRelatedAtoms found, const std::vector<int>& species, const std::vector<rvec3_t>& positions, double tol);
    rvec3_t NearestTranslation(const rvec3_t& d) const;   //!< the lattice vector nearest to d, in whole numbers; zero in a molecule

    rmat3_t                           itsA;          //!< the axes the positions use, in columns, in bohr: the identity for a molecule
    bool                              itsPeriodic;
    std::vector<SymOp>                itsOps;
    std::vector<rmat3_t>              itsRotations;
    std::vector<std::vector<size_t>>  itsImage;      //!< [op][atom]
    std::vector<std::vector<ivec3_t>> itsShift;      //!< [op][atom]
    std::vector<size_t>               itsRepresentative;
    std::vector<size_t>               itsOpFromRepresentative;
};

} //namespace
