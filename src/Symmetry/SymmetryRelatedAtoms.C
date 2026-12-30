// File: Symmetry/SymmetryRelatedAtoms.C  Which atom each operation of a group takes each atom to: the face.
//
// WHY IT IS HERE (user 2026-12-29: "Why not ask qcSymmetry to do those operations?").  This search was written out in seven places outside qcSymmetry, with three
// different rules for "the same place".  doc/SymmetryClientsPlan.md, cases 1 and 2.
module;
//! \brief qchem.Symmetry.SymmetryRelatedAtoms: which atom each operation of a group takes each atom to, and what follows from it.
//! \ingroup qcSymmetry
//!
//! An operation of a structure's symmetry group moves every atom onto an atom of the same kind.  This is what code asks that needs to know which one: which atoms are
//! equivalent, which rotations leave an atom in place, and what the average of the forces over the group is.  \c StructureSymmetry::Detect (qchem.Symmetry.StructureSymmetry) makes it.
//!
//! \anchor SymmetryRelatedAtoms_usage
//! \par Usage
//! \include Symmetry/examples/SymmetryRelatedAtoms.C
export module qchem.Symmetry.SymmetryRelatedAtoms;
import std.compat;
import qchem.Types;
import qchem.Blaze;

export namespace qchem::Symmetry
{

//! \brief The atoms of one structure, as the operations of its symmetry group move them.
//!
//! Atoms and operations are numbered in the order in which \c StructureSymmetry::Detect received them.
//!
//! Atoms that some operation takes into each other are related.  The one with the lowest number represents them.
class SymmetryRelatedAtoms
{
public:
    virtual ~SymmetryRelatedAtoms()=default;

    virtual size_t NumAtoms() const=0;
    virtual size_t NumOps  () const=0;

    //! \brief The atom that operation \a op takes \a atom to.
    virtual size_t  ImageOf(size_t op, size_t atom) const=0;
    //! \brief The lattice vector \f$n\f$ in \f$Wf+\tau=f'+n\f$, with \f$f'\f$ the position of \c ImageOf.  Zero in a molecule.
    virtual ivec3_t LatticeShift(size_t op, size_t atom) const=0;
    //! \brief The Cartesian rotation (or reflection) of each operation.
    virtual const std::vector<rmat3_t>& Rotations() const=0;

    //! \brief The atom that represents the ones related to \a atom.
    virtual size_t         RepresentativeOf(size_t atom) const=0;
    //! \brief The Cartesian rotation of the first operation that takes the representative to \a atom.
    virtual const rmat3_t& RotationFromRepresentative(size_t atom) const=0;
    //! \brief The Cartesian rotations of the operations that leave \a atom in place.
    virtual std::vector<rmat3_t> RotationsAbout(size_t atom) const=0;

    //! \brief Replaces one Cartesian vector per atom, such as the forces, by the mean over the group: \f$g_a\leftarrow\frac1{|G|}\sum_kW_k^{\mathsf T}g_{k(a)}\f$.
    virtual void Average(rvec3vec_t& perAtom) const=0;
    //! \brief Replaces a Cartesian tensor, such as the stress, by the mean over the group: \f$V\leftarrow\frac1{|G|}\sum_kW_kVW_k^{\mathsf T}\f$.
    virtual void Average(rmat3_t& tensor) const=0;

    //! \brief One expansion in spherical harmonics about each atom, up to some \f$l_{max}\f$: rows of \f$(l_{max}+1)^2\f$ coefficients, \f$Y_{lm}\f$ at \f$l^2+l+m\f$.
    //!
    //! There may be any number of rows, for example one per radius.
    typedef std::vector<std::vector<double>> expansions_t;
    //! \brief The function that replaces one expansion per atom by the mean over the group, \f$c_a\leftarrow\frac1{|G|}\sum_kD(W_k)^{\mathsf T}c_{k(a)}\f$ with \f$Y(W\hat u)=D(W)Y(\hat u)\f$.
    //!
    //! \a harmonics gives all \f$(l_{max}+1)^2\f$ harmonics at a unit vector.  The caller supplies them because their order within one \f$l\f$ and their signs are the caller's.  They must be
    //! real.  Making the function finds \f$D(W)\f$ for every operation; calling it is cheap, and it needs neither this object nor \a harmonics any more.
    //!
    //! Throws \c std::logic_error when \a harmonics are not closed under a rotation, and the function throws \c std::invalid_argument for another number of atoms or a part of a row.
    std::function<void(expansions_t&)> MakeExpansionAverage(int lMax, const std::function<rvec_t(const rvec3_t&)>& harmonics) const;
};

} //namespace
