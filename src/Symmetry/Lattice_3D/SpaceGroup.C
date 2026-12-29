// File: Symmetry/Lattice_3D/SpaceGroup.C  Crystal space-group detection from a unit cell.
//
// Tier A of the space-group plan (doc/OldPlans/SpaceGroupPlan.md): detect the symmetry operations
// {R|tau} of a crystal from its cell matrix + atom basis, and expose the linear parts as
// the crystal POINT group acting on reciprocal space (k).  Only the point-group part is
// needed for Brillouin-zone reduction, so tau is carried but the k-side consumers ignore it.
//
// Deliberately decoupled from qcStructure (mirroring qchem.Symmetry.Molecule.PointGroup):
// it operates on a cell matrix + a list of fractional AtomSites, so a thin
// UnitCell -> {A, basis} adapter can sit on top without qcSymmetry depending on qcStructure.

//! \brief qchem.Symmetry.Lattice_3D.SpaceGroup: finds the symmetry operations of a crystal.
//! \ingroup qcSymmetry
//!
//! Given the lattice vectors and the atoms of one cell, \c SpaceGroup::DetectWithin finds every operation that maps the crystal onto itself.  The group then says
//! which operations keep a site or a \f$k\f$ point in place, how they act on \f$k\f$, and which remain when the atoms have magnetic moments.
//!
//! Positions are fractional: \f$r=Af\f$, and the columns of \f$A\f$ are the lattice vectors in bohr.
//!
//! \anchor SymmetrySpaceGroup_usage
//! \par Usage
//! \include Symmetry/examples/SpaceGroup.C
export module qchem.Symmetry.Lattice_3D.SpaceGroup;
import std.compat;
export import qchem.Types;       // rvec3_t, ivec3_t, vec3_t
export import qchem.Matrix3D;    // Matrix3D, Vector3D, Determinant, Invert, operators
export import qchem.Symmetry.SymOp;   // SymOp {W|tau, sigma}: the one operation type

export namespace qchem::Symmetry::Lattice_3D
{

using qchem::Symmetry::SpinAction;
using qchem::Symmetry::SymOp;

//! \brief An atom of one cell: its kind (the atomic number, say), its fractional position, and its moment.
//!
//! \a spin is 1 or -1 for an atom whose moment points along or against the common axis, and 0 for one without a moment.  Only \c SpaceGroup::ShubnikovOps reads it.
struct AtomSite
{
    int     species;
    rvec3_t f;        //!< Fractional cell coordinates.
    int     spin = 0;
};

//! \brief A crystal's symmetry operations, found from its cell and atoms.
//!
//! On a k point an operation acts as \f$k\to W^{-\mathsf T}k\f$, so that \f$k\cdot r\f$ keeps its value.
class SpaceGroup
{
public:
    //! \brief Finds the operations.  \a tol bounds each FRACTIONAL component of an atom's miss; \c DetectWithin takes a length instead.
    //!
    //! The columns of \a A are the lattice vectors.  When the cell is not primitive, one linear part comes with several translations, and all are kept: only
    //! then is the list a group.
    static SpaceGroup Detect(const Matrix3D<double>& A,
                             const std::vector<AtomSite>& basis, double tol=1e-4);
    //! \brief Finds the operations that take every atom to within \a tolLength bohr of one of its kind.
    // Detect's box per fractional component is about |a| times looser in bohr, and uneven in a skewed cell.
    static SpaceGroup DetectWithin(const Matrix3D<double>& A, const std::vector<AtomSite>& basis, double tolLength);

    size_t Order() const {return itsOps.size();}                   //!< The number of operations.
    //! \brief The operations: an atom at \f$f\f$ goes to \f$Wf+\tau\f$, up to a lattice vector.
    //!
    //! \f$W\f$ has whole-number entries and determinant 1 or -1, the components of \f$\tau\f$ are in [0, 1), and none acts on the spin.
    const std::vector<SymOp>& Ops() const [[clang::lifetimebound]] {return itsOps;}
    bool   isSymmorphic() const;                                   //!< Is every \f$\tau\f$ zero?

    //! \brief The matrices \f$W^{-\mathsf T}\f$ that act on k points, each once.
    //! \param includeTimeReversal  Also those that lead to \f$-k\f$: without a magnetic moment the bands are the same there.
    //! \param symmorphicOnly  Only operations without a translation.  Use it when the density is averaged without the phase \f$e^{-iG\cdot\tau}\f$: fewer
    //!        operations, and still a correct sum.
    std::vector<Matrix3D<double>> ReciprocalPointOps(bool includeTimeReversal=true,
                                                     bool symmorphicOnly=false) const;

    //! \brief The operations that leave the fractional position \a f in place, up to a lattice vector.
    //!
    //! They form a group, and the number of equivalent positions is \c Order() divided by its size.  A position with no symmetry has the identity only.
    std::vector<SymOp> SiteStabilizer(const rvec3_t& f, double tol = 1e-6) const;

    //! \brief The operations that leave the k point \a kFrac in place, up to a reciprocal-lattice vector: at \f$\Gamma\f$, all of them.
    //!
    //! These act within the block of \f$k\f$; every other operation leads to another block.
    std::vector<SymOp> LittleGroup(const rvec3_t& kFrac, double tol = 1e-9) const;

    //! \brief The operations that remain when the atoms have moments (the magnetic, or Shubnikov, group).
    //!
    //! \a decorated holds the atoms of the cell with their \c AtomSite::spin.  An operation that takes each moment to an equal one is kept as it is; one that takes each to
    //! its opposite is kept with \c SpinAction::Flip; any other is dropped.  Atoms without a moment allow both, so without moments all operations are kept as they are.
    //!
    //! In an antiferromagnet whose cell is twice the chemical one, this includes the translation by half the cell with a flip: it makes the two moments equal in size.
    // Every translation is searched again here rather than tagged on Ops(): written when Detect kept one translation per W; both now keep all.
    std::vector<SymOp> ShubnikovOps(const std::vector<AtomSite>& decorated, double tol = 1e-4) const;

    Matrix3D<double> CellMatrix() const {return itsA;}
    //! \f$f=A^{-1}r\f$, with \f$r\f$ in bohr.
    rvec3_t ToFractional(const rvec3_t& r) const {return itsAinv*r;}
    //! \f$r=Af\f$, in bohr.
    rvec3_t ToCartesian (const rvec3_t& f) const {return itsA*f;}

private:
    SpaceGroup(const Matrix3D<double>& A, std::vector<SymOp> ops)
        : itsA(A), itsAinv(Invert(A)), itsOps(std::move(ops)) {}

    Matrix3D<double>          itsA;    //!< Cell matrix (columns = lattice vectors).
    Matrix3D<double>          itsAinv; //!< \f$A^{-1}\f$ (the fractional-frame converter).
    std::vector<SymOp>        itsOps;  //!< The operations.
};

//! \brief The operations that several magnetic orders share, with the same action on the spin.
//!
//! Imposing only these leaves a calculation free to choose among the orders.  An operation that flips the spin in one order and not in another is not shared.
std::vector<SymOp> CommonOps(const std::vector<std::vector<SymOp>>& groups, double tol = 1e-6);

} // namespace
