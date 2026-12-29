// File: Symmetry/SymOp.C  The structure-NEUTRAL symmetry operation {W|tau} (+ its spin action).
//
// Promoted out of Symmetry/Lattice_3D/Fold.C (R2.17.3, user 2026-08-07).  The struct was always
// generic -- its own doc comment said so -- but its ADDRESS was not: living in the Lattice_3D folder
// made every signature that took one crystal-specific, even where the operation itself is not.  The
// trigger was UnitCell's ops-taking CreateIntegrationMesh (now MakeMesh(cell, mp, ops)): a SITE-ADAPTED quadrature mesh is equally
// meaningful for a molecule, and only the argument's namespace said otherwise.
//
// Placement note (the qcSymmetry taxonomy): this file sits at the ROOT, above the Atom/ Molecule/
// Lattice_3D/ folders, precisely because it belongs to none of them.  That is the same reason Irrep.C
// and Spin.C are here -- the root holds what all three structure families share.
module;
//! \brief qchem.Symmetry.SymOp: one symmetry operation: a linear part, a translation, and what it does to the spin.
//! \ingroup qcSymmetry
//!
//! An operation takes \f$r\f$ to \f$Wr+\tau\f$.  The same type serves every structure, and only the axes differ:
//!
//! | structure | the axes of \f$W\f$ and \f$\tau\f$ | \f$\tau\f$ |
//! |---|---|---|
//! | crystal | the lattice vectors (fractional coordinates) | a fraction of a cell for a screw axis or a glide plane |
//! | molecule | Cartesian, about the molecule's centre | zero |
//!
//! Groups are made of these by \ref SymmetrySpaceGroup_usage "qchem.Symmetry.Lattice_3D.SpaceGroup" and \ref SymmetryPointGroup_usage "qchem.Symmetry.Molecule.PointGroup".
//!
//! \anchor SymmetrySymOp_usage
//! \par Usage
//! \include Symmetry/examples/SymOp.C
export module qchem.Symmetry.SymOp;
export import qchem.Types;       // rvec3_t
export import qchem.Matrix3D;    // Matrix3D

export namespace qchem::Symmetry
{

//! \brief What an operation does to the spin: nothing, or exchange up and down.
//!
//! In a crystal with magnetic moments an operation may be a symmetry only together with a reversal of all moments.  Folding points ignores this field: it acts on the
//! densities of the two spins, never on positions.
// COLLINEAR ONLY.  With non-collinear moments the spin part is a rotation R_s of the magnetization vector m(r) (an SU(2) matrix on the 2x2 spinor
// density), with time reversal m -> -m and a conjugation; {None, Flip} is that restricted to one axis.  When it lands this enum grows into that type, so
// no interface beyond the collinear tier should assume two scalar channels.
enum class SpinAction { None, Flip };

//! \brief The operation \f$\{W|\tau\}\f$, which takes \f$r\f$ to \f$Wr+\tau\f$, with its action on the spin.
//!
//! \f$W\f$ and \f$\tau\f$ use the axes of the space they act in: the lattice vectors for a crystal, where \f$W\f$ has whole-number entries, and Cartesian axes for a
//! molecule, where \f$\tau=0\f$ because every operation keeps the centre in place.  On a wave of index \f$m\f$ the translation gives the phase \f$e^{2\pi i\,m\cdot\tau}\f$.
//!
//! A list of these is a finite group.  The rotations of a free atom are not finite in number: its symmetry is handled by its \f$l,m\f$ labels, and by
//! \c PointRotationGroup.
struct SymOp
{
    Matrix3D<double> W;                        //!< Linear part, in the acting space's own basis.
    rvec3_t          tau;                      //!< Translation, same basis (zero for a point group).
    SpinAction       sigma = SpinAction::None; //!< What it does to the spin.
};

//! \brief The product \f$ab\f$ (\a b acts first): \f$\{W_aW_b\,|\,W_a\tau_b+\tau_a\}\f$, flipping the spin when exactly one factor does.
SymOp Compose(const SymOp& a, const SymOp& b);
//! \brief Do two linear parts agree, every entry within \a tol?  A NaN agrees with nothing.
bool  SameLinearPart(const Matrix3D<double>& a, const Matrix3D<double>& b, double tol);
//! \brief Are two CRYSTAL operations (fractional frame) the same modulo a lattice translation?  The linear parts agree within \a tolW,
//! every component of the translations within \a tolTau modulo 1, and the spin actions are equal.
bool  SameModLattice(const SymOp& a, const SymOp& b, double tolW, double tolTau);

} //namespace
