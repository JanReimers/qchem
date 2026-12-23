// File: Structure/Lattice_3D/SymmetrySnap.C  Move a cell onto the EXACT geometry of the space group it carries within a tolerance.
//! \file Structure/Lattice_3D/SymmetrySnap.C
//! \brief Move a cell onto the EXACT geometry of the space group it carries within a tolerance.
//! \ingroup qcStructure
export module qchem.Lattice_3D.SymmetrySnap;
import std.compat;
export import qchem.UnitCell;

namespace qchem {

//! \brief What \c SnapToSpaceGroup did: the snapped cell and how far it moved.
export struct SymmetrySnap
{
    UnitCell cell;                 //!< The snapped cell: same atoms in the same order, same per-site data, exact group.
    size_t   order       = 0;      //!< The group's order (every \f$\{W|\tau\}\f$ coset, centring translations included).
    double   maxAtomMove = 0.0;    //!< \f$\max_i |A'f'_i - Af_i|\f$ (bohr): every atom's Cartesian move, the cell's own change included.
    double   maxCellMove = 0.0;    //!< \f$\max_j |a'_j - a_j|\f$ (bohr): the largest lattice-vector change.
};

//! \brief SNAP a cell onto the EXACT geometry of the space group it carries within \a tolLength bohr (user ruling 2026-11-30: "I agree
//! I think we should snap.  99% of time this works towards priority 1 not against it. Especially for root(x) lattice constant relations.").
//!
//! WHY: every consumer of the group (the site-adapted Becke mesh, the imposition's star average, the k fold) needs it EXACT.  A cell
//! symmetric only to its stated digits (lane H's LiCoO₂, R-3m to 4e-9) carries Cartesian ops orthogonal only to that, and no exact
//! invariant angular rule exists for them at any degree.
//!
//! THE GROUP is \c UnitCell::DetectSpaceGroup(tolLength): the highest group the cell meets within the tolerance and that closes.
//!
//! THE METRIC: \f$M=A^\top A\f$ is averaged over the group's distinct linear parts, \f$M'=\frac1{|P|}\sum_{W\in P}W^\top MW\f$, which is
//! invariant (\f$W^\top M'W=M'\f$, so every \f$AW A^{-1}\f$ is orthogonal).  The new cell is the one nearest the old with that metric
//! and the same orientation: \f$A'=A\,M^{-1/2}M'^{1/2}\f$ (the polar factor of \f$A\f$ is kept).
//!
//! THE ATOMS: the constraints \f$Wf_i+\tau-f_{\pi(i)}=n_i\f$ (\f$\pi\f$ the op's site permutation and \f$n_i\f$ its lattice shifts, read
//! off the stated cell) are linear once \f$\tau\f$ is eliminated, by differencing every atom against the first.  The atoms move to the
//! NEAREST Cartesian point of that affine subspace, in one orthogonal projection \f$r'=r-B^+(Br-c)\f$.  So \f$\tau\f$ comes out
//! consistent with the atoms, and the snapped geometry carries the whole group exactly.  The atoms keep their stated fractional
//! coordinates under the metric change, so an already exact cell does not move at all (roundoff aside).
//!
//! CHECKED: the snapped cell is re-detected at roundoff tolerance and must give the same order; anything else is a broken invariant
//! and throws.  A cell exactly symmetric to begin with comes back unchanged to roundoff.
export SymmetrySnap SnapToSpaceGroup(const UnitCell& cell, double tolLength);

} // namespace qchem
