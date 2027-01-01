// File: Symmetry/Lattice_3D/Internal/SpaceGroup.C  The search for a crystal's operations.
//
// StructureSymmetry::Detect asks it and is what everyone else asks (user 2026-12-31, doc/SymmetryClientsPlan.md section 3): the operations of one search need not be a group.

//! \brief qchem.Symmetry.Lattice_3D.Internal.SpaceGroup: the search for the operations that map a crystal onto itself.
//! \ingroup qcSymmetry
//!
//! \ref SymmetryStructureSymmetry_usage "StructureSymmetry" makes a group of what this finds.
export module qchem.Symmetry.Lattice_3D.Internal.SpaceGroup;
import std.compat;
export import qchem.Symmetry.SymOp;   // SymOp {W|tau, sigma}

export namespace qchem::Symmetry::Lattice_3D
{

//! \brief Every operation that takes each atom to within \a tolLength bohr of one of its species, a lattice vector more or less.
//!
//! Each is tested alone, so near a symmetric geometry the list need not be a group.  The operations are along the lattice vectors, the columns of \a A: an atom at \f$f\f$
//! goes to \f$Wf+\tau\f$, with \f$W\f$ of whole numbers and the components of \f$\tau\f$ in [0, 1).  A cell that is not primitive has several \f$\tau\f$ for one \f$W\f$, and
//! all are listed.  None acts on the spin.
std::vector<SymOp> DetectSpaceGroup(const rmat3_t& A, const std::vector<int>& species, const std::vector<rvec3_t>& fractional, double tolLength);

} // namespace
