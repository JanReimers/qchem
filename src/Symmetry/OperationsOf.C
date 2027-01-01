// File: Symmetry/OperationsOf.C  A structure's operations as a list, for the one reader that still takes it.
//
// User 2026-12-31, "Small audited module" (doc/SymmetryClientsPlan.md section 3, question 3).  It is the stream fold of the collocation (case 12); the images of the orbitals
// (case 14) were the other until 2027-01-01.  scripts/audit-operations-of fails when any other production file imports this module.  Ask StructureSymmetry what the operations DO instead; the module
// goes when that case is redesigned.
module;
//! \brief qchem.Symmetry.OperationsOf: the operations of a \c StructureSymmetry as a list.
//! \ingroup qcSymmetry
//!
//! For one reader that is to be redesigned; no other code may import this module.  \ref SymmetryStructureSymmetry_usage "StructureSymmetry" answers what the operations do.
//!
//! \anchor SymmetryOperationsOf_usage
//! \par Usage
//! \include Symmetry/examples/OperationsOf.C
export module qchem.Symmetry.OperationsOf;
import std.compat;
export import qchem.Symmetry.StructureSymmetry;

export namespace qchem::Symmetry
{

//! The operations in the order of their numbers: along the lattice vectors for a crystal, Cartesian for a molecule.
const std::vector<SymOp>& OperationsOf(const StructureSymmetry& symmetry [[clang::lifetimebound]]);

} //namespace
