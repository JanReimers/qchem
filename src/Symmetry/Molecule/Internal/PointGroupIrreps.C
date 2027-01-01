// File: Symmetry/Molecule/Internal/PointGroupIrreps.C  The irreps of a point group, and their usual names.
//
// The names are Mulliken's, by his rules (J. Chem. Phys. 23, 1997 (1955)).  tests/PointGroupIrrepsUT.C has the usual tables' lists for 40 groups.

//! \brief qchem.Symmetry.Molecule.Internal.PointGroupIrreps: every irrep of a point group, named A1, B2g, E', T2, ...
//! \ingroup qcSymmetry
//!
//! The operations are all it needs: their products give one matrix of zeros and ones per operation, and every irrep is in those.
export module qchem.Symmetry.Molecule.Internal.PointGroupIrreps;
import std.compat;
export import qchem.Symmetry.IrrepBlocks;   // IrrepMatrices

export namespace qchem::Symmetry::Molecule
{

struct NamedIrrep
{
    std::string           name;
    IrrepMatrices<double> matrices;
};

//! \brief The irreps of the group \a ops of Cartesian rotations and reflections, in the order of the usual tables: g before u, ' before '', then A, B, E, T, G, H.
//!
//! The names refer to axes: \a z is the axis of highest order, of a cubic or icosahedral group any direction, and of Cs the mirror's normal.  \a x is a two-fold axis of a group
//! D_n, D_nh or D_nd, and lies in a mirror plane of C_nv.  Both are unit vectors, perpendicular to each other.  A pair of conjugate irreps has one name, E.
//! Throws \c std::logic_error when \a ops is not a group, and when wrong axes give two irreps one name.
std::vector<NamedIrrep> PointGroupIrreps(const std::vector<rmat3_t>& ops, const rvec3_t& z, const rvec3_t& x);

} //namespace
