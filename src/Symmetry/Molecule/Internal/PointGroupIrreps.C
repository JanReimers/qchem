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

//! \brief What the functions of an irrep do about the group's main axis: under a turn by \f$\phi\f$ they change as \f$e^{\pm i\Lambda\phi}\f$.
//!
//! When the group turns by no less than \f$2\pi/n\f$, it cannot tell \f$\Lambda\f$ from \f$n-\Lambda\f$ and from \f$n+\Lambda\f$: this is the smallest.  Where the main axis
//! turns only together with a reflection, S4 for example, the number counts that operation.
struct AxialNumber
{
    int                 Λ=0;      //!< \f$|m_l|\f$ about the axis
    std::optional<bool> even;     //!< g or u, of a group with an inversion
    std::optional<bool> mirrors;  //!< of an irrep with one partner: does the mirror that holds both axes leave its functions as they are, or reverse them?  Σ+ or Σ-.  Empty without such a mirror
};

struct NamedIrrep
{
    std::string                name;
    IrrepMatrices<double>      matrices;
    std::optional<AxialNumber> axial;   //!< empty for the cubic and icosahedral groups, which have no main axis
};

//! \brief The irreps of the group \a ops of Cartesian rotations and reflections, in the order of the usual tables: g before u, ' before '', then A, B, E, T, G, H.
//!
//! The names refer to axes: \a z is the axis of highest order, of a cubic or icosahedral group any direction, and of Cs the mirror's normal.  \a x is a two-fold axis of a group
//! D_n, D_nh or D_nd, and lies in a mirror plane of C_nv.  Both are unit vectors, perpendicular to each other.  A pair of conjugate irreps has one name, E.
//! Throws \c std::logic_error when \a ops is not a group, and when wrong axes give two irreps one name.
std::vector<NamedIrrep> PointGroupIrreps(const std::vector<rmat3_t>& ops, const rvec3_t& z, const rvec3_t& x);

} //namespace
