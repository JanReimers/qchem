// File: Symmetry/Lattice_3D/Internal/BZReduction.C  Irreducible-BZ reduction of a Monkhorst-Pack mesh.
//
// Tier A of the space-group plan (doc/OldPlans/SpaceGroupPlan.md): fold a uniform Monkhorst-Pack
// k-mesh under the crystal point group (+ time reversal) into its irreducible wedge, with
// symmetry weights.  Reduction is EXACT: every k-resolved integrand obeys f(Uk)=f(k), so
// keeping one representative per star with weight |star|/N leaves the BZ sum unchanged.
//
// Takes the reciprocal-space integer ops directly (from SpaceGroup::ReciprocalPointOps) so
// this stays free of qcStructure -- the KMesh <-> IBZ adapter lives in the caller.

//! \brief qchem.Symmetry.Lattice_3D.Internal.BZReduction: reduces a regular k mesh under a list of operations.  \c StructureSymmetry::IrreducibleKPoints calls it.
//! \ingroup qcSymmetry
//!
//! An energy band has one value on every k point of a star, so one point per star is enough, with the size of the star as its weight.  The sum over the mesh does
//! not change.
export module qchem.Symmetry.Lattice_3D.Internal.BZReduction;
import std.compat;
export import qchem.Symmetry.Lattice_3D.IBZMesh;   // IBZMesh, the result
export import qchem.Matrix3D;                      // Matrix3D

export namespace qchem::Symmetry::Lattice_3D
{

//! \brief Reduce a Monkhorst-Pack grid to its irreducible wedge under the given reciprocal
//! ops.  Grid loop order matches \c KMesh (ix outer, iz inner).  An op that does not map the
//! grid onto itself (shift-incompatible) is skipped -- correctness is preserved, folding is
//! merely reduced.
IBZMesh ReduceToIBZ(const ivec3_t& N, const rvec3_t& shift,
                    const std::vector<Matrix3D<double>>& reciprocalOps);

} // namespace
