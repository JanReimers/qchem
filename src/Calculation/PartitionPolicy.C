// File: Calculation/PartitionPolicy.C  The SITE PARTITION's refusals, policies of the policy layer (user rulings 2026-12-08; the partition
//! \file Calculation/PartitionPolicy.C
//! \brief The SITE PARTITION's refusals, policies of the policy layer (user rulings 2026-12-08; the partition classes are
//! qchem.Mesh.BeckePartition's, the recipe's tags qchem.Mesh.Recipe's PartitionRecipe).
//! \ingroup qchem
// classes are qchem.Mesh.BeckePartition's, the recipe's tags qchem.Mesh.Recipe's PartitionRecipe).  Each files its own `policy` row.
export module qchem.PartitionPolicy;
import std.compat;
import qchem.Mesh.Recipe;   // MeshParams, PartitionRecipe

export namespace qchem::policy
{
    //! \brief POLICY PartitionRadii: a size-adjusted partition (shift BraggSlater or TreutlerAhlrichs) needs every element's Bragg-Slater
    //! radius, and the table lacks some (the noble gases, At, Fr, Z > 95: src/Common/Data/bragg_slater_radii.json).  REFUSES a structure
    //! of atomic numbers \a Z holding one, naming the elements (never a guessed radius).  Silent otherwise, and for an unshifted partition.
    //! THROWS \c policy::Refused.
    void RequirePartitionRadii(const qcMesh::MeshParams& mp, const std::vector<int>& Z);
    //! \brief POLICY PartitionForces (user ruling 2026-12-08, "a) refuse on geometry runs for now"): Laqua's normalisation divides by
    //! min(R_cut, R_ij), which has a kink at R_ij = R_cut, so the weights' geometry derivative -- the forces' and the stress's grid
    //! response -- jumps where a pair crosses R_cut.  A run that asks for forces or stress with it is REFUSED: the reason is filed as a
    //! row and returned (the caller's Outcome carries it).  Empty, and nothing filed, for every other partition.  An energy run keeps
    //! the paper's exact min().  (The smoothed minimum is OpenWork's parked row: our own variant, its own name.)
    std::optional<std::string> PartitionForcesRefusal(const qcMesh::MeshParams& mp);
    //! \brief POLICY PartitionPeriodicCost: WARN AND RUN.  A size adjustment widens the periodic gather: its admission bound holds one
    //! factor per image, and a shifted pair's factor reaches farther, so the gather keeps more images per point.  The warning quotes the
    //! MEASURED mesh-build time per point against the unshifted partition's (doc/Records/PartitionTable.md §5, 2026-12-09, under the tight
    //! bound): Bragg-Slater ×9-13 (MgO unsettled in 2 h, up to ×39), Treutler-Ahlrichs ×3-7; Laqua's normalisation alone changes nothing.
    //! The answer is right; the build costs that much more.  Files the row on a solid only (a molecule has no image gather); silent for no shift.
    void PeriodicPartitionCost(const qcMesh::MeshParams& mp);
}
