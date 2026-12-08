// File: Calculation/Imp/PartitionPolicy.C  The site partition's refusals (qchem.PartitionPolicy).
module qchem.PartitionPolicy;
import qchem.Policy;
import qchem.PeriodicTable;   // GetBraggSlaterRadius, GetSymbol

namespace qchem::policy
{

void RequirePartitionRadii(const qcMesh::MeshParams& mp, const std::vector<int>& Z)
{
    if (mp.partition.shift==qcMesh::PartitionShift::None) return;
    std::string missing;
    std::set<int> seen;
    for (int z : Z)
        if (seen.insert(z).second && !thePeriodicTable().GetBraggSlaterRadius(size_t(z)))
            missing+=(missing.empty() ? "" : ", ")+thePeriodicTable().GetSymbol(size_t(z));
    if (missing.empty()) return;
    Refuse("PartitionRadii", "the size-adjusted site partition on a structure holding "+missing,
           "it needs each element's Bragg-Slater radius (J. C. Slater, J. Chem. Phys. 41, 3199 (1964); "
           "src/Common/Data/bragg_slater_radii.json), and the table has none for "+missing+" -- To fix this, please state "
           "mesh.partition shift None (or a partition without a size adjustment)");
}

std::optional<std::string> PartitionForcesRefusal(const qcMesh::MeshParams& mp)
{
    if (mp.partition.normalisation!=qcMesh::PartitionNormalisation::Laqua) return std::nullopt;
    const std::string why=
        "forces / stress on the Laqua-normalised site partition: its min(R_cut, R_ij) has a kink at R_ij = R_cut, so the weights' geometry "
        "derivative (the grid response) jumps where a pair crosses R_cut (user ruling 2026-12-08: refused on geometry runs for now) -- To "
        "fix this, please state mesh.partition normalisation Plain (\"Becke\", \"SSF\", \"BeckeSizeAdjusted\" or \"TreutlerAhlrichs\")";
    Report("PartitionForces", "forces / stress refused: the Laqua normalisation's kink", Verdict::Refuse, why);
    return why;
}

void PeriodicPartitionCost(const qcMesh::MeshParams& mp)
{
    if (mp.partition.shift==qcMesh::PartitionShift::None) return;
    const bool becke=mp.partition.shift==qcMesh::PartitionShift::BraggSlater;
    Report("PartitionPeriodicCost", "the size-adjusted site partition on a periodic structure: run, and warned", Verdict::Warn,
           std::string("a size adjustment widens the periodic image gather (its bound holds one factor per image): measured on a Na/F cell at "
                       "eps 1e-6, ")+(becke ? "x27" : "x9.4")+" the images per point of the unshifted partition, in the mesh build and every site "
                       "share -- the answer is right, the cost is that much higher.  To fix this, please state mesh.partition shift None "
                       "(the unshifted partition) if the cost matters more than the size adjustment");
}

} // namespace qchem::policy
