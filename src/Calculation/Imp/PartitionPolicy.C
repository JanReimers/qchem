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

//! THE MEASURED GATHER COST of a size adjustment on a periodic structure: the mesh build's wall time PER POINT, against the unshifted
//! partition's on the same cell.  A MEASUREMENT RECORD, not a bound and not a prediction: the warning quotes it, nothing computes with it.
//! MEASURED 2026-12-09 (doc/Records/PartitionTable.md §5; Γ, LDA, eps 1e-5, the rigorous tight P-set bound a3e0bf80e; plain and SSF cells):
//!   Bragg-Slater:      NaF ×9, SiC ×10.6, SiC SSF ×13.3; MgO did not settle in 2 h (its last build, audit included, up to ×39, SSF ×78);
//!   Treutler-Ahlrichs: SiC ×2.8, MgO ×3.9, NaF ×4, SiC SSF ×4.9, MgO SSF ×6.7.
//! (It replaces the loose bound's image counts, ×27 / ×9.4 on NaF, which the tight bound retired.)  Restate it when the record grows.
struct GatherCostRecord
{
    double      low, high;   //!< the range over the cells where the run settled
    const char* cells;       //!< where, and what lies outside the range
};
constexpr GatherCostRecord kBraggSlaterGatherCost     {9.0, 13.3, "NaF, SiC; MgO did not settle in 2 h, its last build up to x39"};
constexpr GatherCostRecord kTreutlerAhlrichsGatherCost{2.8,  6.7, "NaF, SiC, MgO"};

void PeriodicPartitionCost(const qcMesh::MeshParams& mp)
{
    if (mp.partition.shift==qcMesh::PartitionShift::None) return;
    const bool bragg=mp.partition.shift==qcMesh::PartitionShift::BraggSlater;
    const GatherCostRecord& c= bragg ? kBraggSlaterGatherCost : kTreutlerAhlrichsGatherCost;
    std::ostringstream os; os<<std::fixed<<std::setprecision(1);
    os<<"a size adjustment widens the periodic image gather (a shifted pair's factor reaches farther, so more images stay in it): the "
      <<(bragg ? "Bragg-Slater" : "Treutler-Ahlrichs")<<" mesh build measured x"<<c.low<<"-"<<c.high<<" the unshifted partition's time per "
      "point ("<<c.cells<<"; doc/Records/PartitionTable.md section 5) -- the answer is right, the cost is that much higher.  To fix this, "
      "please state mesh.partition shift None (the unshifted partition) if the cost matters more than the size adjustment";
    Report("PartitionPeriodicCost", "the size-adjusted site partition on a periodic structure: run, and warned", Verdict::Warn, os.str());
}

} // namespace qchem::policy
