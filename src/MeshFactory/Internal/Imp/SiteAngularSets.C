// File: MeshFactory/Internal/Imp/SiteAngularSets.C  The build of the sets, and the memo.
module qchem.MeshFactory.Internal.SiteAngularSets;
import std.compat;
import qchem.MeshFactory.SymmetrizeMesh; // MakeInvariantAngularMesh + FoldPointsPeriodic + MakeInvariant (the §6a imposed builds)
import qchem.Reporting;      // the meshes' fields, one level into the caller's report scope (inert when no run is open)
import qchem.Timing;      // the timing ledger
import qchem.Vector3D;   // norm(rvec3_t)
import qchem.Structure;  // Site

namespace qchem
{

static Outcome<SiteAngularSets, qcMesh::AngularRuleMissing> BuildSiteAngularSets(const UnitCell& cell, int L, const Symmetry::StructureSymmetry& group,
                                                                                std::optional<qcMesh::MeshInvariance> why)
{
    namespace SL = Symmetry::Lattice_3D;
    // Every BUILD is charged here, the degree probe's and the mesh's alike (a memo hit charges nothing): the bucket counts what was built.
    qchem::report::Timed timed("setup: site-adapted angular sets (W2b)");
    std::vector<rvec3_t> F;                         // fractional atom sites
    for (const Site& a : cell.Sites()) F.push_back(cell.ToFractional(a.R));
    const auto found=cell.DetectSymmetry(group, 1e-6*cell.GetMaximumCellEdge());   // on THIS cell's atoms
    if (!found) throw std::logic_error("the site-adapted Becke mesh: the imposed group does not fit the cell's atoms: "+found.Error());
    const Symmetry::SymmetryRelatedAtoms& atoms=**found;

    // The mixed rule's ATOM-SPECIFIC bad-direction list (§6a W2): the atom's actual bond directions
    // -- unit vectors to its nearest-neighbour images (first CoordinationSphere, 5% width; the +-1 cell range
    // covers the nearest neighbour of any reasonable primitive cell).  Only these are poison for a
    // quadrature direction; special orbits pointing BETWEEN bonds stay admissible.
    auto bondDirs = [&](const rvec3_t& fr)
    {
        const rvec3_t r0 = cell.ToCartesian(fr);
        std::vector<std::pair<double,rvec3_t>> nb;
        double dmin = 1e300;
        for (const Site& a : cell.Sites())
            for (int i = -1; i <= 1; ++i)
                for (int j = -1; j <= 1; ++j)
                    for (int k = -1; k <= 1; ++k)
                    {
                        rvec3_t dR = a.R + cell.ToCartesian(rvec3_t(i,j,k)) - r0;
                        double  d  = norm(dR);
                        if (d < 1e-6) continue;          // the atom itself
                        nb.push_back({d, dR/d});
                        if (d < dmin) dmin = d;
                    }
        std::vector<rvec3_t> dirs;
        for (const auto& [d, u] : nb) if (d < dmin*1.05) dirs.push_back(u);
        return dirs;
    };

    std::vector<qcMesh::AngularMesh> ang(F.size());
    std::vector<std::vector<Matrix3D<double>>> stab(F.size());
    for (size_t rep = 0; rep < F.size(); ++rep)
    {
        if (atoms.RepresentativeOf(rep)!=rep) continue;
        const std::vector<Matrix3D<double>> siteOps=atoms.RotationsAbout(rep);
        stab[rep] = siteOps;
        auto built=TryInvariantAngularMesh(siteOps, L, bondDirs(F[rep]));
        if (!built)
            {
                // The builder's failure, said for THIS site and THIS run's cause.  The commonest one measured (lane H's LiCoO2, 2026-11-29): a
                // lattice that carries its group only to the digits a deck states.  The Cartesian site ops A W A^-1 are then orthogonal only
                // to that, the orbit sums are not exactly invariant, and no positive rule meets the moments: even L=29 fails at 3.6e-9.
                double orthErr=0.0;
                for (const auto& R : siteOps)
                {
                    const Matrix3D<double> RtR=Transpose(R)*R;
                    for (int i=0;i<3;i++) for (int j=0;j<3;j++) orthErr=std::max(orthErr, std::fabs(RtR(i,j)-(i==j ? 1.0 : 0.0)));
                }
                std::ostringstream os;
                os<<"the site-adapted Becke mesh: atom "<<rep<<" (site group of "<<siteOps.size()<<" ops) has no positive exact angular rule "
                  <<"of degree "<<L<<"; its Cartesian ops are orthogonal to "<<std::scientific<<std::setprecision(1)<<orthErr<<" (max |R^T R - I|)";
                if (orthErr>1e-12) os<<" -- the cell carries its symmetry group only to that, so state the lattice vectors to full precision";
                os<<".  "<<(!why ? "" : *why==qcMesh::MeshInvariance::ImposedSymmetry ? "Or lower mesh.angularDegree, or run without imposeSymmetry."
                                                                                        : "Or build the plain mesh on this FREE run (solid.meshSymmetric false), or lower xcMesh.angularDegree.")
                  <<"  ("<<built.Error()<<")";
                return Outcome<SiteAngularSets, qcMesh::AngularRuleMissing>::Fail({L, int(rep), os.str()});
            }
        const qcMesh::Mesh& aq=built.Value();
        for (size_t mi = rep; mi < F.size(); ++mi)
        {
            if (atoms.RepresentativeOf(mi)!=rep) continue;
            const Matrix3D<double>& Rrot = atoms.RotationFromRepresentative(mi);
            rvec3vec_t d(aq.size());
            rvec_t     w(aq.size());
            for (size_t i = 0; i < aq.size(); ++i) {d[i] = Rrot*aq.Points()[i]; w[i] = aq.Weights()[i];}
            ang[mi] = qcMesh::AngularMesh(std::move(d), std::move(w));
        }
    }
    return Outcome<SiteAngularSets, qcMesh::AngularRuleMissing>::Ok({std::move(ang), *found, std::move(stab)});
}

std::shared_ptr<const SiteAngularSets> SiteAngularSetMemo::Find(int L, const Symmetry::StructureSymmetry& group) const
{
    for (const auto& [degree, sets] : itsEntries) if (degree==L && sets->atoms->SameOperations(group)) return sets;
    return nullptr;
}
void SiteAngularSetMemo::Keep(int L, std::shared_ptr<const SiteAngularSets> sets) {itsEntries.push_back({L, std::move(sets)});}

Outcome<std::shared_ptr<const SiteAngularSets>, qcMesh::AngularRuleMissing> SiteAngularSetsAt(const UnitCell& cell, int L,
                                                                                                     const Symmetry::StructureSymmetry& group,
                                                                                                     std::optional<qcMesh::MeshInvariance> why,
                                                                                                     SiteAngularSetMemo* memo)
{
    using O=Outcome<std::shared_ptr<const SiteAngularSets>, qcMesh::AngularRuleMissing>;
    std::unique_lock<std::mutex> held;
    if (memo)
    {
        held=std::unique_lock<std::mutex>(memo->lock);
        if (auto found=memo->Find(L, group)) return O::Ok(std::move(found));
    }
    auto built=BuildSiteAngularSets(cell, L, group, why);
    if (!built) return O::Fail(built.Error());
    auto sets=std::make_shared<const SiteAngularSets>(built.TakeValue());
    if (memo) memo->Keep(L, sets);
    return O::Ok(std::move(sets));
}

} //namespace qchem
