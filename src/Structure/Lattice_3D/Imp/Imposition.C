// File: Structure/Lattice_3D/Imp/Imposition.C  ResolveImposition: the run's symmetry policy, moved verbatim from the GPW
// basis factory's DetectPointOps (V-BS-SYMMETRY S1).
module qchem.Lattice_3D.Imposition;
import std.compat;
import qchem.Symmetry.Lattice_3D.SpaceGroup;   // the detected operations
import qchem.Reporting;                        // the decision reports itself

namespace qchem
{

namespace
{
bool IsMagnetic(const std::vector<int>& siteSpins) {return std::ranges::any_of(siteSpins, [](int s){return s!=0;});}

//! What the lattice detects: the space group, or with moments the magnetic (Shubnikov) one.
std::vector<Symmetry::SymOp> DetectedOps(const Lattice_3D& lat, const std::vector<int>& siteSpins)
{
    return IsMagnetic(siteSpins) ? lat.ShubnikovOps(siteSpins) : lat.GetSpaceGroup().Ops();
}

//! The operations of \a ops that \a group has, in their order: for the readers that still take a list (the stream fold, the spin pair).
std::vector<Symmetry::SymOp> InGroup(std::vector<Symmetry::SymOp> ops, const Symmetry::StructureSymmetry& group)
{
    std::erase_if(ops, [&](const Symmetry::SymOp& op){ return !group.Contains(op); });
    return ops;
}

void ReportOffMesh(const ivec3_t& N, const rvec3_t& kShift, const char* group, size_t detected, size_t kept)
{
    if (kept==detected) return;
    std::cout << "[symmetry] the k mesh " << N.x << "x" << N.y << "x" << N.z << " (shift "
              << std::format("{:g},{:g},{:g}",kShift.x,kShift.y,kShift.z) << ") keeps " << kept << " of the " << detected << " " << group
              << " ops: the other " << detected-kept << " do not map it onto itself, and rho is symmetrized only under ops its sampling has"
              << std::endl;
    report::Set("kMeshIntersection", report::json{{"group",group},{"detected",detected},{"kept",kept},{"dropped",detected-kept},
        {"kMesh",{N.x,N.y,N.z}},{"kShift",{kShift.x,kShift.y,kShift.z}},
        {"why","the imposed group is intersected with the ops that map the k mesh onto itself (R1.0r): a density symmetrized beyond its sampling is not variational"}});
}
} //anon

std::string WhyNotSubgroupOf(const Lattice_3D& lat, const std::vector<Matrix3D<double>>& W, const std::vector<int>& siteSpins)
{
    const auto stated=lat.SymmetryUnder(DetectedOps(lat, siteSpins))->Only(W);
    return stated ? std::string() : stated.Error();
}

CrystalImposition ResolveImposition(const Lattice_3D& lat, const ImpositionOptions& o)
{
    CrystalImposition imp;
    imp.options = o;
    if (!imp.Imposes())
    {
        // KAxisPlan ruling 1 (user, 2026-10-27): a free run gets symmetric NUMERICS, not a symmetric answer.
        if (o.freeMeshInvariant) imp.meshGroup=lat.SymmetryUnder(lat.GetSpaceGroup().Ops());
        // The decision reports itself one level into the caller's `symmetry` scope (D-REPORT-TREE-REVIEW D2: a free run left it `{}`).
        report::Set("imposed", "none (a free run)");
        report::Set("meshInvariantOps", imp.meshGroup ? imp.meshGroup->NumOps() : size_t(0));
        return imp;
    }
    // EVERY GROUP BELOW IS A SUBGROUP OF THE ONE ABOVE IT, each checked to be a group where it is made (qchem.Symmetry.StructureSymmetry): a star-average is a PROJECTOR only
    // over a group, and nothing checked that until a Si 2x2x2 supercell diverged from its first Fock on a set with 864 of 2304 products outside it (2026-09-07).
    const bool magnetic=IsMagnetic(o.siteSpins);
    const std::vector<Symmetry::SymOp> detectedOps=DetectedOps(lat, o.siteSpins);
    const Symmetry::StructureSymmetryPtr detected=lat.SymmetryUnder(detectedOps);

    // A STATED SUBGROUP (user ruling 2026-12-17): the detected ops whose W it lists, and no others -- the density, the fold and the mesh all see the subgroup only, so levels
    // the whole group would hold degenerate may split.  With moments its spin-flip ops leave too: a stated subgroup is spatial.
    Symmetry::StructureSymmetryPtr stated=detected;
    if (!o.subgroupW.empty())
    {
        auto only=detected->Only(o.subgroupW);
        if (!only) throw std::invalid_argument("ResolveImposition: the stated subgroup "+o.subgroupName+" is none (WhyNotSubgroupOf first): "+only.Error());
        stated=only.TakeValue();
        // The count is not the list's: a cell of N primitive cells carries each W with N translations, and the imposed group holds them all.
        std::cout << "[symmetry] IMPOSING the STATED SUBGROUP " << o.subgroupName << ": " << stated->NumOps() << " of the "
                  << detected->NumOps() << " detected ops" << std::endl;
        report::Set("subgroup", report::json{{"group",o.subgroupName},{"detected",detected->NumOps()},{"kept",stated->NumOps()}});
    }

    // THE INTERSECTION RULE (R1.0r, user ruling 2026-10-29): the imposed group is INTERSECTED with the ops that map the k mesh onto itself.  The k-sum only samples the mesh, so
    // star-averaging ρ over an op the mesh does not respect symmetrizes it beyond its sampling: the density is then not the variational one, and its forces are not dE/dR (a
    // shifted-MP Si run read 1.02 mHa low before ecc9fe23).
    const ivec3_t N=lat.GetLimits();
    const Symmetry::StructureSymmetryPtr imposed=stated->KeepingKMesh(N, o.kShift);

    // THE DENSITY gets ONLY the ops that keep the spin.  MEASURED (MnO run 37, 2026-08-11): it must NOT get the flip ops' spatial parts -- the composite star-average is applied PER
    // CHANNEL, and a sublattice-swap op is not a symmetry of ONE channel: averaging under it equalizes the channels and annihilates m MACHINE-EXACTLY at iteration 1 (the seed reads
    // m1=+0.717, the first mixed density m1=6e-14).  Each channel IS invariant under this subgroup, so that is the correct per-channel projector; the flip content is a PAIR property
    // and is enforced where the pair is in hand (the spin-pair projection, the XC engine's (ρ,m) star-average).
    const Symmetry::StructureSymmetryPtr perChannel=imposed->SpinPreserving();
    imp.densityGroup=perChannel->MakeStarGroup();

    // THE k FOLD, and the group a k-sum outside the density (the +U occupations) is completed over: the ops without a translation (doc/GPWPlan1.md item 3).  They map each spin
    // channel onto ITSELF, so its bands obey ε(Uk)=ε(k), and the fold is exact per channel (lane H 2026-12-11).  Without moments it is taken BEFORE the cut to the k mesh: the fold
    // skips an op that takes a point off the mesh, and a consumer that completes a k-sum over it asks KeepingKMesh first (the +U factory).
    imp.kFold=(magnetic ? perChannel : stated)->WithoutTranslation();

    imp.meshGroup=imp.averagedGroup=imposed;
    imp.directDensity=InGroup(detectedOps, *perChannel);
    if (magnetic)
    {
        // The PAIR projection needs every op to map the one block onto itself with no Bloch phase: a single unshifted Γ block.  A multi-k magnetic run keeps the per-channel
        // projection the density carries.
        if (N==ivec3_t(1,1,1) && o.kShift==rvec3_t(0,0,0)) imp.spinPairOps=InGroup(detectedOps, *imposed);
        std::cout << "[symmetry] IMPOSING the SHUBNIKOV group of the declared ordering: "
                  << imposed->NumOps() << " ops (" << perChannel->NumOps()
                  << " spatial + " << imposed->NumOps()-perChannel->NumOps() << " spin-flip; the grey group would erase the order)" << std::endl;
    }
    ReportOffMesh(N, o.kShift, magnetic ? "Shubnikov" : "spatial", stated->NumOps(), imposed->NumOps());
    report::Set("imposed", magnetic ? "Shubnikov" : "spatial");
    report::Set("ops", imposed->NumOps());
    if (magnetic) report::Set("densityOps", perChannel->NumOps());
    return imp;
}

} // namespace qchem
