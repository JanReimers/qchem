// File: Structure/Lattice_3D/Imp/Imposition.C  ResolveImposition: the run's symmetry policy, moved verbatim from the GPW
// basis factory's DetectPointOps (V-BS-SYMMETRY S1).
module qchem.Lattice_3D.Imposition;
import std.compat;
import qchem.Symmetry.Lattice_3D.Fold;   // RequireClosedGroup (the imposition gate), MapsMeshOntoItself
import qchem.Matrix3D;                   // Transpose (the G-index scatter U = W^T)
import qchem.Reporting;                  // report::Timed -- the XC-mesh buckets (ParallelAndOraclePlan 1.1(b))
import qchem.Timing;      // the timing ledger

namespace qchem
{

// The density's star-average group, from the closed {W|τ} set the gate just checked (null = trivial {E}).  It holds the DIRECT
// ops; a G-space field derives its index map W^T itself (Symmetry::Lattice_3D::ImageOfGIndex), so no reciprocal copy travels.
static std::shared_ptr<const Symmetry::StarGroup> DensityGroupOf(const std::vector<Symmetry::Lattice_3D::DirectOp>& direct)
{
    if (direct.empty()) return nullptr;
    std::vector<Symmetry::SymOp> ops;
    ops.reserve(direct.size());
    for (const auto& op : direct) ops.push_back({op.W, op.tau});
    return std::make_shared<const Symmetry::StarGroup>(std::move(ops));
}

// THE k FOLD AND ITS GROUP, from ONE list (lane H 2026-12-11): the τ=0 ops of the imposed, mesh-respecting group (W-only guard,
// doc/GPWPlan1.md item 3), as DIRECT linear parts \c foldDirect, and their reciprocal partners U=(W^-1)^T plus time reversal as \c recipFold.
// A k-summed quantity the density star-average does not reach (the +U occupation n, a sum of per-block projections) is completed over
// foldDirect, so the fold and its completion are one group by construction.
static void SetFold(CrystalImposition& ops, const std::vector<Matrix3D<double>>& W)
{
    auto same=[](const Matrix3D<double>& a, const Matrix3D<double>& b)
    {
        for (int i=0;i<3;i++) for (int j=0;j<3;j++) if (std::fabs(a(i,j)-b(i,j))>1e-9) return false;
        return true;
    };
    auto add=[&](std::vector<Matrix3D<double>>& v, const Matrix3D<double>& m){ for (const auto& e : v) if (same(e,m)) return; v.push_back(m); };
    for (const auto& w : W)
    {
        add(ops.foldDirect, w);
        const Matrix3D<double> u=Transpose(Invert(w));
        add(ops.recipFold, u);
        add(ops.recipFold, -1.0*u);   // time reversal k -> -k (each collinear spin channel is real in r)
    }
    // THE IMPOSITION GATE on the fold itself: a k-sum completed by averaging over foldDirect is exact only over a GROUP.
    std::vector<Symmetry::Lattice_3D::SymOp> g;
    for (const auto& w : ops.foldDirect) g.push_back({w, rvec3_t(0,0,0)});
    Symmetry::Lattice_3D::RequireClosedGroup(g, "crystal imposition (the k fold's symmorphic subgroup)");
}
//! τ is a LATTICE translation (0 mod 1 in each fractional component): the op is {W|0} up to a translation, i.e. symmorphic about this origin.
//! Modulo 1, not literally 0: a Shubnikov op's τ is not reduced (a literal test dropped {W|(1,0,0)} and left the fold set open).
static bool Tau0(const rvec3_t& t)
{
    auto lat=[](double x){ return std::fabs(x-std::round(x))<1e-9; };
    return lat(t.x) && lat(t.y) && lat(t.z);
}

static bool SameW(const Matrix3D<double>& a, const Matrix3D<double>& b)
{
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) if (std::fabs(a(i,j)-b(i,j))>1e-6) return false;   // W is integer
    return true;
}
static bool InSubgroup(const std::vector<Matrix3D<double>>& sub, const Matrix3D<double>& W)
{
    if (sub.empty()) return true;   // no stated subgroup: every detected op
    for (const auto& s : sub) if (SameW(s,W)) return true;
    return false;
}

std::string WhyNotSubgroupOf(const Lattice_3D& lat, const std::vector<Matrix3D<double>>& W, const std::vector<int>& siteSpins)
{
    namespace SL = qchem::Symmetry::Lattice_3D;
    const bool magnetic=std::any_of(siteSpins.begin(), siteSpins.end(), [](int s){return s!=0;});
    std::vector<Matrix3D<double>> have;
    if (magnetic) { for (const auto& op : lat.ShubnikovOps(siteSpins)) if (op.sigma==SL::SpinAction::None) have.push_back(op.W); }
    else for (const auto& op : lat.GetSpaceGroup().DirectOps()) have.push_back(op.W);
    for (size_t i=0;i<W.size();i++)
    {
        bool found=false; for (const auto& h : have) if (SameW(h,W[i])) { found=true; break; }
        if (!found) return "its operation #"+std::to_string(i+1)+" is not an operation of the cell's "+std::string(magnetic ? "magnetic (Shubnikov, spin-preserving) " : "")
                           +"group (with any fractional translation)";
    }
    for (const auto& a : W) for (const auto& b : W)
        if (!InSubgroup(W, a*b)) return "its operations are not closed under products";
    return {};
}

CrystalImposition ResolveImposition(const Lattice_3D& lat, const ImpositionOptions& o)
{
    namespace SL = qchem::Symmetry::Lattice_3D;
    const SL::SpaceGroup& sg = lat.GetSpaceGroup();

    CrystalImposition ops;
    ops.options = o;
    ops.policy.impose = o.imposeSymmetry ? SL::SymmetryPolicy::Impose::FullGroup
                                         : SL::SymmetryPolicy::Impose::None;
    if (!ops.policy.Imposes())
    {
        // KAxisPlan ruling 1 (user, 2026-10-27): a free run gets symmetric NUMERICS, not a symmetric answer.
        if (o.freeMeshInvariant)
            for (const auto& op : sg.DirectOps()) ops.meshInvariance.push_back({op.W, op.tau});
        // The decision reports itself one level into the caller's `symmetry` scope (D-REPORT-TREE-REVIEW D2: a free run left it `{}`).
        report::Set("imposed", "none (a free run)");
        report::Set("meshInvariantOps", ops.meshInvariance.size());
        return ops;
    }

    // THE INTERSECTION RULE (R1.0r, user ruling 2026-10-29): the imposed group is the detected group (spatial or Shubnikov)
    // INTERSECTED with the ops that map the k mesh onto itself.  The k-sum only samples the mesh, so star-averaging ρ over an op
    // the mesh does not respect symmetrizes it beyond its sampling: the density is then not the variational one, and its forces
    // are not dE/dR (a shifted-MP Si run read 1.02 mHa low before ecc9fe23).  The ops that map a mesh onto itself form a group,
    // so the intersection of two groups is a group and the imposition gate below still holds.  When it drops ops it reports
    // itself, one level into the caller's scope.
    const ivec3_t N=lat.GetLimits();
    auto offMesh=[&](const Matrix3D<double>& W){ return !SL::MapsMeshOntoItself(Transpose(W),N,o.kShift); };   // U = W^T
    auto reportDropped=[&](const char* group, size_t detected, size_t dropped)
    {
        if (dropped==0) return;
        std::cout << "[symmetry] the k mesh " << N.x << "x" << N.y << "x" << N.z << " (shift "
                  << std::format("{:g},{:g},{:g}",o.kShift.x,o.kShift.y,o.kShift.z) << ") keeps " << detected-dropped << " of the " << detected << " " << group
                  << " ops: the other " << dropped << " do not map it onto itself, and rho is symmetrized only under ops its sampling has"
                  << std::endl;
        report::Set("kMeshIntersection", report::json{{"group",group},{"detected",detected},{"kept",detected-dropped},{"dropped",dropped},
            {"kMesh",{N.x,N.y,N.z}},{"kShift",{o.kShift.x,o.kShift.y,o.kShift.z}},
            {"why","the imposed group is intersected with the ops that map the k mesh onto itself (R1.0r): a density symmetrized beyond its sampling is not variational"}});
    };

    const bool magnetic = [&]{ for (int s : o.siteSpins) if (s!=0) return true; return false; }();
    if (magnetic)
    {
        ops.magneticDirect = lat.ShubnikovOps(o.siteSpins);
        // A STATED SUBGROUP keeps the spin-preserving ops whose W it lists; the spin-flip ops leave with it (a stated subgroup is spatial).
        if (!o.subgroupW.empty())
            std::erase_if(ops.magneticDirect, [&](const SL::SymOp& op){ return op.sigma!=SL::SpinAction::None || !InSubgroup(o.subgroupW, op.W); });
        const size_t nShubnikov=ops.magneticDirect.size();
        const size_t nOff=std::erase_if(ops.magneticDirect, [&](const SL::SymOp& op){ return offMesh(op.W); });
        size_t nFlip=0; for (const auto& op : ops.magneticDirect) if (op.sigma==SL::SpinAction::Flip) nFlip++;
        std::cout << "[symmetry] IMPOSING the SHUBNIKOV group of the declared ordering: "
                  << ops.magneticDirect.size() << " ops (" << ops.magneticDirect.size()-nFlip
                  << " spatial + " << nFlip << " spin-flip; the grey group would erase the order)" << std::endl;
        reportDropped("Shubnikov", nShubnikov, nOff);
        // The density faces get ONLY the σ=None (sublattice-preserving) subgroup.  MEASURED (MnO run 37, 2026-08-11): they must
        // NOT get the flip ops' spatial parts -- the composite star-average is applied PER CHANNEL (each channel's
        // Project symmetrizes ITSELF, and the ρ̃ MIXER consumes the channels separately through exactly
        // those faces), and a sublattice-swap op is not a symmetry of ONE channel: averaging under it equalizes the channels
        // and annihilates m MACHINE-EXACTLY at iteration 1 (the seed reads m1=+0.717, the first mixed density m1=6e-14).
        // Each channel IS invariant under the σ=None subgroup, so that is the correct per-channel projector; the flip content
        // is a PAIR property and is enforced where the pair is in hand (the spin-pair projection, the XC engine's (ρ,m)
        // star-average under the full σ-carrying set).  A PARTIAL projector is legal (folding merely reduced, never wrong).
        // ★ THE IMPOSITION GATE (doc/SymmetryUpgradePlan.md "SUPERCELLS", 2026-09-07): a star-average is a PROJECTOR only if
        // its op set is a GROUP, and nothing checked that until a Si 2x2x2 supercell diverged from its first Fock on a set with
        // 864 of 2304 products outside it.  Closure, NOT completeness -- the σ=None subgroup below is a legal partial projector.
        SL::RequireClosedGroup(ops.magneticDirect, "crystal imposition (Shubnikov group)");
        for (const auto& op : ops.magneticDirect)
            if (op.sigma==SL::SpinAction::None) ops.directDensity.push_back({op.W, op.tau});
        ops.densityGroup=DensityGroupOf(ops.directDensity);
        // The PAIR projection needs every op to map the one block onto itself with no Bloch phase: a single unshifted Γ block.
        // A multi-k magnetic run keeps the partial (σ=None) projection the density faces carry.
        if (lat.GetLimits()==ivec3_t(1,1,1) && o.kShift==rvec3_t(0,0,0)) ops.spinPairOps=ops.magneticDirect;
        // k-fold under the σ=None subgroup (lane H 2026-12-11; it was Γ-only, so a multi-k magnetic run kept its full mesh): every such op
        // maps each spin channel onto ITSELF, so each channel's bands obey ε_σ(Uk)=ε_σ(k), and collinear channels are real in r, so
        // ε_σ(-k)=ε_σ(k).  The fold is exact per channel, with the same subgroup that already star-averages each channel's density.
        // A spin-flip op would map ↑ at k onto ↓ at Uk: it pairs channels and is not used to fold (folding merely reduced, never wrong).
        {
            std::vector<Matrix3D<double>> W;
            for (const auto& op : ops.magneticDirect) if (op.sigma==SL::SpinAction::None && Tau0(op.tau)) W.push_back(op.W);
            SetFold(ops, W);
        }
        report::Set("imposed", "Shubnikov");
        report::Set("ops", ops.magneticDirect.size());
        report::Set("densityOps", ops.directDensity.size());
        return ops;
    }
    ops.directDensity = sg.DirectOps();                                        // density: {W|τ}
    // A STATED SUBGROUP (user ruling 2026-12-17): the detected ops whose W it lists, and no others -- the density, the fold and the mesh
    // all see the subgroup only, so levels the whole group would hold degenerate may split.
    if (!o.subgroupW.empty())
    {
        const size_t nDetected=ops.directDensity.size();
        std::erase_if(ops.directDensity, [&](const auto& op){ return !InSubgroup(o.subgroupW, op.W); });
        // Counted by LINEAR PART: a cell of N primitive cells carries each W with N translations, and the imposed group holds them all.
        const size_t nFound=std::ranges::count_if(o.subgroupW, [&](const Matrix3D<double>& W)
            { return std::ranges::any_of(ops.directDensity, [&](const auto& op){ return SameW(op.W, W); }); });
        if (nFound!=o.subgroupW.size())
            throw std::invalid_argument("ResolveImposition: the stated subgroup "+o.subgroupName+" lists "+std::to_string(o.subgroupW.size())
                                        +" operations, of which the cell's group holds "+std::to_string(nFound)+" (WhyNotSubgroupOf first)");
        std::cout << "[symmetry] IMPOSING the STATED SUBGROUP " << o.subgroupName << ": " << ops.directDensity.size() << " of the "
                  << nDetected << " detected ops" << std::endl;
        report::Set("subgroup", report::json{{"group",o.subgroupName},{"detected",nDetected},{"kept",ops.directDensity.size()}});
    }
    // The k-sum only respects the mesh-symmetry SUBGROUP (a shifted fcc MP mesh is not Oh-invariant), and the fold above
    // already uses just that subgroup.  Star-averaging rho over ops the mesh does not respect would sample a LARGER k-set
    // than the one whose bands are summed -- so impose the same subgroup on rho.
    {
        const size_t nDetected=ops.directDensity.size();
        const size_t nOff=std::erase_if(ops.directDensity, [&](const auto& op){ return offMesh(op.W); });
        reportDropped("spatial", nDetected, nOff);
    }
    // fold: the detected group's τ=0 ops, linear + TR -- exactly sg.ReciprocalPointOps(true,true), same order.  NOT intersected with
    // the mesh (a shifted mesh's fold keeps ops the density faces dropped; ReduceToIBZ skips their off-mesh images): unchanged here.
    // A consumer that completes a k-sum over foldDirect checks the ops map the mesh onto itself (the +U factory refuses otherwise).
    {
        std::vector<Matrix3D<double>> W;
        for (const auto& op : sg.DirectOps()) if (Tau0(op.tau) && InSubgroup(o.subgroupW, op.W)) W.push_back(op.W);
        SetFold(ops, W);
    }
    // ★ THE IMPOSITION GATE -- see the magnetic branch.  DirectOp carries no σ (a spatial group), so it lifts to SymOp with σ=None.
    {
        std::vector<SL::SymOp> spatial;
        spatial.reserve(ops.directDensity.size());
        for (const auto& op : ops.directDensity) spatial.push_back({op.W, op.tau});
        SL::RequireClosedGroup(spatial, "crystal imposition (spatial space group)");
    }
    ops.densityGroup=DensityGroupOf(ops.directDensity);
    report::Set("imposed", "spatial");
    report::Set("ops", ops.directDensity.size());
    return ops;
}

// THE OPS A CRYSTAL RUN'S MESH MUST RESPECT (qcMesh::SymmetrySource; controller + user rulings 2026-11-22).  On a §3-imposed run the
// σ-carrying Shubnikov set when magnetic (its SPATIAL parts equal the density raster ops: ResolveImposition filled both from one group),
// else the density raster ops {W|τ}; on a FREE run with mesh invariance the detected group; else none.  The mesh, its invariance under
// them (site-adapted by construction for Becke, W2b; group-averaged for uniform) and the orbit fold are the MAKER's: the geometry is its.
std::vector<Symmetry::SymOp> CrystalImposition::MeshOps() const
{
    if (directDensity.empty()) return meshInvariance;
    if (!magneticDirect.empty()) return magneticDirect;
    std::vector<Symmetry::SymOp> ops;
    ops.reserve(directDensity.size());
    for (const auto& op : directDensity) ops.push_back({op.W, op.tau});
    return ops;
}
bool CrystalImposition::AveragesDensityOverOrbits() const {return !directDensity.empty();}

} // namespace qchem
