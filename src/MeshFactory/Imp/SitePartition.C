// File: MeshFactory/Imp/SitePartition.C  The site partition of an atom, a molecule or a cell at any point.
module qchem.MeshFactory;
import std.compat;
import qchem.Parallel;       // WorkerThreads (QCHEM_OPENMP_THREADS: the Becke mesh build)
import qchem.Mesh.BeckePartition;   // BeckePartitionWeight / PeriodicBeckeWeight: the ONE partition (the build and its derivative)
import qchem.MeshFactory.SymmetrizeMesh; // MakeInvariantAngularMesh + FoldPointsPeriodic + MakeInvariant (the §6a imposed builds)
import qchem.Reporting;      // the meshes' fields, one level into the caller's report scope (inert when no run is open)
import qchem.Timing;      // the timing ledger
import qchem.Symmetry.StructureSymmetry;      // the group with the atoms: which atom each operation takes each atom to
import qchem.Matrix3D;                   // Invert (fractional mesh coordinates)
import qchem.MeshFactory.Internal.PeriodicBeckeMesh;   // MinInterplanarSpacing

namespace qchem
{

namespace
{
//! \brief A partition whose shares at one point come from \a SharesAt(r, out) (one entry per site; it returns the competitor images it gathered).  The points are independent, so they
//! run threaded in BLOCKS (a dense nSites-wide scratch per block, compressed in point order): the result is bit-identical at any thread
//! count and the scratch stays bounded on a big cell.
//! \brief THE ORBIT PLAN of a point set under a structure's ops: which points to compute, and how every other point's shares follow.
//! Point \c g is \f$g_k(r_{\mathrm{rep}})\f$ for its representative's raw index \c rep[g] and op \c op[g]; site \f$A\f$'s share at the
//! representative becomes site \c perm[op[g]][A]'s at \c g (the partition is equivariant: \f$s_{\sigma_k(A)}(g_k r)=s_A(r)\f$).
struct SiteOrbitPlan
{
    std::vector<int>                   reps;   //!< the representatives' raw indices, ascending
    std::vector<int>                   rep;    //!< per point: its representative's raw index
    std::vector<int>                   op;     //!< per point: the op mapping its representative onto it
    std::vector<std::vector<uint32_t>> perm;   //!< per op: site A -> the site it maps onto
};
//! What a point set's orbit route is, or why it does not run: \c plan empty -> every point is computed, for the reason \c why.
struct SiteOrbitRoute
{
    std::optional<SiteOrbitPlan> plan;
    std::string                  why;
};

//! \brief A partition whose shares at one point come from \a SharesAt(r, out) (one entry per site; it returns the competitor images it gathered).  The points are independent, so they
//! run threaded in BLOCKS (a dense nSites-wide scratch per block, compressed in point order): the result is bit-identical at any thread
//! count and the scratch stays bounded on a big cell.  \a orbits (optional): the structure's orbit route for a point set (ORBITS,
//! lane A 2026-12-19): when it returns a plan, only the representatives are computed and each member is filled through its op's site
//! permutation -- exact, the shares being equivariant -- and when it does not, every point is computed and its reason is printed.
template <class F> class PointwiseSitePartition : public qcMesh::SitePartition
{
public:
    using OrbitRule=std::function<SiteOrbitRoute(const rvec3vec_t&)>;
    PointwiseSitePartition(size_t nSites, std::string what, F sharesAt, OrbitRule orbits={})
        : itsNSites(nSites), itsWhat(std::move(what)), itsSharesAt(std::move(sharesAt)), itsOrbits(std::move(orbits)) {}
    size_t      NSites  () const override {return itsNSites;}
    std::string Describe() const override {return itsWhat;}
    qcMesh::SiteShares Shares(const rvec3vec_t& pts) const override
    {
        qchem::report::Timed timed("setup: site partition at the XC points (the site moments)");
        const auto t0=std::chrono::steady_clock::now();
        const size_t n=pts.size(), ns=itsNSites;
        SiteOrbitRoute route;
        if (itsOrbits) route=itsOrbits(pts);
        if (!route.plan)
        {
            size_t competitorSum=0;
            qcMesh::SiteShares sh=Compute(pts, competitorSum);
            Print(n, n, false, sh, competitorSum, t0, route.why);
            return sh;
        }
        const SiteOrbitPlan& plan=*route.plan;
        rvec3vec_t repPts(plan.reps.size());
        for (size_t r=0; r<plan.reps.size(); r++) repPts[r]=pts[size_t(plan.reps[r])];
        size_t competitorSum=0;
        const qcMesh::SiteShares atReps=Compute(repPts, competitorSum);
        // THE EXPANSION: member g's row is its representative's, each site renamed by g's op.  Rows stay in ascending site order.
        std::vector<int> slotOf(n, -1);
        for (size_t r=0; r<plan.reps.size(); r++) slotOf[size_t(plan.reps[r])]=int(r);
        std::vector<size_t> begin(1,0); begin.reserve(n+1);
        std::vector<uint32_t> site; std::vector<double> share;
        std::vector<double> row(ns, 0.0);
        for (size_t g=0; g<n; g++)
        {
            const size_t r=size_t(slotOf[size_t(plan.rep[g])]);
            const std::vector<uint32_t>& sigma=plan.perm[size_t(plan.op[g])];
            std::fill(row.begin(), row.end(), 0.0);
            atReps.ForEachShare(r, [&](uint32_t a, double w){row[sigma[a]]=w;});
            for (size_t a=0; a<ns; a++) if (row[a]!=0.0) {site.push_back(uint32_t(a)); share.push_back(row[a]);}
            begin.push_back(site.size());
        }
        qcMesh::SiteShares sh(ns, std::move(begin), std::move(site), std::move(share));
        Print(n, plan.reps.size(), true, sh, competitorSum, t0, route.why);
        return sh;
    }
private:
    //! Every point of \a pts through the gather, threaded in blocks; \a competitorSum gathers the cost census.
    qcMesh::SiteShares Compute(const rvec3vec_t& pts, size_t& competitorSum) const
    {
        const size_t n=pts.size(), ns=itsNSites, block=4096;
        std::vector<size_t> competitors(block, 0);   // per point of the block: the images its share gathered (the cost census)
        std::vector<size_t> begin(1,0); begin.reserve(n+1);
        std::vector<uint32_t> site; std::vector<double> share;
        site.reserve(n); share.reserve(n);
        std::vector<double> scratch(block*ns);
        for (size_t b0=0; b0<n; b0+=block)
        {
            const size_t nb=std::min(block, n-b0);
            auto one=[&](size_t q)
            {
                thread_local std::vector<double> out;
                competitors[q]=itsSharesAt(pts[b0+q], out);
                std::copy(out.begin(), out.end(), scratch.begin()+q*ns);
            };
#ifdef QCHEM_OPENMP
            const int nthreads=qchem::InnerThreads();
            if (nthreads>1)
            {
                #pragma omp parallel for schedule(dynamic, 16) num_threads(nthreads)
                for (size_t q=0; q<nb; q++) one(q);
            }
            else
                for (size_t q=0; q<nb; q++) one(q);
#else
            for (size_t q=0; q<nb; q++) one(q);
#endif
            for (size_t q=0; q<nb; q++)
            {
                competitorSum+=competitors[q];
                for (size_t a=0; a<ns; a++)
                    if (const double w=scratch[q*ns+a]; w!=0.0) {site.push_back(uint32_t(a)); share.push_back(w);}
                begin.push_back(site.size());
            }
        }
        return qcMesh::SiteShares(ns, std::move(begin), std::move(site), std::move(share));
    }
    // THE ONE-TIME COST (controller 2026-11-28: is it eroding the uniform route's win?): wall, the record's RAM, and the competitor images
    // per COMPUTED point (the partition's cost driver, O(|P-set| x |images|) per point).  Console, beside the run's ledger bucket above;
    // the route and the point / orbit counts also land in the caller's report scope (controller 2026-12-19: the voxels against the orbits).
    void Print(size_t n, size_t computed, bool orbits, const qcMesh::SiteShares& sh, size_t competitorSum,
               std::chrono::steady_clock::time_point t0, const std::string& why) const
    {
        const double wall=std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
        const double mb=sh.Bytes()/1048576.0;
        std::cout<<"[site partition] "<<n<<" points x "<<itsNSites<<" sites: "<<double(sh.Entries())/double(std::max<size_t>(n,1))
                 <<" shares/point, "<<double(competitorSum)/double(std::max<size_t>(computed,1))<<" competitor images/computed point, "
                 <<std::fixed<<std::setprecision(1)<<mb<<" MB, "<<std::setprecision(2)<<wall<<" s"<<std::defaultfloat<<std::setprecision(6)
                 <<" -- "<<itsWhat<<std::endl;
        if (!why.empty())
            std::cout<<"[site partition] "<<(orbits ? "orbit route: " : "every point: ")<<computed<<" of "<<n<<" points computed ("
                     <<std::fixed<<std::setprecision(2)<<double(n)/double(std::max<size_t>(computed,1))<<"x)"<<std::defaultfloat<<std::setprecision(6)
                     <<" -- "<<why<<std::endl;
        qchem::report::Set("sitePartitionPoints", (long)n);
        qchem::report::Set("sitePartitionComputed", (long)computed);
        if (!why.empty()) qchem::report::Set("sitePartitionRoute", std::string(orbits ? "orbits: " : "every point: ")+why);
    }
    size_t      itsNSites;
    std::string itsWhat;
    F           itsSharesAt;
    OrbitRule   itsOrbits;
};
template <class F> std::shared_ptr<const qcMesh::SitePartition> MakePointwise(size_t nSites, std::string what, F f,
                                                                              typename PointwiseSitePartition<F>::OrbitRule orbits={})
{
    return std::make_shared<const PointwiseSitePartition<F>>(nSites, std::move(what), std::move(f), std::move(orbits));
}
std::vector<rvec3_t> SitePositions(const Structure& st)
{
    std::vector<rvec3_t> R;
    for (const Site& a : st.Sites()) R.push_back(a.R);
    if (R.empty()) throw std::invalid_argument("MakeSitePartition: a structure with no sites has nothing to partition");
    return R;
}
std::vector<int> SiteNumbers(const Structure& st)
{
    std::vector<int> Z;
    for (const Site& a : st.Sites()) Z.push_back(a.Z);
    return Z;
}
} // namespace

std::shared_ptr<const qcMesh::SitePartition> MakeSitePartition(const Atom& atom, const qcMesh::MeshParams&)
{
    (void)SitePositions(atom);
    return MakePointwise(1, "the atom's one site (share 1 everywhere)", [](const rvec3_t&, std::vector<double>& out){out.assign(1, 1.0); return size_t(1);});
}

std::shared_ptr<const qcMesh::SitePartition> MakeSitePartition(const Molecule& mol, const qcMesh::MeshParams& mp)
{
    const std::vector<rvec3_t> R=SitePositions(mol);
    const int k=mp.beckeOrder;
    if (k<0) throw std::invalid_argument("MakeSitePartition: a negative Becke order");
    const std::shared_ptr<const qcMesh::CellPartition> part=qcMesh::MakeCellPartition(mp.partition, k, SiteNumbers(mol));
    return MakePointwise(R.size(), "the molecular partition ("+part->Name()+") at the points",
                         [R,part](const rvec3_t& r, std::vector<double>& out){out=part->Shares(R, r); return R.size();});
}

std::shared_ptr<const qcMesh::SitePartition> MakeSitePartition(const UnitCell& cell, const qcMesh::MeshParams& mp,
                                                              const Symmetry::StructureSymmetryPtr& group)
{
    const std::vector<rvec3_t> R=SitePositions(cell);
    const int k=mp.beckeOrder;
    const double eps=mp.beckeEps;
    if (k<0 || !(eps>0.0)) throw std::invalid_argument("MakeSitePartition: the periodic partition needs a Becke order >= 0 and an image eps > 0");
    const double dPlane=MinInterplanarSpacing(cell);
    std::ostringstream what;
    const std::shared_ptr<const qcMesh::CellPartition> part=qcMesh::MakeCellPartition(mp.partition, k, SiteNumbers(cell));
    what<<"the periodic partition ("<<part->Name()<<", image eps "<<eps<<"), summed over each cell atom's images, at the points";
    if (R.size()==1)
    {   // ONE ATOM IN THE CELL: every competitor is an image of it, so its share is sum_L P_L / sum_L P_L = 1 at every point, whatever images
        // the gather keeps (qcMesh::PeriodicPartitionShares forms the two sums from the same terms: 1 to the last bit).  No gather, no
        // orbit rule.  Gate: SitePartition.AOneAtomCellsShareIsOneWithNoGather.
        what<<": one atom in the cell, share 1 everywhere";
        return MakePointwise(1, what.str(), [](const rvec3_t&, std::vector<double>& out){out.assign(1, 1.0); return size_t(0);});
    }
    auto sharesAt=[cell,R,dPlane,part,eps](const rvec3_t& r, std::vector<double>& out)
    {
        thread_local std::vector<qcMesh::BeckeImage> im;
        qcMesh::PeriodicPartitionShares(cell, R, dPlane, r, *part, eps, im, out);
        return im.size();
    };
    if (!group) return MakePointwise(R.size(), what.str(), sharesAt);
    // THE ORBIT RULE (lane A 2026-12-19; OpenWork §4 "the uniform route's site partition", lever (1)).  The partition is a function of the
    // geometry only (where the sites are, their species, the lattice), so an op that maps the structure onto itself maps shares onto shares:
    // s_{sigma(A)}(g r) = s_A(r), sigma(A) the site W f_A + tau lands on (modulo the lattice).  A point set the ops map onto itself is then
    // computed one point per orbit.  It runs only when every precondition holds, checked here, never assumed: each op maps every site onto
    // a site of the same species (else the ops are not this structure's symmetry), and maps every point onto a point of the set (a raster
    // under a glide that is not a whole number of voxels does not: diamond's 1/4 on an odd N).  The spin action of a Shubnikov op is
    // irrelevant: a share is geometry, not magnetisation.
    const Matrix3D<double> Ainv=Invert(cell.GetCellMatrix());
    auto orbits=[found=cell.DetectSymmetry(*group, 1e-6*cell.GetMaximumCellEdge()),Ainv](const rvec3vec_t& pts) -> SiteOrbitRoute
    {
        SiteOrbitPlan plan;
        if (!found) return {std::nullopt, "the ops are not this structure's: "+found.Error()};
        const Symmetry::SymmetryRelatedAtoms& atoms=**found;
        for (size_t k=0; k<atoms.NumOps(); k++)
        {
            std::vector<uint32_t> sigma(atoms.NumAtoms());
            for (size_t a=0; a<sigma.size(); a++) sigma[a]=uint32_t(atoms.ImageOf(k,a));
            plan.perm.push_back(std::move(sigma));
        }
        std::vector<rvec3_t> frac(pts.size());
        for (size_t g=0; g<pts.size(); g++) frac[g]=Ainv*pts[g];
        const auto related=(*found)->RelatedPoints(frac, kMeshMatchTol);
        if (!related)
        {   // name the op's glide and, on a cubic N^3 raster (the isotropic policy rasters), N and N*tau: what a commensurate N would fix
            const Symmetry::PointsMissed& miss=related.Error();
            const rvec3_t& tau=miss.translation;
            std::ostringstream os;
            os<<std::setprecision(6)<<miss.message;
            const long N=std::lround(std::cbrt(double(pts.size())));
            if (size_t(N*N*N)==pts.size())
                os<<" (raster N "<<N<<": N*tau = "<<N*tau.x<<","<<N*tau.y<<","<<N*tau.z<<", not whole voxels)";
            return {std::nullopt, os.str()};
        }
        const Symmetry::SymmetryRelatedPoints& points=**related;
        for (size_t r : points.Representatives()) plan.reps.push_back(int(r));
        for (size_t g=0; g<pts.size(); g++)
        {
            plan.rep.push_back(int(points.RepresentativeOf(g)));
            plan.op .push_back(int(points.OpFromRepresentative(g)));
        }
        const std::string why=std::to_string(atoms.NumOps())+" ops, "+std::to_string(plan.reps.size())+" orbits";
        return {std::move(plan), why};
    };
    return MakePointwise(R.size(), what.str(), sharesAt, orbits);
}

} //namespace qchem
