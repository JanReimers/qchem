// File: MeshFactory/Internal/Imp/PeriodicBeckeMesh.C  The build of the periodic Becke mesh, and the derivative of its weights.
module;
#include <cassert>
module qchem.MeshFactory.Internal.PeriodicBeckeMesh;
import std.compat;
import qchem.Diagnostics;                     // the ONE diagnostics registry (D-ENV)
import qchem.Parallel;       // WorkerThreads (QCHEM_OPENMP_THREADS: the Becke mesh build)
import qchem.Mesh.Builder;   // MeshBuilder (efficient incremental accumulation)
import qchem.Mesh.BeckePartition;   // BeckePartitionWeight / PeriodicBeckeWeight: the ONE partition (the build and its derivative)
import qchem.Reporting;      // the meshes' fields, one level into the caller's report scope (inert when no run is open)
import qchem.Timing;      // the timing ledger
import qchem.FormatGuard;   // FormatGuard
import qchem.Structure;  // Site
import qchem.MeshFactory.Internal.AtomCentred;

namespace qchem
{

// ---- The periodic Becke integration mesh (mp.cellKind==UnitCellKind::Becke) -------------------------------
// The atom-centred fuzzy-Voronoi quadrature of MakeMolecularMesh (Becke 1988), extended to a periodic cell.
// Each cell atom a carries the single-centre radial x angular product grid; a point r on atom a's grid gets
// the Becke cell weight
//     w_a(r) = P_a0(r) / sum_{b,L} P_bL(r),    P_bL(r) = prod_{(c,M)!=(b,L)} s(mu),
// where the competitor set runs over ALL periodic images R_b + L of the cell atoms (L = lattice vectors).
// The lattice translates of the per-atom weighted grids form a partition of unity over the whole crystal
// (sum over ALL images of w == 1 pointwise), so for a cell-periodic integrand f
//     sum_{a in cell} integral w_a f d^3r  =  integral_cell f d^3r
// exactly -- the per-cell weighted grids ARE the cell quadrature.  Points are wrapped into the home cell
// on emission (the weight is lattice-invariant, so wrapping is free).
//
// The image series is MAGNITUDE-SCREENED, never radius-truncated (GPWPlan durable pin: magnitude screening is
// the only truncation mechanism), and eps DEFINES the partition it gathers (user ruling 2026-11-29: each bound
// below is ONE unseen image's, not their sum; MeshParams::beckeEps records what eps does, measured).
// Competitors are gathered in expanding Chebyshev cell layers around the point's own cell until BOTH
// per-image bounds are below eps:
//   (i)  any unseen image's own cell function:  P  <=  s((D-dn)/(D+dn))            (opposite-side collinear
//        bound; dn = distance to the nearest seen competitor, D = layer distance floor), and
//   (ii) any unseen image's FACTOR on a retained P_b:  P_b-bound * (1 - s((d_b-D)/(d_b+D)))  <  eps
// -- both evaluated with the same s(mu) polynomial, so the screen is a magnitude bound with no radius
// anywhere.  Far radial-tail points whose own cell function is below eps are dropped up front (some image
// atom is far closer, so the partition assigns them ~0 weight): a diffuse tail costs almost nothing, which
// is the point of the Becke XC grid (doc/GPWPlan1.md).
namespace {


//! GPW_BECKE_COUNT=1: the per-point COST CENSUS of the partition (doc/OpenWork.md Step 3).  The
//! partition is the single largest CPU consumer in the code (~50% of cycles), and it is threaded by
//! default -- so it reads as a small WALL bucket and the ledger cannot say where inside it the time
//! goes.  Two call sites compete for the blame: the layer-convergence RETEST (O(|im|) per layer, and
//! |im| grows as s^3) and the final P-set DOUBLE LOOP (|P-set| x |im|).  This census separates them
//! by counting, which is exact and thread-independent, instead of by profiling a threaded loop.
//! Slot-indexed per point and reduced after the loop -- the same discipline as keep/kpt/kwt above --
//! so it needs no atomics and cannot perturb what it measures.
//! Only the INNER-loop counter is gated on \a census: it fires ~2.3e5 times per point (97% of the work),
//! where an ungated increment would be a real production cost.  The layer-retest and P-set counters fire
//! ~6.4e3 and ~1e2 times per point, measured at ~0.03% of the build, and stay ungated for legibility.
using qcMesh::BeckePointCost;   // the census (qcMesh::PeriodicBeckeWeight fills it)

//! \brief THE PERIODIC BECKE MESH's WEIGHT RESPONSE (qcMesh::MeshWeightResponse; lane B 2026-11-19, the XC term's grid response on the
//! Becke mesh).  Installed by MakePeriodicBeckeMesh, which alone knows how the weights were made: each kept point g of site a carries
//! w_g = w_q W_a(R_a + u_g), w_q its template weight, W_a the periodic partition (qcMesh::PeriodicBeckeWeight).  So for f held per point,
//! ∂(Σ_g f_g w_g)/∂X = Σ_g f_g w_q ∂W_a/∂X over every competitor image X (the point riding its owner: qcMesh::PeriodicBeckeWeightGradient),
//! folded onto the cell atoms for the gradient and contracted with X for the virial (the template offsets u held: they do not strain).
//! The partition is RE-FORMED at R_a + u_g, the same arithmetic the build ran, so the competitor and P-sets are the build's.
class PeriodicBeckeResponse : public qcMesh::MeshWeightResponse
{
public:
    PeriodicBeckeResponse(const CellGeometry& cell, std::vector<rvec3_t> R, double dPlane, std::shared_ptr<const qcMesh::CellPartition> part, double eps)
        : itsCell(cell), itsR(std::move(R)), itsDPlane(dPlane), itsPart(std::move(part)), itsEps(eps) {}
    Result Pullback(const qcMesh::Mesh& m, const rvec_t& f) const override
    {
        const size_t natom=itsR.size();
        if (f.size()!=m.size()) throw std::invalid_argument("PeriodicBeckeResponse: the field is "+std::to_string(f.size())+" for "+std::to_string(m.size())+" points");
        if (m.OwnerOffsets().size()!=m.size() || m.NSites()!=natom)
            throw std::logic_error("PeriodicBeckeResponse: the mesh carries no owner offsets or not one site block per atom");
        qchem::report::Timed timed("force: becke weight response");
        const rvec3vec_t& U=m.OwnerOffsets();
        const rvec_t& W=m.Weights();
        Result out{rvec3vec_t(natom, rvec3_t(0,0,0)), rmat3_t(0,0,0, 0,0,0, 0,0,0)};
        double V[3][3]={{0,0,0},{0,0,0},{0,0,0}};
        auto point=[&](size_t a, size_t g, rvec3vec_t& G, double (&Vt)[3][3])
        {
            if (f[g]==0.0) return;
            std::vector<qcMesh::BeckeImage> im; long target=-1; BeckePointCost pc;
            const rvec3_t r=itsR[a]+U[g];
            const double wP=qcMesh::PeriodicPartitionWeight(itsCell, itsR, itsDPlane, a, r, *itsPart, itsEps, im, target, pc, false);
            if (!(wP>0.0) || target<0) return;   // the build kept it, so this is unreachable short of a changed geometry
            // THE PLATEAUS (cost; measured 2026-11-19, the AD was the whole Becke force): where W is 1 or 0 to 1e-14 the partition's other
            // cell functions are below 1e-14 of the point's own (or its own below theirs), and W's derivative is of that order -- a point
            // deep in its own basin, the bulk of a radial grid, contributes nothing to its weight response.
            if (wP>1.0-1e-14 || wP<1e-14) return;
            const double s=f[g]*W[g]/wP;          // f_g w_q
            const std::vector<rvec3_t> dW=itsPart->PeriodicWeightGradient(im, size_t(target), U[g]);
            for (size_t i=0;i<im.size();i++)
            {
                const rvec3_t gi=s*dW[i];
                G[im[i].atom]+=gi;
                const double gg[3]={gi.x,gi.y,gi.z}, xx[3]={im[i].R.x,im[i].R.y,im[i].R.z};
                for (int x=0;x<3;x++) for (int y=0;y<3;y++) Vt[x][y]+=gg[x]*xx[y];
            }
        };
        std::vector<std::pair<size_t,size_t>> work;   // (site, point)
        for (size_t a=0;a<natom;a++) for (size_t g=m.SiteBegin(a); g<m.SiteEnd(a); g++) work.push_back({a,g});
        // ORDERED REDUCTION (OpenWork 3I, lane H 2026-12-08): the points are cut into FIXED chunks (their count set by the work alone,
        // never by the thread count), each chunk fills its own partial, and the partials are summed in chunk order after the loop,
        // threaded or not.  The old per-thread partials folded under `omp critical` summed in arrival order, so the 4-worker Becke force
        // changed from run to run.  Now it is the same bits at any thread count.  A point touches many atoms, so a slot per point would
        // cost natom vectors per point; <= ~1024 chunks bound the partials at ~1024 x natom vectors.
        const size_t chunk=std::max<size_t>(64, (work.size()+1023)/1024), nChunk=(work.size()+chunk-1)/chunk;
        struct Partial { rvec3vec_t G; double V[3][3]={{0,0,0},{0,0,0},{0,0,0}}; };
        std::vector<Partial> part(nChunk);
        auto runChunk=[&](size_t c)
        {
            Partial& p=part[c];
            p.G=rvec3vec_t(natom, rvec3_t(0,0,0));
            for (size_t w=c*chunk, e=std::min(work.size(), (c+1)*chunk); w<e; w++) point(work[w].first, work[w].second, p.G, p.V);
        };
#ifdef QCHEM_OPENMP
        const int nthreads=qchem::InnerThreads();
        if (nthreads>1)
        {
            std::exception_ptr firstEx;
            #pragma omp parallel for schedule(dynamic) num_threads(nthreads)
            for (size_t c=0; c<nChunk; c++)
            {
                try { runChunk(c); }
                catch (...)
                {
                    #pragma omp critical (becke_response_throw)
                    if (!firstEx) firstEx=std::current_exception();
                }
            }
            if (firstEx) std::rethrow_exception(firstEx);
        }
        else
#endif
        for (size_t c=0; c<nChunk; c++) runChunk(c);
        for (const Partial& p : part)
        {
            for (size_t a=0;a<natom;a++) out.gradient[a]+=p.G[a];
            for (int x=0;x<3;x++) for (int y=0;y<3;y++) V[x][y]+=p.V[x][y];
        }
        out.virial=rmat3_t(V[0][0],V[0][1],V[0][2], V[1][0],V[1][1],V[1][2], V[2][0],V[2][1],V[2][2]);
        return out;
    }
private:
    CellGeometry         itsCell;
    std::vector<rvec3_t> itsR;
    double               itsDPlane;
    std::shared_ptr<const qcMesh::CellPartition> itsPart;   //!< the build's partition (re-formed here with the build's arithmetic)
    double               itsEps;
};

} //anon

double MinInterplanarSpacing(const UnitCell& cell)
{
    const Matrix3D<double>& A=cell.GetCellMatrix();
    Matrix3D<double> Minv=Invert(Transpose(A)*A);
    return 1.0/sqrt(std::max(Minv(0,0),std::max(Minv(1,1),Minv(2,2))));
}

qcMesh::Mesh MakePeriodicBeckeMesh(const UnitCell& cell, const qcMesh::MeshParams& mp,
                                   const std::vector<qcMesh::AngularMesh>* angPerAtom,
                                   const std::vector<size_t>* repOf,
                                   const std::vector<std::vector<Matrix3D<double>>>* stabOf,
                                   PartitionWeightMemo* kept)
{
    qchem::report::Timed timed("setup: becke mesh build");
        const int    k  =mp.beckeOrder;
    // Magnitude screen: eps DEFINES the partition (user ruling 2026-11-29; MeshParams::beckeEps holds the ruling
    // and its measured effects -- the face jumps, the force staircase, the answer's own eps dependence).  The
    // weights are NOT eps-converged image by image: one image's P still moves by 1e-5..1e-2 from image layers >= 5,
    // and the kept-set weights sit within ~1e-7 of a far gather by cancellation.  The quadrature error itself
    // sits at ~1e-4, and eps is the one parameter that scales the dominant loop rather than shaving it: eps
    // fixes |im|, the competitor count, and the partition costs O(|P-set| x |im|) per point.
    //
    // 1e-6, MEASURED 2026-08-20 (doc/OpenWork.md Step 3).  This had only ever been probed TIGHTER -- 1e-10
    // was known to inflate the sets several-fold for no accuracy gain -- and the sweep in the other
    // direction is where the cost was:
    //     eps     images/pt (FCC)    BeckeCutoff calls    becke build (MnO, threaded)
    //     1e-8         1939               4.14e9                 36.95 s
    //     1e-7         1056               2.04e9                  ~18 s   (2.03x)
    //     1e-6          623               9.95e8                  8.33 s  (4.44x)
    //     1e-5          351               3.85e8                  --      (gate FAILS)
    // On MnO AFM-II VA the flip is invisible: Etot -52.48387019 -> -52.48387023 (9 s.f.), site moments
    // identical to 6 digits.  The BINDING gate is BeckeEquivalentSitesOwnEqualShares (site shares equal to
    // 1e-8 RELATIVE, a partition property and far sharper than any integration test); it holds at 1e-6 and
    // breaks at 1e-5, so the default keeps a full decade of margin against the gate that actually bites.
    // Unlike the Phi-table 4.6x this is a TOLERANCE trade, not a bit-identical restructuring -- the weights
    // do move, at ~1e-6 relative.  The value is MeshParams::beckeEps (default 1e-7 since 2026-12-10, its record says why); the environment override QCHEM_BECKE_EPS
    // (old name GPW_BECKE_EPS, deprecated) is applied where the facade builds the parameters (BeckeXCParams), not here.
    const double eps=mp.beckeEps;
    assert(k>=0);

    std::vector<rvec3_t> R;
    std::vector<int>     Z;
    for (const Site& a : cell.Sites()) { R.push_back(a.R); Z.push_back(a.Z); }
    const size_t natom=R.size();
    // ONE partition object for the whole build (the recipe's, qcMesh::MakeCellPartition): the build, its weight response and the report
    const std::shared_ptr<const qcMesh::CellPartition> part=qcMesh::MakeCellPartition(mp.partition, k, Z);
    assert(natom>0);

    const double dPlane=MinInterplanarSpacing(cell);

    qcMesh::RadialMesh  rad=qcMesh::MakeRadial(mp);   // one single-centre template reused (ShiftOrigin per atom)
    qcMesh::AngularMesh ang=qcMesh::MakeAngular(mp);

    static const bool census=qchem::Diagnostics::Enabled("becke_count");
    qcMesh::MeshBuilder out;
    // GPW_BECKE_COUNT totals over the whole mesh; each atom's slot-indexed census folds in below.
    struct { size_t pts=0, live=0, im=0, pset=0, retest=0, final_=0, bound=0,
                    dead=0, deadWork=0, imMax=0, psetMax=0, layerMax=0; } tot;
    assert(!repOf || (angPerAtom && repOf->size()==natom));
    std::vector<std::vector<char>> keepOf(natom);     // per REPRESENTATIVE: its keep decisions and kept weights (V1.22)
    std::vector<rvec_t>            kwtOf (natom);
    size_t computed=0, reused=0;                      // partition weights this build computed, and took from kept
    for (size_t ia=0; ia<natom; ia++)
    {
        // SITE BLOCK: this atom's surviving points, whose weights already carry ITS partition function
        // w_A(r) (kwt=wts*w below).  Recording the block is what lets a consumer ask the mesh for a real
        // ATOMIC integral -- Integral w_A(r) f(r) d3r = the block sum -- instead of sampling a field at a
        // guessed point and calling it a moment (doc/OpenWork.md Step 0a).  Costs one index per atom.
        out.BeginSite();
        qcMesh::Mesh am=qcMesh::ProductMesh(rad, angPerAtom ? (*angPerAtom)[ia] : ang);
        const rvec3vec_t u=am.Points();   // the TEMPLATE offsets, recorded per kept point (Mesh::OwnerOffsets: a pullback re-forms R_a + u exactly)
        am.ShiftOrigin(R[ia]);
        const rvec3vec_t& pts=am.Points();
        const rvec_t&     wts=am.Weights();
        // The per-point Becke partitions are INDEPENDENT (~1 ms each -- the eps-converged competitor
        // image series is the whole build cost, measured linear at any angular count), and each result
        // lands in its own indexed slot consumed in index order below -- so the threaded build is
        // BIT-IDENTICAL to the serial one at any thread count (no cross-point reductions, unlike the
        // GPW pair loops).  Hence threading it costs no anchor; QCHEM_OPENMP_THREADS (one knob
        // for every region, serial by default) sets the count -- purely resource control, never a numerics knob.
        const size_t nq=am.size();
        std::vector<char> keep(nq, 0);
        rvec_t            pw(nq, 0.0);   // every point's partition weight: computed at the orbit representatives, then copied (CopyFromOrbitRepresentatives)
        rvec3vec_t        kpt(nq);
        rvec_t            kwt(nq);
        std::vector<BeckePointCost> cost(census ? nq : 0);
        // A MEMBER of an orbit: the representative's decisions and weights, point for point; only the position is its own
        // (wrapped into the home cell exactly as the partition below wraps a kept point).
        if (repOf && (*repOf)[ia]!=ia)
        {
            const size_t r0=(*repOf)[ia];
            if (r0>ia || keepOf[r0].size()!=nq)
                throw std::logic_error("MakePeriodicBeckeMesh: an orbit member before its representative, or a member whose point "
                                       "count differs from its representative's");
            for (size_t q=0; q<nq; q++)
            {
                if (!keepOf[r0][q]) continue;
                const rvec3_t f=cell.ToFractional(pts[q]);
                out.Append(pts[q]-cell.ToCartesian(rvec3_t(floor(f.x),floor(f.y),floor(f.z))), kwtOf[r0][q], u[q]);
            }
            continue;
        }
        auto partition=[&](size_t q)
        {
            BeckePointCost pc;                       // recorded on every exit path when the census is on
            std::vector<qcMesh::BeckeImage> im;      // competitor images for this point (thread-local)
            long target=-1;
            const rvec3_t& r=pts[q];
            // THE ONE PARTITION (qcMesh::PeriodicBeckeWeight, lane B 2026-11-19): the build and its geometry derivative are one computation.
            const double w=qcMesh::PeriodicPartitionWeight(cell, R, dPlane, ia, r, *part, eps, im, target, pc, census);
            if (census) { pc.im=unsigned(im.size()); cost[q]=pc; }
            pw[q]=w;                                 // slot-indexed, so the threaded build stays ordered
            keep[q]= w>=kNegligiblePartitionWeight;
        };
        // ONE PARTITION PER STABILIZER ORBIT (lane S 2026-12-11): the representative site's points that its own stabilizer maps onto each
        // other share one partition weight (qchem::StabilizerOrbitReps says why), so only each (RadialSphere, orbit)'s representative point is
        // computed and the rest copy it -- the weights and the keep decisions are orbit-consistent by construction, and the build is
        // |orbit| x cheaper (NaF's O_h site: 15168 points in 446 orbits; the partition was 63% of GPW_NaF.Γ_Imp_Anchor, serial).
        const rvec3vec_t&         dirs=(angPerAtom ? (*angPerAtom)[ia] : ang).Dirs();
        const std::vector<size_t> rep =SiteDirectionReps(dirs, stabOf ? &(*stabOf)[ia] : nullptr);
        std::vector<size_t>       todo=OrbitRepresentativePoints(rep, rad.size());
        // THE NODES AN EARLIER RUNG COMPUTED (lane S 2026-12-31): a weight depends on the point and the partition, never on the rung, so a
        // radius met before at the same rule takes its row.  Rows are whole: every computed direction of a radius, or none.
        const size_t                             nA=rep.size(), nRow=rad.size()>0 ? todo.size()/rad.size() : 0;
        std::optional<PartitionRule>             rule;
        std::vector<std::vector<double>>         rows;
        if (kept)
        {
            rule.emplace(mp, ia, dirs, rep);
            rows=kept->Find(*rule, rad.R());
            for (size_t t=0; t<todo.size(); t++)
                if (const auto& row=rows[todo[t]/nA]; !row.empty())
                {
                    pw  [todo[t]]=row[t%nRow];
                    keep[todo[t]]= row[t%nRow]>=kNegligiblePartitionWeight;
                }
            std::erase_if(todo, [&](size_t q){return !rows[q/nA].empty();});
            reused+=nRow*rad.size()-todo.size();
        }
        computed+=todo.size();
#ifdef QCHEM_OPENMP
        const int nthreads=qchem::InnerThreads();     // THE one thread count (qchem.Parallel; 1 inside an outer-loop item)
        if (nthreads>1)
        {
            #pragma omp parallel for schedule(dynamic, 8) num_threads(nthreads)
            for (size_t t=0; t<todo.size(); t++) partition(todo[t]);
        }
        else
            for (size_t q : todo) partition(q);
#else
        for (size_t q : todo) partition(q);
#endif
        if (kept)
            for (size_t t=0; t<todo.size(); t+=nRow)
            {
                std::vector<double> row(nRow);
                for (size_t j=0; j<nRow; j++) row[j]=pw[todo[t+j]];
                kept->Add(*rule, rad.R()[todo[t]/nA], std::move(row));
            }
        CopyFromOrbitRepresentatives(rep, rad.size(), pw, keep);
        for (size_t q=0; q<nq; q++)
        {
            if (!keep[q]) continue;
            const rvec3_t f=cell.ToFractional(pts[q]);   // wrapped into the home cell
            kpt[q]=pts[q]-cell.ToCartesian(rvec3_t(int(floor(f.x)),int(floor(f.y)),int(floor(f.z))));
            kwt[q]=wts[q]*pw[q];
            out.Append(kpt[q], kwt[q], u[q]);
        }
        if (repOf) { keepOf[ia]=keep; kwtOf[ia]=kwt; }
        for (size_t q : census ? todo : std::vector<size_t>{})   // the points the partition was COMPUTED at (a copy costs nothing)
        {
            const BeckePointCost& c=cost[q];
            tot.pts++;
            if (c.pset>0) tot.live++;             // reached the P-set double loop (not an early tail drop)
            tot.im+=c.im; tot.pset+=c.pset;
            tot.retest+=c.retest; tot.final_+=c.final_; tot.bound+=c.bound;
            tot.dead+=c.dead; tot.deadWork+=c.deadWork;
            tot.imMax=std::max(tot.imMax,size_t(c.im)); tot.psetMax=std::max(tot.psetMax,size_t(c.pset));
            tot.layerMax=std::max(tot.layerMax,size_t(c.layers));
        }
        // GPW_BECKE_ATOMS: the PER-ATOM breakdown.  Sum(w) is the partition's share of unity assigned to
        // this atom -- for two crystallographically EQUIVALENT atoms it must be identical, and so must the
        // kept/dropped counts.  The aggregate "[Becke grid] ... dropped N tail pts" line cannot show that,
        // which is why a site-dependent mesh defect could hide behind it (MnO 2026-08-11: the moment dies
        // on the atom at the cell CORNER and survives on the one at the cell CENTRE, and a rigid
        // translation of the whole crystal -- an exact symmetry -- moves the answer by 56 Ha).
        if (qchem::Diagnostics::Enabled("becke_atoms"))
        {
            qchem::FormatGuard keep_(std::cout);
            size_t nk=0; double wsum=0.0;
            for (size_t q=0; q<nq; q++) if (keep[q]) { ++nk; wsum+=kwt[q]; }
            std::cout<<"[Becke atom] ia="<<ia<<" R=("<<R[ia].x<<","<<R[ia].y<<","<<R[ia].z<<")"
                     <<" pts="<<nq<<" kept="<<nk<<" dropped="<<(nq-nk)
                     <<" Sum(w)="<<std::setprecision(10)<<wsum<<std::endl;
        }
    }
    qcMesh::Mesh mesh=out.take();
    mesh.InstallWeightResponse(std::make_shared<PeriodicBeckeResponse>(cell, R, dPlane, part, eps));   // its weights' derivative (the XC grid response)

    // Announce the grid -- the console line (the [GPW grid] family: one line, run start) is HOW a user
    // tells the Becke XC quadrature is in play at all; the report addendum lands in the `grids` section
    // next to the uniform ladder whenever a report run is open (inert otherwise, e.g. bare mesh tests).
    size_t nDirs=0;
    if (angPerAtom) for (const auto& a : *angPerAtom) nDirs=std::max(nDirs, a.size());
    else            nDirs=ang.size();
    size_t total=0;
    if (angPerAtom) for (const auto& a : *angPerAtom) total+=size_t(rad.size())*a.size();
    else            total=natom*size_t(rad.size())*ang.size();
    const size_t nKept=mesh.size();
    const double angRot=angPerAtom ? 0.0 : mp.angRot;   // a site-adapted rule is the site's own: the rotation applies to the plain factory grid only
    std::cout<<"[Becke grid] natom="<<natom<<" radial="<<RadialName(mp.radial)<<" nR="<<mp.nRadial
             <<" alpha="<<(mp.radial==qcMesh::RadialKind::DE2 ? mp.de2_alpha : mp.mhl_alpha)<<" angular="<<(angPerAtom?"SITE-ADAPTED":AngularName(mp.angular))
             <<" L="<<mp.angularDegree<<" ("<<nDirs<<" dirs"<<(angPerAtom?" max/atom":"")<<")";
    if (angRot!=0.0) std::cout<<" angRot="<<angRot;
    std::cout<<" beckeOrder="<<k
             <<" points="<<nKept<<" (dropped "<<total-nKept<<" tail pts)"<<std::endl;
    if (census)
    {
        const double perPt=tot.live>0 ? double(tot.live) : 1.0;   // per LIVE point: the tail drops do no work
        const size_t calls=tot.retest+tot.final_+tot.bound;
        qchem::FormatGuard keep_(std::cout);
        std::cout<<std::setprecision(4)
                 <<"[Becke count] pts="<<tot.pts<<" live="<<tot.live
                 <<" images/pt="<<tot.im/perPt<<" (max "<<tot.imMax<<", layers<="<<tot.layerMax<<")"
                 <<" Pset/pt="<<tot.pset/perPt<<" (max "<<tot.psetMax<<")"
                 <<"\n[Becke count] BeckeCutoff/live-pt: final="<<tot.final_/perPt
                 <<" retest="<<tot.retest/perPt<<" bound="<<tot.bound/perPt
                 <<"  TOTAL="<<double(calls)
                 <<"  shares: final="<<100.0*tot.final_/double(std::max(calls,size_t(1)))<<"%"
                 <<" retest="<<100.0*tot.retest/double(std::max(calls,size_t(1)))<<"%"

                 <<"\n[Becke count] P-set members ending at P=0: "
                 <<100.0*tot.dead/double(std::max(tot.pset,size_t(1)))<<"% of members, "
                 <<100.0*tot.deadWork/double(std::max(tot.final_,size_t(1)))<<"% OF THE FINAL-LOOP WORK => "
                 <<1.0/(1.0-double(tot.deadWork)/double(std::max(tot.final_,size_t(1))))<<"x if avoided"<<std::endl;
    }
    // ONE LEVEL IN (user ruling 2026-11-02): the CALLER opened a report::Scope naming itself; the builder writes its fields
    // there and picks no key.  Was a root-anchored EmitAt("grids","becke") -- one key, so a second Becke mesh overwrote it.
    namespace rpt=qchem::report;
    rpt::Set("kind", "Becke"); rpt::Set("natom", (long)natom); rpt::Set("radial", RadialName(mp.radial));
    rpt::Set("nRadial", mp.nRadial); if (mp.radial==qcMesh::RadialKind::DE2) { rpt::Set("de2_alpha", mp.de2_alpha); rpt::Set("de2_rMax", mp.de2_rMax); } else rpt::Set("mhl_alpha", mp.mhl_alpha);
    rpt::Set("angular", angPerAtom ? "SiteAdapted" : AngularName(mp.angular)); rpt::Set("L", mp.angularDegree); rpt::Set("angRot", angRot);
    rpt::Set("nDirs", (long)nDirs); rpt::Set("beckeOrder", k); rpt::Set("partition", part->Name()); rpt::Set("points", (long)nKept);
    rpt::Set("dropped", (long)(total-nKept)); rpt::Set("eps", eps);
    rpt::Set("weightsComputed", (long)computed); rpt::Set("weightsReused", (long)reused); rpt::Set("keptWeightsMB", kept ? kept->Bytes()/1048576.0 : 0.0);
    return mesh;
}

} //namespace qchem
