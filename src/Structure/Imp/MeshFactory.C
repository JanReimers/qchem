// File: Structure/Imp/MeshFactory.C  The structure mesh factory's bodies (V-MESH-FACTORY §8 step 2): the geometry builders MOVED VERBATIM
// from Imp/UnitCell.C (the periodic Becke grid, the uniform raster, the site-adapted imposed build) and Imp/Molecule.C (the atom-centred
// Becke grid), with the two UnitCell members rewritten as free MakeMesh overloads over `cell`.  Same points, same order, same weights.
module;
#include <cassert>
module qchem.Structure.MeshFactory;
import std.compat;
import qchem.Diagnostics;                     // the ONE diagnostics registry (D-ENV)
import qchem.Parallel;       // WorkerThreads (QCHEM_OPENMP_THREADS: the Becke mesh build)
import qchem.Vector3D;       // norm(rvec3_t)
import qchem.Mesh.Product;   // ProductMesh, MakeRadial, MakeAngular (the single-centre template)
import qchem.Mesh.Builder;   // MeshBuilder (efficient incremental accumulation)
import qchem.Mesh.BeckePartition;   // BeckePartitionWeight / PeriodicBeckeWeight: the ONE partition (the build and its derivative)
import qchem.SymmetrizeMesh; // MakeInvariantAngularMesh + FoldPointsPeriodic + MakeInvariant (the §6a imposed builds)
import qchem.Mesh.XCPolicy;   // AngularRuleMissing: a site with no invariant rule at a degree (an Outcome the Becke climb acts on)
import qchem.Symmetry.Group; // Symmetry::Frame, TrivialGroup, kAdmissionTolerance (what each mesh forces, pin 30)
import qchem.Reporting;      // the meshes' fields, one level into the caller's report scope (inert when no run is open)
import qchem.Timing;      // the timing ledger
import qchem.FormatGuard;   // FormatGuard
import qchem.Symmetry.Lattice_3D.Fold;   // FlipFixedPointsPeriodic (a Shubnikov fold's m = 0 points)
import qchem.Matrix3D;                   // Invert (fractional mesh coordinates)

namespace qchem {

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

//! \brief A point whose PARTITION weight is below this is dropped from an atom-centred mesh.  Not a calibration and not a screen of the
//! integral (such a point carries at most 1e-15 of its template weight): a SYMMETRY requirement.  A cell function near zero is
//! \f$s=\tfrac12(1-f)\f$ with \f$f\f$ rounding to 1: EXACTLY 0 at one point and \f$2^{-54}\approx5.6\times10^{-17}\f$ at its image
//! under a group op.  Dropping on w <= 0 kept the image and not the point, and the invariant molecular mesh threw "point has no image"
//! (lane B 2026-12-08, the partition table: N2 and TeF6 under SSF; measured P = 5.551115e-17 against 0).  So the threshold sits above that
//! roundoff floor (every other factor is <= 1, so the noise is at most \f$2^{-54}\f$), and far below anything that integrates.
inline constexpr double kNegligiblePartitionWeight=1e-15;

// The partition, and so the drop, is decided ONCE PER STABILIZER ORBIT on a representative site and copied to the orbit (qchem::StabilizerOrbitReps,
// lane S 2026-12-11; it replaced lane B's closure of the keep set, deleted 2026-12-12): a threshold applied to independently
// computed weights splits an orbit whose images carry roundoff-different weights.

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
        Result out{rvec3vec_t(natom, rvec3_t(0,0,0)), rmat3d_t(0,0,0, 0,0,0, 0,0,0)};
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
        out.virial=rmat3d_t(V[0][0],V[0][1],V[0][2], V[1][0],V[1][1],V[1][2], V[2][0],V[2][1],V[2][2]);
        return out;
    }
private:
    CellGeometry         itsCell;
    std::vector<rvec3_t> itsR;
    double               itsDPlane;
    std::shared_ptr<const qcMesh::CellPartition> itsPart;   //!< the build's partition (re-formed here with the build's arithmetic)
    double               itsEps;
};

//! \brief An ATOM-CENTRED mesh must carry one site block per centre -- checked LIVE, not by \c assert.
//!
//! The Becke build's whole point is that each point belongs to a named centre and its weight already
//! carries that centre's partition \f$w_A\f$, which is what makes \f$\int w_A f\f$ a real atomic
//! integral (doc/OpenWork.md Step 0a).  A path that rebuilds the mesh and forgets to reopen the blocks
//! does not FAIL -- \c qcMesh::SiteIntegrals is simply never reached and the site-moment instrument
//! prints nothing.  That happened, in Release, on every imposed run, for as long as the invariant-mesh
//! filter walked orbits instead of sites; the \c assert that should have caught it is compiled out under
//! NDEBUG.  So this throws: a silently missing instrument is worse than a stopped run.
void RequireSiteBlocks(const qcMesh::Mesh& m, const char* who)
{
    if (m.NSites()>0) return;
    throw std::runtime_error(std::string(who)+": the atom-centred (Becke) mesh came out with NO site "
        "blocks.  Its per-centre partition is what makes an integrated site moment/charge possible, so a "
        "mesh without them silently disables that instrument -- some rebuild of the point list dropped "
        "MeshBuilder::BeginSite.");
}

//! \a angPerAtom (optional) = per-atom angular sets -- the §6a W2b SITE-ADAPTED path (rep atoms carry
//! site-group-invariant sets, partners the op-rotated copies; the ops-taking MakeMesh(UnitCell)
//! overload builds them).
//! Null = the historical shared single-orientation angular grid.
//! \a repOf (optional, with \a angPerAtom): per atom, its ORBIT REPRESENTATIVE (an atom index <= its own).  A member's angular
//! set is its representative's rotated by the op that maps one onto the other, point for point, and the Becke partition is
//! invariant under that space-group op -- so member point q carries EXACTLY the representative's weight and keep decision
//! (V1.22, anchor batch 2026-10-21).  Partitioned once per orbit: the mesh is orbit-consistent BY CONSTRUCTION (the eps-tail
//! drops used to be bit-different per member, so the caller post-filtered orbit-incomplete points) and ~|orbit| x cheaper.
//! \a stabOf (optional, with \a repOf): per atom, its stabilizer's Cartesian rotations about it (filled on representatives): the drop
//! is then computed once per stabilizer orbit and copied (StabilizerOrbitReps), so the representative's own points stay invariant.
// Each direction's stabilizer-orbit representative on a site (qchem::StabilizerOrbitReps), or itself when there is no stabilizer.
static std::vector<size_t> SiteDirectionReps(const rvec3vec_t& dirs, const std::vector<Matrix3D<double>>* stab)
{
    if (stab && stab->size()>1) return StabilizerOrbitReps(dirs, *stab, kMeshMatchTol);
    std::vector<size_t> rep(dirs.size());
    for (size_t j=0; j<rep.size(); j++) rep[j]=j;
    return rep;
}

// The template points whose partition weight a site's build COMPUTES: one per (RadialSphere, orbit of directions), the orbit's representative.
// The template is ProductMesh's, point q = i nA + j (RadialSphere i, direction j, radial-major).  Ascending, so a serial build keeps index order.
static std::vector<size_t> OrbitRepresentativePoints(const std::vector<size_t>& rep, size_t nRadial)
{
    const size_t nA=rep.size();
    std::vector<size_t> todo;
    for (size_t i=0; i<nRadial; i++)
        for (size_t j=0; j<nA; j++) if (rep[j]==j) todo.push_back(i*nA+j);
    return todo;
}

// The rest of each orbit: its representative's partition weight and keep decision, direction for direction.
static void CopyFromOrbitRepresentatives(const std::vector<size_t>& rep, size_t nRadial, rvec_t& w, std::vector<char>& keep)
{
    const size_t nA=rep.size();
    for (size_t i=0; i<nRadial; i++)
        for (size_t j=0; j<nA; j++)
            if (rep[j]!=j) { w[i*nA+j]=w[i*nA+rep[j]]; keep[i*nA+j]=keep[i*nA+rep[j]]; }
}

// Minimum interplanar spacing d_i = 1/sqrt((M^-1)_ii): a point in cell n0 is at least s*dPlane from anything at Chebyshev cell distance > s
// (s whole cell layers in between) -- the periodic partition's layer-tail floor (the mesh build and the site partition below).
static double MinInterplanarSpacing(const UnitCell& cell)
{
    const Matrix3D<double>& A=cell.GetCellMatrix();
    Matrix3D<double> Minv=Invert(Transpose(A)*A);
    return 1.0/sqrt(std::max(Minv(1,1),std::max(Minv(2,2),Minv(3,3))));
}

qcMesh::Mesh MakePeriodicBeckeMesh(const UnitCell& cell, const qcMesh::MeshParams& mp,
                                   const std::vector<qcMesh::AngularMesh>* angPerAtom = nullptr,
                                   const std::vector<size_t>* repOf = nullptr,
                                   const std::vector<std::vector<Matrix3D<double>>>* stabOf = nullptr)
{
    qchem::report::Timed timed("setup: becke mesh build");
    using qcMesh::BeckeCutoff;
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
        const std::vector<size_t> rep =SiteDirectionReps((angPerAtom ? (*angPerAtom)[ia] : ang).Dirs(), stabOf ? &(*stabOf)[ia] : nullptr);
        const std::vector<size_t> todo=OrbitRepresentativePoints(rep, rad.size());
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
    auto AngularName=[](qcMesh::AngularKind a)
    { switch (a) {
        case qcMesh::AngularKind::Lebedev:         return "Lebedev";
        case qcMesh::AngularKind::GaussLegendre: return "GaussLegendre";
        case qcMesh::AngularKind::None:          return "none (radial-only)"; }
      return "?"; };
    auto RadialName=[](qcMesh::RadialKind r)
    { switch (r) {
        case qcMesh::RadialKind::MHL:    return "MHL";
        case qcMesh::RadialKind::Log:    return "Log";
        case qcMesh::RadialKind::Linear: return "Linear";
        case qcMesh::RadialKind::DE2:    return "DE2"; }
      return "?"; };
    size_t nDirs=0;
    if (angPerAtom) for (const auto& a : *angPerAtom) nDirs=std::max(nDirs, a.size());
    else            nDirs=ang.size();
    size_t total=0;
    if (angPerAtom) for (const auto& a : *angPerAtom) total+=size_t(rad.size())*a.size();
    else            total=natom*size_t(rad.size())*ang.size();
    const size_t kept=mesh.size();
    const double angRot=angPerAtom ? 0.0 : mp.angRot;   // a site-adapted rule is the site's own: the rotation applies to the plain factory grid only
    std::cout<<"[Becke grid] natom="<<natom<<" radial="<<RadialName(mp.radial)<<" nR="<<mp.nRadial
             <<" alpha="<<(mp.radial==qcMesh::RadialKind::DE2 ? mp.de2_alpha : mp.mhl_alpha)<<" angular="<<(angPerAtom?"SITE-ADAPTED":AngularName(mp.angular))
             <<" L="<<mp.angularDegree<<" ("<<nDirs<<" dirs"<<(angPerAtom?" max/atom":"")<<")";
    if (angRot!=0.0) std::cout<<" angRot="<<angRot;
    std::cout<<" beckeOrder="<<k
             <<" points="<<kept<<" (dropped "<<total-kept<<" tail pts)"<<std::endl;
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
    rpt::Set("nDirs", (long)nDirs); rpt::Set("beckeOrder", k); rpt::Set("partition", part->Name()); rpt::Set("points", (long)kept);
    rpt::Set("dropped", (long)(total-kept)); rpt::Set("eps", eps);
    return mesh;
}

} //anon

// §6a W2b: the SITE-ADAPTED periodic Becke mesh.  Per atom ORBIT of the imposed ops, the representative
// atom carries a site-group-INVARIANT angular set (MakeInvariantAngularMesh under its CARTESIAN stabilizer
// A·W·A⁻¹) and every symmetry partner carries the op-rotated copy (the atom-fold's edge op) -- so the whole
// mesh maps onto itself under every op BY CONSTRUCTION (the T2 precondition), with the fuzzy-Voronoi
// partition computed on the final point set (a geometric function of the atom distances, so the weights
// inherit the invariance).
//! \brief GPW_MESH_ORTHO=M: HOW ORTHOGONAL ARE PLANE WAVES UNDER THIS MESH'S QUADRATURE?
//!
//! WHY IT IS ONE FUNCTION AND NOT A MATRIX.  The discrete overlap of two plane waves on a mesh,
//! \f$S_{GG'}=\sum_g w_g e^{i(G'-G)\cdot r_g}\f$, depends only on the DIFFERENCE, so the whole
//! non-orthogonality is one scalar function \f$T(\Delta G)\f$ over the difference set -- O(npts) per
//! \f$\Delta G\f$, with no \f$N_G^2\f$ object anywhere.  \f$T(\Delta G)/\Omega\f$ IS the mesh's
//! quadrature error for a plane wave of wavevector \f$\Delta G\f$, and \f$T(0)/\Omega=1\f$ exactly by
//! construction -- a free correctness check on the census itself.
//!
//! WHAT IT IS FOR.  A plane-wave \c VxcFit on a Becke grid is asserted out (item I3 in Hamiltonians.C) and
//! the projection \f$\langle c_G|v_{xc}\rangle=\sum_g w_g v_{xc}(r_g)e^{-iG\cdot r_g}\f$ is a perfectly
//! ordinary real-space quadrature that takes any mesh (user, 2026-08-22) -- but on a UNIFORM raster the
//! plane waves are DISCRETELY ORTHOGONAL, so the fit is a projection with no metric, while on any other
//! mesh it becomes a genuine fit with an overlap to invert.  This measures how far from orthogonal.
//!
//! THE EXPECTATION, so the measurement can refute it: a Becke mesh is built for the OPPOSITE integrand --
//! dense RadialSpheres at the nuclei, sparse in the interstitial, tuned for sharp atom-centred cusps.  A
//! plane wave has uniform amplitude everywhere and oscillates fastest exactly where the mesh is thinnest,
//! and through a RadialSphere it is an ANGULAR oscillation -- so the error should be ~0 at small
//! \f$|\Delta G|\f$ (a near-constant integrand) and degrade once \f$|\Delta G|\f$ outruns the Lebedev
//! order.  Reported binned in \f$|\Delta G|\f$ so the onset is visible rather than averaged away.
void ReportMeshPlaneWaveOrtho(const UnitCell& cell, const qcMesh::Mesh& mesh)
{
    const auto e=qchem::Diagnostics::Value("mesh_ortho");
    if (!e) return;
    const int M=std::max(1, std::atoi(e->c_str()));            // half-width of the integer Delta-G box (default 1 -> set 4)
    const rvec3vec_t& R=mesh.Points();
    const rvec_t&     W=mesh.Weights();
    if (R.size()==0) return;
    double Omega=0.0; for (size_t g=0; g<W.size(); ++g) Omega+=W[g];
    const CellGeometry B=cell.MakeReciprocal();

    // Bin in |Delta G| (a.u.^-1).  Geometric-ish edges: the interesting behaviour is an ONSET, not a slope.
    constexpr size_t kNBin=8;
    const double edge[kNBin]={0.5,1.0,1.5,2.0,3.0,4.0,6.0,1e300};
    double binMax[kNBin]={0,0,0,0,0,0,0,0}, binSum[kNBin]={0,0,0,0,0,0,0,0};
    size_t binN[kNBin]={0,0,0,0,0,0,0,0};
    double t0=0.0;
    for (int mx=-M; mx<=M; ++mx) for (int my=-M; my<=M; ++my) for (int mz=-M; mz<=M; ++mz)
    {
        const rvec3_t G=B.ToCartesian(rvec3_t(double(mx),double(my),double(mz)));
        const double  g2=G*G;
        double re=0.0, im=0.0;
        for (size_t q=0; q<R.size(); ++q)
        {
            const double ph=G*R[q];
            re+=W[q]*cos(ph); im+=W[q]*sin(ph);
        }
        const double t=sqrt(re*re+im*im)/Omega;
        if (g2<1e-20) { t0=t; continue; }             // Delta G = 0: the T(0)/Omega == 1 self-check
        const double gg=sqrt(g2);
        size_t b=0; while (b+1<kNBin && gg>=edge[b]) b++;
        binMax[b]=std::max(binMax[b],t); binSum[b]+=t; binN[b]++;
    }
    std::cout<<"[mesh ortho] npts="<<R.size()<<"  T(0)/Omega="<<t0
             <<" (must be 1)  |Delta G| box M="<<M<<std::endl;
    const char* lbl[kNBin]={"<0.5","0.5-1","1-1.5","1.5-2","2-3","3-4","4-6",">6"};
    std::cout<<"[mesh ortho] |T(dG)|/Omega  (0 = orthogonal):";
    for (size_t b=0;b<kNBin;b++)
        if (binN[b]) std::cout<<"  "<<lbl[b]<<": max="<<binMax[b]<<" mean="<<binSum[b]/double(binN[b])
                              <<" (n="<<binN[b]<<")";
    std::cout<<std::endl;
}

// WHAT A CELL'S MESH FORCES, from the one descriptor (qcMesh::Forces; doc/Pins.md pin 30, Group face step 3b) in the cell's frame: its
// lattice, and no centre -- a cell has a lattice of sites, and no field periodic on a lattice is spherical about one point (only a
// constant is both).  So the radial-only set (angular none) cannot exist here: a CONSTRUCTION REFUSAL, the descriptor's own reason.
// \a mp is the mesh AS BUILT: an Auto kind reaching the uniform branch is stamped as the uniform raster it became.
static Symmetry::GroupPtr CellMeshForces(const UnitCell& cell, const qcMesh::MeshParams& mp)
{
    const auto H=qcMesh::Forces(mp, Symmetry::Frame{.lattice=cell.GetCellMatrix(), .centre={}});
    if (!H) throw std::invalid_argument("the periodic cell mesh: "+H.Error()+" (doc/Pins.md pin 30)");
    return H.Value();
}
static qcMesh::MeshParams AsUniform(qcMesh::MeshParams mp) {mp.cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Uniform); return mp;}

//! The site-adapted angular sets of a Becke cell mesh at degree \a L, one per site (built on each atom orbit's representative, rotated onto its
//! members), with the atom fold they were built on.  A site whose group has no positive exact rule at \a L is a LEGITIMATE failure (MnO's
//! 12-op site past 53): an Outcome naming the site and the degree.  \a why (when the caller builds a mesh) picks the way out the message names.
struct SiteAngularSets
{
    std::vector<qcMesh::AngularMesh> ang;
    std::vector<rvec3_t>             F;    // fractional atom sites
    Symmetry::Lattice_3D::Fold       af;   // atom orbits + the rep->partner edge ops
    std::vector<std::vector<Matrix3D<double>>> stab;   // per REPRESENTATIVE, its site group's Cartesian rotations (one partition per stabilizer orbit)
};
static Outcome<SiteAngularSets, qcMesh::AngularRuleMissing> BuildSiteAngularSets(const UnitCell& cell, int L, const std::vector<Symmetry::SymOp>& ops,
                                                                                std::optional<qcMesh::MeshInvariance> why)
{
    namespace SL = Symmetry::Lattice_3D;
    // Every BUILD is charged here, the degree probe's and the mesh's alike (a memo hit charges nothing): the bucket counts what was built.
    qchem::report::Timed timed("setup: site-adapted angular sets (W2b)");
    std::vector<rvec3_t> F;                         // fractional atom sites
    for (const Site& a : cell.Sites()) F.push_back(cell.ToFractional(a.R));
    SL::Fold af = SL::FoldPointsPeriodic(F, ops, 1e-6);   // atom orbits + the rep->partner edge ops

    const Matrix3D<double>& A = cell.GetCellMatrix();
    const Matrix3D<double> Ainv = Invert(A);
    auto cart  = [&](const Matrix3D<double>& W) {return A*W*Ainv;};   // fractional op -> Cartesian rotation
    auto fixes = [&](const SL::SymOp& op, const rvec3_t& f)           // torus site-stabilizer test
    {
        rvec3_t im = op.W*f + op.tau;
        double dx = im.x-f.x, dy = im.y-f.y, dz = im.z-f.z;
        dx -= floor(dx+0.5); dy -= floor(dy+0.5); dz -= floor(dz+0.5);
        return dx*dx+dy*dy+dz*dz < 1e-12;
    };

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
    for (size_t o = 0; o < af.Reps(); ++o)
    {
        const rvec3_t& fr = F[af.repRaw[o]];
        std::vector<Matrix3D<double>> siteOps;
        for (const auto& op : ops) if (fixes(op, fr)) siteOps.push_back(cart(op.W));
        stab[size_t(af.repRaw[o])] = siteOps;
        auto built=TryInvariantAngularMesh(siteOps, L, bondDirs(fr));
        if (!built)
            {
                // The builder's failure, said for THIS site and THIS run's cause.  The commonest one measured (lane H's LiCoO2, 2026-11-29): a
                // lattice that carries its group only to the digits a deck states.  The Cartesian site ops A W A^-1 are then orthogonal only
                // to that, the orbit sums are not exactly invariant, and no positive rule meets the moments: even L=29 fails at 3.6e-9.
                double orthErr=0.0;
                for (const auto& R : siteOps)
                {
                    const Matrix3D<double> RtR=Transpose(R)*R;
                    for (int i=1;i<=3;i++) for (int j=1;j<=3;j++) orthErr=std::max(orthErr, std::fabs(RtR(i,j)-(i==j ? 1.0 : 0.0)));
                }
                std::ostringstream os;
                os<<"the site-adapted Becke mesh: atom "<<af.repRaw[o]<<" (site group of "<<siteOps.size()<<" ops) has no positive exact angular rule "
                  <<"of degree "<<L<<"; its Cartesian ops are orthogonal to "<<std::scientific<<std::setprecision(1)<<orthErr<<" (max |R^T R - I|)";
                if (orthErr>1e-12) os<<" -- the cell carries its symmetry group only to that, so state the lattice vectors to full precision";
                os<<".  "<<(!why ? "" : *why==qcMesh::MeshInvariance::ImposedSymmetry ? "Or lower mesh.angularDegree, or run without imposeSymmetry."
                                                                                        : "Or build the plain mesh on this FREE run (solid.meshSymmetric false), or lower xcMesh.angularDegree.")
                  <<"  ("<<built.Error()<<")";
                return Outcome<SiteAngularSets, qcMesh::AngularRuleMissing>::Fail({L, af.repRaw[o], os.str()});
            }
        const qcMesh::Mesh& aq=built.Value();
        for (auto [mi, oi] : af.members[o])
        {
            assert(oi>=0 && "site-adapted Becke mesh: the imposed op set must be a group (edge op per partner)");
            const Matrix3D<double> Rrot = cart(ops[oi].W);
            rvec3vec_t d(aq.size());
            rvec_t     w(aq.size());
            for (size_t i = 0; i < aq.size(); ++i) {d[i] = Rrot*aq.Points()[i]; w[i] = aq.Weights()[i];}
            ang[mi] = qcMesh::AngularMesh(std::move(d), std::move(w));
        }
    }
    return Outcome<SiteAngularSets, qcMesh::AngularRuleMissing>::Ok({std::move(ang), std::move(F), std::move(af), std::move(stab)});
}

//! The maker's memo of BUILT site angular sets (SiteAngularSetMemo's doc in the interface).  The key is (L, the ops' W and tau, exactly):
//! the sets are a pure function of them and of the maker's fixed cell (the spin action does not enter).  Only successes are kept: a failure's
//! message names the caller's way out (\a why), and a failed degree ends the climb's angular axis, so it is not asked twice.
class SiteAngularSetMemo
{
public:
    std::shared_ptr<const SiteAngularSets> Find(int L, const std::vector<Symmetry::SymOp>& ops) const
    {
        for (const Entry& e : itsEntries) if (e.L==L && SameOps(e.ops, ops)) return e.sets;
        return nullptr;
    }
    void Keep(int L, const std::vector<Symmetry::SymOp>& ops, std::shared_ptr<const SiteAngularSets> sets) {itsEntries.push_back({L, ops, std::move(sets)});}
    std::mutex lock;   //!< held across a lookup and its build, so two threads asking one degree build it once
private:
    static bool SameOps(const std::vector<Symmetry::SymOp>& a, const std::vector<Symmetry::SymOp>& b)
    {
        if (a.size()!=b.size()) return false;
        for (size_t o=0;o<a.size();o++)
        {
            if (!(a[o].tau.x==b[o].tau.x && a[o].tau.y==b[o].tau.y && a[o].tau.z==b[o].tau.z)) return false;
            for (int i=1;i<=3;i++) for (int j=1;j<=3;j++) if (!(a[o].W(i,j)==b[o].W(i,j))) return false;
        }
        return true;
    }
    struct Entry { int L; std::vector<Symmetry::SymOp> ops; std::shared_ptr<const SiteAngularSets> sets; };
    std::vector<Entry> itsEntries;
};
std::shared_ptr<SiteAngularSetMemo> MakeSiteAngularSetMemo() {return std::make_shared<SiteAngularSetMemo>();}

//! The sets at (L, ops): from \a memo when it holds them, else built (and kept there on success).  No memo: built every time.
static Outcome<std::shared_ptr<const SiteAngularSets>, qcMesh::AngularRuleMissing> SiteAngularSetsAt(const UnitCell& cell, int L,
                                                                                                     const std::vector<Symmetry::SymOp>& ops,
                                                                                                     std::optional<qcMesh::MeshInvariance> why,
                                                                                                     SiteAngularSetMemo* memo)
{
    using O=Outcome<std::shared_ptr<const SiteAngularSets>, qcMesh::AngularRuleMissing>;
    std::unique_lock<std::mutex> held;
    if (memo)
    {
        held=std::unique_lock<std::mutex>(memo->lock);
        if (auto found=memo->Find(L, ops)) return O::Ok(std::move(found));
    }
    auto built=BuildSiteAngularSets(cell, L, ops, why);
    if (!built) return O::Fail(built.Error());
    auto sets=std::make_shared<const SiteAngularSets>(built.TakeValue());
    if (memo) memo->Keep(L, ops, sets);
    return O::Ok(std::move(sets));
}

Outcome<int, qcMesh::AngularRuleMissing> SiteAdaptedAngularRule(const UnitCell& cell, int L, const std::vector<Symmetry::SymOp>& ops,
                                                                 SiteAngularSetMemo* memo)
{
    if (ops.empty()) return Outcome<int, qcMesh::AngularRuleMissing>::Ok(L);
    auto sets=SiteAngularSetsAt(cell, L, ops, std::nullopt, memo);
    if (!sets) return Outcome<int, qcMesh::AngularRuleMissing>::Fail(sets.Error());
    return Outcome<int, qcMesh::AngularRuleMissing>::Ok(L);
}

qcMesh::Mesh MakeMesh(const UnitCell& cell, const qcMesh::MeshParams& mp, const std::vector<Symmetry::SymOp>& ops, qcMesh::MeshInvariance why,
                      SiteAngularSetMemo* memo)
{
    (void)CellMeshForces(cell, mp);   // refuse what cannot exist on a cell, before any point is built
    namespace SL = Symmetry::Lattice_3D;
    assert(!ops.empty());

    // UNIFORM kind: there is no site-adapted construction to do -- build the generic mesh and group-average
    // it onto the op orbits (W1; a no-op dedup when the grid is already commensurate).  This branch used to
    // sit in the CALLER (GPW_IBS's XC-quadrature factory), which meant a BASIS was switching on cellKind to
    // decide how a STRUCTURE builds its own mesh.  The structure owns the mesh; it owns the strategy.
    if (mp.cellKind!=qcMesh::UnitCellKind::Becke)
    {
        qcMesh::Mesh m=MakeInvariant(MakeMesh(cell, mp), cell.GetCellMatrix(), ops, kMeshMatchTol);
        m.InstallForces(CellMeshForces(cell, AsUniform(mp)));   // the orbit-averaged raster is still this cell's lattice of points
        ReportMeshPlaneWaveOrtho(cell, m);
        return m;
    }

    // BECKE kind: site-adapted, invariant by construction (W2b) -- the rest of this function.
    // The ANGULAR part is the invariant rule each site's group admits at the recipe's DEGREE: a Lebedev / GaussLegendre scheme is not
    // invariant under a general site group, so this builder reads the degree and no scheme.  That substitution is a POLICY, decided and
    // said by the caller's policy layer (policy InvariantAngularRule, qchem::ResolveInvariantAngularRule in SolidSetup; it moved there
    // 2026-12-12 from a warning printed here, OOD row "A stated angular rule ... REPLACED in the library").  An unset degree is resolved
    // there too, so one reaching here is a caller that skipped the policy: a broken invariant.
    const int L = mp.angularDegree;
    if (L<=0)
        throw std::logic_error("MakeMesh(cell, ops): the site-adapted Becke mesh needs a resolved angular degree, got "+std::to_string(L)+
                               " (the policy layer resolves an unset one: policy InvariantAngularRule)");

    // The sets: the maker's memo when the degree probe built them already (the bucket "setup: site-adapted angular sets (W2b)" is charged
    // inside the build itself).
    auto sets=SiteAngularSetsAt(cell, L, ops, why, memo);
    if (!sets) throw std::runtime_error(sets.Error().why);   // this caller DEMANDS the rule (the stated or climbed degree): nothing here can act on its absence
    const SiteAngularSets& built=*sets.Value();
    const std::vector<rvec3_t>& F=built.F;
    const SL::Fold& af=built.af;
    const std::vector<qcMesh::AngularMesh>& ang=built.ang;
    // V1.22: one partition per ATOM ORBIT, copied to its members point for point (see MakePeriodicBeckeMesh) -- the mesh is
    // orbit-consistent by construction.  This replaced the post-filter that dropped orbit-INCOMPLETE eps-borderline points
    // (the builder's per-point tail drops were bit-different across an orbit) with a SECOND full orbit fold over ~97k points.
    std::vector<size_t> repOf(F.size());
    for (size_t o = 0; o < af.Reps(); ++o)
        for (auto [mi, oi] : af.members[o]) repOf[mi] = size_t(af.repRaw[o]);
    qcMesh::Mesh mb = MakePeriodicBeckeMesh(cell, mp, &ang, &repOf, &built.stab);
    RequireSiteBlocks(mb, "MakeMesh(UnitCell, imposed, Becke)");
    ReportMeshPlaneWaveOrtho(cell, mb);   // the BECKE arm: built for cusps, asked about plane waves
    return mb;
}

// A periodic cell's real-space integration mesh.  Two kinds (mp.cellKind):
// Uniform -- a UNIFORM grid over the cell: n=mp.nUniform points per axis at cell-fractional midpoints
// f = ((i+1/2)/n, (j+1/2)/n, (k+1/2)/n), mapped to Cartesian by r = A f (ToCartesian), each carrying equal
// weight Omega/n^3.  For a cell-periodic integrand the midpoint rule is the natural (and, for smooth
// periodic fields, exponentially convergent) quadrature.  This is the working lattice mesh that lets the
// geometry-neutral PP terms (PP_Local/PP_NonLocal) run on a real-space lattice basis.  (Plane-wave DFT
// integrates in G-space on the basis's own grid, so it never asks for this.)
// Becke -- the atom-centred periodic fuzzy-Voronoi quadrature above (dense radial near each nucleus,
// cheap diffuse tails): the XC quadrature for pointwise-nonlinear, sharp-at-the-core fields.
qcMesh::Mesh MakeMesh(const UnitCell& cell, const qcMesh::MeshParams& mp)
{
    (void)CellMeshForces(cell, mp);   // refuse what cannot exist on a cell, before any point is built
    if (mp.cellKind==qcMesh::UnitCellKind::Becke)
    {
        qcMesh::Mesh mB=MakePeriodicBeckeMesh(cell,mp);
        RequireSiteBlocks(mB, "MakeMesh(UnitCell, free, Becke)");
        ReportMeshPlaneWaveOrtho(cell, mB);   // the FREE (non-imposed) Becke arm
        return mB;
    }

    // Points per axis: DERIVE from a physical grid cutoff when mp.eCut>0 (the GPW / Nyquist path), else the
    // manual mp.nUniform.  The Nyquist relation itself is qcMesh::UniformDivisions -- named once beside the
    // two MeshParams fields it relates, because the resolution CHECKS (is this mesh fine enough for the
    // basis? which grid is cheaper?) need the same mapping and must not re-derive it.
    const int n = mp.eCut>0.0 ? qcMesh::UniformDivisions(cell.SizingGeometry().GetMaximumCellEdge(), mp.eCut) : mp.nUniform;   // the frozen rule
    assert(n>0);
    const double w=cell.GetCellVolume()/(double(n)*n*n);   // equal weight Omega/n^3
    rvec3vec_t R(size_t(n)*n*n);
    rvec_t     W(size_t(n)*n*n);
    size_t q=0;
    for (int i=0; i<n; i++)
        for (int j=0; j<n; j++)
            for (int k=0; k<n; k++,q++)
            {
                R[q]=cell.ToCartesian(rvec3_t((i+0.5)/n, (j+0.5)/n, (k+0.5)/n));   // r = A f, fractional midpoints
                W[q]=w;
            }

    // Announce, like the Becke branch -- so a run's report always says WHICH cell quadrature is in play -- and LIKE it,
    // ONE LEVEL IN (user ruling 2026-11-02): the caller (PP_Local, PP_NonLocal, the GPW PP quadrature, the XC quadrature)
    // opened a report::Scope naming itself, and these fields land there.  Was a root-anchored grids.unitCellUniform.
    cell.SetUniformGridFields(vec3_t<int>(n,n,n), mp.eCut);
    qcMesh::Mesh m(std::move(R), std::move(W));
    // The points ARE the cell's midpoint raster in (i,j,k) row-major order, so a Fourier series on this cell is sampled
    // here by the exact inverse FFT, not the NUFFT default (the rho-tilde sampler, OpenWork §4; user ruling 2026-11-04).
    m.InstallFourierSampling(std::make_shared<const MidpointRasterSampling>(ivec3_t(n,n,n),
        cell.ToCartesian(rvec3_t(1,0,0)), cell.ToCartesian(rvec3_t(0,1,0)), cell.ToCartesian(rvec3_t(0,0,1))));
    m.InstallForces(CellMeshForces(cell, AsUniform(mp)));   // a field on the raster is periodic on this lattice by construction (pin 30)
    ReportMeshPlaneWaveOrtho(cell, m);   // the UNIFORM control: exact orthogonality up to Nyquist
    return m;
}

// ---- The Becke molecular integration mesh (module-internal; MakeMesh(Atom) and MakeMesh(Molecule)) --------
// A. D. Becke, J. Chem. Phys. 88(4), 2547 (1988).  Cell function for atom i at point r:
//   p_i(r) = prod_{j != i} s(mu_ij),   mu_ij = (|r-R_i| - |r-R_j|) / |R_i - R_j|,   s(mu) = 1/2(1 - f_k(mu)).
// mu is bounded in [-1,1] for ANY nonzero separation (reverse triangle inequality); the only singularity is
// exactly coincident atoms (R_ij = 0), where we set mu = 0 (so s = 1/2 -> a coincident dimer integrates to
// the single-atom result).  Serves both Atom (natom==1: just the shifted product grid) and Molecule.
// The smoothing polynomial s(mu) is the shared qcMesh::BeckeCutoff (also used by the periodic
// UnitCell Becke partition).
using qcMesh::BeckeCutoff;

// A STATED uniform cell mesh is refused: it would impose a translation group this structure lacks (a representation may not
// impose a symmetry the structure lacks -- UTHamiltonian VxcProductSpace).  \c Auto and \c Becke both mean the atom-centred mesh.
// Until 2026-10-31 \c cellKind was ignored here, so a uniform request ran Becke silently.
static void RefuseCellMesh(const qcMesh::MeshParams& mp, const char* what)
{
    if (mp.cellKind==qcMesh::UnitCellKind::Uniform)
        throw std::invalid_argument(std::string(what)+": a uniform CELL mesh imposes a translation group; this structure has none "
                                    "(point-group symmetry only) -- To fix this, please state cellKind Becke or Auto -- the atom-centred mesh.");
}

// THE MESH REPORTS ITSELF as it is built (OpenWork §3 "A molecule's mesh never reports itself", 2026-11-02), ONE LEVEL IN:
// the CALLER opens a report::Scope naming itself (the XC quadrature, a PP term, the auxiliary fit, the residual measure ...)
// and this builder writes cursor-relative fields there -- the periodic builder's field names (UnitCell.C), never a key or a
// path of its own (user ruling: the caller sets the context, the callee reports one level in).  Inert outside a run.
static const char* RadialName(qcMesh::RadialKind r)
{
    switch (r)
    {
        case qcMesh::RadialKind::MHL:    return "MHL";
        case qcMesh::RadialKind::Log:    return "Log";
        case qcMesh::RadialKind::Linear: return "Linear";
        case qcMesh::RadialKind::DE2:    return "DE2";
    }
    return "?";
}
static const char* AngularName(qcMesh::AngularKind a)
{
    switch (a)
    {
        case qcMesh::AngularKind::Lebedev:       return "Lebedev";
        case qcMesh::AngularKind::GaussLegendre: return "GaussLegendre";
        case qcMesh::AngularKind::None:          return "none (radial-only)";
    }
    return "?";
}
static void ReportMolecularMesh(size_t natom, const qcMesh::MeshParams& mp, const qcMesh::CellPartition* part, size_t nDirs, size_t total, size_t kept)
{
    namespace rpt=qchem::report;
    rpt::Set("kind", "Becke"); rpt::Set("natom", (long)natom); rpt::Set("radial", RadialName(mp.radial));
    rpt::Set("nRadial", mp.nRadial); if (mp.radial==qcMesh::RadialKind::DE2) { rpt::Set("de2_alpha", mp.de2_alpha); rpt::Set("de2_rMax", mp.de2_rMax); } else rpt::Set("mhl_alpha", mp.mhl_alpha); rpt::Set("angular", AngularName(mp.angular));
    rpt::Set("L", mp.angularDegree); rpt::Set("nDirs", (long)nDirs); rpt::Set("beckeOrder", mp.beckeOrder); rpt::Set("partition", part ? part->Name() : std::string("none (one site)"));
    rpt::Set("points", (long)kept); rpt::Set("dropped", (long)(total-kept));
}

//! \brief THE MOLECULAR BECKE MESH's WEIGHT RESPONSE (qcMesh::MeshWeightResponse; lane B 2026-11-22, the molecular twin of the periodic
//! one in UnitCell.C).  Installed by AtomCentredMesh (MakeMesh for an Atom or a Molecule), which alone knows how the weights were made: each kept point g of site a carries
//! w_g = w_q W_a(R_a + u_g), w_q its template weight, W_a the Becke partition (qcMesh::BeckePartitionWeight, order k).  For f held per point,
//! d(Σ_g f_g w_g)/dR_D = Σ_g f_g w_q dW_a/dR_D, the point riding its owner (qcMesh::BeckePartitionGradient, which sums to zero over D), and
//! the virial Σ_D (d/dR_D) ⊗ R_D.  ONE home for the partition: the build and this derivative call the same leaf.  A consumer is any term
//! whose energy is Σ_g w_g f_g on this mesh at fixed f: the δ XC energy (f = e_xc), and the outer quadrature of a δ Hartree.
class MolecularBeckeResponse : public qcMesh::MeshWeightResponse
{
public:
    MolecularBeckeResponse(std::vector<rvec3_t> R, std::shared_ptr<const qcMesh::CellPartition> part) : itsR(std::move(R)), itsPart(std::move(part)) {}
    Result Pullback(const qcMesh::Mesh& m, const rvec_t& f) const override;
private:
    std::vector<rvec3_t> itsR;
    std::shared_ptr<const qcMesh::CellPartition> itsPart;   //!< the build's partition
};

MolecularBeckeResponse::Result MolecularBeckeResponse::Pullback(const qcMesh::Mesh& m, const rvec_t& f) const
{
    const size_t natom=itsR.size();
    if (f.size()!=m.size()) throw std::invalid_argument("MolecularBeckeResponse: the field is "+std::to_string(f.size())+" for "+std::to_string(m.size())+" points");
    if (m.OwnerOffsets().size()!=m.size() || m.NSites()!=natom)
        throw std::logic_error("MolecularBeckeResponse: the mesh carries no owner offsets or not one site block per atom");
    qchem::report::Timed timed("force: becke weight response");
    Result out{rvec3vec_t(natom, rvec3_t(0,0,0)), rmat3d_t(0,0,0, 0,0,0, 0,0,0)};
    if (natom==1) return out;   // one atom: W = 1 everywhere, no response
    const rvec3vec_t& U=m.OwnerOffsets();
    const rvec_t& W=m.Weights();
    for (size_t a=0; a<natom; a++)
        for (size_t g=m.SiteBegin(a); g<m.SiteEnd(a); g++)
        {
            if (f[g]==0.0) continue;
            const rvec3_t r=itsR[a]+U[g];
            const double wP=itsPart->Weight(itsR, a, r);
            // THE PLATEAUS (as the periodic response; measured there 2026-11-19): where W is 1 or 0 to 1e-14 its derivative is of that order.
            if (wP>1.0-1e-14 || wP<1e-14) continue;
            const double s=f[g]*W[g]/wP;   // f_g w_q
            const std::vector<rvec3_t> dW=itsPart->WeightGradient(itsR, a, r);
            for (size_t D=0; D<natom; D++) out.gradient[D]+=s*dW[D];
        }
    for (size_t D=0; D<natom; D++)
    {
        const double gg[3]={out.gradient[D].x, out.gradient[D].y, out.gradient[D].z}, xx[3]={itsR[D].x, itsR[D].y, itsR[D].z};
        for (int x=0;x<3;x++) for (int y=0;y<3;y++) out.virial(x+1,y+1)+=gg[x]*xx[y];
    }
    return out;
}

//! \brief THE POINT-GROUP BUILD of the atom-centred mesh (V-FOLD-NEUTRAL step 1): what AtomCentredMesh needs to build a mesh invariant
//! under a molecule's ops.  \c frame rotates the ONE shared angular set (its columns are the frame axes in Cartesian coordinates);
//! \c repOf names each atom's orbit representative (an atom index <= its own) and \c edge the Cartesian op that maps the representative
//! onto it.  A member's points are its representative's, carried by that op POINT FOR POINT with the weight copied: the Becke partition
//! depends only on distances, so the op leaves it invariant, and copying makes the orbit's weights agree bit for bit (the solid's V1.22
//! lesson, where an independently built member dropped eps-borderline points differently).
struct MolecularOrbitBuild
{
    Matrix3D<double>              frame;
    std::vector<size_t>           repOf;
    std::vector<Matrix3D<double>> edge;
    std::vector<std::vector<Matrix3D<double>>> stab;   //!< per REPRESENTATIVE, its stabilizer's Cartesian rotations about it (one partition per stabilizer orbit)
};

static qcMesh::Mesh AtomCentredMesh(const Structure& atoms, const qcMesh::MeshParams& mp, const MolecularOrbitBuild* sym=nullptr)
{
    RefuseCellMesh(mp, "the atom-centred (molecule / atom) mesh");
    // WHAT THIS MESH FORCES, from the one descriptor (qcMesh::Forces; doc/Pins.md pin 30, Group face step 3b) in the structure's own frame
    // (its group's: an atom offers its site, a molecule's finite point group offers no centre).  Only the radial-only set (angular none)
    // forces anything, O(3) about the one centre, so it exists only on the atom: elsewhere a CONSTRUCTION REFUSAL, the descriptor's reason.
    Symmetry::GroupPtr forced=Symmetry::TrivialGroup();
    if (mp.angular==qcMesh::AngularKind::None)
    {
        const auto H=qcMesh::Forces(mp, atoms.MakeSymmetry(Symmetry::kAdmissionTolerance)->MakeFrame());
        if (!H) throw std::invalid_argument("the atom-centred mesh: "+H.Error()+" (doc/Pins.md pin 30)");
        forced=H.Value();
    }
    const int beckeOrder=mp.beckeOrder;
    assert(beckeOrder>=0);
    size_t natom=atoms.GetNumAtoms();

    std::vector<rvec3_t> R(natom);
    std::vector<int>     Z(natom);
    for (size_t i=0; i<natom; i++) { R[i]=atoms.Sites()[i].R; Z[i]=atoms.Sites()[i].Z; }
    // ONE partition object (the recipe's): the build and its weight response.  One atom has no partition (its weight is 1): none is
    // built, so an atom never needs a size adjustment's radius.
    const std::shared_ptr<const qcMesh::CellPartition> part= natom>1 ? qcMesh::MakeCellPartition(mp.partition, beckeOrder, Z) : nullptr;

    qcMesh::RadialMesh  rad=qcMesh::MakeRadial(mp);   // one single-center template reused (ShiftOrigin per atom)
    qcMesh::AngularMesh ang=qcMesh::MakeAngular(mp);
    if (sym)   // the shared set, rotated into the point group's frame: invariant under every op of D2h type there (Lebedev is Oh-invariant)
    {
        rvec3vec_t d(ang.size());
        for (size_t i=0; i<ang.size(); i++) d[i]=sym->frame*ang.Dirs()[i];
        ang=qcMesh::AngularMesh(std::move(d), ang.W());
    }

    // The representatives' kept points (owner offset u, weight), for their orbit members to copy: filled only on the symmetric build.
    std::vector<std::vector<std::pair<rvec3_t,double>>> kept(sym ? natom : 0);
    qcMesh::MeshBuilder out;
    for (size_t ia=0; ia<natom; ia++)
    {
        out.BeginSite();   // one block per atom, in atom order (SiteIntegrals, the radial Poisson operator)
        if (sym && sym->repOf[ia]!=ia)   // an orbit member: its representative's points, carried by the edge op (the rep comes first)
        {
            const Matrix3D<double>& W=sym->edge[ia];
            for (const auto& [u, w] : kept[sym->repOf[ia]])
            {
                const rvec3_t uu=W*u;
                out.Append(R[ia]+uu, w, uu);
            }
            continue;
        }
        qcMesh::Mesh am=qcMesh::ProductMesh(rad,ang);
        am.ShiftOrigin(R[ia]);
        const rvec3vec_t& pts=am.Points();
        const rvec_t&     wts=am.Weights();
        const size_t      nq =am.size();
        rvec_t            P(nq, 0.0);
        std::vector<char> keep(nq, 0);
        // One partition per (RadialSphere, stabilizer orbit), copied to the orbit (the periodic build's twin; qchem::StabilizerOrbitReps).
        const std::vector<size_t> rep=SiteDirectionReps(ang.Dirs(), sym ? &sym->stab[ia] : nullptr);
        for (size_t q : OrbitRepresentativePoints(rep, rad.size()))
        {
            // The symmetric build drops ZERO-WEIGHT points: a radial node at r = 0 stacks one per direction on the nucleus, and coincident
            // points make the orbit fold ambiguous (one point would join two orbits).  They integrate nothing, so nothing else changes.
            if (sym && wts[q]==0.0) continue;
            // ONE home for the partition weight: the force's grid response differentiates exactly this (qchem.Mesh.BeckePartition)
            P[q]= natom==1 ? 1.0 : part->Weight(R, ia, pts[q]);
            keep[q]= P[q]>=kNegligiblePartitionWeight;
        }
        CopyFromOrbitRepresentatives(rep, rad.size(), P, keep);
        for (size_t q=0; q<nq; q++)
        {
            if (!keep[q]) continue;
            const rvec3_t& r=pts[q];
            out.Append(r, wts[q]*P[q], r-R[ia]);   // the owner offset: the point rides its atom (the weight response)
            if (sym) kept[ia].push_back({r-R[ia], wts[q]*P[q]});
        }
    }
    qcMesh::Mesh mesh=out.take();
    mesh.InstallWeightResponse(std::make_shared<MolecularBeckeResponse>(R, part));   // its weights' derivative (the XC grid response)
    mesh.InstallForces(forced);
    ReportMolecularMesh(natom, mp, part.get(), ang.size(), rad.size()*ang.size()*natom, mesh.size());
    return mesh;
}

// ---- The atom-centred overloads -----------------------------------------------------------------------------------------------------
// Every atom-centred mesh passes through the factory, so the per-site block contract is checked on EVERY one of them (the plan's §7
// gain): until step 2 RequireSiteBlocks ran on the two periodic Becke paths only, and a molecule or atom mesh that lost
// MeshBuilder::BeginSite would have silently disabled the site-moment instrument.  O(sites); a throw that survives NDEBUG.
qcMesh::Mesh MakeMesh(const Atom& atom, const qcMesh::MeshParams& mp)
{
    qcMesh::Mesh m=AtomCentredMesh(atom, mp);
    RequireSiteBlocks(m, "MakeMesh(Atom)");
    return m;
}

qcMesh::Mesh MakeMesh(const Molecule& mol, const qcMesh::MeshParams& mp)
{
    qcMesh::Mesh m=AtomCentredMesh(mol, mp);
    RequireSiteBlocks(m, "MakeMesh(Molecule)");
    return m;
}

// ------------------------------------------------------------------ the symmetric overload's hooks (StructureMeshMaker<S>)

// The orbit fold, moved from CrystalImposition::MakeXCMesh (controller + user rulings 2026-11-22): the geometry it needs -- the cell
// matrix, the flip-fixed test's fractional coordinates -- is the cell's, so it is the maker's, never the source's.
static qcMesh::FoldedMesh FoldOrbits(const UnitCell& cell, qcMesh::Mesh mesh, const std::vector<Symmetry::SymOp>& ops)
{
    const double tol = qchem::kMeshMatchTol;   // the ONE mesh-point coincidence tolerance (R2.12)
    const Matrix3D<double>& A = cell.GetCellMatrix();
    // ★ 1.1(b): the XC quadrature build is 23.75 s/call EXCLUSIVE of the mesh build and the Φ tables, and it is the largest
    // non-threading block in a GPW run.  These two buckets are the only candidates left inside it -- both are point-matching
    // passes over ~97k mesh points against 24 ops.
    auto fold = [&]{ qchem::report::Timed timed("setup: XC mesh orbit fold (FoldMesh)");
                     return FoldMesh(mesh, A, ops, tol); }();
    std::cout << "[Becke grid] imposed symmetry (" << ops.size() << " ops): invariant mesh "
              << mesh.size() << " points in " << fold.Reps()
              << " orbits; rho star-averaged each iteration (doc/SymmetryUpgradePlan.md 6a)" << std::endl;
    qchem::report::Set("foldOps", (long)ops.size()); qchem::report::Set("orbits", (long)fold.Reps());   // the same, in the caller's scope
    // The ops' CARTESIAN rotations W_c = A W A^-1 (the ops act on fractional coordinates, r = A f): what the VECTOR star average of a
    // GGA's grad rho rotates with (FoldedMesh::SymmetrizeGradSpin; lane S 2026-12-02).  tau drops out of a gradient.
    const Matrix3D<double> Ainv = Invert(A);
    std::vector<Matrix3D<double>> rotations;
    rotations.reserve(ops.size());
    for (const auto& op : ops) rotations.push_back(A*op.W*Ainv);
    const bool magnetic=std::any_of(ops.begin(), ops.end(), [](const Symmetry::SymOp& op){return op.sigma!=Symmetry::SpinAction::None;});
    if (!magnetic)
        return {std::make_shared<const qcMesh::Mesh>(std::move(mesh)), std::move(fold), {}, {}, std::move(rotations)};

    // The σ tags (parallel to ops -- the fold's edge opIndex indexes them) and the odd-field zero flags: FRACTIONAL mesh
    // coordinates for the torus-metric fixed-point test.
    std::vector<Symmetry::SpinAction> sigmas;
    sigmas.reserve(ops.size());
    for (const auto& op : ops) sigmas.push_back(op.sigma);
    auto flags = [&]{
        qchem::report::Timed timed("setup: XC mesh Shubnikov flip-fixed test");
        std::vector<rvec3_t> frac;
        frac.reserve(mesh.size());
        for (size_t i=0;i<mesh.size();++i) frac.push_back(Ainv*mesh.Points()[i]);
        return Symmetry::Lattice_3D::FlipFixedPointsPeriodic(frac, ops, tol); }();
    size_t nFixed=0; for (char c : flags) if (c) nFixed++;
    std::cout << "[Becke grid] Shubnikov: " << nFixed << " flip-fixed mesh points (m==0 there exactly)"
              << std::endl;
    qchem::report::Set("flipFixedPoints", (long)nFixed);
    return {std::make_shared<const qcMesh::Mesh>(std::move(mesh)), std::move(fold),
            std::move(sigmas), std::move(flags), std::move(rotations)};
}

qcMesh::Mesh MakeMesh(const Atom& atom, const qcMesh::MeshParams& mp, const std::vector<Symmetry::SymOp>& ops, qcMesh::MeshInvariance)   // radial-only: nothing replaced
{
    if (mp.angular!=qcMesh::AngularKind::None)
        throw std::invalid_argument("MakeMesh(Atom, "+std::to_string(ops.size())+" ops): an angular mesh on an atom is not invariant under "
                                    "the atom's rotations (a finite direction set claims a symmetry it does not carry) -- To fix this, please "
                                    "state the radial-only set (mesh angular None), whose angular part is analytic");
    return MakeMesh(atom, mp);
}
qcMesh::FoldedMesh MakeFoldedMesh(const UnitCell& cell, const qcMesh::MeshParams& mp, const std::vector<Symmetry::SymOp>& ops, SiteAngularSetMemo* memo)
{
    return FoldOrbits(cell, MakeMesh(cell, mp, ops, qcMesh::MeshInvariance::ImposedSymmetry, memo), ops);   // folded: the run averages over the orbits
}
qcMesh::FoldedMesh MakeFoldedMesh(const Atom& atom, const qcMesh::MeshParams& mp, const std::vector<Symmetry::SymOp>& ops)
{
    return {std::make_shared<const qcMesh::Mesh>(MakeMesh(atom, mp, ops, qcMesh::MeshInvariance::ImposedSymmetry)), {}};   // one direction per RadialSphere: every orbit is one point
}

// ---- The molecular point-group hooks (OOD-SOLID V-FOLD-NEUTRAL step 1; user ruling 2026-11-23, D1-D3 of lane H's design note) ----------
// A molecule's ops are CARTESIAN with tau = 0 (the SymOp convention for a point group, Symmetry/SymOp.C): they act about the molecule's own
// CENTROID, the unweighted mean of its sites, which the MAKER supplies -- so a source resolved at one geometry never places the ops of
// another (V-MESH-FACTORY's rule: the source gives ops, the maker owns the geometry).  The group handled is of D2H TYPE: every op an
// orthogonal involution diagonal in one common frame (the abelian subgroup the SALC blocking uses, Symmetry::Molecule::BuildAbelianGroup).
// In that frame the one shared Lebedev set is invariant under every such op (a Lebedev rule is octahedrally invariant in its own frame),
// so the mesh is invariant with NO new rule and no site adaptation; a group beyond D2h type (a C3, a C6) is refused by name -- the full
// point group is the follow-up the design note lists, through the site-adapted builder the solid uses.

//! The molecule's ops as they act on Cartesian points: {W | c - W c}, about the centroid \a c.
static std::vector<Symmetry::SymOp> AboutCentre(const std::vector<Symmetry::SymOp>& ops, const rvec3_t& c)
{
    std::vector<Symmetry::SymOp> out;
    out.reserve(ops.size());
    for (const Symmetry::SymOp& op : ops) out.push_back({op.W, c-op.W*c, op.sigma});
    return out;
}

//! THROWS unless every op is a point-group op this build handles: tau = 0, no spin action, W orthogonal.
static void RequirePointGroupOps(const std::vector<Symmetry::SymOp>& ops, const char* who)
{
    for (size_t k=0; k<ops.size(); k++)
    {
        const Symmetry::SymOp& op=ops[k];
        if (norm(op.tau)>0.0)
            throw std::invalid_argument(std::string(who)+"(Molecule): op "+std::to_string(k)+" carries a translation; a point-group op is "
                                        "{W | 0}, acting about the molecule's centroid (Symmetry/SymOp.C)");
        if (op.sigma!=Symmetry::SpinAction::None)
            throw std::invalid_argument(std::string(who)+"(Molecule): op "+std::to_string(k)+" carries a spin action; a molecule's magnetic "
                                        "(Shubnikov) imposition is not built");
        const Matrix3D<double> P=Transpose(op.W)*op.W;
        for (size_t i=1; i<=3; i++)
            for (size_t j=1; j<=3; j++)
                if (std::abs(P(i,j)-(i==j ? 1.0 : 0.0))>1e-10)
                    throw std::invalid_argument(std::string(who)+"(Molecule): op "+std::to_string(k)+" is not orthogonal");
    }
}

//! \brief THE FRAME of a D2h-type op set, from the ops alone (no geometry).  Each op W != E is a symmetric involution, so (I+W)/2 and
//! (I-W)/2 project onto its +1 and -1 eigenspaces; a rank-1 projector names an AXIS (a C2 axis, a mirror normal).  The axes of a D2h-type
//! set are mutually orthogonal; completed to an orthonormal frame (the lab axes taken where they are free), they give the frame every
//! op is diagonal (+-1) in.  The frame may be improper: the Lebedev set is invariant under the frame's reflections too.  The frame keeps the LAB axes wherever the ops allow (each frame axis is matched to the lab
//! axis it lies closest to, sign positive), so a deck that already aligns its molecule with x, y, z gets the identity: the same mesh as
//! the plain build.  Sets \a why (and returns the identity) when an op is not diagonal in the frame: a C3, C4 or C6, outside D2h type.
static Matrix3D<double> D2hFrame(const std::vector<Symmetry::SymOp>& ops, std::string& why)
{
    std::vector<rvec3_t> axes;
    auto addAxis=[&](const rvec3_t& a)
    {
        for (const rvec3_t& b : axes) if (std::abs(a*b)>1.0-1e-8) return;   // the same axis (either sign)
        axes.push_back(a);
    };
    const Matrix3D<double> I(1,0,0, 0,1,0, 0,0,1);
    for (const Symmetry::SymOp& op : ops)
        for (double s : {+1.0, -1.0})
        {
            Matrix3D<double> Pr=I+op.W*s;   // 2x the projector onto the s eigenspace
            const double tr=Pr(1,1)+Pr(2,2)+Pr(3,3);
            if (std::abs(tr-2.0)>1e-8) continue;   // not rank 1 (an involution's projector has trace = rank, here doubled)
            rvec3_t best(0,0,0);
            for (size_t j=1; j<=3; j++)
            {
                const rvec3_t col(Pr(1,j), Pr(2,j), Pr(3,j));
                if (norm(col)>norm(best)) best=col;
            }
            if (norm(best)>1e-8) addAxis(best/norm(best));
        }
    for (size_t i=0; i<axes.size(); i++)
        for (size_t j=i+1; j<axes.size(); j++)
            if (std::abs(axes[i]*axes[j])>1e-8)
            {
                why="two of its symmetry axes are not perpendicular (a C3 or C6 family, outside D2h type)";
                return I;
            }
    if (axes.size()>3) { why="it has more than three symmetry axes (outside D2h type)"; return I; }
    // Complete with the lab axes, least aligned with the span first (Gram-Schmidt).
    const rvec3_t lab[3]={rvec3_t(1,0,0), rvec3_t(0,1,0), rvec3_t(0,0,1)};
    while (axes.size()<3)
    {
        int pick=-1; double least=1e300;
        for (int k=0; k<3; k++)
        {
            double proj=0.0; for (const rvec3_t& a : axes) proj+=(a*lab[k])*(a*lab[k]);
            if (proj<least-1e-12) { least=proj; pick=k; }
        }
        rvec3_t v=lab[pick];
        for (const rvec3_t& a : axes) v-=(a*v)*a;
        axes.push_back(v/norm(v));
    }
    // Match each lab axis to the frame axis closest to it (greedy on |cos|), sign positive: the identity when the deck is aligned.
    Matrix3D<double> F;
    std::vector<bool> used(3, false);
    for (int k=0; k<3; k++)
    {
        int best=-1; double bc=-1.0;
        for (int a=0; a<3; a++) if (!used[a] && std::abs(axes[a]*lab[k])>bc+1e-12) { bc=std::abs(axes[a]*lab[k]); best=a; }
        used[best]=true;
        const rvec3_t v=(axes[best]*lab[k]<0.0) ? -1.0*axes[best] : axes[best];
        F(1,k+1)=v.x; F(2,k+1)=v.y; F(3,k+1)=v.z;
    }
    for (size_t k=0; k<ops.size(); k++)
    {
        const Matrix3D<double> D=Transpose(F)*ops[k].W*F;
        for (size_t i=1; i<=3; i++)
            for (size_t j=1; j<=3; j++)
            {
                const double want = i!=j ? 0.0 : (D(i,i)>0.0 ? 1.0 : -1.0);
                if (std::abs(D(i,j)-want)>1e-8)
                {
                    why="op "+std::to_string(k)+" is not a reflection of the frame axes (outside D2h type: a C3, C4 or C6)";
                    return I;
                }
            }
    }
    return F;
}

//! The nearest point of \a pts within \a tol of \a r, or -1: \c Symmetry::Lattice_3D::PointIndex (a sparse bucket grid; the fold's matcher)
//! on a copy of the points.  It was a sorted-by-x window search, which scans the whole slab |x - x_r| <= tol: an invariant mesh's mirror
//! planes put thousands of points at one x (SF₆: as slow as the fold itself, on every mesh-pilot round).
class EuclideanIndex
{
public:
    EuclideanIndex(const rvec3vec_t& pts, double tol) : itsPts(Copy(pts)), itsIndex(itsPts, tol) {}
    long Find(const rvec3_t& r) const {return itsIndex.Find(r);}
private:
    //! An element loop: a Blaze iterator has no op== std's range constructor can see (CLAUDE.md, the Blaze exceptions).
    static std::vector<rvec3_t> Copy(const rvec3vec_t& pts) {std::vector<rvec3_t> v(pts.size()); for (size_t i=0;i<pts.size();i++) v[i]=pts[i]; return v;}
    std::vector<rvec3_t>                  itsPts;   //!< declared before the index, which holds it by reference
    Symmetry::Lattice_3D::PointIndex      itsIndex;
};

//! The sites of a structure, as the polish and the geometry checks read them.
struct SitePoints
{
    std::vector<rvec3_t> R;
    std::vector<int>     Z;
    rvec3_t              c=rvec3_t(0,0,0);   //!< the unweighted centroid: the point the ops act about
};
static SitePoints SitesOf(const Structure& s)
{
    SitePoints p;
    s.ForEachSite([&p](int Z, const rvec3_t& r, bool){ p.R.push_back(r); p.Z.push_back(Z); });
    for (const rvec3_t& r : p.R) p.c+=r;
    if (!p.R.empty()) p.c=p.c/double(p.R.size());
    return p;
}

//! The nearest site of species \a Z to \a r (no tolerance: the caller judges the distance).
static size_t NearestSite(const SitePoints& p, int Z, const rvec3_t& r)
{
    size_t best=0; double bd=1e300;
    for (size_t j=0; j<p.R.size(); j++)
        if (p.Z[j]==Z && norm(p.R[j]-r)<bd) { bd=norm(p.R[j]-r); best=j; }
    return best;
}

//! \brief The D2h-type ops POLISHED against the geometry: the same group, exact to roundoff for a geometry that carries it to roundoff.
//! The ops a source hands over are DETECTED: built from axes found to the detection tolerance, so on a deck turned off the lab axes they
//! are exact only to that axis search, and a mesh carried by them would inherit its error as an orientation dependence.  So the maker
//! re-derives each frame axis from the ATOMS (the geometry it owns, V-MESH-FACTORY's rule), through an
//! op that has that axis as its one-dimensional eigenspace (eigenvalue s: a C2 axis, s = +1; a mirror normal, s = -1).  With x = R_i - c
//! and y = W x its image site's offset, x + s y = 2 (x.v) v exactly: the axis is the largest such vector.  When every such vector
//! vanishes (all atoms in the plane perpendicular to v) the axis is that plane's normal, the largest cross product of two offsets; when
//! that vanishes too (a linear molecule's free axes) nothing fixes it, and the detected axis is kept.  The axes are re-orthonormalized
//! (the fixed ones first), and the ops rebuilt as W = F D F^T from the frame's sign matrices D.  Pure: ops in, ops out, no tolerance.
static std::vector<Symmetry::SymOp> PolishedOps(const SitePoints& p, const std::vector<Symmetry::SymOp>& ops, const Matrix3D<double>& F)
{
    std::vector<Matrix3D<double>> D(ops.size());
    for (size_t k=0; k<ops.size(); k++)
    {
        const Matrix3D<double> M=Transpose(F)*ops[k].W*F;
        D[k]=Matrix3D<double>(M(1,1)>0 ? 1 : -1,0,0, 0,M(2,2)>0 ? 1 : -1,0, 0,0,M(3,3)>0 ? 1 : -1);
    }
    rvec3_t axis[3];
    bool    fixed[3]={false, false, false};
    double  scale=0.0;
    for (const rvec3_t& r : p.R) scale=std::max(scale, norm(r-p.c));
    const double zero=1e-6*std::max(scale, 1.0);   // "vanishes": far below any bond, far above roundoff
    for (int j=0; j<3; j++)
    {
        const rvec3_t approx(F(1,j+1), F(2,j+1), F(3,j+1));
        axis[j]=approx;
        for (size_t k=0; k<ops.size() && !fixed[j]; k++)
        {
            const double s=D[k](j+1,j+1);
            if (D[k]((j+1)%3+1,(j+1)%3+1)!=-s || D[k]((j+2)%3+1,(j+2)%3+1)!=-s) continue;   // axis j is not this op's 1-D eigenspace
            rvec3_t best(0,0,0);
            for (size_t i=0; i<p.R.size(); i++)
            {
                const rvec3_t x=p.R[i]-p.c;
                const rvec3_t y=p.R[NearestSite(p, p.Z[i], ops[k].W*x+p.c)]-p.c;
                const rvec3_t v=x+s*y;
                if (norm(v)>norm(best)) best=v;
            }
            if (norm(best)<=zero)   // every atom in the plane perpendicular to the axis: its normal
                for (size_t a=0; a<p.R.size(); a++)
                    for (size_t b=a+1; b<p.R.size(); b++)
                    {
                        const rvec3_t v=Cross(p.R[a]-p.c, p.R[b]-p.c);
                        if (norm(v)>norm(best)) best=v;
                    }
            if (norm(best)>zero*zero) { axis[j]=(best*approx<0.0 ? -1.0 : 1.0)*best/norm(best); fixed[j]=true; }
        }
    }
    // Gram-Schmidt, the atom-fixed axes first (they are orthogonal to roundoff already; this only removes the roundoff).
    int order[3], n=0;
    for (int j=0; j<3; j++) if ( fixed[j]) order[n++]=j;
    for (int j=0; j<3; j++) if (!fixed[j]) order[n++]=j;
    for (int a=0; a<3; a++)
    {
        rvec3_t v=axis[order[a]];
        for (int b=0; b<a; b++) v-=(axis[order[b]]*v)*axis[order[b]];
        axis[order[a]]=v/norm(v);
    }
    Matrix3D<double> P;
    for (int j=0; j<3; j++) { P(1,j+1)=axis[j].x; P(2,j+1)=axis[j].y; P(3,j+1)=axis[j].z; }
    std::vector<Symmetry::SymOp> out;
    out.reserve(ops.size());
    for (size_t k=0; k<ops.size(); k++) out.push_back({P*D[k]*Transpose(P), ops[k].tau, ops[k].sigma});
    return out;
}

//! How far the sites are from carrying \a ops about their centroid (bohr): the largest distance from an op's image of a site to the
//! nearest site of its species.
static double GeometryError(const SitePoints& p, const std::vector<Symmetry::SymOp>& ops)
{
    double d=0.0;
    for (const Symmetry::SymOp& op : ops)
        for (size_t i=0; i<p.R.size(); i++)
        {
            const rvec3_t img=op.W*(p.R[i]-p.c)+p.c;
            d=std::max(d, norm(p.R[NearestSite(p, p.Z[i], img)]-img));
        }
    return d;
}

//! The frame of \a ops and the ops polished against \a s; THROWS by name outside D2h type.
static std::pair<Matrix3D<double>, std::vector<Symmetry::SymOp>> FrameAndPolishedOps(const SitePoints& p,
                                                                                     const std::vector<Symmetry::SymOp>& ops, const char* who)
{
    std::string why;
    const Matrix3D<double> F0=D2hFrame(ops, why);
    if (!why.empty())
        throw std::invalid_argument(std::string(who)+"(Molecule, "+std::to_string(ops.size())+" ops): a mesh invariant under this group is not "
                                    "built: "+why+".  The molecular mesh is built for groups of D2h type, the abelian subgroup the SALC blocking "
                                    "uses (OOD-SOLID V-FOLD-NEUTRAL; the full point group is its follow-up)");
    std::vector<Symmetry::SymOp> polished=PolishedOps(p, ops, F0);
    std::string why2;
    const Matrix3D<double> F=D2hFrame(polished, why2);   // the polished axes, matched to the lab axes as before
    assert(why2.empty());
    return {F, std::move(polished)};
}

double PointGroupGeometryError(const Structure& s, const std::vector<Symmetry::SymOp>& ops)
{
    RequirePointGroupOps(ops, "PointGroupGeometryError");
    const SitePoints p=SitesOf(s);
    std::string why;
    (void)D2hFrame(ops, why);
    if (!why.empty()) return std::numeric_limits<double>::infinity();
    return GeometryError(p, FrameAndPolishedOps(p, ops, "PointGroupGeometryError").second);
}

// The invariant molecular mesh, and when \a images is non-null the image table its invariance check searched: images[k*n + i] = the
// point op k (the polished ops about the centroid, in the caller's order) carries point i onto.  The check finds every image or throws,
// so the table is complete.
static qcMesh::Mesh InvariantMolecularMesh(const Molecule& mol, const qcMesh::MeshParams& mp, const std::vector<Symmetry::SymOp>& ops,
                                           std::vector<int>* images)
{
    // The molecular cost census (2026-12-05): a fifth of an H2O LDA pilot run (each candidate rung's mesh), and no bucket named it.
    qchem::report::Timed timed("setup: molecular XC mesh build (invariant points + the image check)");
    assert(!ops.empty());
    RequirePointGroupOps(ops, "MakeMesh");
    Symmetry::Lattice_3D::RequireClosedGroup(ops, "MakeMesh(Molecule, ops)");
    if (mp.angular==qcMesh::AngularKind::None)
        throw std::invalid_argument("MakeMesh(Molecule, ops): the radial-only set exists only on an atom (doc/Pins.md pin 30)");

    const SitePoints sites=SitesOf(mol);
    MolecularOrbitBuild sym;
    auto [frame, polished]=FrameAndPolishedOps(sites, ops, "MakeMesh");
    sym.frame=frame;

    if (mp.angRot!=0.0)
        throw std::invalid_argument("MakeMesh(Molecule, ops): the angular rule is stated ROTATED (angRot "+std::to_string(mp.angRot)+" rad), an "
                                    "orientation of its own that the group's frame would undo -- an invariant mesh is built from an unrotated "
                                    "rule (the molecule's setup keeps a rotated one in the lab frame, policy row MeshSymmetry)");
    // The angular set, oriented, must carry every op (as the frame's sign matrix).  Lebedev always does; a GaussLegendre product set
    // carries a frame reflection only when its azimuthal nodes are symmetric -- REFUSED by name, before any point is built.
    {
        const qcMesh::AngularMesh a=qcMesh::MakeAngular(mp);
        EuclideanIndex index(a.Dirs(), 1e-10);
        for (size_t k=0; k<ops.size(); k++)
        {
            const Matrix3D<double> D=Transpose(sym.frame)*ops[k].W*sym.frame;
            for (size_t i=0; i<a.size(); i++)
            {
                const long j=index.Find(D*a.Dirs()[i]);
                if (j<0 || std::abs(a.W()[size_t(j)]-a.W()[i])>1e-12*std::abs(a.W()[i]))
                    throw std::invalid_argument(std::string("MakeMesh(Molecule, ops): the ")+AngularName(mp.angular)+" angular rule of degree "
                                                +std::to_string(mp.angularDegree)+" ("+std::to_string(a.size())+" directions) does not carry the "
                                                "molecule's point group (op "+std::to_string(k)+": a reflection of the group's frame) -- To fix "
                                                "this, please state a Lebedev rule of degree 9 or more, each of which carries every op of D2h type "
                                                "(the 24- and 30-direction rules, degrees 7 and 8, do not)");
            }
        }
    }

    // The ATOM ORBITS and the edge op onto each member.  The geometry must carry the ops to the mesh match tolerance (a tenth of it, so the
    // carried points stay within it): a deck symmetric only to the detection tolerance (1e-4) cannot have an invariant mesh.
    const size_t natom=mol.GetNumAtoms();
    const std::vector<Symmetry::SymOp> opsC=AboutCentre(polished, sites.c);
    const std::vector<rvec3_t>& Rv=sites.R;
    const std::vector<int>&     Z =sites.Z;
    rvec3vec_t R(natom);
    for (size_t i=0; i<natom; i++) R[i]=Rv[i];
    const double atomTol=kMeshGeometryTol;
    {
        EuclideanIndex index(R, atomTol);
        for (size_t k=0; k<opsC.size(); k++)
            for (size_t i=0; i<natom; i++)
            {
                const long j=index.Find(opsC[k].W*R[i]+opsC[k].tau);
                if (j<0 || Z[size_t(j)]!=Z[i])
                    throw std::invalid_argument("MakeMesh(Molecule, ops): op "+std::to_string(k)+" does not map atom "+std::to_string(i)
                                                +" onto an atom of its element within "+std::to_string(atomTol)+" bohr -- the geometry does "
                                                "not carry this point group to the precision an invariant mesh needs");
            }
    }
    const Symmetry::Lattice_3D::Fold af=Symmetry::Lattice_3D::FoldPoints(Rv, opsC, atomTol);
    sym.repOf.assign(natom, 0);
    sym.edge.assign(natom, Matrix3D<double>(1,0,0, 0,1,0, 0,0,1));
    for (size_t o=0; o<af.Reps(); o++)
        for (auto [mi, oi] : af.members[o])
        {
            if (oi<0) throw std::logic_error("MakeMesh(Molecule, ops): an atom orbit member with no edge op in a closed group");
            sym.repOf[size_t(mi)]=size_t(af.repRaw[o]);
            sym.edge [size_t(mi)]=polished[size_t(oi)].W;
        }
    sym.stab.assign(natom, {});
    for (size_t o=0; o<af.Reps(); o++)   // each representative's stabilizer: the ops (about the centre) that fix it
    {
        const size_t i=size_t(af.repRaw[o]);
        for (const auto& op : opsC) if (norm(op.W*R[i]+op.tau-R[i])<atomTol) sym.stab[i].push_back(op.W);
    }

    qcMesh::Mesh m=AtomCentredMesh(mol, mp, &sym);
    RequireSiteBlocks(m, "MakeMesh(Molecule, ops)");

    // VERIFIED, not assumed: every op maps the mesh onto itself, weight for weight.  The members are carried copies (bit-equal); what this
    // checks is each representative's own stabilizer (an atom on a mirror, at the centre), whose image points carry INDEPENDENTLY computed
    // partition weights.  Those agree to ROUNDOFF, and roundoff here grows with the distance: the Becke cell variable is a difference of two
    // distances to the point over the atoms' separation, so at distance r from the nuclei it carries ~eps r / R_min, and the cell polynomial
    // amplifies that.  Measured: ~3e-14 relative near the nuclei (MolecularPointGroupMesh tests), 9e-9 on water's outermost RadialSphere
    // at r = 1e6 bohr (DZVP_H2O.LDA_eqRotated, 2026-11-23), i.e. ~1.7e-14 per unit of r / R_min.  So the spread is NORMALIZED
    // by max(1, r / R_min) before it is judged: a wrong frame or a mismatched edge op gives O(1) spreads at every r; past 1e-10 normalized
    // it is a broken invariant, not roundoff.  The normalized spread is reported.
    // The spread is that of the PARTITION, |ΔP| = |Δw| / (w_q), not |Δw| / w (lane H 2026-11-24): P ∈ [0,1] is what carries absolute
    // roundoff, and a point deep in another atom's cell has P down to 1e-26, whose RELATIVE roundoff is not bounded by anything.  Measured on
    // SF₆'s pilot-raised meshes (to 726k points): |Δw|/w reached 1.2e-10 normalized at P ~ 1e-15 and threw on a correct mesh; at P ~ 1 it
    // stays at the 1e-16..1e-14 above.  The template weight w_q = w / P, with P recomputed by the build's own qcMesh::BeckePartitionWeight.
    double rMin=std::numeric_limits<double>::infinity();
    for (size_t a=0; a<natom; a++)
        for (size_t b=a+1; b<natom; b++) rMin=std::min(rMin, norm(Rv[a]-Rv[b]));
    if (!std::isfinite(rMin)) rMin=1.0;
    // THE IMAGE IS MATCHED RADIUS-RELATIVE, on a copy of the mesh radially COMPRESSED about the centre: x -> c + x^ g(|x|), g(r) = r up to
    // R_min and R_min (1 + ln(r / R_min)) beyond.  An op about the centre preserves |x|, so it commutes with the compression: the compressed
    // mesh is invariant exactly when the mesh is.  A computed point's roundoff grows like eps |x|, and an absolute match does not survive the
    // outer RadialSpheres: an MHL m 3, nR 300 map puts its last RadialSphere at 5.3e7 bohr, where a GaussLegendre direction's ~1e-16 is 1.05e-8 bohr, so
    // TeF6's (300, GL77) mesh threw "no image" at a 1e-8 bohr match (lane B 2026-12-09).  The compression scales an error at radius r by at
    // most g(r) / r (tangentially; radially by g'(r) = R_min / r <= g(r) / r), i.e. to ~eps R_min (1 + ln(r / R_min)) at any radius, while
    // two DISTINCT points stay apart: by g(r) dTheta >= R_min dTheta in angle, and by R_min dr / r between RadialSpheres (dr / r >= 4m / (nR + 1)
    // for an MHL map: dr / r ~ m dx / (x (1 - x)), dx = 1 / (nR + 1)).  Inside R_min nothing changes.
    const auto compress=[&](const rvec3_t& p)
    {
        const rvec3_t x=p-sites.c;
        const double  r=norm(x);
        return r<=rMin ? p : rvec3_t(sites.c+x*(rMin*(1.0+std::log(r/rMin))/r));
    };
    double spread=0.0;
    {
        rvec3vec_t cpts(m.size());
        for (size_t i=0; i<m.size(); i++) cpts[i]=compress(m.Points()[i]);
        EuclideanIndex index(cpts, kMeshMatchTol);
        const rvec_t& w=m.Weights();
        if (images) images->assign(opsC.size()*m.size(), -1);
        std::vector<size_t> siteOf(m.size(), 0);
        for (size_t a=0; a<m.NSites(); a++) for (size_t i=m.SiteBegin(a); i<m.SiteEnd(a); i++) siteOf[i]=a;
        const std::shared_ptr<const qcMesh::CellPartition> part=qcMesh::MakeCellPartition(mp.partition, mp.beckeOrder, Z);   // the build's
        for (size_t i=0; i<m.size(); i++)
        {
            const double P= w[i]==0.0 ? 0.0 : part->Weight(Rv, siteOf[i], m.Points()[i]);   // once per point
            const double reach=std::max(1.0, norm(m.Points()[i]-sites.c)/rMin);
            for (size_t k=0; k<opsC.size(); k++)
            {
                const long j=index.Find(compress(opsC[k].W*m.Points()[i]+opsC[k].tau));
                if (j<0)
                    throw std::logic_error("MakeMesh(Molecule, ops): the built mesh is not invariant under op "+std::to_string(k)
                                           +": point "+std::to_string(i)+" has no image point");
                if (images) (*images)[k*m.size()+i]=int(j);
                if (P==0.0) continue;
                spread=std::max(spread, std::abs(w[size_t(j)]-w[i])*P/std::abs(w[i])/reach);   // |ΔP| = |Δw| / w_q, w_q = w / P
            }
        }
    }
    if (spread>1e-10)
    {
        std::ostringstream o; o << std::scientific << spread;
        throw std::logic_error("MakeMesh(Molecule, ops): the weights differ across an orbit by "+o.str()+" relative (per unit of r / R_min) "
                               "-- not roundoff");
    }
    qchem::report::Set("orbitWeightSpread", spread);
    {
        std::ostringstream fs;
        fs << std::setprecision(6);
        for (size_t i=1; i<=3; i++) fs << (i>1 ? "; " : "") << sym.frame(i,1) << ' ' << sym.frame(i,2) << ' ' << sym.frame(i,3);
        qchem::report::Set("pointGroupOps", (long)ops.size());
        qchem::report::Set("frame", fs.str());   // rows of the matrix whose columns are the frame axes
    }
    return m;
}

qcMesh::Mesh MakeMesh(const Molecule& mol, const qcMesh::MeshParams& mp, const std::vector<Symmetry::SymOp>& ops, qcMesh::MeshInvariance)   // replaces no recipe: the one Lebedev set is rotated into the frame
{
    return InvariantMolecularMesh(mol, mp, ops, nullptr);
}

qcMesh::FoldedMesh MakeFoldedMesh(const Molecule& mol, const qcMesh::MeshParams& mp, const std::vector<Symmetry::SymOp>& ops)
{
    // ONE image search: the build's invariance check matches every point under every op (it must, to verify the mesh), and the fold
    // partitions those same matches.  FoldPoints would repeat the search (a second index, n x |ops| nearest-point queries): 29% of building
    // SF₆'s pilot-raised 1.0M-point mesh, on every candidate mesh the pilot climbs (lane H 2026-11-25).
    std::vector<int> images;
    qcMesh::Mesh mesh=InvariantMolecularMesh(mol, mp, ops, &images);
    const SitePoints sites=SitesOf(mol);   // the ops the mesh was built under: polished against the same geometry
    const std::vector<Symmetry::SymOp> opsC=AboutCentre(FrameAndPolishedOps(sites, ops, "MakeFoldedMesh").second, sites.c);
    auto fold=[&]{ qchem::report::Timed timed("setup: XC mesh orbit fold (FoldMesh)");
                   return Symmetry::Lattice_3D::FoldByImages(images, mesh.size(), opsC.size()); }();
    // The SITE ACTION: which atom each op carries each atom onto.  The site blocks are the atoms in ForEachSite order (RequireSiteBlocks in
    // MakeMesh), and MakeMesh already refused a geometry an op does not map onto itself, so every image is found.
    qcMesh::FoldedMesh::SiteAction act;
    {
        const size_t natom=sites.R.size();
        if (mesh.NSites()!=natom)
            throw std::logic_error("MakeFoldedMesh(Molecule): the mesh has "+std::to_string(mesh.NSites())+" site blocks for "+std::to_string(natom)
                                   +" atoms -- not a mesh MakeMesh(Molecule, ops) built");
        rvec3vec_t R(natom);
        for (size_t i=0; i<natom; i++) R[i]=sites.R[i];
        EuclideanIndex index(R, kMeshGeometryTol);
        for (const Symmetry::SymOp& op : opsC)
        {
            std::vector<size_t> img(natom);
            for (size_t i=0; i<natom; i++)
            {
                const long j=index.Find(op.W*R[i]+op.tau);
                if (j<0 || sites.Z[size_t(j)]!=sites.Z[i])
                    throw std::logic_error("MakeFoldedMesh(Molecule): an op does not map atom "+std::to_string(i)+" onto an atom of its element, "
                                           "though MakeMesh accepted the geometry");
                img[i]=size_t(j);
            }
            act.W.push_back(op.W);
            act.image.push_back(std::move(img));
        }
    }
    std::cout << "[Becke grid] molecular point group (" << ops.size() << " ops): invariant mesh " << mesh.size() << " points in "
              << fold.Reps() << " orbits; rho star-averaged each iteration" << std::endl;
    qchem::report::Set("foldOps", (long)ops.size()); qchem::report::Set("orbits", (long)fold.Reps());   // the same, in the caller's scope
    return {std::make_shared<const qcMesh::Mesh>(std::move(mesh)), std::move(fold), std::move(act)};
}

// ------------------------------------------------------------------ the site partition (qcMesh::MeshMaker::MakeSitePartition)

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
                                                              const std::vector<Symmetry::SymOp>& ops)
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
    if (ops.empty()) return MakePointwise(R.size(), what.str(), sharesAt);
    // THE ORBIT RULE (lane A 2026-12-19; OpenWork §4 "the uniform route's site partition", lever (1)).  The partition is a function of the
    // geometry only (where the sites are, their species, the lattice), so an op that maps the structure onto itself maps shares onto shares:
    // s_{sigma(A)}(g r) = s_A(r), sigma(A) the site W f_A + tau lands on (modulo the lattice).  A point set the ops map onto itself is then
    // computed one point per orbit.  It runs only when every precondition holds, checked here, never assumed: each op maps every site onto
    // a site of the same species (else the ops are not this structure's symmetry), and maps every point onto a point of the set (a raster
    // under a glide that is not a whole number of voxels does not: diamond's 1/4 on an odd N).  The spin action of a Shubnikov op is
    // irrelevant: a share is geometry, not magnetisation.
    const std::vector<int> Z=SiteNumbers(cell);
    const Matrix3D<double> Ainv=Invert(cell.GetCellMatrix());
    auto orbits=[ops,R,Z,Ainv](const rvec3vec_t& pts) -> SiteOrbitRoute
    {
        const double tol=kMeshMatchTol;
        auto wrap=[](double x){double r=x-std::floor(x); return r<1.0 ? r : 0.0;};
        auto torus=[&](const rvec3_t& a, const rvec3_t& b)
        {
            rvec3_t d=a-b;
            d=rvec3_t(d.x-std::round(d.x), d.y-std::round(d.y), d.z-std::round(d.z));
            return norm(d);
        };
        SiteOrbitPlan plan;
        for (size_t k=0; k<ops.size(); k++)
        {
            std::vector<uint32_t> sigma(R.size());
            for (size_t a=0; a<R.size(); a++)
            {
                const rvec3_t img=ops[k].W*(Ainv*R[a])+ops[k].tau;
                size_t hit=R.size();
                for (size_t b=0; b<R.size(); b++) if (Z[b]==Z[a] && torus(img, Ainv*R[b])<1e-6) {hit=b; break;}
                if (hit==R.size())
                    return {std::nullopt, "op "+std::to_string(k)+" maps site "+std::to_string(a)+" onto no site of its species (the ops are not this structure's)"};
                sigma[a]=uint32_t(hit);
            }
            plan.perm.push_back(std::move(sigma));
        }
        std::vector<rvec3_t> frac(pts.size());
        for (size_t g=0; g<pts.size(); g++) {const rvec3_t f=Ainv*pts[g]; frac[g]=rvec3_t(wrap(f.x), wrap(f.y), wrap(f.z));}
        const std::vector<int> unmapped=Symmetry::Lattice_3D::CountUnmappedPeriodic(frac, ops, tol);
        for (size_t k=0; k<unmapped.size(); k++)
            if (unmapped[k]>0)
            {   // name the op's glide and, on a cubic N^3 raster (the isotropic policy rasters), N and N*tau: what a commensurate N would fix
                std::ostringstream os;
                os<<std::setprecision(6)<<"op "<<k<<" (tau "<<ops[k].tau.x<<","<<ops[k].tau.y<<","<<ops[k].tau.z<<") maps "<<unmapped[k]<<" of the "
                  <<pts.size()<<" points off the set";
                const long N=std::lround(std::cbrt(double(pts.size())));
                if (size_t(N*N*N)==pts.size())
                    os<<" (raster N "<<N<<": N*tau = "<<N*ops[k].tau.x<<","<<N*ops[k].tau.y<<","<<N*ops[k].tau.z<<", not whole voxels)";
                return {std::nullopt, os.str()};
            }
        const Symmetry::Lattice_3D::Fold fold=Symmetry::Lattice_3D::FoldPointsPeriodic(frac, ops, tol);
        plan.rep.assign(pts.size(), -1);
        plan.op.assign(pts.size(), -1);
        for (size_t r=0; r<fold.Reps(); r++)
        {
            plan.reps.push_back(fold.repRaw[r]);
            for (auto [m, o] : fold.members[r])
            {
                if (o<0) return {std::nullopt, "an orbit member no single op reaches (the op set is not a closed group)"};
                plan.rep[size_t(m)]=fold.repRaw[r];
                plan.op [size_t(m)]=o;
            }
        }
        for (int o : plan.op) if (o<0) return {std::nullopt, "a point the fold left unassigned"};
        std::sort(plan.reps.begin(), plan.reps.end());
        const std::string why=std::to_string(ops.size())+" ops, "+std::to_string(plan.reps.size())+" orbits";
        return {std::move(plan), why};
    };
    return MakePointwise(R.size(), what.str(), sharesAt, orbits);
}

} // namespace qchem
