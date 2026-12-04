// File: BasisSet/Gaussian/Lattice/Imp/GPW_Evaluator.C  GPW_Evaluator implementation.
module;
#include <cassert>
module qchem.BasisSet.Gaussian.Lattice.GPW_Evaluator;
import std.compat;
import qchem.BasisSet.AoShellSource;  // the shell table: each centre's own most diffuse exponent (D12)
import qchem.Diagnostics;                     // the ONE diagnostics registry (D-ENV)
import qchem.Blaze;       // rvec_t, rmat_t, rsmat_t, blazem::zeroH<dcmplx>
import qchem.Vector3D;    // vec3_t + rvec3_t / rvec3vec_t arithmetic (r - R, componentwise add)
import qchem.Mesh.Quadrature; // qcMesh::MatrixOverlap / Overlap (the real-space PP quadrature primitives)
import qchem.Mesh.XCPolicy;   // qcMesh::RequiredUniformCutoff (the KB mesh fallback's floor, V2.5)
import qchem.ScalarFunction;  // ScalarFunction<double> (the V_loc / beta*Ylm fields handed to the quadrature)
import qchem.Math.SolidHarmonics;   // RealYlm, YlmCartesian, MultiplyR2 (the analytic KB polynomials)
import qchem.Math.Angular;    // Monomial/CartTerm/SphericalShell (the analytic KB Cartesian expansion)
import qchem.Structure;       // Structure / Atom (the PP centres + Z)
import qchem.UnitCell;        // UnitCell (the direct cell for CollocateDensity / IntegratePotential grid<->cell)
import qchem.Reporting;       // the run report -- EmitGridsReport builds the `grids` section
import qchem.Symmetry.Lattice_3D.BlochOperationRep;  // BlochPhase (exact ±1 at TRIM)
import qchem.LatticePoints;   // LatticePointsInSphere (V-STRUCTURE-ISP F2: images off the cell)
import qchem.BasisSet.GMap;   // EvaluateSymmetricGMap

namespace qchem::BasisSet::Gaussian
{
using Math::RealYlm;
using Math::YlmCartesian;
using Math::MultiplyR2;

namespace
{
// TRIM is not re-derived here from the float k: the ctor's kIsReal FACT (itsTRIM) comes from the Bloch irrep's
// Symmetry::IsReal() -- exact integer arithmetic on the BZ grid (doc/RealComplexPlan.md Step 1).  The phase itself is
// Symmetry::Lattice_3D::BlochPhase, exact ±1 there (V-SYM-TRIM-PHASE: one definition, shared with the op rep).
using Symmetry::Lattice_3D::BlochPhase;
using FoldTerms=std::vector<std::pair<const chmat_t*, const PairProjection<dcmplx>*>>;   // the k-fold's terms: (D, its block's projection)

// Build a lattice-translation set {R} (Cartesian, origin first) and its matching Bloch phases {e^{ik.R}} for
// a cutoff radius -- the {R}+{phase} weighted point set (future: one qcMesh cMesh).  phase = exp(2 pi i k.n)
// with n the integer cell index (convention-safe).  Rcut<=0 -> the home cell only (origin, phase 1).
void BuildImages(const UnitCell& cell, double Rcut, const rvec3_t& kFrac, bool trim,
                 std::vector<rvec3_t>& R, cvec_t& phase)
{
    blazem::VecBuilder<dcmplx> ph;
    if (Rcut>0.0)
        for (const auto& n : LatticePointsInSphere(cell, Rcut))
        {
            R.push_back(cell.ToCartesian(rvec3_t(double(n.x),double(n.y),double(n.z))));
            ph.Append(BlochPhase(kFrac,n,trim));                      // e^{ik.R} = e^{2 pi i k_frac . n}
        }
    else
    {
        R.push_back(rvec3_t(0,0,0));
        ph.Append(dcmplx(1.0,0.0));
    }
    phase=ph.take();
    assert(!R.empty() && R.size()==phase.size());
}

// The local-PP sweeps' ABSOLUTE pair->level rule kappa (Ha per unit pair exponent; doc/GPWPlan.md 0e-PP
// step (a)): req = kappa*(alpha_i+alpha_j) bounds every pair's spectral tail by e^{-kappa/2} independent
// of the field's sharpness.  Default 30 Ha (e^{-15} -- CP2K's REL_CUTOFF 60 Ry); GPW_LOCALPP_RELCUTOFF
// overrides it for the self-convergence verification (kappa=60 must match to tolerance).  Read per call
// (not a static) so a test can A/B via setenv.
// (itsTol.localPPRelCutoff was a free function reading the env; it is GPWTolerances::localPPRelCutoff, a member now.)

// --- Real-space pseudopotential fields, replicated from the molecular PP_Local/PP_NonLocal terms (which live
//     Hamiltonian-side and so are out of reach from a basis library).  They are pure functions of the qcPseudo-
//     potential models + geometry, so the clean long-term home is qcPseudopotential (below both libraries);
//     the DRY-move is a deferred cleanup (see doc/GPWPlan.md).  Kept bit-identical to the term versions so a
//     Gaussian-in-a-box GPW PP matrix equals the finite molecular PP matrix. --------------------------------

// One KB channel as a scalar field: beta_p(|r-R|) * Y_lm((r-R)^).  beta_p(0)=0 for l>=1 so the r=R angular
// singularity is harmless; guard the unit-vector division.
class BetaYlmField : public ScalarFunction<double>
{
    rvec3_t R; const SpeciesProjectorSet_R& v; int Z; size_t p; int l, m;
public:
    BetaYlmField(const rvec3_t& R_, const SpeciesProjectorSet_R& v_, int Z_, size_t p_, int l_, int m_)
        : R(R_), v(v_), Z(Z_), p(p_), l(l_), m(m_) {}
    double operator()(const rvec3_t& r) const override
    {
        rvec3_t d=r-R; double rr=norm(d);
        if (rr<1e-12) return l==0 ? v.RadialR(Z,p,0.0)*RealYlm(0,0,0,0,0) : 0.0;
        return v.RadialR(Z,p,rr) * RealYlm(l,m, d.x/rr, d.y/rr, d.z/rr);
    }
    //! No gradient: the projection samples values only.  It returned a silent 0 until the hand-gradient audit (2026-11-09).
    rvec3_t Gradient(const rvec3_t&) const override {throw std::logic_error("BetaYlmField::Gradient: the sampled KB projector has no gradient (the projection samples values only)");}
};

// The radius beyond which the KB projector beta_p(r) is negligible (< 1e-10 of its peak).  beta_p is a GTH
// polynomial x Gaussian, compactly supported in practice; used to SCREEN the (image, mesh-point) projection
// loop in MakeSeparablePP.  Cheap (~1000 BetaR evals, once per projector).  1e-10 is far below any GPW anchor
// tolerance, so screening is numerically exact.
double BetaSupportRadius(const SpeciesProjectorSet_R& sep, int Z, size_t p)
{
    const double h=0.02, rmax=25.0, tol=1e-10;
    double peak=0.0;
    for (double r=0.0; r<=rmax; r+=h) peak=std::max(peak, std::fabs(sep.RadialR(Z,p,r)));
    double rsup=0.0;
    for (double r=0.0; r<=rmax; r+=h) if (std::fabs(sep.RadialR(Z,p,r))>tol*peak) rsup=r;
    return rsup+2.0*h;   // a small margin past the last significant radius
}

} //anon

GPW_Evaluator::GPW_Evaluator(std::shared_ptr<const BasisSet::Real_BS> mol, const UnitCell& cell,
                             std::shared_ptr<const qcMesh::MeshMaker> meshMaker, std::shared_ptr<const GpwRasterLadder> ladder, const rvec3_t& kFrac, bool kIsReal, bool homeCellOnly,
                             std::shared_ptr<const Symmetry::StarGroup> group, const GPWTolerances& tol,
                             std::shared_ptr<const Gaussian::LatticeScreener> screener,
                             std::shared_ptr<const Gaussian::StreamFold> streamFold)
    : itsGroup(group ? std::move(group) : std::make_shared<const Symmetry::StarGroup>())
    , itsMol(std::move(mol))
    , itsHomeOnly(homeCellOnly)
    , itsk(kFrac)
    , itsTRIM(kIsReal)
    , itsCell(cell)
    , itsTol(tol)
    , itsMeshMaker(std::move(meshMaker))
    , itsLadder(std::move(ladder))
{
    if (!itsMeshMaker) throw std::invalid_argument("GPW_Evaluator: no mesh maker (the cell's StructureMeshMaker<UnitCell>, V-MESH-FACTORY §4.4)");
    if (!itsLadder) throw std::invalid_argument("GPW_Evaluator: no raster ladder (build one with MakeRasterLadder)");
    if (!(itsLadder->Inputs().tol==itsTol))
        throw std::invalid_argument("GPW_Evaluator: the raster ladder was built with tolerances "+itsLadder->Inputs().tol.Describe()
                                    +" but the block runs with "+itsTol.Describe());
    // The single orbital block of the (raw, no-SALC) molecular Gaussian basis.
    const BasisSet::Real_OIBS* only=nullptr;
    for (auto ibs : itsMol->Iterate<BasisSet::Real_OIBS>()) { assert(!only); only=ibs; }
    if (!only) throw std::runtime_error("GPW_Evaluator: no orbital block in the molecular basis");
    itsOrb=only;
    itsN  =itsOrb->GetNumFunctions();

    // THE COLLOCATION TOLERANCE POLICY (doc/OldPlans/ScreeningPlan.md §7), chosen by the run's setup and injected (V-SCREENER-ON-BASIS).
    // It must sit at the molecular side's own collocation floor, which is also what the box task list is enumerated at -- both walks
    // assert the two agree, because a screener below the floor would want boxes the list never built.  A mismatch is a wiring error.
    if (!screener) throw std::invalid_argument("GPW_Evaluator: no collocation screener (the setup builds one; MakeLatticeScreener)");
    if (screener->Floor()!=itsTol.densityEps)
        throw std::invalid_argument("GPW_Evaluator: the collocation screener's floor "+std::to_string(screener->Floor())
                                    +" is not the block's densityEps "+std::to_string(itsTol.densityEps));
    itsScreener = std::move(screener);
    itsFold     = std::move(streamFold);   // the T3 stream fold this block collocates under (null = a free run; V-SYMOPS-ON-BASIS)

    // Its periodic-1E capability, reached by an abstract->abstract cross-cast (a molecular Gaussian basis
    // realises Gaussian::LatticeSum1E; anything else is a usage error).
    itsLat=dynamic_cast<const Gaussian::Periodic_Gaussian_IBS*>(itsOrb);
    if (!itsLat) throw std::runtime_error(
        "GPW_Evaluator: the orbital basis is not a molecular Gaussian basis (no Gaussian::LatticeSum1E)");
    // D-ENV-TOL option A (2026-10-31): the basis was BUILT with its pair-loop tolerances (GaussianBasisRecipe::Make binds the run's);
    // this evaluator only CHECKS them.  A pre-built basis carries the defaults, so a run asking for others must build it from a recipe.
    {
        const GPWTolerances& b=itsLat->Tolerances();
        if (b.screenEps!=itsTol.screenEps || b.fieldSharp!=itsTol.fieldSharp || b.relCutoff!=itsTol.relCutoff || b.densityEps!=itsTol.densityEps
         || b.relCutoffSafety!=itsTol.relCutoffSafety || b.pairRoutingEps!=itsTol.pairRoutingEps)
            throw std::invalid_argument("GPW_Evaluator: the molecular basis was built with pair-loop tolerances "+b.Describe()+" but the run asks "
                                        +itsTol.Describe()+" -- build the basis through a GaussianBasisRecipe (it binds the run's), not pre-built");
    }

    // THERE IS NO CUT IN r SPACE -- Gibbs ringing is like a wrecking ball (user pin; doc/Pins.md pin 1): every lattice sum is an eps-CONVERGED SERIES enumerated
    // INSIDE the molecular seam per shell pair (1E matrices, analytic KB, collocation) -- no radius
    // parameter exists.  The ONE remaining explicit image list is the INTERNAL Bloch-orbital set for
    // Eval/EvalGradient + the mesh-path KB quadrature, DERIVED from the same eps-screen: a single orbital
    // reaches sqrt(-ln eps/alpha_min) and its centre sits within a cell span of any evaluation point, so
    // reach + span covers every image the screen keeps (screening then prunes it sparse per point).  The
    // home-only MODE (the finite-molecule configuration) keeps just the origin.
    // (The env override GPW_RASTER_POLICY=ball that used to flip itsRaster here was a second, silent twin of the
    // typed raster option (GPWParams::raster / SolidCalcOptions::raster) and could disagree with it on the banner;
    // removed, D-ENV.  State the policy in the options.)

    // HartreeOnly routing beta: the LADDER's (it sizes the levels by it); GPWTolerances::relFieldSharp, 0 by default since the absolute
    // pair bound (PairRoutingEcut) explained the July 2026 beta = 0 divergence -- the record is at relFieldSharp.
    itsRelFieldSharp=itsLadder->RelFieldSharp();
    itsMaxReach=std::sqrt(-std::log(1e-10)/itsLat->MinExponent());
    itsCellCtr =cell.ToCartesian(rvec3_t(0.5,0.5,0.5));
    itsCellRad =0.0;
    for (int cx=0;cx<=1;cx++) for (int cy=0;cy<=1;cy++) for (int cz=0;cz<=1;cz++)
    {
        rvec3_t corner=cell.ToCartesian(rvec3_t(double(cx),double(cy),double(cz)));
        itsCellRad=std::max(itsCellRad, norm(corner-itsCellCtr));
    }
    // D12 (anchor batch, 2026-10-21; pin 1): the PER-CENTRE eps reach, from each centre's OWN most diffuse exponent -- it
    // used to be ONE global reach from the basis' most diffuse exponent, charged to every function, plus a cell-shape
    // formula for the image list that had already under-enumerated once (the oblique MnO cell) and was patched with a
    // max() of two formulas.  Now the list is exactly the R that the per-centre keep test (ImageReaches) can accept for r
    // in the cell: |R| <= cellRad + max_A(|A-ctr| + reach(A)) by the triangle inequality.
    {
        const auto* src=dynamic_cast<const BasisSet::AoShellSource*>(itsOrb);   // abstract -> abstract
        if (src)
            for (const auto& sh : src->GetAoShells())
            {
                double amin=1e300; for (double a : sh.exponents) amin=std::min(amin,a);
                const double reach=std::sqrt(-std::log(1e-10)/amin);
                size_t c=0; while (c<itsCentre.size() && norm(itsCentre[c]-sh.center)>1e-10) c++;
                if (c==itsCentre.size()) { itsCentre.push_back(sh.center); itsCentreReach.push_back(reach); }
                else itsCentreReach[c]=std::max(itsCentreReach[c], reach);
            }
        else                                         // no shell table: every atom at the global reach (the old screen)
            for (const Site& a : cell.Sites()) { itsCentre.push_back(a.R); itsCentreReach.push_back(itsMaxReach); }
    }
    double imageBound=0.0;
    for (size_t c=0;c<itsCentre.size();c++) imageBound=std::max(imageBound, norm(itsCentre[c]-itsCellCtr)+itsCentreReach[c]);
    BuildImages(cell, itsHomeOnly ? 0.0 : itsCellRad+imageBound, itsk, itsTRIM, itsRc, itsPhaseC);

    // The DFT tier's density/collocation grid: GPW's ONLY grid -- the LADDER's (built once per geometry point from k-independent
    // inputs and shared by every block; its densityEcut auto/off/explicit rule and the under-resolution warning live there).
    itsFFT_R_G_Grids=itsLadder->DensityGrid();
    // THE REPLAY MEMOS' DEPTH, filed by their owner as it is built (user ruling 2026-12-04 on GPW_COLLOC_MEMO: "(a) Keep, report it"):
    // a per-process resource, so one value; the memos file the BYTES they hold as they fill (`*MemoBytes`, from their Store).  Here,
    // in the serial block build, one level into the caller's scope; a second block files the same value, so the console shows it once.
    qchem::report::Scope here("cache");
    qchem::report::Set("memoDepth", (long)CollocMemo::Depth());
}

// Out of line (the class is polymorphic and the dtor is the key function).  It used to hand this block's
// ladder-shaped collocation STREAMS back to a global point budget (doc/GPWPlan.md 0.5(b)); the value cache
// is gone (doc/CollocationRewritePlan.md step 7) and its replacement -- the (shell pair, offset) task list --
// is a few hundred kB of pure geometry with nothing to refund, so there is nothing left to release.
GPW_Evaluator::~GPW_Evaluator() = default;

// The Bloch phase closure the analytic kernels call back per screened cross-cell offset: e^{2 pi i k_frac.n}
// (n the INTEGER cell index -- convention-safe, same convention as BuildImages).  Gamma: the constant 1.
Gaussian::LatticeSum1E::cellphase_t GPW_Evaluator::CellPhase() const
{
    const rvec3_t k=itsk;
    const bool trim=itsTRIM;                         // the irrep's exact fact; phases exactly +/-1 there (BlochPhase)
    return [k,trim](const ivec3_t& n)->dcmplx { return BlochPhase(k,n,trim); };
}

// The matrix-free density->rho-tilde map (the PairProjection<dcmplx>::apply realization -- the CP2K analytic
// collocation, doc/GPWPlan.md S0).  The density is collocated ANALYTICALLY per (pair, screened cross-cell
// offset) on compact exp-tail boxes, modulo-wrapped, each pair on the coarsest REL_CUTOFF level resolving its
// product exponent (LatticeSum1E::CollocateDensity); each level is FFT'd and rho-tilde is combined NESTED in
// G-space (a coarse level contributes over its own {G} -- beyond it the pair's spectrum is below tolerance by
// construction).  rho-tilde(G)=FFT[rho]/Npts (the grid quadrature's 1/Omega and Omega/Npts cancel).  No kernel: V_H is the
// Hartree fitter's physics round, never a projection (V-ONE-OF-N 3c retired the Coulomb-baked forward).  The closure
// keeps the level grids + molecular basis alive (captured shared_ptrs) since it lives in the framework-cached
// PairProjection<dcmplx>.
std::function<ΔG_Map(const chmat_t&)> GPW_Evaluator::MakeCollocator(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const
{
    // The ladder derives from the REQUESTED fit grid (not the block's own itsFFT_R_G_Grids); the closure captures it.
    RasterLevels lad=itsLadder->MakeLevels(grid);   // the fit grid's ladder: the ladder's rule over a different reference
    auto levels=std::move(lad.levels);
    auto N_L=std::move(lad.N);
    auto ecut_L=std::move(lad.ecut);
    const UnitCell A = itsCell;                             // the direct cell (stored; see the member note)
    auto mol    = itsMol;                                   // shared_ptr -> keep the molecular basis (lat) alive
    const Gaussian::Periodic_Gaussian_IBS* lat = itsLat;
    auto phase  = CellPhase();
    if (!itsCollocMemo) itsCollocMemo=std::make_shared<CollocMemo>();
    auto memo   = itsCollocMemo;                            // ONE memo across the Coulomb + overlap closures
    auto screen = itsScreener;                              // the tolerance POLICY: immutable, so the cached
                                                            // closure may capture it (doc/OldPlans/ScreeningPlan.md §4)
    return [A,levels,N_L,ecut_L,mol,lat,phase,memo,screen,fold=itsFold,relFS=itsRelFieldSharp](const chmat_t& D) -> ΔG_Map
    {
        // ⚠ CALL CENSUS (2026-08-28).  These four closures are the ONLY consumers of the analytic
        // collocate/integrate pair, so bucketing their bodies gives the ledger a per-SITE call COUNT for
        // free -- and, because the inner CollocateDensity/IntegratePotential buckets are exclusive
        // CHILDREN, the site bucket's own time is exactly the FFT + spectral-transfer work that was
        // previously unattributed.  Two answers from one label; see doc/OpenWork.md's call-census note.
        qchem::report::Timed timer("scf: rho ball closure (FFT + G-combine)");
        // Replay a density this evaluator has ALREADY collocated on this ladder (the sibling tensor's call,
        // or the other spin channel's).  Exact equality or recompute -- see CollocMemo::Lookup.
        std::vector<rvec_t> rho;
        if (!memo->Lookup(D, ecut_L, N_L, rho))
        {
            rho = lat->CollocateDensity(D, phase, A, N_L, ecut_L, *screen, relFS, fold.get());
            memo->Store(D, rho, ecut_L, N_L);
        }
        else { qchem::report::Timed t("scf: rho memo replay (D seen before)"); }
        ΔG_Map out;
        for (size_t l=0; l<levels.size(); l++)
        {
            cvec_t rhoTilde = levels[l]->ForwardFFT(rho[l]);            // this level's rho-tilde(G)
            for (const ivec3_t& dm : levels[l]->Gs())                   // nested combine over the level's own {G}
                out[dm] += levels[l]->GridCoeff(rhoTilde, dm);
        }
        return out;
    };
}
std::array<uint64_t,2> GPW_Evaluator::FoldDomain() const {return {itsOrb->Instance().Serial(), itsLadder->Instance().Serial()};}

// Coulomb 3-centre tensor, ADJOINT ONLY (V-ONE-OF-N 3c): the integrate-back with the Poisson kernel applied, over the REQUESTED
// fit grid.  No forward: a density projects through Overlap3C, and the kernel is the physics round's, never a projection's.
// The no-arg overloads below are the block's-own-grid convenience (Repulsion3CTensor(itsFFT_R_G_Grids)).
PairProjection<dcmplx> GPW_Evaluator::Repulsion3CTensor(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const
{
    PairProjection<dcmplx> g;
    g.volume=grid->Volume();
    // backward: the COULOMB integral <i|1/r|G> = k(G)<i|G|j>, the physics round (doc/Records/VOneOfN_D2Design.md §1a (A))
    g.applyAdjoint=[integ=MakeIntegrator(grid), recip=grid->Recip()](const std::function<dcmplx(const ivec3_t&)>& f) -> chmat_t
        {return integ([&](const ivec3_t& dm){return recip.CoulombKernel(dm)*f(dm);});};
    // ... and its derivative, the same kernel applied (the Hartree force at fixed D, §13.2)
    g.applyAdjointPullback=[pull=MakeIntegratorPullback(grid), recip=grid->Recip()]
        (const std::function<dcmplx(const ivec3_t&)>& f, const chmat_t& D, const Structure* st) -> rvec3vec_t
        {return pull([&](const ivec3_t& dm){return recip.CoulombKernel(dm)*f(dm);}, D, st);};
    // ... and its strain derivative, the kernel HELD (the fit side owns its derivative: PairProjection::applyAdjointVirial)
    g.applyAdjointVirial=[vir=MakeIntegratorVirial(grid), recip=grid->Recip()]
        (const std::function<dcmplx(const ivec3_t&)>& f, const chmat_t& D, const Structure* st) -> rmat3d_t
        {return vir([&](const ivec3_t& dm){return recip.CoulombKernel(dm)*f(dm);}, D, st);};
    // ... and their k-folds (lane A 2026-11-22): the blocks of my fold domain pulled back in one walk, the same kernel applied
    g.foldDomain=FoldDomain();
    g.foldPhase =CellPhase();
    g.applyAdjointPullbackFolded=[pull=MakeIntegratorPullbackFolded(grid), recip=grid->Recip()]
        (const std::function<dcmplx(const ivec3_t&)>& f, const FoldTerms& terms, const Structure* st) -> rvec3vec_t
        {return pull([&](const ivec3_t& dm){return recip.CoulombKernel(dm)*f(dm);}, terms, st);};
    g.applyAdjointVirialFolded=[vir=MakeIntegratorVirialFolded(grid), recip=grid->Recip()]
        (const std::function<dcmplx(const ivec3_t&)>& f, const FoldTerms& terms, const Structure* st) -> rmat3d_t
        {return vir([&](const ivec3_t& dm){return recip.CoulombKernel(dm)*f(dm);}, terms, st);};
    return g;
}
// Overlap 3-centre tensor: the same analytic map, no kernel (the density's own rho-tilde).
PairProjection<dcmplx> GPW_Evaluator::Overlap3CTensor(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const
{
    PairProjection<dcmplx> g;
    g.volume=grid->Volume();
    for (const ivec3_t& dm : grid->Gs()) g.columns.push_back({dm,{}});
    g.apply       =MakeCollocator(grid);                    // forward: D -> rho-tilde
    g.foldDomain  =FoldDomain();                            // ... and the k-fold: blocks of one lattice basis + ladder collocate together
    g.foldPhase   =CellPhase();
    g.applyFolded =MakeFoldedCollocator(grid);
    g.applyAdjoint=MakeIntegrator(grid);                    // backward: v_xc-tilde -> <i|v_xc|j>
    g.applyAdjointPullback=MakeIntegratorPullback(grid);    //           ... its derivative at fixed D (§13.2)
    g.applyAdjointVirial  =MakeIntegratorVirial(grid);      //           ... its strain derivative at fixed D (the orbital side)
    g.applyAdjointPullbackFolded=MakeIntegratorPullbackFolded(grid);   //    ... and their k-folds
    g.applyAdjointVirialFolded  =MakeIntegratorVirialFolded(grid);
    g.applyRaw       =MakeRawCollocator(grid);              // 0.5(f2): D -> rho_DM(r) raw (XC feed)
    g.applyRawFolded =MakeFoldedRawCollocator(grid);        //          ... and its k-fold
    g.applyRawAdjoint=MakeRawIntegrator(grid);              //          v(r) -> <i|v|j> (exact transpose)
    g.applyRawAdjointPullback=MakeRawIntegratorPullback(grid);   //     ... its derivative at fixed v and D (§13.2)
    g.applyRawAdjointVirial  =MakeRawIntegratorVirial(grid);     //     ... its strain derivative (moment + the weight's dilation)
    return g;
}

// The PairProjection<dcmplx> BACKWARD realization (the adjoint of MakeCollocator): a SELF-CONTAINED integrate-back closure over
// the fit \a grid's REL_CUTOFF ladder -- <i|f|j> = analytic per-pair gather of the field f (LatticeSum1E::
// IntegratePotential), the exact adjoint of the collocation on the SAME grid.  So Overlap3C/Repulsion3C(fit)
// carry BOTH directions on the fit grid; the KS matrix is built by ContractAdjoint (doc/GPWPlan §0e step2).
// (OverlapMatrix below is the block's-own-itsFFT_R_G_Grids sibling that MakeLocalPP + the legacy MakeOverlap still use.)
std::function<chmat_t(const std::function<dcmplx(const ivec3_t&)>&)>
GPW_Evaluator::MakeIntegrator(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const
{
    RasterLevels lad=itsLadder->MakeLevels(grid);   // the fit grid's ladder
    auto levels=std::move(lad.levels);
    auto N_L=std::move(lad.N);
    auto ecut_L=std::move(lad.ecut);
    const UnitCell A = itsCell;
    auto mol   = itsMol;                                    // keep the molecular basis (lat) alive in the closure
    const Gaussian::Periodic_Gaussian_IBS* lat = itsLat;
    auto phase = CellPhase();
    if (!itsCollocMemo) itsCollocMemo=std::make_shared<CollocMemo>();
    if (!itsGatherMemo) itsGatherMemo=std::make_shared<GatherMemo>();
    auto memo  = itsCollocMemo;
    auto gmemo = itsGatherMemo;                             // shared D-aware screen (adjoint of the collocation)
    auto screen= itsScreener;                               // the SAME policy the collocation got -- adjointness
                                                            // needs both directions truncating on one rule
    return [A,levels,N_L,ecut_L,mol,lat,phase,memo,gmemo,screen,fold=itsFold,relFS=itsRelFieldSharp](const std::function<dcmplx(const ivec3_t&)>& Vtilde) -> chmat_t
    {
        qchem::report::Timed timer("scf: h ball closure (level restrict + inverse FFT)");
        const size_t K=levels.size();
        std::vector<rvec_t> V_L(K);
        for (size_t L=0;L<K;L++)
        {
            ΔG_Map vmapL;
            {
                qchem::report::Timed t("scf: h ball: sample + restrict to the level's {G}");
                // restrict to level L's {G}.  An end hint: O(1) per insert when the level lists its {G} in the map's order, the
                // ordinary insert otherwise -- the same map either way.
                for (const ivec3_t& dm : levels[L]->Gs()) vmapL.emplace_hint(vmapL.end(), dm, Vtilde(dm));
            }
            qchem::report::Timed t("scf: h ball: level inverse FFT");
            V_L[L]=levels[L]->RhoOnGrid(vmapL);
        }
        // ⛔ THE GATHER IS NO LONGER D-SCREENED (2026-09-04).  Passing the density here was a qchem-only
        // acceleration with three costs and no owner:
        //   1. THE DIAGONAL-SEED DEFECT.  h_ij = <chi_i|V|chi_j> is NOT weighted by D_ij; dropping a term
        //      because D_ij==0 is sound for the ENERGY alone (Tr(D h) is blind to it) but h is DIAGONALIZED
        //      to make the next density, so the truncation is SELF-FULFILLING -- a pair with no density can
        //      never acquire any.  The SAD seed's D is DIAGONAL, so that was EVERY off-diagonal element.
        //   2. IT BROKE ORBIT-INVARIANCE under the stream fold: the reduced arm screens on FoldScreenMax
        //      (the orbit MAX, so members truncate identically) while the full arm used each member's own
        //      |D_ij|.  With no screen at all, every term arrives at the floor and the two arms agree by
        //      construction.
        //   3. IT DEFEATED THE k-INDEPENDENT MEMO.  IntegrateMemo's bypass is `screenD==nullptr`, so a
        //      screened call re-swept real space for EVERY k-block -- and B_ij(n) does not depend on k at
        //      all (the Bloch phase enters only the final contraction).  Measured: 32 of 51 gathers on
        //      Si 2x2x2 were the SAME FIELD, and our per-iteration cost rose 6.9x from Gamma to 8 k where
        //      CP2K's rose 1.03x.
        // ⇒ CP2K does not screen its gather either.  The eps/|c_ij| widening is an ENERGY-accuracy argument
        // for a matrix that has a SECOND consumer, so it never belonged on this side.  The collocation
        // keeps its screen, where the weight really IS the scatter weight.
        const chmat_t* screenD = nullptr;
        chmat_t h;
        if (gmemo->Lookup(V_L, screenD, h)) { qchem::report::Timed t("scf: h memo replay (V+screen seen)"); return h; }
        h = lat->IntegratePotential(V_L, phase, A, N_L, ecut_L, *screen, 0.0, screenD, 0.0, relFS, nullptr, fold.get());   // 0 = the relative rule (adjoint-paired with collocation)
        gmemo->Store(V_L, screenD, h);
        return h;
    };
}
// The derivative of MakeIntegrator's closure at fixed D (§13.2; lane B 2026-11-09): the SAME ladder from the SAME fit grid, the SAME
// spectral restriction of the field to each level, then the gather's pullback on the SAME screener and relative rule.  No memo: a force
// is asked once per geometry.
std::function<rvec3vec_t(const std::function<dcmplx(const ivec3_t&)>&, const chmat_t&, const Structure*)>
GPW_Evaluator::MakeIntegratorPullback(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const
{
    RasterLevels lad=itsLadder->MakeLevels(grid);
    auto levels=std::move(lad.levels);
    auto N_L=std::move(lad.N);
    auto ecut_L=std::move(lad.ecut);
    const UnitCell A = itsCell;
    auto mol   = itsMol;                                    // keep the molecular basis (lat) alive in the closure
    const Gaussian::Periodic_Gaussian_IBS* lat = itsLat;
    auto phase = CellPhase();
    auto screen= itsScreener;
    return [A,levels,N_L,ecut_L,mol,lat,phase,screen,relFS=itsRelFieldSharp]
        (const std::function<dcmplx(const ivec3_t&)>& Vtilde, const chmat_t& D, const Structure* st) -> rvec3vec_t
    {
        const size_t K=levels.size();
        std::vector<rvec_t> V_L(K);
        for (size_t L=0;L<K;L++)
        {
            ΔG_Map vmapL;
            for (const ivec3_t& dm : levels[L]->Gs()) vmapL[dm]=Vtilde(dm);   // restrict to level L's {G}, as MakeIntegrator does
            V_L[L]=levels[L]->RhoOnGrid(vmapL);
        }
        return lat->IntegratePotentialPullback(V_L, D, phase, A, N_L, ecut_L, *screen, relFS, st);
    };
}

std::function<rmat3d_t(const std::function<dcmplx(const ivec3_t&)>&, const chmat_t&, const Structure*)>
GPW_Evaluator::MakeIntegratorVirial(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const
{
    RasterLevels lad=itsLadder->MakeLevels(grid);
    auto levels=std::move(lad.levels);
    auto N_L=std::move(lad.N);
    auto ecut_L=std::move(lad.ecut);
    const UnitCell A = itsCell;
    auto mol   = itsMol;                                    // keep the molecular basis (lat) alive in the closure
    const Gaussian::Periodic_Gaussian_IBS* lat = itsLat;
    auto phase = CellPhase();
    auto screen= itsScreener;
    return [A,levels,N_L,ecut_L,mol,lat,phase,screen,relFS=itsRelFieldSharp]
        (const std::function<dcmplx(const ivec3_t&)>& Vtilde, const chmat_t& D, const Structure*) -> rmat3d_t
    {
        const size_t K=levels.size();
        std::vector<rvec_t> V_L(K);
        for (size_t L=0;L<K;L++)
        {
            ΔG_Map vmapL;
            for (const ivec3_t& dm : levels[L]->Gs()) vmapL[dm]=Vtilde(dm);   // restrict to level L's {G}, as MakeIntegrator does
            V_L[L]=levels[L]->RhoOnGrid(vmapL);
        }
        return lat->IntegratePotentialVirial(V_L, D, phase, A, N_L, ecut_L, *screen, relFS);
    };
}
// The k-folds of the two closures above (lane A 2026-11-22): the SAME restriction of the field, then one jet walk for every block of my
// fold domain, each at its own phase (its projection's foldPhase).
namespace
{
std::vector<rvec_t> RestrictToLevels(const std::vector<std::shared_ptr<const PlaneWave::PW_Grid_Evaluator>>& levels,
                                     const std::function<dcmplx(const ivec3_t&)>& Vtilde)
{
    std::vector<rvec_t> V_L(levels.size());
    for (size_t L=0;L<levels.size();L++)
    {
        ΔG_Map vmapL;
        for (const ivec3_t& dm : levels[L]->Gs()) vmapL.emplace_hint(vmapL.end(), dm, Vtilde(dm));   // as MakeIntegrator restricts
        V_L[L]=levels[L]->RhoOnGrid(vmapL);
    }
    return V_L;
}
}
std::function<rvec3vec_t(const std::function<dcmplx(const ivec3_t&)>&, const FoldTerms&, const Structure*)>
GPW_Evaluator::MakeIntegratorPullbackFolded(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const
{
    RasterLevels lad=itsLadder->MakeLevels(grid);
    return [A=itsCell, levels=std::move(lad.levels), N_L=std::move(lad.N), ecut_L=std::move(lad.ecut), mol=itsMol, lat=itsLat,
            domain=FoldDomain(), screen=itsScreener, relFS=itsRelFieldSharp]
        (const std::function<dcmplx(const ivec3_t&)>& Vtilde, const FoldTerms& terms, const Structure* st) -> rvec3vec_t
    {
        return lat->IntegratePotentialPullbackFolded(RestrictToLevels(levels, Vtilde), PhasedTerms(terms, domain), A, N_L, ecut_L, *screen, relFS, st);
    };
}
std::function<rmat3d_t(const std::function<dcmplx(const ivec3_t&)>&, const FoldTerms&, const Structure*)>
GPW_Evaluator::MakeIntegratorVirialFolded(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const
{
    RasterLevels lad=itsLadder->MakeLevels(grid);
    return [A=itsCell, levels=std::move(lad.levels), N_L=std::move(lad.N), ecut_L=std::move(lad.ecut), mol=itsMol, lat=itsLat,
            domain=FoldDomain(), screen=itsScreener, relFS=itsRelFieldSharp]
        (const std::function<dcmplx(const ivec3_t&)>& Vtilde, const FoldTerms& terms, const Structure*) -> rmat3d_t
    {
        return lat->IntegratePotentialVirialFolded(RestrictToLevels(levels, Vtilde), PhasedTerms(terms, domain), A, N_L, ecut_L, *screen, relFS);
    };
}

// doc/GPWPlan 0.5(f2): spectral transfer between two FFT rasters, in ForwardFFT coefficient layout.
// Copies every mode in the ALIAS-FREE band of BOTH boxes (2|m| < N per axis on each side -- the same strict
// band RhoOnGrid/GridCoeff speak) and drops the rest: source->finer = exact zero-pad upsampling of the
// trigonometric interpolant; source->coarser = band truncation.  The two directions are TRANSPOSES of each
// other, which is what makes the raw-XC H_xc the exact derivative of the raw-XC energy.
static void TransferBand(const cvec_t& src, const ivec3_t& Ns, cvec_t& dst, const ivec3_t& Nd)
{
    const int mx=(Ns.x-1)/2, my=(Ns.y-1)/2, mz=(Ns.z-1)/2;            // strict alias-free band of the source
    const int dx=(Nd.x-1)/2, dy=(Nd.y-1)/2, dz=(Nd.z-1)/2;            //   and of the destination
    auto w=[](int m, int N) { return size_t(((m%N)+N)%N); };
    for (int ix=-std::min(mx,dx); ix<=std::min(mx,dx); ix++)
        for (int iy=-std::min(my,dy); iy<=std::min(my,dy); iy++)
            for (int iz=-std::min(mz,dz); iz<=std::min(mz,dz); iz++)
                dst[(w(ix,Nd.x)*Nd.y+w(iy,Nd.y))*Nd.z+w(iz,Nd.z)] +=
                src[(w(ix,Ns.x)*Ns.y+w(iy,Ns.y))*Ns.z+w(iz,Ns.z)];
}

// --- CollocMemo: the density replay cache (doc/OpenWork.md, the 2026-08-28 call census) ---------------
// ONE copy of the match/store logic.  It used to be written out twice -- once in MakeCollocator, once in
// MakeRawCollocator with the comment "the MakeCollocator memo logic, verbatim" -- and this tree has already
// paid once for a second copy of a screening rule that drifted (the integrate-back Re[D conj(phase)] defect,
// doc/CollocationRewritePlan.md step 7).  Two call sites, one definition.
// THE ONE ENVIRONMENT READ OF THE REPLAY MEMOS' DEPTH, as a const function-local static (CLAUDE.md requires a written justification for a
// static; user ruling 2026-12-04 on GPW_COLLOC_MEMO: "(a) Keep, report it").
//   WHAT IT HOLDS: how many OLDER (D, rho) / (V, h) pairs each replay memo keeps beyond the most recent (default 4; 0 = the old depth-1
//     memo), read from GPW_COLLOC_MEMO once.
//   WHY PER-PROCESS IS RIGHT: it is a RESOURCE knob -- memory against time, and it cannot change a number (every replay is an EXACT-key
//     hit, bit-identical to the work it replaces) -- so it sits with the thread counts in the environment (user rulings 2026-10-03/04,
//     doc/InputDeck.md §2 rule 1; scripts/audit-getenv allows it).  What it costs is not hidden: each GPW block files `cache.memoDepth`
//     as it is built, and every memo files the bytes it holds (`*MemoBytes`).
//   WHY IT IS THREAD-SAFE: a const local static, initialized once under C++11's thread-safe static initialization and never written.
size_t GPW_Evaluator::CollocMemo::Depth()
{
    static const size_t d=[]{ const char* s=std::getenv("GPW_COLLOC_MEMO"); return s ? size_t(std::atoi(s)) : 4u; }();
    return d;
}
namespace {
//! The ladder's rasters, exactly: a level's raster can change without its cutoff (XCRungFeed's C rung), so the key carries both.
bool SameRasters(const std::vector<ivec3_t>& a, const std::vector<ivec3_t>& b)
{
    if (a.size()!=b.size()) return false;
    for (size_t l=0;l<a.size();l++) if (a[l].x!=b[l].x || a[l].y!=b[l].y || a[l].z!=b[l].z) return false;
    return true;
}
//! EXACT equality on the upper triangle -- never a relaxed compare.  A replay must be bit-identical to the
//! collocation it stands in for, or the memo becomes a silent accuracy knob.
//! THE MEMOS' HELD BYTES (D-CACHE-BYTES-MATRIXFREE, lane G 2026-12-04: on MnO k222 they held 88.6 MB of a 435 MB peak and no RAM figure
//! saw them).  A memo grows and turns over during the SCF, so it files the CHANGE of what it holds after each Store under the run report's
//! `cache` (cursor-relative: where the iteration ran), and the record's totals are what it holds.  Counted once, here at its owner.
double HeldBytes(const chmat_t& m) {return double(m.rows())*double(m.columns())*sizeof(dcmplx);}
double HeldBytes(const std::vector<rvec_t>& v) {double b=0.0; for (const auto& x : v) b+=double(x.size())*sizeof(double); return b;}
void FileHeld(double& held, double now, const char* key)
{
    if (now!=held) qchem::report::Accumulate("cache", key, now-held);
    held=now;
}
bool SameDensity(const chmat_t& a, const chmat_t& b)
{
    if (a.rows()!=b.rows()) return false;
    for (size_t i=0;i<a.rows();i++)
        for (size_t j=i;j<a.columns();j++) if (a(i,j)!=b(i,j)) return false;
    return true;
}
} // anon
bool GPW_Evaluator::CollocMemo::Lookup(const chmat_t& d, const std::vector<double>& ec, const std::vector<ivec3_t>& n,
                                       std::vector<rvec_t>& rhoOut)
{
    // The ladder is part of the key: the SAME D on a DIFFERENT ladder has a different rho (the cross-block
    // seed hands one density to two grids), and replaying the wrong grid is the one way this can be wrong.
    if (valid && ecut==ec && SameRasters(N,n) && SameDensity(D,d)) { rhoOut=rho; return true; }
    for (size_t k=0;k<past.size();k++)
        if (past[k].ecut==ec && SameRasters(past[k].N,n) && SameDensity(past[k].D,d))
        {
            Entry hit=std::move(past[k]);                  // PROMOTE: `D` must stay "the most recent"
            past.erase(past.begin()+long(k));
            if (valid) past.insert(past.begin(), Entry{D, rho, ecut, N});
            D=hit.D; rho=hit.rho; ecut=hit.ecut; N=hit.N; valid=true;
            if (past.size()>Depth()) past.resize(Depth());
            rhoOut=rho;
            return true;
        }
    return false;
}
void GPW_Evaluator::CollocMemo::Store(const chmat_t& d, const std::vector<rvec_t>& r,
                                      const std::vector<double>& ec, const std::vector<ivec3_t>& n)
{
    // Dscr = the UNION screen: reset on a new ladder/shape, else WIDEN to cover this channel's active set
    // too (a polarized run collocates D_up then D_dn through the same memo).  Widen-only is a PIN -- see
    // the CollocMemo interface note; an epoch reset was tried and rejected.
    const bool reset = !valid || Dscr.rows()!=d.rows() || ecut!=ec || !SameRasters(N,n);
    if (reset) Dscr=chmat_t(d.rows());
    for (size_t i=0;i<d.rows();i++)
        for (size_t j=i;j<d.columns();j++)
            Dscr(i,j) = reset ? std::abs(dcmplx(d(i,j)))
                              : std::max(std::real(dcmplx(Dscr(i,j))), std::abs(dcmplx(d(i,j))));
    if (valid) past.insert(past.begin(), Entry{D, rho, ecut, N});   // retire the previous most-recent
    if (past.size()>Depth()) past.resize(Depth());
    D=d; rho=r; ecut=ec; N=n; valid=true;
    double now=HeldBytes(D)+HeldBytes(Dscr)+HeldBytes(rho);
    for (const auto& e : past) now+=HeldBytes(e.D)+HeldBytes(e.rho);
    FileHeld(heldBytes, now, "densityMemoBytes");
}

// THE k-FOLD (lane A 2026-11-22): MakeCollocator's / MakeRawCollocator's post-processing over ONE collocation of the summed blocks.  The
// blocks' own phases come from their projections (foldPhase); each must be in MY fold domain, or the box walk would run their D on the
// wrong basis -- a THROW.  The level densities go through MY fold memo, which the ball and raw closures share.
bool GPW_Evaluator::FoldMemo::Lookup(const FoldTerms& terms, const std::vector<double>& ecut, const std::vector<ivec3_t>& N, std::vector<rvec_t>& rhoOut)
{
    for (size_t e=0;e<entries.size();e++)
    {
        const Entry& x=entries[e];
        if (x.ecut!=ecut || !SameRasters(x.N,N) || x.D.size()!=terms.size()) continue;
        bool same=true;
        for (size_t t=0;t<terms.size() && same;t++) same=SameDensity(x.D[t], *terms[t].first);
        if (!same) continue;
        rhoOut=x.rho;
        if (e>0) { Entry hit=std::move(entries[e]); entries.erase(entries.begin()+long(e)); entries.insert(entries.begin(), std::move(hit)); }
        return true;
    }
    return false;
}
void GPW_Evaluator::FoldMemo::Store(const FoldTerms& terms, const std::vector<double>& ecut, const std::vector<ivec3_t>& N, const std::vector<rvec_t>& rho)
{
    Entry x; x.ecut=ecut; x.N=N; x.rho=rho;
    for (const auto& t : terms) x.D.push_back(*t.first);
    entries.insert(entries.begin(), std::move(x));
    if (entries.size()>CollocMemo::Depth()) entries.resize(CollocMemo::Depth());
    double now=0.0;
    for (const auto& e : entries) { now+=HeldBytes(e.rho); for (const auto& d : e.D) now+=HeldBytes(d); }
    FileHeld(heldBytes, now, "foldMemoBytes");
}
std::vector<std::pair<const chmat_t*, const Gaussian::LatticeSum1E::cellphase_t*>>
GPW_Evaluator::PhasedTerms(const FoldTerms& terms, const std::array<uint64_t,2>& domain)
{
    std::vector<std::pair<const chmat_t*, const Gaussian::LatticeSum1E::cellphase_t*>> phased;
    phased.reserve(terms.size());
    for (const auto& [D,b] : terms)
    {
        if (!b || domain[0]==0 || b->foldDomain!=domain || !b->foldPhase)
            throw std::logic_error("GPW_Evaluator: a block outside this fold domain (another lattice basis or ladder) cannot join the fold");
        phased.push_back({D, &b->foldPhase});
    }
    return phased;
}
std::vector<rvec_t> GPW_Evaluator::FoldedLevels(const FoldTerms& terms, const std::array<uint64_t,2>& domain, const Gaussian::Periodic_Gaussian_IBS* lat,
                                                const UnitCell& A, const std::vector<ivec3_t>& N_L, const std::vector<double>& ecut_L,
                                                const Gaussian::LatticeScreener& screen, double relFS, FoldMemo& memo,
                                                const Gaussian::StreamFold* fold)
{
    std::vector<rvec_t> rho;
    if (memo.Lookup(terms, ecut_L, N_L, rho)) { qchem::report::Timed t("scf: rho memo replay (D seen before)"); return rho; }
    rho=lat->CollocateDensityFolded(PhasedTerms(terms, domain), A, N_L, ecut_L, screen, relFS, fold);
    memo.Store(terms, ecut_L, N_L, rho);
    return rho;
}
std::function<ΔG_Map(const FoldTerms&)> GPW_Evaluator::MakeFoldedCollocator(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const
{
    RasterLevels lad=itsLadder->MakeLevels(grid);
    auto levels=std::move(lad.levels);
    auto N_L=std::move(lad.N);
    auto ecut_L=std::move(lad.ecut);
    const UnitCell A = itsCell;
    auto mol    = itsMol;
    const Gaussian::Periodic_Gaussian_IBS* lat = itsLat;
    auto screen = itsScreener;
    if (!itsFoldMemo) itsFoldMemo=std::make_shared<FoldMemo>();
    auto memo   = itsFoldMemo;
    const std::array<uint64_t,2> domain=FoldDomain();
    return [A,levels,N_L,ecut_L,mol,lat,screen,fold=itsFold,memo,domain,relFS=itsRelFieldSharp](const FoldTerms& terms) -> ΔG_Map
    {
        qchem::report::Timed timer("scf: rho ball closure (FFT + G-combine)");
        const std::vector<rvec_t> rho=FoldedLevels(terms, domain, lat, A, N_L, ecut_L, *screen, relFS, *memo, fold.get());
        ΔG_Map out;
        for (size_t l=0; l<levels.size(); l++)
        {
            cvec_t rhoTilde = levels[l]->ForwardFFT(rho[l]);
            for (const ivec3_t& dm : levels[l]->Gs()) out[dm] += levels[l]->GridCoeff(rhoTilde, dm);
        }
        return out;
    };
}
// THE XC FEED (user rulings 2026-11-26: "(a) Real-space fix", then "Auto, with B as the fallback"; lane A).  The raw XC raster is rho[D]
// AT L0's POINTS, exactly: every pair collocated in real space, L0's own kept raw (exact point values), the coarser levels brought up by an
// exact zero-pad of their interpolant (the routing bound certifies them).  The completion RUNG is the exception: band-truncating it DOWN to
// L0 was the O2-box 9e-4 Ha XC error (SolidCalculation::AuditXCSampler).  So the rung's pairs reach L0's points by one of two exact routes
// (GPWTolerances XCRungFeed; the facade's Auto chooses between them on cost):
//  - PairsOnL0 (B): Hartree's collocation is shared for every OTHER level, and the rung's pairs are collocated a second time onto L0's
//    raster (D masked to them by LatticeCollocation::DensityPairLevels -- the collocation's own routing, so the mask and the scatter agree).
//  - RungMultiple (C): the ladder built the rung on an integer multiple m of L0's raster, so L0's points are its stride-m subset and the
//    XC feed READS Hartree's own rung collocation there.  One collocation per iteration.
// Both are rho[D] at L0's points to the collocation floor; the gather (LevelFields) is the EXACT transpose of Assemble in each, so H = dE/dD
// (GPW_XC.RawConsistencyFD).  One struct, used by all five raw closures AND the transition raw raster (its complex Assemble/LevelFields:
// the response kernel must be the derivative of the same XC density, GPW.TransitionPair_B2_ExactAdjointsAndQ0Reduction).
struct GPW_Evaluator::XCFeed
{
    std::vector<std::shared_ptr<const PlaneWave::PW_Grid_Evaluator>> levels;   //!< Hartree's ladder (C: its rung already at m N0)
    std::vector<ivec3_t> N;       //!< Hartree's rasters: the SHARED collocation's (the memo key with ecut)
    std::vector<ivec3_t> NX;      //!< the XC route's rasters: B moves the rung's pairs to L0's raster, else == N
    std::vector<double>  ecut;
    size_t     nBase=0;           //!< levels before the rung; the rung (when present) is level nBase, the last
    bool       rung=false;
    XCRungFeed mode=XCRungFeed::PairsOnL0;
    ivec3_t    m{1,1,1};          //!< C: the rung's raster over L0's, per axis
    size_t     n=0;               //!< B: the basis size the mask reads
    std::vector<char> onRung;     //!< B: [i*n+j] routes to the rung
    bool B() const {return rung && mode==XCRungFeed::PairsOnL0;}
    bool C() const {return rung && mode==XCRungFeed::RungMultiple;}

    //! B: \a D masked to the rung's pairs (the scatter skips a zero pair; the fold's orbits keep exponents, hence levels, so it is fold-safe).
    chmat_t RungPairs(const chmat_t& D) const
    {
        if (D.rows()!=n) throw std::logic_error("GPW XC feed (B): a density of "+std::to_string(D.rows())+" functions on a mask of "+std::to_string(n));
        chmat_t M(n);
        for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) if (onRung[i*n+j]) M(i,j)=D(i,j);
        return M;
    }
    //! B: a transition \a dD (bra x ket, not Hermitian) masked to the rung's pairs -- both triangles, as the mask is.
    mat_t<dcmplx> RungPairs(const mat_t<dcmplx>& dD) const
    {
        if (dD.rows()!=n || dD.columns()!=n)
            throw std::logic_error("GPW XC feed (B): a transition density of "+std::to_string(dD.rows())+" functions on a mask of "+std::to_string(n));
        mat_t<dcmplx> M(n, n, dcmplx(0.0));
        for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) if (onRung[i*n+j]) M(i,j)=dD(i,j);
        return M;
    }
    //! The transition raster (complex: the periodic part of e^{-iq.r} drho), the same assembly as the real \c Assemble.
    cvec_t Assemble(const std::vector<cvec_t>& uH, const std::vector<cvec_t>* uRung) const
    {
        if (uH.size()!=levels.size())
            throw std::logic_error("GPW transition raw feed: the collocation holds "+std::to_string(uH.size())+" levels, the feed's ladder "
                                   +std::to_string(levels.size()));
        const ivec3_t NT=N[0];
        const size_t nT=size_t(NT.x)*NT.y*NT.z;
        cvec_t acc(nT, dcmplx(0.0));
        for (size_t l=1; l<nBase; l++) TransferBand(levels[l]->ForwardFFT(uH[l]), N[l], acc, NT);
        cvec_t out=levels[0]->ComplexBackwardFFT(acc);
        out+=uH[0];
        if (B())
        {
            if (!uRung || uRung->size()!=levels.size() || (*uRung)[nBase].size()!=nT)
                throw std::logic_error("GPW transition raw feed (B): the rung pairs' collocation is not on L0's raster");
            out+=(*uRung)[nBase];
        }
        if (C())
        {
            const ivec3_t Nr=N[nBase];
            const cvec_t& r=uH[nBase];
            for (int a=0;a<NT.x;a++) for (int b=0;b<NT.y;b++) for (int c=0;c<NT.z;c++)
                out[(size_t(a)*NT.y+b)*NT.z+c] += r[(size_t(a*m.x)*Nr.y+size_t(b*m.y))*Nr.z+size_t(c*m.z)];
        }
        return out;
    }
    //! The exact transpose of the complex \c Assemble (the same weights as the real \c LevelFields).
    std::vector<cvec_t> LevelFields(const cvec_t& v) const
    {
        const ivec3_t NT=N[0];
        const size_t nT=size_t(NT.x)*NT.y*NT.z;
        if (v.size()!=nT) throw std::invalid_argument("GPW transition raw gather: the field is not on the raster");
        std::vector<cvec_t> V_L(levels.size());
        V_L[0]=v;
        const cvec_t vt=levels[0]->ForwardFFT(v);
        for (size_t l=1; l<nBase; l++)
        {
            cvec_t ctL(size_t(N[l].x)*N[l].y*N[l].z, dcmplx(0.0));
            TransferBand(vt, NT, ctL, N[l]);
            V_L[l]=levels[l]->ComplexBackwardFFT(ctL);
        }
        if (B()) V_L[nBase]=v;
        if (C())
        {
            const ivec3_t Nr=N[nBase];
            const size_t nR=size_t(Nr.x)*Nr.y*Nr.z;
            const double w=double(nR)/double(nT);
            cvec_t vr(nR, dcmplx(0.0));
            for (int a=0;a<NT.x;a++) for (int b=0;b<NT.y;b++) for (int c=0;c<NT.z;c++)
                vr[(size_t(a*m.x)*Nr.y+size_t(b*m.y))*Nr.z+size_t(c*m.z)] = w*v[(size_t(a)*NT.y+b)*NT.z+c];
            V_L[nBase]=std::move(vr);
        }
        return V_L;
    }
    //! rho[D] at L0's points from Hartree's level densities \a rhoH (and, under B, the rung pairs' own collocation \a rhoRung on NX).
    rvec_t Assemble(const std::vector<rvec_t>& rhoH, const std::vector<rvec_t>* rhoRung) const
    {
        if (rhoH.size()!=levels.size())
            throw std::logic_error("GPW raw XC feed: the collocation holds "+std::to_string(rhoH.size())+" levels, the feed's ladder "
                                   +std::to_string(levels.size()));
        const ivec3_t NT=N[0];
        const size_t nT=size_t(NT.x)*NT.y*NT.z;
        cvec_t acc(nT, dcmplx(0.0));
        for (size_t l=1; l<nBase; l++) TransferBand(levels[l]->ForwardFFT(rhoH[l]), N[l], acc, NT);   // coarse levels up
        rvec_t out=levels[0]->BackwardFFT(acc);
        out+=rhoH[0];                                      // L0 RAW: no FFT round trip at all
        if (B())
        {
            if (!rhoRung || rhoRung->size()!=levels.size() || (*rhoRung)[nBase].size()!=nT)
                throw std::logic_error("GPW raw XC feed (B): the rung pairs' collocation is not on L0's raster");
            out+=(*rhoRung)[nBase];                        // the rung's pairs, collocated AT L0's points
        }
        if (C())                                           // the rung's raster CONTAINS L0's points: read them (stride m)
        {
            const ivec3_t Nr=N[nBase];
            const rvec_t& r=rhoH[nBase];
            for (int a=0;a<NT.x;a++) for (int b=0;b<NT.y;b++) for (int c=0;c<NT.z;c++)
                out[(size_t(a)*NT.y+b)*NT.z+c] += r[(size_t(a*m.x)*Nr.y+size_t(b*m.y))*Nr.z+size_t(c*m.z)];
        }
        return out;
    }
    //! The exact transpose of \c Assemble: \a v on L0's raster -> the level fields on \c NX (IntegratePotential weights level L by
    //! Omega/Npts(L), against Omega/Npts(0) for L0: C's injected samples carry Npts(rung)/Npts(0) to undo it).
    std::vector<rvec_t> LevelFields(const rvec_t& v) const
    {
        const ivec3_t NT=N[0];
        const size_t nT=size_t(NT.x)*NT.y*NT.z;
        if (v.size()!=nT) throw std::invalid_argument("GPW raw gather: the field is not on the integration raster");
        std::vector<rvec_t> V_L(levels.size());
        V_L[0]=v;
        const cvec_t vt=levels[0]->ForwardFFT(v);
        for (size_t l=1; l<nBase; l++)
        {
            cvec_t ctL(size_t(N[l].x)*N[l].y*N[l].z, dcmplx(0.0));
            TransferBand(vt, NT, ctL, N[l]);
            V_L[l]=levels[l]->BackwardFFT(ctL);
        }
        if (B()) V_L[nBase]=v;                             // the rung's pairs integrate on L0's raster itself
        if (C())
        {
            const ivec3_t Nr=N[nBase];
            const size_t nR=size_t(Nr.x)*Nr.y*Nr.z;
            const double w=double(nR)/double(nT);
            rvec_t vr(nR, 0.0);
            for (int a=0;a<NT.x;a++) for (int b=0;b<NT.y;b++) for (int c=0;c<NT.z;c++)
                vr[(size_t(a*m.x)*Nr.y+size_t(b*m.y))*Nr.z+size_t(c*m.z)] = w*v[(size_t(a)*NT.y+b)*NT.z+c];
            V_L[nBase]=std::move(vr);
        }
        return V_L;
    }
};

//! The feed over \a lad (Hartree's ladder for this grid).  THROWS if a base level is finer than L0, if a rung is not the single last level,
//! or if C's rung is not an integer multiple of L0's raster (a ladder built for B handed to a C feed).
std::shared_ptr<const GPW_Evaluator::XCFeed> GPW_Evaluator::MakeXCFeed(RasterLevels lad, XCRungFeed mode, const Gaussian::Periodic_Gaussian_IBS* lat,
                                                                       double relFS)
{
    auto f=std::make_shared<XCFeed>();
    f->nBase = lad.nBase>0 ? lad.nBase : lad.levels.size();
    f->rung  = lad.levels.size()>f->nBase;
    if (f->rung && lad.levels.size()!=f->nBase+1)
        throw std::logic_error("GPW raw XC feed: "+std::to_string(lad.levels.size()-f->nBase)+" levels above the base ladder (one rung expected)");
    for (size_t l=1;l<f->nBase;l++)
        if (lad.ecut[l]>lad.ecut[0])
            throw std::logic_error("GPW raw XC feed: base level "+std::to_string(l)+" (ecut "+std::to_string(lad.ecut[l])+") is finer than L0 (ecut "
                                   +std::to_string(lad.ecut[0])+") -- XC would see a band-truncated rho[D]");
    f->mode=mode;
    f->levels=std::move(lad.levels); f->N=std::move(lad.N); f->ecut=std::move(lad.ecut);
    f->NX=f->N;
    if (f->C())
    {
        const ivec3_t N0=f->N[0], Nr=f->N[f->nBase];
        if (Nr.x%N0.x || Nr.y%N0.y || Nr.z%N0.z)
            throw std::logic_error("GPW raw XC feed (C): the rung raster "+std::to_string(Nr.x)+" is not a multiple of L0's "+std::to_string(N0.x)
                                   +" (the ladder was not built for XCRungFeed::RungMultiple)");
        f->m=ivec3_t(Nr.x/N0.x, Nr.y/N0.y, Nr.z/N0.z);
    }
    if (f->B())
    {
        f->NX[f->nBase]=f->N[0];
        const std::vector<size_t> lv=lat->DensityPairLevels(f->ecut, relFS);
        f->n=size_t(std::llround(std::sqrt(double(lv.size()))));
        if (f->n*f->n!=lv.size()) throw std::logic_error("GPW raw XC feed (B): DensityPairLevels is not n x n");
        f->onRung.resize(lv.size());
        for (size_t k=0;k<lv.size();k++) f->onRung[k]=(lv[k]==f->nBase);
    }
    return f;
}

std::function<rvec_t(const FoldTerms&)> GPW_Evaluator::MakeFoldedRawCollocator(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const
{
    auto feed=MakeXCFeed(itsLadder->MakeLevels(grid), itsLadder->Inputs().tol.xcRungFeed, itsLat, itsRelFieldSharp);   // THE XC FEED (above)
    const UnitCell A = itsCell;
    auto mol    = itsMol;
    const Gaussian::Periodic_Gaussian_IBS* lat = itsLat;
    auto screen = itsScreener;
    if (!itsFoldMemo) itsFoldMemo=std::make_shared<FoldMemo>();
    if (!itsRungFoldMemo) itsRungFoldMemo=std::make_shared<FoldMemo>();
    auto memo   = itsFoldMemo;                          // Hartree's own: the ball closure collocates the same summed density
    auto rmemo  = itsRungFoldMemo;                      // B's rung pairs on L0 (its own memo: it holds a different collocation)
    const std::array<uint64_t,2> domain=FoldDomain();
    return [A,feed,mol,lat,screen,fold=itsFold,memo,rmemo,domain,relFS=itsRelFieldSharp](const FoldTerms& terms) -> rvec_t
    {
        qchem::report::Timed timer("scf: rho raw closure (spectral transfer)");
        const std::vector<rvec_t> rhoH=FoldedLevels(terms, domain, lat, A, feed->N, feed->ecut, *screen, relFS, *memo, fold.get());
        if (!feed->B()) return feed->Assemble(rhoH, nullptr);
        std::vector<chmat_t> masked; masked.reserve(terms.size());
        for (const auto& t : terms) masked.push_back(feed->RungPairs(*t.first));
        FoldTerms mterms;
        for (size_t t=0;t<terms.size();t++) mterms.push_back({&masked[t], terms[t].second});
        const std::vector<rvec_t> rhoR=[&]{ qchem::report::Timed t("scf: XC rung pairs onto L0 (B)");
                                            return FoldedLevels(mterms, domain, lat, A, feed->NX, feed->ecut, *screen, relFS, *rmemo, fold.get()); }();
        return feed->Assemble(rhoH, &rhoR);
    };
}

bool GPW_Evaluator::GatherMemo::Lookup(const std::vector<rvec_t>& V_L, const chmat_t* screen,
                                       chmat_t& hOut) const
{
    auto sameField=[&](const std::vector<rvec_t>& a)->bool
    {
        if (a.size()!=V_L.size()) return false;
        for (size_t l=0;l<a.size();l++)
        {
            if (a[l].size()!=V_L[l].size()) return false;
            for (size_t k=0,m=a[l].size(); k<m; k++) if (a[l][k]!=V_L[l][k]) return false;   // exact
        }
        return true;
    };
    auto sameScreen=[&](const Entry& e)->bool
    {
        if (e.hasScreen != (screen!=nullptr)) return false;
        if (!screen) return true;
        if (e.screen.rows()!=screen->rows()) return false;
        for (size_t i=0;i<screen->rows();i++)
            for (size_t j=i;j<screen->columns();j++) if (e.screen(i,j)!=(*screen)(i,j)) return false;
        return true;
    };
    for (const Entry& e : entries)
        if (sameScreen(e) && sameField(e.V_L)) { hOut=e.h; return true; }
    return false;
}
void GPW_Evaluator::GatherMemo::Store(const std::vector<rvec_t>& V_L, const chmat_t* screen, const chmat_t& h)
{
    Entry e;
    e.V_L=V_L; e.h=h; e.hasScreen=(screen!=nullptr);
    if (screen) e.screen=*screen;
    entries.insert(entries.begin(), std::move(e));
    if (entries.size()>CollocMemo::Depth()) entries.resize(CollocMemo::Depth());
    double now=0.0;
    for (const auto& x : entries) now+=HeldBytes(x.V_L)+HeldBytes(x.screen)+HeldBytes(x.h);
    FileHeld(heldBytes, now, "gatherMemoBytes");
}

// D -> rho_DM(r) on grid's raster: level 0 (== grid) RAW, every other level spectrally transferred in, the rung's pairs per the XC feed.
std::function<rvec_t(const chmat_t&)> GPW_Evaluator::MakeRawCollocator(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const
{
    auto feed=MakeXCFeed(itsLadder->MakeLevels(grid), itsLadder->Inputs().tol.xcRungFeed, itsLat, itsRelFieldSharp);   // THE XC FEED (above)
    const UnitCell A = itsCell;
    auto mol   = itsMol;
    const Gaussian::Periodic_Gaussian_IBS* lat = itsLat;
    auto phase = CellPhase();
    if (!itsCollocMemo) itsCollocMemo=std::make_shared<CollocMemo>();
    if (!itsRungMemo) itsRungMemo=std::make_shared<CollocMemo>();
    auto memo  = itsCollocMemo;                         // Hartree's: the ball closure collocates the same (D, ecut, N)
    auto rmemo = itsRungMemo;                           // B's rung pairs on L0 (never in Hartree's memo: its D is the seam's screen)
    auto screen= itsScreener;
    return [A,feed,mol,lat,phase,memo,rmemo,screen,fold=itsFold,relFS=itsRelFieldSharp](const chmat_t& D) -> rvec_t
    {
        qchem::report::Timed timer("scf: rho raw closure (spectral transfer)");
        std::vector<rvec_t> rhoH;                           // ONE memo, ONE definition (see CollocMemo::Lookup): Hartree's collocation, shared
        if (!memo->Lookup(D, feed->ecut, feed->N, rhoH))
        {
            rhoH = lat->CollocateDensity(D, phase, A, feed->N, feed->ecut, *screen, relFS, fold.get());
            memo->Store(D, rhoH, feed->ecut, feed->N);
        }
        else { qchem::report::Timed t("scf: rho memo replay (D seen before)"); }
        if (!feed->B()) return feed->Assemble(rhoH, nullptr);
        std::vector<rvec_t> rhoR;
        if (!rmemo->Lookup(D, feed->ecut, feed->NX, rhoR))
        {
            qchem::report::Timed t("scf: XC rung pairs onto L0 (B)");
            rhoR = lat->CollocateDensity(feed->RungPairs(D), phase, A, feed->NX, feed->ecut, *screen, relFS, fold.get());
            rmemo->Store(D, rhoR, feed->ecut, feed->NX);    // keyed on the FULL D: the mask is a function of it and the ladder
        }
        return feed->Assemble(rhoH, &rhoR);
    };
}


// The exact transpose: v(r) on grid's raster -> <i|v|j>.  V_0 = v identity (adjoint of the raw keep);
// V_L = BackwardFFT_L(TransferBand(ForwardFFT_T(v))) -- the ForwardFFT 1/Npts against IntegratePotential's
// internal Omega/Npts(L) weight leaves NO stray factors (derivation in the interface doc).
std::function<chmat_t(const rvec_t&)> GPW_Evaluator::MakeRawIntegrator(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const
{
    auto feed=MakeXCFeed(itsLadder->MakeLevels(grid), itsLadder->Inputs().tol.xcRungFeed, itsLat, itsRelFieldSharp);   // THE XC FEED (above)
    const UnitCell A = itsCell;
    auto mol   = itsMol;
    const Gaussian::Periodic_Gaussian_IBS* lat = itsLat;
    auto phase = CellPhase();
    if (!itsGatherMemo) itsGatherMemo=std::make_shared<GatherMemo>();
    auto gmemo = itsGatherMemo;
    auto screen= itsScreener;
    return [A,feed,mol,lat,phase,gmemo,screen,fold=itsFold,relFS=itsRelFieldSharp](const rvec_t& v) -> chmat_t
    {
        qchem::report::Timed timer("scf: h raw closure (spectral transfer)");
        const std::vector<rvec_t> V_L=feed->LevelFields(v);   // the exact transpose of the feed's Assemble
        // ⛔ THE GATHER IS NO LONGER D-SCREENED (2026-09-04).  Passing the density here was a qchem-only
        // acceleration with three costs and no owner:
        //   1. THE DIAGONAL-SEED DEFECT.  h_ij = <chi_i|V|chi_j> is NOT weighted by D_ij; dropping a term
        //      because D_ij==0 is sound for the ENERGY alone (Tr(D h) is blind to it) but h is DIAGONALIZED
        //      to make the next density, so the truncation is SELF-FULFILLING -- a pair with no density can
        //      never acquire any.  The SAD seed's D is DIAGONAL, so that was EVERY off-diagonal element.
        //   2. IT BROKE ORBIT-INVARIANCE under the stream fold: the reduced arm screens on FoldScreenMax
        //      (the orbit MAX, so members truncate identically) while the full arm used each member's own
        //      |D_ij|.  With no screen at all, every term arrives at the floor and the two arms agree by
        //      construction.
        //   3. IT DEFEATED THE k-INDEPENDENT MEMO.  IntegrateMemo's bypass is `screenD==nullptr`, so a
        //      screened call re-swept real space for EVERY k-block -- and B_ij(n) does not depend on k at
        //      all (the Bloch phase enters only the final contraction).  Measured: 32 of 51 gathers on
        //      Si 2x2x2 were the SAME FIELD, and our per-iteration cost rose 6.9x from Gamma to 8 k where
        //      CP2K's rose 1.03x.
        // ⇒ CP2K does not screen its gather either.  The eps/|c_ij| widening is an ENERGY-accuracy argument
        // for a matrix that has a SECOND consumer, so it never belonged on this side.  The collocation
        // keeps its screen, where the weight really IS the scatter weight.
        const chmat_t* screenD = nullptr;
        chmat_t h;
        if (gmemo->Lookup(V_L, screenD, h)) { qchem::report::Timed t("scf: h memo replay (V+screen seen)"); return h; }
        h = lat->IntegratePotential(V_L, phase, A, feed->NX, feed->ecut, *screen, 0.0, screenD, 0.0, relFS, nullptr, fold.get());
        gmemo->Store(V_L, screenD, h);
        return h;
    };
}

std::function<rvec3vec_t(const rvec_t&, const chmat_t&, const Structure*)>
GPW_Evaluator::MakeRawIntegratorPullback(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const
{
    auto feed=MakeXCFeed(itsLadder->MakeLevels(grid), itsLadder->Inputs().tol.xcRungFeed, itsLat, itsRelFieldSharp);   // THE XC FEED (above)
    const UnitCell A = itsCell;
    auto mol   = itsMol;                                    // keep the molecular basis (lat) alive in the closure
    const Gaussian::Periodic_Gaussian_IBS* lat = itsLat;
    auto phase = CellPhase();
    auto screen= itsScreener;
    return [A,feed,mol,lat,phase,screen,relFS=itsRelFieldSharp](const rvec_t& v, const chmat_t& D, const Structure* st) -> rvec3vec_t
    {
        return lat->IntegratePotentialPullback(feed->LevelFields(v), D, phase, A, feed->NX, feed->ecut, *screen, relFS, st);
    };
}
std::function<rmat3d_t(const rvec_t&, const chmat_t&, const Structure*)>
GPW_Evaluator::MakeRawIntegratorVirial(std::shared_ptr<const PlaneWave::PW_Grid_Evaluator> grid) const
{
    auto feed=MakeXCFeed(itsLadder->MakeLevels(grid), itsLadder->Inputs().tol.xcRungFeed, itsLat, itsRelFieldSharp);   // THE XC FEED (above)
    const UnitCell A = itsCell;
    auto mol   = itsMol;
    const Gaussian::Periodic_Gaussian_IBS* lat = itsLat;
    auto phase = CellPhase();
    auto screen= itsScreener;
    return [A,feed,mol,lat,phase,screen,relFS=itsRelFieldSharp](const rvec_t& v, const chmat_t& D, const Structure*) -> rmat3d_t
    {
        return lat->IntegratePotentialVirial(feed->LevelFields(v), D, phase, A, feed->NX, feed->ecut, *screen, relFS);
    };
}

// ---- THE TRANSITION PAIR (doc/LinearResponsePlan.md §3d B2) --------------------------------------------------
// The four ground-state closures above, re-spoken for a (k+q, k) transition density: the SAME ladder, the SAME
// nested G-combine / spectral transfers, the SAME analytic gather -- with the B1 kernel's complex periodic part
// u = e^{-iq.r} δρ in place of ρ, complex FFTs where the ground state took a real part, and 4π/|G+q|^2 for the
// Poisson kernel.  At q = 0 with a Hermitian δD every one reduces to its ground-state closure under the geometry-
// only screen (B1's gate), so "q = 0 is the special case" (§5) holds by construction.  No memo: every transition
// density is new, and the D-aware screen is deliberately absent (the operator must be LINEAR, §3e).

std::string GPW_Evaluator::TransitionID() const
{
    return "mol="+itsOrb->BasisSetID()
         +"|cell="+itsCell.KeyFragment()
         +(itsHomeOnly?"|home":"");
}

const Gaussian::TransitionCollocation& GPW_Evaluator::Transition() const
{
    auto* t=dynamic_cast<const Gaussian::TransitionCollocation*>(itsLat);   // abstract -> abstract
    if (!t) throw std::logic_error("GPW_Evaluator: the molecular block has no TransitionCollocation face (LinearResponsePlan B1)");
    return *t;
}

const GPW_Evaluator::TransitionLadder& GPW_Evaluator::Ladder(const std::string& key, const PlaneWave::PW_Grid_Evaluator& grid) const
{
    std::lock_guard<std::mutex> lock(itsLadderLock.m);   // std::map references stay valid after the insert; the LOOKUP races
    auto it=itsTransitionLadders.find(key);
    if (it!=itsTransitionLadders.end()) return it->second;
    TransitionLadder L;
    {
        RasterLevels lad=itsLadder->MakeLevels(std::make_shared<const PlaneWave::PW_Grid_Evaluator>(grid));
        L.feed=MakeXCFeed(lad, itsLadder->Inputs().tol.xcRungFeed, itsLat, itsRelFieldSharp);   // the ground state's own XC feed
        L.levels=std::move(lad.levels); L.N=std::move(lad.N); L.ecut=std::move(lad.ecut);
    }
    return itsTransitionLadders.emplace(key, std::move(L)).first->second;
}

ΔGq_Map GPW_Evaluator::TransitionRepulsionField(const std::string& key, const PlaneWave::PW_Grid_Evaluator& grid,
                                                const mat_t<dcmplx>& dD, const rvec3_t& q) const
{
    qchem::report::Timed timer("response: transition V_H (collocate + FFT + G-combine)");
    const TransitionLadder& L=Ladder(key, grid);
    const std::vector<cvec_t> u=Transition().CollocateTransition(dD, CellPhase(), q, itsCell, L.N, L.ecut, itsRelFieldSharp);
    ΔGq_Map out;
    out.q=q;
    for (size_t l=0; l<L.levels.size(); l++)
    {
        const cvec_t ut=L.levels[l]->ForwardFFT(u[l]);           // this level's δρ(G+q), keyed by G
        for (const ivec3_t& dm : L.levels[l]->Gs())               // nested combine over the level's own {G}
            out.c[dm] += L.levels[l]->GridCoeff(ut, dm);
    }
    const ReciprocalLattice& recip=grid.Recip();
    for (auto& [dm,c] : out.c) c *= recip.CoulombKernel(dm, q);  // 4π/|G+q|^2; G+q = 0 dropped (q = 0 only)
    return out;
}

mat_t<dcmplx> GPW_Evaluator::TransitionPotentialField(const std::string& key, const PlaneWave::PW_Grid_Evaluator& grid,
                                                      const ΔGq_Map& V) const
{
    qchem::report::Timed timer("response: transition V_H gather (restrict + inverse FFT + gather)");
    const TransitionLadder& L=Ladder(key, grid);
    std::vector<cvec_t> V_L(L.levels.size());
    for (size_t l=0; l<L.levels.size(); l++)
    {
        ΔG_Map vmap;
        for (const ivec3_t& dm : L.levels[l]->Gs())               // restrict to level l's {G}
        {
            auto it=V.c.find(dm);
            if (it!=V.c.end()) vmap[dm]=it->second;
        }
        V_L[l]=L.levels[l]->ComplexFieldOnGrid(vmap);            // the PERIODIC part of V: complex at q != 0
    }
    return Transition().IntegrateTransition(V_L, CellPhase(), V.q, itsCell, L.N, L.ecut, itsRelFieldSharp);
}

cvec_t GPW_Evaluator::TransitionRawField(const std::string& key, const PlaneWave::PW_Grid_Evaluator& grid,
                                         const mat_t<dcmplx>& dD, const rvec3_t& q) const
{
    qchem::report::Timed timer("response: transition raw raster (collocate + spectral transfer)");
    const TransitionLadder& L=Ladder(key, grid);
    const XCFeed& f=*L.feed;                                       // THE XC FEED: the ground state's raw raster, re-spoken for (k+q, k)
    const std::vector<cvec_t> u=Transition().CollocateTransition(dD, CellPhase(), q, itsCell, f.N, f.ecut, itsRelFieldSharp);
    if (!f.B()) return f.Assemble(u, nullptr);
    const std::vector<cvec_t> uR=Transition().CollocateTransition(f.RungPairs(dD), CellPhase(), q, itsCell, f.NX, f.ecut, itsRelFieldSharp);
    return f.Assemble(u, &uR);
}

mat_t<dcmplx> GPW_Evaluator::TransitionRawAdjoint(const std::string& key, const PlaneWave::PW_Grid_Evaluator& grid,
                                                  const cvec_t& v, const rvec3_t& q) const
{
    qchem::report::Timed timer("response: transition raw raster gather (spectral transfer + gather)");
    const TransitionLadder& L=Ladder(key, grid);
    const XCFeed& f=*L.feed;                                      // the exact transpose of TransitionRawField's feed
    return Transition().IntegrateTransition(f.LevelFields(v), CellPhase(), q, itsCell, f.NX, f.ecut, itsRelFieldSharp);
}

PairProjection<dcmplx> GPW_Evaluator::Repulsion3CTensor() const {return Repulsion3CTensor(itsFFT_R_G_Grids);}
PairProjection<dcmplx> GPW_Evaluator::Overlap3CTensor  () const {return Overlap3CTensor  (itsFFT_R_G_Grids);}

// The potential->KS bridge (the applyAdjoint realization) -- the ANALYTIC integrate-back,
// the exact adjoint of MakeCollocator's density collocation.  Restrict Vtilde to each REL_CUTOFF level's own
// {G} (a SPECTRAL low-pass -- no ringing), inverse-FFT to that level's grid, and let the molecular side gather
// each orbital pair analytically on ITS level (LatticeSum1E::IntegratePotential -- same boxes, same wrap, same
// level assignment as the density side, so <collocate(D),V> == <D,integrate(V)> to machine precision).  Only V
// is ever sampled, so even the SHARP local PP integrates accurately against a coarse-level diffuse pair (the
// pair's own bandwidth bounds what it senses of V) -- MakeLocalPP routes through here too.
chmat_t GPW_Evaluator::OverlapMatrix(const std::function<dcmplx(const ivec3_t&)>& Vtilde) const
{
    const UnitCell& A=itsCell;                              // the direct cell (stored; see the member note)
    const size_t K=Levels().levels.size();
    std::vector<rvec_t> V_L(K);
    for (size_t L=0;L<K;L++)
    {
        ΔG_Map vmapL;
        for (const ivec3_t& dm : Levels().levels[L]->Gs()) vmapL[dm]=Vtilde(dm);   // restrict to level L's {G} (low-pass)
        V_L[L]=Levels().levels[L]->RhoOnGrid(vmapL);
    }
    // D-AWARE integrate-back: the KS fields integrated here derive from the density last collocated by this
    // evaluator (the CollocMemo holds the iteration's D), so pass it as the seam's density screen -- both
    // directions then keep the IDENTICAL active set (adjoint exact on the shared truncated operator) and the
    // sweep skips every term the density cannot resolve.  Before the first collocation (or for a field
    // unrelated to a density, e.g. the unit-field gates) the memo is empty -> complete sweep.
    // Not D-screened -- see MakeIntegrator's note (self-fulfilling truncation, orbit-invariance, and the
    // k-independent memo whose bypass is screenD==nullptr).
    return itsLat->IntegratePotential(V_L, CellPhase(), A, Levels().N, Levels().ecut, *itsScreener, 0.0, nullptr, 0.0, itsRelFieldSharp,
                                      nullptr, itsFold.get());   // 0 = the relative rule (adjoint-paired with collocation)
}

// Bloch sum of the Gaussian orbitals, chi^k_i(r) = Sum_R e^{ik.R} chi_i(r-R), over the COLLOCATION set (the
// orbital reach; == the overlap set unless collRcut decoupled it).  At Gamma every phase is 1, so the
// imaginary part is exactly zero (the sum reduces to the real molecular sum).
cvec_t GPW_Evaluator::Eval(const rvec3_t& r) const
{
    cvec_t v(itsN, dcmplx(0.0));
    for (size_t k=0;k<itsRc.size();k++)
    {
        if (!itsHomeOnly && !ImageReaches(r-itsRc[k])) continue;   // no centre's own eps reach covers r (D12)
        rvec_t chi=(*itsOrb)(r-itsRc[k]);
        for (size_t i=0;i<itsN;i++) v[i]+=itsPhaseC[k]*chi[i];
    }
    return v;
}

// Eval on a POINT SET.  The image sum is DELEGATED to the molecular seam (see the declaration): the
// enumeration is the seam's own (same eps-derived reach and radius rule this class used, so the
// untransformed table is bit-identical), and a transformed basis gets to transform once per point.
// Batched rather than per-point because the seam re-derives its offset list per call -- amortised over a
// block of points, paid per point if this were called pointwise.
mat_t<dcmplx> GPW_Evaluator::EvalMany(const rvec3vec_t& pts) const
{
    if (itsHomeOnly)     // molecule-in-a-box: image-free by definition, the raw home orbital widened
    {
        mat_t<dcmplx> P(pts.size(), itsN);
        for (size_t q=0;q<pts.size();q++)
        {
            const rvec_t chi=(*itsOrb)(pts[q]);
            for (size_t i=0;i<itsN;i++) P(q,i)=dcmplx(chi[i],0.0);
        }
        return P;
    }
    mat_t<dcmplx> Phi;
    itsLat->BlochPointValues(pts, CellPhase(), itsCell, Phi);
    return Phi;
}

// The gradient on a POINT SET: EvalMany's twin (the GGA ∇Φ tables, lane S 2026-12-01).
std::array<mat_t<dcmplx>,3> GPW_Evaluator::EvalGradientMany(const rvec3vec_t& pts) const
{
    std::array<mat_t<dcmplx>,3> G;
    if (itsHomeOnly)     // molecule-in-a-box: image-free, the raw home orbital's gradient widened (as EvalMany)
    {
        for (auto& g : G) g=mat_t<dcmplx>(pts.size(), itsN);
        for (size_t q=0;q<pts.size();q++)
        {
            const rvec3vec_t gq=itsOrb->Gradient(pts[q]);
            for (size_t i=0;i<itsN;i++) {G[0](q,i)=gq[i].x; G[1](q,i)=gq[i].y; G[2](q,i)=gq[i].z;}
        }
        return G;
    }
    itsLat->BlochPointGradients(pts, CellPhase(), itsCell, G);
    return G;
}

// The shared-Φ face's engine side: EvalMany's image sum split at the phase (the molecular seam's own record, so Bloch(ImagePhases) is
// EvalMany bit for bit).  Home-only has no images: the caller asks CanMakePointImages first and keeps a dense table.
const InstanceToken& GPW_Evaluator::ImageSource() const {return itsOrb->Instance();}
BasisSet::PointImages GPW_Evaluator::MakePointImages(const rvec3vec_t& pts) const
{
    if (itsHomeOnly) throw std::logic_error("GPW_Evaluator::MakePointImages: a home-cell-only block has no lattice images (ask CanMakePointImages)");
    return itsLat->MakePointImages(pts, itsCell);
}
std::array<BasisSet::PointImages,3> GPW_Evaluator::MakePointGradientImages(const rvec3vec_t& pts) const
{
    if (itsHomeOnly) throw std::logic_error("GPW_Evaluator::MakePointGradientImages: a home-cell-only block has no lattice images (ask CanMakePointImages)");
    return itsLat->MakePointGradientImages(pts, itsCell);
}
cvec_t GPW_Evaluator::ImagePhases(const BasisSet::PointImages& images) const
{
    const auto phase=CellPhase();
    cvec_t ph(images.Offsets().size());
    for (size_t k=0;k<ph.size();k++) ph[k]=phase(images.Offsets()[k]);
    return ph;
}

cvec3vec_t GPW_Evaluator::EvalGradient(const rvec3_t& r) const
{
    cvec3vec_t v(itsN, vec3_t<dcmplx>(dcmplx(0.0),dcmplx(0.0),dcmplx(0.0)));
    for (size_t k=0;k<itsRc.size();k++)
    {
        if (!itsHomeOnly && !ImageReaches(r-itsRc[k])) continue;   // no centre's own eps reach covers r (D12)
        rvec3vec_t g=itsOrb->Gradient(r-itsRc[k]);
        for (size_t i=0;i<itsN;i++)
            v[i]=v[i]+vec3_t<dcmplx>(itsPhaseC[k]*g[i].x, itsPhaseC[k]*g[i].y, itsPhaseC[k]*g[i].z);
    }
    return v;
}

// The periodic 1E matrices: analytic lattice sums, eps-CONVERGED inside the molecular seam (per-shell-pair
// internal enumeration -- the SAME screen the density collocation uses, so the two are ONE scheme by
// construction: the screened-complete Bloch operator).  S is PSD to eps << lambda_min (the screen drops
// only sub-eps terms of the exact PSD Gram).  KineticMatrix is <p^2> (no 1/2 -- the Hamiltonian applies
// it).  The home-only MODE returns the finite molecule's own (cached) matrices, widened to complex --
// the molecule-in-a-box configuration, by definition image-free.
namespace
{
template <class M> chmat_t Widen(const M& m)   // real symmetric -> complex Hermitian (zero imaginary part)
{
    const size_t n=m.rows();
    chmat_t c(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) c(i,j)=dcmplx(m(i,j),0.0);
    return c;
}
} //anon
chmat_t GPW_Evaluator::OverlapMatrix()                 const
{   qchem::report::Timed t("setup: analytic 1E lattice sums (S,T,V)");
    return itsHomeOnly ? Widen(itsOrb->Overlap())    : itsLat->MakeOverlap(CellPhase(),itsCell); }
chmat_t GPW_Evaluator::KineticMatrix()                 const
{   qchem::report::Timed t("setup: analytic 1E lattice sums (S,T,V)");
    return itsHomeOnly ? Widen(itsOrb->Kinetic())    : itsLat->MakeKinetic(CellPhase(),itsCell); }
Outcome<Gaussian::LatticeSum1E::GeometryPullback,AD::NoGradient> GPW_Evaluator::OneElectronPullback(int which, const chmat_t& Abar,
                                                                                                   const Structure* st) const
{
    using R=Outcome<Gaussian::LatticeSum1E::GeometryPullback,AD::NoGradient>;
    if (itsHomeOnly) return R::Fail({"a home-only (molecule in a box) GPW block gives no lattice pullback: its matrices are the finite molecule's"});
    return R::Ok(which==0 ? itsLat->MakeLatticeOverlapPullback(Abar, CellPhase(), itsCell, st)
                          : itsLat->MakeLatticeKineticPullback(Abar, CellPhase(), itsCell, st));
}
Gaussian::LatticeCollocation::PointPullback GPW_Evaluator::PointSetPullback(const rvec3vec_t& pts, const rvec_t& c, const chmat_t& D,
                                                                           const Structure* st) const
{
    return itsLat->BlochPointPullback(pts, c, D, CellPhase(), itsCell, st);
}
Gaussian::LatticeCollocation::PointPullback GPW_Evaluator::PointSetPullbackGGA(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t& b,
                                                                              const chmat_t& D, const Structure* st) const
{
    return itsLat->BlochPointPullbackGGA(pts, c, b, D, CellPhase(), itsCell, st);
}
dcmplx GPW_Evaluator::FoldPhase(const ivec3_t& n) const {return CellPhase()(n);}
// The fold's terms as the lattice face takes them: each term's D and its own block's phase, every block checked to be in my fold domain.
// \a phases is the caller's storage the returned pointers point into.
std::vector<std::pair<const chmat_t*, const Gaussian::LatticeSum1E::cellphase_t*>>
GPW_Evaluator::LatticeFoldTerms(const std::vector<BasisSet::KFoldTerm>& terms, std::vector<Gaussian::LatticeSum1E::cellphase_t>& phases, const char* who) const
{
    const auto dom=FoldDomain();
    phases.clear(); phases.reserve(terms.size());   // reserved: the pointers below stay valid
    std::vector<std::pair<const chmat_t*, const Gaussian::LatticeSum1E::cellphase_t*>> folded;
    for (size_t b=0;b<terms.size();b++)
    {
        const BasisSet::KFoldTerm& t=terms[b];
        if (!t.block || !t.D) throw std::logic_error(std::string("GPW_Evaluator::")+who+": term "+std::to_string(b)+" names no block or no D");
        if (dom[0]==0 || t.block->FoldDomain()!=dom)
            throw std::logic_error(std::string("GPW_Evaluator::")+who+": term "+std::to_string(b)+" is not in my fold domain");
        const BasisSet::KFoldable* blk=t.block;
        phases.push_back([blk](const ivec3_t& n){return blk->FoldPhase(n);});
        folded.push_back({t.D, &phases.back()});
    }
    return folded;
}
Gaussian::LatticeCollocation::PointPullback GPW_Evaluator::PointSetPullbackFolded(const rvec3vec_t& pts, const rvec_t& c,
                                                                                 const std::vector<BasisSet::KFoldTerm>& terms, const Structure* st) const
{
    std::vector<Gaussian::LatticeSum1E::cellphase_t> phases;
    return itsLat->BlochPointPullbackFolded(pts, c, LatticeFoldTerms(terms, phases, "PointSetPullbackFolded"), itsCell, st);
}
Gaussian::LatticeCollocation::PointPullback GPW_Evaluator::PointSetPullbackGGAFolded(const rvec3vec_t& pts, const rvec_t& c, const rvec3vec_t& b,
                                                                                    const std::vector<BasisSet::KFoldTerm>& terms, const Structure* st) const
{
    std::vector<Gaussian::LatticeSum1E::cellphase_t> phases;
    return itsLat->BlochPointPullbackGGAFolded(pts, c, b, LatticeFoldTerms(terms, phases, "PointSetPullbackGGAFolded"), itsCell, st);
}
chmat_t GPW_Evaluator::NuclearMatrix(const Structure* cl) const
{   qchem::report::Timed t("setup: analytic 1E lattice sums (S,T,V)");
    return itsHomeOnly ? Widen(itsOrb->MakeNuclear(cl))  : itsLat->MakeNuclear(CellPhase(),itsCell,cl); }

// The KB-quadrature integration mesh (the mesh FALLBACK of MakeSeparablePPByL -- a projector model with no
// closed-Gaussian face): a uniform lattice mesh whose Nyquist resolution follows a cutoff, built by the
// cell's MeshMaker the evaluator holds (V-MESH-FACTORY §4.4).  The DFT tier (density grid) must be on: PP assembly only ever runs inside an SCF,
// which needs the density collocation grid anyway.
//
// V2.5 (doc/CleanupCandidates.md, closed 2026-09-14): the cutoff is NOT simply the density grid's.  That grid
// is sized for rho (exponent 2 alpha_max at the calibrated C), and an EXPLICIT densityEcut below the floor is
// honoured with a warning -- but this mesh quadratures <chi_i|beta_p>, exponent alpha_max + alpha_beta, and an
// oracle that inherits an under-resolved density grid is no oracle.  MEASURED on the Mn q7 d-channel gate
// (GPW_UT.C, alpha_max=36, alpha_beta(d)=4.65): the mesh arm at the test's densityEcut=20 disagreed with the
// analytic KB by 3.5e-2 -- which sat DISABLED for five weeks blaming the analytic l=2 expansion -- and by
// 3.8e-4 / 7.2e-8 / 1.1e-8 at 40 / 72 / >=100 Ha (a plateau: the two routes' common screening floor).  So:
// the density cutoff, floored at qcMesh::RequiredUniformCutoff's C alpha_max + alpha_pp form with the
// projector's sharpness in the alpha_pp slot.  On the Si gate (SIPP_SR, explicit 20 Ha) the floor is ~7 and
// nothing moves; on the Mn gate it lifts 20 -> 76.7 and the gate passes at 2.3e-8.
qcMesh::MeshParams GPW_Evaluator::PPMeshParams(const Structure* cl, const SpeciesProjectorSet_R& sep) const
{
    assert(itsFFT_R_G_Grids && "GPW_Evaluator: the external PP requires the DFT density grid (densityEcut!=0: <0 auto, >0 explicit)");
    double alphaBeta=0.0;                                    // the sharpest projector in the cell
    for (size_t a=0; a<cl->GetNumAtoms(); a++)
    {
        const int Z=cl->Sites()[a].Z;
        for (size_t p=0; p<sep.Count(Z); p++) alphaBeta=std::max(alphaBeta, sep.SharpnessR(Z,p));
    }
    const double floor=qcMesh::RequiredUniformCutoff({.alphaMax=itsLat->MaxExponent(), .alphaPP=alphaBeta},
                                                     itsLadder->CutoffFactor());
    qcMesh::MeshParams mp;
    mp.eCut=std::max(itsFFT_R_G_Grids->Ecut(), floor);
    return mp;
}

// Local PP: assembled in G-SPACE from the analytic form factor, IDENTICALLY to PlaneWave::PW_Evaluator::LocalPotential-
// Matrix -- Vtilde(dG) = (1/Omega) Sum_a v_loc(Z_a,|dG|^2) e^{-i dG.tau_a}, dG=0 DROPPED, then <chi|Vtilde|chi>
// via OverlapMatrix (the collocation adjoint reconstructs V_loc(r) on the density grid and quadratures it).
// This inherits the PW G=0 / FormFactorG0-alignment convention EXACTLY, so the energy is box-independent (a
// real-space quadrature of the raw -Zion/r-tailed V_loc has a cell-size-dependent mean -> box drift).  The KB
// nonlocal (localized, no Coulomb tail, no G=0 issue) stays real-space (MakeSeparablePP).
chmat_t GPW_Evaluator::MakeLocalPP(const Structure* cl, const SpeciesRadialField& loc, FieldRange part) const
{
    // In production this sweep runs for the LONG part only (PW_Hartree's V_long block; the short part is
    // analytic, MakeLocalPPShort below) -- the bucket name says so.  The full/short grid forms only run
    // for non-Gaussian PP models or the finite==lattice gates.
    qchem::report::Timed timed("setup: local-PP LONG integrate-back (grid sweep)");
    assert(itsFFT_R_G_Grids && "GPW_Evaluator: the local PP needs the density grid (densityEcut!=0: <0 auto, >0 explicit)");
    const CellGeometry& B=itsFFT_R_G_Grids->Recip().GetCell();
    // ANALYTIC integrate-back of the G-space local-PP form factor, on the FULL ladder with the ABSOLUTE
    // pair->level rule (kappa, below).  V_loc is spectrally BROAD (unlike the smooth V_H/V_xc): at the
    // smooth-field calibration the mid pairs' e^{-2.5} tails against the deep well were a Ha-scale term
    // (Si SR Gamma -10.72 vs CP2K -7.115 with charge exact).  Fine-only (every pair on the fine grid) is
    // exact but UNTENABLE at a large fine grid (NaF's auto-160: an ultra-diffuse pair's box on
    // N=64 x ~180 screened offsets stalls the setup for hours) -- and unnecessary: an ultra-diffuse pair's OWN
    // spectrum kills the field tail, so it still belongs on a deep coarse level.  STATIC (framework-cached), so
    // this sweep is not a per-iteration cost; for Si SR (ladder {20,5}) scale 6 puts every pair on the fine
    // level == the validated fine-only numbers.
    auto Vt=[&](const ivec3_t& dm)->dcmplx
    {
        if (dm.x==0 && dm.y==0 && dm.z==0) return dcmplx(0.0);        // drop dG=0 (alignment carries it)
        rvec3_t dG=B.ToCartesian(rvec3_t(dm));
        double  g2=dG*dG;
        dcmplx  acc(0.0);                                            // form factor x structure factor
        for (const Site& a : cl->Sites())                                          // full V_loc, or its long / short piece
        {
            double f = loc.ValueQ(a.Z,g2,part);
            acc += f*std::exp(dcmplx(0.0,-(dG*a.R)));
        }
        return acc/itsFFT_R_G_Grids->Volume();
    };
    // FULL ladder + the ABSOLUTE assignment rule (doc/GPWPlan.md 0e-PP step (a), 2026-07-22).  The old
    // relCutoffScale (a multiplier on the RELATIVE smooth-field rule) could not make this sweep
    // standalone-exact: the relative rule's tail bound scales with ecut_ref/alpha_max, so the split long /
    // short pieces each carried ~0.5 Ha band-limit errors that only CANCELLED in the smooth sum -- fatal
    // once the short goes analytic (step (b)).  The absolute rule req = kappa*(alpha_i+alpha_j) bounds
    // EVERY pair's spectral tail by e^{-kappa/2} uniformly (kappa=30 Ha -> e^{-15}), independent of the
    // field's sharpness -- CP2K's gaussian_gridlevel REL_CUTOFF (60 Ry), and the reason its numeric-but-
    // smooth V_long integration is sub-mHa.  The TOP COMPLETION RUNG is included (full ladder): the
    // sharpest pairs' requirement kappa*2*alpha_max wants it; pairs beyond the finest level fall back to
    // the finest present (CP2K's gridlevel=1 default).  GPW_LOCALPP_RELCUTOFF overrides kappa (the
    // self-convergence verification: kappa=60 -> e^{-30} must match kappa=30 to tolerance).
    const double kappa=itsTol.localPPRelCutoff;
    const size_t K = Levels().levels.size();
    // T1 {G}-star fold (doc/SymmetryUpgradePlan.md §6): under the §3-imposed ops the static V_loc field is
    // exactly symmetric (the ops were detected from these very atoms), so the form-factor sum runs at star
    // representatives only, members filled by the glide identity.  The trivial group (free run) = the plain sweep.
    std::vector<rvec_t> V_L(K);
    size_t gRaw=0, gReps=0;                        // Step 0b: the achieved {G}-star reduction, summed over levels
    for (size_t L=0;L<K;L++)
    {
        size_t nr=0;
        ΔG_Map vmapL = EvaluateSymmetricGMap(Levels().levels[L]->Gs(), *itsGroup, Vt, &nr);   // restrict to level L's {G}
        gRaw+=Levels().levels[L]->Gs().size(); gReps+=nr;
        V_L[L]=Levels().levels[L]->RhoOnGrid(vmapL);
    }
    qchem::report::EmitFold("V_loc {G}-star", itsGroup->size(), gRaw, gReps);
    // THE COLLOCATED FIELD's OWN SHARPNESS (doc/GPWPlan1.md 4b root-cause fix).  V_loc (long OR short) decays in
    // G as e^{-G^2 rloc^2/2}, so its effective Gaussian exponent is beta = 1/(2 rloc^2) -- exactly the short-
    // range Gaussian's alpha.  The integrand chi_i*V*chi_j is a product of Gaussians (exponents ADD), so the
    // pair->level rule must resolve alpha_i+alpha_j+beta, NOT the pair alone: without beta a DIFFUSE pair against
    // a SHARP PP well (small rloc, e.g. F) lands on a coarse level that cannot resolve the well -> a spurious
    // low diffuse eigenvalue (the NaF diving-ghost).  beta = max over species = the SHARPEST (smallest rloc) PP,
    // since V_loc sums over all atoms.  A soft PP (large rloc) or a non-Gaussian model -> beta=0 = old behaviour.
    double beta=0.0;
    if (const auto* gauss=dynamic_cast<const SpeciesRadialField_Gaussian*>(&loc))
        for (const Site& a : cl->Sites())
        {
            const auto terms=gauss->AsGaussians(a.Z,FieldRange::Short);
            if (!terms.empty()) beta=std::max(beta, terms[0].alpha);   // alpha = 1/(2 rloc^2)
        }
    const bool timeIt=(qchem::Diagnostics::Enabled("localpp_timing"));
    auto t0=std::chrono::steady_clock::now();
    chmat_t h=itsLat->IntegratePotential(V_L, CellPhase(), itsCell, Levels().N, Levels().ecut, *itsScreener, kappa, nullptr, beta);
    if (timeIt)
    {
        double ms=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-t0).count();
        std::cerr<<"[MakeLocalPP part="<<int(part)<<" kappa="<<kappa<<" K="<<K
                 <<"] IntegratePotential "<<ms<<" ms"<<std::endl;
    }
    return h;
}

// The LONG-range (softened-Coulomb) local-PP matrix, the CP2K split's Hartree-folded piece (doc/GPWPlan.md
// 0e-PP / 0i increment 3 -- the CUSTOM V_loc G-BALL, 2026-08-01).  V_long is a STATIC EXTERNAL field of
// effective Gaussian exponent beta = 1/(2 rloc^2): unlike the per-iteration KS fields -- whose per-level
// band-limit is EXACT by adjoint-consistency with the density collocation -- its level restriction is a
// plain truncation error, so it is ENTITLED TO ITS OWN G-BALL sized by the integrand's spectra (the user's
// additive principle vlocEcut ~ 2 alpha_max + beta, sharpened to the exact HARMONIC truncation bound
// 2 ln(1/eps) p beta/(p+beta) per pair -- StaticFieldPairLevels, doc there).  The assembly: the block's own
// ladder plus ONE custom top level at the sharpest pair's requirement, each pair routed by the harmonic
// rule.  This is BOTH the accuracy fix and the speed fix over the retired kappa sweep:
//  - the smooth-fold experiment (0i increment 2, 2026-07-31) put mid pairs on the Ecut-80 ball where the
//    field tail e^{-g2 rloc^2/2} ~ e^{-3.8} cost 4.6 mHa on the diffuse NaF; the harmonic rule routes them
//    to the custom top ball (e^{-2 ln(1/eps)} class);
//  - the kappa sweep's max(p,beta) requirement mis-routed the DIFFUSE pairs onto the completion rung
//    (req = kappa*beta ~ 315 Ha even for p~0.2) -- huge boxes x ~791 offsets = the 180 s dominant
//    diffuse-NaF setup bucket; under the harmonic rule their own spectrum kills the field tail and they
//    fall to deep coarse levels (tiny work), so the on-the-fly sweep costs seconds.
// TWO invariants: screenD stays NULL -- a STATIC (density-independent) block must not freeze one
// iteration's D-aware active set -- and screenD==null makes the phase-independent B_ij memo apply, so
// multi-k pays the assembly once.  eps defaults 1e-5 (the kappa-sweep-parity class: its rung-160 tails
// were e^{-8.5}, measured sub-mHa vs CP2K); GPWTolerances::vlocEps (env override GPW_VLOC_EPS) for the self-convergence check.
// Non-Gaussian local models (no closed beta) fall back to the kappa-sweep path (the old GPW_LONG_SWEEP A/B switch is retired).
chmat_t GPW_Evaluator::MakeLocalPPLong(const Structure* cl, const SpeciesRadialField& loc) const
{
    // beta = the long part's effective exponent = the SHARPEST species' 1/(2 rloc^2) (V_long sums over atoms): the ONE helper the
    // facade sized the ladder with, so a ladder that knows a sharpness must have been sized for THIS field.
    const double beta=LocalPPSharpness(*cl, loc);
    if (itsLadder->PPSharpness()>0.0 && itsLadder->PPSharpness()!=beta)
        throw std::logic_error("GPW_Evaluator::MakeLocalPPLong: the raster ladder was sized for a local PP of sharpness "
                               +std::to_string(itsLadder->PPSharpness())+", this field's is "+std::to_string(beta));
    if (beta<=0.0) return MakeLocalPP(cl, loc, FieldRange::Long);   // no closed Gaussian beta: the kappa-sweep path (GPW_LONG_SWEEP A/B retired, D-ENV 6c)
    qchem::report::Timed timed("setup: local-PP LONG (custom G-ball)");
    const LongPPAssembly a=MakeLongPPAssembly(beta);
    // (Its audit row is the LADDER's -- GpwRasterLadder::ReportGrids / DeliveredRasterVerdicts, a pure function of the ladder and the
    // PP sharpness it was sized with -- so nothing here depends on whether this sweep ran or a cached matrix stood in for it.)
    // Vtilde(dm) = (1/Omega) Sum_a f_long(Z_a,|dG|^2) e^{-i dG.tau_a}, dG=0 DROPPED (the E_alphaZ
    // alignment carries the mean -- the same convention as MakeLocalPP's form-factor closure).
    const CellGeometry& B=itsFFT_R_G_Grids->Recip().GetCell();
    auto Vt=[&](const ivec3_t& dm)->dcmplx
    {
        if (dm.x==0 && dm.y==0 && dm.z==0) return dcmplx(0.0);
        rvec3_t dG=B.ToCartesian(rvec3_t(dm));
        double  g2=dG*dG;
        dcmplx  acc(0.0);                                            // form factor x structure factor
        for (const Site& a : cl->Sites()) acc += loc.ValueQ(a.Z,g2,FieldRange::Long)*std::exp(dcmplx(0.0,-(dG*a.R)));
        return acc/itsFFT_R_G_Grids->Volume();
    };
    return GatherLongPP(a, LongPPFields(a, Vt, /*symmetric*/true));   // explicit harmonic routing; NO D screen
}

GPW_Evaluator::LongPPAssembly GPW_Evaluator::MakeLongPPAssembly(double beta) const
{
    assert(itsFFT_R_G_Grids && "GPW_Evaluator: the local PP needs the density grid (densityEcut!=0)");
    const double eps=itsTol.vlocEps>0.0 ? itsTol.vlocEps : kVlocEpsNoTarget;   // 0 = derived: the facade writes the target's (GridAccuracy::VlocEps)
    const double lnE=-std::log(eps);
    // The custom ladder (the LADDER's arithmetic, GpwRasterLadder::MakeVlocLongLevels): the density levels + ONE top level at the
    // sharpest pair's harmonic requirement, every level re-sampled at V_long's own raster demand when it exceeds the density's.
    LongPPAssembly a{itsLadder->MakeVlocLongLevels(beta, lnE), {}};
    a.lv=itsLat->StaticFieldPairLevels(a.lad.ecut, beta, lnE);
    return a;
}

std::vector<rvec_t> GPW_Evaluator::LongPPFields(const LongPPAssembly& a, const std::function<dcmplx(const ivec3_t&)>& Vt, bool symmetric) const
{
    const size_t K=a.lad.levels.size();
    std::vector<rvec_t> V_L(K);
    size_t gRaw=0, gReps=0;
    for (size_t L=0;L<K;L++)
    {
        const auto& gs=a.lad.levels[L]->Gs();
        ΔG_Map vmapL;
        if (symmetric)
        {
            size_t nr=0;
            vmapL=EvaluateSymmetricGMap(gs, *itsGroup, Vt, &nr);   // level L's {G} (low-pass); T1 {G}-star fold as in MakeLocalPP
            gRaw+=gs.size(); gReps+=nr;
        }
        else for (const ivec3_t& dm : gs) vmapL[dm]=Vt(dm);       // a derivative field breaks the group: the plain evaluation
        V_L[L]=a.lad.levels[L]->RhoOnGrid(vmapL);
    }
    if (symmetric) qchem::report::EmitFold("V_loc-long {G}-star", itsGroup->size(), gRaw, gReps);
    return V_L;
}

chmat_t GPW_Evaluator::GatherLongPP(const LongPPAssembly& a, const std::vector<rvec_t>& V_L) const
{
    return itsLat->IntegratePotential(V_L, CellPhase(), itsCell, a.lad.N, a.lad.ecut, *itsScreener,
                                      0.0, nullptr, 0.0, itsRelFieldSharp, &a.lv);   // explicit harmonic routing; NO D screen
}

// THE LONG-RANGE PULLBACK AND VIRIAL (lane B 2026-11-19).  E = Re Tr(D h[V]), h = GatherLongPP (linear in the level fields V_L), V_L the
// level restrictions of Vt(m) = (1/Omega) Sum_a f(Z_a,|G_m|^2) e^{-i G_m.tau_a} (m != 0).  Two channels at fixed D:
//  - the ORBITALS: the gather's own pullback / virial at the fixed V_L (LatticeCollocation::IntegratePotentialPullback / Virial on the SAME
//    explicit routing), the virial including the raster weight's dilation, delta_ab E;
//  - the FIELD: d/dtau_a,x Vt = (1/Omega) f_a (-i G_x) e^{-i G.tau_a} (one gather per atom and axis); under the strain the fractional m and
//    G.tau are held, so d/deps_ab Vt = -delta_ab Vt - (2/Omega) G_a G_b Sum_a f'(G^2) e^{-i G.tau_a} (f' = SlopeQ): its first part is -delta_ab E,
//    its second one gather per symmetric component.
// The level sets {G_m} and the routing are the ladder's, held fixed (integers), as the sizing cell holds them under a strain.
Gaussian::LatticeSum1E::GeometryPullback GPW_Evaluator::LocalPPLongPullback(const Structure* cl, const SpeciesRadialField& loc, const chmat_t& D,
                                                                           bool virial) const
{
    qchem::report::Timed timed(virial ? "stress: local-PP LONG virial (gathers)" : "force: local-PP LONG pullback (gathers)");
    const double beta=LocalPPSharpness(*cl, loc);
    const LongPPAssembly a=MakeLongPPAssembly(beta);
    const CellGeometry& B=itsFFT_R_G_Grids->Recip().GetCell();
    const double Omega=itsFFT_R_G_Grids->Volume();
    auto reTr=[&](const chmat_t& h)
    {
        double t=0.0;
        for (size_t i=0;i<itsN;i++)
        {
            t+=std::real(dcmplx(D(i,i)))*std::real(dcmplx(h(i,i)));
            for (size_t j=i+1;j<itsN;j++) t+=2.0*std::real(std::conj(dcmplx(D(i,j)))*dcmplx(h(i,j)));
        }
        return t;
    };
    auto field=[&](auto&& term)   // the level fields of (1/Omega) Sum_a term(a, dG, g2) e^{-i dG.tau_a}, dG = 0 dropped
    {
        return LongPPFields(a, [&](const ivec3_t& dm)->dcmplx
        {
            if (dm.x==0 && dm.y==0 && dm.z==0) return dcmplx(0.0);
            const rvec3_t dG=B.ToCartesian(rvec3_t(dm));
            const double  g2=dG*dG;
            dcmplx acc(0.0);
            for (size_t ia=0; ia<cl->GetNumAtoms(); ia++)
            {
                const Site& s=cl->Sites()[ia];
                acc+=term(ia, s, dG, g2)*std::exp(dcmplx(0.0,-(dG*s.R)));
            }
            return acc/Omega;
        }, /*symmetric*/false);
    };
    const std::vector<rvec_t> V_L=field([&](size_t, const Site& s, const rvec3_t&, double g2){ return dcmplx(loc.ValueQ(s.Z,g2,FieldRange::Long)); });
    Gaussian::LatticeSum1E::GeometryPullback out{rvec3vec_t(cl->GetNumAtoms(), rvec3_t(0,0,0)), rmat3d_t(0,0,0, 0,0,0, 0,0,0)};
    if (!virial)
    {
        out.gradient=itsLat->IntegratePotentialPullback(V_L, D, CellPhase(), itsCell, a.lad.N, a.lad.ecut, *itsScreener, itsRelFieldSharp, cl, &a.lv);
        for (size_t A=0; A<cl->GetNumAtoms(); A++)
            for (int x=0;x<3;x++)
            {
                const auto W=field([&](size_t ia, const Site& s, const rvec3_t& dG, double g2)
                {
                    if (ia!=A) return dcmplx(0.0);
                    const double Gx= x==0 ? dG.x : x==1 ? dG.y : dG.z;
                    return dcmplx(0.0,-Gx)*loc.ValueQ(s.Z,g2,FieldRange::Long);
                });
                const double g=reTr(GatherLongPP(a, W));
                (x==0 ? out.gradient[A].x : x==1 ? out.gradient[A].y : out.gradient[A].z)+=g;
            }
        return out;
    }
    out.virial=itsLat->IntegratePotentialVirial(V_L, D, CellPhase(), itsCell, a.lad.N, a.lad.ecut, *itsScreener, itsRelFieldSharp, &a.lv);
    const double E=reTr(GatherLongPP(a, V_L));
    for (size_t u=1;u<=3;u++) out.virial(u,u)-=E;
    for (int p=0;p<3;p++)
        for (int q=p;q<3;q++)
        {
            const auto W=field([&](size_t, const Site& s, const rvec3_t& dG, double g2)
            {
                const double Gp= p==0 ? dG.x : p==1 ? dG.y : dG.z, Gq= q==0 ? dG.x : q==1 ? dG.y : dG.z;
                return dcmplx(-2.0*Gp*Gq*loc.SlopeQ(s.Z,g2,FieldRange::Long));
            });
            const double v=reTr(GatherLongPP(a, W));
            out.virial(p+1,q+1)+=v;
            if (q!=p) out.virial(q+1,p+1)+=v;
        }
    return out;
}

// The SHORT-range local-PP matrix, ANALYTIC via the closed Gaussian form (increment 2, doc/GPWPlan.md 0e-PP):
// V_short(r) = Sum_t c_t r^{2n_t} e^{-alpha r^2} at each atom, so <chi_i|V_short|chi_j> is a lattice-summed
// 3-centre Overlap3C (LatticeSum1E::MakeLocalGaussian) -- NO grid sweep (the compact core needs no
// relCutoffScale stiffening / giant boxes).  Falls back to the grid sweep for a model whose short part is not
// exposed in closed Gaussian form.  The per-species operator g_Z = Sum_t c_t r^{2n_t} e^{-alpha r^2} is a
// Cartesian-Gaussian function: r^{2n} = MultiplyR2(1,n) (the l=0 s-harmonic is the constant), all sharing the
// one exponent alpha = 1/(2 rloc^2); each atom places g_Z at its centre (the OPERATOR slot of Overlap3C).
namespace
{
//! The per-species SHORT operator g_Z = Sum_t c_t r^{2n_t} e^{-alpha r^2} of a closed-Gaussian field, one Cartesian-Gaussian function:
//! MakeLocalPPShort's operator AND its pullback's, so the force differentiates the matrix the energy uses.
std::function<Gaussian::LatticeSum1E::GaussianFunction(int)> ShortOperator(const SpeciesRadialField_Gaussian* gauss)
{
    return [gauss](int Z)->Gaussian::LatticeSum1E::GaussianFunction
    {
        Gaussian::LatticeSum1E::GaussianFunction g;
        const auto terms=gauss->AsGaussians(Z,FieldRange::Short);
        g.alpha = terms.empty() ? 1.0 : terms[0].alpha;
        for (const auto& rt : terms)
        {
            assert(rt.alpha==g.alpha && "GPW short PP: a species' Gaussian terms must share one exponent (1/2 rloc^2)");
            auto mono=MultiplyR2({ qchem::Math::CartTerm{ qchem::Math::Monomial{0,0,0}, 1.0 } }, rt.n);
            for (auto& t : mono) { t.c*=rt.c; g.terms.push_back(t); }
        }
        return g;
    };
}
} //anon

chmat_t GPW_Evaluator::MakeLocalPPShort(const Structure* cl, const SpeciesRadialField& loc) const
{
    const auto* gauss=dynamic_cast<const SpeciesRadialField_Gaussian*>(&loc);
    if (!gauss) return MakeLocalPP(cl, loc, FieldRange::Short);   // grid fallback (non-Gaussian short part)
    qchem::report::Timed timed("setup: local-PP SHORT (analytic lattice sum)");
    const auto opForZ=ShortOperator(gauss);
    chmat_t V = itsHomeOnly ? itsLat->MakeLocalGaussian(cl, opForZ)
                            : itsLat->MakeLocalGaussian(CellPhase(), itsCell, cl, opForZ);
    // PERIODIC G=0 CONVENTION (the 5.7% wiring bug, 2026-07-22): the grid sweep's form-factor closure DROPS
    // dG=0 -- the cell mean of V_short is carried by the E_alphaZ term (PW_Pseudo, FormFactorG0Short), not the
    // matrix.  The analytic lattice sum computes the FULL integral including that mean, so subtract it
    // (V-bar * S, with S this block's own Bloch overlap) or the mean would be DOUBLE-counted against E_alphaZ.
    // A genuinely finite Structure keeps the full integral (no neutralising background, no E_alphaZ): the
    // structure answers its G=0 background 0, the same question PW_Pseudo asks (V-STRUCTURE-ISP F3).
    const double vbar=cl->G0Background([&loc](int Z){return loc.CellMeanQ(Z,FieldRange::Short);});
    if (vbar!=0.0) V -= vbar*OverlapMatrix();
    return V;
}

// KB separable nonlocal PP: accumulate the rank-1 Hermitian D|b><b| over atoms/projectors/m, with the BLOCH
// projection vector b_i^k = <chi_i^k | beta_p Y_lm> = Sum_R e^{ik.R} integral chi_i^k(r)* beta(r-(R_a-R)) d3r,
// mesh-quadratured over the home cell.
//
// THE BRA IS THE PERIODIC (BLOCH-SUMMED) ORBITAL chi_i^k = Eval, NOT the raw home orbital *itsOrb (fixed
// 2026-07-09, doc/GPWPlan.md TODO 1a).  A lattice-site atom (the FCC corner atom at 0) has its Gaussian split
// by the cell boundary; the RAW orbital on the single-cell integration mesh keeps only the in-cell fraction,
// so <chi_i|beta> lost the wrapped tail and the KB energy was translation-variant by ~16 Ha (images did NOT
// cure it -- summing the PROJECTOR images cannot restore the ORBITAL's missing tail).  The Bloch orbital
// brings the wrapped tail back onto the cell mesh via chi_i's neighbouring-cell image, so integral_cell
// chi_i^k* beta_a^k = the correct all-space projection (consistent with the analytic all-space overlap S).
// Needs the orbital reach (Rcut/collRcut>0) large enough to wrap; at Rcut=0 Eval==raw orbital (no wrap) so the
// committed Gamma/atom-in-box anchors, all Rcut=0, are UNCHANGED.  Per-term gate: CP2K Nonlocal PP = +0.9406 Ha.
//
// chi_i^k is precomputed on the mesh ONCE (Eval re-sums the image set per point, so evaluating it inside the
// per-projector-image loop would be O(images^2)); the projection then reuses it.  V_ij = Sum D b_i conj(b_j)
// is Hermitian by construction.
// One analytic projection b_i = <chi_i^k | R Y_lm(. - C)>: R Y_lm = Sum_t c_t r^{2n_t} e^{-a_t r^2} x [r^l Y_lm],
// r^l Y_lm a degree-l Cartesian polynomial (YlmCartesian, pinned to this file's RealYlm convention) -- one
// GaussianFunction per radial term, one lattice-sum seam call each.  Shared by the KB assembly and the
// atom-centred overlap (+U projectors), so the two cannot drift.
std::vector<Gaussian::LatticeSum1E::GaussianFunction> GPW_Evaluator::GaussianYlmTerms(const rvec3_t& C, int l, int m,
                                                                                      const std::vector<Math::Gaussian>& radial)
{
    auto ylm=YlmCartesian(l,m);
    std::vector<Gaussian::LatticeSum1E::GaussianFunction> gs;
    for (const auto& rt : radial)               // one function per radial term c r^{2n} e^{-ar^2}
    {
        Gaussian::LatticeSum1E::GaussianFunction g;
        g.center=C;
        g.alpha =rt.alpha;
        g.terms =MultiplyR2(ylm, rt.n);
        for (auto& t : g.terms) t.c*=rt.c;
        gs.push_back(std::move(g));
    }
    return gs;
}

cvec_t GPW_Evaluator::ProjectOntoGaussianYlm(const rvec3_t& C, int l, int m, const std::vector<Math::Gaussian>& radial,
                                             const Gaussian::LatticeSum1E::cellphase_t& phase) const
{
    const size_t n=itsN;
    cvec_t b(n, dcmplx(0.0));
    for (const auto& g : GaussianYlmTerms(C,l,m,radial))   // one seam call per radial term
    {
        cvec_t bt = itsHomeOnly ? itsLat->MakeOverlap(g) : itsLat->MakeOverlap(phase, itsCell, g);
        for (size_t i=0;i<n;i++) b[i]+=bt[i];
    }
    return b;
}

// THE PP PULLBACKS AND VIRIALS (GPW_Evaluator's doc; lane B 2026-11-19).  Each is the derivative of the matrix its Make* builds, at
// fixed D and fractional k: the SAME operator / projector functions, the SAME lattice walks (LatticeSum1E's pullbacks of
// MakeLocalGaussian and MakeOverlap(g)), so a fixed-D finite difference of Re Tr(D M) is what they must equal.
bool GPW_Evaluator::CanPullbackLocalPP(const SpeciesRadialField& loc, FieldRange r) const
{
    return !itsHomeOnly && (r==FieldRange::Short || r==FieldRange::Long) && dynamic_cast<const SpeciesRadialField_Gaussian*>(&loc)!=nullptr;
}
bool GPW_Evaluator::CanVirialLocalPP(const SpeciesRadialField& loc, FieldRange r) const
{
    return CanPullbackLocalPP(loc, r) && (r!=FieldRange::Long || loc.CanSlopeQ());   // the long field's explicit cell dependence needs f'(G^2)
}
bool GPW_Evaluator::CanPullbackSeparablePP(const SpeciesProjectorSet& sep) const
{
    return !itsHomeOnly && dynamic_cast<const SpeciesProjectorSet_Gaussian*>(&sep)!=nullptr
                        && dynamic_cast<const SpeciesProjectorSet_R*>(&sep)!=nullptr;
}

// SHORT: M = L - vbar S, L = MakeLocalGaussian(phase, cell, cl, g_Z) and vbar = Sum_a CellMean(Z_a)/Omega (the dropped G = 0 mean).
// The gradient is L's minus vbar times S's (vbar does not move with the atoms).  The virial: L's and -vbar S's image virials, and vbar's
// own 1/Omega, d vbar/d eps_ab = -vbar delta_ab, which gives +vbar Re Tr(D S) on the diagonal.
Outcome<Gaussian::LatticeSum1E::GeometryPullback,AD::NoGradient> GPW_Evaluator::LocalPPPullback(const Structure* cl, const SpeciesRadialField& loc,
                                                                                              FieldRange r, const chmat_t& D, bool virial) const
{
    using R=Outcome<Gaussian::LatticeSum1E::GeometryPullback,AD::NoGradient>;
    if (itsHomeOnly) return R::Fail({"a home-only (molecule in a box) GPW block gives no lattice PP pullback: its matrices are the finite molecule's"});
    if (r!=FieldRange::Short && r!=FieldRange::Long) return R::Fail({"a GPW block gives no pullback of the FULL-range sweep (a unit-test oracle)"});
    const auto* gauss=dynamic_cast<const SpeciesRadialField_Gaussian*>(&loc);
    if (!gauss) return R::Fail({"a GPW block's local PP without the closed-Gaussian form rides a grid sweep, which has no pullback"});
    if (r==FieldRange::Long)
    {
        if (virial && !loc.CanSlopeQ()) return R::Fail({"the long-range local PP's virial needs the field's q-slope, which this model does not give"});
        return R::Ok(LocalPPLongPullback(cl, loc, D, virial));
    }
    qchem::report::Timed timed("force: local-PP SHORT pullback (lattice Enzyme walk)");
    auto out=itsLat->MakeLatticeLocalGaussianPullback(D, CellPhase(), itsCell, cl, ShortOperator(gauss));
    const double vbar=cl->G0Background([&loc](int Z){return loc.CellMeanQ(Z,FieldRange::Short);});
    if (vbar!=0.0)
    {
        const auto s=itsLat->MakeLatticeOverlapPullback(D, CellPhase(), itsCell, cl);
        if (s.gradient.size()!=out.gradient.size()) throw std::logic_error("GPW_Evaluator::LocalPPPullback: the S and local-Gaussian pullbacks differ in site count");
        for (size_t a=0;a<out.gradient.size();a++) out.gradient[a]-=vbar*s.gradient[a];
        const chmat_t S=OverlapMatrix();
        double trDS=0.0;
        for (size_t i=0;i<itsN;i++)
        {
            trDS+=std::real(dcmplx(D(i,i)))*std::real(dcmplx(S(i,i)));
            for (size_t j=i+1;j<itsN;j++) trDS+=2.0*std::real(std::conj(dcmplx(D(i,j)))*dcmplx(S(i,j)));
        }
        for (size_t a=1;a<=3;a++) for (size_t b=1;b<=3;b++) out.virial(a,b)-=vbar*s.virial(a,b);
        for (size_t a=1;a<=3;a++) out.virial(a,a)+=vbar*trDS;
    }
    return R::Ok(std::move(out));
}

// KB: M = Sum_{a,p,m} h_p b b^H with b = Sum_t MakeOverlap(phase, cell, g_t) over the projector's radial terms (ProjectOntoGaussianYlm), so
// Re Tr(D M) = h b^H D b and dE = Re Sum_i conj(u_i) db_i with u = 2 h D b: each term g_t's lattice overlap pullback at that u, g_t on site a.
Outcome<Gaussian::LatticeSum1E::GeometryPullback,AD::NoGradient> GPW_Evaluator::SeparablePPPullback(const Structure* cl, const SpeciesProjectorSet& sep,
                                                                                                  const chmat_t& D) const
{
    using R=Outcome<Gaussian::LatticeSum1E::GeometryPullback,AD::NoGradient>;
    if (itsHomeOnly) return R::Fail({"a home-only (molecule in a box) GPW block gives no lattice projector pullback: its matrices are the finite molecule's"});
    const auto* gsep=dynamic_cast<const SpeciesProjectorSet_Gaussian*>(&sep);
    if (!gsep) return R::Fail({"a GPW block's projectors without the closed-Gaussian form ride a mesh quadrature, which has no pullback"});
    qchem::report::Timed timed("force: separable PP (KB) pullback (lattice Enzyme walk)");
    Gaussian::LatticeSum1E::GeometryPullback out{rvec3vec_t(cl->GetNumAtoms(), rvec3_t(0,0,0)), rmat3d_t(0,0,0, 0,0,0, 0,0,0)};
    const auto phase=CellPhase();
    const mat_t<dcmplx> Dm(D);
    for (size_t a=0; a<cl->GetNumAtoms(); a++)
    {
        const Site& at=cl->Sites()[a];
        for (size_t p=0; p<sep.Count(at.Z); p++)
        {
            const int    l=sep.L(at.Z,p);
            const double h=sep.Weight(at.Z,p);
            const auto   radial=gsep->AsGaussians(at.Z,p);
            for (int m=-l; m<=l; m++)
            {
                const cvec_t b=ProjectOntoGaussianYlm(at.R, l, m, radial, phase);
                const cvec_t u=(2.0*h)*(Dm*b);
                for (const auto& g : GaussianYlmTerms(at.R, l, m, radial))
                {
                    const auto r=itsLat->MakeLatticeOverlapPullback(phase, itsCell, g, a, u, cl);
                    for (size_t A=0;A<out.gradient.size();A++) out.gradient[A]+=r.gradient[A];
                    for (size_t x=1;x<=3;x++) for (size_t y=1;y<=3;y++) out.virial(x,y)+=r.virial(x,y);
                }
            }
        }
    }
    return R::Ok(std::move(out));
}

// HubbardProjectorPlan D2: column (M,m) is the projection of the set's function -- the SAME seam as the KB b.
mat_t<dcmplx> GPW_Evaluator::MakeAtomCentredOverlap(const AtomCentredSet_Gaussian& set) const
{
    qchem::report::Timed timed("setup: atom-centred overlap (+U projectors)");
    mat_t<dcmplx> B(itsN, set.NumFunctions(), dcmplx(0.0));
    auto phase=CellPhase();
    for (size_t M=0; M<set.Count(); M++)
    {
        const int l=set.L(M);
        const size_t off=set.Offset(M);
        for (int m=-l; m<=l; m++)
        {
            const cvec_t b=ProjectOntoGaussianYlm(set.Centre(M), l, m, set.AsGaussians(M), phase);
            for (size_t i=0;i<itsN;i++) B(i, off+size_t(l+m))=b[i];
        }
    }
    return B;
}

bool GPW_Evaluator::CanPullbackAtomCentredOverlap(const AtomCentredSet& set) const
{
    return !itsHomeOnly && dynamic_cast<const AtomCentredSet_Gaussian*>(&set)!=nullptr;
}

// B's column (M,m) is Sum_t MakeOverlap(phase, cell, g_t) over the manifold's radial terms (ProjectOntoGaussianYlm), so E = Re Sum conj(G) B
// is, column by column, the KB walk's Re Sum_i conj(u_i) b_i with u = G's column: each term g_t's lattice overlap pullback at that u, g_t on
// the atom the manifold's centre rides.  The centre must BE that atom's position (a set centred elsewhere has no atom to move with).
Outcome<Gaussian::LatticeSum1E::GeometryPullback,AD::NoGradient> GPW_Evaluator::AtomCentredOverlapPullback(const Structure* cl, const AtomCentredSet& set,
                                                                                                          const std::vector<size_t>& centreAtom,
                                                                                                          const mat_t<dcmplx>& G) const
{
    using R=Outcome<Gaussian::LatticeSum1E::GeometryPullback,AD::NoGradient>;
    if (itsHomeOnly) return R::Fail({"a home-only (molecule in a box) GPW block gives no lattice pullback of its atom-centred overlap"});
    const auto* gset=dynamic_cast<const AtomCentredSet_Gaussian*>(&set);
    if (!gset) return R::Fail({"an atom-centred set without the closed-Gaussian face has no analytic overlap to differentiate"});
    if (!cl) throw std::invalid_argument("GPW_Evaluator::AtomCentredOverlapPullback: no structure to take the derivative in");
    if (centreAtom.size()!=set.Count())
        throw std::invalid_argument("GPW_Evaluator::AtomCentredOverlapPullback: one centre atom per manifold ("+std::to_string(set.Count())
                                    +" manifolds, "+std::to_string(centreAtom.size())+" atoms)");
    if (G.rows()!=itsN || G.columns()!=set.NumFunctions())
        throw std::invalid_argument("GPW_Evaluator::AtomCentredOverlapPullback: G must be n x NumFunctions() of the set");
    qchem::report::Timed timed("force: atom-centred overlap (+U projectors) pullback (lattice Enzyme walk)");
    Gaussian::LatticeSum1E::GeometryPullback out{rvec3vec_t(cl->GetNumAtoms(), rvec3_t(0,0,0)), rmat3d_t(0,0,0, 0,0,0, 0,0,0)};
    const auto phase=CellPhase();
    for (size_t M=0; M<set.Count(); M++)
    {
        const size_t a=centreAtom[M];
        if (a>=cl->GetNumAtoms()) throw std::out_of_range("GPW_Evaluator::AtomCentredOverlapPullback: centre atom "+std::to_string(a)+" outside the structure");
        const rvec3_t C=set.Centre(M), d=C-cl->Sites()[a].R;
        if (d*d>1e-20)
            throw std::invalid_argument("GPW_Evaluator::AtomCentredOverlapPullback: manifold "+std::to_string(M)+"'s centre is not on atom "+std::to_string(a));
        const int l=set.L(M);
        const size_t off=set.Offset(M);
        for (int m=-l; m<=l; m++)
        {
            cvec_t u(itsN);
            for (size_t i=0;i<itsN;i++) u[i]=G(i, off+size_t(l+m));
            bool zero=true;
            for (size_t i=0;i<itsN && zero;i++) zero = u[i]==dcmplx(0.0);
            if (zero) continue;   // a U = 0 manifold: nothing to walk
            for (const auto& g : GaussianYlmTerms(C, l, m, gset->AsGaussians(M)))
            {
                const auto r=itsLat->MakeLatticeOverlapPullback(phase, itsCell, g, a, u, cl);
                for (size_t A=0;A<out.gradient.size();A++) out.gradient[A]+=r.gradient[A];
                for (size_t x=1;x<=3;x++) for (size_t y=1;y<=3;y++) out.virial(x,y)+=r.virial(x,y);
            }
        }
    }
    return R::Ok(std::move(out));
}

// D3: O_ab = Sum_n phase(n) <chi_a | chi_b(.-R_n)>, term by term through the engine's pair kernel.  Upper
// triangle (Hermitian by the phase law phase(-n) = conj phase(n)).
chmat_t GPW_Evaluator::MakeSetOverlap(const AtomCentredSet_Gaussian& set) const
{
    qchem::report::Timed timed("setup: atom-centred set overlap (+U projectors)");
    std::vector<std::vector<Gaussian::LatticeSum1E::GaussianFunction>> f;   // per column: its radial terms
    for (size_t M=0; M<set.Count(); M++)
        for (int m=-set.L(M); m<=set.L(M); m++) f.push_back(GaussianYlmTerms(set.Centre(M), set.L(M), m, set.AsGaussians(M)));
    const size_t N=f.size();
    auto phase=CellPhase();
    chmat_t O=blazem::zeroH<dcmplx>(N);
    for (size_t a=0;a<N;a++)
        for (size_t b=a;b<N;b++)
        {
            dcmplx s(0.0);
            for (const auto& g : f[a])
                for (const auto& h : f[b]) s += itsHomeOnly ? dcmplx(itsLat->MakeOverlap(g,h)) : itsLat->MakeOverlap(phase, itsCell, g, h);
            O(a,b) = a==b ? dcmplx(std::real(s),0.0) : s;
        }
    return O;
}

chmat_t GPW_Evaluator::MakeSeparablePP(const Structure* cl, const SpeciesProjectorSet_R& sep) const
{
    // The lumped matrix == the exact sum of the per-channel decomposition (ONE assembly, two faces).
    chmat_t H=blazem::zeroH<dcmplx>(itsN);
    for (const auto& lH : MakeSeparablePPByL(cl,sep)) H+=lH.second;
    return H;
}

std::map<int,chmat_t> GPW_Evaluator::MakeSeparablePPByL(const Structure* cl, const SpeciesProjectorSet_R& sep) const
{
    qchem::report::Timed timed("setup: separable PP (KB)");
    const size_t n=itsN;
    std::map<int,mat_t<dcmplx>> Vl;                  // one raw accumulator per projector channel l
    auto Vof=[&Vl,n](int l)->mat_t<dcmplx>&
    {
        auto it=Vl.find(l);
        if (it==Vl.end()) it=Vl.emplace(l,mat_t<dcmplx>(n,n,dcmplx(0.0))).first;
        return it->second;
    };
    auto pack=[n](std::map<int,mat_t<dcmplx>>& vl)   // project each channel to Hermitian (upper; real diag)
    {
        std::map<int,chmat_t> out;
        for (auto& lV : vl)
        {
            const mat_t<dcmplx>& V=lV.second;
            chmat_t H=blazem::zeroH<dcmplx>(n);
            for (size_t i=0;i<n;i++)
            {
                H(i,i)=dcmplx(std::real(V(i,i)),0.0);
                for (size_t j=i+1;j<n;j++) H(i,j)=V(i,j);
            }
            out.emplace(lV.first,std::move(H));
        }
        return out;
    };
    // ANALYTIC path (2026-07-15): a GTH/HGH projector is polynomial x Gaussian, so when the model exposes its
    // closed Gaussian form (SeparablePotential_Gaussian) the Bloch projection is an ANALYTIC lattice-summed
    // overlap -- b_i = Sum_R e^{-ik.R} <chi_i | beta Y_lm at tau_a - R> maps onto the molecular seam's
    // Sum_r phases[r] <chi_i | g(.-Rs[r])> with Rs = -itsRc, phases = conj(itsPhaseC) (the SAME conjugated
    // image phase as the mesh path; the all-space tiling derivation in the block comment below).  beta Y_lm =
    // Sum_t c_t r^{2n_t} e^{-alpha_t r^2} x [r^l Y_lm] with r^l Y_lm a degree-l Cartesian polynomial
    // (YlmCartesian, pinned to this file's RealYlm convention) -- one GaussianFunction per radial term.
    // EXACT (no mesh, no quadrature error) and ~O(n x images) 2-centre integrals instead of the mesh sweep
    // (NaF: the 358k-point Eval quadrature was >20 min of setup; this is milliseconds).  Models without the
    // closed-Gaussian face keep the mesh quadrature below.
    if (const auto* gsep=dynamic_cast<const SpeciesProjectorSet_Gaussian*>(&sep))
    {
        // b_i = <chi_i^k | beta at tau> = Sum_n phase(n) <chi_i | g(.-tau-R_n)> -- the seam enumerates the
        // series internally per (chi_i, g).  (The historical (-Rs, conj-phase) form was an artifact of the
        // pre-built inversion-symmetric list: substituting m=-n gives conj(phase(-m))=phase(m), i.e. the
        // PLAIN phase oracle with g imaged at +R_m.  Gate: AnalyticSeparablePPMatchesMesh == mesh.)
        // Home-only mode: the single finite term <chi_i|g> (the raw home orbital -- the box configuration).
        auto phase=CellPhase();
        for (size_t a=0; a<cl->GetNumAtoms(); a++)
        {
            const Site& at=cl->Sites()[a];
            int Z=at.Z;
            for (size_t p=0; p<sep.Count(Z); p++)
            {
                int    l=sep.L(Z,p);
                double D=sep.Weight(Z,p);
                auto   radial=gsep->AsGaussians(Z,p);
                for (int m=-l; m<=l; m++)
                {
                    const cvec_t b=ProjectOntoGaussianYlm(at.R, l, m, radial, phase);
                    mat_t<dcmplx>& V=Vof(l);
                    for (size_t i=0;i<n;i++)
                        for (size_t j=0;j<n;j++) V(i,j)+=D*b[i]*std::conj(b[j]);
                }
            }
        }
        return pack(Vl);
    }

    const qcMesh::Mesh mesh=[&]{ qchem::report::Scope here("ppNonLocal");   // the mesh builder reports one level in
                                 return itsMeshMaker->Make(PPMeshParams(cl, sep)); }();
    const rvec3vec_t& R=mesh.Points();
    const rvec_t&     W=mesh.Weights();
    size_t npts=mesh.size();

    // The KB projector beta_p is COMPACTLY supported (localized at each atom), so at a large image reach most
    // images place the projector centre far outside the cell (contributing exp(-large)~0), and even a near
    // image touches the cell only within its support radius r_beta.  SCREEN both: (a) skip an image whose
    // projector centre cannot reach the mesh (bounding sphere), (b) skip a mesh point beyond r_beta.  The Bloch
    // orbital chi_i^k on the mesh (Eval, the dominant cost) is then needed ONLY at the surviving points, so it
    // is computed LAZILY.  Screening is at 1e-10 of the projector peak -> numerically exact (anchors unmoved),
    // and cuts this build ~5x (the 133-image Rcut=2a sum collapses to the ~dozen images that touch the cell).
    rvec3_t ctr(0,0,0); for (size_t k=0;k<npts;k++) ctr=ctr+R[k]; ctr=ctr/double(npts);
    double  rad=0.0;    for (size_t k=0;k<npts;k++) rad=std::max(rad, norm(R[k]-ctr));

    mat_t<dcmplx> Phi(npts,n,dcmplx(0.0));   // chi_i^k on the mesh; filled lazily at screened-in points only
    std::vector<char> havePhi(npts,0);
    auto PhiAt=[&](size_t k){ if (!havePhi[k]) { cvec_t v=Eval(R[k]); for (size_t i=0;i<n;i++) Phi(k,i)=v[i]; havePhi[k]=1; } };

    for (size_t a=0; a<cl->GetNumAtoms(); a++)
    {
        const Site& at=cl->Sites()[a];
        int Z=at.Z;
        for (size_t p=0; p<sep.Count(Z); p++)
        {
            int    l=sep.L(Z,p);
            double D=sep.Weight(Z,p);
            const double rBeta=BetaSupportRadius(sep,Z,p);   // projector support radius (screening cutoff)
            for (int m=-l; m<=l; m++)
            {
                cvec_t b(n, dcmplx(0.0));            // b_i = Sum_R e^{-ik.R} integral_cell chi_i^k* beta(.-(R_a-R))
                // D12: the PROJECTOR's own image set -- every R whose projector centre at_R - R can touch the mesh,
                // |R| <= rad + rBeta + |at_R - ctr| (triangle inequality).  It used to walk the ORBITAL reach's list,
                // which need not cover a projector support wider than that reach.
                std::vector<rvec3_t> projRc; cvec_t projPhase;
                BuildImages(itsCell, itsHomeOnly ? 0.0 : rad+rBeta+norm(at.R-ctr), itsk, itsTRIM, projRc, projPhase);
                for (size_t r=0; r<projRc.size(); r++)
                {
                    rvec3_t c=at.R-projRc[r];                // this image's projector centre
                    if (norm(c-ctr) > rad+rBeta) continue;       // (a) image too far to touch the mesh
                    BetaYlmField beta(c,sep,Z,p,l,m);
                    // The projector-image phase is CONJUGATED (e^{-ik.R}), NOT e^{+ik.R}.  b_i = <chi_i^k|beta_home>
                    // = integral_allspace chi_i^k* beta(.-tau_a); tiling all-space into home cells (int_all f =
                    // Sum_R int_home f(.+R)) and applying the Bloch law chi_i^k(r+R)=e^{ik.R}chi_i^k(r) puts
                    // e^{-ik.R} on conj(chi_i^k) against the R-shifted projector beta(.-(tau_a-R)).  At Gamma /
                    // half-integer k every phase is +-1 (self-conjugate) so this was inert -- the FIRST genuinely
                    // complex k (e.g. k=1/4) is where +ik.R halved the KB trace (Vnl 42->22) and over-bound.
                    dcmplx ph=std::conj(projPhase[r]);
                    for (size_t k=0;k<npts;k++)
                    {
                        if (norm(R[k]-c) > rBeta) continue;      // (b) mesh point beyond the projector support
                        double bw=beta(R[k])*W[k];
                        PhiAt(k);
                        for (size_t i=0;i<n;i++) b[i]+=ph*std::conj(Phi(k,i))*bw;
                    }
                }
                mat_t<dcmplx>& V=Vof(l);
                for (size_t i=0;i<n;i++)
                    for (size_t j=0;j<n;j++) V(i,j)+=D*b[i]*std::conj(b[j]);
            }
        }
    }
    return pack(Vl);
}

// Cache key: the molecular basis's geometry-aware ID pins the radials + centres (atom positions); the CELL
// matrix and its sizing box enter at full precision (CellGeometry::KeyFragment); k + the
// home-only mode + the density-grid cutoff distinguish the periodic block.
std::string GPW_Evaluator::IDFragment() const
{
    // Include the density-grid cutoff: the collocation tensor (Repulsion3C/Overlap3C) is built on that grid, so
    // the framework cache (keyed by BasisSetID) must distinguish GPW bases that differ only in densityEcut.
    // The T3 stream-fold state (§6b/T3.2): a folded evaluator collocates REDUCED tensors (completed by the
    // caller-side group-average), so folded and unfolded runs over the same geometry must never share
    // framework-cached tensor closures (measured: the A/B gate's second run silently replayed the first
    // run's unfolded closures until this key landed).
    const size_t sfold = itsFold ? itsFold->Order() : 0;   // the fold this block HOLDS (V-SYMOPS-ON-BASIS)
    return "|mol="+itsOrb->BasisSetID()
         +"|k="+KeyString(itsk)   // EXACT (2026-11-12): never a printed double
         +"|cell="+itsCell.KeyFragment()
         +(itsHomeOnly?"|home":"")
         +(sfold?"|sfold="+std::to_string(sfold):"")
         +"|dEcut="+(itsFFT_R_G_Grids?KeyString(itsFFT_R_G_Grids->Ecut()):std::string("0"))
         // The RASTER and the LADDER are grid facts too: two bases differing only in raster sampled V_loc long (and every key-cached grid
         // term) on different rasters, but shared one cache entry -- the grid audit's reference read the run's own V_long (2026-10-31).
         // The raster demands are GPWTolerances (rasterX ...), so the tolerance fragment below carries them.
         +(itsLadder->LadderFactor()==4.0 ? std::string() : "|ladder="+KeyString(itsLadder->LadderFactor()))
         +(itsTol==GPWTolerances{} ? std::string() : "|tol="+itsTol.KeyFragment());   // a non-default tolerance is a different basis for caching
}

} //namespace
