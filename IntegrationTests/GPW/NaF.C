// File: IntegrationTests/GPW/NaF.C  NaF rocksalt -- the sharp-F ionic multi-species cell (a=8.73, SR2 basis); the best CP2K-validated material (0.2 mHa).
//
// THE GRID (doc/TestSuitePlan.md §3): TEST(<Basis>_<Material>, <k>_[Grid]_[Fit]_[Sym]_[Spin]_[Occ]_[Machinery]_[Ansatz]_[Seed]_<Claim>)
// -- axis tokens in fixed order, the facade's defaults elided (k always named); the claim is CP2K (oracle anchor),
// Anchor (did-E-move), eq<Token> (a ONE-axis twin: this point equals the same point with that axis moved) or a
// property verb.  Tests are laid out in axis order.  `scripts/testgrid` renders the coverage table from these names.
//
//   GPW_NaF.Γ_Imp_Anchor
//   GPW_NaF.Γ_Becke_Imp_eqUni
//   GPW_NaF.Γ_Imp_eqColdStart       (coarse -> Restart onto the fine grid == a cold fine run)
//   GPW_NaF.Γ_Imp_eqExactResume     (same-grid Restart reproduces the converged state)
//   GPW_NaF.Γ_PathIsContinuous_Long (a SolidSession's 20-point displacement path has no jump: CalcNetworkReview gate (c))

#include "gtest/gtest.h"
#include <memory>
#include <vector>
#include <cmath>
#include <cstdlib>   // std::getenv/std::atof (the NaF mixing-tuning env knobs)
#include <complex>
#include <cstdio>
#include <fstream>   // /proc/self/statm (the RSS breadcrumb bisect)
#include <stdexcept>
#include <algorithm>
#include <functional>
#include <string>
#include <filesystem>
#include <iostream>
#include <chrono>       // steady_clock (the batch-density timing line)
#include <iomanip>      // setprecision (the order-parameter trajectory line)
#include <nlohmann/json.hpp>   // the eps gate's inline decks

import qchem.SCFCap;                             // IterationBudget: the convergence PANEL's budget (doc/SCFRobustnessPlan.md §4)
import qchem.UnitCell;                           // UnitCell, FCCUnitCell
import qchem.Lattice_3D;                         // Lattice_3D
import qchem.BasisSet;                           // Complex_BS, Real_BS
import qchem.BasisSet.Orbital_1E_IBS;            // Complex_OIBS (the overlap-spectrum diagnostic)
import qchem.BasisSet.PlaneWave.PlaneWave_IBS;   // PlaneWave_IBS (the seed's CD fit basis)
import qchem.BasisSet.Lattice.BasisSet;       // GPWFactory (the GPW basis container)
import qchem.BasisSet.Gaussian.Point.Factory;          // Gaussian::Factory, BasisSetData/Engine/Angular
import qchem.Outcome;                           // Outcome<Converged,SCFFailure> -- the facade's result
import qchem.SolidCalculation;                    // the NAMED periodic facade (Step 4 3/3)
import qchem.Tests.GPW_Harness;                   // THE HARNESS (IntegrationTests/GPW/Harness.C): Materials cells, gates, recipes, the XC probes
import qchem.Materials;                           // Materials::Get -- the cells come from src/Structure/Data/materials.json (row MD)
import qchem.ChargeDensity.DensitySampler;  // the XC sampling engine (its own module
                                                  // since 2026-09-08; .Internal. modules are
                                                  // never re-exported, so name it directly)
import qchem.BasisSet.G_FieldEvaluator;           // G_RasterTransform -- the uniform probe's own point count
import qchem.Mesh.Angular;                        // MakeAngular (the rotated-Lebedev bond-angle probe)
import qchem.Mesh;                                // qcMesh::MeshParams / UnitCellKind (the Becke XC quadrature)
import qchem.Mesh.XCPolicy;                       // BeckeXCParams / QuadratureMeshSharpness (the grid calibrations)
import qchem.SCFIterator;                        // cSCFIterator, SCFParams
import qchem.SCFParams;                          // SCFParams
import qchem.ChargeDensity.Seed;                 // SeedStrategy
import qchem.SCFAccelerator.Factory;              // the PUBLIC complex accelerator door (Step 4)
import qchem.WaveFunction;                       // cWaveFunction (the converged state)
import qchem.Energy;                             // EnergyBreakdown
import qchem.Symmetry.Irrep;                     // Irrep
import qchem.Symmetry.Spin;                      // Spin
import qchem.LASolver;                           // qchem::Ortho (Cholesky | Eigen | SVD -- basis orthogonalisation)
import qchem.BasisSet.Gaussian.Lattice.GPW_IBS;         // GPW_IBS (build a concrete block for the collocation diagnostic)
import qchem.BasisSet.GMap;              // PairProjection<dcmplx> (the collocation weight tensor); SymmetryDefects (§3 diagnostic)
import qchem.Deck;                                // deck::Run -- the eps gate runs the path rundeck and the GUI run
import qchem.Reporting;                           // the eps gate reads the run's XC-mesh policy row
import qchem.FormatGuard;   // FormatGuard
import qchem.Pseudopotential.GTH_Potentials;      // GetGTH, GTH_PP (the PP model, for the matrix-trace probe)
import qchem.Types;
import qchem.GeometryOptimizer;                   // GeometryOptimizer, CellWyckoffMap (the rocksalt cell relaxation)
import qchem.Matrix3D;                           // Matrix3D<double> (the fcc start cell)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
import qchem.Testing.Scratch;   // ScratchDir: every file a test writes (CleanCode D-TEST-TMP-LEAK)

using namespace qchem;
using BasisSet::Real_BS;
using BasisSet::Complex_BS;
using qchem::BasisSet::Gaussian::BasisSetData;

using namespace qchem::tests::gpw;   // the harness: Materials cells, gates, recipes, probes (IntegrationTests/GPW/Harness.C)


// (4) MULTI-SPECIES GPW: ionic NaF (rocksalt = FCC + 2-atom basis) at Gamma, driven by the multi-species
// Ham_PW_DFT ctor ({{"Na",1},{"F",7}}).
// Valance basis for Na generated from all electrton atom caluclations (BasisSetData/valence_lowq.bsd) 
// looks like     s={0.03.0.086,0.245,0.7,2.0}, p={0.05, 0.3}
// The diffuse exponents s={0.03.0.086} simply don't work in a lattice context.  The overlap is singular.  Auto trimming
// the basis using eeigen instead choleslky decomposition also simply doe not work.  The only option is to tell the
// user to drop thos diffuse basis function.  If use the BasisSetData::VALENCE_LOWQ_SR2 the calculation converges nicely
// with some help from DIIR/GDM/Kerker-mixing.
// Also work noting is the sharp F basis function with exponent 40Ha. THis motivated a ladder of grids to which basis 
// function pairs are assigned bases on thier exponents.  
// There is also a challange for the integration grids used for Vxc fitting.  It is anticipated that using a non-uniform unit Becke/Voronoi-polyhedra grid will allow
// for rapid integration of diffuse basis function will make this run even more efficient. 
// The ideal minimum densityEcut=2*40Ha=80Ha based on the F max exponent.  40 converges to a lower E_total but otherwise converged nicely.
// Explicit densityEcut= 40 = SUB-FLOOR: warns, and the ball's own raster aliases there (-43 mHa)
TEST(GPW_NaF, Γ_Imp_Anchor)   // RE-ENABLED 2026-09-15: 15 s, converged in 23 iterations -- the GPW x NaF row's first standing anchor
{
    // THE NaF ORACLE ANCHOR (doc/GPWPlan.md: 0.10-0.19 mHa vs CP2K on this basis, tight-eps + converged density).
    // The committed production recipe (NaFOptions/NaFGates), SR2 basis, Γ -- the arm doc/Benchmark.md times and
    // the CP2K decks (naf_gpw_sr2_diag.inp / naf_gpw_sr_tight.inp, no &KPOINTS) compute.  The k-mesh, span,
    // ecut, ladder, alpha, smearing and penalty knobs this test used to read from NAF_* env vars are the
    // campaign INSTRUMENT's and go with it to the probe binary (doc/TestSuitePlan.md §8).
    const Material naf=qchem::Materials::Get("NaF_rocksalt");
    const Lattice_3D lat=LatticeOf(naf);
    RunOptions o=NaFOptions(naf, "NaF GPW Gamma");
    o.imposeSymmetry=true;   // V1.30: was the DEFAULT; now stated, because an imposition you did not ask for is invisible in the result
    o.quadratureMesh          = qcMesh::BeckeXCParams(20,2,24);   // BELOW the calibrated default (nR 40, degree 29): this anchor's number only, never a curvature (OpenWork "A curvature needs an XC-MESH ladder")
    SolidQuadratureMesh(o).cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Becke);
    SCFParams par=NaFGates(); par.StartingRelaxRo=0.25; par.MergeTol=1e-4;
    GpwReport report("NaF "+o.label, par.Verbose);
    o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisNaFSR2(*naf.cell), o)).TakeValue(); (void)calc->Converge();
    auto R=calc->Result();
    ASSERT_TRUE(R) << Why(R);
    EXPECT_NEAR(R->TotalCharge(), 8.0, 1e-6);           // 1 (Na) + 7 (F) valence electrons, conserved
    EXPECT_NEAR(R->Energy(), -24.4304, 0.01);           // did-E-move anchor at Γ (CP2K agrees to 0.2 mHa, doc/GPWPlan.md)
}

// THE CRYSTAL DENSITY ON A WHOLE BOX AT ONCE (lane G 2026-12-01, the GUI's 80³ field sample): the batch op(rs) of the converged density
// (each k-block: the basis's own batch Phi table, Phi*D, threaded over point chunks) is the pointwise op(r), point by point, to roundoff.
// Pointwise was the GUI's only route: one serial basis evaluation per point, 25 s for NaF's 80³ whatever the thread count.
TEST(GPW_NaF, Γ_Imp_BatchDensityIsPointwise)
{
    const Material naf=qchem::Materials::Get("NaF_rocksalt");
    const Lattice_3D lat=LatticeOf(naf);
    RunOptions o=NaFOptions(naf, "NaF GPW Gamma batch density");
    o.imposeSymmetry=true;
    o.quadratureMesh          = qcMesh::BeckeXCParams(20,2,24);   // the anchor's cheap mesh: this test is about sampling the answer, not its energy
    SolidQuadratureMesh(o).cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Becke);
    SCFParams par=NaFGates(); par.StartingRelaxRo=0.25; par.MergeTol=1e-4;
    o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisNaFSR2(*naf.cell), o)).TakeValue(); (void)calc->Converge();
    auto R=calc->Result();
    ASSERT_TRUE(R) << Why(R);
    const ScalarFunction<double>& rho=R->Density();
    const size_t n=40; const double a=8.73;                  // the conventional cube's edge (bohr), n points along each side, periodic (no end point)
    rvec3vec_t rs(n*n*n);
    for (size_t i=0,q=0;i<n;i++) for (size_t j=0;j<n;j++) for (size_t k=0;k<n;k++) rs[q++]=rvec3_t(a*i/n, a*j/n, a*k/n);
    using clock=std::chrono::steady_clock;
    // An untimed pass first: the first evaluation pays a one-time warm-up (~0.4 s here) whichever route runs it, which would otherwise
    // be billed to the route timed first (it read as a 1.7x serial "slowdown" of the batch, 2026-12-01).
    (void)rho(rs);
    const auto t0=clock::now();
    rvec_t pointwise(rs.size());
    for (size_t q=0;q<rs.size();q++) pointwise[q]=rho(rs[q]);
    const auto t1=clock::now();
    const rvec_t batch=rho(rs);
    const auto t2=clock::now();
    ASSERT_EQ(batch.size(), rs.size());
    double worst=0.0, peak=0.0;
    for (size_t q=0;q<rs.size();q++) { worst=qchem::NanMax(worst, std::abs(batch[q]-pointwise[q])); peak=qchem::NanMax(peak, std::abs(pointwise[q])); }
    const double sp=std::chrono::duration<double>(t1-t0).count(), sb=std::chrono::duration<double>(t2-t1).count();
    std::cout << "[batch density] " << rs.size() << " points: pointwise " << std::setprecision(3) << sp << " s, batch " << sb << " s ("
              << sp/sb << "x); max |batch - pointwise| = " << worst << " of peak rho " << peak << std::endl;
    EXPECT_GT(peak, 0.1) << "the box sees the ions' density";
    EXPECT_LT(worst, 1e-12*peak) << "the batch is the pointwise density, reordered sums only";
}


// INCREMENTAL CONVERGENCE ON A HARD MATERIAL (D-NAFGRID, user 2026-10-02: "very important ... well tested, and on a
// hard material like NaF").  NaF is the stress case for a restart: the sharp F pseudopotential and the diffuse Na
// valence basis make it easy to land in the wrong state after a perturbation -- the old raw-iterator version of this
// test (GPW_NaF.DISABLED_Γ_GridContinuation) recorded a transferred seed PINNING AN EXCITED STATE (-23.68 against
// -24.43 Ha).  So: converge a CHEAP coarse density grid, save, and Restart onto the production grid.  Same orbital
// basis, same recipe as Γ_Imp_Anchor; only densityEcut (and, for the coarse stage, the alias-free raster the sub-floor
// Ecut=40 needs) differs.  One fixture, built once: the coarse state, the cold fine reference, and the fine state.
namespace
{
struct NaFRestartFixture
{
    std::shared_ptr<qchem::testsupport::ScratchDir> dir;   // the two states' directory, removed when the fixture goes at process exit
    std::string coarsePath, finePath;
    double      coldEnergy=0.0, coarseEnergy=0.0;
    size_t      coldIterations=0;
    std::shared_ptr<const SolidSetup> fineSetup;   //!< the cold fine run's setup, its rasters as its pilot sized them
    bool        ok=false;
    std::string why;
};
RunOptions NaFAnchorOptions(const Material& naf, const std::string& label)
{
    RunOptions o=NaFOptions(naf, label);
    o.imposeSymmetry=true;
    o.quadratureMesh          = qcMesh::BeckeXCParams(20,2,24);   // BELOW the calibrated default (nR 40, degree 29): this anchor's number only, never a curvature (OpenWork "A curvature needs an XC-MESH ladder")
    SolidQuadratureMesh(o).cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Becke);
    return o;
}
SCFParams NaFAnchorParams() { SCFParams par=NaFGates(); par.StartingRelaxRo=0.25; par.MergeTol=1e-4; return par; }

const NaFRestartFixture& NaFRestart()
{
    static const NaFRestartFixture f=[]
    {
        NaFRestartFixture r;
        const Material naf=qchem::Materials::Get("NaF_rocksalt");
        const Lattice_3D lat=LatticeOf(naf);
        // PER PROCESS (a ScratchDir names its process): ctest runs Γ_Imp_eqColdStart and Γ_Imp_eqExactResume as separate processes, in
        // parallel, each building this fixture -- a shared name let one restart from the other's half-written file (2026-10-21).
        r.dir=std::make_shared<qchem::testsupport::ScratchDir>("NaFRestartFixture");
        r.coarsePath=r.dir->File("naf_restart_coarse.h5");
        r.finePath  =r.dir->File("naf_restart_fine.h5");
        {   // the CHEAP coarse stage: Ecut=40 is SUB-FLOOR (below C*alpha_max=80), so it needs a finer raster than its ball's own --
            // stated (accuracy 0): x 16, twice the ball's G_N (C2 step 3)
            RunOptions o=NaFAnchorOptions(naf, "NaF restart coarse");
            o.solid.densityEcut=40.0;
            o.accuracy.eps=0.0;
            o.solid.tolerances.rasterX=o.solid.tolerances.vlocRasterX=o.solid.tolerances.xcRasterX=16.0;
            o.saveStateTo=r.coarsePath;
            o.scf=NaFAnchorParams(); auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisNaFSR2(*naf.cell), o)).TakeValue(); (void)calc->Converge();
            auto R=calc->Result();
            if (!R) { r.why="coarse: "+Why(R); return r; }
            r.coarseEnergy=R->Energy();
        }
        {   // the COLD fine reference (what Γ_Imp_Anchor runs), also saved for the exact-resume claim
            RunOptions o=NaFAnchorOptions(naf, "NaF restart cold fine");
            o.saveStateTo=r.finePath;
            o.scf=NaFAnchorParams(); auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisNaFSR2(*naf.cell), o)).TakeValue(); (void)calc->Converge();
            auto R=calc->Result();
            if (!R) { r.why="cold fine: "+Why(R); return r; }
            r.coldEnergy=R->Energy(); r.coldIterations=R->IterationCount();
            r.fineSetup=calc->SizedSetup();   // the PRODUCTION grid, as this run's pilot sized it (C2 step 3): what the coarse state restarts onto
        }
        r.ok=true;
        return r;
    }();
    return f;
}
} // namespace

// CLAIM: converge coarse, Restart onto the fine grid, and land on the SAME ground state a cold fine run reaches --
// not an excited-state pin, not the -40 Ha basin.  The first iterate is judged too: the whole point of the seed is
// that the fine SCF STARTS near the answer (a count of iterations is the accelerator's business, SolidState.C).
TEST(GPW_NaF, Γ_Imp_eqColdStart_Panel)   // PANEL case 2 (regime 5, WARM coarse -> fine): the fine stage's budget
{
    const NaFRestartFixture& f=NaFRestart();
    ASSERT_TRUE(f.ok) << f.why;
    qchem::IterationBudget budget(5, "NaF coarse -> fine restart, the fine stage (regime 5; 3 and 4 measured 2026-10-29)");
    EXPECT_NEAR(f.coarseEnergy, -24.4357, 0.01) << "the coarse seed stage must itself be the physical fixed point";
    const Material naf=qchem::Materials::Get("NaF_rocksalt");
    const Lattice_3D lat=LatticeOf(naf);
    RunOptions o=NaFAnchorOptions(naf, "NaF restart fine");          // auto densityEcut = the production grid
    ASSERT_EQ(o.accelerator, qchem::SCFAccelerators::Type::Ladder);        // the production recipe; Restart enters at GDM
    std::vector<double> E;
    // Onto the cold fine run's SIZED setup (C2 step 3): its rasters are the production grid's, so the claim -- the first fine iterate is
    // already the answer -- is about the restart, not about a pilot re-sizing from the ball's rasters.
    ASSERT_TRUE(f.fineSetup);
    auto c=qchem::SolidCalculation::Restart(f.coarsePath, f.fineSetup, NaFAnchorParams(),
                                            [&E](const qchem::SCFIterator::IterationRow& p){ E.push_back(p.eb.GetTotalEnergy()); });
    ASSERT_TRUE(c) << (c ? std::string() : c.Error().details);
    auto R=(*c)->Result();
    ASSERT_TRUE(R) << Why(R);
    ASSERT_FALSE(E.empty());
    EXPECT_NEAR(R->TotalCharge(), 8.0, 1e-6);
    EXPECT_NEAR(R->Energy(), f.coldEnergy, 1e-4) << "the restarted run reached a different state than the cold fine run";
    EXPECT_NEAR(R->Energy(), -24.4304, 0.01) << "and it is the banked NaF anchor";
    // THE LADDER ENTERS AT ITS GDM RUNG on a restart (user 2026-10-21).  MEASURED 2026-10-02 before that: from the
    // coarse density the fine run STARTS 4e-8 Ha from the answer and GDM converges in 2 iterations, while the Ladder's
    // DIIS+Kerker rung stepped away (1.5e-4) and took 12 (cold fine run: 21).  A restart whose density moved MORE
    // (geometry, U) is unmeasured.
    // RE-MEASURED 2026-10-23 after the V_short operator-image fix (BuildOpTerms): the first fine iterate is now 2.3e-6 Ha from the
    // cold fine answer (was 4e-8) -- NOT convergence slop (seeds converged to Δρ/N 1e-6 gave the same 2.27e-6); the coarse grid's
    // fixed point sits further from the fine one than before.  Still 65x closer than the DIIS rung's 1.5e-4, and the final energy
    // matches the cold run to 1e-8.  Why the gap grew is open (OpenWork §3 "MnO accuracy", the V_short fix entry).
    EXPECT_LT(std::abs(E.front()-f.coldEnergy), 1e-5) << "the first fine iterate should already be (nearly) the answer";
    EXPECT_LE(R->IterationCount(), 4u) << "the coarse seed must save iterations on the fine grid (measured 2; cold fine run 21)";
}

// CLAIM: the SAME grid resumes EXACTLY -- Restart from the converged fine state reproduces its energy and needs
// (almost) no iterations.  The control for the claim above: if this fails the file round-trip is lossy on a hard
// material, and the grid-continuation result means nothing.
TEST(GPW_NaF, Γ_Imp_eqExactResume_Panel)   // PANEL case 1 (regime 4, exact resume)
{
    const NaFRestartFixture& f=NaFRestart();
    ASSERT_TRUE(f.ok) << f.why;
    qchem::IterationBudget budget(3, "NaF exact resume (regime 4)");
    const Material naf=qchem::Materials::Get("NaF_rocksalt");
    const Lattice_3D lat=LatticeOf(naf);
    RunOptions o=NaFAnchorOptions(naf, "NaF restart exact");
    ASSERT_EQ(o.accelerator, qchem::SCFAccelerators::Type::Ladder);        // the production recipe; Restart enters at GDM
    std::vector<double> E;
    // Onto the cold fine run's SIZED setup, as above: a fresh Resolve is the ball's auto grid, which the saved state is not a fixed point of.
    ASSERT_TRUE(f.fineSetup);
    auto c=qchem::SolidCalculation::Restart(f.finePath, f.fineSetup, NaFAnchorParams(),
                                            [&E](const qchem::SCFIterator::IterationRow& p){ E.push_back(p.eb.GetTotalEnergy()); });
    ASSERT_TRUE(c) << (c ? std::string() : c.Error().details);
    auto R=(*c)->Result();
    ASSERT_TRUE(R) << Why(R);
    ASSERT_FALSE(E.empty());
    // THE LADDER'S GDM RUNG (user 2026-10-21: a restart enters there).  MEASURED 2026-10-02, before that: from the same
    // file the Ladder's DIIS rung + Kerker(alpha=.25) STEPPED the density before the first energy was read -- first
    // iterate 1.3e-4 Ha off the saved state, 4 DIIS iterations until |dE/E|<1e-6 handed off to GDM, 9 in all -- whereas
    // GDM starts at the answer (4e-10) and converges in 2.  The saved state was never the problem.
    EXPECT_NEAR(E.front(), f.coldEnergy, 1e-7) << "the first iterate of an exact resume is the saved state";
    EXPECT_LE(R->IterationCount(), 3u) << "an exact resume on the Ladder's GDM rung starts converged";
    EXPECT_NEAR(R->Energy(), f.coldEnergy, 1e-7);
}


// The SHARP-FIELD leg of the gate (the plan names DISABLED_NaFRocksaltGamma as the stress case: the F-
// anion makes sharp peaks in rho and V_xc, and its diffuse basis is what the Becke grid exists for).
// DISABLED like the parent NaF anchor -- it is a long run (the full NaF convergence recipe at a
// matrix-grade densityEcut=160 reference, plus two Becke term evaluations); run it by hand with
// --gtest_also_run_disabled_tests when touching the XC quadrature.
TEST(GPW_NaF, Γ_Becke_Imp_eqUni)   // RE-ENABLED 2026-09-15: 24 s, Becke internally converged on the sharp-F system
{
    const Material naf=qchem::Materials::Get("NaF_rocksalt");
    const Lattice_3D lat=LatticeOf(naf);

    // The committed NaF production recipe (DISABLED_NaFRocksaltGamma) at PRODUCTION grids (auto Ecut=80,
    // the ball's own raster): the SCF only supplies the density; the comparison itself carries the reference-grade work.
    // MEASURED ATTRIBUTION (2026-07-30): vs the SAME Becke B40 matrix, the uniform reference gave
    //   the ball's own raster, Ecut=160: max|U-B|=1.55e-1      (the production raster's sharp-F element error)
    //   a raster at twice G_N, Ecut=160: max|U-B|=1.89e-2      (8x better -- most of the gap was the ball raster's)
    // with dExc tiny throughout (1.6e-4 / 1.3e-5) -- the discrepant elements carry no rho weight.  So on a
    // sharp-F system the UNIFORM raster is not element-converged at practical Ecut, which is this grid's
    // reason to exist; the gate here is Becke INTERNAL convergence (B40 vs a 2x-refined B80) plus the
    // energy-level agreement with the uniform route.
    RunOptions o=NaFOptions(naf, "NaF Becke gate");
    o.imposeSymmetry=true;   // V1.30: was the DEFAULT; now stated, because an imposition you did not ask for is invisible in the result
    GpwReport report("NaF "+o.label, false);
    o.scf=NaFGates(); auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisNaFSR2(*naf.cell), o)).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->Result()) << Why(calc->Result());
    EXPECT_NEAR(calc->Result()->TotalCharge(), 8.0, 1e-6);
    const GpwHandles h=Handles(*calc);

    auto st=lat.GetStructure();
    XCProbe U  =UniformXCProbe(h, st);
    XCProbe B40=BeckeXCProbe(h, st, "B40", qcMesh::BeckeXCParams());
    XCProbe B80=BeckeXCProbe(h, st, "B80", qcMesh::BeckeXCParams(/*nRadial*/80, /*mhlAlpha*/1.0, /*L*/29));
    EXPECT_NEAR(B40.Exc, U.Exc, 2e-3);               // energy-level agreement with the uniform route
    EXPECT_NEAR(B40.rhoLost, 0.0, 5e-3);
    DiffXC(U,B40);                                    // report-only: the uniform raster's element error
    EXPECT_LT(DiffXC(B40,B80), 2e-3) << "Becke V_xc not internally converged on the sharp-F system";
}


// CLAIM (D-BECKE-ENERGY-AUDIT, controller 2026-11-24; user: "I was playing eps and becke grid would not budge"): an LDA ENERGY run on the Becke
// mesh its facade chose (quadratureMesh unstated) sizes that mesh FROM EPS, and its policy row says so.  The solid now takes the molecule's rule
// (qcMesh::BeckePilotRoleOf: unstated climbs, stated is audited) on every run, not only a geometry run or a GGA; until then an LDA energy run
// kept (40, L29) whatever eps said -- on MnO FM that mesh was 161 uHa low at its own D (OpenWork §3 "Becke vs uniform XC").
// MEASURED 2026-11-24 (rundeck, `~/Code/qchem6-runs/NaF/laneB_becke_eps/`): eps 1e-4 and 1e-5 settle on (40, L29) (radial |dE_xc| 1.44e-5
// against 2e-5 at 1e-5), 5e-6 climbs to (60, L29) in one raise, 1e-6 to (60, GL41) in three.  Two arms here, ~2 + ~3.5 min.
TEST(GPW_NaF, Γ_Imp_EnergyRunSizesItsBeckeMeshFromEps_Long)
{
    namespace fs=std::filesystem;
    auto run=[](double eps)
    {
        const nlohmann::json deck={
            {"structure","NaF_rocksalt"}, {"kmesh",{1,1,1}}, {"basis",{{"data","VALENCE_LOWQ_SR2"}}}, {"seed","IonicSAD"},
            {"ortho","CholeskyPivoted"}, {"orthoTol",1e-4}, {"accelerator","Ladder"}, {"imposeSymmetry",true}, {"accuracy",eps},
            {"xc",{{"mesh",{{"cellKind","Becke"}}}}},   // the KIND stated, the recipe sized by eps (since selector A an unstated mesh tries uniform first)
            {"scf",{{"NMaxIter",100},{"minDeltaRhoPerElectron",1e-7},{"minFD",2e-8},{"minDeltaE","off"},{"minDeltaFD","off"},{"minVirial","off"}}}};
        qchem::deck::RunSpec spec; qchem::deck::FromJson(deck, spec);
        qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
        const fs::path dir=scratch.Path()/("qchem_it_naf_becke_eps");
        fs::remove_all(dir);
        qchem::deck::Provenance pv; pv.codeVersion="it";
        const auto out=qchem::deck::Run(spec, pv, dir);
        fs::remove_all(dir);
        EXPECT_TRUE(out.converged) << "eps " << eps << ": " << out.summary;
        const auto rows=QuadratureMeshRows("NaF_rocksalt");
        EXPECT_EQ(rows.size(), 1u) << "eps " << eps << ": one XC-mesh policy row";
        if (rows.empty()) return std::string();
        EXPECT_EQ(rows[0]["name"], "SolidQuadratureMeshSettled") << rows[0].dump();
        EXPECT_EQ(rows[0]["verdict"], "choose");
        const std::string decided=rows[0]["decided"];
        std::cout << "[eps gate] eps " << eps << ": " << decided << std::endl;
        return decided.substr(0, decided.find(" (entered at"));   // the mesh it settled on
    };
    const std::string loose=run(1e-5), tight=run(5e-6);
    // The entry rung meets eps 1e-5 (measured 2026-11-24, lane B).  The angular look-ahead (50d12d89a) raised it to L35 from 2026-12-04 to
    // 2026-12-08: L29 vs L35 |dE_xc| 1.85e-6, then L35 vs GL L41 2.54e-6 across the rule-family switch, r 1.37 read as a divergent tail.  The
    // chain estimate (lane A, OpenWork §3A, History5) looks one more rung past while the measured part meets the target: GL L41 vs L47 6.5e-7,
    // estimate 5.3e-6, and L29 settles at the kNaFBeckeE_eps1e5 energy.  The short twin: UTMesh
    // BeckeClimb.ARatioAboveOneAcrossARuleFamilySwitchLooksFurtherWhileTheMeasuredPartMeetsTheTarget.
    EXPECT_NE(loose.find("nR=40, L=29"), std::string::npos) << "eps 1e-5 keeps the entry rung (radial 1.44e-5, angular 5.3e-6 against 2e-5): " << loose;
    EXPECT_NE(loose, tight) << "a tighter eps moves the Becke mesh on an LDA energy run";
    EXPECT_EQ(tight.find("nR=40"), std::string::npos) << "eps 5e-6 raises the radial axis (measured (60, GL L41) 2026-12-08): " << tight;
}


// CLAIM (selector A, user ruling 2026-11-25 relayed: "I agree for 1. uniform first for LDA energy runs"; gate ruled by the controller the same
// day): an ENERGY run with its XC mesh unstated tries the uniform route first (policy SolidXCRoute), and where lane A's one-arm L0 demand
// (qchem.RasterPilotXC) can meet eps there, the pilot SETTLES on uniform, files no switch, and reaches the Becke route's energy to eps (pin 10,
// the two routes judged against each other).  The switch itself is gated on Si (GPW_Si.k222_Imp_EnergyRunSwitchesToBeckeWhenUniformStalls_Long).
// HISTORY: on main 6002b2492 the uniform raster XC read 1.2e-4, 7.0e-5, 5.3e-5, 2.6e-5 over rounds 0-3 with no L0 knob and ended over, so
// this case was the switch's gate; under lane A's L0 demand (main 8b37c715f) it reads 8.1e-4, 1.6e-4, 1.4e-5 at L0 x 4.0, 8.4, 18.9 and
// settles (`~/Code/qchem6-runs/anchors/selA/naf5_A.r2.log`, 123 s against the Becke route's 46 s: the cost-predictor row, OpenWork §4).
//! NaF Γ (this deck) on the Becke route at eps 1e-5, its kind stated alone, settled at its (40, L29) entry: the energy the uniform route must
//! reach.  MEASURED 2026-11-28 on main 8b37c715f + selector A (`~/Code/qchem6-runs/anchors/selA/naf5_Bk.r2.log`; -24.43107413 on main fb77).
constexpr double kNaFBeckeE_eps1e5=-24.4310716159;
TEST(GPW_NaF, Γ_Imp_EnergyRunSettlesOnUniform_Long)
{
    namespace fs=std::filesystem;
    const nlohmann::json deck={
        {"structure","NaF_rocksalt"}, {"kmesh",{1,1,1}}, {"basis",{{"data","VALENCE_LOWQ_SR2"}}}, {"seed","IonicSAD"},
        {"ortho","CholeskyPivoted"}, {"orthoTol",1e-4}, {"accelerator","Ladder"}, {"imposeSymmetry",true}, {"accuracy",1e-5},   // NO xc mesh
        {"scf",{{"NMaxIter",100},{"minDeltaRhoPerElectron",1e-7},{"minFD",2e-8},{"minDeltaE","off"},{"minDeltaFD","off"},{"minVirial","off"}}}};
    qchem::deck::RunSpec spec; qchem::deck::FromJson(deck, spec);
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_it_naf_xc_uniform");
    fs::remove_all(dir);
    qchem::deck::Provenance pv; pv.codeVersion="it";
    const auto out=qchem::deck::Run(spec, pv, dir);
    fs::remove_all(dir);
    ASSERT_TRUE(out.converged) << out.summary;
    ASSERT_TRUE(out.energy);
    auto named=[](const std::string& n)
    {
        std::vector<qchem::report::json> r;
        for (const auto& x : QuadratureMeshRows("NaF_rocksalt", n)) if (x["name"]==n) r.push_back(x);
        return r;
    };
    const auto route=named("SolidXCRoute"), switched=named("SolidXCRouteSwitched");
    ASSERT_EQ(route.size(), 1u) << "the setup files its XC route once";
    EXPECT_NE(route[0]["decided"].get<std::string>().find("uniform XC route"), std::string::npos) << route[0].dump();
    EXPECT_NE(route[0]["reason"].get<std::string>().find("FIXED rule"), std::string::npos) << "the row says the rule is not a cost prediction: " << route[0].dump();
    EXPECT_TRUE(switched.empty()) << "the L0 demand meets eps on uniform, so the pilot does not switch: " << (switched.empty() ? "" : switched[0].dump());
    EXPECT_NEAR(*out.energy, kNaFBeckeE_eps1e5, 2e-5) << "the energy the Becke route reaches at this eps (target eps x 2 atoms)";
}

// CLAIM (user ruling 2026-11-01, pin 31): a geometry point with NO XC-mesh choice -- quadratureMesh Auto -- takes the atom-centred Becke mesh and
// its pilot sizes that mesh on the nested ladder (qcMesh::BeckeAngularRungAbove, BeckeRadialRungAbove) to max|dH_xc| <= eps per element; gated by an INDEPENDENT
// audit two rungs above the settled mesh.  The egg-box cannot gate this (the mesh moves with the atoms); the nested ladder is the gate.
// Why the default recipe is not enough here: lane B's NaF/LiF curvature (2026-11-01) -- (20, 2, 24), the path test's mesh below, was 4-10x
// wrong on a 0.1 bohr curvature, and (40, 2, 36) brought both crystals to CP2K per term (NaF dExc -3.08e-4 vs -3.09e-4).  MEASURED 2026-11-01:
// rung differences 1.0e-4 (40/29 vs 60/35 -- the default is 10x over), 1.8e-5 (60/35 vs 80/41 GL), 2.3e-6 (80/41 vs 100/47); settles on
// 80/41 in 3 rounds, 5 re-convergence iterations; against 120/53 it reads 2.7e-6.  ~520 s serial.
TEST(GPW_NaF, Γ_GeometryRunSizesItsBeckeMesh_Long)
{
    const Material naf=qchem::Materials::Get("NaF_rocksalt");
    RunOptions o=NaFOptions(naf, "NaF geometry XC mesh");
    o.imposeSymmetry=false;
    o.solid.quadratureMeshSymmetric=false;
    o.quadratureMesh=qcMesh::MeshParams{.cellKind=qcMesh::UnitCellKind::Auto};
    SCFParams par=NaFAnchorParams(); par.MinΔρPerElectron=1e-6;
    const GaussianBasisRecipe sr2{.data=BasisSetData::VALENCE_LOWQ_SR2};
    qchem::SolidSession pes(SolidSetup::Resolve(LatticeOf(naf), sr2, o), {SCFStage{par, o.accelerator}});
    const PESGeometry ref=pes.Reference();
    auto P=pes.ConvergeAt(ref.cell, ref.R);
    ASSERT_TRUE(P) << P.Error().details;
    const SolidCalculation& c=*pes.Current();
    const qcMesh::MeshParams xc=c.ResolvedQuadratureMesh();
    ASSERT_EQ(xc.cellKind, qcMesh::UnitCellKind::Becke) << "a geometry run's XC follows the atoms";
    EXPECT_TRUE(c.PilotCost().settled);
    const qcMesh::BeckeLadderCalibration cal;   // two rungs up on the angular axis, one on the radial
    const auto A=c.MeshAudit(*qcMesh::BeckeRadialRungAbove(*qcMesh::BeckeAngularRungAbove(*qcMesh::BeckeAngularRungAbove(xc, cal), cal)));
    ASSERT_TRUE(A) << A.Error().Summary();
    double dXC=0.0;
    for (const auto& t : A->terms) if (t.entries=="Exc") dXC=std::max(dXC, t.maxAbsΔH);
    std::cout<<"[XC mesh] settled nR="<<xc.nRadial<<" L="<<xc.angularDegree<<"  max|dH_xc| two rungs up "<<dXC<<std::endl;
    EXPECT_GT(dXC, 0.0) << "the audit compared two different meshes";
    EXPECT_LE(dXC, o.accuracy.eps) << "max|dH_xc| against a mesh two rungs finer";
}

// (The pre-facade grid-continuation test, DISABLED_Γ_GridContinuation -- raw SolidSCFIterator ctors, ~15 GC_* env
// knobs -- was DELETED 2026-10-02 (D-NAFGRID): its basin-avoidance premise (the direct fine run diving to -40 Ha) no
// longer reproduces, and its incremental-convergence claim lives in Γ_Imp_eqColdStart / Γ_Imp_eqExactResume above.
// History: doc/Records/OpenWork_History*.md, doc/OldPlans/GPWPlan.md §0e.)

// CLAIM (doc/CalcNetworkReview.md §5 step 8, gate (c)): the potential energy surface is CONTINUOUS along a displacement path.  A
// SolidSession walks F through 20 points of a Γ optical-phonon path, each point seeded from the previous one's density, every point
// on the basis the setup FROZE at the reference (the recipe's trim, never re-decided per step).  A re-trim, a re-folded group, a
// carried density that lands in another basin, or a stale geometry term would each show as a JUMP.  The jump measure is the FIFTH
// difference: on a smooth anharmonic curve the k-th differences fall geometrically with k (measured here: Δ³ 4.5e-7, Δ⁴ 1.0e-7,
// Δ⁵ 2.0e-8 Ha), while a step s at one point shows in Δ⁵ as up to 10 s -- so 1e-7 catches any jump of ~1e-8 Ha.  (A third
// difference conflates the jump with the curve's own E'''h³, which is 4.5e-7 at the path's ends.)  The path is symmetric about the
// site, and rocksalt's mirror through F makes E(+δ) = E(−δ) -- a second invariant that a path walked in ONE direction (carry from
// −δ toward +δ) has to meet.  CAUGHT (2026-10-30, the claim's first run): a free run's XC mesh was built invariant under the group
// DETECTED at each geometry -- 48 ops on the site, 8 off it -- so the mesh switched along the path: mirror 1.7e-5 Ha, Δ⁵ 5.9e-6;
// a SolidSession now requires the plain atom-centred mesh (RunOptions::quadratureMeshSymmetric=false): 5e-10 and 2.0e-8.
// NOT claimed: that the site is a minimum.  With GTH-q1 Na it is not, in CP2K either (a weak maximum, E'' ≈ -0.005 Ha/bohr² at k222
// on a resolved grid; q9 Na gives +0.029 ours / +0.028 CP2K on the same basis) -- doc/OpenWork.md "A light-PP ion has NO restoring
// force on its site".  (The -0.03 once quoted here was this run's raster egg-box: its rigid-translation control moves E 1e-5.)
TEST(GPW_NaF, Γ_PathIsContinuous_Long)
{
    const Material naf=qchem::Materials::Get("NaF_rocksalt");
    RunOptions o=NaFOptions(naf, "NaF PES path");
    o.imposeSymmetry=false;   // a displaced F lowers the group: an imposed session throws on it: a displaced-atom driver runs a lower-group setup
    o.solid.quadratureMeshSymmetric=false;  // ... and a free session's XC mesh must not follow the group detected at each point (see above)
    o.quadratureMesh          = qcMesh::BeckeXCParams(20,2,24);   // BELOW the calibrated default: the CONTINUITY claim only -- a site curvature on it is 4-10x off (LiF/NaF, OpenWork "A curvature needs an XC-MESH ladder")
    SolidQuadratureMesh(o).cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Becke);
    o.solid.densityEcut     = 80.0;   // STATED, the old auto ball (2 alpha_max): the pilot would double it (Hartree 1.9e-2 over at 80 Ha) and the 20 serial points cost 2574 s, not ~600 -- the CONTINUITY claim does not need the ball converged, only fixed along the path
    SCFParams par=NaFAnchorParams(); par.MinΔρPerElectron=1e-6;
    const GaussianBasisRecipe sr2{.data=BasisSetData::VALENCE_LOWQ_SR2};
    qchem::SolidSession pes(SolidSetup::Resolve(LatticeOf(naf), sr2, o), {SCFStage{par, o.accelerator}});
    const PESGeometry ref=pes.Reference();
    const auto f=std::find(ref.Z.begin(), ref.Z.end(), 9);
    ASSERT_NE(f, ref.Z.end());
    const size_t iF=f-ref.Z.begin();

    constexpr size_t N=20;
    constexpr double h=0.01;   // bohr, Cartesian x; the path runs δ = -0.095 ... +0.095
    std::vector<double> E(N), d(N);
    std::vector<size_t> it(N);
    for (size_t i=0;i<N;i++)
    {
        d[i]=(double(i)-0.5*(N-1))*h;
        std::vector<rvec3_t> R=ref.R;
        R[iF].x+=d[i];
        auto P=pes.ConvergeAt(ref.cell, R);
        ASSERT_TRUE(P) << "δ=" << d[i] << ": " << P.Error().details;
        E[i]=P->energy; it[i]=P->iterations;
        std::cout << "[PES path] δ=" << std::setw(7) << d[i] << "  E=" << std::setprecision(12) << E[i] << "  iterations=" << it[i] << std::endl;
    }
    for (size_t i=0;i<N/2;i++)
        EXPECT_NEAR(E[i], E[N-1-i], 1e-7) << "the mirror through F: E(δ) == E(-δ) at δ=" << d[N-1-i];
    for (size_t i=0;i+5<N;i++)
    {
        const double d5=E[i+5]-5*E[i+4]+10*E[i+3]-10*E[i+2]+5*E[i+1]-E[i];
        EXPECT_LT(std::abs(d5), 1e-7) << "a jump between δ=" << d[i] << " and δ=" << d[i+5];
    }
}

//------------------------------------------------------------------------------------------------------------------------------------
// ROCKSALT NaF RELAXES ITS CELL ON GPW (doc/OpenWork.md §2 "Real relaxations end to end", the easy cases: controller plan 2026-11-20 (b)).
// Cell only: rocksalt has no free internal coordinate, so the map over the detected group (Fm-3m) has ONE coordinate, the cubic constant.
// FREE density (all 8 k-points, the plain Becke mesh), the group held by the map.  SEMICORE Na q9: with q1 Na the site has no restoring
// force, in CP2K too (OpenWork "A light-PP ion has NO restoring force"), so a q1 crystal is no stable structure to relax.  The oracle is
// CP2K CELL_OPT on the identical model (`~/Code/cp2k-runs/NaF/cellopt/naf_q9_k222_cellopt.{inp,out}`): the Γ-centred 2x2x2 mesh (the 8
// TRIM points, listed), PADE, OUR basis valence_lowq_sr2_naq9.bsd (NAF-Q9-BASIS by scripts/bsd2cp2k; s and p only, so spherical =
// Cartesian), GTH-PADE q9 Na / q7 F, CUTOFF 1200 Ry.  Both start at a = 8.73 bohr.  CP2K's minimum: a 8.519577 bohr, E -72.0950276 Ha
// (6 steps); at 2400 Ry 8.519336 / -72.0950120, so CP2K's cutoff holds a to 2.4e-4 bohr.  Rocksalt is STABLE here: CP2K's free CELL_OPT
// from 0.002 fractional noise (`naf_q9_k222_free_cellopt.out`, 200 steps, its BFGS stalled) never went below -72.0948712.
namespace
{
//! The rocksalt NaF geometry run at cubic constant \a a0 (fcc primitive cell, Na q9 / F q7, PADE, k222, FREE density), with the
//! Fm-3m map over its group; runs \a body on the run's surface and the map.  The grids are STATED: those the default accuracy's raster
//! pilot settled on at a = 8.73 (2026-11-21: 3 audit rounds, the ball doubled 2 -> 4 -> 8, every term meeting 1e-5 Ha), as its "a deck
//! restates these grids as" line prints them.  The piloted relaxation reached the same a (8.519761) and E (-72.0950084) to 1e-9 Ha, but
//! its audit rounds (2.4 GB references) made it a 4 h run; stated, it is 2.4 h (OpenWork §4 "A GPW forces + stress point on NaF").
void WithNaF(double a0, const char* label,
             const std::function<void(qchem::PotentialEnergySurface&, const qchem::CellWyckoffMap&)>& body)
{
    using namespace qchem;
    const double h=0.5*a0;
    UnitCell cell(Matrix3D<double>(0.0,h,h,  h,0.0,h,  h,h,0.0));
    cell.AddAtom(11, rvec3_t(0.0,0.0,0.0));
    cell.AddAtom( 9, rvec3_t(0.5,0.5,0.5));
    SCFParams p; p.NMaxIter=100; p.MinΔρPerElectron=1e-7; p.MinΔE=std::nullopt; p.MinΔFD=std::nullopt; p.MinVirial=std::nullopt; p.MinFD=std::nullopt;
    RunOptions o; o.Nelec=16; o.species={{"Na",9},{"F",7}}; o.label=label; o.scf=p;
    o.model=Hamiltonian::Model::PADE;   // the GTH-PADE PPs' own functional, and CP2K's &PADE
    o.solid.cellStrainAllowance=0.05;   // the minimum is 2.4 % COMPRESSED from the cold start: the frozen sizes over-converge
    o.solid.quadratureMeshSymmetric=false;      // a FREE geometry run: one plain Becke mesh at every point
    o.accuracy.eps=0.0;                 // the pilot's grids, stated (above)
    o.solid.cutoffFactor=8.0;
    o.solid.tolerances.rasterX=o.solid.tolerances.xcRasterX=19.35139721329466;
    o.solid.tolerances.vlocRasterX=21.583068172270572;
    o.solid.tolerances.vlocEps=1e-6;
    o.quadratureMesh=qcMesh::BeckeXCParams(100, 2.0, 53);
    const auto setup=SolidSetup::Resolve(Lattice_3D(cell, ivec3_t(2,2,2)), {.file="valence_lowq_sr2_naq9.bsd"}, o);
    auto run=MakeSolidGeometryRun(setup, {SCFStage{p, SCFAccelerators::Type::Auto}}, nullptr, CarryRule::AO, /*relaxCell*/true);
    const PESGeometry ref=run.surface->Reference();
    const CellWyckoffMap map(ref, setup->lattice.GetSpaceGroup(), ElasticModel{}, 1e-4*a0);
    ASSERT_EQ(map.Dimension(), 1u) << "rocksalt's one free coordinate is the cubic constant";
    body(*run.surface, map);
}
} // namespace

//------------------------------------------------------------------------------------------------------------------------------------
// ROCKSALT NaF RELAXES ITS CELL ON GPW (doc/OpenWork.md §2 "Real relaxations end to end", the easy cases: controller plan 2026-11-20 (b)).
// Cell only: rocksalt has no free internal coordinate, so the map over the detected group (Fm-3m) has ONE coordinate, the cubic constant.
// FREE density (all 8 k-points, the plain Becke mesh), the group held by the map.  SEMICORE Na q9: with q1 Na the site has no restoring
// force, in CP2K too (OpenWork "A light-PP ion has NO restoring force"), so a q1 crystal is no stable structure to relax.  The oracle is
// CP2K CELL_OPT on the identical model (`~/Code/cp2k-runs/NaF/cellopt/naf_q9_k222_cellopt.{inp,out}`): the Γ-centred 2x2x2 mesh (the 8
// TRIM points, listed), PADE, OUR basis valence_lowq_sr2_naq9.bsd (NAF-Q9-BASIS by scripts/bsd2cp2k; s and p only, so spherical =
// Cartesian), GTH-PADE q9 Na / q7 F, CUTOFF 1200 Ry.  Both start at a = 8.73 bohr.  CP2K's minimum: a 8.519577 bohr, E -72.0950276 Ha
// (6 steps, 432 s on one rank); at 2400 Ry 8.519336 / -72.0950120, so CP2K's cutoff holds a to 2.4e-4 bohr.  Rocksalt is STABLE here:
// CP2K's free CELL_OPT from 0.002 fractional noise (`naf_q9_k222_free_cellopt.out`, 200 steps, its BFGS stalled) never went below
// -72.0948712.
// MEASURED 2026-11-21 (4 threads): 4 steps, 5 points, a 8.519761 (1.8e-4 bohr from CP2K), E -72.0950084 (19 uHa above CP2K's), 8659 s.
// So the cold run is in the PERIODIC tier.  Its twin, the ONE point below, is there too: one point costs 2328 s alone and timed out
// (3600 s) in the long tier beside two others (2026-11-22).  It returns to the long tier with OpenWork §4's Becke-force cost row.
TEST(GPW_NaF, k222_RelaxesToCP2KsCell_Long)
{
    using namespace qchem;
    WithNaF(8.73, "NaF relax", [](PotentialEnergySurface& pes, const CellWyckoffMap& map)
    {
        auto r=GeometryOptimizer(pes, map, OptimizerOptions::FromEps(1e-6)).Run();
        ASSERT_TRUE(bool(r)) << r.Error().details;
        qchem::FormatGuard keep(std::cout);
        std::cout<<"[relax] NaF: "<<r->Steps()<<" steps, "<<r->history.size()<<" evaluations"<<std::endl;
        for (const auto& it : r->history)
            std::cout<<"[relax]   "<<std::setw(3)<<it.index<<"  E "<<std::setprecision(10)<<std::fixed<<it.value<<std::defaultfloat
                     <<"  max|g| "<<std::setprecision(3)<<std::scientific<<it.maxGradient<<"  |s| "<<it.stepLength
                     <<std::defaultfloat<<(it.accepted ? "" : "  rejected")<<std::endl;
        const rmat3_t& A=*r->geometry.cell;
        const double a=2.0*A(1,0);   // the fcc primitive vector (0, a/2, a/2) is the first column
        std::cout<<std::setprecision(10)<<"[relax] NaF a "<<a<<"  E "<<r->value<<"  (CP2K a 8.519577, E -72.0950276)"<<std::endl;
        EXPECT_NEAR(A(0,0), 0.0, 1e-8); EXPECT_NEAR(A(2,0), A(1,0), 1e-8);   // still fcc (the map holds it)
        EXPECT_NEAR(a, 8.519577, 5e-3);
        EXPECT_NEAR(r->value, -72.0950276, 1e-4);
    });
}

// THE TWIN: CP2K's minimum is a stationary point of OUR surface -- one point, the map gradient at CP2K's cubic constant.  The cold start
// (a 8.73) has max|g| 7.5e-3; the relaxation above ends 1.8e-4 bohr from this point.
TEST(GPW_NaF, k222_CP2KsCellIsStationary_Long)
{
    using namespace qchem;
    WithNaF(8.519577, "NaF twin", [](PotentialEnergySurface& pes, const CellWyckoffMap& map)
    {
        const rvec_t q=map.Start();
        const PESGeometry g=map.At(q);
        auto point=pes.ConvergeAt(g.cell, g.R, map.PointRequest());
        ASSERT_TRUE(bool(point)) << point.Error().details;
        const rvec_t grad=map.Project(q, map.Gradient(q, *point));
        qchem::FormatGuard keep(std::cout);
        std::cout<<std::setprecision(10)<<"[stationary] NaF at CP2K's cell: E "<<point->energy<<" (CP2K -72.0950276)  g "
                 <<std::setprecision(3)<<std::scientific<<grad[0]<<std::defaultfloat<<std::endl;
        EXPECT_LT(std::fabs(grad[0]), 1e-4);
        EXPECT_NEAR(point->energy, -72.0950276, 1e-4);
    });
}

// THE PERIODIC GGA ON NaF (GGA stage 3): the free Becke delta route, Pulay on D (the default mixer: a GGA refuses Kerker), SR2, Gamma, PBE
// (gth-pbe-valence), the XC mesh UNSTATED: the GGA route chooses Becke and the pilot sizes it from eps (controller ruling 2026-11-21, pin 31).
// The oracle is CP2K naf_gpw_sr2_diag.inp at PBE, converged in CUTOFF (~/Code/cp2k-runs/NaF/naf_sr2_pbe*): 320 / 600 / 1000 / 1600 Ry =
// -24.453123 / -24.452611 / -24.452574 / -24.4525727; libxc's PBE at 1000 Ry -24.4525716, XC cutoffs 1e-14 -24.4525740.
// WHY THE MESH IS NOT STATED (measured 2026-11-21, ours at Becke nR 150, LDA / PBE): L47 -24.4310540 / -24.4525424, L65 -24.4310536 /
// -24.4525718 -- the GGA moved 29 uHa between two angular rungs that moved LDA 0.4 uHa, so the energy-calibrated default (40, 29) cannot
// serve a GGA; radial 150 -> 200 at L47 moved PBE 1.2 uHa.
TEST(GPW_NaF, Γ_Becke_PBE_CP2K_Long)
{
    const Material naf=qchem::Materials::Get("NaF_rocksalt");
    const Lattice_3D lat=LatticeOf(naf);
    RunOptions o=NaFOptions(naf, "NaF Gamma Becke PBE");
    o.model=qchem::Hamiltonian::Model::PBE; o.pp=std::string("gth-pbe-valence");
    SCFParams par=NaFGates(); par.KerkerG0=0.0; par.StartingRelaxRo=0.45;
    o.scf=par;
    auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisNaFSR2(*naf.cell), o)).TakeValue(); (void)calc->Converge();
    auto R=calc->Result();
    ASSERT_TRUE(R) << Why(R);
    EXPECT_NEAR(R->TotalCharge(), 8.0, 1e-6);
    EXPECT_NEAR(R->Energy(), -24.4525727, 2e-5) << "PBE on the mesh the run sized from eps (1e-5 x 2 atoms) vs CP2K at 1600 Ry";
}

// ...AND IMPOSED (lane S 2026-12-03, the NaF PBE tier escape): the same claim on the site-adapted invariant mesh.  Until the fix the invariant
// ladder was capped at L53 (MnO's site) and entered one rung below it, so this run settled at L47 against L53 (1.45e-5, under the 2e-5 target)
// and sat 31 uHa above CP2K, with the free run on the same invariant mesh beside it.  F's Oh site builds the invariant L65 the energy needs.
TEST(GPW_NaF, Γ_Becke_PBE_Imp_CP2K_Long)
{
    const Material naf=qchem::Materials::Get("NaF_rocksalt");
    const Lattice_3D lat=LatticeOf(naf);
    RunOptions o=NaFOptions(naf, "NaF Gamma Becke PBE imposed");
    o.model=qchem::Hamiltonian::Model::PBE; o.pp=std::string("gth-pbe-valence");
    o.imposeSymmetry=true;
    SCFParams par=NaFGates(); par.KerkerG0=0.0; par.StartingRelaxRo=0.45;
    o.scf=par;
    auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisNaFSR2(*naf.cell), o)).TakeValue(); (void)calc->Converge();
    auto R=calc->Result();
    ASSERT_TRUE(R) << Why(R);
    EXPECT_NEAR(R->TotalCharge(), 8.0, 1e-6);
    EXPECT_NEAR(R->Energy(), -24.4525727, 2e-5) << "imposed PBE on the invariant mesh the run sized from eps vs CP2K at 1600 Ry";
}

// THE RE-CONVERGED PBE FORCE AND STRESS ON NaF (the PBE row's "re-converged solid force/stress gate", lane S 2026-11-29): the Si gate's
// claim (GPW/Si.C Γ_Becke_PBE_ForcesAndStressAreCP2Ks_Long) on two species, the PBE energy gate's recipe above.  The cell is the fixed-D
// gate's: NaF_rocksalt (a 8.73) strained by the shear D, F moved to (0.52, 0.49, 0.51).  Γ, SR2, GTH-PBE q1 Na / q7 F, Becke (120, L65) stated.
// The oracle: `~/Code/cp2k-runs/NaF/naf_pbe_dist_c{1000,1600}` (naf_sr2_pbe_c1000.inp with this cell, ENERGY_FORCE, STRESS_TENSOR
// ANALYTICAL, EPS_SCF 1e-8).  1000 -> 1600 Ry moves the stress by <= 5 bar (1.8e-8 Ha/bohr^3) and E by 1.1e-7 Ha, but CP2K's FORCES carry
// its egg-box: the net force is 2e-5 Ha/bohr at 1000 Ry and 8e-5 at 1600 (F's x moves 1.43e-4 -> 7.1e-5), so the gate removes the
// oracle's mean (OracleForcesAndStress::Translated) and the force tolerance sits above that noise.  The 1000 Ry numbers below (net 2e-5).
TEST(GPW_NaF, Γ_Becke_PBE_ForcesAndStressAreCP2Ks_Long)
{
    using namespace qchem;
    const Material naf=Materials::Get("NaF_rocksalt");
    const Matrix3D<double> D(1.01,0.02,-0.01,  0.02,0.99,0.015,  -0.01,0.015,1.0);   // the fixed-D gate's shear and distortion
    UnitCell cell(D*naf.cell->GetCellMatrix());
    cell.AddAtom(11, rvec3_t(0.0,0.0,0.0));
    cell.AddAtom( 9, rvec3_t(0.52,0.49,0.51));
    RunOptions o=NaFOptions(naf, "NaF Gamma Becke PBE forces");
    o.model=Hamiltonian::Model::PBE; o.pp=std::string("gth-pbe-valence");
    o.imposeSymmetry=false; o.solid.quadratureMeshSymmetric=false;   // a SolidSession point: the plain atom-centred mesh
    // THE XC MESH STATED.  A geometry point settles its mesh on max|dH_xc| <= eps, which NaF under PBE cannot meet (OpenWork §3 "The NaF
    // max|dH_xc| floor under a GGA": ~3.5e-5 between angular rungs, flat to GL89), so the pilot climbs past 650k points (measured
    // 2026-11-29, stopped).  The floor shows in the derivatives too (2026-11-29, 4 threads): at (100, L53), the PBE ENERGY gate's settled
    // rung, the forces sit 6.8e-5 Ha/bohr from CP2K's; one rung up each way, (120, L65), they move 5.4e-5 and sit 1.4e-5 from CP2K's
    // (CP2K's own 1000 -> 1600 Ry spread is 3.6e-5); the stress moves 0.4-1.0e-6 Ha/bohr^3 between the two in both directions, the
    // floor's orientation noise, not a converging tail.  So this rung, 374 s.
    o.quadratureMesh=qcMesh::BeckeXCParams(120, 2.0, 65);
    SCFParams par=NaFGates(); par.KerkerG0=0.0; par.MinΔρPerElectron=1e-7;   // a GGA refuses Kerker (the energy gate's recipe)
    o.scf=par;
    SolidSession pes(SolidSetup::Resolve(Lattice_3D(cell, ivec3_t(1,1,1)), {.data=BasisSetData::VALENCE_LOWQ_SR2}, o), {SCFStage{par, o.accelerator}});
    const PESGeometry ref=pes.Reference();
    auto P=pes.ConvergeAt(ref.cell, ref.R, PESRequest{.forces=true, .stress=true});
    ASSERT_TRUE(P) << P.Error().details;
    std::cout<<std::setprecision(10)<<"[NaF PBE forces] E "<<P->energy<<"  (CP2K 1000 Ry -24.452163010)"<<std::endl;
    const OracleForcesAndStress cp2k{
        .F={rvec3_t(-1.46303580e-04, -2.07572810e-03, -9.34293270e-04), rvec3_t(1.43449307e-04, 2.09265177e-03, 9.54015642e-04)},
        .Pbar=Matrix3D<double>( 2.70401019297e+05, -1.97312274872e+04,  8.66815970370e+03,
                               -1.97312274872e+04,  2.85010433396e+05, -1.42972893138e+04,
                                8.66815970370e+03, -1.42972893138e+04,  2.75260222819e+05)};
    // MEASURED at (120, L65): forces within 1.4e-5 Ha/bohr (|F| 2.3e-3), the stress within 8.2e-7 Ha/bohr^3 (of 9.7e-4), E 1.7e-6 Ha.
    // The force gate is CP2K's own spread (3.6e-5, its egg-box: the oracle, not us, limits it); the stress gate is the floor's measured
    // rung-to-rung noise (1.0e-6) plus the CP2K spread (2e-8): the open floor row's accuracy, stated, never the run's eps -- it tightens
    // when that row closes.
    EXPECT_EQ(ForceAndStressMisfit(*P, cp2k, 4e-5, 1.5e-6, "NaF PBE"), "");
    EXPECT_NEAR(P->energy, -24.452163010, 2e-5);
}

// THE RASTER GGA AGAINST CP2K (lane S 2026-12-09; OpenWork §3B "GGA on the uniform grid"): NaF Γ, VALENCE-LOWQ-SR, GTH-PBE q1/q7, cp2kCompat on
// CP2K's own multigrid at CUTOFF 800 Ry (densityEcut 400 Ha, REL_CUTOFF 60 Ry, NGRIDS 4), XC on the uniform raster.  CP2K: XC_GRID stated
// (XC_DERIV PW, XC_SMOOTH_RHO NONE) and tight eps (EPS_DEFAULT 1e-14, EPS_PGF_ORB 1e-12: this SR basis gives CP2K a wrong energy at its
// defaults) -- `~/Code/cp2k-runs/NaF/naf_sr0731_{pbe,ldapbepp}_c800_xcpw_tight.inp`, doc/Records/CP2Kresults.md.  The CP2K basis is OUR
// valence_lowq_sr.bsd (ctest CP2KBasisAudit): until 2026-12-09 these constants came from a stale Na SR transcription (the "GTH-PADE offset").
// THE CLAIM IS THE GGA's OWN: PBE minus LDA on the SAME PPs, basis and grids, ours vs CP2K's.  MEASURED 2026-12-10, on cube levels (cp2kCompat
// keeps each raster's whole cube, as CP2K's grids do; OpenWork 3Z "cp2kCompat at 800 Ry"): 800 Ry ours -24.45322790 / -24.33838411, CP2K
// -24.45323013 / -24.33838373 (+2.2 / -0.4 uHa), so E(PBE)-E(LDA) agrees to 2.6 uHa.  (On the cutoff sphere both totals sat ~-100 uHa off,
// common to the pair, and the difference agreed to 5.4 uHa.)  At 400 Ry it differs by 67 uHa: the two spectral derivatives treat the unresolved band edge differently (ours zeroes the
// Nyquist bins), and that closes as the raster resolves rho.
namespace
{
double NaFRasterEnergy(const std::string& model, const char* tag)
{
    namespace fs = std::filesystem;
    const nlohmann::json deck={{"structure","NaF_rocksalt"},{"model",model},{"pp","gth-pbe-valence"},{"kmesh",{1,1,1}},
        {"basis",{{"data","VALENCE_LOWQ_SR"}}},{"accuracy",0},
        {"solid",{{"densityEcut",400.0},
                  {"tolerances",{{"rasterX",0.0},{"vlocRasterX",0.0},{"xcRasterX",0.0},{"relCutoff",30.0},
                                 {"mgridEcuts",{400.0/3,400.0/9,400.0/27}}}},
                  {"policy",{{"cp2kCompat",true}}}}},
        {"xc",{{"mesh",{{"cellKind","Uniform"}}}}}};
    qchem::deck::RunSpec spec; qchem::deck::FromJson(deck, spec);
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_it_naf_rastergga_"+std::string(tag));
    fs::remove_all(dir);
    qchem::deck::Provenance pv; pv.codeVersion="it";
    const auto out=qchem::deck::Run(spec, pv, dir);
    fs::remove_all(dir);
    EXPECT_TRUE(out.converged) << tag << ": " << out.summary;
    return out.energy.value_or(0.0);
}
}
TEST(GPW_NaF, Γ_Uni_PBE_CP2K)
{
    const double pbe=NaFRasterEnergy("PBE", "pbe"), lda=NaFRasterEnergy("LDA", "lda");
    const double cp2kPBE=-24.453230133580114, cp2kLDA=-24.338383732450982;   // CP2K 2026.x, the inputs above
    std::printf("[raster GGA vs CP2K] PBE %.8f (CP2K %.8f, %+.1e), LDA %.8f (CP2K %.8f, %+.1e); PBE-LDA %.8f vs %.8f: %+.1e\n",
                pbe, cp2kPBE, pbe-cp2kPBE, lda, cp2kLDA, lda-cp2kLDA, pbe-lda, cp2kPBE-cp2kLDA, (pbe-lda)-(cp2kPBE-cp2kLDA));
    EXPECT_NEAR(pbe-lda, cp2kPBE-cp2kLDA, 1e-5) << "the raster GGA's own energy (PBE - LDA on one model) is CP2K's XC_DERIV PW one";
}
