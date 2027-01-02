// File: IntegrationTests/GPW/Si.C  Si diamond -- the reference material (FCC a=10.26, 2-atom basis, Fd-3m non-symmorphic); the CP2K oracles live here.
//
// THE GRID (doc/TestSuitePlan.md §3): TEST(<Basis>_<Material>, <k>_[Grid]_[Fit]_[Sym]_[Spin]_[Occ]_[Machinery]_[Ansatz]_[Seed]_<Claim>)
// -- axis tokens in fixed order, the facade's defaults elided (k always named); the claim is CP2K (oracle anchor),
// Anchor (did-E-move), eq<Token> (a ONE-axis twin: this point equals the same point with that axis moved) or a
// property verb.  Tests are laid out in axis order.  `scripts/testgrid` renders the coverage table from these names.
//
//   GPW_Si.Γ_Imp_CP2K
//   GPW_Si.Γ_CP2K
//   GPW_Si.Γ_Imp_Schema
//   GPW_Si.Γ_RunsReal
//   GPW_Si.Γ_Deterministic
//   GPW_Si.Γ_eqCplx
//   GPW_Si.Γ_TranslationInvariant
//   GPW_Si.Γ_Imp_Smear_eqAufbau
//   GPW_Si.Γ_Imp_Pol_eqUnpol
//   GPW_Si.Γ_Imp_Pol_SpinSeed_eqUnpol
//   GPW_Si.Γ_Imp_M3_Smear_ShFermi_MomentRelaxes
//   GPW_Si.Γ_Imp_eqUnfolded
//   GPW_Si.Γ_Becke_Imp_eqUni
//   GPW_Si.Γ_Becke_Imp_Kerker_CP2K
//   GPW_Si.Γ_Becke_Imp_Kerker_FitXC_Pin28Throws
//   GPW_Si.Γ_Uni_DeltaFit_Imp_eqPWFit
//   GPW_Si.Γ_Uni_PWFit_Imp_Pol_eqUnpol
//   GPW_Si.k211_Imp_Anchor
//   GPW_Si.k222_CP2K
//   GPW_Si.k222_Imp_CP2K
//   GPW_Si.k222_Becke_Imp_eqFree
//   GPW_Si.k222_Uni_U_Imp_eqFree
//   GPW_Si.k222_Uni_U_Imp_Pol_Smear_eqFree_Long
//   GPW_Si.k222s_Imp_CP2K
//   GPW_Si.k222s_Becke_eqImages
//   GPW_Si.k311_eqCplx
//   GPW_Si.k311_Uni_MOM_eqCplx

#include "gtest/gtest.h"
#include <optional>   // std::nullopt: an OFF SCF gate
#include <limits>
#include <memory>
#include <vector>
#include <map>     // the inter-site V pairs, keyed by the supercell site they reach
#include <cmath>
#include <cstdlib>   // std::getenv/std::atof (the NaF mixing-tuning env knobs)
#include <complex>
#include <cstdio>
#include <fstream>   // /proc/self/statm (the RSS breadcrumb bisect)
#include <stdexcept>
#include <algorithm>
#include <functional>
#include <string>
#include <chrono>
#include <iomanip>      // setprecision (the order-parameter trajectory line)
#include <filesystem>    // the deck run's scratch directory
#include <nlohmann/json.hpp>  // the deck the supercell gate is run from

import qchem.SCFCap;                             // BoundedSCF (one-iteration and setup-only arms)
import qchem.UnitCell;                           // UnitCell, FCCUnitCell
import qchem.Matrix3D;                           // Matrix3D<double> (the rhombohedral AFM-II cell matrix)
import qchem.Lattice_3D;                         // Lattice_3D
import qchem.BasisSet;                           // Complex_BS, Real_BS
import qchem.BasisSet.Orbital_1E_IBS;            // Complex_OIBS (the overlap-spectrum diagnostic)
import qchem.BasisSet.PlaneWave.PlaneWave_IBS;   // PlaneWave_IBS (the seed's CD fit basis)
import qchem.BasisSet.Lattice.BasisSet;       // GPWFactory (the GPW basis container)
import qchem.BasisSet.Gaussian.Point.Factory;          // Gaussian::Factory, BasisSetData/Engine/Angular
import qchem.Outcome;                           // Outcome<Converged,SCFFailure> -- the facade's result
import qchem.SolidCalculation;                    // the NAMED periodic facade (Step 4 3/3)
import qchem.Deck;                            // deck::Run -- the supercell gate below is run FROM A DECK (D-ENV step 6d.5)
import qchem.Reporting;                       // the run report: the split's policy rows and run #2's adoption numbers
import qchem.Timing;      // the timing ledger
import qchem.FormatGuard;   // FormatGuard
import qchem.Policy;                            // policy::Rows: a run's policy rows, wherever they fired
import qchem.Tests.GPW_Harness;                   // THE HARNESS (IntegrationTests/GPW/Harness.C): Materials cells, gates, recipes, the XC probes
import qchem.Materials;                           // Materials::Get -- the cells come from src/Structure/Data/materials.json (row MD)
import qchem.ChargeDensity.DensitySampler;  // the XC sampling engine (its own module
                                                  // since 2026-09-08; .Internal. modules are
                                                  // never re-exported, so name it directly)
import qchem.BasisSet.G_FieldEvaluator;           // G_RasterTransform -- the uniform probe's own point count
import qchem.Mesh.Angular;                        // MakeAngular (the rotated-Lebedev bond-angle probe)
import qchem.Mesh;                                // qcMesh::MeshParams / UnitCellKind (the Becke XC quadrature)
import qchem.Mesh.XCPolicy;                       // BeckeXCParams / QuadratureMeshSharpness (the grid calibrations)
import qchem.Pseudopotential.GTH_Potentials;      // GetGTH -> HGH local PP (alpha_pp = 1/2r_loc^2, for the selector)
import qchem.SCFIterator;                        // cSCFIterator, SCFParams
import qchem.SCFParams;                          // SCFParams
import qchem.ChargeDensity.Seed;                 // SeedStrategy
import qchem.SCFAccelerator.Factory;              // the PUBLIC complex accelerator door (Step 4)
import qchem.WaveFunction;                       // cWaveFunction (the converged state)
import qchem.Energy;                             // EnergyBreakdown
import qchem.Symmetry.Irrep;                     // Irrep
import qchem.Reporting;                          // report:: -- bracket the GPW run so grids/basis sections land
import qchem.Symmetry.Spin;                      // Spin
import qchem.GeometryOptimizer;                  // GeometryOptimizer, OptimizerOptions (the cell relaxation gate)
import qchem.LASolver;                           // qchem::Ortho (Cholesky | Eigen | SVD -- basis orthogonalisation)
import qchem.BasisSet.Gaussian.Lattice.GPW_IBS;         // GPW_IBS (build a concrete block for the collocation diagnostic)
import qchem.Tests.GPW_TestBlock;   // a bare GPW block WITH the ladder its fits come from (S4c step 3: a block holds none)
using qchem::tests::gpw::GpwTestBlock;
using qchem::tests::gpw::tGpwTestBlock;
import qchem.BasisSet.GMap;              // PairProjection<dcmplx> (the collocation weight tensor)
import qchem.Pseudopotential.GTH_Potentials;      // GetGTH, GTH_PP (the PP model, for the matrix-trace probe)
import qchem.Types;
import qchem.MeshFactory;   // MakeMeshMaker (the GPW block demands its cell's mesh maker, V-MESH-FACTORY §4.4)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
import qchem.Testing.Scratch;   // ScratchDir: every file a test writes (CleanCode D-TEST-TMP-LEAK)

using namespace qchem;
using BasisSet::Real_BS;
using BasisSet::Complex_BS;
using qchem::BasisSet::Gaussian::BasisSetData;

using namespace qchem::tests::gpw;   // the harness: Materials cells, gates, recipes, probes (IntegrationTests/GPW/Harness.C)

//! TEST-ONLY HOOK (tests may cheat): \a s with every TRIM block COMPLEX -- the ansatz the retired \c forceComplex stated (OpenWork G4,
//! 2026-11-19: no user knob; a run is complex only when it plans a response).  For the gates that compare the two representations
//! ON PURPOSE: the setup's one decision, \c SolidSetup::realTRIMBlocks, set on a copy.
static std::shared_ptr<const SolidSetup> ComplexBlocks(std::shared_ptr<const SolidSetup> s)
{
    auto c=std::make_shared<SolidSetup>(*s);
    c->realTRIMBlocks=false;
    return c;
}


// (1) THE GAMMA ANCHOR == THE CP2K ENERGY GATE.  SR basis, Rcut=2a (every term translation-invariant and
// screened-complete), densityEcut=20 (FFT N=32): reproduces the CP2K FCC-Si Gamma GPW reference (SIPP_SR /
// GTH-PADE-q4 / LDA_X+VWN5) Etot=-7.11506 to the N=32 grid gap (~0.4 mHa; densityEcut>=30 -> -7.11505 exact).
// NOTE (analytic path): the old fast Rcut=0 anchor (-8.2476) is GONE -- the analytic collocation is always
// screened-complete Bloch, so home-only 1E matrices would MIX SCHEMES (Tr(D S_home)=8 while the grid density
// integrates the Bloch trace -- the forbidden inconsistency; doc/GPWPlan.md durable pins).  SR keeps the Bloch
// overlap cleanly PD at 2a.  Energy-gated at the density-fit floor (minDE=1e-6, minDrho relaxed to 1e-3).
TEST(GPW_Si, Γ_Imp_CP2K)
{
    const Material si=qchem::Materials::Get("Si_diamond");    // FCC primitive cell, 2-atom diamond basis, a=10.26
    const Lattice_3D lat=LatticeOf(si);
    RunOptions o=OptionsFor(si, "Si SR Gamma");
    o.solid.densityEcut=20.0; o.imposeSymmetry=true;   // IMPOSED (the RunGPW default every Si anchor carried; V1.30)
    SCFParams par=ProductionGates();
    GpwReport report("Si "+o.label, par.Verbose);
    o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
    auto R=calc->Result();
    ASSERT_TRUE(R) << Why(R);
    EXPECT_NEAR(R->TotalCharge(), 8.0, 1e-6);      // 8 valence electrons
    EXPECT_NEAR(R->Energy(), -7.11506, 2e-3);      // CP2K FCC-Si Gamma reference (grid-gap tolerance)
}


//================================================================================================
TEST(GPW_Si, Γ_CP2K)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    RunOptions o=OptionsFor(si, "Si SR Gamma (free, the facade's own recipe)");
    o.solid.densityEcut=20.0;                              // FREE: the facade's default -- the imposed sibling is GPW_Si.Γ_Imp_CP2K
    SCFParams par=ProductionGates();
    o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();

    // N1/T1: the answers are reachable only through the PROOF, so a non-converged run cannot serve them.
    auto r = calc->Result();
    ASSERT_TRUE(r) << "SCF did not converge: " << (r ? std::string() : r.Error().details);
    EXPECT_NEAR(r->TotalCharge(), 8.0, 1e-6);
    EXPECT_NEAR(r->Energy(), -7.11506, 2e-3)        // the GPW_Si.Γ_Imp_CP2K anchor, same tolerance
        << "SolidCalculation must reproduce the driver's physics -- a facade that drifts from the "
           "recipe it fronts is worse than no facade";
    // The facade OWNS the grid decision, so it must be able to say what it chose (V1.26/V2.4): Si is soft
    // enough that the cost selector routes it to the uniform mesh, SIZED from this run's sharpness.
    EXPECT_EQ(calc->ResolvedQuadratureMesh().cellKind, qcMesh::UnitCellKind::Uniform);
    EXPECT_GT(calc->ResolvedQuadratureMesh().eCut, 0.0) << "an Auto-resolved uniform mesh must carry its own cutoff, "
                                                  "never fall back on nUniform's basis-blind default";
    // rho(r) is reachable through the same neutral ScalarFunction face the molecular facade exposes.
    EXPECT_GT(r->Density()(rvec3_t(0.1,0.1,0.1)), 0.0);
}


// PANEL case 7 (OpenWork §3 "Linear D-mixing diverges on free Si, no Fock accelerator"): plain linear D-mixing at alpha 0.30 on
// the Null accelerator, under the row's own condition (cp2kCompat).  Found 2026-09-20 (descends to -7.11505 by iteration 19, then
// diverges; DIIS had been masking it).  GREEN since the first panel baseline (2026-10-29): 17 iterations, the adaptive re-damp holds
// (alpha 0.89 <-> 0.50) -- the row stays open on its Mn-O dimer witness.  CP2K's DIRECT_P_MIXING alpha 0.4 takes 12.
TEST(GPW_Si, Γ_Null_Linear_Converges_Panel)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    RunOptions o=OptionsFor(si, "Si SR Gamma, linear D-mixing, Null accelerator");
    o.solid.densityEcut=20.0;
    o.accelerator=qchem::SCFAccelerators::Type::Null;
    o.solid.policy.cp2kCompat=true;   // the row's condition (CP2K_COMPAT=1): without it the adaptive re-damp holds and it converges, slowly
    SCFParams par=Gates(60, 1e-6, std::nullopt);
    par.Mixer=SCFParams::Mixing::Linear; par.StartingRelaxRo=0.30;
    qchem::IterationBudget budget(22, "free Si Gamma, linear D-mixing alpha 0.3, Null, cp2kCompat (regime 1; OpenWork §3 linear row; 17 measured 2026-10-29)");
    o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
    auto r=calc->Result();
    ASSERT_TRUE(r) << Why(r);
    EXPECT_NEAR(r->Energy(), -7.115067447, 1e-5) << "the free Si Gamma fixed point (Kerker+Pulay 8: -7.115067447)";
}

// The GPW run-report SCHEMA CHECK (RunReportPlan step 3).  Under an open run report the facade emits the
// `basis` (conditioning pre-flight) and `grids` (the ladder) sections itself during construction, and
// MakeIrrepWFs fills basis.perIrrep (per-Bloch-block conditioning) via the cursor.  Only the SETUP matters
// here, so a couple of iterations is plenty.
TEST(GPW_Si, Γ_Imp_Schema)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    RunOptions o=OptionsFor(si, "Si grids schema");
    o.solid.densityEcut=20.0; o.imposeSymmetry=true;

    report::ClearGlobal();                          // isolate this test's run
    {
        GpwReport report("Si "+o.label, false);
        // the run report's SETUP schema is the subject (basis, grids): the build files it, so no SCF runs (CleanCode D-BOUNDED-ANCHOR (2))
        ASSERT_TRUE(qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)));
    }

    const report::json& all = report::GlobalReport();
    const report::json* grids=nullptr; const report::json* basis=nullptr;
    for (auto it=all.begin(); it!=all.end(); ++it)
    {
        if (it.value().contains("grids")) grids=&it.value()["grids"];
        if (it.value().contains("basis")) basis=&it.value()["basis"];
    }
    ASSERT_NE(grids, nullptr) << "no run emitted a grids section";
    EXPECT_GT((*grids)["densityEcut"]["value"].get<double>(), 0.0);
    ASSERT_TRUE(grids->contains("densityEcutFloor")) << "the floor rides under its own name, stated value or not";
    EXPECT_DOUBLE_EQ((*grids)["densityEcutFloor"].get<double>(),
                     (*grids)["cutoffFactor"].get<double>()*(*grids)["pairRule"]["alphaMax"].get<double>()) << "C * alpha_max";
    EXPECT_TRUE(grids->contains("cutoffFactor"));
    EXPECT_TRUE(grids->contains("raster"));
    ASSERT_TRUE(grids->contains("ladder"));
    ASSERT_TRUE((*grids)["ladder"].is_array());
    ASSERT_GE((*grids)["ladder"].size(), 1u);
    const report::json& lvl0 = (*grids)["ladder"][0];
    for (const char* k : { "level", "N", "ecut", "nG", "role" })
        EXPECT_TRUE(lvl0.contains(k)) << "ladder row missing key: " << k;
    EXPECT_EQ(lvl0["role"].get<std::string>(), "reference");   // L==0 is the density/collocation grid
    ASSERT_TRUE(lvl0["N"].is_array());
    EXPECT_EQ(lvl0["N"].size(), 3u);
    ASSERT_TRUE(grids->contains("localPP"));
    EXPECT_TRUE((*grids)["localPP"].contains("kappa"));

    // The cursor path also gave GPW a basis section: per-Bloch-block conditioning in basis.perIrrep.
    ASSERT_NE(basis, nullptr) << "no run emitted a basis section";
    ASSERT_TRUE(basis->contains("perIrrep"));
    ASSERT_TRUE((*basis)["perIrrep"].is_array());
    ASSERT_GE((*basis)["perIrrep"].size(), 1u);
    EXPECT_TRUE((*basis)["perIrrep"][0].contains("cond"));
}


// The 3c-3 flip's REPORT EVIDENCE: basis.perIrrep now carries `runsReal` (the block's CONSTRUCTED
// scalar) beside `real` (the irrep's TRIM fact).  With the flip on every real:true block must actually
// RUN real -- the fact the acceptance twins above cannot see from outside; with it off (the harness
// default) the same blocks stay complex, so the two fields separate exactly where they should.
TEST(GPW_Si, Γ_RunsReal)
{
    auto perIrrep=[](){ const report::json& all=report::GlobalReport();
                        for (auto it=all.begin(); it!=all.end(); ++it)
                            if (it.value().contains("basis")) return it.value()["basis"]["perIrrep"];
                        return report::json{}; };
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    RunOptions o=OptionsFor(si, "Si real-block report");
    o.solid.densityEcut=20.0;
    // the report's per-block SETUP rows are the subject: the build files them, so no SCF runs (CleanCode D-BOUNDED-ANCHOR (2))
    auto run=[&](bool complexBlocks){ GpwReport report("Si "+o.label, false);
                  auto s=SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o);
                  ASSERT_TRUE(qchem::SolidCalculation::Prepare(complexBlocks ? ComplexBlocks(s) : s)); };

    report::ClearGlobal();
    run(false);                                            // real TRIM blocks (the shipped default)
    report::json rows=perIrrep();
    ASSERT_GE(rows.size(), 1u);
    for (const auto& row : rows)
    {
        EXPECT_TRUE(row["real"].get<bool>());       // Γ-only: every block is TRIM
        EXPECT_TRUE(row["runsReal"].get<bool>());   // ...and the flip made each one ACTUALLY real
    }

    report::ClearGlobal();
    run(true);                                             // the control (the test hook): same irrep fact, complex build
    rows=perIrrep();
    ASSERT_GE(rows.size(), 1u);
    for (const auto& row : rows)
    {
        EXPECT_TRUE (row["real"].get<bool>());
        EXPECT_FALSE(row["runsReal"].get<bool>());
    }
}


//================================================================================================
//  CROSS-RUN DETERMINISM GATE (2026-08-18).  Three IDENTICAL SolidCalculation runs in one process
//  must give the SAME energy -- i.e. every run must replay fresh-process behaviour.  This is the
//  regression gate for the first-run anomaly: the GPW matrix-free 3C tensor closures capture the
//  evaluator's mutable per-SCF state (then the CollocMemo D-screen, deleted 2026-12-04), and when they were stored in the
//  process-wide DBCache a second identical run inherited the first run's converged D-screen -- its
//  seed Fock swept the full Hartree/Vxc pair set where a fresh process's (screened by the diagonal
//  SAD seed D) is diagonal-only: seed s-levels shifted ~0.24 Ha, converged E ~5e-6.  Fixed by
//  scoping those tensors per basis INSTANCE (tGPW_IBS::Overlap3C/Repulsion3C override); with the fix
//  the three energies here are BITWISE equal -- 1e-9 is pure headroom for BLAS/library variation.
//================================================================================================
TEST(GPW_Si, Γ_Deterministic)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    const SCFParams par=ProductionGates();

    double E[3];
    for (int r=0;r<3;++r)
    {
        std::cout<<"[xrun] ================= RUN "<<r<<" ================="<<std::endl;
        auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), {.Nelec=8, .species={{"Si",4}}, .scf=par, .solid={.densityEcut=20.0}})).TakeValue(); (void)calc->Converge();
        auto res=calc->Result();
        ASSERT_TRUE(res) << "run "<<r<<" did not converge: "<<res.Error().details;
        E[r]=res->Energy();
        std::cout.precision(15);
        std::cout<<"[xrun] run "<<r<<" E="<<E[r]<<std::endl;
    }
    std::cout.precision(15);
    std::cout<<"[xrun] E1-E0="<<E[1]-E[0]<<"  E2-E1="<<E[2]-E[1]<<std::endl;
    EXPECT_NEAR(E[1], E[0], 1e-9) << "cross-run pollution: first run differs";
    EXPECT_NEAR(E[2], E[1], 1e-9) << "runs 2+ should be steady";
}


//================================================================================================
//  STEP 3c-3 -- THE FACTORY-FLIP ACCEPTANCE (doc/RealComplexPlan.md).  SolidCalculation now computes
//  the working-type rule (irrep.IsReal() ∧ ham.PreservesReal()) and builds every TRIM block REAL by
//  default; the complex arm runs on the ComplexBlocks test hook (forceComplex retired 2026-11-19).  The two runs
//  must be the SAME PHYSICS to machine precision: every per-term gate (RealComplexTerms.*) pinned the
//  real block's matrices bitwise except the quadrature GEMM's summation order (~1e-15/element), so
//  through a whole SCF the totals may differ only at accumulated-roundoff level.  A loose tolerance
//  here would be wrong twice over -- it could hide a genuine defect, and it would understate what the
//  per-term gates already guarantee.
//================================================================================================
//  TWO ARMS, because "machine-equal" means two different things across an SCF:
//  (1) ONE ITERATION from the shared uniform seed -- the PURE-ARITHMETIC gate.  Both runs build the
//      same Fock from the same D0 (statics + Hartree + raw XC bitwise per RealComplexTerms.*),
//      diagonalize, and fill the same gapped occupied set; every energy term from D1 must then agree
//      to roundoff.
//  (2) CONVERGED twins -- the PHYSICS gate.  Bitwise TRAJECTORIES are impossible by construction: the
//      real block diagonalizes with LAPACK's real path (dsyev) where the complex one runs zheev, which
//      agree only to roundoff even on an exactly-real matrix, and DIIS extrapolation chaotically
//      amplifies last-ulp seeds (measured: ~1e-4 in per-term energies after 12 iterations).  What the
//      physics guarantees is the FIXED POINT, so the converged states must agree to gate resolution.
//
//  (The 2026-08-18 WARM-UP DISCIPLINE is RETIRED: the first-run anomaly this gate used to hide from
//  -- a throwaway run so both arms sat in "steady-state slots" -- was the cross-run D-screen leak,
//  fixed by instance-scoping the GPW 3C tensors.  Every run now replays fresh-process behaviour
//  bit-for-bit, gated by GPW_Si.Γ_Deterministic above, so the arms run cold.)
static void ExpectRealComplexTwins(const Lattice_3D& lat, const Material& si, const char* what)
{
    qchem::RunOptions optOn {.Nelec=8, .species={{"Si",4}}, .solid={.densityEcut=20.0}};
    qchem::RunOptions optOff{.Nelec=8, .species={{"Si",4}}, .solid={.densityEcut=20.0}};   // run on ComplexBlocks (the test hook)

    SCFParams one;                                   // the one-iteration recipe (gates 0 = strict-< never trips)
    one.NMaxIter=1; one.MinΔρPerElectron=0.0; one.MinΔE=0.0;
    one.MinΔFD=std::nullopt; one.MinVirial=std::nullopt; one.MinFD=std::nullopt; one.StartingRelaxRo=0.3; one.MergeTol=1e-4;

    {   // (1) the arithmetic arm: exactly one iteration each
        qchem::BoundedSCF bounded("arm (1) compares the real and complex FIRST iterates term by term at roundoff; arm (2) converges");
        optOn.scf=one; optOff.scf=one;
        auto on =qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), optOn )).TakeValue(); (void)on ->Converge();
        auto off=qchem::SolidCalculation::Prepare(ComplexBlocks(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), optOff))).TakeValue(); (void)off->Converge();
        // ONE iteration by construction, so these are LAST-ITERATE diagnostics, not answers (N1/T1).
        const qchem::EnergyBreakdown En=on->LastIterateTerms(), Ec=off->LastIterateTerms();
        // 1e-8: real-vs-complex roundoff headroom -- Een's large-cancellation assembly (vs Enn~8 Ha)
        // measured 2e-9 across the 3-block mesh.  Roundoff grade, far below any defect scale.
        EXPECT_NEAR(En.GetTotalEnergy(), Ec.GetTotalEnergy(), 1e-8) << what << " (iteration 1)";
        EXPECT_NEAR(En["Kinetic"], Ec["Kinetic"], 1e-8) << what << " (iteration 1)";
        EXPECT_NEAR(En["Een"],     Ec["Een"],     1e-8) << what << " (iteration 1)";
        EXPECT_NEAR(En["Eee"],     Ec["Eee"],     1e-8) << what << " (iteration 1)";
        EXPECT_NEAR(En["Exc"],     Ec["Exc"],     1e-8) << what << " (iteration 1)";
        EXPECT_NEAR(on->LastIterateCharge(), off->LastIterateCharge(), 1e-10) << what << " (iteration 1)";
    }
    {   // (2) the physics arm: both converge on the production-shaped gates
        SCFParams par;
        par.NMaxIter=60; par.MinΔρPerElectron=1e-3; par.MinΔE=1e-6;
        par.MinΔFD=std::nullopt; par.MinVirial=std::nullopt; par.MinFD=std::nullopt; par.StartingRelaxRo=0.3; par.MergeTol=1e-4;
        optOn.scf=par; optOff.scf=par;
        auto on =qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), optOn )).TakeValue(); (void)on ->Converge();
        auto off=qchem::SolidCalculation::Prepare(ComplexBlocks(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), optOff))).TakeValue(); (void)off->Converge();
        auto ron=on->Result(), roff=off->Result();
        ASSERT_TRUE(ron)  << what << ": " << (ron  ? std::string() : ron .Error().details);
        ASSERT_TRUE(roff) << what << ": " << (roff ? std::string() : roff.Error().details);
        EXPECT_NEAR(ron->Energy(), roff->Energy(), 2e-5) << what;    // MinΔE=1e-6 resolution (measured 4.8e-6)
        const rvec3_t pts[]={ si.cell->ToCartesian(rvec3_t(0.3,0.4,0.7)),
                              si.cell->ToCartesian(rvec3_t(0.25,0.25,0.25)),
                              si.cell->ToCartesian(rvec3_t(0.1,0.9,0.2)) };
        for (const auto& r : pts)                                     // MinΔρPerElectron=1e-3 resolution (measured ≤9.1e-6)
            EXPECT_NEAR(ron->Density()(r), roff->Density()(r), 1e-4) << what;
    }
}

TEST(GPW_Si, Γ_eqCplx)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);      // Γ-only: EVERY block is TRIM, so the flip makes the whole run real
    ExpectRealComplexTwins(lat, si, "Si Gamma real-vs-complex");
}


// DIAGNOSTIC: TERM-BY-TERM translation invariance of the 1E/PP matrix TRACES (no SCF -> fast) -- the tool
// that localized the Rcut>0 over-binding.  A rigid translation of the whole crystal (both atoms + their basis)
// must leave every trace invariant; the residual is that term's grid/mesh artifact.  Compare a CORNER atom
// (frac 0, on the cell boundary) vs an off-boundary atom (frac 0.13).  Kinetic is analytic -> the control.
//
// THE STORY (2026-07-09).  Pre-fix the KB nonlocal PP (Vnl) was translation-variant by ~16 Ha at ALL Rcut:
// MakeSeparablePP quadratured the RAW home orbital against the projector on a single-cell mesh, so a
// boundary-straddling corner orbital lost its wrapped tail (summing the PROJECTOR images cannot restore the
// ORBITAL's).  FIX = use the Bloch-summed orbital (Eval) as the bra (GPWPlan TODO 1a).  A NON-obvious extra:
// the local-PP/Hartree/XC (Vloc) variance was NOT the FFT raster (a uniform-grid ORIGIN shift is ~a no-op for
// a periodic quadrature -- Poisson summation only moves Nyquist-aliasing phases; the voxel-shift "Option A"
// was tried and REVERTED) -- it too was just incomplete ORBITAL WRAPPING.  Once the orbital is fully wrapped
// (Rcut>=2a) BOTH terms are translation-invariant to machine precision:
//     Rcut=1.50a  Kin d=0.0000  Vloc d=0.67    Vnl d=1.67
//     Rcut=2.00a  Kin d=0.0000  Vloc d=0.0000  Vnl d=0.0000   <-- fully wrapped
//     Rcut=3.00a  Kin d=0.0000  Vloc d=0.0000  Vnl d=0.0000
// (Committed Rcut=0 anchors are unaffected: at Rcut=0 itsRc={0} so Eval==the raw orbital.)  At Rcut=2a the
// residual is image-truncation limited (~1e-4, tightening with Rcut), so the guard tolerance is 1e-3 -- still
// 1600x below the ~1.7 Ha (pre-fix ~16 Ha) bug it protects against.
TEST(GPW_Si, Γ_TranslationInvariant)   // RE-ENABLED 2026-09-15: 0.3 s, invariant to 1e-10 -- it had no live reason to be parked
{
    auto tr=[](const chmat_t& M){ double s=0; for (size_t i=0;i<M.rows();i++) s+=std::real(dcmplx(M(i,i))); return s; };
    const double a=10.26, dE=30.0;   // N=64 (finer than CP2K's converged grid)
    auto traces=[&](double frac, double& kin, double& vloc, double& vnl)
    {
        FCCUnitCell cell(a);
        cell.AddAtom(14, {frac, frac, frac});
        cell.AddAtom(14, {0.25+frac, 0.25+frac, 0.25+frac});
        Lattice_3D lat(cell, ivec3_t(1,1,1));
        auto st=lat.GetStructure();
        Pseudopotential::GTH_PP pp=Pseudopotential::GetGTH("Si","LDA",4);
        GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), MakeBasisSR(cell), std::make_shared<qcMesh::RasterGridRegistry>(), dE);  // eps-complete enumeration
        const BasisSet::Complex_OIBS& g=gpw;
        kin =tr(g.MakeKinetic());
        const std::unique_ptr<const BasisSet::cFIT_CD_ABS> fit(gpw.CreateCDFitBasisSet(st.get(), {}));   // Full holds the long range: on this raster (S4c step 3)
        vloc=tr(gpw.MakeSpeciesFieldMatrix(st.get(), pp.local, qchem::BasisSet::FieldRange::Full, fit.get()));
        vnl =tr(gpw.MakeProjectorMatrix(st.get(), pp.nonlocal));
    };
    {
        double kc,lc,nc, ks,ls,ns;
        traces(0.00, kc,lc,nc);
        traces(0.13, ks,ls,ns);
        std::printf("Kin[%10.5f/%10.5f d=%.2e]  Vloc[%10.5f/%10.5f d=%.2e]  Vnl[%10.5f/%10.5f d=%.2e]\n",
                    kc,ks,std::fabs(kc-ks), lc,ls,std::fabs(lc-ls), nc,ns,std::fabs(nc-ns));
        EXPECT_NEAR(lc, ls, 1e-3) << "Vloc translation invariance (complete enumeration)";
        EXPECT_NEAR(nc, ns, 1e-3) << "Vnl translation invariance (complete enumeration)";
    }
}


// (4b-i) FERMI SMEARING IS INERT ON A GAP (doc/GPWPlan1.md 4b, gate i).  The same gapped Si/Gamma anchor as
// GPW_Si.Γ_Imp_CP2K, but with smearing kT=1e-3 Ha turned ON.  Si is a wide-gap insulator in this basis
// (ε_LUMO−ε_HOMO ≫ kT), so every f_i is essentially 0 or 1: the fractional occupations collapse to the
// aufbau integers, the Mermin −TS is negligible, and the total reproduces the CP2K reference −7.11506.  This
// is the regression that smearing must not perturb a system that does not need it (the T→0 / kT≪gap limit).
TEST(GPW_Si, Γ_Imp_Smear_eqAufbau)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    RunOptions o=OptionsFor(si, "Si SR Gamma +smear");
    o.solid.densityEcut=20.0; o.imposeSymmetry=true;
    o.seed=qchem::ChargeDensity::SeedStrategy::Uniform;
    SCFParams par=ProductionGates();
    par.SmearingkT=1e-3;
    GpwReport report("Si "+o.label, par.Verbose);
    o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
    auto R=calc->Result();
    ASSERT_TRUE(R) << Why(R);
    EXPECT_NEAR(R->TotalCharge(), 8.0, 1e-6);
    EXPECT_NEAR(R->Energy(), -7.11506, 2e-3);                // == the no-smear anchor: smearing is inert on a gap
    EXPECT_NEAR(R->EnergyTerms()["MinusTS"], 0.0, 1e-4);     // −TS negligible when kT ≪ gap (f_i ∈ {0,1})
}


// (tier 4b, invariant) THE ζ=0 COLLAPSE: the TWO-CHANNEL machinery on a CLOSED SHELL must reproduce the
// unpolarized anchor.  Same gapped Si/Γamma cell + recipe as GPW_Si.Γ_Imp_Smear_eqAufbau, but multiplicity=1 drives
// the polarized pipeline (the dcmplx composite WF under SpinGroup::Polarized, Crystal_EC(4,4), the spin-native XC term) with
// nUp=nDn=4 -- v^σ(ρ/2,ρ/2)=v^P(ρ) pointwise, so the total must land on the SAME −7.11506 anchor.  The
// periodic sibling of the molecular DZVP_H2O.LDA_Pol_eqUnPol check; catches any polarized-path divergence
// (channel bookkeeping, shared-engine caching, the collocation memo screen) on known ground.
TEST(GPW_Si, Γ_Imp_Pol_eqUnpol)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    RunOptions o=OptionsFor(si, "Si SR Gamma pol-singlet");
    o.imposeSymmetry=true;   // V1.30: was the DEFAULT; now stated, because an imposition you did not ask for is invisible in the result
    o.multiplicity=1; o.spin=SpinGroup::Polarized;                                  // EXPLICIT two-channel singlet (nUp=nDn=4)
    o.spins={0,0};   // stated (R2.5): Si is non-magnetic
    o.solid.densityEcut=20.0;
    GpwReport report("Si "+o.label, false);
    o.scf=ProductionGates(); auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
    auto R=calc->Result();
    ASSERT_TRUE(R) << Why(R);
    EXPECT_NEAR(R->TotalCharge(), 8.0, 1e-6);
    EXPECT_NEAR(R->Energy(), -7.11506, 2e-3);          // == the unpolarized Becke anchor (ζ=0 collapse exact)
}


TEST(GPW_Si, Γ_Imp_Pol_SpinSeed_eqUnpol)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    RunOptions o=OptionsFor(si, "Si SR Gamma pol-singlet spin-SAD");
    o.imposeSymmetry=true;   // V1.30: was the DEFAULT; now stated, because an imposition you did not ask for is invisible in the result
    o.multiplicity=1; o.spin=SpinGroup::Polarized;                                  // EXPLICIT two-channel singlet (nUp=nDn=4)
    o.spins={0,0};   // stated (R2.5): Si is non-magnetic
    o.solid.densityEcut=20.0;
    o.seed=qchem::ChargeDensity::SeedStrategy::SAD;    // -> PolarizedSeedCD (rho/2 channels for pairless Si)
    GpwReport report("Si "+o.label, false);
    o.scf=ProductionGates(); auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
    auto R=calc->Result();
    ASSERT_TRUE(R) << Why(R);
    EXPECT_NEAR(R->TotalCharge(), 8.0, 1e-6);
    EXPECT_NEAR(R->Energy(), -7.11506, 2e-3);          // the SAME unpolarized Becke anchor
}


// The SPIN-SAD sibling of the ζ=0 collapse (SCFSeedingPlan §10 increment B): a polarized run with a SAD
// seed now assembles the TWO-CHANNEL PolarizedSeedCD -- Si's library entry is spin-agnostic (closed shell),
// so each channel is exactly rho/2 and the whole polarized-seed machinery (channel SeedCDs, the merged
// FourierDensity total into Hartree, the SpinResolved_CD branch in RhoPol) must land on the SAME anchor.
// The proof the polarized seed cannot perturb non-magnetic physics.
// ONE CHEMICAL POTENTIAL OVER BOTH SPIN CHANNELS (Crystal_EC spinsShareFermi; 2026-08-10).
//
// WHAT IT PINS: with a shared reservoir the MOMENT IS AN OUTPUT.  Seed Si-Gamma -- a closed-shell,
// gapped, non-magnetic system -- as a TRIPLET (nUp=5, nDn=3) and let the fill decide: one mu must move the
// two excess-spin electrons back down and land on the SINGLET energy.  With separate per-channel counts
// (the control below) nUp-nDn=2 is conserved by construction, so the run is stuck on the triplet no matter
// how far it converges.  The difference between the two arms IS the ensemble.
//
// WHY IT MATTERS (doc/SymmetryUpgradePlan.md sec 7 step 7): separate reservoirs mean mu_up != mu_dn, and then
// an occupation is monotone in epsilon only WITHIN a channel -- MnO run 29 ended with a down level 27 mHa
// BELOW an up level and LESS occupied.  That gap is an unrelieved driving force to move charge between the
// channels, so the converged state is not the free minimum.  CP2K's MnO deck constrains nothing.
TEST(GPW_Si, Γ_Imp_M3_Smear_ShFermi_MomentRelaxes)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    struct Arm { double charge, E; };
    auto TripletSi=[&](bool shared) -> Arm
    {
        RunOptions o=OptionsFor(si, shared ? "Si Gamma triplet, shared mu" : "Si Gamma triplet, per-channel mu");
        o.imposeSymmetry=true;
        o.multiplicity=3;                              // SEEDED as a triplet (nUp=5, nDn=3)
        o.spins={0,0};                             // stated (R2.5): Si is non-magnetic -- the triplet is a SEED, not an ordering
        o.solid.densityEcut=20.0;
        o.solid.spinsShareFermi=shared;
        SCFParams par=ProductionGates();
        par.SmearingkT=5e-3;                           // a shared mu needs smearing to relax the moment with
        GpwReport report("Si "+o.label, false);
        o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
        // Both arms are read as LAST ITERATES on purpose: the held arm is a constrained state that need not
        // meet the production gates, and the comparison below is between the two arms, not against a pin.
        return {calc->LastIterateCharge(), calc->LastIterateTerms().GetTotalEnergy()};
    };

    const Arm shared=TripletSi(true);
    EXPECT_NEAR(shared.charge, 8.0, 1e-6);             // the TOTAL is what a shared reservoir conserves
    // The moment relaxed away: this lands on the singlet anchor of GPW_Si.Γ_Imp_Pol_eqUnpol.
    EXPECT_NEAR(shared.E, -7.11506, 3e-3)
        << "a shared mu must let a triplet-seeded closed-shell system fall back to the singlet";

    // CONTROL: the same run with separate per-channel counts cannot relax -- nUp-nDn=2 is conserved.
    const Arm held=TripletSi(false);
    EXPECT_NEAR(held.charge, 8.0, 1e-6);
    EXPECT_GT(held.E, shared.E + 1e-3)
        << "with two reservoirs the seeded multiplicity is a CONSTRAINT and must sit above the free minimum";
}


// (T3.2, doc/SymmetryUpgradePlan.md §6b) STREAM FOLD through-SCF A/B on an IMPOSED Γ-only run: the factory
// arms route (b) on the shared molecular evaluator (reduced stream build + replay, rep-transform h), and the
// existing SymmetrizeGMap/SymmetrizeRaster sites complete the group-average.  GPW_STREAM_FOLD=0/1 toggles the
// fold between two otherwise identical runs (read fresh in the factory, so one process can A/B).  The two
// totals must agree to the band-limit class (§8 through-SCF tier -- the production 5-smooth grid is NOT
// τ-commensurate, so reduced+P and full+P are two equally valid quadratures of the same density), and the
// folded run's [stream cache] line must show the reduced build (repPairs << pairs).
TEST(GPW_Si, Γ_Imp_eqUnfolded)
{
    const Material si=qchem::Materials::Get("Si_diamond");    // Fd-3m: non-symmorphic, 48 ops, quarter glide
    const Lattice_3D lat=LatticeOf(si);                       // Γ-only: the T3.2 arming condition (k≠Γ is T3.4)
    RunOptions o=OptionsFor(si, "Si diamond Γ stream-fold A/B");
    o.solid.densityEcut=20.0; o.imposeSymmetry=true;
    o.seed=qchem::ChargeDensity::SeedStrategy::Uniform;
    struct Arm { double charge, E; };
    auto arm=[&](const char* fold) -> Arm
    {
        o.solid.policy.streamFold=(std::string(fold)=="1");   // the A/B arm states its route (D-ENV 6b)
        GpwReport report("Si "+o.label, false);
        o.scf=ProductionGates(); auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
        auto R=calc->Result();
        EXPECT_TRUE(R) << Why(R);
        return {calc->LastIterateCharge(), calc->LastIterateTerms().GetTotalEnergy()};
    };
    const Arm R0=arm("0"), R1=arm("1");

    std::cout << "[stream fold A/B] E(full)=" << R0.E << "  E(folded)=" << R1.E << "  dE=" << R1.E-R0.E << std::endl;
    EXPECT_NEAR(R1.E, R0.E, 1e-5)
        << "route (b) reduced streams must reproduce the full-stream imposed Γ run (band-limit class)";
    EXPECT_NEAR(R1.charge, 8.0, 1e-6);
}


//================================================================================================
//  THE BECKE XC GATE (doc/GPWPlan1.md "Becke XC grid").  The atom-centred periodic Becke XC
//  quadrature must reproduce the uniform-multigrid XC on a CONDITIONED basis -- same E_xc and same
//  V_xc matrix to grid tolerance -- before it can become the default for diffuse bases.  Converge
//  Si/Gamma on the standard uniform route (the GPW_Si.Γ_Imp_CP2K recipe), then evaluate BOTH
//  XC term pairs (Dirac + VWN5) on the SAME converged density:
//    uniform -- the PAIR quadrature on the Vxc fit basis's FFT grid (the raw-collocation route);
//    Becke   -- cVxc_DFT: rho(r) analytic at the atom-centred points, MatrixOverlap matrix.
//  Angular rule: GaussLegendre (machine-exact algebraic degree at any L -- the audited Lebedev
//  tables stop at L=11; see the Mesh_AngularDegree tests).
//================================================================================================
TEST(GPW_Si, Γ_Becke_Imp_eqUni)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);

    // Converge on the standard uniform route.  densityEcut=60 (not the SCF-sufficient 20): the gate
    // compares MATRIX ELEMENTS, and the uniform raw-adjoint H_xc carries raster error at N=15^3 that the
    // ~1e-4-converged Becke quadrature exposes (measured at Ecut=20: dExc=1.2e-4 but max|U-B|=1.2e-2 --
    // the raster's error, not Becke's; at Ecut=60 max|U-B|=3.5e-4).
    RunOptions o=OptionsFor(si, "Si Becke gate");
    o.imposeSymmetry=true;   // V1.30: was the DEFAULT; now stated, because an imposition you did not ask for is invisible in the result
    o.solid.densityEcut=60.0;
    SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform;   // the gate's SCF arm is the uniform route BY DESIGN (Auto would flip it)
    SCFParams par=ProductionGates(); par.MergeTol=SCFParams{}.MergeTol;   // (this gate never set MergeTol)
    GpwReport report("Si "+o.label, false);
    o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->Result()) << Why(calc->Result());
    const GpwHandles h=Handles(*calc);

    XCProbe U=UniformXCProbe(h, lat.GetStructure());
    XCProbe B=BeckeXCProbe(h, lat.GetStructure(), "B40", qcMesh::BeckeXCParams());
    EXPECT_NEAR(B.Exc, U.Exc, 5e-4);                 // measured: dExc=1.1e-4
    EXPECT_NEAR(B.rhoLost, 0.0, 5e-3);               // the Becke mesh integrates rho to Tr(DS)
    EXPECT_LT(DiffXC(U,B), 1e-3);                    // measured: 3.5e-4
}

// THE KERKER CELL ON THE SINGLES ROUTE (doc/TestSuitePlan.md phase 6 -- the first hole the grid exposed).
// Until 2026-09-15 no enabled test ran a ρ̃ (Kerker) mixer at all after PolarizedRunKeepsItsSpin became a
// mixer unit test, and NO test had ever reached the DM-source XC route (doc/OpenWork.md V1.18e): the Becke
// (singles) quadrature under a field-backed mixed density either projects the FIELD ("matrix-free") or, when
// asked, reaches around to the density matrix the field was mixed from.  This pair pins both arms on the
// Γ_Imp_CP2K recipe and, through the run report's `result.xcRho` (the last iterate's "XC ρ" cell), PROVES which ρ source XC was
// served -- a claim that the energy alone cannot make, since both routes agree at the fixed point by construction.
namespace
{
bool XcServedFrom(const std::string& label)   // was the last iterate's XC served from this ρ (its row's "XC ρ" label)?
{
    const report::json& all=report::GlobalReport();
    for (auto it=all.begin(); it!=all.end(); ++it)
    {
        const report::json& run=it.value();   // the run's own SCF files its result one level in (scf.result; user ruling 2026-12-03)
        if (run.contains("scf") && run["scf"].contains("result") && run["scf"]["result"].contains("xcRho")
            && run["scf"]["result"]["xcRho"].get<std::string>()==label)
            return true;
    }
    return false;
}
}

// Kerker on the Becke grid, as a user gets it (pin 28, default since 2026-10-22): the mixed density is a FIELD, so XC is
// served the N4 cusp-deficit route rho_XC = rho_mix + (rho[D] - rho_fit) -- the damped fitted part plus the current D's
// cusp -- which IS rho[D] at the fixed point (doc/Pins.md pin 28).  It changes the SCF TRAJECTORY, not the answer, which is
// what the anchor pins.
TEST(GPW_Si, Γ_Becke_Imp_Kerker_CP2K)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    RunOptions o=OptionsFor(si, "Si SR Gamma Becke Kerker");
    o.solid.densityEcut=20.0; o.imposeSymmetry=true;
    o.quadratureMesh=qcMesh::BeckeXCParams();   // the SINGLES route
    SCFParams par=ProductionGates(); par.KerkerG0=1.0;                                 // THE ASK: ρ̃ mixing
    report::ClearGlobal();
    {
        GpwReport report("Si "+o.label, false);
        o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
        auto R=calc->Result();
        ASSERT_TRUE(R) << Why(R);
        EXPECT_NEAR(R->TotalCharge(), 8.0, 1e-6);
        EXPECT_NEAR(R->Energy(), -7.11506, 2e-3) << "Kerker must not change the physics: the Γ_Imp_CP2K anchor";
    }                                                 // the run is filed into the global report at End()
    // The rows run: the SEED's field (pin 28's exception 1), then the cusp deficit for every mixed field after, the last iterate's
    // included.  What must NOT happen is a mixed field being projected wholesale (RequirePin28 throws on it).
    EXPECT_TRUE(XcServedFrom("cusp")) << "the DM-source reach-around must actually be ENTERED (V1.18e: it never was)";
}

// PIN 28 IS A CRASH, NOT A MARK (user 2026-10-26: "simply crash the run if cusp* or fitted! appears in that column").  This was
// the pre-pin-28 CONTROL -- XCCuspDeficit OFF, so the singles sampler projects the mixed FIELD ("matrix-free") for XC, the fitted
// rho pin 28 forbids (+7.72 mHa on the O2 box; within the anchor window on Si's soft PP).  It is now the gate that the loop
// REFUSES it: iteration 2 is the first built from a mixed field, and RequirePin28 throws there, naming the pin.
TEST(GPW_Si, Γ_Becke_Imp_Kerker_FitXC_Pin28Throws)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    RunOptions o=OptionsFor(si, "Si SR Gamma Becke Kerker fitted-XC control");
    o.solid.densityEcut=20.0; o.imposeSymmetry=true;
    o.quadratureMesh=qcMesh::BeckeXCParams();
    SCFParams par=ProductionGates(); par.KerkerG0=1.0; par.XCCuspDeficit=false;
    report::ClearGlobal();
    std::string what;
    {
        GpwReport report("Si "+o.label, false);
        try { o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge(); }
        catch (const std::logic_error& e) { what=e.what(); }
    }
    EXPECT_NE(what.find("pin 28"), std::string::npos) << "the fitted-XC run must THROW, naming pin 28 (got: '" << what << "')";
    EXPECT_NE(what.find("iteration 2"), std::string::npos) << "...at the first iteration built from a mixed field (the seed's is legal)";
    EXPECT_NE(what.find("XC ρ 'fitted'"), std::string::npos) << "the route that was refused is the projected FIELD (got: '" << what << "')";
}


// ===== EXPERIMENTAL (scratch): global-μ across k-blocks (item 3 inc 3) =====
// AL_KGRID=n (mesh nxnxn), AL_GLOBAL=0/1 (per-block vs global μ), AL_KT, AL_NMAX.
// I2 (plan §6a fit/grid SEPARATION): the (Delta, uniform) cross cell.  The SAME material through the
// PLANE-WAVE fit (band-limited v_xc on the FFT raster) and through the DELTA fit on the uniform cell
// mesh -- the two v_xc representations must agree to the route-difference class (band-limiting +
// raster-vs-midpoint-mesh quadrature), the same class the Becke-vs-uniform gate measures (~1e-4 Exc).
TEST(GPW_Si, Γ_Uni_DeltaFit_Imp_eqPWFit)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    RunOptions o=OptionsFor(si, "Si PW-fit");
    o.imposeSymmetry=true;   // V1.30: was the DEFAULT; now stated, because an imposition you did not ask for is invisible in the result
    o.solid.densityEcut=20.0;
    o.seed=qchem::ChargeDensity::SeedStrategy::Uniform;
    SCFParams par=ProductionGates(); par.MergeTol=SCFParams{}.MergeTol;
    auto energy=[&]{ GpwReport report("Si "+o.label, false);
                     o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
                     auto r=calc->Result(); EXPECT_TRUE(r) << Why(r);
                     return r ? r->Energy() : 0.0; };

    SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform;                        // (PlaneWave, raster)
    const double P=energy();

    o.label="Si Delta-fit uniform"; o.vxcFit=Hamiltonian::VxcFit::Delta;    // (Delta, uniform mesh)
    SolidQuadratureMesh(o).eCut=o.solid.densityEcut;                                            // resolve rho on the midpoint mesh
    const double D=energy();

    EXPECT_NEAR(D, P, 5e-3)
        << "the delta fit on the uniform cell mesh must reproduce the PW fit on the raster to the "
           "band-limit/quadrature route-difference class (plan 6a fit/grid separation)";
}


// THE XC RUNG FEED (user ruling 2026-11-26, "Auto, with B as the fallback"; lane A; qchem.XCRungPolicy).  The uniform XC raster is rho[D] at
// L0's points; the ladder's completion rung reaches them by B (its pairs collocated again onto L0) or C (the rung on a multiple of L0's
// raster, subsampled).  Two stated-raster arms, one where Auto picks each: x 16/16 puts the rung (which serves the 2 alpha_max pairs) finer
// than L0 by ~sqrt 2 per axis, so B; x 16 under XC L0 40 puts it COARSER than L0, so C (m = 1).  On each arm:
//   - B and C converge to the same energy, well under any eps (C raises Hartree's rung raster, which moves E by the Hartree residual only);
//   - each run's XC sampler audit against the direct pointwise rho[D] (SolidCalculation::AuditXCSampler) is the SAME on both routes, and
//     inside half the default eps;
//   - Auto files its XCRungFeed policy row and runs the route it names, to the bit.
namespace
{
//! The XCRungFeed policy row of the last run filed under \a prefix (each ladder build files one; the run's own is the first).
qchem::report::json XCRungRow(const std::string& prefix)
{
    const auto& G=qchem::report::GlobalReport();
    const qchem::report::json* last=nullptr;
    for (auto it=G.begin(); it!=G.end(); ++it) if (it.key().rfind(prefix,0)==0) last=&it.value();
    if (!last) throw std::logic_error("no filed run "+prefix);
    const auto rows=qchem::policy::Rows(*last, "XCRungFeed");
    if (rows.empty()) throw std::logic_error("run "+prefix+" filed no XCRungFeed policy row");
    return rows.front();
}
//! The two arms on \a lat (\a imposed: the imposed group; a k mesh runs free, the audit's pointwise reference is not star-averaged yet).
void RungFeedArms(const Lattice_3D& lat, const std::string& where, bool imposed)
{
    using R=qchem::policy::XCRungRoute;
    const Material si=qchem::Materials::Get("Si_diamond");
    struct Arm { double rasterX, xcRasterX; const char* autoPick; };
    for (const Arm arm : {Arm{16.0,16.0,"pairsOnL0 (B)"}, Arm{16.0,40.0,"rungMultiple (C)"}})
    {
        struct Out { double E=0.0, auditE=0.0; std::string chosen; };
        auto run=[&](R route, const std::string& tag)
        {
            RunOptions o=OptionsFor(si, "Si "+where+" rung feed "+tag);
            o.solid.densityEcut=20.0; o.imposeSymmetry=imposed;
            SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform;
            o.accuracy.eps=0.0; o.solid.tolerances.rasterX=arm.rasterX; o.solid.tolerances.xcRasterX=arm.xcRasterX;   // STATED rasters: both routes on one ladder
            o.solid.xcRungFeed=route;
            o.scf=ProductionGates();
            Out out;
            {
                GpwReport report(o.label, false);
                auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
                auto r=calc->Result();
                EXPECT_TRUE(r) << Why(r);
                if (r) out.E=r->Energy();
                auto A=calc->AuditXCSampler();
                EXPECT_TRUE(A) << (A ? std::string() : A.Error());
                if (A) out.auditE=A->δE;
            }
            out.chosen=XCRungRow(o.label)["detail"]["chosen"].get<std::string>();
            return out;
        };
        const std::string x=std::to_string(int(arm.rasterX))+"/"+std::to_string(int(arm.xcRasterX));
        const Out b=run(R::PairsOnL0, "B x"+x), c=run(R::RungMultiple, "C x"+x), a=run(R::Auto, "auto x"+x);
        std::cout<<std::setprecision(12)<<"[rung feeds] "<<where<<" x "<<x<<": E_B "<<b.E<<"  E_C "<<c.E<<"  E_auto "<<a.E<<" ("<<a.chosen
                 <<")  audit dE B "<<std::scientific<<std::setprecision(3)<<b.auditE<<" C "<<c.auditE<<std::defaultfloat<<std::endl;
        EXPECT_EQ(b.chosen, "pairsOnL0 (B)");
        EXPECT_EQ(c.chosen, "rungMultiple (C)");
        EXPECT_EQ(a.chosen, arm.autoPick) << "Auto's pick on x "<<x;
        EXPECT_NEAR(b.E, c.E, 1e-8) << "B and C are rho[D] at L0's points: they differ only by Hartree's raised rung under C";
        // The audit measures the WHOLE sampler (the coarse levels' interpolants too: 1.5e-6 on the imposed Γ x 16/16 arm, the same before B/C
        // existed), so the routes' claim is that they agree on it; each must also meet a share of the default eps (half: the XC sampler's).
        EXPECT_NEAR(b.auditE, c.auditE, 1e-10) << "B and C put the same rho[D] at L0's points";
        const double share=0.5*kDefaultAccuracyEps;
        EXPECT_LT(std::fabs(b.auditE), share) << "B's XC feed against the direct pointwise rho[D]";
        EXPECT_LT(std::fabs(c.auditE), share) << "C's XC feed against the direct pointwise rho[D]";
        EXPECT_EQ(a.E, std::string(arm.autoPick)==b.chosen ? b.E : c.E) << "Auto runs the route its row names";
    }
}
} //anon
TEST(GPW_Si, Γ_Uni_Imp_RungFeedsAgree)
{
    RungFeedArms(LatticeOf(qchem::Materials::Get("Si_diamond")), "Gamma", true);
}
// The same on a mesh that MIXES block realness (the controller, 2026-11-26): Γ-centred k411 holds Γ and the TRIM (1/2,0,0), both real, and
// (±1/4,0,0), complex.  The scatter has one kernel for every block (realness enters only through the block's phase table, c = Re[D phase]),
// so B's masked collocation takes each block's own path, exactly as Hartree's does.
TEST(GPW_Si, k411_Uni_RungFeedsAgree)
{
    RungFeedArms(LatticeOf(qchem::Materials::Get("Si_diamond"), ivec3_t(4,1,1)), "k411", false);
}


// THE V2.3 GATE (doc/CleanupCandidates.md V2.3, run 2026-09-14): the POLARIZED PLANE-WAVE fit route.  The row
// said a polarized Ham_PW_DFT THROWS under VxcFit::PlaneWave because the raster route had no per-spin rho
// cache; the raster route grew RhoPol/RefreshPol on 2026-08-28 and since V1.37 step 3 the one XC term asks it
// for the pair on any fit basis -- but nothing had ever RUN it.  Same cell and recipe as the (PlaneWave,
// raster) arm above, as the EXPLICIT two-channel singlet (nUp=nDn=4): the zeta=0 collapse must land on the
// unpolarized PW-fit answer, exactly as GPW_Si.Γ_Imp_Pol_eqUnpol pins it on the Becke route.
TEST(GPW_Si, Γ_Uni_PWFit_Imp_Pol_eqUnpol)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    RunOptions o=OptionsFor(si, "Si PW-fit unpol");
    o.imposeSymmetry=true;
    o.solid.densityEcut=20.0;
    o.seed=qchem::ChargeDensity::SeedStrategy::Uniform;
    SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform;   // (PlaneWave, raster): Auto resolves the PW fit here
    SCFParams par=ProductionGates(); par.MergeTol=SCFParams{}.MergeTol;
    struct Arm { double charge, E; };
    auto arm=[&]() -> Arm { GpwReport report("Si "+o.label, false);
                            o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
                            auto r=calc->Result(); EXPECT_TRUE(r) << Why(r);
                            return r ? Arm{r->TotalCharge(), r->Energy()} : Arm{0,0}; };
    const Arm U=arm();

    o.label="Si PW-fit pol-singlet"; o.multiplicity=1; o.spin=SpinGroup::Polarized; o.spins={0,0};   // the explicit two-channel singlet on the SAME route
    const Arm P=arm();
    EXPECT_NEAR(P.charge, 8.0, 1e-6);
    EXPECT_NEAR(P.E, U.E, 1e-6)                            // measured 6e-9 on 2026-09-14, same 17 iterations
        << "zeta=0 collapse on the plane-wave fit route: v^sigma(rho/2,rho/2) == v(rho) pointwise, so the "
           "two-channel singlet must reproduce the unpolarized PW-fit answer";
}


// (1) THE REAL-MATERIAL SCF: crystalline silicon (diamond) primitive cell at Gamma, driven end-to-end by
// the framework cSCFIterator through the plane-wave Kohn-Sham Hamiltonian on a GAUSSIAN (GPW) basis.  8
// valence electrons (2 x Zion 4) fill a closed shell (sigma_g^2 sigma_u^2 pi_u^4), so it converges cleanly.
// With the G-space local PP (box-independent, PW G=0/alignment convention) the total is now PHYSICAL:
// Etot=-8.248 -- close to the plane-wave bulk-Si -7.2273 (Ecut=4) / converged ~-7.9.  The residual ~1 Ha is
// the Rcut=0 over-binding (home-cell electrons, no inter-cell screening, feel the full periodic ion Ewald);
// true bulk (Rcut>0) awaits the overlap-conditioning fix.  A did-E-move regression anchor (pin the value).
// (1c) MULTI-K PLUMBING: a 2x1x1 Monkhorst-Pack mesh (2 k-points), SR basis, Rcut=2a.  The ANALYTIC
// collocation always sums the screened cross-cell pair offsets (with their Bloch phases), so there is no
// "Rcut=0 makes every k-block a copy of Gamma" shortcut any more -- the 2-point mesh has REAL dispersion, and
// this pins its BZ-weighted total.  What the gate protects is the multi-k machinery: one GPW_IBS per BZ
// k-point (GPW_BasisSet iterating MakeKMesh WITH BZ weights), the multi-block GetIrreps, Crystal_EC's
// BZ-weighted (Sum_k w_k) occupation, the per-irrep k-loop, and the BZ-summed charge/energy (it caught a
// missing BZ weight -> charge x Nk).  Energy-gated at the fit floor like the Gamma anchor.
// ★ RE-ENABLED 2026-09-09, AND IT IS THE GATE ON KP-0.  Disabled since 2026-07-20; when it was run again
// on 2026-09-09 it reported charge=12 against 8 valence electrons, with its own banner saying why --
// "[IBZ] 2 k-points -> 2 irreducible; Σw=1.5", and 8 x 1.5 = 12 exactly.  The IBZ star weights did not
// sum to 1 because `FoldGrid` applied the reciprocal op U to the grid INDEX vector and let the mod-N wrap
// place the image: on an ANISOTROPIC 2x1x1 mesh an axis-permuting cubic op is not a mesh symmetry at all,
// so the action was not a bijection and the two "orbits" overlapped (sizes 1 and 2 on a 2-point grid).
// The index action is the CONJUGATED matrix M=D U D^{-1}; ops with non-integral M are not mesh symmetries
// and are now skipped wholesale (src/Symmetry/Lattice_3D/Imp/Fold.C, gates in src/Symmetry/tests/L_Fold.C).
// The charge assertion below is the one that caught it, and it is the kind that CANNOT go stale: 8 valence
// electrons is physics, not a banked number.  It runs in ~3 s.
TEST(GPW_Si, k211_Imp_Anchor)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si, ivec3_t(2,1,1));   // 2 k-points: Gamma + the zone-boundary k=1/2 (real +-1 phases)
    RunOptions o=OptionsFor(si, "Si SR 2x1x1");
    o.solid.densityEcut=20.0; o.imposeSymmetry=true;   // IMPOSED, as every RunGPW anchor was (its default; V1.30)
    SCFParams par=ProductionGates();
    GpwReport report("Si "+o.label, par.Verbose);
    o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
    auto R=calc->Result();
    ASSERT_TRUE(R) << Why(R);
    EXPECT_NEAR(R->TotalCharge(), 8.0, 1e-6);                  // 8 valence e- (BZ-weighted Sum_k, not x Nk)
    // Did-E-move anchor, RE-PINNED 2026-09-09 to the value measured with correct weights (was -7.45137,
    // banked 2026-07-15 before the IBZ fold path existed; the run drifted 1.6e-3 over the intervening GPW
    // work and stayed inside this 5e-3 fit-floor window throughout).  JUDGED, not just refreshed: the
    // Gamma-point 2x1x1 SUPERCELL -- band-folding-equivalent, a fully independent route -- gives
    // -7.451621 per primitive cell (DISABLED_SiSupercellLadder, SI_LADDER=2,1,1, itself still descending
    // at its iteration cap), so the two routes agree to 1.3e-3 and bracket the old anchor.
    EXPECT_NEAR(R->Energy(), -7.45294, 5e-3);
}


// DISPERSIVE MULTI-K BULK -- RE-ENABLED 2026-09-15 (5.8 s after the 2026-08 box-walk work; it was parked at
// "~4 min" in July) -- the first REAL bulk GPW, unblocked by the KB
// Bloch-orbital fix (Rcut>0 now correct).  Gamma-centred 2x2x2 MP, SIPP_SR, Rcut=2a: charge stays 8 and the
// total drops with k-sampling (Gamma -7.11467 -> 2x1x1 -7.451 -> 2x2x2 -7.778 -- real dispersion).
// CROSS-CHECK vs CP2K AT THE SAME GAMMA-CENTRED MESH: -7.7778 vs CP2K -7.77846 (~0.7 mHa, the N=32 grid gap;
// deck UnitTests/CP2K/si_fcc_gpw_222_gamma.inp).  The 90 mHa vs CP2K's DEFAULT -7.86744 is the k-CONVENTION:
// Gamma-centred here (kShift=0) vs CP2K's classic SHIFTED MONKHORST-PACK (k at +/-1/4).  The shifted grid is
// the sibling test below (kShift=1/2).  The general-k PHYSICS is validated at both.
TEST(GPW_Si, k222_CP2K)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si, ivec3_t(2,2,2));
    RunOptions o=OptionsFor(si, "Si 2x2x2 Gamma-centred (free)");
    o.solid.densityEcut=20.0; o.imposeSymmetry=false;      // FREE (2026-09-15): the full 8-k mesh; GPW_Si.k222_Imp_CP2K is the IMPOSED arm at the same anchor
    SCFParams par=TightGates(60);
    GpwReport report("Si "+o.label, par.Verbose);
    o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
    auto R=calc->Result();
    ASSERT_TRUE(R) << Why(R);
    EXPECT_NEAR(R->TotalCharge(), 8.0, 1e-6);
    EXPECT_NEAR(R->Energy(), -7.77846, 3e-3) << "GPW 2x2x2 Gamma-centred vs CP2K same-mesh -7.77846";
}


// (item 5, IBZ) NON-SYMMORPHIC -- diamond Si (FCC lattice + a 2-atom basis at (0,0,0),(¼,¼,¼)) is space group
// Fd-3m: NON-symmorphic (the two sublattices are related by a glide, τ=(¼,¼,¼)≠0).  The k-FOLD reaches the full
// Oh (3 irreducible k-points, same as FCC Al on this lattice): the τ=0 Td subgroup + time reversal (k→−k) already
// supplies the inversion Td lacks.  The DENSITY star-average now carries the glide τ: the G-space Hartree via the
// e^{+2πi(Um)·τ} phase (SymmetrizeGMap over the operations) and the real-space XC raster via the exact
// FFT fractional shift ρ(W·x+τ) (SymmetrizeRaster over the operations).  So the IBZ-reduced total now
// reproduces the full-mesh Γ-centred 2×2×2 exactly (was −8.259, ~0.48 Ha off, under the old τ=0 W-only guard).
TEST(GPW_Si, k222_Imp_CP2K)
{
    const Material si=qchem::Materials::Get("Si_diamond");    // diamond = FCC + the glide-related 2nd sublattice (non-symmorphic)
    const Lattice_3D lat=LatticeOf(si, ivec3_t(2,2,2));
    RunOptions o=OptionsFor(si, "Si diamond IBZ");
    o.solid.densityEcut=20.0; o.imposeSymmetry=true;
    o.seed=qchem::ChargeDensity::SeedStrategy::Uniform;
    GpwReport report("Si "+o.label, false);
    o.scf=ProductionGates(); auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
    auto R=calc->Result();
    ASSERT_TRUE(R) << Why(R);
    // Target: the IBZ-reduced total reproduces the full-mesh Γ-centred 2×2×2 (DISABLED_SR_2x2x2GammaCentred,
    // -7.77846) to grid/SCF tolerance -- the non-symmorphic glide τ-phase makes the reduced density exact
    // (measured -7.77847, ~1e-5 vs the full mesh; the fold reaches 3 irreducible k-points under the full Oh).
    EXPECT_NEAR(R->Energy(), -7.77846, 2e-3)
        << "diamond Si (non-symmorphic Fd-3m): IBZ density symmetrization with the glide τ-phase must match the "
           "full mesh -7.77846 (G-space e^{+2πi(Um)·τ} + real-space FFT τ-shift)";
}


// THE W1 GATE (doc/SymmetryUpgradePlan.md §6a): Becke XC under IBZ.  BeckeFit_IBS group-averages its
// mesh INVARIANT and star-averages rho every iteration (the SymmetrizeRaster hook, exact orbit-mean
// projector); on the converged SYMMETRIC density the invariant mesh integrates identically to the
// single-orientation mesh (Q_inv(f)==Q(f) for a symmetric f), so the IBZ run must reproduce the
// full-mesh Becke run to the IBZ class -- the Becke sibling of GPW_Si.k222_Imp_CP2K, with the
// non-symmorphic glide tau exercised through the torus fold + MakeInvariant.  COARSE explicit Becke
// recipe on BOTH arms: the gate compares like against like, so grid quality cancels (and the
// imposed arm's group-average mesh growth stays affordable).
TEST(GPW_Si, k222_Becke_Imp_eqFree)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si, ivec3_t(2,2,2));
    RunOptions o=OptionsFor(si, "Si diamond Becke FULL");
    o.solid.densityEcut=20.0;
    o.quadratureMesh=qcMesh::BeckeXCParams(15, 2.0, 9);          // explicit coarse Becke (nR=15, GL-9), same on both arms
    o.seed=qchem::ChargeDensity::SeedStrategy::Uniform;
    auto energy=[&]{ GpwReport report("Si "+o.label, false);
                     o.scf=ProductionGates(); auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
                     auto r=calc->Result(); EXPECT_TRUE(r) << Why(r);
                     return r ? r->Energy() : 0.0; };

    o.imposeSymmetry=false;
    const double F=energy();
    o.label="Si diamond Becke IBZ"; o.imposeSymmetry=true;
    const double R=energy();

    std::cout<<"[Becke IBZ gate] full="<<F<<" reduced="<<R<<" dE="<<R-F<<std::endl;
    // Tolerance = the RULE-DIFFERENCE class at this deliberately coarse L: the free arm runs GL-9
    // (50 dirs), the imposed arm the MIXED-rule site-adapted minimal grid (degree-9-exact, ~76
    // dirs/atom) -- measured 2.0e-3 at L=9, collapsing with L (passes 2e-3 already at L=17; both
    // rules sit on the comparison floor at the production L=29).
    EXPECT_NEAR(R, F, 3e-3)
        << "Becke+IBZ must reproduce Becke+full-mesh (the W1 star-average makes the reduced density exact "
           "on the invariant Becke mesh; doc/SymmetryUpgradePlan.md 6a)";
}


// THE +U OCCUPATIONS ON A FOLDED k MESH (lane H 2026-12-11).  +U's n is a k-SUM of per-block projections, n = Sum_k w_k n_k.  An
// imposed run builds only the irreducible blocks, and Sum_IBZ w_k n_k is NOT the full-mesh n: a block's n_k carries the orientation of
// its own k, and only the whole star averages it.  The run completes the sum by averaging over the fold group,
// Sum_star n_k' = (|star|/|G|) Sum_g D(g) n_k D(g)^T, with a site the op carries elsewhere feeding that site's manifold.  Claim: the
// folded run reproduces the full mesh, energy, E_U and every manifold's occupation spectrum, on one stated grid (the Al twin's recipe).
// Two origins: atom-centred, where the fold group is Td and fixes each site; and bond-centred, where it is D3d and SWAPS the two sites
// (inversion and the C2s), so the site map and the rotation's orientation are both exercised.  NM here; the FM twin below is the
// magnetic fold.
//   THE FLOOR, measured (2026-12-11): on this stated grid an imposed run and a free one differ by ~6 μHa with NO +U at all (the free
// run's raster density is not exactly symmetric; the imposed one is star-averaged).  So each origin also runs the U = 0 pair, and the
// gate is the +U pair's gap MINUS that one: the fold's own error.  Before the completion that difference was 65 mHa (E_U +0.0655 free
// against -0.0055 IBZ, the IBZ max lambda 1.377); with it, a few 1e-7.  The spectra carry the floor's density difference (~2e-6).
struct FoldedHubbardArm { double E=0, EU=0; std::vector<rvec_t> lambda; std::vector<double> Ueff, chargeUp, chargeDn, UeffBare, chargeBare, moment; };
static FoldedHubbardArm SiFoldedHubbardArm(double origin, bool imposed, bool ferro, bool withU=true,
                                           qchem::Hamiltonian::ACBN0Occupancy occ=qchem::Hamiltonian::ACBN0Occupancy::Matrix, bool onBasisFunctions=false)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {origin, origin, origin});
    cell.AddAtom(14, {0.25+origin, 0.25+origin, 0.25+origin});
    const Lattice_3D lat(cell, ivec3_t(2,2,2));
    RunOptions o=OptionsFor(si, std::string("Si k222 U=2 eV p, origin ")+(origin==0.0 ? "atom" : "bond")+(ferro ? ", FM m=2" : "")
                                +(imposed ? ", IBZ" : ", full mesh"));
    o.imposeSymmetry=imposed;
    o.solid.densityEcut=20.0; o.accuracy.eps=0.0;                       // ONE stated raster, no pilot: the claim is the fold, not the grid
    SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform;       // ... and one XC grid for both arms
    if (withU && onBasisFunctions) o.solid.hubbard={HubbardU_SiteLMultiplets(0,1,2.0), HubbardU_SiteLMultiplets(1,1,2.0)};
    else if (withU)                o.solid.hubbard={HubbardU(0,1,2.0), HubbardU(1,1,2.0)};
    else       o.label+=", U=0 control";
    SCFParams par=Gates(80, 1e-7, std::nullopt);
    if (ferro) { o.spin=SpinGroup::Polarized; o.multiplicity=3; o.spins={1,1}; par.SmearingkT=0.01; }
    o.scf=par;
    auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(cell), o)).TakeValue();
    (void)calc->Converge();
    auto R=calc->Result();
    EXPECT_TRUE(R) << o.label << ": " << Why(R);
    if (!R) return {};
    EXPECT_NEAR(R->TotalCharge(), 8.0, 1e-6) << o.label;
    FoldedHubbardArm a{R->Energy(), withU ? R->EnergyTerms()["E_U"] : 0.0, calc->HubbardOccupationSpectra(), {}, {}, {}, {}, {}, {}};
    if (withU)
    {   // ACBN0 and the [U table] walk on the converged state: both sum per-manifold matrices over the run's k-blocks, which an imposed run
        // completes through the term's ONE k-sum completion (HubbardChannels::CompleteKSum; it refused a folded run before 2026-12-16)
        for (const auto& e : calc->EstimateHubbardU(occ))
        {
            a.Ueff.push_back(e.Ueff()); a.chargeUp.push_back(e.chargeUp); a.chargeDn.push_back(e.chargeDn);
            a.UeffBare.push_back(e.UbarBare-e.JbarBare); a.chargeBare.push_back(e.chargeUpBare+e.chargeDnBare);
        }
        a.moment=calc->MakeHubbardMoments();
    }
    return a;
}
static void ExpectFoldedHubbardEqFull(bool ferro)
{
    for (double origin : {0.0, -0.125})
    {
        const FoldedHubbardArm F=SiFoldedHubbardArm(origin, false, ferro), I=SiFoldedHubbardArm(origin, true, ferro);
        const FoldedHubbardArm F0=SiFoldedHubbardArm(origin, false, ferro, false), I0=SiFoldedHubbardArm(origin, true, ferro, false);
        const double gapU=I.E-F.E, gap0=I0.E-F0.E;
        std::cout << "[+U fold] origin " << origin << (ferro ? " FM" : " NM") << ": full " << std::setprecision(12) << F.E << " IBZ " << I.E
                  << " gap " << gapU << "  (U=0 gap " << gap0 << ", the fold's own " << gapU-gap0 << ")  E_U " << F.EU << " / " << I.EU << std::endl;
        EXPECT_LT(std::fabs(gap0), 2e-5) << "origin " << origin << ": the U=0 imposed-vs-free floor on this grid (measured ~6e-6)";
        EXPECT_NEAR(gapU, gap0, 1e-6) << "origin " << origin << ": the folded +U run reproduces the full mesh, up to the U=0 floor";
        EXPECT_NEAR(I.EU, F.EU, 1e-6) << "origin " << origin << ": E_U is a function of n, so a wrong n moves it first";
        EXPECT_GT(F.EU, 0.0) << "Sum U/2 lambda(1-lambda) >= 0 on a physical n";
        // ACBN0 on the folded run, in the MATRIX renormalisation (user ruling 2026-12-17, OpenWork 3E option (a)): every sum is a function of
        // the density, so the completed IBZ sum IS the full mesh's and the two equivalent sites agree, each to the GROUND STATES' own floor.
        // (The paper's per-orbital form put 2.0e-5 Ha between the free run's two sites at the atom-centred origin: its weight N-bar_i
        // follows the eigenvectors, which the raster's ~1e-6 site asymmetry mixes over their gaps; the matrix form leaves 1.3e-6, the size
        // of that asymmetry in the bare charge, 9e-7.)
        ASSERT_EQ(I.Ueff.size(), F.Ueff.size());
        ASSERT_EQ(F.Ueff.size(), 2u) << "one p manifold per Si";
        const double spreadU=std::fabs(F.Ueff[0]-F.Ueff[1]);
        std::cout << "[+U fold] ACBN0 free sites' U_eff spread " << std::setprecision(12) << spreadU << ", renormalised charge spread "
                  << std::fabs(F.chargeUp[0]-F.chargeUp[1]) << std::endl;
        // The floor: the atom-centred raster is not symmetric under the site swap, which moves the bare charge 9e-7 between the sites
        // (measured 2026-12-17); U_eff ~ charge^2 / pairs carries it at ~1.5x.  A factor ~4 margin.
        EXPECT_LT(spreadU, 5e-6) << "origin " << origin << ": the free run's two equivalent sites, to the ground state's own asymmetry";
        for (size_t M=0;M<F.Ueff.size();M++)
        {
            std::cout << "[+U fold] ACBN0 manifold " << M << ": U_eff full " << std::setprecision(12) << F.Ueff[M] << " IBZ " << I.Ueff[M]
                      << "  bare U " << F.UeffBare[M] << " / " << I.UeffBare[M] << "  charge " << F.chargeUp[M] << " / " << I.chargeUp[M]
                      << "  bare charge " << F.chargeBare[M] << " / " << I.chargeBare[M] << std::endl;
            EXPECT_NEAR(I.UeffBare[M],   F.UeffBare[M],   1e-6) << "origin " << origin << ", manifold " << M << ": ACBN0's bare U (Ha)";
            // The bare charge is Tr n over both channels: six spin-orbital eigenvalues, each carrying the two ground states' ~2e-6 (the
            // spectra's floor above), so 6 x 2e-6 with a factor 2 margin (measured 2026-12-16: 1.0e-5 atom-centred, 3.6e-6 bond-centred).
            EXPECT_NEAR(I.chargeBare[M], F.chargeBare[M], 3e-5) << "origin " << origin << ", manifold " << M << ": the bare Löwdin charge";
            // The renormalised U and charge to the same ground-state floor, which the renormalisation AMPLIFIES (it is second order in the
            // occupations): measured 2026-12-17, atom-centred manifold 1, the worst: U_eff NM 5.5e-6, FM 1.35e-5; the up-channel renormalised
            // charge NM 2.8e-5, FM 5.4e-5, against the bare (both-channel) charge's 9.5e-6 / 1.1e-5 there.  About a factor 2 margin.  The
            // free run's own two sites agree far tighter (above), so what is left here is the imposed and free ground states' difference.
            EXPECT_NEAR(I.Ueff[M],     F.Ueff[M],     3e-5) << "origin " << origin << ", manifold " << M << ": the renormalised U_eff (Ha)";
            EXPECT_NEAR(I.chargeUp[M], F.chargeUp[M], 1e-4) << "origin " << origin << ", manifold " << M << ": the renormalised charge";
            EXPECT_GT(F.Ueff[M], 0.0) << "a screened U on Si p is positive";
        }
        ASSERT_EQ(I.moment.size(), F.moment.size());
        for (size_t M=0;M<F.moment.size();M++)
            EXPECT_NEAR(I.moment[M], F.moment[M], 1e-5) << "origin " << origin << ", manifold " << M << ": the [U table] walk's moment";
        ASSERT_EQ(I.lambda.size(), F.lambda.size());
        ASSERT_FALSE(F.lambda.empty()) << "the run carries +U";
        for (size_t c=0;c<F.lambda.size();c++)
        {
            ASSERT_EQ(I.lambda[c].size(), F.lambda[c].size());
            for (size_t i=0;i<F.lambda[c].size();i++)
            {
                EXPECT_NEAR(I.lambda[c][i], F.lambda[c][i], 1e-5) << "origin " << origin << ", channel x manifold " << c << ", eigenvalue " << i
                                                                 << " (the floor's density difference moves it ~2e-6)";
                EXPECT_LE(I.lambda[c][i], 1.0+1e-9) << "a spin-orbital holds at most one electron";
            }
        }
    }
}
TEST(GPW_Si, k222_Uni_U_Imp_eqFree)               { ExpectFoldedHubbardEqFull(false); }
TEST(GPW_Si, k222_Uni_U_Imp_Pol_Smear_eqFree_Long)   // 74 s solo (2026-12-15); the unpolarized twin above keeps the fold claim short
{ ExpectFoldedHubbardEqFull(true); }
//! The same when the manifolds are the basis's own p functions (several sets on each atom), whose images the completion takes from the block's seeds.  The bond-centred origin, where
//! the operations exchange the two atoms.  The gates are the twin's floor of the U=0 pair (6e-6, factor 3): without the completion E_U is wrong by tens of mHa.
TEST(GPW_Si, k222_Uni_U_LMult_Imp_eqFree)
{
    const auto occ=qchem::Hamiltonian::ACBN0Occupancy::Matrix;
    const FoldedHubbardArm F=SiFoldedHubbardArm(-0.125, false, false, true, occ, true), I=SiFoldedHubbardArm(-0.125, true, false, true, occ, true);
    std::cout << "[+U fold, basis functions] full " << std::setprecision(12) << F.E << " IBZ " << I.E << " gap " << I.E-F.E << "  E_U " << F.EU << " / " << I.EU << std::endl;
    EXPECT_NEAR(I.E,  F.E,  2e-5);
    EXPECT_NEAR(I.EU, F.EU, 2e-5);
    EXPECT_GT(F.EU, 1e-3) << "a U that acts";
    ASSERT_EQ(I.lambda.size(), F.lambda.size());
    ASSERT_FALSE(F.lambda.empty());
    for (size_t c=0;c<F.lambda.size();c++)
    {
        ASSERT_EQ(I.lambda[c].size(), F.lambda[c].size());
        for (size_t i=0;i<F.lambda[c].size();i++) EXPECT_NEAR(I.lambda[c][i], F.lambda[c][i], 2e-5) << "channel x manifold " << c << ", eigenvalue " << i;
    }
}


// THE IMPOSED GGA (lane S 2026-12-02; design side-session-notes lane-s-gradrho-fold-DESIGN.md): with imposed symmetry the run keeps the
// IBZ k-blocks and star-averages rho over the invariant Becke mesh's orbits -- and now grad rho with it, as a VECTOR (each member's gradient
// rotated back by its op, the representative's projected onto its stabiliser's invariant subspace; FoldedMesh::SymmetrizeGradSpin).  The
// {v, w} gather applies no projection.  Claim: PBE imposed reproduces PBE free on the SAME invariant mesh (the free arm's default
// quadratureMeshSymmetric) to the SCF's own convergence, and the run's health measure max|Qw-w|/max|w| reads roundoff.  At k222 the IBZ k-sum
// leaves the raw grad rho far from the group (R2.1 reads ~0.17 on rho), so the fold does real work.  Measured 2026-12-02 on the stated
// nR=40/L=17 mesh: free -7.7243166382, imposed -7.7243166390 (8e-10); this gate's coarse mesh keeps it short.
TEST(GPW_Si, k222_Becke_PBE_Imp_eqFree)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si, ivec3_t(2,2,2));
    RunOptions o=OptionsFor(si, "Si diamond Becke PBE free");
    o.solid.densityEcut=20.0;
    o.model=qchem::Hamiltonian::Model::PBE; o.pp=std::string("gth-pbe-valence");
    o.quadratureMesh=qcMesh::BeckeXCParams(15, 2.0, 9);   // explicit coarse Becke; the free arm's mesh is the same invariant one (quadratureMeshSymmetric)
    SolidQuadratureMesh(o).cellKind=qcMesh::CellKind::RecipeStated(qcMesh::UnitCellKind::Becke);
    o.solid.quadratureMeshSymmetric=true;   // STATED: the free arm samples on the imposed arm's invariant mesh, for a roundoff-class comparison (unstated is policy QuadratureMeshInvariance: plain)
    o.seed=qchem::ChargeDensity::SeedStrategy::Uniform;
    struct Arm {double E; std::optional<double> health; size_t it;};
    auto run=[&]{ GpwReport report("Si "+o.label, false);
                  o.scf=TightGates(60); auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
                  auto r=calc->Result(); EXPECT_TRUE(r) << Why(r);
                  return Arm{r ? r->Energy() : 0.0, calc->LastIterateTerms().charge.xcAdjointResidual, calc->IterationCount()}; };
    o.imposeSymmetry=false;
    const Arm F=run();
    o.label="Si diamond Becke PBE imposed"; o.imposeSymmetry=true;
    const Arm R=run();
    std::cout<<std::setprecision(12)<<"[imposed GGA] free="<<F.E<<" ("<<F.it<<" it) imposed="<<R.E<<" ("<<R.it<<" it) dE="<<R.E-F.E
             <<" health="<<(R.health ? *R.health : -1.0)<<std::endl;
    // Measured 2026-12-02: -5.6e-9 (9 iterations both).  Not roundoff: the IBZ and full-k SCFs stop at their own Drho 1e-6, so the
    // gate is the convergence class, ~5x the measured gap.
    EXPECT_NEAR(R.E, F.E, 3e-8) << "imposed PBE must be free PBE on the same invariant mesh (TightGates: Drho 1e-6)";
    ASSERT_TRUE(R.health) << "an imposed GGA reports its adjoint's health";
    EXPECT_LT(*R.health, 1e-12) << "the GGA adjoint w is covariant on a healthy fold: Q w = w to roundoff";
    ASSERT_TRUE(F.health);
    EXPECT_EQ(*F.health, 0.0) << "a free run has no fold: 0 by definition";
}


// SHIFTED Monkhorst-Pack (kShift=½ → k at ±¼ = CP2K's DEFAULT MONKHORST-PACK 2 2 2) -- the apples-to-apples
// match to CP2K's shipped 2x2x2 reference -7.86744 (deck si_fcc_gpw_222.inp).  This is the FIRST run with a
// genuinely COMPLEX Bloch phase e^{ik·R} (not ±1), so the density matrix D and every k-block matrix are
// genuinely complex -- the exact case that exposed (and now validates the fix for) TWO complex-only bugs
// (doc/GPWPlan.md, "Complex-k GPW FIXED", 2026-07-10):
//   1. GPW_Evaluator::BuildWeights conjugated the BRA (i) instead of the KET (j) collocation slot, so the
//      Fourier density rho-tilde was the TRANSPOSE-density D^T (a different real field at complex k) -> the
//      Hartree/XC drive was inconsistent with the physical density (IrrepCD::operator() / the PW delta path).
//   2. GPW_Evaluator::MakeSeparablePP summed the KB projector images with e^{+ik·R} instead of e^{-ik·R};
//      the correct Bloch projection b_i=<chi_i^k|beta_home> tiles all-space with a CONJUGATED image phase.
//      At complex k this HALVED the nonlocal-PP trace (Vnl 42->22) -> a spurious deep core level -> over-bind.
// Both are inert at Gamma / half-integer k (phase ±1 self-conjugate), so every committed anchor is unchanged;
// they matter ONLY here.  Grid-matched to CP2K's mesh.
// ENABLED 2026-07-15 (\S0a complex-k revalidation): the ANALYTIC collocate/integrate kernels reproduce the
// CP2K shifted-MP reference -- Rcut=2a gave -7.86724 (0.20 mHa), and the run is affordable now (the stream
// cache + the phase-independent integrate memo make the 8 k-blocks share the static sweeps: ~2.5 min).
// Rcut switched to AUTO for scheme consistency with the enabled anchors (both sides parameter-free).
//
// RE-ENABLED (undisabled) 2026-08-19, and it is the point of the whole exercise: while this test sat
// DISABLED it silently ROTTED to -3.7351, and nothing caught it because it is the ONLY fractional-k SCF
// coverage in the suite -- every other k in every other test is TRIM, where the Bloch phases are +-1 and
// the defect is structurally invisible.  The cause was the D-aware integrate-back screen testing
// |Re(D_ij e^{-ik.R_n})| as if it were a magnitude: at a quarter-integer k that real part vanishes for
// every ODD offset, so the Hartree/XC matrix lost its entire imaginary part (doc/Benchmark.md footnote 1).
// It now runs in ~14 s (not the ~2.5 min the note above records), so there is no cost argument for hiding
// it again.  A DISABLED regression test is a test that will be wrong when you next need it.
TEST(GPW_Si, k222s_Imp_CP2K)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si, ivec3_t(2,2,2));
    RunOptions o=OptionsFor(si, "Si 2x2x2 shifted MP (k=±¼)");
    o.solid.densityEcut=20.0; o.imposeSymmetry=true; o.solid.kShift=rvec3_t(0.5,0.5,0.5);
    SCFParams par=TightGates(60);
    GpwReport report("Si "+o.label, par.Verbose);
    o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
    auto R=calc->Result();
    ASSERT_TRUE(R) << "the shifted mesh must converge, not merely stop: " << Why(R);
    EXPECT_NEAR(R->TotalCharge(), 8.0, 1e-6);
    // vs CP2K's OWN shifted 2x2x2 deck (scripts/bench 2026-08-19: -7.867436530).  Measured -7.867453736 =
    // the FREE run to the µHa, 17 µHa from CP2K.  Until 2026-10-01 this read -7.868473 (1.02 mHa low): the
    // shifted fcc mesh is NOT Oh-invariant, the k-fold used only the mesh subgroup, but rho was star-averaged
    // over all 48 ops -- an Oh-orbit k-set larger than the one the bands were summed over.
    EXPECT_NEAR(R->Energy(), -7.86744, 1e-4) << "GPW 2x2x2 shifted MP (CP2K default) vs -7.86744";
}


// THE δ FIT'S SHARED-IMAGE ORBITAL TABLES, END TO END (controller, 2026-11-19).  `auto` takes the lower
// peak, and since the wall calibration is claimed only on >= 8 complex blocks it picks `dense` everywhere
// in the suite -- so this twin STATES `images` and pins it to its `dense` sibling through a full SCF.  The
// FREE shifted 2x2x2 mesh is the run the calibration was measured in: 8 complex blocks, 0 real (no TRIM
// k at ±¼), on an explicit coarse Becke mesh (the δ fit is the Becke route; the raster has no Φ tables).
// Claim: the two realizations are the SAME arithmetic up to the summation order of the image phasing,
// so E agrees to roundoff and the SCF takes the same path (same iteration count).
TEST(GPW_Si, k222s_Becke_eqImages)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si, ivec3_t(2,2,2));
    RunOptions o=OptionsFor(si, "Si 2x2x2 shifted Becke");
    o.solid.densityEcut=20.0; o.imposeSymmetry=false; o.solid.kShift=rvec3_t(0.5,0.5,0.5);
    o.quadratureMesh=qcMesh::BeckeXCParams(15, 2.0, 9);          // explicit coarse Becke, same on both arms
    o.seed=qchem::ChargeDensity::SeedStrategy::Uniform;
    auto run=[&](qchem::policy::XCOrbitalTables t)
    {
        o.solid.xcOrbitalTables=t;
        GpwReport report("Si "+o.label, false);
        o.scf=ProductionGates();
        auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
        auto r=calc->Result(); EXPECT_TRUE(r) << Why(r);
        return r ? std::pair<double,size_t>{r->Energy(), r->IterationCount()} : std::pair<double,size_t>{0.0, 0};
    };
    const auto [Ed, nd]=run(qchem::policy::XCOrbitalTables::Dense);
    const auto [Ei, ni]=run(qchem::policy::XCOrbitalTables::Images);
    std::cout<<std::setprecision(12)<<"[images twin] dense="<<Ed<<" ("<<nd<<" it) images="<<Ei<<" ("<<ni<<" it) dE="<<Ei-Ed<<std::endl;
    EXPECT_NEAR(Ei, Ed, 1e-10) << "the images record must give the dense tables' energy to roundoff";
    EXPECT_EQ(ni, nd) << "the same arithmetic must take the same SCF path";
}


//  STEP 4's MIXED-MESH acceptance, at the smallest genuinely mixed mesh: N=(3,1,1) has ONE TRIM point
//  (Γ -- 2·1/3 is no reciprocal-lattice vector) beside two complex blocks (k=±1/3), so ONE composite
//  carries both child scalars through the full SCF -- the case Γ-only cannot reach.  (A 3×3×3 run is
//  the same code path 27 blocks wide; this keeps the gate's wall-time at ~3 Γ runs.)
TEST(GPW_Si, k311_eqCplx)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si, ivec3_t(3,1,1));
    ExpectRealComplexTwins(lat, si, "Si (3,1,1) mixed-mesh real-vs-complex");
}


//  MOM ON A MIXED MESH -- the END-TO-END gate for the R2.21 state split (flagged at that item's
//  landing, added here at the merge).  Until R2.21, a real TRIM block had nowhere to put its
//  mat_t<double> MOM reference (the references were typed by the RUN), so switching MOM on made a
//  flipped run THROW mid-SCF -- after the basis, seed and first Fock were already paid for.  Now each
//  block's reference lives in the shared OccupationState under its OWN scalar, so the real child fills
//  under a genuine OccupationPolicy<double> and the run keeps one ledger.
//
//  The gate drives the case that could not previously run AT ALL: (3,1,1) -- one real Γ block beside
//  two complex ±⅓ blocks -- with MOM armed early (MOMStartIter=2, so the reference is captured and
//  consulted well inside the run), real vs complex (the ComplexBlocks hook).  Equal converged energy = the real block's
//  reference was captured, scored and applied exactly as its complex twin's.
TEST(GPW_Si, k311_Uni_MOM_eqCplx)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si, ivec3_t(3,1,1));

    SCFParams par;
    par.NMaxIter=60; par.MinΔρPerElectron=1e-3; par.MinΔE=1e-6;
    par.MinΔFD=std::nullopt; par.MinVirial=std::nullopt; par.MinFD=std::nullopt; par.StartingRelaxRo=0.3; par.MergeTol=1e-4;
    par.UseMOM=true; par.MOMStartIter=2;              // armed EARLY: the reference must be live in-run

    auto on=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), {.Nelec=8, .species={{"Si",4}}, .scf=par, .solid={.densityEcut=20.0}})).TakeValue(); (void)on->Converge();
    auto off=qchem::SolidCalculation::Prepare(ComplexBlocks(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), {.Nelec=8, .species={{"Si",4}}, .scf=par, .solid={.densityEcut=20.0}}))).TakeValue(); (void)off->Converge();
    auto ron=on->Result(), roff=off->Result();
    ASSERT_TRUE(ron)  << "MOM on a mixed real/complex mesh must converge (R2.21): "
                      << (ron ? std::string() : ron.Error().details);
    ASSERT_TRUE(roff) << (roff ? std::string() : roff.Error().details);
    EXPECT_NEAR(ron->Energy(), roff->Energy(), 1e-9)
        << "a real TRIM block's MOM reference must behave exactly like its complex twin's";
    EXPECT_NEAR(ron->TotalCharge(), roff->TotalCharge(), 1e-10);
}

//====================================================================================================
//  DFT+U (programme step 5, 2026-09-19) -- the PLUMBING gates on the cheap cell.  Physics parity is the
//  MnO gate (GPW_MnO.*_U_CP2K); here the claims are structural: a zero U is exactly absent, and a finite U
//  on the Si p manifold is a positive, self-consistent Hubbard functional.  Si p is Cartesian (3
//  components = the 3 real harmonics), so no spherical view is needed for l=1.
//====================================================================================================

TEST(GPW_Si, Γ_U_LMult_ZeroUIsExactlyAbsent)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    RunOptions o=OptionsFor(si, "Si SR Gamma (free)");
    o.solid.densityEcut=20.0;
    o.scf=ProductionGates(); auto plain=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)plain->Converge();
    o.solid.hubbard={HubbardU_SiteLMultiplets(0,1,0.0), HubbardU_SiteLMultiplets(1,1,0.0)};   // the term is BUILT, with U=0 on both Si p LMultiplets
    o.label="Si SR Gamma (free, U=0)";
    o.scf=ProductionGates(); auto withU=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)withU->Converge();
    auto a=plain->Result(), b=withU->Result();
    ASSERT_TRUE(a) << (a ? std::string() : a.Error().details);
    ASSERT_TRUE(b) << (b ? std::string() : b.Error().details);
    EXPECT_NEAR(a->Energy(), b->Energy(), 1e-10) << "a U=0 Hubbard term must contribute exactly nothing";
    EXPECT_NEAR(b->EnergyTerms()["E_U"], 0.0, 1e-14);
}

TEST(GPW_Si, Γ_U_LMult_IsAPositiveSelfConsistentFunctional)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    RunOptions o=OptionsFor(si, "Si SR Gamma (free, U=2 eV on p)");
    o.solid.densityEcut=20.0;
    o.solid.hubbard={HubbardU_SiteLMultiplets(0,1,2.0), HubbardU_SiteLMultiplets(1,1,2.0)};
    o.scf=ProductionGates(); auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
    auto r=calc->Result();
    ASSERT_TRUE(r) << (r ? std::string() : r.Error().details);
    EXPECT_NEAR(r->TotalCharge(), 8.0, 1e-6);
    const double EU=r->EnergyTerms()["E_U"];
    EXPECT_GT(EU, 0.0) << "Sum U/2 lambda(1-lambda) is non-negative and the Si p occupations are fractional";
    EXPECT_LT(EU, 0.5) << "and it is a small correction on a covalent p manifold at U=2 eV";
}

// THE POLARIZED MIXED DENSITY GATE (2026-09-20).  On a Kerker recipe the Fock build sees the rho-tilde-MIXED
// density, which carries no D: the unpolarized FourierMixCD retains its DM-backed source itself, but the
// polarized PolarizedMixCD answers NO source face -- its channel views do.  The first MnO +U run asked the total,
// got nothing, zeroed the occupations on every Fock build and applied V = U/2 P while the energy pass used the
// real D_out (the trace read n=0 on alternate refreshes; E_U was off by 8 mHa and the relaxation part by 2x).
// Twin: the explicit two-channel singlet on Kerker must reproduce the unpolarized U run exactly (zeta=0
// collapse) -- with the defect it cannot, because the two runs see different V_U.  Fast (two ~2 s runs).
TEST(GPW_Si, Γ_U_LMult_Imp_Pol_Kerker_eqUnpol)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    RunOptions o=OptionsFor(si, "Si SR Gamma Kerker U=2 eV");
    o.solid.densityEcut=20.0; o.imposeSymmetry=true;
    o.solid.hubbard={HubbardU_SiteLMultiplets(0,1,2.0), HubbardU_SiteLMultiplets(1,1,2.0)};
    SCFParams par=ProductionGates(); par.KerkerG0=1.0;                                 // the rho-tilde mixer
    o.scf=par; auto unpol=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)unpol->Converge();
    o.multiplicity=1; o.spin=SpinGroup::Polarized; o.spins={0,0}; o.label="Si SR Gamma Kerker U=2 eV pol-singlet";                // PolarizedMixCD in the loop
    o.scf=par; auto pol=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)pol->Converge();
    auto a=unpol->Result(), b=pol->Result();
    ASSERT_TRUE(a) << Why(a);
    ASSERT_TRUE(b) << Why(b);
    EXPECT_NEAR(a->TotalCharge(), 8.0, 1e-6);
    EXPECT_NEAR(b->TotalCharge(), 8.0, 1e-6);
    EXPECT_GT(a->EnergyTerms()["E_U"], 0.05) << "the U=2 eV Si p correction is 1.5U = 0.110 Ha";
    EXPECT_NEAR(b->EnergyTerms()["E_U"], a->EnergyTerms()["E_U"], 1e-6) << "both channels of the singlet carry the unpolarized occupations";
    EXPECT_NEAR(b->Energy(), a->Energy(), 1e-6) << "the zeta=0 collapse: the polarized Kerker run must see the same V_U as the unpolarized one";
}

// ACBN0 (DFT+U increment 3, 2026-09-21): (U-bar, J-bar) per manifold from the converged orbitals -- Löwdin
// renormalised density matrix times OUR bare on-site (m1m2|m3m4).  What this gate claims on Si p at U=0:
// the estimate EXISTS and is sane (0 < J-bar < U-bar, the renormalised charge is below the bare one, the bare
// per-channel charge is the term's own manifold occupation -- 3 p electrons per site per channel on the
// half-filled p, up to the Löwdin leakage into s and the partner site), and the polarized singlet twin gives
// the SAME numbers as the unpolarized run (both channels carry the folded doublet's half; pin 5).
TEST(GPW_Si, Γ_U_LMult_ACBN0_Imp_Pol_eqUnpol)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    RunOptions o=OptionsFor(si, "Si SR Gamma ACBN0 on p");
    o.solid.densityEcut=20.0; o.imposeSymmetry=true;
    o.solid.hubbard={HubbardU_SiteLMultiplets(0,1,0.0), HubbardU_SiteLMultiplets(1,1,0.0)};                                  // U=0: a plain LDA run that carries the manifolds
    SCFParams par=ProductionGates();
    o.scf=par; auto unpol=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)unpol->Converge();
    o.multiplicity=1; o.spin=SpinGroup::Polarized; o.spins={0,0}; o.label="Si SR Gamma ACBN0 on p, pol-singlet";
    o.scf=par; auto pol=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)pol->Converge();
    ASSERT_TRUE(unpol->Result()) << Why(unpol->Result());
    ASSERT_TRUE(pol->Result())   << Why(pol->Result());
    const auto a=unpol->EstimateHubbardU(), b=pol->EstimateHubbardU();
    ASSERT_EQ(a.size(), 2u); ASSERT_EQ(b.size(), 2u);
    const double eV=27.211386245988;
    for (size_t M=0;M<2;M++)
    {
        EXPECT_EQ(a[M].site, M); EXPECT_EQ(a[M].l, 1);
        EXPECT_GT(a[M].Jbar, 0.0);
        EXPECT_GT(a[M].Ubar, a[M].Jbar) << "U-bar > J-bar: the on-site Coulomb dominates the exchange";
        // At Γ in diamond the occupied Γ1 band is s-ONLY and Γ25' is p-ONLY by symmetry (Löwdin keeps it so), so every
        // occupied orbital's p-charge over the two sites is exactly 0 or 1 and the renormalisation is the IDENTITY:
        // bare == renormalised here, to roundoff.  Si at Γ is therefore no test of the screening -- MnO is; this
        // gate only pins that the renormalisation can never RAISE the average (N-bar <= 1 per orbital).
        EXPECT_GE(a[M].UbarBare+1e-9, a[M].Ubar) << "the renormalisation cannot raise the average";
        EXPECT_NEAR(a[M].UbarBare, a[M].Ubar, 1e-6) << "at Γ the Si p charge per occupied orbital is 0 or 1 by symmetry";
        EXPECT_LT(a[M].chargeUp+a[M].chargeDn, 6.0) << "renormalised p charge below the 6 the NLManifold could hold";
        EXPECT_GT(a[M].chargeUp, 1.0) << "a half-filled p carries real charge in each channel";
        EXPECT_NEAR(a[M].chargeUp, a[M].chargeDn, 1e-9) << "an unpolarized run splits evenly";
        // The polarized singlet twin: same orbitals, same numbers.
        EXPECT_NEAR(b[M].Ubar, a[M].Ubar, 1e-5) << "manifold " << M;
        EXPECT_NEAR(b[M].Jbar, a[M].Jbar, 1e-5) << "manifold " << M;
        EXPECT_NEAR(b[M].chargeUp, a[M].chargeUp, 1e-6);
        EXPECT_NEAR(b[M].chargeDn, a[M].chargeDn, 1e-6);
    }
    EXPECT_NEAR(a[0].Ubar, a[1].Ubar, 1e-8) << "the two Si sites are equivalent";
    std::cout << "[ACBN0 Si p] U_eff = " << a[0].Ueff()*eV << " eV (U-bar " << a[0].Ubar*eV << ", J-bar " << a[0].Jbar*eV
              << "; bare " << a[0].UbarBare*eV << "/" << a[0].JbarBare*eV << ")" << std::endl;
}

// THE PSEUDO-ATOMIC PROJECTOR through ACBN0 (doc/HubbardProjectorPlan.md increments 4-5): the DEFAULT projector, the
// pseudo-atom 3p as an ATOM-CENTRED FUNCTION in its own 16 exponents, so the bare (m1m2|m3m4) come from the set's own
// one-centre closed form and the coefficients from B = <chi|set>.  (It replaced Γ_U_Atomic3p_Imp_Pol_eqUnpol, the same
// orbital CONTRACTED onto the SR p LMultiplets -- bare U 23.6 eV there against 10.6 here: the truncation the plan removed.)  Claims: the run carries U, ACBN0 on it is finite and sane (0 < J < U, bare charge at most
// 3 per site per channel), and the polarized singlet twin gives the same E, E_U and estimate (pin 5).
TEST(GPW_Si, Γ_U_ACBN0_Imp_Pol_eqUnpol)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    RunOptions o=OptionsFor(si, "Si SR Gamma U=2 eV on the pseudo-atomic 3p projector");
    o.solid.densityEcut=20.0; o.imposeSymmetry=true;
    o.solid.hubbard={HubbardU(0,1,2.0), HubbardU(1,1,2.0)};                                  // the default projector: pseudo-atomic
    SCFParams par=ProductionGates();
    o.scf=par; auto unpol=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)unpol->Converge();
    o.multiplicity=1; o.spin=SpinGroup::Polarized; o.spins={0,0}; o.label="Si SR Gamma U=2 eV on the pseudo-atomic 3p projector, pol-singlet";
    o.scf=par; auto pol=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)pol->Converge();
    auto a=unpol->Result(), b=pol->Result();
    ASSERT_TRUE(a) << Why(a);
    ASSERT_TRUE(b) << Why(b);
    const double U=2.0/27.211386245988;
    EXPECT_GT(a->EnergyTerms()["E_U"], 0.0);
    EXPECT_LT(a->EnergyTerms()["E_U"], 1.5*U) << "Sum U/2 lambda(1-lambda) per site is below the half-filled p's 3U/4";
    EXPECT_NEAR(b->EnergyTerms()["E_U"], a->EnergyTerms()["E_U"], 1e-6);
    EXPECT_NEAR(b->Energy(), a->Energy(), 1e-6);
    const auto ea=unpol->EstimateHubbardU(), eb=pol->EstimateHubbardU();
    ASSERT_EQ(ea.size(), 2u); ASSERT_EQ(eb.size(), 2u);
    for (size_t M=0;M<2;M++)
    {
        EXPECT_GT(ea[M].Jbar, 0.0); EXPECT_GT(ea[M].Ubar, ea[M].Jbar) << "U-bar > J-bar on the one-centre 3p";
        EXPECT_GT(ea[M].chargeUpBare, 0.0); EXPECT_LT(ea[M].chargeUpBare, 3.0) << "at most the 3 p electrons per site per channel";
        EXPECT_NEAR(eb[M].Ubar, ea[M].Ubar, 1e-5); EXPECT_NEAR(eb[M].Jbar, ea[M].Jbar, 1e-5);
        EXPECT_NEAR(eb[M].chargeUp, ea[M].chargeUp, 1e-6);
    }
    EXPECT_NEAR(ea[0].Ubar, ea[1].Ubar, 1e-8) << "the two Si sites are equivalent";
    std::cout << "[ACBN0 Si pseudo-atomic 3p] U_eff = " << ea[0].Ueff()*27.211386245988 << " eV (bare " << ea[0].UbarBare*27.211386245988
              << "/" << ea[0].JbarBare*27.211386245988 << "), N_p up = " << ea[0].chargeUpBare << " (renormalised " << ea[0].chargeUp << ")" << std::endl;
}

// THE ACBN0 OUTER LOOP (increment 3, 2026-09-21): estimate, write U_eff into the term ON THE SAME HAMILTONIAN,
// re-converge from the current density, repeat.  What this gate claims on Si p: the second SCF actually FEELS
// the new U (E_U > 0 where the U=0 start had none -- this is the cache-invalidation contract: SetU must drop
// the +U blocks cached for the unchanged density serial), the re-converged run is converged, the trajectory
// is recorded per step, and the loop terminates (converged or at maxOuter) without throwing.
TEST(GPW_Si, Γ_U_LMult_ACBN0_OuterLoopFeelsTheNewU)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    RunOptions o=OptionsFor(si, "Si SR Gamma ACBN0 outer loop from U=0");
    o.solid.densityEcut=20.0; o.imposeSymmetry=true;
    o.solid.hubbard={HubbardU_SiteLMultiplets(0,1,0.0), HubbardU_SiteLMultiplets(1,1,0.0)};
    SCFParams par=ProductionGates();
    o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->Result()) << Why(calc->Result());
    EXPECT_NEAR(calc->Result()->EnergyTerms()["E_U"], 0.0, 1e-12) << "U=0 start";
    // tolU 0 can never be met (dmax < 0), so the loop must stop at maxOuter.  (It was 1e-6, "too tight to converge in 3" -- true only
    // while the first SCF stopped loose: on this exactly half-filled p manifold the +U potential commutes with D, the re-converged
    // state is the same state, and a tight first SCF gives U_SC = U_0 to < 1e-6 at step 2 -- measured 2026-10-26, Pulay on D.)
    qchem::SolidCalculation::HubbardLoop lp; lp.maxOuter=3; lp.tolU_eV=0.0;
    const auto R=calc->ConvergeHubbardU(par, lp);
    EXPECT_EQ(R.outer, 3u);
    ASSERT_EQ(R.U_eV.size(), 3u);
    EXPECT_TRUE(R.scfConverged);
    EXPECT_GT(R.U_eV[0][0], 1.0) << "the U=0 run's estimate (7.2 eV on this p manifold)";
    auto res=calc->Result();
    ASSERT_TRUE(res) << Why(res);
    EXPECT_GT(res->EnergyTerms()["E_U"], 1e-3) << "the re-converged SCF ran with the applied U_eff: the +U blocks were rebuilt";
    // The applied U is the previous step's estimate; the energy carries it (1.5 U on the exact half-filled p at Γ).
    const double Uapplied=R.U_eV[1][0]/27.211386245988;
    EXPECT_NEAR(res->EnergyTerms()["E_U"], 1.5*Uapplied, 0.02*1.5*Uapplied) << "E_U = 1.5 U_applied on Si p at Γ (to the sub-percent the SCF moves the occupations)";
}

// CP2K's CONVERGENCE MEASURE (2026-09-20).  A CP2K deck converges EPS_SCF on max|P_out - P_in| over the AO density
// matrix elements; our Kerker/Pulay recipes converge MinΔρPerElectron on the mixer's own residual max|ρ̃_out(G) - ρ̃_in(G)|,
// which on MnO is ~100x looser at 1e-5 than EPS_SCF 1e-6 -- so "CP2K takes 104 iterations, we take 55" compared
// two different questions.  SCFParams::Measure::MaxΔD is CP2K's measure on our loop (successive D_out, max
// over blocks and spins).  This gate: on the Kerker + Pulay(8) recipe it CONVERGES to 1e-6 in a sane count and
// lands on the same energy as the mixer-residual run -- a stricter criterion may not move the physics.
TEST(GPW_Si, Γ_Imp_Kerker_Pulay_ConvergesOnMaxDeltaD)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    RunOptions o=OptionsFor(si, "Si SR Gamma Kerker Pulay(8) max|dD|<1e-6");
    o.solid.densityEcut=20.0; o.imposeSymmetry=true;
    SCFParams par=Gates(60, 1e-6, std::nullopt); par.KerkerG0=1.0; par.PulayDepth=8; par.PulayStart=3;
    par.Δρmeasure=SCFParams::Measure::MaxΔD;
    o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
    auto R=calc->Result();
    ASSERT_TRUE(R) << Why(R);
    EXPECT_NEAR(R->TotalCharge(), 8.0, 1e-6);
    EXPECT_NEAR(R->Energy(), -7.115067, 1e-5) << "the Γ_Imp anchor to the digits a 1e-6 max|dD| criterion buys";
    EXPECT_LT(R->IterationCount(), 40u) << "CP2K's criterion at 1e-6 must not need a runaway count on a gapped cell";
}

// THE (rho,m) SINGLET GATE (2026-09-20, the day N3 made (rho,m) the default).  An explicit two-channel singlet has
// m == 0 exactly, so the m channel of the (rho,m) Kerker mixer is a ZERO FIELD ("rho-tilde mixing on 0
// electrons") -- the one polarized case the promotion had not met: the no-U polarized twin above mixes D
// linearly, and the +U gate below was the first Kerker singlet -- it produced a NaN Fock matrix.  Contract: the
// polarized Kerker singlet reproduces the unpolarized Kerker run (zeta=0 collapse) under the DEFAULT channel basis.
TEST(GPW_Si, Γ_Imp_Pol_Kerker_eqUnpol)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    RunOptions o=OptionsFor(si, "Si SR Gamma Kerker");
    o.solid.densityEcut=20.0; o.imposeSymmetry=true;
    SCFParams par=ProductionGates(); par.KerkerG0=1.0;
    o.scf=par; auto unpol=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)unpol->Converge();
    o.multiplicity=1; o.spin=SpinGroup::Polarized; o.spins={0,0}; o.label="Si SR Gamma Kerker pol-singlet";
    o.scf=par; auto pol=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)pol->Converge();
    auto a=unpol->Result(), b=pol->Result();
    ASSERT_TRUE(a) << Why(a);
    ASSERT_TRUE(b) << Why(b);
    EXPECT_NEAR(b->Energy(), a->Energy(), 1e-6) << "the zeta=0 collapse on the Kerker mixer, whatever the channel basis";
}


// ============================ THE BAND-FOLDING GATE (was `gpwprobe ladder`'s check; D-ENV step 6d.5) ============================
// A Γ-only calculation on an N1xN2xN3 SUPERCELL is band-folding-equivalent to an N1xN2xN3 k-MESH on the primitive cell, so its total per primitive
// cell must reproduce the k-mesh total the suite banks: 2x1x1 -> -7.45294 (GPW_Si.k211_Imp_Anchor).  It gates the supercell materials entries
// (`Si_diamond_2x1x1`: structure is a NAME, the supercell is data), the Γ machinery on a 4-atom cell, and the deck system -- the run is made FROM A DECK
// (deck::Run).  The 2x2x2 rung (-7.77846) is the scaling instrument `decks/ladder/Si_2x2x2_gamma.json`, too heavy for a gate.
TEST(GPW_Si, Γ_Imp_eqK211)
{
    namespace fs=std::filesystem;
    const nlohmann::json deck={
        {"structure","Si_diamond_2x1x1"}, {"kmesh",{1,1,1}}, {"basis",{{"data","SIPP_SR"}}},
        {"imposeSymmetry",true},{"seed","Uniform"},{"solid",{{"densityEcut",20.0}}},
        {"scf",{{"NMaxIter",60},{"minDeltaRhoPerElectron",1e-3},{"minDeltaE",1e-6},{"minDeltaFD","off"},{"minVirial","off"},{"minFD","off"},{"startingRelaxRo",0.3},{"mergeTol",1e-4}}}};
    qchem::deck::RunSpec spec; qchem::deck::FromJson(deck, spec);
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_it_si_fold");
    fs::remove_all(dir);
    qchem::deck::Provenance pv; pv.codeVersion="it";
    const auto out=qchem::deck::Run(spec, pv, dir);
    ASSERT_TRUE(out.converged) << out.summary;
    ASSERT_TRUE(out.energy.has_value());
    EXPECT_NEAR(*out.energy/2.0, -7.45294, 8e-3) << "E per primitive cell of the 2x1x1 supercell at Γ vs the 2x1x1 k-mesh anchor";
    fs::remove_all(dir);
}


// ============================ THE GRID AUDIT (doc/GridEpsilonPlan.md §3, C2 M2c) ============================
// The postSCF `gridAudit` rebuilds every term on reference rasters finer than the run's (each raster's delivered x + 8, C2 step 3) at the
// converged D and reports each term's
// delivered max|dH_ij| and dE.  What must hold whatever the numbers: the ANALYTIC terms (kinetic, KB nonlocal, the short local PP, Ewald) do not
// touch the raster and come out EXACTLY equal; the raster terms (Hartree, XC) do not; the per-term dE sum to the total.  Read from the revision's
// `results`, i.e. the record a GUI or anchordiff-style tool sees.
TEST(GPW_Si, Γ_GridAuditSeparatesTheRasterTerms)
{
    namespace fs=std::filesystem;
    const nlohmann::json deck={
        {"structure","Si_diamond"}, {"kmesh",{1,1,1}}, {"basis",{{"data","SIPP_SR"}}},
        {"seed","Uniform"},{"solid",{{"densityEcut",20.0}}},
        {"scf",{{"NMaxIter",60},{"minDeltaRhoPerElectron",1e-6},{"minDeltaE",1e-9},{"minDeltaFD","off"},{"minVirial","off"},{"minFD","off"},{"startingRelaxRo",0.3},{"mergeTol",1e-4}}},
        {"postSCF",{{{"gridAudit",nlohmann::json::object()}}}}};
    qchem::deck::RunSpec spec; qchem::deck::FromJson(deck, spec);
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_it_si_gridaudit");
    fs::remove_all(dir);
    qchem::deck::Provenance pv; pv.codeVersion="it";
    const auto out=qchem::deck::Run(spec, pv, dir);
    ASSERT_TRUE(out.converged) << out.summary;
    std::ifstream in(out.revision); const nlohmann::json rec=nlohmann::json::parse(in);
    const auto& a=rec["results"]["postSCF"][0];
    ASSERT_EQ(a["action"], "gridAudit");
    EXPECT_NE(a["reference"].get<std::string>().find("x("), std::string::npos) << "the reference names its rasters' alias exponents";
    double sum=0.0;
    bool sawRaster=false;
    for (const auto& t : a["terms"])
    {
        const std::string e=t["entries"], label=t["term"];
        sum+=t["dE"].get<double>();
        const bool analytic = e=="Kinetic" || e=="Enn" || label=="Ven_PP_Short" || label=="Ven_PP_NonLocal";
        const bool raster   = e=="Eee" || e=="Exc";
        if (analytic) EXPECT_EQ(t["maxAbsDH"].get<double>(), 0.0) << label << ": an analytic term must not see the raster";
        if (raster) { sawRaster=true; EXPECT_GT(t["maxAbsDH"].get<double>(), 0.0) << label << ": a raster term on a different raster"; }
        // the rigorous half beside the delivered error: V_long judged on H (what forces see), Hartree on E, the XC raster MEASURED only
        if (label=="Ven_PP_Long") EXPECT_EQ(t["etaOn"], "H") << label;
        if (e=="Eee") { EXPECT_EQ(t["etaOn"], "E"); EXPECT_GT(t["bound"].get<double>(), 0.0); EXPECT_GE(t["eta"].get<double>(), 0.0); }
        if (e=="Exc") EXPECT_EQ(t["etaOn"], "measured") << "no rigorous bound may be claimed for the XC raster";
    }
    EXPECT_TRUE(sawRaster);
    EXPECT_NEAR(sum, a["dE"].get<double>(), 1e-12) << "the per-term dE are the total's parts";
    // Both sides state their predicted alias, so the coarse side's can be read whichever side the run is.
    for (const char* side : {"verdicts","referenceVerdicts"})
    {
        ASSERT_TRUE(a.contains(side) && a[side].contains("auditDensity")) << side;
        EXPECT_FALSE(a[side]["auditDensity"]["status"].get<std::string>().empty()) << side;
    }
    EXPECT_LT(a["referenceVerdicts"]["auditDensity"]["alias"].get<double>(), a["verdicts"]["auditDensity"]["alias"].get<double>())
        << "the finer reference predicts a smaller alias than the run";
    fs::remove_all(dir);
}

// THE PILOT'S LAST ROUND IS NOT MEASURED TWICE (lane H beta (d), 2026-11-07; 2,460 s on Li q3): a postSCF `gridAudit` at the pilot's margin
// on the D the pilot's last round audited IS that audit, so it is reused and says so; any other margin is measured.  Checked against a FRESH
// audit of the same grids: the pilot's own restate line run cold at accuracy 0 (the D agrees to the SCF gate, so the audits agree to its
// square).  And every audit's `ok` is judged against the run's own target (lane H beta (c): it was always true): |dE| <= eps N here.
TEST(GPW_Si, Γ_GridAuditReusesThePilotsLastRound)
{
    namespace fs=std::filesystem;
    using nlohmann::json;
    const json scf={{"NMaxIter",200},{"minDeltaRhoPerElectron",1e-9},{"deltaRhoMeasure","MaxDeltaD"}};
    json deck={{"structure","Si_diamond"},{"kmesh",{1,1,1}},{"basis",{{"data","SIPP_SR"}}},{"solid",json::object()},{"scf",scf},
               {"postSCF",{{{"gridAudit",json::object()}}, {{"gridAudit",{{"referenceMargin",12.0}}}}}}};
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_it_si_reuse");
    fs::remove_all(dir);
    qchem::deck::Provenance pv; pv.codeVersion="it";
    auto run=[&](const json& d, std::string& console)
    {
        qchem::deck::RunSpec spec; qchem::deck::FromJson(d, spec);
        testing::internal::CaptureStdout();
        const auto out=qchem::deck::Run(spec, pv, dir);
        console=testing::internal::GetCapturedStdout();
        EXPECT_TRUE(out.converged) << out.summary;
        std::ifstream in(out.revision); return json::parse(in)["results"]["postSCF"];
    };
    std::string conA, conB;
    const json A=run(deck, conA);
    ASSERT_EQ(A.size(), 2u);
    const std::string reused="(the pilot's last round, not re-measured)";
    EXPECT_NE(A[0]["reference"].get<std::string>().find(reused), std::string::npos) << A[0]["reference"];
    EXPECT_NE(conA.find(reused), std::string::npos) << "the console says it too";
    EXPECT_EQ(A[1]["reference"].get<std::string>().find(reused), std::string::npos) << "another margin is measured";
    for (const auto& a : A)
    {
        ASSERT_TRUE(a["target"].is_number()) << "an energy run with a target is judged";
        EXPECT_EQ(a["measure"], "absDE");
        EXPECT_EQ(a["ok"].get<bool>(), std::abs(a["dE"].get<double>())<=a["target"].get<double>()) << a["summary"];
    }
    // The fresh audit: A's restate line, cold, no pilot.
    const std::string tag="a deck restates these grids as: ";
    const size_t at=conA.rfind(tag);
    ASSERT_NE(at, std::string::npos);
    const json restate=json::parse(conA.substr(at+tag.size(), conA.find('\n',at)-at-tag.size()));
    json b=deck; b["postSCF"]={{{"gridAudit",json::object()}}};
    b["accuracy"]=restate["accuracy"];
    for (auto it=restate["solid"].begin(); it!=restate["solid"].end(); ++it) b["solid"][it.key()]=it.value();
    if (restate.contains("mesh")) b["mesh"]=restate["mesh"];   // the run's quadrature mesh (top-level since the quadratureMesh rename)
    const json B=run(b, conB);
    ASSERT_EQ(B.size(), 1u);
    EXPECT_EQ(B[0]["reference"].get<std::string>().find(reused), std::string::npos) << "no pilot ran: measured";
    EXPECT_TRUE(B[0]["target"].is_null()) << "accuracy 0 has no target";
    EXPECT_TRUE(B[0]["ok"].get<bool>()) << "...so it is not judged";
    EXPECT_NEAR(A[0]["maxAbsDH"].get<double>(), B[0]["maxAbsDH"].get<double>(), 1e-3*B[0]["maxAbsDH"].get<double>())
        << "the reused audit is the measured one";
    EXPECT_NEAR(A[0]["dE"].get<double>(), B[0]["dE"].get<double>(), 1e-9);
    fs::remove_all(dir);
}

// THE RESTATE LINE RESTATES THE RUN (lane S 2026-12-17, OpenWork §3 "the restate line drops the derived eps"): a deck built from the pilot's
// "a deck restates these grids as" line runs at accuracy 0, where nothing is derived, so it must carry every tolerance the target derived that
// moves E -- not only the grids.  It dropped the image-tail screen and the pair routing (the alpha_max rule): 13 uHa here (-7.115084244 piloted
// vs -7.115070948 restated), 7.4 uHa on dense-d beta-MnO2.  The piloted run re-converges warm and the restated one cold, both to MaxDeltaD
// 1e-10, so they agree to that gate's square plus summation roundoff (4e-15 measured); 1e-9 is that with room, four orders under the defect.
TEST(GPW_Si, Γ_ARunRestatedFromItsOwnLineReproducesItsEnergy)
{
    namespace fs=std::filesystem;
    using nlohmann::json;
    const json scf={{"NMaxIter",200},{"minDeltaRhoPerElectron",1e-10},{"deltaRhoMeasure","MaxDeltaD"}};
    const json deck={{"structure","Si_diamond"},{"kmesh",{1,1,1}},{"basis",{{"data","SIPP_SR"}}},{"solid",json::object()},{"scf",scf}};
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_it_si_restate");
    fs::remove_all(dir);
    qchem::deck::Provenance pv; pv.codeVersion="it";
    auto run=[&](const json& d, std::string& console)
    {
        qchem::deck::RunSpec spec; qchem::deck::FromJson(d, spec);
        testing::internal::CaptureStdout();
        const auto out=qchem::deck::Run(spec, pv, dir);
        console=testing::internal::GetCapturedStdout();
        EXPECT_TRUE(out.converged) << out.summary;
        return out.energy;
    };
    std::string conA, conB;
    const auto EA=run(deck, conA);
    const std::string tag="a deck restates these grids as: ";
    const size_t at=conA.rfind(tag);
    ASSERT_NE(at, std::string::npos) << "the default accuracy pilots the grids";
    const json restate=json::parse(conA.substr(at+tag.size(), conA.find('\n',at)-at-tag.size()));
    json b=deck;
    b["accuracy"]=restate["accuracy"];
    for (auto it=restate["solid"].begin(); it!=restate["solid"].end(); ++it) b["solid"][it.key()]=it.value();
    if (restate.contains("mesh")) b["mesh"]=restate["mesh"];
    const auto EB=run(b, conB);
    ASSERT_TRUE(EA && EB);
    EXPECT_EQ(conB.find(tag), std::string::npos) << "the restated run pilots nothing";
    EXPECT_NEAR(*EB, *EA, 1e-9) << "the restated deck is a different run: " << restate.dump();
    fs::remove_all(dir);
}

// THE EGG-BOX GATE (doc/GridEpsilonPlan.md §5 verdict 5): a rigid translation of every atom at the converged D.  An exact method is
// translation-invariant, so every ANALYTIC term (kinetic, short-range PP, KB, Ewald -- lattice sums over the same relative vectors) must
// read 0 to roundoff on BOTH max|dH_ij| and dE, while the raster terms (density collocation, V_loc long, the uniform XC raster) carry the
// egg-box.  Fixed D: at a converged D the SCF egg-box differs only at second order.
TEST(GPW_Si, Γ_EggBoxLeavesTheAnalyticTermsInvariant)
{
    namespace fs=std::filesystem;
    const nlohmann::json deck={
        {"structure","Si_diamond"}, {"kmesh",{1,1,1}}, {"basis",{{"data","SIPP_SR"}}},
        {"seed","Uniform"},{"solid",{{"densityEcut",20.0}}},
        {"scf",{{"NMaxIter",60},{"minDeltaRhoPerElectron",1e-6},{"minDeltaE",1e-9},{"minDeltaFD","off"},{"minVirial","off"},{"minFD","off"},{"startingRelaxRo",0.3},{"mergeTol",1e-4}}},
        {"postSCF",{{{"eggBox",{{"shift",{0.11,0.07,0.03}}}}}}}};
    qchem::deck::RunSpec spec; qchem::deck::FromJson(deck, spec);
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_it_si_eggbox");
    fs::remove_all(dir);
    qchem::deck::Provenance pv; pv.codeVersion="it";
    const auto out=qchem::deck::Run(spec, pv, dir);
    ASSERT_TRUE(out.converged) << out.summary;
    std::ifstream in(out.revision); const nlohmann::json rec=nlohmann::json::parse(in);
    const auto& a=rec["results"]["postSCF"][0];
    ASSERT_EQ(a["action"], "eggBox");
    bool sawRaster=false;
    for (const auto& t : a["terms"])
    {
        const std::string e=t["entries"], label=t["term"];
        const bool analytic = e=="Kinetic" || e=="Enn" || label=="Ven_PP_Short" || label=="Ven_PP_NonLocal";
        if (analytic)
        {
            EXPECT_LT(t["maxAbsDH"].get<double>(), 1e-10) << label << ": an analytic term is translation-invariant";
            EXPECT_LT(std::fabs(t["dE"].get<double>()), 1e-10) << label;
        }
        if (e=="Exc") { sawRaster=true; EXPECT_GT(t["maxAbsDH"].get<double>(), 0.0) << "the uniform XC raster does not follow the atoms"; }
    }
    EXPECT_TRUE(sawRaster);
    fs::remove_all(dir);
}

// ============================ THE SUPERCELL-EQUIVALENCE GATE (doc/LinearResponsePlan.md §3d, R3 step 4) ============================
// The q-mesh response is the response to an ISOLATED perturbation in the q-mesh's supercell: chi_{IR,JR'} = N_q^-1 sum_q e^{iq.(R-R')} chi_IJ(q).  So
// primitive Si on a 2x1x1 k-mesh with a 2x1x1 q-mesh must give, element for element, the q = 0 response of the 2x1x1 SUPERCELL at Γ (the R2 route,
// itself held to finite-difference LRT by ResponsePolarizability.GPW_Si_Chi_eqFiniteDifferenceCDFT).  This is what makes R3's q != 0 kernel (the
// (k+q, k) pair collocation, Hartree at G+q, the TRIM HermitianPart pairing) correct INDEPENDENTLY of any oracle's ground state.
// Channels: the Si-p manifold of every atom at U = 0, so every channel is perturbed.  Index map: supercell atom a = (primitive site I, image R)
// with a = r*2 + I (Si_diamond_2x1x1 lists (0,R0) (1,R0) (0,R1) (1,R1)) -- exactly ToRealSpace's row layout, so the matrices compare as they stand.
// Both arms are deck specs that differ ONLY in structure, kmesh, the manifold list and nq (InputDeck rule 6: a gate calls deck::Run).
TEST(GPW_Si, k211_Uni_U_LMult_Cplx_ChiRealSpaceEqSupercell_Long)   // ~3.5 min CPU
{
    namespace fs=std::filesystem;
    auto run=[](const std::string& structure, nlohmann::json kmesh, size_t nAtoms, nlohmann::json nq)
    {
        nlohmann::json hub=nlohmann::json::array();
        for (size_t a=0;a<nAtoms;a++) hub.push_back({{"site",a},{"l",1},{"U_eV",0.0},{"projector","siteLMultiplets"}});
        const nlohmann::json deck={
            {"structure",structure}, {"kmesh",kmesh}, {"basis",{{"data","SIPP_SR"}}},
            // quadratureMesh STATED: Auto resolves to the uniform raster on the multi-k primitive arm but to BECKE on the Γ supercell arm (measured
            // 2026-10-04), and the arms must differ only in the cell.
            {"xc",{{"mesh",{{"cellKind","Uniform"}}}}},{"solid",{{"densityEcut",20.0},{"hubbard",hub}}},
            // The Kerker/Pulay recipe (the TMO one), on BOTH arms: SiParams' linear relax-1.0 D-mixing ran the primitive k211 ground state into
            // its 200-iteration cap (measured 2026-10-04: eigenvalue noise 9e-4 Ha against the supercell's 1.5e-8), and the arms must differ only in the cell.
            {"scf",{{"NMaxIter",200},{"minDeltaRhoPerElectron",1e-7},{"minDeltaE",1e-10},{"minDeltaFD",1e-7},{"minVirial","off"},{"minFD","off"},
                    {"pulayDepth",8},{"pulayStart",5},{"kerkerG0",1.0},{"startingRelaxRo",0.45}}},
            {"postSCF",{{{"hubbardLinearResponse",{{"nq",nq}}}}}}};
        qchem::deck::RunSpec spec; qchem::deck::FromJson(deck, spec);
        qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
        const fs::path dir=scratch.Path()/("qchem_it_si_qmesh_"+structure);
        fs::remove_all(dir);
        qchem::deck::Provenance pv; pv.codeVersion="it";
        const auto out=qchem::deck::Run(spec, pv, dir);
        EXPECT_TRUE(out.converged) << structure << ": " << out.summary;
        std::ifstream in(out.revision);
        const nlohmann::json rec=nlohmann::json::parse(in);
        fs::remove_all(dir);
        return rec.at("results").at("postSCF").at(0);
    };
    const nlohmann::json prim=run("Si_diamond",       {2,1,1}, 2, {2,1,1});
    const nlohmann::json sup =run("Si_diamond_2x1x1", {1,1,1}, 4, 1);
    ASSERT_TRUE(prim.at("ok").get<bool>()) << prim.at("summary");
    ASSERT_TRUE(sup .at("ok").get<bool>()) << sup .at("summary");
    ASSERT_EQ(prim.at("perQ").size(), 2u) << "the 2x1x1 q-mesh is two q points";
    for (const char* key : {"chi0R","chiR"})
    {
        const auto& P=prim.at(key); const auto& S=sup.at(key);
        ASSERT_EQ(P.size(), 4u); ASSERT_EQ(S.size(), 4u);
        double scale=0.0, worst=0.0;
        for (size_t a=0;a<4;a++) for (size_t b=0;b<4;b++)
        {
            const double p=P[a][b].get<double>(), s=S[a][b].get<double>();
            scale=qchem::NanMax(scale,std::fabs(s)); worst=qchem::NanMax(worst,std::fabs(p-s));
            std::cout << "[supercell gate] " << key << "(" << a << "," << b << ")  q-mesh " << std::setprecision(10) << p << "  supercell " << s
                      << "  diff " << std::setprecision(3) << p-s << std::endl;
        }
        std::cout << "[supercell gate] " << key << ": max |diff| " << worst << " of max |chi| " << scale << " (rel " << worst/scale << ")" << std::endl;
        // TOLERANCE, MEASURED 2026-10-04 (both arms uniform XC, Kerker/Pulay): chi0R 1.6e-4, chiR 8.4e-5 relative.  The floor is the SUPERCELL arm's
        // own translation breaking -- sites 1 and 3 are images of one another yet their chi0 differ by 1.7e-4 relative (the q-mesh arm is translation-
        // symmetric by construction) -- and the ground states differ by 3e-5 Ha per primitive cell.  So 5e-4 is ~3x the arm's self-consistency.
        // TIGHTENED 2026-10-23 (5e-4 -> 5e-5): the floor WAS the supercell's own translation breaking, and it was the V_short operator-image
        // defect (pin 29) -- with it fixed the supercell's image sites agree to the printed digits and chi0R / chiR sit at 9.3e-6 / 1.2e-5.
        EXPECT_LT(worst, 5e-5*scale) << key << ": the q-mesh real-space response is not the supercell's";
    }
    // hp.x's U over the supercell: the q-mesh's home-cell U_I against every supercell image of I (measured: 4.7e-4 eV worst, the images spread 6.6e-4).
    const auto& Uq=prim.at("U_eV"); const auto& Us=sup.at("U_eV");
    ASSERT_EQ(Uq.size(), 2u); ASSERT_EQ(Us.size(), 4u);
    for (size_t a=0;a<4;a++)
    {
        std::cout << "[supercell gate] U site" << a << "  q-mesh " << std::setprecision(7) << Uq[a%2].get<double>() << " eV  supercell " << Us[a].get<double>() << " eV" << std::endl;
        EXPECT_NEAR(Uq[a%2].get<double>(), Us[a].get<double>(), 3e-4) << "U (eV) of supercell atom " << a;   // was 1e-3 (measured <= 8.5e-5 after pin 29)
    }
    // The inter-site V (R4): from site 0, the q-mesh's (site, image) pairs and the supercell's own off-diagonal interactions are the SAME pairs
    // (both live in the one 2x1x1 supercell), so each is matched by IDENTITY -- the supercell site it reaches -- never by sorting on a raw
    // distance: two of the pairs sit at one minimum-image distance (4.44271 bohr) with different V, and after the snap (ed77b0353) roundoff
    // in d decided their order and swapped them between the arms.  The supercell's atoms are the primitive cell's sites 0, 1 at R1 = 0, then
    // at R1 = 1 (materials.json Si_diamond_2x1x1, T = diag(2,1,1)), so the q-mesh pair (to t, R) reaches supercell site t + 2 (R1 mod 2), and a
    // supercell pair's own 'to' is the site it reaches.
    struct PairV {double d, V;};
    auto fromSite0=[](const nlohmann::json& rec, bool qMesh)
    {
        std::map<size_t,PairV> v;                                // supercell site reached -> (d_bohr, V_eV)
        for (const auto& e : rec.at("V")) if (e.at("from").get<size_t>()==0)
        {
            const size_t t=e.at("to").get<size_t>();
            const int R1=e.at("R").at(0).get<int>();
            const size_t site=qMesh ? t+2*static_cast<size_t>(((R1%2)+2)%2) : t;
            EXPECT_TRUE(v.emplace(site, PairV{e.at("d_bohr").get<double>(), e.at("V_eV").get<double>()}).second)
                << "two pairs from site 0 reach supercell site " << site;
        }
        return v;
    };
    const auto Vq=fromSite0(prim, true), Vs=fromSite0(sup, false);
    ASSERT_EQ(Vq.size(), 3u) << "site 0 sees the other 3 sites of the supercell";
    ASSERT_EQ(Vs.size(), 3u);
    for (const auto& [site, q] : Vq)
    {
        ASSERT_TRUE(Vs.contains(site)) << "the supercell has no pair from site 0 to site " << site;
        const PairV& s=Vs.at(site);
        std::cout << "[supercell gate] V from site0 to site" << site << " at d=" << std::setprecision(6) << q.d << " bohr  q-mesh " << std::setprecision(7)
                  << q.V << " eV  supercell (d=" << s.d << ") " << s.V << " eV" << std::endl;
        EXPECT_NEAR(q.d, s.d, 1e-6) << "the same pair geometry, site 0 -> site " << site;
        // MEASURED 2026-10-05: 2.3e-4 / 3.8e-5 / 6.4e-5 eV (the supercell arm's own translation spread in U is 5e-4) -- gated as U is.
        EXPECT_NEAR(q.V, s.V, 1e-3) << "V (eV), site 0 -> site " << site << " at d=" << q.d;
    }
}


// ============================ R4: THE SELF-CONSISTENT LINEAR-RESPONSE U (doc/LinearResponsePlan.md §4c, §5 R4) ============================
// The outer loop with the LINEAR-RESPONSE estimator: converge at U_in, U_out = (chi0^-1 - chi^-1) with +U frozen, set U_in = U_out on the
// perturbed manifold, re-converge, until |U_out - U_in| < tol (Timrov et al. PRB 103, 045141 (2021)).  Si-p on site 0, started at U_in = 0.
// Three claims, the last one INDEPENDENT of the loop's bookkeeping:
//   (1) step 1 IS U_0: the loop's first estimate == a stand-alone hubbardLinearResponse on the same converged U = 0 state;
//   (2) the loop MOVED U (a loop whose SetU did nothing would "converge" at step 2 with U_SC = U_0);
//   (3) U_SC is a FIXED POINT: a second deck, started from the SEED at U_in = U_SC, answers U_out = U_SC.
TEST(GPW_Si, Γ_U_LMult_Kerker_Pulay_Cplx_LinearResponseUIsAFixedPoint_Panel)   // PANEL case 5 (regime 5, the +U loop)
{
    // RE-BASELINED 2026-11-27 (lane A pilotxc, controller ruling): 36 -> 47 measured under the EXACT rung sampling of the XC feed
    // (XCRungPolicy; B and C give the same trace to 1e-12).  ONE stage takes it all: the first carried stage after U 0 -> U_0 opens at
    // [F,D] 2.1e-6 vs 2.1e-7 before and runs 13 iterations vs 3.  Not a stale cache: the memos are exact content keys and a flushed memo
    // (GPW_COLLOC_MEMO=0, a knob until the 2026-12-06 density memo) opens identically.  U_SC moved 2.5e-5 eV, the fixed point still holds to 1.7e-7.  Cause OPEN: OpenWork §3
    // "Uniform XC: first carried stage after a U step opens at [F,D] 10x main's" (record: lane A's pilotxc overlap note).  Budget 47 + ~10%.
    qchem::IterationBudget budget(52, "Si +U linear-response loop + fixed-point arm (regime 5; 47 measured, 2026-11-27 exact-rung re-baseline)");
    namespace fs=std::filesystem;
    // The SCF recipes, MEASURED 2026-10-04 on free Si Γ with U on site 0's p: the loop arm restarts from a converged state, where
    // Kerker/Pulay converges in 2-3 iterations (linear relax 1.0 diverges on a restart, LinearResponsePlan §3e finding 5); the fixed-point
    // arm starts from the SEED at U = U_SC, where Kerker/Pulay never converged (relax 0.1-0.3, 200 iterations) and linear+DIIS takes 164.
    // The claim is about the converged STATE, so the two routes to it may differ.
    const nlohmann::json kerker={{"pulayDepth",8},{"pulayStart",3},{"kerkerG0",1.0},{"startingRelaxRo",0.3}};   // free Si Γ: relax 0.45 never converges
    auto run=[](double U_eV, nlohmann::json post, const std::string& tag, const nlohmann::json& mixing)
    {
        nlohmann::json scf={{"NMaxIter",300},{"minDeltaRhoPerElectron",1e-7},{"minDeltaE",1e-10},{"minDeltaFD",1e-7},{"minVirial","off"},{"minFD","off"}};
        scf.update(mixing);
        const nlohmann::json deck={
            {"structure","Si_diamond"}, {"kmesh",{1,1,1}}, {"basis",{{"data","SIPP_SR"}}},
            {"solid",{{"densityEcut",20.0},{"hubbard",{{{"site",0},{"l",1},{"U_eV",U_eV},{"projector","siteLMultiplets"}}}}}},
            {"scf",scf}, {"postSCF",post}};
        qchem::deck::RunSpec spec; qchem::deck::FromJson(deck, spec);
        qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
        const fs::path dir=scratch.Path()/("qchem_it_si_lrloop_"+tag);
        fs::remove_all(dir);
        qchem::deck::Provenance pv; pv.codeVersion="it";
        const auto out=qchem::deck::Run(spec, pv, dir);
        EXPECT_TRUE(out.converged) << tag << ": " << out.summary;
        std::ifstream in(out.revision);
        const nlohmann::json rec=nlohmann::json::parse(in);
        fs::remove_all(dir);
        return rec.at("results").at("postSCF");
    };
    const nlohmann::json A=run(0.0, {{{"hubbardLinearResponse",{{"perturb",{0}}}}},
                                     {{"hubbardLoop",{{"estimator","linearResponse"},{"perturb",{0}},{"tolU_eV",1e-4},{"maxOuter",12}}}}}, "loop", kerker);
    ASSERT_TRUE(A.at(0).at("ok").get<bool>()) << A.at(0).at("summary");
    ASSERT_TRUE(A.at(1).at("ok").get<bool>()) << A.at(1).at("summary");
    const double U0=A.at(0).at("U_eV").at(0).get<double>();
    const auto& traj=A.at(1).at("U_eV");
    const double U0loop=traj.front().at(0).get<double>(), USC=traj.back().at(0).get<double>();
    std::cout << "[R4 gate] U_0 stand-alone " << std::setprecision(8) << U0 << "  loop step 1 " << U0loop << "  U_SC " << USC
              << " eV after " << A.at(1).at("outer") << " outer steps" << std::endl;
    EXPECT_NEAR(U0loop, U0, 1e-8) << "(1) the loop's first estimate is the stand-alone U of the same state";
    EXPECT_GT(std::fabs(USC-U0), 10*1e-4) << "(2) the loop did not move U -- did SetU reach the term?";
    EXPECT_EQ(A.at(1).at("estimated"), nlohmann::json::array({0}));

    const nlohmann::json B=run(USC, {{{"hubbardLinearResponse",{{"perturb",{0}}}}}}, "fixedpoint", nlohmann::json::object());
    ASSERT_TRUE(B.at(0).at("ok").get<bool>()) << B.at(0).at("summary");
    const double Uout=B.at(0).at("U_eV").at(0).get<double>();
    std::cout << "[R4 gate] fixed point: U_in " << std::setprecision(8) << USC << "  U_out " << Uout << "  diff " << Uout-USC << std::endl;
    // MEASURED 2026-10-04: U_0 1.2335018 -> U_SC 1.2399187 eV in 3 outer steps; from the seed, U_out(U_SC) = 1.2399189 (1.7e-7 eV).
    // Gated at the loop's own tolU_eV (the last step moved 3e-5).
    EXPECT_NEAR(Uout, USC, 1e-4) << "(3) U_SC is not a fixed point of U_out(U_in)";
}


// THE TWO-RUN SPLIT (OpenWork "LR on REAL TRIM blocks", user ruling 2026-11-18).  A Γ point is a TRIM, so the deck's ground state runs on
// REAL blocks (run #1); at its linear response the deck hands the converged state to run #2, a setup that plans the response (every
// block complex), which ADOPTS it -- the saved orbitals promoted, verified by one Fock build, no SCF iteration (SolidCalculation::Adopt).
// The claims: U is the one-complex-run control's (the same state, so equal to the two SCFs' convergence); run #2 ran NO SCF iteration; its
// energy is run #1's; its eigenpair residual meets the response's reference gate; and both decisions are filed as policy rows.
TEST(GPW_Si, Γ_U_LMult_LinearResponseAdoptsTheRealGroundState)
{
    namespace fs=std::filesystem;
    struct Ran { double U=0.0, E=0.0; std::vector<qchem::report::json> split, adopt, run2; };
    // The CONTROL is the same deck as ONE complex run: an action after the response that needs an SCF'd run (an ACBN0 estimate) keeps
    // the deck from splitting (SplitsAtResponse), so it plans the response at setup and converges complex from the start -- the
    // production route that replaced forceComplex (retired 2026-11-19, OpenWork G4).
    auto run=[](bool oneComplexRun, const std::string& tag)
    {
        const nlohmann::json scf={{"NMaxIter",100},{"minDeltaRhoPerElectron",1e-8},{"minDeltaE",1e-11},{"minDeltaFD",1e-8},{"minVirial","off"},
                                  {"minFD","off"},{"pulayDepth",8},{"pulayStart",3},{"kerkerG0",1.0},{"startingRelaxRo",0.3}};
        nlohmann::json post={{{"hubbardLinearResponse",{{"perturb",{0}}}}}};
        if (oneComplexRun) post.push_back({{"estimateHubbardU",nlohmann::json::object()}});
        const nlohmann::json deck={
            {"structure","Si_diamond"}, {"kmesh",{1,1,1}}, {"basis",{{"data","SIPP_SR"}}},
            {"solid",{{"densityEcut",20.0},
                      {"hubbard",{{{"site",0},{"l",1},{"U_eV",0.0},{"projector","siteLMultiplets"}}}}}},
            {"scf",scf}, {"postSCF",post}};
        qchem::deck::RunSpec spec; qchem::deck::FromJson(deck, spec);
        qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
        const fs::path dir=scratch.Path()/("qchem_it_si_lr_adopt_"+tag);
        fs::remove_all(dir);
        qchem::deck::Provenance pv; pv.codeVersion="it";
        qchem::report::ClearGlobal();
        const auto out=qchem::deck::Run(spec, pv, dir);
        EXPECT_TRUE(out.converged) << tag << ": " << out.summary;
        std::ifstream in(out.revision);
        const nlohmann::json rec=nlohmann::json::parse(in);
        fs::remove_all(dir);
        EXPECT_TRUE(out.energy) << tag << ": the run has no energy";
        Ran r; r.E=out.energy.value_or(0.0);
        std::function<void(const qchem::report::json&)> walk=[&](const qchem::report::json& j)
        {
            if (j.is_object())
                for (auto it=j.begin(); it!=j.end(); ++it)
                {
                    if (it.key()=="policy" && it.value().is_array())
                        for (const auto& row : it.value())
                        {
                            if (row.value("name","")=="ResponseSplit") r.split.push_back(row);
                            if (row.value("name","")=="AdoptState")    r.adopt.push_back(row);
                        }
                    if (it.key()=="responseRun") r.run2.push_back(it.value());
                    walk(it.value());
                }
            else if (j.is_array()) for (const auto& e : j) walk(e);
        };
        walk(qchem::report::GlobalReport());
        const auto& lr=rec.at("results").at("postSCF").at(0);
        EXPECT_TRUE(lr.at("ok").get<bool>()) << tag << ": " << lr.at("summary");
        r.U=lr.at("U_eV").at(0).get<double>();
        return r;
    };
    const Ran split=run(false, "split");
    const Ran cplx =run(true,  "cplx");
    std::cout << "[split gate] U split " << std::setprecision(10) << split.U << "  one complex run " << cplx.U << "  diff " << split.U-cplx.U << " eV" << std::endl;
    // Two independent SCFs, each converged to drho/N 1e-8: U agrees to their convergence, far inside the 1e-4 eV the U loop gates on.
    EXPECT_NEAR(split.U, cplx.U, 1e-6);
    ASSERT_FALSE(split.split.empty()) << "the split deck filed no ResponseSplit row";
    for (const auto& row : split.split)
        EXPECT_NE(row.value("decided","").find("TWO runs"), std::string::npos) << "a Γ ground state has a real block to hand over: " << row.dump();
    ASSERT_FALSE(split.adopt.empty()) << "run #2 filed no AdoptState row";
    for (const auto& row : split.adopt)
        EXPECT_NE(row.value("decided","").find("ADOPTED"), std::string::npos) << "the state must be adopted, not re-converged: " << row.dump();
    ASSERT_FALSE(split.run2.empty()) << "run #2 reported nothing under the hand-over";
    for (const auto& r2 : split.run2)
    {
        EXPECT_EQ(r2.at("iterations").get<double>(), 0.0) << "run #2 ran SCF iterations";   // AdoptState's record: one spelling (was scfIterations)
        EXPECT_LT(r2.at("eigenpairResidual").get<double>(), 1e-4) << "the response's reference gate";
        // The same state: run #2's E[D] is run #1's to round-off (TiO₂ k222 real vs complex: 1e-12).
        EXPECT_NEAR(r2.at("energy").get<double>(), split.E, 1e-9) << "run #2's energy is run #1's";
    }
    EXPECT_TRUE(cplx.split.empty()) << "an action after the response that needs an SCF'd run keeps the deck one complex run";
    EXPECT_TRUE(cplx.adopt.empty()) << "a one-run deck adopts nothing";
}

// A deck's hubbardFiniteDifference needs complex blocks (its +-alpha SCFs measure occupations through the complex-only Hubbard probe),
// and since forceComplex was retired (OpenWork G4, 2026-11-19) nothing states that but the deck's own plan: PlannedResponseQMeshes
// counts it as a q = 0 response, so the setup builds every block complex, and the deck runs as ONE run (the
// +-alpha SCFs cannot be adopted).  Before the rule a Γ deck would have built REAL blocks and the probe would have thrown.
TEST(GPW_Si, Γ_U_LMult_FiniteDifferencePlansComplexBlocks)
{
    namespace fs=std::filesystem;
    const nlohmann::json scf={{"NMaxIter",100},{"minDeltaRhoPerElectron",1e-7},{"minDeltaE",1e-10},{"minDeltaFD",1e-7},{"minVirial","off"},
                              {"minFD","off"},{"pulayDepth",8},{"pulayStart",5},{"kerkerG0",1.0},{"startingRelaxRo",0.45}};
    const nlohmann::json deck={
        {"structure","Si_diamond"}, {"kmesh",{1,1,1}}, {"basis",{{"data","SIPP_SR"}}},
        {"solid",{{"densityEcut",20.0},{"hubbard",{{{"site",0},{"l",1},{"U_eV",0.0},{"projector","siteLMultiplets"}}}}}},
        {"scf",scf}, {"postSCF",{{{"hubbardFiniteDifference",{{"perturb",{0}},{"alpha_eV",0.1}}}}}}};
    qchem::deck::RunSpec spec; qchem::deck::FromJson(deck, spec);
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_it_si_fd");
    fs::remove_all(dir);
    qchem::deck::Provenance pv; pv.codeVersion="it";
    qchem::report::ClearGlobal();
    const auto out=qchem::deck::Run(spec, pv, dir);
    ASSERT_TRUE(out.converged) << out.summary;
    std::ifstream in(out.revision);
    const nlohmann::json rec=nlohmann::json::parse(in);
    fs::remove_all(dir);
    std::vector<qchem::report::json> split, ansatz;
    for (const auto& row : qchem::policy::Rows(qchem::report::GlobalReport()))
    {
        if (row.value("name","")=="ResponseSplit") split.push_back(row);
        if (row.value("name","")=="Ansatz")        ansatz.push_back(row);
    }
    // The setup files its decision: one Ansatz row, every block complex.  (Until 2026-11-22 a Scope("policy") in the GPW point build erased
    // the setup's rows from the deck's report; the probe running -- on REAL blocks it throws -- was then the only proof the plan worked.)
    ASSERT_EQ(ansatz.size(), 1u) << "the setup's Ansatz row is not in the deck run's report";
    EXPECT_NE(ansatz[0].value("decided","").find("COMPLEX"), std::string::npos) << ansatz[0].dump();
    for (const auto& row : split) EXPECT_EQ(row.value("decided","").find("TWO runs"), std::string::npos) << "the +-alpha SCFs cannot be adopted: " << row.dump();
    const auto& fd=rec.at("results").at("postSCF").at(0);
    EXPECT_TRUE(fd.at("ok").get<bool>()) << fd.dump();
    ASSERT_FALSE(fd.at("fd").empty());
    const auto& one=fd.at("fd").at(0);
    ASSERT_TRUE(one.contains("chi")) << "the finite difference failed: " << one.dump();
    EXPECT_TRUE(one.at("restored").get<bool>());
    for (const auto& c : one.at("chi")) EXPECT_TRUE(std::isfinite(c.get<double>()));
    EXPECT_LT(one.at("chi").at(0).get<double>(), 0.0) << "a bare occupation response chi_JJ is negative";
}

// PANEL case 6 (OpenWork §3 "GDM false-converges on a carried stage whose Hamiltonian CHANGED", CLOSED 2026-10-29): the loop arm
// of Γ_U_LMult_Kerker_Pulay_Cplx_LinearResponseUIsAFixedPoint_Panel under an EXPLICIT Ladder (DIIS -> GDM).  On 2026-10-26 a carried stage
// started at [F,D] ~5e-7, GDM's drho gate passed with the state unmoved, and the loop ran 12 outer steps NOT converged.  The first
// panel baseline (2026-10-29) runs 3 outer steps to U_SC 1.2399 (consistent with 1e0b2069: [F,D] in the default gate); GREEN, kept
// so a gate change that lets a direct minimiser pass on its own step goes red here.
TEST(GPW_Si, Γ_U_LMult_Ladder_LinearResponseUIsAFixedPoint_Panel)
{
    namespace fs=std::filesystem;
    qchem::IterationBudget budget(125, "Si +U linear-response loop under an explicit Ladder (regime 5; 100 = cold 79 + carried 11 + 10, 2026-10-29 panel baseline)");
    const nlohmann::json scf={{"NMaxIter",100},{"minDeltaRhoPerElectron",1e-7},{"minDeltaE",1e-10},{"minDeltaFD",1e-7},{"minVirial","off"},{"minFD","off"}};
    const nlohmann::json deck={
        {"structure","Si_diamond"}, {"kmesh",{1,1,1}}, {"basis",{{"data","SIPP_SR"}}},
        {"accelerator","Ladder"},
        {"solid",{{"densityEcut",20.0},
                  {"hubbard",{{{"site",0},{"l",1},{"U_eV",0.0},{"projector","siteLMultiplets"}}}}}},
        {"scf",scf},
        {"postSCF",{{{"hubbardLoop",{{"estimator","linearResponse"},{"perturb",{0}},{"tolU_eV",1e-4},{"maxOuter",12}}}}}}};
    qchem::deck::RunSpec spec; qchem::deck::FromJson(deck, spec);
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_it_si_lrloop_ladder");
    fs::remove_all(dir);
    qchem::deck::Provenance pv; pv.codeVersion="it";
    const auto out=qchem::deck::Run(spec, pv, dir);
    ASSERT_TRUE(out.converged) << out.summary;
    std::ifstream in(out.revision);
    const nlohmann::json rec=nlohmann::json::parse(in);
    fs::remove_all(dir);
    const auto& loop=rec.at("results").at("postSCF").at(0);
    ASSERT_TRUE(loop.at("ok").get<bool>()) << loop.at("summary");
    const double USC=loop.at("U_eV").back().at(0).get<double>();
    EXPECT_NEAR(USC, 1.2399187, 1e-3) << "the Kerker/Pulay arm's self-consistent U";
}

//------------------------------------------------------------------------------------------------------------------------------------
// Si DIAMOND RELAXES ITS CELL ON GPW (doc/OpenWork.md §2 "Real relaxations end to end", the easy cases: controller plan 2026-11-20 (a),
// after rutile showed the hard case).  Cell only: diamond has no free internal coordinate, so the map over the detected group (Fd-3m)
// has ONE coordinate, the cubic constant.  FREE density (all 27 k-points, the plain Becke mesh), the group held by the map.  The oracle is
// CP2K CELL_OPT on the identical model (`~/Code/cp2k-runs/Si/si_k333_cellopt.{inp,out}`): the Γ-centred 3x3x3 mesh (MONKHORST-PACK 3 3 3,
// odd, so it holds Γ; FULL_GRID), PADE (stated: the GTH-PADE PP's own functional), SIPP_SR, GTH q4, CUTOFF 400 Ry.  Both start at
// a = 10.40 bohr, the fcc primitive cell, on the DEFAULT accuracy (the raster pilot sizes every grid at the reference, see below).
// CP2K's minimum: a 10.242904 bohr, E -7.849454525 Ha (5 steps).  Diamond is STABLE here:
// CP2K's free CELL_OPT from 0.002 fractional noise (`si_k333_free_cellopt.out`, 200 steps, not converged) never went below -7.8492577.
namespace
{
//! Si diamond at cubic constant \a a0 (fcc primitive cell, GTH q4, PADE, SIPP_SR, k333, FREE density) with the Fd-3m map over its group;
//! runs \a body on the run's surface and the map.  \a stated: the grids the default accuracy's raster pilot settled on at a = 10.40
//! (2026-11-20, its "a deck restates these grids as" line: the ball doubled to cutoffFactor 16, Becke (100, 53)), else the pilot runs.
void WithSi(double a0, bool stated, const char* label,
            const std::function<void(qchem::PotentialEnergySurface&, const qchem::CellWyckoffMap&)>& body)
{
    using namespace qchem;
    const double h=0.5*a0;
    UnitCell cell(Matrix3D<double>(0.0,h,h,  h,0.0,h,  h,h,0.0));
    cell.AddAtom(14, rvec3_t(0.0,0.0,0.0));
    cell.AddAtom(14, rvec3_t(0.25,0.25,0.25));
    SCFParams p; p.NMaxIter=100; p.MinΔρPerElectron=1e-7; p.MinΔE=std::nullopt; p.MinΔFD=std::nullopt; p.MinVirial=std::nullopt; p.MinFD=std::nullopt;
    RunOptions o; o.Nelec=8; o.species={{"Si",4}}; o.label=label; o.scf=p;
    o.model=Hamiltonian::Model::PADE;   // the GTH-PADE PP's own functional, and CP2K's &PADE
    o.solid.cellStrainAllowance=0.05;   // the minimum is COMPRESSED from the start: the frozen sizes over-converge
    o.solid.quadratureMeshSymmetric=false;      // a FREE geometry run: one plain Becke mesh at every point
    if (stated)
    {
        o.accuracy.eps=0.0;
        o.solid.cutoffFactor=16.0;
        o.solid.tolerances.rasterX=o.solid.tolerances.xcRasterX=19.35139721329466;
        o.solid.tolerances.vlocRasterX=21.583068172270572;
        o.solid.tolerances.vlocEps=1e-6;
        o.quadratureMesh=qcMesh::BeckeXCParams(100, 2.0, 53);
    }
    const auto setup=SolidSetup::Resolve(Lattice_3D(cell, ivec3_t(3,3,3)), {.data=BasisSet::Gaussian::BasisSetData::SIPP_SR}, o);
    auto run=MakeSolidGeometryRun(setup, {SCFStage{p, SCFAccelerators::Type::Auto}}, nullptr, CarryRule::AO, /*relaxCell*/true);
    const PESGeometry ref=run.surface->Reference();
    const CellWyckoffMap map(ref, setup->DetectedSymmetry(setup->lattice));
    ASSERT_EQ(map.Dimension(), 1u) << "diamond's one free coordinate is the cubic constant";
    body(*run.surface, map);
}
} // namespace

// The cold run is in the PERIODIC tier (33 min alone, past the long tier's 3600 s beside two others); its twin is the ONE point below.
TEST(GPW_Si, k333_RelaxesToCP2KsCell_Long)
{
    using namespace qchem;
    WithSi(10.40, /*stated*/false, "Si relax", [](PotentialEnergySurface& pes, const CellWyckoffMap& map)
    {
        auto r=GeometryOptimizer(pes, map, OptimizerOptions::FromEps(1e-6)).Run();
        ASSERT_TRUE(bool(r)) << r.Error().details;
        qchem::FormatGuard keep(std::cout);
        std::cout<<"[relax] Si: "<<r->Steps()<<" steps, "<<r->history.size()<<" evaluations"<<std::endl;
        for (const auto& it : r->history)
            std::cout<<"[relax]   "<<std::setw(3)<<it.index<<"  E "<<std::setprecision(10)<<std::fixed<<it.value<<std::defaultfloat
                     <<"  max|g| "<<std::setprecision(3)<<std::scientific<<it.maxGradient<<"  |s| "<<it.stepLength
                     <<std::defaultfloat<<(it.accepted ? "" : "  rejected")<<std::endl;
        const rmat3_t& A=*r->geometry.cell;
        const double a=2.0*A(1,0);   // the fcc primitive vector (0, a/2, a/2) is the first column
        std::cout<<std::setprecision(10)<<"[relax] Si a "<<a<<"  E "<<r->value<<"  (CP2K a 10.242904, E -7.849454525)"<<std::endl;
        EXPECT_NEAR(A(0,0), 0.0, 1e-8); EXPECT_NEAR(A(2,0), A(1,0), 1e-8);   // still fcc (the map holds it)
        // MEASURED 2026-11-20 (33 min on 4 threads, 3 evaluations; most of it the pilot's 4 audit rounds): a 10.243201, E -7.8494563, 3e-4 bohr
        // and 1.8 μHa from CP2K's.  THE DEFAULT ACCURACY IS THE POINT: the pilot doubles the density ball 4 -> 32 Ha (round 0 delivered 8.4e-3
        // in Eee on the 4 Ha start) and settles Becke (100, 53).  At accuracy 0 the same relaxation stops at a 10.2324, E -7.8502356: the
        // stated ball is the pilot's unjudged START (2 alpha_max = 4 Ha, N = 8), 2.6 mHa off CP2K at its cell (probe 2026-11-20: 20 or 60 Ha
        // rasters with Becke (80, 41) give 8 μHa and σ -4e-7 Ha/bohr³ there; Becke (40, 29) alone leaves σ +2.1e-5, ~0.2 % of a).
        EXPECT_NEAR(a, 10.242904, 2e-3);
        EXPECT_NEAR(r->value, -7.849454525, 2e-5);
    });
}

// THE TWIN: CP2K's minimum is a stationary point of OUR surface -- one point at CP2K's cubic constant on the pilot's grids, stated.  The
// cold start (a 10.40) has max|g| 1.2e-2; the relaxation above ends 3e-4 bohr from this point.
TEST(GPW_Si, k333_CP2KsCellIsStationary_Long)
{
    using namespace qchem;
    WithSi(10.242904, /*stated*/true, "Si twin", [](PotentialEnergySurface& pes, const CellWyckoffMap& map)
    {
        const rvec_t q=map.Start();
        const PESGeometry g=map.At(q);
        auto point=pes.ConvergeAt(g.cell, g.R, map.PointRequest());
        ASSERT_TRUE(bool(point)) << point.Error().details;
        const rvec_t grad=map.Project(q, map.Gradient(q, *point));
        qchem::FormatGuard keep(std::cout);
        std::cout<<std::setprecision(10)<<"[stationary] Si at CP2K's cell: E "<<point->energy<<" (CP2K -7.849454525)  g "
                 <<std::setprecision(3)<<std::scientific<<grad[0]<<std::defaultfloat<<std::endl;
        EXPECT_LT(std::fabs(grad[0]), 1e-4);
        EXPECT_NEAR(point->energy, -7.849454525, 2e-5);
    });
}


// ONE TABLE PER (BLOCK, QUADRATURE) OVER THE WHOLE PILOT (hub option B stage 3 (2), lane A 2026-12-01; user ruling 2026-12-01 (C)).  A GGA
// δ fit builds Φ and ∇Φ per orbital block on the XC points; before the run's PhiTableStore every pilot round and every fixed-D reference
// rebuilt them (LiCoO₂ PBE+U k222: 72 ∇Φ builds of 442 s, 8 distinct).  Si Γ PBE on a STATED coarse Becke mesh (never raised: a stated
// mesh is a user decision), the pilot sizing the rasters and the ball from eps: the mesh never moves, so its ONE Γ block's tables are
// built ONCE per point set it lives on.  A cheap mesh (nR 20, L 11): the claim is the count, not the energy.
TEST(GPW_Si, Γ_Becke_PBE_PilotBuildsEachXCTableOnce)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    RunOptions o=OptionsFor(si, "Si Gamma Becke PBE table store");
    o.solid.densityEcut=20.0;
    o.model=qchem::Hamiltonian::Model::PBE; o.pp=std::string("gth-pbe-valence");
    o.quadratureMesh=qcMesh::BeckeXCParams(/*nRadial*/20, /*mhlAlpha: default*/-1.0, /*angularDegree*/11); o.solid.quadratureMeshSymmetric=false;
    o.scf=ProductionGates();
    // THE COUNT IS THE TIMING LEDGER'S, not the store's: every Φ / ∇Φ build charges its bucket wherever it happens, so a fit that bypassed the
    // store (and built privately) is counted too -- stage 1's lesson, a sharing gate must not read the sharer's own bookkeeping.
    auto calls=[](const report::json& table, const std::string& bucket)
    {
        return table.contains(bucket) ? table.at(bucket).at("calls").get<size_t>() : size_t(0);   // keyed by the bucket's name (D-REPORT-TREE-REVIEW C1)
    };
    report::TimingWindow window("Si PBE table store gate", /*driver*/false);
    auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
    const report::json ledger=window.Breakdown();
    auto R=calc->Result();
    ASSERT_TRUE(R) << Why(R);
    const auto cost=calc->PilotCost();
    const size_t phi=calls(ledger, "setup: XC-mesh Phi tables"), grad=calls(ledger, "setup: XC-mesh grad-Phi tables");
    std::cout<<"[table store] rounds "<<cost.rounds<<", quadratures "<<cost.xcQuadratureBuilds<<"; ledger: Phi "<<phi<<", gradPhi "<<grad
             <<"; store: Phi "<<cost.phiBuilds<<", gradPhi "<<cost.gradBuilds<<std::endl;
    EXPECT_EQ(cost.xcQuadratureBuilds, 1u) << "a stated mesh is never raised";
    // THE EXPECTED COUNT: ONE Γ block on THREE point sets -- the run's mesh and the two rung-up meshes the round's references audit it on
    // (angular, radial); each set's Φ and ∇Φ built once, every build through the run's stores.  (Before the stores: once per fit.  The
    // cross-ROUND reuse is GPW_O2Box.Γ_Becke_Imp_M3_Pulay_PilotSizesTheRaster's, 3 rounds; this pilot settles in one.)  The GGA's ∇Φ is the
    // subject here: it is what LiCoO₂ PBE+U paid 72 x 442 s for.
    EXPECT_EQ(phi,  3u) << "one block x three point sets";
    EXPECT_EQ(grad, 3u) << "and its grad-Phi tables";
    EXPECT_EQ(cost.phiBuilds,  phi)  << "every Phi table through the run's stores";
    EXPECT_EQ(cost.gradBuilds, grad) << "every grad-Phi table too";
    EXPECT_EQ(cost.retiredPhiStoresAlive, 0u);
}

// ONE +U PROJECTOR SET PER GEOMETRY POINT (lane S 2026-12-20; user: "we don't [want] to cache an <ij|f> table and waste it by creating a
// new f (with a new ID)").  The +U term built its pseudo-atomic set in its constructor, so every Hamiltonian -- each pilot round and each
// fixed-D reference -- carried a NEW set: the same functions under a new identity, so a table over them could never outlive one reference.
// The run now builds it once per point and hands it to all of them.  Si Gamma, pseudo-atomic U on Si p, the pilot sizing the rasters from eps
// (its references are Hamiltonians too).  THE COUNT IS THE RUN'S (PilotCost: every build through the policy layer); the ledger's set-overlap
// calls show that more than one Hamiltonian carried the term, so the claim is not vacuous.
TEST(GPW_Si, Γ_U_PilotBuildsTheProjectorSetOnce)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    RunOptions o=OptionsFor(si, "Si Gamma U=2 eV p (pseudo-atomic), pilot: one +U set");
    o.solid.densityEcut=20.0;
    o.solid.hubbard={HubbardU(0,1,2.0), HubbardU(1,1,2.0)};
    o.scf=ProductionGates();
    auto calls=[](const report::json& table, const std::string& bucket)
    {
        return table.contains(bucket) ? table.at(bucket).at("calls").get<size_t>() : size_t(0);
    };
    report::TimingWindow window("Si +U set gate", /*driver*/false);
    auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
    const report::json ledger=window.Breakdown();
    auto R=calc->Result();
    ASSERT_TRUE(R) << Why(R);
    const auto cost=calc->PilotCost();
    const size_t hams=calls(ledger, "setup: atom-centred set overlap (+U projectors)");   // one per (Hamiltonian, block); Gamma has one block
    // THE LEDGER'S COUNT beside the run's (the table-store gate's lesson): a Hamiltonian that built a set of its own is counted there too.
    const size_t sets=calls(ledger, "setup: +U projector set (pseudo-atomic functions)");
    std::cout<<"[+U set] rounds "<<cost.rounds<<", Hamiltonians carrying +U "<<hams<<", sets built "<<cost.hubbardSetBuilds<<" (ledger "<<sets<<")"<<std::endl;
    EXPECT_GT(hams, 1u) << "the pilot's references carry the +U term too (else the count below proves nothing)";
    EXPECT_EQ(cost.hubbardSetBuilds, 1u) << "one geometry point: ONE set, handed to every Hamiltonian";
    EXPECT_EQ(sets, 1u) << "and no Hamiltonian built one of its own";
    EXPECT_EQ(cost.a1SetBuilds, 0u) << "xc.fit is not Auxiliary";
}

// ONE V_loc LONG MATRIX PER DISTINCT ASSEMBLY AT A GEOMETRY POINT (GridOwnershipDesign S3, lane S 2026-12-22).  Every GPW basis the pilot
// builds (the run's, each raised round, each fixed-D reference) assembled V_loc long again: LiCoO2 k222 ran `setup: local-PP LONG` 72 times
// for 7 distinct assemblies.  The point's store now keys the matrix by its assembly's content.  Si Gamma, the pilot sizing the rasters from
// eps (its references are GPW bases over the run's molecular basis).  THE COUNT IS THE LEDGER'S beside the store's: every gather is a store
// build, and the pilot asked for more matrices than it built.
TEST(GPW_Si, Γ_PilotGathersEachLocalPPLongAssemblyOnce)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    RunOptions o=OptionsFor(si, "Si Gamma, pilot: one V_loc long matrix per assembly");
    o.solid.densityEcut=20.0;
    o.scf=ProductionGates();
    auto calls=[](const report::json& table, const std::string& bucket)
    {
        return table.contains(bucket) ? table.at(bucket).at("calls").get<size_t>() : size_t(0);
    };
    report::TimingWindow window("Si V_loc long store gate", /*driver*/false);
    auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
    const report::json ledger=window.Breakdown();
    auto R=calc->Result();
    ASSERT_TRUE(R) << Why(R);
    const auto cost=calc->PilotCost();
    const size_t gathers=calls(ledger, "setup: local-PP LONG (custom G-ball)");
    std::cout<<"[V_loc long store] rounds "<<cost.rounds<<", asked "<<cost.vlocLongAsks<<", built "<<cost.vlocLongBuilds<<" (ledger "<<gathers<<")"<<std::endl;
    EXPECT_GE(cost.rounds, 1) << "the pilot ran (else there are no references to share with)";
    EXPECT_EQ(gathers, cost.vlocLongBuilds) << "every V_loc long gather at this point went through the store";
    EXPECT_GT(cost.vlocLongAsks, cost.vlocLongBuilds) << "some basis read a matrix another basis built";
}

// ONE r-GRID OBJECT PER RASTER AT A POINT (GridOwnershipDesign S3b, lane S 2026-12-22).  Each raster pilot reference built a whole ladder,
// and every level of it built its own r-grid object (mesh, FFT engine), though the references share most rasters with the run and with each
// other.  The point's registry now builds one per distinct (cell, divisions) and hands the same object to every ladder level on it.  Si
// Gamma, the pilot sizing the rasters from eps: it asked for more r-grid objects than it built.
TEST(GPW_Si, Γ_PilotBuildsEachRasterGridOnce)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    RunOptions o=OptionsFor(si, "Si Gamma, pilot: one r-grid object per raster");
    o.solid.densityEcut=20.0;
    o.scf=ProductionGates();
    auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
    auto R=calc->Result();
    ASSERT_TRUE(R) << Why(R);
    const auto cost=calc->PilotCost();
    std::cout<<"[r-grid registry] rounds "<<cost.rounds<<", asked "<<cost.rasterGridAsks<<", built "<<cost.rasterGridBuilds<<std::endl;
    EXPECT_GE(cost.rounds, 1) << "the pilot ran (else there are no references to share with)";
    EXPECT_GE(cost.rasterGridBuilds, 1u) << "the run's ladder took its r-grid objects from the point's registry";
    EXPECT_GT(cost.rasterGridAsks, cost.rasterGridBuilds) << "some ladder level reused an r-grid object another level or reference built";
}

// ONE BLOCK PER k-BLOCK AT A POINT (GridOwnershipDesign S4c step 4; the S4b orbital cores before it, lane S 2026-12-23).  Every GPW basis
// the pilot builds (the run's, each raised round, each fixed-D reference) built new blocks, and each block built its grid-free tables again:
// LiCoO2 k222 counted 72 block builds for 4 k-blocks, and KB 128 times before the row-288 store.  A block holds no raster since S4c step 3,
// so the point's blocks are shared and every basis over the run's molecular basis is a per-recipe VIEW over them: S, T, nuclear, local-PP
// short, KB and every block-keyed cache once per k-block.  Si Gamma (ONE k-block), the pilot sizing the rasters from eps.  THE COUNT IS THE
// LEDGER'S beside the blocks': every KB assembly is the block's, one for the whole point.
TEST(GPW_Si, Γ_PilotBuildsEachBlockOnce)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    auto calls=[](const report::json& table, const std::string& bucket)
    {
        return table.contains(bucket) ? table.at(bucket).at("calls").get<size_t>() : size_t(0);
    };
    // Two balls: a STATED densityEcut, and the AUTO ball (densityEcut < 0), whose "density ball x 2" reference doubles cutoffFactor
    // instead of densityEcut.  A run-level factor in the block key split the point's blocks there (the controller's 2026-12-24 review:
    // the fallback raster's cutoffFactor was in it); the fallback is now sized by rigorous bounds, and the key holds no run-level factor.
    for (const double densityEcut : {20.0, -1.0})
    {
        SCOPED_TRACE("densityEcut "+std::to_string(densityEcut));
        RunOptions o=OptionsFor(si, "Si Gamma, pilot: one block per k-block");
        o.solid.densityEcut=densityEcut;
        o.scf=ProductionGates();
        report::TimingWindow window("Si point blocks gate", /*driver*/false);
        auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
        const report::json ledger=window.Breakdown();
        auto R=calc->Result();
        ASSERT_TRUE(R) << Why(R);
        const auto cost=calc->PilotCost();
        const size_t kb=calls(ledger, "setup: separable PP (KB)"), shortPP=calls(ledger, "setup: local-PP SHORT (analytic lattice sum)");
        std::cout<<"[point blocks] densityEcut "<<densityEcut<<": rounds "<<cost.rounds<<", asked "<<cost.blockAsks<<", built "<<cost.blockBuilds
                 <<"; KB built "<<cost.kbBuilds<<" (ledger "<<kb<<"), local-PP short (ledger "<<shortPP<<")"<<std::endl;
        EXPECT_GE(cost.rounds, 1) << "the pilot ran (else there are no references to share with)";
        EXPECT_EQ(cost.blockBuilds, 1u) << "one k-block (Gamma): one block for the run and every reference over its molecular basis";
        EXPECT_GT(cost.blockAsks, cost.blockBuilds) << "some basis at this point is a view over the run's block";
        EXPECT_EQ(cost.kbBuilds, 1u) << "the KB channels: built once for the point";
        EXPECT_EQ(kb, cost.kbBuilds) << "every KB assembly at this point is the block's";
        EXPECT_EQ(shortPP, 1u) << "the local-PP short matrix: built once for the point";
    }
}

// ONE COLLOCATION PER DENSITY ON A BECKE-XC RUN (lane S 2026-12-07, from the LiCoO2 CP2K attribution).  The raw XC raster (rho[D] at L0's
// points) is read only by a uniform-XC run; its route B collocates the completion rung's pairs a SECOND time per density.  Since the level
// stage became eager (D-COLLOCMEMO-DENSITY-STATE, 1c1a68834) a Becke run carrying B paid that collocation unread: LiCoO2 k222 U=0, 42
// scatters for 21 densities, +220 s (+30%) each.  The policy now gives a run with no raw XC feed XCRungFeed::None.  The COUNT is the
// ledger's: `rho ball closure` is one per density's rho-tilde, `pair scatter` one per collocation, `XC rung pairs onto L0 (B)` one per B pass.
// The CONTROL arm states uniform XC with route B on the same grids, so the rung exists and B fires there (else the Becke claim is vacuous).
TEST(GPW_Si, Γ_Becke_CollocatesEachDensityOnce)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    auto calls=[](const report::json& table, const std::string& bucket)
    {
        return table.contains(bucket) ? table.at(bucket).at("calls").get<size_t>() : size_t(0);
    };
    struct Count {size_t densities=0, scatters=0, rungB=0;};
    auto run=[&](bool becke) -> Count
    {
        RunOptions o=OptionsFor(si, becke ? "Si Gamma Becke one collocation" : "Si Gamma uniform B control");
        o.solid.densityEcut=20.0;
        if (becke) o.quadratureMesh=qcMesh::BeckeXCParams(/*nRadial*/20, /*mhlAlpha: default*/-1.0, /*angularDegree*/11);
        else {SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform; o.solid.xcRungFeed=qchem::policy::XCRungRoute::PairsOnL0;}
        o.solid.quadratureMeshSymmetric=false;
        o.scf=ProductionGates();
        report::TimingWindow window(becke ? "Si Becke collocation count" : "Si uniform B control", /*driver*/false);
        auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
        const report::json ledger=window.Breakdown();
        EXPECT_TRUE(calc->Result()) << Why(calc->Result());
        return Count{calls(ledger, "scf: rho ball closure (FFT + G-combine)"), calls(ledger, "scf: collocate density (pair scatter)"),
                     calls(ledger, "scf: XC rung pairs onto L0 (B)")};
    };
    const Count u=run(false), b=run(true);
    std::cout<<"[collocations] uniform B: densities "<<u.densities<<", scatters "<<u.scatters<<", B passes "<<u.rungB
             <<"; Becke: densities "<<b.densities<<", scatters "<<b.scatters<<", B passes "<<b.rungB<<std::endl;
    ASSERT_GT(u.rungB, 0u) << "the control: these grids have a completion rung, and route B collocates its pairs again";
    EXPECT_GT(u.scatters, u.densities) << "the control: the B passes are collocations of their own";
    ASSERT_GT(b.densities, 0u);
    EXPECT_EQ(b.rungB, 0u) << "a Becke-XC run has no raw XC feed: no B pass";
    EXPECT_EQ(b.scatters, b.densities) << "one collocation per density";
}

// THE PERIODIC GGA (GGA stage 3, the free Becke delta point route) vs CP2K's raster route on the same cell, basis (SIPP_SR) and GTH family
// at Gamma (~/Code/cp2k-runs/Si/si_gga_{lda,pbe}.inp: IntegrationTests/CP2K/si_fcc_gpw.inp at CUTOFF 400 Ry, flat there; PBE with
// GTH-PBE-q4 = our gth-pbe-valence).  CP2K: LDA -7.115057694, PBE -7.068464765.  OURS on the Becke ladder (measured 2026-11-21):
//     mesh 40/L29 (the default recipe)  LDA -7.114937640  PBE -7.068337775   (+120 / +127 uHa: the mesh, shared by both functionals)
//     mesh 60/L23                       LDA -7.115083709  PBE -7.068462908
//     mesh 100/L35                      LDA -7.115063557  PBE -7.068468785   (-5.9 / -4.0 uHa; PBE - LDA +1.8 uHa)
// so the Becke quadrature converges at the 1e-5 level for both: a GGA adds no error of its own.  The gate STATES NO MESH: the GGA route
// chooses Becke and the pilot sizes it from eps (controller ruling 2026-11-21, pin 31); it settles at (100, L53), 0.4 uHa from CP2K.
TEST(GPW_Si, Γ_Becke_PBE_CP2K_Long)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    const Lattice_3D lat=LatticeOf(si);
    RunOptions o=OptionsFor(si, "Si Gamma Becke PBE");
    o.solid.densityEcut=20.0;
    o.model=qchem::Hamiltonian::Model::PBE; o.pp=std::string("gth-pbe-valence");   // the XC mesh UNSTATED: the GGA route picks Becke and sizes it from eps
    o.scf=TightGates(60);
    auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
    auto R=calc->Result();
    ASSERT_TRUE(R) << Why(R);
    EXPECT_NEAR(R->TotalCharge(), 8.0, 1e-6);
    EXPECT_NEAR(R->Energy(), -7.068464765, 2e-5) << "PBE on the mesh the run sized from eps vs CP2K's converged raster";
}

// THE RE-CONVERGED PBE FORCE AND STRESS (the PBE row's "re-converged solid force/stress gate", lane S 2026-11-29): one SolidSession point,
// SCF converged, forces and stress requested, against CP2K on the same model.  The fixed-D gates (UTCalculation HamiltonianForces
// ...PBEForceAndVirialAtFixedD...) prove each term is its own energy's derivative; this proves the whole converged answer is the same
// number another code gets.  The cell is the fixed-D gate's: Si_diamond (a 10.26) strained by its shear D, the second atom moved to
// (0.27, 0.24, 0.26), so both the forces and the off-diagonal stress are nonzero.  Γ, SIPP_SR, GTH-PBE q4 (gth-pbe-valence), the XC
// mesh UNSTATED (the GGA route picks Becke and the pilot sizes it from eps).  The oracle: `~/Code/cp2k-runs/Si/si_pbe_dist_c{400,800}`
// (si_gga_pbe.inp, the energy gate's deck, with this cell, ENERGY_FORCE, STRESS_TENSOR ANALYTICAL, EPS_SCF 1e-8): 400 -> 800 Ry moves a
// force by <= 6e-8 Ha/bohr and the stress by <= 1.4e2 bar (5e-7 Ha/bohr^3), the energy by 2.5e-9 Ha.  The 800 Ry numbers below.
TEST(GPW_Si, Γ_Becke_PBE_ForcesAndStressAreCP2Ks_Long)
{
    using namespace qchem;
    const Material si=Materials::Get("Si_diamond");
    const Matrix3D<double> D(1.01,0.02,-0.01,  0.02,0.99,0.015,  -0.01,0.015,1.0);   // the fixed-D gate's shear and distortion
    UnitCell cell(D*si.cell->GetCellMatrix());
    cell.AddAtom(14, rvec3_t(0.0,0.0,0.0));
    cell.AddAtom(14, rvec3_t(0.27,0.24,0.26));
    RunOptions o=OptionsFor(si, "Si Gamma Becke PBE forces");
    o.solid.densityEcut=20.0;   // the energy gate's
    o.model=Hamiltonian::Model::PBE; o.pp=std::string("gth-pbe-valence");
    o.imposeSymmetry=false; o.solid.quadratureMeshSymmetric=false;   // a SolidSession point: the plain atom-centred mesh
    SCFParams par=TightGates(60); par.MinΔρPerElectron=1e-7;
    o.scf=par;
    SolidSession pes(SolidSetup::Resolve(Lattice_3D(cell, ivec3_t(1,1,1)), {.data=BasisSetData::SIPP_SR}, o), {SCFStage{par, o.accelerator}});
    const PESGeometry ref=pes.Reference();
    auto P=pes.ConvergeAt(ref.cell, ref.R, PESRequest{.forces=true, .stress=true});
    ASSERT_TRUE(P) << P.Error().details;
    std::cout<<std::setprecision(10)<<"[Si PBE forces] E "<<P->energy<<"  (CP2K 800 Ry -7.063401042)"<<std::endl;
    const OracleForcesAndStress cp2k{
        .F={rvec3_t(1.81011476e-02, 3.91652445e-02, 4.54749115e-02), rvec3_t(-1.81011369e-02, -3.91652457e-02, -4.54748988e-02)},
        .Pbar=Matrix3D<double>( 5.79890572023e+05, -5.86144287817e+04, -9.21679054183e+04,
                               -5.86144287817e+04,  5.32732733836e+05, -1.63744261286e+04,
                               -9.21679054183e+04, -1.63744261286e+04,  5.67657601677e+05)};
    // MEASURED 2026-11-29 (4 threads, 143 s): forces within 6.2e-6 Ha/bohr of CP2K's (|F| 6.3e-2), the stress within 8.5e-8 Ha/bohr^3
    // (25 bar of 5.6e5), E 1.6e-7 Ha.  The gates are twice what the run's eps (1e-5 Ha) promises: 2 eps per bohr for a force, and 2 eps / Omega
    // for the stress (sigma = (1/Omega) dE/d(strain), Omega 75 bohr^3: eps under a unit strain is 1.3e-7 Ha/bohr^3).
    EXPECT_EQ(ForceAndStressMisfit(*P, cp2k, 2e-5, 3e-7, "Si PBE"), "");
    EXPECT_NEAR(P->energy, -7.063401042, 2e-5);
}

// CLAIM (selector A, user ruling 2026-11-25 relayed: "I agree for 1. uniform first for LDA energy runs"; trigger re-ruled 2026-11-26): an ENERGY
// run with its XC mesh unstated tries the uniform route first, and when the uniform XC term is over eps with no uniform knob left (lane A's
// L0 demand refuted: L0 rose and the error did not fall, or the pilot's own end over eps; qchem.XCRoutePolicy) the pilot switches to the
// Becke mesh, says so in a SolidXCRouteSwitched row naming the reading, the target and the rasters, and climbs it to the energy a Becke run
// reaches.  Moved here from NaF 2026-11-28: under lane A's L0 demand NaF settles on uniform (GPW_NaF.Γ_Imp_EnergyRunSettlesOnUniform_Long).
// MEASURED 2026-11-28 on main 8b37c715f + selector A (`~/Code/qchem6-runs/anchors/selA/si5_A.r2.log`): the uniform XC reads 4.3e-6 at L0 x 6
// in round 0, then 3.2e-4 at x 7.6 once the density raster rises (x 7.445): refuted, the switch fires at round 1, and the climb settles on
// Becke (80, L41 GL), the stated-Becke twin's mesh, at its energy to 1e-10 (si5_Bk.r2.log); 291 s against the twin's 300 s, 4 threads.
//! Si k222 (this deck) on the Becke route at eps 1e-5, its kind stated alone: the energy the switched run must reach (si5_Bk.r2.log, 2026-11-28).
constexpr double kSiBeckeE_eps1e5=-7.7784712735;
TEST(GPW_Si, k222_Imp_EnergyRunSwitchesToBeckeWhenUniformStalls_Long)
{
    namespace fs=std::filesystem;
    const nlohmann::json deck={
        {"structure","Si_diamond"}, {"kmesh",{2,2,2}}, {"basis",{{"data","SIPP_SR"}}}, {"imposeSymmetry",true}, {"accuracy",1e-5},   // NO xc mesh
        {"scf",{{"NMaxIter",100},{"minDeltaRhoPerElectron",1e-7},{"minFD",2e-8},{"minDeltaE","off"},{"minDeltaFD","off"},{"minVirial","off"}}}};
    qchem::deck::RunSpec spec; qchem::deck::FromJson(deck, spec);
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_it_si_xc_switch");
    fs::remove_all(dir);
    qchem::deck::Provenance pv; pv.codeVersion="it";
    const auto out=qchem::deck::Run(spec, pv, dir);
    fs::remove_all(dir);
    ASSERT_TRUE(out.converged) << out.summary;
    ASSERT_TRUE(out.energy);
    auto named=[](const std::string& n)
    {
        std::vector<qchem::report::json> r;
        for (const auto& x : QuadratureMeshRows("Si_diamond", n)) if (x["name"]==n) r.push_back(x);
        return r;
    };
    const auto route=named("SolidXCRoute"), switched=named("SolidXCRouteSwitched"), mesh=named("SolidQuadratureMeshSettled");
    ASSERT_EQ(route.size(), 1u) << "the setup files its XC route once";
    EXPECT_NE(route[0]["decided"].get<std::string>().find("uniform XC route"), std::string::npos) << route[0].dump();
    ASSERT_EQ(switched.size(), 1u) << "the pilot switches once";
    const std::string why=switched[0]["reason"];
    const bool noKnobLeft = why.find("raising L0")!=std::string::npos || why.find("NOT SETTLED on the uniform route")!=std::string::npos;
    EXPECT_TRUE(noKnobLeft) << "the demand stalled, or the pilot's end over eps: " << why;
    EXPECT_NE(why.find("against the target 2.000e-05 Ha"), std::string::npos) << "the reading against the target: " << why;
    EXPECT_NE(why.find("rasters "), std::string::npos) << "the rasters at both rounds: " << why;
    ASSERT_EQ(mesh.size(), 1u) << "the climbed Becke mesh then settles";
    EXPECT_NE(mesh[0]["decided"].get<std::string>().find("after the uniform route"), std::string::npos) << mesh[0].dump();
    EXPECT_NEAR(*out.energy, kSiBeckeE_eps1e5, 2e-5) << "the energy a Becke run reaches at this eps (target eps x 2 atoms)";
}

// THE GDM SEARCH DIRECTION IS A DECK CHOICE THAT CHANGES THE PATH, NOT THE ANSWER (lane A 2026-12-19, OpenWork §3 [G7] L-BFGS row; the
// seam qchem.SCFAccelerator.Internal.GDMDirection): the same Si Γ PBE deck under PR-CG and under gdm.direction LBFGS (the default) reaches
// one fixed point, and the record names the stated model.  Both stop at Δρ 1e-8 per electron, so their energies agree to that gate's square
// plus summation roundoff; 1e-9 is that with room.  MEASURED on the race deck (~/Code/qchem6-runs/Si/lane-a-lbfgs): 36 rounds PR-CG, 28 LBFGS,
// E equal to 1e-11.  The iteration counts are a measurement, not the claim (the race is the record).
TEST(GPW_Si, Γ_PBE_GDM_LBFGS_eqPRCG)
{
    namespace fs=std::filesystem;
    using nlohmann::json;
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("qchem_it_si_lbfgs");
    fs::remove_all(dir);
    qchem::deck::Provenance pv; pv.codeVersion="it";
    auto run=[&](const char* direction)
    {
        const json gdm={{"direction",direction}};
        const json deck={{"structure","Si_diamond"},{"kmesh",{1,1,1}},{"model","PBE"},{"pp","gth-pbe-valence"},{"basis",{{"data","SIPP_SR"}}},
                         {"xc",{{"fit","Delta"},{"mesh",{{"cellKind","Becke"},{"nRadial",20},{"angularDegree",11}}}}},
                         {"solid",{{"xcMeshSymmetric",false}}},{"scf",{{"minDeltaRhoPerElectron",1e-8}}},
                         {"acceleratorOptions",{{"gdm",gdm},{"ladder",{{"gdm",gdm}}}}}};
        qchem::deck::RunSpec spec; qchem::deck::FromJson(deck, spec);
        const auto out=qchem::deck::Run(spec, pv, dir);
        EXPECT_TRUE(out.converged) << direction << ": " << out.summary;
        std::ifstream in(out.revision); return json::parse(in);
    };
    const json cg=run("PolakRibiereCG"), lb=run("LBFGS");
    EXPECT_EQ(lb["run"]["acceleratorOptions"]["gdm"]["direction"], "LBFGS") << "the record carries the stated model";
    EXPECT_EQ(cg["run"]["acceleratorOptions"]["gdm"]["direction"], "PolakRibiereCG");
    const double Ecg=cg["results"]["energy"].get<double>(), Elb=lb["results"]["energy"].get<double>();
    printf("Si Γ PBE: E(LBFGS) - E(PR-CG) = %+.2e Ha\n", Elb-Ecg);
    EXPECT_NEAR(Elb, Ecg, 1e-9) << "two search directions, one fixed point";
    fs::remove_all(dir);
}

//================================================================================================
//  THE SOLID'S MINIMUM CHECK (doc/MinimumCheckPlan.md M6).  A STATED minimumCheck makes every Bloch block complex (policy Ansatz) and checks
//  the converged state's orbital Hessian at q = 0 behind the gap screen; an UNSTATED solid keeps its real TRIM blocks and its setup files
//  MinimumCheckSolid ("NOT checked", and why); a smeared stage is not checked (the free energy's Hessian has the occupation response).
//================================================================================================
namespace
{
std::vector<report::json> RowsNamed(const std::string& name)
{
    std::vector<report::json> rows;
    const auto& G=report::GlobalReport();
    for (auto it=G.begin(); it!=G.end(); ++it) for (const auto& r : qchem::policy::Rows(it.value(), name)) rows.push_back(r);
    return rows;
}
}

// Setup only (no SCF): the unstated solid says it is not checked; the stated one plans complex blocks and says why.
TEST(GPW_Si, Γ_MinimumCheckPlansComplexBlocksOnlyWhenStated)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    RunOptions o=OptionsFor(si, "Si minimum check plan"); o.solid.densityEcut=20.0;
    auto prepare=[&](){ GpwReport report("Si "+o.label, false); ASSERT_TRUE(qchem::SolidCalculation::Prepare(SolidSetup::Resolve(LatticeOf(si), MakeBasisSR(*si.cell), o))); };
    report::ClearGlobal();
    prepare();
    auto unstated=RowsNamed("MinimumCheckSolid");
    ASSERT_EQ(unstated.size(), 1u);
    EXPECT_NE(unstated[0]["decided"].get<std::string>().find("NOT checked"), std::string::npos);
    EXPECT_NE(unstated[0]["reason"].get<std::string>().find("complex"), std::string::npos) << "the row says why: the response face is complex-only";
    o.minimumCheck=true;
    report::ClearGlobal();
    prepare();
    EXPECT_TRUE(RowsNamed("MinimumCheckSolid").empty()) << "a stated check files no not-checked row";
    bool complexAnsatz=false;
    for (const auto& r : RowsNamed("Ansatz")) complexAnsatz |= r["decided"].get<std::string>().find("COMPLEX")!=std::string::npos;
    EXPECT_TRUE(complexAnsatz) << "the stated check makes every Bloch block complex, and says so";
}

// The check itself on Si Γ (gap 0.07 Ha, under the screen): a MINIMUM, λ_min just above the smallest gap (measured 0.07480932; the Davidson
// residual 1e-4 gives λ to ~1e-7, the gate absorbs roundoff of the SCF's converged state, ΔE 1e-6).
TEST(GPW_Si, Γ_TheMinimumCheckReadsAMinimum)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    RunOptions o=OptionsFor(si, "Si minimum check"); o.solid.densityEcut=20.0; o.minimumCheck=true;
    o.scf=ProductionGates();
    report::ClearGlobal();
    { GpwReport report("Si "+o.label, false);
      auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(LatticeOf(si), MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
      ASSERT_TRUE(calc->Result()); }
    const auto rows=RowsNamed("MinimumCheck");
    ASSERT_EQ(rows.size(), 1u);
    EXPECT_EQ(rows[0]["verdict"], "choose");
    EXPECT_EQ(rows[0]["detail"]["verdict"], "minimum");
    EXPECT_NEAR(rows[0]["detail"]["lambdaMin"].get<double>(), 0.0748093, 2e-4);
    EXPECT_NE(rows[0]["reason"].get<std::string>().find("k -> k+q"), std::string::npos) << "the scope names what the q = 0 check cannot see";
}

// A smeared stage is not checked, and says why (never silence).
TEST(GPW_Si, Γ_Smear_MinimumCheckSaysASmearedStageIsNotChecked)
{
    const Material si=qchem::Materials::Get("Si_diamond");
    RunOptions o=OptionsFor(si, "Si minimum check smeared"); o.solid.densityEcut=20.0; o.minimumCheck=true;
    o.scf=ProductionGates(); o.scf.SmearingkT=1e-3;
    report::ClearGlobal();
    { GpwReport report("Si "+o.label, false);
      auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(LatticeOf(si), MakeBasisSR(*si.cell), o)).TakeValue(); (void)calc->Converge();
      ASSERT_TRUE(calc->Result()); }
    const auto rows=RowsNamed("MinimumCheck");
    ASSERT_EQ(rows.size(), 1u);
    EXPECT_EQ(rows[0]["detail"]["verdict"], "not checked");
    EXPECT_NE(rows[0]["reason"].get<std::string>().find("kT > 0"), std::string::npos);
}
