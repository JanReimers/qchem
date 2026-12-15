// File: IntegrationTests/GPW/Al.C  Al FCC -- the degenerate-NLManifold / Fermi-surface metal (3s2 3p1, a=7.653): smearing, annealing, global mu, IBZ.
//
// THE GRID (doc/TestSuitePlan.md §3): TEST(<Basis>_<Material>, <k>_[Grid]_[Fit]_[Sym]_[Spin]_[Occ]_[Machinery]_[Ansatz]_[Seed]_<Claim>)
// -- axis tokens in fixed order, the facade's defaults elided (k always named); the claim is CP2K (oracle anchor),
// Anchor (did-E-move), eq<Token> (a ONE-axis twin: this point equals the same point with that axis moved) or a
// property verb.  Tests are laid out in axis order.  `scripts/testgrid` renders the coverage table from these names.
//
//   GPW_Al.Γ_Imp_Converges
//   GPW_Al.Γ_Imp_Anneal_Anchor
//   GPW_Al.k222_Smear_GlobalMu_Anchor_Long
//   GPW_Al.k222_Imp_Smear_GlobalMu_eqFree_Long
//   GPW_Al.k222_Uni_Imp_Smear_GlobalMu_eqFree   (its short twin)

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
#include <iomanip>      // setprecision (the order-parameter trajectory line)

import qchem.SCFCap;                             // IterationBudget: the convergence PANEL's budget (doc/SCFRobustnessPlan.md §4)
import qchem.UnitCell;                           // UnitCell, FCCUnitCell
import qchem.Lattice_3D;                         // Lattice_3D
import qchem.BasisSet;                           // Complex_BS, Real_BS
import qchem.BasisSet.Orbital_1E_IBS;            // Complex_OIBS (the overlap-spectrum diagnostic)
import qchem.BasisSet.PlaneWave.PlaneWave_IBS;   // PlaneWave_IBS (the seed's CD fit basis)
import qchem.BasisSet.Lattice.BasisSet;       // GPWFactory (the GPW basis container)
import qchem.BasisSet.Gaussian.Point.Factory;          // Gaussian::Factory, BasisSetData/Engine/Angular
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
import qchem.Reporting;                          // report:: -- bracket the GPW run so grids/basis sections land
import qchem.Symmetry.Spin;                      // Spin
import qchem.LASolver;                           // qchem::Ortho (Cholesky | Eigen | SVD -- basis orthogonalisation)
import qchem.BasisSet.Gaussian.Lattice.GPW_IBS;         // GPW_IBS (build a concrete block for the collocation diagnostic)
import qchem.BasisSet.GMap;              // PairProjection<dcmplx> (the collocation weight tensor); SymmetryDefects (§3 diagnostic)
import qchem.Pseudopotential.GTH_Potentials;      // GetGTH, GTH_PP (the PP model, for the matrix-trace probe)
import qchem.Types;

using namespace qchem;
using BasisSet::Real_BS;
using BasisSet::Complex_BS;
using qchem::BasisSet::Gaussian::BasisSetData;

using namespace qchem::tests::gpw;   // the harness: Materials cells, gates, recipes, probes (IntegrationTests/GPW/Harness.C)


// (item 2a) Integer aufbau on the degenerate 3p, IMPOSED.  It used to be THE MOTIVATION for smearing ("cannot converge"):
// aufbau puts the lone 3p electron in ONE of three degenerate orbitals, the density MATRIX rotates freely inside the
// manifold, and the old Δρ (a D-based number) floored above tolerance.  RE-JUDGED 2026-10-22 (D-MINDRHO): the gate is now
// the L1 residual of the real-space density the Hamiltonian sees, and an imposed run star-averages that density every
// iteration -- so the field is stationary and the run CONVERGES (11 iterations), to Etot -1.9212152, 6.5e-5 Ha below the
// annealed anchor's kT-independent internal energy (-1.92115, Γ_Imp_Anneal_Anchor).  (A FREE aufbau run converges too,
// to a symmetry-broken state with a small gap: -1.92294.)  Smearing stays the principled route for a metal; this gate pins
// that the honest residual no longer mistakes a D rotation for an unconverged field.
// D-DEGEN-FILL (2026-11-08): the lone 3p electron is now SHARED over the three orbitals (1/3 each, the kT -> 0 Fermi limit), so
// D no longer depends on which orbital the eigensolver lists first.  Before, the run reached -1.9212128 in 14 iterations on main
// and -1.9212153 on lane S's tree (one step jumped 6e-3 with the Fock otherwise identical to 1e-15: two states, picked by
// roundoff).  Now -1.9212152506 in 9, one state, and the run files a `choose` row (DegenerateLevelFill).
TEST(GPW_Al, Γ_Imp_Converges)
{
    const Material al=qchem::Materials::Get("Al_fcc");        // Al (Zion=3): 3s^2 3p^1
    const Lattice_3D lat=LatticeOf(al);
    RunOptions o=AlOptions(al);
    SCFParams par=AlGates(40); par.SmearingkT=0.0; par.Verbose=true;   // aufbau (no smearing)
    GpwReport report("Al "+o.label, par.Verbose);
    o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisLowQ(*al.cell, BasisSetData::VALENCE_LOWQ_SR), o)).TakeValue(); (void)calc->Converge();

    auto R=calc->Result();
    ASSERT_TRUE(R) << "the star-averaged density of an imposed aufbau run is stationary: the residual gate converges";
    EXPECT_NEAR(R->TotalCharge(), 3.0, 1e-6);
    EXPECT_NEAR(R->Energy(), -1.92115, 2e-4) << "near the annealed anchor's internal energy";
    EXPECT_NEAR(calc->LastIterateTerms()["MinusTS"], 0.0, 1e-12);   // no smearing => no entropy term
}


// EVERY SEED REACHES THE SAME STATE (user ruling 2026-11-12, "Core guess + WARN, both"): the imposed aufbau state of the Uniform-seeded gate
// above is the state, whatever the start.  Three starts: the stated Uniform opt-in, the stated core-Hamiltonian guess (what the Auto rule
// takes for a species the seed library lacks; that branch is unit-tested in SolidSetup), and the Auto rule itself -- IonicSAD since the
// valence library covers Al q3 (row 189, 2026-11-15; until then this case was the uncovered species, which until 2026-11-12 threw at seed
// time, which is why AlOptions states Uniform).
TEST(GPW_Al, Γ_Imp_EverySeedReachesTheSameAufbauState)
{
    using qchem::ChargeDensity::SeedStrategy;
    const Material al=qchem::Materials::Get("Al_fcc");
    const Lattice_3D lat=LatticeOf(al);
    SCFParams par=Gates(40, 1e-8, std::nullopt); par.SmearingkT=0.0;   // tighter than AlGates' 1e-5, so each energy is the state's
    double E[3]={0,0,0};
    const SeedStrategy seeds[3]   ={SeedStrategy::Uniform, SeedStrategy::CoreGuess, SeedStrategy::Default};
    const SeedStrategy resolved[3]={SeedStrategy::Uniform, SeedStrategy::CoreGuess, SeedStrategy::IonicSAD};
    const char* name[3]={"uniform", "core guess", "auto"};
    for (int i=0;i<3;i++)
    {
        RunOptions o=AlOptions(al);
        o.seed=seeds[i];
        GpwReport report(std::string("Al ")+name[i]+" seed "+o.label, par.Verbose);
        o.scf=par;
        const auto setup=SolidSetup::Resolve(lat, MakeBasisLowQ(*al.cell, BasisSetData::VALENCE_LOWQ_SR), o);
        EXPECT_EQ(setup->opts.seed, resolved[i]) << name[i];
        auto calc=qchem::SolidCalculation::Prepare(setup).TakeValue(); (void)calc->Converge();
        auto R=calc->Result();
        ASSERT_TRUE(R) << "the " << name[i] << " seed must reach the imposed aufbau state";
        EXPECT_NEAR(R->TotalCharge(), 3.0, 1e-6);
        E[i]=R->Energy();
    }
    EXPECT_NEAR(E[1], E[0], 1e-8) << "the core guess reaches the state the stated Uniform seed does";
    EXPECT_NEAR(E[2], E[0], 1e-8) << "the Auto seed (IonicSAD) reaches the state the stated Uniform seed does";
}


// (item 2b) THE CURE + ANNEALING (doc/GPWPlan1.md item 2): a DESCENDING kT schedule (0.02 -> 0.01 -> 0.005 Ha),
// re-seeding each stage from the previous converged density.  Fermi smearing puts μ in the degenerate manifold
// so each 3p orbital takes the SAME fractional occupation -- the density is cubic-symmetric and STATIONARY, and
// every stage converges Δρ where aufbau cannot.  Annealing makes the cold end cheap: the kT=0.005 cold-START
// takes ~44 iters, but re-seeded from kT=0.01 it converges in ~17.  The Mermin −TS<0, so GetTotalEnergy() is
// the free energy A=E−TS (below the internal E); the INTERNAL energy E=A−(−TS) is kT-INDEPENDENT to ~1e-7
// across all three stages (−1.92115) -- the physical T→0 answer, and a strong self-consistency check on the
// smearing thermodynamics (gate iii).
TEST(GPW_Al, Γ_Imp_Anneal_Anchor_Panel)   // PANEL case 12 (regime 3, metal kT > 0): the three-stage anneal's budget
{
    qchem::IterationBudget budget(19, "Al fcc anneal, three smeared stages (regime 3; 15 = 13+1+1 measured, 2026-10-29 panel baseline)");
    const Material al=qchem::Materials::Get("Al_fcc");        // Al (Zion=3): 3s^2 3p^1
    const Lattice_3D lat=LatticeOf(al);
    RunOptions o=AlOptions(al);
    // Accelerator = plain DIIS (NOT the DIIS->GDM Ladder).  MEASURED 2026-07-28: the Ladder's GDM tail rung is
    // INCOMPATIBLE with Fermi smearing here.  GDM builds its geodesic DIRECTION from the fixed-occupation
    // electronic gradient [F,D], but line-searches the FREE energy A=E−TS with the occupations Fermi-refilled
    // per trial (SCFIterator DirectMinStep).  Under fractional occupation those disagree: A is stationary where
    // the smeared gradient (not [F,D]) is zero, so at the DIIS fixed point [F,D]~4e-3≠0, and GDM's first step is
    // a persistent FALLBACK (GPW_GDMTRACE: best(Et−Ecur)=+0.42, all 12 backtracks uphill) -> occupations flip
    // (cfg `*`), the run never recovers.  This is NOT a grid / non-variationality fault (DIIS converges the SAME
    // E[ρ] cleanly to −1.97521); GDM just needs the occupation-response term to tail-polish a smeared free
    // energy.  So DIIS here; GDM+smearing is a captured follow-up (doc/GPWPlan1.md item 2).
    std::vector<qchem::SCFStage> schedule;
    for (double kT : {0.02, 0.01, 0.005})
    {
        SCFParams par=AlGates(); par.SmearingkT=kT;
        schedule.push_back({par, qchem::SCFAccelerators::Type::DIIS});
    }
    GpwReport report("Al "+o.label, false);
    o.scf=schedule.front().params; o.accelerator=schedule.front().accelerator;   // stage 0 runs on the graph Prepare builds
    auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisLowQ(*al.cell, BasisSetData::VALENCE_LOWQ_SR), o)).TakeValue();
    (void)calc->Converge(schedule);
    auto R=calc->Result();
    ASSERT_TRUE(R) << "Fermi-smearing annealing converges Δρ where integer aufbau cannot (degenerate 3p): " << Why(R);
    EXPECT_NEAR(R->TotalCharge(), 3.0, 1e-6);
    const qchem::EnergyBreakdown E=R->EnergyTerms();
    EXPECT_LT(E["MinusTS"], 0.0);                              // −TS<0 => A=GetTotalEnergy() sits below internal E (gate iii)
    // did-E-move anchors at the coldest stage (kT=0.005): the free energy A and the kT-independent internal E.
    EXPECT_NEAR(E.GetTotalEnergy(), -1.934665, 2e-3);                          // A = E − TS at kT=0.005
    EXPECT_NEAR(E.GetTotalEnergy()-E["MinusTS"], -1.921148, 2e-3);              // internal E (T→0 physical value)
}


// (item 3) GLOBAL μ ACROSS k-BLOCKS -- the true metal fill.  FCC Al on a 2×2×2 Γ-centred Bloch mesh (8
// k-blocks) with ONE chemical potential across the whole BZ (Crystal_EC global mode + the composite cross-k
// Fermi fill): charge SLOSHES between k-points under a single μ instead of each k being pinned to a fixed
// per-block count.  This is the structural step a metal needs -- the partially-filled 3p band disperses with
// k, so no per-k integer (or per-k Fermi) occupation is right; the physical occupation is set by where each
// k's bands sit relative to the ONE Fermi level.  WHAT THIS GATES: (a) charge is conserved as the BZ-weighted
// Σ_k w_k n_k = 3 (the weight-consistency guard -- the μ constraint uses the SAME w_k the density applies);
// (b) the single μ CONVERGES the mesh where per-block filling cannot (measured: AL_GLOBAL=0 at 2×2×2 forces 3
// e⁻ at every k and lands non-converged garbage A≈-0.46, vs the global μ's converged -2.117 -- the charge
// MUST redistribute between k-points); (c) k-sampling lowers the energy vs Γ-only (-1.92 → -2.12, real
// dispersion).  Reduces EXACTLY to the per-block Fermi at a single k (verified: global≡per-block to 1e-12 at Γ).
TEST(GPW_Al, k222_Smear_GlobalMu_Anchor_Long)
{
    const Material al=qchem::Materials::Get("Al_fcc");        // Al (Zion=3): 3s^2 3p^1
    const Lattice_3D lat=LatticeOf(al, ivec3_t(2,2,2));       // 8-point Γ-centred Bloch mesh (weights sum to 1)
    RunOptions o=AlOptions(al, "Al FCC 2x2x2 global mu");
    o.imposeSymmetry=false;                    // the FULL mesh: the IBZ-folded sibling below must reproduce it
    // THE BECKE KIND STATED (lane B 2026-12-11, the ball pair on one raster; pin 10): this case's subject below is the Becke climb's rung
    // HANDED to the next round.  It used to reach Becke through selector A's switch, which fired on a "beside the ball" XC reading of
    // 1.18e-5 Ha: the ball x 2 on ITS OWN raster against the run, i.e. an XC-raster change.  On one raster the ball moves no XC point
    // (Bl and the x + 8 reference read the same Exc, 5.781e-6) and the uniform route meets the 1e-5 target: it settles there in one round,
    // Etot -2.1169675067 against the Becke climb's -2.1169679586 (4.5e-7, the two routes judged against each other).  The switch itself
    // is gated on Si (GPW_Si.k222_Imp_EnergyRunSwitchesToBeckeWhenUniformStalls_Long); this states Becke's kind alone, sized by eps.
    o.quadratureMesh=qcMesh::BeckeXCParams(); o.quadratureMeshKindOnly=true;
    SCFParams par=AlGates(); par.SmearingkT=0.01;
    GpwReport report("Al "+o.label, false);
    o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisLowQ(*al.cell, BasisSetData::VALENCE_LOWQ_SR), o)).TakeValue(); (void)calc->Converge();
    auto R=calc->Result();
    ASSERT_TRUE(R) << "one μ across the BZ converges the dispersive metal (per-block filling cannot): " << Why(R);
    EXPECT_NEAR(R->TotalCharge(), 3.0, 1e-6);  // BZ-weighted Σ_k w_k n_k = 3 (weight-consistency guard)
    const qchem::EnergyBreakdown E=R->EnergyTerms();
    EXPECT_LT(E["MinusTS"], 0.0);              // −TS<0 => A=GetTotalEnergy() is the free energy (gate iii)
    std::cout<<"[Al global-μ full-mesh] A="<<E.GetTotalEnergy()<<std::endl;   // the IBZ pin's route-matched partner
    EXPECT_NEAR(E.GetTotalEnergy(), -2.11681, 3e-3);   // did-E-move anchor (2×2×2 global-μ free energy A)
    EXPECT_LT(E.GetTotalEnergy(), -1.95);      // dispersion: well below the Γ-only -1.92 (k-sampling binds)
    // ONE QUADRATURE PER DISTINCT MESH (hub option B stage 3): the pilot's round-1 climb raises the Becke mesh (nR 40, L 29 -> nR 80,
    // L 47).  That climbed mesh is the rung round 1's reference was built on, and the run's registry holds it (matched by recipe,
    // XCQuadratureDiffers), so round 2's run is HANDED it: the run builds 1 quadrature, the start mesh (stage 3 (1) alone built 2;
    // measured 2026-12-01, lane A).
    EXPECT_EQ(calc->PilotCost().xcQuadratureBuilds, 1u) << "the start mesh only: the climbed rung is the reference's, handed to round 2";
    EXPECT_EQ(calc->PilotCost().retiredPhiStoresAlive, 0u) << "the climbed-away mesh's tables (and its rungs') are FREED, never piled up (stage 3 (2) RAM rule)";
}


// (item 3, IBZ/k-star) FOLDING IS EXACT.  The 8-point 2×2×2 Γ-mesh folds to 3 irreducible k-points under the
// cubic point group, and the density is STAR-AVERAGED consistently: the G-space Hartree via the reciprocal ops
// the basis exposes (GetReciprocalPointOps, ctor-injected into the composite density), and the real-space XC
// raster via the DIRECT ops (cFIT_SF_ABS::SymmetrizeRaster, ctor-injected into the Vxc fit basis -- so XC stays
// on the non-negative ρ_DM raster).  So the reduced run reproduces the full-mesh GPW_Al.k222_Smear_GlobalMu_Anchor_Long free energy
// to grid/SCF tolerance (measured ~6e-8) with fewer k-points -- the IBZ payoff, done exactly (doc/GPWPlan1 item 3).
TEST(GPW_Al, k222_Imp_Smear_GlobalMu_eqFree_Long)
{
    const Material al=qchem::Materials::Get("Al_fcc");
    const Lattice_3D lat=LatticeOf(al, ivec3_t(2,2,2));
    RunOptions o=AlOptions(al, "Al FCC 2x2x2 IBZ");
    o.imposeSymmetry=true;       // fold to the irreducible wedge AND star-average the density
    SCFParams par=AlGates(); par.SmearingkT=0.01;
    GpwReport report("Al "+o.label, false);
    o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisLowQ(*al.cell, BasisSetData::VALENCE_LOWQ_SR), o)).TakeValue(); (void)calc->Converge();
    auto R=calc->Result();
    ASSERT_TRUE(R) << Why(R);
    EXPECT_NEAR(R->TotalCharge(), 3.0, 1e-6);
    // Re-anchored 2026-08-01: the 0i custom V_loc G-ball (harmonic routing + custom top level) moved the
    // long-PP block by 1.6e-4 on Al's coarse grids -- full mesh AND reduced shift TOGETHER (folding stays
    // exact).  Old kappa-sweep anchor: -2.116812.
    // Re-pinned 2026-08-08 ON THE UNIFORM ROUTE (V2.4, arming the V1.26 cost selector): Al is soft
    // (alpha_max=4), so Auto now costs the two grids and picks uniform -- 4,096 points against Becke's
    // 18,000.  The value it lands on, -2.1169707, is EXACTLY the uniform-route number the previous
    // comment here already recorded, so this re-pin introduces no new quantity; it switches which of two
    // long-known values is the default.
    //   Which is right?  Measured, not assumed (GPW_SCF.DISABLED_GridRouteAB_AlFCC): against a fine Becke
    //   reference the uniform route is CLOSER on both scores -- ||drho||_1 6.18e-4 vs the production
    //   Becke mesh's 8.95e-4, and dEtot -1.34e-5 vs +1.93e-4.  The production Becke mesh's own residual
    //   is the angular error V2.6 measured on this system (Al is the worst case there).  And the uniform
    //   route is converged: refining its cutoff 4x moves ||drho||_1 by 1 part in 6000.
    // Previous anchor, on the Becke route: -2.1174805.
    EXPECT_NEAR(R->Energy(), -2.1169707, 1e-4)           // == the full 8-k-point mesh: IBZ symmetrization is EXACT
        << "IBZ-reduced must reproduce the full-mesh free energy (GPW_Al.k222_Smear_GlobalMu_Anchor_Long prints the same value)";
}

// THE SHORT TWIN of k222_Imp_Smear_GlobalMu_eqFree_Long (user ruling 2026-12-03, controller: the two Al k222 smear gates moved to the long
// tier, over the 60 s budget, "with one condition: That the distinction actually matters in practice" -- the short tier runs on every
// landing).  The SAME claim at the SAME k mesh -- the 2x2x2 mesh folded to its irreducible wedge, one smeared μ across it, reproduces the
// full mesh -- because k222 is the smallest mesh that exercises it (at Γ alone there is nothing to fold, and the global μ IS the
// per-block one).  What makes it cheap is the GRID: both arms on ONE stated uniform raster, no pilot (eps 0).  And the claim is stated
// DIRECTLY, imposed against free on that one grid, not against a pinned anchor -- so the gate is TIGHTER than the long gate's 1e-4: the
// fold is exact, both arms converge the density to 1e-5 (AlGates), and their energies agree to second order in that.
TEST(GPW_Al, k222_Uni_Imp_Smear_GlobalMu_eqFree)
{
    const Material al=qchem::Materials::Get("Al_fcc");
    const Lattice_3D lat=LatticeOf(al, ivec3_t(2,2,2));
    auto arm=[&](bool imposed) -> double
    {
        RunOptions o=AlOptions(al, imposed ? "Al FCC 2x2x2 IBZ (stated grid)" : "Al FCC 2x2x2 full mesh (stated grid)");
        o.imposeSymmetry=imposed;
        o.solid.densityEcut=20.0; o.accuracy.eps=0.0;                     // ONE stated raster, no pilot: the claim is the fold, not the grid
        SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform;            // ... and one XC grid for both arms
        SCFParams par=AlGates(); par.SmearingkT=0.01;
        o.scf=par;
        auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisLowQ(*al.cell, BasisSetData::VALENCE_LOWQ_SR), o)).TakeValue();
        (void)calc->Converge();
        auto R=calc->Result();
        EXPECT_TRUE(R) << o.label << ": " << Why(R);
        if (!R) return 0.0;
        EXPECT_NEAR(R->TotalCharge(), 3.0, 1e-6) << o.label << ": the BZ-weighted charge (one μ across the mesh)";
        return R->Energy();
    };
    const double Efree=arm(false), Eimp=arm(true);
    std::cout << "[Al k222 stated grid] free " << std::setprecision(10) << Efree << "  IBZ " << Eimp << "  diff " << Eimp-Efree << std::endl;
    EXPECT_NEAR(Eimp, Efree, 1e-6) << "the IBZ-folded, star-averaged run reproduces the full mesh on one grid: the fold is exact";
}
