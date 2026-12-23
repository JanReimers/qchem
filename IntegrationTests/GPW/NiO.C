// File: IntegrationTests/GPW/NiO.C  NiO AFM-II -- the CONVERGENCE PANEL's restored-stage recipe case (doc/SCFRobustnessPlan.md §4, Q-R).
//
// Q-R ruling (b) (user 2026-11-13): a NAMED MagneticInsulator (or Metal) recipe RESTORES on its own Null + Kerker+Pulay history from
// iteration 1 (pulayStart 0), not on row 4's DIIS + linear D-mixing <= 0.3 (src/Calculation/SCFRecipe.C).  The case is a WARM restart:
// a vendored pilot-sized state restored onto other grids, so the density MOVES.  An EXACT resume of the same state converges in 1
// iteration under either recipe (measured 2026-11-13), so it cannot tell them apart and is not the gate.
#include "gtest/gtest.h"
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>
#include <nlohmann/json.hpp>

import qchem.Tests.Panel;   // panel::LoadDeck (decks/panel/, a relative restartFrom resolved against decks/states/)
import qchem.Deck;          // deck::PrepareAs / deck::ScheduleToRun (the observer sees every iterate)
import qchem.SCFCap;        // IterationBudget
import qchem.SCFIterator;   // IterationRow (the first-iterate probe)
import qchem.SolidCalculation;
import qchem.Tests.FixedD;  // fixedD::Measure: the energy at a vendored D and its independent routes, no SCF (tier escapes)
import qchem.Reporting;

// Vendored state decks/states/NiO_AFM2_k222_MagneticInsulator.h5: saved by ~/Code/qchem6-runs/NiO/laneA_qr_cold.json (MagneticInsulator
// cold, 18 iterations on the ball rasters, then the raster pilot's 10-iteration re-convergence onto cutoffFactor 4 / V_long x 4.97,
// E -106.3510571976), 2026-11-13.  The deck restores it onto the cold run's FIRST grids (cutoffFactor 2, rasters x 0).
// MEASURED 2026-11-13 (6 threads): 11 iterations, first iterate -106.351423122 (3.6 uHa above), E -106.3514267282.
// RE-PINNED 2026-11-24 (lane S, doc/Pins.md pin 10): lane A's k-fold (3c973a2b8) makes the D-aware collocation screen rule on the
// k-summed |P(R)|, which moved the first iterate +1.279 and E +1.236 uHa (still 11 iterations, Ni moment 1.376).  The independent route
// is the same deck with the screen 100x tighter (solid.tolerances.densityEps 1e-12): first iterate -106.351421694882, E -106.3514253456,
// 148 / 146 nHa from the new values and 1.427 / 1.383 uHa from the old, so the move is a correction (OpenWork_History5 "NiO restore
// panel anchor").  The +-1e-8 gate sits inside the default screen's ~150 nHa residual: a did-it-move anchor.  The SAME restart as
// recipe Insulator (row 4, DIIS + linear 0.3) stops at iteration 1 on a drho of 6.5e-13 while [F,D] is 6.9e-4, 147 nHa high (OpenWork §3
// "A Δρ-only stop certifies an unconverged iterate") -- the case for ruling (b).
// The state's OWNER is decks/panel/NiO_k222_MagneticInsulator_Cold.json (~1.5 h, run by hand, not a gtest).  REFRESH IT ONLY WHEN THIS GATE'S
// CLAIM REQUIRES IT (controller ruling 2026-11-13), never as routine: every refresh adds the full 6.4 MB to git history.
// RE-JUDGED 2026-11-28 (lane A, pin 10; OpenWork §3 "Six SCF-panel anchors moved"): lane A's absolute pair routing (4cb017f0) moved the first
// iterate -106.351421843 -> -106.3510376504 and E -106.3514254919 -> -106.3510376538 (+384 / +388 uHa).  Independent routes, same deck:
// pairRoutingEps 1e-12 gives -106.3510376540 / -106.3510376568, EVERY pair on the finest level (1e-300) -106.3510376546 / -106.3510376574,
// 3.6 nHa from the new values (the +-1e-8 gate holds).  The state is NOT refreshed (the claim does not need it): the restore still takes 8
// iterations (>= 2), but on the new routing the pilot-sized state's grids and these agree, so the first iterate opens 3.4 nHa (not 3.6 uHa)
// above E; [F,D] 3.1e-5 at iteration 1 still moves.  ~/Code/qchem6-runs/NiO/lanea_pin10_routing/nio_{def,e12,fin}.log.
TEST(GPW_NiO, k222_Pol_Smear_Kerker_Pulay_Null_Saved_RestoresOnItsOwnHistory_Panel_Long)
{
    qchem::deck::RunSpec spec;
    qchem::deck::FromJson(qchem::panel::LoadDeck("NiO_k222_MagneticInsulator_WarmRestore.json"), spec);
    const qchem::report::Run run("NiO_k222_warmRestore");
    std::vector<double> E;
    auto calc=qchem::deck::PrepareAs<qchem::SolidCalculation>(spec);
    calc->OnIteration([&E](const qchem::SCFIterator::IterationRow& p){ E.push_back(p.eb.GetTotalEnergy()); });
    ASSERT_TRUE(calc);
    std::size_t used=0;
    bool converged=false;
    {
        qchem::IterationBudget b(13, "NiO k222 MagneticInsulator warm restore onto the cold grids (11 measured, 2026-11-13)");
        converged=bool(calc->Converge(qchem::deck::ScheduleToRun(spec)));
        used=b.Used();
    }
    ASSERT_TRUE(converged);
    ASSERT_FALSE(E.empty());
    std::printf("[Q-R] iterations %zu  first iterate %.12f  E %.12f\n", used, E.front(), calc->Result()->Energy());
    // The FIRST iterate (CLAUDE.md: pin a restart's first iterate): the restored D's energy on these grids, before any mixing.
    // The same D as the fixed-D twin below, the same re-judge:
    // RE-JUDGED 2026-12-10 (lane B, pin 10; the default beckeEps 1e-6 -> 1e-7, user 2026-12-10 "Tight admission, beckeEps 1e-7", after
    // land46's tight P-set bound a3e0bf80e): at the vendored D, beckeEps -> 0 (1e-9, old and new admission agree to 3.6e-10; 1e-11 to
    // 2.6e-10) gives -106.3510376727; the default 1e-7 reads -106.3510376685 (+4.2e-9).  Was -106.3510376504 (the old admission at 1e-6);
    // the tight admission at 1e-6 read -106.3510378118 (-1.39e-7).  ~/Code/qchem6-runs/laneB-reladmit/judge/ (regenerated).
    // RE-JUDGED 2026-12-11 (lane A, pin 10; the static V_long route's quadrature floor on the absolute pair bound): -106.3510376685 ->
    // -106.3510381777 (-0.51 uHa).  At the vendored D, pairRoutingEps 1e-12 (which now also floors the static route) reads the new value
    // 0.27 nHa away (gpwprobe routing-audit).  A tight vlocEps is no judge on this deck: its stated V_long raster aliases the sharper
    // harmonic (v:1e-9 reads 42.6 uHa, max|dH| 0.53, the reference's own predicted alias 4.5e-4).  ~/Code/qchem6-runs/anchors/
    // lane-a-pairrouting/judge2/nio_audit{,2}.log.
    // RE-JUDGED 2026-12-18 (lane A, pin 10; the geometry-only collocation default, policy.dAwareScreen off, user "1. yes, build A";
    // controller OK 2026-12-18 after the panel sweep):
    // -106.3510381777 -> -106.3510380559 (+1.22e-7), the fixed-D twin's E1 at the same D (its screening route, densityEps tightened,
    // reads 3.6e-10 away).  ~/Code/qchem6-runs/sweeps/LastTest.panel.lane-a-veefit.log.
    // RE-JUDGED 2026-12-22 (lane H, pin 10; the l-aware pair routing, SpectralReach): -106.3510380559 -> -106.3510380832 (-2.73e-8).  The
    // fixed-D twin's routing route (every pair on the finest level, the same D) read 2.54e-8 from the default on main and 1.9e-9 now; the
    // finest route itself agrees between the two codes to 3e-11 (-106.35103808125 / -106.35103808128).  Cloud day-38 panel, 6 threads.
    EXPECT_NEAR(E.front(), -106.3510380832, 1e-8) << "the first iterate of the warm restore";
    EXPECT_GE(used, 2u) << "a moved density cannot be certified at iteration 1 (row 4 stopped there, 147 nHa high)";
    // Re-judged with the first iterate above (2026-12-10, lane B, pin 10): -106.3510376538 -> -106.3510376720 at the default beckeEps 1e-7
    // (the first iterate's +4.2e-9 from eps -> 0, carried to the fixed point; 8 iterations at 6 threads, as before).
    // Re-judged with the first iterate above (2026-12-11, lane A): -106.3510376720 -> -106.3510381810 (7 iterations, was 8).
    // Re-judged with the first iterate above (2026-12-18, lane A): -106.3510381810 -> -106.3510380592 (+1.22e-7, 7 iterations as before).
    // Re-judged with the first iterate above (2026-12-22, lane H): -106.3510380592 -> -106.3510380865 (-2.73e-8).
    EXPECT_NEAR(calc->Result()->Energy(), -106.3510380865, 1e-8) << "the fixed point on these grids";
    const auto mu=calc->LastIterateTerms().charge.siteMoments;
    ASSERT_EQ(mu.size(), 4u) << "one Becke basin per site (Ni, Ni, O, O)";
    EXPECT_NEAR(mu[0],  1.376, 0.01) << "AFM-II survives the restore";
    EXPECT_NEAR(mu[1], -1.376, 0.01);
}

// THE FIXED-D TWIN of the warm restore above (lane A 2026-11-29, doc/OpenWork.md §3 "Tier escapes"): the vendored state restored onto the
// same deck's grids and NOT iterated -- the restore's first iterate, in the SHORT tier.  Two November changes moved this deck's panel
// numbers and only the panel saw them: the k-fold collocation's D-aware screen on |P(R)| (3c973a2b8, +1.28 uHa) and the absolute pair
// routing (4cb017f0).  At this D each moves the energy, so the pin goes red here; the routing and screening routes beside it are pin 10's
// independent routes for the re-judge.
TEST(GPW_NiO, k222_Pol_Smear_Saved_FixedDHoldsItsAnchor_Long)   // ~15 min serial: 280 s of Becke Phi tables per Hamiltonian (OpenWork §4)
{
    const auto p=qchem::fixedD::MeasureDeck(qchem::panel::LoadDeck("NiO_k222_MagneticInsulator_WarmRestore.json"),
        // the deck restores WARM by design (its panel twin's claim): the producer ran the pilot (accuracy 1e-5, its sized rasters, ball
        // x4) before pairRoutingEps was recorded, under the D-aware collocation screen (the default until 2026-12-18); the deck states its
        // grids and no target.  Each stated, so any OTHER difference refuses.
        {"grids.beckeEps", "grids.cutoffFactor", "grids.raster", "gpw.accuracyEps", "gpw.pairRoutingEps", "gpw.relFieldSharp", "gpw.vlocRasterX", "policy.dAwareScreen"});
    // RE-JUDGED 2026-12-10 (lane B, pin 10; the default beckeEps 1e-6 -> 1e-7, user 2026-12-10 "Tight admission, beckeEps 1e-7", after
    // land46's tight P-set bound a3e0bf80e): at the vendored D, beckeEps -> 0 (1e-9, old and new admission agree to 3.6e-10; 1e-11 to
    // 2.6e-10) gives -106.3510376727; the default 1e-7 reads -106.3510376685 (+4.2e-9).  Was -106.3510376504 (the old admission at 1e-6);
    // the tight admission at 1e-6 read -106.3510378118 (-1.39e-7).  ~/Code/qchem6-runs/laneB-reladmit/judge/ (regenerated).
    // RE-JUDGED 2026-12-11 (lane A, pin 10; the static V_long route's quadrature floor on the absolute pair bound): -106.3510376685 ->
    // -106.3510381777 (-0.51 uHa).  At the vendored D, pairRoutingEps 1e-12 (which now also floors the static route) reads the new value
    // 0.27 nHa away (gpwprobe routing-audit).  A tight vlocEps is no judge on this deck: its stated V_long raster aliases the sharper
    // harmonic (v:1e-9 reads 42.6 uHa, max|dH| 0.53, the reference's own predicted alias 4.5e-4).  ~/Code/qchem6-runs/anchors/
    // lane-a-pairrouting/judge2/nio_audit{,2}.log.
    // RE-JUDGED 2026-12-18 (lane A, pin 10; the geometry-only collocation default, policy.dAwareScreen off, user "1. yes, build A"; the
    // vendored state's producer ran it ON, stated above until the periodic tier refreshes it):
    // -106.3510381777 -> -106.3510380559 (+1.22e-7), the D-aware box's truncation of rho[D]; the screening route (densityEps tightened, the
    // same D) now reads 3.6e-10 away.  ~/Code/qchem6-runs/anchors/lane-a-veefit/fixedD.log.
    // RE-JUDGED 2026-12-22 (lane H, pin 10; the l-aware pair routing, SpectralReach): -106.3510380559 -> -106.3510380832 (-2.73e-8).  The
    // fixed-D twin's routing route (every pair on the finest level, the same D) read 2.54e-8 from the default on main and 1.9e-9 now; the
    // finest route itself agrees between the two codes to 3e-11 (-106.35103808125 / -106.35103808128).  Cloud day-38 panel, 6 threads.
    EXPECT_NEAR(p.E1, -106.3510380832, 1e-8) << "the first iterate's energy at the vendored D";
    // [F,D] measured 3.0553e-5 (2026-11-29, serial): a WARM restore onto other grids, so F at the saved D is off its fixed point by that.
    // Gate 1e-3 relative: roundoff in F is ~1e-13, a rule change worth 1e-7 Ha moves [F,D] by ~1e-8 -- inside 3e-8, so the E1 pin is the sharper one.
    // Re-judged with E1 above (2026-12-10): 3.0553e-5 -> 3.050199e-5 at the default beckeEps 1e-7 (6 threads).
    // Re-judged with E1 above (2026-12-11): 3.050199e-5 -> 3.002620e-5.
    // Re-judged with E1 above (2026-12-18): 3.002620e-5 -> 3.007018e-5 (+4.4e-8, +0.15%).  NOT widened: the band pins the operator at
    // this D (a warm restore, so the state is no fixed point of any of these H's), and the collocation rule is an operator change of
    // exactly the size the line above predicts (~1e-8 per 1e-7 Ha).
    EXPECT_NEAR(p.FD1, 3.007018e-5, 1e-3*3.007018e-5) << "the first iterate's [F,D] at the vendored D";
    ASSERT_TRUE(p.routes);
    EXPECT_LT(std::fabs(p.routes->routingΔE), qchem::fixedD::RoutingDelivered(/*NiO AFM-II: 2 Ni + 2 O*/4)) << "the pair routing against every pair on the finest level";
}
