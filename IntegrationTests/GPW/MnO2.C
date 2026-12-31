// File: IntegrationTests/GPW/MnO2.C  beta-MnO2 A1AFM -- the CONVERGENCE PANEL's regime-2'' cases (doc/SCFRobustnessPlan.md §4).
//
// U on the O p_z (plane-normal, slot Gamma2) direction softens A1AFM toward the ferrimagnetic state 11.7 mHa below it at U = 0
// (OpenWork §3, QE agrees), so the small-U leg is where the density mixers fail: Kerker+Pulay overshoots the U = 1 eV basin and
// plain Kerker limit-cycles at U = 2 eV (OpenWork §3 "Kerker+Pulay overshoots β-MnO₂'s U = 1 eV basin").  Each case is a
// vendored deck in decks/panel/ run COLD from IonicSAD, with its cap at the target budget: a red case fails fast.
// Full tier (_Panel_Long): ~20 s/iteration at 8 threads.
#include "gtest/gtest.h"
#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <nlohmann/json.hpp>

import qchem.Tests.Panel;   // panel::LoadDeck / panel::Run (decks/panel/, under an IterationBudget)
import qchem.Tests.FixedD;  // fixedD::Measure: the energy at a vendored D and its independent routes, no SCF (tier escapes)
import qchem.SCFParams;     // SCFParams::MinFD: the stage gate the ball-raster fixed-D gate judges stationarity against
import qchem.SolidCalculation;  // deck::PrepareAs<SolidCalculation>: the grid audit is the cell's

namespace {
// The control-basis U = 1 eV state, plain Kerker 0.1 warm from U = 0.5 (`~/Code/qchem6-runs/MnO2/uscan/control_U1a.log`, r018,
// 2026-10-29): the fixed point both U = 1 cases must land on.
// RE-JUDGED 2026-11-28 (lane A, doc/Pins.md pin 10; OpenWork §3 "Six SCF-panel anchors moved by grid landings that ran no panel"): lane A's
// absolute pair routing (4cb017f0) moved it -93.36627498 -> -93.36595056 (+324.4 uHa).  Independent routes, the same cold deck: routing eps
// 1e-12 and EVERY pair on the finest level (pairRoutingEps 1e-300, no routing at all) both give -93.365950560, 4 nHa from the panel's
// -93.3659505637.  So the old value carried the RELATIVE pair rule's lean tail on the control basis's diffuse pairs.
// ~/Code/qchem6-runs/MnO2/lanea_pin10_routing/u1_{e12,fin}.log.
constexpr double kE_U1=-93.36595056;
}

// RED: Kerker+Pulay (history 8, alpha 0.45) from the seed reaches -93.3663 at drho 4.5e-4 and then runs away
// (E UP 0.1 Ha, repeatedly; `uscan/prefix_restartbug/control_U1a.pulay8.log`).  Target: U = 0 / 4.62 eV converge in 16-24.
// KNOWN RED (root CMakeLists QCHEM_NIGHTLY, user ruling 2026-11-29 "Yes, specific asserts and move to nightly"): the gate below is the
// claim as stated, never loosened, and this case asserts that it still FAILS AS KNOWN: the SCF ends at its cap of 40 RUN AWAY, its
// last iterate ~137 mHa above the basin (~83 before 2026-12-11) with drho/N ~4.5e-2.  Measured on main 662b1164 / 7cc66bd3 / 9acca3c3 (panel, 4 threads),
// identical: drho/N 4.51e-2, [F,D] 1.12e-3, E -93.283088641.  Converged, or failing any other way, is red.
TEST(GPW_MnO2, Γ_U_Shub_Pol_Smear_Kerker_Pulay_Converges_Panel_Long)
{
    qchem::ExpectedCapHits red("OpenWork §3 \"Kerker+Pulay overshoots β-MnO₂'s U = 1 eV basin\": the SCF runs away and ends at its cap");
    const auto o=qchem::panel::Run(qchem::panel::LoadDeck("MnO2_U1_KerkerPulay.json"), 40,
                                   "beta-MnO2 U(O p_z) = 1 eV, Kerker+Pulay, cold (regime 2''; OpenWork §3 overshoot row)");
    // THE GATE, as stated: converged, in the U = 1 eV A1AFM basin.
    const bool gate=o.run.converged && o.run.energy && std::fabs(*o.run.energy-kE_U1)<=1e-4;
    EXPECT_FALSE(gate) << "FIXED: Kerker+Pulay converges into the basin -- take this case off QCHEM_NIGHTLY, restore the plain gate and close the row";
    ASSERT_EQ(red.Hits().size(), 1u) << "known: the ONE SCF ends at its cap (" << o.run.summary << ")";
    const qchem::SCFCapHit& h=red.Hits()[0];
    EXPECT_EQ(h.nMaxIter, 40u)                     << "known: the cap is the budget, 40";
    // RE-BANDED 2026-12-11 (controller ruling, lane A): 0.083 -> 0.137 Ha.  The static V_long route's quadrature floor (fee5338df) moved
    // this endpoint to E - basin 0.137427 (drho/N 5.93e-2, [F,D] 8.70e-3; serial; ~/Code/qchem6-runs/sweeps/LastTest.long.lane-a-
    // pairrouting.log).  The endpoint is a RUNAWAY's last iterate, not physics: the band moves with any change to the field it sees,
    // so a move of this band is re-measured, never judged against a route.
    EXPECT_NEAR(h.energy-kE_U1, 0.137, 0.03)       << "known: run away, ~137 mHa ABOVE the basin";
    EXPECT_NEAR(h.dRhoPerElectron, 4.5e-2, 2e-2)   << "known: drho/N ~4.5e-2, ~1500x its gate 3e-5";
    std::cout << "[known red] GPW_MnO2.Γ_U_Shub_Pol_Smear_Kerker_Pulay_Converges_Panel_Long: cap " << h.nMaxIter << ", E - basin "
              << h.energy-kE_U1 << ", drho/N " << h.dRhoPerElectron << ", [F,D] " << h.fd.value() << std::endl;
}

// Plain Kerker alpha 0.1 held the U = 1 eV basin WARM; this is the COLD start (143 measured, 2026-10-29 panel baseline; the +U pseudo-atom solves are setup, not counted).
TEST(GPW_MnO2, Γ_U_Shub_Pol_Smear_Kerker_Converges_Panel_Long)
{
    const auto o=qchem::panel::Run(qchem::panel::LoadDeck("MnO2_U1_Kerker.json"), 179,
                                   "beta-MnO2 U(O p_z) = 1 eV, plain Kerker 0.1, cold (regime 2''; 143 measured, 2026-10-29 panel baseline)");
    ASSERT_TRUE(o.run.converged) << o.run.summary;
    ASSERT_TRUE(o.run.energy);
    EXPECT_NEAR(*o.run.energy, kE_U1, 1e-4) << "the U = 1 eV A1AFM basin";
}

// RED: plain Kerker 0.1 at U = 2 eV limit-cycles (E -93.336 ... -93.352, cell moment 3.35-3.44, 300 iterations, warm;
// `uscan/control_U2a.log`); the p5f3_Od basis converged there in 78.  No fixed point is banked on this basis: convergence only.
// KNOWN RED (root CMakeLists QCHEM_NIGHTLY, user ruling 2026-11-29 "Yes, specific asserts and move to nightly"): the SCF ends at its cap
// of 80 inside the limit cycle's energy window, drho/N ~1.7e-3.  Measured on main 662b1164 / 7cc66bd3 / 9acca3c3 (panel, 4 threads),
// identical: drho/N 1.69e-3, [F,D] 3.89e-4, E -93.352046482.  Converged, or failing any other way, is red.
TEST(GPW_MnO2, Γ_U_Shub_Pol_Smear_Kerker_ConvergesAtU2eV_Panel_Long)
{
    qchem::ExpectedCapHits red("OpenWork §3 \"Kerker+Pulay overshoots β-MnO₂'s U = 1 eV basin\" (U = 2 eV control): plain Kerker limit-cycles to its cap");
    const auto o=qchem::panel::Run(qchem::panel::LoadDeck("MnO2_U2_Kerker.json"), 80,
                                   "beta-MnO2 U(O p_z) = 2 eV, plain Kerker 0.1, cold (regime 2''; OpenWork §3 overshoot row)");
    const bool gate=o.run.converged;   // THE GATE, as stated: convergence only
    EXPECT_FALSE(gate) << "FIXED: plain Kerker converges at U = 2 eV -- take this case off QCHEM_NIGHTLY, restore the plain gate and close the row";
    ASSERT_EQ(red.Hits().size(), 1u) << "known: the ONE SCF ends at its cap (" << o.run.summary << ")";
    const qchem::SCFCapHit& h=red.Hits()[0];
    EXPECT_EQ(h.nMaxIter, 80u)                     << "known: the cap is the budget, 80";
    EXPECT_NEAR(h.energy, -93.344, 0.012)          << "known: inside the limit cycle's window, -93.336 ... -93.352";
    EXPECT_NEAR(h.dRhoPerElectron, 1.7e-3, 1e-3)   << "known: drho/N ~1.7e-3, ~60x its gate 3e-5";
    std::cout << "[known red] GPW_MnO2.Γ_U_Shub_Pol_Smear_Kerker_ConvergesAtU2eV_Panel_Long: cap " << h.nMaxIter << ", E "
              << std::setprecision(10) << h.energy << std::setprecision(3) << ", drho/N " << h.dRhoPerElectron << ", [F,D] " << h.fd.value() << std::endl;
}

// THE COLD OWNER of the vendored r015 state (controller ruling 2026-12-11, lane A: the static V_long floor moved the fixed point 28.7 uHa,
// so the old state was no longer one and its exact resume opened off it).  The exact-resume deck below, run COLD (no restartFrom, the
// IonicSAD seed) to max|dD| 1e-8, writes the state; refresh decks/states/MnO2_beta_A1AFM_r015_U0.h5 only by the cp it prints, after a
// pin-10 re-judge of the anchor.  Periodic tier (QCHEM_PERIODIC), twins: the exact resume below and its fixed-D gate.
namespace { const char* kMnO2R015State="MnO2_beta_A1AFM_r015_U0"; }
TEST(GPW_MnO2, Γ_U_Shub_Pol_Smear_Kerker_Pulay_Anchor_Long)
{
    nlohmann::json deck=qchem::panel::LoadDeck("MnO2_U0_ExactResume.json");
    const std::string written=qchem::panel::RefreshPath(kMnO2R015State);
    deck["state"]={{"save",written}};
    deck["schedule"][0]["scf"]["NMaxIter"]=100;
    deck["schedule"][0]["scf"]["minDeltaRhoPerElectron"]=1e-8;   // the state is a fixed point to well inside its twins' gates
    const auto o=qchem::panel::Run(deck, 36, "beta-MnO2 U = 0 control basis, the r015 state's cold owner (30 measured, 2026-12-11)");
    ASSERT_TRUE(o.run.converged) << o.run.summary;
    ASSERT_TRUE(o.run.energy);
    // Banked 2026-12-11 (lane A, serial, 30 iterations): -93.3833577546, the exact resume's new fixed point to 2e-12.  Pin 10: the tight
    // route (vlocEps + pairRoutingEps 1e-12) on the same deck reads -93.3833576, 0.15 uHa away; the old state's -93.3833863 was 28.7 uHa
    // off it (the relative static floor's lean V_long).  ~/Code/qchem6-runs/anchors/lane-a-pairrouting/{ba/mno2_r015.*,judge2/r015_cold.log}.
    // RE-JUDGED 2026-12-18 (lane A, pin 10; the geometry-only collocation default, policy.dAwareScreen off, user "1. yes, build A";
    // controller OK 2026-12-18 after the panel sweep):
    // -93.3833577546 -> -93.3833576481 (+1.07e-7, 30 iterations), the D-aware box's truncation of rho[D]; the fixed-D twin below moved
    // +1.10e-7, and its screening route (densityEps tightened, the same D) reads -8.7e-10 away.  The vendored state keeps its screen-on
    // producer until the periodic tier's explicit cp refreshes it.  ~/Code/qchem6-runs/sweeps/LastTest.panel.lane-a-veefit.log.
    EXPECT_NEAR(*o.run.energy, -93.3833576481, 1e-7) << "the cold r015 anchor";
    qchem::panel::PrintRefresh(kMnO2R015State, written);
}

// PANEL case 19 (regime 4, EXACT RESUME): the control-basis U = 0 state r015, vendored (decks/states/), resumed on its own recipe.  Iteration 1 must
// open AT the saved state and the resume must not wander: before D5 (2026-10-29, the carried D was not the working density) iteration 1 opened
// 4 mHa off and the resume took 23 iterations; fixed: 4.
// ⚠ WHAT IT CLAIMS SINCE 2026-12-18: the restore is WARM, not exact (the state was saved with policy.dAwareScreen on, now off).  The name still
// holds as a claim: a warm restore of the same spins on density mixing starts AS an exact resume does (policy RestoredStart, user
// ruling 2026-12-28, "Yes, build it").  Until then it took an undamped step off the saved state, and with the returned-state gate it walked
// away and never converged (land178; doc/Records/ReturnedStateGate.md §6).  The deck's stated pulayStart 5 is kept, with a warning (ruling
// 2026-11-19); row 1 converges before it can matter.
TEST(GPW_MnO2, Γ_U_Shub_Pol_Smear_Kerker_Pulay_Saved_eqExactResume_Panel_Long)
{
    const auto o=qchem::panel::Run(qchem::panel::LoadDeck("MnO2_U0_ExactResume.json"), 5,
                                   "beta-MnO2 U = 0 exact resume of the vendored r015 state (regime 4; 4 measured, 2026-10-29)");
    ASSERT_TRUE(o.run.converged) << o.run.summary;
    ASSERT_TRUE(o.run.energy);
    // RE-JUDGED 2026-11-28 (lane A, pin 10): the absolute pair routing (4cb017f0) moved the fixed point -93.3837082 -> -93.3833863 (+321.9 uHa).
    // Routes: pairRoutingEps 1e-12 and every pair on the finest level (1e-300) both give -93.383386292, 3 nHa from -93.383386295.  The vendored
    // r015 state needs no refresh: iteration 1 opens at -93.383386039, 0.26 uHa from the new fixed point (the claim), 5 iterations.
    // ~/Code/qchem6-runs/MnO2/lanea_pin10_routing/u0_{def,e12,fin}.log.
    // RE-BANKED 2026-12-11 (lane A, controller ruling: the vendored r015 REFRESHED from its new cold owner, Γ_U_..._Kerker_Pulay_Anchor_Long):
    // the static V_long floor moved the fixed point -93.3833863 -> -93.3833577546 (+28.6 uHa; the tight route -93.3833576, 0.15 uHa), so the old
    // state no longer was one -- resumed on the new code it opened 28.5 uHa off and took 6.  On the refreshed state: 1 iteration, the state's E.
    EXPECT_NEAR(*o.run.energy, -93.3833577546, 1e-6) << "an exact resume lands on the state it resumed";
}

// THE FIXED-D TWIN of the exact resume above (lane A 2026-11-29, doc/OpenWork.md §3 "Tier escapes"): the vendored r015 state restored on the
// same deck and NOT iterated, so its claim costs one setup in the SHORT tier.  The routing change 4cb017f0 moved this deck's panel anchor
// +321.9 uHa and only the panel saw it; at this D it moves the energy by the same amount, so the pin goes red here, and the routing route
// beside it says whether the new number is the right one (pin 10's instrument, in the same test).
TEST(GPW_MnO2, Γ_U_Shub_Pol_Smear_Saved_FixedDHoldsItsAnchor_Long)   // ~5 min serial: setup 90 s + three Becke-mesh builds (OpenWork §4)
{
    // The state is its cold owner's (refreshed 2026-12-11 at the default beckeEps 1e-7), produced under the D-aware collocation screen
    // (the default until 2026-12-18): stated, so the restore names it; otherwise exact.
    const auto p=qchem::fixedD::MeasureDeck(qchem::panel::LoadDeck("MnO2_U0_ExactResume.json"), {"policy.dAwareScreen"});
    // RE-JUDGED 2026-12-10 (lane B, pin 10; the default beckeEps 1e-6 -> 1e-7, user 2026-12-10 "Tight admission, beckeEps 1e-7", after
    // land46's tight P-set bound a3e0bf80e): at the vendored D, beckeEps -> 0 (1e-9, old and new admission agree to 3.3e-10) gives
    // -93.3833860042; the default 1e-7 reads -93.3833860431 (-3.9e-8).  Was -93.383386039 (the old admission at 1e-6); the tight admission
    // at 1e-6 read -93.3833865327 (-5.28e-7).  ~/Code/qchem6-runs/laneB-reladmit/judge/ (regenerated).
    // RE-BANKED 2026-12-11 (lane A, the refreshed state; controller ruling): E1 -93.3833577546, the producer's own E.  Pin 10 at this D
    // (gpwprobe routing-audit): pairRoutingEps 1e-12 alone 6.0e-11 away (max|dH| 5.1e-11); vlocEps + pairRoutingEps 1e-12 1.51e-7, the
    // deck's no-target vlocEps (1e-5).  On the OLD state the new code read -93.3833572629 (+28.8 uHa against -93.3833860431), the tight
    // route 0.15 uHa from it.  ~/Code/qchem6-runs/anchors/lane-a-pairrouting/judge2/r015{new_audit,_audit,new_twins}.log.
    // RE-JUDGED 2026-12-18 (lane A, pin 10; the geometry-only collocation default, policy.dAwareScreen off, user "1. yes, build A"; the
    // vendored state's producer ran it ON, stated above until the periodic tier refreshes it):
    // -93.3833577546 -> -93.3833576450 (+1.10e-7): the D-aware box's truncation of rho[D]; the screening route (densityEps tightened, the
    // same D) now reads -8.7e-10 away.  ~/Code/qchem6-runs/anchors/lane-a-veefit/fixedD.log.
    EXPECT_NEAR(p.E1, -93.3833576450, 1e-8) << "the first iterate's energy at the vendored D";
    // [F,D] measured 2.1257e-8 (2026-11-29, serial).  Gate 1e-3 relative = 2e-11 absolute: roundoff in F's elements is ~1e-13 (O(1) entries,
    // summation order over ~1e4 terms), while a rule change worth 1e-7 Ha moves F, and so [F,D], by ~1e-8 -- three decades apart.
    // Re-measured 2026-12-06 (lane A, an exact resume's row 1 measured at D_out, OpenWork [G7]): 6.7031e-4, where the accelerator's read of
    // F[D_in] against the restored orbitals gave 2.1257e-8.  JUDGED BY MEASUREMENT (lane B review, controller), not absorbed
    // (~/Code/qchem6-runs/MnO2/lanea_seedrow/{A,B}.log): this deck converges on Delta-rho, and re-converged from r015 on today's code it ends
    // at [F,D] 9.2e-6, Delta-rho 7.5e-6 -- a loosely converged state.  Resumed EXACTLY, that fresh state's row 1 reads Delta-rho 2.9e-4 (the
    // 40x first-step amplification the restore itself announces: no Pulay history is saved) and [F,D] at D_out 2.3e-3, then lands on its
    // saved E to 2e-9 Ha in 5 iterations.  So the old 2e-8 was the own-eigenbasis artifact (a smeared restore re-diagonalises F[D_in], so the
    // orbitals ARE its eigenvectors; it sat far below the producer's own 9.2e-6), and 6.7e-4 is the honest stationarity of the output.  At
    // this size the 1e-3 band is 6.7e-7: E1 above is the sharp detector.
    // Re-judged with E1 above (2026-12-10): 6.703099e-4 -> 6.701074e-4 at the default beckeEps 1e-7 (both admissions read 6.70e-4 at 1e-9;
    // the tight one at 1e-6 read 6.666e-4, -0.55%).
    // Re-banked with E1 above (2026-12-11): 1.028517e-6 at the refreshed state, converged to max|dD| 1e-8 (the old, loosely converged one
    // read 6.70e-4; at the new code 9.10e-4).  The 1e-3 band is 1e-9: roundoff in F (~1e-13) is four decades inside it.
    // MOVED 2026-12-12 (lane A; controller, land70's periodic tier escape): main read 1.003143e-6 here (-2.5%, outside the band).  The pin was
    // measured on a branch binary that predated 88fcd5e87 (the Becke partition once per stabilizer orbit, weights moved by ~0.3 beckeEps,
    // merged with land67 after the pin).  At this D, FD1 on the default partition is that partition's screen, not the operator: stated
    // beckeEps (warm restore, same D) 1e-7 -> 3.527e-7, 1e-9 -> 4.831e-7, 1e-11 -> 4.867e-7, so the default sits 27% from its limit while E1
    // moves 4e-8.  A 1e-3 band at the default pinned the screen's noise; FD1 is gated at the limit in the short twin below instead.
    // ~/Code/qchem6-runs/anchors/lane-a-fd1/judge{2,3}.log.
    ASSERT_TRUE(p.routes);
    EXPECT_LT(std::fabs(p.routes->routingΔE), qchem::fixedD::RoutingDelivered(/*beta-MnO2: 2 Mn + 4 O*/6)) << "the pair routing against every pair on the finest level";
}

// THE SHORT TWIN AT THE PARTITION'S LIMIT (lane A 2026-12-12, doc/OpenWork.md §3A "r015 FD1": land70's periodic tier escape).  The gate above
// restores EXACT on the default Becke partition, where the first iterate's [F,D] (~1e-6 for a state converged to max|dD| 1e-8) is 27% the
// partition screen's: a screen change (88fcd5e87) moved it 2.5% and only the periodic tier saw it.  Here the deck STATES beckeEps 1e-9 (the
// same mesh recipe the default picks, Becke nR 40 L 29), a WARM restore of the same D, so E1 and FD1 measure the operators at that D: the
// partition sits 3.6e-9 (FD1 0.7%) from 1e-11, so a screen change no longer moves the pin and an operator change does.  No routes (the gate
// above carries them), so one setup: ~90 s serial.  A move is re-judged by pin 10 (beckeEps 1e-11 at the same D), never refreshed.
TEST(GPW_MnO2, Γ_U_Shub_Pol_Smear_Saved_FixedDHoldsItsAnchorAtTheBeckeLimit)
{
    auto deck=qchem::panel::LoadDeck("MnO2_U0_ExactResume.json");
    deck["mesh"]={{"cellKind","Becke"},{"nRadial",40},{"angularDegree",29},{"beckeEps",1e-9}};
    const auto p=qchem::fixedD::MeasureDeck(deck, {"grids.beckeEps","grids.mesh","policy.dAwareScreen"}, /*withRoutes*/false);
    // Measured 2026-12-12 (lane A, serial): E1 -93.3833577154, FD1 4.831113e-7.  Pin 10, the same D at beckeEps 1e-11: E1 -93.3833577159
    // (5e-10), FD1 4.866810e-7 (+0.7%).  E1 against the exact default restore above (-93.3833577590): +4.4e-8, the default screen's.
    // ~/Code/qchem6-runs/anchors/lane-a-fd1/judge2.log.
    // RE-JUDGED 2026-12-18 (lane A, pin 10; the geometry-only collocation default, policy.dAwareScreen off, user "1. yes, build A"; the
    // vendored state's producer ran it ON, stated above until the periodic tier refreshes it):
    // E1 -93.3833577154 -> -93.3833576012 (+1.14e-7), the D-aware box's truncation of rho[D] (the screening route at the same D now reads
    // -8.7e-10 away); FD1 4.831113e-7 -> 1.776566e-6.  FD1 pins the OPERATOR at this D, not "the state is this H's fixed point": the state
    // was converged under the D-aware F, and the geometry-only F differs from it by ~1e-6 in [F,D] -- the operator change it exists to see.
    // ~/Code/qchem6-runs/anchors/lane-a-veefit/fixedD.log.
    EXPECT_NEAR(p.E1, -93.3833576012, 1e-8) << "the first iterate's energy at the vendored D, partition at its limit";
    // Band 1e-3 relative = 1.8e-9: roundoff in F (~1e-13) is four decades inside it, the beckeEps 1e-9 -> 1e-11 step (3.6e-9) outside it.
    // RE-JUDGED 2026-12-22 (lane H, pin 10; the l-aware pair routing): FD1 1.776566e-6 -> 1.597971e-6 (-10%), E1 unmoved (2e-10).  The same
    // D's routing route (every pair on the finest level, its default-mesh twin above) read max|dH| 1.23e-7 on main, 7.4e-10 now: the
    // operator moved by main's routing error, toward the finest route.  Cloud day-38 short.
    EXPECT_NEAR(p.FD1, 1.597971e-6, 1e-3*1.597971e-6) << "the first iterate's [F,D] at the vendored D, partition at its limit";
}

// THE BALL-RASTER FIXED-D GATE (lane B 2026-11-30, doc/OpenWork.md §3 "the Becke route's density-raster miss"; a TIER ESCAPE: only the panel's
// dense-d anchor saw it).  The eps-1e-6 Becke pilot settled the dense-d run on the ball's own rasters (x 0) and landed 84 uHa above six
// independent eps-1e-6 routes that agree to 1.4 uHa, while its audit read |dE| 1.5e-7 at its own D.  Restored at the RIGHT D (the vendored
// state of one of those routes), the ball's rasters give the energy to 1 uHa but the matrix 1.3 Ha (Hartree) / 0.55 Ha (V_long) wrong on the
// tightest Mn d (alpha 36, |D| 1e-7): [dH, D] ~1e-3 in the orthonormal frame, which the SCF exploits (a linear mixer from the right D falls
// 112 mHa below the minimum in 5 iterations; Pulay stops in a false stationary point 84 uHa high).  THE CLAIM: the pilot's own verdict
// (SolidCalculation::JudgeRasterTerm, on its own audit, GridAudit at x + 8) at that D demands a finer raster for those terms -- so a piloted run
// cannot settle there.  On main 64e866857 the verdict read |dE| alone and said "meets": this gate was red.  ~2 min: one setup, one reference.
TEST(GPW_MnO2, Γ_Becke_U_Shub_Pol_Smear_Saved_PilotSeesTheBallRasterMissAtFixedD)
{
    qchem::deck::RunSpec spec;
    qchem::deck::FromJson(qchem::panel::LoadDeck("MnO2_dD_BallRasters_FixedD.json"), spec);
    const auto c=qchem::deck::PrepareAs<qchem::SolidCalculation>(spec);
    auto R=c->GridAudit();
    ASSERT_TRUE(R) << "the audit reference was refused on resources";
    constexpr double eps=1e-5, nAtoms=6;                 // doc/Pins.md pin 31: an energy run holds each raster term to eps x atoms
    const std::optional<double> minFD=qchem::SCFParams{}.MinFD;   // the stage's [F,D] gate (the deck leaves it at its default)
    size_t judged=0;
    for (const auto& t : R.Value().terms)
    {
        const bool rasterTerm = t.label=="Ven_PP_Long" || t.entries=="Eee";
        if (!rasterTerm) continue;
        ++judged;
        const auto v=qchem::SolidCalculation::JudgeRasterTerm(t, t.x, eps*nAtoms, /*onH*/false, minFD, /*xConditioning*/0.0);
        EXPECT_GT(v.need, 0.0) << t.label << ": the pilot must demand a finer raster at the right D ([dH,D]_occ " << t.fdΔOcc << ", worst block " << t.fdΔ << ", dE " << t.ΔE << ")";
        EXPECT_TRUE(v.unstationary) << t.label << ": the demand is the STATIONARITY condition's (the energy meets: dE " << t.ΔE << ")";
    }
    ASSERT_GT(judged, 0u) << "the audit listed no raster term (V_long, Hartree) to judge";
}

// THE SHORT TIER'S BECKE-PARTITION PIN (lane B 2026-12-10, doc/OpenWork.md §3 "Tier escapes": the land46 partition gather).  The tight
// P-set bound (a3e0bf80e) moved every fixed-D anchor on a periodic BECKE mesh by 1e-7 .. 5e-7, and no short gate went red: the short twin of the
// NiO / MnO2 fixed-D gates (GPW_MnO.k222_Uni_..._FixedDHoldsItsAnchor) is a UNIFORM mesh, and the short Becke anchors gate at 1e-2 or on an
// identity between two routes on one mesh.  This is the gate above's deck (the vendored dense-d state on the default Becke mesh), restored
// and NOT iterated: its first iterate's E and [F,D] are a pure function of the partition, the rasters and the operators at that D.  A move is
// re-judged by pin 10 (beckeEps -> 0 at the same D is the partition's own independent route), never refreshed.  ~2 min: one setup.
TEST(GPW_MnO2, Γ_Becke_U_Shub_Pol_Smear_Saved_FixedDHoldsItsAnchor)
{
    // The deck restores WARM by design (the gate above's claim): the state is one of the six eps-1e-6 routes (Becke nR 80 L41, its own
    // rasters), restored onto the ball's rasters and the default mesh, and produced under the D-aware collocation screen (the default
    // until 2026-12-18).  Each stated, so any OTHER difference refuses.
    const auto p=qchem::fixedD::MeasureDeck(qchem::panel::LoadDeck("MnO2_dD_BallRasters_FixedD.json"),
        {"gpw.rasterX", "gpw.vlocRasterX", "gpw.xcRasterX", "grids.beckeEps", "grids.mesh", "grids.raster", "policy.dAwareScreen"}, /*withRoutes*/false);
    // Measured 2026-12-10 (lane B) at the default beckeEps 1e-7: E1 -93.4359568206, [F,D] 2.160819e-3.  Judged (pin 10) against the same D
    // at beckeEps 1e-9: -93.4359562600 (both admissions agree to 1.9e-8), so -5.6e-7, inside the deck's eps x atoms = 6e-6.  At 1e-6 the
    // tight admission read -93.4359401976 (+1.6e-5, 3x outside it): the case that set the default.  A warm restore: F at the saved D is far
    // from its fixed point on these grids, so [F,D] is large and E1 is the sharp detector.  Gate 1e-3 relative on [F,D]: roundoff in F is ~1e-13.
    // RE-JUDGED 2026-12-11 (lane S, one partition per stabilizer orbit): E1 -93.4359568206 -> -93.4359569486 (-1.28e-7).  The screen's
    // per-point weights broke the site symmetry by ~0.3 beckeEps (BeckeMeshUT's per-orbit gate); copying the orbit representative's weight
    // makes them exactly invariant and moves them by that much.  Pin 10: at beckeEps 1e-9 the same D now reads -93.4359562606 (lane B's
    // -93.4359562600 above: 6e-10), so the limit did not move, and the default sits 6.9e-7 from it (was 5.6e-7), inside eps x atoms = 6e-6.
    // RE-JUDGED 2026-12-11 (lane A, pin 10; the static V_long route's quadrature floor on the absolute pair bound): E1 -93.4359568206 ->
    // -93.4359748826 (-18.1 uHa), [F,D] 2.160819e-3 -> 2.157351e-3.  The independent route (vlocEps + pairRoutingEps 1e-12, the same D, old
    // and new code agree to 3e-10) reads -93.4359589966: the old value was 2.2 uHa off, the new one 15.9 uHa.  A LOSS, and this deck's: it
    // states x-0 rasters (the ball's minimum raster) and vlocEps 1e-7, and the absolute floor lifts V_long pairs onto the 18 Ha level, whose
    // x-0 raster aliases them -- vlocEps 1e-12 alone takes it to 0.68 uHa, pairRoutingEps 1e-12 alone leaves 18 uHa.  The deck's stated
    // raster choice, accepted by the controller 2026-12-11.  ~/Code/qchem6-runs/anchors/lane-a-pairrouting/ba/mno2_dD.*.
    // MERGED 2026-12-12 (land66 + lane A): the two moves ADD, -93.4359569486 - 18.06 uHa = -93.4359750103 ([F,D] 2.157327e-3);
    // the tight route (vlocEps + pairRoutingEps 1e-12, the same D) now reads -93.4359591242 (lane S's -1.28e-7 on -93.4359589966), so the
    // default sits 15.9 uHa from it as before: the deck's stated x-0 raster.  ~/Code/qchem6-runs/anchors/lane-a-pairrouting/merge67/dD.tight.log.
    // RE-JUDGED 2026-12-18 (lane A, pin 10; the geometry-only collocation default, policy.dAwareScreen off, user "1. yes, build A"; the
    // vendored state's producer ran it ON, stated above until the periodic tier refreshes it):
    // -93.4359750103 -> -93.4359609323 (+14.08 uHa), [F,D] 2.157327e-3 -> 2.159859e-3.  Cross-checked by the tight route at the same D
    // (vlocEps + pairRoutingEps 1e-12): D-aware -93.4359591242 (the value above, reproduced), geometry-only -93.4359450672, so the screen
    // moved the default and the tight route by the same +14.1 uHa and the 15.9 uHa between them (the deck's stated x-0 raster) is
    // unchanged.  The 14 uHa was the D-aware box's truncation on these coarse ball rasters; densityEps 1e-13 moves the tight route a further
    // 0.9 uHa (-93.4359441638).  ~/Code/qchem6-runs/anchors/lane-a-veefit/{fixedD.log,dD.tight_*}.
    // RE-JUDGED 2026-12-22 (lane H, pin 10; the l-aware pair routing, SpectralReach): -93.4359609323 -> -93.4359630737 (-2.14 uHa), [F,D]
    // 2.159859e-3 -> 2.159443e-3.  At the same D: pairRoutingEps 1e-12 alone reads -93.4359630772 (the routing error 2.15 uHa -> 3.6 nHa),
    // vlocEps 1e-12 alone -93.4359450544, both -93.4359450670 (lane A's -93.4359450672 on the old code).  So the 18.0 uHa to the tight route
    // is all the deck's stated x-0 V_long raster; main's 15.9 uHa was that minus the old routing error.  ~/Code/qchem6-runs/anchors/
    // lane-h-lroute/MnO2_dD_BallRasters_FixedD.{def,pr,vl,tight}.log.
    // RE-JUDGED 2026-12-28 (lane A, pin 10; a warm restore on density mixing starts AT the saved state, policy RestoredStart, user "Yes, build
    // it"): -93.4359630737 -> -93.4415226722.  NO OPERATOR MOVED: [F,D] is read at the same density before and after (F[D_saved]'s fill, D0) and
    // holds its pin.  A row's E is E_KS of its OUTPUT density, and that was D0's own undamped step, 5.6 mHa up on these coarse rasters; now it is
    // D0.  The routes at the new density, each against the default: pairRoutingEps 1e-12 5.4e-10, vlocEps 1e-12 +1.22 uHa, both +1.22 uHa (they
    // were 3.6 nHa and 18.0 uHa one step further out).  The producer's converged E is -93.4407483 (0.77 mHa away, was 4.8).
    // ~/Code/qchem6-runs/anchors/lane-a-warmstart/{def,pr,vl,tight}.log.
    EXPECT_NEAR(p.E1, -93.4415226722, 1e-8) << "the first iterate's energy, one step from the vendored D";
    EXPECT_NEAR(p.FD1, 2.159443e-3, 1e-3*2.159443e-3) << "the first iterate's [F,D] at the vendored D";
}

// The DENSE-d basis (lane H's p5f3_dD, Mn d midpoints 0.56 ... 24.66, vendored): S's smallest eigenvalue is 6.75e-7, and the orthonormal frame
// amplifies a raster alias by up to 1/lambda_min.  On main 0fab43d6 both decks below DIVERGED from iteration 1 (+4.2e4 / +845 Ha) and ran 300
// iterations to +4.7e3 Ha (OpenWork_History5 "Dense Mn d midpoints").  Measured 2026-11-01 (lane A), first iterate vs raster x: 8 -> +41888,
// 11 -> -80.75302, 13 / 16 -> -80.75311.  A periodic first iterate above +1 Ha per electron is refused, not iterated (here +1102 / +22).
// RE-MEASURED 2026-11-24 (lane A, the absolute pair routing ecut >= 2 p ln(1/eps)): x 8 no longer aliases (first iterate -80.75, converges in
// 25), so the refusal case states x 4, where the first iterate is still +2080.3 Ha (54.74 per electron; x 2 the same).

// A matrix outside its rigorous range is refused AT SETUP, before iteration 1 (the quotient range audit v2): end to end on dense-d.
// RE-STATED 2026-12-23 (lane H, OpenWork §3A, the land150 tier escape; was ..._RefusesAnAliasedVlongAtSetup_Long): the l-aware pair routing
// (SpectralReach) seats V_long's high-l pairs finer at ANY stated tolerance, so V_long no longer leaves its range on this deck (pairRoutingEps
// 1e-2, 1e-1, 3e-1, x 2: -1.84 Ha in [-25.99, 25.99]) and at the old 1e-2 the run converged in 25.  At pairRoutingEps 1e-1 the FITTED HARTREE
// does: R +109.2 Ha in [-5.47, 5.47] at lambda 7.04e-7 (excess 1.89e-6 > eta 1e-7), refused at the seed audit.  What the old gate also
// claimed -- a STATED raster refused naming its key, and the ladder's stall -- is the setup ladder's rule, now judged by the unit tests
// QuotientLadder.* (UTCalculation) on the measured sequences.  ~/Code/qchem6-runs/anchors/lane-h-overtrig/long/X4_p1e-1.log.
// History: 2026-11-27 (lane H) V_long at x 4 +167.7 Ha; 2026-12-11 (lane A) vlocEps 1e-3 + pairRoutingEps 1e-2, +131.5 Ha.
TEST(GPW_MnO2, Γ_U_Shub_Pol_Smear_Kerker_Pulay_RefusesAnOutOfRangeHartreeAtSetup_Long)
{
    const auto o=qchem::panel::Run(qchem::panel::LoadDeck("MnO2_dD_StatedX4.json"), 0,
                                   "beta-MnO2 dense-d at a stated x 4, pairRoutingEps 1e-1: refused at setup by the quotient range audit");
    EXPECT_FALSE(o.run.converged);
    EXPECT_EQ(o.iterations, 0u) << "refused BEFORE iteration 1";
    const std::string& why=o.run.summary;
    EXPECT_NE(why.find("QuotientRange"), std::string::npos) << "a term outside its range must be refused at setup: " << why;
    EXPECT_NE(why.find("Vee_Fit"), std::string::npos) << "the refusal names the fitted Hartree: " << why;
    EXPECT_NE(why.find("To fix this, please"), std::string::npos) << why;
}

// A STATED raster JUDGED ON FAILURE (policy ConditioningVerdict; user ruling 2026-12-17, "(A) on failure"): the same stated x 4 with the
// setup audit's allowance opened (solid.quotientAllowance 1e3, so the run reaches iteration 1) has its first iterate refused, and the
// refusal is the verdict's, naming lambda_min and the keys to state.  Measured lane S 2026-12-17 (+2.3e4 Ha; the alias pair at x + 5 / x + 10,
// 1.35e3 / 1.23e3 Ha on the near-null direction, lambda 7.0e-7; ~/Code/qchem6-runs/MnO2/lane-s-verdict/dD_statedx4_q.log).
// RE-MEASURED 2026-12-23 (lane H, the land150 tier escape): at the deck's old pairRoutingEps 1e-2 the l-aware routing no longer aliases
// (it converged in 25); at the deck's 1e-1 the first iterate is +21863 Ha and the verdict refuses it naming rasterX >= 14.
// ~/Code/qchem6-runs/anchors/lane-h-overtrig/long/X4_p1e-1_open.log.
TEST(GPW_MnO2, Γ_U_Shub_Pol_Smear_Kerker_Pulay_StatedRasterIsJudgedOnFailure_Long)
{
    auto deck=qchem::panel::LoadDeck("MnO2_dD_StatedX4.json");
    deck["solid"]["quotientAllowance"]=1e3;
    const auto o=qchem::panel::Run(deck, 2, "beta-MnO2 dense-d at a stated x 4, setup audit opened: the first iterate's refusal is the conditioning verdict's");
    EXPECT_FALSE(o.run.converged);
    const std::string& why=o.run.summary;
    EXPECT_NE(why.find("ConditioningVerdict"), std::string::npos) << why;
    EXPECT_NE(why.find("near-null"), std::string::npos) << why;
    EXPECT_NE(why.find("solid.tolerances.rasterX >="), std::string::npos) << "names the key: " << why;
    EXPECT_NE(why.find("1e-6"), std::string::npos) << "cites the [basis trim] floor: " << why;
}

// THE SETUP LADDER (quotient range audit v2, user ruling 2026-11-27 "Yes, at setup") and its stall have no end-to-end case since land150
// (lane H 2026-12-23): at the default accuracy the run's own rasters keep every term inside on dense-d even at pairRoutingEps 1e-1 / 3e-2 with
// vlocEps 1e-3 (the old ..._LadderStopsWhenARungStopsHelping_Long deck, MnO2_dD_LooseVlocEps.json, now runs).  The rule is judged by the
// unit tests QuotientLadder.* (UTCalculation) on the measured rungs (2.9e-5 -> 6.1e-7 -> 5.9e-7; 6.26e-7 -> 6.33e-7).

// At the DEFAULT accuracy the first stage starts on the ball's own rasters (x 4: Etot +845 Ha), is refused, and the pilot restarts ONCE on
// rasters whose alias does not exceed lambda_min(S) (x 14.2, 90^3).  With the density ball judged (2026-11-03) the pilot doubles the ball once
// (cf 2 -> 4, Eee 3.3e-4 OVER 6e-5) and re-converges: 47 measured = 25 + 22 re-convergence (was 25 with 0); E moves +334 uHa (ball).
// RE-JUDGED 2026-11-25 (doc/Pins.md pin 10; lane B, D-BECKE-ENERGY-AUDIT fallout): the energy run's pilot now climbs the Becke XC mesh
// (40,L29) -> (80,L35) and E moves +858.5 uHa, -93.4416050775 -> -93.4407465622.  Two independent routes, same deck, same rasters (x 14.17):
//   - Becke STATED at (40,L29): -93.44160394, 1.1 uHa from the old anchor, and the pilot names its XC term OVER the 6e-5 target (NOT SETTLED).
//     So the old anchor was the entry mesh's quadrature error, not the state.
//   - the UNIFORM XC route (xc.mesh Uniform): -93.44073782, SETTLED, 8.7 uHa from the climbed Becke value.
// The routes agree well inside the target; the climbed value is re-banked.  Decks and logs: ~/Code/qchem6-runs/MnO2/laneB_pin10/.
// RE-JUDGED 2026-11-28 (lane A, pin 10): lane B's two routes above ran before the absolute pair routing (4cb017f0) reached them; on it the
// state reads -93.4406998826 (+46.7 uHa).  Independent routes, same deck, same pilot: pairRoutingEps 1e-12 gives -93.440699887 and EVERY pair
// on the finest level (1e-300) -93.440699886, 4-5 nHa away, 43 iterations each.  ~/Code/qchem6-runs/MnO2/lanea_pin10_routing/dd_{e12,fin}.log.
// RE-JUDGED 2026-11-29 (lane B, pin 10; selector A): the unstated mesh now takes the UNIFORM XC route first and settles there, -93.4407464331
// (+3 rounds, x(XC L0) 14.44).  The 2026-11-28 Becke value above is NOT the state: it carries a density-raster error its pilot does not see.
// Independent routes on eps-1e-6 grids agree to 1.4 uHa: uniform -93.4407498718 (cutoffFactor 4, x 8.52/8.07/33.1), Becke (80, GL41) with
// cutoffFactor 4 -93.4407486183, that Becke mesh on the uniform rasters -93.4407485200 (cutoffFactor 2: -93.4407483044, V_long raster at the
// ball's own: the same), the uniform grids at cutoffFactor 2 -93.4407496500.  Becke at eps 1e-6 on the ball's own DENSITY raster (x 4.008)
// reads -93.4406648729 (84 uHa high) while its Hartree audit there reports 1.5e-7: OpenWork §3 "the Becke route's density-raster miss".
// So the uniform eps-1e-5 value is 3.4 uHa from the reference and is banked.  Decks and logs: ~/Code/qchem6-runs/MnO2/laneB_selA_pin10/.
// RE-JUDGED 2026-11-30 (lane B, pin 10; the stationarity condition, 40d127d8c): -93.4407464331 -> -93.4407550223 (-8.6 uHa, cloud panel of
// lane-b-rastermiss).  The old value sat on the ball's own density and V_long rasters, where the audit read [dH,D] 1.7e-1 / 7.1e-2 with |dE|
// under target, i.e. the miss of OpenWork §3 "The density-raster miss"; it landed 3.4 uHa from the reference by cancellation.  The pilot now
// raises both to x 14.17 (ln(1/lambda_min)) in ONE re-convergence (2 rounds, was 3) and every term reads [dH,D] <= 3.6e-3.  The new value is
// 5.2-6.7 uHa below the six eps-1e-6 routes above (-93.4407483 .. -93.4407499), the size of the pilot's own residuals at eps 1e-5 (XC on L0
// 4.7e-6), inside eps.  Re-banked.  Log: ~/Code/qchem6-runs/cloud/20261130-223645/land-b-rastermiss/LastTest.panel.log.
TEST(GPW_MnO2, Γ_U_Shub_Pol_Smear_Kerker_Pulay_ConvergesThroughARefusedFirstIterate_Panel_Long)
{
    // BUDGET RE-JUDGED 2026-12-17 (lane S, with the conditioning verdict): the budget counts the production SCF, 27 iterations on land81
    // and on the verdict alike (the "47 measured" of 2026-11-03 is stale), so 59 -> 34 (x 1.25, the panel's margin).
    // The pilot's re-convergences are AuditSCF, never budgeted: 23 on land81, 44 with the verdict's extra round (its ball doubling), so ~71
    // in all; they get their own bound below, so a pilot that starts climbing round after round goes red here.
    const auto deck=qchem::panel::LoadDeck("MnO2_dD_Default.json");
    const auto o=qchem::panel::Run(deck, 34,
                                   "beta-MnO2 dense-d, default accuracy: refused on the ball rasters, restarted on conditioned ones, the verdict's ball doubling (27 measured + 44 audit, 2026-12-17)");
    ASSERT_TRUE(o.run.converged) << o.run.summary;
    ASSERT_TRUE(o.run.energy);
    // RE-JUDGED 2026-12-22 (lane H, the l-aware pair routing): the per-pair PairRoutingNearNull check SWITCHES this deck (7.09e-6 -> 1.1e-9;
    // the old plan comparison kept it), and the pilot runs a fourth round: 64 re-convergences, ending at -93.4407712704, 0.5 uHa from the
    // grid-limit anchor below (main's three rounds ended 40.6 uHa above it).  The bound follows the measurement, x 1.25.  Cloud day-38 panel.
    EXPECT_LE(o.audit, 80u) << "the pilot's re-convergences (64 measured 2026-12-22 with the per-pair switch, 44 with the verdict; x 1.25)";
    // RE-JUDGED 2026-12-11 (lane A, pin 10; the static V_long route's quadrature floor on the absolute pair bound): -93.4407550223 ->
    // -93.4407407263 (+14.3 uHa).  That value was this deck at land81's grids, x 14.17, not the grid limit.
    // RE-JUDGED 2026-12-17 (lane S, pin 10; user ruling "2. (a)"): the ANCHOR is the grid limit, -93.4407708.  Warm from the vendored
    // MnO2_beta_A1AFM_dD_U0 state on stated grids (accuracy 0, Uniform mesh): x 17 cutoffFactor 4 -93.4407708117 at eps 1e-12 and at the
    // default eps (16 nHa), x 20 cf 4 -93.4407708, x 17 cf 2 -93.4407727; every run lands in the same state (gap 6.43e-2, Mn d-down N
    // 0.7621 / 4.2830, m_site -3.4165).  The default run sits ~30 uHa above it: land81's grids -93.4407407 (+30.1), the verdict's grids
    // -93.4407389 (+1.8 more), the derived pairRoutingEps / imageTailEps of f74edfa58 -93.4407315 (+7.4 more, the panel's value to 5 nHa).
    // ~/Code/qchem6-runs/MnO2/lane-s-verdict/{judge_x17,judge_x20,j_x17_defeps,j_x17_cf2,j_land81grids,j_verdictgrids,j_verdictgrids_eps}.log.
    // THE GATE is what the run promises, eps x atoms (pin 31: 1e-5 Ha/atom x 6 = 6e-5), not an absolute 1e-5 tighter than its own target.
    const double target=qchem::panel::EnergyTarget(deck);
    EXPECT_NEAR(*o.run.energy, -93.4407708, target) << "the dense-d A1AFM U = 0 state at the grid limit (re-judged 2026-12-17, x 17-20 cf 2-4 agree to 2 uHa; the run's own target eps x atoms = " << target << " Ha)";
}
