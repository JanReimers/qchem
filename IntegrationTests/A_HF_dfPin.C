// File A_HF_dfPin.C  Tight self-pinned REGRESSION anchors for open-shell d/f atoms, across the three
// non-relativistic atomic basis families: BSpline6, Gaussian (SG) and Slater (SL).
//
// DESIGN.  These pin the code's OWN converged energy (a "did E move" self-anchor, like the molecular M_*
// tests) at a tight 1e-8, so ANY drift in the ERI / SCF path trips them -- DECOUPLED from physical accuracy.
// That decoupling is the whole point: we run at Accuracy=Low (cheap, small basis), yet the tight pin still
// catches code changes.  So the always-on regression tier is fast, and the expensive Accuracy=High runs are
// opt-in physical validation under #ifdef HIGH (the A_HF_U/A_HF_P idiom).
//
//   Low  (default) : E == pinned self-value to 1e-8   -- fast drift guard, NOT an accuracy claim
//   High (#ifdef)  : |rel err vs Saito| < tol          -- expensive correctness validation, opt-in
//
// Elements: Sc(21) 3d^1 (single unpaired d), Eu(63) 4f^7 (half-filled f, max spin), U(92) 5f^3 6d^1.
#include "gtest/gtest.h"
#include <string>
#include <vector>
#include <iostream>
import qchem.AtomCalculation;        // AtomCalculation, AtomType, BasisSetAccuracy, Model, SpinGroup
import qchem.SCFIterator;            // SCFParams
import qchem.PeriodicTable;          // RelativeHFError (Saito oracle)
import qchem.Tests.AtomHarness;      // PinCase, SelfPin, VsSaito
using namespace qchem;
using enum BasisSetAccuracy;         // High, Medium, Low
using namespace qchem::tests;

// --- Low tier (always on): tight self-pins on the code's own converged Accuracy=Low energies -----------
// Values harvested on this build; atol 1e-8 (HF is deterministic, so a converged Low run reproduces
// bit-stably -- the crude basis makes these physically inaccurate, but that is irrelevant to a drift guard).
// U(92) on Slater is OMITTED: the Slater-Low basis is too crude to converge Z=92 (IsConverged() fails); the
// BSpline/SG anchors cover U.  Physical validation vs Saito is the opt-in Accuracy=High job (see note below).
// NAMED AS PLAIN <Basis>_<Element> TESTS (the test grammar, lane G 2026-12-15): their axis point is the same as A_HF_P's `Pol` fixture,
// and gtest keys a parameterized fixture by NAME across ITMain, so a second case list at one point is written out, one test per case.
TEST(BS_Sc, Pol_Anchor) { SelfPin({AtomType::BSpline6, Low, 21,   -759.732835713717, 1e-8}); }
TEST(SG_Sc, Pol_Anchor) { SelfPin({AtomType::Gaussian, Low, 21,   -759.488546501283, 1e-8}); }
TEST(SL_Sc, Pol_Anchor) { SelfPin({AtomType::Slater,   Low, 21,   -758.357843165290, 1e-8}); }
TEST(BS_Eu, Pol_Anchor) { SelfPin({AtomType::BSpline6, Low, 63, -10423.363067460416, 1e-8}); }
TEST(SG_Eu, Pol_Anchor) { SelfPin({AtomType::Gaussian, Low, 63, -10422.598808202592, 1e-8}); }
TEST(SL_Eu, Pol_Anchor) { SelfPin({AtomType::Slater,   Low, 63, -10391.314921936011, 1e-8}); }
TEST(BS_U,  Pol_Anchor) { SelfPin({AtomType::BSpline6, Low, 92, -25663.352928188484, 1e-8}); }
TEST(SG_U,  Pol_Anchor) { SelfPin({AtomType::Gaussian, Low, 92, -25661.494406485683, 1e-8}); }
TEST(SL_U,  Pol_Anchor) { SelfPin({AtomType::Slater  , Low, 92, -25465.307086748297, 1e-8}); }

// Opt-in physical validation (expensive): build with -DHIGH to re-run these elements at Accuracy=High and
// bound the error vs the Saito near-HF-limit table (the A_HF_U/A_HF_P idiom).  Kept OFF by default so the
// always-on tier stays fast; the tight Low self-pins above are what guard against code drift day to day.
#ifdef HIGH
TEST(BS_Sc, Pol_MatchesSaito) { VsSaito({AtomType::BSpline6, High, 21, 0.0, 5e-6}); }
TEST(BS_Eu, Pol_MatchesSaito) { VsSaito({AtomType::BSpline6, High, 63, 0.0, 5e-6}); }
TEST(BS_U,  Pol_MatchesSaito) { VsSaito({AtomType::BSpline6, High, 92, 0.0, 5e-6}); }
#endif
