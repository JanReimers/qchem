// File A_HF_U.C  Atom Hartree-Fock tests for Unpolarized (closed shell) atoms (facade-driven).
//
// Migrated off the QchemTester/TestAtom scaffold onto qchem::AtomCalculation (OpenWork E).
//
// ONE parameterized fixture for the whole file: the case (basis family, accuracy, Z, tolerance) is the
// TEST PARAMETER, so each (basis,accuracy) variant is just another INSTANTIATE_TEST_SUITE_P -- the prefix
// (e.g. Slater_Medium) is the group name and there are no empty per-variant fixture classes.  A Z-list is a
// plain braced list fed through Cases()/ValuesIn(), so sweeping many elements is one line.  Per-group tuned
// SCFParams live in one HFParams() switch; the assertion tolerance stays visible at each case.
#include "gtest/gtest.h"
#include <string>
#include <vector>
import qchem.AtomCalculation;        // AtomCalculation, AtomType, BasisSetAccuracy, Model, SpinGroup
import qchem.SCFIterator;            // SCFParams
import qchem.PeriodicTable;          // RelativeHFError
import qchem.Tests.AtomHarness;      // UnPolHFCase, UnPolHFCases, UnPolHFParams, UnPolHFCaseName
// Named using-declarations, not `using namespace qchem`: the fixture is `Atom` (the test grammar's all-default axis point), which the
// directive would make ambiguous with qchem::Atom (the one-atom structure).
using qchem::AtomCalculation; using qchem::AtomSetup; using qchem::AtomType; using qchem::BasisSetAccuracy; using qchem::SCFParams;
using qchem::SpinGroup; using qchem::Model; using qchem::RelativeHFError;
using enum BasisSetAccuracy;         // High, Medium, Low
using namespace qchem::tests;

// THE TEST GRAMMAR (CLAUDE.md, the parameterized atom form <Basis>[_<Tier>]/<Axes or Atom>.<Claim>/<Element>, user 2026-12-15): the
// fixture names the axis point (HF unpolarized, every axis the atom default, so `Atom`), the instance prefix the basis and pool tier.
// The fixture stays HERE, not in qchem.Tests.AtomHarness with the other fixtures: exported from there it would be ambiguous with
// qchem::Atom in every harness user that says `using namespace qchem` and names the structure (A_PP's KB oracle does).
class Atom : public ::testing::TestWithParam<UnPolHFCase> {};
TEST_P(Atom, MatchesSaito)
{
    const UnPolHFCase c = GetParam();
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(c.Z, 0, {.spin=SpinGroup::UnPolarized, .model=Model::HF, .scf=UnPolHFParams(c), .atom={.type=c.type, .basisPool=c.acc}})).TakeValue(); (void)calc->Converge();
    const double e = RelativeHFError(calc->Energy(), c.Z);
    EXPECT_LT(e, c.tol);
    if (c.lowerBound) EXPECT_GT(e, -1e-4);
    EXPECT_TRUE(calc->IsConverged());
}

// A CLOSED-SHELL CATION ON THE FACADE'S DEFAULTS (moved from the GUI suite, user ruling 2026-11-26: "if these are important pins not
// covered in the library integration tests, they can be moved").  No ITMain gate held a radial HF cation's energy; the GUI's
// "a cation runs" checked Li+ to 1 mHa.  Li+ 1s^2, UnPolarized HF, every other option the facade's default (what a user gets, and
// what the GUI's radial atom runs).  Independent route (pin 10): the Clementi-Roetti HF limit -7.2364152 Ha.  Measured 2026-11-26
// -7.2364150850, 1.2e-7 Ha above it: a variational basis lands ABOVE the limit, so the gate is one-sided at the eps scale.
TEST(SL_Li_q1, LandsJustAboveTheHFLimit)
{
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(3, 1, {.spin=SpinGroup::UnPolarized, .model=Model::HF})).TakeValue();
    ASSERT_TRUE(calc->Converge());
    const double dE=calc->Energy()-(-7.2364152);      // Clementi-Roetti Li+ HF limit
    printf("Li+ HF (facade defaults) E = %.10f, E - E_HF(limit) = %+.2e Ha\n", calc->Energy(), dE);
    EXPECT_GT(dE, -1e-7) << "below the HF limit: the variational bound is broken (the limit is quoted to 1e-7)";
    EXPECT_LT(dE,  1e-6) << "further above the HF limit than the default basis's measured incompleteness (1.2e-7)";
}

#ifdef DEBUG
#define LOW
#else
#define MEDIUM
#define LOW
#endif

#ifdef HIGH
INSTANTIATE_TEST_SUITE_P(BS_High, Atom, ::testing::ValuesIn(UnPolHFCases(AtomType::BSpline6, High,1e-9,true,{2,88})), UnPolHFCaseName);
INSTANTIATE_TEST_SUITE_P(BSR_High, Atom, ::testing::ValuesIn(UnPolHFCases(AtomType::BSpliner6,High,1e-9,true,{2,88})), UnPolHFCaseName);
INSTANTIATE_TEST_SUITE_P(SG_High, Atom, ::testing::ValuesIn(UnPolHFCases(AtomType::Gaussian, High,2e-6,false,{2,36})), UnPolHFCaseName);
INSTANTIATE_TEST_SUITE_P(SL_High, Atom, ::testing::ValuesIn(UnPolHFCases(AtomType::Slater,   High,1e-6,false,{2,88})), UnPolHFCaseName);
#endif

#ifdef MEDIUM
// Slater/Medium is the cheap, robust grade.  Regular runs spot-check light/mid/heavy; uncomment the
// UnpolarizedZs line for the full periodic sweep (fun, but ~10 s).
INSTANTIATE_TEST_SUITE_P(SL_Medium, Atom, ::testing::ValuesIn(UnPolHFCases(AtomType::Slater,   Medium,20e-6,false,{2,18,88})), UnPolHFCaseName);
// INSTANTIATE_TEST_SUITE_P(SL_sweep, Atom, ::testing::ValuesIn(UnPolHFCases(AtomType::Slater,   Medium,20e-6,false,UnpolarizedZs)), UnPolHFCaseName);
INSTANTIATE_TEST_SUITE_P(SG_Medium, Atom, ::testing::ValuesIn(UnPolHFCases(AtomType::Gaussian, Medium,2e-4,false,{2,4})), UnPolHFCaseName);
INSTANTIATE_TEST_SUITE_P(BS_Medium, Atom, ::testing::ValuesIn(UnPolHFCases(AtomType::BSpline6, Medium,1e-6,true,{2,4})), UnPolHFCaseName);
INSTANTIATE_TEST_SUITE_P(BSR_Medium, Atom, ::testing::ValuesIn(UnPolHFCases(AtomType::BSpliner6,Medium,1e-6,true,{2,4})), UnPolHFCaseName);
#endif

#ifdef LOW
INSTANTIATE_TEST_SUITE_P(BS_Low, Atom, ::testing::ValuesIn(UnPolHFCases(AtomType::BSpline6, Low,40e-6,true,{2,4})), UnPolHFCaseName);
#ifdef DEBUG
INSTANTIATE_TEST_SUITE_P(SL_Low, Atom, ::testing::ValuesIn(UnPolHFCases(AtomType::Slater, Low,0.01,false,{2,4,10})), UnPolHFCaseName);
#else
INSTANTIATE_TEST_SUITE_P(SL_Low, Atom, ::testing::ValuesIn(UnPolHFCases(AtomType::Slater, Low,0.01,false,{2,88})), UnPolHFCaseName);
#endif
#endif
