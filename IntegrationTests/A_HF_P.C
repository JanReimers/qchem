// File A_HF_P.C  Atom Hartree-Fock tests for Polarized (open shell) atoms (facade-driven).
//
// Migrated off the QchemTester/TestAtom scaffold onto qchem::AtomCalculation (OpenWork E).  ONE
// parameterized fixture: the case (basis family, accuracy, Z, tolerance, SCF knobs) is the test parameter,
// so each variant is just another INSTANTIATE_TEST_SUITE_P (prefix = group name) -- no empty fixture
// classes.  The per-group SCF knobs ride at the call site (visible, and factored across the Z-list by
// Cases()); they don't key cleanly on (type,accuracy) here, so they are data, not a switch.
#include "gtest/gtest.h"
#include <string>
#include <vector>
import qchem.AtomCalculation;        // AtomCalculation, AtomType, BasisSetAccuracy, Model, SpinGroup
import qchem.SCFIterator;            // SCFParams
import qchem.PeriodicTable;          // RelativeHFError
import qchem.Tests.AtomHarness;      // PolHFCase, PolHFParams, PolHFCases, PolHFCaseName, the `Pol` fixture
using namespace qchem;
using enum BasisSetAccuracy;         // High, Medium, Low
using namespace qchem::tests;

TEST_P(Pol, MatchesSaito)
{
    const PolHFCase c = GetParam();
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(c.Z, 0, {.spin=SpinGroup::Polarized, .model=Model::HF, .scf=PolHFParams(c), .atom={.type=c.type, .basisPool=c.acc}})).TakeValue(); (void)calc->Converge();
    EXPECT_LT(RelativeHFError(calc->Energy(), c.Z), c.tol);
    EXPECT_TRUE(calc->IsConverged());
}

#ifdef DEBUG
#define LOW
#else
// #define HIGH
#define MEDIUM
#define LOW
#endif

#ifdef HIGH
INSTANTIATE_TEST_SUITE_P(SG_High, Pol, ::testing::ValuesIn(PolHFCases(AtomType::Gaussian, High,2.5e-6,{50,1e-5,1e-7,1e-5,1e-6},   {5,21,92})), PolHFCaseName);
INSTANTIATE_TEST_SUITE_P(SL_High, Pol, ::testing::ValuesIn(PolHFCases(AtomType::Slater,   High,2.5e-6,{32,1e-5,1e-7,1e-6,1e-6},   {5,21,92})), PolHFCaseName);
INSTANTIATE_TEST_SUITE_P(BS_High, Pol, ::testing::ValuesIn(PolHFCases(AtomType::BSpline6, High,2.5e-6,{50,1e-7,1e-7,2.5e-12,1e-7},{5,21})),    PolHFCaseName);
INSTANTIATE_TEST_SUITE_P(BSR_High, Pol, ::testing::ValuesIn(PolHFCases(AtomType::BSpliner6,High,2.5e-6,{50,1e-7,1e-6,5e-12,1e-7},  {5,21})),    PolHFCaseName);
#endif

#ifdef MEDIUM
INSTANTIATE_TEST_SUITE_P(SG_Medium, Pol, ::testing::ValuesIn(PolHFCases(AtomType::Gaussian, Medium,60e-6,{50,1e-5,1e-7,5e-2,1e-6}, {3,5})),   PolHFCaseName);
INSTANTIATE_TEST_SUITE_P(SL_Medium, Pol, ::testing::ValuesIn(PolHFCases(AtomType::Slater,   Medium,20e-6,{22,1e-4,1e-5,5e-4,1e-6}, {3,5,21})), PolHFCaseName);
INSTANTIATE_TEST_SUITE_P(BS_Medium, Pol, ::testing::ValuesIn(PolHFCases(AtomType::BSpline6, Medium,20e-6,{40,1e-7,1e-7,2.5e-7,1e-7},{3,5})),   PolHFCaseName);
INSTANTIATE_TEST_SUITE_P(BSR_Medium, Pol, ::testing::ValuesIn(PolHFCases(AtomType::BSpliner6,Medium,20e-6,{40,1e-7,1e-7,2.5e-7,1e-7},{3,5})),   PolHFCaseName);
#endif

#ifdef LOW
// "Low" grade: a faster (fewer-iter) Slater/Medium-accuracy spot check across a wide Z span.  Z=1 is the
// fully-polarized ONE-electron atom (nUp=1, nDown=0): the empty-minority-channel anchor (V3.1 class --
// UHF H is exact, E=-0.5, so any regression there is structural, not numerical).
#ifdef DEBUG
INSTANTIATE_TEST_SUITE_P(SL_Low, Pol, ::testing::ValuesIn(PolHFCases(AtomType::Slater, Medium,12e-6,{14,1e-4,1e-4,1.1e-4,1e-5}, {1,3,5,21})),    PolHFCaseName);
#else
INSTANTIATE_TEST_SUITE_P(SL_Low, Pol, ::testing::ValuesIn(PolHFCases(AtomType::Slater, Medium,12e-6,{14,1e-4,1e-4,1.1e-4,1e-5}, {1,3,5,21,92})), PolHFCaseName);
#endif
#endif
