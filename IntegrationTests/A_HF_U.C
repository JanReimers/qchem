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
import qchem.Policy;                 // policy::Rows (the FDFloor row)
import qchem.Reporting;              // report::Run, CurrentRunReport
import qchem.SCFCap;                 // BoundedSCF (a run deliberately under its J/K floor)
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

// THE [F,D] ROUNDOFF FLOOR (OpenWork row 381, RULED 2026-12-20 option A; lane H).  On the radial atom's uncontracted High Gaussian pool,
// Kr and Xe HF floor their [F,D] near 2e-8 / 9e-8 (the double-precision roundoff of F' = V^T F V; long double floors 1e3 lower), so a
// minFD of 1e-11 is unreachable: before the ruling the run went to its cap.  Now the gate is max(MinFD, floor), the floor the calibrated
// rigorous bound (SCFAccelerators::FDFloor), so the run CONVERGES at the floor and files policy FDFloor (verdict warn) saying MinFD was
// unreachable.  The energy is the minFD 7e-10 run's to the floor's second-order scale (|dE| ~ [F,D]^2/gap, far below 1e-10).  (The
// minFDs here were 1e-8 and 1e-6 in the old worst-block measure; OpenWork row 386 divided them by the Kr/Xe ratio of the two, ~15.)
static void ConvergesAtTheFDFloor(int Z, const char* name, AtomType type)
{
    auto opts=[type](double minFD){ qchem::RunOptions o{.spin=SpinGroup::UnPolarized, .model=Model::HF, .atom={.type=type, .basisPool=High}};
                                o.scf.MinFD=minFD; return o; };
    qchem::report::Run run(std::string(name)+" FD floor");
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(Z, 0, opts(1e-11))).TakeValue();
    ASSERT_TRUE(calc->Converge()) << name << ": minFD 1e-11 sits under the roundoff floor; the run must stop AT the floor, not at its cap";
    const auto rows=qchem::policy::Rows(qchem::report::CurrentRunReport(), "FDFloor");
    ASSERT_FALSE(rows.empty()) << name << ": a stop the floor governed reports itself (policy FDFloor)";
    for (const auto& r : rows)
    {
        const double floor=r["detail"]["floor"].get<double>();
        printf("  %s: converged at the [F,D] floor %.3e (rigorous transform %.3e x eta %.1e; J/K bound %.3e, reported only)\n", name, floor,
               r["detail"]["rigorousTransform"].get<double>(), r["detail"]["etaTransform"].get<double>(),
               r["detail"]["rigorousContraction"].get<double>());
        EXPECT_TRUE(r["detail"]["contractionBounded"].get<bool>()) << "an ERI4 pool bounds its J/K contraction";
        EXPECT_EQ(r["verdict"].get<std::string>(), "warn");
        EXPECT_GT(floor, 1e-11) << "the floor governed, so it lies above the stated MinFD";
        EXPECT_LT(floor, 1e-6)  << "a floor this high is not roundoff: the bound or its calibration is broken";
    }
    auto ref=AtomCalculation::Prepare(AtomSetup::Resolve(Z, 0, opts(7e-10))).TakeValue();
    ASSERT_TRUE(ref->Converge());
    printf("  %s: E(floor) %.12f  E(minFD 7e-10) %.12f  diff %.2e\n", name, calc->Energy(), ref->Energy(), calc->Energy()-ref->Energy());
    EXPECT_NEAR(calc->Energy(), ref->Energy(), 1e-9*std::fabs(ref->Energy())) << "two stops near the floor, one fixed point";
    // On the Gaussian pool the transform's floor carries the floor and lies above the J/K estimate (Kr 9.7e-9 under 1.5e-8, Xe 3.2e-8 under
    // 4.0e-8), so neither stop is warned of its J/K roundoff: the trigger is the gate, not MinFD (lane H 2026-12-21).
    EXPECT_TRUE(qchem::policy::Rows(qchem::report::CurrentRunReport(), "FDFloorContraction").empty())
        << name << ": a J/K estimate under the governing transform floor is not warned";
}
TEST(SG_Kr, ConvergesAtTheFDFloorUnderAnUnreachableMinFD) {ConvergesAtTheFDFloor(36, "Kr Gaussian", AtomType::Gaussian);}
TEST(SG_Xe, ConvergesAtTheFDFloorUnderAnUnreachableMinFD) {ConvergesAtTheFDFloor(54, "Xe Gaussian", AtomType::Gaussian);}
// THE SLATER POOL: there the J/K CONTRACTION carries the floor (the transform's calibrated bound sits ~3x under it), and the J/K part is
// REPORTED AND WARNED, never in the gate (user ruling 2026-12-20, "(c) reported and warned, not deciding the stop.": one J/K scale spans 50x
// across basis families, OpenWork row 381's sibling).  So the claims are: under its J/K floor a run WARNS (policy FDFloorContraction,
// naming the likely floor and the fix) -- deliberately bounded, since it may cap; at a reachable MinFD it converges with no floor row.
static qchem::RunOptions SlaterHF(double minFD, size_t nMax)
{
    qchem::RunOptions o{.spin=SpinGroup::UnPolarized, .model=Model::HF, .atom={.type=AtomType::Slater, .basisPool=High}};
    o.scf.MinFD=minFD; o.scf.NMaxIter=nMax; return o;
}
static void WarnsOfItsJKFloor(int Z, const char* name)
{
    qchem::report::Run run(std::string(name)+" J/K floor warning");
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(Z, 0, SlaterHF(1e-11, 40))).TakeValue();
    { qchem::BoundedSCF bounded("minFD 1e-11 lies under the Slater pool's J/K-carried floor (~1e-8): the run may cap; the claim is the warning");
      (void)calc->Converge(); }
    const auto rows=qchem::policy::Rows(qchem::report::CurrentRunReport(), "FDFloorContraction");
    ASSERT_FALSE(rows.empty()) << name << ": a MinFD under the J/K contraction's indicative floor is warned (policy FDFloorContraction)";
    const double likely=rows.back()["detail"]["likelyFloor"].get<double>();
    printf("  %s: warned, the J/K roundoff may hold [F,D] near %.2e\n", name, likely);
    EXPECT_EQ(rows.back()["verdict"].get<std::string>(), "warn");
    EXPECT_GT(likely, 1e-11) << "the warning fires only for a floor above MinFD";
    EXPECT_LT(likely, 1e-5)  << "an indicative floor this high is not roundoff";
    EXPECT_NE(rows.back()["reason"].get<std::string>().find("To fix this, please state MinFD >="), std::string::npos);
}
TEST(SL_Kr, WarnsOfItsJKFloorUnderAnUnreachableMinFD) {WarnsOfItsJKFloor(36, "Kr Slater");}
TEST(SL_Xe, WarnsOfItsJKFloorUnderAnUnreachableMinFD) {WarnsOfItsJKFloor(54, "Xe Slater");}
TEST(SL_Xe, ConvergesWithNoFloorRowAtAReachableMinFD)
{
    qchem::report::Run run("Xe Slater reachable MinFD");
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(54, 0, SlaterHF(6e-8, 100))).TakeValue();
    ASSERT_TRUE(calc->Converge());
    const auto& rep=qchem::report::CurrentRunReport();
    EXPECT_TRUE(qchem::policy::Rows(rep, "FDFloorContraction").empty()) << "MinFD 6e-8 lies above the J/K indicative floor: no warning";
    EXPECT_TRUE(qchem::policy::Rows(rep, "FDFloor").empty())            << "MinFD 6e-8 lies above the transform floor: it governed nothing";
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

// THE ATOM'S MINIMUM CHECK (doc/MinimumCheckPlan.md M7): ON by default, as a molecule's.  The internal check covers each l block's rotations
// onto itself; an UnPolarized HF atom adds the external RHF -> UHF check; a four-component (DHF) state is a minimax and is not checked.
// λ values measured 2026-12-22 (lane A); Davidson's residual (<= 1e-4) gives λ to ~ r^2 / gap << 1e-6, the gate absorbs the SCF's own
// convergence.  Cost measured against the SCF: Ne HF 0.3x, Kr HF 0.07x, Xe HF 0.2x (54 Hessian applications), B 0.07x.
namespace
{
std::vector<qchem::report::json> AtomRows(const char* name) { return qchem::policy::Rows(qchem::report::CurrentRunReport(), name); }
}
TEST(SL_Ne, TheMinimumCheckFindsAMinimumAndRHFStable)
{
    qchem::report::Run run("Ne HF minimum check");
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(10, 0, {.spin=SpinGroup::UnPolarized, .model=Model::HF})).TakeValue();
    ASSERT_TRUE(calc->Converge());
    const auto in=AtomRows("MinimumCheck"), ex=AtomRows("MinimumCheckExternal");
    ASSERT_EQ(in.size(), 1u); ASSERT_EQ(ex.size(), 1u) << "HF exchange sees an imaginary δD: no by-construction row (M5 (b))";
    EXPECT_EQ(in[0]["detail"]["verdict"], "minimum");
    EXPECT_NEAR(in[0]["detail"]["lambdaMin"].get<double>(), 0.76062, 1e-4);
    EXPECT_NE(in[0]["reason"].get<std::string>().find("real -> complex rotations are not checked"), std::string::npos);
    EXPECT_NE(in[0]["reason"].get<std::string>().find("mix l"), std::string::npos) << "the scope names what a within-l check cannot see";
    EXPECT_EQ(ex[0]["verdict"], "choose");
    EXPECT_NEAR(ex[0]["detail"]["lambdaMin"].get<double>(), 0.67357, 1e-4);
}
TEST(SL_Ne, LDA_TheMinimumCheckFindsAMinimum)
{
    qchem::report::Run run("Ne LDA minimum check");
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(10, 0, {.spin=SpinGroup::UnPolarized, .model=Model::LDA})).TakeValue();
    ASSERT_TRUE(calc->Converge());
    const auto in=AtomRows("MinimumCheck"), ex=AtomRows("MinimumCheckExternal");
    ASSERT_EQ(in.size(), 1u); ASSERT_EQ(ex.size(), 2u) << "RHF -> UHF, then real -> complex";
    EXPECT_EQ(in[0]["detail"]["verdict"], "minimum");
    EXPECT_NEAR(in[0]["detail"]["lambdaMin"].get<double>(), 0.52370, 1e-4);
    // M5 (a): the UnPol XC term answers the spin-polarising rotations (f^{σσ'} at ζ = 0); SL_Ne.LDA_TheExternalCheck_eqPolarizedInternal
    // checks the root against the Polarized run's own internal check
    EXPECT_EQ(ex[0]["detail"]["verdict"], "minimum") << ex[0].dump();
    // M5 (b) R1: LDA sees no imaginary δD, so real -> complex is the gap diagonal, stable by construction at Ne's smallest gap (2p -> 3p)
    EXPECT_EQ(ex[1]["detail"]["verdict"], "stable by construction") << ex[1].dump();
    std::cout << "[R1] Ne LDA smallest gap " << ex[1]["detail"]["minGap"].get<double>() << " Ha" << std::endl;
    EXPECT_GT(ex[1]["detail"]["minGap"].get<double>(), 0.0);
}
// B 2p^1, Polarized HF: the held open shell.  Which p orbital holds the electron is a choice among m (a lower symmetry), so within its l
// blocks the state is a MINIMUM (each block fills aufbau, and the kernel does not beat the 2p -> 3p gap); the row says rotations that mix l
// are not checked.
TEST(SL_B, Pol_TheHeldPartialFillIsAMinimumWithinItsBlocks)
{
    qchem::report::Run run("B HF minimum check");
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(5, 0, {.spin=SpinGroup::Polarized, .model=Model::HF})).TakeValue();
    ASSERT_TRUE(calc->Converge());
    const auto in=AtomRows("MinimumCheck");
    ASSERT_EQ(in.size(), 1u);
    EXPECT_EQ(in[0]["detail"]["verdict"], "minimum");
    EXPECT_NEAR(in[0]["detail"]["lambdaMin"].get<double>(), 0.22664, 1e-4);
    EXPECT_TRUE(AtomRows("MinimumCheckExternal").empty()) << "a Polarized run's internal check holds the spin rotations";
}
// THE TWIN ROUTE for an UnPol XC term's spin-polarising response (M5 (a), lane A 2026-12-22): the Polarized run of the same closed shell holds the
// spin-polarising rotations among its own (internal) ones, and its lowest root is the triplet one, so the UnPolarized run's EXTERNAL lambda_min must
// equal the Polarized run's INTERNAL lambda_min.  Both Davidsons stop at residual <= 1e-4, so each root is good to ~r^2/gap ~ 1e-8; measured 2.8e-8
// apart, gated at 1e-6.
TEST(SL_Ne, LDA_TheExternalCheck_eqPolarizedInternal)
{
    double external=0.0, internal=0.0;
    {
        qchem::report::Run run("Ne LDA UnPol");
        auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(10, 0, {.spin=SpinGroup::UnPolarized, .model=Model::LDA})).TakeValue();
        ASSERT_TRUE(calc->Converge());
        const auto ex=AtomRows("MinimumCheckExternal");
        ASSERT_GE(ex.size(), 1u);
        external=ex[0]["detail"]["lambdaMin"].get<double>();
    }
    {
        qchem::report::Run run("Ne LDA Pol");
        auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(10, 0, {.spin=SpinGroup::Polarized, .model=Model::LDA})).TakeValue();
        ASSERT_TRUE(calc->Converge());
        const auto in=AtomRows("MinimumCheck");
        ASSERT_EQ(in.size(), 1u);
        internal=in[0]["detail"]["lambdaMin"].get<double>();
    }
    std::cout << "[M5a] Ne LDA external (UnPol) " << std::setprecision(10) << external << "  internal (Pol) " << internal << std::endl;
    EXPECT_NEAR(external, internal, 1e-6);
}
