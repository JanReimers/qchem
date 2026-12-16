// File A_DFT.C  Atom DFT (Slater-Xalpha + parameter-free LSDA) total-energy tests: LSDA vs NIST, Slater-Xalpha vs PySCF.
//
// Migrated off the QchemTester scaffold (OpenWork E).  TWO parameterized fixtures, each driven by a
// case-struct so there are no empty per-variant classes:
//   A_DFT_atom -- a single atom in its own exponent-pool basis (Slater-Xα or LSDA), via AtomCalculation.
//   A_PG_DFT   -- the same atom in the MOLECULAR dzvp basis, via MoleculeCalculation (cross-checks the molecular
//                 basis on atoms).
// The oracle bound is |relative error| -- it was the scaffold's SIGNED error until 2026-10-31, which let every Xalpha atom pass 0.005-12 %
// BELOW an oracle of the wrong functional (see XalphaReference).  File-local helpers are anon-namespaced (per-file vocabulary, internal
// linkage -> no ODR clash with sibling TUs).
#include "gtest/gtest.h"
#include <optional>   // std::nullopt: an OFF SCF gate
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>
import qchem.MoleculeCalculation;            // MoleculeCalculation (A_PG: molecular basis on an atom)
import qchem.AtomCalculation;        // AtomCalculation, AtomType, Model, SpinGroup (atomic exponent-pool DFT)
import qchem.SCFIterator;            // SCFParams
import qchem.Hamiltonian.Factory;    // Hamiltonian::CoulombFit (the heavy-atom routes)
import qchem.Structure;              // Molecule, Atom
import qchem.Types;                  // Vector3D
import qchem.PeriodicTable;          // thePeriodicTable(): Slater alpha + NIST DFT oracle; RelativeError, RelativeDFTError
import qchem.ChargeDensity.Seed;     // SeedStrategy
import qchem.Reporting;              // report::Run, CurrentRunReport (the pilot warm start's policy row)
import qchem.SCFAccelerator.Factory; // SCFAccelerators::Type (the Rn GDM cold start)
using namespace qchem;

namespace {

// Shared atom-DFT SCF params.  The run CONVERGES and the test asserts it: gated on the worst irrep's [F,D] and Δρ per electron,
// both 1e-6 and Z-INDEPENDENT (2026-10-31, controller ruling): the Z-scaled gates (Δρ/e Z*1e-3, [F,D] Z*1e-4) stopped Ar mid-crawl
// with E still falling 0.08 Ha per iteration, so the banked energy was a stopping point that moved by 0.27 Ha the day the Δρ
// MEASURE moved (the molecular XC term began answering it on its own mesh, V-XC-ONE-TERM).  At 1e-6 the energy is converged, so
// the measure cannot move an anchor.  ⚠ It used to stop at NMaxIter=20 behind gates it could never pass (Δ[F,D] 1e-10, and a 1e-13 virial on
// an incomplete basis, where 2+V/K plateaus near 5e-3), so the "energy" was iteration 20 of an unconverged run -- 38 Ha off
// on Rb -- and any change to the accelerator's signals moved it past the oracle tolerance (2026-10-29, the [F,D] row).
static SCFParams dft_scf_params(int /*Z: no longer scales the gate*/)
{
    return {.NMaxIter = 100, .MinΔρPerElectron = 1e-6, .MinΔFD = std::nullopt, .MinVirial = std::nullopt, .MinFD = 1e-6, .StartingRelaxRo = 0.1, .MergeTol = 1e-8, .Verbose = true};
}
static int slater_N(int Z) { return Z>50 ? 11 : Z>20 ? 10 : 8; }

// The Slater-Xalpha REFERENCE, judged against an independent route (doc/Pins.md pin 10), NOT NIST: NIST's atom table is LSDA (Dirac + VWN),
// a different functional.  These gates compared against it until 2026-10-31 and passed only through the signed assertion (H 12 % low,
// B 1.3 %; OpenWork row "A_PG_DFT asserts the SIGNED relative error").  PySCF RKS/UKS with E_x scaled by alpha/(2/3) (xc
// "1.5*alpha*SLATER", the convention our Xalpha matches), at the SAME per-Z Schwarz alpha, uncontracted ANO-RCC, non-relativistic:
// `scripts/pyscf_xalpha_atoms.py`, run data `~/Code/qchem6-runs/Atoms/pyscf_xalpha_unc-ano-rcc.txt`.  The reference's OWN basis error is
// ~1e-4 Ha at B (unc-ano-rcc vs unc-aug-cc-pVQZ, and vs our radial Slater High: 58 uHa), a few ppm -- two orders below every tolerance.
// TWO STATES where the open shell is degenerate (doc/SCFRobustnessPlan.md §C1-DEG; B 2p, I 5p): `spherical` = the M_L ensemble (the
// radial atom code's state), `pure` = one integer component (what a molecular-path atom's broken-symmetry fill converges to).
enum class XaState {spherical, pure};
static double XalphaReference(int Z, XaState s)
{
    switch (Z)
    {
        case  1: return -0.49998336;    case  2: return -2.86065261;    case  3: return -7.47798632;    case  4: return -14.66698355;
        case  5: return s==XaState::pure ? -24.66183741 : -24.65394087;
        case  7: return -54.58984594;   case 10: return -128.54964500;  case 11: return -162.25934620;  case 18: return -526.82582270;
        case 36: return -2751.29172603; case 37: return -2937.59905874; case 54: return -7232.17834133;
        case 53: return s==XaState::pure ? -6917.96344701 : -6917.96191731;
    }
    throw std::logic_error("XalphaReference: no PySCF Xalpha reference for Z="+std::to_string(Z)+" (add it via scripts/pyscf_xalpha_atoms.py)");
}

// The exponent pool (N, emin, emax) for a (family, polarization, Z): the SG/SL sweeps the scaffold used.
struct Pool { int N; double emin, emax; };
static Pool PoolFor(AtomType type, SpinGroup pol, int Z)
{
    if (type==AtomType::Gaussian)
        return (pol==SpinGroup::Polarized) ? Pool{20, 0.01, 4000.0*Z} : Pool{20, 0.05, 10000.0*Z};
    return Pool{slater_N(Z), 0.31, 3.0*Z};   // Slater (pol- and model-independent)
}

struct AtomDFTCase { AtomType type; int Z; SpinGroup spin; Model model; double tol; };   // exponent-pool atom DFT
struct PGCase      { int Z; SpinGroup spin; double tol; };                               // molecular basis on an atom

// The test grammar's parameter is the element symbol (.../Kr, not .../Z36).
template <class T> std::string ZName(const testing::TestParamInfo<T>& i) { return thePeriodicTable().GetSymbol(i.param.Z); }
// What ctest NAMES the case: CMake's pretty values take the printed parameter, and a struct prints as its raw bytes without this.
static void PrintTo(const AtomDFTCase& c, std::ostream* os) { *os << ZName<AtomDFTCase>({c, 0}); }
static void PrintTo(const PGCase& c, std::ostream* os)      { *os << ZName<PGCase>({c, 0}); }

template <class T> static std::vector<T> WithZ(const std::vector<int>& Zs, T proto)
{   // stamp a Z-list onto a prototype case (everything but Z shared)
    std::vector<T> v; v.reserve(Zs.size());
    for (int Z : Zs) { proto.Z = Z; v.push_back(proto); }
    return v;
}

} // anonymous namespace

//---------------------------------------------------------------------------------------------------------------
//  A single atom in its own exponent-pool basis (Slater-Xα with per-Z alpha, or parameter-free LSDA).
// THE TEST GRAMMAR (the parameterized atom form <Basis>[_<Tier>]/<Axes or Atom>.<Claim>/<Element>, user 2026-12-15): one fixture per
// axis point -- Xalpha, Xalpha polarized, LDA -- each instanced per basis (SG / SL, the hand-built pools of PoolFor: no tier).
static void CheckAtomDFT(const AtomDFTCase& c)
{
    const auto& pt = thePeriodicTable();
    const Pool p = PoolFor(c.type, c.spin, c.Z);
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(c.Z, 0, {.spin=c.spin, .model=c.model, .xalpha=pt.GetSlaterAlpha(c.Z), .scf=dft_scf_params(c.Z), .atom={.type=c.type, .N=p.N, .emin=p.emin, .emax=p.emax}})).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->IsConverged()) << "the oracle comparison needs a converged energy";
    // LSDA against NIST (the same functional); Slater-Xalpha against PySCF's Xalpha in the radial code's state (the spherical ensemble).
    const double err = c.model==Model::LDA ? RelativeDFTError(calc->Energy(), c.Z) : RelativeError(calc->Energy(), XalphaReference(c.Z, XaState::spherical));
    if (c.model==Model::LDA) printf("LSDA(Dirac+VWN) Z=%2d  RelativeDFTError = %.3e\n", c.Z, err);
    EXPECT_LT(std::fabs(err), c.tol);
}
class Xalpha     : public ::testing::TestWithParam<AtomDFTCase> {};
class Xalpha_Pol : public ::testing::TestWithParam<AtomDFTCase> {};
class LDA        : public ::testing::TestWithParam<AtomDFTCase> {};
TEST_P(Xalpha,     MatchesPySCF) { CheckAtomDFT(GetParam()); }
TEST_P(Xalpha_Pol, MatchesPySCF) { CheckAtomDFT(GetParam()); }
TEST_P(LDA,        MatchesNIST)  { CheckAtomDFT(GetParam()); }
// Slater-Xalpha (un/polarized) and the parameter-free LSDA (Dirac X + VWN5, Model::LDA).
INSTANTIATE_TEST_SUITE_P(SG, Xalpha,     ::testing::ValuesIn(WithZ({2,4,10,18,36,54}, AtomDFTCase{AtomType::Gaussian,0,SpinGroup::UnPolarized,Model::Xalpha,1e-4})),  ZName<AtomDFTCase>);   // vs PySCF Xalpha: worst 18 ppm (2026-10-31)
INSTANTIATE_TEST_SUITE_P(SL, Xalpha,     ::testing::ValuesIn(WithZ({2,4,10,18,36,54}, AtomDFTCase{AtomType::Slater,  0,SpinGroup::UnPolarized,Model::Xalpha,1.5e-3})), ZName<AtomDFTCase>);   // worst Ar 603 ppm (the Slater pool)
INSTANTIATE_TEST_SUITE_P(SL, LDA,        ::testing::ValuesIn(WithZ({2,10,18,36},      AtomDFTCase{AtomType::Slater,  0,SpinGroup::UnPolarized,Model::LDA,   2.5e-3})), ZName<AtomDFTCase>);
INSTANTIATE_TEST_SUITE_P(SG, Xalpha_Pol, ::testing::ValuesIn(WithZ({1,3,7,37,53},     AtomDFTCase{AtomType::Gaussian,0,SpinGroup::Polarized,  Model::Xalpha,3e-4})),  ZName<AtomDFTCase>);   // worst I 121 ppm
INSTANTIATE_TEST_SUITE_P(SL, Xalpha_Pol, ::testing::ValuesIn(WithZ({1,3,7,37,53},     AtomDFTCase{AtomType::Slater,  0,SpinGroup::Polarized,  Model::Xalpha,1e-3})),  ZName<AtomDFTCase>);   // worst I 357 ppm

//---------------------------------------------------------------------------------------------------------------
//  The same atom in the molecular dzvp/PolarizedGaussian basis.  CoreGuess seed + Z-scaled DIIS gate +
//  dft_scf_params reproduce the scaffold recipe.
//  Named in the MOLECULE kind (basis token DZVP; the parameterized form, prefix = basis): Xalpha, a CoreGuess seed (a density model's
//  facade default is SAD), and for an open shell Pol with its kT 1e-4 smearing (Smear).
static void CheckDZVPAtom(const PGCase& c)
{
    const auto& pt = thePeriodicTable();
    Molecule atom;
    atom.Insert(Site{c.Z, Vector3D<double>(0,0,0)});
    // A partly filled DEGENERATE NLManifold (B 2p^1) needs a tiny smearing to converge: integer aufbau flipped the one p electron between the
    // three p orbitals and never converged (2026-10-29, the cap guard).  Since the fit bases keep their d LMultiplets (D-FIT-MERGE,
    // 2026-10-31) the Hartree is anisotropic, and the filled p splits off by >> kT: the run converges to ONE integer component (a pure
    // 2P state), not the spherical ensemble -- so B is judged against the `pure` reference.  No-op on the s^1 atoms.
    SCFParams p=dft_scf_params(c.Z);
    if (c.spin==SpinGroup::Polarized) p.SmearingkT=1e-4;
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(atom, {.spin=c.spin, .model=Model::Xalpha, .xalpha=pt.GetSlaterAlpha(c.Z), .seed=ChargeDensity::SeedStrategy::CoreGuess, .scf=p, .molecule={.basis="dzvp"}}, {.diis = {.engageBelowFD = c.Z*c.Z*0.08/32}})).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->IsConverged());
    // dzvp is INCOMPLETE, so the energy is bounded from below by the near-complete reference: one-sided, with an allowance for the
    // reference's own basis error (a few ppm, see XalphaReference) so the variational check cannot fail on the reference's side.
    const double Eref=XalphaReference(c.Z, XaState::pure);
    EXPECT_GT(calc->Energy(), Eref-1e-5*std::fabs(Eref)) << "dzvp below the near-complete reference: variationally impossible";
    EXPECT_LT(std::fabs(RelativeError(calc->Energy(), Eref)), c.tol);
}
class Xalpha_CoreGuess            : public ::testing::TestWithParam<PGCase> {};
class Xalpha_Pol_Smear_CoreGuess  : public ::testing::TestWithParam<PGCase> {};
TEST_P(Xalpha_CoreGuess,           MatchesPySCF) { CheckDZVPAtom(GetParam()); }
TEST_P(Xalpha_Pol_Smear_CoreGuess, MatchesPySCF) { CheckDZVPAtom(GetParam()); }
INSTANTIATE_TEST_SUITE_P(DZVP, Xalpha_CoreGuess,           ::testing::ValuesIn(WithZ({2,4,10,18,36}, PGCase{0,SpinGroup::UnPolarized,1e-3})),   ZName<PGCase>);   // dzvp above PySCF Xalpha: worst Kr 381 ppm (was 3e-3 vs NIST LSDA)
INSTANTIATE_TEST_SUITE_P(DZVP, Xalpha_Pol_Smear_CoreGuess, ::testing::ValuesIn(WithZ({3,5,11,37},   PGCase{0,SpinGroup::Polarized,  1e-3})),   ZName<PGCase>);   // worst ~250 ppm; Z=51 slow -> omitted

//---------------------------------------------------------------------------------------------------------------
//  HEAVY ATOMS AGAINST NIST, ONE HARTREE ROUTE AT A TIME (lane B 2026-11-14, the atom-below-NIST row; user: "do both, and have integration
//  tests for both").  Before the atom pilot, two eps-blind approximations pulled the LSDA energy BELOW NIST, which is impossible for a
//  variational energy in NIST's configuration: the fixed 50-point XC radial mesh (Xe 0.6-1.7 mHa, U 1-6) and the Dunlap Coulomb fit on the
//  s block x 2 (Slater U 32 mHa).  With both sized from eps (1e-5 per term), each route must land ABOVE NIST, by no more than the High pool's
//  own incompleteness (measured with both converged by hand, 2026-11-14: Xe Slater +0.24 / Gaussian +3.9 mHa, U +1.8 / +3.8), and the two
//  routes must agree with each other to eps: that cross-check is what makes either one trustworthy.
//  The oracle: NIST's LDA total for a closed shell, its LSD total for an open shell (src/Common/Data/nist{LDA,LSD}.json), the same functional.
struct HeavyCase { const char* name; AtomType type; int Z; SpinGroup spin; double nist, margin; };
static double HeavyEnergy(const HeavyCase& c, Hamiltonian::CoulombFit route)
{
    RunOptions o{.spin=c.spin, .model=Model::LDA, .atom={.type=c.type, .basisPool=BasisSetAccuracy::High}};
    o.coulomb.fit=route;
    o.scf=dft_scf_params(c.Z); auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(c.Z, 0, o)).TakeValue(); (void)calc->Converge();
    EXPECT_TRUE(calc->IsConverged()) << c.name << ": the oracle comparison needs a converged energy";
    return calc->Energy();
}
// The worst a term may deliver is eps (the pilot's target); two sized terms (XC and Hartree), so 2 eps, plus the SCF's own stop.
static constexpr double kHeavyEps=1e-5, kHeavySlack=3*kHeavyEps;

// NAMED AS PLAIN <Basis>_<Element> TESTS (the test grammar, lane G 2026-12-15): the default (radial-Poisson multipole) route carries no
// fit token, the Dunlap route carries RIJ, and the cross-check is the RIJ run's twin of the multipole one (eqMultipoleJ).  Written out
// rather than parameterized because the unpolarized LDA axis point is the LDA fixture's above, and gtest keys a fixture by name.
static void LandsAboveNIST(const HeavyCase& c, Hamiltonian::CoulombFit route, const char* what)
{
    const double dE=HeavyEnergy(c, route)-c.nist;
    printf("%s %s Hartree: E - E_NIST = %+.6f mHa (margin %.1f)\n", c.name, what, dE*1e3, c.margin*1e3);
    EXPECT_GT(dE, -kHeavySlack) << "below NIST: an approximation is not meeting eps";
    EXPECT_LT(dE, c.margin) << "further above NIST than the pool's measured incompleteness";
}
static void TheTwoHartreeRoutesAgree(const HeavyCase& c)
{
    const double a=HeavyEnergy(c, Hamiltonian::CoulombFit::Multipole), b=HeavyEnergy(c, Hamiltonian::CoulombFit::Auxiliary);
    printf("%s radial Poisson - Dunlap = %+.3e Ha\n", c.name, a-b);
    EXPECT_NEAR(a, b, kHeavySlack);
}
constexpr HeavyCase kSL_Xe{"SL_Xe", AtomType::Slater,   54, SpinGroup::UnPolarized, -7228.856107,  0.5e-3};
constexpr HeavyCase kSG_Xe{"SG_Xe", AtomType::Gaussian, 54, SpinGroup::UnPolarized, -7228.856107,  5.0e-3};
constexpr HeavyCase kSL_U {"SL_U",  AtomType::Slater,   92, SpinGroup::Polarized,   -25658.474515, 3.0e-3};
constexpr HeavyCase kSG_U {"SG_U",  AtomType::Gaussian, 92, SpinGroup::Polarized,   -25658.474515, 5.0e-3};
TEST(SL_Xe, LDA_LandsAboveNIST)         { LandsAboveNIST(kSL_Xe, Hamiltonian::CoulombFit::Multipole, "radial-Poisson"); }
TEST(SL_Xe, RIJ_LDA_LandsAboveNIST)     { LandsAboveNIST(kSL_Xe, Hamiltonian::CoulombFit::Auxiliary, "Dunlap"); }
TEST(SL_Xe, RIJ_LDA_eqMultipoleJ)       { TheTwoHartreeRoutesAgree(kSL_Xe); }
TEST(SG_Xe, LDA_LandsAboveNIST)         { LandsAboveNIST(kSG_Xe, Hamiltonian::CoulombFit::Multipole, "radial-Poisson"); }
TEST(SG_Xe, RIJ_LDA_LandsAboveNIST)     { LandsAboveNIST(kSG_Xe, Hamiltonian::CoulombFit::Auxiliary, "Dunlap"); }
TEST(SG_Xe, RIJ_LDA_eqMultipoleJ)       { TheTwoHartreeRoutesAgree(kSG_Xe); }
TEST(SL_U,  LDA_Pol_LandsAboveNIST)     { LandsAboveNIST(kSL_U, Hamiltonian::CoulombFit::Multipole, "radial-Poisson"); }
TEST(SL_U,  RIJ_LDA_Pol_LandsAboveNIST) { LandsAboveNIST(kSL_U, Hamiltonian::CoulombFit::Auxiliary, "Dunlap"); }
TEST(SL_U,  RIJ_LDA_Pol_eqMultipoleJ)   { TheTwoHartreeRoutesAgree(kSL_U); }
TEST(SG_U,  LDA_Pol_LandsAboveNIST)     { LandsAboveNIST(kSG_U, Hamiltonian::CoulombFit::Multipole, "radial-Poisson"); }
TEST(SG_U,  RIJ_LDA_Pol_LandsAboveNIST) { LandsAboveNIST(kSG_U, Hamiltonian::CoulombFit::Auxiliary, "Dunlap"); }
TEST(SG_U,  RIJ_LDA_Pol_eqMultipoleJ)   { TheTwoHartreeRoutesAgree(kSG_U); }

// THE MULTIPOLE HARTREE TO HIGH PRECISION ON EASY ATOMS (lane B 2026-12-06, the user's multipole plan step 2: "get multipole working to high
// precision for easy atoms").  The atom facade's unstated Hartree is the radial-Poisson multipole route, whose H is its energy's exact
// gradient since X-a-2 (HamiltonianForces.OneSitesMultipoleHartreeHIsItsEnergysDGradient: Ne, Ar, Rn at 5e-14..2e-13).  With an
// even-tempered Slater pool (24 functions, exponents 0.1 .. 4Z) and the grids sized at eps = 1e-7, LDA lands on NIST's converged radial LDA
// totals (src/Common/Data/nistLDA.json, 6 decimals): MEASURED Ne -0.13 μHa (inside NIST's rounding), Ar +1.2 μHa.  The stock Slater High pool
// sits +7.9 / +19.9 μHa above (its incompleteness).  Rn's high-precision DFT limit is the BASIS POOL: it stays +0.25..0.75 mHa above NIST
// on every Slater pool tried (an even-tempered 48 loses its conditioning first).  The B-splines, which would reach it, are HF-only BY
// DESIGN (user, 2026-12-06), and a DFT atom on them is refused (policy AtomBasisDFT).
static void ReachesNIST(int Z, double nist, double tol)
{
    RunOptions o{.model=Model::LDA, .atom={.type=AtomType::Slater, .N=24, .emin=0.1, .emax=4.0*Z}};
    o.accuracy.eps=1e-7;
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(Z, 0, o)).TakeValue();
    (void)calc->Converge();
    ASSERT_TRUE(calc->IsConverged()) << "Z=" << Z;
    printf("Z=%d multipole Hartree, Slater ET24, eps 1e-7: E - E_NIST = %+.3f μHa\n", Z, (calc->Energy()-nist)*1e6);
    EXPECT_NEAR(calc->Energy(), nist, tol) << "Z=" << Z << ": ORACLE NIST LDA (a converged numerical radial code)";
}
TEST(SL_Ne, LDA_MatchesNISTToMicroHartrees) { ReachesNIST(10, -128.233481, 1e-6); }
TEST(SL_Ar, LDA_MatchesNISTToMicroHartrees) { ReachesNIST(18, -525.946195, 3e-6); }

// STANDALONE GDM FROM A COLD START ON A HEAVY ATOM (OpenWork §3D "Standalone GDM: two atom findings", lane B's case 2; lane A 2026-12-06).
// Rn LDA from SAD: GDM waits behind its Z-scaled engage gate (Z^2*0.08/32 = 18.5) on linear steps capped at relax 0.25.  The gate is read at
// the fixed-point row's MIXED D_in, but the geodesic starts at the unmixed D_out, where [F,D] was 14x larger (7.3 -> 105): the bail's
// mixed step then ran from D_out, an undamped jump each time the gate opened -- a 2-cycle of [F,D] 13 <-> 30 for 80 iterations, no
// geodesic step, E 24 Ha off.  A bail now mixes from the density the iteration was entered with: GDM engages at iteration 15 and lands
// on DIIS's energy (both -21861.3445858427, MEASURED; the route's [F,D] floor is ~4e-8 for EITHER accelerator, so the gate is 1e-6).
TEST(SL_Rn, LDA_GDM_eqDIIS)
{
    auto run=[](SCFAccelerators::Type acc)
    {
        RunOptions o{.model=Model::LDA, .accelerator=acc, .atom={.type=AtomType::Slater, .basisPool=BasisSetAccuracy::High}};
        SCFParams p; p.MinFD=1e-6; p.MinVirial=std::nullopt; o.scf=p;
        auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(86, 0, o)).TakeValue();
        (void)calc->Converge();
        EXPECT_TRUE(calc->IsConverged()) << (acc==SCFAccelerators::Type::GDM ? "GDM" : "DIIS") << " from SAD";
        return calc->Energy();
    };
    const double gdm=run(SCFAccelerators::Type::GDM), diis=run(SCFAccelerators::Type::DIIS);
    printf("SL_Rn LDA cold start: E_GDM - E_DIIS = %+.2e Ha\n", gdm-diis);
    EXPECT_NEAR(gdm, diis, 1e-8) << "two accelerators, one fixed point";
}

// THE PILOT'S WARM START (policy AtomPilotWarmStart, lane B 2026-11-17): the pilot raises SG_Xe's grids and re-converges from the carried
// D, which is already at the answer in energy.  Its first iterate must sit within 1e-8 Ha of the re-converged energy (measured 2.3e-9), and
// the re-convergence must take at most 6 iterations (measured 5; 21 when it restarted the linear step at the cold-start relax 0.1).  Each
// SCF the observer sees starts again at iteration 1, so the rows split into the entry SCF and one segment per re-convergence.
TEST(SG_Xe, RIJ_LDA_ThePilotsReconvergenceStartsAtTheAnswer)
{
    RunOptions o{.spin=SpinGroup::UnPolarized, .model=Model::LDA, .atom={.type=AtomType::Gaussian, .basisPool=BasisSetAccuracy::High}};
    o.coulomb.fit=Hamiltonian::CoulombFit::Auxiliary;
    o.scf=dft_scf_params(54);
    std::vector<std::vector<double>> scfs;   // the total energy of every iterate, one vector per SCF
    qchem::report::Run run("SG_Xe pilot warm start");
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(54, 0, o), [&scfs](const SCFIterator::IterationRow& r)
    {
        if (scfs.empty() || r.iteration<=1) scfs.emplace_back();
        scfs.back().push_back(r.eb.GetTotalEnergy());
    }).TakeValue();
    ASSERT_TRUE(calc->Converge());
    EXPECT_NE(qchem::report::CurrentRunReport().dump().find("\"AtomPilotWarmStart\""), std::string::npos)
        << "the warm start is a policy, and every policy reports itself";
    ASSERT_GE(scfs.size(), 2u) << "the pilot must raise a grid and re-converge, or this does not test its warm start";
    for (size_t s=1; s<scfs.size(); s++)
    {
        const auto& E=scfs[s];
        printf("SG_Xe pilot re-convergence %zu: %zu iterations, E1 - E_final = %+.2e Ha\n", s, E.size(), E.front()-E.back());
        EXPECT_NEAR(E.front(), E.back(), 1e-8) << "re-convergence " << s << ": the carried D is not at the answer";
        // 9: the DIIS depth went 4 -> 8 (6 -> 8 here) and the DFT atom's DIIS now engages from iteration 0 (8 -> 9; both user rulings
        // 2026-12-15, G4 "Per-kind defaults").  The start is still at the answer (E1 - E_final +2.17e-9, was +2.14e-9); measured 9.
        EXPECT_LE(E.size(), 9u) << "re-convergence " << s << ": the warm start did not take";
    }
}

//---------------------------------------------------------------------------------------------------------------
//  A FIRST CATION IN ITS STATED CONFIGURATION (OpenWork row "All-electron ION seeds", 2026-11-15).  A d-block cation is NOT its
//  isoelectronic neutral (Fe+ is 3d^6 4s^1, not Mn's 3d^5 4s^2: solved in Mn's it lands 148 mHa above NIST), and V+ and Co+ move
//  electrons from 4s INTO 3d, which no removal rule reproduces.  Stated as NIST states it (dftdata/configurations), each lands just
//  above NIST's LSD cation total (dftdata/LSD/cations; doc/GSData/NIST-dftdata-tar.gz).  Measured 2026-11-15: Slater +0.03 / +0.04 /
//  +0.04 mHa, Gaussian +1.6 / +1.7 / +1.9 mHa (Fe / V / Co); PySCF (unc-ano-rcc, the same spherical high-spin occupations) Fe+ +0.62.
struct IonCase { const char* name; AtomType type; int Z; const char* configuration; double nist, margin; };
static void PrintTo(const IonCase& c, std::ostream* os) { *os << c.name; }
// The test grammar's parameterized form: fixture = the axis point (LDA polarized), prefix = basis and pool tier, parameter = the ion.
class LDA_Pol : public ::testing::TestWithParam<IonCase> {};
TEST_P(LDA_Pol, InNISTsConfigurationLandsAboveNIST)
{
    const IonCase c=GetParam();
    RunOptions o{.spin=SpinGroup::Polarized, .model=Model::LDA, .atom={.type=c.type, .basisPool=BasisSetAccuracy::High}};
    o.atom.configuration=c.configuration;
    o.scf=dft_scf_params(c.Z); auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(c.Z, 1, o)).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->IsConverged()) << c.name << ": the oracle comparison needs a converged energy";
    const double dE=calc->Energy()-c.nist;
    printf("%s %s: E - E_NIST(cation) = %+.6f mHa (margin %.1f)\n", c.name, c.configuration, dE*1e3, c.margin*1e3);
    EXPECT_GT(dE, -kHeavySlack) << "below NIST: an approximation is not meeting eps";
    EXPECT_LT(dE, c.margin) << "further above NIST than the pool's measured incompleteness -- or another configuration";
}
INSTANTIATE_TEST_SUITE_P(SL_High, LDA_Pol, ::testing::Values(
    IonCase{"Fe_q1", AtomType::Slater,   26, "[Ar] 3d^6 4s^1", -1260.927746, 0.5e-3},
    IonCase{"V_q1",  AtomType::Slater,   23, "[Ar] 3d^4",      -941.523838,  0.5e-3},
    IonCase{"Co_q1", AtomType::Slater,   27, "[Ar] 3d^8",      -1379.896444, 0.5e-3}),
    [](const testing::TestParamInfo<IonCase>& i){ return std::string(i.param.name); });
INSTANTIATE_TEST_SUITE_P(SG_High, LDA_Pol, ::testing::Values(
    IonCase{"Fe_q1", AtomType::Gaussian, 26, "[Ar] 3d^6 4s^1", -1260.927746, 4.0e-3},
    IonCase{"V_q1",  AtomType::Gaussian, 23, "[Ar] 3d^4",      -941.523838,  4.0e-3},
    IonCase{"Co_q1", AtomType::Gaussian, 27, "[Ar] 3d^8",      -1379.896444, 4.0e-3}),
    [](const testing::TestParamInfo<IonCase>& i){ return std::string(i.param.name); });
