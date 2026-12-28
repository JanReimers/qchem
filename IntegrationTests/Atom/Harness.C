// File: IntegrationTests/Atom/Harness.C  THE ATOM TEST HARNESS: the shared helpers of the atom SCF tests.
//
// Every file-local helper of the flat atom test files (A_DFT, A_DFT_U, A_DHF, A_HF_P, A_HF_U, A_HF_dfPin, A_PP) lives here -- the case
// structs and their PrintTo / name generators, the per-group SCF knobs, the parameterized fixtures, the run-and-check drivers -- so a
// test file holds only its TEST blocks and a test can move between files (into IntegrationTests/<Basis>/<Material>.C) without carrying
// a helper with it.  Where two files had a same-named helper, the copies were merged only when no test could see a difference (Knobs),
// and otherwise renamed after their file (PolHFCase / UnPolHFCase, ...).  The comment that states a test's CLAIM stays above the test.
// One exception: A_HF_U's fixture `Atom` stays in A_HF_U.C, because exported here it would collide with qchem::Atom (the one-atom
// structure) in every file that says `using namespace qchem` and names the structure (A_PP's KB oracle does).
// Not L_PP.C or RunControlOS.C.
module;
#include "gtest/gtest.h"
export module qchem.Tests.AtomHarness;
import std.compat;
export import qchem.AtomCalculation;        // AtomCalculation, AtomSetup, AtomType, BasisSetAccuracy, Model, SpinGroup, RunOptions
export import qchem.MoleculeCalculation;    // MoleculeCalculation (the DZVP atoms of A_DFT)
export import qchem.SCFIterator;            // SCFParams, IterationRow
export import qchem.PeriodicTable;          // thePeriodicTable()
export import qchem.Oracle;                 // RelativeError / RelativeHFError / RelativeDFTError
export import qchem.Hamiltonian.Factory;    // Hamiltonian::CoulombFit
export import qchem.Structure;              // Molecule, Site, Structure
export import qchem.Types;                  // Vector3D, rvec_t
export import qchem.ChargeDensity.Seed;     // SeedStrategy
export import qchem.Orbitals;               // Orbital, TOrbital
export import qchem.Mesh;                   // qcMesh::Mesh / MeshParams
export import qchem.Structure.MeshFactory;  // MakeMesh
export import qchem.Constants;              // c_light, Pi12, FourPi
export import qchem.Symmetry.Spin;          // Spin
import qchem.Policy;                        // policy::Rows (the heavy atoms' MinimumCheck verdict)
import qchem.Reporting;                     // report::Run, CurrentRunReport

export namespace qchem::tests
{

//--------------------------------------------------------------------------------------------------------------------
//  Shared by A_HF_P and A_DFT_U (the two copies were identical)
//--------------------------------------------------------------------------------------------------------------------
//! Per-group SCF knobs (Z-scaled where noted in PolHFParams / LibxcDFTParams).
struct Knobs { std::size_t nmax; double droScale, dfd, vir, fdScale; };
//! THE STOP MEASURE'S CONVERSION for every MinFD below (OpenWork row 386, user 2026-12-21): the knob tables were written for the old
//! measure, the worst block's [F,D]; MinFD now gates [F,D]_occ, the gradient per occupied orbital.  Each value is divided by this, the
//! median worst-block / [F,D]_occ ratio of the atom suites at their stops (the row's data sweep, 116 atom cases: quartiles 2.4 / 6.2),
//! so the tables keep their reading and a re-tune states the new measure directly.
constexpr double kAtomFDMeasureRatio = 5.0;

//--------------------------------------------------------------------------------------------------------------------
//  A_HF_P: open-shell HF atoms (the `Pol` fixture)
//--------------------------------------------------------------------------------------------------------------------
//! One open-shell HF atom case: basis family + accuracy + element + NIST relative-error bound + SCF knobs.  (A_HF_P's `HFCase`.)
struct PolHFCase { AtomType type; BasisSetAccuracy acc; int Z; double tol; Knobs k; };

//! (A_HF_P's `MakeParams`.)
SCFParams PolHFParams(const PolHFCase& c)
{
    return {.NMaxIter = c.k.nmax, .MinΔρPerElectron = c.Z*c.k.droScale, .MinΔFD = c.k.dfd, .MinVirial = c.k.vir,
            .MinFD = c.Z*c.k.fdScale/kAtomFDMeasureRatio, .StartingRelaxRo = c.Z<40 ? 0.5 : 0.3, .MergeTol = 1e-7, .Verbose = true};
}

// Expand a Z-list into cases sharing one basis family / accuracy / tolerance / SCF knobs.  (A_HF_P's `Cases`.)
std::vector<PolHFCase> PolHFCases(AtomType t, BasisSetAccuracy a, double tol, Knobs k, const std::vector<int>& Zs)
{
    std::vector<PolHFCase> v; v.reserve(Zs.size());
    for (int Z : Zs) v.push_back({t, a, Z, tol, k});
    return v;
}

//! (A_HF_P's `CaseName`.)
std::string PolHFCaseName(const testing::TestParamInfo<PolHFCase>& i) { return thePeriodicTable().GetSymbol(i.param.Z); }
// What ctest NAMES the case: CMake's pretty values take the printed parameter, and a struct prints as its raw bytes without this.
void PrintTo(const PolHFCase& c, std::ostream* os) { *os << PolHFCaseName({c, 0}); }

// The test grammar's parameterized atom form: fixture = the axis point (HF polarized: `Pol`), prefix = basis and pool tier.
class Pol : public ::testing::TestWithParam<PolHFCase> {};

//--------------------------------------------------------------------------------------------------------------------
//  A_HF_U: closed-shell HF atoms (the `Atom` fixture itself stays in A_HF_U.C, see the file comment)
//--------------------------------------------------------------------------------------------------------------------
//! One closed-shell HF atom test case: basis family + accuracy + element + the NIST relative-error bound.
//! lowerBound adds the BSpline "not too far below" guard (EXPECT_GT(error, -1e-4)).  (A_HF_U's `HFCase`.)
struct UnPolHFCase { AtomType type; BasisSetAccuracy acc; int Z; double tol; bool lowerBound = false; };

// Closed-(sub)shell "full NLManifold" atoms: the well-defined spherical UNpolarized ground states -- He, Be,
// Ne, Mg, Ar, Ca, Zn, Kr, Sr, Pd, Cd, Xe, Ba, Hg, Rn, Ra.  The de-noised version of the old commented
// Z-lists; converges across the periodic table at the standard Slater/Medium grade.  (Yb(70) 4f¹⁴ and the
// actinides/No(102)/Og(118) need a finer basis grade -- add them to a High sweep, not here.)
inline const std::vector<int> UnpolarizedZs = {2,4,10,12,18,20,30,36,38,46,48,54,56,80,86,88};

// Expand a Z-list into cases sharing one basis family / accuracy / tolerance / lower-bound flag.  (A_HF_U's `Cases`.)
std::vector<UnPolHFCase> UnPolHFCases(AtomType t, BasisSetAccuracy a, double tol, bool lb, const std::vector<int>& Zs)
{
    std::vector<UnPolHFCase> v; v.reserve(Zs.size());
    for (int Z : Zs) v.push_back({t, a, Z, tol, lb});
    return v;
}

// The per-(family,accuracy) tuned SCF params, Z-scaled.  Centralised so the cases stay data; equal to the
// original per-class SCFParams literals.  (BSpline6 and BSpliner6 share params.)  (A_HF_U's `HFParams`.)
SCFParams UnPolHFParams(const UnPolHFCase& c)
{
    using enum BasisSetAccuracy;
    auto P = [&](size_t nmax, double dro, double dfd, double vir, double fd) {
        return SCFParams{.NMaxIter = nmax, .MinΔρPerElectron = c.Z*dro, .MinΔFD = dfd, .MinVirial = vir,
                         .MinFD = c.Z*fd/kAtomFDMeasureRatio, .StartingRelaxRo = c.Z<40 ? 0.5 : 0.3, .MergeTol = 1e-7, .Verbose = true};
    };
    const bool bspline = (c.type==AtomType::BSpline6 || c.type==AtomType::BSpliner6);
    if (bspline) switch (c.acc) {
        case High:   return P(50, 1e-7, 1e-7, 2.5e-13, 1e-7);
        case Medium: return P(30, 1e-7, 1e-7, 2.5e-7,  1e-7);
        default:     return P(30, 1e-7, 1e-7, 5e-5,    1e-7);   // Low
    }
    if (c.type==AtomType::Gaussian) switch (c.acc) {
        case High:   return P(50, 1e-5, 1e-7, 1e-5, 1e-6);
        default:     return P(50, 1e-5, 1e-7, 5e-2, 1e-6);      // Medium
    }
    switch (c.acc) {   // Slater
        case High:   return P(32, 1e-5, 1e-7, 1e-6, 1e-6);
        case Medium: return P(22, 1e-4, 1e-5, 5e-4, 1e-6);
        default:     return P(30, 1e-4, 1e-4, 5e-1, 2e-5);      // Low
    }
}

// Name each case by its element symbol (the test grammar's parameter: .../He, .../Ra).  (A_HF_U's `CaseName`.)
std::string UnPolHFCaseName(const testing::TestParamInfo<UnPolHFCase>& i) { return thePeriodicTable().GetSymbol(i.param.Z); }
// What ctest NAMES the case: CMake's pretty values take the printed parameter, and a struct prints as its raw bytes without this.
void PrintTo(const UnPolHFCase& c, std::ostream* os) { *os << UnPolHFCaseName({c, 0}); }

//--------------------------------------------------------------------------------------------------------------------
//  A_DFT_U: atom DFT through libxc (the `LDA_Libxc` fixture)
//--------------------------------------------------------------------------------------------------------------------
struct DFTCase { AtomType type; int Z; double tol; Knobs k; };

//! (A_DFT_U's `MakeParams`.)
SCFParams LibxcDFTParams(const DFTCase& c)
{
    return {.NMaxIter = c.k.nmax, .MinΔρPerElectron = c.Z*c.k.droScale, .MinΔFD = c.k.dfd, .MinVirial = c.k.vir,
            .MinFD = c.Z*c.k.fdScale/kAtomFDMeasureRatio, .StartingRelaxRo = c.Z<40 ? 0.5 : 0.3, .MergeTol = 1e-7, .Verbose = true};
}
//! (A_DFT_U's `Cases`.)
std::vector<DFTCase> LibxcDFTCases(AtomType t, double tol, Knobs k, const std::vector<int>& Zs)
{
    std::vector<DFTCase> v; v.reserve(Zs.size());
    for (int Z : Zs) v.push_back({t, Z, tol, k});
    return v;
}
//! (A_DFT_U's `CaseName`.)
std::string LibxcDFTCaseName(const testing::TestParamInfo<DFTCase>& i) { return thePeriodicTable().GetSymbol(i.param.Z); }
// What ctest NAMES the case: CMake's pretty values take the printed parameter, and a struct prints as its raw bytes without this.
void PrintTo(const DFTCase& c, std::ostream* os) { *os << LibxcDFTCaseName({c, 0}); }

// The test grammar's parameterized atom form: fixture = the axis point (LDA through libxc: `LDA_Libxc`), prefix = basis and pool tier;
// the claim names the oracle (NIST's LDA totals, RelativeDFTError).
class LDA_Libxc : public ::testing::TestWithParam<DFTCase> {};

//--------------------------------------------------------------------------------------------------------------------
//  A_HF_dfPin: open-shell d/f self-pins
//--------------------------------------------------------------------------------------------------------------------
//! One open-shell HF self-pin case: family + accuracy + element + pinned converged energy + abs tolerance.
//! pin==0.0 == "harvest mode": only prints E (no regression assert), so the pin can be read off a run.
struct PinCase { AtomType type; BasisSetAccuracy acc; int Z; double pin; double atol; };

//! Robust SCF knobs for the (heavy, open-shell f) atoms at Low grade.  Z-scaled thresholds, generous iter
//! budget + slow relaxation for the Z>40 f-block atoms (near-degenerate, oscillation-prone).  (A_HF_dfPin's `HFParams`.)
//! ⚠ THE GATES MUST RESOLVE THE PIN (2026-10-29): a 1e-8 Ha pin needs the FIXED POINT, and the energy is only good to
//! ~[F,D]^2 x the Fock scale.  At the old [F,D] < Z*1e-5 the U/BSpline energy depended on which iteration crossed the gate
//! (1.4e-8 off its pin after the [F,D] worst-irrep change); at Z*1e-9 every case sits on its fixed point and all nine
//! pins stand as written (worst 4.7e-9, Eu).  The Δ[F,D] gate is gone (retired: a stagnation measure).
SCFParams DfPinParams(const PinCase& c)
{
    const bool heavy = c.Z >= 40;
    return {.NMaxIter = 400, .MinΔρPerElectron = c.Z*1e-8, .MinVirial = 4e-2,
            .MinFD = c.Z*1e-9/kAtomFDMeasureRatio, .StartingRelaxRo = heavy ? 0.2 : 0.5, .MergeTol = 1e-7, .Verbose = true};
}

std::string FamilyName(AtomType t)
{ return t==AtomType::Gaussian ? "SG" : t==AtomType::Slater ? "SL" : "BS"; }
//! (A_HF_dfPin's `CaseName`.)
std::string DfPinCaseName(const PinCase& c)
{ return FamilyName(c.type) + "_" + thePeriodicTable().GetSymbol(c.Z); }

//! The self-pin: converge, then hold the code's own energy to atol (pin==0.0: harvest mode, print only).
void SelfPin(const PinCase& c)
{
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(c.Z, 0, {.spin=SpinGroup::Polarized, .model=Model::HF, .scf=DfPinParams(c), .atom={.type=c.type, .basisPool=c.acc}})).TakeValue(); (void)calc->Converge();
    const double E = calc->Energy();
    std::cout.precision(12);
    std::cout << "[df-pin] " << DfPinCaseName(c) << "  E = " << E << "  ";
    RelativeHFError(E, c.Z);                            // prints signed rel. error vs Saito (context only)
    EXPECT_TRUE(calc->IsConverged());
    if (c.pin != 0.0) EXPECT_NEAR(E, c.pin, c.atol);   // tight regression guard (skipped while harvesting)
}

#ifdef HIGH
//! Opt-in physical validation at Accuracy=High against the Saito table (the A_HF_dfPin *_MatchesSaito tests).
void VsSaito(const PinCase& c)
{
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(c.Z, 0, {.spin=SpinGroup::Polarized, .model=Model::HF, .scf=DfPinParams(c), .atom={.type=c.type, .basisPool=BasisSetAccuracy::High}})).TakeValue(); (void)calc->Converge();
    EXPECT_TRUE(calc->IsConverged());
    EXPECT_LT(RelativeHFError(calc->Energy(), c.Z), c.atol);   // atol here is the Saito relative-error bound
}
#endif

//--------------------------------------------------------------------------------------------------------------------
//  A_DFT: Slater-Xalpha and LSDA atoms
//--------------------------------------------------------------------------------------------------------------------
// Shared atom-DFT SCF params.  The run CONVERGES and the test asserts it: gated on the worst irrep's [F,D] and Δρ per electron,
// both 1e-6 and Z-INDEPENDENT (2026-10-31, controller ruling): the Z-scaled gates (Δρ/e Z*1e-3, [F,D] Z*1e-4) stopped Ar mid-crawl
// with E still falling 0.08 Ha per iteration, so the banked energy was a stopping point that moved by 0.27 Ha the day the Δρ
// MEASURE moved (the molecular XC term began answering it on its own mesh, V-XC-ONE-TERM).  At 1e-6 the energy is converged, so
// the measure cannot move an anchor.  ⚠ It used to stop at NMaxIter=20 behind gates it could never pass (Δ[F,D] 1e-10, and a 1e-13 virial on
// an incomplete basis, where 2+V/K plateaus near 5e-3), so the "energy" was iteration 20 of an unconverged run -- 38 Ha off
// on Rb -- and any change to the accelerator's signals moved it past the oracle tolerance (2026-10-29, the [F,D] row).
SCFParams dft_scf_params(int /*Z: no longer scales the gate*/)
{
    return {.NMaxIter = 100, .MinΔρPerElectron = 1e-6, .MinΔFD = std::nullopt, .MinVirial = std::nullopt, .MinFD = 1e-6/kAtomFDMeasureRatio, .StartingRelaxRo = 0.1, .MergeTol = 1e-8, .Verbose = true};
}
int slater_N(int Z) { return Z>50 ? 11 : Z>20 ? 10 : 8; }

// The Slater-Xalpha REFERENCE, judged against an independent route (doc/Pins.md pin 10), NOT NIST: NIST's atom table is LSDA (Dirac + VWN),
// a different functional.  These gates compared against it until 2026-10-31 and passed only through the signed assertion (H 12 % low,
// B 1.3 %; OpenWork row "A_PG_DFT asserts the SIGNED relative error").  PySCF RKS/UKS with E_x scaled by alpha/(2/3) (xc
// "1.5*alpha*SLATER", the convention our Xalpha matches), at the SAME per-Z Schwarz alpha, uncontracted ANO-RCC, non-relativistic:
// `scripts/pyscf_xalpha_atoms.py`, run data `~/Code/qchem6-runs/Atoms/pyscf_xalpha_unc-ano-rcc.txt`.  The reference's OWN basis error is
// ~1e-4 Ha at B (unc-ano-rcc vs unc-aug-cc-pVQZ, and vs our radial Slater High: 58 uHa), a few ppm -- two orders below every tolerance.
// TWO STATES where the open shell is degenerate (doc/SCFRobustnessPlan.md §C1-DEG; B 2p, I 5p): `spherical` = the M_L ensemble (the
// radial atom code's state), `pure` = one integer component (what a molecular-path atom's broken-symmetry fill converges to).
enum class XaState {spherical, pure};
double XalphaReference(int Z, XaState s)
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
Pool PoolFor(AtomType type, SpinGroup pol, int Z)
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
void PrintTo(const AtomDFTCase& c, std::ostream* os) { *os << ZName<AtomDFTCase>({c, 0}); }
void PrintTo(const PGCase& c, std::ostream* os)      { *os << ZName<PGCase>({c, 0}); }

template <class T> std::vector<T> WithZ(const std::vector<int>& Zs, T proto)
{   // stamp a Z-list onto a prototype case (everything but Z shared)
    std::vector<T> v; v.reserve(Zs.size());
    for (int Z : Zs) { proto.Z = Z; v.push_back(proto); }
    return v;
}

//! A single atom in its own exponent-pool basis (Slater-Xα with per-Z alpha, or parameter-free LSDA) against its oracle:
//! LSDA against NIST, Xalpha against PySCF (the Xalpha / Xalpha_Pol / LDA fixtures).
void CheckAtomDFT(const AtomDFTCase& c)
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

//! The same atom in the molecular dzvp/PolarizedGaussian basis.  CoreGuess seed + Z-scaled DIIS gate + dft_scf_params reproduce the
//! scaffold recipe (the Xalpha_CoreGuess / Xalpha_Pol_Smear_CoreGuess fixtures).
void CheckDZVPAtom(const PGCase& c)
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

//! A heavy atom against NIST on one Hartree route (the SL/SG _Xe / _U tests).
struct HeavyCase { const char* name; AtomType type; int Z; SpinGroup spin; double nist, margin; };
double HeavyEnergy(const HeavyCase& c, Hamiltonian::CoulombFit route)
{
    RunOptions o{.spin=c.spin, .model=Model::LDA, .atom={.type=c.type, .basisPool=BasisSetAccuracy::High}};
    o.coulomb.fit=route;
    qchem::report::Run run(c.name);
    o.scf=dft_scf_params(c.Z); auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(c.Z, 0, o)).TakeValue(); (void)calc->Converge();
    EXPECT_TRUE(calc->IsConverged()) << c.name << ": the oracle comparison needs a converged energy";
    // The minimum check gets a VERDICT on a heavy atom, inside its application cap (its start vector once spent the cap on steep-core rotations)
    const auto rows=qchem::policy::Rows(qchem::report::CurrentRunReport(), "MinimumCheck");
    EXPECT_FALSE(rows.empty()) << c.name;
    for (const auto& r : rows) EXPECT_EQ(r["detail"]["verdict"], "minimum") << c.name << ": " << r.dump();
    return calc->Energy();
}
// The worst a term may deliver is eps (the pilot's target); two sized terms (XC and Hartree), so 2 eps, plus the SCF's own stop.
inline constexpr double kHeavyEps=1e-5, kHeavySlack=3*kHeavyEps;

void LandsAboveNIST(const HeavyCase& c, Hamiltonian::CoulombFit route, const char* what)
{
    const double dE=HeavyEnergy(c, route)-c.nist;
    printf("%s %s Hartree: E - E_NIST = %+.6f mHa (margin %.1f)\n", c.name, what, dE*1e3, c.margin*1e3);
    EXPECT_GT(dE, -kHeavySlack) << "below NIST: an approximation is not meeting eps";
    EXPECT_LT(dE, c.margin) << "further above NIST than the pool's measured incompleteness";
}
void TheTwoHartreeRoutesAgree(const HeavyCase& c)
{
    const double a=HeavyEnergy(c, Hamiltonian::CoulombFit::Multipole), b=HeavyEnergy(c, Hamiltonian::CoulombFit::Auxiliary);
    printf("%s radial Poisson - Dunlap = %+.3e Ha\n", c.name, a-b);
    EXPECT_NEAR(a, b, kHeavySlack);
}
inline constexpr HeavyCase kSL_Xe{"SL_Xe", AtomType::Slater,   54, SpinGroup::UnPolarized, -7228.856107,  0.5e-3};
inline constexpr HeavyCase kSG_Xe{"SG_Xe", AtomType::Gaussian, 54, SpinGroup::UnPolarized, -7228.856107,  5.0e-3};
inline constexpr HeavyCase kSL_U {"SL_U",  AtomType::Slater,   92, SpinGroup::Polarized,   -25658.474515, 3.0e-3};
inline constexpr HeavyCase kSG_U {"SG_U",  AtomType::Gaussian, 92, SpinGroup::Polarized,   -25658.474515, 5.0e-3};

//! LDA on an even-tempered 24-function Slater pool at eps 1e-7 against NIST (the SL_Ne / SL_Ar *_MatchesNISTToMicroHartrees tests).
void ReachesNIST(int Z, double nist, double tol)
{
    RunOptions o{.model=Model::LDA, .atom={.type=AtomType::Slater, .N=24, .emin=0.1, .emax=4.0*Z}};
    o.accuracy.eps=1e-7;
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(Z, 0, o)).TakeValue();
    (void)calc->Converge();
    ASSERT_TRUE(calc->IsConverged()) << "Z=" << Z;
    printf("Z=%d multipole Hartree, Slater ET24, eps 1e-7: E - E_NIST = %+.3f μHa\n", Z, (calc->Energy()-nist)*1e6);
    EXPECT_NEAR(calc->Energy(), nist, tol) << "Z=" << Z << ": ORACLE NIST LDA (a converged numerical radial code)";
}

//! A first cation in its stated configuration (the LDA_Pol fixture).
struct IonCase { const char* name; AtomType type; int Z; const char* configuration; double nist, margin; };
void PrintTo(const IonCase& c, std::ostream* os) { *os << c.name; }
class LDA_Pol : public ::testing::TestWithParam<IonCase> {};

//--------------------------------------------------------------------------------------------------------------------
//  A_DHF: Dirac-Hartree-Fock atoms
//--------------------------------------------------------------------------------------------------------------------
// Dirac energy for a single electron in a hydrogenic atom.  alpha=1/c is the fine-structure constant;
// alpha=0 gives the non-relativistic case.
double Enk(int n, int κ, int Z, double alpha)
{
    if (alpha==0.0) return -Z*Z/(2.0*n*n);
    double a2=alpha*alpha;
    double gamma=sqrt(κ*κ-a2*Z*Z);
    double d=gamma+n-abs(κ);
    return (1/sqrt(1.0+a2*Z*Z/(d*d))-1.0)/a2;
}

//! Slater functions: non-relativistic hydrogenic ion (single electron) -- exact E = -Z^2/2 (the SL_*.Pol_IsHydrogenic tests).
void HydrogenicIon(int Z)
{
    int N=21;
    if (Z>12) N=35;
    if (Z>50) N=40;
    // PIVOTED Cholesky at its default floor keeps all N functions (pivot floor n.eps) yet factors S, cond(S) ~ 1e15, stably: plain
    // Cholesky left [F,D] scattering 7e-4..4e-3 at Z = 60, on the Z.1e-5 gate (OpenWork_History5 "Nd59+ [F,D] gate"), and Auto's
    // canonical trim meets the gate but drops 13 modes and 4 uHa (2e-9 relative) of the exact -Z^2/2.
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(Z, Z-1, {.spin=SpinGroup::Polarized, .model=Model::HF, .ortho=qchem::CholeskyPivoted, .scf=// keep the wide even-tempered basis whole (no truncation)
        {.NMaxIter = 20, .MinΔρPerElectron = Z*1e-4, .MinFD = Z*1e-5/kAtomFDMeasureRatio, .StartingRelaxRo = 1.0, .MergeTol = 1e-4, .Verbose = true}, .atom={.type=AtomType::Slater, .N=N, .emin=Z/20., .emax=Z*Z*5.}})).TakeValue(); (void)calc->Converge();
    // One electron: J and K cancel, so F is D-independent and the first real diagonalization is exact -- but the SCF must still
    // CONFIRM it on its own gates (it used to stop at NMaxIter 2 behind a Δ[F,D] gate it could not meet: user 2026-10-29).
    ASSERT_TRUE(calc->IsConverged());
    EXPECT_LT(RelativeError(calc->Energy(), -0.5*Z*Z), 4e-12);
}

//! Dirac-E1 hydrogenic ion in the Slater RKB basis: lowest 1s1/2 eigenvalue and total energy vs the analytic Dirac Enk.
void DiracLevel_SLRKB(int Z)
{
    using std::cout; using std::endl;
    int N=23;
    if (Z>12) N=26;
    if (Z>50) N=40;
    // DHF wave functions have a weak singularity at the origin -- very large exponents (emax) mock it.
    double alpha=.05,beta=1.55;
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(Z, Z-1, {.spin=SpinGroup::Polarized, .model=Model::DE1, .scf={.NMaxIter = 5, .MinΔρPerElectron = Z*1e-5, .MinVirial = 3e-5, .MinFD = Z*1e-6/kAtomFDMeasureRatio, .StartingRelaxRo = Z<40 ? 0.5 : 0.3, .MergeTol = 1e-7, .Verbose = false}, .atom={.type=AtomType::Slater_RKB, .N=N, .emin=alpha, .emax=alpha*pow(beta,N-1)}})).TakeValue(); (void)calc->Converge();

    auto qns=calc->GetIrreps(Spin::Up);
    cout << qns[0].Label() << endl;
    const auto* orb0=calc->GetOrbital(0,qns[0]);
    double e0=orb0->GetEigenEnergy();
    double e0_expected=Enk(1,-1,Z,1.0/c_light);
    double e0_rel=(e0_expected-e0)/e0_expected;
    EXPECT_LT(e0_expected,e0);
    EXPECT_LT(e0_rel,2e-7);
    double Etotal=calc->Energy();
    double et_rel=(e0_expected-Etotal)/e0_expected;
    cout << std::setprecision(10) << "e0_rel =" << e0_rel << "  et_rel = " << et_rel << endl;
    EXPECT_LT(e0_expected,Etotal);
    EXPECT_LT(et_rel,2e-7);
}

//! Gaussian functions: relativistic hydrogenic ion (the Gaussian RKB twin of DiracLevel_SLRKB).
void DiracLevel_SGRKB(int Z)
{
    using std::cout; using std::endl;
    int N=32;
    double alpha=0.01,beta=1.8;
    if (Z>=20) { N=38; beta=2; }
    if (Z>=60) { N=48; beta=2; }
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(Z, Z-1, {.spin=SpinGroup::Polarized, .model=Model::DE1, .ortho=Ortho::Cholesky, .scf={.NMaxIter = 5, .MinΔρPerElectron = Z*1e-5, .MinVirial = 3e-5, .MinFD = Z*1e-6/kAtomFDMeasureRatio, .StartingRelaxRo = Z<40 ? 0.5 : 0.3, .MergeTol = 1e-7, .Verbose = true}, .atom={.type=AtomType::Gaussian_RKB, .N=N, .emin=alpha, .emax=alpha*pow(beta,N-1)}})).TakeValue(); (void)calc->Converge();

    auto qns=calc->GetIrreps(Spin::Up);
    const auto* orb0=calc->GetOrbital(0,qns[0]);
    double e0=orb0->GetEigenEnergy();
    double e0_expected=Enk(1,-1,Z,1.0/c_light);
    double e0_rel=(e0_expected-e0)/e0_expected;
    EXPECT_LT(e0_expected,e0);
    EXPECT_LT(e0_rel,4e-7);
    double Etotal=calc->Energy();
    double et_rel=(e0_expected-Etotal)/e0_expected;
    cout << std::setprecision(10) << "e0_rel =" << e0_rel << "  et_rel = " << et_rel << endl;
    EXPECT_LT(e0_expected,Etotal);
    EXPECT_LT(et_rel,4e-7);
}

//! The one-electron DE1 ion case (the DE1_Pol fixture): the kinetically balanced basis and the element.
struct DE1Case { AtomType type; int Z; };
std::string IonName(const testing::TestParamInfo<DE1Case>& i)
{ return thePeriodicTable().GetSymbol(i.param.Z) + (i.param.Z>1 ? "_q"+std::to_string(i.param.Z-1) : std::string()); }
// What ctest NAMES the case: CMake's pretty values take the printed parameter, and a struct prints as its raw bytes without this.
void PrintTo(const DE1Case& c, std::ostream* os) { *os << IonName({c, 0}); }
std::vector<DE1Case> DE1Ions(AtomType t)
{ std::vector<DE1Case> v; for (int Z : {1,20,60,86,100}) v.push_back({t, Z}); return v; }
class DE1_Pol : public ::testing::TestWithParam<DE1Case> {};

//! The analytic 1s shape (Dirac for alpha != 0), for the orbital-shape diagnostics.
double S12g(double r,double alpha)
{
    if (alpha==0.0) return exp(-r)/Pi12;
    double a2=alpha*alpha;
    double g=sqrt(1.0-a2*1.0);
    double n=FourPi*tgamma(2*g+1.)/pow(2.,2.*g+1.);
    return pow(r,g-1.0)*exp(-r)/sqrt(n);
}

//! Sample the 1s orbital on a fine radial mesh against the analytic shape: (its norm, the analytic norm, the integrated squared
//! difference).  (A_DHF's `Integrate`.)
std::tuple<double,double,double> IntegrateAgainstHydrogenic(const qchem::Orbitals::Orbital* o, const Structure& cl, double alpha)
{
    using qchem::Orbitals::TOrbital;
    const TOrbital<double>* to=dynamic_cast<const TOrbital<double>*>(o);
    qcMesh::Mesh m = MakeMesh(dynamic_cast<const qchem::Atom&>(cl), /* a test may name the concrete geometry */ {.radial=qcMesh::RadialKind::MHL, .nRadial=200, .mhl_m=3,
                                            .mhl_alpha=2.0, .angular=qcMesh::AngularKind::None});   // the radial-only set
    const rvec3vec_t& R=m.Points();
    const rvec_t&     W=m.Weights();

    // First get the norm constant for the orbital (its shape is correct even if not normalized).
    double n1=0.0;
    for (size_t i=0;i<m.size();i++)
    {
        const Vector3D<double>& vr=R[i];
        if (norm(vr)==0.0) continue;
        double phir=fabs(to->operator()(vr));
        n1+=phir*phir*W[i];
    }
    double n_expected=0.0,idphi=0.0;
    std::cout.precision(5);
    for (size_t i=0;i<m.size();i++)
    {
        const Vector3D<double>& vr=R[i];
        if (norm(vr)==0.0) continue;
        double phir=fabs(to->operator()(vr))*1/sqrt(n1),phir_expected=S12g(vr.x,alpha);
        double dphir=phir-phir_expected;
        n_expected+=phir_expected*phir_expected*W[i];
        idphi+=dphir*dphir*W[i];
    }
    return std::make_tuple(n1,n_expected,idphi);
}

//! The closed-shell DHF case (the DHF fixture): the Slater pool keeps its virial gate; the Gaussian one has none.
struct DHFCase { AtomType type; BasisSetAccuracy acc; int Z; std::optional<double> virial; };
std::string DHFName(const testing::TestParamInfo<DHFCase>& i) { return thePeriodicTable().GetSymbol(i.param.Z); }
void PrintTo(const DHFCase& c, std::ostream* os) { *os << DHFName({c, 0}); }
std::vector<DHFCase> DHFAtoms(AtomType t, BasisSetAccuracy a, std::optional<double> virial)
{ std::vector<DHFCase> v; for (int Z : {2,4,10}) v.push_back({t, a, Z, virial}); return v; }
class DHF : public ::testing::TestWithParam<DHFCase> {};

//--------------------------------------------------------------------------------------------------------------------
//  A_PP: pseudo-atoms
//--------------------------------------------------------------------------------------------------------------------
//! A pseudo-atom over a heavy core in the Gaussian High pool, against CP2K ATOM (the SG_Kr / SG_Gd / SG_I PP tests).
void HeavyCorePseudoAtom(int Z, int q, const char* el, SpinGroup spin, double cp2k)
{
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(Z, 0, {.spin=spin, .pp="gth-lda-valence", .species={{el,q}}, .scf={.NMaxIter = 100, .MinΔρPerElectron = 1e-7, .MinΔFD = 1e-7, .MinVirial = 1e10, .MinFD = 1e-6/kAtomFDMeasureRatio, .MergeTol = 1e-7}, .atom={.type=AtomType::Gaussian, .basisPool=BasisSetAccuracy::High}})).TakeValue(); (void)calc->Converge();
    EXPECT_TRUE(calc->IsConverged());
    EXPECT_NEAR(calc->TotalCharge(), double(q), 1e-9);
    EXPECT_NEAR(calc->Energy(), cp2k, 3e-4);   // ORACLE: CP2K ATOM (ours within 0.07 mHa)
}

//! The HF pseudo-atom's uncontracted Gaussians: one even-tempered set per occupied l.
inline const std::vector<double> kHFPPExponents=[]{ std::vector<double> e; for (int k=0;k<12;k++) e.push_back(0.04*std::pow(2.2,k)); return e; }();
inline constexpr double kHFPPEps=1e-6;   // Ha: the run's accuracy target, which sizes its radial mesh (the PP quadrature)
//! HF on a radial pseudo-atom (the SG_*.PP_HF_*MatchesPySCF tests).
double PseudoAtomHF(int Z, const char* el, int q, std::vector<int> ls, SpinGroup spin)
{
    RunOptions o{.spin=spin, .model=Model::HF, .pp="gth-lda-valence", .species={{el,q}}};
    o.accuracy.eps=kHFPPEps;
    for (int l : ls) o.atom.exponentsByL.push_back({l, kHFPPExponents});
    o.atom.type=AtomType::Gaussian;
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(Z, 0, o)).TakeValue(); (void)calc->Converge();
    EXPECT_TRUE(calc->IsConverged()) << el << " HF under the PP must converge";
    std::cout << "[HF+PP atom] " << el << " q" << q << " E = " << std::setprecision(12) << calc->Energy() << std::endl;
    return calc->Energy();
}

} // namespace qchem::tests
