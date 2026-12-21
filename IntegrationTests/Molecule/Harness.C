// File: IntegrationTests/Molecule/Harness.C  THE MOLECULE TEST HARNESS: the shared helpers of the molecular SCF tests.
//
// Every file-local helper of the flat molecular test files (M_Calculation, M_DFT, M_GGA, M_HF_U, M_Response, M_Sym) lives here --
// the molecule makers, the stated SCF gates, the run-and-compare drivers -- so a test file holds only its TEST blocks and a test
// can move between files (into IntegrationTests/<Basis>/<Material>.C) without carrying a helper with it.  Each helper says which
// tests use it.  Where two files had a same-named helper, the copies were merged only when no test could see a difference, and
// otherwise renamed after their file (kSymTight / kResponseTight, ...).  The comment that states a test's CLAIM stays above the test.
// Not M_Umbrella.C: its claim is that `import qchem;` alone suffices.
module;
#include "gtest/gtest.h"
#include <unistd.h>    // getpid: per-process temp names (ctest runs cases in parallel)
export module qchem.Tests.MoleculeHarness;
import std.compat;
export import qchem.MoleculeCalculation;   // MoleculeCalculation, RunOptions, Model, SpinGroup, Angular
export import qchem.SCFParams;
export import qchem.SCFIterator;           // EnergyBreakdown, IterationRow
export import qchem.StructureData;         // GetMolecule("H2O")
export import qchem.Structure;             // Molecule, Site
export import qchem.Types;                 // Vector3D, rvec3_t, rmat_t
export import qchem.Mesh;                  // qcMesh::BeckeXCParams / MeshParams
export import qchem.ChargeDensity.Seed;    // SeedStrategy
export import qchem.Hamiltonian.Types;     // HartreeRoute, CoulombFit

export namespace qchem::tests
{

//--------------------------------------------------------------------------------------------------------------------
//  Molecules
//--------------------------------------------------------------------------------------------------------------------
//! N2 along x (M_DFT, M_HF_U and M_GGA; the three copies were one geometry, (-1.03, 1.04) bohr).
Molecule MakeN2()
{
    Molecule m;
    m.Insert(Site{7, Vector3D<double>(-1.03, 0, 0)});
    m.Insert(Site{7, Vector3D<double>( 1.04, 0, 0)});
    return m;
}
//! O2 at the experimental bond length ~1.208 Ang = 2.282 bohr, along z (M_DFT and M_GGA; one geometry).
Molecule MakeO2()
{
    Molecule m;
    m.Insert(Site{8, Vector3D<double>(0, 0,  1.141)});
    m.Insert(Site{8, Vector3D<double>(0, 0, -1.141)});
    return m;
}
//! F2, the ~/Code/cp2k-runs/F2 geometry (bohr).  Used by the LOWQVB_F2 tests.
Molecule MakeF2()
{
    Molecule m;
    m.Insert(Site{9, Vector3D<double>(0, 0, -1.3343)});
    m.Insert(Site{9, Vector3D<double>(0, 0,  1.3343)});
    return m;
}
//! TeF6: octahedron, Te-F 1.82 Angstrom (the 2026-11-05 runs' geometry).  Used by MOLOPTSR_TeF6 and DZVP_TeF6.
Molecule MakeTeF6()
{
    const double d=1.82/0.529177210903;
    Molecule m;
    m.Insert(Site{52, Vector3D<double>(0,0,0)});
    for (const Vector3D<double>& r : {Vector3D<double>(d,0,0), Vector3D<double>(-d,0,0), Vector3D<double>(0,d,0), Vector3D<double>(0,-d,0),
                                      Vector3D<double>(0,0,d), Vector3D<double>(0,0,-d)})
        m.Insert(Site{9, r});
    return m;
}
//! H2S: C2v, S-H 1.336 Angstrom, H-S-H 92.1 degrees (experimental).  Used by DZVP_H2S.LDA_eqCoreGuess.
Molecule MakeH2S()
{
    const double r=1.336/0.529177210903, h=0.5*92.1*3.14159265358979323846/180.0;
    Molecule m;
    m.Insert(Site{16, Vector3D<double>(0,0,0)});
    m.Insert(Site{1, Vector3D<double>(0, r*std::sin(h), r*std::cos(h))});
    m.Insert(Site{1, Vector3D<double>(0,-r*std::sin(h), r*std::cos(h))});
    return m;
}
//! LiF: Li-F 1.564 Angstrom = 2.9555 bohr, along z.  Used by DZVP_LiF.LDA_IonicSADReachesTheSADState.
Molecule MakeLiF()
{
    Molecule m;
    m.Insert(Site{3, Vector3D<double>(0, 0, 0)});
    m.Insert(Site{9, Vector3D<double>(0, 0, 2.9555)});
    return m;
}
//! OH-: O-H 0.97 Angstrom = 1.8330 bohr; the anion's extra electron on the O site.
Molecule MakeHydroxide()
{
    Molecule m;
    m.Insert(Site{8, Vector3D<double>(0, 0, 0), -1.0});
    m.Insert(Site{1, Vector3D<double>(0, 0, 1.8330)});
    return m;
}
//! The boron atom at the origin (the DZVP_B GDM/Ladder tests, M_Calculation).
Molecule MakeBoron()
{
    Molecule b;
    b.Insert(Site{5, Vector3D<double>(0, 0, 0)});
    return b;
}
//! O2 (2.282 bohr) along a stated axis (the DZVP_O2 Shared-fill tests, M_Calculation).
Molecule MakeO2Along(const Vector3D<double>& axis)
{
    const Vector3D<double> u=axis/norm(axis);
    Molecule m;
    m.Insert(Site{8, u* 1.141});
    m.Insert(Site{8, u*-1.141});
    return m;
}
//! One atom of charge Z at the origin (M_GGA's oracle gates).
Molecule AtomAt0(int Z) {Molecule m; m.Insert(Site{Z, rvec3_t(0,0,0)}); return m;}
//! The shared water geometry (M_GGA's oracle gates).
Molecule H2O() {return qchem::StructureData::GetMolecule("H2O");}

// Rotate v by Euler (Rz(a) Ry(b) Rx(c)) -- a generic, non-axis-aligned orientation.  (M_Sym's `Rotate`.)
Vector3D<double> RotateEuler(const Vector3D<double>& v, double a, double b, double c)
{
    double x=v.x, y=v.y, z=v.z;
    double y1=cos(c)*y - sin(c)*z, z1=sin(c)*y + cos(c)*z;                 // Rx(c)
    double x2=cos(b)*x  + sin(b)*z1, z2=-sin(b)*x + cos(b)*z1;             // Ry(b)
    double x3=cos(a)*x2 - sin(a)*y1, y3=sin(a)*x2 + cos(a)*y1;             // Rz(a)
    return Vector3D<double>(x3, y3, z2);
}

// The canonical water, rigidly rotated to a generic orientation and translated off the origin.  (M_Sym's moved-water tests.)
Molecule MakeWaterMoved(double a=0.7, double b=1.1, double c=0.3,
                        Vector3D<double> T=Vector3D<double>(2.0,-3.0,1.5))
{
    Vector3D<double> O(0,0,0), H1(0,1.431,1.107), H2(0,-1.431,1.107);
    Molecule w;
    w.Insert(Site{8, RotateEuler(O ,a,b,c)+T});
    w.Insert(Site{1, RotateEuler(H1,a,b,c)+T});
    w.Insert(Site{1, RotateEuler(H2,a,b,c)+T});
    return w;
}

//--------------------------------------------------------------------------------------------------------------------
//  M_DFT
//--------------------------------------------------------------------------------------------------------------------
// THE TIGHT RE-CONVERGE these tests run after the constructor's default one.  It lives in the SETUP (\c RunOptions::scf, R10) and
// \c Converge() runs it: a whole SCFParams handed to Converge would reset every unnamed field to its library default.
inline const SCFParams kTight60 = {.NMaxIter = 60, .MinΔρPerElectron = 1e-7, .MinΔFD = 1e-9, .MinVirial = 1e2, .MinFD = 2e-8, .StartingRelaxRo = 0.5, .MergeTol = 1e-4, .Verbose = false};
inline const SCFParams kTight80 = {.NMaxIter = 80, .MinΔρPerElectron = 1e-7, .MinΔFD = 1e-9, .MinVirial = 1e2, .MinFD = 2e-8, .StartingRelaxRo = 0.5, .MergeTol = 1e-4, .Verbose = false};
inline const SCFParams kTightHF_Verbose = {.NMaxIter = 80, .MinΔρPerElectron = 1e-6, .MinΔFD = 1e-8, .MinVirial = 1e2, .MinFD = 2e-7, .StartingRelaxRo = 0.5, .MergeTol = 1e-4, .Verbose = true};   // Verbose => DisplayEigen

//! The O2 triplet from the default (spin-resolved SAD) seed and from the core guess, on kTight80: both energies must agree.
//! Used by LOWQVB_O2 / DZVP_O2 .LDA_M3_TheSpinResolvedSeedReachesTheCoreGuessState.
void SpinResolvedSeedReachesTheCoreGuessState(const RunOptions& base, const char* what)
{
    double E[2]={0,0};
    const ChargeDensity::SeedStrategy seeds[2]={ChargeDensity::SeedStrategy::Default, ChargeDensity::SeedStrategy::CoreGuess};
    for (int i=0;i<2;i++)
    {
        RunOptions o=base;
        o.seed=seeds[i];
        o.scf=kTight80;
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(MakeO2(), o)).TakeValue();
        ASSERT_TRUE(calc->Converge()) << what << (i ? ": core guess" : ": spin-resolved SAD");
        E[i]=calc->Energy();
        std::cout << "[O2 triplet, " << what << "] " << (i ? "core guess" : "spin-resolved SAD") << ": E " << std::setprecision(12) << E[i]
                  << ", " << calc->IterationCount() << " iterations" << std::endl;
    }
    EXPECT_NEAR(E[0], E[1], 1e-7) << what << ": the spin-resolved seed reaches the core guess's triplet";
}

//! LDA from the Auto (SAD) seed and from the core guess must reach one converged state.  Used by DZVP_H2S / DZVP_TeF6 .LDA_eqCoreGuess.
//! A non-empty \a saveTo writes the SAD run's converged state there (the cold owner of a vendored state: DZVP_TeF6).
void ExpectSADMatchesCoreGuess(const Molecule& mol, const std::string& basis, double tol, const std::string& saveTo="")
{
    const auto sad=MoleculeSetup::Resolve(mol, {.model=Model::LDA, .molecule={.basis=basis}});
    ASSERT_EQ(sad->opts.seed, ChargeDensity::SeedStrategy::SAD) << "every element is in the all-electron library, so the Auto rule seeds from SAD";
    auto a=MoleculeCalculation::Prepare(sad).TakeValue(); (void)a->Converge();
    if (!saveTo.empty() && a->Result()) a->SaveState(saveTo);
    auto b=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(mol, {.model=Model::LDA, .seed=ChargeDensity::SeedStrategy::CoreGuess, .molecule={.basis=basis}})).TakeValue(); (void)b->Converge();
    ASSERT_TRUE(a->Result()) << "the SAD start converges";
    ASSERT_TRUE(b->Result()) << "the core-guess start converges";
    EXPECT_NEAR(a->Energy(), b->Energy(), tol) << "one converged state from either start";
}

//! LDA/dzvp from the SAD and the IonicSAD seeds: the ionic seed must reach the SAD state.  Used by the *.LDA_IonicSADReachesTheSADState tests.
void IonicSADReachesTheSADState(const Molecule& mol, const char* what)
{
    using qchem::ChargeDensity::SeedStrategy;
    double E[2]={0,0};
    const SeedStrategy seeds[2]={SeedStrategy::SAD, SeedStrategy::IonicSAD};
    for (int i=0;i<2;i++)
    {
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(mol, {.model=Model::LDA, .seed=seeds[i], .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
        const auto r=calc->Result();
        ASSERT_TRUE(r) << what << (i ? " IonicSAD" : " SAD") << " did not converge";
        E[i]=r->Energy();
        std::cout << "[ionic seed] " << what << (i ? " IonicSAD: " : " SAD:       ") << r->IterationCount() << " iterations, E = "
                  << std::setprecision(12) << E[i] << std::endl;
    }
    EXPECT_NEAR(E[1], E[0], 1e-7) << what << ": the ionic seed must reach the SAD state";
}

//! HF under gth-lda-valence: the converged energy (the *.HF_MatchesPySCF PP gates).
double HFUnderPP(const Molecule& m, RunOptions o, const char* what)
{
    o.model=Model::HF; o.pp="gth-lda-valence";
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(m, o)).TakeValue(); (void)calc->Converge();
    EXPECT_TRUE(calc->Result()) << what << ": HF under the PP must converge";
    std::cout << "[HF+PP] " << what << " E = " << std::setprecision(12) << calc->Energy() << std::endl;
    return calc->Energy();
}
inline constexpr double kHFPPvsPySCF=1e-7;   // Ha: both analytic; this is the two SCFs' convergence, not a model difference

//--------------------------------------------------------------------------------------------------------------------
//  M_GGA
//--------------------------------------------------------------------------------------------------------------------
//! M_GGA's tight gate (was its `kTight`).
inline const SCFParams kGGATight = {.NMaxIter = 80, .MinΔρPerElectron = 1e-8, .MinΔFD = 1e-9, .MinVirial = 1e2, .MinFD = 2e-8, .StartingRelaxRo = 0.5,
                                    .MergeTol = 1e-4, .Verbose = false};
//! ~7x the worst measured agreement (1.4e-8, O2), and far below what the gates guard: PBE - LDA is 0.06-0.9 Ha on these systems.
inline constexpr double kOracleTol=1e-7;

//! The converged energy on the converged mesh (120 radial, Lebedev L41).  (M_GGA's `Converged`.)
double ConvergedGGA(const Molecule& m, Model model, int mult=1, SpinGroup spin=SpinGroup::UnPolarized)
{
    // The Hartree is STATED as A1_coul: the oracle is PySCF's density fit with the same file (1e-7).  The δ default (user ruling 2026-11-22)
    // would move each row by the A1 fit's own residual (0.1-2.2 mHa).
    RunOptions o{.multiplicity=mult, .spin=spin, .model=model, .coulomb={.auxBasis="A1_coul"}, .scf=kGGATight, .molecule={.basis="dzvp"}};
    qcMesh::MeshParams mp=qcMesh::BeckeXCParams();
    mp.nRadial=120; mp.angularDegree=41;
    o.quadratureMesh=mp;
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(m, o)).TakeValue();
    EXPECT_TRUE(calc->Converge());
    return calc->Energy();
}

//! PBE0 on the exact J and K, converged mesh (120, L41).  Used by the *.ExactJ_*MatchesPySCF PBE0 gates in M_GGA.
double ConvergedPBE0(const Molecule& m, int mult=1, SpinGroup spin=SpinGroup::UnPolarized)
{
    RunOptions o{.multiplicity=mult, .spin=spin, .model=Model::PBE0, .coulomb={.route=Hamiltonian::HartreeRoute::Exact}, .scf=kGGATight,
                 .molecule={.basis="dzvp"}};
    qcMesh::MeshParams mp=qcMesh::BeckeXCParams();
    mp.nRadial=120; mp.angularDegree=41;
    o.quadratureMesh=mp;
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(m, o)).TakeValue();
    EXPECT_TRUE(calc->Converge());
    return calc->Energy();
}

//--------------------------------------------------------------------------------------------------------------------
//  M_Response
//--------------------------------------------------------------------------------------------------------------------
// PySCF RHF/dzvp(cart) CPHF, scripts/r1_h2o_polarizability.py: diag(3.19770284, 7.11975051, 5.54545175) bohr^3.
inline const double alphaPySCF[3]={3.19770284, 7.11975051, 5.54545175};

// A response linearises about a CONVERGED state (§4c): tight enough that the gates below measure the response.  (M_Response's `tight`.)
inline const SCFParams kResponseTight = {.NMaxIter=80, .MinΔρPerElectron=1e-9, .MinΔFD=1e-10, .MinVirial=1e2};

//! The static polarisability, its Outcome checked.  (M_Response's `Alpha`.)
rmat_t CheckedPolarizability(const MoleculeCalculation& calc)
{
    auto a=calc.StaticPolarizability();
    EXPECT_TRUE(a.IsOk()) << (a ? "" : a.Error().detail);
    return a ? a.Value() : rmat_t(3,3,0.0);
}

//--------------------------------------------------------------------------------------------------------------------
//  M_Sym
//--------------------------------------------------------------------------------------------------------------------
// Tight convergence (== the old M_Sym RunHF/RunDFT SCFParams): drives Δρ/[F,D] to ~1e-9 so the
// symmetric and non-symmetric energies agree to the 1e-6 invariance tolerance.  (M_Sym's `tight`.)
// No Δ[F,D] gate (retired as a default, CLAUDE.md): on the converged XC mesh (2026-10-31) [F,D] settles at ~1e-8 with 1e-8
// wobble, so Δ[F,D] < 1e-9 was never met and the DFT runs hit the cap with Δρ/N 1e-9 and [F,D] 7e-9 -- both gates met.
inline const SCFParams kSymTight = {.NMaxIter = 60, .MinΔρPerElectron = 1e-7, .MinVirial = 1e2,
                                    .MinFD = 2e-8, .StartingRelaxRo = 0.5, .MergeTol = 1e-4, .Verbose = false};

// One converged run through the facade.  symmetry=true SALC-blocks the (Cartesian PG) basis; everything
// else is identical between the two, so any energy difference is a SALC-transform error.  (M_Sym's `Run`.)
EnergyBreakdown RunSymCase(const Molecule& mol, Model model, SpinGroup pol, bool symmetry,
                           Angular angular = Angular::Cartesian)
{
    // The facade's default seed (auto SAD for DFT, CoreGuess for HF) -- the SAD polarized-DFT path is now
    // robust (FittedVxcPol handles the spin-agnostic seed; see DZVP_H2O.Xalpha_Pol_eqUnPol).  This is an
    // invariance test anyway, so the converged energy is seed-independent.
    RunOptions o{.spin=pol, .model=model, .imposeSymmetry=symmetry, .scf=kSymTight, .molecule={.basis="dzvp", .angular=angular}};
    // The claim is symmetric == non-symmetric ON ONE MESH, so it needs no converged mesh: the DFT runs keep the old 12-direction
    // one (MHL 30 / Lebedev 5).  On the converged default (80 / 29, 2026-10-31) the four SALC DFT runs cost 107 s + 175 s.
    MoleculeQuadratureMesh(o).nRadial=30; MoleculeQuadratureMesh(o).angularDegree=5;
    // The Hartree is STATED as the A1_coul fit, which no mesh reaches: the δ default (user ruling 2026-11-22) puts the Hartree on this
    // 12-direction mesh, where the SCF does not converge (Δρ/N 0.3 at the cap).
    if (model!=Model::HF) o.coulomb.auxBasis="A1_coul";
    auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(mol, o)).TakeValue();
    EXPECT_TRUE(calc->Converge());    // on the setup's tight scf (the invariance tolerance)
    return calc->EnergyTerms();
}

//! Xalpha water, symmetric vs non-symmetric (DZVP_H2O.RIJ_Xalpha_Imp[_Pol]_eqFree).  (xalpha defaults to 0.7, == the scaffold's
//! RunDFT alpha; the facade auto-runs DFT with DIIS-from-start.)
void CheckWaterDFT(SpinGroup pol, double tol)
{
    const Molecule water = qchem::StructureData::GetMolecule("H2O");
    EnergyBreakdown ebRef = RunSymCase(water, Model::Xalpha, pol, false);
    EnergyBreakdown ebSym = RunSymCase(water, Model::Xalpha, pol, true);
    EXPECT_NEAR(ebSym.GetTotalEnergy(), ebRef.GetTotalEnergy(), tol) << "DFT symmetric == non-symmetric";
}

//! HF water, symmetric vs non-symmetric, plus physical sanity (DZVP_H2O.HF_Imp[_Pol]_eqFree).
void CheckWaterHF(SpinGroup pol)
{
    const Molecule water = qchem::StructureData::GetMolecule("H2O");
    EnergyBreakdown ebRef = RunSymCase(water, Model::HF, pol, false);
    EnergyBreakdown ebSym = RunSymCase(water, Model::HF, pol, true);

    EXPECT_NEAR(ebSym.GetTotalEnergy(), ebRef.GetTotalEnergy(), 1e-6) << "symmetric == non-symmetric";
    // physical sanity (water HF/DZVP): total energy near -76 Ha, virial 2+V/K near 0.
    EXPECT_NEAR(ebRef.GetTotalEnergy(), -76.0, 0.5);
    EXPECT_NEAR(ebRef.GetVirial(), -2.0, 0.02) << "virial 2+V/K should be ~0 at the HF minimum";
}

//! Spherical HF water, symmetric vs non-symmetric (DZVP_H2O.Sph_HF_Imp[_Pol]_eqFree).
void CheckWaterHFSpherical(SpinGroup pol)
{
    const Molecule water = qchem::StructureData::GetMolecule("H2O");
    EnergyBreakdown ebRef = RunSymCase(water, Model::HF, pol, false, Angular::Spherical);
    EnergyBreakdown ebSym = RunSymCase(water, Model::HF, pol, true,  Angular::Spherical);
    EXPECT_NEAR(ebSym.GetTotalEnergy(), ebRef.GetTotalEnergy(), 1e-6) << "spherical: symmetric == non-symmetric";
    EXPECT_NEAR(ebRef.GetTotalEnergy(), -76.0, 0.5) << "physical sanity (water HF ~ -76 Ha)";
}

//! A moved water, HF symmetric vs non-symmetric, and equal to the canonical -76.0229 (DZVP_H2O.HF_Imp_eq{Translated,Rotated,...}).
void CheckMovedWaterHF(const Molecule& mol)
{
    EnergyBreakdown ebRef = RunSymCase(mol, Model::HF, SpinGroup::UnPolarized, false);
    EnergyBreakdown ebSym = RunSymCase(mol, Model::HF, SpinGroup::UnPolarized, true);

    EXPECT_NEAR(ebSym.GetTotalEnergy(), ebRef.GetTotalEnergy(), 1e-6) << "symmetric == non-symmetric";
    EXPECT_NEAR(ebSym.GetTotalEnergy(), -76.022903, 1e-4) << "invariant under rigid rotation/translation";
}

//--------------------------------------------------------------------------------------------------------------------
//  M_Calculation
//--------------------------------------------------------------------------------------------------------------------
//! HF with a STATED Shared fill from the SAD and the core-guess seeds: both reach the shared singlet -149.2962220 (the DZVP_O2 Shared tests).
void ExpectO2SharedFromBothSeeds(const Molecule& o2, bool symmetry)
{
    SCFParams shared; shared.DegenerateLevels=SCFParams::DegenerateLevelFill::Shared;
    for (auto seed : {qchem::ChargeDensity::SeedStrategy::SAD, qchem::ChargeDensity::SeedStrategy::CoreGuess})
    {
        auto calc=MoleculeCalculation::Prepare(MoleculeSetup::Resolve(o2, {.model=Model::HF, .imposeSymmetry=symmetry, .seed=seed, .scf=shared, .molecule={.basis="dzvp"}})).TakeValue(); (void)calc->Converge();
        ASSERT_TRUE(calc->Result());
        EXPECT_NEAR(calc->Energy(), -149.2962220, 1e-6)
            << (seed==qchem::ChargeDensity::SeedStrategy::SAD ? "SAD" : "core") << " seed: the shared state, not the broken -149.5438874";
    }
}

//! A per-process temp path for a saved state (the SAVE / RESTART tests).
std::string StatePath(const std::string& leaf)
{
    return (std::filesystem::path(testing::TempDir())/(std::to_string(::getpid())+"_"+leaf)).string();
}

//! A restart's iterates, as its observer sees them (the first one is the claim: CLAUDE.md, pin a restart's FIRST iterate).
struct Iterates
{
    std::vector<double> E;
    MoleculeCalculation::Observer Sink() {return [this](const qchem::SCFIterator::IterationRow& r){ E.push_back(r.eb.GetTotalEnergy()); };}
};

} // namespace qchem::tests
