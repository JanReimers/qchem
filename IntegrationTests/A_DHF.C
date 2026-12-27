// File A_DHF.C  Atom Dirac-Hartree-Fock tests (facade-driven).
//
// Migrated off the QchemTester/TestDiracAtom scaffold onto qchem::AtomCalculation (retire
// QchemTester::Init).  Same RKB bases, per-Z SCFParams, and oracle / hydrogenic / fine-structure checks;
// anchors unchanged.  The orbital-level diagnostics (eigenvalues, kappa, small-component normalization)
// use the facade's GetIrreps/GetOrbital/GetStructure accessors.
#include "gtest/gtest.h"
#include <optional>   // std::nullopt: an OFF SCF gate
#include <iostream>
#include <iomanip>
#include <tuple>
#include <cmath>
import qchem.AtomCalculation;        // AtomCalculation, AtomType, BasisSetAccuracy, Model, SpinGroup
import qchem.Constants;   // c_light
import qchem.SCFIterator;            // SCFParams, EnergyBreakdown
import qchem.Oracle;                 // RelativeError, RelativeDHFError (Z-keyed oracle)
import qchem.Orbitals;              // Orbital, TOrbital
import qchem.Structure;             // Structure
import qchem.Mesh;                  // qcMesh::Mesh / MeshParams
import qchem.Symmetry.Atom.Spherical;    // Symmetry::Atom::Getκ (pick p1/2 vs p3/2)
import qchem.Symmetry.Spin;         // Spin
import qchem.Types;                 // Vector3D
import qchem.Structure.MeshFactory;   // MakeMesh: the geometry's mesh, by overload on its concrete type (V-MESH-FACTORY step 4)
import qchem.Policy;                  // policy::Rows: the MinimumCheck row (M7)
import qchem.Reporting;               // report::Run, CurrentRunReport
import qchem.Tests.AtomHarness;      // HydrogenicIon, DiracLevel_*, the DE1/DHF cases and fixtures, IntegrateAgainstHydrogenic
using namespace qchem;

using std::cout;
using std::endl;
using enum BasisSetAccuracy;
using namespace qchem::tests;

//
//  Slater functions: non-relativistic hydrogenic ion (single electron) -- exact E = -Z^2/2.
//
// NAMED AS PLAIN <Basis>_<Ion> TESTS (the test grammar, lane G 2026-12-15): HF polarized is A_HF_P's `Pol` fixture, and gtest keys a
// fixture by name, so these one-electron ions (Z, charge Z-1: the element symbol with _q<charge>) are written out.
TEST(SL_H, Pol_IsHydrogenic) { HydrogenicIon(1); }
#ifndef DEBUG
TEST(SL_Ca_q19, Pol_IsHydrogenic)  { HydrogenicIon(20); }
TEST(SL_Nd_q59, Pol_IsHydrogenic)  { HydrogenicIon(60); }
TEST(SL_Rn_q85, Pol_IsHydrogenic)  { HydrogenicIon(86); }
TEST(SL_Fm_q99, Pol_IsHydrogenic)  { HydrogenicIon(100); }
#endif

// The test grammar's parameterized atom form: fixture = the axis point (DE1 polarized), prefix = the kinetically balanced basis,
// parameter = the one-electron ion (its element symbol, _q<charge> for Z > 1).  Each basis keeps its own even-tempered pool.
TEST_P(DE1_Pol, MatchesTheDiracLevel)
{
    const DE1Case c=GetParam();
    if (c.type==AtomType::Slater_RKB) DiracLevel_SLRKB(c.Z); else DiracLevel_SGRKB(c.Z);
}
INSTANTIATE_TEST_SUITE_P(SLRKB, DE1_Pol, ::testing::ValuesIn(DE1Ions(AtomType::Slater_RKB)),   IonName);
INSTANTIATE_TEST_SUITE_P(SGRKB, DE1_Pol, ::testing::ValuesIn(DE1Ions(AtomType::Gaussian_RKB)), IonName);

//
//  Orbital-shape diagnostics: sample the 1s orbital on a fine mesh and compare to the analytic shape.
//
TEST(SG_H, E1_TheOrbitalIsHydrogenic)
{
    int N=40;
    double alpha=0.010,beta=1.6;
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(1, 0, {.spin=SpinGroup::UnPolarized, .model=Model::E1, .scf={.NMaxIter = 5, .MinΔρPerElectron = 1e-5, .MinVirial = 3e-5, .MinFD = 7e-7, .StartingRelaxRo = 0.5, .MergeTol = 1e-7, .Verbose = true}, .atom={.type=AtomType::Gaussian, .N=N, .emin=alpha, .emax=alpha*pow(beta,N-1)}})).TakeValue(); (void)calc->Converge();

    auto qns=calc->GetIrreps(Spin::None);
    const auto* orb0=calc->GetOrbital(0,qns[0]);
    double n1,n_expected,idphi;
    std::tie(n1,n_expected,idphi)=IntegrateAgainstHydrogenic(orb0,calc->GetStructure(),0.0);
    EXPECT_NEAR(n1,1,1e-14);
    EXPECT_NEAR(n_expected,1,1e-14);
    EXPECT_NEAR(idphi,0.0,1e-14); //Integrated delta.
    EXPECT_NEAR(calc->TotalCharge(),1.0,1e-14);
}

TEST(SGRKB_H, DE1_Pol_TheOrbitalIsDiracHydrogenic)
{
    int Z=1;
    int N=32;
    double alpha=0.010,beta=1.6;
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(1, 0, {.spin=SpinGroup::Polarized, .model=Model::DE1, .scf={.NMaxIter = 5, .MinΔρPerElectron = Z*1e-5, .MinVirial = 3e-5, .MinFD = Z*7e-7, .StartingRelaxRo = Z<40 ? 0.5 : 0.3, .MergeTol = 1e-7, .Verbose = true}, .atom={.type=AtomType::Gaussian_RKB, .N=N, .emin=alpha, .emax=alpha*pow(beta,N-1)}})).TakeValue(); (void)calc->Converge();

    auto qns=calc->GetIrreps(Spin::Up);
    const auto* orb0=calc->GetOrbital(0,qns[0]);
    double n1,n_expected,idphi;
    std::tie(n1,n_expected,idphi)=IntegrateAgainstHydrogenic(orb0,calc->GetStructure(),1/c_light);
    EXPECT_NEAR(n1,1,1e-2); //Calculated orbital is not well normalized
    EXPECT_NEAR(n_expected,1,1e-14); //Analytic orbital is well normalized.
    EXPECT_NEAR(idphi,0.0,1e-13); //Integrated delta.
    EXPECT_NEAR(calc->TotalCharge(),1.0,1e-12);   // ~machine-eps; 1e-12 tolerates BLAS-impl roundoff (OpenBLAS vs netlib)
}

TEST(SLRKB_H, DE1_Pol_TheOrbitalIsDiracHydrogenic)
{
    size_t N=37;
    double alpha=.04,beta=1.32;
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(1, 0, {.spin=SpinGroup::Polarized, .model=Model::DE1, .scf={.NMaxIter = 5, .MinΔρPerElectron = 1e-5, .MinVirial = 3e-5, .MinFD = 7e-7, .StartingRelaxRo = 0.5, .MergeTol = 1e-7, .Verbose = false}, .atom={.type=AtomType::Slater_RKB, .N=int(N), .emin=alpha, .emax=alpha*pow(beta,N-1)}})).TakeValue(); (void)calc->Converge();

    auto qns=calc->GetIrreps(Spin::Up);
    const auto* orb0=calc->GetOrbital(0,qns[0]);
    double n1,n_expected,idphi;
    std::tie(n1,n_expected,idphi)=IntegrateAgainstHydrogenic(orb0,calc->GetStructure(),1/c_light);
    EXPECT_NEAR(n1,1,1e-2);
    EXPECT_NEAR(n_expected,1,1e-14);
    EXPECT_NEAR(idphi,0.0,1e-12); //Integrated delta.
    EXPECT_NEAR(calc->TotalCharge(),1.0,1e-12);   // ~machine-eps; 1e-12 tolerates BLAS-impl roundoff (OpenBLAS vs netlib)
}

//
// Neutral closed-shell atom DHF ground state (spin unpolarized) vs the periodic-table total energy.
//
// The test grammar's parameterized atom form: fixture = the axis point (DHF), prefix = the kinetically balanced basis and its pool tier.
// The Slater pool keeps its virial gate; the Gaussian one has none (on a finite RKB basis the virial measures completeness).
TEST_P(DHF, MatchesTheDHFTable)
{
    const DHFCase c=GetParam();
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(c.Z, 0, {.spin=SpinGroup::UnPolarized, .model=Model::DHF, .scf={.NMaxIter = 50, .MinΔρPerElectron = 1e-5, .MinVirial = c.virial, .MinFD = 7e-7, .StartingRelaxRo = 0.5, .MergeTol = 1e-7, .Verbose = true}, .atom={.type=c.type, .basisPool=c.acc}})).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->IsConverged());
    EXPECT_LT(fabs(RelativeDHFError(calc->Energy(), c.Z)), 5e-3); // Low-accuracy basis; Ne (Z=10) known gap
}
INSTANTIATE_TEST_SUITE_P(SLRKB_Medium, DHF, ::testing::ValuesIn(DHFAtoms(AtomType::Slater_RKB,   Medium, 3e-5)),         DHFName);
INSTANTIATE_TEST_SUITE_P(SGRKB_Low,    DHF, ::testing::ValuesIn(DHFAtoms(AtomType::Gaussian_RKB, Low,    std::nullopt)), DHFName);

//
// Diagnostic: Boron 2p^1 polarized DHF -- the lone valence electron occupies 2p1/2 (κ=+1).
// Reference 2p1/2 = -0.30979.  (See the κ>0 exchange/kinetic notes in git history.)
//
TEST(SLRKB_B, DHF_Pol_Its2pHalfLevelMatchesTheTable)
{
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(5, 0, {.spin=SpinGroup::Polarized, .model=Model::DHF, .scf={.NMaxIter = 50, .MinΔρPerElectron = 1e-5, .MinVirial = 3e-5, .MinFD = 7e-7, .StartingRelaxRo = 0.5, .MergeTol = 1e-7, .Verbose = true}, .atom={.type=AtomType::Slater_RKB, .basisPool=Medium}})).TakeValue(); (void)calc->Converge();

    const qchem::Orbitals::Orbital* o2p=nullptr;
    for (const auto& ir:calc->GetIrreps(Spin::Up))
        if (Symmetry::Atom::Getκ(ir.sym)==1) o2p=calc->GetOrbital(0,ir);
    ASSERT_NE(o2p,nullptr);
    double e2p=o2p->GetEigenEnergy();
    double ref=-0.30979; //periodic table 2p- for Boron
    cout << std::setprecision(8) << "B 2p1/2: computed=" << e2p << "  ref=" << ref
         << "  ratio=" << e2p/ref << endl;
    EXPECT_NEAR(e2p,ref,0.02);
}

//
// Fine-structure: Xe 5p1/2 vs 5p3/2 splitting (κ>0 small-component nuclear term).
// reference 5p1/2=-0.4923, 5p3/2=-0.4395 (split 0.0528).
//
TEST(SLRKB_Xe, DHF_Its5pSpinOrbitSplitMatchesTheTable)
{
#ifdef DEBUG
    GTEST_SKIP() << "Xe DHF (54 electrons) is too slow for Debug; runs in Release only.";
#endif
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(54, 0, {.spin=SpinGroup::UnPolarized, .model=Model::DHF, .scf={.NMaxIter = 50, .MinΔρPerElectron = 1e-5, .MinVirial = std::nullopt, .MinFD = 2e-7, .StartingRelaxRo = 0.3, .MergeTol = 1e-7, .Verbose = true}, .atom={.type=AtomType::Slater_RKB, .basisPool=Medium}})).TakeValue(); (void)calc->Converge();
    ASSERT_TRUE(calc->IsConverged()) << "virial gate off: on a finite RKB basis it measures completeness, not convergence";

    // Valence 5p is the 4th occupied level (2p,3p,4p,5p) -> index 3 in each p irrep.
    const qchem::Orbitals::Orbital *p12=nullptr,*p32=nullptr;
    for (const auto& ir:calc->GetIrreps(Spin::Up))
    {
        if (Symmetry::Atom::Getκ(ir.sym)== 1) p12=calc->GetOrbital(3,ir);
        if (Symmetry::Atom::Getκ(ir.sym)==-2) p32=calc->GetOrbital(3,ir);
    }
    ASSERT_NE(p12,nullptr); ASSERT_NE(p32,nullptr);
    double e12=p12->GetEigenEnergy(), e32=p32->GetEigenEnergy();
    double split=e32-e12, ref=-0.4395-(-0.4923); //=0.0528, 5p1/2 more bound
    cout << std::setprecision(8) << "Xe 5p1/2=" << e12 << " 5p3/2=" << e32
         << " split=" << split << " ref=" << ref << endl;
    EXPECT_GT(split,0.0);                 //5p1/2 more bound than 5p3/2
    EXPECT_NEAR(split,ref,0.2*ref);       //within 20% of the reference splitting
}

// M7: a four-component state is a MINIMAX (rotations into the negative-energy states lower E by ~2c^2), so the minimum check says so and
// does not judge it.
TEST(SLRKB_B, DHF_Pol_TheMinimumCheckSaysADiracStateIsNotChecked)
{
    qchem::report::Run run("B DHF minimum check");
    auto calc=qchem::AtomCalculation::Prepare(qchem::AtomSetup::Resolve(5, 0, {.spin=qchem::SpinGroup::Polarized, .model=qchem::Model::DHF, .scf={.NMaxIter = 50, .MinΔρPerElectron = 1e-5, .MinVirial = 3e-5, .MinFD = 7e-7, .StartingRelaxRo = 0.5, .MergeTol = 1e-7}, .atom={.type=qchem::AtomType::Slater_RKB, .basisPool=qchem::BasisSetAccuracy::Medium}})).TakeValue();
    ASSERT_TRUE(calc->Converge());
    const auto rows=qchem::policy::Rows(qchem::report::CurrentRunReport(), "MinimumCheck");
    ASSERT_EQ(rows.size(), 1u);
    EXPECT_EQ(rows[0]["detail"]["verdict"], "not checked");
    EXPECT_NE(rows[0]["reason"].get<std::string>().find("minimax"), std::string::npos);
}
