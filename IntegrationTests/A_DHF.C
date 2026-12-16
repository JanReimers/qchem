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
import qchem.SCFIterator;            // SCFParams, EnergyBreakdown
import qchem.PeriodicTable;          // RelativeError, RelativeDHFError (Z-keyed oracle)
import qchem.Orbitals;              // Orbital, TOrbital
import qchem.Structure;             // Structure
import qchem.Mesh;                  // qcMesh::Mesh / MeshParams
import qchem.Symmetry.Atom.Spherical;    // Symmetry::Atom::Getκ (pick p1/2 vs p3/2)
import qchem.Symmetry.Spin;         // Spin
import qchem.Types;                 // Vector3D
import qchem.Structure.MeshFactory;   // MakeMesh: the geometry's mesh, by overload on its concrete type (V-MESH-FACTORY step 4)
using namespace qchem;

using std::cout;
using std::endl;
using enum BasisSetAccuracy;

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

//
//  Slater functions: non-relativistic hydrogenic ion (single electron) -- exact E = -Z^2/2.
//
// NAMED AS PLAIN <Basis>_<Ion> TESTS (the test grammar, lane G 2026-12-15): HF polarized is A_HF_P's `Pol` fixture, and gtest keys a
// fixture by name, so these one-electron ions (Z, charge Z-1: the element symbol with _q<charge>) are written out.
static void HydrogenicIon(int Z)
{
    int N=21;
    if (Z>12) N=35;
    if (Z>50) N=40;
    // PIVOTED Cholesky at its default floor keeps all N functions (pivot floor n.eps) yet factors S, cond(S) ~ 1e15, stably: plain
    // Cholesky left [F,D] scattering 7e-4..4e-3 at Z = 60, on the Z.1e-5 gate (OpenWork_History5 "Nd59+ [F,D] gate"), and Auto's
    // canonical trim meets the gate but drops 13 modes and 4 uHa (2e-9 relative) of the exact -Z^2/2.
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(Z, Z-1, {.spin=SpinGroup::Polarized, .model=Model::HF, .ortho=qchem::CholeskyPivoted, .scf=// keep the wide even-tempered basis whole (no truncation)
        {.NMaxIter = 20, .MinΔρPerElectron = Z*1e-4, .MinFD = Z*1e-5, .StartingRelaxRo = 1.0, .MergeTol = 1e-4, .Verbose = true}, .atom={.type=AtomType::Slater, .N=N, .emin=Z/20., .emax=Z*Z*5.}})).TakeValue(); (void)calc->Converge();
    // One electron: J and K cancel, so F is D-independent and the first real diagonalization is exact -- but the SCF must still
    // CONFIRM it on its own gates (it used to stop at NMaxIter 2 behind a Δ[F,D] gate it could not meet: user 2026-10-29).
    ASSERT_TRUE(calc->IsConverged());
    EXPECT_LT(RelativeError(calc->Energy(), -0.5*Z*Z), 4e-12);
}
TEST(SL_H, Pol_IsHydrogenic) { HydrogenicIon(1); }
#ifndef DEBUG
TEST(SL_Ca_q19, Pol_IsHydrogenic)  { HydrogenicIon(20); }
TEST(SL_Nd_q59, Pol_IsHydrogenic)  { HydrogenicIon(60); }
TEST(SL_Rn_q85, Pol_IsHydrogenic)  { HydrogenicIon(86); }
TEST(SL_Fm_q99, Pol_IsHydrogenic)  { HydrogenicIon(100); }
#endif

//
//  Dirac-E1 hydrogenic ion: lowest 1s1/2 eigenvalue and total energy vs the analytic Dirac Enk.
//
static void DiracLevel_SLRKB(int Z)
{
    int N=23;
    if (Z>12) N=26;
    if (Z>50) N=40;
    // DHF wave functions have a weak singularity at the origin -- very large exponents (emax) mock it.
    double alpha=.05,beta=1.55;
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(Z, Z-1, {.spin=SpinGroup::Polarized, .model=Model::DE1, .scf={.NMaxIter = 5, .MinΔρPerElectron = Z*1e-5, .MinVirial = 3e-5, .MinFD = Z*1e-6, .StartingRelaxRo = Z<40 ? 0.5 : 0.3, .MergeTol = 1e-7, .Verbose = false}, .atom={.type=AtomType::Slater_RKB, .N=N, .emin=alpha, .emax=alpha*pow(beta,N-1)}})).TakeValue(); (void)calc->Converge();

    auto qns=calc->GetIrreps(Spin::Up);
    cout << qns[0] << endl;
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

//
//  Gaussian functions: relativistic hydrogenic ion.
//
static void DiracLevel_SGRKB(int Z)
{
    int N=32;
    double alpha=0.01,beta=1.8;
    if (Z>=20) { N=38; beta=2; }
    if (Z>=60) { N=48; beta=2; }
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(Z, Z-1, {.spin=SpinGroup::Polarized, .model=Model::DE1, .ortho=Ortho::Cholesky, .scf={.NMaxIter = 5, .MinΔρPerElectron = Z*1e-5, .MinVirial = 3e-5, .MinFD = Z*1e-6, .StartingRelaxRo = Z<40 ? 0.5 : 0.3, .MergeTol = 1e-7, .Verbose = true}, .atom={.type=AtomType::Gaussian_RKB, .N=N, .emin=alpha, .emax=alpha*pow(beta,N-1)}})).TakeValue(); (void)calc->Converge();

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
// The test grammar's parameterized atom form: fixture = the axis point (DE1 polarized), prefix = the kinetically balanced basis,
// parameter = the one-electron ion (its element symbol, _q<charge> for Z > 1).  Each basis keeps its own even-tempered pool.
struct DE1Case { AtomType type; int Z; };
static std::string IonName(const testing::TestParamInfo<DE1Case>& i)
{ return thePeriodicTable().GetSymbol(i.param.Z) + (i.param.Z>1 ? "_q"+std::to_string(i.param.Z-1) : std::string()); }
// What ctest NAMES the case: CMake's pretty values take the printed parameter, and a struct prints as its raw bytes without this.
static void PrintTo(const DE1Case& c, std::ostream* os) { *os << IonName({c, 0}); }
static std::vector<DE1Case> DE1Ions(AtomType t)
{ std::vector<DE1Case> v; for (int Z : {1,20,60,86,100}) v.push_back({t, Z}); return v; }
class DE1_Pol : public ::testing::TestWithParam<DE1Case> {};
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
double S12g(double r,double alpha)
{
    if (alpha==0.0) return exp(-r)/Pi12;
    double a2=alpha*alpha;
    double g=sqrt(1.0-a2*1.0);
    double n=FourPi*tgamma(2*g+1.)/pow(2.,2.*g+1.);
    return pow(r,g-1.0)*exp(-r)/sqrt(n);
}

using qchem::Orbitals::TOrbital;

std::tuple<double,double,double> Integrate(const qchem::Orbitals::Orbital* o, const Structure& cl, double alpha)
{
    const TOrbital<double>* to=dynamic_cast<const TOrbital<double>*>(o);
    qcMesh::Mesh m = MakeMesh(dynamic_cast<const Atom&>(cl), /* a test may name the concrete geometry */ {.radial=qcMesh::RadialKind::MHL, .nRadial=200, .mhl_m=3,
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
    cout.precision(5);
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

TEST(SG_H, E1_TheOrbitalIsHydrogenic)
{
    int N=40;
    double alpha=0.010,beta=1.6;
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(1, 0, {.spin=SpinGroup::UnPolarized, .model=Model::E1, .scf={.NMaxIter = 5, .MinΔρPerElectron = 1e-5, .MinVirial = 3e-5, .MinFD = 1e-6, .StartingRelaxRo = 0.5, .MergeTol = 1e-7, .Verbose = true}, .atom={.type=AtomType::Gaussian, .N=N, .emin=alpha, .emax=alpha*pow(beta,N-1)}})).TakeValue(); (void)calc->Converge();

    auto qns=calc->GetIrreps(Spin::None);
    const auto* orb0=calc->GetOrbital(0,qns[0]);
    double n1,n_expected,idphi;
    std::tie(n1,n_expected,idphi)=Integrate(orb0,calc->GetStructure(),0.0);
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
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(1, 0, {.spin=SpinGroup::Polarized, .model=Model::DE1, .scf={.NMaxIter = 5, .MinΔρPerElectron = Z*1e-5, .MinVirial = 3e-5, .MinFD = Z*1e-6, .StartingRelaxRo = Z<40 ? 0.5 : 0.3, .MergeTol = 1e-7, .Verbose = true}, .atom={.type=AtomType::Gaussian_RKB, .N=N, .emin=alpha, .emax=alpha*pow(beta,N-1)}})).TakeValue(); (void)calc->Converge();

    auto qns=calc->GetIrreps(Spin::Up);
    const auto* orb0=calc->GetOrbital(0,qns[0]);
    double n1,n_expected,idphi;
    std::tie(n1,n_expected,idphi)=Integrate(orb0,calc->GetStructure(),1/c_light);
    EXPECT_NEAR(n1,1,1e-2); //Calculated orbital is not well normalized
    EXPECT_NEAR(n_expected,1,1e-14); //Analytic orbital is well normalized.
    EXPECT_NEAR(idphi,0.0,1e-13); //Integrated delta.
    EXPECT_NEAR(calc->TotalCharge(),1.0,1e-12);   // ~machine-eps; 1e-12 tolerates BLAS-impl roundoff (OpenBLAS vs netlib)
}

TEST(SLRKB_H, DE1_Pol_TheOrbitalIsDiracHydrogenic)
{
    size_t N=37;
    double alpha=.04,beta=1.32;
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(1, 0, {.spin=SpinGroup::Polarized, .model=Model::DE1, .scf={.NMaxIter = 5, .MinΔρPerElectron = 1e-5, .MinVirial = 3e-5, .MinFD = 1e-6, .StartingRelaxRo = 0.5, .MergeTol = 1e-7, .Verbose = false}, .atom={.type=AtomType::Slater_RKB, .N=int(N), .emin=alpha, .emax=alpha*pow(beta,N-1)}})).TakeValue(); (void)calc->Converge();

    auto qns=calc->GetIrreps(Spin::Up);
    const auto* orb0=calc->GetOrbital(0,qns[0]);
    double n1,n_expected,idphi;
    std::tie(n1,n_expected,idphi)=Integrate(orb0,calc->GetStructure(),1/c_light);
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
struct DHFCase { AtomType type; BasisSetAccuracy acc; int Z; std::optional<double> virial; };
static std::string DHFName(const testing::TestParamInfo<DHFCase>& i) { return thePeriodicTable().GetSymbol(i.param.Z); }
static void PrintTo(const DHFCase& c, std::ostream* os) { *os << DHFName({c, 0}); }
static std::vector<DHFCase> DHFAtoms(AtomType t, BasisSetAccuracy a, std::optional<double> virial)
{ std::vector<DHFCase> v; for (int Z : {2,4,10}) v.push_back({t, a, Z, virial}); return v; }
class DHF : public ::testing::TestWithParam<DHFCase> {};
TEST_P(DHF, MatchesTheDHFTable)
{
    const DHFCase c=GetParam();
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(c.Z, 0, {.spin=SpinGroup::UnPolarized, .model=Model::DHF, .scf={.NMaxIter = 50, .MinΔρPerElectron = 1e-5, .MinVirial = c.virial, .MinFD = 1e-6, .StartingRelaxRo = 0.5, .MergeTol = 1e-7, .Verbose = true}, .atom={.type=c.type, .basisPool=c.acc}})).TakeValue(); (void)calc->Converge();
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
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(5, 0, {.spin=SpinGroup::Polarized, .model=Model::DHF, .scf={.NMaxIter = 50, .MinΔρPerElectron = 1e-5, .MinVirial = 3e-5, .MinFD = 1e-6, .StartingRelaxRo = 0.5, .MergeTol = 1e-7, .Verbose = true}, .atom={.type=AtomType::Slater_RKB, .basisPool=Medium}})).TakeValue(); (void)calc->Converge();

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
    auto calc=AtomCalculation::Prepare(AtomSetup::Resolve(54, 0, {.spin=SpinGroup::UnPolarized, .model=Model::DHF, .scf={.NMaxIter = 50, .MinΔρPerElectron = 1e-5, .MinVirial = std::nullopt, .MinFD = 1e-6, .StartingRelaxRo = 0.3, .MergeTol = 1e-7, .Verbose = true}, .atom={.type=AtomType::Slater_RKB, .basisPool=Medium}})).TakeValue(); (void)calc->Converge();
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
