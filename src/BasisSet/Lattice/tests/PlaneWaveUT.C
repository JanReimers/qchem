// file: PlaneWaveUT.C  Empty-lattice (free-electron) validation of the plane-wave basis set.
//
// Milestone 1 of doc/OldPlans/PlaneWavePlan.md: with V_ext = 0 the band energies are exactly
// 1/2 |k+G|^2.  We build the PW basis for a cubic cell at several k-points, diagonalise
// H = 1/2 * Kinetic() (V=0), and compare the eigenvalues to the analytic free-electron
// ladder computed independently (cubic: B = (2 pi / a) I, so |k+G| = (2 pi/a)|k_frac+m|).

#include <vector>
#include <algorithm>
#include <cmath>
#include <complex>
#include <functional>
#include "gtest/gtest.h"

import qchem.BasisSet.PlaneWave.PlaneWave_IBS;
import qchem.Constants;   // Pi
import qchem.Mesh.RasterGrid;   // qcMesh::RasterGridRegistry: the test is its own point (S3b)
import qchem.BasisSet.Orbital_1E_IBS;        // the derivative methods on the 1E faces (GeometryOptimizationPlan §13.2)
import qchem.BasisSet.Orbital_PP_IBS;        // the species-field / projector pullbacks (the structure-factor force)
import qchem.Structure;                       // Molecule, Site (the atoms a pullback is sized to)
import qchem.BasisSet.Lattice.BandStructure;  // THE SolveBands (V1.21: this file no longer keeps its own)
import qchem.BasisSet.G_FieldEvaluator;      // G_PoissonKernel / G_RasterTransform -- the fit basis's G-space seams
import qchem.Mesh;                            // qcMesh::MeshParams (the fit-basis factory's argument)
import qchem.Pseudopotential.GTH_Potentials;   // GetGTH (H, Si pseudopotentials from the database)
import qchem.Lattice_3D;     // UnitCell, Lattice_3D, ReciprocalLattice
import qchem.Types;
import qchem.Blaze;
import qchem.Math.SolidHarmonics;   // SphericalLMultiplet (the +U set's harmonic convention, the reference side of the PW-3 gates)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
using namespace qchem;

using BasisSet::PlaneWave::PlaneWave_IBS;
using Pseudopotential::LocalPotential;
using Pseudopotential::BareCoulomb;
using Pseudopotential::GaussianSmearedNucleus;
using Pseudopotential::HGH_LocalPotential;
using Pseudopotential::SeparablePotential;
using Pseudopotential::GaussianProjector;
using Pseudopotential::HGH_SeparablePotential;
using Pseudopotential::GetGTH;
using Pseudopotential::GTH_PP;

namespace
{

// Analytic free-electron eigenvalues for a CUBIC cell of edge a, k-point kIndex/N and cutoff Ecut.
// Independent of the basis-set code: B = (2 pi / a) I, |k+G|^2 = (2 pi/a)^2 |k_frac + m|^2.
std::vector<double> FreeElectronReference(double a, ivec3_t N, ivec3_t kIndex, double Ecut)
{
    double b=2*Pi/a;
    rvec3_t kf(kIndex.x/double(N.x), kIndex.y/double(N.y), kIndex.z/double(N.z));
    int mMax=int(std::ceil((std::sqrt(2*Ecut)+b*std::sqrt(kf*kf))/b))+1;
    std::vector<double> e;
    for (int mx=-mMax; mx<=mMax; mx++)
    for (int my=-mMax; my<=mMax; my++)
    for (int mz=-mMax; mz<=mMax; mz++)
    {
        rvec3_t kG=(kf+ivec3_t(mx,my,mz))*b;   // (k+G) Cartesian
        double E=0.5*(kG*kG);
        if (E<Ecut) e.push_back(E);
    }
    std::sort(e.begin(),e.end());
    return e;
}

// Diagonalise H = 1/2 * Kinetic + V and return the SORTED eigenvalues (V optional / nullptr for V=0).
//
// ★ V1.21 (2026-09-09): THE DUPLICATE IS GONE.  This file used to carry its own copy of the band solve —
// and it was not even the same solve: it forced S=I and kept only the DIAGONAL of the kinetic, i.e. it
// hard-coded two facts about plane waves into a routine that already exists, lineage-agnostic, one
// directory up (`qchem.BasisSet.Lattice.BandStructure`).  What survives here is the V=nullptr
// convenience and the ascending sort these tests compare against; the algebra is the library's.
std::vector<double> SolveBands(const PlaneWave_IBS& pw, const chmat_t* V=nullptr)
{
    const size_t n=pw.GetNumFunctions();
    const chmat_t zero(n);                      // V=0
    const rvec_t e=BasisSet::Lattice::SolveBands(pw, V ? *V : zero);

    std::vector<double> ev;                     // blaze iterators don't satisfy std iterator traits
    for (size_t i=0;i<e.size();i++) ev.push_back(e[i]);
    std::sort(ev.begin(),ev.end());
    return ev;
}

class PlaneWaveTests : public ::testing::Test {};

// At each k-point the PW bands must reproduce the exact free-electron ladder.
void CheckKPoint(double a, ivec3_t N, ivec3_t kIndex, double Ecut)
{
    UnitCell cell(a);
    Lattice_3D lat(cell,N);
    PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(),N,kIndex,Ecut);

    std::vector<double> ref=FreeElectronReference(a,N,kIndex,Ecut);
    ASSERT_EQ(pw.GetNumFunctions(),ref.size());          // same G-set

    // Overlap is the identity (plane waves are orthonormal over the cell).
    chmat_t S=pw.MakeOverlap();
    for (size_t i=0;i<pw.GetNumFunctions();i++)
    {
        EXPECT_NEAR(std::real(dcmplx(S(i,i))),1.0,1e-14);
        for (size_t j=i+1;j<pw.GetNumFunctions();j++) EXPECT_DOUBLE_EQ(std::norm(dcmplx(S(i,j))),0.0);
    }

    std::vector<double> bands=SolveBands(pw);
    ASSERT_EQ(bands.size(),ref.size());
    for (size_t i=0;i<ref.size();i++) EXPECT_NEAR(bands[i],ref[i],1e-10);
}

// Separable cubic cosine V = V0 (cos bx + cos by + cos bz), b = 2 pi / a.  Its only nonzero Fourier
// components are Vtilde(+/- b_i) = V0/2, i.e. Vtilde(dm) = V0/2 when dm is a unit step +/- e_i.
std::function<dcmplx(const ivec3_t&)> CosineVtilde(double V0)
{
    return [V0](const ivec3_t& dm)->dcmplx
    {
        return (dm.x*dm.x + dm.y*dm.y + dm.z*dm.z == 1) ? dcmplx(0.5*V0) : dcmplx(0.0);
    };
}

// Gamma-point hydrogen ground state for a given local potential: Z=1 nucleus at the cell origin,
// large-a isolation (flat bands => Gamma only suffices).
double HydrogenE0(double a, double Ecut, const LocalPotential& v, size_t* npw=nullptr)
{
    ivec3_t N(1,1,1);
    UnitCell cell(a);
    Lattice_3D lat(cell,N);
    PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(),N,ivec3_t(0,0,0),Ecut);
    if (npw) *npw=pw.GetNumFunctions();
    Atom H(1,rvec3_t(0,0,0));
    chmat_t V=pw.MakeSpeciesFieldMatrix(&H, v, qchem::BasisSet::FieldRange::Full, nullptr);
    std::vector<double> bands=SolveBands(pw,&V);
    return bands.front();
}

} // namespace

TEST_F(PlaneWaveTests, EmptyLatticeGamma)   { CheckKPoint(5.0, ivec3_t(4,4,4), ivec3_t(0,0,0), 8.0); }
TEST_F(PlaneWaveTests, EmptyLatticeOffGamma){ CheckKPoint(5.0, ivec3_t(4,4,4), ivec3_t(1,0,0), 8.0); }
TEST_F(PlaneWaveTests, EmptyLatticeOrthorhombicGamma)
{
    // Non-cubic edge would need the general B; keep cubic but a different edge to vary the ladder spacing.
    CheckKPoint(8.0, ivec3_t(2,2,2), ivec3_t(1,1,0), 4.0);
}

// --- Milestone 2.2: separable cosine potential (validates G-space potential assembly) -------------

// MakeOverlap must produce exactly the sparse cosine structure: V0/2 between G and G +/- b_i, else 0.
TEST_F(PlaneWaveTests, CosineMatrixStructure)
{
    double a=5.0, V0=0.3;
    ivec3_t N(4,4,4);
    UnitCell cell(a);
    Lattice_3D lat(cell,N);
    PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(),N,ivec3_t(0,0,0),8.0);

    auto Vtilde=CosineVtilde(V0);
    chmat_t V=pw.OverlapMatrix(Vtilde);
    size_t n=pw.GetNumFunctions();
    ASSERT_EQ(V.rows(),n);
    for (size_t i=0;i<n;i++)
    {
        EXPECT_DOUBLE_EQ(std::real(dcmplx(V(i,i))),0.0);   // cos has no G=0 component -> traceless
        for (size_t j=0;j<n;j++)
        {
            // V(i,j) must be Vtilde(m_i - m_j): nonzero (V0/2) iff the two plane waves differ by one b_i step.
            ivec3_t dm=pw.GetGIndex(i)-pw.GetGIndex(j);
            double expect=std::real(Vtilde(dm));
            EXPECT_DOUBLE_EQ(std::real(dcmplx(V(i,j))),expect);
            EXPECT_DOUBLE_EQ(std::imag(dcmplx(V(i,j))),0.0);
        }
    }
}

// The potential is traceless, so the eigenvalue sum is exactly the free-electron kinetic sum.
TEST_F(PlaneWaveTests, CosineTraceInvariant)
{
    double a=5.0, V0=0.5;
    ivec3_t N(4,4,4);
    UnitCell cell(a);
    Lattice_3D lat(cell,N);
    PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(),N,ivec3_t(1,0,0),8.0);

    chmat_t V=pw.OverlapMatrix(CosineVtilde(V0));
    std::vector<double> bands=SolveBands(pw,&V);

    chmat_t p2=pw.MakeKinetic();
    double kineticSum=0.0, bandSum=0.0;
    for (size_t i=0;i<pw.GetNumFunctions();i++) kineticSum += 0.5*std::real(dcmplx(p2(i,i)));
    for (double e:bands) bandSum += e;
    EXPECT_NEAR(bandSum,kineticSum,1e-9);
}

// V0 -> 0 must recover the empty-lattice ladder exactly (regression onto milestone 1).
TEST_F(PlaneWaveTests, CosineZeroRecoversEmptyLattice)
{
    double a=5.0, Ecut=8.0;
    ivec3_t N(4,4,4), k(1,0,0);
    UnitCell cell(a);
    Lattice_3D lat(cell,N);
    PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(),N,k,Ecut);

    chmat_t V=pw.OverlapMatrix(CosineVtilde(0.0));
    std::vector<double> bands=SolveBands(pw,&V);
    std::vector<double> ref=FreeElectronReference(a,N,k,Ecut);
    ASSERT_EQ(bands.size(),ref.size());
    for (size_t i=0;i<ref.size();i++) EXPECT_NEAR(bands[i],ref[i],1e-10);
}

// Physics cross-check: 2nd-order perturbation theory for the Gamma-point ground state.
// E0 ~ sum_{G!=0} |<G|V|0>|^2 / (0 - E_G) = 6 (V0/2)^2 / (-b^2/2) = -3 V0^2 / b^2 = -3 V0^2 a^2/(4 pi^2).
TEST_F(PlaneWaveTests, CosineGroundStatePerturbation)
{
    double a=5.0, V0=0.01;
    ivec3_t N(4,4,4);
    UnitCell cell(a);
    Lattice_3D lat(cell,N);
    PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(),N,ivec3_t(0,0,0),8.0);

    chmat_t V=pw.OverlapMatrix(CosineVtilde(V0));
    std::vector<double> bands=SolveBands(pw,&V);

    double E0_pt2 = -3.0*V0*V0*a*a/(4*Pi*Pi);
    EXPECT_NEAR(bands.front(),E0_pt2, 0.01*std::abs(E0_pt2)); // 1% -- higher-order PT is O(V0^4)
}

// --- Milestone 2.3: hydrogen, bare Coulomb (validates the nuclear structure-factor assembly) -------

// Exact check of the assembled potential: a single nucleus (Z=1) at the origin in a cubic cell of edge
// a gives V(dG) = -(4 pi / a^3)/|dG|^2.  The nearest-G coupling (|dG| = b = 2 pi/a) is exactly -1/(pi a).
TEST_F(PlaneWaveTests, HydrogenPotentialMatrixElement)
{
    double a=8.0;
    ivec3_t N(1,1,1);
    UnitCell cell(a);
    Lattice_3D lat(cell,N);
    PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(),N,ivec3_t(0,0,0),6.0);
    Atom H(1,rvec3_t(0,0,0));
    chmat_t V=pw.MakeNuclear(&H);

    size_t n=pw.GetNumFunctions();
    double nearest=-1.0/(Pi*a);     // expected coupling between G and G +/- b_i
    bool sawNearest=false;
    for (size_t i=0;i<n;i++)
    {
        EXPECT_DOUBLE_EQ(std::real(dcmplx(V(i,i))),0.0);   // diagonal (dG=0) dropped
        for (size_t j=0;j<n;j++)
        {
            ivec3_t dm=pw.GetGIndex(i)-pw.GetGIndex(j);
            int s=dm.x*dm.x+dm.y*dm.y+dm.z*dm.z;
            EXPECT_DOUBLE_EQ(std::imag(dcmplx(V(i,j))),0.0); // atom at origin -> real
            if (s==1) { EXPECT_NEAR(std::real(dcmplx(V(i,j))),nearest,1e-12); sawNearest=true; }
        }
    }
    EXPECT_TRUE(sawNearest);
}

// End-to-end: bare-Coulomb hydrogen converges toward -0.5 Ha FROM ABOVE, but only very slowly (the 1s
// cusp; see doc/OldPlans/PlaneWavePlan.md sec.2.3).  At these modest cutoffs E0 is far from -0.5, so the robust,
// cheap assertions are: (1) variational monotonicity -- more plane waves never raise the energy at fixed
// cell; (2) a bound state of the right order.  Observed (a=8): Ecut 4 -> -0.1364, 6 -> -0.1494.
TEST_F(PlaneWaveTests, HydrogenVariationalConvergence)
{
    double a=8.0;
    double E_low =HydrogenE0(a,4.0,BareCoulomb());
    double E_high=HydrogenE0(a,6.0,BareCoulomb());
    EXPECT_LT(E_high,E_low+1e-9);            // bigger basis (same H) cannot raise the variational energy
    EXPECT_LT(E_high,-0.05);                 // genuinely bound, attractive potential of the right order
    EXPECT_GT(E_high,-0.5);                  // still well above the exact -0.5 at this (cutoff, cell)
}

// --- Rung 1: Gaussian-smeared nucleus (local pseudopotential) -- the cusp is removed ---------------

// --- Real norm-conserving pseudopotential: HGH hydrogen (local; H has no core projectors) ----------

// HGH hydrogen is a REAL norm-conserving pseudopotential -- but a degenerate one: hydrogen has no core
// electrons to pseudize, so the PP carries no nonlocal projectors and its local part stays essentially
// the bare -Z/r (the erf only softens the large-G tail).  This pins that correct behaviour:
//  (1) the form factor tracks bare -4pi Z/G^2 at small G (the long-range Coulomb is preserved),
//  (2) it is strictly softer than bare at large G (the would-be core is pseudized),
//  (3) the ground state matches the bare-Coulomb result -- the no-core limit.
// The pseudopotential PAYOFF (a soft potential that converges far faster than all-electron) shows up for
// CORE-bearing elements, which also carry the nonlocal l-channel projectors -- the next rung of lineage A.
TEST_F(PlaneWaveTests, HGHHydrogenIsRealButCoreless)
{
    HGH_LocalPotential h=GetGTH("H","LDA").local;
    BareCoulomb bare;
    EXPECT_NEAR(h.FormFactor(1,1.0)/bare.FormFactor(1,1.0), 1.0, 2e-3);                 // (1) Coulomb tail
    EXPECT_LT(std::abs(h.FormFactor(1,100.0)), std::abs(bare.FormFactor(1,100.0)));     // (2) softer core

    double a=7.0, Ecut=9.0;                                                            // (3) no-core limit
    double Eh=HydrogenE0(a,Ecut,h), Eb=HydrogenE0(a,Ecut,bare);
    EXPECT_LT(Eh,-0.05);                                                               // genuinely bound
    EXPECT_NEAR(Eh,Eb,3e-3);                                                           // H coreless -> ~bare
}

// sigma -> 0 must reproduce the bare Coulomb potential matrix element by element.
TEST_F(PlaneWaveTests, SmearedZeroRecoversBareCoulomb)
{
    double a=8.0;
    ivec3_t N(1,1,1);
    UnitCell cell(a);
    Lattice_3D lat(cell,N);
    PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(),N,ivec3_t(0,0,0),6.0);
    Atom H(1,rvec3_t(0,0,0));

    chmat_t Vbare    = pw.MakeSpeciesFieldMatrix(&H, BareCoulomb(), qchem::BasisSet::FieldRange::Full, nullptr);
    chmat_t Vtiny    = pw.MakeSpeciesFieldMatrix(&H, GaussianSmearedNucleus(1e-6), qchem::BasisSet::FieldRange::Full, nullptr);
    size_t n=pw.GetNumFunctions();
    for (size_t i=0;i<n;i++)
        for (size_t j=0;j<n;j++)
            EXPECT_NEAR(std::real(dcmplx(Vtiny(i,j))),std::real(dcmplx(Vbare(i,j))),1e-8);
}

// The cusp is gone, so the smeared energy converges FAST with Ecut, unlike the bare-Coulomb crawl.
// Observed (a=8, sigma=0.5): Ecut 4->6 moves smeared by ~8e-4 (and only ~1e-4 more out to 12),
// while bare moves ~1.3e-2 and keeps crawling.
TEST_F(PlaneWaveTests, SmearedConvergesFast)
{
    double a=8.0;
    GaussianSmearedNucleus vsm(0.5);
    double Es_lo=HydrogenE0(a,4.0,vsm);
    double Es_hi=HydrogenE0(a,6.0,vsm);
    double Eb_lo=HydrogenE0(a,4.0,BareCoulomb());
    double Eb_hi=HydrogenE0(a,6.0,BareCoulomb());

    double smearedDrift=std::abs(Es_hi-Es_lo);
    double bareDrift   =std::abs(Eb_hi-Eb_lo);
    EXPECT_LT(Es_hi,Es_lo+1e-9);             // still variational
    EXPECT_LT(smearedDrift,5e-3);            // nearly converged already at modest Ecut
    EXPECT_LT(smearedDrift,bareDrift);       // and converging much faster than bare Coulomb
}

// --- Rung 2: Kleinman-Bylander separable NONLOCAL potential -- V_NL = |beta> D <beta| -------------

// One s-channel Gaussian projector at the origin gives V_NL(G,G') = (D/Omega) b_i b_j exactly, with
// b_i = exp(-sigma^2 |k+G_i|^2 / 2).  At Gamma (cubic), |G_i|^2 = (2 pi/a)^2 |m_i|^2.
TEST_F(PlaneWaveTests, SeparableNonlocalMatrixElement)
{
    double a=8.0, sigma=1.0, D=0.7;
    ivec3_t N(1,1,1);
    UnitCell cell(a);
    Lattice_3D lat(cell,N);
    PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(),N,ivec3_t(0,0,0),6.0);
    Atom H(1,rvec3_t(0,0,0));

    chmat_t V=pw.MakeProjectorMatrix(&H,GaussianProjector(sigma,D));
    size_t n=pw.GetNumFunctions();
    double Omega=a*a*a, b=2*Pi/a;
    auto bfac=[&](size_t i){ ivec3_t m=pw.GetGIndex(i); double G2=b*b*(m.x*m.x+m.y*m.y+m.z*m.z);
                             return std::exp(-0.5*sigma*sigma*G2); };
    for (size_t i=0;i<n;i++)
        for (size_t j=0;j<n;j++)
        {
            double expect=(D/Omega)*bfac(i)*bfac(j);
            EXPECT_NEAR(std::real(dcmplx(V(i,j))),expect,1e-12);
            EXPECT_DOUBLE_EQ(std::imag(dcmplx(V(i,j))),0.0);
        }
}

// A single projector makes V_NL rank 1: exactly one nonzero eigenvalue, equal to the trace.
TEST_F(PlaneWaveTests, SeparableNonlocalIsRankOne)
{
    double a=8.0;
    ivec3_t N(1,1,1);
    UnitCell cell(a);
    Lattice_3D lat(cell,N);
    PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(),N,ivec3_t(0,0,0),6.0);
    Atom H(1,rvec3_t(0,0,0));

    chmat_t V=pw.MakeProjectorMatrix(&H,GaussianProjector(1.0,0.7));
    size_t n=pw.GetNumFunctions();
    double trace=0.0;
    for (size_t i=0;i<n;i++) trace += std::real(dcmplx(V(i,i)));

    rvec_t d; mat_t<dcmplx> U;
    blazem::eigen(V,d,U);
    int nonzero=0; double lambda=0.0;
    for (size_t i=0;i<d.size();i++) if (std::abs(d[i])>1e-10) { nonzero++; lambda=d[i]; }
    EXPECT_EQ(nonzero,1);                     // separable single projector => rank 1
    EXPECT_NEAR(lambda,trace,1e-10);          // the lone eigenvalue carries the whole trace
}

// An l=1 (p-channel) projector carries the angular weight (2l+1)P_1(cos gamma) = 3 cos gamma, gamma the
// angle between k+G and k+G'.  Single projector at the origin: V(G,G') = (3D/Omega) cos gamma b_i b_j.
// The signature of l=1 vs l=0 is the angular dependence: parallel k+G couple x3, PERPENDICULAR k+G do
// not couple at all, and anti-parallel couple with a sign flip.
TEST_F(PlaneWaveTests, SeparableNonlocalL1AngularFactor)
{
    double a=8.0, sigma=1.0, D=0.7;
    ivec3_t N(1,1,1);
    UnitCell cell(a);
    Lattice_3D lat(cell,N);
    PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(),N,ivec3_t(0,0,0),6.0);
    Atom H(1,rvec3_t(0,0,0));

    chmat_t V=pw.MakeProjectorMatrix(&H,GaussianProjector(sigma,D,/*l=*/1));
    size_t n=pw.GetNumFunctions();
    double Omega=a*a*a, b=2*Pi/a;
    auto idx=[&](ivec3_t m)->size_t{ for(size_t i=0;i<n;i++){ ivec3_t g=pw.GetGIndex(i);
                             if(g.x==m.x&&g.y==m.y&&g.z==m.z) return i; } return n; };
    auto bfac=[&](ivec3_t m){ double G2=b*b*(m.x*m.x+m.y*m.y+m.z*m.z);
                             return std::exp(-0.5*sigma*sigma*G2); };

    size_t ix=idx(ivec3_t(1,0,0)), iy=idx(ivec3_t(0,1,0)), imx=idx(ivec3_t(-1,0,0));
    ASSERT_LT(ix,n); ASSERT_LT(iy,n); ASSERT_LT(imx,n);
    double b1=bfac(ivec3_t(1,0,0));
    EXPECT_NEAR(std::real(dcmplx(V(ix,ix))),  (3*D/Omega)*b1*b1, 1e-12);   // parallel: cos=1  -> x3
    EXPECT_NEAR(std::real(dcmplx(V(ix,iy))),  0.0,               1e-12);   // perpendicular: cos=0 -> 0
    EXPECT_NEAR(std::real(dcmplx(V(ix,imx))),-(3*D/Omega)*b1*b1, 1e-12);   // anti-parallel: cos=-1 -> -x3
}

// One l=1 radial projector spans m = -1,0,+1, so its V_NL has rank 2l+1 = 3 (the l=0 case was rank 1).
// Off-Gamma so every k+G has a defined direction (no k+G = 0).
TEST_F(PlaneWaveTests, SeparableNonlocalL1IsRankThree)
{
    double a=8.0;
    ivec3_t N(4,4,4), k(1,0,0);
    UnitCell cell(a);
    Lattice_3D lat(cell,N);
    PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(),N,k,6.0);
    Atom H(1,rvec3_t(0,0,0));

    chmat_t V=pw.MakeProjectorMatrix(&H,GaussianProjector(1.0,0.7,/*l=*/1));
    size_t n=pw.GetNumFunctions();
    double trace=0.0;
    for (size_t i=0;i<n;i++) trace += std::real(dcmplx(V(i,i)));

    rvec_t d; mat_t<dcmplx> U;
    blazem::eigen(V,d,U);
    int nonzero=0; double sum=0.0;
    for (size_t i=0;i<d.size();i++) if (std::abs(d[i])>1e-10) { nonzero++; sum+=d[i]; }
    EXPECT_EQ(nonzero,3);                     // m = -1,0,+1 => rank 2l+1
    EXPECT_NEAR(sum,trace,1e-10);             // the 3 nonzero eigenvalues carry the whole trace
}

// Composition: the external block is V = V_loc + V_nonlocal.  A repulsive (D>0) projector that the
// smooth ground state overlaps must raise E0 relative to the local-only potential.
TEST_F(PlaneWaveTests, LocalPlusNonlocalRaisesGroundState)
{
    double a=8.0;
    ivec3_t N(1,1,1);
    UnitCell cell(a);
    Lattice_3D lat(cell,N);
    PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(),N,ivec3_t(0,0,0),6.0);
    Atom H(1,rvec3_t(0,0,0));

    chmat_t Vloc=pw.MakeSpeciesFieldMatrix(&H, GaussianSmearedNucleus(0.5), qchem::BasisSet::FieldRange::Full, nullptr);
    chmat_t Vnl =pw.MakeProjectorMatrix(&H,GaussianProjector(1.0,0.5)); // repulsive
    chmat_t Vtot=Vloc+Vnl;

    std::vector<double> locOnly=SolveBands(pw,&Vloc);
    std::vector<double> combined=SolveBands(pw,&Vtot);
    EXPECT_GT(combined.front(),locOnly.front());   // repulsive nonlocal pushes the ground state up
}

// --- A real material: HGH silicon (GTH-LDA q4), local + nonlocal s,p projectors ---------------------

// The HGH-Si nonlocal part has a 2x2 s-channel and a 1x1 p-channel.  Diagonalising the s h-matrix must
// recover its eigenvalues as the KB coefficients; the p projector (l=1) vanishes at q=0 (beta ~ q^l),
// while the s projectors (l=0) do not.
TEST_F(PlaneWaveTests, HGHSiliconNonlocalChannels)
{
    HGH_SeparablePotential si=GetGTH("Si","LDA",4).nonlocal;
    ASSERT_EQ(si.Count(14), 3u);

    std::vector<int>    ls;
    std::vector<double> D;
    for (size_t p=0;p<3;p++){ ls.push_back(si.L(14,p)); D.push_back(si.Weight(14,p)); }
    EXPECT_EQ(std::count(ls.begin(),ls.end(),0), 2);     // two s projectors
    EXPECT_EQ(std::count(ls.begin(),ls.end(),1), 1);     // one p projector

    std::sort(D.begin(),D.end());
    EXPECT_NEAR(D[0], 2.72701346, 1e-6);                 // p (h11)
    EXPECT_NEAR(D[1], 2.753267,   1e-5);                 // s, smaller eigenvalue of the 2x2 h-matrix
    EXPECT_NEAR(D[2], 6.411857,   1e-5);                 // s, larger eigenvalue

    for (size_t p=0;p<3;p++)                             // angular character at q=0
    {
        double b0=si.RadialQ(14,p,0.0);
        if (si.L(14,p)==1) EXPECT_NEAR(b0,0.0,1e-12);   // p ~ q -> 0
        else                             EXPECT_GT(std::abs(b0),0.0); // s finite
    }
}

// The full real HGH-Si one-body potential V = V_loc + V_nonlocal assembles into a well-formed (Hermitian,
// real-spectrum) H(k) for a Si pseudo-atom.  Quantitative Si bands need the DFT Hartree+XC self-consistency;
// this pins the ionic-potential machinery that the DFT step builds on.
TEST_F(PlaneWaveTests, HGHSiliconHamiltonianWellFormed)
{
    double a=10.0;
    ivec3_t N(1,1,1);
    UnitCell cell(a);
    Lattice_3D lat(cell,N);
    PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(),N,ivec3_t(0,0,0),5.0);
    Atom Si(14,rvec3_t(0,0,0));

    GTH_PP siPP=GetGTH("Si","LDA",4);
    chmat_t Vloc=pw.MakeSpeciesFieldMatrix(&Si, siPP.local, qchem::BasisSet::FieldRange::Full, nullptr);
    chmat_t Vnl =pw.MakeProjectorMatrix(&Si,siPP.nonlocal);
    size_t n=pw.GetNumFunctions();

    double vnlmax=0.0;                                   // nonlocal is non-trivial and Hermitian
    for (size_t i=0;i<n;i++)
        for (size_t j=0;j<n;j++)
        {
            vnlmax=qchem::NanMax(vnlmax,std::abs(dcmplx(Vnl(i,j))));
            EXPECT_NEAR(std::real(dcmplx(Vnl(i,j))), std::real(dcmplx(Vnl(j,i))), 1e-12);
            EXPECT_NEAR(std::imag(dcmplx(Vnl(i,j))),-std::imag(dcmplx(Vnl(j,i))), 1e-12);
        }
    EXPECT_GT(vnlmax,0.0);

    chmat_t Vtot=Vloc+Vnl;
    std::vector<double> e=SolveBands(pw,&Vtot);          // generalized eigensolve succeeds, real spectrum
    ASSERT_EQ(e.size(),n);
    for (double ei : e) EXPECT_TRUE(std::isfinite(ei));
}

// THE TWO CONSTANTS THE MATRIX-FREE HARTREE ENERGY RESTS ON (doc/Benchmark.md §5f lever A).
// E_H = 1/2 Omega Sum_dm |V_H(dm)|^2 / k(dm) asks the CD fit basis for BOTH: the Poisson kernel k through
// G_PoissonKernel, and Omega as the raster's own Integral(1).  Neither had a test, and a silent factor
// error in either would move every periodic total energy while every SHAPE stayed right -- exactly the
// failure a converged SCF hides.  Cubic cell: B = (2pi/a) I, so k(dm) = 4 pi / |B dm|^2 = a^2/(pi |dm|^2).
TEST_F(PlaneWaveTests, FitBasisAnswersPoissonKernelAndVolume)
{
    const double a=7.0;
    UnitCell cell(a);
    Lattice_3D lat(cell,ivec3_t(1,1,1));
    PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(),ivec3_t(1,1,1),ivec3_t(0,0,0),5.0);
    qcMesh::RasterGridRegistry ownGrids;   // the test is its own point: its fits' r-grid objects come from here (S3b)
    std::unique_ptr<const BasisSet::cFIT_CD_ABS> fit(pw.CreateCDFitBasisSet(nullptr, {.raster={.grids=&ownGrids}}));

    auto* pk=dynamic_cast<const BasisSet::G_PoissonKernel*>(fit.get());
    ASSERT_TRUE(pk) << "the CD fit basis must carry the Poisson-kernel seam (the plane-wave density fitter asks it)";
    EXPECT_DOUBLE_EQ(pk->CoulombKernel(ivec3_t(0,0,0)),0.0);   // the dropped neutralising background
    for (const ivec3_t& dm : {ivec3_t(1,0,0),ivec3_t(0,-2,0),ivec3_t(1,1,1),ivec3_t(2,-1,3)})
    {
        const double m2=dm.x*dm.x+dm.y*dm.y+dm.z*dm.z;
        EXPECT_NEAR(pk->CoulombKernel(dm), a*a/(Pi*m2), 1e-12*a*a);
    }

    auto* rt=dynamic_cast<const BasisSet::G_RasterTransform*>(fit.get());
    ASSERT_TRUE(rt) << "the CD fit basis must carry the raster seam (the plane-wave density fitter's Omega)";
    EXPECT_NEAR(rt->Integral(rvec_t(rt->RasterSize(),1.0)), a*a*a, 1e-9*a*a*a);   // Omega = integral of 1
}

// A STATED FFT RASTER IS CHECKED PER AXIS (GridOwnershipDesign S4a; lane H's qeCompat needs pw.x's per-axis dense grid).  An orthorhombic
// 5 x 5 x 10 bohr cell at Ecut 5 Ha: the fit ball (4 Ecut, |G|^2 < 40) reaches m = (5, 5, 10), so the ball's own raster is 11 x 11 x 21 --
// per axis.  The old isotropic test (every N_i >= 2 max(m) + 1 = 21) refused a 12 x 12 x 24 grid that holds the ball on every axis.
// One short on an axis, or a non-5-smooth division, is refused naming that axis; a GPW fit refuses any stated raster (GPW_UT).
TEST_F(PlaneWaveTests, StatedFFTRasterIsCheckedPerAxis)
{
    UnitCell cell(5.0, 5.0, 10.0, 90.0, 90.0, 90.0);
    Lattice_3D lat(cell,ivec3_t(1,1,1));
    PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(),ivec3_t(1,1,1),ivec3_t(0,0,0),5.0);
    qcMesh::RasterGridRegistry ownGrids;   // the test is its own point (S3b)
    auto rasterOf=[](const auto* fit){ return dynamic_cast<const BasisSet::G_RasterTransform&>(*fit).RasterSize(); };

    {   // held per axis, not isotropically: accepted, and the fits sample on exactly the stated divisions
        const ivec3_t N(12,12,24);
        std::unique_ptr<const BasisSet::cFIT_CD_ABS> cd (pw.CreateCDFitBasisSet (nullptr, {.raster={.grids=&ownGrids, .statedFFT=N}}));
        std::unique_ptr<const BasisSet::cFIT_SF_ABS> vxc(pw.CreateVxcFitBasisSet(nullptr, {.raster={.grids=&ownGrids, .statedFFT=N}}));
        EXPECT_EQ(rasterOf(cd.get()),  size_t(12*12*24)) << "the CD fit samples on the stated raster";
        EXPECT_EQ(rasterOf(vxc.get()), size_t(12*12*24)) << "the Vxc fit samples on the stated raster";
        EXPECT_EQ(ownGrids.Builds(), 1u) << "the two fits on one stated raster share the registry's r-grid object";
    }
    {   // the ball's own raster exactly: accepted at the edge (11 and 21 are not 5-smooth, so the edge test is the smooth 12 x 12 x 25)
        std::unique_ptr<const BasisSet::cFIT_CD_ABS> cd(pw.CreateCDFitBasisSet(nullptr, {.raster={.grids=&ownGrids, .statedFFT=ivec3_t(12,12,25)}}));
        EXPECT_EQ(rasterOf(cd.get()), size_t(12*12*25));
    }
    auto refusal=[&](const ivec3_t& N) -> std::string
    {
        try { std::unique_ptr<const BasisSet::cFIT_CD_ABS> cd(pw.CreateCDFitBasisSet(nullptr, {.raster={.grids=&ownGrids, .statedFFT=N}})); }
        catch (const std::invalid_argument& e) { return e.what(); }
        return "";
    };
    const std::string shortZ=refusal(ivec3_t(12,12,20));
    EXPECT_NE(shortZ.find("on axis z"), std::string::npos) << "one short on z (20 < 21) is refused naming z: " << shortZ;
    EXPECT_NE(shortZ.find("11x11x21"),  std::string::npos) << "and the ball's own raster per axis: " << shortZ;
    EXPECT_NE(shortZ.find("To fix"),    std::string::npos) << "with how to fix it: " << shortZ;
    const std::string shortX=refusal(ivec3_t(10,12,24));
    EXPECT_NE(shortX.find("on axis x"), std::string::npos) << "one short on x (10 < 11) is refused naming x: " << shortX;
    const std::string rough=refusal(ivec3_t(12,14,24));
    EXPECT_NE(rough.find("5-smooth"),   std::string::npos) << "14 = 2 x 7 is off the FFT menu: " << rough;
    EXPECT_NE(rough.find("on axis y"),  std::string::npos) << "named on its axis: " << rough;
    EXPECT_THROW((void)pw.CreateCDFitBasisSet(nullptr, {.raster={.statedFFT=ivec3_t(12,12,24)}}), std::invalid_argument)
        << "a stated raster still needs the point's registry";
}

//------------------------------------------------------------------------------------------------------------
//  The +U projector set on plane waves (AtomCentredOverlapSource; OpenWork PW-3).  The set's convention
//  (BasisSet.AtomCentredSet): chi(r) = R(|r-C|) Y(r-C), Y = SphericalLMultiplet(l)[l+m] scaled positively to unit norm
//  on the sphere, R = sum c r^{l+2n} e^{-alpha r^2} normalised.
//------------------------------------------------------------------------------------------------------------
namespace
{
double SetSphereMoment(int a, int b, int c)
{
    if (a%2 || b%2 || c%2) return 0.0;
    return 2.0*std::tgamma(0.5*(a+1))*std::tgamma(0.5*(b+1))*std::tgamma(0.5*(c+1))/std::tgamma(0.5*(a+b+c+3));
}
// chi_{M,m}(r) evaluated directly from the set's definition (the reference the transform must reproduce).
double SetFunctionAt(const BasisSet::GaussianAtomCentredSet& s, size_t M, int m, const rvec3_t& r)
{
    const int l=s.L(M);
    auto harm=Math::SphericalLMultiplet(l)[size_t(l+m)];
    double n2=0.0;
    for (const auto& a : harm) for (const auto& b : harm) n2+=a.c*b.c*SetSphereMoment(a.p.n+b.p.n, a.p.l+b.p.l, a.p.m+b.p.m);
    const rvec3_t d=r-s.Centre(M);
    double poly=0.0;
    for (const auto& t : harm) poly+=t.c*std::pow(d.x,t.p.n)*std::pow(d.y,t.p.l)*std::pow(d.z,t.p.m);
    const double r2=d*d;
    double rad=0.0;
    for (const auto& g : s.AsGaussians(M)) rad+=g.c*std::pow(r2,g.n)*std::exp(-g.alpha*r2);
    return rad*poly/std::sqrt(n2);
}
}

// An isolated normalised s, p and d manifold in a big box: O = I within each manifold (the images are e^{-alpha a^2/2}
// ~ 1e-30 away), and the transform's own Parseval sum says so.
TEST(PlaneWave_AtomCentredSet, IsolatedManifoldsAreOrthonormal)
{
    const double a=24.0;
    UnitCell cell(a); Lattice_3D lat(cell, ivec3_t(1,1,1));
    PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(), ivec3_t(1,1,1), ivec3_t(0,0,0), 8.0);
    BasisSet::GaussianAtomCentredSet s;
    s.Add(rvec3_t(1.0,2.0,3.0), 0, {{1.0,0,0.6},{0.4,0,0.2}});
    s.Add(rvec3_t(1.0,2.0,3.0), 1, {{1.0,0,0.5},{-0.3,1,0.9}});        // an n=1 term exercises the Laguerre factor
    s.Add(rvec3_t(-2.0,0.5,1.0), 2, {{1.0,0,0.7}});
    const chmat_t O=pw.MakeSetOverlap(s);
    for (size_t M=0;M<s.Count();M++)
        for (size_t i=s.Offset(M); i<s.Offset(M)+s.Size(M); i++)
            for (size_t j=s.Offset(M); j<s.Offset(M)+s.Size(M); j++)
                EXPECT_NEAR(std::abs(dcmplx(O(i,j))-dcmplx(i==j ? 1.0 : 0.0)), 0.0, 1e-10) << "manifold " << M << " (" << i << "," << j << ")";
}
// Two s Gaussians a distance d apart: <a|b> = (2 sqrt(ab)/(a+b))^{3/2} e^{-ab d^2/(a+b)} for normalised Gaussians.
TEST(PlaneWave_AtomCentredSet, TwoCentreOverlapIsAnalytic)
{
    const double a=22.0, al=0.7, be=0.4, d=1.9;
    UnitCell cell(a); Lattice_3D lat(cell, ivec3_t(1,1,1));
    PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(), ivec3_t(1,1,1), ivec3_t(0,0,0), 6.0);
    BasisSet::GaussianAtomCentredSet s;
    s.Add(rvec3_t(0.0,0.0,0.0), 0, {{1.0,0,al}});
    s.Add(rvec3_t(0.3,d,0.0)-rvec3_t(0.3,0.0,0.0), 0, {{1.0,0,be}});
    const chmat_t O=pw.MakeSetOverlap(s);
    const double ref=std::pow(2.0*std::sqrt(al*be)/(al+be),1.5)*std::exp(-al*be*d*d/(al+be));
    EXPECT_NEAR(std::real(dcmplx(O(0,1))), ref, 1e-11);
    EXPECT_NEAR(std::imag(dcmplx(O(0,1))), 0.0, 1e-11);
}
// THE CONVENTION GATE: the plane-wave synthesis sum_G B_{G,a} e^{iG.r}/sqrt(Omega) reproduces chi_a(r) itself -- the
// (-i)^l, the harmonic convention and the e^{-iG.C} phase in one check, at points around an off-origin centre.
TEST(PlaneWave_AtomCentredSet, PlaneWaveSynthesisReproducesTheFunction)
{
    const double a=14.0;
    UnitCell cell(a); Lattice_3D lat(cell, ivec3_t(1,1,1));
    PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(), ivec3_t(1,1,1), ivec3_t(0,0,0), 40.0);
    BasisSet::GaussianAtomCentredSet s;
    s.Add(rvec3_t(0.7,-1.1,2.3), 1, {{1.0,0,0.9}});
    s.Add(rvec3_t(0.7,-1.1,2.3), 2, {{1.0,0,1.1},{0.2,1,0.6}});
    s.Add(rvec3_t(-1.5,0.4,-0.8), 3, {{1.0,0,1.0}});
    const mat_t<dcmplx> B=pw.MakeAtomCentredOverlap(s);
    const double V=a*a*a;   // (the basis's own G -> Cartesian map: lat.Reciprocal() is a TEMPORARY, so a reference into it dangles)
    for (const rvec3_t& r : {rvec3_t(0.9,-0.6,2.0), rvec3_t(0.2,-1.4,2.9), rvec3_t(-1.1,0.9,-0.5)})
        for (size_t M=0;M<s.Count();M++)
            for (int m=-s.L(M); m<=s.L(M); m++)
            {
                const size_t c=s.Offset(M)+size_t(s.L(M)+m);
                dcmplx sum(0.0);
                for (size_t i=0;i<pw.GetNumFunctions();i++)
                    sum+=B(i,c)*std::exp(dcmplx(0.0, pw.GetGCartesian(pw.Gs()[i])*r))/std::sqrt(V);
                EXPECT_NEAR(std::real(sum), SetFunctionAt(s,M,m,r), 1e-7) << "M=" << M << " m=" << m;
                EXPECT_NEAR(std::imag(sum), 0.0, 1e-7) << "M=" << M << " m=" << m;
            }
}
// What the cutoff captures: B^dag B <= O on the diagonal, -> O as the cutoff grows (the term's "captured" print).
TEST(PlaneWave_AtomCentredSet, CapturedFractionRisesToOne)
{
    const double a=10.0;
    UnitCell cell(a); Lattice_3D lat(cell, ivec3_t(1,1,1));
    BasisSet::GaussianAtomCentredSet s;
    s.Add(rvec3_t(0.0,0.0,0.0), 2, {{1.0,0,2.5}});
    double prev=0.0;
    for (double Ecut : {5.0, 15.0, 45.0})
    {
        PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(), ivec3_t(1,1,1), ivec3_t(0,0,0), Ecut);
        const mat_t<dcmplx> B=pw.MakeAtomCentredOverlap(s);
        const chmat_t O=pw.MakeSetOverlap(s);
        const mat_t<dcmplx> R=blazem::ctrans(B)*B;
        const double cap=std::real(R(0,0))/std::real(dcmplx(O(0,0)));
        EXPECT_LE(cap, 1.0+1e-12) << "Ecut " << Ecut;
        EXPECT_GT(cap, prev) << "Ecut " << Ecut;
        prev=cap;
    }
    EXPECT_GT(prev, 0.9999);
}

// THE DERIVATIVE METHODS on the PW faces (GeometryOptimizationPlan §13.2), one gate per method.  A plane wave does not depend on the atoms
// at all (the block is built from the reciprocal lattice, the k index and the cutoff, never a position), so the FD of S and K in any atom
// position is identically zero: the pullbacks must be EXACT zeros, sized to the structure, and the Can queries say so.
TEST_F(PlaneWaveTests, ThePWOverlapAndKineticPullbacksAreExactZeros)
{
    UnitCell cell(5.0);
    ivec3_t N(4,4,4);
    Lattice_3D lat(cell,N);
    PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(),N,ivec3_t(0,0,0),8.0);
    const BasisSet::Orbital_1E_IBS<dcmplx>& block=pw;
    Molecule three; three.Insert(Site{1,rvec3_t(0,0,0)}); three.Insert(Site{8,rvec3_t(1,0,0)}); three.Insert(Site{1,rvec3_t(0,1,0)});
    const size_t n=block.GetNumFunctions();
    hmat_t<dcmplx> A(n); for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) A(i,j)=dcmplx(0.1*((i+2*j)%5)-0.2, i==j ? 0.0 : 0.05*((i*j)%3));
    ASSERT_TRUE(block.CanPullbackOverlap()); ASSERT_TRUE(block.CanPullbackKinetic());
    const auto FS=block.MakeOverlapPullback(BasisSet::DensePairWeights<dcmplx>(A),&three), FK=block.MakeKineticPullback(BasisSet::DensePairWeights<dcmplx>(A),&three);
    ASSERT_TRUE(FS && FK);
    ASSERT_EQ(FS->size(), 3u); ASSERT_EQ(FK->size(), 3u);
    for (size_t a=0;a<3;a++) { EXPECT_EQ(norm((*FS)[a]), 0.0); EXPECT_EQ(norm((*FK)[a]), 0.0); }
}

// THE STRUCTURE-FACTOR PULLBACKS (§13.2; lane B 2026-11-08): the nuclear, the species-field (each range) and the projector pullbacks of a
// PW block against the central difference of Re Σ_ij conj(D_ij) M_ij of the SAME assemblies at displaced atoms, with a random Hermitian
// D at a NON-TRIM k (so D and M are genuinely complex), on a distorted two-atom Si cell (GTH-LDA q4 local and KB parts, the all-electron
// Z = 14 Coulomb for the nuclear block).  Each M_ij depends on τ_a only through e^{-iΔG·τ_a}, so the FD error is h²/6 |ΔG|³ ~ 2e-9 |f′|
// at h = 1e-4 for the |ΔG| of a 4 Ha cutoff: 2e-6 (relative above 1).  (No translation check: at a FIXED D in the plane-wave basis a
// rigid move is not a symmetry -- D would rotate by the same phases.)
TEST_F(PlaneWaveTests, ThePWStructureFactorPullbacksAreTheFiniteDifferenceOfItsOwnMatrices)
{
    using BasisSet::FieldRange;
    FCCUnitCell si(10.26);
    si.AddAtom(14,{0.0,0.0,0.0});
    si.AddAtom(14,{0.27,0.24,0.26});
    const ivec3_t N(4,4,4);
    Lattice_3D lat(si,N);
    PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(),N,ivec3_t(1,0,0),4.0);   // k = b1/4: not a TRIM
    const size_t n=pw.GetNumFunctions();
    hmat_t<dcmplx> D(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++)
        D(i,j)= i==j ? dcmplx(0.3+0.01*((7*i)%11),0.0) : dcmplx(0.02*((3*i+5*j)%7)-0.06, 0.015*((i+3*j)%5)-0.03);
    const GTH_PP pp=GetGTH("Si","LDA",4);
    const auto& loc=pp.local; const auto& nl=pp.nonlocal;
    const BasisSet::Orbital_PP_IBS<dcmplx>& face=pw;
    const BasisSet::Orbital_1E_IBS<dcmplx>& one=pw;
    ASSERT_TRUE(face.CanPullbackSpeciesField(loc, BasisSet::FieldRange::Full) && face.CanPullbackProjectors(nl) && one.CanPullbackNuclear());
    std::vector<rvec3_t> R; si.ForEachSite([&](int, const rvec3_t& r, bool){ R.push_back(r); });
    auto ReTr=[&](const chmat_t& M){ double t=0.0; for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) t+=std::real(std::conj(dcmplx(D(i,j)))*dcmplx(M(i,j))); return t; };
    auto check=[&](const rvec3vec_t& F, auto value, const char* what)
    {
        const double h=1e-4; double largest=0.0;
        ASSERT_EQ(F.size(), R.size()) << what;
        for (size_t a=0;a<R.size();a++) for (int k=0;k<3;k++)
        {
            auto at=[&](double s){ auto Rs=R; (k==0 ? Rs[a].x : k==1 ? Rs[a].y : Rs[a].z)+=s; std::shared_ptr<Structure> m=si.Clone(); m->MoveSites(Rs); return value(m.get()); };
            const double fd=(at(h)-at(-h))/(2*h), an = k==0 ? F[a].x : k==1 ? F[a].y : F[a].z;
            EXPECT_NEAR(an, fd, 2e-6*std::max(1.0,std::fabs(fd))) << what << ", atom " << a << " axis " << k;
            largest=qchem::NanMax(largest, std::fabs(fd));
        }
        EXPECT_GT(largest, 1e-3) << what << " moves with the atoms";
    };
    const BasisSet::DensePairWeights<dcmplx> w(D);   // a plane-wave block is its own parent: its weights are D
    check(*one.MakeNuclearPullback(w,&si), [&](const Structure* m){ return ReTr(one.MakeNuclear(m)); }, "nuclear");
    for (FieldRange range : {FieldRange::Short, FieldRange::Long, FieldRange::Full})
        check(*face.MakeSpeciesFieldPullback(&si, loc, range, nullptr, w), [&](const Structure* m){ return ReTr(face.MakeSpeciesFieldMatrix(m, loc, range, nullptr)); },
              range==FieldRange::Short ? "local short" : range==FieldRange::Long ? "local long" : "local full");
    check(*face.MakeProjectorPullback(&si, nl, D), [&](const Structure* m){ return ReTr(face.MakeProjectorMatrix(m, nl)); }, "projectors");
    EXPECT_THROW((void)face.MakeProjectorPullback(&si, nl, hmat_t<dcmplx>(n+1)), std::invalid_argument) << "a mismatched D";
}
