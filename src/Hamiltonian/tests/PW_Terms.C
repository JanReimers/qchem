// File: src/Hamiltonian/tests/PW_Terms.C  The plane-wave HAMILTONIAN TERM tests -- the PW pseudo/Hartree/XC
// terms against the basis's direct-grid oracles, the term cache, the Ewald ion-ion term (moved out of
// IntegrationTests/PlaneWaveDFTUT.C on 2026-09-15, doc/TestSuitePlan.md phase 5).  No SCF.
#include <map>
#include <set>
#include <memory>
#include <vector>
#include <complex>
#include <cmath>
#include <functional>
#include <algorithm>
#include <iostream>
#include <iomanip>
#include <cstdio>
#include "gtest/gtest.h"

import qchem.Tests.PW_Fields;   // the direct-grid oracles + PWFixture
import qchem.BasisSet.PlaneWave.PlaneWave_IBS;
import qchem.Symmetry.Group;   // HasLattice, kAdmissionTolerance
import qchem.BasisSet.PlaneWave.Evaluators;   // PW_Grid_Evaluator -- a UNIT TEST may reach the internal
import qchem.BasisSet.Lattice.BasisSet;   // Factory(Type::PW, lat, Ecut, loc, nl) -> Complex_BS*
import qchem.ScalarFunction;                 // ScalarFunction<double> -- arg of the moved-here field oracles
import qchem.Mesh;                           // qcMesh::MeshParams (the Hartree fit basis factory arg; ignored)
import qchem.Mesh.XCPolicy;                  // BeckeXCParams (the I3 gate)
import qchem.BasisSet;                       // FitQuadrature (the I3 gate)
import qchem.Lattice_3D;     // UnitCell, Lattice_3D, ReciprocalLattice
import qchem.Ewald;          // EwaldEnergy (ion-ion Madelung term -> physical total energy)
import qchem.Types;          // dcmplx, ivec3_t, rvec_t, mat_t, chmat_t
import qchem.Blaze;          // mat_t<dcmplx>
import qchem.Hamiltonian.Internal.SlaterExchange;   // Dirac exchange (alpha=2/3), eps_x = 3/4 v_x
import qchem.Hamiltonian.Internal.VWN_Correlation;   // VWN5 (full LDA in the XC FD test)
import qchem.Hamiltonian.Internal.ExFunctional;      // CompositeExFunctional
import qchem.Hamiltonian.Internal.Terms;            // Vee_Fit<dcmplx> (the periodic Hartree term)
import qchem.Fitting.CoulombOperator;               // MakeGSpaceDensityFitter
import qchem.Hamiltonian.Internal.PWTerms;          // Ven_PP_Short/Long (dcmplx Hamiltonian terms)
import qchem.ChargeDensity.DensitySampler;  // the XC sampling engine (its own module
import qchem.Hamiltonian;                           // cStatic_HT / cDynamic_HT aliases (public term interfaces)
import qchem.Hamiltonian.Internal.Hamiltonian;      // cHamiltonianImp (the dcmplx Hamiltonian = sum of terms)
import qchem.Hamiltonian.Internal.GeometryGradient;   // the terms' force face (GeometryOptimizationPlan §13.2)
import qchem.Hamiltonian.Internal.IonIon;           // IonIon<double> (ion-ion term: the structure's own pair sum / Ewald)
import qchem.Pseudopotential.GTH_Potentials;    // GetGTH (CP2K GTH/HGH database reader)
import qchem.Energy;                                // EnergyBreakdown
import qchem.ChargeDensity.Imp.IrrepCD;             // PeriodicIrrepCD<dcmplx> (the periodic leaf -- 3c-2b)
import qchem.Fitting.FunctionFitter;                // Factory / ProjectedDensity_G / FunctionFitter_Density (item B)
import qchem.BasisSet.G_FieldEvaluator;             // the grid-engine seam (GridPoints/RhoOnGrid/Integral) for the item-K probe
import qchem.BasisSet.GMap;                             // ΔG_Map (the G-space coefficient map)
import qchem.BasisSet.Orbital_DFT_IBS;                      // cFIT_CD_ABS (the ortho density-fit basis face)
import qchem.Symmetry.Irrep;                        // Irrep
import qchem.LASolver;                              // complex Hermitian eigensolver
import qchem.Structure;                             // Molecule, Atom (the Si diamond basis)
import qchem.Matrix3D;                              // Matrix3D<double> (the FCC cell matrix)
import qchem.Structure.MeshFactory;   // MakeMeshMaker: the quadrature a delta fit is built over (V-MESH-FACTORY step 4)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)

using namespace qchem;
using namespace qchem::tests::pw;

using BasisSet::PlaneWave::PlaneWave_IBS;
using BasisSet::PlaneWave::PW_Grid_Evaluator;   // internal grid evaluator (unit test may reach it directly)
using Pseudopotential::HGH_LocalPotential;
using Pseudopotential::HGH_SeparablePotential;
using Pseudopotential::GetGTH;
using Pseudopotential::GTH_PP;

namespace
{
// The Hartree term / cVxc_DFT now take their fit basis (from the basis's own factory) at construction, like
// FittedVee/FittedVxc.  These low-level term tests build one straight from the plane-wave basis at hand.
qchem::Hamiltonian::Vee_Fit<dcmplx>* NewPWHartree(const PlaneWave_IBS& pw)
{
    // The periodic Hartree term is the first-order fitted term on the plane-wave density fitter (V-ONE-OF-N 3b).
    qcMesh::RasterGridRegistry ownGrids;   // the test is its own point: its fits' r-grid objects come from here (S3b)
    std::shared_ptr<const qchem::BasisSet::cFIT_CD_ABS> fb(pw.CreateCDFitBasisSet(nullptr, {.raster={.grids=&ownGrids}}));
    return new qchem::Hamiltonian::Vee_Fit<dcmplx>(qchem::Fitting::MakeGSpaceDensityFitter(qchem::tests::pw::LooseBlocks<dcmplx>(&pw), fb), 0.0, fb);
}
// The XC term takes a QUADRATURE, and MakeDensitySampler reads off the strategy the fit basis supports --
// here a plane-wave (raster) basis, so the pair/collocation one.
qchem::Hamiltonian::cVxc_DFT* NewPWXC(const PlaneWave_IBS& pw, const qchem::Hamiltonian::cVxc_DFT::xc_t& xc)
{
    qcMesh::RasterGridRegistry ownGrids;   // the test is its own point: its fits' r-grid objects come from here (S3b)
    return new qchem::Hamiltonian::cVxc_DFT(xc, qchem::ChargeDensity::MakeDensitySampler(
        qchem::tests::pw::LooseBlocks<dcmplx>(&pw), qchem::ChargeDensity::fitbasis_t(pw.CreateVxcFitBasisSet(nullptr, {.raster={.grids=&ownGrids}}))), SpinGroup::UnPolarized);
}


// The generalized IonIon Hamiltonian term: for a periodic Structure (Admits(T)) it routes the
// ion-ion energy through the Ewald lattice sum (charges = the cell atoms' itsZ = the ion/valence charge),
// rather than the conditionally-convergent direct pair sum used for finite molecules.
namespace {
//! THE CONTRACT (doc/KAxisPlan.md P2; V1.41 stage 3): a term's state is refreshed for a density, then its blocks are built from it,
//! before GetMatrix -- a pure read -- is asked; GetMatrix THROWS otherwise.  A test that drives a term directly does what the eager
//! phase does, on the one block \a b it will read.
template <class Term, class CD, class B> void RefreshTerm(const Term& t, const CD* cd, const B* b)
{
    t.RefreshForDensity(cd);
    using TRun=std::remove_cvref_t<decltype(*cd)>;
    // the scalar is the density's own: ρ carries none, so ask its T-typed (mixable) face
    static_assert(std::is_base_of_v<qchem::ChargeDensity::tMixableDensity<dcmplx>,TRun> || std::is_base_of_v<qchem::ChargeDensity::tMixableDensity<double>,TRun>);
    using S=std::conditional_t<std::is_base_of_v<qchem::ChargeDensity::tMixableDensity<dcmplx>,TRun>, dcmplx, double>;
    qchem::tests::pw::OneBlockBS<S> bs(b);
    t.BuildBlocks(&bs, cd);
}
}

TEST(PW_Terms, VnnPeriodicUsesEwald)
{
    const double a=10.26, h=0.5*a;
    Matrix3D<double> A(0.0,h,h,  h,0.0,h,  h,h,0.0);   // FCC primitive
    auto cell=std::make_shared<UnitCell>(A);
    cell->AddAtom(4,rvec3_t(0.0,0.0,0.0));             // itsZ = Zion = 4 (Si valence)
    cell->AddAtom(4,rvec3_t(0.25,0.25,0.25));
    std::shared_ptr<const Structure> st=cell;
    EXPECT_TRUE(st->MakeSymmetry(Symmetry::kAdmissionTolerance)->HasLattice());

    qchem::Hamiltonian::IonIon<double> vnn(st);
    EnergyBreakdown eb;
    vnn.GetEnergy(eb, nullptr);                        // periodic branch ignores the density
    double ref=EwaldEnergy(*cell, rvec_t{4.0,4.0});
    EXPECT_NEAR(eb["Enn"], ref, 1e-9);                    // routes through Ewald
    EXPECT_NEAR(eb["Enn"], -8.40046, 1e-4);              // == the Si ion-ion Madelung energy
}


// The Ven_PP_Short Hamiltonian term (cStatic_HT<dcmplx>) routes through the framework's GetMatrix path
// and the abstract Integrals_Pseudo<dcmplx> dynamic_cast -- its matrix must equal the basis's assembly.
// This is the dependency inversion working end-to-end through a real Hamiltonian term.
TEST(PW_Terms, PWPseudoTermMatchesBasis)
{
    const double a=10.26, h=0.5*a;
    Matrix3D<double> Amat(0.0,h,h,  h,0.0,h,  h,h,0.0);
    UnitCell          cell(Amat);
    Lattice_3D        lat(cell, ivec3_t(1,1,1));
    PlaneWave_IBS     pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(), ivec3_t(1,1,1), ivec3_t(0,0,0), 4.0);

    auto si=std::make_shared<Molecule>();
    si->Insert(Site{14, rvec3_t(0,0,0)});
    si->Insert(Site{14, rvec3_t(0.25*a,0.25*a,0.25*a)});
    GTH_PP                 siPP=GetGTH("Si","LDA",4);          // CP2K GTH-LDA q4, from the database
    const HGH_LocalPotential&     loc=siPP.local;
    const HGH_SeparablePotential& nl =siPP.nonlocal;

    // The TERMS own the models now and ask the basis to assemble them (the pseudo-wall).  The external
    // potential is THREE terms post-split (doc/GPWPlan.md 0e-PP): SHORT-range local + KB nonlocal here,
    // plus the LONG-range local in Ven_PP_Long.  Their matrices must sum to what the basis assembles --
    // the Hamiltonian adds them term by term, so check the same sum.
    qchem::Hamiltonian::Ven_PP_Short    extS(si, &loc, 4.0*si->GetNumAtoms());
    qchem::Hamiltonian::Ven_PP_NonLocal extN(si, &nl);
    qchem::Hamiltonian::cStatic_HT*     termS=&extS;    // the public term interface (as the Hamiltonian holds it)
    qchem::Hamiltonian::cStatic_HT*     termN=&extN;
    chmat_t M  = termS->GetMatrix(&pw, Spin::None).Ref() + termN->GetMatrix(&pw, Spin::None).Ref();
    chmat_t ref= pw.MakeSpeciesFieldMatrix(si.get(), loc, qchem::BasisSet::FieldRange::Short, nullptr) + pw.MakeProjectorMatrix(si.get(),nl);

    size_t n=pw.GetNumFunctions();
    for (size_t i=0;i<n;i++)
        for (size_t j=i;j<n;j++)
            EXPECT_NEAR(std::abs(dcmplx(M(i,j))-dcmplx(ref(i,j))), 0.0, 1e-12);
}


// The CP2K local-PP split invariant (doc/GPWPlan.md 0e-PP): the LONG (softened-Coulomb) + SHORT (poly-Gaussian)
// local-PP matrices sum EXACTLY to the full V_loc matrix -- the split only RELOCATES energy (into the Hartree
// term), it never changes the assembled electron-ion potential.  Pinned on the analytic plane-wave path (a
// pure form-factor callback swap), where the identity is machine-exact.
TEST(PW_Terms, LocalPPLongPlusShortEqualsFull)
{
    const double a=10.26, h=0.5*a;
    Matrix3D<double> Amat(0.0,h,h,  h,0.0,h,  h,h,0.0);
    UnitCell      cell(Amat);
    Lattice_3D    lat(cell, ivec3_t(1,1,1));
    PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(), ivec3_t(1,1,1), ivec3_t(0,0,0), 4.0);

    auto si=std::make_shared<Molecule>();
    si->Insert(Site{14, rvec3_t(0,0,0)});
    si->Insert(Site{14, rvec3_t(0.25*a,0.25*a,0.25*a)});
    const HGH_LocalPotential& loc=GetGTH("Si","LDA",4).local;

    chmat_t full =pw.MakeSpeciesFieldMatrix(si.get(), loc, qchem::BasisSet::FieldRange::Full, nullptr);
    chmat_t split=pw.MakeSpeciesFieldMatrix(si.get(), loc, qchem::BasisSet::FieldRange::Long, nullptr) + pw.MakeSpeciesFieldMatrix(si.get(), loc, qchem::BasisSet::FieldRange::Short, nullptr);
    size_t n=pw.GetNumFunctions();
    for (size_t i=0;i<n;i++)
        for (size_t j=i;j<n;j++)
            EXPECT_NEAR(std::abs(dcmplx(full(i,j))-dcmplx(split(i,j))), 0.0, 1e-12);
}


// The Vee_Hartree and cVxc_DFT dynamic terms route a complex density (PeriodicIrrepCD<dcmplx>) through the framework
// and must reproduce the basis's Repulsion / Overlap -- the inversion working for the
// density-dependent terms.  We feed a hand-built Hermitian density matrix (2 electrons in (e0+e1)/sqrt2).
TEST(PW_Terms, PWDynamicTermsMatchBasis)
{
    PWFixture F;
    size_t n=F.pw.GetNumFunctions();

    hmat_t<dcmplx> D(n, 0.0);     // Hermitian density matrix
    D(0,0)=1.0; D(0,1)=1.0; D(1,1)=1.0;            // sets D(1,0)=conj(D(0,1)) -> a non-uniform density
    Irrep irr=F.pw.GetIrrep(Spin::None);
    qchem::ChargeDensity::PeriodicIrrepCD<dcmplx> cd(D, &F.pw, ReadOnly<hmat_t<dcmplx>>(F.pw.MakeOverlap()), irr);

    // Hartree term matrix == basis Repulsion of the same density.
    std::unique_ptr<qchem::Hamiltonian::Vee_Fit<dcmplx>> h(NewPWHartree(F.pw));
    qchem::Hamiltonian::cDynamic_HT* ht=h.get();
    RefreshTerm(*ht, &cd, &F.pw);
    const chmat_t Mh = ht->GetMatrix(&F.pw, Spin::None, ChargeDensity::DensityID(&cd)).Ref();
    chmat_t refh = RepulsionField(F.pw, cd);
    for (size_t i=0;i<n;i++)
        for (size_t j=i;j<n;j++)
            EXPECT_NEAR(std::abs(dcmplx(Mh(i,j))-dcmplx(refh(i,j))), 0.0, 1e-10);

    // XC term (Dirac exchange) matrix == the basis's FFT route ON THE DENSITY GRID (4x Ecut: every pair difference, so
    // rho(r) IS rho[D] -- pin 28): rho(r) via inverse FFT of rho-tilde, v_xc pointwise, forward FFT to the matrix.
    auto dirac=std::make_shared<qchem::Hamiltonian::SlaterExchange>(2.0/3.0);
    std::unique_ptr<qchem::Hamiltonian::cVxc_DFT> xc(NewPWXC(F.pw, dirac));
    qchem::Hamiltonian::cDynamic_HT* xt=xc.get();
    RefreshTerm(*xt, &cd, &F.pw);
    const chmat_t Mx = xt->GetMatrix(&F.pw, Spin::None, ChargeDensity::DensityID(&cd)).Ref();
    rvec_t rho=DensityGridOf(F.pw).RhoOnGrid(RhoTilde(F.pw, D));
    rvec_t vxc(rho.size());
    for (size_t q=0;q<rho.size();q++) vxc[q]=dirac->GetVxc(rho[q]);
    chmat_t refx = OverlapOnGrid(F.pw, vxc, DensityGridOf(F.pw));
    for (size_t i=0;i<n;i++)
        for (size_t j=i;j<n;j++)
            EXPECT_NEAR(std::abs(dcmplx(Mx(i,j))-dcmplx(refx(i,j))), 0.0, 1e-10);
}


// Item K: the XC quadrature grid comes from the FIT basis, so relCutoff (the CP2K REL_CUTOFF density-cutoff idea) is the
// fit-accuracy lever ABOVE the density ball.  (1) relCutoff <= 4 is the FLOOR -- the density ball, every pair difference
// (pin 28, 2026-10-26; it used to start at the orbital ball, which cut rho[D]) -- and a larger one yields a DENSER fit {G};
// (2) the floor reproduces the density-grid FFT route exactly; (3) above it the matrix GRID-CONVERGES (successive refinements
// shrink: the nonlinear v_xc's quadrature, not rho, is what still aliases).  Acceptance is convergence, NEVER an energy anchor.
TEST(PW_Terms, ItemK_RelCutoffDensifiesAndConvergesVxc)
{
    PWFixture F;
    size_t n=F.pw.GetNumFunctions();
    hmat_t<dcmplx> D(n, 0.0);
    D(0,0)=1.0; D(0,1)=1.0; D(1,1)=1.0;                       // non-uniform => nonlinear v_xc aliases on a coarse grid
    Irrep irr=F.pw.GetIrrep(Spin::None);
    qchem::ChargeDensity::PeriodicIrrepCD<dcmplx> cd(D, &F.pw, ReadOnly<hmat_t<dcmplx>>(F.pw.MakeOverlap()), irr);
    auto dirac=std::make_shared<qchem::Hamiltonian::SlaterExchange>(2.0/3.0);

    auto vxcAt=[&](double relCutoff, size_t& nGfit)
    {
        qcMesh::MeshParams mp; mp.relCutoff=relCutoff;
        qcMesh::RasterGridRegistry ownGrids;   // the test is its own point: its fits' r-grid objects come from here (S3b)
        auto fb=qchem::ChargeDensity::fitbasis_t(F.pw.CreateVxcFitBasisSet(nullptr, {.raster={.grids=&ownGrids, .cover=mp.relCutoff}}));
        nGfit=fb->GetNumFunctions();
        std::unique_ptr<qchem::Hamiltonian::cVxc_DFT> xc(
            new qchem::Hamiltonian::cVxc_DFT(dirac, qchem::ChargeDensity::MakeDensitySampler(qchem::tests::pw::LooseBlocks<dcmplx>(&F.pw), fb), SpinGroup::UnPolarized));
        qchem::Hamiltonian::cDynamic_HT* t=xc.get();
        RefreshTerm(*t, &cd, &F.pw);
        return chmat_t(t->GetMatrix(&F.pw, Spin::None, ChargeDensity::DensityID(&cd)).Ref());
    };
    auto froDiff=[&](const chmat_t& A, const chmat_t& B)
    {
        double s=0.0;
        for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) s+=std::norm(dcmplx(A(i,j))-dcmplx(B(i,j)));
        return std::sqrt(s);
    };

    size_t n1,n4,n8,n16;
    chmat_t M1=vxcAt(1.0,n1), M4=vxcAt(4.0,n4), M8=vxcAt(8.0,n8), M16=vxcAt(16.0,n16);

    // (1) relCutoff <= 4 is the floor (the density ball); above it relCutoff densifies the fit {G}.
    EXPECT_EQ(n1, n4) << "relCutoff below 4 must not cut rho[D] (pin 28)";
    EXPECT_GT(n8, n4);
    EXPECT_GT(n16, n8);

    // (2) the floor reproduces the density-grid FFT route exactly.
    rvec_t rho=DensityGridOf(F.pw).RhoOnGrid(RhoTilde(F.pw, D));
    rvec_t vxc(rho.size());
    for (size_t q=0;q<rho.size();q++) vxc[q]=dirac->GetVxc(rho[q]);
    chmat_t refx=OverlapOnGrid(F.pw, vxc, DensityGridOf(F.pw));
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++)
        EXPECT_NEAR(std::abs(dcmplx(M1(i,j))-dcmplx(refx(i,j))), 0.0, 1e-10);

    // (3) the denser grid CHANGES the matrix (relCutoff is live above the floor) and it GRID-CONVERGES (Cauchy: the later,
    //     finer refinement moves the matrix less than the earlier one).
    double d1=froDiff(M8,M4), d2=froDiff(M16,M8);
    EXPECT_GT(d1, 1e-9);      // the fit grid actually feeds through to the quadrature
    EXPECT_LT(d2, d1);        // convergence
}


// Regression guard for the Hamiltonian-framework cache bug: rDynamic_HT_Imp::GetMatrix must invalidate
// its Irrep-keyed cache when the density changes (else it returns a STALE matrix to any caller that
// didn't happen to call GetTotalEnergy(new cd) in between).  Two different densities (same Irrep, no
// GetEnergy between): the second GetMatrix must reflect the second density, not return the first's
// (uniform => zero) Hartree matrix.  Was a DISABLED known-failure; fixed by the cd-change cache clear.
TEST(PW_Terms, DynamicTermCacheFreshAcrossDensity)
{
    PWFixture F;
    size_t  n=F.pw.GetNumFunctions();
    Irrep   irr=F.pw.GetIrrep(Spin::None);

    hmat_t<dcmplx> D1(n, 0.0);  D1(0,0)=2.0;                            // uniform density
    hmat_t<dcmplx> D2(n, 0.0);  D2(0,0)=1.0; D2(0,1)=1.0; D2(1,1)=1.0;  // modulated density
    qchem::ChargeDensity::PeriodicIrrepCD<dcmplx> cd1(D1,&F.pw, ReadOnly<hmat_t<dcmplx>>(F.pw.MakeOverlap()),irr), cd2(D2,&F.pw, ReadOnly<hmat_t<dcmplx>>(F.pw.MakeOverlap()),irr);

    std::unique_ptr<qchem::Hamiltonian::Vee_Fit<dcmplx>> hart(NewPWHartree(F.pw));
    qchem::Hamiltonian::cDynamic_HT* ht=hart.get();
    using qchem::ChargeDensity::ρ;
    RefreshTerm(*ht, &cd1, &F.pw);
    ht->GetMatrix(&F.pw, Spin::None, ChargeDensity::DensityID(&cd1));                       // reads what the refresh built for cd1
    // THE CONTRACT (KAxisPlan P2): a density the term was not refreshed for is REFUSED -- it used to be served by a
    // self-resetting cache, and before that (the original bug) by cd1's stale matrix.
    EXPECT_THROW(ht->GetMatrix(&F.pw, Spin::None, ChargeDensity::DensityID(&cd2)), std::logic_error);
    RefreshTerm(*ht, &cd2, &F.pw);
    const chmat_t M2 = ht->GetMatrix(&F.pw, Spin::None, ChargeDensity::DensityID(&cd2)).Ref();   // ...and after the refresh, cd2's own matrix

    chmat_t ref2=RepulsionField(F.pw, cd2);                            // the correct V_H for cd2
    double  diff=0.0;
    for (size_t i=0;i<n;i++)
        for (size_t j=i;j<n;j++)
            diff=qchem::NanMax(diff, std::abs(dcmplx(M2(i,j))-dcmplx(ref2(i,j))));
    EXPECT_NEAR(diff, 0.0, 1e-10);
}


// G-space Hartree path: V_H assembled directly from the density's Fourier coefficients rho-tilde(dm)
// (PlaneWave_IBS::MakeFourierDensity -> Repulsion(ΔG_Map)) must equal the real-space route
// (sample rho(r) on the grid -> ForwardDFT -> V_H).  This is the O(n^2) G-space replacement for the
// O(Npts*n^2) pointwise sampling -- the foundation of the FFT speed-up.  Fast: no SCF, one block.
// The ball tail: a Gaussian density on a small ball, its estimate against the energy a larger ball adds (the same rho~ on both).
TEST(PW_Terms, TheBallTailEstimatesWhatALargerBallAdds)
{
    FCCUnitCell cell(10.26);
    Lattice_3D  lat(cell, ivec3_t(1,1,1));
    struct Fitted {double E, tail;};
    auto fitted=[&](double ecut, double p)
    {
        PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(), ivec3_t(1,1,1), ivec3_t(0,0,0), ecut);
        qcMesh::RasterGridRegistry ownGrids;
        std::shared_ptr<const qchem::BasisSet::cFIT_CD_ABS> fb(pw.CreateCDFitBasisSet(nullptr, {.raster={.grids=&ownGrids}}));
        const auto* pk=dynamic_cast<const qchem::BasisSet::G_PoissonKernel*>(fb.get());
        if (!pk) throw std::logic_error("the plane-wave fit basis has no Poisson kernel");
        hmat_t<dcmplx> D(pw.GetNumFunctions(), 1.0);   // every pair, so every G of the ball
        qchem::ΔG_Map rho=RhoTilde(pw, D);
        for (auto& [dm,r] : rho) {const double k=pk->CoulombKernel(dm); r = k>0.0 ? std::exp(-std::numbers::pi/(k*p)) : 0.0;}   // e^{-G^2/4p}
        const auto fit=qchem::Fitting::MakeGSpaceDensityFitter(qchem::tests::pw::LooseBlocks<dcmplx>(&pw), fb);
        fit->DoFit(qchem::Projections(rho));
        return Fitted{fit->HartreeEnergy(), fit->BallTail().value()};
    };
    for (double p : {1.5, 3.0})
    {
        const Fitted small=fitted(4.0,p), large=fitted(12.0,p);
        const double truth=large.E-small.E;
        ASSERT_GT(truth, 0.0);
        EXPECT_GT(small.tail, truth/4.0) << "p " << p;
        EXPECT_LT(small.tail, truth*4.0) << "p " << p;
        EXPECT_LT(large.tail, small.tail) << "p " << p;
    }
}

TEST(PW_Terms, HartreeFromFourierMatchesPointwise)
{
    const double a=10.26;
    FCCUnitCell    cell(a);
    Lattice_3D     lat(cell, ivec3_t(1,1,1));
    PlaneWave_IBS  pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(), ivec3_t(1,1,1), ivec3_t(0,0,0), 4.0);
    size_t n=pw.GetNumFunctions();
    ASSERT_GT(n, 3u);
    Irrep irr=pw.GetIrrep(Spin::None);

    // A non-trivial Hermitian density matrix: a uniform base plus some off-diagonal (cross-G) structure.
    hmat_t<dcmplx> D(n, 0.0);
    for (size_t i=0;i<n;i++) D(i,i)=8.0/double(n);
    D(0,1)=dcmplx(0.10,0.05);
    D(0,2)=dcmplx(-0.07,0.02);
    D(1,2)=dcmplx(0.04,-0.06);
    qchem::ChargeDensity::PeriodicIrrepCD<dcmplx> cd(D, &pw, ReadOnly<hmat_t<dcmplx>>(pw.MakeOverlap()), irr);   // IS-A ScalarFunction rho(r)=phi^H D phi

    chmat_t VA=RepulsionField(pw, cd);                             // real-space: sample + ForwardDFT
    chmat_t VB=HartreeFromRhoTilde(pw, RhoTilde(pw, D));     // G-space: direct from D

    double maxd=0;                                           // the matrices agree elementwise => so does any derived E_H
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) maxd=qchem::NanMax(maxd, std::abs(VA(i,j)-VB(i,j)));
    EXPECT_LT(maxd, 1e-9);
}

} //namespace

// THE STRUCTURE-FACTOR FORCES of the plane-wave PP terms and the Ewald ion-ion term (GeometryOptimizationPlan §13.2; lane B 2026-11-08):
// each term's force at a FIXED (random, Hermitian, genuinely complex: k = b1/4 is not a TRIM) density, driven through the term face
// (tGeometryGradient_HT::AddForces, the density walk to the basis pullback), against the central difference of that term's own energy,
// Re Tr(D V) (+ E_nn for the ion-ion term), at displaced atoms of a distorted two-atom Si cell.  The plane waves do not move, so one
// basis and one density serve every displaced point.  Smooth in τ: at h = 1e-4 the h²/6 |E‴| is ~1e-9, so 2e-6 (relative above 1).
TEST(PW_Terms, ThePPAndIonIonForcesAtFixedDAreTheirEnergysFiniteDifference)
{
    const double a=10.26, h=0.5*a;
    Matrix3D<double> Amat(0.0,h,h,  h,0.0,h,  h,h,0.0);
    auto cell=std::make_shared<UnitCell>(Amat);
    cell->AddAtom(14,rvec3_t(0.0,0.0,0.0));
    cell->AddAtom(14,rvec3_t(0.27,0.24,0.26));
    const ivec3_t N(4,4,4);
    Lattice_3D    lat(*cell, N);
    PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(), N, ivec3_t(1,0,0), 4.0);
    const size_t n=pw.GetNumFunctions();
    hmat_t<dcmplx> D(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++)
        D(i,j)= i==j ? dcmplx(0.3+0.01*((7*i)%11),0.0) : dcmplx(0.02*((3*i+5*j)%7)-0.06, 0.015*((i+3*j)%5)-0.03);
    const Irrep irr=pw.GetIrrep(Spin::None);
    const qchem::ChargeDensity::PeriodicIrrepCD<dcmplx> cd(D, &pw, ReadOnly<hmat_t<dcmplx>>(pw.MakeOverlap()), irr);
    const GTH_PP siPP=GetGTH("Si","LDA",4);
    const qchem::tests::pw::OneBlockBS<dcmplx> whole(&pw);

    using Term=std::unique_ptr<qchem::Hamiltonian::cStatic_HT>;
    auto build=[&](const std::shared_ptr<const Structure>& st)
    {
        std::vector<std::pair<std::string,Term>> t;
        t.emplace_back("Ven_PP_Short",    Term(new qchem::Hamiltonian::Ven_PP_Short(st, &siPP.local, 4.0*st->GetNumAtoms())));
        t.emplace_back("Ven_PP_Long",     Term(new qchem::Hamiltonian::Ven_PP_Long(st, &siPP.local, 4.0*st->GetNumAtoms(), nullptr)));
        t.emplace_back("Ven_PP_NonLocal", Term(new qchem::Hamiltonian::Ven_PP_NonLocal(st, &siPP.nonlocal)));
        t.emplace_back("IonIon",          Term(new qchem::Hamiltonian::IonIon<dcmplx>(st, [](int){return 4.0;})));
        return t;
    };
    auto energy=[&](const qchem::Hamiltonian::cStatic_HT& t)
    {
        const chmat_t M=t.GetMatrix(&pw, Spin::None).Ref();
        double e=0.0; for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) e+=std::real(std::conj(dcmplx(D(i,j)))*dcmplx(M(i,j)));
        EnergyBreakdown eb; t.GetEnergy(eb, &cd);
        return e+eb["Enn"];   // the ion-ion term's constant; the PP terms' E_alphaZ is N·α, fixed at fixed D and cell
    };
    std::vector<rvec3_t> R; cell->ForEachSite([&](int, const rvec3_t& r, bool){ R.push_back(r); });
    const std::shared_ptr<const Structure> st=cell;
    const auto terms=build(st);
    for (size_t t=0;t<terms.size();t++)
    {
        const auto& g=dynamic_cast<const qchem::Hamiltonian::tGeometryGradient_HT<dcmplx>&>(*terms[t].second);
        EXPECT_EQ(g.MissingdE_dR(&whole, st.get()), "") << terms[t].first;
        rvec3vec_t F(R.size(), rvec3_t(0,0,0));
        g.AddForces(F, &cd, st.get());
        const double dh=1e-4; double largest=0.0;
        for (size_t A=0;A<R.size();A++) for (int k=0;k<3;k++)
        {
            auto E=[&](double s){ auto Rs=R; (k==0 ? Rs[A].x : k==1 ? Rs[A].y : Rs[A].z)+=s;
                                  std::shared_ptr<Structure> m=cell->Clone(); m->MoveSites(Rs);
                                  return energy(*build(m)[t].second); };
            const double fd=-(E(dh)-E(-dh))/(2*dh), an = k==0 ? F[A].x : k==1 ? F[A].y : F[A].z;
            EXPECT_NEAR(an, fd, 2e-6*std::max(1.0,std::fabs(fd))) << terms[t].first << ", atom " << A << " axis " << k;
            largest=qchem::NanMax(largest, std::fabs(fd));
        }
        EXPECT_GT(largest, 1e-3) << terms[t].first << " moves with the atoms";
    }
}

// THE PW BALL-ROUTE XC IS VARIATIONAL (OpenWork §3 "PW ball-route XC is non-variational", V-XC-ONE-TERM): the term's Fock block is the
// derivative of its own energy, H_xc = dE_xc/dD, so a converged SCF sits at a stationary point and the energy is second order in the
// density error.  At a fixed density D (near-uniform so rho > 0, genuinely complex: k = b1/4 is not a TRIM) and a Hermitian direction
// Δ, the central difference of E_xc(D + sΔ) must equal Re Tr(H Δ).  Central difference at s = 1e-4: h²/6 |E'''| is far below 1e-9.
TEST(PW_Terms, TheXCMatrixIsItsEnergysDerivative)
{
    const double a=10.26, h=0.5*a;
    Matrix3D<double> Amat(0.0,h,h,  h,0.0,h,  h,h,0.0);
    auto cell=std::make_shared<UnitCell>(Amat);
    cell->AddAtom(14,rvec3_t(0.0,0.0,0.0));
    cell->AddAtom(14,rvec3_t(0.25,0.25,0.25));
    const ivec3_t N(4,4,4);
    Lattice_3D    lat(*cell, N);
    PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(), N, ivec3_t(1,0,0), 4.0);
    const size_t n=pw.GetNumFunctions();
    const Irrep irr=pw.GetIrrep(Spin::None);
    hmat_t<dcmplx> D(n), Delta(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++)
    {
        D(i,j)    = i==j ? dcmplx(8.0/double(n),0.0) : dcmplx(0.004*((3*i+5*j)%7)-0.012, 0.003*((i+3*j)%5)-0.006);
        Delta(i,j)= i==j ? dcmplx(0.01*((5*i)%7)-0.03,0.0) : dcmplx(0.01*((2*i+7*j)%5)-0.02, 0.01*((4*i+j)%3)-0.01);
    }
    auto dirac=std::make_shared<qchem::Hamiltonian::SlaterExchange>(2.0/3.0);
    auto lda=std::make_shared<qchem::Hamiltonian::CompositeExFunctional>(std::vector<std::shared_ptr<qchem::Hamiltonian::ExFunctional>>
        {std::make_shared<qchem::Hamiltonian::SlaterExchange>(2.0/3.0), std::make_shared<qchem::Hamiltonian::VWN_Correlation>()});
    std::vector<std::pair<std::string,std::unique_ptr<qchem::Hamiltonian::cDynamic_HT>>> terms;
    terms.emplace_back("Exc", NewPWXC(pw, dirac));
    terms.emplace_back("Exc", NewPWXC(pw, lda));
    terms.emplace_back("Eee", NewPWHartree(pw));
    for (const auto& [key,term] : terms) {
    const qchem::Hamiltonian::cDynamic_HT* t=term.get();
    auto energy=[&](double s)
    {
        const hmat_t<dcmplx> Ds=D+s*Delta;
        const qchem::ChargeDensity::PeriodicIrrepCD<dcmplx> cd(Ds, &pw, ReadOnly<hmat_t<dcmplx>>(pw.MakeOverlap()), irr);
        t->RefreshForDensity(static_cast<const qchem::ChargeDensity::ρ*>(&cd));
        EnergyBreakdown eb; t->GetEnergy(eb, &cd);
        return eb[key];
    };
    const qchem::ChargeDensity::PeriodicIrrepCD<dcmplx> cd0(D, &pw, ReadOnly<hmat_t<dcmplx>>(pw.MakeOverlap()), irr);
    RefreshTerm(*t, &cd0, &pw);
    const chmat_t H=t->GetMatrix(&pw, Spin::None, ChargeDensity::DensityID(&cd0)).Ref();
    double an=0.0, anT=0.0;
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++)
    {
        an +=std::real(dcmplx(H(i,j))*dcmplx(Delta(j,i)));
        anT+=std::real(dcmplx(H(i,j))*dcmplx(Delta(i,j)));
    }
    const double ds=1e-4, fd=(energy(ds)-energy(-ds))/(2*ds);
    std::cout << "[FD " << key << "] n=" << n << " fd=" << std::setprecision(14) << fd << " Tr(H Delta)=" << an << " Tr(H Delta^T)=" << anT
              << " rel=" << std::fabs(an-fd)/std::fabs(fd) << std::endl;
    EXPECT_NEAR(an, fd, 1e-9*std::max(1.0,std::fabs(fd))) << key;
    }
}

// I3 ON PLANE-WAVE ORBITALS (V-XC-ONE-TERM step 4): the >= 4 Ecut ball holds every orbital pair, so the ball's series synthesized at Becke
// points IS rho[D] there, and H (the exact adjoint: the ball's projection of v from the points) is dE/dD.  e = rho^2: E is exactly
// quadratic in s, so the central difference has no truncation error and a large step is right.
TEST(PW_Terms, TheBallAtBeckePointsIsItsEnergysDerivative)
{
    const double a=10.26, h=0.5*a;
    Matrix3D<double> Amat(0.0,h,h,  h,0.0,h,  h,h,0.0);
    auto cell=std::make_shared<UnitCell>(Amat);
    cell->AddAtom(14,rvec3_t(0.0,0.0,0.0));
    cell->AddAtom(14,rvec3_t(0.25,0.25,0.25));
    const ivec3_t N(4,4,4);
    Lattice_3D    lat(*cell, N);
    PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(), N, ivec3_t(1,0,0), 4.0);
    const size_t n=pw.GetNumFunctions();
    const Irrep irr=pw.GetIrrep(Spin::None);
    hmat_t<dcmplx> D(n), Delta(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++)
    {
        D(i,j)    = i==j ? dcmplx(8.0/double(n),0.0) : dcmplx(0.004*((3*i+5*j)%7)-0.012, 0.003*((i+3*j)%5)-0.006);
        Delta(i,j)= i==j ? dcmplx(0.01*((5*i)%7)-0.03,0.0) : dcmplx(0.01*((2*i+7*j)%5)-0.02, 0.01*((4*i+j)%3)-0.01);
    }
    const qcMesh::MeshParams becke=qcMesh::BeckeXCParams(30, -1.0, 11);
    BasisSet::FitQuadrature quad=MakeMeshMaker(*cell)->Make(becke, qcMesh::NoSymmetry());
    qcMesh::RasterGridRegistry ownGrids;   // the test is its own point: its fits' r-grid objects come from here (S3b)
    const qchem::ChargeDensity::fitbasis_t fb(pw.CreateVxcFitBasisSet(nullptr, {.raster={.grids=&ownGrids}}));
    const auto s=qchem::ChargeDensity::MakeDensitySampler(qchem::tests::pw::LooseBlocks<dcmplx>(&pw), fb, quad);
    auto energy=[&](double t)
    {
        const qchem::ChargeDensity::PeriodicIrrepCD<dcmplx> cd(hmat_t<dcmplx>(D+t*Delta), &pw, ReadOnly<hmat_t<dcmplx>>(pw.MakeOverlap()), irr);
        s->RefreshForDensity(&cd, false);
        rvec_t e=s->Rho(&cd);
        for (auto& x : e) x*=x;
        return s->Integrate(e);
    };
    const qchem::ChargeDensity::PeriodicIrrepCD<dcmplx> cd0(D, &pw, ReadOnly<hmat_t<dcmplx>>(pw.MakeOverlap()), irr);
    s->RefreshForDensity(&cd0, false);
    rvec_t v=s->Rho(&cd0);
    v*=2.0;
    const chmat_t H=s->Matrix(&pw, v);
    double an=0.0;
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) an+=std::real(dcmplx(H(i,j))*dcmplx(Delta(j,i)));
    const double ds=1.0, fd=(energy(ds)-energy(-ds))/(2*ds);
    std::cout << "[FD PW orbitals, ball at Becke] n=" << n << " points=" << s->NumPoints() << " fd=" << std::setprecision(14) << fd
              << " Tr(H Delta)=" << an << " rel=" << std::fabs(an-fd)/std::fabs(fd) << std::endl;
    EXPECT_NEAR(an, fd, 1e-9*std::max(1.0,std::fabs(fd)));
}
