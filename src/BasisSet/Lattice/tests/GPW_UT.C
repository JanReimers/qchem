// File GPW_UT.C  GPW at Gamma: periodic Gaussian 1-electron integrals + the DFT-tier collocation primitive.
//
// GPW puts GAUSSIAN orbitals on a lattice.  Its one-electron matrices are lattice sums of the ordinary
// (finite) two-centre integrals,  M_ij = Sum_R <chi_i | O | chi_j(.-R)>, computed by the molecular Gaussian
// basis (Gaussian::LatticeSum1E) and delegated to by GPW_Evaluator; GPW_IBS is the thin Orbital_1E_IBS on top.
//
// 1E validation mirrors L_PP: the SAME Si valence Gaussian basis gives the SAME overlap / kinetic (<p^2>) /
// nuclear matrices whether the atom is a finite Molecule or centred in a large periodic UnitCell.  Two teeth:
//   (1) home cell only (R={0}): GPW reproduces the finite matrices EXACTLY (same analytic M&D kernels);
//   (2) with the periodic images summed in: GPW matches to the (tiny) image tail, shrinking as the cell grows.
//
// DFT tier: GPW's genuinely-new primitive is COLLOCATION (rho=sum D chi chi on a grid -> FFT -> Poisson;
// integrate a grid potential back against the Gaussians).  Two grid-convergent checks isolate collocate +
// integrate-back against the analytic overlap, without a full SCF: the G=0 collocation weight is the grid-
// quadrature overlap, and a constant potential integrates back to V0*<i|j>.  (A physically rigorous periodic
// nuclear attraction (Ewald), general-k Bloch phases, and the full periodic SCF energy are later increments.)
#include "gtest/gtest.h"
#include <memory>
#include <map>
#include <array>
#include <algorithm>
#include <cmath>
#include <complex>
#include <chrono>
#include <cstdlib>   // getenv/atof (the ill-conditioned charge probe's Ecut knob)
#include <iostream>
#include <stdexcept>   // std::invalid_argument (the B2 foreign-bra refusal)

import qchem.Structure;                         // Molecule, Atom
import qchem.Constants;   // Fourπ, π
import qchem.UnitCell;                          // UnitCell
import qchem.BasisSet.Gaussian.MnD_Engine;
import qchem.BasisSet;                          // Real_BS
import qchem.BasisSet.Orbital_1E_IBS;           // Real_OIBS / Complex_OIBS + cached Overlap()/Kinetic(), MakeNuclear()
import qchem.BasisSet.Gaussian.Point.Factory;         // Gaussian::Factory, BasisSetData/Engine/Angular
import qchem.BasisSet.Gaussian.PG_Cart;         // direct PG_Cart construction (the diffuse-d V_long oracle gate)
import qchem.BasisSet.Gaussian.Lattice.GPW_IBS;       // GPW_IBS (the basis under test)
import qchem.Tests.GPW_TestBlock;   // a bare GPW block WITH the ladder its fits come from (S4c step 3: a block holds none)
using qchem::tests::gpw::GpwTestBlock;
using qchem::tests::gpw::tGpwTestBlock;
import qchem.BasisSet.Gaussian.Lattice.SphericalLatticeView; // MakeSphericalLatticeView (the atom-centred overlap's d gate)
import qchem.Pseudopotential.SeparablePotential; // HGH_SeparablePotential + the _R / _Gaussian faces (KB gate)
import qchem.Pseudopotential.GTH_Potentials;     // GetGTH (the Si GTH-LDA-q4 projector data)
import qchem.BasisSet.Gaussian.Lattice.GPW_Evaluator; // GPW_Evaluator (tests may cheat-import internals) -- DFT tier
import qchem.BasisSet.Gaussian.Lattice.GPWTolerances; // AliasTail / GridAccuracy (the rigorous accuracy math)
import qchem.BasisSet.Gaussian.Lattice.LatticeSum1E;     // Gaussian::LatticeSum1E::CollocateDensity (analytic collocation)
import qchem.LASolver;                       // LASolver<dcmplx> (the k=1/4 spectrum gate)
import qchem.Symmetry.Factory;               // BlochFactory (arbitrary-shift k for the k=1/4 continuity gate)
import qchem.BasisSet.DeltaFit_IBS;          // DeltaFit_IBS (the delta representation's OverlapDiagonal gate)
import qchem.Fitting.FitOperations;          // OrthogonalFit -- the projection/metric invariant this gate pins
import qchem.Mesh.Quadrature;                // qcMesh::Mesh (the delta basis's quadrature)
import qchem.Symmetry.Lattice_3D.SpaceGroup;     // SpaceGroup::Detect
import qchem.BasisSet.GMap;            // PairProjection<dcmplx> / ΔG_Map (the collocation tensor + rho-tilde)
import qchem.Blaze;                             // hmat_t element access / rows()
import qchem.Vector3D;                          // rvec3_t arithmetic (r + R0)
import qchem.Types;
import qchem.Reporting;                         // report::Begin/End + CurrentRunReport (the alias calibration reads the grid audit)
import qchem.Symmetry.Lattice_3D.BlochOperationRep; // BuildBlochOperationRep / ImageOfK (the P4 OrbitalImage gates)
import qchem.Symmetry.Lattice_3D.BlochQN;           // Getk (a block's fractional k)
import qchem.Parallel;                          // ScopedWorkerThreads (the +U overlap's thread-count identity gate)
import qchem.MeshFactory;   // MakeMeshMaker (the GPW block demands its cell's mesh maker, V-MESH-FACTORY §4.4)
import qchem.BasisSet.Internal.ThreeCentreSource;   // the per-block tables' faces (tests may cheat)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
using qchem::BasisSet::Gaussian::MakeMnD_Engine;

using namespace qchem;
using BasisSet::Real_BS;
using BasisSet::Real_OIBS;
using BasisSet::Complex_OIBS;
using BasisSet::Gaussian::GPW_IBS;
using BasisSet::Gaussian::GPW_Evaluator;
using qchem::BasisSet::Gaussian::BasisSetData;
using qchem::BasisSet::Gaussian::GPWTolerances;

namespace
{
//! A raster at the AUTO floor with G_N twice the ball edge on every level, i.e.
//! x = G_N^2/p = 16 at the tightest pair each level serves (the ball's own raster delivers x = 4 there).  The exact-quadrature gates.
GPWTolerances TwiceBallRasters()
{
    GPWTolerances t;
    t.rasterX=t.vlocRasterX=t.xcRasterX=16.0;
    return t;
}

// The collocation TOLERANCE POLICY these direct-face gates run under (doc/OldPlans/ScreeningPlan.md).  The tree's
// DEFAULT is D-aware, so this is what the SCF path hands the same two faces -- which is what makes the
// numbers pinned below the ones a real run produces.  A geometry-only arm would be a different gate, not a
// different spelling of this one.
const qchem::BasisSet::Gaussian::LatticeScreener& TheScreener()
{
    static const qchem::BasisSet::Gaussian::DAwareScreener s(qchem::BasisSet::Gaussian::CollocationEps());
    return s;
}

// The valence Si Gaussian basis (SIPP, Cartesian) on ANY structure -- the L_PP builder.  The Engine argument
// is the integral-engine switch point (see Gaussian::LatticeSum1E): Engine::MnD here (its AtCenter + analytic
// 2C kernels make the periodic sum exact/trivial); Engine::LibCint would be the faster path once PG_LibCint
// realises LatticeSum1E -- GPW itself is unchanged either way.
std::unique_ptr<Real_BS> MakeBasis(const Structure& st)
{
    return std::unique_ptr<Real_BS>(
        BasisSet::Gaussian::Factory(BasisSetData::SIPP, &st,
                                    BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
}

// The single orbital block of a raw (no-SALC) single-atom basis (real or complex flavour).
template <class OIBS> const OIBS* OrbitalBlock(const Real_BS& bs)
{
    const OIBS* only=nullptr; int count=0;
    for (auto ibs : bs.Iterate<OIBS>()) { only=ibs; count++; }
    EXPECT_EQ(count,1) << "expected one orbital block for the raw single-atom basis";
    return only;
}

// Relative Frobenius distance  ||Re(A) - B||_F / ||B||_F  (A complex GPW matrix, B the real finite matrix).
template <class CM, class RM> double RelDiff(const CM& A, const RM& B)
{
    const size_t n=B.rows();
    double num=0.0, den=0.0;
    for (size_t i=0;i<n;i++)
        for (size_t j=0;j<n;j++)
        {
            double d=std::real(A(i,j))-B(i,j);
            num+=d*d; den+=B(i,j)*B(i,j);
        }
    return std::sqrt(num/den);
}

// Largest |Im| over a complex matrix (must be ~0 at Gamma).
template <class CM> double MaxImag(const CM& A)
{
    const size_t n=A.rows();
    double m=0.0;
    for (size_t i=0;i<n;i++)
        for (size_t j=0;j<n;j++) m=qchem::NanMax(m, std::fabs(std::imag(A(i,j))));
    return m;
}

// The finite-Si reference matrices (atom at the origin): overlap, <p^2>, nuclear.  Translation-invariant, so
// they equal the GPW home-cell (R=0) matrices for the same atom centred anywhere in the cell.
struct FiniteRef
{
    std::shared_ptr<Molecule>   mol;
    std::unique_ptr<Real_BS>    bs;
    const Real_OIBS*            orb;
    FiniteRef()
        : mol(std::make_shared<Molecule>())
    {
        mol->Insert(Site{14, {0,0,0}});
        bs = MakeBasis(*mol);
        orb= OrbitalBlock<Real_OIBS>(*bs);
    }
};
} //anon

// Tooth (1): home cell only -- GPW reproduces the finite matrices EXACTLY (R=0 IS the finite integral).
TEST(GPW, HomeCellMatchesFiniteExactly)
{
    FiniteRef fin;

    const double a=20.0;
    UnitCell cell(a);
    cell.AddAtom(14,{0.5,0.5,0.5});
    std::shared_ptr<const Real_BS> molCell = MakeBasis(cell);

    GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), molCell, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut=*/0.0,
                BasisSet::Gaussian::CellImages::HomeCellOnly); // the finite-molecule mode
    const Complex_OIBS& g = gpw;

    ASSERT_EQ(g.GetNumFunctions(), fin.orb->GetNumFunctions());
    EXPECT_LT(MaxImag(g.MakeOverlap()),        1e-14);
    EXPECT_LT(MaxImag(g.MakeKinetic()),        1e-14);
    EXPECT_LT(MaxImag(g.MakeNuclear(&cell)),   1e-13);
    EXPECT_LT(RelDiff(g.MakeOverlap(),      fin.orb->MakeOverlap()),        1e-12);
    EXPECT_LT(RelDiff(g.MakeKinetic(),      fin.orb->MakeKinetic()),        1e-12);
    EXPECT_LT(RelDiff(g.MakeNuclear(&cell), fin.orb->MakeNuclear(fin.mol.get())), 1e-12);
}

// Tooth (2): sum the periodic images in.  GPW matches the finite matrices to the image tail, and the tail
// shrinks as the cell grows (the large-cell limit).  Overlap / kinetic are compact, so the tail is tiny.
TEST(GPW, LatticeSumConvergesToFiniteAsCellGrows)
{
    FiniteRef fin;

    auto overlapResidual = [&](double a)->double
    {
        UnitCell cell(a);
        cell.AddAtom(14,{0.5,0.5,0.5});
        std::shared_ptr<const Real_BS> molCell = MakeBasis(cell);
        GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), molCell, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut=*/0.0); // periodic (images internal)
        const Complex_OIBS& g = gpw;
        EXPECT_LT(MaxImag(g.MakeOverlap()), 1e-13);          // still real at Gamma
        return RelDiff(g.MakeOverlap(), fin.orb->MakeOverlap());
    };

    // Clean exponential large-cell convergence (measured: ~two orders of magnitude per +4 a.u.):
    //   a=14 -> 1.5e-2,  a=22 -> 7.9e-6,  a=30 -> 5.9e-11.
    const double r14 = overlapResidual(14.0);
    const double r22 = overlapResidual(22.0);
    const double r30 = overlapResidual(30.0);

    EXPECT_GT(r14, r22);          // the image tail shrinks monotonically as the cell grows
    EXPECT_GT(r22, r30);
    EXPECT_LT(r30, 1e-9);         // and vanishes in the large-cell limit (GPW -> the finite molecule)
}

// === DFT tier: the collocation primitive =============================================================
// GPW's genuinely-new machinery is COLLOCATION: build rho(r)=sum D chi chi on a real grid, FFT to rho-tilde,
// Poisson for Hartree, integrate a grid potential back against the Gaussians for the KS matrix.  Two clean
// grid-convergent checks isolate the collocate + integrate-back primitives against the analytic overlap,
// without needing a full SCF / pseudopotential / G=0 background.
namespace
{
// The G=0 column of a collocation tensor (the fit function G_c = 0).
int G0Column(const PairProjection<dcmplx>& t)
{
    for (size_t c=0;c<t.columns.size();c++)
    {
        const ivec3_t& dm=t.columns[c].dm;
        if (dm.x==0 && dm.y==0 && dm.z==0) return int(c);
    }
    return -1;
}
} //anon

// Collocate (through the SCF seam): the G=0 component of the tensor's matrix-free `apply` map is the collocated
// charge, apply(D)[0]*Omega = Integral rho = Tr(D S), which must match the analytic 1E overlap trace as the
// density grid resolves the Gaussian products.  This exercises exactly what Contract runs in the SCF.
TEST(GPW, CollocationOverlapMatchesAnalytic)
{
    const double a=10.0;
    UnitCell cell(a);
    cell.AddAtom(14,{0.5,0.5,0.5});
    std::shared_ptr<const Real_BS> molCell = MakeBasis(cell);
    GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), molCell, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut=*/30.0);
    // REFERENCE: the analytic collocation always sums the SCREENED cross-cell pair offsets, so the collocated
    // charge is Tr(D S^Bloch) -- the screened-complete Bloch overlap (generous Rcut enumeration; SIPP's diffuse
    // alpha=0.06 reaches several cells even in this box), NOT the home-only overlap.
    GpwTestBlock gpwRef(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), molCell, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut=*/0.0);

    const auto& ev = gpw;
    PairProjection<dcmplx> ov = ev.Overlap3CTensor();
    ASSERT_GE(G0Column(ov), 0);
    ASSERT_TRUE(bool(ov.apply)) << "the GPW tensor must carry the matrix-free analytic-collocation map";

    const auto S = static_cast<const Complex_OIBS&>(gpwRef).MakeOverlap();   // Bloch overlap S^Bloch (real at Gamma)
    const size_t n = S.rows();
    chmat_t D(n);                    // D = identity -> Integral rho = Tr(S^Bloch)
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)=(i==j)?dcmplx(1.0):dcmplx(0.0);
    ΔG_Map rho = Contract(ov, D);                      // the SCF's own contraction (dispatches to apply)
    const double integral = std::real(rho[ivec3_t(0,0,0)]) * ov.volume;
    double trS=0.0; for (size_t i=0;i<n;i++) trS += std::real(dcmplx(S(i,i)));
    EXPECT_NEAR(integral, trS, 6e-2*std::fabs(trS));   // collocated charge == Bloch overlap trace to grid accuracy
}

// D-CACHE-BYTES-MATRIXFREE (2) (lane G 2026-12-20): a GPW 3-centre tensor is MATRIX-FREE, so its bytes are what its closures hold; the
// producer builds the fit grid's ladder ONCE, shares it across every closure and states it in PairProjection::heldBytes (the cache tally
// reads it).  Gate: both tensors on the block's own grid state exactly the coarse levels of the block's ladder (level 0, the fit grid, is
// its owner's), counted once -- not zero (the old tally's 0 B), and not once per closure.
TEST(GPW, ThreeCentreTensorsStateTheirSharedLadderOnce)
{
    UnitCell cell(10.0);
    cell.AddAtom(14,{0.5,0.5,0.5});
    std::shared_ptr<const Real_BS> mol = MakeBasis(cell);
    const GPWTolerances t;
    const auto ladder=BasisSet::Gaussian::MakeRasterLadder(cell, *mol, {.densityEcut=30.0, .tol=t}, std::make_shared<qcMesh::RasterGridRegistry>());
    const GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0)),
                      mol, ladder, BasisSet::Gaussian::MakeLatticeScreener(true, BasisSet::Gaussian::DensityEps(t)), nullptr, BasisSet::Gaussian::CellImages::Periodic, {}, t);
    const auto& ev = gpw;
    const auto& L=ladder->Levels();   // the block's own grid's ladder (the no-arg tensors' fit grid is level 0)
    ASSERT_GT(L.levels.size(), 1u) << "the gate needs a ladder with coarse levels";
    double want=double(L.levels.size())*(sizeof(ivec3_t)+sizeof(double));   // the per-level N and ecut lists
    for (size_t l=1;l<L.levels.size();l++) want+=sizeof(*L.levels[l])+double(L.levels[l]->Gs().size())*sizeof(ivec3_t);
    const PairProjection<dcmplx> ov=ev.Overlap3CTensor(), rep=ev.Repulsion3CTensor();
    EXPECT_EQ(ov.heldBytes, want)  << "Overlap3C states its ladder's coarse levels once";
    EXPECT_EQ(rep.heldBytes, want) << "Repulsion3C states its ladder's coarse levels once";
}

// SHARPEST-PAIR charge conservation (doc/GPWPlan.md 0b').  MEASURED FINDING this test PINS: the collocated
// CHARGE of even the sharpest pair (the alpha_max+alpha_max product, whose pair->level requirement exceeds
// the reference grid) is exact to ~1e-9 WITH OR WITHOUT the top completion rung -- the G=0 coefficient
// survives the per-level BALL truncation by construction (only G>ball content is discarded), and the
// pow2-padded rasters keep the box SAMPLING error at ~e^{-50}.  So ball truncation is an ENERGY-tail
// effect (e^{-ecut/2p} coupling to V_H/v_xc), NEVER a charge leak -- and any e-scale grid-charge loss in
// an SCF must come from elsewhere (see DISABLED_IllConditionedChargeProbe: enumeration-scheme mismatch).
// The gate loads exactly that pair (unit D on the sharpest function, found via the kinetic diagonal
// <p^2> ~ alpha -- no exponent crosses the interface) and pins its collocated charge tight.
TEST(GPW, SharpestPairChargeConservation)
{
    const double a=10.0;
    UnitCell cell(a);
    cell.AddAtom(14,{0.5,0.5,0.5});
    std::shared_ptr<const Real_BS> mol = MakeBasis(cell);
    GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut AUTO*/-1.0, BasisSet::Gaussian::CellImages::Periodic, 2.0,
                4.0, BasisSet::PlaneWave::RasterFields::HartreeXC, TwiceBallRasters());   // EXACT-QUADRATURE gate (production: sized from eps)
    const auto& ev = gpw;
    const Complex_OIBS&  g  = gpw;
    const size_t n=g.GetNumFunctions();

    const auto T=g.MakeKinetic();                 // <p^2>_ii ~ alpha_i: the max diagonal marks the sharpest function
    size_t is=0;
    for (size_t i=1;i<n;i++) if (std::real(dcmplx(T(i,i)))>std::real(dcmplx(T(is,is)))) is=i;

    chmat_t D(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)=dcmplx(0.0);
    D(is,is)=dcmplx(1.0);                      // unit load on the sharpest product -- the top rung's customer

    PairProjection<dcmplx> ov=ev.Overlap3CTensor();
    ASSERT_TRUE(bool(ov.apply));
    ΔG_Map rho=Contract(ov, D);
    const double integral=std::real(rho[ivec3_t(0,0,0)])*ov.volume;
    const auto S=g.MakeOverlap();
    const double ref=std::real(dcmplx(S(is,is)));   // = 1 (normalized; the tight function's images are ~e^{-alpha a^2})
    std::cout << "[sharpest pair] i*=" << is << "  <p^2>_ii=" << std::real(dcmplx(T(is,is)))
              << "  Integral rho=" << integral << "  S_ii=" << ref
              << "  rel=" << std::fabs(integral-ref)/ref << std::endl;
    EXPECT_NEAR(integral, ref, 1e-4*ref) << "sharpest-pair collocated charge (the 0b' top-rung gate)";
}

// ILL-CONDITIONED-LOAD charge probe (doc/GPWPlan.md 0b' investigation) -- THE instrument that root-caused
// the NaF iteration-1 grid-charge loss.  D = S^-1 is the clean probe: PSD, entries ~1/lambda_min (the
// loading a mid-slosh SCF on a near-singular basis produces), and Tr(D S) = n EXACTLY, so
// [Integral rho - n] measures the |D|-amplified collocation error directly.  MEASURED (2026-07-16):
//   - Rcut=2a (the NaF SCF's setting): err = -2.247 e at max|D|=450 -- GRID-INDEPENDENT (identical at
//     Ecut=40 and auto=160, across different fp32 tiering) => an ANALYTIC mismatch, not noise: the
//     collocation enumerates its cross-cell offsets INTERNALLY to the complete magnitude screen (pair
//     reach ~33 au for VALENCE_LOWQ_SR), while S is built over the caller's Rcut=2a=17.5 au images --
//     the "two self-consistent schemes" pin violated by the config.  Mid-slosh D loads exactly the
//     near-null (diffuse) directions where the truncated S is most wrong -> the e-scale charge swings.
//   - Rcut=AUTO (complete): err/|D| drops ~15000x; the complete-enumeration S is however genuinely
//     near-singular (lambda_min ~ 1e-6, |S^-1| ~ 1e6 -- the 2a truncation was doubling as a conditioning
//     crutch).  Residual at |D|~1e6: -0.361 pure-fp64 vs -0.355 with fp32 streams => the fp32 tier
//     contributes ~7e-3 and the kScreenEps screening tails ~0.36 EVEN at million-scale loading -- the
//     precision machinery is vindicated; per-term floors hold.
// Knobs: GPW_ILLCOND_ECUT (-1 = production auto), GPW_ILLCOND_RCUT (-1 = AUTO; default 2a = the SCF's).
// DISABLED: minutes-long stream builds; run explicitly when investigating conditioning/enumeration.
TEST(GPW, IllConditionedChargeProbe)   // RE-ENABLED 2026-09-15 (TE phase 5): seconds, not minutes, since the 2026-08 box-walk work
{
    const double a=8.73;                                     // the NaF rocksalt cell (GPW_SCF_UT's)
    FCCUnitCell cell(a);
    cell.AddAtom(11,{0,0,0});
    cell.AddAtom(9, {0.5,0.5,0.5});
    std::shared_ptr<const Real_BS> mol(BasisSet::Gaussian::Factory(
        BasisSetData::VALENCE_LOWQ_SR, &cell, BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    const char* e=std::getenv("GPW_ILLCOND_ECUT");
    const double ecut=e?std::atof(e):40.0;
    // NOTE (banish-Rcut): the historical Rcut=2a leg that MEASURED the -2.247 e scheme mismatch is now
    // UNREPRESENTABLE -- enumeration lives inside the seam and no truncated configuration can be built.
    // The probe now reports the complete-enumeration error only (precision floors under extreme loading).
    GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), ecut);
    const auto& ev=gpw;
    const Complex_OIBS&  g =gpw;
    const size_t n=g.GetNumFunctions();

    // D = S^-1 (real at Gamma): PSD with ~1/lambda_min entries; Tr(D S) = n exactly.
    const auto S=g.MakeOverlap();
    rmat_t Sr(n,n);
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) Sr(i,j)=std::real(dcmplx(S(i,j)));
    rmat_t Si=blazem::inv(Sr);
    double dmax=0.0;
    chmat_t D(n);
    for (size_t i=0;i<n;i++)
        for (size_t j=i;j<n;j++) { D(i,j)=dcmplx(0.5*(Si(i,j)+Si(j,i)),0.0); dmax=qchem::NanMax(dmax,std::fabs(Si(i,j))); }

    PairProjection<dcmplx> ov=ev.Overlap3CTensor();
    ASSERT_TRUE(bool(ov.apply));
    ΔG_Map rho=Contract(ov, D);
    const double integral=std::real(rho[ivec3_t(0,0,0)])*ov.volume;
    std::cout << "[illcond probe] Ecut=" << ecut << "  n=" << n << "  max|D|=" << dmax
              << "  Integral rho=" << integral << "  Tr(D S)=" << double(n)
              << "  err=" << integral-double(n) << std::endl;
}

// Integrate-back: a CONSTANT potential V(r)=V0 (Vtilde nonzero only at G=0) must give <chi_i|V0|chi_j> = V0 S_ij
// (grid-quadrature).  This validates OverlapMatrix (the RhoOnGrid inverse-FFT + the grid quadrature adjoint).
TEST(GPW, OverlapWithConstantFieldEqualsV0Overlap)
{
    const double a=10.0;
    UnitCell cell(a);
    cell.AddAtom(14,{0.5,0.5,0.5});
    std::shared_ptr<const Real_BS> molCell = MakeBasis(cell);
    GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), molCell, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut=*/30.0);
    // REFERENCE: the analytic integrate-back sums the screened cross-cell offsets, so a constant field gives
    // V0 * S^Bloch (screened-complete Bloch overlap), not V0 * S_home -- see CollocationOverlapMatchesAnalytic.
    GpwTestBlock gpwRef(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), molCell, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut=*/0.0);

    const auto& ev = gpw;
    const double V0 = 0.7;
    const chmat_t M = ev.OverlapMatrix([V0](const ivec3_t& dm)->dcmplx
        { return (dm.x==0 && dm.y==0 && dm.z==0) ? dcmplx(V0) : dcmplx(0.0); });

    const auto S = static_cast<const Complex_OIBS&>(gpwRef).MakeOverlap();
    const size_t n = S.rows();
    double num=0.0, den=0.0;
    for (size_t i=0;i<n;i++)
        for (size_t j=0;j<n;j++)
        {
            double m = std::real(M(i,j));
            double s = V0*std::real(S(i,j));
            double d=m-s; num+=d*d; den+=s*s;
        }
    EXPECT_LT(std::sqrt(num/den), 6e-2);   // <i|V0|j> == V0<i|j> to grid accuracy (== the collocation residual)
}

// ANALYTIC COLLOCATION charge conservation (GPWPlan.md S0 Increment A -- the CP2K rewrite).
// LatticeSum1E::CollocateDensity collocates rho = Sum_ij D_ij chi_i chi_j analytically per pair on compact
// exp-tail boxes, modulo-wrapped onto the grid (NO image sum, NO Rcut).  The defining invariant: Integral of
// the collocated rho over the cell equals Tr(D S) (the density integrates to the electron count) -- to grid
// tolerance.  Tested with the atom in the INTERIOR (no wrap) AND at the CORNER {0,0,0} (the box wraps around
// every face -> exercises the modulo-wrap-IS-the-image-sum mechanism; charge must be identical, translation-
// invariant, with no ringing).  Kernel-level, K=1 (single grid); the multi-grid ladder is exercised by the
// seam-level gates below.
TEST(GPW, AnalyticCollocationConservesCharge)
{
    auto probe=[](const rvec3_t& frac, const char* where)->double
    {
        const double a=12.0;
        UnitCell cell(a);
        cell.AddAtom(14, frac);                                     // Si
        std::shared_ptr<const Real_BS> mol = MakeBasis(cell);       // SIPP Si
        GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut*/12.0);
        // REFERENCE: Tr(D S^Bloch) -- the collocation always includes the screened cross-cell pair offsets
        // (SIPP's diffuse alpha=0.06 reaches neighbour cells even at a=12), so the home-only Tr(D S) is ~3% off.
        GpwTestBlock gpwRef(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut*/0.0);
        const auto& ev=gpw;
        const auto* lat=dynamic_cast<const BasisSet::Gaussian::Periodic_Gaussian_IBS*>(OrbitalBlock<Real_OIBS>(*mol));
        EXPECT_TRUE(lat) << "orbital block must realise Periodic_Gaussian_IBS";
        const ivec3_t N=ev.DensityGrid().FFTGrid();
        const size_t  n=ev.size();
        chmat_t D(n); for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)=(i==j)?dcmplx(1.0):dcmplx(0.0);
        auto gamma=[](const ivec3_t&)->dcmplx { return dcmplx(1.0); };           // Gamma: every offset phase 1
        rvec_t rho=lat->CollocateDensity(D, gamma, cell, {N}, {ev.DensityGrid().Ecut()}, TheScreener())[0];   // K=1
        double integral=blazem::sum(rho)*cell.GetCellVolume()/double(rho.size());
        const auto S=static_cast<const Complex_OIBS&>(gpwRef).MakeOverlap();        // Bloch overlap S^Bloch
        double trDS=0.0; for (size_t i=0;i<n;i++) trDS+=std::real(dcmplx(S(i,i)));
        std::cout << "[collocate " << where << "] Integral rho=" << integral << "  Tr(D S^Bloch)=" << trDS
                  << "  rel=" << std::fabs(integral-trDS)/std::fabs(trDS) << std::endl;
        EXPECT_NEAR(integral, trDS, 5e-3*std::fabs(trDS)) << "collocated charge vs Tr(D S^Bloch) (" << where << ")";
        return integral;
    };
    double cInterior=probe({0.5,0.5,0.5}, "interior");
    double cCorner  =probe({0.0,0.0,0.0}, "corner-wrapped");
    EXPECT_NEAR(cInterior, cCorner, 1e-6) << "collocated charge must be translation-invariant (wrap == interior)";
}

// ⛔ THE STREAM-CACHE RESIDENCY TEST LIVED HERE, and it is DELETED rather than ported
// (doc/CollocationRewritePlan.md step 7, 2026-08-27).  It gated a real defect -- a grid-continuation run's
// RESIDENT coarse-stage caches starving the fine stage to ~0% coverage under a GLOBAL point budget
// (doc/GPWPlan.md 0.5(b)) -- together with the release and self-heal machinery that fixed it.  The
// per-point VALUE cache all of that served is gone: the separable-contraction kernel made re-evaluating
// cheaper than the 3.9 GB it cost, so there is no budget, no residency, no starvation and no self-heal
// left to gate.  Its replacement, the (LMultiplet pair, offset) TASK LIST, is ~0.2 MB of pure geometry with
// nothing to compete for, and it is unit-tested where the testing-level pin says it belongs:
// src/BasisSet/Gaussian/tests/M_PG_BoxWalk.C, TaskListIsExactlyTheEnumerationItReplaces.

// ANALYTIC COLLOCATION on a CRYSTAL (cross-cell pairs), through the SCF SEAM (Overlap3CTensor's matrix-free
// `apply` -> the REL_CUTOFF multi-grid ladder).  The periodic Gamma density is a product of BLOCH orbitals,
// chi_i^G chi_j^G = Sum_R'' chi_i^0 chi_j^R'' -- so collocation must sum the screened CROSS-CELL offsets, not
// just the home pair (R''=0).  Invariant: Omega x the G=0 component of apply(D) == Integral rho == Tr(D S^G)
// with S^G the Bloch overlap (its own screened image sum, via a generous Rcut).  A 2-atom Si crystal with real
// inter-cell overlap (which the single-atom gate above cannot exercise).
TEST(GPW, AnalyticCollocationCrystalChargeConservation)
{
    const double a=10.26;
    FCCUnitCell cell(a);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    std::shared_ptr<const Real_BS> mol = MakeBasis(cell);              // SIPP Si (one orbital block over both atoms)
    GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut*/6.0);   // periodic: S^G by construction
    const auto& ev=gpw;
    const Complex_OIBS& g=gpw;
    const size_t n=g.GetNumFunctions();
    chmat_t D(n); for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)=(i==j)?dcmplx(1.0):dcmplx(0.0);
    PairProjection<dcmplx> ov=ev.Overlap3CTensor();
    ASSERT_TRUE(bool(ov.apply));
    ΔG_Map rho=Contract(ov, D);                                  // the SCF's own contraction (multi-grid)
    const double integral=std::real(rho[ivec3_t(0,0,0)])*ov.volume;
    const auto S=g.MakeOverlap();                                         // Bloch overlap (screened images) = S^G
    double trDS=0.0; for (size_t i=0;i<n;i++) trDS+=std::real(dcmplx(S(i,i)));
    std::cout << "[collocate crystal] Integral rho=" << integral << "  Tr(D S^G)=" << trDS
              << "  rel=" << std::fabs(integral-trDS)/std::fabs(trDS) << std::endl;
    EXPECT_NEAR(integral, trDS, 5e-2*std::fabs(trDS)) << "crystal collocated charge vs Tr(D S^G)";
}

// ANALYTIC INTEGRATE-BACK (GPWPlan.md S0 Increment B): IntegratePotential is the exact adjoint of
// CollocateDensity (same screened offsets, boxes, wrap, level assignment).  Two gates:
//   (1) KERNEL-level (K=1): <collocate(D),V> == Tr(D h) to machine precision (variational -- the KS matrix is
//       the exact gradient of the grid energy);
//   (2) SEAM-level, MULTI-GRID: Tr(D OverlapMatrix(Vtilde)) == Omega Sum_G apply(D)(G) Vtilde(G) -- the same
//       identity through the level ladder: per level the grid quadrature is Parseval-exact against the
//       spectrally-restricted V_l, and the nested G-space combine matches the per-pair level assignment, so
//       the multigrid density and multigrid KS matrix are exact adjoints too.
// THREAD-COUNT IDENTITY OF THE PAIR SCATTER AND GATHER (lane S 2026-12-19, OpenWork §4 G9): the scatter's work units (box-task chunks of a set-pair
// group) and its accumulator bins are fixed, independent of the thread count, and the bins fold in index order, so rho is BIT-IDENTICAL
// at 1, 3 and 4 threads.  Two atoms in a small cell at a complex k, so there are several groups, many box tasks and live phases.
TEST(GPW, PairScatterAndGatherAreBitIdenticalAcrossThreads)
{
    UnitCell cell(7.0);
    cell.AddAtom(14,{0.1,0.2,0.3});
    cell.AddAtom(14,{0.6,0.55,0.7});
    std::shared_ptr<const Real_BS> mol = MakeBasis(cell);
    GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut*/12.0);
    const auto& ev=gpw;
    const auto* lat=dynamic_cast<const BasisSet::Gaussian::Periodic_Gaussian_IBS*>(OrbitalBlock<Real_OIBS>(*mol));
    ASSERT_TRUE(lat);
    const ivec3_t N=ev.DensityGrid().FFTGrid();
    const size_t  n=ev.size();
    auto phase=[](const ivec3_t& m)->dcmplx { return std::exp(dcmplx(0.0, 2.0*M_PI*(0.25*m.x-0.125*m.y))); };
    chmat_t D(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)= i==j ? dcmplx(1.0+0.1*i) : dcmplx(0.3/(1.0+i+j), 0.05*std::sin(double(i)-2.0*j));
    const double ecut=ev.DensityGrid().Ecut();
    rvec_t r1, r3, r4;
    { const ScopedWorkerThreads t(1); r1=lat->CollocateDensity(D, phase, cell, {N}, {ecut}, TheScreener())[0]; }
    { const ScopedWorkerThreads t(3); r3=lat->CollocateDensity(D, phase, cell, {N}, {ecut}, TheScreener())[0]; }
    { const ScopedWorkerThreads t(4); r4=lat->CollocateDensity(D, phase, cell, {N}, {ecut}, TheScreener())[0]; }
    ASSERT_EQ(r1.size(), r4.size());
    double mx=0.0; for (double v : r1) mx=qchem::NanMax(mx, std::abs(v));
    ASSERT_GT(mx, 1e-3) << "a live density";
    for (size_t p=0;p<r1.size();p++) { ASSERT_EQ(r1[p], r3[p]) << "point " << p << " (3 threads)"; ASSERT_EQ(r1[p], r4[p]) << "point " << p << " (4 threads)"; }
    // THE GATHER, the scatter's transpose on the same units (each unit its own partial sums, folded per group in task order): h at a smooth
    // field, bit-identical at 1, 3 and 4 threads.
    rvec_t V(r1.size());
    for (size_t p=0;p<V.size();p++) V[p]=std::cos(0.37*double(p))+0.5*std::sin(0.011*double(p));
    // A FRESH basis per thread count: the gather memoises B_ij(n) per field on the basis, and a second call REPLAYS it (a different
    // summation, not the walk this gate is about).
    auto gather=[&](int threads)
    {
        std::shared_ptr<const Real_BS> m=MakeBasis(cell);
        GpwTestBlock g(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), m, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut*/12.0);
        const auto* l=dynamic_cast<const BasisSet::Gaussian::Periodic_Gaussian_IBS*>(OrbitalBlock<Real_OIBS>(*m));
        const ScopedWorkerThreads t(threads);
        return chmat_t(l->IntegratePotential({V}, phase, cell, {N}, {ecut}, TheScreener()));
    };
    const chmat_t h1=gather(1), h3=gather(3), h4=gather(4);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++)
    {
        ASSERT_EQ(dcmplx(h1(i,j)), dcmplx(h3(i,j))) << "h(" << i << "," << j << ") (3 threads)";
        ASSERT_EQ(dcmplx(h1(i,j)), dcmplx(h4(i,j))) << "h(" << i << "," << j << ") (4 threads)";
    }
}

TEST(GPW, AnalyticIntegrateBackAdjoint)
{
    const double a=12.0;
    UnitCell cell(a);
    cell.AddAtom(14,{0.5,0.5,0.5});
    std::shared_ptr<const Real_BS> mol = MakeBasis(cell);
    GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut*/12.0);
    const auto& ev=gpw;
    const auto* lat=dynamic_cast<const BasisSet::Gaussian::Periodic_Gaussian_IBS*>(OrbitalBlock<Real_OIBS>(*mol));
    EXPECT_TRUE(lat);
    const ivec3_t N=ev.DensityGrid().FFTGrid();
    const size_t  n=ev.size();
    auto gamma=[](const ivec3_t&)->dcmplx { return dcmplx(1.0); };
    auto field=[](const ivec3_t& dm)->dcmplx        // smooth all-G field (Hartree/XC-like), symmetric in G->-G
        { double g2=double(dm.x*dm.x+dm.y*dm.y+dm.z*dm.z); return dcmplx(1.0/(1.0+g2),0.0); };
    chmat_t D(n);                                   // Hermitian test density
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)=(i==j)?dcmplx(1.0):dcmplx(0.3);

    // (1) kernel-level adjoint at K=1: <collocate(D),V> == Tr(D h) to machine precision
    ΔG_Map vmap; for (const ivec3_t& dm : ev.DensityGrid().Gs()) vmap[dm]=field(dm);
    rvec_t V=ev.DensityGrid().RhoOnGrid(vmap);                 // V(r) on the fine grid
    const double ecut=ev.DensityGrid().Ecut();
    chmat_t h=lat->IntegratePotential({V}, gamma, cell, {N}, {ecut}, TheScreener());
    rvec_t rho=lat->CollocateDensity(D, gamma, cell, {N}, {ecut}, TheScreener())[0];
    const double w=cell.GetCellVolume()/double(V.size());
    double lhs=0.0; for (size_t p=0;p<V.size();p++) lhs+=rho[p]*V[p]*w;
    dcmplx rhs(0.0); for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) rhs+=dcmplx(D(i,j))*dcmplx(h(j,i));
    EXPECT_NEAR(lhs, std::real(rhs), 1e-8*std::fabs(lhs)) << "adjoint <collocate(D),V> == Tr(D h)";
    EXPECT_LT(std::fabs(std::imag(rhs)), 1e-10) << "Tr(D h) must be real (both Hermitian)";

    // (2) seam-level, MULTI-GRID: Tr(D OverlapMatrix(field)) == Omega Sum_G apply(D)(G) field(G)
    chmat_t H=ev.OverlapMatrix(field);                         // the SCF KS bridge (multi-grid analytic)
    dcmplx trDH(0.0); for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) trDH+=dcmplx(D(i,j))*dcmplx(H(j,i));
    PairProjection<dcmplx> ovt=ev.Overlap3CTensor();
    ΔG_Map rhoT=Contract(ovt, D);                        // the SCF density map (multi-grid, nested)
    dcmplx eG(0.0); for (const auto& [dm,c] : rhoT) eG+=c*field(dm);
    eG*=ovt.volume;
    std::cout << "[integrate-back] kernel adjoint lhs=" << lhs << " rhs=" << std::real(rhs)
              << "   seam adjoint Tr(D H)=" << std::real(trDH) << " Omega Sum rho.V=" << std::real(eG) << std::endl;
    EXPECT_NEAR(std::real(trDH), std::real(eG), 1e-8*std::fabs(std::real(trDH)))
        << "multi-grid seam adjoint: Tr(D MakeOverlap(V)) == <apply(D),V>";
}

// T3 ROUTE (b) STREAM-FOLD UNIT GATES (doc/SymmetryUpgradePlan.md §6b item 10; §8 reordering tier).
// One-shot reduced==full collocate/integrate on a frozen group-symmetric D (Re of the Bloch overlap --
// symmetric under the crystal group by construction):
//   - REDUCED collocation scatters orbit-representative (pair, offset) terms with orbit multiplicities;
//     applying the dense group projector P (exact voxel permutation here -- the test grid is chosen
//     COMMENSURATE, tau*N integer, so no FFT shift is needed) must reproduce the FULL collocation.
//   - REDUCED integrate-back against a group-symmetric V must reproduce the FULL h matrix directly
//     (representative gather + the h_{i'j'} = sigma h_ij representation transform).
//   - The variational adjoint Tr(D h) == <rho, V> must hold on the REDUCED operator (§6b item 5).
//   - NEGATIVE control: a symmetry-broken D => reduced != full (the fold genuinely imposes -- §8).
// The production route needs NO commensurate grid (W is an exact voxel map at any N; tau rides the FFT
// shift at the existing SymmetrizeGMap/SymmetrizeRaster sites); commensurability here only makes the
// one-shot comparison land in the ~1e-13 reordering tier instead of the band-limit (~grid-class) tier.
// The reordering tier ALSO requires full fp64 stream-tier coverage: orbit-partner streams are rounded
// INDEPENDENTLY, so fp32-tier values (~6e-8 relative) break partner congruence at ~1e-8 -- measured on
// the a=10.26 diamond cell (474M-pt demand, 172/528 pairs fp32, defect 5.7e-9 in the FULL path itself).
// Hence a=14: same symmetry, demand fits the 150M-pt fp64 budget entirely.
namespace
{
//! \a kFrac: the Bloch momentum (fractional).  At Γ the fold runs under the FULL group; at k != Γ under
//! the LITTLE GROUP of k (SpaceGroup::LittleGroup -- the T3.4 op-action-on-k bookkeeping), the
//! frozen D is the COMPLEX Bloch overlap S^k (it satisfies the little-group constraint D_{i'j'} = ζ D_ij
//! analytically), and the phases e^{2πik·n} are exact for half-integer k.  \a expectedOps==0 skips the
//! exact order check (assert >= 4 instead -- a trivial little group would test nothing).
void StreamFoldGate(const UnitCell& cell, const std::vector<Symmetry::Lattice_3D::AtomSite>& sites,
                    const ivec3_t& N, const rvec3_t& kFrac, size_t expectedOps, const char* tag)
{
    namespace SL=qchem::Symmetry::Lattice_3D;
    const bool kZero = kFrac.x==0.0 && kFrac.y==0.0 && kFrac.z==0.0;
    std::shared_ptr<const Real_BS> mol = MakeBasis(cell);
    const auto* lat=dynamic_cast<const BasisSet::Gaussian::Periodic_Gaussian_IBS*>(OrbitalBlock<Real_OIBS>(*mol));
    ASSERT_TRUE(lat) << "orbital block must realise Periodic_Gaussian_IBS";
    const SL::SpaceGroup sg=SL::SpaceGroup::Detect(cell.GetCellMatrix(), sites);
    const std::vector<SL::SymOp> dops = kZero ? sg.Ops() : sg.LittleGroup(kFrac);
    if (expectedOps) { ASSERT_EQ(dops.size(), expectedOps) << tag << ": unexpected (little-)group order"; }
    else             { ASSERT_GE(dops.size(), 4u)          << tag << ": little group too small to test"; }

    // Exact voxel action of op {W|tau} on the (commensurate) N^3 raster: v -> W v + N*tau (mod N).
    const int n=N.x;
    ASSERT_TRUE(N.y==n && N.z==n);
    auto at=[n](long x,long y,long z)->size_t
        { auto m=[n](long i){return size_t(((i%n)+n)%n);}; return (m(x)*n+m(y))*n+m(z); };
    auto voxImage=[&](const SL::SymOp& op, long x,long y,long z, long t[3])->size_t
    {
        const auto& W=op.W;
        return at(std::lround(W(0,0))*x+std::lround(W(0,1))*y+std::lround(W(0,2))*z+t[0],
                  std::lround(W(1,0))*x+std::lround(W(1,1))*y+std::lround(W(1,2))*z+t[1],
                  std::lround(W(2,0))*x+std::lround(W(2,1))*y+std::lround(W(2,2))*z+t[2]);
    };
    std::vector<std::vector<long>> tvox(dops.size(), std::vector<long>(3));
    for (size_t o=0;o<dops.size();o++)
    {
        const double tc[3]={dops[o].tau.x, dops[o].tau.y, dops[o].tau.z};
        for (int a=0;a<3;a++)
        {
            tvox[o][a]=std::lround(tc[a]*n);
            ASSERT_NEAR(tc[a]*n, double(tvox[o][a]), 1e-9) << tag << ": test grid must be tau-commensurate";
        }
    }
    auto project=[&](const rvec_t& r)->rvec_t          // P = (1/|G|) Sum_g O_g (exact voxel scatter)
    {
        rvec_t out(r.size(), 0.0);
        for (size_t o=0;o<dops.size();o++)
            for (long x=0;x<n;x++) for (long y=0;y<n;y++) for (long z=0;z<n;z++)
                out[voxImage(dops[o],x,y,z,tvox[o].data())]+=r[at(x,y,z)];
        out/=double(dops.size());
        return out;
    };
    auto maxAbs =[](const rvec_t& r){ double m=0; for (double v:r) m=qchem::NanMax(m,std::fabs(v)); return m; };
    auto maxDiff=[](const rvec_t& a, const rvec_t& b)
        { double m=0; for (size_t p=0;p<a.size();p++) m=qchem::NanMax(m,std::fabs(a[p]-b[p])); return m; };

    // Frozen group-symmetric D: Re(S^Bloch) at Γ; the COMPLEX S^k at general k (satisfies the little-group
    // constraint analytically).  A group-symmetric V = P(smooth raster field).
    const double twoPi=8.0*std::atan(1.0);
    auto ph=[kFrac,twoPi](const ivec3_t& nn)->dcmplx
        { return std::polar(1.0, twoPi*(kFrac.x*nn.x+kFrac.y*nn.y+kFrac.z*nn.z)); };
    const chmat_t S=lat->MakeOverlap(ph, cell);
    const size_t nf=S.rows();
    chmat_t D(nf);
    for (size_t i=0;i<nf;i++) for (size_t j=i;j<nf;j++)
        D(i,j) = kZero ? dcmplx(std::real(dcmplx(S(i,j))),0.0) : dcmplx(S(i,j));
    rvec_t v0(size_t(n)*n*n);
    for (long x=0;x<n;x++) for (long y=0;y<n;y++) for (long z=0;z<n;z++)
    {
        const double fx=double(x)/n, fy=double(y)/n, fz=double(z)/n;
        v0[at(x,y,z)]=std::cos(twoPi*fx)+0.7*std::cos(twoPi*(fy+2*fz))+0.3*std::sin(twoPi*(fx+fy+fz));
    }
    const rvec_t V=project(v0);
    const double ecut=12.0;                            // K=1: every pair lands on the single level

    // FULL reference (no fold), then REDUCED (fold set) -- same task list either way.
    const rvec_t  rhoFull=lat->CollocateDensity(D, ph, cell, {N}, {ecut}, TheScreener())[0];
    const chmat_t hFull  =lat->IntegratePotential({V}, ph, cell, {N}, {ecut}, TheScreener());
    const auto fold=lat->MakeStreamFold(dops, cell, kFrac);   // a pure build: the basis is not armed (V-SYMOPS-ON-BASIS)
    const size_t used=fold ? fold->Order() : 0;
    EXPECT_EQ(used, dops.size()) << tag << ": every (little-group) cubic op must enter the fold";
    auto withFlips=dops;                                      // an operation that exchanges the spins relates two densities: it folds nothing here
    for (auto op : dops) {op.sigma=qchem::Symmetry::SpinAction::Flip; withFlips.push_back(op);}
    EXPECT_EQ(lat->MakeStreamFold(withFlips, cell, kFrac)->Order(), used) << tag;
    // V-SYMOPS-ON-BASIS: building the fold is PURE -- a free collocation of the same basis after it is the one before it, bit for bit
    // (the fold used to be state armed onto the shared basis, read implicitly by every later collocation).
    EXPECT_EQ(lat->CollocateDensity(D, ph, cell, {N}, {ecut}, TheScreener())[0], rhoFull) << tag << ": the fold build changed the basis";
    const rvec_t  rhoRed=lat->CollocateDensity(D, ph, cell, {N}, {ecut}, TheScreener(), -1.0, fold.get())[0];
    const chmat_t hRed  =lat->IntegratePotential({V}, ph, cell, {N}, {ecut}, TheScreener(), 0.0, nullptr, 0.0, -1.0, nullptr, fold.get());

    // Gate 1: P(reduced collocation) == full collocation (reordering tier).
    const rvec_t rhoSym=project(rhoRed);
    const double scale=maxAbs(rhoFull);
    const double dRho=maxDiff(rhoSym, rhoFull);
    std::cout << "  [diag] full-path self-defect max|P(rho_full)-rho_full|=" << maxDiff(project(rhoFull), rhoFull)
              << std::endl;
    // ★ THE TIER THESE GATES SIT IN DEPENDS ON k, and the reason is the D-AWARE BOX (2026-08-27, when the
    // stream cache went away and the separable contraction became the default).  Until then BOTH arms
    // REPLAYED the same per-pair streams, so the truncation was frozen at build time and shared, and
    // reduced==full held BITWISE.  Now each arm sizes ONE union box per (LMultiplet pair, offset) from the
    // tolerances eps_ij = eps/|c_ij| of ITS OWN live pair set, and the contracted cube -- unlike the walk it
    // replaced -- carries no per-component |v|<eps_ij screen to undo the difference (doc/CollocationRewrite
    // Plan.md steps 5+6: that screen is a truncation the cube does not need).  So:
    //   AT GAMMA the offset phase is 1, every member of a pair orbit carries the SAME |c|, the two arms
    //   pick the SAME union tolerance, and agreement stays at machine precision;
    //   AT GENERAL k the phase VARIES ACROSS AN ORBIT, so min_pairs eps_ij differs between the reduced and
    //   the full set, the two boxes differ, and the arms agree at the SCREENING tier instead.
    // Both are eps-converged answers to the same sum; the difference is measured to scale LINEARLY with
    // GPW_DENSITY_EPS (1.18e-10 at 1e-10, 1.37e-12 at 1e-12) and to VANISH under GPW_CONTRACT_CUBE=0.
    // ⚠ Do NOT paper over a k=0 regression by quoting the general-k tier: they are separate rows here on
    // purpose.  And note the UNWEIGHTED integrate-back gate below keeps the tight tier at every k -- it has
    // no D weight, so its boxes coincide by construction, which is the control for this whole argument.
    const double kRhoTol = kZero ? 1e-12 : 1e-9;      // vs `scale`
    const double kQTol   = kZero ? 1e-10 : 1e-9;      // vs |qFull|
    const double kHSTol  = kZero ? 1e-8  : 1e-7;      // vs `hScale` (the SCREENED gather, also D-weighted)
    // Charge is preserved even before projection (orbit-multiplicity weights).
    double qRed=0.0, qFull=0.0; for (size_t p=0;p<rhoFull.size();p++) { qRed+=rhoRed[p]; qFull+=rhoFull[p]; }
    EXPECT_NEAR(qRed, qFull, kQTol*std::fabs(qFull)) << tag << ": reduced charge";
    // Gate 2: reduced h == full h (representation transform fills the images).
    double dH=0.0, hScale=0.0;
    for (size_t i=0;i<nf;i++) for (size_t j=0;j<nf;j++)
    {
        dH=qchem::NanMax(dH, std::abs(dcmplx(hRed(i,j))-dcmplx(hFull(i,j))));
        hScale=qchem::NanMax(hScale, std::abs(dcmplx(hFull(i,j))));
    }
    // Gate 2b: the SCREENED integrate-back (the per-iteration SCF path, which the plain gate above does NOT
    // exercise).  Its screenD is the collocation memo's Dscr -- a matrix of MAGNITUDES (|D| unioned over the
    // spin channels), NOT a density matrix, so under a fold it must be reduced by the orbit MAX and never by
    // the signed orbit average: an orbit with mixed σ=±1 edges cancels to ~0 under averaging, the screen then
    // kills live terms, and H is silently wrong (it cost a 2.3 Ha variational collapse on the imposed
    // O2-in-box triplet before this gate existed, 2026-08-19).  Reduced and full must agree at the screening
    // tier -- the orbit max keeps a superset of any member's terms, so the two differ only by sub-eps ones.
    // (Both arms are taken WITHOUT re-arming the fold -- the reduced one here, the full one down in the
    // negative-control block after the fold is cleared -- so the gate reads one fold state at a time.)
    chmat_t Dabs(nf);
    for (size_t i=0;i<nf;i++) for (size_t j=i;j<nf;j++) Dabs(i,j)=dcmplx(std::abs(dcmplx(D(i,j))),0.0);
    const chmat_t hRedS=lat->IntegratePotential({V}, ph, cell, {N}, {ecut}, TheScreener(), 0.0, &Dabs, 0.0, -1.0, nullptr, fold.get());

    // Gate 3: the variational adjoint on the reduced operator: Tr(D hRed) == <P rhoRed, V>.
    const double w=cell.GetCellVolume()/double(V.size());
    double lhs=0.0; for (size_t p=0;p<V.size();p++) lhs+=rhoSym[p]*V[p]*w;
    dcmplx rhs(0.0);
    for (size_t i=0;i<nf;i++) for (size_t j=0;j<nf;j++) rhs+=dcmplx(D(i,j))*dcmplx(hRed(j,i));
    std::cout << "[stream fold " << tag << "] |ops|=" << used
              << "  max|P(rho_red)-rho_full|=" << dRho << " (scale " << scale << ")"
              << "  max|h_red-h_full|=" << dH << " (scale " << hScale << ")"
              << "  adjoint lhs=" << lhs << " rhs=" << std::real(rhs) << std::endl;
    EXPECT_LT(dRho, kRhoTol*scale) << tag << ": reduced collocation must match full (see the tier note above)";
    EXPECT_LT(dH,   1e-12*hScale) << tag << ": reduced integrate-back must match full (rep transform)";
    // Adjoint at the D-kill class (the precedent gate above): the rho side applies the D-aware
    // |c|*maxv kill, the plain h side keeps every term -- they share the operator to ~kDensityEps.
    // (Passing screenD would make it machine-exact; the plain path is what the SCF's V_xc uses.)
    EXPECT_NEAR(lhs, std::real(rhs), 1e-8*std::fabs(lhs)) << tag << ": reduced-operator adjoint";

    // NEGATIVE control (§8): break D's symmetry GENERICALLY (a smooth i,j-dependent detune -- an s-s-only
    // bump can sit in a trivial orbit and stay legitimately invisible at Γ).  Reduced (which never reads
    // image-pair D) must diverge from full: the fold genuinely imposes, never silently.
    chmat_t Db(nf);
    for (size_t i=0;i<nf;i++) for (size_t j=i;j<nf;j++)
        Db(i,j)=dcmplx(D(i,j))*(1.0+0.02*std::sin(1.0+7.0*double(i)+13.0*double(j)));
    const rvec_t rhoRedB=project(lat->CollocateDensity(Db, ph, cell, {N}, {ecut}, TheScreener(), -1.0, fold.get())[0]);
    // the free arm: no fold passed
    const rvec_t rhoFullB=lat->CollocateDensity(Db, ph, cell, {N}, {ecut}, TheScreener())[0];
    // Gate 2b's other arm (see above): the SCREENED gather, now unfolded.
    const chmat_t hFullS=lat->IntegratePotential({V}, ph, cell, {N}, {ecut}, TheScreener(), 0.0, &Dabs);
    double dHS=0.0;
    for (size_t i=0;i<nf;i++) for (size_t j=0;j<nf;j++)
        dHS=qchem::NanMax(dHS, std::abs(dcmplx(hRedS(i,j))-dcmplx(hFullS(i,j))));
    std::cout << "  [screened h] max|h_red-h_full| (D-aware screen)=" << dHS << " (scale " << hScale << ")" << std::endl;
    EXPECT_LT(dHS, kHSTol*hScale) << tag << ": the SCREENED reduced gather must match the full one";
    EXPECT_GT(maxDiff(rhoRedB, rhoFullB), 1e-8*scale)
        << tag << ": a symmetry-broken D must NOT survive the reduced path unchanged";
    // ...but it must not survive DIFFERENTLY from the way the unfolded IMPOSED run kills it (T3.5, the
    // arming gate).  The reduced replay reads the ORBIT-PROJECTED D, and collocation is linear and
    // equivariant, so P rho_red[D] == rho[P D] == P rho_full[D] for ANY iterate -- the folded and the
    // unfolded imposed run compute the SAME density even when D is broken.  This is what makes the fold
    // "merely reduced, never wrong" and is the whole basis for arming it by default; before T3.5 the
    // reduced path SAMPLED the representative and this difference was O(the breaking) -- here 2% of rho.
    const double dProj=maxDiff(rhoRedB, project(rhoFullB));
    std::cout << "  [T3.5 project-not-sample] max|P(rho_red[Dbroken]) - P(rho_full[Dbroken])|=" << dProj
              << " (scale " << scale << "; the SAMPLING error it replaces = "
              << maxDiff(rhoRedB, rhoFullB) << ")" << std::endl;
    EXPECT_LT(dProj, 1e-9*scale)
        << tag << ": the reduced path must PROJECT a broken D (== the unfolded imposed density), not sample it";
}
} // anon

// Symmorphic gate: one Si atom on the FCC lattice (Fm-3m, 48 ops, every tau = 0) -- O_g is a pure voxel
// permutation at ANY N, so reduced==full sits in the pure reordering tier.
TEST(GPW, StreamFoldReducedMatchesFull_SiFCC_Symmorphic)
{
    FCCUnitCell cell(14.0);
    cell.AddAtom(14, {0,0,0});
    StreamFoldGate(cell, {{14,{0,0,0}}}, ivec3_t(16,16,16), rvec3_t(0,0,0), 48, "FCC Si");
}

// Non-symmorphic gate: Si diamond (Fd-3m, 48 ops, half with the quarter glide) on a 4|N grid so the glide
// tau is an exact voxel shift for the test projector.  Exercises: 2-atom pair orbits (atom interchange),
// glide offsets in the (pair, R) action, and the Cartesian-monomial signs on the LMultiplet components.
TEST(GPW, StreamFoldReducedMatchesFull_SiDiamond_NonSymmorphic)
{
    FCCUnitCell cell(14.0);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    StreamFoldGate(cell, {{14,{0,0,0}},{14,{0.25,0.25,0.25}}}, ivec3_t(16,16,16), rvec3_t(0,0,0), 48, "diamond Si");
}

// A DIMER IN A BOX (D4h, 16 ops): the geometry of the O2-in-box SCF gate -- two atoms off the cell ORIGIN,
// so every op carries a nonzero image offset L, and the surviving point group is a SUBGROUP of the cube's.
// The Si-lattice gates above have every atom on a special position of the FULL cubic group, which hides both.
TEST(GPW, StreamFoldReducedMatchesFull_DimerInBox)
{
    const double a=16.0, d=2.282;
    UnitCell cell(a);
    cell.AddAtom(8, {0.5-0.5*d/a,0.5,0.5});
    cell.AddAtom(8, {0.5+0.5*d/a,0.5,0.5});
    StreamFoldGate(cell, {{8,{0.5-0.5*d/a,0.5,0.5}},{8,{0.5+0.5*d/a,0.5,0.5}}},
                   ivec3_t(16,16,16), rvec3_t(0,0,0), 0, "O2-in-box dimer");
}

// k != Γ gate (T3.4): the SAME diamond cell at half-integer k -- the fold runs under the LITTLE GROUP of k
// (SpaceGroup::LittleGroup), the frozen D is the COMPLEX Bloch overlap S^k, and the h image fill
// carries the zeta = sigma e^{2πik·(L_j-L_i)} edge phases.  Half-integer k keeps every phase exactly ±1,
// so the gate stays in the reordering tier; expectedOps==0 (assert >= 4) because the little-group order is
// what the detector finds, printed on the [stream fold] line.
TEST(GPW, StreamFoldReducedMatchesFull_SiDiamond_HalfK)
{
    FCCUnitCell cell(14.0);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    StreamFoldGate(cell, {{14,{0,0,0}},{14,{0.25,0.25,0.25}}}, ivec3_t(16,16,16), rvec3_t(0.5,0.5,0.5), 0, "diamond Si k=(1/2,1/2,1/2)");
}

// (XCPotentialConsistencyFD / RawXCConsistencyFD -- the E_xc/H_xc FD-consistency probes -- moved to
//  src/Hamiltonian/tests/GPW_XC_FD.C on 2026-09-15: they need the XC functional objects, which this exe may not link.)

// === General-k (Step 1): the Bloch phase e^{ik.R} enters the lattice sums ============================
// These isolate the general-k machinery at the matrix level (no SCF): the phase is inert at the home cell,
// LIVE once images are summed, obeys the Bloch translation law, and conjugates under k -> -k.  (The full
// general-k DFT/PP path is exercised by the multi-k bulk SCF in GPW_SCF_UT.)

// (a) Home cell only (Rcut=0): the phase multiplies only the origin (=1), so the matrices are k-INDEPENDENT
// and real -- identical to the finite molecule at ANY k (the Gamma-reduction invariant, lifted to k!=0).
TEST(GPW, GeneralK_HomeCellIsKInvariantAndReal)
{
    FiniteRef fin;
    const double a=20.0;
    UnitCell cell(a);
    cell.AddAtom(14,{0.5,0.5,0.5});
    std::shared_ptr<const Real_BS> molCell = MakeBasis(cell);

    GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ivec3_t(1,0,0), molCell, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut=*/0.0,
                BasisSet::Gaussian::CellImages::HomeCellOnly); // k=(1/4,0,0), finite mode
    const Complex_OIBS& g = gpw;
    EXPECT_LT(MaxImag(g.MakeOverlap()), 1e-14);                        // phase inert at R=0 -> real
    EXPECT_LT(MaxImag(g.MakeKinetic()), 1e-14);
    EXPECT_LT(RelDiff(g.MakeOverlap(), fin.orb->MakeOverlap()), 1e-12);    // == finite (k-independent at Rcut=0)
    EXPECT_LT(RelDiff(g.MakeKinetic(), fin.orb->MakeKinetic()), 1e-12);
}

// (b) With images summed in (Rcut>0), the phase is LIVE at k!=0: the Bloch matrices acquire a genuine
// imaginary part (they are real only at Gamma or with no images).  Diagonals stay real & positive.
TEST(GPW, GeneralK_PhaseIsLiveWithImages)
{
    const double a=8.0;                          // small cell so the image overlaps are non-negligible
    UnitCell cell(a);
    cell.AddAtom(14,{0.5,0.5,0.5});
    std::shared_ptr<const Real_BS> molCell = MakeBasis(cell);

    GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ivec3_t(1,0,0), molCell, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut=*/0.0);
    const Complex_OIBS& g = gpw;
    const auto& S = g.MakeOverlap();
    EXPECT_GT(MaxImag(S),           1e-4) << "k!=0 with images must give a genuinely complex overlap";
    EXPECT_GT(MaxImag(g.MakeKinetic()), 1e-4);
    for (size_t i=0;i<S.rows();i++)
    {
        EXPECT_LT(std::fabs(std::imag(S(i,i))), 1e-13);   // Hermitian diagonal real
        EXPECT_GT(std::real(S(i,i)),            0.0);     // overlap diagonal positive
    }
}

// (c) Bloch translation law: chi^k(r + R0) = e^{ik.R0} chi^k(r) for a lattice vector R0 (exact in the
// infinite sum; the truncation error decays with Rcut, so a generous sphere makes it tight).
TEST(GPW, GeneralK_BlochTranslationCondition)
{
    const double a=8.0;
    UnitCell cell(a);
    cell.AddAtom(14,{0.5,0.5,0.5});
    std::shared_ptr<const Real_BS> molCell = MakeBasis(cell);

    const ivec3_t N(4,4,4), ik(1,0,0);
    GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), N, ik, molCell, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut=*/0.0);
    const auto& ev = gpw;

    const rvec3_t r  = cell.ToCartesian(rvec3_t(0.5,0.5,0.5));               // cell centre
    const ivec3_t n0(1,0,0);
    const rvec3_t R0 = cell.ToCartesian(rvec3_t(double(n0.x),double(n0.y),double(n0.z)));
    const double  kR0 = 2.0*π*(double(ik.x)/N.x*n0.x + double(ik.y)/N.y*n0.y + double(ik.z)/N.z*n0.z);
    const dcmplx  phase = std::exp(dcmplx(0.0,kR0));

    cvec_t f0 = ev.Eval(r);
    cvec_t f1 = ev.Eval(r+R0);
    double num=0.0, den=0.0;
    for (size_t i=0;i<f0.size();i++)
    {
        dcmplx d = f1[i] - phase*f0[i];
        num += std::norm(d); den += std::norm(f0[i]);
    }
    EXPECT_LT(std::sqrt(num/den), 1e-6) << "Bloch translation law chi^k(r+R0)=e^{ik.R0}chi^k(r)";
}

// (c2) TRIM BLOCKS ARE EXACTLY REAL, not nearly real (doc/GPWPlan1.md, the real-arithmetic path's
// precondition).  At a time-reversal-invariant k -- every component a half-integer, so 2k is a
// reciprocal lattice vector -- the Bloch phase e^{2 pi i k.n} is the PARITY (-1)^{(2k).n}, and the
// evaluator computes it as exactly +/-1 instead of std::exp (which leaves sin(+/-pi) ~ 1.2e-16 behind).
// So the imaginary part of every Bloch matrix at such a k must be ZERO BITWISE, not merely small: the
// difference between a fast path selectable by a FACT and one selectable by a tolerance.  The zone
// boundary (1/2,0,0) and the zone corner (1/2,1/2,1/2) are TRIM; (1/4,0,0) is the negative control and
// must stay genuinely complex (that is GeneralK_PhaseIsLiveWithImages above).
TEST(GPW, TRIM_BlochMatricesAreExactlyReal)
{
    const double a=8.0;                          // small cell: image overlaps are large, phases matter
    UnitCell cell(a);
    cell.AddAtom(14,{0.5,0.5,0.5});
    std::shared_ptr<const Real_BS> molCell = MakeBasis(cell);

    for (const ivec3_t ik : {ivec3_t(1,0,0), ivec3_t(1,1,1)})      // k=(1/2,0,0) and (1/2,1/2,1/2)
    {
        GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(2,2,2), ik, molCell, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut=*/0.0);
        const Complex_OIBS& g = gpw;
        EXPECT_EQ(MaxImag(g.MakeOverlap()), 0.0) << "TRIM k=" << ik << ": S must be EXACTLY real";
        EXPECT_EQ(MaxImag(g.MakeKinetic()), 0.0) << "TRIM k=" << ik << ": T must be EXACTLY real";
        EXPECT_GT(std::real(dcmplx(g.MakeOverlap()(0,0))), 0.0);               // and still a sane overlap
        // The orbitals themselves, not just their integrals: the XC-mesh Phi table is built from these.
        const auto& ev = gpw;
        const cvec_t f = ev.Eval(cell.ToCartesian(rvec3_t(0.3,0.4,0.7)));
        double maxIm=0.0;
        for (size_t i=0;i<f.size();i++) maxIm=qchem::NanMax(maxIm,std::fabs(std::imag(f[i])));
        EXPECT_EQ(maxIm, 0.0) << "TRIM k=" << ik << ": chi^k(r) must be EXACTLY real";
    }
}

// (c3) STEP 3 (doc/RealComplexPlan.md): THE REAL TRIM BLOCK.  tGPW_IBS<double> is the same physical
// block with the ORBITAL scalar narrowed -- IrrepBasisSet<double> functions, real S/T/V_loc/KB -- while
// its fit side stays the complex G-space basis (it IS-A Orbital_DFT_IBS<double,dcmplx>, the V1.1 two-axis
// combination).  The narrow is an ASSERTED BITWISE fact (ToScalar over Step 0's exact +/-1 phases), so
// every matrix and every orbital value must equal the complex block's real part EXACTLY -- EXPECT_EQ on
// doubles, zero tolerance anywhere.  Both Gamma and the zone corner (the two TRIM flavours).
TEST(GPW, TRIM_RealBlockMatchesComplexBitwise)
{
    const double a=8.0;
    UnitCell cell(a);
    cell.AddAtom(14,{0.5,0.5,0.5});
    std::shared_ptr<const Real_BS> molCell = MakeBasis(cell);
    const auto gth = Pseudopotential::GetGTH("Si","LDA",4);

    using BasisSet::Gaussian::tGPW_IBS;
    for (const ivec3_t ik : {ivec3_t(0,0,0), ivec3_t(1,1,1)})      // Gamma and k=(1/2,1/2,1/2)
    {
        tGpwTestBlock<double> re(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(2,2,2), ik, molCell, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut=*/0.0);
        tGpwTestBlock<dcmplx> cx(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(2,2,2), ik, molCell, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut=*/0.0);
        const Real_OIBS&    gr = re;
        const Complex_OIBS& gc = cx;
        ASSERT_EQ(gr.GetNumFunctions(), gc.GetNumFunctions());

        const auto& Sr=gr.MakeOverlap();        const auto& Sc=gc.MakeOverlap();
        const auto& Tr=gr.MakeKinetic();        const auto& Tc=gc.MakeKinetic();
        const auto& Nr=gr.MakeNuclear(&cell);   const auto& Nc=gc.MakeNuclear(&cell);
        const hmat_t<double> Kr=re.MakeProjectorMatrix(&cell, gth.nonlocal);
        const chmat_t        Kc=cx.MakeProjectorMatrix(&cell, gth.nonlocal);
        const hmat_t<double> Lr=re.MakeSpeciesFieldMatrix(&cell, gth.local, qchem::BasisSet::FieldRange::Short, nullptr);
        const chmat_t        Lc=cx.MakeSpeciesFieldMatrix(&cell, gth.local, qchem::BasisSet::FieldRange::Short, nullptr);
        for (size_t i=0;i<Sr.rows();i++)
            for (size_t j=0;j<Sr.columns();j++)
            {
                EXPECT_EQ(Sr(i,j), std::real(Sc(i,j))) << "S    ("<<i<<","<<j<<") k="<<ik;
                EXPECT_EQ(Tr(i,j), std::real(Tc(i,j))) << "T    ("<<i<<","<<j<<") k="<<ik;
                EXPECT_EQ(Nr(i,j), std::real(Nc(i,j))) << "Ven  ("<<i<<","<<j<<") k="<<ik;
                EXPECT_EQ(Kr(i,j), std::real(Kc(i,j))) << "V_NL ("<<i<<","<<j<<") k="<<ik;
                EXPECT_EQ(Lr(i,j), std::real(Lc(i,j))) << "Vloc ("<<i<<","<<j<<") k="<<ik;
            }

        // The orbitals themselves (the XC-mesh Phi tables are built from these): rvec_t vs real(cvec_t).
        const rvec3_t r = cell.ToCartesian(rvec3_t(0.3,0.4,0.7));
        const rvec_t fr = gr(r);
        const cvec_t fc = gc(r);
        for (size_t i=0;i<fr.size();i++) EXPECT_EQ(fr[i], std::real(fc[i])) << "chi("<<i<<") k="<<ik;

        // And the realness FACTS line up: the irrep says real, both blocks agree (Step 1's query).
        EXPECT_TRUE(gr.IsReal());
        EXPECT_TRUE(gc.IsReal());
    }
}

// (c4) THE ATOM-CENTRED OVERLAP (doc/HubbardProjectorPlan.md D2): B_{i,(M,m)} = <chi_i^k | R_M Y_lm>.  The
// brute-force oracle is a set whose functions ARE basis functions: build one manifold per LMultiplet from the
// LMultiplet's own raw radial (AoLMultiplet exponents/coefficients), and every column of B must be +-ONE column of S
// (Hermitian-consistent with MakeOverlap: chi_{M,m} = chi_j => B[:,c] = S[:,j]) -- the sign is the harmonic
// table's, the column the LMultiplet's ordering of the same component.  s and p on a Cartesian basis (the
// Cartesian p IS the real l=1 set), d on the spherical view; Gamma and a complex k=(1/4,0,0); the real TRIM
// block is the complex block's real part bitwise.
namespace
{
qchem::BasisSet::GaussianAtomCentredSet SetFromLMultiplets(const std::vector<Symmetry::Molecule::AoLMultiplet>& lMultiplets,
                                                      int lmax, std::vector<size_t>& picked)
{
    qchem::BasisSet::GaussianAtomCentredSet set;
    for (size_t s=0;s<lMultiplets.size();s++)
    {
        const auto& sh=lMultiplets[s];
        const int l=sh.rep->L();
        if (l>lmax || sh.rep->nComponents()!=size_t(2*l+1)) continue;   // a Cartesian d is 6 functions: not one manifold
        std::vector<qchem::Math::Gaussian> radial;
        for (size_t t=0;t<sh.exponents.size();t++) radial.push_back({sh.coefficients[t], 0, sh.exponents[t]});
        set.Add(sh.center, l, radial);
        picked.push_back(s);
    }
    return set;
}
// Max over the set's columns of min over the LMultiplet's columns j and signs of |B[:,c] -+ S[:,j]|, relative to
// |S[:,j]|; \a match receives each column's best (j, sign).
template <class T> double WorstColumnMatch(const mat_t<T>& B, const hmat_t<T>& S, const qchem::BasisSet::AtomCentredSet& set,
                                           const std::vector<Symmetry::Molecule::AoLMultiplet>& lMultiplets, const std::vector<size_t>& picked,
                                           std::vector<std::pair<size_t,double>>* match=nullptr)
{
    double worst=0.0;
    if (match) match->assign(set.NumFunctions(), {0,1.0});
    for (size_t M=0;M<set.Count();M++)
    {
        const auto& sh=lMultiplets[picked[M]];
        for (size_t c=0;c<set.Size(M);c++)
        {
            double best=1e300;
            for (size_t j=sh.offset;j<sh.offset+sh.nComponents();j++)
                for (double sg : {1.0,-1.0})
                {
                    double num=0.0, den=0.0;
                    for (size_t i=0;i<S.rows();i++) { num+=std::norm(B(i,set.Offset(M)+c)-sg*S(i,j)); den+=std::norm(S(i,j)); }
                    if (std::sqrt(num/den)<best) { best=std::sqrt(num/den); if (match) (*match)[set.Offset(M)+c]={j,sg}; }
                }
            worst=std::max(worst,best);
        }
    }
    return worst;
}
} //anon

// THREAD-COUNT IDENTITY (lane S 2026-12-19, OpenWork §4 G9): the atom-centred overlap B and the set overlap O are threaded by fixed
// tasks (one (column, radial term) per task, folded in term order; one output element per task), so they are BIT-IDENTICAL at 1 and 4
// threads, at Gamma and at the complex k=(1/4,0,0).
TEST(GPW, AtomCentredOverlapsAreBitIdenticalAcrossThreads)
{
    UnitCell cell(8.0);
    cell.AddAtom(14,{0.5,0.5,0.5});
    std::shared_ptr<const Real_BS> molCell = MakeBasis(cell);
    using BasisSet::Gaussian::tGPW_IBS;
    for (const ivec3_t ik : {ivec3_t(0,0,0), ivec3_t(1,0,0)})
    {
        tGpwTestBlock<dcmplx> cx(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ik, molCell, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut=*/0.0);
        std::vector<size_t> picked;
        const auto set=SetFromLMultiplets(cx.GetAoLMultiplets(), 1, picked);
        mat_t<dcmplx> B1, B4; hmat_t<dcmplx> O1, O4;
        { const ScopedWorkerThreads t(1); B1=cx.MakeAtomCentredOverlap(set); O1=cx.MakeSetOverlap(set); }
        { const ScopedWorkerThreads t(4); B4=cx.MakeAtomCentredOverlap(set); O4=cx.MakeSetOverlap(set); }
        ASSERT_EQ(B1.rows(), B4.rows()); ASSERT_EQ(B1.columns(), B4.columns()); ASSERT_GT(B1.columns(), 2u);
        for (size_t i=0;i<B1.rows();i++) for (size_t c=0;c<B1.columns();c++) ASSERT_EQ(B1(i,c), B4(i,c)) << "B(" << i << "," << c << ") k " << ik;
        for (size_t a=0;a<O1.rows();a++) for (size_t b=0;b<O1.columns();b++) ASSERT_EQ(O1(a,b), O4(a,b)) << "O(" << a << "," << b << ") k " << ik;
    }
}

// THREAD-COUNT IDENTITY (lane S 2026-12-21, the LiCoO2 census serial residue): the analytic separable PP (KB) is threaded by fixed tasks
// (one (projector column, radial term) lattice overlap per task), each column summed in term order and the rank-1 updates folded in column
// order, so every l channel is BIT-IDENTICAL at 1 and 4 threads, at Gamma and at the complex k=(1/4,0,0).
TEST(GPW, SeparablePPIsBitIdenticalAcrossThreads)
{
    UnitCell cell(8.0);
    cell.AddAtom(14,{0.5,0.5,0.5});
    std::shared_ptr<const Real_BS> molCell = MakeBasis(cell);
    const auto gth = Pseudopotential::GetGTH("Si","LDA",4);
    using BasisSet::Gaussian::tGPW_IBS;
    for (const ivec3_t ik : {ivec3_t(0,0,0), ivec3_t(1,0,0)})
    {
        tGpwTestBlock<dcmplx> cx(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ik, molCell, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut=*/0.0);
        const auto& ev = cx;   // the evaluator directly: the IBS face is cached by BasisSetID
        std::map<int,chmat_t> V1, V4;
        { const ScopedWorkerThreads t(1); V1=ev.MakeSeparablePPByL(&cell, gth.nonlocal); }
        { const ScopedWorkerThreads t(4); V4=ev.MakeSeparablePPByL(&cell, gth.nonlocal); }
        ASSERT_EQ(V1.size(), V4.size()); ASSERT_GE(V1.size(), 2u) << "Si q4 carries s and p KB channels";
        for (const auto& [l,M1] : V1)
        {
            const chmat_t& M4=V4.at(l);
            ASSERT_EQ(M1.rows(), M4.rows());
            for (size_t i=0;i<M1.rows();i++) for (size_t j=i;j<M1.columns();j++) ASSERT_EQ(M1(i,j), M4(i,j)) << "V_l=" << l << "(" << i << "," << j << ") k " << ik;
        }
    }
}

TEST(GPW, AtomCentredOverlapOfBasisFunctionsIsOverlapColumns)
{
    const double a=8.0;                          // small cell: the image sums are live
    UnitCell cell(a);
    cell.AddAtom(14,{0.5,0.5,0.5});
    std::shared_ptr<const Real_BS> molCell = MakeBasis(cell);
    using BasisSet::Gaussian::tGPW_IBS;

    for (const ivec3_t ik : {ivec3_t(0,0,0), ivec3_t(1,0,0)})      // Gamma and the complex k=(1/4,0,0)
    {
        tGpwTestBlock<dcmplx> cx(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ik, molCell, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut=*/0.0);
        const auto lMultiplets=cx.GetAoLMultiplets();
        std::vector<size_t> picked;
        const auto set=SetFromLMultiplets(lMultiplets, 1, picked);
        ASSERT_GT(set.Count(), 2u);
        const mat_t<dcmplx> B=cx.MakeAtomCentredOverlap(set);
        const Complex_OIBS& g=cx;
        ASSERT_EQ(B.rows(), g.GetNumFunctions());
        ASSERT_EQ(B.columns(), set.NumFunctions());
        std::vector<std::pair<size_t,double>> match;
        const double w=WorstColumnMatch(B, g.MakeOverlap(), set, lMultiplets, picked, &match);
        std::cout << "[atom-centred overlap] k index " << ik << ": worst |B[:,c] -+ S[:,j]|/|S[:,j]| = " << w << std::endl;
        EXPECT_LT(w, 1e-12);
        if (ik.x==1) EXPECT_GT(MaxImag(B), 1e-4) << "k!=0 with images: B must be genuinely complex";
        // D3: the set's OWN overlap, from the engine's pair kernel (the orbitals do not enter), is the matched
        // S sub-block with the matched signs: O(c,c') = s_c s_c' S(j_c, j_c').
        const hmat_t<dcmplx> O=cx.MakeSetOverlap(set);
        const auto& S=g.MakeOverlap();
        double oworst=0.0;
        for (size_t c=0;c<O.rows();c++)
            for (size_t d=0;d<O.columns();d++)
                oworst=qchem::NanMax(oworst, std::abs(O(c,d)-match[c].second*match[d].second*S(match[c].first,match[d].first)));
        std::cout << "[atom-centred set overlap] k index " << ik << ": max |O - S_sub| = " << oworst << std::endl;
        EXPECT_LT(oworst, 1e-12);
    }
    // The real TRIM block narrows exactly.
    tGpwTestBlock<double> re(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(2,2,2), ivec3_t(1,1,1), molCell, std::make_shared<qcMesh::RasterGridRegistry>(), 0.0);
    tGpwTestBlock<dcmplx> cx(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(2,2,2), ivec3_t(1,1,1), molCell, std::make_shared<qcMesh::RasterGridRegistry>(), 0.0);
    std::vector<size_t> picked;
    const auto set=SetFromLMultiplets(cx.GetAoLMultiplets(), 1, picked);
    const mat_t<double> Br=re.MakeAtomCentredOverlap(set);
    const mat_t<dcmplx> Bc=cx.MakeAtomCentredOverlap(set);
    for (size_t i=0;i<Br.rows();i++)
        for (size_t j=0;j<Br.columns();j++) EXPECT_EQ(Br(i,j), std::real(Bc(i,j)));
    const hmat_t<double> Or=re.MakeSetOverlap(set);
    const hmat_t<dcmplx> Oc=cx.MakeSetOverlap(set);
    for (size_t i=0;i<Or.rows();i++)
        for (size_t j=0;j<Or.columns();j++) EXPECT_EQ(Or(i,j), std::real(Oc(i,j)));
}

// The d sibling: the spherical view's 5 harmonic columns ARE an l=2 manifold (the view answers by congruence
// beneath the evaluator's seam -- the "comes for free" claim of the plan, checked).  Mn, Gamma and k=(1/4,0,0).
TEST(GPW, AtomCentredOverlapDChannelOnSphericalView)
{
    const double a=8.40;
    FCCUnitCell cell(a);
    cell.AddAtom(25, {0,0,0});
    std::shared_ptr<const Real_BS> cart(
        BasisSet::Gaussian::Factory(BasisSetData::VALENCE_LOWQ_SR, &cell,
                                    BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    auto view=BasisSet::Gaussian::PG_Spherical::MakeSphericalLatticeView(cart);
    for (const ivec3_t ik : {ivec3_t(0,0,0), ivec3_t(1,0,0)})
    {
        GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ik, view, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut=*/0.0);
        const auto lMultiplets=gpw.GetAoLMultiplets();
        std::vector<size_t> picked;
        const auto set=SetFromLMultiplets(lMultiplets, 2, picked);
        size_t nd=0; for (size_t M=0;M<set.Count();M++) if (set.L(M)==2) nd++;
        ASSERT_GT(nd, 0u) << "the view must expose 5-component d LMultiplets";
        const Complex_OIBS& g=gpw;
        std::vector<std::pair<size_t,double>> match;
        const double w=WorstColumnMatch(gpw.MakeAtomCentredOverlap(set), g.MakeOverlap(), set, lMultiplets, picked, &match);
        std::cout << "[atom-centred overlap d] k index " << ik << ": worst = " << w << std::endl;
        EXPECT_LT(w, 1e-11);
        const hmat_t<dcmplx> O=gpw.MakeSetOverlap(set);
        const auto& S=g.MakeOverlap();
        double oworst=0.0;
        for (size_t c=0;c<O.rows();c++)
            for (size_t d=0;d<O.columns();d++)
                oworst=qchem::NanMax(oworst, std::abs(O(c,d)-match[c].second*match[d].second*S(match[c].first,match[d].first)));
        std::cout << "[atom-centred set overlap d] k index " << ik << ": max |O - S_sub| = " << oworst << std::endl;
        EXPECT_LT(oworst, 1e-11);
    }
}

// (d) Time reversal at the matrix level: S(-k) = conj(S(k)) elementwise -- the phases conjugate under
// k -> -k while the underlying real 2-centre integrals are k-independent.  Exact (same image set, no tol).
TEST(GPW, GeneralK_ConjugateUnderKtoMinusK)
{
    const double a=8.0;
    UnitCell cell(a);
    cell.AddAtom(14,{0.5,0.5,0.5});
    std::shared_ptr<const Real_BS> molCell = MakeBasis(cell);

    const ivec3_t N(4,4,4);
    GpwTestBlock gk(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), N, ivec3_t(1,0,0), molCell, std::make_shared<qcMesh::RasterGridRegistry>(), 0.0);   //  k = (1/4,0,0)
    GpwTestBlock gmk(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), N, ivec3_t(3,0,0), molCell, std::make_shared<qcMesh::RasterGridRegistry>(), 0.0);   // -k = (3/4,0,0) == -(1/4,0,0) mod 1
    const Complex_OIBS& Sk  = gk;
    const Complex_OIBS& Smk = gmk;
    const auto& A = Sk.MakeOverlap();
    const auto& B = Smk.MakeOverlap();
    const size_t n=A.rows();
    double m=0.0;
    for (size_t i=0;i<n;i++)
        for (size_t j=0;j<n;j++)
            m=qchem::NanMax(m, std::abs(B(i,j)-std::conj(A(i,j))));
    EXPECT_LT(m, 1e-12) << "S(-k) must equal conj(S(k))";
}

// THE ONE-ELECTRON MATRICES ARE CONTINUOUS IN k -- INCLUDING AT k=1/4, where the SCF blows up.
//
// doc/Benchmark.md footnote 1: a single-k SCF is smooth in k except at EXACTLY 1/4 and 3/4, where it lands
// 2.5 Ha high (and k=1/4+1e-9 is fine, so it is an exact-value branch, not physics).  Those are the k where
// the Bloch phase e^{2 pi i k n} is purely imaginary for odd n, i.e. its REAL part is cos(pi/2) ~ 6e-17
// instead of O(1) -- so the first suspect is an operator built by a phase-weighted lattice sum.
//
// This gate SPLITS THAT SEARCH IN HALF, with no SCF, no density and no occupations in the picture: S, T and
// V are analytic functions of k, so ||M(1/4)|| must sit between its neighbours ||M(1/4 -+ delta)||.  If it
// does not, the defect is IN the operator and this test names which one.  If it does, every 1E operator is
// EXONERATED at the bad k and the defect is downstream -- in the density, the collocation or the fill.
// Cheap (three small Bloch matrices per k) and it runs on the SAME Si FCC cell as the failing SCF.
TEST(GPW, GeneralK_OneElectronMatricesAreContinuousAtQuarterK)
{
    const double a=10.26;
    FCCUnitCell cell(a);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    std::shared_ptr<const Real_BS> mol(BasisSet::Gaussian::Factory(
        BasisSetData::SIPP_SR, &cell, BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));

    // k = s(1,1,1) via the shift, so s is EXACT: N=1 makes k = (0+shift)/1 = shift.
    auto norms=[&](double s, double& nS, double& nT, double& nV)
    {
        GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0), 1.0, rvec3_t(s,s,s)),
                    mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut=*/0.0);
        const Complex_OIBS& g = gpw;
        auto fro=[](const auto& M){ double t=0.0;
            for (size_t i=0;i<M.rows();i++) for (size_t j=0;j<M.columns();j++) t+=std::norm(M(i,j));
            return std::sqrt(t); };
        nS=fro(g.MakeOverlap()); nT=fro(g.MakeKinetic()); nV=fro(g.MakeNuclear(&cell));
    };

    const auto gth0 = Pseudopotential::GetGTH("Si","LDA",4);
    // ELEMENT-WISE continuity, because a NORM cannot see the bug class this test exists for: ||conj(M)||
    // == ||M|| for every M, so a conjugated Bloch phase -- the historic complex-k defect (doc/GPWPlan,
    // "Complex-k GPW FIXED": the KB projector images summed with e^{+ikR} instead of e^{-ikR}) -- passes a
    // norm check at EVERY k while the matrix is wrong.  M(1/4) must equal the midpoint of its neighbours
    // element by element, to O(dk^2).
    auto mats=[&](double s)
    {
        GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0), 1.0, rvec3_t(s,s,s)),
                    mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut=*/20.0);
        const auto& ev = gpw;
        const Complex_OIBS& g = gpw;
        std::vector<chmat_t> m;
        m.push_back(g.MakeOverlap()); m.push_back(g.MakeKinetic());
        m.push_back(ev.MakeLocalPPLong(&cell, gth0.local, *ev.RasterLadder()));
        m.push_back(ev.MakeLocalPPShort(&cell, gth0.local));
        m.push_back(ev.MakeSeparablePP(&cell, gth0.nonlocal));
        // The potential-matrix path at G != 0.  GeneralK_ConstantFieldEqualsV0OverlapAtQuarterK tests this
        // machine with a closure that is nonzero ONLY at dm=(0,0,0) -- the G=0 component -- so every
        // OFF-ZERO Fourier component of a potential, and the pair phases that come with it, is untested at
        // complex k.  A structured field exercises them.
        m.push_back(ev.OverlapMatrix([](const ivec3_t& dm)->dcmplx
            { const int s=std::abs(dm.x)+std::abs(dm.y)+std::abs(dm.z);
              return s<=2 ? dcmplx(1.0/(1.0+s), 0.3/(1.0+s)) : dcmplx(0.0); }));
        return m;
    };
    {
        // dk=1e-4: the curvature floor is then ~5e-8 (it scales as dk^2 -- VERIFIED 2026-08-19 by shrinking
        // dk ten-fold twice and watching every entry fall by exactly 100x), so 1e-6 is a 20x margin over
        // smoothness and still 1000x under anything that could move the SCF.
        const auto A=mats(0.2499), B=mats(0.250), C=mats(0.2501);
        static const char* kName[]={"S","T","V_loc-long","V_loc-short","V_KB","V(G!=0) collocation"};
        for (size_t t=0;t<A.size();++t)
        {
            double worst=0.0; size_t wi=0, wj=0;
            for (size_t i=0;i<A[t].rows();i++)
                for (size_t j=0;j<A[t].columns();j++)
                {
                    const double d=std::abs(B[t](i,j)-0.5*(A[t](i,j)+C[t](i,j)));
                    if (d>worst) { worst=d; wi=i; wj=j; }
                }
            std::cout << "[elementwise] " << kName[t] << " worst |M(1/4) - mid| = " << worst
                      << "  at (" << wi << "," << wj << ")" << std::endl;
            EXPECT_LT(worst, 1e-6) << kName[t] << " is not element-wise continuous at k=1/4"
                                   << " (a NORM check cannot see a conjugated phase; this can)";
        }
    }

    double S0,T0,V0, S1,T1,V1, S2,T2,V2;
    norms(0.249, S0,T0,V0);
    norms(0.250, S1,T1,V1);      // the k the SCF fails at
    norms(0.251, S2,T2,V2);
    std::cout << "[1E vs k] ||S|| " << S0 << " " << S1 << " " << S2
              << "   ||T|| " << T0 << " " << T1 << " " << T2
              << "   ||V|| " << V0 << " " << V1 << " " << V2 << std::endl;

    // THE PSEUDOPOTENTIAL HALF, which is what the SCF actually uses (Een = V_loc + V_nl, and Een is the
    // term that comes out wrong).  Same continuity requirement, and the KB nonlocal is the historic home of
    // complex-only phase bugs -- doc/GPWPlan.md's "Complex-k GPW FIXED" was exactly a conjugation on the KB
    // projector images, inert at every TRIM k and live only here.  Needs the DFT tier (densityEcut>0) since
    // V_loc-long is a G-space sum.
    const auto gth = Pseudopotential::GetGTH("Si","LDA",4);
    auto ppNorms=[&](double s, double& nL, double& nSh, double& nKB)
    {
        GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0), 1.0, rvec3_t(s,s,s)),
                    mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut=*/20.0);
        const auto& ev = gpw;
        auto fro=[](const auto& M){ double t=0.0;
            for (size_t i=0;i<M.rows();i++) for (size_t j=0;j<M.columns();j++) t+=std::norm(M(i,j));
            return std::sqrt(t); };
        nL =fro(ev.MakeLocalPPLong (&cell, gth.local, *ev.RasterLadder()));
        nSh=fro(ev.MakeLocalPPShort(&cell, gth.local));
        nKB=fro(ev.MakeSeparablePP (&cell, gth.nonlocal));
    };
    double L0,H0,K0, L1,H1,K1, L2,H2,K2;
    ppNorms(0.249, L0,H0,K0);
    ppNorms(0.250, L1,H1,K1);
    ppNorms(0.251, L2,H2,K2);
    std::cout << "[PP vs k] ||V_loc-long|| " << L0 << " " << L1 << " " << L2
              << "   ||V_loc-short|| " << H0 << " " << H1 << " " << H2
              << "   ||V_KB|| " << K0 << " " << K1 << " " << K2 << std::endl;

    // Betweenness with a generous pad: over dk=0.002 these norms move by ~1e-3 relative, so a genuine
    // operator defect (the SCF sees a 2.5 Ha energy error) cannot hide inside this tolerance.
    auto between=[](double lo, double mid, double hi, const char* what)
    {
        const double a=std::min(lo,hi), b=std::max(lo,hi), pad=1e-6*std::max(1.0,std::abs(mid));
        EXPECT_GE(mid, a-pad) << what << " is not continuous at k=1/4";
        EXPECT_LE(mid, b+pad) << what << " is not continuous at k=1/4";
    };
    between(S0,S1,S2, "||S(k)||");
    between(T0,T1,T2, "||T(k)||");
    between(V0,V1,V2, "||V(k)||");
    between(L0,L1,L2, "||V_loc-long(k)||");
    between(H0,H1,H2, "||V_loc-short(k)||");
    between(K0,K1,K2, "||V_KB(k)||");
}

// THE CONSTANT-FIELD INVARIANT AT COMPLEX k -- the collocation/integrate-back path, which is the one
// operator the continuity gate above does NOT cover and the one the SCF's Hartree/XC matrix is built by.
//
// <chi_i^k|V0|chi_j^k> = V0 <chi_i^k|chi_j^k> at EVERY k: a constant field cannot do anything but scale the
// overlap.  OverlapWithConstantFieldEqualsV0Overlap asserts this at GAMMA and compares only the REAL parts,
// which at Gamma is the whole matrix -- so at complex k, where the imaginary part IS the physics, this
// invariant has never been checked at all.  Here it runs at k = 0.249 / 0.250 / 0.251 on the FULL complex
// matrix.  Motivation (doc/Benchmark.md footnote 1): at exactly k=1/4 the SCF's frontier gap collapses from
// 0.10 Ha to ~1e-3 at ITERATION 1, from a k-independent uniform seed, while every static operator is
// continuous -- so the k-dependence that moved has to be in this path.
TEST(GPW, GeneralK_ConstantFieldEqualsV0OverlapAtQuarterK)
{
    const double a=10.0;
    UnitCell cell(a);
    cell.AddAtom(14,{0.5,0.5,0.5});
    std::shared_ptr<const Real_BS> molCell = MakeBasis(cell);
    const double V0=0.7;

    auto resid=[&](double s)
    {
        auto sym=[&]{ return Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0), 1.0, rvec3_t(s,s,s)); };
        GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), sym(), molCell, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut=*/30.0);   // collocation tier on
        GpwTestBlock gpwRef(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), sym(), molCell, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut=*/ 0.0);   // analytic Bloch overlap reference
        const auto& ev = gpw;
        const chmat_t M = ev.OverlapMatrix([V0](const ivec3_t& dm)->dcmplx
            { return (dm.x==0 && dm.y==0 && dm.z==0) ? dcmplx(V0) : dcmplx(0.0); });
        const auto& S = static_cast<const Complex_OIBS&>(gpwRef).MakeOverlap();
        double num=0.0, den=0.0;
        for (size_t i=0;i<S.rows();i++)
            for (size_t j=0;j<S.columns();j++)
            {                                        // the FULL complex residual, not just the real part
                const dcmplx d = M(i,j) - V0*S(i,j);
                num+=std::norm(d); den+=std::norm(V0*S(i,j));
            }
        return std::sqrt(num/den);
    };

    const double r0=resid(0.249), r1=resid(0.250), r2=resid(0.251);
    std::cout << "[<i|V0|j> vs V0<i|j>] k=0.249 " << r0 << "   k=0.250 " << r1 << "   k=0.251 " << r2 << std::endl;
    // The residual IS the collocation grid error, so it is not zero -- but it is a smooth function of k, and
    // k=1/4 must not stand out from its immediate neighbours.
    EXPECT_LT(r1, 6e-2)              << "constant-field invariant broken at k=1/4";
    EXPECT_LT(r1, 2.0*std::max(r0,r2)) << "the k=1/4 collocation residual is anomalous vs its neighbours";
}

// THE 1E SPECTRUM ITSELF vs k.  Every operator that enters the iteration-1 Hamiltonian has now been shown
// continuous at k=1/4 (the two gates above), yet the SCF's iteration-1 energy jumps 0.76 Ha between
// k=0.24999 and k=0.25 and its frontier gap halves (doc/Benchmark.md footnote 1).  Continuous H and S force
// a continuous spectrum, so this gate asks the eigenvalues directly: solve H C = e S C for the STATIC
// H = T + V_loc-long + V_loc-short + V_KB (iteration 1 adds only a CONSTANT times S, which shifts every
// level equally and cannot change a gap).  If the spectrum is smooth, the defect is not in the k-block's
// linear algebra at all and the search moves to what the SCF does with it -- the fill.
TEST(GPW, GeneralK_OneElectronSpectrumIsContinuousAtQuarterK)
{
    const double a=10.26;
    FCCUnitCell cell(a);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    std::shared_ptr<const Real_BS> mol(BasisSet::Gaussian::Factory(
        BasisSetData::SIPP_SR, &cell, BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    const auto gth = Pseudopotential::GetGTH("Si","LDA",4);

    auto spectrum=[&](double s)
    {
        GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0), 1.0, rvec3_t(s,s,s)),
                    mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut=*/20.0);
        const auto& ev = gpw;
        const Complex_OIBS& g = gpw;
        hmat_t<dcmplx> H(g.MakeKinetic().rows());
        const auto T=g.MakeKinetic();
        const auto L=ev.MakeLocalPPLong(&cell, gth.local, *ev.RasterLadder()), Sh=ev.MakeLocalPPShort(&cell, gth.local),
                   K=ev.MakeSeparablePP(&cell, gth.nonlocal);
        for (size_t i=0;i<H.rows();i++)
            for (size_t j=i;j<H.columns();j++)
                H(i,j)=0.5*T(i,j)+L(i,j)+Sh(i,j)+K(i,j);        // Grad2 = -nabla^2, the 1/2 lives here
        std::unique_ptr<LASolver<dcmplx>> la(LASolver<dcmplx>::Factory(qchem::Cholesky));
        la->SetBasisOverlap(g.MakeOverlap());
        return std::get<rvec_t>(la->Solve(H));
    };

    const rvec_t e0=spectrum(0.24999), e1=spectrum(0.25), e2=spectrum(0.25001);
    ASSERT_EQ(e0.size(), e1.size()); ASSERT_EQ(e1.size(), e2.size());
    std::cout << "[1E spectrum] k=0.24999 / 0.25 / 0.25001, first 6 levels + the 4|5 gap:\n";
    for (size_t i=0;i<std::min<size_t>(6,e1.size());i++)
        std::cout << "   e" << i << "  " << e0[i] << "  " << e1[i] << "  " << e2[i] << "\n";
    if (e1.size()>4)
        std::cout << "   gap(4|5) " << e0[4]-e0[3] << "  " << e1[4]-e1[3] << "  " << e2[4]-e2[3] << std::endl;

    // Over dk=1e-5 every level must move by ~1e-5.  A pad of 1e-3 is 100x that and still 1000x smaller than
    // the 0.05 Ha gap collapse the SCF reports.
    for (size_t i=0;i<e1.size();i++)
        EXPECT_NEAR(e1[i], 0.5*(e0[i]+e2[i]), 1e-3) << "1E level " << i << " is discontinuous at k=1/4";
}

// ANALYTIC KB == MESH KB.  The GTH projector is polynomial x Gaussian, so when the model exposes its closed
// Gaussian form (SeparablePotential_Gaussian) MakeSeparablePP assembles <chi_i^k|beta Y_lm> ANALYTICALLY via
// the molecular <chi|g> lattice-sum seam -- no mesh, exact.  This gate pins the analytic path against the
// legacy mesh quadrature it replaced: a wrapper hiding the Gaussian face forces the mesh path on the SAME
// model, and the two matrices must agree to the MESH's own quadrature error (the analytic one is exact).
namespace
{
class MeshOnlyKB : public virtual BasisSet::SpeciesProjectorSet_R   // a projector set WITHOUT the closed-Gaussian face: the mesh route only
{
    const Pseudopotential::HGH_SeparablePotential& h;
public:
    explicit MeshOnlyKB(const Pseudopotential::HGH_SeparablePotential& h_) : h(h_) {}
    virtual size_t Count(int Z)           const override {return h.Count(Z);}
    virtual double Weight(int Z, size_t p) const override {return h.Weight(Z,p);}
    virtual int    L(int Z, size_t p) const override {return h.L(Z,p);}
    virtual double RadialQ(int Z, size_t p, double q) const override {return h.RadialQ(Z,p,q);}
    virtual double RadialR(int Z, size_t p, double r) const override {return h.RadialR(Z,p,r);}
    virtual double SharpnessR(int Z, size_t p) const override {return h.SharpnessR(Z,p);}
};
} //anon
TEST(GPW, AnalyticSeparablePPMatchesMesh)
{
    const double a=10.26;
    FCCUnitCell cell(a);
    cell.AddAtom(14, {0,0,0});                    // the corner atom = the wrap-sensitive case
    cell.AddAtom(14, {0.25,0.25,0.25});
    // SR basis + AUTO Rcut (the production SCF configuration): the comparison needs a SCREENED-COMPLETE image
    // set.  At an under-enumerated Rcut the two paths truncate DIFFERENTLY -- the mesh's Bloch orbital catches
    // chi-image x beta-image separations up to 2 Rcut while the analytic single sum stops at Rcut (the "two
    // self-consistent schemes" pin, doc/GPWPlan.md) -- measured 9.3e-2 for diffuse SIPP at Rcut=1.5a vs
    // agreement at AUTO.  Complete enumeration is the production setting; the gate pins THAT.
    std::shared_ptr<const Real_BS> mol(
        BasisSet::Gaussian::Factory(BasisSetData::SIPP_SR, &cell,
                                    BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut*/20.0);

    const auto gth = Pseudopotential::GetGTH("Si","LDA",4);
    MeshOnlyKB meshOnly(gth.nonlocal);
    // Call the EVALUATOR directly: the IBS's MakeSeparablePotential is framework-cached by BasisSetID (which
    // does not key the potential model), so a second call through the IBS would replay the first matrix.
    const auto& ev = gpw;
    auto Va = ev.MakeSeparablePP(&cell, gth.nonlocal);   // closed-Gaussian face -> ANALYTIC
    auto Vm = ev.MakeSeparablePP(&cell, meshOnly);       // face hidden -> legacy mesh quadrature

    ASSERT_EQ(Va.rows(), Vm.rows());
    double num=0.0, den=0.0, imax=0.0;
    for (size_t i=0;i<Va.rows();i++)
        for (size_t j=0;j<Va.columns();j++)
        {
            const dcmplx va=Va(i,j), vm=Vm(i,j);
            num += std::norm(va-vm);
            den += std::norm(vm);
            imax = qchem::NanMax(imax, std::fabs(va.imag()));
        }
    double rel=std::sqrt(num/den);
    std::cout << "[analytic KB] ||Va-Vm||_F/||Vm||_F = " << rel << "  max|Im(Va)| = " << imax << std::endl;
    EXPECT_LT(imax, 1e-12);                       // Gamma: analytic KB matrix is real
    EXPECT_LT(rel,  1e-8) << "analytic KB must match the mesh quadrature to the mesh's own error (measured 4.2e-10 at the alias-bound mesh, 12.1 Ha)";
}

// THE d-CHANNEL SIBLING (2026-08-06).  The gate above uses Si (q4: l=0,1 only), so this is the only place
// the ANALYTIC KB's l=2 Cartesian expansion is compared against anything: same analytic-vs-mesh comparison,
// on a species whose h-matrix carries an l=2 channel (Mn q7: l=0 3x3, l=1 2x2, l=2 1x1 h=-7.995).
// MEASURED 2026-08-06: rel = 3.09e-2 (vs 2.4e-9 for the Si gate), and it sat DISABLED for five weeks as "a
// REAL l=2 disagreement ... could still be the MESH arm being coarse -- the next step is a densityEcut sweep".
// THE SWEEP WAS RUN 2026-09-14 (V2.5): rel = 3.5e-2 / 3.8e-4 / 7.2e-8 / 1.1e-8 / 1.1e-8 at densityEcut =
// 20 / 40 / 72 / 100 / 320.  rel -> a 1e-8 plateau, so the ANALYTIC l=2 IS EXONERATED: the 3e-2 was the MESH
// arm, handed a 20 Ha grid for a basis with alpha_max=36 (the evaluator had been warning "densityEcut=20 <
// 2*alpha_max=72" on every run).  The KB mesh fallback now floors its own cutoff at C*alpha_max + alpha_beta
// (GPW_Evaluator::PPMeshParams), which is what re-enabled this gate at the ORIGINAL under-resolved
// densityEcut=20 -- that under-resolution is now the point: the oracle must not inherit it.
// SINCE 2026-12-24 (GridOwnershipDesign S4c step 3, ruling D2 (c)) the block has no density grid at all and the KB mesh is sized by the
// alias bound UniformMeshPairCutoff(p = 40.65, L = 4, eps = PairRoutingEps 1e-7) = 116.9 Ha: rel 3.4e-10, on the plateau (the old floor
// alone, 76.7 Ha, read 2.1e-8).  The gate tightened from 1e-6 to 1e-8 on that measurement.  ~30 s.
TEST(GPW, AnalyticSeparablePPMatchesMesh_DChannel)
{
    const double a=8.40;                          // the MnO-scale cell (keeps the image sums modest)
    FCCUnitCell cell(a);
    cell.AddAtom(25, {0,0,0});
    cell.AddAtom(25, {0.25,0.25,0.25});
    std::shared_ptr<const Real_BS> mol(
        BasisSet::Gaussian::Factory(BasisSetData::VALENCE_LOWQ_SR, &cell,
                                    BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    // densityEcut=20 is DELIBERATELY below this basis's density floor (2*alpha_max=72) -- the mesh arm must NOT inherit it, and since S4c
    // step 3 it cannot: the KB mesh reads only the alias bound (116.9 Ha here).
    GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut*/20.0);

    const auto gth = Pseudopotential::GetGTH("Mn","LDA",7);
    int maxl=0; for (size_t p=0;p<gth.nonlocal.Count(25);++p)
        maxl=std::max(maxl, gth.nonlocal.L(25,p));
    ASSERT_EQ(maxl, 2) << "Mn q7 must carry the l=2 (d) KB channel this gate exists to test";

    MeshOnlyKB meshOnly(gth.nonlocal);
    const auto& ev = gpw;
    auto Va = ev.MakeSeparablePP(&cell, gth.nonlocal);   // closed-Gaussian face -> ANALYTIC (l=2 included)
    auto Vm = ev.MakeSeparablePP(&cell, meshOnly);       // face hidden -> legacy mesh quadrature

    ASSERT_EQ(Va.rows(), Vm.rows());
    double num=0.0, den=0.0, imax=0.0, amax=0.0, mmax=0.0;
    for (size_t i=0;i<Va.rows();i++)
        for (size_t j=0;j<Va.columns();j++)
        {
            const dcmplx va=Va(i,j), vm=Vm(i,j);
            num += std::norm(va-vm);  den += std::norm(vm);
            imax = qchem::NanMax(imax, std::fabs(va.imag()));
            amax = qchem::NanMax(amax, std::abs(va));  mmax = qchem::NanMax(mmax, std::abs(vm));
        }
    const double rel=std::sqrt(num/den);
    std::cout << "[analytic KB d] ||Va-Vm||_F/||Vm||_F = " << rel << "  max|Va| = " << amax
              << "  max|Vm| = " << mmax << "  max|Im(Va)| = " << imax << std::endl;
    EXPECT_LT(imax, 1e-12);                       // Gamma: analytic KB matrix is real
    EXPECT_LT(rel,  1e-8) << "the analytic KB's l=2 channel disagrees with the mesh quadrature (measured 3.4e-10 at the alias-bound mesh)";
}

// The local-PP sweep's ABSOLUTE pair->level rule is STANDALONE-exact (doc/GPWPlan.md 0e-PP step (a)):
// req = kappa*(alpha_i+alpha_j) bounds every pair's spectral tail by e^{-kappa/2} independent of the
// field's sharpness, so doubling kappa (e^{-15} -> e^{-30}) must leave <i|V|j> unchanged to tolerance --
// for the FULL V_loc AND for the split long / short pieces SEPARATELY (each piece must stand alone with
// no cancellation partner, the property step (b)'s analytic short requires).  Also pins the split
// linearity Long + Short == Full (the sweep is linear in the form factor).
TEST(GPW, LocalPPKappaSelfConverged)
{
    const double a=10.26;
    FCCUnitCell cell(a);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    std::shared_ptr<const Real_BS> mol(
        BasisSet::Gaussian::Factory(BasisSetData::SIPP_SR, &cell,
                                    BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    // densityEcut=10 keeps the sweeps cheap: the absolute rule's tail bound e^{-kappa/2} references NO grid
    // (that is its point), so kappa-independence is testable at any ladder.  (First measured at Ecut=20:
    // Full 7.6e-9 / Long 1.4e-9 / Short 1.6e-8 between kappa=30 and 60 -- the e^{-15} class on the nose.)
    GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut*/10.0);
    const auto gth = Pseudopotential::GetGTH("Si","LDA",4);
    const auto& ev = gpw;   // evaluator directly: bypass the framework cache (not model-keyed)

    auto relDiff=[](const chmat_t& A, const chmat_t& B)
    {
        double num=0.0, den=0.0;
        for (size_t i=0;i<A.rows();i++)
            for (size_t j=0;j<A.columns();j++) { num+=std::norm(A(i,j)-B(i,j)); den+=std::norm(B(i,j)); }
        return std::sqrt(num/den);
    };
    using LP=BasisSet::FieldRange;
    const chmat_t Vf=ev.MakeLocalPP(&cell, gth.local, LP::Full);           // kappa=30 (the default)
    const chmat_t Vl=ev.MakeLocalPP(&cell, gth.local, LP::Long);
    const chmat_t Vs=ev.MakeLocalPP(&cell, gth.local, LP::Short);
    setenv("GPW_LOCALPP_RELCUTOFF","60",1);                                // e^{-30}: the converged reference
    const chmat_t Vl60=ev.MakeLocalPP(&cell, gth.local, LP::Long);
    const chmat_t Vs60=ev.MakeLocalPP(&cell, gth.local, LP::Short);
    unsetenv("GPW_LOCALPP_RELCUTOFF");
    const double relL=relDiff(Vl,Vl60), relS=relDiff(Vs,Vs60);
    std::cout << "[localPP kappa] long ||V30-V60||/||V60|| = "<<relL<<"  short = "<<relS<<std::endl;
    EXPECT_LT(relL, 1e-5) << "LONG: kappa=30 not converged (tail bound violated)";
    EXPECT_LT(relS, 1e-5) << "SHORT: kappa=30 not converged (tail bound violated)";
    chmat_t Vls=Vl; Vls+=Vs;                                               // Full's convergence follows by linearity
    EXPECT_LT(relDiff(Vls,Vf), 1e-12) << "split linearity: Long + Short == Full (same sweep, same levels)";

    // Step (b) cross-validation: the ANALYTIC short (exact 3-centre Gaussian lattice sums, the production
    // path since 2026-07-22; periodic G=0 mean subtracted -- the 5.7% double-count bug this gate caught) vs
    // the kappa-ruled GRID short on the PERIODIC crystal.  NOTE the tolerance: the GRID side is the
    // approximate one here -- its SHARPEST pairs saturate at this cheap ladder's top (Ecut=10 -> rung 20;
    // kappa*p unreachable), an error the kappa SELF-convergence above cannot see (both kappas hit the same
    // top).  Measured 3.6e-3 at Ecut=10 (the saturation tail e^{-ecut_top/2p} * V-tilde(ball edge) class);
    // the tolerance 1e-2 pins CONVENTION-class bugs (G=0, phases, normalisation), and the Si/NaF SCF anchors
    // carry the mHa-precision verification of the analytic path.
    const chmat_t Va=ev.MakeLocalPPShort(&cell, gth.local);                // closed-Gaussian face -> ANALYTIC
    const double relA=relDiff(Va,Vs);
    std::cout << "[localPP short] ||analytic-grid||/||grid|| = "<<relA<<std::endl;
    EXPECT_LT(relA, 1e-2) << "analytic short vs kappa-ruled grid short: convention-class disagreement";
}

// The analytic SHORT local PP for a GTH that carries C3/C4 (the r^4, r^6 terms: Li q3) against the grid short
// at a converged ladder, beside two that do not (Si q4, Li q1).  The C4 operator monomial x^6 overran the
// 3-centre Hermite table (fixed LMAX 3) in Release, so Li q3's analytic matrix was off by rel 0.39 while the C1/C2
// species agreed to 1e-10 -- the Li q3 atom came out 9-30 mHa BELOW its basis-converged CP2K ATOM energy
// (OpenWork §3 "Li GTH-PADE-q3 is NON-VARIATIONAL", lane H 2026-11-04).  Hermite3 is now sized per (LA,LB,LC).
// Measured after the fix at densityEcut 160: rel 1.3e-10 / 5.1e-11 / 2.6e-11 (Si q4 / Li q3 / Li q1).  The Si
// basis carries the Li potential: HGH_LocalPotential ignores Z, and the defect is in the operator, not the basis.
TEST(GPW, LocalPPShortAnalyticMatchesGrid_C3C4)
{
    UnitCell cell(10.0);
    cell.AddAtom(14,{0.5,0.5,0.5});
    std::shared_ptr<const Real_BS> mol(
        BasisSet::Gaussian::Factory(BasisSetData::SIPP_SR, &cell,
                                    BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut*/160.0);   // the grid arm converged (40: 1e-3)
    const auto& ev = gpw;
    // The cell's one site is Si, so each model is built FOR Z=14: Li's own parameters (C3, C4 are the point), not a Li species.
    using Pseudopotential::HGH_LocalPotential;
    const HGH_LocalPotential si=Pseudopotential::GetGTH("Si","LDA",4).local;
    const HGH_LocalPotential liq3(14, 3, 0.4, -14.03486849, 9.55347627, -1.76648817, 0.08436998);
    const HGH_LocalPotential liq1(14, 1, 0.78755305, -1.89261247, 0.28605968);
    for (auto [el,q,local] : {std::tuple<const char*,int,const HGH_LocalPotential*>{"Si",4,&si}, {"Li",3,&liq3}, {"Li",1,&liq1}})
    {
        const chmat_t Va=ev.MakeLocalPPShort(&cell, *local);                          // analytic (Overlap3C)
        const chmat_t Vg=ev.MakeLocalPP(&cell, *local, BasisSet::FieldRange::Short);  // grid (form factor)
        double num=0.0, den=0.0;
        for (size_t i=0;i<Va.rows();i++)
            for (size_t j=0;j<Va.columns();j++) { num+=std::norm(Va(i,j)-Vg(i,j)); den+=std::norm(Vg(i,j)); }
        const double rel=std::sqrt(num/den);
        std::cout << "[short C3C4] " << el << " q" << q << "  ||analytic-grid||/||grid|| = " << rel << std::endl;
        EXPECT_LT(rel, 1e-8) << el << " q" << q << ": analytic short local PP disagrees with the grid";
    }
}

// THE NON-GAUSSIAN SHORT FIELD'S FALLBACK (S4c step 4, controller 2026-12-24).  A short local field with no closed Gaussian face is integrated on
// the block's own raster (D2 (a)): sized by the sharpest pair's SpectralReach at the run's routing eps, each primitive pair routed by the
// static-field rule at the field's STATED sharpness (SpeciesRadialField::SharpnessQ).  Three claims:
//  - ACCURACY: the Si GTH short with its Gaussian face hidden matches the analytic short (Overlap3C) to 1e-8, as the C3C4 gate holds the
//    grid route to (the floor ladder C alpha_max it replaced, 4 Ha here, missed by rel 0.18);
//  - THE REPORT: the block holds only the pair-loop tolerances (the tol= split), so a stated raster tolerance does not reach this ladder,
//    and the run report says which tolerances it used rather than drop the setting silently;
//  - THE REFUSAL: a field that states no sharpness is refused with the fix, never given a default.
namespace
{
//! The Si GTH local field WITHOUT its closed-Gaussian capability: the same v(r), v(q), and (when \a stateSharpness) the same G-space
//! sharpness, so only the route differs.
struct HiddenGaussianField : public virtual BasisSet::SpeciesRadialField
{
    HiddenGaussianField(const BasisSet::SpeciesRadialField_Gaussian& f, bool stateSharpness) : itsF(f), itsState(stateSharpness) {}
    double ValueR(int Z, double r, BasisSet::FieldRange fr) const override {return itsF.ValueR(Z,r,fr);}
    double ValueQ(int Z, double q2, BasisSet::FieldRange fr) const override {return itsF.ValueQ(Z,q2,fr);}
    double CellMeanQ(int Z, BasisSet::FieldRange fr) const override {return itsF.CellMeanQ(Z,fr);}
    bool   CanSharpnessQ() const override {return itsState;}
    double SharpnessQ(int Z, BasisSet::FieldRange fr) const override
    {
        if (!itsState) return BasisSet::SpeciesRadialField::SharpnessQ(Z,fr);   // throws, as a field that cannot say does
        double beta=0.0;
        for (const auto& g : itsF.AsGaussians(Z,fr)) beta=std::max(beta, g.alpha);   // the G envelope of a Gaussian sum: its largest alpha
        return beta;
    }
    const BasisSet::SpeciesRadialField_Gaussian& itsF;
    bool itsState;
};
} //anon
TEST(GPW, ANonGaussianShortFieldIsIntegratedToEpsAndReportsItsRaster)
{
    namespace rpt=qchem::report;
    UnitCell cell(10.0);
    cell.AddAtom(14,{0.5,0.5,0.5});
    std::shared_ptr<const Real_BS> mol(
        BasisSet::Gaussian::Factory(BasisSetData::SIPP_SR, &cell,
                                    BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    GPWTolerances stated; stated.rasterX=3.0;            // a stated raster tolerance: the run's fits read it, the fallback does not
    const auto ladder=BasisSet::Gaussian::MakeRasterLadder(cell, *mol, {.densityEcut=-1.0, .tol=stated}, std::make_shared<qcMesh::RasterGridRegistry>());
    GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0)), mol, ladder,
                     BasisSet::Gaussian::MakeLatticeScreener(true, BasisSet::Gaussian::DensityEps(stated)), nullptr, BasisSet::Gaussian::CellImages::Periodic, {}, stated);
    const auto& ev=gpw;
    const auto si=Pseudopotential::GetGTH("Si","LDA",4).local;
    const HiddenGaussianField hidden(si, /*stateSharpness*/true), silent(si, /*stateSharpness*/false);

    try { (void)ev.MakeLocalPPShort(&cell, silent); ADD_FAILURE() << "a field that states no sharpness must be refused"; }
    catch (const std::invalid_argument& e)
    { EXPECT_NE(std::string(e.what()).find("To fix this"), std::string::npos) << "the refusal must say how to fix it: " << e.what(); }

    rpt::ClearGlobal();
    rpt::Begin("FallbackRaster", "fixed");
    chmat_t Vf;
    {
        rpt::Section pp("pp");
        Vf=ev.MakeLocalPPShort(&cell, hidden);           // no Gaussian face -> the block's fallback ladder
    }
    const rpt::json pp=rpt::CurrentRunReport()["pp"];
    rpt::End();
    ASSERT_TRUE(pp.contains("fallbackRaster")) << "the fallback ladder was built without saying which tolerances it used";
    const rpt::json& f=pp["fallbackRaster"];
    EXPECT_EQ(f["rasterTolerances"].get<std::string>(), "defaults");
    EXPECT_GE(f["levels"].get<long>(), 1);
    EXPECT_NE(f["why"].get<std::string>().find("rasterX"), std::string::npos) << "the report must name the stated settings it does not apply";
    const double p2=f["p"].get<double>(), eps=f["eps"].get<double>();
    const int    L=f["L"].get<int>();
    EXPECT_GE(f["ecutL0"].get<double>(), BasisSet::Gaussian::SpectralReach(p2, L, eps)) << "the raster is below the sharpest pair's reach";
    ASSERT_TRUE(pp.contains("fallbackFieldSharpness"));
    EXPECT_EQ(pp["fallbackFieldSharpness"]["beta"].get<double>(), hidden.SharpnessQ(14, BasisSet::FieldRange::Short)) << "routed by the field's stated sharpness";

    const chmat_t Va=ev.MakeLocalPPShort(&cell, si);     // the analytic short of the same field (Overlap3C)
    double num=0.0, den=0.0;
    for (size_t i=0;i<Va.rows();i++)
        for (size_t j=0;j<Va.columns();j++) { num+=std::norm(Va(i,j)-Vf(i,j)); den+=std::norm(Va(i,j)); }
    const double rel=std::sqrt(num/den);
    std::cout << "[fallback raster] L0 " << f["ecutL0"].get<double>() << " Ha: ||fallback-analytic||/||analytic|| = " << rel << std::endl;
    EXPECT_LT(rel, 1e-8) << "the fallback's short local PP is not the field's to eps";
}

// ============================ Shubnikov S2: the G-space channel-pair star-average ============================
// doc/SymmetryUpgradePlan.md §7 step 7 S2.  The pair diagonalizes the spin action: the total is EVEN under
// Flip, the magnetization m-tilde is ODD (character chi = -1 on sigma=Flip ops).  Fixture: the MnO AFM-II
// rhombohedral cell's Shubnikov group (S1); fields = analytic structure
// factors of point moments on the two Mn sublattices (f1 = 0, f2 = (1/2,1/2,1/2)), for which
// m-tilde(m) = mu [1 - (-1)^(h+k+l)] and rho-tilde(m) = a + b(-1)^(h+k+l) exactly.
namespace
{
using SL_SymOp = qchem::Symmetry::Lattice_3D::SymOp;

std::vector<SL_SymOp> MnOShubnikovOps()
{
    using namespace qchem::Symmetry::Lattice_3D;
    const double a=8.40;
    Matrix3D<double> A(a, a/2, a/2,  a/2, a, a/2,  a/2, a/2, a);
    std::vector<AtomSite> afm = { {25, rvec3_t(0.0 ,0.0 ,0.0 ), +1},
                                  {25, rvec3_t(0.5 ,0.5 ,0.5 ), -1},
                                  { 8, rvec3_t(0.25,0.25,0.25),  0},
                                  { 8, rvec3_t(0.75,0.75,0.75),  0} };
    return SpaceGroup::Detect(A, afm).ShubnikovOps(afm);
}

// Structure factor of point amplitudes (aUp at f1, bUp at f2) over the G-index ball |m_i|<=1.
ΔG_Map PointPairMap(double atF1, double atF2)
{
    ΔG_Map out;
    for (int h=-1;h<=1;h++) for (int k=-1;k<=1;k++) for (int l=-1;l<=1;l++)
    {
        const double par = (std::abs(h+k+l)%2) ? -1.0 : 1.0;   // e^{-2pi i m.f2} = (-1)^(h+k+l)
        out[ivec3_t(h,k,l)] = dcmplx(atF1 + par*atF2, 0.0);
    }
    return out;
}
double MapDiff(const ΔG_Map& a, const ΔG_Map& b)
{
    double d=0;
    for (const auto& [m,v] : a) { auto it=b.find(m); d=qchem::NanMax(d, std::abs(v-(it==b.end()?dcmplx(0):it->second))); }
    for (const auto& [m,v] : b) { auto it=a.find(m); d=qchem::NanMax(d, std::abs(v-(it==a.end()?dcmplx(0):it->second))); }
    return d;
}
} //anon

TEST(GPW, ShubnikovGMapOddFixesStaggeredMagnetizationAndGreyKillsIt)
{
    auto rops = MnOShubnikovOps();
    ASSERT_EQ(rops.size(), 24u);

    // m-tilde of the exact staggered pair: +mu at f1, -mu at f2.
    ΔG_Map mt = PointPairMap(+0.7, -0.7);
    // The ODD average is the exact projector: the staggered m-tilde is its fixed point.
    EXPECT_LT(MapDiff(SymmetrizeGMap(mt, rops, /*odd*/true), mt), 1e-12);
    // The EVEN average over the same ops (as if m were a charge) ERASES it -- the G-space form of
    // "the grey group averages the AFM away": every surviving coefficient collapses to ~0.
    auto grey = SymmetrizeGMap(mt, rops, /*odd*/false);
    double worst=0; for (const auto& [m,v] : grey) worst=qchem::NanMax(worst, std::abs(v));
    EXPECT_LT(worst, 1e-12);

    // The TOTAL density of the AFM state has EQUAL site charges (up's a+dn's b == up's b+dn's a), so
    // it is EVEN and fixed by the even average -- the Hartree-side contract (spin never enters V_H;
    // both chemical-lattice cosets included).
    ΔG_Map rt = PointPairMap(1.2, 1.2);
    EXPECT_LT(MapDiff(SymmetrizeGMap(rt, rops, /*odd*/false), rt), 1e-12);

    // A PERTURBED magnetization projects back onto the mirror: +0.70/-0.66 -> +/-0.68.
    ΔG_Map pert;
    for (int h=-1;h<=1;h++) for (int k=-1;k<=1;k++) for (int l=-1;l<=1;l++)
    {
        const double par = std::abs(h+k+l)%2 ? -1.0 : 1.0;
        pert[ivec3_t(h,k,l)] = dcmplx(0.70 - 0.66*par, 0.0);
    }
    auto proj = SymmetrizeGMap(pert, rops, /*odd*/true);
    ΔG_Map want = PointPairMap(+0.68, -0.68);
    EXPECT_LT(MapDiff(proj, want), 1e-12);
}

TEST(GPW, MagneticSymmetryDefectsSeparateMirrorKeepersFromBreakers)
{
    auto rops = MnOShubnikovOps();

    // The EXACT magnetic pair: rho_up = a at f1 + b at f2, rho_dn = the swap (b at f1 + a at f2).
    ΔG_Map up = PointPairMap(1.0, 0.3), dn = PointPairMap(0.3, 1.0);
    auto d0 = MagneticSymmetryDefects(up, dn, rops);
    for (double d : d0) EXPECT_LT(d, 1e-12) << "the exact AFM pair must carry EVERY Shubnikov op";

    // BREAK the mirror (the run-31 disease: one sublattice's moment shrinks): flip ops must fire,
    // sublattice-preserving (None) ops must stay clean -- WHICH ops broke is the readout.
    ΔG_Map dnB = PointPairMap(0.3, 0.8);       // the f2 moment lost 0.2
    auto dB = MagneticSymmetryDefects(up, dnB, rops);
    for (size_t i=0;i<rops.size();++i)
        if (rops[i].sigma==qchem::Symmetry::SpinAction::Flip) EXPECT_GT(dB[i], 1e-3);
        else                                                  EXPECT_LT(dB[i], 1e-12);
}

// ============ The DIFFUSE-d V_long ORACLE gate (probes 55-57, doc/SphericalLatticePlan.md) ============
// Probes 55A/B/D bisected the v2-span MnO collapse to the DIFFUSE Mn d (0.18); the 55B breakdown put
// the -13.3 Ha in E_loc; probe 56 (GPW_LONG_SWEEP) exonerated the LEVEL ROUTING (both paths agree);
// probe 57 (rigid shift) exonerated the wrap/corner family.  Both V_long paths share ONE machine: the
// collocation INTEGRATE-BACK of the G-restricted field against pair products.  This gate holds that
// machine against a from-scratch oracle no production code touches:
//     h_ij = (Omega/N^3) Sum_r chi_i(r) chi_j(r) V_long(r)
// with chi the explicitly image-summed Bloch functions and V_long the explicit G-sum of the GTH
// erf-Coulomb form factor f_long(G) = -4 pi Z e^{-G^2 rloc^2/2} / G^2 (Mn q7 has NO C terms: the
// local PP is PURE erf, V_short == 0 -- the whole E_loc rides V_long).  Basis: s+p+d LMultiplets at
// {0.18, 0.38, 24.0} -- the convicted diffuse d, the healthy-control d, and a tight exponent so the
// multigrid ladder is DEEP (the failing runs' routing conditions).  DISABLED: ~2-4 min hand gate.
// THE METRIC DIAGONAL OF EACH SCALAR FIT BASIS, against its definition -- the gate behind the
// orthogonal-vs-orthoNORMAL distinction (user, 2026-08-22).  FIT_SF_Ortho (R1.0) is ORTHOGONAL: metric DIAGONAL,
// hence no linear solve.  That admits two cases, and the difference between them is a factor w_g in the
// fit coefficients, so each basis's answer is PINNED here rather than assumed:
//
//   plane-wave {G} : orthoNORMAL -- all ones (OrthoNormalScalarFitter is built on this and never asks)
//   delta          : orthogonal  -- <delta_g|delta_g> = w_g, the quadrature weights
//
// The Gaussian auxiliary basis (1/Norm_a^2) is not exercised here: its fit takes the full S^-1 solve and
// never reads the diagonal, so the molecular suite pins it end-to-end instead.
TEST(GPW, OverlapDiagonalPerRepresentation)
{
    const double a=6.0;
    UnitCell cell(a);
    cell.AddAtom(14,{0.5,0.5,0.5});
    std::shared_ptr<const Real_BS> molCell = MakeBasis(cell);
    GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), molCell, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut=*/30.0);
    qcMesh::MeshParams mp;

    // (1) The PLANE-WAVE fit representation: ones, one per {G}.
    // R1.0: the diagonal is the FIT_SF_Ortho face's, reached by the admission a factory makes (RequireDiagonalMetric).
    const auto pwFit=BasisSet::RequireDiagonalMetric(std::shared_ptr<const BasisSet::cFIT_SF_ABS>(gpw.CreateVxcFitBasisSet(&cell, {.raster={.cover=mp.relCutoff}})), "the test");
    const vec_t<dcmplx> dPW=pwFit->OverlapDiagonal();
    ASSERT_EQ(dPW.size(), pwFit->GetNumFunctions()) << "one metric diagonal entry per fit function";
    for (size_t g=0; g<dPW.size(); g++) EXPECT_EQ(dPW[g], dcmplx(1.0)) << "plane waves are orthoNORMAL";

    // (2) The DELTA representation: the weights themselves, over this cell's own XC quadrature.
    BasisSet::FitQuadrature q=MakeMeshMaker(cell)->Make(mp, qcMesh::NoSymmetry());   // a bare block: no imposition, the plain mesh
    BasisSet::DeltaFit_IBS<dcmplx> dfit(std::make_shared<::qchem::BasisSet::BasisCache>(), q, Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0)));
    const vec_t<dcmplx> dD=dfit.OverlapDiagonal();
    ASSERT_EQ(dD.size(), q.GetMesh()->size()) << "a delta basis has one function per mesh point";
    for (size_t g=0; g<dD.size(); g++)
        EXPECT_EQ(dD[g], dcmplx(q.GetMesh()->Weights()[g])) << "<delta_g|delta_g> = w_g (orthogonal, NOT orthonormal)";
    // ...which is exactly what makes its fit the point VALUES: c_g = <delta_g|f>/w_g = f(r_g).  If these
    // were ones the two cases would be indistinguishable and the distinction would not be load-bearing.
    EXPECT_NE(dD[0], dcmplx(1.0));
}

// A lambda as a real-space field, so a fit basis can be asked to project it (GPW_UT's own copy of
// PlaneWaveDFTUT's FieldFn -- one struct, not worth a shared header).
namespace {
struct CellField : public ScalarFunction<double>
{
    std::function<double(const rvec3_t&)> f;
    explicit CellField(std::function<double(const rvec3_t&)> g) : f(std::move(g)) {}
    virtual double  operator()(const rvec3_t& r) const override {return f(r);}
};
} //anon

// THE LOAD-BEARING CLAIM OF "ONE FIT-BASIS INTERFACE" (user, 2026-08-22; landed 2026-08-23): a delta fit
// basis is a family of FUNCTIONS, so it answers the SAME two integrals a Gaussian auxiliary basis answers,
// per FUNCTION and never per point --
//
//     Overlap(f)  = <f_a|f>     the projection (the fit RHS)
//     Integrals() = <f_a|1>     each function's own integral
//
// -- and the two REPRESENTATIONS a periodic run can pick between must agree about what they mean.  The
// invariant that ties all three of Overlap / OverlapDiagonal / Integrals together, and the one the XC
// energy actually rides, is
//
//     integral f d3r  ==  c . <f_a|1>,   c = OrthogonalFit(f) = <f_a|f> / <f_a|f_a>
//
// i.e. "integrate the fit of f".  It is representation-INDEPENDENT by construction, so pinning it on both
// catches a normalisation slip on either (the plane-wave side carries a 1/sqrt(Omega) in its functions,
// which is exactly the kind of factor that used to hide inside a fitter).
TEST(GPW, FitProjectionAndIntegralsPerRepresentation)
{
    const double a=6.0;
    UnitCell cell(a);
    cell.AddAtom(14,{0.5,0.5,0.5});
    std::shared_ptr<const Real_BS> molCell = MakeBasis(cell);
    GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), molCell, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut=*/30.0);
    qcMesh::MeshParams mp;
    const double Omega=cell.GetCellVolume();

    // Two fields with an EXACTLY known cell integral, both band-limited so a raster quadrature is exact:
    // the constant (which isolates the normalisation) and one that adds a zero-mean lattice harmonic
    // (which proves nothing is silently dropping the non-constant content).
    const double twoPi=2.0*M_PI;
    CellField one ([ ](const rvec3_t&  ){return 2.0;});
    CellField wave([&](const rvec3_t& r){return 2.0 + std::cos(twoPi*r.x/a)*std::sin(twoPi*r.y/a);});

    // (1) DELTA: <delta_g|f> = w_g f(r_g) and <delta_g|1> = w_g, both one entry per FUNCTION.
    BasisSet::FitQuadrature q=MakeMeshMaker(cell)->Make(mp, qcMesh::NoSymmetry());   // a bare block: no imposition, the plain mesh
    BasisSet::DeltaFit_IBS<dcmplx> dfit(std::make_shared<::qchem::BasisSet::BasisCache>(), q, Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0)));
    ASSERT_EQ(dfit.GetNumFunctions(), q.GetMesh()->size()) << "one delta function per mesh point";
    const vec_t<dcmplx> pD=dfit.Overlap(wave), iD=dfit.Charge();
    ASSERT_EQ(pD.size(), dfit.GetNumFunctions());
    ASSERT_EQ(iD.size(), dfit.GetNumFunctions());
    for (size_t g=0; g<iD.size(); g++)
    {
        const double w=q.GetMesh()->Weights()[g];
        EXPECT_EQ(iD[g], dcmplx(w))                                  << "<delta_g|1> = w_g";
        EXPECT_EQ(pD[g], dcmplx(w*wave(q.GetMesh()->Points()[g])))        << "<delta_g|f> = w_g f(r_g)";
    }
    // ...and the fit divides that back out EXACTLY at the printed precision -- the property that lets the
    // pointwise-nonlinear functional be applied straight to the coefficients.
    const rvec_t cD=Fitting::OrthogonalFit(dfit, wave);
    for (size_t g=0; g<cD.size(); g++)
        EXPECT_NEAR(cD[g], wave(q.GetMesh()->Points()[g]), 1e-13) << "c_g = w_g f_g / w_g = f(r_g)";

    // (2) PLANE WAVE: <e^{iG r}/sqrt(Omega)|1> = sqrt(Omega) delta_{G,0} -- a cell integral kills every
    // wave but the constant one.
    // R1.0: the diagonal is the FIT_SF_Ortho face's, reached by the admission a factory makes (RequireDiagonalMetric).
    const auto pwFit=BasisSet::RequireDiagonalMetric(std::shared_ptr<const BasisSet::cFIT_SF_ABS>(gpw.CreateVxcFitBasisSet(&cell, {.raster={.cover=mp.relCutoff}})), "the test");
    const vec_t<dcmplx> iPW=pwFit->Charge();
    ASSERT_EQ(iPW.size(), pwFit->GetNumFunctions());
    size_t nNonZero=0;
    for (size_t g=0; g<iPW.size(); g++) if (std::abs(iPW[g])>1e-12) { nNonZero++; EXPECT_NEAR(std::real(iPW[g]), std::sqrt(Omega), 1e-9); }
    EXPECT_EQ(nNonZero, size_t(1)) << "exactly one plane wave (G=0) survives a cell integral";

    // (3) THE UNIFICATION: integral f == c . <f_a|1> on BOTH, for both fields.  Delta is a trapezoidal rule
    // on a uniform periodic mesh (spectrally exact here); plane wave is exact by band limitation.
    for (const auto& [name, f, exact] : {std::tuple<const char*, const CellField*, double>{"constant", &one,  2.0*Omega},
                                         std::tuple<const char*, const CellField*, double>{"harmonic", &wave, 2.0*Omega}})
    {
        auto integrateFit=[&](const BasisSet::cFIT_SF_Ortho& b)
        {
            const rvec_t  c=Fitting::OrthogonalFit(b, *f);
            const vec_t<dcmplx> I=b.Charge();
            double s=0.0;
            for (size_t k=0; k<c.size(); k++) s+=std::real(I[k])*c[k];
            return s;
        };
        EXPECT_NEAR(integrateFit(dfit),  exact, 1e-8*Omega) << "delta: "      << name;
        EXPECT_NEAR(integrateFit(*pwFit), exact, 1e-8*Omega) << "plane wave: " << name;
    }
}

TEST(GPW, DiffuseDPairVlongOracle)   // RE-ENABLED 2026-09-15 (TE phase 5): seconds, not minutes, since the 2026-08 box-walk work
{
    const double a=8.40;
    Matrix3D<double> Amat(a, a/2, a/2,  a/2, a, a/2,  a/2, a/2, a);   // the MnO rhombohedral cell
    UnitCell cell(Amat);
    cell.AddAtom(25, {0.5,0.5,0.5});                                  // ONE Mn q7, off-corner
    auto* cbs=new BasisSet::Gaussian::PG_Cart::BasisSet(MakeMnD_Engine());
    cbs->Insert(new BasisSet::Gaussian::PG_Cart::Orbital_IBS(cbs->BlockCache(), MakeMnD_Engine(), rvec_t{0.18,0.38,24.0}, 2, &cell));
    std::shared_ptr<const Real_BS> mol(cbs);
    GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut*/48.0);
    const auto& ev=gpw;
    const auto gth=Pseudopotential::GetGTH("Mn","LDA",7);

    const chmat_t Vl=ev.MakeLocalPPLong (&cell, gth.local, *ev.RasterLadder());           // PRODUCTION (custom G-ball route)
    const chmat_t Vs=ev.MakeLocalPPShort(&cell, gth.local);           // must be ~0 (c=[] -- pure erf)
    double snorm=0.0; for (size_t i=0;i<Vs.rows();i++) for (size_t j=0;j<Vs.columns();j++) snorm+=std::norm(Vs(i,j));
    EXPECT_LT(std::sqrt(snorm), 1e-10) << "Mn q7 has no short-range C terms; V_short must vanish";

    // ---- the oracle ---------------------------------------------------------------------------------
    const Real_OIBS* obs=nullptr;
    for (auto b : const_cast<Real_BS&>(*mol).Iterate<Real_OIBS>()) { obs=b; break; }
    ASSERT_TRUE(obs);
    const size_t n=obs->GetNumFunctions();
    ASSERT_EQ(Vl.rows(), n);
    const double Z=7.0, rloc=0.64;                                    // GTH Mn q7 local: pure erf-Coulomb
    const rvec3_t tau(a,a,a);                                         // A*(1/2,1/2,1/2)
    const double Omega=cell.GetCellVolume();

    const int N=40;                                                   // raster (integrand bandwidth ~17 << Nyquist)
    const double w=Omega/double(N*N*N);
    const int GM=11;                                                  // |G|<=11: e^{-G^2 rloc^2/2}/G^2 < 2e-11
    // Precompute the G list for the analytic reciprocal cell B=(4 pi/a)(I - J/4).
    struct GRec { rvec3_t G; double f; };
    std::vector<GRec> gs;
    const double bfac=4.0*M_PI/a;
    for (int m1=-14;m1<=14;m1++) for (int m2=-14;m2<=14;m2++) for (int m3=-14;m3<=14;m3++)
    {
        if (!m1 && !m2 && !m3) continue;                              // Delta-G=0 DROPPED (production convention)
        const double s=(m1+m2+m3)*0.25;
        const rvec3_t G(bfac*(m1-s), bfac*(m2-s), bfac*(m3-s));
        const double g2=G*G;
        if (g2>GM*GM) continue;
        gs.push_back({G, -4.0*M_PI*Z*std::exp(-0.5*g2*rloc*rloc)/g2/Omega});
    }
    // Bloch image set: the diffuse 0.18 tail (1e-12 at r~12.4, poly margin -> 13.5) -- enumerate by
    // RADIUS, not index box: this oblique cell's index-space neighbourhoods are heavily sheared (the
    // production seam's 381-cell lesson), so a +-2 index box truncates direction-dependently (measured:
    // the p(0.18) diagonals came out 0.79/0.79/0.89 where symmetry demands equality).
    const double reach=13.5, cellDiag=2.0*std::sqrt(3.0)*a;
    std::vector<rvec3_t> images;
    for (int i=-6;i<=6;i++) for (int j=-6;j<=6;j++) for (int k=-6;k<=6;k++)
    {
        const rvec3_t R=cell.ToCartesian(rvec3_t(i,j,k));
        if (norm(R)<=reach+cellDiag) images.push_back(R);
    }
    rmat_t h(n,n,0.0);
    rvec_t sdiag(n); sdiag=0.0;                                       // SELF-CHECK: V==1 -> the Bloch overlap
    rvec_t chi(n);
    for (int i=0;i<N;i++) for (int j=0;j<N;j++) for (int k=0;k<N;k++)
    {
        const rvec3_t r=cell.ToCartesian(rvec3_t(double(i)/N, double(j)/N, double(k)/N));
        chi=0.0;                                                      // Bloch chi_i(r) = sum_R chi_i(r-R)
        for (const auto& R : images)
            if (norm(r-R-tau)<=reach) chi+=(*obs)(r-R);               // only images whose centre can reach r
        double V=0.0;                                                 // V_long(r): the explicit G-sum
        const rvec3_t d=r-tau;
        for (const auto& g : gs) V+=g.f*std::cos(g.G*d);
        for (size_t p=0;p<n;p++)
        {
            sdiag[p]+=w*chi[p]*chi[p];
            for (size_t q=p;q<n;q++) h(p,q)+=w*chi[p]*chi[q]*V;
        }
    }
    // Quadrature/Bloch SELF-CHECK against the analytic Bloch overlap (LatticeSum1E, Gamma phases).
    const auto* lat1e=dynamic_cast<const BasisSet::Gaussian::LatticeSum1E*>(obs);
    ASSERT_TRUE(lat1e);
    const chmat_t Sb=lat1e->MakeOverlap([](const ivec3_t&){return dcmplx(1.0);}, cell);
    const auto Sobs=obs->MakeOverlap(), Tobs=obs->MakeKinetic();   // built once (the block's Make is uncached, Q1)
    for (size_t p=0;p<n;p++)
    {
        const double a2l3=std::real(dcmplx(Tobs(p,p)))/std::real(dcmplx(Sobs(p,p)));
        if (a2l3>5.0) continue;                                       // tight fns: below this raster, skip
        EXPECT_NEAR(sdiag[p]/std::real(Sb(p,p)), 1.0, 1e-6)
            << "oracle quadrature broken for fn "<<p<<" (alpha(2l+3)="<<a2l3
            << "): quad="<<sdiag[p]<<" analytic="<<std::real(Sb(p,p))
            << " ratio="<<sdiag[p]/std::real(Sb(p,p));
    }

    // ---- compare, worst offender per exponent class --------------------------------------------------
    // Classify functions by the kinetic/overlap diagonal ratio ~ alpha (2l+3) (no exponent crosses the face).
    const auto& S=obs->MakeOverlap(); const auto& T=obs->MakeKinetic();
    double worstAll=0.0; size_t wi=0, wj=0;
    for (size_t p=0;p<n;p++)
        for (size_t q=p;q<n;q++)
        {
            // the oracle raster resolves only the DIFFUSE functions -- skip pairs with a tight partner
            const double ap=std::real(T(p,p))/std::real(S(p,p)), aq=std::real(T(q,q))/std::real(S(q,q));
            if (ap>5.0 || aq>5.0) continue;
            const double prod=std::real(Vl(p,q)), orac=h(p,q);
            const double scale=std::max(1e-6, std::fabs(orac));
            const double rel=std::fabs(prod-orac)/scale;
            if (rel>worstAll && std::fabs(orac)>1e-8) { worstAll=rel; wi=p; wj=q; }
        }
    std::cout << "[Vlong oracle] n="<<n<<"  worst rel="<<worstAll<<" at ("<<wi<<","<<wj<<")"
              << "  prod="<<std::real(Vl(wi,wj))<<" oracle="<<h(wi,wj)
              << "  [alpha(2l+3)] i="<<std::real(T(wi,wi))/std::real(S(wi,wi))
              << " j="<<std::real(T(wj,wj))/std::real(S(wj,wj))<<std::endl;
    for (size_t p=0;p<n;p++)                                          // the full diagonal, the readable map
    {
        const double al=std::real(T(p,p))/std::real(S(p,p));
        std::cout << "  fn "<<p<<"  alpha(2l+3)="<<al
                  << "  Vl(prod)="<<std::real(Vl(p,p))<<"  Vl(oracle)="<<h(p,p)
                  << "  rel="<<std::fabs(std::real(Vl(p,p))-h(p,p))/std::max(1e-6,std::fabs(h(p,p)))<<std::endl;
    }
    EXPECT_LT(worstAll, 1e-2) << "V_long integrate-back disagrees with the independent oracle";
}

// The SHARP-FIELD companion (the 55B condition the Mn-only gate cannot see): the O q6 local field is
// 7x SHARPER (rloc 0.2476 -> beta=8.15 vs Mn's 1.22), and the per-level G-RESTRICTION of that field is
// COMMON to both probe-56 paths (ball and sweep both integrate level-restricted fields), so probe 56
// never exonerated it.  Same oracle; the diffuse-pair elements converge with the field ball |G|<=12
// because the PAIR FT e^{-G^2/4p} (p<=0.76) kills everything beyond (the sharp field's high-G content
// couples only to tight pairs, which the raster oracle excludes anyway).
// VERDICT (2026-08-14): GREEN at 1.8e-5 once the field is wired right -- the original RED (6.6x at a
// diffuse s x d) was THIS GATE's own species mismatch (see the loc construction below), not production:
// both V_long paths agree with the oracle under the true multi-species field, so the per-level
// restriction machinery is EXONERATED at unit tier and the arm-2 collapse cause lies elsewhere.
TEST(GPW, DiffuseDVlongSharpFieldOracle)   // RE-ENABLED 2026-09-15 (TE phase 5): seconds, not minutes, since the 2026-08 box-walk work
{
    const double a=8.40;
    Matrix3D<double> Amat(a, a/2, a/2,  a/2, a, a/2,  a/2, a/2, a);
    UnitCell cell(Amat);
    cell.AddAtom(25, {0.5,0.5,0.5});
    cell.AddAtom( 8, {0.25,0.25,0.25});
    auto* cbs=new BasisSet::Gaussian::PG_Cart::BasisSet(MakeMnD_Engine());
    cbs->Insert(new BasisSet::Gaussian::PG_Cart::Orbital_IBS(cbs->BlockCache(), MakeMnD_Engine(), rvec_t{0.18,0.38,24.0}, 2, &cell));
    std::shared_ptr<const Real_BS> mol(cbs);
    GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut*/48.0);
    const auto& ev=gpw;
    // The MULTI-SPECIES router, as production wires it (Hamiltonians.C BuildMultiSpeciesLocal).  Passing
    // gthMn.local alone here was the 2026-08-13 gate's own defect: HGH_LocalPotential ignores Z, so the
    // O atom got the Mn q7 field (Zion 7, rloc 0.64) while the oracle integrated the true O q6 well --
    // and Mn q7's empty C list made beta=0, so the custom-ball path under test was never even entered.
    const auto gthMn=Pseudopotential::GetGTH("Mn","LDA",7);
    const auto gthO =Pseudopotential::GetGTH("O","LDA",6);
    Pseudopotential::MultiSpecies_LocalPotential loc;
    loc.Add(25, std::make_shared<const Pseudopotential::HGH_LocalPotential>(gthMn.local));
    loc.Add( 8, std::make_shared<const Pseudopotential::HGH_LocalPotential>(gthO.local));

    const chmat_t Vl=ev.MakeLocalPPLong(&cell, loc, *ev.RasterLadder());                  // field sums over BOTH atoms of cl

    const Real_OIBS* obs=nullptr;
    for (auto b : const_cast<Real_BS&>(*mol).Iterate<Real_OIBS>()) { obs=b; break; }
    ASSERT_TRUE(obs);
    const size_t n=obs->GetNumFunctions();
    ASSERT_EQ(Vl.rows(), n);
    const double Omega=cell.GetCellVolume();
    struct Src { rvec3_t tau; double Z, rloc; };
    const Src srcs[2] = { {cell.ToCartesian(rvec3_t(0.5,0.5,0.5)),  7.0, 0.64},
                          {cell.ToCartesian(rvec3_t(0.25,0.25,0.25)), 6.0, 0.24762086} };

    const int N=40;
    const double w=Omega/double(N*N*N);
    const int GM=12;
    struct GRec { rvec3_t G; double fc[2], fs[2]; };                  // per-species cos/sin weights
    std::vector<GRec> gs;
    const double bfac=4.0*M_PI/a;
    for (int m1=-16;m1<=16;m1++) for (int m2=-16;m2<=16;m2++) for (int m3=-16;m3<=16;m3++)
    {
        if (!m1 && !m2 && !m3) continue;
        const double s=(m1+m2+m3)*0.25;
        const rvec3_t G(bfac*(m1-s), bfac*(m2-s), bfac*(m3-s));
        const double g2=G*G;
        if (g2>GM*GM) continue;
        GRec rec; rec.G=G;
        for (int aI=0;aI<2;aI++)
        {
            const double f=-4.0*M_PI*srcs[aI].Z*std::exp(-0.5*g2*srcs[aI].rloc*srcs[aI].rloc)/g2/Omega;
            const double ph=G*srcs[aI].tau;
            rec.fc[aI]=f*std::cos(ph); rec.fs[aI]=f*std::sin(ph);     // f e^{iG.(r-tau)} -> cos/sin split
        }
        gs.push_back(rec);
    }
    const double reach=13.5, cellDiag=2.0*std::sqrt(3.0)*a;
    std::vector<rvec3_t> images;
    for (int i=-6;i<=6;i++) for (int j=-6;j<=6;j++) for (int k=-6;k<=6;k++)
    {
        const rvec3_t R=cell.ToCartesian(rvec3_t(i,j,k));
        if (norm(R)<=reach+cellDiag) images.push_back(R);
    }
    const rvec3_t tauMn=srcs[0].tau;
    rmat_t h(n,n,0.0);
    rvec_t chi(n);
    for (int i=0;i<N;i++) for (int j=0;j<N;j++) for (int k=0;k<N;k++)
    {
        const rvec3_t r=cell.ToCartesian(rvec3_t(double(i)/N, double(j)/N, double(k)/N));
        chi=0.0;
        for (const auto& R : images)
            if (norm(r-R-tauMn)<=reach || norm(r-R-srcs[1].tau)<=reach)
                chi+=(*obs)(r-R);                                     // LMultiplets sit on BOTH atoms -- screen on both centres
        double V=0.0;
        for (const auto& g : gs)
        {
            const double pr=g.G*r, c=std::cos(pr), sN=std::sin(pr);
            V += g.fc[0]*c+g.fs[0]*sN + g.fc[1]*c+g.fs[1]*sN;
        }
        for (size_t p=0;p<n;p++)
            for (size_t q=p;q<n;q++) h(p,q)+=w*chi[p]*chi[q]*V;
    }
    const auto& S=obs->MakeOverlap(); const auto& T=obs->MakeKinetic();
    double worst=0.0; size_t wi=0, wj=0;
    for (size_t p=0;p<n;p++)
        for (size_t q=p;q<n;q++)
        {
            const double ap=std::real(T(p,p))/std::real(S(p,p)), aq=std::real(T(q,q))/std::real(S(q,q));
            if (ap>5.0 || aq>5.0) continue;                           // raster-resolvable pairs only
            const double prod=std::real(Vl(p,q)), orac=h(p,q);
            const double rel=std::fabs(prod-orac)/std::max(1e-6,std::fabs(orac));
            if (rel>worst && std::fabs(orac)>1e-8) { worst=rel; wi=p; wj=q; }
        }
    std::cout << "[Vlong sharp-field oracle] n="<<n<<"  worst diffuse-pair rel="<<worst
              << " at ("<<wi<<","<<wj<<")  prod="<<std::real(Vl(wi,wj))<<" oracle="<<h(wi,wj)
              << "  [alpha(2l+3)] i="<<std::real(T(wi,wi))/std::real(S(wi,wi))
              << " j="<<std::real(T(wj,wj))/std::real(S(wj,wj))<<std::endl;
    EXPECT_LT(worst, 1e-2) << "V_long integrate-back vs oracle with the SHARP O field: disagreement";
}

// ============ The SHORT-range local-PP oracle on a MIXED-species crystal (OpenWork §3 "MnO accuracy", 2026-10-23) ============
// The MnO hunt left a SHORT-range (kappa ~1.7/bohr), mixed-species, >=3-centre term as the suspect for the -144 mHa VA offset: every
// one-species / two-atom rung agrees with CP2K, the crystal does not.  Mn q7's local PP has NO C terms (V_short == 0, pinned below
// in the Mn-only gate), so the live 3-centre short term is O's Gaussian well between basis functions on OTHER atoms -- two Mn on one
// O.  The long-range local (DiffuseDVlongSharpFieldOracle) and the KB (DiffuseDKBOracle) already face an independent oracle on this
// cell; the short range did not (its only cross-check, LocalPPKappaSelfConverged, is Si-only at 1e-2).  This gate holds production
// MakeLocalPPShort (the analytic lattice-summed Overlap3C, minus the periodic cell mean v-bar*S) against a raster quadrature written
// from the GTH parameters as CP2K's GTH_POTENTIALS lists them, sharing nothing with production but the cell and the basis:
//     V_short^O(r) = exp(-x^2/2) [C1 + C2 x^2],  x = |r - tau_O - R| / rloc,   v-bar = (2 pi)^{3/2} rloc^3 (C1 + 3 C2) / Omega
// The raster is spectrally exact for the sharp well (aliasing e^{-(2 pi rloc / h)^2 / 2} ~ e^{-47} at N=64); diffuse pairs only, as
// in the long-range gate.  The per-pair-CLASS breakdown (both functions on Mn / mixed / both on O) is printed so a defect confined to
// the Mn-Mn-on-O class -- the one a dimer cannot exercise -- is visible as such.
TEST(GPW, DiffuseDVshortMixedSpeciesOracle)
{
    const double a=8.40;
    Matrix3D<double> Amat(a, a/2, a/2,  a/2, a, a/2,  a/2, a/2, a);
    UnitCell cell(Amat);
    cell.AddAtom(25, {0.0,0.0,0.0});
    cell.AddAtom(25, {0.5,0.5,0.5});
    cell.AddAtom( 8, {0.25,0.25,0.25});
    cell.AddAtom( 8, {0.75,0.75,0.75});
    auto* cbs=new BasisSet::Gaussian::PG_Cart::BasisSet(MakeMnD_Engine());
    cbs->Insert(new BasisSet::Gaussian::PG_Cart::Orbital_IBS(cbs->BlockCache(), MakeMnD_Engine(), rvec_t{0.18,0.38,1.2}, 1, &cell));   // s+p; LMultiplets on every atom
    std::shared_ptr<const Real_BS> mol(cbs);
    GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut*/48.0);
    const auto& ev=gpw;
    const auto gthMn=Pseudopotential::GetGTH("Mn","LDA",7);
    const auto gthO =Pseudopotential::GetGTH("O","LDA",6);
    Pseudopotential::MultiSpecies_LocalPotential loc;                 // as production wires it (Hamiltonians.C)
    loc.Add(25, std::make_shared<const Pseudopotential::HGH_LocalPotential>(gthMn.local));
    loc.Add( 8, std::make_shared<const Pseudopotential::HGH_LocalPotential>(gthO.local));
    const chmat_t Vs=ev.MakeLocalPPShort(&cell, loc);                 // production: ANALYTIC (closed-Gaussian face)

    const Real_OIBS* obs=nullptr;
    for (auto b : const_cast<Real_BS&>(*mol).Iterate<Real_OIBS>()) { obs=b; break; }
    ASSERT_TRUE(obs);
    const size_t n=obs->GetNumFunctions();
    ASSERT_EQ(Vs.rows(), n);
    const double Omega=cell.GetCellVolume();
    const double rloc=0.24762086, C1=-16.58031797, C2=2.39570092;     // O GTH-PADE-q6, CP2K data/GTH_POTENTIALS
    const rvec3_t tauO[2]={cell.ToCartesian(rvec3_t(0.25,0.25,0.25)), cell.ToCartesian(rvec3_t(0.75,0.75,0.75))};
    const double vbar=2.0*std::pow(2.0*M_PI,1.5)*rloc*rloc*rloc*(C1+3.0*C2)/Omega;   // two O, Mn contributes 0

    std::vector<rvec3_t> wellImages, orbImages;
    const double wellReach=8.0*rloc, orbReach=13.5, cellDiag=2.0*std::sqrt(3.0)*a;
    for (int i=-6;i<=6;i++) for (int j=-6;j<=6;j++) for (int k=-6;k<=6;k++)
    {
        const rvec3_t R=cell.ToCartesian(rvec3_t(i,j,k));
        if (norm(R)<=wellReach+cellDiag) wellImages.push_back(R);
        if (norm(R)<=orbReach+cellDiag)  orbImages.push_back(R);
    }
    // The atom each function sits on (LMultiplets are inserted on every atom of the cell, in atom order): read it off the orbital's own
    // value pattern -- the function peaks at its centre -- rather than assuming a layout.
    const rvec3_t centres[4]={cell.ToCartesian(rvec3_t(0,0,0)), cell.ToCartesian(rvec3_t(0.5,0.5,0.5)), tauO[0], tauO[1]};
    std::vector<int> onO(n,0);
    {
        for (size_t p=0;p<n;p++)
        {
            double best=-1; int bi=0;
            for (int c=0;c<4;c++)
            {
                const rvec3_t probe=centres[c]+rvec3_t(0.05,0.07,0.11);
                const double v=std::fabs((*obs)(probe)[p]);
                if (v>best) {best=v; bi=c;}
            }
            onO[p]= bi>=2;
        }
    }
    const int N=64;
    const double w=Omega/double(N*N*N);
    rmat_t h(n,n,0.0), sOr(n,n,0.0);
    rvec_t chi(n);
    double wellInt=0.0;
    for (int i=0;i<N;i++) for (int j=0;j<N;j++) for (int k=0;k<N;k++)
    {
        const rvec3_t r=cell.ToCartesian(rvec3_t(double(i)/N, double(j)/N, double(k)/N));
        double V=0.0;
        for (const auto& R : wellImages)
            for (const auto& t : tauO)
            {
                const rvec3_t d=r-t-R; const double x2=(d*d)/(rloc*rloc);
                if (x2<64.0) V+=std::exp(-0.5*x2)*(C1+C2*x2);
            }
        wellInt+=w*V;
        chi=0.0;
        for (const auto& R : orbImages) chi+=(*obs)(r-R);
        for (size_t p=0;p<n;p++)
            for (size_t q=p;q<n;q++) { h(p,q)+=w*chi[p]*chi[q]*V; sOr(p,q)+=w*chi[p]*chi[q]; }
    }
    // The ORACLE's own machinery against things production gets right: the Γ BLOCH overlap (production subtracts v-bar times THIS,
    // GPW_Evaluator::OverlapMatrix -- not the home functions' molecular overlap, which was this gate's first defect) and the well's
    // cell integral.
    const chmat_t Sb=ev.OverlapMatrix();
    double ws=0.0;
    for (size_t p=0;p<n;p++) for (size_t q=p;q<n;q++) ws=qchem::NanMax(ws, std::fabs(sOr(p,q)-std::real(dcmplx(Sb(p,q)))));
    std::cout << "[Vshort oracle self-check] max|S_raster - S_Bloch| = "<<ws<<"   cell integral of V_short "<<wellInt
              <<" vs vbar*Omega "<<vbar*Omega<<std::endl;
    EXPECT_LT(ws, 1e-6) << "the oracle's Bloch sums / raster disagree with production's Bloch overlap";
    double worst[3]={0,0,0};
    for (size_t p=0;p<n;p++)
        for (size_t q=p;q<n;q++)
        {
            const double orac=h(p,q)-vbar*sOr(p,q), prod=std::real(dcmplx(Vs(p,q)));
            const double rel=std::fabs(prod-orac)/std::max(1e-6,std::fabs(orac));
            if (std::fabs(orac)<1e-7) continue;
            const int cls=onO[p]+onO[q];                               // 0: Mn-Mn (on an O well), 1: Mn-O, 2: O-O
            worst[cls]=std::max(worst[cls], rel);
        }
    for (size_t p=0;p<n;p+=4)
        std::cout << "  fn "<<p<<(onO[p]?" (O) ":" (Mn)")<<" prod="<<std::real(dcmplx(Vs(p,p)))<<"  oracle="<<h(p,p)-vbar*sOr(p,p)<<std::endl;
    std::cout << "[Vshort mixed-species oracle] n="<<n<<"  worst rel by pair class: Mn-Mn "<<worst[0]
              <<"  Mn-O "<<worst[1]<<"  O-O "<<worst[2]<<"  (v-bar="<<vbar<<")"<<std::endl;
    EXPECT_LT(worst[0], 1e-4) << "V_short: two Mn functions on an O well (the 3-centre class a dimer cannot see)";
    EXPECT_LT(worst[1], 1e-4) << "V_short: Mn-O pairs";
    EXPECT_LT(worst[2], 1e-4) << "V_short: O-O pairs";
}

// TRANSLATION INVARIANCE of the short-range local PP (an exact symmetry, NO oracle needed; found 2026-10-23 by the oracle gate above:
// the two Mn of MnO AFM-II -- related by an FCC lattice translation that maps O onto O -- got DIFFERENT diagonal elements, 0.0175 vs
// 0.0161 for the same s function).  A rigid shift of every atom by the same vector maps each basis function to its image, so the
// matrix in the shifted cell must equal the original element by element, and the two equivalent Mn must agree.
TEST(GPW, VshortIsTranslationInvariant)
{
    const double a=8.40;
    Matrix3D<double> Amat(a, a/2, a/2,  a/2, a, a/2,  a/2, a/2, a);
    const auto gthMn=Pseudopotential::GetGTH("Mn","LDA",7);
    const auto gthO =Pseudopotential::GetGTH("O","LDA",6);
    Pseudopotential::MultiSpecies_LocalPotential loc;
    loc.Add(25, std::make_shared<const Pseudopotential::HGH_LocalPotential>(gthMn.local));
    loc.Add( 8, std::make_shared<const Pseudopotential::HGH_LocalPotential>(gthO.local));
    auto build=[&](const rvec3_t& shift, chmat_t& V)
    {
        UnitCell cell(Amat);
        const rvec3_t f[4]={{0.0,0.0,0.0},{0.5,0.5,0.5},{0.25,0.25,0.25},{0.75,0.75,0.75}};
        const int Z[4]={25,25,8,8};
        for (int i=0;i<4;i++) cell.AddAtom(Z[i], f[i]+shift);
        auto* cbs=new BasisSet::Gaussian::PG_Cart::BasisSet(MakeMnD_Engine());
        cbs->Insert(new BasisSet::Gaussian::PG_Cart::Orbital_IBS(cbs->BlockCache(), MakeMnD_Engine(), rvec_t{0.18,0.38,1.2}, 1, &cell));
        std::shared_ptr<const Real_BS> mol(cbs);
        GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut*/48.0);
        const auto& ev=gpw;
        V=ev.MakeLocalPPShort(&cell, loc);
    };
    chmat_t V0, V1;
    build(rvec3_t(0,0,0), V0);
    build(rvec3_t(0.11,0.07,0.13), V1);
    const size_t n=V0.rows(), per=n/4;                                 // functions are laid out atom by atom
    ASSERT_EQ(n%4, 0u);
    double maxShift=0.0, maxMnPair=0.0, scale=0.0;
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++)
    {
        maxShift=qchem::NanMax(maxShift, std::abs(dcmplx(V0(i,j))-dcmplx(V1(i,j))));
        scale=qchem::NanMax(scale, std::abs(dcmplx(V0(i,j))));
    }
    for (size_t p=0;p<per;p++) for (size_t q=0;q<per;q++)
        maxMnPair=qchem::NanMax(maxMnPair, std::abs(dcmplx(V0(p,q))-dcmplx(V0(per+p,per+q))));   // the Mn1 block vs the Mn2 block
    std::cout << "[Vshort translation] max|V(shifted)-V| = "<<maxShift<<"  max|V(Mn1 block)-V(Mn2 block)| = "<<maxMnPair
              <<"  (max|V| = "<<scale<<")"<<std::endl;
    EXPECT_LT(maxShift,  1e-8) << "V_short changes under a rigid translation of the crystal";
    EXPECT_LT(maxMnPair, 1e-8) << "V_short differs between two translation-equivalent Mn";
}

// THE GENERAL FORM of VshortIsTranslationInvariant (pin 29): EVERY one-electron lattice-sum matrix must be EQUIVARIANT under a
// translation that permutes the atoms.  In MnO AFM-II, (a,a,a) maps Mn1<->Mn2 and O1<->O2 (an FCC vector of the rocksalt, NOT a
// lattice vector of the 2-f.u. cell), so M(Pi,Pj) == M(i,j) for S, T, V_long, V_short and the KB.  No oracle: a site-dependent
// image list (the BuildOpTerms defect) breaks it at once, on s+p+d functions.
TEST(GPW, LatticeSumsAreTranslationEquivariant)
{
    const double a=8.40;
    Matrix3D<double> Amat(a, a/2, a/2,  a/2, a, a/2,  a/2, a/2, a);
    UnitCell cell(Amat);
    cell.AddAtom(25, {0.0,0.0,0.0});
    cell.AddAtom(25, {0.5,0.5,0.5});
    cell.AddAtom( 8, {0.25,0.25,0.25});
    cell.AddAtom( 8, {0.75,0.75,0.75});
    auto* cbs=new BasisSet::Gaussian::PG_Cart::BasisSet(MakeMnD_Engine());
    cbs->Insert(new BasisSet::Gaussian::PG_Cart::Orbital_IBS(cbs->BlockCache(), MakeMnD_Engine(), rvec_t{0.18,0.6,3.0}, 2, &cell));   // s+p+d on every atom
    std::shared_ptr<const Real_BS> mol(cbs);
    GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut*/48.0);
    const auto& ev=gpw;
    const auto gthMn=Pseudopotential::GetGTH("Mn","LDA",7);
    const auto gthO =Pseudopotential::GetGTH("O","LDA",6);
    Pseudopotential::MultiSpecies_LocalPotential loc;
    loc.Add(25, std::make_shared<const Pseudopotential::HGH_LocalPotential>(gthMn.local));
    loc.Add( 8, std::make_shared<const Pseudopotential::HGH_LocalPotential>(gthO.local));
    Pseudopotential::MultiSpecies_SeparablePotential sep;
    sep.Add(25, std::make_shared<const Pseudopotential::HGH_SeparablePotential>(gthMn.nonlocal));
    sep.Add( 8, std::make_shared<const Pseudopotential::HGH_SeparablePotential>(gthO.nonlocal));
    const size_t n=ev.OverlapMatrix().rows(), per=n/4;
    ASSERT_EQ(n%4, 0u);
    auto P=[per](size_t i)->size_t { const size_t at=i/per, k=i%per; const size_t pa[4]={1,0,3,2}; return pa[at]*per+k; };
    auto worst=[&](const chmat_t& M)
    {
        double w=0.0, sc=0.0;
        for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++)
        {
            w =qchem::NanMax(w,  std::abs(dcmplx(M(P(i),P(j)))-dcmplx(M(i,j))));
            sc=qchem::NanMax(sc, std::abs(dcmplx(M(i,j))));
        }
        return std::make_pair(w, sc);
    };
    const std::pair<const char*, chmat_t> mats[5]={ {"S",       ev.OverlapMatrix()},
                                                   {"T",       ev.KineticMatrix()},
                                                   {"V_long",  ev.MakeLocalPPLong(&cell, loc, *ev.RasterLadder())},
                                                   {"V_short", ev.MakeLocalPPShort(&cell, loc)},
                                                   {"KB",      ev.MakeSeparablePP(&cell, sep)} };
    for (const auto& [name, M] : mats)
    {
        const auto [w, sc]=worst(M);
        std::cout << "[translation equivariance] "<<name<<": max|M(Pi,Pj)-M(i,j)| = "<<w<<"  (max|M| = "<<sc<<")"<<std::endl;
        // V_long is COLLOCATED on a raster, and a half-cell translation need not map the raster onto itself: grid class, 1e-6 relative
        // (measured 8.7e-7 absolute on max|M| 8.6, 2026-10-23); the analytic sums are exact to roundoff.
        const double tol = std::string(name)=="V_long" ? 1e-6 : 1e-8;
        EXPECT_LT(w, tol*std::max(1.0,sc)) << name << " is not equivariant under the Mn1<->Mn2, O1<->O2 translation";
    }
}

// ============ The KB NONLOCAL oracle gate (doc/SphericalLatticePlan.md, 2026-08-15) ============
// The VA exact-span matrix left the KB assembly as the PRIME SUSPECT for the ~37 mHa configuration-
// selective qchem-vs-CP2K bias (Δ_NL(AFM−FM) = −1.31 Ha on the VA span while CP2K's total Δ is
// +1.5 mHa; the d-selective FM-spectra bias; the I0 channel split) — but it has NEVER faced an
// independent oracle on a crystal (the V_long lesson: the LAST "certain" defect dissolved under an
// honest oracle).  This gate holds the ANALYTIC production path — b_i = Σ_R phase <χ_i|βY_lm at
// τ−R> via BetaGaussian → Cartesian polynomial → the molecular lattice-sum seam — against a
// from-scratch raster quadrature that shares NOTHING with it but the diagonalised (l, D, BetaR)
// parameter layer (validated separately by the Mn-atom oracle):
//     b_i^oracle = (Ω/N³) Σ_r χ_i^Bloch(r) · Σ_R β_p(|r−τ_a−R|) Y_lm(r−τ_a−R)
// with χ the explicitly image-summed Bloch functions (the V_long oracle's machinery) and Y_lm an
// INDEPENDENT copy of the standard orthonormal real harmonics (only Σ_m |Y⟩⟨Y| enters, so any
// orthonormal set is equivalent).  Compared PER CHANNEL l on the m-summed matrices
// V^l = Σ_{a,p∈l,m} D_p b b† vs production MakeSeparablePPByL — the per-channel MEDIAN ratio is
// printed beside the worst element so a constant scale (convention drift) is distinguishable from
// element scatter (assembly defect).  Same Mn+O cell + diffuse-d basis as the sharp-field gate;
// MULTI-SPECIES router from day one (the 2026-08-14 lesson).  DISABLED: ~10 min hand gate.
TEST(GPW, DiffuseDKBOracle)   // RE-ENABLED 2026-09-15 (TE phase 5): seconds, not minutes, since the 2026-08 box-walk work
{
    const double a=8.40;
    Matrix3D<double> Amat(a, a/2, a/2,  a/2, a, a/2,  a/2, a/2, a);
    UnitCell cell(Amat);
    cell.AddAtom(25, {0.5,0.5,0.5});
    cell.AddAtom( 8, {0.25,0.25,0.25});
    auto* cbs=new BasisSet::Gaussian::PG_Cart::BasisSet(MakeMnD_Engine());
    cbs->Insert(new BasisSet::Gaussian::PG_Cart::Orbital_IBS(cbs->BlockCache(), MakeMnD_Engine(), rvec_t{0.18,0.38,24.0}, 2, &cell));
    std::shared_ptr<const Real_BS> mol(cbs);
    GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut*/48.0);
    const auto& ev=gpw;
    const auto gthMn=Pseudopotential::GetGTH("Mn","LDA",7);
    const auto gthO =Pseudopotential::GetGTH("O","LDA",6);
    Pseudopotential::MultiSpecies_SeparablePotential sep;
    sep.Add(25, std::make_shared<const Pseudopotential::HGH_SeparablePotential>(gthMn.nonlocal));
    sep.Add( 8, std::make_shared<const Pseudopotential::HGH_SeparablePotential>(gthO.nonlocal));

    const auto VbyL = ev.MakeSeparablePPByL(&cell, sep);              // PRODUCTION (analytic path)

    const Real_OIBS* obs=nullptr;
    for (auto b : const_cast<Real_BS&>(*mol).Iterate<Real_OIBS>()) { obs=b; break; }
    ASSERT_TRUE(obs);
    const size_t n=obs->GetNumFunctions();
    const double Omega=cell.GetCellVolume();

    // Independent orthonormal real harmonics (standard tesseral set, l<=2 -- GTH q7/q6 use l=0..2).
    auto Y=[](int l, int m, const rvec3_t& u)->double
    {
        const double pi=M_PI;
        switch (l)
        {
        case 0: return 0.5/std::sqrt(pi);
        case 1: switch (m) { case -1: return std::sqrt(0.75/pi)*u.y;
                             case  0: return std::sqrt(0.75/pi)*u.z;
                             default: return std::sqrt(0.75/pi)*u.x; }
        case 2: switch (m) { case -2: return std::sqrt(15.0/(4*pi))*u.x*u.y;
                             case -1: return std::sqrt(15.0/(4*pi))*u.y*u.z;
                             case  0: return std::sqrt( 5.0/(16*pi))*(3*u.z*u.z-1.0);
                             case  1: return std::sqrt(15.0/(4*pi))*u.x*u.z;
                             default: return std::sqrt(15.0/(16*pi))*(u.x*u.x-u.y*u.y); }
        }
        return 0.0;
    };
    struct PSlot { int atomZ; rvec3_t tau; size_t p; int l, m; double D; };  // one (atom,projector,m)
    const rvec3_t taus[2]={ cell.ToCartesian(rvec3_t(0.5,0.5,0.5)), cell.ToCartesian(rvec3_t(0.25,0.25,0.25)) };
    const int     Zs  [2]={ 25, 8 };
    std::vector<PSlot> slots;
    for (int aI=0;aI<2;aI++)
        for (size_t p=0;p<sep.Count(Zs[aI]);p++)
        {
            const int l=sep.L(Zs[aI],p);
            ASSERT_LE(l,2) << "oracle Y table covers l<=2 only";
            for (int m=-l;m<=l;m++) slots.push_back({Zs[aI], taus[aI], p, l, m, sep.Weight(Zs[aI],p)});
        }
    // Bloch image sets: chi reach 13.5 (the diffuse 0.18 tail, as the V_long gates); projector reach 6
    // (beta ~ e^{-r^2/2 r_l^2}, r_l <= 0.65 -> e^{-42} at 6 au; generous).
    const double reachChi=13.5, reachB=6.0, cellDiag=2.0*std::sqrt(3.0)*a;
    std::vector<rvec3_t> imChi, imB;
    for (int i=-6;i<=6;i++) for (int j=-6;j<=6;j++) for (int k=-6;k<=6;k++)
    {
        const rvec3_t R=cell.ToCartesian(rvec3_t(i,j,k));
        if (norm(R)<=reachChi+cellDiag) imChi.push_back(R);
        if (norm(R)<=reachB  +cellDiag) imB.push_back(R);
    }
    const int N=64;                                                   // raster: resolves chi(0.18..0.38) x beta(alpha<=~10)
    const double w=Omega/double(N*N*N);
    std::vector<rvec_t> bs(slots.size());                             // b vectors, one per (atom,projector,m)
    for (auto& b : bs) { b=rvec_t(n); b=0.0; }
    rvec_t chi(n);
    for (int i=0;i<N;i++) for (int j=0;j<N;j++) for (int k=0;k<N;k++)
    {
        const rvec3_t r=cell.ToCartesian(rvec3_t(double(i)/N, double(j)/N, double(k)/N));
        chi=0.0;                                                      // Bloch chi(r): images near EITHER centre
        for (const auto& R : imChi)
            if (norm(r-R-taus[0])<=reachChi || norm(r-R-taus[1])<=reachChi) chi+=(*obs)(r-R);
        for (size_t s=0;s<slots.size();s++)
        {
            const PSlot& sl=slots[s];
            double g=0.0;                                             // Bloch projector field at r
            for (const auto& R : imB)
            {
                const rvec3_t d=r-R-sl.tau; const double rr=norm(d);
                if (rr>reachB) continue;
                if (rr<1e-12) { if (sl.l==0) g+=sep.RadialR(sl.atomZ,sl.p,0.0)*Y(0,0,rvec3_t(0,0,1)); continue; }
                g+=sep.RadialR(sl.atomZ,sl.p,rr)*Y(sl.l,sl.m, d/rr);
            }
            if (g!=0.0) for (size_t q=0;q<n;q++) bs[s][q]+=w*chi[q]*g;
        }
    }
    // Assemble the oracle per-channel matrices and compare.
    const auto& S=obs->MakeOverlap(); const auto& T=obs->MakeKinetic();
    for (const auto& [l, Vprod] : VbyL)
    {
        rmat_t Vo(n,n,0.0);
        for (size_t s=0;s<slots.size();s++)
            if (slots[s].l==l)
                for (size_t p=0;p<n;p++)
                    for (size_t q=p;q<n;q++) Vo(p,q)+=slots[s].D*bs[s][p]*bs[s][q];
        double vmax=0.0;
        for (size_t p=0;p<n;p++) for (size_t q=p;q<n;q++) vmax=qchem::NanMax(vmax,std::fabs(Vo(p,q)));
        double worst=0.0; size_t wi=0,wj=0; std::vector<double> ratios;
        for (size_t p=0;p<n;p++)
            for (size_t q=p;q<n;q++)
            {
                const double ap=std::real(T(p,p))/std::real(S(p,p)), aq=std::real(T(q,q))/std::real(S(q,q));
                if (ap>5.0 || aq>5.0) continue;                       // raster-resolvable pairs only
                const double pr=std::real(Vprod(p,q)), orc=Vo(p,q);
                if (std::fabs(orc)>1e-3*vmax) ratios.push_back(pr/orc);
                const double rel=std::fabs(pr-orc)/std::max(1e-6,std::fabs(orc));
                if (rel>worst && std::fabs(orc)>1e-3*vmax) { worst=rel; wi=p; wj=q; }
            }
        double med=0.0;
        if (!ratios.empty())
        {   std::sort(ratios.begin(), ratios.end()); med=ratios[ratios.size()/2]; }
        std::cout << "[KB oracle] l="<<l<<"  worst diffuse rel="<<worst<<" at ("<<wi<<","<<wj<<")"
                  << "  prod="<<std::real(Vprod(wi,wj))<<" oracle="<<Vo(wi,wj)
                  << "  median prod/oracle="<<med<<"  (1=convention match; constant!=1=scale drift)"<<std::endl;
        EXPECT_LT(worst, 1e-2) << "KB channel l="<<l<<": production disagrees with the from-scratch oracle";
    }
}

//=====================================================================================================
//  THE TRANSITION PAIR, B2 (doc/LinearResponsePlan.md §3d; R3 step 3).  The (k+q, k) siblings of the four
//  ground-state collocation closures on a GPW block, plus the δ basis's point pair.  Three claims:
//   (1) EXACT ADJOINTS at a NON-TRIM q (k = 1/3 -> k+q = 2/3 on a 3x1x1 mesh: the Bloch phases and the q plane
//       wave are genuinely complex -- a TRIM pair would have real Φ, feedback_complex_type_vs_value):
//         Hartree:  Σ conj(δD) h[V]      == Ω Σ_G conj(δρ(G+q)) V(G+q)     (δρ = V_H / 4π|G+q|^-2)
//         raw:      Σ conj(δD) h_raw[v]  == (Ω/N) Σ_r conj(u(r)) v(r)
//         δ basis:  Σ conj(δD) h_δ[v]    == Σ_a w_a conj(δρ_a) v_a
//   (2) q = 0 with a Hermitian D on ONE block REDUCES to the ground-state tensors (the R2 route's integrals):
//       the gathers to rounding (both unscreened); the collocations to the ground state's D-AWARE screen,
//       which B2 deliberately does not use (§3e: the response operator must be linear).
//   (3) a bra built over a DIFFERENT AO set is refused (finding 6).
//=====================================================================================================
namespace
{
mat_t<dcmplx> RandomComplex(size_t r, size_t c, unsigned seed)
{
    mat_t<dcmplx> M(r, c);
    unsigned s=seed;
    auto u=[&s]{ s=s*1664525u+1013904223u; return double(s)/4294967296.0-0.5; };
    for (size_t i=0;i<r;i++) for (size_t j=0;j<c;j++) M(i,j)=dcmplx(u(), u());
    return M;
}
dcmplx Pair(const mat_t<dcmplx>& A, const mat_t<dcmplx>& B)     // Σ conj(A_ij) B_ij
{
    dcmplx s=0.0;
    for (size_t i=0;i<A.rows();i++) for (size_t j=0;j<A.columns();j++) s+=std::conj(A(i,j))*B(i,j);
    return s;
}
} // namespace

TEST(GPW, TransitionPair_B2_ExactAdjointsAndQ0Reduction)
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14,{0,0,0});
    cell.AddAtom(14,{0.25,0.25,0.25});
    std::shared_ptr<const Real_BS> mol=MakeBasis(cell);
    const ivec3_t N(3,1,1);
    GpwTestBlock ket(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), N, ivec3_t(1,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut*/6.0);
    GpwTestBlock bra(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), N, ivec3_t(2,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut*/6.0);
    const rvec3_t q(1.0/3.0, 0.0, 0.0);
    qcMesh::MeshParams mp;
    std::unique_ptr<const BasisSet::cFIT_CD_ABS> cd(ket.CreateCDFitBasisSet(&cell, {}));
    std::unique_ptr<const BasisSet::cFIT_SF_ABS> sf(ket.CreateVxcFitBasisSet(&cell, {.raster={.cover=mp.relCutoff}}));
    const auto& grid=dynamic_cast<const BasisSet::PlaneWave::PW_Grid_Evaluator&>(*cd);   // tests may cheat
    const double Omega=grid.Volume();
    const size_t n=ket.GetNumFunctions();
    const mat_t<dcmplx> dD=RandomComplex(n, n, 7);

    // (1a) Hartree at G+q
    const ΔGq_Map VH=ket.TransitionRepulsion(*cd, bra, dD, q);
    ΔGq_Map V; V.q=q;
    {
        const mat_t<dcmplx> r=RandomComplex(grid.Gs().size(), 1, 11);
        size_t a=0;
        for (const ivec3_t& dm : grid.Gs()) V.c[dm]=r(a++,0);
    }
    const dcmplx lhsH=Pair(dD, ket.TransitionPotential(*cd, bra, V));
    dcmplx rhsH=0.0;
    for (const auto& [dm,v] : VH.c)
    {
        auto it=V.c.find(dm);
        if (it!=V.c.end()) rhsH+=std::conj(v/grid.Recip().CoulombKernel(dm, q))*it->second;
    }
    rhsH*=Omega;
    std::cout << "[B2] Hartree adjoint  lhs " << lhsH << "  rhs " << rhsH << "  rel " << std::abs(lhsH-rhsH)/std::abs(rhsH) << std::endl;
    EXPECT_LT(std::abs(lhsH-rhsH), 1e-11*std::abs(rhsH)) << "Hartree pair: forward/adjoint not exact at q != 0";
    EXPECT_GT(std::abs(VH.c.at(ivec3_t(0,0,0))), 0.0) << "G = 0 must be KEPT at q != 0";

    // (1b) the raw raster feed
    const cvec_t u=ket.TransitionOnGrid(*sf, bra, dD, q);
    const mat_t<dcmplx> vr=RandomComplex(u.size(), 1, 13);
    cvec_t v(u.size());
    for (size_t r=0;r<u.size();r++) v[r]=vr(r,0);
    const dcmplx lhsR=Pair(dD, ket.TransitionGridAdjoint(*sf, bra, v, q));
    dcmplx rhsR=0.0;
    for (size_t r=0;r<u.size();r++) rhsR+=std::conj(u[r])*v[r];
    rhsR*=Omega/double(u.size());
    std::cout << "[B2] raw adjoint      lhs " << lhsR << "  rhs " << rhsR << "  rel " << std::abs(lhsR-rhsR)/std::abs(rhsR) << std::endl;
    EXPECT_LT(std::abs(lhsR-rhsR), 1e-11*std::abs(rhsR)) << "raw pair: forward/adjoint not exact at q != 0";

    // (1c) the δ basis's point pair (on this cell's own XC quadrature)
    BasisSet::FitQuadrature fq=MakeMeshMaker(cell)->Make(mp, qcMesh::NoSymmetry());
    BasisSet::DeltaFit_IBS<dcmplx> dfit(std::make_shared<::qchem::BasisSet::BasisCache>(), fq, Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0)));
    const cvec_t d=dfit.TransitionForward(bra, ket, dD);
    const mat_t<dcmplx> vd=RandomComplex(d.size(), 1, 17);
    cvec_t vp(d.size());
    for (size_t a=0;a<d.size();a++) vp[a]=vd(a,0);
    const dcmplx lhsD=Pair(dD, dfit.TransitionAdjoint(bra, ket, vp));
    dcmplx rhsD=0.0;
    for (size_t a=0;a<d.size();a++) rhsD+=fq.GetMesh()->Weights()[a]*std::conj(d[a])*vp[a];
    std::cout << "[B2] delta adjoint    lhs " << lhsD << "  rhs " << rhsD << "  rel " << std::abs(lhsD-rhsD)/std::abs(rhsD) << std::endl;
    EXPECT_LT(std::abs(lhsD-rhsD), 1e-11*std::abs(rhsD)) << "δ pair: forward/adjoint not exact";

    // (2) q = 0, Hermitian D on ONE block: the ground-state tensors.
    chmat_t Dh(n);
    {
        const mat_t<dcmplx> r=RandomComplex(n, n, 19);
        for (size_t i=0;i<n;i++) {Dh(i,i)=r(i,i).real(); for (size_t j=i+1;j<n;j++) Dh(i,j)=r(i,j);}
    }
    const mat_t<dcmplx> Dm(Dh);
    const rvec3_t q0(0,0,0);
    auto maxRel=[](double d, double s){ return s>0 ? d/s : d; };
    {   // the Hartree collocation vs k(G)·(the overlap forward on the CD fit grid): Repulsion3C has no forward since V-ONE-OF-N 3c,
        // the kernel is the physics round's (D-aware screen on the ground-state side)
        const ΔGq_Map t=ket.TransitionRepulsion(*cd, ket, Dm, q0);
        ΔG_Map g=ket.ShareOverlap3C(dynamic_cast<const BasisSet::cFIT_SF_ABS&>(*cd))->apply(Dh);   // tests may cheat
        for (auto& [dm,c] : g) c*=grid.Recip().CoulombKernel(dm);
        double diff=0, sc=0;
        for (const auto& [dm,c] : g)
        {
            auto it=t.c.find(dm);
            diff=qchem::NanMax(diff, std::abs((it==t.c.end()?dcmplx(0.0):it->second)-c)); sc=qchem::NanMax(sc, std::abs(c));
        }
        std::cout << "[B2] q=0 Hartree collocation vs Repulsion3C  rel " << maxRel(diff,sc) << std::endl;
        EXPECT_LT(maxRel(diff,sc), 1e-8) << "q = 0 Hartree field != the ground-state collocation";
    }
    {   // the raw feed vs Overlap3C.applyRaw
        const cvec_t t=ket.TransitionOnGrid(*sf, ket, Dm, q0);
        const rvec_t g=ket.ShareOverlap3C(*sf)->applyRaw(Dh);
        double diff=0, sc=0, im=0;
        for (size_t r=0;r<g.size();r++) {diff=qchem::NanMax(diff, std::fabs(t[r].real()-g[r])); sc=qchem::NanMax(sc, std::fabs(g[r])); im=qchem::NanMax(im, std::fabs(t[r].imag()));}
        std::cout << "[B2] q=0 raw collocation vs applyRaw  rel " << maxRel(diff,sc) << "  max|Im| " << im << std::endl;
        EXPECT_LT(maxRel(diff,sc), 1e-8) << "q = 0 raw feed != the ground-state raw collocation";
        EXPECT_LT(im, 1e-12*sc) << "q = 0, Hermitian D: the raw feed must be real";
    }
    {   // the Hartree gather vs Repulsion3C.applyAdjoint (both unscreened), for a REAL field (V(-G) = conj V(G)).
        // The SAME support on both sides: the ladder's top completion rung reaches G beyond the fine ball, and a
        // production field (the collocator's own map) carries those keys -- so take the forward's key set.
        auto smooth=[](const ivec3_t& dm)->dcmplx { double g2=double(dm.x*dm.x+dm.y*dm.y+dm.z*dm.z); return dcmplx(1.0/(1.0+g2),0.0); };
        ΔGq_Map Vq; Vq.q=q0;
        for (const auto& [dm,c] : ket.TransitionRepulsion(*cd, ket, Dm, q0).c) Vq.c[dm]=smooth(dm);
        auto field=[&Vq](const ivec3_t& dm)->dcmplx { auto it=Vq.c.find(dm); return it==Vq.c.end()?dcmplx(0.0):it->second; };
        const mat_t<dcmplx> t=ket.TransitionPotential(*cd, ket, Vq);
        // The OVERLAP gather on the CD fit grid (V-ONE-OF-N 3b: Repulsion3C's adjoint is now the Coulomb integral, k applied).
        const auto& cdAsSF=dynamic_cast<const BasisSet::cFIT_SF_ABS&>(*cd);
        const chmat_t g=ket.ShareOverlap3C(cdAsSF)->applyAdjoint(field);
        double diff=0, sc=0;
        for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) {diff=qchem::NanMax(diff, std::abs(t(i,j)-dcmplx(g(i,j)))); sc=qchem::NanMax(sc, std::abs(dcmplx(g(i,j))));}
        std::cout << "[B2] q=0 Hartree gather vs applyAdjoint  rel " << maxRel(diff,sc) << std::endl;
        EXPECT_LT(maxRel(diff,sc), 1e-12) << "q = 0 Hartree gather != the ground-state gather";
        // ...and the Coulomb integral IS the overlap gather of k(G)·f (doc/Records/VOneOfN_D2Design.md §1a (A), gate 1).
        const auto& pk=dynamic_cast<const BasisSet::G_PoissonKernel&>(*cd);
        const chmat_t gc=ket.ShareRepulsion3C(*cd)->applyAdjoint(field);
        const chmat_t gk=ket.ShareOverlap3C(cdAsSF)->applyAdjoint([&](const ivec3_t& dm){return pk.CoulombKernel(dm)*field(dm);});
        double dk=0, sk=0;
        for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) {dk=qchem::NanMax(dk, std::abs(dcmplx(gc(i,j))-dcmplx(gk(i,j)))); sk=qchem::NanMax(sk, std::abs(dcmplx(gk(i,j))));}
        std::cout << "[B2] Repulsion3C adjoint vs overlap gather of k f  rel " << maxRel(dk,sk) << std::endl;
        EXPECT_LT(maxRel(dk,sk), 1e-14) << "the Coulomb 3-centre adjoint is not k(G) times the overlap gather";
    }
    {   // the raw gather vs Overlap3C.applyRawAdjoint, for a real field
        rvec_t vre(u.size());
        for (size_t r=0;r<u.size();r++) vre[r]=vr(r,0).real();
        cvec_t vc(u.size());
        for (size_t r=0;r<u.size();r++) vc[r]=vre[r];
        const mat_t<dcmplx> t=ket.TransitionGridAdjoint(*sf, ket, vc, q0);
        const chmat_t g=ket.ShareOverlap3C(*sf)->applyRawAdjoint(vre);
        double diff=0, sc=0;
        for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) {diff=qchem::NanMax(diff, std::abs(t(i,j)-dcmplx(g(i,j)))); sc=qchem::NanMax(sc, std::abs(dcmplx(g(i,j))));}
        std::cout << "[B2] q=0 raw gather vs applyRawAdjoint  rel " << maxRel(diff,sc) << std::endl;
        EXPECT_LT(maxRel(diff,sc), 1e-12) << "q = 0 raw gather != the ground-state raw gather";
    }

    // (3) a bra over a DIFFERENT AO set is refused (finding 6).
    FCCUnitCell cell2(10.5);
    cell2.AddAtom(14,{0,0,0});
    cell2.AddAtom(14,{0.25,0.25,0.25});
    GpwTestBlock foreign(std::make_shared<::qchem::BasisSet::BasisCache>(), cell2, MakeMeshMaker(cell2), N, ivec3_t(2,0,0), MakeBasis(cell2), std::make_shared<qcMesh::RasterGridRegistry>(), 6.0);
    EXPECT_THROW(ket.TransitionRepulsion(*cd, foreign, dD, q), std::invalid_argument);
}

// THE TRANSITION PAIR'S GRADIENT (GGA stage 6, the response kernel): on the δ basis, (1) the forward and adjoint are an EXACT pair at q != 0
// (Σ conj(δD) h = Σ_g w_g conj(∇δρ_g)·W_g, bra and ket at different k), and (2) at q = 0 with a Hermitian D on one block the forward IS the
// ground-state gradient tensor (PointFitTables::ShareGradOverlap3C's applyRaw, gated against a Richardson FD of ρ since stage 3), and the adjoint of a
// real W IS its applyRawAdjoint.  So the response samples ∇δρ and gathers δ𝐰 exactly as the ground state samples ∇ρ and gathers 𝐰.
TEST(GPW, TransitionGradPair_ExactAdjointAndQ0Reduction)
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14,{0,0,0});
    cell.AddAtom(14,{0.25,0.25,0.25});
    std::shared_ptr<const Real_BS> mol=MakeBasis(cell);
    const ivec3_t N(3,1,1);
    GpwTestBlock ket(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), N, ivec3_t(1,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut*/6.0);
    GpwTestBlock bra(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), N, ivec3_t(2,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut*/6.0);
    qcMesh::MeshParams mp;
    BasisSet::FitQuadrature fq=MakeMeshMaker(cell)->Make(mp, qcMesh::NoSymmetry());
    BasisSet::DeltaFit_IBS<dcmplx> dfit(std::make_shared<::qchem::BasisSet::BasisCache>(), fq, Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0)));
    const rvec_t& w=fq.GetMesh()->Weights();
    const size_t n=ket.GetNumFunctions(), np=w.size();

    // (1) the exact pair at q != 0
    const mat_t<dcmplx> dD=RandomComplex(n, n, 23);
    const cvec_t d=dfit.TransitionGradForward(bra, ket, dD);
    ASSERT_EQ(d.size(), 3*np);
    const mat_t<dcmplx> Wr=RandomComplex(3*np, 1, 29);
    cvec_t W(3*np);
    for (size_t a=0;a<3*np;a++) W[a]=Wr(a,0);
    const dcmplx lhs=Pair(dD, dfit.TransitionGradAdjoint(bra, ket, W));
    dcmplx rhs=0.0;
    for (size_t a=0;a<3*np;a++) rhs+=w[a%np]*std::conj(d[a])*W[a];
    std::cout << "[GGA6] transition grad adjoint  lhs " << lhs << "  rhs " << rhs << "  rel " << std::abs(lhs-rhs)/std::abs(rhs) << std::endl;
    EXPECT_LT(std::abs(lhs-rhs), 1e-11*std::abs(rhs)) << "the transition gradient pair: forward/adjoint not exact at q != 0";

    // (2) q = 0, Hermitian D on one block: the ground-state gradient tensor.
    chmat_t Dh(n);
    {
        const mat_t<dcmplx> r=RandomComplex(n, n, 31);
        for (size_t i=0;i<n;i++) {Dh(i,i)=r(i,i).real(); for (size_t j=i+1;j<n;j++) Dh(i,j)=r(i,j);}
    }
    const auto held=static_cast<const BasisSet::PointFitTables<dcmplx>&>(dfit).ShareGradOverlap3C(ket);
    const PairProjection<dcmplx>& G=*held;
    const cvec_t t=dfit.TransitionGradForward(ket, ket, mat_t<dcmplx>(Dh));
    const rvec_t g=G.applyRaw(Dh);
    double diff=0, sc=0, im=0;
    for (size_t a=0;a<g.size();a++) {diff=qchem::NanMax(diff, std::abs(t[a].real()-g[a])); sc=qchem::NanMax(sc, std::abs(g[a])); im=qchem::NanMax(im, std::abs(t[a].imag()));}
    std::cout << "[GGA6] q=0 transition grad forward vs GradOverlap3C  rel " << diff/sc << "  max|Im| " << im << std::endl;
    EXPECT_LT(diff, 1e-12*sc) << "q = 0 transition gradient != the ground-state gradient tensor";
    EXPECT_LT(im, 1e-12*sc) << "q = 0, Hermitian D: the gradient must be real";
    rvec_t Wre(3*np);
    cvec_t Wc(3*np);
    for (size_t a=0;a<3*np;a++) {Wre[a]=Wr(a,0).real(); Wc[a]=Wre[a];}
    const mat_t<dcmplx> ht=dfit.TransitionGradAdjoint(ket, ket, Wc);
    const chmat_t hg=G.applyRawAdjoint(Wre);
    double dh=0, sh=0;
    for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) {dh=qchem::NanMax(dh, std::abs(ht(i,j)-dcmplx(hg(i,j)))); sh=qchem::NanMax(sh, std::abs(dcmplx(hg(i,j))));}
    std::cout << "[GGA6] q=0 transition grad adjoint vs applyRawAdjoint  rel " << dh/sh << std::endl;
    EXPECT_LT(dh, 1e-12*sh) << "q = 0 transition gradient gather != the ground-state gradient gather";
}

// THE POINT-SET GRADIENT (lane S 2026-12-01, OpenWork "GGA XC-mesh cost" item 1): the GGA ∇Φ tables are built from the basis's point-SET
// gradient (VectorFunction::Gradients -> GPW_Evaluator::EvalGradientMany -> LatticeCollocation::BlochPointGradients), which sums the Φ
// table's own images and reach screens, and a spherical view transforms once per point.  Gates, at a non-TRIM k and on a real TRIM block:
//  (1) it is the pointwise Gradient (the former route) to the reach screen's tail;
//  (2) it is the derivative of the point-set Φ the run uses (central FD of op(rs), Richardson);
//  (3) the real block narrows exactly.
// Both routes' timings print (the item's timing line).
namespace
{
template <class T> double MaxAbs(const mat_t<T>& m) {double x=0; for (size_t i=0;i<m.rows();i++) for (size_t j=0;j<m.columns();j++) x=qchem::NanMax(x, std::abs(m(i,j))); return x;}

template <class T> void PointSetGradientGate(const char* what, const BasisSet::Orbital_1E_IBS<T>& bs, const rvec3vec_t& pts)
{
    const size_t n=bs.GetNumFunctions(), np=pts.size();
    auto tv=std::chrono::steady_clock::now();
    const mat_t<T> Phi=bs(pts);                                  // the Φ build's own call: the target's yardstick (∇Φ ≤ 4x it)
    auto t0=std::chrono::steady_clock::now();
    const std::array<mat_t<T>,3> G=bs.Gradients(pts);
    auto t1=std::chrono::steady_clock::now();
    std::array<mat_t<T>,3> P{mat_t<T>(np,n), mat_t<T>(np,n), mat_t<T>(np,n)};
    for (size_t q=0;q<np;q++)
    {
        const vec3vec_t<T> g=bs.Gradient(pts[q]);
        for (size_t i=0;i<n;i++) {P[0](q,i)=g[i].x; P[1](q,i)=g[i].y; P[2](q,i)=g[i].z;}
    }
    auto t2=std::chrono::steady_clock::now();
    const double tSet=std::chrono::duration<double>(t1-t0).count(), tPt=std::chrono::duration<double>(t2-t1).count();
    const double tPhi=std::chrono::duration<double>(t0-tv).count();
    double d1=0, sc=0;
    for (size_t a=0;a<3;a++) {d1=std::max(d1, MaxAbs(mat_t<T>(G[a]-P[a]))); sc=std::max(sc, MaxAbs(P[a]));}
    // (2) Richardson central FD of the point-set Φ (the screen the run's Φ uses): D(h) = [Φ(r+h) - Φ(r-h)]/2h, (4 D(h/2) - D(h))/3.
    const double h=2e-3;
    double d2=0;
    for (size_t a=0;a<3;a++)
    {
        auto shifted=[&](double s){rvec3vec_t r=pts; for (auto& x : r) {if (a==0) x.x+=s; else if (a==1) x.y+=s; else x.z+=s;} return bs(r);};
        const mat_t<T> Dh =(shifted( h  )-shifted(-h  ))/(2*h);
        const mat_t<T> Dh2=(shifted( h/2)-shifted(-h/2))/h;
        const mat_t<T> R=(4.0*Dh2-Dh)/3.0;
        d2=std::max(d2, MaxAbs(mat_t<T>(G[a]-R)));
    }
    std::cout << "[GradPhi] " << what << ": " << np << " pts x " << n << " fns  point-set " << tSet << " s, pointwise " << tPt << " s ("
              << tPt/std::max(tSet,1e-9) << "x); Phi " << tPhi << " s, grad/Phi " << tSet/std::max(tPhi,1e-9) << "  max|set-pointwise| " << d1/sc << "  max|set-FD| " << d2/sc << "  (relative to max|grad| " << sc << ")" << std::endl;
    EXPECT_LT(d1, 1e-8*sc) << what << ": the point-set gradient is not the pointwise one beyond the reach screen's tail";
    EXPECT_LT(d2, 1e-6*sc) << what << ": the point-set gradient is not the derivative of the point-set values";
}
}

TEST(GPW, PointSetGradientIsThePointwiseOneAndTheDerivativeOfPhi)
{
    using BasisSet::Gaussian::tGPW_IBS;
    {   // Si, SIPP Cartesian, a non-TRIM k (1/3,0,0) and the real Γ block
        FCCUnitCell cell(10.26);
        cell.AddAtom(14,{0,0,0});
        cell.AddAtom(14,{0.25,0.25,0.25});
        std::shared_ptr<const Real_BS> mol=MakeBasis(cell);
        qcMesh::MeshParams mp;
        const rvec3vec_t pts=MakeMeshMaker(cell)->Make(mp, qcMesh::NoSymmetry()).GetMesh()->Points();
        rvec3vec_t sub(std::min<size_t>(pts.size(), 4000));
        for (size_t q=0;q<sub.size();q++) sub[q]=pts[q];
        GpwTestBlock cx(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(3,1,1), ivec3_t(1,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), 0.0);
        PointSetGradientGate<dcmplx>("Si SIPP Cartesian k=(1/3,0,0)", cx, sub);
        tGpwTestBlock<double>  re(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), 0.0);
        tGpwTestBlock<dcmplx>  rc(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), 0.0);
        PointSetGradientGate<double>("Si SIPP Cartesian Γ real block", re, sub);
        const auto Gr=re.Gradients(sub);
        const auto Gc=rc.Gradients(sub);
        for (size_t a=0;a<3;a++) for (size_t q=0;q<sub.size();q++) for (size_t i=0;i<Gr[a].columns();i++)
            ASSERT_EQ(Gr[a](q,i), std::real(Gc[a](q,i))) << "(3) the real TRIM block's gradient must narrow the complex one exactly";
    }
    {   // Mn, VALENCE_LOWQ_SR through the SPHERICAL view (d LMultiplets: the transform is not the identity), k=(1/4,0,0)
        const double a=8.40;
        FCCUnitCell cell(a);
        cell.AddAtom(25, {0,0,0});
        std::shared_ptr<const Real_BS> cart(BasisSet::Gaussian::Factory(BasisSetData::VALENCE_LOWQ_SR, &cell,
                                            BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
        auto view=BasisSet::Gaussian::PG_Spherical::MakeSphericalLatticeView(cart);
        qcMesh::MeshParams mp;
        const rvec3vec_t pts=MakeMeshMaker(cell)->Make(mp, qcMesh::NoSymmetry()).GetMesh()->Points();
        rvec3vec_t sub(std::min<size_t>(pts.size(), 4000));
        for (size_t q=0;q<sub.size();q++) sub[q]=pts[q];
        GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ivec3_t(1,0,0), view, std::make_shared<qcMesh::RasterGridRegistry>(), 0.0);
        PointSetGradientGate<dcmplx>("Mn VALENCE_LOWQ_SR spherical k=(1/4,0,0)", gpw, sub);
    }
}

//------------------------------------------------------------------------------------------------------------
// THE TIGHT-PRIMITIVE V_long ORACLE (2026-10-25, OpenWork §3 "GPW local-PP matrix elements wrong for a tight
// primitive").  beta-MnO2 + ONE Mn d at alpha = 76.7 collapsed the SCF to Eloc = -8764 Ha.  Mn q7's GTH local is a
// PURE erf-Coulomb (V_short = 0, gated above), so the defect is in V_long, and V_long has an exact closed form at
// ANY exponent: for a primitive chi = x^a y^b z^c e^{-alpha r^2} on the Mn site,
//   <chi|V_long|chi> = sum_{G != 0} v(G) rho~(G),   v(G) = -4 pi Z e^{-G^2 rloc^2/2} / (G^2 Omega),
// rho~ = FT of chi^2 = prod_axis FT1D(2n, 2 alpha, G_axis), FT1D(m,p,g) = int x^m e^{-p x^2 - i g x} dx (m even)
//   = sqrt(pi/p) (-1)^{m/2} (2 sqrt p)^{-m} H_m(u) e^{-u^2},  u = g / (2 sqrt p).
// v(G) is negligible past |G| ~ 14 (rloc 0.64), so the sum is short; a tight pair has NO Bloch image overlap in a
// 10-bohr box.  (The raster oracles above skip tight functions; this one does not need a raster.)
//------------------------------------------------------------------------------------------------------------
namespace
{
double HermiteH(int n, double x)
{
    double h0=1.0, h1=2.0*x;
    if (n==0) return h0;
    for (int k=1;k<n;k++) { const double h2=2.0*x*h1-2.0*k*h0; h0=h1; h1=h2; }
    return h1;
}
double FT1DEven(int m, double p, double g)
{
    const double u=g/(2.0*std::sqrt(p));
    return std::sqrt(π/p)*((m/2)%2 ? -1.0 : 1.0)*std::pow(2.0*std::sqrt(p),-m)*HermiteH(m,u)*std::exp(-u*u);
}
// Which Cartesian monomial (degree <= l) is basis function p?  Probe the value against each candidate at two points.
ivec3_t MonomialOf(const Real_OIBS& obs, size_t p, const rvec3_t& C, double alpha, int l)
{
    const rvec3_t r1=C+rvec3_t(0.031,0.047,0.019), r2=C+rvec3_t(-0.023,0.041,0.037);
    const double v1=obs(r1)[p], v2=obs(r2)[p];
    for (int deg=0;deg<=l;deg++)   // the PG_Cart (exponents, LMax, cell) ctor builds EVERY L <= LMax
    for (int a=deg;a>=0;a--) for (int b=deg-a;b>=0;b--)
    {
        const int c=deg-a-b;
        auto m=[&](const rvec3_t& r){ const rvec3_t d=r-C; return std::pow(d.x,a)*std::pow(d.y,b)*std::pow(d.z,c)*std::exp(-alpha*(d*d)); };
        const double q1=v1/m(r1), q2=v2/m(r2);
        if (std::isfinite(q1) && std::fabs(q1-q2)<1e-8*std::fabs(q1)) return ivec3_t(a,b,c);
    }
    return ivec3_t(-1,-1,-1);
}
}

TEST(GPW, TightPrimitiveVlongOracle)
{
    const double a=10.0;
    UnitCell cell(a);
    cell.AddAtom(25, {0.5,0.5,0.5});                                  // ONE Mn q7, off-corner (the r=0 imaging lesson)
    const rvec3_t C(a/2,a/2,a/2);
    const double Z=7.0, rloc=0.64, Omega=a*a*a;
    const auto gth=Pseudopotential::GetGTH("Mn","LDA",7);
    // the oracle's G list (cubic: G = 2 pi m / a), |G| <= 16
    std::vector<rvec3_t> Gs;
    const int M=int(16.0*a/(2*π))+1;
    for (int i=-M;i<=M;i++) for (int j=-M;j<=M;j++) for (int k=-M;k<=M;k++)
    {
        if (!i && !j && !k) continue;
        const rvec3_t G(2*π*i/a, 2*π*j/a, 2*π*k/a);
        if (G*G<=256.0) Gs.push_back(G);
    }
    for (int l : {2})              // LMax 2: s + p + d at each exponent
        for (double alpha : {2.0, 10.0, 36.0, 76.68})
        {
            auto* cbs=new BasisSet::Gaussian::PG_Cart::BasisSet(MakeMnD_Engine());
            cbs->Insert(new BasisSet::Gaussian::PG_Cart::Orbital_IBS(cbs->BlockCache(), MakeMnD_Engine(), rvec_t{alpha}, l, &cell));
            std::shared_ptr<const Real_BS> mol(cbs);
            // The ball's own raster (the default) at densityEcut = 6 x the PAIR exponent p = 2 alpha: its measured convergence point.  The
            // ladder (2026-10-25, alpha 36 / 76.68, d x^2 diagonal V/S; oracle -6.59073 / -6.67893): E_cut/p ~ 1 (the AUTO floor 2
            // alpha_max) -8.145 / -8.784 (+-1.5 Ha, the xy partner off the other way); E_cut/p ~ 2.7  -6.598 / -6.718; E_cut/p >= 5.5
            // the oracle to <= 1e-5.  The AUTO floor itself is RIGHT with the twice-ball raster (<= 3e-4 Ha, asserted below): the
            // defect is the the ball's own raster + C = 2 pairing, not C -- OpenWork §3, a decision (anchor-moving).
            GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut*/12.0*alpha);
            const auto& ev=gpw;
            const chmat_t Vl=ev.MakeLocalPPLong(&cell, gth.local, *ev.RasterLadder());
            // ...and the RIGHT PAIRING at the AUTO floor: C = 2 with the twice-ball raster (the ball raster's fold-back is
            // what the auto floor cannot afford; the ball's own raster + C = 2 = the +-1.5 Ha above).
            GpwTestBlock gaf(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), /*AUTO*/-1.0, BasisSet::Gaussian::CellImages::Periodic, 2.0,
                        4.0, BasisSet::PlaneWave::RasterFields::HartreeXC, TwiceBallRasters());
            const chmat_t Vaf=static_cast<const GPW_Evaluator&>(gaf).MakeLocalPPLong(&cell, gth.local, *gaf.RasterLadder());
            const Real_OIBS* obs=nullptr;
            for (auto b : const_cast<Real_BS&>(*mol).Iterate<Real_OIBS>()) { obs=b; break; }
            ASSERT_TRUE(obs);
            const auto& S=obs->MakeOverlap();
            for (size_t p=0;p<obs->GetNumFunctions();p++)
            {
                const ivec3_t n=MonomialOf(*obs, p, C, alpha, l);
                ASSERT_GE(n.x,0) << "could not identify fn "<<p;
                const double pp=2.0*alpha;
                double orac=0.0;
                for (const auto& G : Gs)
                    orac += -Fourπ*Z*std::exp(-0.5*(G*G)*rloc*rloc)/((G*G)*Omega)
                            *FT1DEven(2*n.x,pp,G.x)*FT1DEven(2*n.y,pp,G.y)*FT1DEven(2*n.z,pp,G.z);
                const double norm0=FT1DEven(2*n.x,pp,0.0)*FT1DEven(2*n.y,pp,0.0)*FT1DEven(2*n.z,pp,0.0);
                const double oracle=orac/norm0, prod=std::real(Vl(p,p))/std::real(S(p,p));
                // Only where the BASIS sets the floor: at alpha = 2 the AUTO floor (4 Ha) is below the erf FIELD's own bandwidth
                // (Mn rloc 0.64: |G| ~ 12, ~70 Ha) and is off by 0.03 Ha even on the twice-ball raster -- the floor ignores the local-PP field's
                // sharpness (OpenWork §3: max(2 alpha_max, the PP field's need)); latent in real bases, where alpha_max >> beta_pp.
                if (alpha>=10.0)
                    EXPECT_NEAR(std::real(Vaf(p,p))/std::real(S(p,p)), oracle, 1e-3)
                        << "the twice-ball raster at the AUTO floor: l="<<l<<" alpha="<<alpha<<" fn "<<p;
                EXPECT_NEAR(prod, oracle, 1e-5*std::max(1.0,std::fabs(oracle)))
                    << "l="<<l<<" alpha="<<alpha<<" fn "<<p<<" (x^"<<n.x<<" y^"<<n.y<<" z^"<<n.z<<")";
            }
        }
}

// THE TIGHT-PAIR COLLOCATION ORACLE: the DENSITY of one tight primitive -- what Hartree (and every density-grid term)
// sees -- against its closed form at low G, at the AUTO density floor and at 6 x the pair exponent.  A unit load on fn p:
// |rho~(G) / rho~(0)| = prod_axis FT1D(2n, 2 alpha, G_axis) / FT1D(2n, 2 alpha, 0) (the V_long oracle's transforms).
// Asserts the ball's own raster at 6p and the twice-ball raster at the AUTO floor; REPORTS the ball's own at the AUTO floor (0.04-0.16: the production
// default pairing, an OpenWork §3 decision, not a gate).
TEST(GPW, TightPrimitiveCollocationOracle)
{
    const double a=10.0;
    UnitCell cell(a);
    cell.AddAtom(25, {0.5,0.5,0.5});
    const rvec3_t C(a/2,a/2,a/2);
    enum class RP { BallRaster, TwiceBall };   // the ball's own raster (x = 0) / TwiceBallRasters()
    for (double alpha : {10.0, 36.0, 76.68})
        for (auto [ecut, rp] : {std::pair{-1.0, RP::BallRaster}, std::pair{12.0*alpha, RP::BallRaster}, std::pair{-1.0, RP::TwiceBall}})
        {
            auto* cbs=new BasisSet::Gaussian::PG_Cart::BasisSet(MakeMnD_Engine());
            cbs->Insert(new BasisSet::Gaussian::PG_Cart::Orbital_IBS(cbs->BlockCache(), MakeMnD_Engine(), rvec_t{alpha}, 2, &cell));
            std::shared_ptr<const Real_BS> mol(cbs);
            GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), ecut, BasisSet::Gaussian::CellImages::Periodic, 2.0,
                        4.0, BasisSet::PlaneWave::RasterFields::HartreeXC, rp==RP::TwiceBall ? TwiceBallRasters() : GPWTolerances{});
            const auto& ev=gpw;
            const Complex_OIBS&  g  =gpw;
            const Real_OIBS* obs=nullptr;
            for (auto b : const_cast<Real_BS&>(*mol).Iterate<Real_OIBS>()) { obs=b; break; }
            const size_t nf=g.GetNumFunctions();
            const PairProjection<dcmplx> ov=ev.Overlap3CTensor();
            double worst=0.0;
            for (size_t p : {size_t(0), size_t(4), size_t(5)})   // s, x^2, xy
            {
                const ivec3_t n=MonomialOf(*obs, p, C, alpha, 2);
                ASSERT_GE(n.x,0);
                chmat_t D(nf);
                for (size_t i=0;i<nf;i++) for (size_t j=i;j<nf;j++) D(i,j)=dcmplx(0.0);
                D(p,p)=dcmplx(1.0);
                ΔG_Map rho=Contract(ov, D);
                const double r0=std::abs(rho[ivec3_t(0,0,0)]);
                const double pp=2.0*alpha;
                const double f0=FT1DEven(2*n.x,pp,0.0)*FT1DEven(2*n.y,pp,0.0)*FT1DEven(2*n.z,pp,0.0);
                for (const ivec3_t m : {ivec3_t(1,0,0), ivec3_t(1,1,0), ivec3_t(2,1,1), ivec3_t(3,0,2), ivec3_t(4,4,0)})
                {
                    const rvec3_t G(2*π*m.x/a, 2*π*m.y/a, 2*π*m.z/a);
                    const double exact=std::fabs(FT1DEven(2*n.x,pp,G.x)*FT1DEven(2*n.y,pp,G.y)*FT1DEven(2*n.z,pp,G.z)/f0);
                    const double got=std::abs(rho[m])/r0;
                    worst=qchem::NanMax(worst, std::fabs(got-exact));
                }
            }
            std::cout<<"[tight collocation] alpha="<<alpha<<" densityEcut="<<(ecut<0 ? "AUTO" : std::to_string(ecut))
                     <<(rp==RP::TwiceBall ? " TwiceBall" : " BallRaster")
                     <<"  worst |rho~(G)/rho~(0) - exact| over s,x^2,xy x 5 G = "<<worst<<std::endl;
            if (ecut>0)              EXPECT_LT(worst, 1e-6) << "the ball's own raster at 6p, alpha="<<alpha;
            if (rp==RP::TwiceBall)   EXPECT_LT(worst, 1e-4) << "the twice-ball raster at the AUTO floor, alpha="<<alpha;
        }
}

// THE RASTER ALIAS CALIBRATION (C2 M2, doc/GridEpsilonPlan.md §1 row 1): a pair p sampled on a raster of inscribed Nyquist
// radius G_N aliases with amplitude e^{-x}, x = G_N^2/p, so a term's delivered error is S_term e^{-x} with S_term the term's scale.
// Sweeps the raster (the ball's own at densityEcut = c p, plus the twice-ball raster at the AUTO floor) on ONE tight primitive, reads x off the run's
// own grid audit (grids.auditDensity / auditVlocLong: the raster the term actually used), and measures the delivered error of
//   rho  -- worst |rho~(G)/rho~(0) - exact| (dimensionless, the collocation oracle's measure), and
//   Vlong -- worst |<V_long>_pp/S_pp - closed form| (Ha, the V_long oracle's measure),
// against the closed forms above.  MEASURED 2026-10-30 (alpha 10 / 36 / 76.68, s+p+d): the tail is NOT the bare e^{-x} -- err e^x grows
// with x (the d pair's Hermite prefactor is a polynomial in G^2/p) -- and a fit ln err = ln S + n ln x - x gives n = 2.3-2.6 (V_long),
// 3.3-3.7 (rho) at every alpha.  At n = 3: S_Vlong = 2.35 Ha, S_rho = 0.35 (the max over the sweep); at n = 2 S_Vlong ~ 20 Ha = the Mn
// erf well depth §1 proposed.  The CLAIM, at every point with x >= 4 (below it the alias image is not a small tail):
//   err <= S x^3 e^{-x},   S_Vlong = 2.5 Ha, S_rho = 0.4.
TEST(GPW, RasterAliasCalibration)
{
    namespace rpt=qchem::report;
    const double a=10.0;
    UnitCell cell(a);
    cell.AddAtom(25, {0.5,0.5,0.5});
    const rvec3_t C(a/2,a/2,a/2);
    const double Z=7.0, rloc=0.64, Omega=a*a*a;
    const auto gth=Pseudopotential::GetGTH("Mn","LDA",7);
    std::vector<rvec3_t> Gs;
    const int M=int(16.0*a/(2*π))+1;
    for (int i=-M;i<=M;i++) for (int j=-M;j<=M;j++) for (int k=-M;k<=M;k++)
    {
        if (!i && !j && !k) continue;
        const rvec3_t G(2*π*i/a, 2*π*j/a, 2*π*k/a);
        if (G*G<=256.0) Gs.push_back(G);
    }
    enum class RP { BallRaster, TwiceBall };   // the ball's own raster (x = 0) / TwiceBallRasters()
    double Srho=0.0, Svl=0.0;
    struct Row { double alpha, c; bool twice; double xr, er, xv, ev; };
    for (double alpha : {10.0, 36.0, 76.68})
        for (auto [c, rp] : {std::pair{0.5, RP::BallRaster}, std::pair{1.0, RP::BallRaster}, std::pair{1.5, RP::BallRaster},
                             std::pair{2.0, RP::BallRaster}, std::pair{3.0, RP::BallRaster}, std::pair{-1.0, RP::TwiceBall}})
        {
            const double pp=2.0*alpha;
            auto* cbs=new BasisSet::Gaussian::PG_Cart::BasisSet(MakeMnD_Engine());
            cbs->Insert(new BasisSet::Gaussian::PG_Cart::Orbital_IBS(cbs->BlockCache(), MakeMnD_Engine(), rvec_t{alpha}, 2, &cell));
            std::shared_ptr<const Real_BS> mol(cbs);
            rpt::ClearGlobal();
            rpt::Begin("RasterAliasCalibration", "fixed");
            const GPWTolerances tolR=rp==RP::TwiceBall ? TwiceBallRasters() : GPWTolerances{};
            // The point's ladder, sized for the local PP as the facade sizes it: its grids (and audit rows) are the ladder's.
            const auto ladder=BasisSet::Gaussian::MakeRasterLadder(cell, *mol, {.densityEcut=c>0 ? c*pp : -1.0, .tol=tolR}, std::make_shared<qcMesh::RasterGridRegistry>(),
                                                                   BasisSet::Gaussian::LocalPPSharpness(cell, gth.local));
            GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0)), mol, ladder, BasisSet::Gaussian::MakeLatticeScreener(true, BasisSet::Gaussian::DensityEps(tolR)), nullptr, BasisSet::Gaussian::CellImages::Periodic,
                        {}, tolR);
            const auto& ev=gpw;
            {
                rpt::Section grids("grids");
                ladder->ReportGrids({});
            }
            const chmat_t Vl=ev.MakeLocalPPLong(&cell, gth.local, *ev.RasterLadder());
            const qchem::report::json& g=rpt::CurrentRunReport()["grids"];
            ASSERT_TRUE(g.contains("auditDensity")) << "the grid audit did not run";
            const double GNr=g["auditDensity"]["rasterGhave"].get<double>(), pr=g["auditDensity"]["pPair"].get<double>();
            // Mn q7's local is a pure erf (no short Gaussian, no closed beta), so V_long takes the kappa-sweep path, whose
            // requirement kappa*max(p, beta_PP) puts the tight pair on the FINEST level -- the density audit's raster.
            const bool vAudit=g.contains("auditVlocLong");
            const double GNv=vAudit ? g["auditVlocLong"]["rasterGhave"].get<double>() : GNr;
            const double pv =vAudit ? g["auditVlocLong"]["pPair"].get<double>()       : pr;
            rpt::End();
            const Complex_OIBS& gc=gpw;
            const Real_OIBS* obs=nullptr;
            for (auto b : const_cast<Real_BS&>(*mol).Iterate<Real_OIBS>()) { obs=b; break; }
            ASSERT_TRUE(obs);
            const auto& S=obs->MakeOverlap();
            const size_t nf=gc.GetNumFunctions();
            const PairProjection<dcmplx> ov=ev.Overlap3CTensor();
            double er=0.0, evl=0.0;
            for (size_t p=0;p<obs->GetNumFunctions();p++)
            {
                const ivec3_t n=MonomialOf(*obs, p, C, alpha, 2);
                ASSERT_GE(n.x,0);
                const double f0=FT1DEven(2*n.x,pp,0.0)*FT1DEven(2*n.y,pp,0.0)*FT1DEven(2*n.z,pp,0.0);
                double orac=0.0;
                for (const auto& G : Gs)
                    orac += -Fourπ*Z*std::exp(-0.5*(G*G)*rloc*rloc)/((G*G)*Omega)
                            *FT1DEven(2*n.x,pp,G.x)*FT1DEven(2*n.y,pp,G.y)*FT1DEven(2*n.z,pp,G.z);
                evl=qchem::NanMax(evl, std::fabs(std::real(Vl(p,p))/std::real(S(p,p)) - orac/f0));
                chmat_t D(nf);
                for (size_t i=0;i<nf;i++) for (size_t j=i;j<nf;j++) D(i,j)=dcmplx(0.0);
                D(p,p)=dcmplx(1.0);
                ΔG_Map rho=Contract(ov, D);
                const double r0=std::abs(rho[ivec3_t(0,0,0)]);
                for (const ivec3_t m : {ivec3_t(1,0,0), ivec3_t(1,1,0), ivec3_t(2,1,1), ivec3_t(3,0,2), ivec3_t(4,4,0)})
                {
                    const rvec3_t G(2*π*m.x/a, 2*π*m.y/a, 2*π*m.z/a);
                    const double exact=std::fabs(FT1DEven(2*n.x,pp,G.x)*FT1DEven(2*n.y,pp,G.y)*FT1DEven(2*n.z,pp,G.z)/f0);
                    er=qchem::NanMax(er, std::fabs(std::abs(rho[m])/r0-exact));
                }
            }
            const Row r{alpha, c, rp==RP::TwiceBall, GNr*GNr/pr, er, GNv*GNv/pv, evl};
            Srho=std::max(Srho, r.er*std::exp(r.xr));
            Svl =std::max(Svl,  r.ev*std::exp(r.xv));
            auto bound=[](double S, double x){ return S*x*x*x*std::exp(-x); };
            if (r.xr>=4.0) EXPECT_LE(r.er, bound(0.4, r.xr)) << "rho tail, alpha="<<alpha<<" c="<<c;
            if (r.xv>=4.0) EXPECT_LE(r.ev, bound(2.5, r.xv)) << "V_long tail, alpha="<<alpha<<" c="<<c;
            std::cout<<"[alias calib] alpha="<<alpha<<(r.twice ? " TwiceBall AUTO" : " BallRaster c="+std::to_string(c))
                     <<"  rho: x="<<r.xr<<" err="<<r.er<<" err*e^x="<<r.er*std::exp(r.xr)
                     <<"   Vlong: x="<<r.xv<<" err="<<r.ev<<" Ha  err*e^x="<<r.ev*std::exp(r.xv)<<std::endl;
        }
    std::cout<<"[alias calib] max err*e^x: rho "<<Srho<<", V_long "<<Svl<<" Ha (grows with x: the x^3 prefactor)"<<std::endl;
}

// ---------------------------------------------------------------------------------------------------------------------
// THE ORBITAL IMAGE (doc/KAxisPlan.md P4): an op g of the structure carries block k's Bloch orbitals onto block
// k' = W^{-T}k, phi_k -> phi_{k'} M.  Gates that need no SCF to be right:
//   (1) M is unitary in the overlap metric: M^H S_{k'} M == S_k, for EVERY op of the group, at a general k (the whole
//       group then moves k, so every target block is a different one);
//   (2) it is a REPRESENTATION, phases included: M(g2; k') M(g1; k) == M(g2 g1; k), with g2 g1 = {W2 W1 | W2 tau1 + tau2};
//   (3) an op that is NOT a symmetry of the cell is refused.
// A non-symmorphic group (diamond, rutile) makes the LMultiplet images wrap by lattice vectors t, so the Bloch phase
// e^{-2 pi i k'.t} is exercised; Cartesian AND spherical (the view) LMultiplets.
namespace
{
using qchem::Symmetry::SymOp;
namespace SL3=qchem::Symmetry::Lattice_3D;

double MaxAbs(const mat_t<dcmplx>& A)
{
    double m=0; for (size_t i=0;i<A.rows();i++) for (size_t j=0;j<A.columns();j++) m=qchem::NanMax(m, std::abs(A(i,j))); return m;
}

void OrbitalImageGate(const UnitCell& cell, const std::vector<SL3::AtomSite>& sites, std::shared_ptr<const Real_BS> mol,
                      const ivec3_t& N, const ivec3_t& kIndex, size_t expectedOps, const char* tag)
{
    const SL3::SpaceGroup sg=SL3::SpaceGroup::Detect(cell.GetCellMatrix(), sites);
    const std::vector<SymOp>& ops=sg.Ops();
    ASSERT_EQ(ops.size(), expectedOps) << tag;

    std::map<std::array<int,3>, std::unique_ptr<GPW_IBS>> blocks;    // one block per mesh index, built on demand
    auto block=[&](const rvec3_t& kFrac)->const GPW_IBS&
    {
        std::array<int,3> m;
        const double kf[3]={kFrac.x*N.x, kFrac.y*N.y, kFrac.z*N.z};
        const int    nn[3]={N.x, N.y, N.z};
        for (int a=0;a<3;a++)
        {
            m[a]=int(std::lround(kf[a]));
            EXPECT_NEAR(kf[a], double(m[a]), 1e-9) << tag << ": the image k must lie on the mesh";
            m[a]=((m[a]%nn[a])+nn[a])%nn[a];
        }
        auto& b=blocks[m];
        if (!b) b=std::make_unique<GPW_IBS>(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), N, ivec3_t(m[0],m[1],m[2]), mol, std::make_shared<qcMesh::RasterGridRegistry>());
        return *b;
    };
    auto S=[](const GPW_IBS& b){ return mat_t<dcmplx>(static_cast<const Complex_OIBS&>(b).MakeOverlap()); };

    const GPW_IBS& bk=block(rvec3_t(double(kIndex.x)/N.x, double(kIndex.y)/N.y, double(kIndex.z)/N.z));
    const rvec3_t k=SL3::Getk(bk.GetSymmetry());
    const mat_t<dcmplx> Sk=S(bk);
    const double scale=MaxAbs(Sk);

    // (1) S-unitarity, every op.
    double worst=0.0;
    for (const auto& g : ops)
    {
        const mat_t<dcmplx> M=bk.OrbitalImage(g);
        const mat_t<dcmplx> R=blazem::ctrans(M)*S(block(SL3::ImageOfK(g, k)))*M-Sk;
        worst=std::max(worst, MaxAbs(R));
    }
    std::cout << "[orbital image " << tag << "] |ops|=" << ops.size() << " k=" << k << " n=" << Sk.rows() << " blocks=" << blocks.size()
              << "  max|M^H S_k' M - S_k|=" << worst << " (scale " << scale << ")" << std::endl;
    EXPECT_LT(worst, 1e-11*scale) << tag << ": the orbital image must be unitary in the overlap metric";

    // (2) the representation property, phases included: every g2 after one fixed non-symmorphic g1 (if any).
    size_t i1=0;
    for (size_t o=0;o<ops.size();o++) if (ops[o].tau*ops[o].tau>1e-12) {i1=o; break;}
    const SymOp& g1=ops[i1];
    const mat_t<dcmplx> M1=bk.OrbitalImage(g1);
    const GPW_IBS& bk1=block(SL3::ImageOfK(g1, k));
    double worstRep=0.0;
    for (const auto& g2 : ops)
    {
        const SymOp g21{g2.W*g1.W, g2.W*g1.tau+g2.tau};
        const mat_t<dcmplx> lhs=bk1.OrbitalImage(g2)*M1;
        worstRep=std::max(worstRep, MaxAbs(mat_t<dcmplx>(lhs-bk.OrbitalImage(g21))));
    }
    EXPECT_LT(worstRep, 1e-12) << tag << ": M(g2;k') M(g1;k) must equal M(g2 g1;k)";

    // (3) a non-symmetry is refused.
    const SymOp shift{ops[0].W, rvec3_t(0.1,0.0,0.0)};
    EXPECT_THROW(bk.OrbitalImage(shift), std::runtime_error) << tag;
}
} // anon

TEST(GPW, OrbitalImage_SiDiamond_Cartesian_GeneralK)
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    std::shared_ptr<const Real_BS> mol=MakeBasis(cell);
    OrbitalImageGate(cell, {{14,{0,0,0}},{14,{0.25,0.25,0.25}}}, mol, ivec3_t(4,4,4), ivec3_t(1,2,0), 48, "diamond Si");
}

//! Rutile beta-MnO2 (P4_2/mnm, 16 ops, half with the (1/2,1/2,1/2) glide): Mn d LMultiplets, Cartesian and on the spherical view.
TEST(GPW, OrbitalImage_RutileMnO2_CartesianAndSpherical_GeneralK)
{
    UnitCell cell=BravaisCell(Bravais::TetragonalP, {.a=8.31, .c=5.42});
    const double u=0.305;
    const std::vector<rvec3_t> f={{0,0,0},{0.5,0.5,0.5},{u,u,0},{0.5+u,0.5-u,0.5},{0.5-u,0.5+u,0.5},{1-u,1-u,0}};
    std::vector<SL3::AtomSite> sites;
    for (size_t a=0;a<f.size();a++)
    {
        const int Z = a<2 ? 25 : 8;
        cell.AddAtom(Z, f[a]);
        sites.push_back({Z, f[a]});
    }
    std::shared_ptr<const Real_BS> cart(
        BasisSet::Gaussian::Factory(BasisSetData::VALENCE_LOWQ_SR, &cell,
                                    BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    OrbitalImageGate(cell, sites, cart, ivec3_t(4,4,4), ivec3_t(1,2,1), 16, "rutile MnO2 Cartesian");
    OrbitalImageGate(cell, sites, BasisSet::Gaussian::PG_Spherical::MakeSphericalLatticeView(cart),
                     ivec3_t(4,4,4), ivec3_t(1,2,1), 16, "rutile MnO2 spherical");
}

//! Rutile TiO2 (the hp.x oracle cell) on the basis its decks run: valence_lowq_tm.bsd (not a registered BasisSetData).
TEST(GPW, OrbitalImage_RutileTiO2_CartesianAndSpherical_GeneralK)
{
    UnitCell cell=BravaisCell(Bravais::TetragonalP, {.a=8.681591, .c=5.591509});
    const double u=0.3057;
    const std::vector<rvec3_t> f={{0,0,0},{0.5,0.5,0.5},{u,u,0},{0.5+u,0.5-u,0.5},{0.5-u,0.5+u,0.5},{1-u,1-u,0}};
    std::vector<SL3::AtomSite> sites;
    for (size_t a=0;a<f.size();a++)
    {
        const int Z = a<2 ? 22 : 8;
        cell.AddAtom(Z, f[a]);
        sites.push_back({Z, f[a]});
    }
    std::shared_ptr<const Real_BS> cart(
        BasisSet::Gaussian::FactoryFromFile("valence_lowq_tm.bsd", &cell,
                                            BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    OrbitalImageGate(cell, sites, cart, ivec3_t(4,4,4), ivec3_t(1,2,1), 16, "rutile TiO2 Cartesian");
    OrbitalImageGate(cell, sites, BasisSet::Gaussian::PG_Spherical::MakeSphericalLatticeView(cart),
                     ivec3_t(4,4,4), ivec3_t(1,2,1), 16, "rutile TiO2 spherical");
}

// The static PP matrices carry over too: KB and the short-range local field, M^H V_{k'} M == V_k for every op (Γ and an X
// point).  What localised the 2026-10-27 converged-Fock asymmetry to the XC numerics (doc/OpenWork.md §3).
TEST(GPW, OrbitalImage_SiDiamond_PPMatricesCarryOver)
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    std::shared_ptr<const Real_BS> mol=MakeBasis(cell);
    const auto gth=Pseudopotential::GetGTH("Si","LDA",4);
    const SL3::SpaceGroup sg=SL3::SpaceGroup::Detect(cell.GetCellMatrix(), {{14,{0,0,0}},{14,{0.25,0.25,0.25}}});
    const ivec3_t N(2,2,2);
    std::map<std::array<int,3>, std::unique_ptr<GPW_IBS>> blocks;
    auto block=[&](const rvec3_t& k)->GPW_IBS&
    {
        std::array<int,3> m={int(std::lround(k.x*2)), int(std::lround(k.y*2)), int(std::lround(k.z*2))};
        for (int& x : m) x=((x%2)+2)%2;
        auto& b=blocks[m];
        if (!b) b=std::make_unique<GPW_IBS>(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), N, ivec3_t(m[0],m[1],m[2]), mol, std::make_shared<qcMesh::RasterGridRegistry>());
        return *b;
    };
    for (const rvec3_t k : {rvec3_t(0,0,0), rvec3_t(0.5,0,0)})
    {
        GPW_IBS& bk=block(k);
        const mat_t<dcmplx> K(bk.MakeProjectorMatrix(&cell, gth.nonlocal));
        const mat_t<dcmplx> L(bk.MakeSpeciesFieldMatrix(&cell, gth.local, qchem::BasisSet::FieldRange::Short, nullptr));
        double dK=0, dL=0;
        for (const SymOp& g : sg.Ops())
        {
            GPW_IBS& bp=block(SL3::ImageOfK(g, k));
            const mat_t<dcmplx> M=bk.OrbitalImage(g);
            const mat_t<dcmplx> Kp(bp.MakeProjectorMatrix(&cell, gth.nonlocal));
            const mat_t<dcmplx> Lp(bp.MakeSpeciesFieldMatrix(&cell, gth.local, qchem::BasisSet::FieldRange::Short, nullptr));
            dK=std::max(dK, MaxAbs(mat_t<dcmplx>(blazem::ctrans(M)*Kp*M-K)));
            dL=std::max(dL, MaxAbs(mat_t<dcmplx>(blazem::ctrans(M)*Lp*M-L)));
        }
        std::cout << "[PP image] k=" << k << " max dKB=" << dK << " (scale " << MaxAbs(K) << ")  max dVshort=" << dL
                  << " (scale " << MaxAbs(L) << ")" << std::endl;
        EXPECT_LT(dK, 1e-12*MaxAbs(K)) << "KB at k=" << k;
        EXPECT_LT(dL, 1e-12*MaxAbs(L)) << "V_short at k=" << k;
    }
}

// THE RIGOROUS HALF of the grid accuracy target (doc/GridEpsilonPlan.md §1, ruled 2026-10-31: isolated from the heuristic eta):
// L(eps) is the root L > n of S L^n e^{-L} = eps -- NOT the bare ln(S/eps), which under-sizes every raster by ~7 units of x at 1e-5.
// Hand values: M2b's table (§5) for the fitted tails at eps = 1e-4 / 1e-5 / 1e-6 / 1e-7.
TEST(GridAccuracy, TheAliasExponentIsTheRootOfTheFittedTail)
{
    using namespace qchem::BasisSet::Gaussian;
    const double eps[]={1e-4,1e-5,1e-6,1e-7};
    const double Lv[]={18.9,21.6,24.2,26.8}, Lr[]={16.6,19.4,22.0,24.7};   // §5 M2b, 3 digits (22.1 there was a hand-rounding: the root is 22.045)
    for (int i=0;i<4;i++)
    {
        const double v=kVlocLongTail.Exponent(eps[i]), r=kDensityTail.Exponent(eps[i]);
        EXPECT_NEAR(v, Lv[i], 0.05) << "V_long at eps " << eps[i];
        EXPECT_NEAR(r, Lr[i], 0.05) << "density at eps " << eps[i];
        EXPECT_NEAR(kVlocLongTail.Bound(v)/eps[i], 1.0, 1e-10) << "the root solves the tail equation";
        EXPECT_NEAR(kDensityTail.Bound(r)/eps[i], 1.0, 1e-10);
        EXPECT_GT(v, kVlocLongTail.n) << "the DECREASING branch";
        EXPECT_GT(v, std::log(kVlocLongTail.S/eps[i])+5.0) << "the x^3 prefactor costs ~7 units of x over the bare form";
    }
    EXPECT_THROW(kVlocLongTail.Exponent(10.0), std::invalid_argument) << "above the tail's maximum: no raster is needed";
    EXPECT_THROW(kVlocLongTail.Exponent(0.0),  std::invalid_argument);
    // eta = delivered/bound <= 1 (M2c): a term meets eps when eta*Bound(x) <= eps, so the calibrated x is L(eps/eta) -- LOOSER.
    GridAccuracy a(1e-6, {.eta=AccuracyCalibration{.vlocLong=0.1}});
    EXPECT_NEAR(a.Calibrated(kVlocLongTail,a.cal.eta->vlocLong), kVlocLongTail.Exponent(1e-5), 1e-12) << "the calibration is L(eps/eta), nothing else";
    EXPECT_LT(a.Calibrated(kVlocLongTail,a.cal.eta->vlocLong), a.Rigorous(kVlocLongTail)) << "a measured eta < 1 can only loosen the raster";
    EXPECT_EQ(a.Calibrated(kDensityTail,1e-6), kDensityTail.n) << "eps/eta above the tail's maximum: the floor";
    EXPECT_THROW(a.Calibrated(kDensityTail,2.0), std::invalid_argument) << "eta > 1 would claim the bound is optimistic";
    EXPECT_NE(a.Describe(GPWTolerances{}).find("MEASURED"), std::string::npos) << "the XC raster is never presented as rigorous";
}

// C2 step 3's HEURISTIC step and the derivations around it (doc/GridEpsilonPlan.md §1): a term that delivered d at x fixes its own scale
// under the rigorous shape and demands the root of C x^3 e^{-x} = target -- beyond its x, and nothing when it already meets the target;
// a STATED calibration writes L(eps/eta) per term (XC follows the density: no bound of its own); the target is eps per atom on an energy
// run and per matrix element on a geometry run.
TEST(GridAccuracy, ThePilotDemandSolvesTheMeasuredTail)
{
    using namespace qchem::BasisSet::Gaussian;
    EXPECT_EQ(GridAccuracy::MeasuredDemand(1e-6, 4.2, 1e-5), 0.0) << "a term inside its target demands nothing";
    for (double xRun : {4.2, 6.56, 12.0})
        for (double d : {1e-4, 9.2e-2})
        {
            const double x=GridAccuracy::MeasuredDemand(d, xRun, 1e-5);
            const double C=d/(std::pow(xRun,3.0)*std::exp(-xRun));
            EXPECT_GT(x, xRun) << "an over-target term needs a FINER raster";
            EXPECT_NEAR(C*std::pow(x,3.0)*std::exp(-x)/1e-5, 1.0, 1e-9) << "the demand solves C x^3 e^{-x} = target";
        }
    // M2c NaF Gamma SR2, Hartree on max|dH| (9.2e-2 Ha at x 4.20): the projected geometry-run demand, x ~ 17.6.
    EXPECT_NEAR(GridAccuracy::MeasuredDemand(9.2e-2, 4.20, 1e-5), 17.6, 0.1);
    EXPECT_THROW(GridAccuracy::MeasuredDemand(1e-3, 4.0, 0.0), std::invalid_argument);

    GridAccuracy a(1e-5, {});
    EXPECT_THROW(a.Stated(GPWTolerances{}), std::logic_error) << "no stated calibration: the run self-calibrates";
    a.cal.eta=AccuracyCalibration{.vlocLong=1.0, .density=1.0};
    const GPWTolerances t=a.Stated(GPWTolerances{});
    EXPECT_NEAR(t.rasterX,     kDensityTail.Exponent(a.eps),  1e-12);
    EXPECT_NEAR(t.vlocRasterX, kVlocLongTail.Exponent(a.eps), 1e-12);
    EXPECT_EQ(t.xcRasterX, t.rasterX) << "the XC raster has no bound of its own";
    EXPECT_THROW(GridAccuracy(0.0, {}), std::invalid_argument) << "no target is EXPLICIT (NoTarget), never a zero eps";
    EXPECT_FALSE(GridAccuracy::NoTarget({}).HasTarget());
}

// C2 step 3's SIZING: a stated demand x is DELIVERED by every raster (the finest density level, L0 for the XC, V_long's own ladder), and
// x = 0 is the ball's own raster, bit for bit (2m+1 per axis) the plane-wave policy's grid.  The grid audit asserts the same (it throws).
TEST(GPW, RasterDemandIsDelivered)
{
    namespace rpt=qchem::report;
    const double a=10.0;
    UnitCell cell(a);
    cell.AddAtom(14,{0.5,0.5,0.5});
    std::shared_ptr<const Real_BS> mol = MakeBasis(cell);
    const auto gth=Pseudopotential::GetGTH("Si","LDA",4);
    for (double x : {0.0, 9.0, 21.6})
    {
        GPWTolerances t; t.rasterX=x; t.vlocRasterX=x+3.0; t.xcRasterX=x+1.0;
        const auto ladder=BasisSet::Gaussian::MakeRasterLadder(cell, *mol, {.densityEcut=-1.0, .tol=t}, std::make_shared<qcMesh::RasterGridRegistry>(),
                                                               BasisSet::Gaussian::LocalPPSharpness(cell, gth.local));
        GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0)), mol, ladder, BasisSet::Gaussian::MakeLatticeScreener(true, BasisSet::Gaussian::DensityEps(t)), nullptr, BasisSet::Gaussian::CellImages::Periodic, {}, t);
        const auto& ev=gpw;
        (void)ev.MakeLocalPPLong(&cell, gth.local, *ev.RasterLadder());   // the term runs on the ladder it was sized for (a mismatch throws)
        const auto got=ladder->DeliveredRasterExponents();
        if (x==0.0)
        {
            const ivec3_t N=ev.DensityGrid().FFTGrid();
            const ivec3_t B=BasisSet::PlaneWave::PW_Evaluator(ev.DensityGrid().Recip(), rvec3_t(0,0,0), ev.DensityGrid().Ecut(),
                                                                  BasisSet::PlaneWave::RasterPolicy::BallOnly).FFTGrid();
            EXPECT_TRUE(N.x==B.x && N.y==B.y && N.z==B.z) << "x = 0 is the ball's own raster";
            continue;
        }
        EXPECT_GE(got.density,  t.rasterX*(1.0-1e-9))     << "the finest density level at x="<<x;
        EXPECT_GE(got.xcL0,     t.xcRasterX*(1.0-1e-9))   << "L0 at the XC demand, x="<<x;
        if (got.vlocLong>0.0) EXPECT_GE(got.vlocLong, t.vlocRasterX*(1.0-1e-9)) << "V_long's own ladder, x="<<x;
        EXPECT_LT(got.density, 2.0*t.rasterX) << "sized TO the demand, not far past it (the 5-smooth menu is the only padding)";
    }
}


// THE TOLERANCES' CACHE-KEY FRAGMENT IS EXACT (lane H 2026-11-12): the GPW tensors were keyed on Describe(), a banner line at 6
// significant digits, so two derived vlocEps agreeing there shared every cached tensor.  KeyFragment: equal iff operator==.
TEST(GPWTolerancesKey, AFieldAnUlpApartKeysApart)
{
    GPWTolerances a;
    a.vlocEps=1.234567891e-6; a.vlocEpsRigorous=4.9e-6; a.vlocRoutingEta=0.25;
    GPWTolerances b=a;
    EXPECT_EQ(a.KeyFragment(), b.KeyFragment());
    b.vlocEps=std::nextafter(a.vlocEps, 1.0);
    EXPECT_FALSE(a==b);
    EXPECT_NE(a.KeyFragment(), b.KeyFragment()) << "vlocEps an ulp apart";
    EXPECT_EQ(a.Describe(), b.Describe()) << "(the banner line cannot tell them apart -- which is why it is not the key)";
    GPWTolerances c=a; c.mgridEcuts={10.0, std::nextafter(20.0, 0.0)};
    GPWTolerances d=a; d.mgridEcuts={10.0, 20.0};
    EXPECT_NE(c.KeyFragment(), d.KeyFragment()) << "mgridEcuts an ulp apart";
}

// OOD-SOLID V-SCREENER-ON-BASIS: the collocation screener is INJECTED (the setup builds it from its RunPolicy), so a block refuses
// none and one off its own floor (the box task list is enumerated at densityEps; a screener elsewhere wants boxes it never built).
TEST(GPW, AnInjectedScreenerMustBeGivenAndSitAtTheBlocksFloor)
{
    UnitCell cell(10.0);
    cell.AddAtom(14,{0.5,0.5,0.5});
    std::shared_ptr<const Real_BS> mol = MakeBasis(cell);
    const GPWTolerances t;
    const auto irrep=Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0));
    auto make=[&](std::shared_ptr<const BasisSet::Gaussian::LatticeScreener> s)
    { return GPW_IBS(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), irrep, mol, BasisSet::Gaussian::GpwFallbackRaster{}, std::move(s), nullptr,
                     BasisSet::Gaussian::CellImages::Periodic, {}, t); };
    EXPECT_THROW((void)make(nullptr), std::invalid_argument)                                                   << "no screener";
    EXPECT_THROW((void)make(BasisSet::Gaussian::MakeLatticeScreener(true, 100.0*BasisSet::Gaussian::DensityEps(t))), std::invalid_argument) << "off the floor";
    EXPECT_NO_THROW((void)make(BasisSet::Gaussian::MakeLatticeScreener(true,  BasisSet::Gaussian::DensityEps(t))))                  << "the qchem default";
    EXPECT_NO_THROW((void)make(BasisSet::Gaussian::MakeLatticeScreener(false, BasisSet::Gaussian::DensityEps(t))))                  << "CP2K's geometry-only rule";
}

// A GPW FIT REFUSES A STATED FFT RASTER (GridOwnershipDesign S4a): its raster is the LADDER's answer (densityEcut / the ε pilot), so a stated
// division count is plane-wave only.  Both factories refuse, naming basis.fftGrid; an unstated recipe builds as before.
TEST(GPW, FitFactoriesRefuseAStatedFFTRaster)
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14,{0,0,0});
    cell.AddAtom(14,{0.25,0.25,0.25});
    std::shared_ptr<const Real_BS> mol=MakeBasis(cell);
    GpwTestBlock gpw(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(1,1,1), ivec3_t(0,0,0), mol,
                std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut*/6.0);
    const ivec3_t N(24,24,24);
    auto refusal=[](auto&& make) -> std::string
    {
        try { make(); } catch (const std::invalid_argument& e) { return e.what(); }
        return "";
    };
    const std::string cd =refusal([&]{ std::unique_ptr<const BasisSet::cFIT_CD_ABS> f(gpw.CreateCDFitBasisSet (&cell, {.raster={.statedFFT=N}})); });
    const std::string vxc=refusal([&]{ std::unique_ptr<const BasisSet::cFIT_SF_ABS> f(gpw.CreateVxcFitBasisSet(&cell, {.raster={.statedFFT=N}})); });
    EXPECT_NE(cd.find("plane-wave only"),  std::string::npos) << "the CD factory refuses a stated raster: " << cd;
    EXPECT_NE(vxc.find("plane-wave only"), std::string::npos) << "the Vxc factory refuses a stated raster: " << vxc;
    EXPECT_NE(cd.find("basis.fftGrid"),    std::string::npos) << "naming the deck key: " << cd;
    std::unique_ptr<const BasisSet::cFIT_CD_ABS> unstated(gpw.CreateCDFitBasisSet(&cell, {}));
    EXPECT_TRUE(unstated) << "an unstated raster builds on the ladder's density grid, as before";
}
