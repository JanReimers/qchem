// File: IntegrationTests/GPW/MnO.C  MnO rocksalt AFM-II -- the magnetic transition-metal cell (rhombohedral 2-f.u., Mn +/-m, O); SEED-LEVEL gates only, the campaign run is CLIapps/gpwprobe mno.
//
// THE GRID (doc/TestSuitePlan.md §3): TEST(<Basis>_<Material>, <k>_[Grid]_[Fit]_[Sym]_[Spin]_[Occ]_[Machinery]_[Ansatz]_[Seed]_<Claim>)
// -- axis tokens in fixed order, the facade's defaults elided (k always named); the claim is CP2K (oracle anchor),
// Anchor (did-E-move), eq<Token> (a ONE-axis twin: this point equals the same point with that axis moved) or a
// property verb.  Tests are laid out in axis order.  `scripts/testgrid` renders the coverage table from these names.
//
//   GPW_MnO.Γ_Pol_SeedMirror
//   GPW_MnO.Γ_Becke_Pol_SeedVxcMirror
//   GPW_MnO.Γ_Shub_Pol_SeedDecoration
//   GPW_MnO.Γ_Shub_Pol_SeedReadsTheStatedOrdering
//   GPW_MnO.Γ_Shub_Pol_Smear_Anchor_Long      (LONG: ~2.5 min; `ctest -L long` -- the converged AFM-II gate)
//   GPW_MnO.Γ_Becke_U_LMult_Shub_Pol_Smear_CP2K_Long      (LONG: two ~6 min arms; the manifold-averaged DFT+U oracle gate, VA span)
//   GPW_MnO.Γ_Uni_Shub_Pol_Smear_CP2K_Long    (LONG: two ~7 min arms; FM - AFM-II against CP2K on its own model: VA, uniform XC)

#include "gtest/gtest.h"
#include <memory>
#include <optional>
#include <vector>
#include <cmath>
#include <cstdlib>   // std::getenv/std::atof (the NaF mixing-tuning env knobs)
#include <complex>
#include <cstdio>
#include <fstream>   // /proc/self/statm (the RSS breadcrumb bisect)
#include <stdexcept>
#include <algorithm>
#include <functional>
#include <string>
#include <iomanip>      // setprecision (the order-parameter trajectory line)
#include <filesystem>    // the deck run's scratch directory
#include <nlohmann/json.hpp>  // the deck the AFM arm is run from
#include "forward.H"          // BandsTests: the band gate's door to the run's own basis and Hamiltonian at the converged D

import qchem.Tests.PW_Fields;   // LooseBlocks: the orbital set of a hand-built block
import qchem.Structure;                          // Molecule, Atom
import qchem.Constants;   // π
import qchem.SCFCap;                             // IterationBudget: the convergence PANEL's budget (doc/SCFRobustnessPlan.md §4)
import qchem.UnitCell;                           // UnitCell, FCCUnitCell
import qchem.Matrix3D;                           // Matrix3D<double> (the rhombohedral AFM-II cell matrix)
import qchem.Lattice_3D.Imposition;              // CrystalImposition (the groups of the mesh and of the density)
import qchem.Lattice_3D;                         // Lattice_3D
import qchem.BasisSet;                           // Complex_BS, Real_BS
import qchem.BasisSet.Orbital_1E_IBS;            // Complex_OIBS (the overlap-spectrum diagnostic)
import qchem.BasisSet.PlaneWave.PlaneWave_IBS;   // PlaneWave_IBS (the seed's CD fit basis)
import qchem.BasisSet.Lattice.BasisSet;       // GPWFactory (the GPW basis container)
import qchem.BasisSet.Gaussian.Point.Factory;          // Gaussian::Factory, BasisSetData/Engine/Angular
import qchem.BasisSet.Gaussian.Lattice.SphericalLatticeView;  // MakeSphericalLatticeView (GPW_SPHERICAL=1)
import qchem.Outcome;                           // Outcome<Converged,SCFFailure> -- the facade's result
import qchem.SolidCalculation;                    // the NAMED periodic facade (Step 4 3/3)
import qchem.Deck;                            // deck::Run -- the AFM arm below is run FROM A DECK (D-ENV step 6d.3)
import qchem.Tests.FixedD;                       // the fixed-D probe (IntegrationTests/GPW/FixedD.C): a vendored state checked with no SCF
import qchem.Tests.Panel;                        // the convergence PANEL's deck runner (doc/SCFRobustnessPlan.md §4)
import qchem.Tests.GPW_Harness;                   // THE HARNESS (IntegrationTests/GPW/Harness.C): Materials cells, gates, recipes, the XC probes
import qchem.Materials;                           // Materials::Get -- the cells come from src/Structure/Data/materials.json (row MD)
import qchem.ChargeDensity.DensitySampler;  // the XC sampling engine (its own module
                                                  // since 2026-09-08; .Internal. modules are
                                                  // never re-exported, so name it directly)
import qchem.BasisSet.G_FieldEvaluator;           // G_RasterTransform -- the uniform probe's own point count
import qchem.Mesh.Angular;                        // MakeAngular (the rotated-Lebedev bond-angle probe)
import qchem.Mesh.XCPolicy;                       // BeckeXCParams (the +U oracle recipe states the Becke kind)
import qchem.Hamiltonian.Internal.SlaterExchange; // SlaterExchange (Dirac exchange, for the Becke XC gate)
import qchem.Hamiltonian.Internal.VWN_Correlation;// VWN_Correlation (VWN5, for the Becke XC gate)
import qchem.Mesh;                                // qcMesh::MeshParams / UnitCellKind (the Becke XC quadrature)
import qchem.Mesh.XCPolicy;                       // BeckeXCParams / QuadratureMeshSharpness (the grid calibrations)
import qchem.SCFIterator;                        // cSCFIterator, SCFParams
import qchem.SCFParams;                          // SCFParams
import qchem.ChargeDensity.Seed;                 // SeedStrategy
import qchem.SCFAccelerator.Factory;              // the PUBLIC complex accelerator door (Step 4)
import qchem.WaveFunction;                       // cWaveFunction (the converged state)
import qchem.Energy;                             // EnergyBreakdown
import qchem.Symmetry.Irrep;                     // Irrep
import qchem.Reporting;                          // report:: -- bracket the GPW run so grids/basis sections land
import qchem.Symmetry.Spin;                      // Spin
import qchem.LASolver;                           // qchem::Ortho (Cholesky | Eigen | SVD -- basis orthogonalisation)
import qchem.BasisSet.Gaussian.Lattice.GPW_IBS;         // GPW_IBS (build a concrete block for the collocation diagnostic)
import qchem.BasisSet.GMap;              // PairProjection<dcmplx> (the collocation weight tensor); SymmetryDefects (§3 diagnostic)
import qchem.ChargeDensity.SeedCD;              // PolarizedSeedCD (the raw spin-SAD seed, for the sublattice gate)               // IrrepCD_Factory/PolarizedCD_Factory (fixed-density probe)
import qchem.Pseudopotential.GTH_Potentials;      // GetGTH, GTH_PP (the PP model, for the matrix-trace probe)
import qchem.Types;
import qchem.Structure.MeshFactory;   // MakeMeshMaker (the GPW block demands its cell's mesh maker, V-MESH-FACTORY §4.4)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)

using namespace qchem;
using BasisSet::Real_BS;
using BasisSet::Complex_BS;
using qchem::BasisSet::Gaussian::BasisSetData;

using namespace qchem::tests::gpw;   // the harness: Materials cells, gates, recipes, probes (IntegrationTests/GPW/Harness.C)


// (PolarizedRunKeepsItsSpin -- the Mn sextet asking for Kerker, 217 s, 27% of the suite -- was DELETED
//  2026-09-15 (doc/TestSuitePlan.md phase 1).  Its claim is a MIXER property: a polarized seed must get a
//  per-channel ρ̃ mixer, never a single-map one.  It is now pinned with no SCF at all by
//  src/ChargeDensity/tests/KerkerMix.C -- PolarizedSeedComposesPerChannel, PolarizedStepMovesEachChannelAtAlpha
//  and the QCHEM_SPINBLIND_KERKER negative control -- in 41 ms.  What else it asserted is covered by
//  GPW_MnBox.Γ_M6_Smear_eqFinite above (same cell, the polarized energy) and GPW_Mn2Box.Γ_Becke_Shub_Pol_Smear_SAD_KeepsOrder
//  below (order SUSTAINED through an SCF).)

// ============================ MnO rocksalt AFM-II (SymmetryUpgradePlan §7 step 7) ============================
// The campaign RUN (RunMnO: the rhombohedral AFM-II cell, the recipe, the anneal schedule, the FM arm and the
// ordering comparison) is CLIapps/gpwprobe's `mno` sub-command since 2026-09-15 (doc/TestSuitePlan.md §8).  What
// stays here are the SEED-LEVEL gates: no SCF, cheap, and the mirror they pin is exact.

// THE RAW SEED of the MnO AFM-II cell: are the two Mn sublattices actually equal and opposite?
//
// One magnetic species on one Wyckoff site means the two Mn are related by the (1/2,1/2,1/2) translation,
// so ANY valid magnetic solution -- seed included -- must have m(Mn1) = -m(Mn2).  Nothing checked that.
// PW_Mn2Box.Γ_Pol_SeedStaggered covers a DIFFERENT cell (simple cubic, 2 Mn, no O, NEUTRAL
// targets) and asserts G-space quantities plus GetTotalSpin()==0; 1/2(m1-m2), the campaign's order
// parameter, is BLIND to the imbalance -- it reads +0.366 for (+0.37,-0.37) and for (0,-0.73) alike.
// Measured 2026-08-11: the density one Fock build downstream of this seed has m1 = -0.0001, m2 = -0.73.
// This test asks whether the seed ITSELF is lopsided, i.e. whether the defect is upstream of the SCF.
// The library holds Mn q7 AND q15 seeds: these direct seed builds name the q7 the MnO_AFM2 cell carries.
static const qchem::ChargeDensity::SeedKey kMnQ7("LDA", {{25,7}});

TEST(GPW_MnO, Γ_Pol_SeedMirror)
{
    const double a=8.40;
    const Material mno=qchem::Materials::Get("MnO_AFM2");   // the rhombohedral AFM-II cell: Mn +m at 0 (the CORNER atom), Mn -m at 1/2, O at 1/4, 3/4
    const std::shared_ptr<UnitCell> cellp=mno.cell;
    UnitCell& cell=*cellp;
    Lattice_3D lat(cell, ivec3_t(1,1,1));

    // The seed the run actually uses: PolarizedSeedCD over this cell, with the IonicSAD targets
    // (Mn2+ => 5 of the q7 valence, O2- => 8 of the q6).  Built directly -- no SCF, no Hamiltonian.
    qchem::BasisSet::PlaneWave::PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(), ivec3_t(1,1,1), ivec3_t(0,0,0), 4.0);
    qcMesh::RasterGridRegistry ownGrids;   // the test is its own point: its fits' r-grid objects come from here (S3b)
    std::shared_ptr<const BasisSet::cFIT_CD_ABS> fb(pw.CreateCDFitBasisSet(&cell, {.raster={.grids=&ownGrids}}));
    const std::vector<int> ionic{5,5,8,8};   // per site: Mn2+ Mn2+ O2- O2-
    qchem::ChargeDensity::PolarizedSeedCD seedCD(fb, cell, kMnQ7, ionic);
    const auto* up=seedCD.GetChannel(Spin::Up);
    const auto* dn=seedCD.GetChannel(Spin::Down);

    // A bare seed has no Hamiltonian to ask for Becke site moments, so integrate m(r) over a sphere on each
    // Mn, by a midpoint product rule.  2 bohr holds the d NLManifold and stays well inside the Mn-O distance, and
    // the same offsets on both sites keep the translation exact.
    const rvec3_t rMn1(0,0,0), rMn2(a,a,a);   // A*(1/2,1/2,1/2) = a(1,1,1)
    auto sphereMoment=[&](const rvec3_t& c)
    {
        const int nr=32, nt=12, np=24;
        const double R=2.0, dr=R/nr, dc=2.0/nt, dp=2*π/np;
        double m=0;
        for (int i=0;i<nr;i++) for (int j=0;j<nt;j++) for (int k=0;k<np;k++)
        {
            const double r=(i+0.5)*dr, ct=-1+(j+0.5)*dc, st=std::sqrt(1-ct*ct), ph=(k+0.5)*dp;
            const rvec3_t p=c+r*rvec3_t(st*std::cos(ph), st*std::sin(ph), ct);
            m+=((*up)(p)-(*dn)(p))*r*r*dr*dc*dp;
        }
        return m;
    };
    const double m1=sphereMoment(rMn1), m2=sphereMoment(rMn2);
    std::cout << "[seed probe] m1=" << m1 << " m2=" << m2 << " m1+m2=" << m1+m2
              << "  N_up=" << up->GetTotalCharge() << " N_dn=" << dn->GetTotalCharge() << std::endl;

    EXPECT_NEAR(up->GetTotalCharge(), dn->GetTotalCharge(), 1e-8) << "the AFM seed carries no NET moment";
    EXPECT_GT(std::abs(m1), 3.0) << "the + sublattice must actually be polarized";   // measured 4.59 e of Mn2+'s 5
    EXPECT_GT(std::abs(m2), 3.0) << "the - sublattice must actually be polarized";
    EXPECT_NEAR(m1+m2, 0.0, 1e-9*std::abs(m1))                                        // measured 9e-16
        << "the two sublattices are related by a lattice translation: m1 must equal -m2";

    // THE MIRROR RELATION EVERYWHERE, not just at the two nuclei.  The AFM seed satisfies
    // rho_up(r) = rho_dn(r + t) with t = A*(1/2,1/2,1/2) = (a,a,a) at EVERY r, by construction.  Probed
    // here at points that straddle the CELL BOUNDARY, because that is where the Becke XC mesh wraps its
    // points into the home cell (kpt = r - A*n0) and where a real-space evaluation built from per-atom
    // recentred radials WITHOUT periodic images would pick up the wrong atom -- which, the two Mn carrying
    // OPPOSITE spins, swaps the channels rather than merely losing density.  That failure is invisible to
    // the grid-charge check (rho_up+rho_dn is untouched; only rho_up-rho_dn flips) and it is exactly the
    // observed symptom: the corner atom's moment dies while the mesh integrates the total to 1e-5.
    struct P { const char* what; rvec3_t r; };
    const std::vector<P> probes = {
        {"inside, +x of Mn1",        rvec3_t( 0.7, 0.0, 0.0)},
        {"OUTSIDE the cell, -x",     rvec3_t(-0.7, 0.0, 0.0)},   // physically beside Mn1; wraps
        {"OUTSIDE the cell, -xyz",   rvec3_t(-0.5,-0.5,-0.5)},
        {"far tail, -2 bohr",        rvec3_t(-2.0, 0.0, 0.0)},
    };
    for (const auto& p : probes)
    {
        const rvec3_t rt = p.r + rvec3_t(a,a,a);                  // the mirror partner
        const double u=(*up)(p.r), d=(*dn)(rt);
        std::cout << "[mirror] " << p.what << ": rho_up(r)=" << u << "  rho_dn(r+t)=" << d
                  << "  diff=" << u-d << std::endl;
        EXPECT_NEAR(u, d, 1e-6*std::max(1.0,std::abs(u)))
            << "AFM mirror broken at " << p.what << ": the seed is not properly periodic there";
    }

    // THE BATCH OVERLOAD vs THE SINGLE-POINT ONE.  Everything above used operator()(rvec3_t).  The XC mesh
    // samples a MATRIX-FREE seed through the BATCHED operator()(rvec3vec_t) instead -- SinglesDensitySampler::RhoPol
    // takes its SpinResolved_CD branch for exactly this density -- so the batch path is what the first Fock
    // build actually sees, and nothing has ever checked the two agree.  They must, pointwise.
    rvec3vec_t batch(2*probes.size());
    for (size_t i=0;i<probes.size();++i) { batch[i]=probes[i].r; batch[probes.size()+i]=probes[i].r+rvec3_t(a,a,a); }
    const rvec_t bu=(*up)(batch), bd=(*dn)(batch);
    ASSERT_EQ(bu.size(), batch.size());
    for (size_t i=0;i<batch.size();++i)
    {
        const double su=(*up)(batch[i]), sd=(*dn)(batch[i]);
        std::cout << "[batch] r=(" << batch[i].x << "," << batch[i].y << "," << batch[i].z << ")"
                  << " up: batch=" << bu[i] << " single=" << su << " d=" << bu[i]-su
                  << " | dn: batch=" << bd[i] << " single=" << sd << " d=" << bd[i]-sd << std::endl;
        EXPECT_NEAR(bu[i], su, 1e-6*std::max(1.0,std::abs(su))) << "UP batch != single at probe " << i;
        EXPECT_NEAR(bd[i], sd, 1e-6*std::max(1.0,std::abs(sd))) << "DN batch != single at probe " << i;
    }
}


// THE v_xc SUBLATTICE MIRROR ON THE XC MESH -- the SymmetryUpgradePlan "NEXT ACTION" probe (2026-08-11).
// By elimination (seed, Becke weights, Kinetic/Vloc/Vnl, Phi tables all exonerated) the first-Fock-build
// mirror break must live in v_xc -- yet a pointwise LSDA functional "cannot" be site-dependent.  This probe
// resolves the contradiction by testing what the Fock build ACTUALLY consumes: the channel rasters
// SinglesDensitySampler::RhoPol hands the spin-native XC term, at the mesh's own points.  The mesh stores its
// points WRAPPED into the home cell (kpt = r - A*n0, MakePeriodicBeckeMesh) -- so a valid seed must satisfy
// rho_up(p_g) = rho_dn(p_g + t) with t = A*(1/2,1/2,1/2) AT EVERY STORED POINT, and (v_xc being pointwise
// in the channel pair) v_xc^up(p_g) = v_xc^dn(p_g + t).  The two Mn blocks' grids are exact t-translates of
// each other (same radial x angular template), so every point's mirror partner is itself a mesh point --
// found here by hashing wrapped fractional coordinates, no interpolation anywhere.
//
// WHY THE SEED GATE ABOVE COULD PASS WHILE THIS FAILS: its probe points sit within ~2 bohr of a HOME atom,
// where SeedCD's real-space rho(r) = Sum_atoms rho_atom(|r-R|) -- a sum with NO LATTICE IMAGES -- is
// dominated by an atom it actually contains.  A WRAPPED mesh point near a cell face reads its density from
// an IMAGE of an atom (for the CORNER Mn, 7 of the 8 octants of its density hump belong to images), which
// an image-less sum simply does not have.  That is site-specific (the centre Mn2 has no nearby wrapped
// points), a rigid translation changes it (MNO_SHIFT), the uniform raster reproduces it (its corner-region
// points read image density too), and under the AFM staggering the missing hump is the MAJORITY channel of
// exactly one sublattice -- every recorded symptom.
TEST(GPW_MnO, Γ_Becke_Pol_SeedVxcMirror)
{
    const Material mno=qchem::Materials::Get("MnO_AFM2");   // the rhombohedral AFM-II cell: Mn +m at 0 (the CORNER atom), Mn -m at 1/2, O at 1/4, 3/4
    const std::shared_ptr<UnitCell> cellp=mno.cell;
    UnitCell& cell=*cellp;
    Lattice_3D lat(cell, ivec3_t(1,1,1));

    // The seed the run uses (identical to GPW_MnO.Γ_Pol_SeedMirror).
    qchem::BasisSet::PlaneWave::PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(), ivec3_t(1,1,1), ivec3_t(0,0,0), 4.0);
    qcMesh::RasterGridRegistry ownGrids;   // the test is its own point: its fits' r-grid objects come from here (S3b)
    std::shared_ptr<const BasisSet::cFIT_CD_ABS> fb(pw.CreateCDFitBasisSet(&cell, {.raster={.grids=&ownGrids}}));
    const std::vector<int> ionic{5,5,8,8};   // per site: Mn2+ Mn2+ O2- O2-
    qchem::ChargeDensity::PolarizedSeedCD seedCD(fb, cell, kMnQ7, ionic);

    // The run's Becke recipe, shrunk (nR=20, GL-11) -- wrapping is generic, it needs no production density.
    qcMesh::MeshParams mp=qcMesh::BeckeXCParams(20, -1.0, 11);
    auto mesh=std::make_shared<const qcMesh::Mesh>(MakeMesh(cell, mp));
    const rvec3vec_t& P=mesh->Points();
    const size_t N=P.size();
    ASSERT_GT(N, 0u);

    // The channel rasters EXACTLY as the Fock build gets them (RhoPol's SpinResolved_CD seed branch).
    auto engine=SinglesEngineOver(qchem::tests::pw::LooseBlocks<dcmplx>(&pw), {mesh, {}});
    engine->RefreshForDensity(&seedCD, true);
    const rvec_t ru=engine->RhoPol(&seedCD, Spin::Up);
    const rvec_t rd=engine->RhoPol(&seedCD, Spin::Down);

    // Mirror-partner lookup: hash each point's wrapped fractional coords; partner(g) = the mesh index at
    // wrapped(frac(p_g) + (1/2,1/2,1/2)).  Quantized key + 27-neighbour probe rides out wrap roundoff.
    const double q=1e-9;
    auto wrapf=[](rvec3_t f){ f.x-=floor(f.x); f.y-=floor(f.y); f.z-=floor(f.z); return f; };
    std::map<std::tuple<long long,long long,long long>,size_t> at;
    std::vector<rvec3_t> F(N);
    for (size_t g=0; g<N; g++)
    {
        F[g]=wrapf(cell.ToFractional(P[g]));
        at[{llround(F[g].x/q),llround(F[g].y/q),llround(F[g].z/q)}]=g;
    }
    auto partner=[&](size_t g)->long
    {
        const rvec3_t fm=wrapf(F[g]+rvec3_t(0.5,0.5,0.5));
        const long long kx=llround(fm.x/q), ky=llround(fm.y/q), kz=llround(fm.z/q);
        for (long long dx=-1; dx<=1; dx++) for (long long dy=-1; dy<=1; dy++) for (long long dz=-1; dz<=1; dz++)
            if (auto it=at.find({kx+dx,ky+dy,kz+dz}); it!=at.end())
            {
                rvec3_t d=wrapf(F[it->second]-fm+rvec3_t(0.5,0.5,0.5))-rvec3_t(0.5,0.5,0.5);  // min-image
                if (norm(d)<5e-9) return long(it->second);
            }
        return -1;
    };

    // v_xc per point from the channel pair -- the same functionals the spin-native XC term applies, through
    // the same two-channel face.
    qchem::Hamiltonian::SlaterExchange ex(2.0/3.0);
    qchem::Hamiltonian::VWN_Correlation vc;
    auto vxc=[&](double u, double d, const Spin& s)->double
    {
        if (u+d<=1e-12) return 0.0;                       // VWN's r_s/log guard; symmetric, mirror-safe
        return ex.GetVxc(u, d, s) + vc.GetVxc(u, d, s);
    };

    // Sweep: rho and v_xc mirror defects across the whole raster; localize the worst offenders.
    size_t nOrphan=0, nBad=0;
    double maxRho=0, maxV=0, maxOrphanWRho=0;
    size_t argRho=0; long argRhoJ=-1;
    const rvec_t& W=mesh->Weights();
    for (size_t g=0; g<N; g++)
    {
        const long j=partner(g);
        // An ORPHAN is legal but must be an eps-tail point: the free Becke builder's keep decisions are
        // bit-different between translated blocks, so an eps-BORDERLINE point can be kept on one atom and
        // dropped on its partner (the same mechanism the imposed builder's orbit-consistency pass drops).
        // What the quadrature sees of it is w*rho -- bound THAT, not the count.
        if (j<0) { nOrphan++; maxOrphanWRho=qchem::NanMax(maxOrphanWRho, std::abs(W[g])*std::max(ru[g],rd[g])); continue; }
        const double dRho=std::max(std::abs(ru[g]-rd[j]), std::abs(rd[g]-ru[j]));
        const double dV  =std::max(std::abs(vxc(ru[g],rd[g],Spin::Up  )-vxc(ru[j],rd[j],Spin::Down)),
                                   std::abs(vxc(ru[g],rd[g],Spin::Down)-vxc(ru[j],rd[j],Spin::Up  )));
        if (dRho>1e-6) nBad++;
        if (dRho>maxRho) { maxRho=dRho; argRho=g; argRhoJ=j; }
        if (dV  >maxV) maxV=dV;
    }
    std::cout << "[vxc mirror] N=" << N << " orphans=" << nOrphan << " (max w*rho " << maxOrphanWRho
              << ") bad(rho>1e-6)=" << nBad
              << "  max|rho_up(r)-rho_dn(r+t)|=" << maxRho
              << "  max|vxc_up(r)-vxc_dn(r+t)|=" << maxV << std::endl;

    // Localize the worst point: whose density is it -- a HOME atom's, or an IMAGE's the seed cannot see?
    if (argRhoJ>=0)
    {
        std::vector<rvec3_t> R; std::vector<std::string> nm={"Mn1","Mn2","O1","O2"};
        for (const Site& atom : cell.Sites()) R.push_back(atom.R);
        auto nearest=[&](const rvec3_t& r)
        {
            double best=1e300; std::string who;
            for (size_t ia=0; ia<R.size(); ia++)
                for (int i=-1;i<=1;i++) for (int jj=-1;jj<=1;jj++) for (int k=-1;k<=1;k++)
                {
                    const double d=norm(r-(R[ia]+cell.ToCartesian(rvec3_t(i,jj,k))));
                    if (d<best) { best=d; who=nm[ia]+((i||jj||k)?" IMAGE":""); }
                }
            return std::make_pair(best,who);
        };
        const auto [dg,wg]=nearest(P[argRho]);
        const auto [dj,wj]=nearest(P[size_t(argRhoJ)]);
        std::cout << "[vxc mirror] worst point r=("<<P[argRho].x<<","<<P[argRho].y<<","<<P[argRho].z
                  << ") nearest "<<wg<<" d="<<dg<<"  rho_up(r)="<<ru[argRho]<<" rho_dn(r)="<<rd[argRho]<<"\n"
                  << "[vxc mirror] partner     r=("<<P[size_t(argRhoJ)].x<<","<<P[size_t(argRhoJ)].y<<","
                  << P[size_t(argRhoJ)].z<<") nearest "<<wj<<" d="<<dj
                  << "  rho_up(r+t)="<<ru[size_t(argRhoJ)]<<" rho_dn(r+t)="<<rd[size_t(argRhoJ)]<<std::endl;
    }

    EXPECT_LT(maxOrphanWRho, 1e-8) << "a partnerless mesh point must be an eps-tail point (weight*rho "
                                      "below the Becke builder's eps-converged-series contract)";
    EXPECT_LT(maxRho, 1e-8) << "the seed's channel rasters break the sublattice mirror ON THE XC MESH -- "
                               "this is the site-dependent v_xc defect (SymmetryUpgradePlan WHERE-WE-LEFT-OFF)";
    EXPECT_LT(maxV, 1e-6) << "v_xc^up(r) != v_xc^dn(r+t) on the mesh: the first Fock build is fed a "
                             "mirror-broken exchange-correlation potential";
}


// SHUBNIKOV S3, end to end at the seed level (doc/SymmetryUpgradePlan.md §7 step 7): a MAGNETICALLY
// imposed MnO basis must star-average the channel pair under the Shubnikov group -- keeping the AFM
// staggering EXACTLY mirror-symmetric -- where the grey average would erase it.  Chain under test:
// MagneticDecoration (the seed's own species rule) -> GPWParams::siteSpins -> the factory's Shubnikov
// resolution -> the cell's MeshMaker under the imposition's groups (its site-adapted invariant mesh + fold + sigma tags + flip-fixed zero
// flags) -> SinglesDensitySampler::RhoPol's (rho,m) split.
TEST(GPW_MnO, Γ_Shub_Pol_SeedDecoration)
{
    namespace L3=BasisSet::Lattice;
    using namespace qchem::ChargeDensity;
    const Material mno=qchem::Materials::Get("MnO_AFM2");   // the rhombohedral AFM-II cell: Mn +m at 0 (the CORNER atom), Mn -m at 1/2, O at 1/4, 3/4
    const std::shared_ptr<UnitCell> cellp=mno.cell;
    UnitCell& cell=*cellp;
    Lattice_3D lat(cell, ivec3_t(1,1,1));

    // The decoration, by the seed's own resolution: Mn2+ (d5 pair) = +/-1, O2- (closed shell) = 0.
    auto st=lat.GetStructure();
    std::vector<int> spins=MagneticDecoration(st.get(), kMnQ7, IonicSADTargets(st.get(), kMnQ7));
    ASSERT_EQ(spins.size(), 4u);
    EXPECT_EQ(spins[0], +1); EXPECT_EQ(spins[1], -1);
    EXPECT_EQ(spins[2],  0); EXPECT_EQ(spins[3],  0);

    // The magnetically IMPOSED GPW basis (coarse everything: this gate tests symmetry, not accuracy).
    std::unique_ptr<Complex_BS> bs(L3::GPWFactory(lat, MakeBasisLowQ(cell, BasisSetData::VALENCE_LOWQ_SR), MakeMeshMaker(lat.GetUnitCell()),
        L3::GPWParams{.densityEcut=8.0, .imposeSymmetry=true, .siteSpins=spins, .rasterGrids=std::make_shared<qcMesh::RasterGridRegistry>()}));
    const auto& imposed=dynamic_cast<const CrystalImposition&>(*bs->GetImposition());
    BasisSet::FitQuadrature q = MakeMeshMaker(lat.GetUnitCell())->Make(qcMesh::BeckeXCParams(20, -1.0, 11), {.mesh=imposed.meshGroup, .density=imposed.averagedGroup});
    ASSERT_EQ(q.NumSpinOps(), 24u) << "the Shubnikov group of the AFM-II cell has 24 ops (12+12)";
    size_t nFlip=0;
    std::vector<Symmetry::SymOp> greyOps=lat.ShubnikovOps(spins);
    for (Symmetry::SymOp& op : greyOps) if (op.sigma==Symmetry::SpinAction::Flip) {nFlip++; op.sigma=Symmetry::SpinAction::None;}
    EXPECT_EQ(nFlip, 12u);

    // The seed (the same PolarizedSeedCD the run uses), through the engine's channel-pair projector.
    qchem::BasisSet::PlaneWave::PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(), ivec3_t(1,1,1), ivec3_t(0,0,0), 4.0);
    qcMesh::RasterGridRegistry ownGrids;   // the test is its own point: its fits' r-grid objects come from here (S3b)
    std::shared_ptr<const BasisSet::cFIT_CD_ABS> fb(pw.CreateCDFitBasisSet(&cell, {.raster={.grids=&ownGrids}}));
    const std::vector<int> ionic{5,5,8,8};   // per site: Mn2+ Mn2+ O2- O2-
    PolarizedSeedCD seedCD(fb, cell, kMnQ7, ionic);

    auto engine=SinglesEngineOver(qchem::tests::pw::LooseBlocks<dcmplx>(&pw), q);
    engine->RefreshForDensity(&seedCD, true);
    const rvec_t up=engine->RhoPol(&seedCD, Spin::Up);
    const rvec_t dn=engine->RhoPol(&seedCD, Spin::Down);

    // (a) The staggering SURVIVES the imposed projector: the magnetization raster keeps its full scale.
    double maxM=0; for (size_t g=0; g<up.size(); g++) maxM=qchem::NanMax(maxM, std::abs(up[g]-dn[g]));
    EXPECT_GT(maxM, 0.1) << "the SHUBNIKOV average must PRESERVE the AFM staggering";

    // (b) ...and is EXACTLY mirror-antisymmetric on the raster: m must vanish at every flip-fixed point,
    // and the weighted net moment must be zero to machine precision (the signed projector's guarantees).
    const rvec_t& W=q.GetMesh()->Weights();
    double net=0, worstFixed=0;
    for (size_t g=0; g<up.size(); g++)
    {
        net += W[g]*(up[g]-dn[g]);
        if (q.IsFlipFixed(g)) worstFixed=qchem::NanMax(worstFixed, std::abs(up[g]-dn[g]));
    }
    // The projector pairs every orbit's members +/- exactly; the residual is the ULP-level asymmetry of
    // the site-adapted builder's partner WEIGHTS (op-image copies, equal only to roundoff -- measured
    // 1.7e-9 over 6000 points), not a projector defect.
    EXPECT_LT(std::abs(net), 1e-7) << "an imposed AFM pair carries ZERO net moment by construction";
    EXPECT_LT(worstFixed, 1e-12) << "m must vanish exactly at the flip-fixed mesh points";

    // (c) The GREY control: the SAME mesh and operations, none of them flipping the spin = the historical
    // per-channel spatial average, which maps +m sites onto -m sites and ERASES the order.  This is the
    // unit-level half of the S4 negative control ("imposing the grey group kills the staggered order").
    std::vector<rvec3_t> fractional;
    for (size_t g=0; g<q.size(); g++) fractional.push_back(cell.ToFractional(q.GetMesh()->Points()[g]));
    const auto greyGroup=cell.DetectSymmetry(greyOps, 1e-3);
    ASSERT_TRUE(greyGroup) << greyGroup.Error();
    auto grey=SinglesEngineOver(qchem::tests::pw::LooseBlocks<dcmplx>(&pw), qcMesh::FoldedMesh(q.GetMesh(), (*greyGroup)->RelatedPoints(fractional, 1e-8).TakeValue()));
    grey->RefreshForDensity(&seedCD, true);
    const rvec_t gup=grey->RhoPol(&seedCD, Spin::Up);
    const rvec_t gdn=grey->RhoPol(&seedCD, Spin::Down);
    double maxGrey=0; for (size_t g=0; g<gup.size(); g++) maxGrey=qchem::NanMax(maxGrey, std::abs(gup[g]-gdn[g]));
    EXPECT_LT(maxGrey, 1e-10) << "the grey average must ERASE the staggering -- if it does not, the "
                                 "Shubnikov machinery is not actually load-bearing";

    // (d) The TOTAL density is identical through both engines (the even channel is sigma-blind).
    double dTot=0; for (size_t g=0; g<up.size(); g++) dTot=qchem::NanMax(dTot, std::abs((up[g]+dn[g])-(gup[g]+gdn[g])));
    EXPECT_LT(dTot, 1e-10) << "sigma must not touch the total density";
}

// ONE SOURCE FOR THE MAGNETIC ORDERING (OpenWork §3 "One magnetic ordering has TWO sources of truth", 2026-11-12).  The user's
// NiO AFM-II deck sent its cell INLINE without atom spins and stated siteSpins +-00: the imposition read siteSpins, the seed read
// the structure, so the seed was ferromagnetic and the Shubnikov projector took its moment to 0 ("m_site 0.00000 at iteration 1").
// The same chain on MnO AFM-II, at the seed level: a SPINLESS copy of the cell, through the run's own imposed engine.  Stated
// siteSpins (SeedKey::siteSpins, which SolidSetup fills from RunOptions::siteSpins) must seed exactly the staggering the
// material's spins seed; unstated, the spinless cell's moment is erased -- the defect, kept as this gate's control.
TEST(GPW_MnO, Γ_Shub_Pol_SeedReadsTheStatedOrdering)
{
    namespace L3=BasisSet::Lattice;
    using namespace qchem::ChargeDensity;
    const Material mno=qchem::Materials::Get("MnO_AFM2");
    const UnitCell& named=*mno.cell;
    UnitCell spinless(named.GetCellMatrix());
    for (Site s : named.Sites()) { s.spinFlip=false; spinless.Insert(s); }
    const std::vector<int> stated{+1,-1,0,0};
    {
        std::vector<int> fromNamed; named.ForEachSite([&](int, const rvec3_t&, bool f){ fromNamed.push_back(f ? -1 : +1); });
        ASSERT_EQ(fromNamed[1], -1) << "the material carries the -m sublattice; the spinless copy must not";
    }
    Lattice_3D lat(spinless, ivec3_t(1,1,1));
    auto st=lat.GetStructure();
    std::unique_ptr<Complex_BS> bs(L3::GPWFactory(lat, MakeBasisLowQ(spinless, BasisSetData::VALENCE_LOWQ_SR), MakeMeshMaker(lat.GetUnitCell()),
        L3::GPWParams{.densityEcut=8.0, .imposeSymmetry=true, .siteSpins=stated, .rasterGrids=std::make_shared<qcMesh::RasterGridRegistry>()}));
    const auto& imposed=dynamic_cast<const CrystalImposition&>(*bs->GetImposition());
    BasisSet::FitQuadrature q = MakeMeshMaker(lat.GetUnitCell())->Make(qcMesh::BeckeXCParams(20, -1.0, 11), {.mesh=imposed.meshGroup, .density=imposed.averagedGroup});
    ASSERT_EQ(q.NumSpinOps(), 24u) << "the stated ordering imposes the Shubnikov group whatever the cell's own spins";

    qchem::BasisSet::PlaneWave::PlaneWave_IBS pw(std::make_shared<::qchem::BasisSet::BasisCache>(), lat.Reciprocal(), ivec3_t(1,1,1), ivec3_t(0,0,0), 4.0);
    qcMesh::RasterGridRegistry ownGrids;   // the test is its own point: its fits' r-grid objects come from here (S3b)
    std::shared_ptr<const BasisSet::cFIT_CD_ABS> fb(pw.CreateCDFitBasisSet(&spinless, {.raster={.grids=&ownGrids}}));
    const std::vector<int> ionic{5,5,8,8};   // Mn2+ Mn2+ O2- O2- (O2- is closed: no moment either way)
    SeedKey key=kMnQ7; key.siteSpins=stated;
    auto engine=SinglesEngineOver(qchem::tests::pw::LooseBlocks<dcmplx>(&pw), q);
    auto maxM=[&](const ρ& seed)
    {
        engine->RefreshForDensity(&seed, true);
        const rvec_t up=engine->RhoPol(&seed, Spin::Up), dn=engine->RhoPol(&seed, Spin::Down);
        double m=0; for (size_t g=0; g<up.size(); g++) m=qchem::NanMax(m, std::abs(up[g]-dn[g]));
        return m;
    };
    const double mStated =maxM(PolarizedSeedCD(fb, spinless, key, ionic));
    const double mNamed  =maxM(PolarizedSeedCD(fb, named, kMnQ7, ionic));
    const double mUnstated=maxM(PolarizedSeedCD(fb, spinless, kMnQ7, ionic));
    EXPECT_GT(mStated, 0.1) << "the stated AFM ordering survives the imposed projector";
    EXPECT_NEAR(mStated, mNamed, 1e-12*mNamed) << "a stated ordering on a spinless cell seeds what the material's spins seed";
    EXPECT_LT(mUnstated, 1e-10) << "the CONTROL: a seed blind to the stated ordering is ferromagnetic, which the AFM group erases";
}

// ============================ THE CONVERGED AFM-II GATE (back as a cell, 2026-09-15) ============================
// The old DISABLED_MnO_AFM2_RhombohedralGamma carried two things: the CAMPAIGN INSTRUMENT (a cell with three
// geometry discriminators, a knob-driven recipe, the FM arm, the ordering comparison -- now `gpwprobe mno`) and
// the GATE hidden inside it: does the converged AFM-II state reproduce?  This is the gate, and nothing else.
// THE RECIPE (re-judged 2026-09-20 under doc/Benchmark.md rule 3f -- the DECK-SHAPED loop): the NEUTRAL polarized
// SAD seed (Mn d^5 4s^2 Hund pairs flipped by the material's spin bits; O neutral).  Until 2026-10-23 this arm ran
// IonicSAD, which was NOT the "Mn2+ d^5 + O2-" it was described as: the per-species targets gave neutral Mn on
// both sites + O2- (30 e for a 26 e cell).  The TRUE ionic seed (Mn2+ x2 + O2-, seed-tiebreak) LOSES AFM on
// this arm: iterate-1 moment 0.30, dead by iteration 30, -60.97043 Ha (OpenWork §3 "The polarized IonicSAD
// seed loses its spin"), so the anchor moved to SAD, judged below.  RE-MEASURED 2026-10-27: on the fixed code (pin 29, per-SITE
// targets) the ionic seed keeps AFM-II and lands on the same state as SAD to 1e-10 in 15 iterations (OpenWork_History5).  Pivoted Cholesky at 1e-4 (cond(S)~7e8), Kerker G0=1 against the low-G charge-transfer
// slosh with ONE density-side history (Pulay depth 8 after 5 priming steps) and NOTHING on the Fock side, no
// MOM, kT=5e-3 riding the open d manifold, alpha=0.45, CP2K's convergence measure max|dD| < 1e-6 -- and the
// SHUBNIKOV group of the seed's decoration imposed (S3), which is what holds the staggering exactly mirrored
// through the loop.  The 2026-09-15 recipe (Fock DIIS->GDM Ladder + delayed MOM at 1e-5 on the Kerker
// residual) "converged" in 42 iterations while its density matrix was still moving at 3e-3 per iteration:
// two histories extrapolating each other's output, and MOM rotating a smeared degenerate d frontier (the
// +U gate below found it; OpenWork step 5).  The machinery tokens are elided from the name as NaF's are: they
// are this material's production recipe, not what the test is about.
// MEASURED 2026-09-20 (this recipe): 17 iterations to max|dD| 6e-7, 2m33s wall, Etot=-61.41454675, integrated
// site moment 4.451 e -- the same energy to 2e-7 Ha as the old recipe's 42 iterations / 5m20s / -61.41454697
// (pin 10: an anchor is re-judged against an INDEPENDENT ROUTE, and a different loop reaching the same number is
// one).  |m-tilde(q_AFM)| Omega/2 = 3.13 e.  CP2K's AFM-II oracle is
// -61.470570 (deck IntegrationTests/CP2K/mno_afm2_gpw_sr.inp): the 56 mHa gap is the banked ordering/d-selective
// offset (doc/SymmetryUpgradePlan.md §7, doc/SphericalLatticePlan.md), so this pins OUR number as a did-E-move
// anchor and states the oracle beside it.
// RE-JUDGED 2026-10-23 (pin 10) after the V_short operator-image fix (BuildOpTerms kept each operator image by its distance from the
// OPERATOR's home position, not from the home basis centres, so a Mn function lost the O-well images on the far side of its
// neighbours -- GPW.VshortIsTranslationInvariant): -61.41455 -> -61.35052 (+64.0 mHa).  Judged against the SAME-SPAN oracle, since
// this 122-function span is not CP2K's 136 (OpenWork §3 "The 136-function span"): on VALENCE_LOWQ_VA (118, exactly CP2K's span) the
// same fix moves AFM-II by +60.9 mHa and leaves it -47.1 mHa from CP2K's VA -61.30333 with the AFM-FM difference matching CP2K to
// 0.02 mHa (was -37 mHa) -- the same operator correction, and what is left is configuration-blind (OpenWork §3 "MnO accuracy").
// RE-JUDGED AGAIN 2026-10-23 after the EWALD real-space image fix (pin 29: the ion-ion sum enumerated |R| <= rcut, not the pair
// distance, and lost 47.24 mHa on this cell): -61.35052 -> -61.30328.  This 122-function span now sits 0.05 mHa from CP2K's VA
// (118, same-ish span) -61.30333, and the VA pair itself agrees with CP2K to +0.16 / +0.18 mHa (AFM / FM) -- the whole offset was
// the two image-list defects.
// LONG (ruling 5: over the 60 s budget), hence the `_Long` suffix: it runs in the
// `ctest -L long` tier (excluded by `ctest -LE long`), and in the TestMate tree like any other test.
//! The anchor's recipe (above), seeded by \a seed -- ONE copy, so the IonicSAD twin below cannot drift from it.
std::pair<RunOptions,SCFParams> ShubAnchorRecipe(const Material& mno, qchem::ChargeDensity::SeedStrategy seed, const std::string& label)
{
    RunOptions o=OptionsFor(mno, label);
    o.multiplicity=1; o.spin=SpinGroup::Polarized;                                       // the explicit two-channel singlet: nUp=nDn=13
    o.seed=seed;
    o.ortho=qchem::CholeskyPivoted; o.orthoTol=1e-4;
    o.accelerator=qchem::SCFAccelerators::Type::Null;      // the deck-shaped loop: the history is on the density side
    o.imposeSymmetry=true;                                  // S3: the Shubnikov group of the declared ordering
    o.spins={+1,-1,0,0};                                // the ordering is STATED (Mn up, Mn down, O non-magnetic): 24 Shubnikov ops
    SCFParams par=Gates(200, 1e-6, std::nullopt);
    par.Δρmeasure=SCFParams::Measure::MaxΔD;               // CP2K's EPS_SCF measure (rule 3f)
    par.PulayDepth=8; par.PulayStart=5;
    par.StartingRelaxRo=0.45; par.KerkerG0=1.0;
    par.UseMOM=false;
    par.SmearingkT=5e-3;
    return {o,par};
}

TEST(GPW_MnO, Γ_Shub_Pol_Smear_SAD_Anchor_Panel_Long)   // PANEL case 13 (regime 2, imposed)
{
    qchem::IterationBudget budget(18, "MnO AFM-II imposed, smeared (regime 2; 14 measured, 2026-10-29 panel baseline)");
    const Material mno=qchem::Materials::Get("MnO_AFM2");   // Mn +m at 0, Mn -m at 1/2 (the decoration), O at 1/4, 3/4
    const Lattice_3D lat=LatticeOf(mno);
    auto [o,par]=ShubAnchorRecipe(mno, qchem::ChargeDensity::SeedStrategy::SAD, "MnO AFM-II Gamma (imposed)");   // neutral Hund pairs, flipped by siteSpins
    Trace trace;
    GpwReport report("MnO "+o.label, par.Verbose);
    o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisLowQ(*mno.cell, BasisSetData::VALENCE_LOWQ_SR), o), trace.Observer()).TakeValue(); (void)calc->Converge();
    trace.Print(o.label, /*polarized*/true);
    auto R=calc->Result();
    ASSERT_TRUE(R) << Why(R);
    EXPECT_NEAR(R->TotalCharge(), 26.0, 1e-6);
    EXPECT_NEAR(R->Energy(), -61.30328, 2e-3) << "did-E-move anchor, re-judged 2026-10-23 twice (see the header; CP2K's 136-function SR -61.470570 is a different span)";
    ASSERT_FALSE(trace.rows.empty());
    EXPECT_GT(std::abs(trace.rows.back().order), 4.0) << "the INTEGRATED Mn site moment must be d^5-scale at convergence (measured 4.45)";
    // A collapse detector only (the integrated moment above is the claim): m(r) beside the Mn at the origin is the polarized run's own
    // field, never the unpolarized zero field.
    EXPECT_GT(std::abs(R->SpinDensity()(rvec3_t(0.3,0.2,0.1))), 1e-3) << "a polarized run must hand back its m(r)";
}

// CLAIM (twin of the anchor): the TRUE ionic seed -- Mn2+ d^5 x2 + O2- x2 (IonicSAD, per-SITE targets) -- converges to the SAME
// AFM-II state as the neutral SAD anchor.  On 2026-10-23 it did not: iterate-1 moment 0.30, the order dead by iteration 30,
// -60.97043 Ha non-magnetic (OpenWork §3 "The polarized IonicSAD seed loses its spin").  Re-measured 2026-10-27 on the fixed code
// (pin 29, per-site targets): seed 4.79, iterate 1 m 1.06, 15 iterations to -61.3032807795, m 4.459 -- SAD's state to 1e-10.
// This gate holds that.  LONG for the anchor's reason.
// ALSO THE COLD OWNER of decks/states/MnO_AFM2_G_Shub_IonicSAD.h5 (lane A 2026-12-19, the land119 tier escape, doc/OpenWork.md §3): it
// writes its converged state, and the short fixed-D twin below restores it.  Refresh the vendored file only by the cp it prints, after a
// pin-10 re-judge of this anchor.  Periodic tier (QCHEM_PERIODIC).
namespace { const char* kMnOGammaSADState="MnO_AFM2_G_Shub_IonicSAD"; }
TEST(GPW_MnO, Γ_Shub_Pol_Smear_eqSAD_Long)
{
    const Material mno=qchem::Materials::Get("MnO_AFM2");
    const Lattice_3D lat=LatticeOf(mno);
    auto [o,par]=ShubAnchorRecipe(mno, qchem::ChargeDensity::SeedStrategy::IonicSAD, "MnO AFM-II Gamma (imposed, ionic seed)");
    Trace trace;
    GpwReport report("MnO "+o.label, par.Verbose);
    o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, MakeBasisLowQ(*mno.cell, BasisSetData::VALENCE_LOWQ_SR), o), trace.Observer()).TakeValue(); (void)calc->Converge();
    const std::string written=qchem::panel::RefreshPath(kMnOGammaSADState);
    calc->SaveState(written);
    trace.Print(o.label, /*polarized*/true);
    auto R=calc->Result();
    ASSERT_TRUE(R) << Why(R);
    // RE-BANKED 2026-11-02 (the density ball judged, OpenWork F): -61.3032807795 -> -61.3031714944 (+109 uHa), the pilot doubles the
    // ball once (cutoffFactor 4: Hartree 2.2e-4 at 2, 6.9e-7 at 4).  Toward CP2K: its VA oracle rises the same way with ITS cutoff,
    // -61.30332518 at 144 Ry -> -61.30309458 at 288 Ry (+231 uHa) -> -61.30305970 at 576 Ry (+35; REL_CUTOFF 120 moves 288 by +7 uHa only),
    // EPS_SCF 1e-8, converging to ~-61.303054.  Our VA arm, ball- AND routing-converged (vlocEps 1e-6 = 1e-7 to 0.06 uHa), is -61.3030143:
    // 39 uHa above that -- a converged-vs-converged gap (OpenWork §3); the old -61.3030703 sat 17 uHa below it only through the fixed
    // vlocEps 1e-5 routing error (~-56 uHa).  Decks: ~/Code/cp2k-runs/MnO/lanea_ball_mno_va_c*, ~/Code/qchem6-runs/MnO/lanea_va_U0_vloc1em{6,7}.
    // Then V_loc long's routing from the target (vlocEps eps/10, was a fixed 1e-5): -61.3031714944 -> -61.3031131432 (+58 uHa), 1.1 uHa from
    // this deck's converged reference -61.303112 (the free MnO_AFM2 deck at densityEcut 250 / 320 and vlocEps 1e-7, which agree to 0.75 uHa:
    // ~/Code/qchem6-runs/MnO/lanea_vloc7_e{250,320}) -- toward it, by our own independent route.
    // RE-JUDGED 2026-11-10 (lane B, the 1E lattice-sum screen on each kernel's own bound, OpenWork history "kinetic screen"):
    // -61.3031131432 -> -61.3031134482 (-305 nHa).  Pin 10's independent route: the same run with ONLY the S / T / <chi|g> series
    // screened at screenEps x 1e-6 (every other screen unchanged) gives -61.3031134481, 1e-10 from the new value; the old one carried
    // the prefactor screen's dropped kinetic images (the -61.303112 reference above was computed under the same old screen).
    // RE-JUDGED 2026-11-22 (lane A, the k-fold: one collocation for both spin blocks, the D-aware screen ruling on |P_up+P_dn|, the
    // quantity summed): -61.3031134482 -> -61.3031140146 (-566 nHa); the SAD anchor lands on the same value (-61.30311401, 18 iterations),
    // so the twin claim stands.  Pin 10's independent route: the same run with the collocation screen 100x tighter (densityEps 1e-12,
    // through a recipe) gives -61.3031139546 -- 60 nHa from the new value, 506 nHa from the old (~/Code/qchem6-runs/MnO/lanea_foldk).
    // RE-JUDGED 2026-11-24 (lane B, D-BECKE-ENERGY-AUDIT: an energy run's pilot now sizes the unstated Becke XC mesh from eps, the
    // molecule's rule): -61.3031140146 -> -61.3031842859 (-70.3 uHa).  The pilot climbs (40,L29) -> (80,L35) at the converged D: (40,L29)
    // read |dE_xc| 2.1e-4 radial / 1.2e-4 angular against the 4e-5 target, (80,L35) 6.4e-7 / 1.8e-5.  Pin 10's independent route: the
    // same recipe on the UNIFORM XC mesh (the pilot settles its rasters, 180 s) gives -61.3031847082 -- 0.42 uHa from the new value,
    // 70.7 uHa from the old.  The twin stands: the SAD anchor on the same code lands on -61.3031842858 (14 + 4 iterations), 1e-10 away.
    // ~/Code/qchem6-runs/MnO/laneB_eqsad_pin10.
    // RE-JUDGED 2026-11-25 (lane A's absolute pair routing merged onto lane B's mesh): -61.3031842859 -> -61.3031871333 (-2.85 uHa).
    // Pin 10: the routing alone moved this anchor -2.84 uHa on the (40,L29) mesh, confirmed there by two independent routes (eps 1e-12:
    // 4 nHa; every pair on the finest level: 4 nHa); lane B's mesh move was confirmed on the uniform mesh (0.42 uHa).  The two moves add
    // to 0.01 uHa, so neither interacts with the other.  The run itself shows it: it converges on (40,L29) to -61.3031168554, this
    // lane's routing anchor to the last digit (15 iterations), and the energy pilot's (80,L35) re-convergence lands here (5 iterations).
    // ~/Code/qchem6-runs/anchors/lane-a-pin10/v4_eqsad.log.
    // RE-JUDGED 2026-12-11 (lane A, pin 10; the static V_long route's quadrature floor on the absolute pair bound): -61.3031871333 ->
    // -61.3031837464 (+3.39 uHa); the free twin (decks/MnO_AFM2_free.json) lands on the same value.  Pin 10's independent route, that deck
    // with vlocEps + pairRoutingEps 1e-12: -61.30318372, 0.03 uHa from the new value, 3.4 uHa from the old (the old static floor left V_long
    // lean).  ~/Code/qchem6-runs/anchors/lane-a-pairrouting/judge2/mno_free_tight.log.
    // RE-JUDGED 2026-12-18 (lane A, pin 10; the geometry-only collocation default, policy.dAwareScreen off, user "1. yes, build A";
    // land119's long tier, controller): -61.3031837464 -> -61.3031838851 (-1.39e-7, 15 + 5 iterations as before, AFM order kept).  The
    // free twin (decks/MnO_AFM2_free.json) on the same code lands on -61.3031839109 (2.6e-8 away).  Pin 10's independent route, that deck
    // with vlocEps + pairRoutingEps 1e-12: -61.3031838513, 3.4e-8 from the new value, 1.05e-7 from the old; adding densityEps 1e-12 (the
    // screening route) reads -61.3031838528, 1.5e-9 from that.  The 2026-12-11 tight route (-61.30318372) ran under the D-aware screen and
    // moved by the same -1.3e-7.  ~/Code/qchem6-runs/anchors/lane-a-veefit/eqsad/{default,tight,tight_dens}.log.
    EXPECT_NEAR(R->Energy(), -61.3031838851, 1e-7) << "the SAD anchor's state (measured 2026-11-02, re-judged 2026-11-10, 2026-11-22, 2026-11-24, 2026-11-25, 2026-12-11, 2026-12-18)";
    ASSERT_FALSE(trace.rows.empty());
    EXPECT_GT(std::abs(trace.rows.back().order), 4.0) << "the AFM order survives the ionic seed (measured 4.459, = SAD's)";
    qchem::panel::PrintRefresh(kMnOGammaSADState, written);
}

// THE SHORT FIXED-D TWIN of the anchor above (lane A 2026-12-19; doc/OpenWork.md §3, land119's tier escape).  The geometry-only collocation
// default moved that anchor -1.39e-7 past its 1e-7 gate and only the long tier saw it: no short or panel gate sat at this state (the imposed
// Γ LowQ-SR ionic-SAD fixed point on the energy pilot's Becke mesh), and the panel's free Γ twin carries a 1e-5 band.  Here the vendored
// state is restored on the anchor's own setup and NOT iterated (IntegrationTests/GPW/FixedD.C): a rule change in the Hamiltonian at this D
// moves E1, in the short tier.  PINS ONLY (withRoutes false); a move is re-judged by pin 10 (the anchor's routes), never refreshed.
TEST(GPW_MnO, Γ_Shub_Pol_Smear_Saved_FixedDHoldsItsAnchor)
{
    const Material mno=qchem::Materials::Get("MnO_AFM2");
    const Lattice_3D lat=LatticeOf(mno);
    auto [o,par]=ShubAnchorRecipe(mno, qchem::ChargeDensity::SeedStrategy::IonicSAD, "MnO AFM-II Gamma (imposed, ionic seed), fixed D");
    GpwReport report("MnO "+o.label, par.Verbose);
    o.scf=par;
    const auto setup=SolidSetup::Resolve(lat, MakeBasisLowQ(*mno.cell, BasisSetData::VALENCE_LOWQ_SR), o);
    auto c=qchem::SolidCalculation::PrepareRestart(qchem::panel::VendoredState(kMnOGammaSADState), setup, par);
    ASSERT_TRUE(c) << c.Error().details;
    const auto p=qchem::fixedD::Measure(*c.Value(), {SCFStage{.params=par, .accelerator=o.accelerator}}, {}, /*withRoutes*/false);
    // Measured 2026-12-19 (lane A, serial, the state its owner wrote the same day): E1 -61.3031838851, the anchor's own value to 1e-10 (an
    // exact restore: the owner's rasters, ball and XC route are adopted from the file).  ~/Code/qchem6-runs/anchors/lane-a-mnosad/twin2.log.
    // Gate 1e-8: roundoff in E at a fixed D is ~1e-11 (O(10) Ha terms summed over ~1e5 voxels), and every rule change the escapes were
    // made of moved such a pin by >= 1e-7.
    EXPECT_NEAR(p.E1, -61.3031838851, 1e-8) << "the first iterate's energy at the vendored D";
    // [F,D] 4.376149e-6: the owner stops on max|dD| 1e-6 (the anchor's recipe), so this is that state's stationarity, read one
    // diagonalisation past it.  A weak detector beside E1; 1e-3 relative is ~4e-9, three decades above F's roundoff (~1e-13).
    EXPECT_NEAR(p.FD1, 4.376149e-6, 1e-3*4.376149e-6) << "the first iterate's [F,D] one diagonalisation past the vendored D";
}

// ============================ THE MANIFOLD-AVERAGED DFT+U ORACLE GATE (programme step 5.1) ============================
// CP2K's +U oracle (doc/Records/CP2Kresults.md, 2026-09-19): the banked VA deck + `&DFT_PLUS_U L 2,
// U_MINUS_J [eV] 4.0` on both Mn kinds, PLUS_U_METHOD LOWDIN -> Etot -60.68597088 Ha (was -61.30332518 without
// U: a +0.61735 Ha shift), DFT+U energy 0.60950923 Ha, Mulliken moments +-4.765.  What is compared is the
// U-INDUCED SHIFT and E_U itself, not the absolute energy: the two codes already sit 100 mHa apart on this span
// (doc/Benchmark.md section 5c, the XC-grid/fit deviations), and that offset is U-independent to first order.
// The manifold is CP2K's definition, read off src/dft_plus_u.F: EVERY d LMultiplet on the Mn -- all 8 Contractions,
// a 40x40 Loewdin block per Mn per spin -- which qchem's Hubbard_U reproduces (Columns).  AND THE FORM IS CP2K's
// (found 2026-09-20 when the Dudarev form gave E_U=0.080 against the oracle's 0.610): dft_plus_u.F keeps ONLY
// THE DIAGONAL of the block (`IF (isgf == jsgf)`), i.e. the 40 Loewdin POPULATIONS, no eigen-decomposition --
// QCHEM_U_EIGEN=0 here, the CP2K_COMPAT member the user ruled it into (2026-09-20) -- so the two E_U's are the
// same functional of two densities.  The Dudarev form on
// the same recipe, MEASURED 2026-09-20 (self-consistent, U=4 eV): E_U=0.0801 Ha, dE=+0.1034 Ha, occupation
// eigenvalues near-integer (N_maj=4.80, max lambda=0.997, N_min=0.25) -- the physical number, 7.6x below the
// population form's; it is banked in doc/Records/CP2Kresults.md, not asserted here.
// That is why this needs the VA span (the 8-zeta d file CP2K holds
// function-for-function) AND the spherical view: a Cartesian d has six components with the s-contaminant among
// them, and Hubbard_U refuses it (the Loewdin block would be 48x48 with a contaminant in the manifold).
// The RECIPE is the Shub anchor's (above), which is the production one for this cell.  Two arms, ~6 min each
// (the VA span is the 6m38s benchmark row), hence `_Long` like the anchor (`ctest -L long`).
// QCHEM_U_TRACE=1 prints the per-refresh occupation line (N per manifold, max lambda, E_U) to compare against
// CP2K's own &PRINT &PLUS_U table in bench_MnO_AFM2_VA_plusU_cp2k.log.
//! The +U oracle gate's basis: the VA span (CP2K's, function for function) through the spherical view.
std::shared_ptr<const Real_BS> CP2KPlusUBasis(const Material& mno)
{
    return BasisSet::Gaussian::PG_Spherical::MakeSphericalLatticeView(
        std::shared_ptr<const Real_BS>(BasisSet::Gaussian::Factory(BasisSetData::VALENCE_LOWQ_VA, mno.cell.get(),
                                       BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian)));
}
//! The +U oracle gate's recipe at \a U_eV -- ONE copy, so the vendored-state twin cannot drift from the cold gate.
std::pair<RunOptions,SCFParams> CP2KPlusURecipe(const Material& mno, double U_eV, const std::string& label)
{
    RunOptions o=OptionsFor(mno, label);
    o.multiplicity=1; o.spin=SpinGroup::Polarized; o.spins={+1,-1,0,0};   // stated (Mn up, Mn down, O non-magnetic): what IonicSAD derived, now the chemistry
    o.seed=qchem::ChargeDensity::SeedStrategy::IonicSAD;
    o.ortho=qchem::CholeskyPivoted; o.orthoTol=1e-4;
    // THE CP2K-SHAPED LOOP (user, 2026-09-20: "we need 1) very close converged energies 2) similar SCF
    // convergence rates 3) similar runtime and RAM").  The deck: BROYDEN_MIXING (Kerker BETA 1.5, NBUFFER 8)
    // on rho-tilde, diagonalise, EPS_SCF 1e-6 on max|dP|, MAX_SCF 200, no Fock-side extrapolation, no MOM.
    // Ours, matched: ONE density-side history (Kerker-preconditioned Pulay, depth 8) and NOTHING on the Fock
    // side -- the anchor's recipe (Ladder DIIS + MOM) on top of that history left max|dD| at 3e-3 for 200
    // iterations while the G-space residual read "converged" at 43: Fock-DIIS and density-Pulay extrapolate
    // each other's output, and MOM hands a smeared degenerate d frontier unequal occupations that swap every
    // iteration (D rotates at constant rho).  With the deck's loop shape and its measure: 22 iterations to
    // max|dD| 6e-8 against the deck's 44 (probe, `gpwprobe mno`, MNO_ACC=Null MNO_MOM=0 MNO_PULAY=8).
    o.accelerator=qchem::SCFAccelerators::Type::Null;
    o.imposeSymmetry=true;
    o.solid.policy.hubbardEigen=false;   // CP2K's form, a declared deviation: stated in the options (D-ENV 6b), not in the environment
    // THE BECKE KIND STATED (lane B selector A, controller 2026-11-28): these gates claim the +U Hamiltonian against CP2K (0.05 Ha), not the
    // default XC route, and the vendored states of the Saved twin were written on Becke.  Since selector A an unstated mesh on an energy run
    // tries the uniform route first; a resume of a Becke state on uniform is a changed Hamiltonian (5-6 iterations against the budget of 3,
    // dE vs CP2K unchanged), and the route predictor will move the default again.  So the recipe states the route its states were saved on:
    // Becke's kind alone, sized by eps, as main's Auto -> Becke was.
    o.quadratureMesh=qcMesh::BeckeXCParams(); o.quadratureMeshKindOnly=true;
    if (U_eV>0.0) o.solid.hubbard={HubbardU_SiteLMultiplets(0,2,U_eV), HubbardU_SiteLMultiplets(1,2,U_eV)};
    SCFParams par=Gates(200, 1e-6, std::nullopt);
    par.Δρmeasure=SCFParams::Measure::MaxΔD;             // CP2K's EPS_SCF measure (doc/Benchmark.md rule 3f)
    par.PulayDepth=8; par.PulayStart=5;                   // the density history, as NBUFFER 8
    par.StartingRelaxRo=0.45; par.KerkerG0=1.0;
    par.UseMOM=false;
    par.SmearingkT=5e-3;
    return {o,par};
}
//! CP2K's +U oracle (doc/Records/CP2Kresults.md, 2026-09-19; re-banked 2026-10-31 at EPS_SCF 1e-8 -- the 1e-6 run
//! stopped 83 μHa low): the U-induced shift and E_U, the gate's two numbers.
constexpr double CP2K_PlusU_dE=-60.685888159562445-(-61.30332518), CP2K_PlusU_EU=0.60950778051938;
//! The vendored states of the gate's two arms (decks/states/<name>.h5), written by the cold gate.
const char* CP2KPlusUState(double U_eV) { return U_eV>0.0 ? "MnO_AFM2_VA_sph_Shub_U4" : "MnO_AFM2_VA_sph_Shub_U0"; }

// THE FIRST k-MESH ORACLE FOR A MAGNETIC OPEN-d CELL (lane B, 2026-11-13; OpenWork §3 NiO row): the +U gate's U = 0 recipe and VA
// span on a Γ-centred 2x2x2 mesh, against CP2K's own run of the same deck with &KPOINTS SCHEME GENERAL (the 8 points, B_VECTOR units;
// ~/Code/cp2k-runs/MnO/laneB_mno_afm2_gpw_va_222g.inp, 79 SCF steps): CP2K -61.332954361, ours -61.3325317 DELIVERED (0.42 mHa; Γ:
// -61.3033252 vs -61.3030146, 0.31).  Delivered = the raster pilot's round 1, whose doubled density ball raises E by 0.12 (k222) /
// 0.15 (Γ) mHa over the first SCF (-61.3326541 / -61.3031650); Result() reports the delivered one.  So the Γ->k222 step is -29.63
// (CP2K) vs -29.52 mHa (ours) on the SAME basis -- which is what cleared the NiO
// "k-step" suspicion (QE's complete-basis step is ~5x larger: the VA basis's own error is k-dependent).  ~20 min wall at 6 threads
// (~2 h serial): the PERIODIC tier (QCHEM_PERIODIC in the root CMakeLists), not the long one.
TEST(GPW_MnO, k222_Becke_Shub_Pol_Smear_CP2K_Long)
{
    const Material mno=qchem::Materials::Get("MnO_AFM2");
    auto [o,par]=CP2KPlusURecipe(mno, 0.0, "MnO AFM-II VA k222 (CP2K same-basis)");
    GpwReport report("MnO "+o.label, par.Verbose);
    o.scf=par; auto calc=qchem::SolidCalculation::Prepare(SolidSetup::Resolve(LatticeOf(mno, ivec3_t(2,2,2)), CP2KPlusUBasis(mno), o)).TakeValue(); (void)calc->Converge();
    auto R=calc->Result();
    ASSERT_TRUE(R) << Why(R);
    EXPECT_NEAR(R->TotalCharge(), 26.0, 1e-6);
    EXPECT_NEAR(R->Energy(), -61.332954361, 5e-4) << "ORACLE: CP2K, the same VA basis and deck, Γ-centred 2x2x2 (measured 0.42 mHa apart, delivered energy)";
}

TEST(GPW_MnO, Γ_Becke_U_LMult_Shub_Pol_Smear_CP2K_Long)
{
    const Material mno=qchem::Materials::Get("MnO_AFM2");   // sites 0,1 = Mn (+m, -m); 2,3 = O
    const Lattice_3D lat=LatticeOf(mno);
    {   // the manifold indices are a claim about the material row: check it, do not assume it
        int i=0; mno.cell->ForEachSite([&](int Z, const rvec3_t&, bool){ if (i<2) EXPECT_EQ(Z,25) << "site "<<i<<" must be Mn"; i++; });
    }
    // Each arm's SolidCalculation must OUTLIVE its Result (the result points into the calculation), so the
    // arms are held here and the lambda only builds them.
    std::vector<std::unique_ptr<qchem::SolidCalculation>> arms;
    auto run=[&](double U_eV, const std::string& label)
    {
        auto [o,par]=CP2KPlusURecipe(mno, U_eV, label);
        o.saveStateTo=qchem::panel::RefreshPath(CP2KPlusUState(U_eV));   // this cold gate OWNS the twin's vendored state
        Trace trace;
        GpwReport report("MnO "+o.label, par.Verbose);
        o.scf=par;
        arms.push_back(qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, CP2KPlusUBasis(mno), o), trace.Observer()).TakeValue());
        (void)arms.back()->Converge();
        trace.Print(o.label, /*polarized*/true);
        if (arms.back()->Result()) qchem::panel::PrintRefresh(CP2KPlusUState(U_eV), o.saveStateTo);
        return arms.back()->Result();
    };
    auto r0=run(0.0, "MnO AFM-II VA sph Gamma (imposed)");
    auto rU=run(4.0, "MnO AFM-II VA sph Gamma (imposed, U=4 eV on Mn d)");
    ASSERT_TRUE(r0) << Why(r0);
    ASSERT_TRUE(rU) << Why(rU);
    EXPECT_NEAR(r0->TotalCharge(), 26.0, 1e-6);
    EXPECT_NEAR(rU->TotalCharge(), 26.0, 1e-6);
    const double E0=r0->Energy(), EU=rU->Energy(), dE=EU-E0, E_U=rU->EnergyTerms()["E_U"];
    std::cout<<std::setprecision(10)<<"[MnO +U] E(0)="<<E0<<"  E(U)="<<EU<<"  dE="<<dE<<" (CP2K "<<CP2K_PlusU_dE
             <<")  E_U="<<E_U<<" (CP2K "<<CP2K_PlusU_EU<<")  dE-E_U="<<dE-E_U<<" (CP2K "<<CP2K_PlusU_dE-CP2K_PlusU_EU<<")"<<std::endl;
    EXPECT_GT(E_U, 0.0);
    EXPECT_NEAR(E_U, CP2K_PlusU_EU, 0.05) << "the same population functional (all 8 d LMultiplets, diagonal) of two densities that agree to 0.1 Ha";
    EXPECT_NEAR(dE,  CP2K_PlusU_dE, 0.05) << "the U-induced shift; the absolute offset between the codes is U-independent";
}

// CLAIM (the cheap twin of the gate above): the SAME two numbers -- E_U and the U-induced shift against CP2K -- evaluated at the
// gate's converged densities, VENDORED (decks/states/, written by the cold gate) and resumed exactly.  What the gate tests is the
// +U HAMILTONIAN (the manifold, the population form, the projector), and that is all a resume rebuilds; the cold SCF is the
// gate's own business.  STALENESS is caught, not assumed: a vendored D is a fixed point only of the Hamiltonian that wrote it, so
// a changed operator shows up as the resume's first iterate leaving the answer (and as a blown budget) -- re-judge the anchor
// (pin 10), run the cold gate, copy the state it prints.
TEST(GPW_MnO, Γ_Becke_U_LMult_Shub_Pol_Smear_Saved_CP2K_Long)   // ~5.5 min serial: ~150 s of setup per arm (the cold gate: ~22 min)
{
    const Material mno=qchem::Materials::Get("MnO_AFM2");
    const Lattice_3D lat=LatticeOf(mno);
    std::vector<std::unique_ptr<qchem::SolidCalculation>> arms;
    auto resume=[&](double U_eV, const std::string& label)
    {
        auto [o,par]=CP2KPlusURecipe(mno, U_eV, label);
        std::vector<double> E;
        qchem::IterationBudget budget(3, "exact resume of a vendored converged +U state");
        auto c=qchem::SolidCalculation::Restart(qchem::panel::VendoredState(CP2KPlusUState(U_eV)), SolidSetup::Resolve(lat, CP2KPlusUBasis(mno), o), par,
                                                [&E](const qchem::SCFIterator::IterationRow& p){ E.push_back(p.eb.GetTotalEnergy()); });
        if (!c) { ADD_FAILURE() << label << ": " << c.Error().details; return std::optional<double>{}; }
        arms.push_back(c.TakeValue());
        auto R=arms.back()->Result();
        if (!R) { ADD_FAILURE() << label << ": " << Why(R); return std::optional<double>{}; }
        EXPECT_NEAR(R->TotalCharge(), 26.0, 1e-6);
        EXPECT_FALSE(E.empty());
        if (!E.empty()) EXPECT_NEAR(E.front(), R->Energy(), 1e-6)
            << label << ": the vendored state is no longer a fixed point -- the Hamiltonian moved; re-judge and refresh it";
        return std::optional<double>{R->Energy()};
    };
    auto E0=resume(0.0, "MnO AFM-II VA sph Gamma (imposed, vendored)");
    auto EU=resume(4.0, "MnO AFM-II VA sph Gamma (imposed, U=4 eV on Mn d, vendored)");
    ASSERT_TRUE(E0 && EU);
    const double dE=*EU-*E0, E_U=arms.back()->Result()->EnergyTerms()["E_U"];
    std::cout<<std::setprecision(10)<<"[MnO +U vendored] E(0)="<<*E0<<"  E(U)="<<*EU<<"  dE="<<dE<<" (CP2K "<<CP2K_PlusU_dE
             <<")  E_U="<<E_U<<" (CP2K "<<CP2K_PlusU_EU<<")"<<std::endl;
    EXPECT_GT(E_U, 0.0);
    EXPECT_NEAR(E_U, CP2K_PlusU_EU, 0.05) << "the same population functional (all 8 d LMultiplets, diagonal) of two densities that agree to 0.1 Ha";
    EXPECT_NEAR(dE,  CP2K_PlusU_dE, 0.05) << "the U-induced shift; the absolute offset between the codes is U-independent";
}


//! The band gate's door (forward.H): the band engine on the run's OWN basis and Hamiltonian at the converged density.
class BandsTests
{
public:
    static std::vector<qchem::SolidCalculation::BandBlock> RunBands(const qchem::SolidCalculation& c, size_t n) {return c.RunBasisBandsAtConvergedD(n);}
};

// CLAIM (OpenWork item 3, the controller's +U gate 2026-12-11): the band pass keeps the run's CONVERGED +U occupations.  Its Hamiltonian is
// a second one over a path basis, and the Hubbard term builds n from D projected through ITS projectors; on blocks it does not own it must
// project the run's D, never re-derive n.  So at the run's own k (Γ, the vendored U = 4 eV AFM-II state, resumed exactly) the path pass
// equals the run's basis and Hamiltonian at the converged density, in BOTH spin channels, to roundoff.  Fixed D after the resume: the
// resume's own iterations are the Saved_CP2K twin's claim.
TEST(GPW_MnO, Γ_Becke_U_LMult_Shub_Pol_Smear_Saved_BandsKeepTheRunsOccupations_Long)   // ~3 min serial: one arm of the Saved twin + a path Hamiltonian
{
    const Material mno=qchem::Materials::Get("MnO_AFM2");
    auto [o,par]=CP2KPlusURecipe(mno, 4.0, "MnO AFM-II VA sph Gamma (imposed, U=4 eV on Mn d, vendored): bands");
    qchem::IterationBudget budget(3, "exact resume of a vendored converged +U state");
    auto c=qchem::SolidCalculation::Restart(qchem::panel::VendoredState(CP2KPlusUState(4.0)), SolidSetup::Resolve(LatticeOf(mno), CP2KPlusUBasis(mno), o), par);
    ASSERT_TRUE(c) << c.Error().details;
    const auto& calc=**c;
    ASSERT_TRUE(calc.Result());
    const size_t nb=24;   // through the Mn d manifolds and the O p above the gap
    const auto run=BandsTests::RunBands(calc, nb);
    ASSERT_EQ(run.size(), 2u) << "one Γ block, two spin channels";
    auto B=calc.MakeBands({.corners={{0,0,0}, {0,0,0}}, .labels={"Γ","Γ"}, .pointsPerSegment=1}, nb);
    ASSERT_TRUE(B) << B.Error().details;
    ASSERT_EQ(B->down.rows(), B->up.rows()) << "a polarized run has both channels";
    double worst=0.0;
    for (const auto& b : run)
    {
        const rmat_t& M = b.s==qchem::Spin::Down ? B->down : B->up;
        ASSERT_EQ(M.columns(), b.e.size());
        for (size_t p=0;p<M.rows();p++) for (size_t j=0;j<b.e.size();j++) worst=qchem::NanMax(worst, std::abs(M(p,j)-b.e[j]));
    }
    std::printf("[MnO +U bands] max |e_path - e_run| = %.3e Ha (up and down, Γ)\n", worst);
    EXPECT_LT(worst, 1e-10) << "the path Hamiltonian's +U must be the run's: the converged occupations, not ones re-derived on the path basis";
}

// ============================ THE FM - AFM-II ORACLE GATE (re-claimed 2026-11-24, lane B; was the ordering gate) ============================
// CLAIM: on CP2K's own model our E_FM - E_AFM-II equals CP2K's, to the oracle's own uncertainty.  Code against oracle, same model.
//
// WHAT IT DOES NOT CLAIM: which ordering is MnO's ground state.  This gate used to assert "AFM-II is the LSDA ground-state ordering"
// (E_AFM < E_FM; was `gpwprobe mno`'s last check, DISABLED_ then KNOWN RED 2026-11-09).  On this model (a 2-f.u. Γ cell, a valence
// Gaussian basis, plain LDA, no U) FM lies below AFM-II in BOTH codes, while CP2K's full 136-function SR puts AFM-II 8.87 mHa below, so
// the ordering is a claim the model cannot support (doc/Pins.md pin 31: a model limit, not a code defect).  The physics question is
// deferred to OpenWork §3 "MnO magnetic ordering", which waits on GGA and geometry optimization; there is no ordering gate until then.
//
// THE MODEL is CP2K's, term for term: the VA span function for function through the spherical view (CP2KPlusUBasis, 118 functions),
// GTH-PADE LDA, Γ, Fermi-Dirac kT 5e-3, both arms imposed (AFM-II its 24-op Shubnikov group, FM its 24 spatial ops), and CP2K's XC
// QUADRATURE: the uniform real-space grid (token Uni).  On our default Becke mesh the same pair gives -1.48723 mHa, 0.197 mHa below
// CP2K, converged on both sides (accuracy 1e-5 and 1e-6 agree to 0.3 uHa) and almost all of it on the FM arm (-152 uHa; AFM +45):
// that is an open row (OpenWork §3 "Becke vs uniform XC: MnO FM - AFM differs by 0.2 mHa"), not this gate's claim.
//
// THE ORACLE (CP2K, EPS_SCF 1e-8; decks ~/Code/cp2k-runs/MnO/laneB_ordering_{afm,fm}_va_c*.inp beside lanea_ball_mno_va_c*.inp, the
// banked mno_{afm2,fm}_gpw_va.inp at each CUTOFF):
//   CUTOFF 144 Ry   AFM -61.303353641   FM -61.304782594   FM-AFM -1.42895 mHa
//          288      AFM -61.303094578   FM -61.304378547          -1.28397
//          576      AFM -61.303059698   FM -61.304350139          -1.29044
// THE TOLERANCE is the oracle's own, from its settings: the last cutoff step of FM-AFM (288 -> 576 Ry, 6.47 uHa) plus its REL_CUTOFF
// sensitivity (60 -> 120 at 288 Ry moved AFM by 7.05 uHa).  Our side's grids are STATED and AUDITED below against the per-term
// share of accuracy 1e-6 (4e-6 Ha; at the default 1e-5 the share, 4e-5 Ha, is larger than the tolerance).  OUR OWN ERROR is that audit,
// stated here, not folded into kOracleTol.
// MEASURED 2026-11-24, piloted, before the absolute routing: AFM -61.30305505, FM -61.30434128, FM-AFM -1.28624 mHa, 4.2 uHa from the
// oracle.  2026-11-25, piloted, absolute routing: AFM -61.3030528, FM -61.30433868, FM-AFM -1.285883 mHa, 4.6 uHa.
// LONG: two cold arms, 2051 s in all (serial, as under ctest, on a loaded box; the TIMEOUT is 3600 s).
//
// THE GRIDS ARE STATED (controller ruling 2026-11-25): a stated, AUDITED grid, not the raster pilot's endpoint, so this gate tests code
// against CP2K and not the pilot's climb.  cutoffFactor 4, density raster x 14.063 (75^3) in both arms, vlocEps 1e-7, accuracy 0 (no
// pilot).  THE AUDIT at this grid (2026-11-25; raster terms by SolidCalculation::GridAudit against x+8 = 23.11, the ball by the pilot
// against twice the cf-4 ball), each term against its 4e-6 Ha share:
//   term                     AFM-II      FM          form
//   XC (Exc)                 1.33e-6     1.29e-6     MEASURED only: no rigorous value or calibration yet
//   Eee raster               5.5e-11     1.8e-10     rigorous bound 3.3e-4 x calibration eta ~1e-8
//   Een+E_alphaZ raster      2.3e-11     2.2e-11     rigorous bound 2.2e-3 x calibration eta 2.1e-2
//   Eee tail (ball)          1.9e-9      5.4e-10     tail estimate against twice the ball
//   density / V_long alias   2.7e-7      2.7e-7      MEASURED only
// CAVEAT: the pilot's "beside the ball" Exc line read 5.1e-6 (AFM) / 5.5e-6 (FM), over the share, at x 11.94; at the stated x 14.06
// the measured XC is 1.3e-6 (above).  FM-AFM at this grid -1.286359 mHa, 4.1 uHa from the oracle; 2051 s alone, serial, on a loaded
// box (load ~21).  The pilot (accuracy 1e-6) settles on cutoffFactor 2 / x 19.0 instead (92^3, 2864 s stated, 4734 s piloted against
// a 3600 s TIMEOUT): it buys XC accuracy with the raster where a bigger ball is cheaper.  That is a cost lever, not this gate's claim:
// OpenWork §3 "The raster pilot never weighs a bigger ball against a finer raster".
constexpr double kAFM_RasterX=14.063046183074869;   //!< AFM-II arm's stated density raster x (cutoffFactor 4)
constexpr double kFM_RasterX =14.063046183074869;   //!< FM arm: the same raster (cutoffFactor 4)
constexpr double kStatedCutoffFactor=4.0;
constexpr double kStatedVlocEps=1e-7;
constexpr double CP2K_VA_FMminusAFM=-61.304350138705786-(-61.303059697631376);   //!< CUTOFF 576 Ry
constexpr double kOracleCutoffStep=6.47e-6;   //!< |FM-AFM(576) - FM-AFM(288)|
constexpr double kOracleRelCutoff =7.05e-6;   //!< AFM at 288 Ry, REL_CUTOFF 60 vs 120
constexpr double kOracleTol=kOracleCutoffStep+kOracleRelCutoff;
TEST(GPW_MnO, Γ_Uni_Shub_Pol_Smear_CP2K_Long)
{
    const Material mno=qchem::Materials::Get("MnO_AFM2");   // Mn +m at 0, Mn -m at 1/2, O at 1/4, 3/4
    // the FM cell: the same Bravais cell with no spin decoration (the arm states its own spins)
    auto fmCell=std::make_shared<UnitCell>(BravaisCell(Bravais::CubicF, {.a=8.4}, Matrix3D<int>(0,1,1, 1,0,1, 1,1,0)));
    fmCell->AddAtom(25, {0.0,0.0,0.0}, false);  fmCell->AddAtom(25, {0.5,0.5,0.5}, false);
    fmCell->AddAtom(8,  {0.25,0.25,0.25});     fmCell->AddAtom(8,  {0.75,0.75,0.75});
    const std::shared_ptr<const Real_BS> fmBasis=BasisSet::Gaussian::PG_Spherical::MakeSphericalLatticeView(
        std::shared_ptr<const Real_BS>(BasisSet::Gaussian::Factory(BasisSetData::VALENCE_LOWQ_VA, fmCell.get(),
                                       BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian)));

    std::vector<std::unique_ptr<qchem::SolidCalculation>> arms;   // each arm outlives its Result
    auto run=[&](const Lattice_3D& lat, std::shared_ptr<const Real_BS> bs, bool ferro, const std::string& label) -> std::optional<double>
    {
        auto [o,par]=CP2KPlusURecipe(mno, 0.0, label);   // the +U gate's U = 0 recipe: CP2K's loop shape, imposed, kT 5e-3
        if (ferro) { o.multiplicity=11; o.spins={+1,+1,0,0}; }
        SolidQuadratureMesh(o).cellKind=qcMesh::UnitCellKind::Uniform;   // CP2K's XC quadrature (see the header)
        o.accuracy.eps=0.0;                                     // grids STATED and audited (see the header)
        o.solid.cutoffFactor=kStatedCutoffFactor;
        o.solid.tolerances.rasterX=ferro ? kFM_RasterX : kAFM_RasterX;
        o.solid.tolerances.vlocEps=kStatedVlocEps;
        Trace trace;
        GpwReport report("MnO "+o.label, par.Verbose);
        o.scf=par;
        arms.push_back(qchem::SolidCalculation::Prepare(SolidSetup::Resolve(lat, std::move(bs), o), trace.Observer()).TakeValue());
        (void)arms.back()->Converge();
        trace.Print(o.label, /*polarized*/true);
        auto R=arms.back()->Result();
        if (!R) { ADD_FAILURE() << label << ": " << Why(R); return std::nullopt; }
        EXPECT_NEAR(R->TotalCharge(), 26.0, 1e-6) << label;
        // No site-moment check here: this gate's claim is the oracle energy difference (the uniform route's moments are gated against the
        // Becke route's elsewhere, by the site partition).  A collapsed arm cannot pass anyway: losing the d^5 moments costs far more
        // than the oracle tolerance below.
        return R->Energy();
    };
    const auto afm=run(LatticeOf(mno),                      CP2KPlusUBasis(mno), false, "MnO AFM-II VA sph Gamma uniform XC (imposed)");
    const auto fm =run(Lattice_3D(*fmCell, ivec3_t(1,1,1)), fmBasis,             true,  "MnO FM VA sph Gamma uniform XC (imposed)");
    ASSERT_TRUE(afm && fm);
    const double dE=*fm-*afm;
    std::cout<<std::setprecision(10)<<"[MnO FM-AFM] E_AFM="<<*afm<<"  E_FM="<<*fm<<"  FM-AFM="<<dE*1e3<<" mHa (CP2K "
             <<CP2K_VA_FMminusAFM*1e3<<" mHa, tolerance "<<kOracleTol*1e6<<" uHa)"<<std::endl;
    EXPECT_NEAR(dE, CP2K_VA_FMminusAFM, kOracleTol) << "ORACLE: CP2K's FM - AFM-II on the same model (VA, Γ, LDA, uniform XC), CUTOFF 576 Ry";
}


// PANEL case 14 (regime 2, FREE): the banked free MnO AFM-II recipe, `decks/MnO_AFM2_free.json` (Kerker + Pulay 8/5, Null
// accelerator, kT 5e-3, no MOM; CLAUDE.md).  Converged means the order SURVIVED (an OrderLost run hands back no energy), and the
// fixed point is the imposed arm's (`Γ_Shub_Pol_Smear_eqSAD_Long`; re-banked 2026-11-02 with the density ball judged: -61.3031131432,
// this free run 1.2e-9 from it, was -61.3032807795 on the unjudged cf-2 ball; re-banked again 2026-11-25 with D-BECKE-ENERGY-AUDIT's climb
// (40,L29) -> (80,L35): -61.3031842856, 3e-10 from the imposed arm's -61.3031842859, so the twin claim holds; the imposed arm carries the pin-10
// judgement, see its comment).  RE-JUDGED 2026-11-26 (main d47000ac4's panel, OpenWork §3 "Six SCF-panel anchors moved by grid
// landings"): -61.3031131432 on main read -61.3031871331 (-74.0 uHa), which is the two judged moves of the imposed arm and nothing else:
// D-BECKE-ENERGY-AUDIT's (40,L29) -> (80,L35) climb (-70.3 uHa, pin 10 on the UNIFORM XC route: 0.42 uHa) plus lane A's absolute pair
// routing (-2.85 uHa, pin 10 at eps 1e-12 and on the finest level: 4 nHa).  The free run shows both: it converges on (40,L29) to
// -61.3031168551 (lane A's routing anchor -61.3031168554, 15 iterations) and its pilot's (80,L35) re-convergence lands on -61.3031871331
// (5 iterations), 2e-10 from the imposed arm's -61.3031871333, so the twin claim holds.  ~/Code/qchem6-runs/anchors/main-88c52967_panel4t.log.
// 19 measured 2026-11-03 (was 15: one ball re-convergence).  33 iterations
// at CP2K_COMPAT (doc/Benchmark.md CP2K-LOOP rows); the budget is re-set by the first panel baseline.
TEST(GPW_MnO, Γ_Pol_Smear_Kerker_Pulay_Converges_Panel_Long)
{
    std::ifstream in(qchem::panel::DeckDir().parent_path()/"MnO_AFM2_free.json");
    ASSERT_TRUE(in) << "decks/MnO_AFM2_free.json";
    const nlohmann::json deck=nlohmann::json::parse(in);
    const auto o=qchem::panel::Run(deck, 19, "MnO AFM-II FREE, the banked Kerker+Pulay recipe (regime 2; 15 measured, 2026-10-29 panel baseline)");
    ASSERT_TRUE(o.run.converged) << o.run.summary;
    ASSERT_TRUE(o.run.energy);
    // RE-JUDGED 2026-12-11 (lane A, pin 10): -61.3031871331 -> -61.3031837 on this lane's panel (+3.40 uHa), the imposed arm's move to the
    // digit; judged there (the static V_long floor, the tight route 0.03 uHa away).
    EXPECT_NEAR(*o.run.energy, -61.3031838851, 1e-5) << "the AFM-II fixed point of the imposed arm (re-banked 2026-11-25, re-judged 2026-11-26, 2026-12-11, 2026-12-18: eqSAD_Long's value)";
}


// ============================ THE SITE PARTITION ON THE UNIFORM ROUTE (controller ruling 2026-11-28, gate i) ============================
// CLAIM: the uniform XC route's integrated site moments are the Becke route's, on one model.  The raster has no site blocks, so it answers
// mu_A = Integral s_A (rho_up - rho_dn) through the structure's site partition read at its voxels (qcMesh::SitePartition: the periodic
// Becke partition at the mesh's own order and image eps, summed over each atom's images); the Becke mesh answers the same integral from its
// site blocks.  AFM-II is the case a broken partition cannot fake: the moments cancel in pairs, so a partition read at the wrong points
// (or a NaN read as zero, the 2026-11-28 on-nucleus defect: a 40^3 raster puts every MnO site on a voxel) gives ~0, not +-4.46.
// THE MODEL (one deck, two arms; only the mesh differs): MnO AFM-II LOWQ_SR, imposed (Shubnikov), IonicSAD, Kerker + Pulay 8/5, kT 5e-3,
// grids stated (accuracy 0: no pilot).  The Becke arm states the production entry mesh (40, L29).
namespace
{
nlohmann::json MnOSitePartitionDeck(bool uniform)
{
    nlohmann::json deck={
        {"structure","MnO_AFM2"}, {"basis",{{"data","VALENCE_LOWQ_SR"}}}, {"multiplicity",1}, {"spin","Polarized"}, {"seed","IonicSAD"},
        {"spins",{1,-1,0,0}}, {"ortho","CholeskyPivoted"}, {"orthoTol",1e-4}, {"accelerator","Null"}, {"imposeSymmetry",true},
        {"scf",{{"NMaxIter",200},{"minDeltaRhoPerElectron",1e-6},{"deltaRhoMeasure","MaxDeltaD"},{"minDeltaE","off"},{"minDeltaFD","off"},
                {"minVirial","off"},{"minFD","off"},{"startingRelaxRo",0.45},{"mergeTol",1e-4},{"pulayDepth",8},{"pulayStart",5},
                {"kerkerG0",1.0},{"useMOM",false},{"smearingkT",0.005}}},
        {"solid",{{"cutoffFactor",2.0}}},   // the ball stated (policy DensityBall): the start it always ran on
        {"accuracy",0}};
    deck["mesh"]=uniform ? nlohmann::json{{"cellKind","Uniform"}} : nlohmann::json{{"cellKind","Becke"},{"nRadial",40},{"angularDegree",29}};
    return deck;
}
rvec_t MnOSiteMoments(bool uniform)
{
    qchem::deck::RunSpec spec; qchem::deck::FromJson(MnOSitePartitionDeck(uniform), spec);
    const qchem::report::Run run(uniform ? "MnO_sitePartition_uniform" : "MnO_sitePartition_becke");
    auto calc=qchem::deck::PrepareAs<SolidCalculation>(spec);
    EXPECT_TRUE(calc);
    if (!calc) return {};
    const bool converged=bool(calc->Converge(qchem::deck::ScheduleToRun(spec)));
    EXPECT_TRUE(converged) << (uniform ? "uniform" : "Becke") << " arm";
    const rvec_t mu=calc->LastIterateTerms().charge.siteMoments;
    std::printf("[MnO site moments] %s:", uniform ? "uniform" : "Becke  ");
    for (size_t a=0; a<mu.size(); a++) std::printf(" %+.10f", mu[a]);
    std::printf("  E %.10f\n", calc->LastIterateTerms().GetTotalEnergy());
    return mu;
}
// THE TOLERANCES, MEASURED 2026-11-28 (lane B, both arms serial-equivalent at 4 threads):
//   uniform  +4.4587334010  -4.4587334514  +0.0000000392  +0.0000000253   E -61.3035913735
//   Becke    +4.4587312078  -4.4587312078  +0.0000000387  -0.0000000387   E -61.3031120635
// The routes differ by 2.2e-6 e on Mn (the two XC quadratures converge slightly different densities, 0.48 mHa apart, and integrate them by
// two partitions' quadratures) and by <= 6.4e-8 e on O.  kMnOSiteMomentTol = 1e-5 is 4.5x that: a broken partition is wrong by O(1) e
// (a cancelled AFM pair reads 0), and a change of thread count moves an SCF density at roundoff (Li's gate: 1e-8 Ha in E), which moves a
// moment ~1e-9 e -- four decades inside.  The shares themselves are bit-identical at any thread count (per-point, compressed in order).
// THE PAIR: the Becke mesh copies a site's orbit representative (exact), the raster computes each voxel's share from a gather centred on
// that voxel's cell, so the two Mn shares agree to the partition's image eps (1e-6 relative), not bitwise: |mu_0 + mu_1| = 5.0e-8 e
// MEASURED; kMnOPairTol = 1e-5 is eps x the integrated |m| (~10 e).
constexpr double kMnOSiteMomentTol=1e-5;
constexpr double kMnOPairTol=1e-5;
} // namespace
TEST(GPW_MnO, Γ_Uni_Shub_Pol_Smear_Kerker_Pulay_eqBecke_Long)
{
    const rvec_t mu=MnOSiteMoments(true), mb=MnOSiteMoments(false);
    ASSERT_EQ(mu.size(), 4u) << "the uniform raster answers one integrated moment per site (Mn, Mn, O, O)";
    ASSERT_EQ(mb.size(), 4u);
    for (size_t a=0; a<4; a++)
    {
        EXPECT_TRUE(std::isfinite(mu[a])) << "site " << a;
        EXPECT_NEAR(mu[a], mb[a], kMnOSiteMomentTol) << "site " << a << ": the uniform route's moment is the Becke route's";
    }
    EXPECT_GT(std::fabs(mu[0]), 4.0) << "the d^5 moment, not a cancelled pair";
    EXPECT_NEAR(mu[0], -mu[1], kMnOPairTol) << "AFM-II: the imposed Shubnikov group holds the pair opposite (to the partition's eps)";
}


// ============================ THE SHORT FIXED-D STATE (lane A 2026-11-29; controller ruling, option C; doc/OpenWork.md §3 "Tier escapes") ============================
// CLAIM (the twin): at the vendored converged D of MnO AFM-II k222 on the UNIFORM XC mesh, the SCF's first iterate holds its banked E and
// [F,D], and the pair routing agrees with every pair on the finest level to its calibration (IntegrationTests/GPW/FixedD.C says why).
// Why this cell: the escapes of 2026-11 (the absolute pair routing 4cb017f0, the k-fold's D-aware screen 3c973a2b8) moved TMO anchors at
// k222 and only the panel saw them, because their states sit on the Becke mesh, whose Phi tables make a SETUP cost minutes (NiO k222: 280 s,
// OpenWork §4).  The same chemistry on the uniform mesh -- Mn 3d and semicore, the O 2p, a magnetic d NLManifold, eight k-blocks -- costs seconds
// of setup.  THE MODEL: the site-partition deck's (above), LOWQ_SR, imposed Shubnikov, kT 5e-3, k222, grids stated (accuracy 0: no pilot).
// THE OWNER, GPW_MnO.k222_Uni_Shub_Pol_Smear_Kerker_Pulay_Anchor_Long (periodic tier), writes the state; refresh it only by the cp it prints.
namespace
{
const char* kMnOUniState="MnO_AFM2_k222_Uni_SR";
nlohmann::json MnOUniK222Deck()
{
    nlohmann::json deck=MnOSitePartitionDeck(true);
    deck["kmesh"]={2,2,2};
    deck["scf"]["minDeltaRhoPerElectron"]=1e-8;   // max|dD| 1e-8: the state is a fixed point to well inside the twin's gates
    return deck;
}
} // namespace

TEST(GPW_MnO, k222_Uni_Shub_Pol_Smear_Kerker_Pulay_Anchor_Long)   // ~3.5 min serial, 17 iterations: the periodic tier (it owns the vendored state)
{
    nlohmann::json deck=MnOUniK222Deck();
    const std::string written=qchem::panel::RefreshPath(kMnOUniState);
    deck["state"]={{"save",written}};
    qchem::deck::RunSpec spec; qchem::deck::FromJson(deck, spec);
    const qchem::report::Run run("MnO_k222_uniform_cold");
    auto calc=qchem::deck::PrepareAs<SolidCalculation>(spec);
    ASSERT_TRUE(calc);
    ASSERT_TRUE(bool(calc->Converge(qchem::deck::ScheduleToRun(spec))));
    auto R=calc->Result();
    ASSERT_TRUE(R) << Why(R);
    EXPECT_NEAR(R->TotalCharge(), 26.0, 1e-6);
    // Banked 2026-11-29 (lane A, serial, max|dD| 1e-8): -61.3325920728.  A move is re-judged by pin 10 on the twin's own routes (every
    // pair on the finest level, the tighter collocation floor), never refreshed.
    // RE-JUDGED 2026-12-11 (lane H, pin 10): the magnetic k-fold (4 of the 8 k blocks, under the Shubnikov group's sigma=None subgroup)
    // moved it +2.94e-7 to -61.3325917785.  Not the SCF stop (both arms at max|dD| 1e-10 land on the same values).  The independent
    // route, the D-aware screen two decades tighter (solid.tolerances.densityEps 1e-12): full mesh -61.3325914319, fold -61.3325914297,
    // 2.2e-9 apart.  Each default sits its own screen error below that (full -6.41e-7, fold -3.49e-7; the fixed-D screening dE reads
    // -6.409e-7 / -3.488e-7), so the screen rules on the k-summed |P(R)| differently on the folded blocks, and the fold is the CLOSER.
    // RE-JUDGED 2026-12-11 (lane A, pin 10; the static V_long route's quadrature floor on the absolute pair bound): -61.3325920728 ->
    // -61.3326010439 (-8.97 uHa, 17 iterations as before), 5e-10 from the fixed-D twin's E1 at the vendored D, so the twin's judgement is
    // this anchor's: the independent route (vlocEps + pairRoutingEps 1e-12) reads the new value 3.97 uHa high, the old one 12.9 uHa.
    // MERGED 2026-12-12 (land67 + lane A): the two moves ADD, -61.3325917785 - 8.96 uHa = -61.3326007364 (17 iterations), the fold's
    // value under the static V_long floor; at the folded state the fixed-D twin's E1 agrees to 5e-10 (its judgement below).
    // RE-JUDGED 2026-12-18 (lane A, pin 10; the geometry-only collocation default, policy.dAwareScreen off, user "1. yes, build A";
    // controller OK 2026-12-18 after the panel sweep):
    // -61.3326007364 -> -61.3326004141 (+3.22e-7, 17 iterations), the D-aware box's truncation of rho[D]; the fixed-D twin moved
    // +3.24e-7, and its screening route (densityEps tightened, the same D) reads 1.2e-9 away.
    // ~/Code/qchem6-runs/sweeps/LastTest.panel.lane-a-veefit.log.
    EXPECT_NEAR(R->Energy(), -61.3326004141, 1e-7) << "the cold k222 uniform anchor";
    qchem::panel::PrintRefresh(kMnOUniState, written);
    // THE ROUTES at the converged D (the twin's pins leave them here): measured 2026-11-29 routing dE -5.5e-9, screening dE -6.4e-7.
    // The screen is ungated: it has no stated energy bound, and per-block collocation reads 4.5e-8 against the same floor (OpenWork §3
    // "Tier escapes"), so it is printed for the pin-10 re-judge.
    const auto routes=qchem::fixedD::AuditRoutes(*calc);
    EXPECT_LT(std::fabs(routes.routingΔE), qchem::fixedD::RoutingDelivered(/*MnO AFM-II: 2 Mn + 2 O*/4)) << "the pair routing against every pair on the finest level";
}

TEST(GPW_MnO, k222_Uni_Shub_Pol_Smear_Saved_FixedDHoldsItsAnchor)
{
    nlohmann::json deck=MnOUniK222Deck();
    deck["state"]={{"restartFrom",qchem::panel::VendoredState(kMnOUniState)}};
    // The twin's deck IS the owner's: an exact restore, no stated difference.  PINS ONLY (withRoutes false): each route rebuilds a
    // Hamiltonian (~30 s here), and the owner audits both at its converged D.  RED ON REVERT, measured 2026-11-29: the relative pair rule
    // (4cb017f0 reverted) moves E1 -170 uHa; the per-block collocation instead of the k-fold (3c973a2b8) +0.67 uHa.
    // The producer ran the D-aware collocation screen (the default until 2026-12-18): stated, so the restore names it.
    const auto p=qchem::fixedD::MeasureDeck(deck, {"policy.dAwareScreen"}, /*withRoutes*/false);
    // RE-PINNED 2026-12-11 (lane H): the state was refreshed onto the magnetic k-fold (4 blocks; the owner's re-judge above, pin 10), and
    // E1 is the owner's new E to 1e-10.  [F,D] at the folded state reads 5.6841e-8.
    // RE-JUDGED 2026-12-11 (lane A, pin 10; the static V_long route's quadrature floor on the absolute pair bound): E1 -61.3325920728 ->
    // -61.3326010434 (-8.97 uHa).  The independent route at the same D (gpwprobe routing-audit, vlocEps + pairRoutingEps 1e-12) reads the new
    // value 3.97 uHa high and so the old one 12.9 uHa: a correction; the 4 uHa left is this deck's vlocEps (accuracy 0: the no-target 1e-5).
    // The state is no longer the new Hamiltonian's fixed point, so [F,D] at it rose 5.0e-8 -> 3.9e-5; not refreshed (the claim is the pin).
    // MERGED 2026-12-12 (land67 + lane A): at lane H's folded state E1 -61.3325917785 -> -61.3326007359 (-8.96 uHa, the same floor move);
    // at that D every pair on the finest level (pairRoutingEps 1e-300) reads -6.7 nHa, and vlocEps + pairRoutingEps 1e-12 3.97 uHa (as before
    // the fold: the deck's no-target vlocEps 1e-5).  ~/Code/qchem6-runs/anchors/lane-a-pairrouting/merge67/mno_uni_k222.audit.log.
    // RE-JUDGED 2026-12-18 (lane A, pin 10; the geometry-only collocation default, policy.dAwareScreen off, user "1. yes, build A"; the
    // vendored state's producer ran it ON, stated above until the periodic tier refreshes it):
    // -61.3326007359 -> -61.3326004120 (+3.24e-7).  The D-aware box truncated rho[D] (a truncation that moved with D); the geometry-only
    // boxes are its superset.  At the same D the screening route (densityEps tightened) now reads 1.2e-9 away, where it read -6.4e-7 under
    // the D-aware screen (the owner's note above).  ~/Code/qchem6-runs/anchors/lane-a-veefit/fixedD.log.
    EXPECT_NEAR(p.E1, -61.3326004120, 1e-8) << "the first iterate's energy at the vendored D";
    // [F,D] 5.0161e-8 measured (the state's max|dD| 1e-8 convergence); a weak detector beside E1 (the routing revert moved it 0.07%).
    // Re-measured 2026-12-06 (lane A, exact resume row 1 measured at D_out, OpenWork [G7]): an exact resume's first row now reads
    // [F[D_out],D_out], one diagonalisation past the vendored D, where it read F[D_in] against the restored orbitals, 5.0224e-8.  The
    // MEASURE changed, not the state: E1 is unmoved.
    // Merged (land67 + lane A): 1.175466e-4 at lane H's folded state, which is not the floor's fixed point (not refreshed, as above).
    // Re-judged with E1 above (2026-12-18): 1.175466e-4 -> 1.175869e-4 (+0.03%).
    EXPECT_NEAR(p.FD1, 1.175869e-4, 1e-3*1.175869e-4) << "the first iterate's [F,D] one diagonalisation past the vendored D";
}
