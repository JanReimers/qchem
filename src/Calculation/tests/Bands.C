// File: Bands.C  e_n(k) along a k-path at the CONVERGED density, no SCF (OpenWork item 3; lane G 2026-12-11, laneG-band-dispersion-signature.md,
// the signature the controller approved with three changes: the +U occupations stay the run's, the edges are per spin, a policy row).
//
// THE GATE (an identity, fixed D): a path through the run's OWN k-points.  There the path basis's blocks are the run's blocks rebuilt, and
// the path Hamiltonian is the run's rebuilt over them, both refreshed at the same converged density -- so its bands must equal the run's own
// basis and Hamiltonian diagonalised at that density (\c RunBasisBandsAtConvergedD, the friend door) to ROUNDOFF.  A term that read the
// density as a matrix on its own basis (the +U occupations n are the likeliest) would break it by far more.  Beside it: e(k) = e(-k) and a
// star partner, the per-spin edges of an insulator, the corner ticks and arc length, and each refusal by name.
#include <gtest/gtest.h>
#include <cmath>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>
#include "forward.H"
import qchem.SolidCalculation;
import qchem.Symmetry.Spin;
import qchem.Lattice_3D;
import qchem.Structure;
import qchem.UnitCell;
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.SCFParams;
import qchem.Types;
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)

using namespace qchem;

//! The friend: the band engine on the run's own basis and Hamiltonian at the converged density.
class BandsTests
{
public:
    static std::vector<SolidCalculation::BandBlock> RunBands(const SolidCalculation& c, size_t n) {return c.RunBasisBandsAtConvergedD(n);}
};

namespace {

using BP=SolidCalculation::BandPath;
using Why=SolidCalculation::BandRefusal::Why;

//! Diamond Si, SIPP_SR on MnD, 8 electrons, densityEcut 20, k222, converged tightly (CrystalOrbitals' Si).  \a U_eV > 0 puts a +U on
//! site 0's p NLManifold: a +U term over a multi-k basis, the short tier's twin of the vendored MnO magnet (IntegrationTests/GPW/MnO.C).
struct SiRun
{
    std::unique_ptr<Lattice_3D>               lat;
    std::shared_ptr<const BasisSet::Real_BS>  mol;
    std::unique_ptr<SolidCalculation>         calc;
};
SiRun& Si(bool polarized, double U_eV)
{
    // A MUTABLE STATIC, justified: it holds one converged Si run per (spin, U) arm, so a TestMate or whole-suite run converges each arm
    // once, not once per case (ctest runs each case in its own process).  The runs are a pure function of the fixed inputs above; gtest
    // runs cases on one thread, so nothing races.
    static std::map<std::pair<bool,double>, SiRun> cache;
    const auto key=std::make_pair(polarized, U_eV);
    if (auto i=cache.find(key); i!=cache.end()) return i->second;
    SiRun& r=cache[key];
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    r.lat=std::make_unique<Lattice_3D>(cell, ivec3_t(2,2,2));
    r.mol=std::shared_ptr<const BasisSet::Real_BS>(
        BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::SIPP_SR, &cell, BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    SCFParams p;
    p.NMaxIter=80; p.MinΔρPerElectron=1e-8; p.MinΔE=1e-11; p.MinΔFD=1e-8; p.MinVirial=std::nullopt; p.MinFD=std::nullopt;
    RunOptions o{.Nelec=8, .multiplicity=polarized ? 1 : 0, .spin=polarized ? SpinGroup::Polarized : SpinGroup::UnPolarized, .species={{"Si",4}},
                 .label="bands", .scf=p, .solid={.densityEcut=20.0}};
    if (U_eV>0.0)
    {
        o.solid.hubbard={HubbardU_SiteLMultiplets(0, 1, U_eV)};
        if (polarized) o.spins={0, 0};   // a polarized +U run states its ordering (R2.5): non-magnetic Si, the +U term on two channels
    }
    r.calc=SolidCalculation::Prepare(std::make_shared<SolidSetup>(*SolidSetup::Resolve(*r.lat, r.mol, o))).TakeValue();
    EXPECT_TRUE(r.calc->Converge()) << "the Si reference run must converge";
    return r;
}

bool SameK(const rvec3_t& a, const rvec3_t& b) {return std::abs(a.x-b.x)<1e-12 && std::abs(a.y-b.y)<1e-12 && std::abs(a.z-b.z)<1e-12;}

//! THE IDENTITY: a path through every k-point the run holds (its blocks' own k, in block order, one point per segment) gives, at each
//! of them, the run's own basis and Hamiltonian diagonalised at the converged density -- per spin, to roundoff.
void ExpectTheMeshPointsAreTheRunsBands(bool polarized, double U_eV)
{
    SiRun& si=Si(polarized, U_eV);
    ASSERT_TRUE(si.calc->Result());
    const size_t nb=8;
    const auto run=BandsTests::RunBands(*si.calc, nb);
    BP path;
    for (const auto& b : run)
        if (b.s!=Spin::Down && (path.corners.empty() || !SameK(path.corners.back(), b.k))) path.corners.push_back(b.k);
    if (path.corners.size()<2) path.corners.push_back(path.corners.front());   // a one-block run: the path repeats its point
    path.pointsPerSegment=1;
    auto B=si.calc->MakeBands(path, nb);
    ASSERT_TRUE(B) << B.Error().details;
    ASSERT_EQ(B->k.size(), path.corners.size());
    ASSERT_EQ(B->down.rows(), polarized ? B->up.rows() : 0u);
    double worst=0.0, scale=0.0;
    size_t matched=0;
    for (const auto& b : run)
        for (size_t p=0;p<B->k.size();p++)
        {
            if (!SameK(B->k[p], b.k)) continue;
            const rmat_t& M = b.s==Spin::Down ? B->down : B->up;
            ASSERT_EQ(M.columns(), b.e.size());
            for (size_t j=0;j<b.e.size();j++) {worst=qchem::NanMax(worst, std::abs(M(p,j)-b.e[j])); scale=qchem::NanMax(scale, std::abs(b.e[j]));}
            matched++;
            break;
        }
    EXPECT_EQ(matched, run.size()) << "every run block's k lies on the path";
    std::printf("[bands] %s U=%g: max |e_path - e_run| = %.3e Ha over %zu blocks (|e| up to %.3f)\n",
                polarized ? "Pol" : "UnPol", U_eV, worst, matched, scale);
    // ROUNDOFF: the same matrices assembled in another order on another basis object; eigenvalues of size ~1 Ha.
    EXPECT_LT(worst, 1e-10) << "the path pass at the run's own k must be the run's own Hamiltonian at the converged density";
}

TEST(Bands, MeshPointsAreTheRunsBands_UnPol)    {ExpectTheMeshPointsAreTheRunsBands(false, 0.0);}
TEST(Bands, MeshPointsAreTheRunsBands_Pol)      {ExpectTheMeshPointsAreTheRunsBands(true,  0.0);}
TEST(Bands, MeshPointsAreTheRunsBands_Pol_U)    {ExpectTheMeshPointsAreTheRunsBands(true,  3.0);}

//! +U and a path OFF the run's mesh: the term's occupations come from the run's blocks, its Fock matrix goes on the path's.
TEST(Bands, APathOffTheMeshCarriesTheUTermToo)
{
    SiRun& si=Si(true, 3.0);
    const auto run=BandsTests::RunBands(*si.calc, 8);
    const auto B=si.calc->MakeBands({.corners={{0,0,0}, {0.5,0,0}}, .labels={"Γ","L"}, .pointsPerSegment=2}, 8);
    ASSERT_TRUE(B) << B.Error().details;
    size_t matched=0;
    for (const auto& b : run)
        for (size_t p : {size_t(0), size_t(2)})                    // the path's two mesh points: the run's own bands
            if (SameK(b.k, B->k[p]))
            {
                matched++;
                for (size_t j=0;j<8;j++) EXPECT_NEAR((b.s==Spin::Down ? B->down : B->up)(p,j), b.e[j], 1e-10) << "point " << p << " band " << j;
            }
    EXPECT_EQ(matched, 4u) << "two points, two spins";
}

//! The levels the run REPORTS (eigenvalues of its last Fock, built at the D_in the mixer handed it) against the bands at the converged
//! D_out: apart only by the SCF's own convergence, which this run stops at Δρ/N 1e-8.
TEST(Bands, MeshPointsAreTheRunsLevels_UnPol)
{
    SiRun& si=Si(false, 0.0);
    const auto run=BandsTests::RunBands(*si.calc, 8);
    BP path;
    for (const auto& b : run) if (path.corners.empty() || !SameK(path.corners.back(), b.k)) path.corners.push_back(b.k);
    path.pointsPerSegment=1;
    auto B=si.calc->MakeBands(path, 8);
    ASSERT_TRUE(B) << B.Error().details;
    double worst=0.0;
    for (const auto& L : si.calc->MakeLevels())
        for (size_t p=0;p<B->k.size();p++)
            if (SameK(B->k[p], L.k))
            {
                double best=1e300;
                for (size_t j=0;j<B->up.columns();j++) best=std::min(best, std::abs(B->up(p,j)-L.e));
                if (L.e<B->up(p, B->up.columns()-1)+1e-9) worst=std::max(worst, best);
            }
    std::printf("[bands] max |e_path - level| = %.3e Ha\n", worst);
    EXPECT_LT(worst, 1e-6) << "a reported level is not a band at its own k";
}

//! e(k) = e(-k) (time reversal), and a permutation of the fractional components (an operation of the fcc point group, which diamond keeps)
//! gives the same bands: three path points (k, Γ, -k) and a partner, none of them a run k-point.
TEST(Bands, TimeReversalAndAStarPartner)
{
    SiRun& si=Si(false, 0.0);
    auto B=si.calc->MakeBands({.corners={{0.25,0.125,0.0}, {-0.25,-0.125,0.0}, {0.125,0.25,0.0}}, .labels={"k","-k","Pk"}, .pointsPerSegment=2}, 8);
    ASSERT_TRUE(B) << B.Error().details;
    ASSERT_EQ(B->k.size(), 5u);
    EXPECT_TRUE(SameK(B->k[1], rvec3_t(0,0,0))) << "the segment's midpoint is Γ";
    double tr=0.0, star=0.0;
    for (size_t j=0;j<B->up.columns();j++)
    {
        tr  =qchem::NanMax(tr,   std::abs(B->up(0,j)-B->up(2,j)));
        star=qchem::NanMax(star, std::abs(B->up(0,j)-B->up(4,j)));
    }
    EXPECT_LT(tr,   1e-9) << "e(k) = e(-k)";
    EXPECT_LT(star, 1e-9) << "e at a star partner";
}

//! The path's bookkeeping: ticks at the corners, the arc length cumulative and |Δk| Cartesian, the bands ascending.
TEST(Bands, TicksDistanceAndOrder)
{
    SiRun& si=Si(false, 0.0);
    auto B=si.calc->MakeBands({.corners={{0,0,0}, {0.5,0,0.5}, {0.5,0.5,0.5}}, .labels={"Γ","X","L"}, .pointsPerSegment=4}, 6);
    ASSERT_TRUE(B) << B.Error().details;
    ASSERT_EQ(B->k.size(), 9u);
    ASSERT_EQ(B->ticks.size(), 3u);
    EXPECT_EQ(B->ticks[0], std::make_pair(size_t(0), std::string("Γ")));
    EXPECT_EQ(B->ticks[1], std::make_pair(size_t(4), std::string("X")));
    EXPECT_EQ(B->ticks[2], std::make_pair(size_t(8), std::string("L")));
    EXPECT_EQ(B->up.columns(), 6u);
    EXPECT_EQ(B->distance[0], 0.0);
    for (size_t p=1;p<B->k.size();p++) EXPECT_GT(B->distance[p], B->distance[p-1]);
    // each segment's points are evenly spaced, so the arc length is linear in the index
    EXPECT_NEAR(B->distance[2]-B->distance[0], 2.0*(B->distance[1]-B->distance[0]), 1e-12);
    for (size_t p=0;p<B->k.size();p++) for (size_t j=1;j<B->up.columns();j++) EXPECT_LE(B->up(p,j-1), B->up(p,j)+1e-14);
}

//! A SYMMETRY-REDUCED RUN, and a path labelled on the run's own mesh: the wedge's blocks carry star weights and the path's do not, so at one k the
//! two sets hold DIFFERENT blocks.  The density is on the run's and the Fock matrix on the path's, and each must be read against its own
//! integrals; the bands at the run's k stay the run's.
TEST(Bands, AReducedMeshsOwnKPointsAreTheRunsBands)
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    const Lattice_3D lat(cell, ivec3_t(2,2,2));
    const std::shared_ptr<const BasisSet::Real_BS> mol(
        BasisSet::Gaussian::Factory(BasisSet::Gaussian::BasisSetData::SIPP_SR, &cell, BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
    SCFParams p;
    p.NMaxIter=80; p.MinΔρPerElectron=1e-8; p.MinΔE=1e-11; p.MinΔFD=1e-8; p.MinVirial=std::nullopt; p.MinFD=std::nullopt;
    RunOptions o{.Nelec=8, .species={{"Si",4}}, .imposeSymmetry=true, .label="bands, reduced", .scf=p, .solid={.densityEcut=20.0}};
    const auto calc=SolidCalculation::Prepare(std::make_shared<SolidSetup>(*SolidSetup::Resolve(lat, mol, o))).TakeValue();
    ASSERT_TRUE(calc->Converge());
    const auto run=BandsTests::RunBands(*calc, 8);
    ASSERT_LT(run.size(), 8u) << "the k222 mesh must have been reduced, or the gate is vacuous";
    BP path{.pointsPerSegment=1};
    for (const auto& b : run) path.corners.push_back(b.k);
    ASSERT_GE(path.corners.size(), 2u);
    const auto B=calc->MakeBands(path, 8);
    ASSERT_TRUE(B) << B.Error().details;
    for (size_t i=0;i<run.size();i++)
        for (size_t j=0;j<8;j++) EXPECT_NEAR(B->up(i,j), run[i].e[j], 1e-10) << "k " << i << " band " << j;
}

//! A corner off every small fraction (an HPKOT point at an irrational eta) is SNAPPED to the fine grid, within half a division; a corner
//! past the first zone is the same Bloch block as its image (k and k + G), so (3/2, 0, 0) gives the bands of (1/2, 0, 0).
TEST(Bands, AnOffFractionCornerSnapsAndAnImageIsTheSameBlock)
{
    SiRun& si=Si(false, 0.0);
    auto B=si.calc->MakeBands({.corners={{0,0,0}, {0.123456789,0,0}}, .pointsPerSegment=1}, 6);
    ASSERT_TRUE(B) << B.Error().details;
    EXPECT_NEAR(B->k.back().x, 0.123456789, 0.5/double(SolidCalculation::kFineGrid));
    auto img=si.calc->MakeBands({.corners={{0.5,0,0}, {1.5,0,0}}, .pointsPerSegment=1}, 6);
    ASSERT_TRUE(img) << img.Error().details;
    for (size_t j=0;j<img->up.columns();j++) EXPECT_NEAR(img->up(0,j), img->up(1,j), 1e-12) << "k and k + G are one block";
}

//! THE STANDARD PATH (HPKOT on spglib, user ruling 2026-12-11): Si is cF2, its path Γ-X-U|K-Γ-L-W-X has one JUMP, drawn as one tick
//! "U|K" with no arc length across it; and the bands along it run.
TEST(Bands, SiliconsStandardPathIsHPKOTsWithItsJump)
{
    SiRun& si=Si(false, 0.0);
    auto path=si.calc->MakeStandardBandPath(3);
    ASSERT_TRUE(path) << path.Error().details;
    EXPECT_NE(path->source.find("cF2"), std::string::npos) << path->source;
    EXPECT_EQ(path->labels, (std::vector<std::string>{"Γ","X","U","K","Γ","L","W","X"}));
    EXPECT_EQ(path->breaks, (std::vector<size_t>{2})) << "the jump U|K";
    auto B=si.calc->MakeBands(*path, 6);
    ASSERT_TRUE(B) << B.Error().details;
    std::vector<std::string> ticks;
    for (const auto& [i, l] : B->ticks) ticks.push_back(l);
    EXPECT_EQ(ticks, (std::vector<std::string>{"Γ","X","U|K","Γ","L","W","X"}));
    const size_t u=B->ticks[2].first;   // U's point; K's follows it at the same abscissa
    EXPECT_EQ(B->distance[u+1], B->distance[u]) << "no arc length across the jump";
    EXPECT_EQ(B->k.size(), 1u+6u*3u+1u) << "Γ, then 6 segments of 3 points, and K's own point after the jump";
}

//! An insulator's edges: gapped, the VBM below the CBM, the Fermi level at the VBM; unpolarized, the two channels' edges are one.
TEST(Bands, AnInsulatorsEdges)
{
    SiRun& si=Si(false, 0.0);
    auto B=si.calc->MakeBands({.corners={{0,0,0}, {0.5,0,0.5}}, .pointsPerSegment=2}, 8);
    ASSERT_TRUE(B) << B.Error().details;
    const auto& E=B->edgesUp;
    EXPECT_TRUE(E.gapped);
    ASSERT_TRUE(E.vbm && E.cbm);
    EXPECT_LT(*E.vbm, *E.cbm);
    EXPECT_EQ(E.eFermi, *E.vbm);
    EXPECT_EQ(B->edgesDown.vbm, E.vbm);
    EXPECT_EQ(B->edgesDown.cbm, E.cbm);
    EXPECT_TRUE(B->down.rows()==0) << "an unpolarized run has one channel";
}

//! Each refusal names its reason.
TEST(Bands, RefusalsNameTheirReason)
{
    SiRun& si=Si(false, 0.0);
    auto one=si.calc->MakeBands({.corners={{0,0,0}}}, 4);
    ASSERT_FALSE(one);
    EXPECT_EQ(one.Error().why, Why::BadPath);
    auto labels=si.calc->MakeBands({.corners={{0,0,0}, {0.5,0,0}}, .labels={"Γ"}}, 4);
    ASSERT_FALSE(labels);
    EXPECT_EQ(labels.Error().why, Why::BadPath);
    auto pastTheEnd=si.calc->MakeBands({.corners={{0,0,0}, {0.5,0,0}}, .breaks={1}}, 4);
    ASSERT_FALSE(pastTheEnd);
    EXPECT_EQ(pastTheEnd.Error().why, Why::BadPath);

    // NOT CONVERGED: a prepared run that has not iterated.
    {
        SCFParams p; p.NMaxIter=40;
        RunOptions o{.Nelec=8, .species={{"Si",4}}, .label="bands not converged", .scf=p, .solid={.densityEcut=20.0}};
        auto c=SolidCalculation::Prepare(std::make_shared<SolidSetup>(*SolidSetup::Resolve(*si.lat, si.mol, o))).TakeValue();
        auto r=c->MakeBands({.corners={{0,0,0}, {0.5,0,0}}}, 4);
        ASSERT_FALSE(r);
        EXPECT_EQ(r.Error().why, Why::NotConverged);
    }
    // THE PLANE-WAVE BASIS builds Γ only: refused before any SCF.
    {
        SCFParams p; p.NMaxIter=40;
        RunOptions o{.Nelec=8, .species={{"Si",4}}, .label="bands pw", .scf=p};
        o.solid.orbitalBasis=RunOptions::Solid::OrbitalBasis::PlaneWave; o.solid.planeWaveEcut=4.0;
        const Lattice_3D gamma(si.lat->GetUnitCell(), ivec3_t(1,1,1));
        auto c=SolidCalculation::Prepare(std::make_shared<SolidSetup>(*SolidSetup::Resolve(gamma, si.mol, o))).TakeValue();
        auto r=c->MakeBands({.corners={{0,0,0}, {0.5,0,0}}}, 4);
        ASSERT_FALSE(r);
        EXPECT_EQ(r.Error().why, Why::PlaneWaveBasis);
    }
    // EXACT EXCHANGE has no periodic route: the setup refuses a hybrid first (SolidSetup's ForeignOption), so MakeBands' own refusal is
    // the guard for the day one lands, and no solid can reach it today.
}

} // namespace
