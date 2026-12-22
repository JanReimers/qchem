// File: RasterLadderUT.C  THE RASTER LADDER (V-BS-RASTER step 1): the ONE ladder MakeRasterLadder builds per geometry point is the one
// every GPW block of that point runs on, and the one that reports the grids.
//
// What the ladder FILES (grids.ladder, written into the caller's "grids" scope by EmitGpwGrids) is its own levels, bit for bit; a
// factory handed a ladder shares it, and refuses one built from other settings; V_loc long's audit row is a pure function of the
// ladder and the PP sharpness it was sized with.  Cases span the ladder's branches: Si Γ and k222 (narrow exponent range, the
// completion rung), a MnO-scale rocksalt (a wide range: several coarse levels), an O2 box (a big cubic cell), the HartreeOnly routing,
// the explicit mgridEcuts list and a non-default progression factor.
#include "gtest/gtest.h"
#include <memory>
#include <stdexcept>
#include <string>
import qchem.UnitCell;
import qchem.Lattice_3D;
import qchem.BasisSet;
import qchem.BasisSet.Gaussian.Point.Factory;      // Gaussian::Factory (the molecular basis)
import qchem.BasisSet.Lattice.BasisSet;            // GPWFactory, GPWParams, EmitGpwGrids, MakeRasterLadder, ResolveImposition
import qchem.Pseudopotential.GTH_Potentials;       // GetGTH (a local PP to size V_long's ladder for)
import qchem.Reporting;                            // the run the blocks file their grids into (a test may read it)
import qchem.Types;
import qchem.Structure.MeshFactory;   // MakeMeshMaker (the GPW block demands its cell's mesh maker, V-MESH-FACTORY §4.4)
import qchem.BasisSet.PlaneWave.Evaluators;        // PW_Grid_Evaluator, CubeRaster, NyquistRaster (a unit test may reach the grid)
import qchem.ReciprocalLattice;                    // the cell's reciprocal (the level G sets)
import qchem.Math;                                 // Pi
import qchem.Vector3D;                             // norm, * (the dot product)

using namespace qchem;
using BasisSet::Real_BS;
using BasisSet::Gaussian::BasisSetData;

namespace
{
std::shared_ptr<const Real_BS> Mol(BasisSetData d, const Structure& st)
{
    return std::shared_ptr<const Real_BS>(BasisSet::Gaussian::Factory(d, &st, BasisSet::Gaussian::Engine::MnD, BasisSet::Gaussian::Angular::Cartesian));
}

//! Every level the ladder files (grids.ladder) is its own: FFT divisions, cutoff (bitwise), |{G}| and role.
void ExpectSameLadder(const Lattice_3D& lat, std::shared_ptr<const Real_BS> mol, BasisSet::Lattice::GPWParams p, const std::string& name)
{
    if (!p.rasterGrids) p.rasterGrids=std::make_shared<qcMesh::RasterGridRegistry>();   // the test is its own point
    const auto ladder=BasisSet::Lattice::MakeRasterLadder(lat, mol, p);
    report::json filed;
    {
        report::Run run("raster ladder "+name);
        {
            report::Section grids("grids");
            BasisSet::Lattice::EmitGpwGrids(*ladder, *mol, ResolveImposition(lat, {}), lat.GetUnitCell());
        }
        filed=report::CurrentRunReport()["grids"]["ladder"];
    }
    ASSERT_TRUE(ladder->DensityGrid()) << name;
    const auto& L=ladder->Levels();
    EXPECT_EQ(L.levels.front(), ladder->DensityGrid()) << name << ": level 0 IS the density grid";
    ASSERT_EQ(filed.size(), L.levels.size()) << name << ": level count";
    for (size_t l=0; l<L.levels.size(); l++)
    {
        const auto& row=filed[l];
        const ivec3_t N=L.N[l];
        EXPECT_EQ(row["N"][0].get<int>(), N.x) << name << " L" << l;
        EXPECT_EQ(row["N"][1].get<int>(), N.y) << name << " L" << l;
        EXPECT_EQ(row["N"][2].get<int>(), N.z) << name << " L" << l;
        EXPECT_EQ(row["ecut"].get<double>(), L.ecut[l]) << name << " L" << l << ": the cutoff, bitwise";
        EXPECT_EQ(row["nG"].get<long>(), long(L.levels[l]->size())) << name << " L" << l;
        const std::string role = l==0 ? "reference" : (l>=L.nBase ? "rung" : "coarse");
        EXPECT_EQ(row["role"].get<std::string>(), role) << name << " L" << l;
    }
    // THE PREDICTED SIZES (PredictRasterLadderSizes, no level built) are the built ladder's, level for level, and its rung shape.
    const auto z=BasisSet::Lattice::PredictRasterLadderSizes(lat, mol, p);
    ASSERT_EQ(z.N.size(), L.N.size()) << name << ": predicted level count";
    for (size_t l=0; l<L.N.size(); l++)
    {
        EXPECT_EQ(z.N[l].x, L.N[l].x) << name << " predicted L" << l;
        EXPECT_EQ(z.N[l].y, L.N[l].y) << name << " predicted L" << l;
        EXPECT_EQ(z.N[l].z, L.N[l].z) << name << " predicted L" << l;
        EXPECT_EQ(z.ecut[l], L.ecut[l]) << name << " predicted L" << l << ": the cutoff, bitwise";
    }
    EXPECT_TRUE(z.rung==ladder->DensityRungShape()) << name << ": the predicted rung shape";
}

FCCUnitCell SiDiamond()
{
    FCCUnitCell cell(10.26);
    cell.AddAtom(14, {0,0,0});
    cell.AddAtom(14, {0.25,0.25,0.25});
    return cell;
}
FCCUnitCell MnORocksalt()
{
    FCCUnitCell cell(8.40);
    cell.AddAtom(25, {0,0,0});
    cell.AddAtom(8,  {0.5,0.5,0.5});
    return cell;
}
UnitCell O2Box()
{
    const double a=16.0, d=2.282;
    UnitCell cell(a);
    cell.AddAtom(8, {0.5-0.5*d/a,0.5,0.5});
    cell.AddAtom(8, {0.5+0.5*d/a,0.5,0.5});
    return cell;
}
}

TEST(RasterLadder, SiGammaAndK222FileTheirOwnLevels)
{
    const auto cell=SiDiamond();
    const Lattice_3D g(cell, ivec3_t(1,1,1)), k(cell, ivec3_t(2,2,2));
    const auto mol=Mol(BasisSetData::SIPP, *g.GetStructure());
    ExpectSameLadder(g, mol, {.densityEcut=20.0}, "Si Γ Ecut 20");
    ExpectSameLadder(g, mol, {},                  "Si Γ auto floor");
    ExpectSameLadder(k, mol, {.densityEcut=20.0}, "Si k222 Ecut 20");
}

TEST(RasterLadder, AWideExponentRangeFilesLevelForLevel)
{
    const auto cell=MnORocksalt();
    const Lattice_3D lat(cell, ivec3_t(1,1,1));
    const auto mol=Mol(BasisSetData::VALENCE_LOWQ_SR, *lat.GetStructure());
    ExpectSameLadder(lat, mol, {}, "MnO auto floor");
    ExpectSameLadder(lat, mol, {.rasterFields=BasisSet::PlaneWave::RasterFields::HartreeOnly}, "MnO HartreeOnly");
}

TEST(RasterLadder, ABoxedMoleculeAndTheLadderKnobsFileTheirLevels)
{
    const auto cell=O2Box();
    const Lattice_3D lat(cell, ivec3_t(1,1,1));
    const auto mol=Mol(BasisSetData::VALENCE_LOWQ_SR, *lat.GetStructure());
    ExpectSameLadder(lat, mol, {.densityEcut=40.0}, "O2 box Ecut 40");
    ExpectSameLadder(lat, mol, {.densityEcut=40.0, .ladderFactor=3.0}, "O2 box progression 3");
    BasisSet::Lattice::GPWParams mg{.densityEcut=40.0, .rasterGrids=std::make_shared<qcMesh::RasterGridRegistry>()};
    mg.tol.mgridEcuts={13.33, 4.444};
    ExpectSameLadder(lat, mol, mg, "O2 box mgridEcuts");
}

//! The completion rung on an integer multiple of L0's raster (XCRungFeed C): a stated raster, predicted and built alike.
TEST(RasterLadder, TheRungOnAMultipleOfL0FilesItsLevels)
{
    const auto cell=SiDiamond();
    const Lattice_3D g(cell, ivec3_t(1,1,1));
    const auto mol=Mol(BasisSetData::SIPP, *g.GetStructure());
    BasisSet::Lattice::GPWParams c{.densityEcut=20.0, .rasterGrids=std::make_shared<qcMesh::RasterGridRegistry>()};
    c.tol.xcRungFeed=BasisSet::Gaussian::XCRungFeed::RungMultiple;
    ASSERT_TRUE(BasisSet::Lattice::MakeRasterLadder(g, mol, c)->DensityRungShape().HasRung()) << "the case must carry a completion rung";
    ExpectSameLadder(g, mol, c, "Si Γ Ecut 20, rung C");
}

//! THE PREDICTOR (PlaneWave::PredictFFTGrid, lane B 2026-12-01): an evaluator's FFT divisions without its {G}, equal to the built
//! evaluator's to the integer over oblique, cubic, strained-with-a-sizing-box and elongated cells, cutoffs from a near-empty sphere to
//! a big one, and rasters from the ball's own to a raised Nyquist radius.  A disagreement would size a resource refusal wrongly (and
//! the ladder would throw on it at build).
TEST(RasterLadder, ThePredictedFFTGridIsTheBuiltOneOverCellsCutoffsAndRasters)
{
    UnitCell sized=SiDiamond();
    sized.SetSizingCell(1.03*sized.GetCellMatrix());
    const rmat3d_t F(1.020, 0.006, -0.004,  0.006, 0.990, 0.008,  -0.004, 0.008, 1.012);
    UnitCell strained(F*SiDiamond().GetCellMatrix());
    strained.SetSizingCell(sized.SizingGeometry().GetCellMatrix());
    UnitCell rod(rmat3d_t(5.1,0,0, 0,7.3,0, 1.2,0.4,23.0));   // triclinic and elongated: the axes' extents differ
    const std::vector<std::pair<std::string,UnitCell>> cells={{"Si FCC", SiDiamond()}, {"MnO FCC", MnORocksalt()}, {"O2 box", O2Box()},
                                                              {"Si sized", sized}, {"Si strained", strained}, {"triclinic rod", rod}};
    for (const auto& [name, cell] : cells)
    {
        const ReciprocalLattice recip(cell.MakeReciprocal());
        for (double ecut : {0.3, 1.0, 2.7, 7.5, 20.0, 41.3, 90.0})
            for (double G : {0.0, 3.3, 9.7})
            {
                const BasisSet::PlaneWave::PW_Evaluator built(recip, rvec3_t(0,0,0), ecut, BasisSet::PlaneWave::NyquistRaster{G});
                const ivec3_t b=built.FFTGrid();
                const ivec3_t q=BasisSet::PlaneWave::PredictFFTGrid(recip, ecut, BasisSet::PlaneWave::NyquistRaster{G});
                EXPECT_TRUE(b.x==q.x && b.y==q.y && b.z==q.z) << name << " Ecut " << ecut << " G_N " << G << ": built " << b.x << "x" << b.y
                                                             << "x" << b.z << ", predicted " << q.x << "x" << q.y << "x" << q.z;
            }
    }
}

//! densityEcut 0 is the 1E-only tier: no grid, and asking for a ladder is a broken invariant (a throw, not a silent empty).
TEST(RasterLadder, NoDensityGridMeansNoLadder)
{
    const auto cell=SiDiamond();
    const Lattice_3D lat(cell, ivec3_t(1,1,1));
    const auto ladder=BasisSet::Lattice::MakeRasterLadder(lat, Mol(BasisSetData::SIPP, *lat.GetStructure()), {.densityEcut=0.0, .rasterGrids=std::make_shared<qcMesh::RasterGridRegistry>()});
    EXPECT_FALSE(ladder->DensityGrid());
    EXPECT_THROW((void)ladder->Levels(), std::logic_error);
}

//! A factory handed a ladder runs every block on it (the same density grid object), and refuses a ladder built from other settings
//! rather than run on it: two statements of the ladder must agree.
TEST(RasterLadder, AHandedInLadderIsSharedAndAMismatchIsRefused)
{
    const auto cell=SiDiamond();
    const Lattice_3D k(cell, ivec3_t(2,2,2));
    const auto mol=Mol(BasisSetData::SIPP, *k.GetStructure());
    BasisSet::Lattice::GPWParams p{.densityEcut=20.0, .rasterGrids=std::make_shared<qcMesh::RasterGridRegistry>()};
    p.ladder=BasisSet::Lattice::MakeRasterLadder(k, mol, p);
    std::unique_ptr<BasisSet::Complex_BS> bs(BasisSet::Lattice::GPWFactory(k, mol, MakeMeshMaker(k.GetUnitCell()), p));
    EXPECT_GT(bs->GetNumIBS(), 1u);
    BasisSet::Lattice::GPWParams q=p;
    q.densityEcut=30.0;                           // the params now state another ball than the ladder was built for
    EXPECT_THROW(std::unique_ptr<BasisSet::Complex_BS>(BasisSet::Lattice::GPWFactory(k, mol, MakeMeshMaker(k.GetUnitCell()), q)), std::invalid_argument);
}

//! THE POINT'S r-GRID REGISTRY (GridOwnershipDesign S3b): two ladders handed one registry share the r-grid OBJECT of every raster they have in
//! common, and a ladder on another ball builds only the rasters it does not share.  The levels' rasters are each ladder's own (the sharing
//! changes no division), a ladder on a registry of its own builds the same rasters, and a ladder handed no registry is refused (never given
//! a private one in silence).
TEST(RasterLadder, LaddersOnOneRegistryShareTheRGridObjectOfEachRaster)
{
    const auto cell=SiDiamond();
    const Lattice_3D g(cell, ivec3_t(1,1,1));
    const auto mol=Mol(BasisSetData::SIPP, *g.GetStructure());
    auto grids=std::make_shared<qcMesh::RasterGridRegistry>();
    BasisSet::Lattice::GPWParams p{.densityEcut=20.0};
    p.rasterGrids=grids;
    const auto a=BasisSet::Lattice::MakeRasterLadder(g, mol, p);
    const size_t built=grids->Builds();
    std::set<std::array<int,3>> distinct;
    for (const ivec3_t& n : a->Levels().N) distinct.insert({n.x, n.y, n.z});
    EXPECT_EQ(built, distinct.size()) << "one r-grid object per distinct raster of the ladder";
    const auto b=BasisSet::Lattice::MakeRasterLadder(g, mol, p);   // a pilot reference at the run's rasters
    EXPECT_EQ(grids->Builds(), built) << "a second ladder on the same rasters builds no r-grid object";
    ASSERT_EQ(a->Levels().levels.size(), b->Levels().levels.size());
    for (size_t l=0; l<a->Levels().levels.size(); l++)
        EXPECT_EQ(&a->Levels().levels[l]->GridPoints(), &b->Levels().levels[l]->GridPoints()) << "L" << l << ": the same r-grid object";
    BasisSet::Lattice::GPWParams q=p;
    q.densityEcut=40.0;                           // another ball: a finer L0, the coarse levels possibly shared
    const auto c=BasisSet::Lattice::MakeRasterLadder(g, mol, q);
    std::set<std::array<int,3>> all=distinct;
    for (const ivec3_t& n : c->Levels().N) all.insert({n.x, n.y, n.z});
    EXPECT_EQ(grids->Builds(), all.size()) << "the other ball built only the rasters the first ladder did not have";
    EXPECT_THROW((void)BasisSet::Lattice::MakeRasterLadder(g, mol, {.densityEcut=20.0}), std::invalid_argument) << "no registry: refused";
    const auto own=BasisSet::Lattice::MakeRasterLadder(g, mol, {.densityEcut=20.0, .rasterGrids=std::make_shared<qcMesh::RasterGridRegistry>()});   // its own point
    for (size_t l=0; l<a->Levels().levels.size(); l++)
    {
        const ivec3_t na=a->Levels().N[l], no=own->Levels().N[l];
        EXPECT_TRUE(na.x==no.x && na.y==no.y && na.z==no.z) << "L" << l << ": the registry changes no raster";
    }
}

//! V_loc long's audit row is the LADDER's: present exactly when it was sized for a local PP with a closed Gaussian sharpness, and a
//! pure function of that -- so it is the same whether or not the V_long sweep has run (a cached matrix used to hide it).
TEST(RasterLadder, VlocLongsAuditIsAFunctionOfTheLadderAndThePP)
{
    const auto cell=SiDiamond();
    const Lattice_3D lat(cell, ivec3_t(1,1,1));
    const auto mol=Mol(BasisSetData::SIPP, *lat.GetStructure());
    const auto gth=Pseudopotential::GetGTH("Si","LDA",4);
    const double beta=BasisSet::Gaussian::LocalPPSharpness(*lat.GetStructure(), gth.local);
    ASSERT_GT(beta, 0.0) << "the Si GTH local has a closed Gaussian short part";
    const BasisSet::Lattice::GPWParams p{.densityEcut=20.0, .rasterGrids=std::make_shared<qcMesh::RasterGridRegistry>()};
    const auto bare =BasisSet::Lattice::MakeRasterLadder(lat, mol, p);
    const auto sized=BasisSet::Lattice::MakeRasterLadder(lat, mol, p, beta);
    EXPECT_EQ(bare ->DeliveredRasterVerdicts().size(), 1u) << "no PP sharpness: the density row only";
    const auto v=sized->DeliveredRasterVerdicts();
    ASSERT_EQ(v.size(), 2u);
    EXPECT_EQ(v[1].audit, "auditVlocLong");
    EXPECT_EQ(bare->DeliveredRasterExponents().vlocLong, 0.0);
    EXPECT_GT(sized->DeliveredRasterExponents().vlocLong, 0.0);
    EXPECT_EQ(sized->DeliveredRasterExponents().density, bare->DeliveredRasterExponents().density) << "the PP touches only V_long's row";
}

//! THE FROZEN RULE (the cell half, doc/Records/CellHalf_Design.md §3 and §4 step 2): a STRAINED cell carrying the reference's SIZING BOX
//! decides no size of its own -- every ladder level's FFT divisions, cutoff and G set, and the plane-wave orbital blocks' sizes, are
//! the reference's to the integer, so the energy is a smooth function of the strain.  The sizing box (the reference grown by a 3%
//! allowance) is what sets them: on the reference itself it enlarges the density ball over the plain cell's.
TEST(RasterLadder, AStrainedCellCarryingTheReferencesSizingBoxKeepsEverySet)
{
    const UnitCell plain=SiDiamond();
    const rmat3d_t A=plain.GetCellMatrix();
    UnitCell ref=plain;
    ref.SetSizingCell(1.03*A);
    // A general strain (no symmetry kept), largest principal stretch < 1.03, inside the allowance.
    const rmat3d_t F(1.020, 0.006, -0.004,  0.006, 0.990, 0.008,  -0.004, 0.008, 1.012);
    UnitCell strained(F*A);
    strained.SetSizingCell(ref.SizingGeometry().GetCellMatrix());
    for (Site s : ref.Sites()) { s.R=F*s.R; strained.Insert(s); }
    EXPECT_NE(ref.KeyFragment(), strained.KeyFragment()) << "the two cells must never share a cache entry";
    EXPECT_NE(plain.KeyFragment(), ref.KeyFragment()) << "nor the sized reference the plain one";
    EXPECT_TRUE(strained.MakeReciprocal().HasSizingCell()) << "the reciprocal box carries the sizing box on";

    const Lattice_3D lr(ref, ivec3_t(1,1,1)), ls(strained, ivec3_t(1,1,1)), lp(plain, ivec3_t(1,1,1));
    const BasisSet::Lattice::GPWParams p{.densityEcut=20.0, .rasterGrids=std::make_shared<qcMesh::RasterGridRegistry>()};
    const auto Lref=BasisSet::Lattice::MakeRasterLadder(lr, Mol(BasisSetData::SIPP, *lr.GetStructure()), p);
    const auto Lstr=BasisSet::Lattice::MakeRasterLadder(ls, Mol(BasisSetData::SIPP, *ls.GetStructure()), p);
    const auto Lpln=BasisSet::Lattice::MakeRasterLadder(lp, Mol(BasisSetData::SIPP, *lp.GetStructure()), p);
    const auto& R=Lref->Levels();
    const auto& S=Lstr->Levels();
    ASSERT_EQ(R.levels.size(), S.levels.size()) << "the level count";
    for (size_t l=0;l<R.levels.size();++l)
    {
        EXPECT_EQ(R.N[l].x, S.N[l].x) << "L" << l; EXPECT_EQ(R.N[l].y, S.N[l].y) << "L" << l; EXPECT_EQ(R.N[l].z, S.N[l].z) << "L" << l;
        EXPECT_EQ(R.ecut[l], S.ecut[l]) << "L" << l << ": the cutoff, bitwise";
        EXPECT_TRUE(R.levels[l]->Gs()==S.levels[l]->Gs()) << "L" << l << ": the G set, index for index";
    }
    EXPECT_GT(R.levels.front()->size(), Lpln->Levels().levels.front()->size()) << "the sizing box enlarges the reference's own density ball";

    std::unique_ptr<BasisSet::Complex_BS> pwr(BasisSet::Lattice::Factory(BasisSet::Lattice::Type::PW, lr, 4.0, std::make_shared<qcMesh::RasterGridRegistry>()));
    std::unique_ptr<BasisSet::Complex_BS> pws(BasisSet::Lattice::Factory(BasisSet::Lattice::Type::PW, ls, 4.0, std::make_shared<qcMesh::RasterGridRegistry>()));
    std::unique_ptr<BasisSet::Complex_BS> pwp(BasisSet::Lattice::Factory(BasisSet::Lattice::Type::PW, lp, 4.0, std::make_shared<qcMesh::RasterGridRegistry>()));
    EXPECT_EQ(pwr->GetNumIBS(), pws->GetNumIBS());
    EXPECT_EQ(pwr->GetNumFunctions(), pws->GetNumFunctions()) << "the plane-wave orbital set, frozen";
    // >=, not >: at Ecut 4 Ha Si's orbital ball has no G between r and 1.03 r (measured: 113 both); the density ball above shows growth.
    EXPECT_GE(pwr->GetNumFunctions(), pwp->GetNumFunctions()) << "and it contains the plain cell's";
}

namespace
{
FCCUnitCell NaFRocksalt()   // materials.json NaF_rocksalt
{
    FCCUnitCell cell(8.73);
    cell.AddAtom(11, {0,0,0});
    cell.AddAtom(9,  {0.5,0.5,0.5});
    return cell;
}

//! The Hartree energy of ONE unit charge rho(r) = sum_R (p/pi)^{3/2} e^{-p|r-R|^2}, as GPW computes it on a level: sampled on the
//! level's raster, forward-FFT'd, restricted to the level's {G}, then E = (Omega/2) sum_{G != 0} 4 pi |rho(G)|^2 / G^2.
double HartreeOnLevel(const BasisSet::PlaneWave::PW_Grid_Evaluator& g, const UnitCell& cell, double p)
{
    const rvec3_t a[3]={cell.ToCartesian(rvec3_t(1,0,0)), cell.ToCartesian(rvec3_t(0,1,0)), cell.ToCartesian(rvec3_t(0,0,1))};
    const ReciprocalLattice recip(cell.MakeReciprocal());
    const rvec3_t b[3]={recip.GetCell().ToCartesian(rvec3_t(1,0,0)), recip.GetCell().ToCartesian(rvec3_t(0,1,0)), recip.GetCell().ToCartesian(rvec3_t(0,0,1))};
    const double norm3=std::pow(p/Pi, 1.5);
    const rvec3vec_t& r=g.GridPoints();
    rvec_t rho(r.size());
    for (size_t i=0;i<r.size();++i)
    {
        rvec3_t f(((b[0])*(r[i]))/(2*Pi), ((b[1])*(r[i]))/(2*Pi), ((b[2])*(r[i]))/(2*Pi));   // fractional (a_i . b_j = 2 pi delta_ij)
        f=rvec3_t(f.x-std::round(f.x), f.y-std::round(f.y), f.z-std::round(f.z));         // the nearest image of the origin
        double s=0.0;
        for (int i1=-1;i1<=1;++i1) for (int i2=-1;i2<=1;++i2) for (int i3=-1;i3<=1;++i3)
        {
            const rvec3_t d=(f.x+i1)*a[0]+(f.y+i2)*a[1]+(f.z+i3)*a[2];
            s+=std::exp(-p*((d)*(d)));
        }
        rho[i]=norm3*s;
    }
    const cvec_t rt=g.ForwardFFT(rho);
    double e=0.0;
    for (const ivec3_t& m : g.Gs())
    {
        if (m.x==0 && m.y==0 && m.z==0) continue;
        const rvec3_t G=g.GetGCartesian(m);
        e+=4*Pi*std::norm(g.GridCoeff(rt,m))/((G)*(G));
    }
    return 0.5*g.Volume()*e;
}

//! The same energy from the analytic coefficients rho(G) = e^{-G^2/4p}/Omega, summed over EVERY G until the terms underflow.
double HartreeAnalytic(const UnitCell& cell, double p)
{
    const ReciprocalLattice recip(cell.MakeReciprocal());
    const BasisSet::PlaneWave::PW_Evaluator probe(recip, rvec3_t(0,0,0), 1.0);        // Volume and G = B m (the ball alone)
    const double gmax=std::sqrt(2*p*45.0);                                           // e^{-G^2/2p} < 1e-19 beyond it
    const rvec3_t a1=cell.ToCartesian(rvec3_t(1,0,0)), a2=cell.ToCartesian(rvec3_t(0,1,0)), a3=cell.ToCartesian(rvec3_t(0,0,1));
    const int M1=int(std::ceil(gmax*norm(a1)/(2*Pi)))+1, M2=int(std::ceil(gmax*norm(a2)/(2*Pi)))+1, M3=int(std::ceil(gmax*norm(a3)/(2*Pi)))+1;
    double e=0.0;
    for (int i=-M1;i<=M1;++i) for (int j=-M2;j<=M2;++j) for (int k=-M3;k<=M3;++k)
    {
        if (i==0 && j==0 && k==0) continue;
        const rvec3_t G=probe.GetGCartesian(ivec3_t(i,j,k));
        const double g2=((G)*(G));
        if (g2>gmax*gmax) continue;
        e+=std::exp(-g2/(2*p))/g2;
    }
    return 2*Pi*e/probe.Volume();
}
}

namespace
{
//! The level's energy PREDICTED analytically: the raster samples rho exactly, so the FFT returns every coefficient FOLDED from its
//! raster images, rho_N(G) = (1/Omega) sum_n e^{-|G + B (N o n)|^2/4p}; the level then keeps its own {G}.  The grid route must equal this
//! to roundoff (any other difference is an operator defect), and its distance from the analytic series is the level's discretization.
double HartreePredicted(const BasisSet::PlaneWave::PW_Grid_Evaluator& g, double p)
{
    const ivec3_t N=g.FFTGrid();
    double e=0.0;
    for (const ivec3_t& m : g.Gs())
    {
        if (m.x==0 && m.y==0 && m.z==0) continue;
        double c=0.0;
        for (int i=-2;i<=2;++i) for (int j=-2;j<=2;++j) for (int k=-2;k<=2;++k)
        {
            const rvec3_t K=g.GetGCartesian(ivec3_t(m.x+i*N.x, m.y+j*N.y, m.z+k*N.z));
            c+=std::exp(-(K*K)/(4*p));
        }
        const rvec3_t G=g.GetGCartesian(m);
        e+=4*Pi*c*c/(G*G);
    }
    return 0.5*e/g.Volume();   // (Omega/2) sum 4 pi |c/Omega|^2 / G^2
}
}

//! THE LEVEL'S G SET IS AN OPERATOR CHOICE (lane S 2026-12-10, OpenWork 3E): GPW's Hartree of a sharp pair density sampled on a level and
//! restricted to the level's {G}, against the analytic series.  NaF's F alpha = 40 pair (p = 80) at L0 Ecut 400 Ha (CUTOFF 800 Ry): the
//! cutoff SPHERE drops what the pair puts beyond |G| = 28.3 (its coefficient there is e^{-2.5} = 8% of rho(0)); the raster's whole CUBE,
//! CP2K's arrangement, keeps the corners.  This is the operator the cp2kCompat 800 Ry run sat 158 uHa off CP2K on.
TEST(RasterLadder, ACubeLevelKeepsTheSharpPairsHartreeThatTheSphereDrops)
{
    using namespace BasisSet::PlaneWave;
    const auto cell=NaFRocksalt();
    const ReciprocalLattice recip(cell.MakeReciprocal());
    const double p=80.0, ecut=400.0;
    qcMesh::RasterGridRegistry grids;   // the test's point: one r-grid object, shared by the sphere and the cube (one raster)
    const PW_Grid_Evaluator sphere(PW_Evaluator(recip, rvec3_t(0,0,0), ecut, NyquistRaster{0.0}), grids);   // the ball's own raster: 60^3 here
    const PW_Grid_Evaluator cube  (PW_Evaluator(recip, rvec3_t(0,0,0), ecut, CubeRaster{sphere.FFTGrid()}), grids);
    EXPECT_EQ(grids.Builds(), 1u) << "the sphere and the cube are on one raster: one r-grid object (GridOwnershipDesign S3b)";
    const ivec3_t N=sphere.FFTGrid();
    ASSERT_EQ(cube.FFTGrid().x, N.x); ASSERT_EQ(cube.FFTGrid().y, N.y); ASSERT_EQ(cube.FFTGrid().z, N.z);
    EXPECT_EQ(cube.size(), size_t(N.x-1+N.x%2)*size_t(N.y-1+N.y%2)*size_t(N.z-1+N.z%2)) << "every Hermitian-paired index of the raster";
    EXPECT_LT(sphere.size(), cube.size());
    const double exact=HartreeAnalytic(cell, p), eS=HartreeOnLevel(sphere, cell, p), eC=HartreeOnLevel(cube, cell, p);
    std::cout << "[cube vs sphere] N " << N.x << " exact " << std::setprecision(12) << exact << "  sphere " << eS-exact << "  cube " << eC-exact << std::endl;
    // THE OPERATOR, exactly: each level's grid Hartree is its analytic prediction (folded coefficients, its own {G}).  The gate is
    // roundoff: ~|{G}| terms of size <= E summed, so 1e-12 relative to E (3.3 Ha) with a 100x margin.
    const double roundoff=1e-10*exact;
    EXPECT_NEAR(eS, HartreePredicted(sphere, p), roundoff) << "the sphere level's Hartree is its own prediction";
    EXPECT_NEAR(eC, HartreePredicted(cube,   p), roundoff) << "the cube level's Hartree is its own prediction";
    // THE CHOICE: the sphere's loss (measured -5.43 mHa) is the corners the cube keeps; what the cube still misses (measured -37 uHa) is
    // its faces' tail and the raster's aliasing, both the raster's to fix.  The cube removes more than 99% of the sphere's error.
    EXPECT_LT(std::abs(eC-exact), 0.01*std::abs(eS-exact)) << "the cube holds the corners the sphere drops (the failure this gate exists for)";
}

//! Under GPWTolerances::levelCube (cp2kCompat) EVERY ladder level is its raster's whole cube, CP2K's levels exactly (the stated mgridEcuts,
//! no rung), the predicted sizes are still the built ones, and DensitySphereTail reports the sphere the cube replaced.
TEST(RasterLadder, CP2KCompatLevelsAreTheirRastersWholeCubes)
{
    const auto cell=NaFRocksalt();
    const Lattice_3D lat(cell, ivec3_t(1,1,1));
    const auto mol=Mol(BasisSetData::VALENCE_LOWQ_SR, *lat.GetStructure());
    BasisSet::Lattice::GPWParams mg{.densityEcut=400.0, .rasterGrids=std::make_shared<qcMesh::RasterGridRegistry>()};
    mg.tol.mgridEcuts={400.0/3, 400.0/9, 400.0/27};
    mg.tol.levelCube=true;
    ExpectSameLadder(lat, mol, mg, "NaF cube levels");
    const auto ladder=BasisSet::Lattice::MakeRasterLadder(lat, mol, mg);
    const auto& L=ladder->Levels();
    ASSERT_EQ(L.levels.size(), 4u) << "CP2K's four grids, no completion rung";
    for (size_t l=0;l<L.levels.size();++l)
    {
        const ivec3_t N=L.N[l];
        EXPECT_EQ(L.levels[l]->size(), size_t(N.x-1+N.x%2)*size_t(N.y-1+N.y%2)*size_t(N.z-1+N.z%2)) << "L" << l << " is its raster's cube";
    }
    const auto t=ladder->DensitySphereTail();
    EXPECT_TRUE(t.cube);
    EXPECT_FALSE(t.rung);
    EXPECT_GT(t.sphereTail, t.tol) << "the sphere at 400 Ha would not hold the F pair";
    EXPECT_GT(t.gCube, t.gSphere) << "the cube's inscribed radius lies beyond the sphere it replaced";

    mg.tol.levelCube=false;
    const auto plain=BasisSet::Lattice::MakeRasterLadder(lat, mol, mg);
    EXPECT_FALSE(plain->DensitySphereTail().cube);
    EXPECT_LT(plain->Levels().levels.front()->size(), L.levels.front()->size()) << "the sphere is the default";
}
