// File: BasisSet/Lattice/tests/GPW_ForceUT.C  THE GPW HARTREE FORCE AT FIXED D, END TO END THROUGH THE TENSORS (doc/GeometryOptimizationPlan.md
// §13.2; lane B 2026-11-09).  The first-order fitted Hartree energy on GPW's plane-wave fit, E_H = ½ Ω Σ_G k(G) |ρ̃(G)|² with
// ρ̃ = Contract(Overlap3C, D) (the GSpaceDensityFitter's energy), is quadratic in D; at fixed D its R-derivative is the pullback of the
// physics round at the fixed fit, ContractAdjointPullback(Repulsion3C, ρ̃, D) -- the collocation's ladder, level restriction, Coulomb
// kernel and the gather's jet walk all on the path.  Gated against the central difference of E_H with the GPW block rebuilt on displaced
// atoms, at a NON-TRIM k (complex phases).  The kernel itself is gated at the LatticeCollocation face in M_CollocationPullback.
#include "gtest/gtest.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <memory>
#include <vector>

import qchem.Structure;
import qchem.UnitCell;
import qchem.BasisSet;                                // Real_BS
import qchem.BasisSet.Orbital_1E_IBS;                 // Complex_OIBS
import qchem.BasisSet.Gaussian.Point.Factory;         // Gaussian::Factory
import qchem.BasisSet.Gaussian.Lattice.GPW_IBS;       // GPW_IBS (the block under test)
import qchem.Tests.GPW_TestBlock;   // a bare GPW block WITH the ladder its fits come from (S4c step 3: a block holds none)
using qchem::tests::gpw::GpwTestBlock;
using qchem::tests::gpw::tGpwTestBlock;
import qchem.BasisSet.Gaussian.Lattice.GPW_Evaluator; // its tensors (tests may cheat-import internals)
import qchem.BasisSet.GMap;                           // PairProjection<dcmplx>, ΔG_Map, Contract / ContractAdjoint(Pullback)
import qchem.BasisSet.Orbital_PP_IBS;                 // the species-field / projector faces (the PP pullbacks and virials)
import qchem.BasisSet.IrrepFoldRecord;                // MakePairWeights: D as the block's pair weights (V-BLOCK-DENSITY-SEAL)
import qchem.Pseudopotential.GTH_Potentials;          // GetGTH (the Si GTH-LDA-q4 short part and KB projectors)
import qchem.Vector3D;
import qchem.Types;
import qchem.Structure.MeshFactory;   // MakeMeshMaker (the GPW block demands its cell's mesh maker, V-MESH-FACTORY §4.4)
import qchem.Symmetry.Factory;                         // BlochFactory (the shared-KB gate's blocks through the primary ctor)
import qchem.Symmetry.Lattice_3D.BlochQN;              // Getk (the core gates key a core by k)
import qchem.BasisSet.Gaussian.Lattice.RasterLadder;  // MakeRasterLadder (the rasters the fits carry)
import qchem.BasisSet.Gaussian.Lattice.GPW_OrbitalCore;  // the point's orbital cores (GridOwnershipDesign S4b)
import qchem.BasisSet.Gaussian.Lattice.GpwRasterFit;     // a raster fit over ANOTHER ladder (the V_long-per-raster gate, S4c)
import qchem.BasisSet.Gaussian.Lattice.LocalPPLongStore; // the point's shared V_loc long matrices (GridOwnershipDesign S3)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)

using namespace qchem;
using BasisSet::Real_BS;
using BasisSet::Complex_OIBS;
using BasisSet::Gaussian::GPW_IBS;
using BasisSet::Gaussian::GPW_Evaluator;
using qchem::BasisSet::Gaussian::BasisSetData;

namespace
{
const ivec3_t kMesh(4,4,4), kIndex(1,0,2);   // k = (1/4, 0, 1/2): not a TRIM point
//! The test block's point's density fit: the raster its LONG-range species field samples on (GridOwnershipDesign S4c steps 2, 3).
std::shared_ptr<const BasisSet::cFIT_CD_ABS> OwnFit(const GpwTestBlock& b, const Structure* st)
{return std::shared_ptr<const BasisSet::cFIT_CD_ABS>(b.CreateCDFitBasisSet(st, {}));}
//! The density fit of a ladder at \a ecut (the fit carries the ladder; a production block holds none since S4c step 3).
std::shared_ptr<const BasisSet::cFIT_CD_ABS> FitAt(const UnitCell& cell, const Real_BS& mol, double ecut)
{
    return std::shared_ptr<const BasisSet::cFIT_CD_ABS>(BasisSet::Gaussian::MakeGpwDensityFit(
        BasisSet::Gaussian::MakeRasterLadder(cell, mol, {.densityEcut=ecut}, std::make_shared<qcMesh::RasterGridRegistry>()), {}, "the test"));
}

struct Si2 { rvec3_t f0{0.1,0.05,0.12}, f1{0.35,0.3,0.37}; };   // off the origin: no corner atom to re-wrap under a displacement
UnitCell CellOf(size_t moved=size_t(-1), const rvec3_t& dr=rvec3_t(0,0,0))
{
    FCCUnitCell c(10.26);
    const Si2 s;
    const rvec3_t f[2]={s.f0, s.f1};
    for (size_t a=0;a<2;a++) c.AddAtom(14, a==moved ? c.ToFractional(c.ToCartesian(f[a])+dr) : f[a]);
    c.SetSizingCell(1.02*c.GetCellMatrix());   // the frozen rule (CellHalf_Design §3): every geometry here chooses its G sets on one box
    return c;
}
//! The cell under the homogeneous strain A -> (1 + s e_uv) A, fractional positions held (every atom and image rides it).  The FCC
//! primitive matrix (columns the lattice vectors, M_LatticePullback's convention) is symmetric, so it is FCCUnitCell(10.26)'s whatever
//! the orientation convention.
UnitCell StrainedOf(int u, int v, double s)
{
    const Matrix3D<double> A(0.0,5.13,5.13, 5.13,0.0,5.13, 5.13,5.13,0.0);
    Matrix3D<double> B=A;
    for (int j=1;j<=3;j++) B(u+1,j)=A(u+1,j)+s*A(v+1,j);   // (F A)_uj = A_uj + s A_vj
    UnitCell c(B);
    const Si2 sf;
    c.AddAtom(14, sf.f0); c.AddAtom(14, sf.f1);
    c.SetSizingCell(1.02*A);   // CellOf's sizing box: the strain moves the G vectors, never the index sets (else the energy steps)
    return c;
}
double Comp(const rvec3_t& v, int c) {return c==0 ? v.x : c==1 ? v.y : v.z;}
std::shared_ptr<const Real_BS> Mol(const Structure& st)
{
    return std::shared_ptr<const Real_BS>(BasisSet::Gaussian::Factory(BasisSetData::SIPP, &st, BasisSet::Gaussian::Engine::MnD,
                                                                      BasisSet::Gaussian::Angular::Cartesian));
}
std::unique_ptr<GpwTestBlock> Block(const UnitCell& cell)
{
    return std::make_unique<GpwTestBlock>(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), kMesh, kIndex, Mol(cell), std::make_shared<qcMesh::RasterGridRegistry>(), /*densityEcut*/6.0);
}
chmat_t RandomHermitian(size_t n)
{
    unsigned long long r=0x9E3779B97F4A7C15ULL;
    auto next=[&]{ r^=r<<13; r^=r>>7; r^=r<<17; return double(r%2000)/1000.0-1.0; };
    chmat_t D(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)= i==j ? dcmplx(0.2+0.1*next(),0.0) : 0.03*dcmplx(next(),next());
    return D;
}
//! The GSpaceDensityFitter's energy of D on this block: ½ Ω Σ k |ρ̃|², ρ̃ the overlap projection.
double EH(const GpwTestBlock& gpw, const chmat_t& D)
{
    const auto& ev=gpw;
    const auto& grid=ev.DensityGrid();
    const ΔG_Map rho=Contract(ev.Overlap3CTensor(), D);
    double e=0.0;
    for (const auto& [dm,r] : rho) if (const double k=grid.Recip().CoulombKernel(dm); k>0.0) e+=k*std::norm(r);
    return 0.5*grid.Volume()*e;
}
} // namespace

TEST(GPW_Force, TheHartreeForceAtFixedDIsTheCoulombTensorsPullback)
{
    const UnitCell cell=CellOf();
    const auto gpw=Block(cell);
    const auto& ev=*gpw;
    const size_t n=static_cast<const Complex_OIBS&>(*gpw).GetNumFunctions();
    const chmat_t D=RandomHermitian(n);
    const ΔG_Map rho=Contract(ev.Overlap3CTensor(), D);
    const PairProjection<dcmplx> rep=ev.Repulsion3CTensor();
    ASSERT_TRUE(RealisesAdjointPullback(rep)) << "the GPW Coulomb tensor must carry its pullback";
    const rvec3vec_t G=ContractAdjointPullback(rep, [&rho](const ivec3_t& dm)->dcmplx
        { auto it=rho.find(dm); return it==rho.end() ? dcmplx(0.0) : it->second; }, D, &cell);
    ASSERT_EQ(G.size(), 2u);

    // The first-order identity the force rests on: E_H = ½ Re Tr(D Repulsion) on this orthonormal fit.
    const chmat_t V=ContractAdjoint(rep, [&rho](const ivec3_t& dm)->dcmplx
        { auto it=rho.find(dm); return it==rho.end() ? dcmplx(0.0) : it->second; });
    double tr=0.0;
    for (size_t i=0;i<n;i++)
    {
        tr+=std::real(dcmplx(D(i,i)))*std::real(dcmplx(V(i,i)));
        for (size_t j=i+1;j<n;j++) tr+=2.0*std::real(std::conj(dcmplx(D(i,j)))*dcmplx(V(i,j)));
    }
    const double e0=EH(*gpw, D);
    std::printf("  [GPW Hartree] E_H %.12e   ½Tr(DV) %.12e\n", e0, 0.5*tr);
    // To the SCREENING tier, not machine precision: the collocation screens on the signed Re[D e^{-ikR}], the gather on |D| (deliberate,
    // LatticeCollocation::IntegratePotential's note), so at a general k the two are adjoints only up to that asymmetry (4.5e-10 here).
    // The same tier bounds how far the gather's pullback can sit from the forward energy's finite difference below.
    EXPECT_NEAR(e0, 0.5*tr, 1e-8*std::fabs(e0)) << "the first-order energy and the physics round disagree";

    auto central=[&](size_t a, int c, double s)
    {
        rvec3_t e(0,0,0); (c==0 ? e.x : c==1 ? e.y : e.z)=s;
        return (EH(*Block(CellOf(a,e)), D)-EH(*Block(CellOf(a,-1.0*e)), D))/(2*s);
    };
    const double h=1e-3;
    double big=0.0, worst=0.0;
    for (size_t a=0;a<2;a++)
        for (int c=0;c<3;c++)
        {
            const double fd=(4.0*central(a,c,0.5*h)-central(a,c,h))/3.0;   // Richardson (h, h/2)
            const double an= c==0 ? G[a].x : c==1 ? G[a].y : G[a].z;
            std::printf("  [GPW Hartree pullback] atom %zu %c  analytic % .10e  FD % .10e  diff %.2e\n", a, "xyz"[c], an, fd, an-fd);
            big=qchem::NanMax(big,std::fabs(fd)); worst=qchem::NanMax(worst,std::fabs(an-fd));
        }
    ASSERT_GT(big, 1e-4) << "a vanishing force cannot show the chain is wired";
    EXPECT_LT(worst, 1e-6*big) << "the GPW Hartree force at fixed D is not its energy's finite difference";
}

// THE GPW PP PULLBACKS AND VIRIALS AT FIXED D (lane B 2026-11-19): the block's MakeSpeciesFieldPullback / Virial (the SHORT and LONG
// local ranges) and MakeProjectorPullback / Virial (the KB projectors) against the central difference of Re Tr(D M), M the matching
// MakeSpeciesFieldMatrix / MakeProjectorMatrix, the block rebuilt on displaced atoms and on a strained cell -- the GPW compositions (the
// short part's −v̄ S, the long part's custom-ladder gather and its field's structure factor and cell dependence, the KB's b b† per projector
// and m) over the primitives M_LatticePullback and M_CollocationPullback gate, at the same NON-TRIM k.
TEST(GPW_Force, ThePPForcesAndVirialsAtFixedDAreTheirFiniteDifferences)
{
    using BasisSet::FieldRange;
    const auto gth=Pseudopotential::GetGTH("Si","LDA",4);
    const UnitCell cell=CellOf();
    const auto gpw=Block(cell);
    const BasisSet::Orbital_PP_IBS<dcmplx>& pp=*gpw;
    for (FieldRange r : {FieldRange::Short, FieldRange::Long})
    {
        ASSERT_TRUE(pp.CanPullbackSpeciesField(gth.local, r));
        ASSERT_TRUE(pp.CanVirialSpeciesField(gth.local, r));
    }
    ASSERT_TRUE(pp.CanPullbackProjectors(gth.nonlocal) && pp.CanVirialProjectors(gth.nonlocal));
    const size_t n=static_cast<const Complex_OIBS&>(*gpw).GetNumFunctions();
    const chmat_t D=RandomHermitian(n);
    auto ReTr=[&](const chmat_t& M)
    {
        double t=0.0;
        for (size_t i=0;i<n;i++)
        {
            t+=std::real(dcmplx(D(i,i)))*std::real(dcmplx(M(i,i)));
            for (size_t j=i+1;j<n;j++) t+=2.0*std::real(std::conj(dcmplx(D(i,j)))*dcmplx(M(i,j)));
        }
        return t;
    };
    using Three=std::array<double,3>;   // short, long, KB
    const char* kName[3]={"short", "long", "KB"};
    auto energies=[&](const UnitCell& c)
    {
        const auto b=Block(c);
        const auto fit=OwnFit(*b, &c);
        const BasisSet::Orbital_PP_IBS<dcmplx>& q=*b;
        return Three{ReTr(q.MakeSpeciesFieldMatrix(&c, gth.local, FieldRange::Short, nullptr)), ReTr(q.MakeSpeciesFieldMatrix(&c, gth.local, FieldRange::Long, fit.get())),
                     ReTr(q.MakeProjectorMatrix(&c, gth.nonlocal))};
    };
    {   // the strained helper at s = 0 IS the cell the analytic side is taken on
        const Three a=energies(StrainedOf(0,0,0.0)), b=energies(cell);
        for (int t=0;t<3;t++) ASSERT_NEAR(a[t], b[t], 1e-12) << "StrainedOf(0) is not CellOf()";
    }
    const auto w=BasisSet::MakePairWeights(D, dynamic_cast<const BasisSet::IrrepFold*>(&*gpw));   // the block's Bloch weights, as a density builds them
    const auto fit=OwnFit(*gpw, &cell);   // the raster the long range samples on (S4c step 2)
    const auto gS=pp.MakeSpeciesFieldPullback(&cell, gth.local, FieldRange::Short, nullptr, *w), gL=pp.MakeSpeciesFieldPullback(&cell, gth.local, FieldRange::Long, fit.get(), *w);
    const auto vS=pp.MakeSpeciesFieldVirial  (&cell, gth.local, FieldRange::Short, nullptr, *w), vL=pp.MakeSpeciesFieldVirial  (&cell, gth.local, FieldRange::Long, fit.get(), *w);
    const auto gK=pp.MakeProjectorPullback(&cell, gth.nonlocal, D);
    const auto vK=pp.MakeProjectorVirial  (&cell, gth.nonlocal, D);
    ASSERT_TRUE(gS && gL && gK && vS && vL && vK);
    // ONE central difference (no Richardson: the screen's steps, ~2e-7 relative, dominate its h^2 error; the gate's cost is ~40 rebuilt blocks).
    auto rich=[](auto E, double h)
    {
        const Three p=E(h), m=E(-h); Three d; for (int t=0;t<3;t++) d[t]=(p[t]-m[t])/(2*h);
        return d;
    };
    Three big{0,0,0}, worst{0,0,0};
    auto tally=[&](const char* what, const Three& an, const Three& fd)
    {
        for (int t=0;t<3;t++)
        {
            std::printf("  [GPW PP] %-10s %-5s analytic % .10e  FD % .10e  diff %.2e\n", what, kName[t], an[t], fd[t], an[t]-fd[t]);
            big[t]=qchem::NanMax(big[t],std::fabs(fd[t])); worst[t]=qchem::NanMax(worst[t],std::fabs(an[t]-fd[t]));
        }
    };
    const double h=5e-4;
    for (size_t a=0;a<2;a++)
        for (int c=0;c<3;c++)
        {
            const Three fd=rich([&](double s){ rvec3_t e(0,0,0); (c==0 ? e.x : c==1 ? e.y : e.z)=s; return energies(CellOf(a,e)); }, h);
            char what[16]; std::snprintf(what, sizeof what, "atom %zu %c", a, "xyz"[c]);
            tally(what, Three{Comp((*gS)[a],c), Comp((*gL)[a],c), Comp((*gK)[a],c)}, fd);
        }
    for (int u=0;u<3;u++)
        for (int v=0;v<3;v++)
        {
            const Three fd=rich([&](double s){ return energies(StrainedOf(u,v,s)); }, h);
            char what[16]; std::snprintf(what, sizeof what, "strain %c%c", "xyz"[u], "xyz"[v]);
            tally(what, Three{(*vS)(u+1,v+1), (*vL)(u+1,v+1), (*vK)(u+1,v+1)}, fd);
        }
    // 1e-6 of the largest: the default screen (1e-10) steps under a displacement, measured 2e-7 relative on the short part (2026-11-19).
    for (int t=0;t<3;t++)
    {
        ASSERT_GT(big[t], 1e-3) << kName[t];
        EXPECT_LT(worst[t], 1e-6*big[t]) << "the GPW " << kName[t] << " PP force / virial at fixed D is not its energy's finite difference";
    }
}

// THE RAW RASTER GATHER's PULLBACK AND VIRIAL (lane B 2026-11-19, READY 3: the XC term's raster route): Overlap3C's applyRawAdjointPullback
// / Virial against the central difference of Re Tr(D applyRawAdjoint(v)) at a FIXED field v per raster index, the block rebuilt on displaced
// atoms and on a strained cell (the sizing box holds the raster), at the same NON-TRIM k.  The virial includes the raster weight's dilation.
TEST(GPW_Force, TheRawRasterGathersPullbackAndVirialAreItsFiniteDifference)
{
    const UnitCell cell=CellOf();
    const auto gpw=Block(cell);
    const auto& ev=*gpw;
    const size_t n=static_cast<const Complex_OIBS&>(*gpw).GetNumFunctions();
    const chmat_t D=RandomHermitian(n);
    const PairProjection<dcmplx> g=ev.Overlap3CTensor();
    ASSERT_TRUE(g.applyRawAdjoint && g.applyRawAdjointPullback && g.applyRawAdjointVirial) << "the GPW tensor carries the raw gather's derivatives";
    const size_t NR=ev.DensityGrid().RasterSize();
    rvec_t v(NR);
    for (size_t r=0;r<NR;r++) v[r]=-0.4+0.3*std::sin(0.37*double(r))+0.1*std::cos(0.011*double(r)*double(r%17));   // a fixed, rough field per index
    auto ReTr=[&](const chmat_t& M)
    {
        double t=0.0;
        for (size_t i=0;i<n;i++)
        {
            t+=std::real(dcmplx(D(i,i)))*std::real(dcmplx(M(i,i)));
            for (size_t j=i+1;j<n;j++) t+=2.0*std::real(std::conj(dcmplx(D(i,j)))*dcmplx(M(i,j)));
        }
        return t;
    };
    auto energy=[&](const UnitCell& c)
    {
        const auto b=Block(c);
        const auto& e=*b;
        EXPECT_EQ(e.DensityGrid().RasterSize(), NR) << "the sizing box holds the raster";
        return ReTr(e.Overlap3CTensor().applyRawAdjoint(v));
    };
    const rvec3vec_t G=g.applyRawAdjointPullback(v, D, &cell);
    const rmat3d_t   V=g.applyRawAdjointVirial(v, D, &cell);
    ASSERT_EQ(G.size(), 2u);
    double big=0.0, worst=0.0;
    const double h=1e-3;
    for (size_t a=0;a<2;a++)
        for (int c=0;c<3;c++)
        {
            auto central=[&](double s){ rvec3_t e(0,0,0); (c==0 ? e.x : c==1 ? e.y : e.z)=s; return (energy(CellOf(a,e))-energy(CellOf(a,-1.0*e)))/(2*s); };
            const double fd=(4.0*central(0.5*h)-central(h))/3.0, an=Comp(G[a],c);   // Richardson: the rough field's h^2 term is ~1e-6 relative
            std::printf("  [GPW raw gather] atom %zu %c  analytic % .10e  FD % .10e  diff %.2e\n", a, "xyz"[c], an, fd, an-fd);
            big=qchem::NanMax(big,std::fabs(fd)); worst=qchem::NanMax(worst,std::fabs(an-fd));
        }
    for (int u=0;u<3;u++)
        for (int w=0;w<3;w++)
        {
            auto central=[&](double s){ return (energy(StrainedOf(u,w,s))-energy(StrainedOf(u,w,-s)))/(2*s); };
            const double fd=(4.0*central(0.5*h)-central(h))/3.0, an=V(u+1,w+1);
            std::printf("  [GPW raw gather] strain %c%c  analytic % .10e  FD % .10e  diff %.2e\n", "xyz"[u], "xyz"[w], an, fd, an-fd);
            big=qchem::NanMax(big,std::fabs(fd)); worst=qchem::NanMax(worst,std::fabs(an-fd));
        }
    ASSERT_GT(big, 1e-3) << "a vanishing derivative cannot show the walk is wired";
    EXPECT_LT(worst, 1e-6*big) << "the raw gather's pullback / virial at fixed v and D is not its finite difference";
}

// THE POINT'S ORBITAL CORE (GridOwnershipDesign S4b; it replaced OpenWork row 288's KB store): a pilot reference keeps the run's molecular
// basis at the run's geometry, and only its rasters and ball differ, so its grid-free tables are the run's.  Two blocks over one k-block
// (since S4c step 3 a block holds no raster at all: the rasters ride the fits) take ONE core from the point's set: the second builds no KB,
// S, T, nuclear or local-PP short table, and both read exactly the tables a block with its own core builds.
TEST(GPW_Force, ABlockOverTheRunsMolecularBasisReadsTheRunsTablesFromThePointsCore)
{
    const auto gth=Pseudopotential::GetGTH("Si","LDA",4);
    const UnitCell cell=CellOf();
    const auto mol=Mol(cell);
    const auto cores=std::make_shared<BasisSet::Gaussian::GPW_OrbitalCores>();
    const auto irrep=Symmetry::BlochFactory(kMesh, kIndex);
    auto block=[&](std::shared_ptr<const BasisSet::Gaussian::GPW_OrbitalCore> core)
    {
        return std::make_unique<GPW_IBS>(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), irrep, mol,
                                         BasisSet::Gaussian::GpwFallbackRaster{},
                                         BasisSet::Gaussian::MakeLatticeScreener(true, BasisSet::Gaussian::GPWTolerances{}.densityEps),
                                         nullptr, BasisSet::Gaussian::CellImages::Periodic, nullptr, BasisSet::Gaussian::GPWTolerances{}, core);
    };
    auto pointCore=[&]{return cores->Get(mol, cell, Symmetry::Lattice_3D::Getk(irrep), irrep->IsReal(), false);};
    const auto run=block(pointCore()), ref=block(pointCore()), own=block(nullptr);
    EXPECT_EQ(cores->Builds(), 1u) << "one core per k-block, whatever the ball";
    EXPECT_EQ(cores->Asks(), 2u);
    EXPECT_EQ(&run->Core(), &ref->Core()) << "the run and the reference share the point's core";
    EXPECT_NE(&own->Core(), &run->Core()) << "a block given no core makes its own";
    const BasisSet::Orbital_PP_IBS<dcmplx>& runPP=*run;
    const BasisSet::Orbital_PP_IBS<dcmplx>& refPP=*ref;
    const BasisSet::Orbital_PP_IBS<dcmplx>& ownPP=*own;
    const chmat_t Hrun=runPP.MakeProjectorMatrix(&cell, gth.nonlocal);
    EXPECT_EQ(cores->KBBuilds(), 1u) << "the run's block fills its core";
    const chmat_t Href=refPP.MakeProjectorMatrix(&cell, gth.nonlocal);
    const auto byL=refPP.MakeProjectorMatrixByL(&cell, gth.nonlocal);
    EXPECT_EQ(cores->KBBuilds(), 1u) << "the reference block, on another ball, builds no KB matrix of its own";
    const size_t before=run->Core().TableBuilds();
    const chmat_t Sref=ref->OverlapMatrix(), Srun=run->OverlapMatrix();
    const chmat_t Vref=refPP.MakeSpeciesFieldMatrix(&cell, gth.local, BasisSet::FieldRange::Short, nullptr), Vrun=runPP.MakeSpeciesFieldMatrix(&cell, gth.local, BasisSet::FieldRange::Short, nullptr);
    EXPECT_EQ(run->Core().TableBuilds(), before+2) << "S and the local-PP short matrix: built once for the two blocks";
    const chmat_t Hown=ownPP.MakeProjectorMatrix(&cell, gth.nonlocal);
    const chmat_t Sown=own->OverlapMatrix(), Vown=ownPP.MakeSpeciesFieldMatrix(&cell, gth.local, BasisSet::FieldRange::Short, nullptr);
    const size_t n=Hown.rows();
    ASSERT_EQ(Href.rows(), n);
    for (size_t i=0;i<n;i++)
        for (size_t j=i;j<n;j++)
        {
            EXPECT_EQ(dcmplx(Href(i,j)), dcmplx(Hown(i,j))) << "the shared KB matrix is the one a block builds: bit-identical (" << i << "," << j << ")";
            EXPECT_EQ(dcmplx(Hrun(i,j)), dcmplx(Hown(i,j))) << "the KB matrices do not read the ball";
            EXPECT_EQ(dcmplx(Sref(i,j)), dcmplx(Sown(i,j))) << "S";
            EXPECT_EQ(dcmplx(Srun(i,j)), dcmplx(Sown(i,j))) << "S does not read the ball";
            EXPECT_EQ(dcmplx(Vref(i,j)), dcmplx(Vown(i,j))) << "local-PP short";
            EXPECT_EQ(dcmplx(Vrun(i,j)), dcmplx(Vown(i,j))) << "local-PP short does not read the ball";
        }
    chmat_t sum=blazem::zeroH<dcmplx>(n);
    for (const auto& [l,m] : byL) sum+=m;
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) EXPECT_EQ(dcmplx(sum(i,j)), dcmplx(Href(i,j))) << "lumped == the sum of the shared channels";
}

// A CORE IS KEYED BY ITS FUNCTIONS: a block over another k, or a core handed to a block over other functions, never shares (S4b).
TEST(GPW_Force, AnOrbitalCoreServesOnlyItsOwnFunctions)
{
    const UnitCell cell=CellOf();
    const auto mol=Mol(cell);
    BasisSet::Gaussian::GPW_OrbitalCores cores;
    const auto a=cores.Get(mol, cell, rvec3_t(0,0,0), true, false);
    const auto b=cores.Get(mol, cell, rvec3_t(0.5,0,0), true, false);
    const auto c=cores.Get(mol, cell, rvec3_t(0,0,0), true, true);
    EXPECT_EQ(cores.Builds(), 3u) << "another k and the home-only mode are other functions";
    EXPECT_EQ(cores.Get(mol, cell, rvec3_t(0,0,0), true, false), a) << "the same functions: the same core";
    EXPECT_NE(a, b); EXPECT_NE(a, c);
    const auto irrep=Symmetry::BlochFactory(kMesh, kIndex);
    const rvec3_t k=Symmetry::Lattice_3D::Getk(irrep);
    const auto wrong=cores.Get(mol, cell, k+rvec3_t(0.25,0,0), false, false);
    EXPECT_THROW(GPW_IBS(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), irrep, mol,
                         BasisSet::Gaussian::GpwFallbackRaster{},
                         BasisSet::Gaussian::MakeLatticeScreener(true, BasisSet::Gaussian::GPWTolerances{}.densityEps),
                         nullptr, BasisSet::Gaussian::CellImages::Periodic, nullptr, BasisSet::Gaussian::GPWTolerances{}, wrong),
                 std::invalid_argument) << "a core over another k is a wiring error";
}

// ONE BLOCK, TWO RASTERS, TWO V_loc LONG MATRICES (GridOwnershipDesign S4c step 2).  The long range is sampled on the raster the handed-in fit
// carries, never on one the block holds: so one block asked with a fit over ANOTHER ladder answers that ladder's V_long, exactly what a block
// built on that ladder answers, and the two differ.  This is what lets a block be shared across raster recipes (S4c step 4) without the
// 2026-10-31 grid-audit bug (a reference reading the run's V_long).  The Ven_PP_Long term holds ONE fit and caches per term instance, so a
// Hamiltonian on each recipe gets its own matrix.
TEST(GPW_Force, OneBlockAskedOnTwoRastersGivesEachRastersLocalPPLong)
{
    const auto gth=Pseudopotential::GetGTH("Si","LDA",4);
    const UnitCell cell=CellOf();
    const auto mol=Mol(cell);
    const auto irrep=Symmetry::BlochFactory(kMesh, kIndex);
    const auto registry=std::make_shared<qcMesh::RasterGridRegistry>();
    auto ladder=[&](double ecut){return BasisSet::Gaussian::MakeRasterLadder(cell, *mol, {.densityEcut=ecut}, registry);};
    auto block=[&]
    {
        return std::make_unique<GPW_IBS>(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), irrep, mol, BasisSet::Gaussian::GpwFallbackRaster{},
                                         BasisSet::Gaussian::MakeLatticeScreener(true, BasisSet::Gaussian::GPWTolerances{}.densityEps),
                                         nullptr, BasisSet::Gaussian::CellImages::Periodic, nullptr, BasisSet::Gaussian::GPWTolerances{});
    };
    const auto lA=ladder(6.0), lB=ladder(12.0);
    const auto shared=block(), ownB=block();
    const BasisSet::Gaussian::GpwRasterFit fitA(lA, "densityFit"), fitB(lB, "densityFit");
    auto vLong=[&](const GPW_IBS& b, const BasisSet::IrrepBasisSet_IDs& fit)
    {const BasisSet::Orbital_PP_IBS<dcmplx>& pp=b; return pp.MakeSpeciesFieldMatrix(&cell, gth.local, BasisSet::FieldRange::Long, &fit);};
    const chmat_t VA=vLong(*shared, fitA), VB=vLong(*shared, fitB), VBown=vLong(*ownB, fitB);
    const size_t n=VA.rows();
    ASSERT_EQ(VB.rows(), n);
    double diff=0.0;
    for (size_t i=0;i<n;i++)
        for (size_t j=i;j<n;j++)
        {
            diff=std::max(diff, std::abs(dcmplx(VA(i,j))-dcmplx(VB(i,j))));
            EXPECT_EQ(dcmplx(VB(i,j)), dcmplx(VBown(i,j))) << "the shared block on raster B answers what another block asked on B answers (" << i << "," << j << ")";
        }
    EXPECT_GT(diff, 0.0) << "two rasters: two V_long matrices (the block read the fit's ladder; it holds none)";
    const BasisSet::Orbital_PP_IBS<dcmplx>& pp=*shared;
    EXPECT_THROW((void)pp.MakeSpeciesFieldMatrix(&cell, gth.local, BasisSet::FieldRange::Long, nullptr), std::invalid_argument)
        << "a GPW block's long range has no analytic route: an ask without a raster fit is refused";
}

// THE SHARED V_loc LONG MATRICES (GridOwnershipDesign S3): the point's store keys a V_long matrix by its assembly's CONTENT, so a basis whose
// V_long levels repeat another's over the same molecular basis builds nothing, and one on other levels builds its own.  Every matrix read
// from the store is exactly the one a block without a store builds.
TEST(GPW_Force, AStoredLocalPPLongMatrixIsSharedByContentAndIsTheOneABlockBuilds)
{
    const auto gth=Pseudopotential::GetGTH("Si","LDA",4);
    const UnitCell cell=CellOf();
    const auto mol=Mol(cell);
    const auto store=std::make_shared<BasisSet::Gaussian::LocalPPLongStore>();
    const auto irrep=Symmetry::BlochFactory(kMesh, kIndex);
    auto block=[&](std::shared_ptr<BasisSet::Gaussian::LocalPPLongStore> s)
    {
        return std::make_unique<GPW_IBS>(std::make_shared<::qchem::BasisSet::BasisCache>(), cell, MakeMeshMaker(cell), irrep, mol,
                                         BasisSet::Gaussian::GpwFallbackRaster{},
                                         BasisSet::Gaussian::MakeLatticeScreener(true, BasisSet::Gaussian::GPWTolerances{}.densityEps),
                                         nullptr, BasisSet::Gaussian::CellImages::Periodic, nullptr, BasisSet::Gaussian::GPWTolerances{},
                                         nullptr, s);
    };
    const auto fit6=FitAt(cell, *mol, 6.0), fit12=FitAt(cell, *mol, 12.0);   // the rasters: each fit carries its ladder (S4c step 3)
    auto vLong=[&](const GPW_IBS& b, const BasisSet::cFIT_CD_ABS& f)
    {const BasisSet::Orbital_PP_IBS<dcmplx>& pp=b; return pp.MakeSpeciesFieldMatrix(&cell, gth.local, BasisSet::FieldRange::Long, &f);};
    const auto run=block(store), twin=block(store), finer=block(store), own6=block(nullptr), own12=block(nullptr);
    const chmat_t Hrun=vLong(*run, *fit6);
    EXPECT_EQ(store->Builds(), 1u) << "the run's block fills the store";
    const chmat_t Htwin=vLong(*twin, *fit6);
    EXPECT_EQ(store->Builds(), 1u) << "a second basis on the same V_long levels builds no matrix of its own";
    const chmat_t Hfiner=vLong(*finer, *fit12);
    EXPECT_EQ(store->Builds(), 2u) << "a basis on another ball has other V_long levels: its own matrix";
    EXPECT_EQ(store->Asks(), 3u);
    const chmat_t H6=vLong(*own6, *fit6), H12=vLong(*own12, *fit12);
    const size_t n=H6.rows();
    ASSERT_EQ(Hrun.rows(), n);
    for (size_t i=0;i<n;i++)
        for (size_t j=i;j<n;j++)
        {
            EXPECT_EQ(dcmplx(Hrun(i,j)),   dcmplx(H6(i,j)))  << "the stored matrix is the one a block builds: bit-identical (" << i << "," << j << ")";
            EXPECT_EQ(dcmplx(Htwin(i,j)),  dcmplx(H6(i,j)))  << "the twin reads the run's matrix (" << i << "," << j << ")";
            EXPECT_EQ(dcmplx(Hfiner(i,j)), dcmplx(H12(i,j))) << "the finer basis reads its own (" << i << "," << j << ")";
        }
}
