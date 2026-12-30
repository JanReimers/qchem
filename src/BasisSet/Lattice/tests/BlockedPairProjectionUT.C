// File: BasisSet/Lattice/tests/BlockedPairProjectionUT.C  A basis set's <ab|f> tables, one per irrep (V-DFT-BASISSET stage B, user 2026-12-30).
//
// THREE KINDS OF GATE on BlockedPairProjection, over three blocks of ONE lattice basis (two Bloch blocks at general k, one real TRIM block):
//   1. WHAT IT REFUSES: a block of another basis set under a label it holds, an irrep it does not hold, a table asked for at the other scalar, an
//      irrep inserted twice (in either map), a null table, a wrong count of density matrices, a D on the other scalar, a route no table gives.
//   2. THE WHOLE RUN IS THE SUM OF ITS BLOCKS: the folded contraction (the blocks' pair coefficients summed before the grid) and its two
//      derivatives against the block-by-block sums, on every route.  The rig is checked to fold, or the gate would be vacuous.
//   3. ITS ADJOINT IS ITS ADJOINT: Sum_b Tr(D_b H_b[v]) = Sum_g w_g v_g rho(r_g) on the delta fit, whose real block's table is real.
#include "gtest/gtest.h"
#include <cmath>
#include <complex>
#include <memory>
#include <stdexcept>
#include <vector>

import qchem.BasisSet.BlockedPairProjection;
import qchem.BasisSet.Internal.ThreeCentreSource;          // BlockTables: a block's own table (tests may cheat)
import qchem.Tests.PW_Fields;                              // LooseBlocks: the orbital set of hand-built blocks
import qchem.Tests.GPW_TestBlock;                          // a bare GPW block with the ladder its fits come from
import qchem.BasisSet.Gaussian.Point.Factory;
import qchem.BasisSet.Gaussian.Lattice.LatticeSum1E;      // ToleranceBinding: the molecular basis carries the pair-loop tolerances
import qchem.BasisSet.DeltaFit_IBS;
import qchem.BasisSet;
import qchem.Mesh;
import qchem.Symmetry.Factory;                             // BlochFactory
import qchem.Structure.MeshFactory;                        // MakeMeshMaker
import qchem.UnitCell;
import qchem.Types;
import qchem.Blaze;
import qchem.NanMax;                                       // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)

using namespace qchem;
using namespace qchem::BasisSet;
using qchem::tests::gpw::tGpwTestBlock;
using qchem::tests::pw::LooseBlocks;
using tables_t=BlockedPairProjection<dcmplx>;

namespace
{
template <class U> hmat_t<U> SomeD(size_t n, double seed)
{
    hmat_t<U> D(n);
    for (size_t i=0; i<n; i++) for (size_t j=i; j<n; j++)
    {
        const double a=std::cos(seed+0.7*double(i)+1.1*double(j))/(1.0+double(j-i)), b= i==j ? 0.0 : std::sin(seed*double(i+2*j))/(1.0+double(j));
        if constexpr (std::is_same_v<U,dcmplx>) D(i,j)=dcmplx(a,b);
        else                                    D(i,j)=a;
    }
    return D;
}

struct Rig
{
    UnitCell cell{8.0};
    std::shared_ptr<const Real_BS> mol;
    std::shared_ptr<BasisCache> cache=std::make_shared<BasisCache>();
    std::unique_ptr<tGpwTestBlock<dcmplx>> k1, k2;       // k = (1/4,0,0) and (1/4,1/2,3/4)
    std::unique_ptr<tGpwTestBlock<double>> re;           // k = (1/2,0,0): TRIM, real
    std::unique_ptr<LooseBlocks<dcmplx>>   orbitals;
    std::shared_ptr<const cFIT_SF_ABS>     raster;       // the ladder's plane-wave fit
    std::shared_ptr<const DeltaFit_IBS<dcmplx>> delta;
    FitQuadrature quad;
    hmat_t<dcmplx> D1, D2;
    hmat_t<double> Dr;

    Rig()
    {
        cell.AddAtom(14, {0.5 ,0.5 ,0.5 });
        cell.AddAtom(14, {0.71,0.62,0.55});              // two atoms, no symmetry: every force component is live
        // The collocation drops what falls below densityEps AFTER weighting by the D it is given, so a fold (one summed D) and its blocks drop
        // different terms: they agree to that screen, 1e-10 by default.  Tightened here, the two must agree to roundoff.
        qchem::tests::gpw::GPWTolerances tol;
        tol.densityEps=1e-15;
        namespace M = qchem::BasisSet::Gaussian;
        std::unique_ptr<Real_BS> atoms(M::Factory(M::BasisSetData::SIPP, &cell, M::Engine::MnD, M::Angular::Cartesian));
        dynamic_cast<M::ToleranceBinding&>(*atoms).BindTolerances(tol);
        mol=std::move(atoms);
        k1=std::make_unique<tGpwTestBlock<dcmplx>>(cache, cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ivec3_t(1,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), 6.0,
                                                 qchem::tests::gpw::CellImages::Periodic, 2.0, 4.0, qchem::tests::gpw::RasterFields::HartreeXC, tol);
        k2=std::make_unique<tGpwTestBlock<dcmplx>>(cache, cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ivec3_t(1,2,3), mol, k1->RasterLadder());
        re=std::make_unique<tGpwTestBlock<double>>(cache, cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ivec3_t(2,0,0), mol, k1->RasterLadder());
        orbitals=std::make_unique<LooseBlocks<dcmplx>>(k1.get(), k2.get(), re.get());
        raster.reset(k1->CreateVxcFitBasisSet(&cell, {}));
        rvec3vec_t pts(40);
        rvec_t     w  (40);
        for (size_t g=0; g<pts.size(); g++)
        {
            pts[g]=cell.ToCartesian(rvec3_t(0.37+0.013*double(g), 0.81-0.017*double(g), 0.42+0.009*double(g)));
            w[g]=0.5+0.03*double(g);                     // unequal weights: a dropped or doubled weight moves the adjoint identity
        }
        quad=FitQuadrature{std::make_shared<const qcMesh::Mesh>(pts, w), {}};
        delta=std::make_shared<const DeltaFit_IBS<dcmplx>>(std::make_shared<BasisCache>(), quad, Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0)));
        D1=SomeD<dcmplx>(k1->GetNumFunctions(), 0.3); D2=SomeD<dcmplx>(k2->GetNumFunctions(), 1.7); Dr=SomeD<double>(re->GetNumFunctions(), 2.9);
    }
    std::vector<FoldBlockRef> Blocks() const {return {{.bloch=k1.get()}, {.real=re.get()}, {.bloch=k2.get()}};}
    std::vector<FoldBlockD>   Ds    () const {return {FoldBlockD(D1), FoldBlockD(Dr), FoldBlockD(D2)};}
};

double Size(const ΔG_Map& a) {double m=0.0; for (const auto& [g,v] : a) m=NanMax(m, std::abs(v)); return m;}
double MaxDiff(const ΔG_Map& a, const ΔG_Map& b)
{
    if (a.size()!=b.size()) return INFINITY;
    double m=0.0;
    for (const auto& [g,v] : a) {const auto it=b.find(g); if (it==b.end()) return INFINITY; m=NanMax(m, std::abs(v-it->second));}
    return m;
}
double MaxDiff(const rvec_t& a, const rvec_t& b)
{
    if (a.size()!=b.size()) return INFINITY;
    double m=0.0;
    for (size_t i=0; i<a.size(); i++) m=NanMax(m, std::fabs(a[i]-b[i]));
    return m;
}
double Size(const rvec_t& a) {return MaxDiff(a, rvec_t(a.size(),0.0));}
template <class U> double Tr(const hmat_t<U>& D, const ReadOnly<hmat_t<U>>& H)     // Re Tr(D H)
{
    double s=0.0;
    for (size_t i=0; i<D.rows(); i++) for (size_t j=0; j<D.rows(); j++) s+=std::real(dcmplx(U(D(i,j))*U(H(j,i))));
    return s;
}
} // namespace

TEST(BlockedPairProjection, HoldsOneTablePerIrrepInTheMapOfItsBlocksScalar)
{
    const Rig r;
    const tables_t t=r.orbitals->Overlap3C(r.delta);
    EXPECT_EQ(t.size(), 3u);
    EXPECT_FALSE(t.empty());
    EXPECT_TRUE (t.IsReal(SpatialIrrep(r.re->GetSymt())));
    EXPECT_FALSE(t.IsReal(SpatialIrrep(r.k1->GetSymt())));
    EXPECT_NO_THROW((void)t.Table<double>(*r.re)) << "a real block against a delta fit has a REAL table";
    const tables_t p=r.orbitals->Overlap3C(r.raster);
    EXPECT_NO_THROW((void)p.Table<dcmplx>(*r.re)) << "the same block against a plane-wave fit has a COMPLEX one";
    EXPECT_TRUE(p.IsReal(SpatialIrrep(r.re->GetSymt()))) << "the map follows the ORBITAL block, as H's and D's do";
    const tables_t copy=t;
    EXPECT_EQ(&copy.Table<double>(*r.re), &t.Table<double>(*r.re)) << "a copy shares the tables";
}

TEST(BlockedPairProjection, RefusesABlockItWasNotBuiltFrom)
{
    const Rig r;
    // The same labels on OTHER instances: another basis set's blocks, one per map.
    const tGpwTestBlock<dcmplx> k1b(r.cache, r.cell, MakeMeshMaker(r.cell), ivec3_t(4,4,4), ivec3_t(1,0,0), r.mol, r.k1->RasterLadder());
    const tGpwTestBlock<double> reb(r.cache, r.cell, MakeMeshMaker(r.cell), ivec3_t(4,4,4), ivec3_t(2,0,0), r.mol, r.k1->RasterLadder());
    const tables_t t=r.orbitals->Overlap3C(r.raster);
    EXPECT_THROW((void)t.Table<dcmplx>(k1b), std::logic_error) << "a Bloch block of another set, under a label the tables hold";
    EXPECT_THROW((void)t.Table<dcmplx>(reb), std::logic_error) << "a real one";
    EXPECT_THROW((void)t.Contract({{.bloch=&k1b}}, {FoldBlockD(r.D1)}), std::logic_error) << "the whole-run contraction checks too";
    EXPECT_THROW((void)t.Realizes(ProjectionRoute::Raw, {{.real=&reb}}), std::logic_error);
    EXPECT_NO_THROW((void)t.Table<dcmplx>(*r.k1)) << "the refusals left its own block served";
    // An irrep it does not hold.
    const tables_t only1=LooseBlocks<dcmplx>(r.k1.get()).Overlap3C(r.raster);
    EXPECT_THROW((void)only1.Table<dcmplx>(*r.k2), std::logic_error);
    EXPECT_THROW((void)only1.IsReal(SpatialIrrep(r.k2->GetSymt())), std::logic_error);
    // The held irrep, on the OTHER orbital scalar: a complex block at the real one's k.
    const tGpwTestBlock<dcmplx> cplxTwin(r.cache, r.cell, MakeMeshMaker(r.cell), ivec3_t(4,4,4), ivec3_t(2,0,0), r.mol, r.k1->RasterLadder());
    EXPECT_THROW((void)t.Table<dcmplx>(cplxTwin), std::logic_error);
}

TEST(BlockedPairProjection, RefusesATableAtTheOtherScalar)
{
    const Rig r;
    EXPECT_THROW((void)r.orbitals->Overlap3C(r.delta ).Table<dcmplx>(*r.re), std::logic_error) << "a real table, asked for as complex";
    EXPECT_THROW((void)r.orbitals->Overlap3C(r.raster).Table<double>(*r.re), std::logic_error) << "a complex table, asked for as real";
}

TEST(BlockedPairProjection, InsertRefusesADuplicateIrrepInEitherMapAndANullTable)
{
    const Rig r;
    tables_t t(r.raster);
    EXPECT_TRUE(t.empty());
    // A block's own table, from the source the basis set fills its tables from (tests may cheat).
    auto own=[&](const auto& block){return dynamic_cast<const BlockTables<dcmplx>&>(block).ShareOverlap3C(*r.raster);};
    t.Insert(*r.k1, own(*r.k1));
    t.Insert(*r.re, own(*r.re));
    EXPECT_THROW(t.Insert(*r.k1, own(*r.k1)), std::logic_error) << "the same block twice";
    const tGpwTestBlock<dcmplx> cplxTwin(r.cache, r.cell, MakeMeshMaker(r.cell), ivec3_t(4,4,4), ivec3_t(2,0,0), r.mol, r.k1->RasterLadder());
    EXPECT_THROW(t.Insert(cplxTwin, own(*r.re)), std::logic_error) << "an irrep the REAL map holds, offered to the complex one";
    EXPECT_THROW(t.Insert(*r.k2, std::shared_ptr<const PairProjection<dcmplx>>()), std::logic_error) << "no table";
    EXPECT_EQ(t.size(), 2u) << "a refused insert left nothing behind";
    EXPECT_THROW(tables_t(nullptr), std::logic_error) << "tables against no fit";
}

TEST(BlockedPairProjection, RefusesAMismatchedListOfDensities)
{
    const Rig r;
    const tables_t t=r.orbitals->Overlap3C(r.raster);
    EXPECT_THROW((void)t.Contract(r.Blocks(), {FoldBlockD(r.D1)}), std::logic_error) << "three blocks, one D";
    EXPECT_THROW((void)t.Contract({{.bloch=r.k1.get()}}, r.Ds()), std::logic_error) << "one block, three Ds: the extra ones must not be dropped in silence";
    EXPECT_THROW((void)t.Contract({FoldBlockRef{}}, {FoldBlockD(r.D1)}), std::logic_error) << "a block that names no orbital block";
    const tables_t d=r.orbitals->Overlap3C(r.delta);
    EXPECT_THROW((void)d.Contract({{.real=r.re.get()}}, {FoldBlockD(r.D1)}, ProjectionRoute::Raw), std::exception) << "a complex D for a real block";
    EXPECT_FALSE(d.Realizes(ProjectionRoute::Levels, r.Blocks())) << "points have no ladder";
    EXPECT_THROW((void)d.Contract(r.Blocks(), r.Ds(), ProjectionRoute::Levels), std::logic_error);
    EXPECT_FALSE(t.Realizes(ProjectionRoute::Ball, {})) << "no blocks, nothing realized";
}

TEST(BlockedPairProjection, TheFoldedContractionIsTheSumOverItsBlocks)
{
    const Rig r;
    const tables_t t=r.orbitals->Overlap3C(r.raster);
    ASSERT_NE(t.Table<dcmplx>(*r.k1).FoldDomain()[0], 0u) << "the rig must fold, or the gate is vacuous";
    ASSERT_EQ(t.Table<dcmplx>(*r.k1).FoldDomain(), t.Table<dcmplx>(*r.k2).FoldDomain());
    ASSERT_EQ(t.Table<dcmplx>(*r.k1).FoldDomain(), t.Table<dcmplx>(*r.re).FoldDomain());
    const auto blocks=r.Blocks(); const auto Ds=r.Ds();
    for (ProjectionRoute route : {ProjectionRoute::Ball, ProjectionRoute::Raw})
    {
        SCOPED_TRACE(int(route));
        ASSERT_TRUE(t.Realizes(route, blocks));
        const Projections whole=t.Contract(blocks, Ds, route);
        Projections sum;
        for (size_t b=0; b<blocks.size(); b++) sum+=t.Contract({blocks[b]}, {Ds[b]}, route);
        const Projections first=t.Contract({blocks[0]}, {Ds[0]}, route);
        // 1e-12 relative: roundoff of a grid sum whose terms are of the field's own size.
        if (route==ProjectionRoute::Ball)
        {
            EXPECT_LT(MaxDiff(whole.GMap(), sum.GMap()), 1e-12*Size(whole.GMap()));
            EXPECT_GT(MaxDiff(whole.GMap(), first.GMap()), 1e-3*Size(whole.GMap())) << "every block must weigh in";
        }
        else
        {
            EXPECT_LT(MaxDiff(whole.Vector(), sum.Vector()), 1e-12*Size(whole.Vector()));
            EXPECT_GT(MaxDiff(whole.Vector(), first.Vector()), 1e-3*Size(whole.Vector())) << "every block must weigh in";
        }
    }
    // The points do not fold: a real and two complex tables, summed one by one.
    const tables_t d=r.orbitals->Overlap3C(r.delta);
    rvec_t byHand=d.Table<double>(*r.re).applyRaw(r.Dr);
    byHand+=d.Table<dcmplx>(*r.k1).applyRaw(r.D1);
    byHand+=d.Table<dcmplx>(*r.k2).applyRaw(r.D2);
    EXPECT_LT(MaxDiff(d.Contract(blocks, Ds, ProjectionRoute::Raw).Vector(), byHand), 1e-13*Size(byHand));
}

TEST(BlockedPairProjection, TheFoldedDerivativesAreTheSumsOverTheirBlocks)
{
    const Rig r;
    const tables_t t=r.orbitals->Overlap3C(r.raster);
    const auto blocks=r.Blocks(); const auto Ds=r.Ds();
    const Projections field=t.Contract(blocks, Ds);      // any real field on the fit's own G
    for (const PairProjection<dcmplx>* p : {&t.Table<dcmplx>(*r.re), &t.Table<dcmplx>(*r.k1), &t.Table<dcmplx>(*r.k2)})
    {
        ASSERT_TRUE(RealisesAdjointPullback(*p));
        ASSERT_TRUE(RealisesAdjointVirial(*p));
    }
    const auto F=t.ContractAdjointPullback(field, blocks, Ds, &r.cell);
    const auto V=t.ContractAdjointVirial  (field, blocks, Ds, &r.cell);
    ASSERT_TRUE(F.IsOk() && V.IsOk());
    rvec3vec_t f(F.Value().size(), rvec3_t(0,0,0));
    rmat3_t v(0,0,0, 0,0,0, 0,0,0);
    for (size_t b=0; b<blocks.size(); b++)
    {
        const auto Fb=t.ContractAdjointPullback(field, {blocks[b]}, {Ds[b]}, &r.cell);
        const auto Vb=t.ContractAdjointVirial  (field, {blocks[b]}, {Ds[b]}, &r.cell);
        ASSERT_TRUE(Fb.IsOk() && Vb.IsOk());
        ASSERT_EQ(Fb.Value().size(), f.size());
        for (size_t A=0; A<f.size(); A++) f[A]+=Fb.Value()[A];
        v+=Vb.Value();
    }
    ASSERT_EQ(f.size(), 2u);
    double sizeF=0.0, dF=0.0, sizeV=0.0, dV=0.0;
    for (size_t A=0; A<f.size(); A++) {sizeF=NanMax(sizeF, norm(f[A])); dF=NanMax(dF, norm(rvec3_t(f[A]-F.Value()[A])));}
    for (int i=0; i<3; i++) for (int j=0; j<3; j++) {sizeV=NanMax(sizeV, std::fabs(v(i,j))); dV=NanMax(dV, std::fabs(v(i,j)-V.Value()(i,j)));}
    EXPECT_GT(sizeF, 1e-6); EXPECT_GT(sizeV, 1e-6);
    EXPECT_LT(dF, 1e-11*sizeF); EXPECT_LT(dV, 1e-11*sizeV);
    // A fit with no such derivative says so: an error to the caller, not a zero force.
    const tables_t d=r.orbitals->Overlap3C(r.delta);
    EXPECT_FALSE(RealisesAdjointPullback(d.Table<dcmplx>(*r.k1)));
    EXPECT_FALSE(d.ContractAdjointPullback(field, blocks, Ds, &r.cell).IsOk());
    EXPECT_FALSE(d.ContractAdjointVirial  (field, blocks, Ds, &r.cell).IsOk());
}

TEST(BlockedPairProjection, TheAdjointIsTheContractionsAdjoint)
{
    const Rig r;
    const tables_t d=r.orbitals->Overlap3C(r.delta);
    const rvec_t rho=d.Contract(r.Blocks(), r.Ds(), ProjectionRoute::Raw).Vector();
    rvec_t v(rho.size());
    for (size_t g=0; g<v.size(); g++) v[g]=std::sin(0.4+1.3*double(g));
    const SpatialBlockedMatrix H=d.ContractAdjoint(Projections(v));
    const auto& hr=H.Of<double>(); const auto& hc=H.Of<dcmplx>();
    ASSERT_EQ(hr.size(), 1u); ASSERT_EQ(hc.size(), 2u);
    const double trace=Tr<double>(r.Dr, hr[SpatialIrrep(r.re->GetSymt())])+Tr<dcmplx>(r.D1, hc[SpatialIrrep(r.k1->GetSymt())])+Tr<dcmplx>(r.D2, hc[SpatialIrrep(r.k2->GetSymt())]);
    double sum=0.0, size=0.0;
    const rvec_t& w=r.quad.GetMesh()->Weights();
    for (size_t g=0; g<v.size(); g++) {sum+=w[g]*v[g]*rho[g]; size+=std::fabs(w[g]*v[g]*rho[g]);}
    EXPECT_NEAR(trace, sum, 1e-12*size);
    EXPECT_GT(std::fabs(sum), 1e-3*size) << "the two sides must not both be a cancelled zero";
}
