// File: BasisSet/Lattice/tests/SharedPhiUT.C  The shared δ-fit Φ (lane S 2026-11-19): one k-independent image record per lattice basis,
// phased per block, in place of a dense Φ table per k-block.
//
// TWO GATES:
//   1. THE RECORD IS THE TABLE: PointImages::Bloch at a block's phases equals that block's dense point-set values BIT FOR BIT -- at a
//      NON-TRIM k (a complex value, not just a complex type: CLAUDE.md), at a second k from the SAME record (the sharing), on a real TRIM
//      block, and through the SPHERICAL lattice view (its transform rides on the record, applied after the phase sum).
//   2. THE δ FIT'S CONTRACTIONS AGREE ON BOTH REALIZATIONS: forward, factored forward and adjoint, dense tables vs the shared images, to
//      roundoff (the batched GEMMs sum in a different order; the rows they multiply are bit-identical by gate 1).
#include "gtest/gtest.h"
#include <cmath>
#include <complex>
#include <memory>
#include <vector>
#include <sstream>
#include <stdexcept>

import qchem.BasisSet.Gaussian.Lattice.GPW_IBS;            // tGPW_IBS<T>: the Bloch blocks (and their BlochImageSource face)
import qchem.Constants;   // π
import qchem.Tests.GPW_TestBlock;   // a bare GPW block WITH the ladder its fits come from (S4c step 3: a block holds none)
using qchem::tests::gpw::GpwTestBlock;
using qchem::tests::gpw::tGpwTestBlock;
import qchem.BasisSet.Gaussian.Point.Factory;              // the molecular Gaussian basis over the cell's atoms
import qchem.BasisSet.Gaussian.Lattice.SphericalLatticeView;   // MakeSphericalLatticeView (the GPW_SPHERICAL block)
import qchem.BasisSet.DeltaFit_IBS;                        // the δ fit on both realizations
import qchem.BasisSet;                                     // FitQuadrature
import qchem.Mesh;
import qchem.Symmetry.Factory;                             // BlochFactory (the δ fit's Γ irrep)
import qchem.UnitCell;
import qchem.Types;
import qchem.Blaze;
import qchem.Parallel;                                     // ScopedWorkerThreads (grad rho's thread-count identity)
import qchem.Structure.MeshFactory;   // MakeMeshMaker (the GPW block demands its cell's mesh maker, V-MESH-FACTORY §4.4)
import qchem.BasisSet.Internal.ThreeCentreSource;   // the per-block tables' faces (tests may cheat)
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)

using namespace qchem;
using namespace qchem::BasisSet;
using namespace qchem::BasisSet::Gaussian;

namespace
{
UnitCell MnOCell()   // rocksalt MnO, FCC primitive: Mn d LMultiplets, so the spherical view's transform drops real contaminants
{
    UnitCell c(Matrix3D<double>(0.0,4.20,4.20, 4.20,0.0,4.20, 4.20,4.20,0.0));
    c.AddAtom(25, {0.0,0.0,0.0});
    c.AddAtom( 8, {0.5,0.5,0.5});
    return c;
}
//! The delta basis's per-block tables for blocks of scalar \a U (it has one face for each).
template <class U> const PointFitTables<U>& Faces(const DeltaFit_IBS<dcmplx>& fit) {return fit;}
std::shared_ptr<const Real_BS> Mol(const UnitCell& cell, bool spherical)
{
    std::shared_ptr<const Real_BS> cart(Factory(BasisSetData::VALENCE_LOWQ_VA, &cell, Engine::MnD, Angular::Cartesian));
    return spherical ? std::shared_ptr<const Real_BS>(PG_Spherical::MakeSphericalLatticeView(cart)) : cart;
}
rvec3vec_t SomePoints(const UnitCell& cell)
{
    blazem::VecBuilder<rvec3_t> b;
    for (int a=0;a<5;a++) for (int c=0;c<4;c++) for (int d=0;d<3;d++)
        push_back(b, cell.ToCartesian(rvec3_t(0.13+0.21*a, 0.07+0.29*c, -0.31+0.37*d)));   // some outside the home cell
    return b.take();
}
template <class T> size_t CountDiff(const mat_t<T>& a, const mat_t<T>& b)
{
    size_t n=0;
    for (size_t i=0;i<a.rows();i++) for (size_t j=0;j<a.columns();j++) if (!(a(i,j)==b(i,j))) n++;
    return n;
}
mat_t<double> RealPart(const mat_t<dcmplx>& m)
{
    mat_t<double> r(m.rows(), m.columns());
    for (size_t i=0;i<m.rows();i++) for (size_t j=0;j<m.columns();j++) r(i,j)=std::real(m(i,j));
    return r;
}

void RecordIsTheTable(bool spherical)
{
    const UnitCell cell=MnOCell();
    const auto mol=Mol(cell, spherical);
    auto cache=std::make_shared<BasisCache>();
    const tGpwTestBlock<dcmplx> k1(cache, cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ivec3_t(1,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), 0.0);   // k=(1/4,0,0): complex values
    const tGpwTestBlock<dcmplx> k2(cache, cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ivec3_t(1,2,3), mol, std::make_shared<qcMesh::RasterGridRegistry>(), 0.0);   // a second general k
    const tGpwTestBlock<double> kr(cache, cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ivec3_t(2,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), 0.0);   // k=(1/2,0,0): TRIM, a real block
    const BlochImageSource& s1=k1;
    const BlochImageSource& s2=k2;
    const BlochImageSource& sr=kr;
    ASSERT_TRUE(s1.CanMakePointImages() && s2.CanMakePointImages() && sr.CanMakePointImages());
    EXPECT_EQ(s1.ImageSource().Serial(), s2.ImageSource().Serial()) << "two k-blocks over one lattice basis share one image source";
    EXPECT_EQ(s1.ImageSource().Serial(), sr.ImageSource().Serial()) << "a real TRIM block shares it too";

    const rvec3vec_t pts=SomePoints(cell);
    const PointImages im=s1.MakePointImages(pts);      // ONE record ...
    ASSERT_EQ(im.NumPoints(), pts.size());
    ASSERT_EQ(im.NumFunctions(), k1.GetNumFunctions());
    const mat_t<dcmplx> d1=k1(pts), d2=k2(pts);
    const mat_t<double> dr=kr(pts);
    const mat_t<dcmplx> b1=im.Bloch(s1.ImagePhases(im), 0, pts.size());   // ... phased for three blocks
    const mat_t<dcmplx> b2=im.Bloch(s2.ImagePhases(im), 0, pts.size());
    const mat_t<double> br=RealPart(im.Bloch(sr.ImagePhases(im), 0, pts.size()));
    double imMax=0.0;
    for (size_t i=0;i<d1.rows();i++) for (size_t j=0;j<d1.columns();j++) imMax=qchem::NanMax(imMax, std::abs(std::imag(d1(i,j))));
    ASSERT_GT(imMax, 1e-3) << "the gate must run on complex VALUES (a non-TRIM k), not a complex type with real values";
    EXPECT_EQ(CountDiff(b1, d1), 0u) << "the image record phased at k1 is not k1's table bit for bit";
    EXPECT_EQ(CountDiff(b2, d2), 0u) << "the SAME record phased at k2 is not k2's table bit for bit";
    EXPECT_EQ(CountDiff(br, dr), 0u) << "the same record at a TRIM k is not the real block's table bit for bit";
    // A batch in the middle: rows [lo,hi) are the same rows of the whole table.
    const size_t lo=7, hi=23;
    const mat_t<dcmplx> part=im.Bloch(s1.ImagePhases(im), lo, hi);
    size_t nd=0;
    for (size_t q=lo;q<hi;q++) for (size_t j=0;j<d1.columns();j++) if (!(part(q-lo,j)==d1(q,j))) nd++;
    EXPECT_EQ(nd, 0u) << "a row batch differs from the same rows of the whole table";
    EXPECT_LT(double(im.NumNonzero()), double(pts.size()*im.NumFunctions())*double(im.Offsets().size()))
        << "the record must be sparse in the images";
}
} // namespace

TEST(SharedPhi, ImageRecordIsTheBlochTableBitForBit_Cartesian) {RecordIsTheTable(false);}
TEST(SharedPhi, ImageRecordIsTheBlochTableBitForBit_Spherical) {RecordIsTheTable(true);}

//! Gate 2: the δ fit's three contractions, dense tables vs the shared images, on two complex k-blocks and a real TRIM block.  The mesh
//! is big enough that the record is built from MANY chunks (merged in order), which on the spherical view each carry its transform.
namespace
{
void ContractionsAgree(bool spherical)
{
    const UnitCell cell=MnOCell();
    std::shared_ptr<const Structure> st=cell.Clone();
    const auto mol=Mol(cell, spherical);
    auto cache=std::make_shared<BasisCache>();
    const tGpwTestBlock<dcmplx> k1(cache, cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ivec3_t(1,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), 0.0);
    const tGpwTestBlock<dcmplx> k2(cache, cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ivec3_t(1,2,3), mol, std::make_shared<qcMesh::RasterGridRegistry>(), 0.0);
    const tGpwTestBlock<double> kr(cache, cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ivec3_t(2,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), 0.0);
    const FitQuadrature q=MakeMeshMaker(cell)->Make(qcMesh::MeshParams{.nUniform=14, .cellKind=qcMesh::UnitCellKind::Uniform}, qcMesh::NoSymmetry());
    const auto sym=Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0));
    auto sourceOf=[](const IrrepBasisSet_IDs& b){return dynamic_cast<const BlochImageSource*>(&b);};
    DeltaFit_IBS<dcmplx> dense (std::make_shared<BasisCache>(), q, sym, {}, sourceOf);
    DeltaFit_IBS<dcmplx> images(std::make_shared<BasisCache>(), q, sym, {}, sourceOf);
    PhiFootprint seen;
    const std::vector<const Orbital_1E_IBS<dcmplx>*> cb{&k1, &k2};
    const std::vector<const Orbital_1E_IBS<double>*> rb{&kr};
    EXPECT_EQ(dense.ChoosePhiRealization(cb, rb, [&](const PhiFootprint& f){seen=f; return PhiRealization::Dense;}), PhiRealization::Dense);
    EXPECT_EQ(images.ChoosePhiRealization(cb, rb, [](const PhiFootprint&){return PhiRealization::Images;}), PhiRealization::Images);
    const size_t n=k1.GetNumFunctions(), npts=q.size();
    EXPECT_EQ(seen.points, npts);
    EXPECT_EQ(seen.complexBlocks, 2u);
    EXPECT_EQ(seen.realBlocks, 1u);
    EXPECT_EQ(seen.imageSources, 1u) << "three blocks over one lattice basis: one image record";
    EXPECT_TRUE(seen.imagesAvailable);
    EXPECT_DOUBLE_EQ(seen.denseBytes, double(npts)*double(n)*(2.0*sizeof(dcmplx)+sizeof(double))) << "the dense bytes are a count";
    EXPECT_GT(seen.imagesBytes, 0.0);

    // A Hermitian D, its factor, and a field: deterministic, structured.
    chmat_t D(n); mat_t<dcmplx> L(n, 3);
    for (size_t i=0;i<n;i++)
    {
        for (size_t j=i;j<n;j++) D(i,j)=dcmplx(0.3/(1.0+i+j), i==j ? 0.0 : 0.05*std::sin(double(i)-2.0*j));
        for (size_t m=0;m<3;m++) L(i,m)=dcmplx(std::cos(0.7*i+m), 0.2*std::sin(1.3*i-m));
    }
    rvec_t v(npts);
    for (size_t g=0;g<npts;g++) v[g]=1.0+0.5*std::sin(0.01*double(g));
    auto rel=[](const auto& a, const auto& b)
    {
        double d=0, s=0;
        for (size_t i=0;i<a.size();i++) {d=qchem::NanMax(d, std::abs(a[i]-b[i])); s=qchem::NanMax(s, std::abs(b[i]));}
        return d/std::max(s, 1e-300);
    };
    for (const tGPW_IBS<dcmplx>* k : {&k1, &k2})
    {
        const auto heldPd=Faces<dcmplx>(dense).ShareOverlap3C(*k); const PairProjection<dcmplx>& Pd=*heldPd;
        const auto heldPi=Faces<dcmplx>(images).ShareOverlap3C(*k); const PairProjection<dcmplx>& Pi=*heldPi;
        EXPECT_LT(rel(Pi.applyRaw(D), Pd.applyRaw(D)), 1e-13) << "forward";
        EXPECT_LT(rel(Pi.applyRawFactored(L), Pd.applyRawFactored(L)), 1e-13) << "factored forward";
        const chmat_t Hd=Pd.applyRawAdjoint(v), Hi=Pi.applyRawAdjoint(v);
        double d=0, s=0;
        for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) {d=qchem::NanMax(d, std::abs(Hi(i,j)-Hd(i,j))); s=qchem::NanMax(s, std::abs(Hd(i,j)));}
        EXPECT_LT(d/s, 1e-13) << "adjoint";
    }
    {
        const PointFitTables<double>& fd=dense;
        const PointFitTables<double>& fi=images;
        const auto heldPd=fd.ShareOverlap3C(kr); const PairProjection<double>& Pd=*heldPd;
        const auto heldPi=fi.ShareOverlap3C(kr); const PairProjection<double>& Pi=*heldPi;
        hmat_t<double> Dr(n); mat_t<double> Lr(n, 3);
        for (size_t i=0;i<n;i++)
        {
            for (size_t j=i;j<n;j++) Dr(i,j)=0.3/(1.0+i+j);
            for (size_t m=0;m<3;m++) Lr(i,m)=std::cos(0.7*i+m);
        }
        EXPECT_LT(rel(Pi.applyRaw(Dr), Pd.applyRaw(Dr)), 1e-13) << "forward, real TRIM block";
        EXPECT_LT(rel(Pi.applyRawFactored(Lr), Pd.applyRawFactored(Lr)), 1e-13) << "factored forward, real TRIM block";
        const hmat_t<double> Hd=Pd.applyRawAdjoint(v), Hi=Pi.applyRawAdjoint(v);
        double d=0, s=0;
        for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) {d=qchem::NanMax(d, std::abs(Hi(i,j)-Hd(i,j))); s=qchem::NanMax(s, std::abs(Hd(i,j)));}
        EXPECT_LT(d/s, 1e-13) << "adjoint, real TRIM block";
    }
}
} // namespace

TEST(SharedPhi, DeltaFitContractionsAgreeOnBothRealizations_Cartesian) {ContractionsAgree(false);}
TEST(SharedPhi, DeltaFitContractionsAgreeOnBothRealizations_Spherical) {ContractionsAgree(true);}

// THE GRADIENT (lane S 2026-12-01, OpenWork §4 "GGA XC-mesh cost" item 3): a GGA's ∂Φ shares the realization of its Φ.
//   3. THE GRADIENT RECORDS ARE THE TABLES: each direction's record phased at a block's k equals that block's point-set gradient
//      (VectorFunction::Gradients, the dense build) BIT FOR BIT, at two general k from ONE set of records, at a TRIM k, and through the
//      spherical view.
//   4. THE GRADIENT CONTRACTIONS AGREE ON BOTH REALIZATIONS: the gradient tensor's forward (∇ρ) and adjoint (the w half of H) on two
//      complex blocks and a real TRIM block, and the response's transition gradient pair (bra at k1, ket at k2), to roundoff.
namespace
{
void GradientRecordIsTheTable(bool spherical)
{
    const UnitCell cell=MnOCell();
    const auto mol=Mol(cell, spherical);
    auto cache=std::make_shared<BasisCache>();
    const tGpwTestBlock<dcmplx> k1(cache, cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ivec3_t(1,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), 0.0);
    const tGpwTestBlock<dcmplx> k2(cache, cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ivec3_t(1,2,3), mol, std::make_shared<qcMesh::RasterGridRegistry>(), 0.0);
    const tGpwTestBlock<double> kr(cache, cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ivec3_t(2,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), 0.0);
    const BlochImageSource& s1=k1;
    const BlochImageSource& s2=k2;
    const BlochImageSource& sr=kr;
    const rvec3vec_t pts=SomePoints(cell);
    const std::array<PointImages,3> im=s1.MakePointGradientImages(pts);   // ONE set of records ...
    const auto g1=k1.Gradients(pts), g2=k2.Gradients(pts);
    const auto gr=kr.Gradients(pts);
    double imMax=0.0;
    for (size_t a=0;a<3;a++)
    {
        ASSERT_EQ(im[a].NumPoints(), pts.size());
        ASSERT_EQ(im[a].NumFunctions(), k1.GetNumFunctions());
        for (size_t i=0;i<g1[a].rows();i++) for (size_t j=0;j<g1[a].columns();j++) imMax=qchem::NanMax(imMax, std::abs(std::imag(g1[a](i,j))));
        EXPECT_EQ(CountDiff(im[a].Bloch(s1.ImagePhases(im[a]), 0, pts.size()), g1[a]), 0u) << "direction " << a << ": the records at k1";
        EXPECT_EQ(CountDiff(im[a].Bloch(s2.ImagePhases(im[a]), 0, pts.size()), g2[a]), 0u) << "direction " << a << ": the SAME records at k2";
        EXPECT_EQ(CountDiff(RealPart(im[a].Bloch(sr.ImagePhases(im[a]), 0, pts.size())), gr[a]), 0u) << "direction " << a << ": at a TRIM k";
    }
    ASSERT_GT(imMax, 1e-3) << "the gate must run on complex VALUES (a non-TRIM k)";
}

void GradientContractionsAgree(bool spherical)
{
    const UnitCell cell=MnOCell();
    const auto mol=Mol(cell, spherical);
    auto cache=std::make_shared<BasisCache>();
    const tGpwTestBlock<dcmplx> k1(cache, cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ivec3_t(1,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), 0.0);
    const tGpwTestBlock<dcmplx> k2(cache, cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ivec3_t(1,2,3), mol, std::make_shared<qcMesh::RasterGridRegistry>(), 0.0);
    const tGpwTestBlock<double> kr(cache, cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ivec3_t(2,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), 0.0);
    const FitQuadrature q=MakeMeshMaker(cell)->Make(qcMesh::MeshParams{.nUniform=14, .cellKind=qcMesh::UnitCellKind::Uniform}, qcMesh::NoSymmetry());
    const auto sym=Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0));
    auto sourceOf=[](const IrrepBasisSet_IDs& b){return dynamic_cast<const BlochImageSource*>(&b);};
    DeltaFit_IBS<dcmplx> dense (std::make_shared<BasisCache>(), q, sym, {}, sourceOf);
    DeltaFit_IBS<dcmplx> images(std::make_shared<BasisCache>(), q, sym, {}, sourceOf);
    const std::vector<const Orbital_1E_IBS<dcmplx>*> cb{&k1, &k2};
    const std::vector<const Orbital_1E_IBS<double>*> rb{&kr};
    ASSERT_EQ(dense.ChoosePhiRealization(cb, rb, [](const PhiFootprint&){return PhiRealization::Dense;}), PhiRealization::Dense);
    ASSERT_EQ(images.ChoosePhiRealization(cb, rb, [](const PhiFootprint&){return PhiRealization::Images;}), PhiRealization::Images);
    const size_t n=k1.GetNumFunctions(), npts=q.size();
    ASSERT_GT(npts, 2*size_t(1024)) << "several row batches: the batched route must cross a batch boundary";
    chmat_t D(n);
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) D(i,j)=dcmplx(0.3/(1.0+i+j), i==j ? 0.0 : 0.05*std::sin(double(i)-2.0*j));
    rvec_t c(3*npts);
    for (size_t a=0;a<3*npts;a++) c[a]=std::sin(0.013*double(a))+0.2;
    auto rel=[](const auto& a, const auto& b)
    {
        double d=0, s=0;
        for (size_t i=0;i<a.size();i++) {d=qchem::NanMax(d, std::abs(a[i]-b[i])); s=qchem::NanMax(s, std::abs(b[i]));}
        return d/std::max(s, 1e-300);
    };
    auto relM=[](const auto& A, const auto& B)
    {
        double d=0, s=0;
        for (size_t i=0;i<A.rows();i++) for (size_t j=0;j<A.columns();j++) {d=qchem::NanMax(d, std::abs(A(i,j)-B(i,j))); s=qchem::NanMax(s, std::abs(B(i,j)));}
        return d/std::max(s, 1e-300);
    };
    for (const tGPW_IBS<dcmplx>* k : {&k1, &k2})
    {
        const auto heldGd=Faces<dcmplx>(dense).ShareGradOverlap3C(*k); const PairProjection<dcmplx>& Gd=*heldGd;
        const auto heldGi=Faces<dcmplx>(images).ShareGradOverlap3C(*k); const PairProjection<dcmplx>& Gi=*heldGi;
        EXPECT_LT(rel(Gi.applyRaw(D), Gd.applyRaw(D)), 1e-13) << "grad rho";
        // THREAD-COUNT IDENTITY (lane S 2026-12-19, OpenWork §4 G9): both realizations fill fixed row batches, each owning its rows.
        for (const PairProjection<dcmplx>* G : {&Gd, &Gi})
        {
            rvec_t g1, g4;
            { const qchem::ScopedWorkerThreads t(1); g1=G->applyRaw(D); }
            { const qchem::ScopedWorkerThreads t(4); g4=G->applyRaw(D); }
            ASSERT_EQ(g1.size(), g4.size());
            for (size_t i=0;i<g1.size();i++) ASSERT_EQ(g1[i], g4[i]) << "grad rho row " << i << (G==&Gd ? " (dense)" : " (images)");
        }
        EXPECT_LT(relM(mat_t<dcmplx>(Gi.applyRawAdjoint(c)), mat_t<dcmplx>(Gd.applyRawAdjoint(c))), 1e-13) << "the gradient half of H";
    }
    {
        const PointFitTables<double>& fd=dense;
        const PointFitTables<double>& fi=images;
        hmat_t<double> Dr(n);
        for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) Dr(i,j)=0.3/(1.0+i+j);
        EXPECT_LT(rel(fi.ShareGradOverlap3C(kr)->applyRaw(Dr), fd.ShareGradOverlap3C(kr)->applyRaw(Dr)), 1e-13) << "grad rho, real TRIM block";
        EXPECT_LT(relM(mat_t<double>(fi.ShareGradOverlap3C(kr)->applyRawAdjoint(c)), mat_t<double>(fd.ShareGradOverlap3C(kr)->applyRawAdjoint(c))), 1e-13)
            << "the gradient half of H, real TRIM block";
    }
    {   // the response's transition gradient pair, bra k1 -> ket k2
        mat_t<dcmplx> dD(n, n);
        for (size_t i=0;i<n;i++) for (size_t j=0;j<n;j++) dD(i,j)=dcmplx(std::cos(0.3*i+0.7*j), std::sin(0.5*i-0.2*j))/double(1+i+j);
        cvec_t W(3*npts);
        for (size_t a=0;a<3*npts;a++) W[a]=dcmplx(std::sin(0.011*double(a)), std::cos(0.007*double(a)));
        EXPECT_LT(rel(images.TransitionGradForward(k1, k2, dD), dense.TransitionGradForward(k1, k2, dD)), 1e-13) << "transition grad forward";
        EXPECT_LT(relM(images.TransitionGradAdjoint(k1, k2, W), dense.TransitionGradAdjoint(k1, k2, W)), 1e-13) << "transition grad adjoint";
    }
}
} // namespace

TEST(SharedPhi, GradientImageRecordsAreTheBlochTablesBitForBit_Cartesian) {GradientRecordIsTheTable(false);}
TEST(SharedPhi, GradientImageRecordsAreTheBlochTablesBitForBit_Spherical) {GradientRecordIsTheTable(true);}
TEST(SharedPhi, DeltaFitGradientContractionsAgreeOnBothRealizations_Cartesian) {GradientContractionsAgree(false);}
TEST(SharedPhi, DeltaFitGradientContractionsAgreeOnBothRealizations_Spherical) {GradientContractionsAgree(true);}

//! Gate 3, THE CHUNK-PHASED DENSE FILL (lane S 2026-12-02; through the lattice k-blocks' IrrepFoldForward face since V-ONE-FOLD (ii); OpenWork "the dense Φ / ∇Φ build re-enumerates every lattice image once per
//! k"): with the run's store, the FIRST dense ask of one block fills EVERY k-block over its lattice basis (two general k and a real TRIM
//! block), each point chunk's images enumerated once and phased per block.  Each deposited table must be that block's own per-k build
//! (its point-set values / gradients, VectorFunction's op) BIT FOR BIT, and one ask must have built all three.  The mesh is big enough
//! for many chunks; the spherical view carries its transform on every chunk's record.
namespace
{
template <class U> PhiTableStore::Key KeyOf(const Orbital_1E_IBS<U>& b)
{
    return PhiTableStore::Key{dynamic_cast<const BlochImageSource&>(b).ImageSource().Serial(), std::to_string(b.GetSymmetry().SequenceIndex())+"|"+b.GetSymmetry().GetLabel(), std::is_same_v<U,double>};
}
void ChunkPhasedFillIsThePerKBuild(bool spherical)
{
    const UnitCell cell=MnOCell();
    const auto mol=Mol(cell, spherical);
    auto cache=std::make_shared<BasisCache>();
    const tGpwTestBlock<dcmplx> k1(cache, cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ivec3_t(1,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), 0.0);
    const tGpwTestBlock<dcmplx> k2(cache, cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ivec3_t(1,2,3), mol, std::make_shared<qcMesh::RasterGridRegistry>(), 0.0);
    const tGpwTestBlock<double> kr(cache, cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ivec3_t(2,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), 0.0);
    const FitQuadrature q=MakeMeshMaker(cell)->Make(qcMesh::MeshParams{.nUniform=14, .cellKind=qcMesh::UnitCellKind::Uniform}, qcMesh::NoSymmetry());
    const auto sym=Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0));
    auto sourceOf=[](const IrrepBasisSet_IDs& b){return dynamic_cast<const BlochImageSource*>(&b);};
    auto store=std::make_shared<PhiTableStore>(q.GetMesh());
    DeltaFit_IBS<dcmplx> fit(std::make_shared<BasisCache>(), q, sym, {}, sourceOf);
    fit.UseStore(store);
    const std::vector<const Orbital_1E_IBS<dcmplx>*> cb{&k1, &k2};
    const std::vector<const Orbital_1E_IBS<double>*> rb{&kr};
    ASSERT_EQ(fit.ChoosePhiRealization(cb, rb, [](const PhiFootprint&){return PhiRealization::Dense;}), PhiRealization::Dense);
    // the factory's fold step (V-ONE-FOLD (ii)): every k-block over the lattice basis folds forward through its IrrepFoldForward face
    fit.UseFolds(cb, [](const Orbital_1E_IBS<dcmplx>& b){return dynamic_cast<const IrrepFoldForward<dcmplx>*>(&b);},
                 rb, [](const Orbital_1E_IBS<double>& b){return dynamic_cast<const IrrepFoldForward<double>*>(&b);});
    const rvec3vec_t& pts=q.GetMesh()->Points();
    ASSERT_GT(pts.size(), 256u*4) << "the gate needs many point chunks";

    (void)Faces<dcmplx>(fit).ShareOverlap3C(k2);                       // ONE dense ask ...
    EXPECT_EQ(store->PhiBuilds(), 3u) << "... fills every k-block over the lattice basis (two complex, one real TRIM)";
    auto none=[](){return std::logic_error("the chunk-phased fill did not deposit this block's table");};
    const auto p1=store->Dense<dcmplx>(KeyOf(k1), k1.GetNumFunctions(), [&]()->mat_t<dcmplx>{throw none();});
    const auto p2=store->Dense<dcmplx>(KeyOf(k2), k2.GetNumFunctions(), [&]()->mat_t<dcmplx>{throw none();});
    const auto pr=store->Dense<double>(KeyOf(kr), kr.GetNumFunctions(), [&]()->mat_t<double>{throw none();});
    const mat_t<dcmplx> d1=k1(pts);
    double imMax=0.0;
    for (size_t i=0;i<d1.rows();i++) for (size_t j=0;j<d1.columns();j++) imMax=qchem::NanMax(imMax, std::abs(std::imag(d1(i,j))));
    ASSERT_GT(imMax, 1e-3) << "the gate must run on complex VALUES (a non-TRIM k)";
    EXPECT_EQ(CountDiff(*p1, d1), 0u) << "k1's chunk-phased table is not its per-k build bit for bit";
    EXPECT_EQ(CountDiff(*p2, mat_t<dcmplx>(k2(pts))), 0u) << "k2's chunk-phased table is not its per-k build bit for bit";
    EXPECT_EQ(CountDiff(*pr, mat_t<double>(kr(pts))), 0u) << "the real TRIM block's chunk-phased table is not its per-k build bit for bit";
    EXPECT_EQ(store->PhiBuilds(), 3u) << "the reads above must not build again";

    const PointFitTables<double>& fr=fit;
    (void)fr.ShareGradOverlap3C(kr);                    // ONE gradient ask, on the real block this time ...
    EXPECT_EQ(store->GradBuilds(), 3u) << "... fills every k-block's three gradient tables";
    using GR=PhiTableStore::GradRows<dcmplx>; using GRr=PhiTableStore::GradRows<double>;
    const auto g1=store->Grad<dcmplx>(KeyOf(k1), k1.GetNumFunctions(), [&]()->GR{throw none();});
    const auto g2=store->Grad<dcmplx>(KeyOf(k2), k2.GetNumFunctions(), [&]()->GR{throw none();});
    const auto gr=store->Grad<double>(KeyOf(kr), kr.GetNumFunctions(), [&]()->GRr{throw none();});
    const auto e1=k1.Gradients(pts), e2=k2.Gradients(pts);
    const auto er=kr.Gradients(pts);
    for (size_t a=0;a<3;a++)
    {
        EXPECT_EQ(CountDiff((*g1)[a], e1[a]), 0u) << "k1's chunk-phased gradient " << a << " is not its per-k build bit for bit";
        EXPECT_EQ(CountDiff((*g2)[a], e2[a]), 0u) << "k2's chunk-phased gradient " << a << " is not its per-k build bit for bit";
        EXPECT_EQ(CountDiff((*gr)[a], er[a]), 0u) << "the real block's chunk-phased gradient " << a << " is not its per-k build bit for bit";
    }
}
} // namespace

TEST(SharedPhi, ChunkPhasedDenseFillIsThePerKBuildBitForBit_Cartesian) {ChunkPhasedFillIsThePerKBuild(false);}
TEST(SharedPhi, ChunkPhasedDenseFillIsThePerKBuildBitForBit_Spherical) {ChunkPhasedFillIsThePerKBuild(true);}

//! A KEPT STORE IS REUSED, AND THE FOOTPRINT SAYS SO (lane S 2026-12-12, the CoO2 k444 cloud refusal: its re-convergence after the ball rose
//! 2 -> 10.5 kept the quadrature and its store, which held the very 18.48 GB the new fit would use, and the tables policy judged them as
//! NEW).  A second fit over the same blocks on that store sees them as HELD (denseHeldBytes = the bytes stored), so a chooser that admits
//! only new bytes takes them with no room at all, and nothing is built again: the store holds exactly one table set.
TEST(SharedPhi, ASecondFitOnAKeptStoreSeesItsTablesAsHeldAndBuildsNothing)
{
    const UnitCell cell=MnOCell();
    const auto mol=Mol(cell, false);
    auto cache=std::make_shared<BasisCache>();
    const tGpwTestBlock<dcmplx> k1(cache, cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ivec3_t(1,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), 0.0);
    const tGpwTestBlock<double> kr(cache, cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ivec3_t(2,0,0), mol, std::make_shared<qcMesh::RasterGridRegistry>(), 0.0);
    const FitQuadrature q=MakeMeshMaker(cell)->Make(qcMesh::MeshParams{.nUniform=10, .cellKind=qcMesh::UnitCellKind::Uniform}, qcMesh::NoSymmetry());
    const auto sym=Symmetry::BlochFactory(ivec3_t(1,1,1), ivec3_t(0,0,0));
    auto sourceOf=[](const IrrepBasisSet_IDs& b){return dynamic_cast<const BlochImageSource*>(&b);};
    auto store=std::make_shared<PhiTableStore>(q.GetMesh());
    const std::vector<const Orbital_1E_IBS<dcmplx>*> cb{&k1};
    const std::vector<const Orbital_1E_IBS<double>*> rb{&kr};
    auto cfoldOf=[](const Orbital_1E_IBS<dcmplx>& b){return dynamic_cast<const IrrepFoldForward<dcmplx>*>(&b);};
    auto rfoldOf=[](const Orbital_1E_IBS<double>& b){return dynamic_cast<const IrrepFoldForward<double>*>(&b);};
    PhiFootprint first, second;
    {
        DeltaFit_IBS<dcmplx> fit(std::make_shared<BasisCache>(), q, sym, {}, sourceOf);
        fit.UseStore(store);
        ASSERT_EQ(fit.ChoosePhiRealization(cb, rb, [&](const PhiFootprint& f){first=f; return PhiRealization::Dense;}), PhiRealization::Dense);
        fit.UseFolds(cb, cfoldOf, rb, rfoldOf);   // the factory's fold step (V-ONE-FOLD (ii))
        (void)Faces<dcmplx>(fit).ShareOverlap3C(k1);   // builds both blocks' tables into the store
    }
    EXPECT_DOUBLE_EQ(first.denseHeldBytes, 0.0) << "an empty store holds nothing";
    const size_t built=store->PhiBuilds();
    ASSERT_GT(built, 0u);
    DeltaFit_IBS<dcmplx> again(std::make_shared<BasisCache>(), q, sym, {}, sourceOf);
    again.UseStore(store);
    ASSERT_EQ(again.ChoosePhiRealization(cb, rb, [&](const PhiFootprint& f){second=f; return PhiRealization::Dense;}), PhiRealization::Dense);
    again.UseFolds(cb, cfoldOf, rb, rfoldOf);
    EXPECT_DOUBLE_EQ(second.denseHeldBytes, second.denseBytes) << "every dense table this fit needs is already held";
    (void)Faces<dcmplx>(again).ShareOverlap3C(k1);
    EXPECT_EQ(store->PhiBuilds(), built) << "the second fit builds nothing: one table set in the store";
}
