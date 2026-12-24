// File: BasisSet/Lattice/tests/ImageTailUT.C  The image-tail screen (lane S 2026-12-14; user 2026-12-13: "I agree that image cutoff should
// be derived from ε. Again this keeps things 'balanced'").
//
// THREE GATES:
//   1. THE BOUND COVERS THE DROPPED IMAGES: for a radial envelope on an oblique lattice, the images beyond a reach, summed by brute force
//      at points all over (and outside) the cell, never exceed PG_Cart_MnD::ImageTailBound; ImageTailReach is the SMALLEST grid reach
//      meeting tau.
//   2. A BOUND BASIS MEETS ITS TAU, every k: the Bloch tables of a basis screened at tau differ from a tightly screened one's by at most
//      tau per entry, at a non-TRIM k (complex values) and at Gamma (all phases equal: the worst case the bound is written for).
//   3. THE REALIZATIONS STAY ONE: under the bound screen the image record is still the dense table bit for bit, and it is smaller than
//      the pointwise floor's record at a loose tau.
#include "gtest/gtest.h"
#include <cmath>
#include <complex>
#include <memory>
#include <vector>
#include <algorithm>

import qchem.BasisSet.Gaussian.Lattice.GPW_IBS;            // tGPW_IBS<T>
import qchem.Tests.GPW_TestBlock;   // a bare GPW block WITH the ladder its fits come from (S4c step 3: a block holds none)
using qchem::tests::gpw::GpwTestBlock;
using qchem::tests::gpw::tGpwTestBlock;
import qchem.BasisSet.Gaussian.Point.Factory;              // the molecular Gaussian basis over the cell's atoms
import qchem.BasisSet.Gaussian.Lattice.LatticeSum1E;       // ToleranceBinding
import qchem.BasisSet.Gaussian.Evaluators.PG_Cart_MnD.PGData;   // ImageTailBound / ImageTailReach
import qchem.BasisSet;
import qchem.LatticePoints;
import qchem.UnitCell;
import qchem.Types;
import qchem.Blaze;
import qchem.Structure.MeshFactory;
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)

using namespace qchem;
using namespace qchem::BasisSet;
using namespace qchem::BasisSet::Gaussian;
namespace PGM=qchem::BasisSet::Gaussian::Evaluators::PG_Cart_MnD;

namespace
{
UnitCell MnOCell()   // rocksalt MnO, FCC primitive: oblique, two species
{
    UnitCell c(Matrix3D<double>(0.0,4.20,4.20, 4.20,0.0,4.20, 4.20,4.20,0.0));
    c.AddAtom(25, {0.0,0.0,0.0});
    c.AddAtom( 8, {0.5,0.5,0.5});
    return c;
}
double CentredCircumradius(const CellGeometry& A)
{
    const rvec3_t ctr=A.ToCartesian(rvec3_t(0.5,0.5,0.5));
    double d=0.0;
    for (int x=0;x<=1;x++) for (int y=0;y<=1;y++) for (int z=0;z<=1;z++) d=std::max(d, norm(A.ToCartesian(rvec3_t(x,y,z))-ctr));
    return d;
}
std::vector<rvec3_t> Lattice(const CellGeometry& A, double R)
{
    std::vector<rvec3_t> out;
    for (const ivec3_t& o : LatticePointsInSphere(A, R)) out.push_back(A.ToCartesian(rvec3_t(o.x,o.y,o.z)));
    return out;
}
rvec3vec_t SomePoints(const UnitCell& cell)
{
    blazem::VecBuilder<rvec3_t> b;
    for (int a=0;a<5;a++) for (int c=0;c<4;c++) for (int d=0;d<3;d++)
        push_back(b, cell.ToCartesian(rvec3_t(0.13+0.21*a, 0.07+0.29*c, -0.31+0.37*d)));   // some outside the home cell
    return b.take();
}
std::shared_ptr<const Real_BS> Screened(const UnitCell& cell, double tau)
{
    std::unique_ptr<Real_BS> b(Factory(BasisSetData::VALENCE_LOWQ_VA, &cell, Engine::MnD, Angular::Cartesian));
    auto* bind=dynamic_cast<ToleranceBinding*>(b.get());
    if (!bind) throw std::logic_error("ImageTailUT: the MnD basis cannot bind");
    bind->BindImageScreen(cell, tau);
    return std::shared_ptr<const Real_BS>(std::move(b));
}
} // namespace

TEST(ImageTail, TheBoundCoversTheDroppedImagesAndTheReachIsTheSmallest)
{
    const UnitCell cell=MnOCell();
    const double delta=CentredCircumradius(cell), h=0.05, alpha=0.30;
    // a p-like envelope t e^{-alpha t^2}: it RISES before it falls, so the table is its running maximum from the right
    std::vector<double> b(size_t(std::sqrt(110.0/alpha)/h)+1);
    for (size_t k=0;k<b.size();k++) {const double t=k*h; b[k]=t*std::exp(-alpha*t*t);}
    for (size_t k=b.size()-1;k-->0;) b[k]=std::max(b[k],b[k+1]);
    std::vector<double> norms;
    for (const rvec3_t& R : Lattice(cell, b.size()*h+delta)) norms.push_back(norm(R));
    std::sort(norms.begin(), norms.end());
    const std::vector<rvec3_t> Rs=Lattice(cell, b.size()*h+3.0*delta);   // the brute force sums past where the bound looks
    auto f=[&](double t){return t*std::exp(-alpha*t*t);};
    const std::vector<rvec3_t> pts=[&]{std::vector<rvec3_t> p; for (const rvec3_t& q : SomePoints(cell)) p.push_back(q); return p;}();
    for (double rho : {0.0, 2.0, 4.5, 7.0, 9.3})
    {
        const double T=PGM::ImageTailBound(b, h, norms, delta, rho);
        double worst=0.0;
        for (const rvec3_t& r : pts)
        {
            double s=0.0;
            for (const rvec3_t& R : Rs) {const double d=norm(r-R); if (d>rho) s+=f(d);}
            worst=std::max(worst, s);
        }
        EXPECT_LE(worst, T) << "rho " << rho << ": the dropped images sum to " << worst << ", over the bound " << T;
        EXPECT_GT(worst, 1e-6*T) << "rho " << rho << ": the bound is not even in the right decade (" << T << " vs " << worst << ")";
    }
    for (double tau : {1e-3, 1e-6, 1e-10})
    {
        const double reach=PGM::ImageTailReach(b, h, norms, delta, tau);
        EXPECT_LE(PGM::ImageTailBound(b, h, norms, delta, reach), tau);
        if (reach>0.0) EXPECT_GT(PGM::ImageTailBound(b, h, norms, delta, reach-h), tau) << "tau " << tau << ": a smaller reach meets it";
    }
}

TEST(ImageTail, ABoundBasisMeetsItsTauAtEveryK)
{
    const UnitCell cell=MnOCell();
    const double tau=1e-5;
    const auto loose=Screened(cell, tau), tight=Screened(cell, 1e-14);
    const rvec3vec_t pts=SomePoints(cell);
    auto gate=[&]<class T>(const ivec3_t& m, const char* what)
    {
        const tGPW_IBS<T> a(std::make_shared<BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(4,4,4), m, loose, std::make_shared<qcMesh::RasterGridRegistry>());
        const tGPW_IBS<T> b(std::make_shared<BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(4,4,4), m, tight, std::make_shared<qcMesh::RasterGridRegistry>());
        const mat_t<T> pa=a(pts), pb=b(pts);
        double worst=0.0, biggest=0.0;
        for (size_t i=0;i<pa.rows();i++) for (size_t j=0;j<pa.columns();j++)
        {
            worst=qchem::NanMax(worst, std::abs(pa(i,j)-pb(i,j)));
            biggest=qchem::NanMax(biggest, std::abs(pb(i,j)));
        }
        EXPECT_LE(worst, tau+1e-14) << what << ": an entry moved " << worst << " under tau " << tau;
        EXPECT_GT(worst, 0.0) << what << ": the loose screen dropped nothing, so the gate would not see a broken bound";
        EXPECT_GT(biggest, 1e3*tau) << what << ": the tables must be large against tau for the gate to mean anything";
    };
    gate.template operator()<dcmplx>(ivec3_t(1,2,3), "a general k (complex values)");
    gate.template operator()<double>(ivec3_t(0,0,0), "Gamma (all phases equal: the bound's worst case)");
}

TEST(ImageTail, TheImageRecordIsStillTheTableAndShrinksAtALooseTau)
{
    const UnitCell cell=MnOCell();
    const auto loose=Screened(cell, 1e-4), floor=Screened(cell, 0.0);   // 0 = the pointwise 1e-10 floor
    const rvec3vec_t pts=SomePoints(cell);
    const tGpwTestBlock<dcmplx> a(std::make_shared<BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ivec3_t(1,2,3), loose, std::make_shared<qcMesh::RasterGridRegistry>());
    const tGpwTestBlock<dcmplx> f(std::make_shared<BasisCache>(), cell, MakeMeshMaker(cell), ivec3_t(4,4,4), ivec3_t(1,2,3), floor, std::make_shared<qcMesh::RasterGridRegistry>());
    const BlochImageSource& sa=a;
    const BlochImageSource& sf=f;
    const PointImages ia=sa.MakePointImages(pts), iff=sf.MakePointImages(pts);
    const mat_t<dcmplx> ba=ia.Bloch(sa.ImagePhases(ia), 0, pts.size()), da=a(pts);
    size_t nd=0;
    for (size_t i=0;i<da.rows();i++) for (size_t j=0;j<da.columns();j++) if (!(ba(i,j)==da(i,j))) nd++;
    EXPECT_EQ(nd, 0u) << "under the bound screen the image record is not the dense table bit for bit";
    EXPECT_LT(ia.NumNonzero(), iff.NumNonzero()) << "at tau 1e-4 the record should be smaller than the pointwise floor's";
}
