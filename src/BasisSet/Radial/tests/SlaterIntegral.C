// File: UnitTests/SlaterIntegral.C 


#include "gtest/gtest.h"
#include <iostream>
#include <fstream>
#include <iomanip>
#include <map>
#include <memory>
#include <stdexcept>
#include <vector>

import qchem.BasisSet.Radial.Factory;
import qchem.BasisSet.FunctionLabels;   // FunctionLabels_IBS (the radial blocks' labels)
import qchem.BasisSet;
import qchem.BasisSet.IrrepFold;   // the fold face a radial block must NOT carry
import qchem.Structure;
import qchem.Mesh.Quadrature;           // qcMesh quadrature + ScalarField/BasisField
import qchem.VectorFunction;
import qchem.Symmetry.Atom.Spherical;
import qchem.Blaze;
import qchem.Structure.MeshFactory;   // MakeMesh: the geometry's mesh, by overload on its concrete type (V-MESH-FACTORY step 4)
using namespace qchem;

using std::cout;
using std::endl;
using Real_BS  =BasisSet::Real_BS;
using Real_OIBS=BasisSet::Real_OIBS;

namespace
{
struct OneOverR  : ScalarFunction<double>
{
    double  operator()(const rvec3_t& r) const override {double m=norm(r); return m==0.0?0.0:1.0/m;}
    rvec3_t Gradient  (const rvec3_t&)   const override {return rvec3_t(0,0,0);}
};
struct OneOverR2 : ScalarFunction<double>
{
    double  operator()(const rvec3_t& r) const override {double m=norm(r); return m==0.0?0.0:1.0/(m*m);}
    rvec3_t Gradient  (const rvec3_t&)   const override {return rvec3_t(0,0,0);}
};
qcMesh::Mesh AtomMesh(const Structure& st, int nRadial, int mhl_m, double alpha, int angularDegree)
{
    return MakeMesh(dynamic_cast<const Atom&>(st), /* a test may name the concrete geometry */ {.radial=qcMesh::RadialKind::MHL, .nRadial=nRadial, .mhl_m=mhl_m,
                                  .mhl_alpha=alpha, .angular=qcMesh::AngularKind::Lebedev, .angularDegree=angularDegree});
}
} //anon
//----------------------------------------------------------------------------------------------
//
//  Testing class
//
class SlaterRadialIntegralTests : public ::testing::Test
{
public:
    SlaterRadialIntegralTests()
    : Lmax(4    )
    , Z(1)
    , bs(0)
    , cl(new Atom(Z,0.0,Vector3D(0,0,0)))
    {
        bs=BasisSet::Radial::Factory({.type=BasisSet::Radial::Type::Slater, .evenTempered=BasisSet::Radial::EvenTempered{6, 0.1, 10.0}},75);
        itsMesh=AtomMesh(*cl,200,3,2.0, 0);
    }

    int Lmax, Z;
    Real_BS* bs;
    Structure* cl;
    qcMesh::Mesh itsMesh;
};


TEST_F(SlaterRadialIntegralTests, Overlap)
{
    for (auto oi:bs->Iterate<Real_OIBS >())
    {
        rsmat_t S=oi->Overlap().Ref();
        for (auto d:blazem::diagonal(S)) EXPECT_NEAR(d,1.0,1e-15);
        rsmat_t Snum = qcMesh::Overlap(itsMesh,*oi);
        EXPECT_NEAR(blazem::max(blazem::abs(S-Snum)),0.0,1e-8);
    }
}

TEST_F(SlaterRadialIntegralTests, Nuclear)
{
    for (auto oi:bs->Iterate<Real_OIBS >())
    {
        rsmat_t Hn=oi->MakeNuclear(cl);
        rsmat_t Hnnum = -1*qcMesh::MatrixOverlap(itsMesh,*oi,OneOverR());
        EXPECT_NEAR(blazem::max(blazem::abs(Hn-Hnnum)),0.0,1e-7);

    }
}

TEST_F(SlaterRadialIntegralTests, Kinetic)
{
    for (auto oi:bs->Iterate<Real_OIBS >())
    {
        rsmat_t K=oi->Kinetic().Ref();   // the <p^2>=<-nabla^2> block (no 1/2); see BasisSet/Orbital_1E_IBS.C
        //cout << S << endl;
        int l=qchem::Symmetry::Atom::Getl(oi->GetSymmetry());;
        // ...which equals Grad2 (radial) + centrifugal l(l+1)<r^-2>, confirming the no-1/2 convention.
        rsmat_t Knum = qcMesh::KineticGrad2(itsMesh,*oi)
                     + l*(l+1)*qcMesh::MatrixOverlap(itsMesh,*oi,OneOverR2());
        EXPECT_NEAR(blazem::max(blazem::abs(K-Knum)),0.0,1e-10);
        
        // cout << "K=" << K << endl;
        // cout << "Knum=" << Knum << endl;
    }
}



// The typed Spec (OOD-SOLID V-JSON-AT-THE-EDGE): a one-of-N record, so the factory refuses none, two, or a realization its family cannot take,
// and builds the same basis from each family's own realization.
TEST(RadialFactory, ASpecStatesExactlyOneRealizationItsFamilyCanTake)
{
    using namespace BasisSet::Radial;
    const EvenTempered et{6, 0.1, 10.0};
    EXPECT_THROW(Factory(Spec{.type=Type::Slater}, 2), std::invalid_argument)                                       << "none stated";
    EXPECT_THROW(Factory(Spec{.type=Type::Slater, .evenTempered=et, .exponents=ExponentList{{1.0, 2.0}}}, 2), std::invalid_argument) << "two stated";
    EXPECT_THROW(Factory(Spec{.type=Type::Slater, .knots=Knots{10, 0.01, 10.0}}, 2), std::invalid_argument)          << "knots are a B-spline's";
    EXPECT_THROW(Factory(Spec{.type=Type::BSpline6, .evenTempered=et}, 2), std::invalid_argument)                    << "a B-spline takes knots";
    EXPECT_THROW(Factory(Spec{.type=Type::Slater_RKB, .exponentsByL=std::map<int,std::vector<double>>{{0,{1.0}}}}, 2), std::invalid_argument)
        << "per-l lists are the Gaussian NR family's";
    const std::unique_ptr<Real_BS> a(Factory(Spec{.type=Type::Slater, .evenTempered=et}, 2));
    const std::unique_ptr<Real_BS> b(Factory(Spec{.type=Type::Gaussian, .exponentsByL=std::map<int,std::vector<double>>{{0,{0.5, 2.0, 8.0}}}}, 2));
    EXPECT_EQ(a->GetNumFunctions(), 6u) << "He: one s block of the six even-tempered exponents";
    EXPECT_EQ(b->GetNumFunctions(), 3u) << "He: the s list as stated";
}

// D-USAGE-LABELS (option A): every radial block names its functions -- the atom, its l, and its exponent (Slater, Gaussian) or its
// B-spline index -- one label per function, in the block's order.  A family falling through to the B-spline branch would be a defect.
TEST(RadialFactory, EveryRadialBlockNamesItsFunctions)
{
    using namespace BasisSet::Radial;
    for (Type t : {Type::Slater, Type::Gaussian, Type::BSpline6})
    {
        const Spec spec = t==Type::BSpline6 ? Spec{.type=t, .knots=Knots{8, 0.01, 20.0}}
                                            : Spec{.type=t, .exponents=ExponentList{{0.5, 1.5, 4.5, 13.5}, 0}};
        const std::unique_ptr<Real_BS> bs(Factory(spec, size_t(10)));   // Ne: s and p blocks
        size_t blocks=0;
        for (auto* oi : bs->Iterate<Real_OIBS>())
        {
            const auto* f=dynamic_cast<const qchem::BasisSet::FunctionLabels_IBS*>(oi);
            ASSERT_TRUE(f) << int(t) << ": a radial block names its functions";
            const auto labels=f->MakeFunctionLabels();
            ASSERT_EQ(labels.size(), oi->GetNumFunctions());
            const int l=qchem::Symmetry::Atom::Getl(oi->GetSymmetry());
            for (const auto& x : labels)
            {
                EXPECT_EQ(x.l, l);
                ASSERT_EQ(x.centres.size(), 1u);
                if (t==Type::BSpline6) { EXPECT_TRUE(x.exponents.empty()); EXPECT_EQ(x.radial.rfind("B-spline ",0), 0u) << x.radial; }
                else                   { ASSERT_EQ(x.exponents.size(), 1u) << int(t) << ": an exponent per function"; EXPECT_TRUE(x.radial.empty()); }
            }
            ++blocks;
        }
        EXPECT_EQ(blocks, 2u) << "Ne: an s and a p block";
    }
}

// D-POINTSET-CAST (user rulings 2026-12-04, "(a) Evaluatable_IBS", "1a" CentreForward / CentreAdjoint): every orbital block IS a
// CentreAdjoint, and a family that has not implemented it (the radial atom's Slater, Gaussian and B-spline blocks) answers Can false and
// REFUSES with a reason -- the default that replaced the null cross-cast, which no test reached.  The face is data-free, so the reason names
// the missing derivative; the client that holds the block (the XC sampler, the δ fitter) names the block.  A call is never a crash.
TEST(RadialFactory, ARadialBlockRefusesACentreAdjointWithAReason)
{
    using namespace BasisSet::Radial;
    for (Type t : {Type::Slater, Type::Gaussian, Type::BSpline6})
    {
        const Spec spec = t==Type::BSpline6 ? Spec{.type=t, .knots=Knots{8, 0.01, 20.0}}
                                            : Spec{.type=t, .exponents=ExponentList{{0.5, 1.5, 4.5, 13.5}, 0}};
        const std::unique_ptr<Real_BS> bs(Factory(spec, size_t(10)));
        for (auto* oi : bs->Iterate<Real_OIBS>())
        {
            const qchem::BasisSet::CentreAdjoint<double>& face=*oi;
            EXPECT_FALSE(face.CanAdjoint())    << int(t) << " " << oi->Name();
            EXPECT_FALSE(face.CanAdjointGGA()) << int(t) << " " << oi->Name();
            const rvec3vec_t pts{rvec3_t(0.1,0.2,0.3)};
            const rvec_t c(1, 1.0);
            const hmat_t<double> D(oi->GetNumFunctions());
            const auto p=face.Adjoint(pts, c, D, nullptr);
            ASSERT_FALSE(p) << int(t) << ": a block without the derivative answered";
            EXPECT_NE(p.Error().why.find("gives no point-set pullback"), std::string::npos) << p.Error().why;
            EXPECT_FALSE(face.AdjointGGA(pts, c, rvec3vec_t{rvec3_t(0,0,0)}, D, nullptr));
            // ...and it carries NO fold member (D-KFOLDABLE-CAST, 2026-12-04): the irrep fold is a face only what folds implements (a test
            // may cross-cast to show the absence).
            EXPECT_EQ(dynamic_cast<const qchem::BasisSet::IrrepFold*>(oi), nullptr) << int(t) << ": a radial block is not an irrep fold";
        }
    }
}
