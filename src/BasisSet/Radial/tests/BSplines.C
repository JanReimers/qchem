// File: BSplines.C  Test the BSplinebasis package included as a submodule


#include "gtest/gtest.h"
#include <bspline/Core.h>
#include <iostream>
#include <iomanip>
#include <cmath>   // M_PI (came transitively through the json include, retired with the json factory)

import qchem.BasisSet.Radial.Factory;
import qchem.BasisSet.Radial.Evaluators.BSpline.Internal.GLQuadrature;
import qchem.BasisSet.Radial.Evaluators.BSpline.IBS;
import qchem.BasisSet.Radial.Evaluators.Internal.Rk;
import qchem.BasisSet;

import qchem.Structure;
import qchem.Mesh.Quadrature;           // qcMesh quadrature + ScalarField/BasisField
import qchem.VectorFunction;
import qchem.Symmetry.Factory;
import qchem.Symmetry.Atom.Spherical;
import qchem.Blaze;
import qchem.Structure.MeshFactory;   // MakeMesh: the geometry's mesh, by overload on its concrete type (V-MESH-FACTORY step 4)
using namespace qchem;

using std::cout;
using std::endl;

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
using namespace qchem::BasisSet::Radial::Evaluators;
using Real_BS  =BasisSet::Real_BS;
using Real_OIBS=BasisSet::Real_OIBS;

class BSplineTests : public ::testing::Test
{
public:
    static constexpr size_t K=6; //Spline order.
    typedef bspline::Spline<double, K> spline_t;
    typedef Real_OIBS ibs_t;
    BSplineTests() 
        : LMax(4)
        , cl(new Atom(1,0.0,Vector3D(0,0,0)))
    {
        
        itsMesh=AtomMesh(*cl,500,3,2.0, 0);
    }
    void Init(int N, double rmin, double rmax)
    {
        bs=BasisSet::Radial::Factory({.type=BasisSet::Radial::Type::BSpline6, .knots=BasisSet::Radial::Knots{size_t(N), rmin, rmax}},75);
        for (auto io:bs->Iterate<ibs_t>()) itsIBSs.push_back(io);

        std::vector<double> knots=MakeLogKnots(rmin,rmax,K,N);
        splines=bspline::generateBSplines<K>(knots);
        // splines.erase(splines.begin());
    }

    static const spline_t& GetSpline(const BSpline::Evaluator<K>* eval,size_t index)
    {
        return (*eval)[index];
    }

    std::vector<double> MakeLogKnots(double rmin, double rmax, size_t SPLINE_ORDER, size_t numberOfGridPoints);
    template <class S,class B> rsmat_t MakeSMat(const std::vector<S>& splines, const B&);
   
    size_t LMax;
    Real_BS* bs;
    std::vector<const ibs_t*> itsIBSs;
    Structure* cl;
    qcMesh::Mesh itsMesh;
    std::vector<double> knots;
    std::vector<spline_t> splines;
};

std::vector<double> BSplineTests::MakeLogKnots(double rmin, double rmax, size_t k, size_t Ngrid)
{
    assert(Ngrid>1);
    std::vector<double> knots;
    size_t numberOfZeros = 1,L=0;

    if (k + 1 > L)  numberOfZeros = k + 1 - L;

    for (size_t i = 0; i < numberOfZeros; i++) knots.push_back(0.0);

    // logarithmic step
    const double step =  pow(rmax / rmin, 1 / static_cast<double>(Ngrid-1));
    for (size_t i = 0; i < Ngrid-1; i++) 
        knots.push_back(rmin * pow(step, i));
    // knots.push_back(rmax); //Make the last one exact
    for (size_t i = 0; i < numberOfZeros; i++) knots.push_back(rmax);
    return knots;
}
template <class S,class B> rsmat_t BSplineTests::MakeSMat(const std::vector<S>& splines, const B& integrator)
{
    size_t N=splines.size();
    rsmat_t A(N);
    for (auto i:iv_t(0,A.rows()))
        for (auto j:iv_t(i,A.rows()))
            A(i,j)=integrator(splines[i],splines[j]);
    return A;
    
}

TEST_F(BSplineTests, Example1)
{
    static constexpr size_t K = 3;
    using Spline = bspline::Spline<double, K>;
    const std::vector<double> knots{0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0};
    const std::vector<Spline> splines = bspline::generateBSplines<K>(knots);
    EXPECT_EQ(splines.size(),knots.size()-K-1);
    double k0=knots[0], kn=knots[knots.size()-1];
    EXPECT_NEAR(splines[0](k0),0.0,1e-16);
    EXPECT_NEAR(splines[1](k0),0.0,1e-16);
    EXPECT_NEAR(splines[2](k0),0.0,1e-16);
    size_t Slast=splines.size()-1;
    EXPECT_NEAR(splines[Slast-0](kn),0.0,1e-16);
    EXPECT_NEAR(splines[Slast-1](kn),0.0,1e-16);
    EXPECT_NEAR(splines[Slast-2](kn),0.0,1e-16);
}
TEST_F(BSplineTests, Example2)
{
    // Now we put K+1 duplicate knots at each end in order to get B_0(0)=1.0;
    // We need this behaviour for s orbitals.
    static constexpr size_t K = 3;
    using Spline = bspline::Spline<double, K>;
    const std::vector<double> knots{0,0,0,0,  1.0, 2.0, 3.0, 4.0, 5,5,5,5};
    const std::vector<Spline> splines = bspline::generateBSplines<K>(knots);
    EXPECT_EQ(splines.size(),knots.size()-K-1);
    double k0=knots[0], kn=knots[knots.size()-1];
    EXPECT_NEAR(splines[0](k0),1.0,1e-16);
    EXPECT_NEAR(splines[1](k0),0.0,1e-16);
    EXPECT_NEAR(splines[2](k0),0.0,1e-16);
    size_t Slast=splines.size()-1;
    EXPECT_NEAR(splines[Slast-0](kn),1.0,1e-16);
    EXPECT_NEAR(splines[Slast-1](kn),0.0,1e-16);
    EXPECT_NEAR(splines[Slast-2](kn),0.0,1e-16);
}

using namespace bspline::operators;
using namespace bspline::integration;

TEST_F(BSplineTests, Knots)
{
    
    static constexpr size_t K = 3;
    std::vector<double> knots=MakeLogKnots(0.01,2000.0,K,10);
    using Spline = bspline::Spline<double, K>;
    std::vector<Spline> splines=bspline::generateBSplines<K>(knots);
    EXPECT_EQ(splines.size(),knots.size()-K-1);
    double k0=knots[0], kn=knots[knots.size()-1];
    // THE BAR IS "ZERO / ONE TO ROUNDOFF", NOT "WHAT ONE BUILD PRODUCED" (2026-09-04).  These values are
    // EXACTLY 0 and 1 mathematically -- a B-spline is 1 at its own first knot and identically zero outside
    // its support -- so the only question is how many ulps of slop a few sums of products may leave.  The
    // tolerances used to be 2-3e-16, i.e. ~1 ulp, which is not a numerical standard: it was fitted to the
    // rounding one -O3 build happened to give, and `-march=native` (which licenses FMA CONTRACTION -- a*b+c
    // rounds ONCE, not twice) moved splines[1](k0) to -2.95e-16 and tripped it.  A few ulps is the honest
    // bar for this quantity, and it still catches anything that is actually wrong: a genuine support or
    // knot-placement defect is O(1), not O(1e-16).
    constexpr double kUlps=5e-16;                       // ~2 ulps of 1.0
    EXPECT_NEAR(splines[0](k0),1.0,kUlps);
    EXPECT_NEAR(splines[1](k0),0.0,kUlps);
    EXPECT_NEAR(splines[2](k0),0.0,kUlps);
    size_t Slast=splines.size()-1;
    EXPECT_NEAR(splines[Slast-0](kn),1.0,kUlps);
    EXPECT_NEAR(splines[Slast-1](kn),0.0,kUlps);
    EXPECT_NEAR(splines[Slast-2](kn),0.0,kUlps);
    const BilinearForm bilinearForm{IdentityOperator{}};
    rsmat_t S=MakeSMat(splines,bilinearForm);
}

#include <map>
template <class T, size_t K> struct cmpSplines {
    bool operator()(const bspline::Spline<T,K>& a, const bspline::Spline<T,K>& b) const
    {
        return a.getSupport().getStartIndex()<b.getSupport().getStartIndex();
    }
};

TEST_F(BSplineTests, SplineMap)
{
    static constexpr size_t K = 3;
    std::vector<double> knots=MakeLogKnots(0.01,2000.0,K,10);
    using Spline = bspline::Spline<double, K>;
    std::vector<Spline> splines=bspline::generateBSplines<K>(knots);
    std::map<Spline,size_t,cmpSplines<double,K>> smap;
    size_t index=0;
    for (auto& s:splines)
    {
        auto i=smap.find(s);
        if (i==smap.end())
        {
            smap[s]=index;
        }
        index++;
    }
}

TEST_F(BSplineTests,GLQIntegration1)
{
    Init(100,.0001,20);
    GLCache1D cache0(splines[0].getSupport().getGrid(),K+1); //K+1 is the minimum that works for w=x^0
    GLCache1D cache2(splines[0].getSupport().getGrid(),K+2); //K+2 is the minimum that works for w=x^2
    std::function< double (double)> w0 = [](double x){return 1.0;};
    std::function< double (double)> w2 = [](double x){return x*x;};
    
    // cout.precision(3);
    // cout << "Grid = ";
    // auto& grid=splines[0].getSupport().getGrid();
    // for (auto r:grid) cout << r << ",";
    // cout << endl;
    cout << "spline 0 =" << splines[0].front() << "," << splines[0].back() << "  B(0)=" << splines[0](0.0) << endl;
    cout << "spline 1 =" << splines[1].front() << "," << splines[1].back() << "  B(0)=" << splines[1](0.0) << endl;
//
//  Test all combos of indefinite integrals.
//    
    size_t nerr0=0,nerr2=0;
    double maxerr0=0.0, maxerr2=0.0;
    for (auto spa:splines)
        for (auto spb:splines)
        {
            if (!spa.getSupport().calcIntersection(spb.getSupport()).containsIntervals()) continue;
            double Sab2=BilinearForm{IdentityOperator{}}(spa,spb);
            // std::function< double (double)> w0ab = [&spa,&spb](double x){return spa(x)*spb(x);};
            double Sab3=cache0.Integrate(w0,spa,spb);
            assert(Sab2!=0.0);
            assert(Sab3!=0.0);
            // EXPECT_NEAR(Sab2/Sab3,1.0,7e-14);
            double err0=fabs(Sab2/Sab3-1.0);
            if (err0>1e-14)
            {
                nerr0++;
                if (err0>maxerr0) maxerr0=err0;
            }

            Sab2=BilinearForm{X<2>{}}(spa,spb);
            // std::function< double (double)> w2ab = [&spa,&spb](double x){return x*x*spa(x)*spb(x);};
            Sab3=cache2.Integrate(w2,spa,spb);
            assert(Sab2!=0.0);
            assert(Sab3!=0.0);
            // EXPECT_NEAR(Sab2/Sab3,1.0,2e-13);
            double err2=fabs(Sab2/Sab3-1.0);
            if (err2>1e-14)
            {
                nerr2++;
                if (err2>maxerr2) maxerr2=err2;
            }
        }
    cout << "weight x^0: " << nerr0 << " error>1e-14, max=" << maxerr0 << endl;
    cout << "weight x^2: " << nerr2 << " error>1e-14, max=" << maxerr2 << endl;
}

TEST_F(BSplineTests,GLQIntegration2)
{
    Init(100,.0001,20);
    GLCache1D cache0(splines[0].getSupport().getGrid(),K+1); //K+1 is the minimum that works for w=x^0
    GLCache1D cache2(splines[0].getSupport().getGrid(),K+2); //K+2 is the minimum that works for w=x^2
    std::function< double (double)> w0 = [](double x){return 1.0;};
    std::function< double (double)> w2 = [](double x){return x*x;};
    
    // cout.precision(3);
    // cout << "Grid = ";
    // auto& grid=splines[0].getSupport().getGrid();
    // for (auto r:grid) cout << r << ",";
    // cout << endl;
    cout << "spline 0 =" << splines[0].front() << "," << splines[0].back() << "  B(0)=" << splines[0](0.0) << endl;
    cout << "spline 1 =" << splines[1].front() << "," << splines[1].back() << "  B(0)=" << splines[1](0.0) << endl;
    double rmin=0.5,rmax=5.0;
    for (auto spa:splines)
        for (auto spb:splines)
        {
            // std::function< double (double)> wab0 = [&spa,&spb](double x){return spa(x)*spb(x);};
            double Sdef=cache0.Integrate(w0,spa,spb,rmin,rmax);
            double Sind=cache0.Integrate(w0,spa,spb);
            EXPECT_LE(Sdef,Sind);
        }
}
TEST_F(BSplineTests, Overlap)
{
    cout << "Overlap ";
    cout.precision(3);
    Init(4+K,.1,40.);
    for (auto ibs:bs->Iterate<Real_OIBS >())
    {
        cout << *ibs << endl;
        rsmat_t S=ibs->Overlap().Ref();
        for (auto d:blazem::diagonal(S)) EXPECT_NEAR(d,1.0,1e-15);
        for (auto i:iv_t(0,S.rows()-K-1)) //Check banded
            for (auto j:iv_t(i+K+1,S.rows())) 
                EXPECT_EQ(S(i,j),0.0);
            
        rsmat_t Snum = qcMesh::Overlap(itsMesh,*ibs);
        EXPECT_NEAR(blazem::max(blazem::abs(S-Snum)),0.0,3e-6);

        // cout << "S=" << S << endl;
        // cout << "Snum=" << Snum << endl;
        // Now try GLQ integration.
        const BSpline::Evaluator<K>* eval=dynamic_cast<const BSpline::Evaluator<K>*>(ibs);
        auto ns=eval->Norm();
        auto grid=GetSpline(eval,0).getSupport().getGrid();
        GLCache1D cache2(grid,K+3);
        std::function< double (double)> w2 = [](double x){return x*x;};
        for (auto ia:iv_t(0,S.rows()))
            for (auto ib:iv_t(ia,S.rows())) 
            {
                double nab=ns[ia]*ns[ib]*4*M_PI;
                auto a=GetSpline(eval,ia),b=GetSpline(eval,ib);
                // std::function< double (double)> w2ab = [&a,&b](double x){return x*x*a(x)*b(x);}; //This is very slow

                double Sab=cache2.Integrate(w2,a,b)*nab;
                EXPECT_NEAR(Sab,S(ia,ib),1e-14);
                Sab=cache2.Integrate(w2,a,b,grid.front(),grid.back())*nab;
                EXPECT_NEAR(Sab,S(ia,ib),1e-14);
                Sab=0.0;
                for (size_t ig=1;ig<grid.size();ig++)
                    Sab+=cache2.Integrate(w2,a,b,grid[ig-1],grid[ig]);
                Sab*=nab;
                EXPECT_NEAR(Sab,S(ia,ib),1e-14);
            }
        
        
    }
     cout << endl;
}
TEST_F(BSplineTests, Nuclear)
{
    cout << "Nuclear ";
    cout.precision(3);
    Init(4+K,.1,40.);
    for (auto ibs:bs->Iterate<const Real_OIBS>())
    {
        cout << ibs->GetSymmetry();
        // const Real_OIBS* ibs1=ibs;
        rsmat_t Ven=ibs->MakeNuclear(cl);
        for (auto i:iv_t(0,Ven.rows()-K-1)) //Check banded
            for (auto j:iv_t(i+K+1,Ven.rows())) EXPECT_EQ(Ven(i,j),0.0);
        
        rsmat_t Vennum = -cl->GetNuclearCharge()*qcMesh::MatrixOverlap(itsMesh,*ibs,OneOverR());
        EXPECT_NEAR(blazem::max(blazem::abs(Ven-Vennum)),0.0,1e-7);

        // cout << "Ven=" << Ven << endl;
        // cout << "Vennum=" << Vennum << endl;
    }
    cout << endl;
}
TEST_F(BSplineTests, Kinetic)
{
    cout << "Kinetic ";
    cout.precision(3);
    Init(4+K,.1,40.);
    for (auto ibs:bs->Iterate<const Real_OIBS>())
    {
        cout << ibs->GetSymmetry();
        rsmat_t T=ibs->Kinetic().Ref();   // the <p^2>=<-nabla^2> block (no 1/2) = Grad2 + l(l+1)<r^-2>; see Orbital_1E_IBS.C
        for (auto i:iv_t(0,T.rows()-K-1)) //Check banded
            for (auto j:iv_t(i+K+1,T.rows())) EXPECT_EQ(T(i,j),0.0);
        
        int l=qchem::Symmetry::Atom::Getl(ibs->GetSymmetry());
        rsmat_t Tnum = qcMesh::KineticGrad2(itsMesh,*ibs);
        rsmat_t Cen  = qcMesh::MatrixOverlap(itsMesh,*ibs,OneOverR2());
        Tnum+=l*(l+1)*Cen;
        EXPECT_NEAR(blazem::max(blazem::abs(T-Tnum)),0.0,3e-5);
        
        // cout << "T=" << T << endl;
        // cout << "Tnum=" << Tnum << endl;
    }
    cout << endl;
}

// TEST_F(BSplineTests,RkSymmetry)
// {
//     using namespace qchem::BasisSet::Radial::Evaluators::BSpline;
//     typedef rvec11_t rvec11_t; 
//     std::vector<Evaluatorevals;
//     for (size_t l=0;l<=3;l++)
//     {
//         sym_t yl(new Yl(l));
//         evals.push_back(new Evaluator<6>(10,.5,4.0,yl));
//     }
//     auto cache4=evals[0]->MakeCache4();
//     size_t ns=evals[0]->size();

//     for (auto& e:evals)
//     {
//         cache4->Register(e);
//     }


//     // for (auto& e:evals)
//     size_t n0=3;
//     for (size_t n=n0;n<ns;n++)
//     for (size_t la=0;la<=3;la++)
//     for (size_t lb=0;lb<=3;lb++)
//     {
//         {
//             auto rk00nn=dynamic_cast<const Rk*>(cache4->Create(n0,n0,n ,n));
//             auto rknn00=dynamic_cast<const Rk*>(cache4->Create(n ,n ,n0,n0));
//             EXPECT_NEAR(rk00nn->DirectR0  (la,lb),rknn00->DirectR0  (la,lb),1e-15);
//             EXPECT_NEAR(rk00nn->DirectR0  (la,lb),rknn00->DirectR0  (lb,la),1e-15);
//         }
//         {
//             auto rk0nn0=dynamic_cast<const Rk*>(cache4->Create(n0,n,n,n0));
//             auto rkn00n=dynamic_cast<const Rk*>(cache4->Create(n,n0,n0,n));
//             EXPECT_NEAR(rk0nn0->DirectR0  (la,lb),rkn00n->DirectR0  (la,lb),1e-15);
//             EXPECT_NEAR(rk0nn0->DirectR0  (la,lb),rkn00n->DirectR0  (lb,la),1e-15);
//         }
//         rvec11_t Ak({1,1,1,1,1,1,1,1,1,1,1});
//         {
//             auto rk00nn=dynamic_cast<const Rk*>(cache4->Create(n0,n0,n,n));
//             auto rknn00=dynamic_cast<const Rk*>(cache4->Create(n,n,n0,n0));
//             EXPECT_NEAR(rk00nn->DirectRk  (la,lb,Ak),rknn00->DirectRk  (la,lb,Ak),1e-15);
//             EXPECT_NEAR(rk00nn->DirectRk  (la,lb,Ak),rknn00->DirectRk  (lb,la,Ak),1e-15);
//         }
//         {
//             auto rk00nn=dynamic_cast<const Rk*>(cache4->Create(n0,n0,n,n));
//             auto rknn00=dynamic_cast<const Rk*>(cache4->Create(n,n,n0,n0));
//             EXPECT_NEAR(rk00nn->ExchangeRk(la,lb,Ak),rknn00->ExchangeRk(la,lb,Ak),1e-15);
//             EXPECT_NEAR(rk00nn->ExchangeRk(la,lb,Ak),rknn00->ExchangeRk(lb,la,Ak),1e-15);
//         }
//     }
// }

TEST_F(BSplineTests,RkSymmetry_l0)
{
    using namespace qchem::BasisSet::Radial::Evaluators::BSpline;
    // typedef rvec11_t rvec11_t; 
    sym_t yl=Symmetry::YFactory(0);
    size_t N=5;
    auto eval=new BSpline::Evaluator<6>(N,.0001,40,yl);
    auto cache4=eval->MakeCache4();
    cache4->Register(eval);
    auto ns=eval->Norm();

    // rvec11_t Ak({1,1,1,1,1,1,1,1,1,1,1});
    // size_t prec=11;
    for (auto ia:iv_t(0,N))
    for (auto ib:iv_t(0,N))
    for (auto ic:iv_t(0,N))
    for (auto id:iv_t(0,N))
    {
        const Rk* Rks[8];
        // These work
        Rks[0]=dynamic_cast<const Rk*>(cache4->Create(ia,ib,ic,id));
        Rks[1]=dynamic_cast<const Rk*>(cache4->Create(ic,ib,ia,id));
        Rks[2]=dynamic_cast<const Rk*>(cache4->Create(ia,id,ic,ib));
        Rks[3]=dynamic_cast<const Rk*>(cache4->Create(ic,id,ia,ib));
        Rks[4]=dynamic_cast<const Rk*>(cache4->Create(ib,ia,id,ic));
        Rks[5]=dynamic_cast<const Rk*>(cache4->Create(id,ia,ib,ic));
        Rks[6]=dynamic_cast<const Rk*>(cache4->Create(ib,ic,id,ia));
        Rks[7]=dynamic_cast<const Rk*>(cache4->Create(id,ic,ib,ia));

        for (auto i:iv_t(1,8))
        {
            double J0=Rks[0]->DirectR0  (0,0);
            double Ji=Rks[i]->DirectR0  (0,0);
            double err=fabs(J0-Ji);
            if (err>1e-16)
                cout << "{" << ia << "," << ib << "," << ic << "," << id << "} i=" << i << "  err=" << err << " J0=" << J0 << " Ji=" << Ji << endl;
            EXPECT_NEAR(Rks[0]->DirectR0  (0,0),Rks[i]->DirectR0  (0,0),1e-16);
        }

    }
    
}








// D-WARNINGS (-Wsign-compare caught it, 2026-12-03): the evaluator drops the last 4-l splines (the s..f boundary fix), in a loop that
// compared an UNSIGNED counter with the int 3-l.  For l > 3 the bound -1 wrapped to SIZE_MAX, so the loop popped an EMPTY vector
// forever (undefined behaviour: a crash or a hang, never a silent number).  Gate: an l = 4 evaluator (the angular 3j table's LMax) keeps every spline
// their knots make (an independent count: knots - K - 1, with K+1-l zero knots at each end), and l = 0..3 still drop 4-l.
TEST_F(BSplineTests, AnLAbove3EvaluatorKeepsEverySplineItsKnotsMake)
{
    using namespace qchem::BasisSet::Radial::Evaluators::BSpline;
    const size_t N=10;
    for (int l=0;l<=4;l++)
    {
        const size_t zeros = K+1>size_t(l) ? K+1-l : 1;                     // EvaluatorCommon::MakeLogKnots' end multiplicity
        const size_t made  = 2*zeros+(N-1)-K-1;                             // B-splines of order K over those knots
        const size_t drop  = l<=3 ? size_t(4-l) : 0;                        // the boundary drop, s..f only
        std::unique_ptr<BSpline::Evaluator<6>> eval(new BSpline::Evaluator<6>(N,.01,20.0,Symmetry::YFactory(l)));
        EXPECT_EQ(eval->size(), made-drop) << "l=" << l;
        const rvec_t ns=eval->Norm();
        for (size_t i=0;i<ns.size();i++) EXPECT_TRUE(std::isfinite(ns[i]) && ns[i]>0.0) << "l=" << l << " i=" << i;
    }
}
