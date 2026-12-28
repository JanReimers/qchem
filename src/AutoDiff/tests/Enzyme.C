// File: src/AutoDiff/tests/Enzyme.C  qchem.AutoDiff.Enzyme: each template against a central difference or a derivative by hand.
#include <gtest/gtest.h>
import std.compat;
import qchem.AutoDiff.Enzyme;
using namespace qchem;

// The differentiated functions have external linkage: Enzyme's entry is a template declared and never defined, which an internal type may not instantiate.
namespace enzyme_ut
{
struct Ctx {size_t n; double a;};

double Cube   (double x)           {return x*x*x;}
double Power  (double x, double p) {return std::pow(x,p);}
double DPower (double x, double p) {return AutoDiff::Partial<Power,0>(x,p);}
double Mixed  (double a, double b) {return std::sin(a)*b*b*b+a*a;}
double MixedA (double a, double b) {return AutoDiff::Gradient<Mixed>(a,b)[0];}
double MixedB (double a, double b) {return AutoDiff::Gradient<Mixed>(a,b)[1];}

double Coupled(const double* x, const Ctx* c)
{
    double s=0.0;
    for (size_t i=0; i<c->n; i++) s+=std::exp(-c->a*x[i]*x[i])*x[(i+1)%c->n];
    return s;
}
//! y_i = x_i^2 x_{i+1} + a
void Products(const double* x, double* y, const Ctx* c) {for (size_t i=0; i<c->n; i++) y[i]=x[i]*x[i]*x[(i+1)%c->n]+c->a;}
double Mixed3 (double a, double b, double c) {return a*a*b+std::exp(c)*a*b*b*b;}
double Mixed3B(double a, double b, double c) {return AutoDiff::Gradient<Mixed3>(a,b,c)[1];}
void CoupledGradient(const double* x, double* g, const Ctx* c)
{
    for (size_t i=0; i<c->n; i++) g[i]=0.0;
    AutoDiff::Gradient<Coupled>(AutoDiff::Active{x,g}, *c);
}
//! The value goes through a caller's buffer z of n+1 numbers: z_i = exp(-a x_i) and z_n = z_0 z_1.  The result is n-1 numbers, y_i = z_i z_{i+2}.
void ThroughABuffer(const double* x, double* y, double* z, const Ctx* c)
{
    for (size_t i=0; i<c->n; i++) z[i]=std::exp(-c->a*x[i]);
    z[c->n]=z[0]*z[1];
    for (size_t i=0; i+1<c->n; i++) y[i]=z[i]*z[i+2];
}
//! sum_i x_i u_i w_i, stored in s.
void Triple(const double* x, double* s, const double* u, const double* w, const Ctx* c)
{
    s[0]=0.0;
    for (size_t i=0; i<c->n; i++) s[0]+=c->a*x[i]*u[i]*w[i];
}
}
using namespace enzyme_ut;

namespace
{
constexpr size_t N=4;
using Vec=std::array<double,N>;
const Vec x0{0.3,-0.8,1.1,0.5};
const Ctx ctx{N,0.7};
constexpr double h=1e-5;   // central differences below: h^2 f'''/6 ~ 1e-10 and eps f/h ~ 1e-11, so 1e-8 holds with room
Vec Moved(size_t i, double s) {Vec x=x0; x[i]+=s; return x;}
}

// A function with other arguments than the template hands it is refused by the compiler.
template <auto F> concept HasArrayGradient = requires(AutoDiff::Active<const double> x, Ctx c) {AutoDiff::Gradient<F>(x,c);};
template <auto F> concept HasGradientOfOne    = requires {AutoDiff::Gradient<F>(1.0);};
static_assert( HasArrayGradient<Coupled> &&  HasGradientOfOne<Cube>);
// Enzyme converts nothing, so an int for a double or an array of float is refused too.
template <auto F> concept TakesAnInt = requires {AutoDiff::Gradient<F>(1.0,2);};
template <class T> concept CanBeActive = requires(T* v, double* d) {AutoDiff::Active{v,d};};
static_assert(!TakesAnInt<Power> && !CanBeActive<float> && CanBeActive<double> && CanBeActive<const double>);
static_assert(!HasArrayGradient<Products> && !HasArrayGradient<Cube> && !HasGradientOfOne<Power> && !HasGradientOfOne<Coupled>);
template <auto F, size_t I> concept HasPartial = requires {AutoDiff::Partial<F,I>(1.0,2.0);};
static_assert(HasPartial<Mixed,1> && !HasPartial<Mixed,2> && !HasPartial<Cube,0>);

TEST(EnzymeWrapper, DerivativesOfOneNumber)
{
    EXPECT_NEAR(AutoDiff::Gradient<Cube>(2.0), 12.0, 1e-14);
    EXPECT_NEAR((AutoDiff::Partial<Cube,0>(2.0)), 12.0, 1e-14);
    EXPECT_NEAR((AutoDiff::Partial<Power,0>(2.0,2.5)), 2.5*std::pow(2.0,1.5), 1e-14);
    EXPECT_NEAR((AutoDiff::Partial<DPower,0>(2.0,2.5)), 2.5*1.5*std::pow(2.0,0.5), 1e-14);   // a derivative of a derivative
}

// The function takes a pointer to one base of the context, which does not stand at the context's own address.
TEST(EnzymeWrapper, AContextIsConvertedToWhatTheFunctionTakes)
{
    struct Other {double b=99.0;};
    struct Both : Other, Ctx {};
    Both both; static_cast<Ctx&>(both)=ctx;
    ASSERT_NE(static_cast<const void*>(&both), static_cast<const void*>(static_cast<const Ctx*>(&both)));
    Vec g{}, want{};
    AutoDiff::Gradient<Coupled>(AutoDiff::Active{x0.data(),g.data()}, both);
    AutoDiff::Gradient<Coupled>(AutoDiff::Active{x0.data(),want.data()}, ctx);
    EXPECT_EQ(g, want);
}

TEST(EnzymeWrapper, DerivativesOfTwoNumbers)
{
    const double a=0.6, b=1.7;
    const auto g=AutoDiff::Gradient<Mixed>(a,b);
    EXPECT_NEAR(g[0], std::cos(a)*b*b*b+2*a, 1e-14);
    EXPECT_NEAR(g[1], 3*std::sin(a)*b*b,     1e-14);
    EXPECT_NEAR((AutoDiff::Partial<MixedA,0>(a,b)), -std::sin(a)*b*b*b+2, 1e-13);
    EXPECT_NEAR((AutoDiff::Partial<MixedA,1>(a,b)), 3*std::cos(a)*b*b,    1e-13);
    EXPECT_NEAR((AutoDiff::Partial<MixedB,0>(a,b)), 3*std::cos(a)*b*b,    1e-13);   // the mixed derivative, the other way round
    EXPECT_NEAR((AutoDiff::Partial<MixedB,1>(a,b)), 6*std::sin(a)*b,      1e-13);
}

TEST(EnzymeWrapper, DerivativesOfThreeNumbers)
{
    const double a=0.6, b=1.7, c=-0.4, e=std::exp(c);
    const std::array<double,3> g=AutoDiff::Gradient<Mixed3>(a,b,c);
    EXPECT_NEAR(g[0], 2*a*b+e*b*b*b,  1e-14);
    EXPECT_NEAR(g[1], a*a+3*e*a*b*b,  1e-14);
    EXPECT_NEAR(g[2], e*a*b*b*b,      1e-14);
    EXPECT_NEAR((AutoDiff::Partial<Mixed3B,0>(a,b,c)), 2*a+3*e*b*b, 1e-14);
    EXPECT_NEAR((AutoDiff::Partial<Mixed3B,1>(a,b,c)), 6*e*a*b,     1e-14);
    EXPECT_NEAR((AutoDiff::Partial<Mixed3B,2>(a,b,c)), 3*e*a*b*b,   1e-14);
}

TEST(EnzymeWrapper, TheGradientOfAnArrayIsAdded)
{
    Vec g; g.fill(10.0);
    AutoDiff::Gradient<Coupled>(AutoDiff::Active{x0.data(),g.data()}, ctx);
    for (size_t i=0; i<N; i++)
        EXPECT_NEAR(g[i]-10.0, (Coupled(Moved(i,h).data(),&ctx)-Coupled(Moved(i,-h).data(),&ctx))/(2*h), 1e-8) << "i=" << i;
}

// Two active arrays: the seed on the output is the weight of each y_i, so x's partner receives sum_i w_i dy_i/dx.
TEST(EnzymeWrapper, TheGradientOfWeightedOutputs)
{
    const Vec w{1.0,-2.0,0.5,3.0};
    Vec y{}, seed=w, g{};
    AutoDiff::Gradient<Products>(AutoDiff::Active{x0.data(),g.data()}, AutoDiff::Active{y.data(),seed.data()}, ctx);
    for (size_t i=0; i<N; i++)
    {
        const size_t p=(i+N-1)%N;
        EXPECT_NEAR(g[i], w[i]*2*x0[i]*x0[(i+1)%N]+w[p]*x0[p]*x0[p], 1e-14) << "i=" << i;
    }
}

TEST(EnzymeWrapper, TheGradientOfFourArraysKeepsThemApart)
{
    const Vec u{0.2,1.3,-0.4,0.9}, w{1.5,-0.6,0.8,2.0};
    double s=0.0, seed=1.0;
    Vec gx{}, gu{}, gw{};
    AutoDiff::Gradient<Triple>(AutoDiff::Active{x0.data(),gx.data()}, AutoDiff::Active{&s,&seed}, AutoDiff::Active{u.data(),gu.data()}, AutoDiff::Active{w.data(),gw.data()}, ctx);
    for (size_t i=0; i<N; i++)
    {
        EXPECT_NEAR(gx[i], ctx.a*u[i]*w[i],  1e-15) << "i=" << i;
        EXPECT_NEAR(gu[i], ctx.a*x0[i]*w[i], 1e-15) << "i=" << i;
        EXPECT_NEAR(gw[i], ctx.a*x0[i]*u[i], 1e-15) << "i=" << i;
    }
}

// Forward over reverse: the Hessian times a direction, against the difference of the gradient along it.
TEST(EnzymeWrapper, ADirectionalDerivativeOfAGradientIsTheHessianTimesTheDirection)
{
    const Vec v{0.4,-1.0,0.3,0.8};
    Vec dx=v, g{}, Hv{}, plus{}, minus{}, xp=x0, xm=x0;
    AutoDiff::DirectionalDerivative<CoupledGradient>(AutoDiff::Active{x0.data(),dx.data()}, AutoDiff::Active{g.data(),Hv.data()}, ctx);
    for (size_t i=0; i<N; i++) {xp[i]+=h*v[i]; xm[i]-=h*v[i];}
    CoupledGradient(xp.data(),plus.data(),&ctx);
    CoupledGradient(xm.data(),minus.data(),&ctx);
    for (size_t i=0; i<N; i++) EXPECT_NEAR(Hv[i], (plus[i]-minus[i])/(2*h), 1e-8) << "i=" << i;
}

// The three arrays have three different lengths, so a stride taken from the wrong one shows.
TEST(EnzymeWrapper, ThreeDirectionsInOnePass)
{
    constexpr size_t nx=N, ny=N-1, nz=N+1;
    std::array<double,3*nx> dx{};
    std::array<double,3*ny> dy{};
    std::array<double,3*nz> dz{};
    const std::array<size_t,3> along{0,2,3};                       // the three directions: these coordinates
    for (size_t k=0; k<3; k++) dx[k*nx+along[k]]=1.0;
    std::array<double,ny> y{};
    std::array<double,nz> z{};
    AutoDiff::DirectionalDerivative<ThroughABuffer,3>(AutoDiff::Active{x0.data(),dx.data()}, nx, AutoDiff::Active{y.data(),dy.data()}, ny, AutoDiff::Active{z.data(),dz.data()}, nz, ctx);
    for (size_t k=0; k<3; k++)
    {
        std::array<double,nz> d{};                                 // dz along direction k, by hand
        d[along[k]]=-ctx.a*z[along[k]];
        d[N]=d[0]*z[1]+z[0]*d[1];
        for (size_t i=0; i<nz; i++) EXPECT_NEAR(dz[k*nz+i], d[i], 1e-15) << "direction " << k << " i=" << i;
        for (size_t i=0; i<ny; i++) EXPECT_NEAR(dy[k*ny+i], d[i]*z[i+2]+z[i]*d[i+2], 1e-15) << "direction " << k << " i=" << i;
    }
}
