// File: src/Math/tests/NUFFT.C  The type-2 NUFFT (qchem.NUFFT) against the direct series it replaces.
#include "gtest/gtest.h"
#include <complex>
#include <cmath>
#include <random>
#include <vector>
#include <utility>
#include <iostream>
import qchem.NUFFT;
import qchem.Types;
import qchem.NanMax;   // a max-error gate must not drop a NaN (CleanCode D-NAN-SWALLOW-GATE)
using namespace qchem;

namespace
{
using Terms=std::vector<std::pair<ivec3_t,dcmplx>>;
// A deterministic random coefficient set on the box [lo, hi] (every k present) and its l1 norm.
Terms RandomTerms(const ivec3_t& lo, const ivec3_t& hi, double& l1)
{
    std::mt19937 gen(12345);
    std::uniform_real_distribution<double> u(-1.0,1.0);
    Terms t; l1=0.0;
    for (int x=lo.x; x<=hi.x; x++) for (int y=lo.y; y<=hi.y; y++) for (int z=lo.z; z<=hi.z; z++)
    {
        const dcmplx c(u(gen),u(gen));
        t.push_back({ivec3_t(x,y,z),c}); l1+=std::abs(c);
    }
    return t;
}
dcmplx Direct(const Terms& t, const rvec3_t& s)
{
    dcmplx f(0.0);
    for (const auto& [k,c] : t) f+=c*std::exp(dcmplx(0.0, 2.0*M_PI*(k.x*s.x+k.y*s.y+k.z*s.z)));
    return f;
}
// The max error over a point set, relative to ||c||_1 (the norm the width rule is stated against).
double MaxRelError(double tol, const ivec3_t& lo, const ivec3_t& hi)
{
    double l1=0.0;
    const Terms t=RandomTerms(lo,hi,l1);
    const NUFFT::Type2 plan(lo,hi,tol);
    const cvec_t g=plan.Grid(t);
    std::mt19937 gen(777);
    std::uniform_real_distribution<double> u(-1.5,2.5);   // points outside [0,1): the series is periodic
    double err=0.0;
    for (int p=0; p<200; p++)
    {
        const rvec3_t s(u(gen),u(gen),u(gen));
        err=qchem::NanMax(err, std::abs(plan.Interpolate(g,s)-Direct(t,s)));
    }
    return err/l1;
}
}

// The width rule delivers its tolerance at every width, on an ASYMMETRIC box (lo != -hi, odd and even extents),
// against ||c||_1 -- the box the grid sizing once got wrong (sized from the extent, not max|k|: 12x short at w 8).
// The table is printed so a record can cite the delivered error per width.
TEST(NUFFT, Type2DeliversItsToleranceAgainstTheDirectSeries)
{
    const ivec3_t lo(-5,-3,-7), hi(4,6,7);
    for (double tol : {1e-3,1e-4,1e-5,1e-6,1e-7,1e-8,1e-9,1e-10,1e-11,1e-12,1e-13})
    {
        const double e=MaxRelError(tol,lo,hi);
        std::cout << "[NUFFT width] tol " << tol << "  w " << NUFFT::Type2::WidthFor(tol) << "  delivered " << e << std::endl;
        EXPECT_LT(e, tol) << "tol " << tol;
    }
}
// A one-term box: the plan reproduces a single plane wave (the deconvolution of the m = 0 image is exact).
TEST(NUFFT, Type2ReproducesOnePlaneWave)
{
    const ivec3_t k(3,-2,5);
    const NUFFT::Type2 plan(k,k,1e-13);
    const cvec_t g=plan.Grid(Terms{{k,dcmplx(0.25,-0.5)}});
    for (const rvec3_t s : {rvec3_t(0.1,0.2,0.3), rvec3_t(-0.77,1.31,0.05), rvec3_t(0.999,0.0,0.5)})
        EXPECT_NEAR(std::abs(plan.Interpolate(g,s)-Direct(Terms{{k,dcmplx(0.25,-0.5)}},s)), 0.0, 1e-13);
}

// THE BOUND IS A BOUND (step 2's rigorous half): at every width the plan's Bound() covers the error delivered against the
// direct series, on the asymmetric box -- and is not uselessly loose (within 10^3 of delivered while the error is above
// the double floor).  The table is printed for the record.
TEST(NUFFT, Type2BoundCoversTheDeliveredError)
{
    const ivec3_t lo(-5,-3,-7), hi(4,6,7);
    double l1=0.0;
    const Terms t=RandomTerms(lo,hi,l1);
    for (int w=4; w<=16; w++)
    {
        const NUFFT::Type2 plan=NUFFT::Type2::OfWidth(lo,hi,w);
        const cvec_t g=plan.Grid(t);
        std::mt19937 gen(777);
        std::uniform_real_distribution<double> u(-1.5,2.5);
        double err=0.0;
        for (int p=0; p<200; p++)
        {
            const rvec3_t s(u(gen),u(gen),u(gen));
            err=qchem::NanMax(err, std::abs(plan.Interpolate(g,s)-Direct(t,s)));
        }
        const double rel=err/l1, B=plan.Bound();
        std::cout << "[NUFFT bound] w " << w << "  bound " << B << "  delivered " << rel << "  ratio " << B/rel << std::endl;
        EXPECT_GE(B, rel) << "w " << w;
        if (rel>1e-14) EXPECT_LT(B, 1e3*rel) << "w " << w << ": the bound is uselessly loose";
    }
}

// AND IT IS SHARP.  The sampler takes its width from Bound(), so a bound that is a little too small gives a wrong density without a word.  The bound is the worst case over all
// series with sum |c| = 1, which is a single plane wave at a corner of the index box; here each corner's error is looked for at 2000 evenly spread points.
TEST(NUFFT, Type2BoundIsReachedByTheWorstPlaneWave)
{
    const ivec3_t lo(-5,-3,-7), hi(4,6,7);
    for (int w=2; w<=7; w++)
    {
        const NUFFT::Type2 plan=NUFFT::Type2::OfWidth(lo,hi,w);
        double worst=0.0;
        for (int x : {lo.x,hi.x}) for (int y : {lo.y,hi.y}) for (int z : {lo.z,hi.z})
        {
            const Terms t{{ivec3_t(x,y,z),dcmplx(1.0)}};
            const cvec_t g=plan.Grid(t);
            for (int p=0; p<2000; p++)                            // steps by irrational numbers: no two points at the same place in a grid cell
            {
                const rvec3_t s(p*0.8191725133961645, p*0.6710436067037893, p*0.5497004779019703);
                worst=qchem::NanMax(worst, std::abs(plan.Interpolate(g,s)-Direct(t,s)));
            }
        }
        std::cout << "[NUFFT bound] w " << w << "  bound " << plan.Bound() << "  worst plane wave " << worst << "  ratio " << plan.Bound()/worst << std::endl;
        EXPECT_GE(plan.Bound()*(1.0+1e-9), worst) << "w " << w;
        EXPECT_LE(plan.Bound(), 1.6*worst) << "w " << w;   // the three axes need not reach their worst together
    }
}

// Two coefficients of one plane wave add.
TEST(NUFFT, Type2AddsARepeatedCoefficient)
{
    const ivec3_t k(1,-2,2);
    const NUFFT::Type2 plan(ivec3_t(-2,-2,-2), ivec3_t(2,2,2), 1e-10);
    const rvec3_t s(0.1,0.2,0.3);
    const dcmplx twice=plan.Interpolate(plan.Grid(Terms{{k,dcmplx(0.25,1.0)},{k,dcmplx(0.5,-0.25)}}), s);
    EXPECT_NEAR(std::abs(twice-Direct(Terms{{k,dcmplx(0.75,0.75)}}, s)), 0.0, 1e-9);
}

// qcMath review M7: what were asserts (dead in Release) are entry throws: a tolerance <= 0 (int(inf) is UB), an empty box, a
// coefficient outside the box (it read past the deconvolution table) and a grid of the wrong size.
TEST(NUFFT, Type2RefusesWhatItCannotComputeAtItsEntry)
{
    const ivec3_t lo(-2,-2,-2), hi(2,2,2);
    EXPECT_THROW(NUFFT::Type2(lo,hi,0.0), std::invalid_argument);
    EXPECT_THROW(NUFFT::Type2(lo,hi,-1e-8), std::invalid_argument);
    EXPECT_THROW(NUFFT::Type2(hi,lo,1e-8), std::invalid_argument);
    const NUFFT::Type2 plan(lo,hi,1e-8);
    for (const ivec3_t k : {ivec3_t(3,0,0),ivec3_t(0,3,0),ivec3_t(0,0,3),ivec3_t(-3,0,0),ivec3_t(0,-3,0),ivec3_t(0,0,-3)})   // one past each face of the box
        EXPECT_THROW(plan.Grid(Terms{{k, dcmplx(1.0)}}), std::invalid_argument) << k.x << " " << k.y << " " << k.z;
    const size_t N=plan.Grid(Terms{}).size();
    for (size_t wrong : {size_t(7),N-1,N+1})
        EXPECT_THROW(plan.Interpolate(cvec_t(wrong, dcmplx(0.0)), rvec3_t(0.1,0.2,0.3)), std::invalid_argument) << wrong;
    EXPECT_THROW(NUFFT::Type2(ivec3_t(0,0,0),ivec3_t(0,0,-1),1e-8), std::invalid_argument) << "hi one below lo: an empty box";
}
