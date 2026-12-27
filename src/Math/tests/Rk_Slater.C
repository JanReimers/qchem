// File: src/Math/tests/Rk_Slater.C  qchem.Math.Rk_Slater against a hard-coded reference table.
//
// SOURCE of the table: the s<r half H = int_0^inf dr r^p e^{-a r} int_0^r ds s^q e^{-b s}, p = nOut-k-1, q = nIn+k, through the closed form of
// the inner integral, q!/b^{q+1} [1 - e^{-b r} sum_{j<=q} (b r)^j/j!], integrated term by term in Python's exact rationals
// (fractions.Fraction; every exponent below is a dyadic number, so the reference is exact until its one rounding to double).  The
// closed form's terms cancel; the kernel's do not, so the two share nothing.  Generator, verbatim:
//     def H(nOut,a,nIn,b,k):
//         p=nOut-k-1; q=nIn+k; a=F(a); b=F(b)
//         return F(f(q))/b**(q+1)*(F(f(p))/a**(p+1)-sum(b**j/f(j)*F(f(p+j))/(a+b)**(p+j+1) for j in range(q+1)))
#include "gtest/gtest.h"
import std.compat;
import qchem.Math.Rk_Slater;
import qchem.Types;   // rvec_t
using namespace qchem;

namespace
{
struct Row { int nOut; double alpha; int nIn; double beta; int k; double H; };
const Row table[]=
{
    { 2, 1.0,     2, 1.0,     0, 6.25000000000000000e-01},
    { 3, 0.5,     2, 3.0,     1, 2.51323853156422916e-01},
    { 6, 2.0,     4, 0.25,    2, 8.17054864643464924e+01},
    { 8, 1.5,     8, 1.5,     4, 3.10234189684273515e+04},
    {14, 0.125,   6, 40.0,    2, 4.21906448646143973e+08},
    {10, 64.0,   10, 0.0625,  6, 1.65001827475436237e-21},
    { 5, 0.75,    3, 6.5,     1, 3.90008555132006982e-02},
    {18, 0.25,   12, 0.25,    8, 8.70756438814659248e+40},
};
}

// D_p is a sum of p positive products, each a chain of at most p+3 roundings, built from D_0..D_{p-1}; D_0 carries q!, a chain of q.
TEST(Rk_Slater, TheHalfMatchesTheExactRationalClosedForm)
{
    for (const Row& r : table)
    {
        const int p=r.nOut-r.k-1, q=r.nIn+r.k;
        const double tol=2.0*((p+4)*(p+4)+q)*std::numeric_limits<double>::epsilon();
        const double H=Math::Rk_SlaterHalf(r.nOut, r.alpha, r.nIn, r.beta, r.k);
        EXPECT_NEAR(H/r.H, 1.0, tol) << "nOut=" << r.nOut << " alpha=" << r.alpha << " nIn=" << r.nIn << " beta=" << r.beta << " k=" << r.k;
    }
}

TEST(Rk_Slater, TheColumnIsEveryOuterPowerOfOneRecursion)
{
    const rvec_t col=Math::Rk_SlaterHalves(0.375, 5.0, 4, 6);
    ASSERT_EQ(col.size(), size_t(7));
    for (int p=0;p<=6;p++) EXPECT_EQ(col[p], Math::Rk_SlaterHalf(p+3, 0.375, 2, 5.0, 2)) << "p=" << p;   // nOut-k-1=p, nIn+k=4
}

// The textbook case: (1s1s|1s1s) with unit exponents is 5/8 Ha.  The density 4 e^{-2r} r^2 has norm 1.
TEST(Rk_Slater, HydrogenicOneSRepulsionIsFiveEighths) {EXPECT_NEAR(16.0*Math::Rk_Slater(2, 2.0, 2, 2.0, 0), 0.625, 1e-15);}

TEST(Rk_Slater, RkIsSymmetricAndADivergentIntegralIsRefused)
{
    EXPECT_EQ(Math::Rk_Slater(6, 0.7, 4, 2.5, 2), Math::Rk_Slater(4, 2.5, 6, 0.7, 2));
    EXPECT_THROW((void)Math::Rk_SlaterHalf(2, 1.0, 2, 1.0, 2), std::invalid_argument) << "nOut-k < 1";
    EXPECT_THROW((void)Math::Rk_SlaterHalves(1.0, 1.0, 1, -1), std::invalid_argument) << "no outer power asked";
    EXPECT_THROW((void)Math::Rk_SlaterHalves(0.0, 1.0, 1, 2), std::invalid_argument) << "a non-positive exponent";
    EXPECT_THROW((void)Math::Rk_SlaterHalves(1.0, 0.0, 1, 2), std::invalid_argument) << "a non-positive exponent";
    EXPECT_THROW((void)Math::Rk_SlaterHalves(1.0, 1.0, -1, 2), std::invalid_argument) << "a negative inner power";
}
