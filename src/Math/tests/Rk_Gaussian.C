// File: src/Math/tests/Rk_Gaussian.C  qchem.Math.Rk_Gaussian against a hard-coded reference table.
//
// SOURCE of the table: the s<r half H = int_0^inf dr r^{nOut-k-1} e^{-alpha r^2} int_0^r ds s^{nIn+k} e^{-beta s^2} through its closed
// form, 0.25 Gamma(c) alpha^{a-c} beta^{-a} B_x(a,b) with x = beta/(alpha+beta), a = (nIn+k+1)/2, b = (nOut-k)/2, c = a+b and the
// incomplete beta as its finite alternating sum, summed in Python's decimal module at 60 significant digits (the alternation costs at
// most ~1e5 here, so 60 digits are exact to double).  It shares nothing with the kernel's positive-term derivative recursion.
// Generator, verbatim (getcontext().prec=60; PI to 63 digits):
//     def gamma_half(twice):                       # Gamma(twice/2)
//         if twice%2==0: return D(math.factorial(twice//2-1))
//         n=(twice-1)//2; return D(math.factorial(2*n))/(D(4)**n*D(math.factorial(n)))*PI.sqrt()
//     def pw(x,e): return (e*x.ln()).exp()
//     def H(nOut,bout,nIn,bin_,k):
//         bout=D(bout); bin_=D(bin_); b=(nOut-k)//2; a=D(nIn+k+1)/2; c=D(nOut+nIn+1)/2; x=bin_/(bout+bin_); B=D(0)
//         for j in range(b): B+=(-1)**j*math.comb(b-1,j)*pw(x,a+j)/(a+j)
//         return D('0.25')*gamma_half(nOut+nIn+1)*pw(bout,a-c)*pw(bin_,-a)*B
// The same closed form in DOUBLE was the atom-centred set's route until 2026-12-04; its error per row is in the trailing comment:
// 2.6e-12 at b = 11 with x -> 1, the alternation the kernel's recursion does not have.
#include "gtest/gtest.h"
import std.compat;
import qchem.Math.Rk_Gaussian;
import qchem.Types;   // rvec_t
using namespace qchem;

namespace
{
struct Row { int nOut; double alpha; int nIn; double beta; int k; double H; };
const Row table[]=
{
    { 2, 1.0,     2, 1.0,    0, 7.83321335822187714e-02},   // old closed form off by 1.8e-16
    { 4, 0.5,     2, 3.0,    0, 1.64347748902713142e-01},   // old closed form off by 1.7e-16
    { 6, 2.0,     4, 0.25,   2, 4.99777415664564018e-02},   // old closed form off by 0.0e+00
    { 8, 1.5,     8, 1.5,    4, 1.07665787414958969e-01},   // old closed form off by 0.0e+00
    {14, 0.125,   6, 40.0,   2, 5.64983114612841941e+00},   // old closed form off by 2.5e-13
    {22, 0.0625,  4, 64.0,   0, 6.47454294047383750e+14},   // old closed form off by 2.6e-12
    {10, 64.0,   10, 0.0625, 6, 3.58084457877288110e-15},   // old closed form off by 0.0e+00
    {20, 0.25,   12, 0.25,   4, 6.83180367071667200e+16},   // old closed form off by 6.3e-15
};
}

// The kernel's D_n is a sum of n positive products, each a chain of at most n+3 roundings, built from D_0..D_{n-1}: its relative error
// grows no faster than (n+3)^2 eps (b = n+1), which the gate allows with a factor 2.
TEST(Rk_Gaussian, TheHalfMatchesTheHighPrecisionClosedForm)
{
    for (const Row& r : table)
    {
        const int b=(r.nOut-r.k)/2;
        const double tol=2.0*(b+3)*(b+3)*std::numeric_limits<double>::epsilon();
        const double H=Math::Rk_GaussianHalf(r.nOut, r.alpha, r.nIn, r.beta, r.k);
        EXPECT_NEAR(H/r.H, 1.0, tol) << "nOut=" << r.nOut << " alpha=" << r.alpha << " nIn=" << r.nIn << " beta=" << r.beta << " k=" << r.k;
    }
}

// Rk_GaussianHalves hands every outer power at once: element b-1 is the half Rk_GaussianHalf gives for that b (one recursion, the same numbers).
TEST(Rk_Gaussian, TheColumnIsEveryOuterPowerOfOneRecursion)
{
    const double alpha=0.375, beta=5.0;
    const int m=3, bMax=7;
    const rvec_t col=Math::Rk_GaussianHalves(alpha, beta, m, bMax);
    ASSERT_EQ(col.size(), size_t(bMax));
    for (int b=1;b<=bMax;b++) EXPECT_EQ(col[b-1], Math::Rk_GaussianHalf(2*b+2, alpha, 2*m-2, beta, 2)) << "b=" << b;   // nOut-k=2b, nIn+k=2m
}

// R^k is symmetric in its two densities, exactly (the same two halves, added in the other order), and a parity the kernel cannot hold is
// refused by name rather than answered.
TEST(Rk_Gaussian, RkIsSymmetricAndAnImpossibleParityIsRefused)
{
    EXPECT_EQ(Math::Rk_Gaussian(6, 0.7, 4, 2.5, 2), Math::Rk_Gaussian(4, 2.5, 6, 0.7, 2));
    EXPECT_THROW((void)Math::Rk_GaussianHalf(5, 1.0, 2, 1.0, 0), std::invalid_argument) << "nOut-k odd";
    EXPECT_THROW((void)Math::Rk_GaussianHalf(2, 1.0, 2, 1.0, 2), std::invalid_argument) << "nOut-k < 2";
    EXPECT_THROW((void)Math::Rk_GaussianHalves(1.0, 1.0, 1, 0), std::invalid_argument) << "no outer power asked";
    EXPECT_THROW((void)Math::Rk_GaussianHalves(0.0, 1.0, 1, 2), std::invalid_argument) << "a non-positive exponent";
    EXPECT_THROW((void)Math::Rk_GaussianHalves(1.0, 0.0, 1, 2), std::invalid_argument) << "a non-positive exponent";
}
