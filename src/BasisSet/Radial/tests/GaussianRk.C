// File: src/BasisSet/Radial/tests/GaussianRk.C  The radial atom's RkEngine reads the ONE Gaussian R^k kernel (CleanCode D-RK-ONCE).
//
// RkEngine keeps its tables (one per exponent pair, read many times by the HF loops), filled from Math::Rk_GaussianHalves.  This gate
// checks its INDEXING: each Direct / Exchange entry is R^k between the radial pair densities it stands for, through Math::Rk_Gaussian,
// which the kernel's own reference table gates (src/Math/tests/Rk_Gaussian.C).
#include "gtest/gtest.h"
import std.compat;
import qchem.BasisSet.Radial.Evaluators.Gaussian.Internal.Rk;   // RkEngine (a unit test may import an Internal module)
import qchem.Math.Rk_Gaussian;
import qchem.Blaze;
import qchem.Types;   // rvec11_t
using namespace qchem;

namespace
{
rvec11_t Unit(size_t k) { rvec11_t A(0.0); A[k]=1.0; return A; }
// The sums below add at most a handful of R^k, each with the kernel's own error: the tables and Rk_Gaussian run the same recursion, so they
// agree to the last rounding of the two additions.
constexpr double tol=8*std::numeric_limits<double>::epsilon();
}

// Direct: R_k(la la; lc lc) between r^{2la+2} e^{-eab r^2} and r^{2lc+2} e^{-ecd r^2}, k even up to 2 min(la, lc); R_0 alone too.
TEST(GaussianRk, TheDirectEntriesAreTheKernelsRkOfTheirDensities)
{
    const size_t LMax=3;
    const Gaussian::RkEngine rk(0.75, 6.5, LMax);
    for (size_t la=0;la<=LMax;la++) for (size_t lc=0;lc<=LMax;lc++)
    {
        const double R0=Math::Rk_Gaussian(int(2*la+2), 0.75, int(2*lc+2), 6.5, 0);
        EXPECT_NEAR(rk.DirectR0(la,lc)/R0, 1.0, tol) << "la=" << la << " lc=" << lc;
        for (size_t k=0;k<=2*std::min(la,lc);k+=2)
        {
            const double Rk=Math::Rk_Gaussian(int(2*la+2), 0.75, int(2*lc+2), 6.5, int(k));
            EXPECT_NEAR(rk.DirectRk(la,lc,Unit(k))/Rk, 1.0, tol) << "la=" << la << " lc=" << lc << " k=" << k;
        }
    }
}

// Exchange: R_k(la lb; la lb) between r^{la+lb+2} e^{-eab r^2} and r^{la+lb+2} e^{-ecd r^2}, k = |la-lb| .. la+lb in steps of 2.
TEST(GaussianRk, TheExchangeEntriesAreTheKernelsRkOfTheirDensities)
{
    const size_t LMax=3;
    const Gaussian::RkEngine rk(2.25, 0.3, LMax);
    for (size_t la=0;la<=LMax;la++) for (size_t lb=0;lb<=LMax;lb++)
        for (size_t k=size_t(std::abs(int(la)-int(lb)));k<=la+lb;k+=2)
        {
            const int P=int(la+lb+2);
            const double Rk=Math::Rk_Gaussian(P, 2.25, P, 0.3, int(k));
            EXPECT_NEAR(rk.ExchangeRk(la,lb,Unit(k))/Rk, 1.0, tol) << "la=" << la << " lb=" << lb << " k=" << k;
        }
}
