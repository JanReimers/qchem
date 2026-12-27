// File: src/BasisSet/Radial/tests/SlaterRk.C  The Slater RkEngine's tables against Math::Rk_Slater, entry by entry (its INDEXING; the
// kernel itself is gated by its reference table, src/Math/tests/Rk_Slater.C).
#include "gtest/gtest.h"
import std.compat;
import qchem.BasisSet.Radial.Evaluators.Slater.Internal.Rk;   // RkEngine (a unit test may import an Internal module)
import qchem.Math.Rk_Slater;
import qchem.Blaze;
import qchem.Types;   // rvec11_t
using namespace qchem;

namespace
{
rvec11_t Unit(size_t k) { rvec11_t A(0.0); A[k]=1.0; return A; }
// The sums below add at most a handful of R^k, each with the kernel's own error: the tables and Rk_Slater run the same recursion, so they
// agree to the last rounding of the two additions.
constexpr double tol=8*std::numeric_limits<double>::epsilon();
}

// Direct: R_k(la la; lc lc) between r^{2la+2} e^{-eab r} and r^{2lc+2} e^{-ecd r}, k even up to 2 min(la, lc); R_0 alone too.
TEST(SlaterRk, TheDirectEntriesAreTheKernelsRkOfTheirDensities)
{
    const size_t LMax=3;
    const Slater::RkEngine rk(0.75, 6.5, LMax);
    for (size_t la=0;la<=LMax;la++) for (size_t lc=0;lc<=LMax;lc++)
    {
        const double R0=Math::Rk_Slater(int(2*la+2), 0.75, int(2*lc+2), 6.5, 0);
        EXPECT_NEAR(rk.DirectR0(la,lc)/R0, 1.0, tol) << "la=" << la << " lc=" << lc;
        for (size_t k=0;k<=2*std::min(la,lc);k+=2)
        {
            const double Rk=Math::Rk_Slater(int(2*la+2), 0.75, int(2*lc+2), 6.5, int(k));
            EXPECT_NEAR(rk.DirectRk(la,lc,Unit(k))/Rk, 1.0, tol) << "la=" << la << " lc=" << lc << " k=" << k;
        }
    }
}

// Exchange: R_k(la lb; la lb) between r^{la+lb+2} e^{-eab r} and r^{la+lb+2} e^{-ecd r}, k = |la-lb| .. la+lb in steps of 2.
TEST(SlaterRk, TheExchangeEntriesAreTheKernelsRkOfTheirDensities)
{
    const size_t LMax=3;
    const Slater::RkEngine rk(2.25, 0.3, LMax);
    for (size_t la=0;la<=LMax;la++) for (size_t lb=0;lb<=LMax;lb++)
        for (size_t k=size_t(std::abs(int(la)-int(lb)));k<=la+lb;k+=2)
        {
            const int P=int(la+lb+2);
            const double Rk=Math::Rk_Slater(P, 2.25, P, 0.3, int(k));
            EXPECT_NEAR(rk.ExchangeRk(la,lb,Unit(k))/Rk, 1.0, tol) << "la=" << la << " lb=" << lb << " k=" << k;
        }
}
