// File: Math/tests/Projections.C  qchem::Projections' MaxAbs norm: the largest |c|, and a NaN element gives NaN in every realization
// (D-NAN-SWALLOW-PROD).  qcMath review finding 3: its three hand-written NaN-safe maxes became qchem::NanMax.
#include "gtest/gtest.h"
import qchem.Projections;
import qchem.Blaze;
import qchem.FPTrap;   // a NaN input is the subject of the second test, so the trap stands aside there
import std;

using namespace qchem;

TEST(Projections, MaxAbsIsTheLargestMagnitudeInEachRealization)
{
    EXPECT_EQ(Projections(rvec_t{0.5,-2.0,1.0}).MaxAbs(), 2.0);
    ΔG_Map g; g[ivec3_t(0,0,0)]=dcmplx(3.0,4.0); g[ivec3_t(1,0,0)]=dcmplx(-1.0,0.0);
    EXPECT_EQ(Projections(g).MaxAbs(), 5.0);
    EXPECT_EQ(MaxAbs(g), 5.0);
    EXPECT_EQ(Projections().MaxAbs(), 0.0) << "the empty record";
}

TEST(Projections, MaxAbsKeepsANaNElement)
{
    const FPTrapSuspended nanIsTheSubject("a NaN element is this test's input");
    const double nan=std::numeric_limits<double>::quiet_NaN();
    EXPECT_TRUE(std::isnan(Projections(rvec_t{1.0,nan,0.5}).MaxAbs()));
    ΔG_Map g; g[ivec3_t(0,0,0)]=dcmplx(1.0,0.0); g[ivec3_t(0,1,0)]=dcmplx(nan,0.0);
    EXPECT_TRUE(std::isnan(Projections(g).MaxAbs()));
}
