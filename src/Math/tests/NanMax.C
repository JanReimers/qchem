// File: NanMax.C  qchem::NanMax propagates a NaN from either side, which std::max does not (CleanCode D-NAN-SWALLOW-GATE).
#include "gtest/gtest.h"
import qchem.NanMax;
import qchem.FPTrap;   // the NaN input is these tests' SUBJECT, so the trap stands aside for them (below)
import std;

//! Each test feeds NanMax / NanMin a NaN ON PURPOSE and compares against std::max / std::min, whose ordered comparison with a NaN raises
//! FE_INVALID: in a QCHEM_FPTRAP tree (RelChecked) the armed trap aborted the test (nightly RelChecked 2026-12-21, NanMin).  The guard is
//! scoped to the test body; FPTrap's own rule ("never wrap our own code") is about a NaN code MAKES, and here the NaN is the input.

TEST(NanMax, PropagatesANaNFromEitherSideWhereStdMaxDropsIt)
{
    const qchem::FPTrapSuspended nanIsTheSubject("NanMax's tests feed a NaN on purpose: it is their subject");
    const double nan=std::numeric_limits<double>::quiet_NaN();
    EXPECT_EQ(std::max(0.5, nan), 0.5) << "the trap this module exists for: std::max(m, NaN) returns m";
    EXPECT_TRUE(std::isnan(qchem::NanMax(0.5, nan)));
    EXPECT_TRUE(std::isnan(qchem::NanMax(nan, 0.5)));
    EXPECT_TRUE(std::isnan(qchem::NanMax(nan, nan)));
    double diff=0.0;   // the accumulation form every gate uses: one NaN element poisons the whole maximum
    for (double x : {1e-12, nan, 3e-12}) diff=qchem::NanMax(diff, std::abs(x));
    EXPECT_TRUE(std::isnan(diff));
    EXPECT_EQ(qchem::NanMax(1.0, 2.0), 2.0);
    EXPECT_EQ(qchem::NanMax(2.0f, 1.0f), 2.0f);
    EXPECT_EQ(qchem::NanMax(std::size_t(3), std::size_t(7)), std::size_t(7));
}

TEST(NanMax, NanMinPropagatesANaNFromEitherSideWhereStdMinDropsIt)
{
    const qchem::FPTrapSuspended nanIsTheSubject("NanMax's tests feed a NaN on purpose: it is their subject");
    const double nan=std::numeric_limits<double>::quiet_NaN();
    EXPECT_EQ(std::min(0.5, nan), 0.5) << "the mirror trap: a running smallest gap / trial energy drops a NaN";
    EXPECT_TRUE(std::isnan(qchem::NanMin(0.5, nan)));
    EXPECT_TRUE(std::isnan(qchem::NanMin(nan, 0.5)));
    double best=1e300;
    for (double x : {3.0, nan, 1.0}) best=qchem::NanMin(best, x);
    EXPECT_TRUE(std::isnan(best));
    EXPECT_EQ(qchem::NanMin(1.0, 2.0), 1.0);
    EXPECT_EQ(qchem::NanMin(std::size_t(3), std::size_t(7)), std::size_t(3));
}
