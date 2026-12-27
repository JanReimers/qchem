// File: Calculation/tests/SamplerTightening.C  The rho-tilde sampler's audited error over a run: the one tightening, and a failed measurement.
#include <gtest/gtest.h>
import std.compat;
import qchem.SamplerTightening;

using qchem::SamplerTightening;

namespace
{
constexpr double nan_=std::numeric_limits<double>::quiet_NaN();
constexpr double inf_=std::numeric_limits<double>::infinity();

SamplerTightening::SCFRecord RunSCF(SamplerTightening& s, const std::vector<double>& rows)
{
    s.BeginSCF();
    for (size_t i=0;i<rows.size();i++) s.Read(i+1, rows[i]);
    return s.EndSCF();
}
} //anon

TEST(SamplerTightening, AnOverTargetSCFTightensOnceAtTheNextBoundary)
{
    SamplerTightening s;
    const auto r=RunSCF(s, {0.5, 2.0, 4.0, 0.1});
    EXPECT_TRUE(r.IsOverTarget());
    EXPECT_FALSE(r.HasFailedMeasurement());
    EXPECT_EQ(r.worst, 4.0);
    EXPECT_EQ(r.firstOver, 2u);
    EXPECT_FALSE(r.alreadyTightened);
    EXPECT_EQ(s.TauScale(), 1.0) << "nothing changes before a boundary";
    const auto t=s.AtBoundary();
    ASSERT_TRUE(t);
    EXPECT_EQ(t->worst, 4.0);
    EXPECT_EQ(t->scaleOld, 1.0);
    EXPECT_DOUBLE_EQ(t->scaleNew, 1.0/6.0);
    EXPECT_EQ(s.TauScale(), t->scaleNew);
    // once per run: a second over-target SCF is reported and changes nothing
    EXPECT_TRUE(RunSCF(s, {9.0}).alreadyTightened);
    EXPECT_FALSE(s.AtBoundary());
    EXPECT_EQ(s.TauScale(), t->scaleNew);
}

TEST(SamplerTightening, AnSCFUnderTargetChangesNothing)
{
    SamplerTightening s;
    const auto r=RunSCF(s, {0.5, 1.0});   // 1 meets the target
    EXPECT_FALSE(r.IsOverTarget());
    EXPECT_FALSE(r.HasFailedMeasurement());
    EXPECT_EQ(r.firstOver, 0u);
    EXPECT_FALSE(s.AtBoundary());
    EXPECT_EQ(s.TauScale(), 1.0);
}

// A NaN row used to vanish: std::max(worst, NaN) is worst, and NaN > 1 is false.  An infinite one made tau 0, which the sampler reads as unset.
TEST(SamplerTightening, ANonFiniteRowIsAFailedMeasurementAndNeverScalesTau)
{
    for (double bad : {nan_, inf_, -inf_})
    {
        SamplerTightening s;
        const auto r=RunSCF(s, {0.5, bad, 0.25, bad});
        EXPECT_TRUE(r.HasFailedMeasurement()) << bad;
        EXPECT_EQ(r.failed, 2u) << bad;
        EXPECT_EQ(r.firstFailed, 2u) << bad;
        EXPECT_EQ(r.worst, 0.5) << bad << ": the worst is over the finite rows";
        EXPECT_FALSE(r.IsOverTarget()) << bad;
        EXPECT_FALSE(s.AtBoundary()) << bad;
        EXPECT_EQ(s.TauScale(), 1.0) << bad;
        EXPECT_FALSE(RunSCF(s, {0.5}).HasFailedMeasurement()) << "the next SCF starts clean";
    }
}

// The finite rows of the same SCF still count: a failed measurement neither hides an over-target nor sizes the tightening.
TEST(SamplerTightening, AFailedRowDoesNotHideAnOverTargetOne)
{
    for (const std::vector<double>& rows : {std::vector<double>{nan_, 4.0}, std::vector<double>{4.0, nan_}, std::vector<double>{inf_, 4.0}})
    {
        SamplerTightening s;
        const auto r=RunSCF(s, rows);
        EXPECT_TRUE(r.HasFailedMeasurement());
        EXPECT_TRUE(r.IsOverTarget());
        const auto t=s.AtBoundary();
        ASSERT_TRUE(t);
        EXPECT_DOUBLE_EQ(t->scaleNew, 1.0/6.0) << "scaled by the finite worst";
    }
}
