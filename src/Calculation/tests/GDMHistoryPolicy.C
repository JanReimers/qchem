// File: Calculation/tests/GDMHistoryPolicy.C  Policy RestoredGDMHistory (qchem.GDMHistoryPolicy, lane A 2026-12-24): keep or drop a restore's
// saved L-BFGS history, judged against the partition the stage WILL run (the stated one, else the rule's Joint).  The case that earned this
// file (controller review 2026-12-24): a PerBlock saver restored with no partition stated was KEPT, the stage ran Joint, and every PerBlock
// space was refused at the hand-over, so the restore ran L-BFGS cold under rows that said it carried the saved curvature.
#include <gtest/gtest.h>
#include <optional>
#include <string>
#include <nlohmann/json.hpp>
import qchem.GDMHistoryPolicy;
import qchem.Policy;
import qchem.Reporting;

using namespace qchem;

namespace
{
//! A kept-by-default restore: 8 pairs, same geometry, kT 0, a GDM to adopt them, nothing stated, the stage runs the rule's Joint.
policy::GDMHistoryInputs Kept()
{
    policy::GDMHistoryInputs in;
    in.saved=true; in.pairs=8; in.savedModel="L-BFGS(8)"; in.gdm=true; in.runsJoint=true;
    return in;
}
//! Judge \a in inside its own run; answers keep and the RestoredGDMHistory row's "decided".
std::pair<bool,std::string> Judge(const policy::GDMHistoryInputs& in)
{
    report::Begin("GDMHistoryPolicyTest");
    const bool keep=policy::KeepGDMHistory(in);
    const auto rows=policy::Rows(report::CurrentRunReport(), "RestoredGDMHistory");
    report::End();
    return {keep, rows.empty() ? std::string() : rows.back().value("decided", std::string())};
}
bool Has(const std::string& s, const std::string& what) { return s.find(what)!=std::string::npos; }
} // namespace

TEST(GDMHistoryPolicy, APerBlockSaverRestoredWithNothingStatedIsDroppedBecauseTheStageRunsJoint)
{
    policy::GDMHistoryInputs in=Kept();
    in.savedJoint=false;   // learned block by block
    const auto [keep, decided]=Judge(in);
    EXPECT_FALSE(keep) << decided;
    EXPECT_TRUE(Has(decided, "DROP: this stage's partition is not the saving run's")) << decided;
}

TEST(GDMHistoryPolicy, APerBlockSaverRestoredWithPerBlockStatedIsKept)
{
    policy::GDMHistoryInputs in=Kept();
    in.savedJoint=false; in.runsJoint=false; in.partitionStated=true;
    const auto [keep, decided]=Judge(in);
    EXPECT_TRUE(keep) << decided;
    EXPECT_TRUE(Has(decided, "KEEP: 8 pair(s)")) << decided;
}

TEST(GDMHistoryPolicy, AJointSaverRestoredWithPerBlockStatedIsDropped)
{
    policy::GDMHistoryInputs in=Kept();
    in.savedJoint=true; in.runsJoint=false; in.partitionStated=true;
    const auto [keep, decided]=Judge(in);
    EXPECT_FALSE(keep) << decided;
    EXPECT_TRUE(Has(decided, "DROP: this stage's partition")) << decided;
}

TEST(GDMHistoryPolicy, AJointOrSingleBlockSaverRestoredWithNothingStatedIsKept)
{
    for (const std::optional<bool> saved : {std::optional<bool>(true), std::optional<bool>()})
    {
        policy::GDMHistoryInputs in=Kept();
        in.savedJoint=saved;
        const auto [keep, decided]=Judge(in);
        EXPECT_TRUE(keep) << decided;
    }
}

TEST(GDMHistoryPolicy, AStatedPRCGDropsAKeepableHistory)
{
    policy::GDMHistoryInputs in=Kept();
    in.statedPRCG=true;
    const auto [keep, decided]=Judge(in);
    EXPECT_FALSE(keep) << decided;
    EXPECT_TRUE(Has(decided, "stated PR-CG")) << decided;
}
