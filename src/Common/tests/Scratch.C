// qchem.Testing.Scratch: the per-test scratch directory (CleanCode D-TEST-TMP-LEAK) -- named after its test, unique, removed after it.
#include <gtest/gtest.h>
import std;
import qchem.Testing.Scratch;

namespace {
namespace fs=std::filesystem;

TEST(ScratchDir, ItLivesUnderTheRootIsNamedAfterItsTestAndIsGoneAfterItsScope)
{
    fs::path kept;
    {
        qchem::testsupport::ScratchDir a, b("tag");
        kept=a.Path();
        EXPECT_TRUE(fs::is_directory(a.Path()));
        EXPECT_EQ(a.Path().parent_path(), qchem::testsupport::ScratchRoot());
        EXPECT_NE(a.Path().filename().string().find("ScratchDir.ItLivesUnderTheRoot"), std::string::npos) << a.Path();
        EXPECT_NE(b.Path().filename().string().find(".tag."), std::string::npos) << b.Path();
        EXPECT_NE(a.Path(), b.Path()) << "two in one test never share a directory";
        { std::ofstream(a.File("state.h5")) << "x"; fs::create_directories(a.Path()/"sub"); std::ofstream(a.Path()/"sub"/"y") << "y"; }
        EXPECT_TRUE(fs::exists(a.File("state.h5")));
    }
    EXPECT_FALSE(fs::exists(kept)) << "removed with everything in it when the (passing) test's ScratchDir goes";
}

TEST(ScratchDir, TheSweepRemovesOnlyWhatIsOlderThanItsAge)
{
    qchem::testsupport::ScratchDir live;
    const fs::path stale=qchem::testsupport::ScratchRoot()/"ScratchDir.stale.0.0";
    fs::create_directories(stale);
    fs::last_write_time(stale, fs::file_time_type::clock::now()-std::chrono::hours(48));
    EXPECT_GE(qchem::testsupport::SweepStaleScratch(std::chrono::hours(24)), 1u);
    EXPECT_FALSE(fs::exists(stale)) << "a two-day-old leftover is swept";
    EXPECT_TRUE(fs::exists(live.Path())) << "a live test's directory is not";
}

} //namespace
