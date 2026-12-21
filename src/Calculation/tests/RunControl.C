// File: Calculation/tests/RunControl.C  The queued run control (qchem.RunControl's QueuedRunControl; lane G 2026-12-12, OpenWork "Run control"
// remainder 1): another thread posts, the SCF's thread drains at an iteration boundary, in posting order, and nothing is lost or repeated.
#include <gtest/gtest.h>
#include <string>
#include <thread>
#include <vector>
import qchem.RunControl;

using namespace qchem;

TEST(QueuedRunControl, ItDrainsWhatAnotherThreadPostedInOrderAndOnce)
{
    QueuedRunControl control;
    EXPECT_TRUE(control.Poll().empty()) << "nothing posted";
    EXPECT_EQ(control.DefaultSavePath(), "") << "no default place until a front end names one";
    control.SetDefaultSavePath("/tmp/run.h5");
    EXPECT_EQ(control.DefaultSavePath(), "/tmp/run.h5");

    constexpr int kPosts=2000;
    std::thread gui([&]{ for (int i=0;i<kPosts;i++) control.Post({.kind=RunCommand::Kind::Checkpoint, .path=std::to_string(i)}); });
    std::vector<RunCommand> got;
    while (got.size()<size_t(kPosts)) for (RunCommand& c : control.Poll()) got.push_back(std::move(c));   // the SCF thread's polls
    gui.join();
    ASSERT_EQ(got.size(), size_t(kPosts)) << "every post arrives once";
    for (int i=0;i<kPosts;i++) EXPECT_EQ(got[i].path, std::to_string(i)) << "in posting order";
    EXPECT_TRUE(control.Poll().empty()) << "a drained queue answers nothing";
}
