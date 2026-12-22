// File: IntegrationTests/RunControlOS.C  The OS side of run control ITMain and rundeck share (qchem.RunControlOS): the
// control-file grammar, the file channel (take, apply, log), the heartbeat, and the sticky stop.  No SCF: the facade half of the claim is
// UTCalculation's FacadeMatrix cell RunControlStopsAndSaves.  (OpenWork "Run control", user 2026-11-25.)
#include <gtest/gtest.h>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <unistd.h>
import qchem.RunControlOS;
import qchem.Testing.Scratch;   // ScratchDir: every file a test writes (CleanCode D-TEST-TMP-LEAK)

using namespace qchem;
using qchem::ParseControlLine;
using qchem::RunControlOS;
namespace fs=std::filesystem;

TEST(RunControlOS, EveryControlLineParsesOrSaysWhy)
{
    RunCommand c; std::string why;
    ASSERT_TRUE(ParseControlLine("threads 8", c, why)) << why;
    EXPECT_EQ(c.kind, RunCommand::Kind::SetThreads); EXPECT_EQ(c.threads.openmp, 8); EXPECT_EQ(c.threads.blas, 0);
    ASSERT_TRUE(ParseControlLine("  threads 4 blas 2 ", c, why)) << why;
    EXPECT_EQ(c.threads.openmp, 4); EXPECT_EQ(c.threads.blas, 2);
    ASSERT_TRUE(ParseControlLine("save-and-stop", c, why)) << why;
    EXPECT_EQ(c.kind, RunCommand::Kind::SaveAndStop); EXPECT_TRUE(c.path.empty());
    ASSERT_TRUE(ParseControlLine("checkpoint /tmp/x.h5", c, why)) << why;
    EXPECT_EQ(c.kind, RunCommand::Kind::Checkpoint); EXPECT_EQ(c.path, "/tmp/x.h5");
    ASSERT_TRUE(ParseControlLine("stop", c, why)) << why;
    EXPECT_EQ(c.kind, RunCommand::Kind::Stop);
    for (const char* bad : {"threads", "threads 0", "threads 4 openmp 2", "threads 4 blas 0", "halt", "stop now"})
    {
        why.clear();
        EXPECT_FALSE(ParseControlLine(bad, c, why)) << "'" << bad << "' parsed";
        EXPECT_FALSE(why.empty()) << "'" << bad << "' refused without saying why";
    }
}

TEST(RunControlOS, TheControlFileIsTakenAppliedLoggedAndAStopIsSticky)
{
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("runctl");
    fs::remove_all(dir);
    {
        RunControlOS control("test", dir, (dir/"default.h5").string());
        const fs::path progress=dir/(std::to_string(::getpid())+".progress");
        ASSERT_TRUE(fs::exists(progress)) << "no heartbeat at construction";
        EXPECT_TRUE(control.Poll().empty()) << "no file, no signal: nothing";
        { std::ofstream o(control.ControlFile()); o<<"threads 3\n# a comment\nbogus line\ncheckpoint\n"; }
        auto cmds=control.Poll();
        ASSERT_EQ(cmds.size(), 2u) << "threads + checkpoint (the comment skipped, the bad line ignored)";
        EXPECT_EQ(cmds[0].kind, RunCommand::Kind::SetThreads);
        EXPECT_EQ(cmds[1].kind, RunCommand::Kind::Checkpoint);
        EXPECT_FALSE(fs::exists(control.ControlFile())) << "the control file was not taken";
        std::ifstream done(control.ControlFile().string()+".done"); std::stringstream log; log<<done.rdbuf();
        EXPECT_NE(log.str().find("threads 3   # applied"), std::string::npos) << log.str();
        EXPECT_NE(log.str().find("bogus line   # IGNORED"), std::string::npos) << log.str();
        EXPECT_EQ(control.DefaultSavePath(), (dir/"default.h5").string());
        { std::ofstream o(control.ControlFile()); o<<"stop\n"; }
        cmds=control.Poll();
        ASSERT_EQ(cmds.size(), 1u); EXPECT_EQ(cmds[0].kind, RunCommand::Kind::Stop);
        cmds=control.Poll();
        ASSERT_EQ(cmds.size(), 1u) << "a stop is STICKY: every later poll answers stop";
        EXPECT_EQ(cmds[0].kind, RunCommand::Kind::Stop);
        std::ifstream hb(progress); std::stringstream s; s<<hb.rdbuf();
        EXPECT_NE(s.str().find("\"stopped\": true"), std::string::npos) << s.str();
        EXPECT_NE(s.str().find("\"polls\": 4"), std::string::npos) << s.str();
    }
    EXPECT_FALSE(fs::exists(dir/(std::to_string(::getpid())+".progress"))) << "a clean exit leaves its heartbeat behind";
    fs::remove_all(dir);
}

// A COMMAND THAT ARRIVES AFTER THE PROCESS'S LAST BOUNDARY IS LOGGED, NEVER DROPPED (OpenWork §3H, lane A 2026-12-17): a stop queued
// after a run's last poll used to sit in <pid>.control with no `.done` line, the run ending as if it had never been sent.
TEST(RunControlOS, ACommandLeftAtExitIsLoggedAsNotApplied)
{
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const fs::path dir=scratch.Path()/("runctl_late");
    fs::remove_all(dir);
    fs::path controlFile;
    {
        RunControlOS control("test", dir, (dir/"default.h5").string());
        controlFile=control.ControlFile();
        EXPECT_TRUE(control.Poll().empty());
        std::ifstream hb(dir/(std::to_string(::getpid())+".progress")); std::stringstream s; s<<hb.rdbuf();
        EXPECT_NE(s.str().find("\"controlError\": \"\""), std::string::npos) << "the heartbeat says the file channel is healthy\n" << s.str();
        { std::ofstream o(controlFile); o<<"stop\n"; }   // after the last poll: the process ends without another
    }
    EXPECT_FALSE(fs::exists(controlFile)) << "the late command was left in the control file";
    std::ifstream done(controlFile.string()+".done"); std::stringstream log; log<<done.rdbuf();
    EXPECT_NE(log.str().find("stop   # NOT APPLIED"), std::string::npos) << log.str();
    fs::remove_all(dir);
}
