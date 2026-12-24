// File: SCFAccelerator/tests/HandOff.C  The hand-off line goes to the run's ONE console (ReportingSplitDesign R5).
//
// The user (2026-12-23), on "one sink": "at some point GUI app will be adding a console log window.  That new sink will have to be Liskov
// substitutatble for std::cout."  So a sink built the way a GUI builds one (its own streambuf behind an ostream) must receive, byte for
// byte, what std::cout receives, and receive it a whole line at a time.
#include <gtest/gtest.h>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
import qchem.HandOff;
import qchem.Reporting;

namespace
{
//! A log window's streambuf: no buffer of its own, so every character arrives through xsputn / overflow; each flush (sync) delivers
//! what came since the previous one, as a log window shows it.
struct LogWindowBuf : std::streambuf
{
    std::string pending, all;
    std::vector<std::string> delivered;
    int overflow(int c) override { if (c!=traits_type::eof()) pending+=char(c); return traits_type::not_eof(c); }
    std::streamsize xsputn(const char* p, std::streamsize n) override { pending.append(p, std::size_t(n)); return n; }
    int sync() override { if (!pending.empty()) { delivered.push_back(pending); all+=pending; pending.clear(); } return 0; }
};
}

TEST(HandOff, ALogWindowSinkReceivesWhatStdoutWouldWholeLinesAtATime)
{
    const qchem::HandOffRequest h{"DIIS", "GDM", "dE/E < 1e-6"};
    // what std::cout receives (the DEFAULT console)
    qchem::report::ClearConsole();
    std::ostringstream onStdout;
    std::streambuf* old=std::cout.rdbuf(onStdout.rdbuf());
    qchem::PrintHandOff(7, h, " [note]");
    qchem::PrintHandOff(0, h);
    std::cout.rdbuf(old);
    // what a log window receives when it is attached
    LogWindowBuf buf;
    std::ostream window(&buf);
    {
        const qchem::report::ConsoleScope scope(window);
        qchem::PrintHandOff(7, h, " [note]");
        qchem::PrintHandOff(0, h);
    }
    EXPECT_EQ(onStdout.str(), "[handoff] iteration 7: DIIS -> GDM (dE/E < 1e-6) [note]\n[handoff] iteration 0: DIIS -> GDM (dE/E < 1e-6)\n");
    EXPECT_EQ(buf.all, onStdout.str()) << "byte for byte what std::cout received";
    ASSERT_EQ(buf.delivered.size(), 2u) << "one flush per line";
    for (const auto& d : buf.delivered) EXPECT_EQ(d.find('\n'), d.size()-1) << "each flush delivers exactly one whole line: " << d;
}
