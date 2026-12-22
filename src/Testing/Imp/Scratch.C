// File: Testing/Imp/Scratch.C  The per-test scratch directory (CleanCode D-TEST-TMP-LEAK).
module;
#include "gtest/gtest.h"
#include <unistd.h>   // getpid
module qchem.Testing.Scratch;

namespace qchem::testsupport
{

std::filesystem::path ScratchRoot() {return std::filesystem::temp_directory_path()/"qchem-test-scratch";}

namespace
{
//! The running test's name as a file-name piece: "Suite.Name" (a TEST_P's slashes become '_'), or "noTest" outside a test body.
std::string RunningTestName()
{
    const ::testing::TestInfo* t=::testing::UnitTest::GetInstance()->current_test_info();
    if (!t)
    {
        const ::testing::TestSuite* s=::testing::UnitTest::GetInstance()->current_test_suite();
        return s ? std::string(s->name()) : std::string("noTest");
    }
    std::string n=std::string(t->test_suite_name())+"."+t->name();
    for (char& c : n) if (c=='/') c='_';
    return n;
}
//! Did the running test (or, outside a test body, the running suite) fail?  A failure keeps the scratch directory for inspection.
bool RunningTestFailed()
{
    if (::testing::UnitTest::GetInstance()->current_test_info()) return ::testing::Test::HasFailure();
    const ::testing::TestSuite* s=::testing::UnitTest::GetInstance()->current_test_suite();
    return s && s->Failed();
}
std::filesystem::path MakeUnique(std::string_view tag)
{
    // A process-wide serial: two ScratchDirs in one test (or one per parameter) never share a directory.  An atomic monotonic counter
    // (CLAUDE.md's acceptable mutable static): it only ever increases, carries no state between tests beyond uniqueness, and fetch_add is
    // thread-safe.
    static std::atomic<unsigned long> serial{0};
    std::string leaf=RunningTestName();
    if (!tag.empty()) leaf+="."+std::string(tag);
    leaf+="."+std::to_string(::getpid())+"."+std::to_string(serial.fetch_add(1));
    const std::filesystem::path p=ScratchRoot()/leaf;
    std::filesystem::create_directories(p);   // throws (filesystem_error, naming the path) when the scratch root is not writable
    return p;
}
} //namespace

ScratchDir::ScratchDir() : itsPath(MakeUnique({})) {}
ScratchDir::ScratchDir(std::string_view tag) : itsPath(MakeUnique(tag)) {}

ScratchDir::~ScratchDir()
{
    if (RunningTestFailed())
    {
        std::cout<<"[scratch kept] "<<itsPath.string()<<"  (the test failed: its files are left for inspection)"<<std::endl;
        return;
    }
    std::error_code ec;
    std::filesystem::remove_all(itsPath, ec);   // a destructor never throws; a leftover is the start-up sweep's
}

std::size_t SweepStaleScratch(std::chrono::hours age)
{
    std::error_code ec;
    const std::filesystem::path root=ScratchRoot();
    if (!std::filesystem::is_directory(root, ec)) return 0;
    const auto cutoff=std::filesystem::file_time_type::clock::now()-age;
    std::size_t n=0;
    for (std::filesystem::directory_iterator it(root, ec), end; !ec && it!=end; it.increment(ec))
    {
        std::error_code e2;
        const auto t=it->last_write_time(e2);
        if (e2 || t>cutoff) continue;
        if (std::filesystem::remove_all(it->path(), e2)>0 && !e2) n++;
    }
    return n;
}

} //namespace
