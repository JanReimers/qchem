// File: Testing/Scratch.C  A per-test scratch directory for every file a test writes (CleanCode D-TEST-TMP-LEAK, lane H 2026-12-22).
//! \file Testing/Scratch.C
//! \brief A per-test scratch directory for every file a test writes (CleanCode D-TEST-TMP-LEAK, lane H 2026-12-22).
//! \ingroup qcTesting
//
// Tests used to write their HDF5 states, decks and basis files straight into /tmp under PID-suffixed names and never remove them.
// /tmp on the dev box is a 7.5 GB tmpfs (RAM): by 2026-12-22 it held 12,463 such files (3.3 GB) and a short sweep lost 8 save/restart
// tests to "HDF5: cannot create the file".  So a test that writes a file asks for a ScratchDir and writes INSIDE it:
//
//     qchem::testsupport::ScratchDir scratch;                       // <tmp>/qchem-test-scratch/<Suite.Name>.<pid>.<serial>/
//     opts.saveStateTo=scratch.File("si.h5");
//
// The directory is REMOVED when the ScratchDir goes out of scope, unless the running test (or, for a suite-level fixture, its suite) has
// failed: then it is KEPT and its path printed, so the state a failure wrote can be inspected.  The test mains call SweepStaleScratch()
// once at start-up, which removes what crashed or killed runs left behind (anything under the root older than a day).
export module qchem.Testing.Scratch;
import std;

export namespace qchem::testsupport
{

//! The one parent of every test's scratch directory: <temp_directory_path()>/qchem-test-scratch (temp_directory_path honours $TMPDIR).
std::filesystem::path ScratchRoot();

//! \brief An RAII scratch directory for the files one test writes.  Created by the constructor (named after the running gtest test, the
//! process and a serial, so concurrent tests and processes never collide), removed by the destructor unless the test failed (kept and
//! printed).  Not copyable or movable: one owner removes it.
class ScratchDir
{
public:
    ScratchDir();                                 //!< named after the running test
    explicit ScratchDir(std::string_view tag);    //!< ... plus a tag (several directories in one test, a parameter's value)
    ~ScratchDir();
    ScratchDir(const ScratchDir&)=delete;
    ScratchDir& operator=(const ScratchDir&)=delete;

    const std::filesystem::path& Path() const {return itsPath;}
    //! Path()/leaf as a string: the state, deck and basis APIs take a string path.
    std::string File(std::string_view leaf) const {return (itsPath/std::filesystem::path(leaf)).string();}
private:
    std::filesystem::path itsPath;
};

//! Removes every entry of ScratchRoot() last modified longer than \a age ago: what a crashed, killed or timed-out run left behind.  Called by
//! the test mains before any test runs.  Never throws (another process may be removing the same entry).  Returns how many it removed.
std::size_t SweepStaleScratch(std::chrono::hours age=std::chrono::hours(24));

} //namespace
