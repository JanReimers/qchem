// qchem.HDF5: the saved-SCF-state carrier (CK-1).  Round trips through a real file, the h5py-facing layout
// facts (C order, the {r,i} complex compound), and the one fallible call (Open on a missing file).
#include <gtest/gtest.h>
#include <complex>
#include <cstdio>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>
import qchem.HDF5;
import qchem.Testing.Scratch;   // ScratchDir: every file a test writes (CleanCode D-TEST-TMP-LEAK)

using namespace qchem;
namespace {


TEST(HDF5, DatasetsAttributesAndGroupsRoundTrip)
{
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("qchem_hdf5_roundtrip.h5");
    const std::vector<double>               r{1.0, -2.5, 3.25, 4.0, 5.5, -6.0};
    const std::vector<std::complex<double>> c{{1,2}, {-3,0.5}, {0,-1}, {7,8}};
    const std::vector<std::int64_t>         i{3, -1, 4, 1, 5};
    {
        H5::File f=H5::File::Create(path);
        f.SetAttr("format", "qchem-test 1");
        f.SetAttr("energy", -7.25);
        f.SetAttr("count",  std::int64_t(42));
        f.SetAttr("energy", -8.5);                             // an attribute is a setting: last write wins
        H5::Group b=f.CreateGroup("blocks");
        H5::Group b0=b.CreateGroup("0");
        b0.Write("D", r, {2,3});                               // C order: row 0 = {1,-2.5,3.25}
        b0.Write("C", c, {2,2});
        b0.Write("idx", i);
        f.Flush();
    }
    auto o=H5::File::Open(path);
    ASSERT_TRUE(o) << o.Error();
    H5::File f=o.TakeValue();
    EXPECT_EQ(f.AttrString("format"), "qchem-test 1");
    EXPECT_DOUBLE_EQ(f.AttrReal("energy"), -8.5);
    EXPECT_EQ(f.AttrInt("count"), 42);
    EXPECT_TRUE (f.HasAttr("count"));
    EXPECT_FALSE(f.HasAttr("nope"));
    ASSERT_TRUE(f.Has("blocks"));
    EXPECT_EQ(f.Children(), (std::vector<std::string>{"blocks"}));
    EXPECT_EQ(f.AttrNames(), (std::vector<std::string>{"count","energy","format"}));   // NAME order
    EXPECT_TRUE (f.AttrIsString("format"));
    EXPECT_FALSE(f.AttrIsString("energy"));
    H5::Group b0=f.OpenGroup("blocks").OpenGroup("0");
    EXPECT_EQ(b0.Shape("D"), (std::vector<size_t>{2,3}));
    EXPECT_EQ(b0.Children(), (std::vector<std::string>{"C","D","idx"}));
    EXPECT_FALSE(b0.IsComplex("D"));
    EXPECT_TRUE (b0.IsComplex("C"));
    EXPECT_EQ(b0.ReadReal("D"), r);
    EXPECT_EQ(b0.ReadComplex("C"), c);
    EXPECT_EQ(b0.ReadInt("idx"), i);
    // A real dataset promotes exactly; a complex one refuses to be read as real (never a silent Re()).
    const auto promoted=b0.ReadComplex("D");
    for (size_t k=0;k<r.size();k++) EXPECT_EQ(promoted[k], std::complex<double>(r[k], 0.0));
    EXPECT_THROW(b0.ReadReal("C"), std::runtime_error);
    EXPECT_THROW(b0.ReadReal("missing"), std::runtime_error);
    EXPECT_THROW(f.OpenGroup("missing"), std::runtime_error);
    std::filesystem::remove(path);
}

// A NaN in a file is refused where it is read, naming the file, the dataset and the element: past here it would run silently through every
// sum.  A number that was never measured is an absent attribute, and an old file's NaN reads the same.
TEST(HDF5, ANaNInAFileIsRefusedByNameAndAnUnmeasuredAttributeIsAbsent)
{
    qchem::testsupport::ScratchDir scratch;
    const std::string path=scratch.File("qchem_hdf5_nan.h5");
    constexpr double nan=std::numeric_limits<double>::quiet_NaN();
    {
        H5::File f=H5::File::Create(path);
        f.Write("D", std::vector<double>{1.0, nan, 3.0}, {3});
        f.Write("C", std::vector<std::complex<double>>{{1.0, nan}}, {1});
        f.SetAttr("old", nan);
        f.SetAttr("measured", 2.5);
    }
    auto o=H5::File::Open(path);
    ASSERT_TRUE(o) << o.Error();
    const H5::File f=o.TakeValue();
    try { (void)f.ReadReal("D"); FAIL() << "a NaN was read"; }
    catch (const std::runtime_error& e)
    {
        const std::string says=e.what();
        for (const std::string& part : {path, std::string("dataset 'D' holds a NaN (element 1 of 3)")})
            EXPECT_NE(says.find(part), std::string::npos) << says;
    }
    EXPECT_THROW((void)f.ReadComplex("D"), std::runtime_error) << "the promoting read goes through the same door";
    EXPECT_THROW((void)f.ReadComplex("C"), std::runtime_error);
    EXPECT_THROW((void)f.AttrReal("old"), std::runtime_error);
    EXPECT_FALSE(f.AttrMeasured("old"));
    EXPECT_FALSE(f.AttrMeasured("never written"));
    EXPECT_EQ(f.AttrMeasured("measured"), 2.5);
}

TEST(HDF5, OpenFailsAsAValueOnAMissingOrForeignFile)
{
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    auto missing=H5::File::Open(scratch.File("qchem_hdf5_does_not_exist.h5"));
    EXPECT_FALSE(missing);
    const std::string txt=scratch.File("qchem_hdf5_not_hdf5.h5");
    { FILE* fp=std::fopen(txt.c_str(), "w"); std::fputs("not an HDF5 file\n", fp); std::fclose(fp); }
    EXPECT_FALSE(H5::File::Open(txt));
    std::filesystem::remove(txt);
}

TEST(HDF5, ShapeMismatchAndDuplicateNamesThrow)
{
    qchem::testsupport::ScratchDir scratch;   // the files this test writes, removed after it (kept on failure)
    const std::string path=scratch.File("qchem_hdf5_errors.h5");
    H5::File f=H5::File::Create(path);
    EXPECT_THROW(f.Write("x", std::vector<double>{1,2,3}, {2,2}), std::runtime_error);
    f.Write("y", std::vector<double>{1,2});
    EXPECT_THROW(f.Write("y", std::vector<double>{1,2}), std::runtime_error);
    f.CreateGroup("g");
    EXPECT_THROW(f.CreateGroup("g"), std::runtime_error);
    std::filesystem::remove(path);
}

} //namespace
