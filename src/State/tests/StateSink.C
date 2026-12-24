// File: State/tests/StateSink.C  The StateSink / StateSource faces through both drivers (doc/StateSinkDesign.md step 1).
//
// The claims: one saver, written against the abstract face, gives the SAME tree through the HDF5 driver and the memory driver (the
// user's OCP case: a new format is a new driver, nothing else); a matrix reaches the file in C order whatever Blaze's storage order; a
// real read never narrows a complex dataset and a complex read promotes a real one; a name written twice is refused.
#include <gtest/gtest.h>
#include <complex>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>
import qchem.StateSink.HDF5;
import qchem.StateSink.Memory;
import qchem.Blaze;             // operator== on the Blaze matrices and vectors
import qchem.HDF5;              // the raw layout check: what an h5py reader sees
import qchem.Testing.Scratch;   // ScratchDir: every file a test writes (CleanCode D-TEST-TMP-LEAK)

using namespace qchem;

namespace
{
rmat_t RealMatrix()
{
    rmat_t M(2, 3);
    M(0,0)=1.0; M(0,1)=2.0; M(0,2)=3.0;
    M(1,0)=4.0; M(1,1)=5.0; M(1,2)=6.0;
    return M;
}
mat_t<dcmplx> ComplexMatrix()
{
    mat_t<dcmplx> M(2, 2);
    M(0,0)=dcmplx(1,-1); M(0,1)=dcmplx(0,2);
    M(1,0)=dcmplx(-3,0); M(1,1)=dcmplx(0.5,0.25);
    return M;
}
rvec_t RealVector() {rvec_t v(3); v[0]=-1.5; v[1]=0.0; v[2]=2.25; return v;}
cvec_t ComplexVector() {cvec_t v(2); v[0]=dcmplx(1,2); v[1]=dcmplx(-3,4); return v;}

//! A saver written against the FACE only, as an object's Save will be: the caller opens the scope, it writes one level in.
void SaveSample(StateSink& out)
{
    out.SetAttr("format", "qchem-test 1");
    out.SetAttr("energy", -7.25);
    out.SetAttr("count",  std::int64_t(42));
    const auto blk=out.Open("blocks")->Open("0");
    blk->SetAttr("real", std::int64_t(1));
    blk->Write("D",   RealMatrix());
    blk->Write("S",   ComplexMatrix());
    blk->Write("eps", RealVector());
    blk->Write("phase", ComplexVector());
    blk->Write("index", std::vector<std::int64_t>{3, -1, 4});
}

//! The tree a source holds, walked through the face only: the same on both drivers.
void ExpectSample(const StateSource& in)
{
    EXPECT_EQ(in.AttrString("format"), "qchem-test 1");
    EXPECT_EQ(in.AttrReal("energy"), -7.25);
    EXPECT_EQ(in.AttrInt("count"), 42);
    EXPECT_TRUE(in.AttrIsString("format"));
    EXPECT_FALSE(in.AttrIsString("energy"));
    EXPECT_EQ(in.AttrNames(), (std::vector<std::string>{"count", "energy", "format"}));
    EXPECT_EQ(in.Children(), std::vector<std::string>{"blocks"});
    ASSERT_TRUE(in.Has("blocks"));
    const auto blk=in.Open("blocks")->Open("0");
    EXPECT_EQ(blk->Children(), (std::vector<std::string>{"D", "S", "eps", "index", "phase"}));
    EXPECT_EQ(blk->Shape("D"), (std::vector<size_t>{2, 3}));
    EXPECT_FALSE(blk->IsComplex("D"));
    EXPECT_TRUE (blk->IsComplex("S"));
    EXPECT_EQ(blk->ReadRealMatrix("D"), RealMatrix());
    EXPECT_EQ(blk->ReadComplexMatrix("S"), ComplexMatrix());
    EXPECT_EQ(blk->ReadRealVector("eps"), RealVector());
    EXPECT_EQ(blk->ReadComplexVector("phase"), ComplexVector());
    EXPECT_EQ(blk->ReadInt("index"), (std::vector<std::int64_t>{3, -1, 4}));
    // a complex read PROMOTES a real dataset; a real read never NARROWS a complex one
    const mat_t<dcmplx> Dc=blk->ReadComplexMatrix("D");
    for (size_t i=0;i<2;i++) for (size_t j=0;j<3;j++) EXPECT_EQ(Dc(i,j), dcmplx(RealMatrix()(i,j)));
    EXPECT_THROW((void)blk->ReadRealMatrix("S"), std::runtime_error);
    EXPECT_THROW((void)blk->ReadRealVector("phase"), std::runtime_error);
    // a rank mismatch and an absent scope are broken files: they throw
    EXPECT_THROW((void)blk->ReadRealVector("D"), std::runtime_error);
    EXPECT_THROW((void)blk->ReadRealMatrix("eps"), std::runtime_error);
    EXPECT_FALSE(in.Has("nothing"));
    EXPECT_THROW((void)in.Open("nothing"), std::runtime_error);
}
} // anonymous namespace

TEST(StateSink, TheMemoryDriverReadsBackWhatTheSaverWrote)
{
    MemoryStateSink sink;
    SaveSample(sink);
    ExpectSample(MemoryStateSource(sink));
}

TEST(StateSink, TheHDF5DriverReadsBackTheSameTree)
{
    testsupport::ScratchDir scratch;
    const std::string path=scratch.File("statesink_roundtrip.h5");
    SaveSample(*H5StateSink::CreateFile(path));   // the file closes when the sink goes
    auto opened=H5StateSource::OpenFile(path);
    ASSERT_TRUE(opened) << opened.Error();
    ExpectSample(*opened.TakeValue());
}

TEST(StateSink, AMatrixReachesTheFileInCOrderWhatsoeverBlazesStorage)
{
    testsupport::ScratchDir scratch;
    const std::string path=scratch.File("statesink_layout.h5");
    SaveSample(*H5StateSink::CreateFile(path));
    auto opened=H5::File::Open(path);
    ASSERT_TRUE(opened) << opened.Error();
    const H5::File f=opened.TakeValue();
    const H5::Group g=f.OpenGroup("blocks").OpenGroup("0");
    EXPECT_EQ(g.Shape("D"), (std::vector<size_t>{2, 3}));
    EXPECT_EQ(g.ReadReal("D"), (std::vector<double>{1, 2, 3, 4, 5, 6})) << "row by row, as h5py reads f['blocks/0/D']";
    EXPECT_EQ(g.ReadComplex("S"), (std::vector<dcmplx>{dcmplx(1,-1), dcmplx(0,2), dcmplx(-3,0), dcmplx(0.5,0.25)}));
}

TEST(StateSink, ANameWrittenTwiceIsRefusedByBothDrivers)
{
    testsupport::ScratchDir scratch;
    MemoryStateSink mem;
    const auto h5=H5StateSink::CreateFile(scratch.File("statesink_twice.h5"));
    for (StateSink* s : {static_cast<StateSink*>(&mem), static_cast<StateSink*>(h5.get())})
    {
        s->Write("eps", RealVector());
        EXPECT_THROW(s->Write("eps", RealVector()), std::runtime_error);
        (void)s->Open("blocks");
        EXPECT_THROW((void)s->Open("blocks"), std::runtime_error);
        EXPECT_NO_THROW(s->SetAttr("energy", 1.0));
        EXPECT_NO_THROW(s->SetAttr("energy", 2.0)) << "an attribute is a setting: the last write wins";
    }
}
