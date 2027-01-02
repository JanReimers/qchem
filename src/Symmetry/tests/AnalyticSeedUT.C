// File: Symmetry/tests/AnalyticSeedUT.C  The functions of a basis as the symmetry sees them.
#include "gtest/gtest.h"
import std.compat;
import qchem.Symmetry.AnalyticSeed;
import qchem.Symmetry.Molecule.OperationRep;
import qchem.Symmetry.Lattice_3D.BlochOperationRep;
import qchem.Types;
import qchem.Blaze;
using namespace qchem;
using namespace qchem::Symmetry;
using namespace qchem::Symmetry::Molecule;

namespace
{
const rvec3_t kHere(0.1,0.2,0.3), kThere(0.1,0.2,-0.3);
//! A seed of another maker, which may answer wrongly.
struct Other : AnalyticSeed
{
    Other(const rvec3_t& R, int kind, int l, size_t norms) : R(R), kind(kind), angular(SphericalRepFactory(l)), N(norms,1.0) {}
    virtual rvec3_t              Centre () const override {return R;}
    virtual SeedKind             Kind   () const override {return SeedKind{kind};}
    virtual const LMultipletRep& Angular() const override {return *angular;}
    virtual const rvec_t&        Norms  () const override {return N;}
    rvec3_t R; int kind; lrep_t angular; rvec_t N;
};
}

TEST(AnalyticSeed, AStoredSeedGivesWhatItWasGiven)
{
    const lrep_t d=SphericalRepFactory(2);
    const rvec_t N{1,2,3,4,5};
    const StoredSeed s(kHere, SeedKind{7}, d, N);
    EXPECT_EQ(s.Centre(), kHere);
    EXPECT_EQ(s.Kind(), SeedKind{7});
    EXPECT_EQ(&s.Angular(), d.get());
    EXPECT_EQ(s.Norms(), N);
    EXPECT_EQ(s.NumFunctions(), 5u);
}

TEST(AnalyticSeed, AStoredSeedNeedsOneNormForEachFunction)
{
    const lrep_t p=SphericalRepFactory(1);
    for (size_t n : {0,1,2,4}) EXPECT_THROW(StoredSeed(kHere, SeedKind{0}, p, rvec_t(n,1.0)), std::invalid_argument) << n;
    EXPECT_NO_THROW(StoredSeed(kHere, SeedKind{0}, p, rvec_t(3,1.0)));
    EXPECT_THROW(StoredSeed(kHere, SeedKind{0}, lrep_t{}, rvec_t(3,1.0)), std::invalid_argument);
}

TEST(SeedList, TheFunctionsAreNumberedInTheOrderOfTheSeeds)
{
    const std::vector<Other> seeds{{kHere,0,1,3}, {kHere,1,0,1}, {kThere,0,1,3}, {kHere,2,2,5}};
    const SeedList list(seeds);
    ASSERT_EQ(list.NumSeeds(), 4u);
    EXPECT_EQ(list.NumFunctions(), 12u);
    const size_t first[]={0,3,4,7};
    for (size_t i=0;i<4;i++) {EXPECT_EQ(list.First(i), first[i]) << i; EXPECT_EQ(&list[i], &seeds[i]) << i;}

    const std::vector<StoredSeed> none;
    EXPECT_EQ(SeedList(none).NumSeeds(), 0u);
    EXPECT_EQ(SeedList(none).NumFunctions(), 0u);
}

TEST(SeedList, ASeedThatContradictsItselfOrItsKindIsRefused)
{
    auto list=[](const std::vector<Other>& seeds) {return SeedList(seeds).NumFunctions();};
    EXPECT_THROW(list({{kHere,0,1,2}}), std::invalid_argument) << "three functions with two norms";
    EXPECT_THROW(list({{kHere,0,0,1},{kHere,1,1,3},{kThere,1,0,1}}), std::invalid_argument) << "one kind, three functions and one";
    EXPECT_EQ(list({{kHere,0,1,3},{kHere,1,0,1},{kThere,1,0,1}}), 5u);
}

//! Any class of seeds will do, and a seed goes only to one of its kind: the mirror z -> -z exchanges the two centres.
TEST(SeedList, AnOperationTakesASeedToOneOfTheSameKindOnly)
{
    const SymOp mirror{rmat3_t(1.0,0,0, 0,1.0,0, 0,0,-1.0), rvec3_t(0,0,0)};
    const rmat3_t box(10.0,0,0, 0,10.0,0, 0,0,10.0);
    const std::vector<Other> same{{kHere,0,0,1},{kHere,1,0,1},{kThere,1,0,1},{kThere,0,0,1}}, different{{kHere,0,0,1},{kThere,1,0,1}};
    const rmat_t M=BuildOperationRep(same, mirror, 1e-9);
    const auto  Mk=Lattice_3D::BuildBlochOperationRep(same, box, mirror, rvec3_t(0,0,0));
    const size_t image[]={3,2,1,0};
    for (size_t i=0;i<4;i++) for (size_t j=0;j<4;j++)
    {
        EXPECT_EQ(M(i,j), i==image[j] ? 1.0 : 0.0) << i << " " << j;
        EXPECT_EQ(Mk(i,j), dcmplx(i==image[j] ? 1.0 : 0.0)) << i << " " << j;
    }
    EXPECT_THROW(BuildOperationRep(different, mirror, 1e-9), std::logic_error);
    EXPECT_THROW(Lattice_3D::BuildBlochOperationRep(different, box, mirror, rvec3_t(0,0,0)), std::runtime_error);
}

//! An atom may miss the place where the operation takes it, by the tolerance and no more; in a crystal the place may be in another cell.
TEST(SeedList, ASeedMayMissItsImageByTheTolerance)
{
    const SymOp mirror{rmat3_t(1.0,0,0, 0,1.0,0, 0,0,-1.0), rvec3_t(0,0,0)};
    const rmat3_t box(10.0,0,0, 0,10.0,0, 0,0,10.0);
    const double tol=1e-4;
    for (double miss : {0.9,1.1})
    {
        const rvec3_t off(0,0.6*miss*tol,0.8*miss*tol);
        const std::vector<Other> near{{kHere,0,0,1},{kThere+off,0,0,1}}, far{{kHere,0,0,1},{kThere+off+rvec3_t(0,10,-20),0,0,1}};
        auto molecule=[&]{return BuildOperationRep(near, mirror, tol).rows();};
        auto crystal =[&]{return Lattice_3D::BuildBlochOperationRep(far, box, mirror, rvec3_t(0.1,0.2,0.3), tol).rows();};
        if (miss<1) {EXPECT_EQ(molecule(), 2u); EXPECT_EQ(crystal(), 2u);}
        else
        {
            EXPECT_THROW(molecule(), std::logic_error);
            EXPECT_THROW(crystal(), std::runtime_error);
        }
    }
}
