// File: UnitTests/BasisSet_DHF.C  Unit test the Atom RKB basis sets
#include <blaze/math/expressions/DMatDMatEqualExpr.h>
#include "gtest/gtest.h"
#include <iostream>
using std::cout;
using std::endl;

import qchem.BasisSet.Radial.Factory;
import qchem.BasisSet.Orbital_DHF_IBS;
using namespace qchem;

class Basis1_RKB_Tests : public ::testing::Test
{
public:
    Basis1_RKB_Tests() 
        : N(3),Z(1)
        , cl_hydrogen    (new Atom(1,0.0,Vector3D(0,0,0)))
        , cl_hydrogen_100(new Atom(1,0.0,Vector3D(1,0,0)))
        , cl_helium      (new Atom(2,0.0,Vector3D(0,0,0)))
    {
        
    }
    ~Basis1_RKB_Tests()
    {
        delete cl_hydrogen;
        delete cl_hydrogen_100;
        delete cl_helium;
        delete bs1;
        delete bs2;
        // delete BasisSet::theGlobalCache;
    }
    void Init(BasisSet::Radial::Type t)
    {
        const BasisSet::Radial::Spec spec{.type=t, .evenTempered=BasisSet::Radial::EvenTempered{size_t(N), 0.1, 10.0}};
        bs1=BasisSet::Radial::Factory(spec,Z);
        bs2=BasisSet::Radial::Factory(spec,Z);
    }
    void InitGaussian() {Init(BasisSet::Radial::Type::Gaussian_RKB);}
    void InitSlater  () {Init(BasisSet::Radial::Type::Slater_RKB  );}
    using OIBS=BasisSet::Real_ORKB;
    void TestOverlap() const
    {
        auto ibs2=bs2->Iterate<OIBS>().begin();
        for (auto ibs1:bs1->Iterate<OIBS>())
        {
            const auto S1=ibs1->Overlap();
            const auto S2=(*ibs2)->Overlap();
            EXPECT_EQ(S1.Ref(),S2.Ref());
            EXPECT_TRUE(S1.SharesStorageWith(ibs1->Overlap())) << "the same owner asked twice is a HIT";
            EXPECT_FALSE(S1.SharesStorageWith(S2)) << "each basis set owns its blocks' integrals (doc/IntegralCacheOwnershipPlan.md S3a)";
            ++ibs2;
        }
    }
    void TestKinetic() const
    {
        auto ibs2=bs2->Iterate<OIBS>().begin();
        for (auto ibs1:bs1->Iterate<OIBS>())
        {
            // Kinetic() here (a Dirac/RKB basis -> relativistic kinetic block) is just a representative
            // cached matrix for the cache-identity check; its physics is incidental here.
            const auto S1=ibs1->Kinetic();
            const auto S2=(*ibs2)->Kinetic();
            EXPECT_EQ(S1.Ref(),S2.Ref());
            EXPECT_TRUE(S1.SharesStorageWith(ibs1->Kinetic())) << "the same owner asked twice is a HIT";
            EXPECT_FALSE(S1.SharesStorageWith(S2)) << "each basis set owns its blocks' integrals (doc/IntegralCacheOwnershipPlan.md S3a)";
            ++ibs2;
        }
    }
    void TestNuclear() const
    {
        auto ibs2=bs2->Iterate<OIBS>().begin();
        for (auto ibs1:bs1->Iterate<OIBS>())
        {
            const auto S1=ibs1->MakeNuclear(cl_hydrogen);
            const auto S2=(*ibs2)->MakeNuclear(cl_hydrogen);
            const auto S3=(*ibs2)->MakeNuclear(cl_hydrogen_100);
            const auto S4=(*ibs2)->MakeNuclear(cl_helium);
            EXPECT_EQ(S1,S2);
            EXPECT_EQ(S1,S3);
            EXPECT_NE(S1,S4);
            ++ibs2;
        }
    }
    void TestRestMass() const
    {
        auto ibs2=bs2->Iterate<OIBS>().begin();
        for (auto ibs1:bs1->Iterate<OIBS>())
        {
            auto& S1=ibs1->RestMass();
            auto& S2=(*ibs2)->RestMass();
            EXPECT_EQ(S1,S2);
            EXPECT_EQ(&S1,&ibs1->RestMass()) << "the same owner asked twice is a HIT";
            EXPECT_NE(&S1,&S2) << "each basis set owns its blocks' integrals (doc/IntegralCacheOwnershipPlan.md S3a)";
            ++ibs2;
        }
    }
    
    size_t N,Z;
    Structure *cl_hydrogen,*cl_hydrogen_100,*cl_helium;
    BasisSet::Real_BS *bs1,*bs2;
};




TEST_F(Basis1_RKB_Tests,GaussianOverlap)
{
    InitGaussian();
    TestOverlap();
}
TEST_F(Basis1_RKB_Tests,GaussianKinetic)
{
    InitGaussian();
    TestKinetic();
}
TEST_F(Basis1_RKB_Tests,GaussianNuclear)
{
    InitGaussian();
    TestNuclear();
}
TEST_F(Basis1_RKB_Tests,GaussianRestMass)
{
    InitGaussian();
    TestRestMass();
}
TEST_F(Basis1_RKB_Tests,SlaterOverlap)
{
    InitSlater();
    TestOverlap();
}
TEST_F(Basis1_RKB_Tests,SlaterKinetic)
{
    InitSlater();
    TestKinetic();
}
TEST_F(Basis1_RKB_Tests,SlaterNuclear)
{
    InitSlater();
    TestNuclear();
}
TEST_F(Basis1_RKB_Tests,SlaterRestMass)
{
    InitSlater();
    TestRestMass();
}
