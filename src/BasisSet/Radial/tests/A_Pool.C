#include <iostream>
#include <iomanip>
#include "gtest/gtest.h"

import qchem.BasisSet.Radial.Factory;
import qchem.BasisSet.Orbital_DFT_IBS;
import qchem.LASolver;
import qchem.Blaze;
using namespace qchem;

using std::cout;
using std::endl;

using namespace qchem::BasisSet::Radial;
using enum BasisSetAccuracy;
using BasisSet::Real_BS;
using BasisSet::Real_OIBS;

class BasisSetPoolTests : public ::testing::Test
{
public:
    // The integrals cache is a process-wide construct-on-first-use singleton now; there is no longer a
    // per-fixture cache to tear down and recreate (the Cache4 registry self-invalidates on Register).
    void Orthogonality(BasisSet::Radial::Type type)
    {
        for (size_t Z:{1,10,20,40,80,100})
        {
            cout << "---------------- Z=" << Z << " ---------------"<< endl;
            for (auto acc:{Low,Medium,High})
            {
                
                BasisSet::Real_BS* bs=Factory(acc,type,Z);
                for (auto ibs:bs->Iterate<Real_OIBS>())
                {
                    // cout << BasisSetAccuracyStrs[static_cast<size_t>(acc)] << " " << ibs->GetSymmetry().GetLabel();
                    LASolver<double>* las=LASolver<double>::Factory(qchem::Cholesky);
                    las->SetBasisOverlap(ibs->MakeOverlap());
                    double smin=blazem::min(las->Get_BS_Diagonal());
                    cout << BasisSetAccuracyStrs[static_cast<size_t>(acc)] << " " 
                        << std::setprecision(2) << std::setw(6) << smin << "  " << ibs->GetSymmetry().GetLabel();
                    EXPECT_GE(smin,1e-13);
                    delete las;
                }
                delete bs;
            }
        }
    }
};


TEST_F(BasisSetPoolTests,SlaterOrthogonality)
{
    Orthogonality(BasisSet::Radial::Type::Slater);
}
TEST_F(BasisSetPoolTests,GaussianOrthogonality)
{
    Orthogonality(BasisSet::Radial::Type::Gaussian);
}
TEST_F(BasisSetPoolTests,BSplineOrthogonality)
{
    Orthogonality(BasisSet::Radial::Type::BSpline6);
}

// ProvidesDFTIntegrals answers from the class the factory builds: every block of every family's basis agrees with it (and the families the
// facades run DFT on do provide it).
TEST(RadialFactory, ProvidesDFTIntegralsAgreesWithTheBlocksTheFactoryBuilds)
{
    using enum BasisSet::Radial::Type;
    for (auto t : {Slater, Gaussian, BSpline6, BSpliner6, Slater_RKB, Gaussian_RKB})
    {
        std::unique_ptr<Real_BS> bs(Factory(Low, t, 10));
        EXPECT_EQ(dynamic_cast<const BasisSet::BasisSet_DFT<double>*>(bs.get())!=nullptr, ProvidesDFTIntegrals(t)) << "the set's face, type " << int(t);
        size_t blocks=0;
        for (auto ibs : bs->Iterate<Real_OIBS>())
        {
            ++blocks;
            const bool face=dynamic_cast<const BasisSet::Orbital_DFT_IBS<double,double>*>(ibs)!=nullptr;
            EXPECT_EQ(face, ProvidesDFTIntegrals(t)) << "type " << int(t) << ", block " << ibs->GetSymmetry().GetLabel();
        }
        EXPECT_GT(blocks, 0u) << "type " << int(t);
    }
    EXPECT_TRUE(ProvidesDFTIntegrals(Slater));
    EXPECT_TRUE(ProvidesDFTIntegrals(Gaussian));
}
