// File: src/BasisSet/Radial/tests/CoulombFitLadder.C  The radial basis's Coulomb-fit ladder (the atom pilot's Dunlap axis).
#include "gtest/gtest.h"
#include <cstdio>
#include <limits>
#include <numbers>
#include <memory>
#include <stdexcept>
#include <vector>
#include <cmath>

import qchem.BasisSet.Radial.Factory;
import qchem.BasisSet;
import qchem.BasisSet.CoulombMetricSolver;
import qchem.Blaze;
import qchem.FPTrap;   // the NaN input is one check's SUBJECT
using namespace qchem;
using namespace qchem::BasisSet::Radial;

namespace
{
std::unique_ptr<BasisSet::Real_BS> HighPool(Type t, size_t Z) {return std::unique_ptr<BasisSet::Real_BS>(Factory(BasisSetAccuracy::High, t, Z));}
}

// Rung 0 is the basis's own Coulomb fit (CreateCDFitBasisSet, the s block x 2), so a run on rung 0 is the run before the ladder existed.
// Rungs >= 1 add functions (Slater: each block's exponents x 2 at its own power 2l; Gaussian: every block's merged into one s set), then
// insert 2^{r-1} - 1 points between neighbours: NESTED, so the Dunlap error can only fall.  Gaussian's sizes say so exactly,
// n_r = n_1 + (n_1 - 1)(2^{r-1} - 1); Slater's grow block by block.
TEST(CoulombFitLadder, RungZeroIsTheBasissOwnFitAndTheRungsAboveAreNested)
{
    for (Type t : {Type::Slater, Type::Gaussian})
        for (size_t Z : {18ul, 54ul, 92ul})
        {
            const auto bs=HighPool(t, Z);
            const auto* ladder=dynamic_cast<const CoulombFitLadder*>(bs.get());
            ASSERT_NE(ladder, nullptr) << "a Slater / Gaussian NR basis carries the ladder";
            const std::unique_ptr<BasisSet::rFIT_CD_ABS> own(qchem::BasisSet::RequireDFT(&*bs, "test").CreateCDFitBasisSet(nullptr, {}));
            const std::unique_ptr<BasisSet::rFIT_CD_ABS> r0(ladder->MakeCoulombFitRung(0));
            EXPECT_EQ(r0->GetNumFunctions(), own->GetNumFunctions()) << "Z " << Z;
            const std::unique_ptr<BasisSet::rFIT_CD_ABS> r1(ladder->MakeCoulombFitRung(1));
            const size_t n1=r1->GetNumFunctions();
            EXPECT_GE(n1, r0->GetNumFunctions()) << "the merged set holds at least the s block's span, Z " << Z;
            size_t below=n1;
            for (int r=2; r<CoulombFitLadder::kCoulombFitRungs; r++)
            {
                const std::unique_ptr<BasisSet::rFIT_CD_ABS> fr(ladder->MakeCoulombFitRung(r));
                const size_t m=(size_t(1)<<(r-1))-1;
                if (t==Type::Gaussian) EXPECT_EQ(fr->GetNumFunctions(), n1+(n1-1)*m) << "rung " << r << ", Z " << Z;
                EXPECT_GT(fr->GetNumFunctions(), below);
                below=fr->GetNumFunctions();
            }
        }
}

// A Slater rung >= 1 fits each l LMultiplet with its own shape, r^{2l} e^{-zeta r}: U's rung 1 adds the p, d and f blocks' functions to the s
// block's, and every one is a normalized positive charge distribution (a power-m function with a wrong norm or power shows here first).
TEST(CoulombFitLadder, ASlaterRungAboveZeroCarriesEachBlocksOwnPower)
{
    const auto bs=HighPool(Type::Slater, 92);
    const auto* ladder=dynamic_cast<const CoulombFitLadder*>(bs.get());
    ASSERT_NE(ladder, nullptr);
    const std::unique_ptr<BasisSet::rFIT_CD_ABS> r0(ladder->MakeCoulombFitRung(0)), r1(ladder->MakeCoulombFitRung(1));
    EXPECT_GT(r1->GetNumFunctions(), r0->GetNumFunctions()) << "the p, d and f blocks' own functions are added";
    const auto* nonOrtho=dynamic_cast<const BasisSet::FIT_CD_NonOrtho*>(r1.get());
    ASSERT_NE(nonOrtho, nullptr);
    const auto q=nonOrtho->Charge();
    for (size_t i=0;i<q.size();i++) { EXPECT_GT(q[i], 0.0); EXPECT_TRUE(std::isfinite(q[i])); }
}

TEST(CoulombFitLadder, ARungOffTheLadderThrows)
{
    const auto bs=HighPool(Type::Slater, 54);
    const auto* ladder=dynamic_cast<const CoulombFitLadder*>(bs.get());
    ASSERT_NE(ladder, nullptr);
    EXPECT_THROW(delete ladder->MakeCoulombFitRung(-1), std::out_of_range);
    EXPECT_THROW(delete ladder->MakeCoulombFitRung(CoulombFitLadder::kCoulombFitRungs), std::out_of_range);
}

// A basis with no Coulomb fit (B-spline: no DFT block) carries no ladder, so the atom pilot can tell without a concrete cast.
TEST(CoulombFitLadder, ABSplineBasisCarriesNone)
{
    const auto bs=HighPool(Type::BSpline6, 18);
    EXPECT_EQ(dynamic_cast<const CoulombFitLadder*>(bs.get()), nullptr);
}

// THE COULOMB METRIC'S SOLVE (user ruling 2026-12-26: InvRepulsion() became SolveRepulsion(p)).

// An ill-conditioned metric with a known answer: 30 even-tempered s Gaussians (0.1 x 1.4^k), each normalised, condition number 4e14 (the worst
// generated fit set measured 2e14).  p = G c for a stated c, summed in long double, so 1/2 c.G.c is known without solving anything.
// It is FIRST order in the error of c (Dunlap's robust energy is second), so it sees what an inverse does to c: about 1e-5 of itself.
TEST(CoulombMetricSolver, SolvesAnIllConditionedMetricToRoundoffInTheEnergy)
{
    const size_t n=30;
    const double pi=std::numbers::pi;
    rsmat_t G(n);
    auto a=[](size_t k){return 0.1*std::pow(1.4,double(k));};
    auto N=[&](size_t k){return std::pow(2.0*a(k)/pi,0.75);};
    for (size_t i=0;i<n;i++) for (size_t j=i;j<n;j++) G(i,j)=N(i)*N(j)*2.0*std::pow(pi,2.5)/(a(i)*a(j)*std::sqrt(a(i)+a(j)));
    rvec_t p(n); long double sum=0.0L;
    for (size_t i=0;i<n;i++)
    {
        long double s=0.0L; for (size_t j=0;j<n;j++) s+=(long double)G(i,j)*(1.0L+j%3);
        p[i]=double(s); sum+=0.5L*(1.0L+i%3)*s;
    }
    const double E=double(sum);
    const auto solver=BasisSet::CoulombMetricSolver::Cholesky(G);
    ASSERT_TRUE(solver) << solver.Error();
    auto miss=[&](const rvec_t& c){return std::fabs(0.5*blazem::dot(c,rvec_t(G*c))-E)/E;};
    const rvec_t c=solver.Value().Solve(p);
    const rsmat_t formed=blazem::inv(G);   // named: Blaze turns the expression inv(G)*p into a solve
    const double bySolve=miss(c), byInverse=miss(rvec_t(formed*p));
    std::printf("  relative energy error: the solve %.1e, an explicit inverse %.1e\n", bySolve, byInverse);
    EXPECT_LT(bySolve, 1e-13);
    EXPECT_NEAR(0.5*blazem::dot(p,c), E, 1e-13*E);
    EXPECT_GT(byInverse, 1e-9) << "this metric no longer tells a solve from an inverse";
}

TEST(CoulombMetricSolver, ADependentSetOrANaNIsRefusedWithAReason)
{
    rsmat_t G(3); G(0,0)=2.0; G(1,1)=1.0; G(2,2)=2.0; G(0,1)=0.5; G(1,2)=0.5; G(0,2)=2.0;   // function 2 is function 0
    const auto twice=BasisSet::CoulombMetricSolver::Cholesky(G);
    ASSERT_FALSE(twice);
    EXPECT_FALSE(twice.Error().empty());
    G(0,2)=0.1; EXPECT_TRUE(BasisSet::CoulombMetricSolver::Cholesky(G));
    G(2,2)=-1.0; EXPECT_FALSE(BasisSet::CoulombMetricSolver::Cholesky(G));
    const qchem::FPTrapSuspended nanIsTheSubject("a NaN metric is this check's subject");
    G(2,2)=std::numeric_limits<double>::quiet_NaN(); EXPECT_FALSE(BasisSet::CoulombMetricSolver::Cholesky(G));
}

// U's raised Slater rungs lose modes: the solve is the truncated pseudo-inverse's, formed here from the metric's own spectrum.
TEST(CoulombFitLadder, ANearSingularRungSolvesOnItsKeptModes)
{
    const auto bs=HighPool(Type::Slater, 92);
    const auto* ladder=dynamic_cast<const CoulombFitLadder*>(bs.get());
    ASSERT_NE(ladder, nullptr);
    const std::unique_ptr<BasisSet::rFIT_CD_ABS> fit(ladder->MakeCoulombFitRung(1));
    const auto* face=dynamic_cast<const BasisSet::FIT_CD_NonOrtho*>(fit.get());
    ASSERT_NE(face, nullptr);
    const auto G=face->Repulsion();
    const rvec_t g=face->Charge();
    rvec_t w; rmat_t V;
    blazem::eigen(G.Ref(), w, V);
    const double floor=1e-12*w[w.size()-1];   // ascending
    size_t dropped=0; double expected=0.0;
    for (size_t k=0;k<w.size();k++)
    {
        if (w[k]<floor) {dropped++; continue;}
        double s=0.0; for (size_t i=0;i<g.size();i++) s+=V(i,k)*g[i];
        expected+=s*s/w[k];
    }
    EXPECT_GT(dropped, 0u) << "this rung was chosen because its metric is near-singular";
    const double got=blazem::dot(g, face->SolveRepulsion(g));
    std::printf("  %zu of %zu modes dropped, g.G^-1 g = %.12e\n", dropped, w.size(), got);
    EXPECT_NEAR(got, expected, 1e-10*std::fabs(expected));
}
