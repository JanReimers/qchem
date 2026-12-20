// File: LASolver/tests/OverlapConditioning.C  The one overlap analysis behind every facade's basis report.
#include <gtest/gtest.h>
#include <cmath>
#include <complex>
#include <limits>
#include <functional>
#include <memory>
import qchem.LASolver.OverlapConditioning;
import qchem.LASolver;
import qchem.Reporting;
import qchem.Types;

using namespace qchem;

namespace
{
//! S = [[1,c],[c,1]] has eigenvalues 1-c and 1+c.
template <class T> hmat_t<T> Pair(double c)
{
    hmat_t<T> S(2);
    S(0,0)=1.0; S(1,1)=1.0; S(0,1)=T(c);
    return S;
}
}

TEST(OverlapConditioning, ReadsTheSpectrumOfAKnownPair)
{
    const auto c=AnalyzeOverlap<double>(Pair<double>(0.5));
    EXPECT_NEAR(c.lambdaMin, 0.5, 1e-14);
    EXPECT_NEAR(c.lambdaMax, 1.5, 1e-14);
    EXPECT_NEAR(c.cond,      3.0, 1e-13);
    EXPECT_EQ(c.wouldDrop, 0u);
}

TEST(OverlapConditioning, ComplexBlockAgreesWithItsRealTwin)
{
    const auto r=AnalyzeOverlap<double>(Pair<double>(0.9));
    hmat_t<dcmplx> S(2);
    S(0,0)=1.0; S(1,1)=1.0; S(0,1)=dcmplx(0.0,0.9);   // a genuinely complex S, same spectrum
    const auto c=AnalyzeOverlap<dcmplx>(S);
    EXPECT_NEAR(c.lambdaMin, r.lambdaMin, 1e-14);
    EXPECT_NEAR(c.lambdaMax, r.lambdaMax, 1e-14);
}

// The pivoted Cholesky's second pivot of the pair is 1-c^2, so the floor sits either side of it.
TEST(OverlapConditioning, CountsDropsAgainstTheFloorItIsGiven)
{
    const double c=1.0-1e-8;   // 1-c^2 ~ 2e-8
    EXPECT_EQ(AnalyzeOverlap<double>(Pair<double>(c), 1e-6).wouldDrop, 1u);
    EXPECT_EQ(AnalyzeOverlap<double>(Pair<double>(c), 1e-9).wouldDrop, 0u);
    EXPECT_EQ(AnalyzeOverlap<double>(Pair<double>(c)).wouldDrop, 1u) << "the default is ConditioningFloor";
}

TEST(OverlapConditioning, AnIndefiniteOverlapShowsItsNegativeEigenvalue)
{
    const auto c=AnalyzeOverlap<double>(Pair<double>(1.0+1e-10));
    EXPECT_LT(c.lambdaMin, 0.0);
    EXPECT_GT(c.cond, 1e9) << "cond reads the smallest MAGNITUDE";
}

TEST(OverlapConditioning, AnExactlySingularOverlapIsNotAnInfiniteOrZeroCond)
{
    hmat_t<double> S(2);
    S(0,0)=1.0; S(1,1)=0.0; S(0,1)=0.0;
    EXPECT_EQ(AnalyzeOverlap<double>(S).cond, std::numeric_limits<double>::max());
}

TEST(OverlapConditioning, AnEmptyOverlapAnswersZeros)
{
    const auto c=AnalyzeOverlap<double>(hmat_t<double>(0));
    EXPECT_EQ(c.lambdaMin, 0.0);
    EXPECT_EQ(c.wouldDrop, 0u);
}

// BASISSET STAGE 3b (user ruling Q6 2026-12-13): one block's S eigendecomposition, built once, on the first ask, and read by the
// LASolver frames and the conditioning analysis instead of each diagonalising S again.
namespace
{
//! The number of spectra built inside one run (every OverlapSpectrum reports its one build under the caller's `cache` scope).
template <class F> double SpectraBuiltDuring(F&& f)
{
    report::ClearGlobal();
    { report::Run run("spectrum"); f(); }
    double n=0.0;
    std::function<void(const report::json&)> walk=[&](const report::json& j)
    {
        if (j.is_object())
            for (auto it=j.begin(); it!=j.end(); ++it)
                if (it.key()=="cache" && it.value().is_object() && it.value().contains("overlapSpectrumEntries"))
                    n+=it.value()["overlapSpectrumEntries"].get<double>();
                else walk(it.value());
        else if (j.is_array()) for (const auto& e : j) walk(e);
    };
    walk(report::GlobalReport());
    return n;
}
//! A 3x3 overlap with one near-null mode, so Auto falls to its Eigen fallback (the path that diagonalised S twice before 3b).
hmat_t<double> NearlyDependent()
{
    hmat_t<double> S(3);
    S(0,0)=S(1,1)=S(2,2)=1.0; S(0,1)=0.3; S(0,2)=0.999999999; S(1,2)=0.3;
    return S;
}
}

TEST(OverlapSpectrum, HoldsTheSameStorageAsTheShareItWasHanded)
{
    const ReadOnly<hmat_t<double>> S(Pair<double>(0.5));
    const OverlapSpectrum<double> sp(S);
    EXPECT_EQ(&sp.S(), &S.Ref());
}

TEST(OverlapSpectrum, IsBuiltOnlyWhenASolverAsksAndThenOnlyOnce)
{
    const OverlapSpectrum<double> sp{ReadOnly<hmat_t<double>>(NearlyDependent())};
    EXPECT_EQ(SpectraBuiltDuring([&]{ std::unique_ptr<LASolver<double>>(LASolver<double>::Factory(qchem::Cholesky))->SetBasisOverlap(sp); }), 0.0)
        << "plain Cholesky never reads the spectrum, so it must never build it";
    EXPECT_EQ(SpectraBuiltDuring([&]
    {
        std::unique_ptr<LASolver<double>>(LASolver<double>::Factory(qchem::Auto, 1e-6))->SetBasisOverlap(sp);   // the count under its floor
        std::unique_ptr<LASolver<double>>(LASolver<double>::Factory(qchem::Eigen, 1e-6))->SetBasisOverlap(sp);
        (void)AnalyzeOverlap(sp); (void)PivotedCholeskyDropsBelow(sp, 1e-6);
    }), 1.0) << "Auto's count, an Eigen frame, the conditioning analysis and the count detector share ONE diagonalisation";
}

TEST(OverlapSpectrum, ASolverOnTheSpectrumAnswersBitForBitAsOnTheMatrix)
{
    const hmat_t<double> S=NearlyDependent();
    const OverlapSpectrum<double> sp{ReadOnly<hmat_t<double>>(hmat_t<double>(S))};
    hmat_t<double> H(3); H(0,0)=-1.0; H(1,1)=-0.5; H(2,2)=0.2; H(0,1)=0.1; H(1,2)=-0.05; H(0,2)=0.03;
    for (qchem::Ortho o : {qchem::Auto, qchem::Eigen, qchem::CholeskyPivoted})
    {
        const std::unique_ptr<LASolver<double>> a(LASolver<double>::Factory(o, 1e-6)), b(LASolver<double>::Factory(o, 1e-6));
        a->SetBasisOverlap(S); b->SetBasisOverlap(sp);
        const auto [Ca, ea]=a->Solve(H);
        const auto [Cb, eb]=b->Solve(H);
        ASSERT_EQ(ea.size(), eb.size()) << "ortho " << int(o);
        for (size_t i=0;i<ea.size();i++) EXPECT_EQ(ea[i], eb[i]) << "ortho " << int(o) << " eigenvalue " << i;   // the same eigen call: no roundoff
    }
    EXPECT_EQ(PivotedCholeskyDropsBelow(OverlapSpectrum<double>{ReadOnly<hmat_t<double>>(hmat_t<double>(S))}, 1e-6), PivotedCholeskyDropsBelow(sp, 1e-6));
}
